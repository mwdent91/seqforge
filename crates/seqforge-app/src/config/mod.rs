//! User configuration: settings, theme, and key bindings.
//!
//! Files live under the platform config directory (see [`paths`]):
//!
//! - `settings.toml` — behavior + sizing (font sizes, minimap geometry,
//!   terminal shell, translation defaults). Written by the Settings dialog
//!   (Edit → Settings…), which is the intended way to change it.
//! - `themes/<name>.toml` — color palettes. The active theme is named
//!   in `settings.toml`'s `theme = "..."` key. The Settings dialog saves a
//!   theme's color overrides here (one file per theme) and deletes the file
//!   again on "Reset", which restores the built-in palette.
//! - `keybindings.toml` — the user's shortcut changes (`command_id = "chord"`). Any command
//!   not listed keeps the chord it comes with (`seqforge_session::keybindings::COMMANDS`).
//!
//! None of these files are created at startup. The runtime is fully
//! usable with no config files present. Deleting a file restores defaults.

use std::sync::Arc;

pub mod keybindings;
pub mod paths;
pub mod schema;
pub mod theme;

pub use keybindings::KeyBindings;
pub use schema::{LabelOverflow, MinimapSettings, Settings};
pub use theme::Theme;

/// Embedded default template files — used to seed user files on first
/// "Open …" and to ship the built-in themes without requiring disk
/// writes at startup.
pub mod defaults {
    pub const KEYBINDINGS_TEMPLATE: &str = include_str!("defaults/keybindings.toml");
    pub use seqforge_session::config::{DEFAULT_DARK, DEFAULT_LIGHT};
}

/// Composed, runtime-ready configuration. Wrapped in [`Arc`] on
/// [`crate::app::AppState`] so widgets can hold a cheap clone for the
/// duration of a frame.
#[derive(Debug, Clone, Default)]
pub struct Config {
    pub settings: Settings,
    pub theme: Theme,
    pub keybindings: KeyBindings,
    /// Monotonic counter bumped on every successful reload. Caches that
    /// depend on theme/font choices include this in their key so they
    /// invalidate when the user reloads. Stays at 0 until the first
    /// reload.
    pub epoch: u64,
}

impl Config {
    /// Read all config files from disk, layered on top of the built-in
    /// defaults. Parse errors are returned as human-readable strings for
    /// the caller to surface as toasts; never panics, never blocks startup.
    pub fn load() -> (Arc<Self>, Vec<String>) {
        let (cfg, warnings) = Self::load_with_epoch(0);
        (Arc::new(cfg), warnings)
    }

    /// Like [`load`] but increments the epoch. Used by "Reload Config".
    pub fn reload(prev_epoch: u64) -> (Arc<Self>, Vec<String>) {
        let (cfg, warnings) = Self::load_with_epoch(prev_epoch.wrapping_add(1));
        (Arc::new(cfg), warnings)
    }

    fn load_with_epoch(epoch: u64) -> (Self, Vec<String>) {
        let mut warnings = Vec::new();
        let mut settings = read_settings(&mut warnings);
        let mut theme = read_theme(&settings.theme, &mut warnings);
        // A theme that carries its own look-and-feel brings it along.
        if let Some(view) = &theme.view {
            settings.apply_view(view);
        }
        // The feature-kinds table (healed, and rewritten if it had to be) rides on
        // the theme so every renderer that has a theme has the kinds.
        let (kinds, kind_warnings) = seqforge_session::feature_kinds::KindTable::load_or_seed(
            &seqforge_session::feature_kinds::default_path(),
        );
        theme.kinds = Arc::new(kinds);
        warnings.extend(kind_warnings);
        let keybindings = read_keybindings(&mut warnings);
        (
            Self {
                settings,
                theme,
                keybindings,
                epoch,
            },
            warnings,
        )
    }
}

fn read_settings(warnings: &mut Vec<String>) -> Settings {
    let path = paths::settings_path();
    let Ok(body) = std::fs::read_to_string(&path) else {
        return Settings::default();
    };
    match toml::from_str::<Settings>(&body) {
        Ok(s) => s,
        Err(e) => {
            warnings.push(format!("settings.toml: {e}"));
            Settings::default()
        }
    }
}

fn read_theme(name: &str, warnings: &mut Vec<String>) -> Theme {
    // Try user file first.
    let user_path = paths::theme_path(name);
    if let Ok(body) = std::fs::read_to_string(&user_path) {
        match toml::from_str::<Theme>(&body) {
            Ok(t) => return t,
            Err(e) => warnings.push(format!("theme {name:?} ({}): {e}", user_path.display())),
        }
    }
    // Embedded built-ins.
    let embedded = match name {
        "default-light" => Some(defaults::DEFAULT_LIGHT),
        "default-dark" => Some(defaults::DEFAULT_DARK),
        _ => None,
    };
    if let Some(body) = embedded {
        match toml::from_str::<Theme>(body) {
            Ok(t) => return t,
            Err(e) => warnings.push(format!("embedded theme {name:?}: {e}")),
        }
    }
    // Unknown theme name and no embedded match: fall back to built-in default.
    if !user_path.exists() {
        warnings.push(format!("theme {name:?} not found; using built-in defaults"));
    }
    Theme::default()
}

fn read_keybindings(warnings: &mut Vec<String>) -> KeyBindings {
    KeyBindings::load(&paths::keybindings_path(), warnings)
}

const SETTINGS_HEADER: &str = "# SeqForge settings - written by Edit > Settings...\n\
# Change them in the app; hand edits are overwritten on the next Apply.\n\n";

/// The theme names offered in the picker: the built-ins plus any user theme
/// file in the themes directory, sorted, without duplicates.
pub fn theme_names() -> Vec<String> {
    let mut names: Vec<String> = theme::BUILTIN_THEMES
        .iter()
        .map(|s| s.to_string())
        .collect();
    if let Ok(rd) = std::fs::read_dir(paths::themes_dir()) {
        for e in rd.flatten() {
            let p = e.path();
            if p.extension().is_some_and(|x| x == "toml")
                && let Some(stem) = p.file_stem().and_then(|s| s.to_str())
                && !names.iter().any(|n| n == stem)
            {
                names.push(stem.to_string());
            }
        }
    }
    names.sort();
    names
}

/// The effective palette for `name`: the user's override file if present and
/// valid, else the built-in. Parse problems are appended to `warnings`.
pub fn load_theme(name: &str, warnings: &mut Vec<String>) -> Theme {
    read_theme(name, warnings)
}

/// Write `settings.toml` from the dialog's settings.
pub fn save_settings(settings: &Settings) -> Result<(), String> {
    let body = toml::to_string_pretty(settings).map_err(|e| format!("serialize settings: {e}"))?;
    write_config_file(&paths::settings_path(), &format!("{SETTINGS_HEADER}{body}"))
}

/// Save a theme's overrides, or — when it equals the built-in — delete the
/// override file so the built-in (and any future built-in changes) apply again.
pub fn save_theme(name: &str, theme: &Theme) -> Result<(), String> {
    let path = paths::theme_path(name);
    if theme.to_toml() == Theme::builtin(name).to_toml() {
        return match std::fs::remove_file(&path) {
            Ok(()) => Ok(()),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
            Err(e) => Err(format!("remove {}: {e}", path.display())),
        };
    }
    write_config_file(&path, &theme.to_toml())
}

fn write_config_file(path: &std::path::Path, body: &str) -> Result<(), String> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("create {}: {e}", parent.display()))?;
    }
    std::fs::write(path, body).map_err(|e| format!("write {}: {e}", path.display()))
}

/// Seed a config file from an embedded template if it doesn't already
/// exist. Used by the keybindings editor action so the user always sees a
/// populated file when they click through, while the runtime stays
/// defaults-only until they actually customise something.
pub fn ensure_file_exists(path: &std::path::Path, template: &str) -> std::io::Result<()> {
    if path.exists() {
        return Ok(());
    }
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::write(path, template)
}

/// Open a file in the user's editor / default app. Best-effort:
/// returns `Ok(())` if a launcher was spawned; the actual editor may
/// still fail asynchronously, which we leave to the user to notice.
pub fn open_in_editor(path: &std::path::Path) -> std::io::Result<()> {
    #[cfg(target_os = "macos")]
    {
        std::process::Command::new("open").arg(path).spawn()?;
    }
    #[cfg(target_os = "windows")]
    {
        std::process::Command::new("cmd")
            .args(["/C", "start", ""])
            .arg(path)
            .spawn()?;
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        // Prefer xdg-open so the system default app launches (a GUI text
        // editor for files, a file manager for directories). Only fall
        // back to $VISUAL/$EDITOR when running headless (no display server),
        // where xdg-open would silently fail or open the wrong thing.
        let has_display =
            std::env::var_os("DISPLAY").is_some() || std::env::var_os("WAYLAND_DISPLAY").is_some();
        if has_display {
            std::process::Command::new("xdg-open").arg(path).spawn()?;
        } else if let Some(editor) =
            std::env::var_os("VISUAL").or_else(|| std::env::var_os("EDITOR"))
        {
            std::process::Command::new(editor).arg(path).spawn()?;
        } else {
            // Headless with no editor configured — best effort.
            std::process::Command::new("xdg-open").arg(path).spawn()?;
        }
    }
    Ok(())
}
