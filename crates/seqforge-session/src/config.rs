//! Reading and writing SeqForge's settings and theme files by **dotted key** —
//! the engine behind `seqforge config-list/get/set/reset/scheme`, and the
//! shared description of what the Settings dialog edits.
//!
//! ## Key namespaces
//!
//! - **Settings** are `settings.toml`'s keys, unprefixed: `font.sequence_size`,
//!   `editor.label_overflow`, `translation.continue_to_stop`, `theme`, …
//! - **Colors** are one theme's palette, prefixed `colors.`:
//!   `colors.bases.A`, `colors.ui.cut_site`, `colors.features.cds`,
//!   `colors.translation.text`, … A theme is chosen with `--theme NAME` (default:
//!   the active theme).
//!
//! ## Why trees, not the typed `Theme`
//!
//! `Settings` is plain serde and lives in this crate, so a settings edit is
//! validated by deserialising the real type. The theme's color type wraps an
//! egui `Color32`, so it stays in the app; here the palette is edited as a TOML
//! tree validated against [`THEME_KEYS`] (every key + whether it is a color or
//! an opacity). The app has a test that this list matches its typed `Theme`
//! exactly, so the two cannot drift.
//!
//! ## Files
//!
//! Like the dialog, an edit writes the **whole** effective file: `settings.toml`
//! in full, and a theme file as built-in ∪ overrides (a sparse theme file would
//! make the app fall back to the *dark* defaults for every omitted key, which is
//! wrong for a light theme). A theme equal to its built-in has its file deleted.

use std::path::{Path, PathBuf};

use seqforge_core::{ConfigEntry, DispatchError, ThemeInfo};
use toml::{Table, Value};

use crate::enzyme_lists::config_dir;
use crate::settings::Settings;

/// The shipped palettes (also what the app embeds — one copy, here).
pub const DEFAULT_DARK: &str = include_str!("defaults/default-dark.toml");
pub const DEFAULT_LIGHT: &str = include_str!("defaults/default-light.toml");
pub const BUILTIN_THEMES: &[&str] = &["default-dark", "default-light"];

/// The settings sections that make up a theme's look-and-feel (`[view.<section>]`
/// in a theme file; see [`crate::settings::ViewSettings`]).
pub const VIEW_SECTIONS: [&str; 5] = ["font", "editor", "minimap", "translation", "peptide"];

/// How a theme key's value is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum KeyKind {
    /// `#RRGGBB` or `#RRGGBBAA`.
    Color,
    /// A fraction `0.1..=1.0`.
    Opacity,
}

/// Every key of a theme palette (without the `colors.` prefix), its kind, and the
/// value used when neither the theme file nor the built-in file sets it (`None` =
/// an optional color that simply is not set). Feature colors are not theme keys:
/// they live in the feature-kinds table.
pub const THEME_KEYS: &[(&str, KeyKind, Option<&str>)] = &[
    ("bases.A", KeyKind::Color, None),
    ("bases.T", KeyKind::Color, None),
    ("bases.G", KeyKind::Color, None),
    ("bases.C", KeyKind::Color, None),
    ("bases.other", KeyKind::Color, None),
    ("bases.top", KeyKind::Color, None),
    ("bases.bottom", KeyKind::Color, None),
    ("bases.bottom_opacity", KeyKind::Opacity, Some("0.65")),
    ("ui.selection", KeyKind::Color, None),
    ("ui.cursor", KeyKind::Color, None),
    ("ui.cut_site", KeyKind::Color, None),
    ("ui.cut_label", KeyKind::Color, None),
    ("ui.cut_hover", KeyKind::Color, None),
    ("ui.sequence_bg", KeyKind::Color, None),
    ("ui.strand_rail", KeyKind::Color, None),
    ("ui.strand_label", KeyKind::Color, None),
    ("ui.label_text", KeyKind::Color, None),
    ("ui.label_text_alt", KeyKind::Color, None),
    ("ui.ruler_text", KeyKind::Color, None),
    ("ui.numbering_text", KeyKind::Color, None),
    ("ui.numbering_framework", KeyKind::Color, None),
    ("ui.numbering_cdr1", KeyKind::Color, None),
    ("ui.numbering_cdr2", KeyKind::Color, None),
    ("ui.numbering_cdr3", KeyKind::Color, None),
    ("ui.numbering_constant_1", KeyKind::Color, None),
    ("ui.numbering_constant_2", KeyKind::Color, None),
    ("ui.numbering_constant_3", KeyKind::Color, None),
    ("ui.numbering_constant_4", KeyKind::Color, None),
    ("ui.liability_high", KeyKind::Color, None),
    ("ui.liability_medium", KeyKind::Color, None),
    ("ui.liability_low", KeyKind::Color, None),
    ("ui.liability_info", KeyKind::Color, None),
    ("ui.mutation_constant", KeyKind::Color, None),
    ("ui.mutation_germline", KeyKind::Color, None),
    ("ui.mismatch", KeyKind::Color, None),
    ("ui.hover_wash", KeyKind::Color, None),
    ("ui.danger", KeyKind::Color, None),
    ("ui.danger_hover", KeyKind::Color, None),
    ("ui.warn", KeyKind::Color, None),
    ("ui.error", KeyKind::Color, None),
    ("ui.methyl_blocked", KeyKind::Color, None),
    ("strand.forward", KeyKind::Color, None),
    ("strand.reverse", KeyKind::Color, None),
    ("strand.unknown", KeyKind::Color, None),
    ("minimap.viewport", KeyKind::Color, None),
    ("minimap.selection", KeyKind::Color, None),
    ("minimap.cursor", KeyKind::Color, None),
    ("translation.stop", KeyKind::Color, None),
    ("translation.start", KeyKind::Color, None),
    ("translation.orf_forward", KeyKind::Color, None),
    ("translation.orf_reverse", KeyKind::Color, None),
    ("peptide.hydrophobic", KeyKind::Color, None),
    ("peptide.polar", KeyKind::Color, None),
    ("peptide.positive", KeyKind::Color, None),
    ("peptide.negative", KeyKind::Color, None),
    ("peptide.unknown", KeyKind::Color, None),
    ("peptide.non_natural", KeyKind::Color, None),
    ("peptide.branch", KeyKind::Color, None),
    ("peptide.modification", KeyKind::Color, None),
    ("peptide.bond", KeyKind::Color, None),
    ("peptide.terminus", KeyKind::Color, None),
    ("translation.text", KeyKind::Color, None),
    ("interface.panel", KeyKind::Color, None),
    ("interface.window", KeyKind::Color, None),
    ("interface.input", KeyKind::Color, None),
    ("interface.stripe", KeyKind::Color, None),
    ("interface.button", KeyKind::Color, None),
    ("interface.button_hover", KeyKind::Color, None),
    ("interface.button_active", KeyKind::Color, None),
    ("interface.border", KeyKind::Color, None),
    ("interface.text", KeyKind::Color, None),
    ("interface.accent", KeyKind::Color, None),
    ("diff.add_bg", KeyKind::Color, None),
    ("diff.del_bg", KeyKind::Color, None),
    ("diff.del_line", KeyKind::Color, None),
];

// ── Where the GUI lives ───────────────────────────────────────────────────────

/// File recording the path of the SeqForge GUI executable. The app writes it
/// every time it starts (and on `--install-cli`), so the `seqforge` command — which
/// the Windows installer copies somewhere else entirely — can still find the app
/// to launch (`seqforge gui`).
pub fn app_path_file() -> PathBuf {
    config_dir().join("app-path.txt")
}

/// Record `exe` as the GUI location. A no-op when it is already recorded, so the
/// app can call this on every start without touching the disk.
pub fn record_app_path(exe: &Path) -> std::io::Result<()> {
    record_app_path_in(&app_path_file(), exe)
}

fn record_app_path_in(file: &Path, exe: &Path) -> std::io::Result<()> {
    let text = exe.display().to_string();
    if std::fs::read_to_string(file).is_ok_and(|s| s.trim() == text) {
        return Ok(());
    }
    if let Some(parent) = file.parent() {
        std::fs::create_dir_all(parent)?;
    }
    std::fs::write(file, text)
}

/// The recorded GUI location, if one was recorded and still exists.
pub fn recorded_app_path() -> Option<PathBuf> {
    recorded_app_path_in(&app_path_file())
}

fn recorded_app_path_in(file: &Path) -> Option<PathBuf> {
    let p = PathBuf::from(std::fs::read_to_string(file).ok()?.trim());
    p.is_file().then_some(p)
}

// ── Color schemes ────────────────────────────────────────────────────────────

/// A ready-made way to color A/T/G/C. Applying one just sets the four base
/// colors (each can be tuned afterwards); `Monochrome` restores the theme's own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BaseScheme {
    /// The theme's own (single-ink) letters.
    Monochrome,
    /// G and C green, A and T red — GC content at a glance.
    GcContent,
    /// Purines (A, G) one color, pyrimidines (C, T) another.
    PurinePyrimidine,
    /// The classic sequencing-trace colors: A green, C blue, T red, G black
    /// (light gray on a dark palette, where black would vanish).
    Sanger,
}

impl BaseScheme {
    pub const ALL: [BaseScheme; 4] = [
        BaseScheme::Monochrome,
        BaseScheme::GcContent,
        BaseScheme::PurinePyrimidine,
        BaseScheme::Sanger,
    ];

    pub fn label(self) -> &'static str {
        match self {
            BaseScheme::Monochrome => "Monochrome",
            BaseScheme::GcContent => "GC content",
            BaseScheme::PurinePyrimidine => "Purine / pyrimidine",
            BaseScheme::Sanger => "Sanger",
        }
    }

    pub fn hint(self) -> &'static str {
        match self {
            BaseScheme::Monochrome => "One ink for every base (the theme default)",
            BaseScheme::GcContent => "G and C green; A and T/U red",
            BaseScheme::PurinePyrimidine => {
                "A and G (purines) one color; C and T/U (pyrimidines) another"
            }
            BaseScheme::Sanger => "A green, C blue, T red, G black (light gray on dark)",
        }
    }

    /// The name accepted on the command line (`config-scheme NAME`), forgiving
    /// about case and separators.
    pub fn parse(name: &str) -> Option<BaseScheme> {
        let n: String = name
            .trim()
            .to_ascii_lowercase()
            .chars()
            .filter(|c| c.is_ascii_alphanumeric())
            .collect();
        match n.as_str() {
            "monochrome" | "mono" | "default" | "none" => Some(BaseScheme::Monochrome),
            "gc" | "gccontent" => Some(BaseScheme::GcContent),
            "purinepyrimidine" | "purpyr" | "py" => Some(BaseScheme::PurinePyrimidine),
            "sanger" => Some(BaseScheme::Sanger),
            _ => None,
        }
    }

    /// `[A, T, G, C]` for this scheme; `None` for `Monochrome`, which comes from
    /// the theme. Chosen separately for dark and light palettes so each stays
    /// legible on its background.
    pub fn rgb(self, dark: bool) -> Option<[[u8; 3]; 4]> {
        Some(match (self, dark) {
            (BaseScheme::Monochrome, _) => return None,
            (BaseScheme::GcContent, true) => {
                let (at, gc) = ([0xF0, 0x60, 0x5D], [0x5F, 0xD0, 0x68]);
                [at, at, gc, gc]
            }
            (BaseScheme::GcContent, false) => {
                let (at, gc) = ([0xD9, 0x30, 0x25], [0x1E, 0x8E, 0x3E]);
                [at, at, gc, gc]
            }
            (BaseScheme::PurinePyrimidine, true) => {
                let (pu, py) = ([0xF5, 0xA6, 0x23], [0x4F, 0xA8, 0xF0]);
                [pu, py, pu, py]
            }
            (BaseScheme::PurinePyrimidine, false) => {
                let (pu, py) = ([0xC2, 0x6A, 0x00], [0x1A, 0x66, 0xCC]);
                [pu, py, pu, py]
            }
            (BaseScheme::Sanger, true) => [
                [0x4C, 0xC9, 0x5C],
                [0xF0, 0x58, 0x5A],
                [0xD8, 0xD8, 0xD8],
                [0x4F, 0x8D, 0xF5],
            ],
            (BaseScheme::Sanger, false) => [
                [0x1E, 0x8E, 0x3E],
                [0xD9, 0x30, 0x25],
                [0x14, 0x14, 0x14],
                [0x1A, 0x66, 0xCC],
            ],
        })
    }
}

/// WCAG relative luminance of an sRGB color (0 = black, 1 = white).
pub fn relative_luminance(rgb: [u8; 3]) -> f32 {
    let lin = |x: u8| {
        let v = x as f32 / 255.0;
        if v <= 0.03928 {
            v / 12.92
        } else {
            ((v + 0.055) / 1.055).powf(2.4)
        }
    };
    0.2126 * lin(rgb[0]) + 0.7152 * lin(rgb[1]) + 0.0722 * lin(rgb[2])
}

/// Normalise a color argument to `#RRGGBB` / `#RRGGBBAA` (uppercase), or `None`.
pub fn normalize_hex(s: &str) -> Option<String> {
    let t = s.trim();
    let t = t.strip_prefix('#').unwrap_or(t);
    (matches!(t.len(), 6 | 8) && t.chars().all(|c| c.is_ascii_hexdigit()))
        .then(|| format!("#{}", t.to_ascii_uppercase()))
}

fn rgb_of_hex(s: &str) -> Option<[u8; 3]> {
    let h = normalize_hex(s)?;
    let b = |i: usize| u8::from_str_radix(&h[i..i + 2], 16).ok();
    Some([b(1)?, b(3)?, b(5)?])
}

fn hex_of_rgb(c: [u8; 3]) -> String {
    format!("#{:02X}{:02X}{:02X}", c[0], c[1], c[2])
}

// ── Tree helpers ──────────────────────────────────────────────────────────────

pub(crate) fn merge(base: &mut Table, over: &Table) {
    for (k, v) in over {
        match (base.get_mut(k), v) {
            (Some(Value::Table(b)), Value::Table(o)) => merge(b, o),
            _ => {
                base.insert(k.clone(), v.clone());
            }
        }
    }
}

pub(crate) fn get_path<'a>(t: &'a Table, path: &[&str]) -> Option<&'a Value> {
    let (first, rest) = path.split_first()?;
    let v = t.get(*first)?;
    if rest.is_empty() {
        Some(v)
    } else {
        get_path(v.as_table()?, rest)
    }
}

pub(crate) fn set_path(t: &mut Table, path: &[&str], v: Value) {
    match path {
        [] => {}
        [last] => {
            t.insert((*last).to_string(), v);
        }
        [first, rest @ ..] => {
            let entry = t
                .entry((*first).to_string())
                .or_insert_with(|| Value::Table(Table::new()));
            if let Value::Table(sub) = entry {
                set_path(sub, rest, v);
            }
        }
    }
}

pub(crate) fn remove_path(t: &mut Table, path: &[&str]) {
    match path {
        [] => {}
        [last] => {
            t.remove(*last);
        }
        [first, rest @ ..] => {
            if let Some(Value::Table(sub)) = t.get_mut(*first) {
                remove_path(sub, rest);
            }
        }
    }
}

/// A value as the text the CLI prints and accepts back. Floats print at `f32`
/// precision — every float in the config started life as an `f32`.
pub(crate) fn show(v: &Value) -> String {
    match v {
        Value::String(s) => s.clone(),
        Value::Float(f) => format!("{}", *f as f32),
        Value::Integer(i) => i.to_string(),
        Value::Boolean(b) => b.to_string(),
        other => other.to_string(),
    }
}

/// A setting as shown to the user: the Benchling API key is never echoed, only whether it is set.
fn shown(key: &str, v: &Value) -> String {
    if key == "benchling.api_key" {
        return if v.as_str().is_some_and(|s| !s.is_empty()) { "(set)".into() } else { String::new() };
    }
    show(v)
}

/// Collect `(dotted key, leaf value)` for every non-table leaf, in order.
pub(crate) fn leaves(prefix: &str, t: &Table, out: &mut Vec<(String, Value)>) {
    for (k, v) in t {
        let key = if prefix.is_empty() {
            k.clone()
        } else {
            format!("{prefix}.{k}")
        };
        match v {
            Value::Table(sub) => leaves(&key, sub, out),
            leaf => out.push((key, leaf.clone())),
        }
    }
}

pub(crate) fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

pub(crate) fn split_key(key: &str) -> Vec<&str> {
    key.trim().split('.').collect()
}

// ── The store ─────────────────────────────────────────────────────────────────

/// Which keys `config-list` shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ListScope {
    All,
    Settings,
    Colors,
}

/// A config directory: `settings.toml` and `themes/<name>.toml` inside it.
#[derive(Debug, Clone)]
pub struct ConfigStore {
    dir: PathBuf,
}

impl ConfigStore {
    /// The user's real config directory.
    pub fn user() -> Self {
        Self { dir: config_dir() }
    }

    /// An explicit directory (tests, sandboxes).
    pub fn at(dir: impl Into<PathBuf>) -> Self {
        Self { dir: dir.into() }
    }

    pub fn dir(&self) -> &Path {
        &self.dir
    }

    pub fn settings_path(&self) -> PathBuf {
        self.dir.join("settings.toml")
    }

    pub fn keybindings_path(&self) -> PathBuf {
        self.dir.join("keybindings.toml")
    }

    pub fn themes_dir(&self) -> PathBuf {
        self.dir.join("themes")
    }

    pub fn theme_path(&self, name: &str) -> PathBuf {
        self.themes_dir().join(format!("{name}.toml"))
    }

    /// Built-in themes plus any `themes/*.toml`, sorted, without duplicates.
    pub fn theme_names(&self) -> Vec<String> {
        let mut names: Vec<String> = BUILTIN_THEMES.iter().map(|s| s.to_string()).collect();
        if let Ok(rd) = std::fs::read_dir(self.themes_dir()) {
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

    // ── settings.toml ────────────────────────────────────────────────────

    /// The settings in effect: `settings.toml`, with the active theme's `[view]`
    /// (its look-and-feel half) laid over it. A theme without one leaves
    /// `settings.toml`'s values as they are.
    pub fn load_settings(&self) -> Result<Settings, DispatchError> {
        let file = self.load_settings_file()?;
        // A theme file that cannot be read must not take the settings down with
        // it: it simply contributes no view.
        let overlay = self
            .theme_trees(&file.theme)
            .map(|t| t.1)
            .unwrap_or_default();
        let Some(Value::Table(view)) = overlay.get("view") else {
            return Ok(file);
        };
        let mut tree = Self::settings_tree(&file)?;
        merge(&mut tree, view);
        Value::Table(tree)
            .try_into()
            .map_err(|e| invalid(format!("theme {:?}, [view]: {e}", file.theme)))
    }

    /// `settings.toml` alone; a missing file is the defaults, a malformed one an
    /// error.
    fn load_settings_file(&self) -> Result<Settings, DispatchError> {
        let path = self.settings_path();
        match std::fs::read_to_string(&path) {
            Ok(body) => {
                toml::from_str(&body).map_err(|e| invalid(format!("{}: {e}", path.display())))
            }
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Settings::default()),
            Err(e) => Err(invalid(format!("{}: {e}", path.display()))),
        }
    }

    pub fn save_settings(&self, settings: &Settings) -> Result<(), DispatchError> {
        let body = toml::to_string_pretty(settings)
            .map_err(|e| invalid(format!("serialize settings: {e}")))?;
        write_file(
            &self.settings_path(),
            &format!(
                "# SeqForge settings - written by Edit > Settings... and `seqforge config-set`.\n\
                 # Change them there; hand edits are overwritten on the next change.\n\n{body}"
            ),
        )
    }

    pub(crate) fn settings_tree(s: &Settings) -> Result<Table, DispatchError> {
        Table::try_from(s).map_err(|e| invalid(format!("serialize settings: {e}")))
    }

    fn settings_entry(&self, key: &str, path: &[&str]) -> Result<ConfigEntry, DispatchError> {
        let tree = Self::settings_tree(&self.load_settings()?)?;
        let default = Self::settings_tree(&Settings::default())?;
        let v = get_path(&tree, path)
            .filter(|v| !v.is_table())
            .ok_or_else(|| unknown_key(key))?;
        Ok(ConfigEntry {
            key: key.to_string(),
            value: Some(shown(key, v)),
            is_default: get_path(&default, path) == Some(v),
        })
    }

    fn settings_write(&self, key: &str, path: &[&str], new: Value) -> Result<(), DispatchError> {
        let mut tree = Self::settings_tree(&self.load_settings()?)?;
        set_path(&mut tree, path, new);
        // Validate by deserialising the real type: enums, field names, types.
        let settings: Settings = Value::Table(tree)
            .try_into()
            .map_err(|e| invalid(format!("{key}: {e}")))?;
        if key == "theme" && !self.theme_names().contains(&settings.theme) {
            return Err(invalid(format!(
                "no theme called {:?} (themes: {})",
                settings.theme,
                self.theme_names().join(", ")
            )));
        }
        self.save_settings(&settings)?;
        // A look-and-feel key is part of the theme: when the active theme carries
        // its own view, it follows, so the change is what the app then shows.
        if VIEW_SECTIONS.contains(&path[0]) {
            self.sync_theme_view(&settings)?;
        }
        Ok(())
    }

    fn view_tree(settings: &Settings) -> Result<Table, DispatchError> {
        let tree = Self::settings_tree(settings)?;
        let mut view = Table::new();
        for sec in VIEW_SECTIONS {
            if let Some(v) = tree.get(sec) {
                view.insert(sec.to_string(), v.clone());
            }
        }
        Ok(view)
    }

    /// Bring the active theme's `[view]` (if it has one) up to `settings`.
    fn sync_theme_view(&self, settings: &Settings) -> Result<(), DispatchError> {
        let (builtin, mut overlay) = self.theme_trees(&settings.theme)?;
        if !overlay.contains_key("view") {
            return Ok(());
        }
        overlay.insert("view".to_string(), Value::Table(Self::view_tree(settings)?));
        self.theme_persist(&settings.theme, &builtin, &overlay)
    }

    // ── themes ───────────────────────────────────────────────────────────

    fn theme_name(&self, theme: Option<&str>) -> Result<String, DispatchError> {
        match theme.map(str::trim).filter(|t| !t.is_empty()) {
            Some(t) => Ok(t.to_string()),
            None => Ok(self.load_settings_file()?.theme),
        }
    }

    /// `(built-in tree, overrides tree)` for a theme. A name with no built-in is
    /// based on the dark palette, as the app does.
    fn theme_trees(&self, name: &str) -> Result<(Table, Table), DispatchError> {
        let builtin: Table = toml::from_str(if name == "default-light" {
            DEFAULT_LIGHT
        } else {
            DEFAULT_DARK
        })
        .expect("embedded theme is valid TOML");
        let path = self.theme_path(name);
        let overlay = match std::fs::read_to_string(&path) {
            Ok(body) => toml::from_str::<Table>(&body)
                .map_err(|e| invalid(format!("{}: {e}", path.display())))?,
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Table::new(),
            Err(e) => return Err(invalid(format!("{}: {e}", path.display()))),
        };
        Ok((builtin, overlay))
    }

    /// Write `builtin ∪ overlay` as the theme file — or delete the file when that
    /// equals the built-in (nothing customized).
    fn theme_persist(
        &self,
        name: &str,
        builtin: &Table,
        overlay: &Table,
    ) -> Result<(), DispatchError> {
        let mut merged = builtin.clone();
        merge(&mut merged, overlay);
        let path = self.theme_path(name);
        if &merged == builtin {
            return match std::fs::remove_file(&path) {
                Ok(()) => Ok(()),
                Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(()),
                Err(e) => Err(invalid(format!("remove {}: {e}", path.display()))),
            };
        }
        let body = toml::to_string_pretty(&merged)
            .map_err(|e| invalid(format!("serialize theme: {e}")))?;
        write_file(&path, &body)
    }

    /// Resolve a `colors.*` key to `(path within the theme, kind, default)`.
    pub(crate) fn theme_key(key: &str) -> Result<(Vec<String>, KeyKind, Option<&'static str>), DispatchError> {
        let rest = key
            .trim()
            .strip_prefix("colors.")
            .ok_or_else(|| unknown_key(key))?;
        if let Some((_, kind, default)) = THEME_KEYS.iter().find(|(k, ..)| *k == rest) {
            return Ok((rest.split('.').map(String::from).collect(), *kind, *default));
        }
        // Feature colors live in the feature-kinds table, not in a theme.
        if rest.starts_with("features.") {
            return Err(DispatchError::InvalidInput(format!(
                "{key}: feature colors are set per kind — use `feature-kind-set --key <KIND> --color #RRGGBB [--color-light #RRGGBB]` (see `feature-kinds`)"
            )));
        }
        Err(unknown_key(key))
    }

    fn theme_entry(
        key: &str,
        path: &[String],
        default: Option<&str>,
        builtin: &Table,
        effective: &Table,
    ) -> ConfigEntry {
        let p: Vec<&str> = path.iter().map(String::as_str).collect();
        let value = get_path(effective, &p)
            .map(show)
            .or_else(|| default.map(String::from));
        let builtin_value = get_path(builtin, &p)
            .map(show)
            .or_else(|| default.map(String::from));
        ConfigEntry {
            key: key.to_string(),
            is_default: value == builtin_value,
            value,
        }
    }

    // ── theme files: save, delete, export, import ────────────────────────

    /// The active theme and every theme available.
    pub fn themes_info(&self) -> Result<(String, Vec<ThemeInfo>), DispatchError> {
        let active = self.load_settings_file()?.theme;
        let themes = self
            .theme_names()
            .into_iter()
            .map(|name| ThemeInfo {
                builtin: BUILTIN_THEMES.contains(&name.as_str()),
                name,
            })
            .collect();
        Ok((active, themes))
    }

    fn check_theme_name(name: &str) -> Result<String, DispatchError> {
        let n = name.trim();
        let ok = !n.is_empty()
            && n.chars().count() <= 64
            && !n.starts_with('.')
            && n.chars()
                .all(|c| c.is_alphanumeric() || matches!(c, ' ' | '_' | '-' | '.'));
        if ok {
            Ok(n.to_string())
        } else {
            Err(invalid(format!(
                "{name:?} is not a usable theme name (letters, digits, spaces, _ - . ; up to 64)"
            )))
        }
    }

    fn require_theme(&self, name: &str) -> Result<(), DispatchError> {
        if self.theme_names().iter().any(|n| n == name) {
            Ok(())
        } else {
            Err(invalid(format!(
                "no theme called {name:?} (themes: {})",
                self.theme_names().join(", ")
            )))
        }
    }

    /// A theme as one complete, portable table: the built-in palette with the
    /// theme's overrides on top, plus the **whole** look-and-feel (`view`) — the
    /// theme's own where it has one, otherwise the settings in `settings.toml`. A
    /// file written from it needs nothing else to reproduce the look.
    pub fn theme_bundle(&self, theme: Option<&str>) -> Result<Table, DispatchError> {
        let name = self.theme_name(theme)?;
        self.require_theme(&name)?;
        let (builtin, overlay) = self.theme_trees(&name)?;
        let mut merged = builtin;
        merge(&mut merged, &overlay);
        let mut tree = Self::settings_tree(&self.load_settings_file()?)?;
        if let Some(Value::Table(v)) = overlay.get("view") {
            merge(&mut tree, v);
        }
        let mut view = Table::new();
        for sec in VIEW_SECTIONS {
            if let Some(v) = tree.get(sec) {
                view.insert(sec.to_string(), v.clone());
            }
        }
        merged.insert("view".to_string(), Value::Table(view));
        merged.remove("features"); // legacy; feature colors live in the kinds table
        Ok(merged)
    }

    fn write_theme_table(path: &Path, label: &str, table: &Table) -> Result<(), DispatchError> {
        let body =
            toml::to_string_pretty(table).map_err(|e| invalid(format!("serialize theme: {e}")))?;
        write_file(
            path,
            &format!(
                "# SeqForge theme \"{label}\": colors ([bases], [ui], [interface], ...) and\n\
                 # look-and-feel ([view.*]). Copy this file into another machine's\n\
                 # themes folder (or `seqforge theme-import` it) to bring the whole look.\n\n{body}"
            ),
        )
    }

    /// `theme-save`: copy a theme (default: the active one) to a new name.
    pub fn theme_save(&self, name: &str, from: Option<&str>) -> Result<(), DispatchError> {
        let name = Self::check_theme_name(name)?;
        if self.theme_names().contains(&name) {
            return Err(invalid(format!(
                "a theme called {name:?} already exists; choose another name"
            )));
        }
        let bundle = self.theme_bundle(from)?;
        Self::write_theme_table(&self.theme_path(&name), &name, &bundle)
    }

    /// `theme-delete`: remove one of the user's themes. If it was the active
    /// theme, the active theme becomes `default-dark`.
    pub fn theme_delete(&self, name: &str) -> Result<(), DispatchError> {
        let name = name.trim();
        if BUILTIN_THEMES.contains(&name) {
            return Err(invalid(format!(
                "{name:?} is a built-in theme and cannot be deleted"
            )));
        }
        let path = self.theme_path(name);
        if !path.is_file() {
            return Err(invalid(format!("no theme of yours called {name:?}")));
        }
        std::fs::remove_file(&path)
            .map_err(|e| invalid(format!("remove {}: {e}", path.display())))?;
        if self.load_settings_file()?.theme == name {
            self.settings_write("theme", &["theme"], Value::String("default-dark".into()))?;
        }
        Ok(())
    }

    /// `theme-export`: write a theme as one portable file.
    pub fn theme_export(&self, theme: Option<&str>, path: &Path) -> Result<(), DispatchError> {
        let name = self.theme_name(theme)?;
        let bundle = self.theme_bundle(Some(&name))?;
        Self::write_theme_table(path, &name, &bundle)
    }

    /// `theme-import`: validate a theme file and add it as one of the user's.
    pub fn theme_import(&self, path: &Path, name: Option<&str>) -> Result<String, DispatchError> {
        let body = std::fs::read_to_string(path)
            .map_err(|e| invalid(format!("{}: {e}", path.display())))?;
        let table: Table =
            toml::from_str(&body).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
        Self::validate_theme_table(&table)
            .map_err(|e| invalid(format!("{}: {}", path.display(), e)))?;
        let stem = path
            .file_stem()
            .and_then(|s| s.to_str())
            .unwrap_or("imported");
        let name = Self::check_theme_name(name.unwrap_or(stem))?;
        if BUILTIN_THEMES.contains(&name.as_str()) || self.theme_names().contains(&name) {
            return Err(invalid(format!(
                "a theme called {name:?} already exists; give the import another name (--name)"
            )));
        }
        Self::write_theme_table(&self.theme_path(&name), &name, &table)?;
        Ok(name)
    }

    /// Check a theme file's keys and values against the schema, so a bad file is
    /// refused whole rather than half-applied.
    pub(crate) fn validate_theme_table(t: &Table) -> Result<(), String> {
        const SECTIONS: [&str; 9] = [
            "bases",
            "ui",
            "strand",
            "minimap",
            "translation",
            "diff",
            "interface",
            "view",
            "features",
        ];
        for (k, v) in t {
            if !SECTIONS.contains(&k.as_str()) {
                return Err(format!("unknown section [{k}]"));
            }
            if k == "features" {
                continue; // legacy, ignored
            }
            let Value::Table(sub) = v else {
                return Err(format!("[{k}] must be a table"));
            };
            if k == "view" {
                Self::validate_view(sub)?;
                continue;
            }
            let mut flat = Vec::new();
            leaves(k, sub, &mut flat);
            for (key, val) in flat {
                let full = format!("colors.{key}");
                let (_, kind, _) = Self::theme_key(&full).map_err(|e| e.to_string())?;
                let ok = match kind {
                    KeyKind::Color => val.as_str().and_then(normalize_hex).is_some(),
                    KeyKind::Opacity => val.as_float().is_some_and(|f| (0.1..=1.0).contains(&f)),
                };
                if !ok {
                    return Err(format!("{key}: {} is not a valid value", show(&val)));
                }
            }
        }
        Ok(())
    }

    fn validate_view(view: &Table) -> Result<(), String> {
        let mut tree = Self::settings_tree(&Settings::default()).map_err(|e| e.to_string())?;
        let defaults = tree.clone();
        let mut flat = Vec::new();
        leaves("", view, &mut flat);
        for (key, _) in &flat {
            let path = split_key(key);
            let known = VIEW_SECTIONS.contains(&path[0])
                && get_path(&defaults, &path).is_some_and(|v| !v.is_table());
            if !known {
                return Err(format!("unknown view setting [view] {key}"));
            }
        }
        merge(&mut tree, view);
        Value::Table(tree)
            .try_into::<Settings>()
            .map(|_| ())
            .map_err(|e| format!("[view]: {e}"))
    }

    // ── verbs ────────────────────────────────────────────────────────────

    /// `config-list`.
    pub fn list(
        &self,
        theme: Option<&str>,
        scope: ListScope,
    ) -> Result<Vec<ConfigEntry>, DispatchError> {
        let mut out = Vec::new();
        if scope != ListScope::Colors {
            let tree = Self::settings_tree(&self.load_settings()?)?;
            let default = Self::settings_tree(&Settings::default())?;
            let mut flat = Vec::new();
            leaves("", &tree, &mut flat);
            for (key, v) in flat {
                let path = split_key(&key);
                out.push(ConfigEntry {
                    is_default: get_path(&default, &path) == Some(&v),
                    value: Some(shown(&key, &v)),
                    key,
                });
            }
        }
        if scope != ListScope::Settings {
            let name = self.theme_name(theme)?;
            let (builtin, overlay) = self.theme_trees(&name)?;
            let mut effective = builtin.clone();
            merge(&mut effective, &overlay);
            for (rest, _, default) in THEME_KEYS {
                let path: Vec<String> = rest.split('.').map(String::from).collect();
                out.push(Self::theme_entry(
                    &format!("colors.{rest}"),
                    &path,
                    *default,
                    &builtin,
                    &effective,
                ));
            }
        }
        Ok(out)
    }

    /// `config-get`.
    pub fn get(&self, key: &str, theme: Option<&str>) -> Result<ConfigEntry, DispatchError> {
        if key.trim().starts_with("colors.") {
            let (path, _, default) = Self::theme_key(key)?;
            let name = self.theme_name(theme)?;
            let (builtin, overlay) = self.theme_trees(&name)?;
            let mut effective = builtin.clone();
            merge(&mut effective, &overlay);
            Ok(Self::theme_entry(
                key.trim(),
                &path,
                default,
                &builtin,
                &effective,
            ))
        } else {
            self.settings_entry(key.trim(), &split_key(key))
        }
    }

    /// `config-set`.
    pub fn set(
        &self,
        key: &str,
        value: &str,
        theme: Option<&str>,
    ) -> Result<ConfigEntry, DispatchError> {
        if key.trim().starts_with("colors.") {
            let (path, kind, _) = Self::theme_key(key)?;
            let new = match kind {
                KeyKind::Color => Value::String(normalize_hex(value).ok_or_else(|| {
                    invalid(format!(
                        "{value:?} is not a color; use #RRGGBB or #RRGGBBAA"
                    ))
                })?),
                KeyKind::Opacity => {
                    let f: f64 = value
                        .trim()
                        .parse()
                        .map_err(|_| invalid(format!("{value:?} is not a number")))?;
                    if !(0.1..=1.0).contains(&f) {
                        return Err(invalid("opacity must be between 0.1 and 1.0"));
                    }
                    Value::Float(f)
                }
            };
            let name = self.theme_name(theme)?;
            let (builtin, mut overlay) = self.theme_trees(&name)?;
            let p: Vec<&str> = path.iter().map(String::as_str).collect();
            set_path(&mut overlay, &p, new);
            self.theme_persist(&name, &builtin, &overlay)?;
        } else {
            let k = key.trim();
            let path = split_key(k);
            let current = self.settings_entry(k, &path)?;
            // Parse the text as the same kind of value the key already holds.
            let tree = Self::settings_tree(&self.load_settings()?)?;
            let existing = get_path(&tree, &path).expect("entry exists");
            let new = match existing {
                Value::Boolean(_) => Value::Boolean(
                    value
                        .trim()
                        .parse()
                        .map_err(|_| invalid(format!("{k}: expected true or false")))?,
                ),
                Value::Integer(_) => Value::Integer(
                    value
                        .trim()
                        .parse()
                        .map_err(|_| invalid(format!("{k}: expected a whole number")))?,
                ),
                Value::Float(_) => {
                    let f: f64 = value
                        .trim()
                        .parse()
                        .map_err(|_| invalid(format!("{k}: expected a number")))?;
                    if !f.is_finite() {
                        return Err(invalid(format!("{k}: expected a finite number")));
                    }
                    Value::Float(f)
                }
                _ => Value::String(value.to_string()),
            };
            let _ = current;
            self.settings_write(k, &path, new)?;
        }
        self.get(key, theme)
    }

    /// `config-reset`: back to the built-in value.
    pub fn reset(&self, key: &str, theme: Option<&str>) -> Result<ConfigEntry, DispatchError> {
        if key.trim().starts_with("colors.") {
            let (path, _, _) = Self::theme_key(key)?;
            let name = self.theme_name(theme)?;
            let (builtin, mut overlay) = self.theme_trees(&name)?;
            let p: Vec<&str> = path.iter().map(String::as_str).collect();
            remove_path(&mut overlay, &p);
            self.theme_persist(&name, &builtin, &overlay)?;
        } else {
            let k = key.trim();
            let path = split_key(k);
            self.settings_entry(k, &path)?; // unknown keys error here
            let default = Self::settings_tree(&Settings::default())?;
            let v = get_path(&default, &path)
                .expect("default has every key")
                .clone();
            self.settings_write(k, &path, v)?;
        }
        self.get(key, theme)
    }

    /// `config-scheme`: set A/T/G/C from a [`BaseScheme`].
    pub fn set_scheme(
        &self,
        scheme: &str,
        theme: Option<&str>,
    ) -> Result<Vec<ConfigEntry>, DispatchError> {
        let scheme = BaseScheme::parse(scheme).ok_or_else(|| {
            invalid(format!(
                "unknown scheme {scheme:?} (monochrome, gc-content, purine-pyrimidine, sanger)"
            ))
        })?;
        let name = self.theme_name(theme)?;
        let (builtin, mut overlay) = self.theme_trees(&name)?;
        let dark = get_path(&builtin, &["bases", "A"])
            .and_then(Value::as_str)
            .and_then(rgb_of_hex)
            .is_none_or(|rgb| relative_luminance(rgb) > 0.5);
        let bases = ["A", "T", "G", "C"];
        match scheme.rgb(dark) {
            Some(cols) => {
                for (b, c) in bases.iter().zip(cols) {
                    set_path(&mut overlay, &["bases", b], Value::String(hex_of_rgb(c)));
                }
            }
            None => {
                for b in bases {
                    remove_path(&mut overlay, &["bases", b]);
                }
            }
        }
        self.theme_persist(&name, &builtin, &overlay)?;
        bases
            .iter()
            .map(|b| self.get(&format!("colors.bases.{b}"), theme))
            .collect()
    }
}

fn unknown_key(key: &str) -> DispatchError {
    invalid(format!(
        "unknown configuration key {key:?}; `seqforge config-list` shows them all"
    ))
}

fn write_file(path: &Path, body: &str) -> Result<(), DispatchError> {
    if let Some(parent) = path.parent() {
        std::fs::create_dir_all(parent)
            .map_err(|e| invalid(format!("create {}: {e}", parent.display())))?;
    }
    std::fs::write(path, body).map_err(|e| invalid(format!("write {}: {e}", path.display())))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sandbox(tag: &str) -> ConfigStore {
        let mut p = std::env::temp_dir();
        p.push(format!(
            "seqforge-config-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&p);
        ConfigStore::at(p)
    }

    fn value(e: &ConfigEntry) -> &str {
        e.value.as_deref().unwrap_or("<unset>")
    }

    #[test]
    fn settings_get_set_reset_round_trip_through_the_typed_schema() {
        let s = sandbox("settings");
        let e = s.get("font.sequence_size", None).unwrap();
        assert_eq!(value(&e), "13");
        assert!(e.is_default);

        let e = s.set("font.sequence_size", "15.5", None).unwrap();
        assert_eq!(value(&e), "15.5");
        assert!(!e.is_default);
        // The file is real, complete, and re-loads through the typed schema.
        let loaded = s.load_settings().unwrap();
        assert!((loaded.font.sequence_size - 15.5).abs() < 1e-6);
        assert!(loaded.editor.left_margin > 0.0, "other keys written too");

        let e = s.reset("font.sequence_size", None).unwrap();
        assert_eq!(value(&e), "13");
        assert!(e.is_default);
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn the_benchling_key_is_saved_but_never_echoed() {
        let s = sandbox("benchling");
        assert_eq!(value(&s.set("benchling.tenant", "acme", None).unwrap()), "acme");
        let e = s.set("benchling.api_key", "sk_secret", None).unwrap();
        assert_eq!(value(&e), "(set)", "the key is not echoed back");
        assert_eq!(s.load_settings().unwrap().benchling.api_key, "sk_secret", "but it is kept");
        let all = s.list(None, ListScope::Settings).unwrap();
        assert!(all.iter().all(|e| !value(e).contains("sk_secret")), "config-list hides it");
        assert_eq!(value(&s.get("benchling.api_key", None).unwrap()), "(set)");
        let e = s.reset("benchling.api_key", None).unwrap();
        assert_eq!(value(&e), "");
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn settings_values_are_typed_and_bad_ones_change_nothing() {
        let s = sandbox("typed");
        // bool, enum, string
        assert_eq!(
            value(&s.set("inspector.follow_selection", "false", None).unwrap()),
            "false"
        );
        assert_eq!(
            value(&s.set("editor.label_overflow", "ellipsis", None).unwrap()),
            "ellipsis"
        );
        assert_eq!(
            value(&s.set("terminal.shell", "pwsh", None).unwrap()),
            "pwsh"
        );
        // Track spacing is plain words, not numbers.
        assert_eq!(
            value(&s.set("editor.track_spacing", "relaxed", None).unwrap()),
            "relaxed"
        );
        assert_eq!(
            s.load_settings().unwrap().editor.track_spacing,
            crate::settings::TrackSpacing::Relaxed
        );
        assert!(s.set("editor.track_spacing", "8", None).is_err());
        assert_eq!(
            value(&s.set("editor.cut_site_spacing", "relaxed", None).unwrap()),
            "relaxed"
        );
        assert!(s.set("editor.cut_site_spacing", "tight", None).is_err());
        // Bases per line: 0 fits the window, any other count is fixed.
        assert_eq!(s.load_settings().unwrap().editor.bases_per_line, 0);
        s.set("editor.bases_per_line", "80", None).unwrap();
        assert_eq!(s.load_settings().unwrap().editor.bases_per_line, 80);
        assert!(s.set("editor.bases_per_line", "-5", None).is_err());
        s.set("editor.rail_gap", "4", None).unwrap();
        let before = std::fs::read_to_string(s.settings_path()).unwrap();

        for (k, v) in [
            ("inspector.follow_selection", "maybe"),
            ("editor.label_overflow", "sideways"),
            ("font.sequence_size", "huge"),
            ("font.nope", "1"),
            ("no.such.key", "1"),
            ("theme", "no-such-theme"),
        ] {
            assert!(s.set(k, v, None).is_err(), "{k}={v} must be rejected");
        }
        assert_eq!(
            std::fs::read_to_string(s.settings_path()).unwrap(),
            before,
            "rejected sets leave the file untouched"
        );
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn the_active_theme_can_be_switched_to_a_builtin() {
        let s = sandbox("theme-switch");
        assert_eq!(value(&s.get("theme", None).unwrap()), "default-dark");
        s.set("theme", "default-light", None).unwrap();
        assert_eq!(s.load_settings().unwrap().theme, "default-light");
        // `colors.*` then follows the active theme.
        let a = s.get("colors.bases.A", None).unwrap();
        let dark = s.get("colors.bases.A", Some("default-dark")).unwrap();
        assert_ne!(value(&a), value(&dark));
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn colors_set_and_reset_write_a_full_theme_and_clean_up() {
        let s = sandbox("colors");
        let path = s.theme_path("default-dark");
        assert!(!path.exists());

        let e = s.set("colors.bases.A", "ff8800", None).unwrap();
        assert_eq!(value(&e), "#FF8800", "normalized");
        assert!(!e.is_default);
        // The file holds the WHOLE palette, not just the one override.
        let body = std::fs::read_to_string(&path).unwrap();
        let tree: Table = toml::from_str(&body).unwrap();
        assert_eq!(
            get_path(&tree, &["bases", "T"]).and_then(Value::as_str),
            Some("#E8E8E8"),
            "untouched colors are kept: {body}"
        );
        assert!(
            get_path(&tree, &["features"]).is_none(),
            "feature colors live in the kinds table, not the theme file: {body}"
        );

        // 8-digit (alpha) colors work; optional colors can be set from unset.
        s.set("colors.ui.selection", "#3A6EA8CC", None).unwrap();
        let e = s.get("colors.ui.cut_label", None).unwrap();
        assert_eq!(e.value, None, "optional color starts unset");
        assert!(e.is_default);
        let e = s.set("colors.ui.cut_label", "#112233", None).unwrap();
        assert_eq!(value(&e), "#112233");

        // Reset them all: the theme equals the built-in, so the file is deleted.
        for k in [
            "colors.bases.A",
            "colors.ui.selection",
            "colors.ui.cut_label",
        ] {
            let e = s.reset(k, None).unwrap();
            assert!(e.is_default, "{k}");
        }
        assert!(
            !path.exists(),
            "an all-default theme leaves no override file"
        );
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn bad_colours_and_unknown_colour_keys_are_rejected() {
        let s = sandbox("badcolors");
        for (k, v) in [
            ("colors.bases.A", "red"),
            ("colors.bases.A", "#12345"),
            ("colors.bases.bottom_opacity", "0.01"),
            ("colors.bases.bottom_opacity", "lots"),
            ("colors.nope.key", "#112233"),
            ("colors.features.bad name", "#112233"),
            ("colors.features.", "#112233"),
        ] {
            assert!(s.set(k, v, None).is_err(), "{k}={v} must be rejected");
        }
        assert!(!s.theme_path("default-dark").exists(), "nothing written");
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn feature_colours_moved_to_the_kinds_table() {
        let s = sandbox("features");
        for key in ["colors.features.primer_bind", "colors.features.cds"] {
            let err = s.set(key, "#00FF00", None).unwrap_err().to_string();
            assert!(err.contains("feature-kind-set"), "{err}");
            assert!(s.get(key, None).is_err(), "{key}");
        }
        // Nothing about features is listed or written.
        let keys: Vec<String> = s
            .list(None, ListScope::Colors)
            .unwrap()
            .into_iter()
            .map(|e| e.key)
            .collect();
        assert!(keys.iter().all(|k| !k.starts_with("colors.features.")));
        assert!(!s.theme_path("default-dark").exists());
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn opacity_is_a_number_in_range() {
        let s = sandbox("opacity");
        let e = s.get("colors.bases.bottom_opacity", None).unwrap();
        assert_eq!(value(&e), "0.65");
        assert!(e.is_default);
        let e = s.set("colors.bases.bottom_opacity", "0.4", None).unwrap();
        assert_eq!(value(&e), "0.4");
        assert!(!e.is_default);
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn schemes_set_the_four_bases_for_the_right_background() {
        let s = sandbox("schemes");
        let es = s.set_scheme("Sanger", None).unwrap();
        assert_eq!(es.len(), 4);
        // Dark theme: G is light gray.
        assert_eq!(value(&s.get("colors.bases.G", None).unwrap()), "#D8D8D8");
        // Light theme: G is near-black.
        s.set_scheme("sanger", Some("default-light")).unwrap();
        assert_eq!(
            value(&s.get("colors.bases.G", Some("default-light")).unwrap()),
            "#141414"
        );
        s.set_scheme("gc-content", None).unwrap();
        assert_eq!(
            value(&s.get("colors.bases.G", None).unwrap()),
            value(&s.get("colors.bases.C", None).unwrap())
        );
        // Monochrome restores the built-in letters and cleans the dark file up.
        s.set_scheme("monochrome", None).unwrap();
        assert!(s.get("colors.bases.A", None).unwrap().is_default);
        assert!(!s.theme_path("default-dark").exists());
        assert!(s.set_scheme("rainbow", None).is_err());
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn scheme_names_are_forgiving() {
        for n in [
            "Purine-Pyrimidine",
            "purine pyrimidine",
            "PURINE_PYRIMIDINE",
        ] {
            assert_eq!(
                BaseScheme::parse(n),
                Some(BaseScheme::PurinePyrimidine),
                "{n}"
            );
        }
        assert_eq!(BaseScheme::parse("GC"), Some(BaseScheme::GcContent));
        assert_eq!(BaseScheme::parse("nope"), None);
    }

    #[test]
    fn list_scopes_filter_and_cover_everything() {
        let s = sandbox("list");
        let all = s.list(None, ListScope::All).unwrap();
        let settings = s.list(None, ListScope::Settings).unwrap();
        let colors = s.list(None, ListScope::Colors).unwrap();
        assert_eq!(all.len(), settings.len() + colors.len());
        assert!(settings.iter().all(|e| !e.key.starts_with("colors.")));
        assert!(colors.iter().all(|e| e.key.starts_with("colors.")));
        assert!(settings.iter().any(|e| e.key == "font.sequence_size"));
        assert!(settings.iter().any(|e| e.key == "theme"));
        assert!(colors.len() >= THEME_KEYS.len());
        assert!(
            all.iter().all(|e| e.is_default),
            "a fresh store is all defaults"
        );
        let _ = std::fs::remove_dir_all(s.dir());
    }

    /// Every key the shipped theme files set must be a key we know how to edit —
    /// otherwise a built-in color would be invisible to `config-list`.
    #[test]
    fn every_key_in_the_shipped_themes_is_in_the_schema() {
        for body in [DEFAULT_DARK, DEFAULT_LIGHT] {
            let tree: Table = toml::from_str(body).unwrap();
            let mut flat = Vec::new();
            leaves("", &tree, &mut flat);
            for (key, _) in flat {
                if key.starts_with("features.") {
                    continue;
                }
                assert!(
                    THEME_KEYS.iter().any(|(k, ..)| *k == key),
                    "{key} is in a shipped theme but not in THEME_KEYS"
                );
            }
        }
    }

    #[test]
    fn hex_helpers() {
        assert_eq!(normalize_hex("#abc123").as_deref(), Some("#ABC123"));
        assert_eq!(normalize_hex("abc12345").as_deref(), Some("#ABC12345"));
        assert_eq!(normalize_hex("#abc"), None);
        assert_eq!(rgb_of_hex("#102030"), Some([0x10, 0x20, 0x30]));
        assert_eq!(hex_of_rgb([1, 2, 255]), "#0102FF");
        assert!(relative_luminance([255, 255, 255]) > 0.99);
        assert!(relative_luminance([0, 0, 0]) < 0.01);
    }

    #[test]
    fn the_orf_floor_is_a_whole_number_setting() {
        let s = sandbox("orffloor");
        assert_eq!(value(&s.get("translation.min_orf_aa", None).unwrap()), "30");
        assert_eq!(
            value(&s.set("translation.min_orf_aa", "75", None).unwrap()),
            "75"
        );
        assert_eq!(s.load_settings().unwrap().translation.min_orf_aa, 75);
        assert!(s.set("translation.min_orf_aa", "lots", None).is_err());
        assert!(
            s.set("translation.min_orf_aa", "-3", None).is_err(),
            "not negative"
        );
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn the_gui_location_is_recorded_once_and_ignored_when_stale() {
        let s = sandbox("apppath");
        let file = s.dir().join("app-path.txt");
        assert_eq!(recorded_app_path_in(&file), None, "nothing recorded yet");

        // A real file stands in for the executable.
        let exe = s.dir().join("fake-app.exe");
        std::fs::create_dir_all(s.dir()).unwrap();
        std::fs::write(&exe, b"x").unwrap();
        record_app_path_in(&file, &exe).unwrap();
        assert_eq!(recorded_app_path_in(&file), Some(exe.clone()));

        // Recording the same path again leaves the file untouched.
        let before = std::fs::metadata(&file).unwrap().modified().unwrap();
        record_app_path_in(&file, &exe).unwrap();
        assert_eq!(
            std::fs::metadata(&file).unwrap().modified().unwrap(),
            before
        );

        // A moved/deleted app is not offered.
        std::fs::remove_file(&exe).unwrap();
        assert_eq!(recorded_app_path_in(&file), None);
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn the_two_orf_colours_are_separate_editable_keys() {
        let s = sandbox("orfcolors");
        let fwd = s.get("colors.translation.orf_forward", None).unwrap();
        let rev = s.get("colors.translation.orf_reverse", None).unwrap();
        assert!(fwd.is_default && rev.is_default);
        assert_ne!(fwd.value, rev.value, "the directions start out different");
        // The old single key is gone.
        assert!(s.get("colors.translation.orf_wash", None).is_err());

        s.set("colors.translation.orf_forward", "#FF8800", None)
            .unwrap();
        assert_eq!(
            value(&s.get("colors.translation.orf_forward", None).unwrap()),
            "#FF8800"
        );
        assert!(
            s.get("colors.translation.orf_reverse", None)
                .unwrap()
                .is_default,
            "setting one leaves the other alone"
        );
        s.reset("colors.translation.orf_forward", None).unwrap();
        assert!(
            s.get("colors.translation.orf_forward", None)
                .unwrap()
                .is_default
        );
        let _ = std::fs::remove_dir_all(s.dir());
    }

    // ── themes carry the look: colors + view settings ───────────────────

    fn size(s: &ConfigStore) -> f32 {
        s.load_settings().unwrap().font.sequence_size
    }

    #[test]
    fn a_saved_theme_carries_its_colours_and_the_whole_view() {
        let s = sandbox("themesave");
        s.set("colors.bases.A", "#FF8800", None).unwrap();
        s.set("font.sequence_size", "17", None).unwrap();
        s.set("editor.rail_gap", "5", None).unwrap();
        s.set("colors.interface.panel", "#102030", None).unwrap();
        s.theme_save("Big print", None).unwrap();

        let body = std::fs::read_to_string(s.theme_path("Big print")).unwrap();
        let t: Table = toml::from_str(&body).unwrap();
        assert_eq!(
            get_path(&t, &["bases", "A"]).and_then(Value::as_str),
            Some("#FF8800")
        );
        assert_eq!(
            get_path(&t, &["interface", "panel"]).and_then(Value::as_str),
            Some("#102030")
        );
        // The whole view, every section, not only what was touched.
        for sec in VIEW_SECTIONS {
            assert!(
                get_path(&t, &["view", sec]).is_some(),
                "[view.{sec}] missing: {body}"
            );
        }
        assert_eq!(
            get_path(&t, &["view", "font", "sequence_size"]).and_then(Value::as_float),
            Some(17.0)
        );
        // Complete: a built-in color nobody touched is in there too.
        assert!(get_path(&t, &["strand", "forward"]).is_some());

        let (active, themes) = s.themes_info().unwrap();
        assert_eq!(active, "default-dark");
        assert!(themes.iter().any(|t| t.name == "Big print" && !t.builtin));
        assert!(themes.iter().any(|t| t.name == "default-dark" && t.builtin));
        // Names are checked and never overwritten.
        assert!(s.theme_save("Big print", None).is_err());
        assert!(s.theme_save("default-dark", None).is_err());
        assert!(s.theme_save("../evil", None).is_err());
        assert!(s.theme_save("", None).is_err());
        assert!(s.theme_save("x", Some("no such theme")).is_err());
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn choosing_a_theme_brings_its_view_and_editing_a_view_key_edits_that_theme() {
        let s = sandbox("themeview");
        s.set("font.sequence_size", "17", None).unwrap();
        s.theme_save("Big", None).unwrap();
        // Back to a normal size under the default theme...
        s.set("font.sequence_size", "13", None).unwrap();
        assert_eq!(size(&s), 13.0);
        // ...and choosing the saved theme brings its size back.
        s.set("theme", "Big", None).unwrap();
        assert_eq!(size(&s), 17.0, "the theme's own view is in effect");
        assert_eq!(value(&s.get("font.sequence_size", None).unwrap()), "17");

        // Editing a view key while it is active edits the theme, not just the file
        // that would be overridden by it.
        s.set("font.sequence_size", "19", None).unwrap();
        assert_eq!(size(&s), 19.0);
        let body = std::fs::read_to_string(s.theme_path("Big")).unwrap();
        let t: Table = toml::from_str(&body).unwrap();
        assert_eq!(
            get_path(&t, &["view", "font", "sequence_size"]).and_then(Value::as_float),
            Some(19.0)
        );
        // Reset goes back to the default size, in the theme too.
        s.reset("font.sequence_size", None).unwrap();
        assert_eq!(size(&s), 13.0);
        // The default theme was never carrying a view, so it still follows
        // settings.toml.
        s.set("theme", "default-dark", None).unwrap();
        assert_eq!(size(&s), 13.0);
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn a_theme_file_moves_to_another_machine_and_brings_everything() {
        let a = sandbox("export-a");
        a.set("colors.ui.cursor", "#00FF00", None).unwrap();
        a.set("colors.interface.accent", "#AA3377", None).unwrap();
        a.set("font.sequence_size", "21", None).unwrap();
        a.set("editor.track_spacing", "relaxed", None).unwrap();
        a.set("editor.cut_site_spacing", "compact", None).unwrap();
        let mut file = std::env::temp_dir();
        file.push(format!("seqforge-theme-{}.toml", std::process::id()));
        a.theme_export(None, &file).unwrap();

        // A different machine: an empty config directory.
        let b = sandbox("export-b");
        assert_eq!(size(&b), 13.0);
        let name = b.theme_import(&file, Some("From lab")).unwrap();
        assert_eq!(name, "From lab");
        b.set("theme", "From lab", None).unwrap();
        let eff = b.load_settings().unwrap();
        assert_eq!(eff.font.sequence_size, 21.0);
        assert_eq!(
            eff.editor.track_spacing,
            crate::settings::TrackSpacing::Relaxed
        );
        assert_eq!(
            eff.editor.cut_site_spacing,
            crate::settings::CutSiteSpacing::Compact
        );
        assert_eq!(value(&b.get("colors.ui.cursor", None).unwrap()), "#00FF00");
        assert_eq!(
            value(&b.get("colors.interface.accent", None).unwrap()),
            "#AA3377"
        );
        // Importing it again under the same name is refused, not merged.
        assert!(b.theme_import(&file, Some("From lab")).is_err());
        let _ = std::fs::remove_file(&file);
        let _ = std::fs::remove_dir_all(a.dir());
        let _ = std::fs::remove_dir_all(b.dir());
    }

    #[test]
    fn a_bad_theme_file_is_refused_whole() {
        let s = sandbox("badimport");
        let dir = s.dir().to_path_buf();
        std::fs::create_dir_all(&dir).unwrap();
        let write = |name: &str, body: &str| {
            let p = dir.join(name);
            std::fs::write(&p, body).unwrap();
            p
        };
        let cases = [
            ("unknown section", "[nope]\nx = 1\n"),
            ("not a table", "bases = 3\n"),
            ("bad color", "[bases]\nA = \"red\"\n"),
            ("unknown color key", "[ui]\nnot_a_key = \"#112233\"\n"),
            ("bad opacity", "[bases]\nbottom_opacity = 7.0\n"),
            ("unknown view key", "[view.font]\nnot_a_size = 3.0\n"),
            ("unknown view section", "[view.nope]\nx = 1\n"),
            ("wrong view type", "[view.font]\nsequence_size = \"big\"\n"),
            ("not toml", "[[["),
        ];
        for (what, body) in cases {
            let p = write("bad.toml", body);
            assert!(
                s.theme_import(&p, Some("Bad")).is_err(),
                "{what} must be refused"
            );
            assert!(!s.theme_path("Bad").exists(), "{what}: nothing written");
        }
        // A built-in name is never taken, and a missing file is an error.
        let ok = write("ok.toml", "[bases]\nA = \"#112233\"\n");
        assert!(s.theme_import(&ok, Some("default-dark")).is_err());
        assert!(s.theme_import(&dir.join("absent.toml"), None).is_err());
        // A good one is named after its file by default.
        assert_eq!(s.theme_import(&ok, None).unwrap(), "ok");
        let _ = std::fs::remove_dir_all(s.dir());
    }

    #[test]
    fn deleting_a_theme_removes_it_and_an_active_one_falls_back() {
        let s = sandbox("themedelete");
        s.theme_save("Mine", None).unwrap();
        s.set("theme", "Mine", None).unwrap();
        assert!(s.theme_delete("default-dark").is_err(), "built-ins stay");
        assert!(s.theme_delete("Nope").is_err());
        s.theme_delete("Mine").unwrap();
        assert!(!s.theme_path("Mine").exists());
        let (active, themes) = s.themes_info().unwrap();
        assert_eq!(active, "default-dark", "the active theme fell back");
        assert!(!themes.iter().any(|t| t.name == "Mine"));
        let _ = std::fs::remove_dir_all(s.dir());
    }
}
