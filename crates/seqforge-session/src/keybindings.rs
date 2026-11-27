//! Keyboard shortcuts: which commands have one, the one each comes with, and the user's changes
//! (`keybindings.toml`). The `keybindings`, `keybinding-set` and `keybinding-reset` verbs and
//! Settings → Keyboard are this module; the running app turns the result into live key handling
//! and into the shortcut text in its menus.
//!
//! A shortcut is a **chord** written `cmd+shift+f`: modifiers (`cmd`, `ctrl`, `alt`, `shift`;
//! `cmd` is Ctrl on Windows and Linux and Command on a Mac) then one key. [`normalize_chord`]
//! gives every spelling one canonical form, so two spellings of one chord are seen to clash.
//!
//! `keybindings.toml` holds only the changes, one `command_id = "chord"` line each (`"none"`
//! takes the shortcut away). The older `"chord" = "action"` lines still read.

use std::collections::BTreeMap;
use std::path::Path;

use seqforge_core::{DispatchError, KeybindingInfo};

/// A command that can have a shortcut.
#[derive(Debug, Clone, Copy)]
pub struct CommandInfo {
    /// The id used in `keybindings.toml` and the verbs.
    pub id: &'static str,
    /// What menus and Settings call it.
    pub label: &'static str,
    /// The chord it comes with, if any.
    pub default: Option<&'static str>,
}

const fn cmd(id: &'static str, label: &'static str, default: Option<&'static str>) -> CommandInfo {
    CommandInfo { id, label, default }
}

/// Every rebindable command. The app maps each id to what it does (a test there keeps the two
/// lists in step).
pub const COMMANDS: &[CommandInfo] = &[
    cmd("new_document", "New\u{2026}", Some("cmd+n")),
    cmd("open_file", "Open\u{2026}", Some("cmd+o")),
    cmd("open_benchling", "Open from Benchling\u{2026}", None),
    cmd("close_doc", "Close", Some("cmd+w")),
    cmd("close_all", "Close All", Some("cmd+shift+w")),
    cmd("save", "Save", Some("cmd+s")),
    cmd("save_as", "Save As\u{2026}", Some("cmd+shift+s")),
    cmd("quit", "Quit", Some("cmd+q")),
    cmd("find", "Find\u{2026}", Some("cmd+f")),
    cmd("goto", "Go to Position\u{2026}", Some("cmd+g")),
    cmd("deselect", "Deselect", Some("cmd+d")),
    cmd("invert_selection", "Invert Selection", Some("cmd+shift+i")),
    cmd("enzymes", "Enzymes\u{2026}", Some("cmd+e")),
    cmd("add_primer", "Add Primer\u{2026}", Some("cmd+r")),
    cmd("new_feature", "New Feature from Selection", Some("cmd+t")),
    cmd("toggle_orfs", "Show / Hide ORFs", Some("cmd+shift+o")),
    cmd("next_tab", "Next Tab", Some("cmd+shift+]")),
    cmd("prev_tab", "Previous Tab", Some("cmd+shift+[")),
    cmd("focus_pane_1", "Focus Pane 1", Some("cmd+1")),
    cmd("focus_pane_2", "Focus Pane 2", Some("cmd+2")),
    cmd("focus_pane_3", "Focus Pane 3", Some("cmd+3")),
    cmd("focus_pane_4", "Focus Pane 4", Some("cmd+4")),
    cmd("focus_pane_5", "Focus Pane 5", Some("cmd+5")),
    cmd("focus_pane_6", "Focus Pane 6", Some("cmd+6")),
    cmd("focus_pane_7", "Focus Pane 7", Some("cmd+7")),
    cmd("focus_pane_8", "Focus Pane 8", Some("cmd+8")),
    cmd("focus_pane_9", "Focus Pane 9", Some("cmd+9")),
    cmd("dismiss_overlay", "Close Dialog or Bar", Some("escape")),
    cmd("reformat_antibody", "Reformat Antibody\u{2026}", None),
    cmd("open_settings", "Settings\u{2026}", None),
    cmd("toggle_inspector", "Show / Hide Inspector", None),
    cmd("toggle_files", "Show / Hide Files", None),
    cmd("toggle_minimap", "Show / Hide Minimap", None),
    cmd("toggle_terminal", "Show / Hide Terminal", None),
    cmd("reload_config", "Reload Settings and Themes", None),
];

/// Shortcuts that belong to the text and clipboard handling of the sequence view and cannot be
/// changed: `(id, label, chord)`. They are listed so a new binding cannot take them.
pub const FIXED: &[(&str, &str, &str)] = &[
    ("cut", "Cut", "cmd+x"),
    ("copy", "Copy", "cmd+c"),
    ("paste", "Paste", "cmd+v"),
    ("select_all", "Select All", "cmd+a"),
    ("undo", "Undo", "cmd+z"),
    ("redo", "Redo", "cmd+shift+z"),
    ("copy_amino_acids", "Copy Amino Acids", "cmd+shift+c"),
    ("copy_reverse_complement", "Copy Reverse Complement", "cmd+alt+c"),
];

/// The user's changes: command id → the chord it now has, or `None` for no shortcut.
pub type Overrides = BTreeMap<String, Option<String>>;

/// What reading `keybindings.toml` found: the changes, and complaints about lines it skipped.
#[derive(Debug, Default)]
pub struct Loaded {
    pub overrides: Overrides,
    pub warnings: Vec<String>,
}

/// The `"chord" = "action"` names of the original file format.
fn legacy_action(name: &str) -> Option<&'static str> {
    Some(match name {
        "open_file" => "open_file",
        "close_doc" => "close_doc",
        "find" => "find",
        "goto" => "goto",
        "enzymes" => "enzymes",
        "next_tab" => "next_tab",
        "prev_tab" => "prev_tab",
        "dismiss_overlay" => "dismiss_overlay",
        "reload_config" => "reload_config",
        _ => return None,
    })
}

/// The canonical spelling of a chord (`Ctrl+Shift+F` → `ctrl+shift+f`), or why it is not one.
pub fn normalize_chord(s: &str) -> Result<String, String> {
    let s = s.trim();
    if s.is_empty() {
        return Err("give a key combination such as cmd+shift+f, or none".into());
    }
    // The key is the last token; a `+` key is written `plus`, so splitting on `+` is safe.
    let parts: Vec<&str> = s.split('+').map(str::trim).collect();
    let (key, mods) = parts.split_last().expect("split gives at least one part");
    let (mut cmd, mut ctrl, mut alt, mut shift) = (false, false, false, false);
    for m in mods {
        match m.to_ascii_lowercase().as_str() {
            "cmd" | "command" | "meta" | "super" => cmd = true,
            "ctrl" | "control" => ctrl = true,
            "alt" | "option" | "opt" => alt = true,
            "shift" => shift = true,
            other => return Err(format!("{other:?} is not a modifier (use cmd, ctrl, alt or shift)")),
        }
    }
    let key = key_token(key).ok_or_else(|| format!("{key:?} is not a key I know"))?;
    let mut out = String::new();
    for (on, name) in [(cmd, "cmd"), (ctrl, "ctrl"), (alt, "alt"), (shift, "shift")] {
        if on {
            out.push_str(name);
            out.push('+');
        }
    }
    out.push_str(&key);
    Ok(out)
}

/// The canonical name of a key, if it is one a shortcut may use.
fn key_token(s: &str) -> Option<String> {
    let l = s.trim().to_ascii_lowercase();
    if l.chars().count() == 1 {
        let c = l.chars().next()?;
        if c.is_ascii_alphanumeric() || "[]\\/-=,.;'`".contains(c) {
            return Some(l);
        }
        return None;
    }
    if let Some(n) = l.strip_prefix('f').and_then(|n| n.parse::<u8>().ok()) {
        return (1..=20).contains(&n).then(|| l.clone());
    }
    Some(
        match l.as_str() {
            "esc" | "escape" => "escape",
            "enter" | "return" => "enter",
            "tab" => "tab",
            "space" => "space",
            "backspace" => "backspace",
            "delete" | "del" => "delete",
            "insert" => "insert",
            "home" => "home",
            "end" => "end",
            "pageup" => "pageup",
            "pagedown" => "pagedown",
            "left" => "left",
            "right" => "right",
            "up" => "up",
            "down" => "down",
            "plus" => "plus",
            _ => return None,
        }
        .to_string(),
    )
}

/// Read `keybindings.toml`; a missing file is no changes. Lines it cannot use are reported in
/// `warnings` and skipped, never fatal.
pub fn load(path: &Path) -> Result<Loaded, DispatchError> {
    let body = match std::fs::read_to_string(path) {
        Ok(b) => b,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(Loaded::default()),
        Err(e) => return Err(DispatchError::InvalidInput(format!("{}: {e}", path.display()))),
    };
    let table: toml::Table =
        toml::from_str(&body).map_err(|e| DispatchError::InvalidInput(format!("{}: {e}", path.display())))?;
    let mut out = Loaded::default();
    for (key, value) in table {
        let Some(value) = value.as_str() else {
            out.warnings.push(format!("keybindings.toml: {key} needs a text value"));
            continue;
        };
        // New style: `command_id = "chord"`. Old style: `"chord" = "action"`.
        let (id, chord) = if COMMANDS.iter().any(|c| c.id == key) {
            (key.clone(), value.to_string())
        } else if let Some(id) = legacy_action(value) {
            (id.to_string(), key.clone())
        } else {
            out.warnings.push(format!("keybindings.toml: unknown command {key:?}"));
            continue;
        };
        let chord = if matches!(chord.trim().to_ascii_lowercase().as_str(), "none" | "") {
            None
        } else {
            match normalize_chord(&chord) {
                Ok(c) => Some(c),
                Err(e) => {
                    out.warnings.push(format!("keybindings.toml: {id}: {e}"));
                    continue;
                }
            }
        };
        out.overrides.insert(id, chord);
    }
    Ok(out)
}

/// Write the changes (an empty set removes the file's lines, leaving only its header).
pub fn save(path: &Path, overrides: &Overrides) -> Result<(), DispatchError> {
    let mut body = String::from(
        "# SeqForge keyboard shortcuts: only your changes. Edit Settings > Keyboard, or the\n\
         # keybinding-set / keybinding-reset verbs; a line is `command_id = \"chord\"`, and\n\
         # \"none\" takes a shortcut away. Chords: cmd+shift+f, alt+1, f5, escape.\n\n",
    );
    for (id, chord) in overrides {
        body.push_str(&format!("{id} = \"{}\"\n", chord.as_deref().unwrap_or("none")));
    }
    if let Some(dir) = path.parent() {
        let _ = std::fs::create_dir_all(dir);
    }
    std::fs::write(path, body).map_err(|e| DispatchError::InvalidInput(format!("{}: {e}", path.display())))
}

/// The chord a command has now: the user's change if there is one, else the one it comes with.
pub fn chord_of(overrides: &Overrides, id: &str) -> Option<String> {
    match overrides.get(id) {
        Some(changed) => changed.clone(),
        None => COMMANDS.iter().find(|c| c.id == id).and_then(|c| c.default).map(str::to_string),
    }
}

/// Every command with its shortcut, the fixed ones after.
pub fn list(overrides: &Overrides) -> Vec<KeybindingInfo> {
    let mut out: Vec<KeybindingInfo> = COMMANDS
        .iter()
        .map(|c| KeybindingInfo {
            id: c.id.into(),
            label: c.label.into(),
            chord: chord_of(overrides, c.id),
            default: c.default.map(str::to_string),
            custom: overrides.contains_key(c.id),
            fixed: false,
        })
        .collect();
    out.extend(FIXED.iter().map(|(id, label, chord)| KeybindingInfo {
        id: (*id).into(),
        label: (*label).into(),
        chord: Some((*chord).into()),
        default: Some((*chord).into()),
        custom: false,
        fixed: true,
    }));
    out
}

/// `keybinding-set`: give `id` the chord (or `none`), refusing one that is taken.
pub fn set(path: &Path, id: &str, chord: &str) -> Result<Vec<KeybindingInfo>, DispatchError> {
    let invalid = |m: String| DispatchError::InvalidInput(m);
    let command = match COMMANDS.iter().find(|c| c.id == id) {
        Some(c) => c,
        None if FIXED.iter().any(|(f, ..)| *f == id) => {
            return Err(invalid(format!("{id} has a fixed shortcut that cannot be changed")));
        }
        None => return Err(invalid(format!("no command called {id}; `keybindings` lists them"))),
    };
    let mut loaded = load(path)?.overrides;
    let new = if matches!(chord.trim().to_ascii_lowercase().as_str(), "none" | "") {
        None
    } else {
        let c = normalize_chord(chord).map_err(invalid)?;
        let taken = COMMANDS
            .iter()
            .filter(|o| o.id != id)
            .find(|o| chord_of(&loaded, o.id).as_deref() == Some(c.as_str()))
            .map(|o| o.label)
            .or_else(|| FIXED.iter().find(|(_, _, f)| *f == c).map(|(_, l, _)| *l));
        if let Some(label) = taken {
            return Err(invalid(format!("{c} is already {label}; unbind that first")));
        }
        Some(c)
    };
    // A change back to what the command comes with is no change at all.
    if new.as_deref() == command.default {
        loaded.remove(id);
    } else {
        loaded.insert(id.to_string(), new);
    }
    save(path, &loaded)?;
    Ok(list(&loaded))
}

/// `keybinding-reset`: one command back to its own shortcut, or every command.
pub fn reset(path: &Path, id: Option<&str>) -> Result<Vec<KeybindingInfo>, DispatchError> {
    let mut loaded = load(path)?.overrides;
    match id {
        Some(id) => {
            if !COMMANDS.iter().any(|c| c.id == id) {
                return Err(DispatchError::InvalidInput(format!("no command called {id}; `keybindings` lists them")));
            }
            loaded.remove(id);
        }
        None => loaded.clear(),
    }
    // Two commands cannot be left sharing a chord: a reset that would is refused.
    let rows = list(&loaded);
    for (i, a) in rows.iter().enumerate() {
        if let Some(c) = &a.chord {
            if let Some(b) = rows[i + 1..].iter().find(|b| b.chord.as_ref() == Some(c)) {
                return Err(DispatchError::InvalidInput(format!(
                    "resetting would give {c} to both {} and {}; change one of them first",
                    a.label, b.label
                )));
            }
        }
    }
    save(path, &loaded)?;
    Ok(rows)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp(name: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("seqforge-keys-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        dir.join("keybindings.toml")
    }

    fn chord(rows: &[KeybindingInfo], id: &str) -> Option<String> {
        rows.iter().find(|r| r.id == id).unwrap().chord.clone()
    }

    #[test]
    fn every_spelling_of_a_chord_has_one_form() {
        assert_eq!(normalize_chord("Shift+Ctrl+F").unwrap(), "ctrl+shift+f");
        assert_eq!(normalize_chord("command+option+1").unwrap(), "cmd+alt+1");
        assert_eq!(normalize_chord("ESC").unwrap(), "escape");
        assert_eq!(normalize_chord("cmd+shift+]").unwrap(), "cmd+shift+]");
        assert_eq!(normalize_chord("f5").unwrap(), "f5");
        assert!(normalize_chord("cmd+").is_err());
        assert!(normalize_chord("hyper+f").is_err());
        assert!(normalize_chord("f99").is_err());
    }

    #[test]
    fn the_defaults_do_not_clash() {
        let rows = list(&Overrides::new());
        for (i, a) in rows.iter().enumerate() {
            if let Some(c) = &a.chord {
                assert!(normalize_chord(c).is_ok(), "{c}");
                assert!(rows[i + 1..].iter().all(|b| b.chord.as_ref() != Some(c)), "{c} is used twice");
            }
        }
    }

    #[test]
    fn a_change_is_kept_and_a_change_back_is_dropped() {
        let path = temp("set");
        let rows = set(&path, "find", "ctrl+alt+f").unwrap();
        assert_eq!(chord(&rows, "find").as_deref(), Some("ctrl+alt+f"));
        assert!(rows.iter().find(|r| r.id == "find").unwrap().custom);
        // It reads back from the file.
        assert_eq!(chord_of(&load(&path).unwrap().overrides, "find").as_deref(), Some("ctrl+alt+f"));
        // Back to the default leaves nothing in the file.
        set(&path, "find", "Cmd+F").unwrap();
        assert!(load(&path).unwrap().overrides.is_empty());
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    #[test]
    fn a_shortcut_can_be_taken_away_and_given_to_another_command() {
        let path = temp("none");
        assert!(set(&path, "goto", "cmd+f").unwrap_err().to_string().contains("already Find"));
        set(&path, "find", "none").unwrap();
        let rows = set(&path, "goto", "cmd+f").unwrap();
        assert_eq!(chord(&rows, "find"), None, "no shortcut, so no text");
        assert_eq!(chord(&rows, "goto").as_deref(), Some("cmd+f"));
        // Fixed shortcuts cannot be taken or changed.
        assert!(set(&path, "open_file", "cmd+c").unwrap_err().to_string().contains("Copy"));
        assert!(set(&path, "copy", "cmd+k").unwrap_err().to_string().contains("fixed"));
        assert!(set(&path, "nope", "cmd+k").is_err());
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    #[test]
    fn reset_puts_back_one_or_all() {
        let path = temp("reset");
        set(&path, "find", "f3").unwrap();
        set(&path, "goto", "f4").unwrap();
        let rows = reset(&path, Some("find")).unwrap();
        assert_eq!(chord(&rows, "find").as_deref(), Some("cmd+f"));
        assert_eq!(chord(&rows, "goto").as_deref(), Some("f4"));
        let rows = reset(&path, None).unwrap();
        assert_eq!(chord(&rows, "goto").as_deref(), Some("cmd+g"));
        assert!(reset(&path, Some("nope")).is_err());
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    /// The verbs, end to end: set, list, reset, through `execute` against a config folder.
    #[test]
    fn the_verbs_set_list_and_reset() {
        use crate::{Bio, NullHost, Workspace, execute};
        use seqforge_core::{ViewerRequest, ViewerResponse};
        let path = temp("verbs");
        let mut ws = Workspace::default();
        ws.set_config_dir(Some(path.parent().unwrap().to_path_buf()));
        let mut run = |req| execute(&mut ws, &mut NullHost::default(), &Bio, req).map(|e| e.response);
        let rows = |r: Result<ViewerResponse, DispatchError>| match r.unwrap() {
            ViewerResponse::Keybindings { bindings } => bindings,
            other => panic!("{other:?}"),
        };
        let b = rows(run(ViewerRequest::KeybindingSet { id: "find".into(), chord: "alt+f".into() }));
        assert_eq!(chord(&b, "find").as_deref(), Some("alt+f"));
        let b = rows(run(ViewerRequest::Keybindings));
        assert_eq!(chord(&b, "find").as_deref(), Some("alt+f"), "the change was saved");
        assert!(run(ViewerRequest::KeybindingSet { id: "goto".into(), chord: "alt+f".into() }).is_err());
        let b = rows(run(ViewerRequest::KeybindingReset { id: None }));
        assert_eq!(chord(&b, "find").as_deref(), Some("cmd+f"));
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    #[test]
    fn the_original_file_format_still_reads() {
        let path = temp("legacy");
        std::fs::write(&path, "\"ctrl+shift+p\" = \"find\"\n\"cmd+k\" = \"nonsense\"\ngoto = \"f6\"\n").unwrap();
        let loaded = load(&path).unwrap();
        assert_eq!(loaded.overrides.get("find"), Some(&Some("ctrl+shift+p".to_string())));
        assert_eq!(loaded.overrides.get("goto"), Some(&Some("f6".to_string())));
        assert_eq!(loaded.warnings.len(), 1, "{:?}", loaded.warnings);
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }
}
