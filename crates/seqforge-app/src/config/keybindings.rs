//! The keyboard shortcuts in force: each command's chord, as egui keys.
//!
//! What the commands are, the chord each comes with, and the user's changes
//! (`keybindings.toml`) live in `seqforge_session::keybindings`; this turns the result into
//! `(Modifiers, Key)` pairs for the key handler ([`crate::keymap::dispatch`]) and into the text
//! menus show beside an item. A command with no chord has neither a key nor text.

use std::collections::HashMap;

use egui::{Key, Modifiers};
use seqforge_session::keybindings::{self as shared, Overrides};

/// The chord of every command that has one, by command id.
#[derive(Debug, Clone)]
pub struct KeyBindings {
    chords: HashMap<String, (Modifiers, Key)>,
}

impl Default for KeyBindings {
    /// The chords the commands come with.
    fn default() -> Self {
        Self::from_overrides(&Overrides::new())
    }
}

impl KeyBindings {
    /// The chords in force once `overrides` (the user's changes) are applied to the defaults.
    pub fn from_overrides(overrides: &Overrides) -> Self {
        let chords = shared::COMMANDS
            .iter()
            .filter_map(|c| {
                let chord = shared::chord_of(overrides, c.id)?;
                Some((c.id.to_string(), parse_chord(&chord)?))
            })
            .collect();
        Self { chords }
    }

    /// Read `keybindings.toml`; trouble (a bad line, an unreadable file) goes into `warnings` and
    /// the rest still applies.
    pub fn load(path: &std::path::Path, warnings: &mut Vec<String>) -> Self {
        match shared::load(path) {
            Ok(loaded) => {
                warnings.extend(loaded.warnings);
                Self::from_overrides(&loaded.overrides)
            }
            Err(e) => {
                warnings.push(e.to_string());
                Self::default()
            }
        }
    }

    /// The command's chord, if it has one.
    pub fn chord(&self, id: &str) -> Option<(Modifiers, Key)> {
        self.chords.get(id).copied()
    }

    /// The shortcut as shown in a menu (`Ctrl+Shift+S`), or `None` when the command has none.
    pub fn text(&self, id: &str) -> Option<String> {
        self.chord(id).map(|(m, k)| crate::keymap::shortcut_text(m, k))
    }

}

/// Parse a canonical chord like `"cmd+shift+f"` into egui's `(Modifiers, Key)`.
pub fn parse_chord(s: &str) -> Option<(Modifiers, Key)> {
    let parts: Vec<&str> = s.split('+').map(str::trim).collect();
    let (key_tok, mod_toks) = parts.split_last()?;
    let mut mods = Modifiers::NONE;
    for tok in mod_toks {
        match tok.to_ascii_lowercase().as_str() {
            "cmd" | "command" | "meta" | "super" => mods = mods.plus(Modifiers::COMMAND),
            "ctrl" | "control" => mods = mods.plus(Modifiers::CTRL),
            "alt" | "option" | "opt" => mods = mods.plus(Modifiers::ALT),
            "shift" => mods = mods.plus(Modifiers::SHIFT),
            _ => return None,
        }
    }
    Some((mods, parse_key(key_tok)?))
}

fn parse_key(s: &str) -> Option<Key> {
    let lower = s.to_ascii_lowercase();
    if lower.len() == 1 {
        let c = lower.chars().next()?;
        if c.is_ascii_alphabetic() {
            return Key::from_name(&c.to_ascii_uppercase().to_string());
        }
        if c.is_ascii_digit() {
            return Key::from_name(&c.to_string());
        }
    }
    if let Some(n) = lower.strip_prefix('f').and_then(|n| n.parse::<u8>().ok()) {
        return Key::from_name(&format!("F{n}"));
    }
    let name = match lower.as_str() {
        "esc" | "escape" => "Escape",
        "enter" | "return" => "Enter",
        "tab" => "Tab",
        "space" => "Space",
        "backspace" => "Backspace",
        "delete" | "del" => "Delete",
        "insert" => "Insert",
        "home" => "Home",
        "end" => "End",
        "pageup" => "PageUp",
        "pagedown" => "PageDown",
        "left" => "ArrowLeft",
        "right" => "ArrowRight",
        "up" => "ArrowUp",
        "down" => "ArrowDown",
        "[" => "OpenBracket",
        "]" => "CloseBracket",
        "\\" => "Backslash",
        "/" => "Slash",
        "-" => "Minus",
        "=" => "Equals",
        "," => "Comma",
        "." => "Period",
        ";" => "Semicolon",
        "'" => "Quote",
        "`" => "Backtick",
        "plus" => "Plus",
        other => other,
    };
    Key::from_name(name)
}

/// The canonical token of a pressed key (the inverse of `parse_key`), if a shortcut may use it.
fn key_token(key: Key) -> Option<String> {
    const NAMED: [&str; 24] = [
        "escape", "enter", "tab", "space", "backspace", "delete", "insert", "home", "end", "pageup",
        "pagedown", "left", "right", "up", "down", "[", "]", "\\", "/", "-", "=", ",", ".", ";",
    ];
    let letters_and_digits = ('a'..='z').chain('0'..='9').map(|c| c.to_string());
    let functions = (1..=20).map(|n| format!("f{n}"));
    let punctuation = ["'", "`", "plus"].into_iter().map(String::from);
    letters_and_digits
        .chain(functions)
        .chain(NAMED.into_iter().map(String::from))
        .chain(punctuation)
        .find(|tok| parse_key(tok) == Some(key))
}

/// The canonical chord string for keys just pressed (what Settings → Keyboard records), or
/// `None` for a key a shortcut cannot use.
pub fn chord_string(mods: Modifiers, key: Key) -> Option<String> {
    let mut out = String::new();
    if mods.command {
        out.push_str("cmd+");
    }
    // On Windows and Linux Ctrl *is* the command key, so it is not a second modifier there.
    if mods.ctrl && !(mods.command && !cfg!(target_os = "macos")) {
        out.push_str("ctrl+");
    }
    if mods.alt {
        out.push_str("alt+");
    }
    if mods.shift {
        out.push_str("shift+");
    }
    out.push_str(&key_token(key)?);
    Some(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_defaults_parse_to_keys() {
        let k = KeyBindings::default();
        for c in shared::COMMANDS {
            assert_eq!(k.chord(c.id).is_some(), c.default.is_some(), "{}", c.id);
        }
        assert_eq!(k.chord("find"), Some((Modifiers::COMMAND, Key::F)));
        assert_eq!(k.chord("save_as"), Some((Modifiers::COMMAND | Modifiers::SHIFT, Key::S)));
        assert_eq!(k.chord("dismiss_overlay"), Some((Modifiers::NONE, Key::Escape)));
        assert_eq!(k.chord("open_benchling"), None);
    }

    #[test]
    fn a_change_moves_the_chord_and_unbinding_removes_it() {
        let mut o = Overrides::new();
        o.insert("find".into(), Some("alt+f".into()));
        o.insert("goto".into(), None);
        let k = KeyBindings::from_overrides(&o);
        assert_eq!(k.chord("find"), Some((Modifiers::ALT, Key::F)));
        assert_eq!(k.chord("goto"), None);
        assert_eq!(k.text("goto"), None, "no binding, no text");
        assert!(k.text("find").unwrap().contains("Alt"));
    }

    /// Every key the session accepts in a chord is one this side can read, and what a press
    /// records reads back as the same chord.
    #[test]
    fn the_two_sides_agree_on_what_a_key_is() {
        for tok in [
            "a", "z", "0", "9", "f1", "f12", "escape", "enter", "tab", "space", "backspace", "delete",
            "insert", "home", "end", "pageup", "pagedown", "left", "right", "up", "down", "[", "]",
            "\\", "/", "-", "=", ",", ".", ";", "'", "`",
        ] {
            let chord = seqforge_session::keybindings::normalize_chord(&format!("cmd+shift+{tok}")).unwrap();
            let (m, k) = parse_chord(&chord).unwrap_or_else(|| panic!("{chord} does not parse"));
            assert_eq!(chord_string(m, k).as_deref(), Some(chord.as_str()), "{chord}");
        }
    }
}
