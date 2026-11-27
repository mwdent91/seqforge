//! A file's own **look**: the colors and text sizes one `.sfdna` / `.sfpro` / `.sfpep` file
//! carries, so it opens the same on every computer.
//!
//! A look is written exactly like a theme file — `[ui]`, `[bases]`, … for colors and
//! `[view.font]`, `[view.editor]`, … for sizes and spacing — but holds **only what differs**
//! from the app's own settings. Whatever it leaves out follows the app (and so follows a later
//! change of theme); "reset to app defaults" simply drops the look.
//!
//! This module is pure table work shared by the GUI button and the `look` verb. Turning the
//! merged table into a `Theme` and `Settings` is the app's job.

use seqforge_core::{ConfigEntry, DispatchError};
use toml::{Table, Value};

use crate::config::{
    ConfigStore, KeyKind, VIEW_SECTIONS, get_path, invalid, leaves, merge, normalize_hex,
    remove_path, set_path, show, split_key,
};

/// Parse and check a stored look. An empty text is "no look".
pub fn parse(text: &str) -> Result<Table, String> {
    let t: Table = toml::from_str(text).map_err(|e| format!("look: {e}"))?;
    ConfigStore::validate_theme_table(&t)?;
    Ok(t)
}

/// The text a file stores for `look`, or `None` when it holds nothing (so the file stays clean).
pub fn to_text(look: &Table) -> Option<String> {
    if look.is_empty() {
        None
    } else {
        toml::to_string_pretty(look).ok()
    }
}

/// What the app looks like now: the active theme with its `[view]` — the table a look is
/// laid over and measured against.
pub fn app_base() -> Result<Table, DispatchError> {
    ConfigStore::user().theme_bundle(None)
}

/// `base` with `look` laid over it.
pub fn merged(base: &Table, look: &Table) -> Table {
    let mut t = base.clone();
    merge(&mut t, look);
    t
}

/// The sparse table that turns `base` into `edited`: only the leaves that differ.
pub fn diff(base: &Table, edited: &Table) -> Table {
    let mut out = Table::new();
    for (k, v) in edited {
        match (base.get(k), v) {
            (Some(Value::Table(b)), Value::Table(e)) => {
                let d = diff(b, e);
                if !d.is_empty() {
                    out.insert(k.clone(), Value::Table(d));
                }
            }
            (Some(b), e) if b == e => {}
            _ => {
                out.insert(k.clone(), v.clone());
            }
        }
    }
    out
}

/// `key` as people type it (`colors.ui.sequence_bg`, `font.size`) → its path in a look.
fn look_path(key: &str) -> Result<(Vec<String>, Option<KeyKind>), DispatchError> {
    let k = key.trim();
    if k.starts_with("colors.") {
        let (path, kind, _) = ConfigStore::theme_key(k)?;
        return Ok((path, Some(kind)));
    }
    let parts = split_key(k);
    if !VIEW_SECTIONS.contains(&parts[0]) || parts.len() < 2 {
        return Err(invalid(format!(
            "{k}: a file's look holds colors (`colors.…`) and the view settings {} (`font.size`, …)",
            VIEW_SECTIONS.join(", ")
        )));
    }
    let mut path = vec!["view".to_string()];
    path.extend(parts.iter().map(|s| s.to_string()));
    Ok((path, None))
}

/// The look as `key = value` rows, in the names `config-list` uses.
pub fn entries(look: &Table) -> Vec<ConfigEntry> {
    let mut flat = Vec::new();
    leaves("", look, &mut flat);
    flat.into_iter()
        .map(|(key, v)| {
            let name = match key.strip_prefix("view.") {
                Some(rest) => rest.to_string(),
                None => format!("colors.{key}"),
            };
            ConfigEntry { key: name, value: Some(show(&v)), is_default: false }
        })
        .collect()
}

/// Give one key a value in `look` (typed like the key already is in `base`).
pub fn set(base: &Table, look: &mut Table, key: &str, value: &str) -> Result<(), DispatchError> {
    let (path, kind) = look_path(key)?;
    let p: Vec<&str> = path.iter().map(String::as_str).collect();
    let new = match kind {
        Some(KeyKind::Color) => Value::String(normalize_hex(value).ok_or_else(|| {
            invalid(format!("{value:?} is not a color; use #RRGGBB or #RRGGBBAA"))
        })?),
        Some(KeyKind::Opacity) => {
            let f: f64 = value.trim().parse().map_err(|_| invalid(format!("{value:?} is not a number")))?;
            if !(0.1..=1.0).contains(&f) {
                return Err(invalid("opacity must be between 0.1 and 1.0"));
            }
            Value::Float(f)
        }
        None => match get_path(base, &p) {
            Some(Value::Boolean(_)) => Value::Boolean(
                value.trim().parse().map_err(|_| invalid(format!("{key}: expected true or false")))?,
            ),
            Some(Value::Integer(_)) => Value::Integer(
                value.trim().parse().map_err(|_| invalid(format!("{key}: expected a whole number")))?,
            ),
            Some(Value::Float(_)) => {
                let f: f64 = value.trim().parse().map_err(|_| invalid(format!("{key}: expected a number")))?;
                if !f.is_finite() {
                    return Err(invalid(format!("{key}: expected a finite number")));
                }
                Value::Float(f)
            }
            Some(Value::String(_)) => Value::String(value.to_string()),
            _ => return Err(invalid(format!("{key}: no such view setting"))),
        },
    };
    let mut next = look.clone();
    set_path(&mut next, &p, new);
    ConfigStore::validate_theme_table(&next).map_err(invalid)?;
    *look = next;
    Ok(())
}

/// Drop one key from `look` (it follows the app again), or the whole look when `key` is `None`.
pub fn reset(look: &mut Table, key: Option<&str>) -> Result<(), DispatchError> {
    match key {
        None => look.clear(),
        Some(k) => {
            let (path, _) = look_path(k)?;
            let p: Vec<&str> = path.iter().map(String::as_str).collect();
            remove_path(look, &p);
            prune(look);
        }
    }
    Ok(())
}

/// Remove tables a `reset` left empty.
fn prune(t: &mut Table) {
    for (_, v) in t.iter_mut() {
        if let Value::Table(s) = v {
            prune(s);
        }
    }
    t.retain(|_, v| v.as_table().is_none_or(|s| !s.is_empty()));
}

#[cfg(test)]
mod tests {
    use super::*;

    fn base() -> Table {
        let mut t = Table::new();
        let mut view = Table::new();
        let mut font = Table::new();
        font.insert("sequence_size".into(), Value::Float(13.0));
        view.insert("font".into(), Value::Table(font));
        t.insert("view".into(), Value::Table(view));
        t
    }

    /// Only what differs from the app is kept, and merging it back gives the edit.
    #[test]
    fn a_diff_keeps_only_changes_and_merges_back() {
        let b = base();
        let mut e = b.clone();
        set_path(&mut e, &["view", "font", "sequence_size"], Value::Float(18.0));
        let d = diff(&b, &e);
        assert_eq!(d.len(), 1);
        assert_eq!(merged(&b, &d), e);
        assert!(diff(&b, &b).is_empty());
    }

    /// Colors and view keys set, list under their usual names, and reset one by one or all.
    #[test]
    fn keys_set_list_and_reset() {
        let b = base();
        let mut look = Table::new();
        set(&b, &mut look, "colors.ui.sequence_bg", "#102030").unwrap();
        set(&b, &mut look, "font.sequence_size", "20").unwrap();
        let keys: Vec<_> = entries(&look).into_iter().map(|e| e.key).collect();
        assert!(keys.contains(&"colors.ui.sequence_bg".to_string()), "{keys:?}");
        assert!(keys.contains(&"font.sequence_size".to_string()), "{keys:?}");
        assert!(to_text(&look).is_some());
        reset(&mut look, Some("font.sequence_size")).unwrap();
        assert_eq!(entries(&look).len(), 1);
        reset(&mut look, None).unwrap();
        assert!(to_text(&look).is_none());
    }

    /// Bad keys and values change nothing.
    #[test]
    fn bad_input_is_refused() {
        let b = base();
        let mut look = Table::new();
        assert!(set(&b, &mut look, "terminal.shell", "x").is_err());
        assert!(set(&b, &mut look, "colors.ui.sequence_bg", "red").is_err());
        assert!(set(&b, &mut look, "font.sequence_size", "big").is_err());
        assert!(look.is_empty());
    }

    /// The `look` verb lists, sets and resets a view's look, and marks the buffer unsaved.
    #[test]
    fn the_look_verb_sets_lists_and_resets() {
        use crate::{NullHost, Workspace, execute_bio};
        use seqforge_core::{Target, Topology, ViewerRequest, ViewerResponse};
        let mut ws = Workspace::default();
        let view = ws.new_buffer("t".into(), b"ACGTACGT".to_vec(), Topology::Linear);
        let mut host = NullHost::default();
        let mut run = |ws: &mut Workspace, key: Option<&str>, value: Option<&str>, reset: bool| {
            let req = ViewerRequest::Look {
                key: key.map(String::from),
                value: value.map(String::from),
                reset,
                target: Target { view: Some(view), path: None },
            };
            match execute_bio(ws, &mut host, req).map(|e| e.response) {
                Ok(ViewerResponse::Config { entries }) => entries.into_iter().map(|e| (e.key, e.value)).collect::<Vec<_>>(),
                other => panic!("{other:?}"),
            }
        };
        assert!(run(&mut ws, None, None, false).is_empty(), "no look yet");
        let set = run(&mut ws, Some("colors.ui.sequence_bg"), Some("#102030"), false);
        assert_eq!(set.len(), 1);
        assert_eq!(set[0].0, "colors.ui.sequence_bg");
        assert_eq!(ws.view_look(view).map(|t| parse(&t).is_ok()), Some(true));
        assert!(ws.with_buffer(view, |_, b, _| b.dirty).unwrap(), "unsaved");
        assert_eq!(run(&mut ws, Some("colors.ui.sequence_bg"), None, false).len(), 1);
        assert!(run(&mut ws, Some("colors.ui.sequence_bg"), None, true).is_empty());
        assert_eq!(ws.view_look(view), None, "reset leaves the file following the app");
    }

    /// A stored look reads back, and an unknown section is refused.
    #[test]
    fn a_stored_look_is_checked_on_reading() {
        let mut look = Table::new();
        set(&base(), &mut look, "colors.ui.sequence_bg", "#102030").unwrap();
        let text = to_text(&look).unwrap();
        assert_eq!(parse(&text).unwrap(), look);
        assert!(parse("[terminal]\nshell = \"x\"").is_err());
    }
}
