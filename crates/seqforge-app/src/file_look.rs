//! A file's own look, turned into something to draw with.
//!
//! The file stores a sparse TOML patch (`seqforge_session::look`). Drawing needs a whole
//! [`Config`]: this module lays the patch over the app's config, and keeps the results so a
//! frame does not redo the merge for every open sequence.

use std::collections::HashMap;
use std::hash::{Hash, Hasher};
use std::sync::Arc;

use toml::{Table, Value};

use crate::config::theme::Theme;
use seqforge_core::DispatchError;

use crate::config::{Config, Settings};
use crate::settings_dialog::LookTarget;

/// The theme-shaped table of a theme and the view settings: the thing a look is a patch of.
pub(crate) fn tree(theme: &Theme, settings: &Settings) -> Table {
    let mut t: Table = toml::from_str(&theme.to_toml()).unwrap_or_default();
    t.remove("features");
    if let Ok(Value::Table(view)) = Value::try_from(settings.view()) {
        t.insert("view".into(), Value::Table(view));
    }
    t
}

/// `base` with the look `text` laid over it. A look that does not read (a hand-edited file)
/// is an error the caller can show; the file is then drawn with the app's own config.
pub(crate) fn effective(base: &Config, text: &str) -> Result<Config, String> {
    let look = seqforge_session::look::parse(text)?;
    let merged = seqforge_session::look::merged(&tree(&base.theme, &base.settings), &look);
    let mut theme: Theme = Value::Table(merged).try_into().map_err(|e| format!("look: {e}"))?;
    theme.kinds = base.theme.kinds.clone();
    let mut settings = base.settings.clone();
    if let Some(view) = &theme.view {
        settings.apply_view(view);
    }
    // A different epoch makes the minimap and layout caches redraw for this look.
    let mut h = std::collections::hash_map::DefaultHasher::new();
    (base.epoch, text).hash(&mut h);
    Ok(Config { settings, theme, keybindings: base.keybindings.clone(), epoch: h.finish() })
}

/// The configs the open files are drawn with, by look text. Cleared whenever the app's own
/// config changes, since every look is laid over it.
#[derive(Default)]
pub struct LookCache {
    epoch: u64,
    made: HashMap<String, Arc<Config>>,
    /// Looks that did not read, so the error is kept rather than redone every frame.
    pub bad: HashMap<String, String>,
}

impl LookCache {
    /// What to draw a file with: the app's config, or it with the file's look laid over.
    pub fn config(&mut self, base: &Arc<Config>, look: Option<&str>) -> Arc<Config> {
        let Some(text) = look else { return base.clone() };
        if self.epoch != base.epoch {
            self.epoch = base.epoch;
            self.made.clear();
            self.bad.clear();
        }
        if let Some(c) = self.made.get(text) {
            return c.clone();
        }
        match effective(base, text) {
            Ok(c) => {
                let c = Arc::new(c);
                self.made.insert(text.to_string(), c.clone());
                c
            }
            Err(e) => {
                self.bad.insert(text.to_string(), e);
                base.clone()
            }
        }
    }
}

/// Open the view-settings dialog on one file: it starts from what that file is drawn with now.
pub(crate) fn open_dialog(state: &mut crate::app::AppState, target: LookTarget) -> Result<(), DispatchError> {
    let (look, name) = match target {
        LookTarget::View(v) => {
            let name = state
                .workspace
                .view(v)
                .and_then(|view| state.workspace.buffers.get(view.buffer_id))
                .and_then(|arc| arc.read().ok().map(|b| seqforge_session::display_name(&b)))
                .ok_or(DispatchError::ViewNotFound(v))?;
            (state.workspace.view_look(v), name)
        }
        LookTarget::Peptide(id) => {
            let d = state.peptides.get(id).ok_or_else(|| DispatchError::InvalidInput("no such peptide".into()))?;
            (d.look.clone(), d.name.clone())
        }
    };
    let shown = state.look_cache.config(&state.config, look.as_deref());
    state.settings_dialog = Some(crate::settings_dialog::SettingsDialog::for_file(&state.config, &shown, target, name));
    Ok(())
}

/// Give a file its new look (or, with `None`, take it away): it is kept in the file's buffer or
/// peptide, marks it unsaved, and is written with the next Save. The `look` verb does the same
/// one key at a time.
pub(crate) fn apply(
    state: &mut crate::app::AppState,
    target: LookTarget,
    look: Option<String>,
) -> Result<Option<seqforge_core::ViewerResponse>, DispatchError> {
    if let Some(text) = &look {
        effective(&state.config, text).map_err(DispatchError::InvalidInput)?;
    }
    match target {
        LookTarget::View(v) => {
            state.workspace.with_buffer_mut(v, |_view, buf, ann| {
                if ann.look != look {
                    ann.look = look;
                    buf.dirty = true;
                }
            })?;
        }
        LookTarget::Peptide(id) => {
            let d = state.peptides.get_mut(id).ok_or_else(|| DispatchError::InvalidInput("no such peptide".into()))?;
            if d.look != look {
                d.look = look;
                d.mark_unsaved();
            }
        }
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A look changes only what it names, and an empty one changes nothing.
    #[test]
    fn a_look_is_laid_over_the_app_config() {
        let base = Config::default();
        let mut look = Table::new();
        let tree = tree(&base.theme, &base.settings);
        seqforge_session::look::set(&tree, &mut look, "font.sequence_size", "21").unwrap();
        seqforge_session::look::set(&tree, &mut look, "colors.ui.sequence_bg", "#102030").unwrap();
        let text = seqforge_session::look::to_text(&look).unwrap();
        let c = effective(&base, &text).unwrap();
        assert_eq!(c.settings.font.sequence_size, 21.0);
        assert_ne!(base.settings.font.sequence_size, 21.0);
        assert!(c.theme.ui.sequence_bg.is_some());
        assert_eq!(c.settings.editor.bases_per_line, base.settings.editor.bases_per_line);
        assert_ne!(c.epoch, base.epoch);
    }

    /// The same look is made once; a new app config makes it again.
    #[test]
    fn the_cache_follows_the_app_config() {
        let base = Arc::new(Config::default());
        let mut cache = LookCache::default();
        let text = "[view.font]\nsequence_size = 19.0\n";
        let a = cache.config(&base, Some(text));
        let b = cache.config(&base, Some(text));
        assert!(Arc::ptr_eq(&a, &b));
        assert!(Arc::ptr_eq(&cache.config(&base, None), &base));
        let next = Arc::new(Config { epoch: 5, ..Config::default() });
        assert!(!Arc::ptr_eq(&cache.config(&next, Some(text)), &a));
        // A look that does not read falls back to the app's.
        assert!(Arc::ptr_eq(&cache.config(&next, Some("[terminal]\nshell=\"x\"")), &next));
        assert_eq!(cache.bad.len(), 1);
    }
}
