//! Platform config directory and well-known file paths.
//!
//! All of these are *desired* paths — none are created at startup. The
//! settings/keybindings/theme files are written only when the user applies a
//! change (Edit → Settings…, or `seqforge config-set`); until then the runtime
//! uses embedded defaults entirely.
//!
//! The layout is defined once, in `seqforge-session`'s `ConfigStore`, so the app
//! and the command line can never write to different places.

use std::path::PathBuf;

use seqforge_session::config::ConfigStore;

/// Root config directory for SeqForge on this platform.
/// Falls back to `./.seqforge-config` if the platform lookup fails (rare,
/// but keeps the app usable on minimal/CI environments).
pub fn config_dir() -> PathBuf {
    seqforge_session::config_dir()
}

pub fn settings_path() -> PathBuf {
    ConfigStore::user().settings_path()
}

pub fn keybindings_path() -> PathBuf {
    ConfigStore::user().keybindings_path()
}

pub fn themes_dir() -> PathBuf {
    ConfigStore::user().themes_dir()
}

pub fn theme_path(name: &str) -> PathBuf {
    ConfigStore::user().theme_path(name)
}
