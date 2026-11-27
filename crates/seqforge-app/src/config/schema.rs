//! The user-preferences schema (`settings.toml`).
//!
//! It lives in `seqforge-session` so the command line validates a `config-set`
//! against the very same types the app loads; re-exported here so the rest of
//! the app keeps its `crate::config::schema::…` paths.

pub use seqforge_session::settings::*;
