//! "A newer SeqForge is available": asks GitHub for the latest release of the repository the
//! build came from and compares it with this build's version.
//!
//! Only release builds check. The release workflow sets `SEQFORGE_UPDATE_REPO` (`owner/name`)
//! at compile time; a build without it (`cargo run`, a developer's own build) never makes the
//! request, and Help → Check for Updates is greyed out.
//!
//! The startup check is quiet: it says something only when there is a newer version, and a
//! failure (offline, a proxy, GitHub's rate limit) is dropped. Help → Check for Updates… also
//! reports "up to date" and errors.

use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::time::Duration;

/// The repository releases are published from, set at compile time by the release workflow.
pub const REPO: Option<&str> = option_env!("SEQFORGE_UPDATE_REPO");

/// This build's version.
pub const CURRENT: &str = env!("CARGO_PKG_VERSION");

/// A published release.
#[derive(Debug, Clone, PartialEq)]
pub struct Release {
    /// Its version, without the tag's leading `v`.
    pub version: String,
    /// Its page on GitHub, where the installer is downloaded.
    pub url: String,
}

/// The check in flight, and the newer release once found.
#[derive(Default)]
pub struct UpdateCheck {
    running: Option<(Receiver<Result<Release, String>>, bool)>,
    /// A release newer than this build, once a check has found one.
    pub available: Option<Release>,
}

impl std::fmt::Debug for UpdateCheck {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("UpdateCheck")
            .field("running", &self.running.is_some())
            .field("available", &self.available)
            .finish()
    }
}

/// What a finished check has to say.
#[derive(Debug, PartialEq)]
pub enum Outcome {
    Newer(Release),
    UpToDate,
    Failed(String),
}

impl UpdateCheck {
    /// Whether this build can check at all.
    pub fn enabled() -> bool {
        REPO.is_some_and(|r| !r.is_empty())
    }

    /// Whether a check is in flight.
    pub fn busy(&self) -> bool {
        self.running.is_some()
    }

    /// Start a check on a thread. `asked` is true when the user asked for it (Help menu): its
    /// outcome is then always reported. Does nothing when this build cannot check or a check is
    /// already running. `ctx` is repainted when the answer lands, so it is taken in at once.
    pub fn start(&mut self, asked: bool, ctx: &egui::Context) {
        let Some(repo) = REPO.filter(|r| !r.is_empty()) else {
            return;
        };
        if self.running.is_some() {
            return;
        }
        let (tx, rx) = channel();
        let ctx = ctx.clone();
        std::thread::spawn(move || {
            let _ = tx.send(fetch_latest(repo));
            ctx.request_repaint();
        });
        self.running = Some((rx, asked));
    }

    /// Take in a finished check. Returns what to tell the user: a newer release always, and
    /// "up to date" or the error only when the user asked.
    pub fn poll(&mut self) -> Option<Outcome> {
        let (rx, asked) = self.running.as_ref()?;
        let asked = *asked;
        let result = match rx.try_recv() {
            Ok(r) => r,
            Err(TryRecvError::Empty) => return None,
            Err(TryRecvError::Disconnected) => Err("the update check stopped".into()),
        };
        self.running = None;
        match result {
            Ok(release) if is_newer(&release.version, CURRENT) => {
                self.available = Some(release.clone());
                Some(Outcome::Newer(release))
            }
            Ok(_) => asked.then_some(Outcome::UpToDate),
            Err(e) => asked.then_some(Outcome::Failed(e)),
        }
    }
}

/// The latest (non-draft, non-prerelease) release of `repo` (`owner/name`). Blocking.
fn fetch_latest(repo: &str) -> Result<Release, String> {
    let agent = ureq::AgentBuilder::new()
        .timeout(Duration::from_secs(15))
        .build();
    let url = format!("https://api.github.com/repos/{repo}/releases/latest");
    let resp = agent
        .get(&url)
        .set("Accept", "application/vnd.github+json")
        .set(
            "User-Agent",
            concat!("SeqForge/", env!("CARGO_PKG_VERSION")),
        )
        .call()
        .map_err(|e| match e {
            ureq::Error::Status(404, _) => "no release has been published yet".to_string(),
            ureq::Error::Status(code, _) => format!("GitHub answered {code}"),
            ureq::Error::Transport(t) => format!("cannot reach GitHub: {t}"),
        })?;
    let body = resp
        .into_string()
        .map_err(|e| format!("unreadable answer from GitHub: {e}"))?;
    let json: serde_json::Value =
        serde_json::from_str(&body).map_err(|e| format!("unreadable answer from GitHub: {e}"))?;
    parse_release(&json).ok_or_else(|| "unreadable answer from GitHub".to_string())
}

fn parse_release(json: &serde_json::Value) -> Option<Release> {
    let tag = json.get("tag_name")?.as_str()?;
    let url = json.get("html_url")?.as_str()?;
    Some(Release {
        version: tag.trim_start_matches(['v', 'V']).to_string(),
        url: url.to_string(),
    })
}

/// The numeric part of a version (`1.2.3`, `1.2`, `1.2.3-beta` → 1, 2, 3), or `None` when it
/// does not start with a number.
fn numbers(version: &str) -> Option<Vec<u64>> {
    let core = version
        .trim()
        .trim_start_matches(['v', 'V'])
        .split(['-', '+'])
        .next()?;
    core.split('.').map(|p| p.parse().ok()).collect()
}

/// Whether `latest` is a later version than `current`. An unreadable version is never newer.
pub fn is_newer(latest: &str, current: &str) -> bool {
    match (numbers(latest), numbers(current)) {
        (Some(mut a), Some(mut b)) => {
            let n = a.len().max(b.len());
            a.resize(n, 0);
            b.resize(n, 0);
            a > b
        }
        _ => false,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn compares_versions_by_number() {
        assert!(is_newer("0.2.0", "0.1.0"));
        assert!(is_newer("v0.10.0", "0.9.3"));
        assert!(is_newer("1.0", "0.99.99"));
        assert!(!is_newer("0.1.0", "0.1.0"));
        assert!(!is_newer("0.1", "0.1.0"));
        assert!(!is_newer("0.1.0", "0.2.0"));
        assert!(!is_newer("nightly", "0.1.0"));
        // A pre-release tag counts as its numbers: never newer than the same release.
        assert!(!is_newer("0.2.0-beta", "0.2.0"));
    }

    #[test]
    fn reads_the_tag_and_page_of_a_release() {
        let json = serde_json::json!({
            "tag_name": "v0.3.1",
            "html_url": "https://github.com/o/seqforge/releases/tag/v0.3.1",
            "draft": false,
        });
        assert_eq!(
            parse_release(&json),
            Some(Release {
                version: "0.3.1".into(),
                url: "https://github.com/o/seqforge/releases/tag/v0.3.1".into(),
            })
        );
        assert_eq!(
            parse_release(&serde_json::json!({ "message": "Not Found" })),
            None
        );
    }

    /// Asks GitHub itself (network): `cargo test -p seqforge-app update_check -- --ignored`.
    #[test]
    #[ignore]
    fn asks_github_for_the_latest_release() {
        let r = fetch_latest("rust-lang/rust").expect("rust-lang/rust has releases");
        assert!(numbers(&r.version).is_some(), "{r:?}");
        assert!(
            r.url
                .starts_with("https://github.com/rust-lang/rust/releases/"),
            "{r:?}"
        );
        let none = fetch_latest("rust-lang/this-repository-does-not-exist").unwrap_err();
        assert_eq!(none, "no release has been published yet");
    }
}
