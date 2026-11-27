//! Custom enzyme lists and the default enzyme set — the `enzymes.toml` store.
//!
//! ```toml
//! default = "Cloning set"        # a list name OR a built-in preset keyword
//!
//! [lists]
//! "Cloning set" = ["EcoRI", "BamHI", "HindIII"]
//! ```
//!
//! This is the one implementation behind every face (Settings dialog, Cut-sites
//! tab, `seqforge enzyme-*`, the socket): the verbs in
//! [`seqforge_core::ViewerRequest`] land in [`crate::execute`], which calls the
//! functions here. The file is the source of truth — nothing is cached — so a
//! list saved from the CLI is visible to a running app the next time it looks.
//!
//! A list holds concrete enzyme names only. A *preset* (`unique`, `golden gate`,
//! …) depends on the molecule, so it can be the **default** but not a list
//! member; it is resolved per sequence when a view opens.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use directories::ProjectDirs;
use seqforge_core::{BioOps, DispatchError, EnzymeListInfo};
use serde::{Deserialize, Serialize};

/// SeqForge's per-user config directory. Shared with the app's own config files
/// (`settings.toml`, `themes/`, …) so everything lives in one place.
///
/// `SEQFORGE_CONFIG_DIR`, when set, replaces it — for sandboxes, tests, CI and
/// portable installs. The app and the CLI both resolve through here, so they
/// always agree.
pub fn config_dir() -> PathBuf {
    if let Some(dir) = std::env::var_os("SEQFORGE_CONFIG_DIR").filter(|d| !d.is_empty()) {
        return PathBuf::from(dir);
    }
    ProjectDirs::from("dev", "seqforge", "SeqForge")
        .map(|d| d.config_dir().to_path_buf())
        .unwrap_or_else(|| PathBuf::from(".seqforge-config"))
}

/// Where `enzymes.toml` lives.
pub fn default_path() -> PathBuf {
    config_dir().join("enzymes.toml")
}

/// The on-disk shape. Missing keys / a missing file mean "no lists, no default".
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct EnzymeLists {
    /// A list name or a built-in preset keyword; `None` = new views show nothing.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub default: Option<String>,
    /// Custom lists, name → enzyme names (canonical REBASE spelling).
    pub lists: BTreeMap<String, Vec<String>>,
}

/// What a new view should open with, resolved from [`EnzymeLists::default`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum DefaultSpec {
    /// A custom list: show exactly these enzymes.
    Names(Vec<String>),
    /// A built-in preset keyword; resolved against each molecule.
    Preset(String),
}

impl EnzymeLists {
    /// Read `path`. A missing file is an empty store; a malformed one is an error
    /// (so a typo is reported rather than silently discarding the user's lists).
    pub fn load(path: &Path) -> Result<Self, String> {
        match std::fs::read_to_string(path) {
            Ok(body) => toml::from_str(&body).map_err(|e| format!("{}: {e}", path.display())),
            Err(e) if e.kind() == std::io::ErrorKind::NotFound => Ok(Self::default()),
            Err(e) => Err(format!("{}: {e}", path.display())),
        }
    }

    pub fn save(&self, path: &Path) -> Result<(), String> {
        if let Some(parent) = path.parent() {
            std::fs::create_dir_all(parent)
                .map_err(|e| format!("create {}: {e}", parent.display()))?;
        }
        let body = toml::to_string_pretty(self).map_err(|e| format!("serialize: {e}"))?;
        let header =
            "# SeqForge enzyme lists - managed by Settings > Enzymes and `seqforge enzyme-*`.\n\n";
        std::fs::write(path, format!("{header}{body}"))
            .map_err(|e| format!("write {}: {e}", path.display()))
    }

    /// The list called `name` (case-insensitive), with its stored spelling.
    pub fn find(&self, name: &str) -> Option<(&String, &Vec<String>)> {
        let want = name.trim();
        self.lists
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(want))
    }

    /// Lists as the wire/GUI shape, sorted by name.
    pub fn infos(&self) -> Vec<EnzymeListInfo> {
        self.lists
            .iter()
            .map(|(name, enzymes)| EnzymeListInfo {
                name: name.clone(),
                enzymes: enzymes.clone(),
            })
            .collect()
    }

    /// Resolve the stored default for a new view. A default naming a list that no
    /// longer exists resolves to nothing (rather than being guessed at).
    pub fn default_spec(&self) -> Option<DefaultSpec> {
        let d = self.default.as_deref()?;
        match self.find(d) {
            Some((_, names)) => Some(DefaultSpec::Names(names.clone())),
            None => match seqforge_bio::parse_enzyme_query(d) {
                seqforge_bio::EnzymeQuery::Preset(_) | seqforge_bio::EnzymeQuery::All => {
                    Some(DefaultSpec::Preset(d.to_string()))
                }
                _ => None,
            },
        }
    }

    /// Expand a query that is exactly a saved list's name into its enzyme names
    /// (`"Cloning set"` → `"EcoRI BamHI HindIII"`), so `enzymes "Cloning set"` works
    /// everywhere the enzyme grammar is accepted. Anything else is returned as is.
    pub fn expand_query(&self, query: &str) -> String {
        match self.find(query) {
            Some((_, names)) => names.join(" "),
            None => query.to_string(),
        }
    }

    /// Create or replace a list (case-insensitively keyed; the new spelling
    /// wins). `names` are validated and canonicalised first.
    pub fn save_list(
        &mut self,
        bio: &dyn BioOps,
        name: &str,
        names: &[String],
    ) -> Result<(), DispatchError> {
        let name = name.trim();
        if name.is_empty() {
            return Err(DispatchError::InvalidInput(
                "a list needs a name".to_string(),
            ));
        }
        if seqforge_bio::parse_enzyme_query(name)
            != seqforge_bio::EnzymeQuery::Names(vec![name.to_string()])
            && !name.contains(' ')
        {
            // `all`, `unique`, `gg`, … would be ambiguous with the built-in
            // presets everywhere a query is accepted.
            return Err(DispatchError::InvalidInput(format!(
                "{name:?} is a built-in preset keyword; pick another list name"
            )));
        }
        let canonical = canonical_names(bio, names)?;
        if let Some(existing) = self.find(name).map(|(k, _)| k.clone()) {
            self.lists.remove(&existing);
            if self
                .default
                .as_deref()
                .is_some_and(|d| d.eq_ignore_ascii_case(&existing))
            {
                self.default = Some(name.to_string());
            }
        }
        self.lists.insert(name.to_string(), canonical);
        Ok(())
    }

    /// Delete a list; if it was the default, the default is cleared too.
    pub fn delete_list(&mut self, name: &str) -> Result<(), DispatchError> {
        let key = self
            .find(name)
            .map(|(k, _)| k.clone())
            .ok_or_else(|| self.unknown_list(name))?;
        self.lists.remove(&key);
        if self
            .default
            .as_deref()
            .is_some_and(|d| d.eq_ignore_ascii_case(&key))
        {
            self.default = None;
        }
        Ok(())
    }

    /// Set (`Some`) or clear (`None`) the default: a saved list name or a
    /// built-in preset keyword.
    pub fn set_default(&mut self, name: Option<&str>) -> Result<(), DispatchError> {
        let Some(name) = name.map(str::trim).filter(|n| !n.is_empty()) else {
            self.default = None;
            return Ok(());
        };
        if let Some((stored, _)) = self.find(name) {
            self.default = Some(stored.clone());
            return Ok(());
        }
        match seqforge_bio::parse_enzyme_query(name) {
            seqforge_bio::EnzymeQuery::Preset(_) | seqforge_bio::EnzymeQuery::All => {
                self.default = Some(name.to_string());
                Ok(())
            }
            seqforge_bio::EnzymeQuery::Clear => {
                self.default = None;
                Ok(())
            }
            seqforge_bio::EnzymeQuery::Names(_) => Err(self.unknown_list(name)),
        }
    }

    fn unknown_list(&self, name: &str) -> DispatchError {
        let have: Vec<&str> = self.lists.keys().map(String::as_str).collect();
        DispatchError::InvalidInput(format!(
            "no enzyme list or preset called {name:?} (lists: {})",
            if have.is_empty() {
                "none".to_string()
            } else {
                have.join(", ")
            }
        ))
    }
}

/// Split free text / argument lists into enzyme names, check each against the
/// REBASE library, and return the canonical spellings (deduplicated, in order).
/// Presets are rejected — a list holds concrete enzymes — and unknown names are
/// reported together.
pub fn canonical_names(bio: &dyn BioOps, raw: &[String]) -> Result<Vec<String>, DispatchError> {
    let mut out: Vec<String> = Vec::new();
    let mut unknown: Vec<String> = Vec::new();
    for tok in raw
        .iter()
        .flat_map(|s| s.split(|c: char| c.is_whitespace() || c == ','))
        .filter(|t| !t.is_empty())
    {
        if !matches!(
            seqforge_bio::parse_enzyme_query(tok),
            seqforge_bio::EnzymeQuery::Names(_)
        ) {
            return Err(DispatchError::InvalidInput(format!(
                "{tok:?} is a preset, not an enzyme; a list holds enzyme names \
                 (use `enzyme-default` to make a preset the default)"
            )));
        }
        match bio.resolve_enzyme_names(&[], tok, false).into_iter().next() {
            Some(canon) => {
                if !out.contains(&canon) {
                    out.push(canon);
                }
            }
            None => unknown.push(tok.to_string()),
        }
    }
    if !unknown.is_empty() {
        return Err(DispatchError::InvalidInput(format!(
            "unknown enzyme(s): {}",
            unknown.join(", ")
        )));
    }
    if out.is_empty() {
        return Err(DispatchError::InvalidInput(
            "a list needs at least one enzyme".to_string(),
        ));
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Bio;

    fn tmp(tag: &str) -> PathBuf {
        let mut p = std::env::temp_dir();
        p.push(format!(
            "seqforge-enzlists-{tag}-{}-{:?}.toml",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_file(&p);
        p
    }

    #[test]
    fn missing_file_is_empty_and_save_load_round_trips() {
        let path = tmp("roundtrip");
        assert_eq!(EnzymeLists::load(&path).unwrap(), EnzymeLists::default());

        let mut l = EnzymeLists::default();
        l.save_list(
            &Bio,
            "Cloning set",
            &["ecori".into(), "BamHI, hindiii".into()],
        )
        .unwrap();
        l.set_default(Some("cloning SET")).unwrap();
        l.save(&path).unwrap();

        let back = EnzymeLists::load(&path).unwrap();
        assert_eq!(back, l);
        assert_eq!(
            back.lists["Cloning set"],
            vec!["EcoRI", "BamHI", "HindIII"],
            "names are canonicalised"
        );
        assert_eq!(back.default.as_deref(), Some("Cloning set"));
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn a_malformed_file_is_an_error_not_silently_empty() {
        let path = tmp("bad");
        std::fs::write(&path, "default = [not toml").unwrap();
        assert!(EnzymeLists::load(&path).is_err());
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn unknown_enzymes_and_presets_are_rejected_with_a_clear_message() {
        let mut l = EnzymeLists::default();
        let err = l
            .save_list(&Bio, "x", &["EcoRI".into(), "NotAnEnzyme".into()])
            .unwrap_err()
            .to_string();
        assert!(err.contains("NotAnEnzyme"), "{err}");
        assert!(
            l.lists.is_empty(),
            "a rejected save must not store anything"
        );

        let err = l
            .save_list(&Bio, "x", &["unique".into()])
            .unwrap_err()
            .to_string();
        assert!(err.contains("preset"), "{err}");
        assert!(
            l.save_list(&Bio, "x", &[]).is_err(),
            "empty lists are refused"
        );
        // A list can't be named like a preset keyword.
        assert!(l.save_list(&Bio, "unique", &["EcoRI".into()]).is_err());
    }

    #[test]
    fn default_can_be_a_list_or_a_preset_and_resolves_per_kind() {
        let mut l = EnzymeLists::default();
        l.save_list(&Bio, "Mine", &["EcoRI".into(), "NotI".into()])
            .unwrap();

        l.set_default(Some("mine")).unwrap();
        assert_eq!(
            l.default_spec(),
            Some(DefaultSpec::Names(vec!["EcoRI".into(), "NotI".into()]))
        );

        l.set_default(Some("golden gate")).unwrap();
        assert_eq!(
            l.default_spec(),
            Some(DefaultSpec::Preset("golden gate".into()))
        );

        assert!(l.set_default(Some("no such list")).is_err());
        l.set_default(None).unwrap();
        assert_eq!(l.default_spec(), None);
    }

    #[test]
    fn deleting_the_default_list_clears_the_default_and_unknown_deletes_fail() {
        let mut l = EnzymeLists::default();
        l.save_list(&Bio, "A", &["EcoRI".into()]).unwrap();
        l.set_default(Some("A")).unwrap();
        l.delete_list("a").unwrap();
        assert!(l.lists.is_empty());
        assert_eq!(l.default, None);
        assert!(l.delete_list("A").is_err());
    }

    #[test]
    fn replacing_a_list_is_case_insensitive_and_keeps_it_the_default() {
        let mut l = EnzymeLists::default();
        l.save_list(&Bio, "set", &["EcoRI".into()]).unwrap();
        l.set_default(Some("set")).unwrap();
        l.save_list(&Bio, "SET", &["BamHI".into()]).unwrap();
        assert_eq!(l.lists.len(), 1, "same name, different case → one list");
        assert_eq!(l.lists["SET"], vec!["BamHI"]);
        assert_eq!(l.default.as_deref(), Some("SET"));
    }

    #[test]
    fn a_list_name_expands_inside_an_enzymes_query() {
        let mut l = EnzymeLists::default();
        l.save_list(&Bio, "Cloning set", &["EcoRI".into(), "BamHI".into()])
            .unwrap();
        assert_eq!(l.expand_query("cloning set"), "EcoRI BamHI");
        assert_eq!(l.expand_query("unique"), "unique");
        assert_eq!(l.expand_query("EcoRI"), "EcoRI");
    }
}

/// The verbs end to end: `execute` + a real workspace + the real enzyme table.
#[cfg(test)]
mod verb_tests {
    use super::*;
    use crate::{Bio, NullHost, Workspace, execute};
    use seqforge_core::{Target, ViewerRequest, ViewerResponse};

    fn tmp(tag: &str) -> PathBuf {
        let mut p = std::env::temp_dir();
        p.push(format!(
            "seqforge-enzverbs-{tag}-{}-{:?}.toml",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_file(&p);
        p
    }

    fn puc19() -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../seqforge-bio/tests/fixtures/pUC19.gbk")
    }

    fn ws_with(path: Option<&Path>) -> Workspace {
        let mut ws = Workspace::default();
        ws.set_enzyme_lists_path(path.map(Path::to_path_buf));
        ws
    }

    fn run(
        ws: &mut Workspace,
        req: ViewerRequest,
    ) -> Result<ViewerResponse, seqforge_core::DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn enzymes_req(
        query: &str,
        op: seqforge_core::EnzymeOp,
        vid: seqforge_core::ViewId,
    ) -> ViewerRequest {
        ViewerRequest::Enzymes {
            query: query.into(),
            op,
            target: Target::view(vid),
            dam: true,
            dcm: true,
            cpg: false,
        }
    }

    fn listing(r: ViewerResponse) -> (Vec<(String, Vec<String>)>, Option<String>) {
        match r {
            ViewerResponse::EnzymeLists { lists, default } => (
                lists.into_iter().map(|l| (l.name, l.enzymes)).collect(),
                default,
            ),
            other => panic!("expected EnzymeLists, got {other:?}"),
        }
    }

    #[test]
    fn save_default_list_delete_round_trip_through_the_verbs() {
        let path = tmp("verbs");
        let mut ws = ws_with(Some(&path));

        let r = run(
            &mut ws,
            ViewerRequest::EnzymeListSave {
                name: "Cloning set".into(),
                enzymes: vec!["ecori".into(), "BamHI".into()],
                from_view: false,
                target: Target::active(),
            },
        )
        .unwrap();
        assert_eq!(
            listing(r).0,
            vec![("Cloning set".into(), vec!["EcoRI".into(), "BamHI".into()])]
        );

        let r = run(
            &mut ws,
            ViewerRequest::EnzymeDefault {
                name: Some("cloning set".into()),
                clear: false,
            },
        )
        .unwrap();
        assert_eq!(listing(r).1.as_deref(), Some("Cloning set"));

        // A fresh workspace pointed at the same file sees it: the file is the truth.
        let mut other = ws_with(Some(&path));
        let (lists, default) = listing(run(&mut other, ViewerRequest::EnzymeLists).unwrap());
        assert_eq!(lists.len(), 1);
        assert_eq!(default.as_deref(), Some("Cloning set"));

        let r = run(
            &mut ws,
            ViewerRequest::EnzymeListDelete {
                name: "Cloning set".into(),
            },
        )
        .unwrap();
        let (lists, default) = listing(r);
        assert!(lists.is_empty());
        assert_eq!(
            default, None,
            "deleting the default list clears the default"
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn config_verbs_without_a_configured_location_are_a_clear_error() {
        let mut ws = ws_with(None);
        let err = run(&mut ws, ViewerRequest::EnzymeLists)
            .unwrap_err()
            .to_string();
        assert!(err.contains("no enzyme-list location"), "{err}");
    }

    #[test]
    fn a_new_view_opens_with_a_default_list_and_its_sites_scan() {
        let path = tmp("seedlist");
        let mut lists = EnzymeLists::default();
        lists
            .save_list(&Bio, "Mine", &["EcoRI".into(), "HindIII".into()])
            .unwrap();
        lists.set_default(Some("Mine")).unwrap();
        lists.save(&path).unwrap();

        let mut ws = ws_with(Some(&path));
        let vid = ws.open_path(&puc19(), &Bio).unwrap();
        assert_eq!(
            ws.view(vid).unwrap().active_enzymes,
            vec!["EcoRI", "HindIII"]
        );

        // The scan is lazy: the first read freshens it.
        ws.with_buffer(vid, |v, b, _| {
            assert!(v.cut_sites_stale(b.version), "never scanned yet");
            seqforge_core::rescan_if_stale(v, b, &Bio);
            assert!(v.cut_sites.iter().any(|s| s.enzyme == "EcoRI"));
        })
        .unwrap();
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn a_preset_default_resolves_against_each_molecule_and_survives_add() {
        let path = tmp("seedpreset");
        let mut lists = EnzymeLists::default();
        lists.set_default(Some("unique")).unwrap();
        lists.save(&path).unwrap();

        let mut ws = ws_with(Some(&path));
        let vid = ws.open_path(&puc19(), &Bio).unwrap();
        assert!(ws.view(vid).unwrap().active_enzymes.is_empty());
        assert_eq!(
            ws.view(vid).unwrap().pending_enzyme_query.as_deref(),
            Some("unique")
        );

        // `add` must start from the resolved preset, not from an empty set.
        run(
            &mut ws,
            enzymes_req("NotI", seqforge_core::EnzymeOp::Add, vid),
        )
        .unwrap();
        let v = ws.view(vid).unwrap();
        assert!(v.pending_enzyme_query.is_none(), "resolved");
        assert!(
            v.active_enzymes.len() > 1,
            "unique cutters plus NotI: {:?}",
            v.active_enzymes
        );
        assert!(v.active_enzymes.iter().any(|e| e == "NotI"));
        assert!(
            v.active_enzymes.iter().any(|e| e == "EcoRI"),
            "the unique EcoRI site is kept"
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn no_configured_path_means_views_open_with_nothing_shown() {
        let mut ws = ws_with(None);
        let vid = ws.open_path(&puc19(), &Bio).unwrap();
        let v = ws.view(vid).unwrap();
        assert!(v.active_enzymes.is_empty() && v.pending_enzyme_query.is_none());
    }

    #[test]
    fn enzymes_verb_accepts_a_saved_list_name() {
        let path = tmp("expand");
        let mut ws = ws_with(Some(&path));
        run(
            &mut ws,
            ViewerRequest::EnzymeListSave {
                name: "Two cutters".into(),
                enzymes: vec!["EcoRI".into(), "BamHI".into()],
                from_view: false,
                target: Target::active(),
            },
        )
        .unwrap();
        let vid = ws.open_path(&puc19(), &Bio).unwrap();
        run(
            &mut ws,
            enzymes_req("two cutters", seqforge_core::EnzymeOp::Set, vid),
        )
        .unwrap();
        assert_eq!(ws.view(vid).unwrap().active_enzymes, vec!["EcoRI", "BamHI"]);
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn save_from_view_stores_the_enzymes_currently_shown() {
        let path = tmp("fromview");
        let mut ws = ws_with(Some(&path));
        let vid = ws.open_path(&puc19(), &Bio).unwrap();
        run(
            &mut ws,
            enzymes_req("EcoRI PstI", seqforge_core::EnzymeOp::Set, vid),
        )
        .unwrap();
        let r = run(
            &mut ws,
            ViewerRequest::EnzymeListSave {
                name: "Shown".into(),
                enzymes: vec![],
                from_view: true,
                target: Target::view(vid),
            },
        )
        .unwrap();
        assert_eq!(
            listing(r).0,
            vec![("Shown".into(), vec!["EcoRI".into(), "PstI".into()])]
        );

        // Nothing shown gives a clear error, not an empty list.
        run(
            &mut ws,
            enzymes_req("none", seqforge_core::EnzymeOp::Set, vid),
        )
        .unwrap();
        let err = run(
            &mut ws,
            ViewerRequest::EnzymeListSave {
                name: "Empty".into(),
                enzymes: vec![],
                from_view: true,
                target: Target::view(vid),
            },
        )
        .unwrap_err()
        .to_string();
        assert!(err.contains("no enzymes are shown"), "{err}");
        let _ = std::fs::remove_file(&path);
    }
}
