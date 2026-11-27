//! The common-primers library as the session layer serves it: the shipped
//! oligos plus the user's own (`common_primers.csv` in the config directory),
//! browsed, extended and applied to a document through the `common-primer*` and
//! `detect-primers` verbs.
//!
//! The matching itself is `seqforge_bio::detect_primers` (the ordinary primer
//! binding engine); this module owns what bio cannot — where the user's file
//! lives, and the document's primers (which hits are already on it, and adding
//! the rest as bound primers).

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use seqforge_bio::CommonPrimer;
use seqforge_core::{
    CommonPrimerInfo, DetectedPrimer, DispatchError, Primer, Span, Topology, ViewId, ViewerResponse,
};

use crate::workspace::Workspace;

/// Where the library's file lives: `common_primers.csv` in the install data directory.
pub fn default_path() -> PathBuf {
    crate::tables::data_dir().join("common_primers.csv")
}

/// The shipped library as CSV text.
pub(crate) fn shipped_csv() -> String {
    seqforge_bio::common_primers_to_csv(seqforge_bio::builtin_primers())
}

/// The library's file as CSV text (written from the shipped library first when there is none).
pub fn sync_file(path: &Path) -> Result<String, DispatchError> {
    crate::tables::sync(path, &shipped_csv())
}

/// The whole library: one plain, editable file.
pub struct Library {
    pub primers: Vec<CommonPrimer>,
    /// File rows that could not be used, ready to show.
    pub warnings: Vec<String>,
}

impl Library {
    /// Load the library from its file (see [`sync_file`]). With no path, or a
    /// file that cannot be read, the shipped entries alone are used (the reason is in `warnings`).
    pub fn load(path: Option<&Path>) -> Self {
        let mut primers = seqforge_bio::builtin_primers().to_vec();
        let mut warnings = Vec::new();
        if let Some(path) = path {
            match sync_file(path) {
                Ok(text) => {
                    let (all, w) = seqforge_bio::parse_common_primers_csv(&text);
                    let label = file_label(path);
                    warnings.extend(w.into_iter().map(|w| format!("{label}: {w}")));
                    primers = all;
                }
                Err(e) => warnings.push(e.to_string()),
            }
        }
        Self { primers, warnings }
    }
}

fn file_label(path: &Path) -> String {
    path.file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.display().to_string())
}

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

fn user_path(ws: &Workspace) -> Result<PathBuf, DispatchError> {
    ws.common_primers_path()
        .map(Path::to_path_buf)
        .ok_or_else(|| invalid("no common-primers location is configured for this workspace"))
}

fn info(p: &CommonPrimer, full: bool) -> CommonPrimerInfo {
    CommonPrimerInfo {
        name: p.name.clone(),
        length: p.sequence.len(),
        note: p.note.clone(),
        sequence: if full {
            p.sequence.clone()
        } else {
            String::new()
        },
        tm: seqforge_bio::primer_qc(&p.sequence).tm.ok(),
    }
}

/// Write the whole library back, as it is.
fn write_all(path: &Path, all: &[CommonPrimer]) -> Result<(), DispatchError> {
    crate::tables::save(path, &seqforge_bio::common_primers_to_csv(all)).map(|_| ())
}

// ── Browse / add / edit / remove ──────────────────────────────────────────────

/// `common-primers`: the library, optionally filtered.
pub fn list(
    ws: &Workspace,
    query: Option<&str>,
    full: bool,
) -> Result<ViewerResponse, DispatchError> {
    let lib = Library::load(ws.common_primers_path());
    let query = query
        .map(|q| q.trim().to_lowercase())
        .filter(|q| !q.is_empty());
    let primers: Vec<CommonPrimerInfo> = lib
        .primers
        .iter()
        .filter(|p| {
            query.as_ref().is_none_or(|q| {
                p.name.to_lowercase().contains(q) || p.note.to_lowercase().contains(q)
            })
        })
        .map(|p| info(p, full))
        .collect();
    Ok(ViewerResponse::CommonPrimers {
        count: primers.len(),
        primers,
        warnings: lib.warnings,
    })
}

/// Refuse an entry whose name or oligo another entry already has.
fn check_unique(
    lib: &Library,
    new: &CommonPrimer,
    replacing: Option<&str>,
) -> Result<(), DispatchError> {
    for p in &lib.primers {
        if replacing.is_some_and(|r| p.name.eq_ignore_ascii_case(r)) {
            continue;
        }
        if p.name.eq_ignore_ascii_case(&new.name) {
            return Err(invalid(format!(
                "the library already has an entry named {:?}",
                p.name
            )));
        }
        if p.sequence == new.sequence {
            return Err(invalid(format!(
                "that sequence is already in the library as {:?}",
                p.name
            )));
        }
    }
    Ok(())
}

/// `common-primer-add`: validate and add to the library's file.
pub fn add_entry(
    ws: &Workspace,
    name: &str,
    sequence: &str,
    note: &str,
) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws)?;
    let primer = seqforge_bio::new_common_primer(name, sequence, note).map_err(invalid)?;
    let lib = Library::load(Some(&path));
    check_unique(&lib, &primer, None)?;
    let mut all = lib.primers;
    all.push(primer.clone());
    write_all(&path, &all)?;
    Ok(ViewerResponse::CommonPrimers {
        count: 1,
        primers: vec![info(&primer, true)],
        warnings: Vec::new(),
    })
}

/// `common-primer-edit`: change fields of an entry.
pub fn edit_entry(
    ws: &Workspace,
    name: &str,
    new_name: Option<&str>,
    sequence: Option<&str>,
    note: Option<&str>,
) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws)?;
    let name = name.trim();
    let lib = Library::load(Some(&path));
    let Some(at) = lib.primers.iter().position(|p| p.name.eq_ignore_ascii_case(name)) else {
        return Err(invalid(format!("no entry named {name:?} in the library")));
    };
    let old = lib.primers[at].clone();
    let primer = seqforge_bio::new_common_primer(
        new_name.unwrap_or(&old.name),
        sequence.unwrap_or(&old.sequence),
        note.unwrap_or(&old.note),
    )
    .map_err(invalid)?;
    check_unique(&lib, &primer, Some(&old.name))?;
    let mut all = lib.primers;
    all[at] = primer.clone();
    write_all(&path, &all)?;
    Ok(ViewerResponse::CommonPrimers {
        count: 1,
        primers: vec![info(&primer, true)],
        warnings: Vec::new(),
    })
}

/// `common-primer-remove`: drop an entry.
pub fn remove_entry(ws: &Workspace, name: &str) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws)?;
    let lib = Library::load(Some(&path));
    let name = name.trim();
    let Some(at) = lib.primers.iter().position(|p| p.name.eq_ignore_ascii_case(name)) else {
        return Err(invalid(format!("no entry named {name:?} in the library")));
    };
    let mut all = lib.primers;
    all.remove(at);
    write_all(&path, &all)?;
    Ok(ViewerResponse::Ok)
}

// ── Detect ────────────────────────────────────────────────────────────────────

/// `detect-primers` arguments, after the request is unpacked.
pub struct DetectParams {
    pub max_mismatches: usize,
    pub min_footprint: usize,
    pub add: bool,
    pub only: Vec<String>,
}

/// Whether `only` selects this hit: a bare name matches every site, `Name@START`
/// one.
fn picked(only: &[String], hit: &DetectedPrimer) -> bool {
    only.iter().any(|o| match o.rsplit_once('@') {
        Some((name, start)) => {
            name.trim().eq_ignore_ascii_case(&hit.name)
                && start.trim().parse::<usize>().ok() == Some(hit.span.start)
        }
        None => o.trim().eq_ignore_ascii_case(&hit.name),
    })
}

/// `detect-primers`: find the library's primers on the document; with `add`, add
/// the ones not already there as primers bound where they were found, in one undo
/// step.
pub fn detect(
    ws: &mut Workspace,
    vid: ViewId,
    p: DetectParams,
) -> Result<ViewerResponse, DispatchError> {
    let lib = Library::load(ws.common_primers_path());
    let (seq, circular, existing) = ws.with_buffer(vid, |_, buf, ann| {
        let existing: Vec<(String, Option<Span>)> = ann
            .primers()
            .map(|pr| (pr.sequence.clone(), pr.binding))
            .collect();
        (
            buf.text.clone(),
            matches!(buf.topology, Topology::Circular),
            existing,
        )
    })?;

    let found = seqforge_bio::detect_primers(
        &seq,
        &lib.primers,
        circular,
        p.max_mismatches,
        p.min_footprint,
    );
    let hits: Vec<DetectedPrimer> = found
        .iter()
        .map(|d| {
            let lp = &lib.primers[d.primer];
            DetectedPrimer {
                name: lp.name.clone(),
                sequence: lp.sequence.clone(),
                span: d.span,
                strand: d.strand,
                mismatches: d.mismatches,
                note: lp.note.clone(),
                annotated: existing
                    .iter()
                    .any(|(s, b)| s.eq_ignore_ascii_case(&lp.sequence) && *b == Some(d.span)),
            }
        })
        .collect();

    let mut added = 0;
    if p.add {
        for o in &p.only {
            if !hits.iter().any(|h| picked(std::slice::from_ref(o), h)) {
                return Err(invalid(format!("no detected primer matches --only {o:?}")));
            }
        }
        let chosen: Vec<&DetectedPrimer> = hits
            .iter()
            .filter(|h| p.only.is_empty() || picked(&p.only, h))
            .filter(|h| !h.annotated)
            .collect();
        if !chosen.is_empty() {
            ws.edit_annotations(vid, |ann, _| {
                for h in &chosen {
                    let mut qualifiers = BTreeMap::new();
                    if !h.note.is_empty() {
                        qualifiers.insert("note".to_string(), Some(h.note.clone()));
                    }
                    ann.add_primer(Primer {
                        id: Default::default(), // reassigned by `add_primer`
                        name: h.name.clone(),
                        sequence: h.sequence.clone(),
                        binding: Some(h.span),
                        strand: h.strand,
                        qualifiers,
                    });
                }
                Ok(())
            })?;
            added = chosen.len();
        }
    }

    Ok(ViewerResponse::DetectedPrimers {
        count: hits.len(),
        added,
        hits,
        warnings: lib.warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Target, ViewerRequest};

    fn temp_csv(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "seqforge-cp-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        dir.join("common_primers.csv")
    }

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn workspace(path: Option<PathBuf>) -> Workspace {
        let mut ws = Workspace::default();
        ws.set_common_primers_path(path);
        ws
    }

    fn add(name: &str, seq: &str) -> ViewerRequest {
        ViewerRequest::CommonPrimerAdd {
            name: name.into(),
            sequence: seq.into(),
            note: "mine".into(),
        }
    }

    fn detect_req(add: bool) -> ViewerRequest {
        ViewerRequest::DetectPrimers {
            max_mismatches: 1,
            min_footprint: 14,
            only: Vec::new(),
            add,
            input: None,
            target: Target::active(),
        }
    }

    #[test]
    fn the_library_lists_filters_and_reports_tm() {
        let mut ws = workspace(None);
        let ViewerResponse::CommonPrimers { primers, .. } = run(
            &mut ws,
            ViewerRequest::CommonPrimers {
                query: Some("t7".into()),
                full: true,
            },
        )
        .unwrap() else {
            panic!()
        };
        assert!(primers.iter().any(|p| p.name == "T7"));
        let t7 = primers.iter().find(|p| p.name == "T7").unwrap();
        assert_eq!(t7.sequence, "TAATACGACTCACTATAGGG");
        assert!(t7.tm.is_some_and(|t| (40.0..70.0).contains(&t)));
    }

    #[test]
    fn entries_are_added_edited_and_removed() {
        let path = temp_csv("crud");
        let mut ws = workspace(Some(path.clone()));
        run(&mut ws, add("Mine", "GATTACAGATTACAGGCATGCAAGCT")).unwrap();
        run(&mut ws, add("Other", "CCGGTTAACCGGTTAAGGCCTTAAGG")).unwrap();
        // Duplicates by name and by oligo are refused.
        assert!(run(&mut ws, add("mine", "ACGTACGTACGTAAC")).is_err());
        assert!(run(&mut ws, add("Third", "GATTACAGATTACAGGCATGCAAGCT")).is_err());
        assert!(run(&mut ws, add("T7 clone", "TAATACGACTCACTATAGGG")).is_err());

        let edit = |name: &str, new_name: Option<&str>, note: Option<&str>| {
            ViewerRequest::CommonPrimerEdit {
                name: name.into(),
                new_name: new_name.map(Into::into),
                sequence: None,
                note: note.map(Into::into),
            }
        };
        let ViewerResponse::CommonPrimers { primers, .. } =
            run(&mut ws, edit("mine", Some("Mine2"), Some("new"))).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            (primers[0].name.as_str(), primers[0].note.as_str()),
            ("Mine2", "new")
        );
        assert!(
            run(&mut ws, edit("Mine2", Some("other"), None)).is_err(),
            "name clash"
        );
        let names: Vec<_> = Library::load(Some(&path))
            .primers
            .iter()
            .map(|p| p.name.clone())
            .filter(|n| n == "Mine2" || n == "Other")
            .collect();
        assert_eq!(names, ["Mine2", "Other"]);
        run(
            &mut ws,
            ViewerRequest::CommonPrimerRemove {
                name: "Mine2".into(),
            },
        )
        .unwrap();
        assert!(
            run(
                &mut ws,
                ViewerRequest::CommonPrimerRemove {
                    name: "Mine2".into()
                }
            )
            .is_err()
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn a_workspace_without_a_location_cannot_add() {
        let mut ws = workspace(None);
        assert!(run(&mut ws, add("Mine", "GATTACAGATTACAGGCATGCAAGCT")).is_err());
    }

    /// A scratch buffer holding the T7 primer site and the reverse complement of
    /// the M13 reverse primer between filler.
    fn doc(ws: &mut Workspace) {
        let lib = seqforge_bio::builtin_primers();
        let get = |n: &str| lib.iter().find(|p| p.name == n).unwrap().sequence.clone();
        let rc = |s: &str| -> String {
            s.bytes()
                .rev()
                .map(|b| match b {
                    b'A' => 'T',
                    b'C' => 'G',
                    b'G' => 'C',
                    _ => 'A',
                })
                .collect()
        };
        let filler = |seed: u8| -> String {
            (0..120u32)
                .map(|i| b"ACGT"[((i * 7 + u32::from(seed) * 13 + i / 5) % 4) as usize] as char)
                .collect()
        };
        let text = format!(
            "{}{}{}{}{}",
            filler(1),
            get("T7"),
            filler(2),
            rc(&get("M13 rev")),
            filler(3)
        );
        ws.new_buffer("t".into(), text.into_bytes(), Topology::Circular);
    }

    #[test]
    fn detect_finds_primers_on_both_strands_and_add_is_one_undo_step() {
        let mut ws = workspace(None);
        doc(&mut ws);
        let ViewerResponse::DetectedPrimers { hits, added, .. } =
            run(&mut ws, detect_req(false)).unwrap()
        else {
            panic!()
        };
        let names: Vec<_> = hits.iter().map(|h| h.name.as_str()).collect();
        assert!(
            names.contains(&"T7") && names.contains(&"M13 rev"),
            "{names:?}"
        );
        assert_eq!(added, 0, "a plain detect changes nothing");
        assert!(hits.iter().all(|h| !h.annotated));

        let ViewerResponse::DetectedPrimers { added, .. } = run(&mut ws, detect_req(true)).unwrap()
        else {
            panic!()
        };
        assert!(added >= 2);
        let n_primers = ws
            .with_active_buffer(|_, _, ann| ann.primers().count())
            .unwrap();
        assert_eq!(n_primers, added);
        // Running it again finds the same hits, all of them now on the document.
        let ViewerResponse::DetectedPrimers {
            hits, added: again, ..
        } = run(&mut ws, detect_req(true)).unwrap()
        else {
            panic!()
        };
        assert_eq!(again, 0);
        assert!(hits.iter().all(|h| h.annotated));
        // One undo removes them all.
        run(
            &mut ws,
            ViewerRequest::Undo {
                target: Target::active(),
            },
        )
        .unwrap();
        let after = ws
            .with_active_buffer(|_, _, ann| ann.primers().count())
            .unwrap();
        assert_eq!(after, 0);
    }

    /// Every primer of the file, a shipped one too, can be changed or removed; a removed one stays
    /// removed until the defaults are restored.
    #[test]
    fn any_primer_can_be_changed_or_removed_and_restore_defaults_brings_the_shipped_ones_back() {
        let path = temp_csv("system");
        let _ = std::fs::remove_file(&path);
        let mut ws = workspace(Some(path.clone()));
        let get = |ws: &mut Workspace| {
            let ViewerResponse::CommonPrimers { primers, .. } = run(
                ws,
                ViewerRequest::CommonPrimers { query: Some("T7".into()), full: true },
            )
            .unwrap() else {
                panic!()
            };
            primers.into_iter().find(|p| p.name == "T7")
        };
        assert!(get(&mut ws).is_some());
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(!text.lines().next().unwrap().contains("system"), "{text}");
        run(
            &mut ws,
            ViewerRequest::CommonPrimerEdit { name: "T7".into(), new_name: None, sequence: None, note: Some("my note".into()) },
        )
        .unwrap();
        assert_eq!(get(&mut ws).unwrap().note, "my note");
        run(&mut ws, ViewerRequest::CommonPrimerRemove { name: "T7".into() }).unwrap();
        assert!(get(&mut ws).is_none(), "it stays removed");
        crate::tables::restore(&path, &shipped_csv()).unwrap();
        assert!(get(&mut ws).is_some_and(|p| p.note != "my note"));
        let _ = std::fs::remove_file(&path);
    }
}
