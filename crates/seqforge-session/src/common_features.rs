//! The common-features library as the session layer serves it: the shipped
//! entries plus the user's own (`common_features.csv` in the config directory),
//! browsed, extended and applied to a document through the `common-feature*` and
//! `detect-features` verbs. A protein document is checked against the coding entries
//! (by their translations); the nucleotide-only ones cannot occur in it.
//!
//! The matching itself is `seqforge_bio::detect_common_features`; this module
//! owns what bio cannot — where the user's file lives, and the document's
//! annotations (which hits are already annotated, and adding the rest).

use std::path::{Path, PathBuf};

use seqforge_bio::{CommonFeature, DetectOptions, Detection};
use seqforge_core::{
    CommonFeatureInfo, DetectedFeature, DispatchError, Feature, Location, Span, Topology, ViewId,
    ViewerResponse,
};

use crate::workspace::Workspace;

/// Where the library's file lives: `common_features.csv` in the install data directory.
pub fn default_path() -> PathBuf {
    crate::tables::data_dir().join("common_features.csv")
}

/// The shipped library as CSV text.
pub(crate) fn shipped_csv() -> String {
    seqforge_bio::common_features_to_csv(seqforge_bio::builtin_features())
}

/// The library's file as CSV text (written from the shipped library first when there is none).
pub fn sync_file(path: &Path) -> Result<String, DispatchError> {
    crate::tables::sync(path, &shipped_csv())
}

/// The whole library: one plain, editable file.
pub struct Library {
    pub features: Vec<CommonFeature>,
    /// File rows that could not be used, ready to show.
    pub warnings: Vec<String>,
}

impl Library {
    /// Load the library from its file (see [`sync_file`]). With no path, or a
    /// file that cannot be read, the shipped entries alone are used (the reason is in `warnings`).
    pub fn load(path: Option<&Path>) -> Self {
        let mut features = seqforge_bio::builtin_features().to_vec();
        let mut warnings = Vec::new();
        if let Some(path) = path {
            match sync_file(path) {
                Ok(text) => {
                    let (all, w) = seqforge_bio::parse_common_features_csv(&text);
                    warnings.extend(w.into_iter().map(|w| format!("{}: {w}", file_label(path))));
                    features.clear();
                    for f in all {
                        if features.iter().any(|b: &CommonFeature| b.name.eq_ignore_ascii_case(&f.name)) {
                            warnings.push(format!(
                                "{}: {:?} has the same name as another entry and was skipped",
                                file_label(path),
                                f.name
                            ));
                        } else {
                            features.push(f);
                        }
                    }
                }
                Err(e) => warnings.push(e.to_string()),
            }
        }
        Self { features, warnings }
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

fn info(f: &CommonFeature, full: bool) -> CommonFeatureInfo {
    CommonFeatureInfo {
        name: f.name.clone(),
        kind: f.kind.clone(),
        length: f.sequence.len(),
        coding: f.is_coding(),
        note: f.note.clone(),
        sequence: if full {
            f.sequence.clone()
        } else {
            String::new()
        },
        translation: if full {
            f.translation.clone()
        } else {
            String::new()
        },
    }
}

fn user_path(ws: &Workspace) -> Result<PathBuf, DispatchError> {
    ws.common_features_path()
        .map(Path::to_path_buf)
        .ok_or_else(|| invalid("no common-features location is configured for this workspace"))
}

// ── Browse / add / remove ─────────────────────────────────────────────────────

/// `common-features`: the library, optionally filtered.
pub fn list(
    ws: &Workspace,
    query: Option<&str>,
    kind: Option<&str>,
    full: bool,
) -> Result<ViewerResponse, DispatchError> {
    let lib = Library::load(ws.common_features_path());
    let kind = kind
        .map(seqforge_bio::normalize_kind)
        .transpose()
        .map_err(invalid)?;
    let query = query
        .map(|q| q.trim().to_lowercase())
        .filter(|q| !q.is_empty());
    let features: Vec<CommonFeatureInfo> = lib
        .features
        .iter()
        .filter(|f| kind.as_ref().is_none_or(|k| f.kind.eq_ignore_ascii_case(k)))
        .filter(|f| {
            query.as_ref().is_none_or(|q| {
                f.name.to_lowercase().contains(q)
                    || f.kind.to_lowercase().contains(q)
                    || f.note.to_lowercase().contains(q)
            })
        })
        .map(|f| info(f, full))
        .collect();
    Ok(ViewerResponse::CommonFeatures {
        count: features.len(),
        features,
        warnings: lib.warnings,
    })
}

/// `common-feature-add`: validate and add to the library's file.
pub fn add_entry(
    ws: &Workspace,
    name: &str,
    sequence: &str,
    kind: &str,
    note: &str,
    coding: bool,
) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws)?;
    let feature =
        seqforge_bio::new_common_feature(name, sequence, kind, note, coding).map_err(invalid)?;
    let lib = Library::load(Some(&path));
    if let Some(dup) = lib
        .features
        .iter()
        .find(|f| f.name.eq_ignore_ascii_case(&feature.name))
    {
        return Err(invalid(format!(
            "the library already has an entry named {:?}",
            dup.name
        )));
    }
    if let Some(dup) = lib.features.iter().find(|f| f.sequence == feature.sequence) {
        return Err(invalid(format!(
            "that sequence is already in the library as {:?}",
            dup.name
        )));
    }
    let mut all = lib.features;
    all.push(feature.clone());
    write_all(&path, &all)?;
    Ok(ViewerResponse::CommonFeatures {
        count: 1,
        features: vec![info(&feature, false)],
        warnings: Vec::new(),
    })
}

/// `common-feature-edit`: change fields of an entry.
pub fn edit_entry(
    ws: &Workspace,
    name: &str,
    new_name: Option<&str>,
    sequence: Option<&str>,
    kind: Option<&str>,
    note: Option<&str>,
    coding: Option<bool>,
) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws)?;
    let name = name.trim();
    let lib = Library::load(Some(&path));
    let mut all = lib.features;
    let Some(at) = all.iter().position(|f| f.name.eq_ignore_ascii_case(name)) else {
        return Err(invalid(format!("no entry named {name:?} in the library")));
    };
    let old = all[at].clone();
    let feature = seqforge_bio::new_common_feature(
        new_name.unwrap_or(&old.name),
        sequence.unwrap_or(&old.sequence),
        kind.unwrap_or(&old.kind),
        note.unwrap_or(&old.note),
        coding.unwrap_or_else(|| old.is_coding()),
    )
    .map_err(invalid)?;
    for (i, f) in all.iter().enumerate() {
        if i == at {
            continue; // the entry being edited
        }
        if f.name.eq_ignore_ascii_case(&feature.name) {
            return Err(invalid(format!(
                "the library already has an entry named {:?}",
                f.name
            )));
        }
        if f.sequence == feature.sequence {
            return Err(invalid(format!(
                "that sequence is already in the library as {:?}",
                f.name
            )));
        }
    }
    all[at] = feature.clone();
    write_all(&path, &all)?;
    Ok(ViewerResponse::CommonFeatures {
        count: 1,
        features: vec![info(&feature, true)],
        warnings: Vec::new(),
    })
}

/// `common-feature-remove`: drop an entry.
pub fn remove_entry(ws: &Workspace, name: &str) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws)?;
    let lib = Library::load(Some(&path));
    let name = name.trim();
    let Some(at) = lib.features.iter().position(|f| f.name.eq_ignore_ascii_case(name)) else {
        return Err(invalid(format!("no entry named {name:?} in the library")));
    };
    let mut all = lib.features;
    all.remove(at);
    write_all(&path, &all)?;
    Ok(ViewerResponse::Ok)
}

/// Write the whole library back, as it is.
fn write_all(path: &Path, all: &[CommonFeature]) -> Result<(), DispatchError> {
    crate::tables::save(path, &seqforge_bio::common_features_to_csv(all)).map(|_| ())
}

// ── Detect ────────────────────────────────────────────────────────────────────

/// `detect-features` arguments, after the request is unpacked.
pub struct DetectParams {
    pub min_identity: f64,
    pub min_protein_identity: f64,
    pub kinds: Vec<String>,
    pub all: bool,
    pub add: bool,
    pub only: Vec<String>,
    pub include_annotated: bool,
}

/// An existing feature, reduced to what "already annotated" needs.
struct Existing {
    span: Span,
    label: String,
    kind: String,
}

fn overlap(a: Span, b: Span, n: usize) -> usize {
    let mut total = 0;
    for ra in a.linear_pieces(n).iter() {
        for rb in b.linear_pieces(n).iter() {
            total += ra.end.min(rb.end).saturating_sub(ra.start.max(rb.start));
        }
    }
    total
}

/// The existing feature a hit duplicates: same label or kind, covering the same
/// stretch (so a promoter inside a bigger feature of that kind still counts as
/// new).
fn annotated_as(
    hit: Span,
    label: &str,
    kind: &str,
    existing: &[Existing],
    n: usize,
) -> Option<String> {
    existing
        .iter()
        .find(|e| {
            let ov = overlap(hit, e.span, n) as f64;
            ov >= 0.8 * hit.len as f64
                && ov >= 0.5 * e.span.len as f64
                && (e.label.eq_ignore_ascii_case(label) || e.kind == kind)
        })
        .map(|e| e.label.clone())
}

fn method(d: &Detection) -> &'static str {
    if d.by_translation {
        "translation"
    } else {
        "nucleotide"
    }
}

/// Whether `only` selects this hit: a bare name matches every occurrence,
/// `Name@START` one.
fn picked(only: &[String], hit: &DetectedFeature) -> bool {
    only.iter().any(|o| match o.rsplit_once('@') {
        Some((name, start)) => {
            name.trim().eq_ignore_ascii_case(&hit.name)
                && start.trim().parse::<usize>().ok() == Some(hit.span.start)
        }
        None => o.trim().eq_ignore_ascii_case(&hit.name),
    })
}

/// `detect-features`: match the library against the document; with `add`, add
/// the new hits to it as one undo step.
pub fn detect(
    ws: &mut Workspace,
    vid: ViewId,
    p: DetectParams,
) -> Result<ViewerResponse, DispatchError> {
    for (what, v) in [
        ("min-identity", p.min_identity),
        ("min-protein-identity", p.min_protein_identity),
    ] {
        if !(0.0..=1.0).contains(&v) {
            return Err(invalid(format!("{what} must be between 0 and 1 (got {v})")));
        }
    }
    let kinds: Vec<String> = p
        .kinds
        .iter()
        .map(|k| seqforge_bio::normalize_kind(k).map_err(invalid))
        .collect::<Result<_, _>>()?;
    let lib = Library::load(ws.common_features_path());

    let (seq, circular, protein, existing) = ws.with_buffer(vid, |_, buf, ann| {
        let n = buf.text.len();
        let existing: Vec<Existing> = ann
            .iter()
            .map(|f| Existing {
                span: f
                    .location
                    .as_span()
                    .unwrap_or_else(|| Span::from_range(f.location.bounds(n))),
                label: f.label.clone(),
                kind: f.raw_kind.clone(),
            })
            .collect();
        (
            buf.text.clone(),
            matches!(buf.topology, Topology::Circular),
            buf.molecule.is_protein(),
            existing,
        )
    })?;
    let n = seq.len();

    let opts = DetectOptions {
        min_identity: p.min_identity,
        min_protein_identity: p.min_protein_identity,
        circular,
        collapse: !p.all,
    };
    // A protein is matched against the coding entries' translations only.
    let found = if protein {
        seqforge_bio::detect_in_protein(&seq, &lib.features, opts)
    } else {
        seqforge_bio::detect_common_features(&seq, &lib.features, opts)
    };
    let hits: Vec<DetectedFeature> = found
        .iter()
        .filter(|d| {
            kinds.is_empty()
                || kinds
                    .iter()
                    .any(|k| k.eq_ignore_ascii_case(&lib.features[d.feature].kind))
        })
        .map(|d| {
            let f = &lib.features[d.feature];
            DetectedFeature {
                name: f.name.clone(),
                kind: f.kind.clone(),
                span: d.span,
                strand: d.strand,
                identity: d.identity,
                mismatches: d.mismatches,
                method: method(d).to_string(),
                note: f.note.clone(),
                annotated: annotated_as(d.span, &f.name, &f.kind, &existing, n),
            }
        })
        .collect();

    let mut added = 0;
    if p.add {
        for o in &p.only {
            if !hits.iter().any(|h| picked(std::slice::from_ref(o), h)) {
                return Err(invalid(format!("no detected feature matches --only {o:?}")));
            }
        }
        let chosen: Vec<&DetectedFeature> = hits
            .iter()
            .filter(|h| p.only.is_empty() || picked(&p.only, h))
            .filter(|h| p.include_annotated || h.annotated.is_none())
            .collect();
        if !chosen.is_empty() {
            ws.edit_annotations(vid, |ann, _| {
                for h in &chosen {
                    let mut qualifiers = std::collections::BTreeMap::new();
                    let mut note = h.note.clone();
                    if h.mismatches > 0 {
                        note.push_str(&format!(
                            " Detected at {:.1}% {} identity.",
                            h.identity * 100.0,
                            if h.method == "translation" {
                                "protein"
                            } else {
                                "nucleotide"
                            }
                        ));
                    }
                    if !note.is_empty() {
                        qualifiers.insert("note".to_string(), Some(note));
                    }
                    ann.add(Feature {
                        id: Default::default(), // reassigned by `add`
                        location: Location::from_span(h.span),
                        raw_kind: h.kind.clone(),
                        label: h.name.clone(),
                        strand: h.strand,
                        qualifiers,
                        lineage: None,
                    });
                }
                Ok(())
            })?;
            added = chosen.len();
        }
    }

    Ok(ViewerResponse::DetectedFeatures {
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
    use seqforge_core::{Strand, Target, ViewerRequest};

    fn temp_csv(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!(
            "seqforge-cf-{tag}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = std::fs::remove_dir_all(&dir);
        dir.join("common_features.csv")
    }

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn workspace(path: Option<PathBuf>) -> Workspace {
        let mut ws = Workspace::default();
        ws.set_common_features_path(path);
        ws
    }

    #[test]
    fn a_protein_is_checked_against_the_coding_entries_and_can_be_annotated() {
        let lib = seqforge_bio::builtin_features();
        let egfp = lib.iter().find(|f| f.name == "EGFP").unwrap();
        let body = egfp.translation.trim_end_matches('*');
        let mut ws = workspace(None);
        ws.new_buffer_as(
            "p".into(),
            format!("MKTAY{body}GGS").into_bytes(),
            Topology::Linear,
            seqforge_core::Molecule::Protein,
        );
        let Ok(ViewerResponse::DetectedFeatures { hits, added, .. }) = run(&mut ws, detect_req(true))
        else {
            panic!("detect-features must work on a protein")
        };
        let h = hits.iter().find(|h| h.name == "EGFP").expect("EGFP found");
        assert_eq!((h.span.start, h.span.len, h.strand), (5, body.len(), Strand::Forward));
        assert_eq!(added, hits.len());
        // Run again: now it is annotated and nothing new is added.
        let Ok(ViewerResponse::DetectedFeatures { added, .. }) = run(&mut ws, detect_req(true))
        else {
            panic!()
        };
        assert_eq!(added, 0);
    }

    fn detect_req(add: bool) -> ViewerRequest {
        ViewerRequest::DetectFeatures {
            min_identity: 0.9,
            min_protein_identity: 0.95,
            kind: Vec::new(),
            all: false,
            add,
            only: Vec::new(),
            include_annotated: false,
            input: None,
            target: Target::active(),
        }
    }

    /// A circular scratch buffer holding the library's T7 promoter and EGFP
    /// between filler.
    fn doc(ws: &mut Workspace) {
        let lib = seqforge_bio::builtin_features();
        let get = |n: &str| lib.iter().find(|f| f.name == n).unwrap().sequence.clone();
        let filler = |seed: u8| -> String {
            (0..250u32)
                .map(|i| b"ACGT"[((i * 7 + u32::from(seed) * 13 + i / 5) % 4) as usize] as char)
                .collect()
        };
        let text = format!(
            "{}{}{}{}{}",
            filler(1),
            get("T7 promoter"),
            filler(2),
            get("EGFP"),
            filler(3)
        );
        ws.new_buffer("t".into(), text.into_bytes(), Topology::Circular);
    }

    #[test]
    fn browse_filters_and_reports_the_library() {
        let ws = workspace(None);
        let ViewerResponse::CommonFeatures {
            count, features, ..
        } = list(&ws, None, None, false).unwrap()
        else {
            panic!()
        };
        assert!(count > 250);
        assert!(features.iter().all(|f| f.sequence.is_empty()));

        let ViewerResponse::CommonFeatures { features, .. } =
            list(&ws, None, Some("promoter"), true).unwrap()
        else {
            panic!()
        };
        assert!(!features.is_empty() && features.iter().all(|f| f.kind == "promoter"));
        assert!(features.iter().all(|f| !f.sequence.is_empty()));

        let ViewerResponse::CommonFeatures { features, .. } =
            list(&ws, Some("flag"), None, false).unwrap()
        else {
            panic!()
        };
        assert!(features.iter().any(|f| f.name == "FLAG tag"));
        assert!(list(&ws, None, Some("not a kind"), false).is_err());
    }

    #[test]
    fn user_entries_are_added_listed_detected_and_removed() {
        let path = temp_csv("crud");
        let mut ws = workspace(Some(path.clone()));
        run(
            &mut ws,
            ViewerRequest::CommonFeatureAdd {
                name: "My Site".into(),
                sequence: "GATTACAGATTACAGGCATGCAAGCT".into(),
                kind: "protein_bind".into(),
                note: "A lab-specific landing pad.".into(),
                coding: false,
            },
        )
        .unwrap();
        assert!(path.exists());

        // Listed, and flagged as the user's own.
        let ViewerResponse::CommonFeatures { features, .. } = run(
            &mut ws,
            ViewerRequest::CommonFeatures {
                query: Some("landing".into()),
                kind: None,
                full: false,
            },
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(features.len(), 1);

        // Duplicates by name and by sequence are refused.
        let add = |name: &str, seq: &str| ViewerRequest::CommonFeatureAdd {
            name: name.into(),
            sequence: seq.into(),
            kind: "promoter".into(),
            note: String::new(),
            coding: false,
        };
        assert!(run(&mut ws, add("my site", "TTTTGGGGAAAACCCC")).is_err());
        assert!(run(&mut ws, add("Other", "GATTACAGATTACAGGCATGCAAGCT")).is_err());
        assert!(run(&mut ws, add("T7 promoter", "TTTTGGGGAAAACCCC")).is_err());

        // It is detected in a document that contains it.
        let text = format!(
            "{}GATTACAGATTACAGGCATGCAAGCT{}",
            "ACGT".repeat(60),
            "TGCA".repeat(60)
        );
        ws.new_buffer("d".into(), text.into_bytes(), Topology::Linear);
        let ViewerResponse::DetectedFeatures { hits, .. } =
            run(&mut ws, detect_req(false)).unwrap()
        else {
            panic!()
        };
        assert!(
            hits.iter()
                .any(|h| h.name == "My Site" && h.span.start == 240)
        );

        // Any entry can be removed, a shipped one too.
        assert!(
            run(
                &mut ws,
                ViewerRequest::CommonFeatureRemove {
                    name: "EGFP".into()
                }
            )
            .is_ok()
        );
        assert!(
            run(
                &mut ws,
                ViewerRequest::CommonFeatureRemove {
                    name: "nope".into()
                }
            )
            .is_err()
        );
        run(
            &mut ws,
            ViewerRequest::CommonFeatureRemove {
                name: "my site".into(),
            },
        )
        .unwrap();
        let ViewerResponse::CommonFeatures { count, .. } = run(
            &mut ws,
            ViewerRequest::CommonFeatures {
                query: Some("landing".into()),
                kind: None,
                full: false,
            },
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(count, 0);
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    #[test]
    fn a_workspace_without_a_location_cannot_add() {
        let mut ws = workspace(None);
        let r = run(
            &mut ws,
            ViewerRequest::CommonFeatureAdd {
                name: "X".into(),
                sequence: "GATTACAGATTACA".into(),
                kind: "promoter".into(),
                note: String::new(),
                coding: false,
            },
        );
        assert!(r.is_err());
    }

    #[test]
    fn a_broken_file_warns_and_gives_its_readable_rows() {
        let path = temp_csv("broken");
        std::fs::create_dir_all(path.parent().unwrap()).unwrap();
        std::fs::write(
            &path,
            "name,sequence,kind\nOk,GATTACAGATTACA,promoter\nBad,GATTXCA,promoter\n",
        )
        .unwrap();
        let ws = workspace(Some(path.clone()));
        let ViewerResponse::CommonFeatures {
            count,
            warnings,
            features,
        } = list(&ws, None, None, false).unwrap()
        else {
            panic!()
        };
        assert_eq!(count, 1, "the file is the library: only its readable row");
        assert_eq!(warnings.len(), 1, "{warnings:?}");
        assert!(features.iter().any(|f| f.name == "Ok"));
        let _ = std::fs::remove_dir_all(path.parent().unwrap());
    }

    #[test]
    fn detect_reports_hits_and_add_is_one_undo_step() {
        let mut ws = workspace(None);
        doc(&mut ws);
        let ViewerResponse::DetectedFeatures { hits, added, .. } =
            run(&mut ws, detect_req(false)).unwrap()
        else {
            panic!()
        };
        assert_eq!(added, 0);
        let t7 = hits
            .iter()
            .find(|h| h.name == "T7 promoter")
            .expect("T7 promoter");
        assert_eq!((t7.span.start, t7.strand), (250, Strand::Forward));
        assert!(t7.annotated.is_none());
        let gfp = hits.iter().find(|h| h.name == "EGFP").expect("EGFP");
        assert_eq!(gfp.method, "translation");
        assert_eq!(gfp.kind, "CDS");

        let features_before = count_features(&mut ws);
        let ViewerResponse::DetectedFeatures { added, .. } =
            run(&mut ws, detect_req(true)).unwrap()
        else {
            panic!()
        };
        assert!(added >= 2, "{added}");
        assert_eq!(count_features(&mut ws), features_before + added);

        // Now they are annotated: a second --add adds nothing, and the hits say so.
        let ViewerResponse::DetectedFeatures { hits, added, .. } =
            run(&mut ws, detect_req(true)).unwrap()
        else {
            panic!()
        };
        assert_eq!(added, 0);
        assert!(
            hits.iter()
                .filter(|h| h.name == "T7 promoter")
                .all(|h| h.annotated.is_some())
        );

        // One undo removes everything that was added.
        run(
            &mut ws,
            ViewerRequest::Undo {
                target: Target::active(),
            },
        )
        .unwrap();
        assert_eq!(count_features(&mut ws), features_before);
    }

    #[test]
    fn only_picks_hits_by_name_or_name_at_start() {
        let mut ws = workspace(None);
        doc(&mut ws);
        let mut req = detect_req(true);
        if let ViewerRequest::DetectFeatures { only, .. } = &mut req {
            only.push("egfp".into());
        }
        let ViewerResponse::DetectedFeatures { added, .. } = run(&mut ws, req).unwrap() else {
            panic!()
        };
        assert_eq!(added, 1);

        let mut req = detect_req(true);
        if let ViewerRequest::DetectFeatures { only, .. } = &mut req {
            only.push("T7 promoter@250".into());
        }
        let ViewerResponse::DetectedFeatures { added, .. } = run(&mut ws, req).unwrap() else {
            panic!()
        };
        assert_eq!(added, 1);

        let mut req = detect_req(true);
        if let ViewerRequest::DetectFeatures { only, .. } = &mut req {
            only.push("Nothing Here".into());
        }
        assert!(run(&mut ws, req).is_err());
    }

    #[test]
    fn kind_filter_and_identity_bounds() {
        let mut ws = workspace(None);
        doc(&mut ws);
        let mut req = detect_req(false);
        if let ViewerRequest::DetectFeatures { kind, .. } = &mut req {
            kind.push("cds".into());
        }
        let ViewerResponse::DetectedFeatures { hits, .. } = run(&mut ws, req).unwrap() else {
            panic!()
        };
        assert!(!hits.is_empty() && hits.iter().all(|h| h.kind == "CDS"));

        let mut req = detect_req(false);
        if let ViewerRequest::DetectFeatures { min_identity, .. } = &mut req {
            *min_identity = 1.5;
        }
        assert!(run(&mut ws, req).is_err());
    }

    fn count_features(ws: &mut Workspace) -> usize {
        let vid = ws.active_view().unwrap().id;
        ws.with_buffer(vid, |_, _, ann| ann.iter().count()).unwrap()
    }

    #[test]
    fn an_entry_can_be_edited() {
        let path = temp_csv("edit");
        let mut ws = workspace(Some(path.clone()));
        let add = |name: &str, seq: &str| ViewerRequest::CommonFeatureAdd {
            name: name.into(),
            sequence: seq.into(),
            kind: "promoter".into(),
            note: "old".into(),
            coding: false,
        };
        run(&mut ws, add("Mine", "GATTACAGATTACAGGCATGCAAGCT")).unwrap();
        run(&mut ws, add("Other", "CCGGTTAACCGGTTAAGGCCTTAAGG")).unwrap();
        let change = |name: &str, new_name: Option<&str>, seq: Option<&str>, note: Option<&str>| {
            ViewerRequest::CommonFeatureEdit {
                name: name.into(),
                new_name: new_name.map(Into::into),
                sequence: seq.map(Into::into),
                kind: None,
                note: note.map(Into::into),
                coding: None,
            }
        };
        let edit = |name: &str| change(name, None, None, None);
        // Only what is passed changes; a rename and a note edit in one go.
        let ViewerResponse::CommonFeatures { features, .. } =
            run(&mut ws, change("mine", Some("Mine2"), None, Some("new"))).unwrap()
        else {
            panic!()
        };
        assert_eq!(features[0].name, "Mine2");
        assert_eq!(features[0].note, "new");
        assert_eq!(features[0].kind, "promoter", "untouched fields stay");
        // It is the same entry, not a copy: the old name is gone.
        assert!(run(&mut ws, edit("Mine")).is_err());
        // Saved: a fresh load sees it, in the same position.
        let lib = Library::load(Some(&path));
        let names: Vec<_> = lib.features.iter().map(|f| f.name.clone()).filter(|n| n == "Mine2" || n == "Other").collect();
        assert_eq!(names, ["Mine2", "Other"]);
        // Clashes are refused: another entry's name or sequence.
        assert!(run(&mut ws, change("Mine2", Some("other"), None, None)).is_err());
        assert!(
            run(
                &mut ws,
                change("Mine2", None, Some("CCGGTTAACCGGTTAAGGCCTTAAGG"), None)
            )
            .is_err()
        );
        // Setting a sequence to its own value is fine.
        run(
            &mut ws,
            change("Mine2", None, Some("GATTACAGATTACAGGCATGCAAGCT"), None),
        )
        .unwrap();
        let _ = std::fs::remove_file(&path);
    }

    /// Every entry of the file, a shipped one too, can be changed or removed, and a removed one
    /// stays removed until the defaults are restored.
    #[test]
    fn any_entry_can_be_changed_or_removed_and_restore_defaults_brings_the_shipped_ones_back() {
        let path = temp_csv("system");
        let _ = std::fs::remove_file(&path);
        let mut ws = workspace(Some(path.clone()));
        let get = |ws: &mut Workspace, q: &str| {
            let ViewerResponse::CommonFeatures { features, .. } = run(
                ws,
                ViewerRequest::CommonFeatures { query: Some(q.into()), kind: None, full: true },
            )
            .unwrap() else {
                panic!()
            };
            features.into_iter().find(|f| f.name == q)
        };
        assert!(get(&mut ws, "T7 promoter").is_some());
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(!text.lines().next().unwrap().contains("system") && text.contains("T7 promoter"), "{text}");
        run(
            &mut ws,
            ViewerRequest::CommonFeatureEdit {
                name: "T7 promoter".into(),
                new_name: None,
                sequence: None,
                kind: None,
                note: Some("mine now".into()),
                coding: None,
            },
        )
        .unwrap();
        assert_eq!(get(&mut ws, "T7 promoter").unwrap().note, "mine now");
        run(&mut ws, ViewerRequest::CommonFeatureRemove { name: "T7 promoter".into() }).unwrap();
        assert!(get(&mut ws, "T7 promoter").is_none(), "it stays removed");
        crate::tables::restore(&path, &shipped_csv()).unwrap();
        assert!(get(&mut ws, "T7 promoter").is_some_and(|f| f.note != "mine now"));
        let _ = std::fs::remove_file(&path);
    }
}
