//! `clear-sites`: remove restriction-enzyme recognition sites from a document.
//!
//! The engine is `seqforge_bio::clean_sites`; this module owns what it cannot —
//! turning an enzyme list (saved, or typed once) into recognition sites, working
//! out which bases are coding (so the protein can be preserved), and applying
//! the result to the document as a **single undo step** that leaves every feature
//! and primer exactly where it was (a site removal substitutes bases; it never
//! moves anything).

use std::path::Path;

use seqforge_bio::{
    CleanOptions, CleanResult, CodingConstraint, CodingRegion, EnzymeQuery, SitePattern, clean_sites,
    parse_enzyme_query, resolve_query_names,
};
use seqforge_core::{
    BatchSiteDocInfo, DispatchError, EnzymeCountInfo, SiteChangeInfo, Strand, Topology, UnresolvedSiteInfo, ViewId,
    ViewerResponse,
};

use crate::enzyme_lists::EnzymeLists;
use crate::feature_kinds::KindTable;
use crate::workspace::Workspace;

/// `clear-sites` arguments, after the request is unpacked.
pub struct ClearParams {
    pub list: Option<String>,
    pub enzymes: Option<String>,
    pub preserve_aa: bool,
    pub dry_run: bool,
    pub out: Option<std::path::PathBuf>,
}

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The enzymes to clear, as recognition sites: a saved list's members, or a
/// one-time comma/space-separated list (names, or a preset such as
/// `golden gate`). Unknown names are an error rather than silently dropped — a
/// typo must not look like "no sites found".
pub(crate) fn resolve_sites(
    ws: &Workspace,
    list: Option<&str>,
    enzymes: Option<&str>,
    seq: &[u8],
    circular: bool,
) -> Result<Vec<SitePattern>, DispatchError> {
    let names: Vec<String> = match (list, enzymes) {
        (Some(_), Some(_)) => {
            return Err(invalid("give a saved list or a one-time list, not both"));
        }
        (None, None) => {
            return Err(invalid(
                "choose which enzymes to clear: a saved list (--list) or names (--enzymes)",
            ));
        }
        (Some(l), None) => {
            let path = ws
                .enzyme_lists_path()
                .ok_or_else(|| invalid("no enzyme-list location is configured"))?;
            let lists = EnzymeLists::load(path).map_err(invalid)?;
            let (_, names) = lists
                .find(l)
                .ok_or_else(|| invalid(format!("no saved enzyme list named {l:?}")))?;
            names.clone()
        }
        (None, Some(text)) => {
            let query = parse_enzyme_query(text);
            if let EnzymeQuery::Names(typed) = &query {
                let unknown: Vec<&str> = typed
                    .iter()
                    .filter(|n| SitePattern::for_enzyme_name(n).is_none())
                    .map(String::as_str)
                    .collect();
                if !unknown.is_empty() {
                    return Err(invalid(format!(
                        "not restriction enzymes SeqForge knows: {}",
                        unknown.join(", ")
                    )));
                }
            }
            resolve_query_names(&query, seq, circular)
        }
    };
    let mut sites: Vec<SitePattern> = Vec::new();
    for n in &names {
        if let Some(s) = SitePattern::for_enzyme_name(n)
            && !sites.iter().any(|x| x.name == s.name)
        {
            sites.push(s);
        }
    }
    if sites.is_empty() {
        return Err(invalid("that enzyme list is empty"));
    }
    Ok(sites)
}

/// Which bases are coding, for protein-preserving clean-up: the translating
/// features (per the feature-kinds table) that can be modelled as one reading
/// frame; spliced or origin-spanning ones are locked entirely. A sequence with no
/// translating feature at all is read as one forward ORF from base 1, as a bare
/// coding sequence would be. Returns the constraint and a note saying which.
fn coding_constraint(
    ws: &Workspace,
    ann: &seqforge_core::Annotations,
    len: usize,
) -> (CodingConstraint, String) {
    let table = match ws.feature_kinds_path() {
        Some(p) => KindTable::load_or_seed(p).0,
        None => KindTable::builtin(),
    };
    let mut regions = Vec::new();
    let mut locked = Vec::new();
    let mut n_features = 0;
    for f in ann.iter().filter(|f| table.translates(&f.raw_kind)) {
        n_features += 1;
        let codon_start = f
            .qualifiers
            .get("codon_start")
            .and_then(|v| v.as_deref())
            .and_then(|s| s.trim().parse::<usize>().ok())
            .filter(|n| (1..=3).contains(n))
            .unwrap_or(1);
        // One reading frame: a plain span, or a `join` whose pieces simply abut (an
        // export artefact). A real splice (a gap between pieces) or a feature
        // across the origin has no single frame here, so it is locked.
        let mut pieces = f.location.pieces(len);
        pieces.sort_by_key(|r| r.start);
        let contiguous = !pieces.is_empty() && pieces.windows(2).all(|w| w[0].end == w[1].start);
        match pieces.first().zip(pieces.last()) {
            Some((first, last)) if contiguous => regions.push(CodingRegion {
                start: first.start,
                end: last.end.min(len),
                reverse: f.strand == Strand::Reverse,
                codon_start,
            }),
            _ => locked.extend(pieces),
        }
    }
    if n_features == 0 {
        return (
            CodingConstraint::whole_sequence(len),
            "whole sequence read as one forward reading frame (no CDS annotated)".to_string(),
        );
    }
    (
        CodingConstraint { regions, locked },
        format!("{n_features} coding feature(s); other bases are free"),
    )
}

/// The protein each coding region encodes, region by region.
fn proteins(seq: &[u8], c: &CodingConstraint) -> Vec<String> {
    c.regions
        .iter()
        .map(|r| {
            let slice = &seq[r.start..r.end.min(seq.len())];
            let strand = if r.reverse {
                Strand::Reverse
            } else {
                Strand::Forward
            };
            seqforge_bio::translate(slice, strand, r.codon_start)
        })
        .collect()
}

/// What a clean-up of one sequence would do, before anything is applied.
struct Plan {
    result: CleanResult,
    protein_preserved: Option<bool>,
    basis: Option<String>,
    /// Position and new base of every changed base.
    edits: Vec<(usize, u8)>,
}

/// Work out the clean-up of one sequence. Shared by `clear-sites` (one open document) and
/// `clear-sites-batch` (many, open or on disk), so both give the same answer.
fn plan(
    ws: &Workspace,
    seq: &[u8],
    circular: bool,
    ann: &seqforge_core::Annotations,
    list: Option<&str>,
    enzymes: Option<&str>,
    preserve_aa: bool,
) -> Result<Plan, DispatchError> {
    if seq.is_empty() {
        return Err(invalid("the sequence is empty"));
    }
    let sites = resolve_sites(ws, list, enzymes, seq, circular)?;
    let (constraint, basis) = if preserve_aa {
        let (c, b) = coding_constraint(ws, ann, seq.len());
        (Some(c), Some(b))
    } else {
        (None, None)
    };
    let result = clean_sites(
        seq,
        &sites,
        &CleanOptions {
            circular,
            coding: constraint.clone(),
        },
    );
    let protein_preserved = constraint
        .as_ref()
        .map(|c| proteins(seq, c) == proteins(&result.sequence, c));
    let edits = result
        .changed_positions
        .iter()
        .map(|&i| (i, result.sequence[i]))
        .collect();
    Ok(Plan {
        result,
        protein_preserved,
        basis,
        edits,
    })
}

/// `clear-sites`.
pub fn clear_sites(
    ws: &mut Workspace,
    vid: ViewId,
    p: ClearParams,
) -> Result<ViewerResponse, DispatchError> {
    let (seq, circular, ann) = ws.with_buffer(vid, |_, buf, ann| {
        (
            buf.text.clone(),
            matches!(buf.topology, Topology::Circular),
            ann.clone(),
        )
    })?;
    let Plan {
        result,
        protein_preserved,
        basis,
        edits,
    } = plan(
        ws,
        &seq,
        circular,
        &ann,
        p.list.as_deref(),
        p.enzymes.as_deref(),
        p.preserve_aa,
    )?;
    let mut applied = false;
    let mut out_path = None;
    if !edits.is_empty() {
        if let Some(out) = &p.out {
            write_copy(ws, vid, &edits, out)?;
            out_path = Some(out.display().to_string());
        } else if !p.dry_run {
            ws.substitute_bases(vid, &edits)?;
            applied = true;
        }
    } else if let Some(out) = &p.out {
        write_copy(ws, vid, &edits, out)?;
        out_path = Some(out.display().to_string());
    }

    let info_strand = |s: Strand| s;
    Ok(ViewerResponse::SitesCleared {
        sequence_length: seq.len(),
        enzymes: result
            .counts
            .iter()
            .map(|c| EnzymeCountInfo {
                enzyme: c.enzyme.clone(),
                site: c.site.clone(),
                before: c.before,
                after: c.after,
            })
            .collect(),
        changes: result
            .changes
            .iter()
            .map(|c| SiteChangeInfo {
                enzyme: c.enzyme.clone(),
                site: c.site.clone(),
                position: c.position,
                strand: info_strand(c.strand),
                before: c.before.clone(),
                after: c.after.clone(),
                pass: c.pass,
            })
            .collect(),
        bases_changed: result.changed_positions.len(),
        unresolved: result
            .unresolved
            .iter()
            .map(|u| UnresolvedSiteInfo {
                enzyme: u.enzyme.clone(),
                position: u.position,
                strand: u.strand,
            })
            .collect(),
        protein_preserved,
        coding_basis: basis,
        applied,
        out: out_path,
        gave_up_early: result.gave_up_early,
    })
}

/// `clear-sites-batch` arguments, after the request is unpacked.
pub struct BatchParams {
    pub list: Option<String>,
    pub enzymes: Option<String>,
    pub preserve_aa: bool,
    pub dry_run: bool,
    pub all_open: bool,
    pub dir: Option<std::path::PathBuf>,
    pub recursive: bool,
    pub out_dir: Option<std::path::PathBuf>,
}

/// Extensions `seqforge_bio::load` reads (the Files pane lists the same).
const SEQUENCE_EXTS: &[&str] = &["gb", "gbk", "genbank", "fasta", "fa", "fna", "ffn", "faa", "frn", "sfdna", "sfpro"];

/// The sequence files in `dir`, sorted, descending into subfolders when `recursive`.
fn sequence_files(dir: &Path, recursive: bool) -> Result<Vec<std::path::PathBuf>, DispatchError> {
    fn walk(dir: &Path, recursive: bool, out: &mut Vec<std::path::PathBuf>) -> std::io::Result<()> {
        for entry in std::fs::read_dir(dir)? {
            let path = entry?.path();
            if path.is_dir() {
                if recursive {
                    walk(&path, recursive, out)?;
                }
            } else if path
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| SEQUENCE_EXTS.contains(&e.to_ascii_lowercase().as_str()))
            {
                out.push(path);
            }
        }
        Ok(())
    }
    let mut files = Vec::new();
    walk(dir, recursive, &mut files).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    files.sort();
    Ok(files)
}

/// One document's line in the batch report, from a finished plan.
fn doc_info(name: String, plan: &Plan) -> BatchSiteDocInfo {
    BatchSiteDocInfo {
        name,
        sites_found: plan.result.counts.iter().map(|c| c.before).sum(),
        bases_changed: plan.edits.len(),
        unresolved: plan.result.unresolved.len(),
        protein_preserved: plan.protein_preserved,
        applied: false,
        out: None,
        problem: None,
    }
}

/// A document that could not be cleaned, and why.
fn failed_doc(name: String, problem: String) -> BatchSiteDocInfo {
    BatchSiteDocInfo {
        name,
        sites_found: 0,
        bases_changed: 0,
        unresolved: 0,
        protein_preserved: None,
        applied: false,
        out: None,
        problem: Some(problem),
    }
}

const PROTEIN_SKIP: &str = "skipped: a protein has no restriction sites";

/// `clear-sites-batch`: the same clean-up as `clear-sites`, over every open document
/// (edited in place, one undo step each) or every sequence file in a folder (cleaned
/// copies written to another folder; the originals are never touched). A document that
/// fails is reported and the rest still run; only a mistake in the request itself (no
/// target, an unknown enzyme, an output folder that would overwrite the originals) is an
/// error for the whole run.
pub fn clear_sites_batch(
    ws: &mut Workspace,
    p: BatchParams,
) -> Result<ViewerResponse, DispatchError> {
    if p.all_open == p.dir.is_some() {
        return Err(invalid(
            "choose what to clean: every open document (--all-open) or a folder (--dir)",
        ));
    }
    // Check the enzymes once, up front, so a typo is one error and not one per file. A preset
    // depends on the sequence, so "resolves to nothing" is not an error here.
    match resolve_sites(ws, p.list.as_deref(), p.enzymes.as_deref(), b"A", false) {
        Err(DispatchError::InvalidInput(m)) if m.starts_with("that enzyme list is empty") => {}
        Err(e) => return Err(e),
        Ok(_) => {}
    }

    let mut documents = Vec::new();
    let scope;
    if p.all_open {
        scope = "open documents".to_string();
        // One view per buffer (a buffer open in two tabs is cleaned once), in a stable order.
        let mut ids: Vec<_> = ws.views.values().map(|v| (v.buffer_id, v.id)).collect();
        ids.sort_by_key(|(b, v)| (format!("{b:?}"), format!("{v:?}")));
        let mut seen = std::collections::HashSet::new();
        for (bid, vid) in ids {
            if !seen.insert(bid) {
                continue;
            }
            let (name, protein) = ws.with_buffer(vid, |_, b, _| {
                (crate::display_name(b), b.molecule == seqforge_core::Molecule::Protein)
            })?;
            if protein {
                documents.push(failed_doc(name, PROTEIN_SKIP.into()));
                continue;
            }
            let one = clear_sites(
                ws,
                vid,
                ClearParams {
                    list: p.list.clone(),
                    enzymes: p.enzymes.clone(),
                    preserve_aa: p.preserve_aa,
                    dry_run: p.dry_run,
                    out: None,
                },
            );
            documents.push(match one {
                Ok(ViewerResponse::SitesCleared {
                    enzymes,
                    bases_changed,
                    unresolved,
                    protein_preserved,
                    applied,
                    ..
                }) => BatchSiteDocInfo {
                    name,
                    sites_found: enzymes.iter().map(|e| e.before).sum(),
                    bases_changed,
                    unresolved: unresolved.len(),
                    protein_preserved,
                    applied,
                    out: None,
                    problem: None,
                },
                Ok(_) => failed_doc(name, "unexpected response".into()),
                Err(e) => failed_doc(name, e.to_string()),
            });
        }
    } else {
        let dir = p.dir.clone().expect("checked above");
        scope = dir.display().to_string();
        if !dir.is_dir() {
            return Err(invalid(format!("{} is not a folder", dir.display())));
        }
        if !p.dry_run {
            let out = p
                .out_dir
                .as_ref()
                .ok_or_else(|| invalid("give the folder for the cleaned copies (--out-dir)"))?;
            let same = matches!((out.canonicalize(), dir.canonicalize()), (Ok(a), Ok(b)) if a == b);
            if same {
                return Err(invalid(
                    "the output folder must differ from the folder being cleaned: the originals are never overwritten",
                ));
            }
        }
        for path in sequence_files(&dir, p.recursive)? {
            let rel = path.strip_prefix(&dir).unwrap_or(&path).to_path_buf();
            let name = rel.display().to_string();
            let doc = match seqforge_bio::load(&path) {
                Ok(d) => d,
                Err(e) => {
                    documents.push(failed_doc(name, e.to_string()));
                    continue;
                }
            };
            if doc.molecule == seqforge_core::Molecule::Protein {
                documents.push(failed_doc(name, PROTEIN_SKIP.into()));
                continue;
            }
            let circular = matches!(doc.topology, Topology::Circular);
            let ann = seqforge_core::Annotations::from_parts(doc.features.clone(), doc.primers.clone());
            let planned = match plan(
                ws,
                &doc.sequence,
                circular,
                &ann,
                p.list.as_deref(),
                p.enzymes.as_deref(),
                p.preserve_aa,
            ) {
                Ok(pl) => pl,
                Err(e) => {
                    documents.push(failed_doc(name, e.to_string()));
                    continue;
                }
            };
            let mut info = doc_info(name, &planned);
            // Every file gets a copy in the output folder, even one with nothing to change,
            // so the folder is a complete cleaned set.
            if !p.dry_run {
                let dest = p.out_dir.as_ref().expect("checked above").join(&rel);
                let mut buf = seqforge_core::Buffer::new(
                    doc.name.clone(),
                    Some(path.clone()),
                    doc.sequence.clone(),
                    doc.topology,
                )
                .with_molecule(doc.molecule);
                for &(i, b) in &planned.edits {
                    buf.text[i] = b;
                }
                let parent_ok = match dest.parent() {
                    Some(parent) => std::fs::create_dir_all(parent)
                        .map_err(|e| format!("{}: {e}", parent.display())),
                    None => Ok(()),
                };
                match parent_ok.and_then(|()| {
                    seqforge_bio::save(&buf, &ann, &dest).map_err(|e| format!("{}: {e}", dest.display()))
                }) {
                    Ok(()) => info.out = Some(dest.display().to_string()),
                    Err(e) => info.problem = Some(e),
                }
            }
            documents.push(info);
        }
    }
    Ok(ViewerResponse::SitesClearedBatch { scope, documents })
}

/// Write the document with `edits` applied to `out`, leaving the open document
/// untouched. The format follows the extension (`.gb` / `.fasta`).
fn write_copy(
    ws: &mut Workspace,
    vid: ViewId,
    edits: &[(usize, u8)],
    out: &Path,
) -> Result<(), DispatchError> {
    let (mut buf, ann) = ws.with_buffer(vid, |_, buf, ann| (buf.clone(), ann.clone()))?;
    for &(i, b) in edits {
        buf.text[i] = b;
    }
    seqforge_bio::save(&buf, &ann, out)
        .map_err(|e| DispatchError::BioError(format!("{}: {e}", out.display())))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Feature, Location, Target, Topology, ViewerRequest};

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn req(enzymes: &str, preserve_aa: bool, dry_run: bool) -> ViewerRequest {
        ViewerRequest::ClearSites {
            list: None,
            enzymes: Some(enzymes.into()),
            preserve_aa,
            dry_run,
            out: None,
            input: None,
            target: Target::active(),
        }
    }

    fn doc(ws: &mut Workspace, text: &str, topo: Topology) {
        ws.new_buffer("d".into(), text.as_bytes().to_vec(), topo);
    }

    fn text(ws: &mut Workspace) -> String {
        let vid = ws.active_view().unwrap().id;
        ws.with_buffer(vid, |_, b, _| String::from_utf8(b.text.clone()).unwrap())
            .unwrap()
    }

    fn cleared(r: ViewerResponse) -> (usize, Vec<SiteChangeInfo>, bool, Option<bool>) {
        let ViewerResponse::SitesCleared {
            bases_changed,
            changes,
            applied,
            protein_preserved,
            ..
        } = r
        else {
            panic!("expected SitesCleared")
        };
        (bases_changed, changes, applied, protein_preserved)
    }

    #[test]
    fn clears_the_document_in_one_undo_step() {
        let mut ws = Workspace::default();
        let original = "ATGAAAGAATTCGGGAAGCTTGGGTAA";
        doc(&mut ws, original, Topology::Linear);
        let (n, changes, applied, preserved) =
            cleared(run(&mut ws, req("EcoRI, HindIII", true, false)).unwrap());
        assert!(applied && n >= 2 && changes.len() == 2);
        assert_eq!(preserved, Some(true));
        let now = text(&mut ws);
        assert!(!now.contains("GAATTC") && !now.contains("AAGCTT"), "{now}");
        assert_eq!(now.len(), original.len());

        // One undo puts every base back.
        run(
            &mut ws,
            ViewerRequest::Undo {
                target: Target::active(),
            },
        )
        .unwrap();
        assert_eq!(text(&mut ws), original);
        // ...and redo clears it again.
        run(
            &mut ws,
            ViewerRequest::Redo {
                target: Target::active(),
            },
        )
        .unwrap();
        assert!(!text(&mut ws).contains("GAATTC"));
    }

    #[test]
    fn dry_run_reports_without_touching_the_document() {
        let mut ws = Workspace::default();
        doc(&mut ws, "AAAGAATTCAAA", Topology::Linear);
        let (n, changes, applied, _) = cleared(run(&mut ws, req("EcoRI", false, true)).unwrap());
        assert!(!applied && n == 1 && changes.len() == 1);
        assert_eq!(text(&mut ws), "AAAGAATTCAAA");
    }

    #[test]
    fn features_stay_exactly_where_they_were() {
        let mut ws = Workspace::default();
        doc(&mut ws, "AAAGAATTCAAAGGGAAA", Topology::Linear);
        let vid = ws.active_view().unwrap().id;
        ws.edit_annotations(vid, |ann, _| {
            ann.add(Feature {
                id: Default::default(),
                location: Location::simple(2..12),
                raw_kind: "misc_feature".into(),
                label: "covers the site".into(),
                strand: Strand::Forward,
                qualifiers: Default::default(),
                lineage: None,
            });
            Ok(())
        })
        .unwrap();
        cleared(run(&mut ws, req("EcoRI", false, false)).unwrap());
        let spans: Vec<_> = ws
            .with_buffer(vid, |_, _, ann| {
                ann.iter().map(|f| f.location.clone()).collect::<Vec<_>>()
            })
            .unwrap();
        assert_eq!(
            spans,
            vec![Location::simple(2..12)],
            "a substitution moves nothing"
        );
    }

    #[test]
    fn protein_is_kept_inside_an_annotated_cds_and_the_rest_is_free() {
        // 5' UTR carries an EcoRI site; the CDS (bases 12..) carries a HindIII site.
        let mut ws = Workspace::default();
        //            UTR..........  ATG AAA AAG CTT GGG TAA
        let seq = "GAATTCAAAAAAATGAAAAAGCTTGGGTAA";
        doc(&mut ws, seq, Topology::Linear);
        let vid = ws.active_view().unwrap().id;
        let cds_start = seq.find("ATGAAAAAG").unwrap();
        ws.edit_annotations(vid, |ann, _| {
            ann.add(Feature {
                id: Default::default(),
                location: Location::simple(cds_start..seq.len()),
                raw_kind: "CDS".into(),
                label: "gene".into(),
                strand: Strand::Forward,
                qualifiers: Default::default(),
                lineage: None,
            });
            Ok(())
        })
        .unwrap();
        let (_, changes, applied, preserved) =
            cleared(run(&mut ws, req("EcoRI HindIII", true, false)).unwrap());
        assert!(applied && changes.len() == 2);
        assert_eq!(preserved, Some(true));
        let now = text(&mut ws);
        assert!(!now.contains("GAATTC") && !now.contains("AAGCTT"));
        // The CDS still encodes the same protein.
        let before = seqforge_bio::translate(&seq.as_bytes()[cds_start..], Strand::Forward, 1);
        let after = seqforge_bio::translate(&now.as_bytes()[cds_start..], Strand::Forward, 1);
        assert_eq!(before, after);
    }

    #[test]
    fn a_cds_split_into_abutting_pieces_is_one_frame_but_a_real_splice_is_locked() {
        // ATG AAA GAA TTC GGG TAA: M K E F G *, an EcoRI site spanning codons 3-4.
        let seq = "ATGAAAGAATTCGGGTAA";
        let cds = |parts: &[std::ops::Range<usize>]| {
            let mut ws = Workspace::default();
            doc(&mut ws, seq, Topology::Linear);
            let vid = ws.active_view().unwrap().id;
            ws.edit_annotations(vid, |ann, _| {
                ann.add(Feature {
                    id: Default::default(),
                    location: Location::Join(parts.iter().cloned().map(Location::simple).collect()),
                    raw_kind: "CDS".into(),
                    label: "split".into(),
                    strand: Strand::Forward,
                    qualifiers: Default::default(),
                    lineage: None,
                });
                Ok(())
            })
            .unwrap();
            cleared(run(&mut ws, req("EcoRI", true, false)).unwrap())
        };
        // Abutting pieces: the site can be removed synonymously.
        let (n, changes, applied, preserved) = cds(&[0..9, 9..18]);
        assert!(applied && n >= 1 && changes.len() == 1);
        assert_eq!(preserved, Some(true));
        // A gap (an intron) after the site: the CDS cannot be modelled as one frame,
        // so its bases are locked and the site inside it stays.
        let (n, _, applied, _) = cds(&[0..14, 16..18]);
        assert!(!applied && n == 0, "a spliced CDS cannot be edited safely");
        // A site that falls in the gap itself is not coding, so it is free to change.
        let (n, _, applied, _) = cds(&[0..6, 12..18]);
        assert!(applied && n >= 1);
    }

    #[test]
    fn a_saved_list_or_a_one_time_list_but_not_both_or_neither() {
        let dir = std::env::temp_dir().join(format!("seqforge-sc-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(
            dir.join("enzymes.toml"),
            "[lists]\n\"My set\" = [\"EcoRI\"]\n",
        )
        .unwrap();
        let mut ws = Workspace::default();
        ws.set_enzyme_lists_path(Some(dir.join("enzymes.toml")));
        doc(&mut ws, "AAAGAATTCAAAGGATCCAAA", Topology::Linear);

        let by_list = |l: &str| ViewerRequest::ClearSites {
            list: Some(l.into()),
            enzymes: None,
            preserve_aa: false,
            dry_run: true,
            out: None,
            input: None,
            target: Target::active(),
        };
        let ViewerResponse::SitesCleared { enzymes, .. } = run(&mut ws, by_list("my set")).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            enzymes.len(),
            1,
            "only the list's enzyme (BamHI is not in it)"
        );
        assert_eq!(enzymes[0].enzyme, "EcoRI");

        assert!(run(&mut ws, by_list("nope")).is_err());
        let mut both = by_list("My set");
        if let ViewerRequest::ClearSites { enzymes, .. } = &mut both {
            *enzymes = Some("BamHI".into());
        }
        assert!(run(&mut ws, both).is_err());
        let mut neither = by_list("x");
        if let ViewerRequest::ClearSites { list, .. } = &mut neither {
            *list = None;
        }
        assert!(run(&mut ws, neither).is_err());
        // A typo is an error, not a silent "no sites".
        let err = run(&mut ws, req("EcoRI, Notzyme", false, true))
            .unwrap_err()
            .to_string();
        assert!(err.contains("Notzyme"), "{err}");
        // Presets work in a one-time list, and commas or spaces both separate.
        assert!(run(&mut ws, req("golden gate", false, true)).is_ok());
        assert!(run(&mut ws, req("EcoRI,BamHI", false, true)).is_ok());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn out_writes_a_cleaned_copy_and_leaves_the_document_alone() {
        let dir = std::env::temp_dir().join(format!("seqforge-sc-out-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("clean.fasta");
        let mut ws = Workspace::default();
        doc(&mut ws, "AAAGAATTCAAA", Topology::Linear);
        let mut r = req("EcoRI", false, false);
        if let ViewerRequest::ClearSites { out: o, .. } = &mut r {
            *o = Some(out.clone());
        }
        let (_, _, applied, _) = cleared(run(&mut ws, r).unwrap());
        assert!(
            !applied,
            "the open document is not edited when writing a copy"
        );
        assert_eq!(text(&mut ws), "AAAGAATTCAAA");
        let written = std::fs::read_to_string(&out).unwrap();
        assert!(
            written.contains("AAA") && !written.contains("GAATTC"),
            "{written}"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn circular_sites_across_the_origin_are_cleared() {
        let mut ws = Workspace::default();
        doc(&mut ws, "TTCAAAAAAAAAAAAGAA", Topology::Circular);
        let (n, _, applied, _) = cleared(run(&mut ws, req("EcoRI", false, false)).unwrap());
        assert!(applied && n == 1);
    }
    fn batch(ws: &mut Workspace, tweak: impl FnOnce(&mut ViewerRequest)) -> Vec<BatchSiteDocInfo> {
        let mut r = ViewerRequest::ClearSitesBatch {
            list: None,
            enzymes: Some("EcoRI".into()),
            preserve_aa: false,
            dry_run: false,
            all_open: false,
            dir: None,
            recursive: false,
            out_dir: None,
        };
        tweak(&mut r);
        match run(ws, r).unwrap() {
            ViewerResponse::SitesClearedBatch { documents, .. } => documents,
            other => panic!("expected SitesClearedBatch, got {other:?}"),
        }
    }

    #[test]
    fn a_batch_over_the_open_documents_edits_each_in_place_and_skips_proteins() {
        let mut ws = Workspace::default();
        doc(&mut ws, "AAAGAATTCAAA", Topology::Linear);
        doc(&mut ws, "AAAAAAAAAAAA", Topology::Linear);
        ws.new_buffer_as("p".into(), b"MKTAYIAK".to_vec(), Topology::Linear, seqforge_core::Molecule::Protein);
        let docs = batch(&mut ws, |r| {
            if let ViewerRequest::ClearSitesBatch { all_open, .. } = r {
                *all_open = true;
            }
        });
        assert_eq!(docs.len(), 3);
        assert_eq!(docs.iter().filter(|d| d.applied).count(), 1);
        assert_eq!(docs.iter().find(|d| d.applied).unwrap().sites_found, 1);
        assert!(docs.iter().any(|d| d.problem.as_deref().is_some_and(|m| m.contains("protein"))));
        // the other nucleotide document had no site and is untouched
        assert!(docs.iter().any(|d| d.problem.is_none() && !d.applied && d.sites_found == 0));
    }

    #[test]
    fn a_batch_over_a_folder_writes_copies_and_never_touches_the_originals() {
        let base = std::env::temp_dir().join(format!("sf-batch-{}", std::process::id()));
        let (dir, out) = (base.join("in"), base.join("out"));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("a.fasta"), ">a
AAAGAATTCAAA
").unwrap();
        std::fs::write(dir.join("b.fasta"), ">b
AAAAAAAAAAAA
").unwrap();
        std::fs::write(dir.join("notes.txt"), "not a sequence").unwrap();
        let mut ws = Workspace::default();

        let docs = batch(&mut ws, |r| {
            if let ViewerRequest::ClearSitesBatch { dir: d, out_dir, .. } = r {
                *d = Some(dir.clone());
                *out_dir = Some(out.clone());
            }
        });
        assert_eq!(docs.len(), 2, "only sequence files are cleaned: {docs:?}");
        let a = docs.iter().find(|d| d.name == "a.fasta").unwrap();
        assert!(a.out.is_some() && a.bases_changed > 0);
        let copy = std::fs::read_to_string(out.join("a.fasta")).unwrap();
        assert!(!copy.contains("GAATTC"), "{copy}");
        assert!(std::fs::read_to_string(dir.join("a.fasta")).unwrap().contains("GAATTC"));
        let b = docs.iter().find(|d| d.name == "b.fasta").unwrap();
        assert!(b.out.is_some() && b.bases_changed == 0, "a file with no site still gets a copy");
        assert!(out.join("b.fasta").exists());

        // a dry run writes nothing; the output folder may not be the source folder
        let _ = std::fs::remove_dir_all(&out);
        let docs = batch(&mut ws, |r| {
            if let ViewerRequest::ClearSitesBatch { dir: d, dry_run, .. } = r {
                *d = Some(dir.clone());
                *dry_run = true;
            }
        });
        assert!(docs.iter().all(|d| d.out.is_none()) && !out.exists());
        let same = run(&mut ws, ViewerRequest::ClearSitesBatch {
            list: None,
            enzymes: Some("EcoRI".into()),
            preserve_aa: false,
            dry_run: false,
            all_open: false,
            dir: Some(dir.clone()),
            recursive: false,
            out_dir: Some(dir.clone()),
        });
        assert!(same.is_err());
        let _ = std::fs::remove_dir_all(&base);
    }
}
