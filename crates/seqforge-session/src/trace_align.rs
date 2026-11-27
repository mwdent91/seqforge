//! `trace-align`: put sequencing reads on their references.
//!
//! A read is an `.ab1` trace, or a sequence in a FASTA or GenBank file (every record of a
//! multi-FASTA is a read). For each read: a trace is loaded and trimmed of its poor ends (a
//! sequence file has no quality to trim by), the strand it read is found (and it is
//! reverse-complemented to match the reference), and it is aligned to its reference: locally,
//! globally, or by `auto`, which chooses from the lengths (a short read against a plasmid is
//! local; two whole plasmids are global). The reads that share a reference become one alignment
//! document, with the trace file recorded on each row that has one so the app can draw the
//! chromatogram under the read (a read from a sequence file has no trace row). Which reference a
//! read goes to is decided, in order, by an explicit `--pair`, by there being only one
//! reference, by the reference's name appearing in the read's file name, and by the most shared
//! sequence.

use std::path::{Path, PathBuf};

use seqforge_bio::{
    AlignKind, AlignMode, AlignParams, AlignmentDoc, AlnTrace, align_to_reference, good_range,
    load_ab1, read_orientation,
};
use seqforge_core::{
    AlignId, DispatchError, Molecule, TraceAlignmentInfo, TraceProblemInfo, TraceReadInfo,
    ViewerResponse,
};

use crate::align::{Sourced, collect, from_buffer};
use crate::execute::Executed;
use crate::workspace::{Workspace, display_name};

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// `trace-align` arguments, after the request is unpacked.
#[derive(Debug, Clone, Default)]
pub struct Params {
    pub reads: Vec<String>,
    pub references: Vec<String>,
    pub pairs: Vec<String>,
    pub min_quality: Option<u8>,
    pub no_trim: bool,
    /// `auto` (the default), `global` or `local`.
    pub mode: Option<String>,
    /// Scores that replace the read defaults (+2 / -3, gaps -5 / -2).
    pub match_score: Option<i32>,
    pub mismatch: Option<i32>,
    pub gap_open: Option<i32>,
    pub gap_extend: Option<i32>,
    pub out: Option<PathBuf>,
    pub open: bool,
    /// `REFERENCE=circular|linear`: what a reference is, whatever its file says.
    pub topology: Vec<String>,
}

/// The fewest shared 12-mers for a read to count as belonging to a reference.
const MIN_HITS: usize = 8;

fn complement(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        o => o,
    }
}

fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| complement(b)).collect()
}

/// A trace file (`.ab1`).
fn is_trace(p: &Path) -> bool {
    p.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("ab1"))
}

/// A sequence file a read can come from: FASTA, GenBank or SeqForge's own `.sfdna` / `.sfpro`
/// (everything `seqforge_bio::load` reads).
fn is_sequence_file(p: &Path) -> bool {
    seqforge_bio::is_fasta_path(p)
        || seqforge_bio::is_native_path(p)
        || p.extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| ["gb", "gbk", "genbank"].iter().any(|x| e.eq_ignore_ascii_case(x)))
}

/// The files the read tokens name: files, the trace and sequence files of a folder, globs.
fn read_files(tokens: &[String]) -> Result<Vec<PathBuf>, DispatchError> {
    let mut out: Vec<PathBuf> = Vec::new();
    for t in tokens {
        let p = Path::new(t);
        if p.is_dir() {
            let rd = std::fs::read_dir(p).map_err(|e| invalid(format!("{t}: {e}")))?;
            let mut found: Vec<PathBuf> = rd
                .filter_map(Result::ok)
                .map(|e| e.path())
                .filter(|f| is_trace(f) || is_sequence_file(f))
                .collect();
            found.sort();
            if found.is_empty() {
                return Err(invalid(format!("{t} holds no .ab1, FASTA, GenBank or SeqForge files")));
            }
            out.extend(found);
        } else {
            let paths = seqforge_bio::expand_glob(t);
            if paths.is_empty() {
                return Err(invalid(format!("no files match {t:?}")));
            }
            out.extend(paths);
        }
    }
    let mut seen = std::collections::HashSet::new();
    out.retain(|p| seen.insert(p.clone()));
    if out.is_empty() {
        return Err(invalid("give the sequencing reads: .ab1, FASTA or GenBank files, or a folder of them"));
    }
    Ok(out)
}

/// The references the request names (an open document's name, `buffer:<n>`, or a file), or
/// the active document.
fn references(ws: &Workspace, specs: &[String]) -> Result<Vec<Sourced>, DispatchError> {
    let mut out: Vec<Sourced> = Vec::new();
    if specs.is_empty() {
        let view = ws
            .active_view()
            .ok_or_else(|| invalid("give a reference (--reference), or open one to align to"))?;
        out.push(from_buffer(ws, view.buffer_id)?);
    }
    for spec in specs {
        // An open document by name first, so a name never has to be a file.
        let by_name = ws.views.values().find_map(|v| {
            let arc = ws.buffers.get(v.buffer_id)?;
            let b = arc.read().ok()?;
            let n = display_name(&b);
            let stem = Path::new(&n).file_stem().map(|s| s.to_string_lossy().into_owned());
            (n.eq_ignore_ascii_case(spec) || stem.is_some_and(|s| s.eq_ignore_ascii_case(spec)))
                .then_some(v.buffer_id)
        });
        match by_name {
            Some(id) => out.push(from_buffer(ws, id)?),
            None => out.extend(collect(ws, std::slice::from_ref(spec))?),
        }
    }
    if let Some(p) = out.iter().find(|s| s.molecule == Molecule::Protein) {
        return Err(invalid(format!(
            "{} is a protein: sequencing reads align to DNA references",
            p.named.0
        )));
    }
    // Distinct names, since reads are matched to references by name.
    for i in 0..out.len() {
        let base = out[i].named.0.clone();
        let mut n = 1;
        while out[..i].iter().any(|s| s.named.0 == out[i].named.0) {
            n += 1;
            out[i].named.0 = format!("{base} ({n})");
        }
    }
    Ok(out)
}

fn stem_of(p: &Path) -> String {
    p.file_stem()
        .map_or_else(|| "read".to_string(), |s| s.to_string_lossy().into_owned())
}

/// A read loaded and trimmed, before it is oriented for a reference.
struct Read {
    file: PathBuf,
    name: String,
    /// It has a chromatogram (it came from an `.ab1` file).
    trace: bool,
    calls: usize,
    left: usize,
    right: usize,
    /// Mean Phred quality of the kept calls; none for a read without a trace.
    mean_quality: Option<f64>,
    trimmed: Vec<u8>,
}

/// The reads of one file. A trace is trimmed to where its quality is good (unless `trim` is off);
/// each record of a FASTA or GenBank file is one read, kept whole. `Err` says why the file gave none.
fn load_reads(file: &Path, trim: bool, min_q: u8) -> Result<Vec<Read>, String> {
    if !is_trace(file) {
        let seqs = crate::align::from_file(file).map_err(|e| e.to_string())?;
        if seqs.iter().any(|s| s.molecule == Molecule::Protein) {
            return Err("a protein: sequencing reads align to DNA references".to_string());
        }
        let multi = seqs.len() > 1;
        return Ok(seqs
            .into_iter()
            .map(|s| Read {
                file: file.to_path_buf(),
                name: if multi { s.named.0 } else { stem_of(file) },
                trace: false,
                calls: s.named.1.len(),
                left: 0,
                right: s.named.1.len(),
                mean_quality: None,
                trimmed: s.named.1,
            })
            .collect());
    }
    let trace = load_ab1(file)?;
    let range = if trim { good_range(&trace.quality, min_q, 10) } else { 0..trace.bases.len() };
    if range.is_empty() {
        return Err(format!("no stretch of the read reaches an average quality of {min_q}"));
    }
    let mean_quality = trace.quality[range.clone()].iter().map(|&q| f64::from(q)).sum::<f64>() / range.len() as f64;
    Ok(vec![Read {
        file: file.to_path_buf(),
        name: stem_of(file),
        trace: true,
        calls: trace.bases.len(),
        left: range.start,
        right: range.end,
        mean_quality: Some(mean_quality),
        trimmed: trace.bases[range].to_vec(),
    }])
}

/// How a read got its reference.
#[derive(Clone, Copy)]
enum How {
    Only,
    Pair,
    Name,
    Best,
}

impl How {
    fn word(self) -> &'static str {
        match self {
            How::Only => "only reference",
            How::Pair => "pair",
            How::Name => "file name",
            How::Best => "best match",
        }
    }
}

/// The reference a `--pair READ=REFERENCE` gives `read`, if any.
fn explicit(
    pairs: &[(String, String)],
    file: &Path,
    read_name: &str,
    refs: &[Sourced],
) -> Result<Option<usize>, DispatchError> {
    let name = file.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    let stem = stem_of(file).to_ascii_lowercase();
    let read_name = read_name.to_ascii_lowercase();
    for (r, target) in pairs {
        let r = r.to_ascii_lowercase();
        if r == name || r == stem || r == read_name {
            let t = target.to_ascii_lowercase();
            return refs
                .iter()
                .position(|s| s.named.0.to_ascii_lowercase() == t)
                .or_else(|| refs.iter().position(|s| s.named.0.to_ascii_lowercase().contains(&t)))
                .map(Some)
                .ok_or_else(|| invalid(format!("--pair {r}={target}: no reference with that name")));
        }
    }
    Ok(None)
}

/// Open a sequencing trace (`.ab1`) on its own, as a one-row alignment tab: the called bases
/// (poor calls dimmed) with the chromatogram and the quality of each call under them. A trace
/// already open is brought forward. It opens unsaved, so it can be saved as an alignment at once.
pub fn open_read(ws: &mut Workspace, path: &Path) -> Result<AlignId, DispatchError> {
    let shown = path.display().to_string();
    if let Some((id, _)) = ws.alignments.iter().find(|(_, a)| {
        a.doc.rows.len() == 1 && a.doc.rows[0].trace.as_ref().is_some_and(|t| t.path == shown)
    }) {
        let id = *id;
        ws.active_alignment = Some(id);
        return Ok(id);
    }
    let trace = load_ab1(path).map_err(invalid)?;
    let n = trace.bases.len();
    let name = path
        .file_name()
        .map_or_else(|| trace.name.clone(), |f| f.to_string_lossy().into_owned());
    let mut doc = AlignmentDoc {
        name: name.clone(),
        kind: AlignKind::Msa,
        algorithm: "sequencing read".to_string(),
        rows: vec![seqforge_bio::AlnRow {
            name,
            source: Some(shown.clone()),
            start: 0,
            end: n,
            length: n,
            aligned: String::from_utf8_lossy(&trace.bases).into_owned(),
            features: Vec::new(),
            primers: Vec::new(),
            trace: Some(AlnTrace { path: shown, reversed: false, left: 0, right: n, data: None }),
        }],
        ..AlignmentDoc::default()
    };
    doc.view = ws.alignment_defaults.0.clone();
    doc.view.show_traces = true;
    doc.view.show_consensus = false;
    doc.view.show_match_line = false;
    // Unsaved, like any new alignment: it can be saved (as an alignment) right away.
    Ok(ws.add_alignment(doc, None))
}

/// The scores reads are aligned with: stricter than the general-purpose defaults (+5 / -4, which
/// break even at 44% identity), so a read is not stretched across an insert its reference lacks.
/// A match scores +2 and a mismatch -3, which breaks even at 60% identity, like BLASTN's.
fn read_scores() -> AlignParams {
    AlignParams { match_score: 2, mismatch: -3, gap_open: -5, gap_extend: -2, ..AlignParams::default() }
}

/// The quality below which the ends of a trace are trimmed.
fn min_q_of(p: &Params) -> u8 {
    p.min_quality.unwrap_or(20)
}

/// An open document (`buffer:<n>`) as a read: its whole sequence, no trace.
fn buffer_read(ws: &Workspace, token: &str) -> Result<(PathBuf, Result<Vec<Read>, String>), DispatchError> {
    let id: u64 = token
        .strip_prefix("buffer:")
        .and_then(|h| h.trim().parse().ok())
        .ok_or_else(|| invalid(format!("bad buffer handle {token:?}: expected `buffer:<n>`")))?;
    let s = crate::align::from_buffer(ws, seqforge_core::BufferId(id))?;
    let name = s.named.0.clone();
    let file = s.source.as_ref().map_or_else(|| PathBuf::from(&name), PathBuf::from);
    if s.molecule == Molecule::Protein {
        return Ok((file, Err("a protein: sequencing reads align to DNA references".to_string())));
    }
    let n = s.named.1.len();
    let read = Read { file: file.clone(), name, trace: false, calls: n, left: 0, right: n, mean_quality: None, trimmed: s.named.1 };
    Ok((file, Ok(vec![read])))
}

/// `trace-align`.
pub fn run(ws: &mut Workspace, p: Params) -> Result<Executed, DispatchError> {
    // A read is a file (or folder, or glob) or an open document (`buffer:<n>`).
    let (buffer_reads, file_tokens): (Vec<String>, Vec<String>) =
        p.reads.iter().cloned().partition(|t| t.starts_with("buffer:"));
    let mut files = if file_tokens.is_empty() && !buffer_reads.is_empty() { Vec::new() } else { read_files(&file_tokens)? };
    let mut refs = references(ws, &p.references)?;
    crate::align::apply_topology(&mut refs, &p.topology)?;
    // A reference given as a file is not also a read (a folder of reads may hold it).
    let ref_files: Vec<&str> = refs.iter().filter_map(|r| r.source.as_deref()).collect();
    files.retain(|f| !ref_files.iter().any(|r| Path::new(r) == f.as_path()));
    let mut items: Vec<(PathBuf, Result<Vec<Read>, String>)> =
        files.iter().map(|f| (f.clone(), load_reads(f, !p.no_trim, min_q_of(&p)))).collect();
    for token in buffer_reads.iter().filter(|t| !p.references.contains(t)) {
        items.push(buffer_read(ws, token)?);
    }
    if items.is_empty() {
        return Err(invalid("no reads are left once the references are set aside"));
    }
    let mode = match &p.mode {
        Some(m) => AlignMode::parse(m).ok_or_else(|| {
            invalid(format!("unknown alignment mode {:?}: use `auto`, `global` or `local`", m.trim()))
        })?,
        None => AlignMode::Auto,
    };
    let pairs: Vec<(String, String)> = p
        .pairs
        .iter()
        .map(|s| {
            s.split_once('=')
                .map(|(a, b)| (a.trim().to_string(), b.trim().to_string()))
                .filter(|(a, b)| !a.is_empty() && !b.is_empty())
                .ok_or_else(|| invalid(format!("--pair {s:?}: write READ=REFERENCE")))
        })
        .collect::<Result<_, _>>()?;

    // Assign every read.
    let mut groups: Vec<Vec<(Read, How)>> = refs.iter().map(|_| Vec::new()).collect();
    let mut unaligned: Vec<TraceProblemInfo> = Vec::new();
    for (file, loaded) in items {
        let file = &file;
        let shown = file.display().to_string();
        let problem = |why: String| TraceProblemInfo { file: shown.clone(), why };
        let loaded = match loaded {
            Ok(r) => r,
            Err(e) => {
                unaligned.push(problem(e));
                continue;
            }
        };
        for read in loaded {
            // A record of a multi-FASTA is told apart by its name.
            let shown_name = if read.trace || read.name == stem_of(file) || read.name == shown { shown.clone() } else { format!("{shown} ({})", read.name) };
            let problem = |why: String| TraceProblemInfo { file: shown_name.clone(), why };
            let hits: Vec<usize> = refs.iter().map(|r| read_orientation(&r.named.1, &read.trimmed).1).collect();
            let chosen: Option<(usize, How)> = if let Some(i) = explicit(&pairs, file, &read.name, &refs)? {
                Some((i, How::Pair))
            } else if refs.len() == 1 {
                Some((0, How::Only))
            } else {
                let stem = format!("{} {}", stem_of(file), read.name).to_ascii_lowercase();
                refs.iter()
                    .enumerate()
                    .filter(|(_, r)| stem.contains(&r.named.0.to_ascii_lowercase()))
                    .max_by_key(|(_, r)| r.named.0.len())
                    .map(|(i, _)| (i, How::Name))
                    .or_else(|| {
                        hits.iter()
                            .enumerate()
                            .max_by_key(|(_, h)| **h)
                            .map(|(i, _)| (i, How::Best))
                    })
            };
            let Some((i, how)) = chosen else { continue };
            if hits[i] < MIN_HITS {
                unaligned.push(problem(format!(
                    "the read shares almost no sequence with {} (only {} matching 12-mers)",
                    refs[i].named.0, hits[i]
                )));
                continue;
            }
            groups[i].push((read, how));
        }
    }

    // One alignment per reference that got reads.
    let n_docs = groups.iter().filter(|g| !g.is_empty()).count();
    let mut alignments = Vec::new();
    let mut opened: Vec<AlignId> = Vec::new();
    for (ri, group) in groups.into_iter().enumerate() {
        if group.is_empty() {
            continue;
        }
        let rf = &refs[ri];
        let mut named = vec![(rf.named.0.clone(), rf.named.1.clone())];
        let mut sources = vec![rf.source.clone()];
        let mut lengths = vec![rf.named.1.len()];
        let mut traces: Vec<Option<AlnTrace>> = vec![None];
        let mut reversed: Vec<bool> = vec![false];
        for (read, _) in &group {
            let (rev, _) = read_orientation(&rf.named.1, &read.trimmed);
            let seq = if rev { revcomp(&read.trimmed) } else { read.trimmed.clone() };
            let mut name = read.name.clone();
            let mut n = 1;
            while named.iter().any(|(x, _)| *x == name) {
                n += 1;
                name = format!("{} ({n})", read.name);
            }
            lengths.push(seq.len());
            named.push((name, seq));
            sources.push(Some(read.file.display().to_string()));
            traces.push(read.trace.then(|| AlnTrace {
                path: read.file.display().to_string(),
                reversed: rev,
                left: read.left,
                right: read.right,
                data: None,
            }));
            reversed.push(rev);
        }
        let params = AlignParams {
            mode,
            free_end_gaps: true,
            circular_reference: rf.circular,
            match_score: p.match_score.unwrap_or(read_scores().match_score),
            mismatch: p.mismatch.unwrap_or(read_scores().mismatch),
            gap_open: p.gap_open.unwrap_or(read_scores().gap_open),
            gap_extend: p.gap_extend.unwrap_or(read_scores().gap_extend),
            ..read_scores()
        };
        let al = align_to_reference(&named, 0, &params).map_err(invalid)?;
        let mut doc = AlignmentDoc::from_alignment(
            format!("{} reads", rf.named.0),
            &al,
            AlignKind::Reference,
            Some(0),
            params,
            &sources,
            &lengths,
        );
        for (row, t) in doc.rows.iter_mut().zip(traces) {
            row.trace = t;
        }
        // The reference's features come along; the reads have none.
        doc.rows[0].features = rf.features.clone();
        doc.rows[0].primers = rf.primers.clone();
        crate::align::wrap_annotations(&mut doc);
        doc.view = ws.alignment_defaults.0.clone();
        doc.view.highlight_mismatches = true;
        // Chromatograms are shown when any read has one; reads from sequence files have no trace row.
        doc.view.show_traces = group.iter().any(|(r, _)| r.trace);
        doc.view.show_consensus = false;
        doc.view.dots_for_matches = false;

        let reads = group
            .iter()
            .enumerate()
            .map(|(k, (read, how))| {
                let row = &doc.rows[k + 1];
                let refrow = doc.rows[0].aligned.as_bytes();
                let (mut aligned, mut mism, mut gaps, mut same) = (0usize, 0usize, 0usize, 0usize);
                let bytes = row.aligned.as_bytes();
                let first = bytes.iter().position(|&b| b != seqforge_bio::ALIGN_GAP);
                let last = bytes.iter().rposition(|&b| b != seqforge_bio::ALIGN_GAP);
                if let (Some(f), Some(l)) = (first, last) {
                    for c in f..=l {
                        let (a, b) = (bytes[c], refrow[c]);
                        if a == seqforge_bio::ALIGN_GAP || b == seqforge_bio::ALIGN_GAP {
                            gaps += 1;
                        } else if a.eq_ignore_ascii_case(&b) {
                            same += 1;
                        } else {
                            mism += 1;
                        }
                        if a != seqforge_bio::ALIGN_GAP {
                            aligned += 1;
                        }
                    }
                }
                let denom = (same + mism + gaps).max(1);
                TraceReadInfo {
                    name: row.name.clone(),
                    file: read.file.display().to_string(),
                    assigned: how.word().to_string(),
                    has_trace: read.trace,
                    reversed: reversed[k + 1],
                    calls: read.calls,
                    kept_start: read.left,
                    kept_end: read.right,
                    aligned,
                    mismatches: mism,
                    gaps,
                    identity: 100.0 * same as f64 / denom as f64,
                    mean_quality: read.mean_quality,
                }
            })
            .collect();

        let mut info = TraceAlignmentInfo {
            reference: rf.named.0.clone(),
            reads,
            id: None,
            out: None,
        };
        let sfaln = match &p.out {
            Some(out) => {
                let path = if n_docs == 1 && AlignmentDoc::is_alignment_path(out) {
                    out.clone()
                } else {
                    let safe: String = rf
                        .named
                        .0
                        .chars()
                        .map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' })
                        .collect();
                    out.join(format!("{safe}.sfaln"))
                };
                if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
                    std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
                }
                doc.write(&path).map_err(invalid)?;
                info.out = Some(path.display().to_string());
                Some(path)
            }
            None => None,
        };
        if p.open {
            let id = ws.add_alignment(doc, sfaln.clone());
            if sfaln.is_some() {
                if let Some(a) = ws.alignment_mut(id) {
                    a.dirty = false;
                }
            }
            info.id = Some(id);
            opened.push(id);
        }
        alignments.push(info);
    }
    if alignments.is_empty() {
        let why = unaligned
            .iter()
            .map(|u| format!("{}: {}", u.file, u.why))
            .collect::<Vec<_>>()
            .join("; ");
        return Err(invalid(format!("no read could be aligned ({why})")));
    }
    Ok(Executed {
        response: ViewerResponse::TraceAligned { alignments, unaligned },
        opened: Vec::new(),
        opened_alignments: opened,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_bio::synthetic_ab1;
    use seqforge_core::{Topology, ViewerRequest};

    fn refseq(seed: u32, n: usize) -> Vec<u8> {
        let mut x = u64::from(seed) * 7919 + 1;
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    fn write_read(dir: &Path, name: &str, bases: &[u8], q: u8) -> PathBuf {
        let path = dir.join(name);
        std::fs::write(&path, synthetic_ab1(bases, &vec![q; bases.len()], name)).unwrap();
        path
    }

    fn tmp(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("sf-trace-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn run_req(ws: &mut Workspace, f: impl FnOnce(&mut Params)) -> Result<Executed, DispatchError> {
        let mut p = Params::default();
        f(&mut p);
        execute(
            ws,
            &mut NullHost::default(),
            &Bio,
            ViewerRequest::TraceAlign {
                reads: p.reads,
                references: p.references,
                pairs: p.pairs,
                min_quality: p.min_quality,
                no_trim: p.no_trim,
                mode: p.mode,
                match_score: p.match_score,
                mismatch: p.mismatch,
                gap_open: p.gap_open,
                gap_extend: p.gap_extend,
                out: p.out,
                open: p.open,
                topology: p.topology,
            },
        )
    }

    fn aligned(e: Executed) -> (Vec<TraceAlignmentInfo>, Vec<TraceProblemInfo>) {
        match e.response {
            ViewerResponse::TraceAligned { alignments, unaligned } => (alignments, unaligned),
            other => panic!("expected TraceAligned, got {other:?}"),
        }
    }

    #[test]
    fn a_trace_opens_by_itself_as_a_one_row_tab_with_its_chromatogram() {
        let dir = tmp("solo");
        let bases = refseq(7, 120);
        let path = write_read(&dir, "solo.ab1", &bases, 33);
        let mut ws = Workspace::default();
        let id = open_read(&mut ws, &path).unwrap();
        let open = ws.alignment(id).unwrap();
        assert!(open.dirty, "opens unsaved, so it can be saved right away");
        assert_eq!(open.doc.rows.len(), 1);
        assert_eq!(open.doc.rows[0].aligned.as_bytes(), bases.as_slice());
        let t = open.doc.rows[0].trace.as_ref().unwrap();
        assert_eq!((t.left, t.right, t.reversed), (0, 120, false));
        assert!(open.doc.view.show_traces && !open.doc.view.show_consensus);
        // opening it again brings the same tab forward
        assert_eq!(open_read(&mut ws, &path).unwrap(), id);
        assert_eq!(ws.alignments.len(), 1);
        assert!(open_read(&mut ws, &dir.join("missing.ab1")).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// An opened read is saved as a sequence (GenBank or FASTA, bases only), by the file's extension.
    #[test]
    fn a_read_saves_as_genbank_or_fasta_without_the_trace() {
        let dir = tmp("seqsave");
        let bases = refseq(11, 90);
        let path = write_read(&dir, "r.ab1", &bases, 30);
        let mut ws = Workspace::default();
        let id = open_read(&mut ws, &path).unwrap();
        for name in ["r.gb", "r.fasta"] {
            let out = dir.join(name);
            // The format asked for does not matter: the name says what is written.
            crate::align::save(&mut ws, Some(id), &out, "sfaln").unwrap();
            let doc = seqforge_bio::load(&out).unwrap();
            assert_eq!(doc.sequence.to_ascii_uppercase(), bases, "{name}");
            assert!(!std::fs::read_to_string(&out).unwrap().contains("seqforge-alignment"));
        }
        assert!(!ws.alignment(id).unwrap().dirty, "saved");
        assert!(ws.alignment(id).unwrap().path.is_none(), "it is not an alignment file");
        // A real alignment is not a GenBank file.
        let mut two = ws.alignment(id).unwrap().doc.clone();
        two.rows.push(two.rows[0].clone());
        let id2 = ws.add_alignment(two, None);
        assert!(crate::align::save(&mut ws, Some(id2), &dir.join("x.gb"), "genbank").is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_read_is_trimmed_oriented_aligned_and_its_mismatch_counted() {
        let dir = tmp("one");
        let reference = refseq(1, 600);
        let mut ws = Workspace::default();
        ws.new_buffer("plasmid".into(), reference.clone(), Topology::Circular);
        // A forward read with one changed base, and a reverse read of another stretch.
        let mut fwd = reference[100..300].to_vec();
        fwd[100] = if fwd[100] == b'A' { b'C' } else { b'A' };
        let f = write_read(&dir, "fwd.ab1", &fwd, 35);
        let r = write_read(&dir, "rev.ab1", &revcomp(&reference[350..520]), 35);
        let (alns, bad) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![dir.display().to_string()];
                p.open = true;
            })
            .unwrap(),
        );
        assert!(bad.is_empty(), "{bad:?}");
        assert_eq!(alns.len(), 1);
        let reads = &alns[0].reads;
        let fw = reads.iter().find(|x| x.file.ends_with("fwd.ab1")).unwrap();
        let rv = reads.iter().find(|x| x.file.ends_with("rev.ab1")).unwrap();
        assert!(!fw.reversed && rv.reversed, "the reverse read is turned round");
        assert_eq!(fw.mismatches, 1);
        assert_eq!(rv.mismatches, 0);
        assert!(fw.identity > 99.0 && rv.identity == 100.0);
        assert_eq!(fw.assigned, "only reference");
        let id = alns[0].id.expect("opened as a tab");
        let doc = &ws.alignment(id).unwrap().doc;
        assert!(doc.view.highlight_mismatches && doc.rows[0].trace.is_none());
        let t = doc.rows[2].trace.as_ref().or(doc.rows[1].trace.as_ref()).unwrap();
        assert!(t.path.ends_with(".ab1"));
        let _ = (f, r);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn poor_ends_are_trimmed_unless_asked_not_to_and_noise_is_reported() {
        let dir = tmp("trim");
        let reference = refseq(2, 500);
        let mut ws = Workspace::default();
        ws.new_buffer("ref".into(), reference.clone(), Topology::Linear);
        // 20 noisy calls, 150 good ones that match, 15 noisy
        let mut bases = refseq(99, 20);
        bases.extend_from_slice(&reference[50..200]);
        bases.extend(refseq(98, 15));
        let mut q = vec![5u8; 20];
        q.extend(vec![38u8; 150]);
        q.extend(vec![6u8; 15]);
        std::fs::write(dir.join("a.ab1"), synthetic_ab1(&bases, &q, "a")).unwrap();
        std::fs::write(dir.join("noise.ab1"), synthetic_ab1(&refseq(5, 60), &[4u8; 60], "n")).unwrap();
        let (alns, bad) = aligned(run_req(&mut ws, |p| p.reads = vec![dir.display().to_string()]).unwrap());
        let r = &alns[0].reads[0];
        assert_eq!((r.kept_start, r.kept_end, r.calls), (20, 170, 185));
        assert_eq!(r.mismatches, 0);
        assert!(bad.iter().any(|b| b.file.ends_with("noise.ab1") && b.why.contains("quality")), "{bad:?}");
        let (whole, _) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![dir.join("a.ab1").display().to_string()];
                p.no_trim = true;
            })
            .unwrap(),
        );
        assert_eq!((whole[0].reads[0].kept_start, whole[0].reads[0].kept_end), (0, 185));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn several_references_take_their_reads_by_pair_by_name_or_by_best_match() {
        let dir = tmp("many");
        let (a, b) = (refseq(10, 500), refseq(11, 500));
        let mut ws = Workspace::default();
        ws.new_buffer("alpha".into(), a.clone(), Topology::Linear);
        ws.new_buffer("beta".into(), b.clone(), Topology::Linear);
        write_read(&dir, "alpha_1.ab1", &a[40..220], 35); // by name
        write_read(&dir, "sample7.ab1", &b[100..280], 35); // by best match
        write_read(&dir, "odd.ab1", &a[200..380], 35); // by pair, against its sequence
        let (alns, bad) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![dir.display().to_string()];
                p.references = vec!["alpha".into(), "beta".into()];
                p.pairs = vec!["odd=beta".into()];
            })
            .unwrap(),
        );
        // odd.ab1 reads alpha's sequence but was paired with beta, so it shares nothing there
        assert!(bad.iter().any(|b| b.file.ends_with("odd.ab1")), "{bad:?}");
        let by = |r: &str, f: &str| alns.iter().find(|x| x.reference == r).and_then(|x| x.reads.iter().find(|y| y.file.ends_with(f))).map(|y| y.assigned.clone());
        assert_eq!(by("alpha", "alpha_1.ab1").as_deref(), Some("file name"));
        assert_eq!(by("beta", "sample7.ab1").as_deref(), Some("best match"));
        assert!(run_req(&mut ws, |p| {
            p.reads = vec![dir.display().to_string()];
            p.references = vec!["alpha".into(), "beta".into()];
            p.pairs = vec!["odd=nowhere".into()];
        })
        .is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A minimal GenBank file holding `bases`.
    fn write_genbank(dir: &Path, name: &str, bases: &[u8]) -> PathBuf {
        let mut text = format!("LOCUS       rd {} bp    DNA     linear   01-JAN-2000\nORIGIN\n", bases.len());
        for (i, chunk) in bases.chunks(60).enumerate() {
            let blocks: Vec<String> = chunk.chunks(10).map(|b| String::from_utf8_lossy(b).to_lowercase()).collect();
            text.push_str(&format!("{:>9} {}\n", i * 60 + 1, blocks.join(" ")));
        }
        text.push_str("//\n");
        let path = dir.join(name);
        std::fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn reads_can_be_fasta_or_genbank_and_have_no_trace_row() {
        let dir = tmp("seqreads");
        let reference = refseq(21, 600);
        let mut ws = Workspace::default();
        ws.new_buffer("plasmid".into(), reference.clone(), Topology::Circular);
        // A FASTA read (the reverse strand), a GenBank read, and one trace for contrast.
        let rev = revcomp(&reference[50..250]);
        std::fs::write(dir.join("a.fasta"), format!(">a\n{}\n", String::from_utf8_lossy(&rev))).unwrap();
        write_genbank(&dir, "b.gb", &reference[300..500]);
        write_read(&dir, "c.ab1", &reference[100..280], 35);
        let (alns, bad) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![dir.display().to_string()];
                p.open = true;
            })
            .unwrap(),
        );
        assert!(bad.is_empty(), "{bad:?}");
        let reads = &alns[0].reads;
        assert_eq!(reads.len(), 3);
        let by = |f: &str| reads.iter().find(|r| r.file.ends_with(f)).unwrap();
        assert!(by("a.fasta").reversed && !by("a.fasta").has_trace && by("a.fasta").mean_quality.is_none());
        assert!(!by("b.gb").has_trace && by("c.ab1").has_trace && by("c.ab1").mean_quality.is_some());
        assert_eq!(by("a.fasta").mismatches + by("b.gb").mismatches, 0);
        let doc = &ws.alignment(alns[0].id.unwrap()).unwrap().doc;
        let traced: Vec<bool> = doc.rows.iter().map(|r| r.trace.is_some()).collect();
        assert_eq!(traced.iter().filter(|t| **t).count(), 1, "only the .ab1 row has a trace: {traced:?}");
        assert!(doc.view.show_traces);

        // With no trace among the reads, traces are not shown at all.
        let (alns, _) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![dir.join("b.gb").display().to_string()];
                p.open = true;
            })
            .unwrap(),
        );
        assert!(!ws.alignment(alns[0].id.unwrap()).unwrap().doc.view.show_traces);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_mode_is_automatic_by_default_and_a_whole_plasmid_read_is_aligned_end_to_end() {
        let dir = tmp("mode");
        let reference = refseq(22, 900);
        let mut ws = Workspace::default();
        ws.new_buffer("plasmid".into(), reference.clone(), Topology::Circular);
        // A whole-plasmid read with a changed base, and a short read.
        let mut whole = reference.clone();
        whole[400] = if whole[400] == b'A' { b'C' } else { b'A' };
        std::fs::write(dir.join("whole.fasta"), format!(">w\n{}\n", String::from_utf8_lossy(&whole))).unwrap();
        std::fs::write(dir.join("short.fasta"), format!(">s\n{}\n", String::from_utf8_lossy(&reference[100..250]))).unwrap();
        let (alns, bad) = aligned(
            run_req(&mut ws, |p| p.reads = vec![dir.display().to_string()]).unwrap(),
        );
        assert!(bad.is_empty(), "{bad:?}");
        let reads = &alns[0].reads;
        let whole_info = reads.iter().find(|r| r.file.ends_with("whole.fasta")).unwrap();
        let short_info = reads.iter().find(|r| r.file.ends_with("short.fasta")).unwrap();
        assert_eq!((whole_info.aligned, whole_info.mismatches), (900, 1), "end to end, the change found");
        assert_eq!((short_info.aligned, short_info.mismatches), (150, 0));
        // A manual mode is honored, and a bad one refused.
        for mode in ["global", "local"] {
            run_req(&mut ws, |p| {
                p.reads = vec![dir.join("short.fasta").display().to_string()];
                p.mode = Some(mode.into());
            })
            .unwrap();
        }
        let e = run_req(&mut ws, |p| {
            p.reads = vec![dir.join("short.fasta").display().to_string()];
            p.mode = Some("sideways".into());
        })
        .unwrap_err();
        assert!(e.to_string().contains("auto"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// An open document can be a read, and a read can be given its own reference: the Align
    /// dialog's per-sequence references.
    #[test]
    fn open_documents_are_reads_and_pairs_name_each_reads_reference() {
        let dir = tmp("bufreads");
        let (a, b) = (refseq(31, 500), refseq(32, 500));
        let mut ws = Workspace::default();
        let va = ws.new_buffer("alpha".into(), a.clone(), Topology::Linear);
        let vb = ws.new_buffer("beta".into(), b.clone(), Topology::Linear);
        let (ba, bb) = (ws.view(va).unwrap().buffer_id.0, ws.view(vb).unwrap().buffer_id.0);
        // Two reads, one an open document, one a trace; each belongs to the reference it is paired with.
        let vr = ws.new_buffer("doc read".into(), a[60..240].to_vec(), Topology::Linear);
        let br = ws.view(vr).unwrap().buffer_id.0;
        write_read(&dir, "trace1.ab1", &b[100..280], 35);
        let (alns, bad) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![format!("buffer:{br}"), dir.join("trace1.ab1").display().to_string()];
                p.references = vec![format!("buffer:{ba}"), format!("buffer:{bb}")];
                p.pairs = vec!["doc read=alpha".into(), "trace1=beta".into()];
            })
            .unwrap(),
        );
        assert!(bad.is_empty(), "{bad:?}");
        let by = |r: &str| alns.iter().find(|x| x.reference == r).unwrap();
        assert_eq!(by("alpha").reads.len(), 1);
        assert_eq!((by("alpha").reads[0].name.as_str(), by("alpha").reads[0].has_trace, by("alpha").reads[0].assigned.as_str()), ("doc read", false, "pair"));
        assert!(by("beta").reads[0].has_trace);
        // An open document that is also a reference is not a read of itself.
        let (alns, _) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![format!("buffer:{ba}"), format!("buffer:{br}")];
                p.references = vec![format!("buffer:{ba}")];
            })
            .unwrap(),
        );
        assert_eq!(alns[0].reads.len(), 1);
        let _ = (bb, std::fs::remove_dir_all(&dir));
    }

    #[test]
    fn the_alignments_can_be_written_and_a_protein_reference_or_no_reads_is_refused() {
        let dir = tmp("out");
        let reference = refseq(3, 400);
        let mut ws = Workspace::default();
        ws.new_buffer("ref".into(), reference.clone(), Topology::Linear);
        write_read(&dir, "x.ab1", &reference[60..220], 35);
        let out = dir.join("result.sfaln");
        let (alns, _) = aligned(
            run_req(&mut ws, |p| {
                p.reads = vec![dir.join("x.ab1").display().to_string()];
                p.out = Some(out.clone());
            })
            .unwrap(),
        );
        assert_eq!(alns[0].out.as_deref(), Some(out.display().to_string().as_str()));
        let back = AlignmentDoc::read(&out).unwrap();
        assert_eq!(back.rows.len(), 2);
        assert!(back.rows[1].trace.is_some(), "the trace file travels with the alignment");
        assert!(run_req(&mut ws, |_| {}).is_err(), "no reads");
        let mut prot = Workspace::default();
        prot.new_buffer_as("p".into(), b"MKLWRAAA".to_vec(), Topology::Linear, Molecule::Protein);
        let e = run_req(&mut prot, |p| p.reads = vec![dir.join("x.ab1").display().to_string()]).unwrap_err();
        assert!(e.to_string().contains("protein"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
