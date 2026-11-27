//! `align` and the `align-*` verbs: alignment documents over the sequences a
//! request names.
//!
//! The algorithms are `seqforge_bio`'s (`run_alignment`, `Alignment`); this module
//! owns what bio cannot: turning the request's tokens into sequences — files on disk
//! (a multi-record FASTA contributes every record), open documents (`buffer:<n>`),
//! or, with no token at all, every open document — keeping the result as an open
//! alignment document in the workspace, and reading and writing it.

use std::path::{Path, PathBuf};

use seqforge_bio::{
    AlignKind, AlignMode, AlignParams, Alignment, AlignmentDoc, AlnAnnot, ConsensusOpts,
    run_alignment, selection_fasta,
};
use seqforge_core::{
    AlignId, AlignSelection, BufferId, DispatchError, Feature, Molecule, Primer, Strand,
    ViewerResponse,
};

use crate::workspace::{Workspace, display_name};

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// One sequence to align: a display name and its bases.
type Named = (String, Vec<u8>);

/// A sequence with where it came from.
pub(crate) struct Sourced {
    pub(crate) named: Named,
    pub(crate) source: Option<String>,
    pub(crate) molecule: Molecule,
    /// The features and primers of the source, as stretches of it.
    pub(crate) features: Vec<AlnAnnot>,
    pub(crate) primers: Vec<AlnAnnot>,
    /// The source is a circular molecule.
    pub(crate) circular: bool,
    /// The sequencing trace the bases were called from (an `.ab1` input), drawn under the row.
    pub(crate) trace: Option<seqforge_bio::AlnTrace>,
}

/// The reverse complement of a nucleotide sequence.
fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&b| match b {
            b'A' => b'T',
            b'T' => b'A',
            b'C' => b'G',
            b'G' => b'C',
            b'a' => b't',
            b't' => b'a',
            b'c' => b'g',
            b'g' => b'c',
            o => o,
        })
        .collect()
}

/// `annots` of a circular sequence of length `n` after it is reverse-complemented (when `rev`) and
/// rotated right by `shift`: a stretch that now crosses the origin becomes two.
fn turn_annots(annots: Vec<AlnAnnot>, n: usize, rev: bool, shift: usize) -> Vec<AlnAnnot> {
    let mut out = Vec::with_capacity(annots.len());
    for f in annots {
        let (s, e, strand) = if rev { (n - f.end.min(n), n - f.start.min(n), -f.strand) } else { (f.start, f.end, f.strand) };
        let len = e.saturating_sub(s);
        let start = (s + shift) % n;
        let piece = |start: usize, end: usize| AlnAnnot { start, end, strand, ..f.clone() };
        if start + len > n {
            out.push(piece(start, n));
            out.push(piece(0, start + len - n));
        } else {
            out.push(piece(start, start + len));
        }
    }
    out
}

/// Turn every circular sequence that is about as long as the circular `seqs[anchor]` so that it
/// starts where that one starts (reverse-complemented first if it is on the other strand): two
/// writings of one plasmid then line up end to end. The sequence, its features and its primers are
/// turned together. Returns a note for each one that was turned.
///
/// Which sequences are circular is the files' word, or the request's (`--topology`, the Align
/// dialog's **Circ** boxes), never a guess; nothing is turned unless the two share enough sequence
/// for the frame to be certain.
pub(crate) fn orient_circular(seqs: &mut [Sourced], anchor: usize, params: &AlignParams) -> Vec<String> {
    let mut notes = Vec::new();
    if !seqs.get(anchor).is_some_and(|s| s.circular && s.molecule != Molecule::Protein) {
        return notes;
    }
    let (reference, anchor_name) = (seqs[anchor].named.1.clone(), seqs[anchor].named.0.clone());
    for (i, s) in seqs.iter_mut().enumerate() {
        let n = s.named.1.len();
        // Much shorter or longer is not the same molecule; a read is aligned, not turned.
        if i == anchor || !s.circular || n * 2 < reference.len() || n > reference.len() * 2 {
            continue;
        }
        let frames = seqforge_bio::circular_frames(&reference, &s.named.1);
        let Some(&first) = frames.first() else { continue };
        // Two plasmids that differ by a deletion agree on a different frame either side of it; the
        // frame that lines the whole of them up is the one whose alignment scores best.
        let (rev, shift) = if frames.len() == 1 {
            first
        } else {
            best_frame(&(anchor_name.clone(), reference.clone()), &s.named, &frames, params).unwrap_or(first)
        };
        if !rev && shift == 0 {
            continue;
        }
        let base = if rev { revcomp(&s.named.1) } else { s.named.1.clone() };
        s.named.1 = seqforge_bio::rotate_right(&base, shift);
        s.features = turn_annots(std::mem::take(&mut s.features), n, rev, shift);
        s.primers = turn_annots(std::mem::take(&mut s.primers), n, rev, shift);
        notes.push(format!(
            "{} is circular: {}rotated to start where {anchor_name} starts (by {shift} bases)",
            s.named.0,
            if rev { "reverse-complemented and " } else { "" }
        ));
    }
    notes
}

/// The frame of `frames` under which `b`, turned, aligns best to `a` (the alignment's own score, end
/// overhangs free as the alignment itself treats them); `None` when none could be aligned.
fn best_frame(a: &Named, b: &Named, frames: &[(bool, usize)], params: &AlignParams) -> Option<(bool, usize)> {
    let params = AlignParams { refine_rounds: 0, ..*params };
    frames
        .iter()
        .filter_map(|&(rev, shift)| {
            let base = if rev { revcomp(&b.1) } else { b.1.clone() };
            let turned = (b.0.clone(), seqforge_bio::rotate_right(&base, shift));
            let al = seqforge_bio::align_pair(a, &turned, &params).ok()?;
            Some(((rev, shift), seqforge_bio::pair_score(&al.rows[0], &al.rows[1], &params)))
        })
        .fold(None, |best: Option<((bool, usize), f64)>, (f, sc)| match best {
            Some((_, bs)) if bs >= sc => best,
            _ => Some((f, sc)),
        })
        .map(|(f, _)| f)
}

/// After a to-reference alignment on a circular reference that was carried on past its end (a
/// sequence ran across the origin), repeat the reference's features and primers that start in the
/// carried-on part, so they are drawn there too.
pub(crate) fn wrap_annotations(doc: &mut AlignmentDoc) {
    let Some(r) = doc.reference_row() else { return };
    let row = &mut doc.rows[r];
    let (l, end) = (row.length, row.end);
    if end <= l {
        return;
    }
    for list in [&mut row.features, &mut row.primers] {
        let copies: Vec<AlnAnnot> = list
            .iter()
            .filter(|f| f.start < end - l)
            .map(|f| AlnAnnot { start: f.start + l, end: (f.end + l).min(end), ..f.clone() })
            .collect();
        list.extend(copies);
    }
}

fn strand_sign(s: Strand) -> i8 {
    match s {
        Strand::Forward => 1,
        Strand::Reverse => -1,
        _ => 0,
    }
}

/// The features and primers of a sequence of length `n` as [`AlnAnnot`]s, one per piece
/// (a joined or origin-spanning feature has several).
fn annots_of<'a>(
    features: impl Iterator<Item = &'a Feature>,
    primers: impl Iterator<Item = &'a Primer>,
    n: usize,
) -> (Vec<AlnAnnot>, Vec<AlnAnnot>) {
    let feats = features
        .flat_map(|f| {
            f.location.pieces(n).into_iter().map(move |r| AlnAnnot {
                name: f.label.clone(),
                kind: f.raw_kind.clone(),
                start: r.start,
                end: r.end,
                strand: strand_sign(f.strand),
            })
        })
        .collect();
    let prims = primers
        .filter_map(|p| p.binding.map(|b| (p, b)))
        .flat_map(|(p, b)| {
            b.linear_pieces(n)
                .iter()
                .collect::<Vec<_>>()
                .into_iter()
                .map(move |r| AlnAnnot {
                    name: p.name.clone(),
                    kind: String::new(),
                    start: r.start,
                    end: r.end,
                    strand: strand_sign(p.strand),
                })
        })
        .collect();
    (feats, prims)
}

/// The sequences of one open buffer.
/// Apply `SEQUENCE=circular|linear` overrides: what a sequence is, whatever its file says. The
/// sequence is named as `--reference` names one (a name, a file name, or a 1-based number).
pub(crate) fn apply_topology(seqs: &mut [Sourced], specs: &[String]) -> Result<(), DispatchError> {
    for spec in specs {
        let (which, value) = spec
            .rsplit_once('=')
            .ok_or_else(|| invalid(format!("--topology {spec:?}: write SEQUENCE=circular or SEQUENCE=linear")))?;
        let circular = match value.trim().to_ascii_lowercase().as_str() {
            "circular" => true,
            "linear" => false,
            other => {
                return Err(invalid(format!("--topology {spec:?}: {other:?} is not `circular` or `linear`")));
            }
        };
        let names: Vec<String> = seqs.iter().map(|s| s.named.0.clone()).collect();
        let sources: Vec<Option<String>> = seqs.iter().map(|s| s.source.clone()).collect();
        let i = reference_index(which, &names, &sources)?;
        if seqs[i].molecule == Molecule::Protein && circular {
            return Err(invalid(format!("{} is a protein: it cannot be circular", names[i])));
        }
        seqs[i].circular = circular;
    }
    Ok(())
}

pub(crate) fn from_buffer(ws: &Workspace, id: BufferId) -> Result<Sourced, DispatchError> {
    let arc = ws
        .buffers
        .get(id)
        .ok_or_else(|| invalid(format!("buffer {id} is not open")))?;
    let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
    let (features, primers) = match ws.buffers.annotations(id) {
        Some(ann) => annots_of(ann.iter(), ann.primers(), buf.text.len()),
        None => Default::default(),
    };
    Ok(Sourced {
        named: (display_name(&buf), buf.text.clone()),
        source: buf.source_path.as_ref().map(|p| p.display().to_string()),
        molecule: buf.molecule,
        features,
        primers,
        circular: buf.is_circular(),
        trace: None,
    })
}

/// The sequences in one file: every record of a FASTA, the one record otherwise.
pub(crate) fn from_file(path: &Path) -> Result<Vec<Sourced>, DispatchError> {
    let source = Some(path.display().to_string());
    if seqforge_bio::is_fasta_path(path) {
        let records = seqforge_bio::read_fasta_records(path)
            .map_err(|e| invalid(format!("{}: {e}", path.display())))?;
        return Ok(records
            .into_iter()
            .map(|r| Sourced {
                molecule: seqforge_bio::detect_molecule(r.sequence.as_bytes(), Some(path)),
                named: (r.name().to_string(), r.sequence.into_bytes()),
                source: source.clone(),
                features: Vec::new(),
                primers: Vec::new(),
                circular: false,
                trace: None,
            })
            .collect());
    }
    if path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("ab1")) {
        let trace = seqforge_bio::load_ab1(path).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
        let n = trace.bases.len();
        let shown = path.display().to_string();
        return Ok(vec![Sourced {
            named: (path.file_stem().map_or_else(|| trace.name.clone(), |s| s.to_string_lossy().into_owned()), trace.bases),
            source,
            molecule: Molecule::Dna,
            features: Vec::new(),
            primers: Vec::new(),
            circular: false,
            trace: Some(seqforge_bio::AlnTrace { path: shown, reversed: false, left: 0, right: n, data: None }),
        }]);
    }
    let doc = seqforge_bio::load(path).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    let name = path
        .file_stem()
        .and_then(|n| n.to_str())
        .map_or(doc.name, str::to_owned);
    let (features, primers) = annots_of(doc.features.iter(), doc.primers.iter(), doc.sequence.len());
    Ok(vec![Sourced {
        named: (name, doc.sequence),
        source,
        molecule: doc.molecule,
        features,
        primers,
        circular: doc.topology == seqforge_core::Topology::Circular,
        trace: None,
    }])
}

/// Make the names distinct (`name`, `name (2)`, …): rows are told apart by name.
fn uniquify(seqs: &mut [Sourced]) {
    for i in 0..seqs.len() {
        let base = seqs[i].named.0.clone();
        let mut n = 1;
        while seqs[..i].iter().any(|s| s.named.0 == seqs[i].named.0) {
            n += 1;
            seqs[i].named.0 = format!("{base} ({n})");
        }
    }
}

/// Collect the sequences `inputs` name. No token means every open document.
pub(crate) fn collect(ws: &Workspace, inputs: &[String]) -> Result<Vec<Sourced>, DispatchError> {
    let mut out: Vec<Sourced> = Vec::new();
    if inputs.is_empty() {
        let mut seen = Vec::new();
        let mut views: Vec<_> = ws.views.values().collect();
        views.sort_by_key(|v| v.id.0);
        for v in views {
            if !seen.contains(&v.buffer_id) {
                seen.push(v.buffer_id);
                out.push(from_buffer(ws, v.buffer_id)?);
            }
        }
    }
    for token in inputs {
        if let Some(handle) = token.strip_prefix("buffer:") {
            let id: u64 = handle.trim().parse().map_err(|_| {
                invalid(format!(
                    "bad buffer handle {token:?}: expected `buffer:<n>`"
                ))
            })?;
            out.push(from_buffer(ws, BufferId(id))?);
        } else {
            let paths = seqforge_bio::expand_glob(token);
            if paths.is_empty() {
                return Err(invalid(format!("no files match {token:?}")));
            }
            for p in paths {
                out.extend(from_file(&p)?);
            }
        }
    }
    uniquify(&mut out);
    Ok(out)
}

/// Everything an `align` request can say.
#[derive(Debug, Clone, Default)]
pub struct AlignOpts {
    pub inputs: Vec<String>,
    pub out: Option<PathBuf>,
    pub format: String,
    pub penalize_end_gaps: bool,
    pub kind: Option<String>,
    pub mode: Option<String>,
    pub reference: Option<String>,
    pub match_score: Option<i32>,
    pub mismatch: Option<i32>,
    pub gap_open: Option<i32>,
    pub gap_extend: Option<i32>,
    pub refine: Option<u32>,
    pub matrix: Option<String>,
    pub consensus_threshold: Option<f64>,
    pub consensus_n: bool,
    pub consensus_out: Option<PathBuf>,
    pub open: bool,
    pub name: Option<String>,
    /// `SEQUENCE=circular|linear`: what a sequence is, whatever its file says.
    pub topology: Vec<String>,
}

/// What `align` produced: the response, and the alignment tab to show (if `--open`).
pub struct Run {
    pub response: ViewerResponse,
    pub opened: Option<AlignId>,
}

/// The scores and options a request asks for, on top of the defaults.
fn params_of(o: &AlignOpts, molecule: Molecule) -> Result<AlignParams, DispatchError> {
    let protein = molecule.is_protein();
    let mut p = AlignParams {
        free_end_gaps: !o.penalize_end_gaps,
        ..if protein {
            AlignParams::protein()
        } else {
            AlignParams::default()
        }
    };
    if let Some(m) = &o.matrix {
        let matrix = seqforge_bio::SubMatrix::parse(m).ok_or_else(|| {
            invalid(format!(
                "unknown substitution matrix {m:?}: use `blosum62` or `pam250` (proteins)"
            ))
        })?;
        if matrix.molecule() != molecule {
            return Err(invalid(format!(
                "the {} matrix scores {}, but these sequences are {}",
                matrix.word(),
                matrix.molecule().word(),
                molecule.word()
            )));
        }
        p.matrix = matrix;
    }
    if protein && (o.match_score.is_some() || o.mismatch.is_some()) {
        return Err(invalid(
            "--match and --mismatch score nucleotides; a protein is scored by its matrix (--matrix)",
        ));
    }
    // Without `--mode` the alignment chooses by the lengths (`auto`).
    p.mode = match &o.mode {
        Some(m) => AlignMode::parse(m).ok_or_else(|| {
            invalid(format!("unknown alignment mode {:?}: use `auto`, `global` or `local`", m.trim()))
        })?,
        None => AlignMode::Auto,
    };
    if let Some(v) = o.match_score {
        if v <= 0 {
            return Err(invalid("--match must be positive"));
        }
        p.match_score = v;
    }
    if let Some(v) = o.mismatch {
        if v > 0 {
            return Err(invalid("--mismatch must be zero or negative"));
        }
        p.mismatch = v;
    }
    if let Some(v) = o.gap_open {
        if v > 0 {
            return Err(invalid("--gap-open must be zero or negative"));
        }
        p.gap_open = v;
    }
    if let Some(v) = o.gap_extend {
        if v > 0 {
            return Err(invalid("--gap-extend must be zero or negative"));
        }
        p.gap_extend = v;
    }
    if let Some(r) = o.refine {
        if r > 20 {
            return Err(invalid("--refine takes at most 20 rounds"));
        }
        p.refine_rounds = r;
    }
    Ok(p)
}

/// The reference row a name, a file name or a 1-based number picks out. A file name
/// (or path) means the first sequence that came from that file.
fn reference_index(
    spec: &str,
    names: &[String],
    sources: &[Option<String>],
) -> Result<usize, DispatchError> {
    let spec = spec.trim();
    if let Some(i) = names.iter().position(|n| n.eq_ignore_ascii_case(spec)) {
        return Ok(i);
    }
    let from_file = |src: &str| {
        src.eq_ignore_ascii_case(spec)
            || Path::new(src)
                .file_name()
                .is_some_and(|f| f.to_string_lossy().eq_ignore_ascii_case(spec))
    };
    if let Some(i) = sources
        .iter()
        .position(|s| s.as_deref().is_some_and(from_file))
    {
        return Ok(i);
    }
    match spec.parse::<usize>() {
        Ok(n) if (1..=names.len()).contains(&n) => Ok(n - 1),
        _ => Err(invalid(format!(
            "no sequence {spec:?} to use as the reference (sequences: {})",
            names.join(", ")
        ))),
    }
}

/// A default name for an alignment of these sequences.
fn default_name(names: &[String]) -> String {
    if names.len() <= 3 {
        format!("Alignment of {}", names.join(", "))
    } else {
        format!("Alignment of {} sequences", names.len())
    }
}

/// `align`: align the named sequences; optionally write the result and open it.
pub fn run(ws: &mut Workspace, o: AlignOpts) -> Result<Run, DispatchError> {
    let format = o.format.trim().to_ascii_lowercase();
    if !matches!(format.as_str(), "fasta" | "clustal" | "sfaln") {
        return Err(invalid(format!(
            "unknown alignment format {format:?}: use `fasta`, `clustal` or `sfaln`"
        )));
    }
    let kind = match o.kind.as_deref().map(str::trim) {
        Some(k) => AlignKind::parse(k).ok_or_else(|| {
            invalid(format!(
                "unknown alignment kind {k:?}: use `msa`, `pairwise` or `reference`"
            ))
        })?,
        None if o.reference.is_some() => AlignKind::Reference,
        None => AlignKind::Msa,
    };
    let mut seqs = collect(ws, &o.inputs)?;
    if seqs.len() < 2 {
        return Err(invalid(format!(
            "an alignment needs at least two sequences (found {})",
            seqs.len()
        )));
    }
    apply_topology(&mut seqs, &o.topology)?;
    let molecule = seqs[0].molecule;
    if let Some(other) = seqs.iter().find(|s| s.molecule != molecule) {
        return Err(invalid(format!(
            "cannot align DNA and protein together: {} is {}, {} is {}",
            seqs[0].named.0,
            molecule.word(),
            other.named.0,
            other.molecule.word()
        )));
    }
    let mut params = params_of(&o, molecule)?;
    let names: Vec<String> = seqs.iter().map(|s| s.named.0.clone()).collect();
    let reference = match (&o.reference, kind) {
        (Some(r), _) => {
            let sources: Vec<Option<String>> = seqs.iter().map(|s| s.source.clone()).collect();
            Some(reference_index(r, &names, &sources)?)
        }
        (None, AlignKind::Reference) => Some(0),
        (None, _) => None,
    };
    // Circular sequences: those about as long as the reference (or the first circular one) are
    // turned to start where it starts, and a circular reference lets a shorter sequence run across
    // its origin.
    let anchor = match kind {
        AlignKind::Reference => reference.unwrap_or(0),
        _ => seqs.iter().position(|s| s.circular).unwrap_or(0),
    };
    let notes = orient_circular(&mut seqs, anchor, &params);
    params.circular_reference = kind == AlignKind::Reference && seqs[anchor].circular;
    let named: Vec<Named> = seqs.iter().map(|s| s.named.clone()).collect();
    let al = run_alignment(&named, kind, reference, &params).map_err(invalid)?;
    let sources: Vec<Option<String>> = seqs.iter().map(|s| s.source.clone()).collect();
    let lengths: Vec<usize> = named.iter().map(|(_, s)| s.len()).collect();
    let mut doc = AlignmentDoc::from_alignment(
        o.name.clone().unwrap_or_else(|| default_name(&names)),
        &al,
        kind,
        reference,
        params,
        &sources,
        &lengths,
    );
    for (row, s) in doc.rows.iter_mut().zip(&seqs) {
        row.features = s.features.clone();
        row.primers = s.primers.clone();
        row.trace = s.trace.clone();
    }
    wrap_annotations(&mut doc);
    doc.notes = notes;
    doc.view = ws.alignment_defaults.0.clone();
    doc.consensus = ConsensusOpts {
        threshold: o
            .consensus_threshold
            .unwrap_or(ws.alignment_defaults.1.threshold),
        ambiguity_codes: if o.consensus_n {
            false
        } else {
            ws.alignment_defaults.1.ambiguity_codes
        },
    };
    if !(doc.consensus.threshold > 0.0 && doc.consensus.threshold <= 1.0) {
        return Err(invalid(
            "--consensus-threshold must be above 0 and at most 1",
        ));
    }
    let written = match &o.out {
        Some(path) => {
            write(&doc, path, &format)?;
            Some(path.display().to_string())
        }
        None => None,
    };
    if let Some(path) = &o.consensus_out {
        write_consensus(&doc, path)?;
    }
    let (id, saved_as) = if o.open {
        let sfaln = o
            .out
            .as_deref()
            .filter(|p| AlignmentDoc::is_alignment_path(p))
            .map(Path::to_path_buf);
        let id = ws.add_alignment(doc.clone(), sfaln.clone());
        if sfaln.is_some() {
            if let Some(a) = ws.alignment_mut(id) {
                a.dirty = false;
            }
        }
        (Some(id), sfaln)
    } else {
        (None, None)
    };
    let _ = saved_as;
    Ok(Run {
        response: response_of(&doc, id, written),
        opened: id,
    })
}

/// What `path` is written as: what its extension says (`.sfaln`, `.gb`, `.fasta`, `.aln`), else
/// `format`.
fn effective_format<'a>(path: &Path, format: &'a str) -> &'a str {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    match ext.as_str() {
        "sfaln" => "sfaln",
        "gb" | "gbk" | "genbank" => "genbank",
        "fasta" | "fa" | "fna" | "ffn" | "faa" | "frn" => "fasta",
        "aln" => "clustal",
        _ => format,
    }
}

/// Write `doc` to `path` in `format` (`sfaln` / `fasta` / `clustal`). A `.sfaln` path is
/// always the alignment document.
///
/// A file name that says what it is (`.sfaln`, `.gb`, `.fasta`, `.aln`) is written as that, whatever
/// `format` says. A single-row alignment (an opened sequencing read) written as GenBank or FASTA is
/// the sequence itself: its bases without gaps or chromatogram, as an ordinary sequence file.
pub fn write(doc: &AlignmentDoc, path: &Path, format: &str) -> Result<(), DispatchError> {
    let format = effective_format(path, format);
    if format == "sfaln" {
        return doc.write(path).map_err(invalid);
    }
    if format == "genbank" || (format == "fasta" && doc.rows.len() == 1) {
        if doc.rows.len() != 1 {
            return Err(invalid(format!(
                "a GenBank file holds one sequence, this alignment has {} rows: save it as `.sfaln`, FASTA or Clustal",
                doc.rows.len()
            )));
        }
        return write_sequence(doc, path);
    }
    let al = doc.alignment();
    let text = if format == "clustal" {
        al.to_clustal()
    } else {
        al.to_fasta()
    };
    write_text(path, &text)
}

/// Write the only row of `doc` as a plain sequence file (GenBank or FASTA by `path`'s extension).
fn write_sequence(doc: &AlignmentDoc, path: &Path) -> Result<(), DispatchError> {
    let row = &doc.rows[0];
    let text: Vec<u8> = row.aligned.bytes().filter(|&b| b != b'-').collect();
    let mut store = crate::workspace::BufferStore::new();
    let id = store.new_scratch(row.name.clone(), text, seqforge_core::Topology::Linear);
    let buf = store.get(id).ok_or_else(|| invalid("could not build the sequence"))?;
    let buf = buf.read().map_err(|_| invalid("could not read the sequence"))?;
    let empty = seqforge_core::Annotations::default();
    let ann = store.annotations(id).unwrap_or(&empty);
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    }
    seqforge_bio::save(&buf, ann, path).map_err(|e| invalid(format!("{}: {e}", path.display())))
}

fn write_text(path: &Path, text: &str) -> Result<(), DispatchError> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    }
    std::fs::write(path, text).map_err(|e| invalid(format!("{}: {e}", path.display())))
}

/// The consensus of `doc` as a sequence (gap columns left out).
pub fn consensus_sequence(doc: &AlignmentDoc) -> Vec<u8> {
    doc.alignment()
        .consensus_sequence_by(&doc.consensus, &doc.params)
}

/// Write the consensus of `doc` as a one-record FASTA file.
pub fn write_consensus(doc: &AlignmentDoc, path: &Path) -> Result<(), DispatchError> {
    let seq = consensus_sequence(doc);
    let mut text = format!(">{} consensus\n", doc.name);
    for chunk in seq.chunks(70) {
        text.push_str(&String::from_utf8_lossy(chunk));
        text.push('\n');
    }
    write_text(path, &text)
}

/// The mean of the off-diagonal entries of a symmetric matrix (`1.0` for one row).
fn mean_off_diagonal(m: &[Vec<f64>]) -> f64 {
    let n = m.len();
    if n < 2 {
        return 1.0;
    }
    let sum: f64 = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .map(|(i, j)| m[i][j])
        .sum();
    sum / (n * (n - 1) / 2) as f64
}

/// One count of every pair's statistics.
fn counts(stats: &[Vec<seqforge_bio::PairStats>], f: fn(&seqforge_bio::PairStats) -> usize) -> Vec<Vec<usize>> {
    stats.iter().map(|r| r.iter().map(f).collect()).collect()
}

/// The response describing `doc`.
pub fn response_of(
    doc: &AlignmentDoc,
    id: Option<AlignId>,
    written: Option<String>,
) -> ViewerResponse {
    let al: Alignment = doc.alignment();
    let stats = al.stats_matrix(&doc.params);
    let pick = |f: fn(&seqforge_bio::PairStats) -> f64| -> Vec<Vec<f64>> {
        stats.iter().map(|r| r.iter().map(f).collect()).collect()
    };
    let identity = pick(|s| s.identity);
    let similarity = pick(|s| s.similarity);
    ViewerResponse::Alignment {
        names: al.names.clone(),
        rows: doc.rows.iter().map(|r| r.aligned.clone()).collect(),
        consensus: String::from_utf8_lossy(&al.consensus_by(&doc.consensus, &doc.params))
            .into_owned(),
        columns: al.len(),
        conserved: al.conserved_columns(),
        identity: mean_off_diagonal(&identity),
        pairwise: identity,
        written,
        id,
        alignment_kind: doc.kind.word().to_string(),
        algorithm: doc.algorithm.clone(),
        reference: doc.reference_row(),
        spans: al.spans.clone(),
        similarity: mean_off_diagonal(&similarity),
        similarity_matrix: similarity,
        scores: pick(|s| s.score),
        identical: counts(&stats, |s| s.identical),
        similar: counts(&stats, |s| s.similar),
        total: counts(&stats, seqforge_bio::PairStats::total),
        view: doc.options(),
        selection: None,
        selected_text: None,
    }
}

/// `response` with the alignment's selection (and, for a copy, its text) filled in.
fn with_selection(
    mut response: ViewerResponse,
    sel: Option<AlignSelection>,
    text: Option<String>,
) -> ViewerResponse {
    if let ViewerResponse::Alignment {
        selection,
        selected_text,
        ..
    } = &mut response
    {
        *selection = sel;
        *selected_text = text;
    }
    response
}

/// Parse 1-based rows `N` or `A-B` into 0-based inclusive `(first, last)`.
fn parse_rows(spec: &str, n: usize) -> Result<(usize, usize), DispatchError> {
    let bad = || invalid(format!("rows {spec:?}: use a number or a range like 2-4, from 1 to {n}"));
    let (a, b) = match spec.trim().split_once('-') {
        Some((a, b)) => (a.trim().parse::<usize>(), b.trim().parse::<usize>()),
        None => {
            let v = spec.trim().parse::<usize>();
            (v.clone(), v)
        }
    };
    let (a, b) = (a.map_err(|_| bad())?, b.map_err(|_| bad())?);
    if a == 0 || a > b || b > n {
        return Err(bad());
    }
    Ok((a - 1, b - 1))
}

/// `align-select`: select (or clear the selection of) part of an open alignment.
pub fn select(
    ws: &mut Workspace,
    id: Option<AlignId>,
    rows: Option<&str>,
    start: Option<usize>,
    end: Option<usize>,
    all: bool,
    clear: bool,
) -> Result<ViewerResponse, DispatchError> {
    let id = ws.resolve_alignment(id)?;
    let a = ws.alignment_mut(id).expect("resolved");
    let (n, cols) = (a.doc.rows.len(), a.doc.columns());
    if clear && (all || rows.is_some() || start.is_some() || end.is_some()) {
        return Err(invalid("--clear stands alone"));
    }
    if all && (rows.is_some() || start.is_some() || end.is_some()) {
        return Err(invalid("--all stands alone"));
    }
    a.selection = if clear {
        None
    } else {
        let (first_row, last_row) = match rows {
            Some(r) if !all => parse_rows(r, n)?,
            _ => (0, n - 1),
        };
        let (start, end) = (start.unwrap_or(0), end.unwrap_or(cols));
        if start >= end || end > cols {
            return Err(invalid(format!(
                "columns {start}..{end}: use a stretch inside 0..{cols} (end exclusive)"
            )));
        }
        Some(AlignSelection {
            first_row,
            last_row,
            start,
            end,
        })
    };
    Ok(with_selection(
        response_of(&a.doc, Some(id), None),
        a.selection,
        None,
    ))
}

/// `align-copy`: the selection as FASTA (in the response; with `out`, also in a file).
pub fn copy(
    ws: &mut Workspace,
    id: Option<AlignId>,
    ungapped: bool,
    out: Option<&Path>,
) -> Result<ViewerResponse, DispatchError> {
    let id = ws.resolve_alignment(id)?;
    let a = ws.alignment(id).expect("resolved");
    let sel = a
        .selection
        .ok_or_else(|| invalid("nothing is selected in the alignment (align-select)"))?;
    let text = selection_fasta(&a.doc, &sel, ungapped);
    if let Some(path) = out {
        write_text(path, &text)?;
    }
    Ok(with_selection(
        response_of(&a.doc, Some(id), out.map(|p| p.display().to_string())),
        Some(sel),
        Some(text),
    ))
}

/// A restriction site on one row of an alignment.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct RowSite {
    pub enzyme: String,
    /// The position in the row's source sequence of the base just after the top-strand
    /// cut.
    pub pos: usize,
}

/// The restriction sites of the enzymes `query` names (an `enzymes` query: names, or
/// `unique`, `unique and dual`…) on each row of `doc`, found in the stretch of the
/// sequence the row shows. A protein has none.
pub fn row_cut_sites(doc: &AlignmentDoc, query: &str) -> Vec<Vec<RowSite>> {
    if doc.params.molecule().is_protein() {
        return vec![Vec::new(); doc.rows.len()];
    }
    let parsed = seqforge_bio::parse_enzyme_query(query);
    doc.rows
        .iter()
        .map(|row| {
            let seq: Vec<u8> = row
                .aligned
                .bytes()
                .filter(|b| *b != seqforge_bio::ALIGN_GAP)
                .map(|b| b.to_ascii_uppercase())
                .collect();
            let names = seqforge_bio::resolve_query_names(&parsed, &seq, false);
            let refs: Vec<&str> = names.iter().map(String::as_str).collect();
            seqforge_bio::find_cut_sites(&seq, &refs, false)
                .into_iter()
                .map(|s| RowSite {
                    enzyme: s.enzyme,
                    pos: row.start + s.cut_pos,
                })
                .collect()
        })
        .collect()
}

/// Open the `.sfaln` file at `path` as an alignment tab; one already open is reused.
pub fn open_file(ws: &mut Workspace, path: &Path) -> Result<AlignId, DispatchError> {
    if let Some((id, _)) = ws
        .alignments
        .iter()
        .find(|(_, a)| a.path.as_deref() == Some(path))
    {
        let id = *id;
        ws.active_alignment = Some(id);
        return Ok(id);
    }
    let doc = AlignmentDoc::read(path).map_err(invalid)?;
    let id = ws.add_alignment(doc, Some(path.to_path_buf()));
    if let Some(a) = ws.alignment_mut(id) {
        a.dirty = false;
    }
    Ok(id)
}

/// `align-show`.
pub fn show(ws: &Workspace, id: Option<AlignId>) -> Result<ViewerResponse, DispatchError> {
    let id = ws.resolve_alignment(id)?;
    let a = ws.alignment(id).expect("resolved");
    Ok(with_selection(
        response_of(&a.doc, Some(id), None),
        a.selection,
        None,
    ))
}

/// `align-view`: change (or reset) how an open alignment is drawn.
pub fn view(
    ws: &mut Workspace,
    id: Option<AlignId>,
    set: &[String],
    reset: bool,
) -> Result<ViewerResponse, DispatchError> {
    let id = ws.resolve_alignment(id)?;
    let defaults = ws.alignment_defaults.clone();
    let a = ws.alignment_mut(id).expect("resolved");
    // Work on a copy so a bad setting changes nothing.
    let mut doc = a.doc.clone();
    if reset {
        doc.view = defaults.0;
        doc.consensus = defaults.1;
    }
    for pair in set {
        let (k, v) = pair
            .split_once('=')
            .ok_or_else(|| invalid(format!("{pair:?}: expected KEY=VALUE")))?;
        doc.set_option(k, v).map_err(invalid)?;
    }
    if doc != a.doc {
        a.doc = doc;
        a.dirty = true;
    }
    Ok(with_selection(
        response_of(&a.doc, Some(id), None),
        a.selection,
        None,
    ))
}

/// `align-save`: write an open alignment, and (for `.sfaln`) remember where.
pub fn save(
    ws: &mut Workspace,
    id: Option<AlignId>,
    out: &Path,
    format: &str,
) -> Result<ViewerResponse, DispatchError> {
    let format = format.trim().to_ascii_lowercase();
    if !matches!(format.as_str(), "fasta" | "clustal" | "sfaln" | "genbank") {
        return Err(invalid(format!(
            "unknown alignment format {format:?}: use `sfaln`, `fasta`, `clustal` or (one sequence) `genbank`"
        )));
    }
    let id = ws.resolve_alignment(id)?;
    let a = ws.alignment_mut(id).expect("resolved");
    write(&a.doc, out, &format)?;
    if effective_format(out, &format) == "sfaln" {
        a.path = Some(out.to_path_buf());
        a.dirty = false;
    } else if a.doc.rows.len() == 1 {
        // A single sequence (an opened read) saved as a sequence file is saved.
        a.dirty = false;
    }
    Ok(response_of(
        &a.doc,
        Some(id),
        Some(out.display().to_string()),
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Topology, ViewerRequest};

    const BASE: &str = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";

    fn run_req(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn align_req(inputs: &[&str], out: Option<PathBuf>) -> ViewerRequest {
        align_with(inputs, out, |_| {})
    }

    /// An `align` request with every option off, then `tweak`ed.
    fn align_with(
        inputs: &[&str],
        out: Option<PathBuf>,
        tweak: impl FnOnce(&mut AlignOpts),
    ) -> ViewerRequest {
        let mut o = AlignOpts {
            inputs: inputs.iter().map(|s| (*s).to_string()).collect(),
            out,
            format: "fasta".into(),
            ..AlignOpts::default()
        };
        tweak(&mut o);
        ViewerRequest::Align {
            inputs: o.inputs,
            out: o.out,
            format: o.format,
            penalize_end_gaps: o.penalize_end_gaps,
            kind: o.kind,
            mode: o.mode,
            reference: o.reference,
            match_score: o.match_score,
            mismatch: o.mismatch,
            gap_open: o.gap_open,
            gap_extend: o.gap_extend,
            refine: o.refine,
            matrix: o.matrix,
            consensus_threshold: o.consensus_threshold,
            consensus_n: o.consensus_n,
            consensus_out: o.consensus_out,
            open: o.open,
            name: o.name,
            topology: o.topology,
        }
    }

    fn temp_dir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("seqforge-align-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn two_buffers(ws: &mut Workspace) {
        let mut changed = BASE.to_string();
        changed.replace_range(10..12, "TT");
        ws.new_buffer("one".into(), BASE.as_bytes().to_vec(), Topology::Linear);
        ws.new_buffer("two".into(), changed.into_bytes(), Topology::Linear);
    }

    /// Two open documents aligned and opened; the first carries a feature and a primer.
    fn annotated_alignment(ws: &mut Workspace) -> AlignId {
        use seqforge_core::{Feature, Location, Span};
        two_buffers(ws);
        let bid = ws.views.values().map(|v| v.buffer_id).min_by_key(|b| b.0).unwrap();
        let ann = ws.buffers.annotations_mut(bid).unwrap();
        ann.add(Feature {
            id: Default::default(),
            location: Location::from_span(Span::new(3, 10)),
            raw_kind: "CDS".into(),
            label: "gene1".into(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        });
        let ViewerResponse::Alignment { id: Some(id), .. } = run_req(
            ws,
            align_with(&[], None, |o| o.open = true),
        )
        .unwrap() else {
            panic!("expected an open alignment")
        };
        id
    }

    fn select_req(id: AlignId, rows: Option<&str>, start: Option<usize>, end: Option<usize>) -> ViewerRequest {
        ViewerRequest::AlignSelect {
            id: Some(id),
            rows: rows.map(str::to_string),
            start,
            end,
            all: false,
            clear: false,
        }
    }

    #[test]
    fn an_alignment_keeps_the_features_of_its_sources() {
        let mut ws = Workspace::default();
        let id = annotated_alignment(&mut ws);
        let doc = &ws.alignment(id).unwrap().doc;
        let f = &doc.rows[0].features;
        assert_eq!(f.len(), 1);
        assert_eq!((f[0].name.as_str(), f[0].kind.as_str(), f[0].start, f[0].end, f[0].strand), ("gene1", "CDS", 3, 13, 1));
        assert!(doc.rows[1].features.is_empty() && doc.rows[0].primers.is_empty());
        // Off by default, and a view setting each.
        assert!(!doc.view.show_features && !doc.view.show_primers && !doc.view.show_enzymes);
        let on = ViewerRequest::AlignView {
            id: Some(id),
            set: vec!["features=true".into(), "enzymes=on".into(), "enzyme-set=EcoRI BamHI".into()],
            reset: false,
        };
        let ViewerResponse::Alignment { view, .. } = run_req(&mut ws, on).unwrap() else { panic!() };
        assert!(view.contains(&"features=true".to_string()) && view.contains(&"enzyme-set=EcoRI BamHI".to_string()));
        let bad = ViewerRequest::AlignView {
            id: Some(id),
            set: vec!["enzyme-set=".into()],
            reset: false,
        };
        assert!(run_req(&mut ws, bad).is_err());
        // The row's stretch maps to columns.
        let row = &ws.alignment(id).unwrap().doc.rows[0];
        let (a, b) = row.columns_of(3, 13).unwrap();
        assert!(b >= a + 9, "ten bases span at least ten columns");
    }

    #[test]
    fn restriction_sites_are_found_per_row() {
        let mut ws = Workspace::default();
        let id = annotated_alignment(&mut ws);
        let doc = &ws.alignment(id).unwrap().doc;
        // BASE holds GGATCC (BamHI) and AAGCTT (HindIII).
        let sites = row_cut_sites(doc, "BamHI HindIII");
        assert_eq!(sites.len(), 2);
        let names: Vec<&str> = sites[0].iter().map(|s| s.enzyme.as_str()).collect();
        assert!(names.contains(&"BamHI") && names.contains(&"HindIII"), "{names:?}");
        let bam = sites[0].iter().find(|s| s.enzyme == "BamHI").unwrap();
        assert_eq!(bam.pos, BASE.find("GGATCC").unwrap() + 1, "BamHI cuts after the first G");
        assert!(row_cut_sites(doc, "none").iter().all(Vec::is_empty));
    }

    #[test]
    fn selecting_and_copying_part_of_an_alignment() {
        let mut ws = Workspace::default();
        let id = annotated_alignment(&mut ws);
        let ViewerResponse::Alignment { selection, .. } =
            run_req(&mut ws, select_req(id, Some("1-2"), Some(2), Some(8))).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            selection,
            Some(AlignSelection { first_row: 0, last_row: 1, start: 2, end: 8 })
        );
        let copy = ViewerRequest::AlignCopy { id: Some(id), ungapped: false, out: None };
        let ViewerResponse::Alignment { selected_text: Some(text), .. } = run_req(&mut ws, copy).unwrap() else {
            panic!()
        };
        let lines: Vec<&str> = text.lines().collect();
        assert_eq!(lines.len(), 4);
        assert_eq!(lines[1], &BASE[2..8], "the selected columns of the first row");
        assert!(lines[0].starts_with('>'));
        // One row, whole width; a single row number works.
        let ViewerResponse::Alignment { selection, .. } =
            run_req(&mut ws, select_req(id, Some("2"), None, None)).unwrap()
        else {
            panic!()
        };
        let s = selection.unwrap();
        assert_eq!((s.first_row, s.last_row, s.start), (1, 1, 0));
        assert_eq!(s.end, ws.alignment(id).unwrap().doc.columns());
        // The selection shows in `align-show` and goes with `--clear`.
        let ViewerResponse::Alignment { selection, .. } =
            run_req(&mut ws, ViewerRequest::AlignShow { id: Some(id) }).unwrap()
        else {
            panic!()
        };
        assert_eq!(selection, Some(s));
        let clear = ViewerRequest::AlignSelect { id: Some(id), rows: None, start: None, end: None, all: false, clear: true };
        let ViewerResponse::Alignment { selection, .. } = run_req(&mut ws, clear).unwrap() else { panic!() };
        assert_eq!(selection, None);
        // Nothing selected: nothing to copy.
        let copy = ViewerRequest::AlignCopy { id: Some(id), ungapped: false, out: None };
        assert!(run_req(&mut ws, copy).is_err());
    }

    #[test]
    fn bad_selections_say_why() {
        let mut ws = Workspace::default();
        let id = annotated_alignment(&mut ws);
        let cols = ws.alignment(id).unwrap().doc.columns();
        for bad in [
            select_req(id, Some("0"), None, None),
            select_req(id, Some("3"), None, None),
            select_req(id, Some("2-1"), None, None),
            select_req(id, Some("x"), None, None),
            select_req(id, None, Some(5), Some(5)),
            select_req(id, None, None, Some(cols + 1)),
        ] {
            assert!(run_req(&mut ws, bad).is_err());
        }
        let both = ViewerRequest::AlignSelect {
            id: Some(id),
            rows: Some("1".into()),
            start: None,
            end: None,
            all: true,
            clear: false,
        };
        assert!(run_req(&mut ws, both).is_err(), "--all stands alone");
    }

    #[test]
    fn with_no_inputs_the_open_documents_are_aligned() {
        let mut ws = Workspace::default();
        two_buffers(&mut ws);
        let ViewerResponse::Alignment {
            names,
            rows,
            columns,
            conserved,
            identity,
            similarity,
            alignment_kind,
            ..
        } = run_req(&mut ws, align_req(&[], None)).unwrap()
        else {
            panic!()
        };
        assert_eq!(names, ["one", "two"]);
        assert_eq!(rows.len(), 2);
        assert_eq!(columns, BASE.len());
        assert!(conserved < columns && identity < 1.0 && identity > 0.9);
        assert!(similarity >= identity, "similarity counts identity too");
        assert_eq!(alignment_kind, "msa");
    }

    #[test]
    fn a_multi_record_fasta_and_a_buffer_align_together_and_the_result_is_written() {
        let dir = temp_dir("mix");
        let fa = dir.join("variants.fasta");
        std::fs::write(&fa, format!(">v1 first\n{BASE}\n>v2\n{}\n", &BASE[4..])).unwrap();
        let mut ws = Workspace::default();
        let vid = ws.new_buffer("live".into(), BASE.as_bytes().to_vec(), Topology::Linear);
        let bid = ws.view(vid).unwrap().buffer_id;
        let out = dir.join("out.aln");
        let ViewerResponse::Alignment { names, written, .. } = run_req(
            &mut ws,
            align_with(
                &[&fa.display().to_string(), &format!("buffer:{}", bid.0)],
                Some(out.clone()),
                |o| o.format = "clustal".into(),
            ),
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(names, ["v1", "v2", "live"]);
        assert_eq!(written.as_deref(), Some(out.display().to_string().as_str()));
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with("CLUSTAL") && text.contains("v2") && text.contains("live"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn random_dna(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(7919).wrapping_add(1);
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    /// Two circular plasmids written from different places on opposite strands line up end to end
    /// once the second is turned; the counts say how many columns are identical out of how many.
    #[test]
    fn circular_plasmids_are_turned_to_start_together_and_the_counts_are_reported() {
        let a = random_dna(5, 1200);
        let mut b = a.clone();
        b[700] = if b[700] == b'A' { b'C' } else { b'A' };
        let b = revcomp(&seqforge_bio::rotate_right(&b, 400));
        let mut ws = Workspace::default();
        ws.new_buffer("a".into(), a.clone(), Topology::Circular);
        ws.new_buffer("b".into(), b, Topology::Circular);
        let ViewerResponse::Alignment { rows, identical, similar, total, id, .. } = run_req(
            &mut ws,
            align_with(&[], None, |o| {
                o.kind = Some("pairwise".into());
                o.open = true;
            }),
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(rows[0].len(), 1200, "end to end, no gaps: {}", rows[1]);
        assert_eq!((identical[0][1], total[0][1]), (1199, 1200), "one changed base");
        assert!(similar[0][1] >= identical[0][1]);
        let doc = &ws.alignment(id.unwrap()).unwrap().doc;
        assert_eq!(doc.notes.len(), 1);
        assert!(doc.notes[0].contains("reverse-complemented and rotated"), "{}", doc.notes[0]);

        // The same two as linear sequences are not turned (nothing is assumed about them).
        let mut lin = Workspace::default();
        lin.new_buffer("a".into(), a.clone(), Topology::Linear);
        lin.new_buffer("b".into(), revcomp(&seqforge_bio::rotate_right(&a, 400)), Topology::Linear);
        let ViewerResponse::Alignment { identical, total, .. } =
            run_req(&mut lin, align_with(&[], None, |o| o.kind = Some("pairwise".into()))).unwrap()
        else {
            panic!()
        };
        assert!(identical[0][1] * 2 < total[0][1], "unturned, they do not line up");
    }

    /// What is circular is the request's word over the file's: a contig FASTA (linear by its file)
    /// declared circular lines up with its plasmid end to end, whichever is listed first, and a
    /// plasmid declared linear is not turned.
    #[test]
    fn topology_overrides_decide_what_is_turned() {
        let a = random_dna(9, 1500);
        let mut b = a.clone();
        b[900] = if b[900] == b'A' { b'C' } else { b'A' };
        let b = revcomp(&seqforge_bio::rotate_right(&b, 333));
        let counts = |files: [(&str, &[u8], Topology); 2], topo: &[&str]| {
            let mut ws = Workspace::default();
            for (n, s, t) in files {
                ws.new_buffer(n.into(), s.to_vec(), t);
            }
            let topo: Vec<String> = topo.iter().map(|t| t.to_string()).collect();
            let ViewerResponse::Alignment { identical, total, .. } = run_req(
                &mut ws,
                align_with(&[], None, |o| {
                    o.kind = Some("pairwise".into());
                    o.topology = topo;
                }),
            )
            .unwrap() else {
                panic!()
            };
            (identical[0][1], total[0][1])
        };
        let plasmid: (&str, &[u8], Topology) = ("plasmid", &a, Topology::Circular);
        let contig: (&str, &[u8], Topology) = ("contig", &b, Topology::Linear);
        // As the files say: the contig is linear, so nothing is turned and they do not line up.
        let (same, all) = counts([plasmid, contig], &[]);
        assert!(same * 2 < all, "{same}/{all}");
        // Declared circular, in either order.
        assert_eq!(counts([plasmid, contig], &["contig=circular"]), (1499, 1500));
        assert_eq!(counts([contig, plasmid], &["contig=circular"]), (1499, 1500));
        // A plasmid declared linear is compared as written.
        let both = ("contig", &b[..], Topology::Circular);
        let (same, all) = counts([plasmid, both], &["plasmid=linear"]);
        assert!(same * 2 < all, "{same}/{all}");
        // Bad overrides say why.
        let mut ws = Workspace::default();
        ws.new_buffer("a".into(), a.clone(), Topology::Linear);
        ws.new_buffer("b".into(), a.clone(), Topology::Linear);
        for bad in ["a", "a=round", "zzz=circular"] {
            let r = run_req(&mut ws, align_with(&[], None, |o| o.topology = vec![bad.to_string()]));
            assert!(r.is_err(), "{bad}");
        }
    }

    /// A contig of a plasmid with a stretch deleted, written from elsewhere on the other strand, lines
    /// up with the plasmid with that one stretch as a single gap: the two halves either side of the
    /// deletion vote for different rotations and the one that lines the whole of it up is used.
    #[test]
    fn a_contig_with_a_deletion_aligns_as_one_gap() {
        let plasmid = random_dna(21, 3000);
        let mut cut = plasmid[..400].to_vec();
        cut.extend_from_slice(&plasmid[1000..]);
        let contig = revcomp(&seqforge_bio::rotate_right(&cut, 1700));
        let mut ws = Workspace::default();
        ws.new_buffer("plasmid".into(), plasmid.clone(), Topology::Circular);
        ws.new_buffer("contig".into(), contig, Topology::Circular);
        for kind in ["pairwise", "reference"] {
            let ViewerResponse::Alignment { rows, id, .. } = run_req(
                &mut ws,
                align_with(&[], None, |o| {
                    o.kind = Some(kind.into());
                    o.open = true;
                }),
            )
            .unwrap() else {
                panic!()
            };
            let (a, b) = (&rows[0], &rows[1]);
            let runs = |r: &str| r.split(|c| c != '-').filter(|g| !g.is_empty()).map(str::len).collect::<Vec<_>>();
            assert_eq!(runs(b), [600], "{kind}: one gap of the deleted bases in the contig: {:?}", runs(b));
            assert!(runs(a).is_empty(), "{kind}: none in the plasmid: {:?}", runs(a));
            assert_eq!(a.len(), 3000);
            let _ = id;
        }
    }

    /// A short sequence across the origin of a circular reference is one piece on the reference
    /// carried on past its end, and the reference's feature there is drawn again.
    #[test]
    fn a_circular_reference_lets_a_sequence_run_across_its_origin() {
        let plasmid = random_dna(6, 800);
        let read: Vec<u8> = [&plasmid[770..], &plasmid[..30]].concat();
        let mut ws = Workspace::default();
        ws.new_buffer("plasmid".into(), plasmid.clone(), Topology::Circular);
        ws.new_buffer("read".into(), read.clone(), Topology::Linear);
        let ViewerResponse::Alignment { rows, spans, identical, total, id, .. } = run_req(
            &mut ws,
            align_with(&[], None, |o| {
                o.kind = Some("reference".into());
                o.reference = Some("plasmid".into());
                o.open = true;
            }),
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(spans[0], (0, 830), "the reference carries on 30 bases past its end");
        assert_eq!(spans[1], (0, 60), "the whole read is aligned");
        assert_eq!(rows[1].replace('-', "").as_bytes(), read.as_slice());
        assert_eq!((identical[1][0], total[1][0]), (60, 60));
        assert_eq!(id.map(|i| ws.alignment(i).unwrap().doc.rows[0].length), Some(800));
    }

    /// An `.ab1` file is a sequence the aligner can read, and its trace stays on its row.
    #[test]
    fn a_trace_file_aligns_with_its_chromatogram_kept() {
        let dir = temp_dir("ab1in");
        let bases = random_dna(8, 150);
        let path = dir.join("read.ab1");
        std::fs::write(&path, seqforge_bio::synthetic_ab1(&bases, &vec![35u8; bases.len()], "read")).unwrap();
        let mut ws = Workspace::default();
        ws.new_buffer("ref".into(), bases.clone(), Topology::Linear);
        let ViewerResponse::Alignment { names, id, .. } = run_req(
            &mut ws,
            align_with(&[&path.display().to_string(), "buffer:1"], None, |o| {
                o.kind = Some("pairwise".into());
                o.open = true;
            }),
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(names, ["read", "ref"]);
        let doc = &ws.alignment(id.unwrap()).unwrap().doc;
        assert!(doc.rows[0].trace.is_some() && doc.rows[1].trace.is_none());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn duplicate_names_are_told_apart_and_bad_requests_say_why() {
        let mut ws = Workspace::default();
        ws.new_buffer("same".into(), BASE.as_bytes().to_vec(), Topology::Linear);
        ws.new_buffer("same".into(), BASE.as_bytes().to_vec(), Topology::Linear);
        let ViewerResponse::Alignment { names, .. } =
            run_req(&mut ws, align_req(&[], None)).unwrap()
        else {
            panic!()
        };
        assert_eq!(names, ["same", "same (2)"]);

        let mut one = Workspace::default();
        one.new_buffer("solo".into(), BASE.as_bytes().to_vec(), Topology::Linear);
        assert!(
            run_req(&mut one, align_req(&[], None)).is_err(),
            "one sequence"
        );
        assert!(run_req(&mut one, align_req(&["buffer:999", "buffer:1000"], None)).is_err());
        assert!(run_req(&mut one, align_req(&["no/such/file.fasta"], None)).is_err());
        let bad = align_with(&[], None, |o| o.format = "phylip".into());
        assert!(
            run_req(&mut ws, bad)
                .unwrap_err()
                .to_string()
                .contains("format")
        );
        for (tweak, word) in [
            (
                Box::new(|o: &mut AlignOpts| o.kind = Some("star".into()))
                    as Box<dyn FnOnce(&mut AlignOpts)>,
                "kind",
            ),
            (
                Box::new(|o: &mut AlignOpts| o.mode = Some("semi".into())),
                "mode",
            ),
            (
                Box::new(|o: &mut AlignOpts| o.match_score = Some(0)),
                "match",
            ),
            (
                Box::new(|o: &mut AlignOpts| o.gap_open = Some(3)),
                "gap-open",
            ),
            (
                Box::new(|o: &mut AlignOpts| o.reference = Some("nobody".into())),
                "reference",
            ),
            (
                Box::new(|o: &mut AlignOpts| o.consensus_threshold = Some(1.5)),
                "threshold",
            ),
        ] {
            let e = run_req(&mut ws, align_with(&[], None, tweak)).unwrap_err();
            assert!(e.to_string().contains(word), "{word}: {e}");
        }
    }

    #[test]
    fn pairwise_local_and_reference_kinds_come_back_with_their_shape() {
        let core = "GGATCCGATTACAGGCATGCAAGCTTGCGGCCGC";
        let mut ws = Workspace::default();
        ws.new_buffer(
            "x".into(),
            format!("TTTTTTTT{core}CCCC").into_bytes(),
            Topology::Linear,
        );
        ws.new_buffer(
            "y".into(),
            format!("AAAAAAAAAA{core}GGGGG").into_bytes(),
            Topology::Linear,
        );
        let ViewerResponse::Alignment {
            rows,
            spans,
            alignment_kind,
            algorithm,
            ..
        } = run_req(
            &mut ws,
            align_with(&[], None, |o| {
                o.kind = Some("pairwise".into());
                o.mode = Some("local".into());
            }),
        )
        .unwrap()
        else {
            panic!()
        };
        assert_eq!(alignment_kind, "pairwise");
        assert_eq!(algorithm, "local pairwise");
        assert_eq!(rows[0], core);
        assert_eq!(spans[0], (8, 8 + core.len()));
        assert_eq!(spans[1], (10, 10 + core.len()));

        // `--reference` alone implies the reference kind; name or number picks it.
        two_buffers(&mut ws);
        let ViewerResponse::Alignment {
            alignment_kind,
            reference,
            ..
        } = run_req(
            &mut ws,
            align_with(&[], None, |o| o.reference = Some("one".into())),
        )
        .unwrap()
        else {
            panic!()
        };
        assert_eq!(alignment_kind, "reference");
        assert_eq!(reference, Some(2), "`one` is the third open document");
        let ViewerResponse::Alignment { reference, .. } = run_req(
            &mut ws,
            align_with(&[], None, |o| o.reference = Some("2".into())),
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!(reference, Some(1));
    }

    #[test]
    fn a_reference_can_be_named_by_the_file_it_came_from() {
        let dir = temp_dir("ref-file");
        let fa = dir.join("plasmid.fasta");
        std::fs::write(
            &fa,
            format!(
                ">p1 first record
{BASE}
"
            ),
        )
        .unwrap();
        let other = dir.join("reads.fasta");
        std::fs::write(
            &other,
            format!(
                ">r1
{}
>r2
{}
",
                &BASE[3..],
                &BASE[..50]
            ),
        )
        .unwrap();
        let mut ws = Workspace::default();
        let ViewerResponse::Alignment {
            names, reference, ..
        } = run_req(
            &mut ws,
            align_with(
                &[&other.display().to_string(), &fa.display().to_string()],
                None,
                |o| o.reference = Some("plasmid.fasta".into()),
            ),
        )
        .unwrap()
        else {
            panic!()
        };
        assert_eq!(names, ["r1", "r2", "p1"]);
        assert_eq!(
            reference,
            Some(2),
            "the file's own record, not a record name"
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn an_opened_alignment_can_be_shown_restyled_saved_and_reopened() {
        let dir = temp_dir("doc");
        let mut ws = Workspace::default();
        two_buffers(&mut ws);
        let exec = execute(
            &mut ws,
            &mut NullHost::default(),
            &Bio,
            align_with(&[], None, |o| {
                o.open = true;
                o.name = Some("pair".into());
            }),
        )
        .unwrap();
        let id = exec.opened_alignments[0];
        assert_eq!(ws.active_alignment, Some(id));
        assert!(ws.alignment(id).unwrap().dirty, "unsaved until written");

        // Restyle: a bad setting changes nothing, a good one sticks and is reported.
        let bad = ViewerRequest::AlignView {
            id: None,
            set: vec!["columns-per-line=5".into()],
            reset: false,
        };
        assert!(run_req(&mut ws, bad).is_err());
        let good = ViewerRequest::AlignView {
            id: None,
            set: vec![
                "columns-per-line=80".into(),
                "dots=true".into(),
                "match-symbol=space".into(),
                "consensus-threshold=0.7".into(),
            ],
            reset: false,
        };
        let ViewerResponse::Alignment { view, .. } = run_req(&mut ws, good).unwrap() else {
            panic!()
        };
        assert!(view.contains(&"columns-per-line=80".to_string()));
        assert!(view.contains(&"match-symbol=space".to_string()));
        assert!(view.contains(&"consensus-threshold=0.7".to_string()));
        let doc = &ws.alignment(id).unwrap().doc;
        assert!(doc.view.dots_for_matches && doc.view.match_symbol == ' ');

        // Save as .sfaln, close, reopen: everything is as it was.
        let path = dir.join("pair.sfaln");
        run_req(
            &mut ws,
            ViewerRequest::AlignSave {
                id: Some(id),
                out: path.clone(),
                format: "sfaln".into(),
            },
        )
        .unwrap();
        assert!(!ws.alignment(id).unwrap().dirty);
        let saved = ws.alignment(id).unwrap().doc.clone();
        run_req(&mut ws, ViewerRequest::AlignClose { id: Some(id) }).unwrap();
        assert!(ws.alignments.is_empty());
        let reopened = open_file(&mut ws, &path).unwrap();
        assert_eq!(ws.alignment(reopened).unwrap().doc, saved);
        // Opening it again does not make a second tab.
        assert_eq!(open_file(&mut ws, &path).unwrap(), reopened);

        // Reset restores the defaults.
        run_req(
            &mut ws,
            ViewerRequest::AlignView {
                id: None,
                set: vec![],
                reset: true,
            },
        )
        .unwrap();
        let doc = &ws.alignment(reopened).unwrap().doc;
        assert_eq!(doc.view, seqforge_bio::AlnView::default());
        assert_eq!(doc.consensus, ConsensusOpts::default());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_consensus_becomes_a_document_or_a_fasta_file() {
        let dir = temp_dir("cons");
        let mut ws = Workspace::default();
        two_buffers(&mut ws);
        run_req(&mut ws, align_with(&[], None, |o| o.open = true)).unwrap();
        let before = ws.views.len();
        let exec = execute(
            &mut ws,
            &mut NullHost::default(),
            &Bio,
            ViewerRequest::AlignConsensus {
                id: None,
                name: Some("cons".into()),
                out: None,
            },
        )
        .unwrap();
        assert_eq!(exec.opened.len(), 1);
        assert_eq!(ws.views.len(), before + 1);
        let out = dir.join("c.fasta");
        run_req(
            &mut ws,
            ViewerRequest::AlignConsensus {
                id: None,
                name: None,
                out: Some(out.clone()),
            },
        )
        .unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with('>') && text.contains("consensus"));
        // No alignment open → a clear error.
        let mut empty = Workspace::default();
        assert!(run_req(&mut empty, ViewerRequest::AlignShow { id: None }).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn sfaln_output_from_the_align_verb_reopens() {
        let dir = temp_dir("sfaln");
        let mut ws = Workspace::default();
        two_buffers(&mut ws);
        let out = dir.join("x.sfaln");
        run_req(&mut ws, align_req(&[], Some(out.clone()))).unwrap();
        let doc = AlignmentDoc::read(&out).unwrap();
        assert_eq!(doc.rows.len(), 2);
        assert_eq!(doc.kind, AlignKind::Msa);
        let _ = std::fs::remove_dir_all(&dir);
    }

    const PROT: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV";

    fn protein_pair(ws: &mut Workspace) {
        let mut b = PROT.to_string();
        b.replace_range(10..12, "WW");
        ws.new_buffer_as(
            "p1".into(),
            PROT.as_bytes().to_vec(),
            Topology::Linear,
            Molecule::Protein,
        );
        ws.new_buffer_as(
            "p2".into(),
            b.into_bytes(),
            Topology::Linear,
            Molecule::Protein,
        );
    }

    #[test]
    fn proteins_are_aligned_by_a_matrix_with_its_own_defaults() {
        let mut ws = Workspace::default();
        protein_pair(&mut ws);
        let exec = execute(
            &mut ws,
            &mut NullHost::default(),
            &Bio,
            align_with(&[], None, |o| o.open = true),
        )
        .unwrap();
        let ViewerResponse::Alignment {
            identity,
            similarity,
            columns,
            ..
        } = exec.response
        else {
            panic!()
        };
        assert_eq!(columns, PROT.len(), "no gaps: only substitutions");
        assert!(identity < 1.0 && similarity >= identity && identity > 0.9);
        let id = exec.opened_alignments[0];
        let doc = &ws.alignment(id).unwrap().doc;
        assert_eq!(doc.params.matrix, seqforge_bio::SubMatrix::Blosum62);
        assert_eq!((doc.params.gap_open, doc.params.gap_extend), (-10, -1));
        // PAM250 on request; a nucleotide matrix, or --match, is refused for a protein.
        let pam = run_req(
            &mut ws,
            align_with(&[], None, |o| o.matrix = Some("pam250".into())),
        );
        assert!(pam.is_ok());
        for tweak in [
            Box::new(|o: &mut AlignOpts| o.matrix = Some("nucleotide".into()))
                as Box<dyn FnOnce(&mut AlignOpts)>,
            Box::new(|o: &mut AlignOpts| o.match_score = Some(5)),
            Box::new(|o: &mut AlignOpts| o.matrix = Some("gonnet".into())),
        ] {
            assert!(run_req(&mut ws, align_with(&[], None, tweak)).is_err());
        }
        // The consensus of a protein alignment is a protein document.
        let exec = execute(
            &mut ws,
            &mut NullHost::default(),
            &Bio,
            ViewerRequest::AlignConsensus {
                id: Some(id),
                name: None,
                out: None,
            },
        )
        .unwrap();
        let view = ws.view(exec.opened[0]).unwrap();
        let arc = ws.buffers.get(view.buffer_id).unwrap();
        let buf = arc.read().unwrap();
        assert_eq!(buf.molecule, Molecule::Protein);
        assert_eq!(buf.text.len(), PROT.len());
    }

    #[test]
    fn dna_and_protein_do_not_mix_and_nucleotide_matrices_stay_for_dna() {
        let mut ws = Workspace::default();
        ws.new_buffer("d".into(), BASE.as_bytes().to_vec(), Topology::Linear);
        ws.new_buffer_as(
            "p".into(),
            PROT.as_bytes().to_vec(),
            Topology::Linear,
            Molecule::Protein,
        );
        let e = run_req(&mut ws, align_req(&[], None))
            .unwrap_err()
            .to_string();
        assert!(e.contains("DNA and protein"), "{e}");
        let mut dna = Workspace::default();
        two_buffers(&mut dna);
        let e = run_req(
            &mut dna,
            align_with(&[], None, |o| o.matrix = Some("blosum62".into())),
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("scores protein"), "{e}");
    }

    #[test]
    fn protein_files_are_recognised_and_align_together() {
        let dir = temp_dir("prot-files");
        let fa = dir.join("two.faa");
        std::fs::write(
            &fa,
            format!(
                ">a
{PROT}
>b
{}
",
                &PROT[3..]
            ),
        )
        .unwrap();
        let mut ws = Workspace::default();
        let ViewerResponse::Alignment {
            names,
            alignment_kind,
            ..
        } = run_req(&mut ws, align_req(&[&fa.display().to_string()], None)).unwrap()
        else {
            panic!()
        };
        assert_eq!(
            (names.as_slice(), alignment_kind.as_str()),
            (["a".to_string(), "b".to_string()].as_slice(), "msa")
        );
        let _ = std::fs::remove_dir_all(&dir);
    }
}
