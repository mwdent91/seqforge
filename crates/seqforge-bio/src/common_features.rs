//! The common-features library and the detector that matches it against a
//! sequence.
//!
//! ## The library
//!
//! A flat CSV with the columns `name, sequence, translation, kind, note`
//! (`data/common_features.csv`, embedded at build time). `kind` is a GenBank
//! feature key (`CDS`, `promoter`, `terminator`, …) and is the string stored on
//! a feature when a hit is added to a document. `translation` is filled for
//! protein-coding entries (every `CDS`, plus coding tags and peptides) and empty
//! for everything else; a trailing `*` records that the stored sequence ends in
//! a stop codon.
//!
//! ## Matching
//!
//! - **Coding entries** match on the *protein*: the translation is searched in
//!   all six frames, so synonymous codon changes and different codon usage do
//!   not matter. Proteins of 20+ residues tolerate substitutions up to
//!   `1 - min_protein_identity` (natural alleles, point mutants); shorter ones
//!   must match exactly. The first residue is free on proteins over 10 residues
//!   (an alternative or altered start codon in the document).
//! - **Everything else** is matched on nucleotides, both strands, allowing
//!   substitutions up to `1 - min_identity` of the length (exact below 20 bp).
//!   A k-mer index of the document turns that into seed-and-verify, so the cost
//!   is dominated by the library size, not the document size.
//!
//! Both are circular-aware: a hit may wrap the origin, and is then a wrapping
//! [`Span`].

use std::collections::HashSet;
use std::sync::OnceLock;

use seqforge_core::{Span, Strand};

use crate::dna::reverse_complement;
use crate::translate::translate;

/// The embedded default library.
const BUILTIN_CSV: &str = include_str!("../data/common_features.csv");

/// GenBank feature keys the library knows about (a closed list only for the
/// pickers; [`normalize_kind`] also accepts other well-formed keys so the set
/// can grow without a code change).
pub const KINDS: &[&str] = &[
    "CDS",
    "promoter",
    "terminator",
    "rep_origin",
    "enhancer",
    "polyA_signal",
    "RBS",
    "intron",
    "LTR",
    "protein_bind",
    "primer_bind",
    "misc_recomb",
    "misc_feature",
    "sig_peptide",
    "repeat_region",
    "oriT",
    "gene",
    "ncRNA",
];

/// Shortest sequence the library will accept.
pub const MIN_SEQUENCE_LEN: usize = 8;
/// Shortest protein worth matching on (residues, stop excluded).
const MIN_PROTEIN_LEN: usize = 4;
/// Seed length for the nucleotide index.
const SEED: usize = 8;
/// Seed length (residues) for the protein index.
const PROT_SEED: usize = 5;
/// Below this many bases/residues a match must be exact.
const EXACT_BELOW: usize = 20;
/// A protein at least this long may differ from the library at residue 1.
const LENIENT_START_OVER: usize = 10;

// ── Library ───────────────────────────────────────────────────────────────────

/// One library entry.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommonFeature {
    /// One or two words; becomes the feature's label.
    pub name: String,
    /// Uppercase `ACGTN`, 5'→3' on the library's strand.
    pub sequence: String,
    /// Protein for a coding entry (`*` = stop), empty otherwise.
    pub translation: String,
    /// GenBank feature key.
    pub kind: String,
    /// One-sentence description.
    pub note: String,
}

impl CommonFeature {
    /// Whether detection uses the protein rather than the nucleotides.
    pub fn is_coding(&self) -> bool {
        !self.translation.is_empty()
    }
}

/// The shipped library. Parsed once.
pub fn builtin_features() -> &'static [CommonFeature] {
    static DB: OnceLock<Vec<CommonFeature>> = OnceLock::new();
    DB.get_or_init(|| {
        let (features, warnings) = parse_csv_features(BUILTIN_CSV);
        debug_assert!(warnings.is_empty(), "builtin library: {warnings:?}");
        features
    })
}

/// Parse a library CSV. Bad rows are skipped and reported rather than failing
/// the whole file, so one hand-edit typo never hides the rest of the library.
pub fn parse_csv_features(text: &str) -> (Vec<CommonFeature>, Vec<String>) {
    let mut warnings = Vec::new();
    let rows = match parse_csv(text) {
        Ok(r) => r,
        Err(e) => return (Vec::new(), vec![e]),
    };
    let mut it = rows.into_iter();
    let Some(header) = it.next() else {
        return (Vec::new(), Vec::new());
    };
    let col = |name: &str| {
        header
            .iter()
            .position(|h| h.trim().eq_ignore_ascii_case(name))
    };
    let (Some(c_name), Some(c_seq), Some(c_kind)) = (col("name"), col("sequence"), col("kind"))
    else {
        return (
            Vec::new(),
            vec!["header must include name, sequence and kind columns".to_string()],
        );
    };
    let c_tr = col("translation");
    let c_note = col("note");

    let mut out = Vec::new();
    for (i, row) in it.enumerate() {
        let line = i + 2;
        if row.iter().all(|c| c.trim().is_empty()) {
            continue;
        }
        let get = |c: usize| row.get(c).map(|s| s.trim().to_string()).unwrap_or_default();
        let name = get(c_name);
        let sequence = match clean_sequence(&get(c_seq)) {
            Ok(s) => s,
            Err(e) => {
                warnings.push(format!("row {line} ({name}): {e}"));
                continue;
            }
        };
        if name.is_empty() {
            warnings.push(format!("row {line}: missing name"));
            continue;
        }
        let kind = match normalize_kind(&get(c_kind)) {
            Ok(k) => k,
            Err(e) => {
                warnings.push(format!("row {line} ({name}): {e}"));
                continue;
            }
        };
        out.push(CommonFeature {
            name,
            sequence,
            translation: c_tr.map(get).unwrap_or_default().to_ascii_uppercase(),
            kind,
            note: c_note.map(get).unwrap_or_default(),
        });
    }
    (out, warnings)
}

/// Serialize entries in the library's column order.
pub fn to_csv(features: &[CommonFeature]) -> String {
    let mut out = String::from("name,sequence,translation,kind,note\n");
    for f in features {
        let cells = [&f.name, &f.sequence, &f.translation, &f.kind, &f.note];
        let line: Vec<String> = cells.iter().map(|c| csv_cell(c)).collect();
        out.push_str(&line.join(","));
        out.push('\n');
    }
    out
}

pub fn csv_cell(s: &str) -> String {
    if s.contains([',', '"', '\n', '\r']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// Minimal RFC 4180 reader: quoted cells, doubled quotes, newlines inside quotes.
pub fn parse_csv(text: &str) -> Result<Vec<Vec<String>>, String> {
    let text = text.strip_prefix('\u{feff}').unwrap_or(text);
    let mut rows = Vec::new();
    let mut row: Vec<String> = Vec::new();
    let mut cell = String::new();
    let mut in_quotes = false;
    let mut chars = text.chars().peekable();
    while let Some(c) = chars.next() {
        if in_quotes {
            match c {
                '"' if chars.peek() == Some(&'"') => {
                    cell.push('"');
                    chars.next();
                }
                '"' => in_quotes = false,
                _ => cell.push(c),
            }
        } else {
            match c {
                '"' if cell.is_empty() => in_quotes = true,
                ',' => row.push(std::mem::take(&mut cell)),
                '\r' => {}
                '\n' => {
                    row.push(std::mem::take(&mut cell));
                    rows.push(std::mem::take(&mut row));
                }
                _ => cell.push(c),
            }
        }
    }
    if in_quotes {
        return Err("unterminated quoted cell".to_string());
    }
    if !cell.is_empty() || !row.is_empty() {
        row.push(cell);
        rows.push(row);
    }
    Ok(rows)
}

/// Canonical spelling of a feature key. Known keys match case-insensitively;
/// any other well-formed key is kept as written.
pub fn normalize_kind(kind: &str) -> Result<String, String> {
    let k = kind.trim();
    if k.is_empty() {
        return Err("kind is empty".to_string());
    }
    if let Some(known) = KINDS.iter().find(|x| x.eq_ignore_ascii_case(k)) {
        return Ok((*known).to_string());
    }
    if k.chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '\'' | '-'))
    {
        Ok(k.to_string())
    } else {
        Err(format!(
            "kind {k:?} must be a single GenBank feature key (letters, digits, _ ' -)"
        ))
    }
}

/// Strip whitespace and digits (a pasted GenBank `ORIGIN` block), uppercase, map
/// `U`→`T`, and require `ACGTN`.
fn clean_sequence(raw: &str) -> Result<String, String> {
    let mut out = String::with_capacity(raw.len());
    for c in raw.chars() {
        if c.is_whitespace() || c.is_ascii_digit() {
            continue;
        }
        match c.to_ascii_uppercase() {
            'U' => out.push('T'),
            b @ ('A' | 'C' | 'G' | 'T' | 'N') => out.push(b),
            other => return Err(format!("sequence has an invalid base {other:?}")),
        }
    }
    if out.len() < MIN_SEQUENCE_LEN {
        return Err(format!(
            "sequence is {} bases; at least {MIN_SEQUENCE_LEN} are needed",
            out.len()
        ));
    }
    Ok(out)
}

/// Build and validate a new entry. `coding` asks for a protein translation
/// (implied for `CDS`); the sequence must then be a whole number of codons with
/// no internal stop.
pub fn new_feature(
    name: &str,
    sequence: &str,
    kind: &str,
    note: &str,
    coding: bool,
) -> Result<CommonFeature, String> {
    let name = name.split_whitespace().collect::<Vec<_>>().join(" ");
    let words = name.split(' ').filter(|w| !w.is_empty()).count();
    if words == 0 {
        return Err("name is empty".to_string());
    }
    if words > 2 {
        return Err("name must be one or two words; put the detail in the note".to_string());
    }
    if name.contains([',', '"']) {
        return Err("name may not contain commas or quotes".to_string());
    }
    let kind = normalize_kind(kind)?;
    let sequence = clean_sequence(sequence)?;
    let note = note.split_whitespace().collect::<Vec<_>>().join(" ");

    let translation = if coding || kind == "CDS" {
        if sequence.contains('N') {
            return Err("a coding entry cannot contain N".to_string());
        }
        if sequence.len() % 3 != 0 {
            return Err(format!(
                "a coding entry must be whole codons ({} bases is not a multiple of 3)",
                sequence.len()
            ));
        }
        let mut p = translate(sequence.as_bytes(), Strand::Forward, 1);
        if matches!(&sequence[..3], "GTG" | "TTG" | "CTG") && kind == "CDS" {
            p.replace_range(..1, "M");
        }
        if p.trim_end_matches('*').contains('*') {
            return Err("the translation has an internal stop codon".to_string());
        }
        if p.trim_end_matches('*').len() < MIN_PROTEIN_LEN {
            return Err(format!(
                "a coding entry needs at least {MIN_PROTEIN_LEN} amino acids"
            ));
        }
        p
    } else {
        String::new()
    };
    Ok(CommonFeature {
        name,
        sequence,
        translation,
        kind,
        note,
    })
}

// ── Detection ─────────────────────────────────────────────────────────────────

/// Detector settings.
#[derive(Debug, Clone, Copy)]
pub struct DetectOptions {
    /// Minimum nucleotide identity for non-coding entries (`0.0..=1.0`).
    pub min_identity: f64,
    /// Minimum amino-acid identity for coding entries. `1.0` demands the exact
    /// translation; the default tolerates natural alleles and point mutants.
    pub min_protein_identity: f64,
    /// Whether the document is circular (hits may wrap the origin).
    pub circular: bool,
    /// Keep only the best of near-identical same-kind hits at one locus (the
    /// Anderson promoters, `6xHis` inside `8xHis`, …).
    pub collapse: bool,
}

impl Default for DetectOptions {
    fn default() -> Self {
        Self {
            min_identity: 0.90,
            min_protein_identity: 0.95,
            circular: false,
            collapse: true,
        }
    }
}

/// One library entry found in a document.
#[derive(Debug, Clone, PartialEq)]
pub struct Detection {
    /// Index into the slice passed to [`detect`].
    pub feature: usize,
    pub strand: Strand,
    /// Where it sits on the forward strand (may wrap the origin).
    pub span: Span,
    /// Mismatched bases (nucleotide) or residues (translation).
    pub mismatches: usize,
    /// `1 - mismatches / compared length`.
    pub identity: f64,
    /// Matched on the protein rather than the nucleotides.
    pub by_translation: bool,
}

/// Find every library entry in `seq`.
pub fn detect(seq: &[u8], features: &[CommonFeature], opts: DetectOptions) -> Vec<Detection> {
    let n = seq.len();
    let mut hits = Vec::new();
    if n == 0 {
        return hits;
    }
    let seq: Vec<u8> = seq.iter().map(u8::to_ascii_uppercase).collect();

    let coding: Vec<usize> = (0..features.len())
        .filter(|&i| features[i].is_coding())
        .collect();
    if !coding.is_empty() {
        let frames = Frames::new(&seq, opts.circular);
        for &i in &coding {
            frames.search(i, &features[i], opts, n, &mut hits);
        }
    }

    // Nucleotide entries: index the document once, then seed-and-verify.
    let nuc: Vec<usize> = (0..features.len())
        .filter(|&i| !features[i].is_coding())
        .collect();
    if !nuc.is_empty() {
        let max_len = nuc
            .iter()
            .map(|&i| features[i].sequence.len())
            .max()
            .unwrap();
        // Circular: append enough of the start that a site crossing the origin
        // is contiguous, bounded by the molecule so it cannot lap itself.
        let ext: Vec<u8> = if opts.circular {
            let tail = (max_len - 1).min(n);
            seq.iter().chain(seq[..tail].iter()).copied().collect()
        } else {
            seq.clone()
        };
        let index = KmerIndex::build(&ext);
        for &i in &nuc {
            let pat = features[i].sequence.as_bytes();
            if pat.len() > n {
                continue;
            }
            let max_mm = max_mismatches(pat.len(), opts.min_identity);
            let limit = if opts.circular {
                n
            } else {
                ext.len() - pat.len() + 1
            };
            let rc = reverse_complement(pat);
            for (strand, q) in [(Strand::Forward, pat), (Strand::Reverse, rc.as_slice())] {
                if strand == Strand::Reverse && q == pat {
                    continue; // palindrome: the forward hit is the same site
                }
                if !opts.circular && ext.len() < q.len() {
                    continue;
                }
                for (start, mm) in search_nt(&ext, &index, q, max_mm, limit) {
                    hits.push(Detection {
                        feature: i,
                        strand,
                        span: Span::new(start % n, q.len()),
                        mismatches: mm,
                        identity: 1.0 - mm as f64 / q.len() as f64,
                        by_translation: false,
                    });
                }
            }
        }
    }

    let hits = resolve(hits, features, n, opts.collapse);
    let mut hits = hits;
    hits.sort_by(|a, b| {
        a.span
            .start
            .cmp(&b.span.start)
            .then(b.span.len.cmp(&a.span.len))
            .then(features[a.feature].name.cmp(&features[b.feature].name))
    });
    hits
}

/// Find every *coding* library entry in a protein document: each entry's translation
/// is matched against the residues (to `opts.min_protein_identity`). Nucleotide-only
/// entries cannot be found in a protein and are skipped. Spans are in residues, on
/// the forward strand; a stop (`*`) closing the entry is not part of the hit.
pub fn detect_in_protein(
    residues: &[u8],
    features: &[CommonFeature],
    opts: DetectOptions,
) -> Vec<Detection> {
    let n = residues.len();
    let mut hits = Vec::new();
    if n == 0 {
        return hits;
    }
    let frame = Frame::from_residues(residues.iter().map(u8::to_ascii_uppercase).collect());
    for (i, f) in features.iter().enumerate().filter(|(_, f)| f.is_coding()) {
        let body = f.translation.trim_end_matches('*').as_bytes();
        if body.len() < MIN_PROTEIN_LEN {
            continue;
        }
        let max_mm = max_mismatches(body.len(), opts.min_protein_identity);
        for (at, mm) in frame.find(body, max_mm) {
            hits.push(Detection {
                feature: i,
                strand: Strand::Forward,
                span: Span::new(at, body.len()),
                mismatches: mm,
                identity: 1.0 - mm as f64 / body.len() as f64,
                by_translation: true,
            });
        }
    }
    let mut hits = resolve(hits, features, n, opts.collapse);
    hits.sort_by(|a, b| {
        a.span
            .start
            .cmp(&b.span.start)
            .then(b.span.len.cmp(&a.span.len))
            .then(features[a.feature].name.cmp(&features[b.feature].name))
    });
    hits
}

fn max_mismatches(len: usize, min_identity: f64) -> usize {
    if len < EXACT_BELOW {
        return 0;
    }
    let id = min_identity.clamp(0.0, 1.0);
    ((len as f64) * (1.0 - id) + 1e-9).floor() as usize
}

/// One reading frame of the document, with a residue k-mer index for seeding.
struct Frame {
    strand: Strand,
    /// Residues, `*` for a stop; residue `i` starts at base `offset + 3i` of the
    /// (possibly reverse-complemented) sequence the frame was cut from.
    hay: Vec<u8>,
    offset: usize,
    /// `(5-mer code, residue index)`, sorted.
    seeds: Vec<(u32, u32)>,
}

/// Six-frame translation of the document (doubled when circular so a protein can
/// run across the origin).
struct Frames {
    frames: Vec<Frame>,
    /// Length of the (possibly doubled) sequence the frames were cut from.
    len: usize,
}

fn aa_code(b: u8) -> Option<u32> {
    match b {
        b'A'..=b'Z' => Some(u32::from(b - b'A')),
        b'*' => Some(26),
        _ => None,
    }
}

fn aa_kmer(w: &[u8]) -> Option<u32> {
    let mut c = 0u32;
    for &b in w {
        c = (c << 5) | aa_code(b)?;
    }
    Some(c)
}

impl Frame {
    fn new(strand: Strand, src: &[u8], offset: usize) -> Self {
        let hay = if src.len() > offset {
            translate(&src[offset..], Strand::Forward, 1).into_bytes()
        } else {
            Vec::new()
        };
        Self::with_residues(strand, hay, offset)
    }

    /// A frame over residues that are already a protein (no translation, no offset).
    fn from_residues(hay: Vec<u8>) -> Self {
        Self::with_residues(Strand::Forward, hay, 0)
    }

    fn with_residues(strand: Strand, hay: Vec<u8>, offset: usize) -> Self {
        let mut seeds: Vec<(u32, u32)> = if hay.len() >= PROT_SEED {
            (0..=hay.len() - PROT_SEED)
                .filter_map(|i| aa_kmer(&hay[i..i + PROT_SEED]).map(|c| (c, i as u32)))
                .collect()
        } else {
            Vec::new()
        };
        seeds.sort_unstable();
        Self {
            strand,
            hay,
            offset,
            seeds,
        }
    }

    fn seeded(&self, code: u32) -> &[(u32, u32)] {
        let lo = self.seeds.partition_point(|&(c, _)| c < code);
        let hi = self.seeds.partition_point(|&(c, _)| c <= code);
        &self.seeds[lo..hi]
    }

    /// Residue starts where `needle` matches within `max_mm` substitutions.
    fn find(&self, needle: &[u8], max_mm: usize) -> Vec<(usize, usize)> {
        let m = needle.len();
        let mut found = Vec::new();
        if self.hay.len() < m {
            return found;
        }
        let verify = |start: usize| {
            if start + m > self.hay.len() {
                return None;
            }
            let mut mm = 0;
            for (a, b) in needle.iter().zip(&self.hay[start..start + m]) {
                if a != b {
                    mm += 1;
                    if mm > max_mm {
                        return None;
                    }
                }
            }
            Some((start, mm))
        };
        if max_mm == 0 {
            let mut from = 0;
            while let Some(off) = find_bytes(&self.hay[from..], needle) {
                found.push((from + off, 0));
                from += off + 1;
            }
            return found;
        }
        let chunk = m / (max_mm + 1);
        if chunk >= PROT_SEED {
            // Pigeonhole, as for nucleotides: one of `max_mm + 1` disjoint
            // seeds must match exactly.
            let mut seen = HashSet::new();
            for j in 0..=max_mm {
                let off = j * chunk;
                let Some(code) = aa_kmer(&needle[off..off + PROT_SEED]) else {
                    continue;
                };
                for &(_, p) in self.seeded(code) {
                    if let Some(start) = (p as usize).checked_sub(off)
                        && seen.insert(start)
                        && let Some(hit) = verify(start)
                    {
                        found.push(hit);
                    }
                }
            }
            found.sort_unstable();
        } else {
            found.extend((0..=self.hay.len() - m).filter_map(verify));
        }
        found
    }
}

fn find_bytes(hay: &[u8], needle: &[u8]) -> Option<usize> {
    if needle.is_empty() || hay.len() < needle.len() {
        return None;
    }
    let first = needle[0];
    let last_start = hay.len() - needle.len();
    let mut i = 0;
    while i <= last_start {
        match hay[i..=last_start].iter().position(|&b| b == first) {
            None => return None,
            Some(p) => {
                i += p;
                if &hay[i..i + needle.len()] == needle {
                    return Some(i);
                }
                i += 1;
            }
        }
    }
    None
}

impl Frames {
    fn new(seq: &[u8], circular: bool) -> Self {
        let ext: Vec<u8> = if circular {
            seq.iter().chain(seq.iter()).copied().collect()
        } else {
            seq.to_vec()
        };
        let rc = reverse_complement(&ext);
        let mut frames = Vec::with_capacity(6);
        for offset in 0..3 {
            frames.push(Frame::new(Strand::Forward, &ext, offset));
        }
        for offset in 0..3 {
            frames.push(Frame::new(Strand::Reverse, &rc, offset));
        }
        Self {
            frames,
            len: ext.len(),
        }
    }

    fn search(
        &self,
        feature: usize,
        f: &CommonFeature,
        opts: DetectOptions,
        n: usize,
        out: &mut Vec<Detection>,
    ) {
        let has_stop = f.translation.ends_with('*');
        let body = f.translation.trim_end_matches('*').as_bytes();
        if body.len() < MIN_PROTEIN_LEN {
            return;
        }
        // On a longer protein the first residue is free (a different start
        // codon in the document); it still counts against the reported identity.
        let start_free = body.len() > LENIENT_START_OVER;
        let needle = if start_free { &body[1..] } else { body };
        let max_mm = max_mismatches(body.len(), opts.min_protein_identity);

        for fr in &self.frames {
            for (at, mm) in fr.find(needle, max_mm) {
                let (first_aa, first_ok) = if start_free && at >= 1 {
                    (at - 1, fr.hay[at - 1] == body[0])
                } else {
                    (at, true)
                };
                let end_aa = at + needle.len();
                let nt_start = fr.offset + 3 * first_aa;
                let mut nt_end = fr.offset + 3 * end_aa;
                if has_stop && fr.hay.get(end_aa) == Some(&b'*') {
                    nt_end += 3;
                }
                let len = nt_end - nt_start;
                if len > n {
                    continue;
                }
                // Back to forward coordinates of the (doubled) sequence.
                let fwd_start = match fr.strand {
                    Strand::Reverse => self.len - nt_end,
                    _ => nt_start,
                };
                if opts.circular && fwd_start >= n {
                    continue; // the same hit, one lap later
                }
                let mm = mm + usize::from(!first_ok);
                out.push(Detection {
                    feature,
                    strand: fr.strand,
                    span: Span::new(fwd_start % n, len),
                    mismatches: mm,
                    identity: 1.0 - mm as f64 / body.len() as f64,
                    by_translation: true,
                });
            }
        }
    }
}

/// Positions of every 8-mer of a sequence, as a counting-sorted flat table.
struct KmerIndex {
    /// `starts[code]..starts[code + 1]` slices `positions`.
    starts: Vec<u32>,
    positions: Vec<u32>,
}

fn base_code(b: u8) -> Option<usize> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    }
}

fn kmer_code(w: &[u8]) -> Option<usize> {
    let mut c = 0usize;
    for &b in w {
        c = (c << 2) | base_code(b)?;
    }
    Some(c)
}

impl KmerIndex {
    fn build(seq: &[u8]) -> Self {
        let buckets = 1usize << (2 * SEED);
        let mut counts = vec![0u32; buckets + 1];
        let codes: Vec<Option<usize>> = if seq.len() >= SEED {
            (0..=seq.len() - SEED)
                .map(|i| kmer_code(&seq[i..i + SEED]))
                .collect()
        } else {
            Vec::new()
        };
        for c in codes.iter().flatten() {
            counts[c + 1] += 1;
        }
        for i in 0..buckets {
            counts[i + 1] += counts[i];
        }
        let mut positions = vec![0u32; counts[buckets] as usize];
        let mut fill = counts.clone();
        for (i, c) in codes.iter().enumerate() {
            if let Some(c) = c {
                positions[fill[*c] as usize] = i as u32;
                fill[*c] += 1;
            }
        }
        Self {
            starts: counts,
            positions,
        }
    }

    fn get(&self, code: usize) -> &[u32] {
        &self.positions[self.starts[code] as usize..self.starts[code + 1] as usize]
    }
}

/// Hamming distance with early exit; `N` never matches.
fn hamming_within(a: &[u8], b: &[u8], max: usize) -> Option<usize> {
    let mut mm = 0;
    for (x, y) in a.iter().zip(b) {
        if x != y || *x == b'N' {
            mm += 1;
            if mm > max {
                return None;
            }
        }
    }
    Some(mm)
}

/// Every start `< limit` where `pat` matches `ext` within `max_mm` mismatches.
fn search_nt(
    ext: &[u8],
    index: &KmerIndex,
    pat: &[u8],
    max_mm: usize,
    limit: usize,
) -> Vec<(usize, usize)> {
    let m = pat.len();
    let mut found = Vec::new();
    let mut check = |start: usize| {
        if start < limit
            && start + m <= ext.len()
            && let Some(mm) = hamming_within(pat, &ext[start..start + m], max_mm)
        {
            found.push((start, mm));
        }
    };
    let chunk = m / (max_mm + 1);
    if chunk >= SEED {
        // Pigeonhole: with `max_mm` mismatches, one of `max_mm + 1` disjoint
        // seeds matches exactly.
        let mut seen = HashSet::new();
        for j in 0..=max_mm {
            let off = j * chunk;
            let Some(code) = kmer_code(&pat[off..off + SEED]) else {
                continue; // contains N: this seed cannot match
            };
            for &p in index.get(code) {
                if let Some(start) = (p as usize).checked_sub(off)
                    && seen.insert(start)
                {
                    check(start);
                }
            }
        }
        found.sort_unstable();
    } else {
        // Too short to seed safely: scan.
        for start in 0..limit.min(ext.len().saturating_sub(m) + 1) {
            check(start);
        }
    }
    found
}

// ── Resolving overlapping hits ────────────────────────────────────────────────

fn overlap(a: Span, b: Span, n: usize) -> usize {
    let mut total = 0;
    for ra in a.linear_pieces(n).iter() {
        for rb in b.linear_pieces(n).iter() {
            let lo = ra.start.max(rb.start);
            let hi = ra.end.min(rb.end);
            total += hi.saturating_sub(lo);
        }
    }
    total
}

/// Drop redundant hits, best first.
///
/// Always: the same entry on the same strand overlapping itself is one hit.
/// With `collapse`: two entries of the *same kind and strand* covering the same
/// locus (≥ 80 % of the shorter, similar lengths) are one hit — the more
/// identical wins, then the longer.
fn resolve(
    mut hits: Vec<Detection>,
    features: &[CommonFeature],
    n: usize,
    collapse: bool,
) -> Vec<Detection> {
    hits.sort_by(|a, b| {
        b.identity
            .partial_cmp(&a.identity)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(b.span.len.cmp(&a.span.len))
            .then(a.span.start.cmp(&b.span.start))
            .then(a.feature.cmp(&b.feature))
    });
    let mut kept: Vec<Detection> = Vec::new();
    for h in hits {
        let redundant = kept.iter().any(|k| {
            if k.strand != h.strand {
                return false;
            }
            let ov = overlap(k.span, h.span, n) as f64;
            let (short, long) = (
                k.span.len.min(h.span.len) as f64,
                k.span.len.max(h.span.len) as f64,
            );
            if k.feature == h.feature {
                return ov >= 0.5 * short;
            }
            collapse
                && features[k.feature].kind == features[h.feature].kind
                && ov >= 0.8 * short
                && short >= 0.5 * long
        });
        if !redundant {
            kept.push(h);
        }
    }
    kept
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic filler with no long repeats.
    fn flank(len: usize, seed: u64) -> Vec<u8> {
        let mut x = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (0..len)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((x >> 33) % 4) as usize]
            })
            .collect()
    }

    fn lib() -> &'static [CommonFeature] {
        builtin_features()
    }

    fn find<'a>(name: &str) -> (usize, &'a CommonFeature) {
        let i = lib().iter().position(|f| f.name == name).unwrap();
        (i, &lib()[i])
    }

    fn names(hits: &[Detection]) -> Vec<&str> {
        hits.iter()
            .map(|h| lib()[h.feature].name.as_str())
            .collect()
    }

    fn embed(parts: &[&[u8]]) -> Vec<u8> {
        parts.concat()
    }

    #[test]
    fn builtin_library_is_clean() {
        let (features, warnings) = parse_csv_features(BUILTIN_CSV);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert!(features.len() > 250, "{} entries", features.len());
        let mut seen = HashSet::new();
        for f in &features {
            let words = f.name.split(' ').count();
            assert!((1..=2).contains(&words), "name {:?}", f.name);
            assert!(seen.insert(f.name.to_lowercase()), "duplicate {}", f.name);
            assert!(!f.note.is_empty(), "{} has no note", f.name);
            assert!(f.sequence.len() >= MIN_SEQUENCE_LEN, "{}", f.name);
            if f.kind == "CDS" {
                assert!(f.is_coding(), "{} is a CDS without a translation", f.name);
            }
            if f.is_coding() {
                assert_eq!(f.sequence.len() % 3, 0, "{}", f.name);
                let body = f.translation.trim_end_matches('*');
                assert!(!body.contains('*'), "{} has an internal stop", f.name);
                let p = translate(f.sequence.as_bytes(), Strand::Forward, 1);
                // Alternative start codons are written as Met.
                assert_eq!(&p[1..], &f.translation[1..], "{}", f.name);
            }
        }
    }

    #[test]
    fn csv_round_trips_awkward_cells() {
        let f = CommonFeature {
            name: "A B".into(),
            sequence: "ACGTACGT".into(),
            translation: String::new(),
            kind: "misc_feature".into(),
            note: "has, a comma and \"quotes\"\nand a newline".into(),
        };
        let csv = to_csv(std::slice::from_ref(&f));
        let (back, warnings) = parse_csv_features(&csv);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(back, vec![f]);
    }

    #[test]
    fn bad_rows_are_reported_not_fatal() {
        let csv = "name,sequence,kind\nGood,ACGTACGTAC,promoter\nBad,ACGTXCGTAC,promoter\nShort,ACG,promoter\n";
        let (back, warnings) = parse_csv_features(csv);
        assert_eq!(back.len(), 1);
        assert_eq!(warnings.len(), 2, "{warnings:?}");
    }

    #[test]
    fn new_feature_validates() {
        assert!(new_feature("My Tag", "GAATTCGAATTC", "misc_feature", "x", false).is_ok());
        assert!(new_feature("Too many words", "GAATTCGAATTC", "promoter", "", false).is_err());
        assert!(new_feature("", "GAATTCGAATTC", "promoter", "", false).is_err());
        assert!(new_feature("X", "GAATTC", "promoter", "", false).is_err());
        assert!(new_feature("X", "GAATTCGAAXTC", "promoter", "", false).is_err());
        assert!(new_feature("X", "GAATTCGAATTC", "bad kind", "", false).is_err());
        // A pasted GenBank block is cleaned.
        let f = new_feature("X", "1 gaattc gaattc\n13 aa", "promoter", "", false).unwrap();
        assert_eq!(f.sequence, "GAATTCGAATTCAA");
        // CDS gets a translation; frame and stops are checked.
        let cds = new_feature("Y", "ATGAAATTTGGCTAA", "cds", "", false).unwrap();
        assert_eq!(cds.kind, "CDS");
        assert_eq!(cds.translation, "MKFG*");
        assert!(new_feature("Y", "ATGAAATTTGGCTA", "CDS", "", false).is_err());
        assert!(new_feature("Y", "ATGTAAATTTGGTAA", "CDS", "", false).is_err());
        // A non-CDS can still be coding on request.
        let tag = new_feature("Z", "CATCACCATCACCATCAC", "misc_feature", "", true).unwrap();
        assert_eq!(tag.translation, "HHHHHH");
    }

    #[test]
    fn finds_an_exact_promoter_on_both_strands() {
        let (idx, f) = find("T7 promoter");
        let pat = f.sequence.as_bytes();
        let fwd = embed(&[&flank(300, 1), pat, &flank(300, 2)]);
        let hits = detect(&fwd, lib(), DetectOptions::default());
        let h = hits.iter().find(|h| h.feature == idx).expect("T7 promoter");
        assert_eq!(
            (h.strand, h.span.start, h.span.len),
            (Strand::Forward, 300, pat.len())
        );
        assert_eq!(h.identity, 1.0);

        let rev = embed(&[&flank(300, 1), &reverse_complement(pat), &flank(300, 2)]);
        let hits = detect(&rev, lib(), DetectOptions::default());
        let h = hits
            .iter()
            .find(|h| h.feature == idx)
            .expect("rc T7 promoter");
        assert_eq!((h.strand, h.span.start), (Strand::Reverse, 300));
    }

    #[test]
    fn tolerates_substitutions_in_long_non_coding_features() {
        let (idx, f) = find("CMV enhancer");
        let mut pat = f.sequence.clone().into_bytes();
        // 4 % divergence, spread out.
        let step = pat.len() / 15;
        for i in 0..15 {
            let p = i * step + 3;
            pat[p] = if pat[p] == b'A' { b'C' } else { b'A' };
        }
        let seq = embed(&[&flank(500, 3), &pat, &flank(500, 4)]);
        let hits = detect(&seq, lib(), DetectOptions::default());
        let h = hits
            .iter()
            .find(|h| h.feature == idx)
            .expect("diverged enhancer");
        assert_eq!(h.span.start, 500);
        assert!(h.identity >= 0.95 && h.identity < 1.0, "{}", h.identity);
        assert!(h.mismatches > 0);

        let strict = DetectOptions {
            min_identity: 0.999,
            ..Default::default()
        };
        assert!(detect(&seq, lib(), strict).iter().all(|h| h.feature != idx));
    }

    #[test]
    fn a_protein_document_is_matched_on_the_coding_entries_translations() {
        let (idx, f) = find("EGFP");
        let body = f.translation.trim_end_matches('*').to_string();
        // One substitution in the middle, within the default 95% identity.
        let mut mutant = body.clone().into_bytes();
        let mid = mutant.len() / 2;
        mutant[mid] = if mutant[mid] == b'A' { b'G' } else { b'A' };
        let doc = format!("MKTAYIAKQRL{}GSGS", String::from_utf8(mutant).unwrap());
        let hits = detect_in_protein(doc.as_bytes(), lib(), DetectOptions::default());
        let h = hits.iter().find(|h| h.feature == idx).expect("EGFP");
        assert_eq!((h.span.start, h.span.len, h.mismatches), (11, body.len(), 1));
        assert_eq!(h.strand, Strand::Forward);
        // Nucleotide-only entries (a promoter) are never reported.
        assert!(
            hits.iter().all(|h| lib()[h.feature].is_coding()),
            "{:?}",
            names(&hits)
        );
        // Demanding the exact protein drops the mutant.
        let strict = DetectOptions {
            min_protein_identity: 1.0,
            ..Default::default()
        };
        assert!(
            !detect_in_protein(doc.as_bytes(), lib(), strict)
                .iter()
                .any(|h| h.feature == idx)
        );
        assert!(detect_in_protein(b"", lib(), strict).is_empty());
    }

    #[test]
    fn coding_entries_match_on_protein_despite_synonymous_changes() {
        let (idx, f) = find("EGFP");
        let mut cds = f.sequence.clone().into_bytes();
        // Swap every 4th codon's third base for a synonymous one where possible.
        let mut changed = 0;
        for c in (0..cds.len() - 3).step_by(12) {
            let aa = translate(&cds[c..c + 3], Strand::Forward, 1);
            for b in *b"ACGT" {
                let mut alt = cds[c..c + 3].to_vec();
                alt[2] = b;
                if alt[2] != cds[c + 2] && translate(&alt, Strand::Forward, 1) == aa {
                    cds[c + 2] = b;
                    changed += 1;
                    break;
                }
            }
        }
        assert!(changed > 10);
        let seq = embed(&[&flank(301, 5), &cds, &flank(300, 6)]);
        let hits = detect(&seq, lib(), DetectOptions::default());
        let h = hits.iter().find(|h| h.feature == idx).expect("EGFP");
        assert!(h.by_translation);
        assert_eq!(
            (h.strand, h.span.start, h.span.len),
            (Strand::Forward, 301, cds.len())
        );
        assert_eq!(h.identity, 1.0);

        // Same protein on the reverse strand.
        let rc = embed(&[&flank(301, 5), &reverse_complement(&cds), &flank(300, 6)]);
        let hits = detect(&rc, lib(), DetectOptions::default());
        let h = hits.iter().find(|h| h.feature == idx).expect("rc EGFP");
        assert_eq!(
            (h.strand, h.span.start, h.span.len),
            (Strand::Reverse, 301, cds.len())
        );
    }

    #[test]
    fn a_changed_start_codon_still_matches_a_long_protein() {
        let (idx, f) = find("mCherry");
        let mut cds = f.sequence.clone().into_bytes();
        cds[..3].copy_from_slice(b"CTG"); // Leu instead of Met
        let seq = embed(&[&flank(300, 7), &cds, &flank(300, 8)]);
        let hits = detect(&seq, lib(), DetectOptions::default());
        let h = hits.iter().find(|h| h.feature == idx).expect("mCherry");
        assert_eq!((h.span.start, h.span.len), (300, cds.len()));
        assert_eq!(h.mismatches, 1);
    }

    #[test]
    fn short_peptide_tags_are_found_by_translation() {
        let (idx, _) = find("HA tag");
        // YPYDVPDYA with different codons than the library.
        let seq = embed(&[
            &flank(300, 9),
            b"TATCCGTATGATGTGCCGGATTATGCG",
            &flank(300, 10),
        ]);
        let hits = detect(&seq, lib(), DetectOptions::default());
        assert!(names(&hits).contains(&"HA tag"), "{:?}", names(&hits));
        let h = hits.iter().find(|h| h.feature == idx).unwrap();
        assert_eq!(h.span.len, 27);
    }

    #[test]
    fn wraps_the_origin_on_a_circular_molecule() {
        let (idx, f) = find("pUC ori");
        let pat = f.sequence.as_bytes();
        let linear = embed(&[&flank(400, 11), pat, &flank(400, 12)]);
        // Rotate so the ori straddles position 0.
        let cut = 400 + pat.len() / 2;
        let rotated: Vec<u8> = linear[cut..]
            .iter()
            .chain(&linear[..cut])
            .copied()
            .collect();

        let circ = DetectOptions {
            circular: true,
            ..Default::default()
        };
        let hits = detect(&rotated, lib(), circ);
        let h = hits
            .iter()
            .find(|h| h.feature == idx)
            .expect("wrapping ori");
        assert!(h.span.wraps(rotated.len()), "{:?}", h.span);
        assert_eq!(h.span.len, pat.len());

        let lin = detect(&rotated, lib(), DetectOptions::default());
        assert!(lin.iter().all(|h| h.feature != idx), "linear must not wrap");
    }

    #[test]
    fn a_wrapping_protein_is_found_once() {
        let (idx, f) = find("EGFP");
        let cds = f.sequence.as_bytes();
        let linear = embed(&[&flank(300, 13), cds, &flank(300, 14)]);
        let cut = 300 + 300;
        let rotated: Vec<u8> = linear[cut..]
            .iter()
            .chain(&linear[..cut])
            .copied()
            .collect();
        let circ = DetectOptions {
            circular: true,
            ..Default::default()
        };
        let hits: Vec<_> = detect(&rotated, lib(), circ)
            .into_iter()
            .filter(|h| h.feature == idx)
            .collect();
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert!(hits[0].span.wraps(rotated.len()));
    }

    #[test]
    fn near_identical_same_kind_hits_collapse_to_the_best() {
        let (_, f) = find("J23106");
        let seq = embed(&[&flank(300, 15), f.sequence.as_bytes(), &flank(300, 16)]);
        let collapsed = detect(&seq, lib(), DetectOptions::default());
        let at: Vec<&str> = collapsed
            .iter()
            .filter(|h| lib()[h.feature].kind == "promoter" && h.span.start == 300)
            .map(|h| lib()[h.feature].name.as_str())
            .collect();
        assert_eq!(at, vec!["J23106"], "best Anderson promoter only");

        let all = detect(
            &seq,
            lib(),
            DetectOptions {
                collapse: false,
                ..Default::default()
            },
        );
        let n_all = all
            .iter()
            .filter(|h| lib()[h.feature].kind == "promoter")
            .count();
        assert!(n_all >= 1);
    }

    #[test]
    fn finds_the_classic_features_in_puc19() {
        let doc = crate::load(std::path::Path::new(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/tests/fixtures/pUC19.gbk"
        )))
        .unwrap();
        let seq = &doc.sequence;
        let opts = DetectOptions {
            circular: true,
            ..Default::default()
        };
        let hits = detect(seq, lib(), opts);
        let found = names(&hits);
        // pUC19's bla is a TEM-1 allele two residues from the library's, so
        // this only works because protein matching tolerates substitutions.
        for want in ["AmpR", "lac promoter", "LacZ-alpha"] {
            assert!(found.contains(&want), "missing {want}: {found:?}");
        }
        assert!(
            found.contains(&"pUC ori") || found.contains(&"ColE1 ori"),
            "missing origin: {found:?}"
        );
        let amp = hits
            .iter()
            .find(|h| lib()[h.feature].name == "AmpR")
            .unwrap();
        assert!(amp.by_translation && amp.mismatches == 2, "{amp:?}");
        let strict = DetectOptions {
            min_protein_identity: 1.0,
            ..opts
        };
        assert!(!names(&detect(seq, lib(), strict)).contains(&"AmpR"));
        // Nothing wildly out of place for a plain cloning vector.
        assert!(!found.contains(&"EGFP"), "{found:?}");
        assert!(!found.contains(&"Cre"), "{found:?}");
    }

    #[test]
    fn empty_and_tiny_inputs_are_safe() {
        assert!(detect(b"", lib(), DetectOptions::default()).is_empty());
        assert!(detect(b"ACGT", lib(), DetectOptions::default()).is_empty());
        let circ = DetectOptions {
            circular: true,
            ..Default::default()
        };
        assert!(detect(b"ACGTACGTAC", lib(), circ).is_empty());
    }
}
