//! The alignment *document*: an alignment together with everything needed to read
//! it again — how it was made, which sequences it came from, and how it is shown —
//! saved as a `.sfaln` file (JSON), so it can be reopened beside the sequences.
//!
//! Plain FASTA and Clustal remain export formats ([`Alignment::to_fasta`],
//! [`Alignment::to_clustal`]); they cannot carry parameters, sources or view
//! settings, which is why alignments are saved as `.sfaln`.

use std::path::Path;

use serde::{Deserialize, Serialize};

use seqforge_core::AlignSelection;

use crate::align::{AlignParams, Alignment, GAP};
use crate::align_pair::{Named, align_pair, align_to_reference};
use crate::align_stats::ConsensusOpts;

/// The `format` tag every `.sfaln` file carries.
pub const FORMAT_TAG: &str = "seqforge-alignment";
/// The file-format version this build writes (and the newest it reads).
pub const FORMAT_VERSION: u32 = 1;
/// The extension alignment files use.
pub const EXTENSION: &str = "sfaln";

/// What kind of alignment this is.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum AlignKind {
    /// Every sequence against every other (progressive).
    #[default]
    Msa,
    /// Exactly two sequences, global or local.
    Pairwise,
    /// Every sequence against one reference.
    Reference,
}

impl AlignKind {
    /// The word used on the command line and in files.
    pub fn word(self) -> &'static str {
        match self {
            Self::Msa => "msa",
            Self::Pairwise => "pairwise",
            Self::Reference => "reference",
        }
    }

    /// Parse [`word`](Self::word) (case-insensitive).
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "msa" | "multiple" => Some(Self::Msa),
            "pairwise" | "pair" => Some(Self::Pairwise),
            "reference" | "ref" => Some(Self::Reference),
            _ => None,
        }
    }
}

/// Align `seqs` the way `kind` says. `reference` (an index into `seqs`) is needed
/// for [`AlignKind::Reference`]; a pairwise alignment takes exactly two sequences.
pub fn run_alignment(
    seqs: &[Named],
    kind: AlignKind,
    reference: Option<usize>,
    params: &AlignParams,
) -> Result<Alignment, String> {
    match kind {
        AlignKind::Msa => crate::align::align(seqs, *params),
        AlignKind::Pairwise => {
            if seqs.len() != 2 {
                return Err(format!(
                    "a pairwise alignment takes exactly two sequences ({} given)",
                    seqs.len()
                ));
            }
            align_pair(&seqs[0], &seqs[1], params)
        }
        AlignKind::Reference => {
            let r = reference.ok_or("choose the reference sequence")?;
            align_to_reference(seqs, r, params)
        }
    }
}

/// One row of an alignment document.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlnRow {
    pub name: String,
    /// Where the sequence came from (a file path, or the open document's name), if known.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub source: Option<String>,
    /// The stretch of the source sequence this row shows, `[start, end)`.
    pub start: usize,
    pub end: usize,
    /// The full length of the source sequence.
    pub length: usize,
    /// The aligned row, [`GAP`] for a gap.
    pub aligned: String,
    /// The features the source sequence carries, one entry per piece (a joined or
    /// origin-spanning feature has several), in source coordinates. Kept with the
    /// alignment so it can be drawn without the source; shown only on request.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub features: Vec<AlnAnnot>,
    /// The primers bound to the source sequence, likewise.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub primers: Vec<AlnAnnot>,
    /// For a Sanger read: the trace file it came from, so the chromatogram can be drawn
    /// under it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub trace: Option<AlnTrace>,
}

/// Where a read's chromatogram comes from and how the row relates to it.
///
/// The row's sequence is the trace's base calls `[left, right)`, reverse-complemented when
/// `reversed` (the read ran the other way from the reference), so a position `p` of the row
/// is call `left + p` of the file, or `right - 1 - p` when reversed.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlnTrace {
    /// The `.ab1` file.
    pub path: String,
    pub reversed: bool,
    /// The calls kept after trimming the poor ends, in the file's own order.
    pub left: usize,
    pub right: usize,
    /// The `.ab1` file's bytes, base64, stored by [`AlignmentDoc::write`] so a saved alignment
    /// shows its chromatograms without the original file. Read in preference to `path`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub data: Option<String>,
}

/// Standard base64 (RFC 4648, padded) of `bytes`.
fn base64_encode(bytes: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for c in bytes.chunks(3) {
        let n = (u32::from(c[0]) << 16)
            | (u32::from(*c.get(1).unwrap_or(&0)) << 8)
            | u32::from(*c.get(2).unwrap_or(&0));
        out.push(A[(n >> 18) as usize & 63] as char);
        out.push(A[(n >> 12) as usize & 63] as char);
        out.push(if c.len() > 1 { A[(n >> 6) as usize & 63] as char } else { '=' });
        out.push(if c.len() > 2 { A[n as usize & 63] as char } else { '=' });
    }
    out
}

/// The bytes of base64 `text`, or `None` if it is not valid.
fn base64_decode(text: &str) -> Option<Vec<u8>> {
    let mut out = Vec::with_capacity(text.len() / 4 * 3);
    let (mut acc, mut bits) = (0u32, 0u32);
    for b in text.bytes().filter(|b| !b.is_ascii_whitespace() && *b != b'=') {
        let v = match b {
            b'A'..=b'Z' => b - b'A',
            b'a'..=b'z' => b - b'a' + 26,
            b'0'..=b'9' => b - b'0' + 52,
            b'+' => 62,
            b'/' => 63,
            _ => return None,
        };
        acc = (acc << 6) | u32::from(v);
        bits += 6;
        if bits >= 8 {
            bits -= 8;
            out.push((acc >> bits) as u8);
            acc &= (1 << bits) - 1;
        }
    }
    Some(out)
}

impl AlnTrace {
    /// The chromatogram: the embedded file if the alignment carries one, else the `.ab1` at
    /// `path`.
    pub fn load(&self) -> Result<crate::Trace, String> {
        if let Some(bytes) = self.data.as_deref().and_then(base64_decode) {
            return crate::parse_ab1(&bytes, &self.path);
        }
        crate::load_ab1(Path::new(&self.path))
    }

    /// This trace with the file's bytes embedded (left as it is if the file cannot be read).
    fn embedded(&self) -> Self {
        let mut t = self.clone();
        if t.data.is_none() {
            if let Ok(bytes) = std::fs::read(&t.path) {
                t.data = Some(base64_encode(&bytes));
            }
        }
        t
    }

    /// The file's call number for position `pos` of the row's sequence.
    pub fn call_of(&self, pos: usize) -> Option<usize> {
        let n = self.right.checked_sub(self.left)?;
        if pos >= n {
            return None;
        }
        Some(if self.reversed { self.right - 1 - pos } else { self.left + pos })
    }
}

/// A feature or primer of a source sequence, as one stretch `[start, end)` of it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AlnAnnot {
    pub name: String,
    /// The feature's GenBank key (`CDS`, `promoter`…); empty for a primer.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub kind: String,
    pub start: usize,
    pub end: usize,
    /// `1` forward, `-1` reverse, `0` neither.
    #[serde(default)]
    pub strand: i8,
}

impl AlnRow {
    /// The first and last alignment column of the source stretch `[start, end)`
    /// (clipped to what this row shows); `None` if none of it is shown. Columns in
    /// between that are gaps belong to the stretch.
    pub fn columns_of(&self, start: usize, end: usize) -> Option<(usize, usize)> {
        let (s, e) = (start.max(self.start), end.min(self.end));
        if s >= e {
            return None;
        }
        let mut pos = self.start;
        let (mut first, mut last) = (None, None);
        for (col, b) in self.aligned.bytes().enumerate() {
            if b == GAP {
                continue;
            }
            if pos >= s && pos < e {
                first.get_or_insert(col);
                last = Some(col);
            }
            pos += 1;
        }
        first.zip(last)
    }

    /// The column showing source position `pos`, if this row shows it.
    pub fn column_of(&self, pos: usize) -> Option<usize> {
        self.columns_of(pos, pos + 1).map(|(c, _)| c)
    }
}

/// Stack `items` (`[first, last]` columns, inclusive) into lanes so that none in a lane
/// overlap; returns each item's lane and the number of lanes.
pub fn pack_lanes(items: &[(usize, usize)]) -> (Vec<usize>, usize) {
    let mut order: Vec<usize> = (0..items.len()).collect();
    order.sort_by_key(|&i| (items[i].0, items[i].1));
    let mut lane_end: Vec<usize> = Vec::new();
    let mut lanes = vec![0; items.len()];
    for i in order {
        let (s, e) = items[i];
        match lane_end.iter().position(|&end| end < s) {
            Some(l) => {
                lane_end[l] = e;
                lanes[i] = l;
            }
            None => {
                lane_end.push(e);
                lanes[i] = lane_end.len() - 1;
            }
        }
    }
    (lanes, lane_end.len())
}

/// The selected part of an alignment as text: one FASTA record per selected row
/// (`>name`, then that row's selected columns — the aligned text with its gaps, or with
/// `ungapped` only the residues).
pub fn selection_fasta(doc: &AlignmentDoc, sel: &AlignSelection, ungapped: bool) -> String {
    let mut out = String::new();
    let last = (sel.last_row + 1).min(doc.rows.len());
    for row in &doc.rows[sel.first_row.min(last)..last] {
        let end = sel.end.min(row.aligned.len());
        let slice = &row.aligned[sel.start.min(end)..end];
        out.push('>');
        out.push_str(&row.name);
        out.push('\n');
        if ungapped {
            out.push_str(&slice.replace(GAP as char, ""));
        } else {
            out.push_str(slice);
        }
        out.push('\n');
    }
    out
}

/// How an alignment is drawn. Defaults come from Settings; each alignment keeps its own.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AlnView {
    /// Columns per block of the wrapped alignment; `0` fits the blocks to the window.
    pub columns_per_line: usize,
    pub show_names: bool,
    pub show_ruler: bool,
    /// Position counts at the end of each row.
    pub show_numbers: bool,
    /// The line of match symbols under the rows.
    pub show_match_line: bool,
    pub show_consensus: bool,
    /// Color each base.
    pub colour_bases: bool,
    /// Shade columns by how conserved they are.
    pub shade_conservation: bool,
    /// Show a base identical to the reference (or the first row) as a dot.
    pub dots_for_matches: bool,
    /// The marker for an identical column.
    pub match_symbol: char,
    /// The marker for a similar column (a transition, or `N`).
    pub similar_symbol: char,
    /// The marker for a mismatch.
    pub mismatch_symbol: char,
    /// How a gap is drawn.
    pub gap_symbol: char,
    /// The marker under a fully conserved column of a multiple alignment.
    pub conserved_symbol: char,
    /// The character that stands for a match when `dots_for_matches` is on.
    pub dot_symbol: char,
    /// Mark every base that differs from the comparison row with a colored background, and
    /// every gap in a read (on for sequencing-read alignments).
    pub highlight_mismatches: bool,
    /// Draw the chromatogram under a row that has a trace.
    pub show_traces: bool,
    /// Draw each sequence's features beneath it (off by default).
    pub show_features: bool,
    /// Draw each sequence's primers beneath it (off by default).
    pub show_primers: bool,
    /// Mark restriction sites of the `enzyme_set` on each DNA sequence (off by default).
    pub show_enzymes: bool,
    /// Which enzymes to mark: an enzyme query as the `enzymes` verb takes (names, a saved
    /// list, `unique`, `unique and dual`…).
    pub enzyme_set: String,
}

impl Default for AlnView {
    fn default() -> Self {
        Self {
            columns_per_line: 60,
            show_names: true,
            show_ruler: true,
            show_numbers: true,
            show_match_line: true,
            show_consensus: true,
            colour_bases: true,
            shade_conservation: false,
            dots_for_matches: false,
            match_symbol: '|',
            similar_symbol: ':',
            mismatch_symbol: ' ',
            gap_symbol: '-',
            conserved_symbol: '*',
            dot_symbol: '.',
            highlight_mismatches: false,
            show_traces: true,
            show_features: false,
            show_primers: false,
            show_enzymes: false,
            enzyme_set: "unique".to_string(),
        }
    }
}

fn parse_bool(key: &str, v: &str) -> Result<bool, String> {
    match v.trim().to_ascii_lowercase().as_str() {
        "true" | "on" | "yes" | "1" => Ok(true),
        "false" | "off" | "no" | "0" => Ok(false),
        other => Err(format!("{key}: {other:?} is not true or false")),
    }
}

/// One character; the word `space` stands for a blank.
fn parse_char(key: &str, v: &str) -> Result<char, String> {
    if v.eq_ignore_ascii_case("space") {
        return Ok(' ');
    }
    let mut it = v.chars();
    match (it.next(), it.next()) {
        (Some(c), None) if !c.is_control() => Ok(c),
        _ => Err(format!(
            "{key}: {v:?} is not a single character (or `space`)"
        )),
    }
}

fn show_char(c: char) -> String {
    if c == ' ' {
        "space".to_string()
    } else {
        c.to_string()
    }
}

impl AlnView {
    /// The settings `set` understands, in the order [`pairs`](Self::pairs) lists them.
    pub const KEYS: [&'static str; 20] = [
        "columns-per-line",
        "names",
        "ruler",
        "numbers",
        "match-line",
        "consensus",
        "color-bases",
        "shade-conservation",
        "dots",
        "match-symbol",
        "similar-symbol",
        "mismatch-symbol",
        "gap-symbol",
        "conserved-symbol",
        "mismatches",
        "traces",
        "features",
        "primers",
        "enzymes",
        "enzyme-set",
    ];

    /// Change one setting by its key (see [`KEYS`](Self::KEYS), and `dot-symbol`).
    pub fn set(&mut self, key: &str, value: &str) -> Result<(), String> {
        let key = key.trim().to_ascii_lowercase().replace('_', "-");
        match key.as_str() {
            "columns-per-line" => {
                let n: usize = value
                    .trim()
                    .parse()
                    .map_err(|_| format!("{key}: {value:?} is not a whole number"))?;
                if n != 0 && !(10..=1000).contains(&n) {
                    return Err(format!("{key}: use 0 (fit the window) or a number from 10 to 1000"));
                }
                self.columns_per_line = n;
            }
            "names" => self.show_names = parse_bool(&key, value)?,
            "ruler" => self.show_ruler = parse_bool(&key, value)?,
            "numbers" => self.show_numbers = parse_bool(&key, value)?,
            "match-line" => self.show_match_line = parse_bool(&key, value)?,
            "consensus" => self.show_consensus = parse_bool(&key, value)?,
            "colour-bases" | "color-bases" => self.colour_bases = parse_bool(&key, value)?,
            "shade-conservation" => self.shade_conservation = parse_bool(&key, value)?,
            "dots" => self.dots_for_matches = parse_bool(&key, value)?,
            "match-symbol" => self.match_symbol = parse_char(&key, value)?,
            "similar-symbol" => self.similar_symbol = parse_char(&key, value)?,
            "mismatch-symbol" => self.mismatch_symbol = parse_char(&key, value)?,
            "gap-symbol" => self.gap_symbol = parse_char(&key, value)?,
            "conserved-symbol" => self.conserved_symbol = parse_char(&key, value)?,
            "dot-symbol" => self.dot_symbol = parse_char(&key, value)?,
            "mismatches" => self.highlight_mismatches = parse_bool(&key, value)?,
            "traces" => self.show_traces = parse_bool(&key, value)?,
            "features" => self.show_features = parse_bool(&key, value)?,
            "primers" => self.show_primers = parse_bool(&key, value)?,
            "enzymes" => self.show_enzymes = parse_bool(&key, value)?,
            "enzyme-set" => {
                let v = value.trim();
                if v.is_empty() {
                    return Err(format!("{key}: give an enzyme query, e.g. `unique` or `EcoRI BamHI`"));
                }
                self.enzyme_set = v.to_string();
            }
            other => {
                return Err(format!(
                    "unknown alignment setting {other:?}; known: {}, dot-symbol, \
                     consensus-threshold, consensus-ambiguity",
                    Self::KEYS.join(", ")
                ));
            }
        }
        Ok(())
    }

    /// Every setting as `key=value`.
    pub fn pairs(&self) -> Vec<String> {
        vec![
            format!("columns-per-line={}", self.columns_per_line),
            format!("names={}", self.show_names),
            format!("ruler={}", self.show_ruler),
            format!("numbers={}", self.show_numbers),
            format!("match-line={}", self.show_match_line),
            format!("consensus={}", self.show_consensus),
            format!("color-bases={}", self.colour_bases),
            format!("shade-conservation={}", self.shade_conservation),
            format!("dots={}", self.dots_for_matches),
            format!("match-symbol={}", show_char(self.match_symbol)),
            format!("similar-symbol={}", show_char(self.similar_symbol)),
            format!("mismatch-symbol={}", show_char(self.mismatch_symbol)),
            format!("gap-symbol={}", show_char(self.gap_symbol)),
            format!("conserved-symbol={}", show_char(self.conserved_symbol)),
            format!("mismatches={}", self.highlight_mismatches),
            format!("traces={}", self.show_traces),
            format!("features={}", self.show_features),
            format!("primers={}", self.show_primers),
            format!("enzymes={}", self.show_enzymes),
            format!("enzyme-set={}", self.enzyme_set),
            format!("dot-symbol={}", show_char(self.dot_symbol)),
        ]
    }

    /// The settings of `self` that differ from `old`, as `key=value` — what a change
    /// in the pane amounts to as `align-view --set` arguments.
    pub fn changes_from(&self, old: &AlnView) -> Vec<String> {
        let (new, old) = (self.pairs(), old.pairs());
        new.into_iter()
            .zip(old)
            .filter(|(n, o)| n != o)
            .map(|(n, _)| n)
            .collect()
    }
}

/// An alignment and everything saved with it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AlignmentDoc {
    pub format: String,
    pub version: u32,
    pub name: String,
    pub kind: AlignKind,
    /// A short description of the method, for people (`"progressive"`, `"local pairwise"`…).
    pub algorithm: String,
    pub params: AlignParams,
    pub consensus: ConsensusOpts,
    /// The reference row, for [`AlignKind::Reference`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub reference: Option<usize>,
    pub rows: Vec<AlnRow>,
    pub view: AlnView,
    /// What was done to the sequences before they were aligned, for people: a circular sequence
    /// reverse-complemented and rotated to start where the first one does.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
}

impl Default for AlignmentDoc {
    fn default() -> Self {
        Self {
            format: FORMAT_TAG.to_string(),
            version: FORMAT_VERSION,
            name: String::new(),
            kind: AlignKind::Msa,
            algorithm: String::new(),
            params: AlignParams::default(),
            consensus: ConsensusOpts::default(),
            reference: None,
            rows: Vec::new(),
            view: AlnView::default(),
            notes: Vec::new(),
        }
    }
}

/// The method as a phrase: `"progressive"`, `"progressive, refined ×2"`, `"global
/// pairwise"`, `"local to a reference"`…
pub fn describe_method(kind: AlignKind, p: &AlignParams) -> String {
    use crate::align::AlignMode;
    let mode = match p.mode {
        AlignMode::Global => "global",
        AlignMode::Local => "local",
        AlignMode::Auto => "automatic",
    };
    match kind {
        AlignKind::Msa if p.refine_rounds > 0 => {
            format!("progressive, refined ×{}", p.refine_rounds)
        }
        AlignKind::Msa => "progressive".to_string(),
        AlignKind::Pairwise => format!("{mode} pairwise"),
        AlignKind::Reference => format!("{mode}, each to a reference"),
    }
}

impl AlignmentDoc {
    /// Build a document from an alignment. `sources[i]` says where row `i`'s sequence
    /// came from; `lengths[i]` is its full length.
    pub fn from_alignment(
        name: impl Into<String>,
        al: &Alignment,
        kind: AlignKind,
        reference: Option<usize>,
        params: AlignParams,
        sources: &[Option<String>],
        lengths: &[usize],
    ) -> Self {
        // An automatic alignment records what it came to: local if any sequence was cut to a
        // stretch, global if every one went end to end.
        let mut params = params;
        if params.mode == crate::align::AlignMode::Auto {
            let whole = al
                .spans
                .iter()
                .enumerate()
                .all(|(i, s)| s.0 == 0 && s.1 >= lengths.get(i).copied().unwrap_or(s.1));
            params.mode = if whole {
                crate::align::AlignMode::Global
            } else {
                crate::align::AlignMode::Local
            };
        }
        let rows = (0..al.rows.len())
            .map(|i| AlnRow {
                name: al.names[i].clone(),
                source: sources.get(i).cloned().flatten(),
                start: al.spans[i].0,
                end: al.spans[i].1,
                length: lengths.get(i).copied().unwrap_or(al.spans[i].1),
                aligned: String::from_utf8_lossy(&al.rows[i]).into_owned(),
                features: Vec::new(),
                primers: Vec::new(),
                trace: None,
            })
            .collect();
        Self {
            name: name.into(),
            kind,
            algorithm: describe_method(kind, &params),
            params,
            reference,
            rows,
            ..Self::default()
        }
    }

    /// The alignment this document holds.
    pub fn alignment(&self) -> Alignment {
        Alignment {
            names: self.rows.iter().map(|r| r.name.clone()).collect(),
            rows: self
                .rows
                .iter()
                .map(|r| r.aligned.as_bytes().to_vec())
                .collect(),
            spans: self.rows.iter().map(|r| (r.start, r.end)).collect(),
        }
    }

    /// The reference row, when this alignment has one.
    pub fn reference_row(&self) -> Option<usize> {
        self.reference.filter(|&r| r < self.rows.len())
    }

    /// The row the "dots for matches" view compares against: the reference, else the first.
    pub fn comparison_row(&self) -> usize {
        self.reference_row().unwrap_or(0)
    }

    /// The document as JSON text.
    pub fn to_json(&self) -> Result<String, String> {
        serde_json::to_string_pretty(self).map_err(|e| e.to_string())
    }

    /// Read a document from JSON text, checking it is an alignment this build can read.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let doc: Self =
            serde_json::from_str(text).map_err(|e| format!("not an alignment file: {e}"))?;
        if doc.format != FORMAT_TAG {
            return Err(format!(
                "not a SeqForge alignment (format is {:?}, expected {FORMAT_TAG:?})",
                doc.format
            ));
        }
        if doc.version > FORMAT_VERSION {
            return Err(format!(
                "this alignment was saved by a newer SeqForge (file version {}, this reads up to {FORMAT_VERSION})",
                doc.version
            ));
        }
        if doc.rows.is_empty() {
            return Err("the alignment has no rows".to_string());
        }
        let len = doc.rows[0].aligned.len();
        if let Some(r) = doc.rows.iter().find(|r| r.aligned.len() != len) {
            return Err(format!(
                "row {:?} is {} columns long but the first row is {len}",
                r.name,
                r.aligned.len()
            ));
        }
        if doc.rows.iter().any(|r| !r.aligned.is_ascii()) {
            return Err("alignment rows must be plain ASCII".to_string());
        }
        Ok(doc)
    }

    /// Write the document to `path`.
    /// Each read's chromatogram is written into the file, so the alignment reopens as it was
    /// even if the `.ab1` files are moved.
    pub fn write(&self, path: &Path) -> Result<(), String> {
        let mut doc = self.clone();
        for row in &mut doc.rows {
            row.trace = row.trace.as_ref().map(AlnTrace::embedded);
        }
        let text = doc.to_json()?;
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        }
        std::fs::write(path, text).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// Read a document from `path`.
    pub fn read(path: &Path) -> Result<Self, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Self::from_json(&text).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// Change one view or consensus setting by its key (the `align-view --set` keys).
    pub fn set_option(&mut self, key: &str, value: &str) -> Result<(), String> {
        match key.trim().to_ascii_lowercase().replace('_', "-").as_str() {
            "consensus-threshold" => {
                let t: f64 = value
                    .trim()
                    .parse()
                    .map_err(|_| format!("consensus-threshold: {value:?} is not a number"))?;
                if !(t > 0.0 && t <= 1.0) {
                    return Err("consensus-threshold: use a number above 0 and up to 1".into());
                }
                self.consensus.threshold = t;
                Ok(())
            }
            "consensus-ambiguity" => {
                self.consensus.ambiguity_codes = parse_bool("consensus-ambiguity", value)?;
                Ok(())
            }
            _ => self.view.set(key, value),
        }
    }

    /// Every view and consensus setting as `key=value`.
    pub fn options(&self) -> Vec<String> {
        let mut v = self.view.pairs();
        v.push(format!("consensus-threshold={}", self.consensus.threshold));
        v.push(format!(
            "consensus-ambiguity={}",
            self.consensus.ambiguity_codes
        ));
        v
    }

    /// The number of columns.
    pub fn columns(&self) -> usize {
        self.rows.first().map_or(0, |r| r.aligned.len())
    }

    /// Whether `path` names an alignment file.
    pub fn is_alignment_path(path: &Path) -> bool {
        path.extension()
            .and_then(|e| e.to_str())
            .is_some_and(|e| e.eq_ignore_ascii_case(EXTENSION))
    }

    /// Gaps in a row, for a quick summary.
    pub fn gap_count(&self, row: usize) -> usize {
        self.rows[row].aligned.bytes().filter(|b| *b == GAP).count()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::align::AlignMode;
    use crate::matrix::SubMatrix;

    const BASE: &str = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";

    fn named(n: &str, s: &str) -> Named {
        (n.to_string(), s.as_bytes().to_vec())
    }

    fn doc() -> AlignmentDoc {
        let mut other = BASE.to_string();
        other.replace_range(5..8, "CCC");
        let seqs = vec![named("a", BASE), named("b", &other), named("c", &BASE[3..])];
        let p = AlignParams::default();
        let al = run_alignment(&seqs, AlignKind::Msa, None, &p).unwrap();
        AlignmentDoc::from_alignment(
            "test",
            &al,
            AlignKind::Msa,
            None,
            p,
            &[Some("a.gb".into()), None, None],
            &[BASE.len(), other.len(), BASE.len() - 3],
        )
    }

    #[test]
    fn a_document_round_trips_through_json_unchanged() {
        let d = doc();
        let back = AlignmentDoc::from_json(&d.to_json().unwrap()).unwrap();
        assert_eq!(back, d);
        assert_eq!(back.alignment(), d.alignment());
        assert_eq!(back.rows[0].source.as_deref(), Some("a.gb"));
        assert_eq!(back.algorithm, "progressive");
    }

    #[test]
    fn a_document_survives_a_file() {
        let dir = std::env::temp_dir().join(format!("seqforge-aln-{}", std::process::id()));
        let path = dir.join("x.sfaln");
        let d = doc();
        d.write(&path).unwrap();
        assert_eq!(AlignmentDoc::read(&path).unwrap(), d);
        assert!(AlignmentDoc::is_alignment_path(&path));
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn base64_round_trips_every_length() {
        for n in 0..9usize {
            let bytes: Vec<u8> = (0..n as u8).map(|b| b.wrapping_mul(97).wrapping_add(200)).collect();
            assert_eq!(base64_decode(&base64_encode(&bytes)).unwrap(), bytes, "{n} bytes");
        }
        assert_eq!(base64_encode(b"Man"), "TWFu");
        assert_eq!(base64_encode(b"Ma"), "TWE=");
        assert_eq!(base64_decode("TWE=").unwrap(), b"Ma");
        assert!(base64_decode("T*Fu").is_none());
    }

    #[test]
    fn a_saved_alignment_keeps_its_chromatograms_without_the_ab1_file() {
        let dir = std::env::temp_dir().join(format!("seqforge-aln-trace-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let ab1 = dir.join("read.ab1");
        std::fs::write(&ab1, crate::synthetic_ab1(b"ACGTACGT", &[40; 8], "read")).unwrap();
        let mut d = doc();
        d.rows[1].trace = Some(AlnTrace {
            path: ab1.display().to_string(),
            reversed: false,
            left: 0,
            right: 8,
            data: None,
        });
        let sfaln = dir.join("x.sfaln");
        d.write(&sfaln).unwrap();
        std::fs::remove_file(&ab1).unwrap();
        let back = AlignmentDoc::read(&sfaln).unwrap();
        let trace = back.rows[1].trace.as_ref().unwrap();
        assert!(trace.data.is_some(), "the file's bytes are in the alignment");
        assert_eq!(trace.load().unwrap().bases, b"ACGTACGT");
        // Saving it again keeps them, and nothing else changed.
        back.write(&sfaln).unwrap();
        assert_eq!(AlignmentDoc::read(&sfaln).unwrap(), back);
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn missing_fields_take_their_defaults_and_bad_files_say_why() {
        // A hand-written minimal file: settings it omits default.
        let min = r#"{"rows":[{"name":"a","start":0,"end":3,"length":3,"aligned":"ACG"},
                              {"name":"b","start":0,"end":2,"length":2,"aligned":"A-G"}]}"#;
        let d = AlignmentDoc::from_json(min).unwrap();
        assert_eq!(d.view, AlnView::default());
        assert_eq!(d.params, AlignParams::default());
        assert!(
            AlignmentDoc::from_json("{}")
                .unwrap_err()
                .contains("no rows")
        );
        assert!(AlignmentDoc::from_json("nonsense").is_err());
        let other = min.replace("{\"rows\"", "{\"format\":\"something-else\",\"rows\"");
        assert!(
            AlignmentDoc::from_json(&other)
                .unwrap_err()
                .contains("not a SeqForge")
        );
        let newer = min.replace("{\"rows\"", "{\"version\":99,\"rows\"");
        assert!(
            AlignmentDoc::from_json(&newer)
                .unwrap_err()
                .contains("newer")
        );
        let ragged = min.replace("A-G", "A-");
        assert!(
            AlignmentDoc::from_json(&ragged)
                .unwrap_err()
                .contains("columns long")
        );
    }

    #[test]
    fn view_settings_are_set_by_key_listed_and_diffed() {
        let mut v = AlnView::default();
        v.set("columns-per-line", "80").unwrap();
        v.set("dots", "yes").unwrap();
        v.set("match_symbol", "space").unwrap();
        v.set("gap-symbol", "~").unwrap();
        assert_eq!(v.columns_per_line, 80);
        v.set("columns-per-line", "0").unwrap();
        assert_eq!(v.columns_per_line, 0, "0 fits the window");
        v.set("columns-per-line", "80").unwrap();
        assert!(v.dots_for_matches);
        assert_eq!((v.match_symbol, v.gap_symbol), (' ', '~'));
        // Bad values and unknown keys say why and change nothing.
        for (k, val) in [
            ("columns-per-line", "5"),
            ("ruler", "maybe"),
            ("gap-symbol", "ab"),
            ("nope", "1"),
        ] {
            let before = v.clone();
            assert!(v.set(k, val).is_err(), "{k}={val}");
            assert_eq!(v, before);
        }
        // Every key the list names is accepted, and the pairs round-trip.
        let mut w = AlnView::default();
        for p in v.pairs() {
            let (k, val) = p.split_once('=').unwrap();
            w.set(k, val).unwrap();
        }
        assert_eq!(w, v);
        assert!(
            AlnView::KEYS
                .iter()
                .all(|k| v.pairs().iter().any(|p| p.starts_with(k)))
        );
        // A change in the pane amounts to just the settings that moved.
        assert_eq!(
            v.changes_from(&AlnView::default()),
            [
                "columns-per-line=80",
                "dots=true",
                "match-symbol=space",
                "gap-symbol=~"
            ]
        );
        assert!(v.changes_from(&v).is_empty());
    }

    #[test]
    fn consensus_options_are_set_through_the_same_keys() {
        let mut d = AlignmentDoc::default();
        d.set_option("consensus-threshold", "0.75").unwrap();
        d.set_option("consensus-ambiguity", "off").unwrap();
        assert!((d.consensus.threshold - 0.75).abs() < 1e-9 && !d.consensus.ambiguity_codes);
        assert!(d.set_option("consensus-threshold", "0").is_err());
        assert!(d.set_option("consensus-threshold", "1.5").is_err());
        assert!(
            d.options()
                .contains(&"consensus-threshold=0.75".to_string())
        );
    }

    const PROT: &str = "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV";

    fn protein_seqs() -> Vec<Named> {
        // A deletion, a conservative substitution (I→V) and a radical one (K→W).
        let mut del = PROT.to_string();
        del.replace_range(20..24, "");
        let mut sub = PROT.to_string();
        sub.replace_range(5..6, "V");
        sub.replace_range(15..16, "W");
        vec![named("a", PROT), named("del", &del), named("sub", &sub)]
    }

    #[test]
    fn proteins_align_losslessly_under_a_matrix_and_score_by_it() {
        let seqs = protein_seqs();
        let p = AlignParams::protein();
        assert_eq!(p.molecule(), seqforge_core::Molecule::Protein);
        let al = run_alignment(&seqs, AlignKind::Msa, None, &p).unwrap();
        for ((_, orig), row) in seqs.iter().zip(&al.rows) {
            let back: Vec<u8> = row.iter().copied().filter(|c| *c != GAP).collect();
            assert_eq!(&back, orig, "an alignment never changes a sequence");
        }
        // The 4-residue deletion is one gap run in `del`.
        let del = String::from_utf8(al.rows[1].clone()).unwrap();
        assert_eq!(del.matches('-').count(), 4, "{del}");
        // Identity and similarity: the substitutions cost identity; I→V is similar, K→W is not.
        let s = al.pair_stats(0, 2, &p);
        assert_eq!(s.aligned, PROT.len());
        assert_eq!(s.identical, PROT.len() - 2);
        assert_eq!(
            s.similar,
            PROT.len() - 1,
            "only the K→W change is a mismatch"
        );
        assert_eq!(s.mismatches, 1);
        // The score is the matrix's: 4 + the rest of the identities, less the two changes.
        let manual: i32 = PROT
            .bytes()
            .zip(&al.rows[2])
            .map(|(a, b)| SubMatrix::Blosum62.score(a, *b).unwrap())
            .sum();
        assert!(
            (s.score - f64::from(manual)).abs() < 1e-9,
            "{} vs {manual}",
            s.score
        );
    }

    #[test]
    fn protein_similarity_follows_the_matrix() {
        use crate::{PairClass, classify_in};
        let b = SubMatrix::Blosum62;
        assert_eq!(classify_in(b, b'I', b'I'), PairClass::Identical);
        assert_eq!(classify_in(b, b'I', b'V'), PairClass::Similar);
        assert_eq!(classify_in(b, b'D', b'E'), PairClass::Similar);
        assert_eq!(classify_in(b, b'W', b'G'), PairClass::Mismatch);
        assert_eq!(
            classify_in(b, b'X', b'G'),
            PairClass::Similar,
            "X is anything"
        );
        assert_eq!(classify_in(b, b'A', b'-'), PairClass::Gap);
        // A nucleotide matrix keeps the transition rule.
        assert_eq!(
            classify_in(SubMatrix::Nucleotide, b'A', b'G'),
            PairClass::Similar
        );
    }

    #[test]
    fn a_protein_consensus_uses_residue_ambiguity_codes() {
        let seqs = vec![
            named("a", "MKDAV"),
            named("b", "MKNAV"),
            named("c", "MKDAI"),
        ];
        let p = AlignParams::protein();
        let al = run_alignment(&seqs, AlignKind::Msa, None, &p).unwrap();
        let strict = ConsensusOpts {
            threshold: 0.9,
            ambiguity_codes: true,
        };
        let c = String::from_utf8(al.consensus_by(&strict, &p)).unwrap();
        assert_eq!(c, "MKBAX", "D/N is B; V/I covers no ambiguity code, so X");
        let plain = ConsensusOpts {
            threshold: 0.9,
            ambiguity_codes: false,
        };
        assert_eq!(
            String::from_utf8(al.consensus_by(&plain, &p)).unwrap(),
            "MKXAX"
        );
        // At a simple majority the commonest residue wins.
        let maj = String::from_utf8(al.consensus_by(&ConsensusOpts::default(), &p)).unwrap();
        assert_eq!(maj, "MKDAV");
        assert_eq!(
            al.consensus_sequence_by(&ConsensusOpts::default(), &p),
            b"MKDAV"
        );
    }

    #[test]
    fn local_and_reference_protein_alignment_work() {
        let core = "GDGTQDNLSGAEKAVQVKVKALPDAQ";
        let seqs = vec![
            named("domain", &format!("WWWWWWWWWW{core}HHHHHHHHHH")),
            named("other", &format!("PPPPPPPPP{core}CCCCCCCCC")),
        ];
        let local = AlignParams {
            mode: crate::align::AlignMode::Local,
            ..AlignParams::protein()
        };
        let al = run_alignment(&seqs, AlignKind::Pairwise, None, &local).unwrap();
        assert_eq!(String::from_utf8(al.rows[0].clone()).unwrap(), core);
        assert_eq!(al.spans[0], (10, 10 + core.len()));
        let star = run_alignment(
            &seqs,
            AlignKind::Reference,
            Some(0),
            &AlignParams::protein(),
        )
        .unwrap();
        assert_eq!(star.rows.len(), 2);
        // A matrix alignment round-trips through a document.
        let doc =
            AlignmentDoc::from_alignment("p", &al, AlignKind::Pairwise, None, local, &[], &[]);
        let back = AlignmentDoc::from_json(&doc.to_json().unwrap()).unwrap();
        assert_eq!(back.params.matrix, SubMatrix::Blosum62);
        assert_eq!(back.params.molecule(), seqforge_core::Molecule::Protein);
    }

    #[test]
    fn run_alignment_dispatches_on_kind() {
        let two = vec![named("a", BASE), named("b", &BASE[5..])];
        let p = AlignParams::default();
        assert!(run_alignment(&two, AlignKind::Pairwise, None, &p).is_ok());
        assert!(run_alignment(&two, AlignKind::Reference, None, &p).is_err());
        assert!(run_alignment(&two, AlignKind::Reference, Some(0), &p).is_ok());
        let three = vec![named("a", BASE), named("b", BASE), named("c", BASE)];
        assert!(run_alignment(&three, AlignKind::Pairwise, None, &p).is_err());
        let local = AlignParams {
            mode: AlignMode::Local,
            ..p
        };
        assert_eq!(
            describe_method(AlignKind::Pairwise, &local),
            "local pairwise"
        );
        assert_eq!(AlignKind::parse("Ref"), Some(AlignKind::Reference));
    }

    #[test]
    fn refinement_never_scores_worse_and_stays_lossless() {
        let mut seqs = vec![named("a", BASE)];
        for (i, cut) in [4usize, 9, 15, 21].into_iter().enumerate() {
            let mut s = BASE.to_string();
            s.remove(cut);
            s.insert_str(cut + 7, "GG");
            seqs.push(named(&format!("v{i}"), &s));
        }
        let plain = AlignParams::default();
        let refined = AlignParams {
            refine_rounds: 3,
            ..plain
        };
        let a = run_alignment(&seqs, AlignKind::Msa, None, &plain).unwrap();
        let b = run_alignment(&seqs, AlignKind::Msa, None, &refined).unwrap();
        assert!(b.sum_of_pairs(&plain) >= a.sum_of_pairs(&plain) - 1e-9);
        for ((_, orig), row) in seqs.iter().zip(&b.rows) {
            let back: Vec<u8> = row.iter().copied().filter(|c| *c != GAP).collect();
            assert_eq!(&back, orig);
        }
        assert_eq!(b.names, a.names);
    }
}
