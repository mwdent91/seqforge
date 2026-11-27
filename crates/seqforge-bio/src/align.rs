//! Multiple sequence alignment of nucleotide sequences.
//!
//! A classic *progressive* alignment, kept deliberately small and deterministic:
//!
//! 1. **Distances** — every pair is compared by the 8-mers they share (fast and
//!    alignment-free), which is plenty to decide who is most alike.
//! 2. **Guide tree** — UPGMA over those distances: the most similar sequences are
//!    joined first.
//! 3. **Progressive alignment** — walking the tree from the leaves up, two
//!    groups of already-aligned sequences are aligned *as profiles* (column
//!    against column) with affine gap costs (Gotoh). Gaps already placed are
//!    never moved ("once a gap, always a gap"), the usual progressive trade-off.
//!
//! By default **end gaps are free**, so a sequence that is simply shorter, or that
//! starts a little later (a Sanger read against a reference, a fragment against
//! its plasmid), is not penalised for the part it lacks. Sequences are compared as
//! written: circular molecules with different origins should be rotated to a
//! common start first.
//!
//! Cost: every pairwise step fills a `len × len` table, which is capped
//! ([`MAX_CELLS`], about 8,000 × 8,000). Longer groups, such as two plasmids, are split at
//! stretches both share exactly once and aligned piece by piece ([`align_profiles_big`]); only
//! sequences that are long and also share no such stretch are refused.

use std::collections::HashSet;

use seqforge_core::Molecule;
use serde::{Deserialize, Serialize};

use crate::matrix::{IDX_N, NSYM, SubMatrix, sym_index};

/// The most sequences one alignment will take.
pub const MAX_SEQUENCES: usize = 64;
/// The largest table (columns of one group × columns of the other) one step may
/// fill — about 8,000 × 8,000 bases. Longer alignments are split at shared stretches first.
pub const MAX_CELLS: usize = 64_000_000;
/// The gap character in aligned rows.
pub const GAP: u8 = b'-';

/// How two sequences are paired up. Applies to pairwise and to-reference alignment;
/// a multiple alignment is always global.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "lowercase")]
pub enum AlignMode {
    /// End to end (Needleman–Wunsch with affine gaps).
    #[default]
    Global,
    /// Only the best-matching stretch (Smith–Waterman with affine gaps).
    Local,
    /// Choose for each pair of sequences from their lengths: global when they are alike in length
    /// (two whole plasmids), local when one is much shorter than the other (a read or an insert
    /// against a plasmid). See [`AlignMode::resolve`].
    Auto,
}

impl AlignMode {
    /// A pair is aligned end to end by `Auto` when the shorter sequence is at least this share
    /// of the longer one, and locally otherwise.
    pub const AUTO_RATIO: f64 = 0.5;

    /// The mode that pairs sequences of these two lengths: itself, except that `Auto` becomes
    /// `Global` when the shorter is at least [`AUTO_RATIO`](Self::AUTO_RATIO) of the longer and
    /// `Local` when it is less. Never returns `Auto`.
    pub fn resolve(self, a_len: usize, b_len: usize) -> Self {
        match self {
            Self::Auto => {
                let (short, long) = (a_len.min(b_len), a_len.max(b_len));
                if long == 0 || short as f64 >= Self::AUTO_RATIO * long as f64 {
                    Self::Global
                } else {
                    Self::Local
                }
            }
            fixed => fixed,
        }
    }

    /// The word used on the command line and in files.
    pub fn word(self) -> &'static str {
        match self {
            Self::Global => "global",
            Self::Local => "local",
            Self::Auto => "auto",
        }
    }

    /// Parse [`word`](Self::word) (case-insensitive).
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "global" => Some(Self::Global),
            "local" => Some(Self::Local),
            "auto" | "automatic" => Some(Self::Auto),
            _ => None,
        }
    }
}

/// Scores and options for [`align`] and the pairwise / reference alignments.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(default)]
pub struct AlignParams {
    /// Score for two identical bases.
    pub match_score: i32,
    /// Score for two different bases (negative).
    pub mismatch: i32,
    /// Cost of starting a gap (negative); a gap of length `n` costs
    /// `gap_open + n * gap_extend`.
    pub gap_open: i32,
    /// Cost of each gap column (negative).
    pub gap_extend: i32,
    /// Do not charge for gaps at the ends of the alignment.
    pub free_end_gaps: bool,
    /// Global or local pairing (pairwise and to-reference alignments).
    pub mode: AlignMode,
    /// Rounds of iterative refinement of a multiple alignment: each sequence in turn
    /// is lifted out and realigned against the rest, kept if the sum-of-pairs score
    /// improves. `0` is the plain progressive alignment.
    pub refine_rounds: u32,
    /// How residues are scored. [`SubMatrix::Nucleotide`] uses `match_score` and
    /// `mismatch`; a protein matrix replaces them (`gap_open` / `gap_extend` still
    /// apply) and makes this a protein alignment.
    pub matrix: SubMatrix,
    /// The reference of a to-reference alignment is a circular sequence: a sequence much shorter
    /// than it may run across its origin, and is then laid on the reference carried on past its
    /// end (see [`align_to_reference`](crate::align_to_reference)).
    pub circular_reference: bool,
}

impl AlignParams {
    /// What the sequences being aligned are.
    pub fn molecule(&self) -> Molecule {
        self.matrix.molecule()
    }

    /// The usual starting point for a protein alignment: BLOSUM62 with a gap of one
    /// column costing 11 and each further column 1.
    pub fn protein() -> Self {
        Self {
            matrix: SubMatrix::Blosum62,
            gap_open: -10,
            gap_extend: -1,
            ..Self::default()
        }
    }
}

impl Default for AlignParams {
    fn default() -> Self {
        Self {
            match_score: 5,
            mismatch: -4,
            gap_open: -10,
            gap_extend: -2,
            free_end_gaps: true,
            mode: AlignMode::Global,
            refine_rounds: 0,
            matrix: SubMatrix::Nucleotide,
            circular_reference: false,
        }
    }
}

/// An alignment: one row per input sequence, all the same length, with
/// [`GAP`] where a sequence has no base.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Alignment {
    pub names: Vec<String>,
    pub rows: Vec<Vec<u8>>,
    /// Per row, the `[start, end)` stretch of the source sequence it shows. The whole
    /// sequence for a global alignment; a local alignment shows only its best stretch.
    pub spans: Vec<(usize, usize)>,
}

impl Alignment {
    /// An alignment whose rows each show their whole sequence (gaps removed).
    pub fn new(names: Vec<String>, rows: Vec<Vec<u8>>) -> Self {
        let spans = rows
            .iter()
            .map(|r| (0, r.iter().filter(|b| **b != GAP).count()))
            .collect();
        Self { names, rows, spans }
    }

    /// Number of columns.
    pub fn len(&self) -> usize {
        self.rows.first().map_or(0, Vec::len)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Per column, the fraction of sequences carrying the commonest base (`0.0` for
    /// an all-gap column). A column is *conserved* when it is `1.0`.
    pub fn conservation(&self) -> Vec<f64> {
        let n = self.rows.len().max(1) as f64;
        (0..self.len())
            .map(|c| {
                let mut counts = [0usize; NSYM];
                for r in &self.rows {
                    if let Some(i) = sym_index(r[c]) {
                        counts[i] += 1;
                    }
                }
                counts.into_iter().max().unwrap_or(0) as f64 / n
            })
            .collect()
    }

    /// Number of fully conserved columns (every sequence has the same base).
    pub fn conserved_columns(&self) -> usize {
        self.conservation().iter().filter(|&&c| c >= 1.0).count()
    }

    /// The consensus: per column the commonest base, `-` where fewer than half of
    /// the sequences have a base, `N` on a tie.
    pub fn consensus(&self) -> Vec<u8> {
        let n = self.rows.len();
        (0..self.len())
            .map(|c| {
                let mut counts = [0usize; 5];
                let mut bases = 0;
                for r in &self.rows {
                    if let Some(i) = base_index(r[c]) {
                        counts[i] += 1;
                        bases += 1;
                    }
                }
                if bases * 2 < n || bases == 0 {
                    return GAP;
                }
                let top = counts.into_iter().max().unwrap_or(0);
                let winners: Vec<usize> = (0..5).filter(|&i| counts[i] == top).collect();
                match winners.as_slice() {
                    [i] => BASES[*i],
                    _ => b'N',
                }
            })
            .collect()
    }

    /// Pairwise identity: for every pair, the fraction of columns where both have a
    /// base and the bases agree, out of the columns where both have one. `1.0` on
    /// the diagonal.
    pub fn pairwise_identity(&self) -> Vec<Vec<f64>> {
        let n = self.rows.len();
        let mut m = vec![vec![1.0; n]; n];
        for (i, ri) in self.rows.iter().enumerate() {
            for (j, rj) in self.rows.iter().enumerate().skip(i + 1) {
                let (mut both, mut same) = (0usize, 0usize);
                for (a, b) in ri.iter().zip(rj) {
                    if *a != GAP && *b != GAP {
                        both += 1;
                        if a.eq_ignore_ascii_case(b) {
                            same += 1;
                        }
                    }
                }
                let id = if both == 0 {
                    0.0
                } else {
                    same as f64 / both as f64
                };
                m[i][j] = id;
                m[j][i] = id;
            }
        }
        m
    }

    /// The mean of the off-diagonal pairwise identities (`1.0` for one sequence).
    pub fn mean_identity(&self) -> f64 {
        let m = self.pairwise_identity();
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

    /// Aligned FASTA: `>name` and the row wrapped at 60 columns.
    pub fn to_fasta(&self) -> String {
        let mut s = String::new();
        for (name, row) in self.names.iter().zip(&self.rows) {
            s.push('>');
            s.push_str(name);
            s.push('\n');
            for chunk in row.chunks(60) {
                s.push_str(&String::from_utf8_lossy(chunk));
                s.push('\n');
            }
        }
        s
    }

    /// Clustal-style text: blocks of 60 columns, names on the left, a `*` under every
    /// fully conserved column.
    pub fn to_clustal(&self) -> String {
        let width = self
            .names
            .iter()
            .map(|n| n.chars().count())
            .max()
            .unwrap_or(0)
            .max(8)
            + 2;
        let cons = self.conservation();
        let mut s = String::from("CLUSTAL multiple sequence alignment (SeqForge)\n\n");
        let mut start = 0;
        while start < self.len() {
            let end = (start + 60).min(self.len());
            for (name, row) in self.names.iter().zip(&self.rows) {
                s.push_str(&format!(
                    "{name:<width$}{}\n",
                    String::from_utf8_lossy(&row[start..end])
                ));
            }
            s.push_str(&" ".repeat(width));
            for c in &cons[start..end] {
                s.push(if *c >= 1.0 { '*' } else { ' ' });
            }
            s.push_str("\n\n");
            start = end;
        }
        s
    }
}

pub(crate) const BASES: [u8; 5] = [b'A', b'C', b'G', b'T', b'N'];

/// 0..=4 for A C G T N; `None` for a gap.
pub(crate) fn base_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        GAP => None,
        _ => Some(4),
    }
}

/// What a sequence is scored as: for DNA, upper-case with U as T and anything that is
/// not A C G T as N; for a protein, upper-case letters and `*`, anything else as `X`.
pub(crate) fn normalise(seq: &[u8], molecule: Molecule) -> Vec<u8> {
    seq.iter()
        .filter(|b| !b.is_ascii_whitespace() && **b != GAP)
        .map(|b| {
            let u = b.to_ascii_uppercase();
            if molecule.is_protein() {
                if u.is_ascii_uppercase() || u == b'*' {
                    u
                } else {
                    b'X'
                }
            } else {
                match u {
                    b'A' => b'A',
                    b'C' => b'C',
                    b'G' => b'G',
                    b'T' | b'U' => b'T',
                    _ => b'N',
                }
            }
        })
        .collect()
}

// ── Guide tree ────────────────────────────────────────────────────────────────

/// The set of 3-mers of a protein, packed five bits a residue.
fn residue_kmers(seq: &[u8]) -> HashSet<u32> {
    const K: usize = 3;
    seq.windows(K)
        .filter_map(|w| {
            w.iter().try_fold(0u32, |v, &b| {
                sym_index(b).map(|i| (v << 5) | u32::try_from(i).expect("small"))
            })
        })
        .collect()
}

/// The set of 8-mers of `seq`, packed two bits a base (a k-mer with an `N` is skipped).
fn kmers(seq: &[u8]) -> HashSet<u32> {
    const K: usize = 8;
    let mut out = HashSet::new();
    if seq.len() < K {
        return out;
    }
    let code = |b: u8| match b {
        b'A' => Some(0u32),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' => Some(3),
        _ => None,
    };
    'win: for w in seq.windows(K) {
        let mut v = 0u32;
        for &b in w {
            match code(b) {
                Some(c) => v = (v << 2) | c,
                None => continue 'win,
            }
        }
        out.insert(v);
    }
    out
}

/// Distance between two sequences from their shared 8-mers: `0` identical, `1`
/// nothing in common. Short sequences fall back to a length difference.
fn distance(a: &HashSet<u32>, b: &HashSet<u32>, la: usize, lb: usize) -> f64 {
    let m = a.len().min(b.len());
    if m == 0 {
        let _ = (la, lb);
        return 1.0;
    }
    let shared = a.intersection(b).count();
    1.0 - shared as f64 / m as f64
}

/// A node of the UPGMA tree: a leaf (sequence index) or a join.
enum Node {
    Leaf(usize),
    Join(Box<Node>, Box<Node>),
}

/// UPGMA over the pairwise distances; ties break toward the lowest indices, so the
/// result never depends on hash order.
fn upgma(dist: &[Vec<f64>]) -> Node {
    let n = dist.len();
    let mut nodes: Vec<Option<(Node, usize)>> = (0..n).map(|i| Some((Node::Leaf(i), 1))).collect();
    let mut d: Vec<Vec<f64>> = dist.to_vec();
    for _ in 0..n.saturating_sub(1) {
        let (mut bi, mut bj, mut best) = (0, 1, f64::INFINITY);
        for i in 0..n {
            if nodes[i].is_none() {
                continue;
            }
            for j in (i + 1)..n {
                if nodes[j].is_some() && d[i][j] < best {
                    best = d[i][j];
                    bi = i;
                    bj = j;
                }
            }
        }
        let (ni, si) = nodes[bi].take().expect("live");
        let (nj, sj) = nodes[bj].take().expect("live");
        for k in 0..n {
            if nodes[k].is_some() {
                let v = (d[bi][k] * si as f64 + d[bj][k] * sj as f64) / (si + sj) as f64;
                d[bi][k] = v;
                d[k][bi] = v;
            }
        }
        nodes[bi] = Some((Node::Join(Box::new(ni), Box::new(nj)), si + sj));
    }
    nodes
        .into_iter()
        .flatten()
        .next()
        .map(|(node, _)| node)
        .expect("one node remains")
}

// ── Profile alignment ─────────────────────────────────────────────────────────

/// A group of sequences already aligned to each other: `(input index, aligned row)`.
struct Group {
    rows: Vec<(usize, Vec<u8>)>,
}

impl Group {
    fn len(&self) -> usize {
        self.rows.first().map_or(0, |(_, r)| r.len())
    }

    /// Per column: the share of each residue among all rows (gaps count for nothing).
    fn profile(&self) -> Vec<Col> {
        let n = self.rows.len() as f32;
        (0..self.len())
            .map(|c| {
                let mut f = [0f32; NSYM];
                for (_, r) in &self.rows {
                    if let Some(i) = sym_index(r[c]) {
                        f[i] += 1.0 / n;
                    }
                }
                f
            })
            .collect()
    }
}

/// A profile column: the share of each symbol ([`sym_index`]) at one position.
pub(crate) type Col = [f32; NSYM];

/// The profile of one sequence: a one-hot column per residue.
pub(crate) fn profile_of(seq: &[u8]) -> Vec<Col> {
    seq.iter()
        .map(|&b| {
            let mut f = [0f32; NSYM];
            if let Some(i) = sym_index(b) {
                f[i] = 1.0;
            }
            f
        })
        .collect()
}

/// Substitution score of two residues (indices from [`sym_index`]): a nucleotide pair
/// scores `match_score` / `mismatch` (`N` is neutral); a protein pair is looked up in
/// the matrix.
pub(crate) fn sub_score(p: &AlignParams, a: usize, b: usize) -> f32 {
    match p.matrix.table() {
        Some(t) => f32::from(t[a][b]),
        None => {
            if a == IDX_N || b == IDX_N {
                0.0
            } else if a == b {
                p.match_score as f32
            } else {
                p.mismatch as f32
            }
        }
    }
}

/// A profile column as its non-zero entries.
type Sparse = Vec<(usize, f32)>;

fn sparse(cols: &[Col]) -> Vec<Sparse> {
    cols.iter()
        .map(|c| {
            c.iter()
                .enumerate()
                .filter(|(_, f)| **f != 0.0)
                .map(|(i, f)| (i, *f))
                .collect()
        })
        .collect()
}

/// Score of aligning two profile columns.
fn column_score(p: &AlignParams, x: &Sparse, y: &Sparse) -> f32 {
    let mut s = 0.0;
    for &(a, fa) in x {
        for &(b, fb) in y {
            s += fa * fb * sub_score(p, a, b);
        }
    }
    s
}

/// One step of a profile alignment path.
#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Op {
    /// Column of A against column of B.
    Both,
    /// Column of A against a gap.
    OnlyA,
    /// Column of B against a gap.
    OnlyB,
}

const NEG: f32 = f32::MIN / 4.0;

/// Gotoh alignment of two profiles: the path from start to end.
pub(crate) fn align_profiles(p: &AlignParams, a: &[Col], b: &[Col]) -> Vec<Op> {
    align_core(p, a, b, p.free_end_gaps, p.free_end_gaps)
}

/// [`align_profiles`] with the leading and trailing end gaps free or not on their own: a stretch in
/// the middle of a longer alignment has neither free.
fn align_core(p: &AlignParams, a: &[Col], b: &[Col], free_lead: bool, free_trail: bool) -> Vec<Op> {
    let (sa, sb) = (sparse(a), sparse(b));
    let (n, m) = (a.len(), b.len());
    let open = p.gap_open as f32;
    let ext = p.gap_extend as f32;
    let w = m + 1;
    // One traceback byte per cell: bits 0-1 the state M came from, 2-3 X, 4-5 Y
    // (0 = M, 1 = X, 2 = Y). X consumes a column of A, Y a column of B.
    let mut tb = vec![0u8; (n + 1) * w];
    let mut m_prev = vec![NEG; w];
    let mut x_prev = vec![NEG; w];
    let mut y_prev = vec![NEG; w];
    m_prev[0] = 0.0;
    for j in 1..=m {
        y_prev[j] = if free_lead { 0.0 } else { open + ext * j as f32 };
        tb[j] = 2 << 4;
    }
    // Where the alignment may end: the corner, or — with free trailing gaps — any
    // cell of the last row or last column. `(score, i, j, state)`.
    let mut best: (f32, usize, usize, usize) = (NEG, n, m, 0);
    let mut consider = |cells: [f32; 3], i: usize, j: usize| {
        let (st, score) = argmax3(cells);
        if score > best.0 {
            best = (score, i, j, st);
        }
    };
    let mut m_cur = vec![NEG; w];
    let mut x_cur = vec![NEG; w];
    let mut y_cur = vec![NEG; w];
    for i in 1..=n {
        m_cur[0] = NEG;
        y_cur[0] = NEG;
        x_cur[0] = if free_lead { 0.0 } else { open + ext * i as f32 };
        tb[i * w] = 1 << 2;
        for j in 1..=m {
            let diag = [m_prev[j - 1], x_prev[j - 1], y_prev[j - 1]];
            let (from_m, best_prev) = argmax3(diag);
            m_cur[j] = best_prev + column_score(p, &sa[i - 1], &sb[j - 1]);
            let up = [
                m_prev[j] + open + ext,
                x_prev[j] + ext,
                y_prev[j] + open + ext,
            ];
            let (from_x, vx) = argmax3(up);
            x_cur[j] = vx;
            let left = [
                m_cur[j - 1] + open + ext,
                x_cur[j - 1] + open + ext,
                y_cur[j - 1] + ext,
            ];
            let (from_y, vy) = argmax3(left);
            y_cur[j] = vy;
            tb[i * w + j] = (from_m as u8) | ((from_x as u8) << 2) | ((from_y as u8) << 4);
        }
        if free_trail {
            consider([m_cur[m], x_cur[m], y_cur[m]], i, m);
        }
        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut x_prev, &mut x_cur);
        std::mem::swap(&mut y_prev, &mut y_cur);
    }
    // `*_prev` now hold row `n`.
    if free_trail {
        for j in 0..=m {
            consider([m_prev[j], x_prev[j], y_prev[j]], n, j);
        }
    } else {
        consider([m_prev[m], x_prev[m], y_prev[m]], n, m);
    }
    let (_, ei, ej, end_state) = best;

    // Walk back from the end cell. The part of either profile past it is a free
    // trailing gap.
    let mut path: Vec<Op> = Vec::new();
    for _ in ej..m {
        path.push(Op::OnlyB);
    }
    for _ in ei..n {
        path.push(Op::OnlyA);
    }
    let (mut i, mut j, mut st) = (ei, ej, end_state);
    while i > 0 || j > 0 {
        if i == 0 {
            path.push(Op::OnlyB);
            j -= 1;
            continue;
        }
        if j == 0 {
            path.push(Op::OnlyA);
            i -= 1;
            continue;
        }
        let from = ((tb[i * w + j] >> (st * 2)) & 3) as usize;
        match st {
            0 => {
                path.push(Op::Both);
                i -= 1;
                j -= 1;
            }
            1 => {
                path.push(Op::OnlyA);
                i -= 1;
            }
            _ => {
                path.push(Op::OnlyB);
                j -= 1;
            }
        }
        st = from;
    }
    path.reverse();
    path
}

/// [`align_profiles`] for profiles too long for one table ([`MAX_CELLS`]): long, similar sequences
/// such as two plasmids. Stretches both profiles share exactly once, in the same order, anchor the
/// alignment (each is forced to align to itself), and the stretches between the anchors are aligned
/// the ordinary way, so the table only ever covers the gap between two anchors. The result can score
/// a little below the best alignment of the whole when an anchor sits where that would not have put
/// one. Sequences that are long and share no such stretch cannot be aligned, and say so.
pub(crate) fn align_profiles_big(p: &AlignParams, a: &[Col], b: &[Col]) -> Result<Vec<Op>, String> {
    let (n, m) = (a.len(), b.len());
    if n.saturating_mul(m) <= MAX_CELLS {
        return Ok(align_profiles(p, a, b));
    }
    let k = if p.molecule().is_protein() { 6 } else { 20 };
    let anchors = anchors(&consensus(a), &consensus(b), k);
    if anchors.is_empty() {
        return Err(format!(
            "these sequences are too long to align in one piece ({n} × {m}) and share no long stretch to split them at"
        ));
    }
    let free = p.free_end_gaps;
    let mut path: Vec<Op> = Vec::with_capacity(n.max(m) + n.min(m) / 8);
    let (mut pi, mut pj) = (0usize, 0usize);
    for (idx, &(ai, aj)) in anchors.iter().enumerate() {
        path.extend(segment(p, &a[pi..ai], &b[pj..aj], free && idx == 0, false)?);
        path.extend(std::iter::repeat_n(Op::Both, k));
        pi = ai + k;
        pj = aj + k;
    }
    path.extend(segment(p, &a[pi..], &b[pj..], false, free)?);
    Ok(path)
}

/// One stretch between anchors. A side with nothing in it is all gap.
fn segment(p: &AlignParams, a: &[Col], b: &[Col], free_lead: bool, free_trail: bool) -> Result<Vec<Op>, String> {
    let (n, m) = (a.len(), b.len());
    if n == 0 {
        return Ok(vec![Op::OnlyB; m]);
    }
    if m == 0 {
        return Ok(vec![Op::OnlyA; n]);
    }
    if n.saturating_mul(m) > MAX_CELLS {
        return Err(format!(
            "these sequences are too different to align: {n} × {m} bases lie between two shared stretches, more than one table holds"
        ));
    }
    Ok(align_core(p, a, b, free_lead, free_trail))
}

/// The most frequent symbol of each profile column (`u8::MAX` for a column with none).
fn consensus(cols: &[Col]) -> Vec<u8> {
    cols.iter()
        .map(|c| {
            let mut best = (0usize, c[0]);
            for (i, &x) in c.iter().enumerate().skip(1) {
                if x > best.1 {
                    best = (i, x);
                }
            }
            if best.1 > 0.0 { best.0 as u8 } else { u8::MAX }
        })
        .collect()
}

/// Positions `(i, j)` where a stretch of `k` symbols occurs exactly once in `a` and once in `b`,
/// keeping the longest chain that runs the same way in both and does not overlap itself.
fn anchors(a: &[u8], b: &[u8], k: usize) -> Vec<(usize, usize)> {
    use std::collections::HashMap;
    if a.len() < k || b.len() < k {
        return Vec::new();
    }
    // (count, first position) of each stretch.
    fn index(s: &[u8], k: usize) -> HashMap<&[u8], (u32, usize)> {
        let mut h: HashMap<&[u8], (u32, usize)> = HashMap::new();
        for (i, w) in s.windows(k).enumerate() {
            if w.contains(&u8::MAX) {
                continue;
            }
            h.entry(w).or_insert((0, i)).0 += 1;
        }
        h
    }
    let (ha, hb) = (index(a, k), index(b, k));
    let mut pairs: Vec<(usize, usize)> = ha
        .iter()
        .filter(|(_, (c, _))| *c == 1)
        .filter_map(|(w, (_, i))| hb.get(w).filter(|(c, _)| *c == 1).map(|(_, j)| (*i, *j)))
        .collect();
    pairs.sort_unstable();
    // Longest strictly increasing run of `j` (patience sorting, with back-pointers).
    let mut tails: Vec<usize> = Vec::new(); // the pair ending the best run of each length
    let mut prev: Vec<Option<usize>> = vec![None; pairs.len()];
    for (x, &(_, j)) in pairs.iter().enumerate() {
        let at = tails.partition_point(|&t| pairs[t].1 < j);
        prev[x] = if at > 0 { Some(tails[at - 1]) } else { None };
        if at == tails.len() {
            tails.push(x);
        } else {
            tails[at] = x;
        }
    }
    let mut chain = Vec::new();
    let mut cur = tails.last().copied();
    while let Some(x) = cur {
        chain.push(pairs[x]);
        cur = prev[x];
    }
    chain.reverse();
    // Drop any that overlaps the one before it on either sequence.
    let mut out: Vec<(usize, usize)> = Vec::with_capacity(chain.len());
    for (i, j) in chain {
        if out.last().is_none_or(|&(pi, pj)| i >= pi + k && j >= pj + k) {
            out.push((i, j));
        }
    }
    out
}

/// `(index, value)` of the largest of three, the lowest index on a tie.
fn argmax3(v: [f32; 3]) -> (usize, f32) {
    let mut best = (0, v[0]);
    for (i, &x) in v.iter().enumerate().skip(1) {
        if x > best.1 {
            best = (i, x);
        }
    }
    best
}

/// Join two aligned groups along `path`.
fn merge(a: Group, b: Group, path: &[Op]) -> Group {
    let mut rows: Vec<(usize, Vec<u8>)> = a
        .rows
        .iter()
        .map(|(i, _)| (*i, Vec::with_capacity(path.len())))
        .chain(
            b.rows
                .iter()
                .map(|(i, _)| (*i, Vec::with_capacity(path.len()))),
        )
        .collect();
    let na = a.rows.len();
    let (mut ca, mut cb) = (0usize, 0usize);
    for op in path {
        for (k, (_, row)) in rows.iter_mut().enumerate() {
            let byte = if k < na {
                match op {
                    Op::Both | Op::OnlyA => a.rows[k].1[ca],
                    Op::OnlyB => GAP,
                }
            } else {
                match op {
                    Op::Both | Op::OnlyB => b.rows[k - na].1[cb],
                    Op::OnlyA => GAP,
                }
            };
            row.push(byte);
        }
        match op {
            Op::Both => {
                ca += 1;
                cb += 1;
            }
            Op::OnlyA => ca += 1,
            Op::OnlyB => cb += 1,
        }
    }
    Group { rows }
}

/// Total pairwise score of row `k` against every other row.
fn row_score(rows: &[(usize, Vec<u8>)], k: usize, p: &AlignParams) -> f64 {
    (0..rows.len())
        .filter(|&j| j != k)
        .map(|j| crate::align_stats::pair_score(&rows[k].1, &rows[j].1, p))
        .sum()
}

/// Iterative refinement: lift each sequence out, realign it against the others as a
/// profile, and keep the new arrangement only if its pairwise scores improve.
fn refine(group: &mut Group, p: &AlignParams) {
    let n = group.rows.len();
    if n < 3 {
        return;
    }
    for _ in 0..p.refine_rounds {
        let mut improved = false;
        for k in 0..n {
            let before = row_score(&group.rows, k, p);
            let (idx, row) = group.rows[k].clone();
            // The others, without the columns only the lifted sequence used.
            let others: Vec<&(usize, Vec<u8>)> = group
                .rows
                .iter()
                .enumerate()
                .filter(|(j, _)| *j != k)
                .map(|(_, r)| r)
                .collect();
            let keep: Vec<usize> = (0..group.len())
                .filter(|&c| others.iter().any(|(_, r)| r[c] != GAP))
                .collect();
            let rest = Group {
                rows: others
                    .iter()
                    .map(|(i, r)| (*i, keep.iter().map(|&c| r[c]).collect()))
                    .collect(),
            };
            let bare: Vec<u8> = row.iter().copied().filter(|b| *b != GAP).collect();
            if rest.len().saturating_mul(bare.len()) > MAX_CELLS {
                continue;
            }
            let single = Group {
                rows: vec![(idx, bare)],
            };
            let path = align_profiles(p, &rest.profile(), &single.profile());
            let merged = merge(rest, single, &path);
            let at = merged.rows.len() - 1;
            if row_score(&merged.rows, at, p) > before + 1e-6 {
                // Keep the row order the input had: the lifted row goes back to slot k.
                let mut rows = merged.rows;
                let lifted = rows.pop().expect("merged row");
                rows.insert(k, lifted);
                *group = Group { rows };
                improved = true;
            }
        }
        if !improved {
            break;
        }
    }
}

fn build(node: &Node, seqs: &[Vec<u8>], p: &AlignParams) -> Result<Group, String> {
    match node {
        Node::Leaf(i) => Ok(Group {
            rows: vec![(*i, seqs[*i].clone())],
        }),
        Node::Join(l, r) => {
            let a = build(l, seqs, p)?;
            let b = build(r, seqs, p)?;
            let path = align_profiles_big(p, &a.profile(), &b.profile())?;
            Ok(merge(a, b, &path))
        }
    }
}

/// Align `seqs` (name, bases) into one [`Alignment`], rows in the order given.
pub fn align(seqs: &[(String, Vec<u8>)], params: AlignParams) -> Result<Alignment, String> {
    if seqs.len() < 2 {
        return Err("an alignment needs at least two sequences".to_string());
    }
    if seqs.len() > MAX_SEQUENCES {
        return Err(format!(
            "too many sequences to align ({}; the limit is {MAX_SEQUENCES})",
            seqs.len()
        ));
    }
    let molecule = params.molecule();
    let cleaned: Vec<Vec<u8>> = seqs.iter().map(|(_, s)| normalise(s, molecule)).collect();
    if let Some(i) = cleaned.iter().position(Vec::is_empty) {
        return Err(format!("{:?} has no sequence to align", seqs[i].0));
    }
    let sets: Vec<HashSet<u32>> = cleaned
        .iter()
        .map(|s| {
            if molecule.is_protein() {
                residue_kmers(s)
            } else {
                kmers(s)
            }
        })
        .collect();
    let n = cleaned.len();
    let mut dist = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in (i + 1)..n {
            let d = distance(&sets[i], &sets[j], cleaned[i].len(), cleaned[j].len());
            dist[i][j] = d;
            dist[j][i] = d;
        }
    }
    let tree = upgma(&dist);
    let mut group = build(&tree, &cleaned, &params)?;
    if params.refine_rounds > 0 {
        refine(&mut group, &params);
    }
    let mut rows = vec![Vec::new(); n];
    for (i, row) in group.rows {
        rows[i] = row;
    }
    Ok(Alignment {
        names: seqs.iter().map(|(n, _)| n.clone()).collect(),
        spans: cleaned.iter().map(|s| (0, s.len())).collect(),
        rows,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seqs(list: &[(&str, &str)]) -> Vec<(String, Vec<u8>)> {
        list.iter()
            .map(|(n, s)| ((*n).to_string(), s.as_bytes().to_vec()))
            .collect()
    }

    fn text(a: &Alignment) -> Vec<String> {
        a.rows
            .iter()
            .map(|r| String::from_utf8(r.clone()).unwrap())
            .collect()
    }

    /// Strip the gaps and the row is the input again: an alignment never changes a
    /// sequence.
    fn assert_lossless(input: &[(String, Vec<u8>)], a: &Alignment) {
        for ((_, orig), row) in input.iter().zip(&a.rows) {
            let back: Vec<u8> = row.iter().copied().filter(|b| *b != GAP).collect();
            assert_eq!(back, normalise(orig, Molecule::Dna));
        }
        let len = a.rows[0].len();
        assert!(a.rows.iter().all(|r| r.len() == len), "equal row lengths");
    }

    const BASE: &str = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";

    #[test]
    fn two_long_similar_sequences_align_past_the_table_limit() {
        // 20,000 × 20,000 bases is 400 million cells, far past MAX_CELLS.
        let mut x = 12345u64;
        let mut next = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 33) as usize % 4]
        };
        let a: Vec<u8> = (0..20_000).map(|_| next()).collect();
        let mut b = a.clone();
        for &i in &[500usize, 4000, 9000, 15000, 19000] {
            b[i] = if b[i] == b'A' { b'C' } else { b'A' };
        }
        let ins: Vec<u8> = (0..40).map(|_| next()).collect();
        b.splice(12_000..12_000, ins); // an insertion
        b.drain(6_000..6_030); // a deletion
        assert!(a.len() * b.len() > MAX_CELLS);
        let input = vec![("a".to_string(), a), ("b".to_string(), b)];
        let al = align(&input, AlignParams::default()).unwrap();
        assert_lossless(&input, &al);
        let gaps = |r: &Vec<u8>| r.iter().filter(|c| **c == GAP).count();
        assert_eq!((gaps(&al.rows[0]), gaps(&al.rows[1])), (40, 30));
        let mismatches = al.rows[0].iter().zip(&al.rows[1]).filter(|(p, q)| **p != GAP && **q != GAP && p != q).count();
        assert_eq!(mismatches, 5);
    }

    #[test]
    fn long_unrelated_sequences_are_refused_with_a_reason() {
        let mut x = 99u64;
        let mut next = || {
            x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            b"ACGT"[(x >> 33) as usize % 4]
        };
        let a: Vec<u8> = (0..12_000).map(|_| next()).collect();
        let b: Vec<u8> = (0..12_000).map(|_| next()).collect();
        let input = vec![("a".to_string(), a), ("b".to_string(), b)];
        let e = align(&input, AlignParams::default()).unwrap_err();
        assert!(e.contains("too long") || e.contains("too different"), "{e}");
    }

    #[test]
    fn identical_sequences_align_without_gaps() {
        let input = seqs(&[("a", BASE), ("b", BASE), ("c", BASE)]);
        let a = align(&input, AlignParams::default()).unwrap();
        assert_eq!(text(&a), vec![BASE; 3]);
        assert_eq!(a.conserved_columns(), BASE.len());
        assert!((a.mean_identity() - 1.0).abs() < 1e-9);
        assert_eq!(a.consensus(), BASE.as_bytes());
    }

    #[test]
    fn an_insertion_becomes_a_gap_in_the_other_sequences() {
        let mut with = BASE.to_string();
        with.insert_str(30, "TTTTTT");
        let input = seqs(&[("ref", BASE), ("ins", &with), ("ref2", BASE)]);
        let a = align(&input, AlignParams::default()).unwrap();
        assert_lossless(&input, &a);
        let rows = text(&a);
        assert_eq!(rows[0].len(), BASE.len() + 6);
        assert_eq!(rows[0].matches('-').count(), 6, "{rows:?}");
        assert_eq!(rows[2], rows[0]);
        assert_eq!(rows[1].matches('-').count(), 0);
    }

    #[test]
    fn a_substitution_stays_a_mismatch_not_a_gap() {
        let mut changed = BASE.as_bytes().to_vec();
        changed[20] = if changed[20] == b'A' { b'C' } else { b'A' };
        let input = vec![
            ("a".to_string(), BASE.as_bytes().to_vec()),
            ("b".to_string(), changed),
        ];
        let a = align(&input, AlignParams::default()).unwrap();
        assert_lossless(&input, &a);
        assert_eq!(a.len(), BASE.len(), "no gaps");
        assert_eq!(a.conserved_columns(), BASE.len() - 1);
        let id = a.pairwise_identity();
        assert!((id[0][1] - (BASE.len() - 1) as f64 / BASE.len() as f64).abs() < 1e-9);
    }

    #[test]
    fn a_shorter_sequence_gets_free_end_gaps() {
        let part = &BASE[10..50];
        let input = seqs(&[("full", BASE), ("part", part)]);
        let a = align(&input, AlignParams::default()).unwrap();
        assert_lossless(&input, &a);
        let rows = text(&a);
        assert_eq!(
            rows[1],
            format!("{}{}{}", "-".repeat(10), part, "-".repeat(BASE.len() - 50))
        );
        // Charging for end gaps does not change what lines up here either, but it
        // may not move the fragment off its place: the bases still pair up.
        let p = AlignParams {
            free_end_gaps: false,
            ..AlignParams::default()
        };
        let b = align(&input, p).unwrap();
        assert_lossless(&input, &b);
    }

    #[test]
    fn rows_come_back_in_input_order_and_the_result_is_deterministic() {
        let mut other = BASE.to_string();
        other.replace_range(5..8, "CCC");
        let input = seqs(&[("z", &other), ("a", BASE), ("m", BASE)]);
        let one = align(&input, AlignParams::default()).unwrap();
        let two = align(&input, AlignParams::default()).unwrap();
        assert_eq!(one, two);
        assert_eq!(one.names, ["z", "a", "m"]);
        assert_lossless(&input, &one);
    }

    #[test]
    fn lowercase_rna_and_odd_characters_are_normalised() {
        let input = seqs(&[
            ("a", "augc augc augc augc augc"),
            ("b", "ATGCATGCATGCATGCATGC"),
        ]);
        let a = align(&input, AlignParams::default()).unwrap();
        assert!(
            a.rows
                .iter()
                .all(|r| r.iter().all(|b| b"ACGTN-".contains(b)))
        );
        let c = align(
            &seqs(&[("a", "ACGTRYACGTACGTAC"), ("b", "ACGTNNACGTACGTAC")]),
            AlignParams::default(),
        )
        .unwrap();
        assert_eq!(c.len(), 16);
    }

    #[test]
    fn bad_input_is_refused_with_a_reason() {
        assert!(align(&seqs(&[("a", BASE)]), AlignParams::default()).is_err());
        assert!(
            align(&seqs(&[("a", BASE), ("empty", "")]), AlignParams::default())
                .unwrap_err()
                .contains("empty")
        );
        let many: Vec<_> = (0..MAX_SEQUENCES + 1)
            .map(|i| (format!("s{i}"), BASE.as_bytes().to_vec()))
            .collect();
        assert!(
            align(&many, AlignParams::default())
                .unwrap_err()
                .contains("too many")
        );
    }

    #[test]
    fn output_formats_carry_every_row() {
        let input = seqs(&[("one", BASE), ("two", &BASE[3..])]);
        let a = align(&input, AlignParams::default()).unwrap();
        let fa = a.to_fasta();
        assert!(fa.starts_with(">one\n") && fa.contains("\n>two\n"));
        let cl = a.to_clustal();
        assert!(cl.starts_with("CLUSTAL") && cl.contains("one") && cl.contains("two"));
        assert!(cl.contains('*'));
        // Every aligned FASTA row is the same length once its wrapping is undone.
        let lens: Vec<usize> = fa
            .split('>')
            .skip(1)
            .map(|rec| rec.lines().skip(1).map(str::len).sum())
            .collect();
        assert_eq!(lens[0], lens[1]);
    }

    #[test]
    fn three_diverged_sequences_align_losslessly() {
        let a = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";
        let b = "ATGGCTAGCTAGGATCCGATACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT"; // 1 deleted
        let c = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTCGGCCGCTAACGGTTAACCGGAT"; // 1 deleted later
        let input = seqs(&[("a", a), ("b", b), ("c", c)]);
        let al = align(&input, AlignParams::default()).unwrap();
        assert_lossless(&input, &al);
        assert!(al.conserved_columns() >= a.len() - 4);
    }
}
