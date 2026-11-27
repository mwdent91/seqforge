//! What an alignment says about its sequences: how alike each pair is (identity,
//! similarity, score) and the consensus.
//!
//! **Identity** counts columns where both sequences have the same base, out of the
//! columns where both have a base. **Similarity** also counts the substitutions a
//! nucleotide change is least likely to be noticed in: a *transition* (A↔G, C↔T)
//! and anything involving `N`. A *transversion* (purine ↔ pyrimidine) is a plain
//! mismatch. The **score** is the alignment score of that pair under the same
//! match / mismatch / gap costs the alignment used.

use serde::{Deserialize, Serialize};

use crate::align::{AlignParams, Alignment, GAP, base_index, sub_score};
use crate::matrix::{NSYM, SubMatrix, sym_index};

/// How two aligned characters relate under `matrix`: nucleotides by [`classify`];
/// proteins are identical when the same residue, similar when the matrix scores the
/// pair above zero, and a mismatch otherwise (`X` is similar to everything).
pub fn classify_in(matrix: SubMatrix, a: u8, b: u8) -> PairClass {
    let Some(score) = matrix.score(a, b) else {
        return classify(a, b);
    };
    let (a, b) = (a.to_ascii_uppercase(), b.to_ascii_uppercase());
    if a == b && a != b'X' {
        PairClass::Identical
    } else if a == b'X' || b == b'X' || score > 0 {
        PairClass::Similar
    } else {
        PairClass::Mismatch
    }
}

/// How two aligned characters relate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PairClass {
    /// The same base.
    Identical,
    /// Different, but a transition (A↔G, C↔T) or involving `N`.
    Similar,
    /// A transversion.
    Mismatch,
    /// One of the two (or both) is a gap.
    Gap,
}

/// Classify two aligned characters (case-insensitive; `U` is `T`).
pub fn classify(a: u8, b: u8) -> PairClass {
    let norm = |x: u8| match x.to_ascii_uppercase() {
        b'U' => b'T',
        x => x,
    };
    let (a, b) = (norm(a), norm(b));
    if a == GAP || b == GAP {
        return PairClass::Gap;
    }
    let known = |x: u8| matches!(x, b'A' | b'C' | b'G' | b'T');
    if !known(a) || !known(b) {
        return PairClass::Similar;
    }
    let purine = |x: u8| matches!(x, b'A' | b'G');
    if a == b {
        PairClass::Identical
    } else if purine(a) == purine(b) {
        PairClass::Similar
    } else {
        PairClass::Mismatch
    }
}

/// How alike two rows of an alignment are.
#[derive(Debug, Clone, Copy, PartialEq, Default, Serialize, Deserialize)]
pub struct PairStats {
    /// Columns where both rows have a base.
    pub aligned: usize,
    /// Of those, the same base.
    pub identical: usize,
    /// Of those, the same base or a similar one (so never less than `identical`).
    pub similar: usize,
    /// Of those, a transversion.
    pub mismatches: usize,
    /// Columns inside the aligned stretch where exactly one row has a gap.
    pub gap_columns: usize,
    /// `identical / aligned` (`0` when nothing is aligned).
    ///
    /// The count to show beside `identical` and `similar` is [`PairStats::total`].
    pub identity: f64,
    /// `similar / aligned`.
    pub similarity: f64,
    /// The pair's alignment score under the parameters given.
    pub score: f64,
}

impl PairStats {
    /// The columns of the aligned stretch: from the first column where both rows have a base to
    /// the last, gaps inside it included. The denominator of "identical / total" and "similar /
    /// total", the way other aligners report them (end overhangs, which are free, are left out).
    pub fn total(&self) -> usize {
        self.aligned + self.gap_columns
    }
}

/// The score of two aligned rows under `p`: match / mismatch per column, and each
/// gap run costs `gap_open + n × gap_extend`; gaps outside the stretch where both
/// rows have bases are free when `p.free_end_gaps`. Columns where both rows have a
/// gap count for nothing.
pub fn pair_score(a: &[u8], b: &[u8], p: &AlignParams) -> f64 {
    let both = |k: usize| a[k] != GAP && b[k] != GAP;
    let first = (0..a.len()).find(|&k| both(k));
    let last = (0..a.len()).rev().find(|&k| both(k));
    let (Some(first), Some(last)) = (first, last) else {
        return 0.0;
    };
    let (open, ext) = (f64::from(p.gap_open), f64::from(p.gap_extend));
    let mut score = 0.0;
    // 0 = no gap run open, 1 = gap in `a`, 2 = gap in `b`.
    let mut run = 0u8;
    for k in 0..a.len() {
        let (ga, gb) = (a[k] == GAP, b[k] == GAP);
        if ga && gb {
            continue;
        }
        let inside = k >= first && k <= last;
        if !ga && !gb {
            run = 0;
            if let (Some(x), Some(y)) = (sym_index(a[k]), sym_index(b[k])) {
                score += f64::from(sub_score(p, x, y));
            }
            continue;
        }
        let state = if ga { 1 } else { 2 };
        if inside || !p.free_end_gaps {
            score += if run == state { ext } else { open + ext };
        }
        run = state;
    }
    score
}

/// The pair statistics of two aligned rows.
pub fn pair_stats(a: &[u8], b: &[u8], p: &AlignParams) -> PairStats {
    let mut s = PairStats::default();
    let both = |k: usize| a[k] != GAP && b[k] != GAP;
    let first = (0..a.len()).find(|&k| both(k));
    let last = (0..a.len()).rev().find(|&k| both(k));
    for k in 0..a.len() {
        match classify_in(p.matrix, a[k], b[k]) {
            PairClass::Identical => {
                s.aligned += 1;
                s.identical += 1;
                s.similar += 1;
            }
            PairClass::Similar => {
                s.aligned += 1;
                s.similar += 1;
            }
            PairClass::Mismatch => {
                s.aligned += 1;
                s.mismatches += 1;
            }
            PairClass::Gap => {
                let one = (a[k] == GAP) != (b[k] == GAP);
                if let (Some(f), Some(l)) = (first, last) {
                    if one && k > f && k < l {
                        s.gap_columns += 1;
                    }
                }
            }
        }
    }
    if s.aligned > 0 {
        s.identity = s.identical as f64 / s.aligned as f64;
        s.similarity = s.similar as f64 / s.aligned as f64;
    }
    s.score = pair_score(a, b, p);
    s
}

/// Options for [`Alignment::consensus_with`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ConsensusOpts {
    /// The share of the sequences that have a base in a column that the winning
    /// base(s) must reach (`0.5` = a simple majority).
    pub threshold: f64,
    /// Where no single base reaches the threshold: `true` writes the IUPAC code for
    /// the bases that together do (`R`, `Y`, `N`…), `false` writes `N`.
    pub ambiguity_codes: bool,
}

impl Default for ConsensusOpts {
    fn default() -> Self {
        Self {
            threshold: 0.5,
            ambiguity_codes: true,
        }
    }
}

/// The IUPAC code for a set of bases (bit 1 = A, 2 = C, 4 = G, 8 = T).
fn iupac(mask: u8) -> u8 {
    match mask {
        1 => b'A',
        2 => b'C',
        3 => b'M',
        4 => b'G',
        5 => b'R',
        6 => b'S',
        7 => b'V',
        8 => b'T',
        9 => b'W',
        10 => b'Y',
        11 => b'H',
        12 => b'K',
        13 => b'D',
        14 => b'B',
        _ => b'N',
    }
}

impl Alignment {
    /// The statistics of rows `i` and `j` under `p`.
    pub fn pair_stats(&self, i: usize, j: usize, p: &AlignParams) -> PairStats {
        pair_stats(&self.rows[i], &self.rows[j], p)
    }

    /// The statistics of every pair (symmetric; the diagonal compares a row with
    /// itself).
    pub fn stats_matrix(&self, p: &AlignParams) -> Vec<Vec<PairStats>> {
        let n = self.rows.len();
        let mut m = vec![vec![PairStats::default(); n]; n];
        for (i, j) in (0..n).flat_map(|i| (i..n).map(move |j| (i, j))) {
            let s = self.pair_stats(i, j, p);
            m[i][j] = s;
            m[j][i] = s;
        }
        m
    }

    /// The mean similarity over the distinct pairs (`1.0` for one row).
    pub fn mean_similarity(&self, p: &AlignParams) -> f64 {
        let n = self.rows.len();
        if n < 2 {
            return 1.0;
        }
        let m = self.stats_matrix(p);
        let sum: f64 = (0..n)
            .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
            .map(|(i, j)| m[i][j].similarity)
            .sum();
        sum / (n * (n - 1) / 2) as f64
    }

    /// The sum of the scores of every distinct pair.
    pub fn sum_of_pairs(&self, p: &AlignParams) -> f64 {
        let n = self.rows.len();
        (0..n)
            .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
            .map(|(i, j)| pair_score(&self.rows[i], &self.rows[j], p))
            .sum()
    }

    /// The consensus, one character per column: the base(s) that reach
    /// `opts.threshold` of the sequences with a base there (see [`ConsensusOpts`]),
    /// or `-` where fewer than half of the sequences have a base.
    pub fn consensus_with(&self, opts: &ConsensusOpts) -> Vec<u8> {
        self.consensus_for(opts, seqforge_core::Molecule::Dna)
    }

    /// [`consensus_with`](Self::consensus_with) for a protein alignment: the commonest
    /// residue(s) reaching the threshold; where no single one does, the ambiguity code
    /// that covers them (`B` = D/N, `Z` = E/Q, `J` = I/L, else `X`), or `X` without
    /// ambiguity codes.
    pub fn consensus_protein(&self, opts: &ConsensusOpts) -> Vec<u8> {
        self.consensus_for(opts, seqforge_core::Molecule::Protein)
    }

    fn consensus_for(&self, opts: &ConsensusOpts, molecule: seqforge_core::Molecule) -> Vec<u8> {
        if molecule.is_protein() {
            return self.consensus_residues(opts);
        }
        let n = self.rows.len();
        (0..self.len())
            .map(|c| {
                let mut counts = [0usize; 4];
                let mut bases = 0usize;
                for r in &self.rows {
                    if r[c] != GAP {
                        bases += 1;
                        if let Some(i @ 0..=3) = base_index(r[c]) {
                            counts[i] += 1;
                        }
                    }
                }
                let called: usize = counts.iter().sum();
                if bases * 2 < n || bases == 0 || called == 0 {
                    return if bases * 2 < n || bases == 0 {
                        GAP
                    } else {
                        b'N'
                    };
                }
                // Commonest first (A C G T on a tie), taken until they reach the
                // threshold; anything level with the last one taken comes along.
                let mut order = [0usize, 1, 2, 3];
                order.sort_by(|&x, &y| counts[y].cmp(&counts[x]).then(x.cmp(&y)));
                let (mut mask, mut have, mut last) = (0u8, 0usize, 0usize);
                for &i in &order {
                    if counts[i] == 0 {
                        break;
                    }
                    if have as f64 / bases as f64 >= opts.threshold && counts[i] != last {
                        break;
                    }
                    mask |= 1 << i;
                    have += counts[i];
                    last = counts[i];
                }
                if mask.count_ones() == 1 || opts.ambiguity_codes {
                    iupac(mask)
                } else {
                    b'N'
                }
            })
            .collect()
    }

    /// The protein consensus (see [`consensus_protein`](Self::consensus_protein)).
    fn consensus_residues(&self, opts: &ConsensusOpts) -> Vec<u8> {
        let n = self.rows.len();
        (0..self.len())
            .map(|c| {
                let mut counts = [0usize; NSYM];
                let mut have = 0usize;
                for r in &self.rows {
                    if let Some(i) = sym_index(r[c]) {
                        counts[i] += 1;
                        have += 1;
                    }
                }
                if have * 2 < n || have == 0 {
                    return GAP;
                }
                let mut order: Vec<usize> = (0..NSYM).filter(|&i| counts[i] > 0).collect();
                order.sort_by(|&x, &y| counts[y].cmp(&counts[x]).then(x.cmp(&y)));
                let (mut set, mut taken, mut last) = (Vec::new(), 0usize, 0usize);
                for &i in &order {
                    if taken as f64 / have as f64 >= opts.threshold && counts[i] != last {
                        break;
                    }
                    set.push(i);
                    taken += counts[i];
                    last = counts[i];
                }
                let letter = |i: usize| {
                    if i == 26 {
                        b'*'
                    } else {
                        b'A' + u8::try_from(i).expect("letter")
                    }
                };
                match set.as_slice() {
                    [one] => letter(*one),
                    many if opts.ambiguity_codes => {
                        let only =
                            |a: u8, b: u8| many.iter().all(|&i| letter(i) == a || letter(i) == b);
                        if only(b'D', b'N') {
                            b'B'
                        } else if only(b'E', b'Q') {
                            b'Z'
                        } else if only(b'I', b'L') {
                            b'J'
                        } else {
                            b'X'
                        }
                    }
                    _ => b'X',
                }
            })
            .collect()
    }

    /// [`consensus_with`](Self::consensus_with) as a sequence: the gap columns are
    /// left out, so it can be opened or saved like any other. `params` says whether the
    /// alignment is of nucleotides or protein.
    pub fn consensus_sequence(&self, opts: &ConsensusOpts) -> Vec<u8> {
        self.consensus_with(opts)
            .into_iter()
            .filter(|b| *b != GAP)
            .collect()
    }

    /// The consensus for an alignment made with `params` (nucleotide or protein).
    pub fn consensus_by(&self, opts: &ConsensusOpts, params: &AlignParams) -> Vec<u8> {
        self.consensus_for(opts, params.molecule())
    }

    /// [`consensus_by`](Self::consensus_by) without the gap columns.
    pub fn consensus_sequence_by(&self, opts: &ConsensusOpts, params: &AlignParams) -> Vec<u8> {
        self.consensus_by(opts, params)
            .into_iter()
            .filter(|b| *b != GAP)
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn aln(rows: &[&str]) -> Alignment {
        Alignment::new(
            (0..rows.len()).map(|i| format!("s{i}")).collect(),
            rows.iter().map(|r| r.as_bytes().to_vec()).collect(),
        )
    }

    #[test]
    fn transitions_are_similar_and_transversions_are_not() {
        assert_eq!(classify(b'A', b'A'), PairClass::Identical);
        assert_eq!(classify(b'A', b'G'), PairClass::Similar);
        assert_eq!(classify(b'C', b't'), PairClass::Similar);
        assert_eq!(classify(b'A', b'C'), PairClass::Mismatch);
        assert_eq!(classify(b'G', b'T'), PairClass::Mismatch);
        assert_eq!(classify(b'N', b'A'), PairClass::Similar);
        assert_eq!(classify(b'-', b'A'), PairClass::Gap);
        assert_eq!(classify(b'U', b'T'), PairClass::Identical);
    }

    #[test]
    fn pair_stats_count_identity_similarity_and_gaps() {
        // identical, transition, transversion, gap in the middle, identical
        let a = aln(&["ACGT-ACGT", "ATTTGACGT"]);
        let p = AlignParams::default();
        let s = a.pair_stats(0, 1, &p);
        assert_eq!(s.aligned, 8);
        assert_eq!(s.identical, 6);
        assert_eq!(s.similar, 7, "one transition");
        assert_eq!(s.mismatches, 1, "one transversion");
        assert_eq!(s.gap_columns, 1);
        assert!((s.identity - 0.75).abs() < 1e-9);
        assert!((s.similarity - 0.875).abs() < 1e-9);
        // 6 matches (5), 1 transition-as-mismatch (-4), 1 transversion (-4), one gap
        // of length 1 (-10 - 2).
        assert!((s.score - (30.0 - 8.0 - 12.0)).abs() < 1e-9, "{}", s.score);
    }

    #[test]
    fn end_gaps_are_free_unless_charged() {
        let a = aln(&["--ACGT", "TTACGT"]);
        let free = AlignParams::default();
        assert!((pair_score(&a.rows[0], &a.rows[1], &free) - 20.0).abs() < 1e-9);
        let charged = AlignParams {
            free_end_gaps: false,
            ..free
        };
        // The run of two gaps costs open + 2 × extend.
        assert!((pair_score(&a.rows[0], &a.rows[1], &charged) - (20.0 - 14.0)).abs() < 1e-9);
    }

    #[test]
    fn consensus_follows_the_threshold_and_the_ambiguity_setting() {
        let a = aln(&["AAAC", "AAGC", "AACC", "AGTC"]);
        let majority = ConsensusOpts::default();
        let cons = String::from_utf8(a.consensus_with(&majority)).unwrap();
        // col 2: A,G,C,T... col 1: A,A,A,G → A at 0.75
        assert_eq!(&cons[..2], "AA");
        assert_eq!(cons.as_bytes()[3], b'C');
        // Column 2 is A/G/C/T once each: at 0.5 two bases are needed → ambiguity code.
        let col2 = cons.as_bytes()[2];
        assert!(b"MRSVWYHKDBN".contains(&col2), "{cons}");
        let plain = ConsensusOpts {
            ambiguity_codes: false,
            ..majority
        };
        assert_eq!(a.consensus_with(&plain)[2], b'N');
        // A strict threshold turns the 0.75 column ambiguous too.
        let strict = ConsensusOpts {
            threshold: 0.9,
            ..majority
        };
        assert_ne!(a.consensus_with(&strict)[1], b'A');
    }

    #[test]
    fn consensus_sequence_drops_gap_columns() {
        let a = aln(&["AC-GT", "AC-GT", "ACTGT"]);
        let c = a.consensus_sequence(&ConsensusOpts::default());
        assert_eq!(c, b"ACGT");
        let with = a.consensus_with(&ConsensusOpts::default());
        assert_eq!(with[2], GAP);
    }

    #[test]
    fn sum_of_pairs_adds_every_pair() {
        let a = aln(&["ACGT", "ACGT", "ACGA"]);
        let p = AlignParams::default();
        let expect = 20.0 + (15.0 - 4.0) * 2.0;
        assert!((a.sum_of_pairs(&p) - expect).abs() < 1e-9);
    }
}
