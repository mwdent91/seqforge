//! Degenerate codon design: for a set of residues, find the IUPAC triplet that encodes all of
//! them with the least waste. A native port of the CodonGenie algorithm (Swainston et al. 2017,
//! PeerJ Computer Science 3:e120).
//!
//! 1. Keep the triplets whose residue set contains every target residue.
//! 2. Score = (1/|C|) · Σ vᵢ over the triplet's concrete codons C, where vᵢ = fᵢ / max{fⱼ : j
//!    synonymous with i} if codon i encodes a target residue, and 0 otherwise (`f` is the host's
//!    codon usage).
//! 3. Rank by score, highest first. Ties go to the triplet with fewer codons, then to the one
//!    that sorts first, so the ranking is deterministic.

use seqforge_bio::CodonTable;

use crate::genetic::{AaSet, aa_bit, aa_list, aa_set, all_triplets, codon_aa};

fn idx(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        _ => 3,
    }
}

fn codon_index(c: &[u8; 3]) -> usize {
    idx(c[0]) * 16 + idx(c[1]) * 4 + idx(c[2])
}

/// A host's codon usage, the `fᵢ` of the score.
#[derive(Debug, Clone)]
pub struct Usage {
    f: [f64; 64],
    /// Per codon, the largest usage among its synonymous codons.
    max_syn: [f64; 64],
}

impl Usage {
    fn finish(f: [f64; 64]) -> Usage {
        let mut max_syn = [0.0; 64];
        for a in 0..64 {
            let ca = codon_of(a);
            let aa = codon_aa(&ca);
            let mut m = 0.0f64;
            for b in 0..64 {
                if codon_aa(&codon_of(b)) == aa {
                    m = m.max(f[b]);
                }
            }
            max_syn[a] = m;
        }
        Usage { f, max_syn }
    }

    /// Every codon equally used (no host).
    pub fn uniform() -> Usage {
        Usage::finish([1.0; 64])
    }

    pub fn from_table(t: &CodonTable) -> Usage {
        let mut f = [0.0; 64];
        for u in &t.codons {
            let b = u.codon.as_bytes();
            if b.len() == 3 {
                f[codon_index(&[b[0].to_ascii_uppercase(), b[1].to_ascii_uppercase(), b[2].to_ascii_uppercase()])] =
                    u.per_thousand.max(0.0);
            }
        }
        Usage::finish(f)
    }

    /// vᵢ: how good the codon is for its own residue (1 = the host's favourite).
    fn relative(&self, c: &[u8; 3]) -> f64 {
        let i = codon_index(c);
        if self.max_syn[i] <= 0.0 { 0.0 } else { self.f[i] / self.max_syn[i] }
    }
}

fn codon_of(i: usize) -> [u8; 3] {
    let b = *b"ACGT";
    [b[i / 16], b[(i / 4) % 4], b[i % 4]]
}

/// One way to encode the target set.
#[derive(Debug, Clone, PartialEq)]
pub struct Candidate {
    pub triplet: String,
    pub n_codons: usize,
    /// Every residue it encodes (the stop is `*`).
    pub encoded: Vec<u8>,
    /// Encoded residues that were not asked for (not counting the stop).
    pub off_target: Vec<u8>,
    pub has_stop: bool,
    /// The fraction of its codons that are stops.
    pub stop_fraction: f64,
    pub score: f64,
    /// Expected frequency of each encoded residue, assuming every codon is equally likely.
    pub frequency: Vec<(u8, f64)>,
}

fn candidate_of(t: &crate::genetic::Triplet, targets: AaSet, score: f64) -> Candidate {
    let n = t.codons.len();
    let mut counts: Vec<(u8, usize)> = Vec::new();
    for c in &t.codons {
        let aa = codon_aa(c).unwrap_or(b'X');
        match counts.iter_mut().find(|(a, _)| *a == aa) {
            Some(e) => e.1 += 1,
            None => counts.push((aa, 1)),
        }
    }
    let order = |a: &u8| if *a == b'*' { 255 } else { *a };
    counts.sort_by_key(|(a, _)| order(a));
    let stops = counts.iter().find(|(a, _)| *a == b'*').map_or(0, |c| c.1);
    let off: AaSet = t.residues & !targets & !aa_bit(b'*');
    Candidate {
        triplet: t.text(),
        n_codons: n,
        encoded: aa_list(t.residues),
        off_target: aa_list(off),
        has_stop: stops > 0,
        stop_fraction: stops as f64 / n as f64,
        score,
        frequency: counts.iter().map(|&(a, k)| (a, k as f64 / n as f64)).collect(),
    }
}

/// The ranked candidates for `targets` (residue letters), best first, at most `limit`.
/// Empty if `targets` holds no residue.
pub fn design(targets: &[u8], usage: &Usage, limit: usize) -> Vec<Candidate> {
    let a = aa_set(targets);
    if a & !aa_bit(b'*') == 0 {
        return Vec::new();
    }
    let mut scored: Vec<(f64, &crate::genetic::Triplet)> = all_triplets()
        .iter()
        .filter(|t| t.residues & a == a)
        .map(|t| {
            let sum: f64 = t
                .codons
                .iter()
                .map(|c| if codon_aa(c).is_some_and(|x| a & aa_bit(x) != 0) { usage.relative(c) } else { 0.0 })
                .sum();
            (sum / t.codons.len() as f64, t)
        })
        .collect();
    scored.sort_by(|x, y| {
        y.0.partial_cmp(&x.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then(x.1.codons.len().cmp(&y.1.codons.len()))
            .then(x.1.code.cmp(&y.1.code))
    });
    scored.into_iter().take(limit).map(|(s, t)| candidate_of(t, a, s)).collect()
}

/// The rank-1 candidate.
pub fn best(targets: &[u8], usage: &Usage) -> Option<Candidate> {
    design(targets, usage, 1).into_iter().next()
}

/// A position's chosen encoding. Today always one triplet; the shape (`parts` with ratios)
/// leaves room for mixed codons (two or three triplets at set ratios) without a migration.
#[derive(Debug, Clone, PartialEq)]
pub struct CodonChoice {
    pub parts: Vec<(String, f64)>,
}

impl CodonChoice {
    pub fn single(triplet: &str) -> CodonChoice {
        CodonChoice { parts: vec![(triplet.to_string(), 1.0)] }
    }

    /// The triplet written into a single degenerate sequence (the first part).
    pub fn primary(&self) -> &str {
        self.parts.first().map_or("NNN", |p| p.0.as_str())
    }

    pub fn is_mixed(&self) -> bool {
        self.parts.len() > 1
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::revtrans::test_table;

    #[test]
    fn every_candidate_covers_every_target() {
        let u = Usage::from_table(&test_table());
        for set in [&b"AV"[..], b"DE", b"FWY", b"ACDEFGHIKLMNPQRSTVWY", b"KR", b"S", b"M"] {
            let ranked = design(set, &u, usize::MAX);
            assert!(!ranked.is_empty());
            let want = aa_set(set);
            for c in &ranked {
                let have = aa_set(&c.encoded);
                assert_eq!(have & want, want, "{} misses a target of {:?}", c.triplet, set);
            }
            // sorted best first
            assert!(ranked.windows(2).all(|w| w[0].score >= w[1].score));
        }
    }

    #[test]
    fn single_residue_gets_an_exact_codon_with_no_waste() {
        let u = Usage::from_table(&test_table());
        let c = best(b"M", &u).unwrap();
        assert_eq!(c.triplet, "ATG");
        assert!(c.off_target.is_empty());
        assert!(!c.has_stop);
        assert_eq!(c.score, 1.0);
    }

    #[test]
    fn two_residue_designs_are_the_textbook_ones() {
        // With uniform usage every codon is equally good, so an exact design scores 1.0.
        let u = Usage::uniform();
        let best_of = |s: &[u8]| best(s, &u).unwrap();
        // D/E has exact designs (GAN, GAM, ...): every codon encodes a target.
        let de = best_of(b"DE");
        assert_eq!(de.score, 1.0);
        assert!(de.off_target.is_empty() && !de.has_stop);
        // K/R is exact (ARR); Ala/Arg cannot be (every pair of their codons differs at two bases,
        // so any triplet that covers both also encodes others).
        assert!(best_of(b"KR").off_target.is_empty());
        assert!(!best_of(b"AR").off_target.is_empty());
        // F/Y likewise (TWY, TWT, TWC): exact, no waste.
        let fy = best_of(b"FY");
        assert_eq!(fy.score, 1.0);
        assert!(fy.off_target.is_empty());
        // Ties go to the design with fewer codons.
        assert!(fy.n_codons <= 4);
    }

    #[test]
    fn all_twenty_prefers_a_stop_free_or_small_design_by_score() {
        let u = Usage::from_table(&test_table());
        let all = b"ACDEFGHIKLMNPQRSTVWY";
        let c = best(all, &u).unwrap();
        assert_eq!(aa_set(&c.encoded) & aa_set(all), aa_set(all));
        // NNK and NNS beat NNN: fewer codons, same coverage, fewer wasted (rare) codons.
        let nnn = design(all, &u, usize::MAX).into_iter().find(|c| c.triplet == "NNN").unwrap();
        assert!(c.score >= nnn.score);
        // NNK has exactly one stop in 32 codons.
        let nnk = design(all, &u, usize::MAX).into_iter().find(|c| c.triplet == "NNK").unwrap();
        assert_eq!(nnk.n_codons, 32);
        assert!((nnk.stop_fraction - 1.0 / 32.0).abs() < 1e-12);
    }

    #[test]
    fn frequencies_sum_to_one() {
        let u = Usage::uniform();
        let c = best(b"AVLI", &u).unwrap();
        let s: f64 = c.frequency.iter().map(|f| f.1).sum();
        assert!((s - 1.0).abs() < 1e-12);
    }

    #[test]
    fn ranking_is_deterministic() {
        let u = Usage::from_table(&test_table());
        assert_eq!(design(b"STNQ", &u, 5), design(b"STNQ", &u, 5));
        assert!(design(b"", &u, 5).is_empty());
    }
}
