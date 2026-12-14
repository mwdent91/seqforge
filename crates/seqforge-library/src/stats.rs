//! The statistics of a library: diversity, the mean and spread of amino acid substitutions per
//! clone, the stop-free fraction, and the back-solve from a target mean load to the WT base
//! frequency that gives it.
//!
//! The model for a saturation position: the triplet's three nucleotide positions are drawn
//! independently. Where the wild-type base is among a position's allowed bases, it gets
//! probability `f` and the rest share `1 - f`; where it is not allowed, every allowed base is
//! equally likely. "Uniform" is `f = 1/m` for the `m` allowed bases (25% for `N`, 50% for `K`).

use crate::genetic::{Triplet, aa_bit, codon_aa, iupac_mask, mask_bases};
use crate::Count;

/// The WT base probability setting.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum WtFreq {
    /// `1/m` at each position (the default).
    Uniform,
    /// The same `f` at every position where WT is allowed.
    Fixed(f64),
}

/// One saturation position, as the statistics see it.
#[derive(Debug, Clone)]
pub struct SiteModel {
    pub wt_aa: u8,
    /// The template's codon, when it has one (a protein template uses the host's favourite).
    pub wt_codon: Option<[u8; 3]>,
    pub triplet: Triplet,
}

/// Probability of each concrete codon of the triplet.
pub fn codon_probs(site: &SiteModel, wt: WtFreq) -> Vec<([u8; 3], f64)> {
    let per_pos: Vec<Vec<(u8, f64)>> = (0..3)
        .map(|j| {
            let allowed = mask_bases(iupac_mask(site.triplet.code[j]).unwrap_or(15));
            let m = allowed.len();
            let wt_base = site.wt_codon.map(|c| c[j]);
            let wt_in = wt_base.is_some_and(|b| allowed.contains(&b));
            allowed
                .iter()
                .map(|&b| {
                    let p = if !wt_in || m == 1 {
                        1.0 / m as f64
                    } else {
                        let f = match wt {
                            WtFreq::Uniform => 1.0 / m as f64,
                            WtFreq::Fixed(f) => f.clamp(0.0, 1.0),
                        };
                        if Some(b) == wt_base { f } else { (1.0 - f) / (m as f64 - 1.0) }
                    };
                    (b, p)
                })
                .collect()
        })
        .collect();
    let mut out = Vec::with_capacity(site.triplet.codons.len());
    for &(a, pa) in &per_pos[0] {
        for &(b, pb) in &per_pos[1] {
            for &(c, pc) in &per_pos[2] {
                out.push(([a, b, c], pa * pb * pc));
            }
        }
    }
    out
}

/// What a codon is read as: with amber suppression, TAG is Gln.
fn read_as(codon: &[u8; 3], amber: bool) -> u8 {
    if amber && codon == b"TAG" { b'Q' } else { codon_aa(codon).unwrap_or(b'X') }
}

/// P(residue) at a site, over `AMINO_ACIDS` then the stop.
pub fn aa_probs(site: &SiteModel, wt: WtFreq, amber: bool) -> Vec<(u8, f64)> {
    let mut v: Vec<(u8, f64)> = Vec::new();
    for (c, p) in codon_probs(site, wt) {
        let aa = read_as(&c, amber);
        match v.iter_mut().find(|e| e.0 == aa) {
            Some(e) => e.1 += p,
            None => v.push((aa, p)),
        }
    }
    v.sort_by_key(|e| if e.0 == b'*' { 255 } else { e.0 });
    v
}

fn p_of(probs: &[(u8, f64)], aa: u8) -> f64 {
    probs.iter().find(|e| e.0 == aa).map_or(0.0, |e| e.1)
}

/// P(the site still reads as its wild-type residue).
pub fn p_wt(site: &SiteModel, wt: WtFreq, amber: bool) -> f64 {
    p_of(&aa_probs(site, wt, amber), site.wt_aa)
}

/// P(the site reads as a stop).
pub fn p_stop(site: &SiteModel, wt: WtFreq, amber: bool) -> f64 {
    p_of(&aa_probs(site, wt, amber), b'*')
}

/// Mean amino acid substitutions per clone: Σ (1 - P(WT)ᵢ).
pub fn mean_load(sites: &[SiteModel], wt: WtFreq, amber: bool) -> f64 {
    sites.iter().map(|s| 1.0 - p_wt(s, wt, amber)).sum()
}

/// The distribution of the number of substitutions (a Poisson-binomial), index = count.
pub fn load_distribution(sites: &[SiteModel], wt: WtFreq, amber: bool) -> Vec<f64> {
    let mut d = vec![1.0];
    for s in sites {
        let p = 1.0 - p_wt(s, wt, amber);
        let mut next = vec![0.0; d.len() + 1];
        for (k, &x) in d.iter().enumerate() {
            next[k] += x * (1.0 - p);
            next[k + 1] += x * p;
        }
        d = next;
    }
    d
}

/// Variance of the substitution count: Σ pᵢ(1 - pᵢ).
pub fn load_variance(sites: &[SiteModel], wt: WtFreq, amber: bool) -> f64 {
    sites
        .iter()
        .map(|s| {
            let p = 1.0 - p_wt(s, wt, amber);
            p * (1.0 - p)
        })
        .sum()
}

/// The fraction of clones with no stop codon anywhere: Π (1 - P(stop)ᵢ).
pub fn stop_free_fraction(sites: &[SiteModel], wt: WtFreq, amber: bool) -> f64 {
    sites.iter().map(|s| 1.0 - p_stop(s, wt, amber)).product()
}

/// P(a clone is the parent at the protein level).
pub fn parental_fraction(sites: &[SiteModel], wt: WtFreq, amber: bool) -> f64 {
    sites.iter().map(|s| p_wt(s, wt, amber)).product()
}

/// The result of asking for a mean load.
#[derive(Debug, Clone, PartialEq)]
pub struct Solved {
    /// The WT base frequency that gives `achieved`.
    pub f: f64,
    pub achieved: f64,
    /// The lowest and highest mean load any `f` can give: `[L(1), L(0)]`.
    pub range: (f64, f64),
    /// Set when the target was outside the range and was clamped.
    pub clamped: Option<String>,
}

/// Find the WT base frequency `f` that gives a mean of `target` substitutions per clone. The
/// load falls as `f` rises, so this bisects `f` over `[0, 1]`.
pub fn solve_wt_freq(sites: &[SiteModel], target: f64, amber: bool) -> Solved {
    let l = |f: f64| mean_load(sites, WtFreq::Fixed(f), amber);
    let (lo, hi) = (l(1.0), l(0.0));
    let (f, clamped) = if target >= hi {
        let note = (target > hi + 1e-9).then(|| {
            format!("The most this design can give is a mean of {hi:.2} substitutions (WT frequency 0), so the target was lowered to that.")
        });
        (0.0, note)
    } else if target <= lo {
        let blocked = sites.iter().filter(|s| p_wt(s, WtFreq::Fixed(1.0), amber) < 1.0 - 1e-12).count();
        let note = (target < lo - 1e-9).then(|| {
            format!(
                "The lowest achievable mean is {lo:.2} substitutions, because {blocked} of {} sites cannot encode their wild-type residue with certainty (their WT base is not among the bases the scheme allows). The target was raised to that.",
                sites.len()
            )
        });
        (1.0, note)
    } else {
        let (mut a, mut b) = (0.0f64, 1.0f64); // l(a) >= target >= l(b)
        for _ in 0..60 {
            let mid = 0.5 * (a + b);
            if l(mid) > target { a = mid } else { b = mid }
        }
        (0.5 * (a + b), None)
    };
    Solved { f, achieved: l(f), range: (lo, hi), clamped }
}

/// Everything the saturation panel shows.
#[derive(Debug, Clone)]
pub struct SaturationStats {
    pub codon_diversity: f64,
    pub protein_diversity: f64,
    pub mean: f64,
    pub sd: f64,
    /// P(k substitutions), index = k.
    pub distribution: Vec<f64>,
    pub stop_free: f64,
    pub parental: f64,
    /// The residue frequencies at the first site.
    pub coverage: Vec<(u8, f64)>,
    /// Clones needed to see every protein variant `depth` times on average.
    pub clones_for_depth: f64,
    pub depth: f64,
    /// The range of the mean load the WT frequency can reach.
    pub achievable: (f64, f64),
    /// Sites whose WT base is not allowed at some nucleotide position (they cannot keep a WT codon).
    pub flagged_sites: Vec<usize>,
}

pub fn saturation_stats(sites: &[SiteModel], wt: WtFreq, amber: bool, depth: f64) -> SaturationStats {
    let codon_diversity: f64 = sites.iter().map(|s| s.triplet.codons.len() as f64).product();
    let protein_diversity: f64 = sites
        .iter()
        .map(|s| {
            let n = crate::genetic::aa_list(s.triplet.residues).into_iter().filter(|a| *a != b'*').count();
            n.max(1) as f64
        })
        .product();
    let distribution = load_distribution(sites, wt, amber);
    let flagged_sites = sites
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            s.wt_codon.is_some_and(|c| {
                (0..3).any(|j| !mask_bases(iupac_mask(s.triplet.code[j]).unwrap_or(15)).contains(&c[j]))
            })
        })
        .map(|(i, _)| i)
        .collect();
    SaturationStats {
        codon_diversity,
        protein_diversity,
        mean: mean_load(sites, wt, amber),
        sd: load_variance(sites, wt, amber).sqrt(),
        distribution,
        stop_free: stop_free_fraction(sites, wt, amber),
        parental: parental_fraction(sites, wt, amber),
        coverage: sites.first().map(|s| aa_probs(s, wt, amber)).unwrap_or_default(),
        clones_for_depth: protein_diversity * depth,
        depth,
        achievable: (mean_load(sites, WtFreq::Fixed(1.0), amber), mean_load(sites, WtFreq::Fixed(0.0), amber)),
        flagged_sites,
    }
}

/// The product of per-position counts, saturating.
pub fn product(counts: &[u64]) -> Count {
    counts.iter().fold(1u128, |a, &c| a.saturating_mul(u128::from(c)))
}

/// How many sequences a point-mutation library holds.
///
/// `choices[i]` is the number of residues allowed at position `i` (the wild type counted if it
/// is kept); `mutants[i]` is the number of those that differ from the wild type.
pub fn point_count(shape: crate::sites::Shape, choices: &[u64], mutants: &[u64], parent_first: bool) -> Count {
    let n = match shape {
        crate::sites::Shape::Combinatorial => {
            if choices.is_empty() { 0 } else { product(choices) }
        }
        crate::sites::Shape::SingleMutant => mutants.iter().map(|&m| u128::from(m)).sum(),
    };
    n.saturating_add(u128::from(parent_first))
}

/// Whether the amino acid is something this model can place (a residue or the stop).
pub fn is_residue(aa: u8) -> bool {
    aa_bit(aa) != 0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::genetic::triplet;

    fn site(wt_aa: u8, wt_codon: &[u8; 3], scheme: &str) -> SiteModel {
        SiteModel { wt_aa, wt_codon: Some(*wt_codon), triplet: triplet(scheme).unwrap() }
    }

    #[test]
    fn nnk_uniform_matches_hand_counts() {
        // WT = GCT (Ala). NNK: A appears in GCG (and GCT is not allowed: third base K = G/T... GCT is allowed).
        let s = site(b'A', b"GCT", "NNK");
        let probs = aa_probs(&s, WtFreq::Uniform, false);
        // 32 codons, uniform: Ala = GCG,GCT = 2/32; Leu 3/32 (CTG,TTG,CTT? CTT yes: CTG, CTT, TTG) ; stop = TAG = 1/32.
        assert!((p_of(&probs, b'A') - 2.0 / 32.0).abs() < 1e-12);
        assert!((p_of(&probs, b'L') - 3.0 / 32.0).abs() < 1e-12);
        assert!((p_of(&probs, b'*') - 1.0 / 32.0).abs() < 1e-12);
        let total: f64 = probs.iter().map(|e| e.1).sum();
        assert!((total - 1.0).abs() < 1e-12);
    }

    #[test]
    fn amber_suppression_turns_tag_into_gln() {
        let s = site(b'A', b"GCT", "NNK");
        assert!((p_stop(&s, WtFreq::Uniform, true)).abs() < 1e-12);
        let q = p_of(&aa_probs(&s, WtFreq::Uniform, true), b'Q');
        assert!((q - 2.0 / 32.0).abs() < 1e-12); // CAG, TAG
        assert!((stop_free_fraction(&[s.clone()], WtFreq::Uniform, false) - 31.0 / 32.0).abs() < 1e-12);
        assert!((stop_free_fraction(&[s], WtFreq::Uniform, true) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn wt_base_not_allowed_cannot_be_kept() {
        // WT third base C is not in K = {G,T}: GCC can never be reproduced under NNK,
        // though GCG and GCT still encode Ala.
        let s = site(b'A', b"GCC", "NNK");
        let probs = codon_probs(&s, WtFreq::Fixed(1.0));
        // First two bases are forced to G, C (f = 1); third is uniform over G/T.
        let ala: f64 = aa_probs(&s, WtFreq::Fixed(1.0), false).iter().find(|e| e.0 == b'A').unwrap().1;
        assert!((ala - 1.0).abs() < 1e-12); // synonymous rescue: GCG, GCT are both Ala
        assert_eq!(probs.iter().filter(|c| c.1 > 0.0).count(), 2);
        // A site whose WT residue is not reachable at all keeps nothing.
        let t = site(b'L', b"CTC", "DBK"); // D excludes C so first base cannot be C
        assert!(saturation_stats(&[t], WtFreq::Fixed(1.0), false, 3.0).flagged_sites == vec![0]);
    }

    #[test]
    fn fixed_wt_frequency_applies_per_base() {
        let s = site(b'A', b"GCT", "NNN");
        let probs = codon_probs(&s, WtFreq::Fixed(0.7));
        let wt = probs.iter().find(|c| &c.0 == b"GCT").unwrap().1;
        assert!((wt - 0.7f64.powi(3)).abs() < 1e-12);
        let other = probs.iter().find(|c| &c.0 == b"ACT").unwrap().1;
        assert!((other - 0.1 * 0.7 * 0.7).abs() < 1e-12);
    }

    #[test]
    fn poisson_binomial_matches_brute_force() {
        let sites = [site(b'A', b"GCT", "NNK"), site(b'L', b"CTG", "NNK"), site(b'S', b"TCT", "NNS")];
        let wt = WtFreq::Fixed(0.55);
        let ps: Vec<f64> = sites.iter().map(|s| 1.0 - p_wt(s, wt, false)).collect();
        let mut brute = vec![0.0; 4];
        for mask in 0..8u32 {
            let mut p = 1.0;
            for (i, &pi) in ps.iter().enumerate() {
                p *= if mask >> i & 1 == 1 { pi } else { 1.0 - pi };
            }
            brute[mask.count_ones() as usize] += p;
        }
        let d = load_distribution(&sites, wt, false);
        for k in 0..4 {
            assert!((d[k] - brute[k]).abs() < 1e-12);
        }
        let mean: f64 = d.iter().enumerate().map(|(k, p)| k as f64 * p).sum();
        assert!((mean - mean_load(&sites, wt, false)).abs() < 1e-12);
        let var: f64 = d.iter().enumerate().map(|(k, p)| (k as f64 - mean).powi(2) * p).sum();
        assert!((var - load_variance(&sites, wt, false)).abs() < 1e-12);
        assert!((d.iter().sum::<f64>() - 1.0).abs() < 1e-12);
    }

    #[test]
    fn back_solve_round_trips() {
        let sites = [site(b'A', b"GCT", "NNK"), site(b'L', b"CTG", "NNK"), site(b'S', b"TCT", "NNK")];
        let (lo, hi) = (mean_load(&sites, WtFreq::Fixed(1.0), false), mean_load(&sites, WtFreq::Fixed(0.0), false));
        assert!(lo < hi);
        for f in [0.1, 0.35, 0.5, 0.8, 0.95] {
            let l = mean_load(&sites, WtFreq::Fixed(f), false);
            let s = solve_wt_freq(&sites, l, false);
            assert!(s.clamped.is_none());
            assert!((s.f - f).abs() < 1e-6, "f={f} solved {}", s.f);
            assert!((s.achieved - l).abs() < 1e-9);
        }
    }

    #[test]
    fn back_solve_clamps_and_explains() {
        let sites = [site(b'W', b"TGG", "NNK"), site(b'M', b"ATG", "NNK")];
        let s = solve_wt_freq(&sites, 0.0, false);
        assert!(s.clamped.is_some() || s.achieved < 1e-9);
        let high = solve_wt_freq(&sites, 99.0, false);
        assert!(high.clamped.is_some());
        assert!((high.achieved - high.range.1).abs() < 1e-12);
        // His CAC under NNK: the third base C is not allowed (K = G/T), so even at f = 1 the codon is
        // CAG (Gln) or CAT (His) with equal odds: the floor is half a substitution.
        let unreachable = [site(b'H', b"CAC", "NNK")];
        let lo = mean_load(&unreachable, WtFreq::Fixed(1.0), false);
        assert!((lo - 0.5).abs() < 1e-12);
        let s = solve_wt_freq(&unreachable, 0.0, false);
        assert!(s.clamped.is_some());
        assert!((s.achieved - 0.5).abs() < 1e-12);
        // Three Phe sites under NDT-like scheme without the wild type reachable: floor > 0.
        let none = [site(b'P', b"CCT", "NDT"), site(b'P', b"CCG", "NDT")];
        let s = solve_wt_freq(&none, 0.0, false);
        assert!(s.clamped.is_none() || s.range.0 >= 1.0 - 1e-9);
        assert!(s.range.0 > 0.9);
    }

    #[test]
    fn point_counts() {
        use crate::sites::Shape::*;
        assert_eq!(point_count(Combinatorial, &[6, 4], &[6, 4], false), 24);
        assert_eq!(point_count(Combinatorial, &[7, 5], &[6, 4], false), 35);
        assert_eq!(point_count(SingleMutant, &[7, 5], &[6, 4], false), 10);
        assert_eq!(point_count(SingleMutant, &[7, 5], &[6, 4], true), 11);
        assert_eq!(point_count(Combinatorial, &[], &[], false), 0);
    }

    #[test]
    fn saturation_summary_is_consistent() {
        let sites = [site(b'A', b"GCT", "NNK"), site(b'L', b"CTG", "NNK")];
        let st = saturation_stats(&sites, WtFreq::Uniform, false, 3.0);
        assert_eq!(st.codon_diversity, 1024.0);
        assert_eq!(st.protein_diversity, 400.0);
        assert!((st.clones_for_depth - 1200.0).abs() < 1e-9);
        assert!((st.distribution.iter().sum::<f64>() - 1.0).abs() < 1e-12);
        assert!(st.parental > 0.0 && st.parental < 0.01);
        assert!(st.mean > 1.5 && st.mean < 2.0);
    }
}
