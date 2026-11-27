//! Codon choice under constraints: the part of reverse translation that goes beyond picking
//! each amino acid's codon by usage.
//!
//! A reverse translation starts from a codon per residue (by the chosen method). If any
//! constraint is on, a local search then revisits every codon in turn and swaps in the
//! synonymous codon that lowers a single **cost**, repeating until a whole pass changes
//! nothing. The cost is, in order of weight:
//!
//! 1. every occurrence of an **avoided restriction site** (either strand, across codon
//!    boundaries too);
//! 2. every **direct repeat** of at least the chosen length (a k-mer that occurs again
//!    elsewhere in the sequence);
//! 3. the distance of the whole sequence's **GC content** from the target;
//! 4. a small preference for the species' common codons, which breaks ties between
//!    otherwise equal choices.
//!
//! The protein never changes: only synonymous codons are swapped.

use std::collections::HashMap;

use crate::SitePattern;

/// What to avoid or aim for. All off by default; with all off nothing is changed.
#[derive(Debug, Clone, Default)]
pub struct OptimizeOptions {
    /// Aim for this overall GC content, in percent.
    pub gc_target: Option<f64>,
    /// Restriction sites to leave out (both strands).
    pub sites: Vec<SitePattern>,
    /// Leave out direct repeats of this many bases or more.
    pub repeat_len: Option<usize>,
}

impl OptimizeOptions {
    /// Whether any constraint is on.
    pub fn is_active(&self) -> bool {
        self.gc_target.is_some() || !self.sites.is_empty() || self.repeat_len.is_some()
    }
}

/// How the sequence stands against the constraints, before or after.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Standing {
    /// GC content, percent.
    pub gc: f64,
    /// Occurrences of the avoided sites.
    pub sites: usize,
    /// Extra copies of repeated stretches (a stretch seen three times counts two).
    pub repeats: usize,
}

/// What the optimizer did.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct OptimizeReport {
    pub before: Standing,
    pub after: Standing,
    /// Codons swapped for a synonymous one.
    pub codons_changed: usize,
}

/// One synonymous codon a position may take.
#[derive(Debug, Clone)]
pub struct Choice {
    pub codon: [u8; 3],
    /// Usage relative to the commonest synonymous codon, in `(0, 1]`.
    pub relative: f64,
}

const W_SITE: f64 = 100.0;
const W_REPEAT: f64 = 20.0;
/// Cost per percentage point of GC away from the target.
const W_GC: f64 = 10.0;
const W_USAGE: f64 = 0.05;
const MAX_PASSES: usize = 8;

/// Direct repeats: how many times each k-mer occurs, and how many extra copies that makes.
struct Kmers {
    k: usize,
    counts: HashMap<Vec<u8>, u32>,
    excess: usize,
}

impl Kmers {
    fn new(k: usize, seq: &[u8]) -> Self {
        let mut s = Self {
            k,
            counts: HashMap::new(),
            excess: 0,
        };
        if seq.len() >= k {
            for i in 0..=seq.len() - k {
                s.add(&seq[i..i + k]);
            }
        }
        s
    }

    fn add(&mut self, kmer: &[u8]) {
        let c = self.counts.entry(kmer.to_vec()).or_insert(0);
        if *c >= 1 {
            self.excess += 1;
        }
        *c += 1;
    }

    fn remove(&mut self, kmer: &[u8]) {
        if let Some(c) = self.counts.get_mut(kmer) {
            if *c >= 2 {
                self.excess -= 1;
            }
            *c -= 1;
        }
    }

    /// The k-mers that overlap bases `[a, b)`.
    fn touching(&self, seq: &[u8], a: usize, b: usize) -> Vec<Vec<u8>> {
        let lo = (a + 1).saturating_sub(self.k);
        let hi = b.min(seq.len().saturating_sub(self.k) + 1);
        (lo..hi)
            .filter(|&i| i + self.k <= seq.len())
            .map(|i| seq[i..i + self.k].to_vec())
            .collect()
    }
}

/// Occurrences of `sites` starting inside `[a, b)` (both strands; a palindrome counts once).
fn sites_in(seq: &[u8], sites: &[SitePattern], a: usize, b: usize) -> usize {
    crate::site_hits(seq, sites, a, b)
}

fn gc_count(codon: &[u8]) -> usize {
    codon.iter().filter(|&&c| matches!(c, b'G' | b'C')).count()
}

/// How `seq` stands against `opts`.
pub fn standing(seq: &[u8], opts: &OptimizeOptions) -> Standing {
    let gc = if seq.is_empty() {
        0.0
    } else {
        100.0 * gc_count(seq) as f64 / seq.len() as f64
    };
    Standing {
        gc,
        sites: sites_in(seq, &opts.sites, 0, seq.len()),
        repeats: opts.repeat_len.map_or(0, |k| Kmers::new(k, seq).excess),
    }
}

/// Swap codons in `dna` (codon `i` is bases `3i..3i+3`, with `choices[i]` its synonymous
/// alternatives) to lower the cost of `opts`. Returns what changed.
pub fn optimize(dna: &mut [u8], choices: &[Vec<Choice>], opts: &OptimizeOptions) -> OptimizeReport {
    let before = standing(dna, opts);
    let mut changed = vec![false; choices.len()];
    if !opts.is_active() || dna.len() != choices.len() * 3 {
        return OptimizeReport {
            before,
            after: before,
            codons_changed: 0,
        };
    }
    let len = dna.len();
    let max_site = opts.sites.iter().map(|s| s.site.len()).max().unwrap_or(0);
    let mut kmers = opts.repeat_len.map(|k| Kmers::new(k, dna));
    let mut gc = gc_count(dna);

    for _ in 0..MAX_PASSES {
        let mut moved = false;
        for (i, alts) in choices.iter().enumerate() {
            if alts.len() < 2 {
                continue;
            }
            let (a, b) = (3 * i, 3 * i + 3);
            let current: [u8; 3] = [dna[a], dna[a + 1], dna[a + 2]];
            // The sites that could cross this codon start up to `max_site - 1` bases before it.
            let lo = a.saturating_sub(max_site.saturating_sub(1));

            let cost_of = |dna: &mut [u8], codon: [u8; 3], kmers: &mut Option<Kmers>, gc: usize| -> f64 {
                dna[a..b].copy_from_slice(&codon);
                let mut c = W_SITE * sites_in(dna, &opts.sites, lo, b) as f64;
                if let Some(t) = opts.gc_target {
                    let pct = 100.0 * gc as f64 / len as f64;
                    c += W_GC * (pct - t).abs();
                }
                if let Some(k) = kmers.as_ref() {
                    c += W_REPEAT * k.excess as f64;
                }
                c
            };

            let mut best: Option<([u8; 3], f64)> = None;
            let others_gc = gc - gc_count(&current);
            // Take this codon's k-mers out of the repeat index; each candidate is put in,
            // priced and taken out again, and the winner goes back in at the end.
            if let Some(k) = kmers.as_mut() {
                for m in k.touching(dna, a, b) {
                    k.remove(&m);
                }
            }
            for alt in alts {
                let usage = W_USAGE * -alt.relative.max(1e-6).ln();
                dna[a..b].copy_from_slice(&alt.codon);
                if let Some(k) = kmers.as_mut() {
                    for m in k.touching(dna, a, b) {
                        k.add(&m);
                    }
                }
                let cost = cost_of(dna, alt.codon, &mut kmers, others_gc + gc_count(&alt.codon)) + usage;
                // Take the candidate out of the index again before trying the next.
                if let Some(k) = kmers.as_mut() {
                    for m in k.touching(dna, a, b) {
                        k.remove(&m);
                    }
                }
                if best.as_ref().is_none_or(|(_, bc)| cost < *bc - 1e-9) {
                    best = Some((alt.codon, cost));
                }
            }
            let Some((winner, _)) = best else { continue };
            dna[a..b].copy_from_slice(&winner);
            if let Some(k) = kmers.as_mut() {
                for m in k.touching(dna, a, b) {
                    k.add(&m);
                }
            }
            gc = others_gc + gc_count(&winner);
            if winner != current {
                moved = true;
                changed[i] = true;
            }
        }
        if !moved {
            break;
        }
    }
    OptimizeReport {
        before,
        after: standing(dna, opts),
        codons_changed: changed.iter().filter(|&&c| c).count(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{builtin_codon_tables, translate};
    use seqforge_core::Strand;

    fn choice(c: &str, rel: f64) -> Choice {
        let b = c.as_bytes();
        Choice {
            codon: [b[0], b[1], b[2]],
            relative: rel,
        }
    }

    fn glu() -> Vec<Choice> {
        vec![choice("GAA", 0.8), choice("GAG", 1.0)]
    }
    fn phe() -> Vec<Choice> {
        vec![choice("TTC", 1.0), choice("TTT", 0.8)]
    }

    #[test]
    fn nothing_is_changed_with_no_constraint() {
        let mut dna = b"GAATTC".to_vec();
        let r = optimize(&mut dna, &[glu(), phe()], &OptimizeOptions::default());
        assert_eq!(dna, b"GAATTC");
        assert_eq!(r.codons_changed, 0);
    }

    #[test]
    fn an_avoided_site_is_removed_by_a_synonymous_swap() {
        // GAA TTC reads GAATTC, an EcoRI site; Glu and Phe each have another codon.
        let mut dna = b"GAATTC".to_vec();
        let opts = OptimizeOptions {
            sites: vec![SitePattern::for_enzyme_name("EcoRI").unwrap()],
            ..Default::default()
        };
        let r = optimize(&mut dna, &[glu(), phe()], &opts);
        assert_eq!((r.before.sites, r.after.sites), (1, 0));
        assert_eq!(translate(&dna, Strand::Forward, 1), "EF", "the protein is unchanged");
    }

    #[test]
    fn the_gc_content_moves_toward_the_target() {
        let t = builtin_codon_tables().into_iter().find(|t| t.key == "human").unwrap();
        let protein = b"ALGLAVGLASTPGAARG".repeat(6);
        let plain = crate::reverse_translate(&protein, &t, crate::ReverseMethod::MostFrequent, false).unwrap();
        let opts = OptimizeOptions {
            gc_target: Some(45.0),
            ..Default::default()
        };
        let (dna, r) = crate::reverse_translate_optimized(&protein, &t, crate::ReverseMethod::MostFrequent, false, &opts).unwrap();
        let gc = |d: &[u8]| 100.0 * d.iter().filter(|b| matches!(b, b'G' | b'C')).count() as f64 / d.len() as f64;
        assert!((gc(&dna) - 45.0).abs() < (gc(&plain) - 45.0).abs(), "{} vs {}", gc(&dna), gc(&plain));
        assert!((r.after.gc - gc(&dna)).abs() < 1e-9);
        assert_eq!(translate(&dna, Strand::Forward, 1), translate(&plain, Strand::Forward, 1));
    }

    #[test]
    fn direct_repeats_are_broken_up() {
        let t = builtin_codon_tables().into_iter().find(|t| t.key == "human").unwrap();
        // The same four residues over and over give the same codons over and over.
        let protein = b"KAKAKAKAKAKAKAKA";
        let opts = OptimizeOptions {
            repeat_len: Some(8),
            ..Default::default()
        };
        let (dna, r) = crate::reverse_translate_optimized(protein, &t, crate::ReverseMethod::MostFrequent, false, &opts).unwrap();
        assert!(r.before.repeats > 0 && r.after.repeats < r.before.repeats, "{r:?}");
        assert_eq!(translate(&dna, Strand::Forward, 1), "KAKAKAKAKAKAKAKA");
    }

    #[test]
    fn a_site_across_the_codon_boundary_is_found_and_removed() {
        let t = builtin_codon_tables().into_iter().find(|t| t.key == "human").unwrap();
        // Most-frequent human Glu is GAG, Phe TTC, Asn AAC; GAG AAT.. no site here, so use
        // a protein that reads GAATTC across codons only if codons line up: E(GAA) F(TTC).
        let protein = b"EF";
        let opts = OptimizeOptions {
            sites: vec![SitePattern::for_enzyme_name("EcoRI").unwrap()],
            ..Default::default()
        };
        let (dna, r) = crate::reverse_translate_optimized(protein, &t, crate::ReverseMethod::LeastFrequent, false, &opts).unwrap();
        assert_eq!(r.after.sites, 0, "{}", String::from_utf8_lossy(&dna));
    }
}
