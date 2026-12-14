//! Reverse translation with a seeded random generator, so the same seed and inputs always give
//! the same library.

use seqforge_bio::CodonTable;

use crate::genetic::codon_aa;

/// xoshiro256** seeded through SplitMix64. Small, fast, and reproducible across platforms.
#[derive(Debug, Clone)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut x = seed;
        let mut next = || {
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        };
        Rng { s: [next(), next(), next(), next()] }
    }

    pub fn next_u64(&mut self) -> u64 {
        let r = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        r
    }

    /// Uniform in `[0, 1)`.
    pub fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// A seed for a run that did not ask for one (recorded in the output so it can be reproduced).
pub fn fresh_seed() -> u64 {
    let t = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(1, |d| d.as_nanos() as u64);
    // Mix so that two runs in the same clock tick still differ in their high bits.
    Rng::new(t ^ (std::process::id() as u64).rotate_left(32)).next_u64()
}

/// How a codon is picked for a residue.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Scheme {
    /// The host's commonest synonymous codon, every time.
    MostFrequent,
    /// Uniform over the synonymous codons.
    Random,
    /// In proportion to the host's usage.
    Weighted,
    /// Weighted, after dropping codons used in less than `cutoff` (a fraction, 0.10 = 10%) of
    /// their amino acid's codons.
    WeightedMin(f64),
}

impl Scheme {
    pub fn label(self) -> String {
        match self {
            Scheme::MostFrequent => "most frequent".into(),
            Scheme::Random => "random (uniform)".into(),
            Scheme::Weighted => "weighted random (host usage)".into(),
            Scheme::WeightedMin(c) => format!("weighted random, minimum usage {:.0}%", c * 100.0),
        }
    }
}

/// The residue letters this can reverse-translate: the twenty and the stop.
pub fn can_reverse_translate(aa: u8) -> bool {
    matches!(aa.to_ascii_uppercase(), b'A' | b'C' | b'D' | b'E' | b'F' | b'G' | b'H' | b'I' | b'K' | b'L' | b'M' | b'N' | b'P' | b'Q' | b'R' | b'S' | b'T' | b'V' | b'W' | b'Y' | b'*')
}

/// A host's codons for each residue, with usage, ready to pick from.
#[derive(Debug, Clone)]
pub struct CodonPicker {
    /// Per residue: `(codon, usage)`, most used first.
    by_aa: Vec<(u8, Vec<([u8; 3], f64)>)>,
    pub scheme: Scheme,
}

impl CodonPicker {
    pub fn new(table: &CodonTable, scheme: Scheme) -> CodonPicker {
        let mut by_aa: Vec<(u8, Vec<([u8; 3], f64)>)> = Vec::new();
        for u in &table.codons {
            let b = u.codon.as_bytes();
            if b.len() != 3 {
                continue;
            }
            let codon = [b[0].to_ascii_uppercase(), b[1].to_ascii_uppercase(), b[2].to_ascii_uppercase()];
            let Some(aa) = codon_aa(&codon) else { continue };
            let w = u.per_thousand.max(0.0);
            match by_aa.iter_mut().find(|(a, _)| *a == aa) {
                Some((_, v)) => v.push((codon, w)),
                None => by_aa.push((aa, vec![(codon, w)])),
            }
        }
        for (_, v) in &mut by_aa {
            v.sort_by(|a, b| b.1.partial_cmp(&a.1).unwrap_or(std::cmp::Ordering::Equal).then(a.0.cmp(&b.0)));
        }
        CodonPicker { by_aa, scheme }
    }

    fn family(&self, aa: u8) -> &[([u8; 3], f64)] {
        self.by_aa.iter().find(|(a, _)| *a == aa.to_ascii_uppercase()).map_or(&[], |(_, v)| v)
    }

    /// The synonymous codons of `aa`, host-preferred first (the order a repair tries them in).
    pub fn ranked(&self, aa: u8) -> Vec<[u8; 3]> {
        self.family(aa).iter().map(|c| c.0).collect()
    }

    /// The host's usage of one codon (per thousand).
    pub fn usage(&self, codon: &[u8; 3]) -> f64 {
        let aa = codon_aa(codon).unwrap_or(b'X');
        self.family(aa).iter().find(|c| &c.0 == codon).map_or(0.0, |c| c.1)
    }

    /// The codons the scheme may draw from, with weights.
    fn pool(&self, aa: u8) -> Vec<([u8; 3], f64)> {
        let fam = self.family(aa);
        match self.scheme {
            Scheme::MostFrequent => fam.first().map(|c| vec![(c.0, 1.0)]).unwrap_or_default(),
            Scheme::Random => fam.iter().map(|c| (c.0, 1.0)).collect(),
            Scheme::Weighted => {
                if fam.iter().all(|c| c.1 <= 0.0) {
                    fam.iter().map(|c| (c.0, 1.0)).collect()
                } else {
                    fam.to_vec()
                }
            }
            Scheme::WeightedMin(cutoff) => {
                let total: f64 = fam.iter().map(|c| c.1).sum();
                if total <= 0.0 {
                    return fam.iter().map(|c| (c.0, 1.0)).collect();
                }
                let kept: Vec<_> = fam.iter().filter(|c| c.1 / total >= cutoff).cloned().collect();
                if kept.is_empty() { fam.first().map(|c| vec![*c]).unwrap_or_default() } else { kept }
            }
        }
    }

    /// Pick a codon for `aa`. `None` if the host table has none for it.
    pub fn pick(&self, aa: u8, rng: &mut Rng) -> Option<[u8; 3]> {
        let pool = self.pool(aa);
        match pool.len() {
            0 => None,
            1 => Some(pool[0].0),
            _ => {
                let total: f64 = pool.iter().map(|c| c.1).sum();
                let mut x = rng.unit() * total;
                for (c, w) in &pool {
                    if x < *w {
                        return Some(*c);
                    }
                    x -= w;
                }
                pool.last().map(|c| c.0)
            }
        }
    }
}

#[cfg(test)]
pub(crate) fn test_table() -> CodonTable {
    seqforge_bio::builtin_codon_tables().into_iter().find(|t| t.key == "human").expect("human table")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn same_seed_same_picks() {
        let t = test_table();
        let p = CodonPicker::new(&t, Scheme::Weighted);
        let run = |seed| {
            let mut r = Rng::new(seed);
            (0..50).map(|_| p.pick(b'L', &mut r).unwrap()).collect::<Vec<_>>()
        };
        assert_eq!(run(7), run(7));
        assert_ne!(run(7), run(8));
    }

    #[test]
    fn most_frequent_is_the_top_codon_and_picks_synonymous() {
        let t = test_table();
        let p = CodonPicker::new(&t, Scheme::MostFrequent);
        let mut r = Rng::new(1);
        for aa in *b"ACDEFGHIKLMNPQRSTVWY*" {
            let c = p.pick(aa, &mut r).unwrap();
            assert_eq!(codon_aa(&c), Some(aa));
            assert_eq!(c, p.ranked(aa)[0]);
        }
        assert_eq!(p.pick(b'L', &mut r).unwrap(), *b"CTG"); // human leucine
    }

    #[test]
    fn minimum_usage_drops_rare_codons() {
        let t = test_table();
        let p = CodonPicker::new(&t, Scheme::WeightedMin(0.10));
        let pool = p.pool(b'L');
        let total: f64 = p.family(b'L').iter().map(|c| c.1).sum();
        assert!(pool.len() < 6);
        assert!(pool.iter().all(|c| c.1 / total >= 0.10));
    }

    #[test]
    fn uniform_random_visits_every_codon() {
        let t = test_table();
        let p = CodonPicker::new(&t, Scheme::Random);
        let mut r = Rng::new(3);
        let mut seen = std::collections::BTreeSet::new();
        for _ in 0..500 {
            seen.insert(p.pick(b'S', &mut r).unwrap());
        }
        assert_eq!(seen.len(), 6);
    }
}
