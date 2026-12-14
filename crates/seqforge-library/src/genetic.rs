//! The standard genetic code and IUPAC nucleotide ambiguity codes.

use std::sync::OnceLock;

/// The twenty amino acids, in the order the UI lists them.
pub const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// The fifteen IUPAC nucleotide codes (`A C G T` and the eleven ambiguity codes).
pub const IUPAC: &[u8; 15] = b"ACGTRYSWKMBDHVN";

/// A nucleotide set as a bitmask: `A`=1, `C`=2, `G`=4, `T`=8.
pub type BaseMask = u8;

/// The bases an IUPAC code (`U` counts as `T`) stands for, or `None` if it is not one.
pub fn iupac_mask(b: u8) -> Option<BaseMask> {
    Some(match b.to_ascii_uppercase() {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        b'T' | b'U' => 8,
        b'R' => 1 | 4,
        b'Y' => 2 | 8,
        b'S' => 2 | 4,
        b'W' => 1 | 8,
        b'K' => 4 | 8,
        b'M' => 1 | 2,
        b'B' => 2 | 4 | 8,
        b'D' => 1 | 4 | 8,
        b'H' => 1 | 2 | 8,
        b'V' => 1 | 2 | 4,
        b'N' => 15,
        _ => return None,
    })
}

/// The IUPAC code for a non-empty base set.
pub fn mask_iupac(mask: BaseMask) -> u8 {
    match mask & 15 {
        1 => b'A',
        2 => b'C',
        4 => b'G',
        8 => b'T',
        5 => b'R',
        10 => b'Y',
        6 => b'S',
        9 => b'W',
        12 => b'K',
        3 => b'M',
        14 => b'B',
        13 => b'D',
        11 => b'H',
        7 => b'V',
        _ => b'N',
    }
}

/// The concrete bases (`ACGT`) in a mask, in `A C G T` order.
pub fn mask_bases(mask: BaseMask) -> Vec<u8> {
    b"ACGT"
        .iter()
        .enumerate()
        .filter(|(i, _)| mask & (1 << i) != 0)
        .map(|(_, &b)| b)
        .collect()
}

/// The complement of a mask (`A<->T`, `C<->G`).
pub fn mask_complement(mask: BaseMask) -> BaseMask {
    ((mask & 1) << 3) | ((mask & 8) >> 3) | ((mask & 2) << 1) | ((mask & 4) >> 1)
}

/// The amino acid (`*` for a stop) a concrete codon stands for; `None` for anything that is not
/// three of `ACGT`.
pub fn codon_aa(codon: &[u8]) -> Option<u8> {
    seqforge_bio::codon_aa(&[
        codon.first()?.to_ascii_uppercase(),
        codon.get(1)?.to_ascii_uppercase(),
        codon.get(2)?.to_ascii_uppercase(),
    ])
    .filter(|_| codon.len() == 3)
}

/// Every concrete codon an IUPAC triplet stands for, in `ACGT` order.
pub fn expand_triplet(triplet: &[u8]) -> Option<Vec<[u8; 3]>> {
    if triplet.len() != 3 {
        return None;
    }
    let m: Vec<Vec<u8>> = triplet.iter().map(|&b| iupac_mask(b).map(mask_bases)).collect::<Option<_>>()?;
    let mut out = Vec::with_capacity(m[0].len() * m[1].len() * m[2].len());
    for &a in &m[0] {
        for &b in &m[1] {
            for &c in &m[2] {
                out.push([a, b, c]);
            }
        }
    }
    Some(out)
}

/// The reverse complement of an IUPAC sequence.
pub fn reverse_complement(seq: &[u8]) -> Vec<u8> {
    seq.iter()
        .rev()
        .map(|&b| match iupac_mask(b) {
            Some(m) => mask_iupac(mask_complement(m)),
            None => b,
        })
        .collect()
}

/// A set of residues as a bitmask over [`AA_INDEX`] positions (twenty amino acids and the stop).
pub type AaSet = u32;

/// The bit for a residue (`*` is the stop), or 0 if it is not one.
pub fn aa_bit(aa: u8) -> AaSet {
    match aa.to_ascii_uppercase() {
        b'*' => 1 << 20,
        c => AMINO_ACIDS.iter().position(|&a| a == c).map_or(0, |i| 1 << i),
    }
}

/// The residues of a set, in [`AMINO_ACIDS`] order, the stop (`*`) last.
pub fn aa_list(set: AaSet) -> Vec<u8> {
    let mut v: Vec<u8> = AMINO_ACIDS.iter().copied().filter(|&a| set & aa_bit(a) != 0).collect();
    if set & aa_bit(b'*') != 0 {
        v.push(b'*');
    }
    v
}

/// Residue set from letters (anything that is not a residue is ignored).
pub fn aa_set(residues: &[u8]) -> AaSet {
    residues.iter().fold(0, |s, &a| s | aa_bit(a))
}

/// One IUPAC triplet with everything derived from it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Triplet {
    pub code: [u8; 3],
    pub codons: Vec<[u8; 3]>,
    /// The residues (and the stop) it can encode.
    pub residues: AaSet,
}

impl Triplet {
    pub fn text(&self) -> String {
        String::from_utf8_lossy(&self.code).into_owned()
    }
}

/// Parse and expand one triplet such as `NNK`.
pub fn triplet(code: &str) -> Option<Triplet> {
    let b = code.trim().to_ascii_uppercase().replace('U', "T");
    let b = b.as_bytes();
    let codons = expand_triplet(b)?;
    let residues = codons.iter().filter_map(|c| codon_aa(c)).fold(0, |s, a| s | aa_bit(a));
    Some(Triplet { code: [b[0], b[1], b[2]], codons, residues })
}

/// All 15^3 = 3,375 IUPAC triplets, expanded once.
pub fn all_triplets() -> &'static [Triplet] {
    static ALL: OnceLock<Vec<Triplet>> = OnceLock::new();
    ALL.get_or_init(|| {
        let mut v = Vec::with_capacity(3375);
        for &a in IUPAC {
            for &b in IUPAC {
                for &c in IUPAC {
                    v.push(triplet(std::str::from_utf8(&[a, b, c]).unwrap()).unwrap());
                }
            }
        }
        v
    })
}

/// One-letter to three-letter residue names, for the UI.
pub fn three_letter(aa: u8) -> &'static str {
    match aa {
        b'A' => "Ala",
        b'C' => "Cys",
        b'D' => "Asp",
        b'E' => "Glu",
        b'F' => "Phe",
        b'G' => "Gly",
        b'H' => "His",
        b'I' => "Ile",
        b'K' => "Lys",
        b'L' => "Leu",
        b'M' => "Met",
        b'N' => "Asn",
        b'P' => "Pro",
        b'Q' => "Gln",
        b'R' => "Arg",
        b'S' => "Ser",
        b'T' => "Thr",
        b'V' => "Val",
        b'W' => "Trp",
        b'Y' => "Tyr",
        b'*' => "Stop",
        _ => "?",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn standard_code_spot_checks() {
        assert_eq!(codon_aa(b"ATG"), Some(b'M'));
        assert_eq!(codon_aa(b"TAG"), Some(b'*'));
        assert_eq!(codon_aa(b"tgg"), Some(b'W'));
        assert_eq!(codon_aa(b"NNK"), None);
    }

    #[test]
    fn there_are_3375_triplets() {
        assert_eq!(all_triplets().len(), 3375);
        let nnn = triplet("NNN").unwrap();
        assert_eq!(nnn.codons.len(), 64);
        assert_eq!(aa_list(nnn.residues).len(), 21);
    }

    #[test]
    fn nnk_encodes_all_twenty_and_one_stop() {
        let t = triplet("NNK").unwrap();
        assert_eq!(t.codons.len(), 32);
        assert_eq!(aa_list(t.residues).len(), 21);
        assert_eq!(t.codons.iter().filter(|c| codon_aa(&c[..]) == Some(b'*')).count(), 1); // TAG
    }

    #[test]
    fn ndt_gives_twelve_residues_and_no_stop() {
        let t = triplet("NDT").unwrap();
        assert_eq!(t.codons.len(), 12);
        assert_eq!(aa_list(t.residues), b"CDFGHILNRSVY".to_vec());
        assert_eq!(aa_list(t.residues).len(), 12);
        assert!(t.residues & aa_bit(b'*') == 0);
    }

    #[test]
    fn mask_roundtrip() {
        for &c in IUPAC {
            assert_eq!(mask_iupac(iupac_mask(c).unwrap()), c);
        }
        assert_eq!(reverse_complement(b"GAATTC"), b"GAATTC".to_vec());
        assert_eq!(reverse_complement(b"AAAN"), b"NTTT".to_vec());
    }
}
