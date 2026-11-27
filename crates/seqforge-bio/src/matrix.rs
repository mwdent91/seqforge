//! Substitution scoring: what aligning two residues is worth.
//!
//! Nucleotides score by a plain match / mismatch pair (adjustable). Proteins score by
//! a substitution matrix — [`SubMatrix::Blosum62`] (the usual default) or
//! [`SubMatrix::Pam250`] (for more distant relatives) — read from the NCBI matrix
//! files that ship with the program.

use std::sync::OnceLock;

use seqforge_core::Molecule;
use serde::{Deserialize, Serialize};

/// Symbols a scored sequence can hold: the 26 letters `A`–`Z`, then `*` (a stop).
pub const NSYM: usize = 27;

/// The index of `N`: neutral in a nucleotide alignment (and asparagine in a protein).
pub const IDX_N: usize = 13;

/// The index of a residue letter (`A`–`Z` case-insensitively → 0–25, `*` → 26); `None`
/// for a gap or anything else.
pub fn sym_index(b: u8) -> Option<usize> {
    match b.to_ascii_uppercase() {
        c @ b'A'..=b'Z' => Some(usize::from(c - b'A')),
        b'*' => Some(26),
        _ => None,
    }
}

/// How two aligned residues are scored.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum SubMatrix {
    /// Nucleotides: `match_score` for the same base, `mismatch` for a different one,
    /// `N` neutral.
    #[default]
    Nucleotide,
    /// BLOSUM62: proteins about 62% identical or less (the usual choice).
    Blosum62,
    /// PAM250: distant protein relatives.
    Pam250,
}

type Table = [[i8; NSYM]; NSYM];

impl SubMatrix {
    /// The molecule this scores.
    pub fn molecule(self) -> Molecule {
        match self {
            Self::Nucleotide => Molecule::Dna,
            Self::Blosum62 | Self::Pam250 => Molecule::Protein,
        }
    }

    /// The word used on the command line and in files.
    pub fn word(self) -> &'static str {
        match self {
            Self::Nucleotide => "nucleotide",
            Self::Blosum62 => "blosum62",
            Self::Pam250 => "pam250",
        }
    }

    /// Parse [`word`](Self::word) (case-insensitive, `-`/`_` ignored).
    pub fn parse(s: &str) -> Option<Self> {
        match s
            .trim()
            .to_ascii_lowercase()
            .replace(['-', '_', ' '], "")
            .as_str()
        {
            "nucleotide" | "dna" | "simple" => Some(Self::Nucleotide),
            "blosum62" | "blosum" => Some(Self::Blosum62),
            "pam250" | "pam" => Some(Self::Pam250),
            _ => None,
        }
    }

    /// The protein matrices, with the name a dialog shows.
    pub const PROTEIN: [(SubMatrix, &'static str); 2] = [
        (SubMatrix::Blosum62, "BLOSUM62"),
        (SubMatrix::Pam250, "PAM250"),
    ];

    /// The lookup table of a protein matrix (`None` for the nucleotide scheme).
    pub(crate) fn table(self) -> Option<&'static Table> {
        static BLOSUM: OnceLock<Table> = OnceLock::new();
        static PAM: OnceLock<Table> = OnceLock::new();
        match self {
            Self::Nucleotide => None,
            Self::Blosum62 => {
                Some(BLOSUM.get_or_init(|| parse_ncbi(include_str!("matrices/BLOSUM62"))))
            }
            Self::Pam250 => Some(PAM.get_or_init(|| parse_ncbi(include_str!("matrices/PAM250")))),
        }
    }

    /// The score of aligning residues `a` and `b` (letters, case-insensitive) under a
    /// protein matrix; `None` for the nucleotide scheme or a non-residue.
    pub fn score(self, a: u8, b: u8) -> Option<i32> {
        let t = self.table()?;
        Some(i32::from(t[sym_index(a)?][sym_index(b)?]))
    }
}

/// Read an NCBI-format matrix file (`#` comments, a header of residue letters, then
/// one row per residue). Letters the file lacks (`J`, `O`, `U`) score like `X`.
fn parse_ncbi(text: &str) -> Table {
    let mut lines = text
        .lines()
        .filter(|l| !l.trim_start().starts_with('#') && !l.trim().is_empty());
    let header: Vec<usize> = lines
        .next()
        .expect("a header row")
        .split_whitespace()
        .map(|t| sym_index(t.as_bytes()[0]).expect("a residue letter"))
        .collect();
    let mut t: Table = [[i8::MIN; NSYM]; NSYM];
    for line in lines {
        let mut cells = line.split_whitespace();
        let row = sym_index(cells.next().expect("a row letter").as_bytes()[0]).expect("a letter");
        for (col, v) in header.iter().zip(cells) {
            t[row][*col] = v.parse().expect("a score");
        }
    }
    // A letter the file lacks scores like `X` against everything.
    let x = sym_index(b'X').expect("X");
    let known: Vec<bool> = (0..NSYM).map(|i| header.contains(&i)).collect();
    let src = |i: usize| if known[i] { i } else { x };
    let read = t;
    for (i, row) in t.iter_mut().enumerate() {
        for (j, cell) in row.iter_mut().enumerate() {
            if !known[i] || !known[j] {
                *cell = read[src(i)][src(j)];
            }
        }
    }
    t
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn residues_index_by_letter() {
        assert_eq!(sym_index(b'A'), Some(0));
        assert_eq!(sym_index(b'n'), Some(IDX_N));
        assert_eq!(sym_index(b'Z'), Some(25));
        assert_eq!(sym_index(b'*'), Some(26));
        assert_eq!(sym_index(b'-'), None);
    }

    #[test]
    fn the_matrices_are_the_published_ones() {
        let b = SubMatrix::Blosum62;
        // Well-known BLOSUM62 entries.
        assert_eq!(b.score(b'A', b'A'), Some(4));
        assert_eq!(b.score(b'W', b'W'), Some(11));
        assert_eq!(b.score(b'C', b'C'), Some(9));
        assert_eq!(b.score(b'W', b'C'), Some(-2));
        assert_eq!(b.score(b'I', b'V'), Some(3));
        assert_eq!(b.score(b'D', b'E'), Some(2));
        assert_eq!(b.score(b'a', b'r'), Some(-1), "case-insensitive");
        let p = SubMatrix::Pam250;
        assert_eq!(p.score(b'W', b'W'), Some(17));
        assert_eq!(p.score(b'C', b'C'), Some(12));
        assert_eq!(p.score(b'L', b'M'), Some(4));
        assert_eq!(SubMatrix::Nucleotide.score(b'A', b'A'), None);
        assert_eq!(b.score(b'-', b'A'), None);
    }

    #[test]
    #[allow(clippy::needless_range_loop)]
    fn both_matrices_are_symmetric_and_complete() {
        for m in [SubMatrix::Blosum62, SubMatrix::Pam250] {
            let t = m.table().unwrap();
            for i in 0..NSYM {
                for j in 0..NSYM {
                    assert_eq!(t[i][j], t[j][i], "{m:?} {i},{j}");
                    assert_ne!(t[i][j], i8::MIN, "{m:?} {i},{j} unfilled");
                }
            }
            // A residue scores best against itself (the 20 standard ones).
            for &a in b"ACDEFGHIKLMNPQRSTVWY" {
                let i = sym_index(a).unwrap();
                assert!((0..NSYM).all(|j| t[i][j] <= t[i][i]), "{m:?} {}", a as char);
            }
        }
    }

    #[test]
    fn words_parse_and_name_their_molecule() {
        for m in [
            SubMatrix::Nucleotide,
            SubMatrix::Blosum62,
            SubMatrix::Pam250,
        ] {
            assert_eq!(SubMatrix::parse(m.word()), Some(m));
        }
        assert_eq!(SubMatrix::parse("BLOSUM-62"), Some(SubMatrix::Blosum62));
        assert_eq!(SubMatrix::Pam250.molecule(), Molecule::Protein);
        assert_eq!(SubMatrix::Nucleotide.molecule(), Molecule::Dna);
        assert_eq!(SubMatrix::parse("gonnet"), None);
    }
}
