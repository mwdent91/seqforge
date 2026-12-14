//! The template: a protein or a nucleotide sequence, read in one frame.
//!
//! A nucleotide template is held on its **coding strand** (the reverse complement for a minus
//! frame), so the library is written in the orientation that is translated. The bidirectional
//! map between residue index and nucleotide range is [`Template::nt_range`] /
//! [`Template::aa_at_nt`]; everything later (site selection, codon replacement, enzyme windows)
//! uses it. The one or two unused bases that trail a frame, and any bases before the frame,
//! are kept and written out unchanged.

use crate::genetic::{codon_aa, reverse_complement};
use crate::sha256;
use crate::{LibError, err};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Alphabet {
    Nucleotide,
    Protein,
}

impl Alphabet {
    pub fn word(self) -> &'static str {
        match self {
            Alphabet::Nucleotide => "nucleotide",
            Alphabet::Protein => "protein",
        }
    }
}

/// Which reading frame to translate.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Frame {
    /// Forward strand, starting at base 1, 2 or 3.
    Plus(u8),
    /// Reverse strand, starting at base 1, 2 or 3 of the reverse complement.
    Minus(u8),
    /// An annotated CDS: `start..end` in the template's own coordinates (0-based, end exclusive).
    Cds { start: usize, end: usize, reverse: bool },
}

impl Frame {
    pub fn label(self) -> String {
        match self {
            Frame::Plus(k) => format!("+{k}"),
            Frame::Minus(k) => format!("-{k}"),
            Frame::Cds { start, end, reverse } => {
                format!("CDS {}..{}{}", start + 1, end, if reverse { " (complement)" } else { "" })
            }
        }
    }
}

/// Guess the alphabet: nucleotide if at least 90% of the characters are in `ACGTUN` and the
/// sequence is at least 12 long; otherwise protein. Short peptides are genuinely ambiguous,
/// so the wizard offers an override.
pub fn detect_alphabet(seq: &[u8]) -> Alphabet {
    if seq.len() < 12 {
        return Alphabet::Protein;
    }
    let n = seq.iter().filter(|b| matches!(b.to_ascii_uppercase(), b'A' | b'C' | b'G' | b'T' | b'U' | b'N')).count();
    if n * 10 >= seq.len() * 9 { Alphabet::Nucleotide } else { Alphabet::Protein }
}

/// The residues or bases of pasted text: a FASTA header line is dropped (its first word is
/// returned as the name), whitespace, digits and gaps are ignored, letters are upper-cased.
pub fn clean_sequence(raw: &str) -> (Option<String>, Vec<u8>) {
    let mut name = None;
    let mut seq = Vec::new();
    for line in raw.lines() {
        let t = line.trim();
        if let Some(h) = t.strip_prefix('>') {
            if name.is_none() {
                name = h.split_whitespace().next().map(str::to_string);
            }
            if !seq.is_empty() {
                break; // only the first record
            }
            continue;
        }
        seq.extend(t.bytes().filter(|b| b.is_ascii_alphabetic() || *b == b'*').map(|b| b.to_ascii_uppercase()));
    }
    (name, seq)
}

#[derive(Debug, Clone)]
pub struct Template {
    pub name: String,
    pub alphabet: Alphabet,
    /// The sequence as given.
    pub source: Vec<u8>,
    pub frame: Frame,
    /// The coding-strand nucleotides (empty for a protein template).
    pub coding: Vec<u8>,
    /// Index in `coding` of the first base of the first codon.
    pub region_start: usize,
    /// The translation (for a protein template, the protein itself).
    pub protein: Vec<u8>,
}

impl Template {
    /// A protein template. `*` is allowed (a stop).
    pub fn protein(name: &str, seq: &[u8]) -> Result<Template, LibError> {
        let protein: Vec<u8> = seq.iter().map(|b| b.to_ascii_uppercase()).collect();
        if protein.is_empty() {
            return err("the template is empty");
        }
        if let Some(&bad) = protein.iter().find(|b| !(b.is_ascii_uppercase() || **b == b'*')) {
            return err(format!("{:?} is not a residue", bad as char));
        }
        Ok(Template {
            name: name.to_string(),
            alphabet: Alphabet::Protein,
            source: protein.clone(),
            frame: Frame::Plus(1),
            coding: Vec::new(),
            region_start: 0,
            protein,
        })
    }

    /// A nucleotide template read in `frame`.
    pub fn nucleotide(name: &str, seq: &[u8], frame: Frame) -> Result<Template, LibError> {
        let src: Vec<u8> = seq.iter().map(|b| if b.eq_ignore_ascii_case(&b'U') { b'T' } else { b.to_ascii_uppercase() }).collect();
        if src.len() < 3 {
            return err("the template has fewer than three bases");
        }
        let (reverse, start, end) = match frame {
            Frame::Plus(k) | Frame::Minus(k) if !(1..=3).contains(&k) => return err("the frame is 1, 2 or 3"),
            Frame::Plus(k) => (false, usize::from(k) - 1, src.len()),
            Frame::Minus(k) => (true, usize::from(k) - 1, src.len()),
            Frame::Cds { start, end, reverse } => {
                if end > src.len() || start >= end {
                    return err("the CDS lies outside the sequence");
                }
                // Coordinates on the coding strand.
                if reverse { (true, src.len() - end, src.len() - start) } else { (false, start, end) }
            }
        };
        let coding = if reverse { reverse_complement(&src) } else { src.clone() };
        let n = end.saturating_sub(start) / 3;
        let mut protein = Vec::with_capacity(n);
        for i in 0..n {
            let c = &coding[start + 3 * i..start + 3 * i + 3];
            protein.push(codon_aa(c).unwrap_or(b'X'));
        }
        if protein.is_empty() {
            return err("no complete codon in this frame");
        }
        Ok(Template {
            name: name.to_string(),
            alphabet: Alphabet::Nucleotide,
            source: src,
            frame,
            coding,
            region_start: start,
            protein,
        })
    }

    pub fn n_residues(&self) -> usize {
        self.protein.len()
    }

    /// Where residue `i`'s codon sits in [`Self::coding`]. For a protein template this is the
    /// position it would have in the reverse-translated sequence.
    pub fn nt_range(&self, i: usize) -> std::ops::Range<usize> {
        let s = self.region_start + 3 * i;
        s..s + 3
    }

    /// The residue whose codon covers coding-strand base `nt`, if any.
    pub fn aa_at_nt(&self, nt: usize) -> Option<usize> {
        let rel = nt.checked_sub(self.region_start)?;
        let i = rel / 3;
        (i < self.protein.len()).then_some(i)
    }

    /// The template's own codon at residue `i` (nucleotide templates only).
    pub fn codon(&self, i: usize) -> Option<[u8; 3]> {
        if self.alphabet == Alphabet::Protein {
            return None;
        }
        let r = self.nt_range(i);
        Some([self.coding[r.start], self.coding[r.start + 1], self.coding[r.start + 2]])
    }

    /// Bases before the first codon, on the coding strand.
    pub fn leading(&self) -> &[u8] {
        &self.coding[..self.region_start.min(self.coding.len())]
    }

    /// Bases after the last complete codon, on the coding strand (kept unchanged).
    pub fn trailing(&self) -> &[u8] {
        if self.alphabet == Alphabet::Protein {
            return &[];
        }
        &self.coding[self.region_start + 3 * self.protein.len()..]
    }

    /// SHA-256 of the template sequence as given, as lower-case hex.
    pub fn sha256(&self) -> String {
        sha256::hex(&self.source)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_alphabet() {
        assert_eq!(detect_alphabet(b"ATGGCCATTGCAATGGCC"), Alphabet::Nucleotide);
        assert_eq!(detect_alphabet(b"MAGCT"), Alphabet::Protein);
        assert_eq!(detect_alphabet(b"QVQLVESGGGLVQPGGSLRLSCAASGFTFS"), Alphabet::Protein);
    }

    #[test]
    fn cleans_pasted_fasta() {
        let (n, s) = clean_sequence(">vh1 heavy\nQVQL 10\nVESG\n>second\nAAA\n");
        assert_eq!(n.as_deref(), Some("vh1"));
        assert_eq!(s, b"QVQLVESG".to_vec());
    }

    #[test]
    fn frames_translate_and_keep_flanks() {
        // ATG GCC TAA G
        let t = Template::nucleotide("t", b"ATGGCCTAAG", Frame::Plus(1)).unwrap();
        assert_eq!(t.protein, b"MA*".to_vec());
        assert_eq!(t.trailing(), b"G");
        assert_eq!(t.nt_range(1), 3..6);
        assert_eq!(t.aa_at_nt(4), Some(1));
        assert_eq!(t.aa_at_nt(9), None);
        let t2 = Template::nucleotide("t", b"CATGGCCTAAG", Frame::Plus(2)).unwrap();
        assert_eq!(t2.protein, b"MA*".to_vec());
        assert_eq!(t2.leading(), b"C");
    }

    #[test]
    fn minus_frame_is_held_on_the_coding_strand() {
        // reverse complement of ATGGCCTAA is TTAGGCCAT
        let t = Template::nucleotide("t", b"TTAGGCCAT", Frame::Minus(1)).unwrap();
        assert_eq!(t.protein, b"MA*".to_vec());
        assert_eq!(t.coding, b"ATGGCCTAA".to_vec());
        // A rev-comp CDS 0..9 gives M A *
        let c = Template::nucleotide("t", b"TTAGGCCAT", Frame::Cds { start: 0, end: 9, reverse: true }).unwrap();
        assert_eq!(c.protein, b"MA*".to_vec());
    }

    #[test]
    fn cds_captures_the_start_offset() {
        let t = Template::nucleotide("t", b"CCATGGCCTAAGG", Frame::Cds { start: 2, end: 11, reverse: false }).unwrap();
        assert_eq!(t.protein, b"MA*".to_vec());
        assert_eq!(t.region_start, 2);
    }

    #[test]
    fn protein_template_has_no_nucleotides() {
        let t = Template::protein("p", b"MAGCT").unwrap();
        assert!(t.codon(0).is_none());
        assert_eq!(t.nt_range(2), 6..9);
        assert!(Template::protein("p", b"").is_err());
    }
}
