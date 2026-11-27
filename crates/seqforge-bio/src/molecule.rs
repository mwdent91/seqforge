//! Telling nucleotide files from protein files, and the amino-acid alphabet.
//!
//! A document is DNA or protein for its whole life, decided when it is read: a `.faa`
//! file is protein, a `.fna`/`.ffn`/`.frn` file is DNA, a GenBank record whose LOCUS
//! says `aa` is protein, and anything else is judged by its letters.

use std::path::Path;

use seqforge_core::Molecule;

/// The twenty amino acids, plus the ambiguity and special codes a sequence file may
/// carry: `B` (D/N), `Z` (E/Q), `J` (I/L), `X` (any), `U` (selenocysteine), `O`
/// (pyrrolysine), `*` (stop) and `-` (gap).
pub const AMINO_ACIDS: &[u8] = b"ACDEFGHIKLMNPQRSTVWYBZJXUO*-";

/// Whether `b` may appear in a protein sequence (case-insensitive).
pub fn is_amino_acid(b: u8) -> bool {
    AMINO_ACIDS.contains(&b.to_ascii_uppercase())
}

/// Decide what `seq` is. The path's extension settles it when it is unambiguous;
/// otherwise a sequence made (nearly) only of A, C, G, T, U and N is DNA and anything
/// else is protein. An empty sequence is DNA.
pub fn detect_molecule(seq: &[u8], path: Option<&Path>) -> Molecule {
    if let Some(ext) = path
        .and_then(|p| p.extension())
        .and_then(|e| e.to_str())
        .map(str::to_ascii_lowercase)
    {
        match ext.as_str() {
            "faa" => return Molecule::Protein,
            "fna" | "ffn" | "frn" => return Molecule::Dna,
            _ => {}
        }
    }
    let letters = seq.iter().filter(|b| b.is_ascii_alphabetic()).count();
    if letters == 0 {
        return Molecule::Dna;
    }
    let nucleotide = seq
        .iter()
        .filter(|b| {
            matches!(
                b.to_ascii_uppercase(),
                b'A' | b'C' | b'G' | b'T' | b'U' | b'N'
            )
        })
        .count();
    if nucleotide as f64 / letters as f64 >= 0.9 {
        Molecule::Dna
    } else {
        Molecule::Protein
    }
}

/// Read a GenBank file's text, turning a protein record's `aa` LOCUS into the form
/// the GenBank reader understands. Returns the text and whether it was a protein.
///
/// `LOCUS  NP_000537  393 aa  linear  PRI  05-AUG-2023` becomes
/// `LOCUS  NP_000537  393 bp  AA  linear  PRI  05-AUG-2023`.
pub fn genbank_text(path: &Path) -> std::io::Result<(String, bool)> {
    let text = std::fs::read_to_string(path)?;
    let (first, rest) = text.split_once('\n').unwrap_or((&text, ""));
    let toks: Vec<&str> = first.split_whitespace().collect();
    if toks.len() >= 4 && toks[0] == "LOCUS" && toks[3].eq_ignore_ascii_case("aa") {
        let mut tail: Vec<&str> = toks[4..].to_vec();
        let has_type = tail
            .first()
            .is_some_and(|t| !matches!(t.to_ascii_lowercase().as_str(), "linear" | "circular"));
        if !has_type {
            tail.insert(0, "AA");
        }
        let line = format!(
            "LOCUS       {} {} bp    {}",
            toks[1],
            toks[2],
            tail.join("  ")
        );
        return Ok((format!("{line}\n{rest}"), true));
    }
    Ok((text, false))
}

/// Turn the `bp` of a freshly written GenBank record's LOCUS line into `aa`.
pub fn protein_locus(written: &str) -> String {
    match written.split_once('\n') {
        Some((first, rest)) if first.starts_with("LOCUS") => {
            format!("{}\n{rest}", first.replacen(" bp", " aa", 1))
        }
        _ => written.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extensions_settle_it_and_otherwise_the_letters_do() {
        let prot = b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ";
        let dna = b"ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTT";
        assert_eq!(detect_molecule(prot, None), Molecule::Protein);
        assert_eq!(detect_molecule(dna, None), Molecule::Dna);
        assert_eq!(detect_molecule(b"acgtnnacgtu", None), Molecule::Dna);
        assert_eq!(detect_molecule(b"", None), Molecule::Dna);
        // A path decides when it can: a protein of only A/C/G/T/N letters in a .faa.
        assert_eq!(
            detect_molecule(b"ACGT", Some(Path::new("x.faa"))),
            Molecule::Protein
        );
        assert_eq!(
            detect_molecule(prot, Some(Path::new("x.fna"))),
            Molecule::Dna
        );
        assert_eq!(
            detect_molecule(prot, Some(Path::new("x.fasta"))),
            Molecule::Protein
        );
    }

    #[test]
    fn the_amino_acid_alphabet_is_what_a_protein_file_may_hold() {
        for b in b"ACDEFGHIKLMNPQRSTVWYxX*-".iter() {
            assert!(is_amino_acid(*b), "{}", *b as char);
        }
        assert!(!is_amino_acid(b'1') && !is_amino_acid(b' '));
    }

    #[test]
    fn a_protein_locus_is_rewritten_for_reading_and_back_for_writing() {
        let dir = std::env::temp_dir().join(format!("seqforge-mol-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("p.gp");
        std::fs::write(
            &p,
            "LOCUS       NP_000537        393 aa            linear   PRI 05-AUG-2023\nORIGIN\n",
        )
        .unwrap();
        let (text, prot) = genbank_text(&p).unwrap();
        assert!(prot);
        assert!(
            text.starts_with("LOCUS       NP_000537 393 bp    AA  linear  PRI  05-AUG-2023\n"),
            "{text}"
        );
        std::fs::write(
            &p,
            "LOCUS       x   10 bp    DNA     linear   UNK 01-JAN-1970\n",
        )
        .unwrap();
        assert!(!genbank_text(&p).unwrap().1);
        assert_eq!(
            protein_locus("LOCUS       x 10 bp    AA      linear\nORIGIN\n"),
            "LOCUS       x 10 aa    AA      linear\nORIGIN\n"
        );
        let _ = std::fs::remove_dir_all(dir);
    }
}
