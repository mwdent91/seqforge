//! IUPAC base validation — shared by the GUI's silent typing filter and the
//! strict CLI/agent parser, so both surfaces accept exactly the same alphabet.
//!
//! Validation is the *command* layer's job, so a malformed CLI/agent insert is
//! rejected with a clear error rather than silently corrupting a buffer; the
//! GUI keystroke path pre-filters before it ever reaches a command.

/// IUPAC nucleotide alphabet (DNA + ambiguity codes). Shared by the silent
/// GUI filter and the strict CLI/agent parser.
pub const IUPAC: &[u8] = b"ACGTURYSWKMBDHVN";

/// Keep only IUPAC codes, upper-cased; drop everything else (whitespace, junk).
/// Used for typed bases and plain-text OS paste.
pub fn filter_bases(s: &str) -> String {
    s.chars()
        .filter_map(|c| {
            let u = c.to_ascii_uppercase();
            (u.is_ascii() && IUPAC.contains(&(u as u8))).then_some(u)
        })
        .collect()
}

/// Uppercase, strip ASCII whitespace, validate IUPAC. Returns the clean bytes
/// or an error naming the first offending character (CLI/agent path).
pub fn parse_bases(s: &str) -> Result<Vec<u8>, seqforge_core::DispatchError> {
    let mut out = Vec::with_capacity(s.len());
    for ch in s.chars() {
        if ch.is_ascii_whitespace() {
            continue;
        }
        let up = ch.to_ascii_uppercase();
        if up.is_ascii() && IUPAC.contains(&(up as u8)) {
            out.push(up as u8);
        } else {
            return Err(seqforge_core::DispatchError::InvalidInput(format!(
                "`{ch}` is not an IUPAC nucleotide code"
            )));
        }
    }
    Ok(out)
}

/// Keep only amino-acid letters (and `*`, `-`), upper-cased; drop everything else.
pub fn filter_residues(s: &str) -> String {
    s.chars()
        .filter_map(|c| {
            let u = c.to_ascii_uppercase();
            (u.is_ascii() && seqforge_bio::is_amino_acid(u as u8)).then_some(u)
        })
        .collect()
}

/// Uppercase, strip whitespace, validate amino-acid letters (CLI/agent path).
pub fn parse_residues(s: &str) -> Result<Vec<u8>, seqforge_core::DispatchError> {
    let mut out = Vec::with_capacity(s.len());
    for ch in s.chars() {
        if ch.is_ascii_whitespace() {
            continue;
        }
        let up = ch.to_ascii_uppercase();
        if up.is_ascii() && seqforge_bio::is_amino_acid(up as u8) {
            out.push(up as u8);
        } else {
            return Err(seqforge_core::DispatchError::InvalidInput(format!(
                "`{ch}` is not an amino-acid code"
            )));
        }
    }
    Ok(out)
}

/// [`filter_bases`] or [`filter_residues`], by what the document is.
pub fn filter_sequence(molecule: seqforge_core::Molecule, s: &str) -> String {
    if molecule.is_protein() {
        filter_residues(s)
    } else {
        filter_bases(s)
    }
}

/// [`parse_bases`] or [`parse_residues`], by what the document is.
pub fn parse_sequence(
    molecule: seqforge_core::Molecule,
    s: &str,
) -> Result<Vec<u8>, seqforge_core::DispatchError> {
    if molecule.is_protein() {
        parse_residues(s)
    } else {
        parse_bases(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_bases_rejects_non_iupac() {
        assert!(parse_bases("ATGC").is_ok());
        assert!(parse_bases("AT X").is_err());
    }

    #[test]
    fn residues_are_filtered_and_parsed_by_the_protein_alphabet() {
        use seqforge_core::Molecule;
        assert_eq!(filter_residues("mkt a*y-1 2"), "MKTA*Y-");
        assert!(parse_residues("MKTAYIAK").is_ok());
        assert!(parse_residues("MK1").is_err());
        // The document decides which alphabet applies.
        assert_eq!(parse_sequence(Molecule::Protein, "MKL").unwrap(), b"MKL");
        assert!(
            parse_sequence(Molecule::Dna, "MKL").is_err(),
            "L is not a base"
        );
        assert_eq!(filter_sequence(Molecule::Dna, "acgt MKL"), "ACGTMK");
    }

    #[test]
    fn filter_bases_drops_junk_and_upcases() {
        assert_eq!(filter_bases("atgc"), "ATGC");
        assert_eq!(filter_bases("AT-GC 1"), "ATGC");
    }
}
