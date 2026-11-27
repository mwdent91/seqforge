//! The common-primers library and the detector that finds its primers on a
//! sequence.
//!
//! The sibling of [`crate::common_features`], for oligos: a flat CSV with the
//! columns `name, sequence, note` (`data/common_primers.csv`, embedded at build
//! time) of the primers people reach for again and again — T7, M13, pGEX, CMV…
//! Detection reuses the ordinary primer binding engine
//! ([`crate::find_primer_binding_sites`]), so a library primer is found exactly
//! where the same oligo would anneal if you added it by hand: seeded on its 3'
//! end, both strands, circular-aware, tolerant of a few mismatches.

use std::sync::OnceLock;

use seqforge_core::{Span, Strand};

use crate::common_features::{csv_cell, parse_csv};
use crate::primer::{AnnealSettings, find_primer_binding_sites};

/// The embedded default library.
const BUILTIN_CSV: &str = include_str!("../data/common_primers.csv");

/// Shortest oligo the library accepts (a shorter one anneals everywhere).
pub const MIN_PRIMER_LEN: usize = 10;
/// Longest oligo the library accepts (primers with a long 5' tail included).
pub const MAX_PRIMER_LEN: usize = 120;
/// Longest name, in characters.
pub const MAX_NAME_LEN: usize = 40;

/// One library primer.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CommonPrimer {
    /// What the primer is called on the sequence.
    pub name: String,
    /// Uppercase IUPAC bases, 5'→3'.
    pub sequence: String,
    /// One-sentence description (what it is for).
    pub note: String,
}

/// The shipped library. Parsed once.
pub fn builtin_primers() -> &'static [CommonPrimer] {
    static DB: OnceLock<Vec<CommonPrimer>> = OnceLock::new();
    DB.get_or_init(|| {
        let (primers, warnings) = parse_csv_primers(BUILTIN_CSV);
        debug_assert!(warnings.is_empty(), "builtin primer library: {warnings:?}");
        primers
    })
}

/// Validate and normalise a new entry: a trimmed single-spaced name, an uppercase
/// oligo of IUPAC bases (whitespace and digits are ignored), and a one-line note.
pub fn new_primer(name: &str, sequence: &str, note: &str) -> Result<CommonPrimer, String> {
    let name = name.split_whitespace().collect::<Vec<_>>().join(" ");
    if name.is_empty() {
        return Err("a primer needs a name".to_string());
    }
    if name.chars().count() > MAX_NAME_LEN {
        return Err(format!("the name is longer than {MAX_NAME_LEN} characters"));
    }
    if name.contains(',') || name.contains('"') {
        return Err("the name cannot contain commas or quotation marks".to_string());
    }
    let sequence: String = sequence
        .chars()
        .filter(|c| !c.is_whitespace() && !c.is_ascii_digit())
        .map(|c| c.to_ascii_uppercase())
        .collect();
    if let Some(bad) = sequence.chars().find(|c| {
        !matches!(
            c,
            'A' | 'C'
                | 'G'
                | 'T'
                | 'U'
                | 'R'
                | 'Y'
                | 'S'
                | 'W'
                | 'K'
                | 'M'
                | 'B'
                | 'D'
                | 'H'
                | 'V'
                | 'N'
        )
    }) {
        return Err(format!("{bad:?} is not a base"));
    }
    let sequence = sequence.replace('U', "T");
    if sequence.len() < MIN_PRIMER_LEN {
        return Err(format!(
            "a primer needs at least {MIN_PRIMER_LEN} bases (this has {})",
            sequence.len()
        ));
    }
    if sequence.len() > MAX_PRIMER_LEN {
        return Err(format!(
            "a primer can be at most {MAX_PRIMER_LEN} bases (this has {})",
            sequence.len()
        ));
    }
    Ok(CommonPrimer {
        name,
        sequence,
        note: note.split_whitespace().collect::<Vec<_>>().join(" "),
    })
}

/// Parse a library CSV. Bad rows are skipped and reported rather than failing
/// the whole file, so one hand-edit typo never hides the rest of the library.
pub fn parse_csv_primers(text: &str) -> (Vec<CommonPrimer>, Vec<String>) {
    let mut warnings = Vec::new();
    let rows = match parse_csv(text) {
        Ok(r) => r,
        Err(e) => return (Vec::new(), vec![e]),
    };
    let mut it = rows.into_iter();
    let Some(header) = it.next() else {
        return (Vec::new(), Vec::new());
    };
    let col = |name: &str| {
        header
            .iter()
            .position(|h| h.trim().eq_ignore_ascii_case(name))
    };
    let (Some(c_name), Some(c_seq)) = (col("name"), col("sequence")) else {
        return (
            Vec::new(),
            vec!["header must include name and sequence columns".to_string()],
        );
    };
    let c_note = col("note");
    let mut out: Vec<CommonPrimer> = Vec::new();
    for (i, row) in it.enumerate() {
        if row.iter().all(|c| c.trim().is_empty()) {
            continue;
        }
        let line = i + 2;
        let cell = |c: usize| row.get(c).map_or("", |s| s.as_str());
        let note = c_note.map_or("", &cell);
        match new_primer(cell(c_name), cell(c_seq), note) {
            Ok(p) => {
                if out.iter().any(|q| q.name.eq_ignore_ascii_case(&p.name)) {
                    warnings.push(format!("line {line}: duplicate name {:?}", p.name));
                } else {
                    out.push(p);
                }
            }
            Err(e) => warnings.push(format!("line {line}: {e}")),
        }
    }
    (out, warnings)
}

/// Serialise primers back to the CSV format (header included).
pub fn primers_to_csv(primers: &[CommonPrimer]) -> String {
    let mut s = String::from("name,sequence,note\n");
    for p in primers {
        s.push_str(&format!(
            "{},{},{}\n",
            csv_cell(&p.name),
            csv_cell(&p.sequence),
            csv_cell(&p.note)
        ));
    }
    s
}

/// A library primer found on a sequence.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PrimerHit {
    /// Index into the library slice that was searched.
    pub primer: usize,
    /// Where it anneals (a wrapping span across the origin of a circular molecule).
    pub span: Span,
    /// Which strand the oligo itself lies on (forward = anneals to the bottom strand
    /// and reads left to right).
    pub strand: Strand,
    /// Mismatches inside the annealing footprint.
    pub mismatches: usize,
}

/// Find every library primer on `template`. A hit needs the primer's exact 3' end
/// (`AnnealSettings::min_three_prime_match`) and at most `max_mismatches`
/// mismatches over a footprint of at least `min_anneal_len` bases; a primer whose
/// footprint is shorter than its oligo is kept (a 5' tail is normal), but not
/// below `min_footprint` bases. Hits are ordered by position, then name.
pub fn detect_primers(
    template: &[u8],
    library: &[CommonPrimer],
    circular: bool,
    max_mismatches: usize,
    min_footprint: usize,
) -> Vec<PrimerHit> {
    let settings = AnnealSettings {
        max_mismatches,
        ..AnnealSettings::default()
    };
    let mut hits = Vec::new();
    for (i, p) in library.iter().enumerate() {
        for b in find_primer_binding_sites(&p.sequence, template, circular, settings) {
            if b.three_prime_match && b.span.len >= min_footprint.min(p.sequence.len()) {
                hits.push(PrimerHit {
                    primer: i,
                    span: b.span,
                    strand: b.strand,
                    mismatches: b.mismatches,
                });
            }
        }
    }
    hits.sort_by(|a, b| {
        a.span
            .start
            .cmp(&b.span.start)
            .then_with(|| library[a.primer].name.cmp(&library[b.primer].name))
    });
    hits
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shipped_library_parses_cleanly_and_has_the_classics() {
        let (all, warnings) = parse_csv_primers(BUILTIN_CSV);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert!(all.len() >= 20);
        for name in [
            "T7",
            "T3",
            "SP6",
            "M13 fwd -20",
            "M13 rev",
            "CMV fwd",
            "BGH rev",
        ] {
            assert!(
                builtin_primers().iter().any(|p| p.name == name),
                "{name} missing"
            );
        }
    }

    #[test]
    fn new_primers_are_normalised_and_bad_ones_refused() {
        let p = new_primer("  My   primer ", "gat tac agg 12 cat", " a  note ").unwrap();
        assert_eq!(p.name, "My primer");
        assert_eq!(p.sequence, "GATTACAGGCAT");
        assert_eq!(p.note, "a note");
        assert!(new_primer("", "GATTACAGGCAT", "").is_err());
        assert!(new_primer("x", "GATTACA", "").is_err(), "too short");
        assert!(new_primer("x", "GATTACAGGCQT", "").is_err(), "not a base");
        assert!(new_primer("a,b", "GATTACAGGCAT", "").is_err());
        assert_eq!(
            new_primer("rna", "AUGGCAUGCAUG", "").unwrap().sequence,
            "ATGGCATGCATG"
        );
    }

    #[test]
    fn csv_round_trips_including_commas_in_notes() {
        let p = new_primer("Lab 1", "GATTACAGGCATGC", "with, a comma").unwrap();
        let (back, w) = parse_csv_primers(&primers_to_csv(std::slice::from_ref(&p)));
        assert!(w.is_empty(), "{w:?}");
        assert_eq!(back, vec![p]);
    }

    #[test]
    fn a_library_primer_is_found_on_either_strand() {
        let t7 = builtin_primers().iter().find(|p| p.name == "T7").unwrap();
        let rc: String = t7
            .sequence
            .bytes()
            .rev()
            .map(|b| match b {
                b'A' => 'T',
                b'C' => 'G',
                b'G' => 'C',
                _ => 'A',
            })
            .collect();
        let filler = "GACGTCAGTACGATCGGATTCAAGCTTGCAGTCCGA";
        let fwd = format!("{filler}{}{filler}", t7.sequence);
        let rev = format!("{filler}{rc}{filler}");
        let lib = std::slice::from_ref(t7);
        let f = detect_primers(fwd.as_bytes(), lib, false, 0, 14);
        assert_eq!(f.len(), 1);
        assert_eq!((f[0].span.start, f[0].span.len), (filler.len(), 20));
        assert_eq!(f[0].strand, Strand::Forward);
        let r = detect_primers(rev.as_bytes(), lib, false, 0, 14);
        assert_eq!(r.len(), 1);
        assert_eq!(r[0].strand, Strand::Reverse);
        // Nothing to find on unrelated sequence.
        assert!(detect_primers(filler.as_bytes(), lib, false, 0, 14).is_empty());
    }
}
