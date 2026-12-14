//! Restriction-site motifs: parsing what the user asks to avoid, and scanning sequences for it.

use std::ops::Range;

use seqforge_restriction::{all_enzymes, enzyme_by_name, Enzyme};

use crate::genetic::{BaseMask, iupac_mask, mask_complement};

/// One recognition sequence to avoid.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Motif {
    pub name: String,
    /// The recognition sequence as IUPAC text.
    pub text: String,
    mask: Vec<BaseMask>,
    /// The reverse complement, when it differs (a non-palindromic site is also a hit on the
    /// other strand).
    rc: Option<Vec<BaseMask>>,
}

impl Motif {
    /// From a recognition sequence in IUPAC letters.
    pub fn from_iupac(name: &str, text: &str) -> Option<Motif> {
        let t = text.trim().to_ascii_uppercase().replace('U', "T");
        if t.is_empty() {
            return None;
        }
        let mask: Vec<BaseMask> = t.bytes().map(iupac_mask).collect::<Option<_>>()?;
        let rc: Vec<BaseMask> = mask.iter().rev().map(|&m| mask_complement(m)).collect();
        Some(Motif { name: name.to_string(), text: t, rc: (rc != mask).then_some(rc), mask })
    }

    pub fn from_enzyme(e: &Enzyme) -> Motif {
        let text: String = e.recognition.iter().map(|&b| b as u8 as char).collect();
        Motif::from_iupac(e.name, &text).expect("a shipped enzyme has a valid recognition sequence")
    }

    pub fn len(&self) -> usize {
        self.mask.len()
    }

    pub fn is_empty(&self) -> bool {
        self.mask.is_empty()
    }
}

/// What the user typed and what it resolved to.
#[derive(Debug, Clone, Default)]
pub struct Resolved {
    pub motifs: Vec<Motif>,
    /// Lines that are neither an enzyme name nor an IUPAC sequence.
    pub unknown: Vec<String>,
}

/// Resolve enzyme names (`EcoRI`) and raw IUPAC recognition sequences (`GAATTC`, `GGNCC`),
/// separated by newlines, commas or spaces. A token that is an enzyme name is taken as that
/// enzyme; otherwise it must be IUPAC letters. Duplicates (by recognition sequence) are dropped.
pub fn resolve(text: &str) -> Resolved {
    let mut r = Resolved::default();
    for tok in text.split(|c: char| c.is_whitespace() || c == ',' || c == ';').filter(|t| !t.is_empty()) {
        let m = match enzyme_by_name(tok) {
            Some(e) => Some(Motif::from_enzyme(e)),
            None => Motif::from_iupac(tok, tok),
        };
        match m {
            Some(m) => add(&mut r.motifs, m),
            None => r.unknown.push(tok.to_string()),
        }
    }
    r
}

/// Add enzymes by name (the picker's output).
pub fn from_names<'a>(names: impl IntoIterator<Item = &'a str>) -> Resolved {
    let mut r = Resolved::default();
    for n in names {
        match enzyme_by_name(n) {
            Some(e) => add(&mut r.motifs, Motif::from_enzyme(e)),
            None => r.unknown.push(n.to_string()),
        }
    }
    r
}

/// The union of several resolved sets.
pub fn union(parts: &[&Resolved]) -> Resolved {
    let mut r = Resolved::default();
    for p in parts {
        for m in &p.motifs {
            add(&mut r.motifs, m.clone());
        }
        r.unknown.extend(p.unknown.iter().cloned());
    }
    r
}

fn add(v: &mut Vec<Motif>, m: Motif) {
    if !v.iter().any(|x| x.mask == m.mask) {
        v.push(m);
    }
}

/// Names of every enzyme in the database (for the picker).
pub fn enzyme_names() -> Vec<&'static str> {
    all_enzymes().iter().map(|e| e.name).collect()
}

/// The motifs to avoid.
#[derive(Debug, Clone, Default)]
pub struct MotifSet {
    pub motifs: Vec<Motif>,
}

impl MotifSet {
    pub fn new(motifs: Vec<Motif>) -> MotifSet {
        MotifSet { motifs }
    }

    pub fn is_empty(&self) -> bool {
        self.motifs.is_empty()
    }

    /// The longest recognition sequence.
    pub fn max_len(&self) -> usize {
        self.motifs.iter().map(Motif::len).max().unwrap_or(0)
    }
}

/// One occurrence.
#[derive(Debug, Clone, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Hit {
    pub motif: usize,
    /// First base, 0-based.
    pub start: usize,
    pub len: usize,
    pub reverse: bool,
}

impl Hit {
    pub fn span(&self) -> Range<usize> {
        self.start..self.start + self.len
    }

    pub fn overlaps(&self, r: &Range<usize>) -> bool {
        self.start < r.end && r.start < self.start + self.len
    }
}

fn matches_at(seq: &[u8], pat: &[BaseMask], loose: bool) -> bool {
    pat.iter().zip(seq).all(|(&p, &b)| match iupac_mask(b) {
        // `loose`: the base could be one the motif accepts; strict: every base it could be is accepted.
        Some(s) => if loose { s & p != 0 } else { s & !p == 0 },
        None => false,
    })
}

/// Every hit that starts inside `window` and lies wholly inside `seq`. A `loose` scan counts a
/// degenerate base as a hit when *some* base it stands for would be one (used to report what
/// could arise in a degenerate library); a strict scan needs every base it could be to match.
pub fn scan(seq: &[u8], set: &MotifSet, window: Range<usize>, loose: bool) -> Vec<Hit> {
    let mut out = Vec::new();
    for (mi, m) in set.motifs.iter().enumerate() {
        let l = m.len();
        if l == 0 || seq.len() < l {
            continue;
        }
        let hi = window.end.min(seq.len() - l + 1);
        for s in window.start..hi {
            if matches_at(&seq[s..s + l], &m.mask, loose) {
                out.push(Hit { motif: mi, start: s, len: l, reverse: false });
            }
            if let Some(rc) = &m.rc {
                if matches_at(&seq[s..s + l], rc, loose) {
                    out.push(Hit { motif: mi, start: s, len: l, reverse: true });
                }
            }
        }
    }
    out
}

/// Every hit in the whole sequence.
pub fn scan_all(seq: &[u8], set: &MotifSet) -> Vec<Hit> {
    scan(seq, set, 0..seq.len(), false)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn resolves_names_and_iupac() {
        let r = resolve("EcoRI\nGGNCC, foo!, ecori");
        assert_eq!(r.motifs.len(), 2); // EcoRI once, GGNCC
        assert_eq!(r.unknown, vec!["foo!".to_string()]);
        assert_eq!(r.motifs[0].text, "GAATTC");
    }

    #[test]
    fn finds_both_strands() {
        let set = MotifSet::new(resolve("BsaI").motifs); // GGTCTC, non palindromic
        let fwd = scan_all(b"AAGGTCTCAA", &set);
        assert_eq!(fwd.len(), 1);
        assert!(!fwd[0].reverse);
        let rev = scan_all(b"AAGAGACCAA", &set);
        assert_eq!(rev.len(), 1);
        assert!(rev[0].reverse);
        assert!(scan_all(b"AAGGTCTAAA", &set).is_empty());
    }

    #[test]
    fn palindromes_are_counted_once() {
        let set = MotifSet::new(resolve("EcoRI").motifs);
        assert_eq!(scan_all(b"GAATTC", &set).len(), 1);
    }

    #[test]
    fn loose_scan_sees_what_degenerate_bases_could_become() {
        let set = MotifSet::new(resolve("GAATTC").motifs);
        assert!(scan(b"GAANTC", &set, 0..1, false).is_empty());
        assert_eq!(scan(b"GAANTC", &set, 0..1, true).len(), 1);
    }

    #[test]
    fn windows_limit_where_hits_start() {
        let set = MotifSet::new(resolve("GAATTC").motifs);
        let s = b"GAATTCGAATTC";
        assert_eq!(scan(s, &set, 0..3, false).len(), 1);
        assert_eq!(scan(s, &set, 3..12, false).len(), 1);
        assert_eq!(set.max_len(), 6);
    }
}
