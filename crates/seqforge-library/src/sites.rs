//! The positions to vary, the variants at each, and the text forms for picking positions.

use crate::genetic::{AMINO_ACIDS, aa_bit, aa_list, triplet};
use crate::{LibError, err};

/// What kind of library is being built.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LibraryType {
    /// A chosen list of residues at each chosen position.
    Point,
    /// A degenerate codon scheme (NNK, ...) at each chosen position.
    Saturation,
}

impl LibraryType {
    pub fn word(self) -> &'static str {
        match self {
            LibraryType::Point => "point mutation",
            LibraryType::Saturation => "site saturation",
        }
    }
}

/// How the point-mutation variants combine.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Shape {
    /// The cartesian product: every combination of every position's variants.
    Combinatorial,
    /// One change per sequence.
    SingleMutant,
}

impl Shape {
    pub fn word(self) -> &'static str {
        match self {
            Shape::Combinatorial => "combinatorial",
            Shape::SingleMutant => "single-mutant",
        }
    }
}

/// One position of the table.
#[derive(Debug, Clone, PartialEq)]
pub struct Site {
    /// Residue index, 0-based.
    pub pos: usize,
    /// The template's residue there.
    pub wt: u8,
    /// Point mutation: the residues to put there (sorted, unique).
    pub variants: Vec<u8>,
    /// Point mutation: also keep the wild type as one of the choices at this position.
    pub include_wt: bool,
    /// Saturation: this position's own scheme (`None` = the library's default).
    pub scheme: Option<String>,
    /// Antibody numbering of this residue: `(scheme, label)`, e.g. `("Kabat", "52A")`. The first
    /// one names the position in mutation strings.
    pub numbering: Vec<(String, String)>,
}

impl Site {
    pub fn point(pos: usize, wt: u8, variants: &[u8], include_wt: bool) -> Site {
        let mut v: Vec<u8> = variants.iter().map(|b| b.to_ascii_uppercase()).filter(|b| aa_bit(*b) != 0 && *b != b'*').collect();
        v.sort_unstable();
        v.dedup();
        Site { pos, wt, variants: v, include_wt, scheme: None, numbering: Vec::new() }
    }

    pub fn saturation(pos: usize, wt: u8, scheme: Option<&str>) -> Site {
        Site {
            pos,
            wt,
            variants: Vec::new(),
            include_wt: false,
            scheme: scheme.map(|s| s.trim().to_ascii_uppercase()),
            numbering: Vec::new(),
        }
    }

    /// How this position is written in a mutation: its first antibody number, else its 1-based index.
    pub fn name(&self) -> String {
        self.numbering.first().map_or_else(|| (self.pos + 1).to_string(), |(_, l)| l.clone())
    }

    /// The variants other than the wild type.
    pub fn mutants(&self) -> Vec<u8> {
        self.variants.iter().copied().filter(|&a| a != self.wt).collect()
    }

    /// The residues that may sit at this position (point mutation): the variants, plus the wild
    /// type if kept. The wild type, when it is a choice, comes first.
    pub fn choices(&self) -> Vec<u8> {
        let mut v = Vec::new();
        if self.include_wt {
            v.push(self.wt);
        }
        v.extend(self.mutants());
        v
    }
}

/// Put a site in a list, keeping the list sorted by position. Adding a position that is already
/// there replaces it.
pub fn upsert(sites: &mut Vec<Site>, site: Site) {
    match sites.binary_search_by_key(&site.pos, |s| s.pos) {
        Ok(i) => sites[i] = site,
        Err(i) => sites.insert(i, site),
    }
}

/// A named set of residues for the variant picker.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Preset {
    All20,
    NoCysMet,
    Hydrophobic,
    Charged,
    Polar,
    Aromatic,
    Small,
    NnkReachable,
    Clear,
}

impl Preset {
    pub const ALL: [Preset; 9] = [
        Preset::All20,
        Preset::NoCysMet,
        Preset::Hydrophobic,
        Preset::Charged,
        Preset::Polar,
        Preset::Aromatic,
        Preset::Small,
        Preset::NnkReachable,
        Preset::Clear,
    ];

    pub fn label(self) -> &'static str {
        match self {
            Preset::All20 => "All 20",
            Preset::NoCysMet => "All except Cys/Met",
            Preset::Hydrophobic => "Hydrophobic",
            Preset::Charged => "Charged",
            Preset::Polar => "Polar",
            Preset::Aromatic => "Aromatic",
            Preset::Small => "Small",
            Preset::NnkReachable => "NNK-reachable",
            Preset::Clear => "Clear",
        }
    }

    pub fn residues(self) -> Vec<u8> {
        match self {
            Preset::All20 => AMINO_ACIDS.to_vec(),
            Preset::NoCysMet => AMINO_ACIDS.iter().copied().filter(|a| !matches!(a, b'C' | b'M')).collect(),
            Preset::Hydrophobic => b"AVILMFWC".to_vec(),
            Preset::Charged => b"DEKRH".to_vec(),
            Preset::Polar => b"STNQYCH".to_vec(),
            Preset::Aromatic => b"FWYH".to_vec(),
            Preset::Small => b"GASTCPN".to_vec(),
            Preset::NnkReachable => aa_list(triplet("NNK").map_or(0, |t| t.residues)).into_iter().filter(|a| *a != b'*').collect(),
            Preset::Clear => Vec::new(),
        }
        .into_iter()
        .collect::<std::collections::BTreeSet<u8>>()
        .into_iter()
        .collect()
    }
}

/// The groups the variant picker lays the twenty residues out in.
pub const AA_GROUPS: &[(&str, &[u8])] = &[
    ("Hydrophobic", b"AVILMC"),
    ("Aromatic", b"FWYH"),
    ("Polar", b"STNQ"),
    ("Charged", b"DEKR"),
    ("Special", b"GP"),
];

/// A numbering of the template's residues (an antibody scheme): per residue index, its label
/// as written (`52A`, `100B`), or `None` if the scheme does not number it.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct NumberingTrack {
    pub scheme: String,
    pub labels: Vec<Option<String>>,
}

impl NumberingTrack {
    /// The residue index with this label (case-insensitive).
    pub fn index_of(&self, label: &str) -> Option<usize> {
        self.labels.iter().position(|l| l.as_deref().is_some_and(|l| l.eq_ignore_ascii_case(label.trim())))
    }
}

/// Read `30-35, 50, 97-100` (1-based residue numbers), and, where numbering tracks exist, a
/// scheme-qualified `Kabat 52a` or `Kabat 50-52a`. Returns 0-based indices, sorted and unique.
pub fn parse_positions(text: &str, n_residues: usize, tracks: &[NumberingTrack]) -> Result<Vec<usize>, LibError> {
    let mut out = Vec::new();
    for raw in text.split([',', ';', '\n']) {
        let tok = raw.trim();
        if tok.is_empty() {
            continue;
        }
        // An optional scheme name at the front.
        let (track, rest) = match tok.split_once(|c: char| c.is_whitespace() || c == ':') {
            Some((head, rest)) if head.chars().all(|c| c.is_ascii_alphabetic()) => {
                let Some(t) = tracks.iter().find(|t| t.scheme.eq_ignore_ascii_case(head)) else {
                    return err(format!("no numbering scheme called {head:?} on this record"));
                };
                (Some(t), rest.trim())
            }
            _ => (None, tok),
        };
        let resolve = |s: &str| -> Result<usize, LibError> {
            let s = s.trim();
            match track {
                Some(t) => t.index_of(s).ok_or_else(|| LibError(format!("{} has no residue numbered {s:?}", t.scheme))),
                None => {
                    let n: usize = s.parse().map_err(|_| LibError(format!("{s:?} is not a position")))?;
                    if n == 0 || n > n_residues {
                        return err(format!("position {n} is outside 1..{n_residues}"));
                    }
                    Ok(n - 1)
                }
            }
        };
        match rest.split_once('-') {
            Some((a, b)) if !a.trim().is_empty() && !b.trim().is_empty() => {
                let (a, b) = (resolve(a)?, resolve(b)?);
                if a > b {
                    return err(format!("{tok:?} runs backwards"));
                }
                out.extend(a..=b);
            }
            _ => out.push(resolve(rest)?),
        }
    }
    out.sort_unstable();
    out.dedup();
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn site_choices_and_mutants() {
        let s = Site::point(3, b'S', b"SAVA", true);
        assert_eq!(s.variants, b"ASV".to_vec());
        assert_eq!(s.mutants(), b"AV".to_vec());
        assert_eq!(s.choices(), b"SAV".to_vec());
        assert_eq!(Site::point(3, b'S', b"AV", false).choices(), b"AV".to_vec());
    }

    #[test]
    fn presets() {
        assert_eq!(Preset::All20.residues().len(), 20);
        assert_eq!(Preset::NoCysMet.residues().len(), 18);
        assert_eq!(Preset::NnkReachable.residues().len(), 20);
        assert!(Preset::Clear.residues().is_empty());
    }

    #[test]
    fn position_text() {
        assert_eq!(parse_positions("30-32, 50, 97-98", 120, &[]).unwrap(), vec![29, 30, 31, 49, 96, 97]);
        assert!(parse_positions("0", 10, &[]).is_err());
        assert!(parse_positions("11", 10, &[]).is_err());
        assert!(parse_positions("5-3", 10, &[]).is_err());
        assert!(parse_positions("x", 10, &[]).is_err());
    }

    #[test]
    fn scheme_qualified_positions() {
        let track = NumberingTrack {
            scheme: "Kabat".into(),
            labels: vec![Some("51".into()), Some("52".into()), Some("52A".into()), Some("53".into())],
        };
        assert_eq!(parse_positions("Kabat 52a", 4, std::slice::from_ref(&track)).unwrap(), vec![2]);
        assert_eq!(parse_positions("kabat 52-53", 4, std::slice::from_ref(&track)).unwrap(), vec![1, 2, 3]);
        assert!(parse_positions("IMGT 5", 4, std::slice::from_ref(&track)).is_err());
        assert!(parse_positions("Kabat 99", 4, &[track]).is_err());
    }

    #[test]
    fn upsert_keeps_order() {
        let mut v = Vec::new();
        upsert(&mut v, Site::point(5, b'A', b"G", false));
        upsert(&mut v, Site::point(2, b'A', b"G", false));
        upsert(&mut v, Site::point(5, b'A', b"V", false));
        assert_eq!(v.iter().map(|s| s.pos).collect::<Vec<_>>(), vec![2, 5]);
        assert_eq!(v[1].variants, b"V".to_vec());
    }
}
