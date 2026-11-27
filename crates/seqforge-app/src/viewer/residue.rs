//! Colors for amino-acid letters, by a chosen scheme.
//!
//! Nucleotides have four colors of their own (`theme.bases`); a protein's twenty
//! amino acids are colored by a scheme chosen in Settings → Sequence view → Protein
//! colors. A [`ResiduePalette`] is the scheme and its colors resolved to one color
//! per letter, built once per frame from the settings.

use egui::Color32;
use seqforge_session::settings::{ProteinColours, ProteinSettings, Rgb};

/// How residues are colored.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ResidueScheme {
    /// Five categories: uncharged, aromatic, polar, positive, negative.
    #[default]
    Default,
    /// The RasMol amino-acid colors (fixed).
    RasMol,
    /// One color for every residue.
    Single,
    /// Polar residues in one color, nonpolar in another.
    Polar,
    /// Hydrophobic residues in one color, hydrophilic in another.
    Hydrophobic,
    /// Charged residues in one color, uncharged in another.
    Charged,
    /// Positive, negative, and uncharged residues in three colors.
    PosNeg,
    /// A color of its own for each amino acid.
    Residue,
}

impl ResidueScheme {
    /// Parse the settings word; the older `chemistry`, `clustal` and `plain` still
    /// read (as `default`, `default`, `single`), and anything else is the default.
    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "rasmol" => Self::RasMol,
            "single" | "plain" | "none" => Self::Single,
            "polar" => Self::Polar,
            "hydrophobic" => Self::Hydrophobic,
            "charged" => Self::Charged,
            "posneg" => Self::PosNeg,
            "residue" => Self::Residue,
            _ => Self::Default,
        }
    }

    /// The word Settings stores.
    pub fn word(self) -> &'static str {
        match self {
            Self::Default => "default",
            Self::RasMol => "rasmol",
            Self::Single => "single",
            Self::Polar => "polar",
            Self::Hydrophobic => "hydrophobic",
            Self::Charged => "charged",
            Self::PosNeg => "posneg",
            Self::Residue => "residue",
        }
    }

    /// Every scheme, with the name Settings shows.
    pub const ALL: [(ResidueScheme, &'static str); 8] = [
        (ResidueScheme::Single, "Single color"),
        (ResidueScheme::Default, "Default (by category)"),
        (ResidueScheme::RasMol, "RasMol"),
        (ResidueScheme::Polar, "Polar / nonpolar"),
        (ResidueScheme::Hydrophobic, "Hydrophobic / hydrophilic"),
        (ResidueScheme::Charged, "Charged / uncharged"),
        (ResidueScheme::PosNeg, "Positive / negative"),
        (ResidueScheme::Residue, "Per residue"),
    ];
}

/// The polar residues (those that hydrogen-bond with water, charged ones included).
pub const POLAR: &[u8] = b"RNDQEHKSTYC";
/// The hydrophobic residues.
pub const HYDROPHOBIC: &[u8] = b"AVLIMFWC";
/// The charged residues (histidine counts as positive).
pub const CHARGED: &[u8] = b"KRHDE";
/// The positively charged residues.
pub const POSITIVE: &[u8] = b"KRH";
/// The negatively charged residues.
pub const NEGATIVE: &[u8] = b"DE";
/// The twenty amino acids, in the order the per-residue editor lists them.
pub const AMINO_ACIDS: &[u8] = b"ACDEFGHIKLMNPQRSTVWY";

/// Three-letter name of an amino acid (shown beside its color in Settings).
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
        _ => "",
    }
}

/// The RasMol color of an amino acid (`None` for a letter RasMol has no color for).
fn rasmol(aa: u8) -> Option<Rgb> {
    Some(match aa {
        b'D' | b'E' => [230, 10, 10],
        b'C' | b'M' => [230, 230, 0],
        b'K' | b'R' => [20, 90, 255],
        b'S' | b'T' => [250, 150, 0],
        b'F' | b'Y' => [50, 50, 170],
        b'N' | b'Q' => [0, 220, 220],
        b'G' => [235, 235, 235],
        b'L' | b'V' | b'I' => [15, 130, 15],
        b'A' => [200, 200, 200],
        b'W' => [180, 90, 180],
        b'H' => [130, 130, 210],
        b'P' => [220, 150, 130],
        _ => return None,
    })
}

/// RasMol's color for anything else (B, Z, X…).
const RASMOL_OTHER: Rgb = [190, 160, 110];

fn col(c: Rgb) -> Color32 {
    Color32::from_rgb(c[0], c[1], c[2])
}

/// The color a scheme gives residue `aa` (an upper-case letter), as `[r, g, b]`.
pub fn scheme_rgb(scheme: ResidueScheme, c: &ProteinColours, aa: u8, dark: bool) -> Rgb {
    let is = |set: &[u8]| set.contains(&aa);
    let default = |aa: u8| -> Rgb {
        match aa {
            b'A' | b'V' | b'L' | b'I' | b'M' | b'G' | b'P' => c.uncharged,
            b'F' | b'W' | b'Y' => c.aromatic,
            b'S' | b'T' | b'N' | b'Q' | b'C' => c.polar_uncharged,
            b'K' | b'R' | b'H' => c.positive,
            b'D' | b'E' => c.negative,
            _ => c.other,
        }
    };
    match scheme {
        ResidueScheme::Single => c.single_rgb(dark),
        ResidueScheme::Default => default(aa),
        ResidueScheme::RasMol => rasmol(aa).unwrap_or(RASMOL_OTHER),
        ResidueScheme::Polar => {
            if is(POLAR) {
                c.polar
            } else {
                c.nonpolar_rgb(dark)
            }
        }
        ResidueScheme::Hydrophobic => {
            if is(HYDROPHOBIC) {
                c.hydrophobic
            } else {
                c.hydrophilic_rgb(dark)
            }
        }
        ResidueScheme::Charged => {
            if is(CHARGED) {
                c.charged
            } else {
                c.neutral_rgb(dark)
            }
        }
        ResidueScheme::PosNeg => {
            if is(POSITIVE) {
                c.positive
            } else if is(NEGATIVE) {
                c.negative
            } else {
                c.neutral_rgb(dark)
            }
        }
        ResidueScheme::Residue => {
            if AMINO_ACIDS.contains(&aa) {
                c.residues
                    .get(&(aa as char).to_string())
                    .copied()
                    .unwrap_or_else(|| default(aa))
            } else {
                c.other
            }
        }
    }
}

/// A scheme resolved to one color per letter, plus the stop and gap colors.
#[derive(Debug, Clone, Default)]
pub struct ResiduePalette {
    letters: [Color32; 26],
    stop: Color32,
    gap: Color32,
}

impl ResiduePalette {
    /// Resolve the settings' scheme and colors. `stop` colors `*`; `gap` colors `-`;
    /// `dark` says which theme the unset colors suit.
    pub fn new(p: &ProteinSettings, stop: Color32, gap: Color32, dark: bool) -> Self {
        let scheme = ResidueScheme::parse(&p.colour_scheme);
        let mut letters = [Color32::TRANSPARENT; 26];
        for (i, slot) in letters.iter_mut().enumerate() {
            *slot = col(scheme_rgb(scheme, &p.colours, b'A' + i as u8, dark));
        }
        Self { letters, stop, gap }
    }

    /// The color of residue `aa` (case-insensitive; `*` is the stop color, `-` a gap).
    pub fn colour(&self, aa: u8) -> Color32 {
        match aa.to_ascii_uppercase() {
            c @ b'A'..=b'Z' => self.letters[usize::from(c - b'A')],
            b'*' => self.stop,
            _ => self.gap,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn palette(scheme: &str) -> ResiduePalette {
        palette_in(scheme, true)
    }

    fn palette_in(scheme: &str, dark: bool) -> ResiduePalette {
        let p = ProteinSettings {
            colour_scheme: scheme.into(),
            ..Default::default()
        };
        ResiduePalette::new(&p, Color32::RED, Color32::GRAY, dark)
    }

    #[test]
    fn on_a_light_theme_the_unset_colours_are_not_white() {
        for scheme in ["polar", "hydrophobic", "charged", "posneg", "single"] {
            let p = palette_in(scheme, false);
            for aa in *b"ACDEFGHIKLMNPQRSTVWY" {
                assert_ne!(p.colour(aa), Color32::WHITE, "{scheme} {}", aa as char);
            }
        }
        // A color that was chosen stays, on either theme.
        let mut s = ProteinSettings {
            colour_scheme: "charged".into(),
            ..Default::default()
        };
        s.colours.neutral = Some([1, 2, 3]);
        for dark in [true, false] {
            let p = ResiduePalette::new(&s, Color32::RED, Color32::GRAY, dark);
            assert_eq!(p.colour(b'A'), Color32::from_rgb(1, 2, 3));
        }
    }

    #[test]
    fn schemes_parse_and_round_trip_their_words() {
        for (s, _) in ResidueScheme::ALL {
            assert_eq!(ResidueScheme::parse(s.word()), s);
        }
        assert_eq!(ResidueScheme::parse("nonsense"), ResidueScheme::Default);
        assert_eq!(ResidueScheme::parse(" RASMOL "), ResidueScheme::RasMol);
        // Words from before the schemes were reworked.
        assert_eq!(ResidueScheme::parse("chemistry"), ResidueScheme::Default);
        assert_eq!(ResidueScheme::parse("plain"), ResidueScheme::Single);
    }

    #[test]
    fn the_default_scheme_has_five_categories() {
        let p = palette("default");
        let distinct: std::collections::HashSet<_> =
            b"AFSKD".iter().map(|&a| p.colour(a)).collect();
        assert_eq!(distinct.len(), 5);
        assert_eq!(p.colour(b'K'), p.colour(b'R'), "positive");
        assert_eq!(p.colour(b'D'), p.colour(b'e'), "negative, case-insensitive");
        assert_eq!(p.colour(b'*'), Color32::RED);
        assert_eq!(p.colour(b'-'), Color32::GRAY);
    }

    #[test]
    fn highlight_schemes_leave_the_rest_white() {
        let white = Color32::WHITE;
        for (scheme, hit, miss) in [
            ("polar", b'S', b'A'),
            ("hydrophobic", b'L', b'K'),
            ("charged", b'D', b'G'),
        ] {
            let p = palette(scheme);
            assert_ne!(p.colour(hit), white, "{scheme}");
            assert_eq!(p.colour(miss), white, "{scheme}");
        }
        let pn = palette("posneg");
        assert_ne!(pn.colour(b'K'), pn.colour(b'D'));
        assert_ne!(pn.colour(b'K'), Color32::WHITE);
        assert_eq!(pn.colour(b'A'), white, "uncharged");
    }

    #[test]
    fn single_colours_everything_alike_and_rasmol_is_fixed() {
        let s = palette("single");
        assert_eq!(s.colour(b'A'), s.colour(b'W'));
        let r = palette("rasmol");
        assert_eq!(r.colour(b'D'), Color32::from_rgb(230, 10, 10));
        assert_eq!(r.colour(b'D'), r.colour(b'E'));
        assert_ne!(r.colour(b'A'), r.colour(b'W'));
    }

    #[test]
    fn per_residue_takes_each_letters_own_colour() {
        let mut p = ProteinSettings {
            colour_scheme: "residue".into(),
            ..Default::default()
        };
        p.colours.residues.insert("A".into(), [1, 2, 3]);
        p.colours.residues.insert("V".into(), [4, 5, 6]);
        let pal = ResiduePalette::new(&p, Color32::RED, Color32::GRAY, true);
        assert_eq!(pal.colour(b'A'), Color32::from_rgb(1, 2, 3));
        assert_eq!(pal.colour(b'V'), Color32::from_rgb(4, 5, 6));
        assert_eq!(pal.colour(b'X'), Color32::from_rgb(150, 150, 150), "other");
    }

    #[test]
    fn the_residue_sets_are_consistent() {
        assert!(CHARGED.iter().all(|a| POLAR.contains(a)), "charged ⊂ polar");
        assert!(POLAR.iter().all(|a| !HYDROPHOBIC.contains(a) || *a == b'C'));
        assert_eq!(AMINO_ACIDS.len(), 20);
    }
}
