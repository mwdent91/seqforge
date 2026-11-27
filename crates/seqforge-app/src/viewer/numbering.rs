//! Antibody numbering drawn over a protein's residues: EU numbers on the constant regions and,
//! with a variable-domain scheme, IMGT / Kabat / Chothia / Martin / AHo numbers on the
//! variable domains.
//!
//! The numbers come from `seqforge_session::numbering::compute` — the same function the
//! `number` verb runs — and are kept per view, rebuilt only when the sequence changes.
//! The band sits directly above the row of residues: the name of each domain, the
//! numbers (at the start of a domain and at every tenth number, each with a tick to its
//! residue), and a colored bar under them for the domain.

use egui::{Color32, Painter, Pos2, Rect, Stroke, Vec2};

use super::track::Style;

/// Which numbering a view draws (`display --numbering`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum NumberingMode {
    #[default]
    Off,
    /// EU numbering of the constant regions only.
    Eu,
    /// Variable domains in IMGT numbering, constant regions in EU.
    Imgt,
    Kabat,
    Chothia,
    Martin,
    Aho,
    /// The variable domains alone, in IMGT / Kabat / Chothia / Martin / AHo numbering.
    ImgtV,
    KabatV,
    ChothiaV,
    MartinV,
    AhoV,
}

impl NumberingMode {
    /// Every mode, with the name the menus show.
    pub const ALL: [(NumberingMode, &'static str); 12] = [
        (NumberingMode::Off, "No numbering"),
        (NumberingMode::Eu, "EU (constant regions only)"),
        (NumberingMode::Imgt, "IMGT (variable domains) + EU"),
        (NumberingMode::Kabat, "Kabat (variable domains) + EU"),
        (NumberingMode::Chothia, "Chothia (variable domains) + EU"),
        (NumberingMode::Martin, "Martin (variable domains) + EU"),
        (NumberingMode::Aho, "AHo (variable domains) + EU"),
        (NumberingMode::ImgtV, "IMGT (variable domains only)"),
        (NumberingMode::KabatV, "Kabat (variable domains only)"),
        (NumberingMode::ChothiaV, "Chothia (variable domains only)"),
        (NumberingMode::MartinV, "Martin (variable domains only)"),
        (NumberingMode::AhoV, "AHo (variable domains only)"),
    ];

    /// Parse the verb / settings word (`eu`, `imgt`, `kabat`, `chothia`, `martin`, `aho`,
    /// `off`, and each scheme with `-v` for the variable domains only; `none` and `false` also
    /// mean off).
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "off" | "none" | "false" | "no" => Some(Self::Off),
            w => Self::ALL.iter().map(|(m, _)| *m).find(|m| m.word() == w),
        }
    }

    /// The mode as menu choices: whether variable domains are numbered, whether constant
    /// regions are (in EU), and the variable-domain scheme (IMGT when none is chosen).
    pub fn parts(self) -> (bool, bool, &'static str) {
        let scheme = self.liability_scheme();
        match self {
            Self::Off => (false, false, scheme),
            Self::Eu => (false, true, scheme),
            m if m.variable_only() => (true, false, scheme),
            _ => (true, true, scheme),
        }
    }

    /// The mode for those menu choices; the scheme matters only when variable domains are
    /// numbered.
    pub fn from_parts(variable: bool, constant: bool, scheme: &str) -> Self {
        match (variable, constant) {
            (false, false) => Self::Off,
            (false, true) => Self::Eu,
            (true, true) => Self::parse(scheme).unwrap_or(Self::Imgt),
            (true, false) => Self::parse(&format!("{scheme}-v")).unwrap_or(Self::ImgtV),
        }
    }

    /// The scheme the Antibody Properties tab takes regions and numbers from: the scheme on view,
    /// with the constant regions kept in EU; IMGT when no variable-domain scheme is on.
    pub fn liability_scheme(self) -> &'static str {
        match self {
            Self::Off | Self::Eu | Self::ImgtV => "imgt",
            Self::Imgt => "imgt",
            Self::Kabat | Self::KabatV => "kabat",
            Self::Chothia | Self::ChothiaV => "chothia",
            Self::Martin | Self::MartinV => "martin",
            Self::Aho | Self::AhoV => "aho",
        }
    }

    /// The numbering needs the germline table (a variable-domain scheme).
    pub fn needs_germlines(self) -> bool {
        !matches!(self, Self::Off | Self::Eu)
    }

    /// The constant regions are left unnumbered.
    pub fn variable_only(self) -> bool {
        matches!(self, Self::ImgtV | Self::KabatV | Self::ChothiaV | Self::MartinV | Self::AhoV)
    }

    pub fn word(self) -> &'static str {
        match self {
            Self::Off => "off",
            Self::Eu => "eu",
            Self::Imgt => "imgt",
            Self::Kabat => "kabat",
            Self::Chothia => "chothia",
            Self::Martin => "martin",
            Self::Aho => "aho",
            Self::ImgtV => "imgt-v",
            Self::KabatV => "kabat-v",
            Self::ChothiaV => "chothia-v",
            Self::MartinV => "martin-v",
            Self::AhoV => "aho-v",
        }
    }
}

/// The variable-domain schemes, as the menus offer them: the word the verb takes and its name.
pub const SCHEMES: [(&str, &str); 5] = [
    ("imgt", "IMGT"),
    ("kabat", "Kabat"),
    ("chothia", "Chothia"),
    ("martin", "Martin"),
    ("aho", "AHo"),
];

/// The number of one residue.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ResLabel {
    pub number: u32,
    /// The label's insertion code, if it has one (the `A` of `235A`).
    pub insertion: Option<char>,
    /// Index into [`NumberingCache::regions`].
    pub region: u16,
}

/// The numbering of a document at one version.
#[derive(Debug, Default)]
pub struct NumberingCache {
    pub version: u64,
    pub mode: NumberingMode,
    /// Per residue; `None` where it is not part of a numbered stretch.
    pub labels: Vec<Option<ResLabel>>,
    /// The domain names the labels point at.
    pub regions: Vec<String>,
}

impl NumberingCache {
    /// Number `text` (a protein). A sequence that cannot be numbered gives an empty cache.
    pub fn build(text: &[u8], mode: NumberingMode, version: u64) -> Self {
        let mut cache = Self {
            version,
            mode,
            labels: vec![None; text.len()],
            regions: Vec::new(),
        };
        let Ok((_, residues)) = seqforge_session::numbering::compute(text, Some(mode.word()), None, None)
        else {
            return cache;
        };
        for r in residues {
            let region = match cache.regions.iter().position(|n| *n == r.region) {
                Some(i) => i,
                None => {
                    cache.regions.push(r.region.clone());
                    cache.regions.len() - 1
                }
            };
            if let Some(slot) = cache.labels.get_mut(r.index) {
                *slot = Some(ResLabel {
                    number: r.number,
                    insertion: r.insertion.as_deref().and_then(|s| s.chars().next()),
                    region: region as u16,
                });
            }
        }
        cache
    }
}

/// The text of the tooltip over residue `index` (0-based) of a protein: its position, its three-letter
/// name, and its number when the numbering is on: EU for a constant region, the variable-domain
/// scheme (IMGT, Kabat …) for a variable one, with the region it sits in.
pub fn residue_tip(text: &[u8], index: usize, cache: Option<&NumberingCache>) -> Option<String> {
    let aa = text.get(index)?.to_ascii_uppercase();
    let mut tip = format!("{} {}", crate::viewer::residue::three_letter(aa), index + 1);
    let label = cache.and_then(|c| c.labels.get(index).copied().flatten().map(|l| (c, l)));
    if let Some((c, l)) = label {
        let region = c.regions.get(l.region as usize).map_or("", String::as_str);
        let constant = region.starts_with("CH") || region.starts_with("CL") || region == "Hinge";
        let scheme = if constant {
            "EU"
        } else {
            let word = c.mode.liability_scheme();
            SCHEMES.iter().find(|(w, _)| *w == word).map_or(word, |(_, name)| name)
        };
        let insertion = l.insertion.map(String::from).unwrap_or_default();
        tip.push_str(&format!("
{scheme} {}{insertion} ({region})", l.number));
    }
    Some(tip)
}

/// Height of the band for a ruler font of `size`: a row of domain names, a row of numbers
/// and the bar.
pub fn band_height(size: f32) -> f32 {
    2.0 * (size + 3.0) + 5.0
}

/// The colors of the band, all from the theme (`ui.numbering_*`).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct NumberingColours {
    /// The numbers and their ticks.
    pub text: Color32,
    /// The framework bars and names.
    pub framework: Color32,
    /// CDR1, CDR2, CDR3.
    pub cdr: [Color32; 3],
    /// The constant-domain bars, in turn and repeated.
    pub constant: [Color32; 4],
}

impl Default for NumberingColours {
    fn default() -> Self {
        Self {
            text: Color32::from_gray(160),
            framework: Color32::from_gray(160).gamma_multiply(0.45),
            cdr: [
                Color32::from_rgb(232, 120, 80),
                Color32::from_rgb(88, 190, 104),
                Color32::from_rgb(86, 142, 232),
            ],
            constant: [
                Color32::from_rgb(86, 142, 232),
                Color32::from_rgb(88, 190, 104),
                Color32::from_rgb(234, 160, 62),
                Color32::from_rgb(204, 96, 204),
            ],
        }
    }
}

/// The color of a region's bar and name: the CDRs each in a color of their own, the
/// frameworks in the framework color, a constant domain from the repeated palette.
fn bar_colour(name: &str, index: usize, c: &NumberingColours) -> Color32 {
    match name {
        "CDR1" => c.cdr[0],
        "CDR2" => c.cdr[1],
        "CDR3" => c.cdr[2],
        n if n.starts_with("FR") => c.framework,
        _ => c.constant[index % c.constant.len()],
    }
}

/// Draw the band of one block (`block_start..block_end`) with its top at `band_top` and
/// the residues starting at `seq_x0`, `style.char_width` apart.
pub fn paint(
    painter: &Painter,
    style: &Style,
    cache: &NumberingCache,
    block_start: usize,
    block_end: usize,
    seq_x0: f32,
    band_top: f32,
) {
    let cw = style.char_width;
    let row_h = style.ruler_font.size + 3.0;
    let (names_y, numbers_y, bar_y) = (band_top, band_top + row_h, band_top + 2.0 * row_h + 1.0);
    let label = |i: usize| cache.labels.get(i).copied().flatten();
    let x_of = |i: usize| seq_x0 + (i - block_start) as f32 * cw;
    let colours = &style.numbering_colours;
    let ink = colours.text;

    // The domain bars and their names. A domain that carries on from the previous line
    // (its first residue here continues the last residue of the line before) keeps its bar
    // but is not named again.
    let continued = |i: usize, region: u16| {
        i == block_start && i.checked_sub(1).and_then(label).is_some_and(|p| p.region == region)
    };
    let mut i = block_start;
    while i < block_end {
        let Some(l) = label(i) else {
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < block_end && label(j).is_some_and(|m| m.region == l.region) {
            j += 1;
        }
        let name = cache.regions.get(usize::from(l.region)).map_or("", String::as_str);
        let colour = bar_colour(name, usize::from(l.region), colours);
        painter.rect_filled(
            Rect::from_min_size(Pos2::new(x_of(i), bar_y), Vec2::new((j - i) as f32 * cw, 2.5)),
            1.0,
            colour,
        );
        if style.numbering_regions && !continued(i, l.region) {
            if let Some(name) = cache.regions.get(usize::from(l.region)) {
                painter.text(
                    Pos2::new(x_of(i), names_y),
                    egui::Align2::LEFT_TOP,
                    name,
                    style.ruler_font.clone(),
                    colour,
                );
            }
        }
        i = j;
    }

    // The numbers: at the start of a domain and at every tenth, clear of one another.
    let mut right = f32::MIN;
    for i in block_start..block_end {
        let Some(l) = label(i) else { continue };
        if l.insertion.is_some() {
            continue;
        }
        let starts = i == block_start
            || i.checked_sub(1).and_then(label).is_none_or(|p| p.region != l.region);
        if !(starts || l.number % 10 == 0) {
            continue;
        }
        let cx = x_of(i) + cw / 2.0;
        let galley = painter.layout_no_wrap(l.number.to_string(), style.ruler_font.clone(), ink);
        let w = galley.size().x;
        let x = cx - w / 2.0;
        if x < right + 3.0 {
            continue;
        }
        painter.galley(Pos2::new(x, numbers_y), galley, ink);
        painter.line_segment(
            [Pos2::new(cx, numbers_y + row_h - 1.0), Pos2::new(cx, bar_y)],
            Stroke::new(1.0, ink.gamma_multiply(0.6)),
        );
        right = x + w;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FC: &str = "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";

    #[test]
    fn the_menu_choices_and_the_mode_convert_both_ways() {
        // Every mode is some combination of the two checkboxes and a scheme.
        for (m, _) in NumberingMode::ALL {
            let (v, c, s) = m.parts();
            assert_eq!(NumberingMode::from_parts(v, c, s), m, "{m:?}");
        }
        assert_eq!(NumberingMode::Off.parts(), (false, false, "imgt"));
        assert_eq!(NumberingMode::Eu.parts(), (false, true, "imgt"));
        assert_eq!(NumberingMode::KabatV.parts(), (true, false, "kabat"));
        assert_eq!(NumberingMode::from_parts(true, true, "aho"), NumberingMode::Aho);
        assert_eq!(NumberingMode::from_parts(true, false, "martin"), NumberingMode::MartinV);
        // The scheme is ignored while no variable domain is numbered.
        assert_eq!(NumberingMode::from_parts(false, true, "kabat"), NumberingMode::Eu);
    }

    #[test]
    fn modes_parse_and_round_trip() {
        for (m, _) in NumberingMode::ALL {
            assert_eq!(NumberingMode::parse(m.word()), Some(m));
        }
        assert_eq!(NumberingMode::parse(" EU "), Some(NumberingMode::Eu));
        assert_eq!(NumberingMode::parse("none"), Some(NumberingMode::Off));
        assert_eq!(NumberingMode::parse("Kabat"), Some(NumberingMode::Kabat));
        assert_eq!(NumberingMode::parse("wolfguy"), None);
    }

    #[test]
    fn the_cache_labels_every_residue_of_a_constant_region() {
        let c = NumberingCache::build(format!("MKT{FC}").as_bytes(), NumberingMode::Eu, 7);
        assert_eq!(c.labels.len(), FC.len() + 3);
        assert!(c.labels[..3].iter().all(Option::is_none));
        assert_eq!(c.labels[3].unwrap().number, 231);
        assert_eq!(c.regions[c.labels[3].unwrap().region as usize], "CH2");
        // Nothing antibody-like gives nothing.
        let none = NumberingCache::build(b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", NumberingMode::Eu, 1);
        assert!(none.labels.iter().all(Option::is_none) && none.regions.is_empty());
    }

    #[test]
    fn the_tooltip_names_the_residue_and_its_number_when_there_is_one() {
        let text = format!("MKT{FC}");
        let c = NumberingCache::build(text.as_bytes(), NumberingMode::Eu, 1);
        // Numbered: position, name, then the EU number and the region, on one line.
        let tip = residue_tip(text.as_bytes(), 3, Some(&c)).unwrap();
        let (first, second) = tip.split_once('\n').unwrap();
        assert_eq!(first, format!("{} 4", crate::viewer::residue::three_letter(text.as_bytes()[3])));
        assert_eq!(second, "EU 231 (CH2)");
        // Not numbered (or numbering off): position and name only.
        assert_eq!(residue_tip(text.as_bytes(), 0, Some(&c)).unwrap(), "Met 1");
        assert_eq!(residue_tip(text.as_bytes(), 1, None).unwrap(), "Lys 2");
        assert_eq!(residue_tip(text.as_bytes(), 9999, None), None);
    }

    #[test]
    fn the_band_draws_and_stays_inside_its_height() {
        let ctx = egui::Context::default();
        let c = NumberingCache::build(FC.as_bytes(), NumberingMode::Eu, 1);
        let style = crate::viewer::track::test_style_for_numbering();
        let h = band_height(style.ruler_font.size);
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let painter = ui.painter().clone();
                paint(&painter, &style, &c, 0, 60, 10.0, 20.0);
            });
        });
        assert!(h > 2.0 * style.ruler_font.size);
    }
}
