//! Theme palette: pure color data, swappable per file.
//!
//! Colors parse from `#RRGGBB` or `#RRGGBBAA` hex strings into
//! [`egui::Color32`]. Any palette section can be omitted; missing keys
//! use the built-in defaults from the corresponding `Default` impl.
//!
//! [`Theme::default()`] is the canonical source of truth for the dark
//! palette — it parses `defaults/default-dark.toml` once via
//! [`std::sync::LazyLock`] so the embedded TOML and the runtime defaults
//! can never diverge.

use std::collections::BTreeMap;
use std::sync::LazyLock;

use std::sync::Arc;

use egui::Color32;
use seqforge_session::feature_kinds::KindTable;
use seqforge_session::settings::ViewSettings;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

use super::defaults::DEFAULT_DARK;

static DEFAULT_DARK_THEME: LazyLock<Theme> = LazyLock::new(|| {
    toml::from_str(DEFAULT_DARK).expect("embedded default-dark.toml is valid TOML")
});

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Theme {
    #[serde(default)]
    pub bases: BaseColors,
    #[serde(default)]
    pub ui: UiColors,
    /// Legacy. Feature colors now come from the feature-kinds table
    /// (`feature_kinds.csv`); entries here are read for compatibility and
    /// ignored.
    #[serde(default, skip_serializing)]
    #[allow(dead_code)]
    pub features: BTreeMap<String, HexColor>,
    #[serde(default)]
    pub strand: StrandColors,
    #[serde(default)]
    pub minimap: MinimapColors,
    #[serde(default)]
    pub translation: TranslationColors,
    #[serde(default)]
    pub diff: DiffColors,
    /// The peptide editor's picture.
    #[serde(default)]
    pub peptide: PeptideColors,
    /// The application's own chrome (panels, dialogs, fields, buttons, text).
    #[serde(default)]
    pub interface: InterfaceColors,
    /// The look-and-feel settings this theme carries (`[view.*]`: text sizes,
    /// spacing, sequence view, map). When present they replace the corresponding
    /// settings while the theme is active; a theme without them leaves the
    /// settings as they are.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub view: Option<ViewSettings>,
    /// The feature-kinds table: the one source of feature colors, names and
    /// what translates. Not part of a theme file — `Config` loads
    /// `feature_kinds.csv` and attaches it.
    #[serde(skip)]
    pub kinds: Arc<KindTable>,
}

impl Default for Theme {
    fn default() -> Self {
        DEFAULT_DARK_THEME.clone()
    }
}

/// Built-in theme names, in picker order.
pub use seqforge_session::config::BUILTIN_THEMES;

impl Theme {
    /// The shipped palette for `name`, ignoring any user file. Unknown names fall
    /// back to the dark default.
    pub fn builtin(name: &str) -> Theme {
        let body = match name {
            "default-light" => super::defaults::DEFAULT_LIGHT,
            _ => DEFAULT_DARK,
        };
        toml::from_str(body).expect("embedded theme is valid TOML")
    }

    /// Canonical TOML text of this theme, used both to save it and to compare two
    /// themes for equality (the color types aren't `PartialEq`).
    pub fn to_toml(&self) -> String {
        toml::to_string_pretty(self).unwrap_or_default()
    }
}

impl Theme {
    /// Color of enzyme-name text over the sequence (falls back to `cut_site`).
    pub fn cut_label_color(&self) -> Color32 {
        self.ui.cut_label.unwrap_or(self.ui.cut_site).0
    }

    /// Color of the hovered-site overlay — cut lines + arrows (falls back to
    /// `cut_site`).
    pub fn cut_hover_color(&self) -> Color32 {
        self.ui.cut_hover.unwrap_or(self.ui.cut_site).0
    }

    /// Whether this is a light theme (dark ink on a pale ground), judged by the
    /// luminance of its sequence letters.
    pub fn is_light(&self) -> bool {
        let ink = self.bases.top.unwrap_or(self.bases.a);
        relative_luminance(ink.0) < 0.4
    }

    /// The default color for a feature of GenBank type `raw_kind`: its row in the
    /// feature-kinds table (the light or dark variant to suit the theme), or the
    /// fallback kind's color if the table does not list it.
    pub fn feature_color_for_raw(&self, raw_kind: &str) -> Color32 {
        let [r, g, b] = self.kinds.rgb(raw_kind, self.is_light());
        Color32::from_rgb(r, g, b)
    }

    /// The color a feature is drawn with: its own custom color
    /// (`ApEinfo_fwdcolor`) if set, else the default for its kind.
    pub fn feature_swatch(&self, feat: &seqforge_core::Feature) -> Color32 {
        match feat.custom_color() {
            Some([r, g, b]) => Color32::from_rgb(r, g, b),
            None => self.feature_color_for_raw(&feat.raw_kind),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct BaseColors {
    #[serde(rename = "A")]
    pub a: HexColor,
    #[serde(rename = "T")]
    pub t: HexColor,
    #[serde(rename = "G")]
    pub g: HexColor,
    #[serde(rename = "C")]
    pub c: HexColor,
    /// Catch-all for ambiguous / non-ACGT bases.
    pub other: HexColor,
    /// One color for **every** letter on the top (5'→3') strand, replacing the
    /// per-base colors above. `None` = color each base by `A`/`T`/`G`/`C`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub top: Option<HexColor>,
    /// As `top`, for the bottom (3'→5', complementary) strand.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub bottom: Option<HexColor>,
    /// Opacity of the bottom strand's letters, `0.1..=1.0`. The bottom strand is
    /// drawn dimmer than the top so the two read as primary and complement.
    pub bottom_opacity: f32,
}

impl Default for BaseColors {
    fn default() -> Self {
        // Mirrors default-dark.toml [bases] (mono ink; other dimmer).
        Self {
            a: HexColor(Color32::from_rgb(0xE8, 0xE8, 0xE8)),
            t: HexColor(Color32::from_rgb(0xE8, 0xE8, 0xE8)),
            g: HexColor(Color32::from_rgb(0xE8, 0xE8, 0xE8)),
            c: HexColor(Color32::from_rgb(0xE8, 0xE8, 0xE8)),
            other: HexColor(Color32::from_rgb(0x8A, 0x8A, 0x8A)),
            top: None,
            bottom: None,
            bottom_opacity: 0.65,
        }
    }
}

/// Pick whichever of `light` / `dark` gives the higher WCAG contrast
/// ratio against `bg`. The ratio is `(L_lighter + 0.05) /
/// (L_darker + 0.05)` where `L` is the relative luminance computed
/// from sRGB-linearised RGB components. This is the canonical method
/// from WCAG 2.x for "should this text be light or dark?" and handles
/// mid-tone swatches correctly without a hand-tuned threshold.
pub fn pick_contrast(bg: Color32, light: Color32, dark: Color32) -> Color32 {
    let l_bg = relative_luminance(bg);
    if contrast_ratio(l_bg, relative_luminance(dark))
        >= contrast_ratio(l_bg, relative_luminance(light))
    {
        dark
    } else {
        light
    }
}

fn relative_luminance(c: Color32) -> f32 {
    seqforge_session::config::relative_luminance([c.r(), c.g(), c.b()])
}

fn contrast_ratio(l1: f32, l2: f32) -> f32 {
    let (lo, hi) = if l1 < l2 { (l1, l2) } else { (l2, l1) };
    (hi + 0.05) / (lo + 0.05)
}

pub use seqforge_session::config::BaseScheme;

/// Applying a [`BaseScheme`] to the app's color types. The scheme itself — its
/// names and RGB tables — is shared with the command line
/// (`seqforge config-scheme`); only the `HexColor` plumbing is app-side.
pub trait BaseSchemeExt: Sized {
    /// Set `bases`' A/T/G/C to this scheme. `builtin` is the theme's shipped
    /// letters (used by `Monochrome` and to tell light from dark). The `other`
    /// color and the strand overrides are left alone.
    fn apply(self, bases: &mut BaseColors, builtin: &BaseColors);

    /// Which scheme `bases` currently matches exactly, if any.
    fn detect(bases: &BaseColors, builtin: &BaseColors) -> Option<Self>;
}

impl BaseSchemeExt for BaseScheme {
    fn apply(self, bases: &mut BaseColors, builtin: &BaseColors) {
        let dark = relative_luminance(builtin.a.0) > 0.5;
        let [a, t, g, c] = match self.rgb(dark) {
            Some(cols) => cols.map(|[r, g, b]| Color32::from_rgb(r, g, b)),
            None => [builtin.a.0, builtin.t.0, builtin.g.0, builtin.c.0],
        };
        bases.a = HexColor(a);
        bases.t = HexColor(t);
        bases.g = HexColor(g);
        bases.c = HexColor(c);
    }

    fn detect(bases: &BaseColors, builtin: &BaseColors) -> Option<Self> {
        Self::ALL.into_iter().find(|s| {
            let mut probe = bases.clone();
            s.apply(&mut probe, builtin);
            (probe.a.0, probe.t.0, probe.g.0, probe.c.0)
                == (bases.a.0, bases.t.0, bases.g.0, bases.c.0)
        })
    }
}

impl BaseColors {
    pub fn for_base(&self, base: u8) -> Color32 {
        match base.to_ascii_uppercase() {
            b'A' => self.a.0,
            b'T' => self.t.0,
            b'G' => self.g.0,
            b'C' => self.c.0,
            _ => self.other.0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct UiColors {
    pub selection: HexColor,
    pub cursor: HexColor,
    /// The resting cut-site leader line above the sequence (and the fallback for
    /// the two cut-site colors below).
    pub cut_site: HexColor,
    /// Enzyme-name text over the sequence. `None` = follow `cut_site`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cut_label: Option<HexColor>,
    /// The overlay drawn when a site is hovered: the cut lines through both
    /// strands and their arrowheads. `None` = follow `cut_site`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub cut_hover: Option<HexColor>,
    /// Background of the sequence panel (the text view). `None` = the standard
    /// panel color.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub sequence_bg: Option<HexColor>,
    /// The rail between the two strands: the spine and its position ticks.
    /// `None` = the sequence ink, dimmed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub strand_rail: Option<HexColor>,
    /// The `5'` / `3'` designators at the start of the sequence. `None` = the
    /// sequence ink, dimmed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub strand_label: Option<HexColor>,
    /// Feature label color used on *dark* feature swatches.
    pub label_text: HexColor,
    /// Feature label color used on *light* feature swatches. The
    /// viewer picks between `label_text` and `label_text_alt` per
    /// feature based on the swatch's relative luminance.
    pub label_text_alt: HexColor,
    /// Ruler tick label color (a single base color, the viewer applies
    /// its own gamma-multiply for the dim look).
    pub ruler_text: HexColor,
    /// The antibody-numbering band over a protein. The numbers and their ticks;
    /// `None` = `ruler_text`.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub numbering_text: Option<HexColor>,
    /// Framework bars and names (FR1-FR4); `None` = `ruler_text`, faded.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub numbering_framework: Option<HexColor>,
    /// CDR1 bar and name.
    pub numbering_cdr1: HexColor,
    /// CDR2 bar and name.
    pub numbering_cdr2: HexColor,
    /// CDR3 bar and name.
    pub numbering_cdr3: HexColor,
    /// The constant-domain bars (CH1, hinge, CH2, CH3, CL ...), taken in turn and repeated.
    pub numbering_constant_1: HexColor,
    pub numbering_constant_2: HexColor,
    pub numbering_constant_3: HexColor,
    pub numbering_constant_4: HexColor,
    /// The Antibody Properties tab's Liabilities: the color of a high / medium / low / info hit.
    pub liability_high: HexColor,
    pub liability_medium: HexColor,
    pub liability_low: HexColor,
    pub liability_info: HexColor,
    /// The Antibody Properties tab's Mutations: a difference from the standard constant region, and one from the
    /// closest germline.
    pub mutation_constant: HexColor,
    pub mutation_germline: HexColor,
    /// Amber accent for a primer's mismatched annealed columns (the visual
    /// counterpart of the `Drifted` state; Phase 1.1).
    pub mismatch: HexColor,
    /// Neutral, semi-transparent gray washed over a hovered primer's annealed
    /// footprint / a hovered enzyme's recognition site. Deliberately *achromatic*
    /// so it reads as a transient "here it sits" cue, distinct from the chromatic
    /// (blue) `selection` — hue, not just alpha, separates the two states.
    pub hover_wash: HexColor,
    /// Red tint for destructive action fills (delete confirm buttons).
    pub danger: HexColor,
    /// Red tint for danger button hover state.
    pub danger_hover: HexColor,
    /// Amber accent for warning indicators (primer drifted state dot).
    pub warn: HexColor,
    /// Red for error text / labels.
    pub error: HexColor,
    /// Gray for methylated / blocked enzyme state text.
    pub methyl_blocked: HexColor,
}

impl Default for UiColors {
    fn default() -> Self {
        Self {
            selection: HexColor(Color32::from_rgba_unmultiplied(0x3A, 0x6E, 0xA8, 0xCC)),
            cursor: HexColor(Color32::from_rgb(50, 120, 255)),
            cut_site: HexColor(Color32::from_rgb(156, 168, 184)),
            cut_label: None,
            cut_hover: None,
            sequence_bg: None,
            strand_rail: None,
            strand_label: None,
            label_text: HexColor(Color32::WHITE),
            label_text_alt: HexColor(Color32::from_rgb(20, 20, 20)),
            ruler_text: HexColor(Color32::from_rgb(160, 160, 160)),
            numbering_text: None,
            numbering_framework: None,
            numbering_cdr1: HexColor(Color32::from_rgb(232, 120, 80)),
            numbering_cdr2: HexColor(Color32::from_rgb(88, 190, 104)),
            numbering_cdr3: HexColor(Color32::from_rgb(86, 142, 232)),
            numbering_constant_1: HexColor(Color32::from_rgb(86, 142, 232)),
            numbering_constant_2: HexColor(Color32::from_rgb(88, 190, 104)),
            numbering_constant_3: HexColor(Color32::from_rgb(234, 160, 62)),
            numbering_constant_4: HexColor(Color32::from_rgb(204, 96, 204)),
            liability_high: HexColor(Color32::from_rgb(0xE0, 0x60, 0x60)),
            liability_medium: HexColor(Color32::from_rgb(0xE0, 0xA0, 0x30)),
            liability_low: HexColor(Color32::from_rgb(0xC8, 0xB8, 0x50)),
            liability_info: HexColor(Color32::from_rgb(0x8A, 0x8A, 0x8A)),
            mutation_constant: HexColor(Color32::from_rgb(0x5A, 0xA8, 0xE8)),
            mutation_germline: HexColor(Color32::from_rgb(0xC8, 0x86, 0xE0)),
            mismatch: HexColor(Color32::from_rgb(235, 155, 40)),
            hover_wash: HexColor(Color32::from_rgba_unmultiplied(150, 155, 165, 64)),
            danger: HexColor(Color32::from_rgb(0xB0, 0x30, 0x30)),
            danger_hover: HexColor(Color32::from_rgb(0xE0, 0x60, 0x60)),
            warn: HexColor(Color32::from_rgb(0xE0, 0xA0, 0x30)),
            error: HexColor(Color32::from_rgb(0xE0, 0x60, 0x60)),
            methyl_blocked: HexColor(Color32::GRAY),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct StrandColors {
    pub forward: HexColor,
    pub reverse: HexColor,
    pub unknown: HexColor,
}

impl Default for StrandColors {
    fn default() -> Self {
        Self {
            forward: HexColor(Color32::from_rgba_unmultiplied(255, 190, 0, 110)),
            reverse: HexColor(Color32::from_rgba_unmultiplied(0, 190, 255, 110)),
            unknown: HexColor(Color32::from_rgba_unmultiplied(200, 200, 200, 90)),
        }
    }
}

/// Colors for the in-canvas translation band (frame lanes + feature CDS
/// lanes) and the ORF emphasis painted over the frame lanes (Phase 14e).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct TranslationColors {
    /// Stop codons (`*`) in a frame/CDS lane.
    pub stop: HexColor,
    /// Start codons (`M`) in a frame/CDS lane.
    pub start: HexColor,
    /// Wash behind an ORF's Met→stop run when "Show ORFs" is on, for an ORF on the
    /// **forward** strand (5'→3': the +1…+3 lanes). Forward and reverse ORFs get
    /// different colors so the two directions read apart at a glance.
    pub orf_forward: HexColor,
    /// Wash behind an ORF on the **reverse** strand (3'→5': the −1…−3 lanes).
    pub orf_reverse: HexColor,
    /// Color of translated residues, run-on residues, codon outlines and the
    /// dashed "in frame with …" guide. `None` keeps the legacy look: the UI text
    /// color at reduced opacity.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub text: Option<HexColor>,
}

impl Default for TranslationColors {
    fn default() -> Self {
        Self {
            stop: HexColor(Color32::from_rgb(210, 70, 70)),
            start: HexColor(Color32::from_rgb(70, 175, 90)),
            // Light orange for forward ORFs, green for reverse.
            orf_forward: HexColor(Color32::from_rgba_unmultiplied(245, 166, 35, 72)),
            orf_reverse: HexColor(Color32::from_rgba_unmultiplied(70, 175, 90, 72)),
            text: None,
        }
    }
}

/// Colors of the peptide editor's picture: the residue circles by kind of side chain, and
/// the branches, bonds and ends.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct PeptideColors {
    /// Residues with a hydrophobic side chain (A V L I M F W P G C).
    pub hydrophobic: HexColor,
    /// Residues with a polar side chain (S T N Q Y H).
    pub polar: HexColor,
    /// Residues with a positive side chain (K R).
    pub positive: HexColor,
    /// Residues with a negative side chain (D E).
    pub negative: HexColor,
    /// X, the unknown residue.
    pub unknown: HexColor,
    /// Non-natural residues (those in parentheses).
    pub non_natural: HexColor,
    /// Branches: linkers, fatty acids, labels and caps.
    pub branch: HexColor,
    /// Modifications written in brackets.
    pub modification: HexColor,
    /// Bonds between residues (disulfides, lactams, other rings).
    pub bond: HexColor,
    /// The N- and C-terminal groups.
    pub terminus: HexColor,
}

impl Default for PeptideColors {
    fn default() -> Self {
        let c = |r, g, b| HexColor(Color32::from_rgb(r, g, b));
        Self {
            hydrophobic: c(214, 168, 72),
            polar: c(96, 176, 140),
            positive: c(86, 140, 224),
            negative: c(220, 98, 98),
            unknown: c(150, 150, 150),
            non_natural: c(176, 120, 214),
            branch: c(224, 140, 70),
            modification: c(90, 190, 200),
            bond: c(230, 200, 80),
            terminus: c(130, 130, 150),
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct MinimapColors {
    /// Viewport indicator drawn behind features on the spine.
    pub viewport: HexColor,
    /// Linear minimap selection highlight.
    pub selection: HexColor,
    /// Linear minimap viewport border / cursor indicator.
    pub cursor: HexColor,
}

impl Default for MinimapColors {
    fn default() -> Self {
        Self {
            viewport: HexColor(Color32::from_rgba_unmultiplied(255, 255, 255, 28)),
            selection: HexColor(Color32::from_rgba_unmultiplied(173, 214, 255, 90)),
            cursor: HexColor(Color32::WHITE),
        }
    }
}

/// Colors for the staged-edit diff preview (Phase 13.6).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct DiffColors {
    /// Green wash behind added bases.
    pub add_bg: HexColor,
    /// Red wash behind deleted bases.
    pub del_bg: HexColor,
    /// Strikethrough line on deleted bases.
    pub del_line: HexColor,
}

impl Default for DiffColors {
    fn default() -> Self {
        Self {
            add_bg: HexColor(Color32::from_rgba_premultiplied(40, 120, 75, 70)),
            del_bg: HexColor(Color32::from_rgba_premultiplied(120, 45, 45, 70)),
            del_line: HexColor(Color32::from_rgb(214, 92, 92)),
        }
    }
}

/// Colors of the application's own chrome — the panels, dialogs, fields, buttons,
/// borders and text around the sequence. Every one is optional: unset, it is
/// whatever the light or dark base style gives. They are applied to egui's
/// `Visuals` ([`Theme::apply_interface`]).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct InterfaceColors {
    /// Side panels, the menu bar, the status bar and the window background.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub panel: Option<HexColor>,
    /// Dialog windows and popup menus.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub window: Option<HexColor>,
    /// Text fields, drop-downs and the wells tables sit in.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub input: Option<HexColor>,
    /// The alternate shade of striped table rows.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub stripe: Option<HexColor>,
    /// Buttons at rest.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub button: Option<HexColor>,
    /// Buttons under the pointer.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub button_hover: Option<HexColor>,
    /// Buttons being pressed.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub button_active: Option<HexColor>,
    /// Separators and the outlines of frames.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub border: Option<HexColor>,
    /// Text.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub text: Option<HexColor>,
    /// The selected / highlighted state: the active tab, selected rows, selected
    /// text, links.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub accent: Option<HexColor>,
}

impl InterfaceColors {
    /// Nothing customized: the base style applies unchanged.
    #[cfg(test)]
    pub fn is_empty(&self) -> bool {
        [
            self.panel,
            self.window,
            self.input,
            self.stripe,
            self.button,
            self.button_hover,
            self.button_active,
            self.border,
            self.text,
            self.accent,
        ]
        .iter()
        .all(Option::is_none)
    }
}

/// The base style the interface colors start from: egui's light or dark visuals.
pub fn base_visuals(light: bool) -> egui::Visuals {
    if light {
        egui::Visuals::light()
    } else {
        egui::Visuals::dark()
    }
}

impl Theme {
    /// Lay the interface colors over the base style for `ctx`'s current light /
    /// dark mode and install the result. Called when the theme changes; with
    /// nothing customized it restores the plain base style.
    pub fn apply_interface(&self, ctx: &egui::Context) {
        ctx.set_visuals(self.interface_visuals(ctx.theme() == egui::Theme::Light));
    }

    /// The base light / dark style with this theme's interface colors laid over
    /// it. [`Self::apply_interface`] installs it; the Settings preview uses it for
    /// the draft theme without touching the real style.
    pub fn interface_visuals(&self, light: bool) -> egui::Visuals {
        let mut v = base_visuals(light);
        let i = &self.interface;
        if let Some(c) = i.panel {
            v.panel_fill = c.0;
        }
        if let Some(c) = i.window {
            v.window_fill = c.0;
        }
        if let Some(c) = i.input {
            v.extreme_bg_color = c.0;
        }
        if let Some(c) = i.stripe {
            v.faint_bg_color = c.0;
        }
        if let Some(c) = i.button {
            v.widgets.inactive.bg_fill = c.0;
            v.widgets.inactive.weak_bg_fill = c.0;
        }
        if let Some(c) = i.button_hover {
            v.widgets.hovered.bg_fill = c.0;
            v.widgets.hovered.weak_bg_fill = c.0;
        }
        if let Some(c) = i.button_active {
            v.widgets.active.bg_fill = c.0;
            v.widgets.active.weak_bg_fill = c.0;
            v.widgets.open.bg_fill = c.0;
            v.widgets.open.weak_bg_fill = c.0;
        }
        if let Some(c) = i.border {
            v.widgets.noninteractive.bg_stroke.color = c.0;
        }
        if let Some(c) = i.text {
            v.override_text_color = Some(c.0);
        }
        if let Some(c) = i.accent {
            v.selection.bg_fill = c.0;
            v.hyperlink_color = c.0;
        }
        v
    }
}

/// Hex color wrapper that deserialises from `"#RRGGBB"` or `"#RRGGBBAA"`.
#[derive(Debug, Clone, Copy)]
pub struct HexColor(pub Color32);

impl Default for HexColor {
    fn default() -> Self {
        HexColor(Color32::WHITE)
    }
}

impl<'de> Deserialize<'de> for HexColor {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let s: String = String::deserialize(d)?;
        parse_hex(&s)
            .map(HexColor)
            .ok_or_else(|| serde::de::Error::custom(format!("invalid hex color: {s}")))
    }
}

impl Serialize for HexColor {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let [r, g, b, a] = self.0.to_srgba_unmultiplied();
        let hex = if a == 255 {
            format!("#{r:02X}{g:02X}{b:02X}")
        } else {
            format!("#{r:02X}{g:02X}{b:02X}{a:02X}")
        };
        s.serialize_str(&hex)
    }
}

fn parse_hex(s: &str) -> Option<Color32> {
    let s = s.strip_prefix('#').unwrap_or(s);
    match s.len() {
        6 => {
            let r = u8::from_str_radix(&s[0..2], 16).ok()?;
            let g = u8::from_str_radix(&s[2..4], 16).ok()?;
            let b = u8::from_str_radix(&s[4..6], 16).ok()?;
            Some(Color32::from_rgb(r, g, b))
        }
        8 => {
            let r = u8::from_str_radix(&s[0..2], 16).ok()?;
            let g = u8::from_str_radix(&s[2..4], 16).ok()?;
            let b = u8::from_str_radix(&s[4..6], 16).ok()?;
            let a = u8::from_str_radix(&s[6..8], 16).ok()?;
            Some(Color32::from_rgba_unmultiplied(r, g, b, a))
        }
        _ => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn default_dark_theme_parses() {
        let t = Theme::default();
        assert!(!t.is_light());
        assert!(Theme::builtin("default-light").is_light());
    }

    #[test]
    fn feature_colours_come_from_the_kinds_table_by_theme_brightness() {
        use seqforge_core::{Feature, Location, Strand};
        let dark = Theme::builtin("default-dark");
        let light = Theme::builtin("default-light");
        // The table's dark and light columns, not anything in the theme file.
        assert_eq!(
            dark.feature_color_for_raw("promoter"),
            rgb(0xF1, 0xC4, 0x0F)
        );
        assert_eq!(
            light.feature_color_for_raw("promoter"),
            rgb(0xD4, 0xA6, 0x0A)
        );
        // An unlisted kind borrows the fallback kind's color.
        assert_eq!(
            dark.feature_color_for_raw("no_such_kind"),
            dark.feature_color_for_raw("misc_feature")
        );

        // Editing the table recolours the kind; theme `[features]` entries are ignored.
        let mut t = Theme::default();
        let mut table = (*t.kinds).clone();
        table
            .kinds
            .iter_mut()
            .find(|k| k.key == "CDS")
            .unwrap()
            .color = "#FF0000".into();
        t.kinds = Arc::new(table);
        t.features.insert("CDS".into(), HexColor(rgb(0, 255, 0)));
        assert_eq!(t.feature_color_for_raw("CDS"), rgb(255, 0, 0));

        // A feature's own color beats the kind default.
        let mut f = Feature {
            id: Default::default(),
            location: Location::simple(0..3),
            raw_kind: "CDS".into(),
            label: String::new(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        };
        assert_eq!(t.feature_swatch(&f), rgb(255, 0, 0));
        f.set_custom_color(Some([1, 2, 3]));
        assert_eq!(t.feature_swatch(&f), Color32::from_rgb(1, 2, 3));
    }

    fn rgb(r: u8, g: u8, b: u8) -> Color32 {
        Color32::from_rgb(r, g, b)
    }

    fn schemed(theme: &str, scheme: BaseScheme) -> BaseColors {
        let builtin = Theme::builtin(theme).bases;
        let mut b = builtin.clone();
        scheme.apply(&mut b, &builtin);
        b
    }

    #[test]
    fn gc_content_colours_gc_one_way_and_at_the_other() {
        for theme in ["default-dark", "default-light"] {
            let b = schemed(theme, BaseScheme::GcContent);
            assert_eq!(b.g.0, b.c.0, "{theme}: G and C share a color");
            assert_eq!(b.a.0, b.t.0, "{theme}: A and T share a color");
            assert_ne!(b.g.0, b.a.0, "{theme}: GC and AT differ");
            // Green-ish vs red-ish.
            assert!(b.g.0.g() > b.g.0.r(), "{theme}: GC is green");
            assert!(b.a.0.r() > b.a.0.g(), "{theme}: AT is red");
        }
    }

    #[test]
    fn purine_pyrimidine_pairs_a_with_g_and_c_with_t() {
        for theme in ["default-dark", "default-light"] {
            let b = schemed(theme, BaseScheme::PurinePyrimidine);
            assert_eq!(b.a.0, b.g.0, "{theme}: purines A and G match");
            assert_eq!(b.c.0, b.t.0, "{theme}: pyrimidines C and T match");
            assert_ne!(b.a.0, b.c.0, "{theme}: purine and pyrimidine differ");
        }
    }

    #[test]
    fn sanger_is_green_blue_red_with_g_legible_on_either_background() {
        let dark = schemed("default-dark", BaseScheme::Sanger);
        let light = schemed("default-light", BaseScheme::Sanger);
        // A green, C blue, T red on both.
        for b in [&dark, &light] {
            assert!(b.a.0.g() > b.a.0.r() && b.a.0.g() > b.a.0.b(), "A green");
            assert!(b.c.0.b() > b.c.0.r() && b.c.0.b() > b.c.0.g(), "C blue");
            assert!(b.t.0.r() > b.t.0.g() && b.t.0.r() > b.t.0.b(), "T red");
        }
        // G is black on a light palette, light gray on a dark one.
        assert!(light.g.0.r() < 40, "G black on light: {:?}", light.g.0);
        assert!(dark.g.0.r() > 180, "G light gray on dark: {:?}", dark.g.0);
        assert_eq!(dark.g.0.r(), dark.g.0.b(), "gray, not tinted");
    }

    #[test]
    fn monochrome_restores_the_theme_letters_and_detect_names_the_scheme() {
        let builtin = Theme::builtin("default-dark").bases;
        let mut b = builtin.clone();
        assert_eq!(
            BaseScheme::detect(&b, &builtin),
            Some(BaseScheme::Monochrome),
            "the shipped letters are the monochrome scheme"
        );
        BaseScheme::Sanger.apply(&mut b, &builtin);
        assert_eq!(BaseScheme::detect(&b, &builtin), Some(BaseScheme::Sanger));
        // Tuning one base leaves no scheme matching.
        b.a = HexColor(rgb(1, 2, 3));
        assert_eq!(BaseScheme::detect(&b, &builtin), None);
        BaseScheme::Monochrome.apply(&mut b, &builtin);
        assert_eq!(b.a.0, builtin.a.0);
        assert_eq!(b.g.0, builtin.g.0);
    }

    #[test]
    fn applying_a_scheme_leaves_other_and_the_strand_overrides_alone() {
        let builtin = Theme::builtin("default-dark").bases;
        let mut b = builtin.clone();
        b.other = HexColor(rgb(9, 9, 9));
        b.top = Some(HexColor(rgb(1, 1, 1)));
        b.bottom = Some(HexColor(rgb(2, 2, 2)));
        b.bottom_opacity = 0.4;
        BaseScheme::GcContent.apply(&mut b, &builtin);
        assert_eq!(b.other.0, rgb(9, 9, 9));
        assert_eq!(b.top.map(|c| c.0), Some(rgb(1, 1, 1)));
        assert_eq!(b.bottom.map(|c| c.0), Some(rgb(2, 2, 2)));
        assert!((b.bottom_opacity - 0.4).abs() < 1e-6);
    }

    #[test]
    fn cut_site_label_and_hover_follow_the_line_until_set_separately() {
        let mut t = Theme::builtin("default-dark");
        let line = t.ui.cut_site.0;
        assert_eq!(t.cut_label_color(), line);
        assert_eq!(t.cut_hover_color(), line);

        t.ui.cut_label = Some(HexColor(rgb(10, 20, 30)));
        assert_eq!(t.cut_label_color(), rgb(10, 20, 30));
        assert_eq!(t.cut_hover_color(), line, "hover unaffected by label");

        t.ui.cut_hover = Some(HexColor(rgb(200, 0, 0)));
        t.ui.cut_site = HexColor(rgb(0, 200, 0));
        assert_eq!(t.cut_hover_color(), rgb(200, 0, 0));
        assert_eq!(t.cut_label_color(), rgb(10, 20, 30));
        // Clearing an override goes back to following the (new) line color.
        t.ui.cut_label = None;
        assert_eq!(t.cut_label_color(), rgb(0, 200, 0));
    }

    #[test]
    fn new_strand_and_cut_colours_survive_a_save_and_reload() {
        let mut t = Theme::builtin("default-dark");
        t.bases.top = Some(HexColor(rgb(1, 2, 3)));
        t.bases.bottom = Some(HexColor(rgb(4, 5, 6)));
        t.bases.bottom_opacity = 0.5;
        t.ui.cut_label = Some(HexColor(rgb(7, 8, 9)));
        t.ui.cut_hover = Some(HexColor(rgb(10, 11, 12)));
        let back: Theme = toml::from_str(&t.to_toml()).expect("re-parses");
        assert_eq!(back.bases.top.map(|c| c.0), Some(rgb(1, 2, 3)));
        assert_eq!(back.bases.bottom.map(|c| c.0), Some(rgb(4, 5, 6)));
        assert!((back.bases.bottom_opacity - 0.5).abs() < 1e-6);
        assert_eq!(back.ui.cut_label.map(|c| c.0), Some(rgb(7, 8, 9)));
        assert_eq!(back.ui.cut_hover.map(|c| c.0), Some(rgb(10, 11, 12)));

        // The shipped themes still serialize to a fixed point, so "equals the
        // built-in" (which deletes the override file) keeps working.
        for name in ["default-dark", "default-light"] {
            let b = Theme::builtin(name);
            let again: Theme = toml::from_str(&b.to_toml()).unwrap();
            assert_eq!(again.to_toml(), b.to_toml(), "{name}");
            assert!(b.bases.top.is_none() && b.ui.cut_label.is_none());
            assert!(
                (b.bases.bottom_opacity - 0.65).abs() < 1e-6,
                "legacy dimming"
            );
        }
    }

    /// Flatten a TOML table to `a.b.c` leaf keys.
    fn leaf_keys(prefix: &str, t: &toml::Table, out: &mut Vec<String>) {
        for (k, v) in t {
            let key = if prefix.is_empty() {
                k.clone()
            } else {
                format!("{prefix}.{k}")
            };
            match v {
                toml::Value::Table(sub) => leaf_keys(&key, sub, out),
                _ => out.push(key),
            }
        }
    }

    /// The command line edits a theme as a tree validated against
    /// `seqforge_session::config::THEME_KEYS`. That list and the typed `Theme`
    /// must describe the same keys, or `config-set` would accept something the app
    /// rejects (or refuse something the dialog can edit). Fill every optional
    /// color so the typed theme serializes *all* of its keys, then compare.
    #[test]
    fn the_cli_key_schema_matches_the_typed_theme_exactly() {
        let mut t = Theme::builtin("default-dark");
        let c = HexColor(Color32::from_rgb(1, 2, 3));
        t.bases.top = Some(c);
        t.bases.bottom = Some(c);
        t.ui.cut_label = Some(c);
        t.ui.cut_hover = Some(c);
        t.ui.sequence_bg = Some(c);
        t.ui.strand_rail = Some(c);
        t.ui.strand_label = Some(c);
        t.ui.numbering_text = Some(c);
        t.ui.numbering_framework = Some(c);
        t.translation.text = Some(c);
        for slot in [
            &mut t.interface.panel,
            &mut t.interface.window,
            &mut t.interface.input,
            &mut t.interface.stripe,
            &mut t.interface.button,
            &mut t.interface.button_hover,
            &mut t.interface.button_active,
            &mut t.interface.border,
            &mut t.interface.text,
            &mut t.interface.accent,
        ] {
            *slot = Some(c);
        }
        let tree: toml::Table = toml::from_str(&t.to_toml()).unwrap();
        let mut typed = Vec::new();
        leaf_keys("", &tree, &mut typed);
        typed.retain(|k| !k.starts_with("features."));

        let schema: Vec<String> = seqforge_session::config::THEME_KEYS
            .iter()
            .map(|(k, ..)| (*k).to_string())
            .collect();
        for k in &typed {
            assert!(
                schema.contains(k),
                "typed Theme has {k}, THEME_KEYS does not"
            );
        }
        for k in &schema {
            assert!(
                typed.contains(k),
                "THEME_KEYS has {k}, typed Theme does not"
            );
        }
    }

    /// What `seqforge config-set` / `config-scheme` write must load in the app
    /// through the real typed `Theme` — the other half of the drift check above.
    #[test]
    fn theme_files_written_by_the_cli_store_load_as_a_typed_theme() {
        use seqforge_session::config::ConfigStore;
        let mut dir = std::env::temp_dir();
        dir.push(format!("seqforge-app-cfg-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let store = ConfigStore::at(&dir);

        store.set("colors.bases.A", "#FF8800", None).unwrap();
        store.set("colors.ui.cut_label", "#112233", None).unwrap();
        store
            .set("colors.bases.bottom_opacity", "0.4", None)
            .unwrap();
        let body = std::fs::read_to_string(store.theme_path("default-dark")).unwrap();
        let t: Theme = toml::from_str(&body).expect("CLI-written theme loads in the app");
        assert_eq!(t.bases.a.0, Color32::from_rgb(0xFF, 0x88, 0x00));
        assert_eq!(
            t.ui.cut_label.map(|c| c.0),
            Some(Color32::from_rgb(0x11, 0x22, 0x33))
        );
        assert!((t.bases.bottom_opacity - 0.4).abs() < 1e-6);
        // Untouched colors still carry the built-in's values (a full file).
        assert_eq!(t.bases.t.0, Theme::builtin("default-dark").bases.t.0);

        // A scheme set from the CLI is recognized by the app's detector.
        store.set_scheme("sanger", None).unwrap();
        let body = std::fs::read_to_string(store.theme_path("default-dark")).unwrap();
        let t: Theme = toml::from_str(&body).unwrap();
        assert_eq!(
            BaseScheme::detect(&t.bases, &Theme::builtin("default-dark").bases),
            Some(BaseScheme::Sanger)
        );
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Same for `settings.toml`: the CLI writes it through the very type the app
    /// loads (one shared schema), so a `config-set` is what the app reads.
    #[test]
    fn settings_written_by_the_cli_store_load_in_the_app() {
        use seqforge_session::config::ConfigStore;
        let mut dir = std::env::temp_dir();
        dir.push(format!("seqforge-app-cfg-settings-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let store = ConfigStore::at(&dir);
        store
            .set("translation.continue_to_stop", "false", None)
            .unwrap();
        store.set("font.label_size", "14", None).unwrap();
        let body = std::fs::read_to_string(store.settings_path()).unwrap();
        let s: super::super::Settings = toml::from_str(&body).expect("loads in the app");
        assert!(!s.translation.continue_to_stop);
        assert!((s.font.label_size - 14.0).abs() < 1e-6);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn forward_and_reverse_orfs_default_to_light_orange_and_green_in_both_themes() {
        for name in ["default-dark", "default-light"] {
            let t = Theme::builtin(name).translation;
            let (f, r) = (t.orf_forward.0, t.orf_reverse.0);
            assert_ne!(f, r, "{name}: the two directions must differ");
            // Orange: red-dominant, green mid, blue low. Green: green-dominant.
            assert!(
                f.r() > f.g() && f.g() > f.b(),
                "{name}: forward is orange {f:?}"
            );
            assert!(
                r.g() > r.r() && r.g() > r.b(),
                "{name}: reverse is green {r:?}"
            );
            // A wash, not a solid block: it must stay see-through.
            assert!(f.a() < 255 && r.a() < 255, "{name}: translucent");
            assert!(
                f.a() >= 0x30 && r.a() >= 0x30,
                "{name}: visible enough to read"
            );
        }
        // The in-code defaults match the dark file.
        let d = TranslationColors::default();
        let dark = Theme::builtin("default-dark").translation;
        assert_eq!(d.orf_forward.0, dark.orf_forward.0);
        assert_eq!(d.orf_reverse.0, dark.orf_reverse.0);
    }
}
