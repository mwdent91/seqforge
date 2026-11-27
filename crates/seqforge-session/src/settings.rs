//! Strongly-typed user preferences deserialised from `settings.toml`.
//!
//! Every field uses `#[serde(default)]` against the type's `Default`
//! impl, so a missing key or a missing whole section falls back to the
//! built-in value. The `Default` impls are the canonical source of
//! truth for the runtime — the embedded `defaults/settings.toml` is a
//! commented template for users, not a parse target.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct Settings {
    /// Name of the theme file under `themes/<name>.toml` (without the
    /// `.toml` suffix). Falls back to the built-in default-dark if the
    /// named theme cannot be found.
    pub theme: String,
    pub font: FontSettings,
    pub editor: EditorSettings,
    pub minimap: MinimapSettings,
    pub layout: LayoutSettings,
    pub inspector: InspectorSettings,
    pub terminal: TerminalSettings,
    pub translation: TranslationSettings,
    pub alignment: AlignmentSettings,
    pub protein: ProteinSettings,
    pub peptide: PeptideSettings,
    pub benchling: BenchlingSettings,
}

/// The peptide editor (File → New → Peptide, `.sfpep` files).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PeptideSettings {
    /// Size of the letters in the picture and of the text under it.
    pub font_size: f32,
    /// The pH the net charge in the Properties pane is worked out at.
    pub ph: f32,
    /// Wrap a peptide's picture to the width of the pane (the chain snakes down it) instead of
    /// running out to the right. A peptide's own button overrides it for that tab.
    pub wrap: bool,
}

impl Default for PeptideSettings {
    fn default() -> Self {
        Self { font_size: 15.0, ph: 7.4, wrap: true }
    }
}

/// Where to fetch sequences from Benchling (File → Open from Benchling…, the `benchling-open`
/// verb). Machine-level: it lives only in this computer's `settings.toml`, and a theme never
/// carries it. `config-list` and `config-get` show the key as `(set)` rather than its text.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct BenchlingSettings {
    /// The tenant: `acme` for `acme.benchling.com` (the full host name or a URL also works).
    pub tenant: String,
    /// An API key from Benchling (Profile → Settings → API keys). Plain text in `settings.toml`.
    pub api_key: String,
}

/// The settings that decide how a sequence **looks** — text sizes, spacing, the
/// sequence view, the map. They travel with a theme: a theme file carries them
/// (`[view.font]`, `[view.editor]`, …) next to its colors, so one file moved to
/// another machine brings the whole look. Machine- and behavior-level settings
/// (the terminal shell, the inspector's follow-selection) are not part of it.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ViewSettings {
    pub font: FontSettings,
    pub editor: EditorSettings,
    pub minimap: MinimapSettings,
    pub translation: TranslationSettings,
    /// The peptide editor's text size and wrapping.
    pub peptide: PeptideSettings,
}

impl Settings {
    /// The look-and-feel half of the settings.
    pub fn view(&self) -> ViewSettings {
        ViewSettings {
            font: self.font.clone(),
            editor: self.editor.clone(),
            minimap: self.minimap.clone(),
            translation: self.translation.clone(),
            peptide: self.peptide.clone(),
        }
    }

    /// Replace the look-and-feel half (what loading a theme that carries one does).
    pub fn apply_view(&mut self, v: &ViewSettings) {
        self.font = v.font.clone();
        self.editor = v.editor.clone();
        self.minimap = v.minimap.clone();
        self.translation = v.translation.clone();
        self.peptide = v.peptide.clone();
    }
}

impl Default for Settings {
    fn default() -> Self {
        Self {
            theme: "default-dark".into(),
            font: FontSettings::default(),
            editor: EditorSettings::default(),
            minimap: MinimapSettings::default(),
            layout: LayoutSettings::default(),
            inspector: InspectorSettings::default(),
            terminal: TerminalSettings::default(),
            translation: TranslationSettings::default(),
            peptide: PeptideSettings::default(),
            alignment: AlignmentSettings::default(),
            protein: ProteinSettings::default(),
            benchling: BenchlingSettings::default(),
        }
    }
}

/// How protein sequences look.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ProteinSettings {
    /// How residue letters are colored: `default` (five categories), `rasmol`,
    /// `single` (one color), `polar` (polar / nonpolar), `hydrophobic`
    /// (hydrophobic / hydrophilic), `charged` (charged / uncharged), `posneg`
    /// (positive / negative / uncharged) or `residue` (a color per amino acid).
    /// The older words `chemistry`, `clustal` and `plain` still read.
    pub colour_scheme: String,
    /// The colors the schemes use.
    pub colours: ProteinColours,
    /// The Properties tab of the inspector.
    pub properties: PropertiesSettings,
    /// Antibody numbering over a protein's residues.
    pub numbering: NumberingSettings,
    /// The Antibody Properties tab of the inspector: the liabilities it scans for.
    pub liabilities: LiabilitySettings,
    /// The Antibody Properties tab's CDRs.
    pub antibody: AntibodySettings,
    /// The Motifs tab of the inspector.
    pub motifs: MotifSettings,
}

impl Default for ProteinSettings {
    fn default() -> Self {
        Self {
            colour_scheme: "default".into(),
            colours: ProteinColours::default(),
            properties: PropertiesSettings::default(),
            numbering: NumberingSettings::default(),
            liabilities: LiabilitySettings::default(),
            antibody: AntibodySettings::default(),
            motifs: MotifSettings::default(),
        }
    }
}

/// What the Liabilities section of the Antibody Properties tab looks for.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct LiabilitySettings {
    /// The least serious hit reported: `info`, `low`, `medium` or `high`.
    pub min_severity: String,
    /// A CDR whose net charge reaches this either way is reported (0 = off).
    pub cdr_net_charge: u32,
    /// A CDR whose fraction of A V L I M F W reaches this is reported (0 = off).
    pub cdr_hydrophobic: f64,
    /// Rule ids that are left out, comma-separated.
    pub disabled: String,
}

impl Default for LiabilitySettings {
    fn default() -> Self {
        Self {
            min_severity: "info".into(),
            cdr_net_charge: 3,
            cdr_hydrophobic: 0.45,
            disabled: String::new(),
        }
    }
}

/// The CDR definition of the Antibody Properties tab.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AntibodySettings {
    /// Which numbering scheme draws the CDR boundaries (and numbers the liabilities): `imgt`,
    /// `kabat`, `chothia`, `martin`, `aho`, or `numbering` for the scheme the sequence view's
    /// numbering is showing (IMGT when it shows none).
    pub cdr_definition: String,
}

impl Default for AntibodySettings {
    fn default() -> Self {
        Self { cdr_definition: "numbering".into() }
    }
}

/// What the Motifs tab looks for.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct MotifSettings {
    /// Rule ids that are left out, comma-separated.
    pub disabled: String,
}

/// How antibody numbering is drawn over a protein.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct NumberingSettings {
    /// The numbering a protein view starts with: `off` or `eu` (constant regions).
    pub default_mode: String,
    /// Name each domain (CH1, hinge, CH2, CH3, CL) above its numbers.
    pub show_regions: bool,
}

impl Default for NumberingSettings {
    fn default() -> Self {
        Self {
            default_mode: "off".into(),
            show_regions: true,
        }
    }
}

/// Which extinction coefficients the Properties tab shows.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ExtinctionShow {
    /// Cysteines reduced (free) first, with the disulfide-bonded value under it.
    #[default]
    Both,
    /// Cysteines reduced only.
    Reduced,
    /// Cysteines in disulfide bonds only.
    Oxidised,
}

/// What the amino-acid table of the Properties tab shows beside each residue.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum CompositionShow {
    #[default]
    Both,
    Number,
    Percent,
}

/// How the Properties tab calculates and what it shows.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct PropertiesSettings {
    /// The pK scale for the isoelectric point and charge (`Bjellqvist`, ExPASy's).
    pub pk_scale: String,
    /// The pH the charge is reported at.
    pub ph: f64,
    /// Monoisotopic instead of average residue masses.
    pub monoisotopic: bool,
    pub extinction: ExtinctionShow,
    pub composition: CompositionShow,
    /// Show each amino acid's three-letter code and name.
    pub show_names: bool,
    /// A second column for the selection.
    pub show_selection: bool,
    /// Aliphatic index, instability index, GRAVY and the residue-group counts.
    pub show_extra: bool,
}

impl Default for PropertiesSettings {
    fn default() -> Self {
        Self {
            pk_scale: "Bjellqvist".into(),
            ph: 7.0,
            monoisotopic: false,
            extinction: ExtinctionShow::default(),
            composition: CompositionShow::default(),
            show_names: true,
            show_selection: true,
            show_extra: true,
        }
    }
}

/// An `[r, g, b]` color as stored in `settings.toml`.
pub type Rgb = [u8; 3];

/// The colors of the protein color schemes. Each scheme uses only its own fields;
/// the schemes that exist to *highlight* a kind of residue (polar, hydrophobic,
/// charged, positive/negative) leave everything else white by default.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct ProteinColours {
    /// `single`: every residue. Unset = a gray that suits the theme.
    #[serde(skip_serializing_if = "Option::is_none")]
    pub single: Option<Rgb>,
    /// `default`: A V L I M G P.
    pub uncharged: Rgb,
    /// `default`: F W Y.
    pub aromatic: Rgb,
    /// `default`: S T N Q C.
    pub polar_uncharged: Rgb,
    /// `default`, `posneg`: K R H.
    pub positive: Rgb,
    /// `default`, `posneg`: D E.
    pub negative: Rgb,
    /// `polar`: the polar residues.
    pub polar: Rgb,
    /// `polar`: the rest. Unset = [`ProteinColours::blank`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub nonpolar: Option<Rgb>,
    /// `hydrophobic`: the hydrophobic residues.
    pub hydrophobic: Rgb,
    /// `hydrophobic`: the rest. Unset = [`ProteinColours::blank`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub hydrophilic: Option<Rgb>,
    /// `charged`: K R H D E.
    pub charged: Rgb,
    /// `charged`, `posneg`: everything else. Unset = [`ProteinColours::blank`].
    #[serde(skip_serializing_if = "Option::is_none")]
    pub neutral: Option<Rgb>,
    /// `residue`: a color per amino acid, keyed by one-letter code; a letter not
    /// listed takes the `default` scheme's color.
    pub residues: std::collections::BTreeMap<String, Rgb>,
    /// `residue`: B, Z, J, X, U, O and any other letter.
    pub other: Rgb,
}

impl Default for ProteinColours {
    fn default() -> Self {
        let mut c = Self {
            single: None,
            uncharged: [86, 142, 232],
            aromatic: [64, 190, 196],
            polar_uncharged: [88, 190, 104],
            positive: [236, 94, 94],
            negative: [204, 96, 204],
            polar: [88, 190, 104],
            nonpolar: None,
            hydrophobic: [234, 160, 62],
            hydrophilic: None,
            charged: [236, 94, 94],
            neutral: None,
            residues: Default::default(),
            other: [150, 150, 150],
        };
        c.residues = c.category_residues();
        c
    }
}

impl ProteinColours {
    /// The color of the residues a highlighting scheme leaves alone, until one is
    /// chosen: white on a dark theme, a light gray on a light one (white would vanish
    /// against the page).
    pub fn blank(dark: bool) -> Rgb {
        if dark { [255, 255, 255] } else { [170, 170, 170] }
    }

    /// The `single` color: the chosen one, or a gray that suits the theme.
    pub fn single_rgb(&self, dark: bool) -> Rgb {
        self.single
            .unwrap_or(if dark { [200, 200, 200] } else { [90, 90, 90] })
    }

    /// The `polar` scheme's nonpolar color.
    pub fn nonpolar_rgb(&self, dark: bool) -> Rgb {
        self.nonpolar.unwrap_or(Self::blank(dark))
    }

    /// The `hydrophobic` scheme's hydrophilic color.
    pub fn hydrophilic_rgb(&self, dark: bool) -> Rgb {
        self.hydrophilic.unwrap_or(Self::blank(dark))
    }

    /// The uncharged color of the `charged` and `posneg` schemes.
    pub fn neutral_rgb(&self, dark: bool) -> Rgb {
        self.neutral.unwrap_or(Self::blank(dark))
    }

    /// The per-residue table as the `default` scheme would color it (what `residue`
    /// starts from).
    pub fn category_residues(&self) -> std::collections::BTreeMap<String, Rgb> {
        let mut m = std::collections::BTreeMap::new();
        for (letters, c) in [
            ("AVLIMGP", self.uncharged),
            ("FWY", self.aromatic),
            ("STNQC", self.polar_uncharged),
            ("KRH", self.positive),
            ("DE", self.negative),
        ] {
            for l in letters.chars() {
                m.insert(l.to_string(), c);
            }
        }
        m
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct FontSettings {
    /// DNA base letters in the viewer (monospace).
    pub sequence_size: f32,
    /// Feature name text drawn on annotation bars.
    pub label_size: f32,
    /// Ruler tick labels.
    pub ruler_size: f32,
    /// Extra space (pixels) added after every base letter, so the sequence reads
    /// as evenly spaced letters rather than a solid run. `0` = the font's own
    /// advance.
    pub letter_spacing: f32,
}

impl Default for FontSettings {
    fn default() -> Self {
        Self {
            sequence_size: 13.0,
            label_size: 12.0,
            ruler_size: 11.0,
            letter_spacing: 1.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct EditorSettings {
    pub left_margin: f32,
    pub right_margin: f32,
    /// Minimum ruler height; grows to fit `font.ruler_size + 2`.
    pub ruler_height: f32,
    pub strand_bar_height: f32,
    pub block_gap: f32,
    /// Floor clearance above the dual strand within a wrap. When cut labels +
    /// forward primers already occupy at least this much, no extra pad is added
    /// (Benchling-style: previous wrap's ruler must not sit against the letters).
    pub min_above_sequence: f32,
    /// Padding above + below the label text inside each annotation row.
    pub label_padding: f32,
    /// Behavior when a feature label is wider than its bar.
    pub label_overflow: LabelOverflow,
    /// Bases drawn on each line. `0` = as many as fit the pane (the default);
    /// otherwise a fixed count (at least 10), scrolling sideways if the pane is
    /// narrower than the line.
    pub bases_per_line: usize,
    /// Extra space (pixels) between the letters and the rail between the
    /// strands, on top of what `strand_bar_height` leaves.
    pub rail_gap: f32,
    /// Floor on annotation row height; the runtime uses
    /// `max(this, label_size + 2 * label_padding)`.
    pub min_annot_row_height: f32,
    /// Vertical space between stacked feature rows and between translation
    /// lanes.
    pub track_spacing: TrackSpacing,
    /// How much room the enzyme cut-site names and their leader lines get.
    pub cut_site_spacing: CutSiteSpacing,
}

impl Default for EditorSettings {
    fn default() -> Self {
        Self {
            left_margin: 30.0,
            right_margin: 20.0,
            ruler_height: 14.0,
            strand_bar_height: 21.0,
            block_gap: 14.0,
            min_above_sequence: 32.0,
            label_padding: 2.5,
            label_overflow: LabelOverflow::Truncate,
            min_annot_row_height: 16.0,
            bases_per_line: 0,
            rail_gap: 2.0,
            track_spacing: TrackSpacing::default(),
            cut_site_spacing: CutSiteSpacing::default(),
        }
    }
}

/// Room for the enzyme cut-site names above the sequence, and the shortest
/// leader line from a name down to the sequence.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum CutSiteSpacing {
    /// Names packed close; a short leader line.
    Compact,
    /// The default.
    #[default]
    Normal,
    /// Names well apart; a long leader line.
    Relaxed,
}

impl CutSiteSpacing {
    pub const ALL: [CutSiteSpacing; 3] = [Self::Compact, Self::Normal, Self::Relaxed];

    /// Extra pixels between stacked enzyme names.
    pub fn row_gap(self) -> f32 {
        match self {
            Self::Compact => 0.0,
            Self::Normal => 1.0,
            Self::Relaxed => 3.0,
        }
    }

    /// The shortest leader line (pixels) from the lowest name to the sequence —
    /// long enough to be seen however crowded the names above it are.
    pub fn min_leader(self) -> f32 {
        match self {
            Self::Compact => 6.0,
            Self::Normal => 12.0,
            Self::Relaxed => 20.0,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::Compact => "Compact",
            Self::Normal => "Normal",
            Self::Relaxed => "Relaxed",
        }
    }
}

/// How much air to leave between feature rows and between translation lanes.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum TrackSpacing {
    /// Rows sit flush (the original look).
    #[default]
    None,
    /// A little space between rows.
    Compact,
    /// A lot of space between rows.
    Relaxed,
}

impl TrackSpacing {
    pub const ALL: [TrackSpacing; 3] = [Self::None, Self::Compact, Self::Relaxed];

    /// Extra pixels between stacked rows.
    pub fn px(self) -> f32 {
        match self {
            Self::None => 0.0,
            Self::Compact => 3.0,
            Self::Relaxed => 8.0,
        }
    }

    pub fn label(self) -> &'static str {
        match self {
            Self::None => "None",
            Self::Compact => "Compact",
            Self::Relaxed => "Relaxed",
        }
    }
}

#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum LabelOverflow {
    /// Hide the label entirely when it doesn't fit the bar.
    #[default]
    Truncate,
    /// Truncate with a trailing ellipsis when the bar can fit at least
    /// one character plus the ellipsis.
    Ellipsis,
    /// Allow the label to draw at full width on top of the bar even if
    /// it overflows the feature span (centered on the bar).
    Extend,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct MinimapSettings {
    pub spine_stroke: f32,
    pub feature_arc_width: f32,
    pub selected_border: f32,
    pub cursor_tick_length: f32,
    pub min_arc_degrees: f32,
    pub min_bar_width: f32,
    pub linear_spine_height: f32,
    pub linear_feature_row_height: f32,
    pub spine_feature_gap: f32,
}

impl Default for MinimapSettings {
    fn default() -> Self {
        Self {
            spine_stroke: 2.5,
            feature_arc_width: 7.0,
            selected_border: 2.0,
            cursor_tick_length: 9.0,
            min_arc_degrees: 2.5,
            min_bar_width: 2.0,
            linear_spine_height: 8.0,
            linear_feature_row_height: 6.0,
            spine_feature_gap: 3.0,
        }
    }
}

/// The workbench regions are native egui panels now (decision 19); egui owns
/// their sizes (persisted in its own memory), so the old `[layout]` split
/// fractions are gone. The struct is retained (empty) so existing configs
/// carrying a `[layout]` section still load — `serde(default)` ignores its
/// now-unknown sub-fields.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct LayoutSettings {}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(default)]
pub struct InspectorSettings {
    /// When `true` (default), selecting an object on the map switches the
    /// Inspector's active tab to follow it (properties-panel convention). The
    /// switch fires only when the selected *object changes*, so a manual tab
    /// switch sticks until the next selection. `false` → highlight-only (the row
    /// lights up on its tab, but the active tab never changes).
    pub follow_selection: bool,
}

impl Default for InspectorSettings {
    fn default() -> Self {
        Self {
            follow_selection: true,
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct TerminalSettings {
    /// Shell to spawn. Empty string = use `$SHELL` if set, else `/bin/sh`
    /// (Unix) or `powershell.exe` (Windows).
    pub shell: String,
}

/// Defaults for the in-canvas translation display of a newly opened view. The
/// The Translations menu still toggles these per view.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct TranslationSettings {
    /// Translate every CDS feature under its bar.
    pub show_cds: bool,
    /// Continue a translated feature's protein past its end, in frame, to the
    /// next stop codon.
    pub continue_to_stop: bool,
    /// Shortest ORF (residues) the all-frames "Show ORFs" view displays. Any
    /// ATG…stop is an ORF, so a floor keeps the view readable.
    pub min_orf_aa: usize,
    /// New views start with "Show All ORFs" on.
    pub show_orfs: bool,
    /// Count every stop-to-stop stretch as an ORF, with or without a start codon
    /// (`false` = Met→stop only).
    pub orf_stop_to_stop: bool,
    /// Look for ORFs on the forward strand only.
    pub orf_forward_only: bool,
}

impl Default for TranslationSettings {
    fn default() -> Self {
        Self {
            show_cds: false,
            continue_to_stop: true,
            min_orf_aa: 30,
            show_orfs: false,
            orf_stop_to_stop: false,
            orf_forward_only: false,
        }
    }
}

/// Defaults for alignments: the scores the Align dialog starts from, how the
/// consensus is called, and how a new alignment is drawn. An open alignment keeps its
/// own copy of the view and consensus settings; these only seed new ones (and what
/// **Reset** in the alignment pane returns to).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(default)]
pub struct AlignmentSettings {
    /// Score for two identical bases.
    pub match_score: i32,
    /// Score for two different bases (negative).
    pub mismatch: i32,
    /// Cost of opening a gap (negative).
    pub gap_open: i32,
    /// Cost of each gap column (negative).
    pub gap_extend: i32,
    /// Do not charge for gaps at the ends.
    pub free_end_gaps: bool,
    /// `global` or `local` pairing (pairwise and to-reference alignments).
    pub mode: String,
    /// Protein alignments: the substitution matrix (`blosum62` or `pam250`) and the gap
    /// costs (a protein is not scored by `match_score` / `mismatch`).
    pub protein_matrix: String,
    pub protein_gap_open: i32,
    pub protein_gap_extend: i32,
    /// Rounds of iterative refinement of a multiple alignment (`0` = none).
    pub refine_rounds: u32,
    /// The share of sequences a base needs for the consensus to call it.
    pub consensus_threshold: f64,
    /// Write IUPAC ambiguity codes in the consensus (`false` = `N`).
    pub consensus_ambiguity: bool,
    /// Columns per block of a wrapped alignment (`0` fits the window).
    pub columns_per_line: usize,
    pub show_names: bool,
    pub show_ruler: bool,
    pub show_numbers: bool,
    /// The line of match symbols under the rows.
    pub show_match_line: bool,
    pub show_consensus: bool,
    pub colour_bases: bool,
    /// Shade columns by how conserved they are.
    pub shade_conservation: bool,
    /// Draw a base identical to the reference (or first row) as a dot.
    pub dots_for_matches: bool,
    /// Marker for an identical column (one character).
    pub match_symbol: String,
    /// Marker for a similar column: a transition, or `N`.
    pub similar_symbol: String,
    /// Marker for a mismatch.
    pub mismatch_symbol: String,
    /// How a gap is drawn.
    pub gap_symbol: String,
    /// Marker under a fully conserved column of a multiple alignment.
    pub conserved_symbol: String,
    /// What a match is drawn as when `dots_for_matches` is on.
    pub dot_symbol: String,
}

impl Default for AlignmentSettings {
    fn default() -> Self {
        let p = seqforge_bio::AlignParams::default();
        let v = seqforge_bio::AlnView::default();
        let c = seqforge_bio::ConsensusOpts::default();
        Self {
            match_score: p.match_score,
            mismatch: p.mismatch,
            gap_open: p.gap_open,
            gap_extend: p.gap_extend,
            free_end_gaps: p.free_end_gaps,
            mode: "auto".into(),
            protein_matrix: "blosum62".into(),
            protein_gap_open: seqforge_bio::AlignParams::protein().gap_open,
            protein_gap_extend: seqforge_bio::AlignParams::protein().gap_extend,
            refine_rounds: p.refine_rounds,
            consensus_threshold: c.threshold,
            consensus_ambiguity: c.ambiguity_codes,
            columns_per_line: v.columns_per_line,
            show_names: v.show_names,
            show_ruler: v.show_ruler,
            show_numbers: v.show_numbers,
            show_match_line: v.show_match_line,
            show_consensus: v.show_consensus,
            colour_bases: v.colour_bases,
            shade_conservation: v.shade_conservation,
            dots_for_matches: v.dots_for_matches,
            match_symbol: v.match_symbol.to_string(),
            similar_symbol: v.similar_symbol.to_string(),
            mismatch_symbol: v.mismatch_symbol.to_string(),
            gap_symbol: v.gap_symbol.to_string(),
            conserved_symbol: v.conserved_symbol.to_string(),
            dot_symbol: v.dot_symbol.to_string(),
        }
    }
}

impl AlignmentSettings {
    /// The scoring options these settings describe.
    pub fn params(&self) -> seqforge_bio::AlignParams {
        seqforge_bio::AlignParams {
            match_score: self.match_score,
            mismatch: self.mismatch,
            gap_open: self.gap_open,
            gap_extend: self.gap_extend,
            free_end_gaps: self.free_end_gaps,
            mode: seqforge_bio::AlignMode::parse(&self.mode).unwrap_or(seqforge_bio::AlignMode::Auto),
            refine_rounds: self.refine_rounds,
            matrix: seqforge_bio::SubMatrix::Nucleotide,
            circular_reference: false,
        }
    }

    /// The scoring options for a protein alignment.
    pub fn protein_params(&self) -> seqforge_bio::AlignParams {
        seqforge_bio::AlignParams {
            matrix: seqforge_bio::SubMatrix::parse(&self.protein_matrix)
                .filter(|m| m.molecule().is_protein())
                .unwrap_or(seqforge_bio::SubMatrix::Blosum62),
            gap_open: self.protein_gap_open,
            gap_extend: self.protein_gap_extend,
            ..self.params()
        }
    }

    /// The consensus options these settings describe.
    pub fn consensus(&self) -> seqforge_bio::ConsensusOpts {
        seqforge_bio::ConsensusOpts {
            threshold: if self.consensus_threshold > 0.0 && self.consensus_threshold <= 1.0 {
                self.consensus_threshold
            } else {
                0.5
            },
            ambiguity_codes: self.consensus_ambiguity,
        }
    }

    /// How a new alignment is drawn. A symbol setting that is not one character falls
    /// back to the built-in symbol (`space` stands for a blank).
    pub fn view(&self) -> seqforge_bio::AlnView {
        let base = seqforge_bio::AlnView::default();
        let sym = |s: &str, fallback: char| -> char {
            if s.eq_ignore_ascii_case("space") {
                return ' ';
            }
            let mut it = s.chars();
            match (it.next(), it.next()) {
                (Some(c), None) if !c.is_control() => c,
                _ => fallback,
            }
        };
        seqforge_bio::AlnView {
            // 0 fits the window.
            columns_per_line: if self.columns_per_line == 0 { 0 } else { self.columns_per_line.clamp(10, 1000) },
            show_names: self.show_names,
            show_ruler: self.show_ruler,
            show_numbers: self.show_numbers,
            show_match_line: self.show_match_line,
            show_consensus: self.show_consensus,
            colour_bases: self.colour_bases,
            shade_conservation: self.shade_conservation,
            dots_for_matches: self.dots_for_matches,
            match_symbol: sym(&self.match_symbol, base.match_symbol),
            similar_symbol: sym(&self.similar_symbol, base.similar_symbol),
            mismatch_symbol: sym(&self.mismatch_symbol, base.mismatch_symbol),
            gap_symbol: sym(&self.gap_symbol, base.gap_symbol),
            conserved_symbol: sym(&self.conserved_symbol, base.conserved_symbol),
            dot_symbol: sym(&self.dot_symbol, base.dot_symbol),
            ..base
        }
    }
}

#[cfg(test)]
mod protein_tests {
    use super::*;

    #[test]
    fn the_properties_options_default_to_bjellqvist_and_round_trip() {
        let d = PropertiesSettings::default();
        assert_eq!((d.pk_scale.as_str(), d.ph, d.monoisotopic), ("Bjellqvist", 7.0, false));
        assert!(d.show_selection && d.show_extra && d.show_names);
        // Written and read back, with the enum words.
        let mut s = Settings::default();
        s.protein.properties.pk_scale = "EMBOSS".into();
        s.protein.properties.extinction = ExtinctionShow::Reduced;
        s.protein.properties.composition = CompositionShow::Percent;
        let text = toml::to_string(&s).unwrap();
        assert!(text.contains("extinction = \"reduced\"") && text.contains("composition = \"percent\""));
        let back: Settings = toml::from_str(&text).unwrap();
        assert_eq!(back.protein.properties, s.protein.properties);
        // A settings file from before these options existed still loads, with defaults.
        let old: Settings = toml::from_str("[protein]
colour_scheme = \"rasmol\"
").unwrap();
        assert_eq!(old.protein.properties, PropertiesSettings::default());
        // The numbering options: off, with domain names, by default.
        let n = NumberingSettings::default();
        assert_eq!((n.default_mode.as_str(), n.show_regions), ("off", true));
        let eu: Settings = toml::from_str("[protein.numbering]
default_mode = \"eu\"
").unwrap();
        assert_eq!(eu.protein.numbering.default_mode, "eu");
        assert!(eu.protein.numbering.show_regions);
        // A partial section keeps the rest at their defaults.
        let part: Settings = toml::from_str("[protein.properties]
ph = 7.4
").unwrap();
        assert_eq!(part.protein.properties.ph, 7.4);
        assert_eq!(part.protein.properties.pk_scale, "Bjellqvist");
    }
}

