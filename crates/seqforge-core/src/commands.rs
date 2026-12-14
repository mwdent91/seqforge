use std::path::PathBuf;

use clap::Subcommand;
use serde::{Deserialize, Serialize};
use thiserror::Error;

use crate::span::Span;
use crate::{
    Annotations, Buffer, CutSite, Document, FeatureId, MethylContext, MethylState, Primer,
    PrimerId, SearchHit, Selection, Strand, Topology, View, ViewId, ViewSelection,
};

fn default_methyl_dam() -> bool {
    true
}

fn default_methyl_dcm() -> bool {
    true
}

// ── File commands ─────────────────────────────────────────────────────────────

// ── Document target ───────────────────────────────────────────────────────────

/// Which document a request addresses.
///
/// Every verb operates on exactly one document, and there are three ways to say
/// which: the session's active view (the default, and the only one that existed
/// before), a specific open view, or a file on disk. Routing follows this —
/// a request naming only a path can run in the calling process, one naming
/// session state must reach the session that owns it (ROADMAP decision 27).
///
/// Two `Option`s rather than an enum because `clap` cannot flatten an enum into
/// a subcommand's arguments. The illegal state (both set) is rejected by `clap`
/// via `conflicts_with` on the command line and by [`Target::kind`] on the wire,
/// so it cannot reach a handler either way.
///
/// Flattened in both derives, so `{"method":"goto","view":3}` is unchanged on
/// the wire and `--in` is purely additive.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize, clap::Args)]
pub struct Target {
    /// Operate on this open document (a `ViewId` from `buffers`).
    #[arg(long)]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub view: Option<ViewId>,
    /// Operate on this file instead of a session document. The file is opened
    /// into the workspace; in a GUI that reuses an already-open buffer.
    #[arg(long = "in", value_name = "PATH", conflicts_with = "view")]
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<PathBuf>,
}

/// The resolved form of a [`Target`] — what the two `Option`s actually mean.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum TargetKind<'a> {
    Active,
    View(ViewId),
    Path(&'a std::path::Path),
}

impl Target {
    /// Address the session's active view.
    pub fn active() -> Self {
        Self::default()
    }

    /// Address a specific open view.
    pub fn view(id: ViewId) -> Self {
        Self {
            view: Some(id),
            path: None,
        }
    }

    /// Address a file on disk.
    pub fn path(p: impl Into<PathBuf>) -> Self {
        Self {
            view: None,
            path: Some(p.into()),
        }
    }

    /// What this target means. Errors if both fields are set — `clap` prevents
    /// that on the command line, but a hand-written socket payload could carry
    /// both, and silently preferring one would be a wrong answer.
    pub fn kind(&self) -> Result<TargetKind<'_>, DispatchError> {
        match (self.view, &self.path) {
            (Some(_), Some(_)) => Err(DispatchError::InvalidInput(
                "a request names both --view and --in; they are mutually exclusive".into(),
            )),
            (Some(v), None) => Ok(TargetKind::View(v)),
            (None, Some(p)) => Ok(TargetKind::Path(p)),
            (None, None) => Ok(TargetKind::Active),
        }
    }

    /// Whether this target can be served without a running session.
    pub fn is_path(&self) -> bool {
        self.view.is_none() && self.path.is_some()
    }
}

// ── Errors ────────────────────────────────────────────────────────────────────

#[derive(Debug, Error)]
pub enum DispatchError {
    /// Operation targeted "the active view" but none is active.
    #[error("no active view")]
    NoActiveView,
    /// Operation targeted a specific view by id but it was not found
    /// (e.g. closed between the agent's enumeration and dispatch).
    #[error("view {0} not found")]
    ViewNotFound(crate::ViewId),
    /// A `RwLock` on the buffer was poisoned by a panicking writer.
    /// Practically never observed in the single-threaded UI path; here for
    /// completeness once background tasks land.
    #[error("buffer lock was poisoned")]
    PoisonedLock,
    #[error("position {position} is out of range (sequence length: {seq_len})")]
    OutOfRange { position: usize, seq_len: usize },
    #[error("`{0}` is not yet implemented")]
    Unimplemented(&'static str),
    #[error("bio operation failed: {0}")]
    BioError(String),
    /// A command argument was malformed (e.g. a non-IUPAC base, an empty
    /// paste, a feature index past the end). Distinct from `OutOfRange`
    /// (sequence-position bounds) and `BioError` (a bio op that ran but failed).
    #[error("invalid input: {0}")]
    InvalidInput(String),
    /// A `Save` was blocked because the file changed on disk since it was
    /// loaded/last saved (external-change guard). CLI/agent callers can retry
    /// with `--force`; the GUI raises an Overwrite/Reload/Cancel modal.
    #[error("file changed on disk since load: {0} (re-run with --force to overwrite)")]
    SaveConflict(String),
}

// ── Typed request/response schema ─────────────────────────────────────────────

/// Typed request variants. Serde tag = `"method"` so the JSON wire shape is
/// `{"method":"goto","position":100}` — compatible with JSON-RPC 2.0 framing
/// where method + params are merged into this envelope.
///
/// **View targeting** (Stage 2.5d). View-scoped variants (`GoTo`,
/// `Find`, `Enzymes`) accept an optional `view: ViewId` field. When
/// `None`, the request operates on the active view (default
/// behavior). When `Some(vid)`, the request is dispatched against
/// that specific view, returning `DispatchError::ViewNotFound` if the
/// view has been closed since the agent enumerated it. There is
/// intentionally no pane targeting — panes are a layout concept
/// owned by the dock, not addressable identity.
/// How an `Enzymes` request mutates `view.active_enzymes` (the source of
/// truth). The resulting `cut_sites` are always re-derived from the new set
/// via `find_cut_sites`, so all three ops share one rendering path.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, clap::ValueEnum)]
#[serde(rename_all = "snake_case")]
pub enum EnzymeOp {
    /// Replace the active set with the query's result (the historical
    /// behavior; empty / `none` / `clear` query thus clears all).
    #[default]
    Set,
    /// Union the query's result into the current active set.
    Add,
    /// Remove the query's result from the current active set.
    Remove,
}

fn default_common_kind() -> String {
    "misc_feature".to_string()
}

fn default_min_identity() -> f64 {
    0.90
}

fn default_min_protein_identity() -> f64 {
    0.95
}

fn default_codon_table() -> String {
    "human".to_string()
}

fn default_reverse_method() -> String {
    "most".to_string()
}

fn default_dna_format() -> String {
    "gb".to_string()
}

fn default_align_format() -> String {
    "fasta".to_string()
}

fn default_alignment_save_format() -> String {
    "sfaln".to_string()
}

/// The shown cut site a `select-cut` token names: `ENZYME`, or `ENZYME@POS` with
/// `POS` the 1-based start of the recognition sequence.
fn find_cut<'a>(sites: &'a [CutSite], token: &str) -> Result<&'a CutSite, DispatchError> {
    let token = token.trim();
    let (name, pos) = match token.split_once('@') {
        Some((n, p)) => {
            let p: usize = p.trim().parse().ok().filter(|p| *p >= 1).ok_or_else(|| {
                DispatchError::InvalidInput(format!(
                    "bad cut {token:?}: after `@` give the 1-based position of the site"
                ))
            })?;
            (n.trim(), Some(p - 1))
        }
        None => (token, None),
    };
    let matching: Vec<&CutSite> = sites
        .iter()
        .filter(|s| s.enzyme.eq_ignore_ascii_case(name))
        .collect();
    match (pos, matching.as_slice()) {
        (_, []) => Err(DispatchError::InvalidInput(format!(
            "no {name} site is shown on this sequence (show the enzyme first: `enzymes {name}`)"
        ))),
        (Some(p), _) => matching
            .iter()
            .find(|s| s.recognition.start == p)
            .copied()
            .ok_or_else(|| {
                DispatchError::InvalidInput(format!("{name} has no site starting at {}", p + 1))
            }),
        (None, [one]) => Ok(one),
        (None, many) => Err(DispatchError::InvalidInput(format!(
            "{name} cuts {} times; name one: {}",
            many.len(),
            many.iter()
                .map(|s| format!("{name}@{}", s.recognition.start + 1))
                .collect::<Vec<_>>()
                .join(", ")
        ))),
    }
}

fn default_primer_mismatches() -> usize {
    1
}

fn default_primer_footprint() -> usize {
    14
}

fn default_frame() -> usize {
    1
}
fn default_min_aa() -> usize {
    30
}

#[derive(Debug, Clone, Serialize, Deserialize, Subcommand)]
// The verbs are wire types read once and passed by value: boxing the big ones would only
// complicate every match on them.
#[allow(clippy::large_enum_variant)]
#[serde(tag = "method", rename_all = "snake_case")]
pub enum ViewerRequest {
    /// Open a sequence file in the viewer.
    Open { path: PathBuf },
    /// Close the current document.
    Close,
    /// Close every open tab, or with `--others` every tab but the one in front (the tab's
    /// right-click Close All / Close Others). A document with unsaved changes is not closed
    /// silently: the first one asks (Save / Discard / Cancel) and the rest stay open.
    CloseAll {
        /// Keep the tab in front.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        others: bool,
    },
    /// List the open documents (index, path, dirty, active).
    Buffers,
    /// Focus an open document by handle — a 1-based index (from `buffers`) or a
    /// path / file basename. The GUI equivalent is clicking a document tab.
    Focus { target: String },
    /// Navigate to a sequence position (1-based).
    #[serde(rename = "goto")]
    #[command(name = "goto")]
    GoTo {
        position: usize,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Select a range of the sequence: bases `[start, end)` (0-based, half-open,
    /// like `cut`/`copy`), or the whole sequence with `--all`. `start == end`
    /// places a caret. With `--invert`, selects everything the current selection does not
    /// (nothing selected inverts to the whole sequence). The GUI equivalent is dragging a
    /// range, Edit → Select All or Edit → Invert Selection.
    Select {
        /// 0-based start of the range.
        #[arg(required_unless_present_any = ["all", "invert", "clear"], conflicts_with_all = ["all", "invert", "clear"])]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the range.
        #[arg(required_unless_present_any = ["all", "invert", "clear"], conflicts_with_all = ["all", "invert", "clear"])]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Select the whole sequence.
        #[arg(long, conflicts_with_all = ["invert", "clear"])]
        #[serde(default)]
        all: bool,
        /// Deselect: drop the selection (a caret stays where its moving end was) and the
        /// highlights on the sequence (Find hits, a region shown from the Antibody Properties tab).
        #[arg(long, conflicts_with = "invert")]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        clear: bool,
        /// Select what the current selection leaves out. On a circular sequence that is the
        /// arc from the selection's end round to its start; on a linear one the selection
        /// must touch an end of the sequence (a selection in the middle has two complements).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        invert: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Select a restriction cut site, or the fragment between two. Name the cut as
    /// an enzyme (`EcoRI`) or, when it cuts more than once, `EcoRI@123` (the
    /// 1-based start of the site's recognition sequence). With `--to`, the selection
    /// runs from the first cut to the second **on both strands**: the top strand
    /// between the two top-strand cuts and the bottom strand between the two
    /// bottom-strand cuts. Overhangs make the two uneven on purpose, so copying the
    /// bottom strand gives exactly the fragment's other strand. The enzymes must be
    /// shown on the view (see `enzymes`). The GUI equivalent is clicking a cut site,
    /// then Shift-clicking another (on the sequence or in the Enzymes pane).
    SelectCut {
        /// The first cut: `ENZYME` or `ENZYME@POS`.
        from: String,
        /// The second cut, in the same form.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        to: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Search for a sequence pattern (IUPAC; forward + reverse complement).
    Find {
        pattern: String,
        #[arg(short, long, default_value = "0")]
        #[serde(default)]
        mismatches: u8,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Step to the next hit of the last `find` (or the previous one with `--back`), wrapping round
    /// at the ends. The hit is selected and scrolled to; the answer says which one it is (`index`
    /// of `count`). From a selection that is not a hit it goes to the first hit after it. The GUI
    /// equivalent is Enter or Find in the Find bar (Shift+Enter, or the arrows, for the previous).
    FindNext {
        /// Go to the previous hit instead.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        back: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Show restriction cut sites. `query` is a free-text expression accepted
    /// by `seqforge_bio::parse_enzyme_query`: a preset keyword (`unique`,
    /// `unique and dual`, `non-cutters`), `all`, `none`/`clear`, or a
    /// whitespace/comma-separated list of enzyme names.
    Enzymes {
        /// Raw query string. For `set`, empty / `none` / `clear` drops all
        /// sites; for `add` / `remove` it names the enzymes to union/subtract.
        #[arg(default_value = "")]
        query: String,
        /// Set (replace, default), add, or remove against the active set.
        #[arg(long, value_enum, default_value_t = EnzymeOp::Set)]
        #[serde(default)]
        op: EnzymeOp,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
        /// Dam methylation active on this molecule (default: on — standard *E. coli* prep).
        #[arg(long, default_value_t = true)]
        #[serde(default = "default_methyl_dam")]
        dam: bool,
        /// Dcm methylation active on this molecule (default: on).
        #[arg(long, default_value_t = true)]
        #[serde(default = "default_methyl_dcm")]
        dcm: bool,
        /// CpG methylation active on this molecule (default: off).
        #[arg(long, default_value_t = false)]
        #[serde(default)]
        cpg: bool,
    },

    // ── Enzyme lists (config-scoped: they name no document) ───────────────
    //
    // Custom enzyme lists and the default enzyme set live in `enzymes.toml` in
    // the config directory. Every face — Settings dialog, Cut-sites tab, CLI,
    // socket — edits them through these four verbs.
    /// List the saved custom enzyme lists and the default (a list name or a
    /// built-in preset such as `golden gate`) that new views open with.
    EnzymeLists,
    /// Create or replace a custom enzyme list. Give the enzyme names, or
    /// `--from-view` to save the enzymes currently shown in a view.
    EnzymeListSave {
        /// List name (quote it if it has spaces).
        name: String,
        /// Enzyme names (REBASE spelling; case-insensitive).
        #[arg(conflicts_with = "from_view")]
        #[serde(default)]
        enzymes: Vec<String>,
        /// Save the enzymes currently shown in the target view instead.
        #[arg(long)]
        #[serde(default)]
        from_view: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Delete a custom enzyme list (clears the default if it was the default).
    EnzymeListDelete {
        /// The list to delete.
        name: String,
    },
    /// Set what new views open with: a custom list name or a built-in preset
    /// (`unique`, `unique and dual`, `golden gate`, `moclo`, `type iis`, `all`).
    /// `--clear` (or no name) means "show no enzymes by default".
    EnzymeDefault {
        /// A list name or preset keyword.
        name: Option<String>,
        /// Clear the default.
        #[arg(long, conflicts_with = "name")]
        #[serde(default)]
        clear: bool,
    },

    // ── Common features (a config-scoped library; detection is per document) ──
    //
    // A library of well-known elements (promoters, terminators, tags, markers,
    // origins, …) as `name, sequence, translation, kind, note`. The shipped
    // entries are built in; the user's own live in `common_features.csv` in the
    // config directory. Every face — the Features → Common Features dialog,
    // CLI, socket — browses, extends and applies it through these four verbs.
    /// Browse the common-features library (built-in plus your own). Filter with
    /// a text query (matches name, kind and note) and/or `--kind`.
    CommonFeatures {
        /// Only entries whose name, kind or note contains this text.
        query: Option<String>,
        /// Only entries of this GenBank feature kind (e.g. `promoter`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        kind: Option<String>,
        /// Include each entry's sequence and translation (large).
        #[arg(long)]
        #[serde(default)]
        full: bool,
    },
    /// Add an entry to your own common-features library. The name is one or two
    /// words; a `CDS` (or `--coding` entry) gets its protein translation
    /// computed, and is then matched by protein rather than by nucleotides.
    CommonFeatureAdd {
        /// One or two words; becomes the feature's label.
        #[arg(long)]
        name: String,
        /// The sequence, 5'→3' (`ACGTN`; whitespace and digits are ignored).
        #[arg(long)]
        sequence: String,
        /// GenBank feature kind: `CDS`, `promoter`, `terminator`, `rep_origin`,
        /// `enhancer`, `polyA_signal`, `RBS`, `misc_feature`, …
        #[arg(long, default_value = "misc_feature")]
        #[serde(default = "default_common_kind")]
        kind: String,
        /// One-sentence description.
        #[arg(long, default_value = "")]
        #[serde(default)]
        note: String,
        /// Treat a non-`CDS` entry as protein-coding (a tag or peptide): detect
        /// it by translation. Implied for `CDS`.
        #[arg(long)]
        #[serde(default)]
        coding: bool,
    },
    /// Change a common-features entry: only the fields you pass change (a new name,
    /// sequence, kind, note, or the protein-coding flag). The result is validated
    /// exactly like `common-feature-add`. Editing a built-in entry saves your own
    /// version of it (same name, which cannot change); `common-feature-remove`
    /// restores the original.
    CommonFeatureEdit {
        /// The entry to change (its current name).
        name: String,
        /// Rename it (one or two words).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        new_name: Option<String>,
        /// Replace the sequence, 5'→3'.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        sequence: Option<String>,
        /// Change the GenBank feature kind.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        kind: Option<String>,
        /// Replace the description.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
        /// Detect by protein translation (`true`) or by nucleotides (`false`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        coding: Option<bool>,
    },
    /// Remove one of your own common-features entries. For your edited version of a
    /// built-in entry this restores the original; a built-in you never edited has
    /// nothing to remove.
    CommonFeatureRemove {
        /// The entry's name.
        name: String,
    },
    /// Detect common features in a document: match the library against the
    /// sequence, both strands, circular-aware. Coding entries match by protein
    /// (so codon choice does not matter; point mutants are tolerated down to
    /// `--min-protein-identity`); everything else matches by nucleotides within
    /// `--min-identity`. With `--add`, the hits that are not already annotated
    /// are added to the document as features (one undo step).
    DetectFeatures {
        /// Minimum nucleotide identity for non-coding entries (0.0–1.0).
        #[arg(long, default_value_t = 0.90)]
        #[serde(default = "default_min_identity")]
        min_identity: f64,
        /// Minimum amino-acid identity for coding entries (1.0 = exact
        /// translation).
        #[arg(long, default_value_t = 0.95)]
        #[serde(default = "default_min_protein_identity")]
        min_protein_identity: f64,
        /// Only report these kinds (repeatable), e.g. `--kind promoter`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        kind: Vec<String>,
        /// Report every match instead of only the best of near-identical
        /// same-kind hits at one locus.
        #[arg(long)]
        #[serde(default)]
        all: bool,
        /// Add the hits that are not already annotated to the document.
        #[arg(long)]
        #[serde(default)]
        add: bool,
        /// With `--add`: only add these hits (repeatable) — a feature name, or
        /// `Name@START` (0-based start) to pick one of several occurrences.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        only: Vec<String>,
        /// With `--add`: also add hits that duplicate an existing feature.
        #[arg(long)]
        #[serde(default)]
        include_annotated: bool,
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },

    // ── Common primers (a config-scoped library; it names no document) ────
    //
    // Well-known oligos (T7, M13, pGEX, CMV…) as `name, sequence, note`. The
    // shipped entries are built in; the user's own live in `common_primers.csv`
    // in the config directory. The Primers → Common Primers… dialog, the CLI and
    // the socket browse, extend and apply it through these verbs.
    /// Browse the common-primers library (built-in plus your own). A text query
    /// matches name and note.
    CommonPrimers {
        /// Only entries whose name or note contains this text.
        query: Option<String>,
        /// Include each entry's sequence.
        #[arg(long)]
        #[serde(default)]
        full: bool,
    },
    /// Add a primer to your own common-primers library.
    CommonPrimerAdd {
        /// What the primer is called on a sequence.
        #[arg(long)]
        name: String,
        /// The oligo, 5'→3' (IUPAC bases; whitespace and digits are ignored).
        #[arg(long)]
        sequence: String,
        /// One-sentence description.
        #[arg(long, default_value = "")]
        #[serde(default)]
        note: String,
    },
    /// Change a common-primers entry: only the fields you pass change. Editing a
    /// built-in primer saves your own version of it (same name, which cannot
    /// change); `common-primer-remove` restores the original.
    CommonPrimerEdit {
        /// The entry to change (its current name).
        name: String,
        /// Rename it.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        new_name: Option<String>,
        /// Replace the oligo.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        sequence: Option<String>,
        /// Replace the description.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
    },
    /// Remove one of your own common-primers entries. For your edited version of a
    /// built-in primer this restores the original; a built-in you never edited has
    /// nothing to remove.
    CommonPrimerRemove {
        /// The entry's name.
        name: String,
    },
    /// Find the common primers in a document: every library oligo that anneals
    /// to the sequence, both strands, circular-aware, with its 3' end intact.
    /// With `--add`, the ones not already on the document are added to it as
    /// primers bound where they were found (one undo step).
    DetectPrimers {
        /// Most mismatches tolerated across the annealing footprint.
        #[arg(long, default_value_t = 1)]
        #[serde(default = "default_primer_mismatches")]
        max_mismatches: usize,
        /// Shortest annealing footprint accepted, in bases (a 5' tail is allowed).
        #[arg(long, default_value_t = 14)]
        #[serde(default = "default_primer_footprint")]
        min_footprint: usize,
        /// With `--add`: only add these (repeatable) — a primer name, or
        /// `Name@START` (0-based start) to pick one of several sites.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        only: Vec<String>,
        /// Add the hits that are not already on the document to it.
        #[arg(long)]
        #[serde(default)]
        add: bool,
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },

    // ── Feature kinds (a config-scoped table; they name no document) ──────
    //
    // The registry of feature kinds: each GenBank key's display name, default
    // colors and whether it translates. The table is `feature_kinds.csv` in the
    // config directory; the Features → Edit Feature Kinds dialog, the CLI and the
    // socket all edit it through these four verbs. A few *system* kinds (`CDS`,
    // `gene`, `source`, `misc_feature`) can only be recoloured.
    /// List the feature kinds: key, name, default colors, translatable, system.
    FeatureKinds,
    /// Add a feature kind, or edit one: only the fields you pass change. A new
    /// kind needs a `--name`. A system kind accepts only `--color` /
    /// `--color-light`.
    FeatureKindSet {
        /// GenBank feature key (letters, digits, `_ ' -`).
        #[arg(long)]
        key: String,
        /// Display name.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Default color on dark themes, `#RRGGBB`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        color: Option<String>,
        /// Default color on light themes, `#RRGGBB`; empty or `none` = same as
        /// `--color`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        color_light: Option<String>,
        /// Translate features of this kind under their bar.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        translates: Option<bool>,
    },
    /// Remove a feature kind (system kinds cannot be removed). Features that
    /// carry it keep their key and draw in the fallback color.
    FeatureKindRemove {
        /// The kind's key.
        key: String,
    },
    /// Restore the shipped feature-kinds table, discarding your changes to it.
    FeatureKindsReset,
    /// List the known Fc / constant-region mutations, the engineering sets (patterns) and the
    /// categories the `mutations` verb names things by. The tables are the antibody
    /// pipeline's CSVs, shipped; changing one (`fc-mutation-set`) writes your own copy of that
    /// file into the config directory.
    FcMutations,
    /// Add a row to one of the three tables (`--table mutation`, `pattern` or `category`), or
    /// change one: only the fields you pass change. A mutation is named by wild-type residue,
    /// EU number and new residue (`L234A`; `del447` for a deletion) and needs a `--category`;
    /// a pattern needs `--mutations` (`L234A|L235A`); a category has `--order` and a
    /// `--color-hint`.
    FcMutationSet {
        /// `mutation`, `pattern` or `category`.
        #[arg(long)]
        table: String,
        /// The row's name.
        #[arg(long)]
        name: String,
        /// A mutation's category (it must exist).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        category: Option<String>,
        /// A pattern's mutations, joined by `|`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mutations: Option<String>,
        /// One sentence on what a mutation or set is for.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        description: Option<String>,
        /// Where a category sorts.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        order: Option<u32>,
        /// A category's color word.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        color_hint: Option<String>,
    },
    /// Remove a row from one of the three tables. A category that mutations use cannot be
    /// removed.
    FcMutationRemove {
        /// `mutation`, `pattern` or `category`.
        #[arg(long)]
        table: String,
        /// The row's name.
        #[arg(long)]
        name: String,
    },
    /// Restore the shipped Fc mutation tables: all three, or one with `--table`.
    FcMutationsReset {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        table: Option<String>,
    },
    /// List the **reference constant regions** the numbering of an antibody's constant domains
    /// finds a chain's isotype and species by (human and mouse IgG, κ and λ come with the
    /// program): name, chain, which family numbers it and the sequence. The table is the
    /// shipped one until you change it (`constant-reference-set`), then your
    /// `constant_references.csv`.
    ConstantReferences,
    /// Add a reference constant region, or change one: only the fields you pass change. A new
    /// one needs a `--chain` (`heavy` or `light`) and a `--sequence` (its constant domains: CH1,
    /// hinge, CH2, CH3 for a heavy chain, CL for a light one); a light chain also needs
    /// `--via kappa` or `lambda`. `--via` names the family that gives it its numbers: `heavy`
    /// (EU, through human IgG1), `kappa`, `lambda`, or `none` (found but not numbered). Its
    /// numbers come from aligning it to that family's defining reference, so a hinge that
    /// differs a lot gets a best-effort numbering.
    ConstantReferenceSet {
        /// The reference's name: `species isotype`, such as `rat IgG2a`.
        #[arg(long)]
        name: String,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        chain: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        via: Option<String>,
        /// The amino-acid sequence.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        sequence: Option<String>,
    },
    /// Remove a reference constant region from your table (human IgG1, human kappa and human
    /// lambda 1 give the numbers to the rest and stay).
    ConstantReferenceRemove {
        /// The reference's name.
        name: String,
    },
    /// Restore the shipped reference constant regions, discarding your changes to them.
    ConstantReferencesReset,
    /// List every keyboard shortcut: the command, its key combination now, the one it comes
    /// with, and whether you changed it. Commands with no combination are listed too (a few,
    /// like Copy and Undo, are fixed and say so). The same table is Settings, Keyboard.
    Keybindings,
    /// Give a command a key combination, or take it away (`none`). The menus show whatever you
    /// set, and a command with no combination shows none. A combination another command already
    /// uses is refused. Combinations are `cmd+shift+f`, `alt+1`, `f5`, `escape` (`cmd` is Ctrl on
    /// Windows and Linux and Command on a Mac).
    KeybindingSet {
        /// The command's id, as `keybindings` lists it.
        id: String,
        /// The key combination, or `none` for no shortcut.
        chord: String,
    },
    /// Put a command's shortcut back to the one it comes with, or all of them (no id).
    KeybindingReset {
        /// The command's id; omit to reset every command.
        id: Option<String>,
    },
    /// List the liability rules `liabilities` applies: id, class, motif and the severity
    /// in a CDR, a framework and a constant domain. The table is the shipped one until you
    /// change it (`liability-rule-set`), then your `liability_rules.csv`.
    LiabilityRules,
    /// Add a liability rule, or change one: only the fields you pass change. A new rule
    /// needs `--class` and `--motif`; omitted severities start at `medium`. A motif is
    /// residues, `X` (any), `[ST]` (one of), `[^P]` (none of), `^` / `$` at the ends.
    LiabilityRuleSet {
        /// The rule's id.
        #[arg(long)]
        id: String,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        class: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        motif: Option<String>,
        /// Severity in a CDR: `none`, `info`, `low`, `medium` or `high`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cdr: Option<String>,
        /// Severity in a framework (and outside any numbered domain).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        framework: Option<String>,
        /// Severity in a constant domain.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        constant: Option<String>,
        /// One sentence on why it matters.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
    },
    /// Remove a liability rule from your table.
    LiabilityRuleRemove {
        /// The rule's id.
        id: String,
    },
    /// Restore the shipped liability rules, discarding your changes to them.
    LiabilityRulesReset,
    /// List the motif rules `motifs` looks for in any protein: id, class, pattern and a
    /// note. The table is the shipped one (N-glycosylation sequons, protease sites, affinity
    /// tags...) until you change it (`motif-rule-set`), then your `motif_rules.csv`.
    MotifRules,
    /// Add a motif rule, or change one: only the fields you pass change. A new rule needs
    /// `--class` and `--motif`. A motif is residues, `X` (any), `[ST]` (one of), `[^P]` (none
    /// of), `^` / `$` at the ends.
    MotifRuleSet {
        /// The rule's id.
        #[arg(long)]
        id: String,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        class: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        motif: Option<String>,
        /// One sentence on what it is.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
    },
    /// Remove a motif rule from your table.
    MotifRuleRemove {
        /// The rule's id.
        id: String,
    },
    /// Restore the shipped motif rules, discarding your changes to them.
    MotifRulesReset,
    /// List the **antibody regions** `antibody-regions` looks for: id, class, numbering scheme,
    /// chain, the spec (positions and/or patterns) and a note. The table is the shipped one (Protein A,
    /// FcRn and Fc-gamma receptor sites...) until you change it (`antibody-region-set`), then your
    /// `antibody_regions.csv`.
    AntibodyRegionRules,
    /// Add an antibody region, or change one: only the fields you pass change. A new region needs
    /// `--scheme` and `--spec`. The spec lists terms separated by commas or spaces: `I253` (this
    /// residue at this position), `253` (a position), `234-239` (a range of positions),
    /// `N[^P][ST]@297-299` (a motif inside a window of positions) or `HEALHNHY` (a motif anywhere).
    AntibodyRegionSet {
        /// The region's id.
        #[arg(long)]
        id: String,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        class: Option<String>,
        /// The numbering the positions are in: eu, imgt, kabat, chothia, martin or aho.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scheme: Option<String>,
        /// H, L, or empty for either chain.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        chain: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        spec: Option<String>,
        /// One sentence on what it is.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
    },
    /// Remove an antibody region from your table.
    AntibodyRegionRemove {
        /// The region's id.
        id: String,
    },
    /// Restore the shipped antibody regions, discarding your changes to them.
    AntibodyRegionsReset,
    /// Put one settings table's CSV file back to the table the program ships, rewriting the file
    /// whole and discarding every change made to it. `table` is the table's title or file name:
    /// `Liability rules`, `motif_rules.csv`, `fc_mutation_patterns`, `peptide_residues`, …
    ConfigCsvRestore {
        /// Which table: its title or its file name (with or without `.csv`).
        #[arg(long)]
        table: String,
    },

    // ── Themes (config-scoped: they name no document) ─────────────────────
    //
    // A theme is a file in `themes/`: the colors (including the interface
    // colors) **and** the look-and-feel settings (`[view.*]`: text sizes,
    // spacing, sequence view, map). One file carries the whole look, so it can be
    // copied to another machine and chosen there.
    /// List the themes (built-in and yours) and which one is active.
    Themes,
    /// Save the look as a new theme: the colors and view settings of a theme
    /// (default: the active one), under a new name, ready to choose or share.
    ThemeSave {
        /// Name of the new theme (letters, digits, spaces, `_` `-`).
        name: String,
        /// Copy this theme instead of the active one.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        from: Option<String>,
    },
    /// Delete one of your themes (the built-in ones cannot be deleted).
    ThemeDelete {
        /// The theme's name.
        name: String,
    },
    /// Write a theme (default: the active one) as one portable file.
    ThemeExport {
        /// Where to write it (`.toml`).
        path: PathBuf,
        /// Export this theme instead of the active one.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        theme: Option<String>,
    },
    /// Add a theme from a file made by `theme-export` (or by hand). It is
    /// checked first; a bad key or value changes nothing.
    ThemeImport {
        /// The theme file.
        path: PathBuf,
        /// Name to give it (default: the file's name).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
    },

    // ── App configuration (config-scoped: they name no document) ──────────
    //
    // The Settings dialog's every setting, from the command line. Keys are dotted
    // paths: plain keys are `settings.toml` (`font.sequence_size`,
    // `editor.label_overflow`, `theme`, …); keys starting `colors.` are a theme's
    // palette (`colors.bases.A`, `colors.ui.cut_site`, `colors.features.cds`, …).
    /// List configuration keys with their current values. With neither flag,
    /// lists everything; `--settings` / `--colors` narrow it. `--theme` picks
    /// which theme's colors (default: the active theme).
    ConfigList {
        /// Only the `settings.toml` keys.
        #[arg(long)]
        #[serde(default)]
        settings: bool,
        /// Only a theme's `colors.*` keys.
        #[arg(long)]
        #[serde(default)]
        colors: bool,
        /// Theme whose colors to list (default: the active theme).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        theme: Option<String>,
    },
    /// Show one configuration key (e.g. `font.sequence_size`, `colors.bases.A`).
    ConfigGet {
        key: String,
        /// Theme for a `colors.*` key (default: the active theme).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        theme: Option<String>,
    },
    /// Set one configuration key. Colors are `#RRGGBB` or `#RRGGBBAA`; numbers
    /// and booleans are written plainly. Rejected values change nothing.
    ConfigSet {
        key: String,
        value: String,
        /// Theme for a `colors.*` key (default: the active theme).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        theme: Option<String>,
    },
    /// Put one key back to its built-in default (the ↺ button in Settings).
    ConfigReset {
        key: String,
        /// Theme for a `colors.*` key (default: the active theme).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        theme: Option<String>,
    },
    /// Apply a nucleotide color scheme to A/T/G/C: `monochrome`, `gc-content`,
    /// `purine-pyrimidine` or `sanger` (Settings → Appearance → Color scheme).
    ConfigScheme {
        name: String,
        /// Theme to recolour (default: the active theme).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        theme: Option<String>,
    },
    /// Show or hide the app's panels — the Window menu's Files, Inspector, Minimap
    /// and Terminal entries. Only the options you pass change; the response
    /// reports all four. Needs the running app (layout is live window state).
    Panels {
        /// The Files browser on the left.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        files: Option<bool>,
        /// The Inspector on the right.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        inspector: Option<bool>,
        /// The minimap overview on the right.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        minimap: Option<bool>,
        /// The terminal (command line) at the bottom.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        terminal: Option<bool>,
    },
    /// Show a file or folder in the system file manager (Explorer, Finder, …) — the Files
    /// pane's right-click **Open in file explorer**. A file is selected in its folder.
    /// Needs the running app's machine (it opens a window there).
    Reveal {
        /// The file or folder.
        path: String,
    },
    /// Work on files from the Files pane's menus. `--action` is `open-folder` (browse `path` in the
    /// Files pane), `duplicate` (a copy beside it, named `--to` or "name copy.ext"), `rename`
    /// (`--to` the new name, in the same folder), `move` or `copy` (`--to` the destination folder;
    /// copy leaves the original) or `delete` (to the Recycle Bin / Trash) or `convert` (a GenBank or FASTA file to SeqForge's own `.sfdna` / `.sfpro`
    /// beside it, never overwriting). Open and save go through `open` and `save-as`.
    /// Needs the running app.
    Files {
        /// open-folder | duplicate | rename | move | copy | delete | convert
        action: String,
        /// The file or folder the action is on.
        path: String,
        /// The new name (rename, duplicate) or destination folder (move, copy).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        to: Option<String>,
    },
    /// Show or hide the translation and feature layers of a *live* view — the
    /// Translations, Primers, Enzymes and Features menus' switches. Only the options
    /// you pass change. Needs the running app (this is per-view display state, not a
    /// saved setting).
    Display {
        /// Reading-frame lanes: a comma list such as `+1,-2`, `all` or `none`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        frames: Option<String>,
        /// Translate every CDS feature under its bar.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cds: Option<bool>,
        /// Show all ORFs (in all frames when no frame lane is chosen).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        orfs: Option<bool>,
        /// Shortest ORF shown, in amino acids.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        orf_min_aa: Option<usize>,
        /// Count every stop-to-stop stretch as an ORF (`false` = Met→stop only).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        orf_stop_to_stop: Option<bool>,
        /// Look for ORFs on the forward strand only.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        orf_forward_only: Option<bool>,
        /// Continue translated features past their end to the next stop codon.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        run_on: Option<bool>,
        /// Show or hide every feature bar on the map.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        features: Option<bool>,
        /// Show or hide the primer arrows on the map.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        primers: Option<bool>,
        /// Show or hide the enzyme cut sites on the map (the chosen enzymes stay
        /// chosen; hiding only stops drawing them).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        enzymes: Option<bool>,
        /// Show or hide every translation layer at once. Hiding remembers the
        /// layers, so showing them again restores exactly what was there.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        translations: Option<bool>,
        /// Antibody numbering drawn over a protein's residues: `eu` (constant regions
        /// only), `imgt`, `kabat`, `chothia`, `martin` or `aho` (variable domains in that
        /// scheme, constant regions in EU), or `off`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        numbering: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Make a running SeqForge re-read its settings and themes from disk. Needs
    /// the app (it is forwarded to the live session).
    ConfigReload,

    // ── File utilities (name no document) ──────────────────────────────────
    /// Split a multi-sequence FASTA into one single-sequence FASTA file per record,
    /// in a new **subfolder** (named for the FASTA unless `--folder` says
    /// otherwise). Each file is named from its record's header and keeps the header
    /// verbatim. SeqForge reads one sequence per file; opening a multi-sequence
    /// FASTA in the app offers exactly this. Nothing is ever overwritten: if the
    /// subfolder already has files in it, a numbered one (`name_2`) is made.
    UnpackFasta {
        /// The multi-sequence FASTA file.
        input: PathBuf,
        /// Where to put the subfolder (created if missing). Default: the folder the
        /// FASTA file is in.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Name of the subfolder. Default: the FASTA file's name without its
        /// extension (`lib.fasta` → `lib`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        folder: Option<String>,
    },
    /// Export several sequence or peptide files at once: **one multi-record file**
    /// (`--combine`: FASTA or GenBank by `--to`'s extension or `--format`; peptides make a
    /// `.sfpep`) or **one file each** in the folder `--to` (`--format` fasta, genbank or native;
    /// default genbank, which keeps the annotations). A multi-sequence FASTA counts for all its
    /// records; alignments and traces are left out and named. A batch never overwrites a file (it
    /// numbers the name); a combined file is refused if it exists unless `--overwrite`. This is the
    /// Files pane's multi-select export.
    ExportFiles {
        /// The files to export.
        #[arg(required = true, num_args = 1..)]
        paths: Vec<PathBuf>,
        /// The file to write (`--combine`) or the folder to put the files in (created if missing).
        #[arg(long)]
        to: PathBuf,
        /// fasta | genbank | native (native: one per file only). For peptides with --combine:
        /// sfpep | seqforge | genscript (a multi-FASTA in that notation) | csv-seqforge | csv-genscript
        /// (a table of name, sequence, length, average MW).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        format: Option<String>,
        /// Write everything into one file.
        #[arg(long)]
        #[serde(default)]
        combine: bool,
        /// Let a combined export replace an existing file.
        #[arg(long)]
        #[serde(default)]
        overwrite: bool,
    },

    // ── Editor write-ops (v0.2) ────────────────────────────────────────────
    //
    // These are **workspace/write-scoped**, like `Open`/`Close`: they are
    // intercepted in the app's `command::apply` `Viewer(req)` arm and routed to
    // `command/edit.rs` → `workspace.edit/undo/redo` (the Phase 11 write path).
    // They never flow through `core::dispatch` (read-lock only); `dispatch`
    // `unreachable!`s on them. Every variant carries an optional `view` so an
    // agent can target a specific buffer; GUI / CLI default to the active view.
    /// Insert bases at a position (0-based).
    Insert {
        pos: usize,
        bases: String,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    // The linear edit-command boundary (`plans/span.md` P5d): `Delete` /
    // `Replace` / `ReverseComplement` / `Cut` / `Copy` take `start, end` — these
    // are *transient parameters to a linear splice*, not a stored region identity,
    // so they are a deliberate `Range`-tier survivor per the three-tier rule
    // (`docs/architecture.md`), NOT drift. Cross-origin copy is still expressible
    // in the GUI (a wrapping selection recovered in `extract_region`, which passes
    // a `Span` to `transport::extract`); a headless wrapping cut/copy is a
    // deferrable feature, addable later without disturbing this boundary.
    /// Delete the bases in the half-open range `[start, end)`.
    Delete {
        start: usize,
        end: usize,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Replace the bases in `[start, end)` with new bases.
    Replace {
        start: usize,
        end: usize,
        bases: String,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Reverse-complement the bases in `[start, end)` in place.
    #[command(visible_alias = "rc")]
    ReverseComplement {
        start: usize,
        end: usize,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Cut (copy then delete) the bases in `[start, end)`.
    Cut {
        start: usize,
        end: usize,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Copy the bases in `[start, end)` to the clipboard.
    ///
    /// With `--reverse` / `reverse: true`, the clipboard holds the reverse
    /// complement of the region (annotations mirrored) so a later paste inserts
    /// the other strand. The molecule itself is unchanged.
    Copy {
        start: usize,
        end: usize,
        /// Reverse-complement the copied slice (clipboard only).
        #[arg(long, default_value_t = false)]
        #[serde(default)]
        reverse: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Paste the clipboard contents at a position (0-based). With `--end` the clipboard
    /// replaces `pos..end` instead (end exclusive), as one undo step: pasting over a selection.
    Paste {
        pos: usize,
        /// Replace `pos..end` rather than inserting at `pos`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Create a new empty in-memory buffer (not backed by a file) and open it.
    New {
        /// Create it circular (default: linear). DNA only.
        #[arg(long)]
        #[serde(default)]
        circular: bool,
        /// Optional buffer name (defaults to `untitled`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Create a protein document (amino acids) instead of DNA. A document is one
        /// or the other for its whole life.
        #[arg(long)]
        #[serde(default)]
        protein: bool,
    },
    /// Fetch a sequence from Benchling by registry ID and open it as a new document: a
    /// plasmid, NT part or DNA fragment (nucleotides, with their annotations and primers) or an
    /// AA part (a protein). Uses the tenant and API key in the `[benchling]` settings
    /// (`config-set benchling.tenant …`, `benchling.api_key`). An ID that is not one of those
    /// answers "cannot find item".
    BenchlingOpen {
        /// The Benchling registry ID, e.g. `PL001`.
        id: String,
    },
    /// Fetch a protein from **UniProt** by accession (`P00533`, an isoform such as
    /// `P00533-2`, or an entry name such as `EGFR_HUMAN`) and open it as a new protein
    /// document. A full entry brings its features along: signal peptide, mature chain,
    /// domains, transmembrane regions, glycosylation and modified sites, disulfides.
    /// Needs a network connection; no account.
    UniprotOpen {
        /// The UniProt accession or entry name.
        id: String,
    },
    /// Fetch a sequence from **NCBI** (GenBank, RefSeq, GenPept) by accession (`NM_005228.5`,
    /// `NP_005219`, `AAB12345.1`) and open it as a new document, with its annotations. Needs
    /// a network connection; no account.
    NcbiOpen {
        /// The accession, with or without a version.
        id: String,
        /// `nucleotide`, `protein` or `auto` (the default: nucleotide first, then protein).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        db: Option<String>,
    },
    /// **Search** UniProt, NCBI or Benchling for sequences by name, gene or description and list
    /// the best matches (default 10), each with the ID to open it with (`uniprot-open`,
    /// `ncbi-open`, `benchling-open`). `--organism` limits UniProt and NCBI hits to a species:
    /// a common name (`human`, `mouse`, `rat`, `cyno`, …) or an NCBI taxon ID (`9606`,
    /// `txid10090`). NCBI's `--db` is `nucleotide`, `protein` or `auto` (both). Benchling
    /// searches the names of registered sequences with the tenant and key in `[benchling]`.
    /// Needs a network connection.
    RecordSearch {
        /// `uniprot`, `ncbi` or `benchling`.
        source: String,
        /// What to look for: words from a name, a gene, a description.
        query: String,
        /// UniProt / NCBI: a species by common name or NCBI taxon ID.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        organism: Option<String>,
        /// NCBI: `nucleotide`, `protein` or `auto` (the default: both).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        db: Option<String>,
        /// How many matches to list (default 10, at most 50).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        limit: Option<usize>,
    },
    /// **BLAST** a sequence at NCBI's public servers and list the hits. THE SEQUENCE IS SENT
    /// TO NCBI over the internet and may be logged there: never BLAST confidential or
    /// proprietary sequences. Because of that the request is refused unless you pass
    /// `--public-ok`. Searches the whole document, or `--start`/`--end` of it; `--program`
    /// defaults to `blastp` for a protein and `blastn` for DNA; `--database` to `nr` or
    /// `core_nt`; `--organism` limits hits to a species or taxon (a name like
    /// `"Homo sapiens"` or `txid9606`). It waits for NCBI's queue, from seconds to minutes.
    /// Open a hit with `ncbi-open`.
    Blast {
        /// `blastp`, `blastn`, `blastx` (DNA query against proteins) or `tblastn` (protein
        /// query against DNA). Default: `blastp` for a protein, `blastn` for DNA.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        program: Option<String>,
        /// The NCBI database: `nr`, `refseq_protein`, `swissprot`, `pdb`, `pataa` (patents),
        /// `core_nt`, `nt`, `refseq_rna` … Default: `nr` or `core_nt` to suit the program.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        database: Option<String>,
        /// Limit hits to an organism: a name (`"Homo sapiens"`), or `txid9606`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        organism: Option<String>,
        /// Report hits with an E-value at or below this (default 10, NCBI's own).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        evalue: Option<f64>,
        /// The most hits to list (default 50).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_hits: Option<usize>,
        /// 0-based start of the stretch to search (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the stretch to search (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Confirm that the sequence may be sent to NCBI's public servers.
        #[arg(long)]
        #[serde(default)]
        public_ok: bool,
        /// Also write the hits as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Set the origin of a **circular** molecule: rotate so `index` (0-based)
    /// becomes position 0. Topology is unchanged; a feature crossing the new
    /// origin becomes a single wrapping span.
    ///
    /// Give either `index` or `--feature`; a feature label must match exactly
    /// one feature, and its start becomes the new origin. The label form is
    /// what makes the origin reproducible across a batch of related plasmids —
    /// the same landmark rather than the same number.
    SetOrigin {
        #[arg(required_unless_present = "feature", conflicts_with = "feature")]
        index: Option<usize>,
        /// Rotate to the start of the single feature with this label.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        feature: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Show or change this file's own **look** — the colors and text sizes its `.sfdna`,
    /// `.sfpro` or `.sfpep` file carries. Keys are the ones `config-list` shows
    /// (`colors.ui.sequence_bg`, `font.sequence_size`, `peptide.font_size`, …). With no
    /// key it lists what the file overrides; `KEY VALUE` sets one; `--reset` puts one key
    /// (or, with no key, the whole look) back to the app's settings. Save the file to keep it.
    Look {
        key: Option<String>,
        #[arg(requires = "key", conflicts_with = "reset")]
        value: Option<String>,
        /// Follow the app's settings again: for KEY alone, or for every key.
        #[arg(long)]
        #[serde(default)]
        reset: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Linearize a **circular** molecule, cutting at `at` (default: position 0).
    /// A feature straddling the cut is truncated + fuzzy-marked.
    Linearize {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        at: Option<usize>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Circularize a **linear** molecule (join the ends); `origin` optionally
    /// rotates the new circle so that base becomes position 0.
    Circularize {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        origin: Option<usize>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Add a feature over the half-open range `[start, end)`.
    AddFeature {
        start: usize,
        end: usize,
        /// GenBank feature-type string (e.g. `CDS`, `misc_feature`).
        #[arg(long)]
        kind: String,
        #[arg(long)]
        label: String,
        /// `+`, `-`, or `.` (unstranded).
        #[arg(long, default_value = "+")]
        #[serde(default = "default_strand")]
        strand: String,
        /// Custom color as `#RRGGBB` (stored as the SnapGene-compatible
        /// `ApEinfo_fwdcolor`/`ApEinfo_revcolor` qualifiers). Omitted = the
        /// kind's default color.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        color: Option<String>,
        /// A free-text note on the feature (the GenBank `/note` qualifier).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Remove restriction-enzyme recognition sites from a document: every site of
    /// the chosen enzymes, on both strands, is removed by changing as few bases as
    /// possible, never creating a new site for any enzyme in the list. Overlapping
    /// sites are solved together; circular molecules are handled across the origin.
    /// Choose the enzymes with a saved list (`--list`) or a one-time comma/space-
    /// separated list (`--enzymes`; names or a preset such as `golden gate`).
    ///
    /// With `--preserve-aa`, bases inside coding sequence change only
    /// synonymously (the protein is unchanged); without it any base may change.
    /// The edit is one undo step and moves no feature. `--dry-run` reports without
    /// editing; `--out FILE` writes the cleaned copy to a file (GenBank or FASTA by
    /// extension) and leaves the open document alone.
    ClearSites {
        /// A saved enzyme list (see `enzyme-lists`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        list: Option<String>,
        /// A one-time list of enzyme names (comma or space separated) or a preset.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        enzymes: Option<String>,
        /// Change coding bases only synonymously, so the protein is unchanged.
        #[arg(long)]
        #[serde(default)]
        preserve_aa: bool,
        /// Report what would change; edit nothing.
        #[arg(long)]
        #[serde(default)]
        dry_run: bool,
        /// Write the cleaned sequence to this file instead of editing the document.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Remove restriction sites from **many documents at once**: every document open in the
    /// session (`--all-open`: each is edited in place as one undo step, unsaved), or every
    /// sequence file in a folder (`--dir`: each is read from disk and a cleaned **copy** is
    /// written to `--out-dir`; the originals are never touched). The enzymes, `--preserve-aa`
    /// and `--dry-run` are as for `clear-sites`. A document that fails or is skipped (a protein,
    /// an unreadable file) is reported and the rest still run. Files in the folder that have no
    /// site of the chosen enzymes get no copy.
    ClearSitesBatch {
        /// A saved enzyme list (see `enzyme-lists`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        list: Option<String>,
        /// A one-time list of enzyme names (comma or space separated) or a preset.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        enzymes: Option<String>,
        /// Change coding bases only synonymously, so each protein is unchanged.
        #[arg(long)]
        #[serde(default)]
        preserve_aa: bool,
        /// Report what would change; edit and write nothing.
        #[arg(long)]
        #[serde(default)]
        dry_run: bool,
        /// Clean every document open in the session, in place.
        #[arg(long)]
        #[serde(default)]
        all_open: bool,
        /// Clean every sequence file in this folder.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        dir: Option<PathBuf>,
        /// With `--dir`: include the folder's subfolders.
        #[arg(long)]
        #[serde(default)]
        recursive: bool,
        /// With `--dir`: the folder the cleaned copies go in (must differ from `--dir`;
        /// not needed with `--dry-run`). Subfolders are kept.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out_dir: Option<PathBuf>,
    },
    /// **Design primers** to amplify the target `--start`/`--end` of a nucleotide document
    /// (default: all of it), optionally carrying point mutations and 5' tails. The two outer
    /// primers' 5' ends sit at the target's ends (move them outward by up to `--slack` bases
    /// to find better ones); each must meet the limits for length, Tm, GC content, GC clamp,
    /// runs of one base, hairpin and 3' self-pairing, and the pair must have close Tm and 3'
    /// ends that do not pair. Several ranked sets are returned.
    ///
    /// `--mutation` (repeatable) builds a change in by overlap-extension PCR: `A123G` (the
    /// base at 123 is `A`, checked, and becomes `G`), `120-125:ACGTAC` (a range replaced),
    /// `del120-125`, or `ins120:ACG` (inserted after 120). Each change gets a pair of mutagenic
    /// primers that are exact reverse complements across it; the reply lists the fragments
    /// that join in the second PCR with the outer pair.
    ///
    /// A tail goes on the 5' end of an outer primer: `--fwd-tail`/`--rev-tail` (any sequence,
    /// 5'→3', such as an overlap with the neighbouring part) and/or a restriction site
    /// (`--fwd-enzyme`/`--rev-enzyme`, with `--fwd-overhang`/`--rev-overhang` for a Type IIs
    /// enzyme). The oligo is the raw tail, then the site, then the annealing part. Tails are
    /// not part of the Tm. `--add` puts the chosen set (`--set`, default 1) on the document as
    /// primers, one undo step.
    DesignPrimers {
        /// 0-based start of the target (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the target (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// A change to build in (repeatable): `A123G`, `120-125:ACGTAC`, `del120-125`,
        /// `ins120:ACG`.
        #[arg(long = "mutation")]
        #[serde(default, rename = "mutations", skip_serializing_if = "Vec::is_empty")]
        mutations: Vec<String>,
        /// Shortest / best / longest annealing length (defaults 18 / 22 / 30).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        len_min: Option<usize>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        len_opt: Option<usize>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        len_max: Option<usize>,
        /// Lowest / best / highest Tm in degrees C (defaults 57 / 60 / 64).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tm_min: Option<f64>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tm_opt: Option<f64>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        tm_max: Option<f64>,
        /// Lowest / highest GC content in percent (defaults 40 / 60).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gc_min: Option<f64>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gc_max: Option<f64>,
        /// Do not require a G or C at the 3' end.
        #[arg(long)]
        #[serde(default)]
        no_gc_clamp: bool,
        /// The longest run of one base allowed (default 4).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_run: Option<usize>,
        /// Reject a hairpin more stable than this, kcal/mol (default -2).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_hairpin_dg: Option<f64>,
        /// The longest 3' stretch that may pair with a primer (default 4).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_end_pair: Option<usize>,
        /// The most the two Tm may differ, degrees C (default 3).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        max_tm_diff: Option<f64>,
        /// How far each outer primer's 5' end may move outward from the target (default 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        slack: Option<usize>,
        /// A mutagenic primer's fewest matched bases each side of the change (default 10).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        min_flank: Option<usize>,
        /// How many ranked sets to return (default 5).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        alternatives: Option<usize>,
        /// A 5' tail for the forward / reverse primer (any sequence, 5'→3').
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fwd_tail: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rev_tail: Option<String>,
        /// A restriction site to put in the forward / reverse primer's tail, by enzyme name.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fwd_enzyme: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rev_enzyme: Option<String>,
        /// The overhang a Type IIs enzyme leaves, for the forward / reverse primer's site.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fwd_overhang: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rev_overhang: Option<String>,
        /// A name to start the primers' names with (default `pr`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Add the chosen set to the document as primers (one undo step).
        #[arg(long)]
        #[serde(default)]
        add: bool,
        /// With `--add`: which ranked set to add, counting from 1 (default 1).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        set: Option<usize>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// **Align sequencing reads to references**, one alignment per reference, with
    /// the chromatograms kept so they can be drawn under each read that has one. `READ` is an
    /// `.ab1` trace, a FASTA or GenBank file (each record is a read; no chromatogram), an open
    /// document (`buffer:<n>`), a folder of them, or a glob. Each trace is trimmed of its poor-quality ends
    /// (`--min-quality`, or `--no-trim`), each read put on the strand that matches the reference
    /// (reverse-complemented when it ran the other way) and aligned to it: `--mode auto` (the
    /// default) chooses local or global from the lengths (a read much shorter than the reference
    /// is local, two sequences alike in length are global), or give `global` or `local`.
    ///
    /// `--reference` (repeatable) names the references: a file, `buffer:<n>`, or an open
    /// document's name; with none, the active document. With several, each read goes to the
    /// reference whose name its file name contains, else to the one it shares the most
    /// sequence with; `--pair READ=REFERENCE` (repeatable) overrides that for a read. A read
    /// that matches no reference is reported, not aligned. `--out` writes the alignment as a
    /// `.sfaln` file (a folder, with one file per reference, when there are several);
    /// `--open` shows each as a tab in the running app. Mismatches are marked in the result.
    TraceAlign {
        /// Sequencing reads: `.ab1`, FASTA or GenBank files, folders of them, or globs.
        #[arg(value_name = "READ")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        reads: Vec<String>,
        /// A reference: a file, `buffer:<n>` or an open document's name (repeatable).
        #[arg(long = "reference")]
        #[serde(default, rename = "references", skip_serializing_if = "Vec::is_empty")]
        references: Vec<String>,
        /// Send a read to a reference whatever its name: `READ=REFERENCE` (repeatable).
        #[arg(long = "pair")]
        #[serde(default, rename = "pairs", skip_serializing_if = "Vec::is_empty")]
        pairs: Vec<String>,
        /// Trim the ends of a read until a stretch of ten calls averages this Phred quality
        /// (default 20).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        min_quality: Option<u8>,
        /// Align the whole read, poor ends included.
        #[arg(long)]
        #[serde(default)]
        no_trim: bool,
        /// How a read is paired with its reference: `auto` (default; by the lengths), `global`
        /// (end to end) or `local` (the best stretch only).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mode: Option<String>,
        /// Score for two identical bases (default 2 for reads).
        #[arg(long = "match")]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        match_score: Option<i32>,
        /// Score for two different bases, zero or negative (default -3).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mismatch: Option<i32>,
        /// Cost of starting a gap, zero or negative (default -5).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gap_open: Option<i32>,
        /// Cost of each gap column, zero or negative (default -2).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gap_extend: Option<i32>,
        /// Write the alignment(s) here: a `.sfaln` file, or a folder when there are several.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Show each alignment as a tab in the running app.
        #[arg(long)]
        #[serde(default)]
        open: bool,
        /// Whether a reference is circular, whatever its file says: `REFERENCE=circular` or
        /// `REFERENCE=linear` (repeatable). Against a circular reference a read may run across
        /// the origin.
        #[arg(long = "topology", value_name = "REFERENCE=circular|linear")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        topology: Vec<String>,
    },
    /// **Design an assembly** from parts: choose the method, the backbone and the inserts, how
    /// each is made, and see the overhangs or overlaps, the primers to order and the product
    /// before building it. The wizard over this is **File → Assembly Wizard…**.
    ///
    /// `--method` is `ligate` (restriction digest and ligation), `golden-gate` or `gibson`. Each
    /// `PART` is `SOURCE[@HOW]`, backbone first, in the order they join: `SOURCE` is `buffer:<n>`,
    /// an open document's name or a file. `HOW` is `whole` (the sequence as it is, the default),
    /// a digest `ENZ1..ENZ2` (or `ENZ` for both ends) of the source (the piece from the first cut
    /// to the second, walking 5'→3': a plasmid backbone for an insert cut `EcoRI..BamHI` is
    /// `BamHI..EcoRI`), or **`pcr[:START-END]`**
    /// (amplify those bases, counting from 1, or all of it) with primers designed for it;
    /// `pcr:START-END+ENZ1..ENZ2` also cuts the product with those enzymes (ligation). The tails
    /// of the primers are the point: Golden Gate gets the enzyme's site and a designed overhang
    /// at each end; ligation gets the sites of the part's enzymes; Gibson gets homology to its
    /// neighbours: **at least** `--min-overlap` bases (default 20), made longer, up to 40, until
    /// the overlap melts at 50 degrees C or more; two neighbouring PCR parts each carry half.
    ///
    /// For Golden Gate `--enzymes` names the enzyme and `--overhangs` lists the overhang of
    /// each junction in order (blank = chosen for you, as the best-scoring set; a digested
    /// backbone fixes its own two). `--build` adds the designed primers to the source documents,
    /// runs the PCRs and the assembly, and opens the PCR products and the product as new
    /// documents; without it nothing in the session changes.
    AssemblyDesign {
        /// `ligate` | `golden-gate` | `gibson`. (Serialized as `join`: `method` is the enum's
        /// own serde tag.)
        #[arg(long, default_value = "ligate")]
        #[serde(rename = "join", default = "default_join_method")]
        method: String,
        /// The parts, backbone first: `SOURCE[@HOW]`.
        #[arg(value_name = "PART")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        parts: Vec<String>,
        /// Golden Gate: the Type IIs enzyme (default BsaI).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        enzymes: Option<String>,
        /// Golden Gate: the overhang at each junction, comma separated (blank = choose).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        overhangs: Option<String>,
        /// Gibson: the fewest bases of homology between neighbouring ends (default 20). The
        /// design uses the shortest overlap at or above this whose Tm reaches 50 degrees C (up to
        /// 40 bases); an existing overlap between parts that take no primers must be at least this.
        #[arg(long, alias = "overlap")]
        #[serde(default, alias = "overlap", skip_serializing_if = "Option::is_none")]
        min_overlap: Option<usize>,
        /// `circular` (default) or `linear`.
        #[arg(long, default_value = "circular")]
        #[serde(default = "default_topology_intent")]
        topology: String,
        /// The Tm the designed primers aim for, degrees C (default 60).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        primer_tm: Option<f64>,
        /// A name for the product.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Add the primers to the sources, run it and open the results.
        #[arg(long)]
        #[serde(default)]
        build: bool,
    },
    /// **CDR-graft** an antibody variable domain onto a human germline framework. The domain
    /// in the document (the donor, say a mouse antibody) is found and numbered; its CDRs, as
    /// `--scheme` defines them (`imgt` default, `kabat`, `chothia`, `martin`, `aho`), are kept,
    /// and every framework residue comes from the closest germline of `--species` (default
    /// `human`): the V gene ranked by framework identity then Vernier positions shared (or
    /// `--v-gene`), and the J gene for the fourth framework (or `--j-gene`). The reply lists the
    /// ranked acceptors, the CDRs and the **Vernier zone** (Foote & Winter 1992, Kabat
    /// numbering) with the residue the acceptor gave, the donor's, and the back-mutation that
    /// would restore the donor's (`A71R`). `--back-mutate H71 --back-mutate L46` puts chosen
    /// donor residues back. The result is the graft of that domain, with the residues round it
    /// (a leader, a constant region) kept unless `--no-flanks`.
    ///
    /// Nothing is created unless `--build` (a new protein document carrying CDR and Vernier
    /// features, the Vernier ones noting the back-mutation) or `--out FILE` (FASTA).
    CdrGraft {
        /// The numbering scheme that defines the CDRs (default `imgt`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scheme: Option<String>,
        /// The acceptor species (default `human`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        species: Option<String>,
        /// Graft onto this V gene rather than the best-ranked (e.g. `IGHV1-69*01`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        v_gene: Option<String>,
        /// Use this J gene for the fourth framework rather than the best-ranked.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        j_gene: Option<String>,
        /// How many ranked acceptors to list (default 5).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        candidates: Option<usize>,
        /// Put the donor's residue back at a Vernier position (repeatable): `H71`, `L46`, `71`.
        #[arg(long = "back-mutate")]
        #[serde(default, rename = "back_mutations", skip_serializing_if = "Vec::is_empty")]
        back_mutate: Vec<String>,
        /// 0-based start of the stretch searched for the variable domain (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of that stretch (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Return just the grafted domain, without the residues round it.
        #[arg(long)]
        #[serde(default)]
        no_flanks: bool,
        /// A name for the new document (default: the donor's name and `(grafted)`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Open the graft as a new protein document.
        #[arg(long)]
        #[serde(default)]
        build: bool,
        /// Write the graft as FASTA to this file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// The back-mutant library (`--library FILE`): every combination of the Vernier
        /// back-mutations, as a multi-sequence FASTA.
        #[command(flatten)]
        #[serde(flatten)]
        library: GraftLibrarySpec,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Summarize the document: name, length, topology, feature/primer counts.
    ///
    /// A projection over `bio`, so it is served by the session layer rather
    /// than [`dispatch`] (decision 9 keeps `core` free of a `bio` dependency).
    Info {
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// List the codon usage tables reverse translation can use: the six that ship
    /// (human, mouse, rat, cho, ecoli, nbenthamiana) and any fetched from the Kazusa
    /// Codon Usage Database. `--fetch TAXID` downloads the table for an NCBI taxon ID
    /// and keeps it locally.
    CodonTables {
        /// Download and keep the table for this NCBI taxon ID.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fetch: Option<u32>,
    },
    /// Reverse-translate a **protein** into a new DNA document: every residue becomes a
    /// codon from a species' codon usage table. `--table` is a name from `codon-tables`
    /// or an NCBI taxon ID (fetched and kept if not yet local). `--method` chooses the
    /// codon: `most` (default) / `least` frequent, `weighted` (random, in proportion to
    /// usage) or `random` (equal weight).
    /// `--start`/`--end` reverse-translate just a range (default: all of it);
    /// `--add-stop` ends the DNA with a stop codon; `--out FILE` writes FASTA instead
    /// of opening a document. The new document carries a CDS over the whole sequence
    /// and the protein's own features.
    ReverseTranslate {
        /// A table name, or a taxon ID.
        #[arg(long, default_value = "human")]
        #[serde(default = "default_codon_table")]
        table: String,
        /// `most`, `least`, `weighted` or `random`.
        #[arg(long = "method", default_value = "most")]
        #[serde(rename = "codon_method", default = "default_reverse_method")]
        pick: String,
        /// 0-based start of the range (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the range (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// End the DNA with a stop codon (unless the protein already ends in one).
        #[arg(long)]
        #[serde(default)]
        add_stop: bool,
        /// A name for the new document (default: the protein's name).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Write the DNA as FASTA to this file instead of opening it.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Aim for this overall GC content, in percent (codon optimization; off by default).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gc_target: Option<f64>,
        /// Leave these restriction sites out of the DNA: enzyme names (comma or space
        /// separated). Both strands, across codon boundaries too.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        avoid_sites: Option<String>,
        /// Leave out the sites of the enzymes in this saved list (see `enzyme-lists`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        avoid_list: Option<String>,
        /// Leave out direct repeats of this many bases or more.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        avoid_repeats: Option<usize>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Reverse-translate **many proteins at once**: every protein document open in the session
    /// (`--all-open`: each becomes a new DNA document, or a file with `--out-dir`), or every
    /// protein file in a folder (`--dir`: a DNA file for each is written to `--out-dir`). The
    /// codon table, method, `--add-stop` and the optimization options are as for
    /// `reverse-translate`. A document that is not a protein, or fails, is reported and the
    /// rest still run.
    ReverseTranslateBatch {
        /// A table name, or a taxon ID.
        #[arg(long, default_value = "human")]
        #[serde(default = "default_codon_table")]
        table: String,
        /// `most`, `least`, `weighted` or `random`.
        #[arg(long = "method", default_value = "most")]
        #[serde(rename = "codon_method", default = "default_reverse_method")]
        pick: String,
        /// End each DNA with a stop codon (unless the protein already ends in one).
        #[arg(long)]
        #[serde(default)]
        add_stop: bool,
        /// Aim for this overall GC content, in percent (codon optimization; off by default).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gc_target: Option<f64>,
        /// Leave these restriction sites out of the DNA: enzyme names (comma or space
        /// separated). Both strands, across codon boundaries too.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        avoid_sites: Option<String>,
        /// Leave out the sites of the enzymes in this saved list (see `enzyme-lists`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        avoid_list: Option<String>,
        /// Leave out direct repeats of this many bases or more.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        avoid_repeats: Option<usize>,
        /// Reverse-translate every protein document open in the session.
        #[arg(long)]
        #[serde(default)]
        all_open: bool,
        /// Reverse-translate every protein file in this folder.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        dir: Option<PathBuf>,
        /// With `--dir`: include the folder's subfolders.
        #[arg(long)]
        #[serde(default)]
        recursive: bool,
        /// Where the DNA files go (required with `--dir`; with `--all-open` they are written
        /// here instead of opening as documents). Subfolders are kept.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out_dir: Option<PathBuf>,
        /// File format for the DNA files: `gb` (keeps the CDS and the protein's features, the
        /// default) or `fasta`.
        #[arg(long, default_value = "gb")]
        #[serde(default = "default_dna_format")]
        format: String,
    },
    /// Translate a **DNA** range into a new protein document (the `translate` verb,
    /// kept). `--start`/`--end` pick the range (default: all), `--strand` and
    /// `--frame` the reading frame; the protein stops at the first stop codon with
    /// `--to-stop`, otherwise stops show as `*`. `--out FILE` writes FASTA instead of
    /// opening a document.
    TranslateToDocument {
        /// 0-based start of the range (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the range (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// `+` (forward) or `-` (reverse complement).
        #[arg(long, default_value = "+")]
        #[serde(default = "default_strand")]
        strand: String,
        /// Reading frame as GenBank codon_start: 1, 2 or 3.
        #[arg(long, default_value_t = 1)]
        #[serde(default = "default_frame")]
        frame: usize,
        /// Stop at the first stop codon.
        #[arg(long)]
        #[serde(default)]
        to_stop: bool,
        /// A name for the new document (default: the DNA's name plus " protein").
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Write the protein as FASTA to this file instead of opening it.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Number an **antibody** protein. The **constant regions** are numbered by the EU
    /// scheme: each stretch recognized as a heavy (CH1, hinge, CH2, CH3) or light (κ)
    /// constant region is aligned to the human IgG1 / κ reference and every residue takes
    /// its EU number (`297`, an insertion `235A`); it works on any piece — an Fc fusion, a
    /// lone CH2–CH3, a whole chain — and a variant keeps its number and names the residue
    /// it replaces. With a variable-domain `--scheme` (imgt, kabat, chothia, martin, aho)
    /// the **variable domains** are found too (VH, VL, each domain of an scFv) and numbered
    /// in that scheme. `--start`/`--end` limit it to a stretch; `--out FILE` also writes a
    /// tab-separated table.
    Number {
        /// The scheme: `eu` (constant regions only; the default), or `imgt`, `kabat`,
        /// `chothia`, `martin`, `aho` for the variable domains as well.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scheme: Option<String>,
        /// 0-based start of the stretch to number (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the stretch to number (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Also write the numbered residues as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Find the **sequence liabilities** of a protein: deamidation, isomerization,
    /// fragmentation, oxidation, free cysteines, integrin-binding motifs,
    /// glycation, terminal residues, and CDRs of extreme charge or hydrophobicity. Each hit
    /// has a severity that depends on where it sits (CDR, framework, constant domain), taken
    /// from the numbering in `--scheme` (default `imgt`). A protein with no antibody domain has none (see `motifs` for
    /// the motifs of any protein). The
    /// rules are a table (`--rules FILE` replaces the built-in one; columns `id, class,
    /// motif, cdr, framework, constant, note`). `--out FILE` also writes a tab-separated
    /// table. To keep a hit as a feature, add it with `add-feature`.
    Liabilities {
        /// The numbering scheme for region boundaries and labels: `eu`, `imgt`
        /// (the default), `kabat`, `chothia`, `martin`, `aho` or a `-v` form.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scheme: Option<String>,
        /// 0-based start of the stretch to report (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the stretch to report (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Report only this severity and above: `info`, `low`, `medium` or `high`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        min_severity: Option<String>,
        /// Report only these classes (comma-separated, e.g. `Deamidation,Oxidation`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        classes: Option<String>,
        /// Rule ids to leave out (comma-separated, e.g. `glycation-K`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        disable: Option<String>,
        /// A rules table (CSV) to use instead of the built-in one.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rules: Option<PathBuf>,
        /// Report a CDR whose net charge reaches this either way (default 3; 0 = off).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cdr_charge: Option<u32>,
        /// Report a CDR whose hydrophobic fraction (A V L I M F W) reaches this (default
        /// 0.45; 0 = off).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cdr_hydrophobic: Option<f64>,
        /// Also write the hits as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Find **motifs** in any protein: N-glycosylation sequons, protease sites, affinity
    /// tags, localization signals... (the table is `motif-rules`; `--rules FILE` replaces it,
    /// columns `id, class, motif, note`). `--out FILE` also writes a tab-separated table.
    Motifs {
        /// 0-based start of the stretch to report (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the stretch to report (default: the end).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Report only these classes (comma-separated, e.g. `Tag,Cleavage`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        classes: Option<String>,
        /// Rule ids to leave out (comma-separated, e.g. `glyc-NXC`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        disable: Option<String>,
        /// A rules table (CSV) to use instead of the built-in one.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rules: Option<PathBuf>,
        /// Also write the hits as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Find **antibody regions** in an antibody: named sets of residues defined by their position in
    /// a numbering scheme and/or their sequence, such as the Protein A or FcRn binding site or the
    /// Fc-gamma receptor contact residues (the table is `antibody-region-rules`). Each region found
    /// says whether its residues are as expected (`intact`), `differs` (a residue or pattern is
    /// different) or is `partial` (some positions are not in this protein). `--out FILE` also
    /// writes a tab-separated table.
    AntibodyRegions {
        /// Report only these classes (comma-separated, e.g. `Receptor binding`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        classes: Option<String>,
        /// Region ids to leave out (comma-separated).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        disable: Option<String>,
        /// A regions table (CSV) to use instead of the saved one.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rules: Option<PathBuf>,
        /// Also write the regions as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Select this region's residues on the live view, as the Antibody Properties tab's row click
        /// does: the first stretch is selected (`ID#2` the second) and the view scrolls to it. It is
        /// an ordinary selection; `select --clear` or a click on empty sequence drops it.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        show: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// The **CDRs** of an antibody's variable domains, by sequence and by number, under a
    /// CDR definition: the numbering scheme that draws the loop boundaries (`imgt`, the
    /// default, `kabat`, `chothia`, `martin` or `aho`). Each variable domain gives its CDR1-3
    /// with the residues and their first and last numbers.
    Cdrs {
        /// The CDR definition: `imgt` (the default), `kabat`, `chothia`, `martin` or `aho`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scheme: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// What differs in an **antibody** from the standard sequences: the species, the heavy
    /// isotype (IgG1-4, IgA, IgM...) and light type, the closest germline V and J genes of
    /// each variable domain, and every **constant-region mutation** against the wild type of
    /// the same isotype, named by EU number (`L234A`), with what it is for and the known
    /// engineering set it belongs to (LALAPG, YTE, knob / hole...). The mutations and sets
    /// come from `fc_mutations.csv`, `fc_mutation_patterns.csv` and
    /// `fc_mutation_categories.csv`; a copy in the config directory replaces the shipped one. `--include-germline` adds each variable-domain residue
    /// that differs from its closest germline (needs a variable-domain `--scheme`).
    /// `--out FILE` also writes a tab-separated table.
    Mutations {
        /// The numbering scheme: `eu` (constant regions only; the default), or `imgt`,
        /// `kabat`, `chothia`, `martin`, `aho` (add `-v` for variable domains only).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scheme: Option<String>,
        /// Also list variable-domain residues that differ from the closest germline.
        #[arg(long)]
        #[serde(default)]
        include_germline: bool,
        /// Also write the mutations as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// What **antibody reformatting** can work with in a protein: the constant regions it finds
    /// (where each starts and ends, which isotype it is, its first and last EU number), every
    /// isotype it can be changed to (any reference constant region, whatever the chain), and the
    /// mutation patterns. Only an antibody has constant regions.
    ReformatInfo {
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// **Reformat an antibody**: give a protein's constant region another isotype, and on it
    /// chosen mutations, as a **new document** (the original is untouched). The variable domain
    /// is kept; the constant region from the cut point on is replaced by the wild type of
    /// `ISOTYPE` (a reference constant region: `human IgG4`, `mouse kappa`… `reformat-info` lists
    /// them; any isotype goes on any variable domain). A chain with only a piece of the region
    /// (a Fab's CH1) gets the same piece, matched by EU number. Mutations come from `--pattern`
    /// (sets from the mutation tables, such as `LALA`) and `--mutation` (`L234A`, `del447` or
    /// `delK447`, `insG264`; several separated by commas), and are read against the **new**
    /// isotype's wild type in EU numbering. Any problem (a wild-type residue that is not what you
    /// wrote, a position the new region lacks) refuses the whole reformat; `--check` reports them
    /// (and what would be made) without creating anything.
    Reformat {
        /// The isotype to give it: a reference constant region such as `human IgG4`.
        isotype: String,
        /// A mutation pattern by name (repeat for several).
        #[arg(long = "pattern")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        pattern: Vec<String>,
        /// Mutations to make, such as `L234A,del447,insG264` (repeat for more).
        #[arg(long = "mutation")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        mutation: Vec<String>,
        /// Which constant region, when the sequence has more than one (1 is the first).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        region: Option<usize>,
        /// Where the replaced part starts, 0-based (default: where the constant region starts).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cut_start: Option<usize>,
        /// Where the replaced part ends, 0-based and exclusive (default: where the constant
        /// region ends).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        cut_end: Option<usize>,
        /// Replace the residues from EU number A to B (`118-215` is CH1) instead of a cut by
        /// position.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        replace: Option<String>,
        /// Use only the piece of the new isotype from EU number A to B (`118-215`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        take: Option<String>,
        /// **CrossMab CH1-CL**: swap CH1 and CL. A heavy chain has its CH1 (EU 118-215) replaced by
        /// a whole light-chain constant region (`ISOTYPE` is `human kappa` or `human lambda 1`); a
        /// light chain has its CL replaced by the CH1 of a heavy isotype (`human IgG1`…).
        #[arg(long)]
        #[serde(default)]
        crossmab: bool,
        /// The heavy isotype of a CrossMab heavy chain's hinge and Fc (default `human IgG1`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        heavy_isotype: Option<String>,
        /// Residues to put between the variable domain and the new region (added unless the
        /// sequence already ends with them). `--crossmab` supplies the CrossMab spacers itself
        /// (`SAS` before the CL of a heavy chain, `SS` before the CH1 of a light chain); this
        /// overrides them.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        spacer: Option<String>,
        /// The new document's name (default: the original's, with the isotype).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Only check: report the problems and what would be made, create nothing.
        #[arg(long)]
        #[serde(default)]
        check: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// The properties of a **protein**: length, molecular weight, extinction
    /// coefficient (cysteines reduced and in disulfide bonds), absorbance of a 1 mg/mL
    /// solution, isoelectric point, charge at a pH, aliphatic and instability indices,
    /// GRAVY, and the amino-acid composition. `--start`/`--end` add a second set for
    /// that stretch (the selection); `--scale` picks the pK scale (default `Bjellqvist`,
    /// ExPASy's), `--ph` the pH of the charge (default 7.0), `--monoisotopic` uses
    /// monoisotopic masses; `--out FILE` also writes a tab-separated table.
    ProteinProperties {
        /// 0-based start of the selected stretch.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the selected stretch.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// The pK scale for the isoelectric point and charge.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        scale: Option<String>,
        /// The pH the charge is reported at (default 7.0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        ph: Option<f64>,
        /// Use monoisotopic residue masses.
        #[arg(long)]
        #[serde(default)]
        monoisotopic: bool,
        /// Also write the properties and composition as a tab-separated file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Translate a range to protein. `start`/`end` are 0-based half-open
    /// (default: the whole sequence); `frame` is the GenBank `codon_start`
    /// convention (1, 2, or 3).
    Translate {
        /// 0-based start of the range (default: 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the range (default: sequence length).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Strand: `+` (forward) or `-` (reverse complement).
        #[arg(long, default_value = "+")]
        #[serde(default = "default_strand")]
        strand: String,
        /// Reading frame as GenBank codon_start: 1, 2, or 3.
        #[arg(long, default_value_t = 1)]
        #[serde(default = "default_frame")]
        frame: usize,
        /// Keep translating past the end of the range, in frame, until the next
        /// stop codon (the viewer's "continue past CDS end to stop"). Wraps the
        /// origin on a circular molecule; stops at the end of a linear one.
        #[arg(long, default_value_t = false)]
        #[serde(default)]
        through_stop: bool,
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Find open reading frames. `min_aa` filters by protein length; forward
    /// and reverse frames are scanned unless `forward_only`.
    Orfs {
        /// Minimum ORF length in amino acids.
        #[arg(long, default_value_t = 30)]
        #[serde(default = "default_min_aa")]
        min_aa: usize,
        /// Report stop-to-stop ORFs instead of Met-to-stop.
        #[arg(long)]
        #[serde(default)]
        stop_to_stop: bool,
        /// Only scan the forward strand.
        #[arg(long)]
        #[serde(default)]
        forward_only: bool,
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Find where an ad-hoc oligo anneals (seed-and-extend, both strands,
    /// circular-aware). Unlike `list-primers` this needs no authored primer —
    /// the oligo is supplied inline, which is what makes it a design tool.
    ///
    /// The nested `primers find <PATH> <OLIGO>` form is sugar for this.
    #[command(name = "find-primer-sites")]
    FindPrimerSites {
        /// The oligo sequence, 5'→3'.
        #[arg(long)]
        oligo: String,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// List the features on the active buffer (id, kind, label, range, strand).
    /// Ids are session-scoped — use them for `remove-feature`/`rename-feature`.
    ListFeatures {
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// List the primers on the active buffer with derived attachment state + QC
    /// (Tm/GC/self-structure ΔG). Ids are session-scoped. Backs the Inspector
    /// Primers tab and the CLI `primers list` via one shared projection.
    ListPrimers {
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Remove the feature with the given id (from `list-features`).
    RemoveFeature {
        #[arg(long)]
        id: FeatureId,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Remove several features at once (ids from `list-features`) as one undo
    /// step. Backs the Features "Delete Features" dialog; all ids must exist or
    /// nothing is removed.
    RemoveFeatures {
        #[arg(long = "id", required = true, num_args = 1.., value_delimiter = ',')]
        ids: Vec<FeatureId>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Rename the feature with the given id (from `list-features`).
    RenameFeature {
        #[arg(long)]
        id: FeatureId,
        #[arg(long)]
        label: String,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Edit a feature's geometry/type in place: only the fields you pass change.
    /// Addressed by id (from `list-features`); validates `start < end <= len`.
    UpdateFeature {
        #[arg(long)]
        id: FeatureId,
        /// New GenBank feature-type string (e.g. `CDS`, `misc_feature`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        kind: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        label: Option<String>,
        /// `+`, `-`, or `.` (unstranded).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        strand: Option<String>,
        /// New 0-based start of the half-open range.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// New 0-based exclusive end of the range.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Custom color as `#RRGGBB`; an empty string (or `none`) clears it back
        /// to the kind's default. Omitted = unchanged.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        color: Option<String>,
        /// New note (the GenBank `/note` qualifier); an empty string clears it. Omitted =
        /// unchanged.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        note: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Add a primer (authored oligo). `sequence` is the full oligo 5'→3' (5' tail
    /// included). `name` is optional — omitted, it falls back to
    /// `Annotations::suggest_primer_name()` (decision 9). `start`/`end` are the
    /// optional annealing footprint (both omitted → a detached/floating oligo);
    /// `strand` is `+`/`-`/`.`. Content-given → needs no `bio` (decision 11).
    AddPrimer {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        #[arg(long)]
        sequence: String,
        /// 0-based start of the annealing footprint (with `end`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// 0-based exclusive end of the annealing footprint (with `start`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// `+`, `-`, or `.` (unstranded).
        #[arg(long, default_value = "+")]
        #[serde(default = "default_strand")]
        strand: String,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Edit a primer in place: only the fields you pass change. Addressed by id
    /// (from `list-primers`). Passing both `start` and `end` re-sets the binding
    /// footprint; passing one combines it with the current binding.
    UpdatePrimer {
        #[arg(long)]
        id: PrimerId,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// New full oligo 5'→3' (5' tail included).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        sequence: Option<String>,
        /// `+`, `-`, or `.` (unstranded).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        strand: Option<String>,
        /// New 0-based start of the binding footprint.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        /// New 0-based exclusive end of the binding footprint.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        /// Clear the binding footprint — the primer becomes a floating oligo.
        /// Breaks the `(start, end) = None` "keep current" ambiguity; mutually
        /// exclusive with `start`/`end`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        detach: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Re-anchor a primer to the current template: scan for its best binding site
    /// and write it back (footprint + strand). Turns a Drifted/Detached primer
    /// back into Confirmed without hand-entering coordinates. Errors if the oligo
    /// binds nowhere.
    RescanPrimer {
        #[arg(long)]
        id: PrimerId,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Compose a restriction-enzyme site onto a primer's 5' tail (Phase 2.2a).
    /// Prepends `flank + recognition (+ spacer + overhang for Type IIs)` to the
    /// authored oligo, leaving the binding footprint unchanged (the added bases
    /// are a 5' tail). `overhang` is required for a Type IIs enzyme and must match
    /// its overhang length; omit it for a Type II (palindromic) enzyme.
    AddPrimerSite {
        #[arg(long)]
        id: PrimerId,
        /// Enzyme name (e.g. `EcoRI`, `BsaI`) — from the enzyme catalog.
        #[arg(long)]
        enzyme: String,
        /// User-designed overhang (Type IIs only); its length must equal the
        /// enzyme's overhang.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        overhang: Option<String>,
        /// 5' flanking bases for efficient cleavage near the end (defaults to a
        /// conservative constant when omitted).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        flank: Option<String>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Remove the primer with the given id (from `list-primers`).
    RemovePrimer {
        #[arg(long)]
        id: PrimerId,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Remove several primers at once (ids from `list-primers`) as one undo step.
    /// Backs the Primers "Delete Primers" dialog; all ids must exist or nothing
    /// is removed.
    RemovePrimers {
        #[arg(long = "id", required = true, num_args = 1.., value_delimiter = ',')]
        ids: Vec<PrimerId>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Amplify between two attached primers (Primers Phase 3.1). Produces a new
    /// **linear** product buffer inheriting the template's annotations: features
    /// straddling the amplicon edge are truncated + fuzzy-marked; features fully
    /// inside carry over; straddling primers are dropped. Mismatches bake in
    /// (mutagenesis), 5' tails become the product ends (overhangs), and a
    /// circular template gives around-the-horn / whole-plasmid amplification.
    /// `fwd` must be a Forward primer, `rev` a Reverse one; both must be
    /// attached (errors if a primer is detached — attach or rescan it first).
    Pcr {
        /// Forward primer id (from `primers list`).
        #[arg(long)]
        fwd: PrimerId,
        /// Reverse primer id (from `primers list`).
        #[arg(long)]
        rev: PrimerId,
        /// Optional product buffer name (defaults to `<template> amplicon`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// The **template** view (defaults to the active view).
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Digest the active buffer with one or more enzymes (Restriction Tier 2).
    /// Opens a read-only **Fragments** view over the source — a projection of
    /// the *virtual* fragment set (nothing is materialized to a buffer). The
    /// molecule's methylation context (the view's authored Dam/Dcm/CpG state)
    /// filters methylation-blocked cut sites. `query` uses the same enzyme
    /// grammar as `enzymes` (names, `golden gate`, `type IIs`, …).
    ///
    /// One verb for both faces. This used to carry `#[command(skip)]` so a
    /// separate CLI-local `digest <file> --enzymes …` could own the name; they
    /// took their enzymes differently and drifted. The enzyme input is now
    /// `--enzymes` everywhere — the same grammar as the `enzymes` verb — and
    /// the positional slot belongs to the document (`Target`'s path sugar).
    Digest {
        /// Enzyme names or presets (comma- or space-separated; repeatable),
        /// e.g. `--enzymes EcoRI,BamHI` or `--enzymes "golden gate"`.
        #[arg(short, long)]
        #[serde(default, rename = "query")]
        enzymes: Vec<String>,
        /// Treat the molecule as circular (overrides the document's topology).
        #[arg(long)]
        #[serde(default)]
        circular: bool,
        /// The **source** document to digest (defaults to the active view).
        /// Sugar: a bare positional path, folded into the target by
        /// [`ViewerRequest::fold_positional_target`] before anything reads it.
        /// Never on the wire — the socket only ever sees `path`.
        #[arg(value_name = "PATH")]
        #[serde(skip)]
        input: Option<PathBuf>,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Save the active buffer to its source path.
    Save {
        /// Overwrite even if the file changed on disk since it was loaded
        /// (skips the external-change guard). For non-interactive callers.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "std::ops::Not::not")]
        force: bool,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Save the active buffer to a new path.
    SaveAs {
        path: PathBuf,
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Align nucleotide or protein sequences (all of one kind). Name them as files (a multi-record FASTA
    /// contributes every record; `*` globs work) and/or `buffer:<n>` for open
    /// documents; with none, every open document is used.
    ///
    /// `--kind msa` (the default) aligns them all with each other: a progressive
    /// alignment — nearest sequences first, affine gap costs, free end gaps — that
    /// `--refine N` improves by N rounds of realigning each sequence against the
    /// rest. `--kind pairwise` takes exactly two sequences; `--kind reference`
    /// (implied by `--reference`) aligns every sequence to one reference, named by
    /// its name or 1-based number. `--mode local` finds only the best-matching
    /// stretch (pairwise and reference); `--mode global` (the default) goes end to
    /// end. `--match`, `--mismatch`, `--gap-open` and `--gap-extend` set the scores.
    ///
    /// The aligned rows, their consensus, and identity, similarity and score for
    /// every pair come back. `--out` writes the alignment (`--format fasta`,
    /// `clustal`, or a `.sfaln` file, which keeps the settings and reopens in the
    /// app); `--consensus-out` writes the consensus as FASTA; `--open` shows the
    /// result as a tab. Sequences are compared as written: rotate circular
    /// molecules to a common start first.
    Align {
        /// Files, globs or `buffer:<n>` handles. Empty = the open documents.
        #[arg(value_name = "INPUT")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        inputs: Vec<String>,
        /// Also write the alignment to this file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Output format for `--out`: `fasta` (aligned FASTA) or `clustal`. A file
        /// named `*.sfaln` is always written as an alignment document.
        #[arg(long, default_value = "fasta")]
        #[serde(default = "default_align_format")]
        format: String,
        /// Charge for gaps at the ends too (a strictly global alignment).
        #[arg(long)]
        #[serde(default)]
        penalize_end_gaps: bool,
        /// `msa` (default), `pairwise` or `reference`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        kind: Option<String>,
        /// `global` (default) or `local`: how two sequences are paired.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mode: Option<String>,
        /// The reference sequence: its name or 1-based number.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference: Option<String>,
        /// Score for two identical bases (default 5).
        #[arg(long = "match", allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        match_score: Option<i32>,
        /// Score for two different bases (default -4).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        mismatch: Option<i32>,
        /// Cost of opening a gap (default -10).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gap_open: Option<i32>,
        /// Cost of each gap column (default -2).
        #[arg(long, allow_hyphen_values = true)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        gap_extend: Option<i32>,
        /// Rounds of iterative refinement of a multiple alignment (default 0).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        refine: Option<u32>,
        /// For protein: the substitution matrix, `blosum62` (default) or `pam250`.
        /// Proteins are scored by the matrix, not by `--match` / `--mismatch`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        matrix: Option<String>,
        /// The share of sequences a base needs for the consensus to call it
        /// (default 0.5).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        consensus_threshold: Option<f64>,
        /// Write `N` rather than an IUPAC ambiguity code where no base reaches the
        /// consensus threshold.
        #[arg(long)]
        #[serde(default)]
        consensus_n: bool,
        /// Also write the consensus sequence to this FASTA file.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        consensus_out: Option<PathBuf>,
        /// Show the result as an alignment tab in the running app.
        #[arg(long)]
        #[serde(default)]
        open: bool,
        /// A name for the alignment (default: the sequences' names).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Whether a sequence is circular, whatever its file says: `SEQUENCE=circular` or
        /// `SEQUENCE=linear` (repeatable; the sequence is named as `--reference` names it).
        /// Circular sequences are compared around the circle: a circular sequence about as long as
        /// the first one is reverse-complemented and rotated to start where that one starts, and
        /// against a circular reference a shorter sequence may run across its origin. FASTA files
        /// are linear unless told otherwise.
        #[arg(long = "topology", value_name = "SEQUENCE=circular|linear")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        topology: Vec<String>,
    },
    /// Report an open alignment: rows, consensus, identity, similarity, scores and
    /// view settings. With no `--id`, the alignment tab in front.
    AlignShow {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
    },
    /// Change how an open alignment is drawn, or its consensus. `--set KEY=VALUE`
    /// (repeatable) takes `columns-per-line`, `names`, `ruler`, `numbers`,
    /// `match-line`, `consensus`, `color-bases`, `shade-conservation`, `dots`,
    /// `match-symbol`, `similar-symbol`, `mismatch-symbol`, `gap-symbol`,
    /// `conserved-symbol`, `dot-symbol`, `features`, `primers`, `enzymes` (draw each
    /// sequence's features, primers or restriction sites; off by default),
    /// `enzyme-set` (which enzymes: an `enzymes` query such as `unique`), and the
    /// consensus settings `consensus-threshold` and `consensus-ambiguity`. `--reset` restores the
    /// defaults first. With neither, it only reports.
    AlignView {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
        #[arg(long = "set", value_name = "KEY=VALUE")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        set: Vec<String>,
        #[arg(long)]
        #[serde(default)]
        reset: bool,
    },
    /// Select part of an open alignment: `--rows 2-4` (1-based, default all rows) and
    /// `--start`/`--end` (0-based columns, `end` exclusive, default all columns); `--all`
    /// selects everything and `--clear` removes the selection. The selection is
    /// session state (it is not saved with the alignment); `align-copy` copies it.
    AlignSelect {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        rows: Option<String>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        start: Option<usize>,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        end: Option<usize>,
        #[arg(long)]
        #[serde(default)]
        all: bool,
        #[arg(long)]
        #[serde(default)]
        clear: bool,
    },
    /// The selected part of an open alignment as FASTA, one record per selected row
    /// (the aligned text, or with `--ungapped` only the residues). The GUI puts it on the
    /// clipboard; here it is in the response (`selected_text`), and `--out FILE`
    /// writes it.
    AlignCopy {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
        #[arg(long)]
        #[serde(default)]
        ungapped: bool,
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
    },
    /// Save an open alignment: `--format sfaln` (default; keeps everything and
    /// reopens in the app), `fasta` or `clustal`.
    AlignSave {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
        /// Where to write it.
        #[arg(long)]
        out: PathBuf,
        #[arg(long, default_value = "sfaln")]
        #[serde(default = "default_alignment_save_format")]
        format: String,
    },
    /// Make the consensus of an open alignment a new document, or write it as
    /// FASTA with `--out`. Gap columns are left out of the sequence.
    AlignConsensus {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
        /// A name for the new document (default `consensus`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name: Option<String>,
        /// Write the consensus to this FASTA file instead of opening a document.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
    },
    /// Close an open alignment (its tab).
    AlignClose {
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
    },
    /// Assemble a product from bins → the product(s).
    ///
    /// One verb, two document sources (ROADMAP decision 27). `inputs` is either
    /// a single `recipe.json` or a list of inline bin tokens
    /// `SOURCE[@5′..3′]` — `pUC19.gb@EcoRI..PstI`, `parts/*.gb@BsaI..BsaI`,
    /// `buffer:3@BsaI..BsaI`. Tokens naming only paths run locally in the
    /// calling process; anything naming a `buffer:` handle needs a live session
    /// and is forwarded to it. The GUI's **File → New Assembly… → Run** is the
    /// same request: both call `seqforge_bio::run_indices` and export through
    /// `seqforge_bio::write_products`.
    Assemble {
        /// Path/glob with optional `@5′..3′` (`EcoRI..PstI`, `BsaI..BsaI`,
        /// `pcr:fwd..rev`, `as-is`), `buffer:<n>`, or a single `recipe.json`.
        #[arg(value_name = "TOKEN")]
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        inputs: Vec<String>,
        /// Join method: `ligate` | `golden-gate` | `gibson` (`gibson:N` sets the fewest bases
        /// two ends must share, default 20).
        ///
        /// Serialized as `join`: the enum's own serde tag is `method` (the
        /// JSON-RPC method name), so the field cannot share it. The CLI flag
        /// stays `--method`.
        #[arg(long, default_value = "ligate")]
        #[serde(rename = "join", default = "default_join_method")]
        method: String,
        /// Intended topology: `circular` | `linear` | `any`.
        #[arg(long, default_value = "circular")]
        #[serde(default = "default_topology_intent")]
        topology: String,
        /// Default digest enzymes when a bin has no `@5′..3′`
        /// (one enzyme → `E..E`; two → `E1..E2`).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        enzymes: Option<String>,
        /// Combination mode: `all-to-all` (Cartesian product; default) or
        /// `zip` (positional 1:1; bins must share fragment count).
        #[arg(long, default_value = "all-to-all")]
        #[serde(default = "default_expand")]
        expand: String,
        /// Also write the resolved recipe as JSON to this path.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        emit_recipe: Option<PathBuf>,
        /// Report bins + combo count + join end-compatibility without products.
        #[arg(long)]
        #[serde(default)]
        dry_run: bool,
        /// Score each combo with a fidelity dataset (dry-run overlay only;
        /// never written into recipe.json).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fidelity_dataset: Option<String>,
        /// Include the RC-expanded subset ligation-frequency matrix on dry-run
        /// JSON. Requires `--fidelity-dataset`.
        #[arg(long)]
        #[serde(default)]
        fidelity_matrix: bool,
        /// Write each product into this directory (created if absent).
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<PathBuf>,
        /// Product format for `out`: `genbank` (default) or `fasta`.
        #[arg(long, default_value = "genbank")]
        #[serde(default = "default_product_format")]
        format: String,
        /// Name each product from a template instead of `role+role #n`.
        /// Brace-delimited tokens: `roles`, `n` (combo index), `i` (ordinal),
        /// `bin0`…`binN` (optionally `bin1:6`, or `bin1/2` for one
        /// `_`-separated field) — e.g. `VH-{bin1}-{bin2}`.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        name_template: Option<String>,
        /// Run only these combos: indices, `A-B` ranges, and `!` exclusions
        /// (`0-31,!12`). A bare exclusion means "all but these".
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        combos: Option<String>,
        /// Rotate each circular product so this point becomes position 1: a
        /// feature label (`Start`) or a 0-based index.
        #[arg(long)]
        #[serde(default, skip_serializing_if = "Option::is_none")]
        origin: Option<String>,
    },
    /// Undo the last edit on the active buffer.
    Undo {
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
    /// Redo the last undone edit on the active buffer.
    Redo {
        #[command(flatten)]
        #[serde(flatten)]
        target: Target,
    },
}

/// Serde default for `AddFeature.strand` (clap supplies it via `default_value`).
fn default_strand() -> String {
    "+".to_string()
}

/// serde defaults for [`ViewerRequest::Assemble`] (clap supplies these via
/// `default_value`; serde needs them for a socket payload that omits the field).
fn default_join_method() -> String {
    "ligate".to_string()
}

/// The position (0-based) in `hits` of the hit that is exactly the selection, if one is.
pub fn hit_position(hits: &[SearchHit], sel: Option<Selection>, len: usize) -> Option<usize> {
    let span = sel?.to_span(len);
    hits.iter().position(|h| h.span == span)
}

/// The hit to step to from the selection: the next one after the selected hit, or from a selection
/// that is not a hit, the first one starting after its start (the last one starting before it,
/// going back); round to the other end past the last. With no selection, the first (the last).
pub fn next_hit(hits: &[SearchHit], sel: Option<Selection>, len: usize, back: bool) -> usize {
    let n = hits.len();
    debug_assert!(n > 0);
    if let Some(i) = hit_position(hits, sel, len) {
        return if back { (i + n - 1) % n } else { (i + 1) % n };
    }
    let Some(sel) = sel else {
        return if back { n - 1 } else { 0 };
    };
    let at = sel.to_span(len).start;
    if back {
        hits.iter().rposition(|h| h.span.start < at).unwrap_or(n - 1)
    } else {
        hits.iter().position(|h| h.span.start > at).unwrap_or(0)
    }
}

fn default_topology_intent() -> String {
    "circular".to_string()
}

/// The selection that covers what `now` leaves out, on a sequence of `len` bases
/// (`select --invert`, Edit → Invert Selection).
///
/// - Nothing selected, or only a caret → the whole sequence.
/// - Everything selected → a caret at 0.
/// - Circular → the arc from the selection's end round to its start (it may cross the origin).
/// - Linear → the selection must touch an end; a stretch in the middle leaves two pieces, which
///   one selection cannot hold, so that is an error saying so.
pub fn invert_selection(
    now: Option<Selection>,
    len: usize,
    circular: bool,
) -> Result<Selection, DispatchError> {
    let span = now.map(|s| s.to_span(len));
    let Some(span) = span.filter(|s| s.len > 0) else {
        return Ok(if len == 0 { Selection::cursor(0) } else { Selection::range(0, len) });
    };
    if span.len >= len {
        return Ok(Selection::cursor(0));
    }
    if circular {
        return Ok(Selection::from_span(Span { start: span.end(len), len: len - span.len }, len));
    }
    if span.wraps(len) {
        // Not produced for a linear sequence, but its complement is the stretch it skips.
        return Ok(Selection::range(span.end(len), span.start));
    }
    let (lo, hi) = (span.start, span.start + span.len);
    if lo == 0 {
        Ok(Selection::range(hi, len))
    } else if hi == len {
        Ok(Selection::range(0, lo))
    } else {
        Err(DispatchError::InvalidInput(
            "the selection is in the middle of a linear sequence, so what it leaves out is two \
             pieces; select up to one end, or make the sequence circular"
                .into(),
        ))
    }
}

fn default_expand() -> String {
    "all-to-all".to_string()
}

impl ViewerRequest {
    /// Fold a sugar positional path into the target.
    ///
    /// `seqforge info x.gb` and `seqforge info --in x.gb` must build the same
    /// value; this is where they converge, once, right after parsing. An
    /// explicit `--in`/`--view` wins, so the two can never disagree silently.
    pub fn fold_positional_target(&mut self) {
        let input = match self {
            ViewerRequest::Info { input, .. }
            | ViewerRequest::Translate { input, .. }
            | ViewerRequest::Orfs { input, .. }
            | ViewerRequest::DetectFeatures { input, .. }
            | ViewerRequest::DetectPrimers { input, .. }
            | ViewerRequest::ClearSites { input, .. }
            | ViewerRequest::Digest { input, .. } => input.take(),
            _ => None,
        };
        if let Some(path) = input {
            if let Some(t) = self.target_mut() {
                if t.view.is_none() && t.path.is_none() {
                    *t = Target::path(path);
                }
            }
        }
    }

    /// The request's document [`Target`], if it addresses one.
    ///
    /// `None` for workspace-scoped variants (`Open` / `Close` / `Buffers` /
    /// `New` / `Assemble` / `Focus`), which name no single document. A `Some`
    /// carrying a default `Target` means "the active view" — exactly what an
    /// omitted `view` used to mean.
    pub fn target(&self) -> Option<&Target> {
        match self {
            ViewerRequest::GoTo { target, .. } => Some(target),
            ViewerRequest::Select { target, .. } => Some(target),
            ViewerRequest::SelectCut { target, .. } => Some(target),
            ViewerRequest::Display { target, .. } => Some(target),
            ViewerRequest::EnzymeListSave { target, .. } => Some(target),
            ViewerRequest::Find { target, .. } => Some(target),
            ViewerRequest::FindNext { target, .. } => Some(target),
            ViewerRequest::Enzymes { target, .. } => Some(target),
            ViewerRequest::Insert { target, .. } => Some(target),
            ViewerRequest::Delete { target, .. } => Some(target),
            ViewerRequest::Replace { target, .. } => Some(target),
            ViewerRequest::ReverseComplement { target, .. } => Some(target),
            ViewerRequest::Cut { target, .. } => Some(target),
            ViewerRequest::Copy { target, .. } => Some(target),
            ViewerRequest::Paste { target, .. } => Some(target),
            ViewerRequest::AddFeature { target, .. } => Some(target),
            ViewerRequest::Info { target, .. } => Some(target),
            ViewerRequest::Translate { target, .. } => Some(target),
            ViewerRequest::ReverseTranslate { target, .. } => Some(target),
            ViewerRequest::TranslateToDocument { target, .. } => Some(target),
            ViewerRequest::ProteinProperties { target, .. } => Some(target),
            ViewerRequest::Number { target, .. } => Some(target),
            ViewerRequest::Liabilities { target, .. } => Some(target),
            ViewerRequest::Motifs { target, .. } => Some(target),
            ViewerRequest::AntibodyRegions { target, .. } => Some(target),
            ViewerRequest::Cdrs { target, .. } => Some(target),
            ViewerRequest::CdrGraft { target, .. } => Some(target),
            ViewerRequest::Blast { target, .. } => Some(target),
            ViewerRequest::Mutations { target, .. } => Some(target),
            ViewerRequest::ReformatInfo { target } => Some(target),
            ViewerRequest::Reformat { target, .. } => Some(target),
            ViewerRequest::Orfs { target, .. } => Some(target),
            ViewerRequest::FindPrimerSites { target, .. } => Some(target),
            ViewerRequest::ListFeatures { target, .. } => Some(target),
            ViewerRequest::ListPrimers { target, .. } => Some(target),
            ViewerRequest::DetectFeatures { target, .. } => Some(target),
            ViewerRequest::DetectPrimers { target, .. } => Some(target),
            ViewerRequest::ClearSites { target, .. } => Some(target),
            ViewerRequest::DesignPrimers { target, .. } => Some(target),
            ViewerRequest::RemoveFeature { target, .. } => Some(target),
            ViewerRequest::RemoveFeatures { target, .. } => Some(target),
            ViewerRequest::RenameFeature { target, .. } => Some(target),
            ViewerRequest::UpdateFeature { target, .. } => Some(target),
            ViewerRequest::AddPrimer { target, .. } => Some(target),
            ViewerRequest::UpdatePrimer { target, .. } => Some(target),
            ViewerRequest::RescanPrimer { target, .. } => Some(target),
            ViewerRequest::AddPrimerSite { target, .. } => Some(target),
            ViewerRequest::RemovePrimer { target, .. } => Some(target),
            ViewerRequest::RemovePrimers { target, .. } => Some(target),
            ViewerRequest::Pcr { target, .. } => Some(target),
            ViewerRequest::Digest { target, .. } => Some(target),
            ViewerRequest::Save { target, .. } => Some(target),
            ViewerRequest::SaveAs { target, .. } => Some(target),
            ViewerRequest::Undo { target, .. } => Some(target),
            ViewerRequest::Redo { target, .. } => Some(target),
            ViewerRequest::SetOrigin { target, .. } => Some(target),
            ViewerRequest::Look { target, .. } => Some(target),
            ViewerRequest::Linearize { target, .. } => Some(target),
            ViewerRequest::Circularize { target, .. } => Some(target),
            ViewerRequest::Open { .. }
            | ViewerRequest::Close
            | ViewerRequest::CloseAll { .. }
            | ViewerRequest::Buffers
            | ViewerRequest::Panels { .. } | ViewerRequest::Reveal { .. } | ViewerRequest::Files { .. }
            | ViewerRequest::New { .. } // creates its own view
            | ViewerRequest::BenchlingOpen { .. }
            | ViewerRequest::UniprotOpen { .. }
            | ViewerRequest::NcbiOpen { .. }
            | ViewerRequest::RecordSearch { .. }
            | ViewerRequest::ClearSitesBatch { .. }
            | ViewerRequest::ReverseTranslateBatch { .. }
            | ViewerRequest::AssemblyDesign { .. }
            | ViewerRequest::EnzymeLists
            | ViewerRequest::EnzymeListDelete { .. }
            | ViewerRequest::EnzymeDefault { .. }
            | ViewerRequest::CommonFeatures { .. }
            | ViewerRequest::CommonFeatureAdd { .. }
            | ViewerRequest::CommonFeatureEdit { .. }
            | ViewerRequest::CommonFeatureRemove { .. }
            | ViewerRequest::CommonPrimers { .. }
            | ViewerRequest::CommonPrimerAdd { .. }
            | ViewerRequest::CommonPrimerEdit { .. }
            | ViewerRequest::CommonPrimerRemove { .. }
            | ViewerRequest::FeatureKinds
            | ViewerRequest::FeatureKindSet { .. }
            | ViewerRequest::FeatureKindRemove { .. }
            | ViewerRequest::FeatureKindsReset
            | ViewerRequest::LiabilityRules
            | ViewerRequest::LiabilityRuleSet { .. }
            | ViewerRequest::LiabilityRuleRemove { .. }
            | ViewerRequest::LiabilityRulesReset
        | ViewerRequest::MotifRules
        | ViewerRequest::MotifRuleSet { .. }
        | ViewerRequest::MotifRuleRemove { .. }
        | ViewerRequest::MotifRulesReset
        | ViewerRequest::AntibodyRegionRules
        | ViewerRequest::AntibodyRegionSet { .. }
        | ViewerRequest::AntibodyRegionRemove { .. }
        | ViewerRequest::AntibodyRegionsReset
        | ViewerRequest::ConfigCsvRestore { .. }
            | ViewerRequest::FcMutations
            | ViewerRequest::FcMutationSet { .. }
            | ViewerRequest::FcMutationRemove { .. }
            | ViewerRequest::FcMutationsReset { .. }
            | ViewerRequest::ConstantReferences
            | ViewerRequest::ConstantReferenceSet { .. }
            | ViewerRequest::ConstantReferenceRemove { .. }
            | ViewerRequest::ConstantReferencesReset
            | ViewerRequest::Keybindings
            | ViewerRequest::KeybindingSet { .. }
            | ViewerRequest::KeybindingReset { .. }
            | ViewerRequest::Themes
            | ViewerRequest::ThemeSave { .. }
            | ViewerRequest::ThemeDelete { .. }
            | ViewerRequest::ThemeExport { .. }
            | ViewerRequest::ThemeImport { .. }
            | ViewerRequest::ConfigList { .. }
            | ViewerRequest::ConfigGet { .. }
            | ViewerRequest::ConfigSet { .. }
            | ViewerRequest::ConfigReset { .. }
            | ViewerRequest::ConfigScheme { .. }
            | ViewerRequest::ConfigReload
            | ViewerRequest::UnpackFasta { .. }
            | ViewerRequest::ExportFiles { .. }
            | ViewerRequest::Assemble { .. } // creates its own view(s)
            | ViewerRequest::CodonTables { .. }
            | ViewerRequest::Align { .. } // names its own sequences
            | ViewerRequest::TraceAlign { .. } // names its own reads
            | ViewerRequest::AlignShow { .. }
            | ViewerRequest::AlignView { .. }
            | ViewerRequest::AlignSelect { .. }
            | ViewerRequest::AlignCopy { .. }
            | ViewerRequest::AlignSave { .. }
            | ViewerRequest::AlignConsensus { .. }
            | ViewerRequest::AlignClose { .. }
            | ViewerRequest::Focus { .. } => None,
        }
    }

    /// Mutable [`Self::target`], so a shell can collapse a `Path` target into
    /// the view it opened before dispatch — after which nothing downstream can
    /// tell how the document was addressed.
    pub fn target_mut(&mut self) -> Option<&mut Target> {
        match self {
            ViewerRequest::GoTo { target, .. } => Some(target),
            ViewerRequest::Select { target, .. } => Some(target),
            ViewerRequest::SelectCut { target, .. } => Some(target),
            ViewerRequest::Display { target, .. } => Some(target),
            ViewerRequest::EnzymeListSave { target, .. } => Some(target),
            ViewerRequest::Find { target, .. } => Some(target),
            ViewerRequest::FindNext { target, .. } => Some(target),
            ViewerRequest::Enzymes { target, .. } => Some(target),
            ViewerRequest::Insert { target, .. } => Some(target),
            ViewerRequest::Delete { target, .. } => Some(target),
            ViewerRequest::Replace { target, .. } => Some(target),
            ViewerRequest::ReverseComplement { target, .. } => Some(target),
            ViewerRequest::Cut { target, .. } => Some(target),
            ViewerRequest::Copy { target, .. } => Some(target),
            ViewerRequest::Paste { target, .. } => Some(target),
            ViewerRequest::AddFeature { target, .. } => Some(target),
            ViewerRequest::Info { target, .. } => Some(target),
            ViewerRequest::Translate { target, .. } => Some(target),
            ViewerRequest::ReverseTranslate { target, .. } => Some(target),
            ViewerRequest::TranslateToDocument { target, .. } => Some(target),
            ViewerRequest::ProteinProperties { target, .. } => Some(target),
            ViewerRequest::Number { target, .. } => Some(target),
            ViewerRequest::Liabilities { target, .. } => Some(target),
            ViewerRequest::Motifs { target, .. } => Some(target),
            ViewerRequest::AntibodyRegions { target, .. } => Some(target),
            ViewerRequest::Cdrs { target, .. } => Some(target),
            ViewerRequest::CdrGraft { target, .. } => Some(target),
            ViewerRequest::Blast { target, .. } => Some(target),
            ViewerRequest::Mutations { target, .. } => Some(target),
            ViewerRequest::ReformatInfo { target } => Some(target),
            ViewerRequest::Reformat { target, .. } => Some(target),
            ViewerRequest::Orfs { target, .. } => Some(target),
            ViewerRequest::FindPrimerSites { target, .. } => Some(target),
            ViewerRequest::ListFeatures { target, .. } => Some(target),
            ViewerRequest::ListPrimers { target, .. } => Some(target),
            ViewerRequest::DetectFeatures { target, .. } => Some(target),
            ViewerRequest::DetectPrimers { target, .. } => Some(target),
            ViewerRequest::ClearSites { target, .. } => Some(target),
            ViewerRequest::DesignPrimers { target, .. } => Some(target),
            ViewerRequest::RemoveFeature { target, .. } => Some(target),
            ViewerRequest::RemoveFeatures { target, .. } => Some(target),
            ViewerRequest::RenameFeature { target, .. } => Some(target),
            ViewerRequest::UpdateFeature { target, .. } => Some(target),
            ViewerRequest::AddPrimer { target, .. } => Some(target),
            ViewerRequest::UpdatePrimer { target, .. } => Some(target),
            ViewerRequest::RescanPrimer { target, .. } => Some(target),
            ViewerRequest::AddPrimerSite { target, .. } => Some(target),
            ViewerRequest::RemovePrimer { target, .. } => Some(target),
            ViewerRequest::RemovePrimers { target, .. } => Some(target),
            ViewerRequest::Pcr { target, .. } => Some(target),
            ViewerRequest::Digest { target, .. } => Some(target),
            ViewerRequest::Save { target, .. } => Some(target),
            ViewerRequest::SaveAs { target, .. } => Some(target),
            ViewerRequest::Undo { target, .. } => Some(target),
            ViewerRequest::Redo { target, .. } => Some(target),
            ViewerRequest::SetOrigin { target, .. } => Some(target),
            ViewerRequest::Look { target, .. } => Some(target),
            ViewerRequest::Linearize { target, .. } => Some(target),
            ViewerRequest::Circularize { target, .. } => Some(target),
            ViewerRequest::Open { .. }
            | ViewerRequest::Close
            | ViewerRequest::CloseAll { .. }
            | ViewerRequest::Buffers
            | ViewerRequest::Panels { .. } | ViewerRequest::Reveal { .. } | ViewerRequest::Files { .. }
            | ViewerRequest::New { .. } // creates its own view
            | ViewerRequest::BenchlingOpen { .. }
            | ViewerRequest::UniprotOpen { .. }
            | ViewerRequest::NcbiOpen { .. }
            | ViewerRequest::RecordSearch { .. }
            | ViewerRequest::ClearSitesBatch { .. }
            | ViewerRequest::ReverseTranslateBatch { .. }
            | ViewerRequest::AssemblyDesign { .. }
            | ViewerRequest::EnzymeLists
            | ViewerRequest::EnzymeListDelete { .. }
            | ViewerRequest::EnzymeDefault { .. }
            | ViewerRequest::CommonFeatures { .. }
            | ViewerRequest::CommonFeatureAdd { .. }
            | ViewerRequest::CommonFeatureEdit { .. }
            | ViewerRequest::CommonFeatureRemove { .. }
            | ViewerRequest::CommonPrimers { .. }
            | ViewerRequest::CommonPrimerAdd { .. }
            | ViewerRequest::CommonPrimerEdit { .. }
            | ViewerRequest::CommonPrimerRemove { .. }
            | ViewerRequest::FeatureKinds
            | ViewerRequest::FeatureKindSet { .. }
            | ViewerRequest::FeatureKindRemove { .. }
            | ViewerRequest::FeatureKindsReset
            | ViewerRequest::LiabilityRules
            | ViewerRequest::LiabilityRuleSet { .. }
            | ViewerRequest::LiabilityRuleRemove { .. }
            | ViewerRequest::LiabilityRulesReset
        | ViewerRequest::MotifRules
        | ViewerRequest::MotifRuleSet { .. }
        | ViewerRequest::MotifRuleRemove { .. }
        | ViewerRequest::MotifRulesReset
        | ViewerRequest::AntibodyRegionRules
        | ViewerRequest::AntibodyRegionSet { .. }
        | ViewerRequest::AntibodyRegionRemove { .. }
        | ViewerRequest::AntibodyRegionsReset
        | ViewerRequest::ConfigCsvRestore { .. }
            | ViewerRequest::FcMutations
            | ViewerRequest::FcMutationSet { .. }
            | ViewerRequest::FcMutationRemove { .. }
            | ViewerRequest::FcMutationsReset { .. }
            | ViewerRequest::ConstantReferences
            | ViewerRequest::ConstantReferenceSet { .. }
            | ViewerRequest::ConstantReferenceRemove { .. }
            | ViewerRequest::ConstantReferencesReset
            | ViewerRequest::Keybindings
            | ViewerRequest::KeybindingSet { .. }
            | ViewerRequest::KeybindingReset { .. }
            | ViewerRequest::Themes
            | ViewerRequest::ThemeSave { .. }
            | ViewerRequest::ThemeDelete { .. }
            | ViewerRequest::ThemeExport { .. }
            | ViewerRequest::ThemeImport { .. }
            | ViewerRequest::ConfigList { .. }
            | ViewerRequest::ConfigGet { .. }
            | ViewerRequest::ConfigSet { .. }
            | ViewerRequest::ConfigReset { .. }
            | ViewerRequest::ConfigScheme { .. }
            | ViewerRequest::ConfigReload
            | ViewerRequest::UnpackFasta { .. }
            | ViewerRequest::ExportFiles { .. }
            | ViewerRequest::Assemble { .. } // creates its own view(s)
            | ViewerRequest::CodonTables { .. }
            | ViewerRequest::Align { .. } // names its own sequences
            | ViewerRequest::TraceAlign { .. } // names its own reads
            | ViewerRequest::AlignShow { .. }
            | ViewerRequest::AlignView { .. }
            | ViewerRequest::AlignSelect { .. }
            | ViewerRequest::AlignCopy { .. }
            | ViewerRequest::AlignSave { .. }
            | ViewerRequest::AlignConsensus { .. }
            | ViewerRequest::AlignClose { .. }
            | ViewerRequest::Focus { .. } => None,
        }
    }
}

/// Search a protein for `pattern` (case-insensitive, forward only): `X` in the pattern
/// matches any residue, and up to `mismatches` residues may differ.
pub fn find_residues(seq: &[u8], pattern: &[u8], mismatches: u8) -> Vec<SearchHit> {
    let n = pattern.len();
    if n == 0 || n > seq.len() {
        return Vec::new();
    }
    (0..=seq.len() - n)
        .filter(|&i| {
            let off = pattern
                .iter()
                .zip(&seq[i..i + n])
                .filter(|(p, s)| !p.eq_ignore_ascii_case(&b'X') && !p.eq_ignore_ascii_case(s))
                .count();
            off <= usize::from(mismatches)
        })
        .map(|i| SearchHit {
            span: Span::new(i, n),
            strand: Strand::Forward,
        })
        .collect()
}

/// The properties of a protein or a stretch of one (`protein-properties`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ProteinPropsInfo {
    /// Residues, not counting gaps and stops.
    pub length: usize,
    /// Residues that are not amino acids and were left out of the calculation.
    pub unknown: usize,
    /// Molecular weight (Da).
    pub weight: f64,
    /// Extinction coefficient at 280 nm (M⁻¹ cm⁻¹), cysteines reduced / in disulfides.
    pub ext_reduced: u32,
    pub ext_oxidised: u32,
    /// Absorbance of 1 mg/mL at 280 nm, cysteines reduced / in disulfides.
    pub abs_reduced: f64,
    pub abs_oxidised: f64,
    pub pi: f64,
    pub charge: f64,
    pub ph: f64,
    pub scale: String,
    pub aliphatic_index: f64,
    pub instability_index: f64,
    pub gravy: f64,
    /// Per amino acid, in alphabetical one-letter order.
    pub composition: Vec<AminoAcidCount>,
}

fn default_stretch_kind() -> String {
    "constant".to_string()
}

/// A stretch found by `number`: a constant region or a variable domain.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NumberingStretchInfo {
    /// `H` (heavy) or `L` (light).
    pub chain: String,
    /// The closest reference: for a constant region `human IgG1`, `human kappa`,
    /// `mouse IgG2a`…; for a variable domain its closest germline V gene.
    pub reference: String,
    /// `constant` or `variable`.
    #[serde(default = "default_stretch_kind")]
    pub kind: String,
    /// A variable domain's species (of its closest germline) and its J gene.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub j_gene: Option<String>,
    /// The stretch, `[start, end)` (0-based).
    pub start: usize,
    pub end: usize,
    /// The share of aligned residues identical to the reference.
    pub identity: f64,
    pub aligned: usize,
    /// False for a stretch that was recognized but has no numbering.
    pub numbered: bool,
}

/// One numbered residue.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NumberedResidueInfo {
    pub index: usize,
    pub residue: char,
    /// The number as written: `297`, `235A`.
    pub label: String,
    pub number: u32,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub insertion: Option<String>,
    /// `CH1`, `Hinge`, `CH2`, `CH3`, `CL` for a constant region; `FR1`…`FR4`, `CDR1`…`CDR3`
    /// for a variable domain.
    pub region: String,
    /// The reference residue, when this one differs (a variant).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub differs: Option<char>,
    /// Which of the stretches (by position in the response) it belongs to.
    pub stretch: usize,
}

/// What `mutations` found out about the antibody as a whole.
#[derive(Debug, Clone, PartialEq, Default, Serialize, Deserialize)]
pub struct MutationSummary {
    /// The species of the closest germlines / constant regions.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub species: Option<String>,
    /// The heavy-chain isotype of the constant region (`IgG1`, `IgG2a`...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub heavy: Option<String>,
    /// The light-chain type of the constant region (`kappa`, `lambda`).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub light: Option<String>,
    /// Engineering sets recognized in the constant region (`LALAPG`, `YTE`...), the largest
    /// set only where one contains another.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sets: Vec<EngineeringSetInfo>,
    /// Things worth saying about the chain as a whole, such as a CrossMab-style domain exchange.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub notes: Vec<String>,
}

/// A named set of constant-region mutations found in the antibody.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EngineeringSetInfo {
    pub name: String,
    /// What the set is for, from the Fc mutation tables.
    pub description: String,
    /// The category of its mutations (`Fc silencing`, `Half-life extension`...).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
}

/// One residue that differs from its reference (`mutations`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MutationInfo {
    /// 0-based index in the sequence.
    pub index: usize,
    /// The residue here, and the reference residue it replaces.
    pub residue: char,
    pub reference: char,
    /// The number as written: `234`, `235A`.
    pub label: String,
    /// `L234A`: reference, number, residue.
    pub name: String,
    /// `CH2`, `CDR1`...
    pub region: String,
    /// `constant` (against the wild type of the same isotype) or `germline`.
    pub kind: String,
    /// Which of the response's stretches it lies in.
    pub stretch: usize,
    /// The engineering set it belongs to, when it is part of one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub set: Option<String>,
    /// What a known mutation is for (`Fc silencing`...) and a sentence on it, from the Fc
    /// mutation tables; empty for one the tables do not list and for germline differences.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub category: Option<String>,
    /// The category's color, `#RRGGBB`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub category_color: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

/// One row of the known-mutations table (`fc-mutations`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FcMutationRow {
    pub name: String,
    pub category: String,
    pub description: String,
}

/// One engineering set of the patterns table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FcPatternRow {
    pub name: String,
    /// Its mutations, joined by `|`.
    pub mutations: String,
    pub description: String,
    /// The category it is filed under (one of the categories table).
    #[serde(default)]
    pub category: String,
}

/// One category of the categories table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FcCategoryRow {
    pub name: String,
    pub order: u32,
    pub color_hint: String,
}

/// One reference constant region (`constant-references`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ConstantReferenceInfo {
    pub name: String,
    /// `heavy` or `light`.
    pub chain: String,
    /// The family that numbers it: `heavy`, `kappa`, `lambda` or `none`.
    pub via: String,
    pub sequence: String,
}

/// A constant region found in a protein (`reformat-info`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReformatRegionInfo {
    /// `[start, end)` in the sequence, 0-based.
    pub start: usize,
    pub end: usize,
    /// `heavy` or `light`.
    pub chain: String,
    /// The isotype it matched: `human IgG1`, `human kappa`…
    pub reference: String,
    /// The EU numbers of its first and last numbered residue.
    pub first_label: String,
    pub last_label: String,
    /// `plain`, `crossmab-heavy` (a VH joined to a CL) or `crossmab-light` (a VL joined to a CH1).
    #[serde(default)]
    pub kind: String,
    /// The chain of the variable domain just before it (`H`, `K` or `L`), when one was found.
    #[serde(default)]
    pub variable: Option<String>,
    /// How many residues of CrossMab spacer `start` includes.
    #[serde(default)]
    pub spacer: usize,
    /// For a CrossMab: the light-chain CL and the heavy isotype it carries.
    #[serde(default)]
    pub light_reference: Option<String>,
    #[serde(default)]
    pub heavy_reference: Option<String>,
}

/// An isotype the constant region can be changed to (`reformat-info`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReformatIsotypeInfo {
    pub name: String,
    /// `heavy` or `light`.
    pub chain: String,
}

/// One command's keyboard shortcut (`keybindings`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct KeybindingInfo {
    pub id: String,
    pub label: String,
    /// The key combination in force, `cmd+shift+f` style; `None` when the command has none.
    pub chord: Option<String>,
    /// The combination the command comes with.
    pub default: Option<String>,
    /// Whether the user changed it (a different combination, or none).
    pub custom: bool,
    /// A fixed shortcut (Copy, Undo …) that cannot be changed.
    pub fixed: bool,
}

/// One liability rule (`liability-rules`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LiabilityRuleInfo {
    pub id: String,
    pub class: String,
    pub motif: String,
    /// Severity in a CDR, a framework and a constant domain.
    pub cdr: String,
    pub framework: String,
    pub constant: String,
    pub note: String,
}

/// One motif rule (`motif-rules`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MotifRuleInfo {
    pub id: String,
    pub class: String,
    pub motif: String,
    pub note: String,
}

/// One motif found by `motifs`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MotifInfo {
    /// The residues, `[start, end)` (0-based).
    pub start: usize,
    pub end: usize,
    pub rule: String,
    pub class: String,
    /// The first residue and its position, `N5`.
    pub label: String,
    /// The residues the hit covers.
    pub residues: String,
    pub note: String,
}

/// One antibody region rule (`antibody-region-rules`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RegionRuleInfo {
    pub id: String,
    pub class: String,
    pub scheme: String,
    pub chain: String,
    pub spec: String,
    pub note: String,
}

/// One antibody region found by `antibody-regions`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RegionInfo {
    pub rule: String,
    pub class: String,
    pub scheme: String,
    /// The chain it was found in (`H` or `L`) and what that stretch is (`human IgG1`).
    pub chain: String,
    pub reference: String,
    /// The first and last residue of the region, `[start, end)` (0-based); the residues need not
    /// be next to each other (see `indices`).
    pub start: usize,
    pub end: usize,
    /// Every residue of the region (0-based), in sequence order.
    pub indices: Vec<usize>,
    /// Each residue and its number, `I253`.
    pub residues: Vec<String>,
    /// `intact`, `differs` or `partial`.
    pub status: String,
    /// What is different (`H435R (expected H)`) and which positions the protein lacks.
    pub differences: Vec<String>,
    pub missing: Vec<String>,
    pub note: String,
}

/// One CDR of a variable domain (`cdrs`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CdrInfo {
    /// `CDR1`, `CDR2` or `CDR3`.
    pub name: String,
    /// The residues, `[start, end)` (0-based).
    pub start: usize,
    pub end: usize,
    /// The numbers of the first and last residue, as written (`27`, `111A`).
    pub first: String,
    pub last: String,
    pub sequence: String,
}

/// One variable domain and its CDRs (`cdrs`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CdrDomainInfo {
    /// `H` (heavy) or `L` (light).
    pub chain: String,
    /// The closest germline V gene.
    pub reference: String,
    /// The domain, `[start, end)` (0-based).
    pub start: usize,
    pub end: usize,
    pub cdrs: Vec<CdrInfo>,
}

/// One match of `record-search`: a sequence that can be opened with its `id`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RecordMatchInfo {
    /// What to open it with: a UniProt accession, an NCBI accession or a Benchling registry ID.
    pub id: String,
    /// Its short name (UniProt entry name, NCBI record name, Benchling name).
    pub name: String,
    /// A longer description (protein name and gene, record title, schema).
    pub description: String,
    /// The species, when the source names one.
    pub organism: String,
    /// The length in residues or bases, when known.
    pub length: Option<usize>,
    /// `protein` or `nucleotide`.
    pub molecule: String,
}

/// One BLAST hit (`blast`): a database sequence and its best alignment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BlastHitInfo {
    /// The accession to open it with (`ncbi-open`).
    pub accession: String,
    pub title: String,
    /// The organism, when NCBI names one.
    pub organism: String,
    /// The length of the database sequence.
    pub length: usize,
    pub bit_score: f64,
    pub evalue: f64,
    /// Identical residues as a percentage of the alignment.
    pub identity: f64,
    /// Where the alignment sits in the query and the hit, 1-based inclusive.
    pub query_from: usize,
    pub query_to: usize,
    pub hit_from: usize,
    pub hit_to: usize,
    pub align_len: usize,
}

/// One liability found by `liabilities`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LiabilityInfo {
    /// The residues, `[start, end)` (0-based).
    pub start: usize,
    pub end: usize,
    pub rule: String,
    pub class: String,
    /// `info`, `low`, `medium` or `high`.
    pub severity: String,
    /// `CDR2`, `CH2` …; empty outside a numbered domain.
    pub region: String,
    /// The first residue and its number, `N54`.
    pub label: String,
    /// The residues the hit covers.
    pub residues: String,
    pub note: String,
    /// A site that is meant to be there (the Fc glycan at EU 297).
    #[serde(default)]
    pub expected: bool,
}

/// One amino acid's count in a [`ProteinPropsInfo`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AminoAcidCount {
    pub aa: char,
    pub three: String,
    pub name: String,
    pub count: usize,
    pub percent: f64,
}

/// One open document, as reported by `buffers`. `index` is the stable 1-based
/// handle used to `focus` it (also accepts the path/basename).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DocInfo {
    pub index: usize,
    pub name: String,
    pub path: Option<PathBuf>,
    pub dirty: bool,
    pub active: bool,
}

/// Response returned from `dispatch`. Each variant carries the data relevant
/// to that command so callers (CLI, agents) can act on it without parsing text.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
// The alignment response carries a whole alignment; boxing it would change every consumer.
#[allow(clippy::large_enum_variant)]
pub enum ViewerResponse {
    /// Open or Close succeeded.
    Ok,
    /// `buffers` — the open documents in tab order.
    Buffers { count: usize, docs: Vec<DocInfo> },
    /// GoTo — 1-based position the viewer navigated to.
    Navigated { position: usize },
    /// `Select` — the range now selected (`start == end` is a caret).
    Selected { start: usize, end: usize },
    /// The enzyme-list verbs — the saved lists and the default, *after* the
    /// verb ran (so `enzyme-list-save` echoes the new state).
    EnzymeLists {
        lists: Vec<EnzymeListInfo>,
        /// A list name or built-in preset keyword; `None` = no default.
        default: Option<String>,
    },
    /// `UnpackFasta` — the single-sequence files written.
    Unpacked {
        /// The multi-sequence file that was split.
        source: String,
        /// The (sub)folder the files were written to.
        dir: String,
        /// How many files were written (== `files.len()`).
        count: usize,
        /// File names (inside `dir`), in record order.
        files: Vec<String>,
        /// Records skipped because they had no sequence.
        skipped: Vec<String>,
    },
    /// `ConfigCsvRestore` — the table put back and the file rewritten.
    ConfigCsvRestored {
        /// The table's title (`Liability rules`).
        table: String,
        /// The file that was rewritten.
        path: String,
    },
    /// `ExportFiles` — what was written.
    Exported {
        /// The files written, in order.
        written: Vec<String>,
        /// How many sequences or peptides they hold.
        records: usize,
        /// Inputs left out, each `name: why`.
        skipped: Vec<String>,
    },
    /// `Panels` — which panels are showing, after the verb.
    Panels {
        files: bool,
        inspector: bool,
        minimap: bool,
        terminal: bool,
    },
    /// `Display` — the translation/feature layer state of the view, after the verb.
    Display {
        /// Active reading-frame lanes as labels (`+1` … `-3`), in display order.
        frames: Vec<String>,
        cds: bool,
        orfs: bool,
        run_on: bool,
        features: bool,
        orf_min_aa: usize,
        orf_stop_to_stop: bool,
        orf_forward_only: bool,
        primers: bool,
        enzymes: bool,
        translations: bool,
        /// The antibody numbering drawn: `eu` or `off`.
        #[serde(default)]
        numbering: String,
    },
    /// The config verbs — the keys asked about (`config-list` / `-get`), or the
    /// ones just changed (`-set` / `-reset` / `-scheme`), with their values.
    Config { entries: Vec<ConfigEntry> },
    /// Find — all matching hits (empty when the pattern was cleared).
    SearchResults { count: usize, hits: Vec<SearchHit> },
    /// `FindNext` — which hit is now selected (`index` is 1-based) of how many, and its span
    /// (`start..end`; `start > end` when it crosses the origin).
    SearchStep { index: usize, count: usize, start: usize, end: usize },
    /// Enzymes — all cut sites found (empty when the enzyme list was cleared).
    CutSites {
        count: usize,
        sites: Vec<CutSite>,
        methylation: MethylContext,
        /// Parallel to `sites` — derived verdicts under `methylation`.
        methyl_states: Vec<MethylState>,
    },
    /// An editor write-op (insert/delete/replace/RC/cut/paste/undo/redo/feature)
    /// succeeded; `len` is the buffer length after the edit. `changed` is false
    /// for a no-op Undo/Redo (empty history) so callers can report "nothing to
    /// undo" without it being an error.
    Edited { len: usize, changed: bool },
    /// `AddFeature` — the new feature's session-scoped id (use it to
    /// remove/rename), and the buffer length after the add.
    FeatureAdded { id: FeatureId, len: usize },
    /// `AddPrimer` — the new primer's session-scoped id (use it to
    /// update/remove), and the buffer length after the add.
    PrimerAdded { id: PrimerId, len: usize },
    /// `ListFeatures` — every feature on the buffer, in definition order.
    ///
    /// `count` mirrors `SearchResults`/`CutSites`: every list response carries
    /// one, so a caller can read the size without walking the items.
    Features {
        count: usize,
        features: Vec<FeatureInfo>,
    },
    /// `CommonFeatures` / `CommonFeatureAdd` — library entries (the matches, or
    /// the one just added).
    CommonFeatures {
        count: usize,
        features: Vec<CommonFeatureInfo>,
        /// Rows of the user's library that could not be read.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        warnings: Vec<String>,
    },
    /// `DetectFeatures` — every library entry found, in position order, and how
    /// many were added to the document (`0` unless `--add`).
    DetectedFeatures {
        count: usize,
        added: usize,
        hits: Vec<DetectedFeature>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        warnings: Vec<String>,
    },
    /// `CommonPrimers` / `CommonPrimerAdd` / `CommonPrimerEdit` — library entries.
    CommonPrimers {
        count: usize,
        primers: Vec<CommonPrimerInfo>,
        /// Rows of the user's library that could not be read.
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        warnings: Vec<String>,
    },
    /// `DetectPrimers` — every library primer found, in position order, and how
    /// many were added to the document (`0` unless `--add`).
    DetectedPrimers {
        count: usize,
        added: usize,
        hits: Vec<DetectedPrimer>,
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        warnings: Vec<String>,
    },
    /// `FeatureKinds` / `FeatureKindSet` / `FeatureKindsReset` — rows of the
    /// feature-kinds table (all of them, or the one just written).
    FeatureKinds {
        count: usize,
        kinds: Vec<FeatureKindInfo>,
        /// Problems found reading the user's table (the rest still loaded).
        #[serde(default, skip_serializing_if = "Vec::is_empty")]
        warnings: Vec<String>,
    },
    /// `CodonTables` — the codon usage tables available (shipped and fetched).
    CodonTables {
        count: usize,
        tables: Vec<CodonTableInfo>,
    },
    /// `ClearSites` — what the clean-up found and did.
    SitesCleared {
        sequence_length: usize,
        /// Per enzyme: sites before and after.
        enzymes: Vec<EnzymeCountInfo>,
        /// Every site removed, with the bases before and after.
        changes: Vec<SiteChangeInfo>,
        /// Distinct bases that differ from the original.
        bases_changed: usize,
        /// Sites that could not be removed.
        unresolved: Vec<UnresolvedSiteInfo>,
        /// With `--preserve-aa`: whether every coding region still encodes the
        /// same protein (always `true` unless something went wrong).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        protein_preserved: Option<bool>,
        /// With `--preserve-aa`: which bases were treated as coding.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        coding_basis: Option<String>,
        /// The open document was edited.
        applied: bool,
        /// Where the cleaned copy was written (`--out`).
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<String>,
        /// A search hit its work limit; some sites may be removable with more
        /// effort.
        #[serde(default)]
        gave_up_early: bool,
    },
    /// `ReverseTranslate` with an optimization option on, and `ReverseTranslateBatch` — one
    /// line per protein.
    ReverseTranslated {
        /// `open documents`, the folder, or the one document.
        scope: String,
        documents: Vec<ReverseDocInfo>,
    },
    /// `CdrGraft` — the acceptors, CDRs, Vernier zone and graft.
    CdrGrafted {
        chain: String,
        scheme: String,
        donor: String,
        species: String,
        v_gene: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        j_gene: Option<String>,
        /// Share of the donor's FR1-3 residues the chosen V gene already had (0 to 1).
        donor_identity: f64,
        acceptors: Vec<GraftAcceptorInfo>,
        cdrs: Vec<GraftCdrInfo>,
        vernier: Vec<GraftVernierInfo>,
        /// The donor's sequence and the graft, over the stretch returned.
        donor_sequence: String,
        sequence: String,
        warnings: Vec<String>,
        /// The new document was opened.
        built: bool,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        out: Option<String>,
        /// The back-mutant library, when one was written.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        library: Option<GraftLibraryInfo>,
    },
    /// `AssemblyDesign` — the parts, junctions, primers and product of a designed assembly.
    AssemblyDesigned {
        method: String,
        topology: String,
        parts: Vec<AssemblyPartInfo>,
        junctions: Vec<AssemblyJunctionInfo>,
        /// The primers to order for the PCR parts, with their tails.
        primers: Vec<DesignedPrimerInfo>,
        /// What the assembly makes, or `None` when it does not close.
        product: Option<AssemblyProductInfo>,
        /// The chance a Golden Gate set ligates correctly (0 to 1), when it can be scored.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fidelity: Option<f64>,
        /// What is wrong or worth knowing.
        warnings: Vec<String>,
        /// The assembly was built and its results opened.
        built: bool,
    },
    /// `TraceAlign` — what became of each read.
    TraceAligned {
        alignments: Vec<TraceAlignmentInfo>,
        /// Reads that were not aligned, and why.
        unaligned: Vec<TraceProblemInfo>,
    },
    /// `DesignPrimers` — the ranked primer sets for the target.
    PrimersDesigned {
        template_len: usize,
        /// The target, 0-based half-open.
        start: usize,
        end: usize,
        sets: Vec<PrimerSetInfo>,
        /// With `--add`: how many primers went onto the document.
        added: usize,
    },
    /// `ClearSitesBatch` — one line per document.
    SitesClearedBatch {
        /// `open documents` or the folder that was cleaned.
        scope: String,
        documents: Vec<BatchSiteDocInfo>,
    },
    /// `Themes` / `ThemeSave` / `ThemeDelete` / `ThemeExport` / `ThemeImport` —
    /// the themes now available and the active one.
    Themes {
        active: String,
        themes: Vec<ThemeInfo>,
    },
    /// `ListPrimers` — every primer on the buffer (definition order) with its
    /// derived attachment state + QC.
    Primers {
        count: usize,
        primers: Vec<PrimerInfo>,
    },
    /// `Digest` — the virtual fragment set over the source, plus any methylation
    /// warnings. A projection (nothing materialized); the Fragments view and
    /// CLI/agent read the same shape.
    Fragments {
        /// The digested document.
        name: String,
        /// The **canonical** resolved enzyme query — what a preset like
        /// `golden gate` expanded to. Worth reporting because the request only
        /// records what the caller typed, and the GUI persists this same string
        /// as the Fragments view's title.
        enzymes: String,
        count: usize,
        fragments: Vec<FragmentInfo>,
        warnings: Vec<String>,
    },
    /// `Info` — the document summary. `path` is `None` for a scratch buffer.
    DocumentInfo {
        name: String,
        length: usize,
        topology: String,
        features: usize,
        primers: usize,
        #[serde(skip_serializing_if = "Option::is_none")]
        path: Option<std::path::PathBuf>,
    },
    /// `Translate` — the protein for one range/strand/frame.
    Translation {
        name: String,
        start: usize,
        end: usize,
        strand: String,
        frame: usize,
        protein: String,
        /// Residue count (the protein's length, not the nucleotide range's).
        length: usize,
        /// Residues in `protein` that lie past the requested range
        /// (`--through-stop`); `0` otherwise.
        #[serde(default)]
        run_on: usize,
        /// Whether the run-on ended at a stop codon (vs. the end of a linear
        /// molecule). Meaningful only when `run_on > 0`.
        #[serde(default)]
        run_on_stopped: bool,
    },
    /// `Orfs` — every ORF passing `min_aa`, in position order.
    Orfs {
        name: String,
        count: usize,
        orfs: Vec<OrfInfo>,
    },
    /// `FindPrimerSites` — every place the oligo anneals.
    PrimerSites {
        /// The queried oligo, upper-cased.
        oligo: String,
        count: usize,
        sites: Vec<PrimerSiteInfo>,
    },
    /// `Align` and the `align-*` verbs — the aligned rows (one per sequence, in
    /// input order, `-` for a gap), the consensus, how many columns are fully
    /// conserved, and for every pair its identity, similarity and alignment score.
    /// `identity` and `similarity` are the means over the distinct pairs. `written`
    /// is the file just written; `id` is the open alignment (a tab) when there is one.
    Alignment {
        names: Vec<String>,
        rows: Vec<String>,
        consensus: String,
        columns: usize,
        conserved: usize,
        identity: f64,
        pairwise: Vec<Vec<f64>>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
        /// The open alignment this describes, if it is open in the app.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        id: Option<crate::AlignId>,
        /// `msa`, `pairwise` or `reference`.
        #[serde(default)]
        alignment_kind: String,
        /// The method as a phrase (`progressive`, `local pairwise`…).
        #[serde(default)]
        algorithm: String,
        /// The reference row, for a reference alignment.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        reference: Option<usize>,
        /// Per row, the `[start, end)` stretch of its sequence the row shows.
        #[serde(default)]
        spans: Vec<(usize, usize)>,
        /// The mean similarity over the distinct pairs.
        #[serde(default)]
        similarity: f64,
        /// Similarity between every pair.
        #[serde(default)]
        similarity_matrix: Vec<Vec<f64>>,
        /// The alignment score of every pair.
        #[serde(default)]
        scores: Vec<Vec<f64>>,
        /// For every pair, the columns with the same residue, the columns with the same or a
        /// similar one, and the columns of the aligned stretch they are counted out of
        /// (`identical[i][j]` / `total[i][j]`).
        #[serde(default)]
        identical: Vec<Vec<usize>>,
        #[serde(default)]
        similar: Vec<Vec<usize>>,
        #[serde(default)]
        total: Vec<Vec<usize>>,
        /// The view and consensus settings, as `key=value` (the `align-view` keys).
        #[serde(default)]
        view: Vec<String>,
        /// What is selected in the open alignment, if anything.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        selection: Option<crate::AlignSelection>,
        /// `align-copy`: the selection as FASTA.
        #[serde(default, skip_serializing_if = "Option::is_none")]
        selected_text: Option<String>,
    },
    /// `Number` — the constant-region stretches found, and every numbered residue.
    Numbering {
        scheme: String,
        stretches: Vec<NumberingStretchInfo>,
        residues: Vec<NumberedResidueInfo>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `Mutations` — the antibody's species, isotype, closest germlines and mutations.
    Mutations {
        scheme: String,
        summary: MutationSummary,
        /// The constant regions and variable domains found.
        stretches: Vec<NumberingStretchInfo>,
        mutations: Vec<MutationInfo>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `ConstantReferences` / `ConstantReferenceSet` / `ConstantReferenceRemove` /
    /// `ConstantReferencesReset` — the reference constant regions after the call.
    ConstantReferences {
        references: Vec<ConstantReferenceInfo>,
        /// Whether the table is the user's own (`constant_references.csv`).
        user_table: bool,
    },
    /// `ReformatInfo` — what reformatting can work with.
    ReformatInfo {
        /// The constant regions found in the document.
        regions: Vec<ReformatRegionInfo>,
        /// Every isotype the constant region can be changed to.
        isotypes: Vec<ReformatIsotypeInfo>,
        /// The mutation patterns (from the mutation tables).
        patterns: Vec<FcPatternRow>,
        /// What the sequence's make-up says: for example that it is a CrossMab chain (a VH joined
        /// to a CL, or a VL to a CH1).
        #[serde(default)]
        notes: Vec<String>,
    },
    /// `Reformat` — what was (or, with `--check`, would be) made.
    Reformatted {
        /// Whether this was only a check: nothing was created.
        checked: bool,
        /// The new document's name.
        name: String,
        /// The isotype given.
        isotype: String,
        /// What was replaced in the original, `[start, end)` (0-based), and its EU numbers.
        cut_start: usize,
        cut_end: usize,
        replaced_first: Option<String>,
        replaced_last: Option<String>,
        /// The new constant region in the new sequence, `[start, end)`, and its EU numbers.
        inserted_start: usize,
        inserted_end: usize,
        new_first: Option<String>,
        new_last: Option<String>,
        /// The mutations made, as written.
        mutations: Vec<String>,
        /// The spacer added before the new region (empty when none, or already there).
        #[serde(default)]
        spacer_added: String,
        /// The new sequence's length.
        length: usize,
        /// Problems found (a check reports them; otherwise they refuse the reformat).
        errors: Vec<String>,
    },
    /// `Keybindings` / `KeybindingSet` / `KeybindingReset` — every shortcut after the call.
    Keybindings { bindings: Vec<KeybindingInfo> },
    /// `FcMutations` / `FcMutationSet` / `FcMutationRemove` / `FcMutationsReset` — the three
    /// Fc mutation tables after the call.
    FcMutations {
        mutations: Vec<FcMutationRow>,
        patterns: Vec<FcPatternRow>,
        categories: Vec<FcCategoryRow>,
        /// The tables that are the user's own copy (`mutation`, `pattern`, `category`).
        user_tables: Vec<String>,
    },
    /// `LiabilityRules` / `LiabilityRuleSet` / `LiabilityRuleRemove` /
    /// `LiabilityRulesReset` — the rules table after the call.
    LiabilityRules {
        rules: Vec<LiabilityRuleInfo>,
        /// Whether the table is the user's own (`liability_rules.csv`) or the shipped one.
        user_table: bool,
    },
    /// `MotifRules` / `MotifRuleSet` / `MotifRuleRemove` / `MotifRulesReset` — the motif table
    /// after the call.
    MotifRules {
        rules: Vec<MotifRuleInfo>,
        /// Whether the table is the user's own (`motif_rules.csv`) or the shipped one.
        user_table: bool,
    },
    /// `AntibodyRegionRules` / `AntibodyRegionSet` / `AntibodyRegionRemove` / `AntibodyRegionsReset` —
    /// the regions table after the call.
    AntibodyRegionRules {
        rules: Vec<RegionRuleInfo>,
        /// Whether the table is the user's own (`antibody_regions.csv`) or the shipped one.
        user_table: bool,
    },
    /// `AntibodyRegions` — the regions found, in sequence order.
    AntibodyRegions {
        regions: Vec<RegionInfo>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `Motifs` — the motifs found, in sequence order.
    Motifs {
        hits: Vec<MotifInfo>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `Cdrs` — each variable domain's CDRs under the definition used.
    Cdrs { scheme: String, domains: Vec<CdrDomainInfo> },
    /// `Liabilities` — the liabilities found, most severe first within a position.
    Liabilities {
        /// The numbering that gave the regions and labels (`none` when there was none).
        scheme: String,
        hits: Vec<LiabilityInfo>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `RecordSearch` — the matches a source found, best first.
    RecordMatches {
        source: String,
        query: String,
        hits: Vec<RecordMatchInfo>,
    },
    /// `Blast` — the hits NCBI found, best first.
    Blast {
        /// NCBI's request ID, for looking the search up again on the BLAST site.
        rid: String,
        program: String,
        database: String,
        /// How many residues / bases were searched.
        query_len: usize,
        hits: Vec<BlastHitInfo>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `ProteinProperties` — the properties of the whole protein, and of a selected
    /// stretch when one was asked for; the pK scales that can be named.
    ProteinProperties {
        whole: ProteinPropsInfo,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        selection: Option<ProteinPropsInfo>,
        scales: Vec<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        written: Option<String>,
    },
    /// `SelectCut` — what is now selected: the top-strand span, and the bottom-strand
    /// span (which differs where the enzymes leave overhangs). For one cut site both
    /// are its recognition sequence.
    CutSelected {
        from: String,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        to: Option<String>,
        start: usize,
        end: usize,
        bottom_start: usize,
        bottom_end: usize,
    },
    /// `Assemble` — the assembled product(s), in run order.
    Products {
        count: usize,
        products: Vec<ProductInfo>,
        warnings: Vec<String>,
    },
    /// `Assemble --dry-run` — the plan without materializing products.
    /// Both shells serde this; there is no hand-built dry-run JSON.
    AssemblyDryRun {
        bins: Vec<AssemblyBinPreview>,
        combos: usize,
        compatible_combos: usize,
        combo_list: Vec<AssemblyComboPreview>,
        warnings: Vec<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fidelity_dataset: Option<String>,
        #[serde(default, skip_serializing_if = "Option::is_none")]
        fidelity_matrix: Option<FidelityMatrixPreview>,
    },
}

/// One bin in an [`ViewerResponse::AssemblyDryRun`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssemblyBinPreview {
    pub role: String,
    pub fragments: usize,
    pub warnings: Vec<String>,
}

/// One combo in an [`ViewerResponse::AssemblyDryRun`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssemblyComboPreview {
    pub index: usize,
    pub ok: bool,
    pub parts: Vec<AssemblyPartPreview>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub detail: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fidelity: Option<f64>,
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub fidelity_three_prime: bool,
}

/// One part of a dry-run combo.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AssemblyPartPreview {
    pub source: String,
    pub length: usize,
}

/// Subset ligation-frequency matrix on a dry-run (informational only).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FidelityMatrixPreview {
    pub combo_index: usize,
    pub labels: Vec<String>,
    pub counts: Vec<Vec<u32>>,
}

/// One open reading frame, projected by value.
///
/// Mirrors `seqforge_bio::Orf`, which `core` cannot name (decision 9 forbids
/// `core ──► bio`). The session layer converts.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct OrfInfo {
    /// 0-based half-open range on the forward strand.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// Reading frame within the oriented strand: 1, 2, or 3.
    pub frame: usize,
    /// Amino-acid count.
    pub aa_len: usize,
}

/// One assembly product, projected for display / CLI. Unlike a fragment, a
/// product **is** materialized (as a buffer, and optionally a file), so it
/// carries the provenance a caller needs to join it back to its inputs:
/// `combo_index` indexes the same expansion the dry-run reports.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ProductInfo {
    pub name: String,
    pub length: usize,
    pub topology: Topology,
    pub combo_index: usize,
    /// The per-bin source names that went into this product, in bin order.
    pub parts: Vec<String>,
    /// Where it was written, when `out` was given.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub path: Option<PathBuf>,
}

/// serde default for [`ViewerRequest::Assemble::format`].
fn default_product_format() -> String {
    "genbank".to_string()
}

/// One end of a fragment, projected for display / CLI. `kind` is `"blunt"` /
/// `"5'"` / `"3'"`; `cut_by` is the enzyme that made the boundary (`None` = a
/// free molecule terminus), read off the fragment's lineage.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct EndInfo {
    pub kind: String,
    /// The single-stranded overhang, 5′→3′ (empty when blunt).
    pub seq: String,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cut_by: Option<String>,
}

/// A digest fragment summary — a by-value projection (mirrors [`FeatureInfo`] /
/// [`PrimerInfo`]) so the Fragments view and CLI/agent share one shape and
/// cannot drift. Fragments are virtual, so there is no persistent id; the
/// `index` is positional within the digest result.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FragmentInfo {
    pub index: usize,
    /// Top-strand length in bp.
    pub length: usize,
    pub topology: Topology,
    pub left: EndInfo,
    pub right: EndInfo,
    /// Source footprint as a [`Span`] (circular-native — wraps the origin
    /// natively). Display layers convert to 1-based.
    pub source_span: Span,
}

/// One codon usage table, as `codon-tables` reports it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CodonTableInfo {
    /// The name it is chosen by (`human`, or a taxon ID for a fetched one).
    pub key: String,
    /// The species.
    pub name: String,
    /// The NCBI taxon ID, if known.
    pub taxon: Option<u32>,
    /// Where the numbers came from.
    pub source: String,
    /// Shipped with the program (otherwise fetched and kept locally).
    pub builtin: bool,
}

/// One row of the feature-kinds table, as `feature-kinds` reports it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct FeatureKindInfo {
    /// GenBank feature key, stored verbatim on a feature.
    pub key: String,
    /// Display name.
    pub name: String,
    /// Default color on dark themes, `#RRGGBB`.
    pub color: String,
    /// Default color on light themes; empty = same as `color`.
    pub color_light: String,
    /// Features of this kind are translated under their bar.
    pub translates: bool,
}

/// Recognition sites of one enzyme before and after `clear-sites`.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct EnzymeCountInfo {
    pub enzyme: String,
    /// The recognition sequence.
    pub site: String,
    pub before: usize,
    pub after: usize,
}

/// One recognition site `clear-sites` removed.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SiteChangeInfo {
    pub enzyme: String,
    pub site: String,
    /// 0-based start of the site on the forward strand.
    pub position: usize,
    /// `Forward` if the forward strand matches the site, `Reverse` if the forward
    /// bases are its reverse complement.
    pub strand: Strand,
    /// Forward-strand bases at the site before and after.
    pub before: String,
    pub after: String,
    /// The global pass that removed it.
    pub pass: usize,
}

/// A site `clear-sites` could not remove.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct UnresolvedSiteInfo {
    pub enzyme: String,
    pub position: usize,
    pub strand: Strand,
}

/// One ranked acceptor framework in a `cdr-graft` reply.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GraftAcceptorInfo {
    pub gene: String,
    /// Framework identity to the donor (0 to 1) over `compared` residues.
    pub identity: f64,
    pub compared: usize,
    pub vernier_same: usize,
    pub vernier_total: usize,
}

/// One CDR of the graft, positions counting from 1 in the sequence returned.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GraftCdrInfo {
    pub name: String,
    pub start: usize,
    pub end: usize,
    pub sequence: String,
}

/// One Vernier position of the graft.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GraftVernierInfo {
    /// `H71`, `L46`: chain letter and Kabat number.
    pub label: String,
    /// Position in the sequence returned, from 1.
    pub position: usize,
    pub imgt: String,
    pub acceptor: String,
    pub donor: String,
    /// The residue in the graft.
    pub kept: String,
    /// The back-mutation that restores the donor's residue (`A71R`), when they differ.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub back_mutation: Option<String>,
    /// This position is part of a CDR in the chosen scheme.
    pub in_cdr: bool,
    /// The donor's residue was put back.
    pub applied: bool,
    /// Inside a CDR: the change to the acceptor germline's residue (`Y32S`), when it differs.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub cdr_mutation: Option<String>,
}

/// `cdr-graft --library`: the back-mutant library to write. Every field is optional; the
/// library is written only when `file` is given.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize, clap::Args)]
pub struct GraftLibrarySpec {
    /// Write every combination of the Vernier back-mutations (the plain graft included) as a
    /// multi-sequence FASTA to this file. A back-mutation applied with `--back-mutate` is
    /// ignored here: the library starts from the plain graft.
    #[arg(long = "library", value_name = "FILE")]
    #[serde(default, rename = "library", skip_serializing_if = "Option::is_none")]
    pub file: Option<PathBuf>,
    /// `protein` (default) or `dna` (each variant reverse-translated).
    #[arg(long = "library-kind")]
    #[serde(default, rename = "library_kind", skip_serializing_if = "Option::is_none")]
    pub kind: Option<String>,
    /// Leave this Vernier position out of the library (repeatable): `H71`, `L46`, `71`.
    #[arg(long = "library-exclude")]
    #[serde(default, rename = "library_exclude", skip_serializing_if = "Vec::is_empty")]
    pub exclude: Vec<String>,
    /// DNA library: a codon table name or NCBI taxon ID (default `human`).
    #[arg(long = "library-table")]
    #[serde(default, rename = "library_table", skip_serializing_if = "Option::is_none")]
    pub table: Option<String>,
    /// Vary the Vernier positions inside a CDR too: a variant puts the acceptor germline's residue
    /// in place of the donor's.
    #[arg(long = "library-cdrs")]
    #[serde(default, rename = "library_cdrs", skip_serializing_if = "std::ops::Not::not")]
    pub cdrs: bool,
    /// DNA library: `most` (default), `least`, `weighted` or `random`.
    #[arg(long = "library-method")]
    #[serde(default, rename = "library_method", skip_serializing_if = "Option::is_none")]
    pub method: Option<String>,
    /// DNA library: leave these restriction sites out (enzyme names); a variant that cannot
    /// avoid them is skipped.
    #[arg(long = "library-avoid-sites")]
    #[serde(default, rename = "library_avoid_sites", skip_serializing_if = "Option::is_none")]
    pub avoid_sites: Option<String>,
    /// DNA library: leave out the sites of the enzymes in this saved list.
    #[arg(long = "library-avoid-list")]
    #[serde(default, rename = "library_avoid_list", skip_serializing_if = "Option::is_none")]
    pub avoid_list: Option<String>,
}

/// What `cdr-graft --library` wrote.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct GraftLibraryInfo {
    pub path: String,
    /// The table beside it saying which mutations each numbered sequence has (`.tsv`).
    pub mapping: String,
    /// `protein` or `dna`.
    pub kind: String,
    /// The changes the library varies (`A71R`; `Y32S` inside a CDR).
    pub varied: Vec<String>,
    /// How many variants the positions make (2 to the power of how many are varied).
    pub size: u64,
    pub written: u64,
    /// DNA variants left out because an avoided site could not be removed.
    pub skipped: u64,
}

/// One part of a designed assembly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AssemblyPartInfo {
    pub name: String,
    /// `whole`, `digest EcoRI..BamHI`, `PCR 101-900`...
    pub how: String,
    /// The piece's length as it joins (tails included).
    pub length: usize,
    /// How its two ends read (`blunt`, `5' AATT`, ...).
    pub left: String,
    pub right: String,
}

/// One junction of a designed assembly.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AssemblyJunctionInfo {
    pub from: String,
    pub to: String,
    /// `overhang`, `overlap` or `ends`.
    pub kind: String,
    /// The overhang or overlap, 5'→3' on the top strand (empty for plain ends).
    pub sequence: String,
    pub len: usize,
    /// For an overlap: Tm and GC of the shared sequence.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tm: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub gc: Option<f64>,
    /// For an overhang: the chance it ligates to its partner and nothing else (0 to 1).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub fidelity: Option<f64>,
    pub ok: bool,
    /// Why not ok, or what to know.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub note: String,
}

/// The product of a designed assembly.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct AssemblyProductInfo {
    pub name: String,
    pub length: usize,
    pub topology: Topology,
}

/// One alignment made by `trace-align`: a reference and the reads placed on it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TraceAlignmentInfo {
    pub reference: String,
    pub reads: Vec<TraceReadInfo>,
    /// The tab, when it was opened.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub id: Option<crate::AlignId>,
    /// The `.sfaln` file it was written to.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub out: Option<String>,
}

/// One read in a `trace-align` alignment.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TraceReadInfo {
    pub name: String,
    pub file: String,
    /// How it was given its reference: `only reference`, `pair`, `file name` or `best match`.
    pub assigned: String,
    /// It has a chromatogram (it came from an `.ab1` file, not a FASTA or GenBank file).
    #[serde(default)]
    pub has_trace: bool,
    /// It was reverse-complemented to match the reference.
    pub reversed: bool,
    /// The calls in the file and the stretch kept after trimming (0-based, half-open).
    pub calls: usize,
    pub kept_start: usize,
    pub kept_end: usize,
    /// Bases of the read shown against the reference, and how they compare.
    pub aligned: usize,
    pub mismatches: usize,
    /// Gaps in the read plus gaps in the reference inside the aligned stretch.
    pub gaps: usize,
    pub identity: f64,
    /// Mean Phred quality of the kept calls; none for a read without a trace.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mean_quality: Option<f64>,
}

/// A read `trace-align` could not use.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct TraceProblemInfo {
    pub file: String,
    pub why: String,
}

/// One designed primer in a `design-primers` reply.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DesignedPrimerInfo {
    pub name: String,
    /// `forward`, `reverse`, `mutagenic forward 1`...
    pub role: String,
    /// The whole oligo 5'→3': tail, then what anneals.
    pub sequence: String,
    /// The 5' tail (empty for most primers).
    pub tail: String,
    /// The footprint on the template's top strand, 0-based half-open.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// Tm of the annealing part, degrees C.
    pub tm: f64,
    /// GC content of the annealing part, percent.
    pub gc: f64,
    /// Hairpin ΔG of the annealing part, kcal/mol.
    pub hairpin_dg: f64,
    /// Whole oligo length.
    pub len: usize,
}

/// A PCR product in a `design-primers` reply (tails included in its length).
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct DesignedFragmentInfo {
    pub name: String,
    pub start: usize,
    pub end: usize,
    pub len: usize,
}

/// One ranked set of primers that makes the target.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PrimerSetInfo {
    /// Lower is better.
    pub score: f64,
    pub primers: Vec<DesignedPrimerInfo>,
    pub fragments: Vec<DesignedFragmentInfo>,
    pub notes: Vec<String>,
}

/// One protein's result in a reverse translation with optimization or a batch.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ReverseDocInfo {
    /// The protein's name (a file's name, relative to the folder).
    pub name: String,
    pub residues: usize,
    pub bases: usize,
    /// GC content of the DNA, percent.
    pub gc: f64,
    /// Occurrences of the avoided sites before and after optimizing.
    pub sites_before: usize,
    pub sites_after: usize,
    /// Extra copies of repeated stretches before and after optimizing.
    pub repeats_before: usize,
    pub repeats_after: usize,
    /// Codons swapped by the optimizer.
    pub codons_changed: usize,
    /// Where the DNA file was written.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub out: Option<String>,
    /// The DNA opened as a new document.
    pub opened: bool,
    /// Why nothing was made: the document failed or was skipped (not a protein).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub problem: Option<String>,
}

/// One document's result in a `clear-sites-batch` run.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BatchSiteDocInfo {
    /// The document's name (a file's name, relative to the folder).
    pub name: String,
    /// Restriction sites of the chosen enzymes found before the clean-up.
    pub sites_found: usize,
    /// Bases changed (or that would change, with `--dry-run`).
    pub bases_changed: usize,
    /// Sites that could not be removed.
    pub unresolved: usize,
    /// With `--preserve-aa`: whether every coding region kept its protein.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub protein_preserved: Option<bool>,
    /// An open document was edited (one undo step).
    pub applied: bool,
    /// Where the cleaned copy was written.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub out: Option<String>,
    /// Why nothing was done: the document failed or was skipped (a protein).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub problem: Option<String>,
}

/// One theme, as `themes` reports it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ThemeInfo {
    pub name: String,
    /// Shipped with SeqForge (cannot be deleted).
    pub builtin: bool,
}

/// A feature summary for `ListFeatures` — a by-value projection so CLI/agent
/// callers get id + location without a live handle into editor state.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FeatureInfo {
    pub id: FeatureId,
    /// Verbatim GenBank feature-type string (e.g. `CDS`, `misc_feature`).
    pub kind: String,
    pub label: String,
    /// The feature's footprint as a [`Span`] (circular-native — an
    /// origin-spanning feature is one wrapping span; a spliced `Join` reports its
    /// bounding span). Serializes as `{start, len}`. Display layers convert to
    /// 1-based and render both arms on wrap.
    pub span: Span,
    pub strand: Strand,
    /// The feature's note (`/note`), when it has one.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub note: Option<String>,
}

/// One common-features library entry, as `common-features` reports it.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct CommonFeatureInfo {
    pub name: String,
    /// GenBank feature kind (`CDS`, `promoter`, …).
    pub kind: String,
    /// Sequence length in bases.
    pub length: usize,
    /// Detected by protein translation (rather than by nucleotides).
    pub coding: bool,
    pub note: String,
    /// The sequence; empty unless the request asked for `full`.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub sequence: String,
    /// The translation (`*` = stop); empty unless `full`, or not coding.
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub translation: String,
}

/// One common-primers entry, as `common-primers` reports it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CommonPrimerInfo {
    pub name: String,
    pub length: usize,
    pub note: String,
    /// The oligo, 5'→3' (empty unless `--full`).
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub sequence: String,
    /// Nearest-neighbor melting temperature of the oligo alone, °C.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub tm: Option<f64>,
}

/// One library primer found in a document by `detect-primers`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DetectedPrimer {
    pub name: String,
    /// The library oligo, 5'→3'.
    pub sequence: String,
    /// Annealing footprint on the forward strand (may wrap the origin).
    pub span: Span,
    /// The strand the oligo lies on.
    pub strand: Strand,
    pub mismatches: usize,
    pub note: String,
    /// `true` when the document already has this primer bound here; `--add` skips it.
    pub annotated: bool,
}

/// One library entry found in a document by `detect-features`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DetectedFeature {
    pub name: String,
    pub kind: String,
    /// Footprint on the forward strand (circular-native: may wrap the origin).
    pub span: Span,
    pub strand: Strand,
    /// `1.0` for an exact match; below that the match tolerated substitutions.
    pub identity: f64,
    /// Mismatched bases (nucleotide) or residues (translation).
    pub mismatches: usize,
    /// `translation` or `nucleotide`.
    pub method: String,
    pub note: String,
    /// The label of an existing feature this hit duplicates; `--add` skips it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub annotated: Option<String>,
}

/// Derived attachment state of a primer against the current template — the
/// serialized projection vocabulary shared by the Inspector pane and the CLI.
/// Mirrors `seqforge_bio::AttachmentState` (bio's internal computed type); the
/// boundary map lives in `seqforge_bio::primer_infos`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PrimerState {
    /// Derived footprint matches the stored binding; clean anneal.
    Confirmed,
    /// Still anchored within tolerance but moved / has mismatches.
    Drifted,
    /// No viable binding (3' anchor lost or below stringency) — floating oligo.
    Detached,
}

/// One place where a primer's oligo anneals on the current template — a
/// serializable per-site projection of `seqforge_bio::PrimerBinding` plus its
/// One configuration key and its value.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ConfigEntry {
    /// Dotted path, e.g. `font.sequence_size` or `colors.bases.A`.
    pub key: String,
    /// The effective value as text; `None` for an optional color that is not
    /// set (it follows another color — see `config-list` hints).
    pub value: Option<String>,
    /// Whether the value is the built-in default (i.e. not customized).
    pub is_default: bool,
}

/// One saved custom enzyme list.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct EnzymeListInfo {
    pub name: String,
    pub enzymes: Vec<String>,
}

/// annealing Tm. A primer may have several (repeats, off-targets); the Inspector
/// lists them and the CLI emits them so mispriming is visible.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerSiteInfo {
    /// Annealing footprint on the top strand as a [`Span`] (circular-native, so a
    /// site crossing the origin is one wrapping span). Serializes as `{start,
    /// len}`; display layers convert to 1-based.
    pub span: Span,
    pub strand: Strand,
    /// Mismatches within the footprint (0 = perfect anneal).
    pub mismatches: usize,
    /// primer:template annealing Tm (°C) at this site; `None` on error.
    pub anneal_tm: Option<f64>,
    /// This found site coincides with the primer's authored `binding` (the
    /// currently-attached footprint). At most one site is `attached`.
    pub attached: bool,
    /// Whatever the oligo has 5' of the footprint — a restriction site, an
    /// overhang, a homology arm. For a cloning primer this is the functional
    /// part, and it is invisible from the span alone, so it is reported
    /// explicitly rather than left to be derived.
    ///
    /// Read straight off the oligo (`len - footprint`), never from a
    /// decomposition, which would clamp an origin-crossing span to the sequence
    /// end and over-report the tail.
    pub tail: String,
    pub tail_len: usize,
}

/// A primer summary for `ListPrimers` — a by-value projection (mirrors
/// [`FeatureInfo`]) so the Inspector pane and CLI/agent share one shape and
/// cannot drift. Assembled in `seqforge_bio` (which owns the thermo + anneal
/// code) and returned through [`BioOps::primer_infos`].
///
/// QC fields are `Option` because folding/Tm can fail on a degenerate oligo
/// (surfaces as JSON `null`, like `seqforge tm`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PrimerInfo {
    pub id: PrimerId,
    pub name: String,
    /// Full authored oligo 5'→3' (5' tail included).
    pub sequence: String,
    /// Annealing footprint on the top strand as a [`Span`] (wraps the origin
    /// natively); `None` for a detached/floating oligo. Display layers convert to
    /// 1-based.
    pub binding: Option<Span>,
    pub strand: Strand,
    /// Oligo length in bp (full oligo, 5' tail included).
    pub len: usize,
    /// The 5' bases that anneal to nothing — a restriction site, an overhang, a
    /// homology arm. Derived as `sequence` minus the `binding` length, so it is
    /// empty for an ordinary primer and non-empty for a cloning one. Surfaced
    /// because it is invisible from `binding` alone (a `primer_bind` can only
    /// span what anneals) yet it is the functional half of a cloning oligo.
    pub tail: String,
    /// Monomer nearest-neighbor Tm (°C); `None` if the oligo is too short.
    pub tm: Option<f64>,
    /// GC content (percentage, `0.0..=100.0`).
    pub gc: f64,
    /// Self-hairpin ΔG (kcal/mol) at the default fold temp; `None` on fold error.
    pub hairpin_dg: Option<f64>,
    /// Self-dimer ΔG (kcal/mol); `None` on fold error.
    pub self_dimer_dg: Option<f64>,
    /// primer:template annealing Tm (°C) at `binding`; `None` when detached or
    /// on error.
    pub anneal_tm: Option<f64>,
    /// Derived attachment state.
    pub state: PrimerState,
    /// Mismatch count within the stored-binding footprint (0 = clean anneal).
    pub mismatches: usize,
    /// Count of additional (off-target) binding sites — orthogonal to `state`.
    /// Equals the number of `sites` that are not `attached`.
    pub off_targets: usize,
    /// Every place the oligo anneals on the current template (repeats,
    /// off-targets, and — when anchored — the attached site itself). Empty when
    /// the oligo binds nowhere. Drives the Inspector site list + rescan.
    pub sites: Vec<PrimerSiteInfo>,
}

// ── BioOps trait ─────────────────────────────────────────────────────────────

/// Abstraction over biological operations so `seqforge-core` can call them
/// without depending on `seqforge-bio`.
pub trait BioOps {
    fn load(&self, path: &std::path::Path) -> Result<Document, String>;
    fn find_matches(
        &self,
        seq: &[u8],
        pattern: &[u8],
        mismatches: u8,
        circular: bool,
    ) -> Vec<SearchHit>;
    fn find_cut_sites(&self, seq: &[u8], enzymes: &[&str], circular: bool) -> Vec<CutSite>;
    /// Resolve a free-text enzyme query to a list of **canonical** enzyme
    /// names (presets resolved against the sequence; explicit names mapped to
    /// their canonical spelling; unknown names dropped; empty for clear).
    ///
    /// This is names-only: the dispatcher combines the result with the view's
    /// current set per `EnzymeOp`, then re-derives `cut_sites` via
    /// `find_cut_sites`. Grammar lives in `seqforge_bio::parse_enzyme_query`;
    /// this trait method is the seqforge-core seam so the dispatcher can call
    /// it without depending on seqforge-bio.
    fn resolve_enzyme_names(&self, seq: &[u8], query: &str, circular: bool) -> Vec<String>;
    /// Build the `ListPrimers` projection: for each authored primer, its derived
    /// attachment state + QC (Tm/GC/self-structure ΔG/anneal Tm) against the
    /// current template. This is the seqforge-core seam for the pane/CLI parity
    /// shape — the assembly (classify + qc) lives in `seqforge_bio` (which owns
    /// the thermo + anneal code), mirroring `find_cut_sites -> Vec<CutSite>`.
    fn primer_infos(&self, seq: &[u8], primers: &[&Primer], circular: bool) -> Vec<PrimerInfo>;
    /// Derive methylation verdicts for cut sites under a context (CLI/socket output).
    fn methyl_states_for_sites(
        &self,
        sites: &[CutSite],
        seq: &[u8],
        methylation: &MethylContext,
    ) -> Vec<MethylState>;
}

/// Union `add` into `base`, preserving order and skipping case-insensitive
/// duplicates. Canonical names mean exact matches in practice; the
/// case-insensitive guard is belt-and-suspenders.
fn union_names(base: &[String], add: &[String]) -> Vec<String> {
    let mut out = base.to_vec();
    for name in add {
        if !out.iter().any(|n| n.eq_ignore_ascii_case(name)) {
            out.push(name.clone());
        }
    }
    out
}

/// `base` minus any name appearing in `remove` (case-insensitive).
fn difference_names(base: &[String], remove: &[String]) -> Vec<String> {
    base.iter()
        .filter(|n| !remove.iter().any(|r| r.eq_ignore_ascii_case(n)))
        .cloned()
        .collect()
}

// ── Dispatch ──────────────────────────────────────────────────────────────────

/// Dispatch a **view-scoped** `ViewerRequest` against a mutable [`View`],
/// a read-only [`Buffer`], and mutable [`Annotations`].
///
/// `Open`/`Close` and the **editor write-ops** (`Insert`, `Delete`,
/// `Replace`, `ReverseComplement`, `Cut`, `Copy`, `Paste`, `AddFeature`,
/// `RemoveFeature`, `RenameFeature`, `Save`, `SaveAs`, `Undo`, `Redo`) are
/// **workspace/write-scoped** — they allocate/free views or mutate the buffer
/// through history — and are handled by the caller (`command::apply`'s
/// `Viewer(req)` arm → `command/edit.rs` → `workspace.edit/undo/redo`) before
/// invoking `dispatch`. Calling `dispatch` with any of them panics with a
/// clear message; that path is unreachable from `command::apply`.
///
/// Buffer stays `&Buffer` (read-only): the read-scoped requests handled here
/// (`GoTo`/`Find`/`Enzymes`) never mutate the sequence. Editor mutation does
/// not widen this signature — it lives on the Phase 11 `workspace.edit` path
/// (which owns the `BufferStore` history), not here.
/// Re-derive `cut_sites` + `methyl_states` from the view's **current**
/// `active_enzymes` + `methylation` against the live buffer bytes, and stamp
/// `results_version`. The single scan implementation: the `Enzymes` command sets
/// the params then calls this; [`rescan_if_stale`] calls it when the stamp lags.
fn scan_cut_sites<B: BioOps + ?Sized>(view: &mut View, buffer: &Buffer, bio: &B) {
    // Restriction sites are read from nucleotides: a protein has none (its letters
    // would spell recognition sequences by accident).
    if buffer.molecule.is_protein() {
        view.cut_sites.clear();
        view.methyl_states.clear();
        view.results_version = Some(buffer.version);
        return;
    }
    let circular = buffer.is_circular();
    let refs: Vec<&str> = view.active_enzymes.iter().map(String::as_str).collect();
    let sites = bio.find_cut_sites(&buffer.text, &refs, circular);
    let methyl_states = bio.methyl_states_for_sites(&sites, &buffer.text, &view.methylation);
    view.cut_sites = sites;
    view.methyl_states = methyl_states;
    view.results_version = Some(buffer.version);
}

/// Resolve a view's pending default enzyme query (a preset like `unique`) against
/// its sequence into `active_enzymes`. A no-op once resolved. Called wherever the
/// enzyme set is read or edited, so a preset default can never be skipped over by
/// an `add` / `remove` that would otherwise start from an empty set.
fn resolve_pending_enzymes<B: BioOps + ?Sized>(view: &mut View, buffer: &Buffer, bio: &B) {
    if buffer.molecule.is_protein() {
        view.pending_enzyme_query = None;
        view.active_enzymes.clear();
        return;
    }
    if let Some(query) = view.pending_enzyme_query.take() {
        view.active_enzymes = bio.resolve_enzyme_names(&buffer.text, &query, buffer.is_circular());
    }
}

/// Freshen a view's derived results before a consumer reads them: recompute stale
/// cut sites/methyl (their params live on the view), and clear stale search
/// highlights (the query is not retained). No-op when everything is fresh.
///
/// This is the **read-side** freshness guarantee. `commit_edit` only bumps
/// `buffer.version` (the signal); it never recomputes. So every consumer — the GUI
/// paint path and any headless command that reads `cut_sites` (e.g. a future
/// restriction digest) — calls this first, keyed to the view it is about to read.
/// Correctness therefore never depends on GUI focus/active-view events, which CLI
/// callers do not generate.
pub fn rescan_if_stale<B: BioOps + ?Sized>(view: &mut View, buffer: &Buffer, bio: &B) {
    resolve_pending_enzymes(view, buffer, bio);
    if view.cut_sites_stale(buffer.version) {
        scan_cut_sites(view, buffer, bio);
    }
    if view.search_stale(buffer.version) {
        view.search_hits.clear();
        view.search_version = None;
    }
}

pub fn dispatch<B: BioOps + ?Sized>(
    view: &mut View,
    buffer: &Buffer,
    annotations: &mut Annotations,
    bio: &B,
    req: ViewerRequest,
) -> Result<ViewerResponse, DispatchError> {
    match req {
        ViewerRequest::Open { .. }
        | ViewerRequest::Close
        | ViewerRequest::CloseAll { .. }
        | ViewerRequest::Buffers
        | ViewerRequest::Panels { .. } | ViewerRequest::Reveal { .. } | ViewerRequest::Files { .. }
        | ViewerRequest::New { .. }
        | ViewerRequest::BenchlingOpen { .. }
        | ViewerRequest::UniprotOpen { .. }
        | ViewerRequest::NcbiOpen { .. }
            | ViewerRequest::RecordSearch { .. }
        | ViewerRequest::ClearSitesBatch { .. }
        | ViewerRequest::ReverseTranslateBatch { .. }
        | ViewerRequest::AssemblyDesign { .. }
        | ViewerRequest::Focus { .. } => {
            unreachable!(
                "Open/Close/Buffers/New/Focus are workspace-scoped; the caller must \
                 handle them before invoking dispatch (see command::apply)"
            )
        }

        // Editor write-ops are intercepted in `command::apply`'s `Viewer(req)`
        // arm and routed to `command/edit.rs` (the Phase 11 write path); they
        // never reach `core::dispatch`. Listed explicitly so adding a future
        // write-op forces a compile error here rather than silently falling
        // through.
        // Projections over `bio` — served by `seqforge_session::dispatch`
        // before this function is reached. `core` cannot compute them itself
        // without depending on `bio`, which decision 9 forbids.
        ViewerRequest::Info { .. }
        | ViewerRequest::Translate { .. }
        | ViewerRequest::Orfs { .. }
        | ViewerRequest::FindPrimerSites { .. }
        | ViewerRequest::DetectFeatures { .. }
        | ViewerRequest::DetectPrimers { .. }
        | ViewerRequest::CommonPrimers { .. }
        | ViewerRequest::CommonPrimerAdd { .. }
        | ViewerRequest::CommonPrimerEdit { .. }
        | ViewerRequest::CommonPrimerRemove { .. }
        | ViewerRequest::ClearSites { .. }
        | ViewerRequest::DesignPrimers { .. } => Err(DispatchError::Unimplemented(
            "a bio projection (it needs the session layer)",
        )),

        // Config verbs: they read/write `enzymes.toml`, which core never touches.
        ViewerRequest::EnzymeLists
        | ViewerRequest::EnzymeListSave { .. }
        | ViewerRequest::EnzymeListDelete { .. }
        | ViewerRequest::EnzymeDefault { .. } => Err(DispatchError::Unimplemented(
            "an enzyme-list verb (it needs the session layer)",
        )),

        // The common-features library lives in the config directory, which core
        // never touches.
        ViewerRequest::CommonFeatures { .. }
        | ViewerRequest::CommonFeatureAdd { .. }
        | ViewerRequest::CommonFeatureEdit { .. }
        | ViewerRequest::CommonFeatureRemove { .. } => Err(DispatchError::Unimplemented(
            "a common-features verb (it needs the session layer)",
        )),

        // The feature-kinds table lives in the config directory, which core
        // never touches.
        ViewerRequest::FeatureKinds
        | ViewerRequest::FeatureKindSet { .. }
        | ViewerRequest::FeatureKindRemove { .. }
        | ViewerRequest::FeatureKindsReset
        | ViewerRequest::LiabilityRules
        | ViewerRequest::LiabilityRuleSet { .. }
        | ViewerRequest::LiabilityRuleRemove { .. }
        | ViewerRequest::LiabilityRulesReset
        | ViewerRequest::MotifRules
        | ViewerRequest::MotifRuleSet { .. }
        | ViewerRequest::MotifRuleRemove { .. }
        | ViewerRequest::MotifRulesReset
        | ViewerRequest::AntibodyRegionRules
        | ViewerRequest::AntibodyRegionSet { .. }
        | ViewerRequest::AntibodyRegionRemove { .. }
        | ViewerRequest::AntibodyRegionsReset
        | ViewerRequest::ConfigCsvRestore { .. }
        | ViewerRequest::FcMutations
        | ViewerRequest::FcMutationSet { .. }
        | ViewerRequest::FcMutationRemove { .. }
        | ViewerRequest::FcMutationsReset { .. }
        | ViewerRequest::ConstantReferences
        | ViewerRequest::ConstantReferenceSet { .. }
        | ViewerRequest::ConstantReferenceRemove { .. }
        | ViewerRequest::ConstantReferencesReset
            | ViewerRequest::Keybindings
            | ViewerRequest::KeybindingSet { .. }
            | ViewerRequest::KeybindingReset { .. } => Err(DispatchError::Unimplemented(
            "a feature-kinds verb (it needs the session layer)",
        )),

        // Themes are files in the config directory, which core never touches.
        ViewerRequest::Themes
        | ViewerRequest::ThemeSave { .. }
        | ViewerRequest::ThemeDelete { .. }
        | ViewerRequest::ThemeExport { .. }
        | ViewerRequest::ThemeImport { .. } => Err(DispatchError::Unimplemented(
            "a theme verb (it needs the session layer)",
        )),

        // A file utility: it reads and writes FASTA files via `bio`.
        ViewerRequest::UnpackFasta { .. } => Err(DispatchError::Unimplemented(
            "unpack-fasta (it needs the session layer)",
        )),
        ViewerRequest::ExportFiles { .. } => Err(DispatchError::Unimplemented(
            "export-files (it needs the session layer)",
        )),

        // Per-view display state lives in the app, not the session.
        ViewerRequest::Display { .. } => Err(DispatchError::Unimplemented(
            "display — per-view display state belongs to the running app",
        )),

        // Config verbs read/write settings and theme files core never touches.
        ViewerRequest::ConfigList { .. }
        | ViewerRequest::ConfigGet { .. }
        | ViewerRequest::ConfigSet { .. }
        | ViewerRequest::ConfigReset { .. }
        | ViewerRequest::ConfigScheme { .. }
        | ViewerRequest::ConfigReload => Err(DispatchError::Unimplemented(
            "a config verb (it needs the session layer)",
        )),

        ViewerRequest::Insert { .. }
        | ViewerRequest::Delete { .. }
        | ViewerRequest::Replace { .. }
        | ViewerRequest::ReverseComplement { .. }
        | ViewerRequest::Cut { .. }
        | ViewerRequest::Copy { .. }
        | ViewerRequest::Paste { .. }
        | ViewerRequest::AddFeature { .. }
        | ViewerRequest::RemoveFeature { .. }
        | ViewerRequest::RemoveFeatures { .. }
        | ViewerRequest::RenameFeature { .. }
        | ViewerRequest::UpdateFeature { .. }
        | ViewerRequest::AddPrimer { .. }
        | ViewerRequest::UpdatePrimer { .. }
        | ViewerRequest::RescanPrimer { .. }
        | ViewerRequest::AddPrimerSite { .. }
        | ViewerRequest::RemovePrimer { .. }
        | ViewerRequest::RemovePrimers { .. }
        | ViewerRequest::Pcr { .. }
        | ViewerRequest::Digest { .. }
        | ViewerRequest::Save { .. }
        | ViewerRequest::SaveAs { .. }
        | ViewerRequest::Undo { .. }
        | ViewerRequest::Redo { .. }
        | ViewerRequest::SetOrigin { .. }
        | ViewerRequest::Look { .. }
        | ViewerRequest::Linearize { .. }
        | ViewerRequest::Circularize { .. }
        | ViewerRequest::Assemble { .. }
        | ViewerRequest::CodonTables { .. }
        | ViewerRequest::ReverseTranslate { .. }
        | ViewerRequest::TranslateToDocument { .. }
        | ViewerRequest::ProteinProperties { .. }
        | ViewerRequest::Number { .. }
        | ViewerRequest::Liabilities { .. }
        | ViewerRequest::Motifs { .. }
        | ViewerRequest::AntibodyRegions { .. }
        | ViewerRequest::Cdrs { .. }
        | ViewerRequest::CdrGraft { .. }
        | ViewerRequest::Blast { .. }
        | ViewerRequest::Mutations { .. }
        | ViewerRequest::ReformatInfo { .. }
        | ViewerRequest::Reformat { .. }
        | ViewerRequest::Align { .. }
        | ViewerRequest::TraceAlign { .. }
        | ViewerRequest::AlignShow { .. }
        | ViewerRequest::AlignView { .. }
        | ViewerRequest::AlignSelect { .. }
        | ViewerRequest::AlignCopy { .. }
        | ViewerRequest::AlignSave { .. }
        | ViewerRequest::AlignConsensus { .. }
        | ViewerRequest::AlignClose { .. } => {
            // Write-ops are workspace-scoped: they mutate buffers, annotations
            // and history, which this function does not own (it read-locks).
            // The app routes them to `seqforge_session::edit` before ever
            // getting here. This used to be `unreachable!` — an invariant of
            // the one caller. Now that a headless shell can reach `dispatch`
            // too, an unroutable request must be an error rather than a panic.
            Err(DispatchError::Unimplemented(
                "a write verb against a file target (it needs a session)",
            ))
        }

        // Note: `view` targeting is handled by the caller before this
        // function is invoked. `dispatch` always operates on whatever
        // (View, Buffer) was passed in.
        ViewerRequest::GoTo {
            position,
            target: _,
        } => {
            let seq_len = buffer.len();
            if position == 0 || position > seq_len {
                return Err(DispatchError::OutOfRange { position, seq_len });
            }
            let idx = position - 1;
            view.scroll_to = Some(idx);
            view.selection = ViewSelection::Text(Selection::cursor(idx));
            Ok(ViewerResponse::Navigated { position })
        }

        ViewerRequest::SelectCut {
            from,
            to,
            target: _,
        } => {
            let seq_len = buffer.len();
            let a = find_cut(&view.cut_sites, &from)?.clone();
            let sel = match &to {
                None => ViewSelection::cut_fragment(&a, &a, seq_len),
                Some(t) => {
                    let b = find_cut(&view.cut_sites, t)?.clone();
                    ViewSelection::cut_fragment(&a, &b, seq_len)
                }
            };
            let range = sel.text_range().map_or((0, 0), |s| s.ordered());
            let bottom = sel.bottom_range().unwrap_or(range);
            view.selection = sel;
            Ok(ViewerResponse::CutSelected {
                from,
                to,
                start: range.0,
                end: range.1,
                bottom_start: bottom.0,
                bottom_end: bottom.1,
            })
        }

        ViewerRequest::Select {
            start,
            end,
            all,
            invert,
            clear,
            target: _,
        } => {
            let seq_len = buffer.len();
            if clear {
                let caret = view.selection.text_range().map(|s| s.focus.min(seq_len));
                view.selection = caret.map_or(ViewSelection::None, |p| ViewSelection::Text(Selection::cursor(p)));
                view.search_hits.clear();
                view.search_version = None;
                return Ok(ViewerResponse::Selected { start: caret.unwrap_or(0), end: caret.unwrap_or(0) });
            }
            if invert {
                let now = view.selection.text_range();
                let sel = invert_selection(now, seq_len, buffer.is_circular())?;
                let span = sel.to_span(seq_len);
                let (s, e) = if sel.wrap || span.len == seq_len {
                    (span.start, span.end(seq_len))
                } else {
                    sel.ordered()
                };
                view.selection = ViewSelection::Text(sel);
                return Ok(ViewerResponse::Selected { start: s, end: e });
            }
            let (s, e) = if all {
                (0, seq_len)
            } else {
                match (start, end) {
                    (Some(s), Some(e)) => (s, e),
                    _ => {
                        return Err(DispatchError::InvalidInput(
                            "select needs START END, or --all".into(),
                        ));
                    }
                }
            };
            if s > e || e > seq_len {
                return Err(DispatchError::OutOfRange {
                    position: e,
                    seq_len,
                });
            }
            view.selection = ViewSelection::Text(if s == e {
                Selection::cursor(s)
            } else {
                Selection::range(s, e)
            });
            Ok(ViewerResponse::Selected { start: s, end: e })
        }

        ViewerRequest::Find {
            pattern,
            mismatches,
            target: _,
        } => {
            if pattern.is_empty() {
                // Empty pattern is a "clear search" affordance. Drop
                // search hits AND the selection (which was likely
                // pointing at the first hit) so the user lands on a
                // clean state — consistent with `Open` / `Close`.
                // Tier 2 #10.
                view.search_hits.clear();
                view.search_version = None;
                view.selection = ViewSelection::None;
                return Ok(ViewerResponse::SearchResults {
                    count: 0,
                    hits: vec![],
                });
            }
            let circular = buffer.is_circular();
            let hits = if buffer.molecule.is_protein() {
                find_residues(&buffer.text, pattern.as_bytes(), mismatches)
            } else {
                bio.find_matches(&buffer.text, pattern.as_bytes(), mismatches, circular)
            };
            let count = hits.len();
            if let Some(first) = hits.first() {
                view.scroll_to = Some(first.span.start);
                view.selection =
                    ViewSelection::Text(Selection::from_span(first.span, buffer.text.len()));
            }
            view.search_hits = hits.clone();
            view.search_version = Some(buffer.version);
            Ok(ViewerResponse::SearchResults { count, hits })
        }

        ViewerRequest::FindNext { back, target: _ } => {
            let len = buffer.text.len();
            let n = view.search_hits.len();
            if n == 0 || view.search_stale(buffer.version) {
                return Err(DispatchError::InvalidInput(
                    "no search hits to step through: run `find` first".into(),
                ));
            }
            let sel = view.selection.text_range();
            let next = next_hit(&view.search_hits, sel, len, back);
            let hit = view.search_hits[next].clone();
            view.scroll_to = Some(hit.span.start);
            view.selection = ViewSelection::Text(Selection::from_span(hit.span, len));
            Ok(ViewerResponse::SearchStep {
                index: next + 1,
                count: n,
                start: hit.span.start,
                end: hit.span.end(len),
            })
        }

        // Read-op: features are addressed by id, so surface the live id table
        // for CLI/agent callers. Rides `dispatch` (read-only, no history).
        ViewerRequest::ListFeatures { target: _ } => {
            let features: Vec<FeatureInfo> = annotations
                .iter()
                .map(|f| FeatureInfo {
                    id: f.id,
                    kind: f.raw_kind.clone(),
                    label: f.label.clone(),
                    // Exact wrap-aware span for a single-region feature; bounding
                    // span for a spliced `Join` (`selection_span`).
                    span: f.selection_span(buffer.text.len()),
                    strand: f.strand,
                    note: f.note().map(str::to_string),
                })
                .collect();
            Ok(ViewerResponse::Features {
                count: features.len(),
                features,
            })
        }

        // Read-op: derived primer projection (attachment state + QC), routed
        // through BioOps so core stays independent of seqforge-bio (mirrors
        // Enzymes → find_cut_sites). Shared shape with the CLI `primers list`.
        ViewerRequest::ListPrimers { target: _ } => {
            let circular = buffer.is_circular();
            let primers: Vec<&Primer> = annotations.primers().collect();
            let infos = bio.primer_infos(&buffer.text, &primers, circular);
            Ok(ViewerResponse::Primers {
                count: infos.len(),
                primers: infos,
            })
        }

        ViewerRequest::Enzymes {
            query,
            op,
            target: _,
            dam,
            dcm,
            cpg,
        } => {
            let circular = buffer.is_circular();
            // A preset default that hasn't been read yet must materialize first,
            // or `add` / `remove` would start from an empty set and drop it.
            resolve_pending_enzymes(view, buffer, bio);
            // active_enzymes is the source of truth; the op mutates it and
            // cut_sites is always re-derived through the single scanner.
            let resolved = bio.resolve_enzyme_names(&buffer.text, &query, circular);
            let new_set = match op {
                EnzymeOp::Set => resolved,
                EnzymeOp::Add => union_names(&view.active_enzymes, &resolved),
                EnzymeOp::Remove => difference_names(&view.active_enzymes, &resolved),
            };
            // Install the params, then run the single scan implementation (which
            // also stamps `results_version`). `rescan_if_stale` reuses `scan_cut_sites`
            // so an edit-driven re-derive can never diverge from this command.
            view.active_enzymes = new_set;
            view.methylation = MethylContext { dam, dcm, cpg };
            scan_cut_sites(view, buffer, bio);
            Ok(ViewerResponse::CutSites {
                count: view.cut_sites.len(),
                sites: view.cut_sites.clone(),
                methylation: view.methylation,
                methyl_states: view.methyl_states.clone(),
            })
        }
    }
}

// ── Tests ─────────────────────────────────────────────────────────────────────

#[cfg(test)]
mod tests {
    use super::*;

    use crate::{BufferId, ViewId, ViewKind};

    /// Build a (View, Buffer, Annotations) triple for dispatch tests.
    /// Buffer text is `ATGCATGC` (length 8), no features.
    fn fixture() -> (View, Buffer, Annotations) {
        let buffer = Buffer::new(
            "test".into(),
            None,
            b"ATGCATGC".to_vec(),
            crate::Topology::Linear,
        );
        let view = View::new(ViewId(1), BufferId(1), ViewKind::TextView);
        (view, buffer, Annotations::default())
    }

    // ── FakeBio ───────────────────────────────────────────────────────────────

    struct FakeBio {
        hits: Vec<SearchHit>,
        sites: Vec<CutSite>,
        find_calls: std::cell::RefCell<Vec<(Vec<u8>, u8)>>,
    }

    impl FakeBio {
        fn new() -> Self {
            Self {
                hits: vec![],
                sites: vec![],
                find_calls: std::cell::RefCell::new(vec![]),
            }
        }
        fn with_hit(mut self, start: usize, end: usize) -> Self {
            self.hits.push(SearchHit {
                span: Span::from_range(start..end),
                strand: crate::Strand::Forward,
            });
            self
        }
        fn with_site(mut self, start: usize) -> Self {
            self.sites.push(CutSite {
                enzyme: "EcoRI".into(),
                pattern: "GAATTC".into(),
                recognition: Span::new(start, 6),
                cut_pos: start + 1,
                bottom_cut_pos: start + 5,
            });
            self
        }
    }

    impl BioOps for FakeBio {
        fn load(&self, _path: &std::path::Path) -> Result<Document, String> {
            Ok(Document {
                name: "fake".into(),
                molecule: crate::Molecule::Dna,
                sequence: b"ATGCATGC".to_vec(),
                topology: crate::Topology::Linear,
                features: vec![],
                primers: vec![],
                source_path: None,
                look: None,
            })
        }
        fn find_matches(
            &self,
            _seq: &[u8],
            pattern: &[u8],
            mismatches: u8,
            _circular: bool,
        ) -> Vec<SearchHit> {
            self.find_calls
                .borrow_mut()
                .push((pattern.to_vec(), mismatches));
            self.hits.clone()
        }
        fn find_cut_sites(&self, _seq: &[u8], enzymes: &[&str], _circular: bool) -> Vec<CutSite> {
            if enzymes.is_empty() {
                vec![]
            } else {
                self.sites.clone()
            }
        }
        fn resolve_enzyme_names(&self, _seq: &[u8], query: &str, _circular: bool) -> Vec<String> {
            if query.trim().is_empty()
                || query.eq_ignore_ascii_case("none")
                || query.eq_ignore_ascii_case("clear")
            {
                return Vec::new();
            }
            // Stub: treat any non-empty query as a verbatim name list.
            query
                .split(|c: char| c.is_whitespace() || c == ',')
                .filter(|s| !s.is_empty())
                .map(|s| s.to_string())
                .collect()
        }
        fn primer_infos(
            &self,
            _seq: &[u8],
            primers: &[&Primer],
            _circular: bool,
        ) -> Vec<PrimerInfo> {
            // Stub: echo one canned projection per primer so the dispatch
            // plumbing (annotations.primers() → response) is testable without
            // pulling in the real thermo/anneal computation (which lives in bio).
            primers
                .iter()
                .map(|p| PrimerInfo {
                    id: p.id,
                    name: p.name.clone(),
                    sequence: p.sequence.clone(),
                    binding: p.binding,
                    strand: p.strand,
                    len: p.sequence.chars().count(),
                    tail: String::new(),
                    tm: None,
                    gc: 0.0,
                    hairpin_dg: None,
                    self_dimer_dg: None,
                    anneal_tm: None,
                    state: PrimerState::Detached,
                    mismatches: 0,
                    off_targets: 0,
                    sites: vec![],
                })
                .collect()
        }
        fn methyl_states_for_sites(
            &self,
            sites: &[CutSite],
            _seq: &[u8],
            methylation: &MethylContext,
        ) -> Vec<MethylState> {
            // Context-sensitive stub: Dam-on blocks every site, so tests can prove
            // the cache reflects the passed context (not just its length).
            let state = if methylation.dam {
                MethylState::Blocked
            } else {
                MethylState::Cuttable
            };
            vec![state; sites.len()]
        }
    }

    // ── ViewerRequest serde round-trips ───────────────────────────────────────

    #[test]
    fn viewer_request_serde_round_trip_goto() {
        let req = ViewerRequest::GoTo {
            position: 100,
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert_eq!(json, r#"{"method":"goto","position":100}"#);
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        let ViewerRequest::GoTo { position, target } = back else {
            panic!("wrong variant")
        };
        assert_eq!(position, 100);
        assert_eq!(target, Target::active());
    }

    #[test]
    fn viewer_request_serde_round_trip_find() {
        let req = ViewerRequest::Find {
            pattern: "ATGC".into(),
            mismatches: 2,
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(
            matches!(back, ViewerRequest::Find { ref pattern, mismatches: 2, .. } if pattern == "ATGC")
        );
    }

    #[test]
    fn viewer_request_serde_default_mismatches() {
        let json = r#"{"method":"find","pattern":"ATGC"}"#;
        let req: ViewerRequest = serde_json::from_str(json).unwrap();
        assert!(matches!(req, ViewerRequest::Find { mismatches: 0, .. }));
    }

    #[test]
    fn viewer_request_view_field_default_omitted() {
        // Stage 2.5d: `view` is optional and skip-serialized when None,
        // so the wire format stays clean for the common case (operate
        // on active view). Backwards compatible with pre-2.5d clients.
        let req = ViewerRequest::GoTo {
            position: 5,
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert!(
            !json.contains("\"view\""),
            "view should be omitted when None: {json}"
        );
    }

    #[test]
    fn viewer_request_view_field_round_trip() {
        let req = ViewerRequest::GoTo {
            position: 5,
            target: Target::view(crate::ViewId(17)),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert!(json.contains("\"view\":17"));
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert_eq!(back.target().and_then(|t| t.view), Some(crate::ViewId(17)));
    }

    #[test]
    fn target_extracts_explicit_view_id() {
        let r = ViewerRequest::Find {
            pattern: "AT".into(),
            mismatches: 0,
            target: Target::view(crate::ViewId(42)),
        };
        assert_eq!(r.target().and_then(|t| t.view), Some(crate::ViewId(42)));
    }

    #[test]
    fn target_workspace_scoped_variants_return_none() {
        let close = ViewerRequest::Close;
        assert_eq!(close.target().and_then(|t| t.view), None);
        let open = ViewerRequest::Open {
            path: std::path::PathBuf::from("/x"),
        };
        assert_eq!(open.target().and_then(|t| t.view), None);
    }

    #[test]
    fn viewer_request_serde_round_trip_open() {
        let req = ViewerRequest::Open {
            path: PathBuf::from("plasmid.gb"),
        };
        let json = serde_json::to_string(&req).unwrap();
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(back, ViewerRequest::Open { .. }));
    }

    #[test]
    fn viewer_request_serde_round_trip_close() {
        let req = ViewerRequest::Close;
        let json = serde_json::to_string(&req).unwrap();
        assert_eq!(json, r#"{"method":"close"}"#);
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(back, ViewerRequest::Close));
    }

    #[test]
    fn viewer_request_serde_round_trip_enzymes() {
        let req = ViewerRequest::Enzymes {
            query: "EcoRI BamHI".into(),
            op: EnzymeOp::Set,
            target: Target::active(),
            dam: true,
            dcm: true,
            cpg: false,
        };
        let json = serde_json::to_string(&req).unwrap();
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(back, ViewerRequest::Enzymes { ref query, .. } if query == "EcoRI BamHI"));
    }

    // ── Editor write-op serde round-trips (v0.2) ──────────────────────────────

    #[test]
    fn viewer_request_serde_round_trip_insert() {
        let req = ViewerRequest::Insert {
            pos: 10,
            bases: "ATG".into(),
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert_eq!(json, r#"{"method":"insert","pos":10,"bases":"ATG"}"#);
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(
            matches!(back, ViewerRequest::Insert { pos: 10, ref bases, ref target } if bases == "ATG" && target == &Target::active())
        );
    }

    #[test]
    fn viewer_request_serde_round_trip_delete() {
        let req = ViewerRequest::Delete {
            start: 5,
            end: 9,
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert_eq!(json, r#"{"method":"delete","start":5,"end":9}"#);
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::Delete {
                start: 5,
                end: 9,
                ref target
            } if target == &Target::active()
        ));
    }

    #[test]
    fn viewer_request_serde_round_trip_reverse_complement() {
        let req = ViewerRequest::ReverseComplement {
            start: 0,
            end: 4,
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        // snake_case method tag derived from the variant name.
        assert_eq!(json, r#"{"method":"reverse_complement","start":0,"end":4}"#);
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::ReverseComplement {
                start: 0,
                end: 4,
                ..
            }
        ));
    }

    #[test]
    fn viewer_request_serde_add_feature_strand_defaults() {
        // strand omitted on the wire → defaults to "+".
        let json = r#"{"method":"add_feature","start":0,"end":9,"kind":"CDS","label":"gene"}"#;
        let req: ViewerRequest = serde_json::from_str(json).unwrap();
        assert!(matches!(
            req,
            ViewerRequest::AddFeature { ref kind, ref label, ref strand, .. }
            if kind == "CDS" && label == "gene" && strand == "+"
        ));
    }

    #[test]
    fn viewer_request_serde_round_trip_undo_save() {
        for (req, tag) in [
            (
                ViewerRequest::Undo {
                    target: Target::active(),
                },
                "undo",
            ),
            (
                ViewerRequest::Save {
                    force: false,
                    target: Target::active(),
                },
                "save",
            ),
        ] {
            let json = serde_json::to_string(&req).unwrap();
            assert_eq!(json, format!(r#"{{"method":"{tag}"}}"#));
            let back: ViewerRequest = serde_json::from_str(&json).unwrap();
            assert_eq!(back.target().and_then(|t| t.view), None);
        }
    }

    #[test]
    fn viewer_request_editor_view_target_round_trips() {
        let req = ViewerRequest::Insert {
            pos: 3,
            bases: "C".into(),
            target: Target::view(crate::ViewId(7)),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert!(json.contains("\"view\":7"));
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert_eq!(back.target().and_then(|t| t.view), Some(crate::ViewId(7)));
    }

    #[test]
    fn viewer_request_serde_round_trip_enzymes_preset() {
        let req = ViewerRequest::Enzymes {
            query: "unique".into(),
            op: EnzymeOp::Set,
            target: Target::active(),
            dam: true,
            dcm: true,
            cpg: false,
        };
        let json = serde_json::to_string(&req).unwrap();
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(back, ViewerRequest::Enzymes { ref query, .. } if query == "unique"));
    }

    // ── dispatch correctness ──────────────────────────────────────────────────
    //
    // Open and Close are not dispatch-level operations after the Stage 2.5a
    // model split — they're workspace-scoped (allocate/free buffers and
    // views) and tested in `seqforge_app::workspace::tests`.

    #[test]
    fn dispatch_goto_mutates_view() {
        let (mut view, buf, mut ann) = fixture();
        let resp = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::GoTo {
                position: 3,
                target: Target::active(),
            },
        )
        .unwrap();
        assert_eq!(view.scroll_to, Some(2));
        assert!(
            matches!(view.selection.text_range(), Some(sel) if sel.anchor == 2 && sel.is_cursor())
        );
        assert!(matches!(resp, ViewerResponse::Navigated { position: 3 }));
    }

    fn select(
        view: &mut View,
        buf: &Buffer,
        ann: &mut Annotations,
        start: Option<usize>,
        end: Option<usize>,
        all: bool,
    ) -> Result<ViewerResponse, DispatchError> {
        dispatch(
            view,
            buf,
            ann,
            &FakeBio::new(),
            ViewerRequest::Select {
                start,
                end,
                all,
                invert: false,
                clear: false,
                target: Target::active(),
            },
        )
    }

    #[test]
    fn dispatch_select_sets_a_range_a_caret_or_everything() {
        let (mut view, buf, mut ann) = fixture(); // seq len = 8

        let r = select(&mut view, &buf, &mut ann, Some(2), Some(6), false).unwrap();
        assert!(matches!(r, ViewerResponse::Selected { start: 2, end: 6 }));
        assert_eq!(view.selection.text_range(), Some(Selection::range(2, 6)));

        // start == end is a caret, not an empty range.
        select(&mut view, &buf, &mut ann, Some(3), Some(3), false).unwrap();
        assert_eq!(view.selection.text_range(), Some(Selection::cursor(3)));

        let r = select(&mut view, &buf, &mut ann, None, None, true).unwrap();
        assert!(matches!(r, ViewerResponse::Selected { start: 0, end: 8 }));
        assert_eq!(view.selection.text_range(), Some(Selection::range(0, 8)));
    }

    #[test]
    fn dispatch_select_rejects_bad_ranges_without_changing_the_selection() {
        let (mut view, buf, mut ann) = fixture(); // seq len = 8
        select(&mut view, &buf, &mut ann, Some(1), Some(4), false).unwrap();
        let before = view.selection.text_range();

        for (s, e) in [(Some(5), Some(2)), (Some(0), Some(9))] {
            let err = select(&mut view, &buf, &mut ann, s, e, false).unwrap_err();
            assert!(
                matches!(err, DispatchError::OutOfRange { .. }),
                "{s:?}..{e:?}"
            );
        }
        let err = select(&mut view, &buf, &mut ann, Some(1), None, false).unwrap_err();
        assert!(matches!(err, DispatchError::InvalidInput(_)));
        assert_eq!(view.selection.text_range(), before);
    }

    #[test]
    fn find_next_steps_through_the_hits_and_wraps() {
        let hit = |s: usize, l: usize| SearchHit { span: Span::new(s, l), strand: Strand::Forward };
        let hits = vec![hit(2, 3), hit(10, 3), hit(30, 3)];
        let on = |i: usize| Some(Selection::from_span(hits[i].span, 100));
        // From a hit: the next, wrapping; back, the previous, wrapping.
        assert_eq!(next_hit(&hits, on(0), 100, false), 1);
        assert_eq!(next_hit(&hits, on(2), 100, false), 0);
        assert_eq!(next_hit(&hits, on(0), 100, true), 2);
        assert_eq!(next_hit(&hits, on(1), 100, true), 0);
        // From something that is not a hit: the first one after it, or before it going back.
        let caret = Some(Selection::cursor(12));
        assert_eq!(next_hit(&hits, caret, 100, false), 2);
        assert_eq!(next_hit(&hits, caret, 100, true), 1);
        assert_eq!(next_hit(&hits, Some(Selection::cursor(50)), 100, false), 0, "past the last: round to the first");
        assert_eq!(next_hit(&hits, Some(Selection::cursor(0)), 100, true), 2, "before the first: round to the last");
        // No selection: the ends.
        assert_eq!(next_hit(&hits, None, 100, false), 0);
        assert_eq!(next_hit(&hits, None, 100, true), 2);
        assert_eq!(hit_position(&hits, on(1), 100), Some(1));
        assert_eq!(hit_position(&hits, caret, 100), None);
    }

    #[test]
    fn invert_selection_takes_what_the_selection_leaves_out() {
        let r = |s, e| Some(Selection::range(s, e));
        // Nothing or a caret: everything.
        assert_eq!(invert_selection(None, 10, false).unwrap(), Selection::range(0, 10));
        assert_eq!(invert_selection(Some(Selection::cursor(4)), 10, true).unwrap(), Selection::range(0, 10));
        // Everything: a caret.
        assert_eq!(invert_selection(r(0, 10), 10, false).unwrap(), Selection::cursor(0));
        // Linear: the selection must touch an end.
        assert_eq!(invert_selection(r(0, 3), 10, false).unwrap(), Selection::range(3, 10));
        assert_eq!(invert_selection(r(7, 10), 10, false).unwrap(), Selection::range(0, 7));
        assert!(invert_selection(r(3, 5), 10, false).is_err());
        // Circular: the arc from the end round to the start, crossing the origin.
        let inv = invert_selection(r(3, 5), 10, true).unwrap();
        assert!(inv.wrap);
        assert_eq!(inv.to_span(10), Span { start: 5, len: 8 });
        // Inverting twice gets the original back.
        let back = invert_selection(Some(inv), 10, true).unwrap();
        assert_eq!(back.to_span(10), Span { start: 3, len: 2 });
    }

    #[test]
    fn select_request_serde_round_trips_and_clap_requires_a_range_or_all() {
        use clap::Parser;
        let all = ViewerRequest::Select {
            start: None,
            end: None,
            all: true,
            invert: false,
            clear: false,
            target: Target::active(),
        };
        let json = serde_json::to_string(&all).unwrap();
        assert_eq!(json, r#"{"method":"select","all":true}"#);
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(back, ViewerRequest::Select { all: true, .. }));

        #[derive(Parser)]
        struct Cli {
            #[command(subcommand)]
            cmd: ViewerRequest,
        }
        assert!(Cli::try_parse_from(["t", "select", "--all"]).is_ok());
        assert!(Cli::try_parse_from(["t", "select", "2", "6"]).is_ok());
        assert!(
            Cli::try_parse_from(["t", "select"]).is_err(),
            "needs a range or --all"
        );
        assert!(
            Cli::try_parse_from(["t", "select", "2", "6", "--all"]).is_err(),
            "a range and --all conflict"
        );
    }

    #[test]
    fn dispatch_goto_out_of_range_returns_error() {
        let (mut view, buf, mut ann) = fixture(); // seq len = 8
        let err = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::GoTo {
                position: 9,
                target: Target::active(),
            },
        )
        .unwrap_err();
        assert!(matches!(
            err,
            DispatchError::OutOfRange {
                position: 9,
                seq_len: 8
            }
        ));
    }

    #[test]
    fn dispatch_list_features_returns_id_table() {
        let (mut view, buf, _) = fixture();
        let mut ann = Annotations::new(vec![crate::Feature {
            id: Default::default(),
            location: crate::Location::simple(1..4),
            raw_kind: "CDS".into(),
            label: "gene".into(),
            strand: crate::Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        }]);
        let minted = ann.iter().next().unwrap().id;
        let resp = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::ListFeatures {
                target: Target::active(),
            },
        )
        .unwrap();
        match resp {
            ViewerResponse::Features { features, .. } => {
                assert_eq!(features.len(), 1);
                assert_eq!(features[0].id, minted);
                assert_eq!(features[0].kind, "CDS");
                assert_eq!(features[0].span, Span::from_range(1..4));
            }
            other => panic!("expected Features, got {other:?}"),
        }
    }

    #[test]
    fn dto_span_serializes_as_start_len() {
        // P5b: FeatureInfo/PrimerSiteInfo carry a `span` that serializes natively
        // as `{start, len}` (the pre-release wire shape — no adapter). A wrapping
        // span round-trips exactly, unlike the old `{start, end}` which couldn't
        // represent an origin-crossing footprint.
        let fi = FeatureInfo {
            id: FeatureId(3),
            kind: "CDS".into(),
            label: "ori".into(),
            span: Span::new(16, 8), // wraps on L=20
            strand: Strand::Forward,
            note: None,
        };
        let json = serde_json::to_string(&fi).unwrap();
        assert!(
            json.contains("\"span\":{\"start\":16,\"len\":8}"),
            "span serializes as {{start,len}}: {json}"
        );
        let back: FeatureInfo = serde_json::from_str(&json).unwrap();
        assert_eq!(back.span, Span::new(16, 8));
        assert_eq!(
            back.span.linear_pieces(20),
            crate::span::Pieces::Two(16..20, 0..4)
        );
    }

    #[test]
    fn dispatch_list_primers_returns_projection() {
        let (mut view, buf, _) = fixture();
        let mut ann = Annotations::default();
        let minted = ann.add_primer(Primer {
            id: Default::default(),
            name: "p1".into(),
            sequence: "ATGC".into(),
            binding: Some(Span::from_range(0..4)),
            strand: crate::Strand::Forward,
            qualifiers: Default::default(),
        });
        let resp = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::ListPrimers {
                target: Target::active(),
            },
        )
        .unwrap();
        match resp {
            ViewerResponse::Primers { primers, .. } => {
                assert_eq!(primers.len(), 1);
                assert_eq!(primers[0].id, minted);
                assert_eq!(primers[0].name, "p1");
                assert_eq!(primers[0].binding, Some(Span::from_range(0..4)));
                assert_eq!(primers[0].len, 4);
            }
            other => panic!("expected Primers, got {other:?}"),
        }
    }

    #[test]
    fn viewer_request_serde_round_trip_add_primer() {
        // strand omitted → defaults to "+"; name/start/end omitted stay None
        // (floating oligo). Method tag is snake_case.
        let json = r#"{"method":"add_primer","sequence":"ATGC"}"#;
        let req: ViewerRequest = serde_json::from_str(json).unwrap();
        assert!(matches!(
            req,
            ViewerRequest::AddPrimer { ref sequence, ref strand, name: None, start: None, end: None, .. }
            if sequence == "ATGC" && strand == "+"
        ));
        // Round-trips with a footprint.
        let full = ViewerRequest::AddPrimer {
            name: Some("p".into()),
            sequence: "ATGC".into(),
            start: Some(0),
            end: Some(4),
            strand: "-".into(),
            target: Target::active(),
        };
        let back: ViewerRequest =
            serde_json::from_str(&serde_json::to_string(&full).unwrap()).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::AddPrimer {
                start: Some(0),
                end: Some(4),
                ..
            }
        ));
    }

    #[test]
    fn viewer_request_serde_round_trip_update_remove_primer() {
        let upd = ViewerRequest::UpdatePrimer {
            id: PrimerId(3),
            name: None,
            sequence: Some("ATG".into()),
            strand: None,
            start: None,
            end: Some(9),
            detach: false,
            target: Target::active(),
        };
        let json = serde_json::to_string(&upd).unwrap();
        assert!(json.contains(r#""method":"update_primer""#), "got {json}");
        // `detach: false` is the omitted default — it must not bloat the wire.
        assert!(!json.contains("detach"), "default detach elided: {json}");
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::UpdatePrimer {
                id: PrimerId(3),
                end: Some(9),
                detach: false,
                ..
            }
        ));

        // A detach request round-trips and carries the flag.
        let detach = ViewerRequest::UpdatePrimer {
            id: PrimerId(3),
            name: None,
            sequence: None,
            strand: None,
            start: None,
            end: None,
            detach: true,
            target: Target::active(),
        };
        let json = serde_json::to_string(&detach).unwrap();
        assert!(json.contains(r#""detach":true"#), "got {json}");
        let back: ViewerRequest =
            serde_json::from_str(&serde_json::to_string(&detach).unwrap()).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::UpdatePrimer { detach: true, .. }
        ));

        // RescanPrimer round-trips.
        let rescan = ViewerRequest::RescanPrimer {
            id: PrimerId(5),
            target: Target::active(),
        };
        let json = serde_json::to_string(&rescan).unwrap();
        assert!(json.contains(r#""method":"rescan_primer""#), "got {json}");
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::RescanPrimer {
                id: PrimerId(5),
                ..
            }
        ));

        // AddPrimerSite round-trips; optional overhang/flank elide when None.
        let site = ViewerRequest::AddPrimerSite {
            id: PrimerId(3),
            enzyme: "BsaI".into(),
            overhang: Some("AATG".into()),
            flank: None,
            target: Target::active(),
        };
        let json = serde_json::to_string(&site).unwrap();
        assert!(json.contains(r#""method":"add_primer_site""#), "got {json}");
        assert!(json.contains(r#""overhang":"AATG""#), "got {json}");
        assert!(!json.contains("flank"), "None flank elided: {json}");
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::AddPrimerSite {
                id: PrimerId(3),
                ..
            }
        ));

        let rm = ViewerRequest::RemovePrimer {
            id: PrimerId(7),
            target: Target::active(),
        };
        let back: ViewerRequest =
            serde_json::from_str(&serde_json::to_string(&rm).unwrap()).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::RemovePrimer {
                id: PrimerId(7),
                ..
            }
        ));
    }

    #[test]
    fn remove_feature_request_serde_round_trips_id() {
        let req = ViewerRequest::RemoveFeature {
            id: FeatureId(42),
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert!(json.contains(r#""id":42"#), "got {json}");
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::RemoveFeature {
                id: FeatureId(42),
                ..
            }
        ));
    }

    #[test]
    fn dispatch_goto_position_zero_returns_error() {
        let (mut view, buf, mut ann) = fixture();
        let err = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::GoTo {
                position: 0,
                target: Target::active(),
            },
        )
        .unwrap_err();
        assert!(matches!(err, DispatchError::OutOfRange { position: 0, .. }));
    }

    #[test]
    fn dispatch_find_records_call_args() {
        let (mut view, buf, mut ann) = fixture();
        let bio = FakeBio::new().with_hit(2, 6);
        dispatch(
            &mut view,
            &buf,
            &mut ann,
            &bio,
            ViewerRequest::Find {
                pattern: "ATGC".into(),
                mismatches: 1,
                target: Target::active(),
            },
        )
        .unwrap();
        let calls = bio.find_calls.borrow();
        assert_eq!(calls.len(), 1);
        assert_eq!(calls[0].0, b"ATGC");
        assert_eq!(calls[0].1, 1);
        assert_eq!(view.scroll_to, Some(2));
        assert_eq!(view.search_hits.len(), 1);
    }

    #[test]
    fn dispatch_find_next_cycles_the_hits_and_reports_which_one() {
        let (mut view, buf, mut ann) = fixture();
        let bio = FakeBio::new().with_hit(2, 6);
        let run = |view: &mut View, ann: &mut Annotations, req: ViewerRequest| dispatch(view, &buf, ann, &bio, req);
        // Nothing found yet: an error that says so.
        let step = |back| ViewerRequest::FindNext { back, target: Target::active() };
        assert!(run(&mut view, &mut ann, step(false)).is_err());
        let find = ViewerRequest::Find { pattern: "ATGC".into(), mismatches: 0, target: Target::active() };
        run(&mut view, &mut ann, find).unwrap();
        // One hit: stepping stays on it, as "1 of 1".
        let r = run(&mut view, &mut ann, step(false)).unwrap();
        assert!(matches!(r, ViewerResponse::SearchStep { index: 1, count: 1, start: 2, .. }), "{r:?}");
        // Two hits: forward and back swap between them.
        view.search_hits.push(SearchHit { span: Span::new(5, 2), strand: Strand::Forward });
        let r = run(&mut view, &mut ann, step(false)).unwrap();
        assert!(matches!(r, ViewerResponse::SearchStep { index: 2, count: 2, start: 5, .. }), "{r:?}");
        assert_eq!(view.scroll_to, Some(5));
        let r = run(&mut view, &mut ann, step(true)).unwrap();
        assert!(matches!(r, ViewerResponse::SearchStep { index: 1, count: 2, start: 2, .. }), "{r:?}");
    }

    #[test]
    fn dispatch_enzymes_empty_clears_cut_sites() {
        let (mut view, buf, mut ann) = fixture();
        view.cut_sites.push(crate::CutSite {
            enzyme: "EcoRI".into(),
            pattern: "GAATTC".into(),
            recognition: Span::new(0, 6),
            cut_pos: 1,
            bottom_cut_pos: 5,
        });
        let resp = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::Enzymes {
                query: String::new(),
                op: EnzymeOp::Set,
                target: Target::active(),
                dam: true,
                dcm: true,
                cpg: false,
            },
        )
        .unwrap();
        assert!(view.cut_sites.is_empty());
        assert!(view.active_enzymes.is_empty());
        assert!(view.methyl_states.is_empty());
        assert!(matches!(resp, ViewerResponse::CutSites { count: 0, .. }));
    }

    #[test]
    fn dispatch_enzymes_caches_methyl_states_parallel_to_sites() {
        let (mut view, buf, mut ann) = fixture();
        let bio = FakeBio::new().with_site(0).with_site(10);
        let enzymes = |view: &mut View, ann: &mut Annotations, dam: bool| {
            dispatch(
                view,
                &buf,
                ann,
                &bio,
                ViewerRequest::Enzymes {
                    query: "EcoRI".into(),
                    op: EnzymeOp::Set,
                    target: Target::active(),
                    dam,
                    dcm: false,
                    cpg: false,
                },
            )
            .unwrap()
        };
        // Dam on: cache is populated, parallel to sites, and reflects the context.
        enzymes(&mut view, &mut ann, true);
        assert_eq!(view.methyl_states.len(), view.cut_sites.len());
        assert!(
            view.methyl_states
                .iter()
                .all(|s| *s == MethylState::Blocked)
        );
        // Re-run with Dam off: cache refreshes to the new context.
        enzymes(&mut view, &mut ann, false);
        assert!(
            view.methyl_states
                .iter()
                .all(|s| *s == MethylState::Cuttable)
        );
    }

    /// Run an enzyme op against `view`, returning nothing — callers assert on
    /// `view.active_enzymes` afterward.
    fn enzyme_op(view: &mut View, buf: &Buffer, ann: &mut Annotations, query: &str, op: EnzymeOp) {
        dispatch(
            view,
            buf,
            ann,
            &FakeBio::new(),
            ViewerRequest::Enzymes {
                query: query.into(),
                op,
                target: Target::active(),
                dam: true,
                dcm: true,
                cpg: false,
            },
        )
        .unwrap();
    }

    #[test]
    fn dispatch_enzymes_add_unions_into_active_set() {
        let (mut view, buf, mut ann) = fixture();
        enzyme_op(&mut view, &buf, &mut ann, "EcoRI", EnzymeOp::Set);
        enzyme_op(&mut view, &buf, &mut ann, "BamHI", EnzymeOp::Add);
        assert_eq!(
            view.active_enzymes,
            vec!["EcoRI".to_string(), "BamHI".to_string()]
        );
    }

    #[test]
    fn dispatch_enzymes_add_is_idempotent_case_insensitive() {
        let (mut view, buf, mut ann) = fixture();
        enzyme_op(&mut view, &buf, &mut ann, "EcoRI", EnzymeOp::Set);
        enzyme_op(&mut view, &buf, &mut ann, "ecori", EnzymeOp::Add);
        assert_eq!(view.active_enzymes, vec!["EcoRI".to_string()]);
    }

    #[test]
    fn dispatch_enzymes_remove_subtracts_by_name() {
        let (mut view, buf, mut ann) = fixture();
        enzyme_op(&mut view, &buf, &mut ann, "EcoRI BamHI", EnzymeOp::Set);
        enzyme_op(&mut view, &buf, &mut ann, "EcoRI", EnzymeOp::Remove);
        assert_eq!(view.active_enzymes, vec!["BamHI".to_string()]);
    }

    #[test]
    fn dispatch_find_returns_search_results() {
        let (mut view, buf, mut ann) = fixture();
        let bio = FakeBio::new().with_hit(2, 6);
        let resp = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &bio,
            ViewerRequest::Find {
                pattern: "ATGC".into(),
                mismatches: 0,
                target: Target::active(),
            },
        )
        .unwrap();
        assert!(matches!(
            resp,
            ViewerResponse::SearchResults { count: 1, .. }
        ));
        if let ViewerResponse::SearchResults { hits, .. } = resp {
            assert_eq!(hits[0].span.start, 2);
        }
    }

    // ── Freshen-at-read: version-fingerprinted derived results ────────────────

    /// Convenience: run the `Enzymes` scan (dam/dcm off so methyl is Cuttable).
    fn scan(view: &mut View, buf: &Buffer, ann: &mut Annotations, bio: &FakeBio, query: &str) {
        dispatch(
            view,
            buf,
            ann,
            bio,
            ViewerRequest::Enzymes {
                query: query.into(),
                op: EnzymeOp::Set,
                target: Target::active(),
                dam: false,
                dcm: false,
                cpg: false,
            },
        )
        .unwrap();
    }

    #[test]
    fn scan_stamps_results_version_and_rescan_refreshes_after_edit() {
        let (mut view, mut buf, mut ann) = fixture();
        let bio = FakeBio::new().with_site(0);
        scan(&mut view, &buf, &mut ann, &bio, "EcoRI");
        assert_eq!(view.cut_sites.len(), 1);
        assert_eq!(view.results_version, Some(buf.version));
        assert!(
            !view.cut_sites_stale(buf.version),
            "fresh right after a scan"
        );

        // An edit bumps the buffer version; the overlay is now stale.
        buf.version += 1;
        assert!(view.cut_sites_stale(buf.version));

        // Freshen-at-read re-derives against the bumped version and re-stamps.
        // `rescan_if_stale` takes the view explicitly — no "active"/focus input —
        // which is exactly why a CLI-targeted, non-focused view stays correct.
        rescan_if_stale(&mut view, &buf, &bio);
        assert_eq!(view.results_version, Some(buf.version));
        assert!(!view.cut_sites_stale(buf.version));
        assert_eq!(view.cut_sites.len(), 1);
    }

    #[test]
    fn rescan_rescans_even_when_prior_scan_found_no_sites() {
        // Staleness keys on `active_enzymes` (the config), not `cut_sites` (the
        // output): an empty prior result is NOT proof of freshness — an edit can
        // introduce a site where the last scan found none.
        let (mut view, mut buf, mut ann) = fixture();
        let empty = FakeBio::new(); // finds nothing
        scan(&mut view, &buf, &mut ann, &empty, "EcoRI");
        assert!(view.cut_sites.is_empty());
        assert!(!view.active_enzymes.is_empty());

        buf.version += 1; // edit
        assert!(
            view.cut_sites_stale(buf.version),
            "empty prior result with active enzymes must read as stale"
        );

        let now_has_site = FakeBio::new().with_site(0);
        rescan_if_stale(&mut view, &buf, &now_has_site);
        assert_eq!(view.cut_sites.len(), 1, "rescan discovers the new site");
        assert_eq!(view.results_version, Some(buf.version));
    }

    #[test]
    fn rescan_clears_stale_search_hits_without_recomputing() {
        let (mut view, mut buf, mut ann) = fixture();
        let bio = FakeBio::new().with_hit(2, 6);
        dispatch(
            &mut view,
            &buf,
            &mut ann,
            &bio,
            ViewerRequest::Find {
                pattern: "ATGC".into(),
                mismatches: 0,
                target: Target::active(),
            },
        )
        .unwrap();
        assert_eq!(view.search_hits.len(), 1);
        assert_eq!(view.search_version, Some(buf.version));

        buf.version += 1; // edit invalidates the search
        assert!(view.search_stale(buf.version));
        rescan_if_stale(&mut view, &buf, &bio);
        assert!(
            view.search_hits.is_empty(),
            "stale search is cleared (query not retained), not re-run"
        );
        assert_eq!(view.search_version, None);
    }

    #[test]
    fn rescan_is_noop_with_no_active_enzymes_or_search() {
        // A view that never scanned/searched must not acquire results on freshen.
        let (mut view, mut buf, _ann) = fixture();
        let bio = FakeBio::new().with_site(0);
        buf.version += 5;
        rescan_if_stale(&mut view, &buf, &bio);
        assert!(view.cut_sites.is_empty());
        assert!(view.search_hits.is_empty());
        assert_eq!(view.results_version, None);
    }

    #[test]
    fn dispatch_find_empty_pattern_clears() {
        let (mut view, buf, mut ann) = fixture();
        view.search_hits.push(SearchHit {
            span: Span::from_range(0..4),
            strand: crate::Strand::Forward,
        });
        // Pre-populate a selection so we can verify clear-on-empty behavior.
        view.selection = ViewSelection::Text(Selection::range(0, 4));
        let resp = dispatch(
            &mut view,
            &buf,
            &mut ann,
            &FakeBio::new(),
            ViewerRequest::Find {
                pattern: "".into(),
                mismatches: 0,
                target: Target::active(),
            },
        )
        .unwrap();
        assert!(view.search_hits.is_empty());
        // Tier 2 #10: empty pattern also drops the selection.
        assert!(
            view.selection.is_none(),
            "selection should be cleared on empty Find"
        );
        assert!(matches!(
            resp,
            ViewerResponse::SearchResults { count: 0, .. }
        ));
    }

    // ── select-cut ────────────────────────────────────────────────────────

    fn view_with_cuts() -> (View, Buffer, Annotations) {
        let (mut view, buffer, ann) = fixture();
        let site = |name: &str, start: usize, cut: usize, bottom: usize| CutSite {
            enzyme: name.into(),
            pattern: String::new(),
            recognition: crate::Span::new(start, 2),
            cut_pos: cut,
            bottom_cut_pos: bottom,
        };
        view.cut_sites = vec![
            site("EcoRI", 0, 1, 5),
            site("BamHI", 2, 3, 7),
            site("BamHI", 6, 7, 11),
        ];
        (view, buffer, ann)
    }

    fn select_cut(
        view: &mut View,
        buf: &Buffer,
        ann: &mut Annotations,
        from: &str,
        to: Option<&str>,
    ) -> Result<ViewerResponse, DispatchError> {
        dispatch(
            view,
            buf,
            ann,
            &FakeBio::new(),
            ViewerRequest::SelectCut {
                from: from.into(),
                to: to.map(Into::into),
                target: Target::active(),
            },
        )
    }

    #[test]
    fn select_cut_picks_one_site_or_the_fragment_between_two_on_both_strands() {
        let (mut view, buf, mut ann) = view_with_cuts();
        let r = select_cut(&mut view, &buf, &mut ann, "ecori", None).unwrap();
        assert!(matches!(
            r,
            ViewerResponse::CutSelected {
                start: 0,
                end: 2,
                ..
            }
        ));
        assert!(matches!(view.selection, ViewSelection::CutSite { .. }));

        let r = select_cut(&mut view, &buf, &mut ann, "EcoRI", Some("BamHI@7")).unwrap();
        let ViewerResponse::CutSelected {
            start,
            end,
            bottom_start,
            bottom_end,
            ..
        } = r
        else {
            panic!()
        };
        assert_eq!((start, end), (1, 7), "top strand: cut to cut");
        assert_eq!(
            (bottom_start, bottom_end),
            (5, 11),
            "bottom strand: cut to cut"
        );
        assert!(matches!(view.selection, ViewSelection::CutFragment { .. }));
    }

    #[test]
    fn select_cut_explains_a_missing_or_ambiguous_site() {
        let (mut view, buf, mut ann) = view_with_cuts();
        let before = view.selection.clone();
        let err = |view: &mut View, ann: &mut Annotations, f: &str, t: Option<&str>| {
            select_cut(view, &buf, ann, f, t).unwrap_err().to_string()
        };
        assert!(err(&mut view, &mut ann, "NotI", None).contains("show the enzyme first"));
        let amb = err(&mut view, &mut ann, "BamHI", None);
        assert!(
            amb.contains("cuts 2 times") && amb.contains("BamHI@3") && amb.contains("BamHI@7"),
            "{amb}"
        );
        assert!(err(&mut view, &mut ann, "BamHI@4", None).contains("no site starting at 4"));
        assert!(err(&mut view, &mut ann, "BamHI@x", None).contains("1-based"));
        assert!(err(&mut view, &mut ann, "EcoRI", Some("NotI")).contains("NotI"));
        // A refused request changes nothing.
        assert_eq!(view.selection, before);
    }
}

#[cfg(test)]
mod target_tests {
    use super::*;

    /// The wire shape is unchanged for the pre-existing form: `Target` is
    /// flattened, so `view` still sits at the top level of the request object
    /// and an omitted target still means "the active view".
    #[test]
    fn view_targeting_is_wire_compatible() {
        let req: ViewerRequest =
            serde_json::from_str(r#"{"method":"goto","position":42,"view":3}"#).unwrap();
        match &req {
            ViewerRequest::GoTo { position, target } => {
                assert_eq!(*position, 42);
                assert_eq!(target.kind().unwrap(), TargetKind::View(ViewId(3)));
            }
            other => panic!("wrong variant: {other:?}"),
        }
        let json = serde_json::to_string(&req).unwrap();
        assert!(json.contains(r#""view":3"#), "round trip: {json}");
        assert!(
            !json.contains("path"),
            "an unset path must not appear: {json}"
        );
    }

    #[test]
    fn an_omitted_target_is_the_active_view() {
        let req: ViewerRequest = serde_json::from_str(r#"{"method":"goto","position":1}"#).unwrap();
        let ViewerRequest::GoTo { target, .. } = &req else {
            panic!("wrong variant")
        };
        assert_eq!(target.kind().unwrap(), TargetKind::Active);
        // and it serializes back to the same minimal object
        assert_eq!(
            serde_json::to_string(&req).unwrap(),
            r#"{"method":"goto","position":1}"#
        );
    }

    /// The new arm: a file, addressable over the socket as well as the CLI.
    #[test]
    fn a_path_target_round_trips() {
        let req = ViewerRequest::GoTo {
            position: 7,
            target: Target::path("/tmp/p.gb"),
        };
        let json = serde_json::to_string(&req).unwrap();
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        let ViewerRequest::GoTo { target, .. } = &back else {
            panic!("wrong variant")
        };
        assert_eq!(
            target.kind().unwrap(),
            TargetKind::Path(std::path::Path::new("/tmp/p.gb"))
        );
        assert!(target.is_path(), "runnable without a session");
    }

    /// `clap` rejects this on the command line, but a hand-written socket
    /// payload can carry both. Preferring one silently would be a wrong answer.
    #[test]
    fn naming_both_a_view_and_a_path_is_an_error() {
        let t = Target {
            view: Some(ViewId(1)),
            path: Some("/tmp/p.gb".into()),
        };
        let err = t.kind().unwrap_err();
        assert!(err.to_string().contains("mutually exclusive"), "{err}");
        assert!(!t.is_path(), "ambiguous targets are not locally runnable");
    }

    #[test]
    fn display_request_round_trips_and_parses_on_the_command_line() {
        use clap::Parser;
        let req = ViewerRequest::Display {
            frames: Some("+1,-2".into()),
            cds: Some(true),
            orfs: None,
            orf_min_aa: None,
            orf_stop_to_stop: None,
            orf_forward_only: None,
            run_on: Some(false),
            features: None,
            primers: None,
            enzymes: None,
            translations: None,
            numbering: None,
            target: Target::active(),
        };
        let json = serde_json::to_string(&req).unwrap();
        assert_eq!(
            json, r#"{"method":"display","frames":"+1,-2","cds":true,"run_on":false}"#,
            "unset options stay off the wire"
        );
        let back: ViewerRequest = serde_json::from_str(&json).unwrap();
        assert!(matches!(
            back,
            ViewerRequest::Display {
                cds: Some(true),
                run_on: Some(false),
                orfs: None,
                ..
            }
        ));

        #[derive(Parser)]
        struct Cli {
            #[command(subcommand)]
            cmd: ViewerRequest,
        }
        let parsed = Cli::try_parse_from([
            "t",
            "display",
            "--frames",
            "all",
            "--orfs",
            "true",
            "--features",
            "false",
        ])
        .unwrap();
        assert!(matches!(
            parsed.cmd,
            ViewerRequest::Display {
                orfs: Some(true),
                features: Some(false),
                cds: None,
                ..
            }
        ));
        assert!(Cli::try_parse_from(["t", "display", "--orfs", "maybe"]).is_err());
    }
}
