//! Typed application commands and the single mutation site (`apply`).
//!
//! See [`docs/focus-refactor.md`](../../../docs/focus-refactor.md) §2.2.
//!
//! Every user-, menu-, hotkey-, bar-, and socket-initiated action is an
//! [`AppCommand`]. The frame loop in [`crate::app`] drains
//! `pending_commands` and routes each through [`apply`] — the *only*
//! function that mutates [`AppState`] in response to a command.
//!
//! ## Module layout (Stage 2.5e)
//!
//! - **`mod.rs`** (this file) — the closed enum, the public `apply`
//!   dispatcher, shared helpers (selection diffing, overlay focus
//!   snapshot/restore, dispatch pass-through, dock walking).
//! - **`file.rs`** — Open / Close / recent files / CLI install.
//! - **`nav.rs`** — Find / GoTo / selection / feature highlight.
//! - **`layout.rs`** — focus / tab cycling / center-dock invariants
//!   (Welcome, place-view-tab, activate-tab) + `buffers`/`focus` (CLI parity).
//!
//! Splitting by domain keeps `apply` short and each file under ~250
//! lines as edit, multi-cursor, plugin variants land in Tier 3+.

use std::path::PathBuf;
use std::sync::mpsc;

use seqforge_core::{
    BioOps, DispatchError, FeatureId, Selection, ViewId, ViewSelection, ViewerRequest,
    ViewerResponse,
};

use crate::app::AppState;
use crate::event::AppEvent;
use crate::focus::FocusScope;
use seqforge_session::Executed;

pub(crate) mod assembly;
mod edit;
pub(crate) use file::FastaSavePrompt;
pub(crate) mod file;
mod layout;
mod nav;
pub(crate) mod peptide;
mod stage;

/// A queued command plus the optional one-shot channel that returns
/// the dispatch result. `None` for menu/hotkey/bar-originated commands;
/// `Some(tx)` for socket-originated commands.
pub type PendingCommand = (
    AppCommand,
    Option<mpsc::SyncSender<Result<ViewerResponse, DispatchError>>>,
);

/// Every user-, agent-, or code-initiated action.
///
/// `Viewer(ViewerRequest)` is large; clippy's `large_enum_variant` fires on
/// the Windows x86_64 layout (not on aarch64 macOS / Linux x86_64). Boxing
/// just for the lint would churn every construction site — leave the payload
/// inline until a real size problem shows up.
/// A document that is not a sequence buffer but can hold unsaved work: closing it (or quitting)
/// asks first.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum UnsavedDoc {
    /// A peptide of the peptide editor, by its number.
    Peptide(u64),
    /// An alignment tab.
    Alignment(seqforge_core::AlignId),
}

impl UnsavedDoc {
    /// Whether the document has changes that were not written.
    pub(crate) fn is_dirty(self, state: &AppState) -> bool {
        match self {
            Self::Peptide(id) => state.peptides.get(id).is_some_and(|d| d.dirty),
            Self::Alignment(id) => state.workspace.alignment(id).is_some_and(|a| a.dirty),
        }
    }

    /// The first open peptide or alignment with unsaved changes, if any.
    pub(crate) fn first_dirty(state: &AppState) -> Option<Self> {
        let pep = state.peptides.ids().into_iter().map(Self::Peptide).find(|d| d.is_dirty(state));
        pep.or_else(|| {
            let mut ids: Vec<_> = state.workspace.alignments.keys().copied().collect();
            ids.sort_by_key(|id| format!("{id:?}"));
            ids.into_iter().map(Self::Alignment).find(|d| d.is_dirty(state))
        })
    }

    /// The name to show in the prompt.
    pub(crate) fn name(self, state: &AppState) -> String {
        match self {
            Self::Peptide(id) => state.peptides.get(id).map_or_else(|| "Peptide".into(), |d| d.name.clone()),
            Self::Alignment(id) => state.workspace.alignment(id).map_or_else(|| "Alignment".into(), |a| a.doc.name.clone()),
        }
    }
}

#[derive(Debug, Clone)]
#[allow(clippy::large_enum_variant)]
pub enum AppCommand {
    // ── File / document ──────────────────────────────────────────────
    PromptOpenFile,
    OpenFile(PathBuf),
    ClearRecent,
    /// Close the active view. ⌘W. Routes through `CloseTab` for the
    /// active view id.
    CloseDoc,
    /// Quit the app (`File → Quit`, ⌘Q). Sets `quit_requested`; the update loop
    /// routes it through the same dirty-buffer intercept as an OS window close,
    /// so unsaved work raises the confirm modal instead of exiting silently.
    Quit,
    /// Open the confirm modal for `File → Revert to Saved`.
    OpenRevertConfirm {
        view: Option<ViewId>,
    },
    /// Reload the target view's buffer from disk (`File → Revert`), discarding
    /// in-memory edits + annotations + undo history. GUI-only (needs `bio.load`).
    RevertBuffer {
        view: Option<ViewId>,
    },

    // ── Tabs ─────────────────────────────────────────────────────────
    CloseTab {
        view: ViewId,
    },
    /// Close every tab, or every tab but `keep` (the tab's right-click Close All / Close Others).
    /// A document with unsaved changes is not closed silently: the first of them raises its Save /
    /// Discard / Cancel prompt and the rest stay open.
    CloseTabs {
        keep: Option<crate::tabs::Tab>,
    },
    NextTab,
    PrevTab,

    // ── Overlays ─────────────────────────────────────────────────────
    OpenFind,
    OpenGoTo,
    OpenEnzymes,
    /// Ctrl+N / File, New...: ask what to make: a linear sequence, a circular plasmid or a
    /// protein (each is the `new` verb).
    OpenNewDocument,
    /// File, New, Peptide: an empty peptide in a new tab (the peptide editor has no verb).
    NewPeptide { name: Option<String> },
    /// A peptide of the selected residues of the protein in front.
    PeptideFromSelection,
    /// A peptide was picked in the Save dialog: write it there.
    SavePeptideTo { id: u64, path: PathBuf },
    /// File → Save All Peptides to One File…: ask where.
    PromptSavePeptides,
    /// Write every open peptide to one file, a `>name` record each.
    SavePeptidesTo { path: PathBuf },
    /// Tools, Peptide library...: edit the residue and group tables behind the peptide menus.
    OpenPeptideLibrary,
    /// Edit-menu operation on the peptide tab in front: Select All, Copy, Cut, Paste or Delete (the
    /// peptide editor has no verb).
    PeptideEdit(PeptideEditOp),
    /// File, Open from Benchling...: ask for a registry ID (the `benchling-open` verb does the
    /// same without the dialog).
    OpenBenchling,
    /// File, Open from UniProt...: ask for an accession (the `uniprot-open` verb does the same
    /// without the dialog).
    OpenUniprot,
    /// File, Open from NCBI...: ask for an accession (the `ncbi-open` verb).
    OpenNcbi,
    /// Tools, BLAST...: search NCBI with the active sequence (the `blast` verb).
    OpenBlast,
    /// A BLAST search just started: put its tab in the dock and bring it to the front.
    ShowBlast(u64),
    /// Close a BLAST search's tab (and stop waiting for it).
    CloseBlast { id: u64 },
    /// Close a peptide's or an alignment's tab: with unsaved changes it raises the Save / Discard /
    /// Cancel prompt instead (the × on the tab, Ctrl+W).
    CloseGuarded(UnsavedDoc),
    /// A sequence the Benchling dialog fetched on its thread: open it as a new document (the
    /// second half of the `benchling-open` verb).
    OpenFetched(Box<seqforge_session::benchling::Fetched>),
    /// Ctrl+Shift+C: copy the amino acids of the selection, read in frame 1 from its first base
    /// (a DNA document). The same as Copy As, Amino Acids.
    CopySelectionAminoAcids,
    /// Ctrl+Alt+C: copy the 3' strand of the selection, read 5' to 3' (its reverse complement;
    /// a cut fragment's own bottom strand). The same as Copy As, Reverse Complement, and
    /// `copy --reverse`.
    CopySelectionBottomStrand,
    /// Bring a sequence's tab to the front (a click in the Files pane's lists of open documents).
    ShowView(ViewId),
    /// Bring a peptide's tab to the front (a click in the Files pane's Unsaved list).
    ShowPeptide(u64),
    /// Open the view-settings dialog for one file (the button at the top left of a sequence or
    /// peptide): its colors and sizes, saved in the file.
    OpenFileLook(crate::settings_dialog::LookTarget),
    /// Give a file its own look (the TOML patch it stores) or, with `None`, put it back to the
    /// app's settings. The `look` verb is the command-line way to the same thing.
    SetFileLook {
        target: crate::settings_dialog::LookTarget,
        look: Option<String>,
    },
    /// Open the Settings dialog on one page (the settings buttons of the inspector tabs and
    /// the sequence view).
    OpenSettingsPage(crate::settings_dialog::Page),
    /// Tools: Liability settings: open the dialog for the liability scan.
    OpenLiabilitySettings,
    /// Tools: Motif settings: open the dialog for the motif table.
    OpenMotifSettings,
    /// Tools: Antibody region settings: open the dialog for the antibody regions table.
    OpenRegionSettings,
    /// Tools: Mutation settings: open the dialog for the Fc mutation tables.
    OpenMutationSettings,
    /// Tools: Reformat Antibody: give the antibody in the active protein another isotype and
    /// mutations, as a new document (the `reformat` verb; `reformat-info` and `--check` feed the dialog).
    OpenReformat,
    DismissOverlay,
    SubmitFind {
        pattern: String,
        mismatches: u8,
    },
    SubmitGoTo {
        position: usize,
    },
    /// Replace the active enzyme set with the query's result (`EnzymeOp::Set`).
    SubmitEnzymes {
        query: String,
    },
    /// Union the query's enzymes into the active set (`EnzymeOp::Add`).
    AddEnzymes {
        query: String,
    },
    /// Remove a single enzyme from the active set by name (`EnzymeOp::Remove`).
    RemoveEnzyme {
        name: String,
    },
    /// Update the active view's methylation context. Verdicts derive at read time.
    SetMethylation {
        dam: bool,
        dcm: bool,
        cpg: bool,
    },
    DismissCliStatus,
    /// Unpack a multi-sequence FASTA into a subfolder `folder` (blank = named for
    /// the file) of `location`, one file per record, then show that subfolder in
    /// the Files pane. Confirms the "Multi-sequence FASTA" prompt.
    ConfirmUnpackFasta {
        source: PathBuf,
        location: PathBuf,
        folder: String,
    },

    // ── Focus / layout ───────────────────────────────────────────────
    FocusPane(FocusScope),
    FocusPaneByIndex(usize),
    ResetLayout,
    /// Show/hide the Inspector region (right — active-document surface).
    ToggleInspector,
    /// Minimize the right pane (Inspector and Minimap), or bring back the ones it hid. The left
    /// pane (Files) has `ToggleFiles`.
    ToggleRightPane,
    /// Show/hide the Files region (left — workspace navigation).
    ToggleFiles,
    /// Show/hide the minimap overview (sub-region of the Inspector pane).
    ToggleMinimap,
    /// Show/hide the terminal (command line) at the bottom.
    ToggleTerminal,

    // ── Sequence-part menus (Primers · Enzymes · Translations) ────────
    /// Flip "Show All ORFs" on the active view (Ctrl+Shift+O).
    ToggleOrfs,
    /// Open the ORF Options dialog (Translations menu).
    OpenOrfOptions,
    /// Open the Add / Edit / Delete / PCR primer dialog in a mode (Primers menu;
    /// Add is Ctrl+R).
    OpenPrimerDialog(crate::inspector::PrimerMode),
    /// Open the mass-delete dialog for features or primers (Features / Primers
    /// menus, the Inspector buttons). Removal is `RemoveFeatures` / `RemovePrimers`.
    OpenBulkDelete(crate::inspector::BulkKind),
    /// Open the Common Primers dialog (Primers menu).
    OpenCommonPrimers,
    /// Open the Enzyme Sets dialog (Enzymes menu).
    OpenEnzymeSets,
    /// Open the Digest dialog (Enzymes menu).
    OpenDigestDialog,
    /// Open the Align dialog (Tools menu): sequences, or sequencing reads.
    OpenAlign,
    /// Open the Reverse Translate dialog (a protein → a new DNA document).
    OpenReverseTranslate,
    /// Open the Design Primers wizard (Primers menu), on the selection or the whole sequence.
    OpenDesignPrimers,
    /// Open the Assembly Wizard (File menu).
    OpenAssemblyWizard,
    /// Open the CDR Graft wizard (Tools menu), for the active protein.
    OpenCdrGraft,
    /// Open the Library Generator wizard (Tools menu).
    OpenLibraryGenerator,
    /// Open the Translate to Protein dialog (DNA → a new protein document).
    OpenTranslateToProtein,
    /// Bring an open alignment's tab to the front (placing it first if need be).
    ShowAlignment {
        id: seqforge_core::AlignId,
    },
    /// Ask where to save an open alignment (`format`: `sfaln`, `fasta` or `clustal`),
    /// then `align-save` it there.
    PromptSaveAlignment {
        id: seqforge_core::AlignId,
        format: String,
    },
    /// Digest with the selected enzyme(s): the selected cut site's enzyme, or the
    /// two enzymes of a shift-selected cut-to-cut fragment (A).
    DigestSelected,
    /// Digest with the enzymes now shown on the view — the Enzymes pane's list (B).
    DigestShown,
    /// Digest with a specific list: one of your saved enzyme sets, or a built-in set
    /// such as "Unique cutters" (C).
    DigestWithList {
        name: String,
    },

    // ── Selection ────────────────────────────────────────────────────
    /// Set the active view's one selection (range / cursor / feature / primer /
    /// cut-site object). Replaces the former `SetSelection`/`SelectFeature`/
    /// `SelectPrimer` triple — the mutual exclusion is now structural in
    /// [`ViewSelection`], so producers set the full intent atomically instead of
    /// choreographing a range-set plus an object-set that each clear the others.
    Select(ViewSelection),
    /// Select the whole sequence of the active view (Edit → Select All, Ctrl+A).
    SelectAll,
    /// Select everything the current selection leaves out (Edit → Invert Selection, the
    /// `invert_selection` shortcut; the `select --invert` verb).
    InvertSelection,
    /// Drop the selection and the highlights on the sequence (Edit → Deselect, Ctrl+D; the
    /// `select --clear` verb).
    Deselect,
    /// Move the text caret / extend a range (arrow keys). Sets a `Text`
    /// selection and scrolls only when `focus` has left the viewport — the
    /// path designed for caret-follow. Canvas clicks use [`Self::Select`]
    /// (never scrolls).
    MoveCaret(Selection),
    /// Select a primer by id (Inspector row-click): sets `View.selected_primer`,
    /// and — when attached — selects + reveals its binding footprint.
    RevealPrimer {
        id: seqforge_core::PrimerId,
    },
    /// Cmd-click a primer (Inspector row or map arrow) to build / edit a PCR
    /// `PrimerPair` selection (Phase 3.1b). Bounded, ordered — not multi-select.
    PromotePrimerPair {
        id: seqforge_core::PrimerId,
    },
    /// Select a feature by id (Inspector row-click): sets `View.selected_feature`
    /// and selects + reveals its range.
    RevealFeature {
        id: FeatureId,
    },
    /// Shift-click a cut site (on the sequence or in the Enzymes pane): extend the
    /// selection from the selected cut site (or the anchor of a cut fragment) to
    /// this one, strand by strand. With no cut site selected it just selects `to`.
    /// The `select-cut` verb does the same.
    ExtendCutSelection {
        to: seqforge_core::CutSiteKey,
    },
    /// Select a cut site by key (Inspector Cut-sites row-click): sets the
    /// `CutSite` object selection (single-site granularity) + reveals its
    /// recognition span. The map↔panel counterpart of a map cut-site click.
    RevealCutSite {
        key: seqforge_core::CutSiteKey,
        start: usize,
        end: usize,
    },

    // ── Feature editing (Phase 14) ───────────────────────────────────
    /// Open the unified add/edit feature modal. `id` is `None` for a new
    /// feature (pre-filled from the selection) or `Some` to edit an existing one.
    OpenFeatureForm {
        id: Option<FeatureId>,
        label: String,
        kind: String,
        strand: String,
        start: usize,
        end: usize,
    },
    /// Open the New Feature form over the current range selection (Features → New
    /// Feature from Selection…, Ctrl/Cmd+T). Disabled without a range.
    NewFeatureFromSelection,
    /// Commit the feature modal → `AddFeature` (`id` = `None`) or `UpdateFeature`
    /// (`id` = `Some`), then dismiss.
    SubmitFeatureForm {
        id: Option<FeatureId>,
        label: String,
        kind: String,
        strand: String,
        start: usize,
        end: usize,
        /// Custom color (RGB); `None` = the kind's default (clears an old one).
        color: Option<[u8; 3]>,
        /// The note (`/note`); blank clears it.
        note: String,
    },
    /// Route a feature into the Inspector's inline editor (decision 15,
    /// tab-exclusive editing): dock/focus the pane, select the feature, enter
    /// edit mode. `arm_delete` opens with the two-step delete pre-armed (Delete
    /// gesture / context-menu Delete). Replaces the canvas edit modal.
    EditFeatureInInspector {
        id: FeatureId,
        arm_delete: bool,
    },
    /// Route a primer into the Inspector's inline editor (Phase 2.1, sibling of
    /// `EditFeatureInInspector`): dock/focus the pane, select the primer, enter
    /// edit mode. `arm_delete` opens with the two-step delete pre-armed (Delete
    /// gesture / canvas Delete-on-selected-primer).
    EditPrimerInInspector {
        id: seqforge_core::PrimerId,
        arm_delete: bool,
    },
    /// Open the Rename modal for a feature (right-click → Rename…).
    OpenRenameFeature {
        id: FeatureId,
        label: String,
    },
    /// Commit the Rename modal → one `RenameFeature`, then dismiss.
    SubmitRenameFeature {
        id: FeatureId,
        label: String,
    },
    /// Set which in-canvas translation lanes the active view shows
    /// (Translations menu). Carries the full new state; the menu toggles a
    /// field and sends the whole struct.
    SetTranslationDisplay(crate::viewer::TranslationDisplay),
    /// Set the active view's primer map-overlay display (Inspector Primers-tab
    /// header toggles: show/hide on map, arrows-vs-bases).
    SetPrimerDisplay(crate::viewer::PrimerDisplay),
    /// Set the active view's feature map visibility (Inspector Features-tab
    /// header toggles: show all on map, show the `source` metadata feature).
    SetFeatureVisibility(crate::viewer::FeatureVisibility),
    /// Toggle inline translation for a single feature (right-click → Show/Hide
    /// translation), anchored to that feature's start + strand.
    ToggleFeatureTranslation(FeatureId),
    /// Open the read-only translation window for a range/strand/frame.
    OpenTranslation {
        title: String,
        start: usize,
        end: usize,
        strand: seqforge_core::Strand,
        frame: usize,
    },
    /// Copy the translated protein for `[start, end)` to the OS clipboard as
    /// plain text (forward strand, frame 1). Does **not** fill the sequence
    /// clipboard — protein letters must not become a Paste payload.
    CopyAminoAcids {
        start: usize,
        end: usize,
    },

    // ── Tools ────────────────────────────────────────────────────────
    InstallCli,

    // ── Editor save side-effects ─────────────────────────────────────
    /// Write a buffer to disk (IO). Emitted by `edit::apply_save` (path
    /// known) and by the Save-As dialog on pick. Clears `dirty` + toasts.
    SaveDocument {
        view: Option<ViewId>,
        path: PathBuf,
    },
    /// Write a buffer after the user accepted the "FASTA drops features" warning.
    SaveDocumentConfirmed {
        view: ViewId,
        path: PathBuf,
    },
    /// Open the Save-As file dialog for `view` (GUI-only). On pick, enqueues
    /// `SaveDocument`.
    OpenSaveAs {
        view: Option<ViewId>,
    },
    /// The Save menu item and Ctrl+S: the `save` verb, except that a GenBank or FASTA document
    /// asks where to save it in SeqForge's own format (`.sfdna` / `.sfpro`) instead of
    /// writing the old file back.
    SaveActive,
    /// Materialize one digest fragment as its own buffer — the **opt-in
    /// single-fragment export** seam (ROADMAP decision 25; the only per-fragment
    /// `new_buffer_annotated` call). `source_view` is the Fragments view; `index`
    /// is the fragment's position in the digest result.
    ExportFragment {
        source_view: ViewId,
        index: usize,
    },

    // ── Assembly workbench (A1) ──────────────────────────────────────
    /// Open a new empty assembly-recipe workbench tab (2 bins).
    NewRecipe,
    /// Close a recipe tab and drop its document.
    CloseRecipe {
        id: seqforge_core::RecipeId,
    },
    /// Author a recipe in place (one command, enum payload — the single mutation
    /// path without a per-field command explosion).
    EditRecipe {
        id: seqforge_core::RecipeId,
        op: assembly::RecipeOp,
    },
    /// Run a recipe → materialize its product(s) as buffers.
    RunRecipe {
        id: seqforge_core::RecipeId,
    },
    /// Serialize a recipe to a `.json` path.
    /// When `force` is false, dirty path-backed sources open a confirm modal.
    SaveRecipe {
        id: seqforge_core::RecipeId,
        path: PathBuf,
        force: bool,
    },
    /// Persist dirty recipe sources to disk, then export the recipe (`force`).
    SaveRecipeSavingBuffersFirst {
        id: seqforge_core::RecipeId,
        path: PathBuf,
        dirty_buffers: Vec<seqforge_core::BufferId>,
    },
    /// Replace this tab's recipe from a `.json` path (interchange / agent stage).
    LoadRecipe {
        id: seqforge_core::RecipeId,
        path: PathBuf,
    },
    /// Open a file dialog to add a file-at-rest source to a bin.
    PromptAddSourceFile {
        recipe: seqforge_core::RecipeId,
        bin: usize,
    },
    /// Open a save dialog for a recipe.
    PromptSaveRecipe {
        id: seqforge_core::RecipeId,
    },
    /// Open a pick dialog to load a recipe.json into this assembly tab.
    PromptLoadRecipe {
        id: seqforge_core::RecipeId,
    },
    /// Open a directory picker, then Run writing every product into it.
    PromptRunToDir {
        id: seqforge_core::RecipeId,
    },
    /// Run a recipe → product buffers **and** GenBank files under `dir`.
    RunRecipeToDir {
        id: seqforge_core::RecipeId,
        dir: PathBuf,
    },
    /// Session-only combo checkbox set for Run subset (not part of recipe IR).
    SetRecipeComboSelection {
        id: seqforge_core::RecipeId,
        selected: std::collections::HashSet<usize>,
    },
    /// Session-only fidelity dataset for combo preview (not part of recipe IR).
    SetRecipeFidelity {
        id: seqforge_core::RecipeId,
        dataset: Option<seqforge_bio::FidelityDataset>,
    },

    // ── Config ───────────────────────────────────────────────────────
    /// Re-read settings / theme / keybindings from disk.
    ReloadConfig,
    /// Open the Settings dialog (Edit → Settings…).
    OpenSettings,
    /// Open the Common Features dialog (Features → Common Features…).
    OpenCommonFeatures,
    /// Open the Feature Kinds dialog (Features → Edit Feature Kinds…).
    OpenFeatureKinds,
    /// Open the Remove Restriction Sites dialog (Tools → Remove Restriction
    /// Sites…).
    OpenSiteClean,
    /// Save the Settings dialog's pending settings + theme overrides, then
    /// reload the live config from disk.
    ApplySettings(Box<crate::settings_dialog::SettingsApply>),
    /// Seed `keybindings.toml` if missing and open it in the user's editor.
    OpenKeybindingsFile,
    /// A settings dialog's **Open CSV** button: open the table's file in the user's editor,
    /// writing it first from the table as it is now when there is none. (A file launch, like
    /// `OpenKeybindingsFile`; the verbs that read and write the same tables are `fc-mutations`,
    /// `liability-rules`, `constant-references`, `common-features`, `common-primers`, `feature-kinds`.)
    OpenCsv(seqforge_session::config_csv::ConfigCsv),
    /// Open the config directory in the platform file manager.
    OpenConfigDir,

    // ── In-canvas staging (menu → arm a previewed edit) ──────────────
    /// Arm a staged, destructive edit on the active view's canvas instead of
    /// applying it immediately, so a menu Cut/Delete/Paste previews exactly
    /// like the in-canvas keystroke would (ROADMAP decision 10, revised: all
    /// interactive GUI surfaces stage; only CLI/terminal/agent post directly).
    /// The applier also focuses the view so the stage survives and `Enter`
    /// commits it — at which point it rides the *same* commit path the keyboard
    /// uses (`PendingEdit::to_request` → `ViewerRequest`).
    StageEdit(StagedEdit),

    // ── Pass-through ─────────────────────────────────────────────────
    Viewer(ViewerRequest),
}

/// What the Edit menu does on a peptide tab: see [`AppCommand::PeptideEdit`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PeptideEditOp {
    SelectAll,
    Copy,
    Cut,
    Paste,
    Delete,
}

/// A destructive edit armed for preview from the menu — the operand-bearing
/// mirror of the in-canvas `PendingEdit` (Cut/Delete need a range, Paste a
/// position). GUI-only: it never crosses the socket/CLI wire (those post the
/// `ViewerRequest` directly and immediately).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StagedEdit {
    Cut { start: usize, end: usize },
    Delete { start: usize, end: usize },
    Paste { pos: usize, end: usize },
}

/// Predicate: is this command currently runnable?
pub fn is_enabled(cmd: &AppCommand, state: &AppState) -> bool {
    use AppCommand::*;
    // Restriction sites, primers, translation of a reading frame and the strand
    // operations are nucleotide things: a protein document has none of them.
    if nucleotide_only_command(cmd) && active_is_protein(state) {
        return false;
    }
    // The two directions between DNA and protein each need the matching document.
    match cmd {
        OpenTranslateToProtein => {
            return state.workspace.active_view().is_some() && !active_is_protein(state);
        }
        // Reformat works on the open protein; the settings dialogs edit app-wide tables and need
        // no document.
        OpenReformat | OpenCdrGraft => return active_is_protein(state),
        _ => {}
    }
    // A peptide tab in front: Go to picks a residue, Find (sequence-only) is off, and the
    // Edit-menu operations act on the peptide.
    if let Some(id) = peptide::focused_peptide(state) {
        match cmd {
            OpenGoTo | SubmitGoTo { .. } => return state.peptides.has_residues(id),
            OpenFind | SubmitFind { .. } => return false,
            PeptideEdit(op) => {
                return match op {
                    PeptideEditOp::SelectAll | PeptideEditOp::Copy => state.peptides.has_residues(id),
                    PeptideEditOp::Cut | PeptideEditOp::Delete => state.peptides.has_selection(id),
                    PeptideEditOp::Paste => true,
                };
            }
            RevertBuffer { .. } | OpenRevertConfirm { .. } => return state.peptides.get(id).is_some_and(|d| d.path.is_some()),
            _ => {}
        }
    }
    match cmd {
        OpenFind
        | OpenGoTo
        | OpenEnzymes
        | OpenReformat
        | OpenCdrGraft
        | OpenBlast
        | SubmitFind { .. }
        | SubmitGoTo { .. }
        | SubmitEnzymes { .. }
        | AddEnzymes { .. }
        | RemoveEnzyme { .. }
        | SetMethylation { .. } => state.workspace.active_view().is_some(),
        // Only on a peptide tab (handled above).
        PeptideEdit(_) => false,
        CloseDoc => {
            state.workspace.active_view().is_some()
                || peptide::focused_peptide(state).is_some()
                || layout::front_tab_close(state).is_some()
        }
        NextTab | PrevTab => count_view_tabs(state) >= 2,
        CloseTab { .. } | CloseTabs { .. } | Quit | OpenLibraryGenerator => true,
        // Revert only makes sense for a file-backed buffer.
        RevertBuffer { .. } | OpenRevertConfirm { .. } => active_has_source_path(state),
        // Editor write-ops carry their own enablement so menus / keymap gray
        // correctly (Phase 12f). Read-scoped variants and the position-explicit
        // ops just need an open view.
        Viewer(req) => match req {
            // A peptide's tab has its own history.
            ViewerRequest::Undo { .. } | ViewerRequest::Redo { .. } if peptide::focused_peptide(state).is_some() => {
                let id = peptide::focused_peptide(state).expect("a peptide");
                match req {
                    ViewerRequest::Undo { .. } => state.peptides.can_undo(id),
                    _ => state.peptides.can_redo(id),
                }
            }
            ViewerRequest::Undo { .. } => active_can_undo(state),
            ViewerRequest::Redo { .. } => active_can_redo(state),
            ViewerRequest::Cut { .. }
            | ViewerRequest::Delete { .. }
            | ViewerRequest::ReverseComplement { .. } => has_range_selection(state),
            ViewerRequest::Copy { .. } => has_copy_operand(state),
            ViewerRequest::Paste { .. } => {
                !state.clipboard.is_empty() && state.workspace.active_view().is_some()
            }
            ViewerRequest::Save { .. } => active_dirty(state),
            ViewerRequest::Open { .. } => true,
            // Workspace-scoped queries — valid regardless of the active view.
            ViewerRequest::Buffers | ViewerRequest::Focus { .. } | ViewerRequest::Panels { .. } | ViewerRequest::Reveal { .. } | ViewerRequest::Files { .. } | ViewerRequest::ExportFiles { .. } => {
                true
            }
            // SaveAs, GoTo/Find/Enzymes, Insert/Replace/feature ops, Close.
            _ => state.workspace.active_view().is_some(),
        },
        // Mirror the immediate-op gating: Cut/Delete need a range, Paste a
        // non-empty clipboard (commit lowers to the same ViewerRequest).
        StageEdit(StagedEdit::Cut { .. }) | StageEdit(StagedEdit::Delete { .. }) => {
            has_range_selection(state)
        }
        StageEdit(StagedEdit::Paste { .. }) => {
            !state.clipboard.is_empty() && state.workspace.active_view().is_some()
        }
        Select(_) | MoveCaret(_) => true,
        SelectAll | InvertSelection => has_selectable_text(state),
        Deselect => state.workspace.active_view().is_some(),
        // New Feature (create form from the menu) needs a range selection;
        // an edit form is opened with a concrete feature so it's always valid.
        OpenFeatureForm { id, .. } => id.is_some() || has_range_selection(state),
        ToggleOrfs
        | OpenPrimerDialog(_)
        | OpenBulkDelete(_)
        | OpenDesignPrimers
        | OpenDigestDialog
        | DigestShown
        | DigestWithList { .. } => state.workspace.active_view().is_some(),
        DigestSelected => state
            .workspace
            .active_view()
            .is_some_and(|v| !v.selection.selected_cut_sites().is_empty()),
        OpenTranslation { .. }
        | SetTranslationDisplay(_)
        | ToggleFeatureTranslation(_)
        | SetPrimerDisplay(_)
        | SetFeatureVisibility(_) => state.workspace.active_view().is_some(),
        CopyAminoAcids { .. } => has_range_selection(state),
        CopySelectionAminoAcids | CopySelectionBottomStrand => has_range_selection(state),
        NewFeatureFromSelection => has_range_selection(state),
        SubmitFeatureForm { .. } | OpenRenameFeature { .. } | SubmitRenameFeature { .. } => {
            state.workspace.active_view().is_some()
        }
        RevealPrimer { .. }
        | RevealFeature { .. }
        | RevealCutSite { .. }
        | ExtendCutSelection { .. } => state.workspace.active_view().is_some(),
        PromotePrimerPair { .. } => state.workspace.active_view().is_some(),
        EditFeatureInInspector { .. } | EditPrimerInInspector { .. } => {
            state.workspace.active_view().is_some()
        }
        // Save As also acts on the peptide or alignment tab in front, with no sequence open.
        OpenSaveAs { view: None } => {
            state.workspace.active_view().is_some() || peptide::focused_peptide(state).is_some() || focused_alignment(state).is_some()
        }
        SaveDocument { .. } | SaveDocumentConfirmed { .. } | OpenSaveAs { .. } => {
            state.workspace.active_view().is_some()
        }
        SaveActive => active_dirty(state),
        ExportFragment { .. } => true,
        NewRecipe
        | CloseRecipe { .. }
        | EditRecipe { .. }
        | RunRecipe { .. }
        | SaveRecipe { .. }
        | SaveRecipeSavingBuffersFirst { .. }
        | LoadRecipe { .. }
        | PromptAddSourceFile { .. }
        | PromptSaveRecipe { .. }
        | PromptLoadRecipe { .. }
        | PromptRunToDir { .. }
        | RunRecipeToDir { .. }
        | SetRecipeComboSelection { .. }
        | SetRecipeFidelity { .. } => true,
        PromptOpenFile
        | OpenFile(_)
        | ClearRecent
        | DismissOverlay
        | DismissCliStatus
        | ConfirmUnpackFasta { .. }
        | FocusPane(_)
        | FocusPaneByIndex(_)
        | ResetLayout
        | ToggleInspector
        | ToggleRightPane
        | ToggleFiles
        | ToggleMinimap
        | ToggleTerminal
        | InstallCli
        | ReloadConfig
        | OpenSettings
        | OpenAssemblyWizard
        | OpenSettingsPage(_)
        | OpenFileLook(_)
        | SetFileLook { .. }
        | OpenLiabilitySettings
        | OpenMotifSettings
        | OpenRegionSettings
        | OpenMutationSettings
        | OpenNewDocument
        | NewPeptide { .. }
        | OpenPeptideLibrary
        | OpenBenchling
        | OpenUniprot
        | OpenNcbi
        | ShowBlast(_)
        | CloseBlast { .. }
        | CloseGuarded(_)
        | OpenFetched(_)
        | OpenCommonFeatures
        | OpenCommonPrimers
        | OpenAlign
        | OpenReverseTranslate
        | OpenTranslateToProtein
        | OpenOrfOptions
        | ShowAlignment { .. }
        | OpenEnzymeSets
        | OpenFeatureKinds
        | OpenSiteClean
        | ApplySettings(_)
        | OpenKeybindingsFile
        | OpenCsv(_)
        | OpenConfigDir => true,
        PromptSaveAlignment { id, .. } => state.workspace.alignments.contains_key(id),
        PeptideFromSelection => active_is_protein(state),
        SavePeptideTo { id, .. } => state.peptides.contains(*id),
        ShowView(v) => state.workspace.view(*v).is_some(),
        ShowPeptide(id) => state.peptides.contains(*id),
        PromptSavePeptides | SavePeptidesTo { .. } => !state.peptides.ids().is_empty(),
    }
}

// ── Shared helpers (used by submodules) ──────────────────────────────────────

/// The enzymes the selection stands on, each once: the selected cut site's, or the
/// two of a cut-to-cut fragment (empty when no cut site is selected).
fn selected_enzymes(state: &AppState) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    if let Some(v) = state.workspace.active_view() {
        for k in v.selection.selected_cut_sites() {
            if !out.contains(&k.enzyme) {
                out.push(k.enzyme.clone());
            }
        }
    }
    out
}

/// The enzymes now shown on the active view (empty with no document).
fn active_enzymes(state: &AppState) -> Vec<String> {
    state
        .workspace
        .active_view()
        .map(|v| v.active_enzymes.clone())
        .unwrap_or_default()
}

/// The bases under the active view's range selection (for "Use selection" in the
/// Common Features dialog), or `None` for a caret / no document / a huge range.
fn selected_bases(state: &AppState) -> Option<String> {
    let v = state.workspace.active_view()?;
    let sel = v.selection.text_range().filter(|s| !s.is_cursor())?;
    let (a, b) = sel.ordered();
    let buf = state.workspace.buffers.get(v.buffer_id)?;
    let buf = buf.read().ok()?;
    let end = b.min(buf.text.len());
    (a < end && end - a <= 100_000)
        .then(|| String::from_utf8_lossy(&buf.text[a..end]).to_ascii_uppercase())
}

/// How many document tabs (sequences, alignments, peptides) Next/Previous Tab can cycle through.
pub(super) fn count_view_tabs(state: &AppState) -> usize {
    layout::cycle_tab_order(state).len()
}

/// Walk every view tab in the dock in traversal order.
pub(super) fn view_tab_order(state: &AppState) -> Vec<ViewId> {
    let mut out = Vec::new();
    for surface in state.dock_state.iter_surfaces() {
        for node in surface.iter_nodes() {
            if let Some(tabs) = node.tabs() {
                for t in tabs {
                    if let crate::tabs::Tab::View(vid) = t {
                        out.push(*vid);
                    }
                }
            }
        }
    }
    out
}

/// The active view's **text range** (the editable range/cursor), if any. Object
/// selections (feature/cut-site) surface their derived range; a selected primer
/// is object-only and yields `None`. Drives Cut/Copy/Delete gating + diff events.
pub(super) fn active_selection(state: &AppState) -> Option<Selection> {
    state
        .workspace
        .active_view()
        .and_then(|v| v.selection.text_range())
}

// ── Editor-op enablement predicates (Phase 12f) ──────────────────────────────--

/// True when the active view holds a non-empty range selection (not a bare
/// cursor) — gates Cut/Copy/Delete/Reverse-Complement.
/// True when the active view has a non-empty sequence to select.
pub(super) fn has_selectable_text(state: &AppState) -> bool {
    state
        .workspace
        .active_buffer()
        .and_then(|b| b.read().ok().map(|b| !b.text.is_empty()))
        .unwrap_or(false)
}

pub(super) fn has_range_selection(state: &AppState) -> bool {
    active_selection(state).is_some_and(|s| !s.is_cursor())
}

/// True when Copy has an operand: a range selection **or** a selected primer
/// (keyboard ⌘C already copies the oligo; menu Copy must match).
pub(super) fn has_copy_operand(state: &AppState) -> bool {
    has_range_selection(state)
        || state
            .workspace
            .active_view()
            .is_some_and(|v| v.selection.selected_primer().is_some())
}

/// `(can_undo, can_redo)` for the active buffer's history, `(false, false)` if
/// no view or no history yet. Reads through the buffer store with a shared
/// borrow (no write lock needed).
fn active_history_flags(state: &AppState) -> (bool, bool) {
    state
        .workspace
        .active_view()
        .and_then(|v| state.workspace.buffers.history(v.buffer_id))
        .map_or((false, false), |h| (h.can_undo(), h.can_redo()))
}

fn active_can_undo(state: &AppState) -> bool {
    active_history_flags(state).0
}

fn active_can_redo(state: &AppState) -> bool {
    active_history_flags(state).1
}

/// The alignment whose tab is the focused one: Save and Save As act on it, not on the
/// last sequence view behind it.
pub(crate) fn focused_alignment(state: &AppState) -> Option<seqforge_core::AlignId> {
    state
        .pane_alignment
        .filter(|id| state.workspace.alignments.contains_key(id))
}

/// True when the active buffer has unsaved changes — gates Save.
fn active_dirty(state: &AppState) -> bool {
    if let Some(id) = peptide::focused_peptide(state) {
        return state.peptides.get(id).is_some_and(|d| d.dirty);
    }
    if let Some(id) = focused_alignment(state) {
        return state.workspace.alignment(id).is_some_and(|a| a.dirty);
    }
    state
        .workspace
        .active_view()
        .and_then(|v| state.workspace.buffers.get(v.buffer_id))
        .and_then(|arc| arc.read().ok().map(|b| b.dirty))
        .unwrap_or(false)
}

/// Whether the active document is a protein.
pub(crate) fn active_is_protein(state: &AppState) -> bool {
    state
        .workspace
        .active_view()
        .and_then(|v| state.workspace.buffers.get(v.buffer_id))
        .and_then(|arc| arc.read().ok().map(|b| b.molecule.is_protein()))
        .unwrap_or(false)
}

/// The commands that only mean something for nucleotides.
fn nucleotide_only_command(cmd: &AppCommand) -> bool {
    use AppCommand::*;
    match cmd {
        Viewer(req) => seqforge_session::execute::nucleotide_only(req).is_some(),
        OpenEnzymes
        | SubmitEnzymes { .. }
        | AddEnzymes { .. }
        | RemoveEnzyme { .. }
        | SetMethylation { .. }
        | ToggleOrfs
        | OpenOrfOptions
        | OpenPrimerDialog(_)
        | OpenBulkDelete(crate::inspector::BulkKind::Primers)
        | OpenDesignPrimers
        | OpenDigestDialog
        | DigestSelected
        | DigestShown
        | DigestWithList { .. }
        | ExtendCutSelection { .. }
        | SetTranslationDisplay(_)
        | SetPrimerDisplay(_)
        | ToggleFeatureTranslation(_)
        | OpenTranslation { .. }
        | OpenSiteClean
        | CopySelectionAminoAcids
        | CopySelectionBottomStrand
        | OpenTranslateToProtein => true,
        _ => false,
    }
}

fn active_has_source_path(state: &AppState) -> bool {
    state
        .workspace
        .active_view()
        .and_then(|v| state.workspace.buffers.get(v.buffer_id))
        .and_then(|arc| arc.read().ok().map(|b| b.source_path.is_some()))
        .unwrap_or(false)
}

pub(super) fn emit_selection_diff(state: &AppState, before: Option<Selection>) {
    let after = active_selection(state);
    if after != before {
        state
            .events
            .emit(AppEvent::SelectionChanged { selection: after });
    }
}

/// Snapshot focus on empty → non-empty overlay transitions. Call
/// *before* pushing any overlay. Idempotent within a single non-empty
/// run.
pub(super) fn snapshot_focus_for_overlay(state: &mut AppState) {
    if state.overlays.is_empty() {
        state.focus_before_overlay = Some(state.focus.scope);
    }
}

/// Restore focus on non-empty → empty overlay transitions. Call
/// *after* popping. Only restores when the stack is now empty.
pub(super) fn restore_focus_after_overlay(state: &mut AppState) {
    if !state.overlays.is_empty() {
        return;
    }
    if let Some(scope) = state.focus_before_overlay.take() {
        if state.focus.scope != scope {
            if let FocusScope::View(vid) = scope {
                state.workspace.focus_view(vid);
            }
            state.focus.set_scope(scope);
            state.events.emit(AppEvent::FocusChanged(scope));
        }
    }
}

/// Run a view-scoped request through [`seqforge_session::execute`] and return
/// only the response (no new views to dock). Used by overlay submitters
/// (Find / GoTo / Enzymes) that already own presentation.
pub(super) fn dispatch_active<B: BioOps>(
    state: &mut AppState,
    bio: &B,
    req: ViewerRequest,
) -> Result<ViewerResponse, DispatchError> {
    let Executed {
        response, opened, ..
    } = {
        let (ws, mut host) = state.session();
        seqforge_session::execute(ws, &mut host, bio, req)?
    };
    debug_assert!(
        opened.is_empty(),
        "dispatch_active is for read/nav verbs that do not open views; got {opened:?}"
    );
    Ok(response)
}

/// Give each newly opened view its tab and announce the document.
fn place_opened(state: &mut AppState, opened: &[seqforge_core::ViewId]) {
    for &vid in opened {
        layout::place_view_tab(state, vid);
        let is_document = state
            .workspace
            .view(vid)
            .is_some_and(|v| matches!(v.kind, seqforge_core::ViewKind::TextView));
        if is_document {
            if let Some((name, len)) = state.workspace.view(vid).and_then(|v| {
                state.workspace.buffers.get(v.buffer_id).and_then(|arc| {
                    arc.read()
                        .ok()
                        .map(|b| (seqforge_session::display_name(&b), b.len()))
                })
            }) {
                state.events.emit(AppEvent::DocOpened { name, len });
            }
        }
    }
}

/// Bring the first of the opened views to the front and focus it.
fn activate_opened(state: &mut AppState, first: Option<seqforge_core::ViewId>) {
    if let Some(vid) = first {
        layout::ensure_welcome_invariant(state);
        layout::dock_activate_view(state, vid);
        state.focus.set_scope(FocusScope::View(vid));
    }
}

/// Dock views a command opened outside the session's own `opened` list (a fetched sequence).
fn present_opened(state: &mut AppState, opened: &[seqforge_core::ViewId]) {
    place_opened(state, opened);
    activate_opened(state, opened.first().copied());
}

/// Run a document verb through [`seqforge_session::execute`], then dock any
/// views it created. Shell lifecycle verbs (open/close/buffers/focus/save) are
/// handled above this and never reach here.
pub(super) fn execute_and_present<B: BioOps>(
    state: &mut AppState,
    bio: &B,
    req: ViewerRequest,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let sel_before = active_selection(state);
    let Executed {
        response,
        opened,
        opened_alignments,
    } = {
        let (ws, mut host) = state.session();
        seqforge_session::execute(ws, &mut host, bio, req)?
    };

    place_opened(state, &opened);
    for &id in &opened_alignments {
        layout::show_alignment_tab(state, id);
    }
    layout::prune_alignment_tabs(state);
    activate_opened(state, opened.first().copied());

    if let ViewerResponse::SearchResults { count, .. } = &response {
        state
            .events
            .emit(AppEvent::SearchCompleted { hits: *count });
    }
    // A built graft: say what it is grafted onto and what is left to decide.
    if let ViewerResponse::CdrGrafted { built: true, v_gene, vernier, .. } = &response {
        let open_questions = vernier.iter().filter(|v| v.back_mutation.is_some() && !v.applied).count();
        state.toasts.success(format!(
            "Grafted onto {v_gene}; {open_questions} Vernier back-mutation{} left to consider (they are noted on the features)",
            if open_questions == 1 { "" } else { "s" }
        ));
    }
    // A built assembly: say what it made.
    if let ViewerResponse::AssemblyDesigned { built: true, product: Some(p), primers, .. } = &response {
        state.toasts.success(format!(
            "Built {} ({} bp){}",
            p.name,
            p.length,
            if primers.is_empty() { String::new() } else { format!("; {} primers added to their documents", primers.len()) }
        ));
    }
    // Aligned sequencing reads: say what went where, and what could not be used.
    if let ViewerResponse::TraceAligned { alignments, unaligned } = &response {
        let reads: usize = alignments.iter().map(|a| a.reads.len()).sum();
        let mism: usize = alignments.iter().flat_map(|a| &a.reads).map(|r| r.mismatches).sum();
        state.toasts.success(format!(
            "Aligned {reads} read{} to {} reference{}; {mism} mismatch{}",
            if reads == 1 { "" } else { "s" },
            alignments.len(),
            if alignments.len() == 1 { "" } else { "s" },
            if mism == 1 { "" } else { "es" },
        ));
        if !unaligned.is_empty() {
            let first = &unaligned[0];
            let name = std::path::Path::new(&first.file)
                .file_name()
                .map_or_else(|| first.file.clone(), |n| n.to_string_lossy().into_owned());
            state.toasts.error(format!(
                "{} read{} not aligned: {name}: {}",
                unaligned.len(),
                if unaligned.len() == 1 { "" } else { "s" },
                first.why
            ));
        }
    }
    // A reverse translation that optimized or ran as a batch says how it went: a toast for
    // one protein, a table for several.
    if let ViewerResponse::ReverseTranslated { scope, documents } = &response {
        match documents.as_slice() {
            [one] => {
                state.toasts.success(crate::protein_dialogs::summary_line(one));
            }
            many => {
                state.reverse_report = Some(crate::protein_dialogs::ReverseReport::new(
                    scope.clone(),
                    many.to_vec(),
                ));
            }
        }
    }
    emit_selection_diff(state, sel_before);
    Ok(Some(response))
}

/// Keep the center dock in step with what is open (see [`layout::reconcile_dock`]).
pub(crate) fn reconcile_dock(state: &mut AppState) {
    layout::reconcile_dock(state);
}

/// Seed `path` from `template` if it doesn't exist, then launch it in
/// the user's editor. Errors surface as toasts; the command never
/// fails (returns `Ok(None)` either way).
fn open_config_file(
    state: &mut AppState,
    path: std::path::PathBuf,
    template: &str,
) -> Result<Option<ViewerResponse>, DispatchError> {
    if let Err(e) = crate::config::ensure_file_exists(&path, template) {
        state.toasts.error(format!("seed config: {e}"));
        return Ok(None);
    }
    if let Err(e) = crate::config::open_in_editor(&path) {
        state.toasts.error(format!("open config: {e}"));
    }
    Ok(None)
}

// ── Public dispatcher ────────────────────────────────────────────────────────

/// Reject a `path` target before dispatch.
///
/// `--in` means *headless*: it resolves in the calling process against a
/// workspace that lives for one request, and any view state the verb sets is
/// scoped to that request. That is the rule the CLI already implements —
/// `DocSource::of` routes every path-targeted request to `run_on_file` and
/// never forwards it — so a `path` arriving here came from a hand-written
/// JSON-RPC payload and is a category error: it asks the session to act on a
/// document the session does not have.
///
/// Resolving it *into* the session was worse than refusing it. The previous
/// implementation called `Workspace::open_path`, which dedupes the buffer but
/// calls `add_view` unconditionally, so every such request minted a `View` that
/// no dock tab ever referenced — never rendered, never cached, never closed —
/// and stole `active_view` until the dock-focus mirror reverted it a frame
/// later. Refusing the target removes that path rather than teaching it to
/// place tabs, and keeps the invariant exact: the session only ever sees
/// `Active` or `View`.
///
/// To act on a file in the session, `open` it first, then target the view.
fn reject_path_target(cmd: &mut AppCommand) -> Result<(), DispatchError> {
    let AppCommand::Viewer(req) = cmd else {
        return Ok(());
    };
    let Some(target) = req.target_mut() else {
        return Ok(());
    };
    // `kind()` also rejects an ambiguous target (both `--view` and `--in`) here
    // rather than downstream, where silently preferring one would be a wrong
    // answer.
    match target.kind()? {
        seqforge_core::TargetKind::Active | seqforge_core::TargetKind::View(_) => Ok(()),
        seqforge_core::TargetKind::Path(_) => Err(DispatchError::InvalidInput(
            "a file target (`--in`) runs locally and cannot address this session; \
             use `--view`, or `open` the file first"
                .to_string(),
        )),
    }
}

pub fn apply<B: BioOps>(
    cmd: AppCommand,
    state: &mut AppState,
    bio: &B,
) -> Result<Option<ViewerResponse>, DispatchError> {
    // A `Path` target cannot address this session — refuse it once, before
    // dispatch, so every arm below reads `target.view` and cannot be handed a
    // document the workspace does not own (ROADMAP decision 27).
    let mut cmd = cmd;
    reject_path_target(&mut cmd)?;

    use AppCommand::*;
    match cmd {
        // ── File / document ─────────────────────────────────────────
        PromptOpenFile => file::apply_prompt_open(state),
        OpenFile(path) => file::apply_open_file(state, bio, path),
        ClearRecent => file::apply_clear_recent(state),
        CloseDoc => match layout::front_tab_close(state) {
            // An alignment, workbench or BLAST tab in front closes itself, not the sequence behind it.
            Some(close) => apply(close, state, bio),
            None => file::apply_close_doc(state),
        },
        Quit => file::apply_quit(state),
        OpenRevertConfirm { view } => file::apply_open_revert_confirm(state, view),
        RevertBuffer { view } => file::apply_revert(state, bio, view),

        // ── Tabs ────────────────────────────────────────────────────
        CloseTab { view } => file::apply_close_view(state, view),
        CloseTabs { keep } => {
            let (clean, dirty) = layout::tabs_to_close(state, keep.as_ref());
            for c in clean {
                apply(c, state, bio)?;
            }
            if let Some(first) = dirty.first() {
                apply(first.clone(), state, bio)?;
            }
            if dirty.len() > 1 {
                state.toasts.info(format!(
                    "{} more tabs have unsaved changes and were left open",
                    dirty.len() - 1
                ));
            }
            Ok(None)
        }
        NextTab => layout::apply_cycle_tab(state, 1),
        PrevTab => layout::apply_cycle_tab(state, -1),

        // ── Overlays ────────────────────────────────────────────────
        OpenFind => nav::apply_open_find(state),
        OpenGoTo => nav::apply_open_goto(state),
        OpenEnzymes => nav::apply_open_enzymes(state),
        OpenSettingsPage(page) => {
            state.settings_dialog =
                Some(crate::settings_dialog::SettingsDialog::new(&state.config).at_page(page));
            Ok(None)
        }
        OpenMutationSettings => {
            state.fc_mutations_dialog = Some(crate::fc_mutations_dialog::FcMutationsDialog::new());
            Ok(None)
        }
        OpenReformat => {
            let doc = state.workspace.active_view().map(|v| (v.id, v.buffer_id)).and_then(|(vid, bid)| {
                let buf = state.workspace.buffers.get(bid)?;
                let b = buf.read().ok()?;
                Some((vid, seqforge_session::display_name(&b), b.text.clone()))
            });
            if let Some((vid, name, text)) = doc {
                state.reformat_dialog = Some(crate::reformat_dialog::ReformatDialog::new(vid, name, text));
            }
            Ok(None)
        }
        OpenLiabilitySettings => {
            state.liability_dialog = Some(crate::liability_dialog::LiabilityDialog::new(&state.config.settings.protein.liabilities));
            Ok(None)
        }
        OpenRegionSettings => {
            state.region_dialog = Some(crate::region_dialog::RegionDialog::new());
            Ok(None)
        }
        OpenMotifSettings => {
            state.motif_dialog = Some(crate::motif_dialog::MotifDialog::new(&state.config.settings.protein.motifs));
            Ok(None)
        }
        DismissOverlay => nav::apply_dismiss_overlay(state),
        SubmitFind {
            pattern,
            mismatches,
        } => nav::apply_submit_find(state, bio, pattern, mismatches),
        SubmitGoTo { position } => nav::apply_submit_goto(state, bio, position),
        SubmitEnzymes { query } => {
            nav::apply_enzyme_op(state, bio, query, seqforge_core::EnzymeOp::Set)
        }
        AddEnzymes { query } => {
            nav::apply_enzyme_op(state, bio, query, seqforge_core::EnzymeOp::Add)
        }
        RemoveEnzyme { name } => {
            nav::apply_enzyme_op(state, bio, name, seqforge_core::EnzymeOp::Remove)
        }
        SetMethylation { dam, dcm, cpg } => nav::apply_set_methylation(state, bio, dam, dcm, cpg),
        DismissCliStatus => file::apply_dismiss_cli_status(state),
        ConfirmUnpackFasta {
            source,
            location,
            folder,
        } => file::apply_confirm_unpack_fasta(state, bio, source, location, folder),

        // ── Focus / layout ──────────────────────────────────────────
        FocusPane(scope) => layout::apply_focus_pane(state, scope),
        FocusPaneByIndex(n) => layout::apply_focus_pane_by_index(state, n),
        ResetLayout => layout::apply_reset_layout(state),
        ToggleInspector => layout::apply_toggle_inspector(state),
        ToggleRightPane => layout::apply_toggle_right_pane(state),
        ToggleFiles => layout::apply_toggle_files(state),
        ToggleMinimap => layout::apply_toggle_minimap(state),
        ToggleTerminal => layout::apply_toggle_terminal(state),

        // ── Selection ───────────────────────────────────────────────
        Select(sel) => nav::apply_select(state, sel),
        SelectAll => nav::apply_select_all(state, bio),
        InvertSelection => nav::apply_invert_selection(state, bio),
        Deselect => nav::apply_deselect(state, bio),
        MoveCaret(sel) => nav::apply_move_caret(state, sel),
        RevealPrimer { id } => nav::apply_reveal_primer(state, id),
        PromotePrimerPair { id } => nav::apply_promote_primer_pair(state, id),
        RevealFeature { id } => nav::apply_reveal_feature(state, id),
        RevealCutSite { key, start, end } => nav::apply_reveal_cut_site(state, key, start, end),
        EditFeatureInInspector { id, arm_delete } => {
            nav::apply_edit_feature_in_inspector(state, id, arm_delete)
        }
        EditPrimerInInspector { id, arm_delete } => {
            nav::apply_edit_primer_in_inspector(state, id, arm_delete)
        }

        // ── Feature editing (Phase 14) ──────────────────────────────
        OpenFeatureForm {
            id,
            label,
            kind,
            strand,
            start,
            end,
        } => nav::apply_open_feature_form(state, id, label, kind, strand, start, end),
        NewFeatureFromSelection => nav::apply_new_feature_from_selection(state),
        SubmitFeatureForm {
            id,
            label,
            kind,
            strand,
            start,
            end,
            color,
            note,
        } => edit::apply_submit_feature_form(state, id, label, kind, strand, start, end, color, note),
        OpenRenameFeature { id, label } => nav::apply_open_rename_feature(state, id, label),
        SubmitRenameFeature { id, label } => edit::apply_submit_rename_feature(state, id, label),
        SetTranslationDisplay(display) => {
            if let Some(vid) = state.workspace.active_view {
                state.seq_views.get_or_default(vid).translation = display;
            }
            Ok(None)
        }
        SetPrimerDisplay(display) => {
            if let Some(vid) = state.workspace.active_view {
                state.seq_views.get_or_default(vid).primer_display = display;
            }
            Ok(None)
        }
        SetFeatureVisibility(visibility) => {
            if let Some(vid) = state.workspace.active_view {
                state.seq_views.get_or_default(vid).feature_visibility = visibility;
            }
            Ok(None)
        }
        ToggleFeatureTranslation(id) => {
            if let Some(vid) = state.workspace.active_view {
                let sv = state.seq_views.get_or_default(vid);
                if !sv.translation.features.remove(&id) {
                    sv.translation.features.insert(id);
                }
            }
            Ok(None)
        }
        OpenTranslation {
            title,
            start,
            end,
            strand,
            frame,
        } => nav::apply_open_translation(state, title, start, end, strand, frame),
        CopyAminoAcids { start, end } => edit::apply_copy_amino_acids(state, start, end),

        // ── In-canvas staging (menu) ────────────────────────────────
        StageEdit(edit) => stage::apply_stage_edit(state, edit),

        // ── Tools ───────────────────────────────────────────────────
        InstallCli => file::apply_install_cli(state),

        // ── Editor save side-effects ────────────────────────────────
        SaveDocument { view, path } => file::apply_save_document(state, view, path),
        SaveDocumentConfirmed { view, path } => file::apply_save_confirmed(state, view, path),
        ExportFragment { source_view, index } => {
            file::apply_export_fragment(state, source_view, index)
        }

        // ── Assembly workbench ──
        NewRecipe => assembly::apply_new_recipe(state),
        CloseRecipe { id } => assembly::apply_close_recipe(state, id),
        EditRecipe { id, op } => assembly::apply_edit_recipe(state, id, op),
        RunRecipe { id } => assembly::apply_run_recipe(state, id),
        SaveRecipe { id, path, force } => assembly::apply_save_recipe(state, id, path, force),
        SaveRecipeSavingBuffersFirst {
            id,
            path,
            dirty_buffers,
        } => assembly::apply_save_recipe_saving_buffers_first(state, id, path, dirty_buffers),
        LoadRecipe { id, path } => assembly::apply_load_recipe(state, id, path),
        PromptAddSourceFile { recipe, bin } => {
            assembly::apply_prompt_add_source_file(state, recipe, bin)
        }
        PromptSaveRecipe { id } => assembly::apply_prompt_save_recipe(state, id),
        PromptLoadRecipe { id } => assembly::apply_prompt_load_recipe(state, id),
        PromptRunToDir { id } => assembly::apply_prompt_run_to_dir(state, id),
        RunRecipeToDir { id, dir } => assembly::apply_run_recipe_to_dir(state, id, dir),
        SetRecipeComboSelection { id, selected } => {
            assembly::apply_set_combo_selection(state, id, selected)
        }
        SetRecipeFidelity { id, dataset } => assembly::apply_set_fidelity(state, id, dataset),
        OpenSaveAs { view } => file::apply_open_save_as(state, view),
        SaveActive => file::apply_save_active(state),

        // ── Config ──────────────────────────────────────────────────
        ReloadConfig => reload_config(state),
        ShowView(v) => layout::apply_switch_tab(state, v),
        ShowPeptide(id) => {
            if state.peptides.contains(id) {
                layout::show_peptide_tab(state, id);
            }
            Ok(None)
        }
        OpenFileLook(target) => crate::file_look::open_dialog(state, target).map(|()| None),
        SetFileLook { target, look } => crate::file_look::apply(state, target, look),
        OpenSettings => {
            state.settings_dialog =
                Some(crate::settings_dialog::SettingsDialog::new(&state.config));
            Ok(None)
        }
        OpenSiteClean => {
            state.site_clean_dialog = Some(
                crate::site_clean_dialog::SiteCleanDialog::new()
                    .with_folder(state.browser.root.clone().filter(|p| p.is_dir())),
            );
            Ok(None)
        }
        OpenFeatureKinds => {
            state.feature_kinds_dialog =
                Some(crate::feature_kinds_dialog::FeatureKindsDialog::new());
            Ok(None)
        }
        OpenCommonFeatures => {
            let selection = selected_bases(state);
            state.common_features_dialog = Some(
                crate::common_features_dialog::CommonFeaturesDialog::new(selection),
            );
            Ok(None)
        }
        OpenCommonPrimers => {
            let selection = selected_bases(state);
            state.common_primers_dialog = Some(
                crate::common_primers_dialog::CommonPrimersDialog::new(selection),
            );
            Ok(None)
        }
        ShowAlignment { id } => {
            if state.workspace.alignments.contains_key(&id) {
                layout::show_alignment_tab(state, id);
            }
            Ok(None)
        }
        PromptSaveAlignment { id, format } => file::apply_prompt_save_alignment(state, id, format),
        NewPeptide { name } => peptide::apply_new(state, name),
        PeptideFromSelection => peptide::apply_from_selection(state),
        SavePeptideTo { id, path } => peptide::save_to(state, id, path),
        PromptSavePeptides => peptide::apply_prompt_save_all(state),
        SavePeptidesTo { path } => peptide::save_all_to(state, path),
        OpenPeptideLibrary => peptide::apply_open_library(state),
        PeptideEdit(op) => peptide::apply_edit(state, op),
        OpenNewDocument => {
            state.new_doc_dialog = Some(crate::new_doc_dialog::NewDocDialog::default());
            Ok(None)
        }
        OpenBenchling => {
            state.benchling_dialog = Some(crate::benchling_dialog::BenchlingDialog::default());
            Ok(None)
        }
        OpenUniprot => {
            state.accession_dialog = Some(crate::accession_dialog::AccessionDialog::new(crate::accession_dialog::Source::Uniprot));
            Ok(None)
        }
        OpenNcbi => {
            state.accession_dialog = Some(crate::accession_dialog::AccessionDialog::new(crate::accession_dialog::Source::Ncbi));
            Ok(None)
        }
        OpenBlast => {
            let doc = state.workspace.active_view().map(|v| (v.id, v.buffer_id)).and_then(|(_, bid)| {
                let buf = state.workspace.buffers.get(bid)?;
                let b = buf.read().ok()?;
                Some((seqforge_session::display_name(&b), b.molecule, b.text.clone()))
            });
            if let Some((name, molecule, text)) = doc {
                let selection = active_selection(state).filter(|s| !s.is_cursor()).map(|s| s.ordered());
                state.blast_dialog = Some(crate::blast_dialog::BlastDialog::new(name, molecule, text, selection));
            }
            Ok(None)
        }
        ShowBlast(id) => {
            if state.blast_jobs.contains(id) {
                layout::show_blast_tab(state, id);
            }
            Ok(None)
        }
        CloseBlast { id } => {
            // Forgetting the job stops the wait; the dock drops the tab with it.
            state.blast_jobs.remove(id);
            reconcile_dock(state);
            Ok(None)
        }
        CloseGuarded(doc) => {
            if doc.is_dirty(state) {
                state.unsaved_prompt = Some((doc, false));
                Ok(None)
            } else {
                match doc {
                    UnsavedDoc::Peptide(id) => {
                        state.peptides.remove(id);
                        if state.pane_peptide == Some(id) {
                            state.pane_peptide = None;
                        }
                        reconcile_dock(state);
                        Ok(None)
                    }
                    UnsavedDoc::Alignment(id) => {
                        apply(AppCommand::Viewer(ViewerRequest::AlignClose { id: Some(id) }), state, bio)
                    }
                }
            }
        }
        OpenFetched(found) => {
            let sel_before = active_selection(state);
            let vid = seqforge_session::benchling::open(&mut state.workspace, *found);
            present_opened(state, &[vid]);
            emit_selection_diff(state, sel_before);
            Ok(Some(ViewerResponse::Ok))
        }
        CopySelectionAminoAcids => {
            let range = active_selection(state).filter(|s| !s.is_cursor()).map(|s| s.ordered());
            match range {
                Some((start, end)) => edit::apply_copy_amino_acids(state, start, end),
                None => Ok(None),
            }
        }
        CopySelectionBottomStrand => {
            let extent = state.workspace.active_view().and_then(|v| v.selection.copy_extent(true));
            if let Some((start, end)) = extent {
                state.pending_commands.push((
                    AppCommand::Viewer(ViewerRequest::Copy {
                        start,
                        end,
                        reverse: true,
                        target: seqforge_core::Target::active(),
                    }),
                    None,
                ));
            }
            Ok(None)
        }
        OpenCdrGraft => {
            let sel = active_selection(state)
                .filter(|s| !s.is_cursor())
                .map(|s| s.ordered());
            state.graft_wizard = Some(crate::graft_wizard::GraftWizard::new(sel));
            Ok(None)
        }
        OpenLibraryGenerator => {
            state.library_wizard = Some(crate::library_wizard::LibraryWizard::new());
            Ok(None)
        }
        OpenAssemblyWizard => {
            state.assembly_wizard = Some(crate::assembly_wizard::AssemblyWizard::new());
            Ok(None)
        }
        OpenDesignPrimers => {
            let sel = active_selection(state)
                .filter(|s| !s.is_cursor())
                .map(|s| s.ordered());
            state.primer_design_dialog = Some(crate::primer_design_dialog::PrimerDesignDialog::new(sel));
            Ok(None)
        }
        // Opens with or without a protein: a bulk reverse translation needs no document open,
        // so the dialog grays out what does not apply instead of refusing to open.
        OpenReverseTranslate => {
            let has_sel = active_is_protein(state) && active_selection(state).is_some_and(|s| !s.is_cursor());
            let open_proteins = state.open_documents().iter().filter(|d| d.protein).count();
            state.reverse_dialog = Some(
                crate::protein_dialogs::ReverseDialog::new(has_sel)
                    .with_documents(active_is_protein(state), open_proteins)
                    .with_folder(state.browser.root.clone().filter(|p| p.is_dir())),
            );
            Ok(None)
        }
        OpenTranslateToProtein => {
            let has_sel = active_selection(state).is_some_and(|s| !s.is_cursor());
            state.translate_dialog = Some(crate::protein_dialogs::TranslateDialog::new(has_sel));
            Ok(None)
        }
        OpenAlign => {
            // Starts on the kind of sequence being worked on.
            let protein = active_is_protein(state);
            state.align_dialog = Some(
                crate::align_dialog::AlignDialog::new(&state.config.settings.alignment).with_protein(protein),
            );
            Ok(None)
        }
        OpenOrfOptions => {
            state.orf_dialog = Some(crate::orf_dialog::OrfDialog);
            Ok(None)
        }
        OpenEnzymeSets => {
            state.enzyme_sets_dialog = Some(crate::enzyme_dialogs::EnzymeSetsDialog::new());
            Ok(None)
        }
        OpenDigestDialog => {
            let shown = active_enzymes(state);
            state.digest_dialog = Some(crate::enzyme_dialogs::DigestDialog::new(&shown));
            Ok(None)
        }
        OpenPrimerDialog(mode) => {
            state.primer_dialog = Some(crate::inspector::PrimerDialog::new(mode, &state.inspector));
            Ok(None)
        }
        OpenBulkDelete(kind) => {
            let dialog = Some(crate::inspector::BulkDeleteDialog::new(kind));
            match kind {
                crate::inspector::BulkKind::Features => state.delete_features_dialog = dialog,
                crate::inspector::BulkKind::Primers => state.delete_primers_dialog = dialog,
            }
            Ok(None)
        }
        ExtendCutSelection { to } => nav::apply_extend_cut_selection(state, to),
        ToggleOrfs => {
            let vid = state
                .workspace
                .active_view
                .ok_or(DispatchError::NoActiveView)?;
            let on = state.seq_views.get_or_default(vid).translation.show_orfs;
            apply_display(
                state,
                DisplayOpts {
                    frames: None,
                    cds: None,
                    orfs: Some(!on),
                    orf_min_aa: None,
                    orf_stop_to_stop: None,
                    orf_forward_only: None,
                    run_on: None,
                    features: None,
                    primers: None,
                    enzymes: None,
                    translations: None,
                    numbering: None,
                },
                &seqforge_core::Target::active(),
            )
        }
        DigestShown => {
            let enzymes = active_enzymes(state);
            if enzymes.is_empty() {
                state
                    .toasts
                    .warning("No enzymes are shown: choose an enzyme set first");
                return Ok(None);
            }
            apply(
                Viewer(ViewerRequest::Digest {
                    enzymes,
                    circular: false,
                    input: None,
                    target: seqforge_core::Target::active(),
                }),
                state,
                bio,
            )
        }
        DigestSelected => {
            let enzymes = selected_enzymes(state);
            if enzymes.is_empty() {
                state.toasts.warning(
                    "Select a cut site first: click one on the sequence or in the Enzymes pane, \
                     and Shift-click a second to digest with both",
                );
                return Ok(None);
            }
            apply(
                Viewer(ViewerRequest::Digest {
                    enzymes,
                    circular: false,
                    input: None,
                    target: seqforge_core::Target::active(),
                }),
                state,
                bio,
            )
        }
        DigestWithList { name } => {
            // A saved list of yours is its enzymes; anything else (a built-in set such
            // as "unique") goes to the digest as the query it is.
            let enzymes = seqforge_session::EnzymeLists::load(
                &seqforge_session::enzyme_lists::default_path(),
            )
            .ok()
            .and_then(|l| l.find(&name).map(|(_, e)| e.to_vec()))
            .unwrap_or_else(|| vec![name]);
            apply(
                Viewer(ViewerRequest::Digest {
                    enzymes,
                    circular: false,
                    input: None,
                    target: seqforge_core::Target::active(),
                }),
                state,
                bio,
            )
        }
        ApplySettings(apply) => {
            let epoch = state.config.epoch;
            let old_shell = state.config.settings.terminal.shell.clone();
            let mut errors = Vec::new();
            for (name, theme) in &apply.themes {
                if let Err(e) = crate::config::save_theme(name, theme) {
                    errors.push(e);
                }
            }
            if let Err(e) = crate::config::save_settings(&apply.settings) {
                errors.push(e);
            }
            for e in &errors {
                state.toasts.error(e.clone());
            }
            let (new_cfg, warnings) = crate::config::Config::reload(epoch);
            let new_shell = new_cfg.settings.terminal.shell.clone();
            state.config = new_cfg;
            state.sync_config_defaults();
            for w in warnings {
                state.toasts.warning(w);
            }
            if errors.is_empty() {
                state.toasts.success("Settings applied");
            }
            if new_shell != old_shell {
                state
                    .toasts
                    .info("Terminal shell change applies after restart");
            }
            Ok(None)
        }
        OpenKeybindingsFile => open_config_file(
            state,
            crate::config::paths::keybindings_path(),
            crate::config::defaults::KEYBINDINGS_TEMPLATE,
        ),
        OpenCsv(which) => {
            let path = {
                let (ws, _host) = state.session();
                seqforge_session::config_csv::ensure(ws, which)
            };
            match path {
                Ok(p) => {
                    if let Err(e) = crate::config::open_in_editor(&p) {
                        state.toasts.error(format!("open {}: {e}", which.file_name()));
                    }
                }
                Err(e) => {
                    state.toasts.error(e.to_string());
                }
            }
            Ok(None)
        }
        OpenConfigDir => {
            let dir = crate::config::paths::config_dir();
            if let Err(e) = std::fs::create_dir_all(&dir) {
                state.toasts.error(format!("create config dir: {e}"));
                return Ok(None);
            }
            if let Err(e) = crate::config::open_in_editor(&dir) {
                state.toasts.error(format!("open config dir: {e}"));
            }
            Ok(None)
        }

        // ── Pass-through ────────────────────────────────────────────
        // Shell lifecycle verbs need dock order, recent-files, or save
        // dialogs — present them here. Every other ViewerRequest is a
        // document verb: session::execute computes, we dock `opened`.
        Viewer(req) => match req {
            ViewerRequest::Undo { .. } | ViewerRequest::Redo { .. } if peptide::focused_peptide(state).is_some() => {
                let id = peptide::focused_peptide(state).expect("a peptide");
                if matches!(req, ViewerRequest::Undo { .. }) {
                    state.peptides.undo(id);
                } else {
                    state.peptides.redo(id);
                }
                Ok(Some(ViewerResponse::Ok))
            }
            ViewerRequest::Open { path } => file::apply_open_file(state, bio, path),
            ViewerRequest::Close => file::apply_close_doc(state),
            ViewerRequest::CloseAll { others } => {
                let keep = if others {
                    state.dock_state.find_active_focused().map(|(_, t)| t.clone())
                } else {
                    None
                };
                apply(AppCommand::CloseTabs { keep }, state, bio)
            }
            ViewerRequest::Buffers => layout::apply_buffers(state),
            ViewerRequest::Panels {
                files,
                inspector,
                minimap,
                terminal,
            } => layout::apply_panels(state, files, inspector, minimap, terminal),
            ViewerRequest::Focus { target } => layout::apply_focus_doc(state, &target),
            ViewerRequest::Reveal { path } => file::apply_reveal(&path),
            ViewerRequest::Files { action, path, to } => file::apply_files(state, &action, &path, to.as_deref()),
            req @ ViewerRequest::ExportFiles { .. } => file::apply_export_files(state, bio, req),
            req @ ViewerRequest::ConfigCsvRestore { .. } => file::apply_config_csv_restore(state, bio, req),
            ViewerRequest::Save { force, target } => edit::apply_save(state, target.view, force),
            ViewerRequest::SaveAs { path, target } => {
                file::apply_save_document(state, target.view, path)
            }
            ViewerRequest::Display {
                frames,
                cds,
                orfs,
                orf_min_aa,
                orf_stop_to_stop,
                orf_forward_only,
                run_on,
                features,
                primers,
                enzymes,
                translations,
                numbering,
                target,
            } => apply_display(
                state,
                DisplayOpts {
                    frames,
                    cds,
                    orfs,
                    orf_min_aa,
                    orf_stop_to_stop,
                    orf_forward_only,
                    run_on,
                    features,
                    primers,
                    enzymes,
                    translations,
                    numbering,
                },
                &target,
            ),
            // `seqforge config-reload`: a running app re-reads its files.
            ViewerRequest::ConfigReload => {
                reload_config(state)?;
                Ok(Some(ViewerResponse::Ok))
            }
            // The config verbs that change a file: run them, then reload so the
            // running app shows the change at once (as Apply does in the dialog).
            req @ (ViewerRequest::ConfigSet { .. }
            | ViewerRequest::ConfigReset { .. }
            | ViewerRequest::ConfigScheme { .. }
            | ViewerRequest::KeybindingSet { .. }
            | ViewerRequest::KeybindingReset { .. }
            | ViewerRequest::ThemeSave { .. }
            | ViewerRequest::ThemeDelete { .. }
            | ViewerRequest::ThemeImport { .. }) => {
                let resp = execute_and_present(state, bio, req)?;
                reload_config(state)?;
                Ok(resp)
            }
            other => execute_and_present(state, bio, other),
        },
    }
}

/// `display`: set the View-menu translation / feature toggles of one live view.
/// Only the options that were passed change; the response reports the result.
/// The options a `display` request carries.
struct DisplayOpts {
    frames: Option<String>,
    cds: Option<bool>,
    orfs: Option<bool>,
    orf_min_aa: Option<usize>,
    orf_stop_to_stop: Option<bool>,
    orf_forward_only: Option<bool>,
    run_on: Option<bool>,
    features: Option<bool>,
    primers: Option<bool>,
    enzymes: Option<bool>,
    translations: Option<bool>,
    numbering: Option<String>,
}

fn apply_display(
    state: &mut AppState,
    opts: DisplayOpts,
    target: &seqforge_core::Target,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let DisplayOpts {
        frames,
        cds,
        orfs,
        orf_min_aa,
        orf_stop_to_stop,
        orf_forward_only,
        run_on,
        features,
        primers,
        enzymes,
        translations,
        numbering,
    } = opts;
    if orf_min_aa == Some(0) {
        return Err(DispatchError::InvalidInput(
            "--orf-min-aa must be at least 1".into(),
        ));
    }
    let vid = match target.kind()? {
        seqforge_core::TargetKind::View(v) => v,
        _ => state
            .workspace
            .active_view
            .ok_or(DispatchError::NoActiveView)?,
    };
    if state.workspace.view(vid).is_none() {
        return Err(DispatchError::ViewNotFound(vid));
    }
    // Parse first so a bad `--frames` changes nothing.
    let frames = frames.as_deref().map(parse_frames).transpose()?;
    let numbering = numbering
        .as_deref()
        .map(|s| {
            crate::viewer::NumberingMode::parse(s).ok_or_else(|| {
                DispatchError::InvalidInput(format!(
                    "unknown numbering {s:?}: use `eu`, `imgt`, `kabat`, `chothia`, `martin`, `aho` (add `-v` for the variable domains only) or `off`"
                ))
            })
        })
        .transpose()?;
    // A variable-domain scheme needs the germline table.
    if numbering.is_some_and(|m| {
        m.needs_germlines()
    }) && seqforge_bio::Germlines::builtin().is_empty()
    {
        return Err(DispatchError::InvalidInput(
            "the germline table for variable-domain numbering has not been installed \
             (run tools/anarci_export.py and copy its output into crates/seqforge-bio/data/anarci); \
             `eu` numbers the constant regions without it"
                .into(),
        ));
    }
    // Whether anything is drawn depends on the sequence's features, so ask before the view
    // is borrowed mutably.
    let shown_before = crate::menus::translations_shown(
        &state.workspace,
        vid,
        &state.seq_views.get(vid).map(|s| s.translation.clone()).unwrap_or_default(),
    );
    let sv = state.seq_views.get_or_default(vid);
    if let Some(m) = numbering {
        sv.numbering = m;
    }
    if let Some(f) = frames {
        sv.translation.frames = f;
    }
    if let Some(v) = cds {
        sv.translation.show_cds = v;
    }
    if let Some(v) = orfs {
        sv.translation.show_orfs = v;
    }
    if let Some(v) = orf_min_aa {
        sv.translation.orf_min_aa = v;
    }
    if let Some(v) = orf_stop_to_stop {
        sv.translation.orf_stop_to_stop = v;
    }
    if let Some(v) = orf_forward_only {
        sv.translation.orf_forward_only = v;
    }
    if let Some(v) = run_on {
        sv.translation.show_runon = v;
    }
    if let Some(v) = features {
        sv.feature_visibility.show_all = v;
    }
    if let Some(v) = primers {
        sv.primer_display.show = v;
    }
    if let Some(v) = enzymes {
        sv.cut_sites_hidden = !v;
    }
    if let Some(v) = translations {
        sv.set_translations_visible(v, shown_before);
    }
    let translation = sv.translation.clone();
    let translations = crate::menus::translations_shown(&state.workspace, vid, &translation);
    let sv = state.seq_views.get_or_default(vid);
    Ok(Some(ViewerResponse::Display {
        frames: frame_labels(&sv.translation.frames),
        cds: sv.translation.show_cds,
        orfs: sv.translation.show_orfs,
        run_on: sv.translation.show_runon,
        features: sv.feature_visibility.show_all,
        orf_min_aa: sv.translation.orf_min_aa,
        orf_stop_to_stop: sv.translation.orf_stop_to_stop,
        orf_forward_only: sv.translation.orf_forward_only,
        primers: sv.primer_display.show,
        enzymes: sv.show_cut_sites(),
        translations,
        numbering: sv.numbering.word().to_string(),
    }))
}

const FRAME_LABELS: [&str; 6] = ["+1", "+2", "+3", "-1", "-2", "-3"];

fn frame_labels(frames: &[bool; 6]) -> Vec<String> {
    FRAME_LABELS
        .iter()
        .zip(frames)
        .filter(|(_, on)| **on)
        .map(|(l, _)| (*l).to_string())
        .collect()
}

/// `+1,-2` / `all` / `none` into the six lane flags `[+1,+2,+3,-1,-2,-3]`.
fn parse_frames(spec: &str) -> Result<[bool; 6], DispatchError> {
    let mut out = [false; 6];
    for tok in spec
        .split(|c: char| c == ',' || c.is_whitespace())
        .filter(|t| !t.is_empty())
    {
        match tok.to_ascii_lowercase().as_str() {
            "none" | "off" => out = [false; 6],
            "all" => out = [true; 6],
            t => {
                // `+2`, `-1`, or a bare `3` (= `+3`); the frame is 1..=3.
                let (rev, digits) = match t.strip_prefix('-') {
                    Some(rest) => (true, rest),
                    None => (false, t.strip_prefix('+').unwrap_or(t)),
                };
                let n: usize = digits
                    .parse()
                    .ok()
                    .filter(|n| (1..=3).contains(n))
                    .ok_or_else(|| {
                        DispatchError::InvalidInput(format!(
                            "bad frame {tok:?}; use +1 +2 +3 -1 -2 -3, `all` or `none`"
                        ))
                    })?;
                out[if rev { 3 } else { 0 } + n - 1] = true;
            }
        }
    }
    Ok(out)
}

/// Re-read settings, themes and keybindings from disk into the live config.
fn reload_config(state: &mut AppState) -> Result<Option<ViewerResponse>, DispatchError> {
    reload_config_with(state, true)
}

/// Re-read the config; `announce` toasts "Reloaded config" when it read cleanly.
fn reload_config_with(state: &mut AppState, announce: bool) -> Result<Option<ViewerResponse>, DispatchError> {
    let epoch = state.config.epoch;
    let old_shell = state.config.settings.terminal.shell.clone();
    let (new_cfg, warnings) = crate::config::Config::reload(epoch);
    let new_shell = new_cfg.settings.terminal.shell.clone();
    state.config = new_cfg;
    state.sync_config_defaults();
    if let Err(e) = seqforge_session::constant_refs::sync(&state.workspace) {
        state.toasts.warning(e.to_string());
    }
    if warnings.is_empty() {
        if announce {
            state.toasts.success("Reloaded config");
        }
    } else {
        for w in warnings {
            state.toasts.warning(w);
        }
    }
    if new_shell != old_shell {
        state
            .toasts
            .info("Terminal shell change applies after restart");
    }
    Ok(None)
}

#[cfg(test)]
mod path_target_tests {
    //! `--in` is headless by definition, so a `path` target must never reach
    //! the session. The regression this guards: resolving it here called
    //! `Workspace::open_path`, which dedupes the buffer but adds a `View`
    //! unconditionally — minting a view no dock tab referenced, so it was never
    //! rendered, never cached, and never closed.

    use super::*;
    use seqforge_core::{Primer, Target, ViewerRequest};

    struct TestBio;
    impl BioOps for TestBio {
        fn load(&self, path: &std::path::Path) -> Result<seqforge_core::Document, String> {
            seqforge_bio::load(path).map_err(|e| e.to_string())
        }
        fn find_matches(
            &self,
            _: &[u8],
            _: &[u8],
            _: u8,
            _: bool,
        ) -> Vec<seqforge_core::SearchHit> {
            vec![]
        }
        fn find_cut_sites(&self, _: &[u8], _: &[&str], _: bool) -> Vec<seqforge_core::CutSite> {
            vec![]
        }
        fn resolve_enzyme_names(&self, _: &[u8], _: &str, _: bool) -> Vec<String> {
            vec![]
        }
        fn primer_infos(&self, _: &[u8], _: &[&Primer], _: bool) -> Vec<seqforge_core::PrimerInfo> {
            vec![]
        }
        fn methyl_states_for_sites(
            &self,
            sites: &[seqforge_core::CutSite],
            _: &[u8],
            _: &seqforge_core::MethylContext,
        ) -> Vec<seqforge_core::MethylState> {
            vec![seqforge_core::MethylState::Cuttable; sites.len()]
        }
    }

    fn fixture() -> std::path::PathBuf {
        std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/pUC19.gbk")
    }

    #[test]
    fn a_path_target_is_refused_and_mints_no_view() {
        let mut state = AppState::default();
        let before = state.workspace.views.len();

        let err = apply(
            AppCommand::Viewer(ViewerRequest::ListFeatures {
                target: Target::path(fixture()),
            }),
            &mut state,
            &TestBio,
        )
        .expect_err("a file target cannot address the session");

        assert!(
            err.to_string().contains("runs locally"),
            "should say why, got: {err}"
        );
        assert_eq!(
            state.workspace.views.len(),
            before,
            "refusing the target must not open a view"
        );
    }

    /// The same file addressed by view still works — the route the rule points
    /// callers to ("`open` the file first, then target the view").
    #[test]
    fn the_same_document_addressed_by_view_succeeds() {
        let mut state = AppState::default();
        let vid = state
            .workspace
            .open_path(&fixture(), &TestBio)
            .expect("fixture opens");
        state.workspace.focus_view(vid);

        let resp = apply(
            AppCommand::Viewer(ViewerRequest::ListFeatures {
                target: Target::view(vid),
            }),
            &mut state,
            &TestBio,
        )
        .expect("a view target resolves");
        assert!(matches!(resp, Some(ViewerResponse::Features { .. })));
    }

    /// An ambiguous target is still rejected, and still before dispatch.
    #[test]
    fn both_view_and_path_is_still_ambiguous() {
        let mut state = AppState::default();
        let mut target = Target::path(fixture());
        target.view = Some(seqforge_core::ViewId(1));

        let err = apply(
            AppCommand::Viewer(ViewerRequest::ListFeatures { target }),
            &mut state,
            &TestBio,
        )
        .expect_err("both set is ambiguous");
        assert_eq!(state.workspace.views.len(), 0, "{err}");
    }

    // ── display verb, Ctrl/Cmd+T ────────────────────────────────────────────

    fn display(
        state: &mut AppState,
        frames: Option<&str>,
        cds: Option<bool>,
        orfs: Option<bool>,
        run_on: Option<bool>,
        features: Option<bool>,
    ) -> Result<Option<seqforge_core::ViewerResponse>, DispatchError> {
        apply(
            AppCommand::Viewer(ViewerRequest::Display {
                frames: frames.map(String::from),
                cds,
                orfs,
                orf_min_aa: None,
                orf_stop_to_stop: None,
                orf_forward_only: None,
                run_on,
                features,
                primers: None,
                enzymes: None,
                translations: None,
                numbering: None,
                target: Target::active(),
            }),
            state,
            &TestBio,
        )
    }

    #[test]
    fn display_sets_only_the_flags_passed_and_reports_the_result() {
        let mut state = AppState::default();
        let vid = state.workspace.open_path(&fixture(), &TestBio).unwrap();

        let Some(seqforge_core::ViewerResponse::Display {
            frames,
            cds,
            orfs,
            run_on,
            features,
            ..
        }) = display(
            &mut state,
            Some("+1,-2"),
            Some(true),
            None,
            Some(false),
            Some(false),
        )
        .unwrap()
        else {
            panic!("expected a Display response")
        };
        assert_eq!(frames, vec!["+1", "-2"]);
        assert!(cds && !orfs && !run_on && !features);
        let sv = state.seq_views.get(vid).expect("view cache minted");
        assert!(sv.translation.show_cds && !sv.feature_visibility.show_all);

        // A second call that names only `--orfs` leaves everything else alone.
        let Some(seqforge_core::ViewerResponse::Display {
            frames, cds, orfs, ..
        }) = display(&mut state, None, None, Some(true), None, None).unwrap()
        else {
            panic!("expected a Display response")
        };
        assert_eq!(frames, vec!["+1", "-2"], "frames untouched");
        assert!(cds && orfs);
    }

    #[test]
    fn display_orf_options_are_set_reported_and_validated() {
        let mut state = AppState::default();
        let vid = state.workspace.open_path(&fixture(), &TestBio).unwrap();
        let req = |min, s2s, fwd| {
            AppCommand::Viewer(ViewerRequest::Display {
                frames: None,
                cds: None,
                orfs: None,
                orf_min_aa: min,
                orf_stop_to_stop: s2s,
                orf_forward_only: fwd,
                run_on: None,
                features: None,
                primers: None,
                enzymes: None,
                translations: None,
                numbering: None,
                target: Target::active(),
            })
        };
        let Some(seqforge_core::ViewerResponse::Display {
            orf_min_aa,
            orf_stop_to_stop,
            orf_forward_only,
            ..
        }) = apply(req(Some(80), Some(true), Some(true)), &mut state, &TestBio).unwrap()
        else {
            panic!("expected a Display response")
        };
        assert_eq!(
            (orf_min_aa, orf_stop_to_stop, orf_forward_only),
            (80, true, true)
        );
        let t = &state.seq_views.get(vid).unwrap().translation;
        assert_eq!(
            (t.orf_min_aa, t.orf_stop_to_stop, t.orf_forward_only),
            (80, true, true)
        );
        // Unnamed options are left alone; a zero floor is rejected and changes nothing.
        apply(req(None, Some(false), None), &mut state, &TestBio).unwrap();
        let t = &state.seq_views.get(vid).unwrap().translation;
        assert_eq!(
            (t.orf_min_aa, t.orf_stop_to_stop, t.orf_forward_only),
            (80, false, true)
        );
        assert!(apply(req(Some(0), None, None), &mut state, &TestBio).is_err());
    }

    #[test]
    fn display_frames_accepts_all_none_and_bare_numbers_and_rejects_nonsense() {
        assert_eq!(parse_frames("all").unwrap(), [true; 6]);
        assert_eq!(parse_frames("none").unwrap(), [false; 6]);
        assert_eq!(
            parse_frames("1, -3").unwrap(),
            [true, false, false, false, false, true]
        );
        assert_eq!(
            parse_frames("all none +2").unwrap(),
            [false, true, false, false, false, false],
            "tokens apply left to right"
        );
        for bad in ["+4", "0", "-0", "x", "+"] {
            assert!(parse_frames(bad).is_err(), "{bad:?}");
        }

        // A bad spec leaves the view exactly as it was.
        let mut state = AppState::default();
        let vid = state.workspace.open_path(&fixture(), &TestBio).unwrap();
        display(&mut state, Some("+1"), None, None, None, None).unwrap();
        assert!(display(&mut state, Some("+9"), Some(true), None, None, None).is_err());
        let sv = state.seq_views.get(vid).unwrap();
        assert!(
            !sv.translation.show_cds,
            "the rejected call changed nothing"
        );
        assert_eq!(
            sv.translation.frames,
            [true, false, false, false, false, false]
        );
    }

    #[test]
    fn display_needs_a_view() {
        let mut state = AppState::default();
        assert!(display(&mut state, None, Some(true), None, None, None).is_err());
    }

    #[test]
    fn new_feature_from_selection_needs_a_range_and_opens_the_form_over_it() {
        let mut state = AppState::default();
        state.workspace.open_path(&fixture(), &TestBio).unwrap();

        // A bare caret is not a range: disabled, and a no-op if forced.
        assert!(!is_enabled(&AppCommand::NewFeatureFromSelection, &state));
        apply(AppCommand::NewFeatureFromSelection, &mut state, &TestBio).unwrap();
        assert!(state.overlays.feature_form_mut().is_none());

        apply(
            AppCommand::Select(seqforge_core::ViewSelection::Text(
                seqforge_core::Selection::range(7, 3),
            )),
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(is_enabled(&AppCommand::NewFeatureFromSelection, &state));
        apply(AppCommand::NewFeatureFromSelection, &mut state, &TestBio).unwrap();
        let form = state.overlays.feature_form_mut().expect("form opened");
        assert_eq!(
            (form.start, form.end),
            (3, 7),
            "ordered, whichever way it was dragged"
        );
        assert!(form.id.is_none(), "a new feature, not an edit");
    }

    #[test]
    fn ctrl_or_cmd_t_is_bound_to_new_feature_from_selection() {
        let keys = crate::config::KeyBindings::default();
        assert_eq!(keys.chord("new_feature"), Some((egui::Modifiers::COMMAND, egui::Key::T)));
        let b = crate::keymap::COMMANDS
            .iter()
            .find(|b| b.id == "new_feature")
            .expect("a keymap row for the new-feature command");
        assert!(matches!((b.command)(), AppCommand::NewFeatureFromSelection));
    }

    // ── multi-sequence FASTA: prompt, unpack, show the folder ────────────────

    fn multi_fasta(tag: &str) -> (std::path::PathBuf, std::path::PathBuf) {
        let dir =
            std::env::temp_dir().join(format!("seqforge-app-multifa-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let src = dir.join("many.fasta");
        std::fs::write(
            &src,
            ">alpha\nACGTACGT\n>beta desc\nGGGGCCCC\n>gamma\nTTTTAAAA\n",
        )
        .unwrap();
        (dir, src)
    }

    #[test]
    fn opening_a_multi_sequence_fasta_prompts_instead_of_erroring_or_opening() {
        let (dir, src) = multi_fasta("prompt");
        let mut state = AppState::default();

        let r = apply(AppCommand::OpenFile(src.clone()), &mut state, &TestBio);
        assert!(
            r.is_ok(),
            "a multi-record FASTA is a prompt, not an error: {r:?}"
        );
        assert!(state.workspace.views.is_empty(), "nothing is opened yet");
        assert!(
            state.recent_files.is_empty(),
            "and it is not a recent file yet"
        );

        let u = state
            .overlays
            .unpack_fasta_mut()
            .expect("the unpack prompt is up");
        assert_eq!(u.count, 3);
        assert_eq!(u.names, ["alpha", "beta", "gamma"]);
        assert_eq!(
            std::path::PathBuf::from(&u.location),
            dir,
            "the location defaults to the folder the file is in"
        );
        assert_eq!(
            u.folder, "many",
            "the subfolder defaults to the file's name"
        );
        assert_eq!(u.source, src);
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn confirming_unpacks_into_a_subfolder_shows_it_and_closes_the_prompt() {
        let (dir, src) = multi_fasta("confirm");
        let mut state = AppState {
            show_files: false,
            ..AppState::default()
        };
        apply(AppCommand::OpenFile(src.clone()), &mut state, &TestBio).unwrap();

        // Blank subfolder = named for the file, inside the chosen location.
        let r = apply(
            AppCommand::ConfirmUnpackFasta {
                source: src.clone(),
                location: dir.clone(),
                folder: String::new(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(matches!(
            r,
            Some(seqforge_core::ViewerResponse::Unpacked { count: 3, .. })
        ));
        let sub = dir.join("many");
        for n in ["alpha", "beta desc", "gamma"] {
            assert!(
                sub.join(format!("{n}.fasta")).is_file(),
                "{n}.fasta is in the subfolder, named from its header"
            );
        }
        assert_eq!(
            state.browser.root.as_deref(),
            Some(sub.as_path()),
            "the Files pane opens the SUBFOLDER"
        );
        assert!(state.show_files, "and the pane is made visible");
        assert!(state.overlays.unpack_fasta_mut().is_none(), "prompt closed");
        assert!(
            state.workspace.views.is_empty(),
            "no tabs are opened for the pieces"
        );

        // A named subfolder in another location; the pane follows the result.
        let loc = dir.join("elsewhere");
        apply(
            AppCommand::ConfirmUnpackFasta {
                source: src.clone(),
                location: loc.clone(),
                folder: "My set".into(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(loc.join("My set").join("alpha.fasta").is_file());
        assert_eq!(
            state.browser.root.as_deref(),
            Some(loc.join("My set").as_path())
        );

        // A repeat with the same name adds to the same folder, and the pane shows it.
        apply(
            AppCommand::ConfirmUnpackFasta {
                source: src,
                location: dir.clone(),
                folder: String::new(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert_eq!(
            state.browser.root.as_deref(),
            Some(dir.join("many").as_path())
        );
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn a_failed_unpack_keeps_the_prompt_open_and_leaves_the_pane_alone() {
        let (dir, src) = multi_fasta("fail");
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(src.clone()), &mut state, &TestBio).unwrap();

        // A destination that can't be a folder (a file is in the way).
        let blocker = dir.join("blocker");
        std::fs::write(&blocker, "x").unwrap();
        let r = apply(
            AppCommand::ConfirmUnpackFasta {
                source: src,
                location: blocker.join("sub"),
                folder: String::new(),
            },
            &mut state,
            &TestBio,
        );
        assert!(r.is_err(), "unpacking into an impossible folder fails");
        assert!(
            state.overlays.unpack_fasta_mut().is_some(),
            "prompt stays so you can fix the folder"
        );
        assert!(state.browser.root.is_none(), "the Files pane did not move");
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn a_single_record_fasta_still_opens_directly() {
        let mut state = AppState::default();
        let single = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/small_linear.fasta");
        apply(AppCommand::OpenFile(single), &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.views.len(), 1, "opened as a document");
        assert!(state.overlays.unpack_fasta_mut().is_none(), "no prompt");
    }

    // ── The sequence-part menus, the quick buttons and the FASTA warning ──────

    fn open_fixture(state: &mut AppState) -> seqforge_core::ViewId {
        state.workspace.open_path(&fixture(), &TestBio).unwrap()
    }

    fn layer(
        state: &mut AppState,
        l: crate::menus::Layer,
        on: bool,
    ) -> seqforge_core::ViewerResponse {
        apply(crate::menus::set_layer(l, on), state, &TestBio)
            .unwrap()
            .expect("display answers")
    }

    #[test]
    fn each_layer_switch_is_the_display_verb_and_changes_only_its_layer() {
        use crate::menus::Layer;
        let mut state = AppState::default();
        let vid = open_fixture(&mut state);

        let seqforge_core::ViewerResponse::Display {
            primers,
            enzymes,
            features,
            translations,
            ..
        } = layer(&mut state, Layer::Primers, false)
        else {
            panic!()
        };
        assert!(!primers && enzymes && features && !translations);
        assert!(!state.seq_views.get(vid).unwrap().primer_display.show);

        layer(&mut state, Layer::Enzymes, false);
        let sv = state.seq_views.get(vid).unwrap();
        assert!(!sv.show_cut_sites(), "cut sites hidden");
        assert!(!sv.primer_display.show, "the earlier switch is untouched");

        layer(&mut state, Layer::Features, false);
        assert!(
            !state
                .seq_views
                .get(vid)
                .unwrap()
                .feature_visibility
                .show_all
        );

        // Everything back on.
        for l in [Layer::Primers, Layer::Enzymes, Layer::Features] {
            layer(&mut state, l, true);
        }
        let sv = state.seq_views.get(vid).unwrap();
        assert!(sv.primer_display.show && sv.show_cut_sites() && sv.feature_visibility.show_all);
    }

    #[test]
    fn hiding_translations_remembers_them_and_showing_restores_exactly_that() {
        use crate::menus::Layer;
        let mut state = AppState::default();
        let vid = open_fixture(&mut state);
        // Frames +2 and -1, CDS translation off, ORFs on.
        apply(
            AppCommand::Viewer(ViewerRequest::Display {
                frames: Some("+2,-1".into()),
                cds: Some(false),
                orfs: Some(true),
                orf_min_aa: Some(77),
                orf_stop_to_stop: None,
                orf_forward_only: None,
                run_on: None,
                features: None,
                primers: None,
                enzymes: None,
                translations: None,
                numbering: None,
                target: Target::active(),
            }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let before = state.seq_views.get(vid).unwrap().translation.clone();
        assert!(before.is_active());

        let seqforge_core::ViewerResponse::Display { translations, .. } =
            layer(&mut state, Layer::Translations, false)
        else {
            panic!()
        };
        assert!(!translations);
        let hidden = &state.seq_views.get(vid).unwrap().translation;
        assert!(!hidden.is_active());
        assert_eq!(hidden.orf_min_aa, 77, "the options are not lost");

        layer(&mut state, Layer::Translations, true);
        let back = &state.seq_views.get(vid).unwrap().translation;
        assert_eq!(back.frames, before.frames);
        assert_eq!((back.show_orfs, back.orf_min_aa), (true, 77));
    }

    #[test]
    fn showing_translations_with_nothing_remembered_turns_on_cds_translations() {
        use crate::menus::Layer;
        let mut state = AppState::default();
        let vid = open_fixture(&mut state);
        layer(&mut state, Layer::Translations, true);
        assert!(state.seq_views.get(vid).unwrap().translation.show_cds);
    }

    #[test]
    fn translations_read_off_when_nothing_would_be_drawn() {
        use crate::menus::Layer;
        let mut state = AppState::default();
        let vid = open_fixture(&mut state);
        // "CDS translations" is on, but no feature is of a translating kind.
        let sv = state.seq_views.get_or_default(vid);
        sv.translation.show_cds = true;
        sv.translation.translatable = std::sync::Arc::new(vec!["no such kind".to_string()]);
        let shown = |state: &AppState| {
            crate::menus::translations_shown(&state.workspace, vid, &state.seq_views.get(vid).unwrap().translation)
        };
        assert!(!shown(&state), "nothing to translate means the toggle is off");

        // A chosen frame is something to draw.
        state.seq_views.get_or_default(vid).translation.frames[0] = true;
        assert!(shown(&state));

        // Turning the layer off clears the idle settings too.
        let seqforge_core::ViewerResponse::Display { translations, .. } =
            layer(&mut state, Layer::Translations, false)
        else {
            panic!()
        };
        assert!(!translations);
        assert!(!state.seq_views.get(vid).unwrap().translation.is_active());
    }

    #[test]
    fn toggle_orfs_flips_show_all_orfs_on_the_active_view() {
        let mut state = AppState::default();
        let vid = open_fixture(&mut state);
        apply(AppCommand::ToggleOrfs, &mut state, &TestBio).unwrap();
        assert!(state.seq_views.get(vid).unwrap().translation.show_orfs);
        apply(AppCommand::ToggleOrfs, &mut state, &TestBio).unwrap();
        assert!(!state.seq_views.get(vid).unwrap().translation.show_orfs);
        // With no document it is simply unavailable.
        assert!(!is_enabled(&AppCommand::ToggleOrfs, &AppState::default()));
    }

    /// The settings dialogs edit app-wide tables, so they open with no document; Reformat still
    /// needs a protein.
    #[test]
    fn settings_dialogs_open_without_a_document() {
        let s = AppState::default();
        assert!(is_enabled(&AppCommand::OpenLiabilitySettings, &s));
        assert!(is_enabled(&AppCommand::OpenMotifSettings, &s));
        assert!(is_enabled(&AppCommand::OpenMutationSettings, &s));
        assert!(is_enabled(&AppCommand::OpenSettingsPage(crate::settings_dialog::Page::Protein), &s));
        assert!(!is_enabled(&AppCommand::OpenReformat, &s));
    }

    /// An `.ab1` file opens by itself, from Open, a double-click in the Files pane or the command
    /// line: as a tab with its bases and chromatogram, which draws.
    #[test]
    fn an_ab1_file_opens_by_itself_as_a_trace_tab() {
        let dir = std::env::temp_dir().join(format!("sf-open-ab1-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("read.ab1");
        let bases: Vec<u8> = b"ACGTTGCAACGTACGGTCATGCAACGTTGACCA".repeat(3);
        std::fs::write(&path, seqforge_bio::synthetic_ab1(&bases, &vec![34u8; bases.len()], "read")).unwrap();
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(path.clone()), &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.alignments.len(), 1);
        let id = *state.workspace.alignments.keys().next().unwrap();
        assert!(state.dock_state.find_tab(&crate::tabs::Tab::Alignment(id)).is_some(), "it has a tab");
        // opening it again does not make a second tab
        apply(AppCommand::OpenFile(path.clone()), &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.alignments.len(), 1);
        // and the tab draws (one row, a chromatogram under it)
        let config = crate::config::Config::default();
        let mut views = crate::alignment_view::AlignViews::default();
        let mut pending: Vec<PendingCommand> = Vec::new();
        let ctx = egui::Context::default();
        for _ in 0..3 {
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    crate::alignment_view::show(ui, id, &state.workspace, &mut views, &config, &mut pending);
                });
            });
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The right minimize button hides Inspector and Minimap, remembering which were showing, and
    /// brings back just those (with nothing remembered, both); the left one is Files alone, and
    /// neither touches the other.
    #[test]
    fn the_left_and_right_panes_minimize_separately() {
        let mut state = AppState::default();
        assert!(is_enabled(&AppCommand::ToggleRightPane, &state));
        state.show_minimap = false; // one of the two was already hidden
        apply(AppCommand::ToggleRightPane, &mut state, &TestBio).unwrap();
        assert!(!state.show_inspector && !state.show_minimap);
        assert!(state.show_files, "the left pane is not touched");
        apply(AppCommand::ToggleRightPane, &mut state, &TestBio).unwrap();
        assert!(state.show_inspector, "the one that was showing is back");
        assert!(!state.show_minimap, "the one that was hidden stays hidden");
        // all hidden by hand, nothing remembered: both come back
        state.show_inspector = false;
        state.hidden_right = None;
        apply(AppCommand::ToggleRightPane, &mut state, &TestBio).unwrap();
        assert!(state.show_inspector && state.show_minimap);
        // the left pane on its own
        apply(AppCommand::ToggleFiles, &mut state, &TestBio).unwrap();
        assert!(!state.show_files && state.show_inspector && state.show_minimap);
    }

    #[test]
    fn a_blast_search_gets_a_tab_that_closes_with_it() {
        let mut state = AppState::default();
        open_fixture(&mut state);
        reconcile_dock(&mut state);
        let id = state.blast_jobs.add(crate::blast_tab::finished_job_for_tests());
        let tab = crate::tabs::Tab::Blast(id);
        assert!(state.dock_state.find_tab(&tab).is_none());
        apply(AppCommand::ShowBlast(id), &mut state, &TestBio).unwrap();
        assert!(state.dock_state.find_tab(&tab).is_some(), "the search has its own tab");
        // The document's tab is still there beside it.
        assert!(state.workspace.active_view.is_some());
        // Closing the tab forgets the search and the dock drops the tab.
        apply(AppCommand::CloseBlast { id }, &mut state, &TestBio).unwrap();
        assert!(!state.blast_jobs.contains(id));
        assert!(state.dock_state.find_tab(&tab).is_none());
        // A tab whose search is gone (never remembered between runs) is dropped by the reconciler.
        let ghost = state.blast_jobs.add(crate::blast_tab::finished_job_for_tests());
        apply(AppCommand::ShowBlast(ghost), &mut state, &TestBio).unwrap();
        state.blast_jobs.remove(ghost);
        reconcile_dock(&mut state);
        assert!(state.dock_state.find_tab(&crate::tabs::Tab::Blast(ghost)).is_none());
        // BLAST needs a document.
        assert!(is_enabled(&AppCommand::OpenBlast, &state));
        assert!(!is_enabled(&AppCommand::OpenBlast, &AppState::default()));
    }

    #[test]
    fn the_dialog_commands_open_their_dialogs() {
        let mut state = AppState::default();
        open_fixture(&mut state);
        apply(AppCommand::OpenCommonPrimers, &mut state, &TestBio).unwrap();
        assert!(state.common_primers_dialog.is_some());
        apply(AppCommand::OpenOrfOptions, &mut state, &TestBio).unwrap();
        assert!(state.orf_dialog.is_some());
        apply(AppCommand::OpenEnzymeSets, &mut state, &TestBio).unwrap();
        assert!(state.enzyme_sets_dialog.is_some());
        apply(AppCommand::OpenDigestDialog, &mut state, &TestBio).unwrap();
        assert!(state.digest_dialog.is_some());
        apply(AppCommand::OpenAlign, &mut state, &TestBio).unwrap();
        assert!(state.align_dialog.is_some());
        for mode in [
            crate::inspector::PrimerMode::Add,
            crate::inspector::PrimerMode::Edit,
            crate::inspector::PrimerMode::Delete,
            crate::inspector::PrimerMode::Pcr,
        ] {
            state.primer_dialog = None;
            apply(AppCommand::OpenPrimerDialog(mode), &mut state, &TestBio).unwrap();
            assert!(state.primer_dialog.is_some(), "{mode:?}");
        }
        // Add / Edit / Delete primer and Digest need a document; the library
        // dialogs do not.
        let empty = AppState::default();
        assert!(!is_enabled(
            &AppCommand::OpenPrimerDialog(crate::inspector::PrimerMode::Add),
            &empty
        ));
        assert!(!is_enabled(&AppCommand::OpenDigestDialog, &empty));
        assert!(is_enabled(&AppCommand::OpenCommonPrimers, &empty));
        assert!(is_enabled(&AppCommand::OpenEnzymeSets, &empty));
    }

    #[test]
    fn digest_with_shown_enzymes_asks_for_enzymes_when_none_are_shown() {
        let mut state = AppState::default();
        open_fixture(&mut state);
        // Nothing shown: no digest, and a hint rather than an error.
        apply(AppCommand::DigestShown, &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.views.len(), 1, "no Fragments view opened");
    }

    #[test]
    fn digest_with_selected_enzymes_needs_a_selected_cut_site() {
        let mut state = AppState::default();
        open_fixture(&mut state);
        // No cut site selected: the command is disabled, and forcing it digests nothing.
        assert!(!is_enabled(&AppCommand::DigestSelected, &state));
        apply(AppCommand::DigestSelected, &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.views.len(), 1, "no Fragments view opened");
        // A named list is always available while a document is open.
        assert!(is_enabled(
            &AppCommand::DigestWithList {
                name: "unique".into()
            },
            &state
        ));
    }

    #[test]
    fn saving_a_document_with_annotations_as_fasta_warns_first() {
        let mut state = AppState::default();
        let vid = open_fixture(&mut state);
        let dir = std::env::temp_dir().join(format!("seqforge-fastawarn-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fasta = dir.join("out.fasta");

        // pUC19 carries features: the save waits for an answer, and writes nothing.
        apply(
            AppCommand::SaveDocument {
                view: Some(vid),
                path: fasta.clone(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        let prompt = state
            .pending_fasta_save
            .clone()
            .expect("a warning is raised");
        assert!(prompt.features > 0);
        assert!(!fasta.exists(), "nothing was written yet");
        assert_eq!(prompt.genbank_path(), dir.join("out.gb"));

        // "Save as FASTA anyway" writes it.
        apply(
            AppCommand::SaveDocumentConfirmed {
                view: vid,
                path: fasta.clone(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(fasta.exists());

        // "Save as GenBank instead" is an ordinary save to the .gb path.
        state.pending_fasta_save = None;
        let gb = prompt.genbank_path();
        apply(
            AppCommand::SaveDocument {
                view: Some(vid),
                path: gb.clone(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(gb.exists());
        assert!(
            state.pending_fasta_save.is_none(),
            "GenBank needs no warning"
        );
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn saving_bare_sequence_as_fasta_does_not_warn() {
        let mut state = AppState::default();
        let single = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/small_linear.fasta");
        let vid = state.workspace.open_path(&single, &TestBio).unwrap();
        let dir = std::env::temp_dir().join(format!("seqforge-fastaplain-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let out = dir.join("copy.fasta");
        apply(
            AppCommand::SaveDocument {
                view: Some(vid),
                path: out.clone(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(state.pending_fasta_save.is_none());
        assert!(out.exists());
        let _ = std::fs::remove_dir_all(dir);
    }

    /// Save As into GenBank from a FASTA keeps the FASTA document and opens the new file; saving
    /// without an extension, or as `.sfdna`, writes SeqForge's own format and the document
    /// moves there.
    #[test]
    fn save_as_in_another_format_opens_the_new_file_and_own_format_moves_the_document() {
        let mut state = AppState::default();
        let fasta = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/small_linear.fasta");
        let vid = state.workspace.open_path(&fasta, &TestBio).unwrap();
        let dir = std::env::temp_dir().join(format!("seqforge-saveas-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let save = |state: &mut AppState, path: std::path::PathBuf| {
            apply(AppCommand::SaveDocument { view: Some(vid), path }, state, &TestBio).unwrap();
        };
        // Another format: the open document is still the FASTA; the file is queued to open.
        let gb = dir.join("converted.gb");
        save(&mut state, gb.clone());
        assert!(gb.exists());
        let kept = state.workspace.with_buffer(vid, |_, b, _| b.source_path.clone()).unwrap();
        assert_eq!(kept.as_deref(), Some(fasta.as_path()));
        assert!(state.pending_commands.iter().any(|(c, _)| matches!(c, AppCommand::OpenFile(p) if *p == gb)));
        // A name typed without an extension is SeqForge's own format, and the document moves.
        state.pending_commands.clear();
        save(&mut state, dir.join("native"));
        let own = dir.join("native.sfdna");
        assert!(own.exists());
        let moved = state.workspace.with_buffer(vid, |_, b, _| b.source_path.clone()).unwrap();
        assert_eq!(moved.as_deref(), Some(own.as_path()));
        assert!(state.pending_commands.is_empty(), "nothing else opens");
        // The file reads back as the same sequence.
        let doc = seqforge_bio::load(&own).unwrap();
        assert!(!doc.sequence.is_empty());
        let _ = std::fs::remove_dir_all(dir);
    }

    /// Ctrl+S on a document from a FASTA or GenBank file asks where to save it in SeqForge's own
    /// format and leaves the old file alone; on one already in that format it just saves.
    #[test]
    fn save_asks_for_the_own_format_unless_the_document_already_has_it() {
        let mut state = AppState::default();
        let fasta = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/small_linear.fasta");
        let before = std::fs::read(&fasta).unwrap();
        let vid = state.workspace.open_path(&fasta, &TestBio).unwrap();
        state.workspace.with_buffer_mut(vid, |_, b, _| b.dirty = true).unwrap();
        apply(AppCommand::SaveActive, &mut state, &TestBio).unwrap();
        assert_eq!(state.pending_save_as, Some(vid), "the Save As dialog is up");
        assert_eq!(std::fs::read(&fasta).unwrap(), before, "the FASTA is untouched");

        // In its own format, Save writes the file.
        let dir = std::env::temp_dir().join(format!("seqforge-savenative-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let own = dir.join("x.sfdna");
        apply(AppCommand::SaveDocument { view: Some(vid), path: own.clone() }, &mut state, &TestBio).unwrap();
        state.pending_save_as = None;
        state.workspace.with_buffer_mut(vid, |_, b, _| b.dirty = true).unwrap();
        let t0 = std::fs::metadata(&own).unwrap().modified().unwrap();
        std::thread::sleep(std::time::Duration::from_millis(30));
        apply(AppCommand::SaveActive, &mut state, &TestBio).unwrap();
        assert_eq!(state.pending_save_as, None);
        assert!(std::fs::metadata(&own).unwrap().modified().unwrap() >= t0);
        let clean = state.workspace.with_buffer(vid, |_, b, _| !b.dirty).unwrap();
        assert!(clean);
        let _ = std::fs::remove_dir_all(dir);
    }

    /// A file's own look is set through the button's command (or the `look` verb), marks the
    /// document unsaved, is written into the `.sfdna`, and an edit or undo does not lose it.
    #[test]
    fn a_documents_look_is_kept_saved_and_survives_edits() {
        let mut state = AppState::default();
        let fasta = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/small_linear.fasta");
        let vid = state.workspace.open_path(&fasta, &TestBio).unwrap();
        assert_eq!(state.workspace.view_look(vid), None);
        let look = "[view.font]\nsequence_size = 23.0\n".to_string();
        let target = crate::settings_dialog::LookTarget::View(vid);
        apply(AppCommand::SetFileLook { target, look: Some(look.clone()) }, &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.view_look(vid).as_deref(), Some(look.as_str()));
        assert!(state.workspace.with_buffer(vid, |_, b, _| b.dirty).unwrap(), "a new look is an unsaved change");
        // A look that does not read is refused and changes nothing.
        let bad = apply(AppCommand::SetFileLook { target, look: Some("[terminal]\nshell = \"x\"".into()) }, &mut state, &TestBio);
        assert!(bad.is_err());
        assert_eq!(state.workspace.view_look(vid).as_deref(), Some(look.as_str()));
        // It is written into the file and read back.
        let dir = std::env::temp_dir().join(format!("seqforge-look-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let own = dir.join("l.sfdna");
        apply(AppCommand::SaveDocument { view: Some(vid), path: own.clone() }, &mut state, &TestBio).unwrap();
        assert_eq!(seqforge_bio::load(&own).unwrap().look.as_deref(), Some(look.as_str()));
        // An edit and its undo leave the look alone.
        apply(AppCommand::Viewer(ViewerRequest::Insert { pos: 0, bases: "A".into(), target: seqforge_core::Target::active() }), &mut state, &TestBio).unwrap();
        apply(AppCommand::Viewer(ViewerRequest::Undo { target: seqforge_core::Target::active() }), &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.view_look(vid).as_deref(), Some(look.as_str()));
        // Reset to app defaults drops it.
        apply(AppCommand::SetFileLook { target, look: None }, &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.view_look(vid), None);
        let _ = std::fs::remove_dir_all(dir);
    }

    // ── Alignment tabs ────────────────────────────────────────────────────────

    const ALN_BASE: &str = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";

    /// An `align --open` over the open documents.
    fn align_open_request() -> ViewerRequest {
        ViewerRequest::Align {
            inputs: vec![],
            out: None,
            format: "fasta".into(),
            penalize_end_gaps: false,
            kind: None,
            mode: None,
            reference: None,
            match_score: None,
            mismatch: None,
            gap_open: None,
            gap_extend: None,
            refine: None,
            matrix: None,
            consensus_threshold: None,
            consensus_n: false,
            consensus_out: None,
            open: true,
            name: Some("pair".into()),
            topology: vec![],
        }
    }

    fn two_sequences(state: &mut AppState) {
        let mut changed = ALN_BASE.to_string();
        changed.replace_range(10..12, "TT");
        state.workspace.new_buffer(
            "one".into(),
            ALN_BASE.as_bytes().to_vec(),
            seqforge_core::Topology::Linear,
        );
        state.workspace.new_buffer(
            "two".into(),
            changed.into_bytes(),
            seqforge_core::Topology::Linear,
        );
    }

    fn has_alignment_tab(state: &AppState, id: seqforge_core::AlignId) -> bool {
        state
            .dock_state
            .find_tab(&crate::tabs::Tab::Alignment(id))
            .is_some()
    }

    #[test]
    fn align_open_makes_a_tab_and_closing_the_alignment_removes_it() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        apply(
            AppCommand::Viewer(align_open_request()),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let id = state
            .workspace
            .active_alignment
            .expect("an alignment is open");
        assert!(has_alignment_tab(&state, id), "the tab is docked");
        assert_eq!(state.focus.scope, crate::focus::FocusScope::Alignment(id));
        assert_eq!(state.workspace.alignment(id).unwrap().doc.name, "pair");

        // The tab's × and the `align-close` verb are the same command.
        apply(
            AppCommand::Viewer(ViewerRequest::AlignClose { id: Some(id) }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(state.workspace.alignments.is_empty());
        assert!(!has_alignment_tab(&state, id), "the tab goes with it");
    }

    #[test]
    fn a_pane_change_is_an_align_view_command() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        apply(
            AppCommand::Viewer(align_open_request()),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let id = state.workspace.active_alignment.unwrap();
        let before = state.workspace.alignment(id).unwrap().doc.view.clone();
        let mut after = before.clone();
        after.dots_for_matches = true;
        after.columns_per_line = 90;
        apply(
            AppCommand::Viewer(ViewerRequest::AlignView {
                id: Some(id),
                set: after.changes_from(&before),
                reset: false,
            }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let open = state.workspace.alignment(id).unwrap();
        assert_eq!(open.doc.view, after);
        assert!(open.dirty);
    }

    #[test]
    fn an_sfaln_file_opens_beside_the_sequences_and_is_not_opened_twice() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        apply(
            AppCommand::Viewer(align_open_request()),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let id = state.workspace.active_alignment.unwrap();
        let dir = std::env::temp_dir().join(format!("seqforge-aln-open-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("pair.sfaln");
        apply(
            AppCommand::Viewer(ViewerRequest::AlignSave {
                id: Some(id),
                out: path.clone(),
                format: "sfaln".into(),
            }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        apply(
            AppCommand::Viewer(ViewerRequest::AlignClose { id: Some(id) }),
            &mut state,
            &TestBio,
        )
        .unwrap();

        apply(AppCommand::OpenFile(path.clone()), &mut state, &TestBio).unwrap();
        let reopened = state.workspace.active_alignment.expect("reopened");
        assert!(has_alignment_tab(&state, reopened));
        assert!(!state.workspace.alignment(reopened).unwrap().dirty);
        assert!(state.recent_files.contains(&path));
        apply(AppCommand::OpenFile(path), &mut state, &TestBio).unwrap();
        assert_eq!(state.workspace.alignments.len(), 1, "no second copy");
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn saving_an_alignment_asks_where_first() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        apply(
            AppCommand::Viewer(align_open_request()),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let id = state.workspace.active_alignment.unwrap();
        apply(
            AppCommand::PromptSaveAlignment {
                id,
                format: "clustal".into(),
            },
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert_eq!(state.pending_align_save, Some((id, "clustal".to_string())));
        assert!(
            state.overlays.file_dialog_mut().is_some(),
            "a save dialog is up"
        );
        assert_eq!(crate::app::alignment_extension("clustal"), "aln");
        assert_eq!(crate::app::alignment_extension("sfaln"), "sfaln");
    }

    /// Ctrl+W on an alignment's tab closes the alignment (asking first, as it is unsaved), never
    /// the sequence behind it; on a BLAST tab it closes the search.
    #[test]
    fn close_on_an_alignment_or_blast_tab_closes_that_tab() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        let views = state.workspace.views.len();
        apply(AppCommand::Viewer(align_open_request()), &mut state, &TestBio).unwrap();
        let id = state.workspace.active_alignment.unwrap();
        assert!(matches!(layout::front_tab_close(&state), Some(AppCommand::CloseGuarded(UnsavedDoc::Alignment(a))) if a == id));
        assert!(is_enabled(&AppCommand::CloseDoc, &state));
        apply(AppCommand::CloseDoc, &mut state, &TestBio).unwrap();
        assert!(
            matches!(state.unsaved_prompt, Some((UnsavedDoc::Alignment(a), _)) if a == id),
            "the unsaved alignment asks, it is not skipped for a sequence"
        );
        assert_eq!(state.workspace.views.len(), views, "no sequence was closed");
        // Once it is clean, Ctrl+W closes it outright.
        state.unsaved_prompt = None;
        if let Some(a) = state.workspace.alignment_mut(id) {
            a.dirty = false;
        }
        apply(AppCommand::CloseDoc, &mut state, &TestBio).unwrap();
        assert!(!state.workspace.alignments.contains_key(&id));
        assert_eq!(state.workspace.views.len(), views);
    }

    /// Ctrl+S on an alignment's tab saves the alignment (`.sfaln`), never the sequence behind it,
    /// and clears its unsaved dot.
    #[test]
    fn save_on_an_alignment_tab_writes_the_sfaln_and_clears_the_dot() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        apply(AppCommand::Viewer(align_open_request()), &mut state, &TestBio).unwrap();
        let id = state.workspace.active_alignment.unwrap();
        state.pane_alignment = Some(id);
        let save = || AppCommand::Viewer(ViewerRequest::Save { force: false, target: Target::active() });
        assert!(is_enabled(&save(), &state), "a new alignment can be saved");

        // Never saved: it asks where, as an alignment.
        apply(save(), &mut state, &TestBio).unwrap();
        assert!(state.pending_commands.iter().any(|(c, _)| matches!(
            c,
            AppCommand::PromptSaveAlignment { format, .. } if format == "sfaln"
        )));

        // With a file, it writes it and the alignment is clean.
        let dir = std::env::temp_dir().join(format!("sf_save_aln_{}", std::process::id()));
        let path = dir.join("a.sfaln");
        apply(
            AppCommand::Viewer(ViewerRequest::AlignSave { id: Some(id), out: path.clone(), format: "sfaln".into() }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        state.workspace.alignment_mut(id).unwrap().dirty = true;
        apply(save(), &mut state, &TestBio).unwrap();
        assert!(!state.workspace.alignment(id).unwrap().dirty);
        assert!(!is_enabled(&save(), &state), "nothing to save");
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn the_align_dialog_opens_from_the_tools_menu_command_and_ok_shows_the_tab() {
        let mut state = AppState::default();
        two_sequences(&mut state);
        apply(AppCommand::OpenAlign, &mut state, &TestBio).unwrap();
        assert!(state.align_dialog.is_some());
        apply(
            AppCommand::Viewer(align_open_request()),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let id = state.workspace.active_alignment.unwrap();
        // The dialog's Outcome::Opened is this command.
        apply(AppCommand::ShowAlignment { id }, &mut state, &TestBio).unwrap();
        assert!(has_alignment_tab(&state, id));
    }

    // ── The center dock never loses its tabs ──────────────────────────────────

    /// Every tab the dock holds.
    fn dock_tabs(state: &AppState) -> Vec<crate::tabs::Tab> {
        state
            .dock_state
            .iter_surfaces()
            .flat_map(|s| s.iter_nodes())
            .filter_map(|n| n.tabs())
            .flatten()
            .cloned()
            .collect()
    }

    #[test]
    fn close_others_and_close_all_close_the_tabs_and_leave_unsaved_ones_to_ask() {
        use crate::tabs::Tab;
        let mut state = AppState::default();
        apply(AppCommand::NewPeptide { name: Some("p1".into()) }, &mut state, &TestBio).unwrap();
        apply(AppCommand::NewPeptide { name: Some("p2".into()) }, &mut state, &TestBio).unwrap();
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        let vid = state.workspace.active_view.expect("opened");
        let before = dock_tabs(&state).iter().filter(|t| !matches!(t, Tab::Welcome)).count();
        assert_eq!(before, 3, "{:?}", dock_tabs(&state));
        // Close Others keeps the one tab (the new peptides are unsaved, so they ask instead).
        apply(AppCommand::CloseTabs { keep: Some(Tab::View(vid)) }, &mut state, &TestBio).unwrap();
        let left = dock_tabs(&state);
        assert!(left.contains(&Tab::View(vid)), "{left:?}");
        assert!(state.unsaved_prompt.is_some() || left.len() == 1, "an unsaved peptide asks first: {left:?}");
        // Close All with nothing unsaved empties the dock down to Welcome.
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        apply(AppCommand::CloseTabs { keep: None }, &mut state, &TestBio).unwrap();
        assert_eq!(dock_tabs(&state), vec![Tab::Welcome]);
        assert!(state.workspace.views.is_empty());
    }

    #[test]
    fn closing_the_last_document_shows_welcome_and_files_open_again_after() {
        use crate::tabs::Tab;
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        let vid = state.workspace.active_view.expect("opened");
        assert!(dock_tabs(&state).contains(&Tab::View(vid)));
        apply(AppCommand::CloseTab { view: vid }, &mut state, &TestBio).unwrap();
        assert_eq!(
            dock_tabs(&state),
            vec![Tab::Welcome],
            "nothing open: Welcome"
        );

        // Opening the same file again puts a tab on screen.
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        let tabs = dock_tabs(&state);
        assert_eq!(tabs.len(), 1, "{tabs:?}");
        assert!(matches!(tabs[0], Tab::View(_)));
        // And opening it a third time just brings that tab forward.
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        assert_eq!(dock_tabs(&state).len(), 1);
    }

    #[test]
    fn the_dock_is_reconciled_with_what_is_open() {
        use crate::tabs::Tab;
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        let vid = state.workspace.active_view.expect("opened");
        // Lose every tab: the next frame docks the open document again.
        for t in dock_tabs(&state) {
            let loc = state.dock_state.find_tab(&t).unwrap();
            let _ = state.dock_state.remove_tab(loc);
        }
        reconcile_dock(&mut state);
        assert_eq!(dock_tabs(&state), vec![Tab::View(vid)]);
        // A tab whose document is gone is dropped, and Welcome takes over.
        state.workspace.close_view(vid).unwrap();
        reconcile_dock(&mut state);
        assert_eq!(dock_tabs(&state), vec![Tab::Welcome]);
    }

    #[test]
    fn a_document_whose_tab_went_missing_gets_it_back_when_opened() {
        use crate::tabs::Tab;
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        let vid = state.workspace.active_view.expect("opened");
        // Whatever removed it, a tab missing from the dock must not strand the
        // document: opening the file again re-docks it instead of doing nothing.
        let loc = state.dock_state.find_tab(&Tab::View(vid)).unwrap();
        let _ = state.dock_state.remove_tab(loc);
        assert!(state.dock_state.find_tab(&Tab::View(vid)).is_none());
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        assert!(
            dock_tabs(&state).contains(&Tab::View(vid)),
            "{:?}",
            dock_tabs(&state)
        );
    }

    // ── Protein documents ─────────────────────────────────────────────────────

    #[test]
    fn a_protein_document_offers_protein_things_and_hides_nucleotide_ones() {
        let mut state = AppState::default();
        // No document: translating to protein needs one; reverse translation opens anyway,
        // for a bulk run over files.
        assert!(is_enabled(&AppCommand::OpenReverseTranslate, &state));
        assert!(!is_enabled(&AppCommand::OpenTranslateToProtein, &state));
        apply(AppCommand::OpenReverseTranslate, &mut state, &TestBio).unwrap();
        assert!(state.reverse_dialog.is_some(), "it opens with nothing open");
        state.reverse_dialog = None;

        // DNA: translate to protein; reverse translation still opens (its single-protein choice is grayed).
        open_fixture(&mut state);
        assert!(is_enabled(&AppCommand::OpenTranslateToProtein, &state));
        assert!(is_enabled(&AppCommand::OpenReverseTranslate, &state));
        assert!(is_enabled(&AppCommand::OpenDigestDialog, &state));

        // A protein: the other way round, and nothing about sites, primers or frames.
        apply(
            AppCommand::Viewer(ViewerRequest::New {
                circular: false,
                name: Some("prot".into()),
                protein: true,
            }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(active_is_protein(&state));
        assert!(is_enabled(&AppCommand::OpenReverseTranslate, &state));
        assert!(!is_enabled(&AppCommand::OpenTranslateToProtein, &state));
        for cmd in [
            AppCommand::OpenDigestDialog,
            AppCommand::DigestShown,
            AppCommand::OpenPrimerDialog(crate::inspector::PrimerMode::Add),
            AppCommand::ToggleOrfs,
            AppCommand::OpenSiteClean,
            AppCommand::OpenEnzymes,
        ] {
            assert!(!is_enabled(&cmd, &state), "{cmd:?}");
        }
        // Reverse-complement is a DNA verb too.
        assert!(!is_enabled(
            &AppCommand::Viewer(ViewerRequest::ReverseComplement {
                start: 0,
                end: 1,
                target: seqforge_core::Target::active()
            }),
            &state
        ));
    }

    #[test]
    fn display_numbering_switches_a_protein_views_antibody_numbers() {
        let mut state = AppState::default();
        apply(
            AppCommand::Viewer(ViewerRequest::New {
                circular: false,
                name: Some("fc".into()),
                protein: true,
            }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        let vid = state.workspace.active_view.unwrap();
        let set = |state: &mut AppState, mode: &str| {
            apply(crate::menus::set_numbering(mode), state, &TestBio)
        };
        // Off by default; `eu` turns it on and the response says so.
        assert_eq!(state.seq_views.get_or_default(vid).numbering, crate::viewer::NumberingMode::Off);
        let Some(seqforge_core::ViewerResponse::Display { numbering, .. }) = set(&mut state, "eu").unwrap() else {
            panic!("expected a Display response")
        };
        assert_eq!(numbering, "eu");
        assert_eq!(state.seq_views.get(vid).unwrap().numbering, crate::viewer::NumberingMode::Eu);
        // Other layers are untouched by a numbering-only call.
        let Some(seqforge_core::ViewerResponse::Display { numbering, .. }) = set(&mut state, "OFF").unwrap() else {
            panic!()
        };
        assert_eq!(numbering, "off");
        // A scheme that is not built says so, and changes nothing.
        set(&mut state, "eu").unwrap();
        let err = set(&mut state, "wolfguy").unwrap_err().to_string();
        assert!(err.contains("unknown numbering"), "{err}");
        assert_eq!(state.seq_views.get(vid).unwrap().numbering, crate::viewer::NumberingMode::Eu);
        // New views start with the setting.
        state.seq_views.set_default_numbering(crate::viewer::NumberingMode::Eu);
        assert_eq!(state.seq_views.get_or_default(seqforge_core::ViewId(999)).numbering, crate::viewer::NumberingMode::Eu);
    }

    #[test]
    fn translating_a_dna_selection_opens_a_protein_tab() {
        let mut state = AppState::default();
        apply(AppCommand::OpenFile(fixture()), &mut state, &TestBio).unwrap();
        apply(
            AppCommand::Viewer(ViewerRequest::TranslateToDocument {
                start: Some(0),
                end: Some(30),
                strand: "+".into(),
                frame: 1,
                to_stop: false,
                name: Some("first ten".into()),
                out: None,
                target: seqforge_core::Target::active(),
            }),
            &mut state,
            &TestBio,
        )
        .unwrap();
        assert!(active_is_protein(&state));
        let vid = state.workspace.active_view.unwrap();
        assert!(
            state
                .dock_state
                .find_tab(&crate::tabs::Tab::View(vid))
                .is_some(),
            "the protein is docked as a tab"
        );
    }
}
