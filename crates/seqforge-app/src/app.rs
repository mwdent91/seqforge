use std::path::PathBuf;
use std::sync::mpsc;

use egui_dock::{DockArea, DockState, Style};
use seqforge_core::{
    BioOps, DispatchError, Selection, Target, ViewId, ViewSelection, ViewerRequest, ViewerResponse,
};

use std::sync::Arc;

use crate::browser::BrowserState;
use crate::command::{self, AppCommand, PendingCommand};
use crate::config::Config;
use crate::event::{AppEvent, EventLog, EventSink};
use crate::focus::{FocusScope, FocusState};
use crate::keymap;
use crate::menus;
use crate::minimap::MiniMap;
use crate::overlay::OverlayStack;
use crate::persistence::{self, PersistedSession};
use crate::socket::{self, SocketRequest};
use crate::tabs::{Tab, TabViewer};
use crate::terminal::TerminalPane;
use seqforge_session::Workspace;

pub(crate) const MAX_RECENT: usize = 10;
/// eframe storage key for the [`PersistedSession`] blob. Stage 2.5e
/// replaces the full-`AppState` round-trip; everything else is
/// rebuilt fresh each launch.
const SESSION_KEY: &str = "seqforge_session_v1";
/// eframe storage key for the folders pinned in the open/save dialogs.
const PINS_KEY: &str = "file_dialog_pins_v1";

/// Upper bound (bp) for showing a melting temperature on a selection. The
/// nearest-neighbor Tm is a two-state *oligo* model (SantaLucia NN); beyond
/// typical oligo lengths — long primers with 5' tails top out around here — the
/// number stops being physically meaningful, so we show %GC alone. It also keeps
/// the per-frame status-bar compute bounded on large selections.
const MAX_SELECTION_TM_BP: usize = 120;

/// QC for a selected nucleotide region, for the status-bar readout (Phase 0.5):
/// `(%GC, Some(Tm °C))`. %GC is meaningful at any length; the nearest-neighbor
/// Tm is shown only for oligo-length selections (`2..=MAX_SELECTION_TM_BP`),
/// otherwise `None`. Returns `None` for an empty or non-UTF-8 region.
///
/// Reaches the vendored seqfold engine through `seqforge-bio`'s thin `tm`/`gc`
/// surface (`bio → thermo`); the same computation backs the future primer
/// dialog's QC panel. Pure — unit-tested below.
/// The status bar's description of a selection (a range, not a caret): where it runs and how many
/// bases it covers. One that runs through the origin (an inverted selection, an Alt-click) is the
/// long way round, so its length is the bases it covers, not the stretch between its two ends.
fn selection_status(sel: seqforge_core::Selection, seq_len: usize) -> String {
    let span = sel.to_span(seq_len);
    // 1-based and inclusive, like `pos` and the ruler.
    if span.len >= seq_len {
        format!("sel all  ({} bp)", span.len)
    } else if span.wraps(seq_len) {
        let end = span.end(seq_len);
        format!("sel {}–{} through the origin  ({} bp)", span.start + 1, if end == 0 { seq_len } else { end }, span.len)
    } else {
        format!("sel {}–{}  ({} bp)", span.start + 1, span.start + span.len, span.len)
    }
}

fn selection_qc(region: &[u8]) -> Option<(f64, Option<f64>)> {
    if region.is_empty() {
        return None;
    }
    let region = std::str::from_utf8(region).ok()?;
    let gc = seqforge_bio::gc(region);
    let tm = if (2..=MAX_SELECTION_TM_BP).contains(&region.len()) {
        seqforge_bio::tm(region).ok()
    } else {
        None
    };
    Some((gc, tm))
}

// ── AppState ──────────────────────────────────────────────────────────────────

/// Runtime app state. **Not serializable** — Stage 2.5e moved
/// persistence out to [`PersistedSession`] (path-keyed), which is
/// captured at save and replayed at load. See `persistence.rs` for
/// the design rationale.
pub struct AppState {
    pub dock_state: DockState<Tab>,
    pub browser: BrowserState,
    /// Workspace = view storage + buffer store + active-view bookkeeping.
    pub workspace: Workspace,
    /// Per-view sequence-viewer render caches, keyed by `ViewId`. Held here
    /// rather than on `Workspace` because a `SequenceView` is egui geometry
    /// and the workspace is headless session state (ROADMAP decision 27).
    /// Entries are minted on first paint and pruned when a view closes.
    pub seq_views: crate::viewer::SeqViewCache,
    /// Recently opened files (most-recent first, max 10). Restored from
    /// [`PersistedSession::recent_files`] on launch; saved back on exit.
    pub recent_files: Vec<PathBuf>,
    /// Queue of commands waiting to be applied this frame. Every menu,
    /// hotkey, bar, socket, and pane-click handler pushes into this and
    /// `update()` drains it through `command::apply` exactly once per
    /// frame. See `docs/focus-refactor.md` §2 for the lifecycle.
    pub pending_commands: Vec<PendingCommand>,
    /// Live terminal pane (egui_term + PTY). Initialized in SeqForgeApp::new.
    pub terminal: Option<TerminalPane>,
    /// Receiver for requests arriving via the local socket (Unix domain
    /// socket on macOS/Linux; named pipe on Windows).
    pub socket_rx: Option<mpsc::Receiver<SocketRequest>>,
    /// RAII guard that removes the Unix socket file when `AppState` is
    /// dropped (no-op for Windows named pipes). The listener thread also
    /// cleans up on accept error, but it doesn't run on normal
    /// window-close exit — this guard covers that path. Tier 1 #4.
    pub socket_guard: Option<crate::socket::SocketGuard>,
    pub(crate) toasts: egui_notify::Toasts,
    /// All transient UI (Find/GoTo bars, file dialog, CLI status).
    /// See `docs/focus-refactor.md` §2.5.
    pub overlays: OverlayStack,
    /// Active pane + key-context stack. See `docs/focus-refactor.md` §2.1.
    /// Not persisted — startup always begins on `FocusScope::Terminal`.
    pub focus: FocusState,
    /// Snapshot of `focus.scope` taken when the overlay stack
    /// transitioned from empty → non-empty (e.g. user pressed ⌘F).
    /// Restored when the stack goes back to empty so closing the bar
    /// returns the user to the pane they were on. `None` whenever no
    /// overlay is active.
    pub focus_before_overlay: Option<crate::focus::FocusScope>,
    /// Producer side of the event bus. `apply()` emits through here.
    pub events: EventSink,
    /// Consumer side of the event bus. Drained into [`event_log`]
    /// once per frame.
    pub event_rx: Option<mpsc::Receiver<AppEvent>>,
    /// Bounded ring of recent events. Read by the status bar today;
    /// future panels/plugins will subscribe via their own receivers.
    pub event_log: EventLog,
    /// Minimap sidebar panel rendered below the file browser.
    pub minimap: MiniMap,
    /// Per-file UI state (selection, scroll) keyed by source path.
    /// Loaded from [`PersistedSession::file_state`] at launch and
    /// consumed when a file's `View` is first created (then dropped
    /// from the map). New saves capture the *current* view state, not
    /// this restore buffer.
    pub pending_file_state: std::collections::HashMap<PathBuf, crate::persistence::FileState>,
    /// User configuration (settings + theme + key overrides). Loaded
    /// from disk in `SeqForgeApp::new`; can be re-read at runtime via
    /// the `ReloadConfig` command. Wrapped in `Arc` so widgets cheaply
    /// clone a per-frame reference.
    pub config: Arc<Config>,
    /// The config epoch whose interface colors are installed in egui (`None`
    /// until the first frame), so a reload re-applies them exactly once.
    pub interface_epoch: Option<u64>,
    /// The widget that had keyboard focus when the previous frame began (see
    /// [`crate::tab_select`]).
    pub tab_select: crate::tab_select::TabSelect,
    /// Clipboard cache for Cut/Copy/Paste. The OS clipboard is authoritative;
    /// this holds the rich [`seqforge_core::SeqSlice`] only while pasteboard
    /// generation still shows we own the last write. See [`crate::clipboard`].
    pub(crate) clipboard: crate::clipboard::ClipboardState,
    /// Set while a Save-As file dialog is open, naming the view to write on
    /// pick. Discriminates the save-mode dialog from an open-mode one in the
    /// shared file-dialog pick handler. Cleared on pick or cancel.
    pub(crate) pending_save_as: Option<ViewId>,
    /// The check for a newer SeqForge release (Help → Check for Updates…).
    pub(crate) update: crate::update_check::UpdateCheck,
    /// Set while the Save dialog for an alignment is open: which alignment, and in what
    /// format (`sfaln`, `fasta`, `clustal`). Cleared on pick or cancel.
    pub(crate) pending_align_save: Option<(seqforge_core::AlignId, String)>,
    /// The open peptides (the peptide editor's tabs) and the tables behind its menus.
    pub(crate) peptides: crate::peptide_tab::Peptides,
    /// The peptide whose tab is in front (the right-hand pane shows its properties).
    pub(crate) pane_peptide: Option<u64>,
    /// Set while the Save dialog for a peptide is open.
    pub(crate) pending_peptide_save: Option<u64>,
    /// Revert to Saved was asked on a peptide with unsaved changes: the confirm is up for it.
    pub(crate) pending_peptide_revert: Option<u64>,
    /// The next Save dialog writes every open peptide to one file.
    pub(crate) pending_peptide_pack: bool,
    /// A file of several peptides waiting for the user to unpack it or open them all.
    pub(crate) peptide_unpack: Option<crate::peptide_unpack::PeptideUnpack>,
    /// Peptides that did not read, listed in a window until it is closed.
    pub(crate) peptide_problems: Option<crate::peptide_unpack::Problems>,
    /// Tools → Peptide library.
    pub(crate) peptide_dialog: Option<crate::peptide_library_dialog::PeptideLibraryDialog>,
    /// Per-alignment caches for the alignment tabs.
    pub(crate) align_views: crate::alignment_view::AlignViews,
    /// A save to FASTA that would drop features/primers, waiting on the user's
    /// choice (see [`crate::command::FastaSavePrompt`]).
    pub(crate) pending_fasta_save: Option<crate::command::FastaSavePrompt>,
    /// Set when a file dialog was opened for an assembly-workbench flow (add a
    /// file source to a bin, save/load a recipe). Routes the dialog's pick in the
    /// shared handler; cleared on pick or cancel.
    pub(crate) pending_recipe_dialog: Option<crate::command::assembly::RecipeDialog>,
    /// Per-recipe combo checkbox selection for the workbench Run subset.
    /// Absent = default (all join-compatible combos). Cleared on recipe edit/load.
    pub(crate) recipe_combo_selection:
        std::collections::HashMap<seqforge_core::RecipeId, std::collections::HashSet<usize>>,
    /// Per-recipe informational fidelity dataset (session only — not recipe IR).
    /// `None` / absent = Off.
    pub(crate) recipe_fidelity:
        std::collections::HashMap<seqforge_core::RecipeId, Option<seqforge_bio::FidelityDataset>>,
    /// Set by `AppCommand::Quit`; the update loop reads it and routes an app
    /// quit through the same dirty-buffer intercept as an OS window close.
    pub(crate) quit_requested: bool,
    /// A peptide or alignment with unsaved changes the user is being asked about (and whether
    /// the question is for quitting rather than closing its tab).
    pub(crate) unsaved_prompt: Option<(crate::command::UnsavedDoc, bool)>,
    /// Last window title sent via `ViewportCommand::Title`, so the dirty-`*`
    /// title is refreshed only when it actually changes (not every frame).
    pub(crate) last_title: Option<String>,
    /// Set once a dirty-quit has been confirmed/cleared, so the OS close is
    /// allowed to proceed on the next `close_requested` without re-prompting.
    pub(crate) allow_close: bool,
    /// Inspector pane state (memoized primer projection for the active view).
    /// Refreshed once per frame before the dock renders. Singleton — holds no
    /// `ViewId`; reads whatever view is active.
    pub(crate) inspector: crate::inspector::InspectorState,
    /// Workbench shell region visibility (native panels — decision 19). The
    /// editor `CentralPanel` is always present; these gate the surrounding
    /// regions. Sizes are owned by egui's per-panel memory.
    pub(crate) show_inspector: bool,
    pub(crate) show_terminal: bool,
    pub(crate) show_files: bool,
    /// Minimap overview visibility. Independent of `show_inspector`: the two
    /// share the right column as sibling panels (Inspector fills, Minimap is the
    /// sized bottom strip) and either can be shown alone.
    pub(crate) show_minimap: bool,
    /// The Settings dialog (Edit → Settings…) while open. Holds the pending,
    /// not-yet-applied draft; `ApplySettings` is what writes it to disk.
    pub(crate) settings_dialog: Option<crate::settings_dialog::SettingsDialog>,
    /// The configs the open files are drawn with when they carry a look of their own.
    pub(crate) look_cache: crate::file_look::LookCache,
    /// Tools → Remove Restriction Sites… (which enzymes, preserve the protein).
    pub(crate) site_clean_dialog: Option<crate::site_clean_dialog::SiteCleanDialog>,
    /// The results of the last clean-up.
    pub(crate) site_clean_report: Option<crate::site_clean_dialog::SiteCleanReport>,
    /// Features → Edit Feature Kinds… (the kind registry).
    pub(crate) feature_kinds_dialog: Option<crate::feature_kinds_dialog::FeatureKindsDialog>,
    pub(crate) liability_dialog: Option<crate::liability_dialog::LiabilityDialog>,
    pub(crate) motif_dialog: Option<crate::motif_dialog::MotifDialog>,
    pub(crate) region_dialog: Option<crate::region_dialog::RegionDialog>,
    pub(crate) new_doc_dialog: Option<crate::new_doc_dialog::NewDocDialog>,
    /// File → Open from Benchling…: the registry ID prompt.
    pub(crate) benchling_dialog: Option<crate::benchling_dialog::BenchlingDialog>,
    /// File → Open from UniProt… / Open from NCBI…: the accession prompt.
    pub(crate) accession_dialog: Option<crate::accession_dialog::AccessionDialog>,
    /// Tools → BLAST…
    pub(crate) blast_dialog: Option<crate::blast_dialog::BlastDialog>,
    /// The BLAST searches of this run, one per BLAST tab.
    pub(crate) blast_jobs: crate::blast_tab::BlastJobs,
    pub(crate) fc_mutations_dialog: Option<crate::fc_mutations_dialog::FcMutationsDialog>,
    /// Tools → Reformat Antibody…
    pub(crate) reformat_dialog: Option<crate::reformat_dialog::ReformatDialog>,
    /// Features → Common Features… (detect / browse / add).
    pub(crate) common_features_dialog: Option<crate::common_features_dialog::CommonFeaturesDialog>,
    pub(crate) common_primers_dialog: Option<crate::common_primers_dialog::CommonPrimersDialog>,
    pub(crate) primer_dialog: Option<crate::inspector::PrimerDialog>,
    /// Features -> Delete Features... and Primers -> Delete Primers... (mass delete); one
    /// independent dialog per kind.
    pub(crate) delete_features_dialog: Option<crate::inspector::BulkDeleteDialog>,
    pub(crate) delete_primers_dialog: Option<crate::inspector::BulkDeleteDialog>,
    pub(crate) orf_dialog: Option<crate::orf_dialog::OrfDialog>,
    pub(crate) enzyme_sets_dialog: Option<crate::enzyme_dialogs::EnzymeSetsDialog>,
    pub(crate) digest_dialog: Option<crate::enzyme_dialogs::DigestDialog>,
    pub(crate) align_dialog: Option<crate::align_dialog::AlignDialog>,
    /// Tools → Reverse Translate… (protein → DNA) and Translate to Protein… (DNA → protein).
    pub(crate) reverse_dialog: Option<crate::protein_dialogs::ReverseDialog>,
    /// The Design Primers wizard.
    pub(crate) primer_design_dialog: Option<crate::primer_design_dialog::PrimerDesignDialog>,
    /// The Assembly Wizard.
    pub(crate) assembly_wizard: Option<crate::assembly_wizard::AssemblyWizard>,
    /// The CDR Graft wizard.
    pub(crate) graft_wizard: Option<crate::graft_wizard::GraftWizard>,
    /// The Library Generator wizard (Tools menu), while open.
    pub(crate) library_wizard: Option<crate::library_wizard::LibraryWizard>,
    /// The alignment whose tab was last in front (the Inspector's Alignment tab follows it);
    /// cleared when a sequence tab comes to the front.
    pub(crate) pane_alignment: Option<seqforge_core::AlignId>,
    /// Which of Inspector and Minimap were showing when the right-hand pane was minimized.
    pub(crate) hidden_right: Option<(bool, bool)>,
    /// The per-protein table a batch reverse translation ends in.
    pub(crate) reverse_report: Option<crate::protein_dialogs::ReverseReport>,
    pub(crate) translate_dialog: Option<crate::protein_dialogs::TranslateDialog>,
}

/// The file extension an alignment saved in `format` gets.
pub(crate) fn alignment_extension(format: &str) -> &'static str {
    match format {
        "fasta" => "fasta",
        "genbank" => "gb",
        "clustal" => "aln",
        _ => seqforge_bio::ALIGNMENT_EXTENSION,
    }
}

/// `path` with the extension of `format` when the name was typed without one.
fn with_alignment_extension(path: std::path::PathBuf, format: &str) -> std::path::PathBuf {
    if path.extension().is_none() {
        path.with_extension(alignment_extension(format))
    } else {
        path
    }
}

/// The enzyme catalog (name + Type IIs / overhang), built once, for the Digest dialog.
fn enzyme_catalog() -> &'static [seqforge_bio::EnzymeSpec] {
    static CATALOG: std::sync::OnceLock<Vec<seqforge_bio::EnzymeSpec>> = std::sync::OnceLock::new();
    CATALOG.get_or_init(seqforge_bio::enzyme_catalog)
}

impl AppState {
    /// The open documents (one per buffer, in view order) for the Align dialog.
    pub(crate) fn open_documents(&self) -> Vec<crate::align_dialog::DocChoice> {
        let mut views: Vec<_> = self.workspace.views.values().collect();
        views.sort_by_key(|v| v.id.0);
        let mut out: Vec<crate::align_dialog::DocChoice> = Vec::new();
        for v in views {
            if out.iter().any(|d| d.buffer == v.buffer_id.0) {
                continue;
            }
            if let Some(arc) = self.workspace.buffers.get(v.buffer_id)
                && let Ok(buf) = arc.read()
            {
                out.push(crate::align_dialog::DocChoice {
                    buffer: v.buffer_id.0,
                    name: seqforge_session::display_name(&buf),
                    length: buf.len(),
                    protein: buf.molecule.is_protein(),
                    circular: buf.is_circular(),
                });
            }
        }
        out
    }

    /// Push config-derived defaults into the per-view caches. Call after any
    /// load or reload of `config`. Only views that haven't painted yet pick up
    /// new translation defaults; open views keep their own toggles.
    pub(crate) fn sync_config_defaults(&mut self) {
        let t = &self.config.settings.translation;
        self.seq_views
            .set_default_translation(crate::viewer::TranslationDisplay {
                show_cds: t.show_cds,
                show_runon: t.continue_to_stop,
                orf_min_aa: t.min_orf_aa,
                show_orfs: t.show_orfs,
                orf_stop_to_stop: t.orf_stop_to_stop,
                orf_forward_only: t.orf_forward_only,
                ..Default::default()
            });
        // New protein views start with the numbering Settings → Protein says.
        self.seq_views.set_default_numbering(
            crate::viewer::NumberingMode::parse(&self.config.settings.protein.numbering.default_mode)
                .unwrap_or_default(),
        );
        // New alignments are drawn the way Settings → Alignment says.
        let a = &self.config.settings.alignment;
        self.workspace.alignment_defaults = (a.view(), a.consensus());
    }

    /// Split off the two borrows the headless write path needs: the workspace it
    /// mutates, and a [`Host`](seqforge_session::Host) for the things it cannot
    /// do itself. Disjoint fields, so both can be held at once.
    pub fn session(&mut self) -> (&mut Workspace, crate::clipboard::AppHost<'_>) {
        let AppState {
            workspace,
            toasts,
            clipboard,
            ..
        } = self;
        (workspace, crate::clipboard::AppHost { toasts, clipboard })
    }
}

impl Default for AppState {
    fn default() -> Self {
        // Stub layout: SeqForgeApp::new populates the real splits via
        // rebuild_default_dock once the user config is loaded.
        let dock_state = DockState::new(vec![Tab::Welcome]);

        let (events, event_rx) = EventSink::channel();
        Self {
            dock_state,
            browser: BrowserState::default(),
            workspace: Workspace::default(),
            seq_views: Default::default(),
            recent_files: Vec::new(),
            pending_commands: Vec::new(),
            terminal: None,
            socket_rx: None,
            socket_guard: None,
            toasts: egui_notify::Toasts::default(),
            overlays: OverlayStack::default(),
            focus: FocusState::new(),
            focus_before_overlay: None,
            events,
            event_rx: Some(event_rx),
            event_log: EventLog::default(),
            minimap: MiniMap::default(),
            pending_file_state: std::collections::HashMap::new(),
            config: Arc::new(Config::default()),
            interface_epoch: None,
            tab_select: Default::default(),
            clipboard: crate::clipboard::ClipboardState::default(),
            pending_save_as: None,
            update: Default::default(),
            pending_align_save: None,
            peptides: Default::default(),
            pane_peptide: None,
            pending_peptide_save: None,
            pending_peptide_revert: None,
            pending_peptide_pack: false,
            peptide_unpack: None,
            peptide_problems: None,
            peptide_dialog: None,
            align_views: Default::default(),
            pending_fasta_save: None,
            pending_recipe_dialog: None,
            recipe_combo_selection: std::collections::HashMap::new(),
            recipe_fidelity: std::collections::HashMap::new(),
            quit_requested: false,
            unsaved_prompt: None,
            last_title: None,
            allow_close: false,
            inspector: crate::inspector::InspectorState::default(),
            show_inspector: true,
            show_terminal: true,
            show_files: true,
            show_minimap: true,
            settings_dialog: None,
            look_cache: Default::default(),
            common_features_dialog: None,
            common_primers_dialog: None,
            primer_dialog: None,
            delete_features_dialog: None,
            delete_primers_dialog: None,
            orf_dialog: None,
            enzyme_sets_dialog: None,
            digest_dialog: None,
            align_dialog: None,
            reverse_dialog: None,
            primer_design_dialog: None,
            assembly_wizard: None,
            graft_wizard: None,
            library_wizard: None,
            pane_alignment: None,
            hidden_right: None,
            reverse_report: None,
            translate_dialog: None,
            feature_kinds_dialog: None,
            liability_dialog: None,
            motif_dialog: None,
            region_dialog: None,
            new_doc_dialog: None,
            benchling_dialog: None,
            accession_dialog: None,
            blast_dialog: None,
            blast_jobs: Default::default(),
            fc_mutations_dialog: None,
            reformat_dialog: None,
            site_clean_dialog: None,
            site_clean_report: None,
        }
    }
}

/// Restore a previously-saved session into `state`: rebuild dock
/// layout from the snapshot, eagerly open each persisted file path
/// into the corresponding leaf, and stash per-file UI state so each
/// new `View` picks it up.
///
/// Errors at any step degrade gracefully: a malformed snapshot falls
/// back to the default layout; an OpenFile failure (file moved /
/// deleted) drops just that file. No panics; no orphan tabs possible
/// because `Tab::View(_)` ids are minted fresh during this replay,
/// never persisted.
fn restore_session(state: &mut AppState, session: PersistedSession, bio: &dyn BioOps) {
    state.recent_files = session.recent_files;
    state.pending_file_state = session.file_state;
    state.browser.recent_folders = session.browser_recent_folders;
    state.browser.hide_extensions = session.browser_hide_extensions;
    state.browser.sort = session.browser_sort;
    state.browser.sort_descending = session.browser_sort_descending;
    state.browser.group_by_type = session.browser_group_by_type;
    // The Files pane opens on the folder it was last showing (if it is still there).
    if let Some(root) = session.browser_root.filter(|p| p.is_dir()) {
        state.browser.root = Some(root);
        state.browser.expanded = session
            .browser_expanded
            .into_iter()
            .filter(|p| p.is_dir())
            .collect();
    }

    // Flat workbench layout (decision 19): restore panel visibility, then reopen
    // the persisted documents as tabs in a fresh center dock.
    let wb = session.workbench;
    state.show_files = wb.show_files;
    state.show_terminal = wb.show_terminal;
    state.show_inspector = wb.show_inspector;
    state.show_minimap = wb.show_minimap;

    let mut view_ids: Vec<seqforge_core::ViewId> = Vec::new();
    let mut align_ids: Vec<seqforge_core::AlignId> = Vec::new();
    let mut peptide_ids: Vec<u64> = Vec::new();
    for path in &wb.open_paths {
        // A saved peptide reopens from its `.sfpep` file.
        if crate::peptide_tab::is_peptide_path(path) {
            match state.peptides.open(path) {
                Ok(id) => peptide_ids.push(id),
                Err(e) => eprintln!("[seqforge] restore: failed to reopen {path:?}: {e}"),
            }
            continue;
        }
        // A saved alignment reopens from its `.sfaln` file, as it was.
        if seqforge_bio::AlignmentDoc::is_alignment_path(path) {
            match seqforge_session::align::open_file(&mut state.workspace, path) {
                Ok(id) => align_ids.push(id),
                Err(e) => eprintln!("[seqforge] restore: failed to reopen {path:?}: {e}"),
            }
            continue;
        }
        match state.workspace.open_path(path, bio) {
            Ok(vid) => {
                if let Some(fs) = state.pending_file_state.remove(path) {
                    if let Some(view) = state.workspace.view_mut(vid) {
                        view.selection = fs.selection.map_or(
                            ViewSelection::Text(Selection::cursor(0)),
                            ViewSelection::Text,
                        );
                        view.scroll_pos = fs.scroll_pos;
                    }
                }
                view_ids.push(vid);
            }
            Err(e) => eprintln!("[seqforge] restore: failed to reopen {path:?}: {e}"),
        }
    }

    if view_ids.is_empty() {
        let tabs: Vec<Tab> = align_ids
            .iter()
            .copied()
            .map(Tab::Alignment)
            .chain(peptide_ids.iter().copied().map(Tab::Peptide))
            .collect();
        state.dock_state = DockState::new(if tabs.is_empty() { vec![Tab::Welcome] } else { tabs });
        return;
    }

    let tabs = view_ids
        .iter()
        .copied()
        .map(Tab::View)
        .chain(align_ids.iter().copied().map(Tab::Alignment))
        .chain(peptide_ids.iter().copied().map(Tab::Peptide))
        .collect();
    state.dock_state = DockState::new(tabs);
    let active = wb.active.min(view_ids.len() - 1);
    let vid = view_ids[active];
    if let Some(loc) = state.dock_state.find_tab(&Tab::View(vid)) {
        state.dock_state.set_active_tab(loc);
    }
    state.workspace.focus_view(vid);
    state.focus.set_scope(FocusScope::View(vid));
}

/// Reset the dock to a fresh Welcome placeholder (the shell regions are native
/// panels — decision 19). Called on first launch (no saved session) and by
/// `AppCommand::ResetLayout`.
pub(crate) fn rebuild_default_dock(dock: &mut DockState<Tab>, _cfg: &Config) {
    // Files / Terminal / Inspector are native panels now (decision 19). The dock
    // holds only the center View tabs — a lone Welcome placeholder until a file
    // opens (Phase d moves the empty-state onto the CentralPanel directly).
    *dock = DockState::new(vec![Tab::Welcome]);
}

/// A click anywhere in a Files-sidebar sub-region focuses the Browser pane —
/// the native-panel equivalent of the old dock leaf-click → `FocusPane`.
fn focus_files_on_click(ui: &egui::Ui, focus: &FocusState, pending: &mut Vec<PendingCommand>) {
    if ui.rect_contains_pointer(ui.max_rect())
        && ui.ctx().input(|i| i.pointer.any_pressed())
        && focus.scope != FocusScope::Browser
    {
        pending.push((AppCommand::FocusPane(FocusScope::Browser), None));
    }
}

// ── SeqForgeApp ───────────────────────────────────────────────────────────────

pub struct SeqForgeApp {
    state: AppState,
}

impl SeqForgeApp {
    /// `files` are opened after the restored session (command-line arguments, e.g.
    /// from `seqforge gui FILE...`); they become tabs like any other open.
    pub fn new(cc: &eframe::CreationContext<'_>, files: Vec<PathBuf>) -> Self {
        // Merge the Phosphor icon font into egui's defaults so UI glyphs (remove
        // ✕, delete trash, …) render — the bundled font lacks them (they tofu'd).
        cc.egui_ctx.set_fonts(crate::fonts::definitions());

        let mut state = AppState {
            clipboard: crate::clipboard::ClipboardState::for_gui(),
            ..AppState::default()
        };
        let (config, cfg_warnings) = Config::load();
        state.config = config;
        state.sync_config_defaults();
        // New views open with the user's default enzyme set from `enzymes.toml`.
        state
            .workspace
            .set_enzyme_lists_path(Some(seqforge_session::enzyme_lists::default_path()));
        // The `config-*` verbs (reachable over the socket) edit the same files the
        // Settings dialog does.
        state
            .workspace
            .set_config_dir(Some(seqforge_session::config_dir()));
        // The settings tables (liabilities, motifs, mutations, residues, ...) are CSV files in the
        // install directory's `data` folder.
        state.workspace.set_data_dir(Some(seqforge_session::tables::data_dir()));
        // The reference constant regions the numbering finds isotypes by: the user's table.
        if let Err(e) = seqforge_session::constant_refs::sync(&state.workspace) {
            state.toasts.warning(e.to_string());
        }
        // The feature-kind verbs edit the same table the app loads its colors from.
        state
            .workspace
            .set_feature_kinds_path(Some(seqforge_session::feature_kinds::default_path()));
        // The common-features verbs add to the user's own library in the same
        // config directory.
        state
            .workspace
            .set_common_features_path(Some(seqforge_session::common_features::default_path()));
        state
            .workspace
            .set_common_primers_path(Some(seqforge_session::common_primers::default_path()));
        // Write the table files that are missing (an existing file is never touched).
        seqforge_session::config_csv::ensure_all(&state.workspace);
        for w in cfg_warnings {
            state.toasts.warning(w);
        }
        // If no saved session restores the layout below, rebuild the
        // default dock using the *user-configured* split fractions so a
        // first launch honours `[layout]` overrides.
        rebuild_default_dock(&mut state.dock_state, &state.config);

        // Stage 2.5e: dock_state is no longer persisted as raw egui_dock
        // state; we save/load a path-keyed `PersistedSession` blob and
        // rebuild the dock fresh each launch. This eliminates the
        // ViewId-orphan class of bugs by construction.
        if let Some(pins) = cc
            .storage
            .and_then(|s| eframe::get_value::<Vec<std::path::PathBuf>>(s, PINS_KEY))
        {
            egui_file_dialog::set_shared_pinned_folders(pins);
        }
        if let Some(session) = cc
            .storage
            .and_then(|s| eframe::get_value::<PersistedSession>(s, SESSION_KEY))
        {
            restore_session(&mut state, session, &seqforge_session::Bio);
        }

        // ── PTY environment + socket listener ─────────────────────────────────
        // Sequencing is load-bearing: in Rust 2024 `std::env::set_var` is
        // unsafe because env mutation while another thread exists is UB. So
        // we (1) decide the socket path, (2) install all env vars on the
        // main thread, (3) THEN spawn the listener thread. See
        // `terminal::install_pty_env`.
        //
        // Transport is a local socket on every OS (Unix domain socket on
        // macOS/Linux; named pipe on Windows) — same JSON-RPC wire format.
        {
            let socket_path = socket::socket_path();
            crate::terminal::install_pty_env(Some(&socket_path));

            match socket::start_socket_listener(socket_path.clone(), cc.egui_ctx.clone()) {
                Ok(rx) => {
                    state.socket_rx = Some(rx);
                    state.socket_guard = Some(socket::SocketGuard::new(socket_path));
                }
                Err(e) => {
                    eprintln!("[seqforge] socket init failed: {e}");
                }
            }
        }

        state.terminal =
            TerminalPane::new(cc.egui_ctx.clone(), &state.config.settings.terminal.shell)
                .map_err(|e| eprintln!("[seqforge] terminal init failed: {e}"))
                .ok();

        // Command-line files open through the normal applier on the first frame,
        // after the restored tabs, so each gets its usual tab + error toast.
        for path in files {
            let path = std::path::absolute(&path).unwrap_or(path);
            state
                .pending_commands
                .push((AppCommand::OpenFile(path), None));
        }

        // Quietly ask GitHub whether a newer release is out (release builds only; after the
        // environment set-up above, which must happen before other threads start).
        state.update.start(false, &cc.egui_ctx);

        Self { state }
    }

    /// Render the Phase 14 feature/translation modal windows (centered egui
    /// Windows, mirroring the CLI-install status window). Each collects at most
    /// one command per frame and enqueues it through the single applier.
    /// The "Multi-sequence FASTA" prompt (see `overlay::UnpackFasta`): shows what the
    /// file holds, lets you pick where to unpack it, and confirms or cancels.
    fn show_unpack_modal(&mut self, ctx: &egui::Context) {
        let mut confirm: Option<(PathBuf, PathBuf, String)> = None;
        let mut cancel = false;
        if let Some(u) = self.state.overlays.unpack_fasta_mut() {
            // The folder picker, while open (Browse…) — it chooses the location.
            if let Some(dialog) = &mut u.dialog {
                dialog.update(ctx);
                if let Some(picked) = dialog.picked() {
                    u.location = picked.display().to_string();
                    u.dialog = None;
                } else if matches!(
                    dialog.state(),
                    egui_file_dialog::DialogState::Closed
                        | egui_file_dialog::DialogState::Cancelled
                ) {
                    u.dialog = None;
                }
            }
            // The folder picker would open under this dialog, so the prompt waits while it is up.
            if u.dialog.is_some() {
                return;
            }
            let mut open = true;
            crate::modal::window(ctx, "Multi-sequence FASTA")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    let file = u
                        .source
                        .file_name()
                        .map(|n| n.to_string_lossy().into_owned())
                        .unwrap_or_else(|| u.source.display().to_string());
                    ui.label(
                        egui::RichText::new(format!("{file} holds {} sequences.", u.count))
                            .strong(),
                    );
                    ui.label(
                        "SeqForge opens one sequence per file. Unpack it into a folder of \
                         separate FASTA files, named by their headers.",
                    );
                    ui.add_space(4.0);
                    for n in &u.names {
                        ui.monospace(format!("  {n}"));
                    }
                    if u.count > u.names.len() {
                        ui.weak(format!("  \u{2026} and {} more", u.count - u.names.len()));
                    }
                    ui.add_space(6.0);

                    let default_folder = seqforge_bio::unpack_folder_name(&u.source, None);
                    egui::Grid::new("unpack_fasta_fields")
                        .num_columns(2)
                        .spacing([10.0, 6.0])
                        .show(ui, |ui| {
                            ui.label("Location");
                            ui.horizontal(|ui| {
                                ui.add(
                                    egui::TextEdit::singleline(&mut u.location)
                                        .desired_width(300.0)
                                        .hint_text("folder"),
                                );
                                if ui.button("Browse\u{2026}").clicked() {
                                    let mut d = egui_file_dialog::FileDialog::new()
                                        .initial_directory(PathBuf::from(&u.location));
                                    d.pick_directory();
                                    u.dialog = Some(d);
                                }
                            });
                            ui.end_row();
                            ui.label("Subfolder");
                            ui.add(
                                egui::TextEdit::singleline(&mut u.folder)
                                    .desired_width(300.0)
                                    .hint_text(default_folder.as_str()),
                            );
                            ui.end_row();
                        });
                    let shown_folder = seqforge_bio::unpack_folder_name(&u.source, Some(&u.folder));
                    ui.weak(format!(
                        "Files go in {}",
                        PathBuf::from(u.location.trim())
                            .join(shown_folder)
                            .display()
                    ));
                    ui.weak(
                        "The location defaults to the folder the file is in, and the subfolder \
                         to the file's name. A folder that already exists is added to; \
                         no file in it is overwritten.",
                    );
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        let ok = !u.location.trim().is_empty();
                        if ui
                            .add_enabled(ok, egui::Button::new("Unpack and open folder"))
                            .clicked()
                        {
                            confirm = Some((
                                u.source.clone(),
                                PathBuf::from(u.location.trim()),
                                u.folder.clone(),
                            ));
                        }
                        if ui.button("Cancel").clicked() {
                            cancel = true;
                        }
                    });
                });
            if !open {
                cancel = true;
            }
        }
        if let Some((source, location, folder)) = confirm {
            enqueue(
                &mut self.state,
                AppCommand::ConfirmUnpackFasta {
                    source,
                    location,
                    folder,
                },
            );
        } else if cancel {
            enqueue(&mut self.state, AppCommand::DismissOverlay);
        }
    }

    /// The prompt for a `.sfpep` file that holds several peptides (`peptide_unpack`).
    fn show_peptide_unpack(&mut self, ctx: &egui::Context) {
        use crate::peptide_unpack::Outcome;
        let Some(mut prompt) = self.state.peptide_unpack.take() else { return };
        let source = prompt.source.clone();
        match prompt.show(ctx) {
            None => self.state.peptide_unpack = Some(prompt),
            Some(Outcome::Cancel) => {}
            Some(Outcome::OpenAll) => {
                if let Err(e) = command::peptide::open_all(&mut self.state, source) {
                    self.state.toasts.error(e.to_string());
                }
            }
            Some(Outcome::Unpack { location, folder }) => {
                // A failure leaves the prompt open so the location can be corrected.
                if let Err(e) = command::peptide::unpack(&mut self.state, source, location, folder) {
                    self.state.toasts.error(e.to_string());
                    self.state.peptide_unpack = Some(prompt);
                }
            }
        }
    }

    fn show_feature_modals(&mut self, ctx: &egui::Context) {
        // ── Add / Edit Feature (one form; create vs edit = `form.id`) ──
        {
            let cfg = self.state.config.clone();
            let mut submit: Option<AppCommand> = None;
            let mut cancel = false;
            if let Some(form) = self.state.overlays.feature_form_mut() {
                let editing = form.is_edit();
                let (title, action) = if editing {
                    ("Edit Feature", "Save")
                } else {
                    ("New Feature", "Create")
                };
                let mut open = true;
                crate::modal::window(ctx, title)
                    .collapsible(false)
                    .resizable(false)
                    .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                    .open(&mut open)
                    .show(ctx, |ui| {
                        // Enter from the label field submits (Find-bar idiom): a
                        // singleline TextEdit gives up focus on Enter, so
                        // `lost_focus()` + the Enter key is the submit moment.
                        let mut submit_on_enter = false;
                        egui::Grid::new("feature_form")
                            .num_columns(2)
                            .spacing([12.0, 6.0])
                            .show(ui, |ui| {
                                ui.label("Label");
                                let r = ui.text_edit_singleline(&mut form.label);
                                if form.needs_focus {
                                    r.request_focus();
                                    form.needs_focus = false;
                                }
                                if r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                                    submit_on_enter = true;
                                }
                                ui.end_row();

                                ui.label("Kind");
                                egui::ComboBox::from_id_salt("feature_form_kind")
                                    .selected_text(cfg.theme.kinds.name(&form.kind))
                                    .show_ui(ui, |ui| {
                                        let f = crate::combo_filter::filter_box(ui, cfg.theme.kinds.kinds.len());
                                        for k in cfg.theme.kinds.kinds.iter().filter(|k| crate::combo_filter::matches(&f, &k.name)) {
                                            ui.selectable_value(
                                                &mut form.kind,
                                                k.key.clone(),
                                                &k.name,
                                            );
                                        }
                                    });
                                ui.end_row();

                                ui.label("Color");
                                crate::feature_color_ui::picker(
                                    ui,
                                    &mut form.color,
                                    cfg.theme.feature_color_for_raw(&form.kind),
                                );
                                ui.end_row();

                                ui.label("Note");
                                ui.add(egui::TextEdit::multiline(&mut form.note).desired_rows(2).desired_width(f32::INFINITY))
                                    .on_hover_text("A free-text note on the feature (saved as the GenBank /note)");
                                ui.end_row();

                                ui.label("Strand");
                                ui.horizontal(|ui| {
                                    ui.selectable_value(&mut form.strand, "+".into(), "+ fwd");
                                    ui.selectable_value(&mut form.strand, "-".into(), "− rev");
                                    ui.selectable_value(&mut form.strand, ".".into(), ". none");
                                });
                                ui.end_row();

                                ui.label("Start");
                                ui.add(egui::DragValue::new(&mut form.start).range(0..=usize::MAX));
                                ui.end_row();

                                ui.label("End");
                                ui.add(
                                    egui::DragValue::new(&mut form.end)
                                        .range(form.start + 1..=usize::MAX),
                                );
                                ui.end_row();
                            });
                        ui.add_space(8.0);
                        ui.horizontal(|ui| {
                            if ui.button(action).clicked() || submit_on_enter {
                                submit = Some(AppCommand::SubmitFeatureForm {
                                    id: form.id,
                                    label: form.label.clone(),
                                    kind: form.kind.clone(),
                                    strand: form.strand.clone(),
                                    start: form.start,
                                    end: form.end,
                                    color: form.color,
                                    note: form.note.clone(),
                                });
                            }
                            if ui.button("Cancel").clicked() {
                                cancel = true;
                            }
                        });
                    });
                if !open {
                    cancel = true;
                }
            }
            if let Some(cmd) = submit {
                enqueue(&mut self.state, cmd);
            } else if cancel {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
            }
        }

        // ── Rename Feature ──
        {
            let mut submit: Option<AppCommand> = None;
            let mut cancel = false;
            if let Some(form) = self.state.overlays.rename_feature_mut() {
                let mut open = true;
                crate::modal::window(ctx, "Rename Feature")
                    .collapsible(false)
                    .resizable(false)
                    .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                    .open(&mut open)
                    .show(ctx, |ui| {
                        ui.label("Label");
                        let r = ui.text_edit_singleline(&mut form.input);
                        if form.needs_focus {
                            r.request_focus();
                            form.needs_focus = false;
                        }
                        let submit_now =
                            r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                        ui.add_space(8.0);
                        ui.horizontal(|ui| {
                            if ui.button("Rename").clicked() || submit_now {
                                submit = Some(AppCommand::SubmitRenameFeature {
                                    id: form.id,
                                    label: form.input.clone(),
                                });
                            }
                            if ui.button("Cancel").clicked() {
                                cancel = true;
                            }
                        });
                    });
                if !open {
                    cancel = true;
                }
            }
            if let Some(cmd) = submit {
                enqueue(&mut self.state, cmd);
            } else if cancel {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
            }
        }

        // ── Translation (read-only) ──
        {
            let mut cancel = false;
            // Snapshot the active buffer's bytes once (owned, releases the read
            // lock) so we can compute the protein inside the window closure.
            let seq: Option<Vec<u8>> = self.state.workspace.active_view().and_then(|v| {
                let arc = self.state.workspace.buffers.get(v.buffer_id)?;
                let buf = arc.read().ok()?;
                Some(buf.text.clone())
            });
            if let Some(t) = self.state.overlays.translation_mut() {
                let mut open = true;
                crate::modal::window(ctx, "Translation")
                    .collapsible(false)
                    .resizable(true)
                    .default_width(360.0)
                    .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                    .open(&mut open)
                    .show(ctx, |ui| {
                        ui.label(
                            egui::RichText::new(format!(
                                "{}  ·  {}..{} ({} bp)",
                                t.title,
                                t.start,
                                t.end,
                                t.end.saturating_sub(t.start)
                            ))
                            .strong(),
                        );
                        ui.horizontal(|ui| {
                            ui.checkbox(&mut t.all_frames, "All 6 frames");
                            if !t.all_frames {
                                ui.separator();
                                ui.label("Strand");
                                ui.selectable_value(
                                    &mut t.strand,
                                    seqforge_core::Strand::Forward,
                                    "+",
                                );
                                ui.selectable_value(
                                    &mut t.strand,
                                    seqforge_core::Strand::Reverse,
                                    "−",
                                );
                                ui.separator();
                                ui.label("Frame");
                                for f in 1..=3usize {
                                    ui.selectable_value(&mut t.frame, f, f.to_string());
                                }
                            }
                        });
                        ui.separator();
                        // Compute after the controls so edits show the same frame.
                        let range_seq = seq.as_ref().and_then(|s| {
                            let end = t.end.min(s.len());
                            (t.start < end).then(|| &s[t.start..end])
                        });
                        if t.all_frames {
                            // +1/+2/+3 then −1/−2/−3, each a labeled monospace row.
                            egui::Grid::new("translation_all_frames")
                                .num_columns(2)
                                .spacing([10.0, 4.0])
                                .show(ui, |ui| {
                                    for (strand, sign) in [
                                        (seqforge_core::Strand::Forward, '+'),
                                        (seqforge_core::Strand::Reverse, '-'),
                                    ] {
                                        for frame in 1..=3usize {
                                            let protein = range_seq
                                                .map(|s| seqforge_bio::translate(s, strand, frame))
                                                .unwrap_or_default();
                                            ui.label(
                                                egui::RichText::new(format!("{sign}{frame}"))
                                                    .strong(),
                                            );
                                            ui.add(
                                                egui::Label::new(
                                                    egui::RichText::new(protein).monospace(),
                                                )
                                                .wrap(),
                                            );
                                            ui.end_row();
                                        }
                                    }
                                });
                        } else {
                            let protein = range_seq
                                .map(|s| seqforge_bio::translate(s, t.strand, t.frame))
                                .unwrap_or_default();
                            ui.label(
                                egui::RichText::new(format!("{} aa", protein.chars().count()))
                                    .weak(),
                            );
                            ui.add(
                                egui::Label::new(egui::RichText::new(&protein).monospace()).wrap(),
                            );
                        }
                        ui.add_space(4.0);
                        // Read-only window: Enter closes (Escape is handled by
                        // the global overlay keymap, like every other dialog).
                        if ui.button("Close").clicked()
                            || ui.input(|i| i.key_pressed(egui::Key::Enter))
                        {
                            cancel = true;
                        }
                    });
                if !open {
                    cancel = true;
                }
            }
            if cancel {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
            }
        }

        // ── Settings dialog (draft until Apply) ──
        if let Some(mut dialog) = self.state.settings_dialog.take() {
            let mut cmds = Vec::new();
            if dialog.show(ctx, &mut cmds) {
                self.state.settings_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Remove Restriction Sites: options, then results ──
        if let Some(mut dialog) = self.state.site_clean_dialog.take() {
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run)
            };
            if let Some(report) = dialog.take_report() {
                self.state.site_clean_report = Some(report);
            }
            if keep {
                self.state.site_clean_dialog = Some(dialog);
            }
        }
        if let Some(mut report) = self.state.site_clean_report.take() {
            let mut cmds = Vec::new();
            if report.show(ctx, &mut cmds) {
                self.state.site_clean_report = Some(report);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── New document dialog (creates through the `new` verb) ──
        if let Some(mut dialog) = self.state.new_doc_dialog.take() {
            let mut cmds = Vec::new();
            if dialog.show(ctx, &mut cmds) {
                self.state.new_doc_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Peptide library dialog (the residue and group tables) ──
        if let Some(mut dialog) = self.state.peptide_dialog.take() {
            if dialog.show(ctx, &mut self.state.peptides) {
                self.state.peptide_dialog = Some(dialog);
            }
        }

        // ── Open from Benchling dialog (fetches on a thread, then opens the sequence) ──
        if let Some(mut dialog) = self.state.benchling_dialog.take() {
            let mut cmds = Vec::new();
            let settings = self.state.config.settings.benchling.clone();
            if dialog.show(ctx, &settings, &mut cmds) {
                self.state.benchling_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Open from UniProt / NCBI dialog (fetches on a thread, then opens the sequence) ──
        if let Some(mut dialog) = self.state.accession_dialog.take() {
            let mut cmds = Vec::new();
            if dialog.show(ctx, &mut cmds) {
                self.state.accession_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── BLAST dialog (chooses the search; it runs in a BLAST tab, a hit opens with `ncbi-open`) ──
        // A search the dialog starts runs in its own tab, so the dialog goes away at once.
        if let Some(mut dialog) = self.state.blast_dialog.take() {
            match dialog.show(ctx) {
                crate::blast_dialog::Next::Keep => self.state.blast_dialog = Some(dialog),
                crate::blast_dialog::Next::Close => {}
                crate::blast_dialog::Next::Launch(job) => {
                    let id = self.state.blast_jobs.add(*job);
                    enqueue(&mut self.state, AppCommand::ShowBlast(id));
                }
            }
        }
        // Collect finished searches (and keep the running ones' tabs repainting).
        self.state.blast_jobs.poll(ctx);

        // ── Mutation Settings dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.fc_mutations_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.fc_mutations_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Reformat Antibody dialog (reads and checks with verbs; Reformat is the `reformat` verb) ──
        if let Some(mut dialog) = self.state.reformat_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.reformat_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Antibody Region Settings dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.region_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.region_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Motif Settings dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.motif_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.motif_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Liability Settings dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.liability_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.liability_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Feature Kinds dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.feature_kinds_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.feature_kinds_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Common Primers dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.common_primers_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.common_primers_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Primer dialog (Add / Edit / Delete / PCR) ──
        if let Some(mut dialog) = self.state.primer_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let state = &mut self.state;
                dialog.show(
                    ctx,
                    &state.inspector,
                    &mut state.workspace,
                    &state.config.theme,
                    &mut cmds,
                )
            };
            if keep {
                self.state.primer_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Mass-delete dialogs (Delete Features / Delete Primers) ──
        for kind in [
            crate::inspector::BulkKind::Features,
            crate::inspector::BulkKind::Primers,
        ] {
            let slot = match kind {
                crate::inspector::BulkKind::Features => &mut self.state.delete_features_dialog,
                crate::inspector::BulkKind::Primers => &mut self.state.delete_primers_dialog,
            };
            if let Some(mut dialog) = slot.take() {
                let mut cmds = Vec::new();
                let items = self.state.inspector.bulk_items(kind);
                if dialog.show(ctx, &items, &mut cmds) {
                    match kind {
                        crate::inspector::BulkKind::Features => {
                            self.state.delete_features_dialog = Some(dialog)
                        }
                        crate::inspector::BulkKind::Primers => {
                            self.state.delete_primers_dialog = Some(dialog)
                        }
                    }
                }
                for c in cmds {
                    enqueue(&mut self.state, c);
                }
            }
        }

        // ── ORF options (acts on the active view as you change it) ──
        if let Some(mut dialog) = self.state.orf_dialog.take() {
            let mut cmds = Vec::new();
            let view = self.state.workspace.active_view;
            let current = view
                .and_then(|v| self.state.seq_views.get(v))
                .map(|sv| sv.translation.clone())
                .unwrap_or_default();
            if dialog.show(ctx, &current, view.is_some(), &mut cmds) {
                self.state.orf_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Enzyme sets (the saved lists; every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.enzyme_sets_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.enzyme_sets_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Reverse Translate / Translate to Protein (faces over their verbs) ──
        let active_selection_range = self
            .state
            .workspace
            .active_view()
            .and_then(|v| v.selection.text_range())
            .filter(|s| !s.is_cursor())
            .map(|s| s.ordered());
        if let Some(mut dialog) = self.state.reverse_dialog.take() {
            let outcome = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, active_selection_range)
            };
            match outcome {
                crate::protein_dialogs::Outcome::Keep => self.state.reverse_dialog = Some(dialog),
                crate::protein_dialogs::Outcome::Close => {}
                crate::protein_dialogs::Outcome::Run(req) => {
                    enqueue(&mut self.state, AppCommand::Viewer(*req));
                }
            }
        }
        if let Some(mut wizard) = self.state.library_wizard.take() {
            let env = crate::library_wizard::LibraryEnv::collect(&mut self.state);
            match wizard.show(ctx, &env) {
                crate::protein_dialogs::Outcome::Keep => self.state.library_wizard = Some(wizard),
                crate::protein_dialogs::Outcome::Close => {}
                crate::protein_dialogs::Outcome::Run(req) => enqueue(&mut self.state, AppCommand::Viewer(*req)),
            }
        }
        if let Some(mut dialog) = self.state.graft_wizard.take() {
            let outcome = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run)
            };
            match outcome {
                crate::protein_dialogs::Outcome::Keep => self.state.graft_wizard = Some(dialog),
                crate::protein_dialogs::Outcome::Close => {}
                crate::protein_dialogs::Outcome::Run(req) => {
                    enqueue(&mut self.state, AppCommand::Viewer(*req));
                }
            }
        }
        if let Some(mut dialog) = self.state.assembly_wizard.take() {
            let docs = self.state.open_documents();
            let outcome = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &docs, &mut run)
            };
            match outcome {
                crate::protein_dialogs::Outcome::Keep => self.state.assembly_wizard = Some(dialog),
                crate::protein_dialogs::Outcome::Close => {}
                crate::protein_dialogs::Outcome::Run(req) => {
                    enqueue(&mut self.state, AppCommand::Viewer(*req));
                }
            }
        }
        if let Some(mut dialog) = self.state.primer_design_dialog.take() {
            let outcome = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run)
            };
            match outcome {
                crate::protein_dialogs::Outcome::Keep => self.state.primer_design_dialog = Some(dialog),
                crate::protein_dialogs::Outcome::Close => {}
                crate::protein_dialogs::Outcome::Run(req) => {
                    enqueue(&mut self.state, AppCommand::Viewer(*req));
                }
            }
        }
        if let Some(mut report) = self.state.reverse_report.take() {
            if report.show(ctx) {
                self.state.reverse_report = Some(report);
            }
        }
        if let Some(mut dialog) = self.state.translate_dialog.take() {
            match dialog.show(ctx, active_selection_range) {
                crate::protein_dialogs::Outcome::Keep => self.state.translate_dialog = Some(dialog),
                crate::protein_dialogs::Outcome::Close => {}
                crate::protein_dialogs::Outcome::Run(req) => {
                    enqueue(&mut self.state, AppCommand::Viewer(*req));
                }
            }
        }

        // ── Align (a face over the `align` and `trace-align` verbs) ──
        if let Some(mut dialog) = self.state.align_dialog.take() {
            let docs = self.state.open_documents();
            let folder = self.state.browser.root.clone();
            let outcome = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &docs, folder.as_deref(), &mut run)
            };
            match outcome {
                crate::align_dialog::Outcome::Keep => self.state.align_dialog = Some(dialog),
                crate::align_dialog::Outcome::Close => {}
                crate::align_dialog::Outcome::Opened(id) => {
                    enqueue(&mut self.state, AppCommand::ShowAlignment { id });
                }
                crate::align_dialog::Outcome::Run(req) => {
                    enqueue(&mut self.state, AppCommand::Viewer(*req));
                }
            }
        }

        // ── Digest: tick enzymes from the catalog ──
        if let Some(mut dialog) = self.state.digest_dialog.take() {
            let mut cmds = Vec::new();
            let shown = self
                .state
                .workspace
                .active_view()
                .map(|v| v.active_enzymes.clone())
                .unwrap_or_default();
            if dialog.show(ctx, enzyme_catalog(), &shown, &mut cmds) {
                self.state.digest_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Common Features dialog (every action is a ViewerRequest) ──
        if let Some(mut dialog) = self.state.common_features_dialog.take() {
            let mut cmds = Vec::new();
            let keep = {
                let (ws, mut host) = self.state.session();
                let mut run = |req: ViewerRequest| {
                    seqforge_session::execute_bio(ws, &mut host, req)
                        .map(|e| e.response)
                        .map_err(|e| e.to_string())
                };
                dialog.show(ctx, &mut run, &mut cmds)
            };
            if keep {
                self.state.common_features_dialog = Some(dialog);
            }
            for c in cmds {
                enqueue(&mut self.state, c);
            }
        }

        // ── Dirty-close / dirty-quit confirm ──
        if let Some((view_id, quitting)) = self.state.overlays.dirty_close_confirm() {
            let name = self.buffer_display_name(view_id);
            let mut choice: Option<DirtyChoice> = None;
            let mut open = true;
            let title = if quitting { "Quit" } else { "Close" };
            crate::modal::window(ctx, format!("Unsaved changes — {title}"))
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(format!("\"{name}\" has unsaved changes."));
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        if ui.button("Save").clicked() {
                            choice = Some(DirtyChoice::Save);
                        }
                        if ui.button("Discard").clicked() {
                            choice = Some(DirtyChoice::Discard);
                        }
                        if ui.button("Cancel").clicked() {
                            choice = Some(DirtyChoice::Cancel);
                        }
                    });
                });
            if !open {
                choice = choice.or(Some(DirtyChoice::Cancel));
            }
            if let Some(choice) = choice {
                self.resolve_dirty_close(view_id, quitting, choice);
            }
        }

        // ── A peptide or alignment with unsaved changes is closing / the app is quitting ──
        if let Some((doc, quitting)) = self.state.unsaved_prompt {
            let name = doc.name(&self.state);
            let can_save = matches!(doc, command::UnsavedDoc::Peptide(_));
            let mut choice: Option<DirtyChoice> = None;
            let mut open = true;
            crate::modal::window(ctx, format!("Unsaved changes — {}", if quitting { "Quit" } else { "Close" }))
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(format!("\"{name}\" has unsaved changes."));
                    if !can_save {
                        ui.weak("Cancel, then save the alignment from its tab, to keep it.");
                    }
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        if can_save && ui.button("Save").on_hover_text("Save it, then carry on").clicked() {
                            choice = Some(DirtyChoice::Save);
                        }
                        if ui.button("Discard").on_hover_text("Throw the changes away").clicked() {
                            choice = Some(DirtyChoice::Discard);
                        }
                        if ui.button("Cancel").on_hover_text("Go back to the document").clicked() {
                            choice = Some(DirtyChoice::Cancel);
                        }
                    });
                });
            if !open {
                choice = choice.or(Some(DirtyChoice::Cancel));
            }
            if let Some(choice) = choice {
                self.resolve_unsaved(doc, quitting, choice);
            }
        }

        // ── Revert to Saved on a peptide with unsaved changes ──
        if let Some(id) = self.state.pending_peptide_revert {
            let name = self.state.peptides.get(id).map_or_else(String::new, |d| d.name.clone());
            let (mut do_revert, mut cancel, mut open) = (false, false, true);
            crate::modal::window(ctx, "Revert to Saved")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(format!("Discard all changes to \"{name}\" and reload it from its file?"));
                    ui.label(egui::RichText::new("This clears the undo history and cannot be undone.").weak());
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        if ui.button("Revert").on_hover_text("Throw the changes away and reload the file").clicked() {
                            do_revert = true;
                        }
                        if ui.button("Cancel").on_hover_text("Keep the peptide as it is").clicked() {
                            cancel = true;
                        }
                    });
                });
            if do_revert {
                self.state.pending_peptide_revert = None;
                if let Err(e) = command::peptide::revert(&mut self.state, id) {
                    self.state.toasts.warning(format!("{e}"));
                }
            } else if cancel || !open {
                self.state.pending_peptide_revert = None;
            }
        }

        // ── Saving to FASTA would drop annotations ──
        if let Some(p) = self.state.pending_fasta_save.clone() {
            let mut choice: Option<AppCommand> = None;
            let mut cancel = false;
            let gb = p.genbank_path();
            let gb_name = gb
                .file_name()
                .map_or_else(String::new, |n| n.to_string_lossy().into_owned());
            crate::modal::window(ctx, "Saving as FASTA")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .show(ctx, |ui| {
                    ui.set_max_width(420.0);
                    ui.label(format!(
                        "FASTA files hold only the sequence. Saving here will not keep this \
                         document's {} feature{} and {} primer{}.",
                        p.features,
                        if p.features == 1 { "" } else { "s" },
                        p.primers,
                        if p.primers == 1 { "" } else { "s" },
                    ));
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        let exists = gb.exists();
                        if ui
                            .button(format!("Save as GenBank ({gb_name})"))
                            .on_hover_text(if exists {
                                "GenBank keeps features and primers. A file with this name \
                                 already exists and will be replaced."
                            } else {
                                "GenBank keeps features and primers."
                            })
                            .clicked()
                        {
                            choice = Some(AppCommand::SaveDocument {
                                view: Some(p.view),
                                path: gb.clone(),
                            });
                        }
                        if ui
                            .button("Save as FASTA anyway")
                            .on_hover_text(
                                "Write the sequence only; features and primers are not saved.",
                            )
                            .clicked()
                        {
                            choice = Some(AppCommand::SaveDocumentConfirmed {
                                view: p.view,
                                path: p.path.clone(),
                            });
                        }
                        if ui.button("Cancel").on_hover_text("Do not save").clicked() {
                            cancel = true;
                        }
                    });
                });
            if choice.is_some() || cancel {
                self.state.pending_fasta_save = None;
            }
            if let Some(c) = choice {
                enqueue(&mut self.state, c);
            }
        }

        // ── Save conflict (external change) ──
        if let Some((view_id, path)) = self.state.overlays.save_conflict() {
            let mut choice: Option<ConflictChoice> = None;
            let mut open = true;
            crate::modal::window(ctx, "File changed on disk")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(format!(
                        "\"{}\" changed on disk since it was opened.",
                        path.display()
                    ));
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        if ui.button("Overwrite").clicked() {
                            choice = Some(ConflictChoice::Overwrite);
                        }
                        if ui.button("Reload").clicked() {
                            choice = Some(ConflictChoice::Reload);
                        }
                        if ui.button("Cancel").clicked() {
                            choice = Some(ConflictChoice::Cancel);
                        }
                    });
                });
            if !open {
                choice = choice.or(Some(ConflictChoice::Cancel));
            }
            if let Some(choice) = choice {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
                match choice {
                    ConflictChoice::Overwrite => enqueue(
                        &mut self.state,
                        AppCommand::Viewer(ViewerRequest::Save {
                            force: true,
                            target: Target::view(view_id),
                        }),
                    ),
                    ConflictChoice::Reload => enqueue(
                        &mut self.state,
                        AppCommand::RevertBuffer {
                            view: Some(view_id),
                        },
                    ),
                    ConflictChoice::Cancel => {}
                }
            }
        }

        // ── Confirm Revert ──
        if let Some(view_id) = self.state.overlays.confirm_revert() {
            let name = self.buffer_display_name(view_id);
            let mut do_revert = false;
            let mut cancel = false;
            let mut open = true;
            crate::modal::window(ctx, "Revert to Saved")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(format!(
                        "Discard all in-memory changes to \"{name}\" and reload from disk?"
                    ));
                    ui.label(
                        egui::RichText::new("This clears the undo history and cannot be undone.")
                            .weak(),
                    );
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        if ui.button("Revert").clicked() {
                            do_revert = true;
                        }
                        if ui.button("Cancel").clicked() {
                            cancel = true;
                        }
                    });
                });
            if !open {
                cancel = true;
            }
            if do_revert {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
                enqueue(
                    &mut self.state,
                    AppCommand::RevertBuffer {
                        view: Some(view_id),
                    },
                );
            } else if cancel {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
            }
        }

        // ── Dirty recipe export confirm ──
        if let Some((recipe, path, dirty_names, dirty_buffers)) =
            self.state.overlays.dirty_recipe_save_confirm()
        {
            enum RecipeDirtyChoice {
                Cancel,
                Proceed,
                SaveFirst,
            }
            let mut choice: Option<RecipeDirtyChoice> = None;
            let mut open = true;
            crate::modal::window(ctx, "Unsaved sequence changes")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(
                        "These sequence files have unsaved edits. The recipe will point at \
                         their paths; a content pin records the current buffer bytes.",
                    );
                    ui.add_space(6.0);
                    for name in &dirty_names {
                        ui.label(format!("• {name}"));
                    }
                    ui.add_space(8.0);
                    ui.horizontal(|ui| {
                        if ui.button("Save sequences first").clicked() {
                            choice = Some(RecipeDirtyChoice::SaveFirst);
                        }
                        if ui.button("Proceed with unsaved").clicked() {
                            choice = Some(RecipeDirtyChoice::Proceed);
                        }
                        if ui.button("Cancel").clicked() {
                            choice = Some(RecipeDirtyChoice::Cancel);
                        }
                    });
                });
            if !open {
                choice = choice.or(Some(RecipeDirtyChoice::Cancel));
            }
            if let Some(choice) = choice {
                enqueue(&mut self.state, AppCommand::DismissOverlay);
                match choice {
                    RecipeDirtyChoice::Cancel => {}
                    RecipeDirtyChoice::Proceed => enqueue(
                        &mut self.state,
                        AppCommand::SaveRecipe {
                            id: recipe,
                            path,
                            force: true,
                        },
                    ),
                    RecipeDirtyChoice::SaveFirst => enqueue(
                        &mut self.state,
                        AppCommand::SaveRecipeSavingBuffersFirst {
                            id: recipe,
                            path,
                            dirty_buffers,
                        },
                    ),
                }
            }
        }
    }

    /// Resolve the dirty-close/quit modal. `Save` writes then re-issues the
    /// close/quit *only* for a path-backed buffer (a pathless Save opens the
    /// async Save-As dialog, so we don't auto-close underneath it). `Discard`
    /// clears the dirty flag so the re-issued close doesn't re-prompt.
    fn resolve_dirty_close(&mut self, view_id: ViewId, quitting: bool, choice: DirtyChoice) {
        enqueue(&mut self.state, AppCommand::DismissOverlay);
        match choice {
            DirtyChoice::Cancel => {}
            DirtyChoice::Save => {
                let has_path = self
                    .state
                    .workspace
                    .view(view_id)
                    .and_then(|v| self.state.workspace.buffers.get(v.buffer_id))
                    .and_then(|arc| arc.read().ok().map(|b| b.source_path.is_some()))
                    .unwrap_or(false);
                enqueue(
                    &mut self.state,
                    AppCommand::Viewer(ViewerRequest::Save {
                        force: false,
                        target: Target::view(view_id),
                    }),
                );
                if has_path {
                    self.enqueue_close_or_quit(view_id, quitting);
                }
            }
            DirtyChoice::Discard => {
                if let Some(v) = self.state.workspace.view(view_id) {
                    if let Some(arc) = self.state.workspace.buffers.get(v.buffer_id) {
                        if let Ok(mut b) = arc.write() {
                            b.dirty = false;
                        }
                    }
                }
                self.enqueue_close_or_quit(view_id, quitting);
            }
        }
    }

    /// Resolve the unsaved-peptide/alignment prompt. Save writes a peptide that has a file (one
    /// without opens its Save dialog and nothing else happens yet); Discard clears the unsaved
    /// mark. Either then carries on: closes the tab, or asks about the next document / quits.
    fn resolve_unsaved(&mut self, doc: command::UnsavedDoc, quitting: bool, choice: DirtyChoice) {
        self.state.unsaved_prompt = None;
        let mut carry_on = false;
        match choice {
            DirtyChoice::Cancel => {}
            DirtyChoice::Discard => {
                match doc {
                    command::UnsavedDoc::Peptide(id) => {
                        if let Some(d) = self.state.peptides.get_mut(id) {
                            d.dirty = false;
                        }
                    }
                    command::UnsavedDoc::Alignment(id) => {
                        if let Some(a) = self.state.workspace.alignment_mut(id) {
                            a.dirty = false;
                        }
                    }
                }
                carry_on = true;
            }
            DirtyChoice::Save => {
                if let command::UnsavedDoc::Peptide(id) = doc {
                    match self.state.peptides.get(id).and_then(|d| d.path.clone()) {
                        Some(path) => match self.state.peptides.save(id, &path) {
                            Ok(()) => carry_on = true,
                            Err(e) => { self.state.toasts.warning(e); }
                        },
                        None => {
                            let _ = command::peptide::apply_prompt_save(&mut self.state, id);
                        }
                    }
                }
            }
        }
        if carry_on {
            if quitting {
                self.state.quit_requested = true;
            } else {
                enqueue(&mut self.state, AppCommand::CloseGuarded(doc));
            }
        }
    }

    fn enqueue_close_or_quit(&mut self, view_id: ViewId, quitting: bool) {
        if quitting {
            self.state.quit_requested = true;
        } else {
            enqueue(&mut self.state, AppCommand::CloseTab { view: view_id });
        }
    }

    /// Display name for a buffer behind a view (for modal copy).
    fn buffer_display_name(&self, view_id: ViewId) -> String {
        self.state
            .workspace
            .view(view_id)
            .and_then(|v| self.state.workspace.buffers.get(v.buffer_id))
            .and_then(|arc| arc.read().ok().map(|b| seqforge_session::display_name(&b)))
            .unwrap_or_else(|| "Untitled".to_string())
    }
}

/// User choice from the dirty-close/quit confirm modal.
#[derive(Clone, Copy)]
enum DirtyChoice {
    Save,
    Discard,
    Cancel,
}

/// User choice from the external-change conflict modal.
#[derive(Clone, Copy)]
enum ConflictChoice {
    Overwrite,
    Reload,
    Cancel,
}

/// Convenience: push a command with no response channel.
/// The files (not folders) dropped on the window this frame, in the order given.
fn dropped_file_paths(ctx: &egui::Context) -> Vec<std::path::PathBuf> {
    ctx.input(|i| {
        i.raw
            .dropped_files
            .iter()
            .filter_map(|f| f.path.clone())
            .filter(|p| !p.is_dir())
            .collect()
    })
}

/// A hint over the window while files are being dragged onto it.
fn paint_drop_hint(ctx: &egui::Context) {
    if ctx.input(|i| i.raw.hovered_files.is_empty()) {
        return;
    }
    let screen = ctx.screen_rect();
    let painter = ctx.layer_painter(egui::LayerId::new(egui::Order::Foreground, egui::Id::new("drop_hint")));
    painter.rect_filled(screen, 0.0, egui::Color32::from_black_alpha(140));
    painter.text(
        screen.center(),
        egui::Align2::CENTER_CENTER,
        "Drop to open",
        egui::FontId::proportional(24.0),
        egui::Color32::WHITE,
    );
}

fn enqueue(state: &mut AppState, cmd: AppCommand) {
    state.pending_commands.push((cmd, None));
}

impl SeqForgeApp {
    /// Refresh the window title, prefixing `*` when the active buffer is dirty.
    /// Sends `ViewportCommand::Title` only when the title actually changes.
    fn sync_window_title(&mut self, ctx: &egui::Context) {
        let title = match self.state.workspace.active_view() {
            Some(v) => self
                .state
                .workspace
                .buffers
                .get(v.buffer_id)
                .and_then(|arc| {
                    let b = arc.read().ok()?;
                    let name = seqforge_session::display_name(&b);
                    let star = if b.dirty { "*" } else { "" };
                    Some(format!("{star}{name} — SeqForge"))
                })
                .unwrap_or_else(|| "SeqForge".to_string()),
            None => "SeqForge".to_string(),
        };
        if self.state.last_title.as_deref() != Some(title.as_str()) {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.state.last_title = Some(title);
        }
    }

    /// Route an OS window-close or `AppCommand::Quit` through the dirty guard:
    /// with unsaved buffers, cancel the close and raise the confirm modal;
    /// otherwise let it proceed.
    fn handle_quit_intercept(&mut self, ctx: &egui::Context) {
        let os_close = ctx.input(|i| i.viewport().close_requested());
        let want_quit = os_close || std::mem::take(&mut self.state.quit_requested);
        if !want_quit {
            return;
        }
        // A prior confirm already cleared us to exit — let the close proceed.
        if self.state.allow_close {
            if !os_close {
                ctx.send_viewport_cmd(egui::ViewportCommand::Close);
            }
            return;
        }
        if let Some(view_id) = self.first_dirty_view() {
            if os_close {
                ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            }
            command::file::push_dirty_close_confirm(&mut self.state, view_id, true);
        } else if let Some(doc) = command::UnsavedDoc::first_dirty(&self.state) {
            // An unsaved peptide or alignment holds the quit just as a sequence does.
            if os_close {
                ctx.send_viewport_cmd(egui::ViewportCommand::CancelClose);
            }
            self.state.unsaved_prompt = Some((doc, true));
        } else if os_close {
            // Nothing dirty — allow the OS close to proceed.
        } else {
            self.state.allow_close = true;
            ctx.send_viewport_cmd(egui::ViewportCommand::Close);
        }
    }

    /// The first view whose buffer is dirty (any pane), if any.
    fn first_dirty_view(&self) -> Option<ViewId> {
        self.state.workspace.views.iter().find_map(|(id, v)| {
            let dirty = self
                .state
                .workspace
                .buffers
                .get(v.buffer_id)
                .and_then(|arc| arc.read().ok().map(|b| b.dirty))
                .unwrap_or(false);
            dirty.then_some(*id)
        })
    }
}

impl eframe::App for SeqForgeApp {
    /// A dialog that has just opened takes the keyboard: when nothing in it asked for focus,
    /// this presses Tab for the user so its first control has it (see `modal`).
    fn raw_input_hook(&mut self, ctx: &egui::Context, raw_input: &mut egui::RawInput) {
        crate::modal::inject_first_focus(ctx, raw_input);
        // Text pasted from a spreadsheet carries line ends and tabs that show as squares: clean
        // it on its way into every text box (the terminal gets what was copied, untouched).
        if self.state.focus.scope != FocusScope::Terminal {
            for e in &mut raw_input.events {
                if let egui::Event::Paste(t) = e {
                    *t = crate::clipboard::clean_paste(t);
                }
            }
        }
    }

    fn save(&mut self, storage: &mut dyn eframe::Storage) {
        // Capture the current session as a path-keyed snapshot. ViewIds
        // and BufferIds are not persisted — they're session-scoped.
        let session = PersistedSession {
            recent_files: self.state.recent_files.clone(),
            workbench: persistence::capture_workbench(
                &self.state.dock_state,
                &self.state.workspace,
                &self.state.peptides,
                self.state.show_files,
                self.state.show_terminal,
                self.state.show_inspector,
                self.state.show_minimap,
            ),
            file_state: persistence::capture_file_state(&self.state.workspace),
            browser_root: self.state.browser.root.clone(),
            browser_expanded: self.state.browser.expanded.iter().cloned().collect(),
            browser_recent_folders: self.state.browser.recent_folders.clone(),
            browser_hide_extensions: self.state.browser.hide_extensions,
            browser_sort: self.state.browser.sort,
            browser_sort_descending: self.state.browser.sort_descending,
            browser_group_by_type: self.state.browser.group_by_type,
        };
        eframe::set_value(storage, SESSION_KEY, &session);
        // Folders pinned in the open/save dialogs; shared by every dialog (see
        // `egui_file_dialog::shared_pinned_folders`), so they live apart from the session.
        if let Some(pins) = egui_file_dialog::shared_pinned_folders() {
            eframe::set_value(storage, PINS_KEY, &pins);
        }
    }

    fn update(&mut self, ctx: &egui::Context, _frame: &mut eframe::Frame) {
        crate::tab_select::select_on_tab(ctx, &mut self.state.tab_select);
        if self.state.interface_epoch != Some(self.state.config.epoch) {
            self.state.config.theme.apply_interface(ctx);
            self.state.interface_epoch = Some(self.state.config.epoch);
        }
        // ── Drain events ──────────────────────────────────────────────────────
        // Pull anything emitted by the *previous* frame's `apply()` into the
        // event log so this frame's status bar / panels see fresh data.
        if let Some(rx) = &self.state.event_rx {
            self.state.event_log.drain_from(rx);
        }

        // ── Freshen derived results for the active view ───────────────────────
        // The previous frame's `apply()` may have bumped `buffer.version`, leaving
        // cut sites / methyl / search stale. Recompute before any panel (Inspector,
        // minimap) reads them this frame; the per-tab paint (`tabs.rs`) freshens
        // the remaining visible views. No-op when already fresh.
        if let Some(vid) = self.state.workspace.active_view {
            let _ = self.state.workspace.with_view_buffer(vid, |view, buf, _| {
                seqforge_core::rescan_if_stale(view, buf, &seqforge_session::Bio);
            });
        }

        // Keep Paste enablement / staged preview honest with the OS clipboard.
        // Cheap when generation is unchanged (no text read).
        crate::clipboard::sync_from_os(&mut self.state);

        // ── Dirty title bar + quit/close intercept ────────────────────────────
        self.sync_window_title(ctx);
        self.handle_quit_intercept(ctx);

        // ── Drag and drop: a file dropped on the window opens like File → Open ──
        // (a dropped folder is the Files pane's: it becomes the folder shown there).
        for path in dropped_file_paths(ctx) {
            enqueue(&mut self.state, AppCommand::OpenFile(path));
        }
        paint_drop_hint(ctx);

        // ── Rebuild key context ───────────────────────────────────────────────
        // Workspace base + generic pane tag + ViewKind-specific tag
        // (Stage 2.5d) + overlay tags. Drift-proof: the overlay stack
        // and the active view's kind are the sources of truth.
        let active_view_kind = self.state.workspace.active_view().map(|v| v.kind);
        let mut overlay_tags: Vec<&'static str> = self.state.overlays.context_tags().collect();
        // Inline Inspector field-edit contributes a capture tag (Phase 1.5a), so
        // the keymap suppresses single-key user bindings while typing in a field.
        if self.state.inspector.is_editing() {
            overlay_tags.push(crate::focus::KeyContext::PANE_INSPECTOR_EDITING);
        }
        self.state
            .focus
            .rebuild_context(active_view_kind, overlay_tags.into_iter());

        // ── Keymap dispatch ───────────────────────────────────────────────────
        // Single source of truth for keyboard shortcuts. Bindings live in
        // `keymap::KEYMAP`; this call is the *only* place app-level
        // `consume_key` runs. See `docs/focus-refactor.md` §2.4.
        // While a dialog is up its keys are the dialog's: the shortcuts do not
        // run, except Escape, which still dismisses an open overlay.
        let dialog_up = crate::modal::active(ctx);
        let key_cmds = keymap::dispatch(&self.state.focus, &self.state, ctx);
        for c in key_cmds {
            if !dialog_up || matches!(c, AppCommand::DismissOverlay) {
                enqueue(&mut self.state, c);
            }
        }

        // Ctrl/⌘+Z and Ctrl/⌘+Shift+Z (or Y) on a peptide's tab: the same Undo/Redo as the Edit
        // menu. (The sequence viewer handles its own; a text box keeps its own text undo.)
        if !dialog_up && !ctx.wants_keyboard_input() && command::peptide::focused_peptide(&self.state).is_some() {
            let cmd = egui::Modifiers::COMMAND;
            let (mut undo, mut redo, mut select_all) = (false, false, false);
            let mut edits: Vec<command::PeptideEditOp> = Vec::new();
            ctx.input_mut(|i| {
                redo = i.consume_key(cmd | egui::Modifiers::SHIFT, egui::Key::Z) || i.consume_key(cmd, egui::Key::Y);
                undo = !redo && i.consume_key(cmd, egui::Key::Z);
                select_all = i.consume_key(cmd, egui::Key::A);
                // The platform turns Ctrl+C / X / V into these events, not keys.
                i.events.retain(|e| match e {
                    egui::Event::Copy => {
                        edits.push(command::PeptideEditOp::Copy);
                        false
                    }
                    egui::Event::Cut => {
                        edits.push(command::PeptideEditOp::Cut);
                        false
                    }
                    egui::Event::Paste(_) => {
                        edits.push(command::PeptideEditOp::Paste);
                        false
                    }
                    _ => true,
                });
            });
            if undo {
                enqueue(&mut self.state, AppCommand::Viewer(ViewerRequest::Undo { target: Target::active() }));
            } else if redo {
                enqueue(&mut self.state, AppCommand::Viewer(ViewerRequest::Redo { target: Target::active() }));
            }
            if select_all {
                edits.push(command::PeptideEditOp::SelectAll);
            }
            for op in edits {
                // A disabled one (nothing selected to cut) is simply not run.
                if command::is_enabled(&AppCommand::PeptideEdit(op), &self.state) {
                    enqueue(&mut self.state, AppCommand::PeptideEdit(op));
                }
            }
        }

        // ── File-open dialog lifecycle ────────────────────────────────────────
        // The dialog overlay drives itself via egui events; we tick its
        // state machine each frame. On pick or cancel we enqueue the
        // appropriate AppCommand and let `apply()` pop the overlay.
        let mut dialog_followup: Option<AppCommand> = None;
        // An AddSource flow uses a *multi*-select dialog (bulk sources, decision 26).
        let recipe_add_multi = matches!(
            self.state.pending_recipe_dialog,
            Some(crate::command::assembly::RecipeDialog::AddSource { .. })
        );
        if let Some(dialog) = self.state.overlays.file_dialog_mut() {
            dialog.update(ctx);
            if recipe_add_multi {
                use crate::command::assembly::{RecipeDialog, RecipeOp};
                if let Some(paths) = dialog.picked_multiple() {
                    let sources: Vec<seqforge_core::SourceRef> = paths
                        .iter()
                        .map(|p| seqforge_core::SourceRef::Path(p.to_path_buf()))
                        .collect();
                    if let Some(RecipeDialog::AddSource { recipe, bin }) =
                        self.state.pending_recipe_dialog.take()
                    {
                        dialog_followup = Some(AppCommand::EditRecipe {
                            id: recipe,
                            op: RecipeOp::AddSources { bin, sources },
                        });
                    }
                } else if matches!(
                    dialog.state(),
                    egui_file_dialog::DialogState::Closed
                        | egui_file_dialog::DialogState::Cancelled
                ) {
                    self.state.pending_recipe_dialog = None;
                    dialog_followup = Some(AppCommand::DismissOverlay);
                }
            } else if let Some(picked) = dialog.picked() {
                let path = picked.to_owned();
                // Priority: an assembly-workbench flow, then a Save-As, else an
                // ordinary open → OpenFile.
                dialog_followup = Some(if let Some(rd) = self.state.pending_recipe_dialog.take() {
                    use crate::command::assembly::RecipeDialog;
                    match rd {
                        RecipeDialog::AddSource { .. } => {
                            // Handled by the multi-select branch above.
                            unreachable!("AddSource uses pick_multiple")
                        }
                        RecipeDialog::SaveRecipe(recipe) => AppCommand::SaveRecipe {
                            id: recipe,
                            path,
                            force: false,
                        },
                        RecipeDialog::LoadRecipe(recipe) => {
                            AppCommand::LoadRecipe { id: recipe, path }
                        }
                        RecipeDialog::RunToDir(recipe) => AppCommand::RunRecipeToDir {
                            id: recipe,
                            dir: path,
                        },
                    }
                } else if std::mem::take(&mut self.state.pending_peptide_pack) {
                    AppCommand::SavePeptidesTo { path }
                } else if let Some(id) = self.state.pending_peptide_save.take() {
                    AppCommand::SavePeptideTo { id, path }
                } else if let Some((id, format)) = self.state.pending_align_save.take() {
                    AppCommand::Viewer(ViewerRequest::AlignSave {
                        id: Some(id),
                        out: with_alignment_extension(path, &format),
                        format,
                    })
                } else if let Some(view) = self.state.pending_save_as.take() {
                    AppCommand::SaveDocument {
                        view: Some(view),
                        path,
                    }
                } else {
                    AppCommand::OpenFile(path)
                });
            } else if matches!(
                dialog.state(),
                egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled
            ) {
                self.state.pending_save_as = None;
                self.state.pending_align_save = None;
                self.state.pending_peptide_save = None;
                self.state.pending_peptide_pack = false;
                self.state.pending_recipe_dialog = None;
                dialog_followup = Some(AppCommand::DismissOverlay);
            }
        }
        if let Some(cmd) = dialog_followup {
            // An accepted pick — pop the FileDialog now and discard the saved
            // focus snapshot. DismissOverlay pops the dialog itself via apply.
            if !matches!(cmd, AppCommand::DismissOverlay) {
                self.state
                    .overlays
                    .pop_kind(crate::overlay::Overlay::TAG_FILE_DIALOG);
                self.state.focus_before_overlay = None;
            }
            enqueue(&mut self.state, cmd);
        }

        // ── Menu bar ─────────────────────────────────────────────────────────
        // Each menu item enqueues an AppCommand; `is_enabled` gates the
        // greyed state so every UI surface uses the same predicate as the
        // keymap (Stage 4) and the future agent reject path.
        let mut menu_cmds: Vec<AppCommand> = Vec::new();
        let recent_snapshot = self.state.recent_files.clone();
        let recent_folders: Vec<std::path::PathBuf> = self.state.browser.recent_folders.iter().filter(|p| p.is_dir()).cloned().collect();
        // Selection-derived operands for the Edit menu's editor ops. A range
        // selection (not a bare cursor) feeds Cut/Copy/Delete/RC; the cursor
        // start is the paste position. `is_enabled` grays items whose operand
        // is missing, so these are only read when the action is enabled.
        let active_sel = self
            .state
            .workspace
            .active_view()
            .and_then(|v| v.selection.text_range());
        let sel_range = active_sel.and_then(|s| s.linear_range());
        // What "Copy As → Reverse Complement" reads: for a cut fragment, exactly the
        // bottom strand's span.
        let sel_rev_range = self
            .state
            .workspace
            .active_view()
            .and_then(|v| v.selection.copy_extent(true));
        let paste_pos = active_sel.map(|s| s.ordered().0).unwrap_or(0);
        // Pasting over a selection replaces it, as typing does.
        let paste_end = active_sel.map(|s| s.ordered().1).unwrap_or(paste_pos);
        // (is_circular, len) of the active buffer — drives the topology menu.
        let active_topo_len = self
            .state
            .workspace
            .active_view()
            .and_then(|v| self.state.workspace.buffers.get(v.buffer_id))
            .and_then(|arc| arc.read().ok().map(|b| (b.is_circular(), b.len())));
        // Foreign text pasted into the active document is filtered to what it holds.
        self.state.clipboard.target = self
            .state
            .workspace
            .active_view()
            .and_then(|v| self.state.workspace.buffers.get(v.buffer_id))
            .and_then(|arc| arc.read().ok().map(|b| b.molecule))
            .unwrap_or_default();
        let key_config = self.state.config.clone();
        let keys = &key_config.keybindings;
        let menu_info = menus::MenuInfo::of(&self.state);
        let update_available = self.state.update.available.clone();
        let update_busy = self.state.update.busy();
        let mut check_for_updates = false;
        egui::TopBottomPanel::top("menu_bar").show(ctx, |ui| {
            egui::menu::bar(ui, |ui| {
                ui.menu_button("File", |ui| {
                    if ui
                        .add(crate::keymap::bound_item(keys, "new_document", "New\u{2026}"))
                        .on_hover_text("Choose a linear sequence, a circular plasmid or a protein (the new verb)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenNewDocument);
                        ui.close_menu();
                    }
                    crate::menus::submenu(ui, "New", |ui| {
                        if ui.button("Linear sequence").clicked() {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::New {
                                circular: false,
                                name: None,
                                protein: false,
                            }));
                            ui.close_menu();
                        }
                        if ui.button("Circular plasmid").clicked() {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::New {
                                circular: true,
                                name: None,
                                protein: false,
                            }));
                            ui.close_menu();
                        }
                        if ui
                            .button("Protein sequence")
                            .on_hover_text("An empty amino-acid document (new --protein)")
                            .clicked()
                        {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::New {
                                circular: false,
                                name: None,
                                protein: true,
                            }));
                            ui.close_menu();
                        }
                    });
                    if ui
                        .add(crate::keymap::bound_item(keys, "open_file", "Open…"))
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::PromptOpenFile);
                        ui.close_menu();
                    }
                    if ui
                        .add(crate::keymap::bound_item(keys, "open_benchling", "Open from Benchling\u{2026}"))
                        .on_hover_text("Fetch a plasmid, NT part, DNA fragment or AA part by its registry ID, or search registered sequences by name (the benchling-open and record-search verbs)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenBenchling);
                        ui.close_menu();
                    }
                    if ui
                        .button("Open from UniProt\u{2026}")
                        .on_hover_text("Fetch a protein, with its features, by UniProt accession or entry name, or search by name, gene and species (the uniprot-open and record-search verbs)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenUniprot);
                        ui.close_menu();
                    }
                    if ui
                        .button("Open from NCBI\u{2026}")
                        .on_hover_text("Fetch a GenBank / RefSeq nucleotide or protein record, with its annotations, by accession, or search by name and species (the ncbi-open and record-search verbs)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenNcbi);
                        ui.close_menu();
                    }
                    ui.separator();
                    // ── Open Recent File / Open Recent Location ──
                    ui.add_enabled_ui(!recent_snapshot.is_empty(), |ui| {
                        crate::menus::submenu(ui, "Open Recent File", |ui| {
                            for path in &recent_snapshot {
                                let label = path
                                    .file_name()
                                    .and_then(|n| n.to_str())
                                    .unwrap_or("(unknown)");
                                if ui.button(label).on_hover_text(path.display().to_string()).clicked() {
                                    menu_cmds.push(AppCommand::OpenFile(path.clone()));
                                    ui.close_menu();
                                }
                            }
                            ui.separator();
                            if ui.button("Clear Recent Files").on_hover_text("Forget the recently opened files").clicked() {
                                menu_cmds.push(AppCommand::ClearRecent);
                                ui.close_menu();
                            }
                        });
                    });
                    ui.add_enabled_ui(!recent_folders.is_empty(), |ui| {
                        crate::menus::submenu(ui, "Open Recent Location", |ui| {
                            for path in &recent_folders {
                                let label = path
                                    .file_name()
                                    .and_then(|n| n.to_str())
                                    .map_or_else(|| path.display().to_string(), str::to_owned);
                                if ui
                                    .button(label)
                                    .on_hover_text(format!("Browse {} in the Files pane (the files verb: --action open-folder)", path.display()))
                                    .clicked()
                                {
                                    menu_cmds.push(AppCommand::Viewer(ViewerRequest::Files {
                                        action: "open-folder".into(),
                                        path: path.display().to_string(),
                                        to: None,
                                    }));
                                    ui.close_menu();
                                }
                            }
                        });
                    });
                    ui.separator();
                    let can_pack = command::is_enabled(&AppCommand::PromptSavePeptides, &self.state)
                        && self.state.peptides.ids().len() > 1;
                    if ui
                        .add_enabled(can_pack, egui::Button::new("Save All Peptides to One File\u{2026}"))
                        .on_hover_text("Write every open peptide to one .sfpep file, a >name record each (opening it offers to unpack it)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::PromptSavePeptides);
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui
                        .button("Assembly Wizard\u{2026}")
                        .on_hover_text("Plan a restriction-ligation, Golden Gate or Gibson assembly: choose the parts and how each is made, see the overhangs or overlaps and the primers to order, then build (assembly-design)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenAssemblyWizard);
                        ui.close_menu();
                    }
                    if ui.button("New Assembly…").clicked() {
                        menu_cmds.push(AppCommand::NewRecipe);
                        ui.close_menu();
                    }
                    let can_close = command::is_enabled(&AppCommand::CloseDoc, &self.state);
                    if ui
                        .add_enabled(
                            can_close,
                            crate::keymap::bound_item(keys, "close_doc", "Close"),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::CloseDoc);
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            can_close,
                            crate::keymap::bound_item(keys, "close_all", "Close All"),
                        )
                        .on_hover_text("Close every tab; a document with unsaved changes asks first (the close-all verb)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::CloseTabs { keep: None });
                        ui.close_menu();
                    }
                    ui.separator();
                    let can_save = command::is_enabled(&AppCommand::SaveActive, &self.state);
                    if ui
                        .add_enabled(
                            can_save,
                            crate::keymap::bound_item(keys, "save", "Save"),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::SaveActive);
                        ui.close_menu();
                    }
                    let can_save_as =
                        command::is_enabled(&AppCommand::OpenSaveAs { view: None }, &self.state);
                    if ui
                        .add_enabled(
                            can_save_as,
                            crate::keymap::bound_item(keys, "save_as", "Save As…"),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenSaveAs { view: None });
                        ui.close_menu();
                    }
                    // ── Revert (reload from disk) ──
                    let revert = AppCommand::OpenRevertConfirm { view: None };
                    let can_revert = command::is_enabled(&revert, &self.state);
                    if ui
                        .add_enabled(can_revert, egui::Button::new("Revert to Saved"))
                        .clicked()
                    {
                        menu_cmds.push(revert);
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui
                        .add(crate::keymap::bound_item(keys, "quit", "Quit"))
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::Quit);
                        ui.close_menu();
                    }
                });
                ui.menu_button("Edit", |ui| {
                    // ── Undo / Redo ──
                    let undo_req = ViewerRequest::Undo {
                        target: Target::active(),
                    };
                    let can_undo =
                        command::is_enabled(&AppCommand::Viewer(undo_req.clone()), &self.state);
                    if ui
                        .add_enabled(
                            can_undo,
                            crate::keymap::menu_item(
                                "Undo",
                                egui::Modifiers::COMMAND,
                                egui::Key::Z,
                            ),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::Viewer(undo_req));
                        ui.close_menu();
                    }
                    let redo_req = ViewerRequest::Redo {
                        target: Target::active(),
                    };
                    let can_redo =
                        command::is_enabled(&AppCommand::Viewer(redo_req.clone()), &self.state);
                    if ui
                        .add_enabled(
                            can_redo,
                            crate::keymap::menu_item(
                                "Redo",
                                egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
                                egui::Key::Z,
                            ),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::Viewer(redo_req));
                        ui.close_menu();
                    }
                    ui.separator();

                    // ── Cut / Copy / Paste / Delete ── (operands from selection)
                    let range_probe = ViewerRequest::Cut {
                        start: 0,
                        end: 0,
                        target: Target::active(),
                    };
                    // A peptide tab in front: these items act on the peptide (see `PeptideEdit`).
                    let pep = command::peptide::focused_peptide(&self.state).is_some();
                    let pep_can = |op| command::is_enabled(&AppCommand::PeptideEdit(op), &self.state);
                    let has_range_seq =
                        !pep && command::is_enabled(&AppCommand::Viewer(range_probe), &self.state);
                    let has_range = if pep { pep_can(command::PeptideEditOp::Cut) } else { has_range_seq };
                    let copy_probe = ViewerRequest::Copy {
                        start: 0,
                        end: 0,
                        reverse: false,
                        target: Target::active(),
                    };
                    let can_copy = if pep {
                        pep_can(command::PeptideEditOp::Copy)
                    } else {
                        command::is_enabled(&AppCommand::Viewer(copy_probe), &self.state)
                    };
                    if ui
                        .add_enabled(
                            has_range,
                            crate::keymap::menu_item("Cut", egui::Modifiers::COMMAND, egui::Key::X),
                        )
                        .clicked()
                    {
                        if pep {
                            menu_cmds.push(AppCommand::PeptideEdit(command::PeptideEditOp::Cut));
                        } else if let Some((start, end)) = sel_range {
                            // Stage (preview-before-commit), matching the ⌘X
                            // keyboard path — not an immediate mutation.
                            menu_cmds.push(AppCommand::StageEdit(command::StagedEdit::Cut {
                                start,
                                end,
                            }));
                        }
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            can_copy,
                            crate::keymap::menu_item(
                                "Copy",
                                egui::Modifiers::COMMAND,
                                egui::Key::C,
                            ),
                        )
                        .clicked()
                    {
                        if pep {
                            menu_cmds.push(AppCommand::PeptideEdit(command::PeptideEditOp::Copy));
                        } else if let Some((start, end)) = sel_range {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::Copy {
                                start,
                                end,
                                reverse: false,
                                target: Target::active(),
                            }));
                        } else if self
                            .state
                            .workspace
                            .active_view()
                            .is_some_and(|v| v.selection.selected_primer().is_some())
                        {
                            // Bare primer selection — same zero-range trigger as ⌘C.
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::Copy {
                                start: 0,
                                end: 0,
                                reverse: false,
                                target: Target::active(),
                            }));
                        }
                        ui.close_menu();
                    }
                    // Copy As formats need a nucleotide range (not a bare primer).
                    ui.add_enabled_ui(has_range_seq, |ui| {
                        crate::menus::submenu(ui, "Copy As", |ui| {
                            if ui
                                .add(crate::keymap::menu_item(
                                    "Reverse Complement",
                                    egui::Modifiers::COMMAND | egui::Modifiers::ALT,
                                    egui::Key::C,
                                ))
                                .on_hover_text(
                                    "Copy the bottom strand: the reverse complement of the selection. For a \
                                     fragment selected cut to cut, exactly the fragment's bottom strand.",
                                )
                                .clicked()
                            {
                                if let Some((start, end)) = sel_rev_range {
                                    menu_cmds.push(AppCommand::Viewer(ViewerRequest::Copy {
                                        start,
                                        end,
                                        reverse: true,
                                        target: Target::active(),
                                    }));
                                }
                                ui.close_menu();
                            }
                            if ui
                                .add(crate::keymap::menu_item(
                                    "Amino Acids",
                                    egui::Modifiers::COMMAND | egui::Modifiers::SHIFT,
                                    egui::Key::C,
                                ))
                                .clicked()
                            {
                                if let Some((start, end)) = sel_range {
                                    menu_cmds.push(AppCommand::CopyAminoAcids { start, end });
                                }
                                ui.close_menu();
                            }
                        });
                    });
                    let paste_req = ViewerRequest::Paste {
                        pos: paste_pos,
                        end: (paste_end > paste_pos).then_some(paste_end),
                        target: Target::active(),
                    };
                    let can_paste = if pep {
                        pep_can(command::PeptideEditOp::Paste)
                    } else {
                        command::is_enabled(&AppCommand::Viewer(paste_req.clone()), &self.state)
                    };
                    if ui
                        .add_enabled(
                            can_paste,
                            crate::keymap::menu_item(
                                "Paste",
                                egui::Modifiers::COMMAND,
                                egui::Key::V,
                            ),
                        )
                        .clicked()
                    {
                        if pep {
                            menu_cmds.push(AppCommand::PeptideEdit(command::PeptideEditOp::Paste));
                        } else {
                            // Stage the paste (preview), matching the ⌘V keyboard path.
                            menu_cmds.push(AppCommand::StageEdit(command::StagedEdit::Paste {
                                pos: paste_pos,
                                end: paste_end,
                            }));
                        }
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(has_range, egui::Button::new("Delete"))
                        .clicked()
                    {
                        if pep {
                            menu_cmds.push(AppCommand::PeptideEdit(command::PeptideEditOp::Delete));
                        } else if let Some((start, end)) = sel_range {
                            // Stage the delete (red-struck preview before commit).
                            menu_cmds.push(AppCommand::StageEdit(command::StagedEdit::Delete {
                                start,
                                end,
                            }));
                        }
                        ui.close_menu();
                    }
                    let can_select_all = if pep {
                        pep_can(command::PeptideEditOp::SelectAll)
                    } else {
                        command::is_enabled(&AppCommand::SelectAll, &self.state)
                    };
                    if ui
                        .add_enabled(
                            can_select_all,
                            crate::keymap::menu_item(
                                "Select All",
                                egui::Modifiers::COMMAND,
                                egui::Key::A,
                            ),
                        )
                        .clicked()
                    {
                        menu_cmds.push(if pep { AppCommand::PeptideEdit(command::PeptideEditOp::SelectAll) } else { AppCommand::SelectAll });
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            !pep && command::is_enabled(&AppCommand::Deselect, &self.state),
                            crate::keymap::bound_item(keys, "deselect", "Deselect"),
                        )
                        .on_hover_text(
                            "Drop the selection and the highlights on the sequence (Find hits, \
                             an antibody region shown from the Antibody Properties tab)",
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::Deselect);
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            !pep && command::is_enabled(&AppCommand::InvertSelection, &self.state),
                            crate::keymap::bound_item(keys, "invert_selection", "Invert Selection"),
                        )
                        .on_hover_text(
                            "Select everything outside the current selection. On a circular \
                             sequence that is the arc round through the origin; on a linear one \
                             the selection must touch an end. Alt+click does the same while \
                             extending a selection on a circular sequence.",
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::InvertSelection);
                        ui.close_menu();
                    }
                    ui.separator();

                    // ── Reverse Complement ──
                    if ui
                        .add_enabled(has_range_seq, egui::Button::new("Reverse Complement Selection"))
                        .clicked()
                    {
                        if let Some((start, end)) = sel_range {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::ReverseComplement {
                                start,
                                end,
                                target: Target::active(),
                            }));
                        }
                        ui.close_menu();
                    }
                    ui.separator();

                    // ── Topology (Set Origin / Linearize / Circularize / whole RC) ──
                    let (is_circular, len) = active_topo_len.unwrap_or((false, 0));
                    let has_seq = active_topo_len.is_some() && len > 0;
                    crate::menus::submenu(ui, "Topology", |ui| {
                        if ui
                            .add_enabled(
                                has_seq,
                                egui::Button::new("Reverse Complement (whole molecule)"),
                            )
                            .clicked()
                        {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::ReverseComplement {
                                start: 0,
                                end: len,
                                target: Target::active(),
                            }));
                            ui.close_menu();
                        }
                        ui.separator();
                        if ui
                            .add_enabled(is_circular, egui::Button::new("Set Origin at cursor"))
                            .clicked()
                        {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::SetOrigin {
                                index: Some(paste_pos),
                                feature: None,
                                target: Target::active(),
                            }));
                            ui.close_menu();
                        }
                        if ui
                            .add_enabled(is_circular, egui::Button::new("Linearize at cursor"))
                            .clicked()
                        {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::Linearize {
                                at: Some(paste_pos),
                                target: Target::active(),
                            }));
                            ui.close_menu();
                        }
                        if ui
                            .add_enabled(has_seq && !is_circular, egui::Button::new("Circularize"))
                            .clicked()
                        {
                            menu_cmds.push(AppCommand::Viewer(ViewerRequest::Circularize {
                                origin: None,
                                target: Target::active(),
                            }));
                            ui.close_menu();
                        }
                    });
                    ui.separator();

                    let can_find = command::is_enabled(&AppCommand::OpenFind, &self.state);
                    if ui
                        .add_enabled(
                            can_find,
                            crate::keymap::bound_item(keys, "find", "Find…"),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenFind);
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.add(crate::keymap::bound_item(keys, "open_settings", "Settings…")).clicked() {
                        menu_cmds.push(AppCommand::OpenSettings);
                        ui.close_menu();
                    }
                });
                ui.menu_button("Primers", |ui| {
                    menus::primers_menu(ui, &menu_info, &mut menu_cmds);
                });
                ui.menu_button("Enzymes", |ui| {
                    menus::enzymes_menu(ui, &menu_info, &mut menu_cmds);
                });
                ui.menu_button("Translations", |ui| {
                    menus::translations_menu(ui, &menu_info, &mut menu_cmds);
                });
                ui.menu_button("Features", |ui| {
                    menus::features_menu(ui, &menu_info, &mut menu_cmds);
                });
                ui.menu_button("Tools", |ui| {
                    if ui
                        .add_enabled(
                            command::is_enabled(&AppCommand::OpenSiteClean, &self.state),
                            egui::Button::new("Remove Restriction Sites…"),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenSiteClean);
                        ui.close_menu();
                    }
                    // ── Between DNA and protein ──
                    if ui
                        .add_enabled(
                            command::is_enabled(&AppCommand::OpenTranslateToProtein, &self.state),
                            egui::Button::new("Translate to Protein…"),
                        )
                        .on_hover_text("Make a new protein document from this DNA (translate-to-document)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenTranslateToProtein);
                        ui.close_menu();
                    }
                    if ui
                        .button("Reverse Translate…")
                        .on_hover_text("Make DNA from a protein, or from every open protein or a folder of them, choosing codons by a species' usage and optionally optimizing them (reverse-translate, reverse-translate-batch)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenReverseTranslate);
                        ui.close_menu();
                    }
                    // ── Antibody numbering (proteins) ──
                    let is_protein = command::active_is_protein(&self.state);
                    let numbering = self
                        .state
                        .workspace
                        .active_view
                        .and_then(|v| self.state.seq_views.get(v))
                        .map(|sv| sv.numbering)
                        .unwrap_or_default();
                    crate::menus::submenu(ui, "Antibody numbering", |ui| {
                        crate::menus::numbering_menu(ui, numbering, is_protein, &mut menu_cmds);
                    });
                    if ui
                        .add_enabled(
                            command::is_enabled(&AppCommand::OpenBlast, &self.state),
                            egui::Button::new("BLAST at NCBI\u{2026}"),
                        )
                        .on_hover_text("Search NCBI's public databases with this sequence or its selection, optionally limited to an organism, and open a hit. The sequence is sent to NCBI (the blast verb)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenBlast);
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(is_protein, crate::keymap::bound_item(keys, "reformat_antibody", "Reformat antibody\u{2026}"))
                        .on_hover_text("Give an antibody another constant region isotype and mutations, as a new document: pick the isotype, mutation patterns or typed mutations (L234A, del447, insG264), and adjust the cut point (the reformat verb)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenReformat);
                        ui.close_menu();
                    }
                    if ui
                        .add(egui::Button::new("Library Generator\u{2026}"))
                        .on_hover_text("Build a site-saturation or point-mutation library from a protein or nucleotide template: a degenerate sequence, or every sequence as multi-FASTA, with a statistics file")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenLibraryGenerator);
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(is_protein, egui::Button::new("CDR Graft\u{2026}"))
                        .on_hover_text("Graft this antibody's CDRs onto a human germline framework, with the Vernier positions that may need to go back to the donor's (cdr-graft)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenCdrGraft);
                        ui.close_menu();
                    }
                    if ui
                        .add(egui::Button::new("Liability settings\u{2026}"))
                        .on_hover_text("Choose what the liability scan looks for: the numbering, the least serious hit, the CDR checks and the rules table (config-set protein.liabilities.*, liability-rule-set)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenLiabilitySettings);
                        ui.close_menu();
                    }
                    if ui
                        .add(egui::Button::new("Motif settings\u{2026}"))
                        .on_hover_text("Choose the motifs the Motifs tab looks for in any protein: N-glycosylation sequons, protease sites, tags... (motif-rules, motif-rule-set, motif-rule-remove, motif-rules-reset, config-set protein.motifs.disabled)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenMotifSettings);
                        ui.close_menu();
                    }
                    if ui
                        .add(egui::Button::new("Antibody region settings\u{2026}"))
                        .on_hover_text("The antibody regions the Antibody Properties tab looks for: binding sites, glycosylation, hinge, defined by position in a numbering scheme and/or by sequence (antibody-region-rules, antibody-region-set, antibody-region-remove, antibody-regions-reset)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenRegionSettings);
                        ui.close_menu();
                    }
                    if ui
                        .add(egui::Button::new("Mutation settings\u{2026}"))
                        .on_hover_text("The known Fc mutations, the engineering sets and their categories: view, add, edit and remove (fc-mutations, fc-mutation-set, fc-mutation-remove, fc-mutations-reset)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenMutationSettings);
                        ui.close_menu();
                    }
                    ui.separator();
                    // ── Translation ──
                    let has_range = sel_range.is_some();
                    if ui
                        .add_enabled(has_range, egui::Button::new("Translate in window…"))
                        .clicked()
                    {
                        if let Some((start, end)) = sel_range {
                            menu_cmds.push(AppCommand::OpenTranslation {
                                title: "Selection".to_string(),
                                start,
                                end,
                                strand: seqforge_core::Strand::Forward,
                                frame: 1,
                            });
                        }
                        ui.close_menu();
                    }
                    ui.separator();
                    let label = if crate::cli_install::is_installed() {
                        "Reinstall 'seqforge' CLI to PATH"
                    } else {
                        "Install 'seqforge' CLI to PATH"
                    };
                    if ui
                        .button("Align\u{2026}")
                        .on_hover_text(
                            "Align open documents and files (multiple, pairwise or to a reference: the align verb), or sequencing reads \
                             (Sanger traces, FASTA or GenBank) to their references (the trace-align verb)",
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenAlign);
                        ui.close_menu();
                    }
                    if ui
                        .button("Peptide library...")
                        .on_hover_text("Edit the non-natural residues, modifications, linkers, fatty acids and end groups the peptide editor offers (CSV tables in the config folder)")
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenPeptideLibrary);
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui.button(label).clicked() {
                        menu_cmds.push(AppCommand::InstallCli);
                        ui.close_menu();
                    }
                });
                ui.menu_button("Navigate", |ui| {
                    let can_nav = command::is_enabled(&AppCommand::OpenGoTo, &self.state);
                    if ui
                        .add_enabled(
                            can_nav,
                            crate::keymap::bound_item(keys, "goto", "Go to Position…"),
                        )
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::OpenGoTo);
                        ui.close_menu();
                    }
                });
                ui.menu_button("Window", |ui| {
                    menus::window_menu(ui, &self.state, &mut menu_cmds);
                });
                ui.menu_button("Help", |ui| {
                    if ui.button("About").clicked() {
                        ui.close_menu();
                    }
                    ui.separator();
                    if let Some(release) = &update_available {
                        if ui
                            .button(format!("Download SeqForge {}…", release.version))
                            .on_hover_text(&release.url)
                            .clicked()
                        {
                            ctx.open_url(egui::OpenUrl::new_tab(&release.url));
                            ui.close_menu();
                        }
                    }
                    let can_check = crate::update_check::UpdateCheck::enabled() && !update_busy;
                    if ui
                        .add_enabled(can_check, egui::Button::new("Check for Updates…"))
                        .on_disabled_hover_text(if update_busy {
                            "Checking…"
                        } else {
                            "Only release builds check for updates"
                        })
                        .clicked()
                    {
                        check_for_updates = true;
                        ui.close_menu();
                    }
                    ui.weak(format!("Version {}", crate::update_check::CURRENT));
                });
                // Minimize or restore the left pane (Files) and the right pane (Inspector and Minimap),
                // each with its own button: the right one at the far right, the left one beside it.
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let right = self.state.show_inspector || self.state.show_minimap;
                    if ui
                        .add(
                            // Points toward the edge it minimizes to, and back when minimized.
                            egui::Button::new(if right {
                                egui_phosphor::regular::CARET_LINE_RIGHT
                            } else {
                                egui_phosphor::regular::CARET_LINE_LEFT
                            })
                            .selected(!right),
                        )
                        .on_hover_text(if right {
                            "Minimize the right pane (Inspector and Minimap) (panels --inspector false --minimap false)"
                        } else {
                            "Bring the right pane back (panels --inspector true --minimap true)"
                        })
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::ToggleRightPane);
                    }
                    let left = self.state.show_files;
                    if ui
                        .add(
                            egui::Button::new(if left {
                                egui_phosphor::regular::CARET_LINE_LEFT
                            } else {
                                egui_phosphor::regular::CARET_LINE_RIGHT
                            })
                            .selected(!left),
                        )
                        .on_hover_text(if left {
                            "Minimize the left pane (Files) (panels --files false)"
                        } else {
                            "Bring the left pane back (panels --files true)"
                        })
                        .clicked()
                    {
                        menu_cmds.push(AppCommand::ToggleFiles);
                    }
                });
            });
        });
        for c in menu_cmds {
            enqueue(&mut self.state, c);
        }
        if check_for_updates {
            self.state.update.start(true, ctx);
        }

        // ── Status bar ────────────────────────────────────────────────────────
        // Reads the active view + its buffer. A briefly-held read lock is
        // the only access the status bar needs; no events bus required.
        egui::TopBottomPanel::bottom("status_bar").show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.spacing_mut().item_spacing.x = 12.0;
                let info = self.state.workspace.active_view().and_then(|v| {
                    let buf_arc = self.state.workspace.buffers.get(v.buffer_id)?;
                    let buf = buf_arc.read().ok()?;
                    // Auto-translate the selected feature if it's a CDS (derived,
                    // read-only — decision 8). Frame from `/codon_start`, strand
                    // from the feature. Other kinds translate on demand via the
                    // Translate window, not here.
                    let cds = v.selection.selected_feature().and_then(|fid| {
                        let f = self
                            .state
                            .workspace
                            .buffers
                            .annotations(v.buffer_id)?
                            .get(fid)?;
                        if !self.state.config.theme.kinds.translates(&f.raw_kind) {
                            return None;
                        }
                        // Translate only a single, non-wrapping CDS. A spliced
                        // (`Join`) or origin-wrapping CDS has no single linear
                        // reading frame here; flattening it to `bounds` (`0..len`)
                        // would translate a wrong frame (introns / the whole
                        // molecule). Omit rather than mislead (`plans/span.md`
                        // P5a). Segment-aware CDS translation is a follow-up.
                        let total = buf.text.len();
                        let span = f.location.as_span().filter(|s| !s.wraps(total))?;
                        // Non-wrapping (filtered above) → linear extent is
                        // `start..start+len` (not `end(len)`, which is `0` for a
                        // feature ending exactly at `len`).
                        let (start, end) = (span.start, (span.start + span.len).min(total));
                        if start >= end {
                            return None;
                        }
                        let codon_start = f
                            .qualifiers
                            .get("codon_start")
                            .and_then(|x| x.as_deref())
                            .and_then(|s| s.trim().parse::<usize>().ok())
                            .filter(|n| (1..=3).contains(n))
                            .unwrap_or(1);
                        let protein =
                            seqforge_bio::translate(&buf.text[start..end], f.strand, codon_start);
                        Some((f.label.clone(), protein))
                    });
                    // Tm/%GC of the selected region (Phase 0.5), derived — decision
                    // 8. Feeds the top strand 5'→3' to the NN engine.
                    let sel_qc = v
                        .selection
                        .text_range()
                        .filter(|s| !s.is_cursor())
                        .and_then(|s| {
                            // The bases the selection covers, both arms of one that runs through
                            // the origin (an inverted selection, an Alt-click).
                            let len = buf.text.len();
                            let mut bases: Vec<u8> = Vec::new();
                            for r in s.to_span(len).linear_pieces(len).iter() {
                                bases.extend_from_slice(buf.text.get(r)?);
                            }
                            if bases.is_empty() {
                                return None;
                            }
                            selection_qc(&bases)
                        });
                    Some((
                        v.id,
                        buf.len(),
                        format!("{:?}", buf.topology),
                        v.selection.text_range(),
                        cds,
                        sel_qc,
                    ))
                });
                // An alignment's tab in front: describe the alignment, not the sequence behind it.
                let aln = command::focused_alignment(&self.state)
                    .and_then(|id| self.state.workspace.alignment(id));
                let pep = command::peptide::focused_peptide(&self.state).and_then(|id| self.state.peptides.get(id));
                if let Some(d) = pep {
                    let p = d.peptide.properties(&self.state.peptides.lib, self.state.config.settings.peptide.ph as f64);
                    ui.label(format!("{} residues (peptide)", p.length));
                    if p.length > 0 {
                        ui.label(format!("{:.2} Da", p.avg));
                    }
                } else if let Some(a) = aln {
                    let unit = if a.doc.params.molecule().is_protein() { "aa" } else { "bp" };
                    ui.label(format!(
                        "{} sequences  ·  {} columns ({unit})",
                        a.doc.rows.len(),
                        a.doc.columns()
                    ));
                    if let Some(s) = a.selection {
                        ui.label(format!(
                            "sel columns {}–{}  ({} of {} sequences)",
                            s.start + 1,
                            s.end,
                            s.last_row - s.first_row + 1,
                            a.doc.rows.len()
                        ));
                    }
                } else if let Some((view_id, seq_len, topology, selection, cds, sel_qc)) = info {
                    ui.label(format!("{seq_len} bp  ·  {topology}"));
                    if let Some(sel) = selection {
                        if sel.is_cursor() {
                            ui.label(format!("pos {}", sel.anchor + 1));
                        } else {
                            // The span the selection covers: one that runs through the origin (an
                            // inverted selection) is the long way round, not the stretch between
                            // its two ends.
                            ui.label(selection_status(sel, seq_len));
                        }
                    }
                    // Live Tm/%GC of the selected region (Phase 0.5). Weak, like
                    // the CDS protein below — derived, at-a-glance read-out.
                    if let Some((gc, tm)) = sel_qc {
                        let text = match tm {
                            Some(tm) => format!("Tm {tm:.1} °C  ·  {gc:.1}% GC"),
                            None => format!("{gc:.1}% GC"),
                        };
                        ui.label(egui::RichText::new(text).weak());
                    }
                    // Read-only CDS protein for the selected feature.
                    if let Some((label, protein)) = &cds {
                        let aa = protein.chars().count();
                        let shown: String = protein.chars().take(24).collect();
                        let ellipsis = if aa > 24 { "…" } else { "" };
                        let name = if label.is_empty() {
                            "CDS"
                        } else {
                            label.as_str()
                        };
                        ui.label(
                            egui::RichText::new(format!("{name}: {shown}{ellipsis} ({aa} aa)"))
                                .monospace()
                                .weak(),
                        );
                    }
                    // Staged-edit indicator (Phase 13.6). Lives here rather than
                    // floating in the canvas; the accent color marks the active
                    // staging mode. The track-changes diff wash stays in-canvas.
                    let clipboard = self.state.clipboard.bytes();
                    if let Some(summary) = self
                        .state
                        .seq_views
                        .get(view_id)
                        .and_then(|sv| sv.staged_summary(clipboard))
                    {
                        let accent = ui.visuals().selection.stroke.color;
                        ui.label(
                            egui::RichText::new(format!("{summary}  ·  Enter commit  ·  Esc cancel"))
                                .color(accent),
                        );
                    }
                } else {
                    ui.label("No file open");
                }
            });
        });

        // ── CLI install status window ─────────────────────────────────────────
        if let Some(msg) = self.state.overlays.cli_status().map(str::to_owned) {
            let mut open = true;
            let mut dismiss = false;
            crate::modal::window(ctx, "CLI Install")
                .collapsible(false)
                .resizable(false)
                .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                .open(&mut open)
                .show(ctx, |ui| {
                    ui.label(&msg);
                    ui.add_space(4.0);
                    if ui.button("OK").clicked() {
                        dismiss = true;
                    }
                });
            if !open || dismiss {
                enqueue(&mut self.state, AppCommand::DismissCliStatus);
            }
        }

        // ── Feature modals (Phase 14) ─────────────────────────────────────────
        self.show_feature_modals(ctx);
        self.show_unpack_modal(ctx);
        self.show_peptide_unpack(ctx);
        if self.state.peptide_problems.as_ref().is_some_and(|p| p.show(ctx)) {
            self.state.peptide_problems = None;
        }

        // ── Dock area ─────────────────────────────────────────────────────────
        // The dock always shows what is open (and Welcome when nothing is).
        command::reconcile_dock(&mut self.state);
        let AppState {
            dock_state,
            browser,
            workspace,
            seq_views,
            align_views,
            blast_jobs,
            pending_commands,
            terminal,
            overlays,
            focus,
            minimap,
            config,
            clipboard,
            inspector,
            show_inspector,
            show_terminal,
            show_files,
            show_minimap,
            pane_alignment,
            pane_peptide,
            peptides,
            recipe_combo_selection,
            recipe_fidelity,
            look_cache,
            ..
        } = &mut self.state;

        // Refresh the Inspector's memoized primer projection before the dock
        // reads it (version-keyed; a no-op when nothing changed).
        inspector.set_properties_settings(&config.settings.protein.properties);
        inspector.set_liability_settings(&config.settings.protein.liabilities);
        inspector.set_antibody_settings(&config.settings.protein.antibody);
        inspector.set_motif_settings(&config.settings.protein.motifs);
        inspector.refresh(
            workspace,
            seq_views,
            config.settings.inspector.follow_selection,
        );
        // The numbering for the Antibody Properties tab is worked out on a thread:
        // come back soon to collect it.
        if inspector.busy() {
            ctx.request_repaint_after(std::time::Duration::from_millis(40));
        }

        // ── Terminal: native bottom region (decision 19) ──────────────────────
        // Drawn before the side panels so it spans full width (matches the prior
        // `split_below(root)` look); above the status bar (which is outermost).
        if *show_terminal {
            egui::TopBottomPanel::bottom("terminal_panel")
                .resizable(true)
                .default_height(180.0)
                .show(ctx, |ui| {
                    match terminal.as_mut() {
                        Some(term) => {
                            let has_focus = focus.scope == FocusScope::Terminal
                                && overlays.is_empty()
                                && !crate::modal::active(ctx);
                            term.show(ui, has_focus);
                        }
                        None => {
                            ui.centered_and_justified(|ui| {
                                ui.label(
                                    "Terminal failed to initialise.\nCheck stderr for details.",
                                );
                            });
                        }
                    }
                    if ui.rect_contains_pointer(ui.max_rect())
                        && ui.ctx().input(|i| i.pointer.any_pressed())
                        && focus.scope != FocusScope::Terminal
                    {
                        pending_commands.push((AppCommand::FocusPane(FocusScope::Terminal), None));
                    }
                });
        }

        // ── Files: native left region — workspace navigation (decision 19) ────
        // Browser only; the minimap is document-scoped and lives on the right.
        if *show_files {
            egui::SidePanel::left("files_panel")
                .resizable(true)
                .default_width(220.0)
                .show(ctx, |ui| {
                    browser.open_now = crate::command::file::open_paths(workspace, peptides);
                    browser.open_docs = crate::command::file::open_docs(workspace, peptides);
                    if let Some(path) = browser.show(ui) {
                        pending_commands.push((AppCommand::OpenFile(path), None));
                    }
                    // A click on a document in "Saved elsewhere" or "Unsaved": show its tab.
                    if let Some(tab) = browser.switch_to.take() {
                        let cmd = match tab {
                            crate::tabs::Tab::View(v) => AppCommand::ShowView(v),
                            crate::tabs::Tab::Alignment(id) => AppCommand::ShowAlignment { id },
                            crate::tabs::Tab::Peptide(id) => AppCommand::ShowPeptide(id),
                            _ => return,
                        };
                        pending_commands.push((cmd, None));
                    }
                    // The file menu's disk actions are the `files` verb.
                    for req in std::mem::take(&mut browser.requests) {
                        pending_commands.push((AppCommand::Viewer(req), None));
                    }
                    // Export File…: open the file, then ask where to save it.
                    if let Some(path) = browser.export.take() {
                        pending_commands.push((AppCommand::OpenFile(path), None));
                        pending_commands.push((AppCommand::OpenSaveAs { view: None }, None));
                    }
                    // Right-click → Open in file explorer (the `reveal` verb).
                    if let Some(path) = browser.reveal.take() {
                        pending_commands.push((
                            AppCommand::Viewer(ViewerRequest::Reveal { path: path.display().to_string() }),
                            None,
                        ));
                    }
                    focus_files_on_click(ui, focus, pending_commands);
                });
        }

        // ── Right region — active-document surface (decision 19) ──────────────
        // egui's canonical layout (see its `panels.rs` demo): one resizable
        // *sized* panel + a `CentralPanel` that fills the remainder — never two
        // stacked resizable panels, never a spacer. Role assignment matters: the
        // sized panel wants a stable, bounded size, while the CentralPanel is the
        // *greedy* one and is the natural home for unbounded, list-like content.
        // So the **Minimap** (a fixed sequence overview — bounded) is the sized
        // bottom panel, and the **Inspector** (primer/enzyme lists — unbounded)
        // is the greedy CentralPanel that fills the rest and gets the majority by
        // default. A single divider splits the whole column: drag it up to grow
        // the Minimap (Inspector → 0), down to shrink the Minimap to its small min
        // (Inspector maximized). egui clamps a dragged panel only to its
        // `height_range`, never to content-min (see `TopBottomPanel::show_inside_dyn`),
        // so the divider ranges nearly the full column and each side simply shows
        // whitespace when its content is short. A small Minimap min keeps its
        // handle grabbable; full-hide of either is on the View toggles. The
        // column owns its width; egui owns every height. Minimap clicks are
        // focus-neutral (they only scroll the active view).
        if *show_inspector || *show_minimap {
            egui::SidePanel::right("inspector_panel")
                .resizable(true)
                .default_width(280.0)
                .width_range(220.0..=560.0)
                .show(ctx, |ui| {
                    // Hold the column at the width egui gives it (the dragged
                    // width). A lone `CentralPanel` only occupies its content's
                    // width, so with one of the two hidden the panel collapsed to
                    // its minimum and could not be widened; the minimap's bottom
                    // panel used to span the width and hide this.
                    ui.set_min_width(ui.available_width());
                    match (*show_inspector, *show_minimap) {
                        // Both visible: Minimap = sized bottom panel (single
                        // divider, ~200px default), Inspector = greedy CentralPanel
                        // remainder above it (gets the majority by default).
                        (true, true) => {
                            egui::TopBottomPanel::bottom("minimap_body")
                                .resizable(true)
                                .default_height(200.0)
                                .height_range(48.0..=f32::INFINITY)
                                .show_inside(ui, |ui| {
                                    let look = workspace.active_view.and_then(|v| workspace.view_look(v));
                                    let eff = look_cache.config(config, look.as_deref());
                                    minimap.show(
                                        ui,
                                        workspace,
                                        seq_views,
                                        pending_commands,
                                        &eff,
                                    );
                                });
                            egui::CentralPanel::default().show_inside(ui, |ui| {
                                if let Some(pid) = *pane_peptide {
                                    let look = peptides.get(pid).and_then(|d| d.look.clone());
                                    let eff = look_cache.config(config, look.as_deref());
                                    peptides.show_pane(ui, pid, &eff);
                                    return;
                                }
                                let id = *pane_alignment;
                                let mut draw = |ui: &mut egui::Ui, p: &mut Vec<PendingCommand>| {
                                    if let Some(id) = id {
                                        crate::alignment_view::show_pane(ui, id, workspace, align_views, p);
                                    }
                                };
                                let alignment = id.map(|i| {
                                    (i, &mut draw as &mut dyn FnMut(&mut egui::Ui, &mut Vec<PendingCommand>))
                                });
                                inspector.show(ui, pending_commands, &config.theme, alignment);
                            });
                        }
                        // Only the Inspector: it fills the whole column.
                        (true, false) => {
                            egui::CentralPanel::default().show_inside(ui, |ui| {
                                if let Some(pid) = *pane_peptide {
                                    let look = peptides.get(pid).and_then(|d| d.look.clone());
                                    let eff = look_cache.config(config, look.as_deref());
                                    peptides.show_pane(ui, pid, &eff);
                                    return;
                                }
                                let id = *pane_alignment;
                                let mut draw = |ui: &mut egui::Ui, p: &mut Vec<PendingCommand>| {
                                    if let Some(id) = id {
                                        crate::alignment_view::show_pane(ui, id, workspace, align_views, p);
                                    }
                                };
                                let alignment = id.map(|i| {
                                    (i, &mut draw as &mut dyn FnMut(&mut egui::Ui, &mut Vec<PendingCommand>))
                                });
                                inspector.show(ui, pending_commands, &config.theme, alignment);
                            });
                        }
                        // Only the minimap: it fills the whole column.
                        (false, true) => {
                            egui::CentralPanel::default().show_inside(ui, |ui| {
                                let look = workspace.active_view.and_then(|v| workspace.view_look(v));
                                let eff = look_cache.config(config, look.as_deref());
                                minimap.show(ui, workspace, seq_views, pending_commands, &eff);
                            });
                        }
                        // Unreachable: the column is gated off when both are hidden.
                        (false, false) => {}
                    }
                    // Click anywhere in the pane (outside the minimap's GoTo
                    // targets) → focus the Inspector.
                    if ui.rect_contains_pointer(ui.max_rect())
                        && ui.ctx().input(|i| i.pointer.any_pressed())
                        && focus.scope != FocusScope::Inspector
                    {
                        pending_commands.push((AppCommand::FocusPane(FocusScope::Inspector), None));
                    }
                });
        }

        let n_primers = inspector.primers().len();
        let enzyme_query = inspector.enzyme_query().to_string();
        egui::CentralPanel::default()
            .frame(egui::Frame::central_panel(&ctx.style()).inner_margin(0.0))
            .show(ctx, |ui| {
                // Draggable tabs (default) give native side-by-side — drag a
                // document tab to an edge to split. `show_inside` keeps everything
                // docked (no floating windows), consistent with the native shell.
                DockArea::new(dock_state)
                    .style(Style::from_egui(ui.style()))
                    // The bar's right-hand "close window" x would drop every tab from the dock
                    // without closing the documents (they would reappear at once); each tab's own
                    // x closes its document properly, with the unsaved-changes prompt.
                    .show_leaf_close_all_buttons(false)
                    .show_inside(
                        ui,
                        &mut TabViewer {
                            workspace,
                            seq_views,
                            align_views,
                            blast_jobs,
                            peptides,
                            pending_commands,
                            overlays,
                            focus,
                            clipboard,
                            config: config.clone(),
                            recipe_combo_selection,
                            recipe_fidelity,
                            n_primers,
                            enzyme_query,
                            look_cache,
                        },
                    );
            });

        // ── Derive workspace.active_view from egui_dock's focus (one-way) ─────
        // egui_dock owns the center's tab focus (clicks, drag, tab close). We
        // *mirror* its focused view into the workspace **inline** — not by
        // enqueuing a `SwitchTab`, which could outlive a view being closed in the
        // same frame (→ `ViewNotFound`). Programmatic focus (cycle / CLI `focus`)
        // drives egui's focus via `set_focused_node_and_surface`, so this read
        // agrees with it. Guarded on `contains_key` for resilience to any drift.
        // A peptide's tab in front owns the right-hand pane; any other tab takes it back.
        let front_peptide = match self.state.dock_state.find_active_focused() {
            Some((_rect, Tab::Peptide(id))) => Some(*id),
            _ => None,
        };
        self.state.pane_peptide = front_peptide.filter(|id| self.state.peptides.contains(*id));
        if self.state.pane_peptide.is_some() && self.state.focus.scope != FocusScope::View(ViewId(0)) {
            self.state.focus.set_scope(FocusScope::View(ViewId(0)));
        }
        match self.state.dock_state.find_active_focused() {
            Some((_rect, Tab::View(vid))) => {
                let vid = *vid;
                self.state.pane_alignment = None;
                if self.state.workspace.active_view != Some(vid)
                    && self.state.workspace.views.contains_key(&vid)
                {
                    self.state.workspace.focus_view(vid);
                    self.state.focus.set_scope(FocusScope::View(vid));
                    self.state.events.emit(AppEvent::TabSwitched { view: vid });
                }
            }
            Some((_rect, Tab::Recipe(id))) => {
                self.state.pane_alignment = None;
                // A focused recipe owns keyboard focus; `active_view` stays put
                // (a recipe isn't a view), but the focus scope must follow so the
                // Inspector / status bar don't act on a stale view.
                let id = *id;
                if self.state.focus.scope != FocusScope::Recipe(id) {
                    self.state.focus.set_scope(FocusScope::Recipe(id));
                }
            }
            Some((_rect, Tab::Alignment(id))) => {
                // A focused alignment becomes the one `align-*` verbs act on.
                let id = *id;
                if self.state.workspace.alignments.contains_key(&id)
                    && self.state.workspace.active_alignment != Some(id)
                {
                    self.state.workspace.active_alignment = Some(id);
                }
                if self.state.focus.scope != FocusScope::Alignment(id) {
                    self.state.focus.set_scope(FocusScope::Alignment(id));
                }
                if self.state.workspace.alignments.contains_key(&id) {
                    self.state.pane_alignment = Some(id);
                }
            }
            _ => {}
        }
        // A closed alignment leaves the pane.
        if self.state.pane_alignment.is_some_and(|id| !self.state.workspace.alignments.contains_key(&id)) {
            self.state.pane_alignment = None;
        }

        // ── Drain socket requests ─────────────────────────────────────────────
        // Socket-originated `Open` is converted to `AppCommand::OpenFile` so
        // recents and `seq_view` stay in sync — `Viewer(req)` is the
        // generic pass-through for everything else.
        if let Some(rx) = &self.state.socket_rx {
            while let Ok((req, resp_tx)) = rx.try_recv() {
                let cmd = match req {
                    ViewerRequest::Open { path } => AppCommand::OpenFile(path),
                    other => AppCommand::Viewer(other),
                };
                self.state.pending_commands.push((cmd, Some(resp_tx)));
            }
        }

        // ── Apply commands ────────────────────────────────────────────────────
        // The single mutation site. Drains the queue exactly once per frame;
        // any commands enqueued *during* application (e.g. one variant
        // chaining into another) wait for the next frame, which keeps the
        // lifecycle ordering predictable.
        let cmds: Vec<PendingCommand> = self.state.pending_commands.drain(..).collect();
        // Anything applied below mutates state the UI tree for *this* frame has
        // already been described from, so the result cannot appear until another
        // frame runs. eframe is reactive (`NativeOptions::default()`), so one
        // must be asked for: `socket.rs` requests a repaint when a request
        // *arrives*, which wakes the frame that applies it, but nothing
        // scheduled the frame that would show it. The caret-blink timer
        // (`viewer/mod.rs`, inside `if focused`) masked this whenever a sequence
        // pane held focus; with focus on the Terminal or Inspector the canvas
        // sat stale until the next user input.
        let applied_any = !cmds.is_empty();
        for (cmd, resp_tx) in cmds {
            let result = command::apply(cmd, &mut self.state, &seqforge_session::Bio);
            if let Err(e) = &result {
                eprintln!("[apply error] {e}");
                // A SaveConflict already raised the Overwrite/Reload/Cancel modal
                // (and the socket client sees the structured error); don't also
                // toast it in the GUI.
                if !matches!(e, DispatchError::SaveConflict(_)) {
                    self.state.toasts.error(e.to_string());
                }
            }
            if let Some(tx) = resp_tx {
                // Socket-facing oneshot expects a concrete ViewerResponse.
                // GUI-only commands return Ok(None); map that to Ok so the
                // CLI client sees a successful no-op rather than an error.
                let wire = result.map(|opt| opt.unwrap_or(ViewerResponse::Ok));
                let _ = tx.send(wire);
            }
        }

        // Guarantee the frame that renders what we just applied.
        if applied_any {
            ctx.request_repaint();
        }

        // ── Toast notifications ───────────────────────────────────────────────
        if let Some(m) = self.state.browser.notice.take() {
            self.state.toasts.info(m);
        }
        use crate::update_check::{CURRENT, Outcome};
        match self.state.update.poll() {
            Some(Outcome::Newer(r)) => {
                self.state
                    .toasts
                    .info(format!(
                        "SeqForge {} is available (you have {CURRENT}). Help → Download SeqForge {}… gets it.",
                        r.version, r.version
                    ))
                    .duration(Some(std::time::Duration::from_secs(15)));
            }
            Some(Outcome::UpToDate) => {
                self.state.toasts.success(format!("SeqForge {CURRENT} is the latest version."));
            }
            Some(Outcome::Failed(e)) => {
                self.state.toasts.warning(format!("Could not check for updates: {e}"));
            }
            None => {}
        }
        self.state.toasts.show(ctx);
    }
}

#[cfg(test)]
mod tests {
    use super::{MAX_SELECTION_TM_BP, rebuild_default_dock, selection_qc};
    use crate::tabs::Tab;

    #[test]
    fn default_dock_is_only_the_center_welcome() {
        // Shell regions are native panels now (decision 19); the dock holds only
        // the center — a lone Welcome placeholder until a file opens.
        let cfg = crate::config::Config::default();
        let mut dock = egui_dock::DockState::new(vec![Tab::Welcome]);
        rebuild_default_dock(&mut dock, &cfg);
        let tree = dock.main_surface();
        let tabs: Vec<&Tab> = (0..tree.len())
            .filter_map(|i| match &tree[egui_dock::NodeIndex(i)] {
                egui_dock::Node::Leaf { tabs, .. } => Some(tabs.iter()),
                _ => None,
            })
            .flatten()
            .collect();
        assert_eq!(tabs, vec![&Tab::Welcome], "dock is just the center Welcome");
    }

    #[test]
    fn selection_qc_reports_gc_and_tm_for_an_oligo() {
        // GGGACCGCCT: seqfold's Owczarzy reference oligo (Tm ≈ 51.9 ± 7).
        let (gc, tm) = selection_qc(b"GGGACCGCCT").unwrap();
        assert_eq!(gc, 80.0);
        let tm = tm.expect("oligo-length selection should carry a Tm");
        assert!((tm - 51.9).abs() <= 7.0, "tm {tm} off reference");
    }

    /// Selecting a diversified region must report %GC and simply no Tm — not
    /// crash. Clicking such a feature is what surfaced the thermo panic.
    #[test]
    fn selection_qc_reports_gc_but_no_tm_for_degenerate_sequence() {
        let (gc, tm) = selection_qc(b"AGGTCTCAGGAGNNNNBDNNNVNBSKRRR").unwrap();
        assert!(gc > 0.0, "%GC is still meaningful over ambiguous sequence");
        assert_eq!(tm, None, "a degenerate region has no single Tm");
    }

    #[test]
    fn selection_qc_gc_only_below_two_bp() {
        // A single base: %GC is defined, Tm is not (NN needs a pair).
        let (gc, tm) = selection_qc(b"G").unwrap();
        assert_eq!(gc, 100.0);
        assert!(tm.is_none());
    }

    #[test]
    fn selection_qc_drops_tm_past_the_oligo_cap() {
        // A selection longer than the oligo cap keeps %GC but hides the
        // (meaningless) Tm.
        let long: Vec<u8> = b"AT"
            .iter()
            .copied()
            .cycle()
            .take(MAX_SELECTION_TM_BP + 2)
            .collect();
        let (gc, tm) = selection_qc(&long).unwrap();
        assert_eq!(gc, 0.0);
        assert!(
            tm.is_none(),
            "Tm should be suppressed past {MAX_SELECTION_TM_BP} bp"
        );
    }

    #[test]
    fn selection_qc_none_for_empty() {
        assert!(selection_qc(b"").is_none());
    }
}

#[cfg(test)]
mod whole_app_dialog_tests {
    use super::*;
    use egui::{Event, PointerButton, Pos2, RawInput, Rect, Vec2};

    fn click(pos: Pos2) -> Vec<Vec<Event>> {
        let b = |pressed| Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed,
            modifiers: Default::default(),
        };
        vec![
            vec![Event::PointerMoved(pos)],
            vec![b(true)],
            vec![b(false)],
            vec![],
        ]
    }

    /// Drive the **real** `SeqForgeApp::update` — panels, dock, terminal and all —
    /// with a dialog open, and click the dialog's close button.
    #[test]
    fn a_dialog_in_the_whole_app_is_clickable_and_blocks_the_rest() {
        let dir = std::env::temp_dir().join(format!("sf-whole-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut state = AppState::default();
        state
            .workspace
            .set_feature_kinds_path(Some(dir.join("feature_kinds.csv")));
        state.feature_kinds_dialog = Some(crate::feature_kinds_dialog::FeatureKindsDialog::new());
        // A real document in the dock, the sequence view painting under the dialog.
        let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../seqforge-bio/tests/fixtures/pUC19.gbk");
        enqueue(&mut state, AppCommand::OpenFile(fixture));
        let mut app = SeqForgeApp { state };
        let ctx = egui::Context::default();
        let mut frame = eframe::Frame::_new_kittest();
        let mut t = 0.0;
        let mut run = |app: &mut SeqForgeApp, events: Vec<Event>| {
            t += 0.1;
            let _ = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0))),
                    events,
                    time: Some(t),
                    ..Default::default()
                },
                |ctx| eframe::App::update(app, ctx, &mut frame),
            );
        };
        for _ in 0..8 {
            run(&mut app, vec![]);
        }
        assert!(
            app.state.workspace.active_view().is_some(),
            "the document opened"
        );
        assert!(app.state.feature_kinds_dialog.is_some());
        let rect = ctx
            .memory(|m| m.area_rect(egui::Id::new("Feature Kinds")))
            .expect("dialog laid out");
        let order: Vec<String> = ctx.memory(|m| {
            m.layer_ids()
                .map(|l| format!("{:?}/{:?}", l.order, l.id))
                .collect()
        });
        println!("order: {order:?}  window: {rect:?}");
        let x = Pos2::new(rect.max.x - 14.0, rect.min.y + 12.0);
        for evs in click(x) {
            run(&mut app, evs);
        }
        assert!(
            app.state.feature_kinds_dialog.is_none(),
            "clicking the dialog's close button must close it (order: {order:?})"
        );
    }
}

#[cfg(test)]
mod whole_app_menu_tests {
    use super::*;
    use egui::{Pos2, RawInput, Rect, Vec2};

    /// Text of every shape the layers painted, bottom layer first, in drawing order.
    fn painted(out: &egui::FullOutput) -> Vec<String> {
        fn walk(shape: &egui::Shape, v: &mut Vec<String>) {
            match shape {
                egui::Shape::Text(t) => v.push(t.galley.text().to_string()),
                egui::Shape::Rect(r) => v.push(format!("rect:{:?}", r.fill)),
                egui::Shape::Vec(list) => list.iter().for_each(|s| walk(s, v)),
                _ => {}
            }
        }
        let mut v = Vec::new();
        for c in &out.shapes {
            walk(&c.shape, &mut v);
        }
        v
    }

    struct Harness {
        app: SeqForgeApp,
        ctx: egui::Context,
        frame: eframe::Frame,
        t: f64,
    }

    impl Harness {
        fn new(mut state: AppState) -> Self {
            let fixture = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("../seqforge-bio/tests/fixtures/pUC19.gbk");
            enqueue(&mut state, AppCommand::OpenFile(fixture));
            Self {
                app: SeqForgeApp { state },
                ctx: egui::Context::default(),
                frame: eframe::Frame::_new_kittest(),
                t: 0.0,
            }
        }

        fn run(&mut self, frames: usize) -> egui::FullOutput {
            let mut last = None;
            for _ in 0..frames {
                self.t += 0.1;
                let app = &mut self.app;
                let frame = &mut self.frame;
                last = Some(self.ctx.run(
                    RawInput {
                        screen_rect: Some(Rect::from_min_size(
                            Pos2::ZERO,
                            Vec2::new(1400.0, 900.0),
                        )),
                        time: Some(self.t),
                        ..Default::default()
                    },
                    |ctx| eframe::App::update(app, ctx, frame),
                ));
            }
            last.expect("ran a frame")
        }

        fn command(&mut self, c: AppCommand) {
            enqueue(&mut self.app.state, c);
        }
    }

    /// An alignment tab in front puts an Alignment tab in the right-hand pane; a sequence tab in front
    /// takes it away again. The minimize button is in the menu bar.
    #[test]
    fn the_alignment_pane_lives_in_the_right_hand_pane() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        let before = painted(&h.run(2)).join("
");
        assert!(!before.contains("Alignment"), "a sequence tab is in front");
        let dir = std::env::temp_dir().join("sf-pane-ab1");
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("p.ab1");
        let bases: Vec<u8> = b"ACGTTGCAACGTACGGTCATGCAACGTTGACCA".repeat(3);
        std::fs::write(&path, seqforge_bio::synthetic_ab1(&bases, &vec![34u8; bases.len()], "p")).unwrap();
        h.command(AppCommand::OpenFile(path));
        let with = painted(&h.run(6)).join("
");
        assert!(with.contains("Alignment"), "the pane has an Alignment tab while the alignment is in front");
        assert!(with.contains(egui_phosphor::regular::CARET_LINE_LEFT), "the left minimize button is drawn");
        assert!(with.contains(egui_phosphor::regular::CARET_LINE_RIGHT), "the right minimize button is drawn");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A new peptide opens as a tab with its picture, its text and a Properties pane; typing the
    /// notation redraws it; Save writes the `.sfpep`; the file opens again as the same peptide.
    #[test]
    fn a_peptide_has_a_tab_a_picture_and_a_properties_pane() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: Some("my pep".into()) });
        let blank = painted(&h.run(6)).join("
");
        assert!(h.app.state.peptides.title(h.app.state.pane_peptide.unwrap()).starts_with("my pep"), "the typed name is kept");
        assert!(blank.contains("Notation"), "the text editor is under the picture");
        assert!(blank.contains("Empty peptide"), "the Properties pane waits for residues");
        let id = h.app.state.pane_peptide.expect("the peptide's tab is in front");
        let text = "NH2-A(Aib)K{PEG4-BrAc}C^1GC^1-COOH";
        {
            let lib = h.app.state.peptides.lib.clone();
            h.app.state.peptides.get_mut(id).unwrap().set_text(text, &lib);
        }
        let drawn = painted(&h.run(6)).join("
");
        assert!(drawn.contains("Aib") && drawn.contains("PEG4") && drawn.contains("BrAc"), "the picture shows the parts");
        assert!(drawn.contains("Monoisotopic mass") && drawn.contains("Disulfides"), "the Properties pane lists the numbers");
        assert!(drawn.contains("1 disulfide") || drawn.contains("disulfide"), "{drawn}");
        let dir = std::env::temp_dir().join(format!("sf-pep-app-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("p.sfpep");
        h.command(AppCommand::SavePeptideTo { id, path: path.clone() });
        h.run(2);
        assert_eq!(std::fs::read_to_string(&path).unwrap().trim(), text);
        assert!(!h.app.state.peptides.get(id).unwrap().dirty, "saving clears the star");
        h.command(AppCommand::OpenFile(path.clone()));
        h.run(2);
        assert_eq!(h.app.state.peptides.ids().len(), 1, "the open file is the same tab");
        h.command(AppCommand::CloseDoc);
        h.run(2);
        assert!(h.app.state.peptides.ids().is_empty(), "Ctrl+W closes the peptide");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The Files pane's multi-select export is the `export-files` verb: through the app it writes
    /// the file and says so.
    #[test]
    fn exporting_files_from_the_pane_writes_one_file_and_toasts() {
        let mut h = Harness::new(AppState::default());
        h.run(4);
        let dir = std::env::temp_dir().join(format!("sf-app-export-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("a.fasta"), ">alpha
ACGT
").unwrap();
        std::fs::write(dir.join("b.fasta"), ">beta
GGCC
").unwrap();
        h.command(AppCommand::Viewer(ViewerRequest::ExportFiles {
            paths: vec![dir.join("a.fasta"), dir.join("b.fasta")],
            to: dir.join("both.gb"),
            format: None,
            combine: true,
            overwrite: true,
        }));
        h.run(3);
        let text = std::fs::read_to_string(dir.join("both.gb")).unwrap();
        assert_eq!(text.matches("LOCUS").count(), 2, "{text}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A peptide with unsaved changes is not dropped by closing its tab or quitting: the prompt
    /// comes first, and Discard then lets it go.
    #[test]
    fn unsaved_peptides_are_asked_about_before_closing_or_quitting() {
        let mut h = Harness::new(AppState::default());
        h.run(4);
        h.command(AppCommand::NewPeptide { name: Some("work".into()) });
        h.run(4);
        let id = h.app.state.pane_peptide.expect("open");
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-AAK-COOH", &lib);
        assert!(h.app.state.peptides.get(id).unwrap().dirty);

        let doc = command::UnsavedDoc::Peptide(id);
        h.command(AppCommand::CloseGuarded(doc));
        h.run(2);
        assert!(h.app.state.peptides.contains(id), "still open while the prompt is up");
        assert_eq!(h.app.state.unsaved_prompt, Some((doc, false)));

        h.app.resolve_unsaved(doc, false, DirtyChoice::Cancel);
        h.run(2);
        assert!(h.app.state.peptides.contains(id) && h.app.state.unsaved_prompt.is_none());

        // Quitting finds it too.
        assert_eq!(command::UnsavedDoc::first_dirty(&h.app.state), Some(doc));

        h.app.resolve_unsaved(doc, false, DirtyChoice::Discard);
        h.run(4);
        assert!(!h.app.state.peptides.contains(id), "discarding lets it go");
    }

    /// Clicking the x on a peptide's tab closes it.
    #[test]
    fn the_tab_close_button_closes_a_peptide() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        let dir = std::env::temp_dir().join(format!("sf-pep-x-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("my pep.sfpep");
        std::fs::write(&path, "NH2-A(Aib)K{PEG4-BrAc}C-COOH
").unwrap();
        h.command(AppCommand::OpenFile(path.clone()));
        h.run(4);
        let id = h.app.state.pane_peptide.expect("open");
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-AAK-COOH", &lib);
        h.command(AppCommand::NewPeptide { name: Some("second".into()) });
        h.run(4);
        // A new peptide starts unsaved (closing it would ask); this test is about the plain close.
        let second = h.app.state.pane_peptide.expect("second");
        h.app.state.peptides.get_mut(second).unwrap().dirty = false;

        let out = h.run(6);
        fn walk(shape: &egui::Shape, v: &mut Vec<(String, egui::Pos2)>) {
            match shape {
                egui::Shape::Text(t) => v.push((t.galley.text().to_string(), t.pos)),
                egui::Shape::Vec(list) => list.iter().for_each(|s| walk(s, v)),
                _ => {}
            }
        }
        let mut texts = Vec::new();
        for c in &out.shapes {
            walk(&c.shape, &mut texts);
        }
        let tab = texts.iter().find(|(t, _)| t.starts_with("second")).expect("tab title").1;
        // The x sits just right of the title.
        let pos = egui::Pos2::new(tab.x + 56.0, tab.y + 7.0);
        for (i, ev) in [vec![egui::Event::PointerMoved(pos)], vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed: true, modifiers: Default::default() }], vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed: false, modifiers: Default::default() }], vec![], vec![]].into_iter().enumerate() {
            h.t += 0.1;
            let app = &mut h.app;
            let frame = &mut h.frame;
            let _ = i;
            let _ = h.ctx.run(egui::RawInput { screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::Vec2::new(1400.0, 900.0))), time: Some(h.t), events: ev, ..Default::default() }, |ctx| eframe::App::update(app, ctx, frame));
        }
        assert_eq!(h.app.state.peptides.ids().len(), 1, "the x closes the peptide");
    }

    /// Dragging the Save dialog by its title must not change its size.
    #[test]
    fn dragging_the_save_dialog_keeps_its_size() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        h.command(AppCommand::OpenSaveAs { view: None });
        h.run(8);
        let rect = |h: &Harness| -> Option<egui::Rect> {
            let layers: Vec<_> = h.ctx.memory(|m| m.layer_ids().collect());
            layers.into_iter().filter_map(|l| h.ctx.memory(|m| m.area_rect(l.id))).find(|r| r.width() < 1399.0)
        };
        h.run(40);
        let before = rect(&h).expect("the dialog window");
        let start = Pos2::new(before.center().x, before.top() + 10.0);
        let frame = |h: &mut Harness, events: Vec<egui::Event>| {
            h.t += 0.1;
            let app = &mut h.app;
            let fr = &mut h.frame;
            let _ = h.ctx.run(RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0))), time: Some(h.t), events, ..Default::default() }, |ctx| eframe::App::update(app, ctx, fr));
        };
        frame(&mut h, vec![egui::Event::PointerMoved(start)]);
        frame(&mut h, vec![egui::Event::PointerButton { pos: start, button: egui::PointerButton::Primary, pressed: true, modifiers: Default::default() }]);
        for k in 1..=6 {
            let p = start + Vec2::new(-30.0 * k as f32, 8.0 * k as f32);
            frame(&mut h, vec![egui::Event::PointerMoved(p)]);
        }
        let p = start + Vec2::new(-180.0, 48.0);
        frame(&mut h, vec![egui::Event::PointerButton { pos: p, button: egui::PointerButton::Primary, pressed: false, modifiers: Default::default() }]);
        for _ in 0..3 {
            frame(&mut h, vec![]);
        }
        let after = rect(&h).expect("still there");
        eprintln!("before {before:?}\nafter  {after:?}");
        assert!((after.width() - before.width()).abs() < 1.0 && (after.height() - before.height()).abs() < 1.0, "size changed: {before:?} -> {after:?}");
    }

    /// Save As works on a peptide tab even with no sequence open (it was greyed out).
    #[test]
    fn save_as_is_available_on_a_peptide_tab_with_no_sequence_open() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        let save_as = AppCommand::OpenSaveAs { view: None };
        assert!(crate::command::is_enabled(&save_as, &h.app.state));
        h.command(save_as);
        h.run(4);
        assert!(h.app.state.pending_peptide_save.is_some(), "the Save dialog is up for the peptide");
    }


    /// Editing the notation of a saved peptide (its tab title gains a `*`) keeps the text box's
    /// keyboard focus: the tab's id does not follow the title.
    #[test]
    fn the_notation_box_keeps_focus_when_the_first_edit_marks_the_peptide_changed() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        let dir = std::env::temp_dir().join(format!("sf-pep-focus-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("p.sfpep");
        std::fs::write(&path, "NH2-GAK-COOH\n").unwrap();
        h.command(AppCommand::OpenFile(path));
        h.run(6);
        let id = h.app.state.pane_peptide.expect("peptide open");
        assert!(!h.app.state.peptides.get(id).unwrap().dirty);
        // Click into the notation box (bottom of the tab), then type a letter.
        let focused = |h: &Harness| h.ctx.memory(|m| m.focused()).is_some();
        let focus_id = |h: &Harness| h.ctx.memory(|m| m.focused());
        let screen = Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0));
        let frame = |h: &mut Harness, events: Vec<egui::Event>| {
            h.t += 0.1;
            let app = &mut h.app;
            let fr = &mut h.frame;
            let _ = h.ctx.run(RawInput { screen_rect: Some(screen), time: Some(h.t), events, ..Default::default() }, |ctx| eframe::App::update(app, ctx, fr));
        };
        // The notation box: find its text on screen and click on it.
        fn walk(shape: &egui::Shape, v: &mut Vec<(String, Pos2)>) {
            match shape {
                egui::Shape::Text(t) => v.push((t.galley.text().to_string(), t.pos)),
                egui::Shape::Vec(list) => list.iter().for_each(|s| walk(s, v)),
                _ => {}
            }
        }
        let out = h.run(2);
        let mut texts = Vec::new();
        for c in &out.shapes {
            walk(&c.shape, &mut texts);
        }
        let at = texts.iter().find(|(t, _)| t.starts_with("NH2-GAK")).expect("the notation text").1;
        for dy in [4.0f32, 8.0, 12.0] {
            let pos = Pos2::new(at.x + 30.0, at.y + dy);
            frame(&mut h, vec![egui::Event::PointerMoved(pos)]);
            frame(&mut h, vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed: true, modifiers: Default::default() }]);
            frame(&mut h, vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Primary, pressed: false, modifiers: Default::default() }]);
            frame(&mut h, vec![]);
            if focused(&h) {
                break;
            }
        }
        assert!(focused(&h), "a click put the keyboard in a text box");
        let box_id = focus_id(&h);
        // Put the caret after "NH2-" so a typed residue is a readable edit.
        let key = |k: egui::Key| egui::Event::Key { key: k, physical_key: Some(k), pressed: true, repeat: false, modifiers: Default::default() };
        frame(&mut h, vec![key(egui::Key::Home)]);
        for _ in 0..4 {
            frame(&mut h, vec![key(egui::Key::ArrowRight)]);
        }
        frame(&mut h, vec![egui::Event::Text("K".into())]);
        frame(&mut h, vec![]);
        assert!(h.app.state.peptides.get(id).unwrap().text.contains('K') && h.app.state.peptides.get(id).unwrap().text != "NH2-GAK-COOH", "the typing reached the box");
        assert!(h.app.state.peptides.get(id).unwrap().dirty, "the edit marked the peptide changed (its tab title gained a star)");
        assert_eq!(focus_id(&h), box_id, "and the notation box still has the keyboard");
        frame(&mut h, vec![egui::Event::Text("K".into())]);
        frame(&mut h, vec![]);
        let kk = h.app.state.peptides.get(id).unwrap().text.matches('K').count();
        assert!(kk >= 3, "the second keystroke landed too: {}", h.app.state.peptides.get(id).unwrap().text);
    }

    /// Right-clicking the notation box opens its insert menu.
    #[test]
    fn right_clicking_the_notation_box_opens_the_insert_menu() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(6);
        let id = h.app.state.pane_peptide.expect("a peptide");
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-GAK-COOH", &lib);
        fn walk(shape: &egui::Shape, v: &mut Vec<(String, Pos2)>) {
            match shape {
                egui::Shape::Text(t) => v.push((t.galley.text().to_string(), t.pos)),
                egui::Shape::Vec(list) => list.iter().for_each(|s| walk(s, v)),
                _ => {}
            }
        }
        let out = h.run(3);
        let mut texts = Vec::new();
        for c in &out.shapes {
            walk(&c.shape, &mut texts);
        }
        let at = texts.iter().find(|(t, _)| t.starts_with("NH2-GAK")).expect("the notation text").1;
        let pos = Pos2::new(at.x + 30.0, at.y + 6.0);
        let screen = Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0));
        for ev in [
            vec![egui::Event::PointerMoved(pos)],
            vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Secondary, pressed: true, modifiers: Default::default() }],
            vec![egui::Event::PointerButton { pos, button: egui::PointerButton::Secondary, pressed: false, modifiers: Default::default() }],
            vec![],
        ] {
            h.t += 0.1;
            let app = &mut h.app;
            let fr = &mut h.frame;
            let _ = h.ctx.run(RawInput { screen_rect: Some(screen), time: Some(h.t), events: ev, ..Default::default() }, |ctx| eframe::App::update(app, ctx, fr));
        }
        assert!(h.app.state.peptides.get(id).unwrap().has_text_menu(), "the menu is open");
    }
    /// The undo and redo verbs act on the peptide in front, and are enabled only when it has a step.
    #[test]
    fn undo_and_redo_work_on_a_peptide_tab() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        let id = h.app.state.pane_peptide.expect("a peptide");
        let undo = AppCommand::Viewer(seqforge_core::ViewerRequest::Undo { target: seqforge_core::Target::active() });
        let redo = AppCommand::Viewer(seqforge_core::ViewerRequest::Redo { target: seqforge_core::Target::active() });
        assert!(!crate::command::is_enabled(&undo, &h.app.state));
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-GAK-COOH", &lib);
        assert!(crate::command::is_enabled(&undo, &h.app.state));
        h.command(undo);
        h.run(2);
        assert_eq!(h.app.state.peptides.get(id).unwrap().text, "NH2-COOH");
        assert!(crate::command::is_enabled(&redo, &h.app.state));
        h.command(redo);
        h.run(2);
        assert_eq!(h.app.state.peptides.get(id).unwrap().text, "NH2-GAK-COOH");

        // Ctrl+Z / Ctrl+Shift+Z do the same from the keyboard.
        let key = |h: &mut Harness, shift: bool| {
            h.t += 0.1;
            let mods = egui::Modifiers { ctrl: true, command: true, shift, ..Default::default() };
            let ev = vec![egui::Event::Key { key: egui::Key::Z, physical_key: Some(egui::Key::Z), pressed: true, repeat: false, modifiers: mods }];
            let app = &mut h.app;
            let fr = &mut h.frame;
            let _ = h.ctx.run(RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0))), time: Some(h.t), modifiers: mods, events: ev, ..Default::default() }, |ctx| eframe::App::update(app, ctx, fr));
            h.run(2);
        };
        key(&mut h, false);
        assert_eq!(h.app.state.peptides.get(id).unwrap().text, "NH2-COOH", "Ctrl+Z undoes");
        key(&mut h, true);
        assert_eq!(h.app.state.peptides.get(id).unwrap().text, "NH2-GAK-COOH", "Ctrl+Shift+Z redoes");
    }

    /// Select All, Copy, Cut, Paste and Delete act on the peptide in front (they used to act on the
    /// sequence behind it, or be greyed out).
    #[test]
    fn edit_operations_work_on_a_peptide_tab() {
        use crate::command::PeptideEditOp as Op;
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        let id = h.app.state.pane_peptide.expect("a peptide");
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-GAK-COOH", &lib);
        let text = |h: &Harness| h.app.state.peptides.get(id).unwrap().text.clone();
        let clip = |h: &Harness| crate::clipboard::read_plain_text(&h.app.state.clipboard);
        let on = |h: &Harness, op| crate::command::is_enabled(&AppCommand::PeptideEdit(op), &h.app.state);

        // Nothing selected: Copy and Select All work, Cut and Delete do not.
        assert!(on(&h, Op::Copy) && on(&h, Op::SelectAll) && on(&h, Op::Paste));
        assert!(!on(&h, Op::Cut) && !on(&h, Op::Delete));
        h.command(AppCommand::PeptideEdit(Op::Copy));
        h.run(2);
        assert_eq!(clip(&h).as_deref(), Some("NH2-GAK-COOH"), "no residue selected: the whole peptide");

        // One residue selected: Copy takes it; Paste puts a copy after it; Cut takes it away again.
        h.app.state.peptides.go_to(id, 2).unwrap();
        h.command(AppCommand::PeptideEdit(Op::Copy));
        h.run(2);
        assert_eq!(clip(&h).as_deref(), Some("A"));
        h.command(AppCommand::PeptideEdit(Op::Paste));
        h.run(2);
        assert_eq!(text(&h), "NH2-GAAK-COOH");
        assert!(on(&h, Op::Cut), "the pasted residue is selected");
        h.command(AppCommand::PeptideEdit(Op::Cut));
        h.run(2);
        assert_eq!(text(&h), "NH2-GAK-COOH");
        assert_eq!(clip(&h).as_deref(), Some("A"));

        // Select All then Delete clears the chain; Undo brings it back.
        h.command(AppCommand::PeptideEdit(Op::SelectAll));
        h.run(2);
        h.command(AppCommand::PeptideEdit(Op::Delete));
        h.run(2);
        assert_eq!(text(&h), "NH2-COOH");
        h.app.state.peptides.undo(id);
        assert_eq!(text(&h), "NH2-GAK-COOH");

        // A pasted bond gets a fresh ring number, so it cannot join residues already bonded.
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-AC^1C^1-COOH", &lib);
        h.app.state.peptides.paste_text(id, "C^1C^1").unwrap();
        assert_eq!(text(&h), "NH2-AC^1C^1C^2C^2-COOH");
        assert!(h.app.state.peptides.paste_text(id, "not a peptide!").is_err());
    }

    /// Ctrl+A, Ctrl+C and Ctrl+X work from the keyboard on a peptide tab.
    #[test]
    fn peptide_clipboard_shortcuts_work() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        let id = h.app.state.pane_peptide.expect("a peptide");
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-GAK-COOH", &lib);
        let send = |h: &mut Harness, events: Vec<egui::Event>| {
            h.t += 0.1;
            let mods = egui::Modifiers { ctrl: true, command: true, ..Default::default() };
            let app = &mut h.app;
            let fr = &mut h.frame;
            let _ = h.ctx.run(RawInput { screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0))), time: Some(h.t), modifiers: mods, events, ..Default::default() }, |ctx| eframe::App::update(app, ctx, fr));
            h.run(2);
        };
        let a = egui::Event::Key { key: egui::Key::A, physical_key: Some(egui::Key::A), pressed: true, repeat: false, modifiers: egui::Modifiers { ctrl: true, command: true, ..Default::default() } };
        send(&mut h, vec![a]);
        send(&mut h, vec![egui::Event::Cut]);
        assert_eq!(crate::clipboard::read_plain_text(&h.app.state.clipboard).as_deref(), Some("NH2-GAK-COOH"));
        assert_eq!(h.app.state.peptides.get(id).unwrap().text, "NH2-COOH", "Ctrl+A then Ctrl+X took the chain");
        send(&mut h, vec![egui::Event::Paste("NH2-GAK-COOH".into())]);
        assert_eq!(h.app.state.peptides.get(id).unwrap().text, "NH2-GAK-COOH", "Ctrl+V puts it back");
    }

    /// A peptide saved to a `.sfpep` comes back when the app is relaunched.
    #[test]
    fn saved_peptide_tabs_are_restored_on_relaunch() {
        let dir = std::env::temp_dir().join(format!("sf-pep-restore-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("keep.sfpep");
        std::fs::write(&path, "NH2-GAK-COOH\n").unwrap();
        let mut state = AppState::default();
        let mut session = PersistedSession::default();
        session.workbench.open_paths = vec![path.clone()];
        super::restore_session(&mut state, session, &seqforge_session::Bio);
        let id = state.peptides.find_path(&path).expect("the peptide reopened");
        assert_eq!(state.peptides.get(id).unwrap().text, "NH2-GAK-COOH");
        assert!(state.dock_state.find_tab(&Tab::Peptide(id)).is_some(), "with its tab");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Next / Previous Tab step through peptides (and alignments) as well as sequences.
    #[test]
    fn tab_cycling_includes_peptides() {
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        assert!(h.app.state.pane_peptide.is_some());
        assert!(crate::command::is_enabled(&AppCommand::NextTab, &h.app.state), "a sequence and a peptide: two tabs to cycle");
        h.command(AppCommand::NextTab);
        h.run(3);
        assert!(h.app.state.pane_peptide.is_none(), "on to the sequence");
        h.command(AppCommand::NextTab);
        h.run(3);
        assert!(h.app.state.pane_peptide.is_some(), "and round to the peptide again");
        h.command(AppCommand::PrevTab);
        h.run(3);
        assert!(h.app.state.pane_peptide.is_none(), "back to the sequence");
    }

    /// Go to selects residue N of the peptide in front; Revert to Saved reloads its file (asking
    /// only when it has unsaved changes); saving adds it to the recent files.
    #[test]
    fn go_to_and_revert_work_on_a_peptide_tab() {
        let dir = std::env::temp_dir().join(format!("sf-pep-revert-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("rev.sfpep");
        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::NewPeptide { name: None });
        h.run(4);
        let id = h.app.state.pane_peptide.expect("a peptide");
        let lib = h.app.state.peptides.lib.clone();
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-GAK-COOH", &lib);
        let revert = AppCommand::OpenRevertConfirm { view: None };
        assert!(!crate::command::is_enabled(&revert, &h.app.state), "no file yet");

        h.command(AppCommand::SavePeptideTo { id, path: path.clone() });
        h.run(2);
        assert_eq!(h.app.state.recent_files.first(), Some(&path), "a saved peptide is a recent file");
        assert!(crate::command::is_enabled(&revert, &h.app.state));

        // Go to: the bar's submit selects residue 2 (an out-of-range number is an error).
        assert!(crate::command::is_enabled(&AppCommand::OpenGoTo, &h.app.state));
        h.command(AppCommand::SubmitGoTo { position: 2 });
        h.run(2);
        h.command(AppCommand::PeptideEdit(crate::command::PeptideEditOp::Copy));
        h.run(2);
        assert_eq!(crate::clipboard::read_plain_text(&h.app.state.clipboard).as_deref(), Some("A"));
        assert!(h.app.state.peptides.go_to(id, 9).is_err());
        assert!(!crate::command::is_enabled(&AppCommand::OpenFind, &h.app.state), "Find is for sequences");

        // Clean: Revert reloads at once. Changed: it asks first.
        h.command(revert.clone());
        h.run(2);
        assert!(h.app.state.pending_peptide_revert.is_none());
        h.app.state.peptides.get_mut(id).unwrap().set_text("NH2-GAKF-COOH", &lib);
        h.command(revert);
        h.run(2);
        assert_eq!(h.app.state.pending_peptide_revert, Some(id), "unsaved changes ask first");
        h.command(AppCommand::RevertBuffer { view: None });
        h.run(2);
        let d = h.app.state.peptides.get(id).unwrap();
        assert_eq!(d.text, "NH2-GAK-COOH");
        assert!(!d.dirty && !d.can_undo());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A `.sfpep` of several peptides asks before opening; Unpack writes a folder of one-peptide
    /// files and shows it; Open all makes a tab each; Save All writes the multi-peptide file.
    #[test]
    fn a_multi_peptide_file_unpacks_opens_all_and_is_written_by_save_all() {
        let dir = std::env::temp_dir().join(format!("sf-pep-multi-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let multi = dir.join("lib.sfpep");
        std::fs::write(&multi, ">one
NH2-GAK-COOH
>two
Ac-(Aib)K-NH2
").unwrap();

        let mut h = Harness::new(AppState::default());
        h.run(6);
        h.command(AppCommand::OpenFile(multi.clone()));
        h.run(3);
        assert!(h.app.state.peptide_unpack.is_some(), "the prompt is up");
        assert!(h.app.state.peptides.ids().is_empty(), "nothing opened yet");
        let shown = painted(&h.run(3)).join("
");
        assert!(shown.contains("holds 2 peptides"), "{shown}");

        let source = h.app.state.peptide_unpack.take().unwrap().source;
        crate::command::peptide::unpack(&mut h.app.state, source.clone(), dir.clone(), String::new()).unwrap();
        let out = dir.join("lib");
        assert!(out.join("one.sfpep").exists() && out.join("two.sfpep").exists());
        assert_eq!(h.app.state.browser.root.as_deref(), Some(out.as_path()), "the Files pane shows the folder");

        crate::command::peptide::open_all(&mut h.app.state, source).unwrap();
        h.run(3);
        assert_eq!(h.app.state.peptides.ids().len(), 2);

        let packed = dir.join("all.sfpep");
        h.command(AppCommand::SavePeptidesTo { path: packed.clone() });
        h.run(2);
        let text = std::fs::read_to_string(&packed).unwrap();
        assert!(text.contains(">one
NH2-GAK-COOH") && text.contains(">two"), "{text}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A peptide that does not read (an unknown residue) is listed with the reason in a window that
    /// stays up, whether the file is opened, unpacked or opened as tabs.
    #[test]
    fn peptides_that_do_not_read_are_listed_with_the_reason() {
        let dir = std::env::temp_dir().join(format!("sf-pep-problems-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let multi = dir.join("m.sfpep");
        std::fs::write(&multi, ">good
NH2-GAK-COOH
>typo
NH2-GBZ-COOH
").unwrap();
        let mut h = Harness::new(AppState::default());
        crate::command::peptide::unpack(&mut h.app.state, multi.clone(), dir.clone(), String::new()).unwrap();
        let p = h.app.state.peptide_problems.take().expect("a window lists what was left out");
        assert_eq!(p.items.len(), 1);
        assert_eq!(p.items[0].0, "typo");
        assert!(!p.items[0].1.is_empty(), "with the reason");
        crate::command::peptide::open_all(&mut h.app.state, multi).unwrap();
        assert_eq!(h.app.state.peptide_problems.take().unwrap().items[0].0, "typo");
        let one = dir.join("one.sfpep");
        std::fs::write(&one, "NH2-GBZ-COOH
").unwrap();
        // A single bad file still opens, with its text and the error in the notation box to fix.
        crate::command::peptide::open_file(&mut h.app.state, one.clone()).unwrap();
        assert!(h.app.state.peptide_problems.is_none());
        let id = h.app.state.peptides.find_path(&one).expect("opened as a tab");
        assert!(h.app.state.peptides.get(id).unwrap().error.is_some());
        h.app.state.peptide_problems = Some(crate::peptide_unpack::Problems { heading: "x".into(), items: vec![("one.sfpep".into(), "y".into())] });
        h.run(3);
        assert!(h.app.state.peptide_problems.is_some(), "it stays until closed");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Pressing the Inspector's "Add primer" in a real document (with and without a
    /// selected range) must keep the app running.
    #[test]
    fn add_primer_in_the_inspector_does_not_crash_the_app() {
        for select in [false, true] {
            let mut h = Harness::new(AppState::default());
            h.run(8);
            if select {
                h.command(AppCommand::Select(seqforge_core::ViewSelection::Text(
                    seqforge_core::Selection::range(100, 130),
                )));
                h.run(3);
            }
            let pending = h.app.state.inspector.press_add_primer();
            for (c, _) in pending {
                h.command(c);
            }
            h.run(10);
            assert!(h.app.state.inspector.is_editing(), "the create editor is open");
        }
    }

    #[test]
    fn the_quick_buttons_are_drawn_above_the_sequence() {
        let mut h = Harness::new(AppState::default());
        let out = h.run(8);
        let text = painted(&out).join("\n");
        for icon in [
            egui_phosphor::regular::ARROWS_LEFT_RIGHT,
            egui_phosphor::regular::ARROW_FAT_RIGHT,
            egui_phosphor::regular::SCISSORS,
            egui_phosphor::regular::TEXT_AA,
        ] {
            assert!(text.contains(icon), "quick button {icon:?} missing");
        }
    }

    #[test]
    fn the_menu_bar_has_the_new_menus_in_order_and_view_is_now_window() {
        let mut h = Harness::new(AppState::default());
        let out = h.run(8);
        let all = painted(&out);
        // The menu titles, in drawing order, among everything painted.
        let order = [
            "File",
            "Edit",
            "Primers",
            "Enzymes",
            "Translations",
            "Features",
            "Tools",
            "Navigate",
            "Window",
            "Help",
        ];
        let mut at = 0;
        for title in order {
            let found = all[at..].iter().position(|t| t == title);
            assert!(
                found.is_some(),
                "{title} missing or out of order in {all:?}"
            );
            at += found.unwrap() + 1;
        }
        assert!(
            !all.iter().any(|t| t == "View"),
            "there is no View menu any more"
        );
    }

    #[test]
    fn every_new_dialog_opens_draws_and_is_centred() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        let screen_centre = Pos2::new(700.0, 450.0);
        let commands = [
            (AppCommand::OpenCommonPrimers, "Common Primers"),
            (
                AppCommand::OpenPrimerDialog(crate::inspector::PrimerMode::Add),
                "Primer",
            ),
            (AppCommand::OpenOrfOptions, "ORF Options"),
            (AppCommand::OpenEnzymeSets, "Enzyme Sets"),
            (AppCommand::OpenDigestDialog, "Digest"),
            (AppCommand::OpenAlign, "Align"),
            (AppCommand::OpenSettings, "Settings"),
            (AppCommand::OpenCommonFeatures, "Common Features"),
        ];
        for (cmd, title) in commands {
            h.command(cmd);
            h.run(8);
            let rect = h
                .ctx
                .memory(|m| m.area_rect(egui::Id::new(title)))
                .unwrap_or_else(|| panic!("{title} was not laid out"));
            let c = rect.center();
            assert!(
                (c.x - screen_centre.x).abs() < 40.0 && (c.y - screen_centre.y).abs() < 60.0,
                "{title} should open at the middle of the screen, not {c:?}"
            );
            // A dialog has a fixed size: it does not creep as it settles or fills,
            // and it never swallows the screen.
            h.run(12);
            let later = h
                .ctx
                .memory(|m| m.area_rect(egui::Id::new(title)))
                .expect("still laid out");
            assert!(
                (later.width() - rect.width()).abs() < 1.0
                    && (later.height() - rect.height()).abs() < 1.0,
                "{title} changed size: {:?} -> {:?}",
                rect.size(),
                later.size()
            );
            assert!(
                later.width() < 1400.0 - 40.0 && later.height() < 900.0 - 80.0,
                "{title} must stay clear of the screen edges, not {:?}",
                later.size()
            );
            // Close it again by dropping the state, as Cancel / ✕ do.
            h.app.state.common_primers_dialog = None;
            h.app.state.primer_dialog = None;
            h.app.state.orf_dialog = None;
            h.app.state.enzyme_sets_dialog = None;
            h.app.state.digest_dialog = None;
            h.app.state.align_dialog = None;
            h.app.state.settings_dialog = None;
            h.app.state.common_features_dialog = None;
            h.run(6);
        }
    }

    /// One frame in which the platform reports a copy with `mods` held (it turns every Ctrl+C
    /// chord into a copy event, never a key).
    fn press_copy(h: &mut Harness, mods: egui::Modifiers) {
        use egui::{Event, Pos2, RawInput, Rect, Vec2};
        h.t += 0.1;
        let (app, frame) = (&mut h.app, &mut h.frame);
        let _ = h.ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0))),
                time: Some(h.t),
                modifiers: mods,
                events: vec![Event::Copy],
                ..Default::default()
            },
            |ctx| eframe::App::update(app, ctx, frame),
        );
        h.run(3); // the copy it queued is carried out
    }

    #[test]
    fn the_three_copy_chords_copy_the_strand_its_amino_acids_and_the_other_strand() {
        use egui::Modifiers as M;
        let mut h = Harness::new(AppState::default());
        h.run(8);
        let vid = h.app.state.workspace.active_view.expect("pUC19 opened");
        // The first nine bases of the fixture: GAG ATA CCT.
        h.app.state.workspace.view_mut(vid).unwrap().selection =
            seqforge_core::ViewSelection::Text(seqforge_core::Selection::range(0, 9));
        h.app.state.focus.set_scope(crate::focus::FocusScope::View(vid));
        h.run(2);

        press_copy(&mut h, M::COMMAND);
        assert_eq!(h.app.state.clipboard.bytes(), Some(&b"GAGATACCT"[..]), "Ctrl+C: the 5' strand");
        press_copy(&mut h, M::COMMAND | M::SHIFT);
        assert_eq!(h.app.state.clipboard.plain_text(), Some("EIP"), "Ctrl+Shift+C: the amino acids");
        press_copy(&mut h, M::COMMAND | M::ALT);
        assert_eq!(h.app.state.clipboard.bytes(), Some(&b"AGGTATCTC"[..]), "Ctrl+Alt+C: the 3' strand, 5' to 3'");
    }

    /// One frame with `key` pressed (and released in the same frame).
    fn press_key(h: &mut Harness, key: egui::Key) {
        use egui::{Event, Modifiers, Pos2, RawInput, Rect, Vec2};
        h.t += 0.1;
        let ev = |pressed| Event::Key { key, physical_key: None, pressed, repeat: false, modifiers: Modifiers::NONE };
        let (app, frame) = (&mut h.app, &mut h.frame);
        let _ = h.ctx.run(
            RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1400.0, 900.0))),
                time: Some(h.t),
                // A real keyboard also reports the character a key types.
                events: if key == egui::Key::Space {
                    vec![ev(true), Event::Text(" ".into()), ev(false)]
                } else {
                    vec![ev(true), ev(false)]
                },
                ..Default::default()
            },
            |ctx| eframe::App::update(app, ctx, frame),
        );
        h.run(3);
    }

    /// Copying amino acids, opening New…, tabbing to the protein radio and pressing Space
    /// once crashed the program.
    #[test]
    fn tabbing_through_the_new_dialog_and_pressing_space_does_not_crash() {
        use egui::Key;
        let mut h = Harness::new(AppState::default());
        h.run(8);
        let vid = h.app.state.workspace.active_view.expect("pUC19 opened");
        h.app.state.workspace.view_mut(vid).unwrap().selection =
            seqforge_core::ViewSelection::Text(seqforge_core::Selection::range(0, 9));
        h.app.state.focus.set_scope(crate::focus::FocusScope::View(vid));
        h.run(2);
        press_copy(&mut h, egui::Modifiers::COMMAND | egui::Modifiers::SHIFT);
        h.command(AppCommand::OpenNewDocument);
        h.run(4);
        for _ in 0..4 {
            press_key(&mut h, Key::Tab);
        }
        press_key(&mut h, Key::Space);
        h.run(6);
        assert_eq!(h.app.state.new_doc_dialog.as_ref().map(|d| d.kind), Some(crate::new_doc_dialog::Kind::Protein));
        // Enter makes the chosen document (this once froze the app).
        press_key(&mut h, Key::Enter);
        h.run(6);
        assert!(h.app.state.new_doc_dialog.is_none(), "the dialog closed");
        assert!(crate::command::active_is_protein(&h.app.state));
    }

    #[test]
    fn open_from_benchling_asks_for_an_id_and_a_fetched_sequence_opens_as_a_document() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        h.command(AppCommand::OpenBenchling);
        h.run(8);
        let rect = h
            .ctx
            .memory(|m| m.area_rect(egui::Id::new("Open from Benchling")))
            .expect("the dialog was laid out");
        let c = rect.center();
        assert!((c.x - 700.0).abs() < 40.0 && (c.y - 450.0).abs() < 60.0, "centered, not {c:?}");
        // A sequence its thread fetched opens as a new document, the dialog closing.
        let fetched = seqforge_session::benchling::Fetched {
            name: "pFetched".into(),
            registry_id: "PL001".into(),
            molecule: seqforge_core::Molecule::Dna,
            topology: seqforge_core::Topology::Circular,
            sequence: b"ATGAAACCCGGGTTTAAATGA".to_vec(),
            features: Vec::new(),
            primers: Vec::new(),
        };
        let before = h.app.state.workspace.views.len();
        h.command(AppCommand::OpenFetched(Box::new(fetched)));
        h.run(6);
        assert_eq!(h.app.state.workspace.views.len(), before + 1);
        let vid = h.app.state.workspace.active_view.expect("the new document is in front");
        let circular = h
            .app
            .state
            .workspace
            .with_view_buffer(vid, |_v, b, _a| b.is_circular())
            .unwrap();
        assert!(circular);
        h.app.state.benchling_dialog = None;
        h.run(2);
    }

    #[test]
    fn ctrl_n_asks_what_to_make_and_makes_it() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        h.command(AppCommand::OpenNewDocument);
        h.run(8);
        let rect = h
            .ctx
            .memory(|m| m.area_rect(egui::Id::new("New Document")))
            .expect("the dialog was laid out");
        let c = rect.center();
        assert!((c.x - 700.0).abs() < 40.0 && (c.y - 450.0).abs() < 60.0, "centred, not {c:?}");
        // Choosing protein and creating makes a protein document.
        h.app.state.new_doc_dialog.as_mut().unwrap().kind = crate::new_doc_dialog::Kind::Protein;
        let mut cmds = Vec::new();
        let req = h.app.state.new_doc_dialog.as_ref().unwrap().request();
        cmds.push(AppCommand::Viewer(req));
        for c in cmds {
            h.command(c);
        }
        h.run(6);
        assert!(crate::command::active_is_protein(&h.app.state));
    }

    #[test]
    fn the_mutation_settings_dialog_opens_draws_and_is_centred() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        h.app.state.fc_mutations_dialog = Some(crate::fc_mutations_dialog::FcMutationsDialog::new());
        h.run(8);
        let rect = h
            .ctx
            .memory(|m| m.area_rect(egui::Id::new("Mutation Settings")))
            .expect("the dialog was laid out");
        let c = rect.center();
        assert!((c.x - 700.0).abs() < 40.0 && (c.y - 450.0).abs() < 60.0, "centered, not {c:?}");
        assert!(rect.width() < 1360.0 && rect.height() < 820.0, "clear of the edges: {:?}", rect.size());
        h.app.state.fc_mutations_dialog = None;
        h.run(4);
    }

    #[test]
    fn dropped_files_are_opened_and_folders_are_left_to_the_files_pane() {
        let dir = std::env::temp_dir().join(format!("seqforge-drop-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = dir.join("a.fasta");
        std::fs::write(&file, ">a
ACGT
").unwrap();
        let ctx = egui::Context::default();
        let mut input = egui::RawInput::default();
        for p in [&file, &dir] {
            input.dropped_files.push(egui::DroppedFile { path: Some(p.clone()), ..Default::default() });
        }
        let mut got = Vec::new();
        let _ = ctx.run(input, |ctx| got = dropped_file_paths(ctx));
        assert_eq!(got, vec![file]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_motif_settings_dialog_opens_draws_and_is_centred() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        h.app.state.motif_dialog =
            Some(crate::motif_dialog::MotifDialog::new(&seqforge_session::settings::MotifSettings::default()));
        h.run(8);
        let rect = h
            .ctx
            .memory(|m| m.area_rect(egui::Id::new("Motif Settings")))
            .expect("the dialog was laid out");
        let c = rect.center();
        assert!((c.x - 700.0).abs() < 40.0 && (c.y - 450.0).abs() < 60.0, "centered, not {c:?}");
        h.app.state.motif_dialog = None;
        h.run(4);
    }

    #[test]
    fn the_liability_settings_dialog_opens_draws_and_is_centred() {
        let mut h = Harness::new(AppState::default());
        h.run(8);
        h.app.state.liability_dialog = Some(crate::liability_dialog::LiabilityDialog::new(
            &seqforge_session::settings::LiabilitySettings::default(),
        ));
        h.run(8);
        let rect = h
            .ctx
            .memory(|m| m.area_rect(egui::Id::new("Liability Settings")))
            .expect("the dialog was laid out");
        let c = rect.center();
        assert!((c.x - 700.0).abs() < 40.0 && (c.y - 450.0).abs() < 60.0, "centered, not {c:?}");
        assert!(rect.width() < 1360.0 && rect.height() < 820.0, "clear of the edges: {:?}", rect.size());
        h.app.state.liability_dialog = None;
        h.run(4);
    }

    #[test]
    fn the_status_bar_counts_an_inverted_selection_by_what_it_covers() {
        use seqforge_core::Selection;
        let sel = Selection::range(3, 5); // 2 bp of a 10 bp circle
        assert_eq!(selection_status(sel, 10), "sel 4–5  (2 bp)");
        // Inverted: the arc from 5 round through the origin to 3, 8 bp, not 2.
        let inv = seqforge_core::invert_selection(Some(sel), 10, true).unwrap();
        assert_eq!(selection_status(inv, 10), "sel 6–3 through the origin  (8 bp)");
        // An arc that ends exactly at the end is not "through the origin" to 0.
        let tail = seqforge_core::invert_selection(Some(Selection::range(0, 4)), 10, true).unwrap();
        assert_eq!(selection_status(tail, 10), "sel 5–10  (6 bp)");
        assert_eq!(selection_status(Selection::range(0, 10), 10), "sel all  (10 bp)");
        // A wrapping selection is not an editable range.
        assert_eq!(inv.linear_range(), None);
        assert_eq!(sel.linear_range(), Some((3, 5)));
    }

    #[test]
    fn the_find_bar_is_drawn_over_a_sequence_background_colour() {
        let mut state = AppState::default();
        let mut cfg = crate::config::Config::default();
        cfg.theme.ui.sequence_bg = Some(crate::config::theme::HexColor(egui::Color32::from_rgb(
            7, 8, 9,
        )));
        state.config = std::sync::Arc::new(cfg);
        let mut h = Harness::new(state);
        h.run(8);
        h.command(AppCommand::OpenFind);
        let out = h.run(6);
        let all = painted(&out);
        let bg = all
            .iter()
            .position(|t| {
                t.starts_with("rect:") && t.contains("7") && t.contains("8") && t.contains("9")
            })
            .expect("the background is painted");
        let find = all
            .iter()
            .position(|t| t == "Find:")
            .expect("the Find bar is drawn");
        assert!(
            bg < find,
            "the background must be painted before (under) the Find bar"
        );
    }

    /// Settings → Data tables: Restore Defaults asks first, then rewrites that one file from the
    /// program's defaults and the peptide library the app holds reads it again; the other files
    /// are left as the user edited them.
    #[test]
    fn restoring_a_data_table_rewrites_that_file_and_reloads_the_library() {
        use seqforge_session::config_csv::ConfigCsv;
        let dir = std::env::temp_dir().join(format!("sf-restore-table-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut state = AppState::default();
        state.workspace.set_data_dir(Some(dir.clone()));
        let mut h = Harness::new(state);
        h.run(4);
        // The user deletes a row of the residue table and edits the group table.
        let residues = dir.join(ConfigCsv::PeptideResidues.file_name());
        let groups = dir.join(ConfigCsv::PeptideGroups.file_name());
        seqforge_session::peptide_tables::sync_files(&dir).unwrap();
        std::fs::write(&residues, "name,parent,formula,note
Mine,K,C6H14N2O2,
").unwrap();
        std::fs::write(&groups, "name,kind,formula,note
Own,mod,C2H2O,
").unwrap();
        let (lib, w) = seqforge_session::peptide_tables::load(&dir);
        h.app.state.peptides.set_library(lib, w);
        assert!(h.app.state.peptides.lib.residue("Aib").is_none());

        // The page lists every table; Restore Defaults waits for the confirmation.
        h.command(AppCommand::OpenSettingsPage(crate::settings_dialog::Page::DataTables));
        let shown = painted(&h.run(3)).join("
");
        assert!(shown.contains("Peptide residues") && shown.contains("Liability rules"), "{shown}");
        assert!(std::fs::read_to_string(&residues).unwrap().contains("Mine"), "nothing is restored by opening the page");

        h.command(AppCommand::Viewer(seqforge_core::ViewerRequest::ConfigCsvRestore { table: ConfigCsv::PeptideResidues.title().into() }));
        h.run(3);
        let text = std::fs::read_to_string(&residues).unwrap();
        assert!(text.contains("Aib") && !text.contains("Mine"), "the residue file is the shipped one again");
        assert!(h.app.state.peptides.lib.residue("Aib").is_some(), "the open library read it again");
        assert!(std::fs::read_to_string(&groups).unwrap().contains("Own"), "the other table is untouched");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
