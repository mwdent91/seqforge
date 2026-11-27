//! The Inspector pane — a singleton dock pane (right side) that follows the
//! **active view** and surfaces its derived annotations as noun-collections
//! (`plans/primers.md` "Panels / Inspector", ROADMAP decisions 10 + 15).
//!
//! Horizontal sub-tabs (**Primers · Cut sites · Features**) each render a
//! noun-collection table. A **protein** has no enzymes or primers: it shows
//! **Features · Properties · Antibody Properties · Motifs** (the protein's weight, charge, composition…). Editing is
//! **inline-in-pane** (decision 15), not a launcher→center-modal: the selected
//! Features/Primers row expands to a read-only viewer, and an edit gesture (Edit
//! button / double-click) drops it into an inline field editor backed by a
//! pane-local [`FeatureDraft`] / [`PrimerDraft`]. Commit posts one
//! `UpdateFeature` / `UpdatePrimer` (or `AddPrimer`) `ViewerRequest` (= the CLI
//! verb) through the single applier + history; the draft never mutates the
//! buffer. While a field has focus the pane contributes `Pane:Inspector:Editing`,
//! which suppresses single-key user bindings (keymap gate) — otherwise the pane
//! grabs no keys. Read-only nouns (cut-sites) stay non-editable.
//!
//! Like the Files/Terminal regions it holds **no `ViewId`**. The primer
//! projection is the shared `PrimerInfo` shape (same as the CLI `primers list`),
//! memoized on `buffer.version`; features/cut-sites are cheap per-frame reads.

use std::collections::HashSet;
use std::ops::Range;

use seqforge_core::{AlignId, 
    CutSite, CutSiteKey, FeatureId, MethylContext, MethylState, PrimerId, PrimerInfo, Span, ViewId,
};

use crate::command::{AppCommand, PendingCommand};
use crate::config::Theme;
use crate::viewer::PrimerDisplay;
use seqforge_session::Workspace;

mod cutsite;
mod feature;
mod antibody;
mod liabilities;
mod motifs;
mod regions;
mod mutations;
mod primer;
mod primer_dialog;
mod bulk_delete;
mod properties;
mod row;

use feature::*;
use primer::*;
pub(crate) use primer_dialog::{PrimerDialog, PrimerMode};
pub(crate) use bulk_delete::{BulkDeleteDialog, BulkKind};

/// The alignment in front and what draws its pane (see [`InspectorState::show`]).
pub type AlignmentPane<'a> = (AlignId, &'a mut dyn FnMut(&mut egui::Ui, &mut Vec<PendingCommand>));

/// Which noun-collection the pane is showing. Default tab order (decision 15):
/// Features · Enzymes · Primers.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
enum InspectorTab {
    #[default]
    Features,
    /// Enzyme query + grouped cut sites (labelled "Enzymes" — 1.5b).
    CutSites,
    Primers,
    /// A protein's calculated properties (proteins only).
    Properties,
    /// An antibody's germline, CDRs, liabilities and mutations (proteins only).
    Antibody,
    /// The motifs of the motif table found in a protein (proteins only).
    Motifs,
    /// The alignment whose tab is in front: its scores, display settings and consensus.
    Alignment,
}

/// The active view's selected *object*, projected from `ViewSelection` (decision
/// 17). One field replaces the former three parallel `selected_*` fields — they
/// were mutually-exclusive projections of the one selection. Each tab derives its
/// row highlight from this; drives follow-selection (`inspector_tab`).
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum SelectedNoun {
    Feature(FeatureId),
    Primer(PrimerId),
    /// A PCR primer pair (Phase 3.1b) — drives the Primers tab's Run-PCR banner.
    PrimerPair {
        fwd: PrimerId,
        rev: PrimerId,
    },
    CutSite(CutSiteKey),
    /// A fragment from one cut site to another (shift-selected): both highlight.
    CutFragment(CutSiteKey, CutSiteKey),
}

impl SelectedNoun {
    /// The tab that owns this noun — for follow-selection tab switching.
    fn inspector_tab(&self) -> InspectorTab {
        match self {
            SelectedNoun::Feature(_) => InspectorTab::Features,
            SelectedNoun::Primer(_) | SelectedNoun::PrimerPair { .. } => InspectorTab::Primers,
            SelectedNoun::CutSite(_) | SelectedNoun::CutFragment(..) => InspectorTab::CutSites,
        }
    }
}

/// Version-keyed `PrimerInfo` projection for the active view.
struct PrimerCache {
    view: ViewId,
    version: u64,
    primers: Vec<PrimerInfo>,
}

/// What a Properties calculation was for, so it is redone only when one of these changes.
#[derive(Debug, Clone, PartialEq)]
struct PropsKey {
    view: ViewId,
    version: u64,
    selection: Option<(usize, usize)>,
    scale: String,
    ph: u64,
    monoisotopic: bool,
}

/// The Properties tab's last result: the whole protein and the selection.
struct PropsCache {
    key: PropsKey,
    result: Result<
        (
            seqforge_core::ProteinPropsInfo,
            Option<seqforge_core::ProteinPropsInfo>,
        ),
        String,
    >,
}

/// Singleton Inspector state. The active sub-tab + memoized/collected rows for
/// the active view; the pane reads whatever view is active, so there is no
/// per-`ViewId` state to orphan.
#[derive(Default)]
pub struct InspectorState {
    tab: InspectorTab,
    /// Expensive (folding) → version-gated.
    primer_cache: Option<PrimerCache>,
    /// Cheap reads, rebuilt each frame.
    features: Vec<FeatureRow>,
    cut_sites: Vec<CutSite>,
    /// Methylation verdict per site, parallel to `cut_sites` (cached on the
    /// `View`; the tab just reads it — no per-frame evaluation).
    methyl_states: Vec<MethylState>,
    /// The active view's displayed enzyme set (Cut-sites tab manages it — 1.5b).
    active_enzymes: Vec<String>,
    /// Host methylation toggles (Dam/Dcm/CpG) shown as the tab's checkboxes.
    methylation: MethylContext,
    /// The active view's selected object (feature / primer / cut site), synced
    /// from `ViewSelection` each frame. One field (decision 17); each tab derives
    /// its highlight, and it drives follow-selection tab switching.
    selected: Option<SelectedNoun>,
    /// Active inline feature edit (Phase 1.5a). Pane-local; commit emits one
    /// `UpdateFeature`. Reconciled each frame against the live feature set.
    editing: Option<FeatureDraft>,
    /// Active inline primer edit/create (Phase 2.1). Pane-local; commit emits one
    /// `UpdatePrimer` (edit) or `AddPrimer` (create). Edit drafts are reconciled
    /// each frame against the live primer set; a create draft (`id = None`) has no
    /// target to outlive.
    editing_primer: Option<PrimerDraft>,
    /// The active view's current range selection (0-based half-open) + its
    /// template slice, captured each frame — seeds create-from-selection for a new
    /// primer. `None` when there's no range selection (a bare cursor / nothing).
    selection_seed: Option<(Range<usize>, String)>,
    /// The alignment whose tab is in front, as of the last frame (see [`Self::show`]).
    alignment: Option<AlignId>,
    /// A unique default primer name for the next create (decision 9), captured
    /// each frame from `Annotations::suggest_primer_name()`.
    suggested_primer_name: String,
    /// Cut-sites tab: the pane-local enzyme query input (the ⌘E verb, re-homed).
    enzyme_query: String,
    /// Multi-site enzymes whose per-site sub-rows are expanded (pane-local).
    enzyme_expanded: HashSet<String>,
    /// One-shot: grab keyboard focus for the enzyme query next frame (set by ⌘E).
    focus_enzyme_query: bool,
    /// Cut-sites tab: the "Save list…" name row is open.
    saving_list: bool,
    /// Cut-sites tab: the name typed for the list being saved.
    new_list_name: String,
    /// The active view's primer map-overlay display (mirrored for the header
    /// toggles; source of truth stays on the `SequenceView`).
    primer_display: PrimerDisplay,
    /// The active view's feature map visibility (mirrored for the Features-tab
    /// header toggles; source of truth stays on the `SequenceView`).
    feature_visibility: crate::viewer::FeatureVisibility,
    has_view: bool,
    /// The active document is a protein: no Enzymes or Primers tabs, a Properties tab.
    protein: bool,
    /// The Properties options (Settings → Protein), set by the app each frame.
    props_settings: seqforge_session::settings::PropertiesSettings,
    /// A pH picked in the tab, over the setting's.
    ph_override: Option<f64>,
    props: Option<PropsCache>,
    /// The Liabilities options (Settings → Protein), set by the app each frame.
    liab_settings: seqforge_session::settings::LiabilitySettings,
    liab: crate::background::Latest<liabilities::LiabKey, Result<(String, Vec<seqforge_core::LiabilityInfo>), String>>,
    /// What the Liabilities tab wants now (its answer may still be on its way) and the answer
    /// generation its selection was made against.
    liab_want: Option<liabilities::LiabKey>,
    liab_gen: u64,
    /// The Liabilities tab's own filters and selected row.
    liab_class: Option<String>,
    liab_min: usize,
    liab_selected: Option<(usize, usize, String)>,
    /// The Mutations tab: its last calculation, the germline switch and the selected row.
    mutations: crate::background::Latest<mutations::MutKey, Result<seqforge_session::mutations::Found, String>>,
    mut_want: Option<mutations::MutKey>,
    mut_gen: u64,
    mut_germline: bool,
    mut_selected: Option<usize>,
    /// The Regions section of the Antibody tab: the last scan, and the selected row.
    regions: crate::background::Latest<regions::RegionKey, Result<Vec<seqforge_core::RegionInfo>, String>>,
    region_want: Option<regions::RegionKey>,
    region_gen: u64,
    /// The region row whose residues are the selection: (rule, region start, selection start, end).
    region_selected: Option<(String, usize, usize, usize)>,
    /// The CDR definition (Settings → Protein), set by the app each frame, and the CDRs under it.
    antibody_settings: seqforge_session::settings::AntibodySettings,
    cdrs: crate::background::Latest<antibody::CdrKey, Result<(String, Vec<seqforge_core::CdrDomainInfo>), String>>,
    cdr_want: Option<antibody::CdrKey>,
    cdr_gen: u64,
    /// The selected CDR: its domain's position and its start.
    cdr_selected: Option<(usize, usize)>,
    /// The Motifs options (Settings → Protein), set by the app each frame, the last scan, and the
    /// tab's own filter and selected row.
    motif_settings: seqforge_session::settings::MotifSettings,
    motifs: Option<(motifs::MotifKey, Result<Vec<seqforge_core::MotifInfo>, String>)>,
    motif_class: Option<String>,
    motif_selected: Option<(usize, usize, String)>,
}

impl InspectorState {
    /// Hand the pane the Properties options of the live settings.
    pub fn set_properties_settings(&mut self, s: &seqforge_session::settings::PropertiesSettings) {
        if self.props_settings != *s {
            self.props_settings = s.clone();
        }
    }

    /// Rebuild the collections for the active view: primers version-gated
    /// (reuses `seqforge_bio::primer_infos` = the `ListPrimers`/CLI projection);
    /// features + cut-sites (cheap) + the panel selection every frame. Called
    /// once before the dock renders.
    pub fn refresh(
        &mut self,
        workspace: &mut Workspace,
        seq_views: &crate::viewer::SeqViewCache,
        follow_selection: bool,
    ) {
        let Some(view_id) = workspace.active_view else {
            self.clear();
            return;
        };
        let snap = workspace.with_active_buffer(|v, buf, ann| {
            let features: Vec<FeatureRow> = ann
                .iter()
                .map(|f| FeatureRow {
                    id: f.id,
                    label: f.label.clone(),
                    kind: f.raw_kind.clone(),
                    // Exact wrap-aware span for a single region; bounding span for
                    // a spliced `Join` (`Feature::selection_span`).
                    span: f.selection_span(buf.text.len()),
                    strand: f.strand,
                    color: f.custom_color(),
                    note: f.note().unwrap_or_default().to_string(),
                })
                .collect();
            // Create-from-selection seed: a range selection + its template slice.
            let selection_seed = v
                .selection
                .text_range()
                .filter(|s| !s.is_cursor())
                .map(|s| s.ordered())
                .and_then(|(a, b)| {
                    buf.text.get(a..b).map(|slice| {
                        let oligo: String = slice
                            .iter()
                            .map(|&c| c.to_ascii_uppercase() as char)
                            .collect();
                        (a..b, oligo)
                    })
                });
            // Project the one selection to a single object (mutually exclusive).
            let selected = v
                .selection
                .selected_primer_pair()
                .map(|(fwd, rev)| SelectedNoun::PrimerPair { fwd, rev })
                .or_else(|| v.selection.selected_feature().map(SelectedNoun::Feature))
                .or_else(|| v.selection.selected_primer().map(SelectedNoun::Primer))
                .or_else(|| {
                    v.selection
                        .selected_cut_site()
                        .cloned()
                        .map(SelectedNoun::CutSite)
                })
                .or_else(|| match &v.selection {
                    seqforge_core::ViewSelection::CutFragment { from, to, .. } => {
                        Some(SelectedNoun::CutFragment(from.clone(), to.clone()))
                    }
                    _ => None,
                });
            // A protein's selected stretch (for the Properties tab's second column).
            let prop_range = v
                .selection
                .text_range()
                .filter(|s| !s.is_cursor())
                .map(|s| s.ordered());
            (
                buf.version,
                selected,
                features,
                v.cut_sites.clone(),
                v.methyl_states.clone(),
                v.active_enzymes.clone(),
                v.methylation,
                selection_seed,
                ann.suggest_primer_name(),
                buf.molecule.is_protein(),
                prop_range,
            )
        });
        let (
            version,
            selected,
            features,
            cut_sites,
            methyl_states,
            active_enzymes,
            methylation,
            selection_seed,
            suggested_primer_name,
            protein,
            prop_range,
        ) = match snap {
            Ok(t) => t,
            Err(_) => {
                self.clear();
                return;
            }
        };
        self.selection_seed = selection_seed;
        self.suggested_primer_name = suggested_primer_name;
        self.has_view = true;
        self.protein = protein;
        if protein {
            self.refresh_properties(workspace, view_id, version, prop_range);
            let mode = seq_views.get(view_id).map(|sv| sv.numbering).unwrap_or_default();
            let scheme = self.cdr_scheme(mode.liability_scheme());
            self.refresh_liabilities(workspace, view_id, version, scheme);
            self.refresh_cdrs(workspace, view_id, version, scheme);
            self.refresh_mutations(workspace, view_id, version);
            self.refresh_regions(workspace, view_id, version);
            self.refresh_motifs(workspace, view_id, version);
        } else {
            self.props = None;
            self.liab.clear();
            self.mutations.clear();
            self.regions.clear();
            self.cdrs.clear();
            self.motifs = None;
        }
        self.features = features;
        self.cut_sites = cut_sites;
        self.methyl_states = methyl_states;
        self.active_enzymes = active_enzymes;
        self.methylation = methylation;
        self.apply_follow_selection(&selected, follow_selection);
        self.selected = selected;
        // Drop a stale edit draft if its feature was removed (or an edit/undo
        // elsewhere deleted it) — the draft can only outlive one frame if the
        // target still exists.
        if let Some(d) = &self.editing {
            if !self.features.iter().any(|f| f.id == d.id) {
                self.editing = None;
            }
        }
        self.primer_display = seq_views
            .get(view_id)
            .map(|sv| sv.primer_display)
            .unwrap_or_default();
        self.feature_visibility = seq_views
            .get(view_id)
            .map(|sv| sv.feature_visibility.clone())
            .unwrap_or_default();

        let stale = self
            .primer_cache
            .as_ref()
            .is_none_or(|c| c.view != view_id || c.version != version);
        if stale {
            let projected = workspace.with_active_buffer(|_v, buf, ann| {
                let primers: Vec<&seqforge_core::Primer> = ann.primers().collect();
                seqforge_bio::primer_infos(&buf.text, &primers, buf.is_circular())
            });
            if let Ok(primers) = projected {
                self.primer_cache = Some(PrimerCache {
                    view: view_id,
                    version,
                    primers,
                });
            }
        }

        // Drop a stale primer *edit* draft if its primer was removed (undo / a
        // delete elsewhere). A *create* draft (`id = None`) has no target to
        // outlive, so it survives until committed or cancelled.
        if let Some(id) = self.editing_primer.as_ref().and_then(|d| d.id) {
            if !self.primers().iter().any(|p| p.id == id) {
                self.editing_primer = None;
            }
        }

        // Live anneal Tm for an attached draft (①): needs the template, which only
        // `refresh` holds (zero-copy). O(footprint) NN — cheap like the selection
        // Tm readout, so recomputed each frame the editor is open (no memo).
        if let Some(d) = &mut self.editing_primer {
            d.anneal_tm = draft_anneal_tm(d, workspace);
            d.mismatches = primer::draft_mismatches(d, workspace);
        }
    }

    /// Redo the Properties calculation if the protein, the selection or the options changed.
    fn refresh_properties(
        &mut self,
        workspace: &mut Workspace,
        view: ViewId,
        version: u64,
        selection: Option<(usize, usize)>,
    ) {
        let s = &self.props_settings;
        let ph = self.ph_override.unwrap_or(s.ph);
        let key = PropsKey {
            view,
            version,
            // The selection column is off, or there is none: no second calculation.
            selection: selection.filter(|_| s.show_selection),
            scale: s.pk_scale.clone(),
            ph: ph.to_bits(),
            monoisotopic: s.monoisotopic,
        };
        if self.props.as_ref().is_some_and(|c| c.key == key) {
            return;
        }
        let result = workspace
            .with_active_buffer(|_v, buf, _ann| {
                seqforge_session::props::compute(
                    &buf.text,
                    key.selection.map(|r| r.0),
                    key.selection.map(|r| r.1),
                    Some(&key.scale),
                    Some(ph),
                    key.monoisotopic,
                )
            })
            .map_err(|e| e.to_string())
            .and_then(|r| r.map_err(|e| e.to_string()));
        self.props = Some(PropsCache { key, result });
    }

    /// Numbering work is running or waiting to start (a repaint is wanted to collect it).
    pub fn busy(&self) -> bool {
        self.liab.busy() || self.mutations.busy() || self.cdrs.busy()
    }

    fn clear(&mut self) {
        self.has_view = false;
        self.protein = false;
        self.props = None;
        self.liab.clear();
        self.mutations.clear();
        self.regions.clear();
        self.cdrs.clear();
        self.motifs = None;
        self.primer_cache = None;
        self.features.clear();
        self.cut_sites.clear();
        self.methyl_states.clear();
        self.active_enzymes.clear();
        self.methylation = MethylContext::default();
        self.selected = None;
        self.editing = None;
        self.editing_primer = None;
        self.selection_seed = None;
    }

    /// The object the active view's selection projects to (tests read it).
    #[cfg(test)]
    pub(crate) fn selected_noun(&self) -> Option<&SelectedNoun> {
        self.selected.as_ref()
    }

    /// What is typed in (or was chosen for) the Cut-sites pane's enzyme query: an
    /// enzyme list, a preset keyword or a set's name.
    pub(crate) fn enzyme_query(&self) -> &str {
        &self.enzyme_query
    }

    /// Test hook: press the Primers tab's "Add primer" button.
    #[cfg(test)]
    pub(crate) fn press_add_primer(&mut self) -> Vec<PendingCommand> {
        let mut pending = Vec::new();
        self.begin_primer_create(&mut pending);
        pending
    }

    pub(crate) fn primers(&self) -> &[PrimerInfo] {
        self.primer_cache
            .as_ref()
            .map_or(&[], |c| c.primers.as_slice())
    }

    /// Whether an inline editor (feature *or* primer) is capturing input this
    /// frame (drives the `Pane:Inspector:Editing` keymap gate).
    pub fn is_editing(&self) -> bool {
        self.editing.is_some() || self.editing_primer.is_some()
    }

    /// Re-target ⌘E into the pane (Phase 1.5b): switch to the Cut-sites tab and
    /// request focus on its enzyme query field next frame. Called by
    /// `apply_open_enzymes` after ensuring the pane is docked.
    pub fn reveal_enzyme_query(&mut self) {
        self.tab = InspectorTab::CutSites;
        self.focus_enzyme_query = true;
    }

    /// Enter the inline feature editor for `id`, pre-filled — the entry point for
    /// canvas edit/delete gestures routing into the pane (decision 15,
    /// tab-exclusive editing). `arm_delete` opens with the two-step delete
    /// pre-armed (from a Delete gesture / context-menu Delete). Called by
    /// `apply_edit_feature_in_inspector` after docking the pane.
    #[allow(clippy::too_many_arguments)]
    pub fn begin_feature_edit(
        &mut self,
        id: FeatureId,
        label: String,
        kind: String,
        strand: String,
        start: usize,
        end: usize,
        color: Option<[u8; 3]>,
        note: String,
        arm_delete: bool,
    ) {
        self.tab = InspectorTab::Features;
        self.editing = Some(FeatureDraft {
            id,
            label,
            kind,
            strand,
            start,
            end,
            color,
            note,
            needs_focus: true,
            confirm_delete: arm_delete,
        });
    }

    /// Enter the inline **primer** editor for `id`, pre-filled from the primer's
    /// authored fields — the entry point for canvas primer edit/delete gestures
    /// routing into the pane (Phase 2.1, mirroring [`Self::begin_feature_edit`]).
    /// `arm_delete` opens with the two-step delete pre-armed. Seeded from the
    /// authored `Primer` (not the derived projection) so it works even before the
    /// pane's cache is warm.
    pub fn begin_primer_edit(
        &mut self,
        id: PrimerId,
        name: String,
        sequence: String,
        strand: String,
        binding: Option<Span>,
        arm_delete: bool,
    ) {
        self.tab = InspectorTab::Primers;
        let (attached, start, end) = match binding {
            Some(b) => (true, b.start, b.start + b.len),
            None => (false, 0, 0),
        };
        self.editing_primer = Some(PrimerDraft {
            id: Some(id),
            name,
            sequence,
            strand,
            attached,
            start,
            end,
            needs_focus: true,
            confirm_delete: arm_delete,
            qc_cache: None,
            anneal_tm: None,
            mismatches: None,
            insert: Default::default(),
        });
    }

    /// Render the active sub-tab. Row interactions enqueue commands only
    /// (single-applier contract preserved).
    /// `alignment` is the alignment whose tab is in front, with what draws its pane: when there is
    /// one the pane has an **Alignment** tab beside the document's, and comes to it as the
    /// alignment's tab does.
    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        pending: &mut Vec<PendingCommand>,
        theme: &Theme,
        alignment: Option<AlignmentPane<'_>>,
    ) {
        let (align_id, mut align_draw) = match alignment {
            Some((id, f)) => (Some(id), Some(f)),
            None => (None, None),
        };
        // Follow the center: an alignment tab coming to the front brings its tab to the front;
        // when it goes, so does the tab.
        if align_id != self.alignment {
            self.alignment = align_id;
            if align_id.is_some() {
                self.tab = InspectorTab::Alignment;
            }
        }
        if align_id.is_none() && self.tab == InspectorTab::Alignment {
            self.tab = if self.protein { InspectorTab::Properties } else { InspectorTab::Features };
        }
        if !self.has_view {
            match (&mut align_draw, align_id) {
                (Some(draw), Some(_)) => {
                    // Only an alignment is open: its tab alone.
                    ui.add_space(4.0);
                    ui.horizontal(|ui| {
                        ui.add_space(6.0);
                        let _ = ui.selectable_label(true, "Alignment");
                    });
                    ui.separator();
                    draw(ui, pending);
                }
                _ => {
                    ui.add_space(8.0);
                    ui.vertical_centered(|ui| ui.weak("No file open."));
                }
            }
            return;
        }

        // A protein has Features and Properties; a nucleotide document, Features,
        // Enzymes and Primers.
        let valid = if self.tab == InspectorTab::Alignment {
            align_id.is_some()
        } else if self.protein {
            matches!(
                self.tab,
                InspectorTab::Features
                    | InspectorTab::Properties
                    | InspectorTab::Antibody
                    | InspectorTab::Motifs
            )
        } else {
            !matches!(
                self.tab,
                InspectorTab::Properties | InspectorTab::Antibody | InspectorTab::Motifs
            )
        };
        if !valid {
            self.tab = if self.protein {
                InspectorTab::Properties
            } else {
                InspectorTab::Features
            };
        }
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            self.tab_button(ui, InspectorTab::Features, "Features", self.features.len());
            if self.protein {
                self.tab_button(ui, InspectorTab::Properties, "Properties", 0);
                let n = self.antibody_count();
                self.tab_button(ui, InspectorTab::Antibody, "Antibody Properties", n);
                let n = self.motif_count();
                self.tab_button(ui, InspectorTab::Motifs, "Motifs", n);
            } else {
                // "Enzymes" (the tab manages the enzyme set; count = active enzymes).
                self.tab_button(
                    ui,
                    InspectorTab::CutSites,
                    "Enzymes",
                    self.active_enzymes.len(),
                );
                self.tab_button(ui, InspectorTab::Primers, "Primers", self.primers().len());
            }
            if align_id.is_some() {
                self.tab_button(ui, InspectorTab::Alignment, "Alignment", 0);
            }
        });
        ui.separator();

        // Primers-tab header: show-on-map + arrows-vs-bases toggles (drive the
        // PrimerTrack via `SetPrimerDisplay`; the source of truth is the view) +
        // the create-a-primer affordance (inline editor, decision 15).
        if self.tab == InspectorTab::Primers {
            let mut d = self.primer_display;
            let mut changed = false;
            ui.horizontal(|ui| {
                ui.add_space(6.0);
                changed |= ui.checkbox(&mut d.show, "Show on map").changed();
                changed |= ui
                    .add_enabled_ui(d.show, |ui| ui.checkbox(&mut d.bases, "Bases").changed())
                    .inner;
                // ＋ Add primer — inline create (create-from-selection when a range
                // is selected, else a floating oligo). Opens the same inline editor
                // that edits, so the form is inline from day one, never a modal.
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    let from_sel = self.selection_seed.is_some();
                    let hint = if from_sel {
                        "New primer from the selected range"
                    } else {
                        "New floating oligo (no binding)"
                    };
                    if ui
                        .button(format!("{} Add primer", egui_phosphor::regular::PLUS))
                        .on_hover_text(hint)
                        .clicked()
                    {
                        self.begin_primer_create(pending);
                    }
                    if ui
                        .add_enabled(
                            !self.primers().is_empty(),
                            egui::Button::new(format!("{} Delete\u{2026}", egui_phosphor::regular::TRASH)),
                        )
                        .on_hover_text("Pick several primers from a list and delete them together")
                        .clicked()
                    {
                        pending.push((AppCommand::OpenBulkDelete(BulkKind::Primers), None));
                    }
                });
            });
            if changed {
                pending.push((AppCommand::SetPrimerDisplay(d), None));
            }
            ui.separator();
        }

        // Features-tab header: map-visibility toggles (drive the FeaturesTrack via
        // `SetFeatureVisibility`; the source of truth is the view). `source` is a
        // whole-molecule metadata record, hidden by default — surfaced here so it
        // can be brought back.
        if self.tab == InspectorTab::Features {
            let mut v = self.feature_visibility.clone();
            let mut changed = false;
            let mut show_source = !v.hidden_kinds.contains("source");
            ui.horizontal(|ui| {
                ui.add_space(6.0);
                changed |= ui.checkbox(&mut v.show_all, "Show on map").changed();
                if ui
                    .add_enabled(v.show_all, egui::Checkbox::new(&mut show_source, "Source"))
                    .on_hover_text(
                        "Show the GenBank `source` metadata feature (spans the whole molecule)",
                    )
                    .changed()
                {
                    if show_source {
                        v.hidden_kinds.remove("source");
                    } else {
                        v.hidden_kinds.insert("source".to_string());
                    }
                    changed = true;
                }
                ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                    if ui
                        .add_enabled(
                            !self.features.is_empty(),
                            egui::Button::new(format!("{} Delete\u{2026}", egui_phosphor::regular::TRASH)),
                        )
                        .on_hover_text("Pick several features from a list and delete them together")
                        .clicked()
                    {
                        pending.push((AppCommand::OpenBulkDelete(BulkKind::Features), None));
                    }
                });
            });
            if changed {
                pending.push((AppCommand::SetFeatureVisibility(v), None));
            }
            ui.separator();
        }

        match self.tab {
            InspectorTab::Primers => self.show_primers(ui, pending, theme),
            InspectorTab::CutSites => self.show_cutsites(ui, pending, theme),
            InspectorTab::Features => self.show_features(ui, pending, theme),
            InspectorTab::Properties => self.show_properties(ui, pending),
            InspectorTab::Antibody => self.show_antibody(ui, pending, theme),
            InspectorTab::Motifs => self.show_motifs(ui, pending),
            InspectorTab::Alignment => {
                if let Some(draw) = align_draw.as_mut() {
                    draw(ui, pending);
                }
            }
        }
    }

    /// Follow-selection: switch the active tab when the selected *object* changes
    /// (not every frame), so a manual tab switch sticks until the next selection.
    /// `follow == false` → highlight-only (the tab never changes here). Compares
    /// `new` against the still-current `self.selected` (call *before* overwriting).
    fn apply_follow_selection(&mut self, new: &Option<SelectedNoun>, follow: bool) {
        if follow && new.is_some() && *new != self.selected {
            if let Some(n) = new {
                self.tab = n.inspector_tab();
            }
        }
    }

    fn tab_button(&mut self, ui: &mut egui::Ui, tab: InspectorTab, label: &str, count: usize) {
        let text = if count > 0 {
            format!("{label} ({count})")
        } else {
            label.to_string()
        };
        if ui.selectable_label(self.tab == tab, text).clicked() {
            self.tab = tab;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// An alignment's tab in front gives the pane an Alignment tab and brings it forward; the tab goes
    /// when the alignment does. Drawn with nothing else open, it is the pane's only tab.
    #[test]
    fn the_alignment_gets_a_tab_in_the_pane_that_follows_the_center() {
        let mut st = InspectorState::default();
        let theme = Theme::default();
        let ctx = egui::Context::default();
        let mut pending: Vec<PendingCommand> = Vec::new();
        let drew = std::cell::Cell::new(0);
        let mut frame = |st: &mut InspectorState, align: Option<AlignId>| {
            let mut draw = |_ui: &mut egui::Ui, _p: &mut Vec<PendingCommand>| drew.set(drew.get() + 1);
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    let a = align.map(|i| (i, &mut draw as &mut dyn FnMut(&mut egui::Ui, &mut Vec<PendingCommand>)));
                    st.show(ui, &mut pending, &theme, a);
                });
            });
        };
        frame(&mut st, None);
        assert_eq!(drew.get(), 0, "no alignment, nothing to draw");
        frame(&mut st, Some(AlignId(1)));
        assert_eq!(st.tab, InspectorTab::Alignment, "it comes forward with the alignment's tab");
        assert!(drew.get() >= 1, "and draws the alignment's pane even with no sequence open");
        frame(&mut st, None);
        assert_ne!(st.tab, InspectorTab::Alignment, "it goes with it");
    }

    #[test]
    fn reveal_enzyme_query_switches_to_cutsites_and_requests_focus() {
        // ⌘E (apply_open_enzymes) calls this after docking the pane — it must
        // land on the Cut-sites tab and arm the one-shot query focus.
        let mut st = InspectorState {
            tab: InspectorTab::Primers,
            ..Default::default()
        };
        st.reveal_enzyme_query();
        assert_eq!(st.tab, InspectorTab::CutSites);
        assert!(
            st.focus_enzyme_query,
            "query field should be focused next frame"
        );
    }

    #[test]
    fn follow_selection_switches_tab_on_object_change() {
        let mut st = InspectorState {
            tab: InspectorTab::Features,
            ..Default::default()
        };
        // Selecting a primer follows to the Primers tab.
        st.apply_follow_selection(&Some(SelectedNoun::Primer(PrimerId(1))), true);
        assert_eq!(st.tab, InspectorTab::Primers);
        st.selected = Some(SelectedNoun::Primer(PrimerId(1)));

        // A cut-site selection follows to Cut-sites.
        let key = seqforge_core::CutSiteKey {
            enzyme: "EcoRI".into(),
            recognition_start: 4,
        };
        st.apply_follow_selection(&Some(SelectedNoun::CutSite(key.clone())), true);
        assert_eq!(st.tab, InspectorTab::CutSites);
        st.selected = Some(SelectedNoun::CutSite(key));
    }

    /// Draw the pane once.
    fn draw(st: &mut InspectorState) {
        let ctx = egui::Context::default();
        let theme = crate::config::Theme::builtin("default-dark");
        let mut pending: Vec<PendingCommand> = Vec::new();
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| st.show(ui, &mut pending, &theme, None));
        });
    }

    /// "Add primer" opens the inline create editor; drawing it for several frames
    /// (with and without a selection seed) must not panic.
    #[test]
    fn adding_a_primer_draws_the_create_editor_without_panicking() {
        for seed in [None, Some((2..8, "ACGTAC".to_string()))] {
            let mut st = InspectorState {
                tab: InspectorTab::Primers,
                has_view: true,
                selection_seed: seed,
                ..Default::default()
            };
            let ctx = egui::Context::default();
            let theme = crate::config::Theme::builtin("default-dark");
            let mut pending: Vec<PendingCommand> = Vec::new();
            st.begin_primer_create(&mut pending);
            for k in 0..6 {
                let raw = egui::RawInput { time: Some(f64::from(k) * 0.1), ..Default::default() };
                let _ = ctx.run(raw, |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| st.show(ui, &mut pending, &theme, None));
                });
            }
        }
    }

    #[test]
    fn numbering_is_worked_out_off_the_interface_thread_and_the_old_answer_stays_up() {
        use crate::background::Latest;
        use seqforge_core::{Molecule, Topology};
        const FC: &str = "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";
        let vh = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
        let mut ws = Workspace::default();
        // A long one: the kind of sequence that takes a quarter of a second to number.
        let big = format!("{vh}{FC}GGGGSGGGGS{vh}{FC}GGGGSGGGGS{vh}{FC}");
        ws.new_buffer_as("big".into(), big.into_bytes(), Topology::Linear, Molecule::Protein);
        let views = crate::viewer::SeqViewCache::default();
        let mut st = InspectorState {
            liab: Latest::default().threaded(),
            mutations: Latest::default().threaded(),
            cdrs: Latest::default().threaded(),
            ..Default::default()
        };
        // A refresh never does the numbering itself: it only notes what it wants.
        let t0 = std::time::Instant::now();
        st.refresh(&mut ws, &views, false);
        assert!(t0.elapsed() < std::time::Duration::from_millis(100), "refresh took {:?}", t0.elapsed());
        assert!(st.busy() && st.mutation_count() == 0 && st.liability_count() == 0, "nothing yet");
        draw(&mut st); // the tabs draw while it is on its way
        let t0 = std::time::Instant::now();
        while st.busy() && t0.elapsed() < std::time::Duration::from_secs(30) {
            std::thread::sleep(std::time::Duration::from_millis(20));
            st.refresh(&mut ws, &views, false);
        }
        assert!(!st.busy(), "the answers arrived");
        assert!(st.is_antibody());
        let (n_mut, n_liab) = (st.mutation_count(), st.liability_count());
        assert!(n_liab > 0);

        // Another document: until its answer lands the tabs keep the last one.
        ws.new_buffer_as("other".into(), b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ".to_vec(), Topology::Linear, Molecule::Protein);
        st.refresh(&mut ws, &views, false);
        assert!(st.busy());
        assert_eq!((st.mutation_count(), st.liability_count()), (n_mut, n_liab), "the old answer stays up");
        draw(&mut st);
        let t0 = std::time::Instant::now();
        while st.busy() && t0.elapsed() < std::time::Duration::from_secs(30) {
            std::thread::sleep(std::time::Duration::from_millis(20));
            st.refresh(&mut ws, &views, false);
        }
        assert!(!st.is_antibody(), "now the new answer");
    }

    /// The Antibody Properties tab holds the CDRs, liabilities and mutations of an antibody in one
    /// pane; the CDR definition moves the loops; and the Motifs tab works on any protein.
    #[test]
    fn the_antibody_tab_has_its_cdrs_and_the_motifs_tab_works_on_any_protein() {
        use seqforge_core::{Molecule, Topology};
        let vh = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
        let mut ws = Workspace::default();
        ws.new_buffer_as("vh".into(), vh.as_bytes().to_vec(), Topology::Linear, Molecule::Protein);
        let views = crate::viewer::SeqViewCache::default();
        let mut st = InspectorState::default();
        st.refresh(&mut ws, &views, false);
        let cdr = |st: &InspectorState| {
            st.cdrs.current().and_then(|r| r.as_ref().ok()).map(|(s, d)| (s.clone(), d[0].cdrs[0].sequence.clone()))
        };
        // With no definition chosen the CDRs follow the numbering on view (IMGT when it shows none).
        assert_eq!(cdr(&st), Some(("imgt".to_string(), "GFNIKDTY".to_string())));
        st.antibody_settings.cdr_definition = "kabat".into();
        st.refresh(&mut ws, &views, false);
        assert_eq!(cdr(&st), Some(("kabat".to_string(), "DTYIH".to_string())));
        assert!(st.antibody_count() > 0);
        st.tab = InspectorTab::Antibody;
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Antibody);

        // The Motifs tab: a protein that is not an antibody still has its sequons and tags.
        ws.new_buffer_as("p".into(), b"MGSNGTAAHHHHHH".to_vec(), Topology::Linear, Molecule::Protein);
        st.refresh(&mut ws, &views, false);
        assert!(st.motif_count() >= 3, "{}", st.motif_count());
        st.tab = InspectorTab::Motifs;
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Motifs);
        // Switching a rule off in the settings takes its hits away.
        let before = st.motif_count();
        st.motif_settings.disabled = "his-tag".into();
        st.refresh(&mut ws, &views, false);
        assert_eq!(st.motif_count(), before - 1);
        // A DNA document has neither tab.
        ws.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        st.refresh(&mut ws, &views, false);
        draw(&mut st);
        assert_eq!((st.tab, st.motif_count()), (InspectorTab::Features, 0));
    }

    /// The Regions section lists the antibody regions of the table found in an Fc, and is drawn.
    #[test]
    fn the_antibody_tab_lists_the_regions_found() {
        use seqforge_core::{Molecule, Topology};
        let fc = seqforge_bio::constant_reference("human IgG1").expect("the shipped IgG1");
        let mut ws = Workspace::default();
        ws.new_buffer_as("fc".into(), fc.into_bytes(), Topology::Linear, Molecule::Protein);
        let views = crate::viewer::SeqViewCache::default();
        let mut st = InspectorState::default();
        st.refresh(&mut ws, &views, false);
        let found: Vec<String> = st.regions.current().and_then(|r| r.as_ref().ok()).map(|v| v.iter().map(|r| r.rule.clone()).collect()).unwrap_or_default();
        assert!(found.iter().any(|r| r == "fcrn") && found.iter().any(|r| r == "n297-glycan"), "{found:?}");
        assert_eq!(st.region_count(), found.len());
        st.tab = InspectorTab::Antibody;
        draw(&mut st);
        // A DNA document has none.
        ws.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        st.refresh(&mut ws, &views, false);
        assert_eq!(st.region_count(), 0);
    }

    #[test]
    fn the_antibody_tab_is_always_there_and_says_when_it_is_not_an_antibody() {
        use seqforge_core::{Molecule, Topology};
        const FC: &str = "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";
        let mut ws = Workspace::default();
        // An Fc with the N297A change: an antibody whatever numbering is shown over it.
        let seq = FC.replacen("YNSTY", "YASTY", 1);
        ws.new_buffer_as("fc".into(), seq.into_bytes(), Topology::Linear, Molecule::Protein);
        let views = crate::viewer::SeqViewCache::default();
        let mut st = InspectorState::default();
        st.refresh(&mut ws, &views, false);
        assert!(st.is_antibody());
        assert_eq!(st.mutation_count(), 1);
        st.tab = InspectorTab::Antibody;
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Antibody, "a protein always has the tab");

        // Not an antibody: the tab is still there, with nothing in it.
        ws.new_buffer_as("p".into(), b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ".to_vec(), Topology::Linear, Molecule::Protein);
        st.refresh(&mut ws, &views, false);
        assert!(!st.is_antibody());
        assert_eq!(st.mutation_count(), 0);
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Antibody);

        // A DNA document has no Antibody Properties tab.
        ws.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        st.refresh(&mut ws, &views, false);
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Features);
    }

    #[test]
    fn a_protein_has_features_and_properties_and_no_enzymes_or_primers() {
        use seqforge_core::{Molecule, Selection, Topology, ViewSelection};
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as(
            "p".into(),
            b"MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ".to_vec(),
            Topology::Linear,
            Molecule::Protein,
        );
        // Parked on a tab a protein does not have.
        let mut st = InspectorState {
            tab: InspectorTab::Primers,
            ..Default::default()
        };
        st.refresh(&mut ws, &Default::default(), true);
        assert!(st.protein);
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Properties);
        assert!(matches!(
            &st.props.as_ref().expect("calculated").result,
            Ok((whole, None)) if whole.length == 33
        ));
        // A selection adds the second column's numbers.
        ws.view_mut(vid).unwrap().selection = ViewSelection::Text(Selection::range(0, 10));
        st.refresh(&mut ws, &Default::default(), true);
        assert!(matches!(
            &st.props.as_ref().unwrap().result,
            Ok((_, Some(sel))) if sel.length == 10
        ));
        draw(&mut st);
        // The settings decide: no selection column, a different scale and pH.
        st.props_settings.show_selection = false;
        st.props_settings.pk_scale = "EMBOSS".into();
        st.refresh(&mut ws, &Default::default(), true);
        assert!(matches!(
            &st.props.as_ref().unwrap().result,
            Ok((whole, None)) if whole.scale == "EMBOSS"
        ));
        draw(&mut st);
        // A DNA document goes back to the three nucleotide tabs.
        ws.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        st.refresh(&mut ws, &Default::default(), true);
        assert!(!st.protein && st.props.is_none());
        draw(&mut st);
        assert_eq!(st.tab, InspectorTab::Features);
    }

    #[test]
    fn follow_selection_does_not_retrap_manual_tab_switch() {
        // Same object as last frame → no switch, so a manual tab change sticks.
        let mut st = InspectorState {
            tab: InspectorTab::Features, // user manually parked here
            selected: Some(SelectedNoun::Primer(PrimerId(1))),
            ..Default::default()
        };
        st.apply_follow_selection(&Some(SelectedNoun::Primer(PrimerId(1))), true);
        assert_eq!(
            st.tab,
            InspectorTab::Features,
            "unchanged object must not re-yank"
        );
    }

    #[test]
    fn follow_selection_off_is_highlight_only() {
        let mut st = InspectorState {
            tab: InspectorTab::Features,
            ..Default::default()
        };
        st.apply_follow_selection(&Some(SelectedNoun::Primer(PrimerId(1))), false);
        assert_eq!(st.tab, InspectorTab::Features, "follow off never switches");
    }
}
