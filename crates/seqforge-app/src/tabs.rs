use std::sync::Arc;

use seqforge_core::{AlignId, RecipeId, ViewId};
use serde::{Deserialize, Serialize};

use crate::command::{AppCommand, PendingCommand};
use crate::config::Config;
use crate::focus::{FocusScope, FocusState};
use crate::overlay::{self, OverlayStack};
use crate::settings_dialog::LookTarget;
use seqforge_session::Workspace;

/// A leaf in the **center** egui_dock tree.
///
/// The shell regions (Files / Terminal / Inspector) are native panels now
/// (decision 19); the dock manages only the center editor tab strip. Viewer
/// tabs are addressed by `ViewId` directly (egui_dock handles switching,
/// drag-rearrange, split-across-leaves). `Welcome` is the placeholder shown when
/// no view is open, so the center never becomes an empty void.
#[derive(Debug, Clone, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum Tab {
    Welcome,
    View(ViewId),
    /// An assembly-recipe workbench (a non-buffer document spanning many sources).
    Recipe(RecipeId),
    /// An alignment document (a `.sfaln` file, or a fresh result of **Align**).
    Alignment(AlignId),
    /// A BLAST search at NCBI (running or done), by its job number; see `blast_tab`.
    Blast(u64),
    /// A peptide (the peptide editor), by its number; see `peptide_tab`.
    Peptide(u64),
}

pub struct TabViewer<'a> {
    pub workspace: &'a mut Workspace,
    /// Per-view render caches. Borrowed alongside `workspace` rather than
    /// living on it — see `viewer::SeqViewCache`.
    pub seq_views: &'a mut crate::viewer::SeqViewCache,
    pub pending_commands: &'a mut Vec<PendingCommand>,
    /// Per-alignment caches (pair statistics).
    pub align_views: &'a mut crate::alignment_view::AlignViews,
    /// The BLAST searches the dock's BLAST tabs show.
    pub blast_jobs: &'a mut crate::blast_tab::BlastJobs,
    /// The peptides the dock's peptide tabs show.
    pub peptides: &'a mut crate::peptide_tab::Peptides,
    pub overlays: &'a mut OverlayStack,
    pub focus: &'a mut FocusState,
    /// Session clipboard (OS-synced cache); sequence viewer stages Paste from it.
    pub clipboard: &'a mut crate::clipboard::ClipboardState,
    /// Per-frame snapshot of the active config; cheap to clone.
    pub config: Arc<Config>,
    /// Session combo checkbox sets for assembly Run subset.
    pub recipe_combo_selection:
        &'a std::collections::HashMap<RecipeId, std::collections::HashSet<usize>>,
    /// Session fidelity dataset choice (informational; not recipe IR).
    pub recipe_fidelity:
        &'a std::collections::HashMap<RecipeId, Option<seqforge_bio::FidelityDataset>>,
    /// How many primers the active sequence has (for the quick buttons' menus).
    pub n_primers: usize,
    /// The enzyme set chosen in the Cut-sites pane (for the quick buttons' menus).
    pub enzyme_query: String,
    /// The configs files with a look of their own are drawn with.
    pub look_cache: &'a mut crate::file_look::LookCache,
}

impl egui_dock::TabViewer for TabViewer<'_> {
    type Tab = Tab;

    /// A tab's id is the tab itself, not its title: egui_dock's default takes the title text, which
    /// gains an asterisk the moment a document is edited, so a text box in the tab (the peptide
    /// notation) lost the keyboard on the first keystroke.
    fn id(&mut self, tab: &mut Tab) -> egui::Id {
        egui::Id::new(("seqforge_tab", &*tab))
    }

    fn title(&mut self, tab: &mut Tab) -> egui::WidgetText {
        match tab {
            Tab::Welcome => "Welcome".into(),
            Tab::View(vid) => {
                // An asterisk after the name marks a document with unsaved changes (or
                // one that was never saved).
                let name = self.workspace.view(*vid).and_then(|v| {
                    let arc = self.workspace.buffers.get(v.buffer_id)?;
                    let buf = arc.read().ok()?;
                    let star = if buf.dirty { "*" } else { "" };
                    Some(format!("{}{star}", seqforge_session::display_name(&buf)))
                });
                // Focus cue is egui_dock's native tab styling: `Style::from_egui`
                // colors the focused leaf's tab with `strong_text_color()` (white)
                // and the rest with `text_color()` (gray). No hand-painting here.
                name.unwrap_or_else(|| "Untitled".to_string()).into()
            }
            Tab::Recipe(_) => "Assembly".into(),
            Tab::Blast(id) => self.blast_jobs.tab_title(*id).into(),
            Tab::Peptide(id) => self.peptides.title(*id).into(),
            Tab::Alignment(id) => self
                .workspace
                .alignment(*id)
                .map_or_else(
                    || "Alignment".to_string(),
                    |a| {
                        // A dot marks an alignment not yet saved (or changed since).
                        format!("{}{}", a.doc.name, if a.dirty { " \u{2022}" } else { "" })
                    },
                )
                .into(),
        }
    }

    /// Right-click on a tab: Close, Close Others, Close All.
    fn context_menu(
        &mut self,
        ui: &mut egui::Ui,
        tab: &mut Tab,
        _surface: egui_dock::SurfaceIndex,
        _node: egui_dock::NodeIndex,
    ) {
        if matches!(tab, Tab::Welcome) {
            return;
        }
        if ui.button("Close").on_hover_text("Close this tab").clicked() {
            self.on_close(tab);
            ui.close_menu();
        }
        if ui
            .button("Close Others")
            .on_hover_text("Close every tab but this one. A document with unsaved changes asks first, one at a time")
            .clicked()
        {
            self.pending_commands.push((AppCommand::CloseTabs { keep: Some(tab.clone()) }, None));
            ui.close_menu();
        }
        if ui
            .button("Close All")
            .on_hover_text("Close every tab. A document with unsaved changes asks first, one at a time")
            .clicked()
        {
            self.pending_commands.push((AppCommand::CloseTabs { keep: None }, None));
            ui.close_menu();
        }
    }

    /// View + Recipe tabs are user-closeable; Welcome is structural.
    fn closeable(&mut self, tab: &mut Tab) -> bool {
        matches!(tab, Tab::View(_) | Tab::Recipe(_) | Tab::Alignment(_) | Tab::Blast(_) | Tab::Peptide(_))
    }

    /// Route the dock's × button through our command system so close
    /// behavior stays identical to ⌘W (event emission, buffer
    /// cleanup, focus refocus). Returning false tells egui_dock not
    /// to remove the tab from the tree — `CloseTab` does it via
    /// `dock_state.remove_tab` inside `apply()`.
    fn on_close(&mut self, tab: &mut Tab) -> bool {
        match tab {
            Tab::View(vid) => {
                self.pending_commands
                    .push((AppCommand::CloseTab { view: *vid }, None));
                false
            }
            Tab::Recipe(id) => {
                self.pending_commands
                    .push((AppCommand::CloseRecipe { id: *id }, None));
                false
            }
            Tab::Alignment(id) => {
                self.pending_commands.push((
                    AppCommand::CloseGuarded(crate::command::UnsavedDoc::Alignment(*id)),
                    None,
                ));
                false
            }
            Tab::Blast(id) => {
                self.pending_commands.push((AppCommand::CloseBlast { id: *id }, None));
                false
            }
            Tab::Peptide(id) => {
                // `CloseGuarded` removes it, or asks first when it has unsaved changes.
                self.pending_commands.push((AppCommand::CloseGuarded(crate::command::UnsavedDoc::Peptide(*id)), None));
                false
            }
            Tab::Welcome => true,
        }
    }

    fn ui(&mut self, ui: &mut egui::Ui, tab: &mut Tab) {
        let pane_rect = ui.max_rect();
        let pane_scope = match tab {
            Tab::Welcome => FocusScope::View(ViewId(0)),
            Tab::View(vid) => FocusScope::View(*vid),
            Tab::Recipe(id) => FocusScope::Recipe(*id),
            Tab::Alignment(id) => FocusScope::Alignment(*id),
            // A search tab owns no keyboard focus: it is a list to read.
            Tab::Blast(_) | Tab::Peptide(_) => FocusScope::View(ViewId(0)),
        };

        match tab {
            Tab::Welcome => {
                if let Some(cmd) = overlay::show_inline_bar(self.overlays, ui, None) {
                    self.pending_commands.push((cmd, None));
                }
                ui.centered_and_justified(|ui| {
                    ui.vertical_centered(|ui| {
                        ui.add_space(20.0);
                        ui.heading("SeqForge");
                        ui.add_space(8.0);
                        ui.label("No file open.");
                        ui.label("Double-click a .gb or .fasta file in the browser,");
                        ui.label(match self.config.keybindings.text("open_file") {
                            Some(shortcut) => format!("or press {shortcut} to open one."),
                            None => "or use File \u{2192} Open to open one.".to_string(),
                        });
                    });
                });
            }
            Tab::View(vid) => {
                let view_id = *vid;
                // The file's own look (colors and sizes) laid over the app's settings.
                let look = self.workspace.view_look(view_id);
                let file_cfg = self.look_cache.config(&self.config, look.as_deref());
                // Paint the sequence panel's background *first*: anything drawn later
                // (the Find / GoTo bar, the sequence itself) must end up on top of it.
                if let Some(bg) = file_cfg.theme.ui.sequence_bg {
                    ui.painter().rect_filled(ui.clip_rect(), 0.0, bg.0);
                }
                // Quick buttons: show/hide primers, features, enzymes, translations.
                {
                    let info = crate::menus::MenuInfo {
                        workspace: &*self.workspace,
                        seq_views: &*self.seq_views,
                        n_primers: self.n_primers,
                        enzyme_query: &self.enzyme_query,
                        keys: &self.config.keybindings,
                    };
                    let mut quick = Vec::new();
                    crate::quick_bar::show(
                        ui,
                        &info,
                        file_cfg.settings.editor.bases_per_line,
                        look.is_some(),
                        LookTarget::View(view_id),
                        &mut quick,
                    );
                    self.pending_commands
                        .extend(quick.into_iter().map(|c| (c, None)));
                }
                // The Find / GoTo bar anchors to the workspace's active
                // view — render it only in that pane so it's
                // unambiguous which view the bar will operate on. When
                // focus is on Browser / Terminal the bar still shows
                // in the active viewer pane (matches what the command
                // will actually act on).
                let bar_target = self.workspace.active_view == Some(view_id);
                if bar_target {
                    let status = self
                        .workspace
                        .with_view_buffer(view_id, |view, buf, _| overlay::FindStatus {
                            count: view.search_hits.len(),
                            current: seqforge_core::hit_position(&view.search_hits, view.selection.text_range(), buf.text.len())
                                .map(|i| i + 1),
                        })
                        .ok();
                    if let Some(cmd) = overlay::show_inline_bar(self.overlays, ui, status) {
                        self.pending_commands.push((cmd, None));
                    }
                }
                // App-level focus for this pane — gates in-canvas editing, the
                // same way the terminal gates on `FocusScope::Terminal`. No
                // staging while an overlay (Find/GoTo bar) owns the keyboard.
                // Computed before the `self` destructure below borrows it.
                let view_focused = self.focus.scope == FocusScope::View(view_id)
                    && self.overlays.is_empty()
                    && !crate::modal::active(ui.ctx());
                let TabViewer {
                    workspace,
                    seq_views,
                    pending_commands,
                    clipboard,
                    ..
                } = self;
                // The render cache is a sibling borrow of `workspace`, not a
                // field of it, so mint this view's entry before taking the
                // buffer lock below.
                let seq_view = seq_views.get_or_default(view_id);
                // ViewKind dispatch (Stage 2.5d). Today only `TextView`
                // exists; adding `LinearView` / `CircularView` later is
                // a new arm + a new renderer module — no changes
                // elsewhere. The pattern matches Helix's view-kind
                // dispatch and keeps the renderer module per-kind
                // closed.
                let cfg = file_cfg.clone();
                let rendered = workspace.with_view_buffer(view_id, |view, buf, ann| {
                    // Freshen-at-read: recompute stale cut sites/methyl (bytes may
                    // have moved under them since the last scan) and drop stale
                    // search highlights before painting. No-op when fresh; scans
                    // only when the version stamp lags (≈ once per commit).
                    seqforge_core::rescan_if_stale(view, buf, &seqforge_session::Bio);
                    match view.kind {
                        seqforge_core::ViewKind::TextView => {
                            seq_view.show(
                                ui,
                                view,
                                buf,
                                ann,
                                pending_commands,
                                &cfg,
                                view_focused,
                                clipboard,
                            );
                        }
                        seqforge_core::ViewKind::Fragments => {
                            // Virtual projection: recompute the digest list on
                            // demand from the source buffer (nothing materialized).
                            let query = view.fragments_query.clone().unwrap_or_default();
                            let methyl = view.methylation;
                            let (infos, warnings, _) = seqforge_bio::digest_projection(
                                &buf.text,
                                &buf.name,
                                buf.is_circular(),
                                ann,
                                &query,
                                &methyl,
                            );
                            crate::fragments::show(
                                ui,
                                view.id,
                                &infos,
                                &warnings,
                                pending_commands,
                            );
                        }
                    }
                });
                if rendered.is_err() {
                    ui.centered_and_justified(|ui| {
                        ui.label("(view closed)");
                    });
                }

                // No focused-pane border: focus is cued by the blinking caret
                // (solid when unfocused, blinking when focused). The accent
                // rectangle read as visual noise, especially in a single pane.
            }
            Tab::Recipe(id) => {
                let selection = self.recipe_combo_selection.get(id);
                let fidelity = self.recipe_fidelity.get(id).copied().flatten();
                crate::assembly::show(
                    ui,
                    *id,
                    self.workspace,
                    selection,
                    fidelity,
                    self.pending_commands,
                );
            }
            Tab::Alignment(id) => {
                crate::alignment_view::show(
                    ui,
                    *id,
                    &*self.workspace,
                    self.align_views,
                    &self.config,
                    self.pending_commands,
                );
            }
            Tab::Blast(id) => {
                crate::blast_tab::show(ui, *id, self.blast_jobs, self.pending_commands);
            }
            Tab::Peptide(id) => {
                let look = self.peptides.get(*id).and_then(|d| d.look.clone());
                let eff = self.look_cache.config(&self.config, look.as_deref());
                self.peptides.show(ui, *id, &eff);
                if let Some(d) = self.peptides.get_mut(*id) {
                    self.pending_commands.extend(d.commands.drain(..).map(|c| (c, None)));
                }
            }
        }

        // Leaf click → FocusScope. Welcome doesn't enqueue a focus
        // change (FocusScope::View(0) is a sentinel that wouldn't
        // resolve in workspace.views); leaving focus alone is fine.
        if !matches!(tab, Tab::Welcome | Tab::Blast(_) | Tab::Peptide(_))
            && ui.rect_contains_pointer(pane_rect)
            && ui.ctx().input(|i| i.pointer.any_pressed())
            && self.focus.scope != pane_scope
        {
            self.pending_commands
                .push((AppCommand::FocusPane(pane_scope), None));
        }
    }
}
