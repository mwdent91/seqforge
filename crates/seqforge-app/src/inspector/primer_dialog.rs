//! The **Primers** menu's Add / Edit / Delete Primer dialog.
//!
//! Everything the Inspector's Primers pane does to a primer, in a dialog: the same
//! field editor (name, oligo, strand, binding, tail tools, live Tm / QC), the same
//! `AddPrimer` / `UpdatePrimer` / `RemovePrimer` verbs. It lives next to the pane
//! so it can reuse the pane's draft and editor rather than copy them.

use seqforge_core::{PrimerId, PrimerInfo, Span};
use seqforge_session::Workspace;

use super::InspectorState;
use super::primer::{PrimerDraft, draft_anneal_tm, draft_mismatches, primer_editor, primer_viewer};
use super::row::EditOutcome;
use crate::command::AppCommand;
use crate::config::Theme;

/// What the dialog is for. The menu items open it in a mode; the tabs at the top
/// switch between them.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum PrimerMode {
    /// A new primer, seeded from the current selection (Ctrl+R).
    Add,
    /// Change an existing primer.
    Edit,
    /// Remove an existing primer.
    Delete,
    /// Amplify between two primers (`pcr`).
    Pcr,
}

/// The dialog's state while it is open.
pub(crate) struct PrimerDialog {
    mode: PrimerMode,
    /// The editor's draft: a new primer (Add) or the picked one (Edit).
    draft: Option<PrimerDraft>,
    /// The primer picked in Edit / Delete.
    picked: Option<PrimerId>,
    /// A primer whose deletion is waiting for the user's confirmation.
    confirm: Option<PrimerId>,
    /// The two primers chosen for a PCR, forward then reverse.
    pcr: (Option<PrimerId>, Option<PrimerId>),
    /// `(suggested name, selected bases, binding)` from the selection at open time.
    seed: (String, String, Option<Span>),
}

impl PrimerDialog {
    /// Open in `mode`, seeded from the Inspector's current selection.
    pub(crate) fn new(mode: PrimerMode, inspector: &InspectorState) -> Self {
        let (oligo, binding) = match &inspector.selection_seed {
            Some((range, oligo)) => (oligo.clone(), Some(Span::from_range(range.clone()))),
            None => (String::new(), None),
        };
        let seed = (inspector.suggested_primer_name.clone(), oligo, binding);
        let mut d = Self {
            mode,
            draft: None,
            picked: None,
            confirm: None,
            pcr: (None, None),
            seed,
        };
        d.set_mode(mode);
        d
    }

    fn set_mode(&mut self, mode: PrimerMode) {
        self.mode = mode;
        self.picked = None;
        self.confirm = None;
        self.draft = (mode == PrimerMode::Add).then(|| {
            let (name, oligo, binding) = self.seed.clone();
            PrimerDraft::create(name, oligo, binding)
        });
    }

    /// Draw the dialog; `false` once it should close. Edits are sent as commands
    /// (`AddPrimer` / `UpdatePrimer` / `RemovePrimer`) through `cmds`.
    pub(crate) fn show(
        &mut self,
        ctx: &egui::Context,
        inspector: &InspectorState,
        workspace: &mut Workspace,
        theme: &Theme,
        cmds: &mut Vec<AppCommand>,
    ) -> bool {
        let mut open = true;
        let mut done = false;
        let mut primers: Vec<PrimerInfo> = inspector.primers().to_vec();
        primers.sort_by_key(|p| p.binding.as_ref().map_or(usize::MAX, |b| b.start));

        crate::modal::fixed(ctx, "Primer", egui::vec2(540.0, 520.0))
            .open(&mut open)
            .show(ctx, |ui| {
                crate::modal::scroll(ui, |ui| {
                    ui.set_min_width(460.0);
                    let mut mode = self.mode;
                    ui.horizontal(|ui| {
                        for (m, label, hint) in [
                            (
                                PrimerMode::Add,
                                "Add",
                                "Create a primer from the selection or by typing it",
                            ),
                            (
                                PrimerMode::Edit,
                                "Edit",
                                "Change a primer's name, oligo, strand or binding",
                            ),
                            (
                                PrimerMode::Delete,
                                "Delete",
                                "Remove a primer from this sequence",
                            ),
                            (
                                PrimerMode::Pcr,
                                "PCR",
                                "Amplify the region between two primers into a new sequence",
                            ),
                        ] {
                            ui.selectable_value(&mut mode, m, label).on_hover_text(hint);
                        }
                    });
                    if mode != self.mode {
                        self.set_mode(mode);
                    }
                    ui.separator();

                    if matches!(self.mode, PrimerMode::Edit | PrimerMode::Delete) {
                        self.picker(ui, &primers);
                    }

                    match self.mode {
                        PrimerMode::Add => {
                            let (_, oligo, binding) = &self.seed;
                            ui.weak(match binding {
                            Some(b) => format!(
                                "Seeded from the {}-base selection; edit anything before saving.",
                                b.len
                            ),
                            None => "No selection: type the oligo, or select bases first (Ctrl+R) \
                                     to bind it there."
                                .to_string(),
                        });
                            let _ = oligo;
                            self.editor(ui, workspace, theme, cmds, &mut done);
                        }
                        PrimerMode::Edit => {
                            if self.picked.is_some() {
                                self.editor(ui, workspace, theme, cmds, &mut done);
                                self.sites(ui, &primers, theme, cmds);
                            } else {
                                ui.weak("Pick a primer to edit.");
                            }
                        }
                        PrimerMode::Delete => self.delete_section(ui, &primers),
                        PrimerMode::Pcr => self.pcr_section(ui, &primers, cmds, &mut done),
                    }
                })
            });

        // The confirmation for a delete, as its own small dialog.
        if let Some(id) = self.confirm {
            let name = primers
                .iter()
                .find(|p| p.id == id)
                .map_or_else(|| format!("primer {id}"), |p| p.name.clone());
            match crate::modal::confirm(
                ctx,
                "Delete primer",
                &format!("Delete the primer \"{name}\" from this sequence?"),
                "Delete primer",
            ) {
                Some(true) => {
                    cmds.push(AppCommand::Viewer(
                        seqforge_core::ViewerRequest::RemovePrimer {
                            id,
                            target: seqforge_core::Target::active(),
                        },
                    ));
                    done = true;
                }
                Some(false) => self.confirm = None,
                None => {}
            }
        }
        open && !done
    }

    /// The "which primer" chooser shared by Edit and Delete.
    fn picker(&mut self, ui: &mut egui::Ui, primers: &[PrimerInfo]) {
        if primers.is_empty() {
            ui.weak("This sequence has no primers.");
            return;
        }
        let selected = self
            .picked
            .and_then(|id| primers.iter().find(|p| p.id == id))
            .map_or_else(|| "Choose a primer…".to_string(), |p| p.name.clone());
        let mut picked = self.picked;
        ui.horizontal(|ui| {
            ui.label("Primer");
            egui::ComboBox::from_id_salt("primer_dialog_pick")
                .selected_text(selected)
                .width(260.0)
                .show_ui(ui, |ui| {
                    for p in primers {
                        let label = match &p.binding {
                            Some(b) => {
                                format!("{}  ({}..{})", p.name, b.start + 1, b.start + b.len)
                            }
                            None => format!("{}  (floating)", p.name),
                        };
                        ui.selectable_value(&mut picked, Some(p.id), label);
                    }
                });
        });
        if picked != self.picked {
            self.picked = picked;
            self.confirm = None;
            if self.mode == PrimerMode::Edit {
                self.draft = picked
                    .and_then(|id| primers.iter().find(|p| p.id == id))
                    .map(PrimerDraft::from_info);
            }
        }
    }

    /// The shared field editor, with the live annealing Tm filled in.
    fn editor(
        &mut self,
        ui: &mut egui::Ui,
        workspace: &mut Workspace,
        theme: &Theme,
        cmds: &mut Vec<AppCommand>,
        done: &mut bool,
    ) {
        let Some(d) = self.draft.as_mut() else {
            return;
        };
        d.anneal_tm = draft_anneal_tm(d, workspace);
        d.mismatches = draft_mismatches(d, workspace);
        match primer_editor(ui, d, theme) {
            Some(EditOutcome::Commit(req)) | Some(EditOutcome::Delete(req)) => {
                cmds.push(AppCommand::Viewer(req));
                *done = true;
            }
            Some(EditOutcome::Cancel) => *done = true,
            None => {}
        }
    }

    /// The picked primer's binding sites and QC (Attach / Rescan), the same
    /// details the Primers pane shows under a selected primer.
    fn sites(
        &mut self,
        ui: &mut egui::Ui,
        primers: &[PrimerInfo],
        theme: &Theme,
        cmds: &mut Vec<AppCommand>,
    ) {
        let Some(p) = self
            .picked
            .and_then(|id| primers.iter().find(|p| p.id == id))
        else {
            return;
        };
        egui::CollapsingHeader::new("Binding sites and QC")
            .id_salt("primer_dialog_sites")
            .default_open(false)
            .show(ui, |ui| {
                let mut pending = Vec::new();
                primer_viewer(ui, p, &mut pending, theme);
                cmds.extend(pending.into_iter().map(|(c, _)| c));
            });
    }

    /// The PCR tab: choose a forward and a reverse primer and amplify between them.
    fn pcr_section(
        &mut self,
        ui: &mut egui::Ui,
        primers: &[PrimerInfo],
        cmds: &mut Vec<AppCommand>,
        done: &mut bool,
    ) {
        let attached: Vec<&PrimerInfo> = primers.iter().filter(|p| p.binding.is_some()).collect();
        if attached.len() < 2 {
            ui.weak("PCR needs two primers bound to the sequence.");
            return;
        }
        let label = |id: Option<PrimerId>| {
            id.and_then(|id| attached.iter().find(|p| p.id == id))
                .map_or_else(|| "Choose…".to_string(), |p| p.name.clone())
        };
        for (slot, title, strand) in [
            (0, "Forward primer", seqforge_core::Strand::Forward),
            (1, "Reverse primer", seqforge_core::Strand::Reverse),
        ] {
            let cur = if slot == 0 { self.pcr.0 } else { self.pcr.1 };
            let mut picked = cur;
            ui.horizontal(|ui| {
                ui.label(title);
                egui::ComboBox::from_id_salt(("primer_dialog_pcr", slot))
                    .selected_text(label(cur))
                    .width(240.0)
                    .show_ui(ui, |ui| {
                        for p in attached.iter().filter(|p| p.strand == strand) {
                            ui.selectable_value(&mut picked, Some(p.id), &p.name);
                        }
                    });
            });
            if slot == 0 {
                self.pcr.0 = picked;
            } else {
                self.pcr.1 = picked;
            }
        }
        ui.add_space(6.0);
        let ready = self.pcr.0.is_some() && self.pcr.1.is_some();
        if ui
            .add_enabled(ready, egui::Button::new("Run PCR"))
            .on_hover_text("Open the amplicon between the two primers as a new sequence")
            .clicked()
            && let (Some(fwd), Some(rev)) = self.pcr
        {
            cmds.push(AppCommand::Viewer(seqforge_core::ViewerRequest::Pcr {
                fwd,
                rev,
                name: None,
                target: seqforge_core::Target::active(),
            }));
            *done = true;
        }
    }

    /// The Delete tab: what will go, and the button that asks to remove it.
    fn delete_section(&mut self, ui: &mut egui::Ui, primers: &[PrimerInfo]) {
        let Some(p) = self
            .picked
            .and_then(|id| primers.iter().find(|p| p.id == id))
        else {
            ui.weak("Pick a primer to delete.");
            return;
        };
        ui.monospace(format!("5′ {} 3′", p.sequence));
        ui.weak(match &p.binding {
            Some(b) => format!("{} nt, binds {}..{}", p.len, b.start + 1, b.start + b.len),
            None => format!("{} nt, floating (not attached to the sequence)", p.len),
        });
        ui.add_space(6.0);
        if ui
            .button(format!(
                "{} Delete primer\u{2026}",
                egui_phosphor::regular::TRASH
            ))
            .on_hover_text("Asks for confirmation first")
            .clicked()
        {
            self.confirm = Some(p.id);
        }
    }
}
