//! **Translations → ORF Options…** — how ORFs are found, in a dialog.
//!
//! The options act on the active view the moment you change them (the same
//! `display` verb the CLI has: `display --orfs`, `--orf-min-aa`,
//! `--orf-stop-to-stop`, `--orf-forward-only`). **Use for new views** saves how ORFs
//! are *found* (the length floor, the kind of ORF, the strands) as the Settings
//! defaults (`config-set translation.*`). Whether ORFs are *shown* in a new view is
//! its own setting (Settings, Sequence view, "Show All ORFs in new views"): a view
//! you happened to have ORFs on in must not make every later file open with them on.

use seqforge_core::{Target, ViewerRequest};

use crate::command::AppCommand;
use crate::viewer::TranslationDisplay;

/// The dialog is stateless: it reads the live view's options each frame, so the
/// controls always show what the sequence is doing.
#[derive(Default)]
pub struct OrfDialog;

/// A `display` request that changes only the ORF options passed.
fn display(
    orfs: Option<bool>,
    min_aa: Option<usize>,
    stop_to_stop: Option<bool>,
    forward_only: Option<bool>,
) -> AppCommand {
    AppCommand::Viewer(ViewerRequest::Display {
        frames: None,
        cds: None,
        orfs,
        orf_min_aa: min_aa,
        orf_stop_to_stop: stop_to_stop,
        orf_forward_only: forward_only,
        run_on: None,
        features: None,
        primers: None,
        enzymes: None,
        translations: None,
        numbering: None,
        target: Target::active(),
    })
}

fn config_set(key: &str, value: impl ToString) -> AppCommand {
    AppCommand::Viewer(ViewerRequest::ConfigSet {
        key: key.to_string(),
        value: value.to_string(),
        theme: None,
    })
}

impl OrfDialog {
    /// Draw the dialog for `current` (the active view's translation options);
    /// `false` once it should close. `has_view` is whether a document is open.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        current: &TranslationDisplay,
        has_view: bool,
        cmds: &mut Vec<AppCommand>,
    ) -> bool {
        let mut open = true;
        let mut close = false;
        crate::modal::fixed(ctx, "ORF Options", egui::vec2(400.0, 290.0))
            .open(&mut open)
            .show(ctx, |ui| {
                crate::modal::scroll(ui, |ui| {
                    ui.set_min_width(380.0);
                    if !has_view {
                        ui.weak("Open a sequence to change its ORF options.");
                    }
                    ui.add_enabled_ui(has_view, |ui| {
                        let mut show = current.show_orfs;
                        if ui
                            .checkbox(&mut show, "Show All ORFs")
                            .on_hover_text(
                                "Outline every open reading frame. With no frame chosen, all six \
                             frames are searched and only their ORFs are drawn.",
                            )
                            .changed()
                        {
                            cmds.push(display(Some(show), None, None, None));
                        }
                        ui.add_space(4.0);
                        let mut min = current.orf_min_aa;
                        ui.horizontal(|ui| {
                            ui.label("Shortest ORF");
                            if ui
                                .add(egui::DragValue::new(&mut min).range(1..=5000).suffix(" aa"))
                                .on_hover_text(
                                    "Every ATG…stop is technically an ORF, so a floor keeps the \
                                 view readable.",
                                )
                                .changed()
                            {
                                cmds.push(display(None, Some(min), None, None));
                            }
                        });
                        ui.add_space(4.0);
                        ui.label("An ORF runs from");
                        let mut s2s = current.orf_stop_to_stop;
                        let a = ui
                            .radio_value(&mut s2s, false, "Start codon (ATG) to stop")
                            .on_hover_text("Only stretches that begin at a start codon");
                        let b = ui
                            .radio_value(&mut s2s, true, "Stop to stop")
                            .on_hover_text(
                                "Every stretch between two stops, with or without a start codon",
                            );
                        if a.changed() || b.changed() {
                            cmds.push(display(None, None, Some(s2s), None));
                        }
                        ui.add_space(4.0);
                        ui.label("Strands");
                        let mut fwd = current.orf_forward_only;
                        let a = ui
                            .radio_value(&mut fwd, false, "Both strands")
                            .on_hover_text("Search the forward and the reverse strand");
                        let b = ui
                            .radio_value(&mut fwd, true, "Forward only")
                            .on_hover_text("Search the forward strand only");
                        if a.changed() || b.changed() {
                            cmds.push(display(None, None, None, Some(fwd)));
                        }
                    });
                    ui.separator();
                    ui.horizontal(|ui| {
                        if ui
                        .add_enabled(has_view, egui::Button::new("Use for new views"))
                        .on_hover_text(
                            "Save the shortest ORF, the ORF kind and the strands as the defaults \
                             in Settings. Whether ORFs are shown in new views is set separately, \
                             in Settings (Sequence view).",
                        )
                        .clicked()
                    {
                        cmds.push(config_set("translation.min_orf_aa", current.orf_min_aa));
                        cmds.push(config_set(
                            "translation.orf_stop_to_stop",
                            current.orf_stop_to_stop,
                        ));
                        cmds.push(config_set(
                            "translation.orf_forward_only",
                            current.orf_forward_only,
                        ));
                    }
                        if ui.button("Close").clicked() {
                            close = true;
                        }
                    });
                })
            });
        open && !close
    }
}
