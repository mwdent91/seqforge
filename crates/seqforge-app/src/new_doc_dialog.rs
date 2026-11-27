//! **File → New…** (Ctrl+N): what to make.
//!
//! A linear DNA sequence, a circular plasmid or a protein, with an optional name. Creating is
//! the `new` verb (`new`, `new --circular`, `new --protein`, with `--name`); Enter creates and
//! Escape closes. The keyboard is in the dialog when it opens, on the kinds: the arrow keys
//! choose between them, Tab goes on to the name.

use egui::{Key, RichText};
use seqforge_core::ViewerRequest;

use crate::command::AppCommand;

/// What the dialog can make.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Kind {
    #[default]
    Linear,
    Circular,
    Protein,
    /// A peptide, in the peptide editor (GUI-only: no `new` flag).
    Peptide,
}

/// The dialog's state.
#[derive(Debug, Default)]
pub struct NewDocDialog {
    pub kind: Kind,
    pub name: String,
}

impl NewDocDialog {
    /// The `new` request for what is chosen.
    pub fn request(&self) -> ViewerRequest {
        let name = self.name.trim();
        ViewerRequest::New {
            circular: self.kind == Kind::Circular,
            name: (!name.is_empty()).then(|| name.to_string()),
            protein: self.kind == Kind::Protein,
        }
    }

    /// Draw the dialog. Returns `false` once it should close (created or cancelled).
    pub fn show(&mut self, ctx: &egui::Context, cmds: &mut Vec<AppCommand>) -> bool {
        let mut open = true;
        let mut create = false;
        let mut cancel = false;
        // Whether the name field or a button has focus (and so handles Enter itself).
        let mut own_enter = false;
        crate::modal::fixed(ctx, "New Document", egui::vec2(380.0, 275.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.label(RichText::new("What do you want to make?").strong());
                ui.add_space(4.0);
                // The kinds are a radio group: the arrow keys move the focus between them (egui
                // does that) and the kind follows the focus, so a Down arrow chooses the next one.
                for (kind, label, tip) in [
                    (Kind::Linear, "Linear DNA sequence", "An empty linear nucleotide document (new)"),
                    (Kind::Circular, "Circular plasmid", "An empty circular nucleotide document (new --circular)"),
                    (Kind::Protein, "Protein sequence", "An empty amino-acid document (new --protein)"),
                    (Kind::Peptide, "Peptide", "A peptide drawn as a chain with branches, modifications and bonds, saved as a .sfpep file (editor only; no command-line verb)"),
                ] {
                    let r = ui.radio_value(&mut self.kind, kind, label).on_hover_text(tip);
                    if r.has_focus() {
                        self.kind = kind;
                    }
                }
                ui.weak("\u{2191} \u{2193} choose, Tab for the name, Enter to create");
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    ui.label("Name");
                    let edit = ui
                        .add(egui::TextEdit::singleline(&mut self.name).hint_text("untitled").desired_width(250.0))
                        .on_hover_text("Optional; untitled documents are numbered");
                    if edit.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                        create = true;
                    }
                    own_enter = edit.has_focus();
                });
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    let make = ui.button("Create").on_hover_text("Make the document (Enter)");
                    let close = ui.button("Cancel").on_hover_text("Close without making anything (Escape)");
                    create |= make.clicked();
                    cancel |= close.clicked();
                    // A focused button answers Enter itself.
                    own_enter |= make.has_focus() || close.has_focus();
                });
                // Enter (unless a field or button has it) and Escape work anywhere in the dialog.
                // (Read before `input`: taking another context lock inside the input lock
                // deadlocked the app when Enter was pressed.)
                ui.input(|i| {
                    if i.key_pressed(Key::Escape) {
                        cancel = true;
                    } else if i.key_pressed(Key::Enter) && !own_enter {
                        create = true;
                    }
                });
            });
        if create {
            cmds.push(if self.kind == Kind::Peptide {
                let name = self.name.trim();
                AppCommand::NewPeptide { name: (!name.is_empty()).then(|| name.to_string()) }
            } else {
                AppCommand::Viewer(self.request())
            });
        }
        open && !create && !cancel
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_choice_is_the_matching_new_request() {
        let mut d = NewDocDialog::default();
        let ViewerRequest::New { circular, protein, name } = d.request() else { panic!() };
        assert!(!circular && !protein && name.is_none(), "linear DNA is the default");
        d.kind = Kind::Circular;
        d.name = "  pUC  ".into();
        let ViewerRequest::New { circular, protein, name } = d.request() else { panic!() };
        assert!(circular && !protein);
        assert_eq!(name.as_deref(), Some("pUC"));
        d.kind = Kind::Protein;
        let ViewerRequest::New { circular, protein, .. } = d.request() else { panic!() };
        assert!(!circular && protein);
    }

    /// Drive the dialog with the keyboard alone: it opens with the keyboard in it, so one Down
    /// arrow and Enter make a circular plasmid.
    #[test]
    fn the_dialog_works_from_the_keyboard_as_soon_as_it_opens() {
        let ctx = egui::Context::default();
        let mut d = NewDocDialog::default();
        let mut cmds: Vec<AppCommand> = Vec::new();
        let mut t = 0.0;
        let mut frame = |ctx: &egui::Context, d: &mut NewDocDialog, cmds: &mut Vec<AppCommand>, keys: &[Key]| {
            t += 0.1;
            let mut raw = egui::RawInput { time: Some(t), ..Default::default() };
            crate::modal::inject_first_focus(ctx, &mut raw);
            for k in keys {
                raw.events.push(egui::Event::Key {
                    key: *k,
                    physical_key: Some(*k),
                    pressed: true,
                    repeat: false,
                    modifiers: egui::Modifiers::NONE,
                });
            }
            let mut open = true;
            let _ = ctx.run(raw, |ctx| open = d.show(ctx, cmds));
            open
        };
        for _ in 0..6 {
            frame(&ctx, &mut d, &mut cmds, &[]);
        }
        frame(&ctx, &mut d, &mut cmds, &[Key::ArrowDown]);
        frame(&ctx, &mut d, &mut cmds, &[]);
        assert_eq!(d.kind, Kind::Circular, "the arrow key chose the next kind");
        let open = frame(&ctx, &mut d, &mut cmds, &[Key::Enter]);
        assert!(!open && cmds.len() == 1, "Enter created it");
        assert!(matches!(&cmds[0], AppCommand::Viewer(ViewerRequest::New { circular: true, .. })));
    }
}
