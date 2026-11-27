//! The prompt for a `.sfpep` file that holds several peptides (opened from File → Open, the Files
//! pane or a drop): it says what the file holds and offers to unpack it into a folder of
//! one-peptide files, like a multi-sequence FASTA, or to open every peptide in its own tab.
//! GUI-only, like the rest of the peptide editor.

use std::path::PathBuf;

use egui_file_dialog::FileDialog;

/// How many peptide names the prompt lists.
pub const PREVIEW_NAMES: usize = 8;

/// A multi-peptide file waiting for the user's choice.
pub struct PeptideUnpack {
    pub source: PathBuf,
    pub count: usize,
    /// The first few names.
    pub names: Vec<String>,
    /// Where the subfolder goes (the file's own folder to start with).
    pub location: String,
    /// The subfolder's name; blank = named for the file.
    pub folder: String,
    pub dialog: Option<FileDialog>,
}

/// What the user chose.
pub enum Outcome {
    /// Unpack into `location/folder` and show that folder in the Files pane.
    Unpack { location: PathBuf, folder: String },
    /// Open every peptide as an unsaved tab.
    OpenAll,
    Cancel,
}

impl PeptideUnpack {
    /// Draw the prompt; `Some` when the user has chosen.
    pub fn show(&mut self, ctx: &egui::Context) -> Option<Outcome> {
        // The folder picker, while open (Browse…): it chooses the location.
        if let Some(dialog) = &mut self.dialog {
            dialog.update(ctx);
            if let Some(picked) = dialog.picked() {
                self.location = picked.display().to_string();
                self.dialog = None;
            } else if matches!(dialog.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                self.dialog = None;
            }
        }
        // The folder picker is an ordinary window and would open under this dialog, so the prompt
        // waits, out of sight, while it is up.
        if self.dialog.is_some() {
            return None;
        }
        let mut out = None;
        let mut open = true;
        crate::modal::window(ctx, "Multi-peptide file")
            .collapsible(false)
            .resizable(false)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .open(&mut open)
            .show(ctx, |ui| {
                let file = self.source.file_name().map_or_else(|| self.source.display().to_string(), |n| n.to_string_lossy().into_owned());
                ui.label(egui::RichText::new(format!("{file} holds {} peptides.", self.count)).strong());
                ui.label("The peptide editor opens one peptide per tab. Unpack the file into a folder of separate .sfpep files, named by their headers, or open them all as tabs.");
                ui.add_space(4.0);
                for n in &self.names {
                    ui.monospace(format!("  {n}"));
                }
                if self.count > self.names.len() {
                    ui.weak(format!("  \u{2026} and {} more", self.count - self.names.len()));
                }
                ui.add_space(6.0);
                let default_folder = self.source.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                egui::Grid::new("unpack_peptides_fields").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
                    ui.label("Location");
                    ui.horizontal(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut self.location).desired_width(300.0).hint_text("folder"))
                            .on_hover_text("The folder the subfolder goes in");
                        if ui.button("Browse\u{2026}").on_hover_text("Choose the folder").clicked() {
                            let mut d = FileDialog::new().initial_directory(PathBuf::from(&self.location));
                            d.pick_directory();
                            self.dialog = Some(d);
                        }
                    });
                    ui.end_row();
                    ui.label("Subfolder");
                    ui.add(egui::TextEdit::singleline(&mut self.folder).desired_width(300.0).hint_text(default_folder.as_str()))
                        .on_hover_text("The new folder's name; blank is the file's name");
                    ui.end_row();
                });
                ui.weak("A folder that already exists is added to; no file in it is overwritten. A peptide that does not read is still written, as it is, to correct after opening it.");
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    let ok = !self.location.trim().is_empty();
                    if ui.add_enabled(ok, egui::Button::new("Unpack and open folder")).on_hover_text("Write one .sfpep file per peptide and show the folder in the Files pane").clicked() {
                        out = Some(Outcome::Unpack { location: PathBuf::from(self.location.trim()), folder: self.folder.clone() });
                    }
                    if ui.button("Open all as tabs").on_hover_text("Open every peptide in its own unsaved tab").clicked() {
                        out = Some(Outcome::OpenAll);
                    }
                    if ui.button("Cancel").on_hover_text("Open nothing").clicked() {
                        out = Some(Outcome::Cancel);
                    }
                });
            });
        if !open {
            out = Some(Outcome::Cancel);
        }
        out
    }
}

/// Peptides that did not read (a typo, a residue that is not in the peptide library), kept on screen
/// until the user closes it, so a file that was not unpacked or opened is never a silent loss.
pub struct Problems {
    /// What was being done: `Unpacked 3 of 5 peptides into …`.
    pub heading: String,
    /// `(peptide or file, why it did not read)`.
    pub items: Vec<(String, String)>,
}

impl Problems {
    /// Draw the window; `true` once the user closed it.
    pub fn show(&self, ctx: &egui::Context) -> bool {
        let (mut open, mut ok) = (true, false);
        crate::modal::window(ctx, "Peptides that did not read")
            .collapsible(false)
            .resizable(true)
            .default_width(520.0)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .open(&mut open)
            .show(ctx, |ui| {
                ui.label(egui::RichText::new(&self.heading).strong());
                ui.label("These were left out. Fix the text in the file, or add the residue in the Peptide Library, then try again:");
                ui.add_space(4.0);
                egui::ScrollArea::vertical().max_height(260.0).show(ui, |ui| {
                    for (name, why) in &self.items {
                        ui.horizontal_wrapped(|ui| {
                            ui.monospace(name);
                            ui.colored_label(ui.visuals().warn_fg_color, why);
                        });
                    }
                });
                ui.add_space(6.0);
                if ui.button("OK").on_hover_text("Close this list").clicked() {
                    ok = true;
                }
            });
        !open || ok
    }
}
