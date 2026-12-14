//! Step 1: the template (where it comes from, protein or nucleotide, the reading frame) and the
//! kind of library.

use egui::{RichText, Ui};
use seqforge_library::sites::LibraryType;
use seqforge_library::template::{Alphabet, detect_alphabet};

use super::{FrameUi, LibraryEnv, LibraryWizard, Pending, SourceKind};

impl LibraryWizard {
    pub(super) fn step_template(&mut self, ui: &mut Ui, env: &LibraryEnv) {
        ui.add_space(4.0);
        ui.label(RichText::new("Template").strong());
        let locked = !self.sites.is_empty();
        ui.horizontal(|ui| {
            let mut pick = self.source;
            ui.add_enabled_ui(env.active.is_some(), |ui| ui.radio_value(&mut pick, SourceKind::Active, "Active record"))
                .response
                .on_disabled_hover_text("No record is open");
            ui.add_enabled_ui(env.records.len() > 1, |ui| ui.radio_value(&mut pick, SourceKind::Other, "Another open record"));
            ui.radio_value(&mut pick, SourceKind::Paste, "Paste");
            ui.radio_value(&mut pick, SourceKind::File, "Open file…");
            if pick != self.source {
                if matches!(pick, SourceKind::File) && self.file_path.is_none() {
                    // Choose the file first; the source switches once it is loaded.
                    self.open_dialog = Some(crate::file_filters::open(egui_file_dialog::FileDialog::new()).title("Template file"));
                    if let Some(d) = &mut self.open_dialog {
                        d.pick_file();
                    }
                } else if locked {
                    self.pending = Some(Pending::Source(pick));
                } else {
                    self.source = pick;
                    self.alphabet = None;
                }
            }
        });
        match self.source {
            SourceKind::Active => {
                if let Some(r) = env.active.and_then(|i| env.records.get(i)) {
                    ui.weak(format!("{} — {} {}", r.name, r.text.len(), if r.protein { "residues" } else { "bases" }));
                }
            }
            SourceKind::Other => {
                let mut idx = self.other.min(env.records.len().saturating_sub(1));
                let current = env.records.get(idx).map_or("none".to_string(), |r| r.name.clone());
                let before = idx;
                egui::ComboBox::from_id_salt("libgen_other").selected_text(current).width(360.0).show_ui(ui, |ui| {
                    for (i, r) in env.records.iter().enumerate() {
                        ui.selectable_value(&mut idx, i, &r.name);
                    }
                });
                if idx != before {
                    if locked {
                        // The record changes under the table: confirm like any template change.
                        self.pending = Some(Pending::Record(idx));
                    } else {
                        self.other = idx;
                    }
                }
            }
            SourceKind::Paste => {
                ui.add_enabled_ui(!locked, |ui| {
                    ui.add(
                        egui::TextEdit::multiline(&mut self.paste)
                            .desired_rows(5)
                            .desired_width(f32::INFINITY)
                            .font(egui::TextStyle::Monospace)
                            .hint_text("Paste a protein or nucleotide sequence, or FASTA"),
                    );
                })
                .response
                .on_disabled_hover_text("Remove all positions to change the pasted sequence");
            }
            SourceKind::File => {
                ui.horizontal(|ui| {
                    if ui.button("Choose file…").clicked() && !locked {
                        let mut d = crate::file_filters::open(egui_file_dialog::FileDialog::new()).title("Template file");
                        d.pick_file();
                        self.open_dialog = Some(d);
                    }
                    match (&self.file_path, &self.file_loaded) {
                        (_, Some(Err(e))) => {
                            ui.colored_label(egui::Color32::from_rgb(220, 100, 80), e);
                        }
                        (Some(p), _) => {
                            ui.label(RichText::new(p.display().to_string()).monospace());
                        }
                        _ => {
                            ui.weak("no file chosen");
                        }
                    }
                });
            }
        }

        ui.add_space(8.0);
        ui.horizontal(|ui| {
            ui.label("Name");
            ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(240.0));
        });

        // Alphabet: detected, with a manual override.
        ui.add_space(8.0);
        ui.label(RichText::new("Template type").strong());
        let detected = self.loaded.molecule.unwrap_or_else(|| detect_alphabet(&self.loaded.text));
        let current = self.alphabet.unwrap_or(detected);
        ui.horizontal(|ui| {
            let mut want = current;
            ui.radio_value(&mut want, Alphabet::Nucleotide, "Nucleotide");
            ui.radio_value(&mut want, Alphabet::Protein, "Protein");
            ui.weak(match self.alphabet {
                Some(_) => format!("(you set this; detected {})", detected.word()),
                None => format!("(detected {})", detected.word()),
            });
            if want != current {
                let over = (want != detected).then_some(want);
                if locked {
                    self.pending = Some(Pending::Alphabet(over));
                } else {
                    self.alphabet = over;
                }
            }
            if self.alphabet.is_some() && ui.small_button("Use detected").clicked() && !locked {
                self.alphabet = None;
            }
        });

        // Frame: always drawn, greyed out for a protein.
        ui.add_space(8.0);
        ui.label(RichText::new("Reading frame").strong());
        let protein = self.protein_template() || (self.template.is_err() && current == Alphabet::Protein);
        let mut want = self.frame;
        ui.add_enabled_ui(!protein, |ui| {
            ui.horizontal(|ui| {
                for (i, c) in self.loaded.cds.iter().enumerate() {
                    let text = if self.loaded.cds.len() == 1 {
                        format!("Annotated CDS ({}..{})", c.start + 1, c.end)
                    } else {
                        format!("CDS {} ({}..{})", c.label, c.start + 1, c.end)
                    };
                    ui.radio_value(&mut want, FrameUi::Annotated(i), text);
                }
            });
            ui.horizontal(|ui| {
                ui.label("Forward");
                for k in 1..=3u8 {
                    ui.radio_value(&mut want, FrameUi::Plus(k), format!("+{k}"));
                }
                ui.add_space(16.0);
                ui.label("Reverse");
                for k in 1..=3u8 {
                    ui.radio_value(&mut want, FrameUi::Minus(k), format!("−{k}"));
                }
            });
        })
        .response
        .on_disabled_hover_text("A protein template has no reading frame");
        if want != self.frame {
            if locked {
                self.pending = Some(Pending::Frame(want));
            } else {
                self.frame = want;
            }
        }
        if matches!(self.frame, FrameUi::Minus(_) | FrameUi::Annotated(_)) && !protein {
            if matches!(self.frame, FrameUi::Minus(_)) || self.loaded.cds.get(match self.frame { FrameUi::Annotated(i) => i, _ => 0 }).is_some_and(|c| c.reverse) {
                ui.weak("The library is written on the coding strand (the reverse complement of this record).");
            }
        }

        // Library type.
        ui.add_space(8.0);
        ui.label(RichText::new("Library type").strong());
        ui.horizontal(|ui| {
            ui.radio_value(&mut self.library_type, LibraryType::Saturation, "Site saturation");
            ui.radio_value(&mut self.library_type, LibraryType::Point, "Point mutation");
        });
        ui.weak(match self.library_type {
            LibraryType::Saturation => "Every chosen position gets a degenerate codon (NNK, NNS, …).",
            LibraryType::Point => "Every chosen position gets a list of residues you pick.",
        });

        // What was read.
        ui.add_space(10.0);
        ui.separator();
        match &self.template {
            Ok(t) => {
                ui.label(format!(
                    "{} · {} · {} residues{}",
                    t.name,
                    t.alphabet.word(),
                    t.n_residues(),
                    if t.alphabet == Alphabet::Nucleotide { format!(" · frame {}", t.frame.label()) } else { String::new() }
                ));
                let shown: String = t.protein.iter().take(120).map(|&b| b as char).collect();
                ui.label(RichText::new(format!("{shown}{}", if t.protein.len() > 120 { "…" } else { "" })).monospace());
                if t.alphabet == Alphabet::Nucleotide && (!t.leading().is_empty() || !t.trailing().is_empty()) {
                    ui.weak(format!(
                        "{} base(s) before and {} after the frame are kept unchanged.",
                        t.leading().len(),
                        t.trailing().len()
                    ));
                }
            }
            Err(e) => {
                ui.colored_label(egui::Color32::from_rgb(220, 160, 60), e);
            }
        }
    }
}
