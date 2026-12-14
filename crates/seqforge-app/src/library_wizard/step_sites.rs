//! Step 2: choosing the positions to vary: the sequence view, the "add positions" text box, and
//! the position table. Shared by both library types.

use std::collections::BTreeSet;

use egui::{Color32, RichText, Ui};
use seqforge_library::sites::{LibraryType, Site, parse_positions};

use super::seq_view::SeqView;
use super::{LibraryWizard, count_words};

impl LibraryWizard {
    pub(super) fn step_sites(&mut self, ui: &mut Ui) {
        let Some(t) = self.template_ok().cloned() else {
            ui.label("Choose a template first.");
            return;
        };
        let saturation = self.library_type == LibraryType::Saturation;
        ui.horizontal_wrapped(|ui| {
            ui.weak(if saturation {
                "Click a residue, Shift+click for a range, Ctrl+click to toggle; then Add selected."
            } else {
                "Click a residue to choose its variants."
            });
        });
        if !self.tracks.is_empty() {
            ui.horizontal(|ui| {
                ui.label("Antibody numbering");
                let before = self.view_scheme;
                let text = self.view_scheme.map_or("None", |i| self.tracks[i].scheme.as_str()).to_string();
                egui::ComboBox::from_id_salt("libgen_view_scheme").selected_text(text).show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.view_scheme, None, "None");
                    for (i, t) in self.tracks.iter().enumerate() {
                        ui.selectable_value(&mut self.view_scheme, Some(i), t.scheme.as_str());
                    }
                });
                if self.view_scheme != before {
                    self.apply_view_scheme();
                }
                ui.weak("also sets the CDR boundaries shown");
            });
        }
        let in_table: BTreeSet<usize> = self.sites.iter().map(|s| s.pos).collect();
        let click = egui::Frame::group(ui.style())
            .show(ui, |ui| {
                SeqView { template: &t, tracks: self.view_scheme.map_or(&[][..], |i| std::slice::from_ref(&self.tracks[i])), cdr: &self.cdr_band, in_table: &in_table, selected: &self.selection }.show(ui)
            })
            .inner;
        if let Some(c) = click {
            if saturation {
                if c.shift {
                    let a = self.anchor.unwrap_or(c.index);
                    let (lo, hi) = (a.min(c.index), a.max(c.index));
                    if !c.ctrl {
                        self.selection.clear();
                    }
                    self.selection.extend(lo..=hi);
                } else if c.ctrl {
                    if !self.selection.remove(&c.index) {
                        self.selection.insert(c.index);
                    }
                    self.anchor = Some(c.index);
                } else {
                    self.selection.clear();
                    self.selection.insert(c.index);
                    self.anchor = Some(c.index);
                }
            } else {
                self.open_picker(vec![c.index]);
            }
        }

        ui.add_space(4.0);
        ui.horizontal(|ui| {
            if saturation {
                if ui.add_enabled(!self.selection.is_empty(), egui::Button::new(format!("Add selected ({})", self.selection.len()))).clicked() {
                    let sel: Vec<usize> = self.selection.iter().copied().collect();
                    for pos in sel {
                        if !self.sites.iter().any(|s| s.pos == pos) {
                            self.add_site(Site::saturation(pos, t.protein[pos], None));
                        }
                    }
                    self.selection.clear();
                    self.anchor = None;
                }
                if ui.add_enabled(!self.selection.is_empty(), egui::Button::new("Clear selection")).clicked() {
                    self.selection.clear();
                }
            } else if ui.add_enabled(!self.selection.is_empty(), egui::Button::new("Choose variants for selection")).clicked() {
                let sel: Vec<usize> = self.selection.iter().copied().collect();
                self.open_picker(sel);
            }
            ui.separator();
            ui.label("Add positions");
            let r = ui.add(
                egui::TextEdit::singleline(&mut self.positions_text)
                    .desired_width(260.0)
                    .hint_text(if self.tracks.is_empty() { "30-35, 50, 97-100" } else { "30-35, 50, Kabat 52a" }),
            );
            let go = ui.button("Add").clicked() || (r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)));
            if go && !self.positions_text.trim().is_empty() {
                match parse_positions(&self.positions_text, t.n_residues(), &self.tracks) {
                    Ok(list) => {
                        self.positions_error = None;
                        self.positions_text.clear();
                        if saturation {
                            for pos in list {
                                if !self.sites.iter().any(|s| s.pos == pos) {
                                    self.add_site(Site::saturation(pos, t.protein[pos], None));
                                }
                            }
                        } else {
                            self.open_picker(list);
                        }
                    }
                    Err(e) => self.positions_error = Some(e.0),
                }
            }
        });
        if let Some(e) = &self.positions_error {
            ui.colored_label(Color32::from_rgb(220, 100, 80), e);
        }

        ui.add_space(8.0);
        ui.horizontal(|ui| {
            ui.label(RichText::new(format!("Positions ({})", self.sites.len())).strong());
            if ui.add_enabled(!self.sites.is_empty(), egui::Button::new("Clear all")).clicked() {
                self.sites.clear();
                self.overrides.clear();
            }
        });
        self.position_table(ui);
    }

    fn position_table(&mut self, ui: &mut Ui) {
        if self.sites.is_empty() {
            ui.weak("No positions yet.");
            return;
        }
        let point = self.library_type == LibraryType::Point;
        let mut remove: Option<usize> = None;
        let mut edit: Option<usize> = None;
        egui::Grid::new("libgen_site_table").striped(true).num_columns(if point { 6 } else { 4 }).spacing([18.0, 4.0]).show(ui, |ui| {
            // Saturation positions carry no codon scheme or diversity yet: that is chosen on the
            // next step. Point libraries choose their variants here.
            let headers: &[&str] = if point { &["Position", "Antibody numbering", "WT", "Variants", "Diversity", ""] } else { &["Position", "Antibody numbering", "WT", ""] };
            for h in headers {
                ui.label(RichText::new(*h).strong());
            }
            ui.end_row();
            for s in &self.sites {
                ui.label(RichText::new(format!("{}{}", s.wt as char, s.pos + 1)).monospace());
                ui.label(match self.view_scheme.map(|i| self.tracks[i].scheme.as_str()) {
                    Some(name) => s.numbering.iter().find(|(a, _)| a == name).map_or(String::new(), |(_, b)| b.clone()),
                    None => String::new(),
                });
                ui.label(RichText::new((s.wt as char).to_string()).monospace());
                if point {
                    let text: String = s.choices().iter().map(|&a| a as char).collect::<String>();
                    if ui.link(RichText::new(text).monospace()).on_hover_text("Edit the variants").clicked() {
                        edit = Some(s.pos);
                    }
                    ui.label(format!("{}{}", s.choices().len(), if s.include_wt { " (with WT)" } else { "" }));
                }
                if ui.small_button(egui_phosphor::regular::TRASH).on_hover_text("Remove this position").clicked() {
                    remove = Some(s.pos);
                }
                ui.end_row();
            }
        });
        if let Some(pos) = remove {
            self.sites.retain(|s| s.pos != pos);
            self.overrides.remove(&pos);
        }
        if let Some(pos) = edit {
            self.open_picker(vec![pos]);
        }
        ui.add_space(4.0);
        if point {
            let total_aa: u128 = self.sites.iter().fold(1u128, |a, s| a.saturating_mul(s.choices().len().max(1) as u128));
            ui.weak(format!("Combined protein-level diversity: {}", count_words(total_aa)));
        }
    }
}
