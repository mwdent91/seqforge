//! **Tools → Peptide library…**: the two tables behind the peptide editor's menus.
//!
//! *Residues* are the non-natural amino acids (name, the standard residue each behaves like for
//! charge and hydropathy, and its mass inside a chain). *Groups* are everything else the menus
//! offer: modifications (`[Ac]`), linkers, fatty acids, labels and caps (the pieces of a
//! `{PEG4-BrAc}` branch) and the groups for the N- and C-terminus. A group's mass is the net
//! mass it adds when attached.
//!
//! Each table is one CSV file (`peptide_residues.csv`, `peptide_groups.csv`) in the install
//! directory's `data` folder, and every row of them can be edited or removed. The dialog edits a
//! **draft**; **Apply** / **OK** save it and hand the result to the open peptides. **Open CSV**
//! edits the file by hand (**Reload** reads it back). Putting the shipped tables back is in the
//! main Settings (Data tables). The editor is GUI-only, so the tables have no verbs.

use egui::Ui;
use egui_extras::{Column, TableBuilder};
use seqforge_bio::{GroupDef, GroupKind, PeptideLibrary as Library, ResidueDef};

use crate::peptide_tab::Peptides;
use seqforge_session::peptide_tables::{groups_path, load as load_library, residues_path, save_files, sync_files};

const KINDS: [GroupKind; 7] = [
    GroupKind::Mod,
    GroupKind::Linker,
    GroupKind::Lipid,
    GroupKind::Label,
    GroupKind::Cap,
    GroupKind::NTerm,
    GroupKind::CTerm,
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Page {
    Residues,
    Groups,
}

pub struct PeptideLibraryDialog {
    base: Library,
    draft: Library,
    page: Page,
    /// Last outcome: `(ok, message)`.
    status: Option<(bool, String)>,
}

/// Characters that would break the notation.
fn bad_name(name: &str, group: bool) -> Option<&'static str> {
    if name.trim().is_empty() {
        return Some("has no name");
    }
    if name.chars().any(|c| c.is_whitespace() || "()[]{}^,".contains(c)) {
        return Some("has a space, bracket, ^ or comma in its name");
    }
    if group && name.contains('-') {
        return Some("has a - in its name (it separates the pieces of a branch)");
    }
    None
}

/// The two masses of a net formula as text for the table; a dash when it cannot be weighed.
fn masses_text(net_formula: &str) -> (String, String) {
    match seqforge_bio::formula_mass(net_formula) {
        Ok((m, a)) if !net_formula.trim().is_empty() => (format!("{m:.4}"), format!("{a:.4}")),
        _ => ("\u{2013}".into(), "\u{2013}".into()),
    }
}

impl PeptideLibraryDialog {
    pub fn new(current: &Library) -> Self {
        // A missing file is written from the shipped tables; an existing one is left as it is.
        let _ = sync_files(&Self::dir());
        Self { base: current.clone(), draft: current.clone(), page: Page::Residues, status: None }
    }

    fn dirty(&self) -> bool {
        self.draft != self.base
    }

    /// The first reason the draft cannot be applied, if any.
    fn problem(&self) -> Option<String> {
        for (i, r) in self.draft.residues.iter().enumerate() {
            if let Some(p) = bad_name(&r.name, false) {
                return Some(format!("Residue {} {p}.", i + 1));
            }
            if self.draft.residues[..i].iter().any(|o| o.name.eq_ignore_ascii_case(&r.name)) {
                return Some(format!("Two residues are named {:?}.", r.name));
            }
            if !r.parent.is_empty() && !(r.parent.len() == 1 && r.parent.bytes().all(|b| b.is_ascii_alphabetic())) {
                return Some(format!("{}: the parent must be one standard letter, or empty.", r.name));
            }
            if r.formula.trim().is_empty() {
                return Some(format!("{}: give its formula; the masses are worked out from it.", r.name));
            }
            if let Err(e) = seqforge_bio::formula_mass(&r.net_formula()) {
                return Some(format!("{}: {e}.", r.name));
            }
        }
        for (i, g) in self.draft.groups.iter().enumerate() {
            if let Some(p) = bad_name(&g.name, true) {
                return Some(format!("Group {} {p}.", i + 1));
            }
            if self.draft.groups[..i].iter().any(|o| o.kind == g.kind && o.name.eq_ignore_ascii_case(&g.name)) {
                return Some(format!("Two {} groups are named {:?}.", g.kind.word(), g.name));
            }
            if g.formula.trim().is_empty() {
                return Some(format!("{}: give its formula (0 for no atoms); the masses are worked out from it.", g.name));
            }
            if let Err(e) = seqforge_bio::formula_mass(&g.net_formula()) {
                return Some(format!("{}: {e}.", g.name));
            }
        }
        None
    }

    fn dir() -> std::path::PathBuf {
        seqforge_session::tables::data_dir()
    }

    fn apply(&mut self, peptides: &mut Peptides) -> bool {
        if let Some(p) = self.problem() {
            self.status = Some((false, p));
            return false;
        }
        // Every mass is worked out from its formula.
        if let Err(e) = self.draft.refresh_masses() {
            self.status = Some((false, e));
            return false;
        }
        let dir = Self::dir();
        match save_files(&dir, &self.draft).map(|()| load_library(&dir)) {
            Ok((lib, warnings)) => {
                peptides.set_library(lib.clone(), warnings);
                self.base = lib.clone();
                self.draft = lib;
                self.status = Some((true, "Peptide library saved.".into()));
                true
            }
            Err(e) => {
                self.status = Some((false, e.to_string()));
                false
            }
        }
    }

    fn reload(&mut self, peptides: &mut Peptides) {
        let (lib, warnings) = load_library(&Self::dir());
        peptides.set_library(lib.clone(), warnings.clone());
        self.base = lib.clone();
        self.draft = lib;
        self.status = Some(if warnings.is_empty() {
            (true, "Reloaded from the files.".into())
        } else {
            (false, format!("Reloaded; skipped: {}", warnings.join("  ")))
        });
    }

    fn open_csv(&mut self) {
        let dir = Self::dir();
        // A missing file is written first, so there is something to open.
        if let Err(e) = sync_files(&dir) {
            self.status = Some((false, e.to_string()));
            return;
        }
        let path = if self.page == Page::Residues { residues_path(&dir) } else { groups_path(&dir) };
        self.status = match crate::config::open_in_editor(&path) {
            Ok(()) => None,
            Err(e) => Some((false, format!("Could not open the file: {e}"))),
        };
    }

    /// Draw the dialog. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, peptides: &mut Peptides) -> bool {
        let mut open = true;
        let mut close = false;
        crate::modal::fixed(ctx, "Peptide Library", egui::vec2(780.0, 540.0)).open(&mut open).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.selectable_value(&mut self.page, Page::Residues, format!("Residues ({})", self.draft.residues.len()))
                    .on_hover_text("Non-natural amino acids: written (Name) in the peptide's text");
                ui.selectable_value(&mut self.page, Page::Groups, format!("Groups ({})", self.draft.groups.len()))
                    .on_hover_text("Modifications [Name], branch pieces {Name-Name} and the groups for the two ends");
            });
            ui.separator();
            let h = (ui.available_height() - 78.0).max(120.0);
            match self.page {
                Page::Residues => {
                    ui.weak("Mass is the residue inside a chain (the amino acid less water). Parent: the standard residue it behaves like for charge and hydropathy.");
                    self.residues(ui, h);
                    if ui.button("Add residue").on_hover_text("A new row at the end of the table").clicked() {
                        self.draft.residues.push(ResidueDef { name: String::new(), parent: String::new(), mono: 0.0, avg: 0.0, formula: String::new(), note: String::new(), genscript: String::new() });
                    }
                }
                Page::Groups => {
                    ui.weak("Mass is what the group adds when attached: a linker unit its mass less water, a cap or modification the group less the hydrogen it replaces.");
                    self.groups(ui, h);
                    if ui.button("Add group").on_hover_text("A new row at the end of the table").clicked() {
                        self.draft.groups.push(GroupDef { name: String::new(), kind: GroupKind::Mod, mono: 0.0, avg: 0.0, formula: String::new(), note: String::new(), genscript: String::new() });
                    }
                }
            }
            ui.separator();
            self.footer(ui, peptides, &mut close);
        });
        open && !close
    }

    fn residues(&mut self, ui: &mut Ui, height: f32) {
        let mut remove = None;
        let rows = &mut self.draft.residues;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(130.0))
            .column(Column::exact(56.0))
            .column(Column::exact(170.0))
            .column(Column::exact(92.0))
            .column(Column::exact(92.0))
            .column(Column::remainder().at_least(120.0))
            .column(Column::exact(64.0))
            .header(20.0, |mut h| {
                for (t, tip) in [
                    ("Name", ""),
                    ("Parent", ""),
                    ("Formula", "The free amino acid; the water a residue loses in a chain is subtracted for you"),
                    ("Mono mass", "Worked out from the formula, as the residue in a chain"),
                    ("Avg mass", "Worked out from the formula, as the residue in a chain"),
                    ("Note", ""),
                    ("", ""),
                ] {
                    h.col(|ui| {
                        let r = ui.strong(t);
                        if !tip.is_empty() {
                            r.on_hover_text(tip);
                        }
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let r = &mut rows[i];
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.name).desired_width(120.0)).on_hover_text("How the residue is written in parentheses, e.g. (Aib)");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.parent).desired_width(40.0)).on_hover_text("One standard letter (K for ornithine), or empty");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.formula).desired_width(160.0))
                            .on_hover_text("The atoms of the free amino acid, e.g. C7H16N2O2 for N-methyllysine. The water lost when it joins a chain is subtracted for you.");
                    });
                    let (mono, avg) = masses_text(&r.net_formula());
                    row.col(|ui| {
                        ui.monospace(mono).on_hover_text("Monoisotopic mass of the residue in a chain, worked out from the formula");
                    });
                    row.col(|ui| {
                        ui.monospace(avg).on_hover_text("Average mass of the residue in a chain, worked out from the formula");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.note).desired_width(f32::INFINITY));
                    });
                    row.col(|ui| {
                        if ui.add(egui::Button::new("Remove").small()).on_hover_text("Delete this row").clicked() {
                            remove = Some(i);
                        }
                    });
                });
            });
        if let Some(i) = remove {
            self.draft.residues.remove(i);
        }
    }

    fn groups(&mut self, ui: &mut Ui, height: f32) {
        let mut remove = None;
        let rows = &mut self.draft.groups;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(120.0))
            .column(Column::exact(86.0))
            .column(Column::exact(170.0))
            .column(Column::exact(92.0))
            .column(Column::exact(92.0))
            .column(Column::remainder().at_least(120.0))
            .column(Column::exact(64.0))
            .header(20.0, |mut h| {
                for (t, tip) in [
                    ("Name", ""),
                    ("Kind", ""),
                    ("Formula", "A linker, lipid, label or cap: the free molecule (the water lost on joining is subtracted for you). A modification or an end group: the atoms it adds"),
                    ("Mono mass", "Worked out from the formula: the mass the group adds"),
                    ("Avg mass", "Worked out from the formula: the mass the group adds"),
                    ("Note", ""),
                    ("", ""),
                ] {
                    h.col(|ui| {
                        let r = ui.strong(t);
                        if !tip.is_empty() {
                            r.on_hover_text(tip);
                        }
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let g = &mut rows[i];
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut g.name).desired_width(110.0)).on_hover_text("How the group is written, e.g. [Ac], {PEG4-BrAc} or the first / last item");
                    });
                    row.col(|ui| {
                        ui.scope(|ui| {
                            egui::ComboBox::from_id_salt(("pep_kind", i)).width(70.0).selected_text(g.kind.word()).show_ui(ui, |ui| {
                                for k in KINDS {
                                    ui.selectable_value(&mut g.kind, k, k.word());
                                }
                            })
                            .response
                            .on_hover_text("mod: [..] after a residue; linker / lipid / label / cap: a piece of a {..} branch; nterm / cterm: a group for an end");
                        });
                    });
                    row.col(|ui| {
                        let tip = if g.kind.in_branch() {
                            "The atoms of the free molecule (the amino-PEG acid, the fatty acid, the biotin ...). The water lost when it joins is subtracted for you."
                        } else {
                            "The atoms it adds, e.g. C2H2O for acetyl. A sign applies to what follows it: -NH3 takes atoms away, NH-O adds N and H and removes O. 0 is no atoms."
                        };
                        ui.add(egui::TextEdit::singleline(&mut g.formula).desired_width(160.0)).on_hover_text(tip);
                    });
                    let (mono, avg) = masses_text(&g.net_formula());
                    row.col(|ui| {
                        ui.monospace(mono).on_hover_text("Monoisotopic mass added, worked out from the formula");
                    });
                    row.col(|ui| {
                        ui.monospace(avg).on_hover_text("Average mass added, worked out from the formula");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut g.note).desired_width(f32::INFINITY));
                    });
                    row.col(|ui| {
                        if ui.add(egui::Button::new("Remove").small()).on_hover_text("Delete this row").clicked() {
                            remove = Some(i);
                        }
                    });
                });
            });
        if let Some(i) = remove {
            self.draft.groups.remove(i);
        }
    }

    fn footer(&mut self, ui: &mut Ui, peptides: &mut Peptides, close: &mut bool) {
        let problem = self.problem();
        let dirty = self.dirty();
        ui.horizontal(|ui| {
            if let Some(p) = &problem {
                ui.colored_label(ui.visuals().warn_fg_color, p);
            } else if let Some((ok, msg)) = &self.status {
                let c = if *ok { ui.visuals().text_color() } else { ui.visuals().error_fg_color };
                ui.colored_label(c, msg);
            } else if dirty {
                ui.weak("Unapplied changes");
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let can = problem.is_none();
                if ui.add_enabled(can, egui::Button::new("OK")).on_hover_text("Save the tables and close").clicked() && (!dirty || self.apply(peptides)) {
                    *close = true;
                }
                if ui.button("Cancel").on_hover_text("Close without saving").clicked() {
                    *close = true;
                }
                if ui.add_enabled(can && dirty, egui::Button::new("Apply")).on_hover_text("Save the tables and keep the dialog open").clicked() {
                    self.apply(peptides);
                }
                if ui.button("Reload").on_hover_text("Read the tables from their files again (after editing the CSV); unapplied changes are discarded").clicked() {
                    self.reload(peptides);
                }
                if ui.button("Open CSV").on_hover_text("Open this table's CSV file in your editor. Save it, then Reload").clicked() {
                    self.open_csv();
                }
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_that_would_break_the_notation_are_refused() {
        let mut d = PeptideLibraryDialog::new(&Library::builtin());
        assert!(d.problem().is_none(), "the shipped tables are fine");
        d.draft.groups.push(GroupDef { name: "PEG-4".into(), kind: GroupKind::Linker, mono: 1.0, avg: 1.0, formula: String::new(), note: String::new(), genscript: String::new() });
        assert!(d.problem().unwrap().contains('-'));
        d.draft.groups.pop();
        d.draft.residues.push(ResidueDef { name: "Aib".into(), parent: "A".into(), mono: 1.0, avg: 1.0, formula: String::new(), note: String::new(), genscript: String::new() });
        assert!(d.problem().unwrap().contains("Two residues"));
        d.draft.residues.pop();
        d.draft.residues.push(ResidueDef { name: "My(res)".into(), parent: String::new(), mono: 1.0, avg: 1.0, formula: String::new(), note: String::new(), genscript: String::new() });
        assert!(d.problem().is_some());
    }

    /// A row is its formula: one without it, or with atoms that cannot be weighed, is refused, and
    /// the masses of the rest are worked out (less the water for a residue).
    #[test]
    fn every_row_needs_a_formula_and_the_masses_follow_it() {
        let mut d = PeptideLibraryDialog::new(&Library::builtin());
        assert!(d.problem().is_none());
        d.draft.residues.push(ResidueDef { name: "MeK2".into(), parent: "K".into(), mono: 0.0, avg: 0.0, formula: String::new(), note: String::new(), genscript: String::new() });
        assert!(d.problem().unwrap().contains("formula"));
        d.draft.residues.last_mut().unwrap().formula = "C7H16N2O2".into();
        assert!(d.problem().is_none());
        d.draft.residues.last_mut().unwrap().formula = "C7H16N2Xx".into();
        assert!(d.problem().unwrap().contains("Xx"));
        d.draft.residues.last_mut().unwrap().formula = "C7H16N2O2".into();
        d.draft.refresh_masses().unwrap();
        let r = d.draft.residue("MeK2").unwrap();
        assert!((r.mono - 142.1106).abs() < 1e-3, "{}", r.mono);
    }
}
