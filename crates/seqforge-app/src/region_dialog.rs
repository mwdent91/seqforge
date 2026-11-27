//! The Antibody Region Settings dialog (Tools → Antibody region settings…, or *Settings…* in the
//! Regions section of the Antibody Properties tab).
//!
//! The **regions table**: each region's class, numbering scheme, chain, spec (the positions and/or
//! patterns that make it up) and note. A region is defined by where its residues are in an
//! antibody numbering scheme, by what they are, or both: `I253` (this residue at this position),
//! `253` (a position), `234-239` (a range), `N[^P][ST]@297-299` (a motif inside a window of
//! positions) or `HEALHNHY` (a motif anywhere).
//!
//! The dialog edits a **draft**; nothing is written until **Apply** / **OK**, which sends the
//! differences as the verbs the command line has (`antibody-region-set`,
//! `antibody-region-remove`) and then asks the app to reload its config. **Cancel** discards the
//! draft.

use egui::Ui;
use egui_extras::{Column, TableBuilder};
use seqforge_core::{RegionRuleInfo, ViewerRequest, ViewerResponse};

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

/// The numbering schemes a region can use.
const SCHEMES: [&str; 6] = ["eu", "imgt", "kabat", "chothia", "martin", "aho"];

const SPEC_HELP: &str = "Terms separated by commas or spaces: I253 (this residue at position 253), 253 (a position), \
                         234-239 (a range of positions), N[^P][ST]@297-299 (a motif inside a window of positions), \
                         HEALHNHY (a motif anywhere). X is any residue, [ST] one of, [^P] none of, ^ and $ the ends";

pub struct RegionDialog {
    /// The table as last saved.
    base_rules: Vec<RegionRuleInfo>,
    /// The draft being edited.
    rules: Vec<RegionRuleInfo>,
    new_id: String,
    new_class: String,
    new_scheme: String,
    new_spec: String,
    needs_init: bool,
    /// Last outcome: `(ok, message)`.
    status: Option<(bool, String)>,
}

impl Default for RegionDialog {
    fn default() -> Self {
        Self::new()
    }
}

/// The rule a row describes, checked.
fn check(r: &RegionRuleInfo) -> Result<(), String> {
    seqforge_bio::RegionRule::new(&r.id, &r.class, &r.scheme, &r.chain, &r.spec, &r.note).map(|_| ())
}

impl RegionDialog {
    pub fn new() -> Self {
        Self {
            base_rules: Vec::new(),
            rules: Vec::new(),
            new_id: String::new(),
            new_class: String::new(),
            new_scheme: "eu".into(),
            new_spec: String::new(),
            needs_init: true,
            status: None,
        }
    }

    fn load(&mut self, run: Runner) {
        match run(ViewerRequest::AntibodyRegionRules) {
            Ok(ViewerResponse::AntibodyRegionRules { rules, .. }) => {
                self.base_rules = rules.clone();
                self.rules = rules;
            }
            Ok(_) => self.status = Some((false, "unexpected response".into())),
            Err(e) => self.status = Some((false, e)),
        }
    }

    fn dirty(&self) -> bool {
        self.rules != self.base_rules
    }

    /// The first reason the draft cannot be applied, if any.
    fn problem(&self) -> Option<String> {
        for (i, r) in self.rules.iter().enumerate() {
            if r.id.trim().is_empty() {
                return Some("A region has no id.".into());
            }
            if self.rules[..i].iter().any(|o| o.id == r.id) {
                return Some(format!("Two regions are named {:?}.", r.id));
            }
            if let Err(e) = check(r) {
                return Some(format!("{}: {e}", r.id));
            }
        }
        None
    }

    /// Why the typed new region cannot be added, if it cannot (empty = just not filled in).
    fn new_rule_problem(&self) -> Option<String> {
        let (id, spec) = (self.new_id.trim(), self.new_spec.trim());
        if id.is_empty() || spec.is_empty() {
            return Some(String::new());
        }
        if self.rules.iter().any(|r| r.id == id) {
            return Some(format!("{id:?} already exists."));
        }
        seqforge_bio::RegionRule::new(id, &self.new_class, &self.new_scheme, "", spec, "").err()
    }

    /// Send the draft's differences as verbs, then re-read the table.
    fn apply(&mut self, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(p) = self.problem() {
            self.status = Some((false, p));
            return false;
        }
        let mut errors = Vec::new();
        let mut set = |req: ViewerRequest| {
            if let Err(e) = run(req) {
                errors.push(e);
            }
        };
        for old in &self.base_rules {
            if !self.rules.iter().any(|r| r.id == old.id) {
                set(ViewerRequest::AntibodyRegionRemove { id: old.id.clone() });
            }
        }
        for r in &self.rules {
            if self.base_rules.iter().any(|o| o == r) {
                continue;
            }
            set(ViewerRequest::AntibodyRegionSet {
                id: r.id.clone(),
                class: Some(r.class.clone()),
                scheme: Some(r.scheme.clone()),
                chain: Some(r.chain.clone()),
                spec: Some(r.spec.clone()),
                note: Some(r.note.clone()),
            });
        }
        self.load(run);
        cmds.push(AppCommand::ReloadConfig);
        if errors.is_empty() {
            self.status = Some((true, "Antibody regions saved.".into()));
            true
        } else {
            self.status = Some((false, errors.join("  ")));
            false
        }
    }

    /// Draw the dialog. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if self.needs_init {
            self.needs_init = false;
            self.load(run);
        }
        let mut open = true;
        let mut close = false;
        crate::modal::fixed(ctx, "Antibody Region Settings", egui::vec2(940.0, 520.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.strong("Antibody regions");
                ui.weak(
                    "A region is a set of residues of an antibody, defined by position in a numbering scheme (EU for the \
                     constant regions) and/or by sequence: a binding site, a glycosylation sequon, a hinge.",
                );
                let body_h = (ui.available_height() - 80.0).max(120.0);
                self.table(ui, body_h);
                ui.add_space(6.0);
                self.add_row(ui);
                ui.separator();
                self.footer(ui, run, cmds, &mut close);
            });
        open && !close
    }

    fn table(&mut self, ui: &mut Ui, height: f32) {
        let mut remove: Option<usize> = None;
        let rules = &mut self.rules;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(120.0))
            .column(Column::exact(120.0))
            .column(Column::exact(80.0))
            .column(Column::exact(44.0))
            .column(Column::exact(230.0))
            .column(Column::remainder().at_least(140.0))
            .column(Column::exact(64.0))
            .header(20.0, |mut h| {
                for t in ["Region", "Class", "Scheme", "Chain", "Spec", "Note", ""] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rules.len(), |mut row| {
                    let i = row.index();
                    let r = &mut rules[i];
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.id).font(egui::TextStyle::Monospace).desired_width(110.0))
                            .on_hover_text("The region's name. Editing it replaces the region");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.class).desired_width(110.0))
                            .on_hover_text("The kind of region; the Regions list groups by it");
                    });
                    row.col(|ui| {
                        egui::ComboBox::from_id_salt(("region_scheme", i))
                            .selected_text(r.scheme.clone())
                            .width(70.0)
                            .show_ui(ui, |ui| {
                                for s in SCHEMES {
                                    ui.selectable_value(&mut r.scheme, s.to_string(), s);
                                }
                            })
                            .response
                            .on_hover_text("The numbering the positions are in: eu for the constant regions, or a variable-domain scheme");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.chain).desired_width(34.0))
                            .on_hover_text("H or L; empty for either chain");
                    });
                    row.col(|ui| {
                        let bad = check(r).is_err();
                        let mut edit = egui::TextEdit::singleline(&mut r.spec).font(egui::TextStyle::Monospace).desired_width(220.0);
                        if bad {
                            edit = edit.text_color(ui.visuals().error_fg_color);
                        }
                        ui.add(edit).on_hover_text(SPEC_HELP);
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.note).desired_width(f32::INFINITY))
                            .on_hover_text("What the region is, shown when its row is selected");
                    });
                    row.col(|ui| {
                        if ui.add(egui::Button::new("Remove").small()).on_hover_text("Delete this region from the table").clicked() {
                            remove = Some(i);
                        }
                    });
                });
            });
        if let Some(i) = remove {
            self.rules.remove(i);
        }
    }

    fn add_row(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.label("New region");
            ui.add(egui::TextEdit::singleline(&mut self.new_id).hint_text("id, e.g. my-site").desired_width(120.0));
            ui.add(egui::TextEdit::singleline(&mut self.new_class).hint_text("class").desired_width(110.0));
            egui::ComboBox::from_id_salt("new_region_scheme")
                .selected_text(self.new_scheme.clone())
                .width(70.0)
                .show_ui(ui, |ui| {
                    for s in SCHEMES {
                        ui.selectable_value(&mut self.new_scheme, s.to_string(), s);
                    }
                })
                .response
                .on_hover_text("The numbering the positions are in");
            ui.add(egui::TextEdit::singleline(&mut self.new_spec).hint_text("spec, e.g. I253 H435 234-239").desired_width(220.0))
                .on_hover_text(SPEC_HELP);
            let problem = self.new_rule_problem();
            let ok = problem.is_none();
            let add = ui.add_enabled(ok, egui::Button::new("Add"));
            let clicked = add.clicked();
            if let Some(p) = &problem
                && !p.is_empty()
            {
                add.on_disabled_hover_text(p);
                ui.colored_label(ui.visuals().warn_fg_color, p);
            }
            if ok && clicked {
                self.rules.push(RegionRuleInfo {
                    id: self.new_id.trim().to_string(),
                    class: self.new_class.trim().to_string(),
                    scheme: self.new_scheme.clone(),
                    chain: String::new(),
                    spec: self.new_spec.trim().to_string(),
                    note: String::new(),
                });
                self.new_id.clear();
                self.new_class.clear();
                self.new_spec.clear();
            }
        });
    }

    fn footer(&mut self, ui: &mut Ui, run: Runner, cmds: &mut Vec<AppCommand>, close: &mut bool) {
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
                if ui.add_enabled(can, egui::Button::new("OK")).on_hover_text("Save the changes and close").clicked()
                    && (!dirty || self.apply(run, cmds))
                {
                    *close = true;
                }
                if ui.button("Cancel").on_hover_text("Close without saving").clicked() {
                    *close = true;
                }
                if ui
                    .add_enabled(can && dirty, egui::Button::new("Apply"))
                    .on_hover_text("Save the changes and keep the dialog open")
                    .clicked()
                {
                    self.apply(run, cmds);
                }
                if ui
                    .button("Reload")
                    .on_hover_text("Read the table from its CSV file again (after editing it); unapplied changes are discarded")
                    .clicked()
                {
                    self.load(run);
                    self.status = Some((true, "Reloaded from the file.".into()));
                }
                if ui
                    .button("Open CSV")
                    .on_hover_text("Open the antibody regions as a CSV file in your editor. Save it, then Reload")
                    .clicked()
                {
                    cmds.push(AppCommand::OpenCsv(seqforge_session::config_csv::ConfigCsv::AntibodyRegions));
                }
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rule(id: &str) -> RegionRuleInfo {
        RegionRuleInfo { id: id.into(), class: "C".into(), scheme: "eu".into(), chain: "H".into(), spec: "I253".into(), note: String::new() }
    }

    fn dialog(base: &[&str], rules: &[&str]) -> RegionDialog {
        let mut d = RegionDialog::new();
        d.base_rules = base.iter().map(|i| rule(i)).collect();
        d.rules = rules.iter().map(|i| rule(i)).collect();
        d.needs_init = false;
        d
    }

    #[test]
    fn apply_sends_only_the_differences() {
        let mut d = dialog(&["a", "b"], &["a", "b"]);
        d.rules.retain(|r| r.id != "a");
        d.rules.push(rule("c"));
        d.rules[0].spec = "H435".into();
        let mut sent = Vec::new();
        let mut run = |req: ViewerRequest| {
            sent.push(format!("{req:?}"));
            Ok(ViewerResponse::AntibodyRegionRules { rules: vec![rule("b")], user_table: true })
        };
        let mut cmds = Vec::new();
        assert!(d.apply(&mut run, &mut cmds));
        let joined = sent.join("\n");
        assert!(joined.contains("AntibodyRegionRemove { id: \"a\" }"), "{joined}");
        assert!(joined.contains("AntibodyRegionSet { id: \"b\"") && joined.contains("AntibodyRegionSet { id: \"c\""), "{joined}");
        assert_eq!(cmds.len(), 1);
    }

    #[test]
    fn a_duplicate_or_bad_region_is_refused() {
        let mut d = dialog(&[], &["a"]);
        d.new_id = "a".into();
        d.new_spec = "I253".into();
        assert!(d.new_rule_problem().unwrap().contains("already"));
        d.new_id = "z".into();
        assert!(d.new_rule_problem().is_none());
        d.new_spec = "N[@297".into();
        assert!(d.new_rule_problem().is_some());
        d.rules.push(rule("a"));
        assert!(d.problem().unwrap().contains("Two regions"));
        d.rules.pop();
        d.rules[0].scheme = "nope".into();
        assert!(d.problem().is_some());
    }
}
