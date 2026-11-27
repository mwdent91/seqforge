//! The Liability Settings dialog (Tools → Liability settings…, or *Settings…* in the
//! Antibody Properties tab).
//!
//! What the Liabilities section of the Antibody Properties tab looks for: the least serious hit shown, the CDR charge and hydrophobicity checks, and the **rules
//! table** (which rules are on, and each rule's severity in a CDR, a framework and a
//! constant domain; rules can be added and removed).
//!
//! The dialog edits a **draft**; nothing is written until **Apply** / **OK**, which sends
//! the differences as the verbs the command line has (`config-set protein.liabilities.*`,
//! `liability-rule-set`, `liability-rule-remove`) and then asks the app to reload its
//! config. **Cancel** discards the draft. The colors of the severities are theme colors
//! (Settings → Appearance).

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_core::{LiabilityRuleInfo, ViewerRequest, ViewerResponse};
use seqforge_session::settings::LiabilitySettings;

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

/// Severities a rule can take.
const SEVERITIES: [&str; 5] = ["none", "info", "low", "medium", "high"];

pub struct LiabilityDialog {
    /// The settings and rules as last saved.
    base: LiabilitySettings,
    base_rules: Vec<LiabilityRuleInfo>,
    /// The draft being edited.
    draft: LiabilitySettings,
    rules: Vec<LiabilityRuleInfo>,
    new_id: String,
    new_class: String,
    new_motif: String,
    needs_init: bool,
    /// Last outcome: `(ok, message)`.
    status: Option<(bool, String)>,
}

fn config_set(key: &str, value: impl ToString) -> ViewerRequest {
    ViewerRequest::ConfigSet {
        key: format!("protein.liabilities.{key}"),
        value: value.to_string(),
        theme: None,
    }
}

impl LiabilityDialog {
    pub fn new(current: &LiabilitySettings) -> Self {
        Self {
            base: current.clone(),
            base_rules: Vec::new(),
            draft: current.clone(),
            rules: Vec::new(),
            new_id: String::new(),
            new_class: String::new(),
            new_motif: String::new(),
            needs_init: true,
            status: None,
        }
    }

    fn load(&mut self, run: Runner) {
        match run(ViewerRequest::LiabilityRules) {
            Ok(ViewerResponse::LiabilityRules { rules, .. }) => {
                self.base_rules = rules.clone();
                self.rules = rules;
            }
            Ok(_) => self.status = Some((false, "unexpected response".into())),
            Err(e) => self.status = Some((false, e)),
        }
    }

    fn dirty(&self) -> bool {
        self.draft != self.base || self.rules != self.base_rules
    }

    /// The first reason the draft cannot be applied, if any.
    fn problem(&self) -> Option<String> {
        for (i, r) in self.rules.iter().enumerate() {
            if r.id.trim().is_empty() {
                return Some("A rule has no id.".into());
            }
            if self.rules[..i].iter().any(|o| o.id == r.id) {
                return Some(format!("Two rules are named {:?}.", r.id));
            }
        }
        None
    }

    /// Why the typed new rule cannot be added, if it cannot (empty = just not filled in).
    fn new_rule_problem(&self) -> Option<String> {
        let (id, class, motif) = (self.new_id.trim(), self.new_class.trim(), self.new_motif.trim());
        if id.is_empty() || class.is_empty() || motif.is_empty() {
            return Some(String::new());
        }
        if self.rules.iter().any(|r| r.id == id) {
            return Some(format!("{id:?} already exists."));
        }
        seqforge_bio::LiabilityRule::new(id, class, motif, [seqforge_bio::LiabilitySeverity::Medium; 3], "")
            .err()
    }

    /// Send the draft's differences as verbs, then re-read the table.
    fn apply(&mut self, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(p) = self.problem() {
            self.status = Some((false, p));
            return false;
        }
        let mut errors = Vec::new();
        let (d, b) = (&self.draft, &self.base);
        let mut set = |req: ViewerRequest| {
            if let Err(e) = run(req) {
                errors.push(e);
            }
        };
        if d.min_severity != b.min_severity {
            set(config_set("min_severity", &d.min_severity));
        }
        if d.cdr_net_charge != b.cdr_net_charge {
            set(config_set("cdr_net_charge", d.cdr_net_charge));
        }
        if d.cdr_hydrophobic != b.cdr_hydrophobic {
            set(config_set("cdr_hydrophobic", d.cdr_hydrophobic));
        }
        if d.disabled != b.disabled {
            set(config_set("disabled", &d.disabled));
        }
        for old in &self.base_rules {
            if !self.rules.iter().any(|r| r.id == old.id) {
                set(ViewerRequest::LiabilityRuleRemove { id: old.id.clone() });
            }
        }
        for r in &self.rules {
            if self.base_rules.iter().any(|o| o == r) {
                continue;
            }
            set(ViewerRequest::LiabilityRuleSet {
                id: r.id.clone(),
                class: Some(r.class.clone()),
                motif: Some(r.motif.clone()),
                cdr: Some(r.cdr.clone()),
                framework: Some(r.framework.clone()),
                constant: Some(r.constant.clone()),
                note: Some(r.note.clone()),
            });
        }
        self.load(run);
        self.base = self.draft.clone();
        cmds.push(AppCommand::ReloadConfig);
        if errors.is_empty() {
            self.status = Some((true, "Liability settings saved.".into()));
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
        crate::modal::fixed(ctx, "Liability Settings", egui::vec2(780.0, 560.0))
            .open(&mut open)
            .show(ctx, |ui| {
                self.options(ui);
                ui.add_space(6.0);
                ui.strong("Rules");
                ui.weak("A rule is a motif and how serious it is in a CDR, a framework and a constant domain. Untick a rule to leave it out.");
                let body_h = (ui.available_height() - 112.0).max(120.0);
                self.table(ui, body_h);
                ui.add_space(6.0);
                self.add_row(ui);
                ui.separator();
                self.footer(ui, run, cmds, &mut close);
            });
        if !open || close {
            // Closing: make sure the table still has every built-in rule (a deleted one is written back).
            let _ = run(ViewerRequest::LiabilityRules);
        }
        open && !close
    }

    fn options(&mut self, ui: &mut Ui) {
        let d = &mut self.draft;
        egui::Grid::new("liability_options").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            ui.label("Least serious hit shown");
            egui::ComboBox::from_id_salt("liab_min")
                .selected_text(d.min_severity.clone())
                .show_ui(ui, |ui| {
                    for s in &SEVERITIES[1..] {
                        if ui.selectable_label(d.min_severity == *s, *s).clicked() {
                            d.min_severity = (*s).to_string();
                        }
                    }
                })
                .response
                .on_hover_text("Hits below this severity are not reported");
            ui.end_row();

            ui.label("CDR net charge");
            ui.add(egui::DragValue::new(&mut d.cdr_net_charge).range(0..=20).prefix("\u{2265} "))
                .on_hover_text("Report a CDR of five or more residues whose net charge (K, R +1; D, E \u{2212}1) reaches this either way. 0 turns the check off");
            ui.end_row();

            ui.label("CDR hydrophobic fraction");
            ui.add(egui::DragValue::new(&mut d.cdr_hydrophobic).range(0.0..=1.0).speed(0.01).prefix("\u{2265} "))
                .on_hover_text("Report a CDR of five or more residues whose fraction of A V L I M F W reaches this. 0 turns the check off");
            ui.end_row();
        });
    }

    fn table(&mut self, ui: &mut Ui, height: f32) {
        let mut remove: Option<usize> = None;
        let mut off: Vec<String> = self
            .draft
            .disabled
            .split(',')
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .collect();
        let rules = &mut self.rules;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(22.0))
            .column(Column::auto().at_least(120.0))
            .column(Column::auto().at_least(110.0))
            .column(Column::auto().at_least(90.0))
            .column(Column::exact(78.0))
            .column(Column::exact(78.0))
            .column(Column::exact(78.0))
            .column(Column::remainder())
            .header(20.0, |mut h| {
                for t in ["", "Rule", "Class", "Motif", "CDR", "Framework", "Constant", ""] {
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
                        let mut on = !off.contains(&r.id);
                        if ui.checkbox(&mut on, "").on_hover_text("Use this rule").changed() {
                            if on {
                                off.retain(|x| x != &r.id);
                            } else {
                                off.push(r.id.clone());
                            }
                        }
                    });
                    row.col(|ui| {
                        let before = r.id.clone();
                        let edit = ui
                            .add(egui::TextEdit::singleline(&mut r.id).font(egui::TextStyle::Monospace).desired_width(110.0))
                            .on_hover_text(format!("{}\n\nEditing the id replaces the rule", r.note));
                        if edit.changed() && off.contains(&before) {
                            // A switched-off rule stays off under its new name.
                            off.retain(|x| x != &before);
                            off.push(r.id.clone());
                        }
                    });
                    row.col(|ui| {
                        ui.label(&r.class);
                    });
                    row.col(|ui| {
                        ui.label(RichText::new(&r.motif).monospace()).on_hover_text("X any residue, [ST] one of, [^P] none of, ^ start, $ end");
                    });
                    for (salt, value) in [("cdr", &mut r.cdr), ("fr", &mut r.framework), ("const", &mut r.constant)] {
                        row.col(|ui| {
                            ui.scope(|ui| {
                                egui::ComboBox::from_id_salt((salt, i))
                                    .width(66.0)
                                    .selected_text(value.clone())
                                    .show_ui(ui, |ui| {
                                        for s in SEVERITIES {
                                            if ui.selectable_label(value == s, s).clicked() {
                                                *value = s.to_string();
                                            }
                                        }
                                    })
                                    .response
                                    .on_hover_text("How serious a hit is here (none = not reported)");
                            });
                        });
                    }
                    row.col(|ui| {
                        if ui
                            .add(egui::Button::new("Remove").small())
                            .on_hover_text("Delete this rule from the table")
                            .clicked()
                        {
                            remove = Some(i);
                        }
                    });
                });
            });
        self.draft.disabled = off.join(",");
        if let Some(i) = remove {
            self.rules.remove(i);
        }
    }

    fn add_row(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.label("New rule");
            ui.add(egui::TextEdit::singleline(&mut self.new_id).hint_text("id, e.g. my-rule").desired_width(120.0));
            ui.add(egui::TextEdit::singleline(&mut self.new_class).hint_text("class").desired_width(110.0));
            ui.add(egui::TextEdit::singleline(&mut self.new_motif).hint_text("motif, e.g. N[^P][ST]").desired_width(150.0))
                .on_hover_text("Residues, X (any), [ST] (one of), [^P] (none of), ^ and $ for the ends");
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
                self.rules.push(LiabilityRuleInfo {
                    id: self.new_id.trim().to_string(),
                    class: self.new_class.trim().to_string(),
                    motif: self.new_motif.trim().to_string(),
                    cdr: "medium".into(),
                    framework: "medium".into(),
                    constant: "medium".into(),
                    note: String::new(),
                });
                self.new_id.clear();
                self.new_class.clear();
                self.new_motif.clear();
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
                if ui
                    .add_enabled(can, egui::Button::new("OK"))
                    .on_hover_text("Save the changes and close")
                    .clicked()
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
                    self.status = Some((true, "Reloaded from the files.".into()));
                }
                if ui
                    .button("Open CSV")
                    .on_hover_text("Open the liability rules as a CSV file in your editor. Save it, then Reload")
                    .clicked()
                {
                    cmds.push(AppCommand::OpenCsv(seqforge_session::config_csv::ConfigCsv::LiabilityRules));
                }
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rule(id: &str) -> LiabilityRuleInfo {
        LiabilityRuleInfo {
            id: id.into(),
            class: "C".into(),
            motif: "NG".into(),
            cdr: "high".into(),
            framework: "low".into(),
            constant: "none".into(),
            note: String::new(),
        }
    }

    #[test]
    fn apply_sends_only_the_differences() {
        let mut d = LiabilityDialog::new(&LiabilitySettings::default());
        d.base_rules = vec![rule("a"), rule("b")];
        d.rules = vec![rule("a"), rule("b")];
        d.needs_init = false;
        d.draft.min_severity = "high".into();
        d.draft.disabled = "b".into();
        d.rules.retain(|r| r.id != "a");
        d.rules.push(rule("c"));
        d.rules[0].cdr = "low".into();
        let mut sent = Vec::new();
        let mut run = |req: ViewerRequest| {
            sent.push(format!("{req:?}"));
            Ok(ViewerResponse::LiabilityRules { rules: vec![rule("b")], user_table: true })
        };
        let mut cmds = Vec::new();
        assert!(d.apply(&mut run, &mut cmds));
        let joined = sent.join("\n");
        assert!(joined.contains("protein.liabilities.min_severity") && joined.contains("high"));
        assert!(joined.contains("protein.liabilities.disabled"));
        assert!(!joined.contains("cdr_net_charge"), "{joined}");
        assert!(joined.contains("LiabilityRuleRemove { id: \"a\" }"));
        assert!(joined.contains("LiabilityRuleSet { id: \"b\"") && joined.contains("LiabilityRuleSet { id: \"c\""));
        assert_eq!(cmds.len(), 1);
    }

    #[test]
    fn renaming_a_rule_replaces_it() {
        let mut d = LiabilityDialog::new(&LiabilitySettings::default());
        d.base_rules = vec![rule("a")];
        d.rules = vec![rule("z")];
        d.needs_init = false;
        let mut sent = Vec::new();
        let mut run = |req: ViewerRequest| {
            sent.push(format!("{req:?}"));
            Ok(ViewerResponse::LiabilityRules { rules: vec![rule("z")], user_table: true })
        };
        let mut cmds = Vec::new();
        assert!(d.apply(&mut run, &mut cmds));
        let joined = sent.join("
");
        assert!(joined.contains("LiabilityRuleRemove { id: \"a\" }") && joined.contains("LiabilityRuleSet { id: \"z\""), "{joined}");
    }

    #[test]
    fn a_duplicate_or_bad_new_rule_is_refused() {
        let mut d = LiabilityDialog::new(&LiabilitySettings::default());
        d.rules = vec![rule("a")];
        d.new_id = "a".into();
        d.new_class = "C".into();
        d.new_motif = "NG".into();
        assert!(d.new_rule_problem().unwrap().contains("already"));
        d.new_id = "z".into();
        assert!(d.new_rule_problem().is_none());
        d.new_motif = "N[".into();
        assert!(d.new_rule_problem().is_some());
        d.rules.push(rule("a"));
        assert!(d.problem().unwrap().contains("Two rules"));
    }
}
