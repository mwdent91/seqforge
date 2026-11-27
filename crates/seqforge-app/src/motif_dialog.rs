//! The Motif Settings dialog (Tools → Motif settings…, or *Settings…* in the Motifs tab).
//!
//! What the Motifs tab looks for: the **rules table** (which motifs are on, and each one's class,
//! pattern and note; motifs can be added and removed). A motif is a short residue pattern worth
//! knowing in any protein: an N-glycosylation sequon, a protease site, an affinity tag.
//!
//! The dialog edits a **draft**; nothing is written until **Apply** / **OK**, which sends the
//! differences as the verbs the command line has (`config-set protein.motifs.disabled`,
//! `motif-rule-set`, `motif-rule-remove`) and then asks the app to reload its config. **Cancel**
//! discards the draft.

use egui::Ui;
use egui_extras::{Column, TableBuilder};
use seqforge_core::{MotifRuleInfo, ViewerRequest, ViewerResponse};
use seqforge_session::settings::MotifSettings;

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

pub struct MotifDialog {
    /// The settings and rules as last saved.
    base: MotifSettings,
    base_rules: Vec<MotifRuleInfo>,
    /// The draft being edited.
    draft: MotifSettings,
    rules: Vec<MotifRuleInfo>,
    new_id: String,
    new_class: String,
    new_motif: String,
    needs_init: bool,
    /// Last outcome: `(ok, message)`.
    status: Option<(bool, String)>,
}

fn config_set(value: impl ToString) -> ViewerRequest {
    ViewerRequest::ConfigSet { key: "protein.motifs.disabled".to_string(), value: value.to_string(), theme: None }
}

/// The ids of a comma-separated list.
fn ids(list: &str) -> Vec<String> {
    list.split(',').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect()
}

impl MotifDialog {
    pub fn new(current: &MotifSettings) -> Self {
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
        match run(ViewerRequest::MotifRules) {
            Ok(ViewerResponse::MotifRules { rules, .. }) => {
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
                return Some("A motif has no id.".into());
            }
            if self.rules[..i].iter().any(|o| o.id == r.id) {
                return Some(format!("Two motifs are named {:?}.", r.id));
            }
            if let Err(e) = seqforge_bio::MotifRule::new(&r.id, &r.class, &r.motif, &r.note) {
                return Some(e);
            }
        }
        None
    }

    /// Why the typed new motif cannot be added, if it cannot (empty = just not filled in).
    fn new_rule_problem(&self) -> Option<String> {
        let (id, class, motif) = (self.new_id.trim(), self.new_class.trim(), self.new_motif.trim());
        if id.is_empty() || class.is_empty() || motif.is_empty() {
            return Some(String::new());
        }
        if self.rules.iter().any(|r| r.id == id) {
            return Some(format!("{id:?} already exists."));
        }
        seqforge_bio::MotifRule::new(id, class, motif, "").err()
    }

    /// Send the draft's differences as verbs, then re-read the table.
    fn apply(&mut self, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(p) = self.problem() {
            self.status = Some((false, p));
            return false;
        }
        // A switched-off motif that was removed or renamed is not switched off any more.
        let kept: Vec<String> =
            ids(&self.draft.disabled).into_iter().filter(|id| self.rules.iter().any(|r| &r.id == id)).collect();
        self.draft.disabled = kept.join(",");
        let mut errors = Vec::new();
        let mut set = |req: ViewerRequest| {
            if let Err(e) = run(req) {
                errors.push(e);
            }
        };
        if self.draft.disabled != self.base.disabled {
            set(config_set(&self.draft.disabled));
        }
        for old in &self.base_rules {
            if !self.rules.iter().any(|r| r.id == old.id) {
                set(ViewerRequest::MotifRuleRemove { id: old.id.clone() });
            }
        }
        for r in &self.rules {
            if self.base_rules.iter().any(|o| o == r) {
                continue;
            }
            set(ViewerRequest::MotifRuleSet {
                id: r.id.clone(),
                class: Some(r.class.clone()),
                motif: Some(r.motif.clone()),
                note: Some(r.note.clone()),
            });
        }
        self.load(run);
        self.base = self.draft.clone();
        cmds.push(AppCommand::ReloadConfig);
        if errors.is_empty() {
            self.status = Some((true, "Motif settings saved.".into()));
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
        crate::modal::fixed(ctx, "Motif Settings", egui::vec2(820.0, 520.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.strong("Motifs");
                ui.weak(
                    "A motif is a residue pattern looked for in any protein: X is any residue, [ST] one of, [^P] none of, \
                     ^ the start and $ the end. Untick a motif to leave it out.",
                );
                let body_h = (ui.available_height() - 80.0).max(120.0);
                self.table(ui, body_h);
                ui.add_space(6.0);
                self.add_row(ui);
                ui.separator();
                self.footer(ui, run, cmds, &mut close);
            });
        if !open || close {
            // Closing: make sure the table still has every built-in motif (a deleted one is written back).
            let _ = run(ViewerRequest::MotifRules);
        }
        open && !close
    }

    fn table(&mut self, ui: &mut Ui, height: f32) {
        let mut remove: Option<usize> = None;
        let mut off = ids(&self.draft.disabled);
        let rules = &mut self.rules;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(22.0))
            .column(Column::exact(120.0))
            .column(Column::exact(120.0))
            .column(Column::exact(140.0))
            .column(Column::remainder().at_least(160.0))
            .column(Column::exact(64.0))
            .header(20.0, |mut h| {
                for t in ["", "Motif", "Class", "Pattern", "Note", ""] {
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
                        if ui.checkbox(&mut on, "").on_hover_text("Look for this motif").changed() {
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
                            .on_hover_text("The motif's name. Editing it replaces the motif");
                        if edit.changed() && off.contains(&before) {
                            // A switched-off motif stays off under its new name.
                            off.retain(|x| x != &before);
                            off.push(r.id.clone());
                        }
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.class).desired_width(110.0))
                            .on_hover_text("The kind of motif; the Motifs tab groups by it");
                    });
                    row.col(|ui| {
                        let bad = seqforge_bio::MotifRule::new(&r.id, &r.class, &r.motif, "").is_err();
                        let mut edit = egui::TextEdit::singleline(&mut r.motif)
                            .font(egui::TextStyle::Monospace)
                            .desired_width(130.0);
                        if bad {
                            edit = edit.text_color(ui.visuals().error_fg_color);
                        }
                        ui.add(edit).on_hover_text("Residues, X (any), [ST] (one of), [^P] (none of), ^ start, $ end");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.note).desired_width(f32::INFINITY))
                            .on_hover_text("What the motif is, shown when its row is selected");
                    });
                    row.col(|ui| {
                        if ui
                            .add(egui::Button::new("Remove").small())
                            .on_hover_text("Delete this motif from the table")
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
            ui.label("New motif");
            ui.add(egui::TextEdit::singleline(&mut self.new_id).hint_text("id, e.g. my-motif").desired_width(120.0));
            ui.add(egui::TextEdit::singleline(&mut self.new_class).hint_text("class").desired_width(110.0));
            ui.add(egui::TextEdit::singleline(&mut self.new_motif).hint_text("pattern, e.g. N[^P][ST]").desired_width(150.0))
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
                self.rules.push(MotifRuleInfo {
                    id: self.new_id.trim().to_string(),
                    class: self.new_class.trim().to_string(),
                    motif: self.new_motif.trim().to_string(),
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
                    .on_hover_text("Open the motif rules as a CSV file in your editor. Save it, then Reload")
                    .clicked()
                {
                    cmds.push(AppCommand::OpenCsv(seqforge_session::config_csv::ConfigCsv::MotifRules));
                }
            });
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rule(id: &str) -> MotifRuleInfo {
        MotifRuleInfo { id: id.into(), class: "C".into(), motif: "NG".into(), note: String::new() }
    }

    fn dialog(base: &[&str], rules: &[&str]) -> MotifDialog {
        let mut d = MotifDialog::new(&MotifSettings::default());
        d.base_rules = base.iter().map(|i| rule(i)).collect();
        d.rules = rules.iter().map(|i| rule(i)).collect();
        d.needs_init = false;
        d
    }

    #[test]
    fn apply_sends_only_the_differences() {
        let mut d = dialog(&["a", "b"], &["a", "b"]);
        d.draft.disabled = "b,a".into();
        d.rules.retain(|r| r.id != "a");
        d.rules.push(rule("c"));
        d.rules[0].class = "Other".into();
        let mut sent = Vec::new();
        let mut run = |req: ViewerRequest| {
            sent.push(format!("{req:?}"));
            Ok(ViewerResponse::MotifRules { rules: vec![rule("b")], user_table: true })
        };
        let mut cmds = Vec::new();
        assert!(d.apply(&mut run, &mut cmds));
        let joined = sent.join("\n");
        // `a` was removed, so it is no longer among the switched-off motifs
        assert!(joined.contains("protein.motifs.disabled") && joined.contains("value: \"b\""), "{joined}");
        assert!(joined.contains("MotifRuleRemove { id: \"a\" }"));
        assert!(joined.contains("MotifRuleSet { id: \"b\"") && joined.contains("MotifRuleSet { id: \"c\""));
        assert_eq!(cmds.len(), 1);
    }

    #[test]
    fn a_duplicate_or_bad_motif_is_refused() {
        let mut d = dialog(&[], &["a"]);
        d.new_id = "a".into();
        d.new_class = "C".into();
        d.new_motif = "NG".into();
        assert!(d.new_rule_problem().unwrap().contains("already"));
        d.new_id = "z".into();
        assert!(d.new_rule_problem().is_none());
        d.new_motif = "N[".into();
        assert!(d.new_rule_problem().is_some());
        d.rules.push(rule("a"));
        assert!(d.problem().unwrap().contains("Two motifs"));
        d.rules.pop();
        d.rules[0].motif = "[".into();
        assert!(d.problem().is_some());
    }
}
