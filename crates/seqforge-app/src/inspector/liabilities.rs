//! The **Liabilities** section of the Antibody Properties tab of the inspector, for an antibody: the
//! sequence liabilities (deamidation, isomerization, oxidation …),
//! grouped by severity. Clicking a row selects its residues in the sequence;
//! *Annotate as feature* on the selected row adds that hit as a feature (nothing is added
//! otherwise).
//!
//! The hits come from `seqforge_session::liabilities::scan`, the same function the
//! `liabilities` verb runs; the tab only lays them out. Selecting is the `select` verb's
//! selection, annotating is `add-feature`.

use egui::{Color32, RichText, Ui};
use seqforge_core::{LiabilityInfo, Target, ViewId, ViewerRequest};
use seqforge_session::settings::LiabilitySettings;
use seqforge_session::Workspace;

use super::InspectorState;
use crate::command::{AppCommand, PendingCommand};
use crate::config::Theme;

/// What a scan was for, so it is redone only when one of these changes.
#[derive(Debug, Clone, PartialEq)]
pub(in crate::inspector) struct LiabKey {
    view: ViewId,
    version: u64,
    settings: LiabilitySettings,
    /// The numbering scheme on view (IMGT when none is), which gives regions and numbers.
    scheme: &'static str,
    /// The reference constant regions in force when it was asked for.
    refs: u64,
    /// The user's rules table and when it last changed.
    rules: Option<(std::path::PathBuf, Option<std::time::SystemTime>)>,
}

/// The severities, most serious first, with the word the verb uses.
const SEVERITIES: [&str; 4] = ["high", "medium", "low", "info"];

/// The severity's rank for the tab's filter: `info` 0 … `high` 3.
fn rank(severity: &str) -> usize {
    SEVERITIES.len() - 1 - SEVERITIES.iter().position(|s| *s == severity).unwrap_or(3)
}

/// The hits as the tab-separated table `liabilities --out` writes.
fn table(hits: &[&LiabilityInfo]) -> String {
    let rows: Vec<LiabilityInfo> = hits.iter().map(|h| (*h).clone()).collect();
    seqforge_session::liabilities::tsv(&rows)
}

impl InspectorState {
    /// Hand the pane the liability options of the live settings.
    pub fn set_liability_settings(&mut self, s: &LiabilitySettings) {
        if self.liab_settings != *s {
            self.liab_settings = s.clone();
        }
    }

    /// Rescan if the protein or the options changed.
    pub(super) fn refresh_liabilities(
        &mut self,
        workspace: &mut Workspace,
        view: ViewId,
        version: u64,
        scheme: &'static str,
    ) {
        let _ = seqforge_session::constant_refs::sync(workspace);
        let rules = seqforge_session::liabilities::effective_rules_path(workspace).map(|p| {
            let stamp = std::fs::metadata(&p).and_then(|m| m.modified()).ok();
            (p, stamp)
        });
        let key = LiabKey { view, version, settings: self.liab_settings.clone(), scheme, refs: seqforge_bio::constant_references_id(), rules };
        let s = &key.settings;
        let args = seqforge_session::liabilities::Args {
            scheme: Some(key.scheme.to_string()),
            min_severity: Some(s.min_severity.clone()),
            cdr_charge: Some(s.cdr_net_charge),
            cdr_hydrophobic: Some(s.cdr_hydrophobic),
            disable: (!s.disabled.trim().is_empty()).then(|| s.disabled.clone()),
            // The file is the whole table; the scan gets its text.
            rules_csv: if key.rules.is_some() { seqforge_session::liabilities::effective_rules_csv(workspace).ok().flatten() } else { None },
            ..Default::default()
        };
        self.liab_want = Some(key.clone());
        // The scan (with its numbering) runs on a thread; the last answer stays up meanwhile.
        self.liab.update(key, || {
            let text = workspace.with_active_buffer(|_v, buf, _ann| buf.text.clone()).unwrap_or_default();
            Box::new(move || {
                seqforge_session::liabilities::scan(&text, &args).map_err(|e| e.to_string())
            })
        });
        if self.liab.generation() != self.liab_gen {
            self.liab_gen = self.liab.generation();
            self.liab_selected = None;
        }
    }

    /// How many hits the tab has (for its label).
    pub(super) fn liability_count(&self) -> usize {
        self.liab.current().and_then(|r| r.as_ref().ok()).map_or(0, |(_, h)| h.len())
    }

    /// Draw the **Liabilities** section of the Antibody Properties tab.
    pub(super) fn liabilities_section(&mut self, ui: &mut Ui, pending: &mut Vec<PendingCommand>, theme: &Theme) {
        let Some(result) = self.liab.current() else {
            ui.weak(if self.liab.busy() { "Scanning\u{2026}" } else { "Nothing to scan." });
            return;
        };
        // The answer is for an earlier version of the sequence while a new one is on its way.
        let stale = self.liab_want.as_ref().is_some_and(|k| !self.liab.is_fresh(k));
        let (scheme, hits) = match result {
            Ok((s, h)) => (s.clone(), h.clone()),
            Err(e) => {
                ui.add_space(6.0);
                ui.colored_label(ui.visuals().error_fg_color, e);
                return;
            }
        };
        let colour = |severity: &str| -> Color32 {
            match severity {
                "high" => theme.ui.liability_high.0,
                "medium" => theme.ui.liability_medium.0,
                "low" => theme.ui.liability_low.0,
                _ => theme.ui.liability_info.0,
            }
        };

        // The classes present, for the filter.
        let mut classes: Vec<&str> = hits.iter().map(|h| h.class.as_str()).collect();
        classes.sort_unstable();
        classes.dedup();
        if self.liab_class.as_deref().is_some_and(|c| !classes.contains(&c)) {
            self.liab_class = None;
        }

        ui.horizontal_wrapped(|ui| {
            ui.add_space(6.0);
            if ui
                .small_button("Settings\u{2026}")
                .on_hover_text("What is looked for: the numbering, the least serious hit shown, the CDR checks and the rules")
                .clicked()
            {
                pending.push((AppCommand::OpenLiabilitySettings, None));
            }
            let current = self.liab_class.clone().unwrap_or_else(|| "All classes".to_string());
            egui::ComboBox::from_id_salt("liability_class")
                .selected_text(current)
                .show_ui(ui, |ui| {
                    if ui.selectable_label(self.liab_class.is_none(), "All classes").clicked() {
                        self.liab_class = None;
                    }
                    for c in &classes {
                        if ui.selectable_label(self.liab_class.as_deref() == Some(c), *c).clicked() {
                            self.liab_class = Some((*c).to_string());
                        }
                    }
                })
                .response
                .on_hover_text("Show only one kind of liability");
            let min = SEVERITIES[SEVERITIES.len() - 1 - self.liab_min];
            egui::ComboBox::from_id_salt("liability_min")
                .selected_text(format!("{min} and above"))
                .show_ui(ui, |ui| {
                    for (i, s) in SEVERITIES.iter().enumerate() {
                        let rank = SEVERITIES.len() - 1 - i;
                        if ui.selectable_label(self.liab_min == rank, format!("{s} and above")).clicked() {
                            self.liab_min = rank;
                        }
                    }
                })
                .response
                .on_hover_text("Show only liabilities at least this serious");
        });

        let shown: Vec<&LiabilityInfo> = hits
            .iter()
            .filter(|h| self.liab_class.as_deref().is_none_or(|c| h.class == c))
            .filter(|h| rank(&h.severity) >= self.liab_min)
            .collect();

        ui.horizontal_wrapped(|ui| {
            ui.add_space(6.0);
            for s in SEVERITIES {
                let n = shown.iter().filter(|h| h.severity == s).count();
                ui.label(RichText::new(format!("{n} {s}")).color(colour(s)))
                    .on_hover_text(format!("Liabilities of {s} severity"));
            }
            if ui
                .small_button("Copy table")
                .on_hover_text("Copy the liabilities shown as a tab-separated table (the liabilities verb with --out writes the same)")
                .clicked()
            {
                ui.ctx().copy_text(table(&shown));
            }
        });
        if scheme != "none" {
            ui.horizontal(|ui| {
                ui.add_space(6.0);
                ui.weak(format!("Regions and numbers: {scheme}"));
            });
        }
        ui.separator();

        if shown.is_empty() {
            ui.add_space(6.0);
            ui.vertical_centered(|ui| ui.weak(if hits.is_empty() { "No liabilities found." } else { "None match the filters." }));
            return;
        }

        if stale {
            ui.weak("Updating\u{2026}");
            // Its rows point at the previous version, so they are not clickable until it lands.
            ui.disable();
        }
        for severity in SEVERITIES {
            let group: Vec<&&LiabilityInfo> = shown.iter().filter(|h| h.severity == severity).collect();
            if group.is_empty() {
                continue;
            }
            ui.add_space(4.0);
            ui.label(RichText::new(format!("{} ({})", severity.to_uppercase(), group.len())).strong().color(colour(severity)));
            for h in group {
                let key = (h.start, h.end, h.rule.clone());
                let is_sel = self.liab_selected.as_ref() == Some(&key);
                let line = format!(
                    "{}   {}{}",
                    h.label,
                    h.class,
                    if h.region.is_empty() { String::new() } else { format!("  \u{b7}  {}", h.region) }
                );
                let resp = ui
                    .selectable_label(is_sel, RichText::new(line).color(colour(severity)))
                    .on_hover_text(&h.note);
                if resp.clicked() {
                    self.liab_selected = Some(key);
                    // Select the residues; scroll when they are out of view.
                    pending.push((
                        AppCommand::MoveCaret(seqforge_core::Selection {
                            anchor: h.start,
                            focus: h.end,
                            wrap: false,
                        }),
                        None,
                    ));
                }
                if is_sel {
                    ui.indent(("liability_detail", h.start, &h.rule), |ui| {
                        ui.label(RichText::new(&h.residues).monospace());
                        if h.expected {
                            ui.weak("The conserved Fc glycan: expected, not a liability.");
                        }
                        ui.label(&h.note);
                        if ui
                            .button("Annotate as feature")
                            .on_hover_text("Add this hit to the document as a feature (the add-feature verb)")
                            .clicked()
                        {
                            pending.push((
                                AppCommand::Viewer(ViewerRequest::AddFeature {
                                    start: h.start,
                                    end: h.end,
                                    kind: "misc_feature".to_string(),
                                    label: format!("{}: {}", h.class, h.label),
                                    strand: ".".to_string(),
                                    color: None,
                                    note: Some(h.note.clone()),
                                    target: Target::active(),
                                }),
                                None,
                            ));
                        }
                    });
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit(label: &str, severity: &str, class: &str) -> LiabilityInfo {
        LiabilityInfo {
            start: 0,
            end: 2,
            rule: "r".into(),
            class: class.into(),
            severity: severity.into(),
            region: "CDR1".into(),
            label: label.into(),
            residues: "NG".into(),
            note: "n".into(),
            expected: false,
        }
    }

    #[test]
    fn severities_rank_from_info_to_high() {
        assert!(rank("high") > rank("medium") && rank("medium") > rank("low") && rank("low") > rank("info"));
        assert_eq!(rank("high"), 3);
        assert_eq!(rank("info"), 0);
    }

    #[test]
    fn the_copied_table_is_the_verbs_table() {
        let a = hit("N54", "high", "Deamidation");
        let t = table(&[&a]);
        assert!(t.starts_with("label\tstart\tend"));
        assert!(t.contains("N54\t1\t2\tNG\tDeamidation"));
    }
}
