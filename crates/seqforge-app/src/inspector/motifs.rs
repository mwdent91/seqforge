//! The **Motifs** tab of the inspector, for protein documents: the motifs of the motif table
//! (N-glycosylation sequons, protease sites, affinity tags …) found in the protein, grouped by
//! class. Clicking a row selects its residues in the sequence; *Annotate as feature* on the
//! selected row adds that hit as a feature (nothing is added otherwise).
//!
//! The hits come from `seqforge_session::motifs::scan`, the same function the `motifs` verb runs;
//! the tab only lays them out. Selecting is the `select` verb's selection, annotating is
//! `add-feature`. Which motifs are looked for is the Motif Settings dialog's (`motif-rules`).

use egui::{RichText, Ui};
use seqforge_core::{MotifInfo, Target, ViewId, ViewerRequest};
use seqforge_session::Workspace;
use seqforge_session::settings::MotifSettings;

use super::InspectorState;
use crate::command::{AppCommand, PendingCommand};

/// What a scan was for, so it is redone only when one of these changes.
#[derive(Debug, Clone, PartialEq)]
pub(in crate::inspector) struct MotifKey {
    view: ViewId,
    version: u64,
    disabled: String,
    /// The user's motif table and when it last changed.
    rules: Option<(std::path::PathBuf, Option<std::time::SystemTime>)>,
}

/// The hits as the tab-separated table `motifs --out` writes.
fn table(hits: &[&MotifInfo]) -> String {
    let rows: Vec<MotifInfo> = hits.iter().map(|h| (*h).clone()).collect();
    seqforge_session::motifs::tsv(&rows)
}

impl InspectorState {
    /// Hand the pane the motif options of the live settings.
    pub fn set_motif_settings(&mut self, s: &MotifSettings) {
        if self.motif_settings != *s {
            self.motif_settings = s.clone();
        }
    }

    /// Rescan if the protein or the options changed. Scanning for motifs is quick, so it is done
    /// here rather than on a thread.
    pub(super) fn refresh_motifs(&mut self, workspace: &mut Workspace, view: ViewId, version: u64) {
        let rules = seqforge_session::motifs::effective_rules_path(workspace).map(|p| {
            let stamp = std::fs::metadata(&p).and_then(|m| m.modified()).ok();
            (p, stamp)
        });
        let key = MotifKey { view, version, disabled: self.motif_settings.disabled.clone(), rules };
        if self.motifs.as_ref().is_some_and(|(k, _)| *k == key) {
            return;
        }
        let args = seqforge_session::motifs::Args {
            disable: (!key.disabled.trim().is_empty()).then(|| key.disabled.clone()),
            // The file is the whole table; the scan gets its text.
            rules_csv: if key.rules.is_some() { seqforge_session::motifs::effective_rules_csv(workspace).ok().flatten() } else { None },
            ..Default::default()
        };
        let text = workspace.with_active_buffer(|_v, buf, _ann| buf.text.clone()).unwrap_or_default();
        let result = seqforge_session::motifs::scan(&text, &args).map_err(|e| e.to_string());
        self.motifs = Some((key, result));
        self.motif_selected = None;
    }

    /// How many motifs the tab has (for its label).
    pub(super) fn motif_count(&self) -> usize {
        self.motifs.as_ref().and_then(|(_, r)| r.as_ref().ok()).map_or(0, Vec::len)
    }

    /// Draw the Motifs tab.
    pub(super) fn show_motifs(&mut self, ui: &mut Ui, pending: &mut Vec<PendingCommand>) {
        let Some((_, result)) = &self.motifs else {
            ui.weak("Nothing to scan.");
            return;
        };
        let hits = match result {
            Ok(h) => h.clone(),
            Err(e) => {
                ui.add_space(6.0);
                ui.colored_label(ui.visuals().error_fg_color, e);
                return;
            }
        };
        // The classes present, for the filter.
        let mut classes: Vec<&str> = hits.iter().map(|h| h.class.as_str()).collect();
        classes.sort_unstable();
        classes.dedup();
        if self.motif_class.as_deref().is_some_and(|c| !classes.contains(&c)) {
            self.motif_class = None;
        }

        ui.horizontal_wrapped(|ui| {
            ui.add_space(6.0);
            if ui
                .small_button("Settings\u{2026}")
                .on_hover_text("Which motifs are looked for: switch them on and off, add your own, edit the table")
                .clicked()
            {
                pending.push((AppCommand::OpenMotifSettings, None));
            }
            let current = self.motif_class.clone().unwrap_or_else(|| "All classes".to_string());
            egui::ComboBox::from_id_salt("motif_class")
                .selected_text(current)
                .show_ui(ui, |ui| {
                    if ui.selectable_label(self.motif_class.is_none(), "All classes").clicked() {
                        self.motif_class = None;
                    }
                    for c in &classes {
                        if ui.selectable_label(self.motif_class.as_deref() == Some(c), *c).clicked() {
                            self.motif_class = Some((*c).to_string());
                        }
                    }
                })
                .response
                .on_hover_text("Show only one kind of motif");
        });
        let shown: Vec<&MotifInfo> =
            hits.iter().filter(|h| self.motif_class.as_deref().is_none_or(|c| h.class == c)).collect();
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            ui.label(format!("{} motif{}", shown.len(), if shown.len() == 1 { "" } else { "s" }));
            if ui
                .small_button("Copy table")
                .on_hover_text("Copy the motifs shown as a tab-separated table (the motifs verb with --out writes the same)")
                .clicked()
            {
                ui.ctx().copy_text(table(&shown));
            }
        });
        ui.separator();
        if shown.is_empty() {
            ui.add_space(6.0);
            ui.vertical_centered(|ui| ui.weak(if hits.is_empty() { "No motifs found." } else { "None match the filter." }));
            return;
        }
        egui::ScrollArea::vertical().id_salt("inspector_motifs").auto_shrink([false, false]).show(ui, |ui| {
            let mut shown_classes: Vec<&str> = shown.iter().map(|h| h.class.as_str()).collect();
            shown_classes.sort_unstable();
            shown_classes.dedup();
            for class in shown_classes {
                let group: Vec<&&MotifInfo> = shown.iter().filter(|h| h.class == class).collect();
                ui.add_space(4.0);
                ui.label(RichText::new(format!("{class} ({})", group.len())).strong());
                for h in group {
                    let key = (h.start, h.end, h.rule.clone());
                    let is_sel = self.motif_selected.as_ref() == Some(&key);
                    let line = format!("{}   {}   \u{b7}  {}", h.label, h.residues, h.rule);
                    let resp = ui.selectable_label(is_sel, RichText::new(line).monospace()).on_hover_text(&h.note);
                    if resp.clicked() {
                        self.motif_selected = Some(key);
                        // Select the residues; scroll when they are out of view.
                        pending.push((
                            AppCommand::MoveCaret(seqforge_core::Selection { anchor: h.start, focus: h.end, wrap: false }),
                            None,
                        ));
                    }
                    if is_sel {
                        ui.indent(("motif_detail", h.start, &h.rule), |ui| {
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
                                        note: None,
                                        target: Target::active(),
                                    }),
                                    None,
                                ));
                            }
                        });
                    }
                }
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_copied_table_is_the_verbs_table() {
        let h = MotifInfo {
            start: 3,
            end: 6,
            rule: "glyc-NXST".into(),
            class: "N-glycosylation".into(),
            label: "N4".into(),
            residues: "NGT".into(),
            note: "n".into(),
        };
        let t = table(&[&h]);
        assert!(t.starts_with("label\tstart\tend"));
        assert!(t.contains("N4\t4\t6\tNGT\tN-glycosylation"));
    }
}
