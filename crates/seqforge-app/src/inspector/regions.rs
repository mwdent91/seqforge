//! The **Regions** section of the Antibody Properties tab: the antibody regions found in the
//! protein (Protein A and FcRn binding sites, Fc-gamma receptor contacts, ...), each with whether its
//! residues are as expected. A region is defined by position in a numbering scheme and/or by
//! sequence (`antibody-region-rules`, Tools → Antibody region settings).
//!
//! The list comes from `seqforge_session::antibody_regions::scan`, the engine the `antibody-regions`
//! verb runs. Clicking a row selects the region's residues the ordinary way (as liability and
//! mutation rows do), so the selection colour and the usual deselecting apply.

use egui::{Color32, RichText, Ui};
use seqforge_core::RegionInfo;
use seqforge_session::Workspace;

use super::InspectorState;
use crate::command::{AppCommand, PendingCommand};
use crate::config::Theme;

/// What a scan was for, so it is redone only when one of these changes.
#[derive(Debug, Clone, PartialEq)]
pub(in crate::inspector) struct RegionKey {
    view: seqforge_core::ViewId,
    version: u64,
    /// When the regions table's file last changed.
    table: Option<std::time::SystemTime>,
    /// The reference constant regions in force when it was asked for.
    refs: u64,
}

/// The table the verb's `--out` writes, for the rows shown.
fn table(rows: &[RegionInfo]) -> String {
    seqforge_session::antibody_regions::tsv(rows)
}

/// The first and last residue of a region as `I253–Y436`, or one residue.
fn span_label(r: &RegionInfo) -> String {
    match (r.residues.first(), r.residues.last()) {
        (Some(a), Some(b)) if a != b => format!("{a}\u{2013}{b}"),
        (Some(a), _) => a.clone(),
        _ => String::new(),
    }
}

impl InspectorState {
    /// Rescan when the protein or the regions table changed. The numbering runs on a thread; the
    /// last answer stays up meanwhile.
    pub(super) fn refresh_regions(&mut self, workspace: &mut Workspace, view: seqforge_core::ViewId, version: u64) {
        let _ = seqforge_session::constant_refs::sync(workspace);
        let key = RegionKey {
            view,
            version,
            table: seqforge_session::antibody_regions::effective_rules_path(workspace)
                .and_then(|p| std::fs::metadata(p).and_then(|m| m.modified()).ok()),
            refs: seqforge_bio::constant_references_id(),
        };
        self.region_want = Some(key.clone());
        self.regions.update(key, || {
            let text = workspace.with_active_buffer(|_v, buf, _ann| buf.text.clone()).unwrap_or_default();
            let args = seqforge_session::antibody_regions::Args {
                rules_csv: seqforge_session::antibody_regions::effective_rules_csv(workspace).ok().flatten(),
                ..Default::default()
            };
            Box::new(move || {
                seqforge_session::antibody_regions::scan(seqforge_bio::Germlines::builtin(), &text, &args).map_err(|e| e.to_string())
            })
        });
        // The row is marked only while its residues are still the selection: clicking empty
        // space, or selecting anything else, unmarks it (the ordinary selection logic).
        if let Some((_, _, a, b)) = self.region_selected.clone() {
            let still = workspace
                .view(view)
                .and_then(|v| v.selection.text_range())
                .is_some_and(|s| s.ordered() == (a, b));
            if !still {
                self.region_selected = None;
            }
        }
        if self.regions.generation() != self.region_gen {
            self.region_gen = self.regions.generation();
            self.region_selected = None;
        }
    }

    /// How many regions were found (for the section's label).
    pub(super) fn region_count(&self) -> usize {
        self.regions.current().and_then(|r| r.as_ref().ok()).map_or(0, Vec::len)
    }

    /// The **Regions** section: a Settings button, a Copy button and one row per region found.
    pub(super) fn regions_section(&mut self, ui: &mut Ui, pending: &mut Vec<PendingCommand>, theme: &Theme) {
        let stale = self.region_want.as_ref().is_some_and(|k| !self.regions.is_fresh(k));
        let regions = match self.regions.current() {
            Some(Ok(r)) => r.clone(),
            Some(Err(e)) => {
                ui.colored_label(ui.visuals().error_fg_color, e);
                return;
            }
            None => {
                ui.weak(if self.regions.busy() { "Finding the regions\u{2026}" } else { "Nothing to find." });
                return;
            }
        };
        ui.horizontal_wrapped(|ui| {
            if ui
                .small_button("Settings\u{2026}")
                .on_hover_text("The antibody regions table: add, edit and remove regions (positions and/or sequence)")
                .clicked()
            {
                pending.push((AppCommand::OpenRegionSettings, None));
            }
            if ui
                .small_button("Copy table")
                .on_hover_text("Copy the regions as a tab-separated table (the antibody-regions verb with --out writes the same)")
                .clicked()
            {
                ui.ctx().copy_text(table(&regions));
            }
            if stale {
                ui.weak("Updating\u{2026}");
            }
        });
        if regions.is_empty() {
            ui.add_space(4.0);
            ui.weak("No antibody region of the table was found in this protein.");
            return;
        }
        ui.scope(|ui| {
            if stale {
                // Its rows point at the previous version, so they are not clickable until it lands.
                ui.disable();
            }
            let mut class = "";
            for r in &regions {
                if r.class != class {
                    class = &r.class;
                    ui.add_space(4.0);
                    ui.label(RichText::new(class).strong());
                }
                let is_sel = self.region_selected.as_ref().is_some_and(|(rule, start, ..)| *rule == r.rule && *start == r.start);
                let runs = runs_of(r);
                let (mark, color) = match r.status.as_str() {
                    "intact" => ("", None),
                    "partial" => ("  \u{b7}  partial", Some(ui.visuals().weak_text_color())),
                    _ => ("  \u{b7}  differs", Some(warn(theme, ui))),
                };
                let line = format!("{}   {}{mark}", r.rule, span_label(r));
                let mut text = RichText::new(line).monospace();
                if let Some(c) = color {
                    text = text.color(c);
                }
                let resp = ui.selectable_label(is_sel, text).on_hover_text(if r.note.is_empty() { &r.class } else { &r.note });
                if resp.clicked()
                    && let Some(run) = runs.first()
                {
                    // Selects its first stretch of residues like any other selection (the
                    // selection colour in Settings); clicking empty space in the sequence clears it.
                    self.select_run(pending, r, run.0, run.1);
                }
                if is_sel {
                    ui.indent(("region_detail", r.start, &r.rule), |ui| {
                        ui.label(format!("{} {} \u{b7} {} residues", r.chain, r.reference, r.indices.len()));
                        if runs.len() > 1 {
                            // A region in several pieces: one line each, each its own selection.
                            for run in &runs {
                                let cur = self.region_selected.as_ref().is_some_and(|s| (s.2, s.3) == (run.0, run.1));
                                let label = run_label(r, run.2, run.3);
                                if ui.selectable_label(cur, RichText::new(label).monospace()).clicked() {
                                    self.select_run(pending, r, run.0, run.1);
                                }
                            }
                        } else {
                            ui.label(RichText::new(r.residues.join(" ")).monospace());
                        }
                        for d in &r.differences {
                            ui.colored_label(warn(theme, ui), d);
                        }
                        if !r.missing.is_empty() {
                            ui.weak(format!("Not in this protein: {}", r.missing.join(", ")));
                        }
                    });
                }
            }
        });
    }
}

/// The stretches of consecutive residues of a region, each as `(first index, end index
/// (exclusive), position of its first residue in `residues`, and of its last + 1)`.
fn runs_of(r: &RegionInfo) -> Vec<(usize, usize, usize, usize)> {
    let mut out: Vec<(usize, usize, usize, usize)> = Vec::new();
    for (k, &i) in r.indices.iter().enumerate() {
        match out.last_mut() {
            Some(run) if run.1 == i => {
                run.1 = i + 1;
                run.3 = k + 1;
            }
            _ => out.push((i, i + 1, k, k + 1)),
        }
    }
    out
}

/// A stretch as `I253–S254` (or one residue), from the region's residue labels.
fn run_label(r: &RegionInfo, from: usize, to: usize) -> String {
    match (r.residues.get(from), r.residues.get(to.saturating_sub(1))) {
        (Some(a), Some(b)) if a != b => format!("{a}\u{2013}{b}"),
        (Some(a), _) => a.clone(),
        _ => String::new(),
    }
}

impl InspectorState {
    /// Select residues `start..end` the ordinary way and remember which row it was.
    fn select_run(&mut self, pending: &mut Vec<PendingCommand>, r: &RegionInfo, start: usize, end: usize) {
        self.region_selected = Some((r.rule.clone(), r.start, start, end));
        pending.push((
            AppCommand::MoveCaret(seqforge_core::Selection { anchor: start, focus: end, wrap: false }),
            None,
        ));
    }
}

/// The color of something that differs from what the region expects.
fn warn(_theme: &Theme, ui: &Ui) -> Color32 {
    ui.visuals().warn_fg_color
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(residues: &[&str], status: &str) -> RegionInfo {
        RegionInfo {
            rule: "r".into(),
            class: "C".into(),
            scheme: "eu".into(),
            chain: "H".into(),
            reference: "human IgG1".into(),
            start: 3,
            end: 9,
            indices: vec![3, 4, 8],
            residues: residues.iter().map(|s| s.to_string()).collect(),
            status: status.into(),
            differences: vec![],
            missing: vec![],
            note: String::new(),
        }
    }

    #[test]
    fn a_region_is_labelled_by_its_first_and_last_residue() {
        assert_eq!(span_label(&region(&["I253", "H310", "Y436"], "intact")), "I253\u{2013}Y436");
        assert_eq!(span_label(&region(&["C226"], "intact")), "C226");
        assert!(table(&[region(&["I253"], "intact")]).contains("r\tC\teu\tH\tintact"));
    }
}
