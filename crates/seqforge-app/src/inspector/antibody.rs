//! The **Antibody Properties** tab of the inspector, for protein documents: what an antibody is
//! made of and what is wrong with it, in one pane that scrolls.
//!
//! From the top: the germline and constant-region information (species, isotype, the closest
//! germline of each variable domain, the engineering sets recognized), the **CDRs** with their
//! sequences and numbers under a chosen CDR definition, then two collapsible sections (open
//! by default): **Liabilities** (`liabilities`), **Regions** (`antibody-regions`) and **Mutations** (`mutations`). A protein that is
//! not an antibody just says so.
//!
//! The CDR definition is the numbering scheme that draws the loop boundaries (IMGT, Kabat, Chothia,
//! Martin or AHo, the same choices the numbering has), or the scheme the sequence view's numbering
//! is showing. It is the setting `protein.antibody.cdr_definition`; the CDRs are the `cdrs` verb's
//! (`cdrs --scheme`), and the liabilities take their regions and numbers from the same scheme.

use egui::{RichText, Ui};
use seqforge_core::{CdrDomainInfo, ViewId, ViewerRequest};
use seqforge_session::Workspace;
use seqforge_session::settings::AntibodySettings;

use super::InspectorState;
use crate::command::{AppCommand, PendingCommand};
use crate::config::Theme;
use crate::viewer::numbering::SCHEMES;

/// The setting's key.
const KEY: &str = "protein.antibody.cdr_definition";

/// What a CDR calculation was for, so it is redone only when one of these changes.
#[derive(Debug, Clone, PartialEq)]
pub(in crate::inspector) struct CdrKey {
    view: ViewId,
    version: u64,
    scheme: &'static str,
}

/// The CDRs as the tab-separated table the tab copies: one CDR per line.
fn table(scheme: &str, domains: &[CdrDomainInfo]) -> String {
    let mut out = String::from("domain\tcdr\tscheme\tfirst\tlast\tstart\tend\tsequence\n");
    for d in domains {
        for c in &d.cdrs {
            out.push_str(&format!(
                "V{}\t{}\t{scheme}\t{}\t{}\t{}\t{}\t{}\n",
                d.chain,
                c.name,
                c.first,
                c.last,
                c.start + 1,
                c.end,
                c.sequence
            ));
        }
    }
    out
}

/// `VH`, `VL`.
fn domain_name(chain: &str) -> String {
    format!("V{chain}")
}

impl InspectorState {
    /// Hand the pane the CDR definition of the live settings.
    pub fn set_antibody_settings(&mut self, s: &AntibodySettings) {
        if self.antibody_settings != *s {
            self.antibody_settings = s.clone();
        }
    }

    /// The scheme that draws the CDR boundaries: the setting's, or `on_view` (the scheme the
    /// sequence view's numbering shows) for `numbering`.
    pub(super) fn cdr_scheme(&self, on_view: &'static str) -> &'static str {
        SCHEMES
            .iter()
            .map(|(word, _)| *word)
            .find(|w| *w == self.antibody_settings.cdr_definition.trim().to_ascii_lowercase())
            .unwrap_or(on_view)
    }

    /// Recalculate the CDRs when the protein or the definition changed.
    pub(super) fn refresh_cdrs(&mut self, workspace: &mut Workspace, view: ViewId, version: u64, scheme: &'static str) {
        let key = CdrKey { view, version, scheme };
        self.cdr_want = Some(key.clone());
        // The numbering runs on a thread; the last answer stays up meanwhile.
        self.cdrs.update(key, || {
            let text = workspace.with_active_buffer(|_v, buf, _ann| buf.text.clone()).unwrap_or_default();
            Box::new(move || seqforge_session::cdrs::find(&text, Some(scheme)).map_err(|e| e.to_string()))
        });
        if self.cdrs.generation() != self.cdr_gen {
            self.cdr_gen = self.cdrs.generation();
            self.cdr_selected = None;
        }
    }

    /// How many liabilities and mutations the tab reports (for its label).
    pub(super) fn antibody_count(&self) -> usize {
        self.liability_count() + self.mutation_count()
    }

    /// Draw the Antibody Properties tab.
    pub(super) fn show_antibody(&mut self, ui: &mut Ui, pending: &mut Vec<PendingCommand>, theme: &Theme) {
        let Some(result) = self.recognized_antibody() else {
            ui.weak(if self.mutations.busy() { "Analyzing\u{2026}" } else { "Nothing to analyze." });
            return;
        };
        let found = match result {
            Ok(f) => f.clone(),
            Err(e) => {
                ui.add_space(6.0);
                ui.colored_label(ui.visuals().error_fg_color, e);
                return;
            }
        };
        if !found.stretches.iter().any(|s| s.numbered) {
            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                ui.add_space(6.0);
                ui.weak("This sequence is not recognized as an antibody: no constant region or variable domain was found.");
            });
            return;
        }
        let (n_liab, n_mut, n_reg) = (self.liability_count(), self.mutation_count(), self.region_count());
        egui::ScrollArea::vertical().id_salt("inspector_antibody").auto_shrink([false, false]).show(ui, |ui| {
            self.antibody_summary(ui, &found, theme);
            ui.separator();
            self.cdr_section(ui, pending);
            ui.separator();
            egui::CollapsingHeader::new(RichText::new(format!("Liabilities ({n_liab})")).strong())
                .id_salt("antibody_liabilities")
                .default_open(true)
                .show(ui, |ui| self.liabilities_section(ui, pending, theme))
                .header_response
                .on_hover_text("Motifs that cause trouble in development, graded by where they sit (the liabilities verb)");
            egui::CollapsingHeader::new(RichText::new(format!("Regions ({n_reg})")).strong())
                .id_salt("antibody_regions")
                .default_open(true)
                .show(ui, |ui| self.regions_section(ui, pending, theme))
                .header_response
                .on_hover_text("Named sets of residues defined by position in a numbering scheme and/or by sequence: binding sites, glycosylation, hinge (the antibody-regions verb)");
            egui::CollapsingHeader::new(RichText::new(format!("Mutations ({n_mut})")).strong())
                .id_salt("antibody_mutations")
                .default_open(true)
                .show(ui, |ui| self.mutations_section(ui, pending, theme, &found))
                .header_response
                .on_hover_text("What differs from the wild-type constant region, and on request from germline (the mutations verb)");
        });
    }

    /// The CDRs, with the control that chooses their definition.
    fn cdr_section(&mut self, ui: &mut Ui, pending: &mut Vec<PendingCommand>) {
        let chosen = self.antibody_settings.cdr_definition.trim().to_ascii_lowercase();
        let used = self.cdrs.current().and_then(|r| r.as_ref().ok()).map(|(s, _)| s.clone());
        let name_of = |word: &str| SCHEMES.iter().find(|(w, _)| *w == word).map(|(_, n)| (*n).to_string());
        let shown = match (name_of(&chosen), &used) {
            (Some(n), _) => n,
            (None, Some(s)) => format!("Same as numbering ({})", name_of(s).unwrap_or_else(|| s.clone())),
            (None, None) => "Same as numbering".to_string(),
        };
        ui.horizontal_wrapped(|ui| {
            ui.strong("CDRs");
            egui::ComboBox::from_id_salt("cdr_definition")
                .selected_text(shown)
                .show_ui(ui, |ui| {
                    let mut pick = |ui: &mut Ui, word: &str, label: &str| {
                        if ui.selectable_label(chosen == word, label).clicked() {
                            pending.push((
                                AppCommand::Viewer(ViewerRequest::ConfigSet {
                                    key: KEY.to_string(),
                                    value: word.to_string(),
                                    theme: None,
                                }),
                                None,
                            ));
                        }
                    };
                    pick(ui, "numbering", "Same as numbering");
                    for (word, label) in SCHEMES {
                        pick(ui, word, label);
                    }
                })
                .response
                .on_hover_text(
                    "The CDR definition: the numbering scheme that draws the loop boundaries, the same choices as the \
                     antibody numbering (cdrs --scheme, config-set protein.antibody.cdr_definition). The liabilities take \
                     their regions and numbers from it too",
                );
            if let Some((scheme, domains)) = self.cdrs.current().and_then(|r| r.as_ref().ok())
                && ui
                    .small_button("Copy")
                    .on_hover_text("Copy the CDRs as a tab-separated table (the cdrs verb gives the same)")
                    .clicked()
            {
                ui.ctx().copy_text(table(scheme, domains));
            }
        });
        let stale = self.cdr_want.as_ref().is_some_and(|k| !self.cdrs.is_fresh(k));
        let (domains, error) = match self.cdrs.current() {
            Some(Ok((_, d))) => (d.clone(), None),
            Some(Err(e)) => (Vec::new(), Some(e.clone())),
            None => {
                ui.weak(if self.cdrs.busy() { "Finding the CDRs\u{2026}" } else { "Nothing to find." });
                return;
            }
        };
        if let Some(e) = error {
            ui.colored_label(ui.visuals().error_fg_color, e);
            return;
        }
        if domains.is_empty() {
            ui.weak("No variable domain was found.");
            return;
        }
        ui.scope(|ui| {
            if stale {
                // Its rows point at the previous version, so they are not clickable until it lands.
                ui.disable();
            }
            for (di, d) in domains.iter().enumerate() {
                ui.label(RichText::new(domain_name(&d.chain)).strong())
                    .on_hover_text(format!("{}, residues {}\u{2013}{}", d.reference, d.start + 1, d.end));
                for c in &d.cdrs {
                    let key = (di, c.start);
                    let line = format!("{}  {}\u{2013}{}  {}", c.name, c.first, c.last, c.sequence);
                    let resp = ui
                        .selectable_label(self.cdr_selected == Some(key), RichText::new(line).monospace())
                        .on_hover_text(format!("{} residues; click to select them in the sequence", c.sequence.len()));
                    if resp.clicked() {
                        self.cdr_selected = Some(key);
                        pending.push((
                            AppCommand::MoveCaret(seqforge_core::Selection { anchor: c.start, focus: c.end, wrap: false }),
                            None,
                        ));
                    }
                }
            }
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::CdrInfo;

    fn domain() -> CdrDomainInfo {
        CdrDomainInfo {
            chain: "H".into(),
            reference: "IGHV1-69*01".into(),
            start: 0,
            end: 120,
            cdrs: vec![CdrInfo { name: "CDR1".into(), start: 26, end: 34, first: "27".into(), last: "38".into(), sequence: "GFNIKDTY".into() }],
        }
    }

    #[test]
    fn the_copied_table_is_one_cdr_per_line() {
        let t = table("imgt", &[domain()]);
        assert!(t.starts_with("domain\tcdr\tscheme"));
        assert!(t.contains("VH\tCDR1\timgt\t27\t38\t27\t34\tGFNIKDTY"), "{t}");
    }

    #[test]
    fn the_definition_is_a_scheme_or_the_one_on_view() {
        let mut st = InspectorState::default();
        // `numbering` (the default) follows the view, and so does anything unknown.
        assert_eq!(st.cdr_scheme("kabat"), "kabat");
        st.antibody_settings.cdr_definition = "Chothia".into();
        assert_eq!(st.cdr_scheme("kabat"), "chothia");
        st.antibody_settings.cdr_definition = "nonsense".into();
        assert_eq!(st.cdr_scheme("aho"), "aho");
    }
}
