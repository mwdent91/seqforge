//! The germline-and-mutations part of the **Antibody Properties** tab of the inspector, for protein
//! documents: when the sequence is an antibody, its species, heavy isotype and light type, the closest germline
//! V and J gene of each variable domain, the engineering sets recognized (LALA, YTE …), and
//! every residue that differs from the wild-type constant region of the same isotype (`L234A`), with — on
//! request — the variable-domain residues that differ from the closest germline.
//!
//! The tab is always there for a protein; a sequence that is not an antibody just says so. It does not depend on the numbering shown over the residues. Its
//! content comes from `seqforge_session::mutations::compute`, the
//! same function the `mutations` verb runs. Clicking a row selects the residue (`select`).

use egui::{Color32, RichText, Ui};
use seqforge_core::{MutationInfo, NumberingStretchInfo};
use seqforge_session::Workspace;

use super::InspectorState;
use crate::command::{AppCommand, PendingCommand};
use crate::config::Theme;

/// What a calculation was for, so it is redone only when one of these changes.
#[derive(Debug, Clone, PartialEq)]
pub(in crate::inspector) struct MutKey {
    view: seqforge_core::ViewId,
    version: u64,
    scheme: &'static str,
    germline: bool,
    /// The reference constant regions in force when it was asked for.
    refs: u64,
    /// When the user's Fc mutation tables last changed.
    tables: Option<std::time::SystemTime>,
}

/// The table the verb's `--out` writes, for the rows shown.
fn table(rows: &[&MutationInfo]) -> String {
    let rows: Vec<MutationInfo> = rows.iter().map(|m| (*m).clone()).collect();
    seqforge_session::mutations::tsv(&rows)
}

/// `VH IGHV3-23*01 / IGHJ4*01 (92%)` for a variable domain, `CH2–CH3 human IgG1 (99%)` style
/// for a constant region.
fn stretch_line(s: &NumberingStretchInfo) -> String {
    if s.kind == "variable" {
        let name = if s.chain == "H" { "VH" } else { "VL" };
        let j = s.j_gene.as_deref().map_or(String::new(), |j| format!(" / {j}"));
        format!("{name}  {}{j}  ({:.0}%)", s.reference, s.identity * 100.0)
    } else {
        let name = if s.chain == "H" { "Heavy constant" } else { "Light constant" };
        format!("{name}  {}  ({:.0}%)", s.reference, s.identity * 100.0)
    }
}

impl InspectorState {
    /// Recalculate when the protein, the Fc tables or the germline switch changed.
    pub(super) fn refresh_mutations(&mut self, workspace: &mut Workspace, view: seqforge_core::ViewId, version: u64) {
        // Variable domains are found in IMGT (the germline comparison needs it); with no
        // germline table only the constant regions can be read.
        let scheme = if seqforge_bio::Germlines::builtin().is_empty() { "eu" } else { "imgt" };
        let germline = self.mut_germline && scheme != "eu";
        let _ = seqforge_session::constant_refs::sync(workspace);
        let key = MutKey {
            view,
            version,
            scheme,
            germline,
            refs: seqforge_bio::constant_references_id(),
            tables: seqforge_session::mutations::table_stamp(workspace),
        };
        self.mut_want = Some(key.clone());
        // The numbering runs on a thread; the last answer stays up meanwhile.
        self.mutations.update(key.clone(), || {
            let text = workspace.with_active_buffer(|_v, buf, _ann| buf.text.clone()).unwrap_or_default();
            let table = seqforge_session::mutations::load_table(workspace).map_err(|e| e.to_string());
            Box::new(move || {
                seqforge_session::mutations::compute(
                    seqforge_bio::Germlines::builtin(),
                    &table?,
                    &text,
                    Some(key.scheme),
                    key.germline,
                )
                .map_err(|e| e.to_string())
            })
        });
        if self.mutations.generation() != self.mut_gen {
            self.mut_gen = self.mutations.generation();
            self.mut_selected = None;
        }
    }

    /// Whether the protein is an antibody: something in it was recognized and numbered.
    #[cfg(test)]
    pub(super) fn is_antibody(&self) -> bool {
        self.mutations
            .current()
            .and_then(|r| r.as_ref().ok())
            .is_some_and(|f| f.stretches.iter().any(|s| s.numbered))
    }

    /// How many mutations the tab has (for its label).
    pub(super) fn mutation_count(&self) -> usize {
        self.mutations.current().and_then(|r| r.as_ref().ok()).map_or(0, |f| f.mutations.len())
    }

    /// Whether the antibody was recognized: something in it was numbered.
    pub(super) fn recognized_antibody(&self) -> Option<&Result<seqforge_session::mutations::Found, String>> {
        self.mutations.current()
    }

    /// The top of the Antibody Properties tab: the species, the heavy isotype and light type, the
    /// closest germline of each variable domain and reference of each constant region, the notes
    /// and the engineering sets recognized (LALA, YTE …).
    pub(super) fn antibody_summary(&self, ui: &mut Ui, found: &seqforge_session::mutations::Found, theme: &Theme) {
        egui::Grid::new("mutation_summary").num_columns(2).spacing([14.0, 4.0]).show(ui, |ui| {
            let s = &found.summary;
            for (label, tip, value) in [
                ("Species", "The species of the closest germlines and constant regions", s.species.clone()),
                ("Heavy chain", "The isotype of the heavy-chain constant region", s.heavy.clone()),
                ("Light chain", "The type of the light-chain constant region", s.light.clone()),
            ] {
                if let Some(v) = value {
                    ui.label(label).on_hover_text(tip);
                    ui.label(RichText::new(v).strong());
                    ui.end_row();
                }
            }
        });
        for s in &found.stretches {
            ui.label(RichText::new(stretch_line(s)).monospace())
                .on_hover_text("The closest germline V and J gene (variable domain) or reference (constant region), and the share of residues identical to it");
        }
        for note in &found.summary.notes {
            ui.horizontal_wrapped(|ui| {
                ui.add_space(6.0);
                ui.colored_label(ui.visuals().warn_fg_color, note);
            });
        }
        if !found.summary.sets.is_empty() {
            ui.add_space(2.0);
            ui.horizontal_wrapped(|ui| {
                ui.label("Engineering:");
                for set in &found.summary.sets {
                    let tip = match &set.category {
                        Some(c) => format!("{c}: {}", set.description),
                        None => set.description.clone(),
                    };
                    ui.label(RichText::new(&set.name).strong().color(theme.ui.mutation_constant.0))
                        .on_hover_text(tip);
                }
            });
        }
    }

    /// The **Mutations** section of the Antibody Properties tab: the germline switch and every
    /// residue that differs from the wild-type constant region (and, on request, from germline).
    pub(super) fn mutations_section(
        &mut self,
        ui: &mut Ui,
        pending: &mut Vec<PendingCommand>,
        theme: &Theme,
        found: &seqforge_session::mutations::Found,
    ) {
        let stale = self.mut_want.as_ref().is_some_and(|k| !self.mutations.is_fresh(k));
        let scheme = self.mutations.current_key().map_or("imgt", |k| k.scheme);
        let germline_possible = scheme != "eu";
        // A known mutation takes its category's color; the rest the theme's.
        let row_color = |m: &MutationInfo| -> Color32 {
            m.category_color
                .as_deref()
                .and_then(seqforge_bio::fc_hint_rgb)
                .map(|[r, g, b]| Color32::from_rgb(r, g, b))
                .unwrap_or(if m.kind == "constant" { theme.ui.mutation_constant.0 } else { theme.ui.mutation_germline.0 })
        };
        ui.horizontal_wrapped(|ui| {
            if ui
                .small_button("Settings\u{2026}")
                .on_hover_text("The known Fc mutations, the engineering sets and their categories: view, add, edit and remove")
                .clicked()
            {
                pending.push((AppCommand::OpenMutationSettings, None));
            }
            let mut g = self.mut_germline;
            if ui
                .add_enabled(germline_possible, egui::Checkbox::new(&mut g, "Differences from germline"))
                .on_hover_text("Also list each variable-domain residue that differs from its closest germline (the mutations verb with --include-germline). Needs a variable-domain numbering")
                .on_disabled_hover_text("Choose a variable-domain numbering scheme (Tools \u{2192} Antibody numbering) to compare with germline")
                .changed()
            {
                self.mut_germline = g;
            }
            if stale {
                ui.weak("Updating\u{2026}");
            }
        });
        if stale {
            // Its rows point at the previous version, so they are not clickable until it lands.
            ui.disable();
        }
        let shown: Vec<&MutationInfo> = found.mutations.iter().collect();
        ui.horizontal(|ui| {
            ui.label(format!("{} mutation{}", shown.len(), if shown.len() == 1 { "" } else { "s" }));
            if ui
                .small_button("Copy table")
                .on_hover_text("Copy the mutations as a tab-separated table (the mutations verb with --out writes the same)")
                .clicked()
            {
                ui.ctx().copy_text(table(&shown));
            }
        });
        if shown.is_empty() {
            ui.add_space(4.0);
            ui.weak("No differences from the wild-type constant region of this isotype.");
        }
        for m in shown {
            let is_sel = self.mut_selected == Some(m.index);
            let line = format!(
                "{}   {}{}{}",
                m.name,
                m.region,
                m.category.as_deref().map_or(String::new(), |c| format!("   \u{b7}  {c}")),
                m.set.as_deref().map_or(String::new(), |s| format!("   \u{b7}  {s}"))
            );
            let resp = ui
                .selectable_label(is_sel, RichText::new(line).color(row_color(m)))
                .on_hover_text(match (&m.note, m.kind.as_str()) {
                    (Some(n), _) => n.clone(),
                    (None, "constant") => "Differs from the wild-type constant region of the same isotype".to_string(),
                    _ => "Differs from the closest germline".to_string(),
                });
            if resp.clicked() {
                self.mut_selected = Some(m.index);
                pending.push((
                    AppCommand::MoveCaret(seqforge_core::Selection { anchor: m.index, focus: m.index + 1, wrap: false }),
                    None,
                ));
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn stretch(kind: &str, chain: &str, reference: &str, j: Option<&str>) -> NumberingStretchInfo {
        NumberingStretchInfo {
            chain: chain.into(),
            reference: reference.into(),
            kind: kind.into(),
            species: None,
            j_gene: j.map(str::to_string),
            start: 0,
            end: 10,
            identity: 0.923,
            aligned: 10,
            numbered: true,
        }
    }

    #[test]
    fn stretches_read_as_one_line_each() {
        assert_eq!(stretch_line(&stretch("variable", "H", "IGHV3-23*01", Some("IGHJ4*01"))), "VH  IGHV3-23*01 / IGHJ4*01  (92%)");
        assert_eq!(stretch_line(&stretch("variable", "L", "IGKV1-39*01", None)), "VL  IGKV1-39*01  (92%)");
        assert_eq!(stretch_line(&stretch("constant", "H", "human IgG1", None)), "Heavy constant  human IgG1  (92%)");
    }

    #[test]
    fn the_copied_table_is_the_verbs_table() {
        let m = MutationInfo {
            index: 3,
            residue: 'A',
            reference: 'L',
            label: "234".into(),
            name: "L234A".into(),
            region: "CH2".into(),
            kind: "constant".into(),
            stretch: 0,
            set: Some("LALA".into()),
            category: Some("Fc silencing".into()),
            category_color: None,
            note: None,
        };
        let t = table(&[&m]);
        assert!(t.starts_with("mutation\tposition"));
        assert!(t.contains("L234A\t4\tA\tL\t234\tCH2\tconstant\t1\tLALA\tFc silencing"));
    }
}
