//! The **Properties** tab of the inspector, for protein documents: length, molecular
//! weight, extinction coefficient, absorbance, isoelectric point, charge at a pH and the
//! amino-acid composition of the whole protein, and of the selection beside it.
//!
//! The numbers come from `seqforge_session::props::compute`, the same function the
//! `protein-properties` verb runs; the tab only lays them out. Which of them show, the
//! pK scale and the default pH are Settings → Protein.

use egui::{RichText, Ui};
use seqforge_core::ProteinPropsInfo;
use seqforge_session::settings::{CompositionShow, ExtinctionShow};

use super::InspectorState;
use crate::command::{AppCommand, PendingCommand};

/// `text` with every `^word` drawn as a small raised superscript (`M^-1 cm^-1`): the bundled
/// font has no superscript minus or one, so units are built from raised small text.
fn superscripts(ui: &Ui, text: &str) -> egui::text::LayoutJob {
    let body = egui::TextStyle::Body.resolve(ui.style());
    let small = egui::FontId::new(body.size * 0.7, body.family.clone());
    let color = ui.visuals().text_color();
    let plain = |font: &egui::FontId, valign| egui::TextFormat { font_id: font.clone(), color, valign, ..Default::default() };
    let mut job = egui::text::LayoutJob::default();
    for (i, part) in text.split('^').enumerate() {
        if i == 0 {
            job.append(part, 0.0, plain(&body, egui::Align::Center));
            continue;
        }
        let (sup, rest) = part.split_at(part.find(' ').unwrap_or(part.len()));
        job.append(sup, 0.0, plain(&small, egui::Align::TOP));
        job.append(rest, 0.0, plain(&body, egui::Align::Center));
    }
    job
}

/// `x` with thousands separators and `decimals` places: `39,705.24`.
pub(super) fn thousands(x: f64, decimals: usize) -> String {
    let s = format!("{x:.decimals$}");
    let (int, frac) = match s.split_once('.') {
        Some((i, f)) => (i.to_string(), Some(f.to_string())),
        None => (s, None),
    };
    let (sign, digits) = match int.strip_prefix('-') {
        Some(d) => ("-", d.to_string()),
        None => ("", int),
    };
    let mut grouped = String::new();
    for (i, c) in digits.chars().enumerate() {
        if i > 0 && (digits.len() - i) % 3 == 0 {
            grouped.push(',');
        }
        grouped.push(c);
    }
    match frac {
        Some(f) => format!("{sign}{grouped}.{f}"),
        None => format!("{sign}{grouped}"),
    }
}

/// The pH values the charge's drop-down offers.
const PH_CHOICES: [f64; 9] = [3.0, 4.0, 5.0, 6.0, 7.0, 7.4, 8.0, 9.0, 10.0];

/// Residue groups of the extra rows: (label, residues, what they are).
const GROUPS: [(&str, &str, &str); 5] = [
    ("Acidic (D, E)", "DE", "Aspartic and glutamic acid"),
    ("Basic (K, R, H)", "KRH", "Lysine, arginine and histidine"),
    ("Charged", "DEKRH", "Acidic plus basic"),
    ("Polar (S, T, N, Q)", "STNQ", "Serine, threonine, asparagine, glutamine"),
    ("Hydrophobic", "AVILMFWGP", "Ala, Val, Ile, Leu, Met, Phe, Trp, Gly, Pro"),
];

/// How many of the residues named in `letters` a result counts.
fn group_count(p: &ProteinPropsInfo, letters: &str) -> usize {
    p.composition
        .iter()
        .filter(|a| letters.contains(a.aa))
        .map(|a| a.count)
        .sum()
}

impl InspectorState {
    /// Draw the Properties tab.
    pub(super) fn show_properties(&mut self, ui: &mut Ui, pending: &mut Vec<PendingCommand>) {
        let s = self.props_settings.clone();
        let Some(cache) = &self.props else {
            ui.weak("Nothing to calculate.");
            return;
        };
        let (whole, selection) = match &cache.result {
            Ok((w, sel)) => (w.clone(), sel.clone()),
            Err(e) => {
                ui.add_space(6.0);
                ui.colored_label(ui.visuals().error_fg_color, e);
                return;
            }
        };
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            if ui
                .small_button("Settings\u{2026}")
                .on_hover_text("The pK scale, pH, what the Properties tab shows: Settings \u{2192} Protein")
                .clicked()
            {
                pending.push((AppCommand::OpenSettingsPage(crate::settings_dialog::Page::Protein), None));
            }
        });
        let show_sel = s.show_selection;
        let mut ph = self.ph_override.unwrap_or(s.ph);
        egui::ScrollArea::vertical()
            .id_salt("inspector_properties")
            .auto_shrink([false, false])
            .show(ui, |ui| {
                if whole.unknown > 0 {
                    ui.colored_label(
                        ui.visuals().warn_fg_color,
                        format!(
                            "{} residue{} that {} not amino acids {} left out of the calculations.",
                            whole.unknown,
                            if whole.unknown == 1 { "" } else { "s" },
                            if whole.unknown == 1 { "is" } else { "are" },
                            if whole.unknown == 1 { "was" } else { "were" },
                        ),
                    );
                }
                egui::Grid::new("protein_properties")
                    .num_columns(if show_sel { 3 } else { 2 })
                    .spacing([14.0, 5.0])
                    .show(ui, |ui| {
                        ui.label("");
                        ui.label(RichText::new("Whole Protein").strong());
                        if show_sel {
                            ui.label(RichText::new("Selection").strong());
                        }
                        ui.end_row();

                        let row = |ui: &mut Ui, label: &str, tip: &str, f: &dyn Fn(&ProteinPropsInfo) -> String| {
                            ui.label(label).on_hover_text(tip);
                            ui.label(superscripts(ui, &f(&whole)));
                            if show_sel {
                                ui.label(superscripts(ui, &selection.as_ref().map_or(String::new(), f)));
                            }
                            ui.end_row();
                        };
                        row(ui, "Length", "Residues, not counting gaps and stops", &|p| format!("{} aa", thousands(p.length as f64, 0)));
                        row(
                            ui,
                            "Molecular Weight",
                            if s.monoisotopic {
                                "Sum of the monoisotopic residue masses, less a water per peptide bond"
                            } else {
                                "Sum of the average residue masses, less a water per peptide bond"
                            },
                            &|p| format!("{} Da", thousands(p.weight, 2)),
                        );
                        if s.extinction != ExtinctionShow::Oxidised {
                            row(ui, "Extinction Coefficient (280 nm)", "From Trp and Tyr, every Cys free (Pace et al. 1995)", &|p| format!("{} M^-1 cm^-1", thousands(f64::from(p.ext_reduced), 0)));
                        }
                        if s.extinction != ExtinctionShow::Reduced {
                            row(
                                ui,
                                if s.extinction == ExtinctionShow::Both { "   with disulfides" } else { "Extinction Coefficient (280 nm)" },
                                "From Trp and Tyr, plus 62.5 for every Cys (cysteines in disulfide bonds)",
                                &|p| format!("{} M^-1 cm^-1", thousands(f64::from(p.ext_oxidised), 0)),
                            );
                        }
                        if s.extinction != ExtinctionShow::Oxidised {
                            row(ui, "Absorbance (280 nm, 0.1%)", "A280 of a 1 mg/mL solution (extinction coefficient / molecular weight)", &|p| format!("{:.2}", p.abs_reduced));
                        }
                        if s.extinction != ExtinctionShow::Reduced {
                            row(
                                ui,
                                if s.extinction == ExtinctionShow::Both { "   with disulfides" } else { "Absorbance (280 nm, 0.1%)" },
                                "A280 of a 1 mg/mL solution with the cysteines in disulfide bonds",
                                &|p| format!("{:.2}", p.abs_oxidised),
                            );
                        }
                        row(ui, "Isoelectric Point (pI)", &format!("The pH of zero net charge, by the {} scale", whole.scale), &|p| format!("{:.2}", p.pi));
                        // Charge, with its pH choice in the label cell.
                        ui.horizontal(|ui| {
                            ui.label("Charge at pH");
                            egui::ComboBox::from_id_salt("prot_charge_ph")
                                .width(54.0)
                                .selected_text(format!("{ph:.1}"))
                                .show_ui(ui, |ui| {
                                    for v in PH_CHOICES {
                                        ui.selectable_value(&mut ph, v, format!("{v:.1}"));
                                    }
                                })
                                .response
                                .on_hover_text("The pH the net charge is worked out at (Settings \u{2192} Protein sets the one it starts on)");
                        });
                        ui.label(format!("{:.2}", whole.charge));
                        if show_sel {
                            ui.label(selection.as_ref().map_or(String::new(), |p| format!("{:.2}", p.charge)));
                        }
                        ui.end_row();
                        if s.show_extra {
                            row(ui, "Aliphatic Index", "Relative volume of the aliphatic side chains Ala, Val, Ile and Leu; higher means more thermostable", &|p| format!("{:.2}", p.aliphatic_index));
                            row(ui, "Instability Index", "Guruprasad et al.: below 40 predicts a stable protein", &|p| {
                                format!("{:.2} ({})", p.instability_index, if p.instability_index < 40.0 { "stable" } else { "unstable" })
                            });
                            row(ui, "GRAVY", "Grand average of hydropathy (Kyte and Doolittle): positive is hydrophobic", &|p| format!("{:.3}", p.gravy));
                            for (label, letters, tip) in GROUPS {
                                row(ui, label, tip, &|p| group_count(p, letters).to_string());
                            }
                        }
                    });
                // A pH chosen here lasts for this session; the setting is the starting value.
                self.ph_override = (ph != s.ph).then_some(ph);

                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    ui.label(RichText::new("Composition").strong());
                    if ui
                        .small_button("Copy table")
                        .on_hover_text("Copy the properties and the composition as tab-separated text (protein-properties --out)")
                        .clicked()
                    {
                        ui.ctx()
                            .copy_text(seqforge_session::props::tsv(&whole, selection.as_ref()));
                    }
                });
                let (number, percent) = (
                    s.composition != CompositionShow::Percent,
                    s.composition != CompositionShow::Number,
                );
                let columns = 1 + usize::from(s.show_names) * 2
                    + (usize::from(number) + usize::from(percent)) * (1 + usize::from(show_sel));
                egui::Grid::new("protein_composition")
                    .num_columns(columns)
                    .striped(true)
                    .spacing([12.0, 3.0])
                    .show(ui, |ui| {
                        ui.label("");
                        if s.show_names {
                            ui.label("");
                            ui.label(RichText::new("Amino Acid").strong());
                        }
                        for who in [true, show_sel] {
                            if !who {
                                continue;
                            }
                            if number {
                                ui.label(RichText::new("Number").strong());
                            }
                            if percent {
                                ui.label(RichText::new("Percent").strong());
                            }
                        }
                        ui.end_row();
                        for (i, aa) in whole.composition.iter().enumerate() {
                            ui.label(RichText::new(aa.aa.to_string()).strong().monospace());
                            if s.show_names {
                                ui.label(&aa.three);
                                ui.label(&aa.name);
                            }
                            let cells = |p: &ProteinPropsInfo, ui: &mut Ui| {
                                let c = &p.composition[i];
                                if number {
                                    ui.label(c.count.to_string());
                                }
                                if percent {
                                    ui.label(format!("{:.2}", c.percent));
                                }
                            };
                            cells(&whole, ui);
                            if show_sel {
                                match &selection {
                                    Some(p) => cells(p, ui),
                                    None => {
                                        for _ in 0..(usize::from(number) + usize::from(percent)) {
                                            ui.label("");
                                        }
                                    }
                                }
                            }
                            ui.end_row();
                        }
                    });
            });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers_get_thousands_separators() {
        assert_eq!(thousands(39705.24, 2), "39,705.24");
        assert_eq!(thousands(54890.0, 0), "54,890");
        assert_eq!(thousands(348.0, 0), "348");
        assert_eq!(thousands(0.5, 2), "0.50");
        assert_eq!(thousands(-1234.5, 1), "-1,234.5");
        assert_eq!(thousands(1_000_000.0, 0), "1,000,000");
    }
}
