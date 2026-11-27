//! **Tools → CDR Graft…**: the wizard over the `cdr-graft` verb.
//!
//! The active protein is the donor (a mouse antibody, say). Choose the numbering that defines the
//! CDRs and the species to take the framework from; the wizard ranks the germline frameworks by
//! how many framework residues they share with the donor, grafts the donor's CDRs onto the chosen
//! one and shows the **Vernier zone**: the framework residues that shape the CDRs, with the
//! residue the acceptor gave, the donor's and the back-mutation that would restore it. Tick a
//! back-mutation to apply it. **Build** opens the graft as a new protein with CDR and Vernier
//! features.

use std::collections::BTreeSet;

use egui::{Color32, RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_bio::{Germlines, NumberingScheme};
use seqforge_core::{GraftAcceptorInfo, GraftCdrInfo, GraftVernierInfo, Target, ViewerRequest, ViewerResponse};

use crate::align_dialog::Runner;
use crate::protein_dialogs::Outcome;

/// What the last run found.
struct Result_ {
    chain: String,
    species: String,
    v_gene: String,
    j_gene: Option<String>,
    donor_identity: f64,
    acceptors: Vec<GraftAcceptorInfo>,
    cdrs: Vec<GraftCdrInfo>,
    vernier: Vec<GraftVernierInfo>,
    donor_sequence: String,
    sequence: String,
    warnings: Vec<String>,
}

pub struct GraftWizard {
    scheme: NumberingScheme,
    species: String,
    species_list: Vec<String>,
    /// The acceptor chosen from the list (`None` = the best-ranked).
    v_gene: Option<String>,
    /// Vernier labels whose donor residue is put back.
    back: BTreeSet<String>,
    no_flanks: bool,
    name: String,
    /// The active document's selection (0-based half-open), and whether to use it.
    selection: Option<(usize, usize)>,
    use_selection: bool,
    result: Option<Result_>,
    error: Option<String>,
    needs_run: bool,
}

impl GraftWizard {
    pub fn new(selection: Option<(usize, usize)>) -> Self {
        Self {
            scheme: NumberingScheme::Imgt,
            species: "human".to_string(),
            species_list: Germlines::builtin().species(),
            v_gene: None,
            back: BTreeSet::new(),
            no_flanks: false,
            name: String::new(),
            selection,
            use_selection: selection.is_some(),
            result: None,
            error: None,
            needs_run: true,
        }
    }

    /// The `cdr-graft` request these choices describe.
    pub fn request(&self, build: bool) -> ViewerRequest {
        let range = self.selection.filter(|_| self.use_selection);
        ViewerRequest::CdrGraft {
            scheme: Some(self.scheme.word().to_string()),
            species: Some(self.species.clone()),
            v_gene: self.v_gene.clone(),
            j_gene: None,
            candidates: Some(8),
            back_mutate: self.back.iter().cloned().collect(),
            start: range.map(|r| r.0),
            end: range.map(|r| r.1),
            no_flanks: self.no_flanks,
            name: (!self.name.trim().is_empty()).then(|| self.name.trim().to_string()),
            build,
            out: None,
            target: Target::active(),
        }
    }

    fn run(&mut self, run: Runner) {
        self.needs_run = false;
        match run(self.request(false)) {
            Ok(ViewerResponse::CdrGrafted {
                chain,
                species,
                v_gene,
                j_gene,
                donor_identity,
                acceptors,
                cdrs,
                vernier,
                donor_sequence,
                sequence,
                warnings,
                ..
            }) => {
                self.result = Some(Result_ {
                    chain,
                    species,
                    v_gene,
                    j_gene,
                    donor_identity,
                    acceptors,
                    cdrs,
                    vernier,
                    donor_sequence,
                    sequence,
                    warnings,
                });
                self.error = None;
            }
            Ok(_) => self.error = Some("unexpected response".to_string()),
            Err(e) => {
                self.result = None;
                self.error = Some(e);
            }
        }
    }

    /// The grafted sequence as FASTA, for the clipboard.
    fn fasta(&self) -> String {
        let Some(r) = &self.result else { return String::new() };
        let name = if self.name.trim().is_empty() { "graft" } else { self.name.trim() };
        format!(">{name}\n{}\n", r.sequence)
    }

    /// Draw the wizard.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner) -> Outcome {
        if self.needs_run {
            self.run(run);
        }
        let mut outcome = Outcome::Keep;
        let mut open = true;
        const BODY_H: f32 = 600.0;
        crate::modal::fixed(ctx, "CDR Graft", egui::vec2(780.0, BODY_H + 70.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), BODY_H), |ui| {
                    crate::modal::scroll(ui, |ui| self.body(ui));
                });
                ui.separator();
                ui.horizontal(|ui| {
                    if ui
                        .add_enabled(self.result.is_some(), egui::Button::new("Build"))
                        .on_hover_text(
                            "Open the graft as a new protein with the CDRs and the Vernier positions as features (cdr-graft --build)",
                        )
                        .clicked()
                    {
                        outcome = Outcome::Run(Box::new(self.request(true)));
                    }
                    if ui
                        .add_enabled(self.result.is_some(), egui::Button::new("Copy"))
                        .on_hover_text("Copy the grafted sequence as FASTA")
                        .clicked()
                    {
                        ui.ctx().copy_text(self.fasta());
                    }
                    if ui.button("Close").on_hover_text("Close the wizard").clicked() {
                        outcome = Outcome::Close;
                    }
                });
            });
        if !open && matches!(outcome, Outcome::Keep) {
            outcome = Outcome::Close;
        }
        outcome
    }

    fn body(&mut self, ui: &mut Ui) {
        ui.label(
            "Grafts the CDRs of the antibody in the active tab onto the closest germline framework, \
             and lists the framework residues (the Vernier zone) that may need to go back to the donor's.",
        );
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.label("CDRs defined by");
            egui::ComboBox::from_id_salt("graft_scheme")
                .selected_text(self.scheme.word())
                .show_ui(ui, |ui| {
                    for s in NumberingScheme::ALL {
                        if ui.selectable_value(&mut self.scheme, s, s.word()).changed() {
                            self.v_gene = None;
                            self.back.clear();
                            self.needs_run = true;
                        }
                    }
                })
                .response
                .on_hover_text("The numbering whose CDR boundaries decide which residues come from the donor (--scheme)");
            ui.label("Framework from");
            egui::ComboBox::from_id_salt("graft_species")
                .selected_text(self.species.clone())
                .show_ui(ui, |ui| {
                    let f = crate::combo_filter::filter_box(ui, self.species_list.len());
                    for s in self.species_list.clone().into_iter().filter(|s| crate::combo_filter::matches(&f, s)) {
                        if ui.selectable_value(&mut self.species, s.clone(), s).changed() {
                            self.v_gene = None;
                            self.back.clear();
                            self.needs_run = true;
                        }
                    }
                })
                .response
                .on_hover_text("The species whose germline genes supply the framework (--species)");
        });
        ui.horizontal(|ui| {
            if self.selection.is_some()
                && ui
                    .checkbox(&mut self.use_selection, "Only the selection")
                    .on_hover_text("Look for the variable domain only in the selected residues")
                    .changed()
            {
                self.needs_run = true;
            }
            if ui
                .checkbox(&mut self.no_flanks, "Just the variable domain")
                .on_hover_text("Leave out the residues round the domain (a leader, a constant region)")
                .changed()
            {
                self.needs_run = true;
            }
            ui.label("Name");
            ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(200.0).hint_text("optional"))
                .on_hover_text("A name for the new document (default: the donor's name and (grafted))");
        });

        if let Some(e) = &self.error {
            ui.add_space(6.0);
            ui.colored_label(ui.visuals().error_fg_color, e);
            return;
        }
        let Some(r) = self.result.as_ref() else { return };
        ui.add_space(8.0);
        ui.separator();
        ui.label(
            RichText::new(format!(
                "A {} chain, grafted onto {} ({}){}; the donor's framework is {:.0}% identical to it.",
                r.chain,
                r.v_gene,
                r.species,
                r.j_gene.as_ref().map_or(String::new(), |j| format!(" with {j}")),
                r.donor_identity * 100.0
            ))
            .strong(),
        );
        for w in &r.warnings {
            ui.colored_label(ui.visuals().warn_fg_color, w);
        }
        let mut changed = false;
        let mut v_choice = self.v_gene.clone();
        let mut back = self.back.clone();
        let (acceptors, vernier, cdrs, sequence, donor_sequence) =
            (r.acceptors.clone(), r.vernier.clone(), r.cdrs.clone(), r.sequence.clone(), r.donor_sequence.clone());
        let chosen_gene = r.v_gene.clone();

        ui.add_space(6.0);
        ui.label(RichText::new("Acceptor frameworks").strong());
        egui::Grid::new("graft_acceptors").num_columns(4).striped(true).spacing([12.0, 3.0]).show(ui, |ui| {
            for h in ["", "Germline V gene", "Framework identity", "Vernier shared"] {
                ui.strong(h);
            }
            ui.end_row();
            for a in &acceptors {
                let on = chosen_gene == a.gene;
                if ui.radio(on, "").on_hover_text("Graft onto this framework").clicked() && !on {
                    v_choice = Some(a.gene.clone());
                    changed = true;
                }
                ui.label(&a.gene);
                ui.label(format!("{:.0}% of {}", a.identity * 100.0, a.compared));
                ui.label(format!("{} of {}", a.vernier_same, a.vernier_total));
                ui.end_row();
            }
        });

        ui.add_space(6.0);
        ui.label(RichText::new("The graft").strong());
        self.sequence_view(ui, &sequence, &donor_sequence, &cdrs);

        ui.add_space(6.0);
        ui.label(RichText::new("Vernier zone").strong());
        ui.weak("Framework residues under the CDRs, numbered in Kabat. Tick a back-mutation to put the donor's residue back.");
        TableBuilder::new(ui)
            .striped(true)
            .id_salt("graft_vernier")
            .max_scroll_height(260.0)
            .column(Column::auto())
            .column(Column::auto())
            .column(Column::auto())
            .column(Column::auto())
            .column(Column::remainder().clip(true))
            .header(20.0, |mut h| {
                for t in ["Back-mutate", "Position", "In the graft", "Acceptor \u{2192} donor", "Back-mutation"] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|mut body| {
                for v in &vernier {
                    body.row(20.0, |mut row| {
                        row.col(|ui| {
                            let can = v.back_mutation.is_some() || v.applied;
                            let mut on = v.applied;
                            if ui
                                .add_enabled(can && !v.in_cdr, egui::Checkbox::without_text(&mut on))
                                .on_hover_text("Put the donor's residue back at this position")
                                .on_disabled_hover_text(if v.in_cdr {
                                    "Already the donor's: this position is in a CDR"
                                } else {
                                    "The acceptor already has the donor's residue here"
                                })
                                .changed()
                            {
                                if on {
                                    back.insert(v.label.clone());
                                } else {
                                    back.remove(&v.label);
                                }
                                changed = true;
                            }
                        });
                        row.col(|ui| {
                            ui.label(format!("{} (IMGT {}, residue {})", v.label, v.imgt, v.position));
                        });
                        row.col(|ui| {
                            ui.label(RichText::new(&v.kept).monospace().strong());
                        });
                        row.col(|ui| {
                            ui.label(RichText::new(format!("{} \u{2192} {}", v.acceptor, v.donor)).monospace());
                        });
                        row.col(|ui| {
                            if v.in_cdr {
                                ui.weak("in a CDR");
                            } else if v.applied {
                                ui.label(format!("applied ({}{}{})", v.acceptor, v.label.trim_start_matches(|c: char| c.is_ascii_alphabetic()), v.donor));
                            } else if let Some(bm) = &v.back_mutation {
                                ui.label(RichText::new(bm).monospace());
                            } else {
                                ui.weak("same");
                            }
                        });
                    });
                }
            });
        if changed {
            self.v_gene = v_choice;
            self.back = back;
            self.needs_run = true;
        }
    }

    /// The grafted sequence in lines of 60, the CDRs in color and each residue the graft changed
    /// from the donor's (a framework residue) in plain text, the rest dim.
    fn sequence_view(&self, ui: &mut Ui, seq: &str, donor: &str, cdrs: &[GraftCdrInfo]) {
        let in_cdr = |i: usize| cdrs.iter().any(|c| i + 1 >= c.start && i < c.end);
        let (cdr_colour, kept, changed): (Color32, Color32, Color32) = (
            ui.visuals().hyperlink_color,
            ui.visuals().weak_text_color(),
            ui.visuals().text_color(),
        );
        let mono = egui::FontId::monospace(13.0);
        let bytes = seq.as_bytes();
        let dbytes = donor.as_bytes();
        for (line, chunk) in bytes.chunks(60).enumerate() {
            let mut job = egui::text::LayoutJob::default();
            job.append(&format!("{:>4}  ", line * 60 + 1), 0.0, egui::TextFormat::simple(mono.clone(), kept));
            for (k, b) in chunk.iter().enumerate() {
                let i = line * 60 + k;
                let colour = if in_cdr(i) {
                    cdr_colour
                } else if dbytes.get(i) == Some(b) {
                    kept
                } else {
                    changed
                };
                job.append(&(*b as char).to_string(), 0.0, egui::TextFormat::simple(mono.clone(), colour));
            }
            ui.label(job);
        }
        ui.horizontal(|ui| {
            ui.colored_label(cdr_colour, "CDR (the donor's)");
            ui.label("framework from the acceptor");
            ui.colored_label(kept, "framework already the donor's");
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_request_follows_the_choices() {
        let mut w = GraftWizard::new(Some((10, 140)));
        let ViewerRequest::CdrGraft { scheme, species, start, end, back_mutate, build, v_gene, .. } = w.request(false) else {
            panic!()
        };
        assert_eq!((scheme.as_deref(), species.as_deref()), (Some("imgt"), Some("human")));
        assert_eq!((start, end, build, v_gene), (Some(10), Some(140), false, None));
        assert!(back_mutate.is_empty());
        w.scheme = NumberingScheme::Kabat;
        w.species = "mouse".into();
        w.v_gene = Some("IGHV1-69*01".into());
        w.back.insert("H71".into());
        w.back.insert("H2".into());
        w.use_selection = false;
        w.no_flanks = true;
        w.name = " my graft ".into();
        let ViewerRequest::CdrGraft { scheme, species, start, back_mutate, no_flanks, name, build, v_gene, .. } = w.request(true) else {
            panic!()
        };
        assert_eq!((scheme.as_deref(), species.as_deref()), (Some("kabat"), Some("mouse")));
        assert_eq!(start, None, "the whole document when the selection is switched off");
        assert_eq!(back_mutate, vec!["H2", "H71"]);
        assert!(no_flanks && build);
        assert_eq!((name.as_deref(), v_gene.as_deref()), (Some("my graft"), Some("IGHV1-69*01")));
    }

    #[test]
    fn it_runs_through_the_verb_and_draws_the_result() {
        let mut w = GraftWizard::new(None);
        let ctx = egui::Context::default();
        let calls = std::cell::Cell::new(0);
        let mut run = |req: ViewerRequest| -> Result<ViewerResponse, String> {
            calls.set(calls.get() + 1);
            assert!(matches!(req, ViewerRequest::CdrGraft { build: false, .. }), "the wizard only previews until Build");
            Ok(ViewerResponse::CdrGrafted {
                chain: "heavy".into(),
                scheme: "imgt".into(),
                donor: "d".into(),
                species: "human".into(),
                v_gene: "IGHV1-69*01".into(),
                j_gene: Some("IGHJ4*01".into()),
                donor_identity: 0.7,
                acceptors: vec![GraftAcceptorInfo { gene: "IGHV1-69*01".into(), identity: 0.7, compared: 70, vernier_same: 8, vernier_total: 16 }],
                cdrs: vec![GraftCdrInfo { name: "CDR1".into(), start: 3, end: 5, sequence: "AA".into() }],
                vernier: vec![
                    GraftVernierInfo { label: "H71".into(), position: 8, imgt: "80".into(), acceptor: "R".into(), donor: "V".into(), kept: "R".into(), back_mutation: Some("R71V".into()), in_cdr: false, applied: false },
                    GraftVernierInfo { label: "H27".into(), position: 4, imgt: "28".into(), acceptor: "Y".into(), donor: "Y".into(), kept: "Y".into(), back_mutation: None, in_cdr: true, applied: false },
                ],
                donor_sequence: "QQAAQQQVQQ".into(),
                sequence: "EVAAQQQRQQ".into(),
                warnings: vec![],
                built: false,
                out: None,
            })
        };
        for k in 0..4 {
            let input = egui::RawInput { time: Some(f64::from(k) * 0.1), ..Default::default() };
            let _ = ctx.run(input, |ctx| {
                assert!(matches!(w.show(ctx, &mut run), Outcome::Keep));
            });
        }
        assert_eq!(calls.get(), 1, "it runs once, then waits for a change");
        assert!(w.result.is_some() && w.fasta().contains("EVAAQQQRQQ"));
        w.back.insert("H71".into());
        w.needs_run = true;
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            let _ = w.show(ctx, &mut run);
        });
        assert_eq!(calls.get(), 2, "a changed choice runs again");
    }

    #[test]
    fn an_error_from_the_verb_is_shown_not_hidden() {
        let mut w = GraftWizard::new(None);
        let mut run = |_req: ViewerRequest| -> Result<ViewerResponse, String> { Err("no antibody variable domain".into()) };
        w.run(&mut run);
        assert_eq!(w.error.as_deref(), Some("no antibody variable domain"));
        assert!(w.result.is_none());
    }
}
