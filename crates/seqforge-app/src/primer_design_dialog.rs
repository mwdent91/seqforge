//! **Primers → Design Primers…**: the wizard over the `design-primers` verb.
//!
//! Pick the target (the selection, or the whole sequence), set the characteristics the primers
//! must have, optionally build in point mutations (overlap-extension PCR) and put tails on the
//! outer primers (an overlap with a neighbouring part, a restriction site), then **Design**.
//! The ranked sets are listed; choose one and **Add to document** (the verb with `--add`) or
//! **Copy** it as a table.

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_bio::enzyme_catalog;
use seqforge_core::{PrimerSetInfo, Target, ViewerRequest, ViewerResponse};

use crate::align_dialog::Runner;
use crate::protein_dialogs::Outcome;

/// One outer primer's 5' tail: a raw sequence and/or a restriction site.
#[derive(Default, Clone)]
struct TailForm {
    raw: String,
    enzyme: String,
    overhang: String,
}

impl TailForm {
    fn opt(s: &str) -> Option<String> {
        let t = s.trim();
        (!t.is_empty()).then(|| t.to_string())
    }
}

pub struct PrimerDesignDialog {
    /// The target as typed, 1-based inclusive (blank = the whole sequence).
    start: String,
    end: String,
    mutations: String,
    // Characteristics.
    len: (usize, usize, usize),
    tm: (f64, f64, f64),
    gc: (f64, f64),
    gc_clamp: bool,
    max_run: usize,
    max_hairpin_dg: f64,
    max_end_pair: usize,
    max_tm_diff: f64,
    /// Let the ends move outward when no primer fits (the verb's default); off = exact ends.
    flexible_ends: bool,
    min_flank: usize,
    name: String,
    fwd: TailForm,
    rev: TailForm,
    error: Option<String>,
    sets: Vec<PrimerSetInfo>,
    chosen: usize,
    /// The target the last design was for, 0-based half-open.
    designed_for: Option<(usize, usize)>,
}

impl PrimerDesignDialog {
    /// `selection` is the active document's selected range (0-based half-open), if any.
    pub fn new(selection: Option<(usize, usize)>) -> Self {
        let (start, end) = selection
            .map(|(s, e)| ((s + 1).to_string(), e.to_string()))
            .unwrap_or_default();
        Self {
            start,
            end,
            mutations: String::new(),
            len: (18, 22, 30),
            tm: (57.0, 60.0, 64.0),
            gc: (40.0, 60.0),
            gc_clamp: true,
            max_run: 4,
            max_hairpin_dg: -2.0,
            max_end_pair: 4,
            max_tm_diff: 3.0,
            flexible_ends: true,
            min_flank: 10,
            name: String::new(),
            fwd: TailForm::default(),
            rev: TailForm::default(),
            error: None,
            sets: Vec::new(),
            chosen: 0,
            designed_for: None,
        }
    }

    /// The target as 0-based half-open, from what is typed (1-based inclusive).
    fn target(&self) -> Result<(Option<usize>, Option<usize>), String> {
        let num = |s: &str, what: &str| -> Result<Option<usize>, String> {
            let t = s.trim();
            if t.is_empty() {
                return Ok(None);
            }
            t.parse::<usize>()
                .ok()
                .filter(|&n| n >= 1)
                .map(Some)
                .ok_or_else(|| format!("the target {what} must be a position from 1"))
        };
        let s = num(&self.start, "start")?;
        let e = num(&self.end, "end")?;
        Ok((s.map(|n| n - 1), e))
    }

    /// The `design-primers` request these choices describe.
    pub fn request(&self, add: bool) -> Result<ViewerRequest, String> {
        let (start, end) = self.target()?;
        let mutations: Vec<String> = self
            .mutations
            .lines()
            .flat_map(|l| l.split(','))
            .map(str::trim)
            .filter(|m| !m.is_empty())
            .map(str::to_string)
            .collect();
        Ok(ViewerRequest::DesignPrimers {
            start,
            end,
            mutations,
            len_min: Some(self.len.0),
            len_opt: Some(self.len.1),
            len_max: Some(self.len.2),
            tm_min: Some(self.tm.0),
            tm_opt: Some(self.tm.1),
            tm_max: Some(self.tm.2),
            gc_min: Some(self.gc.0),
            gc_max: Some(self.gc.1),
            no_gc_clamp: !self.gc_clamp,
            max_run: Some(self.max_run),
            max_hairpin_dg: Some(self.max_hairpin_dg),
            max_end_pair: Some(self.max_end_pair),
            max_tm_diff: Some(self.max_tm_diff),
            // Leaving `slack` out lets the verb widen the ends step by step; `0` is exact.
            slack: (!self.flexible_ends).then_some(0),
            min_flank: Some(self.min_flank),
            alternatives: Some(8),
            fwd_tail: TailForm::opt(&self.fwd.raw),
            rev_tail: TailForm::opt(&self.rev.raw),
            fwd_enzyme: TailForm::opt(&self.fwd.enzyme),
            rev_enzyme: TailForm::opt(&self.rev.enzyme),
            fwd_overhang: TailForm::opt(&self.fwd.overhang),
            rev_overhang: TailForm::opt(&self.rev.overhang),
            name: TailForm::opt(&self.name),
            add,
            set: add.then_some(self.chosen + 1),
            target: Target::active(),
        })
    }

    fn design(&mut self, run: Runner) {
        let req = match self.request(false) {
            Ok(r) => r,
            Err(e) => {
                self.error = Some(e);
                return;
            }
        };
        match run(req) {
            Ok(ViewerResponse::PrimersDesigned { sets, start, end, .. }) => {
                self.sets = sets;
                self.chosen = 0;
                self.designed_for = Some((start, end));
                self.error = None;
            }
            Ok(_) => self.error = Some("unexpected response".to_string()),
            Err(e) => {
                self.sets.clear();
                self.error = Some(e);
            }
        }
    }

    /// The chosen set as a tab-separated table, for the clipboard.
    fn table(&self) -> String {
        let Some(set) = self.sets.get(self.chosen) else {
            return String::new();
        };
        let mut out = String::from("name\trole\tsequence\ttail\tstart\tend\tlength\ttm\tgc\n");
        for p in &set.primers {
            out.push_str(&format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{:.1}\n",
                p.name,
                p.role,
                p.sequence,
                p.tail,
                p.start + 1,
                p.end,
                p.len,
                p.tm,
                p.gc
            ));
        }
        out
    }

    /// Draw the wizard. `selection` is the active document's selected range, if any.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner) -> Outcome {
        let mut outcome = Outcome::Keep;
        let mut open = true;
        let mut go = false;
        const BODY_H: f32 = 560.0;
        crate::modal::fixed(ctx, "Design Primers", egui::vec2(680.0, BODY_H + 70.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), BODY_H), |ui| {
                    crate::modal::scroll(ui, |ui| self.body(ui));
                });
                ui.separator();
                ui.horizontal(|ui| {
                    if ui
                        .button("Design")
                        .on_hover_text(
                            "Find primers that meet these characteristics and list the best sets (design-primers)",
                        )
                        .clicked()
                    {
                        go = true;
                    }
                    if ui
                        .add_enabled(!self.sets.is_empty(), egui::Button::new("Add to document"))
                        .on_hover_text(
                            "Put the chosen set on the sequence as primers, one undo step (design-primers --add --set)",
                        )
                        .clicked()
                    {
                        match self.request(true) {
                            Ok(r) => outcome = Outcome::Run(Box::new(r)),
                            Err(e) => self.error = Some(e),
                        }
                    }
                    if ui
                        .add_enabled(!self.sets.is_empty(), egui::Button::new("Copy"))
                        .on_hover_text("Copy the chosen set as a table (names, sequences, Tm, GC)")
                        .clicked()
                    {
                        ui.ctx().copy_text(self.table());
                    }
                    if ui
                        .button("Close")
                        .on_hover_text("Close without adding anything")
                        .clicked()
                    {
                        outcome = Outcome::Close;
                    }
                });
            });
        if go {
            self.design(run);
        }
        if !open && matches!(outcome, Outcome::Keep) {
            outcome = Outcome::Close;
        }
        outcome
    }

    fn body(&mut self, ui: &mut Ui) {
        ui.label(
            "Designs a forward and a reverse primer that amplify the target, with the \
             characteristics below. Leave the target blank for the whole sequence.",
        );
        ui.add_space(6.0);
        ui.label(RichText::new("Target").strong());
        ui.horizontal(|ui| {
            ui.label("From");
            ui.add(egui::TextEdit::singleline(&mut self.start).desired_width(70.0).hint_text("1"))
                .on_hover_text("First base to amplify, counting from 1 (blank: the start)");
            ui.label("to");
            ui.add(egui::TextEdit::singleline(&mut self.end).desired_width(70.0).hint_text("end"))
                .on_hover_text("Last base to amplify (blank: the end)");
            ui.checkbox(&mut self.flexible_ends, "Let the ends move outward")
                .on_hover_text(
                    "If no primer fits exactly at the target's ends, widen the product by up to 50 \
                     bases to find one (the notes say how far). Off: only the exact ends are used.",
                );
        });

        ui.add_space(6.0);
        egui::CollapsingHeader::new(RichText::new("Primer characteristics").strong())
            .default_open(true)
            .show(ui, |ui| self.characteristics(ui));
        egui::CollapsingHeader::new(RichText::new("Point mutations").strong())
            .default_open(false)
            .show(ui, |ui| {
                ui.weak(
                    "Built in by overlap-extension PCR: each change gets a pair of mutagenic primers \
                     that are exact reverse complements, and the result lists the fragments that join.",
                );
                ui.add(
                    egui::TextEdit::multiline(&mut self.mutations)
                        .desired_rows(3)
                        .desired_width(f32::INFINITY)
                        .hint_text("one per line:  A123G   120-125:ACGTAC   del120-125   ins120:ACG"),
                )
                .on_hover_text(
                    "A123G: base 123 is A (checked) and becomes G. 120-125:SEQ replaces those bases. \
                     del120-125 removes them. ins120:SEQ inserts after base 120. Positions count from 1.",
                );
                ui.horizontal(|ui| {
                    ui.label("Matched bases each side");
                    ui.add(egui::DragValue::new(&mut self.min_flank).range(8..=25))
                        .on_hover_text("The fewest bases of the original sequence on each side of a change in its mutagenic primers");
                });
            });
        egui::CollapsingHeader::new(RichText::new("Tails and overhangs").strong())
            .default_open(false)
            .show(ui, |ui| {
                ui.weak(
                    "Added to the 5' end of an outer primer: a sequence (an overlap with the \
                     neighbouring part for overlap extension or Gibson) and/or a restriction site. \
                     The oligo is the sequence, then the site, then what anneals; the Tm is of the \
                     annealing part only.",
                );
                tail_form(ui, "Forward", &mut self.fwd, "fwd");
                tail_form(ui, "Reverse", &mut self.rev, "rev");
                ui.horizontal(|ui| {
                    ui.label("Name primers");
                    ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(120.0).hint_text("pr"))
                        .on_hover_text("What the primers' names start with (pr gives pr_F and pr_R)");
                });
            });

        if let Some(e) = &self.error {
            ui.add_space(6.0);
            ui.colored_label(ui.visuals().error_fg_color, e);
        }
        if !self.sets.is_empty() {
            ui.add_space(8.0);
            ui.separator();
            self.results(ui);
        }
    }

    fn characteristics(&mut self, ui: &mut Ui) {
        egui::Grid::new("pd_chars").num_columns(4).spacing([10.0, 4.0]).show(ui, |ui| {
            ui.label("");
            ui.weak("lowest");
            ui.weak("best");
            ui.weak("highest");
            ui.end_row();
            ui.label("Length (bases)");
            ui.add(egui::DragValue::new(&mut self.len.0).range(10..=60))
                .on_hover_text("Shortest annealing part");
            ui.add(egui::DragValue::new(&mut self.len.1).range(10..=60))
                .on_hover_text("The length the search prefers");
            ui.add(egui::DragValue::new(&mut self.len.2).range(10..=60))
                .on_hover_text("Longest annealing part");
            ui.end_row();
            ui.label("Tm (\u{b0}C)");
            ui.add(egui::DragValue::new(&mut self.tm.0).range(40.0..=80.0).speed(0.2))
                .on_hover_text("Lowest melting temperature (nearest-neighbor)");
            ui.add(egui::DragValue::new(&mut self.tm.1).range(40.0..=80.0).speed(0.2))
                .on_hover_text("The melting temperature the search prefers");
            ui.add(egui::DragValue::new(&mut self.tm.2).range(40.0..=80.0).speed(0.2))
                .on_hover_text("Highest melting temperature");
            ui.end_row();
            ui.label("GC content (%)");
            ui.add(egui::DragValue::new(&mut self.gc.0).range(0.0..=100.0).speed(0.5))
                .on_hover_text("Lowest GC content");
            ui.label("");
            ui.add(egui::DragValue::new(&mut self.gc.1).range(0.0..=100.0).speed(0.5))
                .on_hover_text("Highest GC content");
            ui.end_row();
        });
        ui.checkbox(&mut self.gc_clamp, "GC clamp")
            .on_hover_text("Require a G or C at the 3' end, and no more than three G or C in its last five bases");
        egui::Grid::new("pd_limits").num_columns(2).spacing([10.0, 4.0]).show(ui, |ui| {
            ui.label("Longest run of one base");
            ui.add(egui::DragValue::new(&mut self.max_run).range(2..=10))
                .on_hover_text("Reject a primer with more of the same base in a row than this");
            ui.end_row();
            ui.label("Hairpin limit (kcal/mol)");
            ui.add(egui::DragValue::new(&mut self.max_hairpin_dg).range(-10.0..=0.0).speed(0.1))
                .on_hover_text("Reject a primer whose hairpin is more stable (more negative) than this");
            ui.end_row();
            ui.label("Longest 3' pairing");
            ui.add(egui::DragValue::new(&mut self.max_end_pair).range(2..=10))
                .on_hover_text("The longest stretch at a primer's 3' end that may pair with itself or the other primer");
            ui.end_row();
            ui.label("Largest Tm difference (\u{b0}C)");
            ui.add(egui::DragValue::new(&mut self.max_tm_diff).range(0.5..=10.0).speed(0.1))
                .on_hover_text("The most the two primers' Tm may differ");
            ui.end_row();
        });
    }

    fn results(&mut self, ui: &mut Ui) {
        ui.label(RichText::new("Results").strong());
        if let Some((s, e)) = self.designed_for {
            ui.weak(format!("{} sets for bases {}\u{2013}{}; best first.", self.sets.len(), s + 1, e));
        }
        for (i, set) in self.sets.iter().enumerate() {
            let f = &set.primers[0];
            let r = &set.primers[1];
            let product = set.fragments.last().map_or(0, |x| x.len);
            let label = format!(
                "Set {}: product {} bp, Tm {:.1} / {:.1}\u{b0}C",
                i + 1,
                product,
                f.tm,
                r.tm
            );
            if ui
                .radio_value(&mut self.chosen, i, label)
                .on_hover_text(format!("score {:.1} (lower is better)", set.score))
                .clicked()
            {}
        }
        let Some(set) = self.sets.get(self.chosen) else { return };
        ui.add_space(6.0);
        TableBuilder::new(ui)
            .striped(true)
            .id_salt("pd_primers")
            .max_scroll_height(200.0)
            .column(Column::auto())
            .column(Column::auto())
            .column(Column::remainder().clip(true))
            .column(Column::auto())
            .column(Column::auto())
            .column(Column::auto())
            .header(20.0, |mut h| {
                for t in ["Name", "Role", "Sequence 5\u{2192}3'", "Len", "Tm", "GC %"] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|mut body| {
                for p in &set.primers {
                    body.row(20.0, |mut row| {
                        row.col(|ui| {
                            ui.label(&p.name);
                        });
                        row.col(|ui| {
                            ui.label(&p.role);
                        });
                        row.col(|ui| {
                            // the tail first, in a lighter weight, then what anneals
                            let tail = &p.tail;
                            let rest = &p.sequence[tail.len()..];
                            let mut job = egui::text::LayoutJob::default();
                            let mono = egui::FontId::monospace(12.0);
                            let weak = ui.visuals().weak_text_color();
                            let strong = ui.visuals().text_color();
                            job.append(tail, 0.0, egui::TextFormat::simple(mono.clone(), weak));
                            job.append(rest, 0.0, egui::TextFormat::simple(mono, strong));
                            ui.label(job).on_hover_text(if tail.is_empty() {
                                "All of it anneals".to_string()
                            } else {
                                format!("The first {} bases are a tail and do not anneal", tail.len())
                            });
                        });
                        row.col(|ui| {
                            ui.label(p.len.to_string());
                        });
                        row.col(|ui| {
                            ui.label(format!("{:.1}", p.tm));
                        });
                        row.col(|ui| {
                            ui.label(format!("{:.0}", p.gc));
                        });
                    });
                }
            });
        ui.add_space(4.0);
        for f in &set.fragments {
            ui.label(format!("{}: {} bp (template {}\u{2013}{})", f.name, f.len, f.start + 1, f.end));
        }
        for n in &set.notes {
            ui.colored_label(ui.visuals().warn_fg_color, n);
        }
    }
}

/// One outer primer's tail controls: a raw sequence, and a restriction site by enzyme name
/// (with the overhang a Type IIs enzyme needs).
fn tail_form(ui: &mut Ui, label: &str, t: &mut TailForm, salt: &str) {
    ui.horizontal(|ui| {
        ui.label(format!("{label} tail"));
        ui.add(
            egui::TextEdit::singleline(&mut t.raw)
                .id_salt(format!("pd_{salt}_raw"))
                .desired_width(180.0)
                .hint_text("5'\u{2192}3', e.g. an overlap"),
        )
        .on_hover_text("A sequence to put at the very 5' end of this primer (A, C, G, T)");
        ui.label("site");
        ui.add(
            egui::TextEdit::singleline(&mut t.enzyme)
                .id_salt(format!("pd_{salt}_enz"))
                .desired_width(90.0)
                .hint_text("enzyme"),
        )
        .on_hover_text("A restriction enzyme whose site goes in the tail, such as EcoRI or BsaI");
        let spec = enzyme_catalog()
            .into_iter()
            .find(|e| e.name.eq_ignore_ascii_case(t.enzyme.trim()));
        match spec {
            Some(e) if e.type_iis && e.overhang_len.is_some() => {
                ui.add(
                    egui::TextEdit::singleline(&mut t.overhang)
                        .id_salt(format!("pd_{salt}_oh"))
                        .desired_width(60.0)
                        .hint_text(format!("{} nt", e.overhang_len.unwrap_or(0))),
                )
                .on_hover_text("The overhang this Type IIs enzyme leaves: you choose its bases");
            }
            None if !t.enzyme.trim().is_empty() => {
                ui.colored_label(ui.visuals().error_fg_color, "unknown enzyme");
            }
            _ => {}
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_selection_becomes_the_typed_target_and_blank_means_everything() {
        let d = PrimerDesignDialog::new(Some((99, 300)));
        assert_eq!((d.start.as_str(), d.end.as_str()), ("100", "300"));
        let ViewerRequest::DesignPrimers { start, end, add, set, .. } = d.request(false).unwrap() else {
            panic!()
        };
        assert_eq!((start, end, add, set), (Some(99), Some(300), false, None));
        let whole = PrimerDesignDialog::new(None);
        let ViewerRequest::DesignPrimers { start, end, .. } = whole.request(false).unwrap() else { panic!() };
        assert_eq!((start, end), (None, None));
    }

    #[test]
    fn the_choices_ride_the_request_and_adding_names_the_chosen_set() {
        let mut d = PrimerDesignDialog::new(None);
        d.tm = (55.0, 58.0, 62.0);
        d.gc_clamp = false;
        d.mutations = "A10G\n del20-22, ins30:ACG ".into();
        d.fwd.raw = " ggg ".into();
        d.rev.enzyme = "BsaI".into();
        d.rev.overhang = "ACGT".into();
        d.chosen = 2;
        let ViewerRequest::DesignPrimers {
            tm_min, tm_max, no_gc_clamp, mutations, fwd_tail, rev_enzyme, rev_overhang, add, set, slack, ..
        } = d.request(true).unwrap()
        else {
            panic!()
        };
        assert_eq!((tm_min, tm_max, no_gc_clamp), (Some(55.0), Some(62.0), true));
        assert_eq!(mutations, vec!["A10G", "del20-22", "ins30:ACG"]);
        assert_eq!(fwd_tail.as_deref(), Some("ggg"));
        assert_eq!((rev_enzyme.as_deref(), rev_overhang.as_deref()), (Some("BsaI"), Some("ACGT")));
        assert_eq!((add, set), (true, Some(3)), "sets are counted from 1");
        assert_eq!(slack, None, "ends may move unless switched off");
        d.flexible_ends = false;
        let ViewerRequest::DesignPrimers { slack, .. } = d.request(false).unwrap() else { panic!() };
        assert_eq!(slack, Some(0));
    }

    #[test]
    fn a_bad_target_is_reported_and_the_wizard_draws() {
        let mut d = PrimerDesignDialog::new(None);
        d.start = "abc".into();
        assert!(d.request(false).is_err());
        let ctx = egui::Context::default();
        let mut run = |_req: ViewerRequest| -> Result<ViewerResponse, String> { Err("no primer fits".into()) };
        for k in 0..3 {
            let input = egui::RawInput {
                time: Some(f64::from(k) * 0.1),
                ..Default::default()
            };
            let _ = ctx.run(input, |ctx| {
                assert!(matches!(d.show(ctx, &mut run), Outcome::Keep));
            });
        }
        d.start.clear();
        d.design(&mut run);
        assert_eq!(d.error.as_deref(), Some("no primer fits"));
    }
}
