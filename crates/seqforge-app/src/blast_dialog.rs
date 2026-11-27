//! **Tools → BLAST…**: choose a search of NCBI's public databases with the open sequence (or its
//! selection), optionally limited to an organism, and start it. The search then runs in its own
//! tab (see `blast_tab`), so this dialog closes at once and the program stays usable while NCBI
//! works.
//!
//! The search is `seqforge_session::blast::run` (what the `blast` verb runs). It goes to NCBI over
//! the internet, so the dialog says so in a warning and will not start until it is told the
//! sequence may be sent (the verb's `--public-ok`).

use egui::{RichText, Ui};
use seqforge_core::Molecule;
use seqforge_session::blast::{self, Args};

use crate::blast_tab::BlastJob;

/// What the dialog wants done after a frame.
pub enum Next {
    /// Keep showing it.
    Keep,
    /// Close it.
    Close,
    /// Close it and run this search in a tab.
    Launch(Box<BlastJob>),
}

/// How the organism limit is chosen.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Organism {
    Any,
    /// An entry of `COMMON_ORGANISMS`.
    Common(usize),
    /// Typed: a name or a taxon id.
    Other,
}

pub struct BlastDialog {
    name: String,
    molecule: Molecule,
    text: Vec<u8>,
    /// The selected stretch of the document, 0-based, end exclusive.
    selection: Option<(usize, usize)>,
    use_selection: bool,
    program: String,
    database: String,
    organism: Organism,
    other_organism: String,
    evalue: String,
    max_hits: usize,
    /// The user's confirmation that the sequence may go to NCBI.
    public_ok: bool,
    error: Option<String>,
}

impl BlastDialog {
    /// A dialog for the document `name` holding `text`; a selection is searched by default.
    pub fn new(name: String, molecule: Molecule, text: Vec<u8>, selection: Option<(usize, usize)>) -> Self {
        let program = blast::default_program(molecule).to_string();
        let database = blast::default_database(&program).to_string();
        Self {
            name,
            molecule,
            text,
            selection,
            use_selection: selection.is_some(),
            program,
            database,
            organism: Organism::Any,
            other_organism: String::new(),
            evalue: "10".into(),
            max_hits: 50,
            public_ok: false,
            error: None,
        }
    }

    /// The programs a query of this document's kind can use.
    fn programs(&self) -> [&'static str; 2] {
        if self.molecule.is_protein() { ["blastp", "tblastn"] } else { ["blastn", "blastx"] }
    }

    /// The databases the chosen program searches.
    fn databases(&self) -> &'static [(&'static str, &'static str)] {
        if blast::database_is_protein(&self.program) { blast::PROTEIN_DATABASES } else { blast::NUCLEOTIDE_DATABASES }
    }

    /// Choose a program; the database follows when it is of the other kind.
    fn set_program(&mut self, program: &str) {
        self.program = program.to_string();
        if !self.databases().iter().any(|(n, _)| *n == self.database) {
            self.database = blast::default_database(&self.program).to_string();
        }
    }

    /// The organism limit as the verb takes it.
    fn organism_name(&self) -> Option<String> {
        match self.organism {
            Organism::Any => None,
            Organism::Common(i) => blast::COMMON_ORGANISMS.get(i).map(|(_, name)| name.to_string()),
            Organism::Other => Some(self.other_organism.trim().to_string()).filter(|o| !o.is_empty()),
        }
    }

    /// The `blast` verb's options for what is chosen.
    fn args(&self) -> Result<Args, String> {
        let evalue = self.evalue.trim().parse::<f64>().map_err(|_| format!("{:?} is not an E-value", self.evalue))?;
        let range = self.selection.filter(|_| self.use_selection);
        Ok(Args {
            program: Some(self.program.clone()),
            database: Some(self.database.clone()),
            organism: self.organism_name(),
            evalue: Some(evalue),
            max_hits: Some(self.max_hits),
            start: range.map(|r| r.0),
            end: range.map(|r| r.1),
            public_ok: self.public_ok,
        })
    }

    /// Whether the search may be started.
    fn can_run(&self) -> bool {
        self.public_ok
    }

    /// The tab's title and summary for the choices made.
    fn describe(&self) -> (String, String) {
        let part = match self.selection.filter(|_| self.use_selection) {
            Some((s, e)) => format!("{} {}\u{2013}{}", self.name, s + 1, e),
            None => self.name.clone(),
        };
        let organism = self.organism_name().map_or(String::new(), |o| format!(", {o} only"));
        (part, format!("{} against {}{organism}", self.program, self.database))
    }

    /// Build the search for what is chosen, or say what is wrong with it.
    fn launch(&mut self) -> Option<Box<BlastJob>> {
        if !self.can_run() {
            return None;
        }
        let prepared = self.args().and_then(|a| {
            blast::prepare_text(&self.text, self.molecule, &a).map_err(|e| {
                let text = e.to_string();
                text.strip_prefix("invalid input: ").map_or(text.clone(), str::to_string)
            })
        });
        match prepared {
            Ok(p) => {
                let (title, summary) = self.describe();
                Some(Box::new(BlastJob::start(title, summary, p)))
            }
            Err(e) => {
                self.error = Some(e);
                None
            }
        }
    }

    /// Draw the dialog.
    pub fn show(&mut self, ctx: &egui::Context) -> Next {
        let mut open = true;
        let mut close = false;
        let mut launch = false;
        crate::modal::fixed(ctx, "BLAST at NCBI", egui::vec2(640.0, 460.0)).open(&mut open).show(ctx, |ui| {
            self.warning(ui);
            ui.add_space(6.0);
            self.form(ui);
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                let run = ui.add_enabled(self.can_run(), egui::Button::new("Search NCBI")).on_hover_text(if self.public_ok {
                    "Send the sequence to NCBI. The search runs in its own tab, so you can keep working (the blast verb)"
                } else {
                    "Confirm above that the sequence is public first"
                });
                if run.clicked() {
                    launch = true;
                }
                if ui.button("Cancel").on_hover_text("Close without searching (Escape)").clicked() {
                    close = true;
                }
            });
            if let Some(e) = &self.error {
                ui.colored_label(ui.visuals().error_fg_color, e);
            }
            if ui.input(|i| i.key_pressed(egui::Key::Escape)) {
                close = true;
            }
        });
        if launch && let Some(job) = self.launch() {
            return Next::Launch(job);
        }
        if open && !close { Next::Keep } else { Next::Close }
    }

    /// The warning that the sequence leaves the computer, and the confirmation it needs.
    fn warning(&mut self, ui: &mut Ui) {
        let warn = ui.visuals().warn_fg_color;
        egui::Frame::group(ui.style()).stroke(egui::Stroke::new(1.0, warn)).show(ui, |ui| {
            ui.label(RichText::new("\u{26A0} This sends your sequence to NCBI").strong().color(warn));
            ui.label(
                "BLAST runs on NCBI's public servers: the sequence leaves this computer over the internet and \
                 may be logged there. Do not search confidential or proprietary sequences (antibodies, \
                 constructs, anything under IP).",
            );
            ui.checkbox(&mut self.public_ok, "This sequence is public: it is fine to send it to NCBI")
                .on_hover_text("Required to search. The blast verb asks for the same confirmation as --public-ok");
        });
    }

    fn form(&mut self, ui: &mut Ui) {
        egui::Grid::new("blast_form").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            ui.label("Query");
            ui.horizontal(|ui| {
                let (len, label) = match (self.selection, self.use_selection) {
                    (Some((s, e)), true) => (e - s, format!("selection {}\u{2013}{}", s + 1, e)),
                    _ => (self.text.len(), "whole sequence".to_string()),
                };
                ui.label(format!("{} \u{2014} {label}, {len} {}", self.name, if self.molecule.is_protein() { "aa" } else { "bp" }));
                if let Some((s, e)) = self.selection {
                    let mut on = self.use_selection;
                    if ui
                        .checkbox(&mut on, "selection only")
                        .on_hover_text(format!("Search only the selected stretch ({}\u{2013}{}) instead of the whole sequence (--start / --end)", s + 1, e))
                        .changed()
                    {
                        self.use_selection = on;
                    }
                }
            });
            ui.end_row();

            ui.label("Program");
            ui.horizontal(|ui| {
                for p in self.programs() {
                    if ui
                        .radio(self.program == p, p)
                        .on_hover_text(match p {
                            "blastp" => "Protein query against a protein database",
                            "tblastn" => "Protein query against a nucleotide database, translated in all six frames",
                            "blastn" => "DNA query against a nucleotide database",
                            _ => "DNA query, translated in all six frames, against a protein database",
                        })
                        .clicked()
                    {
                        self.set_program(p);
                    }
                }
            });
            ui.end_row();

            ui.label("Database");
            egui::ComboBox::from_id_salt("blast_database")
                .width(360.0)
                .selected_text(
                    self.databases()
                        .iter()
                        .find(|(n, _)| *n == self.database)
                        .map_or(self.database.clone(), |(n, d)| format!("{d} ({n})")),
                )
                .show_ui(ui, |ui| {
                    let f = crate::combo_filter::filter_box(ui, self.databases().len());
                    for (name, what) in self.databases() {
                        if !crate::combo_filter::matches(&f, &format!("{what} ({name})")) {
                            continue;
                        }
                        if ui.selectable_label(self.database == *name, format!("{what} ({name})")).clicked() {
                            self.database = name.to_string();
                        }
                    }
                })
                .response
                .on_hover_text("The NCBI database to search (--database)");
            ui.end_row();

            ui.label("Organism");
            ui.horizontal(|ui| {
                let selected = match self.organism {
                    Organism::Any => "Any organism".to_string(),
                    Organism::Common(i) => blast::COMMON_ORGANISMS.get(i).map_or("?".into(), |(l, n)| format!("{l} ({n})")),
                    Organism::Other => "Other\u{2026}".to_string(),
                };
                egui::ComboBox::from_id_salt("blast_organism")
                    .width(240.0)
                    .selected_text(selected)
                    .show_ui(ui, |ui| {
                        if ui.selectable_label(self.organism == Organism::Any, "Any organism").clicked() {
                            self.organism = Organism::Any;
                        }
                        let f = crate::combo_filter::filter_box(ui, blast::COMMON_ORGANISMS.len());
                        for (i, (label, name)) in blast::COMMON_ORGANISMS.iter().enumerate() {
                            if !crate::combo_filter::matches(&f, &format!("{label} ({name})")) {
                                continue;
                            }
                            if ui.selectable_label(self.organism == Organism::Common(i), format!("{label} ({name})")).clicked() {
                                self.organism = Organism::Common(i);
                            }
                        }
                        if ui.selectable_label(self.organism == Organism::Other, "Other\u{2026}").clicked() {
                            self.organism = Organism::Other;
                        }
                    })
                    .response
                    .on_hover_text("Limit the hits to one organism (--organism)");
                if self.organism == Organism::Other {
                    ui.add(egui::TextEdit::singleline(&mut self.other_organism).hint_text("a name or taxon id, e.g. 9606").desired_width(200.0))
                        .on_hover_text("A species or group name (Homo sapiens, Primates) or an NCBI taxon id (9606, txid9606)");
                }
            });
            ui.end_row();

            ui.label("Report");
            ui.horizontal(|ui| {
                ui.label("E-value \u{2264}");
                ui.add(egui::TextEdit::singleline(&mut self.evalue).desired_width(60.0))
                    .on_hover_text("Report hits at or below this E-value; smaller is stricter (NCBI's default is 10; --evalue)");
                ui.label("at most");
                ui.add(egui::DragValue::new(&mut self.max_hits).range(1..=500).speed(1.0))
                    .on_hover_text("The most hits to list (--max-hits)");
                ui.label("hits");
            });
            ui.end_row();
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn protein() -> BlastDialog {
        BlastDialog::new("mAb".into(), Molecule::Protein, b"EVQLVESGGGLVQPGG".to_vec(), None)
    }

    #[test]
    fn nothing_is_sent_until_the_user_confirms_the_sequence_is_public() {
        let mut d = protein();
        assert!(!d.can_run());
        assert!(d.launch().is_none() && d.error.is_none(), "a no-op without the confirmation");
        // The verb's own refusal is the same rule.
        let a = d.args().unwrap();
        assert!(blast::prepare_text(&d.text, d.molecule, &a).unwrap_err().to_string().contains("--public-ok"));
    }

    #[test]
    fn the_choices_become_the_verbs_options() {
        let mut d = BlastDialog::new("p".into(), Molecule::Protein, b"MKVLAAGIVGLL".to_vec(), Some((2, 8)));
        d.public_ok = true;
        d.organism = Organism::Common(0);
        d.evalue = "0.001".into();
        d.max_hits = 20;
        d.set_program("blastp");
        d.database = "swissprot".into();
        let a = d.args().unwrap();
        assert_eq!(
            (a.program.as_deref(), a.database.as_deref(), a.organism.as_deref(), a.evalue, a.max_hits, a.start, a.end),
            (Some("blastp"), Some("swissprot"), Some("Homo sapiens"), Some(0.001), Some(20), Some(2), Some(8))
        );
        let p = blast::prepare_text(&d.text, d.molecule, &a).unwrap();
        assert_eq!(p.query, b"VLAAGI");
        assert_eq!(p.params.entrez_query.as_deref(), Some("\"Homo sapiens\"[Organism]"));
        // What the tab is called.
        assert_eq!(d.describe(), ("p 3\u{2013}8".to_string(), "blastp against swissprot, Homo sapiens only".to_string()));
        // The whole sequence when the selection is switched off; a typed organism; a bad E-value.
        d.use_selection = false;
        d.organism = Organism::Other;
        d.other_organism = " txid9606 ".into();
        let a = d.args().unwrap();
        assert_eq!((a.start, a.end, a.organism.as_deref()), (None, None, Some("txid9606")));
        assert_eq!(d.describe().0, "p");
        d.evalue = "lots".into();
        assert!(d.args().is_err());
        assert!(d.launch().is_none() && d.error.as_deref().is_some_and(|e| e.contains("not an E-value")));
    }

    #[test]
    fn the_program_decides_which_databases_are_offered() {
        let mut d = protein();
        assert_eq!((d.program.as_str(), d.database.as_str()), ("blastp", "nr"));
        d.set_program("tblastn");
        assert_eq!(d.database, "core_nt", "a nucleotide database follows");
        d.set_program("blastp");
        assert_eq!(d.database, "nr");
        let dna = BlastDialog::new("d".into(), Molecule::Dna, b"ATGAAACCC".to_vec(), None);
        assert_eq!((dna.program.as_str(), dna.programs()), ("blastn", ["blastn", "blastx"]));
    }

    #[test]
    fn the_dialog_draws_and_keeps_open_until_told_otherwise() {
        let ctx = egui::Context::default();
        let mut d = protein();
        let mut last = Next::Keep;
        for _ in 0..4 {
            let _ = ctx.run(Default::default(), |ctx| last = d.show(ctx));
        }
        assert!(matches!(last, Next::Keep));
    }
}
