//! **File → Open from UniProt…** and **File → Open from NCBI…**: type an accession, or search by
//! name, and get the sequence as a new document.
//!
//! One dialog for both sources. An accession is looked up with `seqforge_session::uniprot::fetch`
//! / `seqforge_session::ncbi::fetch` (what the `uniprot-open` and `ncbi-open` verbs run); words
//! that are not an accession are searched for (`seqforge_session::record_search`, the
//! `record-search` verb), optionally within one species, and the matches are listed to pick from.
//! An accession that turns out not to exist is searched for too. Both are network calls, so they
//! run on a thread and the dialog polls for the answer. A found sequence is opened through
//! `AppCommand::OpenFetched`; anything else (no match, no connection) is shown in the dialog.
//! Neither source needs an account.

use std::sync::mpsc::{Receiver, TryRecvError, channel};

use egui::{Key, RichText};
use seqforge_session::benchling::Fetched;
use seqforge_session::ncbi::Db;
use seqforge_session::settings::BenchlingSettings;

use crate::command::AppCommand;
use crate::record_search_ui::{SearchPanel, SpeciesPick};

/// Where the sequence comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Source {
    Uniprot,
    Ncbi,
}

impl Source {
    fn title(self) -> &'static str {
        match self {
            Self::Uniprot => "Open from UniProt",
            Self::Ncbi => "Open from NCBI",
        }
    }

    fn hint(self) -> &'static str {
        match self {
            Self::Uniprot => "accession (P00533) or words (EGFR human)",
            Self::Ncbi => "accession (NM_005228.5) or words (EGFR mRNA)",
        }
    }

    fn tooltip(self) -> &'static str {
        match self {
            Self::Uniprot => {
                "A UniProt accession (P00533), an isoform (P00533-2) or an entry name (EGFR_HUMAN) opens it; \
                 anything else is searched for by name, gene or description"
            }
            Self::Ncbi => {
                "An NCBI accession, with or without its version, opens that GenBank / RefSeq record; \
                 anything else is searched for by name or description"
            }
        }
    }

    /// The source's name in the `record-search` verb.
    fn verb_source(self) -> &'static str {
        match self {
            Self::Uniprot => "uniprot",
            Self::Ncbi => "ncbi",
        }
    }

    fn verb(self) -> &'static str {
        match self {
            Self::Uniprot => "uniprot-open",
            Self::Ncbi => "ncbi-open",
        }
    }
}

/// The dialog's state.
pub struct AccessionDialog {
    pub source: Source,
    /// The accession or words being typed.
    pub id: String,
    /// NCBI only: which database to look in.
    pub db: Db,
    /// The species a search is limited to.
    pub species: SpeciesPick,
    /// The matches of the last search.
    panel: SearchPanel,
    /// Why the last lookup failed.
    error: Option<String>,
    /// The lookup in flight.
    pending: Option<Receiver<Result<Fetched, String>>>,
    /// Whether the lookup in flight was of typed text that looked like an accession, so that a
    /// miss turns into a search instead of an error.
    search_on_miss: bool,
    /// The words of the search to run once the dialog is next drawn.
    search_now: Option<String>,
    /// Focus the field on the first frame.
    focused: bool,
}

impl AccessionDialog {
    pub fn new(source: Source) -> Self {
        Self {
            source,
            id: String::new(),
            db: Db::Auto,
            species: SpeciesPick::default(),
            panel: SearchPanel::default(),
            error: None,
            pending: None,
            search_on_miss: false,
            search_now: None,
            focused: false,
        }
    }

    /// Whether a lookup or a search is running.
    fn busy(&self) -> bool {
        self.pending.is_some() || self.panel.busy()
    }

    /// Act on what is typed: open it if it is an accession, search for it if it is words (a no-op
    /// while something runs or the field is empty).
    pub fn start(&mut self) {
        let text = self.id.trim().to_string();
        if self.busy() || text.is_empty() {
            return;
        }
        if seqforge_session::record_search::looks_like_id(self.source.verb_source(), &text) {
            self.fetch(text, self.db, true);
        } else {
            self.search(&text);
        }
    }

    /// Search for `text` now (the typed words, whatever they look like).
    fn search(&mut self, text: &str) {
        let db = (self.source == Source::Ncbi).then(|| db_name(self.db).to_string());
        self.error = None;
        self.panel.start(self.source.verb_source(), text, self.species.organism(), db, &BenchlingSettings::default());
    }

    /// Open the highlighted match: fetch its accession from the database it was found in.
    fn open_chosen(&mut self) {
        if self.busy() {
            return;
        }
        let Some(hit) = self.panel.chosen() else { return };
        let db = if hit.molecule == "protein" { Db::Protein } else { Db::Nucleotide };
        let id = hit.id.clone();
        self.fetch(id, db, false);
    }

    /// Start the lookup of `id` on a thread. With `search_on_miss`, "cannot find item" becomes a
    /// search for the typed text instead of an error.
    fn fetch(&mut self, id: String, db: Db, search_on_miss: bool) {
        if self.pending.is_some() || id.trim().is_empty() {
            return;
        }
        let (tx, rx) = channel();
        let source = self.source;
        std::thread::spawn(move || {
            let found = match source {
                Source::Uniprot => seqforge_session::uniprot::fetch(&id),
                Source::Ncbi => seqforge_session::ncbi::fetch(&id, db),
            };
            let _ = tx.send(found.map_err(|e| {
                let text = e.to_string();
                text.strip_prefix("invalid input: ").map_or(text.clone(), str::to_string)
            }));
        });
        self.error = None;
        self.search_on_miss = search_on_miss;
        self.pending = Some(rx);
    }

    /// Collect the lookup's answer if it has come: the sequence to open, or the error to show.
    fn poll(&mut self) -> Option<Fetched> {
        self.panel.poll();
        let rx = self.pending.as_ref()?;
        let answer = match rx.try_recv() {
            Ok(a) => a,
            Err(TryRecvError::Empty) => return None,
            Err(TryRecvError::Disconnected) => Err("the lookup stopped unexpectedly".to_string()),
        };
        self.pending = None;
        match answer {
            Ok(f) => Some(f),
            Err(e) => {
                // Typed text that looked like an accession but is not one: maybe it was a name.
                if std::mem::take(&mut self.search_on_miss) && e.contains("cannot find item") {
                    self.search_now = Some(self.id.trim().to_string());
                } else {
                    self.error = Some(e);
                }
                None
            }
        }
    }

    /// Draw the dialog. Returns `false` once it should close (opened or cancelled).
    pub fn show(&mut self, ctx: &egui::Context, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(found) = self.poll() {
            cmds.push(AppCommand::OpenFetched(Box::new(found)));
            return false;
        }
        if let Some(text) = self.search_now.take() {
            self.search(&text);
        }
        let busy = self.busy();
        if busy {
            ctx.request_repaint_after(std::time::Duration::from_millis(100));
        }
        let mut open = true;
        let mut go = false;
        let mut search_only = false;
        let mut open_hit = None;
        let mut cancel = false;
        crate::modal::fixed(ctx, self.source.title(), egui::vec2(600.0, 440.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.label(RichText::new("Accession, or search by name").strong());
                ui.add_space(2.0);
                ui.horizontal(|ui| {
                    let edit = ui
                        .add_enabled(
                            !busy,
                            egui::TextEdit::singleline(&mut self.id).hint_text(self.source.hint()).desired_width(380.0),
                        )
                        .on_hover_text(self.source.tooltip());
                    if !self.focused {
                        edit.request_focus();
                        self.focused = true;
                    }
                    if edit.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                        go = true;
                    }
                    if ui
                        .add_enabled(!busy && !self.id.trim().is_empty(), egui::Button::new("Search"))
                        .on_hover_text("Search by name, gene or description even if the text looks like an accession (the record-search verb)")
                        .clicked()
                    {
                        search_only = true;
                    }
                });
                ui.add_space(4.0);
                self.species.ui(ui, !busy);
                if self.source == Source::Ncbi {
                    ui.add_space(2.0);
                    ui.horizontal(|ui| {
                        ui.label("Look in");
                        for (db, label, tip) in [
                            (Db::Auto, "Either", "Try the nucleotide database, then the protein one (a search lists both)"),
                            (Db::Nucleotide, "Nucleotide", "GenBank / RefSeq DNA and RNA records, with their annotations"),
                            (Db::Protein, "Protein", "GenPept / RefSeq protein records"),
                        ] {
                            if ui.add_enabled(!busy, egui::RadioButton::new(self.db == db, label)).on_hover_text(tip).clicked() {
                                self.db = db;
                            }
                        }
                    });
                }
                ui.add_space(6.0);
                if self.pending.is_some() {
                    ui.weak("Looking it up\u{2026}");
                }
                if let Some(e) = &self.error {
                    ui.colored_label(ui.visuals().error_fg_color, e);
                }
                open_hit = self.panel.ui(ui);
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    let chosen = self.panel.chosen().is_some();
                    let label = if chosen { "Open selected" } else { "Open" };
                    if ui
                        .add_enabled(!busy && (chosen || !self.id.trim().is_empty()), egui::Button::new(label))
                        .on_hover_text(format!(
                            "Fetch the sequence and open it as a new document (Enter; the {} verb). \
                             With a match highlighted in the list, opens that one",
                            self.source.verb()
                        ))
                        .clicked()
                    {
                        if chosen {
                            open_hit = self.panel.selected;
                        } else {
                            go = true;
                        }
                    }
                    if ui.button("Cancel").on_hover_text("Close without fetching (Escape)").clicked() {
                        cancel = true;
                    }
                });
                if ui.input(|i| i.key_pressed(Key::Escape)) {
                    cancel = true;
                }
            });
        if let Some(i) = open_hit {
            self.panel.selected = Some(i);
            self.open_chosen();
        } else if search_only {
            let text = self.id.trim().to_string();
            self.search(&text);
        } else if go {
            self.start();
        }
        open && !cancel
    }
}

/// A database as the `record-search` verb names it.
fn db_name(db: Db) -> &'static str {
    match db {
        Db::Auto => "auto",
        Db::Nucleotide => "nucleotide",
        Db::Protein => "protein",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn finish(d: &mut AccessionDialog) {
        for _ in 0..300 {
            if d.poll().is_some() || !d.busy() {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
    }

    #[test]
    fn nothing_is_looked_up_for_an_empty_accession() {
        for source in [Source::Uniprot, Source::Ncbi] {
            let mut d = AccessionDialog::new(source);
            d.start();
            assert!(!d.busy());
        }
    }

    #[test]
    fn a_bad_accession_ends_as_a_message_in_the_dialog() {
        // Refused before any network call.
        for source in [Source::Uniprot, Source::Ncbi] {
            let mut d = AccessionDialog::new(source);
            d.fetch("not an accession!".into(), Db::Auto, false);
            finish(&mut d);
            assert!(d.pending.is_none());
            assert!(d.error.as_deref().is_some_and(|e| e.contains("is not")), "{:?}", d.error);
        }
    }

    #[test]
    fn the_dialogs_draw_and_close_on_cancel() {
        let ctx = egui::Context::default();
        for source in [Source::Uniprot, Source::Ncbi] {
            let mut d = AccessionDialog::new(source);
            let mut cmds = Vec::new();
            let mut open = true;
            for _ in 0..4 {
                let _ = ctx.run(Default::default(), |ctx| open = d.show(ctx, &mut cmds));
            }
            assert!(open && cmds.is_empty());
        }
    }
}
