//! The search half of **File → Open from UniProt / NCBI / Benchling…**: a species picker and a list
//! of matches, shared by [`crate::accession_dialog`] and [`crate::benchling_dialog`].
//!
//! The search is `seqforge_session::record_search::search` (what the `record-search` verb runs).
//! It is a network call, so it runs on a thread and the dialog polls for the answer. Opening a
//! match is the ordinary fetch of its ID (`uniprot-open`, `ncbi-open`, `benchling-open`), which
//! the dialog does.

use std::sync::mpsc::{Receiver, TryRecvError, channel};

use egui::Ui;
use seqforge_core::RecordMatchInfo;
use seqforge_session::record_search::{self, COMMON_SPECIES};
use seqforge_session::settings::BenchlingSettings;

/// The species a search is limited to.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum SpeciesChoice {
    #[default]
    Any,
    /// An index into [`COMMON_SPECIES`].
    Common(usize),
    /// A taxon ID or a name typed by the user.
    Other,
}

/// The species picker's state.
#[derive(Debug, Clone, Default)]
pub struct SpeciesPick {
    pub choice: SpeciesChoice,
    /// The taxon ID or name typed when the choice is [`SpeciesChoice::Other`].
    pub other: String,
}

impl SpeciesPick {
    /// What to pass as the search's `organism`: a taxon ID for a common species, the typed text
    /// for another, nothing for any species.
    pub fn organism(&self) -> Option<String> {
        match self.choice {
            SpeciesChoice::Any => None,
            SpeciesChoice::Common(i) => COMMON_SPECIES.get(i).map(|(_, _, id)| id.to_string()),
            SpeciesChoice::Other => Some(self.other.trim().to_string()).filter(|t| !t.is_empty()),
        }
    }

    fn label(&self) -> String {
        match self.choice {
            SpeciesChoice::Any => "Any species".to_string(),
            SpeciesChoice::Common(i) => COMMON_SPECIES.get(i).map_or("Any species".to_string(), |(name, _, _)| name.to_string()),
            SpeciesChoice::Other => "Other\u{2026}".to_string(),
        }
    }

    /// Draw the drop-down (and, for "Other", the box for a taxon ID).
    pub fn ui(&mut self, ui: &mut Ui, enabled: bool) {
        ui.add_enabled_ui(enabled, |ui| {
            ui.horizontal(|ui| {
                ui.label("Species");
                egui::ComboBox::from_id_salt("record_search_species")
                    .selected_text(self.label())
                    .show_ui(ui, |ui| {
                        ui.selectable_value(&mut self.choice, SpeciesChoice::Any, "Any species");
                        for (i, (name, latin, id)) in COMMON_SPECIES.iter().enumerate() {
                            ui.selectable_value(&mut self.choice, SpeciesChoice::Common(i), format!("{name} ({latin}, {id})"));
                        }
                        ui.selectable_value(&mut self.choice, SpeciesChoice::Other, "Other (taxon ID or name)\u{2026}");
                    })
                    .response
                    .on_hover_text("Only list matches from this species (a taxon includes its strains and subspecies)");
                if self.choice == SpeciesChoice::Other {
                    ui.add(egui::TextEdit::singleline(&mut self.other).hint_text("taxon ID, e.g. 9606").desired_width(150.0))
                        .on_hover_text("An NCBI taxon ID (9606, txid10090) or a species name");
                }
            });
        });
    }
}

/// The matches of the last search, and the search in flight.
#[derive(Default)]
pub struct SearchPanel {
    /// The matches, best first.
    pub hits: Vec<RecordMatchInfo>,
    /// The highlighted match.
    pub selected: Option<usize>,
    /// Whether a search has finished (an empty list then means "nothing found").
    pub searched: bool,
    /// Why the last search failed.
    pub error: Option<String>,
    /// The search in flight.
    pending: Option<Receiver<Result<Vec<RecordMatchInfo>, String>>>,
}

impl SearchPanel {
    pub fn busy(&self) -> bool {
        self.pending.is_some()
    }

    /// Start a search on a thread (a no-op while one runs). `source` is `uniprot`, `ncbi` or
    /// `benchling`; `organism` and `db` are the verb's arguments of those names.
    pub fn start(&mut self, source: &str, query: &str, organism: Option<String>, db: Option<String>, benchling: &BenchlingSettings) {
        if self.pending.is_some() || query.trim().is_empty() {
            return;
        }
        let (tx, rx) = channel();
        let (source, query, settings) = (source.to_string(), query.to_string(), benchling.clone());
        std::thread::spawn(move || {
            let found = record_search::search(&source, &query, organism.as_deref(), db.as_deref(), None, &settings);
            let _ = tx.send(found.map_err(|e| {
                let text = e.to_string();
                text.strip_prefix("invalid input: ").map_or(text.clone(), str::to_string)
            }));
        });
        self.error = None;
        self.hits.clear();
        self.selected = None;
        self.searched = false;
        self.pending = Some(rx);
    }

    /// Collect the search's answer if it has come.
    pub fn poll(&mut self) {
        let Some(rx) = self.pending.as_ref() else { return };
        let answer = match rx.try_recv() {
            Ok(a) => a,
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => Err("the search stopped unexpectedly".to_string()),
        };
        self.pending = None;
        self.searched = true;
        match answer {
            Ok(hits) => {
                self.selected = (!hits.is_empty()).then_some(0);
                self.hits = hits;
            }
            Err(e) => self.error = Some(e),
        }
    }

    /// The highlighted match.
    pub fn chosen(&self) -> Option<&RecordMatchInfo> {
        self.selected.and_then(|i| self.hits.get(i))
    }

    /// Draw the list. Returns the match that was double-clicked, to open.
    pub fn ui(&mut self, ui: &mut Ui) -> Option<usize> {
        if self.busy() {
            ui.weak("Searching\u{2026}");
        } else if let Some(e) = &self.error {
            ui.colored_label(ui.visuals().error_fg_color, e);
        } else if self.searched && self.hits.is_empty() {
            ui.weak("No matches. Try fewer or different words, or any species.");
        } else if !self.hits.is_empty() {
            ui.weak(format!("{} match{} \u{2014} double-click one to open it", self.hits.len(), if self.hits.len() == 1 { "" } else { "es" }));
        }
        let mut open = None;
        if !self.hits.is_empty() {
            egui::ScrollArea::vertical().max_height(200.0).auto_shrink([false, true]).show(ui, |ui| {
                for (i, h) in self.hits.iter().enumerate() {
                    let r = ui
                        .selectable_label(self.selected == Some(i), hit_line(h))
                        .on_hover_text(hit_tooltip(h));
                    if r.clicked() {
                        self.selected = Some(i);
                    }
                    if r.double_clicked() {
                        open = Some(i);
                    }
                }
            });
        }
        open
    }
}

/// One match as a line of the list: ID, name, description, species and length.
pub fn hit_line(h: &RecordMatchInfo) -> String {
    let mut s = h.id.clone();
    if !h.name.is_empty() && h.name != h.id {
        s.push_str(&format!("  {}", h.name));
    }
    if !h.description.is_empty() {
        let d: String = h.description.chars().take(90).collect();
        let more = if h.description.chars().count() > 90 { "\u{2026}" } else { "" };
        s.push_str(&format!(" \u{2014} {d}{more}"));
    }
    let mut tail = Vec::new();
    if !h.organism.is_empty() {
        tail.push(h.organism.clone());
    }
    if let Some(n) = h.length {
        tail.push(format!("{n} {}", if h.molecule == "protein" { "aa" } else { "bp" }));
    }
    if !tail.is_empty() {
        s.push_str(&format!("  [{}]", tail.join(", ")));
    }
    s
}

/// The full text of a match, for its tooltip.
fn hit_tooltip(h: &RecordMatchInfo) -> String {
    let mut lines = vec![h.id.clone()];
    for part in [&h.name, &h.description, &h.organism] {
        if !part.is_empty() {
            lines.push(part.clone());
        }
    }
    lines.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hit() -> RecordMatchInfo {
        RecordMatchInfo {
            id: "P00533".into(),
            name: "EGFR_HUMAN".into(),
            description: "Epidermal growth factor receptor (EGFR)".into(),
            organism: "Homo sapiens (Human)".into(),
            length: Some(1210),
            molecule: "protein".into(),
        }
    }

    #[test]
    fn a_match_reads_as_one_line() {
        assert_eq!(hit_line(&hit()), "P00533  EGFR_HUMAN \u{2014} Epidermal growth factor receptor (EGFR)  [Homo sapiens (Human), 1210 aa]");
        let ncbi = RecordMatchInfo { name: String::new(), organism: String::new(), molecule: "nucleotide".into(), ..hit() };
        assert!(hit_line(&ncbi).ends_with("[1210 bp]"), "{}", hit_line(&ncbi));
        let long = RecordMatchInfo { description: "x".repeat(200), ..hit() };
        assert!(hit_line(&long).contains('\u{2026}'));
    }

    #[test]
    fn the_species_pick_becomes_the_verbs_organism() {
        let mut p = SpeciesPick::default();
        assert_eq!(p.organism(), None);
        p.choice = SpeciesChoice::Common(1);
        assert_eq!(p.organism().as_deref(), Some("10090"), "mouse");
        p.choice = SpeciesChoice::Other;
        assert_eq!(p.organism(), None, "nothing typed yet");
        p.other = " txid9544 ".into();
        assert_eq!(p.organism().as_deref(), Some("txid9544"));
    }

    #[test]
    fn nothing_is_searched_for_empty_words() {
        let mut panel = SearchPanel::default();
        panel.start("uniprot", "  ", None, None, &BenchlingSettings::default());
        assert!(!panel.busy());
    }

    #[test]
    fn a_refused_search_ends_as_a_message() {
        let mut panel = SearchPanel::default();
        // Refused before any network call: an unknown source.
        panel.start("elsewhere", "egfr", None, None, &BenchlingSettings::default());
        for _ in 0..300 {
            panel.poll();
            if !panel.busy() {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
        assert!(panel.searched && panel.hits.is_empty());
        assert!(panel.error.as_deref().is_some_and(|e| e.contains("unknown source")), "{:?}", panel.error);
    }
}
