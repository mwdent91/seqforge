//! **File → Open from Benchling…**: type a registry ID, or search by name, and get the sequence as
//! a new document.
//!
//! A registry ID is looked up with `seqforge_session::benchling::fetch` (what the
//! `benchling-open` verb runs); anything else is searched for among the registered sequences'
//! names (`seqforge_session::record_search`, the `record-search` verb) and the matches are listed
//! to pick from. An ID that turns out not to exist is searched for too. Both are network calls,
//! so they run on a thread and the dialog polls for the answer. A found sequence is opened
//! through `AppCommand::OpenFetched`; anything else (unknown ID, no match, bad key, no
//! connection) is shown in the dialog. The tenant and API key are the Benchling page of Settings.

use std::sync::mpsc::{Receiver, TryRecvError, channel};

use egui::{Key, RichText};
use seqforge_session::benchling::{Fetched, fetch};
use seqforge_session::settings::BenchlingSettings;

use crate::command::AppCommand;
use crate::record_search_ui::SearchPanel;

/// The dialog's state.
#[derive(Default)]
pub struct BenchlingDialog {
    /// The registry ID or words being typed.
    pub id: String,
    /// The matches of the last search.
    panel: SearchPanel,
    /// Why the last lookup failed.
    error: Option<String>,
    /// The lookup in flight.
    pending: Option<Receiver<Result<Fetched, String>>>,
    /// Whether the lookup in flight was of typed text that looked like an ID, so that a miss
    /// turns into a search instead of an error.
    search_on_miss: bool,
    /// The words of the search to run once the dialog is next drawn.
    search_now: Option<String>,
    /// Focus the ID field on the first frame.
    focused: bool,
}

impl BenchlingDialog {
    /// Whether a lookup or a search is running.
    fn busy(&self) -> bool {
        self.pending.is_some() || self.panel.busy()
    }

    /// Act on what is typed: open it if it is a registry ID, search for it if it is words (a
    /// no-op while something runs or the field is empty).
    pub fn start(&mut self, settings: &BenchlingSettings) {
        let text = self.id.trim().to_string();
        if self.busy() || text.is_empty() {
            return;
        }
        if seqforge_session::record_search::looks_like_id("benchling", &text) {
            self.fetch(text, settings, true);
        } else {
            self.search(&text, settings);
        }
    }

    /// Search the registered sequences' names for `text` now.
    fn search(&mut self, text: &str, settings: &BenchlingSettings) {
        self.error = None;
        self.panel.start("benchling", text, None, None, settings);
    }

    /// Open the highlighted match.
    fn open_chosen(&mut self, settings: &BenchlingSettings) {
        if self.busy() {
            return;
        }
        let Some(id) = self.panel.chosen().map(|h| h.id.clone()) else { return };
        self.fetch(id, settings, false);
    }

    /// Start the lookup of `id` on a thread. With `search_on_miss`, "cannot find item" becomes a
    /// search for the typed text instead of an error.
    fn fetch(&mut self, id: String, settings: &BenchlingSettings, search_on_miss: bool) {
        if self.pending.is_some() || id.trim().is_empty() {
            return;
        }
        let (tx, rx) = channel();
        let settings = settings.clone();
        std::thread::spawn(move || {
            let _ = tx.send(fetch(&settings, &id).map_err(|e| {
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
                // Typed text that looked like an ID but is not one: maybe it was a name.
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
    pub fn show(&mut self, ctx: &egui::Context, settings: &BenchlingSettings, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(found) = self.poll() {
            cmds.push(AppCommand::OpenFetched(Box::new(found)));
            return false;
        }
        if let Some(text) = self.search_now.take() {
            self.search(&text, settings);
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
        let mut settings_page = false;
        crate::modal::fixed(ctx, "Open from Benchling", egui::vec2(600.0, 400.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.label(RichText::new("Registry ID, or search by name").strong());
                ui.add_space(2.0);
                ui.horizontal(|ui| {
                    let edit = ui
                        .add_enabled(
                            !busy,
                            egui::TextEdit::singleline(&mut self.id).hint_text("registry ID (PL001) or words (EGFR vector)").desired_width(380.0),
                        )
                        .on_hover_text(
                            "The Benchling registry ID of a plasmid, NT part, DNA fragment or AA part opens it; \
                             anything else is searched for in the names of registered sequences",
                        );
                    if !self.focused {
                        edit.request_focus();
                        self.focused = true;
                    }
                    if edit.lost_focus() && ui.input(|i| i.key_pressed(Key::Enter)) {
                        go = true;
                    }
                    if ui
                        .add_enabled(!busy && !self.id.trim().is_empty(), egui::Button::new("Search"))
                        .on_hover_text("Search the names of registered sequences even if the text looks like a registry ID (the record-search verb)")
                        .clicked()
                    {
                        search_only = true;
                    }
                });
                ui.add_space(6.0);
                if settings.tenant.trim().is_empty() || settings.api_key.trim().is_empty() {
                    ui.horizontal_wrapped(|ui| {
                        ui.colored_label(ui.visuals().warn_fg_color, "The tenant and API key are not set.");
                        if ui
                            .small_button("Settings\u{2026}")
                            .on_hover_text("Open Settings on the Benchling page")
                            .clicked()
                        {
                            settings_page = true;
                        }
                    });
                } else if self.pending.is_some() {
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
                        .on_hover_text(
                            "Fetch the sequence and open it as a new document (Enter; the benchling-open verb). \
                             With a match highlighted in the list, opens that one",
                        )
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
            self.open_chosen(settings);
        } else if search_only {
            let text = self.id.trim().to_string();
            self.search(&text, settings);
        } else if go {
            self.start(settings);
        }
        if settings_page {
            cmds.push(AppCommand::OpenSettingsPage(crate::settings_dialog::Page::Benchling));
        }
        open && !cancel
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn finish(d: &mut BenchlingDialog) {
        for _ in 0..300 {
            if d.poll().is_some() || !d.busy() {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(10));
        }
    }

    #[test]
    fn a_lookup_without_settings_ends_as_a_message_in_the_dialog() {
        let mut d = BenchlingDialog { id: "PL001".into(), ..Default::default() };
        d.start(&BenchlingSettings::default());
        finish(&mut d);
        assert!(!d.busy());
        assert!(d.error.as_deref().is_some_and(|e| e.starts_with("set your Benchling tenant")), "{:?}", d.error);
    }

    #[test]
    fn a_search_without_settings_ends_as_a_message_in_the_dialog() {
        let mut d = BenchlingDialog { id: "egfr vector".into(), ..Default::default() };
        d.start(&BenchlingSettings::default());
        assert!(d.panel.busy(), "words are searched for, not fetched");
        finish(&mut d);
        assert!(d.panel.error.as_deref().is_some_and(|e| e.starts_with("set your Benchling tenant")), "{:?}", d.panel.error);
    }

    #[test]
    fn nothing_is_looked_up_for_an_empty_id() {
        let mut d = BenchlingDialog::default();
        d.start(&BenchlingSettings::default());
        assert!(!d.busy());
    }
}
