//! **Primers → Common Primers…** — the common-primers library, in a dialog.
//!
//! The sibling of the Common Features dialog, for oligos (T7, M13, pGEX, CMV…).
//! Three tabs, each a thin face over the `common-primer*` / `detect-primers`
//! verbs, so everything here is also a command-line verb:
//!
//! - **Detect** — which library primers anneal to the open sequence; tick the ones
//!   you want and add them as bound primers (or add every one found);
//! - **Browse library** — search the library; read, edit or remove your own
//!   entries;
//! - **Add to library** — a primer of your own, typed in or taken from the
//!   selection.
//!
//! The dialog never touches a file itself: every action is a [`ViewerRequest`]
//! run through the same `execute` the CLI uses.

use egui::{Color32, RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_core::{
    CommonPrimerInfo, DetectedPrimer, Strand, Target, ViewerRequest, ViewerResponse,
};

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    Detect,
    Browse,
    Add,
}

/// A hit row: the hit, and whether it is ticked for **Add**.
struct Row {
    hit: DetectedPrimer,
    checked: bool,
}

impl Row {
    /// The `--only` token that picks exactly this site.
    fn token(&self) -> String {
        format!("{}@{}", self.hit.name, self.hit.span.start)
    }
}

#[derive(Default, Clone)]
struct Form {
    name: String,
    sequence: String,
    note: String,
}

/// The editor for one of your own entries; `orig` is the name it was loaded under.
struct EditDraft {
    orig: String,
    form: Form,
}

pub struct CommonPrimersDialog {
    tab: Tab,
    needs_init: bool,

    // Detect
    max_mismatches: usize,
    rows: Vec<Row>,
    doc: Option<String>,
    /// Length of that document, to wrap a site that crosses the origin.
    doc_len: usize,
    detect_error: Option<String>,

    // Browse
    library: Vec<CommonPrimerInfo>,
    warnings: Vec<String>,
    filter: String,
    selected: Option<String>,
    edit: Option<EditDraft>,
    pending_remove: Option<String>,

    // Add
    form: Form,
    /// The bases under the selection when the dialog opened.
    selection: Option<String>,

    /// Last outcome, shown along the bottom: `(ok, message)`.
    status: Option<(bool, String)>,
}

impl CommonPrimersDialog {
    pub fn new(selection: Option<String>) -> Self {
        Self {
            tab: Tab::Detect,
            needs_init: true,
            max_mismatches: 1,
            rows: Vec::new(),
            doc: None,
            doc_len: 0,
            detect_error: None,
            library: Vec::new(),
            warnings: Vec::new(),
            filter: String::new(),
            selected: None,
            edit: None,
            pending_remove: None,
            form: Form::default(),
            selection,
            status: None,
        }
    }

    fn ok(&mut self, msg: impl Into<String>) {
        self.status = Some((true, msg.into()));
    }

    fn fail(&mut self, msg: impl Into<String>) {
        self.status = Some((false, msg.into()));
    }

    // ── Requests ──────────────────────────────────────────────────────────────

    fn detect_request(&self, add: bool, only: Vec<String>) -> ViewerRequest {
        ViewerRequest::DetectPrimers {
            max_mismatches: self.max_mismatches,
            min_footprint: 14,
            only,
            add,
            input: None,
            target: Target::active(),
        }
    }

    fn reload_library(&mut self, run: Runner) {
        let req = ViewerRequest::CommonPrimers {
            query: None,
            full: true,
        };
        match run(req) {
            Ok(ViewerResponse::CommonPrimers {
                primers, warnings, ..
            }) => {
                self.library = primers;
                self.warnings = warnings;
            }
            Ok(_) => self.fail("unexpected response from the library"),
            Err(e) => self.fail(e),
        }
    }

    fn run_detect(&mut self, run: Runner) {
        let keep: std::collections::HashMap<String, bool> =
            self.rows.iter().map(|r| (r.token(), r.checked)).collect();
        self.rows.clear();
        self.detect_error = None;
        let info = ViewerRequest::Info {
            input: None,
            target: Target::active(),
        };
        match run(info) {
            Ok(ViewerResponse::DocumentInfo { name, length, .. }) => {
                self.doc = Some(name);
                self.doc_len = length;
            }
            Ok(_) => {}
            Err(e) => {
                self.doc = None;
                self.detect_error = Some(e);
                return;
            }
        }
        match run(self.detect_request(false, Vec::new())) {
            Ok(ViewerResponse::DetectedPrimers { hits, .. }) => {
                self.rows = hits
                    .into_iter()
                    .map(|hit| {
                        let mut row = Row {
                            checked: !hit.annotated,
                            hit,
                        };
                        if let Some(&was) = keep.get(&row.token()) {
                            row.checked = was && !row.hit.annotated;
                        }
                        row
                    })
                    .collect();
            }
            Ok(_) => self.detect_error = Some("unexpected response".to_string()),
            Err(e) => self.detect_error = Some(e),
        }
    }

    // ── Window ────────────────────────────────────────────────────────────────

    /// Draw the dialog. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if self.needs_init {
            self.needs_init = false;
            self.reload_library(run);
            self.run_detect(run);
        }
        let mut open = true;
        crate::modal::fixed(ctx, "Common Primers", egui::vec2(820.0, 560.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.tab, Tab::Detect, "Detect")
                        .on_hover_text("Find the library's primers on the open sequence");
                    ui.selectable_value(&mut self.tab, Tab::Browse, "Browse library")
                        .on_hover_text("Search, read, edit or remove library primers");
                    ui.selectable_value(&mut self.tab, Tab::Add, "Add to library")
                        .on_hover_text("Add a primer of your own");
                });
                ui.separator();
                let footer = 26.0;
                let body_h = (ui.available_height() - footer).max(160.0);
                ui.allocate_ui(egui::vec2(ui.available_width(), body_h), |ui| {
                    ui.set_min_height(body_h);
                    match self.tab {
                        Tab::Detect => self.detect_tab(ui, run),
                        Tab::Browse => self.browse_tab(ui, run),
                        Tab::Add => self.add_tab(ui, run),
                    }
                });
                ui.separator();
                ui.horizontal(|ui| {
                    if let Some((ok, msg)) = &self.status {
                        let color = if *ok {
                            ui.visuals().text_color()
                        } else {
                            ui.visuals().error_fg_color
                        };
                        ui.colored_label(color, msg);
                    } else {
                        ui.weak(format!(
                            "{} library primers",
                            self.library.len()
                        ));
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .button("Open CSV")
                            .on_hover_text("Open the common primers table (a CSV file) in your editor. Save it, then Reload")
                            .clicked()
                        {
                            cmds.push(AppCommand::OpenCsv(seqforge_session::config_csv::ConfigCsv::CommonPrimers));
                        }
                        if ui
                            .button("Reload")
                            .on_hover_text("Read the library from its file again (after editing the CSV)")
                            .clicked()
                        {
                            self.reload_library(run);
                        }
                    });
                });
            });
        self.confirm_remove(ctx, run);
        open
    }

    // ── Detect ────────────────────────────────────────────────────────────────

    fn detect_tab(&mut self, ui: &mut Ui, run: Runner) {
        let mut rerun = false;
        ui.horizontal_wrapped(|ui| {
            ui.label("Mismatches allowed");
            rerun |= ui
                .add(egui::DragValue::new(&mut self.max_mismatches).range(0..=4))
                .on_hover_text(
                    "Most mismatches over the annealing footprint. The primer's 3' end must \
                     always match exactly.",
                )
                .changed();
            if ui
                .button("Detect")
                .on_hover_text("Look again (after you edited the sequence or the library)")
                .clicked()
            {
                rerun = true;
            }
        });
        if let Some(e) = &self.detect_error {
            ui.colored_label(ui.visuals().warn_fg_color, e);
            if rerun {
                self.run_detect(run);
            }
            return;
        }
        if let Some(name) = &self.doc {
            let new = self.rows.iter().filter(|r| !r.hit.annotated).count();
            ui.label(format!(
                "{} primer site{} found in {name}; {new} not yet on it.",
                self.rows.len(),
                if self.rows.len() == 1 { "" } else { "s" },
            ));
        }
        ui.add_space(4.0);

        let table_h = (ui.available_height() - 34.0).max(80.0);
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(table_h)
            .min_scrolled_height(table_h)
            .column(Column::exact(24.0))
            .column(Column::auto().at_least(130.0))
            .column(Column::auto().at_least(100.0))
            .column(Column::auto().at_least(60.0))
            .column(Column::auto().at_least(80.0))
            .column(Column::remainder().clip(true))
            .header(20.0, |mut h| {
                h.col(|_| {});
                for t in ["Primer", "Position", "Strand", "Mismatches", "Status"] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                let doc_len = self.doc_len;
                body.rows(20.0, self.rows.len(), |mut row| {
                    let r = &mut self.rows[row.index()];
                    row.col(|ui| {
                        ui.add_enabled(!r.hit.annotated, egui::Checkbox::new(&mut r.checked, ""))
                            .on_hover_text("Add this primer to the sequence");
                    });
                    row.col(|ui| {
                        ui.label(RichText::new(&r.hit.name).strong());
                    });
                    row.col(|ui| {
                        ui.monospace(position(&r.hit, doc_len));
                    });
                    row.col(|ui| {
                        ui.label(match r.hit.strand {
                            Strand::Forward => "forward",
                            Strand::Reverse => "reverse",
                            _ => "—",
                        });
                    });
                    row.col(|ui| {
                        ui.label(r.hit.mismatches.to_string());
                    });
                    row.col(|ui| {
                        if r.hit.annotated {
                            ui.weak("already on the sequence");
                        } else {
                            ui.label("new");
                        }
                    });
                });
            });

        ui.add_space(4.0);
        let mut add_checked = false;
        let mut add_all = false;
        ui.horizontal(|ui| {
            if ui.button("Select all new").clicked() {
                for r in &mut self.rows {
                    r.checked = !r.hit.annotated;
                }
            }
            if ui.button("Select none").clicked() {
                for r in &mut self.rows {
                    r.checked = false;
                }
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let n = self.rows.iter().filter(|r| r.checked).count();
                if ui
                    .add_enabled(n > 0, egui::Button::new(format!("Add {n} to sequence")))
                    .on_hover_text(
                        "Add the ticked primers, bound where they were found (one undo step)",
                    )
                    .clicked()
                {
                    add_checked = true;
                }
                let new = self.rows.iter().filter(|r| !r.hit.annotated).count();
                if ui
                    .add_enabled(new > 0, egui::Button::new("Add all found"))
                    .on_hover_text("Add every primer found that is not already on the sequence")
                    .clicked()
                {
                    add_all = true;
                }
            });
        });
        if add_checked || add_all {
            let only: Vec<String> = if add_all {
                Vec::new()
            } else {
                self.rows
                    .iter()
                    .filter(|r| r.checked)
                    .map(Row::token)
                    .collect()
            };
            match run(self.detect_request(true, only)) {
                Ok(ViewerResponse::DetectedPrimers { added, .. }) => {
                    self.ok(format!(
                        "Added {added} primer{} (Edit → Undo reverses it in one step).",
                        if added == 1 { "" } else { "s" }
                    ));
                    self.run_detect(run);
                }
                Ok(_) => self.fail("unexpected response"),
                Err(e) => self.fail(e),
            }
        } else if rerun {
            self.run_detect(run);
        }
    }

    // ── Browse ────────────────────────────────────────────────────────────────

    fn browse_tab(&mut self, ui: &mut Ui, run: Runner) {
        ui.horizontal(|ui| {
            ui.label("Search");
            ui.add(
                egui::TextEdit::singleline(&mut self.filter)
                    .hint_text("name or note")
                    .desired_width(260.0),
            );
        });
        for w in &self.warnings {
            ui.colored_label(ui.visuals().warn_fg_color, w);
        }
        ui.add_space(4.0);
        let q = self.filter.trim().to_lowercase();
        let shown: Vec<usize> = self
            .library
            .iter()
            .enumerate()
            .filter(|(_, p)| {
                q.is_empty()
                    || p.name.to_lowercase().contains(&q)
                    || p.note.to_lowercase().contains(&q)
            })
            .map(|(i, _)| i)
            .collect();
        ui.label(format!("{} of {} primers", shown.len(), self.library.len()));

        let detail_h = 200.0;
        let table_h = (ui.available_height() - detail_h - 8.0).max(80.0);
        let mut pick: Option<String> = None;
        let selected = self.selected.clone();
        let library = &self.library;
        TableBuilder::new(ui)
            .striped(true)
            .sense(egui::Sense::click())
            .max_scroll_height(table_h)
            .min_scrolled_height(table_h)
            .column(Column::auto().at_least(130.0))
            .column(Column::auto().at_least(60.0))
            .column(Column::auto().at_least(70.0))
            .column(Column::remainder().clip(true))
            .header(20.0, |mut h| {
                for t in ["Name", "Length", "Tm", "Note"] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, shown.len(), |mut row| {
                    let p = &library[shown[row.index()]];
                    row.set_selected(selected.as_deref() == Some(p.name.as_str()));
                    row.col(|ui| {
                        crate::modal::cell_label(ui, RichText::new(&p.name).strong());
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, format!("{} nt", p.length));
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, p.tm.map_or("—".to_string(), |t| format!("{t:.1} °C")));
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, p.note.as_str());
                    });
                    if row.response().clicked() {
                        pick = Some(p.name.clone());
                    }
                });
            });
        if pick.is_some() {
            self.selected = pick;
        }

        ui.add_space(6.0);
        let sel = self
            .selected
            .as_ref()
            .and_then(|n| self.library.iter().find(|p| &p.name == n))
            .cloned();
        match sel {
            None => {
                ui.weak("Select a primer to see its sequence.");
            }
            Some(p) => self.edit_entry_ui(ui, run, &p),
        }
    }

    /// The editor for an entry: every field, a live check, Save (`common-primer-edit`) and
    /// Remove (`common-primer-remove`).
    fn edit_entry_ui(&mut self, ui: &mut Ui, run: Runner, p: &CommonPrimerInfo) {
        if self.edit.as_ref().is_none_or(|e| e.orig != p.name) {
            self.edit = Some(EditDraft {
                orig: p.name.clone(),
                form: Form {
                    name: p.name.clone(),
                    sequence: p.sequence.clone(),
                    note: p.note.clone(),
                },
            });
        }
        let draft = self.edit.as_mut().expect("set above");
        let form = &mut draft.form;
        egui::Grid::new("cp_edit_form")
            .num_columns(2)
            .spacing([10.0, 6.0])
            .show(ui, |ui| {
                ui.label("Name");
                ui.add(egui::TextEdit::singleline(&mut form.name).desired_width(240.0));
                ui.end_row();
                ui.label("Note");
                ui.add(egui::TextEdit::singleline(&mut form.note).desired_width(f32::INFINITY));
                ui.end_row();
            });
        ui.add(
            egui::TextEdit::multiline(&mut form.sequence)
                .font(egui::TextStyle::Monospace)
                .hint_text("5\u{2032}\u{2192}3\u{2032}")
                .desired_rows(2)
                .desired_width(f32::INFINITY),
        );
        let checked = seqforge_bio::new_common_primer(&form.name, &form.sequence, &form.note);
        let changed = checked
            .as_ref()
            .is_ok_and(|n| n.name != p.name || n.sequence != p.sequence || n.note != p.note);
        let form = form.clone();
        let (mut save, mut remove) = (false, false);
        ui.horizontal(|ui| {
            if ui
                .add_enabled(checked.is_ok() && changed, egui::Button::new("Save changes"))
                .on_hover_text("Save the changes to this primer")
                .on_disabled_hover_text("Nothing to save, or the primer is not valid yet")
                .clicked()
            {
                save = true;
            }
            if ui
                .add(egui::Button::new("Remove"))
                .on_hover_text("Delete this primer from the library (asks first)")
                .clicked()
            {
                remove = true;
            }
            match &checked {
                Err(e) => {
                    ui.colored_label(Color32::from_rgb(200, 120, 60), e);
                }
                Ok(n) => {
                    ui.weak(format!("{} nt", n.sequence.len()));
                }
            }
        });
        if save {
            let req = ViewerRequest::CommonPrimerEdit {
                name: p.name.clone(),
                new_name: Some(form.name.clone()),
                sequence: Some(form.sequence.clone()),
                note: Some(form.note.clone()),
            };
            match run(req) {
                Ok(_) => {
                    let name = form.name.split_whitespace().collect::<Vec<_>>().join(" ");
                    self.ok(format!("Saved {name}."));
                    self.selected = Some(name);
                    self.edit = None;
                    self.reload_library(run);
                    if self.doc.is_some() {
                        self.run_detect(run);
                    }
                }
                Err(e) => self.fail(e),
            }
        }
        if remove {
            self.pending_remove = Some(p.name.clone());
        }
    }

    /// The confirmation for **Remove**.
    fn confirm_remove(&mut self, ctx: &egui::Context, run: Runner) {
        let Some(name) = self.pending_remove.clone() else {
            return;
        };
        let (title, message, button) = (
            "Remove common primer",
            format!("Remove \"{name}\" from your common-primers library?"),
            "Remove",
        );
        match crate::modal::confirm(ctx, title, &message, button) {
            Some(true) => {
                self.pending_remove = None;
                match run(ViewerRequest::CommonPrimerRemove { name: name.clone() }) {
                    Ok(_) => {
                        self.ok(format!("Removed {name}."));
                        self.selected = None;
                        self.edit = None;
                        self.reload_library(run);
                        if self.doc.is_some() {
                            self.run_detect(run);
                        }
                    }
                    Err(e) => self.fail(e),
                }
            }
            Some(false) => self.pending_remove = None,
            None => {}
        }
    }

    // ── Add ───────────────────────────────────────────────────────────────────

    fn add_tab(&mut self, ui: &mut Ui, run: Runner) {
        ui.label(
            "Add your own primer to the library. It is saved in the library file and is \
             found from then on, in every sequence.",
        );
        ui.add_space(6.0);
        egui::Grid::new("cp_add_form")
            .num_columns(2)
            .spacing([10.0, 8.0])
            .show(ui, |ui| {
                ui.label("Name");
                ui.add(
                    egui::TextEdit::singleline(&mut self.form.name)
                        .hint_text("e.g. Lab seq fwd")
                        .desired_width(300.0),
                );
                ui.end_row();
                ui.label("Sequence");
                ui.vertical(|ui| {
                    ui.add(
                        egui::TextEdit::multiline(&mut self.form.sequence)
                            .font(egui::TextStyle::Monospace)
                            .hint_text("5\u{2032}\u{2192}3\u{2032}. Spaces, line breaks and numbers are ignored.")
                            .desired_rows(3)
                            .desired_width(520.0),
                    );
                    if let Some(sel) = &self.selection
                        && ui
                            .button(format!("Use selection ({} bp)", sel.len()))
                            .on_hover_text("Take the bases that were selected when this dialog opened")
                            .clicked()
                    {
                        self.form.sequence = sel.clone();
                    }
                });
                ui.end_row();
                ui.label("Note");
                ui.add(
                    egui::TextEdit::singleline(&mut self.form.note)
                        .hint_text("what it is for")
                        .desired_width(520.0),
                );
                ui.end_row();
            });
        ui.add_space(8.0);
        let started = !self.form.name.trim().is_empty() || !self.form.sequence.trim().is_empty();
        let checked =
            seqforge_bio::new_common_primer(&self.form.name, &self.form.sequence, &self.form.note);
        match &checked {
            Ok(p) => {
                ui.label(format!("{} nt", p.sequence.len()));
            }
            Err(e) if started => {
                ui.colored_label(Color32::from_rgb(200, 120, 60), e);
            }
            Err(_) => {}
        }
        ui.add_space(4.0);
        if ui
            .add_enabled(checked.is_ok(), egui::Button::new("Add to library"))
            .clicked()
        {
            let req = ViewerRequest::CommonPrimerAdd {
                name: self.form.name.clone(),
                sequence: self.form.sequence.clone(),
                note: self.form.note.clone(),
            };
            match run(req) {
                Ok(_) => {
                    let name = self
                        .form
                        .name
                        .split_whitespace()
                        .collect::<Vec<_>>()
                        .join(" ");
                    self.ok(format!("Added {name} to your library."));
                    self.selected = Some(name);
                    self.form = Form::default();
                    self.reload_library(run);
                    if self.doc.is_some() {
                        self.run_detect(run);
                    }
                    self.tab = Tab::Browse;
                }
                Err(e) => self.fail(e),
            }
        }
    }
}

/// `1-based start..end` of a hit; the end wraps past the origin on a circular
/// molecule of length `doc_len`.
fn position(h: &DetectedPrimer, doc_len: usize) -> String {
    let start = h.span.start + 1;
    let mut end = h.span.start + h.span.len;
    if doc_len > 0 && end > doc_len {
        end -= doc_len;
    }
    format!("{start}..{end}")
}
