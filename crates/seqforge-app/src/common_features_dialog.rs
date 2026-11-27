//! The Common Features dialog (Features → Common Features…).
//!
//! One window, three tabs over the common-features library:
//!
//! - **Detect** — match the library against the open sequence, review the hits,
//!   and add the ones you want as features.
//! - **Browse** — the library itself: search, filter by kind, read an entry's
//!   sequence and translation, remove your own entries.
//! - **Add** — grow your own library (name, kind, sequence, note), optionally
//!   from the current selection.
//!
//! The dialog owns no logic. Everything it does is a `ViewerRequest` —
//! `detect-features`, `common-features`, `common-feature-add`,
//! `common-feature-remove` — so each button has a command-line equivalent and the
//! two cannot drift. Read-only requests and library edits run through the
//! `run` callback during the frame; adding hits to the document is queued as an
//! [`AppCommand`] so it goes through the normal edit pipeline (undo, dirty flag,
//! redraw).

use egui::{Color32, RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_core::{
    CommonFeatureInfo, DetectedFeature, Strand, Target, ViewerRequest, ViewerResponse,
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
    hit: DetectedFeature,
    checked: bool,
}

impl Row {
    /// The `--only` token that picks exactly this hit.
    fn token(&self) -> String {
        format!("{}@{}", self.hit.name, self.hit.span.start)
    }
}

#[derive(Default)]
struct DetectState {
    rows: Vec<Row>,
    /// The document the hits are for: name and length.
    doc: Option<(String, usize)>,
    /// Why detection could not run (no document, …).
    error: Option<String>,
    warnings: Vec<String>,
    /// Frames to wait before re-running — gives a queued add time to land.
    refresh_in: u8,
}

/// The Browse tab's editor for one of your own entries. `orig` is the name it
/// was loaded under, so a rename is a rename and not a second entry.
struct EditDraft {
    orig: String,
    form: AddForm,
}

#[derive(Default, Clone)]
struct AddForm {
    name: String,
    kind: String,
    sequence: String,
    note: String,
    coding: bool,
}

pub struct CommonFeaturesDialog {
    tab: Tab,
    needs_init: bool,

    // Detect
    min_nt_pct: f64,
    min_protein_pct: f64,
    show_all: bool,
    detect: DetectState,

    /// The feature-kinds table, `(key, name)`, for the kind pickers.
    kinds: Vec<(String, String)>,

    // Browse
    library: Vec<CommonFeatureInfo>,
    library_warnings: Vec<String>,
    filter: String,
    kind_filter: String,
    selected: Option<String>,
    edit: Option<EditDraft>,
    /// An entry whose Remove was clicked, waiting for the user to confirm.
    pending_remove: Option<String>,

    // Add
    form: AddForm,
    /// The sequence under the current selection when the dialog opened.
    selection: Option<String>,

    /// Last outcome, shown along the bottom: `(ok, message)`.
    status: Option<(bool, String)>,
}

impl CommonFeaturesDialog {
    pub fn new(selection: Option<String>) -> Self {
        Self {
            tab: Tab::Detect,
            needs_init: true,
            min_nt_pct: 90.0,
            min_protein_pct: 95.0,
            show_all: false,
            detect: DetectState::default(),
            kinds: Vec::new(),
            library: Vec::new(),
            library_warnings: Vec::new(),
            filter: String::new(),
            kind_filter: String::new(),
            selected: None,
            edit: None,
            pending_remove: None,
            form: AddForm {
                kind: "misc_feature".to_string(),
                ..AddForm::default()
            },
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
        ViewerRequest::DetectFeatures {
            min_identity: self.min_nt_pct / 100.0,
            min_protein_identity: self.min_protein_pct / 100.0,
            kind: Vec::new(),
            all: self.show_all,
            add,
            only,
            // The user ticked these boxes themselves; honour them even for a hit
            // that duplicates an existing feature.
            include_annotated: add,
            input: None,
            target: Target::active(),
        }
    }

    fn reload_library(&mut self, run: Runner) {
        if let Ok(ViewerResponse::FeatureKinds { kinds, .. }) = run(ViewerRequest::FeatureKinds) {
            self.kinds = kinds.into_iter().map(|k| (k.key, k.name)).collect();
        }
        let req = ViewerRequest::CommonFeatures {
            query: None,
            kind: None,
            full: true,
        };
        match run(req) {
            Ok(ViewerResponse::CommonFeatures {
                features, warnings, ..
            }) => {
                self.library = features;
                self.library_warnings = warnings;
            }
            Ok(_) => self.fail("unexpected response from the library"),
            Err(e) => self.fail(e),
        }
    }

    fn run_detect(&mut self, run: Runner) {
        let keep: std::collections::HashMap<String, bool> = self
            .detect
            .rows
            .iter()
            .map(|r| (r.token(), r.checked))
            .collect();
        self.detect.rows.clear();
        self.detect.error = None;
        self.detect.warnings.clear();

        let info = ViewerRequest::Info {
            input: None,
            target: Target::active(),
        };
        match run(info) {
            Ok(ViewerResponse::DocumentInfo { name, length, .. }) => {
                self.detect.doc = Some((name, length));
            }
            Ok(_) => {}
            Err(e) => {
                self.detect.doc = None;
                self.detect.error = Some(e);
                return;
            }
        }
        match run(self.detect_request(false, Vec::new())) {
            Ok(ViewerResponse::DetectedFeatures { hits, warnings, .. }) => {
                self.detect.warnings = warnings;
                self.detect.rows = hits
                    .into_iter()
                    .map(|hit| {
                        let mut row = Row {
                            checked: hit.annotated.is_none(),
                            hit,
                        };
                        if let Some(&was) = keep.get(&row.token()) {
                            row.checked = was && row.hit.annotated.is_none();
                        }
                        row
                    })
                    .collect();
            }
            Ok(_) => self.detect.error = Some("unexpected response".to_string()),
            Err(e) => self.detect.error = Some(e),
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
        if self.detect.refresh_in > 0 {
            self.detect.refresh_in -= 1;
            if self.detect.refresh_in == 0 {
                self.run_detect(run);
            } else {
                ctx.request_repaint();
            }
        }

        let mut open = true;
        crate::modal::fixed(ctx, "Common Features", egui::vec2(860.0, 580.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.selectable_value(&mut self.tab, Tab::Detect, "Detect")
                        .on_hover_text("Find the library's features on the open sequence");
                    ui.selectable_value(&mut self.tab, Tab::Browse, "Browse library")
                        .on_hover_text("Search, read, edit or remove library entries");
                    ui.selectable_value(&mut self.tab, Tab::Add, "Add to library")
                        .on_hover_text("Add a feature of your own");
                });
                ui.separator();
                let footer = 26.0;
                let body_h = (ui.available_height() - footer).max(160.0);
                ui.allocate_ui(egui::vec2(ui.available_width(), body_h), |ui| {
                    ui.set_min_height(body_h);
                    match self.tab {
                        Tab::Detect => self.detect_tab(ui, run, cmds),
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
                            "{} library entries",
                            self.library.len()
                        ));
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .button("Open CSV")
                            .on_hover_text("Open the common features table (a CSV file) in your editor. Save it, then Reload")
                            .clicked()
                        {
                            cmds.push(AppCommand::OpenCsv(seqforge_session::config_csv::ConfigCsv::CommonFeatures));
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

    fn detect_tab(&mut self, ui: &mut Ui, run: Runner, cmds: &mut Vec<AppCommand>) {
        let mut rerun = false;
        ui.horizontal_wrapped(|ui| {
            ui.label("Nucleotide identity ≥");
            rerun |= ui
                .add(
                    egui::DragValue::new(&mut self.min_nt_pct)
                        .range(50.0..=100.0)
                        .speed(0.25)
                        .suffix("%")
                        .max_decimals(1),
                )
                .on_hover_text(
                    "Promoters, terminators, origins, … are matched on their DNA, both strands.\n\
                     Features under 20 bp must match exactly.",
                )
                .changed();
            ui.separator();
            ui.label("Protein identity ≥");
            rerun |= ui
                .add(
                    egui::DragValue::new(&mut self.min_protein_pct)
                        .range(50.0..=100.0)
                        .speed(0.25)
                        .suffix("%")
                        .max_decimals(1),
                )
                .on_hover_text(
                    "Coding features (genes, tags) are matched on their translation in all six\n\
                     frames, so codon choice does not matter. 100% demands the exact protein.",
                )
                .changed();
            ui.separator();
            rerun |= ui
                .checkbox(&mut self.show_all, "Show near-identical matches")
                .on_hover_text(
                    "By default only the best of several same-kind matches at one locus is shown\n\
                     (e.g. one Anderson promoter, not all twenty).",
                )
                .changed();
            if ui
                .button("Detect")
                .on_hover_text("Look again, after changing the sequence or the thresholds")
                .clicked()
            {
                rerun = true;
            }
        });
        if rerun {
            self.status = None;
            self.run_detect(run);
        }
        ui.add_space(4.0);

        if let Some(e) = &self.detect.error {
            ui.add_space(8.0);
            ui.colored_label(ui.visuals().warn_fg_color, e);
            ui.weak("Open a sequence, then press Detect.");
            return;
        }
        for w in &self.detect.warnings {
            ui.colored_label(ui.visuals().warn_fg_color, w);
        }

        let new = self
            .detect
            .rows
            .iter()
            .filter(|r| r.hit.annotated.is_none())
            .count();
        let doc = self
            .detect
            .doc
            .as_ref()
            .map(|(n, l)| format!(" in {n} ({l} bp)"))
            .unwrap_or_default();
        ui.label(format!(
            "{} feature{} found{doc}; {new} not yet annotated.",
            self.detect.rows.len(),
            if self.detect.rows.len() == 1 { "" } else { "s" },
        ));
        ui.add_space(2.0);

        let doc_len = self.detect.doc.as_ref().map_or(0, |(_, l)| *l);
        let avail = (ui.available_height() - 34.0).max(80.0);
        let mut goto: Option<(usize, usize)> = None;
        let rows = &mut self.detect.rows;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(avail)
            .min_scrolled_height(avail)
            .column(Column::exact(24.0))
            .column(Column::auto().at_least(120.0))
            .column(Column::auto().at_least(80.0))
            .column(Column::auto().at_least(110.0))
            .column(Column::auto().at_least(16.0))
            .column(Column::auto().at_least(60.0))
            .column(Column::auto().at_least(70.0))
            .column(Column::remainder().clip(true))
            .header(20.0, |mut h| {
                for t in [
                    "", "Feature", "Kind", "Position", "", "Identity", "Match", "Status",
                ] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, rows.len(), |mut row| {
                    let r = &mut rows[row.index()];
                    row.col(|ui| {
                        ui.checkbox(&mut r.checked, "");
                    });
                    row.col(|ui| {
                        let resp = ui
                            .add(
                                egui::Label::new(RichText::new(&r.hit.name).strong())
                                    .sense(egui::Sense::click()),
                            )
                            .on_hover_text(format!(
                                "{}\n\nClick to select on the sequence.",
                                r.hit.note
                            ));
                        if resp.clicked() {
                            goto = Some((r.hit.span.start, r.hit.span.len));
                        }
                    });
                    row.col(|ui| {
                        ui.label(&r.hit.kind);
                    });
                    row.col(|ui| {
                        ui.monospace(position(&r.hit, doc_len));
                    });
                    row.col(|ui| {
                        ui.label(match r.hit.strand {
                            Strand::Reverse => "◄",
                            Strand::Forward => "►",
                            _ => "",
                        });
                    });
                    row.col(|ui| {
                        let t = format!("{:.1}%", r.hit.identity * 100.0);
                        if r.hit.mismatches == 0 {
                            ui.label(t);
                        } else {
                            ui.colored_label(ui.visuals().warn_fg_color, t)
                                .on_hover_text(format!("{} mismatch(es)", r.hit.mismatches));
                        }
                    });
                    row.col(|ui| {
                        ui.label(if r.hit.method == "translation" {
                            "protein"
                        } else {
                            "DNA"
                        });
                    });
                    row.col(|ui| match &r.hit.annotated {
                        Some(label) => {
                            ui.weak(format!("already annotated ({label})"));
                        }
                        None => {
                            ui.label("new");
                        }
                    });
                });
            });
        if let Some((start, len)) = goto {
            cmds.push(select_cmd(start, len, doc_len));
        }

        ui.add_space(4.0);
        ui.horizontal(|ui| {
            if ui
                .button("Select all new")
                .on_hover_text("Tick every hit that is not already annotated")
                .clicked()
            {
                for r in &mut self.detect.rows {
                    r.checked = r.hit.annotated.is_none();
                }
            }
            if ui
                .button("Select none")
                .on_hover_text("Untick everything")
                .clicked()
            {
                for r in &mut self.detect.rows {
                    r.checked = false;
                }
            }
            let ticked = self.detect.rows.iter().filter(|r| r.checked).count();
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let label = format!("Add {ticked} to sequence");
                if ui
                    .add_enabled(ticked > 0, egui::Button::new(label))
                    .on_hover_text("Annotate the ticked hits on the sequence (one undo step)")
                    .clicked()
                {
                    self.queue_add(cmds);
                }
            });
        });
    }

    /// Queue the ticked hits as one `detect-features --add`, so they go through
    /// the normal edit pipeline (one undo step).
    fn queue_add(&mut self, cmds: &mut Vec<AppCommand>) {
        let ticked: Vec<String> = self
            .detect
            .rows
            .iter()
            .filter(|r| r.checked)
            .map(Row::token)
            .collect();
        if ticked.is_empty() {
            return;
        }
        let n = ticked.len();
        cmds.push(AppCommand::Viewer(self.detect_request(true, ticked)));
        // Re-detect once the queued add has run, so the rows flip to
        // "already annotated".
        self.detect.refresh_in = 3;
        self.ok(format!(
            "Added {n} feature{} (Edit → Undo reverses it in one step).",
            if n == 1 { "" } else { "s" }
        ));
    }

    // ── Browse ────────────────────────────────────────────────────────────────

    fn browse_tab(&mut self, ui: &mut Ui, run: Runner) {
        ui.horizontal(|ui| {
            ui.label("Search");
            ui.add(
                egui::TextEdit::singleline(&mut self.filter)
                    .hint_text("name, kind or note")
                    .desired_width(220.0),
            );
            ui.label("Kind");
            let shown = if self.kind_filter.is_empty() {
                "All"
            } else {
                self.kind_filter.as_str()
            };
            egui::ComboBox::from_id_salt("cf_kind_filter")
                .selected_text(shown)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut self.kind_filter, String::new(), "All");
                    let f = crate::combo_filter::filter_box(ui, self.kinds.len());
                    for (key, name) in self.kinds.iter().filter(|(_, n)| crate::combo_filter::matches(&f, n)) {
                        ui.selectable_value(&mut self.kind_filter, key.clone(), name);
                    }
                });
        });
        for w in &self.library_warnings {
            ui.colored_label(ui.visuals().warn_fg_color, w);
        }
        ui.add_space(4.0);

        let q = self.filter.trim().to_lowercase();
        let shown: Vec<usize> = self
            .library
            .iter()
            .enumerate()
            .filter(|(_, f)| {
                (self.kind_filter.is_empty() || f.kind == self.kind_filter)
                    && (q.is_empty()
                        || f.name.to_lowercase().contains(&q)
                        || f.kind.to_lowercase().contains(&q)
                        || f.note.to_lowercase().contains(&q))
            })
            .map(|(i, _)| i)
            .collect();
        ui.label(format!("{} of {} entries", shown.len(), self.library.len()));

        let detail_h = 230.0;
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
            .column(Column::auto().at_least(90.0))
            .column(Column::auto().at_least(50.0))
            .column(Column::auto().at_least(60.0))
            .column(Column::remainder().clip(true))
            .header(20.0, |mut h| {
                for t in ["Name", "Kind", "Length", "Match", "Note"] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(20.0, shown.len(), |mut row| {
                    let f = &library[shown[row.index()]];
                    row.set_selected(selected.as_deref() == Some(f.name.as_str()));
                    row.col(|ui| {
                        crate::modal::cell_label(ui, RichText::new(&f.name).strong());
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, f.kind.as_str());
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, format!("{} bp", f.length));
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, if f.coding { "protein" } else { "DNA" });
                    });
                    row.col(|ui| {
                        crate::modal::cell_label(ui, f.note.as_str());
                    });
                    if row.response().clicked() {
                        pick = Some(f.name.clone());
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
            .and_then(|n| self.library.iter().find(|f| &f.name == n))
            .cloned();
        match sel {
            None => {
                ui.weak("Select an entry to see its sequence.");
            }
            Some(f) => self.edit_entry_ui(ui, run, &f),
        }
    }

    /// The editor for any entry: every field, a live check, Save
    /// (`common-feature-edit`) and Remove (`common-feature-remove`).
    fn edit_entry_ui(&mut self, ui: &mut Ui, run: Runner, f: &CommonFeatureInfo) {
        if self.edit.as_ref().is_none_or(|e| e.orig != f.name) {
            self.edit = Some(EditDraft {
                orig: f.name.clone(),
                form: AddForm {
                    name: f.name.clone(),
                    kind: f.kind.clone(),
                    sequence: f.sequence.clone(),
                    note: f.note.clone(),
                    coding: f.coding,
                },
            });
        }
        let kinds = self.kinds.clone();
        let draft = self.edit.as_mut().expect("set above");
        let form = &mut draft.form;
        egui::Grid::new("cf_edit_form")
            .num_columns(2)
            .spacing([10.0, 6.0])
            .show(ui, |ui| {
                ui.label("Name");
                ui.add(egui::TextEdit::singleline(&mut form.name).desired_width(240.0));
                ui.end_row();
                ui.label("Kind");
                ui.scope(|ui| {
                    egui::ComboBox::from_id_salt("cf_edit_kind")
                        .selected_text(form.kind.clone())
                        .show_ui(ui, |ui| {
                            let f = crate::combo_filter::filter_box(ui, kinds.len());
                            for (key, name) in kinds.iter().filter(|(_, n)| crate::combo_filter::matches(&f, n)) {
                                ui.selectable_value(&mut form.kind, key.clone(), name);
                            }
                        });
                });
                ui.end_row();
                ui.label("Detected by");
                let is_cds = form.kind == "CDS";
                let mut coding = form.coding || is_cds;
                if ui
                    .add_enabled(
                        !is_cds,
                        egui::Checkbox::new(&mut coding, "Protein translation"),
                    )
                    .on_hover_text(
                        "Match on the encoded protein instead of the DNA. Always on for CDS.",
                    )
                    .changed()
                {
                    form.coding = coding;
                }
                ui.end_row();
                ui.label("Note");
                ui.add(egui::TextEdit::singleline(&mut form.note).desired_width(f32::INFINITY));
                ui.end_row();
            });
        ui.add(
            egui::TextEdit::multiline(&mut form.sequence)
                .font(egui::TextStyle::Monospace)
                .hint_text("5'\u{2192}3'")
                .desired_rows(2)
                .desired_width(f32::INFINITY),
        );
        let checked = seqforge_bio::new_common_feature(
            &form.name,
            &form.sequence,
            &form.kind,
            &form.note,
            form.coding,
        );
        let changed = form.name.trim() != f.name
            || form.kind != f.kind
            || form.note.trim() != f.note
            || form.coding != f.coding
            || checked
                .as_ref()
                .is_ok_and(|n| n.sequence != f.sequence || n.name != f.name);
        let form = form.clone();
        let mut save = false;
        let mut remove = false;
        ui.horizontal(|ui| {
            if ui
                .add_enabled(checked.is_ok() && changed, egui::Button::new("Save changes"))
                .on_hover_text("Save the changes to this entry")
                .on_disabled_hover_text("Nothing to save, or the entry is not valid yet")
                .clicked()
            {
                save = true;
            }
            if ui
                .add(egui::Button::new("Remove"))
                .on_hover_text("Delete this entry from the library (asks first)")
                .clicked()
            {
                remove = true;
            }
            match &checked {
                Err(e) => {
                    ui.colored_label(Color32::from_rgb(200, 120, 60), e);
                }
                Ok(n) => {
                    ui.weak(format!("{} bp", n.sequence.len()));
                }
            }
        });
        if save {
            let req = ViewerRequest::CommonFeatureEdit {
                name: f.name.clone(),
                new_name: Some(form.name.clone()),
                sequence: Some(form.sequence.clone()),
                kind: Some(form.kind.clone()),
                note: Some(form.note.clone()),
                coding: Some(form.coding),
            };
            match run(req) {
                Ok(_) => {
                    let name = form.name.split_whitespace().collect::<Vec<_>>().join(" ");
                    self.ok(format!("Saved {name}."));
                    self.selected = Some(name);
                    self.edit = None;
                    self.reload_library(run);
                    // The edit may change what is found in the open sequence.
                    if self.detect.doc.is_some() {
                        self.run_detect(run);
                    }
                }
                Err(e) => self.fail(e),
            }
        }
        if remove {
            self.pending_remove = Some(f.name.clone());
        }
    }

    /// The confirmation for **Remove**; runs
    /// the removal once confirmed (`common-feature-remove`).
    fn confirm_remove(&mut self, ctx: &egui::Context, run: Runner) {
        let Some(name) = self.pending_remove.clone() else {
            return;
        };
        let (title, message, button) = (
            "Remove common feature",
            format!("Remove \"{name}\" from your common-features library?"),
            "Remove",
        );
        match crate::modal::confirm(ctx, title, &message, button) {
            Some(true) => {
                self.pending_remove = None;
                match run(ViewerRequest::CommonFeatureRemove { name: name.clone() }) {
                    Ok(_) => {
                        self.ok(format!("Removed {name}."));
                        self.selected = None;
                        self.edit = None;
                        self.reload_library(run);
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
            "Add your own feature to the library. It is saved in the library file and is \
             detected from then on, in every sequence.",
        );
        ui.add_space(6.0);
        egui::Grid::new("cf_add_form")
            .num_columns(2)
            .spacing([10.0, 8.0])
            .show(ui, |ui| {
                ui.label("Name");
                ui.add(
                    egui::TextEdit::singleline(&mut self.form.name)
                        .hint_text("one or two words, e.g. Lab promoter")
                        .desired_width(300.0),
                );
                ui.end_row();

                ui.label("Kind");
                egui::ComboBox::from_id_salt("cf_add_kind")
                    .selected_text(self.form.kind.clone())
                    .show_ui(ui, |ui| {
                        let f = crate::combo_filter::filter_box(ui, self.kinds.len());
                        for (key, name) in self.kinds.iter().filter(|(_, n)| crate::combo_filter::matches(&f, n)) {
                            ui.selectable_value(&mut self.form.kind, key.clone(), name);
                        }
                    });
                ui.end_row();

                ui.label("Detected by");
                let is_cds = self.form.kind == "CDS";
                ui.vertical(|ui| {
                    let mut coding = self.form.coding || is_cds;
                    if ui
                        .add_enabled(
                            !is_cds,
                            egui::Checkbox::new(&mut coding, "Protein translation (coding sequence)"),
                        )
                        .on_hover_text(
                            "Match on the encoded protein instead of the DNA, so other codon \
                             choices are found too. Always on for CDS; use it for tags and peptides.",
                        )
                        .changed()
                    {
                        self.form.coding = coding;
                    }
                });
                ui.end_row();

                ui.label("Sequence");
                ui.vertical(|ui| {
                    ui.add(
                        egui::TextEdit::multiline(&mut self.form.sequence)
                            .font(egui::TextStyle::Monospace)
                            .hint_text("5'→3'. Paste DNA; spaces, line breaks and numbers are ignored.")
                            .desired_rows(5)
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
                        .hint_text("one-sentence description")
                        .desired_width(520.0),
                );
                ui.end_row();
            });

        ui.add_space(8.0);
        let started = !self.form.name.trim().is_empty() || !self.form.sequence.trim().is_empty();
        let checked = seqforge_bio::new_common_feature(
            &self.form.name,
            &self.form.sequence,
            &self.form.kind,
            &self.form.note,
            self.form.coding,
        );
        match &checked {
            Ok(f) if f.is_coding() => {
                let t = f.translation.as_str();
                let t = if t.len() > 80 {
                    format!("{}…", &t[..80])
                } else {
                    t.to_string()
                };
                ui.label(format!("{} bp · translation {t}", f.sequence.len()));
            }
            Ok(f) => {
                ui.label(format!("{} bp", f.sequence.len()));
            }
            Err(e) if started => {
                ui.colored_label(Color32::from_rgb(200, 120, 60), e);
            }
            Err(_) => {}
        }
        ui.add_space(4.0);
        if ui
            .add_enabled(checked.is_ok(), egui::Button::new("Add to library"))
            .on_hover_text("Save this feature to your library; it is detected from now on")
            .clicked()
        {
            self.submit_add(run);
        }
    }

    /// Send the Add form as `common-feature-add`.
    fn submit_add(&mut self, run: Runner) {
        let req = ViewerRequest::CommonFeatureAdd {
            name: self.form.name.clone(),
            sequence: self.form.sequence.clone(),
            kind: self.form.kind.clone(),
            note: self.form.note.clone(),
            coding: self.form.coding,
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
                self.form = AddForm {
                    kind: self.form.kind.clone(),
                    ..AddForm::default()
                };
                self.reload_library(run);
                // A new entry may now be found in the open sequence.
                if self.detect.doc.is_some() {
                    self.run_detect(run);
                }
                self.tab = Tab::Browse;
            }
            Err(e) => self.fail(e),
        }
    }
}

/// `1-based start..end` of a hit; the end wraps past the origin on a circular
/// molecule.
fn position(h: &DetectedFeature, doc_len: usize) -> String {
    let start = h.span.start + 1;
    let mut end = h.span.start + h.span.len;
    if doc_len > 0 && end > doc_len {
        end -= doc_len;
    }
    format!("{start}..{end}")
}

/// Select a hit on the sequence. A hit that wraps the origin cannot be a single
/// `[start, end)` range, so the caret is moved to its start instead.
fn select_cmd(start: usize, len: usize, doc_len: usize) -> AppCommand {
    if doc_len > 0 && start + len > doc_len {
        AppCommand::Viewer(ViewerRequest::GoTo {
            position: start + 1,
            target: Target::active(),
        })
    } else {
        AppCommand::Viewer(ViewerRequest::Select {
            start: Some(start),
            end: Some(start + len),
            all: false,
            invert: false,
            clear: false,
            target: Target::active(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::Topology;
    use seqforge_session::{Bio, NullHost, Workspace, execute};

    fn workspace_with_doc(cf_path: Option<std::path::PathBuf>) -> Workspace {
        let lib = seqforge_bio::builtin_features();
        let get = |n: &str| lib.iter().find(|f| f.name == n).unwrap().sequence.clone();
        let filler: String = (0..250u32)
            .map(|i| b"ACGT"[((i * 7 + i / 5) % 4) as usize] as char)
            .collect();
        let text = format!(
            "{filler}{}{filler}{}{filler}",
            get("T7 promoter"),
            get("EGFP")
        );
        let mut ws = Workspace::default();
        ws.set_common_features_path(cf_path);
        ws.new_buffer("doc".into(), text.into_bytes(), Topology::Circular);
        ws
    }

    /// Draw the dialog `frames` times against a real session.
    fn draw(
        dialog: &mut CommonFeaturesDialog,
        ws: &mut Workspace,
        cmds: &mut Vec<AppCommand>,
        frames: usize,
    ) {
        let ctx = egui::Context::default();
        for _ in 0..frames {
            let mut run = |req: ViewerRequest| {
                execute(ws, &mut NullHost::default(), &Bio, req)
                    .map(|e| e.response)
                    .map_err(|e| e.to_string())
            };
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                assert!(dialog.show(ctx, &mut run, cmds), "dialog closed itself");
            });
        }
    }

    #[test]
    fn opens_on_detect_with_hits_and_every_tab_renders() {
        let mut ws = workspace_with_doc(None);
        let mut d = CommonFeaturesDialog::new(Some("GATTACAGATTACA".into()));
        let mut cmds = Vec::new();
        draw(&mut d, &mut ws, &mut cmds, 2);
        let names: Vec<_> = d.detect.rows.iter().map(|r| r.hit.name.as_str()).collect();
        assert!(
            names.contains(&"T7 promoter") && names.contains(&"EGFP"),
            "{names:?}"
        );
        assert!(
            d.detect.rows.iter().all(|r| r.checked),
            "new hits start ticked"
        );
        assert_eq!(d.detect.doc.as_ref().map(|(n, _)| n.as_str()), Some("doc"));
        assert!(d.library.len() > 250);

        for tab in [Tab::Browse, Tab::Add, Tab::Detect] {
            d.tab = tab;
            draw(&mut d, &mut ws, &mut cmds, 2);
        }
        d.selected = Some("EGFP".into());
        d.tab = Tab::Browse;
        draw(&mut d, &mut ws, &mut cmds, 2);
        assert!(cmds.is_empty(), "rendering alone queues nothing: {cmds:?}");
    }

    #[test]
    fn without_a_document_detect_explains_and_browse_still_works() {
        let mut ws = Workspace::default();
        let mut d = CommonFeaturesDialog::new(None);
        let mut cmds = Vec::new();
        draw(&mut d, &mut ws, &mut cmds, 2);
        assert!(d.detect.error.is_some());
        assert!(d.detect.rows.is_empty());
        assert!(d.library.len() > 250, "the library loads regardless");
        d.tab = Tab::Browse;
        draw(&mut d, &mut ws, &mut cmds, 1);
    }

    #[test]
    fn add_queues_one_pipeline_command_with_exact_picks_and_refreshes() {
        let mut ws = workspace_with_doc(None);
        let mut d = CommonFeaturesDialog::new(None);
        let mut cmds = Vec::new();
        draw(&mut d, &mut ws, &mut cmds, 1);
        for r in &mut d.detect.rows {
            r.checked = r.hit.name == "EGFP";
        }
        d.queue_add(&mut cmds);
        assert_eq!(cmds.len(), 1);
        let AppCommand::Viewer(ViewerRequest::DetectFeatures {
            add,
            only,
            include_annotated,
            ..
        }) = &cmds[0]
        else {
            panic!("expected detect-features --add, got {:?}", cmds[0])
        };
        assert!(*add && *include_annotated);
        assert_eq!(only.len(), 1);
        assert!(only[0].starts_with("EGFP@"), "{only:?}");
        assert_eq!(d.detect.refresh_in, 3);

        // The command the dialog queued is the one the CLI would run: apply it.
        let AppCommand::Viewer(req) = cmds.remove(0) else {
            unreachable!()
        };
        let resp = execute(&mut ws, &mut NullHost::default(), &Bio, req)
            .unwrap()
            .response;
        let ViewerResponse::DetectedFeatures { added, .. } = resp else {
            panic!()
        };
        assert_eq!(added, 1);
        // After the refresh window the hit is shown as already annotated.
        draw(&mut d, &mut ws, &mut cmds, 4);
        let egfp = d.detect.rows.iter().find(|r| r.hit.name == "EGFP").unwrap();
        assert!(egfp.hit.annotated.is_some());
        assert!(!egfp.checked);
    }

    #[test]
    fn add_form_round_trips_through_the_library_and_is_then_detected() {
        let dir = std::env::temp_dir().join(format!("seqforge-app-cf-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut ws = workspace_with_doc(Some(dir.join("common_features.csv")));
        let mut d = CommonFeaturesDialog::new(None);
        let mut cmds = Vec::new();
        draw(&mut d, &mut ws, &mut cmds, 1);

        d.form.name = "Lab Site".into();
        d.form.kind = "protein_bind".into();
        d.form.sequence = "ACGTACGTACGTACGTACGT".into();
        d.form.note = "Test site.".into();
        let mut run = |req: ViewerRequest| {
            execute(&mut ws, &mut NullHost::default(), &Bio, req)
                .map(|e| e.response)
                .map_err(|e| e.to_string())
        };
        d.submit_add(&mut run);
        assert!(
            d.status.as_ref().is_some_and(|(ok, _)| *ok),
            "{:?}",
            d.status
        );
        assert_eq!(d.tab, Tab::Browse);
        let mine = d
            .library
            .iter()
            .find(|f| f.name == "Lab Site")
            .expect("listed");
        assert!(mine.length == 20);
        assert!(d.form.name.is_empty(), "form cleared");

        // Adding it again is a duplicate: reported, not applied.
        d.form.name = "Lab Site".into();
        d.form.sequence = "TTTTAAAACCCCGGGGTTTT".into();
        d.submit_add(&mut run);
        assert!(d.status.as_ref().is_some_and(|(ok, _)| !*ok));
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn positions_are_one_based_and_wrap_past_the_origin() {
        let hit = |start, len| DetectedFeature {
            name: "x".into(),
            kind: "promoter".into(),
            span: seqforge_core::Span::new(start, len),
            strand: Strand::Forward,
            identity: 1.0,
            mismatches: 0,
            method: "nucleotide".into(),
            note: String::new(),
            annotated: None,
        };
        assert_eq!(position(&hit(0, 10), 100), "1..10");
        assert_eq!(position(&hit(90, 20), 100), "91..10");
        // A wrapping hit cannot be one [start, end) selection: go to its start.
        assert!(matches!(
            select_cmd(90, 20, 100),
            AppCommand::Viewer(ViewerRequest::GoTo { position: 91, .. })
        ));
        assert!(matches!(
            select_cmd(10, 20, 100),
            AppCommand::Viewer(ViewerRequest::Select {
                start: Some(10),
                end: Some(30),
                ..
            })
        ));
    }
}
