//! Tools → Remove Restriction Sites…
//!
//! Two windows. The first asks **which enzymes** (a saved list, or a one-time
//! comma/space-separated list) and whether to **preserve the amino-acid
//! translation** (off by default), then runs the clean-up. The second shows
//! **what was done**: how many sites each enzyme had before and after, every
//! change (position, strand, bases before and after), anything that could not be
//! removed, and — when the protein was to be preserved — the translation check.
//!
//! The clean-up itself is the `clear-sites` verb, run through the same session
//! code as `seqforge clear-sites`; the edit is one undo step, and the report
//! window offers to undo it.
//!
//! **Apply to** chooses what is cleaned: this document, every open document (each edited in
//! place, one undo step each), or every sequence file in the folder open in the Files pane
//! (cleaned copies go to another folder; the originals are never touched). The last two are
//! the `clear-sites-batch` verb and end in a per-document table instead of the detailed report.

use std::path::PathBuf;

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use egui_file_dialog::FileDialog;
use seqforge_core::{
    BatchSiteDocInfo, EnzymeCountInfo, SiteChangeInfo, Strand, Target, UnresolvedSiteInfo, ViewerRequest,
    ViewerResponse,
};

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Source {
    Saved,
    OneTime,
}

/// What the clean-up is applied to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Scope {
    ThisDocument,
    AllOpen,
    Folder,
}

/// The per-document table a batch run ends in.
struct BatchResult {
    scope: String,
    documents: Vec<BatchSiteDocInfo>,
}

impl BatchResult {
    /// What happened to one document, in words.
    fn outcome(d: &BatchSiteDocInfo) -> String {
        if let Some(p) = &d.problem {
            p.clone()
        } else if d.applied {
            "edited in place (Undo restores it)".to_string()
        } else if let Some(out) = &d.out {
            format!("copy written: {out}")
        } else if d.sites_found == 0 {
            "no sites".to_string()
        } else {
            "not changed".to_string()
        }
    }

    /// The table as CSV, for the clipboard.
    fn csv(&self) -> String {
        let quote = |s: &str| format!("\"{}\"", s.replace('"', "\"\""));
        let mut out = String::from("document,sites_found,bases_changed,unresolved,result\n");
        for d in &self.documents {
            out.push_str(&format!(
                "{},{},{},{},{}\n",
                quote(&d.name),
                d.sites_found,
                d.bases_changed,
                d.unresolved,
                quote(&Self::outcome(d))
            ));
        }
        out
    }
}

/// A saved enzyme list, for the picker.
struct SavedList {
    name: String,
    enzymes: usize,
}

pub struct SiteCleanDialog {
    lists: Vec<SavedList>,
    source: Source,
    selected: Option<String>,
    one_time: String,
    preserve_aa: bool,
    error: Option<String>,
    needs_init: bool,
    scope: Scope,
    /// The folder open in the Files pane, if any.
    folder: Option<PathBuf>,
    recursive: bool,
    /// Where the folder's cleaned copies go.
    out_dir: String,
    out_picker: Option<FileDialog>,
    batch: Option<BatchResult>,
    /// Set once the clean-up has run; the app takes it and shows it.
    report: Option<SiteCleanReport>,
    finished: bool,
}

impl SiteCleanDialog {
    pub fn new() -> Self {
        Self {
            lists: Vec::new(),
            source: Source::OneTime,
            selected: None,
            one_time: String::new(),
            preserve_aa: false,
            error: None,
            needs_init: true,
            scope: Scope::ThisDocument,
            folder: None,
            recursive: false,
            out_dir: String::new(),
            out_picker: None,
            batch: None,
            report: None,
            finished: false,
        }
    }

    /// Offer the folder open in the Files pane as a target (and suggest a folder beside it for
    /// the cleaned copies).
    pub fn with_folder(mut self, folder: Option<PathBuf>) -> Self {
        if let Some(f) = &folder {
            let name = f
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| "sequences".to_string());
            self.out_dir = f
                .with_file_name(format!("{name}_cleaned"))
                .display()
                .to_string();
        }
        self.folder = folder;
        self
    }

    /// The finished report, once, for the app to show in its own window.
    pub fn take_report(&mut self) -> Option<SiteCleanReport> {
        self.report.take()
    }

    fn load_lists(&mut self, run: Runner) {
        if let Ok(ViewerResponse::EnzymeLists { lists, default }) = run(ViewerRequest::EnzymeLists)
        {
            self.lists = lists
                .into_iter()
                .map(|l| SavedList {
                    enzymes: l.enzymes.len(),
                    name: l.name,
                })
                .collect();
            if !self.lists.is_empty() {
                self.source = Source::Saved;
                self.selected = default
                    .filter(|d| self.lists.iter().any(|l| &l.name == d))
                    .or_else(|| self.lists.first().map(|l| l.name.clone()));
            }
        }
    }

    fn request(&self, dry_run: bool) -> ViewerRequest {
        let (list, enzymes) = match self.source {
            Source::Saved => (self.selected.clone(), None),
            Source::OneTime => (None, Some(self.one_time.clone())),
        };
        ViewerRequest::ClearSites {
            list,
            enzymes,
            preserve_aa: self.preserve_aa,
            dry_run,
            out: None,
            input: None,
            target: Target::active(),
        }
    }

    /// The batch request for the chosen scope (`ClearSitesBatch`).
    fn batch_request(&self) -> ViewerRequest {
        let (list, enzymes) = match self.source {
            Source::Saved => (self.selected.clone(), None),
            Source::OneTime => (None, Some(self.one_time.clone())),
        };
        let folder = self.scope == Scope::Folder;
        ViewerRequest::ClearSitesBatch {
            list,
            enzymes,
            preserve_aa: self.preserve_aa,
            dry_run: false,
            all_open: self.scope == Scope::AllOpen,
            dir: if folder { self.folder.clone() } else { None },
            recursive: folder && self.recursive,
            out_dir: if folder && !self.out_dir.trim().is_empty() {
                Some(PathBuf::from(self.out_dir.trim()))
            } else {
                None
            },
        }
    }

    /// Run the clean-up. On success the dialog is finished and holds the report (one
    /// document) or shows the per-document table (a batch).
    fn clean(&mut self, run: Runner) {
        let ready = match self.source {
            Source::Saved => self.selected.is_some(),
            Source::OneTime => !self.one_time.trim().is_empty(),
        };
        if !ready {
            self.error = Some("Choose a saved list or type some enzyme names.".to_string());
            return;
        }
        if self.scope != Scope::ThisDocument {
            if self.scope == Scope::Folder && self.out_dir.trim().is_empty() {
                self.error = Some("Choose the folder for the cleaned copies.".to_string());
                return;
            }
            match run(self.batch_request()) {
                Ok(ViewerResponse::SitesClearedBatch { scope, documents }) => {
                    self.batch = Some(BatchResult { scope, documents });
                    self.error = None;
                }
                Ok(_) => self.error = Some("unexpected response".to_string()),
                Err(e) => self.error = Some(e),
            }
            return;
        }
        let name = match run(ViewerRequest::Info {
            input: None,
            target: Target::active(),
        }) {
            Ok(ViewerResponse::DocumentInfo { name, .. }) => name,
            Ok(_) => String::new(),
            Err(e) => {
                self.error = Some(e);
                return;
            }
        };
        match run(self.request(false)) {
            Ok(resp @ ViewerResponse::SitesCleared { .. }) => {
                self.report = SiteCleanReport::from_response(name, self.source_label(), resp);
                self.finished = true;
                self.error = None;
            }
            Ok(_) => self.error = Some("unexpected response".to_string()),
            Err(e) => self.error = Some(e),
        }
    }

    fn source_label(&self) -> String {
        match self.source {
            Source::Saved => format!(
                "saved list \"{}\"",
                self.selected.clone().unwrap_or_default()
            ),
            Source::OneTime => format!("one-time list: {}", self.one_time.trim()),
        }
    }

    /// Draw the dialog. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner) -> bool {
        if self.needs_init {
            self.needs_init = false;
            self.load_lists(run);
        }
        if self.batch.is_some() {
            return self.show_batch(ctx);
        }
        // The folder chooser for the cleaned copies.
        if let Some(picker) = &mut self.out_picker {
            picker.update(ctx);
            if let Some(picked) = picker.picked() {
                self.out_dir = picked.display().to_string();
                self.out_picker = None;
            } else if matches!(
                picker.state(),
                egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled
            ) {
                self.out_picker = None;
            }
        }
        // While the folder picker is up it is the only dialog on screen: this one is modal, so the
        // picker would otherwise open behind it (and its scrolling be blocked).
        if self.out_picker.is_some() {
            return true;
        }
        let mut open = true;
        let mut cancel = false;
        let mut go = false;
        crate::modal::fixed(ctx, "Remove Restriction Sites", egui::vec2(520.0, 600.0))
            .open(&mut open)
            .show(ctx, |ui| crate::modal::scroll(ui, |ui| {
                ui.set_min_width(440.0);
                ui.label(
                    "Changes as few bases as possible so none of the chosen enzymes cut the \
                     sequence, and never creates a new site for one of them.",
                );
                ui.add_space(8.0);

                ui.strong("Enzymes");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut self.source, Source::Saved, "Saved list")
                        .on_hover_text("Remove the sites of the enzymes in one of your saved lists");
                    ui.add_enabled_ui(
                        self.source == Source::Saved && !self.lists.is_empty(),
                        |ui| {
                            let shown = self.selected.clone().unwrap_or_else(|| "—".to_string());
                            egui::ComboBox::from_id_salt("site_clean_list")
                                .selected_text(shown)
                                .show_ui(ui, |ui| {
                                    for l in &self.lists {
                                        ui.selectable_value(
                                            &mut self.selected,
                                            Some(l.name.clone()),
                                            format!("{} ({} enzymes)", l.name, l.enzymes),
                                        );
                                    }
                                });
                        },
                    );
                    if self.lists.is_empty() {
                        ui.weak("none saved yet");
                    }
                });
                ui.horizontal(|ui| {
                    ui.radio_value(&mut self.source, Source::OneTime, "One-time list")
                        .on_hover_text("Type the enzymes to remove, just for this run");
                    ui.add_enabled(
                        self.source == Source::OneTime,
                        egui::TextEdit::singleline(&mut self.one_time)
                            .hint_text("EcoRI, BsaI, BsmBI  (commas or spaces)")
                            .desired_width(280.0),
                    );
                });
                ui.add_space(8.0);

                ui.strong("Apply to");
                ui.radio_value(&mut self.scope, Scope::ThisDocument, "This document")
                    .on_hover_text("Clean the document in the active tab (one undo step)");
                ui.radio_value(&mut self.scope, Scope::AllOpen, "Every open document")
                    .on_hover_text(
                        "Clean each open nucleotide document in place, one undo step each \
                         (proteins are skipped). Nothing is saved until you save it \
                         (clear-sites-batch --all-open)",
                    );
                let folder_label = match &self.folder {
                    Some(f) => format!("Files in the open folder ({})", f.display()),
                    None => "Files in the open folder".to_string(),
                };
                ui.add_enabled_ui(self.folder.is_some(), |ui| {
                    ui.radio_value(&mut self.scope, Scope::Folder, folder_label)
                        .on_hover_text(
                            "Clean every sequence file in the folder shown in the Files pane. \
                             Cleaned copies are written to another folder; the originals are \
                             never changed (clear-sites-batch --dir)",
                        )
                        .on_disabled_hover_text("Open a folder in the Files pane first");
                });
                if self.scope == Scope::Folder {
                    ui.indent("site_clean_folder", |ui| {
                        ui.checkbox(&mut self.recursive, "Include subfolders")
                            .on_hover_text("Also clean the files in the folder's subfolders");
                        ui.horizontal(|ui| {
                            ui.label("Copies go to");
                            ui.add(
                                egui::TextEdit::singleline(&mut self.out_dir)
                                    .desired_width(240.0),
                            )
                            .on_hover_text(
                                "A folder other than the one being cleaned; created if missing",
                            );
                            if ui
                                .button("Choose…")
                                .on_hover_text("Pick the folder for the cleaned copies")
                                .clicked()
                            {
                                let mut d = FileDialog::new();
                                d.pick_directory();
                                self.out_picker = Some(d);
                            }
                        });
                    });
                }
                ui.add_space(8.0);

                ui.checkbox(&mut self.preserve_aa, "Preserve the amino acid translation")
                    .on_hover_text(
                        "Change bases in coding sequence only to synonymous codons, so the protein stays the same",
                    );
                ui.weak(
                    "Off: any base may change. On: bases in coding sequence change only to \
                     synonymous codons. A sequence with no CDS annotated is read as one \
                     reading frame from base 1.",
                );
                if let Some(e) = &self.error {
                    ui.add_space(6.0);
                    ui.colored_label(ui.visuals().error_fg_color, e);
                }
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    if ui
                        .button("Remove sites")
                        .on_hover_text(
                            "Re-code every site of these enzymes (one undo step per document)",
                        )
                        .clicked()
                    {
                        go = true;
                    }
                    if ui
                        .button("Cancel")
                        .on_hover_text("Close without changing the sequence")
                        .clicked()
                    {
                        cancel = true;
                    }
                });
            }));
        if go {
            self.clean(run);
        }
        open && !cancel && !self.finished
    }

    /// The per-document table a batch run ends in. Returns `false` once it should close.
    fn show_batch(&mut self, ctx: &egui::Context) -> bool {
        let mut open = true;
        let mut close = false;
        let Some(batch) = &self.batch else {
            return false;
        };
        crate::modal::fixed(ctx, "Remove Restriction Sites: results", egui::vec2(680.0, 460.0))
            .open(&mut open)
            .show(ctx, |ui| {
                let changed = batch
                    .documents
                    .iter()
                    .filter(|d| d.applied || d.out.is_some())
                    .count();
                ui.label(format!(
                    "{}: {} document(s), {} changed.",
                    batch.scope,
                    batch.documents.len(),
                    changed
                ));
                ui.add_space(6.0);
                let height = (ui.available_height() - 40.0).max(120.0);
                TableBuilder::new(ui)
                    .striped(true)
                    .max_scroll_height(height)
                    .column(Column::initial(190.0).clip(true))
                    .column(Column::auto())
                    .column(Column::auto())
                    .column(Column::remainder().clip(true))
                    .header(20.0, |mut h| {
                        h.col(|ui| {
                            ui.strong("Document");
                        });
                        h.col(|ui| {
                            ui.strong("Sites");
                        });
                        h.col(|ui| {
                            ui.strong("Bases changed");
                        });
                        h.col(|ui| {
                            ui.strong("Result");
                        });
                    })
                    .body(|mut body| {
                        for d in &batch.documents {
                            body.row(20.0, |mut row| {
                                row.col(|ui| {
                                    ui.label(&d.name);
                                });
                                row.col(|ui| {
                                    ui.label(d.sites_found.to_string());
                                });
                                row.col(|ui| {
                                    ui.label(d.bases_changed.to_string());
                                });
                                row.col(|ui| {
                                    let mut text = BatchResult::outcome(d);
                                    if d.unresolved > 0 {
                                        text.push_str(&format!(
                                            " ({} site(s) could not be removed)",
                                            d.unresolved
                                        ));
                                    }
                                    if d.problem.is_some() || d.unresolved > 0 {
                                        ui.colored_label(ui.visuals().warn_fg_color, text);
                                    } else {
                                        ui.label(text);
                                    }
                                });
                            });
                        }
                    });
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    if ui
                        .button("Copy table")
                        .on_hover_text("Copy the results as CSV")
                        .clicked()
                    {
                        ui.ctx().copy_text(batch.csv());
                    }
                    if ui
                        .button("Close")
                        .on_hover_text("Close this window")
                        .clicked()
                    {
                        close = true;
                    }
                });
            });
        open && !close
    }
}

// ── Results ───────────────────────────────────────────────────────────────────

pub struct SiteCleanReport {
    doc: String,
    source: String,
    length: usize,
    enzymes: Vec<EnzymeCountInfo>,
    changes: Vec<SiteChangeInfo>,
    bases_changed: usize,
    unresolved: Vec<UnresolvedSiteInfo>,
    protein_preserved: Option<bool>,
    coding_basis: Option<String>,
    gave_up_early: bool,
}

impl SiteCleanReport {
    fn from_response(doc: String, source: String, r: ViewerResponse) -> Option<Self> {
        let ViewerResponse::SitesCleared {
            sequence_length,
            enzymes,
            changes,
            bases_changed,
            unresolved,
            protein_preserved,
            coding_basis,
            gave_up_early,
            ..
        } = r
        else {
            return None;
        };
        Some(Self {
            doc,
            source,
            length: sequence_length,
            enzymes,
            changes,
            bases_changed,
            unresolved,
            protein_preserved,
            coding_basis,
            gave_up_early,
        })
    }

    fn sites_found(&self) -> usize {
        self.enzymes.iter().map(|e| e.before).sum()
    }

    /// The change log as CSV (the original script's columns).
    pub fn csv(&self) -> String {
        let mut out =
            String::from("enzyme,site,position_1based,strand,original_bases,new_bases,pass\n");
        for c in &self.changes {
            out.push_str(&format!(
                "{},{},{},{},{},{},{}\n",
                c.enzyme,
                c.site,
                c.position + 1,
                strand_char(c.strand),
                c.before,
                c.after,
                c.pass
            ));
        }
        out
    }

    /// A readable summary for the clipboard: counts, then the change log.
    fn text(&self) -> String {
        let mut out = format!("[{}] length={} nt\n", self.doc, self.length);
        for e in self.enzymes.iter().filter(|e| e.before > 0 || e.after > 0) {
            out.push_str(&format!(
                "  {} ({}): before={} after={}\n",
                e.enzyme, e.site, e.before, e.after
            ));
        }
        if self.sites_found() == 0 {
            out.push_str("  No restriction sites found.\n");
        }
        if let Some(ok) = self.protein_preserved {
            out.push_str(&format!(
                "  Translation check: {}\n",
                if ok { "PASS" } else { "FAIL" }
            ));
        }
        out.push('\n');
        out.push_str(&self.csv());
        out
    }

    /// Draw the report. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, cmds: &mut Vec<AppCommand>) -> bool {
        let mut open = true;
        let mut close = false;
        // A fixed size, however many sites there were: the report scrolls inside
        // it, the buttons stay put, and it can never grow off the screen.
        let size = egui::vec2(
            620.0_f32.min(ctx.screen_rect().width() - 40.0),
            480.0_f32.min(ctx.screen_rect().height() - 80.0).max(240.0),
        );
        crate::modal::window(ctx, "Restriction Site Cleanup")
            .collapsible(false)
            .resizable(false)
            .fixed_size(size)
            .constrain(true)
            .open(&mut open)
            .show(ctx, |ui| {
                // Everything but the button row scrolls.
                let body_h = (size.y - 56.0).max(120.0);
                egui::ScrollArea::vertical()
                    .max_height(body_h)
                    .min_scrolled_height(body_h)
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        self.summary(ui);
                        ui.separator();
                        self.tables(ui, cmds);
                    });
                ui.separator();
                ui.horizontal(|ui| {
                    if ui.button("Copy report").clicked() {
                        ui.ctx().copy_text(self.text());
                    }
                    if !self.changes.is_empty()
                        && ui
                            .button("Undo")
                            .on_hover_text("Put every changed base back (one step)")
                            .clicked()
                    {
                        cmds.push(AppCommand::Viewer(ViewerRequest::Undo {
                            target: Target::active(),
                        }));
                        close = true;
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .button("Close")
                            .on_hover_text("Close this report")
                            .clicked()
                        {
                            close = true;
                        }
                    });
                });
            });
        open && !close
    }

    fn summary(&self, ui: &mut Ui) {
        ui.label(RichText::new(&self.doc).strong());
        ui.weak(format!("{} · {} bp", self.source, self.length));
        ui.add_space(4.0);
        let found = self.sites_found();
        if found == 0 {
            ui.label("None of the chosen enzymes cut this sequence. Nothing was changed.");
            return;
        }
        let removed = self.changes.len();
        ui.label(format!(
            "{removed} of {found} site{} removed by changing {} base{}.",
            if found == 1 { "" } else { "s" },
            self.bases_changed,
            if self.bases_changed == 1 { "" } else { "s" },
        ));
        match self.protein_preserved {
            Some(true) => {
                ui.label("Translation: unchanged \u{2714}");
            }
            Some(false) => {
                ui.colored_label(
                    ui.visuals().error_fg_color,
                    "Translation CHANGED — undo and report this",
                );
            }
            None => {
                ui.weak("Translation was not held fixed.");
            }
        }
        if let Some(b) = &self.coding_basis {
            ui.weak(format!("Coding bases: {b}"));
        }
        if !self.unresolved.is_empty() {
            ui.add_space(4.0);
            ui.colored_label(
                ui.visuals().warn_fg_color,
                format!(
                    "{} site{} could not be removed{}:",
                    self.unresolved.len(),
                    if self.unresolved.len() == 1 { "" } else { "s" },
                    if self.protein_preserved.is_some() {
                        " without changing the protein"
                    } else {
                        ""
                    }
                ),
            );
            for u in &self.unresolved {
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    format!(
                        "  {} at {} ({} strand)",
                        u.enzyme,
                        u.position + 1,
                        strand_word(u.strand)
                    ),
                );
            }
        }
        if self.gave_up_early {
            ui.colored_label(
                ui.visuals().warn_fg_color,
                "A search stopped at its work limit; some sites may be removable.",
            );
        }
    }

    fn tables(&self, ui: &mut Ui, cmds: &mut Vec<AppCommand>) {
        let counted: Vec<&EnzymeCountInfo> = self
            .enzymes
            .iter()
            .filter(|e| e.before > 0 || e.after > 0)
            .collect();
        if !counted.is_empty() {
            ui.strong("Sites per enzyme");
            egui::Grid::new("site_clean_counts")
                .num_columns(4)
                .spacing([16.0, 2.0])
                .show(ui, |ui| {
                    ui.weak("Enzyme");
                    ui.weak("Site");
                    ui.weak("Before");
                    ui.weak("After");
                    ui.end_row();
                    for e in counted {
                        ui.label(&e.enzyme);
                        ui.monospace(&e.site);
                        ui.label(e.before.to_string());
                        if e.after == 0 {
                            ui.label("0");
                        } else {
                            ui.colored_label(ui.visuals().warn_fg_color, e.after.to_string());
                        }
                        ui.end_row();
                    }
                });
            ui.add_space(6.0);
        }
        if self.changes.is_empty() {
            return;
        }
        ui.strong("Changes");
        let mut goto: Option<(usize, usize)> = None;
        // No scroll of its own: the whole report scrolls as one.
        TableBuilder::new(ui)
            .striped(true)
            .vscroll(false)
            .sense(egui::Sense::click())
            .column(Column::auto().at_least(80.0))
            .column(Column::auto().at_least(70.0))
            .column(Column::auto().at_least(40.0))
            .column(Column::auto().at_least(150.0))
            .column(Column::remainder())
            .header(18.0, |mut h| {
                for t in ["Enzyme", "Position", "Strand", "Bases", "Pass"] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(18.0, self.changes.len(), |mut row| {
                    let c = &self.changes[row.index()];
                    row.col(|ui| {
                        ui.label(&c.enzyme);
                    });
                    row.col(|ui| {
                        ui.monospace((c.position + 1).to_string());
                    });
                    row.col(|ui| {
                        ui.label(strand_char(c.strand).to_string());
                    });
                    row.col(|ui| {
                        ui.monospace(format!("{} \u{2192} {}", c.before, c.after));
                    });
                    row.col(|ui| {
                        ui.label(c.pass.to_string());
                    });
                    if row.response().clicked() {
                        goto = Some((c.position, c.before.len()));
                    }
                });
            });
        if let Some((start, len)) = goto {
            // A site across the origin cannot be one [start, end) range: move the
            // caret to its start instead.
            let end = start + len;
            cmds.push(if end > self.length {
                AppCommand::Viewer(ViewerRequest::GoTo {
                    position: start + 1,
                    target: Target::active(),
                })
            } else {
                AppCommand::Viewer(ViewerRequest::Select {
                    start: Some(start),
                    end: Some(end),
                    all: false,
                    invert: false,
                    clear: false,
                    target: Target::active(),
                })
            });
        }
    }
}

fn strand_char(s: Strand) -> char {
    if s == Strand::Reverse { '-' } else { '+' }
}

fn strand_word(s: Strand) -> &'static str {
    if s == Strand::Reverse {
        "reverse"
    } else {
        "forward"
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::Topology;
    use seqforge_session::{Bio, NullHost, Workspace, execute};

    fn ws_with(seq: &str) -> Workspace {
        let mut ws = Workspace::default();
        ws.new_buffer("doc".into(), seq.as_bytes().to_vec(), Topology::Linear);
        ws
    }

    fn runner(
        ws: &mut Workspace,
    ) -> impl FnMut(ViewerRequest) -> Result<ViewerResponse, String> + '_ {
        |req| {
            execute(ws, &mut NullHost::default(), &Bio, req)
                .map(|e| e.response)
                .map_err(|e| e.to_string())
        }
    }

    fn draw_dialog(d: &mut SiteCleanDialog, ws: &mut Workspace) -> bool {
        let ctx = egui::Context::default();
        let mut keep = true;
        let mut run = runner(ws);
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            keep = d.show(ctx, &mut run);
        });
        keep
    }

    #[test]
    fn options_dialog_renders_and_defaults_to_not_preserving_the_protein() {
        let mut ws = ws_with("ATGAAAGAATTCGGGTAA");
        let mut d = SiteCleanDialog::new();
        assert!(draw_dialog(&mut d, &mut ws));
        assert!(!d.preserve_aa, "off by default");
        assert_eq!(
            d.source,
            Source::OneTime,
            "no saved lists in a bare workspace"
        );
    }

    #[test]
    fn cleaning_edits_the_document_and_hands_back_a_report() {
        let mut ws = ws_with("ATGAAAGAATTCGGGAAGCTTTAA");
        let mut d = SiteCleanDialog::new();
        draw_dialog(&mut d, &mut ws);
        d.one_time = "EcoRI, HindIII".into();
        d.preserve_aa = true;
        {
            let mut run = runner(&mut ws);
            d.clean(&mut run);
        }
        assert!(d.finished && d.error.is_none());
        let mut report = d.take_report().expect("a report");
        assert_eq!(report.changes.len(), 2);
        assert_eq!(report.protein_preserved, Some(true));
        assert_eq!(report.sites_found(), 2);
        assert!(
            report
                .csv()
                .starts_with("enzyme,site,position_1based,strand,")
        );
        assert_eq!(report.csv().lines().count(), 3);
        assert!(report.text().contains("Translation check: PASS"));

        // The document really changed, and the report window renders and can undo.
        let vid = ws.active_view().unwrap().id;
        let now = ws
            .with_buffer(vid, |_, b, _| String::from_utf8(b.text.clone()).unwrap())
            .unwrap();
        assert!(!now.contains("GAATTC") && !now.contains("AAGCTT"), "{now}");
        let ctx = egui::Context::default();
        let mut cmds = Vec::new();
        for _ in 0..2 {
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                assert!(report.show(ctx, &mut cmds));
            });
        }
        assert!(cmds.is_empty());
    }

    #[test]
    fn a_missing_choice_or_a_bad_enzyme_stays_open_with_a_reason() {
        let mut ws = ws_with("AAAGAATTCAAA");
        let mut d = SiteCleanDialog::new();
        draw_dialog(&mut d, &mut ws);
        {
            let mut run = runner(&mut ws);
            d.clean(&mut run);
        }
        assert!(!d.finished && d.error.as_deref().is_some_and(|e| e.contains("Choose")));
        d.one_time = "EcoRI, Notzyme".into();
        {
            let mut run = runner(&mut ws);
            d.clean(&mut run);
        }
        assert!(!d.finished && d.error.as_deref().is_some_and(|e| e.contains("Notzyme")));
        assert!(d.take_report().is_none());
    }

    /// The window must not grow with the amount of work done: a big clean-up
    /// scrolls inside the same fixed frame (it used to stretch off the screen).
    #[test]
    fn the_report_window_keeps_one_size_however_many_sites_there_were() {
        let report = |n: usize| SiteCleanReport {
            doc: "doc".into(),
            source: "one-time list".into(),
            length: 100_000,
            enzymes: (0..n.min(40))
                .map(|i| EnzymeCountInfo {
                    enzyme: format!("Enz{i}"),
                    site: "GGTCTC".into(),
                    before: 5,
                    after: 0,
                })
                .collect(),
            changes: (0..n)
                .map(|i| SiteChangeInfo {
                    enzyme: format!("Enz{}", i % 40),
                    site: "GGTCTC".into(),
                    position: i * 10,
                    strand: Strand::Forward,
                    before: "GGTCTC".into(),
                    after: "AGTCTC".into(),
                    pass: 1,
                })
                .collect(),
            bases_changed: n,
            unresolved: (0..n.min(30))
                .map(|i| UnresolvedSiteInfo {
                    enzyme: "X".into(),
                    position: i,
                    strand: Strand::Reverse,
                })
                .collect(),
            protein_preserved: Some(true),
            coding_basis: Some("2 coding feature(s)".into()),
            gave_up_early: false,
        };
        let size_for = |n: usize| {
            let ctx = egui::Context::default();
            let mut r = report(n);
            let mut cmds = Vec::new();
            for _ in 0..3 {
                let _ = ctx.run(egui::RawInput::default(), |ctx| {
                    r.show(ctx, &mut cmds);
                });
            }
            ctx.memory(|m| m.area_rect(egui::Id::new("Restriction Site Cleanup")))
                .expect("the window was laid out")
                .size()
        };
        let (small, big) = (size_for(2), size_for(800));
        assert!(
            (small - big).abs().max_elem() < 1.0,
            "window grew: {small:?} -> {big:?}"
        );
        // 480 of content plus the window frame and title bar.
        assert!(big.y <= 480.0 + 40.0, "{big:?}");
    }

    #[test]
    fn a_clean_sequence_reports_nothing_found() {
        let mut ws = ws_with("ATGAAAGGGTAA");
        let mut d = SiteCleanDialog::new();
        draw_dialog(&mut d, &mut ws);
        d.one_time = "EcoRI".into();
        {
            let mut run = runner(&mut ws);
            d.clean(&mut run);
        }
        let mut r = d.take_report().unwrap();
        assert_eq!(r.sites_found(), 0);
        assert!(r.changes.is_empty());
        let ctx = egui::Context::default();
        let mut cmds = Vec::new();
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            r.show(ctx, &mut cmds);
        });
    }

    #[test]
    fn no_document_is_reported_not_a_panic() {
        let mut ws = Workspace::default();
        let mut d = SiteCleanDialog::new();
        draw_dialog(&mut d, &mut ws);
        d.one_time = "EcoRI".into();
        {
            let mut run = runner(&mut ws);
            d.clean(&mut run);
        }
        assert!(!d.finished && d.error.is_some());
    }
    #[test]
    fn a_batch_over_every_open_document_ends_in_the_results_table() {
        let mut ws = ws_with("AAAGAATTCAAA");
        ws.new_buffer("second".into(), b"CCCCCCCCCCCC".to_vec(), Topology::Linear);
        let mut d = SiteCleanDialog::new();
        d.scope = Scope::AllOpen;
        d.one_time = "EcoRI".into();
        {
            let mut run = runner(&mut ws);
            d.clean(&mut run);
        }
        let batch = d.batch.as_ref().expect("a batch run keeps its table");
        assert_eq!(batch.documents.len(), 2);
        assert_eq!(batch.documents.iter().filter(|x| x.applied).count(), 1);
        assert!(batch.csv().starts_with("document,sites_found"));
        assert!(!d.finished && d.report.is_none(), "no single-document report");
        assert!(draw_dialog(&mut d, &mut ws), "the table window stays open");
        // a folder run needs somewhere to put the copies
        let mut f = SiteCleanDialog::new();
        f.scope = Scope::Folder;
        f.one_time = "EcoRI".into();
        {
            let mut run = runner(&mut ws);
            f.clean(&mut run);
        }
        assert!(f.batch.is_none() && f.error.is_some());
    }
}
