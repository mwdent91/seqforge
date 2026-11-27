//! **Tools → Reverse Translate…** (protein → DNA) and **Tools → Translate to Protein…**
//! (DNA → protein): the two ways between a DNA document and a protein one. A
//! document keeps its type for life, so each makes a *new* document.
//!
//! Both are faces over verbs (`reverse-translate`, `reverse-translate-batch`,
//! `translate-to-document`): they only build the request, which the app runs and docks as
//! new tabs.
//!
//! Reverse Translate has **Apply to** (this protein, every open protein, or the files in the
//! folder open in the Files pane) and a **Codon optimization** section, all off by default:
//! a GC target, restriction sites to avoid (a saved list or typed names) and direct repeats
//! to avoid.

use std::path::PathBuf;
use std::sync::mpsc::{Receiver, TryRecvError, channel};

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use egui_file_dialog::FileDialog;
use seqforge_bio::ReverseMethod;
use seqforge_core::{CodonTableInfo, ReverseDocInfo, Target, ViewerRequest, ViewerResponse};

use crate::align_dialog::Runner;

/// What a dialog wants after a frame.
#[derive(Debug)]
pub enum Outcome {
    Keep,
    Close,
    /// Close, and run this request.
    Run(Box<ViewerRequest>),
}

/// A codon table being downloaded in the background.
struct Fetch {
    taxon: u32,
    rx: Receiver<Result<(), String>>,
}

/// What a reverse translation is applied to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Scope {
    ThisProtein,
    AllOpen,
    Folder,
}

/// How the avoided restriction sites are named.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SiteSource {
    Saved,
    Typed,
}

pub struct ReverseDialog {
    scope: Scope,
    /// The folder open in the Files pane, if any.
    folder: Option<PathBuf>,
    recursive: bool,
    out_dir: String,
    out_picker: Option<FileDialog>,
    /// `true`: GenBank files (keep the CDS and features); `false`: FASTA.
    genbank: bool,
    // Codon optimization (all off by default).
    gc_on: bool,
    gc_target: f64,
    sites_on: bool,
    site_source: SiteSource,
    site_lists: Vec<String>,
    site_list: Option<String>,
    site_names: String,
    repeats_on: bool,
    repeat_len: usize,
    tables: Vec<CodonTableInfo>,
    loaded: bool,
    /// The chosen table's key.
    table: String,
    /// The taxon ID typed for a table to download.
    taxon_text: String,
    fetch: Option<Fetch>,
    /// The outcome of the last download: `(ok, message)`.
    status: Option<(bool, String)>,
    method: ReverseMethod,
    add_stop: bool,
    /// Reverse-translate the selection only.
    use_selection: bool,
    name: String,
    /// The active document is a protein (so "This protein" applies).
    has_active_protein: bool,
    /// How many proteins are open (so "Every open protein" applies).
    open_proteins: usize,
    /// The picker for the folder of proteins.
    src_picker: Option<FileDialog>,
}

impl ReverseDialog {
    pub fn new(has_selection: bool) -> Self {
        Self {
            scope: Scope::ThisProtein,
            folder: None,
            recursive: false,
            out_dir: String::new(),
            out_picker: None,
            genbank: true,
            gc_on: false,
            gc_target: 50.0,
            sites_on: false,
            site_source: SiteSource::Typed,
            site_lists: Vec::new(),
            site_list: None,
            site_names: String::new(),
            repeats_on: false,
            repeat_len: 8,
            tables: Vec::new(),
            loaded: false,
            table: "human".to_string(),
            taxon_text: String::new(),
            fetch: None,
            status: None,
            method: ReverseMethod::MostFrequent,
            add_stop: false,
            use_selection: has_selection,
            name: String::new(),
            has_active_protein: true,
            open_proteins: 1,
            src_picker: None,
        }
    }

    /// Say what is open: with no active protein "This protein" is grayed out, with no open protein
    /// so is "Every open protein", and the dialog starts on the first choice that applies.
    pub fn with_documents(mut self, has_active_protein: bool, open_proteins: usize) -> Self {
        self.has_active_protein = has_active_protein;
        self.open_proteins = open_proteins;
        self.scope = if has_active_protein {
            Scope::ThisProtein
        } else if open_proteins > 0 {
            Scope::AllOpen
        } else {
            Scope::Folder
        };
        self
    }

    /// Offer the folder open in the Files pane as a target (and suggest a folder beside it
    /// for the DNA files).
    pub fn with_folder(mut self, folder: Option<PathBuf>) -> Self {
        if let Some(f) = &folder {
            let name = f
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_else(|| "proteins".to_string());
            self.out_dir = f
                .with_file_name(format!("{name}_dna"))
                .display()
                .to_string();
        }
        self.folder = folder;
        self
    }

    /// Take `dir` as the folder of proteins (and suggest a folder beside it for the DNA files when
    /// none was chosen).
    fn set_folder(&mut self, dir: PathBuf) {
        if self.out_dir.trim().is_empty() {
            let name = dir
                .file_name()
                .map_or_else(|| "proteins".to_string(), |n| n.to_string_lossy().into_owned());
            self.out_dir = dir.with_file_name(format!("{name}_dna")).display().to_string();
        }
        self.folder = Some(dir);
    }

    /// The optimization options, each `None` while its box is unticked.
    #[allow(clippy::type_complexity)]
    fn optimization(&self) -> (Option<f64>, Option<String>, Option<String>, Option<usize>) {
        let sites = self.sites_on;
        (
            self.gc_on.then_some(self.gc_target),
            (sites && self.site_source == SiteSource::Typed && !self.site_names.trim().is_empty())
                .then(|| self.site_names.trim().to_string()),
            (sites && self.site_source == SiteSource::Saved)
                .then(|| self.site_list.clone())
                .flatten(),
            self.repeats_on.then_some(self.repeat_len),
        )
    }

    /// The request these choices describe: `reverse-translate` for one protein,
    /// `reverse-translate-batch` for every open protein or a folder.
    pub fn request(&self, selection: Option<(usize, usize)>) -> ViewerRequest {
        let (gc_target, avoid_sites, avoid_list, avoid_repeats) = self.optimization();
        if self.scope != Scope::ThisProtein {
            let folder = self.scope == Scope::Folder;
            return ViewerRequest::ReverseTranslateBatch {
                table: self.table.clone(),
                pick: self.method.word().to_string(),
                add_stop: self.add_stop,
                gc_target,
                avoid_sites,
                avoid_list,
                avoid_repeats,
                all_open: !folder,
                dir: folder.then(|| self.folder.clone()).flatten(),
                recursive: folder && self.recursive,
                out_dir: (folder && !self.out_dir.trim().is_empty())
                    .then(|| PathBuf::from(self.out_dir.trim())),
                format: if self.genbank { "gb" } else { "fasta" }.to_string(),
            };
        }
        let range = selection.filter(|_| self.use_selection);
        let name = self.name.trim();
        ViewerRequest::ReverseTranslate {
            table: self.table.clone(),
            pick: self.method.word().to_string(),
            start: range.map(|r| r.0),
            end: range.map(|r| r.1),
            add_stop: self.add_stop,
            name: (!name.is_empty()).then(|| name.to_string()),
            out: None,
            gc_target,
            avoid_sites,
            avoid_list,
            avoid_repeats,
            target: Target::active(),
        }
    }

    fn reload(&mut self, run: Runner) {
        if let Ok(ViewerResponse::CodonTables { tables, .. }) =
            run(ViewerRequest::CodonTables { fetch: None })
        {
            self.tables = tables;
        }
        if let Ok(ViewerResponse::EnzymeLists { lists, default }) = run(ViewerRequest::EnzymeLists)
        {
            self.site_lists = lists.into_iter().map(|l| l.name).collect();
            self.site_list = default
                .filter(|d| self.site_lists.contains(d))
                .or_else(|| self.site_lists.first().cloned());
            if !self.site_lists.is_empty() {
                self.site_source = SiteSource::Saved;
            }
        }
        self.loaded = true;
    }

    /// Start downloading the table for the taxon ID typed in.
    fn start_fetch(&mut self, ctx: &egui::Context) {
        let Ok(taxon) = self.taxon_text.trim().parse::<u32>() else {
            self.status = Some((
                false,
                "A taxon ID is a number, e.g. 9913 for cattle.".into(),
            ));
            return;
        };
        let (tx, rx) = channel();
        let repaint = ctx.clone();
        std::thread::spawn(move || {
            let mut ws = seqforge_session::Workspace::default();
            ws.set_config_dir(Some(seqforge_session::config_dir()));
            let r = seqforge_session::execute_bio(
                &mut ws,
                &mut seqforge_session::NullHost::default(),
                ViewerRequest::CodonTables { fetch: Some(taxon) },
            )
            .map(|_| ())
            .map_err(|e| e.to_string());
            let _ = tx.send(r);
            repaint.request_repaint();
        });
        self.status = Some((true, format!("Fetching taxon {taxon}\u{2026}")));
        self.fetch = Some(Fetch { taxon, rx });
    }

    /// Pick up a finished download.
    fn poll_fetch(&mut self, run: Runner) {
        let Some(f) = &self.fetch else { return };
        match f.rx.try_recv() {
            Ok(Ok(())) => {
                let taxon = f.taxon;
                self.fetch = None;
                self.reload(run);
                self.table = taxon.to_string();
                self.status = Some((true, format!("Kept the table for taxon {taxon}.")));
            }
            Ok(Err(e)) => {
                self.fetch = None;
                self.status = Some((false, e));
            }
            Err(TryRecvError::Empty) => {}
            Err(TryRecvError::Disconnected) => {
                self.fetch = None;
                self.status = Some((false, "the download stopped unexpectedly".into()));
            }
        }
    }

    /// Draw the dialog. `selection` is the active protein's selected range, if any.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        run: Runner,
        selection: Option<(usize, usize)>,
    ) -> Outcome {
        if !self.loaded {
            self.reload(run);
        }
        self.poll_fetch(run);
        self.use_selection &= selection.is_some();
        // The chooser for the folder of proteins.
        if let Some(picker) = &mut self.src_picker {
            picker.update(ctx);
            if let Some(picked) = picker.picked().map(std::path::Path::to_path_buf) {
                self.set_folder(picked);
                self.scope = Scope::Folder;
                self.src_picker = None;
            } else if matches!(
                picker.state(),
                egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled
            ) {
                self.src_picker = None;
            }
        }
        // The folder chooser for the DNA files.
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

        let mut outcome = Outcome::Keep;
        // While a file picker is up it is the only dialog on screen: this one is modal, so the picker
        // would otherwise open behind it (and its scrolling be blocked by the layer above it).
        if self.out_picker.is_some() || self.src_picker.is_some() {
            return outcome;
        }
        let mut open = true;
        const BODY_H: f32 = 430.0;
        crate::modal::fixed(ctx, "Reverse Translate", egui::vec2(560.0, BODY_H + 70.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), BODY_H), |ui| {
                    crate::modal::scroll(ui, |ui| self.body(ui, ctx, selection));
                });
                ui.separator();
                ui.horizontal(|ui| {
                    let folder_ready = self.scope != Scope::Folder
                        || (self.folder.is_some() && !self.out_dir.trim().is_empty());
                    if ui
                        .add_enabled(
                            self.fetch.is_none() && folder_ready,
                            egui::Button::new("Reverse translate"),
                        )
                        .on_hover_text(
                            "Write DNA for the protein as a new document, or for every protein \
                             chosen under Apply to (reverse-translate, reverse-translate-batch)",
                        )
                        .on_disabled_hover_text("Choose the folder of proteins and the folder for the DNA files first")
                        .clicked()
                    {
                        outcome = Outcome::Run(Box::new(self.request(selection)));
                    }
                    if ui
                        .button("Cancel")
                        .on_hover_text("Close without doing anything")
                        .clicked()
                    {
                        outcome = Outcome::Close;
                    }
                });
            });
        if !open && matches!(outcome, Outcome::Keep) {
            outcome = Outcome::Close;
        }
        outcome
    }

    /// The Codon optimization section: every option off until ticked.
    fn optimization_body(&mut self, ui: &mut Ui) {
        ui.weak(
            "After choosing codons by usage, swap synonymous codons (the protein never \
             changes) to meet these. Restriction sites matter most, then repeats, then GC.",
        );
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.gc_on, "Aim for GC content of")
                .on_hover_text("Steer the whole sequence's G+C toward this percentage");
            ui.add_enabled(
                self.gc_on,
                egui::DragValue::new(&mut self.gc_target)
                    .range(20.0..=80.0)
                    .suffix("%")
                    .speed(0.5),
            )
            .on_hover_text("Target GC content, percent");
        });
        ui.checkbox(&mut self.sites_on, "Avoid restriction sites")
            .on_hover_text(
                "Leave these enzymes' recognition sites out of the DNA, on either strand and \
                 across codon boundaries",
            );
        ui.add_enabled_ui(self.sites_on, |ui| {
            ui.indent("rt_sites", |ui| {
                ui.horizontal(|ui| {
                    ui.radio_value(&mut self.site_source, SiteSource::Saved, "Saved list")
                        .on_hover_text("Avoid the sites of the enzymes in one of your saved lists");
                    ui.add_enabled_ui(
                        self.site_source == SiteSource::Saved && !self.site_lists.is_empty(),
                        |ui| {
                            egui::ComboBox::from_id_salt("rt_site_list")
                                .selected_text(
                                    self.site_list.clone().unwrap_or_else(|| "\u{2014}".into()),
                                )
                                .show_ui(ui, |ui| {
                                    for l in &self.site_lists {
                                        ui.selectable_value(
                                            &mut self.site_list,
                                            Some(l.clone()),
                                            l,
                                        );
                                    }
                                });
                        },
                    );
                    if self.site_lists.is_empty() {
                        ui.weak("none saved yet");
                    }
                });
                ui.horizontal(|ui| {
                    ui.radio_value(&mut self.site_source, SiteSource::Typed, "Names")
                        .on_hover_text("Type the enzymes to avoid");
                    ui.add_enabled(
                        self.site_source == SiteSource::Typed,
                        egui::TextEdit::singleline(&mut self.site_names)
                            .hint_text("BsaI, BsmBI, EcoRI  (commas or spaces)")
                            .desired_width(260.0),
                    );
                });
            });
        });
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.repeats_on, "Avoid direct repeats of")
                .on_hover_text(
                    "Break up any stretch of this many bases or more that occurs twice in the DNA",
                );
            ui.add_enabled(
                self.repeats_on,
                egui::DragValue::new(&mut self.repeat_len)
                    .range(4..=30)
                    .suffix(" bases"),
            )
            .on_hover_text("Shortest repeat to avoid");
            ui.label("or more");
        });
    }

    fn body(&mut self, ui: &mut Ui, ctx: &egui::Context, selection: Option<(usize, usize)>) {
        ui.label(RichText::new("Species").strong());
        egui::ComboBox::from_id_salt("rt_table")
            .selected_text(
                self.tables
                    .iter()
                    .find(|t| t.key == self.table)
                    .map_or_else(|| self.table.clone(), |t| t.name.clone()),
            )
            .width(380.0)
            .show_ui(ui, |ui| {
                for t in &self.tables {
                    let label = if t.builtin {
                        t.name.clone()
                    } else {
                        format!("{} (kept)", t.name)
                    };
                    if ui
                        .selectable_label(self.table == t.key, label)
                        .on_hover_text(&t.source)
                        .clicked()
                    {
                        self.table = t.key.clone();
                    }
                }
            })
            .response
            .on_hover_text(
                "How often each codon is used by the species: the six that ship, and any \
                 you have fetched",
            );
        ui.horizontal(|ui| {
            ui.label("Another species, by NCBI taxon ID");
            ui.add(
                egui::TextEdit::singleline(&mut self.taxon_text)
                    .hint_text("e.g. 9913")
                    .desired_width(80.0),
            )
            .on_hover_text("The taxon ID of the species (from NCBI Taxonomy)");
            if ui
                .add_enabled(self.fetch.is_none(), egui::Button::new("Fetch"))
                .on_hover_text(
                    "Download its codon usage from the Kazusa Codon Usage Database and keep it \
                     for next time (codon-tables --fetch)",
                )
                .clicked()
            {
                self.start_fetch(ctx);
            }
            if self.fetch.is_some() {
                ui.spinner();
            }
        });
        if let Some((ok, msg)) = &self.status {
            let colour = if *ok {
                ui.visuals().text_color()
            } else {
                ui.visuals().error_fg_color
            };
            ui.colored_label(colour, msg);
        }

        ui.add_space(8.0);
        ui.label(RichText::new("Choosing a codon").strong());
        for (method, name, hint) in ReverseMethod::ALL {
            ui.radio_value(&mut self.method, method, name)
                .on_hover_text(hint);
        }
        ui.add_space(8.0);
        ui.label(RichText::new("Apply to").strong());
        ui.add_enabled_ui(self.has_active_protein, |ui| {
            ui.radio_value(&mut self.scope, Scope::ThisProtein, "This protein")
                .on_hover_text("Reverse-translate the protein in the active tab")
                .on_disabled_hover_text("The active tab is not a protein (or nothing is open)");
        });
        ui.add_enabled_ui(self.open_proteins > 0, |ui| {
            ui.radio_value(
                &mut self.scope,
                Scope::AllOpen,
                format!("Every open protein ({})", self.open_proteins),
            )
            .on_hover_text(
                "Make a new DNA document for each open protein (other documents are skipped) \
                 (reverse-translate-batch --all-open)",
            )
            .on_disabled_hover_text("No protein is open");
        });
        ui.radio_value(&mut self.scope, Scope::Folder, "Protein files in a folder")
            .on_hover_text(
                "Write a DNA file for every protein file in a folder, with nothing opened \
                 (reverse-translate-batch --dir)",
            );
        if self.scope == Scope::Folder {
            ui.indent("rt_folder", |ui| {
                ui.horizontal(|ui| {
                    ui.label("Proteins in");
                    let shown = self
                        .folder
                        .as_ref()
                        .map_or_else(|| "no folder chosen".to_string(), |f| f.display().to_string());
                    ui.label(shown);
                    if ui
                        .button("Choose\u{2026}")
                        .on_hover_text("Pick the folder of protein files (GenBank or FASTA)")
                        .clicked()
                    {
                        let mut d = FileDialog::new();
                        d.pick_directory();
                        self.src_picker = Some(d);
                    }
                });
                ui.checkbox(&mut self.recursive, "Include subfolders")
                    .on_hover_text("Also translate the files in the folder's subfolders");
                ui.horizontal(|ui| {
                    ui.label("DNA files go to");
                    ui.add(egui::TextEdit::singleline(&mut self.out_dir).desired_width(230.0))
                        .on_hover_text(
                            "A folder other than the one being translated; created if missing",
                        );
                    if ui
                        .button("Choose\u{2026}")
                        .on_hover_text("Pick the folder for the DNA files")
                        .clicked()
                    {
                        let mut d = FileDialog::new();
                        d.pick_directory();
                        self.out_picker = Some(d);
                    }
                });
                ui.horizontal(|ui| {
                    ui.label("Format");
                    ui.radio_value(&mut self.genbank, true, "GenBank")
                        .on_hover_text("Keeps the CDS and the protein's features");
                    ui.radio_value(&mut self.genbank, false, "FASTA")
                        .on_hover_text("The sequence only");
                });
            });
        }
        ui.add_space(8.0);
        egui::CollapsingHeader::new(RichText::new("Codon optimization").strong())
            .default_open(false)
            .show(ui, |ui| self.optimization_body(ui));
        ui.add_space(8.0);
        ui.label(RichText::new("What to translate").strong());
        if self.scope != Scope::ThisProtein {
            ui.label("The whole of each protein");
        } else {
            match selection {
                Some((s, e)) => {
                    ui.radio_value(
                        &mut self.use_selection,
                        true,
                        format!("The selection (residues {}\u{2013}{})", s + 1, e),
                    )
                    .on_hover_text("Reverse-translate only the selected residues");
                    ui.radio_value(&mut self.use_selection, false, "The whole protein")
                        .on_hover_text("Reverse-translate every residue");
                }
                None => {
                    ui.label("The whole protein");
                }
            }
        }
        ui.checkbox(&mut self.add_stop, "End with a stop codon")
            .on_hover_text(
                "Add a stop codon (chosen the same way) unless the protein already ends in *",
            );
        ui.add_enabled_ui(self.scope == Scope::ThisProtein, |ui| {
            ui.horizontal(|ui| {
                ui.label("Name");
                ui.add(
                    egui::TextEdit::singleline(&mut self.name)
                        .hint_text("optional")
                        .desired_width(f32::INFINITY),
                )
                .on_hover_text("A name for the new DNA document (default: the protein's name)");
            });
        });
        ui.weak(
            "The DNA opens as a new document with a CDS over all of it and the protein's \
             features carried across.",
        );
    }
}

/// **Translate to Protein…**: a DNA range as a new protein document.
pub struct TranslateDialog {
    strand_reverse: bool,
    frame: usize,
    to_stop: bool,
    use_selection: bool,
    name: String,
}

impl TranslateDialog {
    pub fn new(has_selection: bool) -> Self {
        Self {
            strand_reverse: false,
            frame: 1,
            to_stop: false,
            use_selection: has_selection,
            name: String::new(),
        }
    }

    /// The `translate-to-document` request these choices describe.
    pub fn request(&self, selection: Option<(usize, usize)>) -> ViewerRequest {
        let range = selection.filter(|_| self.use_selection);
        let name = self.name.trim();
        ViewerRequest::TranslateToDocument {
            start: range.map(|r| r.0),
            end: range.map(|r| r.1),
            strand: if self.strand_reverse { "-" } else { "+" }.to_string(),
            frame: self.frame,
            to_stop: self.to_stop,
            name: (!name.is_empty()).then(|| name.to_string()),
            out: None,
            target: Target::active(),
        }
    }

    pub fn show(&mut self, ctx: &egui::Context, selection: Option<(usize, usize)>) -> Outcome {
        self.use_selection &= selection.is_some();
        let mut outcome = Outcome::Keep;
        let mut open = true;
        crate::modal::fixed(ctx, "Translate to Protein", egui::vec2(460.0, 380.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), 300.0), |ui| {
                    crate::modal::scroll(ui, |ui| {
                        ui.label(RichText::new("What to translate").strong());
                        match selection {
                            Some((s, e)) => {
                                ui.radio_value(&mut self.use_selection, true, format!("The selection ({}\u{2013}{})", s + 1, e))
                                    .on_hover_text("Translate only the selected bases");
                                ui.radio_value(&mut self.use_selection, false, "The whole sequence")
                                    .on_hover_text("Translate every base");
                            }
                            None => {
                                ui.label("The whole sequence");
                            }
                        }
                        ui.add_space(6.0);
                        ui.label(RichText::new("Reading frame").strong());
                        ui.horizontal(|ui| {
                            ui.radio_value(&mut self.strand_reverse, false, "Forward strand")
                                .on_hover_text("Read the top strand");
                            ui.radio_value(&mut self.strand_reverse, true, "Reverse strand")
                                .on_hover_text("Read the reverse complement");
                        });
                        ui.horizontal(|ui| {
                            for f in 1..=3usize {
                                ui.radio_value(&mut self.frame, f, format!("Frame {f}"))
                                    .on_hover_text("Start reading at this base of the range");
                            }
                        });
                        ui.checkbox(&mut self.to_stop, "Stop at the first stop codon")
                            .on_hover_text("End the protein at the first stop codon; otherwise stops show as *");
                        ui.horizontal(|ui| {
                            ui.label("Name");
                            ui.add(
                                egui::TextEdit::singleline(&mut self.name)
                                    .hint_text("optional")
                                    .desired_width(f32::INFINITY),
                            )
                            .on_hover_text("A name for the new protein document");
                        });
                    });
                });
                ui.separator();
                ui.horizontal(|ui| {
                    if ui
                        .button("Translate")
                        .on_hover_text("Make a new protein document (translate-to-document)")
                        .clicked()
                    {
                        outcome = Outcome::Run(Box::new(self.request(selection)));
                    }
                    if ui.button("Cancel").on_hover_text("Close without doing anything").clicked() {
                        outcome = Outcome::Close;
                    }
                });
            });
        if !open && matches!(outcome, Outcome::Keep) {
            outcome = Outcome::Close;
        }
        outcome
    }
}

// ── Results ───────────────────────────────────────────────────────────────────

/// One line for a toast after reverse-translating a single protein.
pub fn summary_line(doc: &ReverseDocInfo) -> String {
    if let Some(p) = &doc.problem {
        return format!("{}: {p}", doc.name);
    }
    let mut s = format!("{}: {} bases, GC {:.1}%", doc.name, doc.bases, doc.gc);
    if doc.sites_before > 0 || doc.sites_after > 0 {
        s.push_str(&format!(
            ", avoided sites {} \u{2192} {}",
            doc.sites_before, doc.sites_after
        ));
    }
    if doc.repeats_before > 0 || doc.repeats_after > 0 {
        s.push_str(&format!(
            ", repeats {} \u{2192} {}",
            doc.repeats_before, doc.repeats_after
        ));
    }
    if doc.codons_changed > 0 {
        s.push_str(&format!(", {} codons swapped", doc.codons_changed));
    }
    s
}

/// The per-protein table a batch reverse translation ends in.
pub struct ReverseReport {
    scope: String,
    documents: Vec<ReverseDocInfo>,
}

impl ReverseReport {
    pub fn new(scope: String, documents: Vec<ReverseDocInfo>) -> Self {
        Self { scope, documents }
    }

    fn outcome(d: &ReverseDocInfo) -> String {
        if let Some(p) = &d.problem {
            p.clone()
        } else if let Some(out) = &d.out {
            format!("written: {out}")
        } else if d.opened {
            "opened as a new document".to_string()
        } else {
            "done".to_string()
        }
    }

    fn csv(&self) -> String {
        let quote = |s: &str| format!("\"{}\"", s.replace('"', "\"\""));
        let mut out = String::from(
            "protein,residues,bases,gc_percent,sites_before,sites_after,repeats_before,repeats_after,codons_changed,result\n",
        );
        for d in &self.documents {
            out.push_str(&format!(
                "{},{},{},{:.1},{},{},{},{},{},{}\n",
                quote(&d.name),
                d.residues,
                d.bases,
                d.gc,
                d.sites_before,
                d.sites_after,
                d.repeats_before,
                d.repeats_after,
                d.codons_changed,
                quote(&Self::outcome(d))
            ));
        }
        out
    }

    /// Draw the table. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context) -> bool {
        let mut open = true;
        let mut close = false;
        crate::modal::fixed(ctx, "Reverse Translate: results", egui::vec2(760.0, 460.0))
            .open(&mut open)
            .show(ctx, |ui| {
                let made = self
                    .documents
                    .iter()
                    .filter(|d| d.problem.is_none())
                    .count();
                ui.label(format!(
                    "{}: {} of {} made.",
                    self.scope,
                    made,
                    self.documents.len()
                ));
                ui.add_space(6.0);
                let height = (ui.available_height() - 40.0).max(120.0);
                TableBuilder::new(ui)
                    .striped(true)
                    .max_scroll_height(height)
                    .column(Column::initial(170.0).clip(true))
                    .column(Column::auto())
                    .column(Column::auto())
                    .column(Column::auto())
                    .column(Column::auto())
                    .column(Column::remainder().clip(true))
                    .header(20.0, |mut h| {
                        for t in ["Protein", "Bases", "GC %", "Sites", "Repeats", "Result"] {
                            h.col(|ui| {
                                ui.strong(t);
                            });
                        }
                    })
                    .body(|mut body| {
                        for d in &self.documents {
                            body.row(20.0, |mut row| {
                                row.col(|ui| {
                                    ui.label(&d.name);
                                });
                                row.col(|ui| {
                                    ui.label(d.bases.to_string());
                                });
                                row.col(|ui| {
                                    ui.label(format!("{:.1}", d.gc));
                                });
                                row.col(|ui| {
                                    ui.label(format!(
                                        "{} \u{2192} {}",
                                        d.sites_before, d.sites_after
                                    ))
                                    .on_hover_text(
                                        "Occurrences of the avoided sites, before and after",
                                    );
                                });
                                row.col(|ui| {
                                    ui.label(format!(
                                        "{} \u{2192} {}",
                                        d.repeats_before, d.repeats_after
                                    ))
                                    .on_hover_text(
                                        "Extra copies of repeated stretches, before and after",
                                    );
                                });
                                row.col(|ui| {
                                    let t = Self::outcome(d);
                                    if d.problem.is_some() {
                                        ui.colored_label(ui.visuals().warn_fg_color, t);
                                    } else {
                                        ui.label(t);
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
                        ui.ctx().copy_text(self.csv());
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

#[cfg(test)]
mod tests {
    use super::*;

    fn tables() -> ViewerResponse {
        let t = |key: &str, name: &str, taxon: u32| CodonTableInfo {
            key: key.into(),
            name: name.into(),
            taxon: Some(taxon),
            source: "test".into(),
            builtin: true,
        };
        ViewerResponse::CodonTables {
            count: 2,
            tables: vec![
                t("human", "Homo sapiens (human)", 9606),
                t("cho", "CHO", 10029),
            ],
        }
    }

    #[test]
    fn the_reverse_request_follows_the_choices() {
        let mut d = ReverseDialog::new(true);
        d.table = "cho".into();
        d.method = ReverseMethod::WeightedRandom;
        d.add_stop = true;
        d.name = " mine ".into();
        let ViewerRequest::ReverseTranslate {
            table,
            pick,
            start,
            end,
            add_stop,
            name,
            out,
            ..
        } = d.request(Some((3, 9)))
        else {
            panic!()
        };
        assert_eq!((table.as_str(), pick.as_str()), ("cho", "weighted"));
        assert_eq!((start, end, add_stop, out), (Some(3), Some(9), true, None));
        assert_eq!(name.as_deref(), Some("mine"));
        // Whole protein when the selection is switched off or absent.
        d.use_selection = false;
        let ViewerRequest::ReverseTranslate { start, end, .. } = d.request(Some((3, 9))) else {
            panic!()
        };
        assert_eq!((start, end), (None, None));
    }

    #[test]
    fn the_dialogs_draw_and_buttons_make_requests() {
        let ctx = egui::Context::default();
        let mut run = |req: ViewerRequest| -> Result<ViewerResponse, String> {
            match req {
                ViewerRequest::CodonTables { fetch: None } => Ok(tables()),
                ViewerRequest::EnzymeLists => Ok(ViewerResponse::EnzymeLists {
                    lists: Vec::new(),
                    default: None,
                }),
                other => panic!("unexpected request {other:?}"),
            }
        };
        let mut d = ReverseDialog::new(false);
        for k in 0..4 {
            let input = egui::RawInput {
                time: Some(f64::from(k) * 0.1),
                ..Default::default()
            };
            let _ = ctx.run(input, |ctx| {
                assert!(matches!(d.show(ctx, &mut run, None), Outcome::Keep));
            });
        }
        assert_eq!(d.tables.len(), 2, "the list is loaded through the verb");

        let mut t = TranslateDialog::new(true);
        let ViewerRequest::TranslateToDocument {
            strand,
            frame,
            start,
            ..
        } = t.request(Some((0, 6)))
        else {
            panic!()
        };
        assert_eq!((strand.as_str(), frame, start), ("+", 1, Some(0)));
        t.strand_reverse = true;
        t.frame = 3;
        let ViewerRequest::TranslateToDocument { strand, frame, .. } = t.request(None) else {
            panic!()
        };
        assert_eq!((strand.as_str(), frame), ("-", 3));
        for k in 0..3 {
            let input = egui::RawInput {
                time: Some(f64::from(k) * 0.1),
                ..Default::default()
            };
            let _ = ctx.run(input, |ctx| {
                assert!(matches!(t.show(ctx, None), Outcome::Keep));
            });
        }
    }

    #[test]
    fn a_bad_taxon_id_says_so_without_fetching() {
        let ctx = egui::Context::default();
        let mut d = ReverseDialog::new(false);
        d.taxon_text = "cattle".into();
        d.start_fetch(&ctx);
        assert!(d.fetch.is_none());
        assert!(matches!(&d.status, Some((false, m)) if m.contains("number")));
    }
    #[test]
    fn the_optimization_options_are_off_until_ticked_and_then_ride_the_request() {
        let mut d = ReverseDialog::new(false);
        let ViewerRequest::ReverseTranslate { gc_target, avoid_sites, avoid_list, avoid_repeats, .. } = d.request(None) else {
            panic!()
        };
        assert_eq!((gc_target, avoid_sites, avoid_list, avoid_repeats), (None, None, None, None));
        d.gc_on = true;
        d.gc_target = 45.0;
        d.sites_on = true;
        d.site_source = SiteSource::Typed;
        d.site_names = " BsaI, EcoRI ".into();
        d.repeats_on = true;
        d.repeat_len = 10;
        let ViewerRequest::ReverseTranslate { gc_target, avoid_sites, avoid_list, avoid_repeats, .. } = d.request(None) else {
            panic!()
        };
        assert_eq!(gc_target, Some(45.0));
        assert_eq!(avoid_sites.as_deref(), Some("BsaI, EcoRI"));
        assert_eq!((avoid_list, avoid_repeats), (None, Some(10)));
        // a saved list is sent as a list, not as typed names
        d.site_source = SiteSource::Saved;
        d.site_list = Some("Golden Gate".into());
        let ViewerRequest::ReverseTranslate { avoid_sites, avoid_list, .. } = d.request(None) else { panic!() };
        assert_eq!((avoid_sites, avoid_list.as_deref()), (None, Some("Golden Gate")));
    }

    #[test]
    fn apply_to_turns_the_request_into_a_batch() {
        let mut d = ReverseDialog::new(false).with_folder(Some(PathBuf::from("/data/prots")));
        d.scope = Scope::AllOpen;
        let ViewerRequest::ReverseTranslateBatch { all_open, dir, .. } = d.request(None) else { panic!() };
        assert!(all_open && dir.is_none());
        d.scope = Scope::Folder;
        d.recursive = true;
        d.genbank = false;
        let ViewerRequest::ReverseTranslateBatch { all_open, dir, recursive, out_dir, format, .. } = d.request(None) else {
            panic!()
        };
        assert!(!all_open && recursive);
        assert_eq!(dir, Some(PathBuf::from("/data/prots")));
        assert_eq!(format, "fasta");
        assert!(out_dir.unwrap().ends_with("prots_dna"), "a folder beside the original is suggested");
    }

    #[test]
    fn the_summary_names_only_what_was_optimized() {
        let mut info = ReverseDocInfo {
            name: "p".into(), residues: 10, bases: 30, gc: 52.14, sites_before: 0, sites_after: 0,
            repeats_before: 0, repeats_after: 0, codons_changed: 0, out: None, opened: true, problem: None,
        };
        assert_eq!(summary_line(&info), "p: 30 bases, GC 52.1%");
        info.sites_before = 2;
        info.codons_changed = 3;
        assert!(summary_line(&info).contains("avoided sites 2 \u{2192} 0") && summary_line(&info).contains("3 codons swapped"));
        info.problem = Some("skipped: not a protein".into());
        assert_eq!(summary_line(&info), "p: skipped: not a protein");
    }
    /// With no protein open the dialog still opens, on the choice that works without one, and a folder
    /// run needs only the two folders.
    #[test]
    fn with_nothing_open_it_starts_on_a_folder_run() {
        assert_eq!(ReverseDialog::new(false).with_documents(true, 2).scope, Scope::ThisProtein);
        assert_eq!(ReverseDialog::new(false).with_documents(false, 2).scope, Scope::AllOpen);
        let mut d = ReverseDialog::new(false).with_documents(false, 0);
        assert_eq!(d.scope, Scope::Folder);
        assert!(!d.has_active_protein && d.open_proteins == 0);
        d.set_folder(PathBuf::from("/data/prots"));
        assert!(d.out_dir.ends_with("prots_dna"), "{}", d.out_dir);
        let ViewerRequest::ReverseTranslateBatch { all_open, dir, out_dir, .. } = d.request(None) else { panic!() };
        assert!(!all_open && dir == Some(PathBuf::from("/data/prots")) && out_dir.is_some());
        // it draws with nothing to work on, and offers no way to translate a single protein
        let ctx = egui::Context::default();
        let mut run = |req: ViewerRequest| -> Result<ViewerResponse, String> {
            match req {
                ViewerRequest::CodonTables { fetch: None } => Ok(tables()),
                ViewerRequest::EnzymeLists => Ok(ViewerResponse::EnzymeLists { lists: Vec::new(), default: None }),
                other => panic!("unexpected request {other:?}"),
            }
        };
        for k in 0..3 {
            let input = egui::RawInput { time: Some(f64::from(k) * 0.1), ..Default::default() };
            let _ = ctx.run(input, |ctx| {
                assert!(matches!(d.show(ctx, &mut run, None), Outcome::Keep));
            });
        }
        assert_eq!(d.scope, Scope::Folder);
    }
}
