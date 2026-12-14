//! **Tools → CDR Graft…**: the wizard over the `cdr-graft` verb.
//!
//! The active protein is the donor (a mouse antibody, say). Choose the numbering that defines the
//! CDRs and the species to take the framework from; the wizard ranks the germline frameworks by
//! how many framework residues they share with the donor, grafts the donor's CDRs onto the chosen
//! one and shows the **Vernier zone**: the framework residues that shape the CDRs, with the
//! residue the acceptor gave, the donor's and the back-mutation that would restore it. Tick a
//! back-mutation to apply it. **Build** opens the graft as a new protein with CDR and Vernier
//! features.

//!
//! At the bottom, an optional **back-mutant library**: every combination of the possible
//! back-mutations (the plain graft included), written as a multi-sequence FASTA of protein or of
//! DNA (each variant reverse-translated, avoiding chosen restriction sites). A column of the
//! Vernier table leaves a position out of it. Building asks for confirmation, shows the progress of
//! the write on a worker thread, and offers to open the folder.

use std::collections::BTreeSet;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::sync::atomic::Ordering;

use egui::{Color32, RichText, Ui};
use egui_extras::{Column, TableBuilder};
use egui_file_dialog::FileDialog;
use seqforge_bio::{Germlines, NumberingScheme, ReverseMethod, library_size};
use seqforge_core::{
    CodonTableInfo, GraftAcceptorInfo, GraftCdrInfo, GraftLibraryInfo, GraftLibrarySpec, GraftVernierInfo, Molecule,
    Target, Topology, ViewerRequest, ViewerResponse,
};
use seqforge_session::cdr_graft::{self, LibraryProgress};

use crate::align_dialog::Runner;
use crate::protein_dialogs::Outcome;

/// A number with thousands separators.
fn thousands(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// A file size in words.
fn size_words(bytes: u64) -> String {
    const KB: f64 = 1024.0;
    let b = bytes as f64;
    if b < KB * KB {
        format!("{:.0} KB", (b / KB).max(1.0))
    } else if b < KB * KB * KB {
        format!("{:.1} MB", b / (KB * KB))
    } else {
        format!("{:.1} GB", b / (KB * KB * KB))
    }
}

/// How the avoided restriction sites of a DNA library are named.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum SiteSource {
    Saved,
    Typed,
}

/// A codon table being downloaded in the background.
struct Fetch {
    taxon: u32,
    rx: Receiver<Result<(), String>>,
}

/// A library being written on a worker thread.
struct Running {
    progress: Arc<LibraryProgress>,
    rx: Receiver<Result<GraftLibraryInfo, String>>,
    cancelling: bool,
}

/// Where the dialog is: editing, confirming the library, writing it, or done.
enum Phase {
    Edit,
    Confirm,
    Running(Running),
    Done(GraftLibraryInfo),
}

/// What a button asked for, done once the frame is drawn.
enum Act {
    None,
    Confirm,
    Back,
    Generate,
    CancelRun,
    Reveal(PathBuf),
    OpenGraft,
}

/// What the last run found.
struct Result_ {
    donor: String,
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
    // The back-mutant library (off by default).
    lib_on: bool,
    /// Vernier labels left out of the library.
    lib_exclude: BTreeSet<String>,
    /// Vary the Vernier positions inside a CDR too (toward the germline's residue).
    lib_cdrs: bool,
    /// `true`: a DNA library; `false`: protein.
    lib_dna: bool,
    lib_path: Option<PathBuf>,
    lib_picker: Option<FileDialog>,
    lib_tables: Vec<CodonTableInfo>,
    lib_loaded: bool,
    lib_table: String,
    lib_taxon: String,
    lib_fetch: Option<Fetch>,
    lib_status: Option<(bool, String)>,
    lib_method: ReverseMethod,
    lib_sites_on: bool,
    lib_site_source: SiteSource,
    lib_site_lists: Vec<String>,
    lib_site_list: Option<String>,
    lib_site_names: String,
    lib_error: Option<String>,
    phase: Phase,
}

impl GraftWizard {
    pub fn new(selection: Option<(usize, usize)>) -> Self {
        Self {
            lib_on: false,
            lib_exclude: BTreeSet::new(),
            lib_cdrs: false,
            lib_dna: false,
            lib_path: None,
            lib_picker: None,
            lib_tables: Vec::new(),
            lib_loaded: false,
            lib_table: "human".to_string(),
            lib_taxon: String::new(),
            lib_fetch: None,
            lib_status: None,
            lib_method: ReverseMethod::MostFrequent,
            lib_sites_on: false,
            lib_site_source: SiteSource::Typed,
            lib_site_lists: Vec::new(),
            lib_site_list: None,
            lib_site_names: String::new(),
            lib_error: None,
            phase: Phase::Edit,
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
            library: GraftLibrarySpec::default(),
            target: Target::active(),
        }
    }

    /// The Vernier positions the library varies: a back-mutation is possible and the position is
    /// not left out.
    fn varied(&self) -> Vec<&GraftVernierInfo> {
        let Some(r) = &self.result else { return Vec::new() };
        r.vernier
            .iter()
            .filter(|v| !self.lib_exclude.contains(&v.label))
            .filter(|v| {
                if v.in_cdr { self.lib_cdrs && v.cdr_mutation.is_some() } else { v.back_mutation.is_some() }
            })
            .collect()
    }

    /// How many variants the library has.
    fn lib_size(&self) -> u64 {
        library_size(self.varied().len())
    }

    /// What the library file will weigh, roughly.
    fn lib_bytes(&self) -> u64 {
        let Some(r) = &self.result else { return 0 };
        let per_variant = if self.lib_dna { r.sequence.len() * 3 } else { r.sequence.len() };
        let header = r.donor.len() + 12 + 6 * self.varied().len();
        self.lib_size().saturating_mul((per_variant + per_variant / 70 + header + 2) as u64)
    }

    /// The library this dialog describes, to be written to `path`.
    fn library_spec(&self, path: PathBuf) -> GraftLibrarySpec {
        let typed = self.lib_site_names.trim();
        let dna = self.lib_dna;
        GraftLibrarySpec {
            file: Some(path),
            kind: Some(if dna { "dna" } else { "protein" }.to_string()),
            exclude: self.lib_exclude.iter().cloned().collect(),
            cdrs: self.lib_cdrs,
            table: dna.then(|| self.lib_table.clone()),
            method: dna.then(|| self.lib_method.word().to_string()),
            avoid_sites: (dna && self.lib_sites_on && self.lib_site_source == SiteSource::Typed && !typed.is_empty())
                .then(|| typed.to_string()),
            avoid_list: (dna && self.lib_sites_on && self.lib_site_source == SiteSource::Saved)
                .then(|| self.lib_site_list.clone())
                .flatten(),
        }
    }

    /// Whether the library can be written: a file is chosen and something varies.
    fn lib_ready(&self) -> bool {
        self.result.is_some()
            && self.lib_path.is_some()
            && !self.varied().is_empty()
            && !(self.lib_dna && self.lib_sites_on && self.lib_site_source == SiteSource::Typed && self.lib_site_names.trim().is_empty())
            && self.lib_fetch.is_none()
    }

    /// Start writing the library on a worker thread. It regrafts the donor in a workspace of its
    /// own, so the app stays responsive and the progress can be read.
    fn start_library(&mut self, ctx: &egui::Context) {
        let (Some(r), Some(path)) = (&self.result, self.lib_path.clone()) else { return };
        let range = self.selection.filter(|_| self.use_selection && !self.no_flanks);
        let args = cdr_graft::Args {
            scheme: Some(self.scheme.word().to_string()),
            species: Some(self.species.clone()),
            v_gene: Some(r.v_gene.clone()),
            j_gene: r.j_gene.clone(),
            candidates: Some(1),
            back_mutate: Vec::new(),
            start: range.map(|x| x.0),
            end: range.map(|x| x.1),
            no_flanks: self.no_flanks,
            name: (!self.name.trim().is_empty()).then(|| self.name.trim().to_string()),
            build: false,
            out: None,
            library: self.library_spec(path),
        };
        let (donor, donor_name) = (r.donor_sequence.clone().into_bytes(), r.donor.clone());
        let progress = Arc::new(LibraryProgress::default());
        let (tx, rx) = channel();
        let (p2, repaint) = (progress.clone(), ctx.clone());
        std::thread::spawn(move || {
            let mut ws = seqforge_session::Workspace::default();
            ws.set_config_dir(Some(seqforge_session::config_dir()));
            // The saved enzyme lists a DNA library may avoid live where the app keeps them.
            ws.set_enzyme_lists_path(Some(seqforge_session::enzyme_lists::default_path()));
            let vid = ws.new_buffer_as(donor_name, donor, Topology::Linear, Molecule::Protein);
            let out = cdr_graft::run_with_progress(&mut ws, vid, args, &p2)
                .map_err(|e| e.to_string())
                .and_then(|e| match e.response {
                    ViewerResponse::CdrGrafted { library: Some(l), .. } => Ok(l),
                    _ => Err("no library was written".to_string()),
                });
            let _ = tx.send(out);
            repaint.request_repaint();
        });
        self.lib_error = None;
        self.phase = Phase::Running(Running { progress, rx, cancelling: false });
    }

    /// Pick up the end of a library write.
    fn poll_library(&mut self, ctx: &egui::Context) {
        let Phase::Running(run) = &self.phase else { return };
        let done = match run.rx.try_recv() {
            Ok(Ok(info)) => Some(Phase::Done(info)),
            Ok(Err(e)) => {
                self.lib_error = (!e.contains(cdr_graft::CANCELLED)).then_some(e);
                Some(Phase::Edit)
            }
            Err(TryRecvError::Empty) => {
                ctx.request_repaint_after(std::time::Duration::from_millis(50));
                None
            }
            Err(TryRecvError::Disconnected) => {
                self.lib_error = Some("the library write stopped unexpectedly".into());
                Some(Phase::Edit)
            }
        };
        if let Some(p) = done {
            self.phase = p;
        }
    }

    /// The codon tables and saved enzyme lists, for a DNA library.
    fn load_options(&mut self, run: Runner) {
        if let Ok(ViewerResponse::CodonTables { tables, .. }) = run(ViewerRequest::CodonTables { fetch: None }) {
            self.lib_tables = tables;
        }
        if let Ok(ViewerResponse::EnzymeLists { lists, default }) = run(ViewerRequest::EnzymeLists) {
            self.lib_site_lists = lists.into_iter().map(|l| l.name).collect();
            self.lib_site_list = default
                .filter(|d| self.lib_site_lists.contains(d))
                .or_else(|| self.lib_site_lists.first().cloned());
            if !self.lib_site_lists.is_empty() {
                self.lib_site_source = SiteSource::Saved;
            }
        }
        self.lib_loaded = true;
    }

    /// Start downloading the codon table for the taxon ID typed in.
    fn start_fetch(&mut self, ctx: &egui::Context) {
        let Ok(taxon) = self.lib_taxon.trim().parse::<u32>() else {
            self.lib_status = Some((false, "A taxon ID is a number, e.g. 9913 for cattle.".into()));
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
        self.lib_status = Some((true, format!("Fetching taxon {taxon}\u{2026}")));
        self.lib_fetch = Some(Fetch { taxon, rx });
    }

    /// Pick up a finished download.
    fn poll_fetch(&mut self, run: Runner) {
        let Some(f) = &self.lib_fetch else { return };
        match f.rx.try_recv() {
            Ok(Ok(())) => {
                let taxon = f.taxon;
                self.lib_fetch = None;
                self.load_options(run);
                self.lib_table = taxon.to_string();
                self.lib_status = Some((true, format!("Kept the table for taxon {taxon}.")));
            }
            Ok(Err(e)) => {
                self.lib_fetch = None;
                self.lib_status = Some((false, e));
            }
            Err(TryRecvError::Empty) => {}
            Err(TryRecvError::Disconnected) => {
                self.lib_fetch = None;
                self.lib_status = Some((false, "the download stopped unexpectedly".into()));
            }
        }
    }

    fn run(&mut self, run: Runner) {
        self.needs_run = false;
        match run(self.request(false)) {
            Ok(ViewerResponse::CdrGrafted {
                donor,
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
                    donor,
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
        if self.lib_on && !self.lib_loaded {
            self.load_options(run);
        }
        self.poll_fetch(run);
        self.poll_library(ctx);
        // The chooser for the library file.
        if let Some(picker) = &mut self.lib_picker {
            picker.update(ctx);
            if let Some(picked) = picker.picked().map(std::path::Path::to_path_buf) {
                self.lib_path = Some(picked);
                self.lib_picker = None;
            } else if matches!(
                picker.state(),
                egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled
            ) {
                self.lib_picker = None;
            }
        }
        let mut outcome = Outcome::Keep;
        // While the file picker is up it is the only dialog on screen (this one is modal).
        if self.lib_picker.is_some() {
            return outcome;
        }
        let running = match &self.phase {
            Phase::Running(r) => Some((r.progress.clone(), r.cancelling)),
            _ => None,
        };
        let done = match &self.phase {
            Phase::Done(i) => Some(i.clone()),
            _ => None,
        };
        let confirming = matches!(self.phase, Phase::Confirm);
        let mut act = Act::None;
        let mut open = true;
        const BODY_H: f32 = 600.0;
        crate::modal::fixed(ctx, "CDR Graft", egui::vec2(780.0, BODY_H + 70.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), BODY_H), |ui| {
                    if let Some((progress, cancelling)) = &running {
                        Self::progress_body(ui, progress, *cancelling);
                    } else if let Some(info) = &done {
                        Self::done_body(ui, info);
                    } else if confirming {
                        self.confirm_body(ui);
                    } else {
                        crate::modal::scroll(ui, |ui| self.body(ui));
                    }
                });
                ui.separator();
                ui.horizontal(|ui| {
                    if running.is_some() {
                        let cancelling = running.as_ref().is_some_and(|r| r.1);
                        if ui
                            .add_enabled(!cancelling, egui::Button::new("Cancel"))
                            .on_hover_text("Stop writing the library and delete the partial file")
                            .clicked()
                        {
                            act = Act::CancelRun;
                        }
                    } else if let Some(info) = &done {
                        if ui
                            .button("Open containing folder")
                            .on_hover_text("Show the library file in the file manager")
                            .clicked()
                        {
                            act = Act::Reveal(PathBuf::from(&info.path));
                        }
                        if ui
                            .button("Open graft")
                            .on_hover_text("Open the graft as a new protein with the CDRs and the Vernier positions as features")
                            .clicked()
                        {
                            act = Act::OpenGraft;
                        }
                        if ui.button("Close").on_hover_text("Close the wizard without opening the graft").clicked() {
                            outcome = Outcome::Close;
                        }
                    } else if confirming {
                        if ui
                            .button("Generate library")
                            .on_hover_text("Write the library file, then open the graft")
                            .clicked()
                        {
                            act = Act::Generate;
                        }
                        if ui.button("Back").on_hover_text("Return to the graft").clicked() {
                            act = Act::Back;
                        }
                    } else {
                        let ready = self.result.is_some() && (!self.lib_on || self.lib_ready());
                        if ui
                            .add_enabled(ready, egui::Button::new("Build"))
                            .on_hover_text(
                                "Open the graft as a new protein with the CDRs and the Vernier positions as features (cdr-graft --build); with a library ticked, write the library too",
                            )
                            .on_disabled_hover_text(if self.lib_on {
                                "Choose where to save the library, and leave at least one position to vary"
                            } else {
                                "No graft yet"
                            })
                            .clicked()
                        {
                            if self.lib_on {
                                act = Act::Confirm;
                            } else {
                                outcome = Outcome::Run(Box::new(self.request(true)));
                            }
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
                    }
                });
            });
        match act {
            Act::None => {}
            Act::Confirm => self.phase = Phase::Confirm,
            Act::Back => self.phase = Phase::Edit,
            Act::Generate => self.start_library(ctx),
            Act::CancelRun => {
                if let Phase::Running(r) = &mut self.phase {
                    r.progress.cancel();
                    r.cancelling = true;
                }
            }
            Act::Reveal(path) => {
                if let Err(e) = crate::command::file::reveal_in_file_manager(&path) {
                    self.lib_error = Some(format!("{}: {e}", path.display()));
                }
            }
            Act::OpenGraft => outcome = Outcome::Run(Box::new(self.request(true))),
        }
        if !open && matches!(outcome, Outcome::Keep) {
            if let Phase::Running(r) = &self.phase {
                r.progress.cancel();
            }
            outcome = Outcome::Close;
        }
        outcome
    }

    /// The writing of the library: a bar and the counts.
    fn progress_body(ui: &mut Ui, progress: &LibraryProgress, cancelling: bool) {
        let (done, total) = (progress.done.load(Ordering::Relaxed), progress.total.load(Ordering::Relaxed));
        let skipped = progress.skipped.load(Ordering::Relaxed);
        ui.add_space(40.0);
        ui.vertical_centered(|ui| {
            ui.label(RichText::new(if cancelling { "Stopping\u{2026}" } else { "Writing the library\u{2026}" }).strong());
            ui.add_space(8.0);
            let frac = if total == 0 { 0.0 } else { done as f32 / total as f32 };
            ui.add(
                egui::ProgressBar::new(frac)
                    .desired_width(480.0)
                    .show_percentage()
                    .text(format!("{} of {}", thousands(done), thousands(total))),
            );
            if skipped > 0 {
                ui.add_space(6.0);
                ui.weak(format!("{} skipped: they could not avoid the restriction sites", thousands(skipped)));
            }
        });
    }

    /// The end of a library write: what was written and where.
    fn done_body(ui: &mut Ui, info: &GraftLibraryInfo) {
        ui.add_space(30.0);
        ui.label(RichText::new("The library is written.").strong());
        ui.add_space(6.0);
        ui.label(format!(
            "{} {} variants of {} back-mutations, written to {}",
            thousands(info.written),
            info.kind,
            info.varied.len(),
            info.path
        ));
        ui.label(format!("Mutations of each sequence: {}", info.mapping));
        if info.skipped > 0 {
            ui.colored_label(
                ui.visuals().warn_fg_color,
                format!(
                    "{} of the {} combinations were left out: they could not avoid the restriction sites.",
                    thousands(info.skipped),
                    thousands(info.size)
                ),
            );
        }
        ui.add_space(6.0);
        ui.weak("Open the graft to finish, or close to leave it.");
    }

    /// The question before a library is written.
    fn confirm_body(&self, ui: &mut Ui) {
        let kind = if self.lib_dna { "DNA" } else { "protein" };
        ui.add_space(30.0);
        ui.label(
            RichText::new(format!(
                "Generate a library with a diversity of {} {kind} sequences?",
                thousands(self.lib_size())
            ))
            .strong()
            .size(16.0),
        );
        ui.add_space(8.0);
        let varied = self.varied();
        let framework: Vec<String> =
            varied.iter().filter(|v| !v.in_cdr).filter_map(|v| v.back_mutation.clone()).collect();
        let cdr: Vec<String> = varied.iter().filter(|v| v.in_cdr).filter_map(|v| v.cdr_mutation.clone()).collect();
        ui.label(format!(
            "Every combination of {} changes (2^{}), the plain graft included. Back-mutations: {}.",
            varied.len(),
            varied.len(),
            if framework.is_empty() { "none".to_string() } else { framework.join(", ") }
        ));
        if !cdr.is_empty() {
            ui.colored_label(
                ui.visuals().warn_fg_color,
                format!(
                    "Warning: {} of these are inside CDRs ({}). They replace the donor's CDR residue with the germline's, so the variants change the CDRs themselves.",
                    cdr.len(),
                    cdr.join(", ")
                ),
            );
        }
        if let Some(p) = &self.lib_path {
            ui.label(format!("Written to {} (about {}).", p.display(), size_words(self.lib_bytes())));
            ui.weak(format!("A table of each sequence's mutations is written beside it ({}).", p.with_extension("tsv").display()));
        }
        if self.lib_dna && self.lib_sites_on {
            ui.weak("A variant that cannot avoid the chosen restriction sites is left out, so the file may hold fewer.");
        }
        ui.add_space(6.0);
        ui.weak("The graft opens as a new protein once the library is written.");
        if let Some(e) = &self.lib_error {
            ui.colored_label(ui.visuals().error_fg_color, e);
        }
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
                            self.lib_exclude.clear();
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
                            self.lib_exclude.clear();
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
        let mut exclude = self.lib_exclude.clone();
        let lib_on = self.lib_on;
        let lib_cdrs = self.lib_cdrs;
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
            .column(Column::auto())
            .column(Column::remainder().clip(true))
            .header(20.0, |mut h| {
                for t in ["Back-mutate", "Position", "In the graft", "Acceptor \u{2192} donor", "Back-mutation", "Skip in library"] {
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
                                match (&v.cdr_mutation, lib_cdrs) {
                                    (Some(m), true) => ui.weak(format!("in a CDR (library: {m})")),
                                    _ => ui.weak("in a CDR"),
                                };
                            } else if v.applied {
                                ui.label(format!("applied ({}{}{})", v.acceptor, v.label.trim_start_matches(|c: char| c.is_ascii_alphabetic()), v.donor));
                            } else if let Some(bm) = &v.back_mutation {
                                ui.label(RichText::new(bm).monospace());
                            } else {
                                ui.weak("same");
                            }
                        });
                        row.col(|ui| {
                            let can = if v.in_cdr {
                                lib_cdrs && v.cdr_mutation.is_some()
                            } else {
                                v.back_mutation.is_some()
                            };
                            let mut skip = exclude.contains(&v.label);
                            if ui
                                .add_enabled(can && lib_on, egui::Checkbox::without_text(&mut skip))
                                .on_hover_text("Leave this position out of the library: it keeps the acceptor's residue in every variant")
                                .on_disabled_hover_text(if lib_on && !can {
                                    "The library does not vary this position (no back-mutation is possible, or it is in a CDR)"
                                } else {
                                    "Tick \u{201c}Export a back-mutant library\u{201d} below to use this"
                                })
                                .changed()
                            {
                                if skip {
                                    exclude.insert(v.label.clone());
                                } else {
                                    exclude.remove(&v.label);
                                }
                            }
                        });
                    });
                }
            });
        self.lib_exclude = exclude;
        if changed {
            self.v_gene = v_choice;
            self.back = back;
            self.needs_run = true;
        }
        self.library_section(ui);
    }

    /// **Export a back-mutant library**, at the bottom: off until ticked.
    fn library_section(&mut self, ui: &mut Ui) {
        ui.add_space(10.0);
        ui.separator();
        ui.checkbox(&mut self.lib_on, RichText::new("Export a back-mutant library").strong())
            .on_hover_text(
                "Write every combination of the possible back-mutations (the plain graft included) as a multi-sequence FASTA, when you build",
            );
        if let Some(e) = &self.lib_error {
            ui.colored_label(ui.visuals().error_fg_color, e);
        }
        ui.add_enabled_ui(self.lib_on, |ui| {
            ui.indent("graft_library", |ui| {
                let n = self.varied().len();
                if n == 0 {
                    ui.colored_label(
                        ui.visuals().warn_fg_color,
                        "Nothing to vary: no Vernier position outside the CDRs differs between acceptor and donor (or all are skipped).",
                    );
                } else {
                    ui.label(
                        RichText::new(format!(
                            "Library size: {} variants ({} positions varied, the plain graft included), about {}",
                            thousands(self.lib_size()),
                            n,
                            size_words(self.lib_bytes())
                        ))
                        .strong(),
                    );
                }
                ui.weak("Tick Skip in library in the Vernier table to hold a position at the acceptor's residue. The back-mutations ticked above do not apply: the library starts from the plain graft.");
                ui.checkbox(&mut self.lib_cdrs, "Also vary Vernier positions inside a CDR")
                    .on_hover_text(
                        "The graft holds the donor's CDR residues. With this on, a variant may put the acceptor germline's residue at a Vernier position that falls in a CDR (the CDR changes)",
                    );
                ui.horizontal(|ui| {
                    ui.label("Library of");
                    ui.radio_value(&mut self.lib_dna, false, "Protein")
                        .on_hover_text("Each variant as an amino-acid sequence");
                    ui.radio_value(&mut self.lib_dna, true, "DNA (nucleotide)")
                        .on_hover_text("Each variant reverse-translated to DNA");
                });
                if self.lib_dna {
                    self.dna_options(ui);
                }
                ui.horizontal(|ui| {
                    if ui
                        .button("Save as\u{2026}")
                        .on_hover_text("Choose the FASTA file the library is written to")
                        .clicked()
                    {
                        let stem = self
                            .result
                            .as_ref()
                            .map_or_else(|| "graft".to_string(), |r| r.donor.replace(|c: char| !c.is_alphanumeric() && c != '-', "_"));
                        let mut d = crate::file_filters::save_fasta(FileDialog::new())
                            .default_file_name(&format!("{stem}_library.fasta"));
                        if let Some(dir) = self.lib_path.as_deref().and_then(std::path::Path::parent) {
                            d = d.initial_directory(dir.to_path_buf());
                        }
                        d.save_file();
                        self.lib_picker = Some(d);
                    }
                    match &self.lib_path {
                        Some(p) => ui.label(RichText::new(p.display().to_string()).monospace()),
                        None => ui.weak("no file chosen"),
                    };
                });
            });
        });
        ui.add_space(8.0);
    }

    /// The DNA half of the library: codon table, codon choice, restriction sites to avoid.
    fn dna_options(&mut self, ui: &mut Ui) {
        ui.add_space(4.0);
        ui.label(RichText::new("Species (codon usage)").strong());
        egui::ComboBox::from_id_salt("graft_lib_table")
            .selected_text(
                self.lib_tables
                    .iter()
                    .find(|t| t.key == self.lib_table)
                    .map_or_else(|| self.lib_table.clone(), |t| t.name.clone()),
            )
            .width(320.0)
            .show_ui(ui, |ui| {
                for t in &self.lib_tables {
                    let label = if t.builtin { t.name.clone() } else { format!("{} (kept)", t.name) };
                    if ui.selectable_label(self.lib_table == t.key, label).on_hover_text(&t.source).clicked() {
                        self.lib_table = t.key.clone();
                    }
                }
            })
            .response
            .on_hover_text("How often each codon is used by the species: the six that ship, and any you have fetched");
        ui.horizontal(|ui| {
            ui.label("Another species, by NCBI taxon ID");
            ui.add(egui::TextEdit::singleline(&mut self.lib_taxon).hint_text("e.g. 9913").desired_width(80.0))
                .on_hover_text("The taxon ID of the species (from NCBI Taxonomy)");
            if ui
                .add_enabled(self.lib_fetch.is_none(), egui::Button::new("Fetch"))
                .on_hover_text("Download its codon usage from the Kazusa Codon Usage Database and keep it for next time")
                .clicked()
            {
                let ctx = ui.ctx().clone();
                self.start_fetch(&ctx);
            }
            if self.lib_fetch.is_some() {
                ui.spinner();
            }
        });
        if let Some((ok, msg)) = &self.lib_status {
            let colour = if *ok { ui.visuals().text_color() } else { ui.visuals().error_fg_color };
            ui.colored_label(colour, msg);
        }
        ui.add_space(4.0);
        ui.label(RichText::new("Choosing a codon").strong());
        ui.horizontal_wrapped(|ui| {
            for (method, name, hint) in ReverseMethod::ALL {
                ui.radio_value(&mut self.lib_method, method, name).on_hover_text(hint);
            }
        });
        ui.add_space(4.0);
        ui.checkbox(&mut self.lib_sites_on, "Avoid restriction sites")
            .on_hover_text(
                "Leave these enzymes' recognition sites out of every variant (either strand, across codon boundaries); a variant that cannot avoid them is skipped",
            );
        ui.add_enabled_ui(self.lib_sites_on, |ui| {
            ui.indent("graft_lib_sites", |ui| {
                ui.horizontal(|ui| {
                    ui.radio_value(&mut self.lib_site_source, SiteSource::Saved, "Saved list")
                        .on_hover_text("Avoid the sites of the enzymes in one of your saved lists");
                    ui.add_enabled_ui(
                        self.lib_site_source == SiteSource::Saved && !self.lib_site_lists.is_empty(),
                        |ui| {
                            egui::ComboBox::from_id_salt("graft_lib_site_list")
                                .selected_text(self.lib_site_list.clone().unwrap_or_else(|| "\u{2014}".into()))
                                .show_ui(ui, |ui| {
                                    for l in &self.lib_site_lists {
                                        ui.selectable_value(&mut self.lib_site_list, Some(l.clone()), l);
                                    }
                                });
                        },
                    );
                    if self.lib_site_lists.is_empty() {
                        ui.weak("none saved yet");
                    }
                });
                ui.horizontal(|ui| {
                    ui.radio_value(&mut self.lib_site_source, SiteSource::Typed, "Names")
                        .on_hover_text("Type the enzymes to avoid");
                    ui.add_enabled(
                        self.lib_site_source == SiteSource::Typed,
                        egui::TextEdit::singleline(&mut self.lib_site_names)
                            .hint_text("BsaI, BsmBI, EcoRI  (commas or spaces)")
                            .desired_width(260.0),
                    );
                });
            });
        });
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
                    GraftVernierInfo { label: "H71".into(), position: 8, imgt: "80".into(), acceptor: "R".into(), donor: "V".into(), kept: "R".into(), back_mutation: Some("R71V".into()), in_cdr: false, applied: false, cdr_mutation: None },
                    GraftVernierInfo { label: "H27".into(), position: 4, imgt: "28".into(), acceptor: "Y".into(), donor: "Y".into(), kept: "Y".into(), back_mutation: None, in_cdr: true, applied: false, cdr_mutation: Some("Y28F".into()) },
                ],
                donor_sequence: "QQAAQQQVQQ".into(),
                sequence: "EVAAQQQRQQ".into(),
                warnings: vec![],
                built: false,
                out: None,
                library: None,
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
    fn the_library_size_follows_the_positions_left_in() {
        let mut w = GraftWizard::new(None);
        assert_eq!(w.lib_size(), 1, "no graft, nothing varied: just the plain graft");
        let v = |label: &str, back: Option<&str>, in_cdr: bool| GraftVernierInfo {
            label: label.into(),
            position: 1,
            imgt: "1".into(),
            acceptor: "A".into(),
            donor: "B".into(),
            kept: "A".into(),
            back_mutation: back.map(Into::into),
            in_cdr,
            applied: false,
            cdr_mutation: (in_cdr && back.is_none()).then(|| "Y27F".to_string()),
        };
        w.result = Some(Result_ {
            donor: "d".into(),
            chain: "heavy".into(),
            species: "human".into(),
            v_gene: "IGHV1".into(),
            j_gene: None,
            donor_identity: 0.5,
            acceptors: vec![],
            cdrs: vec![],
            vernier: vec![v("H2", Some("A2B"), false), v("H71", Some("A71B"), false), v("H27", None, true), v("H3", None, false)],
            donor_sequence: "AAAA".into(),
            sequence: "AAAA".into(),
            warnings: vec![],
        });
        assert_eq!(w.varied().len(), 2, "a CDR position and one with no back-mutation never vary");
        assert_eq!(w.lib_size(), 4);
        w.lib_cdrs = true;
        assert_eq!(w.varied().len(), 3, "a CDR position joins when asked");
        assert!(w.library_spec(PathBuf::from("l.fasta")).cdrs);
        w.lib_cdrs = false;
        w.lib_exclude.insert("H2".into());
        assert_eq!(w.lib_size(), 2);
        assert!(!w.lib_ready(), "no file chosen yet");
        w.lib_path = Some(PathBuf::from("lib.fasta"));
        assert!(w.lib_ready());
        w.lib_dna = true;
        w.lib_sites_on = true;
        assert!(!w.lib_ready(), "sites to avoid are ticked but none named");
        w.lib_site_names = "EcoRI".into();
        let spec = w.library_spec(PathBuf::from("lib.fasta"));
        assert_eq!((spec.kind.as_deref(), spec.avoid_sites.as_deref()), (Some("dna"), Some("EcoRI")));
        assert_eq!(spec.exclude, vec!["H2".to_string()]);
        w.lib_dna = false;
        let spec = w.library_spec(PathBuf::from("lib.fasta"));
        assert!(spec.table.is_none() && spec.method.is_none() && spec.avoid_sites.is_none());
        assert_eq!(thousands(1234567), "1,234,567");
    }

    #[test]
    fn a_library_is_written_with_progress_and_ends_in_the_done_phase() {
        // A real donor, through the same thread the Build button starts.
        let g = seqforge_bio::Germlines::builtin();
        let v = g.chain('H').unwrap().v.iter().find(|x| x.species == "mouse" && x.gene.starts_with("IGHV1-")).unwrap();
        let mut donor = v.sequence().to_vec();
        donor.extend_from_slice(b"GGYDYAMDYWGQGTSVTVSS");
        let dir = std::env::temp_dir().join(format!("sf-wiz-lib-{}", std::process::id()));
        let path = dir.join("lib.fasta");
        let mut w = GraftWizard::new(None);
        w.scheme = NumberingScheme::Kabat;
        w.lib_on = true;
        w.lib_path = Some(path.clone());
        w.result = Some(Result_ {
            donor: "mouse VH".into(),
            chain: "heavy".into(),
            species: "human".into(),
            v_gene: g.chain('H').unwrap().v.iter().find(|x| x.species == "human").unwrap().gene.clone(),
            j_gene: None,
            donor_identity: 0.5,
            acceptors: vec![],
            cdrs: vec![],
            vernier: vec![],
            donor_sequence: String::from_utf8(donor).unwrap(),
            sequence: String::new(),
            warnings: vec![],
        });
        let ctx = egui::Context::default();
        w.start_library(&ctx);
        assert!(matches!(w.phase, Phase::Running(_)));
        for _ in 0..200 {
            w.poll_library(&ctx);
            if !matches!(w.phase, Phase::Running(_)) {
                break;
            }
            std::thread::sleep(std::time::Duration::from_millis(25));
        }
        let Phase::Done(info) = &w.phase else { panic!("not done: {:?}", w.lib_error) };
        assert_eq!(info.written, info.size);
        assert!(std::fs::read_to_string(&path).unwrap().starts_with(">mouse_VH_"));
        let _ = std::fs::remove_dir_all(&dir);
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
