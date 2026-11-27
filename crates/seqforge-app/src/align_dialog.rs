//! **Tools → Align…** — where an alignment starts, whatever is being aligned.
//!
//! The left side is a box of the sequences that can be aligned, in three sections: the **open
//! documents**, the **files of the project folder** (the folder open in the Files pane) and the
//! **files added** from the computer. A file can be in any readable format: GenBank, FASTA or an
//! `.ab1` trace (whose chromatogram is drawn under the read). A check mark picks a sequence. To the
//! right of each is a **Ref** check mark, which makes that sequence the reference of the whole
//! alignment, and a drop-down that sets a reference for that sequence alone, from the others in the
//! list. The right side holds the options, and grays out the ones the choices do not use: a
//! pair has no refinement, a multiple alignment no pairing, and so on.
//!
//! What runs follows from the choices (see [`Plan`]): no reference gives a multiple alignment
//! (or a pairwise one for two sequences), a reference gives each sequence aligned to it. Those are
//! the `align` verb (`seqforge align a.fasta b.gb --kind reference --reference a --mode local
//! --open`). Nucleotide sequences with a trace, or with references of their own, are the
//! `trace-align` verb: trimmed, turned to the reference's strand and sorted among the references.

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

use egui::{RichText, Ui};
use egui_file_dialog::FileDialog;
use seqforge_core::{AlignId, ViewerRequest, ViewerResponse};
use seqforge_session::settings::AlignmentSettings;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

/// An open document the dialog can offer: its buffer handle, name and length.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DocChoice {
    pub buffer: u64,
    pub name: String,
    pub length: usize,
    /// The document is a protein.
    pub protein: bool,
    /// The document is a circular molecule (its own topology).
    pub circular: bool,
}

/// What the dialog wants done after a frame.
#[derive(Debug)]
pub enum Outcome {
    /// Keep it open.
    Keep,
    /// Close it (cancelled).
    Close,
    /// Close it and show this alignment.
    Opened(AlignId),
    /// Close it and run this request through the app (sequencing reads: it opens one tab per
    /// reference and reports what could not be aligned).
    Run(Box<ViewerRequest>),
}

/// A sequence the dialog can align: an open document, or a file (or a `*` pattern of files).
#[derive(Debug, Clone, PartialEq, Eq, PartialOrd, Ord, Hash)]
enum Key {
    Doc(u64),
    File(PathBuf),
}

impl Key {
    /// What the verbs are given: `buffer:<n>` or the path.
    fn token(&self) -> String {
        match self {
            Key::Doc(b) => format!("buffer:{b}"),
            Key::File(p) => p.display().to_string(),
        }
    }

    /// A file that is a sequencing trace.
    fn is_trace(&self) -> bool {
        matches!(self, Key::File(p) if is_trace(p))
    }
}

/// What the choices amount to.
#[derive(Debug, Clone, PartialEq, Eq)]
enum Plan {
    /// Not enough picked, and what is missing.
    NotReady(String),
    /// Every sequence against every other.
    Msa,
    /// Exactly two.
    Pairwise,
    /// Each sequence to one reference.
    Reference(Key),
    /// Sequences to references (several, or one each), the sequencing-reads way.
    Reads,
}

impl Plan {
    /// For the summary line beside the buttons.
    fn describe(&self) -> String {
        match self {
            Plan::NotReady(why) => why.clone(),
            Plan::Msa => "Multiple alignment: every sequence against every other".to_string(),
            Plan::Pairwise => "Pairwise alignment of the two sequences".to_string(),
            Plan::Reference(_) => "Each sequence aligned to the reference".to_string(),
            Plan::Reads => "Each sequence aligned to its reference, turned to the reference's strand".to_string(),
        }
    }
}

pub struct AlignDialog {
    /// The sequences picked.
    chosen: BTreeSet<Key>,
    /// The reference of the whole alignment (its **Ref** box is ticked).
    reference: Option<Key>,
    /// Sequences with a reference of their own: sequence → its reference.
    own_ref: BTreeMap<Key, Key>,
    /// Circular or linear as the user set it with the **Circ** box, over what the sequence's own
    /// file or document says. Only the sequences the user changed are here.
    circ: BTreeMap<Key, bool>,
    /// What the files say, looked at once: is the file's molecule circular?
    native_circ: std::collections::HashMap<PathBuf, bool>,
    /// The sequence files in the folder the Files pane is showing.
    folder_files: Vec<PathBuf>,
    /// The folder `folder_files` was listed from.
    listed_for: Option<PathBuf>,
    /// Files (or glob patterns) added from the computer, as typed or picked.
    files: Vec<String>,
    /// The path or pattern being typed into the Add box.
    new_file: String,
    /// How a pair is aligned: `Auto` chooses from the lengths.
    mode: seqforge_bio::AlignMode,
    /// The protein matrix and gap costs, used when the sequences are proteins.
    matrix: seqforge_bio::SubMatrix,
    protein_gap_open: i32,
    protein_gap_extend: i32,
    /// The kind of sequence being aligned: protein (`true`) or nucleotide. Only
    /// sequences of this kind are offered; the two are never aligned together.
    protein: bool,
    /// Files already looked at: is it a protein?
    sniffed: std::collections::HashMap<String, bool>,
    match_score: i32,
    mismatch: i32,
    gap_open: i32,
    gap_extend: i32,
    free_end_gaps: bool,
    refine_rounds: u32,
    consensus_threshold: f64,
    consensus_ambiguity: bool,
    /// Trim the poor ends of traces, and to what quality.
    trim: bool,
    min_quality: u8,
    name: String,
    error: Option<String>,
    /// Where the factory values for **Reset** come from (Settings → Alignment).
    defaults: AlignmentSettings,
    browse: Option<FileDialog>,
    /// The open documents' names, by buffer handle, and the documents themselves (from the last frame).
    doc_names: std::collections::HashMap<u64, String>,
    docs: Vec<DocChoice>,
}

impl AlignDialog {
    /// A dialog starting from the user's Settings → Alignment defaults.
    pub fn new(defaults: &AlignmentSettings) -> Self {
        let mut d = Self {
            chosen: BTreeSet::new(),
            reference: None,
            own_ref: BTreeMap::new(),
            circ: BTreeMap::new(),
            native_circ: Default::default(),
            folder_files: Vec::new(),
            listed_for: None,
            files: Vec::new(),
            new_file: String::new(),
            mode: seqforge_bio::AlignMode::Auto,
            matrix: seqforge_bio::SubMatrix::Blosum62,
            protein_gap_open: 0,
            protein_gap_extend: 0,
            protein: false,
            sniffed: Default::default(),
            match_score: 0,
            mismatch: 0,
            gap_open: 0,
            gap_extend: 0,
            free_end_gaps: true,
            refine_rounds: 0,
            consensus_threshold: 0.5,
            consensus_ambiguity: true,
            trim: true,
            min_quality: 20,
            name: "Alignment".to_string(),
            error: None,
            defaults: defaults.clone(),
            browse: None,
            doc_names: Default::default(),
            docs: Vec::new(),
        };
        d.reset_parameters();
        d
    }

    /// Start on proteins (or nucleotides) — the type of the document being worked on.
    pub fn with_protein(mut self, protein: bool) -> Self {
        self.protein = protein;
        self
    }

    /// Switch between aligning nucleotides and proteins. What was picked of the other
    /// kind is dropped.
    fn set_protein(&mut self, protein: bool) {
        if self.protein != protein {
            self.protein = protein;
            self.chosen.clear();
            self.reference = None;
            self.own_ref.clear();
            self.files.clear();
            self.error = None;
        }
    }

    /// Whether the file at `path` holds a protein (looked at once, then remembered; a
    /// pattern is not looked at and counts as the dialog's current type; a trace is never one).
    fn file_is_protein(&mut self, path: &str) -> bool {
        if path.contains('*') {
            return self.protein;
        }
        if is_trace(Path::new(path)) {
            return false;
        }
        if let Some(&known) = self.sniffed.get(path) {
            return known;
        }
        let prot = sniff_protein(Path::new(path));
        self.sniffed.insert(path.to_string(), prot);
        prot
    }

    /// Back to the defaults in Settings → Alignment (scores, mode, refinement, consensus).
    fn reset_parameters(&mut self) {
        let p = self.defaults.params();
        self.match_score = p.match_score;
        self.mismatch = p.mismatch;
        self.gap_open = p.gap_open;
        self.gap_extend = p.gap_extend;
        self.free_end_gaps = p.free_end_gaps;
        self.refine_rounds = p.refine_rounds;
        let pp = self.defaults.protein_params();
        self.matrix = pp.matrix;
        self.protein_gap_open = pp.gap_open;
        self.protein_gap_extend = pp.gap_extend;
        self.mode = p.mode;
        let c = self.defaults.consensus();
        self.consensus_threshold = c.threshold;
        self.consensus_ambiguity = c.ambiguity_codes;
    }

    /// The nucleotide scores differ from the Settings defaults (so a reads alignment should use
    /// them instead of its own stricter ones).
    fn scores_changed(&self) -> bool {
        let p = self.defaults.params();
        (self.match_score, self.mismatch, self.gap_open, self.gap_extend)
            != (p.match_score, p.mismatch, p.gap_open, p.gap_extend)
    }

    /// List the sequence files of `folder` (once per folder), dropping any picked file
    /// that is no longer there.
    fn list_folder(&mut self, folder: Option<&Path>) {
        if self.listed_for.as_deref() == folder {
            return;
        }
        self.listed_for = folder.map(Path::to_path_buf);
        self.folder_files = folder
            .and_then(|d| std::fs::read_dir(d).ok())
            .map(|rd| {
                let mut v: Vec<PathBuf> = rd
                    .filter_map(Result::ok)
                    .map(|e| e.path())
                    .filter(|p| p.is_file() && is_readable_file(p))
                    .collect();
                v.sort_by_key(|p| file_name(&p.display().to_string()).to_ascii_lowercase());
                v
            })
            .unwrap_or_default();
        let (listed, added) = (self.folder_files.clone(), self.files.clone());
        let keep = |k: &Key| match k {
            Key::Doc(_) => true,
            Key::File(p) => listed.contains(p) || added.iter().any(|a| Path::new(a) == p),
        };
        self.chosen.retain(&keep);
        self.own_ref.retain(|k, t| keep(k) && keep(t));
        self.circ.retain(|k, _| keep(k));
        if self.reference.as_ref().is_some_and(|r| !keep(r)) {
            self.reference = None;
        }
    }

    /// Add a file or pattern to the list (once) and pick it. A file of the other kind (protein in a
    /// nucleotide alignment, or the reverse) is refused with a message.
    fn add_file(&mut self, path: &str) {
        let path = path.trim();
        if path.is_empty() || self.files.iter().any(|f| f == path) {
            return;
        }
        if self.file_is_protein(path) != self.protein {
            self.error = Some(format!(
                "{} is {}; this is a {} alignment",
                file_name(path),
                if self.protein { "a nucleotide file" } else { "a protein file" },
                if self.protein { "protein" } else { "nucleotide" },
            ));
            return;
        }
        self.error = None;
        self.files.push(path.to_string());
        self.chosen.insert(Key::File(PathBuf::from(path)));
    }

    /// Every sequence on offer of the dialog's type, in order: open documents, project files, added
    /// files (a file listed twice once).
    fn offered(&mut self) -> Vec<Key> {
        let mut out: Vec<Key> = self.docs.iter().filter(|d| d.protein == self.protein).map(|d| Key::Doc(d.buffer)).collect();
        for p in self.folder_files.clone() {
            if self.file_is_protein(&p.display().to_string()) == self.protein {
                out.push(Key::File(p));
            }
        }
        for f in self.files.clone() {
            let k = Key::File(PathBuf::from(f));
            if !out.contains(&k) {
                out.push(k);
            }
        }
        out
    }

    /// The picked sequences, in the order they are offered.
    fn picked(&mut self) -> Vec<Key> {
        self.offered().into_iter().filter(|k| self.chosen.contains(k)).collect()
    }

    /// How a sequence is called: an open document by its name, a file by its file name.
    fn label(&self, k: &Key) -> String {
        match k {
            Key::Doc(b) => self.doc_names.get(b).cloned().unwrap_or_else(|| format!("document {b}")),
            Key::File(p) => file_name(&p.display().to_string()),
        }
    }

    /// How a sequence is named as a reference to `trace-align`: an open document by its name, a
    /// file by its name without the extension.
    fn reference_name(&self, k: &Key) -> String {
        match k {
            Key::File(p) => p.file_stem().map_or_else(|| self.label(k), |s| s.to_string_lossy().into_owned()),
            Key::Doc(_) => self.label(k),
        }
    }

    /// What the sequence's own file or document says: is it a circular molecule?
    fn native_circular(&mut self, k: &Key) -> bool {
        match k {
            Key::Doc(b) => self.docs.iter().find(|d| d.buffer == *b).is_some_and(|d| d.circular),
            Key::File(p) => *self.native_circ.entry(p.clone()).or_insert_with(|| file_is_circular(p)),
        }
    }

    /// Whether the sequence is treated as circular: the **Circ** box's word over the file's.
    fn is_circular(&mut self, k: &Key) -> bool {
        match self.circ.get(k) {
            Some(&c) => c,
            None => self.native_circular(k),
        }
    }

    /// The `SEQUENCE=circular|linear` requests for the picked sequences the user set differently
    /// from what their files say (a trace is a read and never circular).
    fn topology_overrides(&mut self, keys: &[Key]) -> Vec<String> {
        if self.protein {
            return Vec::new();
        }
        let mut out = Vec::new();
        for k in keys.iter().filter(|k| !k.is_trace()) {
            let Some(&want) = self.circ.get(k) else { continue };
            if want != self.native_circular(k) {
                out.push(format!("{}={}", self.label(k), if want { "circular" } else { "linear" }));
            }
        }
        out
    }

    /// The references of single sequences that apply: both ends picked, and not itself.
    fn own_refs(&mut self) -> Vec<(Key, Key)> {
        // A reference for the whole alignment is the only reference there is.
        if self.reference.is_some() {
            return Vec::new();
        }
        let picked = self.picked();
        self.own_ref
            .iter()
            .filter(|(r, t)| r != t && picked.contains(r) && picked.contains(t))
            .map(|(r, t)| (r.clone(), t.clone()))
            .collect()
    }

    /// What the choices amount to.
    fn plan(&mut self) -> Plan {
        let picked = self.picked();
        if picked.len() < 2 {
            return Plan::NotReady("Pick at least two sequences.".to_string());
        }
        let global = self.reference.clone().filter(|r| picked.contains(r));
        let own = self.own_refs();
        if global.is_none() && own.is_empty() {
            return if picked.len() == 2 { Plan::Pairwise } else { Plan::Msa };
        }
        if !self.protein && (picked.iter().any(Key::is_trace) || !own.is_empty()) {
            return Plan::Reads;
        }
        match global {
            Some(g) => Plan::Reference(g),
            None => Plan::NotReady("Per-sequence references need nucleotide sequences.".to_string()),
        }
    }

    /// The request these choices describe: `align`, or `trace-align` for [`Plan::Reads`].
    fn request(&mut self) -> Result<ViewerRequest, String> {
        let plan = self.plan();
        let picked = self.picked();
        let name = self.name.trim().to_string();
        match plan {
            Plan::NotReady(why) => Err(why),
            Plan::Reads => {
                let own = self.own_refs();
                let global = self.reference.clone().filter(|r| picked.contains(r));
                let mut refs: Vec<Key> = global.iter().cloned().collect();
                for (_, t) in &own {
                    if !refs.contains(t) {
                        refs.push(t.clone());
                    }
                }
                // A reference is not also a read, unless it has a reference of its own.
                let reads: Vec<String> = picked
                    .iter()
                    .filter(|k| !refs.contains(k) || own.iter().any(|(r, _)| r == *k))
                    .map(Key::token)
                    .collect();
                let pairs = own
                    .iter()
                    .map(|(r, t)| format!("{}={}", self.label(r), self.reference_name(t)))
                    .collect();
                let changed = self.scores_changed();
                let topology = self.topology_overrides(&refs);
                Ok(ViewerRequest::TraceAlign {
                    reads,
                    references: refs.iter().map(Key::token).collect(),
                    pairs,
                    min_quality: (self.trim && self.min_quality != 20).then_some(self.min_quality),
                    no_trim: !self.trim,
                    mode: (self.mode != seqforge_bio::AlignMode::Auto).then(|| self.mode.word().to_string()),
                    match_score: changed.then_some(self.match_score),
                    mismatch: changed.then_some(self.mismatch),
                    gap_open: changed.then_some(self.gap_open),
                    gap_extend: changed.then_some(self.gap_extend),
                    out: None,
                    open: true,
                    topology,
                })
            }
            plan => {
                let (kind, reference) = match &plan {
                    Plan::Msa => ("msa", None),
                    Plan::Pairwise => ("pairwise", None),
                    Plan::Reference(g) => ("reference", Some(self.label(g))),
                    _ => unreachable!("the other plans returned above"),
                };
                let topology = self.topology_overrides(&picked);
                Ok(ViewerRequest::Align {
                    inputs: picked.iter().map(Key::token).collect(),
                    out: None,
                    format: "fasta".to_string(),
                    penalize_end_gaps: !self.free_end_gaps,
                    kind: Some(kind.to_string()),
                    mode: (kind != "msa").then(|| self.mode.word().to_string()),
                    reference,
                    // A protein is scored by its matrix; a nucleotide by match / mismatch.
                    match_score: (!self.protein).then_some(self.match_score),
                    mismatch: (!self.protein).then_some(self.mismatch),
                    gap_open: Some(if self.protein { self.protein_gap_open } else { self.gap_open }),
                    gap_extend: Some(if self.protein { self.protein_gap_extend } else { self.gap_extend }),
                    matrix: self.protein.then(|| self.matrix.word().to_string()),
                    refine: (kind == "msa").then_some(self.refine_rounds),
                    consensus_threshold: Some(self.consensus_threshold),
                    consensus_n: !self.consensus_ambiguity,
                    consensus_out: None,
                    open: true,
                    name: (!name.is_empty()).then_some(name),
                    topology,
                })
            }
        }
    }

    fn align(&mut self, run: Runner) -> Option<AlignId> {
        let req = match self.request() {
            Ok(r) => r,
            Err(e) => {
                self.error = Some(e);
                return None;
            }
        };
        match run(req) {
            Ok(ViewerResponse::Alignment { id: Some(id), .. }) => Some(id),
            Ok(_) => {
                self.error = Some("the alignment did not open".to_string());
                None
            }
            Err(e) => {
                self.error = Some(e);
                None
            }
        }
    }

    /// Draw the dialog.
    pub fn show(&mut self, ctx: &egui::Context, docs: &[DocChoice], folder: Option<&Path>, run: Runner) -> Outcome {
        self.list_folder(folder);
        self.doc_names = docs.iter().map(|d| (d.buffer, d.name.clone())).collect();
        self.docs = docs.to_vec();
        // Forget documents that were closed since.
        let open: BTreeSet<u64> = docs.iter().map(|d| d.buffer).collect();
        let alive = |k: &Key| !matches!(k, Key::Doc(b) if !open.contains(b));
        self.chosen.retain(&alive);
        self.own_ref.retain(|k, t| alive(k) && alive(t));
        if self.reference.as_ref().is_some_and(|r| !alive(r)) {
            self.reference = None;
        }
        // The file browser, if open, feeds the added files.
        if let Some(browse) = &mut self.browse {
            browse.update(ctx);
            if let Some(paths) = browse.take_picked_multiple() {
                for p in paths {
                    self.add_file(&p.display().to_string());
                }
                self.browse = None;
            } else if matches!(
                browse.state(),
                egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled
            ) {
                self.browse = None;
            }
        }

        let mut outcome = Outcome::Keep;
        // While the file browser is up, it is the only dialog on screen: this one is
        // modal, so the browser would otherwise open behind it.
        if self.browse.is_some() {
            return outcome;
        }
        let mut open = true;
        const BODY_H: f32 = 500.0;
        crate::modal::fixed(ctx, "Align", egui::vec2(940.0, BODY_H + 110.0))
            .open(&mut open)
            .show(ctx, |ui| {
                // The body scrolls inside a fixed height, so a long list of files never
                // stretches the dialog.
                // The sequence list needs more room than the options (a row is a name, three
                // columns and a drop-down), so the halves are not equal.
                let total = ui.available_width();
                let gap = 14.0;
                let left_w = ((total - gap) * 0.56).floor();
                let right_w = total - gap - left_w;
                ui.horizontal_top(|ui| {
                    ui.spacing_mut().item_spacing.x = gap;
                    // Two scroll areas side by side need ids of their own.
                    ui.allocate_ui_with_layout(egui::vec2(left_w, BODY_H), egui::Layout::top_down(egui::Align::Min), |ui| {
                        ui.set_width(left_w);
                        egui::ScrollArea::vertical()
                            .id_salt("align_sequences_scroll")
                            .auto_shrink([false, false])
                            .max_height(BODY_H)
                            .show(ui, |ui| self.sequences(ui, folder));
                    });
                    ui.allocate_ui_with_layout(egui::vec2(right_w, BODY_H), egui::Layout::top_down(egui::Align::Min), |ui| {
                        ui.set_width(right_w);
                        egui::ScrollArea::vertical()
                            .id_salt("align_options_scroll")
                            .auto_shrink([false, false])
                            .max_height(BODY_H)
                            .show(ui, |ui| self.options(ui));
                    });
                });
                ui.separator();
                if let Some(e) = &self.error {
                    ui.colored_label(ui.visuals().error_fg_color, e);
                }
                ui.horizontal(|ui| {
                    let plan = self.plan();
                    let ready = !matches!(plan, Plan::NotReady(_));
                    if ui
                        .add_enabled(ready, egui::Button::new("Align"))
                        .on_hover_text(if plan == Plan::Reads {
                            "Trim each trace, turn each sequence to match its reference and align it; one tab per \
                             reference, with the chromatograms and the mismatches (the trace-align verb)"
                        } else {
                            "Run the alignment (the align verb) and open the result as a tab"
                        })
                        .clicked()
                    {
                        if plan == Plan::Reads {
                            match self.request() {
                                Ok(r) => outcome = Outcome::Run(Box::new(r)),
                                Err(e) => self.error = Some(e),
                            }
                        } else if let Some(id) = self.align(run) {
                            outcome = Outcome::Opened(id);
                        }
                    }
                    if ui.button("Cancel").on_hover_text("Close without aligning").clicked() {
                        outcome = Outcome::Close;
                    }
                    ui.weak(plan.describe());
                });
            });
        if !open && matches!(outcome, Outcome::Keep) {
            outcome = Outcome::Close;
        }
        outcome
    }

    /// The left half: the sequence type and the box of sequences to pick from.
    fn sequences(&mut self, ui: &mut Ui, folder: Option<&Path>) {
        ui.horizontal(|ui| {
            ui.label(RichText::new("Sequence type").strong());
            let mut protein = self.protein;
            ui.radio_value(&mut protein, false, "Nucleotide")
                .on_hover_text("Align DNA / RNA sequences and sequencing reads (scored by match and mismatch)");
            ui.radio_value(&mut protein, true, "Protein")
                .on_hover_text("Align amino-acid sequences (scored by BLOSUM62 or PAM250)");
            self.set_protein(protein);
        });
        ui.add_space(4.0);
        let offered = self.offered();
        let docs: Vec<Key> = offered.iter().filter(|k| matches!(k, Key::Doc(_))).cloned().collect();
        let project: Vec<Key> = self
            .folder_files
            .clone()
            .into_iter()
            .map(Key::File)
            .filter(|k| offered.contains(k))
            .collect();
        let added: Vec<Key> = self.files.clone().into_iter().map(|f| Key::File(PathBuf::from(f))).collect();
        // Raised box: darker than the dialog, so the list reads as one thing.
        let fill = ui.visuals().extreme_bg_color;
        let stroke = ui.visuals().widgets.noninteractive.bg_stroke;
        egui::Frame::new()
            .fill(fill)
            .stroke(stroke)
            .corner_radius(4.0)
            .inner_margin(8.0)
            .show(ui, |ui| {
                // The box fills the column, so its edge lines up with the rows below it.
                ui.set_width(ui.available_width());
                ui.label(RichText::new("Sequences").strong());
                ui.add(
                    egui::Label::new(
                        RichText::new("Tick = align it   Ref = reference of all   Circ = circular   last column = its own reference")
                            .weak(),
                    )
                    .wrap(),
                );
                ui.add_space(2.0);
                let unit = if self.protein { "aa" } else { "bp" };
                let none = if self.protein { "No protein documents are open." } else { "No nucleotide documents are open." };
                self.section(ui, "Open documents", None, &docs, none, unit);
                let title = folder
                    .and_then(|d| d.file_name())
                    .map_or_else(|| "Project folder".to_string(), |n| format!("Project folder \u{2014} {}", n.to_string_lossy()));
                let none = if folder.is_none() {
                    "No folder is open in the Files pane."
                } else if self.protein {
                    "No protein files in this folder."
                } else {
                    "No sequence files in this folder."
                };
                self.section(ui, &title, Some("The sequence files and traces in the folder open in the Files pane"), &project, none, unit);
                self.section(ui, "Added files", Some("Files added from the computer"), &added, "No files added.", unit);
            });
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            if ui
                .button("Browse\u{2026}")
                .on_hover_text("Add files from the computer: GenBank, FASTA or .ab1 traces")
                .clicked()
            {
                let mut d = crate::file_filters::sequences_and_traces(FileDialog::new());
                d.pick_multiple();
                self.browse = Some(d);
            }
            let r = ui.add(
                egui::TextEdit::singleline(&mut self.new_file)
                    .hint_text("path or pattern, e.g. reads/*.ab1")
                    .desired_width((ui.available_width() - 60.0).max(80.0)),
            );
            let enter = r.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
            if (ui.small_button("Add").on_hover_text("Add this path to the list; `*` patterns work").clicked() || enter)
                && !self.new_file.trim().is_empty()
            {
                let f = std::mem::take(&mut self.new_file);
                self.add_file(&f);
            }
        });
    }

    /// One section of the box: a heading and a row per sequence.
    fn section(&mut self, ui: &mut Ui, title: &str, tip: Option<&str>, keys: &[Key], none: &str, unit: &str) {
        let heading = ui.label(RichText::new(title).strong());
        if let Some(t) = tip {
            heading.on_hover_text(t);
        }
        if keys.is_empty() {
            ui.weak(none);
            ui.add_space(4.0);
            return;
        }
        ui.horizontal(|ui| {
            if ui.small_button("All").on_hover_text("Pick every sequence in this section").clicked() {
                self.chosen.extend(keys.iter().cloned());
            }
            if ui.small_button("None").on_hover_text("Unpick every sequence in this section").clicked() {
                for k in keys {
                    self.chosen.remove(k);
                }
            }
        });
        let offered = self.offered();
        let mut set_own: Option<(Key, Option<Key>)> = None;
        egui::Grid::new(("align_rows", title)).num_columns(4).spacing([10.0, 3.0]).show(ui, |ui| {
            for k in keys {
                let mut on = self.chosen.contains(k);
                let text = match k {
                    Key::Doc(b) => {
                        let len = self.docs.iter().find(|d| d.buffer == *b).map_or(0, |d| d.length);
                        format!("{}  ({len} {unit})", short(&self.label(k), 20))
                    }
                    Key::File(_) if k.is_trace() => format!("{}  (trace)", short(&self.label(k), 22)),
                    Key::File(_) => short(&self.label(k), 28),
                };
                let tip = match k {
                    Key::Doc(_) => format!("{} \u{2014} align this open document", self.label(k)),
                    Key::File(p) => p.display().to_string(),
                };
                if ui.checkbox(&mut on, text).on_hover_text(tip).changed() {
                    if on {
                        self.chosen.insert(k.clone());
                    } else {
                        self.chosen.remove(k);
                    }
                }
                // Ref: the reference of the whole alignment.
                let mut is_ref = self.reference.as_ref() == Some(k);
                if ui
                    .checkbox(&mut is_ref, "Ref")
                    .on_hover_text(
                        "Make this the reference of the alignment: every other sequence is aligned to it \
                         (and it is picked)",
                    )
                    .changed()
                {
                    if is_ref {
                        self.reference = Some(k.clone());
                        self.chosen.insert(k.clone());
                        // The sole reference: no sequence keeps a reference of its own.
                        self.own_ref.clear();
                    } else {
                        self.reference = None;
                    }
                }
                // Circ: a circular molecule (a plasmid), as its file says unless changed here.
                let native = self.native_circular(k);
                let mut circ = self.is_circular(k);
                let circ_usable = !self.protein && !k.is_trace();
                let circ_tip = format!(
                    "Compare this sequence around its circle: a circular plasmid is reverse-complemented and                      rotated to start where the first circular one starts. Its file says it is {}; tick or                      untick to override that.",
                    if native { "circular" } else { "linear" },
                );
                if ui
                    .add_enabled(circ_usable, egui::Checkbox::new(&mut circ, "Circ"))
                    .on_hover_text(circ_tip)
                    .on_disabled_hover_text("A protein or a sequencing trace is not circular")
                    .changed()
                {
                    if circ == native {
                        self.circ.remove(k);
                    } else {
                        self.circ.insert(k.clone(), circ);
                    }
                }
                // Its own reference, from the others in the list.
                let current = self.own_ref.get(k).cloned();
                let usable = !self.protein && self.reference.is_none();
                ui.add_enabled_ui(usable, |ui| {
                    egui::ComboBox::from_id_salt(("align_own_ref", title, k))
                        .selected_text(short(&current.as_ref().map_or_else(|| "\u{2014}".to_string(), |t| self.label(t)), 14))
                        .width(100.0)
                        .show_ui(ui, |ui| {
                            if ui.selectable_label(current.is_none(), "\u{2014} (the reference of all)").clicked() {
                                set_own = Some((k.clone(), None));
                            }
                            let f = crate::combo_filter::filter_box(ui, offered.len());
                            for t in offered.iter().filter(|t| *t != k && crate::combo_filter::matches(&f, &self.label(t))) {
                                if ui.selectable_label(current.as_ref() == Some(t), short(&self.label(t), 36)).clicked() {
                                    set_own = Some((k.clone(), Some(t.clone())));
                                }
                            }
                        })
                        .response
                        .on_hover_text(
                            "A reference for this sequence alone, chosen from the sequences in the list \
                             (it is picked too). Nucleotides only.",
                        )
                        .on_disabled_hover_text(if self.protein {
                            "A reference of its own needs nucleotide sequences"
                        } else {
                            "A reference is set for the whole alignment (Ref); untick it to give sequences \
                             references of their own"
                        });
                });
                ui.end_row();
            }
        });
        if let Some((k, t)) = set_own {
            match t {
                Some(t) => {
                    self.chosen.insert(k.clone());
                    self.chosen.insert(t.clone());
                    self.own_ref.insert(k, t);
                }
                None => {
                    self.own_ref.remove(&k);
                }
            }
        }
        ui.add_space(4.0);
    }

    /// The right half: the options the choices use. The others are grayed out.
    fn options(&mut self, ui: &mut Ui) {
        let plan = self.plan();
        let reads = plan == Plan::Reads;
        let pairs = matches!(plan, Plan::Pairwise | Plan::Reference(_) | Plan::Reads);
        let msa = plan == Plan::Msa;
        let any_trace = self.picked().iter().any(Key::is_trace);

        ui.label(RichText::new("Method").strong());
        ui.add_enabled_ui(msa, |ui| {
            ui.horizontal(|ui| {
                ui.label("Progressive (built-in), refinement rounds");
                ui.add(egui::DragValue::new(&mut self.refine_rounds).range(0..=20))
                    .on_hover_text(
                        "After the first pass, take each sequence out and realign it against the rest, keeping \
                         the change if the pairwise scores improve. 0 = off. A multiple alignment only.",
                    );
            });
        });
        ui.add_enabled_ui(pairs, |ui| {
            ui.horizontal(|ui| {
                ui.label("Pairing");
                ui.selectable_value(&mut self.mode, seqforge_bio::AlignMode::Auto, "Automatic").on_hover_text(
                    "Choose from the lengths: global when the two sequences are alike in length (whole \
                     plasmids), local when one is much shorter than the other (a read against a plasmid)",
                );
                ui.selectable_value(&mut self.mode, seqforge_bio::AlignMode::Global, "Global")
                    .on_hover_text("End to end (Needleman\u{2013}Wunsch, affine gaps)");
                ui.selectable_value(&mut self.mode, seqforge_bio::AlignMode::Local, "Local").on_hover_text(
                    "Only the best-matching stretch (Smith\u{2013}Waterman, affine gaps); the rest of each \
                     sequence is left out",
                );
            });
        });
        if !pairs {
            ui.weak("Pairing applies to two sequences, or to sequences aligned to a reference.");
        }
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.label(RichText::new(if self.protein { "Scores (protein)" } else { "Scores" }).strong());
            if ui
                .small_button("Reset to defaults")
                .on_hover_text("Back to the defaults in Settings \u{2192} Alignment")
                .clicked()
            {
                self.reset_parameters();
            }
        });
        if self.protein {
            egui::Grid::new("align_scores_protein").num_columns(2).show(ui, |ui| {
                ui.label("Matrix");
                egui::ComboBox::from_id_salt("align_matrix")
                    .selected_text(
                        seqforge_bio::SubMatrix::PROTEIN
                            .iter()
                            .find(|(m, _)| *m == self.matrix)
                            .map_or("BLOSUM62", |(_, n)| n),
                    )
                    .show_ui(ui, |ui| {
                        for (m, name) in seqforge_bio::SubMatrix::PROTEIN {
                            ui.selectable_value(&mut self.matrix, m, name);
                        }
                    })
                    .response
                    .on_hover_text("How each pair of amino acids scores: BLOSUM62 for most work, PAM250 for distant relatives");
                ui.end_row();
                ui.label("Gap open");
                ui.add(egui::DragValue::new(&mut self.protein_gap_open).range(-100..=0))
                    .on_hover_text("Cost of starting a gap; a gap of n columns costs open + n \u{d7} extend");
                ui.end_row();
                ui.label("Gap extend");
                ui.add(egui::DragValue::new(&mut self.protein_gap_extend).range(-100..=0))
                    .on_hover_text("Cost of each gap column");
                ui.end_row();
            });
        } else {
            egui::Grid::new("align_scores").num_columns(2).show(ui, |ui| {
                ui.label("Match");
                ui.add(egui::DragValue::new(&mut self.match_score).range(1..=100))
                    .on_hover_text("Score for two identical bases");
                ui.end_row();
                ui.label("Mismatch");
                ui.add(egui::DragValue::new(&mut self.mismatch).range(-100..=0))
                    .on_hover_text("Score for two different bases (zero or negative)");
                ui.end_row();
                ui.label("Gap open");
                ui.add(egui::DragValue::new(&mut self.gap_open).range(-100..=0))
                    .on_hover_text("Cost of starting a gap; a gap of n columns costs open + n \u{d7} extend");
                ui.end_row();
                ui.label("Gap extend");
                ui.add(egui::DragValue::new(&mut self.gap_extend).range(-100..=0))
                    .on_hover_text("Cost of each gap column");
                ui.end_row();
            });
        }
        if reads && !self.protein && !self.scores_changed() {
            ui.weak("Reads are scored stricter (+2 / \u{2212}3, gaps \u{2212}5 / \u{2212}2) unless you change these.");
        }
        ui.add_enabled_ui(!reads, |ui| {
            ui.checkbox(&mut self.free_end_gaps, "End gaps are free").on_hover_text(
                "On (the default): a sequence that is shorter, or starts later, is not charged for the part it \
                 lacks. Off: a strictly global alignment. Not used for reads.",
            );
        });

        ui.add_space(6.0);
        ui.label(RichText::new("Traces").strong());
        ui.add_enabled_ui(reads && any_trace, |ui| {
            ui.horizontal(|ui| {
                ui.checkbox(&mut self.trim, "Trim poor-quality ends")
                    .on_hover_text("Cut each trace back to where its quality is good (--no-trim keeps it all)");
                ui.add_enabled(
                    self.trim,
                    egui::DragValue::new(&mut self.min_quality).range(5..=40).prefix("Phred "),
                )
                .on_hover_text("Trim until ten calls in a row average at least this quality");
            });
        });
        if !any_trace {
            ui.weak("No trace is picked.");
        }

        ui.add_space(6.0);
        ui.label(RichText::new("Consensus").strong());
        ui.add_enabled_ui(!reads, |ui| {
            ui.horizontal(|ui| {
                ui.label("Threshold");
                ui.add(egui::DragValue::new(&mut self.consensus_threshold).range(0.05..=1.0).speed(0.01).fixed_decimals(2))
                    .on_hover_text(
                        "The share of sequences with a base in a column that a base needs for the consensus to \
                         call it (0.5 = simple majority)",
                    );
            });
            ui.checkbox(
                &mut self.consensus_ambiguity,
                if self.protein { "Ambiguity codes (B, Z, J, X)" } else { "IUPAC ambiguity codes" },
            )
            .on_hover_text(if self.protein {
                "Where no residue reaches the threshold, write B (D/N), Z (E/Q), J (I/L) or X (off: X)"
            } else {
                "Where no base reaches the threshold, write R, Y, N\u{2026} (off: N)"
            });
            ui.horizontal(|ui| {
                ui.label("Name");
                ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(f32::INFINITY))
                    .on_hover_text("A name for the alignment tab (default: the sequences' names)");
            });
        });
        if reads {
            ui.weak("Reads alignments have no consensus; each tab is named for its reference.");
        }
    }
}

/// A sequencing trace file.
fn is_trace(path: &Path) -> bool {
    path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("ab1"))
}

/// Whether the file at `path` holds a protein, judged from its first few kilobytes: a
/// `.faa` file, a FASTA whose letters are not nucleotides, or a GenBank `aa` record.
/// A pattern, or a file that cannot be read, is not.
fn sniff_protein(path: &Path) -> bool {
    use std::io::Read as _;
    if path.to_string_lossy().contains('*') {
        return false;
    }
    // SeqForge's own files say what they are by their extension.
    match path.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase).as_deref() {
        Some("sfpro") => return true,
        Some("sfdna") => return false,
        _ => {}
    }
    let mut buf = [0u8; 4096];
    let Ok(n) = std::fs::File::open(path).and_then(|mut f| f.read(&mut buf)) else {
        return false;
    };
    let text = String::from_utf8_lossy(&buf[..n]);
    let first = text.lines().next().unwrap_or("");
    if first.starts_with("LOCUS") {
        return first.split_whitespace().nth(3).is_some_and(|t| t.eq_ignore_ascii_case("aa"));
    }
    let seq: Vec<u8> = text
        .lines()
        .skip_while(|l| !l.starts_with('>'))
        .skip(1)
        .take_while(|l| !l.starts_with('>'))
        .flat_map(str::bytes)
        .collect();
    seqforge_bio::detect_molecule(&seq, Some(path)).is_protein()
}

/// Does the file say its molecule is circular? A GenBank file's LOCUS line does; a FASTA file or a
/// trace never does.
fn file_is_circular(path: &Path) -> bool {
    use std::io::Read;
    let genbank = path
        .extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| ["gb", "gbk", "genbank"].iter().any(|x| e.eq_ignore_ascii_case(x)));
    if !genbank {
        return false;
    }
    let mut head = [0u8; 512];
    let n = std::fs::File::open(path).and_then(|mut f| f.read(&mut head)).unwrap_or(0);
    let head = String::from_utf8_lossy(&head[..n]);
    head.lines().next().is_some_and(|l| l.starts_with("LOCUS") && l.to_ascii_lowercase().contains("circular"))
}

/// Whether `path` is a file the aligner can read: GenBank, FASTA, SeqForge's own `.sfdna` / `.sfpro`
/// or a trace.
fn is_readable_file(path: &Path) -> bool {
    path.extension().and_then(|e| e.to_str()).is_some_and(|e| {
        ["gb", "gbk", "genbank", "fasta", "fa", "fna", "ffn", "frn", "faa", "sfdna", "sfpro", "ab1"]
            .iter()
            .any(|x| e.eq_ignore_ascii_case(x))
    })
}

/// The name of the file a path (or pattern) points at, without its folders.
fn file_name(path: &str) -> String {
    Path::new(path).file_name().map_or_else(|| path.to_string(), |n| n.to_string_lossy().into_owned())
}

/// `text` cut to `n` characters with an ellipsis.
fn short(text: &str, n: usize) -> String {
    if text.chars().count() <= n {
        text.to_string()
    } else {
        format!("{}\u{2026}", text.chars().take(n.saturating_sub(1)).collect::<String>())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_folders_native_files_are_offered_by_their_molecule() {
        let dir = std::env::temp_dir().join(format!("sf-align-native-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        for n in ["a.sfpro", "b.SFPRO", "c.sfdna", "notes.txt"] {
            std::fs::write(dir.join(n), "{}").unwrap();
        }
        let mut d = AlignDialog::new(&AlignmentSettings::default());
        d.list_folder(Some(&dir));
        let names: Vec<String> = d.folder_files.iter().map(|p| file_name(&p.display().to_string())).collect();
        assert_eq!(names, vec!["a.sfpro", "b.SFPRO", "c.sfdna"]);
        d.set_protein(true);
        let offered: Vec<String> = d.offered().iter().map(|k| d.label(k)).collect();
        assert_eq!(offered, vec!["a.sfpro", "b.SFPRO"], "protein mode offers the .sfpro files");
        d.set_protein(false);
        let offered: Vec<String> = d.offered().iter().map(|k| d.label(k)).collect();
        assert_eq!(offered, vec!["c.sfdna"]);
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn docs() -> Vec<DocChoice> {
        (1..=3)
            .map(|i| DocChoice { buffer: i, name: format!("doc{i}"), length: 100 * i as usize, protein: false, circular: false })
            .collect()
    }

    /// A dialog that has seen the open documents.
    fn dialog() -> AlignDialog {
        let mut d = AlignDialog::new(&AlignmentSettings::default());
        d.docs = docs();
        d.doc_names = docs().into_iter().map(|c| (c.buffer, c.name)).collect();
        d
    }

    fn align_fields(req: ViewerRequest) -> (Vec<String>, Option<String>, Option<String>, Option<String>) {
        let ViewerRequest::Align { inputs, kind, mode, reference, .. } = req else { panic!("expected align") };
        (inputs, kind, mode, reference)
    }

    #[test]
    fn the_plan_follows_what_is_picked_and_which_reference_is_set() {
        let mut d = dialog();
        assert!(matches!(d.plan(), Plan::NotReady(_)));
        d.chosen.insert(Key::Doc(1));
        assert!(matches!(d.plan(), Plan::NotReady(_)), "one is not enough");
        d.chosen.insert(Key::Doc(2));
        assert_eq!(d.plan(), Plan::Pairwise);
        d.chosen.insert(Key::Doc(3));
        assert_eq!(d.plan(), Plan::Msa);
        // A reference for all makes it each-to-a-reference.
        d.reference = Some(Key::Doc(2));
        assert_eq!(d.plan(), Plan::Reference(Key::Doc(2)));
        // A reference that is not picked does not count.
        d.chosen.remove(&Key::Doc(2));
        assert_eq!(d.plan(), Plan::Pairwise);
        // A reference for all leaves no sequence a reference of its own.
        d.reference = Some(Key::Doc(2));
        d.own_ref.insert(Key::Doc(1), Key::Doc(3));
        d.chosen.insert(Key::Doc(2));
        assert_eq!(d.plan(), Plan::Reference(Key::Doc(2)));
        // A sequence with a reference of its own, or a trace, is the reads way.
        d.reference = None;
        d.chosen.insert(Key::Doc(2));
        d.own_ref.insert(Key::Doc(1), Key::Doc(3));
        assert_eq!(d.plan(), Plan::Reads);
        d.own_ref.clear();
        d.chosen.insert(Key::File(PathBuf::from("reads/a.ab1")));
        d.reference = Some(Key::Doc(1));
        d.files.push("reads/a.ab1".into());
        assert_eq!(d.plan(), Plan::Reads);
        // Switching type drops the picks.
        d.set_protein(true);
        assert!(matches!(d.plan(), Plan::NotReady(_)));
    }

    #[test]
    fn the_align_request_follows_the_choices() {
        let mut d = dialog();
        d.chosen = [Key::Doc(1), Key::Doc(3)].into_iter().collect();
        d.add_file("reads/*.fasta");
        d.add_file("  C:/data/other.gb ");
        d.add_file("reads/*.fasta"); // once only
        d.add_file("   ");
        assert_eq!(d.picked().len(), 4, "added files are picked as they are added");
        let (inputs, kind, mode, reference) = align_fields(d.request().unwrap());
        assert_eq!(inputs, ["buffer:1", "buffer:3", "reads/*.fasta", "C:/data/other.gb"]);
        assert_eq!(kind.as_deref(), Some("msa"));
        assert_eq!((mode, reference), (None, None), "neither applies to a multiple alignment");

        d.chosen = [Key::Doc(1), Key::Doc(3)].into_iter().collect();
        d.mode = seqforge_bio::AlignMode::Local;
        let (_, kind, mode, _) = align_fields(d.request().unwrap());
        assert_eq!((kind.as_deref(), mode.as_deref()), (Some("pairwise"), Some("local")));

        d.chosen.insert(Key::Doc(2));
        d.reference = Some(Key::Doc(2));
        let (_, kind, _, reference) = align_fields(d.request().unwrap());
        assert_eq!((kind.as_deref(), reference.as_deref()), (Some("reference"), Some("doc2")));
    }

    #[test]
    fn traces_and_own_references_make_a_trace_align_request() {
        let mut d = dialog();
        d.chosen = [Key::Doc(1), Key::Doc(2)].into_iter().collect();
        d.reference = Some(Key::Doc(1));
        d.files.push("C:/reads/x.ab1".into());
        d.chosen.insert(Key::File(PathBuf::from("C:/reads/x.ab1")));
        d.own_ref.insert(Key::Doc(2), Key::Doc(1));
        d.trim = false;
        // With a reference for all, a reference of one's own is not used.
        let ViewerRequest::TraceAlign { pairs, .. } = d.request().unwrap() else { panic!() };
        assert!(pairs.is_empty());
        d.reference = None;
        d.mode = seqforge_bio::AlignMode::Global;
        let ViewerRequest::TraceAlign { reads, references, pairs, no_trim, mode, match_score, .. } = d.request().unwrap() else {
            panic!("expected trace-align")
        };
        assert_eq!(references, ["buffer:1"], "the reference is not also a read");
        assert_eq!(reads, ["buffer:2", "C:/reads/x.ab1"]);
        assert_eq!(pairs, ["doc2=doc1"]);
        assert!(no_trim);
        assert_eq!(mode.as_deref(), Some("global"));
        assert_eq!(match_score, None, "reads keep their own scores until these are changed");
        d.match_score = 9;
        let ViewerRequest::TraceAlign { match_score, .. } = d.request().unwrap() else { panic!() };
        assert_eq!(match_score, Some(9));
    }

    /// The Circ box overrides what a document or file says: only the differences are sent.
    #[test]
    fn circ_boxes_send_only_what_differs_from_the_files() {
        let mut d = dialog();
        d.docs[0].circular = true; // doc1 is a circular document
        d.chosen = [Key::Doc(1), Key::Doc(2), Key::Doc(3)].into_iter().collect();
        let topology = |d: &mut AlignDialog| match d.request().unwrap() {
            ViewerRequest::Align { topology, .. } => topology,
            other => panic!("expected align, got {other:?}"),
        };
        assert!(topology(&mut d).is_empty(), "nothing changed");
        assert!(d.is_circular(&Key::Doc(1)) && !d.is_circular(&Key::Doc(2)));
        d.circ.insert(Key::Doc(2), true);
        d.circ.insert(Key::Doc(1), false);
        assert_eq!(topology(&mut d), ["doc1=linear", "doc2=circular"]);
        // Setting it back to what the file says sends nothing.
        d.circ.insert(Key::Doc(1), true);
        d.circ.remove(&Key::Doc(2));
        assert!(topology(&mut d).is_empty());
        // A reference run sends the topology of its reference.
        d.circ.insert(Key::Doc(3), true);
        d.reference = Some(Key::Doc(3));
        d.chosen.insert(Key::File(PathBuf::from("reads/a.ab1")));
        d.files.push("reads/a.ab1".into());
        let ViewerRequest::TraceAlign { topology, .. } = d.request().unwrap() else { panic!() };
        assert_eq!(topology, ["doc3=circular"]);
    }

    /// A GenBank file's LOCUS line says whether it is circular; FASTA never does.
    #[test]
    fn a_files_own_topology_is_read_from_its_locus_line() {
        let dir = std::env::temp_dir().join(format!("seqforge-circ-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let (c, l, f) = (dir.join("c.gb"), dir.join("l.gb"), dir.join("x.fasta"));
        std::fs::write(&c, "LOCUS       p     10 bp    DNA     circular UNK 01-JAN-1970
").unwrap();
        std::fs::write(&l, "LOCUS       p     10 bp    DNA     linear UNK 01-JAN-1970
").unwrap();
        std::fs::write(&f, ">x circular
ACGT
").unwrap();
        assert!(file_is_circular(&c) && !file_is_circular(&l) && !file_is_circular(&f));
        assert!(!file_is_circular(&dir.join("missing.gb")));
        let _ = std::fs::remove_dir_all(dir);
    }

    #[test]
    fn the_dialog_draws_the_box_and_names_sequences_the_way_the_verbs_do() {
        let mut d = dialog();
        d.chosen.insert(Key::Doc(1));
        let ctx = egui::Context::default();
        let mut run = |_: ViewerRequest| -> Result<ViewerResponse, String> { Err("unused".into()) };
        for _ in 0..3 {
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                assert!(matches!(d.show(ctx, &docs(), None, &mut run), Outcome::Keep));
            });
        }
        assert_eq!(d.offered(), [Key::Doc(1), Key::Doc(2), Key::Doc(3)]);
        assert_eq!(d.label(&Key::File(PathBuf::from("C:/a/b/pUC19.gb"))), "pUC19.gb");
        assert_eq!(d.reference_name(&Key::File(PathBuf::from("C:/a/b/pUC19.gb"))), "pUC19");
    }

    #[test]
    fn switching_the_sequence_type_drops_what_was_picked_of_the_other() {
        let mut d = dialog();
        d.chosen.insert(Key::Doc(1));
        d.reference = Some(Key::Doc(1));
        d.files.push("a.fasta".into());
        d.set_protein(true);
        assert!(d.protein && d.chosen.is_empty() && d.files.is_empty() && d.reference.is_none());
        // The request now scores by a matrix, not match / mismatch.
        d.docs = vec![
            DocChoice { buffer: 1, name: "p1".into(), length: 10, protein: true, circular: false },
            DocChoice { buffer: 2, name: "p2".into(), length: 10, protein: true, circular: false },
        ];
        d.chosen.extend([Key::Doc(1), Key::Doc(2)]);
        let ViewerRequest::Align { matrix, match_score, .. } = d.request().unwrap() else { panic!() };
        assert_eq!((matrix.as_deref(), match_score), (Some("blosum62"), None));
        d.set_protein(true);
        assert_eq!(d.chosen.len(), 2, "choosing the same type again keeps the picks");
        assert!(AlignDialog::new(&AlignmentSettings::default()).with_protein(true).protein);
    }

    #[test]
    fn a_file_of_the_other_kind_is_refused_and_a_trace_is_always_nucleotide() {
        let dir = std::env::temp_dir().join(format!("seqforge-aligntype-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let prot = dir.join("p.faa");
        std::fs::write(&prot, ">p\nMKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ\n").unwrap();
        let dna = dir.join("d.fasta");
        std::fs::write(&dna, ">d\nACGTACGTACGTACGTACGTACGT\n").unwrap();
        let ab1 = dir.join("t.ab1");
        std::fs::write(&ab1, b"ABIF").unwrap();
        let mut d = dialog();
        d.add_file(&prot.display().to_string());
        assert!(d.files.is_empty() && d.error.is_some(), "protein in a nucleotide alignment");
        d.add_file(&dna.display().to_string());
        d.add_file(&ab1.display().to_string());
        assert_eq!(d.files.len(), 2);
        let mut p = AlignDialog::new(&AlignmentSettings::default()).with_protein(true);
        p.add_file(&dna.display().to_string());
        p.add_file(&ab1.display().to_string());
        assert!(p.files.is_empty() && p.error.is_some());
        p.add_file(&prot.display().to_string());
        assert_eq!(p.files.len(), 1);
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_project_section_lists_readable_files_and_nothing_starts_picked() {
        let dir = std::env::temp_dir().join(format!("seqforge-aldlg-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        for f in ["b.gb", "A.fasta", "notes.txt", "c.sfaln", "r.ab1"] {
            std::fs::write(dir.join(f), "x").unwrap();
        }
        let mut d = dialog();
        assert_eq!(d.name, "Alignment", "the name starts as Alignment");
        d.list_folder(Some(&dir));
        let names: Vec<String> = d.folder_files.iter().map(|p| file_name(&p.display().to_string())).collect();
        assert_eq!(names, ["A.fasta", "b.gb", "r.ab1"], "sequence files and traces only, by name");
        assert!(d.chosen.is_empty() && d.picked().is_empty());
        d.chosen.insert(Key::File(dir.join("b.gb")));
        d.reference = Some(Key::File(dir.join("b.gb")));
        assert_eq!(d.picked().len(), 1);
        // Another folder replaces the list and drops what was picked from it.
        d.list_folder(None);
        assert!(d.folder_files.is_empty() && d.chosen.is_empty() && d.reference.is_none());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn file_names_are_shown_without_their_folders() {
        assert_eq!(file_name("C:/a/b/pUC19.gb"), "pUC19.gb");
        assert_eq!(file_name("reads/*.fasta"), "*.fasta");
        assert_eq!(file_name("plain.gb"), "plain.gb");
        assert_eq!(short("abcdefghij", 6), "abcde\u{2026}");
        assert_eq!(short("abc", 6), "abc");
    }

    #[test]
    fn scores_refinement_and_consensus_travel_and_reset_restores_the_settings() {
        let s = AlignmentSettings {
            match_score: 2,
            mismatch: -3,
            mode: "local".into(),
            consensus_threshold: 0.7,
            ..AlignmentSettings::default()
        };
        let mut d = AlignDialog::new(&s);
        d.docs = docs();
        assert!(d.mode == seqforge_bio::AlignMode::Local && d.match_score == 2 && (d.consensus_threshold - 0.7).abs() < 1e-9);
        d.chosen = [Key::Doc(1), Key::Doc(2), Key::Doc(3)].into_iter().collect();
        d.match_score = 9;
        d.refine_rounds = 3;
        d.consensus_ambiguity = false;
        d.name = "mine".into();
        let ViewerRequest::Align { match_score, mismatch, refine, consensus_n, name, open, penalize_end_gaps, .. } =
            d.request().unwrap()
        else {
            panic!()
        };
        assert_eq!((match_score, mismatch, refine), (Some(9), Some(-3), Some(3)));
        assert!(consensus_n && open && !penalize_end_gaps);
        assert_eq!(name.as_deref(), Some("mine"));
        d.reset_parameters();
        assert_eq!((d.match_score, d.refine_rounds), (2, 0));
        assert!(d.consensus_ambiguity);
    }

    #[test]
    fn aligning_opens_the_result_and_an_error_stays_in_the_dialog() {
        let mut d = dialog();
        d.chosen = [Key::Doc(1), Key::Doc(2)].into_iter().collect();
        let mut ok = |_: ViewerRequest| -> Result<ViewerResponse, String> {
            Ok(ViewerResponse::Alignment {
                names: vec![],
                rows: vec![],
                consensus: String::new(),
                columns: 0,
                conserved: 0,
                identity: 1.0,
                pairwise: vec![],
                written: None,
                id: Some(AlignId(7)),
                alignment_kind: "msa".into(),
                algorithm: String::new(),
                reference: None,
                spans: vec![],
                similarity: 1.0,
                similarity_matrix: vec![],
                scores: vec![],
                identical: vec![],
                similar: vec![],
                total: vec![],
                view: vec![],
                selection: None,
                selected_text: None,
            })
        };
        assert_eq!(d.align(&mut ok), Some(AlignId(7)));
        let mut bad = |_: ViewerRequest| Err("no files match \"x\"".to_string());
        assert_eq!(d.align(&mut bad), None);
        assert_eq!(d.error.as_deref(), Some("no files match \"x\""));
    }

    #[test]
    fn a_long_list_of_files_scrolls_and_never_stretches_the_dialog() {
        let ctx = egui::Context::default();
        let mut d = AlignDialog::new(&AlignmentSettings::default());
        for i in 0..300 {
            d.add_file(&format!("C:/some/long/folder/name/reads/sample_{i:03}.fasta"));
        }
        let mut run = |_: ViewerRequest| -> Result<ViewerResponse, String> { Err("unused".into()) };
        let screen = egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1100.0, 800.0));
        let mut used = egui::Rect::NOTHING;
        for k in 0..4 {
            let input = egui::RawInput { screen_rect: Some(screen), time: Some(f64::from(k) * 0.1), ..Default::default() };
            let _ = ctx.run(input, |ctx| {
                d.show(ctx, &docs(), None, &mut run);
                if let Some(r) = ctx.memory(|m| m.area_rect(egui::Id::new("Align"))) {
                    used = r;
                }
            });
        }
        assert!(used.is_positive() && used.height() <= 660.0 && used.width() <= 980.0, "the dialog stays its size: {used:?}");
    }

    #[test]
    fn the_dialog_draws_for_every_plan() {
        let ctx = egui::Context::default();
        let picks: [&[u64]; 4] = [&[], &[1, 2], &[1, 2, 3], &[1, 2, 3]];
        for (n, ids) in picks.iter().enumerate() {
            let mut d = AlignDialog::new(&AlignmentSettings::default());
            d.chosen = ids.iter().map(|b| Key::Doc(*b)).collect();
            if n == 3 {
                d.reference = Some(Key::Doc(1));
                d.own_ref.insert(Key::Doc(2), Key::Doc(3));
            }
            let mut run = |_: ViewerRequest| -> Result<ViewerResponse, String> { Err("unused".into()) };
            for _ in 0..4 {
                let _ = ctx.run(egui::RawInput::default(), |ctx| {
                    assert!(matches!(d.show(ctx, &docs(), None, &mut run), Outcome::Keep));
                });
            }
        }
    }
}
