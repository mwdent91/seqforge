//! **Tools → Library Generator…**: a wizard that builds site-saturation and point-mutation
//! libraries from a protein or nucleotide template, and writes either a full enumerated library
//! (multi-FASTA, nucleotide) or one degenerate sequence (`.sfdna`), with a statistics sidecar.
//!
//! The wizard is a thin shell over the headless `seqforge-library` engine: this module owns the
//! window and the step state machine; the steps are in their own files and only mutate
//! [`LibraryWizard`] and draw.
//!
//! ## The fixed-size contract
//!
//! One window, one id, the same size on every frame and every step ([`WIZARD_SIZE`]). Inside it,
//! three bands are placed by explicit size, not by layout flow: a header, a body (everything
//! left over) and a pinned footer. A step draws only into the body; if its content does not fit
//! it scrolls, it never grows the window. Sub-dialogs (variant picker, enzyme picker, confirm)
//! are their own fixed-size modals. `Ctrl+Shift+L` outlines the contract rectangle.

mod seq_view;
mod step_build;
mod step_review;
mod step_sites;
mod step_template;
mod variant_picker;

use std::collections::{BTreeMap, BTreeSet};
use std::hash::{Hash, Hasher};
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::Receiver;
use std::time::Instant;

use egui::{Color32, RichText, Ui};
use egui_file_dialog::FileDialog;
use seqforge_bio::CodonTable;
use seqforge_library::build::{BuildMsg, BuildOutcome, HeaderScheme, OutputOptions, Tier};
use seqforge_library::enzymes::{self, MotifSet, Resolved};
use seqforge_library::plan::{DegeneratePlan, FullPlan, OutputMode, Spec};
use seqforge_library::revtrans::Scheme;
use seqforge_library::sites::{LibraryType, NumberingTrack, Shape, Site};
use seqforge_library::stats::{SaturationStats, SiteModel, WtFreq};
use seqforge_library::template::{Alphabet, Frame, Template};
use seqforge_library::Count;

use crate::protein_dialogs::Outcome;

/// The one size of the wizard window, on every step.
pub const WIZARD_SIZE: egui::Vec2 = egui::vec2(1040.0, 720.0);
const HEADER_H: f32 = 56.0;
const FOOTER_H: f32 = 48.0;
const TITLE: &str = "Library Generator";

// ── What the wizard is told about the app ───────────────────────────────────────────────────

/// A CDS annotated on a record.
#[derive(Debug, Clone)]
pub struct CdsInfo {
    pub label: String,
    pub start: usize,
    pub end: usize,
    pub reverse: bool,
}

/// An open record the wizard can take its template from.
#[derive(Debug, Clone)]
pub struct RecordSource {
    pub name: String,
    pub protein: bool,
    pub text: Vec<u8>,
    pub cds: Vec<CdsInfo>,
}

/// Everything from the app the wizard reads, gathered once per frame.
#[derive(Debug, Clone, Default)]
pub struct LibraryEnv {
    pub records: Vec<RecordSource>,
    pub active: Option<usize>,
    pub tables: Vec<CodonTable>,
    /// Where a new library is saved by default: the folder open in the Files pane, else Documents.
    pub save_dir: PathBuf,
}

impl LibraryEnv {
    /// Gather the open records and the codon tables.
    pub fn collect(state: &mut crate::app::AppState) -> LibraryEnv {
        let mut env = LibraryEnv::default();
        let mut views: Vec<_> = state.workspace.views.values().map(|v| (v.id.0, v.buffer_id)).collect();
        views.sort_by_key(|v| v.0);
        let active_buffer = state.workspace.active_view().map(|v| v.buffer_id);
        let mut seen = Vec::new();
        for (_, bid) in views {
            if seen.contains(&bid.0) {
                continue;
            }
            seen.push(bid.0);
            let Some(arc) = state.workspace.buffers.get(bid) else { continue };
            let Ok(buf) = arc.read() else { continue };
            if buf.text.is_empty() {
                continue;
            }
            let mut cds = Vec::new();
            if let Some(ann) = state.workspace.buffers.annotations(bid) {
                for f in ann.iter().filter(|f| f.raw_kind == "CDS") {
                    let r = f.location.bounds(buf.text.len());
                    if r.end > r.start {
                        cds.push(CdsInfo {
                            label: if f.label.is_empty() { "CDS".into() } else { f.label.clone() },
                            start: r.start,
                            end: r.end,
                            reverse: f.strand == seqforge_core::Strand::Reverse,
                        });
                    }
                }
            }
            if active_buffer == Some(bid) {
                env.active = Some(env.records.len());
            }
            env.records.push(RecordSource {
                name: seqforge_session::display_name(&buf),
                protein: buf.molecule.is_protein(),
                text: buf.text.clone(),
                cds,
            });
        }
        env.save_dir = state
            .browser
            .save_dir()
            .or_else(|| directories::UserDirs::new().and_then(|u| u.document_dir().map(PathBuf::from)))
            .or_else(|| std::env::current_dir().ok())
            .unwrap_or_default();
        let (ws, _) = state.session();
        env.tables = seqforge_session::codon::tables(ws).into_iter().map(|(t, _)| t).collect();
        env
    }
}

// ── The wizard ─────────────────────────────────────────────────────────────────────────────

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Step {
    Template,
    Sites,
    Build,
    Review,
    Progress,
}

impl Step {
    const FLOW: [Step; 5] = [Step::Template, Step::Sites, Step::Build, Step::Review, Step::Progress];

    fn index(self) -> usize {
        Self::FLOW.iter().position(|s| *s == self).unwrap_or(0)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub(crate) enum SourceKind {
    Active,
    Other,
    Paste,
    File,
}

/// A reading-frame choice as the radio group shows it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum FrameUi {
    /// The n-th annotated CDS of the source.
    Annotated(usize),
    Plus(u8),
    Minus(u8),
}

/// A change that would invalidate the table, waiting for the user's answer.
#[derive(Debug, Clone)]
pub(crate) enum Pending {
    Frame(FrameUi),
    Source(SourceKind),
    Record(usize),
    Alphabet(Option<Alphabet>),
}

impl Pending {
    fn what(&self) -> &'static str {
        match self {
            Pending::Frame(_) => "the reading frame",
            Pending::Source(_) | Pending::Record(_) => "the template",
            Pending::Alphabet(_) => "the template type",
        }
    }
}

/// The text of the template as resolved from the chosen source.
#[derive(Debug, Clone, Default)]
pub(crate) struct Loaded {
    pub name: String,
    pub text: Vec<u8>,
    /// `Some` when the source says what it is (a record's molecule); `None` = detect.
    pub molecule: Option<Alphabet>,
    pub cds: Vec<CdsInfo>,
}

/// Everything computed from the choices, cached until they change.
#[derive(Default)]
pub(crate) struct Derived {
    pub key: u64,
    pub error: Option<String>,
    pub spec: Option<Spec>,
    pub models: Vec<SiteModel>,
    pub sat: Option<SaturationStats>,
    pub deg: Option<DegeneratePlan>,
    pub full: Option<Arc<FullPlan>>,
    pub count: Count,
    pub bytes: Count,
    pub secs: f64,
    pub protein_div: Count,
    pub nt_div: Count,
    pub resolved: Resolved,
}

/// A full-library build on a worker thread.
pub(crate) struct Job {
    rx: Receiver<BuildMsg>,
    cancel: Arc<AtomicBool>,
    keep_partial: Arc<AtomicBool>,
    done: Count,
    total: Count,
    bytes: u64,
    eta: Option<f64>,
    started: Instant,
    cancelling: bool,
}

/// What was written.
pub(crate) struct Finished {
    pub library: Option<PathBuf>,
    pub stats: Option<(PathBuf, PathBuf)>,
    pub records: Count,
    pub bytes: u64,
    pub seconds: f64,
    pub cancelled: bool,
    pub kept_partial: bool,
    pub unresolved: usize,
    pub error: Option<String>,
}

pub struct LibraryWizard {
    pub(crate) step: Step,
    // template
    pub(crate) source: SourceKind,
    pub(crate) other: usize,
    pub(crate) paste: String,
    pub(crate) file_path: Option<PathBuf>,
    pub(crate) file_loaded: Option<Result<Loaded, String>>,
    pub(crate) alphabet: Option<Alphabet>,
    pub(crate) frame: FrameUi,
    pub(crate) library_type: LibraryType,
    pub(crate) name: String,
    pub(crate) loaded: Loaded,
    pub(crate) template: Result<Template, String>,
    pub(crate) tracks: Vec<NumberingTrack>,
    /// CDR band of the scheme being viewed (see `view_scheme`).
    pub(crate) cdr_band: Vec<Option<u8>>,
    /// One CDR band per entry of `tracks`: each scheme draws its CDR boundaries differently.
    pub(crate) cdr_bands: Vec<Vec<Option<u8>>>,
    /// Index into `tracks` of the numbering scheme shown, or `None` for plain residue numbers.
    pub(crate) view_scheme: Option<usize>,
    pub(crate) template_key: u64,
    pub(crate) pending: Option<Pending>,
    pub(crate) first_frame: bool,
    // sites
    pub(crate) sites: Vec<Site>,
    pub(crate) selection: BTreeSet<usize>,
    pub(crate) anchor: Option<usize>,
    pub(crate) positions_text: String,
    pub(crate) positions_error: Option<String>,
    pub(crate) picker: Option<variant_picker::VariantPicker>,
    pub(crate) saturation_default: String,
    // build options
    pub(crate) shape: Shape,
    pub(crate) include_parent: bool,
    pub(crate) output: OutputMode,
    pub(crate) host: String,
    pub(crate) rev_scheme: usize,
    pub(crate) min_usage: f64,
    pub(crate) seed: u64,
    pub(crate) seed_text: String,
    pub(crate) wt_fixed: bool,
    pub(crate) wt_f: f64,
    pub(crate) load_note: Option<String>,
    pub(crate) amber: bool,
    pub(crate) depth: f64,
    pub(crate) picked_enzymes: BTreeSet<String>,
    pub(crate) typed_enzymes: String,
    pub(crate) enzyme_picker: Option<step_build::EnzymePicker>,
    pub(crate) overrides: BTreeMap<usize, String>,
    // output
    pub(crate) header: HeaderScheme,
    pub(crate) wrap: usize,
    pub(crate) gzip: bool,
    pub(crate) out_path: Option<PathBuf>,
    pub(crate) save_dialog: Option<FileDialog>,
    pub(crate) open_dialog: Option<FileDialog>,
    /// Default save folder, refreshed from the app each frame.
    pub(crate) default_dir: PathBuf,
    pub(crate) confirm_large: bool,
    // run
    pub(crate) derived: Derived,
    pub(crate) job: Option<Job>,
    pub(crate) finished: Option<Finished>,
    pub(crate) debug_outline: bool,
}

const REV_SCHEMES: [&str; 4] = ["Most frequent", "Random (uniform)", "Weighted random (host usage)", "Weighted random, minimum usage"];

impl LibraryWizard {
    pub fn new() -> Self {
        let seed = seqforge_library::revtrans::fresh_seed() & 0xFFFF_FFFF;
        LibraryWizard {
            step: Step::Template,
            source: SourceKind::Active,
            other: 0,
            paste: String::new(),
            file_path: None,
            file_loaded: None,
            alphabet: None,
            frame: FrameUi::Plus(1),
            library_type: LibraryType::Saturation,
            name: String::new(),
            loaded: Loaded::default(),
            template: Err("no template".into()),
            tracks: Vec::new(),
            cdr_band: Vec::new(),
            cdr_bands: Vec::new(),
            view_scheme: None,
            template_key: 0,
            pending: None,
            first_frame: true,
            sites: Vec::new(),
            selection: BTreeSet::new(),
            anchor: None,
            positions_text: String::new(),
            positions_error: None,
            picker: None,
            saturation_default: "NNK".into(),
            shape: Shape::Combinatorial,
            include_parent: false,
            output: OutputMode::Degenerate,
            host: "human".into(),
            rev_scheme: 0,
            min_usage: 0.10,
            seed,
            seed_text: seed.to_string(),
            wt_fixed: false,
            wt_f: 0.5,
            load_note: None,
            amber: false,
            depth: 3.0,
            picked_enzymes: BTreeSet::new(),
            typed_enzymes: String::new(),
            enzyme_picker: None,
            overrides: BTreeMap::new(),
            header: HeaderScheme::NameMutations,
            wrap: 60,
            gzip: false,
            out_path: None,
            save_dialog: None,
            open_dialog: None,
            default_dir: PathBuf::new(),
            confirm_large: false,
            derived: Derived::default(),
            job: None,
            finished: None,
            debug_outline: false,
        }
    }

    pub(crate) fn scheme(&self) -> Scheme {
        match self.rev_scheme {
            0 => Scheme::MostFrequent,
            1 => Scheme::Random,
            2 => Scheme::Weighted,
            _ => Scheme::WeightedMin(self.min_usage),
        }
    }

    pub(crate) fn protein_template(&self) -> bool {
        self.template.as_ref().is_ok_and(|t| t.alphabet == Alphabet::Protein)
    }

    pub(crate) fn template_ok(&self) -> Option<&Template> {
        self.template.as_ref().ok()
    }

    /// Whether the current step lets the user go on.
    fn can_next(&self) -> bool {
        match self.step {
            Step::Template => self.template.is_ok(),
            Step::Sites => !self.sites.is_empty() && self.template.is_ok(),
            Step::Build => self.derived.error.is_none() && self.derived.spec.is_some(),
            Step::Review => {
                self.derived.error.is_none()
                    && self.out_path.is_some()
                    && (self.output == OutputMode::Degenerate
                        || self.derived.count > 0
                        && (seqforge_library::build::tier(self.derived.count, self.derived.bytes) != Tier::Red || self.confirm_large))
            }
            Step::Progress => false,
        }
    }

    fn running(&self) -> bool {
        self.job.is_some()
    }

    // ── resolving the template ───────────────────────────────────────────────────────────

    fn resolve_source(&mut self, env: &LibraryEnv) -> Loaded {
        let from_record = |r: &RecordSource| Loaded {
            name: r.name.clone(),
            text: r.text.clone(),
            molecule: Some(if r.protein { Alphabet::Protein } else { Alphabet::Nucleotide }),
            cds: r.cds.clone(),
        };
        match self.source {
            SourceKind::Active => env.active.and_then(|i| env.records.get(i)).map(from_record).unwrap_or_default(),
            SourceKind::Other => env.records.get(self.other).map(from_record).unwrap_or_default(),
            SourceKind::Paste => {
                let (n, seq) = seqforge_library::template::clean_sequence(&self.paste);
                Loaded { name: n.unwrap_or_else(|| "pasted".into()), text: seq, molecule: None, cds: Vec::new() }
            }
            SourceKind::File => match &self.file_loaded {
                Some(Ok(l)) => l.clone(),
                _ => Loaded::default(),
            },
        }
    }

    /// Rebuild the template, numbering and CDR band when any input changed.
    fn refresh_template(&mut self, env: &LibraryEnv) {
        let loaded = self.resolve_source(env);
        let mut h = std::collections::hash_map::DefaultHasher::new();
        (&loaded.text, &loaded.name, self.source, self.alphabet.map(|a| a as u8), format!("{:?}", self.frame)).hash(&mut h);
        let key = h.finish();
        if key == self.template_key && !self.first_frame {
            return;
        }
        let first = std::mem::replace(&mut self.first_frame, false);
        self.template_key = key;
        let source_changed = loaded.text != self.loaded.text || first;
        self.loaded = loaded;
        if self.name.is_empty() || source_changed {
            self.name = self.loaded.name.clone();
        }
        let alphabet = self
            .alphabet
            .or(self.loaded.molecule)
            .unwrap_or_else(|| seqforge_library::template::detect_alphabet(&self.loaded.text));
        // An annotated CDS is the default frame when the record has one (and the frame is not set).
        if source_changed && alphabet == Alphabet::Nucleotide {
            self.frame = if self.loaded.cds.is_empty() { FrameUi::Plus(1) } else { FrameUi::Annotated(0) };
        }
        if let FrameUi::Annotated(i) = self.frame {
            if i >= self.loaded.cds.len() {
                self.frame = FrameUi::Plus(1);
            }
        }
        self.template = if self.loaded.text.is_empty() {
            Err("no sequence yet".into())
        } else {
            match alphabet {
                Alphabet::Protein => Template::protein(&self.name, &self.loaded.text),
                Alphabet::Nucleotide => {
                    let frame = match self.frame {
                        FrameUi::Plus(k) => Frame::Plus(k),
                        FrameUi::Minus(k) => Frame::Minus(k),
                        FrameUi::Annotated(i) => {
                            let c = &self.loaded.cds[i];
                            Frame::Cds { start: c.start, end: c.end, reverse: c.reverse }
                        }
                    };
                    Template::nucleotide(&self.name, &self.loaded.text, frame)
                }
            }
            .map_err(|e| e.0)
        };
        self.compute_numbering();
        // Positions no longer valid for this template are dropped (the user confirmed any change
        // that would do it; a fresh wizard has none).
        if let Ok(t) = &self.template {
            self.sites.retain(|s| s.pos < t.n_residues() && t.protein[s.pos] == s.wt);
        } else {
            self.sites.clear();
        }
        self.selection.clear();
        self.anchor = None;
    }

    fn compute_numbering(&mut self) {
        self.tracks.clear();
        self.cdr_bands.clear();
        self.cdr_band.clear();
        let Ok(t) = &self.template else { return };
        if t.n_residues() < 20 || t.n_residues() > 900 {
            return;
        }
        let n = t.n_residues();
        for (scheme, label) in [("imgt", "IMGT"), ("kabat", "Kabat"), ("chothia", "Chothia"), ("martin", "Martin"), ("aho", "AHo")] {
            let Ok((stretches, residues)) = seqforge_session::numbering::compute(&t.protein, Some(&format!("{scheme}-v")), None, None) else {
                continue;
            };
            if stretches.is_empty() || residues.is_empty() {
                continue;
            }
            let mut labels = vec![None; n];
            let mut band = vec![None; n];
            for r in &residues {
                if r.index < n {
                    labels[r.index] = Some(r.label.clone());
                    band[r.index] = r.region.strip_prefix("CDR").and_then(|k| k.parse::<u8>().ok());
                }
            }
            self.tracks.push(NumberingTrack { scheme: label.into(), labels });
            self.cdr_bands.push(band);
        }
        // Keep the chosen scheme across rebuilds when it still exists; otherwise start on the first.
        self.view_scheme = match self.view_scheme {
            Some(i) if i < self.tracks.len() => Some(i),
            _ if self.tracks.is_empty() => None,
            _ => Some(0),
        };
        self.apply_view_scheme();
    }

    /// Point `cdr_band` at the CDR boundaries of the scheme being viewed.
    pub(crate) fn apply_view_scheme(&mut self) {
        self.cdr_band = match self.view_scheme.and_then(|i| self.cdr_bands.get(i)) {
            Some(b) => b.clone(),
            None => Vec::new(),
        };
    }

    /// Add a position to the table (replacing one already there).
    pub(crate) fn add_site(&mut self, mut site: Site) {
        let Some(t) = self.template_ok() else { return };
        site.wt = t.protein[site.pos];
        site.numbering = self
            .tracks
            .iter()
            .filter_map(|tr| tr.labels.get(site.pos).cloned().flatten().map(|l| (tr.scheme.clone(), l)))
            .collect();
        seqforge_library::sites::upsert(&mut self.sites, site);
    }

    // ── derived values ─────────────────────────────────────────────────────────────────────

    fn fingerprint(&self) -> u64 {
        let mut h = std::collections::hash_map::DefaultHasher::new();
        (
            (&self.template_key, format!("{:?}", self.sites), self.library_type as u8, self.shape as u8, self.include_parent, self.output as u8),
            (&self.host, self.rev_scheme, self.min_usage.to_bits(), self.seed, self.wt_fixed, self.wt_f.to_bits()),
            (self.amber, self.depth.to_bits(), &self.saturation_default, &self.picked_enzymes, &self.typed_enzymes),
            (format!("{:?}", self.overrides), self.header as u8, self.wrap, self.gzip),
        )
            .hash(&mut h);
        h.finish()
    }

    fn recompute(&mut self, env: &LibraryEnv) {
        let key = self.fingerprint();
        if key == self.derived.key && self.derived.spec.is_some() || key == self.derived.key && self.derived.error.is_some() {
            return;
        }
        let mut d = Derived { key, ..Default::default() };
        let template = match &self.template {
            Ok(t) => t.clone(),
            Err(e) => {
                d.error = Some(e.clone());
                self.derived = d;
                return;
            }
        };
        let Some(host) = env.tables.iter().find(|t| t.key == self.host).or_else(|| env.tables.first()) else {
            d.error = Some("no codon table is available".into());
            self.derived = d;
            return;
        };
        let picked = enzymes::from_names(self.picked_enzymes.iter().map(String::as_str));
        let typed = enzymes::resolve(&self.typed_enzymes);
        d.resolved = enzymes::union(&[&picked, &typed]);
        let mut spec = Spec::new(self.library_type, host.clone());
        spec.shape = self.shape;
        spec.include_parent = self.include_parent;
        spec.sites = self.sites.clone();
        spec.default_scheme = self.saturation_default.clone();
        spec.amber = self.amber;
        spec.depth = self.depth;
        spec.output = self.output;
        spec.scheme = self.scheme();
        spec.seed = self.seed;
        spec.avoid = MotifSet::new(d.resolved.motifs.clone());
        spec.wt_freq = if self.wt_fixed { WtFreq::Fixed(self.wt_f) } else { WtFreq::Uniform };
        if self.sites.is_empty() {
            d.spec = Some(spec);
            self.derived = d;
            return;
        }
        if let Err(e) = spec.validate(&template) {
            d.error = Some(e.0);
            d.spec = Some(spec);
            self.derived = d;
            return;
        }
        if spec.library_type == LibraryType::Saturation {
            d.models = seqforge_library::plan::site_models(&template, &spec);
            d.sat = Some(seqforge_library::stats::saturation_stats(&d.models, spec.wt_freq, spec.amber, spec.depth));
        }
        let opts = self.output_options();
        match spec.output {
            OutputMode::Degenerate => match seqforge_library::plan::resolve_degenerate(&template, &spec, &self.overrides) {
                Ok(p) => {
                    d.count = 1;
                    d.protein_div = p.protein_diversity();
                    d.nt_div = p.nucleotide_diversity();
                    d.bytes = p.sequence.len() as Count;
                    d.deg = Some(p);
                }
                Err(e) => d.error = Some(e.0),
            },
            OutputMode::Full => match seqforge_library::plan::resolve_full(&template, &spec) {
                Ok(p) => {
                    d.count = p.count();
                    d.bytes = seqforge_library::build::exact_size(&p, &opts);
                    d.secs = seqforge_library::build::estimate_seconds(&p, &opts);
                    let counts = p.choice_counts();
                    d.protein_div = seqforge_library::stats::product(&counts);
                    d.nt_div = d.protein_div;
                    d.full = Some(Arc::new(p));
                }
                Err(e) => d.error = Some(e.0),
            },
        }
        d.spec = Some(spec);
        self.derived = d;
    }

    pub(crate) fn output_options(&self) -> OutputOptions {
        OutputOptions { header: self.header, wrap: self.wrap, gzip: self.gzip }
    }

    // ── navigation ─────────────────────────────────────────────────────────────────────────

    fn go_next(&mut self) {
        let i = self.step.index();
        if i + 1 < Step::FLOW.len() {
            self.step = Step::FLOW[i + 1];
        }
        if self.step == Step::Review && self.out_path.is_none() {
            self.default_out_path();
        }
    }

    fn go_back(&mut self) {
        let i = self.step.index();
        if i > 0 && !self.running() {
            self.step = Step::FLOW[i - 1];
        }
    }

    pub(crate) fn default_out_path(&mut self) {
        let stem = self.name.replace(|c: char| !c.is_alphanumeric() && c != '-' && c != '_', "_");
        let stem = if stem.is_empty() { "library".to_string() } else { stem };
        let ext = match (self.output, self.gzip) {
            (OutputMode::Degenerate, _) => "sfdna",
            (OutputMode::Full, false) => "fasta",
            (OutputMode::Full, true) => "fasta.gz",
        };
        let dir = self.default_dir.clone();
        self.out_path = Some(dir.join(format!("{stem}_library.{ext}")));
    }

    /// Start writing the library.
    fn build(&mut self) {
        let (Some(path), Ok(template)) = (self.out_path.clone(), self.template.clone()) else { return };
        let Some(spec) = self.derived.spec.clone() else { return };
        let o = self.output_options();
        match self.output {
            OutputMode::Degenerate => {
                let Some(plan) = self.derived.deg.clone() else { return };
                let result = seqforge_library::export::write_degenerate(&plan, &template, spec.seed, &path).and_then(|_| {
                    let report = seqforge_library::report::degenerate_report(&spec, &template, &plan, self.derived.sat.as_ref(), Some(&path));
                    seqforge_library::report::write(&report, &path)
                });
                self.finished = Some(match result {
                    Ok(stats) => Finished {
                        library: Some(path),
                        stats: Some(stats),
                        records: 1,
                        bytes: plan.sequence.len() as u64,
                        seconds: 0.0,
                        cancelled: false,
                        kept_partial: false,
                        unresolved: plan.possible_sites.len(),
                        error: None,
                    },
                    Err(e) => Finished { library: None, stats: None, records: 0, bytes: 0, seconds: 0.0, cancelled: false, kept_partial: false, unresolved: 0, error: Some(e.0) },
                });
                self.step = Step::Progress;
            }
            OutputMode::Full => {
                let Some(plan) = self.derived.full.clone() else { return };
                let cancel = Arc::new(AtomicBool::new(false));
                let keep = Arc::new(AtomicBool::new(false));
                let (_handle, rx) = seqforge_library::build::spawn(plan.clone(), o, path, cancel.clone(), keep.clone());
                self.job = Some(Job {
                    rx,
                    cancel,
                    keep_partial: keep,
                    done: 0,
                    total: plan.count(),
                    bytes: 0,
                    eta: None,
                    started: Instant::now(),
                    cancelling: false,
                });
                self.finished = None;
                self.step = Step::Progress;
            }
        }
    }

    /// Drain the worker's messages; write the statistics when it finishes.
    fn poll_job(&mut self, ctx: &egui::Context) {
        let Some(job) = &mut self.job else { return };
        let mut outcome: Option<Result<BuildOutcome, String>> = None;
        while let Ok(m) = job.rx.try_recv() {
            match m {
                BuildMsg::Progress { done, total, bytes, eta_secs } => {
                    job.done = done;
                    job.total = total;
                    job.bytes = bytes;
                    job.eta = eta_secs.or(job.eta);
                }
                BuildMsg::Finished(o) => outcome = Some(Ok(o)),
                BuildMsg::Failed(e) => outcome = Some(Err(e)),
            }
        }
        if outcome.is_none() {
            ctx.request_repaint();
            return;
        }
        self.job = None;
        let fin = match outcome.expect("some") {
            Err(e) => Finished { library: None, stats: None, records: 0, bytes: 0, seconds: 0.0, cancelled: false, kept_partial: false, unresolved: 0, error: Some(e) },
            Ok(o) => {
                let (Some(plan), Some(spec), Ok(t)) = (self.derived.full.clone(), self.derived.spec.clone(), self.template.clone()) else {
                    return;
                };
                let report = seqforge_library::report::full_report(&spec, &t, &plan, self.derived.sat.as_ref(), &self.output_options(), Some(&o));
                let stats_for = o.path.clone().or_else(|| self.out_path.clone());
                let stats = stats_for.and_then(|p| seqforge_library::report::write(&report, &p).ok());
                Finished {
                    library: o.path.clone(),
                    stats,
                    records: o.records,
                    bytes: o.bytes,
                    seconds: o.seconds,
                    cancelled: o.cancelled,
                    kept_partial: o.kept_partial,
                    unresolved: plan.enzymes.unresolved.len() + o.junction_unresolved as usize,
                    error: None,
                }
            }
        };
        self.finished = Some(fin);
    }

    // ── the window ───────────────────────────────────────────────────────────────────────────

    pub fn show(&mut self, ctx: &egui::Context, env: &LibraryEnv) -> Outcome {
        self.default_dir = env.save_dir.clone();
        self.refresh_template(env);
        self.recompute(env);
        self.poll_job(ctx);
        if ctx.input(|i| i.modifiers.ctrl && i.modifiers.shift && i.key_pressed(egui::Key::L)) {
            self.debug_outline = !self.debug_outline;
        }
        // File pickers are the only thing on screen while they are up (the wizard is modal).
        if self.run_pickers(ctx, env) {
            return Outcome::Keep;
        }
        let mut open = true;
        let mut close = false;
        let mut go_next = false;
        let mut go_back = false;
        let mut do_build = false;
        let window = crate::modal::fixed(ctx, TITLE, WIZARD_SIZE).open(&mut open).resizable(false).collapsible(false);
        let response = window.show(ctx, |ui| {
            // Header: a fixed band.
            ui.allocate_ui(egui::vec2(ui.available_width(), HEADER_H), |ui| self.header(ui));
            ui.separator();
            // Body: everything left, minus the footer.
            let body_h = (ui.available_height() - FOOTER_H - ui.spacing().item_spacing.y * 2.0).max(40.0);
            ui.allocate_ui(egui::vec2(ui.available_width(), body_h), |ui| {
                ui.set_min_size(egui::vec2(ui.available_width(), body_h));
                ui.set_max_size(egui::vec2(ui.available_width(), body_h));
                self.body(ui, env);
            });
            ui.separator();
            // Footer: pinned.
            ui.allocate_ui(egui::vec2(ui.available_width(), FOOTER_H - 8.0), |ui| {
                self.footer(ui, &mut close, &mut go_next, &mut go_back, &mut do_build);
            });
        });
        if self.debug_outline {
            if let Some(r) = response {
                ctx.debug_painter().rect_stroke(
                    egui::Rect::from_min_size(r.response.rect.min, WIZARD_SIZE),
                    0.0,
                    egui::Stroke::new(1.0, Color32::RED),
                    egui::StrokeKind::Outside,
                );
            }
        }
        self.sub_dialogs(ctx, env);
        if go_back {
            self.go_back();
        }
        if go_next {
            self.go_next();
        }
        if do_build {
            self.build();
            // A degenerate sequence is written at once: open it like any new file and leave.
            // (A full library is only saved: it is a multi-sequence file, which is not opened.)
            if self.output == OutputMode::Degenerate && self.job.is_none() {
                if let Some(path) = self.finished.as_ref().filter(|f| f.error.is_none()).and_then(|f| f.library.clone()) {
                    return Outcome::Run(Box::new(seqforge_core::ViewerRequest::Open { path }));
                }
            }
        }
        if !open || close {
            if let Some(j) = &self.job {
                j.cancel.store(true, Ordering::Relaxed);
            }
            return Outcome::Close;
        }
        Outcome::Keep
    }

    fn header(&self, ui: &mut Ui) {
        ui.horizontal_wrapped(|ui| {
            ui.heading(match self.step {
                Step::Template => "1 · Template and library type",
                Step::Sites => "2 · Select positions",
                Step::Build => match self.library_type {
                    LibraryType::Point => "3 · Point-mutation build options",
                    LibraryType::Saturation => "3 · Saturation strategy",
                },
                Step::Review => "4 · Review and confirm",
                Step::Progress => "5 · Build",
            });
        });
        ui.horizontal(|ui| {
            let names = ["Template", "Positions", "Build options", "Review", "Build"];
            for (i, n) in names.iter().enumerate() {
                let cur = i == self.step.index();
                let text = RichText::new(format!("{} {n}", i + 1));
                ui.label(if cur { text.strong() } else { text.weak() });
                if i + 1 < names.len() {
                    ui.weak("›");
                }
            }
        });
    }

    fn body(&mut self, ui: &mut Ui, env: &LibraryEnv) {
        match self.step {
            Step::Template => crate::modal::scroll(ui, |ui| self.step_template(ui, env)),
            Step::Sites => crate::modal::scroll(ui, |ui| self.step_sites(ui)),
            Step::Build => self.step_build(ui, env),
            Step::Review => crate::modal::scroll(ui, |ui| self.step_review(ui)),
            Step::Progress => crate::modal::scroll(ui, |ui| self.step_progress(ui)),
        }
    }

    fn footer(&mut self, ui: &mut Ui, close: &mut bool, next: &mut bool, back: &mut bool, build: &mut bool) {
        ui.horizontal(|ui| {
            let editing = self.step != Step::Progress;
            if ui.add_enabled(editing && self.step != Step::Template, egui::Button::new("‹ Back")).clicked() {
                *back = true;
            }
            if self.step != Step::Progress && ui.button("Cancel").clicked() {
                *close = true;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| match self.step {
                Step::Review => {
                    if ui.add_enabled(self.can_next(), egui::Button::new(RichText::new("Build").strong())).clicked() {
                        *build = true;
                    }
                }
                Step::Progress => {
                    if self.job.is_none() && ui.button("Close").clicked() {
                        *close = true;
                    }
                }
                _ => {
                    if ui.add_enabled(self.can_next(), egui::Button::new(RichText::new("Next ›").strong())).clicked() {
                        *next = true;
                    }
                    if let Some(why) = self.why_not_next() {
                        ui.weak(why);
                    }
                }
            });
        });
    }

    fn why_not_next(&self) -> Option<String> {
        if self.can_next() {
            return None;
        }
        Some(match self.step {
            Step::Template => self.template.as_ref().err().cloned().unwrap_or_default(),
            Step::Sites => "Add at least one position".into(),
            Step::Build => self.derived.error.clone().unwrap_or_default(),
            _ => String::new(),
        })
    }

    /// The modal sub-dialogs, each its own fixed-size window.
    fn sub_dialogs(&mut self, ctx: &egui::Context, env: &LibraryEnv) {
        // Confirm: a change that would wipe the table.
        if let Some(p) = self.pending.clone() {
            let mut answer: Option<bool> = None;
            crate::modal::fixed(ctx, "Change and clear positions?", egui::vec2(460.0, 170.0)).collapsible(false).show(ctx, |ui| {
                ui.label(format!(
                    "Changing {} will remove all {} selected positions. This cannot be undone.",
                    p.what(),
                    self.sites.len()
                ));
                ui.add_space(12.0);
                ui.horizontal(|ui| {
                    // Default focus on the safe choice.
                    let keep = ui.button("Keep current");
                    if !ui.memory(|m| m.has_focus(keep.id)) && ui.memory(|m| m.focused().is_none()) {
                        keep.request_focus();
                    }
                    if keep.clicked() {
                        answer = Some(false);
                    }
                    if ui.button(RichText::new("Change and clear").color(Color32::from_rgb(220, 100, 80))).clicked() {
                        answer = Some(true);
                    }
                });
            });
            match answer {
                Some(true) => {
                    self.pending = None;
                    self.sites.clear();
                    self.overrides.clear();
                    match p {
                        Pending::Frame(f) => self.frame = f,
                        Pending::Source(s) => {
                            self.source = s;
                            self.alphabet = None;
                        }
                        Pending::Record(i) => self.other = i,
                        Pending::Alphabet(a) => self.alphabet = a,
                    }
                }
                Some(false) => self.pending = None,
                None => {}
            }
        }
        self.variant_picker_dialog(ctx);
        self.enzyme_picker_dialog(ctx);
        let _ = env;
    }

    fn run_pickers(&mut self, ctx: &egui::Context, _env: &LibraryEnv) -> bool {
        let mut active = false;
        if let Some(d) = &mut self.open_dialog {
            d.update(ctx);
            active = true;
            if let Some(p) = d.picked().map(std::path::Path::to_path_buf) {
                self.open_dialog = None;
                self.load_file(&p);
            } else if matches!(d.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                self.open_dialog = None;
            }
        }
        if let Some(d) = &mut self.save_dialog {
            d.update(ctx);
            active = true;
            if let Some(p) = d.picked().map(std::path::Path::to_path_buf) {
                self.save_dialog = None;
                self.out_path = Some(p);
            } else if matches!(d.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                self.save_dialog = None;
            }
        }
        active
    }

    fn load_file(&mut self, path: &std::path::Path) {
        self.file_path = Some(path.to_path_buf());
        self.file_loaded = Some(match seqforge_bio::load(path) {
            Ok(doc) => Ok(Loaded {
                name: doc.name.clone(),
                molecule: Some(if doc.molecule.is_protein() { Alphabet::Protein } else { Alphabet::Nucleotide }),
                cds: doc
                    .features
                    .iter()
                    .filter(|f| f.raw_kind == "CDS")
                    .map(|f| {
                        let r = f.location.bounds(doc.sequence.len());
                        CdsInfo { label: f.label.clone(), start: r.start, end: r.end, reverse: f.strand == seqforge_core::Strand::Reverse }
                    })
                    .filter(|c| c.end > c.start)
                    .collect(),
                text: doc.sequence,
            }),
            Err(e) => Err(e.to_string()),
        });
        // Force a refresh.
        self.template_key = 0;
        self.source = SourceKind::File;
    }
}

impl Default for LibraryWizard {
    fn default() -> Self {
        Self::new()
    }
}

pub(crate) use seqforge_library::{count_words, thousands};

#[cfg(test)]
mod tests;
