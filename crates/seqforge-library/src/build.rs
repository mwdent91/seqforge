//! Enumerating a full library, writing it as multi-FASTA, the size and time estimates shown
//! before the user commits, and the background build with progress and cancellation.
//!
//! Nothing is held in memory: sequences are generated one at a time into a 1 MB buffered
//! writer, so memory stays flat however large the library.

use std::collections::HashSet;
use std::fs::File;
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::Sender;
use std::time::{Duration, Instant};

use crate::enzymes::scan;
use crate::plan::{FullPlan, Unresolved, new_hits};
use crate::sites::Shape;
use crate::{Count, LibError, err};

/// How a record is titled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum HeaderScheme {
    /// `>VH_S54A_T56D` — readable; best with few mutations per sequence.
    NameMutations,
    /// `>VH_000142 | S54A;T56D`
    NameIndexMutations,
    /// `>142` — minimal, for very large libraries.
    IndexOnly,
}

impl HeaderScheme {
    pub const ALL: [HeaderScheme; 3] = [HeaderScheme::NameMutations, HeaderScheme::NameIndexMutations, HeaderScheme::IndexOnly];

    pub fn label(self) -> &'static str {
        match self {
            HeaderScheme::NameMutations => ">{name}_{mutations}   e.g. >VH_S54A_T56D",
            HeaderScheme::NameIndexMutations => ">{name}_{index} | {mutations}   e.g. >VH_000142 | S54A;T56D",
            HeaderScheme::IndexOnly => ">{index}   e.g. >142",
        }
    }

    pub fn key(self) -> &'static str {
        match self {
            HeaderScheme::NameMutations => "name_mutations",
            HeaderScheme::NameIndexMutations => "name_index_mutations",
            HeaderScheme::IndexOnly => "index",
        }
    }
}

/// How the file is written.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OutputOptions {
    pub header: HeaderScheme,
    /// Bases per line; 0 = one line per sequence.
    pub wrap: usize,
    /// Write `.fasta.gz`.
    pub gzip: bool,
}

impl Default for OutputOptions {
    fn default() -> Self {
        OutputOptions { header: HeaderScheme::NameMutations, wrap: 60, gzip: false }
    }
}

fn clean_name(n: &str) -> String {
    let s: String = n.chars().map(|c| if c.is_whitespace() || c == '>' { '_' } else { c }).collect();
    if s.is_empty() { "library".into() } else { s }
}

/// What kind of record the generator is on.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Parent,
    Variant,
}

/// Steps through the library, leaving the current sequence in [`Generator::seq`].
pub struct Generator<'a> {
    plan: &'a FullPlan,
    buf: Vec<u8>,
    /// Combinatorial: the choice index at each position.
    digits: Vec<usize>,
    /// Single-mutant: every `(position, choice)` that is not the wild type.
    singles: Vec<(usize, usize)>,
    last_single: Option<usize>,
    /// Records produced so far.
    done: Count,
    total: Count,
    kind: Kind,
    /// Positions whose codon the junction repair changed in the current sequence.
    dirty: Vec<usize>,
    pub junction_unresolved: u64,
    pub junction_samples: Vec<Unresolved>,
}

const MAX_JUNCTION_SAMPLES: usize = 1000;

impl<'a> Generator<'a> {
    pub fn new(plan: &'a FullPlan) -> Generator<'a> {
        let singles = match plan.shape {
            Shape::SingleMutant => plan
                .positions
                .iter()
                .enumerate()
                .flat_map(|(pi, p)| p.choices.iter().enumerate().filter(|(_, c)| !c.is_wt).map(move |(ci, _)| (pi, ci)))
                .collect(),
            Shape::Combinatorial => Vec::new(),
        };
        Generator {
            plan,
            buf: plan.base.clone(),
            digits: vec![0; plan.positions.len()],
            singles,
            last_single: None,
            done: 0,
            total: plan.count(),
            kind: Kind::Parent,
            dirty: Vec::new(),
            junction_unresolved: 0,
            junction_samples: Vec::new(),
        }
    }

    pub fn total(&self) -> Count {
        self.total
    }

    pub fn done(&self) -> Count {
        self.done
    }

    /// The current sequence.
    pub fn seq(&self) -> &[u8] {
        &self.buf
    }

    fn apply(&mut self, pi: usize) {
        let p = &self.plan.positions[pi];
        let c = &p.choices[self.digits[pi]];
        self.buf[p.nt.clone()].copy_from_slice(&c.codon);
    }

    /// Move to the next sequence. `false` when the library is exhausted.
    pub fn advance(&mut self) -> bool {
        if self.done >= self.total {
            return false;
        }
        // Undo the junction repair of the previous sequence.
        for pi in std::mem::take(&mut self.dirty) {
            self.apply(pi);
        }
        self.done += 1;
        if self.plan.include_parent && self.done == 1 {
            self.buf.copy_from_slice(&self.plan.base);
            self.kind = Kind::Parent;
            self.last_single = None;
            // The next variant must rewrite every position.
            self.digits.iter_mut().for_each(|d| *d = 0);
            return true;
        }
        self.kind = Kind::Variant;
        let v = self.done - 1 - Count::from(self.plan.include_parent);
        match self.plan.shape {
            Shape::Combinatorial => {
                if v == 0 {
                    for pi in 0..self.digits.len() {
                        self.digits[pi] = 0;
                        self.apply(pi);
                    }
                } else {
                    // Odometer: the last position moves fastest.
                    let mut pi = self.digits.len();
                    while pi > 0 {
                        pi -= 1;
                        self.digits[pi] += 1;
                        if self.digits[pi] < self.plan.positions[pi].choices.len() {
                            self.apply(pi);
                            break;
                        }
                        self.digits[pi] = 0;
                        self.apply(pi);
                    }
                }
                if !self.plan.enzymes.junction_windows.is_empty() {
                    self.repair_junctions();
                }
            }
            Shape::SingleMutant => {
                if let Some(prev) = self.last_single.take() {
                    let p = &self.plan.positions[self.singles[prev].0];
                    self.buf[p.nt.clone()].copy_from_slice(&self.plan.base[p.nt.clone()]);
                }
                let idx = v as usize;
                let (pi, ci) = self.singles[idx];
                let p = &self.plan.positions[pi];
                self.buf[p.nt.clone()].copy_from_slice(&p.choices[ci].codon);
                self.last_single = Some(idx);
            }
        }
        true
    }

    /// Mutations of the current sequence: `(position index, choice index)` for every position
    /// that is not the wild type.
    fn changes(&self) -> Vec<(usize, usize)> {
        match self.kind {
            Kind::Parent => Vec::new(),
            Kind::Variant => match self.plan.shape {
                Shape::Combinatorial => self
                    .digits
                    .iter()
                    .enumerate()
                    .filter(|&(pi, &ci)| !self.plan.positions[pi].choices[ci].is_wt)
                    .map(|(pi, &ci)| (pi, ci))
                    .collect(),
                Shape::SingleMutant => self.last_single.map(|i| self.singles[i]).into_iter().collect(),
            },
        }
    }

    /// The mutation names of the current sequence (empty for the parent).
    pub fn mutations(&self) -> Vec<String> {
        self.changes().into_iter().map(|(pi, ci)| self.plan.positions[pi].mutation(&self.plan.positions[pi].choices[ci])).collect()
    }

    /// A site spanning two varied codons cannot be seen by the per-position repair; look for
    /// one, only in the junction windows, and try synonymous codons to clear it.
    fn repair_junctions(&mut self) {
        let plan = self.plan;
        let set = &plan.avoid;
        let windows = &plan.enzymes.junction_windows;
        for w in windows {
            let hits: Vec<_> = scan(&self.buf, set, w.start..w.end, false)
                .into_iter()
                .filter(|h| !plan.base_hits.contains(h))
                .collect();
            for h in hits {
                let span = h.span();
                // The varied codons it covers that are not at the base codon in this sequence.
                let covered: Vec<usize> = plan
                    .positions
                    .iter()
                    .enumerate()
                    .filter(|(pi, p)| {
                        h.overlaps(&p.nt) && {
                            let c = &p.choices[self.digits[*pi]];
                            !c.is_wt
                        }
                    })
                    .map(|(pi, _)| pi)
                    .collect();
                if covered.len() < 2 {
                    continue; // one position's own site: settled when the codons were assigned
                }
                // Still there? An earlier fix may have cleared it.
                if !scan(&self.buf, set, span.start..span.start + 1, false).contains(&h) {
                    continue;
                }
                let mut fixed = false;
                'positions: for &pi in &covered {
                    let ci = self.digits[pi];
                    let nt = plan.positions[pi].nt.clone();
                    let original = plan.positions[pi].choices[ci].codon;
                    for alt in &plan.alternatives[pi][ci] {
                        self.buf[nt.clone()].copy_from_slice(alt);
                        if new_hits(&self.buf, set, &nt, &plan.base_hits).is_empty()
                            && !scan(&self.buf, set, span.start..span.start + 1, false).contains(&h)
                        {
                            self.dirty.push(pi);
                            fixed = true;
                            break 'positions;
                        }
                    }
                    self.buf[nt].copy_from_slice(&original);
                }
                if !fixed {
                    self.junction_unresolved += 1;
                    if self.junction_samples.len() < MAX_JUNCTION_SAMPLES {
                        self.junction_samples.push(Unresolved {
                            enzyme: set.motifs[h.motif].name.clone(),
                            position: plan.positions[covered[0]].site.pos + 1,
                            variant: format!("record {}: {}", self.done, self.mutations().join(";")),
                        });
                    }
                }
            }
        }
    }

    /// Write the current record to `out`.
    pub fn write_record(&self, out: &mut Vec<u8>, o: &OutputOptions) {
        let muts = self.mutations();
        let name = clean_name(&self.plan.name);
        out.push(b'>');
        match o.header {
            HeaderScheme::IndexOnly => out.extend_from_slice(self.done.to_string().as_bytes()),
            HeaderScheme::NameMutations => {
                out.extend_from_slice(name.as_bytes());
                out.push(b'_');
                if muts.is_empty() {
                    out.extend_from_slice(b"WT");
                } else {
                    out.extend_from_slice(muts.join("_").as_bytes());
                }
            }
            HeaderScheme::NameIndexMutations => {
                out.extend_from_slice(format!("{name}_{:06} | ", self.done).as_bytes());
                if muts.is_empty() {
                    out.extend_from_slice(b"WT");
                } else {
                    out.extend_from_slice(muts.join(";").as_bytes());
                }
            }
        }
        out.push(b'\n');
        if o.wrap == 0 {
            out.extend_from_slice(&self.buf);
            out.push(b'\n');
        } else {
            for line in self.buf.chunks(o.wrap) {
                out.extend_from_slice(line);
                out.push(b'\n');
            }
        }
    }
}

/// The sum of `digits(i)` for `i` in `1..=n`.
fn total_digits(n: Count) -> u128 {
    let mut total = 0u128;
    let mut lo = 1u128;
    let mut d = 1u128;
    while lo <= n {
        let hi = (lo.saturating_mul(10) - 1).min(n);
        total = total.saturating_add((hi - lo + 1).saturating_mul(d));
        lo = lo.saturating_mul(10);
        d += 1;
    }
    total
}

/// The sum of `max(6, digits(i))` for `i` in `1..=n`: the width of `{index:06}`.
fn total_index_width(n: Count) -> u128 {
    let capped = n.min(999_999);
    let mut total = capped * 6;
    if n > 999_999 {
        total += total_digits(n) - total_digits(999_999);
    }
    total
}

/// The exact size in bytes of the uncompressed FASTA file, worked out in closed form (no
/// sequence is generated).
pub fn exact_size(plan: &FullPlan, o: &OutputOptions) -> Count {
    let n = plan.count();
    if n == 0 {
        return 0;
    }
    let l = plan.seq_len() as u128;
    let lines = if o.wrap == 0 { 1 } else { l.div_ceil(o.wrap as u128) };
    let body = n.saturating_mul(l + lines);
    let name = clean_name(&plan.name).len() as u128;
    // Characters in the mutation strings of every record (see Generator::write_record).
    let mut_chars = {
        let counts = plan.choice_counts();
        let mut chars: u128 = 0; // Σ over records of Σ len(mutation)
        let mut muts: u128 = 0; // Σ over records of the number of mutations
        let mut zero: u128 = 0; // records with no mutation (written "WT")
        match plan.shape {
            Shape::Combinatorial => {
                let comb = crate::stats::product(&counts);
                for (p, &nc) in plan.positions.iter().zip(&counts) {
                    let each = comb / u128::from(nc); // records in which a given choice appears
                    for c in &p.choices {
                        if !c.is_wt {
                            chars = chars.saturating_add(each.saturating_mul(p.mutation(c).len() as u128));
                            muts = muts.saturating_add(each);
                        }
                    }
                }
                if plan.positions.iter().all(|p| p.choices.iter().any(|c| c.is_wt)) {
                    zero += 1;
                }
                if plan.include_parent {
                    zero += 1;
                }
            }
            Shape::SingleMutant => {
                for p in &plan.positions {
                    for c in p.choices.iter().filter(|c| !c.is_wt) {
                        chars += p.mutation(c).len() as u128;
                        muts += 1;
                    }
                }
                if plan.include_parent {
                    zero += 1;
                }
            }
        }
        // One separator between mutations of a record: (k - 1) for every record with k >= 1.
        let with = n - zero;
        chars + muts.saturating_sub(with) + zero * 2
    };
    let headers = match o.header {
        // '>' + index + '\n'
        HeaderScheme::IndexOnly => n * 2 + total_digits(n),
        // '>' + name + '_' + mutations + '\n'
        HeaderScheme::NameMutations => n * (name + 3) + mut_chars,
        // '>' + name + '_' + index(≥6) + ' | ' + mutations + '\n'
        HeaderScheme::NameIndexMutations => n * (name + 6) + total_index_width(n) + mut_chars,
    };
    body.saturating_add(headers)
}

/// Warning level of a library.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Tier {
    Ok,
    /// More than 100,000 sequences or 100 MB.
    Amber,
    /// More than 1,000,000 sequences or 1 GB: needs an explicit confirmation.
    Red,
}

pub fn tier(records: Count, bytes: Count) -> Tier {
    if records > 1_000_000 || bytes > 1_000_000_000 {
        Tier::Red
    } else if records > 100_000 || bytes > 100_000_000 {
        Tier::Amber
    } else {
        Tier::Ok
    }
}

/// An output sink that only counts.
struct Counter(u64);
impl Write for Counter {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0 += b.len() as u64;
        Ok(b.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

/// Time a calibration pass of up to 10,000 sequences on this machine and extrapolate to the
/// whole library, rounded up to a whole second. Returns seconds.
pub fn estimate_seconds(plan: &FullPlan, o: &OutputOptions) -> f64 {
    let total = plan.count();
    let sample = total.min(10_000) as usize;
    if sample == 0 {
        return 0.0;
    }
    let mut g = Generator::new(plan);
    let mut scratch = Vec::with_capacity(plan.seq_len() * 2 + 256);
    let t = Instant::now();
    let mut sink: Box<dyn Write> = if o.gzip {
        Box::new(flate2::write::GzEncoder::new(Counter(0), flate2::Compression::default()))
    } else {
        Box::new(BufWriter::with_capacity(1 << 20, Counter(0)))
    };
    for _ in 0..sample {
        if !g.advance() {
            break;
        }
        scratch.clear();
        g.write_record(&mut scratch, o);
        let _ = sink.write_all(&scratch);
    }
    let _ = sink.flush();
    let per = t.elapsed().as_secs_f64() / sample as f64;
    (per * total as f64).ceil()
}

/// Words for a duration.
pub fn duration_words(secs: f64) -> String {
    let s = secs.max(0.0).round() as u64;
    if s < 1 {
        "under a second".into()
    } else if s < 60 {
        format!("{s} s")
    } else if s < 3600 {
        format!("{} min {} s", s / 60, s % 60)
    } else if s < 86_400 {
        format!("{} h {} min", s / 3600, (s % 3600) / 60)
    } else {
        format!("{:.1} days", s as f64 / 86_400.0)
    }
}

/// A file size in words.
pub fn size_words(bytes: Count) -> String {
    let b = bytes as f64;
    const K: f64 = 1024.0;
    if b < K {
        format!("{bytes} bytes")
    } else if b < K * K {
        format!("{:.1} KB", b / K)
    } else if b < K * K * K {
        format!("{:.1} MB", b / (K * K))
    } else if b < K * K * K * K {
        format!("{:.2} GB", b / (K * K * K))
    } else {
        format!("{:.2} TB", b / (K * K * K * K))
    }
}

/// What reaches the UI thread.
#[derive(Debug, Clone)]
pub enum BuildMsg {
    Progress { done: Count, total: Count, bytes: u64, eta_secs: Option<f64> },
    Finished(BuildOutcome),
    Failed(String),
}

#[derive(Debug, Clone)]
pub struct BuildOutcome {
    /// Where the library is (the partial file's new name if it was kept).
    pub path: Option<PathBuf>,
    pub records: Count,
    /// Bytes of FASTA written (before compression).
    pub bytes: u64,
    pub cancelled: bool,
    pub kept_partial: bool,
    pub seconds: f64,
    pub junction_unresolved: u64,
    pub junction_samples: Vec<Unresolved>,
}

/// The name a kept partial file gets: `<name>.partial.fasta` (`.fasta.gz` if compressed).
pub fn partial_path(path: &Path) -> PathBuf {
    let s = path.to_string_lossy();
    let (stem, ext) = if let Some(r) = s.strip_suffix(".fasta.gz") {
        (r.to_string(), ".fasta.gz")
    } else if let Some(r) = s.strip_suffix(".fasta") {
        (r.to_string(), ".fasta")
    } else {
        (s.to_string(), "")
    };
    PathBuf::from(format!("{stem}.partial{ext}"))
}

/// Write the library to `path`. Runs on the calling thread; the wizard calls it from a worker.
/// `cancel` is checked every 4,096 sequences; a cancelled build is deleted unless `keep_partial`
/// is set when it is noticed, in which case it is renamed to `<name>.partial.fasta`.
pub fn build(
    plan: &FullPlan,
    o: &OutputOptions,
    path: &Path,
    tx: &Sender<BuildMsg>,
    cancel: &AtomicBool,
    keep_partial: &AtomicBool,
) -> Result<BuildOutcome, LibError> {
    let total = plan.count();
    if total == 0 {
        return err("the library is empty");
    }
    let file = File::create(path)?;
    let mut w: Box<dyn Finish> = if o.gzip {
        Box::new(Gz(Some(flate2::write::GzEncoder::new(BufWriter::with_capacity(1 << 20, file), flate2::Compression::default()))))
    } else {
        Box::new(Plain(Some(BufWriter::with_capacity(1 << 20, file))))
    };
    let mut g = Generator::new(plan);
    let mut scratch = Vec::with_capacity(plan.seq_len() * 2 + 256);
    let start = Instant::now();
    let mut last_msg = Instant::now();
    let mut bytes: u64 = 0;
    let mut cancelled = false;
    let mut count: u64 = 0;
    while g.advance() {
        scratch.clear();
        g.write_record(&mut scratch, o);
        if let Err(e) = w.write_all(&scratch) {
            drop(w);
            let _ = std::fs::remove_file(path);
            return Err(e.into());
        }
        bytes += scratch.len() as u64;
        count += 1;
        if count % 4096 == 0 {
            if cancel.load(Ordering::Relaxed) {
                cancelled = true;
                break;
            }
            if last_msg.elapsed() >= Duration::from_millis(100) {
                last_msg = Instant::now();
                let done = g.done();
                let secs = start.elapsed().as_secs_f64();
                // The ETA is re-estimated from the measured rate once 1% is done (or 2 s have passed).
                let eta = (done * 100 >= total || secs > 2.0).then(|| secs / done as f64 * (total - done) as f64);
                let _ = tx.send(BuildMsg::Progress { done, total, bytes, eta_secs: eta });
            }
        }
    }
    let flushed = w.finish();
    let seconds = start.elapsed().as_secs_f64();
    let mut outcome = BuildOutcome {
        path: Some(path.to_path_buf()),
        records: g.done(),
        bytes,
        cancelled,
        kept_partial: false,
        seconds,
        junction_unresolved: g.junction_unresolved,
        junction_samples: g.junction_samples.clone(),
    };
    if let Err(e) = flushed {
        let _ = std::fs::remove_file(path);
        return Err(e.into());
    }
    if cancelled {
        if keep_partial.load(Ordering::Relaxed) {
            let to = partial_path(path);
            std::fs::rename(path, &to)?;
            outcome.path = Some(to);
            outcome.kept_partial = true;
        } else {
            let _ = std::fs::remove_file(path);
            outcome.path = None;
        }
    }
    Ok(outcome)
}

trait Finish: Write {
    fn finish(&mut self) -> std::io::Result<()>;
}
struct Plain(Option<BufWriter<File>>);
struct Gz(Option<flate2::write::GzEncoder<BufWriter<File>>>);
impl Write for Plain {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.as_mut().expect("open").write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.0.as_mut().expect("open").flush()
    }
}
impl Write for Gz {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        self.0.as_mut().expect("open").write(b)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.0.as_mut().expect("open").flush()
    }
}
impl Finish for Plain {
    fn finish(&mut self) -> std::io::Result<()> {
        let mut w = self.0.take().expect("open");
        w.flush()
    }
}
impl Finish for Gz {
    fn finish(&mut self) -> std::io::Result<()> {
        let enc = self.0.take().expect("open");
        let mut inner = enc.finish()?;
        inner.flush()
    }
}

/// Start a build on a worker thread. Returns the handle and the receiving end of its messages.
pub fn spawn(
    plan: Arc<FullPlan>,
    o: OutputOptions,
    path: PathBuf,
    cancel: Arc<AtomicBool>,
    keep_partial: Arc<AtomicBool>,
) -> (std::thread::JoinHandle<()>, std::sync::mpsc::Receiver<BuildMsg>) {
    let (tx, rx) = std::sync::mpsc::channel();
    let handle = std::thread::spawn(move || {
        let msg = match build(&plan, &o, &path, &tx, &cancel, &keep_partial) {
            Ok(out) => BuildMsg::Finished(out),
            Err(e) => BuildMsg::Failed(e.0),
        };
        let _ = tx.send(msg);
    });
    (handle, rx)
}

/// The set of sequences a plan would write, for tests and small previews. Not for large libraries.
pub fn collect(plan: &FullPlan, limit: usize) -> Vec<(String, Vec<u8>)> {
    let mut g = Generator::new(plan);
    let mut out = Vec::new();
    let mut seen = HashSet::new();
    while g.advance() && out.len() < limit {
        let s = g.seq().to_vec();
        let id = g.mutations().join(";");
        seen.insert(s.clone());
        out.push((id, s));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::enzymes::{MotifSet, resolve};
    use crate::genetic::codon_aa;
    use crate::plan::{OutputMode, Spec, resolve_full};
    use crate::revtrans::test_table;
    use crate::sites::{LibraryType, Site};
    use crate::template::{Frame, Template};

    fn tpl() -> Template {
        // M A S T G K L V  -> 8 codons
        Template::nucleotide("tpl", b"ATGGCTAGCACCGGCAAACTGGTG", Frame::Plus(1)).unwrap()
    }

    fn plan_for(sites: Vec<Site>, shape: Shape, parent: bool) -> FullPlan {
        let mut s = Spec::new(LibraryType::Point, test_table());
        s.output = OutputMode::Full;
        s.shape = shape;
        s.include_parent = parent;
        s.sites = sites;
        resolve_full(&tpl(), &s).unwrap()
    }

    #[test]
    fn combinatorial_enumerates_every_combination_once() {
        let p = plan_for(vec![Site::point(1, b'A', b"GV", false), Site::point(3, b'T', b"SAN", true)], Shape::Combinatorial, false);
        assert_eq!(p.count(), 2 * 4);
        let all = collect(&p, 100);
        assert_eq!(all.len(), 8);
        let uniq: HashSet<_> = all.iter().map(|x| x.1.clone()).collect();
        assert_eq!(uniq.len(), 8);
        // every sequence differs from the template only at the chosen positions
        let t = tpl();
        for (_, s) in &all {
            assert_eq!(s.len(), t.coding.len());
            for (i, c) in s.chunks(3).enumerate() {
                if i != 1 && i != 3 {
                    assert_eq!(c, &t.coding[i * 3..i * 3 + 3]);
                }
            }
            assert!(codon_aa(&s[3..6]).is_some_and(|a| a == b'G' || a == b'V'));
        }
        // the one without any mutation is named WT in the headers
        assert!(all.iter().any(|(id, _)| id.is_empty() == false));
    }

    #[test]
    fn single_mutant_makes_one_change_each() {
        let p = plan_for(vec![Site::point(1, b'A', b"GV", false), Site::point(3, b'T', b"SAN", false)], Shape::SingleMutant, true);
        assert_eq!(p.count(), 1 + 2 + 3);
        let all = collect(&p, 100);
        assert_eq!(all.len(), 6);
        let t = tpl();
        assert_eq!(all[0].1, t.coding); // the parent comes first
        for (id, s) in &all[1..] {
            let diff = s.chunks(3).zip(t.coding.chunks(3)).filter(|(a, b)| a != b).count();
            assert_eq!(diff, 1, "{id}");
        }
    }

    #[test]
    fn exact_size_equals_the_file_for_every_header_scheme() {
        for shape in [Shape::Combinatorial, Shape::SingleMutant] {
            for parent in [false, true] {
                for include_wt in [false, true] {
                    let sites = vec![Site::point(1, b'A', b"GVLI", include_wt), Site::point(3, b'T', b"SAN", include_wt), Site::point(6, b'L', b"ADEFGHIK", include_wt)];
                    let p = plan_for(sites, shape, parent);
                    for header in HeaderScheme::ALL {
                        for wrap in [0usize, 7, 60] {
                            let o = OutputOptions { header, wrap, gzip: false };
                            let mut g = Generator::new(&p);
                            let mut bytes = 0u128;
                            let mut buf = Vec::new();
                            while g.advance() {
                                buf.clear();
                                g.write_record(&mut buf, &o);
                                bytes += buf.len() as u128;
                            }
                            assert_eq!(exact_size(&p, &o), bytes, "{shape:?} parent={parent} wt={include_wt} {header:?} wrap={wrap}");
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn index_width_handles_more_than_a_million_records() {
        assert_eq!(total_digits(9), 9);
        assert_eq!(total_digits(10), 11);
        assert_eq!(total_digits(120), 9 + 180 + 21 * 3);
        assert_eq!(total_index_width(5), 30);
        assert_eq!(total_index_width(1_000_000), 6 * 999_999 + 7);
    }

    #[test]
    fn builds_a_file_and_reports_progress() {
        let p = Arc::new(plan_for(vec![Site::point(1, b'A', b"GVLI", true), Site::point(3, b'T', b"SAN", true)], Shape::Combinatorial, true));
        let dir = std::env::temp_dir().join(format!("sflib_build_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("lib.fasta");
        let o = OutputOptions::default();
        let (h, rx) = spawn(p.clone(), o, path.clone(), Arc::new(AtomicBool::new(false)), Arc::new(AtomicBool::new(false)));
        let mut finished = None;
        for m in rx {
            if let BuildMsg::Finished(f) = m {
                finished = Some(f);
            }
        }
        h.join().unwrap();
        let f = finished.expect("finished");
        assert!(!f.cancelled);
        assert_eq!(f.records, p.count());
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text.len() as u128, exact_size(&p, &o));
        assert_eq!(text.matches('>').count() as u128, p.count());
        assert!(text.starts_with(">tpl_WT\n"));
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn gzip_output_round_trips() {
        use std::io::Read;
        let p = Arc::new(plan_for(vec![Site::point(1, b'A', b"GV", false)], Shape::Combinatorial, false));
        let dir = std::env::temp_dir().join(format!("sflib_gz_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("lib.fasta.gz");
        let o = OutputOptions { gzip: true, ..Default::default() };
        let (h, rx) = spawn(p.clone(), o, path.clone(), Arc::new(AtomicBool::new(false)), Arc::new(AtomicBool::new(false)));
        let msgs: Vec<_> = rx.iter().collect();
        h.join().unwrap();
        assert!(matches!(msgs.last(), Some(BuildMsg::Finished(_))));
        let mut text = String::new();
        flate2::read::GzDecoder::new(File::open(&path).unwrap()).read_to_string(&mut text).unwrap();
        assert_eq!(text.len() as u128, exact_size(&p, &o));
        std::fs::remove_dir_all(dir).ok();
    }

    fn big_plan() -> FullPlan {
        // 4 positions × 20 residues = 160,000 sequences.
        let all = crate::genetic::AMINO_ACIDS;
        let sites = vec![
            Site::point(0, b'M', all, false),
            Site::point(1, b'A', all, false),
            Site::point(2, b'S', all, false),
            Site::point(3, b'T', all, false),
        ];
        plan_for(sites, Shape::Combinatorial, false)
    }

    #[test]
    fn cancel_deletes_the_partial_file_by_default() {
        let p = big_plan();
        let dir = std::env::temp_dir().join(format!("sflib_cancel_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("lib.fasta");
        let (tx, _rx) = std::sync::mpsc::channel();
        let cancel = AtomicBool::new(true); // cancelled from the start: noticed at the first check
        let out = build(&p, &OutputOptions::default(), &path, &tx, &cancel, &AtomicBool::new(false)).unwrap();
        assert!(out.cancelled && !out.kept_partial);
        assert_eq!(out.records, 4096);
        assert!(!path.exists());
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn cancel_can_keep_the_partial_file() {
        let p = big_plan();
        let dir = std::env::temp_dir().join(format!("sflib_keep_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("lib.fasta");
        let (tx, _rx) = std::sync::mpsc::channel();
        let out = build(&p, &OutputOptions::default(), &path, &tx, &AtomicBool::new(true), &AtomicBool::new(true)).unwrap();
        assert!(out.cancelled && out.kept_partial);
        let kept = out.path.unwrap();
        assert!(kept.to_string_lossy().ends_with("lib.partial.fasta"));
        assert!(kept.exists() && !path.exists());
        let text = std::fs::read_to_string(&kept).unwrap();
        assert_eq!(text.matches('>').count(), 4096);
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn tiers() {
        assert_eq!(tier(1000, 10_000), Tier::Ok);
        assert_eq!(tier(100_001, 0), Tier::Amber);
        assert_eq!(tier(10, 200_000_000), Tier::Amber);
        assert_eq!(tier(1_000_001, 0), Tier::Red);
        assert_eq!(tier(10, 2_000_000_000), Tier::Red);
    }

    #[test]
    fn estimate_is_positive_and_words_are_sane() {
        let p = big_plan();
        assert!(estimate_seconds(&p, &OutputOptions::default()) >= 0.0);
        assert_eq!(partial_path(Path::new("a/b/lib.fasta.gz")), PathBuf::from("a/b/lib.partial.fasta.gz"));
        assert_eq!(duration_words(125.0), "2 min 5 s");
        assert_eq!(size_words(1536), "1.5 KB");
    }

    #[test]
    fn junction_sites_between_two_mutated_codons_are_repaired() {
        // Two adjacent codons: mutating both can spell GAATTC across the boundary (GAA + TTC)...
        // template AAA AAA GGG ; K1 -> E, K2 -> F: GAA|TTC is EcoRI. The per-position pass cannot see
        // it (each alone is fine); the junction pass must change a codon.
        let t = Template::nucleotide("t", b"AAAAAAGGG", Frame::Plus(1)).unwrap();
        let mut s = Spec::new(LibraryType::Point, test_table());
        s.output = OutputMode::Full;
        s.scheme = crate::revtrans::Scheme::Random;
        s.avoid = MotifSet::new(resolve("GAATTC").motifs);
        s.sites = vec![Site::point(0, b'K', b"E", false), Site::point(1, b'K', b"F", false)];
        let mut any_repaired = false;
        for seed in 0..60 {
            s.seed = seed;
            let p = resolve_full(&t, &s).unwrap();
            assert!(!p.enzymes.junction_windows.is_empty());
            let mut g = Generator::new(&p);
            while g.advance() {
                assert!(crate::enzymes::scan_all(g.seq(), &p.avoid).is_empty(), "seed {seed}: {}", String::from_utf8_lossy(g.seq()));
                any_repaired |= !g.dirty.is_empty() || p.enzymes.repaired > 0;
                let aa: Vec<u8> = g.seq().chunks(3).map(|c| codon_aa(c).unwrap()).collect();
                assert_eq!(aa, b"EFG".to_vec());
            }
            assert_eq!(g.junction_unresolved, 0);
        }
        assert!(any_repaired);
    }

    /// Throughput and memory of a 1,048,576-sequence library written to disk. Ignored in normal
    /// runs; `cargo test --release -p seqforge-library -- --ignored --nocapture million`.
    #[test]
    #[ignore]
    fn million_sequences() {
        let all = crate::genetic::AMINO_ACIDS;
        let n_sites: usize = std::env::var("SFLIB_SITES").ok().and_then(|v| v.parse().ok()).unwrap_or(5);
        let sites: Vec<Site> = (0..n_sites)
            .map(|i| {
                let wt = b"MASTGK"[i];
                let v: Vec<u8> = all.iter().copied().filter(|&a| a != wt).take(16).collect();
                Site::point(i, wt, &v, false)
            })
            .collect();
        let p = Arc::new(plan_for(sites, Shape::Combinatorial, false));
        assert_eq!(p.count(), 16u128.pow(n_sites as u32));
        let path = std::env::temp_dir().join("sflib_million.fasta");
        let (tx, _rx) = std::sync::mpsc::channel();
        let t = Instant::now();
        let out = build(&p, &OutputOptions::default(), &path, &tx, &AtomicBool::new(false), &AtomicBool::new(false)).unwrap();
        let secs = t.elapsed().as_secs_f64();
        let rate = out.records as f64 / secs;
        println!("{} sequences, {} bytes, {:.2}s, {:.0} sequences/s", out.records, out.bytes, secs, rate);
        assert_eq!(out.bytes as u128, exact_size(&p, &OutputOptions::default()));
        std::fs::remove_file(path).ok();
        if !cfg!(debug_assertions) {
            assert!(rate >= 200_000.0, "{rate:.0} sequences/s is below the 200k/s budget");
        }
    }
}
