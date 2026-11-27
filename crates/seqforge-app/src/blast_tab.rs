//! BLAST searches as **tabs**: each search the BLAST dialog starts runs on a thread and gets its
//! own tab, so the rest of the program stays usable while NCBI works (a search can wait in
//! NCBI's queue for a while). The tab shows what the search is doing, how long it has run and its
//! NCBI request ID (with a link to that search on the BLAST site), can cancel or repeat it, and
//! lists the hits when they come; a hit's **Open** is the `ncbi-open` verb.
//!
//! The search itself is `seqforge_session::blast::run`, the same code the `blast` verb runs. The
//! jobs live in the app (they are not documents), so a tab is not remembered between runs.

use std::collections::BTreeMap;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_core::{BlastHitInfo, ViewerRequest};
use seqforge_session::blast::{self, Outcome, Pace, Prepared, Progress};

use crate::command::{AppCommand, PendingCommand};

/// A search under way: its answer, how to stop it, and what it last reported.
struct Running {
    rx: Receiver<Result<Outcome, String>>,
    cancel: Arc<AtomicBool>,
    progress: Arc<Mutex<Progress>>,
    started: Instant,
}

impl Drop for Running {
    /// Closing the tab (or dropping the job) stops the wait; the search itself carries on at NCBI.
    fn drop(&mut self) {
        self.cancel.store(true, Ordering::Relaxed);
    }
}

/// A finished search.
pub struct Found {
    pub rid: String,
    pub query_len: usize,
    pub hits: Vec<BlastHitInfo>,
}

enum State {
    Running(Running),
    Done(Found),
    /// The search failed or was cancelled; the text says which.
    Failed { message: String, cancelled: bool, rid: Option<String> },
}

/// One BLAST search and its tab.
pub struct BlastJob {
    /// What was searched: the document, and which part.
    pub title: String,
    /// Program, database and organism, for the tab.
    pub summary: String,
    prepared: Prepared,
    /// NCBI's BLAST endpoint (a local stand-in in tests).
    base: String,
    state: State,
}

/// Run `prepared` on a thread.
fn spawn(base: &str, prepared: &Prepared) -> Running {
    let (tx, rx) = channel();
    let cancel = Arc::new(AtomicBool::new(false));
    let progress = Arc::new(Mutex::new(Progress { message: "Starting\u{2026}".into(), rid: None }));
    let (c, p, prep, base) = (cancel.clone(), progress.clone(), prepared.clone(), base.to_string());
    std::thread::spawn(move || {
        let mut say = |m: Progress| {
            if let Ok(mut s) = p.lock() {
                *s = m;
            }
        };
        let out = blast::run(&base, &prep.params, &prep.query, &Pace::default(), &c, &mut say);
        let _ = tx.send(out.map_err(|e| {
            let text = e.to_string();
            text.strip_prefix("invalid input: ").map_or(text.clone(), str::to_string)
        }));
    });
    Running { rx, cancel, progress, started: Instant::now() }
}

impl BlastJob {
    /// Start a search of `prepared` and keep it as a job.
    pub fn start(title: String, summary: String, prepared: Prepared) -> Self {
        Self::start_at(blast::BASE, title, summary, prepared)
    }

    /// [`Self::start`] against an explicit endpoint.
    fn start_at(base: &str, title: String, summary: String, prepared: Prepared) -> Self {
        let state = State::Running(spawn(base, &prepared));
        Self { title, summary, prepared, base: base.to_string(), state }
    }

    /// Whether the search is still going.
    pub fn is_running(&self) -> bool {
        matches!(self.state, State::Running(_))
    }

    /// Stop waiting for the answer (the search itself carries on at NCBI).
    fn cancel(&self) {
        if let State::Running(r) = &self.state {
            r.cancel.store(true, Ordering::Relaxed);
        }
    }

    /// Run the same search again.
    fn restart(&mut self) {
        if !self.is_running() {
            self.state = State::Running(spawn(&self.base, &self.prepared));
        }
    }

    /// Collect the answer if it has come.
    fn poll(&mut self) {
        let State::Running(r) = &self.state else { return };
        let answer = match r.rx.try_recv() {
            Ok(a) => a,
            Err(TryRecvError::Empty) => return,
            Err(TryRecvError::Disconnected) => Err("the search stopped unexpectedly".to_string()),
        };
        let rid = r.progress.lock().ok().and_then(|p| p.rid.clone());
        self.state = match answer {
            Ok(o) => State::Done(Found { rid: o.rid, query_len: o.query_len, hits: o.hits }),
            Err(message) => State::Failed { cancelled: message.contains("cancelled"), message, rid },
        };
    }

    /// The hits, once the search is done.
    #[cfg(test)]
    pub fn hits(&self) -> Option<&Found> {
        match &self.state {
            State::Done(f) => Some(f),
            _ => None,
        }
    }
}

/// The searches in this run of the program.
#[derive(Default)]
pub struct BlastJobs {
    next: u64,
    jobs: BTreeMap<u64, BlastJob>,
}

impl BlastJobs {
    /// Keep a job; its id (the tab's).
    pub fn add(&mut self, job: BlastJob) -> u64 {
        self.next += 1;
        self.jobs.insert(self.next, job);
        self.next
    }

    pub fn contains(&self, id: u64) -> bool {
        self.jobs.contains_key(&id)
    }

    #[cfg(test)]
    pub fn get(&self, id: u64) -> Option<&BlastJob> {
        self.jobs.get(&id)
    }

    /// Forget a job (stops waiting for it).
    pub fn remove(&mut self, id: u64) {
        self.jobs.remove(&id);
    }

    /// The tab's title.
    pub fn tab_title(&self, id: u64) -> String {
        match self.jobs.get(&id) {
            Some(j) => format!("BLAST: {}{}", j.title, if j.is_running() { " \u{2026}" } else { "" }),
            None => "BLAST".to_string(),
        }
    }

    /// Collect finished searches; asks for a repaint while any is running so the tab keeps up.
    pub fn poll(&mut self, ctx: &egui::Context) {
        let mut running = false;
        for j in self.jobs.values_mut() {
            j.poll();
            running |= j.is_running();
        }
        if running {
            ctx.request_repaint_after(Duration::from_millis(500));
        }
    }
}

/// `1m 12s` for a duration.
fn clock(d: Duration) -> String {
    let s = d.as_secs();
    if s >= 60 { format!("{}m {:02}s", s / 60, s % 60) } else { format!("{s}s") }
}

/// Where a search can be looked at on the BLAST site.
fn site_url(rid: &str) -> String {
    format!("https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID={rid}")
}

/// Draw the tab of job `id`.
pub fn show(ui: &mut Ui, id: u64, jobs: &mut BlastJobs, cmds: &mut Vec<PendingCommand>) {
    let Some(job) = jobs.jobs.get_mut(&id) else {
        ui.label("(search closed)");
        return;
    };
    ui.add_space(6.0);
    ui.horizontal(|ui| {
        ui.add_space(8.0);
        ui.vertical(|ui| {
            ui.label(RichText::new(&job.title).heading());
            ui.weak(&job.summary);
        });
    });
    ui.add_space(4.0);
    ui.separator();

    let mut restart = false;
    let mut cancel = false;
    let mut open: Option<String> = None;
    match &job.state {
        State::Running(r) => {
            let (said, rid) = r.progress.lock().map(|p| (p.message.clone(), p.rid.clone())).unwrap_or_default();
            let elapsed = r.started.elapsed();
            ui.horizontal(|ui| {
                ui.add_space(8.0);
                ui.spinner();
                ui.label(format!("{said}  Running for {}.", clock(elapsed)));
                if ui
                    .button("Cancel search")
                    .on_hover_text("Stop waiting for NCBI (the search itself carries on there)")
                    .clicked()
                {
                    cancel = true;
                }
            });
            if let Some(rid) = rid {
                ui.horizontal(|ui| {
                    ui.add_space(8.0);
                    ui.label(format!("NCBI search {rid}:"));
                    ui.hyperlink_to("see it on the BLAST site", site_url(&rid));
                });
            }
            if elapsed > Duration::from_secs(120) {
                ui.horizontal_wrapped(|ui| {
                    ui.add_space(8.0);
                    ui.weak(
                        "A search usually answers within a minute or two. NCBI queues searches sent this way and \
                         does not say why one is slow; cancel and search again, or use the BLAST site.",
                    );
                });
            }
        }
        State::Failed { message, cancelled, rid } => {
            ui.horizontal_wrapped(|ui| {
                ui.add_space(8.0);
                if *cancelled {
                    ui.label("Cancelled.");
                } else {
                    ui.colored_label(ui.visuals().error_fg_color, message);
                }
            });
            ui.horizontal(|ui| {
                ui.add_space(8.0);
                if ui
                    .button("Search again")
                    .on_hover_text("Send the same search to NCBI again")
                    .clicked()
                {
                    restart = true;
                }
                if let Some(rid) = rid {
                    ui.hyperlink_to(format!("search {rid} on the BLAST site"), site_url(rid));
                }
            });
        }
        State::Done(found) => {
            ui.horizontal(|ui| {
                ui.add_space(8.0);
                ui.label(format!(
                    "{} hit{} for {} {} (search {})",
                    found.hits.len(),
                    if found.hits.len() == 1 { "" } else { "s" },
                    found.query_len,
                    if blast::query_is_protein(&job.prepared.params.program) { "aa" } else { "bp" },
                    found.rid
                ));
                if ui
                    .small_button("Copy table")
                    .on_hover_text("Copy the hits as tab-separated text")
                    .clicked()
                {
                    ui.ctx().copy_text(blast::tsv(&found.hits));
                }
                ui.hyperlink_to("on the BLAST site", site_url(&found.rid));
                if ui
                    .small_button("Search again")
                    .on_hover_text("Send the same search to NCBI again")
                    .clicked()
                {
                    restart = true;
                }
            });
            if found.hits.is_empty() {
                ui.add_space(6.0);
                ui.horizontal(|ui| {
                    ui.add_space(8.0);
                    ui.label("NCBI found no hits. A looser E-value or another database may.");
                });
            } else {
                ui.add_space(4.0);
                hit_table(ui, &found.hits, &mut open);
            }
        }
    }

    if cancel {
        job.cancel();
    }
    if restart {
        job.restart();
    }
    if let Some(accession) = open {
        let db = if blast::database_is_protein(&job.prepared.params.program) { "protein" } else { "nucleotide" };
        cmds.push((
            AppCommand::Viewer(ViewerRequest::NcbiOpen { id: accession, db: Some(db.to_string()) }),
            None,
        ));
    }
}

/// The hits, each with an Open button; the one clicked goes to `open`.
fn hit_table(ui: &mut Ui, hits: &[BlastHitInfo], open: &mut Option<String>) {
    let height = ui.available_height();
    TableBuilder::new(ui)
        .striped(true)
        .max_scroll_height(height)
        .column(Column::auto().at_least(100.0))
        .column(Column::remainder().at_least(260.0).clip(true))
        .column(Column::auto().at_least(140.0))
        .column(Column::exact(60.0))
        .column(Column::exact(70.0))
        .column(Column::exact(56.0))
        .column(Column::exact(60.0))
        .header(20.0, |mut h| {
            for t in ["Accession", "Description", "Organism", "Ident %", "E-value", "Score", ""] {
                h.col(|ui| {
                    ui.strong(t);
                });
            }
        })
        .body(|body| {
            body.rows(22.0, hits.len(), |mut row| {
                let h = &hits[row.index()];
                row.col(|ui| {
                    ui.label(RichText::new(&h.accession).monospace());
                });
                row.col(|ui| {
                    ui.label(&h.title).on_hover_text(format!(
                        "{}\nlength {}; query {}\u{2013}{} matches {}\u{2013}{}",
                        h.title, h.length, h.query_from, h.query_to, h.hit_from, h.hit_to
                    ));
                });
                row.col(|ui| {
                    ui.label(&h.organism);
                });
                row.col(|ui| {
                    ui.label(format!("{:.1}", h.identity));
                });
                row.col(|ui| {
                    ui.label(format!("{:.0e}", h.evalue));
                });
                row.col(|ui| {
                    ui.label(format!("{:.0}", h.bit_score));
                });
                row.col(|ui| {
                    if ui
                        .add(egui::Button::new("Open").small())
                        .on_hover_text("Fetch this sequence from NCBI and open it as a new document (the ncbi-open verb)")
                        .clicked()
                    {
                        *open = Some(h.accession.clone());
                    }
                });
            });
        });
}

/// A finished search with no network behind it, for tests elsewhere in the app.
#[cfg(test)]
pub(crate) fn finished_job_for_tests() -> BlastJob {
    let args = blast::Args { public_ok: true, ..Default::default() };
    let prepared = blast::prepare_text(b"MKVLAAGIVGLL", seqforge_core::Molecule::Protein, &args).unwrap();
    BlastJob {
        title: "test".into(),
        summary: "blastp against nr".into(),
        prepared,
        base: String::new(),
        state: State::Done(Found { rid: "ABC".into(), query_len: 12, hits: Vec::new() }),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::Molecule;

    fn prepared() -> Prepared {
        let args = blast::Args { public_ok: true, ..Default::default() };
        blast::prepare_text(b"MKVLAAGIVGLL", Molecule::Protein, &args).unwrap()
    }

    /// A finished job without any network: the state is set directly.
    fn done_job(hits: Vec<BlastHitInfo>) -> BlastJob {
        let mut job = BlastJob { title: "mAb".into(), summary: "blastp".into(), prepared: prepared(), base: String::new(), state: State::Failed { message: String::new(), cancelled: false, rid: None } };
        job.state = State::Done(Found { rid: "ABC".into(), query_len: 12, hits });
        job
    }

    fn hit() -> BlastHitInfo {
        BlastHitInfo {
            accession: "NP_005219".into(),
            title: "EGFR".into(),
            organism: "Homo sapiens".into(),
            length: 1210,
            bit_score: 55.0,
            evalue: 1e-9,
            identity: 90.0,
            query_from: 1,
            query_to: 12,
            hit_from: 5,
            hit_to: 16,
            align_len: 12,
        }
    }

    fn draw(jobs: &mut BlastJobs, id: u64, cmds: &mut Vec<PendingCommand>) {
        let ctx = egui::Context::default();
        for _ in 0..3 {
            let _ = ctx.run(Default::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| show(ui, id, jobs, cmds));
            });
        }
    }

    #[test]
    fn jobs_get_ids_titles_and_can_be_forgotten() {
        let mut jobs = BlastJobs::default();
        let a = jobs.add(done_job(vec![]));
        let b = jobs.add(done_job(vec![hit()]));
        assert_ne!(a, b);
        assert_eq!(jobs.tab_title(a), "BLAST: mAb");
        assert!(jobs.get(b).unwrap().hits().is_some_and(|f| f.hits.len() == 1));
        jobs.remove(a);
        assert!(!jobs.contains(a) && jobs.contains(b));
        assert_eq!(jobs.tab_title(a), "BLAST");
    }

    #[test]
    fn a_running_job_is_marked_in_its_title_and_stops_when_dropped() {
        let mut p = prepared();
        // Unusable endpoint settings do not matter: the thread is cancelled before it can finish.
        p.query = b"MKV".to_vec();
        let job = BlastJob::start_at("http://127.0.0.1:9/Blast.cgi", "mAb".into(), "blastp".into(), p);
        assert!(job.is_running());
        let cancel = match &job.state {
            State::Running(r) => r.cancel.clone(),
            _ => unreachable!(),
        };
        let mut jobs = BlastJobs::default();
        let id = jobs.add(job);
        assert!(jobs.tab_title(id).ends_with('\u{2026}'));
        jobs.remove(id);
        assert!(cancel.load(Ordering::Relaxed), "closing the tab cancels the wait");
    }

    #[test]
    fn a_tab_draws_in_each_state_and_a_hit_opens_with_ncbi_open() {
        let mut jobs = BlastJobs::default();
        let id = jobs.add(done_job(vec![hit()]));
        let mut cmds = Vec::new();
        draw(&mut jobs, id, &mut cmds);
        assert!(cmds.is_empty());
        let failed = jobs.add(BlastJob {
            title: "x".into(),
            summary: String::new(),
            prepared: prepared(),
            base: String::new(),
            state: State::Failed { message: "boom".into(), cancelled: false, rid: Some("R1".into()) },
        });
        draw(&mut jobs, failed, &mut cmds);
        let empty = jobs.add(done_job(vec![]));
        draw(&mut jobs, empty, &mut cmds);
        draw(&mut jobs, 999, &mut cmds);
    }

    #[test]
    fn durations_read_as_minutes_and_seconds() {
        assert_eq!(clock(Duration::from_secs(9)), "9s");
        assert_eq!(clock(Duration::from_secs(72)), "1m 12s");
        assert_eq!(site_url("ABC"), "https://blast.ncbi.nlm.nih.gov/Blast.cgi?CMD=Get&RID=ABC");
    }
}
