//! **BLAST** a sequence at NCBI's public servers: the `blast` verb and Tools → BLAST….
//!
//! The sequence is sent over the internet to NCBI, which may log it: nothing confidential or
//! proprietary should be searched. For that reason a search is refused unless the caller says it
//! is public (`--public-ok`; the dialog's tick box).
//!
//! The calls are NCBI's BLAST URL API: a `CMD=Put` request returns a request ID (RID) and an
//! estimated wait (RTOE); the search is then polled (`CMD=Get&FORMAT_OBJECT=SearchInfo`) until it
//! is `READY`, and its hits are fetched as `JSON2_S`. NCBI asks for no polling of one search more
//! often than once a minute and no more than one submission every ten seconds, so a search takes
//! as long as the queue and a little more. [`run`] does all three steps; it can be cancelled.

use std::io::Read;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::{Duration, Instant};

use seqforge_core::{BlastHitInfo, DispatchError, Molecule, ViewId, ViewerResponse};
use serde_json::Value;

use crate::workspace::Workspace;

/// NCBI's BLAST endpoint.
pub const BASE: &str = "https://blast.ncbi.nlm.nih.gov/Blast.cgi";

/// The longest query sent (NCBI's web BLAST takes far less than this per request).
const MAX_QUERY: usize = 1_000_000;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The databases worth offering, as `(name, what it is)`: protein ones, then nucleotide ones.
pub const PROTEIN_DATABASES: &[(&str, &str)] = &[
    ("nr", "All non-redundant protein sequences"),
    ("refseq_protein", "RefSeq proteins"),
    ("swissprot", "Swiss-Prot (curated UniProt)"),
    ("pdb", "Protein Data Bank"),
    ("pataa", "Patent proteins"),
    ("refseq_select_prot", "RefSeq Select proteins"),
    ("landmark", "Landmark (model organisms)"),
];

/// See [`PROTEIN_DATABASES`].
pub const NUCLEOTIDE_DATABASES: &[(&str, &str)] = &[
    ("core_nt", "Core nucleotide (nt, trimmed)"),
    ("nt", "All nucleotide sequences (nt)"),
    ("refseq_rna", "RefSeq RNA"),
    ("refseq_select_rna", "RefSeq Select RNA"),
    ("refseq_representative_genomes", "RefSeq representative genomes"),
    ("patnt", "Patent nucleotides"),
    ("pdbnt", "PDB nucleotides"),
];

/// Organisms a search is often limited to, as `(label, name)`.
pub const COMMON_ORGANISMS: &[(&str, &str)] = &[
    ("Human", "Homo sapiens"),
    ("Mouse", "Mus musculus"),
    ("Rat", "Rattus norvegicus"),
    ("Cynomolgus monkey", "Macaca fascicularis"),
    ("Rhesus monkey", "Macaca mulatta"),
    ("Rabbit", "Oryctolagus cuniculus"),
    ("Chinese hamster", "Cricetulus griseus"),
    ("Dog", "Canis lupus familiaris"),
    ("Chicken", "Gallus gallus"),
    ("Zebrafish", "Danio rerio"),
    ("E. coli", "Escherichia coli"),
    ("Yeast", "Saccharomyces cerevisiae"),
];

/// The four programs: what each takes as a query and searches.
pub const PROGRAMS: &[&str] = &["blastp", "blastn", "blastx", "tblastn"];

/// Whether `program` takes a protein query.
pub fn query_is_protein(program: &str) -> bool {
    matches!(program, "blastp" | "tblastn")
}

/// Whether `program` searches a protein database.
pub fn database_is_protein(program: &str) -> bool {
    matches!(program, "blastp" | "blastx")
}

/// The program a query of this molecule uses unless told otherwise.
pub fn default_program(molecule: Molecule) -> &'static str {
    if molecule.is_protein() { "blastp" } else { "blastn" }
}

/// The database a program searches unless told otherwise.
pub fn default_database(program: &str) -> &'static str {
    if database_is_protein(program) { "nr" } else { "core_nt" }
}

/// The Entrez query that limits a search to an organism: a name (`Homo sapiens`), a taxon id
/// (`9606`, `txid9606`), or a free Entrez query when it already has brackets. `None` for blank.
pub fn organism_query(organism: &str) -> Option<String> {
    let o = organism.trim().trim_matches('"').trim();
    if o.is_empty() {
        return None;
    }
    let digits = o.strip_prefix("txid").or_else(|| o.strip_prefix("TXID")).unwrap_or(o);
    if !digits.is_empty() && digits.chars().all(|c| c.is_ascii_digit()) {
        return Some(format!("txid{digits}[ORGN]"));
    }
    if o.contains('[') {
        return Some(o.to_string());
    }
    Some(format!("\"{o}\"[Organism]"))
}

/// What a search asks.
#[derive(Debug, Clone, PartialEq)]
pub struct Params {
    pub program: String,
    pub database: String,
    /// An Entrez query (see [`organism_query`]).
    pub entrez_query: Option<String>,
    pub evalue: f64,
    pub max_hits: usize,
}

impl Params {
    /// The parameters for a query of `molecule`, with defaults for what is not given, checked
    /// against each other (a protein query needs a protein program, a protein program a protein
    /// database …).
    pub fn new(
        molecule: Molecule,
        program: Option<&str>,
        database: Option<&str>,
        organism: Option<&str>,
        evalue: Option<f64>,
        max_hits: Option<usize>,
    ) -> Result<Self, DispatchError> {
        let program = program.map_or_else(|| default_program(molecule).to_string(), |p| p.trim().to_ascii_lowercase());
        if !PROGRAMS.contains(&program.as_str()) {
            return Err(invalid(format!("unknown program {program:?}: use blastp, blastn, blastx or tblastn")));
        }
        if query_is_protein(&program) != molecule.is_protein() {
            return Err(invalid(format!(
                "{program} searches with a {} sequence; this document is {}{}",
                if query_is_protein(&program) { "protein" } else { "DNA" },
                if molecule.is_protein() { "a protein" } else { "DNA" },
                if molecule.is_protein() { " (use blastp or tblastn)" } else { " (use blastn or blastx)" },
            )));
        }
        let database = database.map(str::trim).filter(|d| !d.is_empty()).map_or_else(|| default_database(&program).to_string(), str::to_string);
        // A database we know to be of the other kind is a mistake; one we do not know is passed on.
        let known = |list: &[(&str, &str)]| list.iter().any(|(n, _)| n.eq_ignore_ascii_case(&database));
        if database_is_protein(&program) && known(NUCLEOTIDE_DATABASES) {
            return Err(invalid(format!("{program} searches a protein database; {database} is a nucleotide one")));
        }
        if !database_is_protein(&program) && known(PROTEIN_DATABASES) {
            return Err(invalid(format!("{program} searches a nucleotide database; {database} is a protein one")));
        }
        let evalue = evalue.unwrap_or(10.0);
        if !(evalue > 0.0 && evalue.is_finite()) {
            return Err(invalid("the E-value must be above 0"));
        }
        let max_hits = max_hits.unwrap_or(50);
        if !(1..=5000).contains(&max_hits) {
            return Err(invalid("the most hits must be 1 to 5000"));
        }
        Ok(Self { program, database, entrez_query: organism.and_then(organism_query), evalue, max_hits })
    }
}

/// How long to wait between the steps of a search.
#[derive(Debug, Clone)]
pub struct Pace {
    /// The first status check comes after NCBI's estimate, kept between these.
    pub first_min: Duration,
    pub first_max: Duration,
    /// Then one check this often (NCBI asks for no more than one a minute).
    pub every: Duration,
    /// Give up after this long altogether.
    pub give_up: Duration,
}

impl Default for Pace {
    fn default() -> Self {
        Self {
            first_min: Duration::from_secs(5),
            first_max: Duration::from_secs(60),
            every: Duration::from_secs(60),
            give_up: Duration::from_secs(20 * 60),
        }
    }
}

/// What a running search reports: what it is doing, and its request ID once NCBI has given one.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Progress {
    pub message: String,
    pub rid: Option<String>,
}

/// What a finished search gives.
#[derive(Debug, Clone, PartialEq)]
pub struct Outcome {
    pub rid: String,
    pub query_len: usize,
    pub hits: Vec<BlastHitInfo>,
}

fn agent() -> ureq::Agent {
    ureq::AgentBuilder::new().timeout(Duration::from_secs(60)).build()
}

fn body(resp: Result<ureq::Response, ureq::Error>) -> Result<String, DispatchError> {
    match resp {
        Ok(r) => {
            let mut text = String::new();
            r.into_reader().take(256_000_000).read_to_string(&mut text).map_err(|e| invalid(format!("NCBI's answer could not be read: {e}")))?;
            Ok(text)
        }
        Err(ureq::Error::Status(429, _)) => Err(invalid("NCBI asked us to slow down (too many BLAST requests); wait a minute and try again")),
        Err(ureq::Error::Status(code, _)) => Err(invalid(format!("NCBI answered with an error ({code})"))),
        Err(e) => Err(invalid(format!("could not reach NCBI: {e}"))),
    }
}

/// The value after `key =` / `key=` on some line of an NCBI info block.
fn field<'a>(text: &'a str, key: &str) -> Option<&'a str> {
    text.lines().find_map(|l| {
        let l = l.trim();
        let rest = l.strip_prefix(key)?.trim_start();
        Some(rest.strip_prefix('=')?.trim())
    })
}

/// Start a search: its request ID and NCBI's estimate of the wait.
pub fn submit(base: &str, p: &Params, query: &[u8]) -> Result<(String, Duration), DispatchError> {
    let query = String::from_utf8_lossy(query).into_owned();
    let (evalue, hits) = (p.evalue.to_string(), p.max_hits.to_string());
    let mut form = vec![
        ("CMD", "Put"),
        ("PROGRAM", p.program.as_str()),
        ("DATABASE", p.database.as_str()),
        ("QUERY", query.as_str()),
        ("EXPECT", evalue.as_str()),
        ("HITLIST_SIZE", hits.as_str()),
        ("TOOL", "SeqForge"),
    ];
    if let Some(q) = &p.entrez_query {
        form.push(("ENTREZ_QUERY", q.as_str()));
    }
    let text = body(agent().post(base).set("Accept-Encoding", "identity").set("User-Agent", "SeqForge").send_form(&form))?;
    let rid = field(&text, "RID").filter(|r| !r.is_empty()).ok_or_else(|| {
        // NCBI explains a refusal in an `Error` / `Message` block of the page.
        let why = text.lines().map(str::trim).find(|l| l.contains("Error") || l.contains("Message")).unwrap_or("no request ID came back");
        invalid(format!("NCBI did not accept the search: {why}"))
    })?;
    let rtoe = field(&text, "RTOE").and_then(|s| s.parse::<u64>().ok()).unwrap_or(15);
    Ok((rid.to_string(), Duration::from_secs(rtoe)))
}

/// Where a search is.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Status {
    Waiting,
    Ready { hits: bool },
    Failed,
    Unknown,
}

/// Ask how a search is doing.
pub fn status(base: &str, rid: &str) -> Result<Status, DispatchError> {
    let text = body(agent().get(base).query("CMD", "Get").query("FORMAT_OBJECT", "SearchInfo").query("RID", rid).set("Accept-Encoding", "identity").set("User-Agent", "SeqForge").call())?;
    Ok(match field(&text, "Status") {
        Some("WAITING") => Status::Waiting,
        Some("READY") => Status::Ready { hits: field(&text, "ThereAreHits").is_some_and(|h| h.eq_ignore_ascii_case("yes")) },
        Some("FAILED") => Status::Failed,
        _ => Status::Unknown,
    })
}

/// The hits of a finished search, and the length of the query NCBI saw.
pub fn results(base: &str, rid: &str) -> Result<(usize, Vec<BlastHitInfo>), DispatchError> {
    let text = body(agent().get(base).query("CMD", "Get").query("FORMAT_TYPE", "JSON2_S").query("RID", rid).set("Accept-Encoding", "identity").set("User-Agent", "SeqForge").call())?;
    parse_results(&text)
}

/// Read NCBI's `JSON2_S` answer.
pub fn parse_results(text: &str) -> Result<(usize, Vec<BlastHitInfo>), DispatchError> {
    let json: Value = serde_json::from_str(text.trim())
        .map_err(|_| invalid(format!("NCBI's results were not understood: {}", text.chars().take(200).collect::<String>())))?;
    let out = json.get("BlastOutput2").unwrap_or(&json);
    let out = out.get(0).unwrap_or(out);
    let search = out
        .pointer("/report/results/search")
        .ok_or_else(|| invalid("NCBI's results had no search in them"))?;
    let query_len = search.get("query_len").and_then(Value::as_u64).unwrap_or(0) as usize;
    let num = |v: &Value, k: &str| v.get(k).and_then(Value::as_u64).unwrap_or(0) as usize;
    let mut hits = Vec::new();
    for h in search.get("hits").and_then(Value::as_array).into_iter().flatten() {
        let Some(d) = h.pointer("/description/0") else { continue };
        let Some(hsp) = h.pointer("/hsps/0") else { continue };
        let text = |k: &str| d.get(k).and_then(Value::as_str).unwrap_or_default();
        // The accession, or the one inside `ref|NP_005219.2|`.
        let accession = match text("accession") {
            "" => text("id").split('|').filter(|p| !p.is_empty()).nth(1).unwrap_or_default().to_string(),
            a => a.to_string(),
        };
        let align_len = num(hsp, "align_len");
        let identity = if align_len == 0 { 0.0 } else { 100.0 * num(hsp, "identity") as f64 / align_len as f64 };
        hits.push(BlastHitInfo {
            accession,
            title: text("title").to_string(),
            organism: text("sciname").to_string(),
            length: num(h, "len"),
            bit_score: hsp.get("bit_score").and_then(Value::as_f64).unwrap_or(0.0),
            evalue: hsp.get("evalue").and_then(Value::as_f64).unwrap_or(f64::NAN),
            identity,
            query_from: num(hsp, "query_from"),
            query_to: num(hsp, "query_to"),
            hit_from: num(hsp, "hit_from"),
            hit_to: num(hsp, "hit_to"),
            align_len,
        });
    }
    Ok((query_len, hits))
}

/// Sleep for `d` in short slices, stopping early (with an error) when `cancel` is set.
fn nap(d: Duration, cancel: &AtomicBool) -> Result<(), DispatchError> {
    let until = Instant::now() + d;
    while Instant::now() < until {
        if cancel.load(Ordering::Relaxed) {
            return Err(invalid("the search was cancelled"));
        }
        std::thread::sleep(Duration::from_millis(50).min(until.saturating_duration_since(Instant::now())));
    }
    if cancel.load(Ordering::Relaxed) {
        return Err(invalid("the search was cancelled"));
    }
    Ok(())
}

/// Run a search to the end: submit, wait, poll, fetch. `progress` is told what is happening
/// (for the dialog); setting `cancel` stops the wait (the search itself carries on at NCBI).
pub fn run(
    base: &str,
    p: &Params,
    query: &[u8],
    pace: &Pace,
    cancel: &AtomicBool,
    progress: &mut dyn FnMut(Progress),
) -> Result<Outcome, DispatchError> {
    let started = Instant::now();
    progress(Progress { message: "Sending the search to NCBI\u{2026}".into(), rid: None });
    let (rid, rtoe) = submit(base, p, query)?;
    let mut wait = rtoe.clamp(pace.first_min, pace.first_max);
    loop {
        progress(Progress {
            message: format!("Waiting for NCBI to run the search ({}s so far)\u{2026}", started.elapsed().as_secs()),
            rid: Some(rid.clone()),
        });
        nap(wait, cancel)?;
        if started.elapsed() > pace.give_up {
            return Err(invalid(format!("NCBI is still working on search {rid}; look it up on the BLAST site with that ID")));
        }
        match status(base, &rid)? {
            Status::Waiting => wait = pace.every,
            Status::Ready { hits: false } => return Ok(Outcome { rid, query_len: query.len(), hits: Vec::new() }),
            Status::Ready { hits: true } => {
                progress(Progress { message: "Reading the hits\u{2026}".into(), rid: Some(rid.clone()) });
                let (len, hits) = results(base, &rid)?;
                return Ok(Outcome { rid, query_len: if len > 0 { len } else { query.len() }, hits });
            }
            Status::Failed => return Err(invalid(format!("NCBI's BLAST search {rid} failed"))),
            Status::Unknown => return Err(invalid(format!("NCBI does not know search {rid} (it may have expired)"))),
        }
    }
}

// ── The verb ────────────────────────────────────────────────────────────────

/// A search ready to run: what to ask and what to ask it with.
#[derive(Debug, Clone)]
pub struct Prepared {
    pub params: Params,
    pub query: Vec<u8>,
}

/// The options of a `blast` request, as the verb gives them.
#[derive(Debug, Clone, Default)]
pub struct Args {
    pub program: Option<String>,
    pub database: Option<String>,
    pub organism: Option<String>,
    pub evalue: Option<f64>,
    pub max_hits: Option<usize>,
    pub start: Option<usize>,
    pub end: Option<usize>,
    pub public_ok: bool,
}

/// The query and parameters of a search of view `vid` (all of it, or `start..end`). Refused
/// unless the caller has said the sequence may go to NCBI.
pub fn prepare(ws: &Workspace, vid: ViewId, a: &Args) -> Result<Prepared, DispatchError> {
    let (text, molecule) = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws.buffers.get(view.buffer_id).ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        (buf.text.clone(), buf.molecule)
    };
    prepare_text(&text, molecule, a)
}

/// [`prepare`] for a sequence already in hand (the dialog keeps a copy of the document's).
pub fn prepare_text(text: &[u8], molecule: Molecule, a: &Args) -> Result<Prepared, DispatchError> {
    if !a.public_ok {
        return Err(invalid(
            "BLAST sends the sequence to NCBI's public servers, where it may be logged. \
             Do not search confidential or proprietary sequences. Pass --public-ok to confirm this one is public",
        ));
    }
    let (s, e) = (a.start.unwrap_or(0), a.end.unwrap_or(text.len()));
    if s >= e || e > text.len() {
        return Err(invalid(format!("range {s}..{e} is not inside a sequence of {} (end exclusive)", text.len())));
    }
    let query: Vec<u8> = text[s..e].iter().map(u8::to_ascii_uppercase).collect();
    if query.len() > MAX_QUERY {
        return Err(invalid(format!("the query is {} long; BLAST at NCBI takes up to {MAX_QUERY}", query.len())));
    }
    let params = Params::new(molecule, a.program.as_deref(), a.database.as_deref(), a.organism.as_deref(), a.evalue, a.max_hits)?;
    Ok(Prepared { params, query })
}

/// The table `--out` writes: one hit per line.
pub fn tsv(hits: &[BlastHitInfo]) -> String {
    let mut out = String::from("accession\ttitle\torganism\tlength\tbit_score\tevalue\tidentity\tquery_from\tquery_to\thit_from\thit_to\n");
    for h in hits {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{:.1}\t{:e}\t{:.1}\t{}\t{}\t{}\t{}\n",
            h.accession, h.title, h.organism, h.length, h.bit_score, h.evalue, h.identity, h.query_from, h.query_to, h.hit_from, h.hit_to
        ));
    }
    out
}

/// `blast`: search NCBI and wait for the hits.
pub fn blast(ws: &Workspace, vid: ViewId, a: &Args, out: Option<&Path>) -> Result<ViewerResponse, DispatchError> {
    let prepared = prepare(ws, vid, a)?;
    let never = AtomicBool::new(false);
    let outcome = run(BASE, &prepared.params, &prepared.query, &Pace::default(), &never, &mut |_| {})?;
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&outcome.hits)).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::Blast {
        rid: outcome.rid,
        program: prepared.params.program,
        database: prepared.params.database,
        query_len: outcome.query_len,
        hits: outcome.hits,
        written: out.map(|p| p.display().to_string()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::Topology;
    use std::io::Write;
    use std::net::TcpListener;
    use std::sync::Arc;
    use std::sync::atomic::AtomicUsize;

    const RESULTS: &str = r#"{"BlastOutput2":[{"report":{"program":"blastp","results":{"search":{"query_len":12,
        "hits":[{"num":1,"description":[{"id":"ref|NP_005219.2|","accession":"NP_005219","title":"EGFR isoform a","taxid":9606,"sciname":"Homo sapiens"}],
                 "len":1210,"hsps":[{"num":1,"bit_score":55.5,"evalue":1.5e-9,"identity":11,"align_len":12,"query_from":1,"query_to":12,"hit_from":100,"hit_to":111}]},
                {"num":2,"description":[{"id":"gb|AAA1.1|","title":"other","sciname":"Mus musculus"}],
                 "len":50,"hsps":[{"bit_score":30.0,"evalue":0.5,"identity":6,"align_len":12,"query_from":1,"query_to":12,"hit_from":3,"hit_to":14}]}]}}}}]}"#;

    /// A local stand-in for BLAST: a search that is waiting once, then ready (or ready with no hits).
    fn serve(polls: Arc<AtomicUsize>, hits: bool) -> String {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let Ok(mut s) = stream else { break };
                let mut raw = Vec::new();
                let mut buf = [0u8; 2048];
                // Headers, then as much body as Content-Length promises.
                loop {
                    match s.read(&mut buf) {
                        Ok(0) | Err(_) => break,
                        Ok(n) => raw.extend_from_slice(&buf[..n]),
                    }
                    let text = String::from_utf8_lossy(&raw).to_string();
                    if let Some((head, rest)) = text.split_once("\r\n\r\n") {
                        let want = head
                            .lines()
                            .find_map(|l| l.to_ascii_lowercase().strip_prefix("content-length:").and_then(|v| v.trim().parse::<usize>().ok()))
                            .unwrap_or(0);
                        if rest.len() >= want {
                            break;
                        }
                    }
                }
                let req = String::from_utf8_lossy(&raw).to_string();
                let first = req.lines().next().unwrap_or_default().to_string();
                let body = if first.starts_with("POST") {
                    assert!(req.contains("CMD=Put") && req.contains("PROGRAM=blastp") && req.contains("DATABASE=swissprot"), "{req}");
                    assert!(req.contains("ENTREZ_QUERY=%22Homo+sapiens%22%5BOrganism%5D") || req.contains("ENTREZ_QUERY=%22Homo%20sapiens%22%5BOrganism%5D"), "{req}");
                    "<html>QBlastInfoBegin\n    RID = ABC123\n    RTOE = 1\nQBlastInfoEnd</html>".to_string()
                } else if first.contains("FORMAT_OBJECT=SearchInfo") {
                    let n = polls.fetch_add(1, Ordering::SeqCst);
                    if n == 0 {
                        "QBlastInfoBegin\n\tStatus=WAITING\nQBlastInfoEnd".to_string()
                    } else {
                        format!("QBlastInfoBegin\n\tStatus=READY\n\tThereAreHits={}\nQBlastInfoEnd", if hits { "yes" } else { "no" })
                    }
                } else {
                    RESULTS.to_string()
                };
                let _ = write!(s, "HTTP/1.1 200 OK\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}", body.len());
            }
        });
        format!("http://127.0.0.1:{port}/Blast.cgi")
    }

    fn fast() -> Pace {
        Pace {
            first_min: Duration::from_millis(5),
            first_max: Duration::from_millis(20),
            every: Duration::from_millis(20),
            give_up: Duration::from_secs(10),
        }
    }

    fn params() -> Params {
        Params::new(Molecule::Protein, None, Some("swissprot"), Some("Homo sapiens"), None, None).unwrap()
    }

    #[test]
    fn a_search_is_submitted_polled_and_read() {
        let polls = Arc::new(AtomicUsize::new(0));
        let base = serve(polls.clone(), true);
        let mut said = Vec::new();
        let out = run(&base, &params(), b"MKVLAAGIVGLL", &fast(), &AtomicBool::new(false), &mut |m| said.push(m.message)).unwrap();
        assert_eq!(out.rid, "ABC123");
        assert_eq!(polls.load(Ordering::SeqCst), 2, "waiting once, then ready");
        assert_eq!(out.query_len, 12);
        assert_eq!(out.hits.len(), 2);
        let h = &out.hits[0];
        assert_eq!((h.accession.as_str(), h.organism.as_str(), h.length), ("NP_005219", "Homo sapiens", 1210));
        assert!((h.identity - 91.666).abs() < 0.01 && h.evalue == 1.5e-9 && h.bit_score == 55.5);
        assert_eq!((h.query_from, h.query_to, h.hit_from, h.hit_to), (1, 12, 100, 111));
        // An accession is taken from the id when the description has none.
        assert_eq!(out.hits[1].accession, "AAA1.1");
        assert!(said.first().unwrap().contains("Sending") && said.iter().any(|m| m.contains("Waiting")));
    }

    #[test]
    fn a_search_with_no_hits_is_an_empty_list() {
        let base = serve(Arc::new(AtomicUsize::new(0)), false);
        let out = run(&base, &params(), b"MKVLAAGIVGLL", &fast(), &AtomicBool::new(false), &mut |_| {}).unwrap();
        assert!(out.hits.is_empty());
    }

    #[test]
    fn a_cancelled_search_stops_waiting() {
        let base = serve(Arc::new(AtomicUsize::new(0)), true);
        let cancel = AtomicBool::new(true);
        let e = run(&base, &params(), b"MKV", &fast(), &cancel, &mut |_| {}).unwrap_err().to_string();
        assert!(e.contains("cancelled"), "{e}");
    }

    #[test]
    fn the_organism_becomes_an_entrez_query() {
        assert_eq!(organism_query("Homo sapiens").as_deref(), Some("\"Homo sapiens\"[Organism]"));
        assert_eq!(organism_query(" \"Mus musculus\" ").as_deref(), Some("\"Mus musculus\"[Organism]"));
        assert_eq!(organism_query("txid9606").as_deref(), Some("txid9606[ORGN]"));
        assert_eq!(organism_query("10090").as_deref(), Some("txid10090[ORGN]"));
        assert_eq!(organism_query("Primates[Organism] NOT human[Organism]").as_deref(), Some("Primates[Organism] NOT human[Organism]"));
        assert_eq!(organism_query("  "), None);
    }

    #[test]
    fn programs_databases_and_molecules_must_agree() {
        // Defaults follow the molecule.
        let p = Params::new(Molecule::Protein, None, None, None, None, None).unwrap();
        assert_eq!((p.program.as_str(), p.database.as_str(), p.evalue, p.max_hits), ("blastp", "nr", 10.0, 50));
        let d = Params::new(Molecule::Dna, None, None, None, None, None).unwrap();
        assert_eq!((d.program.as_str(), d.database.as_str()), ("blastn", "core_nt"));
        assert_eq!(Params::new(Molecule::Dna, Some("blastx"), None, None, None, None).unwrap().database, "nr");
        assert_eq!(Params::new(Molecule::Protein, Some("TBLASTN"), None, None, None, None).unwrap().database, "core_nt");
        // A mismatch is explained.
        assert!(Params::new(Molecule::Dna, Some("blastp"), None, None, None, None).unwrap_err().to_string().contains("protein sequence"));
        assert!(Params::new(Molecule::Protein, Some("blastn"), None, None, None, None).is_err());
        assert!(Params::new(Molecule::Protein, Some("blastp"), Some("core_nt"), None, None, None).unwrap_err().to_string().contains("nucleotide"));
        assert!(Params::new(Molecule::Dna, Some("blastn"), Some("nr"), None, None, None).unwrap_err().to_string().contains("protein one"));
        assert!(Params::new(Molecule::Protein, Some("blastq"), None, None, None, None).is_err());
        // A database we have not heard of is passed on to NCBI.
        assert_eq!(Params::new(Molecule::Protein, None, Some("my_db"), None, None, None).unwrap().database, "my_db");
        assert!(Params::new(Molecule::Protein, None, None, None, Some(0.0), None).is_err());
        assert!(Params::new(Molecule::Protein, None, None, None, None, Some(0)).is_err());
    }

    #[test]
    fn the_verb_refuses_without_the_public_confirmation_and_checks_the_range() {
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as("p".into(), b"MKVLAAGIVG".to_vec(), Topology::Linear, Molecule::Protein);
        let e = prepare(&ws, vid, &Args::default()).unwrap_err().to_string();
        assert!(e.contains("public") && e.contains("--public-ok"), "{e}");
        let ok = Args { public_ok: true, ..Default::default() };
        let p = prepare(&ws, vid, &ok).unwrap();
        assert_eq!((p.params.program.as_str(), p.query.as_slice()), ("blastp", b"MKVLAAGIVG".as_slice()));
        let part = prepare(&ws, vid, &Args { start: Some(2), end: Some(5), ..ok.clone() }).unwrap();
        assert_eq!(part.query, b"VLA");
        assert!(prepare(&ws, vid, &Args { start: Some(5), end: Some(5), ..ok.clone() }).is_err());
        assert!(prepare(&ws, vid, &Args { end: Some(99), ..ok }).is_err());
    }

    #[test]
    fn the_table_has_a_line_per_hit() {
        let (_, hits) = parse_results(RESULTS).unwrap();
        let t = tsv(&hits);
        assert!(t.starts_with("accession\ttitle") && t.lines().count() == 3);
        assert!(t.contains("NP_005219\tEGFR isoform a\tHomo sapiens\t1210\t55.5"));
        assert!(parse_results("<html>not json</html>").is_err());
    }
}
