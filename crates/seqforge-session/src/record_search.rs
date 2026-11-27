//! Search UniProt, NCBI and Benchling by name instead of by ID: the `record-search` verb and
//! the search half of File → Open from UniProt / NCBI / Benchling….
//!
//! A search lists up to a few dozen matches (10 by default); each carries the ID that the
//! matching open verb takes (`uniprot-open`, `ncbi-open`, `benchling-open`), so opening a hit is
//! the ordinary fetch. All three are network calls and block: the GUI runs them on a thread.
//!
//! * **UniProt** — `GET /uniprotkb/search` with the text as the query (UniProt's own query syntax
//!   works too: `gene:EGFR AND reviewed:true`).
//! * **NCBI** — E-utilities `esearch` for the record numbers, then `esummary` for their titles,
//!   organisms and lengths, in the nucleotide database, the protein one, or both.
//! * **Benchling** — the sequence lists filtered by name (`nameIncludes`), DNA and amino-acid
//!   entities both; only entities with a registry ID are listed, since that is what opens them.
//!
//! UniProt and NCBI can be limited to a species, by common name (`human`, `mouse`, `rat`,
//! `cyno`, …) or NCBI taxon ID (`9606`, `txid10090`): see [`Organism::parse`]. The taxon includes
//! its descendants (strains, subspecies).

use std::io::Read;
use std::time::Duration;

use seqforge_core::{DispatchError, RecordMatchInfo};
use serde_json::Value;

use crate::ncbi::Db;
use crate::settings::BenchlingSettings;

/// How many matches are listed unless asked otherwise.
pub const DEFAULT_LIMIT: usize = 10;
/// The most that can be asked for.
pub const MAX_LIMIT: usize = 50;

/// The species people pick most: the label, the scientific name and the NCBI taxon ID.
pub const COMMON_SPECIES: &[(&str, &str, u32)] = &[
    ("Human", "Homo sapiens", 9606),
    ("Mouse", "Mus musculus", 10090),
    ("Rat", "Rattus norvegicus", 10116),
    ("Cynomolgus monkey", "Macaca fascicularis", 9541),
    ("Rhesus macaque", "Macaca mulatta", 9544),
    ("Rabbit", "Oryctolagus cuniculus", 9986),
    ("Dog", "Canis lupus familiaris", 9615),
    ("Pig", "Sus scrofa", 9823),
    ("Chinese hamster", "Cricetulus griseus", 10029),
    ("Chicken", "Gallus gallus", 9031),
    ("Zebrafish", "Danio rerio", 7955),
    ("E. coli", "Escherichia coli", 562),
    ("Yeast", "Saccharomyces cerevisiae", 4932),
];

/// Other names that mean one of [`COMMON_SPECIES`] (lower case), by taxon ID.
const ALIASES: &[(&str, u32)] = &[
    ("cyno", 9541),
    ("cynomolgus", 9541),
    ("cynomolgus macaque", 9541),
    ("crab-eating macaque", 9541),
    ("rhesus", 9544),
    ("rhesus monkey", 9544),
    ("hamster", 10029),
    ("cho", 10029),
    ("ecoli", 562),
    ("escherichia coli", 562),
    ("baker's yeast", 4932),
    ("homo sapiens", 9606),
    ("h. sapiens", 9606),
    ("m. musculus", 10090),
];

/// A species to limit a search to.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Organism {
    /// An NCBI taxon ID; the taxon's descendants count too.
    Taxon(u32),
    /// A name that is none of the common ones, matched as the sources match organism names.
    Name(String),
}

impl Organism {
    /// Read a species as typed: blank (or `any` / `all`) is no limit; a number, `txid9606` or
    /// `taxid:9606` is a taxon ID; a common name or scientific name from [`COMMON_SPECIES`] (or a
    /// short alias such as `cyno`) is its taxon; anything else is kept as a name.
    pub fn parse(text: &str) -> Result<Option<Self>, DispatchError> {
        let t = text.trim();
        let low = t.to_ascii_lowercase();
        if low.is_empty() || low == "any" || low == "all" {
            return Ok(None);
        }
        let digits = low
            .strip_prefix("txid")
            .or_else(|| low.strip_prefix("taxid:"))
            .or_else(|| low.strip_prefix("taxid"))
            .unwrap_or(&low)
            .trim();
        if !digits.is_empty() && digits.chars().all(|c| c.is_ascii_digit()) {
            return match digits.parse::<u32>() {
                Ok(id) if id > 0 => Ok(Some(Self::Taxon(id))),
                _ => Err(invalid(format!("{t:?} is not an NCBI taxon ID"))),
            };
        }
        if let Some((_, _, id)) = COMMON_SPECIES.iter().find(|(label, latin, _)| low == label.to_ascii_lowercase() || low == latin.to_ascii_lowercase()) {
            return Ok(Some(Self::Taxon(*id)));
        }
        if let Some((_, id)) = ALIASES.iter().find(|(a, _)| *a == low) {
            return Ok(Some(Self::Taxon(*id)));
        }
        let clean: String = t.chars().filter(|c| !matches!(c, '"' | '[' | ']' | '(' | ')') && !c.is_control()).collect();
        if clean.trim().is_empty() {
            return Err(invalid(format!("{t:?} is not a species")));
        }
        Ok(Some(Self::Name(clean.trim().to_string())))
    }

    /// The UniProt query clause for it.
    fn uniprot_clause(&self) -> String {
        match self {
            Self::Taxon(id) => format!("taxonomy_id:{id}"),
            Self::Name(n) => format!("organism_name:\"{n}\""),
        }
    }

    /// The Entrez clause for it.
    fn entrez_clause(&self) -> String {
        match self {
            Self::Taxon(id) => format!("txid{id}[Organism:exp]"),
            Self::Name(n) => format!("\"{n}\"[Organism]"),
        }
    }
}

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// Whether `text` reads as an ID that a source can open directly (an accession or registry ID)
/// rather than words to search for. The dialogs open an ID that way and search for anything else
/// (and for an ID that turns out not to exist). `source` is `uniprot`, `ncbi` or `benchling`.
pub fn looks_like_id(source: &str, text: &str) -> bool {
    let t = text.trim();
    if t.is_empty() || t.contains(char::is_whitespace) {
        return false;
    }
    match source.trim().to_ascii_lowercase().as_str() {
        "uniprot" => uniprot_id(t),
        "ncbi" => ncbi_accession(t),
        "benchling" => registry_id(t),
        _ => false,
    }
}

/// `P00533`, `Q9Y6K9-2`, `A0A024R161`, or an entry name `EGFR_HUMAN`.
fn uniprot_id(t: &str) -> bool {
    let up = t.to_ascii_uppercase();
    if let Some((name, species)) = up.split_once('_') {
        return !name.is_empty()
            && name.len() <= 10
            && (1..=5).contains(&species.len())
            && up.chars().all(|c| c.is_ascii_alphanumeric() || c == '_');
    }
    let core = up.split('-').next().unwrap_or_default();
    let b = core.as_bytes();
    let (l, d, a) = (u8::is_ascii_uppercase, u8::is_ascii_digit, u8::is_ascii_alphanumeric);
    // [OPQ][0-9][A-Z0-9]{3}[0-9]
    if b.len() == 6 && matches!(b[0], b'O' | b'P' | b'Q') && d(&b[1]) && b[2..5].iter().all(a) && d(&b[5]) {
        return true;
    }
    // [A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}
    if (b.len() == 6 || b.len() == 10) && l(&b[0]) && !matches!(b[0], b'O' | b'P' | b'Q') && d(&b[1]) {
        return b[2..].chunks(4).all(|c| c.len() == 4 && l(&c[0]) && c[1..3].iter().all(a) && d(&c[3]));
    }
    false
}

/// `NM_005228.5`, `NP_005219`, `U00096.3`, `AAB12345.1`: letters, digits, an optional version.
fn ncbi_accession(t: &str) -> bool {
    let body = t.split('.').next().unwrap_or_default();
    let version_ok = match t.split_once('.') {
        None => true,
        Some((_, v)) => !v.is_empty() && v.chars().all(|c| c.is_ascii_digit()),
    };
    // A RefSeq prefix: two letters and an underscore.
    let rest = match body.split_once('_') {
        Some((p, r)) if p.len() == 2 && p.chars().all(|c| c.is_ascii_alphabetic()) => r,
        Some(_) => return false,
        None => body,
    };
    let letters = rest.chars().take_while(char::is_ascii_alphabetic).count();
    let digits = &rest[letters..];
    let refseq = body.len() != rest.len();
    version_ok
        && letters <= 6
        && (refseq || letters >= 1)
        && (5..=10).contains(&digits.len())
        && digits.chars().all(|c| c.is_ascii_digit())
}

/// `PL001`, `NT012`, `AA005`: a short letter prefix and a number.
fn registry_id(t: &str) -> bool {
    let letters = t.chars().take_while(char::is_ascii_alphabetic).count();
    let digits = &t[letters..];
    (1..=6).contains(&letters) && digits.len() >= 2 && digits.chars().all(|c| c.is_ascii_digit())
}

/// Search `source` (`uniprot`, `ncbi` or `benchling`) for `query` and list the best matches.
/// `organism` and `db` apply to the sources that have them (an organism given to Benchling is an
/// error, so it is not silently ignored). Blocking.
pub fn search(
    source: &str,
    query: &str,
    organism: Option<&str>,
    db: Option<&str>,
    limit: Option<usize>,
    benchling: &BenchlingSettings,
) -> Result<Vec<RecordMatchInfo>, DispatchError> {
    let limit = limit.unwrap_or(DEFAULT_LIMIT).clamp(1, MAX_LIMIT);
    let organism = organism.map(Organism::parse).transpose()?.flatten();
    match source.trim().to_ascii_lowercase().as_str() {
        "uniprot" => search_uniprot(crate::uniprot::BASE, query, organism.as_ref(), limit),
        "ncbi" => {
            let db = match db {
                None => Db::Auto,
                Some(d) => Db::parse(d).ok_or_else(|| invalid(format!("unknown database {d:?}: use auto, nucleotide or protein")))?,
            };
            search_ncbi(crate::ncbi::BASE, query, organism.as_ref(), db, limit, Duration::from_millis(350))
        }
        "benchling" => {
            if organism.is_some() {
                return Err(invalid("Benchling sequences are searched by name; there is no species to limit to"));
            }
            search_benchling(&crate::benchling::api_base(&benchling.tenant)?, &benchling.api_key, query, limit)
        }
        other => Err(invalid(format!("unknown source {other:?}: use uniprot, ncbi or benchling"))),
    }
}

/// The query text, checked: not empty and not absurdly long.
fn checked(query: &str) -> Result<&str, DispatchError> {
    let q = query.trim();
    if q.is_empty() {
        return Err(invalid("give something to search for: a name, a gene, a description"));
    }
    if q.chars().count() > 300 {
        return Err(invalid("that search is too long (300 characters at most)"));
    }
    Ok(q)
}

/// Alternate between two lists (`a` first) until `limit` are taken, so a source with two kinds
/// of sequence shows both near the top.
fn interleave(a: Vec<RecordMatchInfo>, b: Vec<RecordMatchInfo>, limit: usize) -> Vec<RecordMatchInfo> {
    let (mut a, mut b) = (a.into_iter(), b.into_iter());
    let mut out = Vec::new();
    while out.len() < limit {
        let (x, y) = (a.next(), b.next());
        if x.is_none() && y.is_none() {
            break;
        }
        out.extend(x);
        if out.len() < limit {
            out.extend(y);
        }
    }
    out
}

// ── UniProt ──────────────────────────────────────────────────────────────

/// [`search`] of UniProt against an explicit API root.
pub fn search_uniprot(base: &str, query: &str, organism: Option<&Organism>, limit: usize) -> Result<Vec<RecordMatchInfo>, DispatchError> {
    let q = checked(query)?;
    let full = match organism {
        Some(o) => format!("({q}) AND {}", o.uniprot_clause()),
        None => q.to_string(),
    };
    let agent = ureq::AgentBuilder::new().timeout(Duration::from_secs(30)).build();
    let size = limit.to_string();
    let text = crate::uniprot::get(
        &agent,
        &format!("{base}/search"),
        &[
            ("query", &full),
            ("format", "json"),
            ("size", &size),
            ("fields", "accession,id,protein_name,gene_primary,organism_name,length,reviewed"),
        ],
    )?
    // A 400 is UniProt not understanding the query.
    .ok_or_else(|| invalid("UniProt could not understand that search"))?;
    let json: Value = serde_json::from_str(&text).map_err(|e| invalid(format!("UniProt's answer was not understood: {e}")))?;
    Ok(json.get("results").and_then(Value::as_array).into_iter().flatten().filter_map(uniprot_hit).take(limit).collect())
}

fn uniprot_hit(e: &Value) -> Option<RecordMatchInfo> {
    let text = |p: &str| e.pointer(p).and_then(Value::as_str).unwrap_or_default().to_string();
    let id = text("/primaryAccession");
    if id.is_empty() {
        return None;
    }
    let protein = ["/proteinDescription/recommendedName/fullName/value", "/proteinDescription/submissionNames/0/fullName/value", "/proteinDescription/alternativeNames/0/fullName/value"]
        .iter()
        .map(|p| text(p))
        .find(|s| !s.is_empty())
        .unwrap_or_default();
    let gene = text("/genes/0/geneName/value");
    let mut description = protein;
    if !gene.is_empty() {
        description = if description.is_empty() { gene } else { format!("{description} ({gene})") };
    }
    if e.get("entryType").and_then(Value::as_str).is_some_and(|t| t.contains("reviewed (Swiss-Prot)")) {
        description.push_str(" \u{b7} Swiss-Prot");
    }
    let scientific = text("/organism/scientificName");
    let organism = match text("/organism/commonName").as_str() {
        "" => scientific,
        common => format!("{scientific} ({common})"),
    };
    Some(RecordMatchInfo {
        name: match text("/uniProtkbId") {
            n if n.is_empty() => id.clone(),
            n => n,
        },
        id,
        description,
        organism,
        length: e.pointer("/sequence/length").and_then(Value::as_u64).map(|n| n as usize),
        molecule: "protein".into(),
    })
}

// ── NCBI ─────────────────────────────────────────────────────────────────

/// [`search`] of NCBI against an explicit E-utilities root; `pause` is left between requests
/// (NCBI allows about three a second without an API key).
pub fn search_ncbi(base: &str, query: &str, organism: Option<&Organism>, db: Db, limit: usize, pause: Duration) -> Result<Vec<RecordMatchInfo>, DispatchError> {
    let q = checked(query)?;
    let term = match organism {
        Some(o) => format!("({q}) AND {}", o.entrez_clause()),
        None => q.to_string(),
    };
    let agent = ureq::AgentBuilder::new().timeout(Duration::from_secs(30)).build();
    let mut asked = false;
    let mut one = |database: &str, molecule: &str| -> Result<Vec<RecordMatchInfo>, DispatchError> {
        if std::mem::replace(&mut asked, true) {
            std::thread::sleep(pause);
        }
        let ids = ncbi_get(&agent, &format!("{base}/esearch.fcgi"), &[("db", database), ("term", &term), ("retmax", &limit.to_string()), ("retmode", "json")])?;
        let ids: Vec<String> = ids
            .pointer("/esearchresult/idlist")
            .and_then(Value::as_array)
            .into_iter()
            .flatten()
            .filter_map(|v| v.as_str().map(str::to_string))
            .collect();
        if ids.is_empty() {
            // NCBI says why a query it cannot parse found nothing.
            return Ok(Vec::new());
        }
        std::thread::sleep(pause);
        let summary = ncbi_get(&agent, &format!("{base}/esummary.fcgi"), &[("db", database), ("id", &ids.join(",")), ("retmode", "json")])?;
        Ok(ids.iter().filter_map(|id| ncbi_hit(summary.pointer(&format!("/result/{id}"))?, molecule)).collect())
    };
    match db {
        Db::Nucleotide => one("nuccore", "nucleotide"),
        Db::Protein => one("protein", "protein"),
        Db::Auto => {
            let nuc = one("nuccore", "nucleotide")?;
            let prot = one("protein", "protein")?;
            Ok(interleave(nuc, prot, limit))
        }
    }
}

/// One GET of an E-utilities endpoint, answered as JSON.
fn ncbi_get(agent: &ureq::Agent, url: &str, query: &[(&str, &str)]) -> Result<Value, DispatchError> {
    let mut req = agent.get(url).set("Accept-Encoding", "identity").set("User-Agent", "SeqForge").query("tool", "SeqForge");
    for (k, v) in query {
        req = req.query(k, v);
    }
    match req.call() {
        Ok(r) => {
            let mut text = String::new();
            r.into_reader().take(32_000_000).read_to_string(&mut text).map_err(|e| invalid(format!("NCBI's answer could not be read: {e}")))?;
            serde_json::from_str(&text).map_err(|e| invalid(format!("NCBI's answer was not understood: {e}")))
        }
        Err(ureq::Error::Status(429, _)) => Err(invalid("NCBI asked us to slow down (too many requests); wait a few seconds and try again")),
        Err(ureq::Error::Status(code, _)) => Err(invalid(format!("NCBI answered with an error ({code})"))),
        Err(e) => Err(invalid(format!("could not reach NCBI: {e}"))),
    }
}

fn ncbi_hit(item: &Value, molecule: &str) -> Option<RecordMatchInfo> {
    let text = |k: &str| item.get(k).and_then(Value::as_str).unwrap_or_default().trim().to_string();
    let id = match text("accessionversion") {
        a if a.is_empty() => text("caption"),
        a => a,
    };
    if id.is_empty() {
        return None;
    }
    // `slen` is a number in some answers and a string in others.
    let length = item.get("slen").and_then(|v| v.as_u64().or_else(|| v.as_str()?.parse().ok())).map(|n| n as usize);
    Some(RecordMatchInfo { id, name: String::new(), description: tidy_title(&text("title")), organism: text("organism"), length, molecule: molecule.into() })
}

/// A protein record's title as a name: SwissProt-derived ones arrive as
/// `RecName: Full=Sorting nexin-1; Short=SNX1; AltName: Full=…`, of which the first name is enough.
fn tidy_title(title: &str) -> String {
    match title.strip_prefix("RecName: Full=") {
        Some(rest) => rest.split(';').next().unwrap_or(rest).trim().to_string(),
        None => title.to_string(),
    }
}

// ── Benchling ────────────────────────────────────────────────────────────

/// [`search`] of Benchling against an explicit API root: registered DNA and amino-acid sequences
/// whose names include `query`.
pub fn search_benchling(base: &str, api_key: &str, query: &str, limit: usize) -> Result<Vec<RecordMatchInfo>, DispatchError> {
    let q = checked(query)?;
    if api_key.trim().is_empty() {
        return Err(invalid("set your Benchling API key first (Settings → Benchling, or `config-set benchling.api_key`)"));
    }
    let auth = crate::benchling::auth_header(api_key);
    let agent = ureq::AgentBuilder::new().timeout(Duration::from_secs(20)).build();
    let mut lists = Vec::new();
    // Unregistered sequences are left out below, so ask for more than will be shown.
    let page = (limit * 4).clamp(20, 100).to_string();
    for (path, key, molecule) in [("dna-sequences", "dnaSequences", "nucleotide"), ("aa-sequences", "aaSequences", "protein")] {
        let json = crate::benchling::get_json(&agent, &format!("{base}/{path}"), &[("nameIncludes", q), ("pageSize", &page)], &auth)?;
        lists.push(json.get(key).and_then(Value::as_array).into_iter().flatten().filter_map(|i| benchling_hit(i, molecule)).take(limit).collect::<Vec<_>>());
    }
    let prot = lists.pop().unwrap_or_default();
    let nuc = lists.pop().unwrap_or_default();
    Ok(interleave(nuc, prot, limit))
}

fn benchling_hit(item: &Value, molecule: &str) -> Option<RecordMatchInfo> {
    let text = |p: &str| item.pointer(p).and_then(Value::as_str).unwrap_or_default().trim().to_string();
    let id = text("/entityRegistryId");
    if id.is_empty() {
        return None;
    }
    let length = item
        .get("length")
        .and_then(Value::as_u64)
        .or_else(|| item.get(if molecule == "protein" { "aminoAcids" } else { "bases" }).and_then(Value::as_str).map(|s| s.len() as u64))
        .map(|n| n as usize);
    let mut description = text("/schema/name");
    if molecule == "nucleotide" {
        let shape = if item.get("isCircular").and_then(Value::as_bool).unwrap_or(false) { "circular" } else { "linear" };
        description = if description.is_empty() { shape.to_string() } else { format!("{description}, {shape}") };
    }
    Some(RecordMatchInfo { name: text("/name"), id, description, organism: String::new(), length, molecule: molecule.into() })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;
    use std::net::TcpListener;
    use std::sync::{Arc, Mutex};

    /// A local stand-in for all three sources; returns its address and the request lines it saw.
    fn serve() -> (String, Arc<Mutex<Vec<String>>>) {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
        let log = Arc::new(Mutex::new(Vec::new()));
        let seen = log.clone();
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let Ok(mut s) = stream else { break };
                let mut raw = Vec::new();
                let mut buf = [0u8; 1024];
                while !raw.windows(4).any(|w| w == b"\r\n\r\n") {
                    match s.read(&mut buf) {
                        Ok(0) | Err(_) => break,
                        Ok(n) => raw.extend_from_slice(&buf[..n]),
                    }
                }
                let req = String::from_utf8_lossy(&raw).to_string();
                let path = req.lines().next().unwrap_or_default().split_whitespace().nth(1).unwrap_or_default().to_string();
                seen.lock().unwrap().push(path.clone());
                let (code, body) = if path.starts_with("/uniprotkb/search") && path.contains("BADQUERY") {
                    (400, "{}".to_string())
                } else if path.starts_with("/uniprotkb/search") {
                    (200, UNIPROT.to_string())
                } else if path.starts_with("/esearch.fcgi") && path.contains("db=nuccore") {
                    (200, r#"{"esearchresult":{"idlist":["111","222"]}}"#.to_string())
                } else if path.starts_with("/esearch.fcgi") && path.contains("db=protein") {
                    (200, r#"{"esearchresult":{"idlist":["333"]}}"#.to_string())
                } else if path.starts_with("/esummary.fcgi") && path.contains("db=nuccore") {
                    (200, NUC_SUMMARY.to_string())
                } else if path.starts_with("/esummary.fcgi") && path.contains("db=protein") {
                    (200, PROT_SUMMARY.to_string())
                } else if path.starts_with("/dna-sequences") {
                    (200, DNA.to_string())
                } else if path.starts_with("/aa-sequences") {
                    (200, AA.to_string())
                } else {
                    (404, "{}".to_string())
                };
                let _ = write!(s, "HTTP/1.1 {code} X\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}", body.len());
            }
        });
        (format!("http://127.0.0.1:{port}"), log)
    }

    const UNIPROT: &str = r#"{"results":[
        {"entryType":"UniProtKB reviewed (Swiss-Prot)","primaryAccession":"P00533","uniProtkbId":"EGFR_HUMAN",
         "organism":{"scientificName":"Homo sapiens","commonName":"Human"},
         "proteinDescription":{"recommendedName":{"fullName":{"value":"Epidermal growth factor receptor"}}},
         "genes":[{"geneName":{"value":"EGFR"}}],"sequence":{"length":1210}},
        {"entryType":"UniProtKB unreviewed (TrEMBL)","primaryAccession":"A0A0001","uniProtkbId":"A0A0001_MOUSE",
         "organism":{"scientificName":"Mus musculus"},
         "proteinDescription":{"submissionNames":[{"fullName":{"value":"Egfr protein"}}]},"sequence":{"length":99}},
        {"primaryAccession":""}]}"#;
    const NUC_SUMMARY: &str = r#"{"result":{"uids":["111","222"],
        "111":{"accessionversion":"NM_005228.5","title":"Homo sapiens EGFR, transcript variant 1, mRNA","organism":"Homo sapiens","slen":9905},
        "222":{"accessionversion":"U00096.3","title":"Escherichia coli K-12","organism":"Escherichia coli","slen":"4641652"}}}"#;
    const PROT_SUMMARY: &str = r#"{"result":{"uids":["333"],
        "333":{"accessionversion":"NP_005219.2","title":"EGFR isoform a precursor","organism":"Homo sapiens","slen":1210}}}"#;
    const DNA: &str = r#"{"dnaSequences":[
        {"id":"seq_1","name":"pEGFR-1","entityRegistryId":"PL001","isCircular":true,"length":6000,"schema":{"name":"Plasmid"}},
        {"id":"seq_2","name":"pEGFR-draft","entityRegistryId":null,"isCircular":true,"length":10},
        {"id":"seq_3","name":"EGFR frag","entityRegistryId":"NT012","isCircular":false,"bases":"ACGTACGT"}]}"#;
    const AA: &str = r#"{"aaSequences":[{"id":"prtn_1","name":"EGFR ecd","entityRegistryId":"AA005","aminoAcids":"MKVLA"}]}"#;

    #[test]
    fn species_read_by_name_taxon_id_or_alias() {
        let taxon = |s: &str| Organism::parse(s).unwrap();
        assert_eq!(taxon("human"), Some(Organism::Taxon(9606)));
        assert_eq!(taxon(" Mouse "), Some(Organism::Taxon(10090)));
        assert_eq!(taxon("Macaca fascicularis"), Some(Organism::Taxon(9541)));
        assert_eq!(taxon("cyno"), Some(Organism::Taxon(9541)));
        assert_eq!(taxon("9606"), Some(Organism::Taxon(9606)));
        assert_eq!(taxon("txid10116"), Some(Organism::Taxon(10116)));
        assert_eq!(taxon("taxid:7955"), Some(Organism::Taxon(7955)));
        assert_eq!(taxon("Xenopus laevis"), Some(Organism::Name("Xenopus laevis".into())));
        assert_eq!(taxon(""), None);
        assert_eq!(taxon("Any"), None);
        assert!(Organism::parse("0").is_err());
        assert!(Organism::parse("99999999999999").is_err());
        assert!(Organism::parse("\"\"").is_err());
        // Quotes cannot leak into a query.
        assert_eq!(taxon("Mus \"musculus\" x"), Some(Organism::Name("Mus musculus x".into())));
        // Every common species resolves to itself.
        for (label, latin, id) in COMMON_SPECIES {
            assert_eq!(taxon(label), Some(Organism::Taxon(*id)), "{label}");
            assert_eq!(taxon(latin), Some(Organism::Taxon(*id)), "{latin}");
        }
    }

    #[test]
    fn ids_are_told_from_words() {
        for ok in ["P00533", "p00533", "Q9Y6K9-2", "A0A024R161", "EGFR_HUMAN", "O14746"] {
            assert!(looks_like_id("uniprot", ok), "{ok}");
        }
        for no in ["EGFR", "epidermal growth factor", "", "P0053", "insulin receptor"] {
            assert!(!looks_like_id("uniprot", no), "{no}");
        }
        for ok in ["NM_005228.5", "NP_005219", "U00096.3", "AAB12345.1", "NC_000001", "XM_011520000.3"] {
            assert!(looks_like_id("ncbi", ok), "{ok}");
        }
        for no in ["EGFR", "pUC19", "human egfr mrna", "lacZ", "NM_", "123456", "T7"] {
            assert!(!looks_like_id("ncbi", no), "{no}");
        }
        for ok in ["PL001", "NT012", "AA005", "pUC19", "DNA0001"] {
            assert!(looks_like_id("benchling", ok), "{ok}");
        }
        for no in ["EGFR", "my plasmid", "P", "1234"] {
            assert!(!looks_like_id("benchling", no), "{no}");
        }
        assert!(!looks_like_id("elsewhere", "P00533"));
    }

    #[test]
    fn uniprot_matches_list_name_protein_gene_and_species() {
        let (base, log) = serve();
        let base = format!("{base}/uniprotkb");
        let hits = search_uniprot(&base, "egfr", Some(&Organism::Taxon(9606)), 10).unwrap();
        // The entry with no accession is dropped.
        assert_eq!(hits.len(), 2);
        let h = &hits[0];
        assert_eq!((h.id.as_str(), h.name.as_str()), ("P00533", "EGFR_HUMAN"));
        assert_eq!(h.description, "Epidermal growth factor receptor (EGFR) \u{b7} Swiss-Prot");
        assert_eq!(h.organism, "Homo sapiens (Human)");
        assert_eq!((h.length, h.molecule.as_str()), (Some(1210), "protein"));
        // A submitted name stands in for the recommended one.
        assert_eq!(hits[1].description, "Egfr protein");
        assert_eq!(hits[1].organism, "Mus musculus");
        let seen = log.lock().unwrap().join("\n");
        assert!(seen.contains("taxonomy_id") && seen.contains("9606") && seen.contains("size=10"), "{seen}");
        // The limit is passed on, and an unusable query is explained.
        assert!(search_uniprot(&base, "BADQUERY", None, 3).unwrap_err().to_string().contains("could not understand"));
        assert!(search_uniprot(&base, "   ", None, 3).is_err());
    }

    #[test]
    fn ncbi_matches_come_from_both_databases_by_default() {
        let (base, log) = serve();
        let none = Duration::ZERO;
        let both = search_ncbi(&base, "egfr", Some(&Organism::Taxon(9606)), Db::Auto, 10, none).unwrap();
        let ids: Vec<&str> = both.iter().map(|h| h.id.as_str()).collect();
        // Alternating: nucleotide, protein, then the rest of the nucleotide hits.
        assert_eq!(ids, ["NM_005228.5", "NP_005219.2", "U00096.3"]);
        assert_eq!(both[0].molecule, "nucleotide");
        assert_eq!(both[1].molecule, "protein");
        assert_eq!((both[0].length, both[2].length), (Some(9905), Some(4_641_652)));
        assert_eq!(both[0].organism, "Homo sapiens");
        assert!(both[0].description.contains("transcript variant 1"));
        assert!(log.lock().unwrap().iter().any(|p| p.contains("txid9606") && p.contains("tool=SeqForge")));
        // One database, and the limit.
        let prot = search_ncbi(&base, "egfr", None, Db::Protein, 10, none).unwrap();
        assert_eq!(prot.len(), 1);
        assert_eq!(search_ncbi(&base, "egfr", None, Db::Auto, 2, none).unwrap().len(), 2);
        assert!(search_ncbi(&base, "", None, Db::Auto, 2, none).is_err());
    }

    #[test]
    fn benchling_matches_are_registered_sequences_only() {
        let (base, log) = serve();
        let hits = search_benchling(&base, "key", "egfr", 10).unwrap();
        let ids: Vec<&str> = hits.iter().map(|h| h.id.as_str()).collect();
        // DNA and amino-acid lists alternate; the unregistered draft is left out.
        assert_eq!(ids, ["PL001", "AA005", "NT012"]);
        assert_eq!(hits[0].description, "Plasmid, circular");
        assert_eq!((hits[0].length, hits[0].molecule.as_str()), (Some(6000), "nucleotide"));
        // A length missing from the list is counted from the sequence.
        assert_eq!(hits[1].length, Some(5));
        assert_eq!(hits[2].length, Some(8));
        assert!(log.lock().unwrap().iter().any(|p| p.contains("nameIncludes=egfr")));
        assert_eq!(search_benchling(&base, "key", "egfr", 2).unwrap().len(), 2);
        assert!(search_benchling(&base, " ", "egfr", 2).unwrap_err().to_string().contains("API key"));
    }

    #[test]
    fn the_verb_checks_its_arguments_before_any_network_call() {
        let s = BenchlingSettings::default();
        let err = |source: &str, org: Option<&str>, db: Option<&str>| search(source, "egfr", org, db, None, &s).unwrap_err().to_string();
        assert!(err("elsewhere", None, None).contains("unknown source"));
        assert!(err("ncbi", None, Some("rna")).contains("unknown database"));
        assert!(err("uniprot", Some("0"), None).contains("not an NCBI taxon ID"));
        assert!(err("benchling", Some("human"), None).contains("no species"));
        assert!(err("benchling", None, None).contains("tenant"));
    }

    /// Against the real UniProt and NCBI; run by hand with `cargo test -p seqforge-session live_ -- --ignored --nocapture`.
    #[test]
    #[ignore = "needs the internet"]
    fn live_uniprot_and_ncbi_searches_answer() {
        let s = BenchlingSettings::default();
        let uni = search("uniprot", "EGFR", Some("human"), None, Some(3), &s).unwrap();
        println!("{uni:#?}");
        assert!(!uni.is_empty() && uni.iter().all(|h| h.molecule == "protein" && h.organism.contains("Homo sapiens")));
        let ncbi = search("ncbi", "EGFR mRNA", Some("cyno"), None, Some(4), &s).unwrap();
        println!("{ncbi:#?}");
        assert!(!ncbi.is_empty() && ncbi.iter().all(|h| !h.id.is_empty() && h.length.is_some()));
    }

    #[test]
    fn a_swissprot_style_title_is_cut_to_its_first_name() {
        assert_eq!(tidy_title("RecName: Full=Sorting nexin-1; Short=SNX1; AltName: Full=Other"), "Sorting nexin-1");
        assert_eq!(tidy_title("RecName: Full=Just one"), "Just one");
        assert_eq!(tidy_title("EGFR isoform a precursor"), "EGFR isoform a precursor");
    }

    #[test]
    fn interleaving_alternates_and_stops_at_the_limit() {
        let hit = |id: &str| RecordMatchInfo { id: id.into(), name: String::new(), description: String::new(), organism: String::new(), length: None, molecule: String::new() };
        let ids = |v: Vec<RecordMatchInfo>| v.into_iter().map(|h| h.id).collect::<Vec<_>>();
        let a = || vec![hit("a1"), hit("a2"), hit("a3")];
        let b = || vec![hit("b1")];
        assert_eq!(ids(interleave(a(), b(), 10)), ["a1", "b1", "a2", "a3"]);
        assert_eq!(ids(interleave(a(), b(), 2)), ["a1", "b1"]);
        assert_eq!(ids(interleave(a(), b(), 1)), ["a1"]);
        assert!(interleave(vec![], vec![], 5).is_empty());
    }
}
