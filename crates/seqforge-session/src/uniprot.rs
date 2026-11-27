//! Pull a protein out of UniProt by accession: the `uniprot-open` verb and File → Open from
//! UniProt….
//!
//! The lookup is UniProt's public REST API (no account): `GET /uniprotkb/{accession}.json`, or a
//! search by entry name (`EGFR_HUMAN`) when the identifier has an underscore. An isoform
//! (`P00533-2`) is served as FASTA only, so it comes without features. The entry's features
//! (positions are 1-based and inclusive there) become the document's: the signal peptide, the
//! mature chain, domains and regions, transmembrane stretches, binding and active sites,
//! glycosylation and other modified residues, and the two cysteines of each disulfide bond.
//! Variants, mutagenesis, secondary structure and the like are left out: they would bury the
//! rest.

use std::io::Read;
use std::time::Duration;

use seqforge_core::{DispatchError, Feature, Location, Molecule, Strand, Topology};
use serde_json::Value;

use crate::benchling::Fetched;

/// UniProt's REST root.
pub const BASE: &str = "https://rest.uniprot.org/uniprotkb";

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// Look `id` up at UniProt. Blocking (a network call): the GUI runs it on a thread.
pub fn fetch(id: &str) -> Result<Fetched, DispatchError> {
    fetch_from(BASE, id)
}

/// [`fetch`] against an explicit API root.
pub fn fetch_from(base: &str, id: &str) -> Result<Fetched, DispatchError> {
    let id = id.trim();
    if id.is_empty() {
        return Err(invalid("give a UniProt accession, e.g. P00533"));
    }
    if !id.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '-' | '_' | '.')) {
        return Err(invalid(format!("{id:?} is not a UniProt accession or entry name")));
    }
    let agent = ureq::AgentBuilder::new().timeout(Duration::from_secs(30)).build();
    let id_up = id.to_ascii_uppercase();
    // An isoform has only a FASTA record.
    if id_up.contains('-') {
        let text = get(&agent, &format!("{base}/{id_up}.fasta"), &[])?
            .ok_or_else(|| invalid(format!("cannot find item {id}")))?;
        return from_fasta(&text, &id_up);
    }
    // An entry name is looked up by search; an accession is fetched directly.
    let json = if id_up.contains('_') {
        let found = get(&agent, &format!("{base}/search"), &[("query", &format!("id:{id_up}")), ("format", "json"), ("size", "1")])?;
        found.and_then(|t| serde_json::from_str::<Value>(&t).ok()).and_then(|j| j.get("results")?.get(0).cloned())
    } else {
        get(&agent, &format!("{base}/{id_up}.json"), &[])?.and_then(|t| serde_json::from_str::<Value>(&t).ok())
    };
    let entry = json.ok_or_else(|| invalid(format!("cannot find item {id}")))?;
    parse_entry(&entry)
}

/// One GET: the body, or `None` when UniProt says there is no such entry (404 or 400).
pub(crate) fn get(agent: &ureq::Agent, url: &str, query: &[(&str, &str)]) -> Result<Option<String>, DispatchError> {
    // Uncompressed: UniProt otherwise answers gzip without saying so, which would be read as text.
    let mut req = agent
        .get(url)
        .set("Accept", "application/json, text/plain")
        .set("Accept-Encoding", "identity")
        .set("User-Agent", "SeqForge");
    for (k, v) in query {
        req = req.query(k, v);
    }
    match req.call() {
        Ok(r) => {
            let mut text = String::new();
            r.into_reader()
                .take(64_000_000)
                .read_to_string(&mut text)
                .map_err(|e| invalid(format!("UniProt's answer could not be read: {e}")))?;
            Ok(Some(text))
        }
        Err(ureq::Error::Status(400 | 404 | 410, _)) => Ok(None),
        Err(ureq::Error::Status(code, _)) => Err(invalid(format!("UniProt answered with an error ({code})"))),
        Err(e) => Err(invalid(format!("could not reach UniProt: {e}"))),
    }
}

/// A protein from a FASTA record (`>sp|P00533-2|EGFR_HUMAN Isoform 2 of …`).
fn from_fasta(text: &str, id: &str) -> Result<Fetched, DispatchError> {
    let mut lines = text.lines();
    let header = lines.next().unwrap_or_default().trim_start_matches('>').to_string();
    let sequence: Vec<u8> = lines.flat_map(str::bytes).filter(u8::is_ascii_alphabetic).map(|b| b.to_ascii_uppercase()).collect();
    if sequence.is_empty() {
        return Err(invalid(format!("cannot find item {id}")));
    }
    let mut parts = header.splitn(3, '|');
    let _db = parts.next();
    let accession = parts.next().filter(|a| !a.is_empty()).unwrap_or(id).to_string();
    let name = match parts.next().and_then(|rest| rest.split_whitespace().next()) {
        Some(entry) => format!("{entry} ({accession})"),
        None => accession.clone(),
    };
    Ok(Fetched {
        name,
        registry_id: accession,
        molecule: Molecule::Protein,
        topology: Topology::Linear,
        sequence,
        features: Vec::new(),
        primers: Vec::new(),
    })
}

/// How a UniProt feature type becomes a feature: its kind, and the label it gets when its
/// description is absent or too long to be one. `None` leaves the type out.
fn kind_of(uniprot_type: &str) -> Option<(&'static str, &'static str)> {
    Some(match uniprot_type {
        "Signal" => ("sig_peptide", "Signal peptide"),
        "Transit peptide" => ("transit_peptide", "Transit peptide"),
        "Propeptide" => ("propeptide", "Propeptide"),
        "Chain" => ("mat_peptide", "Chain"),
        "Peptide" => ("mat_peptide", "Peptide"),
        "Domain" => ("Region", "Domain"),
        "Repeat" => ("Region", "Repeat"),
        "Motif" => ("Region", "Motif"),
        "Region" => ("Region", "Region"),
        "Coiled coil" => ("Region", "Coiled coil"),
        "Compositional bias" => ("Region", "Compositional bias"),
        "Zinc finger" => ("Region", "Zinc finger"),
        "DNA binding" => ("Region", "DNA binding"),
        "Topological domain" => ("Region", "Topological domain"),
        "Intramembrane" => ("Region", "Intramembrane"),
        "Transmembrane" => ("Region", "Transmembrane"),
        "Active site" => ("Site", "Active site"),
        "Binding site" => ("Site", "Binding site"),
        "Site" => ("Site", "Site"),
        "Initiator methionine" => ("Site", "Initiator methionine"),
        "Modified residue" => ("Site", "Modified residue"),
        "Non-standard residue" => ("Site", "Non-standard residue"),
        "Lipidation" => ("Site", "Lipidation"),
        "Glycosylation" => ("Site", "Glycosylation"),
        "Disulfide bond" => ("Bond", "Disulfide"),
        _ => return None,
    })
}

/// The 0-based `[start, end)` range of a UniProt location (1-based, inclusive), if both ends are known.
fn range_of(location: &Value, len: usize) -> Option<std::ops::Range<usize>> {
    let pos = |k: &str| location.get(k)?.get("value")?.as_u64().map(|v| v as usize);
    let (start, end) = (pos("start")?, pos("end")?);
    (start >= 1 && start <= end && end <= len).then(|| start - 1..end)
}

/// The features of an entry.
fn features_of(entry: &Value, len: usize) -> Vec<Feature> {
    let mut out = Vec::new();
    for f in entry.get("features").and_then(Value::as_array).into_iter().flatten() {
        let ty = f.get("type").and_then(Value::as_str).unwrap_or_default();
        let Some((kind, fallback)) = kind_of(ty) else { continue };
        let Some(range) = f.get("location").and_then(|l| range_of(l, len)) else { continue };
        let description = f.get("description").and_then(Value::as_str).unwrap_or_default().trim().to_string();
        // A short description is the best name; a long one goes to the note.
        let label = if description.is_empty() || description.chars().count() > 40 { fallback.to_string() } else { description.clone() };
        let mut qualifiers = std::collections::BTreeMap::new();
        if !description.is_empty() && description != label {
            qualifiers.insert("note".to_string(), Some(description.clone()));
        }
        // A disulfide bond is its two cysteines, not everything between them.
        let ranges: Vec<std::ops::Range<usize>> = if ty == "Disulfide bond" && range.len() > 1 {
            vec![range.start..range.start + 1, range.end - 1..range.end]
        } else {
            vec![range]
        };
        for r in ranges {
            out.push(Feature {
                id: Default::default(),
                location: Location::simple(r),
                raw_kind: kind.to_string(),
                label: label.clone(),
                strand: Strand::Forward,
                qualifiers: qualifiers.clone(),
                lineage: None,
            });
        }
    }
    out
}

/// The name of an entry: its entry name (`EGFR_HUMAN`), else its accession.
fn parse_entry(entry: &Value) -> Result<Fetched, DispatchError> {
    let text = |p: &str| entry.pointer(p).and_then(Value::as_str).unwrap_or_default();
    let sequence: Vec<u8> = text("/sequence/value").bytes().filter(u8::is_ascii_alphabetic).map(|b| b.to_ascii_uppercase()).collect();
    if sequence.is_empty() {
        return Err(invalid("that UniProt entry has no sequence"));
    }
    let accession = text("/primaryAccession").to_string();
    let name = match text("/uniProtkbId") {
        "" => accession.clone(),
        n => n.to_string(),
    };
    let features = features_of(entry, sequence.len());
    Ok(Fetched {
        name,
        registry_id: accession,
        molecule: Molecule::Protein,
        topology: Topology::Linear,
        sequence,
        features,
        primers: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};
    use std::net::TcpListener;

    const ENTRY: &str = r#"{"primaryAccession":"P00533","uniProtkbId":"EGFR_HUMAN",
        "sequence":{"value":"MRPSGTAGAALLALLAALCPASRALEEKKACDEFGHIKLACDEFGHIKLACDEFGHIKLACDEFGHIKLACDEFGHIKLACDEFGHIKLACDEFGHIKLACDEFGHIKL"},
        "features":[
          {"type":"Signal","location":{"start":{"value":1},"end":{"value":24}},"description":""},
          {"type":"Chain","location":{"start":{"value":25},"end":{"value":80}},"description":"Epidermal growth factor receptor"},
          {"type":"Glycosylation","location":{"start":{"value":100},"end":{"value":100}},"description":"N-linked (GlcNAc...) asparagine; partial evidence in this test entry"},
          {"type":"Disulfide bond","location":{"start":{"value":31},"end":{"value":58}},"description":""},
          {"type":"Natural variant","location":{"start":{"value":98},"end":{"value":98}},"description":"x"},
          {"type":"Domain","location":{"start":{"value":5000},"end":{"value":5001}},"description":"past the end"}]}"#;

    /// A local stand-in for UniProt.
    fn serve() -> String {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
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
                let (code, body) = if path.starts_with("/uniprotkb/P00533.json") {
                    (200, ENTRY.to_string())
                } else if path.starts_with("/uniprotkb/search") && path.contains("EGFR_HUMAN") {
                    (200, format!(r#"{{"results":[{ENTRY}]}}"#))
                } else if path.starts_with("/uniprotkb/P00533-2.fasta") {
                    (200, ">sp|P00533-2|EGFR_HUMAN Isoform 2 of Epidermal growth factor receptor\nMRPSGTAGAA\nLLALLAALCP\n".to_string())
                } else if path.starts_with("/uniprotkb/search") {
                    (200, r#"{"results":[]}"#.to_string())
                } else {
                    (404, "{}".to_string())
                };
                let _ = write!(s, "HTTP/1.1 {code} X\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}", body.len());
            }
        });
        format!("http://127.0.0.1:{port}/uniprotkb")
    }

    #[test]
    fn an_entry_comes_back_with_its_useful_features_only() {
        let base = serve();
        let f = fetch_from(&base, " p00533 ").expect("found whatever the case");
        assert_eq!((f.name.as_str(), f.registry_id.as_str()), ("EGFR_HUMAN", "P00533"));
        assert_eq!(f.molecule, Molecule::Protein);
        assert!(f.sequence.starts_with(b"MRPSGTAGAALLALLAALCPASRALEEKK"));
        let kinds: Vec<(&str, &str)> = f.features.iter().map(|x| (x.raw_kind.as_str(), x.label.as_str())).collect();
        // Signal, chain, glycosylation and the two cysteines; no variant, nothing past the end.
        assert_eq!(
            kinds,
            [
                ("sig_peptide", "Signal peptide"),
                ("mat_peptide", "Epidermal growth factor receptor"),
                ("Site", "Glycosylation"),
                ("Bond", "Disulfide"),
                ("Bond", "Disulfide"),
            ],
            "{kinds:?}"
        );
        // 1-based inclusive becomes 0-based end-exclusive.
        let chain = f.features[1].location.as_span().unwrap();
        assert_eq!((chain.start, chain.len), (24, 56));
        // A long description is the note, not the label.
        assert_eq!(f.features[2].qualifiers.get("note").cloned().flatten().as_deref(), Some("N-linked (GlcNAc...) asparagine; partial evidence in this test entry"));
    }

    #[test]
    fn an_entry_name_and_an_isoform_are_found_and_nonsense_is_not() {
        let base = serve();
        assert_eq!(fetch_from(&base, "EGFR_HUMAN").unwrap().registry_id, "P00533");
        let iso = fetch_from(&base, "P00533-2").unwrap();
        assert_eq!((iso.registry_id.as_str(), iso.sequence.as_slice()), ("P00533-2", b"MRPSGTAGAALLALLAALCP".as_slice()));
        assert!(iso.features.is_empty());
        assert!(fetch_from(&base, "Q99999").unwrap_err().to_string().contains("cannot find item Q99999"));
        assert!(fetch_from(&base, "NOPE_NOPE").unwrap_err().to_string().contains("cannot find item"));
        assert!(fetch_from(&base, " ").is_err());
        assert!(fetch_from(&base, "a b/c").is_err());
    }
}
