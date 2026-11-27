//! Pull a sequence out of Benchling by its **registry ID** (`PL001`, `NT012`, …): the
//! `benchling-open` verb and File → Open from Benchling….
//!
//! Only nucleotide sequences (plasmids, NT parts, DNA fragments — all Benchling "DNA sequence"
//! entities) and amino-acid sequences (AA parts) are looked up, and only by registry ID. An ID
//! that is neither comes back as "cannot find item". The tenant and API key are the user's
//! `[benchling]` settings; the key never leaves this computer except in the request to the
//! tenant's own Benchling address.
//!
//! The REST calls are Benchling's v2 API: `GET /api/v2/dna-sequences?entityRegistryIds.anyOf=ID` and
//! `GET /api/v2/aa-sequences?entityRegistryIds.anyOf=ID`, with HTTP Basic authentication (the key as
//! the user name, no password). Annotation and primer positions are 0-based with an exclusive
//! end, like SeqForge's own.

use std::io::Read;
use std::time::Duration;

use seqforge_core::{
    Annotations, DispatchError, Feature, Location, Molecule, Primer, Span, Strand, Topology, ViewId,
};
use serde_json::Value;

use crate::settings::BenchlingSettings;
use crate::workspace::Workspace;

/// A sequence as Benchling holds it, ready to open as a document.
#[derive(Debug, Clone)]
pub struct Fetched {
    pub name: String,
    pub registry_id: String,
    pub molecule: Molecule,
    pub topology: Topology,
    pub sequence: Vec<u8>,
    pub features: Vec<Feature>,
    pub primers: Vec<Primer>,
}

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The API root for a tenant: `acme`, `acme.benchling.com` or a full URL all work.
pub fn api_base(tenant: &str) -> Result<String, DispatchError> {
    let t = tenant.trim().trim_end_matches('/');
    if t.is_empty() {
        return Err(invalid("set your Benchling tenant first (Settings → Benchling, or `config-set benchling.tenant`)"));
    }
    let root = if t.starts_with("http://") || t.starts_with("https://") {
        t.to_string()
    } else if t.contains('.') {
        format!("https://{t}")
    } else {
        format!("https://{t}.benchling.com")
    };
    let root = root.strip_suffix("/api/v2").unwrap_or(&root);
    Ok(format!("{root}/api/v2"))
}

/// Standard base64 (for the Basic authentication header).
fn base64(bytes: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut out = String::with_capacity(bytes.len().div_ceil(3) * 4);
    for chunk in bytes.chunks(3) {
        let n = chunk.iter().enumerate().fold(0u32, |n, (i, b)| n | (*b as u32) << (16 - 8 * i));
        for i in 0..4 {
            if i <= chunk.len() {
                out.push(A[(n >> (18 - 6 * i) & 63) as usize] as char);
            } else {
                out.push('=');
            }
        }
    }
    out
}

/// The `Authorization` header for an API key (HTTP Basic, the key as the user name).
pub(crate) fn auth_header(api_key: &str) -> String {
    format!("Basic {}", base64(format!("{}:", api_key.trim()).as_bytes()))
}

/// One authenticated GET of a Benchling list endpoint, answered as JSON; the errors say what to fix.
pub(crate) fn get_json(agent: &ureq::Agent, url: &str, query: &[(&str, &str)], auth: &str) -> Result<Value, DispatchError> {
    let mut req = agent.get(url).set("Authorization", auth).set("Accept", "application/json").set("User-Agent", "SeqForge");
    for (k, v) in query {
        req = req.query(k, v);
    }
    let body = match req.call() {
        Ok(r) => {
            let mut text = String::new();
            r.into_reader().take(64_000_000).read_to_string(&mut text).map_err(|e| invalid(format!("Benchling's answer could not be read: {e}")))?;
            text
        }
        Err(ureq::Error::Status(401, _)) => {
            return Err(invalid("Benchling refused the API key (check it in Settings → Benchling)"));
        }
        Err(ureq::Error::Status(403, _)) => {
            return Err(invalid("this API key is not allowed to read sequences in Benchling"));
        }
        Err(ureq::Error::Status(404, _)) => {
            return Err(invalid("Benchling answered 'not found' — check the tenant name in Settings → Benchling"));
        }
        Err(ureq::Error::Status(code, resp)) => {
            // Benchling explains itself: `{"error": {"message": "…"}}`.
            let body = resp.into_string().unwrap_or_default();
            let why = serde_json::from_str::<Value>(&body)
                .ok()
                .and_then(|j| j.pointer("/error/message").and_then(Value::as_str).map(str::to_string))
                .unwrap_or_else(|| body.chars().take(300).collect());
            return Err(invalid(format!("Benchling answered with an error ({code}) for {url}: {why}")));
        }
        Err(e) => return Err(invalid(format!("could not reach Benchling: {e}"))),
    };
    serde_json::from_str(&body).map_err(|e| invalid(format!("Benchling's answer was not understood: {e}")))
}

/// Look `registry_id` up with the user's settings. Blocking (a network call): the GUI runs it on
/// a thread.
pub fn fetch(settings: &BenchlingSettings, registry_id: &str) -> Result<Fetched, DispatchError> {
    fetch_from(&api_base(&settings.tenant)?, &settings.api_key, registry_id)
}

/// [`fetch`] against an explicit API root.
pub fn fetch_from(base: &str, api_key: &str, registry_id: &str) -> Result<Fetched, DispatchError> {
    let id = registry_id.trim();
    if id.is_empty() {
        return Err(invalid("give a registry ID"));
    }
    if api_key.trim().is_empty() {
        return Err(invalid("set your Benchling API key first (Settings → Benchling, or `config-set benchling.api_key`)"));
    }
    // Benchling matches registry IDs exactly, and they are normally upper case (`PL001`): ask for
    // the ID as typed, in capitals and in lower case at once (a comma-separated list), so the
    // case typed does not matter.
    let mut spellings = vec![id.to_string(), id.to_uppercase(), id.to_lowercase()];
    spellings.dedup();
    spellings.sort();
    spellings.dedup();
    let spellings = spellings.join(",");
    let auth = auth_header(api_key);
    let agent = ureq::AgentBuilder::new().timeout(Duration::from_secs(20)).build();
    for molecule in [Molecule::Dna, Molecule::Protein] {
        let (path, key) = match molecule {
            Molecule::Dna => ("dna-sequences", "dnaSequences"),
            Molecule::Protein => ("aa-sequences", "aaSequences"),
        };
        let url = format!("{base}/{path}");
        let json = get_json(&agent, &url, &[("entityRegistryIds.anyOf", &spellings)], &auth)?;
        if let Some(found) = json.get(key).and_then(Value::as_array).and_then(|items| pick(items, id)) {
            return parse_item(molecule, found);
        }
    }
    Err(invalid(format!("cannot find item {id}")))
}

/// The entry whose registry ID is `id` (any case), if the answer has one.
fn pick<'a>(items: &'a [Value], id: &str) -> Option<&'a Value> {
    items.iter().find(|i| {
        i.get("entityRegistryId")
            .and_then(Value::as_str)
            .is_some_and(|r| r.eq_ignore_ascii_case(id))
    })
}

/// Turn one Benchling sequence record into a [`Fetched`].
fn parse_item(molecule: Molecule, item: &Value) -> Result<Fetched, DispatchError> {
    let text = |k: &str| item.get(k).and_then(Value::as_str).unwrap_or_default();
    let letters = text(if molecule.is_protein() { "aminoAcids" } else { "bases" });
    let sequence: Vec<u8> = letters.bytes().filter(u8::is_ascii_alphabetic).map(|b| b.to_ascii_uppercase()).collect();
    if sequence.is_empty() {
        return Err(invalid("that Benchling item has no sequence"));
    }
    let len = sequence.len();
    let circular = !molecule.is_protein() && item.get("isCircular").and_then(Value::as_bool).unwrap_or(false);
    let mut features = Vec::new();
    for a in item.get("annotations").and_then(Value::as_array).into_iter().flatten() {
        if let Some(f) = annotation(a, len) {
            features.push(f);
        }
    }
    let mut primers = Vec::new();
    if !molecule.is_protein() {
        for p in item.get("primers").and_then(Value::as_array).into_iter().flatten() {
            if let Some(p) = primer(p, len) {
                primers.push(p);
            }
        }
    }
    let registry_id = text("entityRegistryId").to_string();
    let name = match text("name") {
        "" => registry_id.clone(),
        n => n.to_string(),
    };
    Ok(Fetched {
        name,
        registry_id,
        molecule,
        topology: if circular { Topology::Circular } else { Topology::Linear },
        sequence,
        features,
        primers,
    })
}

/// A 0-based `[start, end)` range inside a sequence of `len`, from Benchling's fields.
fn range_of(v: &Value, len: usize) -> Option<std::ops::Range<usize>> {
    let start = usize::try_from(v.get("start")?.as_i64()?).ok()?;
    let end = usize::try_from(v.get("end")?.as_i64()?).ok()?;
    (start < end && end <= len).then_some(start..end)
}

fn strand_of(v: &Value) -> Strand {
    if v.get("strand").and_then(Value::as_i64) == Some(-1) { Strand::Reverse } else { Strand::Forward }
}

/// One Benchling annotation as a feature (kinds are GenBank keys in Benchling too).
fn annotation(a: &Value, len: usize) -> Option<Feature> {
    let range = range_of(a, len)?;
    let strand = strand_of(a);
    let simple = Location::simple(range);
    let location = if strand == Strand::Reverse { Location::Complement(Box::new(simple)) } else { simple };
    let kind = a.get("type").and_then(Value::as_str).filter(|k| !k.trim().is_empty()).unwrap_or("misc_feature");
    let mut qualifiers = std::collections::BTreeMap::new();
    if let Some(note) = a.get("notes").and_then(Value::as_str).filter(|n| !n.trim().is_empty()) {
        qualifiers.insert("note".to_string(), Some(note.to_string()));
    }
    let mut feature = Feature {
        id: Default::default(),
        location,
        raw_kind: kind.to_string(),
        label: a.get("name").and_then(Value::as_str).unwrap_or_default().to_string(),
        strand,
        qualifiers,
        lineage: None,
    };
    if let Some(rgb) = a.get("color").and_then(Value::as_str).and_then(seqforge_core::parse_rgb_hex) {
        feature.set_custom_color(Some(rgb));
    }
    Some(feature)
}

/// One Benchling primer as an attached primer.
fn primer(p: &Value, len: usize) -> Option<Primer> {
    let range = range_of(p, len)?;
    let sequence: String = p.get("bases").and_then(Value::as_str)?.chars().filter(char::is_ascii_alphabetic).collect::<String>().to_ascii_uppercase();
    (!sequence.is_empty()).then(|| Primer {
        id: Default::default(),
        name: p.get("name").and_then(Value::as_str).unwrap_or_default().to_string(),
        sequence,
        binding: Some(Span::new(range.start, range.len())),
        strand: strand_of(p),
        qualifiers: Default::default(),
    })
}

/// Open a fetched sequence as a new document (the `benchling-open` verb's second half; the
/// GUI calls it with what its worker thread fetched).
///
/// The document has no file yet, so it opens **unsaved**: Ctrl+S asks where to save it.
pub fn open(ws: &mut Workspace, f: Fetched) -> ViewId {
    let vid = ws.new_buffer_from(f.name, f.sequence, f.topology, f.molecule, Annotations::from_parts(f.features, f.primers));
    crate::execute::mark_unsaved(ws, vid);
    vid
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::{Read, Write};
    use std::net::TcpListener;

    #[test]
    fn the_tenant_may_be_a_name_a_host_or_a_url() {
        assert_eq!(api_base("acme").unwrap(), "https://acme.benchling.com/api/v2");
        assert_eq!(api_base(" acme.benchling.com/ ").unwrap(), "https://acme.benchling.com/api/v2");
        assert_eq!(api_base("https://acme.benchling.com/api/v2").unwrap(), "https://acme.benchling.com/api/v2");
        assert!(api_base("  ").is_err());
    }

    #[test]
    fn basic_authentication_is_the_key_and_an_empty_password() {
        assert_eq!(base64(b"sk_abc:"), "c2tfYWJjOg==");
        assert_eq!(base64(b"ab"), "YWI=");
        assert_eq!(base64(b"abc"), "YWJj");
    }

    const PLASMID: &str = r##"{"dnaSequences":[{"id":"seq_1","name":"pTest","entityRegistryId":"PL001","isCircular":true,
        "bases":"atgaaacccgggtttaaatga",
        "annotations":[{"name":"gene","type":"CDS","start":0,"end":21,"strand":1,"color":"#ff0000","notes":"hello"},
                       {"name":"rev","type":"promoter","start":3,"end":9,"strand":-1},
                       {"name":"bad","type":"CDS","start":5,"end":500,"strand":1}],
        "primers":[{"name":"fwd","bases":"atgaaa","start":0,"end":6,"strand":1}]}]}"##;
    const PROTEIN: &str = r#"{"aaSequences":[{"id":"prtn_1","name":"mAb heavy","entityRegistryId":"AA007","aminoAcids":"EVQLVESGGG",
        "annotations":[{"name":"FR1","type":"Region","start":0,"end":4}]}]}"#;

    /// A local stand-in for Benchling: answers each request from `route(path_and_query)`.
    fn serve(route: fn(&str) -> (u16, String)) -> String {
        let listener = TcpListener::bind("127.0.0.1:0").unwrap();
        let port = listener.local_addr().unwrap().port();
        std::thread::spawn(move || {
            for stream in listener.incoming() {
                let Ok(mut s) = stream else { break };
                // The request may arrive in pieces: read to the end of its headers.
                let mut raw = Vec::new();
                let mut buf = [0u8; 1024];
                while !raw.windows(4).any(|w| w == b"\r\n\r\n") {
                    match s.read(&mut buf) {
                        Ok(0) | Err(_) => break,
                        Ok(n) => raw.extend_from_slice(&buf[..n]),
                    }
                }
                let req = String::from_utf8_lossy(&raw).to_string();
                let line = req.lines().next().unwrap_or_default().to_string();
                let path = line.split_whitespace().nth(1).unwrap_or_default().to_string();
                let auth_ok = req.contains("Authorization: Basic c2tfdGVzdDo=");
                let (code, body) = if auth_ok { route(&path) } else { (401, "{}".into()) };
                let _ = write!(s, "HTTP/1.1 {code} X\r\nContent-Type: application/json\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}", body.len());
            }
        });
        format!("http://127.0.0.1:{port}/api/v2")
    }

    fn route(path: &str) -> (u16, String) {
        let empty = |k: &str| format!(r#"{{"{k}":[]}}"#);
        if path.starts_with("/api/v2/dna-sequences") && path.contains("entityRegistryIds.anyOf=") && path.contains("PL001") {
            (200, PLASMID.into())
        } else if path.starts_with("/api/v2/aa-sequences") && path.contains("entityRegistryIds.anyOf=AA007") {
            (200, PROTEIN.into())
        } else if path.starts_with("/api/v2/dna-sequences") {
            (200, empty("dnaSequences"))
        } else {
            (200, empty("aaSequences"))
        }
    }

    #[test]
    fn a_plasmid_comes_back_with_its_features_and_primers() {
        let base = serve(route);
        let f = fetch_from(&base, "sk_test", " pl001 ").expect("found whatever the case, spaces ignored");
        assert_eq!(f.name, "pTest");
        assert_eq!(f.molecule, Molecule::Dna);
        assert_eq!(f.topology, Topology::Circular);
        assert_eq!(f.sequence, b"ATGAAACCCGGGTTTAAATGA");
        assert_eq!(f.features.len(), 2, "the annotation past the end is dropped");
        assert_eq!(f.features[0].raw_kind, "CDS");
        assert_eq!(f.features[0].custom_color(), Some([255, 0, 0]));
        assert_eq!(f.features[1].strand, Strand::Reverse);
        assert_eq!(f.primers.len(), 1);
        assert_eq!(f.primers[0].binding, Some(Span::new(0, 6)));
    }

    #[test]
    fn an_amino_acid_part_is_found_after_the_dna_lookup_comes_up_empty() {
        let base = serve(route);
        let f = fetch_from(&base, "sk_test", "AA007").unwrap();
        assert_eq!(f.molecule, Molecule::Protein);
        assert_eq!(f.topology, Topology::Linear);
        assert_eq!(f.sequence, b"EVQLVESGGG");
        assert_eq!(f.features.len(), 1);
    }

    #[test]
    fn an_unknown_id_a_bad_key_and_missing_settings_say_so() {
        let base = serve(route);
        let e = fetch_from(&base, "sk_test", "NOPE1").unwrap_err().to_string();
        assert!(e.contains("cannot find item NOPE1"), "{e}");
        let e = fetch_from(&base, "wrong", "PL001").unwrap_err().to_string();
        assert!(e.contains("refused the API key"), "{e}");
        assert!(fetch_from(&base, "", "PL001").unwrap_err().to_string().contains("API key"));
        assert!(fetch_from(&base, "sk_test", " ").is_err());
        assert!(fetch(&BenchlingSettings::default(), "PL001").unwrap_err().to_string().contains("tenant"));
    }

    #[test]
    fn a_fetched_sequence_opens_as_a_document() {
        let base = serve(route);
        let f = fetch_from(&base, "sk_test", "PL001").unwrap();
        let mut ws = Workspace::default();
        let vid = open(&mut ws, f);
        let (circular, n, protein) = ws
            .with_view_buffer(vid, |_v, b, a| (b.is_circular(), a.iter().count(), b.molecule.is_protein()))
            .unwrap();
        assert!(circular && n == 2 && !protein);
    }
    /// A fetched sequence has no file, so it opens unsaved (Ctrl+S asks where to put it).
    #[test]
    fn a_fetched_document_opens_unsaved() {
        let mut ws = Workspace::default();
        let vid = open(
            &mut ws,
            Fetched {
                name: "x".into(),
                registry_id: "R1".into(),
                molecule: Molecule::Dna,
                topology: Topology::Linear,
                sequence: b"ATGAAA".to_vec(),
                features: Vec::new(),
                primers: Vec::new(),
            },
        );
        let dirty = ws.with_buffer(vid, |_, b, _| (b.dirty, b.source_path.is_none())).unwrap();
        assert_eq!(dirty, (true, true));
    }
}
