//! Pull a sequence out of NCBI by accession: the `ncbi-open` verb and File → Open from NCBI….
//!
//! The lookup is NCBI's E-utilities (`efetch`, no account): a GenBank record with all its
//! annotations for a nucleotide accession (`NM_005228.5`, `NC_000001`, `U00096.3`), a GenPept
//! record for a protein one (`NP_005219`, `AAB12345.1`). The record is read with SeqForge's own
//! GenBank reader, so what opens is what a downloaded `.gb` would have given. With the database
//! left on automatic the nucleotide database is tried first, then the protein one.

use std::io::Read;
use std::time::Duration;

use seqforge_core::DispatchError;

use crate::benchling::Fetched;

/// The E-utilities root.
pub const BASE: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils";

/// Which NCBI database an accession is looked up in.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Db {
    /// Nucleotide first, then protein.
    #[default]
    Auto,
    Nucleotide,
    Protein,
}

impl Db {
    /// Parse `auto`, `nucleotide` (`nuccore`, `dna`) or `protein` (`aa`); blank is `auto`.
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "" | "auto" => Some(Self::Auto),
            "nucleotide" | "nuccore" | "dna" | "nt" => Some(Self::Nucleotide),
            "protein" | "aa" | "prot" => Some(Self::Protein),
            _ => None,
        }
    }
}

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// Look `accession` up at NCBI. Blocking (a network call): the GUI runs it on a thread.
pub fn fetch(accession: &str, db: Db) -> Result<Fetched, DispatchError> {
    fetch_from(BASE, accession, db)
}

/// [`fetch`] against an explicit E-utilities root.
pub fn fetch_from(base: &str, accession: &str, db: Db) -> Result<Fetched, DispatchError> {
    let id = accession.trim();
    if id.is_empty() {
        return Err(invalid("give an NCBI accession, e.g. NM_005228.5 or NP_005219"));
    }
    if id.len() > 40 || !id.chars().all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '.')) {
        return Err(invalid(format!("{id:?} is not an NCBI accession")));
    }
    let tries: &[(&str, &str)] = match db {
        Db::Auto => &[("nuccore", "gbwithparts"), ("protein", "gp")],
        Db::Nucleotide => &[("nuccore", "gbwithparts")],
        Db::Protein => &[("protein", "gp")],
    };
    let agent = ureq::AgentBuilder::new().timeout(Duration::from_secs(60)).build();
    for (database, rettype) in tries {
        let resp = agent
            .get(&format!("{base}/efetch.fcgi"))
            .query("db", database)
            .query("id", id)
            .query("rettype", rettype)
            .query("retmode", "text")
            .query("tool", "SeqForge")
            .set("Accept-Encoding", "identity")
            .set("User-Agent", "SeqForge")
            .call();
        let text = match resp {
            Ok(r) => {
                let mut text = String::new();
                r.into_reader()
                    .take(200_000_000)
                    .read_to_string(&mut text)
                    .map_err(|e| invalid(format!("NCBI's answer could not be read: {e}")))?;
                text
            }
            // The wrong database for an accession answers with an error status: try the next.
            Err(ureq::Error::Status(429, _)) => return Err(invalid("NCBI asked us to slow down (too many requests); wait a few seconds and try again")),
            Err(ureq::Error::Status(400..=499, _)) => continue,
            Err(ureq::Error::Status(code, _)) => return Err(invalid(format!("NCBI answered with an error ({code})"))),
            Err(e) => return Err(invalid(format!("could not reach NCBI: {e}"))),
        };
        // A miss can also be a 200 with an error message instead of a record.
        if !text.trim_start().starts_with("LOCUS") {
            continue;
        }
        return parse_record(&text, id);
    }
    Err(invalid(format!("cannot find item {id}")))
}

/// Read a GenBank / GenPept record with the GenBank reader (which reads files).
fn parse_record(text: &str, accession: &str) -> Result<Fetched, DispatchError> {
    let nanos = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_nanos());
    let path = std::env::temp_dir().join(format!("seqforge-ncbi-{}-{nanos}.gb", std::process::id()));
    std::fs::write(&path, text).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    let doc = seqforge_bio::load(&path);
    let _ = std::fs::remove_file(&path);
    let doc = doc.map_err(|e| invalid(format!("NCBI's record for {accession} could not be read: {e}")))?;
    Ok(Fetched {
        name: doc.name,
        registry_id: accession.to_string(),
        molecule: doc.molecule,
        topology: doc.topology,
        sequence: doc.sequence,
        features: doc.features,
        primers: doc.primers,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::{Molecule, Topology};
    use std::io::{Read, Write};
    use std::net::TcpListener;

    const NUC: &str = "LOCUS       TEST01                    21 bp    DNA     linear   SYN 01-JAN-2000\n\
DEFINITION  A test.\nACCESSION   TEST01\nFEATURES             Location/Qualifiers\n     \
CDS             1..21\n                     /gene=\"gene1\"\nORIGIN\n        1 atgaaaccc gggtttaaa tga\n//\n";
    const PROT: &str = "LOCUS       NP_TEST      10 aa            linear   PRI 01-JAN-2000\n\
DEFINITION  A test protein.\nACCESSION   NP_TEST\nFEATURES             Location/Qualifiers\n     \
Region          2..5\n                     /region_name=\"bit\"\nORIGIN\n        1 mkvlaagivg\n//\n";

    /// A local stand-in for efetch: the nucleotide database knows `TEST01`, the protein one `NP_TEST`.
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
                let (code, body) = if path.contains("db=nuccore") && path.contains("id=TEST01") && path.contains("tool=SeqForge") {
                    (200, NUC)
                } else if path.contains("db=protein") && path.contains("id=NP_TEST") {
                    (200, PROT)
                } else if path.contains("id=BAD400") {
                    (400, "")
                } else {
                    (200, "Error: nothing here\n")
                };
                let _ = write!(s, "HTTP/1.1 {code} X\r\nContent-Length: {}\r\nConnection: close\r\n\r\n{body}", body.len());
            }
        });
        format!("http://127.0.0.1:{port}")
    }

    #[test]
    fn a_nucleotide_and_a_protein_record_open_with_their_annotations() {
        let base = serve();
        let f = fetch_from(&base, " TEST01 ", Db::Auto).expect("nucleotide first");
        assert_eq!((f.molecule, f.topology), (Molecule::Dna, Topology::Linear));
        assert_eq!(f.sequence, b"ATGAAACCCGGGTTTAAATGA");
        assert_eq!(f.features.len(), 1);
        assert_eq!(f.features[0].raw_kind, "CDS");
        assert_eq!(f.registry_id, "TEST01");
        // Auto falls through to the protein database; a protein record is a protein.
        let p = fetch_from(&base, "NP_TEST", Db::Auto).expect("then protein");
        assert_eq!(p.molecule, Molecule::Protein);
        assert_eq!(p.sequence, b"MKVLAAGIVG");
        assert_eq!(p.features.len(), 1);
    }

    #[test]
    fn the_database_can_be_named_and_a_miss_says_so() {
        let base = serve();
        // Naming the wrong database does not fall through.
        assert!(fetch_from(&base, "NP_TEST", Db::Nucleotide).unwrap_err().to_string().contains("cannot find item NP_TEST"));
        assert!(fetch_from(&base, "TEST01", Db::Protein).is_err());
        assert!(fetch_from(&base, "NP_TEST", Db::Protein).is_ok());
        // An error status or an error message in place of a record both mean "not found".
        assert!(fetch_from(&base, "BAD400", Db::Auto).unwrap_err().to_string().contains("cannot find item BAD400"));
        assert!(fetch_from(&base, "ZZ999999", Db::Auto).unwrap_err().to_string().contains("cannot find item"));
        assert!(fetch_from(&base, " ", Db::Auto).is_err());
        assert!(fetch_from(&base, "a b&c", Db::Auto).is_err());
    }

    #[test]
    fn the_database_names_parse() {
        assert_eq!(Db::parse(""), Some(Db::Auto));
        assert_eq!(Db::parse("Nucleotide"), Some(Db::Nucleotide));
        assert_eq!(Db::parse("protein"), Some(Db::Protein));
        assert_eq!(Db::parse("rna"), None);
    }
}
