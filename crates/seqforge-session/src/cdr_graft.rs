//! `cdr-graft`: graft the CDRs of an antibody variable domain onto a germline framework.
//!
//! The engine is `seqforge_bio::graft_cdrs`; this module reads the open protein, runs it, lays
//! the result over the residues round the domain, and (with `--build`) opens it as a new protein
//! document whose features are the CDRs and the Vernier positions. A Vernier feature's note says
//! what the acceptor gave, what the donor had and the back-mutation that would restore the donor's
//! residue, which is how the zone is tracked once the graft is a document of its own.

use std::collections::BTreeMap;
use std::path::PathBuf;

use seqforge_bio::{Germlines, GraftParams, NumberingScheme, graft_cdrs};
use seqforge_core::{
    Annotations, DispatchError, Feature, GraftAcceptorInfo, GraftCdrInfo, GraftVernierInfo, Location,
    Molecule, Strand, Topology, ViewId, ViewerResponse,
};

use crate::execute::Executed;
use crate::workspace::{Workspace, display_name};

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// `cdr-graft` arguments, after the request is unpacked.
#[derive(Debug, Clone, Default)]
pub struct Args {
    pub scheme: Option<String>,
    pub species: Option<String>,
    pub v_gene: Option<String>,
    pub j_gene: Option<String>,
    pub candidates: Option<usize>,
    pub back_mutate: Vec<String>,
    pub start: Option<usize>,
    pub end: Option<usize>,
    pub no_flanks: bool,
    pub name: Option<String>,
    pub build: bool,
    pub out: Option<PathBuf>,
}

fn feature(kind: &str, label: String, range: std::ops::Range<usize>, note: Option<String>) -> Feature {
    let mut qualifiers: BTreeMap<String, Option<String>> = BTreeMap::new();
    if let Some(n) = note {
        qualifiers.insert("note".to_string(), Some(n));
    }
    Feature {
        id: Default::default(),
        location: Location::simple(range),
        raw_kind: kind.to_string(),
        label,
        strand: Strand::Forward,
        qualifiers,
        lineage: None,
    }
}

/// `cdr-graft`.
pub fn run(ws: &mut Workspace, vid: ViewId, a: Args) -> Result<Executed, DispatchError> {
    let (text, molecule, donor_name) = ws.with_buffer(vid, |_, b, _| (b.text.clone(), b.molecule, display_name(b)))?;
    if molecule != Molecule::Protein {
        return Err(invalid("cdr-graft works on a protein: translate the DNA first (translate-to-document)"));
    }
    let scheme = match a.scheme.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        None => NumberingScheme::Imgt,
        Some(s) => NumberingScheme::parse(s)
            .ok_or_else(|| invalid(format!("unknown numbering {s:?}: use imgt, kabat, chothia, martin or aho")))?,
    };
    let (start, end) = (a.start.unwrap_or(0), a.end.unwrap_or(text.len()));
    if start >= end || end > text.len() {
        return Err(invalid(format!("the stretch {start}..{end} is not inside a sequence of {} residues", text.len())));
    }
    let params = GraftParams {
        scheme,
        species: a.species.clone().filter(|s| !s.trim().is_empty()).unwrap_or_else(|| "human".to_string()),
        v_gene: a.v_gene.clone(),
        j_gene: a.j_gene.clone(),
        candidates: a.candidates.unwrap_or(5).clamp(1, 50),
        back_mutate: a.back_mutate.clone(),
    };
    let g = graft_cdrs(Germlines::builtin(), &text[start..end], &params).map_err(invalid)?;

    // The graft sits where the donor's domain was, between the residues round it.
    let (d0, d1) = (start + g.domain.0, start + g.domain.1);
    let (prefix, suffix): (&[u8], &[u8]) = if a.no_flanks { (&[], &[]) } else { (&text[..d0], &text[d1..]) };
    let mut sequence = prefix.to_vec();
    sequence.extend_from_slice(&g.grafted);
    sequence.extend_from_slice(suffix);
    let mut donor_sequence = prefix.to_vec();
    donor_sequence.extend_from_slice(&g.donor);
    donor_sequence.extend_from_slice(suffix);
    let shift = prefix.len();
    let chain_word = match g.chain {
        'H' => "heavy",
        'K' => "kappa",
        _ => "lambda",
    };

    let cdrs: Vec<GraftCdrInfo> = g
        .cdrs
        .iter()
        .map(|c| GraftCdrInfo {
            name: c.name.to_string(),
            start: shift + c.start + 1,
            end: shift + c.end,
            sequence: String::from_utf8_lossy(&g.grafted[c.start..c.end]).into_owned(),
        })
        .collect();
    let vernier: Vec<GraftVernierInfo> = g
        .vernier
        .iter()
        .map(|v| GraftVernierInfo {
            label: v.label.clone(),
            position: shift + v.offset + 1,
            imgt: v.imgt.clone(),
            acceptor: (v.acceptor as char).to_string(),
            donor: (v.donor as char).to_string(),
            kept: (v.kept as char).to_string(),
            back_mutation: v.back_mutation(),
            in_cdr: v.in_cdr,
            applied: v.applied,
        })
        .collect();
    let acceptors: Vec<GraftAcceptorInfo> = g
        .acceptors
        .iter()
        .map(|c| GraftAcceptorInfo {
            gene: c.gene.clone(),
            identity: c.identity,
            compared: c.compared,
            vernier_same: c.vernier_same,
            vernier_total: c.vernier_total,
        })
        .collect();

    let name = a
        .name
        .clone()
        .filter(|n| !n.trim().is_empty())
        .unwrap_or_else(|| format!("{donor_name} (grafted)"));
    let mut written = None;
    if let Some(path) = &a.out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        let mut fasta = format!(">{name}\n");
        for chunk in sequence.chunks(70) {
            fasta.push_str(&String::from_utf8_lossy(chunk));
            fasta.push('\n');
        }
        std::fs::write(path, fasta).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
        written = Some(path.display().to_string());
    }

    let mut opened = Vec::new();
    if a.build {
        let mut features: Vec<Feature> = Vec::new();
        let scheme_word = scheme.word();
        for c in &g.cdrs {
            features.push(feature(
                "Region",
                format!("CDR-{}{}", if g.chain == 'H' { 'H' } else { 'L' }, &c.name[3..]),
                shift + c.start..shift + c.end,
                Some(format!("{} CDR ({scheme_word} definition), from the donor", c.name)),
            ));
        }
        for v in &g.vernier {
            // What the equivalent position held before the graft is the donor's residue; every note
            // starts with it, then says what the grafted protein has there now.
            let was = v.donor as char;
            let note = if v.in_cdr {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; inside a CDR in this definition, so it is the donor's {was}",
                    v.label
                )
            } else if v.applied {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; back-mutated, so it is {was} again (the acceptor has {})",
                    v.label, v.acceptor as char
                )
            } else if let Some(bm) = v.back_mutation() {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; now the acceptor's {}. Back-mutation to restore the donor: {bm}",
                    v.label, v.acceptor as char
                )
            } else {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; unchanged (acceptor and donor agree)",
                    v.label
                )
            };
            features.push(feature("Site", format!("Vernier {}", v.label), shift + v.offset..shift + v.offset + 1, Some(note)));
        }
        let ann = Annotations::from_parts(features, Vec::new());
        let new_vid = ws.new_buffer_from(name.clone(), sequence.clone(), Topology::Linear, Molecule::Protein, ann);
        opened.push(new_vid);
    }

    Ok(Executed {
        response: ViewerResponse::CdrGrafted {
            chain: chain_word.to_string(),
            scheme: scheme.word().to_string(),
            donor: donor_name,
            species: g.species.clone(),
            v_gene: g.v_gene.clone(),
            j_gene: g.j_gene.clone(),
            donor_identity: g.donor_identity,
            acceptors,
            cdrs,
            vernier,
            donor_sequence: String::from_utf8_lossy(&donor_sequence).into_owned(),
            sequence: String::from_utf8_lossy(&sequence).into_owned(),
            warnings: g.warnings.clone(),
            built: a.build,
            out: written,
        },
        opened,
        opened_alignments: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Target, ViewerRequest};

    /// A mouse heavy-chain variable domain, with a leader before it and a CH1 start after it.
    fn donor() -> Vec<u8> {
        let g = Germlines::builtin();
        let v = g
            .chain('H')
            .unwrap()
            .v
            .iter()
            .find(|x| x.species == "mouse" && x.gene.starts_with("IGHV1-"))
            .unwrap();
        let mut s = b"MGWSCIILFLVATATGVHS".to_vec();
        s.extend_from_slice(v.sequence());
        s.extend_from_slice(b"GGYDYAMDYWGQGTSVTVSS");
        s.extend_from_slice(b"AKTTPPSVYPLAP");
        s
    }

    fn req(f: impl FnOnce(&mut Args)) -> ViewerRequest {
        let mut a = Args::default();
        f(&mut a);
        ViewerRequest::CdrGraft {
            scheme: a.scheme,
            species: a.species,
            v_gene: a.v_gene,
            j_gene: a.j_gene,
            candidates: a.candidates,
            back_mutate: a.back_mutate,
            start: a.start,
            end: a.end,
            no_flanks: a.no_flanks,
            name: a.name,
            build: a.build,
            out: a.out,
            target: Target::active(),
        }
    }

    fn ws_with(seq: Vec<u8>) -> Workspace {
        let mut ws = Workspace::default();
        ws.new_buffer_as("mouse VH".into(), seq, Topology::Linear, Molecule::Protein);
        ws
    }

    fn run_req(ws: &mut Workspace, r: ViewerRequest) -> Result<Executed, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, r)
    }

    #[test]
    fn a_graft_keeps_the_residues_round_the_domain_and_reports_the_vernier_zone() {
        let seq = donor();
        let mut ws = ws_with(seq.clone());
        let e = run_req(&mut ws, req(|a| a.scheme = Some("kabat".into()))).unwrap();
        let ViewerResponse::CdrGrafted { chain, sequence, donor_sequence, cdrs, vernier, acceptors, v_gene, built, .. } = e.response else {
            panic!()
        };
        assert_eq!(chain, "heavy");
        assert!(!built && e.opened.is_empty(), "a preview opens nothing");
        assert!(sequence.starts_with("MGWSCIILFLVATATGVHS") && sequence.ends_with("AKTTPPSVYPLAP"), "{sequence}");
        assert_eq!(donor_sequence, String::from_utf8(seq).unwrap());
        assert_eq!(sequence.len(), donor_sequence.len());
        assert_eq!(cdrs.len(), 3);
        for c in &cdrs {
            // the CDR positions are into the sequence returned
            assert_eq!(&sequence[c.start - 1..c.end], c.sequence);
            assert_eq!(&donor_sequence[c.start - 1..c.end], c.sequence, "CDRs are the donor's");
        }
        assert!(v_gene.starts_with("IGHV") && acceptors.len() >= 2);
        assert!(vernier.iter().any(|v| v.back_mutation.is_some()));
        let v = vernier.iter().find(|v| v.back_mutation.is_some()).unwrap();
        assert_eq!(&sequence[v.position - 1..v.position], v.kept);
    }

    #[test]
    fn building_opens_a_protein_with_cdr_and_vernier_features_noting_the_back_mutations() {
        let mut ws = ws_with(donor());
        let e = run_req(&mut ws, req(|a| {
            a.scheme = Some("kabat".into());
            a.build = true;
            a.back_mutate = vec!["H71".into()];
        }))
        .unwrap();
        assert_eq!(e.opened.len(), 1);
        let vid = e.opened[0];
        let (name, protein, feats) = {
            let view = ws.view(vid).unwrap();
            let arc = ws.buffers.get(view.buffer_id).unwrap();
            let b = arc.read().unwrap();
            let feats: Vec<(String, String, Option<String>)> = ws
                .buffers
                .annotations(view.buffer_id)
                .unwrap()
                .iter()
                .map(|f| (f.raw_kind.clone(), f.label.clone(), f.qualifiers.get("note").cloned().flatten()))
                .collect();
            (b.name.clone(), b.molecule == Molecule::Protein, feats)
        };
        assert_eq!(name, "mouse VH (grafted)");
        assert!(protein);
        assert_eq!(feats.iter().filter(|f| f.0 == "Region").count(), 3);
        assert!(feats.iter().filter(|f| f.0 == "Site").count() >= 10);
        let h71 = feats.iter().find(|f| f.1 == "Vernier H71").unwrap();
        assert!(h71.2.as_deref().is_some_and(|n| n.contains("back-mutated") || n.contains("agree")), "{h71:?}");
        let h2 = feats.iter().find(|f| f.1 == "Vernier H2").unwrap();
        assert!(h2.2.as_deref().is_some_and(|n| n.contains("Back-mutation to restore the donor") || n.contains("agree")), "{h2:?}");
        // Every Vernier note names the residue the position held before the graft.
        for f in feats.iter().filter(|f| f.0 == "Site") {
            assert!(f.2.as_deref().is_some_and(|n| n.contains(" before the graft")), "{f:?}");
        }
    }

    #[test]
    fn the_choices_flanks_range_and_file_output_and_refusals() {
        let mut ws = ws_with(donor());
        let e = run_req(&mut ws, req(|a| a.no_flanks = true)).unwrap();
        let ViewerResponse::CdrGrafted { sequence, .. } = e.response else { panic!() };
        assert!(sequence.starts_with("QVQL") || sequence.starts_with("QIQL") || sequence.starts_with("EVQL"), "{sequence}");
        assert!(sequence.ends_with("VTVSS"));
        let dir = std::env::temp_dir().join(format!("sf-graft-{}", std::process::id()));
        let path = dir.join("g.fasta");
        let e = run_req(&mut ws, req(|a| a.out = Some(path.clone()))).unwrap();
        let ViewerResponse::CdrGrafted { out, .. } = e.response else { panic!() };
        assert!(out.is_some());
        let fasta = std::fs::read_to_string(&path).unwrap();
        assert!(fasta.starts_with(">mouse VH (grafted)\n"));
        let _ = std::fs::remove_dir_all(&dir);
        // unknown scheme, a stretch outside the sequence, DNA
        assert!(run_req(&mut ws, req(|a| a.scheme = Some("nope".into()))).is_err());
        assert!(run_req(&mut ws, req(|a| a.start = Some(900))).is_err());
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ATGAAAGGG".to_vec(), Topology::Linear);
        assert!(run_req(&mut dna, req(|_| {})).unwrap_err().to_string().contains("protein"));
    }
}
