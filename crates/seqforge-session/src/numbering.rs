//! `number`: antibody numbering of a protein document. The engine is
//! `seqforge_bio::number_eu`; this module reads the document, checks the scheme and the
//! range, shapes the response and writes the table. The sequence viewer draws the same
//! result (it calls [`compute`]), so the picture and the verb cannot differ.

use std::path::Path;

use seqforge_bio::{Germlines, NumberingScheme};
use seqforge_core::{
    DispatchError, NumberedResidueInfo, NumberingStretchInfo, ViewId, ViewerResponse,
};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The schemes, for the error message.
const SCHEMES: &str =
    "`eu`, `imgt`, `kabat`, `chothia`, `martin` or `aho` (add `-v`, as in `kabat-v`, for the variable domains only)";

/// The numbering of `text` (a protein): the stretches found and every numbered residue.
/// `eu` numbers the constant regions; a variable-domain scheme (`imgt`, `kabat`, `chothia`,
/// `martin`, `aho`) also finds the variable domains and numbers them in that scheme. `start`
/// and `end` limit the stretch numbered (0-based, end exclusive); indices in the result are
/// positions in `text`. A `-v` suffix (`kabat-v`) numbers the variable domains alone.
pub fn compute(
    text: &[u8],
    scheme: Option<&str>,
    start: Option<usize>,
    end: Option<usize>,
) -> Result<(Vec<NumberingStretchInfo>, Vec<NumberedResidueInfo>), DispatchError> {
    compute_with(Germlines::builtin(), text, scheme, start, end)
}

/// [`compute`] against a given set of germlines (the tests use their own).
pub fn compute_with(
    g: &Germlines,
    text: &[u8],
    scheme: Option<&str>,
    start: Option<usize>,
    end: Option<usize>,
) -> Result<(Vec<NumberingStretchInfo>, Vec<NumberedResidueInfo>), DispatchError> {
    let scheme = scheme.map_or("eu".to_string(), |s| s.trim().to_ascii_lowercase());
    // `<scheme>-v`: the variable domains only, with no EU numbering of the constant regions.
    let (scheme, variable_only) = match scheme.strip_suffix("-v") {
        Some(base) => (base.to_string(), true),
        None => (scheme, false),
    };
    if variable_only && scheme == "eu" {
        return Err(invalid("`eu-v` is not a scheme: EU numbers the constant regions, use `imgt-v`, `kabat-v`, `chothia-v`, `martin-v` or `aho-v`"));
    }
    let v_scheme = if scheme == "eu" {
        None
    } else {
        Some(NumberingScheme::parse(&scheme).ok_or_else(|| {
            invalid(format!("unknown numbering scheme {scheme:?}: use {SCHEMES}"))
        })?)
    };
    let (s, e) = (start.unwrap_or(0), end.unwrap_or(text.len()));
    if s > e || e > text.len() {
        return Err(invalid(format!(
            "range {s}..{e} is not inside a protein of {} residues (end exclusive)",
            text.len()
        )));
    }
    let mut work: Vec<u8> = text[s..e].to_vec();
    // (stretch, its numbered residues), in the order found.
    let mut found: Vec<(NumberingStretchInfo, Vec<NumberedResidueInfo>)> = Vec::new();
    let residue_info = |index: usize, label: String, number: u32, insertion: Option<String>, region: &str, differs, stretch| {
        NumberedResidueInfo {
            index,
            residue: text[index].to_ascii_uppercase() as char,
            label,
            number,
            insertion,
            region: region.to_string(),
            differs,
            stretch,
        }
    };
    // Variable domains first; what they used is hidden from the constant-region search.
    if let Some(sc) = v_scheme {
        if g.is_empty() {
            return Err(invalid(
                "the germline table for variable-domain numbering has not been installed                  (run tools/anarci_export.py and copy its output into crates/seqforge-bio/data/anarci)",
            ));
        }
        for d in seqforge_bio::number_variable(g, &work, sc) {
            let info = NumberingStretchInfo {
                chain: d.chain.to_string(),
                reference: d.v_gene.clone(),
                kind: "variable".to_string(),
                species: Some(d.species.clone()),
                j_gene: d.j_gene.clone(),
                start: s + d.start,
                end: s + d.end,
                identity: d.identity,
                aligned: d.residues.len(),
                numbered: true,
            };
            let k = found.len();
            let res = d
                .residues
                .iter()
                .map(|(num, ins, idx, region)| {
                    residue_info(
                        s + idx,
                        format!("{num}{ins}"),
                        *num as u32,
                        (!ins.is_empty()).then(|| ins.clone()),
                        region,
                        None,
                        k,
                    )
                })
                .collect();
            for x in &mut work[d.start..d.end] {
                *x = b'-';
            }
            found.push((info, res));
        }
    }
    let constants = if variable_only { Vec::new() } else { seqforge_bio::number_eu(&work) };
    for st in constants {
        let k = found.len();
        let info = NumberingStretchInfo {
            chain: match st.chain {
                seqforge_bio::AntibodyChain::Heavy => "H",
                seqforge_bio::AntibodyChain::Light => "L",
            }
            .to_string(),
            reference: st.reference.to_string(),
            kind: "constant".to_string(),
            species: None,
            j_gene: None,
            start: s + st.start,
            end: s + st.end,
            identity: st.identity,
            aligned: st.aligned,
            numbered: st.numbered,
        };
        let res = st
            .residues
            .iter()
            .map(|r| {
                residue_info(
                    s + r.index,
                    r.label(),
                    r.number,
                    r.insertion.map(|c| c.to_string()),
                    r.region,
                    r.differs,
                    k,
                )
            })
            .collect();
        found.push((info, res));
    }
    // In sequence order, with each residue pointing at its stretch's new place.
    found.sort_by_key(|(info, _)| info.start);
    let mut infos = Vec::with_capacity(found.len());
    let mut residues = Vec::new();
    for (k, (info, res)) in found.into_iter().enumerate() {
        infos.push(info);
        residues.extend(res.into_iter().map(|mut r| {
            r.stretch = k;
            r
        }));
    }
    Ok((infos, residues))
}

/// The table `--out` writes: one numbered residue per line.
pub fn tsv(stretches: &[NumberingStretchInfo], residues: &[NumberedResidueInfo]) -> String {
    let mut out = String::from("position\tresidue\tnumber\tregion\tvariant_of\tchain\treference\n");
    for r in residues {
        let st = &stretches[r.stretch];
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.index + 1,
            r.residue,
            r.label,
            r.region,
            r.differs.map_or(String::new(), |c| c.to_string()),
            st.chain,
            st.reference
        ));
    }
    out
}

/// `number`.
pub fn number(
    ws: &mut Workspace,
    vid: ViewId,
    scheme: Option<String>,
    start: Option<usize>,
    end: Option<usize>,
    out: Option<&Path>,
) -> Result<ViewerResponse, DispatchError> {
    crate::constant_refs::sync(ws)?;
    let (text, protein) = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws
            .buffers
            .get(view.buffer_id)
            .ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        (buf.text.clone(), buf.molecule.is_protein())
    };
    if !protein {
        return Err(invalid(
            "number works on a protein; this document is DNA (translate it first)",
        ));
    }
    let (stretches, residues) = compute(&text, scheme.as_deref(), start, end)?;
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&stretches, &residues))
            .map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::Numbering {
        scheme: scheme.map_or("eu".to_string(), |s| s.trim().to_ascii_lowercase()),
        stretches,
        residues,
        written: out.map(|p| p.display().to_string()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Molecule, Target, Topology, ViewerRequest};

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn req(scheme: Option<&str>, start: Option<usize>, end: Option<usize>) -> ViewerRequest {
        ViewerRequest::Number {
            scheme: scheme.map(str::to_string),
            start,
            end,
            out: None,
            target: Target::active(),
        }
    }

    /// Human IgG1 CH2 + CH3, with a leader in front.
    const FC: &str = "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";

    fn protein(ws: &mut Workspace, seq: &str) {
        ws.new_buffer_as("fc".into(), seq.as_bytes().to_vec(), Topology::Linear, Molecule::Protein);
    }

    #[test]
    fn a_fusion_is_numbered_from_its_constant_part() {
        let mut ws = Workspace::default();
        let seq = format!("MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQGGGGS{FC}");
        protein(&mut ws, &seq);
        let ViewerResponse::Numbering { scheme, stretches, residues, .. } =
            run(&mut ws, req(None, None, None)).unwrap()
        else {
            panic!()
        };
        assert_eq!(scheme, "eu");
        assert_eq!(stretches.len(), 1);
        assert_eq!((stretches[0].chain.as_str(), stretches[0].reference.as_str()), ("H", "human IgG1"));
        let n297 = residues.iter().find(|r| r.label == "297").unwrap();
        assert_eq!((n297.residue, n297.region.as_str()), ('N', "CH2"));
        assert_eq!(seq.as_bytes()[n297.index], b'N');
        assert_eq!(residues.first().unwrap().label, "231");
        assert_eq!(residues.last().unwrap().label, "447");
        // A range keeps indices in the whole sequence.
        let start = seq.find("APELL").unwrap();
        let ViewerResponse::Numbering { residues: r2, .. } =
            run(&mut ws, req(Some("EU"), Some(start), Some(start + 60))).unwrap()
        else {
            panic!()
        };
        assert!(r2.iter().all(|r| r.index >= start && r.index < start + 60));
    }

    /// A heavy V and J germline as IMGT-gapped strings (position 10 and 73 empty, CDR1 and
    /// CDR2 of 8), as the export would hold them.
    fn germline_json() -> String {
        let put = |g: &mut Vec<u8>, ids: &[i32], text: &str| {
            for (id, c) in ids.iter().zip(text.bytes()) {
                g[(*id - 1) as usize] = c;
            }
        };
        let r = |a: i32, b: i32| (a..=b).collect::<Vec<_>>();
        let mut v = vec![b'-'; 128];
        let mut fr1 = r(1, 9);
        fr1.extend(r(11, 26));
        put(&mut v, &fr1, "EVQLVESGGGLVQPGGSLRLSCAAS");
        put(&mut v, &[27, 28, 29, 30, 35, 36, 37, 38], "GFTFSSYA");
        put(&mut v, &r(39, 55), "MSWVRQAPGKGLEWVSA");
        put(&mut v, &[56, 57, 58, 59, 62, 63, 64, 65], "ISGSGGST");
        let mut fr3 = r(66, 72);
        fr3.extend(r(74, 104));
        put(&mut v, &fr3, "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC");
        let mut j = vec![b'-'; 128];
        put(&mut j, &r(118, 128), "WGQGTLVTVSS");
        format!(
            r#"{{"V":{{"H":{{"human":{{"T1*01":"{}"}}}}}},"J":{{"H":{{"human":{{"J1*01":"{}"}}}}}}}}"#,
            String::from_utf8(v).unwrap(),
            String::from_utf8(j).unwrap()
        )
    }

    #[test]
    fn variable_domains_are_numbered_with_the_constant_regions_in_eu() {
        let g = Germlines::from_json(&germline_json()).unwrap();
        // A heavy chain: VH, then CH2-CH3 of IgG1 (the CH1/hinge are left out).
        let vh = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDYYGMDVWGQGTLVTVSS";
        let text = format!("{vh}{FC}");
        let kabat = compute_with(&g, text.as_bytes(), Some("kabat"), None, None).unwrap();
        let (stretches, residues) = kabat;
        assert_eq!(stretches.len(), 2, "{stretches:?}");
        assert_eq!((stretches[0].kind.as_str(), stretches[0].chain.as_str()), ("variable", "H"));
        assert_eq!(stretches[0].species.as_deref(), Some("human"));
        assert_eq!(stretches[0].j_gene.as_deref(), Some("J1*01"));
        assert_eq!(stretches[1].kind, "constant");
        assert_eq!((stretches[0].start, stretches[0].end), (0, vh.len()));
        // Kabat: Cys 22, Trp 36, Cys 92 in the variable domain; N297 in the constant one.
        let at = |label: &str, k: usize| residues.iter().find(|r| r.label == label && r.stretch == k);
        assert_eq!(at("22", 0).map(|r| r.residue), Some('C'));
        assert_eq!(at("36", 0).map(|r| r.residue), Some('W'));
        assert_eq!(at("92", 0).map(|r| r.residue), Some('C'));
        assert_eq!(at("297", 1).map(|r| r.residue), Some('N'));
        assert_eq!(residues.iter().find(|r| r.label == "36").map(|r| r.region.as_str()), Some("FR2"));
        // Residues point at the right stretch, in sequence order.
        assert!(residues.windows(2).all(|w| w[0].index < w[1].index));
        // EU alone leaves the variable domain alone.
        let (st, _) = compute_with(&g, text.as_bytes(), Some("eu"), None, None).unwrap();
        assert!(st.iter().all(|s| s.kind == "constant"));
        // `-v` numbers the variable domain alone.
        let (st, _) = compute_with(&g, text.as_bytes(), Some("kabat-v"), None, None).unwrap();
        assert!(st.len() == 1 && st[0].kind == "variable", "{st:?}");
        assert!(compute_with(&g, text.as_bytes(), Some("eu-v"), None, None).is_err());
        // IMGT puts the Trp at 41.
        let (_, imgt) = compute_with(&g, text.as_bytes(), Some("imgt"), None, None).unwrap();
        assert_eq!(imgt.iter().find(|r| r.label == "41").map(|r| r.residue), Some('W'));
    }

    #[test]
    fn schemes_and_documents_are_checked() {
        let mut ws = Workspace::default();
        protein(&mut ws, FC);
        // A variable-domain scheme needs the germline table, which is installed separately;
        // with it missing the verb says so rather than numbering nothing.
        let r = run(&mut ws, req(Some("imgt"), None, None));
        if Germlines::builtin().is_empty() {
            assert!(r.unwrap_err().to_string().contains("germline"), "message");
        } else {
            assert!(r.is_ok());
        }
        let bad = run(&mut ws, req(Some("nonsense"), None, None)).unwrap_err().to_string();
        assert!(bad.contains("kabat"), "{bad}");
        assert!(run(&mut ws, req(None, Some(10), Some(5))).is_err());
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        assert!(run(&mut dna, req(None, None, None)).is_err());
        // Nothing antibody-like: no stretches, not an error.
        let mut other = Workspace::default();
        protein(&mut other, "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ");
        let ViewerResponse::Numbering { stretches, residues, .. } =
            run(&mut other, req(None, None, None)).unwrap()
        else {
            panic!()
        };
        assert!(stretches.is_empty() && residues.is_empty());
    }

    #[test]
    fn the_table_is_written_on_request() {
        let mut ws = Workspace::default();
        protein(&mut ws, FC);
        let path = std::env::temp_dir().join(format!("seqforge-number-{}.tsv", std::process::id()));
        let r = ViewerRequest::Number {
            scheme: None,
            start: None,
            end: None,
            out: Some(path.clone()),
            target: Target::active(),
        };
        run(&mut ws, r).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("position\tresidue\tnumber\tregion"));
        assert!(text.contains("\tN\t297\tCH2\t"));
        let _ = std::fs::remove_file(&path);
    }
}
