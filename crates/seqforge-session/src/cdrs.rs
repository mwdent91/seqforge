//! `cdrs`: the CDRs of an antibody document's variable domains under a CDR definition. The
//! definition is a numbering scheme (IMGT, Kabat, Chothia, Martin or AHo), which is what draws
//! the loop boundaries, so the choices are the numbering options'. The numbering is
//! [`crate::numbering::compute`]; this module groups its CDR residues. The Antibody Properties
//! tab calls the same verb.

use seqforge_core::{CdrDomainInfo, CdrInfo, DispatchError, ViewId, ViewerResponse};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The CDRs of every variable domain in `text` under `scheme` (default `imgt`); the scheme as
/// used comes back with them.
pub fn find(text: &[u8], scheme: Option<&str>) -> Result<(String, Vec<CdrDomainInfo>), DispatchError> {
    let scheme = scheme.map_or("imgt".to_string(), |s| s.trim().to_ascii_lowercase());
    let scheme = scheme.strip_suffix("-v").unwrap_or(&scheme).to_string();
    if scheme == "eu" {
        return Err(invalid("EU numbers constant regions and defines no CDRs: use imgt, kabat, chothia, martin or aho"));
    }
    let (stretches, residues) = crate::numbering::compute(text, Some(&scheme), None, None)?;
    let mut domains = Vec::new();
    for (n, s) in stretches.iter().enumerate() {
        if s.kind != "variable" || !s.numbered {
            continue;
        }
        let mut cdrs: Vec<CdrInfo> = Vec::new();
        for r in residues.iter().filter(|r| r.stretch == n && r.region.starts_with("CDR")) {
            match cdrs.last_mut() {
                // The next residue of the CDR just begun (residues come in sequence order).
                Some(c) if c.name == r.region && c.end == r.index => {
                    c.end = r.index + 1;
                    c.last = r.label.clone();
                    c.sequence.push(r.residue);
                }
                _ => cdrs.push(CdrInfo {
                    name: r.region.clone(),
                    start: r.index,
                    end: r.index + 1,
                    first: r.label.clone(),
                    last: r.label.clone(),
                    sequence: r.residue.to_string(),
                }),
            }
        }
        domains.push(CdrDomainInfo {
            chain: s.chain.clone(),
            reference: s.reference.clone(),
            start: s.start,
            end: s.end,
            cdrs,
        });
    }
    Ok((scheme, domains))
}

/// `cdrs`.
pub fn cdrs(ws: &Workspace, vid: ViewId, scheme: Option<String>) -> Result<ViewerResponse, DispatchError> {
    let text = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws.buffers.get(view.buffer_id).ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        if !buf.molecule.is_protein() {
            return Err(invalid("cdrs works on a protein; this document is DNA (translate it first)"));
        }
        buf.text.clone()
    };
    let (scheme, domains) = find(&text, scheme.as_deref())?;
    Ok(ViewerResponse::Cdrs { scheme, domains })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Molecule, Target, Topology, ViewerRequest};

    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";

    fn cdrs_of(text: &str, scheme: Option<&str>) -> Result<(String, Vec<CdrDomainInfo>), DispatchError> {
        let mut ws = Workspace::default();
        ws.new_buffer_as("p".into(), text.as_bytes().to_vec(), Topology::Linear, Molecule::Protein);
        let r = execute(
            &mut ws,
            &mut NullHost::default(),
            &Bio,
            ViewerRequest::Cdrs { scheme: scheme.map(Into::into), target: Target::active() },
        )?
        .response;
        let ViewerResponse::Cdrs { scheme, domains } = r else { panic!() };
        Ok((scheme, domains))
    }

    #[test]
    fn a_heavy_chain_gives_three_cdrs_whose_boundaries_follow_the_definition() {
        let (scheme, d) = cdrs_of(VH, None).unwrap();
        assert_eq!((scheme.as_str(), d.len()), ("imgt", 1));
        let names: Vec<_> = d[0].cdrs.iter().map(|c| c.name.as_str()).collect();
        assert_eq!(names, ["CDR1", "CDR2", "CDR3"]);
        for c in &d[0].cdrs {
            assert_eq!(&VH[c.start..c.end], c.sequence);
        }
        // IMGT CDR3 of this antibody
        assert_eq!(d[0].cdrs[2].sequence, "SRWGGDGFYAMDY");
        // another definition moves the boundaries
        let (_, k) = cdrs_of(VH, Some("kabat")).unwrap();
        assert_eq!(k[0].cdrs[0].sequence, "DTYIH");
        assert_ne!(k[0].cdrs[0].sequence, d[0].cdrs[0].sequence);
        assert_eq!(k[0].cdrs[0].first, "31");
    }

    #[test]
    fn a_bad_definition_dna_and_a_non_antibody_are_handled() {
        assert!(cdrs_of(VH, Some("eu")).is_err());
        assert!(cdrs_of(VH, Some("nonsense")).is_err());
        let (_, none) = cdrs_of("MKTAYIAKQRQISFVKSHFSRQ", None).unwrap();
        assert!(none.is_empty());
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        assert!(
            execute(&mut dna, &mut NullHost::default(), &Bio, ViewerRequest::Cdrs { scheme: None, target: Target::active() })
                .is_err()
        );
    }
}
