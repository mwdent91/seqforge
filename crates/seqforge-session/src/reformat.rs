//! The `reformat-info` and `reformat` verbs: give an antibody's constant region another isotype
//! and chosen mutations, as a new document (the engine is `seqforge_bio::reformat_antibody`).
//!
//! Mutations come from the mutation tables' patterns (`LALA`…, the same ones the Mutation
//! Settings dialog edits) and from typed edits (`L234A`, `del447`, `insG264`). Whatever is wrong
//! with them is reported together and nothing is made.

use seqforge_bio::{ReformatEdit, ReformatOptions};
use seqforge_core::{
    Annotations, DispatchError, Feature, FcPatternRow, Location, Molecule, ReformatIsotypeInfo, ReformatRegionInfo,
    Span, Strand, Topology, ViewId, ViewerResponse,
};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// What a protein document is: its text, name, features, and whether it is a protein.
struct Source {
    name: String,
    text: Vec<u8>,
    features: Vec<Feature>,
    protein: bool,
}

fn source_of(ws: &mut Workspace, vid: ViewId) -> Result<Source, DispatchError> {
    ws.with_view_buffer(vid, |_v, buf, ann| Source {
        name: crate::display_name(buf),
        text: buf.text.clone(),
        features: ann.iter().cloned().collect(),
        protein: buf.molecule.is_protein(),
    })
}

fn protein_source(ws: &mut Workspace, vid: ViewId) -> Result<Source, DispatchError> {
    let s = source_of(ws, vid)?;
    if !s.protein {
        return Err(invalid("reformat works on an antibody protein; this document is DNA (translate it first)"));
    }
    Ok(s)
}

/// `reformat-info`: the constant regions in the document, the isotypes it can become and the
/// mutation patterns.
pub fn info(ws: &mut Workspace, vid: ViewId) -> Result<ViewerResponse, DispatchError> {
    let s = protein_source(ws, vid)?;
    let _ = crate::constant_refs::sync(ws);
    let regions = seqforge_bio::constant_regions(&s.text)
        .into_iter()
        .map(|r| ReformatRegionInfo {
            start: r.start,
            end: r.end,
            chain: r.chain.word().to_string(),
            reference: r.reference,
            first_label: r.first_label,
            last_label: r.last_label,
            kind: match r.kind {
                seqforge_bio::ConstantRegionKind::Plain => "plain",
                seqforge_bio::ConstantRegionKind::CrossmabHeavy => "crossmab-heavy",
                seqforge_bio::ConstantRegionKind::CrossmabLight => "crossmab-light",
            }
            .to_string(),
            variable: r.variable.map(String::from),
            spacer: r.spacer_len,
            light_reference: r.light_ref,
            heavy_reference: r.heavy_ref,
        })
        .collect();
    let isotypes = seqforge_bio::constant_references()
        .into_iter()
        .filter(|r| r.via != seqforge_bio::ConstantVia::None)
        .map(|r| ReformatIsotypeInfo { name: r.name, chain: r.chain.word().to_string() })
        .collect();
    let table = crate::mutations::load_table(ws)?;
    let patterns = table
        .patterns
        .iter()
        .map(|p| FcPatternRow { name: p.name.clone(), mutations: p.mutations_text(), description: p.description.clone(), category: p.category.clone() })
        .collect();
    // Whether the chain is put together as a CrossMab (a VH joined to a CL, a VL to a CH1).
    let notes = crate::mutations::compute(seqforge_bio::Germlines::builtin(), &table, &s.text, Some("imgt"), false)
        .map(|f| f.summary.notes)
        .unwrap_or_default();
    Ok(ViewerResponse::ReformatInfo { regions, isotypes, patterns, notes })
}

/// What `reformat` was asked.
pub struct Request {
    pub isotype: String,
    pub patterns: Vec<String>,
    pub mutations: Vec<String>,
    pub region: Option<usize>,
    pub cut_start: Option<usize>,
    pub cut_end: Option<usize>,
    pub replace: Option<String>,
    pub take: Option<String>,
    pub crossmab: bool,
    pub heavy_isotype: Option<String>,
    pub spacer: Option<String>,
    pub name: Option<String>,
    pub check: bool,
}

/// `118-215` as its two EU labels.
fn label_pair(text: &str, what: &str) -> Result<(String, String), String> {
    let mut parts = text.splitn(2, '-');
    match (parts.next(), parts.next()) {
        (Some(a), Some(b)) if !a.trim().is_empty() && !b.trim().is_empty() => Ok((a.trim().to_ascii_uppercase(), b.trim().to_ascii_uppercase())),
        _ => Err(format!("{what} {text:?} is not two EU numbers such as 118-215")),
    }
}

/// The edits a request makes: its patterns' mutations, then the typed ones, each once.
fn edits_of(ws: &Workspace, req: &Request, errors: &mut Vec<String>) -> Vec<ReformatEdit> {
    let mut edits: Vec<ReformatEdit> = Vec::new();
    let push = |e: ReformatEdit, edits: &mut Vec<ReformatEdit>| {
        if !edits.contains(&e) {
            edits.push(e);
        }
    };
    match crate::mutations::load_table(ws) {
        Ok(table) => {
            for name in &req.patterns {
                match table.patterns.iter().find(|p| p.name.eq_ignore_ascii_case(name.trim())) {
                    Some(p) => {
                        for s in &p.mutations {
                            push(
                                ReformatEdit::Sub { label: s.label.to_ascii_uppercase(), from: s.reference, to: s.residue },
                                &mut edits,
                            );
                        }
                    }
                    None => errors.push(format!("no mutation pattern called {name:?} (see `reformat-info`)")),
                }
            }
        }
        Err(e) => errors.push(e.to_string()),
    }
    for text in &req.mutations {
        match seqforge_bio::parse_reformat_edits(text) {
            Ok(list) => {
                for e in list {
                    push(e, &mut edits);
                }
            }
            Err(e) => errors.push(e),
        }
    }
    edits
}

/// A short suffix for the new document's name: the patterns, then typed mutations.
fn suffix(req: &Request) -> String {
    let mut parts: Vec<String> = req.patterns.iter().map(|p| p.trim().to_string()).collect();
    parts.extend(req.mutations.iter().map(|m| m.trim().to_string()));
    let joined = parts.join(" ");
    let short: String = joined.chars().take(40).collect();
    if short.is_empty() {
        String::new()
    } else if short.len() < joined.len() {
        format!(" {short}\u{2026}")
    } else {
        format!(" {short}")
    }
}

/// The features of the original that survive the cut: those wholly before it keep their place,
/// those wholly after it move by how much the length changed; the rest lay over what was replaced.
fn carried(features: &[Feature], len: usize, cut: (usize, usize), delta: isize) -> Vec<Feature> {
    let mut out = Vec::new();
    for f in features {
        let b = f.bounds(len);
        if b.end <= cut.0 {
            out.push(f.clone());
        } else if b.start >= cut.1 {
            let shift = |s: Span| Some(Span::new((s.start as isize + delta).max(0) as usize, s.len));
            if let Some(location) = f.location.map_spans(&shift) {
                let mut moved = f.clone();
                moved.location = location;
                out.push(moved);
            }
        }
    }
    out
}

/// `reformat`: check, or make the new document. Returns the response and the view it opened.
pub fn run(ws: &mut Workspace, vid: ViewId, req: Request) -> Result<(ViewerResponse, Vec<ViewId>), DispatchError> {
    let s = protein_source(ws, vid)?;
    let _ = crate::constant_refs::sync(ws);
    let mut errors = Vec::new();
    let edits = edits_of(ws, &req, &mut errors);
    let region = req.region.map_or(0, |r| r.saturating_sub(1));
    let cut = match (req.cut_start, req.cut_end) {
        (None, None) => None,
        (a, b) => {
            // One end given: the other stays where the constant region puts it.
            let regions = seqforge_bio::constant_regions(&s.text);
            regions.get(region).map(|r| (a.unwrap_or(r.start), b.unwrap_or(r.end)))
        }
    };
    // The pieces to replace and to use, from the CrossMab switch or given outright.
    let mut replace = None;
    let mut take = None;
    for (text, what, slot) in [(&req.replace, "--replace", &mut replace), (&req.take, "--take", &mut take)] {
        if let Some(t) = text {
            match label_pair(t, what) {
                Ok(p) => *slot = Some(p),
                Err(e) => errors.push(e),
            }
        }
    }
    let name = req.name.clone().unwrap_or_else(|| {
        let crossmab = if req.crossmab { " CrossMab" } else { "" };
        format!("{}{crossmab} {}{}", s.name, req.isotype, suffix(&req))
    });
    // The engine runs even when some edits did not parse, so every problem is reported at once.
    let engine =
        seqforge_bio::reformat_antibody(
            &s.text,
            &ReformatOptions {
                region,
                cut,
                replace: replace.as_ref().map(|(a, b)| (a.as_str(), b.as_str())),
                target: &req.isotype,
                take: take.as_ref().map(|(a, b)| (a.as_str(), b.as_str())),
                spacer: req.spacer.as_deref(),
                crossmab: req.crossmab,
                heavy: req.heavy_isotype.as_deref(),
                edits: &edits,
            },
        );
    let result = match (errors.is_empty(), engine) {
        (true, r) => r,
        (false, Ok(_)) => Err(errors),
        (false, Err(mut more)) => {
            errors.append(&mut more);
            Err(errors)
        }
    };
    match result {
        Err(errors) if req.check => Ok((
            ViewerResponse::Reformatted {
                checked: true,
                name,
                isotype: req.isotype,
                cut_start: 0,
                cut_end: 0,
                replaced_first: None,
                replaced_last: None,
                inserted_start: 0,
                inserted_end: 0,
                new_first: None,
                new_last: None,
                mutations: edits.iter().map(ReformatEdit::name).collect(),
                spacer_added: String::new(),
                length: 0,
                errors,
            },
            Vec::new(),
        )),
        Err(errors) => Err(invalid(errors.join("; "))),
        Ok(r) => {
            let response = ViewerResponse::Reformatted {
                checked: req.check,
                name: name.clone(),
                isotype: req.isotype.clone(),
                cut_start: r.cut.0,
                cut_end: r.cut.1,
                replaced_first: r.replaced_first.clone(),
                replaced_last: r.replaced_last.clone(),
                inserted_start: r.inserted.0,
                inserted_end: r.inserted.1,
                new_first: r.new_first.clone(),
                new_last: r.new_last.clone(),
                mutations: r.applied.clone(),
                spacer_added: r.spacer_added.clone(),
                length: r.sequence.len(),
                errors: Vec::new(),
            };
            if req.check {
                return Ok((response, Vec::new()));
            }
            let delta = r.sequence.len() as isize - s.text.len() as isize;
            let mut features = carried(&s.features, s.text.len(), r.cut, delta);
            let mut qualifiers = std::collections::BTreeMap::new();
            // The whole new constant region, spacer included, is one feature: reformatting it again
            // cuts exactly there.
            let mut notes = Vec::new();
            if !r.spacer_added.is_empty() {
                notes.push(format!("spacer {}", r.spacer_added));
            }
            if !r.applied.is_empty() {
                notes.push(format!("mutations: {}", r.applied.join(", ")));
            }
            if !notes.is_empty() {
                qualifiers.insert("note".to_string(), Some(notes.join("; ")));
            }
            let label = if r.crossmab { format!("CrossMab constant region ({})", r.description) } else { r.description.clone() };
            features.push(Feature {
                id: Default::default(),
                location: Location::simple(r.inserted.0..r.inserted.1),
                raw_kind: "region".into(),
                label,
                strand: Strand::Forward,
                qualifiers,
                lineage: None,
            });
            let opened = ws.new_buffer_from(
                name,
                r.sequence,
                Topology::Linear,
                Molecule::Protein,
                Annotations::from_parts(features, Vec::new()),
            );
            Ok((response, vec![opened]))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Target, ViewerRequest};

    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDYWGQGTLVTVSS";

    fn workspace() -> Workspace {
        let c = seqforge_bio::constant_reference("human IgG1").unwrap();
        let mut ws = Workspace::default();
        ws.new_buffer_as("mAb".into(), format!("{VH}{c}").into_bytes(), Topology::Linear, Molecule::Protein);
        ws
    }

    fn reformat(isotype: &str, patterns: &[&str], mutations: &[&str], check: bool) -> ViewerRequest {
        ViewerRequest::Reformat {
            isotype: isotype.into(),
            pattern: patterns.iter().map(|s| s.to_string()).collect(),
            mutation: mutations.iter().map(|s| s.to_string()).collect(),
            region: None,
            cut_start: None,
            cut_end: None,
            replace: None,
            take: None,
            crossmab: false,
            heavy_isotype: None,
            spacer: None,
            name: None,
            check,
            target: Target::active(),
        }
    }

    #[test]
    fn info_lists_the_regions_the_isotypes_and_the_patterns() {
        let mut ws = workspace();
        let r = execute(&mut ws, &mut NullHost::default(), &Bio, ViewerRequest::ReformatInfo { target: Target::active() }).unwrap();
        let ViewerResponse::ReformatInfo { regions, isotypes, patterns, .. } = r.response else { panic!() };
        assert_eq!(regions.len(), 1);
        assert_eq!(regions[0].reference, "human IgG1");
        assert_eq!(regions[0].start, VH.len());
        assert!(isotypes.iter().any(|i| i.name == "human IgG4") && isotypes.iter().any(|i| i.name == "human kappa"));
        assert!(patterns.iter().any(|p| p.name == "LALA"), "{:?}", patterns.iter().map(|p| &p.name).collect::<Vec<_>>());
    }

    #[test]
    fn a_reformat_makes_a_new_document_and_leaves_the_original() {
        let mut ws = workspace();
        let original = ws.active_view.unwrap();
        let before = ws.with_view_buffer(original, |_v, b, _a| b.text.clone()).unwrap();
        let r = execute(&mut ws, &mut NullHost::default(), &Bio, reformat("human IgG1", &["LALA"], &["del447"], false)).unwrap();
        assert_eq!(r.opened.len(), 1, "a new document opened");
        let ViewerResponse::Reformatted { checked, mutations, length, errors, .. } = &r.response else { panic!() };
        assert!(!checked && errors.is_empty());
        assert_eq!(mutations, &["L234A", "L235A", "del447"]);
        let (new_text, features) =
            ws.with_view_buffer(r.opened[0], |_v, b, a| (b.text.clone(), a.iter().count())).unwrap();
        assert_eq!(new_text.len(), *length);
        assert_eq!(new_text.len(), before.len() - 1, "del447 shortened it by one");
        assert_eq!(&new_text[..VH.len()], VH.as_bytes());
        assert!(features >= 1, "the new constant region is annotated");
        // The original is untouched.
        assert_eq!(ws.with_view_buffer(original, |_v, b, _a| b.text.clone()).unwrap(), before);
    }

    /// The user's own CrossMab chains: the constant parts of a CrossMab heavy and light chain,
    /// each starting with its short spacer.
    const HEAVY_C: &str = "SASVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGECDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";
    const LIGHT_C: &str = "SSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSC";
    const VL: &str = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGQGTKVEIK";

    fn crossmab(isotype: &str) -> ViewerRequest {
        match reformat(isotype, &[], &[], false) {
            ViewerRequest::Reformat { isotype, pattern, mutation, region, cut_start, cut_end, replace, take, heavy_isotype, spacer, name, check, target, .. } => {
                ViewerRequest::Reformat { isotype, pattern, mutation, region, cut_start, cut_end, replace, take, crossmab: true, heavy_isotype, spacer, name, check, target }
            }
            _ => unreachable!(),
        }
    }

    fn text_of(ws: &mut Workspace, v: ViewId) -> String {
        String::from_utf8(ws.with_view_buffer(v, |_v, b, _a| b.text.clone()).unwrap()).unwrap()
    }

    /// An ordinary heavy chain and light chain become the CrossMab chains the user works with,
    /// spacers and all: VH + SAS + a kappa CL without its RT + the hinge and Fc, and VL + SS +
    /// CH1 and the upper hinge.
    #[test]
    fn crossmab_makes_the_users_chains_from_ordinary_ones_spacers_included() {
        let mut ws = workspace();
        // A heavy chain needs a light-chain constant region.
        let e = execute(&mut ws, &mut NullHost::default(), &Bio, crossmab("human IgG4")).unwrap_err();
        assert!(e.to_string().contains("light-chain constant region"), "{e}");
        let r = execute(&mut ws, &mut NullHost::default(), &Bio, crossmab("human kappa")).unwrap();
        let ViewerResponse::Reformatted { replaced_first, replaced_last, spacer_added, .. } = &r.response else { panic!() };
        assert_eq!((replaced_first.as_deref(), replaced_last.as_deref()), (Some("118"), Some("447")), "the whole constant region");
        assert_eq!(spacer_added, "SAS");
        assert_eq!(text_of(&mut ws, r.opened[0]), format!("{VH}{HEAVY_C}"));
        // The light chain.
        let kappa = seqforge_bio::constant_reference("human kappa").unwrap();
        let light = ws.new_buffer_as("L".into(), format!("{VL}{kappa}").into_bytes(), Topology::Linear, Molecule::Protein);
        ws.focus_view(light);
        let r = execute(&mut ws, &mut NullHost::default(), &Bio, crossmab("human IgG1")).unwrap();
        let ViewerResponse::Reformatted { spacer_added, .. } = &r.response else { panic!() };
        assert_eq!(spacer_added, "SS");
        assert_eq!(text_of(&mut ws, r.opened[0]), format!("{VL}{LIGHT_C}"));
    }
    /// A lambda VL on the light chain (vanucizumab's design): its lambda CL is replaced by SS +
    /// CH1 and the upper hinge, the same as a kappa light chain.
    #[test]
    fn a_lambda_light_chain_becomes_a_crossmab_light_chain() {
        let vl = "QSVLTQPPSASGTPGQRVTISCSGSSSNIGSNTVNWYQQLPGTAPKLLIYSNNQRPSGVPDRFSGSKSGTSASLAISGLQSEDEADYYCAAWDDSLNGVVFGGGTKLTVL";
        let lambda = seqforge_bio::constant_reference("human lambda 1").unwrap();
        let mut ws = Workspace::default();
        ws.new_buffer_as("L".into(), format!("{vl}{lambda}").into_bytes(), Topology::Linear, Molecule::Protein);
        let r = execute(&mut ws, &mut NullHost::default(), &Bio, crossmab("human IgG1")).unwrap();
        let ViewerResponse::Reformatted { spacer_added, .. } = &r.response else { panic!() };
        assert_eq!(spacer_added, "SS");
        assert_eq!(text_of(&mut ws, r.opened[0]), format!("{vl}{LIGHT_C}"));
    }

    #[test]
    fn problems_refuse_the_reformat_and_a_check_reports_them() {
        let mut ws = workspace();
        let views = ws.views.len();
        // LALA does not fit IgG4's wild type.
        let e = execute(&mut ws, &mut NullHost::default(), &Bio, reformat("human IgG4", &["LALA"], &[], false)).unwrap_err();
        assert!(e.to_string().contains("L234A"), "{e}");
        assert_eq!(ws.views.len(), views, "nothing was made");
        let r = execute(&mut ws, &mut NullHost::default(), &Bio, reformat("human IgG4", &["LALA", "NoSuch"], &["zzz"], true)).unwrap();
        let ViewerResponse::Reformatted { checked, errors, .. } = r.response else { panic!() };
        assert!(checked && errors.len() >= 3, "{errors:?}");
        assert!(r.opened.is_empty());
        // A DNA document is refused.
        ws.new_buffer_as("d".into(), b"ATGC".to_vec(), Topology::Linear, Molecule::Dna);
        assert!(execute(&mut ws, &mut NullHost::default(), &Bio, reformat("human IgG1", &[], &[], true)).is_err());
    }
}
