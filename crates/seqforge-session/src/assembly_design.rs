//! `assembly-design`: plan, preview and build an assembly from parts.
//!
//! The parts are given in joining order, backbone first. Each is a whole sequence, a digested
//! piece, or a PCR product whose **primers are designed here with the tails the method needs**:
//!
//! * **Restriction digest and ligation**: each PCR end gets its enzyme's site, so the product
//!   cuts to compatible sticky ends;
//! * **Golden Gate**: each PCR end gets the Type IIs enzyme's site and the overhang of its
//!   junction (a digested part fixes its own; the others are chosen for the best-scoring set,
//!   or typed);
//! * **Gibson**: each PCR end gets homology to its neighbour. Two neighbouring PCR parts share
//!   the overlap between them (half each); a PCR part next to a part that cannot take a tail
//!   carries all of it. The overlap is at least the minimum asked for, made longer (up to
//!   [`OVERLAP_MAX`]) until it melts at [`OVERLAP_TM`] or more.
//!
//! Every part becomes a piece with its true ends, then the same join engines the assembly
//! workbench uses join them, so what is previewed is what is built. Building also adds the
//! designed primers to the source documents and opens the product as a new document. A
//! preview changes nothing in the session.

use seqforge_bio::{
    DesignedPrimer, FidelityDataset, JoinProbe, PrimerDesignParams, SitePattern, dataset_for_enzyme, design_primers,
    digest_fragments, enzyme_catalog, enzyme_cuts, gibson_overlap, harvest_junction_overhangs, join_fragments,
    junction_fidelity, probe_join, restriction_tail, reverse_complement,
};
use seqforge_core::document::{Lineage, LineageOp};
use seqforge_core::{
    Annotations, AssemblyJunctionInfo, AssemblyPartInfo, AssemblyProductInfo, DesignedPrimerInfo,
    DispatchError, End, Fragment, JoinKind, MethylContext, OverhangSide, PartialPolicy, Primer, Span,
    Strand, Topology, TopologyIntent, ViewId, ViewerResponse, transport,
};

use crate::execute::Executed;
use crate::workspace::{Workspace, display_name};

/// The longest Gibson overlap the design makes, in bases.
const OVERLAP_MAX: usize = 40;

/// The Tm an overlap should reach (degrees C), the NEB guidance for Gibson overlaps.
const OVERLAP_TM: f64 = 50.0;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// `assembly-design` arguments, after the request is unpacked.
#[derive(Debug, Clone, Default)]
pub struct Spec {
    pub method: String,
    pub parts: Vec<String>,
    pub enzymes: Option<String>,
    pub overhangs: Option<String>,
    pub min_overlap: Option<usize>,
    pub topology: String,
    pub primer_tm: Option<f64>,
    pub name: Option<String>,
    pub build: bool,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Method {
    Ligate,
    GoldenGate,
    Gibson,
}

/// How a part is made.
#[derive(Debug, Clone)]
enum How {
    /// The sequence as it is.
    Whole,
    /// A digest of the source, `five..three`.
    Digest { five: String, three: String },
    /// A PCR of `region` (0-based, half-open; `None` = all of it), cut afterwards with
    /// `enzymes` when given (ligation).
    Pcr { region: Option<(usize, usize)>, enzymes: Option<(String, String)> },
}

/// Where a part's sequence lives.
enum Origin {
    View(ViewId),
    File(std::path::PathBuf),
}

struct Source {
    name: String,
    text: Vec<u8>,
    circular: bool,
    ann: Annotations,
    origin: Origin,
}

/// The designed PCR of a part.
struct Pcr {
    fwd: DesignedPrimer,
    rev: DesignedPrimer,
    /// The stretch between the primers: `text[core.0..core.1]`.
    core: (usize, usize),
    /// What the forward primer carries 5' of its annealing part, as it stands in the oligo.
    fwd_tail: Vec<u8>,
    /// What the reverse primer carries, as it stands in the oligo (the reverse complement of
    /// what it adds to the top strand).
    rev_tail: Vec<u8>,
}

struct Part {
    source: Source,
    how: How,
    pcr: Option<Pcr>,
    /// What this part joins as, with its true ends.
    fragment: Option<Fragment>,
}

fn method_of(s: &str) -> Result<Method, DispatchError> {
    match s.trim().to_ascii_lowercase().as_str() {
        "ligate" | "ligation" | "restriction" => Ok(Method::Ligate),
        "golden-gate" | "golden_gate" | "gg" => Ok(Method::GoldenGate),
        "gibson" => Ok(Method::Gibson),
        other => Err(invalid(format!("unknown method {other:?}: use ligate, golden-gate or gibson"))),
    }
}

fn parse_span(s: &str) -> Result<(String, String), DispatchError> {
    let s = s.trim();
    let (a, b) = match s.split_once("..") {
        Some((a, b)) => (a.trim(), b.trim()),
        None => (s, s),
    };
    if a.is_empty() || b.is_empty() {
        return Err(invalid(format!("cannot read the digest {s:?}: use ENZ or ENZ1..ENZ2")));
    }
    for e in [a, b] {
        if SitePattern::for_enzyme_name(e).is_none() {
            return Err(invalid(format!("{e:?} is not a restriction enzyme SeqForge knows")));
        }
    }
    Ok((a.to_string(), b.to_string()))
}

/// `SOURCE[@HOW]`.
fn parse_part(token: &str) -> Result<(String, How), DispatchError> {
    let (source, how) = match token.rsplit_once('@') {
        Some((s, h)) if !s.trim().is_empty() => (s.trim(), h.trim()),
        _ => (token.trim(), "whole"),
    };
    if source.is_empty() {
        return Err(invalid(format!("empty source in part {token:?}")));
    }
    let lower = how.to_ascii_lowercase();
    let how = if lower.is_empty() || lower == "whole" || lower == "as-is" || lower == "asis" {
        How::Whole
    } else if lower.starts_with("pcr") {
        let rest = how[3..].trim();
        let rest = if rest.is_empty() {
            ""
        } else {
            rest.strip_prefix(':')
                .ok_or_else(|| invalid(format!("cannot read {how:?}: use pcr or pcr:START-END")))?
        };
        let (region, enzymes) = match rest.split_once('+') {
            Some((r, e)) => (r.trim(), Some(e)),
            None => (rest.trim(), None),
        };
        let region = if region.is_empty() {
            None
        } else {
            let (a, b) = region
                .split_once('-')
                .and_then(|(a, b)| Some((a.trim().parse::<usize>().ok()?, b.trim().parse::<usize>().ok()?)))
                .filter(|(a, b)| *a >= 1 && a <= b)
                .ok_or_else(|| invalid(format!("cannot read the PCR region {region:?}: use START-END from 1, such as 101-900")))?;
            Some((a - 1, b))
        };
        let enzymes = enzymes.map(parse_span).transpose()?;
        How::Pcr { region, enzymes }
    } else {
        let (five, three) = parse_span(how)?;
        How::Digest { five, three }
    };
    Ok((source.to_string(), how))
}

fn describe(how: &How) -> String {
    match how {
        How::Whole => "whole".to_string(),
        How::Digest { five, three } => format!("digest {five}..{three}"),
        How::Pcr { region, enzymes } => {
            let r = region.map_or(String::new(), |(a, b)| format!(" {}-{}", a + 1, b));
            match enzymes {
                Some((a, b)) => format!("PCR{r}, cut {a}..{b}"),
                None => format!("PCR{r}"),
            }
        }
    }
}

fn end_text(e: &End) -> String {
    match e {
        End::Blunt => "blunt".to_string(),
        End::Overhang { side, seq } => format!(
            "{} {}",
            if matches!(side, OverhangSide::FivePrime) { "5'" } else { "3'" },
            String::from_utf8_lossy(seq)
        ),
    }
}

fn tm_gc(seq: &[u8]) -> (Option<f64>, f64) {
    let s = String::from_utf8_lossy(seq).into_owned();
    (seqforge_bio::tm(&s).ok(), seqforge_bio::gc(&s))
}

/// The source a part names: `buffer:<n>`, an open document's name, or a file.
fn resolve(ws: &Workspace, token: &str) -> Result<Source, DispatchError> {
    let from_view = |vid: ViewId| -> Result<Source, DispatchError> {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws.buffers.get(view.buffer_id).ok_or(DispatchError::ViewNotFound(vid))?;
        let b = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        if b.molecule.is_protein() {
            return Err(invalid(format!("{} is a protein: assemblies are built from DNA", display_name(&b))));
        }
        Ok(Source {
            name: display_name(&b),
            text: b.text.clone(),
            circular: b.is_circular(),
            ann: ws.buffers.annotations(view.buffer_id).cloned().unwrap_or_default(),
            origin: Origin::View(vid),
        })
    };
    if let Some(handle) = token.strip_prefix("buffer:") {
        let id: u64 = handle.trim().parse().map_err(|_| invalid(format!("bad buffer handle {token:?}")))?;
        let vid = ws
            .views
            .values()
            .find(|v| v.buffer_id.0 == id)
            .map(|v| v.id)
            .ok_or_else(|| invalid(format!("buffer {id} is not open")))?;
        return from_view(vid);
    }
    let by_name = ws.views.values().find_map(|v| {
        let arc = ws.buffers.get(v.buffer_id)?;
        let b = arc.read().ok()?;
        let n = display_name(&b);
        let stem = std::path::Path::new(&n).file_stem().map(|s| s.to_string_lossy().into_owned());
        (n.eq_ignore_ascii_case(token) || stem.is_some_and(|s| s.eq_ignore_ascii_case(token))).then_some(v.id)
    });
    if let Some(vid) = by_name {
        return from_view(vid);
    }
    let path = std::path::PathBuf::from(token);
    if let Some(vid) = ws.find_view_for_path(&path) {
        return from_view(vid);
    }
    let doc = seqforge_bio::load(&path).map_err(|e| invalid(format!("{token}: {e}")))?;
    if doc.molecule.is_protein() {
        return Err(invalid(format!("{token} is a protein: assemblies are built from DNA")));
    }
    let name = path
        .file_name()
        .map_or_else(|| doc.name.clone(), |n| n.to_string_lossy().into_owned());
    Ok(Source {
        name,
        text: doc.sequence,
        circular: matches!(doc.topology, Topology::Circular),
        ann: Annotations::from_parts(doc.features, doc.primers),
        origin: Origin::File(path),
    })
}

/// The digest fragment `five..three` of `text`: the one cut by those enzymes at its two ends;
/// with several, the largest when `prefer_largest` (a backbone), else it is an error.
fn pick_digest(
    text: &[u8],
    ann: &Annotations,
    circular: bool,
    five: &str,
    three: &str,
    name: &str,
    prefer_largest: bool,
) -> Result<Fragment, DispatchError> {
    let mut names: Vec<&str> = vec![five];
    if !three.eq_ignore_ascii_case(five) {
        names.push(three);
    }
    let (frags, _) = digest_fragments(text, ann, &names, circular, name, &MethylContext::default());
    if frags.is_empty() {
        return Err(invalid(format!("{five}..{three} does not cut {name}")));
    }
    let matching: Vec<&Fragment> = frags
        .iter()
        .filter(|f| {
            f.left_cut_by().is_some_and(|e| e.eq_ignore_ascii_case(five))
                && f.right_cut_by().is_some_and(|e| e.eq_ignore_ascii_case(three))
        })
        .collect();
    let pool: Vec<&Fragment> = if matching.is_empty() { frags.iter().collect() } else { matching };
    if pool.len() == 1 || prefer_largest {
        return Ok((*pool.iter().max_by_key(|f| f.len()).expect("non-empty")).clone());
    }
    Err(invalid(format!(
        "{five}..{three} cuts {name} into {} possible pieces: use a digest that gives one, or a PCR part",
        pool.len()
    )))
}

fn first_k(b: &[u8], k: usize) -> Vec<u8> {
    b[..k.min(b.len())].to_vec()
}

fn last_k(b: &[u8], k: usize) -> Vec<u8> {
    b[b.len().saturating_sub(k)..].to_vec()
}

/// The overhangs tried for Golden Gate: not their own reverse complement, no run of three.
fn overhang_candidates(len: usize) -> Vec<Vec<u8>> {
    let total = 4usize.pow(len as u32);
    (0..total)
        .map(|mut n| {
            let mut v = vec![b'A'; len];
            for slot in v.iter_mut().rev() {
                *slot = b"ACGT"[n % 4];
                n /= 4;
            }
            v
        })
        .filter(|v| *v != reverse_complement(v))
        .filter(|v| !v.windows(3).any(|w| w[0] == w[1] && w[1] == w[2]))
        .collect()
}

fn whole_fragment(src: &Source) -> Fragment {
    let len = src.text.len();
    let slice = transport::extract(&src.text, &src.ann, Span::full(len), PartialPolicy::TruncatePartials, &src.name);
    Fragment {
        slice,
        left: End::Blunt,
        right: End::Blunt,
        topology: if src.circular { Topology::Circular } else { Topology::Linear },
        lineage: Lineage { source_doc: src.name.clone(), source_range: 0..len, op: LineageOp::Extract },
    }
}

fn amplicon_fragment(bytes: &[u8], ann: &Annotations, name: &str) -> Fragment {
    let slice = transport::extract(bytes, ann, Span::full(bytes.len()), PartialPolicy::TruncatePartials, name);
    Fragment {
        slice,
        left: End::Blunt,
        right: End::Blunt,
        topology: Topology::Linear,
        lineage: Lineage { source_doc: name.to_string(), source_range: 0..bytes.len(), op: LineageOp::Extract },
    }
}

/// Design the parts of an assembly and (with `spec.build`) build it.
pub fn design(ws: &mut Workspace, spec: Spec) -> Result<Executed, DispatchError> {
    let method = method_of(&spec.method)?;
    if spec.parts.len() < 2 {
        return Err(invalid("an assembly needs at least two parts: the backbone and an insert"));
    }
    let circular = !spec.topology.trim().eq_ignore_ascii_case("linear");
    let n = spec.parts.len();
    let mut warnings: Vec<String> = Vec::new();

    // ── Resolve the parts ──────────────────────────────────────────────────
    let mut parts: Vec<Part> = Vec::new();
    for token in &spec.parts {
        let (src_tok, how) = parse_part(token)?;
        let source = resolve(ws, &src_tok)?;
        if method == Method::Ligate {
            if let How::Pcr { enzymes: None, .. } = &how {
                return Err(invalid(format!(
                    "{}: a PCR part of a ligation needs its enzymes: pcr:START-END+ENZ1..ENZ2",
                    source.name
                )));
            }
        }
        parts.push(Part { source, how, pcr: None, fragment: None });
    }

    let gg_enzyme: String = spec
        .enzymes
        .as_deref()
        .and_then(|e| e.split(|c: char| c == ',' || c.is_whitespace()).find(|t| !t.is_empty()))
        .unwrap_or("BsaI")
        .to_string();
    if method == Method::GoldenGate && SitePattern::for_enzyme_name(&gg_enzyme).is_none() {
        return Err(invalid(format!("{gg_enzyme:?} is not a restriction enzyme SeqForge knows")));
    }
    let join_min = spec.min_overlap.unwrap_or(20).clamp(8, OVERLAP_MAX);
    let primer_tm = spec.primer_tm.unwrap_or(60.0);
    let engine = PrimerDesignParams {
        tm_min: primer_tm - 3.0,
        tm_opt: primer_tm,
        tm_max: primer_tm + 4.0,
        alternatives: 1,
        ..PrimerDesignParams::default()
    };

    // ── The annealing primers of every PCR part ────────────────────────────
    for p in &mut parts {
        let How::Pcr { region, .. } = &p.how else { continue };
        let (s, e) = region.unwrap_or((0, p.source.text.len()));
        if e > p.source.text.len() {
            return Err(invalid(format!(
                "{}: the region ends at {e}, past the sequence ({} bases)",
                p.source.name,
                p.source.text.len()
            )));
        }
        let mut found = Err(String::new());
        for slack in [0usize, 10, 25, 50] {
            found = design_primers(&p.source.text, s, e, &[], &PrimerDesignParams { slack, ..engine.clone() });
            if found.is_ok() {
                break;
            }
        }
        let sets = found.map_err(|m| invalid(format!("{}: {m}", p.source.name)))?;
        let (fwd, rev) = (sets[0].primers[0].clone(), sets[0].primers[1].clone());
        let core = (fwd.start, rev.end);
        if core != (s, e) {
            warnings.push(format!(
                "{}: no primer fit at the exact ends, so the PCR runs {}-{} instead of {}-{}",
                p.source.name,
                core.0 + 1,
                core.1,
                s + 1,
                e
            ));
        }
        p.pcr = Some(Pcr { fwd, rev, core, fwd_tail: Vec::new(), rev_tail: Vec::new() });
    }

    // ── What the neighbours see at each part's ends, before any tail ───────
    let mut core_bytes: Vec<Vec<u8>> = Vec::new();
    let mut fixed_ends: Vec<Option<(End, End)>> = vec![None; n];
    for (i, p) in parts.iter().enumerate() {
        match &p.how {
            How::Whole => {
                if p.source.circular {
                    return Err(invalid(format!(
                        "{} is circular: cut it (`@ENZ`) or amplify it (`@pcr`) to use it as a part",
                        p.source.name
                    )));
                }
                core_bytes.push(p.source.text.clone());
            }
            How::Digest { five, three } => {
                let f = pick_digest(&p.source.text, &p.source.ann, p.source.circular, five, three, &p.source.name, i == 0)?;
                if f.topology != Topology::Linear {
                    return Err(invalid(format!("{}: the digest {five}..{three} leaves a circle: it must cut", p.source.name)));
                }
                fixed_ends[i] = Some((f.left.clone(), f.right.clone()));
                core_bytes.push(f.bytes().to_vec());
            }
            How::Pcr { .. } => {
                let c = p.pcr.as_ref().expect("designed").core;
                core_bytes.push(p.source.text[c.0..c.1].to_vec());
            }
        }
    }

    // ── Junctions: overhangs, overlaps and the tails that make them ────────
    let junctions_n = if circular { n } else { n - 1 };
    let name_of = |i: usize, parts: &[Part]| parts[i % n].source.name.clone();
    // The junction a part's left end faces, and its right end faces.
    let into = |i: usize| -> Option<usize> {
        if i > 0 { Some(i - 1) } else if circular { Some(junctions_n - 1) } else { None }
    };
    let out_of = |i: usize| -> Option<usize> { (i < junctions_n).then_some(i) };
    let mut junctions: Vec<AssemblyJunctionInfo> = Vec::new();
    let mut fidelity: Option<f64> = None;

    match method {
        Method::Gibson => {
            let mut left_ext: Vec<Vec<u8>> = vec![Vec::new(); n];
            let mut right_ext: Vec<Vec<u8>> = vec![Vec::new(); n];
            for j in 0..junctions_n {
                let (a, b) = (j, (j + 1) % n);
                let (a_pcr, b_pcr) = (parts[a].pcr.is_some(), parts[b].pcr.is_some());
                let (a3, b5) = (&core_bytes[a], &core_bytes[b]);
                // The overlap of length `l` for this pair of neighbours, with how much of a's end
                // goes on b's start and how much of b's start on a's end.
                let shape = |l: usize| -> (Vec<u8>, usize, usize) {
                    match (a_pcr, b_pcr) {
                        (true, true) => (
                            [last_k(a3, l / 2), first_k(b5, l - l / 2)].concat(),
                            l / 2,
                            l - l / 2,
                        ),
                        (false, true) => (last_k(a3, l), l, 0),
                        _ => (first_k(b5, l), 0, l),
                    }
                };
                let (o, note): (Vec<u8>, String) = if !a_pcr && !b_pcr {
                    // Neither end takes a primer: the overlap is what is already there.
                    match gibson_overlap(a3, b5, join_min) {
                        Some(k) => (last_k(a3, k), String::new()),
                        None => (
                            Vec::new(),
                            format!("these two ends share no overlap of at least {join_min} bases: amplify one of them with a PCR part"),
                        ),
                    }
                } else {
                    // The shortest overlap, at least the minimum, that melts warm enough; failing
                    // that, the longest allowed.
                    let warm = |l: usize| tm_gc(&shape(l).0).0.is_some_and(|t| t >= OVERLAP_TM);
                    let l = (join_min..=OVERLAP_MAX).find(|&l| warm(l)).unwrap_or(OVERLAP_MAX);
                    let (o, from_a, from_b) = shape(l);
                    if b_pcr {
                        left_ext[b] = last_k(a3, from_a);
                    }
                    if a_pcr {
                        right_ext[a] = first_k(b5, from_b);
                    }
                    let note = if warm(l) {
                        String::new()
                    } else {
                        format!(
                            "the overlap melts at only {:.0} degrees C even at {OVERLAP_MAX} bases",
                            tm_gc(&o).0.unwrap_or(0.0)
                        )
                    };
                    (o, note)
                };
                let (tm, gc) = if o.is_empty() { (None, 0.0) } else { tm_gc(&o) };
                junctions.push(AssemblyJunctionInfo {
                    from: name_of(a, &parts),
                    to: name_of(b, &parts),
                    kind: "overlap".into(),
                    sequence: String::from_utf8_lossy(&o).into_owned(),
                    len: o.len(),
                    tm,
                    gc: (!o.is_empty()).then_some(gc),
                    fidelity: None,
                    ok: !o.is_empty(),
                    note,
                });
            }
            for (i, p) in parts.iter_mut().enumerate() {
                if let Some(c) = &mut p.pcr {
                    c.fwd_tail = std::mem::take(&mut left_ext[i]);
                    c.rev_tail = reverse_complement(&right_ext[i]);
                }
            }
        }
        Method::GoldenGate => {
            let info = enzyme_catalog().into_iter().find(|e| e.name.eq_ignore_ascii_case(&gg_enzyme));
            let len = info.as_ref().and_then(|s| s.overhang_len).unwrap_or(4) as usize;
            if len == 0 {
                return Err(invalid(format!(
                    "{gg_enzyme} leaves no overhang: Golden Gate needs a Type IIs enzyme that does"
                )));
            }
            // Fixed by the digested parts' own ends; typed by the user; the rest chosen.
            let mut oh: Vec<Option<Vec<u8>>> = vec![None; junctions_n];
            for (i, fe) in fixed_ends.iter().enumerate() {
                let Some((left, right)) = fe else { continue };
                if let (Some(j), End::Overhang { seq, .. }) = (into(i), left) {
                    oh[j].get_or_insert_with(|| seq.clone());
                }
                if let (Some(j), End::Overhang { seq, .. }) = (out_of(i), right) {
                    oh[j].get_or_insert_with(|| reverse_complement(seq));
                }
            }
            if let Some(text) = spec.overhangs.as_deref() {
                let given: Vec<&str> = text.split(',').collect();
                if given.len() > junctions_n {
                    return Err(invalid(format!("{} overhangs given for {junctions_n} junctions", given.len())));
                }
                for (j, t) in given.iter().enumerate() {
                    let t = t.trim().to_ascii_uppercase();
                    if t.is_empty() {
                        continue;
                    }
                    if t.len() != len || !t.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
                        return Err(invalid(format!("overhang {t:?}: {gg_enzyme} leaves {len} bases (A, C, G, T)")));
                    }
                    oh[j] = Some(t.into_bytes());
                }
            }
            let dataset = dataset_for_enzyme(&gg_enzyme).unwrap_or(FidelityDataset::BsaI);
            let mut chosen: Vec<Vec<u8>> = oh.iter().flatten().cloned().collect();
            let candidates = overhang_candidates(len);
            for slot in oh.iter_mut().filter(|s| s.is_none()) {
                let used = |c: &[u8], set: &[Vec<u8>]| set.iter().any(|x| x == c || *x == reverse_complement(c));
                let mut best: Option<(f64, Vec<u8>)> = None;
                for c in candidates.iter().filter(|c| !used(c, &chosen)) {
                    let mut trial: Vec<&[u8]> = chosen.iter().map(Vec::as_slice).collect();
                    trial.push(c);
                    let f = junction_fidelity(&trial, dataset).set_fidelity.unwrap_or(0.0);
                    if best.as_ref().is_none_or(|(bf, _)| f > *bf) {
                        best = Some((f, c.clone()));
                    }
                }
                let pick = best.map(|(_, c)| c).ok_or_else(|| invalid("no overhang is left to choose"))?;
                chosen.push(pick.clone());
                *slot = Some(pick);
            }
            let overhangs: Vec<Vec<u8>> = oh.into_iter().flatten().collect();
            let refs: Vec<&[u8]> = overhangs.iter().map(Vec::as_slice).collect();
            let report = junction_fidelity(&refs, dataset);
            fidelity = report.set_fidelity;
            for (j, o) in overhangs.iter().enumerate() {
                let score = report.junctions.get(j).map(|s| s.fidelity);
                junctions.push(AssemblyJunctionInfo {
                    from: name_of(j, &parts),
                    to: name_of(j + 1, &parts),
                    kind: "overhang".into(),
                    sequence: String::from_utf8_lossy(o).into_owned(),
                    len: o.len(),
                    tm: None,
                    gc: None,
                    fidelity: score,
                    ok: true,
                    note: if score.is_some_and(|s| s < 0.9) { "this overhang can mis-ligate".to_string() } else { String::new() },
                });
            }
            // Tails: the enzyme's site and the junction's overhang on each PCR end.
            for (i, p) in parts.iter_mut().enumerate() {
                let Some(c) = &mut p.pcr else { continue };
                let name = p.source.name.clone();
                if let Some(j) = into(i) {
                    c.fwd_tail = restriction_tail(&gg_enzyme, Some(&String::from_utf8_lossy(&overhangs[j])), None)
                        .map_err(|e| invalid(format!("{name}: {e}")))?
                        .into_bytes();
                }
                if let Some(j) = out_of(i) {
                    let o = String::from_utf8_lossy(&reverse_complement(&overhangs[j])).into_owned();
                    c.rev_tail = restriction_tail(&gg_enzyme, Some(&o), None)
                        .map_err(|e| invalid(format!("{name}: {e}")))?
                        .into_bytes();
                }
                if enzyme_cuts(&p.source.text[c.core.0..c.core.1], &gg_enzyme, false) {
                    warnings.push(format!(
                        "{name} contains a {gg_enzyme} site inside the amplified region: it would be cut in the reaction"
                    ));
                }
            }
        }
        Method::Ligate => {
            for p in &mut parts {
                let How::Pcr { enzymes: Some((a, b)), .. } = &p.how else { continue };
                let c = p.pcr.as_mut().expect("designed");
                let name = p.source.name.clone();
                c.fwd_tail = restriction_tail(a, None, None).map_err(|e| invalid(format!("{name}: {e}")))?.into_bytes();
                c.rev_tail = restriction_tail(b, None, None).map_err(|e| invalid(format!("{name}: {e}")))?.into_bytes();
                for e in [a, b] {
                    if enzyme_cuts(&p.source.text[c.core.0..c.core.1], e, false) {
                        warnings.push(format!("{name} contains a {e} site inside the amplified region: it would be cut in two"));
                    }
                }
            }
        }
    }

    // ── The primers to order, the amplicons and every part's piece ─────────
    let mut designed: Vec<DesignedPrimerInfo> = Vec::new();
    for p in &parts {
        let Some(c) = &p.pcr else { continue };
        let stem = std::path::Path::new(&p.source.name)
            .file_stem()
            .map_or_else(|| p.source.name.clone(), |s| s.to_string_lossy().into_owned());
        for (suffix, role, tail, d, strand) in [
            ("F", "forward", &c.fwd_tail, &c.fwd, Strand::Forward),
            ("R", "reverse", &c.rev_tail, &c.rev, Strand::Reverse),
        ] {
            let sequence = format!("{}{}", String::from_utf8_lossy(tail), d.annealing);
            designed.push(DesignedPrimerInfo {
                name: format!("{stem}_{suffix}"),
                role: format!("{} {role}", p.source.name),
                len: sequence.len(),
                tail: String::from_utf8_lossy(tail).into_owned(),
                sequence,
                start: d.start,
                end: d.end,
                strand,
                tm: d.tm,
                gc: d.gc,
                hairpin_dg: d.hairpin_dg,
            });
        }
    }
    for (i, p) in parts.iter_mut().enumerate() {
        let frag = match &p.how {
            How::Whole => whole_fragment(&p.source),
            How::Digest { five, three } => {
                pick_digest(&p.source.text, &p.source.ann, p.source.circular, five, three, &p.source.name, i == 0)?
            }
            How::Pcr { enzymes, .. } => {
                let c = p.pcr.as_ref().expect("designed");
                // Top strand: the forward tail, the core, the reverse tail reverse-complemented.
                let mut bytes = c.fwd_tail.clone();
                bytes.extend_from_slice(&p.source.text[c.core.0..c.core.1]);
                bytes.extend_from_slice(&reverse_complement(&c.rev_tail));
                let slice = transport::extract(
                    &p.source.text,
                    &p.source.ann,
                    Span::new(c.core.0, c.core.1 - c.core.0),
                    PartialPolicy::TruncatePartials,
                    &p.source.name,
                );
                let mut ann = Annotations::default();
                transport::place(&mut ann, &slice, c.fwd_tail.len(), transport::Orient::Identity, true, bytes.len());
                let name = p.source.name.as_str();
                let cut = |a: &str, b: &str| {
                    pick_digest(&bytes, &ann, false, a, b, name, false)
                        .map_err(|e| invalid(format!("{name}: the PCR product does not cut as designed ({e})")))
                };
                match (method, enzymes) {
                    (Method::Gibson, _) | (Method::Ligate, None) => amplicon_fragment(&bytes, &ann, name),
                    (Method::GoldenGate, _) => cut(&gg_enzyme, &gg_enzyme)?,
                    (Method::Ligate, Some((a, b))) => cut(a, b)?,
                }
            }
        };
        p.fragment = Some(frag);
    }

    // ── Join ────────────────────────────────────────────────────────────────
    let frags: Vec<Fragment> = parts.iter().filter_map(|p| p.fragment.clone()).collect();
    let intent = if circular { TopologyIntent::Circular } else { TopologyIntent::Linear };
    let kind = match method {
        Method::Ligate => JoinKind::Ligate,
        Method::GoldenGate => JoinKind::GoldenGate { enzyme: gg_enzyme.clone() },
        Method::Gibson => JoinKind::Gibson { min_overlap: join_min },
    };
    let products = join_fragments(&kind, frags.clone(), intent);
    let probe: JoinProbe = probe_join(&frags);
    let junction_ok = |j: usize| -> bool {
        if j + 1 < n { probe.junctions.get(j).is_some_and(|r| r.ok) } else { probe.closes }
    };

    match method {
        Method::Ligate => {
            let harvested = harvest_junction_overhangs(&frags, circular);
            for j in 0..junctions_n {
                let (a, b) = (j, (j + 1) % n);
                let h = harvested.get(j).and_then(|x| x.as_ref());
                let ok = junction_ok(j);
                junctions.push(AssemblyJunctionInfo {
                    from: name_of(a, &parts),
                    to: name_of(b, &parts),
                    kind: if h.is_some() { "overhang".into() } else { "ends".into() },
                    sequence: h.map_or(String::new(), |h| String::from_utf8_lossy(&h.seq).into_owned()),
                    len: h.map_or(0, |h| h.seq.len()),
                    tm: None,
                    gc: None,
                    fidelity: None,
                    ok,
                    note: if ok {
                        String::new()
                    } else {
                        format!("{} does not meet {}", end_text(&frags[a].right), end_text(&frags[b].left))
                    },
                });
            }
        }
        Method::GoldenGate => {
            for (j, ji) in junctions.iter_mut().enumerate() {
                if !junction_ok(j) {
                    ji.ok = false;
                    ji.note = "the cut ends do not match here".to_string();
                }
            }
        }
        Method::Gibson => {
            for (j, ji) in junctions.iter_mut().enumerate() {
                if ji.ok && gibson_overlap(frags[j].bytes(), frags[(j + 1) % n].bytes(), join_min).is_none() {
                    ji.ok = false;
                    ji.note = "the built ends share no overlap".to_string();
                }
            }
        }
    }

    // ── Result ──────────────────────────────────────────────────────────────
    let product_name = spec.name.clone().filter(|s| !s.trim().is_empty()).unwrap_or_else(|| {
        let names: Vec<String> = parts.iter().map(|p| p.source.name.clone()).collect();
        format!("{} assembly", names.join("+"))
    });
    let part_infos: Vec<AssemblyPartInfo> = parts
        .iter()
        .zip(&frags)
        .map(|(p, f)| AssemblyPartInfo {
            name: p.source.name.clone(),
            how: describe(&p.how),
            length: f.len(),
            left: end_text(&f.left),
            right: end_text(&f.right),
        })
        .collect();
    if products.is_empty() {
        warnings.push("the parts do not close into a product: see the junctions above".to_string());
    }
    let product_info = products.first().map(|p| AssemblyProductInfo {
        name: product_name.clone(),
        length: p.len(),
        topology: p.topology,
    });

    let mut opened: Vec<ViewId> = Vec::new();
    let mut built = false;
    if spec.build {
        let Some(prod) = products.first() else {
            return Err(invalid("nothing to build: the parts do not close into a product (see the junctions)"));
        };
        // The product first, so it is the one that comes forward.
        let ann = Annotations::from_parts(prod.slice.features.clone(), prod.slice.primers.clone());
        let vid = ws.new_buffer_annotated(product_name.clone(), prod.bytes().to_vec(), prod.topology, ann);
        opened.push(vid);
        // The designed primers go onto their source documents.
        let mut next = designed.iter();
        for p in parts.iter().filter(|p| p.pcr.is_some()) {
            let prims: Vec<Primer> = [next.next(), next.next()]
                .into_iter()
                .flatten()
                .map(|d| Primer {
                    id: Default::default(),
                    name: d.name.clone(),
                    sequence: d.sequence.clone(),
                    binding: Some(Span::new(d.start, d.end - d.start)),
                    strand: d.strand,
                    qualifiers: Default::default(),
                })
                .collect();
            let target = match &p.source.origin {
                Origin::View(v) => *v,
                Origin::File(path) => {
                    let v = ws.open_path(path, &crate::Bio).map_err(DispatchError::BioError)?;
                    opened.push(v);
                    v
                }
            };
            ws.edit_annotations(target, |ann, _| {
                for pr in prims {
                    ann.add_primer(pr);
                }
                Ok(())
            })?;
        }
        built = true;
    }

    Ok(Executed {
        response: ViewerResponse::AssemblyDesigned {
            method: spec.method.clone(),
            topology: if circular { "circular".into() } else { "linear".into() },
            parts: part_infos,
            junctions,
            primers: designed,
            product: product_info,
            fidelity,
            warnings,
            built,
        },
        opened,
        opened_alignments: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Topology, ViewerRequest};

    /// Random DNA with none of the sites the tests cut with.
    fn dna(seed: u32, n: usize) -> Vec<u8> {
        let mut x = u64::from(seed) * 7919 + 17;
        loop {
            let v: Vec<u8> = (0..n)
                .map(|_| {
                    x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"ACGT"[(x >> 33) as usize % 4]
                })
                .collect();
            let s = String::from_utf8_lossy(&v).into_owned();
            let bad = ["GGTCTC", "GAGACC", "GAATTC", "GGATCC", "GCTCTTC", "GAAGAGC"];
            if !bad.iter().any(|b| s.contains(b)) {
                return v;
            }
            x = x.wrapping_add(1);
        }
    }

    fn req(f: impl FnOnce(&mut Spec)) -> ViewerRequest {
        let mut s = Spec { method: "gibson".into(), topology: "circular".into(), ..Spec::default() };
        f(&mut s);
        ViewerRequest::AssemblyDesign {
            method: s.method,
            parts: s.parts,
            enzymes: s.enzymes,
            overhangs: s.overhangs,
            min_overlap: s.min_overlap,
            topology: s.topology,
            primer_tm: s.primer_tm,
            name: s.name,
            build: s.build,
        }
    }

    fn run(ws: &mut Workspace, r: ViewerRequest) -> Result<Executed, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, r)
    }

    struct Plan<'a> {
        parts: &'a [AssemblyPartInfo],
        junctions: &'a [AssemblyJunctionInfo],
        primers: &'a [DesignedPrimerInfo],
        product: &'a Option<AssemblyProductInfo>,
        fidelity: Option<f64>,
        warnings: &'a [String],
    }

    fn plan(e: &Executed) -> Plan<'_> {
        match &e.response {
            ViewerResponse::AssemblyDesigned { parts, junctions, primers, product, fidelity, warnings, .. } => {
                Plan { parts, junctions, primers, product, fidelity: *fidelity, warnings }
            }
            other => panic!("expected AssemblyDesigned, got {other:?}"),
        }
    }

    fn add_doc(ws: &mut Workspace, name: &str, text: Vec<u8>, circular: bool) {
        ws.new_buffer(name.into(), text, if circular { Topology::Circular } else { Topology::Linear });
    }

    #[test]
    fn gibson_puts_homology_on_the_pcr_part_and_closes_a_circle() {
        let mut backbone = dna(1, 500);
        backbone.splice(250..250, b"GAATTC".iter().copied());
        let mut ws = Workspace::default();
        add_doc(&mut ws, "vec", backbone.clone(), true);
        add_doc(&mut ws, "ins", dna(2, 600), false);
        let e = run(&mut ws, req(|s| s.parts = vec!["vec@EcoRI".into(), "ins@pcr:51-450".into()])).unwrap();
        let p = plan(&e);
        assert_eq!(p.parts.len(), 2);
        assert_eq!(p.junctions.len(), 2, "a circle of two parts has two junctions");
        assert!(
            p.junctions.iter().all(|j| j.ok && (20..=40).contains(&j.len) && j.kind == "overlap" && j.tm.is_some_and(|t| t >= 50.0)),
            "{:?}",
            p.junctions
        );
        assert_eq!(p.primers.len(), 2, "one PCR part, one pair");
        let lens: Vec<usize> = p.junctions.iter().map(|j| j.len).collect();
        let tails: Vec<usize> = p.primers.iter().map(|x| x.tail.len()).collect();
        assert!(tails.iter().all(|t| lens.contains(t)), "each primer carries the whole overlap: {tails:?} vs {lens:?}");
        let prod = p.product.as_ref().expect("closes");
        assert_eq!(prod.topology, Topology::Circular);
        // the backbone cut once and the insert's core, the overlaps counted once
        assert_eq!(prod.length, backbone.len() + 400);
        assert!(e.opened.is_empty(), "a preview opens nothing");
    }

    #[test]
    fn two_pcr_parts_split_the_overlap_between_them() {
        let mut ws = Workspace::default();
        add_doc(&mut ws, "a", dna(3, 700), false);
        add_doc(&mut ws, "b", dna(4, 700), false);
        let e = run(&mut ws, req(|s| {
            s.parts = vec!["a@pcr:51-650".into(), "b@pcr:51-650".into()];
            s.min_overlap = Some(30);
            s.topology = "linear".into();
        }))
        .unwrap();
        let p = plan(&e);
        assert_eq!(p.junctions.len(), 1, "linear: one junction");
        let len = p.junctions[0].len;
        assert!(p.junctions[0].ok && len >= 30, "at least the minimum: {len}");
        let by = |n: &str| p.primers.iter().find(|x| x.name == n).unwrap();
        assert_eq!(by("a_R").tail.len() + by("b_F").tail.len(), len, "together the two tails are the overlap");
        assert!(by("a_R").tail.len().abs_diff(by("b_F").tail.len()) <= 1, "each carries half");
        assert!(by("a_F").tail.is_empty() && by("b_R").tail.is_empty(), "the free ends need nothing");
        let prod = p.product.as_ref().unwrap();
        assert_eq!(prod.topology, Topology::Linear);
        // the two pieces, the overlap held once
        assert_eq!(prod.length, p.parts[0].length + p.parts[1].length - len);
    }

    /// The overlap is a minimum: a bigger minimum gives at least that, a smaller one may give a shorter
    /// overlap (the shortest that melts warm enough), and none is shorter than asked.
    #[test]
    fn the_overlap_is_a_minimum_not_a_fixed_length() {
        let mut ws = Workspace::default();
        add_doc(&mut ws, "a", dna(3, 700), false);
        add_doc(&mut ws, "b", dna(4, 700), false);
        let junction = |ws: &mut Workspace, min: usize| {
            let e = run(ws, req(|s| {
                s.parts = vec!["a@pcr:51-650".into(), "b@pcr:51-650".into()];
                s.min_overlap = Some(min);
                s.topology = "linear".into();
            }))
            .unwrap();
            let p = plan(&e);
            (p.junctions[0].len, p.junctions[0].tm)
        };
        let (small, small_tm) = junction(&mut ws, 12);
        let (large, _) = junction(&mut ws, 36);
        assert!(small >= 12 && large >= 36, "{small} {large}");
        assert!(small <= large, "a lower minimum is never longer: {small} vs {large}");
        assert!(small < 40, "it stops at the shortest that is warm enough: {small}");
        assert!(small_tm.is_some_and(|t| t >= 50.0) || small == 40, "{small_tm:?}");
        // the old name still reads
        let json = serde_json::json!({"method": "assembly_design", "join": "gibson", "parts": ["a", "b"], "overlap": 33});
        let r: ViewerRequest = serde_json::from_value(json).unwrap();
        assert!(matches!(r, ViewerRequest::AssemblyDesign { min_overlap: Some(33), .. }));
    }

    #[test]
    fn golden_gate_designs_site_and_overhang_tails_and_ligates_into_the_vector() {
        // A destination vector: backbone, then OH1 N GAGACC stuffer GGTCTC N OH2, backbone.
        let mut vector = dna(5, 300);
        vector.extend_from_slice(b"AATGAGAGACC");
        vector.extend(dna(6, 120));
        vector.extend_from_slice(b"GGTCTCAGCTT");
        vector.extend(dna(7, 300));
        let mut ws = Workspace::default();
        add_doc(&mut ws, "dest", vector, true);
        add_doc(&mut ws, "gene", dna(8, 500), false);
        let e = run(&mut ws, req(|s| {
            s.method = "golden-gate".into();
            s.enzymes = Some("BsaI".into());
            s.parts = vec!["dest@BsaI".into(), "gene@pcr:51-450".into()];
        }))
        .unwrap();
        let p = plan(&e);
        assert_eq!(p.junctions.len(), 2);
        assert_eq!(p.junctions[0].sequence, "AATG", "the vector fixes its own overhangs");
        assert_eq!(p.junctions[1].sequence, "GCTT");
        assert!(p.junctions.iter().all(|j| j.ok && j.fidelity.is_some()), "{:?}", p.junctions);
        assert!(p.fidelity.is_some());
        let f = p.primers.iter().find(|x| x.name == "gene_F").unwrap();
        assert!(f.tail.contains("GGTCTC") && f.tail.ends_with("AATG"), "{}", f.tail);
        let r = p.primers.iter().find(|x| x.name == "gene_R").unwrap();
        assert!(r.tail.contains("GGTCTC") && r.tail.ends_with("AAGC"), "{}", r.tail);
        assert!(p.parts[1].left.starts_with("5'") && p.parts[1].left.ends_with("AATG"), "{}", p.parts[1].left);
        let prod = p.product.as_ref().expect("a circular product");
        assert_eq!(prod.topology, Topology::Circular);
        assert!(!p.warnings.iter().any(|w| w.contains("site")), "{:?}", p.warnings);
    }

    #[test]
    fn golden_gate_chooses_overhangs_when_nothing_fixes_them() {
        let mut ws = Workspace::default();
        for (i, n) in ["p1", "p2", "p3"].iter().enumerate() {
            add_doc(&mut ws, n, dna(20 + i as u32, 500), false);
        }
        let e = run(&mut ws, req(|s| {
            s.method = "golden-gate".into();
            s.parts = vec!["p1@pcr:41-440".into(), "p2@pcr:41-440".into(), "p3@pcr:41-440".into()];
            s.overhangs = Some("TACT".into());
        }))
        .unwrap();
        let p = plan(&e);
        assert_eq!(p.junctions.len(), 3);
        assert_eq!(p.junctions[0].sequence, "TACT", "a typed overhang is kept");
        let all: std::collections::HashSet<_> = p.junctions.iter().map(|j| j.sequence.clone()).collect();
        assert_eq!(all.len(), 3, "the three overhangs differ");
        assert!(p.fidelity.is_some_and(|f| f > 0.5));
        assert!(p.product.is_some());
        let bad = run(&mut ws, req(|s| {
            s.method = "golden-gate".into();
            s.parts = vec!["p1@pcr:41-440".into(), "p2@pcr:41-440".into()];
            s.overhangs = Some("AC".into());
        }));
        assert!(bad.is_err(), "a wrong-length overhang is refused");
    }

    #[test]
    fn ligation_gives_pcr_parts_the_sites_of_their_enzymes() {
        // A backbone with an EcoRI and a BamHI site; the small piece between is dropped.
        let mut backbone = dna(9, 400);
        backbone.extend_from_slice(b"GAATTCAAAAGGATCC");
        backbone.extend(dna(10, 400));
        let mut ws = Workspace::default();
        add_doc(&mut ws, "vec", backbone, true);
        add_doc(&mut ws, "ins", dna(11, 500), false);
        let e = run(&mut ws, req(|s| {
            s.method = "ligate".into();
            // The backbone runs from the enzyme at the insert's 3' end round to the one at its 5' end.
            s.parts = vec!["vec@BamHI..EcoRI".into(), "ins@pcr:51-450+EcoRI..BamHI".into()];
        }))
        .unwrap();
        let p = plan(&e);
        let f = p.primers.iter().find(|x| x.name == "ins_F").unwrap();
        let r = p.primers.iter().find(|x| x.name == "ins_R").unwrap();
        assert!(f.tail.contains("GAATTC") && r.tail.contains("GGATCC"));
        assert_eq!(p.junctions.len(), 2);
        assert!(p.junctions.iter().all(|j| j.ok), "{:?}", p.junctions);
        assert!(p.parts[1].left.contains("AATT") && p.parts[1].right.contains("GATC"), "{:?}", p.parts);
        assert_eq!(p.product.as_ref().unwrap().topology, Topology::Circular);
        let bad = run(&mut ws, req(|s| {
            s.method = "ligate".into();
            s.parts = vec!["vec@BamHI..EcoRI".into(), "ins@pcr:51-450".into()];
        }));
        assert!(bad.unwrap_err().to_string().contains("enzymes"), "a PCR part of a ligation needs its enzymes");
    }

    #[test]
    fn building_adds_the_primers_and_opens_the_product_a_preview_does_neither() {
        let mut backbone = dna(1, 500);
        backbone.splice(250..250, b"GAATTC".iter().copied());
        let mut ws = Workspace::default();
        add_doc(&mut ws, "vec", backbone, true);
        add_doc(&mut ws, "ins", dna(2, 600), false);
        let views = ws.views.len();
        let parts = vec!["vec@EcoRI".to_string(), "ins@pcr:51-450".to_string()];
        run(&mut ws, req(|s| s.parts = parts.clone())).unwrap();
        assert_eq!(ws.views.len(), views, "a preview opens nothing");
        let e = run(&mut ws, req(|s| {
            s.parts = parts.clone();
            s.build = true;
            s.name = Some("my construct".into());
        }))
        .unwrap();
        assert_eq!(e.opened.len(), 1, "the product opens");
        let product = ws.view(e.opened[0]).unwrap().buffer_id;
        let (name, circ) = {
            let arc = ws.buffers.get(product).unwrap();
            let b = arc.read().unwrap();
            (b.name.clone(), b.is_circular())
        };
        assert_eq!((name.as_str(), circ), ("my construct", true));
        let ins = ws
            .views
            .values()
            .find(|v| ws.buffers.get(v.buffer_id).unwrap().read().unwrap().name == "ins")
            .unwrap()
            .id;
        let names = ws
            .with_buffer(ins, |_, _, ann| ann.primers().map(|p| p.name.clone()).collect::<Vec<_>>())
            .unwrap();
        assert_eq!(names, vec!["ins_F".to_string(), "ins_R".to_string()], "the primers went onto the insert");
    }

    #[test]
    fn parts_that_cannot_join_are_reported_not_built() {
        let mut ws = Workspace::default();
        add_doc(&mut ws, "a", dna(30, 400), false);
        add_doc(&mut ws, "b", dna(31, 400), false);
        let e = run(&mut ws, req(|s| {
            s.parts = vec!["a".into(), "b".into()];
            s.topology = "linear".into();
        }))
        .unwrap();
        let p = plan(&e);
        assert!(!p.junctions[0].ok && p.junctions[0].note.contains("share no overlap"), "{:?}", p.junctions);
        assert!(p.product.is_none() && !p.warnings.is_empty());
        let built = run(&mut ws, req(|s| {
            s.parts = vec!["a".into(), "b".into()];
            s.topology = "linear".into();
            s.build = true;
        }));
        assert!(built.is_err(), "nothing is built from parts that do not close");
        assert!(run(&mut ws, req(|s| s.parts = vec!["a".into()])).is_err(), "one part is not an assembly");
        add_doc(&mut ws, "ring", dna(32, 300), true);
        let circ = run(&mut ws, req(|s| s.parts = vec!["ring".into(), "a".into()]));
        assert!(circ.unwrap_err().to_string().contains("circular"));
        let magic = run(&mut ws, req(|s| {
            s.method = "magic".into();
            s.parts = vec!["a".into(), "b".into()];
        }));
        assert!(magic.is_err());
    }
}
