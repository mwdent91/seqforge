//! `design-primers`: choose primers to amplify a target of a nucleotide document, with point
//! mutations built in by overlap-extension PCR and 5' tails (a restriction site, an overlap
//! with a neighbouring part).
//!
//! The search is `seqforge_bio::design_primers`; this module reads the request, turns the
//! optional limits into the engine's parameters, composes each outer primer's tail, names the
//! primers and (with `--add`) puts the chosen set on the document as one undo step.

use seqforge_bio::{PrimerDesignParams, PrimerSet, design_primers, parse_primer_edit, restriction_tail};
use seqforge_core::{
    DesignedFragmentInfo, DesignedPrimerInfo, DispatchError, Primer, PrimerSetInfo, Span, Strand,
    ViewId, ViewerResponse,
};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// `design-primers` arguments, after the request is unpacked. Every limit is optional: left
/// out, the engine's default stands.
#[derive(Debug, Clone, Default)]
pub struct Params {
    pub start: Option<usize>,
    pub end: Option<usize>,
    pub mutations: Vec<String>,
    pub len_min: Option<usize>,
    pub len_opt: Option<usize>,
    pub len_max: Option<usize>,
    pub tm_min: Option<f64>,
    pub tm_opt: Option<f64>,
    pub tm_max: Option<f64>,
    pub gc_min: Option<f64>,
    pub gc_max: Option<f64>,
    pub no_gc_clamp: bool,
    pub max_run: Option<usize>,
    pub max_hairpin_dg: Option<f64>,
    pub max_end_pair: Option<usize>,
    pub max_tm_diff: Option<f64>,
    pub slack: Option<usize>,
    pub min_flank: Option<usize>,
    pub alternatives: Option<usize>,
    pub fwd_tail: Option<String>,
    pub rev_tail: Option<String>,
    pub fwd_enzyme: Option<String>,
    pub rev_enzyme: Option<String>,
    pub fwd_overhang: Option<String>,
    pub rev_overhang: Option<String>,
    pub name: Option<String>,
    pub add: bool,
    pub set: Option<usize>,
}

impl Params {
    fn engine(&self) -> PrimerDesignParams {
        let d = PrimerDesignParams::default();
        PrimerDesignParams {
            len_min: self.len_min.unwrap_or(d.len_min),
            len_opt: self.len_opt.unwrap_or(d.len_opt),
            len_max: self.len_max.unwrap_or(d.len_max),
            tm_min: self.tm_min.unwrap_or(d.tm_min),
            tm_opt: self.tm_opt.unwrap_or(d.tm_opt),
            tm_max: self.tm_max.unwrap_or(d.tm_max),
            gc_min: self.gc_min.unwrap_or(d.gc_min),
            gc_max: self.gc_max.unwrap_or(d.gc_max),
            gc_clamp: !self.no_gc_clamp,
            max_run: self.max_run.unwrap_or(d.max_run),
            max_hairpin_dg: self.max_hairpin_dg.unwrap_or(d.max_hairpin_dg),
            max_end_pair: self.max_end_pair.unwrap_or(d.max_end_pair),
            max_tm_diff: self.max_tm_diff.unwrap_or(d.max_tm_diff),
            slack: self.slack.unwrap_or(d.slack),
            min_flank: self.min_flank.unwrap_or(d.min_flank),
            alternatives: self.alternatives.unwrap_or(d.alternatives).clamp(1, 50),
        }
    }
}

/// A raw tail: upper-case A, C, G, T.
fn raw_tail(t: &Option<String>, which: &str) -> Result<String, DispatchError> {
    let t = t.as_deref().unwrap_or("").trim().to_ascii_uppercase();
    if !t.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        return Err(invalid(format!("the {which} tail {t:?} is not DNA (A, C, G, T)")));
    }
    Ok(t)
}

/// The whole 5' tail of an outer primer: the raw tail, then the restriction site.
fn tail(
    raw: &Option<String>,
    enzyme: &Option<String>,
    overhang: &Option<String>,
    which: &str,
) -> Result<String, DispatchError> {
    let mut t = raw_tail(raw, which)?;
    if let Some(e) = enzyme.as_deref().filter(|e| !e.trim().is_empty()) {
        let site = restriction_tail(e, overhang.as_deref().filter(|o| !o.trim().is_empty()), None)
            .map_err(|err| invalid(format!("the {which} site: {err}")))?;
        t.push_str(&site);
    } else if overhang.as_deref().is_some_and(|o| !o.trim().is_empty()) {
        return Err(invalid(format!("an overhang for the {which} primer needs its enzyme")));
    }
    Ok(t)
}

/// Name a primer from its role: `pr_F`, `pr_R`, `pr_m1_F`, `pr_m1_R`.
fn name_of(prefix: &str, role: &str) -> String {
    let fwd = role.contains("forward");
    let side = if fwd { "F" } else { "R" };
    match role.rsplit_once(' ').and_then(|(_, n)| n.parse::<usize>().ok()) {
        Some(n) if role.starts_with("mutagenic") => format!("{prefix}_m{n}_{side}"),
        _ => format!("{prefix}_{side}"),
    }
}

fn info_of(set: &PrimerSet, prefix: &str, fwd_tail: &str, rev_tail: &str) -> PrimerSetInfo {
    let primers = set
        .primers
        .iter()
        .map(|p| {
            let tail = match p.role.as_str() {
                "forward" => fwd_tail,
                "reverse" => rev_tail,
                _ => "",
            };
            DesignedPrimerInfo {
                name: name_of(prefix, &p.role),
                role: p.role.clone(),
                sequence: format!("{tail}{}", p.annealing),
                tail: tail.to_string(),
                start: p.start,
                end: p.end,
                strand: p.strand,
                tm: p.tm,
                gc: p.gc,
                hairpin_dg: p.hairpin_dg,
                len: tail.len() + p.annealing.len(),
            }
        })
        .collect();
    // Tails lengthen the products at the ends they sit on.
    let last = set.fragments.len().saturating_sub(1);
    let fragments = set
        .fragments
        .iter()
        .enumerate()
        .map(|(i, f)| {
            let multi = set.fragments.len() > 1;
            let (first_piece, last_piece, whole) = if multi {
                (i == 0, i + 1 == last, i == last)
            } else {
                (false, false, true)
            };
            let extra = if whole {
                fwd_tail.len() + rev_tail.len()
            } else if first_piece {
                fwd_tail.len()
            } else if last_piece {
                rev_tail.len()
            } else {
                0
            };
            DesignedFragmentInfo {
                name: f.name.clone(),
                start: f.start,
                end: f.end,
                len: f.len + extra,
            }
        })
        .collect();
    PrimerSetInfo {
        score: set.score,
        primers,
        fragments,
        notes: set.notes.clone(),
    }
}

/// `design-primers`.
pub fn design(ws: &mut Workspace, vid: ViewId, p: Params) -> Result<ViewerResponse, DispatchError> {
    let (template, is_protein) = ws.with_buffer(vid, |_, buf, _| (buf.text.clone(), buf.molecule.is_protein()))?;
    if is_protein {
        return Err(invalid("design-primers works on a nucleotide document; this one is a protein"));
    }
    let (start, end) = (p.start.unwrap_or(0), p.end.unwrap_or(template.len()));
    let edits = p
        .mutations
        .iter()
        .map(|m| parse_primer_edit(m, &template).map_err(invalid))
        .collect::<Result<Vec<_>, _>>()?;
    // With no `--slack` given, the ends stay put if primers fit there and otherwise move
    // outward a little at a time (the set's notes say how far); an explicit `--slack` is
    // taken exactly, `--slack 0` included.
    let engine = p.engine();
    let steps: Vec<usize> = match p.slack {
        Some(s) => vec![s],
        None => vec![0, 10, 25, 50],
    };
    let mut result = Err(String::new());
    for s in steps {
        result = design_primers(&template, start, end, &edits, &PrimerDesignParams { slack: s, ..engine.clone() });
        if result.is_ok() {
            break;
        }
    }
    let sets = result.map_err(|e| {
        if p.slack.is_none() {
            invalid(format!("{e} (also tried moving the ends outward by up to 50 bases)"))
        } else {
            invalid(e)
        }
    })?;

    let fwd_tail = tail(&p.fwd_tail, &p.fwd_enzyme, &p.fwd_overhang, "forward")?;
    let rev_tail = tail(&p.rev_tail, &p.rev_enzyme, &p.rev_overhang, "reverse")?;
    let prefix = p
        .name
        .as_deref()
        .map(str::trim)
        .filter(|n| !n.is_empty())
        .unwrap_or("pr")
        .to_string();
    let infos: Vec<PrimerSetInfo> = sets
        .iter()
        .map(|s| info_of(s, &prefix, &fwd_tail, &rev_tail))
        .collect();

    let mut added = 0;
    if p.add {
        let n = p.set.unwrap_or(1);
        let chosen = n
            .checked_sub(1)
            .and_then(|i| infos.get(i))
            .ok_or_else(|| invalid(format!("there is no set {n}: the design made {}", infos.len())))?;
        ws.edit_annotations(vid, |ann, _| {
            for pr in &chosen.primers {
                ann.add_primer(Primer {
                    id: Default::default(), // reassigned by `add_primer`
                    name: pr.name.clone(),
                    sequence: pr.sequence.clone(),
                    binding: Some(Span::new(pr.start, pr.end - pr.start)),
                    strand: pr.strand,
                    qualifiers: Default::default(),
                });
            }
            Ok(())
        })?;
        added = chosen.primers.len();
    }
    let _ = Strand::Forward;
    Ok(ViewerResponse::PrimersDesigned {
        template_len: template.len(),
        start,
        end,
        sets: infos,
        added,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Target, Topology, ViewerRequest};

    fn template() -> String {
        let mut x: u64 = 12345;
        (0..600)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ["A", "C", "G", "T"][(x >> 33) as usize % 4]
            })
            .collect()
    }

    fn ws_with(seq: &str) -> Workspace {
        let mut ws = Workspace::default();
        ws.new_buffer("t".into(), seq.as_bytes().to_vec(), Topology::Linear);
        ws
    }

    fn req(f: impl FnOnce(&mut Params)) -> ViewerRequest {
        let mut p = Params::default();
        f(&mut p);
        ViewerRequest::DesignPrimers {
            start: p.start,
            end: p.end,
            mutations: p.mutations,
            len_min: None,
            len_opt: None,
            len_max: None,
            tm_min: None,
            tm_opt: None,
            tm_max: None,
            gc_min: None,
            gc_max: None,
            no_gc_clamp: false,
            max_run: None,
            max_hairpin_dg: None,
            max_end_pair: None,
            max_tm_diff: None,
            slack: p.slack,
            min_flank: None,
            alternatives: None,
            fwd_tail: p.fwd_tail,
            rev_tail: p.rev_tail,
            fwd_enzyme: p.fwd_enzyme,
            rev_enzyme: p.rev_enzyme,
            fwd_overhang: p.fwd_overhang,
            rev_overhang: p.rev_overhang,
            name: p.name,
            add: p.add,
            set: p.set,
            target: Target::active(),
        }
    }

    fn run(ws: &mut Workspace, r: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, r).map(|e| e.response)
    }

    fn sets(r: ViewerResponse) -> (usize, Vec<PrimerSetInfo>) {
        match r {
            ViewerResponse::PrimersDesigned { added, sets, .. } => (added, sets),
            other => panic!("expected PrimersDesigned, got {other:?}"),
        }
    }

    #[test]
    fn the_whole_sequence_is_the_target_unless_one_is_given() {
        let t = template();
        let mut ws = ws_with(&t);
        // The whole sequence is the target: designed over 0..600, or the reply says why not
        // (the ends cannot move outward past the sequence).
        match run(&mut ws, req(|_| {})) {
            Ok(ViewerResponse::PrimersDesigned { start, end, .. }) => assert_eq!((start, end), (0, 600)),
            Err(e) => assert!(e.to_string().contains("primer"), "{e}"),
            other => panic!("{other:?}"),
        }
        // A target inside it: the ends stay put or move outward a little, and the notes say so.
        let (_, part) = sets(run(&mut ws, req(|p| { p.start = Some(100); p.end = Some(300); })).unwrap());
        let (f, r) = (&part[0].primers[0], &part[0].primers[1]);
        assert!(f.start <= 100 && r.end >= 300);
        assert_eq!(f.name, "pr_F");
        assert_eq!(part[0].notes.iter().any(|n| n.contains("reaches")), f.start < 100 || r.end > 300);
        // an explicit slack is taken exactly: with none, only the exact ends are tried
        match run(&mut ws, req(|p| { p.start = Some(100); p.end = Some(300); p.slack = Some(0); })) {
            Ok(r) => assert_eq!((sets(r).1[0].primers[0].start, 100), (100, 100)),
            Err(e) => assert!(!e.to_string().contains("also tried"), "{e}"),
        }
    }

    #[test]
    fn tails_lengthen_the_oligos_and_the_product_but_not_the_annealing_part() {
        let t = template();
        let mut ws = ws_with(&t);
        let (_, s) = sets(run(&mut ws, req(|p| {
            p.start = Some(100);
            p.end = Some(300);
            p.fwd_tail = Some("gggccc".into());
            p.rev_enzyme = Some("EcoRI".into());
        })).unwrap());
        let (f, r) = (&s[0].primers[0], &s[0].primers[1]);
        assert_eq!(f.tail, "GGGCCC");
        assert!(r.tail.contains("GAATTC"), "{}", r.tail);
        assert_eq!(f.len, f.tail.len() + (f.end - f.start));
        assert_eq!(s[0].fragments[0].len, (r.end - f.start) + f.tail.len() + r.tail.len());
        // a Type IIs enzyme needs its overhang; an overhang needs an enzyme
        let e = run(&mut ws, req(|p| { p.fwd_enzyme = Some("BsaI".into()); })).unwrap_err();
        assert!(e.to_string().contains("overhang"), "{e}");
        assert!(run(&mut ws, req(|p| { p.fwd_overhang = Some("ACGT".into()); })).is_err());
    }

    #[test]
    fn adding_puts_the_chosen_set_on_the_document_as_one_undo_step() {
        let t = template();
        let mut ws = ws_with(&t);
        let (added, s) = sets(run(&mut ws, req(|p| {
            p.start = Some(100);
            p.end = Some(300);
            p.add = true;
            p.set = Some(2);
        })).unwrap());
        assert_eq!(added, 2);
        let vid = ws.active_view().unwrap().id;
        let names = ws
            .with_buffer(vid, |_, _, ann| ann.primers().map(|p| (p.name.clone(), p.sequence.clone())).collect::<Vec<_>>())
            .unwrap();
        assert_eq!(names.len(), 2);
        assert!(names.contains(&("pr_F".to_string(), s[1].primers[0].sequence.clone())));
        assert!(run(&mut ws, req(|p| { p.add = true; p.set = Some(99); })).is_err());
    }

    #[test]
    fn a_mutation_adds_its_mutagenic_pair_and_a_protein_is_refused() {
        let t = template();
        let mut ws = ws_with(&t);
        let from = t.as_bytes()[250] as char;
        let to = if from == 'A' { 'G' } else { 'A' };
        let (_, s) = sets(run(&mut ws, req(|p| {
            p.start = Some(100);
            p.end = Some(400);
            p.mutations = vec![format!("{from}251{to}")];
        })).unwrap());
        assert_eq!(s[0].primers.len(), 4);
        assert_eq!(s[0].primers[2].name, "pr_m1_F");
        assert_eq!(s[0].primers[3].name, "pr_m1_R");
        assert_eq!(s[0].fragments.len(), 3);
        let mut prot = Workspace::default();
        prot.new_buffer_as("p".into(), b"MKLWRAAA".to_vec(), Topology::Linear, seqforge_core::Molecule::Protein);
        assert!(run(&mut prot, req(|_| {})).is_err());
    }
}

#[cfg(test)]
mod reverse_primer_tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{PrimerState, Target, ViewerRequest};

    /// A reverse primer added as the reverse complement of its footprint anneals cleanly, with
    /// no mismatches; added as the top strand's own bases it does not.
    #[test]
    fn a_reverse_primer_must_be_the_revcomp_of_its_footprint() {
        let t = b"ATGACCATGATTACGCCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTCACTGGCCGTCGTTTTAC".to_vec();
        let list = |oligo: Vec<u8>| {
            let mut ws = Workspace::default();
            ws.new_buffer("t".into(), t.clone(), seqforge_core::Topology::Linear);
            execute(&mut ws, &mut NullHost::default(), &Bio, ViewerRequest::AddPrimer {
                name: Some("r".into()),
                sequence: String::from_utf8(oligo).unwrap(),
                start: Some(20),
                end: Some(40),
                strand: "-".into(),
                target: Target::active(),
            })
            .unwrap();
            let l = execute(&mut ws, &mut NullHost::default(), &Bio, ViewerRequest::ListPrimers { target: Target::active() }).unwrap();
            match l.response {
                ViewerResponse::Primers { primers, .. } => (primers[0].state, primers[0].mismatches),
                other => panic!("{other:?}"),
            }
        };
        let region = &t[20..40];
        assert_eq!(list(seqforge_bio::reverse_complement(region)), (PrimerState::Confirmed, 0));
        let (_, bad) = list(region.to_vec());
        assert!(bad > 5, "the top strand's own bases on the reverse strand are mostly mismatch: {bad}");
    }
}
