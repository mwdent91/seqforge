//! **CDR grafting**: put the CDRs of an antibody variable domain (the donor, say a mouse
//! antibody) onto the framework of a human germline (the acceptor), and keep track of the
//! framework residues that may need to go back to the donor's.
//!
//! * The donor domain is found and numbered with the program's own numbering
//!   ([`number_variable`]) twice over: in **IMGT**, whose positions the germline genes carry, and
//!   in the **scheme the CDRs are defined by** (IMGT, Kabat, Chothia, Martin or AHo), which says
//!   which residues are CDR. Both numberings are of the same residues, so a residue has an IMGT
//!   position (to look up the acceptor's residue) and a scheme region (CDR or framework).
//! * **Acceptors** are the germline V genes of the chosen species and chain, ranked by how many
//!   framework residues they share with the donor (the framework being what the chosen scheme
//!   does not call CDR), then by how many **Vernier** positions they share; the best J gene
//!   gives the fourth framework the same way.
//! * The **graft** keeps every CDR residue of the donor and takes every framework residue from
//!   the acceptor (V gene for the first three frameworks, J gene for the fourth) at the same
//!   IMGT position; where the acceptor has no residue there, the donor's stays.
//! * The **Vernier zone** is the set of framework residues that sit under the CDRs and shape
//!   them (Foote & Winter, J Mol Biol 1992), defined in Kabat numbering whichever scheme the
//!   CDRs use. Each is reported with the acceptor's residue, the donor's and the back-mutation
//!   that would restore the donor's (`A71R`: the acceptor has Ala, the donor Arg, at Kabat 71).
//!   Chosen back-mutations are applied.
//!
//! * The **back-mutant library** is every combination of the back-mutations that are possible
//!   (the Vernier positions where the acceptor differs from the donor, outside the CDRs),
//!   starting from the plain graft: see [`library_size`] and [`library_variant`].

use crate::antibody_scheme::Scheme;
use crate::antibody_v::{Germline, Germlines, NumberedDomain, number_variable};

/// What to graft onto and how.
#[derive(Debug, Clone)]
pub struct GraftParams {
    /// The numbering that decides which residues are CDR.
    pub scheme: Scheme,
    /// The acceptor species (`human`).
    pub species: String,
    /// Use this V / J gene rather than the best-ranked.
    pub v_gene: Option<String>,
    pub j_gene: Option<String>,
    /// How many ranked acceptors to return.
    pub candidates: usize,
    /// Vernier positions whose donor residue is put back: `H71`, `L46` or just `71`.
    pub back_mutate: Vec<String>,
}

impl Default for GraftParams {
    fn default() -> Self {
        Self {
            scheme: Scheme::Imgt,
            species: "human".to_string(),
            v_gene: None,
            j_gene: None,
            candidates: 5,
            back_mutate: Vec::new(),
        }
    }
}

/// One acceptor framework, ranked.
#[derive(Debug, Clone, PartialEq)]
pub struct Acceptor {
    pub gene: String,
    /// Share of the donor's framework residues (FR1–3) that equal the acceptor's, 0 to 1.
    pub identity: f64,
    /// The residues compared.
    pub compared: usize,
    /// Vernier positions where the acceptor already has the donor's residue, and how many there
    /// are.
    pub vernier_same: usize,
    pub vernier_total: usize,
}

/// A CDR in the grafted domain, `[start, end)` offsets.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CdrSpan {
    pub name: &'static str,
    pub start: usize,
    pub end: usize,
}

/// One Vernier position of the graft.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct VernierPos {
    /// `H71`, `L46`...: chain letter and Kabat number.
    pub label: String,
    /// Offset in the grafted domain.
    pub offset: usize,
    pub kabat: i32,
    /// The IMGT position, with its insertion code if any.
    pub imgt: String,
    /// The residue the acceptor gave (or the donor's, in a CDR or where the acceptor has none).
    pub acceptor: u8,
    pub donor: u8,
    /// The residue in the graft after any back-mutation.
    pub kept: u8,
    /// This position is a CDR in the chosen scheme (so it is the donor's already).
    pub in_cdr: bool,
    /// The donor's residue was put back.
    pub applied: bool,
    /// The residue the acceptor germline has at this position (none where it has no residue).
    pub germline: Option<u8>,
}

impl VernierPos {
    /// The back-mutation that restores the donor's residue (`A71R`), when the two differ.
    pub fn back_mutation(&self) -> Option<String> {
        (self.acceptor != self.donor && !self.in_cdr)
            .then(|| format!("{}{}{}", self.acceptor as char, self.kabat, self.donor as char))
    }

    /// Inside a CDR the graft holds the donor's residue; this is the change to the germline's
    /// (`Y32S`), when the germline has a different one.
    pub fn cdr_mutation(&self) -> Option<String> {
        let g = self.germline.filter(|g| self.in_cdr && *g != self.donor)?;
        Some(format!("{}{}{}", self.donor as char, self.kabat, g as char))
    }
}

/// The result of a graft.
#[derive(Debug, Clone)]
pub struct Graft {
    pub chain: char,
    /// Where the donor's variable domain lies in the sequence given, `[start, end)`.
    pub domain: (usize, usize),
    pub species: String,
    pub v_gene: String,
    pub j_gene: Option<String>,
    pub acceptors: Vec<Acceptor>,
    /// The donor's variable domain and the grafted one, residue for residue.
    pub donor: Vec<u8>,
    pub grafted: Vec<u8>,
    pub cdrs: Vec<CdrSpan>,
    pub vernier: Vec<VernierPos>,
    /// Share of the donor's FR1–3 residues the chosen V gene already had.
    pub donor_identity: f64,
    pub warnings: Vec<String>,
}

/// The Vernier positions, in Kabat numbering (Foote & Winter, J Mol Biol 224:487, 1992), as
/// commonly tabulated: heavy 2, 27-30, 47-49, 67, 69, 71, 73, 78, 93-94, 103; light 2, 4, 35-36,
/// 46-49, 64, 66, 68-69, 71, 98. (Light 38 and 44 are VH/VL interface positions, not listed.)
const VERNIER_H: &[i32] = &[2, 27, 28, 29, 30, 47, 48, 49, 67, 69, 71, 73, 78, 93, 94, 103];
const VERNIER_L: &[i32] = &[2, 4, 35, 36, 46, 47, 48, 49, 64, 66, 68, 69, 71, 98];

/// The Vernier positions of a chain type.
pub fn vernier_positions(chain: char) -> &'static [i32] {
    if chain == 'H' { VERNIER_H } else { VERNIER_L }
}

/// Vernier positions named as `H71`, `L46` or `71`: the chain letter (if any) and the Kabat number.
fn parse_positions(names: &[String]) -> Result<Vec<(Option<char>, i32)>, String> {
    names
        .iter()
        .map(|t| {
            let t = t.trim();
            let (c, n) = match t.chars().next() {
                Some(c) if c.is_ascii_alphabetic() => (Some(c.to_ascii_uppercase()), &t[1..]),
                _ => (None, t),
            };
            n.trim()
                .parse::<i32>()
                .map(|n| (c, n))
                .map_err(|_| format!("cannot read the back-mutation position {t:?}: use H71, L46 or 71"))
        })
        .collect()
}

/// A position a back-mutant library varies: where it sits and what the two residues are.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LibraryPosition {
    /// Offset in the sequence the library is made of.
    pub offset: usize,
    /// The residue the plain graft has there, and the one a variant puts in its place.
    pub base: u8,
    pub alt: u8,
    /// The change, `A71R`.
    pub mutation: String,
}

/// The positions a back-mutant library varies: the Vernier positions where a back-mutation is
/// possible (the acceptor differs from the donor, outside the CDRs) except those in `exclude`
/// (`H71`, `L46` or `71`). With `cdrs`, the Vernier positions inside a CDR too: there a variant
/// puts the germline's residue in place of the donor's. In sequence order, offsets in the grafted
/// domain.
pub fn library_positions(g: &Graft, exclude: &[String], cdrs: bool) -> Result<Vec<LibraryPosition>, String> {
    let skip = parse_positions(exclude)?;
    let mut out: Vec<LibraryPosition> = g
        .vernier
        .iter()
        .filter(|v| !skip.iter().any(|(c, n)| *n == v.kabat && c.is_none_or(|c| v.label.starts_with(c))))
        .filter_map(|v| {
            if v.in_cdr {
                let alt = v.germline.filter(|_| cdrs)?;
                let mutation = v.cdr_mutation()?;
                Some(LibraryPosition { offset: v.offset, base: v.donor, alt, mutation })
            } else {
                let mutation = v.back_mutation()?;
                Some(LibraryPosition { offset: v.offset, base: v.acceptor, alt: v.donor, mutation })
            }
        })
        .collect();
    out.sort_by_key(|p| p.offset);
    Ok(out)
}

/// How many variants `n` varied positions make: every combination, the plain graft included.
pub fn library_size(n: usize) -> u64 {
    if n >= 63 { u64::MAX } else { 1u64 << n }
}

/// Variant number `index` (0 is the plain graft) of the library over `base`: bit `j` of `index`
/// makes the change at `positions[j]`. Returns the sequence and its mutations, `plain` when there
/// are none, joined by `,`.
pub fn library_variant(base: &[u8], positions: &[LibraryPosition], index: u64) -> (Vec<u8>, String) {
    let mut seq = base.to_vec();
    let mut muts: Vec<&str> = Vec::new();
    for (j, p) in positions.iter().enumerate() {
        if j < 64 && index >> j & 1 == 1 {
            seq[p.offset] = p.alt;
            muts.push(&p.mutation);
        }
    }
    let label = if muts.is_empty() { "plain".to_string() } else { muts.join(",") };
    (seq, label)
}

fn pos_text(num: i32, ins: &str) -> String {
    format!("{num}{}", ins.trim())
}

/// A residue of the donor with all three of its labels.
struct Res {
    idx: usize,
    residue: u8,
    imgt: (i32, String),
    region: &'static str,
    kabat: (i32, String),
}

fn residues_of(imgt: &NumberedDomain, scheme: &NumberedDomain, kabat: &NumberedDomain, seq: &[u8]) -> Vec<Res> {
    let by_idx = |d: &NumberedDomain| -> std::collections::HashMap<usize, (i32, String, &'static str)> {
        d.residues.iter().map(|(n, i, idx, r)| (*idx, (*n, i.clone(), *r))).collect()
    };
    let (m_i, m_s, m_k) = (by_idx(imgt), by_idx(scheme), by_idx(kabat));
    let mut out: Vec<Res> = imgt
        .residues
        .iter()
        .filter_map(|(n, ins, idx, _)| {
            let (_, _, region) = m_s.get(idx)?;
            let k = m_k.get(idx).map(|(n, i, _)| (*n, i.clone())).unwrap_or((0, String::new()));
            let _ = &m_i;
            Some(Res {
                idx: *idx,
                residue: seq[*idx].to_ascii_uppercase(),
                imgt: (*n, ins.clone()),
                region,
                kabat: k,
            })
        })
        .collect();
    out.sort_by_key(|r| r.idx);
    out
}

fn identity(rs: &[&Res], germ: &Germline) -> (usize, usize) {
    let (mut same, mut compared) = (0, 0);
    for r in rs {
        if let Some(g) = germ.at(r.imgt.0) {
            compared += 1;
            if g == r.residue {
                same += 1;
            }
        }
    }
    (same, compared)
}

/// Graft the CDRs of the variable domain found in `seq` onto a germline framework.
pub fn graft(g: &Germlines, seq: &[u8], p: &GraftParams) -> Result<Graft, String> {
    let imgt = number_variable(g, seq, Scheme::Imgt);
    let Some(d_imgt) = imgt.into_iter().next() else {
        return Err("no antibody variable domain was found in this sequence".to_string());
    };
    let chain = d_imgt.chain;
    let in_scheme = number_variable(g, seq, p.scheme);
    let kabat = number_variable(g, seq, Scheme::Kabat);
    let (Some(d_scheme), Some(d_kabat)) = (in_scheme.into_iter().next(), kabat.into_iter().next()) else {
        return Err(format!("the domain could not be numbered in {}", p.scheme.word()));
    };
    let res = residues_of(&d_imgt, &d_scheme, &d_kabat, seq);
    if res.is_empty() {
        return Err("the domain has no numbered residues".to_string());
    }
    let mut warnings = Vec::new();

    let chain_g = g.chain(chain).ok_or_else(|| format!("there are no germlines for chain {chain}"))?;
    let species = p.species.trim().to_ascii_lowercase();
    let vs: Vec<&Germline> = chain_g.v.iter().filter(|x| x.species.eq_ignore_ascii_case(&species)).collect();
    let js: Vec<&Germline> = chain_g.j.iter().filter(|x| x.species.eq_ignore_ascii_case(&species)).collect();
    if vs.is_empty() {
        return Err(format!(
            "there are no {species} germlines for this chain; the species available are {}",
            g.species().join(", ")
        ));
    }

    // The framework (FR1–3 by the chosen scheme) at IMGT positions the V gene covers.
    let fr_v: Vec<&Res> = res
        .iter()
        .filter(|r| r.region.starts_with("FR") && r.region != "FR4" && r.imgt.1.trim().is_empty() && r.imgt.0 <= 106)
        .collect();
    let fr4: Vec<&Res> = res.iter().filter(|r| r.region == "FR4" && r.imgt.1.trim().is_empty()).collect();
    let verniers: &[i32] = vernier_positions(chain);
    let vernier_res: Vec<&Res> = res
        .iter()
        .filter(|r| r.kabat.1.trim().is_empty() && verniers.contains(&r.kabat.0))
        .collect();

    // Rank the V genes.
    let mut ranked: Vec<(Acceptor, &Germline)> = Vec::new();
    for v in &vs {
        let (same, compared) = identity(&fr_v, v);
        if compared == 0 {
            continue;
        }
        let vern_same = vernier_res.iter().filter(|r| v.at(r.imgt.0) == Some(r.residue)).count();
        ranked.push((
            Acceptor {
                gene: v.gene.clone(),
                identity: same as f64 / compared as f64,
                compared,
                vernier_same: vern_same,
                vernier_total: vernier_res.len(),
            },
            v,
        ));
    }
    ranked.sort_by(|a, b| {
        b.0.identity
            .total_cmp(&a.0.identity)
            .then(b.0.vernier_same.cmp(&a.0.vernier_same))
            .then(a.0.gene.cmp(&b.0.gene))
    });
    // Alleles with the same residues add nothing to the list: keep the first of each.
    let mut seen: Vec<Vec<u8>> = Vec::new();
    let mut distinct: Vec<(Acceptor, &Germline)> = Vec::new();
    for (a, v) in ranked {
        let key = v.sequence().to_vec();
        if !seen.contains(&key) {
            seen.push(key);
            distinct.push((a, v));
        }
    }
    if distinct.is_empty() {
        return Err("no germline could be compared with this domain".to_string());
    }
    let chosen_v: &Germline = match p.v_gene.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(name) => *vs
            .iter()
            .find(|v| v.gene.eq_ignore_ascii_case(name))
            .ok_or_else(|| format!("there is no {species} V gene called {name:?}"))?,
        None => distinct[0].1,
    };
    let (same, compared) = identity(&fr_v, chosen_v);
    let donor_identity = if compared == 0 { 0.0 } else { same as f64 / compared as f64 };
    let acceptors: Vec<Acceptor> = distinct.iter().take(p.candidates.max(1)).map(|(a, _)| a.clone()).collect();

    // The J gene for the fourth framework.
    let chosen_j: Option<&Germline> = match p.j_gene.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        Some(name) => Some(
            *js.iter()
                .find(|j| j.gene.eq_ignore_ascii_case(name))
                .ok_or_else(|| format!("there is no {species} J gene called {name:?}"))?,
        ),
        None => js
            .iter()
            .copied()
            .map(|j| {
                let (s, c) = identity(&fr4, j);
                (j, if c == 0 { 0.0 } else { s as f64 / c as f64 }, s)
            })
            .max_by(|a, b| a.1.total_cmp(&b.1).then(a.2.cmp(&b.2)).then(b.0.gene.cmp(&a.0.gene)))
            .map(|(j, _, _)| j),
    };
    if chosen_j.is_none() {
        warnings.push(format!("no {species} J gene: the fourth framework is the donor's"));
    }

    // Build the graft.
    let mut grafted: Vec<u8> = Vec::with_capacity(res.len());
    let mut missing = 0usize;
    for r in &res {
        let plain = r.imgt.1.trim().is_empty();
        let out = if r.region.starts_with("CDR") {
            r.residue
        } else if plain && (r.region == "FR4" || r.imgt.0 >= 118) {
            chosen_j.and_then(|j| j.at(r.imgt.0)).unwrap_or_else(|| {
                missing += 1;
                r.residue
            })
        } else if plain {
            chosen_v.at(r.imgt.0).or_else(|| chosen_j.and_then(|j| j.at(r.imgt.0))).unwrap_or_else(|| {
                missing += 1;
                r.residue
            })
        } else {
            missing += 1;
            r.residue
        };
        grafted.push(out);
    }
    if missing > 0 {
        warnings.push(format!(
            "{missing} framework residue(s) kept the donor's because the acceptor has no residue at that position"
        ));
    }

    // CDR spans.
    let mut cdrs: Vec<CdrSpan> = Vec::new();
    for (i, r) in res.iter().enumerate() {
        if let Some(name) = ["CDR1", "CDR2", "CDR3"].into_iter().find(|n| *n == r.region) {
            match cdrs.last_mut() {
                Some(c) if c.name == name && c.end == i => c.end = i + 1,
                _ => cdrs.push(CdrSpan { name, start: i, end: i + 1 }),
            }
        }
    }

    // The Vernier zone, and the back-mutations asked for.
    let wanted = parse_positions(&p.back_mutate)?;
    let letter = if chain == 'H' { 'H' } else { 'L' };
    let mut vernier: Vec<VernierPos> = Vec::new();
    for (i, r) in res.iter().enumerate() {
        if !r.kabat.1.trim().is_empty() || !verniers.contains(&r.kabat.0) {
            continue;
        }
        let acceptor = grafted[i];
        let in_cdr = r.region.starts_with("CDR");
        let ask = wanted.iter().any(|(c, n)| *n == r.kabat.0 && c.is_none_or(|c| c == letter));
        let applied = ask && !in_cdr && acceptor != r.residue;
        if applied {
            grafted[i] = r.residue;
        }
        let germline = if r.imgt.1.trim().is_empty() {
            if r.imgt.0 >= 118 {
                chosen_j.and_then(|j| j.at(r.imgt.0))
            } else {
                chosen_v.at(r.imgt.0).or_else(|| chosen_j.and_then(|j| j.at(r.imgt.0)))
            }
        } else {
            None
        };
        vernier.push(VernierPos {
            label: format!("{letter}{}", r.kabat.0),
            offset: i,
            kabat: r.kabat.0,
            imgt: pos_text(r.imgt.0, &r.imgt.1),
            acceptor,
            donor: r.residue,
            kept: grafted[i],
            in_cdr,
            applied,
            germline,
        });
    }
    for (c, n) in &wanted {
        if !vernier.iter().any(|v| v.kabat == *n && c.is_none_or(|c| c == letter)) {
            warnings.push(format!("{letter}{n} is not a Vernier position of this domain"));
        }
    }

    Ok(Graft {
        chain,
        domain: (d_imgt.start, d_imgt.end),
        species: chosen_v.species.clone(),
        v_gene: chosen_v.gene.clone(),
        j_gene: chosen_j.map(|j| j.gene.clone()),
        acceptors,
        donor: res.iter().map(|r| r.residue).collect(),
        grafted,
        cdrs,
        vernier,
        donor_identity,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A mouse heavy chain built from a mouse germline V gene, its CDR3 and a J region.
    fn donor(g: &Germlines) -> (Vec<u8>, String) {
        let v = g
            .chain('H')
            .unwrap()
            .v
            .iter()
            .find(|x| x.species == "mouse" && x.gene.starts_with("IGHV1-"))
            .expect("a mouse IGHV1 gene");
        let mut s = v.sequence().to_vec();
        s.extend_from_slice(b"GGYDYAMDYWGQGTSVTVSS");
        (s, v.gene.clone())
    }

    #[test]
    fn the_donors_cdrs_land_on_a_human_framework() {
        let g = Germlines::builtin();
        let (seq, _) = donor(g);
        let r = graft(g, &seq, &GraftParams { scheme: Scheme::Kabat, ..Default::default() }).unwrap();
        assert_eq!(r.chain, 'H');
        assert_eq!(r.donor.len(), r.grafted.len(), "the graft keeps every residue's place");
        assert_eq!(r.cdrs.len(), 3, "{:?}", r.cdrs);
        // every CDR is the donor's, residue for residue
        for c in &r.cdrs {
            assert_eq!(&r.grafted[c.start..c.end], &r.donor[c.start..c.end], "{}", c.name);
        }
        // the frameworks are the acceptor's, so they now differ from the donor's somewhere
        assert_ne!(r.grafted, r.donor);
        assert!(r.species == "human" && r.v_gene.starts_with("IGHV"));
        assert!(r.j_gene.as_deref().is_some_and(|j| j.starts_with("IGHJ")));
        assert!(r.acceptors.len() >= 2 && r.acceptors.windows(2).all(|w| w[0].identity >= w[1].identity));
        assert!(r.donor_identity > 0.5, "the best human V is a recognizable relative: {}", r.donor_identity);
        // The graft reads as a variable domain of the same chain.
        let again = number_variable(g, &r.grafted, Scheme::Imgt);
        assert_eq!(again.first().map(|d| d.chain), Some('H'));
    }

    #[test]
    fn the_cdr_definition_changes_where_the_donor_ends() {
        let g = Germlines::builtin();
        let (seq, _) = donor(g);
        let kabat = graft(g, &seq, &GraftParams { scheme: Scheme::Kabat, ..Default::default() }).unwrap();
        let imgt = graft(g, &seq, &GraftParams { scheme: Scheme::Imgt, ..Default::default() }).unwrap();
        let total = |r: &Graft| r.cdrs.iter().map(|c| c.end - c.start).sum::<usize>();
        // IMGT's CDR1 is longer than Kabat's, so more of the donor survives.
        assert_ne!(total(&kabat), total(&imgt));
    }

    #[test]
    fn vernier_positions_are_reported_and_back_mutations_are_applied() {
        let g = Germlines::builtin();
        let (seq, _) = donor(g);
        let r = graft(g, &seq, &GraftParams { scheme: Scheme::Kabat, ..Default::default() }).unwrap();
        assert!(r.vernier.len() >= 10, "the zone is found: {}", r.vernier.len());
        let differing: Vec<&VernierPos> = r.vernier.iter().filter(|v| v.back_mutation().is_some()).collect();
        assert!(!differing.is_empty(), "a mouse donor differs from the human acceptor in the zone");
        for v in &differing {
            let bm = v.back_mutation().unwrap();
            assert!(bm.starts_with(v.acceptor as char) && bm.ends_with(v.donor as char), "{bm}");
            assert_eq!(v.kept, v.acceptor, "not applied unless asked");
        }
        let first = differing[0];
        let r2 = graft(
            g,
            &seq,
            &GraftParams { scheme: Scheme::Kabat, back_mutate: vec![first.label.clone()], ..Default::default() },
        )
        .unwrap();
        let v2 = r2.vernier.iter().find(|v| v.label == first.label).unwrap();
        assert!(v2.applied && v2.kept == v2.donor);
        assert_eq!(r2.grafted[v2.offset], v2.donor);
        // everything else is untouched
        let changed = (0..r.grafted.len()).filter(|&i| r.grafted[i] != r2.grafted[i]).count();
        assert_eq!(changed, 1);
        // a bare number works, an unknown position is a warning, nonsense is an error
        let r3 = graft(g, &seq, &GraftParams { back_mutate: vec!["999".into()], ..Default::default() }).unwrap();
        assert!(r3.warnings.iter().any(|w| w.contains("999")));
        assert!(graft(g, &seq, &GraftParams { back_mutate: vec!["x".into()], ..Default::default() }).is_err());
    }

    #[test]
    fn the_library_is_every_combination_of_the_possible_back_mutations() {
        let g = Germlines::builtin();
        let (seq, _) = donor(g);
        let r = graft(g, &seq, &GraftParams { scheme: Scheme::Kabat, ..Default::default() }).unwrap();
        let all = library_positions(&r, &[], false).unwrap();
        let possible = r.vernier.iter().filter(|v| v.back_mutation().is_some()).count();
        assert_eq!(all.len(), possible);
        assert!(all.len() >= 2 && all.windows(2).all(|w| w[0].offset < w[1].offset));
        assert_eq!(library_size(all.len()), 1u64 << all.len());
        // excluding a position (by label, or by bare number) leaves it out
        let first = &r.vernier.iter().find(|v| v.back_mutation().is_some()).unwrap().label;
        assert_eq!(library_positions(&r, std::slice::from_ref(first), false).unwrap().len(), all.len() - 1);
        assert_eq!(library_positions(&r, &[first[1..].to_string()], false).unwrap().len(), all.len() - 1);
        assert!(library_positions(&r, &["x".to_string()], false).is_err());
        // every index is a different sequence; 0 is the plain graft, the last has every donor residue
        let mut seen = std::collections::HashSet::new();
        for i in 0..library_size(all.len()) {
            let (s, _) = library_variant(&r.grafted, &all, i);
            assert!(seen.insert(s), "variant {i} repeats");
        }
        let (plain, label) = library_variant(&r.grafted, &all, 0);
        assert_eq!((plain, label.as_str()), (r.grafted.clone(), "plain"));
        let (full, label) = library_variant(&r.grafted, &all, library_size(all.len()) - 1);
        assert!(all.iter().all(|p| full[p.offset] == p.alt));
        assert_eq!(label.split(',').count(), all.len());
        // with the CDRs in, a Vernier position inside a CDR varies donor <-> germline
        let with_cdrs = library_positions(&r, &[], true).unwrap();
        let cdr_changes = r.vernier.iter().filter(|v| v.cdr_mutation().is_some()).count();
        assert_eq!(with_cdrs.len(), all.len() + cdr_changes);
        for p in with_cdrs.iter().filter(|p| !all.contains(p)) {
            assert_eq!(r.grafted[p.offset], p.base, "the plain graft holds the donor's residue");
            assert_ne!(p.base, p.alt);
        }
    }

    #[test]
    fn the_acceptor_can_be_chosen_and_wrong_choices_are_refused() {
        let g = Germlines::builtin();
        let (seq, _) = donor(g);
        let best = graft(g, &seq, &GraftParams::default()).unwrap();
        let other = best.acceptors[1].gene.clone();
        let r = graft(g, &seq, &GraftParams { v_gene: Some(other.clone()), ..Default::default() }).unwrap();
        assert_eq!(r.v_gene, other);
        assert!(graft(g, &seq, &GraftParams { v_gene: Some("NOPE".into()), ..Default::default() }).is_err());
        assert!(graft(g, &seq, &GraftParams { species: "dragon".into(), ..Default::default() }).is_err());
        assert!(graft(g, b"MKTAYIAKQRQISFVKSHFSRQ", &GraftParams::default()).is_err(), "not an antibody");
    }
}
