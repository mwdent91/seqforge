//! Antibody numbering — **EU numbering of constant regions**, for whole chains and for
//! any piece of one (an Fc fusion, a lone CH2–CH3, a Fab arm, an scFv with a constant
//! domain).
//!
//! Constant domains are the same sequence in every antibody of an isotype, so they are
//! numbered by *reference alignment*, not by a profile model: each stretch of the query is
//! aligned locally to the reference constant regions (human IgG1–4, κ, λ, mouse IgG and
//! κ), and every aligned residue takes the EU number of the residue it lines up with in
//! the human IgG1 heavy (EU 118–447) or κ light (EU 108–214) constant region, which *is*
//! the EU definition. Nothing assumes the chain starts at residue 118 or that CH1 is
//! present, and variants stay numbered: a mismatched residue keeps its position's number
//! and records the reference residue (so L234A, N297A, M252Y… read where you expect).
//! A residue the query has that the reference does not takes the previous number plus an
//! insertion letter (`235A`); a residue the reference has that the query lacks simply
//! leaves a gap in the numbers (IgG2's missing 236).
//!
//! A variant is a difference from the wild type **of the same isotype**: the reference residue
//! a mutation names is the matched isotype's own (IgG4's Ser at 228, not IgG1's Pro), so a
//! wild-type IgG2, IgG4 or mouse chain has no variants.
//!
//! Every other reference gets its labels once, by an end-to-end alignment to the one that
//! defines them (IgG1, κ, or λ), and a chain is numbered through its *own* closest reference:
//! so a mouse or alpaca hinge, which shares little with IgG1's, is numbered too. For IgG2–4
//! the CH2 and CH3 domains line up one-to-one; the hinge follows the alignment (best-effort
//! where its length differs from IgG1's, and an IgG3 hinge run of more than 26 extra residues
//! leaves the surplus unnumbered). The λ constant region is numbered by Kabat's numbers as
//! IMGT tabulates them for human IGLC (107A–215, with 169, 201 and 202 unassigned).

use crate::align::{AlignMode, AlignParams, GAP};
use crate::align_pair::align_pair;
pub use crate::antibody_refs::Chain;
use crate::antibody_refs::{ConstRef, Via};
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::{Arc, Mutex, RwLock};

/// A stretch is numbered only if at least this many residues align to a reference…
pub const MIN_ALIGNED: usize = 30;
/// …and at least this share of the aligned residues are identical.
pub const MIN_IDENTITY: f64 = 0.5;
/// Constant stretches looked for in one sequence.
const MAX_STRETCHES: usize = 8;
/// A local alignment is trimmed to where, in a window of this many columns, at least
/// [`TRIM_IDENTICAL`] are identical: a domain of similar fold (a variable domain next to a
/// constant one) otherwise lets the alignment run on, thinly, past the true edge.
const TRIM_WINDOW: usize = 6;
const TRIM_IDENTICAL: usize = 4;
/// A local alignment can bridge two true matches, or run into a neighbouring domain, through
/// stretches that match no better than chance (about a quarter identical). It is cut into
/// runs where, over this many columns either side, at least [`DENSE_SHARE`] are identical,
/// and the run with the most identical residues is the hit.
const DENSE_HALF_WINDOW: usize = 7;
const DENSE_SHARE: f64 = 0.4;

/// EU number of the first residue of the human IgG1 heavy constant region (CH1).
const HEAVY_FIRST: u32 = 118;
/// EU number of the first residue of the human κ constant region.
const KAPPA_FIRST: u32 = 108;

/// The labels of the human λ constant region (`human lambda 1`, 106 residues), from IMGT's
/// correspondence between its C-domain numbering and Kabat (IGLC1*02): G is 107A, then 108 to
/// 168, then 170 to 200 (169 is not assigned), then 203 to 215 (201 and 202 are not).
fn lambda_labels() -> Vec<Label> {
    let mut labels: Vec<Label> = vec![Some((107, Some('A')))];
    labels.extend((108..=168).map(|n| Some((n, None))));
    labels.extend((170..=200).map(|n| Some((n, None))));
    labels.extend((203..=215).map(|n| Some((n, None))));
    labels
}

/// One numbered residue.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct NumberedResidue {
    /// Its index in the sequence (0-based).
    pub index: usize,
    pub number: u32,
    /// An insertion letter (`A` in `235A`).
    pub insertion: Option<char>,
    /// The domain: `CH1`, `Hinge`, `CH2`, `CH3`, `CL`.
    pub region: &'static str,
    /// The reference residue, when this one differs from it (a variant).
    pub differs: Option<char>,
}

impl NumberedResidue {
    /// The number as written: `297`, `235A`.
    pub fn label(&self) -> String {
        match self.insertion {
            Some(c) => format!("{}{c}", self.number),
            None => self.number.to_string(),
        }
    }
}

/// A stretch of a sequence recognized as a constant region.
#[derive(Debug, Clone, PartialEq)]
pub struct NumberedStretch {
    pub chain: Chain,
    /// The closest reference: `human IgG1`, `human kappa`, `mouse IgG2a`…
    pub reference: String,
    /// The stretch, `[start, end)` in the sequence.
    pub start: usize,
    pub end: usize,
    /// The share of aligned residues identical to the reference.
    pub identity: f64,
    /// Residues aligned to the reference.
    pub aligned: usize,
    /// Whether numbers were assigned (λ is found but not numbered yet).
    pub numbered: bool,
    pub residues: Vec<NumberedResidue>,
}

/// A local alignment of a query stretch to a reference, as columns.
struct Hit {
    /// The query stretch `[start, end)` in the query given.
    q: (usize, usize),
    /// Per alignment column: (query index, reference index), either missing at a gap.
    cols: Vec<(Option<usize>, Option<usize>)>,
    aligned: usize,
    identical: usize,
}

impl Hit {
    fn identity(&self) -> f64 {
        if self.aligned == 0 {
            0.0
        } else {
            self.identical as f64 / self.aligned as f64
        }
    }
}

/// A local alignment of `query` to `reference` as columns — the query and reference index at
/// each (either missing at a gap) — and whether each column is an identical pair.
pub(crate) type Columns = (Vec<(Option<usize>, Option<usize>)>, Vec<bool>);

pub(crate) fn local_columns(query: &[u8], reference: &[u8]) -> Option<Columns> {
    let params = AlignParams {
        mode: AlignMode::Local,
        ..AlignParams::protein()
    };
    let al = align_pair(
        &("q".to_string(), query.to_vec()),
        &("r".to_string(), reference.to_vec()),
        &params,
    )
    .ok()?;
    let (rq, rr) = (&al.rows[0], &al.rows[1]);
    let (mut qi, mut ri) = (al.spans[0].0, al.spans[1].0);
    let mut cols = Vec::with_capacity(rq.len());
    let mut same = Vec::with_capacity(rq.len());
    for (a, b) in rq.iter().zip(rr) {
        let q = (*a != GAP).then(|| {
            qi += 1;
            qi - 1
        });
        let r = (*b != GAP).then(|| {
            ri += 1;
            ri - 1
        });
        same.push(q.is_some() && r.is_some() && a.eq_ignore_ascii_case(b));
        cols.push((q, r));
    }
    Some((cols, same))
}

fn local_hit(query: &[u8], reference: &[u8]) -> Option<Hit> {
    let (cols, same) = local_columns(query, reference)?;
    // Keep the densest run of well-matching columns.
    let n = cols.len();
    let dense: Vec<bool> = (0..n)
        .map(|k| {
            let (a, b) = (k.saturating_sub(DENSE_HALF_WINDOW), (k + DENSE_HALF_WINDOW + 1).min(n));
            same[a..b].iter().filter(|s| **s).count() as f64 >= DENSE_SHARE * (b - a) as f64
        })
        .collect();
    let (mut best_run, mut best_score) = (None, 0usize);
    let mut k = 0;
    while k < n {
        if !dense[k] {
            k += 1;
            continue;
        }
        let start = k;
        while k < n && dense[k] {
            k += 1;
        }
        let score = same[start..k].iter().filter(|s| **s).count();
        if score > best_score {
            (best_run, best_score) = (Some((start, k)), score);
        }
    }
    let (run_start, run_end) = best_run?;
    let (cols, same) = (&cols[run_start..run_end], &same[run_start..run_end]);
    // Trim both ends to the first and last well-matched windows.
    let good = |k: usize| {
        same[k] && same[k..(k + TRIM_WINDOW).min(same.len())].iter().filter(|s| **s).count() >= TRIM_IDENTICAL
    };
    let first = (0..cols.len()).find(|&k| good(k))?;
    let last = (first..cols.len()).rev().find(|&k| {
        same[k] && same[k.saturating_sub(TRIM_WINDOW - 1)..=k].iter().filter(|s| **s).count() >= TRIM_IDENTICAL
    })?;
    let cols: Vec<_> = cols[first..=last].to_vec();
    let aligned = cols.iter().filter(|(q, r)| q.is_some() && r.is_some()).count();
    let identical = same[first..=last].iter().filter(|s| **s).count();
    let qs: Vec<usize> = cols.iter().filter_map(|(q, _)| *q).collect();
    let q = (*qs.first()?, qs.last()? + 1);
    Some(Hit {
        q,
        cols,
        aligned,
        identical,
    })
}

/// The labels and residues of a reference as it numbers itself.
pub type WildType = Vec<(String, char)>;

/// The EU label of one reference residue: its number and an insertion letter, or none when
/// it lies before anything numbered.
type Label = Option<(u32, Option<char>)>;

/// The reference constant regions in force, with the labels worked out for each.
///
/// Human IgG1 and κ define the numbers (EU 118–447, 108–214) and human λ1 takes Kabat's from a
/// table; every other reference is aligned end to end to the one it is numbered through, once,
/// and takes the labels of the residues it lines up with, so its hinge gets numbers even where
/// it shares little with IgG1's (mouse and alpaca hinges, IgG3's long one). A residue the
/// defining reference has no counterpart for takes the last number plus a letter; IgG2's
/// missing 236 follows the convention. A chain is then numbered through its *own* reference
/// (its closest match), a good alignment all the way along, rather than through IgG1.
pub(crate) struct RefSet {
    pub(crate) refs: Vec<ConstRef>,
    /// The labels of each reference's residues, parallel to `refs` (none when not numbered).
    labels: Vec<Vec<Label>>,
    /// Changes whenever a different set is put in force.
    pub(crate) id: u64,
    /// What each reference itself gets when it is numbered, filled in as asked.
    wild_types: Mutex<HashMap<String, Option<Arc<WildType>>>>,
}

static NEXT_REF_SET: AtomicU64 = AtomicU64::new(1);
static ACTIVE_REFS: RwLock<Option<Arc<RefSet>>> = RwLock::new(None);

impl RefSet {
    fn build(refs: Vec<ConstRef>) -> Result<Self, String> {
        // A reference is numbered through its family's defining reference, which must be there.
        for r in &refs {
            if let Some(name) = r.via.defining_name() {
                if !refs.iter().any(|x| x.name == name && x.via == r.via) {
                    return Err(format!(
                        "{:?} is numbered through {name}, which is not in the table with via {}",
                        r.name,
                        r.via.word()
                    ));
                }
            }
        }
        let labels = refs.iter().map(|r| compute_labels(&refs, r)).collect();
        Ok(Self {
            refs,
            labels,
            id: NEXT_REF_SET.fetch_add(1, Ordering::Relaxed),
            wild_types: Mutex::new(HashMap::new()),
        })
    }
}

/// The set in force: the shipped one until [`set_constant_references`] changes it.
pub(crate) fn active_refs() -> Arc<RefSet> {
    if let Some(s) = ACTIVE_REFS.read().unwrap_or_else(|e| e.into_inner()).clone() {
        return s;
    }
    let mut w = ACTIVE_REFS.write().unwrap_or_else(|e| e.into_inner());
    w.get_or_insert_with(|| {
        Arc::new(RefSet::build(crate::antibody_refs::builtin_references()).expect("the shipped references are valid"))
    })
    .clone()
}

/// Put `refs` in force. The three defining references (human IgG1, κ and λ1) must be in it
/// whenever something is numbered through them. Returns the new set's id.
pub fn set_constant_references(refs: Vec<ConstRef>) -> Result<u64, String> {
    let set = RefSet::build(refs)?;
    let id = set.id;
    *ACTIVE_REFS.write().unwrap_or_else(|e| e.into_inner()) = Some(Arc::new(set));
    Ok(id)
}

/// The references in force.
pub fn constant_references() -> Vec<ConstRef> {
    active_refs().refs.clone()
}

/// Changes whenever a different set of references is put in force (anything cached from a
/// numbering is out of date then).
pub fn constant_references_id() -> u64 {
    active_refs().id
}

/// The numbers a set would give `residues`, without putting it in force (what a table is
/// checked with before it is saved).
pub fn number_eu_with(refs: &[ConstRef], residues: &[u8]) -> Result<Vec<NumberedStretch>, String> {
    let set = RefSet::build(refs.to_vec())?;
    Ok(number_eu_in(&set, residues))
}

/// The labels of the human λ constant region come from a table, the others from a first number.
fn defining_first(via: Via) -> u32 {
    match via {
        Via::Heavy => HEAVY_FIRST,
        Via::Kappa => KAPPA_FIRST,
        Via::Lambda | Via::None => 0,
    }
}

fn compute_labels(refs: &[ConstRef], r: &ConstRef) -> Vec<Label> {
    let Some(defining_name) = r.via.defining_name() else { return Vec::new() };
    let Some(nref) = refs.iter().find(|x| x.name == defining_name) else { return Vec::new() };
    let n = r.sequence.len();
    // The labels of the reference that defines the numbers.
    let defining: Vec<Label> = if r.via == Via::Lambda {
        lambda_labels()
    } else {
        let first = defining_first(r.via);
        (0..nref.sequence.len()).map(|i| Some((first + i as u32, None))).collect()
    };
    if nref.name == r.name {
        return defining;
    }
    let params = AlignParams { mode: AlignMode::Global, ..AlignParams::protein() };
    let Ok(al) = align_pair(
        &("r".to_string(), r.sequence.as_bytes().to_vec()),
        &("n".to_string(), nref.sequence.as_bytes().to_vec()),
        &params,
    ) else {
        return vec![None; n];
    };
    let mut labels: Vec<Label> = vec![None; n];
    let (mut ri, mut ni) = (al.spans[0].0, al.spans[1].0);
    let mut last: Label = None;
    let mut inserted = 0u8;
    for (a, b) in al.rows[0].iter().zip(&al.rows[1]) {
        match (*a != GAP, *b != GAP) {
            (true, true) => {
                labels[ri] = defining.get(ni).copied().flatten();
                last = labels[ri];
                inserted = 0;
                ri += 1;
                ni += 1;
            }
            (true, false) => {
                if let Some((num, ins)) = last {
                    inserted += 1;
                    let letter = ins.map_or(0, |c| c as u8 - b'A' + 1) + inserted;
                    if letter <= 26 {
                        labels[ri] = Some((num, Some((b'A' + letter - 1) as char)));
                    }
                }
                ri += 1;
            }
            (false, true) => ni += 1,
            _ => {}
        }
    }
    if r.chain == Chain::Heavy {
        fix_lower_hinge(&mut labels);
    }
    labels
}

/// The EU domain of number `n` of a chain.
fn region_of_number(chain: Chain, n: u32) -> &'static str {
    match chain {
        Chain::Light => "CL",
        Chain::Heavy => match n {
            0..=117 => "",
            118..=215 => "CH1",
            216..=230 => "Hinge",
            231..=340 => "CH2",
            _ => "CH3",
        },
    }
}

/// The numbered residues of `hit`, an alignment of `query` to the reference `r` it matched
/// best: each takes the label of the reference residue it lines up with, and `differs` names
/// that residue when it is not the same (a variant of the wild type of the same isotype).
fn residues_via(hit: &Hit, query: &[u8], r: &ConstRef, labels: &[Label]) -> Vec<NumberedResidue> {
    let reference = r.sequence.as_bytes();
    let mut out = Vec::new();
    let mut last: Label = None;
    let mut inserted = 0u8;
    for &(q, ri) in &hit.cols {
        match (q, ri) {
            (Some(q), Some(ri)) => {
                inserted = 0;
                last = labels.get(ri).copied().flatten();
                let Some((number, insertion)) = last else { continue };
                let differs = (!query[q].eq_ignore_ascii_case(&reference[ri])).then_some(reference[ri] as char);
                out.push(NumberedResidue {
                    index: q,
                    number,
                    insertion,
                    region: region_of_number(r.chain, number),
                    differs,
                });
            }
            (Some(q), None) => {
                // An extra residue: the last label plus the next letter.
                if let Some((number, ins)) = last {
                    inserted += 1;
                    let letter = ins.map_or(0, |c| c as u8 - b'A' + 1) + inserted;
                    if letter <= 26 {
                        out.push(NumberedResidue {
                            index: q,
                            number,
                            insertion: Some((b'A' + letter - 1) as char),
                            region: region_of_number(r.chain, number),
                            differs: None,
                        });
                    }
                }
            }
            _ => {}
        }
    }
    out
}

/// IgG2 lacks residue 236 of the lower hinge (`APPVA-GP`); a plain alignment may put the one
/// missing position elsewhere in 231–240, where the substitution scores happen to be a
/// little better. When exactly one position of 231–240 is missing and nothing is inserted
/// there, renumber that run with the gap at 236, which is the convention.
fn fix_lower_hinge(labels: &mut [Label]) {
    let window: Vec<usize> = (0..labels.len())
        .filter(|&i| matches!(labels[i], Some((n, None)) if (231..=240).contains(&n)))
        .collect();
    if window.len() != 9 || window.windows(2).any(|w| w[1] != w[0] + 1) {
        return;
    }
    // Nothing inserted inside the run.
    if (window[0]..=window[8]).any(|i| matches!(labels[i], Some((_, Some(_))))) {
        return;
    }
    const WANT: [u32; 9] = [231, 232, 233, 234, 235, 237, 238, 239, 240];
    for (&i, n) in window.iter().zip(WANT) {
        labels[i] = Some((n, None));
    }
}

/// The names of the reference constant regions in force (`human IgG1`, `mouse kappa`...).
pub fn constant_reference_names() -> Vec<String> {
    active_refs().refs.iter().map(|r| r.name.clone()).collect()
}

/// The residues of the reference called `name`.
pub fn constant_reference(name: &str) -> Option<String> {
    active_refs().refs.iter().find(|r| r.name == name).map(|r| r.sequence.clone())
}

/// The labels (`297`, `235A`) and residues the wild-type reference `name` itself gets when it is
/// numbered, in order: what a chain of that isotype has, so what it can be missing (a deletion)
/// or have extra (an insertion). `None` for a reference that is not numbered.
pub fn reference_numbering(name: &str) -> Option<Arc<WildType>> {
    let set = active_refs();
    if let Some(hit) = set.wild_types.lock().ok().and_then(|m| m.get(name).cloned()) {
        return hit;
    }
    let r = set.refs.iter().find(|r| r.name == name)?;
    let numbered = (r.via != Via::None)
        .then(|| {
            let st = number_eu_in(&set, r.sequence.as_bytes());
            let first = st.iter().find(|s| s.reference == r.name)?;
            let seq = r.sequence.as_bytes();
            Some(Arc::new(first.residues.iter().map(|x| (x.label(), seq[x.index] as char)).collect::<WildType>()))
        })
        .flatten();
    if let Ok(mut m) = set.wild_types.lock() {
        m.insert(name.to_string(), numbered.clone());
    }
    numbered
}

/// Every residue of the reference `name` with its label when it has one (`297`, `235A`), in
/// order: unlike [`reference_numbering`] it keeps the residues that carry no number (the
/// stretch of an IgG3 hinge the alignment gives none), so it is the whole sequence. `None` for a
/// reference that is not numbered.
pub fn reference_residues(name: &str) -> Option<Vec<(Option<String>, char)>> {
    let set = active_refs();
    let r = set.refs.iter().find(|r| r.name == name)?;
    if r.via == Via::None {
        return None;
    }
    let st = number_eu_in(&set, r.sequence.as_bytes());
    let first = st.iter().find(|s| s.reference == r.name)?;
    let mut out: Vec<(Option<String>, char)> = r.sequence.chars().map(|c| (None, c)).collect();
    for x in &first.residues {
        out[x.index].0 = Some(x.label());
    }
    Some(out)
}

/// Find the constant regions in `residues` and number them by the EU scheme (light chains by
/// the κ numbering that continues from the variable domain at 108). A residue that is
/// not a letter (a gap, a stop) is skipped but keeps its index.
pub fn number_eu(residues: &[u8]) -> Vec<NumberedStretch> {
    number_eu_in(&active_refs(), residues)
}

fn number_eu_in(set: &RefSet, residues: &[u8]) -> Vec<NumberedStretch> {
    // The search is many local alignments; the numbering band and the Antibody Properties tab
    // all ask for the same sequence (and a different set of references is a different answer).
    static MEMO: crate::memo::Memo<Vec<NumberedStretch>> = crate::memo::Memo::new(6);
    (*MEMO.get_or_salted(residues, set.id, || number_eu_uncached(set, residues))).clone()
}

fn number_eu_uncached(set: &RefSet, residues: &[u8]) -> Vec<NumberedStretch> {
    // The letters only, with their positions in the input.
    let kept: Vec<usize> = (0..residues.len())
        .filter(|&i| residues[i].is_ascii_alphabetic())
        .collect();
    let orig: Vec<u8> = kept.iter().map(|&i| residues[i].to_ascii_uppercase()).collect();
    let mut work = orig.clone();
    let mut stretches: Vec<NumberedStretch> = Vec::new();
    for _ in 0..MAX_STRETCHES {
        // The best reference for what is left: the most identical residues.
        let best = set
            .refs
            .iter()
            .enumerate()
            .filter_map(|(i, r)| local_hit(&work, r.sequence.as_bytes()).map(|h| (i, r, h)))
            .filter(|(_, _, h)| h.aligned >= MIN_ALIGNED && h.identity() >= MIN_IDENTITY)
            .max_by_key(|(_, _, h)| h.identical);
        let Some((ri, r, hit)) = best else { break };
        let (q0, q1) = hit.q;
        // Number it through the reference it matched: its residues take the labels of the
        // residues they line up with.
        let numbering = (r.via != Via::None).then(|| residues_via(&hit, &orig, r, &set.labels[ri]));
        let mut residues_out = numbering.unwrap_or_default();
        for res in &mut residues_out {
            res.index = kept[res.index];
        }
        let numbered = !residues_out.is_empty();
        stretches.push(NumberedStretch {
            chain: r.chain,
            reference: r.name.clone(),
            start: kept[q0],
            end: kept[q1 - 1] + 1,
            identity: hit.identity(),
            aligned: hit.aligned,
            numbered,
            residues: residues_out,
        });
        // Mask what was used, so the next pass looks at the rest.
        for x in &mut work[q0..q1] {
            *x = b'X';
        }
    }
    stretches.sort_by_key(|s| s.start);
    stretches
}

#[cfg(test)]
mod tests {
    use super::*;

    fn refseq(name: &str) -> String {
        constant_reference(name).unwrap()
    }

    /// Part of a human IgG1 heavy constant region: reference indices `a..b`.
    fn igg1(a: usize, b: usize) -> String {
        refseq("human IgG1")[a..b].to_string()
    }

    fn label_at(s: &NumberedStretch, index: usize) -> Option<String> {
        s.residues.iter().find(|r| r.index == index).map(NumberedResidue::label)
    }

    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAK";

    #[test]
    fn a_non_human_hinge_is_numbered_through_its_own_reference() {
        // An alpaca VHH fused to a mouse IgG1 Fc: the hinge shares almost nothing with human
        // IgG1's, so numbering it through IgG1 left everything before CH2's Ser 239 without a number.
        let seq = "QVQLQESGGGSVQTGRSLTLSCTFSGGTFRDYAMGWFRQAPGKEREYVAAVSWTGASQYYADSVKGRFSIARDNAKNTVTLQMNSLKPEDTAVYYCNALGVVATTPVPDDYWGQGTQVTVSSVPRDSGCKPCICTVPEVSSVFIFPPKPKDVLTITLTPKVTCVVVDISKDDPEVQFSWFVDDVEVHTAQTQPREEQFNSTFRSVSELPIMHQDWLNGKEFKCRVNSAAFPAPIEKTISKTKGRPKAPQVYTIPPPKEQMAKDKVSLTCMITDFFPEDITVEWQWNGQPAENYKNTQPIMNTNGSYFVYSKLNVQKSNWEAGNTFTCSVLHEGLHNHHTEKSLSHSPGK";
        let st = number_eu(seq.as_bytes());
        assert_eq!(st.len(), 1, "{st:?}");
        let s = &st[0];
        assert_eq!((s.reference.as_str(), s.chain), ("mouse IgG1", Chain::Heavy));
        let hinge = seq.find("VPRDSGCKPCICT").unwrap();
        // The hinge, lower hinge and CH2 are numbered, from the first residue of the hinge on.
        assert_eq!(s.start, hinge);
        assert_eq!(label_at(s, hinge).as_deref(), Some("216"));
        assert_eq!(s.residues.iter().find(|r| r.index == hinge).unwrap().region, "Hinge");
        // The residues are numbered in order, each number once.
        let labels: Vec<String> = s.residues.iter().map(NumberedResidue::label).collect();
        let mut seen = std::collections::HashSet::new();
        assert!(labels.iter().all(|l| seen.insert(l.clone())), "{labels:?}");
        let nums: Vec<u32> = s.residues.iter().map(|r| r.number).collect();
        assert!(nums.windows(2).all(|w| w[0] <= w[1]), "{nums:?}");
        // The landmarks: CH2 starts after the hinge and the N-glycan is at 297.
        let n297 = seq.find("EQFNSTF").unwrap() + 3;
        assert_eq!(label_at(s, n297).as_deref(), Some("297"));
        // A hinge Cys changed to Ser is a variant of this isotype, named at its own number.
        let c = s.residues.iter().find(|r| r.index == hinge + 4).unwrap();
        assert_eq!(c.differs, Some('C'), "{}", c.label());
        assert_eq!(c.region, "Hinge");
    }

    #[test]
    fn the_whole_igg1_constant_region_is_eu_118_to_447() {
        let seq = igg1(0, 330);
        let s = number_eu(seq.as_bytes());
        assert_eq!(s.len(), 1);
        let s = &s[0];
        assert_eq!((s.reference.as_str(), s.chain, s.start, s.end), ("human IgG1", Chain::Heavy, 0, 330));
        assert!(s.numbered && s.identity > 0.99);
        assert_eq!(label_at(s, 0).as_deref(), Some("118"));
        assert_eq!(label_at(s, 329).as_deref(), Some("447"));
        // Landmarks every antibody engineer knows.
        let at = |label: &str, aa: u8| {
            let r = s.residues.iter().find(|r| r.label() == label).unwrap_or_else(|| panic!("{label}"));
            assert_eq!(seq.as_bytes()[r.index], aa, "{label}");
        };
        at("220", b'C'); // the hinge cysteine that pairs with the light chain
        at("226", b'C');
        at("229", b'C');
        at("234", b'L');
        at("235", b'L');
        at("252", b'M'); // YTE
        at("297", b'N'); // the N-glycan
        at("322", b'K');
        at("366", b'T'); // knobs into holes
        at("447", b'K');
        // The domains.
        let region = |i: usize| s.residues.iter().find(|r| r.index == i).unwrap().region;
        assert_eq!([region(0), region(100), region(120), region(300)], ["CH1", "Hinge", "CH2", "CH3"]);
    }

    #[test]
    fn a_partial_sequence_is_numbered_from_where_it_starts() {
        // An Fc fusion: a leader and a protein, a linker, then hinge-CH2-CH3 (no CH1).
        let fusion = format!("MGWSCIILFLVATATGVHSAQVQLQESGPGLVKPSETLSLTCTVSGGSISSYYWSGGGGS{}", igg1(98, 330));
        let stretches = number_eu(fusion.as_bytes());
        assert_eq!(stretches.len(), 1);
        let s = &stretches[0];
        let start = fusion.find("EPKSC").unwrap();
        assert_eq!((s.start, s.end), (start, fusion.len()));
        assert_eq!(label_at(s, start).as_deref(), Some("216"), "the hinge starts at E216");
        assert_eq!(label_at(s, fusion.find("NST").unwrap()).as_deref(), Some("297"));
        assert_eq!(label_at(s, 0), None, "the fusion partner is not numbered");
        // CH2-CH3 alone starts at A231.
        let ch23 = igg1(113, 330);
        let s = &number_eu(ch23.as_bytes())[0];
        assert_eq!(label_at(s, 0).as_deref(), Some("231"));
        // A heavy chain with its variable domain: only the constant part is numbered.
        let heavy = format!("{VH}{}", igg1(0, 330));
        let s = &number_eu(heavy.as_bytes())[0];
        assert_eq!(s.start, VH.len());
        assert_eq!(label_at(s, VH.len()).as_deref(), Some("118"));
    }

    #[test]
    fn variants_keep_their_numbers_and_name_the_residue_they_replace() {
        // LALA (L234A, L235A) and N297A.
        let mut v = igg1(0, 330).into_bytes();
        let pos = |label: u32| (label - 118) as usize;
        v[pos(234)] = b'A';
        v[pos(235)] = b'A';
        v[pos(297)] = b'A';
        let s = &number_eu(&v)[0];
        let r = |label: &str| s.residues.iter().find(|r| r.label() == label).unwrap();
        assert_eq!((r("234").differs, r("235").differs, r("297").differs), (Some('L'), Some('L'), Some('N')));
        assert_eq!(r("236").differs, None);
        assert_eq!(s.residues.len(), 330, "every residue is still numbered");
    }

    #[test]
    fn a_variant_is_a_difference_from_the_wild_type_of_the_same_isotype() {
        // A wild-type chain of any isotype has no variants, though IgG2-4 and mouse IgG
        // differ from IgG1 in many places.
        for name in ["human IgG2", "human IgG3", "human IgG4", "mouse IgG1", "mouse IgG2a", "mouse kappa"] {
            let seq = refseq(name);
            let s = &number_eu(seq.as_bytes())[0];
            assert_eq!(s.reference, name);
            assert!(s.numbered, "{name}");
            let diffs: Vec<_> = s.residues.iter().filter(|r| r.differs.is_some()).map(NumberedResidue::label).collect();
            assert!(diffs.is_empty(), "{name}: {diffs:?}");
        }
        // S228P in IgG4: the reference residue named is IgG4's own Ser, at 228.
        let ig4 = refseq("human IgG4");
        let hinge = ig4.find("CPSC").unwrap() + 2;
        let mut v = ig4.as_bytes().to_vec();
        v[hinge] = b'P';
        let s = &number_eu(&v)[0];
        assert_eq!(s.reference, "human IgG4");
        let changed: Vec<(String, char)> = s
            .residues
            .iter()
            .filter_map(|r| r.differs.map(|d| (r.label(), d)))
            .collect();
        assert_eq!(changed, [("228".to_string(), 'S')]);
    }

    #[test]
    fn a_missing_residue_leaves_a_gap_and_an_extra_one_takes_a_letter() {
        // IgG2 lacks 236 (APPVA-GP): the numbers jump from 235 to 237.
        let ig2 = refseq("human IgG2");
        let s = &number_eu(ig2.as_bytes())[0];
        assert_eq!(s.reference, "human IgG2");
        let nums: Vec<u32> = s.residues.iter().filter(|r| r.insertion.is_none()).map(|r| r.number).collect();
        assert!(nums.contains(&234) && nums.contains(&235) && nums.contains(&237) && !nums.contains(&236), "{:?}", &nums[110..130]);
        // V234 and A235 are where the convention puts them.
        let apps = ig2.find("APPVAGPS").unwrap();
        assert_eq!(label_at(s, apps + 3).as_deref(), Some("234"));
        assert_eq!(label_at(s, apps + 4).as_deref(), Some("235"));
        assert_eq!(label_at(s, apps + 5).as_deref(), Some("237"));
        // Two extra residues inside CH2 of IgG1.
        let mut seq = igg1(0, 330);
        let at = seq.find("TCVVVDVSHE").unwrap() + 5; // after V264
        seq.insert_str(at, "GS");
        let s = &number_eu(seq.as_bytes())[0];
        let labels: Vec<String> = s.residues.iter().map(NumberedResidue::label).collect();
        // (After V264: the run of three Vs, so the extra residues follow the last of them.)
        assert!(labels.contains(&"264A".to_string()) && labels.contains(&"264B".to_string()), "{labels:?}");
        assert_eq!(s.residues.len(), 332);
    }

    #[test]
    fn the_hinge_cysteines_of_igg4_land_on_226_and_229() {
        let ig4 = refseq("human IgG4");
        let s = &number_eu(ig4.as_bytes())[0];
        assert_eq!(s.reference, "human IgG4");
        let hinge = ig4.find("ESKYGPPCPSCP").unwrap();
        let cys: Vec<String> = (0..12)
            .filter(|k| ig4.as_bytes()[hinge + k] == b'C')
            .filter_map(|k| label_at(s, hinge + k))
            .collect();
        // The CPSC motif is C226 P227 S228 C229 (S228P is the famous hinge variant).
        assert!(cys.contains(&"226".to_string()) && cys.contains(&"229".to_string()), "{cys:?}");
        let ser = hinge + ig4[hinge..].find("CPSC").unwrap() + 2;
        assert_eq!(label_at(s, ser).as_deref(), Some("228"));
    }

    #[test]
    fn the_light_chain_constant_region_is_kappa_108_to_214() {
        let kappa = refseq("human kappa");
        let vl = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGQGTKVEIK";
        let seq = format!("{vl}{kappa}");
        let s = &number_eu(seq.as_bytes())[0];
        assert_eq!((s.reference.as_str(), s.chain), ("human kappa", Chain::Light));
        assert_eq!(label_at(s, vl.len()).as_deref(), Some("108"));
        assert_eq!(label_at(s, seq.len() - 1).as_deref(), Some("214"));
        assert_eq!(seq.as_bytes()[s.residues.last().unwrap().index], b'C', "C214 pairs with the heavy chain");
    }

    #[test]
    fn the_lambda_constant_region_follows_imgts_kabat_table() {
        // IMGT's table for human IGLC (X51755): G is 107A, 169 is skipped, so are 201 and 202.
        let lambda = refseq("human lambda 1");
        let s = &number_eu(lambda.as_bytes())[0];
        assert!(s.numbered && s.residues.len() == lambda.len());
        let at = |label: &str, aa: u8| {
            let r = s.residues.iter().find(|r| r.label() == label).unwrap_or_else(|| panic!("{label}"));
            assert_eq!(lambda.as_bytes()[r.index], aa, "{label}");
            assert_eq!(r.region, "CL");
        };
        at("107A", b'G');
        at("108", b'Q');
        at("134", b'C'); // the intrachain Cys of the CL domain
        at("168", b'S');
        at("170", b'N'); // 169 is not assigned
        at("194", b'C');
        at("200", b'G');
        at("203", b'S'); // nor are 201 and 202
        at("214", b'C'); // the Cys that pairs with the heavy chain
        at("215", b'S');
        assert!(["169", "201", "202", "216"].iter().all(|l| !s.residues.iter().any(|r| r.label() == *l)));
        // Allele 2 and the mouse λ are numbered through it.
        let l2 = refseq("human lambda 2");
        let s2 = &number_eu(l2.as_bytes())[0];
        assert!(s2.numbered && s2.reference == "human lambda 2" && s2.residues.iter().all(|r| r.differs.is_none()));
        assert_eq!(s2.residues.last().unwrap().label(), "215");
        let m = refseq("mouse lambda");
        let sm = &number_eu(m.as_bytes())[0];
        assert!(sm.numbered && sm.reference == "mouse lambda");
        assert_eq!(label_at(sm, 0).as_deref(), Some("108"), "it has no leading Gly");
        let cys = sm.residues.iter().rev().find(|r| m.as_bytes()[r.index] == b'C').unwrap();
        assert_eq!(cys.label(), "214");
        // With a variable domain in front, the chain's constant part is numbered.
        let vl = "QSVLTQPPSASGTPGQRVTISCSGSSSNIGSNTVNWYQQLPGTAPKLLIYSNNQRPSGVPDRFSGSKSGTSASLAISGLQSEDEADYYCAAWDDSLNGVVFGGGTKLTVL";
        let both = format!("{vl}{lambda}");
        let s = &number_eu(both.as_bytes())[0];
        assert_eq!(label_at(s, vl.len()).as_deref(), Some("107A"));
    }

    #[test]
    fn mouse_constants_are_found_and_numbered_through_their_own_reference() {
        let lambda = refseq("human lambda 1");
        let s = &number_eu(lambda.as_bytes())[0];
        assert!(s.reference.starts_with("human lambda") && s.chain == Chain::Light && s.numbered);
        let mouse = refseq("mouse IgG1");
        let s = &number_eu(mouse.as_bytes())[0];
        assert_eq!(s.reference, "mouse IgG1");
        assert!(s.numbered);
        // The mouse CH2 N-glycan sits at 297 as well.
        let n = mouse.find("INSTFRS").unwrap() + 1; // the N of "QINSTF"
        assert_eq!(label_at(s, n).as_deref(), Some("297"));
    }

    #[test]
    fn unrelated_sequences_and_odd_input_give_nothing() {
        // Insulin, a short peptide, an empty input, and nucleotides' letters.
        for seq in [
            "GIVEQCCTSICSLYQLENYCNFVNQHLCGSHLVEALYLVCGERGFFYTPKT",
            "MKTAYIAKQR",
            "",
            "ACGTACGTACGTACGT",
        ] {
            assert!(number_eu(seq.as_bytes()).is_empty(), "{seq}");
        }
        // Gaps and stops are skipped without moving the other residues' indices.
        let with_gaps = format!("--{}*", igg1(0, 330));
        let s = &number_eu(with_gaps.as_bytes())[0];
        assert_eq!(s.start, 2);
        assert_eq!(label_at(s, 2).as_deref(), Some("118"));
    }

    #[test]
    fn two_constant_stretches_in_one_sequence_are_both_found() {
        // A bispecific-style chain: CH2-CH3, a long unrelated linker, then CH2-CH3 again.
        let linker = "GSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGSGS";
        let seq = format!("{}{linker}{}", igg1(113, 330), igg1(113, 330));
        let s = number_eu(seq.as_bytes());
        assert_eq!(s.len(), 2, "{:?}", s.iter().map(|x| (x.start, x.end)).collect::<Vec<_>>());
        assert!(s[0].end <= s[1].start);
        assert_eq!(label_at(&s[1], s[1].start).as_deref(), Some("231"));
    }
}
