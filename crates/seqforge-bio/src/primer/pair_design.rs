//! Primer **selection** — the fourth primer concern next to `evaluate` (QC), `anneal`
//! (find / classify) and `design` (tail composition): choose primers to amplify a stretch of
//! a template, optionally carrying point mutations built in by overlap-extension PCR.
//!
//! ## What it designs
//!
//! * **A pair** for a target `[start, end)`: the forward primer's 5' end sits at `start` and
//!   the reverse primer's 5' end at `end`, so the product is the target itself (move the ends
//!   outward by up to `slack` bases to find better primers). Each candidate is a primer of
//!   `len_min..=len_max` bases; the ones that meet every limit (Tm, GC, GC clamp, runs of one
//!   base, hairpin, 3' self-pairing) are scored, and the best forward and reverse primers are
//!   paired by how well their Tm match and whether their 3' ends pair with each other.
//! * **Mutations** (substitutions, deletions, insertions) by **overlap extension**: the same
//!   outer pair, plus for each change a pair of mutagenic primers that are exact reverse
//!   complements of each other across a window holding the change. Each outer primer with a
//!   mutagenic one makes a fragment; the fragments overlap in the windows and join in a second
//!   PCR with the outer pair.
//!
//! The Tm is the nearest-neighbor Tm of what anneals (`seqforge_thermo::tm`); a 5' tail is
//! never part of the design, it is added afterwards.
//!
//! The target is addressed in 0-based template coordinates; the template must be linear DNA.

use seqforge_core::Strand;

use crate::dna::reverse_complement;
use seqforge_thermo::{gc, hairpin_dg, tm};

/// The limits a primer must meet and what the search prefers.
#[derive(Debug, Clone, PartialEq)]
pub struct DesignParams {
    pub len_min: usize,
    pub len_opt: usize,
    pub len_max: usize,
    pub tm_min: f64,
    pub tm_opt: f64,
    pub tm_max: f64,
    /// GC content limits, percent.
    pub gc_min: f64,
    pub gc_max: f64,
    /// Require a G or C at the 3' end, and at most three G/C in its last five bases.
    pub gc_clamp: bool,
    /// The longest run of one base allowed.
    pub max_run: usize,
    /// Reject a primer whose hairpin is more stable than this (kcal/mol, negative).
    pub max_hairpin_dg: f64,
    /// The longest 3' stretch that may pair with itself or the other primer.
    pub max_end_pair: usize,
    /// The most the two primers' Tm may differ.
    pub max_tm_diff: f64,
    /// How far each outer primer's 5' end may move outward from the target end.
    pub slack: usize,
    /// For a mutagenic primer: the fewest matched bases on each side of the change.
    pub min_flank: usize,
    /// How many ranked primer sets to return.
    pub alternatives: usize,
}

impl Default for DesignParams {
    fn default() -> Self {
        Self {
            len_min: 18,
            len_opt: 22,
            len_max: 30,
            tm_min: 57.0,
            tm_opt: 60.0,
            tm_max: 64.0,
            gc_min: 40.0,
            gc_max: 60.0,
            gc_clamp: true,
            max_run: 4,
            max_hairpin_dg: -2.0,
            max_end_pair: 4,
            max_tm_diff: 3.0,
            slack: 0,
            min_flank: 10,
            alternatives: 5,
        }
    }
}

/// One change to the template, in 0-based half-open coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Edit {
    pub start: usize,
    pub end: usize,
    /// What replaces `start..end` (empty for a deletion; `start == end` for an insertion).
    pub new: Vec<u8>,
    /// How it was written, for messages.
    pub label: String,
}

impl Edit {
    /// How much longer (or shorter) the template gets.
    pub fn delta(&self) -> isize {
        self.new.len() as isize - (self.end - self.start) as isize
    }
}

/// Read a change written against 1-based template positions:
///
/// * `A123G` — the base at 123 is `A` (checked) and becomes `G`;
/// * `120-125:ACGTAC` — bases 120 to 125 are replaced by those bases (any length);
/// * `del120-125` (or `del123`) — bases removed;
/// * `ins120:ACG` — bases inserted after position 120.
pub fn parse_edit(text: &str, template: &[u8]) -> Result<Edit, String> {
    let t = text.trim();
    let label = t.to_string();
    let bad = || format!("cannot read the change {t:?}: use A123G, 120-125:ACGTAC, del120-125 or ins120:ACG");
    let bases = |s: &str| -> Result<Vec<u8>, String> {
        let b: Vec<u8> = s.trim().to_ascii_uppercase().into_bytes();
        if b.is_empty() || !b.iter().all(|c| matches!(c, b'A' | b'C' | b'G' | b'T')) {
            return Err(format!("{s:?} is not a DNA sequence (A, C, G, T)"));
        }
        Ok(b)
    };
    let pos = |s: &str| -> Result<usize, String> {
        s.trim().parse::<usize>().ok().filter(|&n| n >= 1).ok_or_else(bad)
    };
    let range = |s: &str| -> Result<(usize, usize), String> {
        match s.split_once('-') {
            Some((a, b)) => {
                let (a, b) = (pos(a)?, pos(b)?);
                if a > b {
                    return Err(bad());
                }
                Ok((a, b))
            }
            None => pos(s).map(|n| (n, n)),
        }
    };
    let within = |_a: usize, b: usize| -> Result<(), String> {
        if b > template.len() {
            Err(format!("{label}: position {b} is past the end of the sequence ({} bases)", template.len()))
        } else {
            Ok(())
        }
    };
    let lower = t.to_ascii_lowercase();
    if let Some(rest) = lower.strip_prefix("del") {
        let (a, b) = range(rest)?;
        within(a, b)?;
        return Ok(Edit { start: a - 1, end: b, new: Vec::new(), label });
    }
    if let Some(rest) = t.strip_prefix("ins").or_else(|| t.strip_prefix("INS")) {
        let (p, seq) = rest.split_once(':').ok_or_else(bad)?;
        let p = p.trim().parse::<usize>().map_err(|_| bad())?;
        within(p, p)?;
        return Ok(Edit { start: p, end: p, new: bases(seq)?, label });
    }
    if let Some((r, seq)) = t.split_once(':') {
        let (a, b) = range(r)?;
        within(a, b)?;
        return Ok(Edit { start: a - 1, end: b, new: bases(seq)?, label });
    }
    // A123G
    let b = t.as_bytes();
    if b.len() >= 3 && b[0].is_ascii_alphabetic() && b[b.len() - 1].is_ascii_alphabetic() {
        let (from, to) = (b[0].to_ascii_uppercase(), b[b.len() - 1].to_ascii_uppercase());
        let p = pos(&t[1..t.len() - 1])?;
        within(p, p)?;
        if !matches!(from, b'A' | b'C' | b'G' | b'T') || !matches!(to, b'A' | b'C' | b'G' | b'T') {
            return Err(bad());
        }
        let have = template[p - 1].to_ascii_uppercase();
        if have != from {
            return Err(format!(
                "{label}: base {p} is {} in this sequence, not {}",
                have as char, from as char
            ));
        }
        if from == to {
            return Err(format!("{label}: that is not a change"));
        }
        return Ok(Edit { start: p - 1, end: p, new: vec![to], label });
    }
    Err(bad())
}

/// One designed primer: what anneals (the tail is added by the caller).
#[derive(Debug, Clone, PartialEq)]
pub struct DesignedPrimer {
    /// `forward`, `reverse`, `mutagenic forward 1`, `mutagenic reverse 1`...
    pub role: String,
    /// The oligo 5'→3' that anneals (for a mutagenic primer, with the change in it).
    pub annealing: String,
    /// The footprint on the template's top strand, half-open.
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    pub tm: f64,
    pub gc: f64,
    pub hairpin_dg: f64,
}

/// A PCR product, in template coordinates before any tail.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct DesignedFragment {
    pub name: String,
    pub start: usize,
    pub end: usize,
    /// Its length after the changes inside it.
    pub len: usize,
}

/// A set of primers that makes the target together.
#[derive(Debug, Clone, PartialEq)]
pub struct PrimerSet {
    /// The outer pair first, then each change's mutagenic pair.
    pub primers: Vec<DesignedPrimer>,
    /// One fragment with no changes; with changes, the pieces that join in the second PCR,
    /// then the full product.
    pub fragments: Vec<DesignedFragment>,
    /// Lower is better.
    pub score: f64,
    /// Things worth knowing (a Tm difference, a weak end).
    pub notes: Vec<String>,
}

/// Why candidates were turned down, for the message when none are left.
#[derive(Debug, Default, Clone)]
struct Rejected {
    checked: usize,
    tm: usize,
    gc: usize,
    run: usize,
    clamp: usize,
    hairpin: usize,
    end_pair: usize,
    ambiguous: usize,
}

impl Rejected {
    fn why(&self) -> String {
        let mut parts = Vec::new();
        for (n, what) in [
            (self.tm, "Tm out of range"),
            (self.gc, "GC content out of range"),
            (self.clamp, "no GC clamp"),
            (self.run, "a long run of one base"),
            (self.hairpin, "a stable hairpin"),
            (self.end_pair, "a 3' end that pairs with itself"),
            (self.ambiguous, "not A, C, G or T"),
        ] {
            if n > 0 {
                parts.push(format!("{n} {what}"));
            }
        }
        format!("checked {}: {}", self.checked, parts.join(", "))
    }
}

#[derive(Debug, Clone)]
struct Candidate {
    start: usize,
    end: usize,
    /// The oligo 5'→3'.
    oligo: Vec<u8>,
    tm: f64,
    gc: f64,
    hairpin: f64,
    score: f64,
}

fn longest_run(s: &[u8]) -> usize {
    let (mut best, mut cur) = (0, 0);
    let mut prev = 0u8;
    for &b in s {
        cur = if b == prev { cur + 1 } else { 1 };
        prev = b;
        best = best.max(cur);
    }
    best
}

fn is_gc(b: u8) -> bool {
    matches!(b, b'G' | b'C')
}

/// The longest `k` such that the last `k` bases of `a` pair with some stretch of `b`.
fn end_pairing(a: &[u8], b: &[u8]) -> usize {
    let mut best = 0;
    for k in 2..=a.len().min(10) {
        let probe = reverse_complement(&a[a.len() - k..]);
        if b.windows(k).any(|w| w == probe.as_slice()) {
            best = k;
        }
    }
    best
}

/// Judge one oligo against the limits; `Err` names the first limit it breaks.
fn judge(oligo: &[u8], p: &DesignParams, rej: &mut Rejected) -> Option<(f64, f64, f64, f64)> {
    rej.checked += 1;
    if !oligo.iter().all(|b| matches!(b, b'A' | b'C' | b'G' | b'T')) {
        rej.ambiguous += 1;
        return None;
    }
    let s = String::from_utf8_lossy(oligo).into_owned();
    let g = gc(&s);
    if g < p.gc_min || g > p.gc_max {
        rej.gc += 1;
        return None;
    }
    if p.gc_clamp {
        let last5 = &oligo[oligo.len().saturating_sub(5)..];
        if !is_gc(oligo[oligo.len() - 1]) || last5.iter().filter(|&&b| is_gc(b)).count() > 3 {
            rej.clamp += 1;
            return None;
        }
    }
    if longest_run(oligo) > p.max_run {
        rej.run += 1;
        return None;
    }
    let Ok(t) = tm(&s) else {
        rej.tm += 1;
        return None;
    };
    if t < p.tm_min || t > p.tm_max {
        rej.tm += 1;
        return None;
    }
    let h = hairpin_dg(&s, 37.0).unwrap_or(0.0);
    if h < p.max_hairpin_dg {
        rej.hairpin += 1;
        return None;
    }
    if end_pairing(oligo, oligo) > p.max_end_pair {
        rej.end_pair += 1;
        return None;
    }
    let mut score = (t - p.tm_opt).abs() + 0.3 * (oligo.len() as f64 - p.len_opt as f64).abs();
    score += 0.05 * (g - 50.0).abs();
    if h < -1.0 {
        score += 0.5 * (-1.0 - h);
    }
    Some((t, g, h, score))
}

/// Forward candidates with their 5' end at each of `starts`, any length in range.
fn forward_candidates(
    t: &[u8],
    starts: impl Iterator<Item = usize>,
    p: &DesignParams,
    rej: &mut Rejected,
) -> Vec<Candidate> {
    let mut out = Vec::new();
    for s in starts {
        for len in p.len_min..=p.len_max {
            if s + len > t.len() {
                break;
            }
            let oligo = t[s..s + len].to_vec();
            if let Some((tm, gc, hairpin, score)) = judge(&oligo, p, rej) {
                out.push(Candidate { start: s, end: s + len, oligo, tm, gc, hairpin, score });
            }
        }
    }
    out
}

/// Reverse candidates with their 5' end at each of `ends` (exclusive top-strand coordinate).
fn reverse_candidates(
    t: &[u8],
    ends: impl Iterator<Item = usize>,
    p: &DesignParams,
    rej: &mut Rejected,
) -> Vec<Candidate> {
    let mut out = Vec::new();
    for e in ends {
        for len in p.len_min..=p.len_max {
            if len > e || e > t.len() {
                break;
            }
            let oligo = reverse_complement(&t[e - len..e]);
            if let Some((tm, gc, hairpin, score)) = judge(&oligo, p, rej) {
                out.push(Candidate { start: e - len, end: e, oligo, tm, gc, hairpin, score });
            }
        }
    }
    out
}

fn designed(role: &str, c: &Candidate, strand: Strand) -> DesignedPrimer {
    DesignedPrimer {
        role: role.to_string(),
        annealing: String::from_utf8_lossy(&c.oligo).into_owned(),
        start: c.start,
        end: c.end,
        strand,
        tm: c.tm,
        gc: c.gc,
        hairpin_dg: c.hairpin,
    }
}

/// A mutagenic primer pair for one change: the forward oligo over a window holding the
/// change, and its exact reverse complement.
fn mutagenic_pair(
    t: &[u8],
    edit: &Edit,
    n: usize,
    lo: usize,
    hi: usize,
    p: &DesignParams,
) -> Result<(DesignedPrimer, DesignedPrimer), String> {
    let flank_max = 30usize;
    let mut best: Option<(f64, usize, usize, Vec<u8>)> = None;
    for l in p.min_flank..=flank_max {
        for r in p.min_flank..=flank_max {
            if edit.start < lo + l || edit.end + r > hi {
                continue;
            }
            let left = &t[edit.start - l..edit.start];
            let right = &t[edit.end..edit.end + r];
            // Each side must anneal on its own: the 5' side to the reverse primer's
            // template, the 3' side to the forward one's.
            let (ls, rs) = (String::from_utf8_lossy(left), String::from_utf8_lossy(right));
            let (Ok(lt), Ok(rt)) = (tm(&ls), tm(&rs)) else { continue };
            if lt < p.tm_min || rt < p.tm_min || lt > p.tm_max + 8.0 || rt > p.tm_max + 8.0 {
                continue;
            }
            let mut oligo = left.to_vec();
            oligo.extend_from_slice(&edit.new);
            oligo.extend_from_slice(right);
            let mut score = oligo.len() as f64;
            // Prefer ends that are G or C, and the two flanks of similar strength.
            score += if is_gc(oligo[0]) { 0.0 } else { 1.5 };
            score += if is_gc(oligo[oligo.len() - 1]) { 0.0 } else { 1.5 };
            score += 0.3 * (lt - rt).abs();
            if longest_run(&oligo) > p.max_run + 1 {
                score += 5.0;
            }
            if best.as_ref().is_none_or(|b| score < b.0) {
                best = Some((score, l, r, oligo));
            }
        }
    }
    let (_, l, r, oligo) = best.ok_or_else(|| {
        format!(
            "cannot design primers for {}: there is not room around it for {} matched bases on each side (or their Tm is out of range); select a longer region",
            edit.label, p.min_flank
        )
    })?;
    let s = String::from_utf8_lossy(&oligo).into_owned();
    let rc = reverse_complement(&oligo);
    let rcs = String::from_utf8_lossy(&rc).into_owned();
    let (w0, w1) = (edit.start - l, edit.end + r);
    let mk = |role: String, seq: &str, strand: Strand| DesignedPrimer {
        role,
        annealing: seq.to_string(),
        start: w0,
        end: w1,
        strand,
        tm: tm(seq).unwrap_or(0.0),
        gc: gc(seq),
        hairpin_dg: hairpin_dg(seq, 37.0).unwrap_or(0.0),
    };
    Ok((
        mk(format!("mutagenic forward {n}"), &s, Strand::Forward),
        mk(format!("mutagenic reverse {n}"), &rcs, Strand::Reverse),
    ))
}

/// Design primers to amplify `template[start..end]`, with `edits` built in. Returns up to
/// `p.alternatives` sets, best first.
pub fn design(
    template: &[u8],
    start: usize,
    end: usize,
    edits: &[Edit],
    p: &DesignParams,
) -> Result<Vec<PrimerSet>, String> {
    let t: Vec<u8> = template.iter().map(u8::to_ascii_uppercase).collect();
    if start >= end || end > t.len() {
        return Err(format!("the target {start}..{end} is not inside a sequence of {} bases", t.len()));
    }
    if p.len_min < 10 || p.len_min > p.len_opt || p.len_opt > p.len_max {
        return Err("primer lengths must satisfy 10 <= min <= optimal <= max".to_string());
    }
    if p.tm_min > p.tm_opt || p.tm_opt > p.tm_max {
        return Err("primer Tm must satisfy min <= optimal <= max".to_string());
    }
    let mut edits: Vec<Edit> = edits.to_vec();
    edits.sort_by_key(|e| (e.start, e.end));
    for e in &edits {
        if e.start < start || e.end > end {
            return Err(format!("{} lies outside the target {}..{}", e.label, start + 1, end));
        }
    }

    let mut rej_f = Rejected::default();
    let mut rej_r = Rejected::default();
    let lo = start.saturating_sub(p.slack);
    let hi = (end + p.slack).min(t.len());
    let fwd = forward_candidates(&t, (lo..=start).rev(), p, &mut rej_f);
    let rev = reverse_candidates(&t, end..=hi, p, &mut rej_r);
    if fwd.is_empty() {
        return Err(format!("no forward primer meets the limits ({})", rej_f.why()));
    }
    if rev.is_empty() {
        return Err(format!("no reverse primer meets the limits ({})", rej_r.why()));
    }

    // Pair the best few of each by Tm match and 3' cross-pairing.
    let top = |mut v: Vec<Candidate>| {
        v.sort_by(|a, b| a.score.total_cmp(&b.score));
        v.truncate(40);
        v
    };
    let (fwd, rev) = (top(fwd), top(rev));
    let mut pairs: Vec<(f64, &Candidate, &Candidate)> = Vec::new();
    for f in &fwd {
        for r in &rev {
            let dtm = (f.tm - r.tm).abs();
            if dtm > p.max_tm_diff {
                continue;
            }
            let cross = end_pairing(&f.oligo, &r.oligo).max(end_pairing(&r.oligo, &f.oligo));
            if cross > p.max_end_pair {
                continue;
            }
            pairs.push((f.score + r.score + 0.8 * dtm + 0.5 * cross as f64, f, r));
        }
    }
    if pairs.is_empty() {
        return Err(format!(
            "no forward and reverse primer pair has Tm within {} degrees and 3' ends that do not pair; widen the Tm range or allow the ends to move outward",
            p.max_tm_diff
        ));
    }
    pairs.sort_by(|a, b| a.0.total_cmp(&b.0));

    let delta_total: isize = edits.iter().map(Edit::delta).sum();
    let mut sets: Vec<PrimerSet> = Vec::new();
    let mut last_error: Option<String> = None;
    for (score, f, r) in pairs {
        if sets.len() >= p.alternatives.max(1) {
            break;
        }
        // Skip a set that differs from one already kept only by the same two primers.
        if sets.iter().any(|s| s.primers[0].start == f.start && s.primers[0].end == f.end && s.primers[1].start == r.start && s.primers[1].end == r.end) {
            continue;
        }
        let mut primers = vec![designed("forward", f, Strand::Forward), designed("reverse", r, Strand::Reverse)];
        let mut notes = Vec::new();
        let dtm = (f.tm - r.tm).abs();
        if dtm > 1.5 {
            notes.push(format!("the two Tm differ by {dtm:.1} degrees"));
        }
        if f.start < start || r.end > end {
            notes.push(format!(
                "the product reaches {} bases before and {} after the target",
                start - f.start,
                r.end - end
            ));
        }
        // Mutagenic pairs: windows must sit between the outer primers' footprints.
        let mut windows: Vec<(usize, usize)> = Vec::new();
        let mut failed = false;
        for (i, e) in edits.iter().enumerate() {
            match mutagenic_pair(&t, e, i + 1, f.end, r.start, p) {
                Ok((a, b)) => {
                    windows.push((a.start, a.end));
                    primers.push(a);
                    primers.push(b);
                }
                Err(m) => {
                    last_error = Some(m);
                    failed = true;
                    break;
                }
            }
        }
        if failed {
            continue;
        }
        if windows.windows(2).any(|w| w[1].0 < w[0].1) {
            return Err("two changes are too close together for separate primers: write them as one change, such as 120-124:ACGTA".to_string());
        }
        let outer_len = |from: usize, to: usize| -> usize {
            let d: isize = edits.iter().filter(|e| e.start >= from && e.end <= to).map(Edit::delta).sum();
            (to as isize - from as isize + d).max(0) as usize
        };
        let mut fragments = Vec::new();
        if windows.is_empty() {
            fragments.push(DesignedFragment { name: "product".into(), start: f.start, end: r.end, len: r.end - f.start });
        } else {
            let mut from = f.start;
            for (i, w) in windows.iter().enumerate() {
                fragments.push(DesignedFragment {
                    name: format!("fragment {}", i + 1),
                    start: from,
                    end: w.1,
                    len: outer_len(from, w.1),
                });
                from = w.0;
            }
            fragments.push(DesignedFragment {
                name: format!("fragment {}", windows.len() + 1),
                start: from,
                end: r.end,
                len: outer_len(from, r.end),
            });
            let full = (r.end as isize - f.start as isize + delta_total).max(0) as usize;
            fragments.push(DesignedFragment { name: "product".into(), start: f.start, end: r.end, len: full });
        }
        sets.push(PrimerSet { primers, fragments, score, notes });
    }
    if sets.is_empty() {
        return Err(last_error.unwrap_or_else(|| "no primer set could be made".to_string()));
    }
    Ok(sets)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A 600-base template with mixed composition, deterministic.
    fn template() -> Vec<u8> {
        let mut x: u64 = 12345;
        (0..600)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn edits_are_read_in_four_forms_and_checked_against_the_template() {
        let t = b"ACGTACGTAC".to_vec();
        let e = parse_edit("T4A", &t).unwrap();
        assert_eq!((e.start, e.end, e.new.clone()), (3, 4, b"A".to_vec()));
        assert!(parse_edit("G4A", &t).unwrap_err().contains("is T"), "the old base is checked");
        let e = parse_edit("2-4:GGG", &t).unwrap();
        assert_eq!((e.start, e.end, e.new.len()), (1, 4, 3));
        let e = parse_edit("del3-5", &t).unwrap();
        assert_eq!((e.start, e.end, e.delta()), (2, 5, -3));
        let e = parse_edit("ins6:TT", &t).unwrap();
        assert_eq!((e.start, e.end, e.delta()), (6, 6, 2));
        assert!(parse_edit("A99G", &t).unwrap_err().contains("past the end"));
        assert!(parse_edit("nonsense", &t).is_err());
    }

    #[test]
    fn a_pair_amplifies_exactly_the_target_and_meets_its_limits() {
        let t = template();
        let sets = design(&t, 100, 400, &[], &DesignParams::default()).unwrap();
        let s = &sets[0];
        assert_eq!(s.primers.len(), 2);
        let (f, r) = (&s.primers[0], &s.primers[1]);
        assert_eq!(f.start, 100, "the forward primer starts at the target start");
        assert_eq!(r.end, 400, "the reverse primer ends at the target end");
        assert_eq!(f.annealing.as_bytes(), &t[f.start..f.end]);
        assert_eq!(r.annealing.as_bytes(), reverse_complement(&t[r.start..r.end]).as_slice());
        for pr in &s.primers {
            assert!((57.0..=64.0).contains(&pr.tm), "{}", pr.tm);
            assert!((40.0..=60.0).contains(&pr.gc), "{}", pr.gc);
            assert!(matches!(pr.annealing.as_bytes().last(), Some(b'G' | b'C')), "GC clamp");
        }
        assert_eq!(s.fragments[0].len, 300);
        assert!(sets.len() > 1, "alternatives are offered");
        assert!(sets.windows(2).all(|w| w[0].score <= w[1].score), "best first");
    }

    #[test]
    fn slack_lets_the_ends_move_outward() {
        let t = template();
        let tight = DesignParams { tm_min: 63.0, tm_opt: 64.0, tm_max: 65.0, gc_clamp: false, ..Default::default() };
        // Too strict at fixed ends, possible once the ends may move.
        let fixed = design(&t, 200, 300, &[], &tight);
        let loose = design(&t, 200, 300, &[], &DesignParams { slack: 40, ..tight.clone() });
        assert!(loose.is_ok(), "{loose:?}");
        if fixed.is_err() {
            let s = &loose.unwrap()[0];
            assert!(s.primers[0].start < 200 || s.primers[1].end > 300);
        }
    }

    #[test]
    fn an_impossible_limit_says_what_ruled_the_candidates_out() {
        let t = template();
        let p = DesignParams { tm_min: 90.0, tm_opt: 91.0, tm_max: 92.0, ..Default::default() };
        let e = design(&t, 100, 300, &[], &p).unwrap_err();
        assert!(e.contains("no forward primer") && e.contains("Tm out of range"), "{e}");
    }

    #[test]
    fn a_point_mutation_makes_complementary_mutagenic_primers_and_overlapping_fragments() {
        let t = template();
        let from = t[250];
        let to = if from == b'A' { b'G' } else { b'A' };
        let edit = parse_edit(&format!("{}251{}", from as char, to as char), &t).unwrap();
        let sets = design(&t, 100, 400, std::slice::from_ref(&edit), &DesignParams::default()).unwrap();
        let s = &sets[0];
        assert_eq!(s.primers.len(), 4);
        let (mf, mr) = (&s.primers[2], &s.primers[3]);
        assert_eq!(mf.annealing.as_bytes(), reverse_complement(mr.annealing.as_bytes()).as_slice(), "the pair is exactly complementary");
        // the change is in the oligo: it differs from the template window in that one base
        let w = &t[mf.start..mf.end];
        let diffs: Vec<usize> = (0..w.len()).filter(|&i| w[i] != mf.annealing.as_bytes()[i]).collect();
        assert_eq!(diffs, vec![250 - mf.start]);
        assert_eq!(mf.annealing.as_bytes()[250 - mf.start], to);
        // two fragments that overlap by the window, and the full product
        assert_eq!(s.fragments.len(), 3);
        assert_eq!(s.fragments[0].end, mf.end);
        assert_eq!(s.fragments[1].start, mf.start);
        assert_eq!(s.fragments[2].len, 300, "a substitution keeps the length");
    }

    #[test]
    fn a_deletion_and_an_insertion_change_the_product_length() {
        let t = template();
        let del = parse_edit("del250-252", &t).unwrap();
        let ins = parse_edit("ins300:ACGTA", &t).unwrap();
        let sets = design(&t, 100, 400, &[del, ins], &DesignParams::default()).unwrap();
        let full = sets[0].fragments.last().unwrap();
        assert_eq!(full.len, 300 - 3 + 5);
        assert_eq!(sets[0].primers.len(), 6, "an outer pair and a mutagenic pair for each change");
    }

    #[test]
    fn a_change_too_near_the_end_or_outside_the_target_is_refused() {
        let t = template();
        let near = parse_edit("A101G", &t);
        if let Ok(e) = near {
            // either the base is not A (parse error) or there is no room
            let r = design(&t, 100, 400, &[e], &DesignParams::default());
            assert!(r.is_err());
        }
        let out = parse_edit("del10", &t).unwrap();
        assert!(design(&t, 100, 400, &[out], &DesignParams::default()).unwrap_err().contains("outside the target"));
    }

}
