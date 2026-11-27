//! Remove restriction-enzyme recognition sites from a sequence.
//!
//! A port of the lab's `remove_re_sites.py`. Every recognition site of the
//! chosen enzymes — found on both strands — is removed by changing as few bases
//! as possible, and never by creating a new site for any enzyme in the list.
//!
//! - Overlapping sites form a **cluster** and are solved together: fixing one
//!   must not recreate another.
//! - Candidate edits are tried fewest-changes-first; the first one that clears
//!   every site in the cluster without introducing a new one wins.
//! - With a [`CodingConstraint`] only **synonymous** codon changes are allowed
//!   inside coding sequence, so the protein is unchanged. Without one, any base
//!   may change.
//! - The whole thing repeats (up to [`MAX_PASSES`]) until the sequence is clean
//!   or no further progress is possible; what could not be removed is reported.
//!
//! Sites are located by direct IUPAC matching against the recognition sequence,
//! never by cut position, so Type IIs enzymes (BsaI, BsmBI, PaqCI, …), whose cut
//! lies outside the site, are handled exactly like any other.
//!
//! The sequence may be **circular**: sites that cross the origin are found and
//! fixed.

use std::collections::HashSet;
use std::ops::Range;

use seqforge_core::Strand;
use seqforge_restriction::{Enzyme, Iupac};

use crate::dna::reverse_complement;
use crate::translate::translate;

/// Global passes before giving up.
pub const MAX_PASSES: usize = 50;
/// Candidate edits tried for one cluster before it is reported unresolved.
const MAX_TRIALS: usize = 400_000;
/// Most units (codons or bases) changed together in one candidate.
const MAX_CHANGED_UNITS: usize = 8;

// ── Inputs ────────────────────────────────────────────────────────────────────

/// A recognition site to remove.
#[derive(Debug, Clone)]
pub struct SitePattern {
    pub name: String,
    pub site: Vec<Iupac>,
}

impl SitePattern {
    pub fn from_enzyme(e: &Enzyme) -> Self {
        Self {
            name: e.name.to_string(),
            site: e.recognition.to_vec(),
        }
    }

    /// The recognition site of the REBASE enzyme called `name` (case-insensitive,
    /// canonical spelling kept), or `None` if there is no such enzyme.
    pub fn for_enzyme_name(name: &str) -> Option<Self> {
        seqforge_restriction::enzyme_by_name(name.trim()).map(Self::from_enzyme)
    }

    /// Parse a site written with IUPAC letters (`GGTCTC`, `RGATCY`).
    pub fn parse(name: &str, site: &str) -> Result<Self, String> {
        let site: Result<Vec<Iupac>, String> = site
            .trim()
            .to_ascii_uppercase()
            .bytes()
            .map(|b| {
                iupac_from_byte(b).ok_or_else(|| format!("{:?} is not an IUPAC code", b as char))
            })
            .collect();
        let site = site?;
        if site.is_empty() {
            return Err("the recognition site is empty".to_string());
        }
        Ok(Self {
            name: name.to_string(),
            site,
        })
    }

    /// The site as letters.
    pub fn site_string(&self) -> String {
        self.site.iter().map(|&i| i as u8 as char).collect()
    }
}

fn iupac_from_byte(b: u8) -> Option<Iupac> {
    Some(match b {
        b'A' => Iupac::A,
        b'C' => Iupac::C,
        b'G' => Iupac::G,
        b'T' => Iupac::T,
        b'R' => Iupac::R,
        b'Y' => Iupac::Y,
        b'S' => Iupac::S,
        b'W' => Iupac::W,
        b'K' => Iupac::K,
        b'M' => Iupac::M,
        b'B' => Iupac::B,
        b'D' => Iupac::D,
        b'H' => Iupac::H,
        b'V' => Iupac::V,
        b'N' => Iupac::N,
        _ => return None,
    })
}

/// A coding sequence the edit must not change the protein of.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CodingRegion {
    /// Forward-strand `[start, end)` of the sequence the codons live in.
    pub start: usize,
    pub end: usize,
    /// Read on the reverse strand.
    pub reverse: bool,
    /// GenBank `codon_start` (1..=3): bases to skip at the 5' end of the reading
    /// direction before the first full codon.
    pub codon_start: usize,
}

/// Where the protein must be preserved.
#[derive(Debug, Clone, Default)]
pub struct CodingConstraint {
    /// Coding sequences whose codons may only change synonymously.
    pub regions: Vec<CodingRegion>,
    /// Bases that must not change at all (coding sequence the editor cannot
    /// model — spliced or origin-spanning).
    pub locked: Vec<Range<usize>>,
}

impl CodingConstraint {
    /// The whole sequence read as one forward ORF from base 1 — what the
    /// original script assumed for a bare coding sequence.
    pub fn whole_sequence(len: usize) -> Self {
        Self {
            regions: vec![CodingRegion {
                start: 0,
                end: len,
                reverse: false,
                codon_start: 1,
            }],
            locked: Vec::new(),
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct CleanOptions {
    /// The molecule is circular (sites may cross the origin).
    pub circular: bool,
    /// `Some`: change only synonymously inside coding sequence. `None`: any base
    /// may change.
    pub coding: Option<CodingConstraint>,
}

// ── Outputs ───────────────────────────────────────────────────────────────────

/// One recognition site that was removed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteChange {
    pub enzyme: String,
    /// The recognition sequence, as written for the enzyme.
    pub site: String,
    /// 0-based start of the site on the forward strand.
    pub position: usize,
    /// `Forward` if the forward strand matches the site, `Reverse` if the
    /// forward bases are its reverse complement.
    pub strand: Strand,
    /// Forward-strand bases at the site before and after.
    pub before: String,
    pub after: String,
    /// The global pass that removed it.
    pub pass: usize,
}

/// Recognition sites of one enzyme before and after.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct EnzymeCount {
    pub enzyme: String,
    pub site: String,
    pub before: usize,
    pub after: usize,
}

/// A site that could not be removed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct UnresolvedSite {
    pub enzyme: String,
    pub position: usize,
    pub strand: Strand,
}

#[derive(Debug, Clone)]
pub struct CleanResult {
    /// The cleaned sequence (same length as the input).
    pub sequence: Vec<u8>,
    pub changes: Vec<SiteChange>,
    /// Every base position that differs from the input, ascending.
    pub changed_positions: Vec<usize>,
    pub counts: Vec<EnzymeCount>,
    pub unresolved: Vec<UnresolvedSite>,
    pub passes: usize,
    /// Set when a cluster search stopped at its trial limit.
    pub gave_up_early: bool,
}

// ── Site matching ─────────────────────────────────────────────────────────────

struct Pat {
    name: String,
    site: String,
    fwd: Vec<Iupac>,
    /// Reverse complement; `None` when the site is its own reverse complement
    /// (so a physical site is never counted twice).
    rc: Option<Vec<Iupac>>,
}

impl Pat {
    fn new(p: &SitePattern) -> Self {
        let fwd = p.site.clone();
        let rc: Vec<Iupac> = fwd.iter().rev().map(|i| i.complement()).collect();
        let same = rc == fwd;
        Self {
            name: p.name.clone(),
            site: p.site_string(),
            fwd,
            rc: (!same).then_some(rc),
        }
    }

    fn len(&self) -> usize {
        self.fwd.len()
    }
}

/// A site occurrence: start (forward, 0-based), strand, enzyme index.
type Hit = (usize, Strand, usize);

fn matches_at(seq: &[u8], pat: &[Iupac], p: usize, circular: bool) -> bool {
    let n = seq.len();
    if !circular && p + pat.len() > n {
        return false;
    }
    if pat.len() > n {
        return false;
    }
    pat.iter()
        .enumerate()
        .all(|(i, iu)| iu.matches(seq[(p + i) % n]))
}

fn hits_at(seq: &[u8], pats: &[Pat], p: usize, circular: bool, out: &mut Vec<Hit>) {
    for (ei, pat) in pats.iter().enumerate() {
        let fwd = matches_at(seq, &pat.fwd, p, circular);
        if fwd {
            out.push((p, Strand::Forward, ei));
        }
        if let Some(rc) = &pat.rc
            && !fwd
            && matches_at(seq, rc, p, circular)
        {
            out.push((p, Strand::Reverse, ei));
        }
    }
}

fn all_hits(seq: &[u8], pats: &[Pat], circular: bool) -> Vec<Hit> {
    let mut hits = Vec::new();
    for p in 0..seq.len() {
        hits_at(seq, pats, p, circular, &mut hits);
    }
    hits.sort_by_key(|h| (h.0, h.2, h.1 == Strand::Reverse));
    hits
}

/// Hits whose recognition site overlaps the window `[w0, w0 + wlen)` (positions
/// taken modulo the length on a circle).
fn hits_overlapping(
    seq: &[u8],
    pats: &[Pat],
    w0: usize,
    wlen: usize,
    max_len: usize,
    circular: bool,
) -> Vec<Hit> {
    let n = seq.len();
    let mut out = Vec::new();
    let reach = max_len.saturating_sub(1);
    if circular {
        // Starts from `reach` before the window up to its last base.
        let total = (wlen + reach).min(n);
        for i in 0..total {
            let p = (w0 + n - reach.min(n) + i) % n;
            hits_at(seq, pats, p, true, &mut out);
        }
        // The loop may visit a start twice when the zone wraps all the way round.
        out.sort_by_key(|h| (h.0, h.2, h.1 == Strand::Reverse));
        out.dedup();
    } else {
        let lo = w0.saturating_sub(reach);
        let hi = (w0 + wlen).min(n);
        for p in lo..hi {
            hits_at(seq, pats, p, false, &mut out);
        }
    }
    out
}

// ── Editable units ────────────────────────────────────────────────────────────

/// Something that changes as a whole: a base, or a codon.
struct Unit {
    /// Forward-strand positions (1 for a base, 3 for a codon), ascending.
    pos: Vec<usize>,
    /// Replacement bytes for `pos`, all different from the current ones.
    alts: Vec<Vec<u8>>,
}

struct Editor {
    /// Codon unit index covering each position, if any.
    codon_of: Vec<Option<usize>>,
    codons: Vec<CodonUnit>,
    locked: Vec<bool>,
}

struct CodonUnit {
    pos: [usize; 3],
    reverse: bool,
}

impl Editor {
    fn new(n: usize, coding: Option<&CodingConstraint>) -> Self {
        let mut ed = Editor {
            codon_of: vec![None; n],
            codons: Vec::new(),
            locked: vec![false; n],
        };
        let Some(c) = coding else {
            return ed;
        };
        for r in &c.locked {
            for p in r.clone().filter(|&p| p < n) {
                ed.locked[p] = true;
            }
        }
        // A base inside two coding sequences cannot be changed safely.
        let mut cover = vec![0u8; n];
        for r in &c.regions {
            let end = r.end.min(n);
            for c in cover.iter_mut().take(end).skip(r.start) {
                *c = c.saturating_add(1);
            }
        }
        for (p, &cnt) in cover.iter().enumerate() {
            if cnt > 1 {
                ed.locked[p] = true;
            }
        }
        for r in &c.regions {
            let end = r.end.min(n);
            if r.start >= end {
                continue;
            }
            let skip = r.codon_start.clamp(1, 3) - 1;
            if !r.reverse {
                let mut p = r.start + skip;
                while p + 3 <= end {
                    ed.add_codon([p, p + 1, p + 2], false);
                    p += 3;
                }
            } else {
                // Reading runs right to left from `end - skip`.
                let mut hi = end.saturating_sub(skip);
                while hi >= r.start + 3 {
                    ed.add_codon([hi - 3, hi - 2, hi - 1], true);
                    hi -= 3;
                }
            }
        }
        ed
    }

    fn add_codon(&mut self, pos: [usize; 3], reverse: bool) {
        let idx = self.codons.len();
        for &p in &pos {
            self.codon_of[p] = Some(idx);
        }
        self.codons.push(CodonUnit { pos, reverse });
    }

    /// The unit that edits position `p`, with its alternatives against `seq`.
    fn unit_for(&self, seq: &[u8], p: usize) -> Option<Unit> {
        if let Some(ci) = self.codon_of[p] {
            let c = &self.codons[ci];
            let cur = [seq[c.pos[0]], seq[c.pos[1]], seq[c.pos[2]]];
            let alts = codon_alternatives(&cur, c.reverse)
                .into_iter()
                .filter(|alt| {
                    // Locked bases inside the codon must stay put.
                    c.pos
                        .iter()
                        .zip(alt.iter().zip(&cur))
                        .all(|(&q, (a, b))| !self.locked[q] || a == b)
                })
                .map(|a| a.to_vec())
                .collect::<Vec<_>>();
            (!alts.is_empty()).then(|| Unit {
                pos: c.pos.to_vec(),
                alts,
            })
        } else if self.locked[p] {
            None
        } else {
            let cur = seq[p].to_ascii_uppercase();
            let alts: Vec<Vec<u8>> = b"ACGT"
                .iter()
                .filter(|&&b| b != cur)
                .map(|&b| vec![b])
                .collect();
            Some(Unit { pos: vec![p], alts })
        }
    }
}

/// Every codon (as forward-strand bytes) that encodes the same amino acid as
/// `cur`, other than `cur` itself. `reverse`: `cur` is the forward strand of a
/// codon read on the reverse strand.
fn codon_alternatives(cur: &[u8; 3], reverse: bool) -> Vec<[u8; 3]> {
    let read: Vec<u8> = if reverse {
        reverse_complement(cur)
    } else {
        cur.to_vec()
    };
    let aa = translate(&read, Strand::Forward, 1);
    if aa == "X" || aa.is_empty() {
        return Vec::new();
    }
    let mut out = Vec::new();
    for &a in b"ACGT" {
        for &b in b"ACGT" {
            for &c in b"ACGT" {
                let codon = [a, b, c];
                if translate(&codon, Strand::Forward, 1) != aa {
                    continue;
                }
                let fwd: [u8; 3] = if reverse {
                    let rc = reverse_complement(&codon);
                    [rc[0], rc[1], rc[2]]
                } else {
                    codon
                };
                if fwd != *cur {
                    out.push(fwd);
                }
            }
        }
    }
    out
}

// ── Clusters ──────────────────────────────────────────────────────────────────

fn cluster_hits(hits: &[Hit], pats: &[Pat]) -> Vec<Vec<Hit>> {
    let mut clusters: Vec<Vec<Hit>> = Vec::new();
    let mut cur_end = 0usize;
    for &h in hits {
        let end = h.0 + pats[h.2].len();
        match clusters.last_mut() {
            Some(c) if h.0 < cur_end => {
                c.push(h);
                cur_end = cur_end.max(end);
            }
            _ => {
                clusters.push(vec![h]);
                cur_end = end;
            }
        }
    }
    clusters
}

/// Try candidate edits for one cluster, fewest changed units first. Returns the
/// `(position, base)` changes of the first candidate that removes every site in
/// the cluster and creates none. `trials` counts down the work budget.
fn solve_cluster(
    seq: &[u8],
    cluster: &[Hit],
    pats: &[Pat],
    ed: &Editor,
    circular: bool,
    trials: &mut usize,
) -> Option<Vec<(usize, u8)>> {
    let n = seq.len();
    let w0 = cluster.iter().map(|h| h.0).min()?;
    let w1 = cluster.iter().map(|h| h.0 + pats[h.2].len()).max()?;
    let wlen = (w1 - w0).min(n);
    let max_len = pats.iter().map(Pat::len).max().unwrap_or(1);

    // Units touching the window, once each.
    let mut units: Vec<Unit> = Vec::new();
    let mut seen: HashSet<Vec<usize>> = HashSet::new();
    for i in 0..wlen {
        let p = (w0 + i) % n;
        if !circular && p != w0 + i {
            break;
        }
        if let Some(u) = ed.unit_for(seq, p)
            && seen.insert(u.pos.clone())
        {
            units.push(u);
        }
    }
    if units.is_empty() {
        return None;
    }

    // Sites present around the window before any edit: anything new is a failure.
    let pre: HashSet<(usize, usize)> = hits_overlapping(seq, pats, w0, wlen, max_len, circular)
        .into_iter()
        .map(|h| (h.0, h.2))
        .collect();
    let targets: Vec<(usize, usize)> = cluster.iter().map(|h| (h.0, h.2)).collect();

    let mut trial = seq.to_vec();
    let max_k = units.len().min(MAX_CHANGED_UNITS);
    for k in 1..=max_k {
        let mut chosen: Vec<usize> = (0..k).collect();
        loop {
            if let Some(found) = try_combo(
                &mut trial, seq, &units, &chosen, pats, &targets, &pre, w0, wlen, max_len,
                circular, trials,
            ) {
                return Some(found);
            }
            if *trials == 0 {
                return None;
            }
            // Next combination of `k` units out of `units.len()`.
            let mut i = k;
            let mut advanced = false;
            while i > 0 {
                i -= 1;
                if chosen[i] != i + units.len() - k {
                    chosen[i] += 1;
                    for j in i + 1..k {
                        chosen[j] = chosen[j - 1] + 1;
                    }
                    advanced = true;
                    break;
                }
            }
            if !advanced {
                break;
            }
        }
    }
    None
}

/// Every assignment of alternatives to the chosen units.
#[allow(clippy::too_many_arguments)]
fn try_combo(
    trial: &mut [u8],
    original: &[u8],
    units: &[Unit],
    chosen: &[usize],
    pats: &[Pat],
    targets: &[(usize, usize)],
    pre: &HashSet<(usize, usize)>,
    w0: usize,
    wlen: usize,
    max_len: usize,
    circular: bool,
    trials: &mut usize,
) -> Option<Vec<(usize, u8)>> {
    let mut pick = vec![0usize; chosen.len()];
    loop {
        if *trials == 0 {
            return None;
        }
        *trials -= 1;
        for (slot, &ui) in chosen.iter().enumerate() {
            let u = &units[ui];
            for (&p, &b) in u.pos.iter().zip(&u.alts[pick[slot]]) {
                trial[p] = b;
            }
        }
        let ok = {
            let now = hits_overlapping(trial, pats, w0, wlen, max_len, circular);
            let keys: HashSet<(usize, usize)> = now.iter().map(|h| (h.0, h.2)).collect();
            targets.iter().all(|t| !keys.contains(t)) && keys.iter().all(|k| pre.contains(k))
        };
        if ok {
            let mut changes = Vec::new();
            for &ui in chosen {
                for &p in &units[ui].pos {
                    if trial[p] != original[p] {
                        changes.push((p, trial[p]));
                    }
                }
            }
            return Some(changes);
        }
        // Restore, then advance the odometer.
        for &ui in chosen {
            for &p in &units[ui].pos {
                trial[p] = original[p];
            }
        }
        let mut i = chosen.len();
        loop {
            if i == 0 {
                return None;
            }
            i -= 1;
            pick[i] += 1;
            if pick[i] < units[chosen[i]].alts.len() {
                break;
            }
            pick[i] = 0;
        }
    }
}

// ── Driver ────────────────────────────────────────────────────────────────────

/// How many times the sites occur in a linear `seq` with their start inside `[from, to)`,
/// on either strand (a site that is its own reverse complement counts once).
pub fn site_hits(seq: &[u8], sites: &[SitePattern], from: usize, to: usize) -> usize {
    let to = to.min(seq.len());
    let mut n = 0;
    for pat in sites.iter().map(Pat::new) {
        for p in from..to {
            if matches_at(seq, &pat.fwd, p, false) {
                n += 1;
            }
            if let Some(rc) = &pat.rc {
                if matches_at(seq, rc, p, false) {
                    n += 1;
                }
            }
        }
    }
    n
}

fn count_by_enzyme(seq: &[u8], pats: &[Pat], circular: bool) -> Vec<usize> {
    let mut counts = vec![0usize; pats.len()];
    for h in all_hits(seq, pats, circular) {
        counts[h.2] += 1;
    }
    counts
}

/// Remove every recognition site of `sites` from `seq`.
pub fn clean_sites(seq: &[u8], sites: &[SitePattern], opts: &CleanOptions) -> CleanResult {
    let n = seq.len();
    let original: Vec<u8> = seq.iter().map(u8::to_ascii_uppercase).collect();
    let pats: Vec<Pat> = sites.iter().map(Pat::new).collect();
    let circular = opts.circular;
    let ed = Editor::new(n, opts.coding.as_ref());

    let before = count_by_enzyme(&original, &pats, circular);
    let mut cur = original.clone();
    let mut changes = Vec::new();
    let mut gave_up_early = false;
    let mut passes = 0;

    for pass in 1..=MAX_PASSES {
        let hits = all_hits(&cur, &pats, circular);
        if hits.is_empty() {
            break;
        }
        passes = pass;
        let mut progressed = false;
        for cluster in cluster_hits(&hits, &pats) {
            // An earlier fix this pass may already have removed some of these.
            let live: Vec<Hit> = cluster
                .into_iter()
                .filter(|&(p, _, ei)| {
                    matches_at(&cur, &pats[ei].fwd, p, circular)
                        || pats[ei]
                            .rc
                            .as_ref()
                            .is_some_and(|rc| matches_at(&cur, rc, p, circular))
                })
                .collect();
            if live.is_empty() {
                continue;
            }
            let mut budget = MAX_TRIALS;
            match solve_cluster(&cur, &live, &pats, &ed, circular, &mut budget) {
                Some(edits) => {
                    let snapshot = cur.clone();
                    for &(p, b) in &edits {
                        cur[p] = b;
                    }
                    for &(p, strand, ei) in &live {
                        let len = pats[ei].len();
                        let at = |s: &[u8]| -> String {
                            (0..len).map(|i| s[(p + i) % n] as char).collect()
                        };
                        changes.push(SiteChange {
                            enzyme: pats[ei].name.clone(),
                            site: pats[ei].site.clone(),
                            position: p,
                            strand,
                            before: at(&snapshot),
                            after: at(&cur),
                            pass,
                        });
                    }
                    progressed = true;
                }
                None => {
                    if budget == 0 {
                        gave_up_early = true;
                    }
                }
            }
        }
        if !progressed {
            break;
        }
    }

    let after = count_by_enzyme(&cur, &pats, circular);
    let unresolved = all_hits(&cur, &pats, circular)
        .into_iter()
        .map(|(p, strand, ei)| UnresolvedSite {
            enzyme: pats[ei].name.clone(),
            position: p,
            strand,
        })
        .collect();
    let changed_positions = (0..n).filter(|&i| cur[i] != original[i]).collect();
    let counts = pats
        .iter()
        .enumerate()
        .map(|(i, p)| EnzymeCount {
            enzyme: p.name.clone(),
            site: p.site.clone(),
            before: before[i],
            after: after[i],
        })
        .collect();

    CleanResult {
        sequence: cur,
        changes,
        changed_positions,
        counts,
        unresolved,
        passes,
        gave_up_early,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn site(name: &str, s: &str) -> SitePattern {
        SitePattern::parse(name, s).unwrap()
    }

    fn real(name: &str) -> SitePattern {
        SitePattern::from_enzyme(seqforge_restriction::enzyme_by_name(name).unwrap())
    }

    fn protein(seq: &[u8]) -> String {
        translate(seq, Strand::Forward, 1)
    }

    fn count(seq: &[u8], s: &SitePattern, circular: bool) -> usize {
        let pats = [Pat::new(s)];
        all_hits(seq, &pats, circular).len()
    }

    fn whole(seq: &[u8]) -> CleanOptions {
        CleanOptions {
            circular: false,
            coding: Some(CodingConstraint::whole_sequence(seq.len() / 3 * 3)),
        }
    }

    #[test]
    fn clears_a_site_with_a_single_base_change() {
        let seq = b"AAAAAAGAATTCAAAAAA";
        let eco = real("EcoRI");
        let r = clean_sites(seq, std::slice::from_ref(&eco), &CleanOptions::default());
        assert_eq!(count(&r.sequence, &eco, false), 0);
        assert_eq!(r.changed_positions.len(), 1, "fewest changes first");
        assert_eq!(r.changes.len(), 1);
        let c = &r.changes[0];
        assert_eq!(
            (c.enzyme.as_str(), c.position, c.before.as_str()),
            ("EcoRI", 6, "GAATTC")
        );
        assert_eq!(c.strand, Strand::Forward);
        assert_ne!(c.after, "GAATTC");
        assert_eq!(r.counts[0].before, 1);
        assert_eq!(r.counts[0].after, 0);
        assert!(r.unresolved.is_empty());
    }

    #[test]
    fn preserving_the_protein_changes_only_synonymous_codons() {
        // ATG AAA GAA TTC GGG TAA  =  M K E F G *
        let seq = b"ATGAAAGAATTCGGGTAA";
        let eco = real("EcoRI");
        let r = clean_sites(seq, std::slice::from_ref(&eco), &whole(seq));
        assert_eq!(count(&r.sequence, &eco, false), 0);
        assert_eq!(protein(&r.sequence), protein(seq), "translation unchanged");
        assert_eq!(r.sequence.len(), seq.len());
        // Without the constraint the same site can be cleared by any base — but with
        // it only a third-position (or Leu/Arg-style) synonym is allowed.
        assert!(r.changed_positions.len() <= 2, "{:?}", r.changed_positions);
    }

    #[test]
    fn finds_and_clears_a_site_on_the_reverse_strand() {
        // BsaI is GGTCTC; its reverse complement is GAGACC.
        let seq = b"ATGAAAGAGACCGGGAAATAA";
        let bsa = real("BsaI");
        let before = all_hits(seq, &[Pat::new(&bsa)], false);
        assert_eq!(before.len(), 1);
        assert_eq!(before[0].1, Strand::Reverse);
        let r = clean_sites(seq, std::slice::from_ref(&bsa), &whole(seq));
        assert_eq!(count(&r.sequence, &bsa, false), 0);
        assert_eq!(protein(&r.sequence), protein(seq));
        assert_eq!(r.changes[0].strand, Strand::Reverse);
        assert_eq!(r.changes[0].before, "GAGACC");
    }

    #[test]
    fn a_palindromic_site_is_counted_once() {
        let seq = b"AAGAATTCAA";
        let eco = real("EcoRI");
        assert_eq!(
            count(seq, &eco, false),
            1,
            "GAATTC is its own reverse complement"
        );
    }

    #[test]
    fn overlapping_sites_are_solved_together_without_recreating_either() {
        // EcoRI GAATTC and a made-up site AATTCC overlap by five bases.
        let seq = b"AAAGAATTCCAAA";
        let a = real("EcoRI");
        let b = site("Overlap", "AATTCC");
        let both = [a.clone(), b.clone()];
        let r = clean_sites(seq, &both, &CleanOptions::default());
        assert_eq!(count(&r.sequence, &a, false), 0);
        assert_eq!(count(&r.sequence, &b, false), 0);
        assert!(r.unresolved.is_empty());
        assert_eq!(r.changes.len(), 2, "both sites reported");
    }

    #[test]
    fn never_creates_a_new_site_for_any_listed_enzyme() {
        // Clearing the first site by the obvious A->G would create GGATCC (BamHI)
        // next door; the answer must avoid it.
        let seq = b"TTGAATTCCTTGGATCCTT";
        let sites = [real("EcoRI"), real("BamHI")];
        let r = clean_sites(seq, &sites, &CleanOptions::default());
        for s in &sites {
            assert_eq!(count(&r.sequence, s, false), 0, "{}", s.name);
        }
    }

    #[test]
    fn finds_sites_across_the_origin_of_a_circular_molecule() {
        // EcoRI GAATTC split across the origin: ...GAA | TTC...
        let seq = b"TTCAAAAAAAAAAAAAAAGAA";
        let eco = real("EcoRI");
        assert_eq!(count(seq, &eco, true), 1);
        assert_eq!(
            count(seq, &eco, false),
            0,
            "a linear molecule has no such site"
        );
        let r = clean_sites(
            seq,
            std::slice::from_ref(&eco),
            &CleanOptions {
                circular: true,
                coding: None,
            },
        );
        assert_eq!(count(&r.sequence, &eco, true), 0);
        assert_eq!(r.changed_positions.len(), 1);
    }

    #[test]
    fn reports_what_it_cannot_remove_when_the_protein_must_not_change() {
        // ATG TGG = Met Trp: neither has a synonym, so a site spelled ATGTGG
        // cannot be removed without changing the protein.
        let seq = b"AAAATGTGGAAA";
        let odd = site("MetTrp", "ATGTGG");
        let r = clean_sites(seq, std::slice::from_ref(&odd), &whole(seq));
        assert_eq!(r.unresolved.len(), 1);
        assert_eq!(
            r.sequence,
            seq.to_vec(),
            "nothing is changed when nothing can be"
        );
        assert_eq!(r.counts[0].after, 1);
        // Free to change the protein, it goes.
        let free = clean_sites(seq, std::slice::from_ref(&odd), &CleanOptions::default());
        assert!(free.unresolved.is_empty());
    }

    #[test]
    fn reverse_strand_coding_keeps_its_protein() {
        // A reverse-strand ORF: write MKEFG* on the bottom strand, so the top
        // strand is its reverse complement.
        let orf = b"ATGAAAGAATTCGGGTAA";
        let top = reverse_complement(orf);
        let eco = real("EcoRI");
        let opts = CleanOptions {
            circular: false,
            coding: Some(CodingConstraint {
                regions: vec![CodingRegion {
                    start: 0,
                    end: top.len(),
                    reverse: true,
                    codon_start: 1,
                }],
                locked: Vec::new(),
            }),
        };
        let r = clean_sites(&top, std::slice::from_ref(&eco), &opts);
        assert_eq!(count(&r.sequence, &eco, false), 0);
        assert_eq!(protein(&reverse_complement(&r.sequence)), protein(orf));
    }

    #[test]
    fn bases_outside_coding_sequence_are_free_and_locked_bases_never_change() {
        // Site in a 5' UTR in front of a CDS: only the CDS is protected.
        let seq = b"GAATTCAAAATGAAATAA";
        let eco = real("EcoRI");
        let coding = CodingConstraint {
            regions: vec![CodingRegion {
                start: 9,
                end: 18,
                reverse: false,
                codon_start: 1,
            }],
            locked: Vec::new(),
        };
        let r = clean_sites(
            seq,
            std::slice::from_ref(&eco),
            &CleanOptions {
                circular: false,
                coding: Some(coding),
            },
        );
        assert!(r.unresolved.is_empty());
        assert_eq!(&r.sequence[9..], &seq[9..], "the CDS is untouched");

        // The same site, locked: cannot be cleared.
        let locked = CodingConstraint {
            regions: Vec::new(),
            locked: std::iter::once(0..6).collect(),
        };
        let r = clean_sites(
            seq,
            std::slice::from_ref(&eco),
            &CleanOptions {
                circular: false,
                coding: Some(locked),
            },
        );
        assert_eq!(r.unresolved.len(), 1);
        assert_eq!(r.sequence, seq.to_vec());
    }

    #[test]
    fn many_enzymes_and_many_sites_come_out_clean_and_protein_intact() {
        // A pseudo-gene packed with sites for several enzymes.
        let mut seq = b"ATG".to_vec();
        for chunk in [
            &b"GAATTC"[..],
            b"GGATCC",
            b"AAGCTT",
            b"GGTCTC",
            b"GAGACC",
            b"CGTCTC",
            b"GAAGAC",
            b"CCATGG",
        ] {
            seq.extend_from_slice(chunk);
            seq.extend_from_slice(b"GCT");
        }
        seq.extend_from_slice(b"TAA");
        assert_eq!(seq.len() % 3, 0);
        let sites: Vec<SitePattern> =
            ["EcoRI", "BamHI", "HindIII", "BsaI", "BsmBI", "BbsI", "NcoI"]
                .iter()
                .map(|n| real(n))
                .collect();
        let r = clean_sites(&seq, &sites, &whole(&seq));
        assert!(r.unresolved.is_empty(), "{:?}", r.unresolved);
        for s in &sites {
            assert_eq!(count(&r.sequence, s, false), 0, "{}", s.name);
        }
        assert_eq!(protein(&r.sequence), protein(&seq));
        assert!(r.counts.iter().map(|c| c.before).sum::<usize>() >= 8);
        assert!(r.counts.iter().all(|c| c.after == 0));
    }

    #[test]
    fn a_clean_sequence_is_returned_unchanged() {
        let seq = b"ATGAAAGGGTAA";
        let r = clean_sites(seq, &[real("EcoRI")], &whole(seq));
        assert_eq!(r.sequence, seq.to_vec());
        assert!(r.changes.is_empty() && r.changed_positions.is_empty());
        assert_eq!(r.passes, 0);
    }

    #[test]
    fn parsing_a_custom_site_validates_iupac_letters() {
        assert!(SitePattern::parse("x", "GGTCTC").is_ok());
        assert!(SitePattern::parse("x", "RGATCY").is_ok());
        assert!(SitePattern::parse("x", "GG!CTC").is_err());
        assert!(SitePattern::parse("x", "").is_err());
        assert_eq!(site("x", "ggtctc").site_string(), "GGTCTC");
    }
}
