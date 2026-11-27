//! Antibody **variable domains**: find them in a sequence and number them (IMGT, Kabat,
//! Chothia, Martin, AHo).
//!
//! ANARCI aligns a sequence to profile HMMs (HMMER) to get an alignment onto the 128 IMGT
//! positions, and then renumbers that alignment by scheme. SeqForge makes the same alignment a
//! different way, with no HMM: the sequence is aligned (locally, by the aligner the rest of
//! the program uses) to **germline V genes** whose residues carry their IMGT positions, and
//! the framework residues take the positions of the germline residues they line up with, up to
//! the conserved Cys 104. The J region is found the same way and anchors the fourth
//! framework (IMGT 118–128); whatever lies between Cys 104 and it is CDR3. The result is
//! the state vector the scheme code (`antibody_scheme`, a port of ANARCI's) takes.
//!
//! The germlines are ANARCI's IMGT-gapped V and J tables, exported once by
//! `tools/anarci_export.py` into `data/anarci/germlines.json`.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use crate::antibody::local_columns;
use crate::antibody_scheme::{Scheme, Sv, fill_deletes, number};

/// A domain needs at least this many residues identical to its closest germline V gene…
const MIN_IDENTICAL: usize = 40;
/// …and at least this share of the aligned residues.
const MIN_IDENTITY: f64 = 0.45;
/// FR4 needs this many identical residues to the J germline (of the 11 of IMGT 118–128).
const MIN_FR4_IDENTICAL: usize = 4;
/// How far past Cys 104 to look for the start of the J region.
const CDR3_WINDOW: usize = 70;
/// Variable domains looked for in one sequence (an scFv has two, a bispecific four).
const MAX_DOMAINS: usize = 6;
/// The germline V genes aligned in full: the ones sharing most 3-residue words with the sequence.
const SHORTLIST: usize = 10;
/// A germline must share at least this many 3-residue words to be considered at all.
const MIN_SHARED_WORDS: usize = 6;

/// One germline gene: its residues with their IMGT positions.
#[derive(Debug, Clone)]
pub struct Germline {
    pub species: String,
    pub gene: String,
    /// The residues, gaps removed.
    residues: Vec<u8>,
    /// IMGT position (1–128) of each residue.
    pos: Vec<i32>,
}

impl Germline {
    /// From an IMGT-gapped string (`-` or `.` for an empty position; index = position − 1).
    pub fn new(species: &str, gene: &str, gapped: &str) -> Self {
        let mut residues = Vec::new();
        let mut pos = Vec::new();
        for (i, b) in gapped.bytes().enumerate() {
            if b != b'-' && b != b'.' {
                residues.push(b.to_ascii_uppercase());
                pos.push(i as i32 + 1);
            }
        }
        Self {
            species: species.to_string(),
            gene: gene.to_string(),
            residues,
            pos,
        }
    }
}

impl Germline {
    /// The residue at IMGT position `imgt`, when the gene has one there.
    pub fn at(&self, imgt: i32) -> Option<u8> {
        self.pos.iter().position(|&p| p == imgt).map(|i| self.residues[i])
    }

    /// The residues, gaps removed.
    pub fn sequence(&self) -> &[u8] {
        &self.residues
    }
}

/// The V and J germlines of one chain type.
#[derive(Debug, Clone, Default)]
pub struct ChainGermlines {
    pub v: Vec<Germline>,
    pub j: Vec<Germline>,
}

/// All the germlines, by chain (`H`, `K`, `L`).
#[derive(Debug, Clone, Default)]
pub struct Germlines {
    chains: BTreeMap<char, ChainGermlines>,
}

type Table = BTreeMap<String, BTreeMap<String, BTreeMap<String, BTreeMap<String, String>>>>;

impl Germlines {
    /// Read the exported table: `{"V": {"H": {"human": {"IGHV1-2*01": "…128 chars…"}}}, "J": …}`.
    pub fn from_json(text: &str) -> Result<Self, String> {
        let table: Table = serde_json::from_str(text).map_err(|e| format!("germline table: {e}"))?;
        let mut g = Germlines::default();
        for (kind, by_chain) in &table {
            for (chain, by_species) in by_chain {
                let Some(c) = chain.chars().next() else { continue };
                let entry = g.chains.entry(c).or_default();
                for (species, genes) in by_species {
                    for (gene, gapped) in genes {
                        let germ = Germline::new(species, gene, gapped);
                        match kind.as_str() {
                            "V" => entry.v.push(germ),
                            "J" => entry.j.push(germ),
                            _ => {}
                        }
                    }
                }
            }
        }
        Ok(g)
    }

    /// The germlines that ship with the program.
    pub fn builtin() -> &'static Germlines {
        static G: OnceLock<Germlines> = OnceLock::new();
        G.get_or_init(|| {
            Germlines::from_json(include_str!("../data/anarci/germlines.json")).unwrap_or_default()
        })
    }

    /// The residue of germline V gene `gene` of `species` at IMGT position `imgt`, when the gene
    /// has one there.
    pub fn v_residue(&self, species: &str, gene: &str, imgt: i32) -> Option<u8> {
        let g = self
            .chains
            .values()
            .flat_map(|c| &c.v)
            .find(|g| g.species == species && g.gene == gene)?;
        g.pos.iter().position(|&p| p == imgt).map(|i| g.residues[i])
    }

    /// The germlines of one chain (`H`, `K` or `L`).
    pub fn chain(&self, chain: char) -> Option<&ChainGermlines> {
        self.chains.get(&chain)
    }

    /// No germlines at all (the table is missing or empty).
    pub fn is_empty(&self) -> bool {
        self.chains.values().all(|c| c.v.is_empty())
    }

    /// The species there are germlines for.
    pub fn species(&self) -> Vec<String> {
        let mut s: Vec<String> = self
            .chains
            .values()
            .flat_map(|c| c.v.iter().map(|g| g.species.clone()))
            .collect();
        s.sort();
        s.dedup();
        s
    }

    #[cfg(test)]
    pub(crate) fn from_parts(chain: char, v: Vec<Germline>, j: Vec<Germline>) -> Self {
        let mut g = Germlines::default();
        g.chains.insert(chain, ChainGermlines { v, j });
        g
    }
}

/// A variable domain found in a sequence.
#[derive(Debug, Clone)]
pub struct Domain {
    /// `H`, `K` or `L`.
    pub chain: char,
    pub species: String,
    pub v_gene: String,
    pub j_gene: Option<String>,
    /// The residues numbered, `[start, end)` in the sequence searched.
    pub start: usize,
    pub end: usize,
    /// Identity of the aligned residues to the closest V germline.
    pub identity: f64,
    /// The alignment to the IMGT positions.
    pub states: Vec<Sv>,
}

/// An alignment's columns: the query and germline index at each (either missing at a gap).
type Cols = Vec<(Option<usize>, Option<usize>)>;

/// The IMGT states of CDR3 residues `first..last` (indices into the sequence): matches on the
/// positions IMGT gaps the loop to (105 onward and 117 backward), with the extras of a long
/// loop as inserts on 111.
fn cdr3_states(first: usize, last: usize) -> Vec<Sv> {
    let n = last.saturating_sub(first);
    let (front, back) = if n <= 13 { (n.div_ceil(2), n / 2) } else { (7, 6) };
    let extras = n.saturating_sub(13);
    let mut out = Vec::with_capacity(n);
    let mut q = first;
    for k in 0..front {
        out.push(Sv::m(105 + k as i32, q));
        q += 1;
    }
    for _ in 0..extras {
        out.push(Sv::i(111, q));
        q += 1;
    }
    for k in 0..back {
        out.push(Sv::m(118 - back as i32 + k as i32, q));
        q += 1;
    }
    out
}

/// Find the variable domains of `work` (upper-case letters) among `g`'s germlines.
pub fn find_domains(g: &Germlines, query: &[u8]) -> Vec<Domain> {
    let mut work: Vec<u8> = query.to_vec();
    let mut domains = Vec::new();
    for _ in 0..MAX_DOMAINS {
        let Some(d) = find_one(g, &work, domains.is_empty()) else { break };
        // Mask what was used so the next pass looks at the rest.
        for x in &mut work[d.start..d.end] {
            *x = b'X';
        }
        domains.push(d);
    }
    domains.sort_by_key(|d| d.start);
    domains
}

/// The germlines of `v` that share the most 3-residue words with `work` — a cheap way to
/// skip aligning the hundreds that cannot be the closest.
fn shortlist<'a>(work: &[u8], v: &'a [Germline]) -> Vec<&'a Germline> {
    let words: std::collections::HashSet<[u8; 3]> =
        work.windows(3).map(|w| [w[0], w[1], w[2]]).collect();
    let mut scored: Vec<(usize, &Germline)> = v
        .iter()
        .map(|g| {
            let shared = g
                .residues
                .windows(3)
                .filter(|w| words.contains(&[w[0], w[1], w[2]]))
                .count();
            (shared, g)
        })
        .collect();
    scored.sort_by_key(|s| std::cmp::Reverse(s.0));
    scored
        .into_iter()
        .take(SHORTLIST)
        .filter(|(s, _)| *s >= MIN_SHARED_WORDS)
        .map(|(_, g)| g)
        .collect()
}

fn find_one(g: &Germlines, work: &[u8], first_domain: bool) -> Option<Domain> {
    // The closest V germline, by identical residues.
    let mut best: Option<(char, &Germline, Cols, usize, usize)> = None;
    for (&chain, cg) in &g.chains {
        for v in shortlist(work, &cg.v) {
            let Some((cols, same)) = local_columns(work, &v.residues) else { continue };
            let identical = same.iter().filter(|s| **s).count();
            let aligned = cols.iter().filter(|(q, r)| q.is_some() && r.is_some()).count();
            if best.as_ref().is_none_or(|b| identical > b.3) {
                best = Some((chain, v, cols, identical, aligned));
            }
        }
    }
    let (chain, v, cols, identical, aligned) = best?;
    if identical < MIN_IDENTICAL || (identical as f64) < MIN_IDENTITY * aligned as f64 {
        return None;
    }
    let cg = &g.chains[&chain];

    // Framework 1 to Cys 104 from the V alignment.
    let mut sv: Vec<Sv> = Vec::new();
    let mut last_p: Option<i32> = None;
    let mut q_last: Option<usize> = None;
    for &(q, gi) in &cols {
        match (q, gi) {
            (Some(q), Some(gi)) => {
                let p = v.pos[gi];
                if p > 104 {
                    break;
                }
                sv.push(Sv::m(p, q));
                last_p = Some(p);
                q_last = Some(q);
            }
            (Some(q), None) => {
                if let Some(p) = last_p {
                    sv.push(Sv::i(p, q));
                    q_last = Some(q);
                }
            }
            _ => {}
        }
    }
    let (mut last_p, mut q_last) = (last_p?, q_last?);
    // The alignment may stop short of Cys 104 (a mutated end of FR3): find the Cys.
    if last_p < 104 {
        let window = (104 - last_p) as usize + 3;
        let from = q_last + 1;
        let to = (from + window).min(work.len());
        if let Some(k) = (from..to).find(|&i| work[i] == b'C') {
            let mut p = last_p;
            for q in from..k {
                if p < 103 {
                    p += 1;
                    sv.push(Sv::m(p, q));
                } else {
                    sv.push(Sv::i(p, q));
                }
            }
            sv.push(Sv::m(104, k));
            last_p = 104;
            q_last = k;
        }
    }
    if last_p != 104 {
        return None;
    }
    let q104 = q_last;
    let q_first = sv.first()?.si?;

    // Framework 1 may start a few positions late when the first residues did not align.
    let first_p = sv[0].id;
    if first_domain && first_p > 1 && first_p <= 5 {
        let hs = (first_p - 1) as usize;
        let n_extend = if hs > q_first { q_first.min(hs - q_first) } else { hs };
        for k in 0..n_extend {
            sv.insert(
                k,
                Sv::m(first_p - n_extend as i32 + k as i32, q_first - n_extend + k),
            );
        }
    }

    // Framework 4 from the J germlines; CDR3 is what lies between.
    let from = q104 + 1;
    let to = (from + CDR3_WINDOW).min(work.len());
    let mut best_j: Option<(&Germline, Cols, usize)> = None;
    if from < to {
        for j in &cg.j {
            let Some((jc, _)) = local_columns(&work[from..to], &j.residues) else { continue };
            let fr4_identical = jc
                .iter()
                .filter(|(q, r)| match (q, r) {
                    (Some(q), Some(r)) => {
                        j.pos[*r] >= 118 && work[from + q].eq_ignore_ascii_case(&j.residues[*r])
                    }
                    _ => false,
                })
                .count();
            if best_j.as_ref().is_none_or(|b| fr4_identical > b.2) {
                best_j = Some((j, jc, fr4_identical));
            }
        }
    }
    let mut j_gene = None;
    let mut end = q104 + 1;
    if let Some((j, jc, fr4_identical)) = best_j.filter(|b| b.2 >= MIN_FR4_IDENTICAL) {
        let mut fr4: Vec<Sv> = Vec::new();
        let mut last = None;
        for &(q, r) in &jc {
            match (q, r) {
                (Some(q), Some(r)) => {
                    let p = j.pos[r];
                    if p >= 118 {
                        fr4.push(Sv::m(p, from + q));
                        last = Some(p);
                    }
                }
                (Some(q), None) => {
                    if let Some(p) = last {
                        fr4.push(Sv::i(p, from + q));
                    }
                }
                _ => {}
            }
        }
        let _ = fr4_identical;
        if let Some(first_fr4) = fr4.first().and_then(|s| s.si) {
            sv.extend(cdr3_states(from, first_fr4));
            let mut last_fr4_p = last.unwrap_or(118);
            let mut last_q = fr4.iter().rev().find_map(|s| s.si).unwrap_or(first_fr4);
            sv.extend(fr4);
            // A few residues past the aligned end of FR4 that are all that is left of the
            // sequence belong to it too (a J region that differs from germline at its end).
            if (123..128).contains(&last_fr4_p) {
                let room = (128 - last_fr4_p) as usize;
                let remaining = work.len() - (last_q + 1);
                if remaining > 0 && remaining <= room {
                    for _ in 0..remaining {
                        last_fr4_p += 1;
                        last_q += 1;
                        sv.push(Sv::m(last_fr4_p, last_q));
                    }
                }
            }
            end = last_q + 1;
            j_gene = Some(j.gene.clone());
        }
    }

    Some(Domain {
        chain,
        species: v.species.clone(),
        v_gene: v.gene.clone(),
        j_gene,
        start: sv.first()?.si?,
        end,
        identity: identical as f64 / aligned.max(1) as f64,
        states: fill_deletes(&sv),
    })
}

/// A variable domain and its numbering in one scheme.
#[derive(Debug, Clone)]
pub struct NumberedDomain {
    pub chain: char,
    pub species: String,
    pub v_gene: String,
    pub j_gene: Option<String>,
    pub start: usize,
    pub end: usize,
    pub identity: f64,
    pub scheme: Scheme,
    /// `(number, insertion code or "", residue index, region)`.
    pub residues: Vec<(i32, String, usize, &'static str)>,
}

/// The region (`FR1`…`FR4`, `CDR1`…`CDR3`) of position `number` in `scheme` for `chain`.
pub fn region_of(scheme: Scheme, chain: char, number: i32) -> &'static str {
    // Boundaries: last number of FR1, CDR1, FR2, CDR2, FR3, CDR3.
    let bounds: [i32; 6] = match (scheme, chain) {
        (Scheme::Imgt, _) => [26, 38, 55, 65, 104, 117],
        (Scheme::Kabat, 'H') => [30, 35, 49, 65, 94, 102],
        (Scheme::Chothia | Scheme::Martin, 'H') => [25, 32, 51, 56, 94, 102],
        (Scheme::Kabat | Scheme::Chothia | Scheme::Martin, _) => [23, 34, 49, 56, 88, 97],
        (Scheme::Aho, _) => [24, 42, 57, 77, 106, 138],
    };
    const NAMES: [&str; 7] = ["FR1", "CDR1", "FR2", "CDR2", "FR3", "CDR3", "FR4"];
    NAMES[bounds.iter().take_while(|&&b| number > b).count()]
}

/// The domains of `seq`: remembered for the shipped germlines, which every caller uses (finding
/// them is the slow part, and each scheme numbers the same domains).
fn domains_of(g: &Germlines, seq: &[u8]) -> std::sync::Arc<Vec<Domain>> {
    static MEMO: crate::memo::Memo<Vec<Domain>> = crate::memo::Memo::new(6);
    if std::ptr::eq(g, Germlines::builtin()) {
        MEMO.get_or(seq, || find_domains(g, seq))
    } else {
        std::sync::Arc::new(find_domains(g, seq))
    }
}

/// Find the variable domains of `residues` (letters; anything else is skipped and keeps its
/// index) and number each in `scheme`. Empty when there are no germlines or no domain.
pub fn number_variable(g: &Germlines, residues: &[u8], scheme: Scheme) -> Vec<NumberedDomain> {
    if g.is_empty() {
        return Vec::new();
    }
    let kept: Vec<usize> = (0..residues.len())
        .filter(|&i| residues[i].is_ascii_alphabetic())
        .collect();
    let seq: Vec<u8> = kept.iter().map(|&i| residues[i].to_ascii_uppercase()).collect();
    let mut out = Vec::new();
    for d in domains_of(g, &seq).iter().cloned() {
        let Some(n) = number(scheme, &d.states, &seq, d.chain) else { continue };
        let numbered: Vec<(i32, String, usize, &'static str)> = n
            .residues
            .into_iter()
            .map(|(num, ins, si)| (num, ins, kept[si], region_of(scheme, d.chain, num)))
            .collect();
        let Some(first) = numbered.first().map(|r| r.2) else { continue };
        let last = numbered.last().map_or(first, |r| r.2);
        out.push(NumberedDomain {
            chain: d.chain,
            species: d.species,
            v_gene: d.v_gene,
            j_gene: d.j_gene,
            start: first,
            end: last + 1,
            identity: d.identity,
            scheme,
            residues: numbered,
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A heavy-chain germline and J as IMGT-gapped 128-character strings, built from a known
    /// sequence by IMGT's own rules (position 10 and 73 empty; CDR1 of 8, CDR2 of 8).
    fn put(gapped: &mut [u8], ids: &[i32], text: &str) {
        assert_eq!(ids.len(), text.len());
        for (id, c) in ids.iter().zip(text.bytes()) {
            gapped[(*id - 1) as usize] = c;
        }
    }

    pub(super) fn heavy_v() -> String {
        let mut g = vec![b'-'; 128];
        let r = |a: i32, b: i32| (a..=b).collect::<Vec<_>>();
        let mut fr1 = r(1, 9);
        fr1.extend(r(11, 26));
        put(&mut g, &fr1, "EVQLVESGGGLVQPGGSLRLSCAAS");
        put(&mut g, &[27, 28, 29, 30, 35, 36, 37, 38], "GFTFSSYA");
        put(&mut g, &r(39, 55), "MSWVRQAPGKGLEWVSA");
        put(&mut g, &[56, 57, 58, 59, 62, 63, 64, 65], "ISGSGGST");
        let mut fr3 = r(66, 72);
        fr3.extend(r(74, 104));
        put(&mut g, &fr3, "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC");
        String::from_utf8(g).unwrap()
    }

    pub(super) fn heavy_j() -> String {
        let mut g = vec![b'-'; 128];
        put(&mut g, &(118..=128).collect::<Vec<_>>(), "WGQGTLVTVSS");
        String::from_utf8(g).unwrap()
    }

    pub(super) fn germlines() -> Germlines {
        Germlines::from_parts(
            'H',
            vec![Germline::new("human", "TESTV1*01", &heavy_v())],
            vec![Germline::new("human", "TESTJ1*01", &heavy_j())],
        )
    }

    /// A domain built from the germline: some framework mutations, a CDR3, the J region.
    fn domain_text(cdr3: &str) -> String {
        let v = heavy_v().replace('-', "");
        // Three framework point mutations (not at the conserved residues).
        let mut v: Vec<u8> = v.into_bytes();
        v[3] = b'M'; // L4M
        v[60] = b'T'; // a FR3 residue
        v[17] = b'T';
        format!("{}{cdr3}WGQGTLVTVSS", String::from_utf8(v).unwrap())
    }

    fn label_of(d: &NumberedDomain, seq: &[u8], c: u8, nth: usize) -> String {
        let (n, i, ..) = d.residues.iter().filter(|r| seq[r.2] == c).nth(nth).expect("residue");
        format!("{n}{i}")
    }

    #[test]
    fn a_heavy_domain_is_found_and_numbered_in_every_scheme() {
        let g = germlines();
        let text = domain_text("AKDYYGMDVF");
        let seq = text.as_bytes();
        let expected_w = [(Scheme::Imgt, "41"), (Scheme::Kabat, "36"), (Scheme::Chothia, "36"), (Scheme::Martin, "36")];
        for (scheme, w) in expected_w {
            let ds = number_variable(&g, seq, scheme);
            assert_eq!(ds.len(), 1, "{scheme:?}");
            let d = &ds[0];
            assert_eq!((d.chain, d.v_gene.as_str(), d.j_gene.as_deref()), ('H', "TESTV1*01", Some("TESTJ1*01")));
            assert_eq!((d.start, d.end), (0, text.len()), "{scheme:?}");
            assert_eq!(label_of(d, seq, b'W', 0), w, "{scheme:?} Trp");
            // Cys 23/22 and Cys 104/92 (the Cys that ends FR3 is the second C).
            let (c1, c2) = match scheme {
                Scheme::Imgt => ("23", "104"),
                _ => ("22", "92"),
            };
            assert_eq!((label_of(d, seq, b'C', 0).as_str(), label_of(d, seq, b'C', 1).as_str()), (c1, c2), "{scheme:?}");
            assert_eq!(d.residues.len(), text.len());
        }
        // Regions: the Cys 23 is in FR1 and the FR4 Trp in FR4, by each scheme's definitions.
        let d = &number_variable(&g, seq, Scheme::Imgt)[0];
        let region = |idx: usize| d.residues.iter().find(|r| r.2 == idx).unwrap().3;
        assert_eq!(region(21), "FR1");
        assert_eq!(region(seq.len() - 11), "FR4");
        assert!(d.residues.iter().any(|r| r.3 == "CDR3"));
    }

    #[test]
    fn a_leader_a_constant_region_and_a_second_domain_are_handled() {
        let g = germlines();
        let one = domain_text("ARGGYSSGW");
        let leader = "MGWSCIILFLVATATGVHS";
        let constant = "ASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSG";
        let text = format!("{leader}{one}{constant}");
        let ds = number_variable(&g, text.as_bytes(), Scheme::Imgt);
        assert_eq!(ds.len(), 1);
        assert_eq!((ds[0].start, ds[0].end), (leader.len(), leader.len() + one.len()));
        // An scFv-like pair with a linker between: two domains, in order.
        let linker = "GGGGSGGGGSGGGGS";
        let pair = format!("{one}{linker}{}", domain_text("ARDLWFDY"));
        let ds = number_variable(&g, pair.as_bytes(), Scheme::Imgt);
        assert_eq!(ds.len(), 2, "{:?}", ds.iter().map(|d| (d.start, d.end)).collect::<Vec<_>>());
        assert!(ds[0].end <= ds[1].start);
    }

    #[test]
    fn cdr_lengths_and_non_antibodies() {
        let g = germlines();
        // Short and long CDR3s number every residue once, with no repeated label.
        for cdr3 in ["ARY", "ARDY", "ARGGYSSGWYFDLWGGSYYAMDYYYGMDVWWRQ", "AKDRLSITIFGVVIIPYYYYYYGMDV"] {
            let text = domain_text(cdr3);
            for scheme in [Scheme::Imgt, Scheme::Kabat, Scheme::Chothia, Scheme::Martin, Scheme::Aho] {
                let ds = number_variable(&g, text.as_bytes(), scheme);
                let Some(d) = ds.first() else { panic!("{scheme:?} {cdr3}") };
                assert_eq!(d.residues.len(), text.len(), "{scheme:?} {cdr3}");
                let labels: std::collections::HashSet<String> =
                    d.residues.iter().map(|r| format!("{}{}", r.0, r.1)).collect();
                assert_eq!(labels.len(), d.residues.len(), "{scheme:?} {cdr3}: repeated label");
            }
        }
        // Something that is not an antibody is left alone.
        for text in ["MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ", "GIVEQCCTSICSLYQLENYCNFVNQHLCGSHLVEALYLVCGERGFFYTPKT", ""] {
            assert!(number_variable(&g, text.as_bytes(), Scheme::Imgt).is_empty(), "{text}");
        }
        // No germlines: nothing, not a panic.
        assert!(number_variable(&Germlines::default(), b"EVQLVESGGGLVQPGGSLRLSCAAS", Scheme::Imgt).is_empty());
    }

    #[test]
    fn regions_follow_each_schemes_own_definition() {
        assert_eq!(region_of(Scheme::Imgt, 'H', 27), "CDR1");
        assert_eq!(region_of(Scheme::Imgt, 'H', 118), "FR4");
        assert_eq!(region_of(Scheme::Kabat, 'H', 35), "CDR1");
        assert_eq!(region_of(Scheme::Kabat, 'H', 36), "FR2");
        assert_eq!(region_of(Scheme::Chothia, 'H', 26), "CDR1");
        assert_eq!(region_of(Scheme::Chothia, 'H', 33), "FR2");
        assert_eq!(region_of(Scheme::Kabat, 'K', 24), "CDR1");
        assert_eq!(region_of(Scheme::Kabat, 'K', 98), "FR4");
        assert_eq!(region_of(Scheme::Aho, 'H', 107), "CDR3");
    }

    /// ANARCI's own numbering of a range of sequences (`tools/anarci_export.py`) is the oracle:
    /// the engine must give the same label to the same residue in every scheme. Skipped until
    /// the fixtures have been exported into `data/anarci/`.
    #[test]
    fn the_numbering_agrees_with_anarci_on_the_exported_fixtures() {
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/anarci");
        let Ok(text) = std::fs::read_to_string(dir.join("fixtures.json")) else {
            eprintln!("no ANARCI fixtures exported; skipping");
            return;
        };
        let g = Germlines::builtin();
        if g.is_empty() {
            eprintln!("no germline table exported; skipping");
            return;
        }
        #[derive(serde::Deserialize)]
        struct Fixture {
            name: String,
            seq: String,
            residues: std::collections::BTreeMap<String, String>,
            start: usize,
            chain: String,
            numbering: std::collections::BTreeMap<String, String>,
        }
        let fixtures: Vec<Fixture> = serde_json::from_str(&text).expect("fixtures.json");
        // Three generated sequences ANARCI itself does not number completely: it stops inside
        // a 31-residue CDR3 (no FR4), and it leaves out the two N-terminal residues of a
        // truncated mouse VH because its alignment starts after them. SeqForge numbers
        // all the residues there, so these are expected to differ.
        const ANARCI_INCOMPLETE: [&str; 3] = [
            "human_H_IGHV6-1*02_IGHJ2*01",
            "human_L_IGLV3-12*02_IGLJ7*02",
            "mouse_H_IGHV10-3*03_IGHJ2*03",
        ];
        let mut failures: Vec<String> = Vec::new();
        for f in fixtures.iter().filter(|f| !ANARCI_INCOMPLETE.contains(&f.name.as_str())) {
            for (word, want) in &f.numbering {
                let scheme = Scheme::parse(word).expect("scheme");
                let domains = number_variable(g, f.seq.as_bytes(), scheme);
                let Some(d) = domains.iter().find(|d| d.start == f.start).or(domains.first()) else {
                    failures.push(format!("{} {word}: no domain found", f.name));
                    continue;
                };
                let got: Vec<String> = d.residues.iter().map(|r| format!("{}{}", r.0, r.1)).collect();
                let residues: String = d.residues.iter().map(|r| f.seq.as_bytes()[r.2] as char).collect();
                // ANARCI's `number()` calls kappa `L` too.
                let chain = if d.chain == 'K' { 'L' } else { d.chain };
                if chain.to_string() != f.chain {
                    failures.push(format!("{} {word}: chain {} vs ANARCI {}", f.name, d.chain, f.chain));
                } else if residues != f.residues[word] || got.join(" ") != *want {
                    // The first label that differs, for a readable report.
                    let want_labels: Vec<&str> = want.split(' ').collect();
                    let first = got.iter().zip(&want_labels).position(|(a, b)| a != b);
                    failures.push(format!(
                        "{} {word}: {} residues (ANARCI {}), first difference at #{:?}: {:?} vs {:?};                          start {} (ANARCI {}); mine {}..{} vs ANARCI {}..{}",
                        f.name,
                        got.len(),
                        want_labels.len(),
                        first,
                        first.map(|i| got[i].clone()),
                        first.map(|i| want_labels[i]),
                        d.start,
                        f.start,
                        &residues[..residues.len().min(8)],
                        &residues[residues.len().saturating_sub(8)..],
                        &f.residues[word][..f.residues[word].len().min(8)],
                        &f.residues[word][f.residues[word].len().saturating_sub(8)..],
                    ));
                }
            }
        }
        let total = (fixtures.len() - ANARCI_INCOMPLETE.len()) * 5;
        // How many differ, by scheme.
        let mut by_scheme = std::collections::BTreeMap::<String, usize>::new();
        for f in &failures {
            let word = f.split(' ').nth(1).unwrap_or("?").trim_end_matches(':').to_string();
            *by_scheme.entry(word).or_default() += 1;
        }
        eprintln!("differences by scheme (of {}): {by_scheme:?}", fixtures.len());
        if let Ok(dump) = std::env::var("SEQFORGE_DUMP_FAILURES") {
            let _ = std::fs::write(dump, failures.join("
"));
        }
        assert!(
            failures.is_empty(),
            "{} of {total} numberings differ from ANARCI; first few:\n{}",
            failures.len(),
            failures.iter().take(12).cloned().collect::<Vec<_>>().join("\n")
        );
    }

    /// Print one fixture's alignment (`SEQFORGE_DEBUG_FIXTURE=name`), for debugging.
    #[test]
    #[ignore]
    fn debug_one_fixture() {
        let Ok(name) = std::env::var("SEQFORGE_DEBUG_FIXTURE") else { return };
        let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("data/anarci");
        let text = std::fs::read_to_string(dir.join("fixtures.json")).unwrap();
        let v: serde_json::Value = serde_json::from_str(&text).unwrap();
        let f = v.as_array().unwrap().iter().find(|f| f["name"] == name.as_str()).expect("fixture");
        let seq = f["seq"].as_str().unwrap();
        eprintln!("seq {seq}");
        eprintln!("ANARCI imgt {}", f["numbering"]["imgt"].as_str().unwrap());
        for d in find_domains(Germlines::builtin(), seq.as_bytes()) {
            eprintln!("domain {} {} {:?} {}..{}", d.chain, d.v_gene, d.j_gene, d.start, d.end);
            let tail: Vec<String> = d.states.iter().rev().take(14).rev().map(|s| format!("{}{}:{:?}", s.id, s.kind as char, s.si)).collect();
            eprintln!("last states {}", tail.join(" "));
            let head: Vec<String> = d.states.iter().take(8).map(|s| format!("{}{}:{:?}", s.id, s.kind as char, s.si)).collect();
            eprintln!("first states {}", head.join(" "));
        }
        let n = number_variable(Germlines::builtin(), seq.as_bytes(), Scheme::Imgt);
        for d in n {
            let labels: Vec<String> = d.residues.iter().map(|r| format!("{}{}", r.0, r.1)).collect();
            eprintln!("mine imgt {}", labels.join(" "));
        }
    }

    #[test]
    fn the_exported_table_parses() {
        let json = format!(
            r#"{{"V":{{"H":{{"human":{{"TESTV1*01":"{}"}}}}}},"J":{{"H":{{"human":{{"TESTJ1*01":"{}"}}}}}}}}"#,
            heavy_v(),
            heavy_j()
        );
        let g = Germlines::from_json(&json).unwrap();
        assert!(!g.is_empty());
        assert_eq!(g.species(), ["human"]);
        assert!(Germlines::from_json("not json").is_err());
        // The table that ships may be empty until it has been exported.
        let _ = Germlines::builtin().is_empty();
    }
}
