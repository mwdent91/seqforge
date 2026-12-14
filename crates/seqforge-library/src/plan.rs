//! Everything a build needs, resolved from the user's choices: the codon for every
//! (position, residue) pair, repaired against the enzymes to avoid, or the single degenerate
//! sequence.

use std::collections::{BTreeMap, HashSet};
use std::ops::Range;

use seqforge_bio::CodonTable;

use crate::degenerate::{Candidate, CodonChoice, Usage};
use crate::enzymes::{Hit, MotifSet, scan, scan_all};
use crate::genetic::{aa_bit, aa_list, aa_set, codon_aa, expand_triplet, triplet};
use crate::revtrans::{CodonPicker, Rng, Scheme, can_reverse_translate};
use crate::sites::{LibraryType, Shape, Site};
use crate::stats::{self, SiteModel, WtFreq};
use crate::template::{Alphabet, Template};
use crate::{Count, LibError, err};

/// Degenerate sequence or the full enumerated library.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutputMode {
    Degenerate,
    Full,
}

/// Everything the user chose.
#[derive(Debug, Clone)]
pub struct Spec {
    pub library_type: LibraryType,
    pub shape: Shape,
    /// Write the parental sequence as the first record (full library only).
    pub include_parent: bool,
    pub sites: Vec<Site>,
    /// The scheme a saturation site uses unless it has its own.
    pub default_scheme: String,
    pub wt_freq: WtFreq,
    /// Amber suppression: TAG is read as Gln.
    pub amber: bool,
    pub output: OutputMode,
    pub host: CodonTable,
    pub scheme: Scheme,
    pub seed: u64,
    /// Enzyme sites to avoid (full library repairs them; a degenerate one reports them).
    pub avoid: MotifSet,
    /// Coverage depth for the "clones needed" figure.
    pub depth: f64,
}

impl Spec {
    pub fn new(library_type: LibraryType, host: CodonTable) -> Spec {
        Spec {
            library_type,
            shape: Shape::Combinatorial,
            include_parent: false,
            sites: Vec::new(),
            default_scheme: "NNK".into(),
            wt_freq: WtFreq::Uniform,
            amber: false,
            output: OutputMode::Degenerate,
            host,
            scheme: Scheme::MostFrequent,
            seed: 1,
            avoid: MotifSet::default(),
            depth: 3.0,
        }
    }

    /// The scheme in force at `site`.
    pub fn scheme_of<'a>(&'a self, site: &'a Site) -> &'a str {
        site.scheme.as_deref().unwrap_or(&self.default_scheme)
    }

    /// The shape actually used: a saturation library is always combinatorial.
    pub fn effective_shape(&self) -> Shape {
        if self.library_type == LibraryType::Saturation { Shape::Combinatorial } else { self.shape }
    }

    /// Check the choices, with a message for the first thing wrong.
    pub fn validate(&self, template: &Template) -> Result<(), LibError> {
        if self.sites.is_empty() {
            return err("no positions are selected");
        }
        for s in &self.sites {
            if s.pos >= template.n_residues() {
                return err(format!("position {} is outside the template", s.pos + 1));
            }
            if template.protein[s.pos] != s.wt {
                return err(format!(
                    "position {} is {} in the template, not {}",
                    s.pos + 1,
                    template.protein[s.pos] as char,
                    s.wt as char
                ));
            }
            match self.library_type {
                LibraryType::Point => {
                    if s.choices().is_empty() {
                        return err(format!("position {} has no variants", s.pos + 1));
                    }
                }
                LibraryType::Saturation => {
                    let code = self.scheme_of(s);
                    if triplet(code).is_none() {
                        return err(format!("{code:?} is not an IUPAC triplet (position {})", s.pos + 1));
                    }
                }
            }
        }
        if self.output == OutputMode::Degenerate && self.effective_shape() == Shape::SingleMutant {
            return err("a single-mutant library cannot be written as one degenerate sequence: choose the full library, or the combinatorial shape");
        }
        if template.alphabet == Alphabet::Protein {
            if let Some(&bad) = template.protein.iter().find(|&&a| !can_reverse_translate(a)) {
                return err(format!("{:?} in the protein template cannot be reverse-translated", bad as char));
            }
        }
        if let Some(&bad) = self.sites.iter().flat_map(|s| s.variants.iter()).find(|&&a| !can_reverse_translate(a)) {
            return err(format!("{:?} cannot be reverse-translated", bad as char));
        }
        Ok(())
    }
}

/// A residue that may sit at a position, with the codon that writes it.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Choice {
    pub aa: u8,
    pub codon: [u8; 3],
    /// It is the template's own residue (the codon is the template's).
    pub is_wt: bool,
}

/// One varied position of a full library.
#[derive(Debug, Clone)]
pub struct Position {
    pub site: Site,
    pub choices: Vec<Choice>,
    /// Where its codon is in the output sequence.
    pub nt: Range<usize>,
}

impl Position {
    /// `S54A`: wild type, number, new residue.
    pub fn mutation(&self, c: &Choice) -> String {
        format!("{}{}{}", self.site.wt as char, self.site.name(), c.aa as char)
    }
}

/// A site left in despite the repair.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unresolved {
    pub enzyme: String,
    /// 1-based residue position.
    pub position: usize,
    /// The variant (`S54A`) or, for a junction between positions, the sequence ID.
    pub variant: String,
}

/// A site in a sequence: for the template, before anything was changed; for a degenerate
/// library, one that could arise in some member.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SiteHit {
    pub enzyme: String,
    /// 1-based base position in the output sequence.
    pub start: usize,
    pub reverse: bool,
}

/// What the enzyme repair did.
#[derive(Debug, Clone, Default)]
pub struct EnzymeReport {
    pub avoided: Vec<String>,
    pub repaired: usize,
    pub unresolved: Vec<Unresolved>,
    pub pre_existing: Vec<SiteHit>,
    /// Stretches where two varied codons are close enough that a site could span both.
    pub junction_windows: Vec<Range<usize>>,
}

/// A full library, resolved.
#[derive(Debug, Clone)]
pub struct FullPlan {
    pub positions: Vec<Position>,
    /// The output sequence with the template's own codon at every position.
    pub base: Vec<u8>,
    pub shape: Shape,
    pub include_parent: bool,
    pub enzymes: EnzymeReport,
    /// Per position, per choice: the other synonymous codons, best first (junction repair).
    pub alternatives: Vec<Vec<Vec<[u8; 3]>>>,
    pub avoid: MotifSet,
    pub name: String,
    /// Hits in the base sequence: tells a new hit from an old one.
    pub base_hits: HashSet<Hit>,
}

impl FullPlan {
    pub fn seq_len(&self) -> usize {
        self.base.len()
    }

    pub fn choice_counts(&self) -> Vec<u64> {
        self.positions.iter().map(|p| p.choices.len() as u64).collect()
    }

    pub fn mutant_counts(&self) -> Vec<u64> {
        self.positions.iter().map(|p| p.choices.iter().filter(|c| !c.is_wt).count() as u64).collect()
    }

    /// The number of sequences the build writes.
    pub fn count(&self) -> Count {
        stats::point_count(self.shape, &self.choice_counts(), &self.mutant_counts(), self.include_parent)
    }
}

fn model_for(template: &Template, picker: &CodonPicker, site: &Site, code: &str) -> SiteModel {
    let wt_codon = template.codon(site.pos).or_else(|| picker.ranked(site.wt).first().copied());
    SiteModel { wt_aa: site.wt, wt_codon, triplet: triplet(code).expect("validated") }
}

/// The statistics models for every site of a saturation library. A protein template's wild-type
/// codon is taken to be the host's favourite.
pub fn site_models(template: &Template, spec: &Spec) -> Vec<SiteModel> {
    let picker = CodonPicker::new(&spec.host, Scheme::MostFrequent);
    spec.sites
        .iter()
        .filter(|s| triplet(spec.scheme_of(s)).is_some())
        .map(|s| model_for(template, &picker, s, spec.scheme_of(s)))
        .collect()
}

/// The output sequence with the template's codon at every residue. A nucleotide template is
/// copied verbatim; a protein template is reverse-translated by the scheme (those codons are
/// the builder's, so they may be repaired).
fn base_sequence(template: &Template, picker: &CodonPicker, rng: &mut Rng) -> Result<(Vec<u8>, Vec<[u8; 3]>), LibError> {
    let n = template.n_residues();
    let mut codons = Vec::with_capacity(n);
    for i in 0..n {
        let c = match template.codon(i) {
            Some(c) => c,
            None => picker
                .pick(template.protein[i], rng)
                .ok_or_else(|| LibError(format!("no codon for {:?}", template.protein[i] as char)))?,
        };
        codons.push(c);
    }
    let mut seq = Vec::with_capacity(template.coding.len().max(3 * n));
    if template.alphabet == Alphabet::Nucleotide {
        seq.extend_from_slice(&template.coding);
    } else {
        for c in &codons {
            seq.extend_from_slice(c);
        }
    }
    Ok((seq, codons))
}

fn put(seq: &mut [u8], r: &Range<usize>, c: &[u8; 3]) {
    seq[r.clone()].copy_from_slice(c);
}

/// The window a site overlapping `r` must start in.
fn around(r: &Range<usize>, max_len: usize, len: usize) -> Range<usize> {
    r.start.saturating_sub(max_len.saturating_sub(1))..r.end.min(len)
}

/// Hits overlapping `r` that are not in `known`.
pub(crate) fn new_hits(seq: &[u8], set: &MotifSet, r: &Range<usize>, known: &HashSet<Hit>) -> Vec<Hit> {
    scan(seq, set, around(r, set.max_len(), seq.len()), false)
        .into_iter()
        .filter(|h| h.overlaps(r) && !known.contains(h))
        .collect()
}

/// A full library.
pub fn resolve_full(template: &Template, spec: &Spec) -> Result<FullPlan, LibError> {
    spec.validate(template)?;
    if spec.output != OutputMode::Full {
        return err("this is the degenerate output mode");
    }
    let shape = spec.effective_shape();
    let picker = CodonPicker::new(&spec.host, spec.scheme);
    let mut rng = Rng::new(spec.seed);
    let (mut base, mut base_codons) = base_sequence(template, &picker, &mut rng)?;
    let protein_template = template.alphabet == Alphabet::Protein;
    let set = &spec.avoid;
    let mut report = EnzymeReport { avoided: set.motifs.iter().map(|m| m.name.clone()).collect(), ..Default::default() };

    // Pre-existing sites of a nucleotide template, before anything is touched.
    if !set.is_empty() && !protein_template {
        for h in scan_all(&base, set) {
            report.pre_existing.push(SiteHit { enzyme: set.motifs[h.motif].name.clone(), start: h.start + 1, reverse: h.reverse });
        }
    }

    // (a) A protein template's codons were all chosen by the builder: repair them first.
    if !set.is_empty() && protein_template {
        let known = HashSet::new();
        for i in 0..template.n_residues() {
            let r = template.nt_range(i);
            let first = new_hits(&base, set, &r, &known);
            if first.is_empty() {
                continue;
            }
            let aa = template.protein[i];
            let mut fixed = false;
            for alt in picker.ranked(aa) {
                if alt == base_codons[i] {
                    continue;
                }
                let mut trial = base.clone();
                put(&mut trial, &r, &alt);
                if new_hits(&trial, set, &r, &known).is_empty() {
                    put(&mut base, &r, &alt);
                    base_codons[i] = alt;
                    report.repaired += 1;
                    fixed = true;
                    break;
                }
            }
            if !fixed {
                for h in first {
                    report.unresolved.push(Unresolved {
                        enzyme: set.motifs[h.motif].name.clone(),
                        position: i + 1,
                        variant: format!("{}{}", aa as char, i + 1),
                    });
                }
            }
        }
    }
    let base_hits: HashSet<Hit> = if set.is_empty() { HashSet::new() } else { scan_all(&base, set).into_iter().collect() };

    // (b) The variants.
    let mut positions = Vec::with_capacity(spec.sites.len());
    let mut alternatives = Vec::with_capacity(spec.sites.len());
    for site in &spec.sites {
        let nt = template.nt_range(site.pos);
        let residues: Vec<u8> = match spec.library_type {
            LibraryType::Point => site.choices(),
            LibraryType::Saturation => {
                let t = triplet(spec.scheme_of(site)).expect("validated");
                aa_list(t.residues).into_iter().filter(|&a| a != b'*').collect()
            }
        };
        let wt_codon = base_codons[site.pos];
        let mut choices = Vec::with_capacity(residues.len());
        let mut alts = Vec::with_capacity(residues.len());
        for aa in residues {
            if aa == site.wt {
                choices.push(Choice { aa, codon: wt_codon, is_wt: true });
                alts.push(Vec::new());
                continue;
            }
            let mut codon = picker.pick(aa, &mut rng).ok_or_else(|| LibError(format!("no codon for {:?}", aa as char)))?;
            let ranked = picker.ranked(aa);
            if !set.is_empty() {
                let mut trial = base.clone();
                put(&mut trial, &nt, &codon);
                if !new_hits(&trial, set, &nt, &base_hits).is_empty() {
                    let mut fixed = false;
                    for alt in &ranked {
                        if *alt == codon {
                            continue;
                        }
                        put(&mut trial, &nt, alt);
                        if new_hits(&trial, set, &nt, &base_hits).is_empty() {
                            codon = *alt;
                            report.repaired += 1;
                            fixed = true;
                            break;
                        }
                    }
                    if !fixed {
                        put(&mut trial, &nt, &codon);
                        for h in new_hits(&trial, set, &nt, &base_hits) {
                            report.unresolved.push(Unresolved {
                                enzyme: set.motifs[h.motif].name.clone(),
                                position: site.pos + 1,
                                variant: format!("{}{}{}", site.wt as char, site.name(), aa as char),
                            });
                        }
                    }
                }
            }
            alts.push(ranked.into_iter().filter(|c| *c != codon).collect());
            choices.push(Choice { aa, codon, is_wt: false });
        }
        positions.push(Position { site: site.clone(), choices, nt });
        alternatives.push(alts);
    }
    if !set.is_empty() {
        report.junction_windows = junction_windows(&positions, set.max_len(), base.len());
    }
    Ok(FullPlan {
        positions,
        base,
        shape,
        include_parent: spec.include_parent,
        enzymes: report,
        alternatives,
        avoid: set.clone(),
        name: template.name.clone(),
        base_hits,
    })
}

/// The stretches of sequence where two varied codons are close enough that a recognition site
/// could span both. Empty when every pair is well separated.
pub fn junction_windows(positions: &[Position], max_len: usize, seq_len: usize) -> Vec<Range<usize>> {
    if max_len < 2 {
        return Vec::new();
    }
    let mut spans: Vec<Range<usize>> = positions.iter().map(|p| p.nt.clone()).collect();
    spans.sort_by_key(|r| r.start);
    let mut out: Vec<Range<usize>> = Vec::new();
    let mut i = 0;
    while i < spans.len() {
        let mut j = i;
        // A site of length L covering one base of each codon has at most L-2 bases between them.
        while j + 1 < spans.len() && spans[j + 1].start.saturating_sub(spans[j].end) + 2 <= max_len {
            j += 1;
        }
        if j > i {
            out.push(spans[i].start.saturating_sub(max_len - 1)..(spans[j].end + max_len - 1).min(seq_len));
        }
        i = j + 1;
    }
    out
}

/// One position of a degenerate sequence.
#[derive(Debug, Clone)]
pub struct DegPosition {
    pub site: Site,
    /// The residues asked for.
    pub targets: Vec<u8>,
    pub choice: CodonChoice,
    pub candidate: Candidate,
    pub nt: Range<usize>,
    /// Residues the chosen triplet encodes beyond the ones asked for (the stop excluded).
    pub off_target: Vec<u8>,
    pub stop_fraction: f64,
    /// Distinct residues the triplet really encodes (no stop).
    pub actual_residues: usize,
    pub n_codons: usize,
}

/// A degenerate library, resolved.
#[derive(Debug, Clone)]
pub struct DegeneratePlan {
    pub positions: Vec<DegPosition>,
    /// The template (or reverse-translated) sequence, no ambiguity.
    pub parent: Vec<u8>,
    /// The sequence with each varied codon replaced by its IUPAC triplet.
    pub sequence: Vec<u8>,
    pub name: String,
    pub library_type: LibraryType,
    /// Enzyme sites that could arise in some library member.
    pub possible_sites: Vec<SiteHit>,
    pub avoided: Vec<String>,
}

impl DegeneratePlan {
    /// Distinct protein sequences actually encoded (stop-free), by the triplets chosen.
    pub fn protein_diversity(&self) -> Count {
        self.positions.iter().fold(1u128, |a, p| a.saturating_mul(p.actual_residues.max(1) as u128))
    }

    /// Distinct protein sequences asked for.
    pub fn intended_diversity(&self) -> Count {
        self.positions.iter().fold(1u128, |a, p| a.saturating_mul(p.targets.len().max(1) as u128))
    }

    /// Distinct nucleotide sequences encoded.
    pub fn nucleotide_diversity(&self) -> Count {
        self.positions.iter().fold(1u128, |a, p| a.saturating_mul(p.n_codons as u128))
    }
}

/// The ranked designs for a point-mutation site, for the "…" override on the table row.
pub fn design_for(site: &Site, spec: &Spec, limit: usize) -> Vec<Candidate> {
    crate::degenerate::design(&site.choices(), &Usage::from_table(&spec.host), limit)
}

/// A degenerate library: a point-mutation site gets the best-scoring triplet for its residues
/// (or the one the user picked, in `overrides`: position → triplet); a saturation site gets its
/// scheme.
pub fn resolve_degenerate(
    template: &Template,
    spec: &Spec,
    overrides: &BTreeMap<usize, String>,
) -> Result<DegeneratePlan, LibError> {
    spec.validate(template)?;
    if spec.output != OutputMode::Degenerate {
        return err("this is the full-library output mode");
    }
    let usage = Usage::from_table(&spec.host);
    let picker = CodonPicker::new(&spec.host, spec.scheme);
    let mut rng = Rng::new(spec.seed);
    let (parent, _) = base_sequence(template, &picker, &mut rng)?;
    let mut sequence = parent.clone();
    let mut positions = Vec::with_capacity(spec.sites.len());
    for site in &spec.sites {
        let nt = template.nt_range(site.pos);
        let (targets, code) = match spec.library_type {
            LibraryType::Point => {
                let targets = site.choices();
                let code = match overrides.get(&site.pos) {
                    Some(c) => c.clone(),
                    None => crate::degenerate::best(&targets, &usage)
                        .map(|c| c.triplet)
                        .ok_or_else(|| LibError("no codon design".into()))?,
                };
                (targets, code)
            }
            LibraryType::Saturation => {
                let code = spec.scheme_of(site).to_string();
                let t = triplet(&code).expect("validated");
                (aa_list(t.residues).into_iter().filter(|&a| a != b'*').collect::<Vec<_>>(), code)
            }
        };
        let t = triplet(&code).ok_or_else(|| LibError(format!("{code:?} is not an IUPAC triplet")))?;
        let tset = aa_set(&targets);
        let cand = describe(&t, tset);
        sequence[nt.clone()].copy_from_slice(&t.code);
        let actual = aa_list(t.residues).into_iter().filter(|&a| a != b'*').count();
        let stops = t.codons.iter().filter(|c| codon_aa(&c[..]) == Some(b'*')).count();
        positions.push(DegPosition {
            site: site.clone(),
            targets,
            choice: CodonChoice::single(&t.text()),
            candidate: Candidate { score: score_of(&t, tset, &usage), ..cand },
            nt,
            off_target: aa_list(t.residues & !tset & !aa_bit(b'*')),
            stop_fraction: stops as f64 / t.codons.len() as f64,
            actual_residues: actual,
            n_codons: t.codons.len(),
        });
    }
    let (possible_sites, avoided) = if spec.avoid.is_empty() {
        (Vec::new(), Vec::new())
    } else {
        (possible_sites(&sequence, &spec.avoid, &positions), spec.avoid.motifs.iter().map(|m| m.name.clone()).collect())
    };
    Ok(DegeneratePlan { positions, parent, sequence, name: template.name.clone(), library_type: spec.library_type, possible_sites, avoided })
}

/// The designer's score of a triplet for a target set (0 if it misses a target).
fn score_of(t: &crate::genetic::Triplet, targets: crate::genetic::AaSet, usage: &Usage) -> f64 {
    // 0 for a triplet that is not among the designer's candidates (it misses a target).
    let all = crate::degenerate::design(&aa_list(targets), usage, usize::MAX);
    all.into_iter().find(|c| c.triplet == t.text()).map_or(0.0, |c| c.score)
}

/// Describe a triplet as a candidate: what it encodes, the stop fraction, per-residue frequency.
fn describe(t: &crate::genetic::Triplet, targets: crate::genetic::AaSet) -> Candidate {
    let n = t.codons.len();
    let mut counts: Vec<(u8, usize)> = Vec::new();
    for c in &t.codons {
        let aa = codon_aa(c).unwrap_or(b'X');
        match counts.iter_mut().find(|(a, _)| *a == aa) {
            Some(e) => e.1 += 1,
            None => counts.push((aa, 1)),
        }
    }
    counts.sort_by_key(|(a, _)| if *a == b'*' { 255 } else { *a });
    let stops = counts.iter().find(|(a, _)| *a == b'*').map_or(0, |c| c.1);
    Candidate {
        triplet: t.text(),
        n_codons: n,
        encoded: aa_list(t.residues),
        off_target: aa_list(t.residues & !targets & !aa_bit(b'*')),
        has_stop: stops > 0,
        stop_fraction: stops as f64 / n as f64,
        score: 0.0,
        frequency: counts.iter().map(|&(a, k)| (a, k as f64 / n as f64)).collect(),
    }
}

/// Enzyme sites that could arise in some member: scan loosely, then confirm each hit by
/// expanding the degenerate codons it touches (up to a million combinations; beyond that the
/// loose answer stands).
fn possible_sites(seq: &[u8], set: &MotifSet, positions: &[DegPosition]) -> Vec<SiteHit> {
    let mut out = Vec::new();
    for h in scan(seq, set, 0..seq.len(), true) {
        let touched: Vec<&DegPosition> = positions.iter().filter(|p| h.overlaps(&p.nt)).collect();
        let confirmed = if touched.is_empty() {
            true // wholly concrete bases: the loose match is the exact one
        } else {
            let combos: u128 = touched.iter().map(|p| p.n_codons as u128).product();
            combos > 1_000_000 || expand_and_check(seq, set, &h, &touched)
        };
        if confirmed {
            out.push(SiteHit { enzyme: set.motifs[h.motif].name.clone(), start: h.start + 1, reverse: h.reverse });
        }
    }
    out
}

fn expand_and_check(seq: &[u8], set: &MotifSet, h: &Hit, touched: &[&DegPosition]) -> bool {
    let lists: Vec<Vec<[u8; 3]>> =
        touched.iter().map(|p| expand_triplet(&seq[p.nt.clone()]).unwrap_or_default()).collect();
    if lists.iter().any(Vec::is_empty) {
        return true;
    }
    let single = MotifSet::new(vec![set.motifs[h.motif].clone()]);
    let mut work = seq[h.span()].to_vec();
    let base = h.start;
    let mut idx = vec![0usize; lists.len()];
    loop {
        for (k, p) in touched.iter().enumerate() {
            let c = &lists[k][idx[k]];
            for (o, &b) in c.iter().enumerate() {
                let at = p.nt.start + o;
                if at >= base && at < base + work.len() {
                    work[at - base] = b;
                }
            }
        }
        if scan(&work, &single, 0..1, false).iter().any(|x| x.reverse == h.reverse) {
            return true;
        }
        let mut k = 0;
        loop {
            if k == idx.len() {
                return false;
            }
            idx[k] += 1;
            if idx[k] < lists[k].len() {
                break;
            }
            idx[k] = 0;
            k += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::enzymes::resolve;
    use crate::revtrans::test_table;
    use crate::template::Frame;

    fn spec(t: LibraryType) -> Spec {
        Spec::new(t, test_table())
    }

    fn nt_template() -> Template {
        // ATG GCT AGC ACC GGC AAA + a trailing G  (M A S T G K)
        Template::nucleotide("tpl", b"ATGGCTAGCACCGGCAAAG", Frame::Plus(1)).unwrap()
    }

    #[test]
    fn degenerate_point_library_marks_the_chosen_codons() {
        let t = nt_template();
        let mut s = spec(LibraryType::Point);
        s.sites = vec![Site::point(2, b'S', b"AVT", false)];
        let p = resolve_degenerate(&t, &s, &BTreeMap::new()).unwrap();
        assert_eq!(p.sequence.len(), t.coding.len());
        assert_eq!(&p.sequence[..6], b"ATGGCT");
        assert_eq!(&p.sequence[9..], b"ACCGGCAAAG");
        let codons = expand_triplet(&p.sequence[6..9]).unwrap();
        let aas: std::collections::BTreeSet<u8> = codons.iter().filter_map(|c| codon_aa(c)).collect();
        for want in *b"AVT" {
            assert!(aas.contains(&want));
        }
        assert_eq!(p.parent, t.coding);
    }

    #[test]
    fn saturation_degenerate_uses_the_scheme() {
        let t = nt_template();
        let mut s = spec(LibraryType::Saturation);
        s.sites = vec![Site::saturation(1, b'A', None), Site::saturation(4, b'G', Some("nns"))];
        let p = resolve_degenerate(&t, &s, &BTreeMap::new()).unwrap();
        assert_eq!(&p.sequence[3..6], b"NNK");
        assert_eq!(&p.sequence[12..15], b"NNS");
        assert_eq!(p.nucleotide_diversity(), 32 * 32);
        assert_eq!(p.protein_diversity(), 400);
        assert!((p.positions[0].stop_fraction - 1.0 / 32.0).abs() < 1e-12);
        assert!(p.positions[0].off_target.is_empty());
    }

    #[test]
    fn single_mutant_cannot_be_degenerate() {
        let t = nt_template();
        let mut s = spec(LibraryType::Point);
        s.shape = Shape::SingleMutant;
        s.sites = vec![Site::point(2, b'S', b"AV", false)];
        assert!(resolve_degenerate(&t, &s, &BTreeMap::new()).is_err());
    }

    #[test]
    fn validation_catches_bad_input() {
        let t = nt_template();
        assert!(spec(LibraryType::Point).validate(&t).is_err()); // no sites
        let mut s = spec(LibraryType::Point);
        s.sites = vec![Site::point(2, b'W', b"A", false)]; // wrong wild type
        assert!(s.validate(&t).is_err());
        let mut s = spec(LibraryType::Saturation);
        s.default_scheme = "NNZ".into();
        s.sites = vec![Site::saturation(2, b'S', None)];
        assert!(s.validate(&t).is_err());
    }

    #[test]
    fn full_library_uses_template_codons_verbatim() {
        let t = nt_template();
        let mut s = spec(LibraryType::Point);
        s.output = OutputMode::Full;
        s.sites = vec![Site::point(2, b'S', b"ASG", true)];
        let p = resolve_full(&t, &s).unwrap();
        assert_eq!(p.base, t.coding);
        let wt = p.positions[0].choices.iter().find(|c| c.is_wt).unwrap();
        assert_eq!(wt.codon, *b"AGC");
        assert_eq!(p.count(), 3);
        for c in &p.positions[0].choices {
            assert_eq!(codon_aa(&c.codon), Some(c.aa));
        }
    }

    #[test]
    fn protein_template_is_reverse_translated_by_the_scheme() {
        let t = Template::protein("p", b"MASTGK").unwrap();
        let mut s = spec(LibraryType::Point);
        s.output = OutputMode::Full;
        s.sites = vec![Site::point(2, b'S', b"AV", false)];
        let p = resolve_full(&t, &s).unwrap();
        assert_eq!(p.base.len(), 18);
        let trans: Vec<u8> = p.base.chunks(3).map(|c| codon_aa(c).unwrap()).collect();
        assert_eq!(trans, b"MASTGK".to_vec());
        s.scheme = Scheme::Weighted;
        let a = resolve_full(&t, &s).unwrap();
        let b = resolve_full(&t, &s).unwrap();
        assert_eq!(a.base, b.base);
        assert_eq!(a.positions[0].choices, b.positions[0].choices);
    }

    #[test]
    fn enzyme_repair_changes_only_mutated_codons() {
        // AAA TTC GGG: mutating K1 to E could give GAA, and GAA+TTC spells GAATTC (EcoRI).
        let t = Template::nucleotide("t", b"AAATTCGGG", Frame::Plus(1)).unwrap();
        let mut s = spec(LibraryType::Point);
        s.output = OutputMode::Full;
        s.avoid = MotifSet::new(resolve("GAATTC").motifs);
        s.sites = vec![Site::point(0, b'K', b"E", false)];
        let p = resolve_full(&t, &s).unwrap();
        assert_eq!(p.positions[0].choices[0].codon, *b"GAG"); // human prefers GAG anyway
        // Force the unfavourable pick: the weighted scheme with a seed that picks GAA must still end at GAG.
        s.scheme = Scheme::Random;
        for seed in 0..20 {
            s.seed = seed;
            let p = resolve_full(&t, &s).unwrap();
            assert_eq!(p.positions[0].choices[0].codon, *b"GAG", "seed {seed}");
            assert!(p.enzymes.unresolved.is_empty());
            assert_eq!(p.base, t.coding); // template codons never move
        }
    }

    #[test]
    fn preexisting_and_unresolvable_are_reported() {
        let t = Template::nucleotide("t", b"GAATTCAAAGGG", Frame::Plus(1)).unwrap();
        let mut s = spec(LibraryType::Point);
        s.output = OutputMode::Full;
        s.avoid = MotifSet::new(resolve("GAATTC").motifs);
        s.sites = vec![Site::point(2, b'K', b"R", false)];
        let p = resolve_full(&t, &s).unwrap();
        assert_eq!(p.enzymes.pre_existing.len(), 1);
        assert_eq!(p.enzymes.pre_existing[0].start, 1);
        assert_eq!(p.base, t.coding); // the template's own site is left alone
        // Met has one codon, ATG, so avoiding ATG cannot be satisfied.
        let t2 = Template::nucleotide("t", b"AAAGGG", Frame::Plus(1)).unwrap();
        let mut s2 = spec(LibraryType::Point);
        s2.output = OutputMode::Full;
        s2.avoid = MotifSet::new(resolve("ATG").motifs);
        s2.sites = vec![Site::point(0, b'K', b"M", false)];
        let p2 = resolve_full(&t2, &s2).unwrap();
        assert_eq!(p2.enzymes.unresolved.len(), 1);
        assert_eq!(p2.enzymes.unresolved[0].variant, "K1M");
    }

    #[test]
    fn junctions_are_found_only_when_positions_are_close() {
        let mk = |pos: usize| Position { site: Site::point(pos, b'A', b"G", false), choices: vec![], nt: 3 * pos..3 * pos + 3 };
        assert_eq!(junction_windows(&[mk(0), mk(1)], 6, 300).len(), 1);
        assert!(junction_windows(&[mk(0), mk(20)], 6, 300).is_empty());
        assert!(junction_windows(&[mk(0), mk(1)], 0, 300).is_empty());
    }

    #[test]
    fn possible_sites_in_a_degenerate_sequence_are_reported() {
        // GAA AAT TCG GG with NNK at residue 2: GAA NNK TCG. GAATTK can arise (NNK = TTG/TTT).
        let t = Template::nucleotide("t", b"GAAAATTCGGG", Frame::Plus(1)).unwrap();
        let mut s = spec(LibraryType::Saturation);
        s.avoid = MotifSet::new(vec![crate::enzymes::Motif::from_iupac("probe", "GAATTK").unwrap()]);
        s.sites = vec![Site::saturation(1, b'N', None)];
        let p = resolve_degenerate(&t, &s, &BTreeMap::new()).unwrap();
        // GAATTK on the forward strand at base 1; its reverse complement MAATTC also fits at base 3.
        assert!(p.possible_sites.iter().any(|h| h.start == 1 && !h.reverse));
        assert!(p.possible_sites.iter().all(|h| h.enzyme == "probe"));
        // EcoRI needs a C where NNK allows only G/T: it cannot arise.
        s.avoid = MotifSet::new(resolve("GAATTC").motifs);
        let p = resolve_degenerate(&t, &s, &BTreeMap::new()).unwrap();
        assert!(p.possible_sites.is_empty());
    }
}
