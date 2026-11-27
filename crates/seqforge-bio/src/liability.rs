//! Sequence liabilities of a protein: motifs that cause trouble in development
//! (deamidation, isomerization, oxidation …) in an antibody, each with a severity that
//! depends on where it sits — in a CDR, a framework or a constant domain. (Motifs that matter
//! in any protein, such as N-glycosylation sequons, are the [`crate::motifs`] table.)
//!
//! The rules are a table (`data/liability_rules.csv`, one row per rule) so they can be
//! changed without touching code; [`builtin_rules`] is the shipped, editable default. A rule's
//! `motif` is a short residue pattern. Callers scan only a sequence with a numbered antibody
//! domain; a scan of one without any numbering grades nothing (every hit is `info`):
//!
//! | token | meaning |
//! |---|---|
//! | `N` | that residue |
//! | `X` | any residue |
//! | `[ST]` / `[^P]` | one of these / any but these |
//! | `^` first, `$` last | the motif must start / end the sequence |
//!
//! The first residue of the motif is the one the hit is named after (`N54` for the Asn of an
//! `NG` at position 54). Where each residue sits comes from the numbering: [`scan`] takes an
//! optional [`ResidueNote`] per residue (its region and number) and treats a residue without
//! one as outside any antibody domain, scored with the framework column when other residues
//! of the sequence are numbered.
//!
//! Two region-level rules need no motif: a CDR whose net charge or hydrophobic fraction is
//! beyond a threshold ([`Options`]).

use crate::common_features::parse_csv;

/// How serious a liability is. `None` means "not a liability here" and is never reported.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Severity {
    None,
    Info,
    Low,
    Medium,
    High,
}

impl Severity {
    /// Parse `none`, `info`, `low`, `medium` or `high` (any case).
    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" | "" => Some(Self::None),
            "info" => Some(Self::Info),
            "low" => Some(Self::Low),
            "medium" | "med" => Some(Self::Medium),
            "high" => Some(Self::High),
            _ => None,
        }
    }

    pub fn word(self) -> &'static str {
        match self {
            Self::None => "none",
            Self::Info => "info",
            Self::Low => "low",
            Self::Medium => "medium",
            Self::High => "high",
        }
    }
}

/// Where in an antibody a residue sits, as far as severity goes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Site {
    Cdr,
    /// A framework, or anything that is not part of a numbered antibody domain.
    Framework,
    Constant,
}

impl Site {
    /// The site of a region name (`CDR2`, `FR3`, `CH2`, `Hinge`, `CL`).
    pub fn of(region: &str) -> Self {
        if region.starts_with("CDR") {
            Self::Cdr
        } else if region.starts_with("CH") || region.starts_with("CL") || region == "Hinge" {
            Self::Constant
        } else {
            Self::Framework
        }
    }

    fn column(self) -> usize {
        match self {
            Self::Cdr => 0,
            Self::Framework => 1,
            Self::Constant => 2,
        }
    }
}

/// One token of a compiled motif.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) enum Tok {
    Any,
    Set { letters: Vec<u8>, negate: bool },
}

impl Tok {
    pub(crate) fn matches(&self, aa: u8) -> bool {
        match self {
            Self::Any => true,
            Self::Set { letters, negate } => letters.contains(&aa) != *negate,
        }
    }
}

/// A compiled motif.
#[derive(Debug, Clone, PartialEq, Eq)]
pub(crate) struct Motif {
    pub(crate) at_start: bool,
    pub(crate) at_end: bool,
    pub(crate) toks: Vec<Tok>,
}

pub(crate) fn compile(motif: &str) -> Result<Motif, String> {
    let bytes = motif.trim().to_ascii_uppercase().into_bytes();
    let mut m = Motif { at_start: false, at_end: false, toks: Vec::new() };
    let mut i = 0;
    while i < bytes.len() {
        match bytes[i] {
            b'^' if i == 0 => m.at_start = true,
            b'$' if i + 1 == bytes.len() => m.at_end = true,
            b'X' => m.toks.push(Tok::Any),
            b'[' => {
                let close = bytes[i..]
                    .iter()
                    .position(|&b| b == b']')
                    .ok_or_else(|| format!("motif {motif:?}: `[` without `]`"))?;
                let inner = &bytes[i + 1..i + close];
                let (negate, letters) = match inner.split_first() {
                    Some((b'^', rest)) => (true, rest),
                    _ => (false, inner),
                };
                if letters.is_empty() || !letters.iter().all(u8::is_ascii_uppercase) {
                    return Err(format!("motif {motif:?}: a set needs residue letters"));
                }
                m.toks.push(Tok::Set { letters: letters.to_vec(), negate });
                i += close;
            }
            b if b.is_ascii_uppercase() => m.toks.push(Tok::Set { letters: vec![b], negate: false }),
            b => return Err(format!("motif {motif:?}: unexpected {:?}", b as char)),
        }
        i += 1;
    }
    if m.toks.is_empty() {
        return Err(format!("motif {motif:?} has no residues"));
    }
    Ok(m)
}

/// One rule of the table.
#[derive(Debug, Clone, PartialEq)]
pub struct Rule {
    /// Short unique name (`deamid-NG`).
    pub id: String,
    /// The kind of liability (`Deamidation`).
    pub class: String,
    /// The motif text, as written.
    pub motif: String,
    /// Severity in a CDR, a framework and a constant domain.
    pub severity: [Severity; 3],
    /// One sentence on why it matters.
    pub note: String,
    /// A disabled rule is skipped.
    pub enabled: bool,
    compiled: Motif,
}

impl Rule {
    /// A rule from its parts; the motif is checked.
    pub fn new(
        id: &str,
        class: &str,
        motif: &str,
        severity: [Severity; 3],
        note: &str,
    ) -> Result<Self, String> {
        Ok(Self {
            id: id.to_string(),
            class: class.to_string(),
            motif: motif.trim().to_string(),
            severity,
            note: note.to_string(),
            enabled: true,
            compiled: compile(motif)?,
        })
    }
}

const BUILTIN_CSV: &str = include_str!("../data/liability_rules.csv");

/// Parse a rules table: `id,class,motif,cdr,framework,constant,note`.
pub fn parse_rules(csv: &str) -> Result<Vec<Rule>, String> {
    let rows = parse_csv(csv)?;
    let mut rules = Vec::new();
    for (n, row) in rows.iter().enumerate().skip(1) {
        if row.iter().all(|c| c.trim().is_empty()) {
            continue;
        }
        let at = |i: usize| row.get(i).map_or("", |c| c.trim());
        let sev = |i: usize| {
            Severity::parse(at(i)).ok_or_else(|| {
                format!("line {}: {:?} is not a severity (none, info, low, medium, high)", n + 1, at(i))
            })
        };
        let rule = Rule::new(
            at(0),
            at(1),
            at(2),
            [sev(3)?, sev(4)?, sev(5)?],
            at(6),
        )
        .map_err(|e| format!("line {}: {e}", n + 1))?;
        if rule.id.is_empty() {
            return Err(format!("line {}: a rule needs an id", n + 1));
        }
        if rules.iter().any(|r: &Rule| r.id == rule.id) {
            return Err(format!("line {}: the id {:?} is used twice", n + 1, rule.id));
        }
        rules.push(rule);
    }
    Ok(rules)
}

/// A rules table as CSV text, the shape [`parse_rules`] reads (`enabled` is not stored).
pub fn rules_to_csv(rules: &[Rule]) -> String {
    let cell = |c: &str| {
        if c.contains([',', '"', '\n']) {
            format!("\"{}\"", c.replace('"', "\"\""))
        } else {
            c.to_string()
        }
    };
    let mut out = String::from("id,class,motif,cdr,framework,constant,note\n");
    for r in rules {
        out.push_str(&format!(
            "{},{},{},{},{},{},{}\n",
            cell(&r.id),
            cell(&r.class),
            cell(&r.motif),
            r.severity[0].word(),
            r.severity[1].word(),
            r.severity[2].word(),
            cell(&r.note)
        ));
    }
    out
}

/// The shipped rules.
pub fn builtin_rules() -> Vec<Rule> {
    parse_rules(BUILTIN_CSV).expect("data/liability_rules.csv is valid")
}

/// Where a residue sits: its region name and its number as written (`55`, `100A`), and
/// whether it is a variant of the constant region it sits in.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ResidueNote {
    pub region: String,
    pub label: String,
    /// The residue differs from the wild type of its constant region (an engineered one).
    pub variant: bool,
}

/// What a scan uses.
#[derive(Debug, Clone)]
pub struct Options {
    pub rules: Vec<Rule>,
    /// Report only this severity and above.
    pub min_severity: Severity,
    /// A CDR of at least five residues whose net charge (K, R +1; D, E −1) reaches this in
    /// either direction is reported. 0 turns the check off.
    pub cdr_net_charge: u32,
    /// A CDR of at least five residues whose fraction of A V L I M F W reaches this is
    /// reported. 0 or less turns the check off.
    pub cdr_hydrophobic: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            rules: builtin_rules(),
            min_severity: Severity::Info,
            cdr_net_charge: 3,
            cdr_hydrophobic: 0.45,
        }
    }
}

/// One liability found.
#[derive(Debug, Clone, PartialEq)]
pub struct Liability {
    /// The residues, 0-based, end exclusive.
    pub start: usize,
    pub end: usize,
    pub rule: String,
    pub class: String,
    pub severity: Severity,
    /// The region of the first residue (`CDR2`, `CH2`); empty outside a numbered domain.
    pub region: String,
    /// The first residue and its number, `N55`; its position in the sequence when it has none.
    pub label: String,
    /// The residues the hit covers.
    pub residues: String,
    pub note: String,
    /// A site that is meant to be there (the conserved Fc glycan at EU 297); its severity
    /// is lowered to `info`.
    pub expected: bool,
}

/// The conserved Fc N-glycosylation site.
fn is_expected(rule_class: &str, note: Option<&ResidueNote>) -> bool {
    rule_class == "N-glycosylation"
        && note.is_some_and(|n| Site::of(&n.region) == Site::Constant && n.label == "297")
}

/// The rule whose hits are filtered to the cysteines that should not be there.
const CYS_RULE: &str = "cys-noncanonical";

/// The cysteines that close each variable domain's own disulfide: the first Cys of its FR1
/// and the last Cys of its FR3. (Everything else in a variable domain is not canonical.)
fn canonical_cysteines(upper: &[u8], notes: &[Option<ResidueNote>]) -> Vec<bool> {
    let region = |i: usize| notes.get(i).and_then(Option::as_ref).map(|n| n.region.as_str());
    let mut canonical = vec![false; upper.len()];
    let mut i = 0;
    while i < upper.len() {
        // A variable domain starts at an FR1 that does not continue an earlier FR1.
        if region(i) != Some("FR1") || (i > 0 && region(i - 1) == Some("FR1")) {
            i += 1;
            continue;
        }
        let (mut fr1, mut fr3) = (None, None);
        let mut j = i;
        while j < upper.len() && region(j).is_some_and(|r| r.starts_with("FR") || r.starts_with("CDR")) {
            if upper[j] == b'C' {
                match region(j) {
                    Some("FR1") if fr1.is_none() => fr1 = Some(j),
                    Some("FR3") => fr3 = Some(j),
                    _ => {}
                }
            }
            // The next domain begins where FR1 comes round again.
            if j > i && region(j) == Some("FR1") && region(j - 1) != Some("FR1") {
                break;
            }
            j += 1;
        }
        for k in fr1.into_iter().chain(fr3) {
            canonical[k] = true;
        }
        i = j.max(i + 1);
    }
    canonical
}

/// Whether the Cys at `i` is one that should not be there: in a variable domain, any but the
/// canonical two; in a constant region, one that is not in the wild type (an engineered
/// cysteine). A residue outside any numbered domain cannot be judged.
fn is_noncanonical_cys(i: usize, notes: &[Option<ResidueNote>], canonical: &[bool]) -> bool {
    let Some(n) = notes.get(i).and_then(Option::as_ref) else { return false };
    match Site::of(&n.region) {
        Site::Constant => n.variant,
        _ => !canonical.get(i).copied().unwrap_or(false),
    }
}

/// Scan `text` (a protein). `notes[i]` is what the numbering knows of residue `i`, `None`
/// outside a numbered stretch; a `notes` shorter than `text` is treated as `None` after its end.
/// Hits come in sequence order, the most severe first among those at one position.
pub fn scan(text: &[u8], notes: &[Option<ResidueNote>], opts: &Options) -> Vec<Liability> {
    let upper: Vec<u8> = text.iter().map(u8::to_ascii_uppercase).collect();
    let note = |i: usize| notes.get(i).and_then(Option::as_ref);
    let name = |i: usize| match note(i) {
        Some(n) => format!("{}{}", upper[i] as char, n.label),
        None => format!("{}{}", upper[i] as char, i + 1),
    };
    let canonical_cys = canonical_cysteines(&upper, notes);
    // Any numbered residue means an antibody domain; without one the CDR / framework /
    // constant grades do not apply, so hits report as `info`.
    let antibody = notes.iter().any(Option::is_some);
    let mut out = Vec::new();
    for rule in opts.rules.iter().filter(|r| r.enabled) {
        let m = &rule.compiled;
        let len = m.toks.len();
        if upper.len() < len {
            continue;
        }
        for start in 0..=upper.len() - len {
            if (m.at_start && start != 0) || (m.at_end && start + len != upper.len()) {
                continue;
            }
            if !m.toks.iter().zip(&upper[start..]).all(|(t, &aa)| t.matches(aa)) {
                continue;
            }
            if rule.id == CYS_RULE && !is_noncanonical_cys(start, notes, &canonical_cys) {
                continue;
            }
            let site = note(start).map_or(Site::Framework, |n| Site::of(&n.region));
            let mut severity = rule.severity[site.column()];
            let expected = is_expected(&rule.class, note(start));
            if expected || !antibody {
                severity = if rule.severity.iter().all(|s| *s == Severity::None) {
                    Severity::None
                } else {
                    Severity::Info
                };
            }
            // Ungraded motifs of an unnumbered sequence are always listed, whatever the minimum.
            let floor = if antibody { opts.min_severity } else { Severity::None };
            if severity == Severity::None || severity < floor {
                continue;
            }
            out.push(Liability {
                start,
                end: start + len,
                rule: rule.id.clone(),
                class: rule.class.clone(),
                severity,
                region: note(start).map(|n| n.region.clone()).unwrap_or_default(),
                label: name(start),
                residues: String::from_utf8_lossy(&upper[start..start + len]).into_owned(),
                note: rule.note.clone(),
                expected,
            });
        }
    }
    out.extend(cdr_hits(&upper, notes, opts, &name));
    out.sort_by(|a, b| a.start.cmp(&b.start).then(b.severity.cmp(&a.severity)).then(a.rule.cmp(&b.rule)));
    out
}

/// The CDR-level rules: charge and hydrophobicity of each CDR as a whole.
fn cdr_hits(
    upper: &[u8],
    notes: &[Option<ResidueNote>],
    opts: &Options,
    name: &dyn Fn(usize) -> String,
) -> Vec<Liability> {
    let mut out = Vec::new();
    if Severity::Medium < opts.min_severity {
        return out;
    }
    let region = |i: usize| notes.get(i).and_then(Option::as_ref).map(|n| n.region.as_str());
    let mut i = 0;
    while i < upper.len() {
        let Some(r) = region(i).filter(|r| r.starts_with("CDR")) else {
            i += 1;
            continue;
        };
        let mut j = i + 1;
        while j < upper.len() && region(j) == Some(r) {
            j += 1;
        }
        let cdr = &upper[i..j];
        if cdr.len() >= 5 {
            let charge: i32 = cdr
                .iter()
                .map(|aa| match aa {
                    b'K' | b'R' => 1,
                    b'D' | b'E' => -1,
                    _ => 0,
                })
                .sum();
            let hydrophobic = cdr.iter().filter(|aa| b"AVLIMFW".contains(aa)).count() as f64
                / cdr.len() as f64;
            let mut hit = |rule: &str, class: &str, note: String| {
                out.push(Liability {
                    start: i,
                    end: j,
                    rule: rule.to_string(),
                    class: class.to_string(),
                    severity: Severity::Medium,
                    region: r.to_string(),
                    label: name(i),
                    residues: String::from_utf8_lossy(cdr).into_owned(),
                    note,
                    expected: false,
                });
            };
            if opts.cdr_net_charge > 0 && charge.unsigned_abs() >= opts.cdr_net_charge {
                hit(
                    "cdr-charge",
                    "Charge",
                    format!("{r} has a net charge of {charge:+}, which can drive non-specific binding and fast clearance."),
                );
            }
            if opts.cdr_hydrophobic > 0.0 && hydrophobic >= opts.cdr_hydrophobic {
                hit(
                    "cdr-hydrophobic",
                    "Hydrophobicity",
                    format!("{:.0}% of {r} is hydrophobic (A V L I M F W), which can drive aggregation.", hydrophobic * 100.0),
                );
            }
        }
        i = j;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plain(text: &str, rules: &[&str]) -> Vec<Liability> {
        let mut opts = Options::default();
        opts.rules.retain(|r| rules.contains(&r.id.as_str()));
        scan(text.as_bytes(), &[], &opts)
    }

    #[test]
    fn a_sequence_with_no_numbering_is_graded_nothing_but_info() {
        let text = b"AANGTDGMAA";
        let hits = scan(text, &[], &Options::default());
        assert!(!hits.is_empty() && hits.iter().all(|h| h.severity == Severity::Info), "{hits:?}");
        // The same text with a numbered domain keeps its grades.
        let notes: Vec<_> = (0..text.len())
            .map(|i| Some(ResidueNote { region: "CDR3".into(), label: (100 + i).to_string(), variant: false }))
            .collect();
        let hits = scan(text, &notes, &Options::default());
        assert!(hits.iter().any(|h| h.rule == "isom-DG" && h.severity == Severity::High));
        // A minimum severity does not hide the ungraded motifs.
        let opts = Options { min_severity: Severity::High, ..Options::default() };
        assert_eq!(scan(text, &[], &opts).len(), scan(text, &[], &Options::default()).len());
    }

    #[test]
    fn the_table_is_read_and_written_as_csv() {
        let g = builtin_rules();
        assert_eq!(parse_rules(&rules_to_csv(&g)).unwrap().len(), g.len());
        assert!(rules_to_csv(&g).starts_with("id,class,motif,cdr,framework,constant,note\n"));
    }

    #[test]
    fn the_shipped_rules_parse() {
        let rules = builtin_rules();
        assert!(rules.len() >= 15);
        let ng = rules.iter().find(|r| r.id == "deamid-NG").unwrap();
        assert_eq!(ng.severity, [Severity::High, Severity::Medium, Severity::Medium]);
    }

    #[test]
    fn motifs_match_residues_sets_negations_and_ends() {
        // Positions are 1-based in the label of a sequence with no numbering.
        let h = plain("AANGSDGPQ", &["deamid-NG"]);
        assert_eq!(h.iter().map(|l| l.label.as_str()).collect::<Vec<_>>(), ["N3"]);
        let mut opts = Options::default();
        opts.rules = vec![Rule::new("sequon", "N-glycosylation", "N[^P][ST]", [Severity::High; 3], "").unwrap()];
        let h = scan("ANASANPSANAT".as_bytes(), &[], &opts);
        // N-A-S and N-A-T are sequons; N-P-S is not.
        assert_eq!(h.iter().map(|l| l.label.as_str()).collect::<Vec<_>>(), ["N2", "N10"]);
        let h = plain("QAAK", &["pyroglu", "cterm-lys"]);
        assert_eq!(h.len(), 2);
        assert!(plain("AQAKA", &["pyroglu", "cterm-lys"]).is_empty());
        // Overlapping hits of one rule are all found.
        assert_eq!(plain("NNN", &["deamid-NX"]).len(), 2);
    }

    #[test]
    fn severity_follows_the_region_and_none_is_skipped() {
        let note = |region: &str, label: &str| Some(ResidueNote { region: region.into(), label: label.into(), variant: false });
        let text = b"DG";
        let mut opts = Options::default();
        opts.rules.retain(|r| r.id == "isom-DG");
        let cdr = scan(text, &[note("CDR3", "100"), note("CDR3", "101")], &opts);
        assert_eq!((cdr[0].severity, cdr[0].label.as_str(), cdr[0].region.as_str()), (Severity::High, "D100", "CDR3"));
        let fr = scan(text, &[note("FR3", "70"), note("FR3", "71")], &opts);
        assert_eq!(fr[0].severity, Severity::Medium);
        // A Trp in a framework is not reported at all.
        let mut w = Options::default();
        w.rules.retain(|r| r.id == "oxid-W");
        assert!(scan(b"W", &[note("FR2", "36")], &w).is_empty());
        assert_eq!(scan(b"W", &[note("CDR3", "95")], &w)[0].severity, Severity::High);
        // The minimum severity filters.
        let mut m = Options::default();
        m.rules.retain(|r| r.id == "oxid-M");
        assert_eq!(scan(b"M", &[note("FR1", "5")], &m)[0].severity, Severity::Low);
        m.min_severity = Severity::Medium;
        assert!(scan(b"M", &[note("FR1", "5")], &m).is_empty());
        // A disabled rule is skipped.
        let mut off = Options::default();
        for r in &mut off.rules {
            r.enabled = false;
        }
        assert!(scan(b"NGDGMW", &[], &off).is_empty());
    }

    #[test]
    fn the_fc_glycan_is_expected_and_only_info() {
        let note = |label: &str| Some(ResidueNote { region: "CH2".into(), label: label.into(), variant: false });
        let mut opts = Options::default();
        // A rule of the N-glycosylation class meets the conserved Fc site.
        opts.rules = vec![Rule::new("sequon", "N-glycosylation", "N[^P][ST]", [Severity::High; 3], "").unwrap()];
        let h = scan(b"NST", &[note("297"), note("298"), note("299")], &opts);
        assert!(h[0].expected && h[0].severity == Severity::Info);
        let h = scan(b"NST", &[note("300"), note("301"), note("302")], &opts);
        assert!(!h[0].expected && h[0].severity == Severity::High);
    }

    #[test]
    fn cdr_charge_and_hydrophobicity_are_reported_per_cdr() {
        let notes = |text: &str| -> Vec<Option<ResidueNote>> {
            (0..text.len())
                .map(|i| Some(ResidueNote { region: "CDR1".into(), label: (30 + i).to_string(), variant: false }))
                .collect()
        };
        let mut opts = Options::default();
        opts.rules.clear();
        let t = "RKRKS";
        let h = scan(t.as_bytes(), &notes(t), &opts);
        assert_eq!(h.iter().map(|l| l.rule.as_str()).collect::<Vec<_>>(), ["cdr-charge"]);
        assert_eq!((h[0].start, h[0].end), (0, 5));
        let t = "AVLIFSTG";
        let h = scan(t.as_bytes(), &notes(t), &opts);
        assert_eq!(h[0].rule, "cdr-hydrophobic");
        // A short CDR and a switched-off check give nothing.
        assert!(scan(b"RKR", &notes("RKR"), &opts).is_empty());
        opts.cdr_net_charge = 0;
        assert!(scan(b"RKRKS", &notes("RKRKS"), &opts).is_empty());
    }

    #[test]
    fn a_table_survives_being_written_and_read() {
        let rules = builtin_rules();
        let again = parse_rules(&rules_to_csv(&rules)).unwrap();
        assert_eq!(rules, again);
        let quoted = Rule::new("q", "C", "NG", [Severity::High; 3], "a, \"b\"").unwrap();
        assert_eq!(parse_rules(&rules_to_csv(std::slice::from_ref(&quoted))).unwrap(), vec![quoted]);
    }

    #[test]
    fn bad_tables_are_refused_with_the_line() {
        let head = "id,class,motif,cdr,framework,constant,note\n";
        for (row, needle) in [
            ("a,C,N[,high,low,low,x", "without"),
            ("a,C,NG,huge,low,low,x", "severity"),
            ("a,C,,high,low,low,x", "no residues"),
            (",C,NG,high,low,low,x", "id"),
        ] {
            let e = parse_rules(&format!("{head}{row}\n")).unwrap_err();
            assert!(e.contains("line 2") && e.contains(needle), "{e}");
        }
        let dup = format!("{head}a,C,NG,high,low,low,x\na,C,DG,high,low,low,x\n");
        assert!(parse_rules(&dup).unwrap_err().contains("twice"));
    }

    /// Number `vh` in IMGT and make the per-residue notes a scan takes.
    fn imgt_notes(vh: &str) -> Vec<Option<ResidueNote>> {
        let doms = crate::number_variable(crate::Germlines::builtin(), vh.as_bytes(), crate::NumberingScheme::Imgt);
        let mut notes = vec![None; vh.len()];
        for (num, ins, idx, region) in &doms[0].residues {
            notes[*idx] = Some(ResidueNote { region: (*region).into(), label: format!("{num}{ins}"), variant: false });
        }
        notes
    }

    #[test]
    fn only_cysteines_that_should_not_be_there_are_flagged() {
        let vh = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
        let opts = Options::default();
        let cys = |text: &str| -> Vec<String> {
            scan(text.as_bytes(), &imgt_notes(text), &opts)
                .into_iter()
                .filter(|l| l.rule == CYS_RULE)
                .map(|l| format!("{}:{}", l.label, l.region))
                .collect()
        };
        // The two that close the domain's own disulfide are fine.
        assert!(cys(vh).is_empty(), "{:?}", cys(vh));
        // A third one anywhere else is not: in a CDR (RIYPTNGYTRY -> RIYPCNGYTRY), in FR2 and in FR4.
        let in_cdr = vh.replacen("YPTNGY", "YPCNGY", 1);
        assert!(cys(&in_cdr).iter().any(|c| c.ends_with(":CDR2")), "{:?}", cys(&in_cdr));
        let in_fr2 = vh.replacen("WVRQAP", "WVRCAP", 1);
        assert!(cys(&in_fr2).iter().any(|c| c.ends_with(":FR2")), "{:?}", cys(&in_fr2));
        let in_fr4 = vh.replacen("WGQGTL", "WGCGTL", 1);
        assert!(cys(&in_fr4).iter().any(|c| c.ends_with(":FR4")), "{:?}", cys(&in_fr4));
        // A second Cys in FR1 or FR3 is flagged, and the canonical one is not.
        let two_in_fr1 = vh.replacen("GGSLRL", "GGCLRL", 1);
        assert_eq!(cys(&two_in_fr1).len(), 1, "{:?}", cys(&two_in_fr1));
        // A constant region: a cysteine is fine only when the wild type has it.
        let mut notes = vec![Some(ResidueNote { region: "CH2".into(), label: "272".into(), variant: true })];
        let hits = scan(b"C", &notes, &opts);
        assert!(hits.iter().any(|l| l.rule == CYS_RULE && l.severity == Severity::Medium), "{hits:?}");
        notes[0].as_mut().unwrap().variant = false;
        assert!(scan(b"C", &notes, &opts).iter().all(|l| l.rule != CYS_RULE));
        // With no numbering nothing can be judged.
        assert!(scan(b"AACAA", &[], &opts).iter().all(|l| l.rule != CYS_RULE));
    }

    /// Trastuzumab's heavy chain, numbered in Kabat: CDR-H2 holds an NG, CDR-H3 a DG and an M.
    #[test]
    fn a_real_heavy_chain_is_scanned_by_region() {
        const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
        let doms = crate::number_variable(crate::Germlines::builtin(), VH.as_bytes(), crate::NumberingScheme::Kabat);
        assert_eq!(doms.len(), 1);
        let mut notes = vec![None; VH.len()];
        for (num, ins, idx, region) in &doms[0].residues {
            notes[*idx] = Some(ResidueNote { region: (*region).into(), label: format!("{num}{ins}"), variant: false });
        }
        let hits = scan(VH.as_bytes(), &notes, &Options::default());
        let find = |rule: &str| hits.iter().find(|l| l.rule == rule);
        let ng = find("deamid-NG").expect("NG in CDR-H2");
        assert_eq!((ng.region.as_str(), ng.label.as_str(), ng.severity), ("CDR2", "N54", Severity::High));
        let dg = find("isom-DG").expect("DG in CDR-H3");
        assert_eq!((dg.region.as_str(), dg.severity), ("CDR3", Severity::High));
        assert!(hits.iter().any(|l| l.rule == "oxid-M" && l.region == "CDR3"));
        // Sorted by position.
        assert!(hits.windows(2).all(|w| w[0].start <= w[1].start));
    }
}
