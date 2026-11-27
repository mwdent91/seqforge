//! **Antibody regions**: named sets of residues of an antibody, such as the Protein A or FcRn
//! binding site or the Fc-gamma receptor contact residues.
//!
//! A motif (see [`crate::motifs`]) is a residue pattern found anywhere in the sequence. A region is
//! defined by **where** the residues are in an antibody numbering scheme (EU, Kabat, IMGT, ...), by
//! **what** they are, or both. Like the motif rules the table is a CSV (`data/antibody_regions.csv`),
//! one row per region, columns `id,class,scheme,chain,spec,note`.
//!
//! `spec` lists terms separated by `,`, `;` or spaces; the region is the union of its terms:
//!
//! | term | meaning |
//! |------|---------|
//! | `I253` | the residue at position 253 should be `I` (a different one is reported as a difference) |
//! | `253` | position 253, whatever it is (`235A` names an insertion) |
//! | `234-239` | every position from 234 to 239, whatever they are |
//! | `N[^P][ST]@297-299` | the motif (the [liability](crate::liability) pattern language), looked for inside positions 297 to 299; `^` and `$` are the ends of that window |
//! | `HEALHNHY` | the motif, looked for anywhere in the numbered domain |
//!
//! `scheme` is `eu` for the constant regions or a variable-domain scheme (`imgt`, `kabat`,
//! `chothia`, `martin`, `aho`); `chain` (`H` or `L`, or empty for either) says which chain's numbering
//! the positions are in. The numbering itself is the caller's: [`find`] takes the numbered residues.

use crate::common_features::parse_csv;
use crate::liability::{Motif, compile};

/// What a position term says about its residue.
#[derive(Debug, Clone, PartialEq)]
enum Term {
    /// `I253`: this residue at this position (the label as written: `253`, `235A`).
    Residue { expect: char, label: String },
    /// `253` or `235A`: this one position.
    Position { label: String },
    /// `234-239`: positions by number.
    Range { from: u32, to: u32 },
    /// `PATTERN` or `PATTERN@a-b`: a motif, inside a window of positions when given.
    Pattern { text: String, motif: Motif, window: Option<(u32, u32)> },
}

/// One row of the table.
#[derive(Debug, Clone, PartialEq)]
pub struct Rule {
    /// Short unique name (`fcrn`).
    pub id: String,
    /// The kind of region (`Receptor binding`).
    pub class: String,
    /// The numbering the positions are in: `eu`, `imgt`, `kabat`, `chothia`, `martin` or `aho`.
    pub scheme: String,
    /// `H`, `L` or empty (either chain).
    pub chain: String,
    /// The terms, as written.
    pub spec: String,
    /// One sentence on what it is.
    pub note: String,
    /// A disabled rule is skipped.
    pub enabled: bool,
    terms: Vec<Term>,
}

const SCHEMES: &[&str] = &["eu", "imgt", "kabat", "chothia", "martin", "aho"];

/// `253` or `235A` → (number, insertion letters); `None` if it is not a position.
fn split_label(s: &str) -> Option<(u32, String)> {
    let digits = s.chars().take_while(char::is_ascii_digit).count();
    if digits == 0 {
        return None;
    }
    let (n, rest) = s.split_at(digits);
    if rest.len() > 1 || !rest.chars().all(|c| c.is_ascii_alphabetic()) {
        return None;
    }
    Some((n.parse().ok()?, rest.to_ascii_uppercase()))
}

/// `234-239` or `253` → (from, to) by number.
fn parse_window(s: &str) -> Result<(u32, u32), String> {
    let num = |t: &str| split_label(t).map(|(n, _)| n).ok_or_else(|| format!("{t:?} is not a position"));
    match s.split_once('-') {
        Some((a, b)) => {
            let (a, b) = (num(a)?, num(b)?);
            if a > b {
                return Err(format!("{s:?}: the range runs backwards"));
            }
            Ok((a, b))
        }
        None => num(s).map(|n| (n, n)),
    }
}

fn parse_term(t: &str) -> Result<Term, String> {
    if let Some((pat, win)) = t.split_once('@') {
        return Ok(Term::Pattern { text: pat.to_string(), motif: compile(pat)?, window: Some(parse_window(win)?) });
    }
    let mut chars = t.chars();
    // `I253`: one letter, then a position.
    if let (Some(first), rest) = (chars.next(), chars.as_str())
        && first.is_ascii_alphabetic()
        && split_label(rest).is_some()
    {
        return Ok(Term::Residue { expect: first.to_ascii_uppercase(), label: rest.to_ascii_uppercase() });
    }
    if split_label(t).is_some() && !t.contains('-') {
        return Ok(Term::Position { label: t.to_ascii_uppercase() });
    }
    if t.contains('-') && t.chars().next().is_some_and(|c| c.is_ascii_digit()) {
        let (from, to) = parse_window(t)?;
        return Ok(Term::Range { from, to });
    }
    Ok(Term::Pattern { text: t.to_string(), motif: compile(t)?, window: None })
}

/// The terms of a spec; an empty one is refused.
fn parse_spec(spec: &str) -> Result<Vec<Term>, String> {
    let terms: Vec<Term> = spec
        .split([',', ';', ' ', '\t'])
        .map(str::trim)
        .filter(|t| !t.is_empty())
        .map(|t| parse_term(t).map_err(|e| format!("{t:?}: {e}")))
        .collect::<Result<_, _>>()?;
    if terms.is_empty() {
        return Err("a region needs at least one position or pattern".into());
    }
    Ok(terms)
}

impl Rule {
    /// A rule from its parts; the scheme, the chain and every term are checked.
    pub fn new(id: &str, class: &str, scheme: &str, chain: &str, spec: &str, note: &str) -> Result<Self, String> {
        let scheme = scheme.trim().to_ascii_lowercase();
        if !SCHEMES.contains(&scheme.as_str()) {
            return Err(format!("{scheme:?} is not a numbering scheme: use {}", SCHEMES.join(", ")));
        }
        let chain = chain.trim().to_ascii_uppercase();
        if !matches!(chain.as_str(), "" | "H" | "L") {
            return Err(format!("{chain:?}: the chain is H, L or empty"));
        }
        Ok(Self {
            id: id.trim().to_string(),
            class: class.trim().to_string(),
            scheme,
            chain,
            spec: spec.trim().to_string(),
            note: note.to_string(),
            enabled: true,
            terms: parse_spec(spec)?,
        })
    }
}

const BUILTIN_CSV: &str = include_str!("../data/antibody_regions.csv");

/// Parse a table: `id,class,scheme,chain,spec,note`.
pub fn parse_rules(csv: &str) -> Result<Vec<Rule>, String> {
    let mut rules: Vec<Rule> = Vec::new();
    for (n, row) in parse_csv(csv)?.iter().enumerate().skip(1) {
        if row.iter().all(|c| c.trim().is_empty()) {
            continue;
        }
        let at = |i: usize| row.get(i).map_or("", |c| c.trim());
        let rule = Rule::new(at(0), at(1), at(2), at(3), at(4), at(5)).map_err(|e| format!("line {}: {e}", n + 1))?;
        if rule.id.is_empty() {
            return Err(format!("line {}: a region needs an id", n + 1));
        }
        if rules.iter().any(|r| r.id == rule.id) {
            return Err(format!("line {}: the id {:?} is used twice", n + 1, rule.id));
        }
        rules.push(rule);
    }
    Ok(rules)
}

/// A table as CSV text, the shape [`parse_rules`] reads.
pub fn rules_to_csv(rules: &[Rule]) -> String {
    let cell = |c: &str| {
        if c.contains([',', '"', '\n']) {
            format!("\"{}\"", c.replace('"', "\"\""))
        } else {
            c.to_string()
        }
    };
    let mut out = String::from("id,class,scheme,chain,spec,note\n");
    for r in rules {
        out.push_str(&format!(
            "{},{},{},{},{},{}\n",
            cell(&r.id),
            cell(&r.class),
            cell(&r.scheme),
            cell(&r.chain),
            cell(&r.spec),
            cell(&r.note)
        ));
    }
    out
}

/// The shipped table.
pub fn builtin_rules() -> Vec<Rule> {
    parse_rules(BUILTIN_CSV).expect("data/antibody_regions.csv is valid")
}

/// A numbered residue of one numbered stretch (a constant region or a variable domain), as the
/// numbering gives it.
#[derive(Debug, Clone, PartialEq)]
pub struct Numbered {
    /// Position in the protein (0-based).
    pub index: usize,
    pub residue: char,
    /// The number as written: `297`, `235A`.
    pub label: String,
    pub number: u32,
}

/// One numbered stretch: what its numbering is and its residues, in order.
#[derive(Debug, Clone, PartialEq)]
pub struct Stretch {
    /// `H` or `L`.
    pub chain: String,
    /// `constant` (EU numbering) or `variable`.
    pub kind: String,
    /// What the stretch is, for display (`human IgG1`, `IGHV3-23*01`).
    pub reference: String,
    pub residues: Vec<Numbered>,
}

/// A region found in one stretch.
#[derive(Debug, Clone, PartialEq)]
pub struct Hit {
    pub rule: String,
    pub class: String,
    pub scheme: String,
    pub chain: String,
    /// Which stretch of the input (by position), and its chain and reference.
    pub stretch: usize,
    pub reference: String,
    /// Every residue of the region (0-based), in sequence order.
    pub indices: Vec<usize>,
    /// Each residue as `I253`, in the same order.
    pub residues: Vec<String>,
    /// `intact` (every residue as expected and every term found), `differs` (a residue is not the
    /// expected one or a pattern is not there) or `partial` (some positions are not in this protein).
    pub status: String,
    /// What is different, as `H435R (expected H)` or `N[^P][ST]@297-299 not found`.
    pub differences: Vec<String>,
    /// The terms that name positions this protein does not have.
    pub missing: Vec<String>,
    pub note: String,
}

fn in_window(r: &Numbered, (from, to): (u32, u32)) -> bool {
    (from..=to).contains(&r.number)
}

/// Where `motif` matches inside `run` (a window of numbered residues, in order): the residues.
fn match_motif(motif: &Motif, run: &[&Numbered]) -> Vec<usize> {
    let len = motif.toks.len();
    let mut found = Vec::new();
    if len == 0 || run.len() < len {
        return found;
    }
    for start in 0..=run.len() - len {
        if (motif.at_start && start != 0) || (motif.at_end && start + len != run.len()) {
            continue;
        }
        if motif.toks.iter().zip(&run[start..]).all(|(t, r)| t.matches(r.residue.to_ascii_uppercase() as u8)) {
            found.extend(run[start..start + len].iter().map(|r| r.index));
        }
    }
    found
}

/// Every place an enabled rule applies in `stretches`, in sequence order (then by rule id). A rule
/// applies to the stretches its scheme and chain name: `eu` is the constant regions, any other
/// scheme the variable domains. A region none of whose terms is found in a stretch is not reported
/// for it.
pub fn find(stretches: &[Stretch], rules: &[Rule]) -> Vec<Hit> {
    let mut out = Vec::new();
    for rule in rules.iter().filter(|r| r.enabled) {
        let wanted = if rule.scheme == "eu" { "constant" } else { "variable" };
        for (si, s) in stretches.iter().enumerate() {
            if s.kind != wanted || (!rule.chain.is_empty() && s.chain != rule.chain) {
                continue;
            }
            if let Some(hit) = apply(rule, si, s) {
                out.push(hit);
            }
        }
    }
    out.sort_by(|a, b| a.indices.first().cmp(&b.indices.first()).then(a.rule.cmp(&b.rule)));
    out
}

fn apply(rule: &Rule, si: usize, s: &Stretch) -> Option<Hit> {
    let mut indices: Vec<usize> = Vec::new();
    let (mut differences, mut missing) = (Vec::new(), Vec::new());
    let mut found_any = false;
    for term in &rule.terms {
        match term {
            Term::Residue { expect, label } => match s.residues.iter().find(|r| &r.label == label) {
                Some(r) => {
                    found_any = true;
                    indices.push(r.index);
                    if r.residue.to_ascii_uppercase() != *expect {
                        differences.push(format!("{expect}{label}{} (expected {expect})", r.residue.to_ascii_uppercase()));
                    }
                }
                None => missing.push(format!("{expect}{label}")),
            },
            Term::Position { label } => match s.residues.iter().find(|r| &r.label == label) {
                Some(r) => {
                    found_any = true;
                    indices.push(r.index);
                }
                None => missing.push(label.clone()),
            },
            Term::Range { from, to } => {
                let here: Vec<usize> = s.residues.iter().filter(|r| in_window(r, (*from, *to))).map(|r| r.index).collect();
                if here.is_empty() {
                    missing.push(format!("{from}-{to}"));
                } else {
                    found_any = true;
                    indices.extend(here);
                }
            }
            Term::Pattern { text, motif, window } => {
                let run: Vec<&Numbered> = match window {
                    Some(w) => s.residues.iter().filter(|r| in_window(r, *w)).collect(),
                    None => s.residues.iter().collect(),
                };
                let here = match_motif(motif, &run);
                let shown = window.map_or_else(|| text.clone(), |(a, b)| format!("{text}@{a}-{b}"));
                if here.is_empty() {
                    // A window with no residues at all is a position this protein does not have.
                    if window.is_some() && run.is_empty() {
                        missing.push(shown);
                    } else {
                        found_any |= window.is_some();
                        differences.push(format!("{shown} not found"));
                    }
                } else {
                    found_any = true;
                    indices.extend(here);
                }
            }
        }
    }
    if !found_any {
        return None;
    }
    indices.sort_unstable();
    indices.dedup();
    let status = if !differences.is_empty() {
        "differs"
    } else if !missing.is_empty() {
        "partial"
    } else {
        "intact"
    };
    let by_index = |i: usize| s.residues.iter().find(|r| r.index == i);
    let residues = indices
        .iter()
        .filter_map(|i| by_index(*i).map(|r| format!("{}{}", r.residue.to_ascii_uppercase(), r.label)))
        .collect();
    Some(Hit {
        rule: rule.id.clone(),
        class: rule.class.clone(),
        scheme: rule.scheme.clone(),
        chain: s.chain.clone(),
        stretch: si,
        reference: s.reference.clone(),
        indices,
        residues,
        status: status.into(),
        differences,
        missing,
        note: rule.note.clone(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A heavy constant region numbered from `first` on, one residue per number.
    fn stretch(first: u32, seq: &str) -> Stretch {
        Stretch {
            chain: "H".into(),
            kind: "constant".into(),
            reference: "human IgG1".into(),
            residues: seq
                .chars()
                .enumerate()
                .map(|(i, c)| Numbered { index: i, residue: c, label: (first + i as u32).to_string(), number: first + i as u32 })
                .collect(),
        }
    }

    fn rule(spec: &str) -> Rule {
        Rule::new("r", "C", "eu", "H", spec, "").unwrap()
    }

    #[test]
    fn the_shipped_table_parses_and_round_trips() {
        let rules = builtin_rules();
        assert!(rules.iter().any(|r| r.id == "fcrn") && rules.iter().any(|r| r.id == "protein-a"));
        let again = parse_rules(&rules_to_csv(&rules)).unwrap();
        assert_eq!(again.len(), rules.len());
        assert_eq!(again[0].spec, rules[0].spec);
    }

    /// Residue terms check the residue, position terms and ranges do not.
    #[test]
    fn residues_positions_and_ranges() {
        let s = vec![stretch(250, "AAAIHAAAA")]; // 250..258: I at 253, H at 254
        let h = &find(&s, &[rule("I253 H254 256-257")])[0];
        assert_eq!(h.status, "intact");
        assert_eq!(h.residues, ["I253", "H254", "A256", "A257"]);
        assert_eq!(h.indices, [3, 4, 6, 7]);
        // A different residue is reported with what was expected.
        let h = &find(&s, &[rule("V253 254")])[0];
        assert_eq!(h.status, "differs");
        assert_eq!(h.differences, ["V253I (expected V)"]);
        // Positions the protein lacks are `partial`; none at all means no hit.
        assert_eq!(find(&s, &[rule("253 400")])[0].status, "partial");
        assert!(find(&s, &[rule("400-410")]).is_empty());
    }

    /// A motif is looked for in its window (the anchors are the window's ends) or anywhere.
    #[test]
    fn motifs_in_a_window_or_anywhere() {
        let s = vec![stretch(295, "QYNSTYRVV")]; // N297 S298 T299
        let ok = &find(&s, &[rule("N[^P][ST]@297-299")])[0];
        assert_eq!((ok.status.as_str(), ok.indices.clone()), ("intact", vec![2, 3, 4]));
        let lost = vec![stretch(295, "QYNPTYRVV")];
        let h = &find(&lost, &[rule("N[^P][ST]@297-299")])[0];
        assert_eq!(h.status, "differs");
        assert!(h.differences[0].contains("not found"));
        // Anchored to the window: `^N` must start at 297.
        assert_eq!(find(&s, &[rule("^NST@296-299")])[0].status, "differs");
        assert_eq!(find(&s, &[rule("^NST@297-299")])[0].status, "intact");
        // Anywhere in the domain.
        assert_eq!(find(&s, &[rule("YRV")])[0].indices, vec![5, 6, 7]);
    }

    /// A rule applies to the stretches its scheme and chain name.
    #[test]
    fn scheme_and_chain_pick_the_stretches() {
        let mut light = stretch(108, "RTVAAPSVF");
        light.chain = "L".into();
        let mut v = stretch(1, "EVQLV");
        v.kind = "variable".into();
        let all = vec![stretch(250, "AAAIH"), light, v];
        assert_eq!(find(&all, &[rule("I253")]).len(), 1, "heavy constant only");
        let either = Rule::new("r", "C", "eu", "", "108-110", "").unwrap();
        assert_eq!(find(&all, &[either]).len(), 1, "the light constant numbers 108 on");
        let var = Rule::new("v", "C", "kabat", "H", "E1", "").unwrap();
        assert_eq!(find(&all, &[var]).len(), 1, "a variable scheme reads the variable domain");
        let var_l = Rule::new("v", "C", "kabat", "L", "E1", "").unwrap();
        assert!(find(&all, &[var_l]).is_empty(), "the variable domain here is a heavy one");
    }

    #[test]
    fn bad_rows_are_refused() {
        assert!(Rule::new("r", "C", "nope", "H", "I253", "").is_err());
        assert!(Rule::new("r", "C", "eu", "X", "I253", "").is_err());
        assert!(Rule::new("r", "C", "eu", "H", "", "").is_err());
        assert!(Rule::new("r", "C", "eu", "H", "N[@297-299", "").is_err());
        assert!(Rule::new("r", "C", "eu", "H", "300-290", "").is_err());
        let csv = "id,class,scheme,chain,spec,note\na,C,eu,H,I253,x\na,C,eu,H,H435,y\n";
        assert!(parse_rules(csv).unwrap_err().contains("twice"));
    }
}
