//! Protein motifs: short residue patterns worth knowing about in any protein, such as an
//! N-glycosylation sequon, a protease site or an affinity tag.
//!
//! Like the liability rules the table is a CSV (`data/motif_rules.csv`, one row per motif, columns
//! `id,class,motif,note`) so it can be changed without touching code. The pattern language is the
//! liabilities' (see [`crate::liability`]): `N` a residue, `X` any, `[ST]` one of, `[^P]` none
//! of, `^` / `$` at the start / end of the sequence. Unlike a liability a motif has no severity
//! and no place in an antibody: [`scan`] reports where each one is found, whatever the protein.

use crate::common_features::parse_csv;
use crate::liability::{Motif, compile};

/// One row of the table.
#[derive(Debug, Clone, PartialEq)]
pub struct Rule {
    /// Short unique name (`glyc-NXST`).
    pub id: String,
    /// The kind of motif (`N-glycosylation`).
    pub class: String,
    /// The pattern, as written.
    pub motif: String,
    /// One sentence on what it is.
    pub note: String,
    /// A disabled rule is skipped.
    pub enabled: bool,
    compiled: Motif,
}

impl Rule {
    /// A rule from its parts; the pattern is checked.
    pub fn new(id: &str, class: &str, motif: &str, note: &str) -> Result<Self, String> {
        Ok(Self {
            id: id.to_string(),
            class: class.to_string(),
            motif: motif.trim().to_string(),
            note: note.to_string(),
            enabled: true,
            compiled: compile(motif)?,
        })
    }
}

const BUILTIN_CSV: &str = include_str!("../data/motif_rules.csv");

/// Parse a table: `id,class,motif,note`.
pub fn parse_rules(csv: &str) -> Result<Vec<Rule>, String> {
    let mut rules: Vec<Rule> = Vec::new();
    for (n, row) in parse_csv(csv)?.iter().enumerate().skip(1) {
        if row.iter().all(|c| c.trim().is_empty()) {
            continue;
        }
        let at = |i: usize| row.get(i).map_or("", |c| c.trim());
        let rule = Rule::new(at(0), at(1), at(2), at(3)).map_err(|e| format!("line {}: {e}", n + 1))?;
        if rule.id.is_empty() {
            return Err(format!("line {}: a motif needs an id", n + 1));
        }
        if rules.iter().any(|r| r.id == rule.id) {
            return Err(format!("line {}: the id {:?} is used twice", n + 1, rule.id));
        }
        rules.push(rule);
    }
    Ok(rules)
}

/// A table as CSV text, the shape [`parse_rules`] reads (`enabled` is not stored).
pub fn rules_to_csv(rules: &[Rule]) -> String {
    let cell = |c: &str| {
        if c.contains([',', '"', '\n']) {
            format!("\"{}\"", c.replace('"', "\"\""))
        } else {
            c.to_string()
        }
    };
    let mut out = String::from("id,class,motif,note\n");
    for r in rules {
        out.push_str(&format!("{},{},{},{}\n", cell(&r.id), cell(&r.class), cell(&r.motif), cell(&r.note)));
    }
    out
}

/// The shipped table.
pub fn builtin_rules() -> Vec<Rule> {
    parse_rules(BUILTIN_CSV).expect("data/motif_rules.csv is valid")
}

/// One motif found.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Hit {
    /// The residues, 0-based, end exclusive.
    pub start: usize,
    pub end: usize,
    pub rule: String,
    pub class: String,
    /// The residues the hit covers.
    pub residues: String,
    pub note: String,
}

/// Every place an enabled rule matches `text`, in sequence order (then by rule id).
pub fn scan(text: &[u8], rules: &[Rule]) -> Vec<Hit> {
    let upper: Vec<u8> = text.iter().map(u8::to_ascii_uppercase).collect();
    let mut out = Vec::new();
    for rule in rules.iter().filter(|r| r.enabled) {
        let m = &rule.compiled;
        let len = m.toks.len();
        if upper.len() < len {
            continue;
        }
        for start in 0..=upper.len() - len {
            if (m.at_start && start != 0) || (m.at_end && start + len != upper.len()) {
                continue;
            }
            if m.toks.iter().zip(&upper[start..]).all(|(t, &aa)| t.matches(aa)) {
                out.push(Hit {
                    start,
                    end: start + len,
                    rule: rule.id.clone(),
                    class: rule.class.clone(),
                    residues: String::from_utf8_lossy(&upper[start..start + len]).into_owned(),
                    note: rule.note.clone(),
                });
            }
        }
    }
    out.sort_by(|a, b| a.start.cmp(&b.start).then(a.rule.cmp(&b.rule)));
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shipped_table_parses_and_round_trips() {
        let rules = builtin_rules();
        assert!(rules.iter().any(|r| r.id == "glyc-NXST") && rules.iter().any(|r| r.id == "his-tag"));
        let again = parse_rules(&rules_to_csv(&rules)).unwrap();
        assert_eq!(again.len(), rules.len());
        assert_eq!(again[0].motif, rules[0].motif);
    }

    #[test]
    fn motifs_are_found_in_any_protein() {
        let rules = builtin_rules();
        let hits = scan(b"MGSNGTAAHHHHHHKDEL", &rules);
        let names: Vec<_> = hits.iter().map(|h| (h.rule.as_str(), h.start, h.residues.as_str())).collect();
        assert!(names.contains(&("myristoyl-MG", 0, "MG")), "{names:?}");
        assert!(names.contains(&("glyc-NXST", 3, "NGT")), "{names:?}");
        assert!(names.contains(&("his-tag", 8, "HHHHHH")), "{names:?}");
        assert!(names.contains(&("er-KDEL", 14, "KDEL")), "{names:?}");
        // sequence order
        assert!(hits.windows(2).all(|w| w[0].start <= w[1].start));
        // a proline in the X place is not a sequon
        assert!(scan(b"ANPTA", &rules).iter().all(|h| h.rule != "glyc-NXST"));
    }

    #[test]
    fn a_disabled_rule_is_skipped_and_a_bad_table_is_refused() {
        let mut rules = builtin_rules();
        for r in &mut rules {
            if r.id == "his-tag" {
                r.enabled = false;
            }
        }
        assert!(scan(b"HHHHHHH", &rules).is_empty());
        assert!(parse_rules("id,class,motif,note\na,C,N[,x\n").is_err());
        assert!(parse_rules("id,class,motif,note\na,C,NG,x\na,C,NG,y\n").unwrap_err().contains("twice"));
        assert!(parse_rules("id,class,motif,note\n,C,NG,x\n").unwrap_err().contains("id"));
    }
}
