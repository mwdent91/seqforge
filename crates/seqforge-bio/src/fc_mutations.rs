//! The known **Fc / constant-region mutations** and engineering sets, as tables.
//!
//! Three CSVs, taken from the antibody pipeline (`data/`), say what a mutation is for and
//! which mutations together make a named set:
//!
//! * `fc_mutations.csv` — `mutation,category,description`: one row per mutation, named by
//!   wild-type residue, EU number and new residue (`L234A`). `del447` style rows (a deletion)
//!   are described but cannot be matched against residues.
//! * `fc_mutation_patterns.csv` — `pattern_name,mutations,description`: a set is its
//!   mutations joined by `|` (`L234A|L235A|P329G`).
//! * `fc_mutation_categories.csv` — `category,display_order,color_hint`: the order the
//!   categories are listed in.
//!
//! A user's own copies in the config directory replace the built-in ones (see
//! `seqforge_session::mutations::load_table`).

use crate::common_features::parse_csv;

const MUTATIONS_CSV: &str = include_str!("../data/fc_mutations.csv");
const PATTERNS_CSV: &str = include_str!("../data/fc_mutation_patterns.csv");
const CATEGORIES_CSV: &str = include_str!("../data/fc_mutation_categories.csv");

/// One substitution: the wild-type residue, the EU number as written (`234`, `235A`) and
/// the new residue.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Substitution {
    pub reference: char,
    pub label: String,
    pub residue: char,
}

impl Substitution {
    /// Parse `L234A`. A deletion (`del447`) or anything else that is not
    /// letter + number + letter gives `None`.
    pub fn parse(name: &str) -> Option<Self> {
        let name = name.trim();
        let mut chars = name.chars();
        let reference = chars.next().filter(char::is_ascii_alphabetic)?;
        let residue = chars.next_back().filter(char::is_ascii_alphabetic)?;
        let label: String = chars.collect();
        let digits = label.trim_end_matches(|c: char| c.is_ascii_alphabetic());
        (!digits.is_empty() && digits.chars().all(|c| c.is_ascii_digit())).then(|| Self {
            reference: reference.to_ascii_uppercase(),
            label,
            residue: residue.to_ascii_uppercase(),
        })
    }

    /// `L234A`.
    pub fn name(&self) -> String {
        format!("{}{}{}", self.reference, self.label, self.residue)
    }
}

/// One row of `fc_mutations.csv`.
#[derive(Debug, Clone, PartialEq)]
pub struct FcMutation {
    pub name: String,
    pub category: String,
    pub description: String,
}

/// One row of `fc_mutation_patterns.csv`: a named set of mutations.
#[derive(Debug, Clone, PartialEq)]
pub struct FcPattern {
    pub name: String,
    pub mutations: Vec<Substitution>,
    pub description: String,
    /// The category it is filed under (one of the categories table; may be empty).
    pub category: String,
}

impl FcPattern {
    /// The mutations as the CSV writes them: `L234A|L235A`.
    pub fn mutations_text(&self) -> String {
        self.mutations.iter().map(Substitution::name).collect::<Vec<_>>().join("|")
    }
}

/// A CSV cell, quoted when it needs to be.
fn cell(c: &str) -> String {
    if c.contains([',', '"', '\n']) {
        format!("\"{}\"", c.replace('"', "\"\""))
    } else {
        c.to_string()
    }
}

/// The RGB of a category's `color_hint`: `#RRGGBB`, or one of the color words the pipeline's
/// table uses (`purple`, `red`, `blue`, `green`, `orange`, `yellow`, `gray`/`grey`…).
pub fn hint_rgb(hint: &str) -> Option<[u8; 3]> {
    let h = hint.trim();
    if let Some(hex) = h.strip_prefix('#') {
        if hex.len() == 6 && hex.chars().all(|c| c.is_ascii_hexdigit()) {
            let v = u32::from_str_radix(hex, 16).ok()?;
            return Some([(v >> 16) as u8, (v >> 8) as u8, v as u8]);
        }
        return None;
    }
    Some(match h.to_ascii_lowercase().as_str() {
        "purple" => [0x9B, 0x59, 0xB6],
        "red" => [0xE0, 0x5A, 0x5A],
        "blue" => [0x4A, 0x90, 0xD9],
        "green" => [0x4C, 0xAF, 0x6A],
        "orange" => [0xF0, 0xA0, 0x30],
        "yellow" => [0xE8, 0xC8, 0x4A],
        "pink" => [0xE8, 0x7A, 0xA8],
        "teal" => [0x2A, 0xA8, 0xA0],
        "brown" => [0x8B, 0x5A, 0x2B],
        "black" => [0x20, 0x20, 0x20],
        "white" => [0xF0, 0xF0, 0xF0],
        "gray" | "grey" => [0x9A, 0xA0, 0xA6],
        _ => return None,
    })
}

/// One row of `fc_mutation_categories.csv`.
#[derive(Debug, Clone, PartialEq)]
pub struct FcCategory {
    pub name: String,
    pub order: u32,
    pub color_hint: String,
}

/// The three tables.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct FcMutationTable {
    pub mutations: Vec<FcMutation>,
    pub patterns: Vec<FcPattern>,
    pub categories: Vec<FcCategory>,
}

fn rows(csv: &str, columns: &[&str], what: &str) -> Result<Vec<Vec<String>>, String> {
    let all = parse_csv(csv).map_err(|e| format!("{what}: {e}"))?;
    let header = all.first().ok_or_else(|| format!("{what}: empty"))?;
    let want: Vec<String> = columns.iter().map(|c| c.to_string()).collect();
    if header.iter().map(|h| h.trim()).take(columns.len()).ne(want.iter().map(String::as_str)) {
        return Err(format!("{what}: the columns must be {}", columns.join(",")));
    }
    Ok(all[1..]
        .iter()
        .filter(|r| r.iter().any(|c| !c.trim().is_empty()))
        .map(|r| (0..columns.len()).map(|i| r.get(i).map_or(String::new(), |c| c.trim().to_string())).collect())
        .collect())
}

/// The cells of the column called `name` in `csv`, one per non-empty data row; empty strings when
/// there is no such column.
fn optional_column(csv: &str, name: &str) -> Vec<String> {
    let Ok(all) = parse_csv(csv) else { return Vec::new() };
    let at = all.first().and_then(|h| h.iter().position(|c| c.trim() == name));
    all.iter()
        .skip(1)
        .filter(|r| r.iter().any(|c| !c.trim().is_empty()))
        .map(|r| at.and_then(|i| r.get(i)).map_or(String::new(), |c| c.trim().to_string()))
        .collect()
}

impl FcMutationTable {
    /// Parse the three CSVs' text.
    pub fn parse(mutations: &str, patterns: &str, categories: &str) -> Result<Self, String> {
        let mut t = Self::default();
        for (i, r) in rows(mutations, &["mutation", "category", "description"], "fc_mutations.csv")?.into_iter().enumerate() {
            if r[0].is_empty() {
                return Err(format!("fc_mutations.csv line {}: a mutation needs a name", i + 2));
            }
            t.mutations.push(FcMutation { name: r[0].clone(), category: r[1].clone(), description: r[2].clone() });
        }
        // The category column is optional (an older copy of the file has three columns).
        let pattern_categories = optional_column(patterns, "category");
        for (i, r) in rows(patterns, &["pattern_name", "mutations", "description"], "fc_mutation_patterns.csv")?.into_iter().enumerate() {
            let subs: Option<Vec<Substitution>> = r[1].split('|').map(Substitution::parse).collect();
            let mutations = subs.filter(|s| !s.is_empty()).ok_or_else(|| {
                format!("fc_mutation_patterns.csv line {}: {:?} is not a list of mutations like L234A|L235A", i + 2, r[1])
            })?;
            if r[0].is_empty() {
                return Err(format!("fc_mutation_patterns.csv line {}: a set needs a name", i + 2));
            }
            let category = pattern_categories.get(i).cloned().unwrap_or_default();
            t.patterns.push(FcPattern { name: r[0].clone(), mutations, description: r[2].clone(), category });
        }
        for (i, r) in rows(categories, &["category", "display_order", "color_hint"], "fc_mutation_categories.csv")?.into_iter().enumerate() {
            let order = r[1].parse().map_err(|_| {
                format!("fc_mutation_categories.csv line {}: {:?} is not a whole number", i + 2, r[1])
            })?;
            t.categories.push(FcCategory { name: r[0].clone(), order, color_hint: r[2].clone() });
        }
        Ok(t)
    }

    /// `fc_mutations.csv` as text.
    pub fn mutations_csv(&self) -> String {
        let mut out = String::from("mutation,category,description\n");
        for m in &self.mutations {
            out.push_str(&format!("{},{},{}\n", cell(&m.name), cell(&m.category), cell(&m.description)));
        }
        out
    }

    /// `fc_mutation_patterns.csv` as text.
    pub fn patterns_csv(&self) -> String {
        let mut out = String::from("pattern_name,mutations,description,category\n");
        for p in &self.patterns {
            out.push_str(&format!(
                "{},{},{},{}\n",
                cell(&p.name),
                cell(&p.mutations_text()),
                cell(&p.description),
                cell(&p.category)
            ));
        }
        out
    }

    /// `fc_mutation_categories.csv` as text.
    pub fn categories_csv(&self) -> String {
        let mut out = String::from("category,display_order,color_hint\n");
        for c in &self.categories {
            out.push_str(&format!("{},{},{}\n", cell(&c.name), c.order, cell(&c.color_hint)));
        }
        out
    }

    /// The tables with any of the three files replaced by the given text (a user's copy);
    /// a file not given is the shipped one.
    pub fn with_overrides(
        mutations: Option<&str>,
        patterns: Option<&str>,
        categories: Option<&str>,
    ) -> Result<Self, String> {
        Self::parse(
            mutations.unwrap_or(MUTATIONS_CSV),
            patterns.unwrap_or(PATTERNS_CSV),
            categories.unwrap_or(CATEGORIES_CSV),
        )
    }

    /// The shipped tables.
    pub fn builtin() -> Self {
        Self::parse(MUTATIONS_CSV, PATTERNS_CSV, CATEGORIES_CSV).expect("the shipped Fc mutation tables are valid")
    }

    /// The row for a mutation, by name (`L234A`).
    pub fn mutation(&self, name: &str) -> Option<&FcMutation> {
        self.mutations.iter().find(|m| m.name.eq_ignore_ascii_case(name))
    }

    /// The color of a category (`color_hint`), gray when it has none or it is not a color.
    pub fn category_rgb(&self, category: &str) -> [u8; 3] {
        self.categories
            .iter()
            .find(|c| c.name == category)
            .and_then(|c| hint_rgb(&c.color_hint))
            .unwrap_or([0x9A, 0xA0, 0xA6])
    }

    /// Where a category sorts (unknown categories last).
    pub fn category_order(&self, category: &str) -> u32 {
        self.categories.iter().find(|c| c.name == category).map_or(u32::MAX, |c| c.order)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn substitutions_parse_and_deletions_do_not() {
        let s = Substitution::parse("L234A").unwrap();
        assert_eq!((s.reference, s.label.as_str(), s.residue), ('L', "234", 'A'));
        assert_eq!(s.name(), "L234A");
        assert_eq!(Substitution::parse("S239d").unwrap().name(), "S239D");
        assert_eq!(Substitution::parse("K235AC").unwrap().label, "235A");
        for bad in ["del447", "234", "L234", "LA", ""] {
            assert!(Substitution::parse(bad).is_none(), "{bad}");
        }
    }

    #[test]
    fn the_shipped_tables_parse_and_agree_with_each_other() {
        let t = FcMutationTable::builtin();
        assert!(t.mutations.len() > 50 && t.patterns.len() >= 20 && t.categories.len() == 7);
        let lalapg = t.patterns.iter().find(|p| p.name == "LALAPG").unwrap();
        assert_eq!(lalapg.mutations.iter().map(Substitution::name).collect::<Vec<_>>(), ["L234A", "L235A", "P329G"]);
        // Every mutation a set is made of is described, and every category is declared.
        for p in &t.patterns {
            for m in &p.mutations {
                assert!(t.mutation(&m.name()).is_some(), "{} of {} is not in fc_mutations.csv", m.name(), p.name);
            }
        }
        for m in &t.mutations {
            assert!(t.categories.iter().any(|c| c.name == m.category), "{}: {}", m.name, m.category);
        }
        assert_eq!(t.mutation("n297a").unwrap().category, "Fc silencing");
        assert!(t.category_order("Knob-in-hole") < t.category_order("Thiomab"));
        assert_eq!(t.category_order("nope"), u32::MAX);
    }

    #[test]
    fn the_tables_survive_being_written_and_read() {
        let t = FcMutationTable::builtin();
        let again = FcMutationTable::parse(&t.mutations_csv(), &t.patterns_csv(), &t.categories_csv()).unwrap();
        assert_eq!(t, again);
        let mut q = t.clone();
        q.mutations.push(FcMutation { name: "K1A".into(), category: "Stability".into(), description: "a, \"b\"".into() });
        let again = FcMutationTable::parse(&q.mutations_csv(), &q.patterns_csv(), &q.categories_csv()).unwrap();
        assert_eq!(q, again);
    }

    #[test]
    fn a_category_color_is_hex_or_a_color_word() {
        assert_eq!(hint_rgb("#ff8000"), Some([0xFF, 0x80, 0x00]));
        assert_eq!(hint_rgb(" Purple "), Some([0x9B, 0x59, 0xB6]));
        assert_eq!(hint_rgb("grey"), hint_rgb("gray"));
        assert_eq!(hint_rgb("chartreuse"), None);
        assert_eq!(hint_rgb("#12345"), None);
        let t = FcMutationTable::builtin();
        // Every shipped category's color word is understood.
        for c in &t.categories {
            assert!(hint_rgb(&c.color_hint).is_some(), "{}: {}", c.name, c.color_hint);
        }
        assert_eq!(t.category_rgb("Fc silencing"), hint_rgb("red").unwrap());
        assert_eq!(t.category_rgb("nope"), [0x9A, 0xA0, 0xA6]);
    }

    #[test]
    fn bad_tables_are_refused_with_the_line() {
        let ok_m = "mutation,category,description\nL234A,Fc silencing,x\n";
        let ok_p = "pattern_name,mutations,description\nLALA,L234A|L235A,x\n";
        let ok_c = "category,display_order,color_hint\nFc silencing,1,red\n";
        assert!(FcMutationTable::parse(ok_m, ok_p, ok_c).is_ok());
        let e = FcMutationTable::parse(ok_m, "pattern_name,mutations,description\nX,L234A|nope,x\n", ok_c).unwrap_err();
        assert!(e.contains("line 2") && e.contains("fc_mutation_patterns.csv"), "{e}");
        let e = FcMutationTable::parse(ok_m, ok_p, "category,display_order,color_hint\nA,first,red\n").unwrap_err();
        assert!(e.contains("whole number"), "{e}");
        let e = FcMutationTable::parse("name,category\n", ok_p, ok_c).unwrap_err();
        assert!(e.contains("columns must be"), "{e}");
    }
}
