//! The reference constant regions `crate::antibody` finds and numbers constant domains by, as a
//! table: `data/constant_references.csv` (name, chain, via, sequence).
//!
//! The shipped rows (human IgG1–4, κ, λ1, λ2 and mouse IgG1, IgG2a, κ, λ) come from the BioCSharp
//! `AntibodyData.IGSequences` table; heavy chains are CH1 + hinge + CH2 + CH3. A copy of the
//! file in the config directory replaces the shipped one, so a reference for another species
//! (rat IgG, rabbit κ…) or isotype is one more row: its name (`species isotype`, as it shows
//! in the Mutations tab), its chain, and which defining reference gives it its numbers.

/// Which chain a constant region belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Chain {
    Heavy,
    Light,
}

impl Chain {
    pub fn word(self) -> &'static str {
        match self {
            Self::Heavy => "heavy",
            Self::Light => "light",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "heavy" | "h" => Some(Self::Heavy),
            "light" | "l" => Some(Self::Light),
            _ => None,
        }
    }
}

/// Which defining reference gives a reference its numbers: the human IgG1 heavy constant region
/// (EU 118-447), the human kappa constant region (EU 108-214), the human lambda constant
/// region (Kabat 107A-215, from IMGT's correspondence table), or none (found, not numbered).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Via {
    Heavy,
    Kappa,
    Lambda,
    None,
}

impl Via {
    pub fn word(self) -> &'static str {
        match self {
            Self::Heavy => "heavy",
            Self::Kappa => "kappa",
            Self::Lambda => "lambda",
            Self::None => "none",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        match s.trim().to_ascii_lowercase().as_str() {
            "heavy" => Some(Self::Heavy),
            "kappa" => Some(Self::Kappa),
            "lambda" => Some(Self::Lambda),
            "none" | "" => Some(Self::None),
            _ => None,
        }
    }

    /// The name of the reference that defines the numbers of this family.
    pub fn defining_name(self) -> Option<&'static str> {
        match self {
            Self::Heavy => Some("human IgG1"),
            Self::Kappa => Some("human kappa"),
            Self::Lambda => Some("human lambda 1"),
            Self::None => None,
        }
    }
}

/// One reference constant region.
#[derive(Debug, Clone, PartialEq)]
pub struct ConstRef {
    /// `species isotype`: `human IgG1`, `mouse kappa`, `rat IgG2a`.
    pub name: String,
    pub chain: Chain,
    /// The residues, upper case.
    pub sequence: String,
    pub via: Via,
}

/// The fewest residues a reference needs (a stretch is numbered from 30 aligned residues).
pub const MIN_REFERENCE_LEN: usize = 30;

const BUILTIN_CSV: &str = include_str!("../data/constant_references.csv");

/// Parse a references table: `name,chain,via,sequence` (`chain` heavy or light; `via` heavy,
/// kappa, lambda or none). Whitespace inside a sequence is dropped.
pub fn parse_references(csv: &str) -> Result<Vec<ConstRef>, String> {
    let rows = crate::common_features::parse_csv(csv)?;
    let header: Vec<&str> = rows.first().map_or(Vec::new(), |h| h.iter().map(|c| c.trim()).collect());
    if header.iter().take(4).ne(["name", "chain", "via", "sequence"].iter()) {
        return Err("the columns must be name,chain,via,sequence".into());
    }
    let mut out: Vec<ConstRef> = Vec::new();
    for (n, row) in rows.iter().enumerate().skip(1) {
        if row.iter().all(|c| c.trim().is_empty()) {
            continue;
        }
        let at = |i: usize| row.get(i).map_or("", |c| c.trim());
        let line = n + 1;
        let name = at(0).to_string();
        if name.is_empty() {
            return Err(format!("line {line}: a reference needs a name"));
        }
        if out.iter().any(|r| r.name == name) {
            return Err(format!("line {line}: {name:?} is listed twice"));
        }
        let chain = Chain::parse(at(1)).ok_or_else(|| format!("line {line}: {:?} is not a chain (heavy or light)", at(1)))?;
        let via = Via::parse(at(2)).ok_or_else(|| format!("line {line}: {:?} is not heavy, kappa, lambda or none", at(2)))?;
        let sequence: String = at(3).chars().filter(|c| !c.is_whitespace()).map(|c| c.to_ascii_uppercase()).collect();
        if let Some(bad) = sequence.chars().find(|c| !crate::is_amino_acid(*c as u8) || *c == '*' || *c == '-') {
            return Err(format!("line {line}: {name}: {bad:?} is not an amino acid"));
        }
        if sequence.len() < MIN_REFERENCE_LEN {
            return Err(format!("line {line}: {name}: a reference needs at least {MIN_REFERENCE_LEN} residues"));
        }
        out.push(ConstRef { name, chain, sequence, via });
    }
    Ok(out)
}

/// A references table as CSV text.
pub fn references_to_csv(refs: &[ConstRef]) -> String {
    let mut out = String::from("name,chain,via,sequence\n");
    for r in refs {
        let name = if r.name.contains([',', '"', '\n']) {
            format!("\"{}\"", r.name.replace('"', "\"\""))
        } else {
            r.name.clone()
        };
        out.push_str(&format!("{name},{},{},{}\n", r.chain.word(), r.via.word(), r.sequence));
    }
    out
}

/// The shipped references.
pub fn builtin_references() -> Vec<ConstRef> {
    parse_references(BUILTIN_CSV).expect("data/constant_references.csv is valid")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_shipped_table_parses_and_round_trips() {
        let refs = builtin_references();
        assert_eq!(refs.len(), 11);
        for family in [Via::Heavy, Via::Kappa, Via::Lambda] {
            let name = family.defining_name().unwrap();
            let r = refs.iter().find(|r| r.name == name).unwrap_or_else(|| panic!("{name}"));
            assert_eq!(r.via, family);
        }
        assert_eq!(parse_references(&references_to_csv(&refs)).unwrap(), refs);
    }

    #[test]
    fn bad_tables_are_refused_with_the_line() {
        let seq = "A".repeat(40);
        let head = "name,chain,via,sequence\n";
        assert!(parse_references(&format!("{head}rat IgG1,heavy,heavy,{seq}\n")).is_ok());
        for (row, needle) in [
            (format!(",heavy,heavy,{seq}"), "needs a name"),
            (format!("x,sideways,heavy,{seq}"), "not a chain"),
            (format!("x,heavy,mu,{seq}"), "heavy, kappa, lambda or none"),
            ("x,heavy,heavy,ACDE".to_string(), "at least"),
            (format!("x,heavy,heavy,{seq}12"), "not an amino acid"),
        ] {
            let e = parse_references(&format!("{head}{row}\n")).unwrap_err();
            assert!(e.contains("line 2") && e.contains(needle), "{e}");
        }
        let dup = format!("{head}x,heavy,heavy,{seq}\nx,light,kappa,{seq}\n");
        assert!(parse_references(&dup).unwrap_err().contains("twice"));
        assert!(parse_references("a,b,c,d\n").unwrap_err().contains("columns"));
    }
}
