//! Peptides with branches, modifications and rings, and their one-line text form.
//!
//! A peptide is written as a single line, the form a `.sfpep` file holds and the editor under
//! the picture shows:
//!
//! ```text
//! NH2-A(Aib)YMWTSSSGK{PEG4-BrAc}GGGGS(aMeLeu)-COOH
//! ```
//!
//! | piece | meaning |
//! |---|---|
//! | first item (`NH2`, `Ac`, …) | the N-terminus (left out: `NH2`, the free amine) |
//! | last item (`COOH`, `NH2`, `OMe`, …) | the C-terminus (left out: `COOH`, the free acid) |
//! | everything between | the residues, written together; hyphens only separate the ends from the chain (a hyphen between residues is read too) |
//! | `A` / `a` | an L / D amino acid by its one-letter code; `X` is unknown |
//! | `(Aib)` | a non-natural residue, by its name in the residue table |
//! | `K[Ac]` | a chemical modification of the residue's side chain (a table entry) |
//! | `K{PEG4-BrAc}` | a branch off the side chain: linkers, fatty acids and caps joined by `-` |
//! | `C^1 … C^1` | two residues carrying the same ring number are joined by a bond |
//! | `cyc … cyc` | as first and last item: the ends are joined (head to tail) |
//!
//! The names inside `()`, `[]` and `{}` come from two editable tables ([`Library`]): the
//! non-natural residues and the groups (modifications, linkers, fatty acids, caps and the
//! terminal groups). Each holds the **mass** a name adds, which is all the properties need.

use crate::common_features::parse_csv;

/// Mass of water, monoisotopic and average.
const WATER: (f64, f64) = (18.010565, 18.01528);
/// Mass of a hydrogen atom, monoisotopic and average.
const HYDROGEN: (f64, f64) = (1.007825, 1.00794);

/// One of the twenty amino acids: code, three-letter name, name, residue masses (mono, average)
/// and Kyte–Doolittle hydropathy.
struct Std {
    code: u8,
    three: &'static str,
    name: &'static str,
    mono: f64,
    avg: f64,
    kd: f64,
}

const STD: [Std; 20] = [
    Std { code: b'A', three: "Ala", name: "Alanine", mono: 71.03711, avg: 71.0788, kd: 1.8 },
    Std { code: b'R', three: "Arg", name: "Arginine", mono: 156.10111, avg: 156.1875, kd: -4.5 },
    Std { code: b'N', three: "Asn", name: "Asparagine", mono: 114.04293, avg: 114.1038, kd: -3.5 },
    Std { code: b'D', three: "Asp", name: "Aspartic acid", mono: 115.02694, avg: 115.0886, kd: -3.5 },
    Std { code: b'C', three: "Cys", name: "Cysteine", mono: 103.00919, avg: 103.1388, kd: 2.5 },
    Std { code: b'Q', three: "Gln", name: "Glutamine", mono: 128.05858, avg: 128.1307, kd: -3.5 },
    Std { code: b'E', three: "Glu", name: "Glutamic acid", mono: 129.04259, avg: 129.1155, kd: -3.5 },
    Std { code: b'G', three: "Gly", name: "Glycine", mono: 57.02146, avg: 57.0519, kd: -0.4 },
    Std { code: b'H', three: "His", name: "Histidine", mono: 137.05891, avg: 137.1411, kd: -3.2 },
    Std { code: b'I', three: "Ile", name: "Isoleucine", mono: 113.08406, avg: 113.1594, kd: 4.5 },
    Std { code: b'L', three: "Leu", name: "Leucine", mono: 113.08406, avg: 113.1594, kd: 3.8 },
    Std { code: b'K', three: "Lys", name: "Lysine", mono: 128.09496, avg: 128.1741, kd: -3.9 },
    Std { code: b'M', three: "Met", name: "Methionine", mono: 131.04049, avg: 131.1926, kd: 1.9 },
    Std { code: b'F', three: "Phe", name: "Phenylalanine", mono: 147.06841, avg: 147.1766, kd: 2.8 },
    Std { code: b'P', three: "Pro", name: "Proline", mono: 97.05276, avg: 97.1167, kd: -1.6 },
    Std { code: b'S', three: "Ser", name: "Serine", mono: 87.03203, avg: 87.0782, kd: -0.8 },
    Std { code: b'T', three: "Thr", name: "Threonine", mono: 101.04768, avg: 101.1051, kd: -0.7 },
    Std { code: b'W', three: "Trp", name: "Tryptophan", mono: 186.07931, avg: 186.2132, kd: -0.9 },
    Std { code: b'Y', three: "Tyr", name: "Tyrosine", mono: 163.06333, avg: 163.1760, kd: -1.3 },
    Std { code: b'V', three: "Val", name: "Valine", mono: 99.06841, avg: 99.1326, kd: 4.2 },
];

fn std(code: u8) -> Option<&'static Std> {
    STD.iter().find(|s| s.code == code.to_ascii_uppercase())
}

/// The letters of the twenty standard amino acids, in the order the editor's menu lists them.
pub fn standard_letters() -> impl Iterator<Item = (char, &'static str, &'static str)> {
    STD.iter().map(|s| (s.code as char, s.three, s.name))
}

/// A non-natural residue of the residue table.
#[derive(Debug, Clone, PartialEq)]
pub struct ResidueDef {
    pub name: String,
    /// The standard residue it behaves like for charge and hydropathy (`K` for ornithine); empty
    /// when it is neutral and neither.
    pub parent: String,
    /// Mass of the residue inside a chain (the amino acid less water): worked out from `formula`.
    pub mono: f64,
    pub avg: f64,
    /// The atoms of the free amino acid (`C7H16N2O2` for N-methyllysine). The residue in a chain
    /// is that less one water, which is subtracted for you.
    pub formula: String,
    pub note: String,
    /// How GenScript writes it inside `{}` when ordering (`AIB`, `NMe-Lys`); empty = the same as `name`.
    pub genscript: String,
}

/// What a group of the group table is, which decides where the editor offers it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GroupKind {
    /// A modification written in `[]` after a residue.
    Mod,
    /// A linker, fatty acid, label or cap: a piece of a `{}` branch.
    Linker,
    Lipid,
    Label,
    Cap,
    /// A group for the N-terminus / the C-terminus.
    NTerm,
    CTerm,
}

impl GroupKind {
    pub fn parse(s: &str) -> Option<Self> {
        Some(match s.trim().to_ascii_lowercase().as_str() {
            "mod" | "modification" => Self::Mod,
            "linker" | "spacer" => Self::Linker,
            "lipid" | "fatty acid" | "fatty_acid" => Self::Lipid,
            "label" => Self::Label,
            "cap" => Self::Cap,
            "nterm" | "n-term" => Self::NTerm,
            "cterm" | "c-term" => Self::CTerm,
            _ => return None,
        })
    }

    pub fn word(self) -> &'static str {
        match self {
            Self::Mod => "mod",
            Self::Linker => "linker",
            Self::Lipid => "lipid",
            Self::Label => "label",
            Self::Cap => "cap",
            Self::NTerm => "nterm",
            Self::CTerm => "cterm",
        }
    }

    /// May appear in a `{}` branch.
    pub fn in_branch(self) -> bool {
        matches!(self, Self::Linker | Self::Lipid | Self::Label | Self::Cap)
    }
}

/// A named group and the mass it adds when attached.
#[derive(Debug, Clone, PartialEq)]
pub struct GroupDef {
    pub name: String,
    pub kind: GroupKind,
    /// Net mass added to the peptide (monoisotopic / average), worked out from `formula`.
    pub mono: f64,
    pub avg: f64,
    /// For a linker, lipid, label or cap: the atoms of the free molecule (the amino-PEG acid, the
    /// fatty acid, the biotin), which loses one water when it joins, subtracted for you. For a
    /// modification or an end group: the atoms it adds, with a minus sign (`-NH3`) for atoms it
    /// takes away, `0` for none (see [`parse_formula`]).
    pub formula: String,
    pub note: String,
    /// How GenScript names it (`Br-AC`, `gamma-glu`) when it is part of a branch; empty = `name`.
    pub genscript: String,
}

/// The two tables.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Library {
    pub residues: Vec<ResidueDef>,
    pub groups: Vec<GroupDef>,
}

const RESIDUES_CSV: &str = include_str!("../data/peptide_residues.csv");
const GROUPS_CSV: &str = include_str!("../data/peptide_groups.csv");

fn table(text: &str) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    let mut rows = parse_csv(text)?.into_iter();
    let header = rows.next().unwrap_or_default().into_iter().map(|h| h.trim().to_ascii_lowercase()).collect();
    Ok((header, rows.filter(|r| r.iter().any(|c| !c.trim().is_empty())).collect()))
}

/// The formula of a molecule that joins a chain by condensation (an amino acid, a linker, a fatty
/// acid, a cap) less the water it loses: the atoms it adds.
fn less_water(free: &str) -> String {
    format!("{free}-H2O")
}

/// A formula in the order and form of a file: Hill order, counts only.
fn tidy(formula: &str) -> String {
    match parse_formula(formula) {
        Ok(a) if a.values().all(|n| *n > 0) => format_formula(&a),
        _ => formula.to_string(),
    }
}

impl ResidueDef {
    /// The atoms the residue adds to a chain: its free amino acid less water.
    pub fn net_formula(&self) -> String {
        if self.formula.trim().is_empty() { String::new() } else { less_water(&self.formula) }
    }

    /// Work the two masses out from the formula (the residue inside a chain, so less water).
    pub fn refresh_masses(&mut self) -> Result<(), String> {
        (self.mono, self.avg) = formula_mass(&self.net_formula())?;
        Ok(())
    }
}

impl GroupDef {
    /// The atoms the group adds: a linker, fatty acid, label or cap is the free molecule and joins
    /// with the loss of water; a modification or an end group is written as the atoms it adds.
    pub fn net_formula(&self) -> String {
        if self.formula.trim().is_empty() {
            String::new()
        } else if self.kind.in_branch() {
            less_water(&self.formula)
        } else {
            self.formula.clone()
        }
    }

    /// Work the two masses out from the formula.
    pub fn refresh_masses(&mut self) -> Result<(), String> {
        (self.mono, self.avg) = formula_mass(&self.net_formula())?;
        Ok(())
    }
}

impl Library {
    /// The shipped tables.
    pub fn builtin() -> Self {
        Self::from_csv(RESIDUES_CSV, GROUPS_CSV).0
    }

    /// Read both tables from CSV text; a bad row is skipped and reported. Every mass is worked
    /// out from the row's formula (the columns are `name,parent,formula,note` and
    /// `name,kind,formula,note`). A file from before that, with `mono` and `avg` columns, still
    /// reads: its formulas were the atoms added, so a residue or branch piece gets its water back
    /// to become the free molecule; a row with no formula cannot be read.
    pub fn from_csv(residues: &str, groups: &str) -> (Self, Vec<String>) {
        let mut warnings = Vec::new();
        let mut lib = Library::default();
        match table(residues) {
            Ok((h, rows)) => {
                let col = |n: &str| h.iter().position(|c| c == n);
                let (cn, cp, cf, cno) = (col("name"), col("parent"), col("formula"), col("note"));
                let old = col("mono").is_some();
                for (i, r) in rows.iter().enumerate() {
                    let line = i + 2;
                    let get = |c: Option<usize>| c.and_then(|c| r.get(c));
                    let name = get(cn).map(|s| s.trim().to_string()).unwrap_or_default();
                    let mut formula = formula_cell(get(cf), "residues", &name, line, &mut warnings);
                    let parsed = (|| {
                        if name.is_empty() {
                            return Err(format!("line {line}: no name"));
                        }
                        if formula.is_empty() {
                            return Err(format!("line {line}: {name} has no formula (the masses are worked out from it)"));
                        }
                        if old {
                            formula = tidy(&format!("{formula}+H2O"));
                        }
                        let mut d = ResidueDef {
                            name: name.clone(),
                            parent: get(cp).map(|s| s.trim().to_ascii_uppercase()).unwrap_or_default(),
                            mono: 0.0,
                            avg: 0.0,
                            formula: formula.clone(),
                            note: get(cno).map(|s| s.trim().to_string()).unwrap_or_default(),
                            genscript: get(col("genscript")).map(|s| s.trim().to_string()).unwrap_or_default(),
                        };
                        d.refresh_masses().map_err(|e| format!("line {line}: {name}: {e}"))?;
                        Ok(d)
                    })();
                    match parsed {
                        Ok(d) if lib.residues.iter().any(|o| o.name.eq_ignore_ascii_case(&d.name)) => {
                            warnings.push(format!("residues line {line}: {:?} is listed twice", d.name))
                        }
                        Ok(d) => lib.residues.push(d),
                        Err(e) => warnings.push(format!("residues {e}")),
                    }
                }
            }
            Err(e) => warnings.push(format!("residues: {e}")),
        }
        match table(groups) {
            Ok((h, rows)) => {
                let col = |n: &str| h.iter().position(|c| c == n);
                let (cn, ck, cf, cno) = (col("name"), col("kind"), col("formula"), col("note"));
                let old = col("mono").is_some();
                for (i, r) in rows.iter().enumerate() {
                    let line = i + 2;
                    let get = |c: Option<usize>| c.and_then(|c| r.get(c));
                    let name = get(cn).map(|s| s.trim().to_string()).unwrap_or_default();
                    let mut formula = formula_cell(get(cf), "groups", &name, line, &mut warnings);
                    let parsed = (|| {
                        if name.is_empty() {
                            return Err(format!("line {line}: no name"));
                        }
                        let kind = get(ck)
                            .and_then(|k| GroupKind::parse(k))
                            .ok_or_else(|| format!("line {line}: kind must be mod, linker, lipid, label, cap, nterm or cterm"))?;
                        if formula.is_empty() {
                            return Err(format!("line {line}: {name} has no formula (the masses are worked out from it; 0 for no atoms)"));
                        }
                        if old && kind.in_branch() {
                            formula = tidy(&format!("{formula}+H2O"));
                        }
                        let mut d = GroupDef {
                            name: name.clone(),
                            kind,
                            mono: 0.0,
                            avg: 0.0,
                            formula: formula.clone(),
                            note: get(cno).map(|s| s.trim().to_string()).unwrap_or_default(),
                            genscript: get(col("genscript")).map(|s| s.trim().to_string()).unwrap_or_default(),
                        };
                        d.refresh_masses().map_err(|e| format!("line {line}: {name}: {e}"))?;
                        Ok(d)
                    })();
                    match parsed {
                        Ok(d) => lib.groups.push(d),
                        Err(e) => warnings.push(format!("groups {e}")),
                    }
                }
            }
            Err(e) => warnings.push(format!("groups: {e}")),
        }
        (lib, warnings)
    }

    /// Work every mass out from its formula again (after the formulas were edited); the first
    /// row that cannot be read is named.
    pub fn refresh_masses(&mut self) -> Result<(), String> {
        for r in &mut self.residues {
            r.refresh_masses().map_err(|e| format!("{}: {e}", r.name))?;
        }
        for g in &mut self.groups {
            g.refresh_masses().map_err(|e| format!("{}: {e}", g.name))?;
        }
        Ok(())
    }

    /// The residue table as CSV.
    pub fn residues_csv(&self) -> String {
        let mut s = String::from("name,parent,formula,note,genscript\n");
        for r in &self.residues {
            s.push_str(&format!("{},{},{},{},{}\n", cell(&r.name), cell(&r.parent), cell(&r.formula), cell(&r.note), cell(&r.genscript)));
        }
        s
    }

    /// The group table as CSV.
    pub fn groups_csv(&self) -> String {
        let mut s = String::from("name,kind,formula,note,genscript\n");
        for g in &self.groups {
            s.push_str(&format!("{},{},{},{},{}\n", cell(&g.name), g.kind.word(), cell(&g.formula), cell(&g.note), cell(&g.genscript)));
        }
        s
    }

    pub fn residue(&self, name: &str) -> Option<&ResidueDef> {
        self.residues.iter().find(|r| r.name.eq_ignore_ascii_case(name))
    }

    /// A group by name, of any kind in `kinds`.
    pub fn group(&self, name: &str, kinds: impl Fn(GroupKind) -> bool) -> Option<&GroupDef> {
        self.groups.iter().find(|g| g.name.eq_ignore_ascii_case(name) && kinds(g.kind))
    }

    /// The names of the groups of one kind, for the editor's menus.
    pub fn names(&self, kinds: impl Fn(GroupKind) -> bool) -> Vec<&str> {
        self.groups.iter().filter(|g| kinds(g.kind)).map(|g| g.name.as_str()).collect()
    }
}

/// Atoms by element symbol; a count may be negative (a group that takes atoms away).
pub type Atoms = std::collections::BTreeMap<String, i32>;

/// Read a formula such as `C4H7NO`. In a group's formula a sign applies to every element after it
/// until the next sign, so `-NH3` takes away one N and three H, and `NH-O` is `+N +H -O`. `0`
/// is no atoms at all.
pub fn parse_formula(text: &str) -> Result<Atoms, String> {
    let mut atoms = Atoms::new();
    let mut sign = 1;
    let mut chars = text.trim().chars().filter(|c| !c.is_whitespace()).peekable();
    while let Some(c) = chars.next() {
        match c {
            '+' => sign = 1,
            '-' => sign = -1,
            '0' if atoms.is_empty() && chars.peek().is_none() => {}
            c if c.is_ascii_uppercase() => {
                let mut sym = c.to_string();
                if let Some(l) = chars.next_if(|l| l.is_ascii_lowercase()) {
                    sym.push(l);
                }
                let mut n = String::new();
                while let Some(d) = chars.next_if(|d| d.is_ascii_digit()) {
                    n.push(d);
                }
                let n: i32 = if n.is_empty() { 1 } else { n.parse().map_err(|_| format!("{sym}{n} is too large"))? };
                *atoms.entry(sym).or_insert(0) += sign * n;
            }
            c => return Err(format!("unexpected {c:?} in the formula {text:?}")),
        }
    }
    atoms.retain(|_, n| *n != 0);
    Ok(atoms)
}

/// Monoisotopic and average mass of one atom of `element`: the lightest common isotope's mass, and
/// the standard atomic weight (IUPAC: C 12.0107, which is what online mass calculators use).
fn element_masses(element: &str) -> Option<(f64, f64)> {
    Some(match element {
        "H" => (1.00782503, 1.00794),
        "C" => (12.0, 12.0107),
        "N" => (14.0030740, 14.0067),
        "O" => (15.9949146, 15.9994),
        "S" => (31.9720707, 32.065),
        "P" => (30.9737620, 30.973762),
        "F" => (18.9984032, 18.9984032),
        "Cl" => (34.9688527, 35.453),
        "Br" => (78.9183376, 79.904),
        "I" => (126.904473, 126.90447),
        "Se" => (79.9165213, 78.96),
        "B" => (11.0093054, 10.811),
        "Si" => (27.9769265, 28.0855),
        "Na" => (22.98976928, 22.98977),
        "K" => (38.9637069, 39.0983),
        "Mg" => (23.9850417, 24.305),
        "Ca" => (39.9625912, 40.078),
        "Fe" => (55.9349375, 55.845),
        "Cu" => (62.9295975, 63.546),
        "Zn" => (63.9291422, 65.38),
        _ => return None,
    })
}

/// The monoisotopic and average mass of a formula (see [`parse_formula`]; a minus sign takes
/// mass away), for a table entry that gives the atoms and not the mass.
pub fn formula_mass(text: &str) -> Result<(f64, f64), String> {
    let (mut mono, mut avg) = (0.0, 0.0);
    for (e, n) in parse_formula(text)? {
        let (m, a) = element_masses(&e).ok_or_else(|| format!("no mass is known for the element {e}"))?;
        mono += m * n as f64;
        avg += a * n as f64;
    }
    Ok((mono, avg))
}

/// Add `times` × the formula `text` to `total`; false when the text is empty (not known) or not
/// a formula.
fn add_formula(total: &mut Atoms, text: &str, times: i32) -> bool {
    if text.trim().is_empty() {
        return false;
    }
    match parse_formula(text) {
        Ok(a) => {
            for (e, n) in a {
                *total.entry(e).or_insert(0) += n * times;
            }
            true
        }
        Err(_) => false,
    }
}

/// A formula in Hill order (C, then H, then the rest alphabetically), e.g. `C187H291N45O59`.
pub fn format_formula(atoms: &Atoms) -> String {
    let mut out = String::new();
    let mut put = |e: &str, n: i32| {
        if n != 0 {
            out.push_str(e);
            if n != 1 {
                out.push_str(&n.to_string());
            }
        }
    };
    for e in ["C", "H"] {
        if let Some(n) = atoms.get(e) {
            put(e, *n);
        }
    }
    for (e, n) in atoms.iter().filter(|(e, _)| !matches!(e.as_str(), "C" | "H")) {
        put(e, *n);
    }
    out
}

/// A formula cell of a table row: empty stays empty; one that does not read is dropped and
/// reported.
fn formula_cell(cell: Option<&String>, table: &str, name: &str, line: usize, warnings: &mut Vec<String>) -> String {
    let text = cell.map(|c| c.trim().to_string()).unwrap_or_default();
    if text.is_empty() {
        return text;
    }
    match parse_formula(&text) {
        Ok(_) => text,
        Err(e) => {
            warnings.push(format!("{table} line {line}: formula of {name:?} not read ({e})"));
            String::new()
        }
    }
}

/// The atoms of a standard residue inside a chain.
fn std_formula(code: u8) -> &'static str {
    match code.to_ascii_uppercase() {
        b'A' => "C3H5NO",
        b'R' => "C6H12N4O",
        b'N' => "C4H6N2O2",
        b'D' => "C4H5NO3",
        b'C' => "C3H5NOS",
        b'Q' => "C5H8N2O2",
        b'E' => "C5H7NO3",
        b'G' => "C2H3NO",
        b'H' => "C6H7N3O",
        b'I' | b'L' => "C6H11NO",
        b'K' => "C6H12N2O",
        b'M' => "C5H9NOS",
        b'F' => "C9H9NO",
        b'P' => "C5H7NO",
        b'S' => "C3H5NO2",
        b'T' => "C4H7NO2",
        b'W' => "C11H10N2O",
        b'Y' => "C9H9NO2",
        b'V' => "C5H9NO",
        _ => "",
    }
}

fn cell(s: &str) -> String {
    if s.contains([',', '"', '\n']) {
        format!("\"{}\"", s.replace('"', "\"\""))
    } else {
        s.to_string()
    }
}

/// What a residue is.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Code {
    /// One of the twenty (upper case letter), or `X`.
    Std(u8),
    /// A name from the residue table.
    Custom(String),
}

/// One residue of a peptide.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Res {
    pub code: Code,
    /// A D amino acid (a standard letter written in lower case).
    pub d: bool,
    /// Modifications of the side chain, by name.
    pub mods: Vec<String>,
    /// The branch off the side chain, from the residue outward.
    pub branch: Vec<String>,
    /// Ring numbers: two residues with the same number are bonded.
    pub rings: Vec<u32>,
    /// The features (see [`Peptide::features`]) this residue is part of, by id. Not part of the
    /// peptide's text; a `.sfpep` file keeps them on `@a-b` lines.
    pub feats: Vec<u32>,
}

impl Res {
    pub fn std(letter: char) -> Self {
        Self { code: Code::Std(letter.to_ascii_uppercase() as u8), d: letter.is_ascii_lowercase(), mods: vec![], branch: vec![], rings: vec![], feats: vec![] }
    }

    pub fn custom(name: &str) -> Self {
        Self { code: Code::Custom(name.to_string()), d: false, mods: vec![], branch: vec![], rings: vec![], feats: vec![] }
    }

    /// What the picture writes in the residue's circle: its letter (lower case for a D amino acid)
    /// or its name.
    pub fn label(&self) -> String {
        match &self.code {
            Code::Std(c) => (if self.d { c.to_ascii_lowercase() } else { *c } as char).to_string(),
            Code::Custom(n) => n.clone(),
        }
    }

    /// The standard residue it stands for in charge and hydropathy.
    pub fn parent(&self, lib: &Library) -> Option<u8> {
        match &self.code {
            Code::Std(c) => Some(*c),
            Code::Custom(n) => lib.residue(n).and_then(|d| d.parent.bytes().next()),
        }
    }

    /// The text form of the residue.
    pub fn text(&self) -> String {
        let mut s = match &self.code {
            Code::Std(_) => self.label(),
            Code::Custom(n) => format!("({n})"),
        };
        for m in &self.mods {
            s.push_str(&format!("[{m}]"));
        }
        if !self.branch.is_empty() {
            s.push_str(&format!("{{{}}}", self.branch.join("-")));
        }
        for r in &self.rings {
            s.push_str(&format!("^{r}"));
        }
        s
    }
}

/// How GenScript names a side-chain branch. Known whole branches have their own name
/// (`PEG4-BrAc` is their `Br-AC`); anything else keeps its pieces joined by `-`.
fn genscript_branch(branch: &[String], lib: &Library) -> String {
    const WHOLE: [(&str, &str); 1] = [("PEG4-BrAc", "Br-AC")];
    let joined = branch.join("-");
    if let Some((_, v)) = WHOLE.iter().find(|(k, _)| k.eq_ignore_ascii_case(&joined)) {
        return (*v).to_string();
    }
    let piece = |p: &String| -> String {
        lib.group(p, GroupKind::in_branch).map(|g| g.genscript.trim()).filter(|g| !g.is_empty()).unwrap_or(p).to_string()
    };
    branch.iter().map(piece).collect::<Vec<_>>().join("-")
}

/// A peptide: residues from the N-terminus to the C-terminus.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Peptide {
    /// The N-terminal group (`NH2` free amine, `Ac`, …; `cyc` with a `cyc` C-terminus is a
    /// head-to-tail ring).
    pub n_term: String,
    pub c_term: String,
    pub residues: Vec<Res>,
    /// The text of each feature, by id: a comment on a range of residues (those whose `feats`
    /// list the id). Not part of the peptide's text.
    pub features: std::collections::BTreeMap<u32, String>,
}

impl Default for Peptide {
    fn default() -> Self {
        Self { n_term: "NH2".into(), c_term: "COOH".into(), residues: Vec::new(), features: Default::default() }
    }
}

/// How two residues of a ring number are joined, which decides the mass the bond takes off.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BondKind {
    /// Two cysteines (or the like): a disulfide, two hydrogens lost.
    Disulfide,
    /// A side-chain amine and a side-chain acid: a lactam, water lost.
    Lactam,
    /// Anything else: shown as a bond, mass unchanged.
    Crosslink,
}

impl BondKind {
    pub fn word(self) -> &'static str {
        match self {
            Self::Disulfide => "disulfide",
            Self::Lactam => "lactam",
            Self::Crosslink => "crosslink",
        }
    }
}

/// A bond between two residues (indices into the peptide).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Bond {
    pub a: usize,
    pub b: usize,
    pub ring: u32,
    pub kind: BondKind,
}

impl Peptide {
    /// Read the text form. Names are checked against `lib`.
    pub fn parse(text: &str, lib: &Library) -> Result<Self, String> {
        // Spaces and the invisible characters a paste can carry (zero-width space, BOM) are not part of it.
        let text: String = text
            .chars()
            .filter(|c| !c.is_whitespace() && !matches!(*c, '\u{200b}'..='\u{200f}' | '\u{2060}' | '\u{feff}'))
            .collect();
        if text.is_empty() {
            return Ok(Self::default());
        }
        let mut items = split_top(&text)?;
        let mut p = Peptide::default();
        if let Some(first) = items.first() {
            if first.eq_ignore_ascii_case("cyc") || lib.group(first, |k| k == GroupKind::NTerm).is_some() {
                p.n_term = lib.group(first, |k| k == GroupKind::NTerm).map_or("cyc".to_string(), |g| g.name.clone());
                items.remove(0);
            }
        }
        if let Some(last) = items.last() {
            if last.eq_ignore_ascii_case("cyc") || lib.group(last, |k| k == GroupKind::CTerm).is_some() {
                p.c_term = lib.group(last, |k| k == GroupKind::CTerm).map_or("cyc".to_string(), |g| g.name.clone());
                items.pop();
            }
        }
        if (p.n_term == "cyc") != (p.c_term == "cyc") {
            return Err("cyc must be both the first and the last item (a head-to-tail ring)".into());
        }
        // An item may hold several residues written together (`GAK[Ac]F`).
        for item in &items {
            let mut rest = item.as_str();
            while !rest.is_empty() {
                let n = p.residues.len() + 1;
                let (res, tail) = parse_residue(rest, lib).map_err(|e| format!("residue {n}: {e}"))?;
                p.residues.push(res);
                rest = tail;
            }
        }
        let mut seen = std::collections::BTreeMap::<u32, usize>::new();
        for r in &p.residues {
            for n in &r.rings {
                *seen.entry(*n).or_default() += 1;
            }
        }
        if let Some((n, c)) = seen.iter().find(|(_, c)| **c != 2) {
            return Err(format!("ring {n} is on {c} residue{}; a ring joins exactly two", if *c == 1 { "" } else { "s" }));
        }
        Ok(p)
    }

    /// The text form.
    pub fn to_text(&self) -> String {
        // Hyphens only between the ends and the chain: `NH2-AY(Aib)K{PEG4}-COOH`.
        let chain: String = self.residues.iter().map(Res::text).collect();
        if chain.is_empty() {
            format!("{}-{}", self.n_term, self.c_term)
        } else {
            format!("{}-{chain}-{}", self.n_term, self.c_term)
        }
    }

    /// The peptide as GenScript writes one when ordering: no N- or C-terminal groups, a
    /// non-natural residue as `{Aib}`, and a residue with a branch as one braced name,
    /// `{Lys(Br-AC)}` (the spacer in front of a bromoacetyl is not part of their name; see
    /// [`genscript_branch`]). Rings are not written (GenScript takes disulfides as a separate
    /// order note) and a `[modification]` stays as it is, since their name for it is not known.
    pub fn to_genscript(&self, lib: &Library) -> String {
        let mut out = String::new();
        for r in &self.residues {
            let branch = if r.branch.is_empty() { String::new() } else { genscript_branch(&r.branch, lib) };
            match &r.code {
                // A standard residue with a branch is one braced name: `{Lys(Br-AC)}`.
                Code::Std(c) if !branch.is_empty() => {
                    let three = std(*c).map_or("Xaa", |s| s.three);
                    out.push_str(&format!("{{{}{three}({branch})}}", if r.d { "D-" } else { "" }));
                }
                // A D amino acid is braced as well: `{D-Ala}`.
                Code::Std(c) if r.d => out.push_str(&format!("{{D-{}}}", std(*c).map_or("Xaa", |s| s.three))),
                Code::Std(_) => out.push_str(&r.label()),
                Code::Custom(n) => {
                    let name = lib.residue(n).map(|d| d.genscript.trim()).filter(|g| !g.is_empty()).unwrap_or(n);
                    if branch.is_empty() {
                        out.push_str(&format!("{{{name}}}"));
                    } else {
                        out.push_str(&format!("{{{name}({branch})}}"));
                    }
                }
            }
            for m in &r.mods {
                out.push_str(&format!("[{m}]"));
            }
        }
        out
    }

    /// Ring bonds, in ring-number order.
    pub fn bonds(&self, lib: &Library) -> Vec<Bond> {
        let mut at = std::collections::BTreeMap::<u32, Vec<usize>>::new();
        for (i, r) in self.residues.iter().enumerate() {
            for n in &r.rings {
                at.entry(*n).or_default().push(i);
            }
        }
        at.into_iter()
            .filter(|(_, v)| v.len() == 2)
            .map(|(ring, v)| Bond { a: v[0], b: v[1], ring, kind: bond_kind(&self.residues[v[0]], &self.residues[v[1]], lib) })
            .collect()
    }

    /// The smallest ring number not in use.
    pub fn free_ring(&self) -> u32 {
        (1..).find(|n| !self.residues.iter().any(|r| r.rings.contains(n))).unwrap_or(1)
    }

    /// Bond residues `a` and `b` with a fresh ring number.
    pub fn link(&mut self, a: usize, b: usize) {
        if a == b || a >= self.residues.len() || b >= self.residues.len() {
            return;
        }
        let n = self.free_ring();
        self.residues[a].rings.push(n);
        self.residues[b].rings.push(n);
    }

    /// Remove every bond of residue `i` (and the other end of each).
    pub fn unlink(&mut self, i: usize) {
        let Some(r) = self.residues.get(i) else { return };
        let gone = r.rings.clone();
        for r in &mut self.residues {
            r.rings.retain(|n| !gone.contains(n));
        }
    }

    /// Delete residue `i`, with its bonds.
    pub fn remove(&mut self, i: usize) {
        self.unlink(i);
        if i < self.residues.len() {
            self.residues.remove(i);
            self.prune_features();
        }
    }

    /// Insert `res` at `i`.
    pub fn insert(&mut self, i: usize, res: Res) {
        self.residues.insert(i.min(self.residues.len()), res);
    }

    /// A peptide of the letters of a protein sequence (anything that is not a letter, and the
    /// letters that are not amino acids, become `X`).
    pub fn from_protein(seq: &[u8]) -> Self {
        Self {
            residues: seq
                .iter()
                .filter(|b| !b.is_ascii_whitespace() && **b != b'*' && **b != b'-')
                .map(|&b| {
                    let c = (b as char).to_ascii_uppercase();
                    Res::std(if std(c as u8).is_some() { c } else { 'X' })
                })
                .collect(),
            ..Self::default()
        }
    }

    /// The properties of the peptide at `ph`.
    pub fn properties(&self, lib: &Library, ph: f64) -> Props {
        let mut p = Props::default();
        p.length = self.residues.len();
        if self.residues.is_empty() {
            return p;
        }
        let (mut mono, mut avg) = (0.0, 0.0);
        let mut hydro = Vec::new();
        // The atoms add up alongside the mass; a table entry with no formula is named, and the
        // total is left out.
        let mut atoms = Atoms::new();
        let mut missing: Vec<String> = Vec::new();
        let mut add = |atoms: &mut Atoms, text: &str, times: i32, name: &str| {
            if !add_formula(atoms, text, times) && !missing.iter().any(|m| m == name) {
                missing.push(name.to_string());
            }
        };
        for r in &self.residues {
            match &r.code {
                Code::Std(b'X') => p.unknown += 1,
                Code::Std(c) => {
                    let s = std(*c).expect("a standard letter");
                    mono += s.mono;
                    avg += formula_mass(std_formula(*c)).map_or(s.avg, |m| m.1);
                    hydro.push(s.kd);
                    add(&mut atoms, std_formula(*c), 1, "");
                    match s.code {
                        b'W' => p.n_trp += 1,
                        b'Y' => p.n_tyr += 1,
                        b'C' => p.n_cys += 1,
                        _ => {}
                    }
                }
                Code::Custom(n) => {
                    if let Some(d) = lib.residue(n) {
                        mono += d.mono;
                        avg += d.avg;
                        add(&mut atoms, &d.net_formula(), 1, &d.name);
                        if let Some(s) = d.parent.bytes().next().and_then(std) {
                            hydro.push(s.kd);
                        }
                    }
                }
            }
            for m in &r.mods {
                if let Some(g) = lib.group(m, |k| k == GroupKind::Mod) {
                    mono += g.mono;
                    avg += g.avg;
                    add(&mut atoms, &g.net_formula(), 1, &g.name);
                }
            }
            for c in &r.branch {
                if let Some(g) = lib.group(c, GroupKind::in_branch) {
                    mono += g.mono;
                    avg += g.avg;
                    add(&mut atoms, &g.net_formula(), 1, &g.name);
                } else if let Some(s) = c.bytes().next().filter(|_| c.len() == 1).and_then(std) {
                    mono += s.mono;
                    avg += s.avg;
                    add(&mut atoms, std_formula(s.code), 1, c);
                }
            }
        }
        // Ends: a ring head to tail has no water and no end groups.
        if self.n_term == "cyc" && self.c_term == "cyc" {
            p.cyclic = true;
        } else {
            mono += WATER.0;
            avg += WATER.1;
            add(&mut atoms, "H2O", 1, "");
            if let Some(g) = lib.group(&self.n_term, |k| k == GroupKind::NTerm) {
                mono += g.mono;
                avg += g.avg;
                add(&mut atoms, &g.net_formula(), 1, &g.name);
            }
            if let Some(g) = lib.group(&self.c_term, |k| k == GroupKind::CTerm) {
                mono += g.mono;
                avg += g.avg;
                add(&mut atoms, &g.net_formula(), 1, &g.name);
            }
        }
        for b in self.bonds(lib) {
            match b.kind {
                BondKind::Disulfide => {
                    mono -= 2.0 * HYDROGEN.0;
                    avg -= 2.0 * HYDROGEN.1;
                    add(&mut atoms, "H2", -1, "");
                    p.n_ss += 1;
                }
                BondKind::Lactam => {
                    mono -= WATER.0;
                    avg -= WATER.1;
                    add(&mut atoms, "H2O", -1, "");
                }
                BondKind::Crosslink => {}
            }
        }
        p.formula = missing.is_empty().then(|| format_formula(&atoms));
        p.formula_missing = missing;
        p.mono = mono;
        p.avg = avg;
        p.gravy = (!hydro.is_empty()).then(|| hydro.iter().sum::<f64>() / hydro.len() as f64);
        p.ext280 = p.n_trp as f64 * 5500.0 + p.n_tyr as f64 * 1490.0 + p.n_ss as f64 * 125.0;
        p.charge = self.charge_at(lib, ph);
        p.pi = (0..=1400)
            .map(|i| i as f64 / 100.0)
            .min_by(|a, b| self.charge_at(lib, *a).abs().total_cmp(&self.charge_at(lib, *b).abs()));
        p
    }

    /// Net charge at `ph` (Henderson–Hasselbalch over the ionizable groups).
    pub fn charge_at(&self, lib: &Library, ph: f64) -> f64 {
        let pos = |pka: f64| 1.0 / (1.0 + 10f64.powf(ph - pka));
        let neg = |pka: f64| -1.0 / (1.0 + 10f64.powf(pka - ph));
        let mut q = 0.0;
        // A free amine / acid carries a charge; an acetylated or amidated end does not.
        if self.n_term == "NH2" {
            q += pos(9.0);
        }
        if self.c_term == "COOH" {
            q += neg(2.0);
        }
        let bonded = |i: usize| !self.residues[i].rings.is_empty();
        for (i, r) in self.residues.iter().enumerate() {
            let used = !r.mods.is_empty() || !r.branch.is_empty();
            match r.parent(lib) {
                Some(b'K') if !used && !bonded(i) => q += pos(10.5),
                Some(b'R') if !used => q += pos(12.5),
                Some(b'H') if !used => q += pos(6.0),
                Some(b'D') if !used && !bonded(i) => q += neg(3.9),
                Some(b'E') if !used && !bonded(i) => q += neg(4.1),
                Some(b'C') if !bonded(i) && !used => q += neg(8.3),
                Some(b'Y') if !used => q += neg(10.1),
                _ => {}
            }
        }
        q
    }
}

/// What a residue's side chain can bond as, for working out a bond's kind: its parent standard
/// residue, or (for a residue with none, like aminoadipic acid) what its formula says: one N and
/// four O is a side-chain acid (`D`), two N and two O a side-chain amine (`K`).
fn bonding_parent(r: &Res, lib: &Library) -> Option<u8> {
    if let Some(p) = r.parent(lib) {
        return Some(p);
    }
    let Code::Custom(n) = &r.code else { return None };
    let atoms = parse_formula(&lib.residue(n)?.formula).ok()?;
    let count = |e: &str| atoms.get(e).copied().unwrap_or(0);
    let only_chno = atoms.keys().all(|k| matches!(k.as_str(), "C" | "H" | "N" | "O"));
    match (only_chno, count("N"), count("O")) {
        (true, 1, 4) => Some(b'D'),
        (true, 2, 2) => Some(b'K'),
        _ => None,
    }
}

fn bond_kind(a: &Res, b: &Res, lib: &Library) -> BondKind {
    let (pa, pb) = (bonding_parent(a, lib), bonding_parent(b, lib));
    let cys = |p: Option<u8>| p == Some(b'C');
    let amine = |p: Option<u8>| p == Some(b'K');
    let acid = |p: Option<u8>| matches!(p, Some(b'D' | b'E'));
    if cys(pa) && cys(pb) {
        BondKind::Disulfide
    } else if (amine(pa) && acid(pb)) || (acid(pa) && amine(pb)) {
        BondKind::Lactam
    } else {
        BondKind::Crosslink
    }
}

// ── Files that hold several peptides, and residue notes ───────────────────────

/// One peptide of a `.sfpep` file: its name (when the file gave one), its text and its features
/// (`(first residue, last residue, text)`, numbered from 1, both ends included).
#[derive(Debug, Clone, PartialEq, Eq, Default)]
pub struct PeptideRecord {
    pub name: Option<String>,
    pub text: String,
    pub features: Vec<(usize, usize, String)>,
    /// The record's own look (a TOML patch over the app settings; see `seqforge_session::look`),
    /// kept on a `%look` line. `None` follows the app.
    pub look: Option<String>,
}

/// The `%look` line of a file (empty when there is no look), the look on one line like a note.
pub fn format_look(look: Option<&str>) -> String {
    look.filter(|l| !l.trim().is_empty()).map(|l| format!("%look {}\n", escape_note(l))).unwrap_or_default()
}

/// A note written on one line: a backslash is `\\` and a line break `\n`.
fn escape_note(note: &str) -> String {
    note.replace('\\', "\\\\").replace("\r\n", "\n").replace('\r', "\n").replace('\n', "\\n")
}

fn unescape_note(line: &str) -> String {
    let mut out = String::new();
    let mut chars = line.chars();
    while let Some(c) = chars.next() {
        if c != '\\' {
            out.push(c);
            continue;
        }
        match chars.next() {
            Some('n') => out.push('\n'),
            Some('\\') => out.push('\\'),
            Some(other) => {
                out.push('\\');
                out.push(other);
            }
            None => out.push('\\'),
        }
    }
    out
}

/// The feature lines of a file: `@3 text` for residue 3, `@3-5 text` for residues 3 to 5.
pub fn format_features(features: &[(usize, usize, String)]) -> String {
    features
        .iter()
        .filter(|(_, _, n)| !n.trim().is_empty())
        .map(|(a, b, n)| if a == b { format!("@{a} {}\n", escape_note(n)) } else { format!("@{a}-{b} {}\n", escape_note(n)) })
        .collect()
}

/// A `.sfpep` file holds one peptide as its text. It may hold several, each after a `>name` line
/// like a FASTA record: the text under the header (on one line or several) is that peptide.
/// A line `@3 text` after the text is a feature on residue 3 (`@3-5 text` on residues 3 to 5) (`\n` in it is a line break). Blank
/// lines and lines beginning with `#` are ignored. A file with no `>` line is one record with no
/// name.
pub fn split_records(file_text: &str) -> Vec<PeptideRecord> {
    let mut out: Vec<PeptideRecord> = Vec::new();
    let mut open = false;
    for line in file_text.lines().map(str::trim).filter(|l| !l.is_empty() && !l.starts_with('#')) {
        if let Some(name) = line.strip_prefix('>') {
            out.push(PeptideRecord { name: Some(name.trim().to_string()).filter(|n| !n.is_empty()), ..Default::default() });
            open = true;
        } else if let Some(look) = line.strip_prefix("%look ") {
            if let Some(rec) = out.last_mut() {
                rec.look = Some(unescape_note(look.trim())).filter(|l| !l.trim().is_empty());
            }
        } else if let Some(note) = line.strip_prefix('@') {
            // `@3 text`, `@3-5 text` or `@3: text`; a line that does not start with a number is
            // not a feature.
            let digits = note.chars().take_while(char::is_ascii_digit).count();
            if let (true, Some(rec)) = (digits > 0, out.last_mut()) {
                if let Ok(a) = note[..digits].parse::<usize>() {
                    let mut rest = &note[digits..];
                    let mut b = a;
                    if let Some(after) = rest.strip_prefix('-') {
                        let d2 = after.chars().take_while(char::is_ascii_digit).count();
                        if let (true, Ok(n)) = (d2 > 0, after[..d2].parse::<usize>()) {
                            b = n;
                            rest = &after[d2..];
                        }
                    }
                    let text = rest.trim_start_matches(':').trim();
                    rec.features.push((a.min(b), a.max(b), unescape_note(text)));
                }
            }
        } else {
            if !open {
                out.push(PeptideRecord::default());
                open = true;
            }
            out.last_mut().expect("a record").text.push_str(line);
        }
    }
    out.retain(|r| !r.text.is_empty());
    out
}

/// Several peptides as one file's text: `>name`, the peptide and its notes, each.
pub fn join_records(records: &[PeptideRecord]) -> String {
    records
        .iter()
        .enumerate()
        .map(|(i, r)| {
            format!(
                ">{}\n{}\n{}{}",
                r.name.clone().unwrap_or_else(|| format!("peptide{}", i + 1)),
                r.text,
                format_features(&r.features),
                format_look(r.look.as_deref())
            )
        })
        .collect()
}

/// A name for a file or folder that keeps what the user wrote: only what the file system cannot
/// hold (`< > : " / \ | ? *` and control characters) is replaced, with `_`; brackets, braces,
/// spaces and underscores stay. Trailing dots and spaces go, a Windows device name gets a leading
/// `_`, and an empty result falls back to `fallback`.
pub fn file_name_for(text: &str, fallback: &str) -> String {
    let s: String = text.chars().map(|c| if c.is_control() || r#"<>:"/\|?*"#.contains(c) { '_' } else { c }).collect();
    let mut s: String = s.trim().trim_end_matches(['.', ' ']).chars().take(120).collect();
    s = s.trim_end_matches(['.', ' ']).to_string();
    if s.is_empty() {
        return fallback.to_owned();
    }
    let upper = s.to_ascii_uppercase();
    let base = upper.split('.').next().unwrap_or("");
    let reserved = matches!(base, "CON" | "PRN" | "AUX" | "NUL") || ((base.starts_with("COM") || base.starts_with("LPT")) && base.len() == 4 && base.as_bytes()[3].is_ascii_digit());
    if reserved { format!("_{s}") } else { s }
}

/// What [`unpack_records`] made.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unpacked {
    /// The folder the files went into.
    pub dir: std::path::PathBuf,
    pub written: Vec<std::path::PathBuf>,
    /// Records written that do not read as a peptide yet: `(name, why)`. Their text is kept as
    /// written, so the file can be opened and corrected.
    pub unreadable: Vec<(String, String)>,
}

/// Write each record as its own `.sfpep` file (with its notes) inside a subfolder of `location`:
/// `folder` (else `fallback_folder`); a folder that already exists is added to, and no file in it
/// is overwritten (the new one is numbered). A file is named for its record (made safe, numbered when
/// two share a name). A record that does not read as a peptide (an unknown residue, a typo) is
/// written too, with its text as it was, and listed in `unreadable` so it can be fixed after opening.
pub fn unpack_records(
    records: &[PeptideRecord],
    lib: &Library,
    location: &std::path::Path,
    folder: &str,
    fallback_folder: &str,
) -> Result<Unpacked, String> {
    let base = file_name_for(if folder.trim().is_empty() { fallback_folder } else { folder.trim() }, "peptides");
    // An existing folder is added to; only a plain file in its way gets a numbered folder.
    let dir = std::iter::once(location.join(&base))
        .chain((2..).map(|n| location.join(format!("{base}_{n}"))))
        .find(|p| !p.exists() || p.is_dir())
        .expect("a free folder");
    std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let mut out = Unpacked { dir: dir.clone(), written: Vec::new(), unreadable: Vec::new() };
    for (i, r) in records.iter().enumerate() {
        let shown = r.name.clone().unwrap_or_else(|| format!("peptide{}", i + 1));
        if let Err(e) = Peptide::parse(&r.text, lib) {
            out.unreadable.push((shown.clone(), e));
        }
        let stem = file_name_for(&shown, &format!("peptide{}", i + 1));
        let path = std::iter::once(dir.join(format!("{stem}.sfpep")))
            .chain((2..).map(|n| dir.join(format!("{stem}_{n}.sfpep"))))
            .find(|p| !p.exists())
            .expect("a free name");
        std::fs::write(&path, format!("{}\n{}{}", r.text, format_features(&r.features), format_look(r.look.as_deref()))).map_err(|e| format!("{}: {e}", path.display()))?;
        out.written.push(path);
    }
    Ok(out)
}

impl Peptide {
    /// The features as file lines: `(first, last, text)` in residue numbers from 1, in chain order.
    /// A feature whose residues are not all in a row (after edits) is several lines.
    pub fn feature_lines(&self) -> Vec<(usize, usize, String)> {
        let mut out: Vec<(usize, usize, String)> = Vec::new();
        for f in self.features() {
            for (a, b) in &f.spans {
                out.push((a + 1, b + 1, f.text.clone()));
            }
        }
        out.sort_by_key(|(a, b, _)| (*a, *b));
        out
    }

    /// Put features on their residues (a range is clipped to the chain; one wholly outside, or
    /// without text, is dropped).
    pub fn set_feature_lines(&mut self, lines: &[(usize, usize, String)]) {
        let n = self.residues.len();
        for (a, b, text) in lines {
            if *a == 0 || *a > n || text.trim().is_empty() {
                continue;
            }
            let idx: Vec<usize> = (a - 1..(*b).min(n)).collect();
            self.add_feature(&idx, text);
        }
    }

    /// The features in chain order: each with its text and the runs of residues (0-based, both
    /// ends included) that carry it.
    pub fn features(&self) -> Vec<Feature> {
        let mut out: Vec<Feature> = Vec::new();
        for (id, text) in &self.features {
            let mut spans: Vec<(usize, usize)> = Vec::new();
            for (i, r) in self.residues.iter().enumerate() {
                if r.feats.contains(id) {
                    match spans.last_mut() {
                        Some(last) if last.1 + 1 == i => last.1 = i,
                        _ => spans.push((i, i)),
                    }
                }
            }
            if !spans.is_empty() {
                out.push(Feature { id: *id, text: text.clone(), spans });
            }
        }
        out.sort_by_key(|f| (f.spans[0], f.id));
        out
    }

    /// The residues (0-based) of feature `id`.
    pub fn feature_residues(&self, id: u32) -> Vec<usize> {
        self.residues.iter().enumerate().filter(|(_, r)| r.feats.contains(&id)).map(|(i, _)| i).collect()
    }

    /// A new feature with `text` on the residues `idx` (0-based; those past the chain are ignored);
    /// its id. With no residue it adds nothing and returns 0.
    pub fn add_feature(&mut self, idx: &[usize], text: &str) -> u32 {
        let idx: Vec<usize> = idx.iter().copied().filter(|i| *i < self.residues.len()).collect();
        if idx.is_empty() {
            return 0;
        }
        let id = self.features.keys().next_back().map_or(1, |m| m + 1);
        self.features.insert(id, text.to_string());
        for i in idx {
            if !self.residues[i].feats.contains(&id) {
                self.residues[i].feats.push(id);
            }
        }
        id
    }

    /// Change the text of feature `id`.
    pub fn set_feature_text(&mut self, id: u32, text: &str) {
        if let Some(t) = self.features.get_mut(&id) {
            *t = text.to_string();
        }
    }

    /// Take feature `id` off every residue.
    pub fn remove_feature(&mut self, id: u32) {
        self.features.remove(&id);
        for r in &mut self.residues {
            r.feats.retain(|f| *f != id);
        }
    }

    /// Drop the features no residue carries any more (after residues were deleted).
    pub fn prune_features(&mut self) {
        let live: std::collections::BTreeSet<u32> = self.residues.iter().flat_map(|r| r.feats.iter().copied()).collect();
        self.features.retain(|id, _| live.contains(id));
    }

    /// Give this peptide the features of `old` that still belong: the residues that are the same
    /// at the start and the end of the chain keep theirs (a residue added or removed in the middle
    /// shifts the later ones), and when only residues in the middle changed, theirs stay on their
    /// places. Used when the peptide is read again from edited text, which carries no features.
    pub fn carry_features_from(&mut self, old: &Peptide) {
        let same = |a: &Res, b: &Res| a.code == b.code && a.d == b.d && a.mods == b.mods && a.branch == b.branch;
        let (n, m) = (old.residues.len(), self.residues.len());
        let mut head = 0;
        while head < n.min(m) && same(&old.residues[head], &self.residues[head]) {
            head += 1;
        }
        let mut tail = 0;
        while tail < (n - head).min(m - head) && same(&old.residues[n - 1 - tail], &self.residues[m - 1 - tail]) {
            tail += 1;
        }
        for i in 0..head {
            self.residues[i].feats = old.residues[i].feats.clone();
        }
        for t in 0..tail {
            self.residues[m - 1 - t].feats = old.residues[n - 1 - t].feats.clone();
        }
        // One residue changed in place: its features stay.
        if n == m && head + tail + 1 == n {
            self.residues[head].feats = old.residues[head].feats.clone();
        }
        self.features = old.features.clone();
        self.prune_features();
    }
}

/// A comment on a range of residues of a peptide.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Feature {
    pub id: u32,
    pub text: String,
    /// The runs of residues (0-based, both ends included) that carry it, in chain order.
    pub spans: Vec<(usize, usize)>,
}

/// What the properties of a peptide come to.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Props {
    pub length: usize,
    pub mono: f64,
    pub avg: f64,
    pub charge: f64,
    pub pi: Option<f64>,
    /// Mean Kyte–Doolittle hydropathy of the residues that have one.
    pub gravy: Option<f64>,
    /// Extinction coefficient at 280 nm in M⁻¹ cm⁻¹ (Trp, Tyr, disulfides).
    pub ext280: f64,
    pub n_trp: usize,
    pub n_tyr: usize,
    pub n_cys: usize,
    pub n_ss: usize,
    /// X residues, which have no mass and so are left out of it.
    pub unknown: usize,
    pub cyclic: bool,
    /// The atoms of the whole peptide, `C187H291N45O59`; `None` when a table entry has no formula.
    pub formula: Option<String>,
    /// The table entries that have none.
    pub formula_missing: Vec<String>,
}

/// Split at `-` outside `()`, `[]` and `{}`.
fn split_top(text: &str) -> Result<Vec<String>, String> {
    let (mut out, mut cur, mut depth) = (Vec::new(), String::new(), 0i32);
    for c in text.chars() {
        match c {
            '(' | '[' | '{' => depth += 1,
            ')' | ']' | '}' => {
                depth -= 1;
                if depth < 0 {
                    return Err(format!("a closing {c} has no opening one"));
                }
            }
            '-' if depth == 0 => {
                out.push(std::mem::take(&mut cur));
                continue;
            }
            _ => {}
        }
        cur.push(c);
    }
    if depth != 0 {
        return Err("a bracket is not closed".into());
    }
    out.push(cur);
    if out.iter().any(String::is_empty) {
        return Err("two - in a row, or one at an end".into());
    }
    Ok(out)
}

/// One residue off the front of `item`, and what is left of it.
fn parse_residue<'a>(item: &'a str, lib: &Library) -> Result<(Res, &'a str), String> {
    let first = item.chars().next().ok_or("empty")?;
    let (mut res, mut rest) = if first == '(' {
        let end = item.find(')').ok_or("a ( is not closed")?;
        let name = &item[1..end];
        let def = lib.residue(name).ok_or_else(|| format!("({name}) is not in the residue table"))?;
        (Res::custom(&def.name), &item[end + 1..])
    } else if first.is_ascii_alphabetic() {
        let up = first.to_ascii_uppercase();
        if up != 'X' && std(up as u8).is_none() {
            return Err(format!("{first} is not an amino acid (non-natural residues go in parentheses)"));
        }
        (Res::std(first), &item[first.len_utf8()..])
    } else {
        return Err(format!("unexpected {first:?}"));
    };
    while !rest.is_empty() && !rest.starts_with(|c: char| c.is_ascii_alphabetic() || c == '(') {
        let (open, close) = match rest.as_bytes()[0] {
            b'[' => ('[', ']'),
            b'{' => ('{', '}'),
            b'^' => {
                let digits: String = rest[1..].chars().take_while(char::is_ascii_digit).collect();
                let n: u32 = digits.parse().map_err(|_| "^ needs a ring number".to_string())?;
                res.rings.push(n);
                rest = &rest[1 + digits.len()..];
                continue;
            }
            _ => return Err(format!("unexpected {:?}", rest.chars().next().unwrap_or(' '))),
        };
        let end = rest.find(close).ok_or_else(|| format!("a {open} is not closed"))?;
        let inner = &rest[1..end];
        if open == '[' {
            for m in inner.split(',').map(str::trim).filter(|m| !m.is_empty()) {
                let g = lib.group(m, |k| k == GroupKind::Mod).ok_or_else(|| format!("[{m}] is not a modification in the group table"))?;
                res.mods.push(g.name.clone());
            }
        } else {
            for c in inner.split('-') {
                if let Some(g) = lib.group(c, GroupKind::in_branch) {
                    res.branch.push(g.name.clone());
                } else if c.len() == 1 && std(c.as_bytes()[0]).is_some() {
                    res.branch.push(c.to_string());
                } else {
                    return Err(format!("{{{c}}} is not a linker, fatty acid, label or cap in the group table"));
                }
            }
        }
        rest = &rest[end + 1..];
    }
    if res.d && matches!(res.code, Code::Std(b'G')) {
        res.d = false;
    }
    Ok((res, rest))
}

/// The three-letter name of a residue, for a tooltip.
pub fn residue_title(r: &Res) -> String {
    match &r.code {
        Code::Std(b'X') => "X (unknown residue)".into(),
        Code::Std(c) => {
            let s = std(*c).expect("standard");
            format!("{}{} ({})", if r.d { "D-" } else { "" }, s.three, s.name)
        }
        Code::Custom(n) => n.clone(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn genscript_text_drops_the_ends_and_braces_the_special_residues() {
        let lib = Library::builtin();
        let p = Peptide::parse("NH2-H(Aib)EGTFTSDYSSYLEEQAAKEFIAWLVKGGGGGGGSGGGGSGGGGSK{PEG4-BrAc}-NH2", &lib).unwrap();
        assert_eq!(p.to_genscript(&lib), "H{Aib}EGTFTSDYSSYLEEQAAKEFIAWLVKGGGGGGGSGGGGSGGGGS{Lys(Br-AC)}");
        let q = Peptide::parse("AK{AEEA-gGlu}A", &lib).unwrap();
        assert_eq!(q.to_genscript(&lib), "A{Lys(PEG2-gamma-glu)}A");
    }

    const EXAMPLE: &str = "NH2-A(Aib)YMWTSSSGK{PEG4-BrAc}GGGGS(aMeLeu)-COOH";

    #[test]
    fn the_example_reads_and_writes_back() {
        let lib = Library::builtin();
        let p = Peptide::parse(EXAMPLE, &lib).unwrap();
        assert_eq!(p.residues.len(), 17);
        assert_eq!(p.residues[1].code, Code::Custom("Aib".into()));
        assert_eq!(p.residues[10].branch, vec!["PEG4", "BrAc"]);
        assert_eq!(p.to_text(), EXAMPLE);
        // Hyphens between residues read the same.
        let spaced = "NH2-A-(Aib)-Y-M-W-T-S-S-S-G-K{PEG4-BrAc}-G-G-G-G-S-(aMeLeu)-COOH";
        assert_eq!(Peptide::parse(spaced, &lib).unwrap(), p);
        assert_eq!(Peptide::default().to_text(), "NH2-COOH");
    }

    #[test]
    fn the_ends_default_and_can_be_named() {
        let lib = Library::builtin();
        let p = Peptide::parse("GAK", &lib).unwrap();
        assert_eq!((p.n_term.as_str(), p.c_term.as_str()), ("NH2", "COOH"));
        let q = Peptide::parse("Ac-GAK-NH2", &lib).unwrap();
        assert_eq!((q.n_term.as_str(), q.c_term.as_str()), ("Ac", "NH2"));
        assert!(Peptide::parse("cyc-GAK-COOH", &lib).is_err(), "half a ring");
        assert!(Peptide::parse("cyc-GAK-cyc", &lib).is_ok());
    }

    #[test]
    fn a_dipeptide_weighs_what_it_should() {
        let lib = Library::builtin();
        // Gly-Gly: 132.0535 monoisotopic, 132.1177 average.
        let p = Peptide::parse("GG", &lib).unwrap().properties(&lib, 7.4);
        assert!((p.mono - 132.05349).abs() < 1e-3, "{}", p.mono);
        assert!((p.avg - 132.1177).abs() < 1e-2, "{}", p.avg);
    }

    #[test]
    fn rings_become_bonds_and_take_their_mass_off() {
        let lib = Library::builtin();
        let lin = Peptide::parse("CAC", &lib).unwrap().properties(&lib, 7.4);
        let ss = Peptide::parse("C^1-A-C^1", &lib).unwrap();
        assert_eq!(ss.bonds(&lib)[0].kind, BondKind::Disulfide);
        let ss = ss.properties(&lib, 7.4);
        assert!((lin.mono - ss.mono - 2.01565).abs() < 1e-4);
        assert_eq!(ss.n_ss, 1);
        assert!((ss.ext280 - 125.0).abs() < 1e-9);
        let lactam = Peptide::parse("K^1AE^1", &lib).unwrap();
        assert_eq!(lactam.bonds(&lib)[0].kind, BondKind::Lactam);
        assert!(Peptide::parse("C^1AC", &lib).is_err(), "a ring needs two ends");
    }

    /// A residue with no parent (aminoadipic acid) still makes a lactam with a lysine, by its formula.
    #[test]
    fn an_acid_without_a_parent_still_makes_a_lactam() {
        let mut lib = Library::builtin();
        lib.residues.push(ResidueDef { name: "Aad".into(), parent: String::new(), mono: 0.0, avg: 0.0, formula: "C6H11NO4".into(), note: String::new(), genscript: String::new() });
        let open = Peptide::parse("NH2-K(Aad)G-COOH", &lib).unwrap().properties(&lib, 7.4);
        let ring = Peptide::parse("NH2-K^1(Aad)^1G-COOH", &lib).unwrap();
        assert_eq!(ring.bonds(&lib)[0].kind, BondKind::Lactam);
        let ring = ring.properties(&lib, 7.4);
        assert!((open.mono - ring.mono - WATER.0).abs() < 1e-4, "{} {}", open.mono, ring.mono);
    }

    #[test]
    fn a_branch_adds_its_pieces_and_removes_the_lysine_charge() {
        let lib = Library::builtin();
        let plain = Peptide::parse("AKA", &lib).unwrap();
        let acyl = Peptide::parse("AK{PEG4-BrAc}A", &lib).unwrap();
        let (a, b) = (plain.properties(&lib, 7.4), acyl.properties(&lib, 7.4));
        assert!((b.mono - a.mono - (247.141974 + 119.92108)).abs() < 1e-3, "{}", b.mono - a.mono);
        assert!(b.charge < a.charge - 0.9, "the acylated amine is no longer a base");
    }

    #[test]
    fn extinction_counts_tryptophan_and_tyrosine() {
        let lib = Library::builtin();
        let p = Peptide::parse("AWYW", &lib).unwrap().properties(&lib, 7.4);
        assert!((p.ext280 - (2.0 * 5500.0 + 1490.0)).abs() < 1e-9);
    }

    #[test]
    fn mistakes_name_the_residue() {
        let lib = Library::builtin();
        assert!(Peptide::parse("NH2-A\u{200b}G-COOH", &lib).is_ok(), "a pasted zero-width space is ignored");
        assert!(Peptide::parse("AGB", &lib).unwrap_err().contains("residue 3"));
        assert!(Peptide::parse("A(Nope)", &lib).unwrap_err().contains("Nope"));
        assert!(Peptide::parse("AK[Nope]", &lib).unwrap_err().contains("Nope"));
        assert!(Peptide::parse("AK{Nope}", &lib).unwrap_err().contains("Nope"));
        assert!(Peptide::parse("A(Aib", &lib).is_err());
    }

    #[test]
    fn d_amino_acids_are_lower_case_and_the_tables_round_trip() {
        let lib = Library::builtin();
        let p = Peptide::parse("aGk", &lib).unwrap();
        assert!(p.residues[0].d && !p.residues[1].d && p.residues[2].d);
        assert_eq!(p.to_text(), "NH2-aGk-COOH");
        let (back, warnings) = Library::from_csv(&lib.residues_csv(), &lib.groups_csv());
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(back, lib);
    }

    #[test]
    fn the_shipped_tables_have_no_bad_rows() {
        let (lib, warnings) = Library::from_csv(RESIDUES_CSV, GROUPS_CSV);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert!(lib.residues.len() >= 15 && lib.groups.len() >= 30);
    }

    /// Monoisotopic mass of a formula, for checking the tables.
    fn atoms_mass(atoms: &Atoms) -> f64 {
        atoms
            .iter()
            .map(|(e, n)| {
                let m = match e.as_str() {
                    "H" => 1.00782503,
                    "C" => 12.0,
                    "N" => 14.0030740,
                    "O" => 15.9949146,
                    "S" => 31.9720707,
                    "P" => 30.9737620,
                    "F" => 18.9984032,
                    "Br" => 78.9183376,
                    "Cl" => 34.9688527,
                    "I" => 126.904473,
                    "Se" => 79.9165213,
                    other => panic!("no mass for {other}"),
                };
                m * *n as f64
            })
            .sum()
    }

    #[test]
    fn formulas_read_with_signs_and_print_in_hill_order() {
        assert_eq!(format_formula(&parse_formula("H2OC").unwrap()), "CH2O");
        assert_eq!(format_formula(&parse_formula("C2HBrO").unwrap()), "C2HBrO");
        assert_eq!(parse_formula("-NH3").unwrap().get("H"), Some(&-3));
        let amide = parse_formula("NH-O").unwrap();
        assert_eq!((amide.get("N"), amide.get("H"), amide.get("O")), (Some(&1), Some(&1), Some(&-1)));
        assert!(parse_formula("0").unwrap().is_empty());
        assert!(parse_formula("C2(H)").is_err());
    }

    /// The monoisotopic masses the tables carried before they were worked out from formulas.
    const OLD_MONO: &[(&str, f64)] = &[
        ("res:Aib", 85.052764),
        ("res:aMeLeu", 127.099714),
        ("res:aMePhe", 161.084064),
        ("res:Nle", 113.084064),
        ("res:Nva", 99.068414),
        ("res:Abu", 85.052764),
        ("res:Tle", 113.084064),
        ("res:Cha", 153.115364),
        ("res:Nal", 197.084064),
        ("res:Phg", 133.052764),
        ("res:pFPhe", 165.058992),
        ("res:Orn", 114.079313),
        ("res:Dab", 100.063663),
        ("res:Dap", 86.048013),
        ("res:Cit", 157.085127),
        ("res:Hyp", 113.047679),
        ("res:Sar", 71.037114),
        ("res:NMeAla", 85.052764),
        ("res:Pen", 131.040485),
        ("res:Hcy", 117.024835),
        ("group:nterm:NH2", 0.0),
        ("group:nterm:Ac", 42.010565),
        ("group:nterm:For", 27.994915),
        ("group:nterm:Pyr", -17.026549),
        ("group:nterm:Succ", 100.016044),
        ("group:nterm:Myr", 210.198366),
        ("group:nterm:Pal", 238.229666),
        ("group:nterm:Biotin", 226.077598),
        ("group:nterm:Fmoc", 222.06808),
        ("group:cterm:COOH", 0.0),
        ("group:cterm:NH2", -0.984016),
        ("group:cterm:OMe", 14.01565),
        ("group:cterm:OEt", 28.0313),
        ("group:cterm:NHMe", 13.031634),
        ("group:mod:Ac", 42.010565),
        ("group:mod:Me", 14.01565),
        ("group:mod:Me2", 28.0313),
        ("group:mod:Me3", 42.04695),
        ("group:mod:Phos", 79.966331),
        ("group:mod:Ox", 15.994915),
        ("group:mod:Nitro", 44.985078),
        ("group:mod:Formyl", 27.994915),
        ("group:mod:Amid", -0.984016),
        ("group:mod:BrAc", 119.92108),
        ("group:linker:PEG2", 159.089543),
        ("group:linker:PEG3", 203.115759),
        ("group:linker:PEG4", 247.141974),
        ("group:linker:PEG6", 335.194404),
        ("group:linker:PEG8", 423.246834),
        ("group:linker:PEG12", 599.351694),
        ("group:linker:AEEA", 145.073893),
        ("group:linker:gGlu", 129.042593),
        ("group:linker:bAla", 71.037114),
        ("group:linker:Ahx", 113.084064),
        ("group:lipid:Lauroyl", 182.167065),
        ("group:lipid:Myristoyl", 210.198366),
        ("group:lipid:Palmitoyl", 238.229666),
        ("group:lipid:Stearoyl", 266.260966),
        ("group:lipid:C16diacid", 268.203),
        ("group:lipid:C18diacid", 296.235145),
        ("group:lipid:C20diacid", 324.2664),
        ("group:label:Biotin", 226.077598),
        ("group:label:DOTA", 386.1802),
        ("group:cap:BrAc", 119.92108),
        ("group:cap:Ac", 42.010565),
    ];

    #[test]
    fn every_shipped_mass_is_worked_out_from_its_formula_and_matches_what_it_was() {
        let lib = Library::builtin();
        let known: std::collections::HashMap<&str, f64> = OLD_MONO.iter().copied().collect();
        // Every entry that was shipped when the masses were recorded is still there, unchanged;
        // entries added since are checked against their own formula only.
        for k in known.keys() {
            let found = match k.split_once(':') {
                Some(("res", n)) => lib.residue(n).is_some(),
                Some(("group", rest)) => rest.split_once(':').is_some_and(|(kind, n)| lib.groups.iter().any(|g| g.name == n && g.kind.word() == kind)),
                _ => true,
            };
            assert!(found, "{k} is gone from the shipped table");
        }
        for r in &lib.residues {
            if r.name == "NMeLys" {
                continue;
            }
            if let Some(was) = known.get(format!("res:{}", r.name).as_str()) {
                assert!((r.mono - was).abs() < 0.002, "{}: {} against {was}", r.name, r.mono);
            }
            let atoms = parse_formula(&r.net_formula()).unwrap();
            assert!((atoms_mass(&atoms) - r.mono).abs() < 1e-6, "{}", r.name);
        }
        for g in &lib.groups {
            if let Some(was) = known.get(format!("group:{}:{}", g.kind.word(), g.name).as_str()) {
                assert!((g.mono - was).abs() < 0.002, "{} ({}): {} against {was}", g.name, g.kind.word(), g.mono);
            }
            if !g.formula.is_empty() {
                assert!(parse_formula(&g.net_formula()).is_ok(), "{}", g.name);
            }
        }
        for s in &STD {
            let m = atoms_mass(&parse_formula(std_formula(s.code)).unwrap());
            assert!((m - s.mono).abs() < 0.002, "{}: {m} against {}", s.three, s.mono);
        }
    }

    #[test]
    fn semaglutide_has_its_published_formula() {
        let lib = Library::builtin();
        let p = Peptide::parse("H(Aib)EGTFTSDVSSYLEGQAAK{AEEA-AEEA-gGlu-C18diacid}EFIAWLVRGRG", &lib).unwrap();
        let props = p.properties(&lib, 7.4);
        assert_eq!(props.formula.as_deref(), Some("C187H291N45O59"));
        assert!((props.avg - 4113.58).abs() < 0.01, "{}", props.avg);
        assert!(props.formula_missing.is_empty());
    }

    #[test]
    fn rings_and_ends_move_atoms_like_they_move_mass() {
        let lib = Library::builtin();
        let f = |t: &str| Peptide::parse(t, &lib).unwrap().properties(&lib, 7.4).formula.unwrap();
        assert_eq!(f("GG"), "C4H8N2O3");
        assert_eq!(f("GG-NH2"), "C4H9N3O2");
        assert_eq!(f("C^1AC^1"), "C9H15N3O4S2");
        assert_eq!(f("cyc-GG-cyc"), "C4H6N2O2");
        assert_eq!(f("K^1AE^1"), f("KAE").replace("C14H26N4O6", "C14H24N4O5"));
    }

    #[test]
    fn a_row_is_a_formula_and_its_masses_are_worked_out_less_the_water() {
        // N-methyllysine, written as the free amino acid.
        let csv = "name,parent,formula,note\nNMeLys,K,C7H16N2O2,N-methyllysine\nAib,A,C4H9NO2,\n";
        let (lib, w) = Library::from_csv(csv, &Library::builtin().groups_csv());
        assert!(w.is_empty(), "{w:?}");
        let k = lib.residue("NMeLys").unwrap();
        assert!((k.mono - 142.110613).abs() < 1e-4, "{}", k.mono);
        assert!((k.avg - 142.1989).abs() < 1e-3, "{}", k.avg);
        assert_eq!(k.net_formula(), "C7H16N2O2-H2O");
        // As a residue in a peptide it counts C7H14N2O.
        let p = Peptide::parse("A(NMeLys)G", &lib).unwrap().properties(&lib, 7.4);
        assert_eq!(p.formula.as_deref(), Some("C12H24N4O4"));
        // A group that takes atoms away, and a branch piece that is a free acid.
        let (m, a) = formula_mass("-NH3").unwrap();
        assert!((m + 17.026549).abs() < 1e-4 && (a + 17.0305).abs() < 1e-3);
        assert!(formula_mass("C2Xx").unwrap_err().contains("Xx"));
        let g = lib.group("C18diacid", |k| k == GroupKind::Lipid).unwrap();
        assert_eq!(g.formula, "C18H34O4");
        assert!((g.mono - 296.235145).abs() < 2e-3);
        // A row with no formula, or one that cannot be weighed, is refused.
        for bad in ["Bad,K,,\n", "Bad,K,C2Xx,\n"] {
            let (lib, w) = Library::from_csv(&format!("name,parent,formula,note\n{bad}"), &Library::builtin().groups_csv());
            assert!(lib.residue("Bad").is_none() && !w.is_empty(), "{bad}: {w:?}");
        }
    }

    #[test]
    fn a_table_entry_with_no_formula_leaves_the_total_out_and_is_named() {
        // Possible only from a table being edited: a file refuses such a row.
        let mut lib = Library::builtin();
        lib.residues.push(ResidueDef { name: "Zed".into(), parent: "A".into(), mono: 100.0, avg: 100.0, formula: String::new(), note: String::new(), genscript: String::new() });
        let p = Peptide::parse("A(Zed)G", &lib).unwrap().properties(&lib, 7.4);
        assert_eq!(p.formula, None);
        assert_eq!(p.formula_missing, vec!["Zed".to_string()]);
    }

    #[test]
    fn an_old_table_with_mass_columns_is_converted_and_a_massless_row_refused() {
        // The old tables gave the atoms a residue or a branch piece adds, and the masses beside them.
        let residues = "name,parent,mono,avg,formula,note\nAib,A,85.052764,85.1049,C4H7NO,mine\nOnlyMass,K,100,100,,\n";
        let groups = "name,kind,mono,avg,formula,note\nPEG4,linker,247.14,247.29,C11H21NO5,\nAc,mod,42.01,42.04,C2H2O,\nNH2,nterm,0,0,0,\nCOOH,cterm,0,0,0,\n";
        let (lib, w) = Library::from_csv(residues, groups);
        assert_eq!(w.len(), 1, "{w:?}");
        assert!(w[0].contains("OnlyMass"), "{w:?}");
        assert_eq!(lib.residue("Aib").unwrap().formula, "C4H9NO2", "the water is back: it is the free amino acid");
        assert!((lib.residue("Aib").unwrap().mono - 85.052764).abs() < 1e-3);
        assert_eq!(lib.group("PEG4", GroupKind::in_branch).unwrap().formula, "C11H23NO6");
        assert_eq!(lib.group("Ac", |k| k == GroupKind::Mod).unwrap().formula, "C2H2O", "a modification is written as it was");
        assert!(lib.residues_csv().starts_with("name,parent,formula,note,genscript\n"), "it is written in the new form");
    }

    /// The library files are plain tables: a row taken out stays out, an own row stays in, and the
    /// files read back as the library they hold.
    #[test]
    fn a_library_file_is_whatever_it_holds() {
        let shipped = Library::builtin();
        let res = shipped.residues_csv().lines().filter(|l| !l.starts_with("Aib,")).collect::<Vec<_>>().join("
") + "
Zed,K,C6H14N2O2,mine,
";
        let (lib, warnings) = Library::from_csv(&res, &shipped.groups_csv());
        assert!(warnings.is_empty(), "{warnings:?}");
        assert!(lib.residue("Aib").is_none() && lib.residue("Zed").is_some());
        assert_eq!(lib.residues.len(), shipped.residues.len());
        assert_eq!(lib.groups.len(), shipped.groups.len());
        assert!(!shipped.residues_csv().lines().next().unwrap().contains("system"));
        assert!(!shipped.groups_csv().lines().next().unwrap().contains("system"));
    }

    #[test]
    fn a_peptide_files_look_is_kept_on_one_line() {
        let look = "[view.peptide]\nfont_size = 20.0\n";
        let text = format!(">a\nNH2-GAK-COOH\n{}>b\nNH2-GG-COOH\n", format_look(Some(look)));
        let recs = split_records(&text);
        assert_eq!(recs[0].look.as_deref(), Some(look));
        assert_eq!(recs[1].look, None);
        assert_eq!(split_records(&join_records(&recs)), recs);
        assert_eq!(format_look(None), "");
    }

    #[test]
    fn a_file_can_hold_several_peptides_and_unpack_into_a_folder() {
        let lib = Library::builtin();
        let one = split_records("NH2-GAK-COOH\n");
        assert_eq!(one.len(), 1);
        assert_eq!((one[0].name.clone(), one[0].text.as_str()), (None, "NH2-GAK-COOH"));
        let text = "# two\n>first\nNH2-GAK-\nCOOH\n@2 the A\n\n>sec ond!\nAc-(Aib)K{PEG4}-NH2\n>bad\nNH2-GBZ-COOH\n>empty\n";
        let records = split_records(text);
        assert_eq!(records.len(), 3, "{records:?}");
        assert_eq!(records[0].name.as_deref(), Some("first"));
        assert_eq!(records[0].text, "NH2-GAK-COOH");
        assert_eq!(records[0].features, vec![(2, 2, "the A".to_string())]);

        let dir = std::env::temp_dir().join(format!("sf_pep_unpack_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let u = unpack_records(&records, &lib, &dir, "", "multi").unwrap();
        assert_eq!(u.dir, dir.join("multi"));
        assert_eq!(u.written.len(), 3);
        assert_eq!(u.unreadable.len(), 1);
        assert_eq!(u.unreadable[0].0, "bad");
        assert_eq!(std::fs::read_to_string(dir.join("multi").join("bad.sfpep")).unwrap().trim(), "NH2-GBZ-COOH");
        assert!(dir.join("multi").join("first.sfpep").exists());
        assert!(dir.join("multi").join("sec ond!.sfpep").exists());
        assert_eq!(file_name_for("my_pep [1] {x}.v2", "p"), "my_pep [1] {x}.v2");
        assert_eq!(file_name_for("a/b:c", "p"), "a_b_c");
        assert_eq!(file_name_for("NUL", "p"), "_NUL");
        let back = split_records(&std::fs::read_to_string(dir.join("multi").join("first.sfpep")).unwrap());
        assert_eq!(back, vec![PeptideRecord { name: None, text: "NH2-GAK-COOH".into(), features: vec![(2, 2, "the A".into())], look: None }]);
        // Again: the same folder gets the new files, the old ones stay.
        let again = unpack_records(&records, &lib, &dir, "", "multi").unwrap();
        assert_eq!(again.dir, dir.join("multi"));
        assert_eq!(again.written.len(), 3);
        assert!(again.written.iter().all(|p| !u.written.contains(p)));
        assert_eq!(std::fs::read_dir(dir.join("multi")).unwrap().count(), 6);
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn features_ride_with_their_residues_and_survive_the_file_and_edited_text() {
        let lib = Library::builtin();
        let mut p = Peptide::parse("NH2-GAKTC-COOH", &lib).unwrap();
        p.set_feature_lines(&[(2, 2, "first\nsecond \\ slash".into()), (3, 5, "a range".into()), (9, 9, "off the end".into())]);
        assert_eq!(p.features().len(), 2, "a number past the end is dropped");
        assert_eq!(p.feature_lines(), vec![(2, 2, "first\nsecond \\ slash".to_string()), (3, 5, "a range".to_string())]);
        // File round trip, with two peptides; a range is one `@a-b` line.
        let rec = |name: &str, p: &Peptide| PeptideRecord { name: Some(name.into()), text: p.to_text(), features: p.feature_lines(), look: None };
        let file = join_records(&[rec("a", &p), rec("b", &Peptide::parse("AC", &lib).unwrap())]);
        assert!(file.contains("@3-5 a range"), "{file}");
        let back = split_records(&file);
        assert_eq!(back.len(), 2);
        assert_eq!(back[0].features, vec![(2, 2, "first\nsecond \\ slash".to_string()), (3, 5, "a range".to_string())]);
        assert!(back[1].features.is_empty());
        // The features move with the residues: delete the A (a feature on it goes), the range is 2-4.
        p.remove(1);
        p.prune_features();
        assert_eq!(p.feature_lines(), vec![(2, 4, "a range".to_string())]);
        // Deleting a residue inside a range shrinks it, and the rest still reads as one feature.
        let mut shrunk = p.clone();
        shrunk.remove(2);
        assert_eq!(shrunk.feature_lines(), vec![(2, 3, "a range".to_string())]);
        // Edited text carries none; the old ones are put back where the residues still match.
        let mut q = Peptide::parse("NH2-GKTC-COOH", &lib).unwrap();
        let mut before = Peptide { residues: { let mut r = p.residues.clone(); r.insert(0, Res::std('G')); r }, ..p.clone() };
        before.add_feature(&[0], "gly");
        q.carry_features_from(&before);
        assert_eq!(q.feature_lines(), vec![(1, 1, "gly".to_string()), (2, 4, "a range".to_string())]);
        // A residue added at the front shifts the rest.
        let mut r = Peptide::parse("NH2-MGKTC-COOH", &lib).unwrap();
        r.carry_features_from(&q);
        assert_eq!(r.feature_lines(), vec![(2, 2, "gly".to_string()), (3, 5, "a range".to_string())]);
        // Features are not part of the text.
        assert_eq!(r.to_text(), "NH2-MGKTC-COOH");
        // One feature can be changed or removed as a whole.
        let id = r.features()[1].id;
        r.set_feature_text(id, "renamed");
        assert_eq!(r.feature_lines()[1].2, "renamed");
        r.remove_feature(id);
        assert_eq!(r.features().len(), 1);
    }

    #[test]
    fn linking_and_removing_keep_the_rings_paired() {
        let lib = Library::builtin();
        let mut p = Peptide::parse("CAAC", &lib).unwrap();
        p.link(0, 3);
        assert_eq!(p.to_text(), "NH2-C^1AAC^1-COOH");
        p.remove(0);
        assert_eq!(p.to_text(), "NH2-AAC-COOH", "the bond went with its residue");
    }
}
