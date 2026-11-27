//! `mutations`: what differs in an antibody from the standard sequences. The numbering is
//! `crate::numbering::compute` (the same one `number` runs): its constant-region stretches
//! carry, for every residue that differs from the wild-type constant region of the same
//! isotype (IgG4 is compared with IgG4, mouse IgG2a with mouse IgG2a), the residue it
//! replaces. This module names those (`L234A`), says what each is for and which named
//! engineering set it belongs to (from the Fc mutation tables, `seqforge_bio::FcMutationTable`),
//! reads the species, isotype and closest germlines off the stretches, and — on request —
//! lists each variable-domain residue that differs from its closest germline. The Mutations
//! tab calls the same code, so the picture and the verb cannot differ.
//!
//! The tables are `fc_mutations.csv`, `fc_mutation_patterns.csv` and
//! `fc_mutation_categories.csv`; a copy of any of them in the config directory replaces the
//! shipped one ([`load_table`]).

use std::collections::HashMap;
use std::path::Path;

use seqforge_bio::{FcMutationTable, Germlines, NumberingScheme};
use seqforge_core::{
    DispatchError, EngineeringSetInfo, MutationInfo, MutationSummary, NumberedResidueInfo,
    NumberingStretchInfo, ViewId, ViewerResponse,
};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The three table files, in the order [`FcMutationTable::with_overrides`] takes them.
const TABLE_FILES: [&str; 3] = ["fc_mutations.csv", "fc_mutation_patterns.csv", "fc_mutation_categories.csv"];

/// The shipped tables as CSV text, in [`TABLE_FILES`] order.
fn shipped_texts() -> [String; 3] {
    let t = FcMutationTable::builtin();
    [t.mutations_csv(), t.patterns_csv(), t.categories_csv()]
}

/// Put table `index`'s file back to the shipped table (rewritten from code).
pub(crate) fn restore_table(ws: &Workspace, index: usize) -> Result<std::path::PathBuf, DispatchError> {
    let path = table_path(ws, index).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    crate::tables::restore(&path, &shipped_texts()[index])?;
    Ok(path)
}

/// The path of table `index` (in [`TABLE_FILES`] order) in the data directory.
pub fn table_path(ws: &Workspace, index: usize) -> Option<std::path::PathBuf> {
    ws.data_dir().map(|d| d.join(TABLE_FILES[index]))
}

/// The text of table `index`'s file (written from the shipped table first when there is none).
pub(crate) fn starter_csv(ws: &Workspace, index: usize, t: &FcMutationTable) -> Result<String, DispatchError> {
    let _ = t;
    match table_path(ws, index) {
        Some(p) => crate::tables::sync(&p, &shipped_texts()[index]),
        None => Ok(shipped_texts()[index].clone()),
    }
}

/// The Fc mutation tables, read from the three files (each written from the shipped table first
/// when there is none).
pub fn load_table(ws: &Workspace) -> Result<FcMutationTable, DispatchError> {
    let mut texts: [Option<String>; 3] = [None, None, None];
    let shipped = shipped_texts();
    for (i, slot) in texts.iter_mut().enumerate() {
        if let Some(p) = table_path(ws, i) {
            *slot = Some(crate::tables::sync(&p, &shipped[i])?);
        }
    }
    FcMutationTable::with_overrides(texts[0].as_deref(), texts[1].as_deref(), texts[2].as_deref()).map_err(invalid)
}

/// When the table files last changed (so a cached result can be refreshed after an edit).
pub fn table_stamp(ws: &Workspace) -> Option<std::time::SystemTime> {
    (0..3).filter_map(|i| table_path(ws, i)).filter_map(|p| std::fs::metadata(p).and_then(|m| m.modified()).ok()).max()
}

// ── Editing the tables ──────────────────────────────────────────────────────

/// The fields `fc-mutation-set` can give (each table uses its own).
#[derive(Debug, Clone, Default)]
pub struct Fields {
    pub category: Option<String>,
    pub mutations: Option<String>,
    pub description: Option<String>,
    pub order: Option<u32>,
    pub color_hint: Option<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Which {
    Mutation,
    Pattern,
    Category,
}

impl Which {
    fn parse(s: &str) -> Result<Self, DispatchError> {
        match s.trim().to_ascii_lowercase().as_str() {
            "mutation" | "mutations" => Ok(Self::Mutation),
            "pattern" | "patterns" | "set" | "sets" => Ok(Self::Pattern),
            "category" | "categories" => Ok(Self::Category),
            other => Err(invalid(format!("unknown table {other:?}: use mutation, pattern or category"))),
        }
    }

    fn word(self) -> &'static str {
        match self {
            Self::Mutation => "mutation",
            Self::Pattern => "pattern",
            Self::Category => "category",
        }
    }
}

fn response(ws: &Workspace, t: &FcMutationTable) -> ViewerResponse {
    // The tables whose file differs from the shipped one (the user has added or changed rows).
    let shipped = shipped_texts();
    let user_tables = [Which::Mutation, Which::Pattern, Which::Category]
        .into_iter()
        .filter(|w| {
            let i = *w as usize;
            table_path(ws, i).and_then(|p| std::fs::read_to_string(p).ok()).is_some_and(|t| t != shipped[i])
        })
        .map(|w| w.word().to_string())
        .collect();
    ViewerResponse::FcMutations {
        mutations: t
            .mutations
            .iter()
            .map(|m| seqforge_core::FcMutationRow {
                name: m.name.clone(),
                category: m.category.clone(),
                description: m.description.clone(),
            })
            .collect(),
        patterns: t
            .patterns
            .iter()
            .map(|p| seqforge_core::FcPatternRow {
                name: p.name.clone(),
                mutations: p.mutations_text(),
                description: p.description.clone(),
                category: p.category.clone(),
            })
            .collect(),
        categories: t
            .categories
            .iter()
            .map(|c| seqforge_core::FcCategoryRow { name: c.name.clone(), order: c.order, color_hint: c.color_hint.clone() })
            .collect(),
        user_tables,
    }
}

/// `fc-mutations`.
pub fn tables_list(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    Ok(response(ws, &load_table(ws)?))
}

fn write_table(ws: &Workspace, which: Which, t: &FcMutationTable) -> Result<ViewerResponse, DispatchError> {
    let i = which as usize;
    let path = table_path(ws, i).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    let text = match which {
        Which::Mutation => t.mutations_csv(),
        Which::Pattern => t.patterns_csv(),
        Which::Category => t.categories_csv(),
    };
    crate::tables::save(&path, &text)?;
    Ok(response(ws, &load_table(ws)?))
}

/// A mutation's name: a substitution (`L234A`) or a deletion (`del447`).
fn valid_mutation_name(name: &str) -> bool {
    seqforge_bio::FcSubstitution::parse(name).is_some()
        || name.strip_prefix("del").is_some_and(|n| !n.is_empty() && n.chars().all(|c| c.is_ascii_digit()))
}

/// `fc-mutation-set`.
pub fn table_set(ws: &Workspace, table: &str, name: &str, f: Fields) -> Result<ViewerResponse, DispatchError> {
    let which = Which::parse(table)?;
    let name = name.trim();
    if name.is_empty() {
        return Err(invalid("a row needs a name"));
    }
    let mut t = load_table(ws)?;
    match which {
        Which::Mutation => {
            if !valid_mutation_name(name) {
                return Err(invalid(format!("{name:?} is not a mutation: write wild-type residue, EU number and new residue (L234A), or delNNN")));
            }
            let at = t.mutations.iter().position(|m| m.name == name);
            let current = at.map(|i| t.mutations[i].clone());
            let category = match (&f.category, &current) {
                (Some(c), _) => c.trim().to_string(),
                (None, Some(m)) => m.category.clone(),
                (None, None) => return Err(invalid(format!("{name:?} is a new mutation: give it a --category"))),
            };
            if !t.categories.iter().any(|c| c.name == category) {
                return Err(invalid(format!("no category {category:?}: add it first")));
            }
            let row = seqforge_bio::FcMutation {
                name: name.to_string(),
                category,
                description: f.description.map(|d| d.trim().to_string()).or(current.map(|m| m.description)).unwrap_or_default(),
            };
            match at {
                Some(i) => t.mutations[i] = row,
                None => t.mutations.push(row),
            }
        }
        Which::Pattern => {
            let at = t.patterns.iter().position(|p| p.name == name);
            let current = at.map(|i| t.patterns[i].clone());
            let muts = match (&f.mutations, &current) {
                (Some(m), _) => m
                    .split('|')
                    .map(seqforge_bio::FcSubstitution::parse)
                    .collect::<Option<Vec<_>>>()
                    .filter(|v| !v.is_empty())
                    .ok_or_else(|| invalid(format!("{m:?} is not a list of mutations like L234A|L235A")))?,
                (None, Some(p)) => p.mutations.clone(),
                (None, None) => return Err(invalid(format!("{name:?} is a new set: give it its --mutations"))),
            };
            // A pattern's category is optional (none files it under "no category").
            let category = match (&f.category, &current) {
                (Some(c), _) => c.trim().to_string(),
                (None, Some(p)) => p.category.clone(),
                (None, None) => String::new(),
            };
            if !category.is_empty() && !t.categories.iter().any(|c| c.name == category) {
                return Err(invalid(format!("no category {category:?}: add it first")));
            }
            let row = seqforge_bio::FcPattern {
                name: name.to_string(),
                mutations: muts,
                description: f.description.map(|d| d.trim().to_string()).or(current.map(|p| p.description)).unwrap_or_default(),
                category,
            };
            match at {
                Some(i) => t.patterns[i] = row,
                None => t.patterns.push(row),
            }
        }
        Which::Category => {
            let at = t.categories.iter().position(|c| c.name == name);
            let next = t.categories.iter().map(|c| c.order).max().map_or(1, |m| m + 1);
            let current = at.map(|i| t.categories[i].clone());
            if let Some(h) = &f.color_hint {
                if seqforge_bio::fc_hint_rgb(h).is_none() {
                    return Err(invalid(format!("{h:?} is not a color: use #RRGGBB or a color word such as purple")));
                }
            }
            let row = seqforge_bio::FcCategory {
                name: name.to_string(),
                order: f.order.or(current.as_ref().map(|c| c.order)).unwrap_or(next),
                color_hint: f.color_hint.map(|c| c.trim().to_string()).or(current.map(|c| c.color_hint)).unwrap_or_else(|| "gray".into()),
            };
            match at {
                Some(i) => t.categories[i] = row,
                None => t.categories.push(row),
            }
        }
    }
    write_table(ws, which, &t)
}

/// `fc-mutation-remove`.
pub fn table_remove(ws: &Workspace, table: &str, name: &str) -> Result<ViewerResponse, DispatchError> {
    let which = Which::parse(table)?;
    let name = name.trim();
    let mut t = load_table(ws)?;
    let before = match which {
        Which::Mutation => t.mutations.len(),
        Which::Pattern => t.patterns.len(),
        Which::Category => t.categories.len(),
    };
    match which {
        Which::Mutation => t.mutations.retain(|m| m.name != name),
        Which::Pattern => t.patterns.retain(|p| p.name != name),
        Which::Category => {
            let used = t.mutations.iter().filter(|m| m.category == name).count();
            if used > 0 {
                return Err(invalid(format!("{used} mutation{} use the category {name:?}: change or remove them first", if used == 1 { "" } else { "s" })));
            }
            t.categories.retain(|c| c.name != name);
        }
    }
    let after = match which {
        Which::Mutation => t.mutations.len(),
        Which::Pattern => t.patterns.len(),
        Which::Category => t.categories.len(),
    };
    if after == before {
        return Err(invalid(format!("no {} named {name:?}", which.word())));
    }
    write_table(ws, which, &t)
}

/// `fc-mutations-reset`: the shipped tables back (all three, or one).
pub fn tables_reset(ws: &Workspace, table: Option<&str>) -> Result<ViewerResponse, DispatchError> {
    let which: Vec<Which> = match table {
        Some(t) => vec![Which::parse(t)?],
        None => vec![Which::Mutation, Which::Pattern, Which::Category],
    };
    for w in which {
        if let Some(p) = table_path(ws, w as usize).filter(|p| p.exists()) {
            std::fs::remove_file(&p).map_err(|e| invalid(format!("{}: {e}", p.display())))?;
        }
    }
    Ok(response(ws, &load_table(ws)?))
}

/// The result of [`compute`].
#[derive(Debug, Clone)]
pub struct Found {
    pub summary: MutationSummary,
    pub stretches: Vec<NumberingStretchInfo>,
    pub mutations: Vec<MutationInfo>,
}

/// `species isotype` → (species, isotype): `human IgG1` → (`human`, `IgG1`).
fn split_reference(reference: &str) -> (Option<&str>, &str) {
    match reference.split_once(' ') {
        Some((sp, rest)) => (Some(sp), rest),
        None => (None, reference),
    }
}

fn mutation(r: &NumberedResidueInfo, reference: char, kind: &str, table: &FcMutationTable) -> MutationInfo {
    let name = format!("{reference}{}{}", r.label, r.residue);
    // What the tables say about a constant-region mutation (a germline difference has no entry).
    let known = (kind == "constant").then(|| table.mutation(&name)).flatten();
    MutationInfo {
        index: r.index,
        residue: r.residue,
        reference,
        label: r.label.clone(),
        name,
        region: r.region.clone(),
        kind: kind.to_string(),
        stretch: r.stretch,
        set: None,
        category: known.map(|m| m.category.clone()),
        category_color: known.map(|m| {
            let c = table.category_rgb(&m.category);
            format!("#{:02X}{:02X}{:02X}", c[0], c[1], c[2])
        }),
        note: known.map(|m| m.description.clone()),
    }
}

/// Insertions and deletions in the constant regions, against the wild type of the same
/// isotype: a residue the reference does not have is an insertion (`ins264A`), a position the
/// reference has between the first and last the chain reaches, and the chain lacks, a deletion
/// (`del239`). The chain's own end counts too: when it stops one or two residues short of the
/// reference's last (the C-terminal Lys of an IgG, `del447`) and nothing follows, those
/// are deletions; stopping any earlier is a fragment, not a deletion. A deletion has no residue
/// to point at, so it points at the last one that is there; an insertion at the residue itself.
fn indels(
    text: &[u8],
    stretches: &[NumberingStretchInfo],
    residues: &[NumberedResidueInfo],
    table: &FcMutationTable,
) -> Vec<MutationInfo> {
    use std::collections::{HashMap, HashSet};
    let end = text.iter().rposition(|c| c.is_ascii_alphabetic()).map_or(0, |i| i + 1);
    let known = |name: &str| table.mutation(name);
    let make = |k: usize, region: &str, index: usize, residue: char, reference: char, name: String, label: &str| {
        let m = known(&name);
        MutationInfo {
            index,
            residue,
            reference,
            label: label.to_string(),
            region: region.to_string(),
            kind: "constant".to_string(),
            stretch: k,
            set: None,
            category: m.map(|m| m.category.clone()),
            category_color: m.map(|m| {
                let c = table.category_rgb(&m.category);
                format!("#{:02X}{:02X}{:02X}", c[0], c[1], c[2])
            }),
            note: m.map(|m| m.description.clone()),
            name,
        }
    };
    let mut out = Vec::new();
    for (k, s) in stretches.iter().enumerate() {
        if s.kind != "constant" || !s.numbered {
            continue;
        }
        let Some(wt) = seqforge_bio::reference_numbering(&s.reference) else { continue };
        let mine: Vec<&NumberedResidueInfo> = residues.iter().filter(|r| r.stretch == k).collect();
        if mine.is_empty() {
            continue;
        }
        let at: HashMap<&str, usize> = wt.iter().enumerate().map(|(i, (l, _))| (l.as_str(), i)).collect();
        // Insertions: residues the wild type has no label for.
        // Named as the reformat tool reads them: `ins` + the residue + the label it follows
        // (`insG218` is a Gly after 218; a second one after it is `insS218A`). The residue's own
        // label (`218A`) is only an insertion code, and said nothing of what was inserted.
        for (j, r) in mine.iter().enumerate() {
            if !at.contains_key(r.label.as_str()) {
                let after = j.checked_sub(1).map_or(r.label.as_str(), |p| mine[p].label.as_str());
                out.push(make(k, &r.region, r.index, r.residue, '-', format!("ins{}{after}", r.residue), &r.label));
            }
        }
        // Where the chain reaches in the reference, and where each of its residues sits.
        let index_at: HashMap<usize, (usize, &str)> = mine
            .iter()
            .filter_map(|r| at.get(r.label.as_str()).map(|&p| (p, (r.index, r.region.as_str()))))
            .collect();
        let (Some(&lo), Some(&hi)) = (index_at.keys().min(), index_at.keys().max()) else { continue };
        let have: HashSet<usize> = index_at.keys().copied().collect();
        let mut delete = |p: usize, from: usize| {
            // Point at the nearest residue before the gap that is there.
            let (index, region) = index_at[&from];
            let (label, reference) = &wt[p];
            out.push(make(k, region, index, '-', *reference, format!("del{label}"), label));
        };
        for p in lo..=hi {
            if !have.contains(&p) {
                let from = (lo..p).rev().find(|q| have.contains(q)).unwrap_or(lo);
                delete(p, from);
            }
        }
        if s.end == end && wt.len() - 1 - hi <= 2 {
            for p in hi + 1..wt.len() {
                delete(p, hi);
            }
        }
    }
    out
}

/// Notes on how the chain is put together: a variable domain joined to the constant domain of
/// the other kind of chain (VH-CL, VL-CH1), as in a CrossMab domain exchange.
fn architecture_notes(stretches: &[NumberingStretchInfo], residues: &[NumberedResidueInfo]) -> Vec<String> {
    let mut notes = Vec::new();
    for v in stretches.iter().filter(|s| s.kind == "variable") {
        // The constant stretch that starts where this domain ends.
        let Some((k, c)) = stretches
            .iter()
            .enumerate()
            .find(|(_, c)| c.kind == "constant" && c.numbered && c.start >= v.end && c.start - v.end <= 12)
        else {
            continue;
        };
        let first = residues.iter().find(|r| r.stretch == k).map(|r| r.region.as_str());
        let (vname, cname) = (if v.chain == "H" { "VH" } else { "VL" }, first.unwrap_or(""));
        // A variable domain's chain is `H`, `K` or `L`; a constant one's is `H` or `L`.
        let swapped = (v.chain == "H" && c.chain == "L") || (v.chain != "H" && c.chain == "H" && cname == "CH1");
        if swapped {
            let (kind, other) = if c.chain == "L" { ("a light-chain constant domain (CL)", "CH1") } else { ("CH1", "CL") };
            notes.push(format!(
                "{vname} is joined to {kind}: a CrossMab-style domain exchange (the {other} domain is on the partner chain)."
            ));
        }
    }
    notes
}

/// The mutations and summary of `text` (a protein) numbered in `scheme`.
pub fn compute(
    g: &Germlines,
    table: &FcMutationTable,
    text: &[u8],
    scheme: Option<&str>,
    include_germline: bool,
) -> Result<Found, DispatchError> {
    let scheme_word = scheme.map_or("eu".to_string(), |s| s.trim().to_ascii_lowercase());
    let variable = scheme_word != "eu";
    if include_germline && !variable {
        return Err(invalid("--include-germline needs a variable-domain scheme (imgt, kabat, chothia, martin, aho)"));
    }
    let (stretches, residues) = crate::numbering::compute_with(g, text, Some(&scheme_word), None, None)?;

    // Constant-region mutations: the numbering already names the residue each replaces.
    let mut mutations: Vec<MutationInfo> = residues
        .iter()
        .filter(|r| stretches[r.stretch].kind == "constant")
        .filter_map(|r| r.differs.map(|reference| mutation(r, reference, "constant", table)))
        .collect();
    mutations.extend(indels(text, &stretches, &residues, table));

    // Variable-domain residues that differ from the closest germline: each is compared at its
    // IMGT position (whatever the scheme shown), against the germline V gene.
    if include_germline {
        for dom in seqforge_bio::number_variable(g, text, NumberingScheme::Imgt) {
            let Some(k) = stretches.iter().position(|s| s.kind == "variable" && s.start == dom.start) else {
                continue;
            };
            for (num, ins, idx, _) in &dom.residues {
                if !ins.is_empty() {
                    continue;
                }
                let Some(germ) = g.v_residue(&dom.species, &dom.v_gene, *num) else { continue };
                let Some(r) = residues.iter().find(|r| r.index == *idx && r.stretch == k) else { continue };
                if r.residue.to_ascii_uppercase() as u8 != germ {
                    mutations.push(mutation(r, germ as char, "germline", table));
                }
            }
        }
    }

    // Engineering sets. A set is present when the sequence has every one of its residues at
    // its EU numbers (so FALE, L234F|L235E, is found on an IgG4 whose wild type already has
    // F234) and at least one of them is a real difference from the wild type. Only the
    // largest sets are reported: LALA-PG, not LALA as well; and each mutation is credited to
    // the largest set it is part of.
    let residue_at: HashMap<&str, char> = residues
        .iter()
        .filter(|r| stretches[r.stretch].kind == "constant")
        .map(|r| (r.label.as_str(), r.residue.to_ascii_uppercase()))
        .collect();
    let is_mutation = |label: &str, new: char| mutations.iter().any(|m| m.kind == "constant" && m.label == label && m.residue == new);
    let mut found: Vec<usize> = (0..table.patterns.len())
        .filter(|&i| {
            let subs = &table.patterns[i].mutations;
            subs.iter().all(|s| residue_at.get(s.label.as_str()) == Some(&s.residue))
                && subs.iter().any(|s| is_mutation(&s.label, s.residue))
        })
        .collect();
    let subset = |a: usize, b: usize| {
        let (pa, pb) = (&table.patterns[a].mutations, &table.patterns[b].mutations);
        pa.len() < pb.len() && pa.iter().all(|s| pb.contains(s))
    };
    let all = found.clone();
    found.retain(|&a| !all.iter().any(|&b| b != a && subset(a, b)));
    found.sort_by_key(|&i| std::cmp::Reverse(table.patterns[i].mutations.len()));
    for &i in &found {
        let p = &table.patterns[i];
        for m in mutations.iter_mut().filter(|m| m.kind == "constant" && m.set.is_none()) {
            if p.mutations.iter().any(|s| s.label == m.label && s.residue == m.residue) {
                m.set = Some(p.name.clone());
            }
        }
    }
    let mut sets: Vec<EngineeringSetInfo> = found
        .iter()
        .map(|&i| {
            let p = &table.patterns[i];
            let category = p
                .mutations
                .first()
                .and_then(|s| table.mutation(&s.name()))
                .map(|m| m.category.clone());
            EngineeringSetInfo { name: p.name.clone(), description: p.description.clone(), category }
        })
        .collect();
    sets.sort_by_key(|s| (s.category.as_deref().map_or(u32::MAX, |c| table.category_order(c)), s.name.clone()));
    mutations.sort_by_key(|m| (m.kind != "constant", m.index));

    // The summary: the species (the most common across the stretches), isotype and light type.
    let mut counts: Vec<(String, usize)> = Vec::new();
    let mut bump = |sp: &str| match counts.iter_mut().find(|(s, _)| s == sp) {
        Some(c) => c.1 += 1,
        None => counts.push((sp.to_string(), 1)),
    };
    let (mut heavy, mut light) = (None, None);
    for s in &stretches {
        if s.kind == "variable" {
            if let Some(sp) = &s.species {
                bump(sp);
            }
        } else {
            let (sp, rest) = split_reference(&s.reference);
            if let Some(sp) = sp {
                bump(sp);
            }
            if s.chain == "H" {
                heavy.get_or_insert_with(|| rest.to_string());
            } else {
                light.get_or_insert_with(|| rest.to_string());
            }
        }
    }
    counts.sort_by_key(|c| std::cmp::Reverse(c.1));
    let notes = architecture_notes(&stretches, &residues);
    let summary = MutationSummary { species: counts.first().map(|(s, _)| s.clone()), heavy, light, sets, notes };
    Ok(Found { summary, stretches, mutations })
}

/// The table `--out` writes: one mutation per line.
pub fn tsv(mutations: &[MutationInfo]) -> String {
    let mut out = String::from("mutation\tposition\tresidue\treference\tnumber\tregion\tkind\tstretch\tset\tcategory\n");
    for m in mutations {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            m.name,
            m.index + 1,
            m.residue,
            m.reference,
            m.label,
            m.region,
            m.kind,
            m.stretch + 1,
            m.set.as_deref().unwrap_or(""),
            m.category.as_deref().unwrap_or("")
        ));
    }
    out
}

/// `mutations`.
pub fn mutations(
    ws: &mut Workspace,
    vid: ViewId,
    scheme: Option<String>,
    include_germline: bool,
    out: Option<&Path>,
) -> Result<ViewerResponse, DispatchError> {
    crate::constant_refs::sync(ws)?;
    let (text, protein) = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws.buffers.get(view.buffer_id).ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        (buf.text.clone(), buf.molecule.is_protein())
    };
    if !protein {
        return Err(invalid("mutations works on a protein; this document is DNA (translate it first)"));
    }
    let table = load_table(ws)?;
    let found = compute(Germlines::builtin(), &table, &text, scheme.as_deref(), include_germline)?;
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&found.mutations)).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::Mutations {
        scheme: scheme.map_or("eu".to_string(), |s| s.trim().to_ascii_lowercase()),
        summary: found.summary,
        stretches: found.stretches,
        mutations: found.mutations,
        written: out.map(|p| p.display().to_string()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Molecule, Target, Topology, ViewerRequest};

    /// Trastuzumab's VH (a human IGHV3 gene), then human IgG1 CH2-CH3.
    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
    const FC: &str = "APELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn req(scheme: Option<&str>, germline: bool) -> ViewerRequest {
        ViewerRequest::Mutations {
            scheme: scheme.map(str::to_string),
            include_germline: germline,
            out: None,
            target: Target::active(),
        }
    }

    fn protein(ws: &mut Workspace, seq: &str) {
        ws.new_buffer_as("p".into(), seq.as_bytes().to_vec(), Topology::Linear, Molecule::Protein);
    }

    fn found(text: &str, scheme: Option<&str>, germline: bool) -> Found {
        compute(Germlines::builtin(), &FcMutationTable::builtin(), text.as_bytes(), scheme, germline).unwrap()
    }

    fn set_names(f: &Found) -> Vec<&str> {
        f.summary.sets.iter().map(|s| s.name.as_str()).collect()
    }

    #[test]
    fn a_standard_fc_has_no_mutations_and_names_its_isotype() {
        let f = found(FC, None, false);
        assert!(f.mutations.is_empty(), "{:?}", f.mutations);
        assert_eq!(f.summary.species.as_deref(), Some("human"));
        assert_eq!(f.summary.heavy.as_deref(), Some("IgG1"));
        assert_eq!(f.summary.light, None);
        assert!(f.summary.sets.is_empty());
    }

    #[test]
    fn engineered_constant_regions_are_named_described_and_matched_to_sets() {
        // L234A, L235A and P329G (LALAPG), and N297A.
        let fc = FC.replacen("APELLGG", "APEAAGG", 1).replacen("ALPAP", "ALGAP", 1).replacen("YNSTY", "YASTY", 1);
        let f = found(&fc, None, false);
        let names: Vec<&str> = f.mutations.iter().map(|m| m.name.as_str()).collect();
        assert_eq!(names, ["L234A", "L235A", "N297A", "P329G"], "{names:?}");
        // The largest set only, in the pipeline's words: LALAPG, and the N297A that DANG would
        // need D265A for is its own set.
        let sets = set_names(&f);
        assert!(sets.contains(&"LALAPG") && !sets.contains(&"LALA"), "{sets:?}");
        assert!(sets.contains(&"Aglycosyl (N297A)"), "{sets:?}");
        let lalapg = f.summary.sets.iter().find(|s| s.name == "LALAPG").unwrap();
        assert!(lalapg.description.contains("Fc-silent") && lalapg.category.as_deref() == Some("Fc silencing"));
        // Each mutation says what it is for and which set it is part of.
        let l234 = f.mutations.iter().find(|m| m.name == "L234A").unwrap();
        assert_eq!((l234.set.as_deref(), l234.category.as_deref()), (Some("LALAPG"), Some("Fc silencing")));
        assert!(l234.note.as_deref().unwrap().contains("LALA"));
        let n297 = f.mutations.iter().find(|m| m.name == "N297A").unwrap();
        assert_eq!((n297.region.as_str(), n297.kind.as_str()), ("CH2", "constant"));
        assert_eq!(fc.as_bytes()[n297.index], b'A');
    }

    #[test]
    fn a_missing_c_terminal_lysine_is_a_deletion() {
        // The standard chain ends ...SPGK (EU 447): nothing is missing.
        assert!(FC.ends_with("SPGK"));
        assert!(found(FC, None, false).mutations.is_empty());
        // Without the Lys: del447, which the tables know as a stability change.
        let no_k = &FC[..FC.len() - 1];
        let f = found(no_k, None, false);
        let d: Vec<&MutationInfo> = f.mutations.iter().filter(|m| m.name.starts_with("del")).collect();
        assert_eq!(d.len(), 1, "{:?}", f.mutations);
        assert_eq!((d[0].name.as_str(), d[0].reference, d[0].label.as_str()), ("del447", 'K', "447"));
        assert_eq!(d[0].category.as_deref(), Some("Stability"));
        assert_eq!(no_k.as_bytes()[d[0].index], b'G', "it points at the last residue that is there");
        // Without Gly-Lys: both, and only both.
        let f = found(&FC[..FC.len() - 2], None, false);
        let names: Vec<&str> = f.mutations.iter().map(|m| m.name.as_str()).collect();
        assert_eq!(names, ["del446", "del447"], "{names:?}");
        // A chain with more after it (a fusion or a tag) has not lost its end.
        let tagged = format!("{no_k}GGSHHHHHH");
        assert!(found(&tagged, None, false).mutations.iter().all(|m| !m.name.starts_with("del")));
        // A piece that stops short (CH2 alone) is not a deletion either.
        assert!(found(&FC[..110], None, false).mutations.iter().all(|m| !m.name.starts_with("del")));
        // It goes through the verb and the table like any other mutation.
        let mut ws = Workspace::default();
        protein(&mut ws, no_k);
        let ViewerResponse::Mutations { mutations, .. } = run(&mut ws, req(None, false)).unwrap() else { panic!() };
        assert!(mutations.iter().any(|m| m.name == "del447"));
    }

    fn indel_names(f: &Found) -> Vec<&str> {
        f.mutations
            .iter()
            .filter(|m| m.name.starts_with("ins") || m.name.starts_with("del"))
            .map(|m| m.name.as_str())
            .collect()
    }

    #[test]
    fn insertions_and_deletions_are_found_anywhere_in_a_constant_region() {
        // Two extra residues after V264 (the run of three Vs), as in an inserted linker.
        let at = FC.find("TCVVVDVSHE").unwrap() + 5;
        let ins = format!("{}GS{}", &FC[..at], &FC[at..]);
        let f = found(&ins, None, false);
        assert_eq!(indel_names(&f), ["insG264", "insS264A"], "{:?}", f.mutations);
        let a = f.mutations.iter().find(|m| m.name == "insG264").unwrap();
        assert_eq!((a.residue, a.reference), ('G', '-'));
        assert_eq!(ins.as_bytes()[a.index], b'G', "an insertion points at the residue itself");
        // A residue missing from the middle (S239 of GGPSVF).
        let del = FC.replacen("GGPSVF", "GGPVF", 1);
        let f = found(&del, None, false);
        assert_eq!(indel_names(&f), ["del239"], "{:?}", f.mutations);
        let d = f.mutations.iter().find(|m| m.name == "del239").unwrap();
        assert_eq!((d.residue, d.reference, d.label.as_str()), ('-', 'S', "239"));
        assert_eq!(del.as_bytes()[d.index], b'P', "a deletion points at the residue before it");
        // The ends: a chain stopping a residue short, or two, is a deletion; much shorter is a fragment.
        assert_eq!(indel_names(&found(&FC[..FC.len() - 1], None, false)), ["del447"]);
        assert_eq!(indel_names(&found(&FC[..FC.len() - 2], None, false)), ["del446", "del447"]);
        assert!(indel_names(&found(&FC[..FC.len() - 5], None, false)).is_empty());
        // More after the end (a fusion, a tag) has not lost it.
        let tagged = format!("{}GGSHHHHHH", &FC[..FC.len() - 1]);
        assert!(indel_names(&found(&tagged, None, false)).is_empty());
    }

    #[test]
    fn a_wild_type_chain_of_any_isotype_has_no_indels() {
        // Every reference constant region that is numbered, as a whole chain: nothing differs.
        for name in seqforge_bio::constant_reference_names() {
            let seq = seqforge_bio::constant_reference(&name).unwrap();
            if seqforge_bio::reference_numbering(&name).is_none() {
                continue; // lambda is not numbered
            }
            let f = found(&seq, None, false);
            assert!(f.mutations.is_empty(), "{name}: {:?}", f.mutations.iter().map(|m| &m.name).collect::<Vec<_>>());
        }
    }

    #[test]
    fn a_crossmab_domain_exchange_is_noted() {
        let vh = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";
        let vl = "DIQMTQSPSSLSASVGDRVTITCRASQDVNTAVAWYQQKPGKAPKLLIYSASFLYSGVPSRFSGSRSGTDFTLTISSLQPEDFATYYCQQHYTTPPTFGQGTKVEIK";
        let kappa = seqforge_bio::constant_reference("human kappa").unwrap();
        let ch1 = &seqforge_bio::constant_reference("human IgG1").unwrap()[..98];
        // The heavy chain of a CH1-CL exchange carries CL where CH1 would be.
        let heavy = format!("{vh}{kappa}EPKSCDKTHTCPPCP{FC}");
        let f = found(&heavy, Some("imgt"), false);
        assert!(f.summary.notes.iter().any(|n| n.starts_with("VH is joined to a light-chain constant domain")), "{:?}", f.summary.notes);
        // ...and the light chain carries CH1 where CL would be.
        let light = format!("{vl}{ch1}");
        let f = found(&light, Some("imgt"), false);
        assert!(f.summary.notes.iter().any(|n| n.starts_with("VL is joined to CH1")), "{:?}", f.summary.notes);
        // Natural chains have nothing to say.
        assert!(found(&format!("{vh}{ch1}{FC}"), Some("imgt"), false).summary.notes.is_empty());
        assert!(found(&format!("{vl}{kappa}"), Some("imgt"), false).summary.notes.is_empty());
    }

    #[test]
    fn a_mutation_in_no_set_still_says_what_it_is_for() {
        // K322A is in the table but part of no set (EU 322 is the Lys of EYKCKV).
        let fc = FC.replacen("YKCKV", "YKCAV", 1);
        let f = found(&fc, None, false);
        let m = f.mutations.iter().find(|m| m.name == "K322A").expect("K322A");
        assert_eq!(m.category.as_deref(), Some("Fc silencing"));
        // ...and the color of its category (red in the shipped table).
        assert_eq!(m.category_color.as_deref(), Some("#E05A5A"));
        assert!(m.set.is_none() && f.summary.sets.is_empty());
    }

    #[test]
    fn a_set_is_found_on_an_isotype_whose_wild_type_already_has_part_of_it() {
        // FALE is L234F|L235E; IgG4's wild type already has F234 and L235, so only L235E is
        // a difference from it. The set is still the IgG4 silencing pair.
        let ig4 = seqforge_bio_ig4();
        let fale = ig4.replacen("PEFLGG", "PEFEGG", 1);
        let f = found(&fale, None, false);
        assert_eq!(f.summary.heavy.as_deref(), Some("IgG4"));
        let names: Vec<&str> = f.mutations.iter().map(|m| m.name.as_str()).collect();
        assert_eq!(names, ["L235E"], "{names:?}");
        assert_eq!(set_names(&f), ["FALE"]);
        // The wild type has none.
        assert!(found(&ig4, None, false).summary.sets.is_empty());
    }

    /// A wild-type human IgG4 CH2-CH3 (from the constant-region references).
    fn seqforge_bio_ig4() -> String {
        // IgG4 differs from IgG1's Fc at the lower hinge (PEFLGG vs PELLGG) and elsewhere;
        // take it from the reference table through a numbering round trip.
        let ig4 = "ESKYGPPCPSCPAPEFLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSQEDPEVQFNWYVDGVEVHNAKTKPREEQFNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKGLPSSIEKTISKAKGQPREPQVYTLPPSQEEMTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSRLTVDKSRWQEGNVFSCSVMHEALHNHYTQKSLSLSLGK";
        ig4.to_string()
    }

    #[test]
    fn variable_domains_report_their_germline_and_optionally_their_differences() {
        let text = format!("{VH}{FC}");
        let f = found(&text, Some("kabat"), false);
        let v = f.stretches.iter().find(|s| s.kind == "variable").expect("a variable domain");
        assert_eq!((v.chain.as_str(), v.species.as_deref()), ("H", Some("human")));
        assert_eq!(f.summary.species.as_deref(), Some("human"));
        assert!(f.mutations.iter().all(|m| m.kind == "constant"));
        // Germline differences are listed only on request, and trastuzumab has some.
        let g = found(&text, Some("kabat"), true);
        let gl: Vec<&MutationInfo> = g.mutations.iter().filter(|m| m.kind == "germline").collect();
        assert!(!gl.is_empty());
        for m in &gl {
            assert_eq!(text.as_bytes()[m.index] as char, m.residue);
            assert_ne!(m.reference, m.residue);
            assert!(m.category.is_none() && m.note.is_none());
        }
        // Constant ones come first.
        let first_germline = g.mutations.iter().position(|m| m.kind == "germline").unwrap();
        assert!(g.mutations[..first_germline].iter().all(|m| m.kind == "constant"));
    }

    #[test]
    fn the_tables_in_the_config_directory_replace_the_shipped_ones() {
        let dir = std::env::temp_dir().join(format!("seqforge-fcm-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut ws = Workspace::default();
        assert_eq!(load_table(&ws).unwrap(), FcMutationTable::builtin(), "no config location: shipped");
        ws.set_config_dir(Some(dir.clone()));
        assert_eq!(load_table(&ws).unwrap(), FcMutationTable::builtin(), "no files: shipped");
        assert!(table_stamp(&ws).is_some(), "the files are written on first use");
        // The file is the table: a file with one set has one set.
        std::fs::write(
            dir.join("fc_mutation_patterns.csv"),
            "pattern_name,mutations,description\nMy silencer,N297A,Mine\n",
        )
        .unwrap();
        let t = load_table(&ws).unwrap();
        assert_eq!(t.patterns.len(), 1);
        assert_eq!(t.mutations, FcMutationTable::builtin().mutations);
        assert!(table_stamp(&ws).is_some());
        protein(&mut ws, &FC.replacen("YNSTY", "YASTY", 1));
        let ViewerResponse::Mutations { summary, .. } = run(&mut ws, req(None, false)).unwrap() else { panic!() };
        assert!(summary.sets.iter().any(|s| s.name == "My silencer"), "{:?}", summary.sets);
        // A broken file is an error that names it, not a silent fallback.
        std::fs::write(dir.join("fc_mutation_patterns.csv"), "pattern_name,mutations,description\nBad,nope,x\n").unwrap();
        let e = run(&mut ws, req(None, false)).unwrap_err().to_string();
        assert!(e.contains("fc_mutation_patterns.csv"), "{e}");
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn fc_set(table: &str, name: &str, f: impl FnOnce(&mut Fields)) -> ViewerRequest {
        let mut x = Fields::default();
        f(&mut x);
        ViewerRequest::FcMutationSet {
            table: table.into(),
            name: name.into(),
            category: x.category,
            mutations: x.mutations,
            description: x.description,
            order: x.order,
            color_hint: x.color_hint,
        }
    }

    fn tables_of(r: ViewerResponse) -> (Vec<seqforge_core::FcMutationRow>, Vec<seqforge_core::FcPatternRow>, Vec<seqforge_core::FcCategoryRow>, Vec<String>) {
        let ViewerResponse::FcMutations { mutations, patterns, categories, user_tables } = r else { panic!() };
        (mutations, patterns, categories, user_tables)
    }

    #[test]
    fn the_tables_are_viewed_added_edited_and_removed_by_verbs() {
        let dir = std::env::temp_dir().join(format!("seqforge-fct-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut ws = Workspace::default();
        // Readable with no config location, but not changeable.
        let (m0, p0, c0, user) = tables_of(run(&mut ws, ViewerRequest::FcMutations).unwrap());
        assert!(m0.len() > 50 && p0.len() > 20 && c0.len() == 7 && user.is_empty());
        assert!(run(&mut ws, fc_set("category", "New", |_| {})).is_err());
        ws.set_config_dir(Some(dir.clone()));

        // Bad input changes nothing.
        for req in [
            fc_set("nonsense", "X", |_| {}),
            fc_set("mutation", "not-a-mutation", |f| f.category = Some("Stability".into())),
            fc_set("mutation", "A1B", |_| {}),
            fc_set("mutation", "A1B", |f| f.category = Some("No such".into())),
            fc_set("category", "Odd", |f| f.color_hint = Some("chartreuse".into())),
            fc_set("pattern", "P", |_| {}),
            fc_set("pattern", "P", |f| f.mutations = Some("L234A|nope".into())),
            ViewerRequest::FcMutationRemove { table: "mutation".into(), name: "Z9Z".into() },
            ViewerRequest::FcMutationRemove { table: "category".into(), name: "Fc silencing".into() },
        ] {
            assert!(run(&mut ws, req).is_err());
        }
        // The tables are whole files, written on first use; refused edits leave them alone.
        let whole = std::fs::read_to_string(dir.join("fc_mutations.csv")).unwrap();
        assert!(whole.starts_with("mutation,category,description") && whole.contains("K322A"));
        // Any row can be changed, a shipped one too.
        assert!(run(&mut ws, fc_set("mutation", "K322A", |f| f.description = Some("changed".into()))).is_ok());

        // Add a category, a mutation in it and a set.
        run(&mut ws, fc_set("category", "Mine", |f| f.order = Some(9))).unwrap();
        run(&mut ws, fc_set("mutation", "G236R", |f| {
            f.category = Some("Mine".into());
            f.description = Some("My, note".into());
        })).unwrap();
        let (m, p, c, user) = tables_of(run(&mut ws, fc_set("pattern", "My set", |f| f.mutations = Some("G236R|L328R".into()))).unwrap());
        assert!(m.iter().any(|x| x.name == "G236R" && x.category == "Mine" && x.description == "My, note"));
        assert!(p.iter().any(|x| x.name == "My set" && x.mutations == "G236R|L328R"));
        assert_eq!(c.iter().find(|x| x.name == "Mine").unwrap().order, 9);
        assert_eq!(user, ["mutation", "pattern", "category"]);

        // The tables are used: the new set is found in an Fc that has both changes.
        let fc = FC.replacen("LLGGPSVF", "LLRGPSVF", 1);
        protein(&mut ws, &fc);
        let ViewerResponse::Mutations { mutations, .. } = run(&mut ws, req(None, false)).unwrap() else { panic!() };
        let g = mutations.iter().find(|m| m.name == "G236R").expect("G236R");
        assert_eq!((g.category.as_deref(), g.note.as_deref()), (Some("Mine"), Some("My, note")));

        // Remove, in the order that frees the category; then reset.
        assert!(run(&mut ws, ViewerRequest::FcMutationRemove { table: "category".into(), name: "Mine".into() }).is_err());
        run(&mut ws, ViewerRequest::FcMutationRemove { table: "mutation".into(), name: "G236R".into() }).unwrap();
        run(&mut ws, ViewerRequest::FcMutationRemove { table: "pattern".into(), name: "My set".into() }).unwrap();
        run(&mut ws, ViewerRequest::FcMutationRemove { table: "category".into(), name: "Mine".into() }).unwrap();
        let (_, _, _, user) = tables_of(run(&mut ws, ViewerRequest::FcMutationsReset { table: Some("mutation".into()) }).unwrap());
        assert!(user.is_empty(), "the other two tables hold only shipped rows again: {user:?}");
        let (m, p, c, user) = tables_of(run(&mut ws, ViewerRequest::FcMutationsReset { table: None }).unwrap());
        assert!(user.is_empty() && m.len() == m0.len() && p.len() == p0.len() && c.len() == c0.len());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_verb_checks_its_arguments_and_writes_the_table() {
        let mut ws = Workspace::default();
        protein(&mut ws, &FC.replacen("YNSTY", "YASTY", 1));
        let ViewerResponse::Mutations { summary, mutations, .. } = run(&mut ws, req(None, false)).unwrap() else {
            panic!()
        };
        assert_eq!(mutations.len(), 1);
        assert!(summary.sets.iter().any(|s| s.name.starts_with("Aglycosyl")));
        assert!(run(&mut ws, req(None, true)).is_err(), "germline needs a variable scheme");
        assert!(run(&mut ws, req(Some("nonsense"), false)).is_err());
        let dir = std::env::temp_dir().join(format!("seqforge-mut-{}", std::process::id()));
        let out = dir.join("m.tsv");
        let r = ViewerRequest::Mutations { scheme: None, include_germline: false, out: Some(out.clone()), target: Target::active() };
        run(&mut ws, r).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with("mutation\tposition") && text.contains("N297A\t"));
        assert!(text.contains("\tFc silencing"));
        let _ = std::fs::remove_dir_all(&dir);
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        assert!(run(&mut dna, req(None, false)).is_err());
    }
}
