//! `antibody-regions`: the antibody regions of a protein document (the Protein A and FcRn binding
//! sites, the Fc-gamma receptor contacts...), defined by position in a numbering scheme and/or by
//! sequence. The engine is `seqforge_bio::find_regions`; this module numbers the protein, applies
//! the options, shapes the response and edits the table. The Antibody Properties tab calls the same
//! functions, so the picture and the command line cannot differ.

use std::path::{Path, PathBuf};

use seqforge_bio::{
    Germlines, RegionResidue, RegionRule, RegionStretch, builtin_region_rules, find_regions, parse_region_rules,
    region_rules_to_csv,
};
use seqforge_core::{DispatchError, RegionInfo, RegionRuleInfo, ViewId, ViewerResponse};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The options of an `antibody-regions` request, as the verb gives them.
#[derive(Debug, Clone, Default)]
pub struct Args {
    pub classes: Option<String>,
    pub disable: Option<String>,
    pub rules: Option<PathBuf>,
    /// The rules in force as CSV text (see [`effective_rules_csv`]); used when no `rules` file is named.
    pub rules_csv: Option<String>,
}

/// The regions table: `antibody_regions.csv` in the data directory.
pub fn user_rules_path(ws: &Workspace) -> Option<PathBuf> {
    ws.data_dir().map(|d| d.join("antibody_regions.csv"))
}

/// The table's file when it exists (its stamp tells a cache the rules may have changed).
pub fn effective_rules_path(ws: &Workspace) -> Option<PathBuf> {
    user_rules_path(ws).filter(|p| p.exists())
}

/// The shipped table as CSV text.
pub(crate) fn shipped_csv() -> String {
    region_rules_to_csv(&builtin_region_rules())
}

/// The rules as CSV text, from the table's file (written from the shipped table first when there
/// is none). `None` when no data directory is configured.
pub fn effective_rules_csv(ws: &Workspace) -> Result<Option<String>, DispatchError> {
    match user_rules_path(ws) {
        Some(p) => crate::tables::sync(&p, &shipped_csv()).map(Some),
        None => Ok(None),
    }
}

/// Put the table's file back to the shipped table (rewritten from code).
pub(crate) fn restore_file(ws: &Workspace) -> Result<PathBuf, DispatchError> {
    let path = user_rules_path(ws).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    crate::tables::restore(&path, &shipped_csv())?;
    Ok(path)
}

/// The text of the table's file (written from the shipped table first when there is none).
pub(crate) fn starter_rules_csv(ws: &Workspace) -> Result<String, DispatchError> {
    Ok(effective_rules_csv(ws)?.unwrap_or_else(shipped_csv))
}

/// A comma separated list, lower-cased and without empty items.
fn list(s: &str) -> Vec<String> {
    s.split(',').map(|x| x.trim().to_ascii_lowercase()).filter(|x| !x.is_empty()).collect()
}

/// The rules `a` selects: the file, the table's text or the shipped table, minus the disabled ids.
fn rules_for(a: &Args) -> Result<Vec<RegionRule>, DispatchError> {
    let mut rules = match &a.rules {
        Some(path) => {
            let csv = std::fs::read_to_string(path).map_err(|err| invalid(format!("{}: {err}", path.display())))?;
            parse_region_rules(&csv).map_err(|err| invalid(format!("{}: {err}", path.display())))?
        }
        None => match &a.rules_csv {
            Some(csv) => parse_region_rules(csv).map_err(|err| invalid(format!("the regions table: {err}")))?,
            None => builtin_region_rules(),
        },
    };
    if let Some(d) = &a.disable {
        let ids = list(d);
        for id in &ids {
            if !rules.iter().any(|r| r.id.to_ascii_lowercase() == *id) {
                return Err(invalid(format!("no region {id:?} to disable")));
            }
        }
        for r in &mut rules {
            if ids.contains(&r.id.to_ascii_lowercase()) {
                r.enabled = false;
            }
        }
    }
    Ok(rules)
}

/// The numbered stretches of `text` in `scheme`, as the engine reads them.
fn stretches(g: &Germlines, text: &[u8], scheme: &str) -> Result<Vec<RegionStretch>, DispatchError> {
    let (info, residues) = crate::numbering::compute_with(g, text, Some(scheme), None, None)?;
    let mut out: Vec<RegionStretch> = info
        .iter()
        .map(|s| RegionStretch { chain: s.chain.clone(), kind: s.kind.clone(), reference: s.reference.clone(), residues: Vec::new() })
        .collect();
    for r in residues {
        if let Some(s) = out.get_mut(r.stretch) {
            s.residues.push(RegionResidue { index: r.index, residue: r.residue, label: r.label, number: r.number });
        }
    }
    Ok(out)
}

/// The regions of `text` under `a`, in sequence order. The protein is numbered once for each
/// scheme the rules use.
pub fn scan(g: &Germlines, text: &[u8], a: &Args) -> Result<Vec<RegionInfo>, DispatchError> {
    let rules = rules_for(a)?;
    let classes = a.classes.as_deref().map(list);
    let mut hits = Vec::new();
    let mut schemes: Vec<String> = rules.iter().filter(|r| r.enabled).map(|r| r.scheme.clone()).collect();
    schemes.sort();
    schemes.dedup();
    for scheme in schemes {
        let st = stretches(g, text, &scheme)?;
        let these: Vec<RegionRule> = rules.iter().filter(|r| r.scheme == scheme).cloned().collect();
        hits.extend(find_regions(&st, &these));
    }
    hits.sort_by(|a, b| a.indices.first().cmp(&b.indices.first()).then(a.rule.cmp(&b.rule)));
    Ok(hits
        .into_iter()
        .filter(|h| classes.as_ref().is_none_or(|c| c.contains(&h.class.to_ascii_lowercase())))
        .map(|h| RegionInfo {
            start: h.indices.first().copied().unwrap_or(0),
            end: h.indices.last().map_or(0, |i| i + 1),
            rule: h.rule,
            class: h.class,
            scheme: h.scheme,
            chain: h.chain,
            reference: h.reference,
            indices: h.indices,
            residues: h.residues,
            status: h.status,
            differences: h.differences,
            missing: h.missing,
            note: h.note,
        })
        .collect())
}

/// The table `--out` writes: one region per line.
pub fn tsv(regions: &[RegionInfo]) -> String {
    let mut out = String::from("region\tclass\tscheme\tchain\tstatus\tfirst\tlast\tresidues\tdifferences\tmissing\tnote\n");
    for r in regions {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            r.rule,
            r.class,
            r.scheme,
            r.chain,
            r.status,
            r.start + 1,
            r.end,
            r.residues.join(" "),
            r.differences.join("; "),
            r.missing.join("; "),
            r.note
        ));
    }
    out
}

/// The runs of consecutive residues in `indices` (sorted), as spans.
fn runs(indices: &[usize]) -> Vec<seqforge_core::Span> {
    let mut out: Vec<seqforge_core::Span> = Vec::new();
    for &i in indices {
        match out.last_mut() {
            Some(last) if last.start + last.len == i => last.len += 1,
            _ => out.push(seqforge_core::Span::new(i, 1)),
        }
    }
    out
}

/// Select residues of region `id` on the view, the ordinary selection (so it takes the selection
/// colour and is cleared the usual ways), and scroll to them. A region in several stretches selects
/// the first; `ID#2` the second, and so on.
fn highlight(ws: &mut Workspace, vid: ViewId, regions: &[RegionInfo], id: &str) -> Result<(), DispatchError> {
    let (id, nth) = match id.split_once('#') {
        Some((i, n)) => (
            i,
            n.trim().parse::<usize>().ok().filter(|n| *n >= 1).ok_or_else(|| invalid(format!("{n:?} is not a stretch number (1, 2, ...)")))?,
        ),
        None => (id, 1),
    };
    let mut indices: Vec<usize> = regions.iter().filter(|r| r.rule == id).flat_map(|r| r.indices.clone()).collect();
    if indices.is_empty() {
        return Err(invalid(format!("no region {id:?} found in this protein")));
    }
    indices.sort_unstable();
    indices.dedup();
    let all = runs(&indices);
    let run = all.get(nth - 1).ok_or_else(|| invalid(format!("region {id:?} has {} stretch(es), not {nth}", all.len())))?;
    let view = ws.view_mut(vid).ok_or(DispatchError::ViewNotFound(vid))?;
    view.scroll_to = Some(run.start);
    view.selection = seqforge_core::ViewSelection::Text(seqforge_core::Selection::range(run.start, run.start + run.len));
    Ok(())
}

/// `antibody-regions`.
pub fn antibody_regions(
    ws: &mut Workspace,
    vid: ViewId,
    args: Args,
    out: Option<&Path>,
    show: Option<&str>,
) -> Result<ViewerResponse, DispatchError> {
    let (text, protein) = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws.buffers.get(view.buffer_id).ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        (buf.text.clone(), buf.molecule.is_protein())
    };
    if !protein {
        return Err(invalid("antibody-regions works on a protein; this document is DNA (translate it first)"));
    }
    let mut args = args;
    if args.rules.is_none() && args.rules_csv.is_none() {
        args.rules_csv = effective_rules_csv(ws)?;
    }
    let regions = scan(Germlines::builtin(), &text, &args)?;
    if let Some(id) = show {
        highlight(ws, vid, &regions, id)?;
    }
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&regions)).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::AntibodyRegions { regions, written: out.map(|p| p.display().to_string()) })
}

// ── The regions table ───────────────────────────────────────────────────────

fn info_of(r: &RegionRule) -> RegionRuleInfo {
    RegionRuleInfo {
        id: r.id.clone(),
        class: r.class.clone(),
        scheme: r.scheme.clone(),
        chain: r.chain.clone(),
        spec: r.spec.clone(),
        note: r.note.clone(),
    }
}

/// The rules in force: the user's table, or the shipped one; and whether it is the user's.
pub fn load_rules(ws: &Workspace) -> Result<(Vec<RegionRule>, bool), DispatchError> {
    match effective_rules_csv(ws)? {
        Some(csv) => {
            let rules = parse_region_rules(&csv).map_err(|e| invalid(format!("the regions table: {e}")))?;
            Ok((rules, csv != shipped_csv()))
        }
        None => Ok((builtin_region_rules(), false)),
    }
}

fn response(rules: &[RegionRule], user_table: bool) -> ViewerResponse {
    ViewerResponse::AntibodyRegionRules { rules: rules.iter().map(info_of).collect(), user_table }
}

fn save_rules(ws: &Workspace, rules: &[RegionRule]) -> Result<ViewerResponse, DispatchError> {
    let path = user_rules_path(ws).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    let text = crate::tables::save(&path, &region_rules_to_csv(rules))?;
    let rules = parse_region_rules(&text).map_err(|e| invalid(format!("the regions table: {e}")))?;
    Ok(response(&rules, text != shipped_csv()))
}

/// `antibody-region-rules`.
pub fn rules_list(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    let (rules, user) = load_rules(ws)?;
    Ok(response(&rules, user))
}

/// `antibody-region-set`: add a region or change the fields given.
pub fn rule_set(
    ws: &Workspace,
    id: &str,
    class: Option<String>,
    scheme: Option<String>,
    chain: Option<String>,
    spec: Option<String>,
    note: Option<String>,
) -> Result<ViewerResponse, DispatchError> {
    let id = id.trim();
    if id.is_empty() {
        return Err(invalid("a region needs an id"));
    }
    let (mut rules, _) = load_rules(ws)?;
    let existing = rules.iter().position(|r| r.id == id);
    let current = match existing {
        Some(i) => rules[i].clone(),
        None => {
            if scheme.as_deref().is_none_or(|c| c.trim().is_empty()) || spec.as_deref().is_none_or(|m| m.trim().is_empty()) {
                return Err(invalid(format!("{id:?} is a new region: give it a --scheme and a --spec")));
            }
            RegionRule::new(id, "", "eu", "", "1", "").map_err(invalid)?
        }
    };
    let updated = RegionRule::new(
        id,
        class.as_deref().unwrap_or(&current.class),
        scheme.as_deref().unwrap_or(&current.scheme),
        chain.as_deref().unwrap_or(&current.chain),
        spec.as_deref().unwrap_or(&current.spec),
        note.as_deref().unwrap_or(&current.note),
    )
    .map_err(invalid)?;
    match existing {
        Some(i) => rules[i] = updated,
        None => rules.push(updated),
    }
    save_rules(ws, &rules)
}

/// `antibody-region-remove`.
pub fn rule_remove(ws: &Workspace, id: &str) -> Result<ViewerResponse, DispatchError> {
    let (mut rules, _) = load_rules(ws)?;
    let before = rules.len();
    rules.retain(|r| r.id != id.trim());
    if rules.len() == before {
        return Err(invalid(format!("no antibody region {id:?}")));
    }
    save_rules(ws, &rules)
}

/// `antibody-regions-reset`: back to the shipped table.
pub fn rules_reset(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    if let Some(p) = effective_rules_path(ws) {
        std::fs::remove_file(&p).map_err(|e| invalid(format!("{}: {e}", p.display())))?;
    }
    effective_rules_csv(ws)?;
    Ok(response(&builtin_region_rules(), false))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The reference human IgG1 heavy constant region, which the numbering recognizes.
    fn igg1_constant() -> Vec<u8> {
        seqforge_bio::constant_reference("human IgG1").expect("the shipped IgG1").into_bytes()
    }

    #[test]
    fn the_shipped_regions_are_found_in_a_wild_type_fc() {
        let text = igg1_constant();
        let regions = scan(Germlines::builtin(), &text, &Args::default()).unwrap();
        let by = |id: &str| regions.iter().find(|r| r.rule == id).unwrap_or_else(|| panic!("{id} not found in {regions:#?}"));
        assert_eq!(by("fcrn").status, "intact", "{:?}", by("fcrn"));
        assert!(by("fcrn").residues.contains(&"H435".to_string()));
        assert_eq!(by("n297-glycan").residues, ["N297", "S298", "T299"]);
        assert_eq!(by("protein-a").status, "intact", "{:?}", by("protein-a"));
    }

    #[test]
    fn show_washes_each_run_of_the_region_on_the_view() {
        use seqforge_core::{Molecule, Target, Topology, ViewerRequest};
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as("fc".into(), igg1_constant(), Topology::Linear, Molecule::Protein);
        let req = |show: &str| ViewerRequest::AntibodyRegions {
            classes: None,
            disable: None,
            rules: None,
            out: None,
            show: Some(show.into()),
            target: Target::active(),
        };
        let sel = |ws: &Workspace| ws.view(vid).unwrap().selection.text_range().map(|s| s.ordered());
        // The hinge cysteines C226 and C229 are two stretches: the first is selected, `#2` the second.
        run(&mut ws, req("hinge-cys")).unwrap();
        let first = sel(&ws).unwrap();
        assert_eq!(first.1 - first.0, 1);
        assert_eq!(ws.view(vid).unwrap().scroll_to, Some(first.0));
        run(&mut ws, req("hinge-cys#2")).unwrap();
        assert!(sel(&ws).unwrap().0 > first.0);
        assert!(run(&mut ws, req("hinge-cys#3")).is_err());
        // The lower hinge (233-239) is one stretch of seven residues.
        run(&mut ws, req("fcgr-lower-hinge")).unwrap();
        let (a, b) = sel(&ws).unwrap();
        assert_eq!(b - a, 7);
        assert!(run(&mut ws, req("no-such")).is_err());
        // It is an ordinary selection: `select --clear` drops it to a caret.
        run(
            &mut ws,
            ViewerRequest::Select { start: None, end: None, all: false, invert: false, clear: true, target: Target::active() },
        )
        .unwrap();
        assert!(ws.view(vid).unwrap().selection.text_range().unwrap().is_cursor());
    }

    #[test]
    fn a_mutated_site_is_reported_as_differing() {
        let mut text = igg1_constant();
        let regions = scan(Germlines::builtin(), &text, &Args::default()).unwrap();
        let i = regions.iter().find(|r| r.rule == "protein-a").unwrap().indices.last().copied().unwrap();
        assert_eq!(text[i], b'Y', "Y436 is the last residue of the Protein A site");
        // H435R: the residue before Y436.
        text[i - 1] = b'R';
        let regions = scan(Germlines::builtin(), &text, &Args::default()).unwrap();
        let pa = regions.iter().find(|r| r.rule == "protein-a").unwrap();
        assert_eq!(pa.status, "differs");
        assert_eq!(pa.differences, ["H435R (expected H)"]);
        // Classes and disabled ids narrow the answer.
        let a = Args { classes: Some("glycosylation".into()), ..Args::default() };
        assert!(scan(Germlines::builtin(), &text, &a).unwrap().iter().all(|r| r.class == "Glycosylation"));
        let a = Args { disable: Some("fcrn".into()), ..Args::default() };
        assert!(scan(Germlines::builtin(), &text, &a).unwrap().iter().all(|r| r.rule != "fcrn"));
        assert!(scan(Germlines::builtin(), &text, &Args { disable: Some("nope".into()), ..Args::default() }).is_err());
    }

    fn run(ws: &mut Workspace, req: seqforge_core::ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        use crate::{Bio, NullHost, execute};
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn rules_of(r: ViewerResponse) -> (Vec<RegionRuleInfo>, bool) {
        let ViewerResponse::AntibodyRegionRules { rules, user_table } = r else { panic!() };
        (rules, user_table)
    }

    fn set(id: &str, scheme: Option<&str>, spec: Option<&str>) -> seqforge_core::ViewerRequest {
        seqforge_core::ViewerRequest::AntibodyRegionSet {
            id: id.into(),
            class: Some("Custom".into()),
            scheme: scheme.map(Into::into),
            chain: None,
            spec: spec.map(Into::into),
            note: None,
        }
    }

    /// The table is edited by verbs and `antibody-regions` applies it to a protein.
    #[test]
    fn the_table_is_edited_by_verbs_and_applied_to_a_protein() {
        use seqforge_core::{Molecule, Target, Topology, ViewerRequest};
        let dir = std::env::temp_dir().join(format!("seqforge-regions-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut ws = Workspace::default();
        assert!(run(&mut ws, set("x", Some("eu"), Some("I253"))).is_err(), "no data location, no edits");
        ws.set_config_dir(Some(dir.clone()));
        let (shipped, user) = rules_of(run(&mut ws, ViewerRequest::AntibodyRegionRules).unwrap());
        assert!(!user && shipped.iter().any(|r| r.id == "fcrn"));
        assert!(run(&mut ws, set("x", None, None)).is_err(), "a new region needs a scheme and a spec");
        assert!(run(&mut ws, set("x", Some("eu"), Some("N[@297"))).is_err(), "a bad pattern is refused");
        assert!(std::fs::read_to_string(dir.join("antibody_regions.csv")).unwrap().starts_with("id,class,scheme,chain,spec,note"));
        let (rules, user) = rules_of(run(&mut ws, set("my-site", Some("eu"), Some("H435 Y436 N297"))).unwrap());
        assert!(user && rules.len() == shipped.len() + 1);

        let seq = String::from_utf8(igg1_constant()).unwrap();
        ws.new_buffer_as("fc".into(), seq.into_bytes(), Topology::Linear, Molecule::Protein);
        let r = ViewerRequest::AntibodyRegions { classes: Some("custom".into()), disable: None, rules: None, out: None, show: None, target: Target::active() };
        let ViewerResponse::AntibodyRegions { regions, .. } = run(&mut ws, r).unwrap() else { panic!() };
        assert_eq!(regions.len(), 1);
        assert_eq!((regions[0].rule.as_str(), regions[0].status.as_str()), ("my-site", "intact"));
        assert_eq!(regions[0].residues, ["N297", "H435", "Y436"]);

        assert!(run(&mut ws, ViewerRequest::AntibodyRegionRemove { id: "my-site".into() }).is_ok());
        assert!(run(&mut ws, ViewerRequest::AntibodyRegionRemove { id: "my-site".into() }).is_err());
        let (rules, user) = rules_of(run(&mut ws, ViewerRequest::AntibodyRegionsReset).unwrap());
        assert!(!user && rules.len() == shipped.len());
        let _ = std::fs::remove_dir_all(&dir);
    }
}
