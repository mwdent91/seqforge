//! `motifs`: the sequence motifs of a protein document (N-glycosylation sequons, protease
//! sites, affinity tags…), whatever the protein. The scan is `seqforge_bio::scan_motifs`; this
//! module reads the document, applies the options, shapes the response and edits the table. The
//! Motifs tab calls the same verb, so the picture and the command line cannot differ.

use std::path::{Path, PathBuf};

use seqforge_bio::{MotifRule, builtin_motif_rules, motif_rules_to_csv, parse_motif_rules, scan_motifs};
use seqforge_core::{DispatchError, MotifInfo, MotifRuleInfo, ViewId, ViewerResponse};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The options of a `motifs` request, as the verb gives them.
#[derive(Debug, Clone, Default)]
pub struct Args {
    pub start: Option<usize>,
    pub end: Option<usize>,
    pub classes: Option<String>,
    pub disable: Option<String>,
    pub rules: Option<PathBuf>,
    /// The rules in force as CSV text (the user's overlay laid over the shipped table; see
    /// [`effective_rules_csv`]); used when no `rules` file is named.
    pub rules_csv: Option<String>,
}

/// The motif table: `motif_rules.csv` in the data directory.
pub fn user_rules_path(ws: &Workspace) -> Option<PathBuf> {
    ws.data_dir().map(|d| d.join("motif_rules.csv"))
}

/// The table's file when it exists (its stamp tells a cache the rules may have changed).
pub fn effective_rules_path(ws: &Workspace) -> Option<PathBuf> {
    user_rules_path(ws).filter(|p| p.exists())
}

/// The shipped table as CSV text.
pub(crate) fn shipped_csv() -> String {
    motif_rules_to_csv(&builtin_motif_rules())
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

/// A comma / space separated list, lower-cased and without empty items.
fn list(s: &str) -> Vec<String> {
    s.split([',', ' ']).map(|x| x.trim().to_ascii_lowercase()).filter(|x| !x.is_empty()).collect()
}

/// The motifs of `text` under `a`.
pub fn scan(text: &[u8], a: &Args) -> Result<Vec<MotifInfo>, DispatchError> {
    let (s, e) = (a.start.unwrap_or(0), a.end.unwrap_or(text.len()));
    if s > e || e > text.len() {
        return Err(invalid(format!(
            "range {s}..{e} is not inside a protein of {} residues (end exclusive)",
            text.len()
        )));
    }
    let mut rules = match &a.rules {
        Some(path) => {
            let csv = std::fs::read_to_string(path).map_err(|err| invalid(format!("{}: {err}", path.display())))?;
            parse_motif_rules(&csv).map_err(|err| invalid(format!("{}: {err}", path.display())))?
        }
        None => match &a.rules_csv {
            Some(csv) => parse_motif_rules(csv).map_err(|err| invalid(format!("the rules table: {err}")))?,
            None => builtin_motif_rules(),
        },
    };
    if let Some(d) = &a.disable {
        let ids = list(d);
        for id in &ids {
            if !rules.iter().any(|r| r.id.to_ascii_lowercase() == *id) {
                return Err(invalid(format!("no rule {id:?} to disable")));
            }
        }
        for r in &mut rules {
            if ids.contains(&r.id.to_ascii_lowercase()) {
                r.enabled = false;
            }
        }
    }
    let classes = a.classes.as_deref().map(list);
    Ok(scan_motifs(text, &rules)
        .into_iter()
        .filter(|h| h.start >= s && h.end <= e)
        .filter(|h| classes.as_ref().is_none_or(|c| c.contains(&h.class.to_ascii_lowercase())))
        .map(|h| MotifInfo {
            start: h.start,
            end: h.end,
            label: format!("{}{}", text[h.start].to_ascii_uppercase() as char, h.start + 1),
            rule: h.rule,
            class: h.class,
            residues: h.residues,
            note: h.note,
        })
        .collect())
}

/// The table `--out` writes: one hit per line.
pub fn tsv(hits: &[MotifInfo]) -> String {
    let mut out = String::from("label\tstart\tend\tresidues\tclass\trule\tnote\n");
    for h in hits {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            h.label,
            h.start + 1,
            h.end,
            h.residues,
            h.class,
            h.rule,
            h.note
        ));
    }
    out
}

/// `motifs`.
pub fn motifs(ws: &mut Workspace, vid: ViewId, args: Args, out: Option<&Path>) -> Result<ViewerResponse, DispatchError> {
    let (text, protein) = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws.buffers.get(view.buffer_id).ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        (buf.text.clone(), buf.molecule.is_protein())
    };
    if !protein {
        return Err(invalid("motifs works on a protein; this document is DNA (translate it first)"));
    }
    let mut args = args;
    if args.rules.is_none() && args.rules_csv.is_none() {
        args.rules_csv = effective_rules_csv(ws)?;
    }
    let hits = scan(&text, &args)?;
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&hits)).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::Motifs { hits, written: out.map(|p| p.display().to_string()) })
}

// ── The rules table ─────────────────────────────────────────────────────────

fn info_of(r: &MotifRule) -> MotifRuleInfo {
    MotifRuleInfo { id: r.id.clone(), class: r.class.clone(), motif: r.motif.clone(), note: r.note.clone() }
}

/// The rules in force: the user's table, or the shipped one; and whether it is the user's.
pub fn load_rules(ws: &Workspace) -> Result<(Vec<MotifRule>, bool), DispatchError> {
    match effective_rules_csv(ws)? {
        Some(csv) => {
            let rules = parse_motif_rules(&csv).map_err(|e| invalid(format!("the rules table: {e}")))?;
            Ok((rules, csv != shipped_csv()))
        }
        None => Ok((builtin_motif_rules(), false)),
    }
}

fn response(rules: &[MotifRule], user_table: bool) -> ViewerResponse {
    ViewerResponse::MotifRules { rules: rules.iter().map(info_of).collect(), user_table }
}

fn save_rules(ws: &Workspace, rules: &[MotifRule]) -> Result<ViewerResponse, DispatchError> {
    let path = user_rules_path(ws).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    let text = crate::tables::save(&path, &motif_rules_to_csv(rules))?;
    let rules = parse_motif_rules(&text).map_err(|e| invalid(format!("the rules table: {e}")))?;
    Ok(response(&rules, text != shipped_csv()))
}

/// `motif-rules`.
pub fn rules_list(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    let (rules, user) = load_rules(ws)?;
    Ok(response(&rules, user))
}

/// `motif-rule-set`: add a rule or change the fields given.
pub fn rule_set(
    ws: &Workspace,
    id: &str,
    class: Option<String>,
    motif: Option<String>,
    note: Option<String>,
) -> Result<ViewerResponse, DispatchError> {
    let id = id.trim();
    if id.is_empty() {
        return Err(invalid("a rule needs an id"));
    }
    let (mut rules, _) = load_rules(ws)?;
    let existing = rules.iter().position(|r| r.id == id);
    let current = match existing {
        Some(i) => rules[i].clone(),
        None => {
            if class.as_deref().is_none_or(|c| c.trim().is_empty()) || motif.as_deref().is_none_or(|m| m.trim().is_empty()) {
                return Err(invalid(format!("{id:?} is a new rule: give it a --class and a --motif")));
            }
            MotifRule::new(id, "", "X", "").map_err(invalid)?
        }
    };
    let updated = MotifRule::new(
        id,
        class.as_deref().map_or(current.class.as_str(), str::trim),
        motif.as_deref().unwrap_or(&current.motif),
        note.as_deref().unwrap_or(&current.note),
    )
    .map_err(invalid)?;
    match existing {
        Some(i) => rules[i] = updated,
        None => rules.push(updated),
    }
    save_rules(ws, &rules)
}

/// `motif-rule-remove`.
pub fn rule_remove(ws: &Workspace, id: &str) -> Result<ViewerResponse, DispatchError> {
    let (mut rules, _) = load_rules(ws)?;
    let before = rules.len();
    rules.retain(|r| r.id != id.trim());
    if rules.len() == before {
        return Err(invalid(format!("no motif rule {id:?}")));
    }
    save_rules(ws, &rules)
}

/// `motif-rules-reset`: back to the shipped table.
pub fn rules_reset(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    if let Some(p) = effective_rules_path(ws) {
        std::fs::remove_file(&p).map_err(|e| invalid(format!("{}: {e}", p.display())))?;
    }
    // The file is written again from the shipped table (no notice: this is a reset).
    effective_rules_csv(ws)?;
    Ok(response(&builtin_motif_rules(), false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Molecule, Target, Topology, ViewerRequest};

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn motifs_req(f: impl FnOnce(&mut Args)) -> ViewerRequest {
        let mut a = Args::default();
        f(&mut a);
        ViewerRequest::Motifs {
            start: a.start,
            end: a.end,
            classes: a.classes,
            disable: a.disable,
            rules: a.rules,
            out: None,
            target: Target::active(),
        }
    }

    fn protein(ws: &mut Workspace, seq: &str) {
        ws.new_buffer_as("p".into(), seq.as_bytes().to_vec(), Topology::Linear, Molecule::Protein);
    }

    fn hits(ws: &mut Workspace, f: impl FnOnce(&mut Args)) -> Vec<MotifInfo> {
        let ViewerResponse::Motifs { hits, .. } = run(ws, motifs_req(f)).unwrap() else { panic!() };
        hits
    }

    #[test]
    fn any_protein_is_scanned_and_the_options_filter() {
        let mut ws = Workspace::default();
        protein(&mut ws, "MGSNGTAAHHHHHHKDEL");
        let h = hits(&mut ws, |_| {});
        let sequon = h.iter().find(|x| x.rule == "glyc-NXST").unwrap();
        assert_eq!((sequon.label.as_str(), sequon.residues.as_str(), sequon.start), ("N4", "NGT", 3));
        let tags = hits(&mut ws, |a| a.classes = Some("tag".into()));
        assert!(!tags.is_empty() && tags.iter().all(|x| x.class == "Tag"));
        let none = hits(&mut ws, |a| a.disable = Some("glyc-NXST,glyc-NXC".into()));
        assert!(none.iter().all(|x| !x.rule.starts_with("glyc")));
        let early = hits(&mut ws, |a| a.end = Some(8));
        assert!(early.iter().all(|x| x.end <= 8));
    }

    #[test]
    fn bad_arguments_are_refused_dna_is_not_scanned_and_the_table_is_written() {
        let mut ws = Workspace::default();
        protein(&mut ws, "MGSNGTAA");
        for f in [
            Box::new(|a: &mut Args| a.disable = Some("no-such-rule".into())) as Box<dyn FnOnce(&mut Args)>,
            Box::new(|a| {
                a.start = Some(10);
                a.end = Some(5);
            }),
            Box::new(|a| a.rules = Some("no-such-file.csv".into())),
        ] {
            assert!(run(&mut ws, motifs_req(f)).is_err());
        }
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        assert!(run(&mut dna, motifs_req(|_| {})).is_err());

        let dir = std::env::temp_dir().join(format!("seqforge-motifs-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let rules = dir.join("rules.csv");
        std::fs::write(&rules, "id,class,motif,note\nmy-GT,Custom,GT,A custom motif.\n").unwrap();
        let h = hits(&mut ws, |a| a.rules = Some(rules.clone()));
        assert!(h.len() == 1 && h[0].rule == "my-GT" && h[0].label == "G5", "{h:?}");
        let out = dir.join("hits.tsv");
        let r = ViewerRequest::Motifs {
            start: None,
            end: None,
            classes: None,
            disable: None,
            rules: None,
            out: Some(out.clone()),
            target: Target::active(),
        };
        run(&mut ws, r).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with("label\tstart\tend") && text.contains("N4\t"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn rules_of(r: ViewerResponse) -> (Vec<MotifRuleInfo>, bool) {
        let ViewerResponse::MotifRules { rules, user_table } = r else { panic!() };
        (rules, user_table)
    }

    fn set(id: &str, class: Option<&str>, motif: Option<&str>, note: Option<&str>) -> ViewerRequest {
        ViewerRequest::MotifRuleSet {
            id: id.into(),
            class: class.map(Into::into),
            motif: motif.map(Into::into),
            note: note.map(Into::into),
        }
    }

    #[test]
    fn the_table_is_edited_by_verbs_and_applied_by_motifs() {
        let dir = std::env::temp_dir().join(format!("seqforge-motif-rules-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut ws = Workspace::default();
        // With no config location the table can be read but not changed.
        assert!(run(&mut ws, ViewerRequest::MotifRules).is_ok());
        assert!(run(&mut ws, set("x", Some("C"), Some("WG"), None)).is_err());
        ws.set_config_dir(Some(dir.clone()));

        let (shipped, user) = rules_of(run(&mut ws, ViewerRequest::MotifRules).unwrap());
        assert!(!user && shipped.iter().any(|r| r.id == "glyc-NXST"));
        // A new rule needs a class and a motif; a bad motif is refused and nothing is written.
        assert!(run(&mut ws, set("x", None, None, None)).is_err());
        assert!(run(&mut ws, set("x", Some("C"), Some("N["), None)).is_err());
        // The table is one whole file, written on first use; refused edits leave it alone.
        let whole = std::fs::read_to_string(dir.join("motif_rules.csv")).unwrap();
        assert!(whole.starts_with("id,class,motif,note") && whole.contains("glyc-NXST"));

        let (rules, user) = rules_of(run(&mut ws, set("my-rule", Some("Custom"), Some("WG"), Some("A note, with a comma."))).unwrap());
        assert!(user && rules.len() == shipped.len() + 1);
        assert_eq!(rules.iter().find(|r| r.id == "my-rule").unwrap().note, "A note, with a comma.");
        // Any rule can be changed or removed, a shipped one too.
        assert!(run(&mut ws, set("his-tag", None, Some("HHHHHHHH"), None)).is_ok());
        assert!(run(&mut ws, ViewerRequest::MotifRuleRemove { id: "his-tag".into() }).is_ok());

        // `motifs` now applies the user's table.
        protein(&mut ws, "AAAWGAA");
        assert!(hits(&mut ws, |_| {}).iter().any(|x| x.rule == "my-rule"));

        assert!(run(&mut ws, ViewerRequest::MotifRuleRemove { id: "my-rule".into() }).is_ok());
        assert!(run(&mut ws, ViewerRequest::MotifRuleRemove { id: "my-rule".into() }).is_err());
        let (rules, user) = rules_of(run(&mut ws, ViewerRequest::MotifRulesReset).unwrap());
        assert!(!user && rules.len() == shipped.len());
        assert!(dir.join("motif_rules.csv").exists(), "a reset writes the shipped table again");
        let _ = std::fs::remove_dir_all(&dir);
    }
}
