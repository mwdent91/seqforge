//! `liabilities`: the sequence liabilities of a protein document. The scan is
//! `seqforge_bio::scan_liabilities`; this module reads the document, numbers it (the
//! numbering gives each residue its region and label), applies the options, shapes the
//! response and writes the table. The Antibody Properties tab calls the same verb, so the picture
//! and the command line cannot differ.

use std::path::{Path, PathBuf};

use seqforge_bio::{
    LiabilityOptions, LiabilityRule, LiabilitySeverity, ResidueNote, builtin_liability_rules,
    liability_rules_to_csv, parse_liability_rules, scan_liabilities,
};
use seqforge_core::{DispatchError, LiabilityInfo, LiabilityRuleInfo, ViewId, ViewerResponse};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The options of a `liabilities` request, as the verb gives them.
#[derive(Debug, Clone, Default)]
pub struct Args {
    pub scheme: Option<String>,
    pub start: Option<usize>,
    pub end: Option<usize>,
    pub min_severity: Option<String>,
    pub classes: Option<String>,
    pub disable: Option<String>,
    pub rules: Option<PathBuf>,
    /// The rules in force as CSV text (the user's overlay laid over the shipped table; see
    /// [`effective_rules_csv`]); used when no `rules` file is named.
    pub rules_csv: Option<String>,
    pub cdr_charge: Option<u32>,
    pub cdr_hydrophobic: Option<f64>,
}

/// The rules table: `liability_rules.csv` in the data directory.
pub fn user_rules_path(ws: &Workspace) -> Option<PathBuf> {
    ws.data_dir().map(|d| d.join("liability_rules.csv"))
}

/// The table's file when it exists (its stamp tells a cache the rules may have changed).
pub fn effective_rules_path(ws: &Workspace) -> Option<PathBuf> {
    user_rules_path(ws).filter(|p| p.exists())
}

/// The shipped table as CSV text.
pub(crate) fn shipped_csv() -> String {
    liability_rules_to_csv(&builtin_liability_rules())
}

/// The rules as CSV text, from the table's file (written from the shipped table first when there
/// is none). `None` when no data directory is configured, when the
/// shipped table is in force.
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
    s.split([',', ' '])
        .map(|x| x.trim().to_ascii_lowercase())
        .filter(|x| !x.is_empty())
        .collect()
}

/// The liabilities of `text`, and the numbering scheme that was used for their regions.
/// A variable-domain scheme without the germline table falls back to `eu`.
pub fn scan(text: &[u8], a: &Args) -> Result<(String, Vec<LiabilityInfo>), DispatchError> {
    let (s, e) = (a.start.unwrap_or(0), a.end.unwrap_or(text.len()));
    if s > e || e > text.len() {
        return Err(invalid(format!(
            "range {s}..{e} is not inside a protein of {} residues (end exclusive)",
            text.len()
        )));
    }
    let mut opts = LiabilityOptions::default();
    if let Some(path) = &a.rules {
        let csv = std::fs::read_to_string(path).map_err(|err| invalid(format!("{}: {err}", path.display())))?;
        opts.rules = parse_liability_rules(&csv).map_err(|err| invalid(format!("{}: {err}", path.display())))?;
    } else if let Some(csv) = &a.rules_csv {
        opts.rules = parse_liability_rules(csv).map_err(|err| invalid(format!("the rules table: {err}")))?;
    } else {
        opts.rules = builtin_liability_rules();
    }
    if let Some(m) = &a.min_severity {
        opts.min_severity = LiabilitySeverity::parse(m)
            .filter(|v| *v != LiabilitySeverity::None)
            .ok_or_else(|| invalid(format!("unknown severity {m:?}: use info, low, medium or high")))?;
    }
    if let Some(c) = a.cdr_charge {
        opts.cdr_net_charge = c;
    }
    if let Some(h) = a.cdr_hydrophobic {
        opts.cdr_hydrophobic = h;
    }
    if let Some(d) = &a.disable {
        let ids = list(d);
        for id in &ids {
            if !opts.rules.iter().any(|r| r.id.to_ascii_lowercase() == *id) {
                return Err(invalid(format!("no rule {id:?} to disable")));
            }
        }
        for r in &mut opts.rules {
            if ids.contains(&r.id.to_ascii_lowercase()) {
                r.enabled = false;
            }
        }
    }
    let classes = a.classes.as_deref().map(list);

    // The numbering gives each residue its region and its label.
    let requested = a.scheme.as_deref().map_or("imgt".to_string(), |s| s.trim().to_ascii_lowercase());
    let mut used = "none".to_string();
    let mut notes: Vec<Option<ResidueNote>> = vec![None; text.len()];
    if requested != "none" {
        let numbered = match crate::numbering::compute(text, Some(&requested), None, None) {
            Err(_) if requested != "eu" && seqforge_bio::Germlines::builtin().is_empty() => {
                used = "eu".to_string();
                crate::numbering::compute(text, Some("eu"), None, None)
            }
            other => {
                used = requested.clone();
                other
            }
        };
        let (_, residues) = numbered?;
        for r in residues {
            if let Some(slot) = notes.get_mut(r.index) {
                *slot = Some(ResidueNote { region: r.region, label: r.label, variant: r.differs.is_some() });
            }
        }
    }

    // Liabilities are graded by where a motif sits in an antibody: a sequence with no numbered
    // domain has none (its motifs are the `motifs` verb's).
    if !notes.iter().any(Option::is_some) {
        return Ok((used, Vec::new()));
    }
    let hits = scan_liabilities(text, &notes, &opts)
        .into_iter()
        .filter(|h| h.start >= s && h.end <= e)
        .filter(|h| classes.as_ref().is_none_or(|c| c.contains(&h.class.to_ascii_lowercase())))
        .map(|h| LiabilityInfo {
            start: h.start,
            end: h.end,
            rule: h.rule,
            class: h.class,
            severity: h.severity.word().to_string(),
            region: h.region,
            label: h.label,
            residues: h.residues,
            note: h.note,
            expected: h.expected,
        })
        .collect();
    Ok((used, hits))
}

/// The table `--out` writes: one hit per line.
pub fn tsv(hits: &[LiabilityInfo]) -> String {
    let mut out = String::from("label\tstart\tend\tresidues\tclass\trule\tseverity\tregion\texpected\tnote\n");
    for h in hits {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            h.label,
            h.start + 1,
            h.end,
            h.residues,
            h.class,
            h.rule,
            h.severity,
            h.region,
            if h.expected { "yes" } else { "" },
            h.note
        ));
    }
    out
}

/// `liabilities`.
pub fn liabilities(
    ws: &mut Workspace,
    vid: ViewId,
    args: Args,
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
        return Err(invalid("liabilities works on a protein; this document is DNA (translate it first)"));
    }
    let mut args = args;
    if args.rules.is_none() && args.rules_csv.is_none() {
        args.rules_csv = effective_rules_csv(ws)?;
    }
    let (scheme, hits) = scan(&text, &args)?;
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&hits)).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::Liabilities { scheme, hits, written: out.map(|p| p.display().to_string()) })
}

// ── The rules table ─────────────────────────────────────────────────────────

fn info_of(r: &LiabilityRule) -> LiabilityRuleInfo {
    LiabilityRuleInfo {
        id: r.id.clone(),
        class: r.class.clone(),
        motif: r.motif.clone(),
        cdr: r.severity[0].word().to_string(),
        framework: r.severity[1].word().to_string(),
        constant: r.severity[2].word().to_string(),
        note: r.note.clone(),
    }
}

/// The rules in force (the table's file, made whole), and whether the table differs from the shipped one.
pub fn load_rules(ws: &Workspace) -> Result<(Vec<LiabilityRule>, bool), DispatchError> {
    match effective_rules_csv(ws)? {
        Some(csv) => {
            let rules = parse_liability_rules(&csv).map_err(|e| invalid(format!("the rules table: {e}")))?;
            let differs = csv != shipped_csv();
            Ok((rules, differs))
        }
        None => Ok((builtin_liability_rules(), false)),
    }
}

fn response(rules: &[LiabilityRule], user_table: bool) -> ViewerResponse {
    ViewerResponse::LiabilityRules { rules: rules.iter().map(info_of).collect(), user_table }
}

fn save_rules(ws: &Workspace, rules: &[LiabilityRule]) -> Result<ViewerResponse, DispatchError> {
    let path = user_rules_path(ws).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    let text = crate::tables::save(&path, &liability_rules_to_csv(rules))?;
    let rules = parse_liability_rules(&text).map_err(|e| invalid(format!("the rules table: {e}")))?;
    Ok(response(&rules, text != shipped_csv()))
}

/// `liability-rules`.
pub fn rules_list(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    let (rules, user) = load_rules(ws)?;
    Ok(response(&rules, user))
}

fn severity_arg(name: &str, value: &str) -> Result<LiabilitySeverity, DispatchError> {
    LiabilitySeverity::parse(value)
        .ok_or_else(|| invalid(format!("--{name}: {value:?} is not a severity (none, info, low, medium, high)")))
}

/// `liability-rule-set`: add a rule or change the fields given.
#[allow(clippy::too_many_arguments)]
pub fn rule_set(
    ws: &Workspace,
    id: &str,
    class: Option<String>,
    motif: Option<String>,
    cdr: Option<String>,
    framework: Option<String>,
    constant: Option<String>,
    note: Option<String>,
) -> Result<ViewerResponse, DispatchError> {
    let id = id.trim();
    if id.is_empty() {
        return Err(invalid("a rule needs an id"));
    }
    let (mut rules, _) = load_rules(ws)?;
    let mut sev = [None, None, None];
    for (slot, (name, v)) in sev.iter_mut().zip([("cdr", &cdr), ("framework", &framework), ("constant", &constant)]) {
        *slot = v.as_deref().map(|v| severity_arg(name, v)).transpose()?;
    }
    let existing = rules.iter().position(|r| r.id == id);
    let current = match existing {
        Some(i) => rules[i].clone(),
        None => {
            if class.as_deref().is_none_or(|c| c.trim().is_empty()) || motif.as_deref().is_none_or(|m| m.trim().is_empty()) {
                return Err(invalid(format!("{id:?} is a new rule: give it a --class and a --motif")));
            }
            LiabilityRule::new(id, "", "X", [LiabilitySeverity::Medium; 3], "").map_err(invalid)?
        }
    };
    let updated = LiabilityRule::new(
        id,
        class.as_deref().map_or(current.class.as_str(), str::trim),
        motif.as_deref().unwrap_or(&current.motif),
        [
            sev[0].unwrap_or(current.severity[0]),
            sev[1].unwrap_or(current.severity[1]),
            sev[2].unwrap_or(current.severity[2]),
        ],
        note.as_deref().unwrap_or(&current.note),
    )
    .map_err(invalid)?;
    match existing {
        Some(i) => rules[i] = updated,
        None => rules.push(updated),
    }
    save_rules(ws, &rules)
}

/// `liability-rule-remove`.
pub fn rule_remove(ws: &Workspace, id: &str) -> Result<ViewerResponse, DispatchError> {
    let (mut rules, _) = load_rules(ws)?;
    let before = rules.len();
    rules.retain(|r| r.id != id.trim());
    if rules.len() == before {
        return Err(invalid(format!("no liability rule {id:?}")));
    }
    save_rules(ws, &rules)
}

/// `liability-rules-reset`: back to the shipped table.
pub fn rules_reset(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    if let Some(p) = effective_rules_path(ws) {
        std::fs::remove_file(&p).map_err(|e| invalid(format!("{}: {e}", p.display())))?;
    }
    // The file is written again from the shipped table (no notice: this is a reset).
    effective_rules_csv(ws)?;
    Ok(response(&builtin_liability_rules(), false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Molecule, Target, Topology, ViewerRequest};

    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFNIKDTYIHWVRQAPGKGLEWVARIYPTNGYTRYADSVKGRFTISADTSKNTAYLQMNSLRAEDTAVYYCSRWGGDGFYAMDYWGQGTLVTVSS";

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn req(f: impl FnOnce(&mut Args)) -> ViewerRequest {
        let mut a = Args::default();
        f(&mut a);
        ViewerRequest::Liabilities {
            scheme: a.scheme,
            start: a.start,
            end: a.end,
            min_severity: a.min_severity,
            classes: a.classes,
            disable: a.disable,
            rules: a.rules,
            cdr_charge: a.cdr_charge,
            cdr_hydrophobic: a.cdr_hydrophobic,
            out: None,
            target: Target::active(),
        }
    }

    fn protein(ws: &mut Workspace, seq: &str) {
        ws.new_buffer_as("p".into(), seq.as_bytes().to_vec(), Topology::Linear, Molecule::Protein);
    }

    fn hits(ws: &mut Workspace, f: impl FnOnce(&mut Args)) -> (String, Vec<LiabilityInfo>) {
        let ViewerResponse::Liabilities { scheme, hits, .. } = run(ws, req(f)).unwrap() else {
            panic!()
        };
        (scheme, hits)
    }

    #[test]
    fn an_antibody_is_scanned_with_regions_and_labels() {
        let mut ws = Workspace::default();
        protein(&mut ws, VH);
        let (scheme, h) = hits(&mut ws, |_| {});
        assert_eq!(scheme, "imgt");
        let ng = h.iter().find(|x| x.rule == "deamid-NG").unwrap();
        assert_eq!((ng.region.as_str(), ng.severity.as_str()), ("CDR2", "high"));
        // The scheme asked for gives the labels: the same Asn is Kabat 54, IMGT 62.
        assert_eq!(ng.label, "N62");
        let (scheme, k) = hits(&mut ws, |a| a.scheme = Some("kabat".into()));
        assert_eq!(scheme, "kabat");
        assert_eq!(k.iter().find(|x| x.rule == "deamid-NG").unwrap().label, "N54");
        assert_eq!(&VH[ng.start..ng.end], "NG");
        // Filters: severity, class, disabled rules, range.
        let (_, high) = hits(&mut ws, |a| a.min_severity = Some("high".into()));
        assert!(high.iter().all(|x| x.severity == "high") && !high.is_empty());
        let (_, ox) = hits(&mut ws, |a| a.classes = Some("oxidation".into()));
        assert!(ox.iter().all(|x| x.class == "Oxidation") && !ox.is_empty());
        let (_, no_ng) = hits(&mut ws, |a| a.disable = Some("deamid-NG".into()));
        assert!(no_ng.iter().all(|x| x.rule != "deamid-NG"));
        let (_, early) = hits(&mut ws, |a| a.end = Some(30));
        assert!(early.iter().all(|x| x.end <= 30));
    }

    #[test]
    fn a_protein_that_is_not_an_antibody_has_no_liabilities() {
        let mut ws = Workspace::default();
        protein(&mut ws, "MKTANGSAADGMW");
        // Liabilities are graded by place in an antibody; with no antibody domain there are none
        // (the motifs of any protein are the `motifs` verb's).
        let (_, h) = hits(&mut ws, |_| {});
        assert!(h.is_empty(), "{h:?}");
        let (scheme, h) = hits(&mut ws, |a| a.scheme = Some("none".into()));
        assert_eq!(scheme, "none");
        assert!(h.is_empty());
    }

    #[test]
    fn bad_arguments_are_refused_and_dna_is_not_scanned() {
        let mut ws = Workspace::default();
        protein(&mut ws, VH);
        for f in [
            Box::new(|a: &mut Args| a.min_severity = Some("huge".into())) as Box<dyn FnOnce(&mut Args)>,
            Box::new(|a| a.disable = Some("no-such-rule".into())),
            Box::new(|a| a.scheme = Some("nonsense".into())),
            Box::new(|a| {
                a.start = Some(10);
                a.end = Some(5);
            }),
            Box::new(|a| a.rules = Some("no-such-file.csv".into())),
        ] {
            assert!(run(&mut ws, req(f)).is_err());
        }
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ACGTACGTAC".to_vec(), Topology::Linear);
        assert!(run(&mut dna, req(|_| {})).is_err());
    }

    #[test]
    fn a_rules_file_replaces_the_built_in_table_and_the_table_is_written() {
        let dir = std::env::temp_dir().join(format!("seqforge-liab-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let rules = dir.join("rules.csv");
        std::fs::write(&rules, "id,class,motif,cdr,framework,constant,note\nmy-WG,Custom,WG,high,high,high,A custom motif.\n").unwrap();
        let mut ws = Workspace::default();
        protein(&mut ws, VH);
        let (_, h) = hits(&mut ws, |a| {
            a.rules = Some(rules.clone());
            a.cdr_charge = Some(0);
            a.cdr_hydrophobic = Some(0.0);
        });
        assert!(!h.is_empty() && h.iter().all(|x| x.rule == "my-WG"), "{h:?}");
        let out = dir.join("hits.tsv");
        let r = ViewerRequest::Liabilities {
            scheme: None,
            start: None,
            end: None,
            min_severity: None,
            classes: None,
            disable: None,
            rules: None,
            cdr_charge: None,
            cdr_hydrophobic: None,
            out: Some(out.clone()),
            target: Target::active(),
        };
        run(&mut ws, r).unwrap();
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with("label\tstart\tend"));
        assert!(text.contains("N62\t"));
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn rule_req(f: impl FnOnce(&mut Vec<Option<String>>)) -> ViewerRequest {
        // [id, class, motif, cdr, framework, constant, note]
        let mut v: Vec<Option<String>> = vec![Some("my-rule".into()), None, None, None, None, None, None];
        f(&mut v);
        ViewerRequest::LiabilityRuleSet {
            id: v[0].clone().unwrap(),
            class: v[1].clone(),
            motif: v[2].clone(),
            cdr: v[3].clone(),
            framework: v[4].clone(),
            constant: v[5].clone(),
            note: v[6].clone(),
        }
    }

    fn rules_of(r: ViewerResponse) -> (Vec<LiabilityRuleInfo>, bool) {
        let ViewerResponse::LiabilityRules { rules, user_table } = r else { panic!() };
        (rules, user_table)
    }

    #[test]
    fn the_rules_table_is_edited_by_verbs_and_applied_by_liabilities() {
        let dir = std::env::temp_dir().join(format!("seqforge-liab-rules-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut ws = Workspace::default();
        // With no config location the table cannot be changed, but it can be read.
        assert!(run(&mut ws, ViewerRequest::LiabilityRules).is_ok());
        assert!(run(&mut ws, rule_req(|v| {
            v[1] = Some("C".into());
            v[2] = Some("WG".into());
        })).is_err());
        ws.set_config_dir(Some(dir.clone()));

        let (shipped, user) = rules_of(run(&mut ws, ViewerRequest::LiabilityRules).unwrap());
        assert!(!user && shipped.iter().any(|r| r.id == "deamid-NG"));

        // A new rule needs a class and a motif; a bad motif or severity is refused.
        assert!(run(&mut ws, rule_req(|_| {})).is_err());
        assert!(run(&mut ws, rule_req(|v| {
            v[1] = Some("C".into());
            v[2] = Some("N[".into());
        })).is_err());
        assert!(run(&mut ws, rule_req(|v| {
            v[1] = Some("C".into());
            v[2] = Some("WG".into());
            v[3] = Some("huge".into());
        })).is_err());
        // The table is one whole file, written on first use; refused edits leave it alone.
        let whole = std::fs::read_to_string(dir.join("liability_rules.csv")).unwrap();
        assert!(whole.starts_with("id,class,motif,cdr,framework,constant,note") && whole.contains("deamid-NG"));

        // Add one.
        let (rules, user) = rules_of(run(&mut ws, rule_req(|v| {
            v[1] = Some("Custom".into());
            v[2] = Some("WG".into());
            v[3] = Some("high".into());
            v[6] = Some("My note, with a comma.".into());
        })).unwrap());
        assert!(user && rules.len() == shipped.len() + 1);
        let mine = rules.iter().find(|r| r.id == "my-rule").unwrap();
        assert_eq!((mine.cdr.as_str(), mine.framework.as_str(), mine.note.as_str()), ("high", "medium", "My note, with a comma."));
        // Any rule can be changed or removed, a shipped one too.
        assert!(run(&mut ws, ViewerRequest::LiabilityRuleSet {
            id: "deamid-NG".into(), class: None, motif: None,
            cdr: Some("low".into()), framework: None, constant: None, note: None,
        }).is_ok());
        assert!(run(&mut ws, ViewerRequest::LiabilityRuleRemove { id: "deamid-NG".into() }).is_ok());

        // `liabilities` now applies the user's table.
        protein(&mut ws, VH);
        let (_, h) = hits(&mut ws, |_| {});
        assert!(h.iter().any(|x| x.rule == "my-rule"), "{h:?}");

        // Remove, then reset.
        assert!(run(&mut ws, ViewerRequest::LiabilityRuleRemove { id: "my-rule".into() }).is_ok());
        assert!(run(&mut ws, ViewerRequest::LiabilityRuleRemove { id: "my-rule".into() }).is_err());
        let (rules, user) = rules_of(run(&mut ws, ViewerRequest::LiabilityRulesReset).unwrap());
        assert!(!user && rules.len() == shipped.len());
        assert!(dir.join("liability_rules.csv").exists(), "a reset writes the shipped table again");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The file is a plain table: a rule cut out by hand stays out (nothing is written back), and
    /// restoring defaults rewrites the shipped table.
    #[test]
    fn a_deleted_rule_stays_deleted_until_defaults_are_restored() {
        let dir = std::env::temp_dir().join(format!("seqforge-liab-system-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut ws = Workspace::default();
        ws.set_config_dir(Some(dir.clone()));
        let shipped = builtin_liability_rules();
        let hidden = shipped[0].id.clone();
        let (rules, _) = load_rules(&ws).unwrap();
        assert_eq!(rules.len(), shipped.len());
        let path = dir.join("liability_rules.csv");
        let text = std::fs::read_to_string(&path).unwrap();
        let kept: Vec<&str> = text.lines().filter(|l| !l.starts_with(&format!("{hidden},"))).collect();
        std::fs::write(&path, kept.join("
") + "
my-WG,Custom,WG,high,high,high,Mine
").unwrap();
        let (rules, _) = load_rules(&ws).unwrap();
        assert_eq!(rules.len(), shipped.len(), "one out, one in");
        assert!(!rules.iter().any(|r| r.id == hidden) && rules.iter().any(|r| r.id == "my-WG"));
        assert!(rule_remove(&ws, "my-WG").is_ok());
        let (rules, user) = rules_reset_of(&ws);
        assert!(!user && rules.len() == shipped.len() && rules.iter().any(|r| r.id == hidden));
        let _ = std::fs::remove_dir_all(&dir);
    }

    fn rules_reset_of(ws: &Workspace) -> (Vec<LiabilityRule>, bool) {
        rules_reset(ws).unwrap();
        load_rules(ws).unwrap()
    }
}
