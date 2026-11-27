//! The reference constant regions as a table the user can change: `constant_references.csv`.
//!
//! The shipped table (`seqforge-bio/data/constant_references.csv`) holds the references the
//! numbering of constant regions finds a chain's isotype by. A copy in the config directory
//! replaces it; [`sync`] puts whichever is current in force in the numbering code, and runs
//! wherever a workspace with a config directory starts numbering something, and when the
//! config is reloaded. The verbs here list, add or change, remove and reset rows.

use std::path::PathBuf;
use std::sync::Mutex;
use std::time::SystemTime;

use seqforge_bio::{ConstantReference, ConstantVia};
use seqforge_core::{ConstantReferenceInfo, DispatchError, ViewerResponse};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The three references that give the numbers to the rest; they cannot be removed.
const DEFINING: [&str; 3] = ["human IgG1", "human kappa", "human lambda 1"];

/// The references table: `constant_references.csv` in the data directory.
pub fn user_path(ws: &Workspace) -> Option<PathBuf> {
    ws.data_dir().map(|d| d.join("constant_references.csv"))
}

/// The shipped table as CSV text.
pub(crate) fn shipped_csv() -> String {
    seqforge_bio::constant_references_to_csv(&seqforge_bio::builtin_constant_references())
}

/// The references of the table's file (written from the shipped table first when there is
/// none), and whether the table differs from the shipped one.
pub fn load(ws: &Workspace) -> Result<(Vec<ConstantReference>, bool), DispatchError> {
    match user_path(ws) {
        Some(p) => {
            let csv = crate::tables::sync(&p, &shipped_csv())?;
            let refs = seqforge_bio::parse_constant_references(&csv).map_err(|e| invalid(format!("the references table: {e}")))?;
            Ok((refs, csv != shipped_csv()))
        }
        None => Ok((seqforge_bio::builtin_constant_references(), false)),
    }
}

/// The text of the table's file (written from the shipped table first when there is none).
pub(crate) fn starter_csv(ws: &Workspace) -> Result<String, DispatchError> {
    match user_path(ws) {
        Some(p) => crate::tables::sync(&p, &shipped_csv()),
        None => Ok(shipped_csv()),
    }
}

/// Put the table's file back to the shipped table (rewritten from code).
pub(crate) fn restore_file(ws: &Workspace) -> Result<PathBuf, DispatchError> {
    let path = user_path(ws).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    crate::tables::restore(&path, &shipped_csv())?;
    Ok(path)
}

/// Which table was last put in force, and the state of its file then.
static LAST: Mutex<Option<(PathBuf, Option<SystemTime>)>> = Mutex::new(None);

/// Put the current table in force in the numbering code. A no-op when the file has not changed
/// since the last time; otherwise the file is made whole (see [`load`]) and its references put in
/// force. A workspace with no data directory leaves what is in force alone.
pub fn sync(ws: &Workspace) -> Result<(), DispatchError> {
    let Some(path) = user_path(ws) else { return Ok(()) };
    let stamp = std::fs::metadata(&path).and_then(|m| m.modified()).ok();
    let mut last = LAST.lock().unwrap_or_else(|e| e.into_inner());
    if stamp.is_some() && last.as_ref() == Some(&(path.clone(), stamp)) {
        return Ok(());
    }
    let (refs, _) = load(ws)?;
    seqforge_bio::set_constant_references(refs).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    let stamp = std::fs::metadata(&path).and_then(|m| m.modified()).ok();
    *last = Some((path, stamp));
    Ok(())
}

fn info_of(r: &ConstantReference) -> ConstantReferenceInfo {
    ConstantReferenceInfo {
        name: r.name.clone(),
        chain: r.chain.word().to_string(),
        via: r.via.word().to_string(),
        sequence: r.sequence.clone(),
    }
}

fn response(refs: &[ConstantReference], user_table: bool) -> ViewerResponse {
    ViewerResponse::ConstantReferences { references: refs.iter().map(info_of).collect(), user_table }
}

fn save(ws: &Workspace, refs: &[ConstantReference]) -> Result<ViewerResponse, DispatchError> {
    let path = user_path(ws).ok_or_else(|| invalid("no data location is configured for this workspace"))?;
    // The table must be usable before it is kept: every family's defining reference is there.
    seqforge_bio::number_eu_with(refs, &[]).map_err(invalid)?;
    let text = crate::tables::save(&path, &seqforge_bio::constant_references_to_csv(refs))?;
    sync(ws)?;
    let refs = seqforge_bio::parse_constant_references(&text).map_err(|e| invalid(format!("the references table: {e}")))?;
    Ok(response(&refs, text != shipped_csv()))
}

/// `constant-references`.
pub fn list(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    sync(ws)?;
    let (refs, user) = load(ws)?;
    Ok(response(&refs, user))
}

/// `constant-reference-set`: add a reference or change the fields given. A new one needs a
/// chain and a sequence; a light chain also says which family numbers it (`kappa`, `lambda`).
pub fn set(
    ws: &Workspace,
    name: &str,
    chain: Option<String>,
    via: Option<String>,
    sequence: Option<String>,
) -> Result<ViewerResponse, DispatchError> {
    let name = name.trim();
    if name.is_empty() {
        return Err(invalid("a reference needs a name"));
    }
    let (mut refs, _) = load(ws)?;
    let at = refs.iter().position(|r| r.name == name);
    let chain = chain
        .as_deref()
        .map(|c| seqforge_bio::AntibodyChain::parse(c).ok_or_else(|| invalid(format!("--chain: {c:?} is not heavy or light"))))
        .transpose()?;
    let via = via
        .as_deref()
        .map(|v| ConstantVia::parse(v).ok_or_else(|| invalid(format!("--via: {v:?} is not heavy, kappa, lambda or none"))))
        .transpose()?;
    let row = match at {
        Some(i) => {
            let cur = &refs[i];
            ConstantReference {
                name: name.to_string(),
                chain: chain.unwrap_or(cur.chain),
                via: via.unwrap_or(cur.via),
                sequence: sequence.unwrap_or_else(|| cur.sequence.clone()),
            }
        }
        None => {
            let (Some(chain), Some(sequence)) = (chain, sequence) else {
                return Err(invalid(format!("{name:?} is a new reference: give it a --chain and a --sequence")));
            };
            let via = match (via, chain) {
                (Some(v), _) => v,
                (None, seqforge_bio::AntibodyChain::Heavy) => ConstantVia::Heavy,
                (None, seqforge_bio::AntibodyChain::Light) => {
                    return Err(invalid("a light-chain reference needs --via kappa or lambda (the family that numbers it)"));
                }
            };
            ConstantReference { name: name.to_string(), chain, via, sequence }
        }
    };
    // The same checks a table gets when it is read (letters only, long enough...).
    let text = seqforge_bio::constant_references_to_csv(std::slice::from_ref(&row));
    let row = seqforge_bio::parse_constant_references(&text).map_err(invalid)?.remove(0);
    match at {
        Some(i) => refs[i] = row,
        None => refs.push(row),
    }
    save(ws, &refs)
}

/// `constant-reference-remove`.
pub fn remove(ws: &Workspace, name: &str) -> Result<ViewerResponse, DispatchError> {
    let name = name.trim();
    if DEFINING.contains(&name) {
        return Err(invalid(format!("{name} gives the numbers to the others and cannot be removed")));
    }
    let (mut refs, _) = load(ws)?;
    let before = refs.len();
    refs.retain(|r| r.name != name);
    if refs.len() == before {
        return Err(invalid(format!("no reference named {name:?}")));
    }
    save(ws, &refs)
}

/// `constant-references-reset`: the shipped table back.
pub fn reset(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    if let Some(p) = user_path(ws).filter(|p| p.exists()) {
        std::fs::remove_file(&p).map_err(|e| invalid(format!("{}: {e}", p.display())))?;
    }
    sync(ws)?;
    Ok(response(&seqforge_bio::builtin_constant_references(), false))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::ViewerRequest;

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn set_req(name: &str, chain: Option<&str>, via: Option<&str>, seq: Option<&str>) -> ViewerRequest {
        ViewerRequest::ConstantReferenceSet {
            name: name.into(),
            chain: chain.map(str::to_string),
            via: via.map(str::to_string),
            sequence: seq.map(str::to_string),
        }
    }

    fn refs_of(r: ViewerResponse) -> (Vec<ConstantReferenceInfo>, bool) {
        let ViewerResponse::ConstantReferences { references, user_table } = r else { panic!() };
        (references, user_table)
    }

    /// A made-up rat IgG1: the mouse IgG1 constant region with a few residues changed.
    fn rat_like() -> String {
        seqforge_bio::constant_reference("mouse IgG1").unwrap().replacen("KPCICT", "KPCPCT", 1).replacen("DISKDD", "DVSKDD", 1)
    }

    #[test]
    fn the_table_is_listed_added_edited_removed_and_reset_by_verbs() {
        let dir = std::env::temp_dir().join(format!("seqforge-refs-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let mut ws = Workspace::default();
        // Readable with no config location, but not changeable.
        let (shipped, user) = refs_of(run(&mut ws, ViewerRequest::ConstantReferences).unwrap());
        assert!(!user && shipped.len() == 11 && shipped.iter().any(|r| r.name == "mouse IgG1"));
        assert!(run(&mut ws, set_req("rat IgG1", Some("heavy"), None, Some(&rat_like()))).is_err());
        ws.set_config_dir(Some(dir.clone()));

        // Bad input changes nothing.
        let seq = rat_like();
        for req in [
            set_req("", Some("heavy"), None, Some(&seq)),
            set_req("rat IgG1", None, None, None),
            set_req("rat IgG1", Some("heavy"), None, None),
            set_req("rat IgG1", Some("sideways"), None, Some(&seq)),
            set_req("rat kappa", Some("light"), None, Some(&seq)),
            set_req("rat IgG1", Some("heavy"), Some("mu"), Some(&seq)),
            set_req("rat IgG1", Some("heavy"), None, Some("ACDE")),
            set_req("rat IgG1", Some("heavy"), None, Some("MKT123")),
            ViewerRequest::ConstantReferenceRemove { name: "human IgG1".into() },
            ViewerRequest::ConstantReferenceRemove { name: "no such".into() },
        ] {
            assert!(run(&mut ws, req).is_err());
        }
        // The table is one whole file, written on first use; refused edits leave it alone.
        let whole = std::fs::read_to_string(dir.join("constant_references.csv")).unwrap();
        assert!(whole.starts_with("name,chain,via,sequence") && whole.contains("mouse IgG1"));

        // Add a rat IgG1: it is listed, kept in the table and found by the numbering.
        let (refs, user) = refs_of(run(&mut ws, set_req("rat IgG1", Some("heavy"), None, Some(&seq))).unwrap());
        assert!(user && refs.len() == 12);
        let rat = refs.iter().find(|r| r.name == "rat IgG1").unwrap();
        assert_eq!((rat.chain.as_str(), rat.via.as_str()), ("heavy", "heavy"));
        let (all, _) = load(&ws).unwrap();
        let st = seqforge_bio::number_eu_with(&all, seq.as_bytes()).unwrap();
        assert_eq!(st[0].reference, "rat IgG1", "a chain is matched to its own reference");
        assert!(st[0].numbered && st[0].residues.iter().all(|r| r.differs.is_none()));
        // Edit its sequence: only what is passed changes.
        let longer = format!("{seq}GK");
        let (refs, _) = refs_of(run(&mut ws, set_req("rat IgG1", None, None, Some(&longer))).unwrap());
        let rat = refs.iter().find(|r| r.name == "rat IgG1").unwrap();
        assert_eq!((rat.chain.as_str(), rat.sequence.as_str()), ("heavy", longer.as_str()));
        // A light chain is numbered through the family it names.
        let kappa = seqforge_bio::constant_reference("mouse kappa").unwrap();
        run(&mut ws, set_req("rat kappa", Some("light"), Some("kappa"), Some(&kappa))).unwrap();

        // Remove and reset.
        let (refs, _) = refs_of(run(&mut ws, ViewerRequest::ConstantReferenceRemove { name: "rat kappa".into() }).unwrap());
        assert!(refs.iter().all(|r| r.name != "rat kappa"));
        let (refs, user) = refs_of(run(&mut ws, ViewerRequest::ConstantReferencesReset).unwrap());
        assert!(!user && refs.len() == 11);
        assert!(dir.join("constant_references.csv").exists(), "a reset writes the shipped table again");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_table_in_force_is_what_numbering_finds_things_by() {
        // The set is put in force by `sync`, and a different set is a different answer.
        let seq = rat_like();
        let before = seqforge_bio::number_eu_with(&seqforge_bio::builtin_constant_references(), seq.as_bytes()).unwrap();
        assert_eq!(before[0].reference, "mouse IgG1", "without a rat reference it is the closest one");
        let mut with_rat = seqforge_bio::builtin_constant_references();
        with_rat.push(ConstantReference {
            name: "rat IgG1".into(),
            chain: seqforge_bio::AntibodyChain::Heavy,
            sequence: seq.clone(),
            via: ConstantVia::Heavy,
        });
        let after = seqforge_bio::number_eu_with(&with_rat, seq.as_bytes()).unwrap();
        assert_eq!(after[0].reference, "rat IgG1");
        // A table missing the reference its rows are numbered through is refused.
        let mut broken = seqforge_bio::builtin_constant_references();
        broken.retain(|r| r.name != "human IgG1");
        assert!(seqforge_bio::number_eu_with(&broken, seq.as_bytes()).unwrap_err().contains("human IgG1"));
    }
}
