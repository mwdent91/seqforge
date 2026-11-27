//! The feature-kinds table: the one registry of what kinds of feature exist.
//!
//! A feature's kind is the GenBank feature key stored verbatim on it
//! (`Feature.raw_kind`: `CDS`, `promoter`, `rep_origin`, …). This table says what
//! each key means to SeqForge: its display **name**, its default **color** (one
//! for dark themes, one for light), and whether its features are **translated**
//! under their bar. Nothing else decides those things — not the theme files, not
//! a hard-coded enum — so adding a row here is all it takes to give a new kind a
//! name, a color and (if it is coding) a translation lane.
//!
//! ## The file
//!
//! `feature_kinds.csv` in the install directory's data folder, written from the shipped defaults
//! (`defaults/feature_kinds.csv`) when missing: `key, name, color, color_light, translates`. It is
//! entirely the user's to edit — in the dialog, with the `feature-kind*` verbs, or by hand — and
//! Settings → Restore Defaults puts the shipped table back.

use std::path::{Path, PathBuf};

use seqforge_core::{
    DispatchError, FeatureKindInfo, ViewerResponse, format_rgb_hex, parse_rgb_hex,
};

use crate::workspace::Workspace;

/// The shipped table.
const DEFAULTS_CSV: &str = include_str!("defaults/feature_kinds.csv");

/// Where the table lives: `feature_kinds.csv` in the install directory's data folder.
pub fn default_path() -> PathBuf {
    crate::tables::data_dir().join("feature_kinds.csv")
}

/// The key whose color stands in for a kind the table does not list.
pub const FALLBACK_KEY: &str = "misc_feature";

/// One row of the table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KindDef {
    /// GenBank feature key, stored verbatim on a feature.
    pub key: String,
    /// Display name.
    pub name: String,
    /// Default color on dark themes, `#RRGGBB`.
    pub color: String,
    /// Default color on light themes; empty = same as `color`.
    pub color_light: String,
    /// Features of this kind are translated under their bar.
    pub translates: bool,
}

impl KindDef {
    fn info(&self) -> FeatureKindInfo {
        FeatureKindInfo {
            key: self.key.clone(),
            name: self.name.clone(),
            color: self.color.clone(),
            color_light: self.color_light.clone(),
            translates: self.translates,
        }
    }

    /// The color for a dark (`light = false`) or light theme.
    pub fn rgb(&self, light: bool) -> [u8; 3] {
        let pick = if light && !self.color_light.is_empty() {
            &self.color_light
        } else {
            &self.color
        };
        parse_rgb_hex(pick).unwrap_or([0xBD, 0xC3, 0xC7])
    }
}

/// The whole table.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct KindTable {
    pub kinds: Vec<KindDef>,
}

impl Default for KindTable {
    fn default() -> Self {
        Self::builtin()
    }
}

fn parse_bool(s: &str) -> Option<bool> {
    match s.trim().to_ascii_lowercase().as_str() {
        "true" | "yes" | "1" => Some(true),
        "false" | "no" | "0" | "" => Some(false),
        _ => None,
    }
}

/// Normalize a color cell to `#RRGGBB`; `None` if it is not one.
fn norm_color(s: &str) -> Option<String> {
    parse_rgb_hex(s.trim()).map(|c| format_rgb_hex(c).to_uppercase())
}

impl KindTable {
    /// The shipped table.
    pub fn builtin() -> Self {
        let (t, w) = Self::parse(DEFAULTS_CSV);
        debug_assert!(w.is_empty(), "shipped feature_kinds.csv: {w:?}");
        t
    }

    /// The shipped table as CSV text.
    pub fn defaults_csv() -> &'static str {
        DEFAULTS_CSV
    }

    /// Parse a table. Bad rows are skipped and reported.
    pub fn parse(text: &str) -> (Self, Vec<String>) {
        let mut warnings = Vec::new();
        let rows = match seqforge_bio::parse_csv_rows(text) {
            Ok(r) => r,
            Err(e) => return (Self { kinds: Vec::new() }, vec![e]),
        };
        let mut it = rows.into_iter();
        let Some(header) = it.next() else {
            return (Self { kinds: Vec::new() }, Vec::new());
        };
        let col = |n: &str| header.iter().position(|h| h.trim().eq_ignore_ascii_case(n));
        let (Some(c_key), Some(c_name), Some(c_color)) = (col("key"), col("name"), col("color"))
        else {
            return (
                Self { kinds: Vec::new() },
                vec!["header must include key, name and color columns".to_string()],
            );
        };
        let (c_light, c_tr) = (col("color_light"), col("translates"));

        let mut kinds: Vec<KindDef> = Vec::new();
        for (i, row) in it.enumerate() {
            let line = i + 2;
            if row.iter().all(|c| c.trim().is_empty()) {
                continue;
            }
            let get = |c: usize| row.get(c).map(|s| s.trim().to_string()).unwrap_or_default();
            let key = get(c_key);
            if key.is_empty() {
                warnings.push(format!("row {line}: missing key"));
                continue;
            }
            if let Err(e) = validate_key(&key) {
                warnings.push(format!("row {line}: {e}"));
                continue;
            }
            if kinds.iter().any(|k| k.key.eq_ignore_ascii_case(&key)) {
                warnings.push(format!(
                    "row {line}: {key:?} appears twice; the first is kept"
                ));
                continue;
            }
            let Some(color) = norm_color(&get(c_color)) else {
                warnings.push(format!("row {line} ({key}): color must be #RRGGBB"));
                continue;
            };
            let color_light = match c_light.map(get).filter(|s| !s.is_empty()) {
                None => String::new(),
                Some(s) => match norm_color(&s) {
                    Some(c) => c,
                    None => {
                        warnings.push(format!("row {line} ({key}): light color must be #RRGGBB"));
                        String::new()
                    }
                },
            };
            let name = get(c_name);
            kinds.push(KindDef {
                name: if name.is_empty() { key.clone() } else { name },
                key,
                color,
                color_light,
                translates: c_tr.map(get).and_then(|s| parse_bool(&s)).unwrap_or(false),
            });
        }
        (Self { kinds }, warnings)
    }

    /// Serialize, header first.
    pub fn to_csv(&self) -> String {
        let mut out = String::from("key,name,color,color_light,translates\n");
        for k in &self.kinds {
            let cells = [
                k.key.as_str(),
                k.name.as_str(),
                k.color.as_str(),
                k.color_light.as_str(),
                if k.translates { "true" } else { "false" },
            ];
            let line: Vec<String> = cells.iter().map(|c| seqforge_bio::csv_cell(c)).collect();
            out.push_str(&line.join(","));
            out.push('\n');
        }
        out
    }

    /// Read the table at `path`: a missing file is first written from the shipped table. The
    /// file is never changed here; a row that cannot be read is skipped and comes back as a
    /// warning. A file that is not this table at all (no key column) leaves the shipped table in
    /// force, with the reason as a warning.
    pub fn load_or_seed(path: &Path) -> (Self, Vec<String>) {
        let text = match crate::tables::sync(path, DEFAULTS_CSV) {
            Ok(t) => t,
            Err(e) => return (Self::builtin(), vec![e.to_string()]),
        };
        let (table, w) = Self::parse(&text);
        let warnings: Vec<String> = w.into_iter().map(|w| format!("feature_kinds.csv: {w}")).collect();
        if table.kinds.is_empty() && !warnings.is_empty() {
            return (Self::builtin(), warnings);
        }
        (table, warnings)
    }

    /// Write the table to `path` (creating the folder), as it is.
    pub fn save(&self, path: &Path) -> Result<(), String> {
        crate::tables::save(path, &self.to_csv())
            .map(|_| ())
            .map_err(|e| e.to_string())
    }

    /// The row for `key` (case-insensitive).
    pub fn get(&self, key: &str) -> Option<&KindDef> {
        self.kinds.iter().find(|k| k.key.eq_ignore_ascii_case(key))
    }

    /// The default color of a feature kind, falling back to the color of
    /// [`FALLBACK_KEY`] for a kind the table does not list.
    pub fn rgb(&self, key: &str, light: bool) -> [u8; 3] {
        self.get(key)
            .or_else(|| self.get(FALLBACK_KEY))
            .map_or([0xBD, 0xC3, 0xC7], |k| k.rgb(light))
    }

    /// Whether features of this kind are translated under their bar.
    pub fn translates(&self, key: &str) -> bool {
        self.get(key).is_some_and(|k| k.translates)
    }

    /// Display name of a kind (the key itself when unlisted).
    pub fn name<'a>(&'a self, key: &'a str) -> &'a str {
        self.get(key).map_or(key, |k| k.name.as_str())
    }

    /// The keys of every translating kind.
    pub fn translating_keys(&self) -> Vec<String> {
        self.kinds
            .iter()
            .filter(|k| k.translates)
            .map(|k| k.key.clone())
            .collect()
    }
}

/// The protein feature kinds the shipped table carries (UniProt-style types).
pub const PROTEIN_KEYS: &[&str] = &[
    "domain",
    "region",
    "motif",
    "repeat",
    "zinc_finger",
    "dna_binding",
    "coiled_coil",
    "compositional_bias",
    "transmembrane",
    "intramembrane",
    "topo_domain",
    "signal",
    "transit_peptide",
    "propeptide",
    "chain",
    "peptide",
    "protein",
    "active_site",
    "binding_site",
    "site",
    "mod_res",
    "carbohyd",
    "lipid",
    "disulfide",
    "bond",
    "cross_link",
    "init_met",
    "variant",
    "mutagen",
    "helix",
    "strand",
    "turn",
];

/// A key is a GenBank feature key: letters, digits and `_ ' -`, no spaces.
pub fn validate_key(key: &str) -> Result<(), String> {
    if key.is_empty() {
        return Err("key is empty".to_string());
    }
    if key
        .chars()
        .all(|c| c.is_ascii_alphanumeric() || matches!(c, '_' | '\'' | '-'))
    {
        Ok(())
    } else {
        Err(format!(
            "key {key:?} must be a GenBank feature key: letters, digits, _ ' - and no spaces"
        ))
    }
}

// ── Verbs ─────────────────────────────────────────────────────────────────────

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

fn path(ws: &Workspace) -> Result<PathBuf, DispatchError> {
    ws.feature_kinds_path()
        .map(Path::to_path_buf)
        .ok_or_else(|| invalid("no feature-kinds location is configured for this workspace"))
}

fn response(t: &KindTable, warnings: Vec<String>) -> ViewerResponse {
    ViewerResponse::FeatureKinds {
        count: t.kinds.len(),
        kinds: t.kinds.iter().map(KindDef::info).collect(),
        warnings,
    }
}

/// The table for a workspace: its file, or the shipped table when no location is configured.
fn load(ws: &Workspace) -> (KindTable, Vec<String>) {
    match ws.feature_kinds_path() {
        Some(p) => KindTable::load_or_seed(p),
        None => (KindTable::builtin(), Vec::new()),
    }
}

/// `feature-kinds`.
pub fn list(ws: &Workspace) -> ViewerResponse {
    let (t, w) = load(ws);
    response(&t, w)
}

/// Fields of a `feature-kind-set` request.
pub struct KindEdit {
    pub key: String,
    pub name: Option<String>,
    pub color: Option<String>,
    pub color_light: Option<String>,
    pub translates: Option<bool>,
}

/// `feature-kind-set`: add a kind, or edit one.
pub fn set(ws: &Workspace, e: KindEdit) -> Result<ViewerResponse, DispatchError> {
    let p = path(ws)?;
    let (mut t, w) = KindTable::load_or_seed(&p);
    let key = e.key.trim();
    validate_key(key).map_err(invalid)?;
    let color = e
        .color
        .as_deref()
        .map(|c| norm_color(c).ok_or_else(|| invalid(format!("color {c:?} must be #RRGGBB"))))
        .transpose()?;
    // An empty light color clears it back to "same as the dark color".
    let color_light = e
        .color_light
        .as_deref()
        .map(|c| {
            if c.trim().is_empty() || c.trim().eq_ignore_ascii_case("none") {
                Ok(String::new())
            } else {
                norm_color(c).ok_or_else(|| invalid(format!("light color {c:?} must be #RRGGBB")))
            }
        })
        .transpose()?;
    let name = e.name.as_deref().map(str::trim);

    match t.kinds.iter().position(|k| k.key.eq_ignore_ascii_case(key)) {
        Some(i) => {
            let k = &mut t.kinds[i];
            if let Some(n) = name {
                if n.is_empty() {
                    return Err(invalid("name is empty"));
                }
                k.name = n.to_string();
            }
            if let Some(c) = color {
                k.color = c;
            }
            if let Some(c) = color_light {
                k.color_light = c;
            }
            if let Some(v) = e.translates {
                k.translates = v;
            }
        }
        None => {
            let name = name
                .filter(|n| !n.is_empty())
                .ok_or_else(|| invalid("a new kind needs a --name"))?;
            t.kinds.push(KindDef {
                key: key.to_string(),
                name: name.to_string(),
                color: color.unwrap_or_else(|| "#BDC3C7".to_string()),
                color_light: color_light.unwrap_or_default(),
                translates: e.translates.unwrap_or(false),
            });
        }
    }
    t.save(&p).map_err(invalid)?;
    let k = t.get(key).expect("just written").info();
    Ok(ViewerResponse::FeatureKinds {
        count: 1,
        kinds: vec![k],
        warnings: w,
    })
}

/// `feature-kind-remove`: drop a kind. Features that carry it keep their
/// key and draw in the fallback color.
pub fn remove(ws: &Workspace, key: &str) -> Result<ViewerResponse, DispatchError> {
    let p = path(ws)?;
    let (mut t, _) = KindTable::load_or_seed(&p);
    let key = key.trim();
    let before = t.kinds.len();
    t.kinds.retain(|k| !k.key.eq_ignore_ascii_case(key));
    if t.kinds.len() == before {
        return Err(invalid(format!("no feature kind {key:?}")));
    }
    t.save(&p).map_err(invalid)?;
    Ok(ViewerResponse::Ok)
}

/// `feature-kinds-reset`: restore the shipped table.
pub fn reset(ws: &Workspace) -> Result<ViewerResponse, DispatchError> {
    let p = path(ws)?;
    crate::tables::restore(&p, DEFAULTS_CSV)?;
    let (t, w) = KindTable::load_or_seed(&p);
    Ok(response(&t, w))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::ViewerRequest;

    fn temp(tag: &str) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("seqforge-fk-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        dir.join("feature_kinds.csv")
    }

    fn ws(path: Option<PathBuf>) -> Workspace {
        let mut w = Workspace::default();
        w.set_feature_kinds_path(path);
        w
    }

    fn run(w: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(w, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn set_req(key: &str) -> ViewerRequest {
        ViewerRequest::FeatureKindSet {
            key: key.into(),
            name: None,
            color: None,
            color_light: None,
            translates: None,
        }
    }

    #[test]
    fn the_shipped_table_is_clean_and_complete() {
        let (t, w) = KindTable::parse(DEFAULTS_CSV);
        assert!(w.is_empty(), "{w:?}");
        assert!(t.get("CDS").is_some_and(|k| k.name == "CDS" && k.translates));
        assert!(!KindTable::defaults_csv().lines().next().unwrap().contains("system"));
        // Every kind the common-features library uses has a row.
        for f in seqforge_bio::builtin_features() {
            assert!(t.get(&f.kind).is_some(), "no kind row for {}", f.kind);
        }
        assert_eq!(KindTable::builtin(), t);
    }

    #[test]
    fn a_missing_file_is_written_and_an_edited_one_is_left_alone() {
        let p = temp("heal");
        let (t, w) = KindTable::load_or_seed(&p);
        assert!(w.is_empty() && p.exists(), "{w:?}");
        assert_eq!(t, KindTable::builtin());

        // Someone deletes the shipped rows and breaks another: what is readable is what there is.
        let text = "key,name,color,color_light,translates\n\
                    promoter,Promoter,#F1C40F,,false\n\
                    broken,Broken,notacolour,,false\n\
                    mine,Mine,#010203,,false\n";
        std::fs::write(&p, text).unwrap();
        let (t, w) = KindTable::load_or_seed(&p);
        assert_eq!(w.len(), 1, "{w:?}");
        let keys: Vec<&str> = t.kinds.iter().map(|k| k.key.as_str()).collect();
        assert_eq!(keys, ["promoter", "mine"]);
        assert_eq!(std::fs::read_to_string(&p).unwrap(), text, "the file is not touched");
        let _ = std::fs::remove_dir_all(p.parent().unwrap());
    }

    #[test]
    fn unknown_kinds_fall_back_and_colours_follow_the_theme_brightness() {
        let t = KindTable::builtin();
        assert_eq!(t.rgb("promoter", false), [0xF1, 0xC4, 0x0F]);
        assert_eq!(t.rgb("promoter", true), [0xD4, 0xA6, 0x0A]);
        assert_eq!(t.rgb("no_such_kind", false), t.rgb("misc_feature", false));
        assert!(t.translates("CDS") && !t.translates("promoter") && !t.translates("nope"));
        assert_eq!(t.name("promoter"), "Promoter");
        assert_eq!(t.name("nope"), "nope");
        // Blank light color = same as dark.
        let (t2, _) = KindTable::parse("key,name,color\nx,X,#102030\n");
        assert_eq!(t2.rgb("x", true), t2.rgb("x", false));
    }

    #[test]
    fn verbs_add_edit_and_remove_any_kind() {
        let p = temp("verbs");
        let mut w = ws(Some(p.clone()));

        // A new kind needs a name; then it is listed, editable, removable.
        assert!(run(&mut w, set_req("mat_peptide")).is_err());
        run(
            &mut w,
            ViewerRequest::FeatureKindSet {
                key: "mat_peptide".into(),
                name: Some("Mature peptide".into()),
                color: Some("#00ff00".into()),
                color_light: None,
                translates: Some(true),
            },
        )
        .unwrap();
        let ViewerResponse::FeatureKinds { kinds, .. } =
            run(&mut w, ViewerRequest::FeatureKinds).unwrap()
        else {
            panic!()
        };
        let k = kinds.iter().find(|k| k.key == "mat_peptide").unwrap();
        assert_eq!(
            (k.color.as_str(), k.translates),
            ("#00FF00", true)
        );

        let mut edit = set_req("MAT_PEPTIDE");
        if let ViewerRequest::FeatureKindSet {
            name, color_light, ..
        } = &mut edit
        {
            *name = Some("Mature chain".into());
            *color_light = Some("#008800".into());
        }
        run(&mut w, edit).unwrap();
        let (t, _) = KindTable::load_or_seed(&p);
        let k = t.get("mat_peptide").unwrap();
        assert_eq!(
            (k.name.as_str(), k.color_light.as_str()),
            ("Mature chain", "#008800")
        );

        // A shipped kind is edited like any other.
        let mut recolour = set_req("CDS");
        if let ViewerRequest::FeatureKindSet { color, .. } = &mut recolour {
            *color = Some("#abcdef".into());
        }
        run(&mut w, recolour).unwrap();
        assert_eq!(KindTable::load_or_seed(&p).0.rgb("CDS", false), [0xAB, 0xCD, 0xEF]);
        run(&mut w, ViewerRequest::FeatureKindRemove { key: "cds".into() }).unwrap();
        assert!(KindTable::load_or_seed(&p).0.get("CDS").is_none());

        // Bad input changes nothing.
        let mut bad = set_req("promoter");
        if let ViewerRequest::FeatureKindSet { color, .. } = &mut bad {
            *color = Some("green".into());
        }
        assert!(run(&mut w, bad).is_err());
        assert!(run(&mut w, set_req("bad key")).is_err());

        run(
            &mut w,
            ViewerRequest::FeatureKindRemove {
                key: "mat_peptide".into(),
            },
        )
        .unwrap();
        assert!(KindTable::load_or_seed(&p).0.get("mat_peptide").is_none());
        assert!(
            run(
                &mut w,
                ViewerRequest::FeatureKindRemove {
                    key: "mat_peptide".into()
                }
            )
            .is_err()
        );

        // Reset restores the shipped table (CDS comes back).
        run(&mut w, ViewerRequest::FeatureKindsReset).unwrap();
        assert_eq!(KindTable::load_or_seed(&p).0, KindTable::builtin());
        let _ = std::fs::remove_dir_all(p.parent().unwrap());
    }

    #[test]
    fn without_a_location_the_table_is_read_only() {
        let mut w = ws(None);
        let ViewerResponse::FeatureKinds { count, .. } =
            run(&mut w, ViewerRequest::FeatureKinds).unwrap()
        else {
            panic!()
        };
        assert!(count > 0);
        assert!(run(&mut w, set_req("promoter")).is_err());
        assert!(run(&mut w, ViewerRequest::FeatureKindsReset).is_err());
    }
}

#[cfg(test)]
mod protein_kind_tests {
    use super::*;

    #[test]
    fn the_shipped_table_carries_the_uniprot_style_kinds_and_parses_cleanly() {
        let (t, warnings) = KindTable::parse(DEFAULTS_CSV);
        assert!(warnings.is_empty(), "{warnings:?}");
        for key in PROTEIN_KEYS {
            let k = t.get(key).unwrap_or_else(|| panic!("{key} is shipped"));
            assert!(!k.translates, "{key} is a non-translating kind");
        }
        assert!(
            t.get("Domain").is_some(),
            "keys match without regard to case"
        );
        assert!(PROTEIN_KEYS.len() >= 30);
    }

    #[test]
    fn a_deleted_shipped_kind_stays_deleted_until_defaults_are_restored() {
        let dir = std::env::temp_dir().join(format!("seqforge-kinds-p-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let p = dir.join("feature_kinds.csv");
        let whole = KindTable::builtin();
        let mut old = whole.clone();
        old.kinds.retain(|k| !PROTEIN_KEYS.contains(&k.key.as_str()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(&p, old.to_csv()).unwrap();
        let (t, _) = KindTable::load_or_seed(&p);
        assert!(t.get("domain").is_none() && t.get("helix").is_none(), "nothing is put back");
        assert_eq!(t, old);
        crate::tables::restore(&p, KindTable::defaults_csv()).unwrap();
        assert_eq!(KindTable::load_or_seed(&p).0, whole);
        let _ = std::fs::remove_dir_all(dir);
    }
}
