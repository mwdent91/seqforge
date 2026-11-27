//! The settings tables as files in the install directory.
//!
//! Every table (liability rules, motif rules, the Fc mutation tables, the reference constant
//! regions, the peptide library, the feature kinds, the common features and primers) is one plain
//! CSV file in [`data_dir`], fully editable: the program never changes a row of an existing file on
//! its own. A missing file is written from the table the code ships ([`sync`]); the user can put a
//! file back to that shipped table with [`restore`] (Settings → Restore Defaults).

use std::path::{Path, PathBuf};

use seqforge_core::DispatchError;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// Where the table files live: `SEQFORGE_DATA_DIR` when set, else the `data` folder beside the
/// program.
pub fn data_dir() -> PathBuf {
    if let Some(dir) = std::env::var_os("SEQFORGE_DATA_DIR").filter(|d| !d.is_empty()) {
        return PathBuf::from(dir);
    }
    std::env::current_exe()
        .ok()
        .and_then(|exe| exe.parent().map(|p| p.join("data")))
        .unwrap_or_else(|| PathBuf::from("data"))
}

fn write(path: &Path, text: &str) -> Result<(), DispatchError> {
    if let Some(dir) = path.parent() {
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    }
    std::fs::write(path, text).map_err(|e| invalid(format!("{}: {e}", path.display())))
}

/// The table in the file at `path` as CSV text. An existing file is returned as it is, never
/// touched. A missing file is created first: from the user's rows in the older per-user copy (in
/// the config folder) when this is the real data directory and there is one, else from `shipped`.
pub fn sync(path: &Path, shipped: &str) -> Result<String, DispatchError> {
    match std::fs::read_to_string(path) {
        Ok(t) => Ok(t),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => {
            let text = legacy_rows(path, &data_dir(), &crate::config_dir(), shipped).unwrap_or_else(|| shipped.to_string());
            write(path, &text)?;
            Ok(text)
        }
        Err(e) => Err(invalid(format!("{}: {e}", path.display()))),
    }
}

/// The shipped table with the user's older per-user copy of it (same file name in the config
/// folder) applied: its rows replace the shipped rows with the same key (the first column, and the
/// `kind` column when there is one), the others are added, and a row marked `removed` takes the
/// shipped one out. For the real data directory only; `None` when there is no such copy, or `path`
/// is somewhere else (a test's folder).
fn legacy_rows(path: &Path, data: &Path, config: &Path, shipped: &str) -> Option<String> {
    if path.parent()? != data {
        return None;
    }
    let old = config.join(path.file_name()?);
    let old_rows = seqforge_bio::parse_csv_rows(&std::fs::read_to_string(old).ok()?).ok()?;
    let base_rows = seqforge_bio::parse_csv_rows(shipped).ok()?;
    let mut old_it = old_rows.into_iter();
    let old_header = old_it.next()?;
    let mut base_it = base_rows.into_iter();
    let header = base_it.next()?;
    let lower = |h: &[String]| h.iter().map(|c| c.trim().to_ascii_lowercase()).collect::<Vec<_>>();
    let (old_l, head_l) = (lower(&old_header), lower(&header));
    let flag = |r: &[String], c: Option<usize>| c.and_then(|c| r.get(c)).is_some_and(|f| matches!(f.trim().to_ascii_lowercase().as_str(), "1" | "true" | "yes" | "x"));
    let removed = old_l.iter().position(|h| h == "removed");
    // A row in the shipped table's columns, from a row in the old file's.
    let convert = |r: &[String]| -> Vec<String> {
        head_l.iter().map(|h| old_l.iter().position(|o| o == h).and_then(|c| r.get(c)).cloned().unwrap_or_default()).collect()
    };
    let key_cols: Vec<usize> = std::iter::once(0).chain(head_l.iter().position(|h| h == "kind")).collect();
    let key = |r: &[String]| key_cols.iter().map(|c| r.get(*c).map_or(String::new(), |s| s.trim().to_ascii_lowercase())).collect::<Vec<_>>();
    let mut rows: Vec<Vec<String>> = base_it.collect();
    for r in old_it {
        let r2 = convert(&r);
        let k = key(&r2);
        let at = rows.iter().position(|x| key(x) == k);
        if flag(&r, removed) {
            if let Some(i) = at {
                rows.remove(i);
            }
        } else if let Some(i) = at {
            // An edit keeps what the old row left empty from the shipped one.
            for (c, v) in r2.into_iter().enumerate() {
                if !v.trim().is_empty() {
                    rows[i][c] = v;
                }
            }
        } else {
            rows.push(r2);
        }
    }
    let cell = |s: &str| if s.contains([',', '"', '\n', '\r']) { format!("\"{}\"", s.replace('"', "\"\"")) } else { s.to_string() };
    let line = |r: &[String]| r.iter().map(|c| cell(c)).collect::<Vec<_>>().join(",") + "\n";
    let mut out = line(&header);
    for r in &rows {
        out.push_str(&line(r));
    }
    Some(out)
}

/// Write the table `text` (as the editor or a verb left it) to `path`, as it is. Returns the text.
pub fn save(path: &Path, text: &str) -> Result<String, DispatchError> {
    write(path, text)?;
    Ok(text.to_string())
}

/// Put the file at `path` back to the table the code ships: it is rewritten from `shipped`, every
/// row the user added, changed or removed undone.
pub fn restore(path: &Path, shipped: &str) -> Result<(), DispatchError> {
    write(path, shipped)
}

#[cfg(test)]
mod tests {
    use super::*;

    const SHIPPED: &str = "id,class
a,X
b,Y
";

    fn dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("seqforge-tables-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        d
    }

    #[test]
    fn a_missing_file_is_created_and_an_existing_one_is_never_touched() {
        let d = dir("sync");
        let p = d.join("t.csv");
        assert_eq!(sync(&p, SHIPPED).unwrap(), SHIPPED);
        assert_eq!(std::fs::read_to_string(&p).unwrap(), SHIPPED);
        // The user deletes a shipped row and adds their own: it stays that way.
        std::fs::write(&p, "id,class
own,Z
").unwrap();
        assert_eq!(sync(&p, SHIPPED).unwrap(), "id,class
own,Z
");
        assert_eq!(std::fs::read_to_string(&p).unwrap(), "id,class
own,Z
");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn save_writes_what_it_is_given_and_restore_puts_the_shipped_table_back() {
        let d = dir("save");
        let p = d.join("t.csv");
        assert_eq!(save(&p, "id,class
only,Q
").unwrap(), "id,class
only,Q
");
        assert_eq!(std::fs::read_to_string(&p).unwrap(), "id,class
only,Q
", "no row is added back");
        restore(&p, SHIPPED).unwrap();
        assert_eq!(std::fs::read_to_string(&p).unwrap(), SHIPPED);
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn the_first_file_in_the_data_dir_brings_the_users_old_rows_along() {
        let d = dir("legacy");
        let (data, config) = (d.join("data"), d.join("config"));
        std::fs::create_dir_all(&config).unwrap();
        // An old overlay file: an own row, an edit of a shipped row, a removed shipped row, and a
        // system column.
        std::fs::write(config.join("t.csv"), "id,class,removed,system
own,Z,,
b,Y2,,1
a,,1,
").unwrap();
        let p = data.join("t.csv");
        let old = legacy_rows(&p, &data, &config, "id,class
a,X
b,Y
c,W
").unwrap();
        assert_eq!(old, "id,class
b,Y2
c,W
own,Z
");
        assert!(legacy_rows(&d.join("elsewhere").join("t.csv"), &data, &config, SHIPPED).is_none(), "only the data directory migrates");
        let _ = std::fs::remove_dir_all(&d);
    }
}
