//! The peptide library's two table files in the data folder: `peptide_residues.csv` (the residues,
//! natural and not) and `peptide_groups.csv` (modifications, end groups and branch pieces). Plain
//! editable CSV like every settings table (see [`crate::tables`]); the shipped tables live in
//! `seqforge_bio::PeptideLibrary::builtin`.

use std::path::{Path, PathBuf};

use seqforge_bio::PeptideLibrary;
use seqforge_core::DispatchError;

/// The residue table's file in `dir`.
pub fn residues_path(dir: &Path) -> PathBuf {
    dir.join("peptide_residues.csv")
}

/// The group table's file in `dir`.
pub fn groups_path(dir: &Path) -> PathBuf {
    dir.join("peptide_groups.csv")
}

/// The shipped tables as CSV text: `(residues, groups)`.
pub fn defaults_csv() -> (String, String) {
    let lib = PeptideLibrary::builtin();
    (lib.residues_csv(), lib.groups_csv())
}

/// The two files' text `(residues, groups)`, each written from the shipped table first when
/// missing; an existing file is returned as it is.
pub fn sync_files(dir: &Path) -> Result<(String, String), DispatchError> {
    let (r, g) = defaults_csv();
    Ok((crate::tables::sync(&residues_path(dir), &r)?, crate::tables::sync(&groups_path(dir), &g)?))
}

/// The library the files in `dir` hold (the shipped one, with the reason as a warning, when they
/// cannot be read or written).
pub fn load(dir: &Path) -> (PeptideLibrary, Vec<String>) {
    match sync_files(dir) {
        Ok((r, g)) => PeptideLibrary::from_csv(&r, &g),
        Err(e) => (PeptideLibrary::builtin(), vec![e.to_string()]),
    }
}

/// Write both tables as the editor left them.
pub fn save_files(dir: &Path, lib: &PeptideLibrary) -> Result<(), DispatchError> {
    crate::tables::save(&residues_path(dir), &lib.residues_csv())?;
    crate::tables::save(&groups_path(dir), &lib.groups_csv())?;
    Ok(())
}

/// Put the residue file back to the shipped table.
pub fn restore_residues(dir: &Path) -> Result<PathBuf, DispatchError> {
    let path = residues_path(dir);
    crate::tables::restore(&path, &defaults_csv().0)?;
    Ok(path)
}

/// Put the group file back to the shipped table.
pub fn restore_groups(dir: &Path) -> Result<PathBuf, DispatchError> {
    let path = groups_path(dir);
    crate::tables::restore(&path, &defaults_csv().1)?;
    Ok(path)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_files_are_written_once_edited_freely_and_restored_one_at_a_time() {
        let dir = std::env::temp_dir().join(format!("seqforge-peptide-tables-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        let (lib, warnings) = load(&dir);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert!(residues_path(&dir).exists() && groups_path(&dir).exists());
        // Take a residue out of the file: it stays out.
        let (shipped_res, shipped_grp) = defaults_csv();
        let cut: String = shipped_res.lines().filter(|l| !l.starts_with("Aib,")).map(|l| format!("{l}\n")).collect();
        std::fs::write(residues_path(&dir), &cut).unwrap();
        let (lib2, _) = load(&dir);
        assert!(lib.residue("Aib").is_some() && lib2.residue("Aib").is_none());
        // Restoring the residues leaves the group file alone.
        std::fs::write(groups_path(&dir), "name,kind,formula,note,genscript\n").unwrap();
        restore_residues(&dir).unwrap();
        assert_eq!(std::fs::read_to_string(residues_path(&dir)).unwrap(), shipped_res);
        assert_eq!(std::fs::read_to_string(groups_path(&dir)).unwrap(), "name,kind,formula,note,genscript\n");
        restore_groups(&dir).unwrap();
        assert_eq!(std::fs::read_to_string(groups_path(&dir)).unwrap(), shipped_grp);
        let _ = std::fs::remove_dir_all(&dir);
    }
}
