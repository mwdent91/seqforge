//! The CSV tables behind the settings dialogs, as files to open and edit by hand.
//!
//! Each table (the Fc mutation tables, the reference constant regions, the liability rules, the
//! common features and primers, the feature kinds) lives in your config folder as a CSV once you
//! change it; until then the shipped one is in force and there is no file. [`ensure`] makes sure
//! the file exists — writing the table as it is now when there is none, so what opens is what the
//! dialog shows — and returns where it is. The dialogs' **Open CSV** buttons launch it in the
//! user's editor.

use std::path::PathBuf;

use seqforge_core::DispatchError;

use crate::workspace::Workspace;

/// A table that is a CSV file in the config folder.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ConfigCsv {
    /// `fc_mutations.csv`: the known Fc mutations.
    FcMutations,
    /// `fc_mutation_patterns.csv`: the engineering sets.
    FcPatterns,
    /// `fc_mutation_categories.csv`.
    FcCategories,
    /// `constant_references.csv`: the reference constant regions.
    ConstantReferences,
    /// `liability_rules.csv`.
    LiabilityRules,
    /// `motif_rules.csv`.
    MotifRules,
    /// `antibody_regions.csv`: the antibody regions (binding sites by position and/or sequence).
    AntibodyRegions,
    /// `common_features.csv`: your own common features (the shipped ones are not in it).
    CommonFeatures,
    /// `common_primers.csv`: your own common primers (the shipped ones are not in it).
    CommonPrimers,
    /// `feature_kinds.csv`.
    FeatureKinds,
    /// `peptide_residues.csv`: the peptide editor's residues.
    PeptideResidues,
    /// `peptide_groups.csv`: the peptide editor's modifications, end groups and branch pieces.
    PeptideGroups,
}

impl ConfigCsv {
    /// The file's name in the config folder.
    pub fn file_name(self) -> &'static str {
        match self {
            Self::FcMutations => "fc_mutations.csv",
            Self::FcPatterns => "fc_mutation_patterns.csv",
            Self::FcCategories => "fc_mutation_categories.csv",
            Self::ConstantReferences => "constant_references.csv",
            Self::LiabilityRules => "liability_rules.csv",
            Self::MotifRules => "motif_rules.csv",
            Self::AntibodyRegions => "antibody_regions.csv",
            Self::CommonFeatures => "common_features.csv",
            Self::CommonPrimers => "common_primers.csv",
            Self::FeatureKinds => "feature_kinds.csv",
            Self::PeptideResidues => "peptide_residues.csv",
            Self::PeptideGroups => "peptide_groups.csv",
        }
    }

    /// The table's name for the user (Settings → Restore Defaults lists these).
    pub fn title(self) -> &'static str {
        match self {
            Self::FcMutations => "Fc mutations",
            Self::FcPatterns => "Fc mutation sets",
            Self::FcCategories => "Fc mutation categories",
            Self::ConstantReferences => "Constant references",
            Self::LiabilityRules => "Liability rules",
            Self::MotifRules => "Motif rules",
            Self::AntibodyRegions => "Antibody regions",
            Self::CommonFeatures => "Common features",
            Self::CommonPrimers => "Common primers",
            Self::FeatureKinds => "Feature kinds",
            Self::PeptideResidues => "Peptide residues",
            Self::PeptideGroups => "Peptide groups",
        }
    }

    /// The table named `name`: its file name (with or without `.csv`) or its title, in any case.
    pub fn parse(name: &str) -> Option<Self> {
        let n = name.trim().to_ascii_lowercase();
        let n = n.strip_suffix(".csv").unwrap_or(&n).to_string();
        Self::ALL.into_iter().find(|t| {
            let stem = t.file_name().trim_end_matches(".csv");
            t.title().to_ascii_lowercase() == n || stem == n || stem.replace('_', " ") == n
        })
    }
}

impl ConfigCsv {
    /// Every table file.
    pub const ALL: [ConfigCsv; 12] = [
        Self::FcMutations,
        Self::FcPatterns,
        Self::FcCategories,
        Self::ConstantReferences,
        Self::LiabilityRules,
        Self::MotifRules,
        Self::AntibodyRegions,
        Self::CommonFeatures,
        Self::CommonPrimers,
        Self::FeatureKinds,
        Self::PeptideResidues,
        Self::PeptideGroups,
    ];
}

/// Make sure every table has its file: a missing one is written from the shipped table; an
/// existing one is left exactly as it is. Run at startup. A table that cannot be read is skipped
/// here; its own dialog reports the problem.
pub fn ensure_all(ws: &Workspace) {
    for which in ConfigCsv::ALL {
        let _ = ensure(ws, which);
    }
}

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

fn no_data_dir() -> DispatchError {
    invalid("no data location is configured for this workspace")
}

/// Where the table's file is, writing it first (from the shipped table) when there is none.
pub fn ensure(ws: &Workspace, which: ConfigCsv) -> Result<PathBuf, DispatchError> {
    let path = match which {
        ConfigCsv::FcMutations | ConfigCsv::FcPatterns | ConfigCsv::FcCategories => {
            let index = match which {
                ConfigCsv::FcMutations => 0,
                ConfigCsv::FcPatterns => 1,
                _ => 2,
            };
            let path = crate::mutations::table_path(ws, index).ok_or_else(no_data_dir)?;
            // Reading makes the file whole (it is written when there is none).
            crate::mutations::starter_csv(ws, index, &crate::mutations::load_table(ws)?)?;
            path
        }
        ConfigCsv::ConstantReferences => {
            let path = crate::constant_refs::user_path(ws).ok_or_else(no_data_dir)?;
            crate::constant_refs::starter_csv(ws)?;
            path
        }
        ConfigCsv::LiabilityRules => {
            let path = crate::liabilities::user_rules_path(ws).ok_or_else(no_data_dir)?;
            crate::liabilities::starter_rules_csv(ws)?;
            path
        }
        ConfigCsv::MotifRules => {
            let path = crate::motifs::user_rules_path(ws).ok_or_else(no_data_dir)?;
            crate::motifs::starter_rules_csv(ws)?;
            path
        }
        ConfigCsv::AntibodyRegions => {
            let path = crate::antibody_regions::user_rules_path(ws).ok_or_else(no_data_dir)?;
            crate::antibody_regions::starter_rules_csv(ws)?;
            path
        }
        ConfigCsv::CommonFeatures => {
            let path = ws.common_features_path().map(PathBuf::from).ok_or_else(|| invalid("no common-features location is configured"))?;
            // Reading makes the file whole (it is written when there is none).
            crate::common_features::sync_file(&path)?;
            path
        }
        ConfigCsv::CommonPrimers => {
            let path = ws.common_primers_path().map(PathBuf::from).ok_or_else(|| invalid("no common-primers location is configured"))?;
            // Reading makes the file whole (it is written when there is none).
            crate::common_primers::sync_file(&path)?;
            path
        }
        ConfigCsv::FeatureKinds => {
            let path = ws.feature_kinds_path().map(PathBuf::from).ok_or_else(|| invalid("no feature-kinds location is configured"))?;
            // Loading seeds the file with the shipped table when there is none.
            let _ = crate::feature_kinds::KindTable::load_or_seed(&path);
            path
        }
        ConfigCsv::PeptideResidues | ConfigCsv::PeptideGroups => {
            let dir = ws.data_dir().ok_or_else(no_data_dir)?;
            crate::peptide_tables::sync_files(&dir)?;
            match which {
                ConfigCsv::PeptideResidues => crate::peptide_tables::residues_path(&dir),
                _ => crate::peptide_tables::groups_path(&dir),
            }
        }
    };
    Ok(path)
}

/// Put one table's file back to the table the code ships: the file is rewritten whole, every row
/// the user added, changed or removed undone. Returns the file's path.
pub fn restore(ws: &Workspace, which: ConfigCsv) -> Result<PathBuf, DispatchError> {
    match which {
        ConfigCsv::FcMutations => crate::mutations::restore_table(ws, 0),
        ConfigCsv::FcPatterns => crate::mutations::restore_table(ws, 1),
        ConfigCsv::FcCategories => crate::mutations::restore_table(ws, 2),
        ConfigCsv::ConstantReferences => crate::constant_refs::restore_file(ws),
        ConfigCsv::LiabilityRules => crate::liabilities::restore_file(ws),
        ConfigCsv::MotifRules => crate::motifs::restore_file(ws),
        ConfigCsv::AntibodyRegions => crate::antibody_regions::restore_file(ws),
        ConfigCsv::CommonFeatures => {
            let path = ws.common_features_path().map(PathBuf::from).ok_or_else(|| invalid("no common-features location is configured"))?;
            crate::tables::restore(&path, &crate::common_features::shipped_csv())?;
            Ok(path)
        }
        ConfigCsv::CommonPrimers => {
            let path = ws.common_primers_path().map(PathBuf::from).ok_or_else(|| invalid("no common-primers location is configured"))?;
            crate::tables::restore(&path, &crate::common_primers::shipped_csv())?;
            Ok(path)
        }
        ConfigCsv::FeatureKinds => {
            let path = ws.feature_kinds_path().map(PathBuf::from).ok_or_else(|| invalid("no feature-kinds location is configured"))?;
            crate::tables::restore(&path, crate::feature_kinds::KindTable::defaults_csv())?;
            Ok(path)
        }
        ConfigCsv::PeptideResidues => crate::peptide_tables::restore_residues(&ws.data_dir().ok_or_else(no_data_dir)?),
        ConfigCsv::PeptideGroups => crate::peptide_tables::restore_groups(&ws.data_dir().ok_or_else(no_data_dir)?),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn each_table_gets_a_file_with_its_current_contents() {
        let dir = std::env::temp_dir().join(format!("seqforge-config-csv-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut ws = Workspace::default();
        ws.set_common_features_path(Some(dir.join("common_features.csv")));
        ws.set_common_primers_path(Some(dir.join("common_primers.csv")));
        ws.set_feature_kinds_path(Some(dir.join("feature_kinds.csv")));
        ws.set_config_dir(Some(dir.clone()));
        for which in ConfigCsv::ALL {
            let path = ensure(&ws, which).unwrap_or_else(|e| panic!("{which:?}: {e}"));
            assert_eq!(path.file_name().unwrap(), which.file_name());
            let text = std::fs::read_to_string(&path).unwrap();
            assert!(text.lines().count() >= 1 && text.contains(','), "{which:?}: {text:?}");
            assert!(!text.lines().next().unwrap().to_ascii_lowercase().contains("system"), "{which:?}: no system column");
        }
        // A fresh file is the whole shipped table.
        let patterns = std::fs::read_to_string(dir.join("fc_mutation_patterns.csv")).unwrap();
        assert!(patterns.starts_with("pattern_name,mutations,description,category
") && patterns.lines().count() > 1, "{patterns}");
        // An existing file is left exactly as it is.
        std::fs::write(dir.join("fc_mutations.csv"), "mutation,category,description
L1A,Stability,mine
").unwrap();
        ensure(&ws, ConfigCsv::FcMutations).unwrap();
        ensure_all(&ws);
        assert_eq!(std::fs::read_to_string(dir.join("fc_mutations.csv")).unwrap(), "mutation,category,description
L1A,Stability,mine
");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Restore puts one file back to what the code ships, whatever was done to it, and touches no
    /// other file.
    #[test]
    fn restore_rewrites_one_file_from_code() {
        let dir = std::env::temp_dir().join(format!("seqforge-config-restore-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let mut ws = Workspace::default();
        ws.set_common_features_path(Some(dir.join("common_features.csv")));
        ws.set_common_primers_path(Some(dir.join("common_primers.csv")));
        ws.set_feature_kinds_path(Some(dir.join("feature_kinds.csv")));
        ws.set_config_dir(Some(dir.clone()));
        ensure_all(&ws);
        for which in ConfigCsv::ALL {
            let path = ensure(&ws, which).unwrap();
            let shipped = std::fs::read_to_string(&path).unwrap();
            let other = ConfigCsv::ALL.into_iter().find(|o| *o != which).unwrap();
            let other_path = ensure(&ws, other).unwrap();
            let other_before = std::fs::read_to_string(&other_path).unwrap();
            std::fs::write(&path, "key
scribble
").unwrap();
            assert_eq!(restore(&ws, which).unwrap(), path);
            assert_eq!(std::fs::read_to_string(&path).unwrap(), shipped, "{which:?}");
            assert_eq!(std::fs::read_to_string(&other_path).unwrap(), other_before, "{other:?} is not touched");
        }
        // Tables are named by title or file.
        assert_eq!(ConfigCsv::parse("Liability rules"), Some(ConfigCsv::LiabilityRules));
        assert_eq!(ConfigCsv::parse("peptide_residues.csv"), Some(ConfigCsv::PeptideResidues));
        assert_eq!(ConfigCsv::parse("fc_mutation_patterns"), Some(ConfigCsv::FcPatterns));
        assert_eq!(ConfigCsv::parse("nonsense"), None);
        for t in ConfigCsv::ALL {
            assert_eq!(ConfigCsv::parse(t.title()), Some(t));
            assert_eq!(ConfigCsv::parse(t.file_name()), Some(t));
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
}
