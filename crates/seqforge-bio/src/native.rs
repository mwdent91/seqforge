//! SeqForge's own sequence files: **`.sfdna`** (nucleotides, linear or circular) and
//! **`.sfpro`** (a protein).
//!
//! A native file holds everything needed to rebuild the document: its name, the sequence, the
//! topology, every feature (with its geometry, qualifiers and custom colors) and every primer.
//! It is one JSON object, readable by eye and by scripts:
//!
//! ```json
//! { "format": "sfdna", "version": 1, "name": "pUC19", "molecule": "dna",
//!   "topology": "Circular", "sequence": "TCGCGCGTTT…", "features": [ … ], "primers": [ … ] }
//! ```
//!
//! GenBank and FASTA stay available (File → Save As, or open them as ever); this is the format
//! SeqForge saves by default. What SeqForge *finds* in a sequence (cut sites, liabilities,
//! reading frames) is worked out again on opening, so it is not stored.

use std::path::Path;

use seqforge_core::{Annotations, Buffer, Document, Feature, Molecule, Primer, Topology};
use serde::{Deserialize, Serialize};

use crate::BioError;

/// The extension of a nucleotide file.
pub const DNA_EXTENSION: &str = "sfdna";
/// The extension of a protein file.
pub const PROTEIN_EXTENSION: &str = "sfpro";
/// What the files say they are in `format`.
const VERSION: u32 = 1;

/// Whether `path` is a SeqForge sequence file (`.sfdna` or `.sfpro`).
pub fn is_native_path(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| e.eq_ignore_ascii_case(DNA_EXTENSION) || e.eq_ignore_ascii_case(PROTEIN_EXTENSION))
}

/// The native extension for a molecule: `sfdna` or `sfpro`.
pub fn extension_for(molecule: Molecule) -> &'static str {
    if molecule.is_protein() { PROTEIN_EXTENSION } else { DNA_EXTENSION }
}

#[derive(Serialize, Deserialize)]
struct NativeFile {
    format: String,
    version: u32,
    name: String,
    #[serde(default)]
    molecule: Molecule,
    topology: Topology,
    sequence: String,
    #[serde(default)]
    features: Vec<Feature>,
    #[serde(default)]
    primers: Vec<Primer>,
    /// The file's own look: a TOML patch over the app settings (absent = the app's).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    look: Option<String>,
}

/// Read a `.sfdna` / `.sfpro` file.
pub fn load(path: &Path) -> Result<Document, BioError> {
    let text = std::fs::read_to_string(path)?;
    let f: NativeFile = serde_json::from_str(&text).map_err(|e| BioError::UnsupportedFormat(format!("not a SeqForge sequence file: {e}")))?;
    if f.format != DNA_EXTENSION && f.format != PROTEIN_EXTENSION {
        return Err(BioError::UnsupportedFormat(format!("not a SeqForge sequence file (format {:?})", f.format)));
    }
    if f.version > VERSION {
        return Err(BioError::UnsupportedFormat(format!(
            "this file is version {} of the SeqForge format; this SeqForge reads up to {VERSION}",
            f.version
        )));
    }
    if f.sequence.is_empty() {
        return Err(BioError::EmptyFile);
    }
    Ok(Document {
        name: f.name,
        molecule: f.molecule,
        sequence: f.sequence.bytes().map(|b| b.to_ascii_uppercase()).collect(),
        topology: f.topology,
        features: f.features,
        primers: f.primers,
        source_path: Some(path.to_path_buf()),
        look: f.look,
    })
}

/// Write a buffer and its annotations as a `.sfdna` / `.sfpro` file.
pub fn write(buf: &Buffer, ann: &Annotations, path: &Path) -> Result<(), BioError> {
    let f = NativeFile {
        format: extension_for(buf.molecule).to_string(),
        version: VERSION,
        name: buf.name.clone(),
        molecule: buf.molecule,
        topology: buf.topology,
        sequence: String::from_utf8_lossy(&buf.text).into_owned(),
        features: ann.iter().cloned().collect(),
        primers: ann.primers().cloned().collect(),
        look: ann.look.clone(),
    };
    let json = serde_json::to_string_pretty(&f).map_err(|e| BioError::Write(e.to_string()))?;
    std::fs::write(path, json)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::Strand;

    /// A file's own look is written into it and read back; one without a look has no `look` key.
    #[test]
    fn a_native_file_keeps_its_look() {
        let dir = std::env::temp_dir().join(format!("sf_native_look_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("l.sfpro");
        let buf = Buffer::new("l".into(), None, b"MKV".to_vec(), Topology::Linear).with_molecule(Molecule::Protein);
        let mut ann = Annotations::default();
        write(&buf, &ann, &path).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("look"));
        assert_eq!(load(&path).unwrap().look, None);
        ann.look = Some("[view.font]\nsequence_size = 20.0\n".into());
        write(&buf, &ann, &path).unwrap();
        assert_eq!(load(&path).unwrap().look, ann.look);
    }

    /// A circular document with a feature and a primer comes back whole.
    #[test]
    fn a_native_file_round_trips_sequence_features_and_primers() {
        let dir = std::env::temp_dir().join(format!("sf_native_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("p.sfdna");
        let seq = b"ATGCATGCATGCGGGTTTAAACCC".to_vec();
        let mut feat = Feature {
            id: Default::default(),
            location: seqforge_core::Location::simple(3..12),
            raw_kind: "CDS".into(),
            label: "gene".into(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        };
        feat.qualifiers.insert(seqforge_core::COLOR_FWD_QUALIFIER.into(), Some("#ff8800".into()));
        let primer = Primer {
            id: Default::default(),
            name: "fwd".into(),
            sequence: "ATGCATGC".into(),
            binding: Some(seqforge_core::Span::new(0, 8)),
            strand: Strand::Forward,
            qualifiers: Default::default(),
        };
        let buf = Buffer::new("p".into(), None, seq.clone(), Topology::Circular);
        let ann = Annotations::from_parts(vec![feat], vec![primer]);
        write(&buf, &ann, &path).unwrap();
        assert!(is_native_path(&path));

        let doc = load(&path).unwrap();
        assert_eq!(doc.sequence, seq);
        assert_eq!(doc.topology, Topology::Circular);
        assert_eq!(doc.features.len(), 1);
        assert_eq!(doc.features[0].label, "gene");
        assert_eq!(doc.features[0].qualifiers.get(seqforge_core::COLOR_FWD_QUALIFIER), Some(&Some("#ff8800".to_string())));
        assert_eq!(doc.primers.len(), 1);
        assert_eq!(doc.primers[0].sequence, "ATGCATGC");
        assert_eq!(doc.primers[0].binding, Some(seqforge_core::Span::new(0, 8)));
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn a_protein_is_a_sfpro_and_other_files_are_refused() {
        assert_eq!(extension_for(Molecule::Protein), "sfpro");
        assert_eq!(extension_for(Molecule::Dna), "sfdna");
        let dir = std::env::temp_dir().join(format!("sf_native2_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let bad = dir.join("x.sfdna");
        std::fs::write(&bad, "not json").unwrap();
        assert!(load(&bad).is_err());
        std::fs::write(&bad, r#"{"format":"sfdna","version":99,"name":"x","topology":"Linear","sequence":"AC"}"#).unwrap();
        assert!(load(&bad).unwrap_err().to_string().contains("version 99"));
        std::fs::remove_dir_all(dir).ok();
    }
}
