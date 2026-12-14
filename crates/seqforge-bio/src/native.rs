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
/// The newest file version this reads (1 = one sequence, 2 = a `records` list).
const VERSION: u32 = 2;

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

/// One sequence of a native file, with everything needed to rebuild its document.
#[derive(Serialize, Deserialize)]
struct NativeRecord {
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

/// A single-sequence file (version 1): the record's fields sit at the top level.
#[derive(Serialize, Deserialize)]
struct NativeFile {
    format: String,
    version: u32,
    #[serde(flatten)]
    rec: NativeRecord,
}

/// A multi-sequence file (version 2): the same records, in a `records` list.
#[derive(Serialize, Deserialize)]
struct NativeMulti {
    format: String,
    version: u32,
    records: Vec<NativeRecord>,
}

fn record_of(buf: &Buffer, ann: &Annotations) -> NativeRecord {
    NativeRecord {
        name: buf.name.clone(),
        molecule: buf.molecule,
        topology: buf.topology,
        sequence: String::from_utf8_lossy(&buf.text).into_owned(),
        features: ann.iter().cloned().collect(),
        primers: ann.primers().cloned().collect(),
        look: ann.look.clone(),
    }
}

fn document_of(rec: NativeRecord, path: &Path) -> Document {
    Document {
        name: rec.name,
        molecule: rec.molecule,
        sequence: rec.sequence.bytes().map(|b| b.to_ascii_uppercase()).collect(),
        topology: rec.topology,
        features: rec.features,
        primers: rec.primers,
        source_path: Some(path.to_path_buf()),
        look: rec.look,
    }
}

fn check_header(format: &str, version: u32) -> Result<(), BioError> {
    if format != DNA_EXTENSION && format != PROTEIN_EXTENSION {
        return Err(BioError::UnsupportedFormat(format!("not a SeqForge sequence file (format {format:?})")));
    }
    if version > VERSION {
        return Err(BioError::UnsupportedFormat(format!(
            "this file is version {version} of the SeqForge format; this SeqForge reads up to {VERSION}"
        )));
    }
    Ok(())
}

/// Every record of a native file, single or multi-sequence.
fn read_records(path: &Path) -> Result<Vec<NativeRecord>, BioError> {
    let text = std::fs::read_to_string(path)?;
    let bad = |e: serde_json::Error| BioError::UnsupportedFormat(format!("not a SeqForge sequence file: {e}"));
    let value: serde_json::Value = serde_json::from_str(&text).map_err(bad)?;
    if value.get("records").is_some() {
        let m: NativeMulti = serde_json::from_value(value).map_err(bad)?;
        check_header(&m.format, m.version)?;
        Ok(m.records)
    } else {
        let f: NativeFile = serde_json::from_value(value).map_err(bad)?;
        check_header(&f.format, f.version)?;
        Ok(vec![f.rec])
    }
}

/// Read a `.sfdna` / `.sfpro` file that holds one sequence. A multi-sequence file is refused
/// with a pointer to unpacking it (the app offers to on opening; or `seqforge unpack-fasta`).
pub fn load(path: &Path) -> Result<Document, BioError> {
    let mut records = read_records(path)?;
    if records.len() > 1 {
        return Err(BioError::UnsupportedFormat(format!(
            "{} holds {} sequences ({:?}, {:?}, …); SeqForge reads one sequence per file — unpack it first \
             (opening it in the app offers to; or `seqforge unpack-fasta`)",
            path.display(),
            records.len(),
            records[0].name,
            records[1].name
        )));
    }
    let rec = records.pop().ok_or(BioError::EmptyFile)?;
    if rec.sequence.is_empty() {
        return Err(BioError::EmptyFile);
    }
    Ok(document_of(rec, path))
}

/// How many sequences a native file holds, and the first few names.
pub fn scan(path: &Path, max_names: usize) -> Result<crate::fasta::FastaScan, BioError> {
    let records = read_records(path)?;
    if records.is_empty() {
        return Err(BioError::EmptyFile);
    }
    Ok(crate::fasta::FastaScan {
        count: records.len(),
        names: records.iter().take(max_names).map(|r| r.name.clone()).collect(),
    })
}

fn write_json<T: Serialize>(value: &T, path: &Path) -> Result<(), BioError> {
    let json = serde_json::to_string_pretty(value).map_err(|e| BioError::Write(e.to_string()))?;
    std::fs::write(path, json)?;
    Ok(())
}

/// Write a buffer and its annotations as a `.sfdna` / `.sfpro` file.
pub fn write(buf: &Buffer, ann: &Annotations, path: &Path) -> Result<(), BioError> {
    let f = NativeFile { format: extension_for(buf.molecule).to_string(), version: 1, rec: record_of(buf, ann) };
    write_json(&f, path)
}

/// Write several documents as one multi-sequence native file. The extension is the caller's
/// (`path`); records of either molecule may share a file.
pub fn write_many(docs: &[(&Buffer, &Annotations)], path: &Path) -> Result<(), BioError> {
    let json = render_many(docs, path)?;
    std::fs::write(path, json)?;
    Ok(())
}

/// The text [`write_many`] would write to `path` (whose extension names the format).
pub fn render_many(docs: &[(&Buffer, &Annotations)], path: &Path) -> Result<String, BioError> {
    if docs.is_empty() {
        return Err(BioError::EmptyFile);
    }
    let format = match path.extension().and_then(|e| e.to_str()) {
        Some(e) if e.eq_ignore_ascii_case(PROTEIN_EXTENSION) => PROTEIN_EXTENSION,
        _ => DNA_EXTENSION,
    };
    let m = NativeMulti {
        format: format.to_string(),
        version: VERSION,
        records: docs.iter().map(|(b, a)| record_of(b, a)).collect(),
    };
    serde_json::to_string_pretty(&m).map_err(|e| BioError::Write(e.to_string()))
}

/// Every non-empty sequence of a native file as a document, however many it holds.
pub fn load_all(path: &Path) -> Result<Vec<Document>, BioError> {
    let docs: Vec<Document> = read_records(path)?
        .into_iter()
        .filter(|r| !r.sequence.is_empty())
        .map(|r| document_of(r, path))
        .collect();
    if docs.is_empty() {
        return Err(BioError::EmptyFile);
    }
    Ok(docs)
}

/// Split a multi-sequence native file into one file per record, inside a subfolder of `location`
/// (named like [`crate::unpack_fasta`]'s: the file's own name, an existing folder is added to, and
/// nothing is ever overwritten). Each file is a single-sequence `.sfdna` / `.sfpro` by its own molecule.
pub fn unpack(path: &Path, location: &Path, folder: Option<&str>) -> Result<crate::fasta::Unpacked, BioError> {
    let records = read_records(path)?;
    let (dir, created) = crate::fasta::unpack_dir(path, location, folder)?;
    let mut taken: std::collections::HashSet<String> = std::collections::HashSet::new();
    let (mut files, mut skipped) = (Vec::new(), Vec::new());
    for (i, rec) in records.into_iter().enumerate() {
        let fallback = format!("sequence_{}", i + 1);
        if rec.sequence.is_empty() {
            skipped.push(if rec.name.is_empty() { fallback } else { rec.name });
            continue;
        }
        let ext = extension_for(rec.molecule);
        let stem = crate::fasta::safe_name(&rec.name, &fallback);
        let mut file_name = format!("{stem}.{ext}");
        let mut k = 2;
        while taken.contains(&file_name.to_ascii_lowercase()) || dir.join(&file_name).exists() {
            file_name = format!("{stem}_{k}.{ext}");
            k += 1;
        }
        taken.insert(file_name.to_ascii_lowercase());
        let target = dir.join(&file_name);
        write_json(&NativeFile { format: ext.to_string(), version: 1, rec }, &target)?;
        files.push(target);
    }
    if files.is_empty() {
        if created {
            let _ = std::fs::remove_dir(&dir);
        }
        return Err(BioError::EmptyFile);
    }
    Ok(crate::fasta::Unpacked { dir, files, skipped })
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

    #[test]
    fn a_multi_sequence_file_scans_unpacks_and_refuses_to_load_whole() {
        let dir = std::env::temp_dir().join(format!("sf_native_multi_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        let a = Buffer::new("a".into(), None, b"ATGCATGC".to_vec(), Topology::Circular);
        let b = Buffer::new("b".into(), None, b"MKV".to_vec(), Topology::Linear).with_molecule(Molecule::Protein);
        let (ann_a, ann_b) = (Annotations::default(), Annotations::default());
        let path = dir.join("set.sfdna");
        write_many(&[(&a, &ann_a), (&b, &ann_b)], &path).unwrap();

        let s = scan(&path, 8).unwrap();
        assert_eq!(s.count, 2);
        assert_eq!(s.names, ["a", "b"]);
        assert!(load(&path).unwrap_err().to_string().contains("holds 2 sequences"));

        let u = unpack(&path, &dir, None).unwrap();
        assert_eq!(u.dir, dir.join("set"));
        let names: Vec<_> = u.files.iter().map(|f| f.file_name().unwrap().to_string_lossy().into_owned()).collect();
        assert_eq!(names, ["a.sfdna", "b.sfpro"]);
        assert_eq!(load(&u.files[0]).unwrap().topology, Topology::Circular);
        assert_eq!(load(&u.files[1]).unwrap().sequence, b"MKV");
        // Unpacking again adds, never overwrites.
        let again = unpack(&path, &dir, None).unwrap();
        assert!(again.files.iter().all(|f| f.file_name().unwrap().to_string_lossy().contains("_2")));

        // A one-record `records` file still loads as a single document.
        write_many(&[(&a, &ann_a)], &path).unwrap();
        assert_eq!(load(&path).unwrap().name, "a");
        std::fs::remove_dir_all(dir).ok();
    }
}
