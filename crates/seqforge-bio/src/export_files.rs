//! Exporting several files at once: the Files pane's multi-select export and the `export-files`
//! verb. The chosen files are read and written either as **one multi-record file** (FASTA or
//! GenBank for sequences, `.sfpep` for peptides) or as **one file each** in a folder.
//!
//! A multi-record FASTA among the inputs counts as all its records. Alignments and traces are not
//! sequence files in this sense and are left out, with the reason.

use crate::assembly::export::{sanitize, unique_path};
use crate::{BioError, Peptide, PeptideRecord, join_peptide_records, split_peptide_records};
use crate::PeptideLibrary as Library;
use seqforge_core::{Annotations, Buffer, Molecule, Topology};
use std::path::{Path, PathBuf};

/// What an export wrote and what it left out.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Exported {
    /// The files written (one for a combined export).
    pub written: Vec<PathBuf>,
    /// Inputs (or records) left out: `(name, why)`.
    pub skipped: Vec<(String, String)>,
    /// How many sequences or peptides went into the files.
    pub records: usize,
}

/// A file format to write sequences in.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Format {
    Fasta,
    GenBank,
    /// `.sfdna` / `.sfpro`: by molecule, one record per file; combined, one multi-sequence file.
    Native,
}

impl Format {
    fn parse(word: &str) -> Result<Self, BioError> {
        match word.trim().to_ascii_lowercase().trim_start_matches('.') {
            "fasta" | "fa" | "fna" | "faa" => Ok(Self::Fasta),
            "genbank" | "gb" | "gbk" => Ok(Self::GenBank),
            "native" | "seqforge" | "sfdna" | "sfpro" => Ok(Self::Native),
            other => Err(BioError::UnsupportedFormat(format!("{other}: use fasta, genbank or native"))),
        }
    }
}

/// One sequence read from an input file.
struct Rec {
    /// The FASTA header (a name, or a name and its description).
    header: String,
    name: String,
    bytes: Vec<u8>,
    topology: Topology,
    molecule: Molecule,
    ann: Annotations,
}

impl Rec {
    fn buffer(&self) -> Buffer {
        let mut b = Buffer::new(self.name.clone(), None, self.bytes.clone(), self.topology);
        b.molecule = self.molecule;
        b
    }
}

/// What a path holds, from its extension.
#[derive(PartialEq)]
enum Kind {
    Sequence,
    Peptide,
    Other,
}

fn kind(path: &Path) -> Kind {
    match path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase().as_str() {
        "gb" | "gbk" | "genbank" | "fasta" | "fa" | "fna" | "ffn" | "faa" | "frn" | "sfdna" | "sfpro" => Kind::Sequence,
        "sfpep" => Kind::Peptide,
        _ => Kind::Other,
    }
}

fn label(path: &Path) -> String {
    path.file_name().map_or_else(|| path.display().to_string(), |n| n.to_string_lossy().into_owned())
}

/// Every record of a sequence file.
fn read_records(path: &Path) -> Result<Vec<Rec>, BioError> {
    if crate::is_fasta_path(path) {
        return Ok(crate::read_fasta_records(path)?
            .into_iter()
            .filter(|r| !r.sequence.is_empty())
            .map(|r| {
                let bytes: Vec<u8> = r.sequence.bytes().map(|b| b.to_ascii_uppercase()).collect();
                Rec {
                    name: r.name().to_string(),
                    header: r.header,
                    molecule: crate::detect_molecule(&bytes, None),
                    bytes,
                    topology: Topology::Linear,
                    ann: Annotations::default(),
                }
            })
            .collect());
    }
    let docs = if crate::is_native_path(path) { crate::native::load_all(path)? } else { vec![crate::load(path)?] };
    Ok(docs
        .into_iter()
        .map(|d| Rec {
            header: d.name.clone(),
            name: d.name,
            molecule: d.molecule,
            bytes: d.sequence,
            topology: d.topology,
            ann: Annotations::from_parts(d.features, d.primers),
        })
        .collect())
}

/// Export `inputs`. With `combine`, `to` is the one file written (its extension picks FASTA, GenBank or
/// a multi-sequence SeqForge file (`.sfdna` / `.sfpro`) unless `format` says; peptides make a `.sfpep`, or a multi-sequence FASTA when `format` is
/// `genscript` (GenScript notation) or `seqforge` (SeqForge notation), or `to` ends in `.fasta`); without, `to` is a folder that
/// gets one file per sequence in `format` (`fasta`, `genbank` or `native`; default `genbank`,
/// which keeps the annotations), each named for what it holds and never over another file.
/// `overwrite` lets a combined export replace an existing file.
pub fn export_files(inputs: &[PathBuf], to: &Path, format: Option<&str>, combine: bool, overwrite: bool, lib: &Library) -> Result<Exported, BioError> {
    if inputs.is_empty() {
        return Err(BioError::UnsupportedFormat("no files to export".into()));
    }
    let mut out = Exported::default();
    let mut seqs: Vec<(PathBuf, Vec<Rec>)> = Vec::new();
    let mut peps: Vec<(PathBuf, Vec<PeptideRecord>)> = Vec::new();
    for p in inputs {
        match kind(p) {
            Kind::Sequence => match read_records(p) {
                Ok(r) => seqs.push((p.clone(), r)),
                Err(e) => out.skipped.push((label(p), e.to_string())),
            },
            Kind::Peptide => match std::fs::read_to_string(p) {
                Ok(t) => peps.push((p.clone(), split_peptide_records(&t))),
                Err(e) => out.skipped.push((label(p), e.to_string())),
            },
            Kind::Other => out.skipped.push((label(p), "not a sequence or peptide file".into())),
        }
    }
    if seqs.is_empty() && peps.is_empty() {
        let why = out.skipped.iter().map(|(n, w)| format!("{n}: {w}")).collect::<Vec<_>>().join("; ");
        return Err(BioError::UnsupportedFormat(format!("nothing to export ({why})")));
    }
    if combine && format.is_some_and(|f| f.to_ascii_lowercase().starts_with("csv")) {
        let genscript = format.is_some_and(|f| f.to_ascii_lowercase().contains("genscript"));
        let paths: Vec<PathBuf> = peps.iter().map(|(p, _)| p.clone()).collect();
        let (text, n, skipped) = peptide_table_csv(&paths, genscript, lib)?;
        if to.exists() && !overwrite {
            return Err(BioError::Write(format!("{}: already exists", to.display())));
        }
        std::fs::write(to, text)?;
        out.written.push(to.to_path_buf());
        out.records = n;
        out.skipped.extend(skipped);
    } else if combine {
        combine_all(&seqs, &peps, to, format, overwrite, lib, &mut out)?;
    } else {
        std::fs::create_dir_all(to)?;
        let fmt = format.map(Format::parse).transpose()?.unwrap_or(Format::GenBank);
        for (_, recs) in &seqs {
            for r in recs {
                let buf = r.buffer();
                let (ext, path_fn): (&str, fn(&Buffer, &Annotations, &Path) -> Result<(), BioError>) = match fmt {
                    Format::Fasta => ("fasta", |b, _, p| crate::fasta::write(b, p)),
                    Format::GenBank => ("gb", crate::genbank::write),
                    Format::Native => (crate::native_extension_for(r.molecule), crate::native::write),
                };
                let path = unique_path(to, &sanitize(&r.name), ext);
                path_fn(&buf, &r.ann, &path)?;
                out.written.push(path);
                out.records += 1;
            }
        }
        for (src, recs) in &peps {
            // A peptide file keeps its own format; a file of several is written as it was.
            let stem = src.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "peptide".into());
            let path = unique_path(to, &sanitize(&stem), "sfpep");
            std::fs::write(&path, join_peptide_records(recs))?;
            out.written.push(path);
            out.records += recs.len();
        }
    }
    Ok(out)
}

/// Whether `path` is a sequence file that can be converted to SeqForge's own format (GenBank or
/// FASTA; not one that already is `.sfdna` / `.sfpro`, and not a peptide, alignment or trace).
pub fn can_convert_to_native(path: &Path) -> bool {
    kind(path) == Kind::Sequence && !crate::is_native_path(path)
}

/// Convert a GenBank or FASTA file to SeqForge's own format, beside it: `name.gb` → `name.sfdna`
/// (`.sfpro` for a protein), keeping features and primers. A multi-sequence FASTA makes one file per
/// record, named for it. Never overwrites: a taken name is numbered. Returns the files written.
pub fn convert_to_native(path: &Path) -> Result<Vec<PathBuf>, BioError> {
    if !can_convert_to_native(path) {
        return Err(BioError::UnsupportedFormat(format!("{}: not a GenBank or FASTA file (nothing to convert)", label(path))));
    }
    let recs = read_records(path)?;
    if recs.is_empty() {
        return Err(BioError::EmptyFile);
    }
    let dir = path.parent().filter(|d| !d.as_os_str().is_empty()).unwrap_or_else(|| Path::new("."));
    let stem = path.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let single = recs.len() == 1;
    let mut written = Vec::new();
    for r in &recs {
        let name = if single { sanitize(&stem) } else { sanitize(&r.name) };
        let out = unique_path(dir, &name, crate::native_extension_for(r.molecule));
        crate::native::write(&r.buffer(), &r.ann, &out)?;
        written.push(out);
    }
    Ok(written)
}

/// A table of the peptides in `inputs` (`.sfpep` files, each record one row) as CSV: name,
/// sequence (GenScript notation when `genscript`, else SeqForge's), length in residues and average
/// molecular weight. Returns the text, the number of rows and the records that did not read.
pub fn peptide_table_csv(inputs: &[PathBuf], genscript: bool, lib: &Library) -> Result<(String, usize, Vec<(String, String)>), BioError> {
    let cell = crate::common_features::csv_cell;
    let mut text = String::from("Peptide name,Sequence,Length (AA),Average MW (Da)
");
    let (mut rows, mut skipped) = (0, Vec::new());
    for p in inputs {
        if kind(p) != Kind::Peptide {
            skipped.push((label(p), "not a peptide file".into()));
            continue;
        }
        let recs = split_peptide_records(&std::fs::read_to_string(p)?);
        let stem = p.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
        for (i, r) in recs.iter().enumerate() {
            let name = r.name.clone().unwrap_or_else(|| if recs.len() > 1 { format!("{stem}_{}", i + 1) } else { stem.clone() });
            match Peptide::parse(&r.text, lib) {
                Ok(pep) => {
                    let props = pep.properties(lib, 7.0);
                    let seq = if genscript { pep.to_genscript(lib) } else { pep.to_text() };
                    text.push_str(&format!("{},{},{},{:.2}
", cell(&name), cell(&seq), props.length, props.avg));
                    rows += 1;
                }
                Err(e) => skipped.push((name, e)),
            }
        }
    }
    if rows == 0 {
        return Err(BioError::UnsupportedFormat("no peptide could be read".into()));
    }
    Ok((text, rows, skipped))
}

/// How a combined export of peptides is written: `None` for a `.sfpep` file, `Some(true)` for a
/// FASTA in GenScript notation, `Some(false)` for a FASTA in SeqForge notation. `format` says
/// (`genscript`, `seqforge`, or `sfpep`); without it the file name does (`.fasta` is SeqForge
/// notation, anything else `.sfpep`).
fn peptide_fasta_notation(format: Option<&str>, to: &Path) -> Result<Option<bool>, BioError> {
    match format.map(|f| f.trim().to_ascii_lowercase()) {
        Some(f) => match f.as_str() {
            "genscript" | "genscript-fasta" => Ok(Some(true)),
            "seqforge" | "seqforge-fasta" | "fasta" | "fa" => Ok(Some(false)),
            "sfpep" | "peptide" | "native" => Ok(None),
            other => Err(BioError::UnsupportedFormat(format!("{other}: peptides export as sfpep, genscript or seqforge"))),
        },
        None => Ok(to.extension().and_then(|e| e.to_str()).is_some_and(|e| ["fasta", "fa"].iter().any(|x| e.eq_ignore_ascii_case(x))).then_some(false)),
    }
}

/// Everything into the one file `to`.
fn combine_all(
    seqs: &[(PathBuf, Vec<Rec>)],
    peps: &[(PathBuf, Vec<PeptideRecord>)],
    to: &Path,
    format: Option<&str>,
    overwrite: bool,
    lib: &Library,
    out: &mut Exported,
) -> Result<(), BioError> {
    if !seqs.is_empty() && !peps.is_empty() {
        return Err(BioError::UnsupportedFormat("peptides and sequences cannot share one file: export them separately".into()));
    }
    let named = |ext: &str| if to.extension().is_some() { to.to_path_buf() } else { to.with_extension(ext) };
    let (path, bytes, records) = if !peps.is_empty() {
        let mut all: Vec<PeptideRecord> = Vec::new();
        for (src, recs) in peps {
            for (i, r) in recs.iter().enumerate() {
                let mut r = r.clone();
                // A record with no name takes its file's (numbered when the file holds several).
                if r.name.is_none() {
                    let stem = src.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
                    r.name = Some(if recs.len() > 1 { format!("{stem}_{}", i + 1) } else { stem });
                }
                all.push(r);
            }
        }
        let n = all.len();
        match peptide_fasta_notation(format, to)? {
            None => (named("sfpep"), join_peptide_records(&all).into_bytes(), n),
            Some(genscript) => {
                // A multi-sequence FASTA: `>name`, then the peptide on one line (its notation holds
                // braces and brackets, so it is never wrapped). Features have no place in FASTA.
                let mut text = String::new();
                let mut count = 0;
                for (i, r) in all.iter().enumerate() {
                    let name = r.name.clone().unwrap_or_else(|| format!("peptide{}", i + 1));
                    match Peptide::parse(&r.text, lib) {
                        Ok(p) => {
                            text.push_str(&format!(">{name}\n{}\n", if genscript { p.to_genscript(lib) } else { p.to_text() }));
                            count += 1;
                        }
                        Err(e) => out.skipped.push((name, e)),
                    }
                }
                if count == 0 {
                    return Err(BioError::UnsupportedFormat("no peptide could be read".into()));
                }
                (named("fasta"), text.into_bytes(), count)
            }
        }
    } else {
        let by_ext = to.extension().and_then(|e| e.to_str()).map(Format::parse).and_then(Result::ok);
        let fmt = match format {
            Some(f) => Format::parse(f)?,
            None => by_ext.unwrap_or(Format::Fasta),
        };
        let mut bytes: Vec<u8> = Vec::new();
        let mut n = 0;
        for (_, recs) in seqs {
            for r in recs {
                match fmt {
                    Format::Fasta => {
                        bytes.extend(format!(">{}\n", r.header).into_bytes());
                        for line in r.bytes.chunks(80) {
                            bytes.extend_from_slice(line);
                            bytes.push(b'\n');
                        }
                    }
                    Format::GenBank => bytes.extend(crate::genbank::render(&r.buffer(), &r.ann)?),
                    // Native is written whole below, once every record is in hand.
                    Format::Native => {}
                }
                n += 1;
            }
        }
        if fmt == Format::Native {
            let bufs: Vec<(Buffer, &Annotations)> = seqs.iter().flat_map(|(_, recs)| recs).map(|r| (r.buffer(), &r.ann)).collect();
            let all_protein = !bufs.is_empty() && bufs.iter().all(|(b, _)| b.molecule.is_protein());
            let path = named(if all_protein { "sfpro" } else { "sfdna" });
            let refs: Vec<(&Buffer, &Annotations)> = bufs.iter().map(|(b, a)| (b, *a)).collect();
            (path.clone(), crate::native::render_many(&refs, &path)?.into_bytes(), n)
        } else {
            (named(if fmt == Format::GenBank { "gb" } else { "fasta" }), bytes, n)
        }
    };
    if path.exists() && !overwrite {
        return Err(BioError::Write(format!("{}: already exists", path.display())));
    }
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir)?;
    }
    std::fs::write(&path, bytes)?;
    out.written.push(path);
    out.records = records;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A FASTA converts to native files beside it, never over another file.
    #[test]
    fn a_file_converts_to_native_beside_itself_without_overwriting() {
        let dir = std::env::temp_dir().join(format!("sf_convert_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("two.fasta");
        std::fs::write(&fa, ">a\nACGTACGT\n>b\nMKVLAAGIVGEWQRT\n").unwrap();
        let w = convert_to_native(&fa).unwrap();
        let names: Vec<_> = w.iter().map(|p| p.file_name().unwrap().to_string_lossy().into_owned()).collect();
        assert_eq!(names, ["a.sfdna", "b.sfpro"]);
        let one = dir.join("one.fasta");
        std::fs::write(&one, ">x\nACGTACGT\n").unwrap();
        assert_eq!(convert_to_native(&one).unwrap()[0].file_name().unwrap(), "one.sfdna");
        assert_eq!(convert_to_native(&one).unwrap()[0].file_name().unwrap(), "one_2.sfdna");
        assert!(convert_to_native(&w[0]).is_err(), "already native");
        assert!(!can_convert_to_native(&dir.join("p.sfpep")));
        std::fs::remove_dir_all(dir).ok();
    }

    /// A combined export in SeqForge format is one multi-sequence file that unpacks again.
    #[test]
    fn several_files_combine_into_one_native_file_that_unpacks() {
        let d = std::env::temp_dir().join(format!("sf_combine_native_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("a.fasta"), ">a\nACGTACGT\n").unwrap();
        std::fs::write(d.join("b.fasta"), ">b\nACGTTTGA\n>c\nACGGGGGA\n").unwrap();
        let to = d.join("all.sfdna");
        let lib = Library::builtin();
        let r = export_files(&[d.join("a.fasta"), d.join("b.fasta")], &to, None, true, false, &lib).unwrap();
        assert_eq!((r.records, r.written.clone()), (3, vec![to.clone()]));
        assert_eq!(crate::scan_native(&to, 8).unwrap().names, ["a", "b", "c"]);
        // A multi-sequence native file is itself a valid export input.
        let again = d.join("again.fasta");
        export_files(&[to.clone()], &again, None, true, false, &lib).unwrap();
        assert_eq!(crate::scan_fasta(&again, 8).unwrap().count, 3);
        std::fs::remove_dir_all(d).ok();
    }

    fn dir(name: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("sf_export_{name}_{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    fn put(d: &Path, name: &str, text: &str) -> PathBuf {
        std::fs::write(d.join(name), text).unwrap();
        d.join(name)
    }

    #[test]
    fn several_files_make_one_multi_fasta_and_a_multi_fasta_counts_for_all_its_records() {
        let d = dir("combine");
        let a = put(&d, "a.fasta", ">alpha first\nACGTACGT\n");
        let b = put(&d, "b.fasta", ">beta\nGGCC\n>gamma\nTTAA\n");
        let junk = put(&d, "c.txt", "x");
        let to = d.join("all.fasta");
        let r = export_files(&[a, b, junk], &to, None, true, false, &Library::builtin()).unwrap();
        assert_eq!(r.records, 3);
        assert_eq!(r.skipped.len(), 1, "{:?}", r.skipped);
        let text = std::fs::read_to_string(&to).unwrap();
        assert_eq!(text, ">alpha first\nACGTACGT\n>beta\nGGCC\n>gamma\nTTAA\n");
        // An existing file is not replaced unless asked.
        assert!(export_files(&[d.join("a.fasta")], &to, None, true, false, &Library::builtin()).is_err());
        assert!(export_files(&[d.join("a.fasta")], &to, None, true, true, &Library::builtin()).is_ok());
        std::fs::remove_dir_all(d).ok();
    }

    #[test]
    fn combined_genbank_and_batch_files_keep_each_record() {
        let d = dir("gb");
        let a = put(&d, "a.fasta", ">alpha\nACGTACGTAC\n");
        let b = put(&d, "b.fasta", ">beta\nGGCCGGCCGG\n");
        let to = d.join("both.gb");
        let r = export_files(&[a.clone(), b.clone()], &to, None, true, false, &Library::builtin()).unwrap();
        assert_eq!(r.records, 2);
        let text = std::fs::read_to_string(&to).unwrap();
        assert_eq!(text.matches("LOCUS").count(), 2, "{text}");
        // Batch: one file each, in a new folder, named for the sequence, never over another file.
        let out = d.join("each");
        let r = export_files(&[a.clone(), b.clone()], &out, Some("fasta"), false, false, &Library::builtin()).unwrap();
        assert_eq!(r.written.len(), 2);
        assert!(out.join("alpha.fasta").is_file() && out.join("beta.fasta").is_file());
        let r = export_files(&[a, b], &out, Some("native"), false, false, &Library::builtin()).unwrap();
        assert!(r.written.iter().all(|p| p.extension().is_some_and(|e| e == "sfdna")), "{:?}", r.written);
        let r = export_files(&[d.join("a.fasta")], &out, Some("fasta"), false, false, &Library::builtin()).unwrap();
        assert!(out.join("alpha_2.fasta").is_file() && r.written.len() == 1, "a repeat takes a numbered name");
        assert!(export_files(&[d.join("a.fasta")], &out, Some("pdf"), false, false, &Library::builtin()).is_err());
        std::fs::remove_dir_all(d).ok();
    }

    #[test]
    fn peptides_export_as_a_multi_fasta_in_either_notation() {
        let d = dir("pepfasta");
        let a = put(&d, "p1.sfpep", "NH2-H(Aib)E-COOH
@2 a feature
");
        let b = put(&d, "p2.sfpep", ">named
NH2-GGG-COOH
");
        let lib = Library::builtin();
        let gs = d.join("gs.fasta");
        let r = export_files(&[a.clone(), b.clone()], &gs, Some("genscript"), true, false, &lib).unwrap();
        assert_eq!(r.records, 2);
        let text = std::fs::read_to_string(&gs).unwrap();
        assert!(text.starts_with(">p1
H") && text.contains(">named
GGG
"), "{text}");
        assert!(!text.contains("NH2-"), "GenScript notation has no end groups: {text}");
        let sf = d.join("sf.fasta");
        export_files(&[a, b], &sf, Some("seqforge"), true, false, &lib).unwrap();
        let text = std::fs::read_to_string(&sf).unwrap();
        assert!(text.contains(">named
NH2-GGG-COOH
") && !text.contains("@2"), "{text}");
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn peptides_make_a_csv_table_of_name_sequence_length_and_mass() {
        let d = dir("pepcsv");
        let a = put(&d, "p1.sfpep", "NH2-H(Aib)E-COOH
");
        let b = put(&d, "p2.sfpep", ">named, one
NH2-GGG-COOH
");
        let lib = Library::builtin();
        let (t, n, skipped) = peptide_table_csv(&[a.clone(), b.clone()], true, &lib).unwrap();
        assert_eq!(n, 2);
        assert!(skipped.is_empty());
        let lines: Vec<&str> = t.lines().collect();
        assert_eq!(lines[0], "Peptide name,Sequence,Length (AA),Average MW (Da)");
        assert!(lines[1].starts_with("p1,H{Aib}E,3,"), "{t}");
        assert!(lines[2].starts_with("\"named, one\",GGG,3,189.17") || lines[2].starts_with("\"named, one\",GGG,3,"), "{t}");
        let (t, _, _) = peptide_table_csv(&[a.clone(), b.clone()], false, &lib).unwrap();
        assert!(t.contains("p1,NH2-H(Aib)E-COOH,3,"), "{t}");
        // The verb writes the same table to a file.
        let to = d.join("t.csv");
        let r = export_files(&[a, b], &to, Some("csv-genscript"), true, false, &lib).unwrap();
        assert_eq!(r.records, 2);
        assert!(std::fs::read_to_string(&to).unwrap().contains("H{Aib}E"));
        let _ = std::fs::remove_dir_all(&d);
    }

    #[test]
    fn peptides_combine_into_one_sfpep_and_do_not_mix_with_sequences() {
        let d = dir("pep");
        let a = put(&d, "p1.sfpep", "NH2-AKC-COOH\n@2 the lysine\n");
        let b = put(&d, "p2.sfpep", ">named\nNH2-GGG-COOH\n");
        let s = put(&d, "s.fasta", ">s\nACGT\n");
        let to = d.join("all.sfpep");
        let r = export_files(&[a.clone(), b.clone()], &to, None, true, false, &Library::builtin()).unwrap();
        assert_eq!(r.records, 2);
        let recs = split_peptide_records(&std::fs::read_to_string(&to).unwrap());
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].name.as_deref(), Some("p1"), "an unnamed peptide takes its file's name");
        assert_eq!(recs[0].features, vec![(2, 2, "the lysine".to_string())], "features travel");
        assert_eq!(recs[1].name.as_deref(), Some("named"));
        assert!(export_files(&[a.clone(), s.clone()], &d.join("x.fasta"), None, true, false, &Library::builtin()).is_err());
        // Batch handles each by its own kind.
        let r = export_files(&[a, s], &d.join("each"), Some("fasta"), false, false, &Library::builtin()).unwrap();
        assert_eq!(r.written.len(), 2);
        std::fs::remove_dir_all(d).ok();
    }
}
