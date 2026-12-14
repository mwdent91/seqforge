use seqforge_core::{Buffer, Document, Topology};
use std::fmt::Write as _;
use std::fs;
use std::path::{Path, PathBuf};

use crate::BioError;

/// Line width for wrapped FASTA sequence output.
const WRAP: usize = 80;

pub fn load(path: &Path) -> Result<Document, BioError> {
    let raw = fs::read_to_string(path)?;
    let mut lines = raw.lines();

    let header = lines
        .next()
        .and_then(|l| l.strip_prefix('>'))
        .ok_or_else(|| BioError::Fasta("Missing FASTA header".to_owned()))?;

    let name = header
        .split_whitespace()
        .next()
        .unwrap_or(header)
        .to_owned();

    // Reject multi-record files rather than silently concatenating them.
    // Before this guard, every line after the first header — including the
    // `>` header lines themselves — was folded into one "sequence", so a
    // 5-record file loaded as a single corrupt molecule with header text as
    // bases. Multi-record support proper (`path#RecordName` addressing) is
    // tracked in plans/assembly.md.
    let mut sequence: Vec<u8> = Vec::new();
    for line in lines {
        if let Some(next) = line.strip_prefix('>') {
            let next = next.split_whitespace().next().unwrap_or(next);
            return Err(BioError::Fasta(format!(
                "{} holds more than one record ({name:?}, {next:?}, …); \
                 SeqForge reads one sequence per file — unpack it first \
                 (opening it in the app offers to; or `seqforge unpack-fasta`)",
                path.display()
            )));
        }
        sequence.extend(
            line.bytes()
                .filter(|b| !b.is_ascii_whitespace())
                .map(|b| b.to_ascii_uppercase()),
        );
    }

    if sequence.is_empty() {
        return Err(BioError::EmptyFile);
    }

    Ok(Document {
        name,
        molecule: crate::molecule::detect_molecule(&sequence, Some(path)),
        sequence,
        topology: Topology::Linear,
        features: Vec::new(),
        primers: Vec::new(),
        source_path: Some(path.to_owned()),
        look: None,
    })
}

// ── Multi-record FASTA: reading all records, unpacking to one file each ──────

/// Whether `path` has a FASTA extension (the same set [`crate::load`] reads).
pub fn is_fasta_path(path: &Path) -> bool {
    matches!(
        path.extension()
            .and_then(|e| e.to_str())
            .map(str::to_ascii_lowercase)
            .as_deref(),
        Some("fasta" | "fa" | "fna" | "ffn" | "faa" | "frn")
    )
}

/// One record of a (possibly multi-record) FASTA file.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastaRecord {
    /// The header line without its leading `>`, verbatim.
    pub header: String,
    /// The sequence with all whitespace removed (case as written).
    pub sequence: String,
}

impl FastaRecord {
    /// The record's name: the first word of its header.
    pub fn name(&self) -> &str {
        self.header.split_whitespace().next().unwrap_or("")
    }
}

/// Parse every record of a FASTA file. Blank lines and `;` comment lines are
/// ignored; anything before the first `>` is an error (not a FASTA file).
pub fn read_fasta_records(path: &Path) -> Result<Vec<FastaRecord>, BioError> {
    let raw = fs::read_to_string(path)?;
    let mut records: Vec<FastaRecord> = Vec::new();
    for line in raw.lines() {
        let line = line.trim_end_matches('\r');
        if let Some(header) = line.strip_prefix('>') {
            records.push(FastaRecord {
                header: header.trim().to_owned(),
                sequence: String::new(),
            });
        } else if line.trim().is_empty() || line.starts_with(';') {
            continue;
        } else if let Some(rec) = records.last_mut() {
            rec.sequence
                .extend(line.chars().filter(|c| !c.is_whitespace()));
        } else {
            return Err(BioError::Fasta("Missing FASTA header".to_owned()));
        }
    }
    if records.is_empty() {
        return Err(BioError::EmptyFile);
    }
    Ok(records)
}

/// What a quick look at a FASTA file finds: how many records, and the first few
/// names (enough for a "this file holds N sequences" prompt).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastaScan {
    pub count: usize,
    pub names: Vec<String>,
}

/// Count a FASTA file's records and collect up to `max_names` of their names,
/// without keeping any sequence.
pub fn scan_fasta(path: &Path, max_names: usize) -> Result<FastaScan, BioError> {
    let raw = fs::read_to_string(path)?;
    let mut count = 0usize;
    let mut names = Vec::new();
    for line in raw.lines() {
        if let Some(header) = line.strip_prefix('>') {
            count += 1;
            if names.len() < max_names {
                names.push(
                    header
                        .split_whitespace()
                        .next()
                        .unwrap_or("(unnamed)")
                        .to_owned(),
                );
            }
        }
    }
    if count == 0 {
        return Err(BioError::Fasta("Missing FASTA header".to_owned()));
    }
    Ok(FastaScan { count, names })
}

/// The result of [`unpack_fasta`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Unpacked {
    /// The folder the files were written to.
    pub dir: PathBuf,
    /// The files written, in record order.
    pub files: Vec<PathBuf>,
    /// Records skipped because they had no sequence (their names).
    pub skipped: Vec<String>,
}

/// A file- or folder-name-safe version of `text`: only what the file system cannot hold is replaced
/// (see [`crate::peptide::file_name_for`]); everything else stays as the header wrote it.
pub(crate) fn safe_name(text: &str, fallback: &str) -> String {
    crate::peptide::file_name_for(text, fallback)
}

/// The subfolder [`unpack_fasta`] creates for `path`: `custom` if given, else the
/// FASTA file's own name without its extension (`lib.fasta` → `lib`) — made safe
/// for use as a folder name.
pub fn unpack_folder_name(path: &Path, custom: Option<&str>) -> String {
    let wanted = custom
        .map(str::trim)
        .filter(|c| !c.is_empty())
        .map(str::to_owned)
        .or_else(|| path.file_stem().map(|s| s.to_string_lossy().into_owned()))
        .unwrap_or_default();
    safe_name(&wanted, "unpacked")
}

/// Create (or reuse) the subfolder an unpack writes into; returns it and whether this call
/// created it. An existing folder is added to; a plain file in its way gets a numbered folder.
pub(crate) fn unpack_dir(path: &Path, location: &Path, folder: Option<&str>) -> Result<(PathBuf, bool), BioError> {
    let base = unpack_folder_name(path, folder);
    let mut dir = location.join(&base);
    let mut n = 2;
    while dir.exists() && !dir.is_dir() {
        dir = location.join(format!("{base}_{n}"));
        n += 1;
    }
    let created = !dir.exists();
    fs::create_dir_all(&dir)?;
    Ok((dir, created))
}

/// Split a multi-record FASTA into one file per record, inside a **subfolder** of
/// `location`.
///
/// - **Subfolder:** `location/<folder>`, where `folder` is `folder` if given, else
///   the FASTA file's name without its extension. If that folder already exists,
///   the files are added to it (a file already there is never overwritten: the
///   new one is numbered). Only a plain *file* in the way gets a numbered folder
///   (`lib_2`, …).
/// - **Files:** one `<header>.fasta` per record — the whole header line, made safe
///   for a file name — containing the header **verbatim** and the sequence wrapped
///   at 80 columns, case as written. Two records with the same name get `_2`, `_3`,
///   … (compared case-insensitively, as Windows does).
///
/// Records with no sequence are skipped and reported. If nothing is written, the
/// folder this call created is removed again.
pub fn unpack_fasta(
    path: &Path,
    location: &Path,
    folder: Option<&str>,
) -> Result<Unpacked, BioError> {
    let records = read_fasta_records(path)?;
    let (dir, created) = unpack_dir(path, location, folder)?;

    let mut taken: std::collections::HashSet<String> = std::collections::HashSet::new();
    let mut files = Vec::new();
    let mut skipped = Vec::new();
    for (i, rec) in records.iter().enumerate() {
        let fallback = format!("sequence_{}", i + 1);
        if rec.sequence.is_empty() {
            skipped.push(if rec.header.is_empty() {
                fallback
            } else {
                rec.header.clone()
            });
            continue;
        }
        let stem = safe_name(&rec.header, &fallback);
        let mut file_name = format!("{stem}.fasta");
        let mut k = 2;
        // Never overwrite a file already in the folder.
        while taken.contains(&file_name.to_ascii_lowercase()) || dir.join(&file_name).exists() {
            file_name = format!("{stem}_{k}.fasta");
            k += 1;
        }
        taken.insert(file_name.to_ascii_lowercase());

        let mut out = String::with_capacity(rec.sequence.len() + rec.sequence.len() / WRAP + 64);
        writeln!(out, ">{}", rec.header).expect("write to String is infallible");
        for chunk in rec.sequence.as_bytes().chunks(WRAP) {
            out.push_str(&String::from_utf8_lossy(chunk));
            out.push('\n');
        }
        let target = dir.join(&file_name);
        fs::write(&target, out)?;
        files.push(target);
    }
    if files.is_empty() {
        if created {
            let _ = fs::remove_dir(&dir);
        }
        return Err(BioError::EmptyFile);
    }
    Ok(Unpacked {
        dir,
        files,
        skipped,
    })
}

/// Write a `Buffer` to a FASTA file at `path`. Features are not represented
/// in FASTA and are dropped (the caller chooses the format). Header is
/// `buf.name`; sequence is wrapped at [`WRAP`] columns.
pub fn write(buf: &Buffer, path: &Path) -> Result<(), BioError> {
    let mut out = String::with_capacity(buf.text.len() + buf.text.len() / WRAP + 16);
    writeln!(out, ">{}", buf.name).expect("write to String is infallible");
    for chunk in buf.text.chunks(WRAP) {
        out.push_str(&String::from_utf8_lossy(chunk));
        out.push('\n');
    }
    fs::write(path, out)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write_tmp(name: &str, body: &str) -> std::path::PathBuf {
        let path = std::env::temp_dir().join(format!("seqforge-fasta-{name}.fa"));
        fs::write(&path, body).unwrap();
        path
    }

    #[test]
    fn single_record_loads() {
        let p = write_tmp("single", ">frag1 desc\nacgt\nAC GT\n");
        let doc = load(&p).unwrap();
        assert_eq!(doc.name, "frag1");
        assert_eq!(doc.sequence, b"ACGTACGT");
        fs::remove_file(p).ok();
    }

    #[test]
    fn multi_record_errors_instead_of_concatenating() {
        let p = write_tmp("multi", ">a\nACGT\n>b\nTTTT\n");
        let err = load(&p).unwrap_err();
        let msg = err.to_string();
        assert!(msg.contains("more than one record"), "unexpected: {msg}");
        assert!(
            msg.contains("\"a\"") && msg.contains("\"b\""),
            "unexpected: {msg}"
        );
        fs::remove_file(p).ok();
    }

    // ── multi-record: reading and unpacking ──────────────────────────────────

    fn tmp_dir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("seqforge-unpack-{tag}-{}", std::process::id()));
        let _ = fs::remove_dir_all(&d);
        fs::create_dir_all(&d).unwrap();
        d
    }

    fn names(files: &[PathBuf]) -> Vec<String> {
        files
            .iter()
            .map(|f| f.file_name().unwrap().to_string_lossy().into_owned())
            .collect()
    }

    #[test]
    fn reads_every_record_tolerating_blank_lines_comments_and_crlf() {
        let d = tmp_dir("read");
        let p = d.join("multi.fa");
        fs::write(
            &p,
            ">seqA first one\r\nACGT\r\n\r\nAC GT\r\n; a comment\r\n>seqB\r\ntttt\r\n",
        )
        .unwrap();
        let recs = read_fasta_records(&p).unwrap();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].header, "seqA first one");
        assert_eq!(recs[0].name(), "seqA");
        assert_eq!(recs[0].sequence, "ACGTACGT", "whitespace and CR removed");
        assert_eq!(recs[1].sequence, "tttt", "case kept as written");

        let scan = scan_fasta(&p, 1).unwrap();
        assert_eq!(
            scan,
            FastaScan {
                count: 2,
                names: vec!["seqA".into()]
            }
        );

        fs::write(&p, "ACGT\n>x\nAA\n").unwrap();
        assert!(
            read_fasta_records(&p).is_err(),
            "sequence before any header"
        );
        fs::write(&p, "just text\n").unwrap();
        assert!(scan_fasta(&p, 3).is_err());
        let _ = fs::remove_dir_all(d);
    }

    #[test]
    fn unpack_makes_a_subfolder_named_for_the_fasta_with_one_loadable_file_per_header() {
        let d = tmp_dir("unpack");
        let src = d.join("multi.fa");
        let long = "ACGT".repeat(50); // 200 bases -> wraps at 80
        fs::write(
            &src,
            format!(">alpha  some description\n{long}\n>beta\nGGGGCCCC\n"),
        )
        .unwrap();
        let loc = d.join("out");
        let u = unpack_fasta(&src, &loc, None).unwrap();

        assert_eq!(u.dir, loc.join("multi"), "a subfolder named for the file");
        assert!(u.dir.is_dir());
        // Files are named from the whole header line.
        assert_eq!(
            names(&u.files),
            ["alpha  some description.fasta", "beta.fasta"]
        );
        let alpha = fs::read_to_string(u.dir.join("alpha  some description.fasta")).unwrap();
        assert!(
            alpha.starts_with(">alpha  some description\n"),
            "header verbatim"
        );
        let seq_lines: Vec<&str> = alpha.lines().skip(1).collect();
        assert_eq!(
            seq_lines.iter().map(|l| l.len()).collect::<Vec<_>>(),
            [80, 80, 40]
        );

        // Each file is a normal single-record FASTA that loads on its own.
        let a = load(&u.files[0]).unwrap();
        assert_eq!((a.name.as_str(), a.sequence.len()), ("alpha", 200));
        assert_eq!(load(&u.files[1]).unwrap().sequence, b"GGGGCCCC");
        let _ = fs::remove_dir_all(d);
    }

    #[test]
    fn the_subfolder_name_can_be_overridden_and_is_made_safe() {
        let d = tmp_dir("foldername");
        let src = d.join("multi.fa");
        fs::write(&src, ">a\nAC\n>b\nGG\n").unwrap();
        assert_eq!(unpack_folder_name(&src, None), "multi");
        assert_eq!(unpack_folder_name(&src, Some("  my set  ")), "my set");
        assert_eq!(
            unpack_folder_name(&src, Some("")),
            "multi",
            "blank = default"
        );
        assert_eq!(
            unpack_folder_name(&src, Some("a/b")),
            "a_b",
            "no path escapes"
        );
        assert_eq!(unpack_folder_name(&src, Some("..")), "unpacked");

        let u = unpack_fasta(&src, &d, Some("Plasmids 2026")).unwrap();
        assert_eq!(u.dir, d.join("Plasmids 2026"));
        let _ = fs::remove_dir_all(d);
    }

    #[test]
    fn a_repeat_unpack_adds_to_the_folder_and_nothing_is_overwritten() {
        let d = tmp_dir("noclobber");
        let src = d.join("seq.fasta");
        fs::write(&src, ">seq\nAAAA\n>SEQ\nCCCC\n>seq\nGGGG\n").unwrap();
        let before = fs::read_to_string(&src).unwrap();

        let u1 = unpack_fasta(&src, &d, None).unwrap();
        assert_eq!(u1.dir, d.join("seq"));
        assert_eq!(
            names(&u1.files),
            ["seq.fasta", "SEQ_2.fasta", "seq_3.fasta"],
            "same name within one unpack: numbered, case-insensitively"
        );
        let first = fs::read_to_string(u1.dir.join("seq.fasta")).unwrap();

        // A repeat adds to the same folder, under new names, leaving the earlier files alone.
        let u2 = unpack_fasta(&src, &d, None).unwrap();
        assert_eq!(u2.dir, d.join("seq"), "an existing folder is added to");
        assert_eq!(u2.files.len(), 3);
        assert!(u2.files.iter().all(|f| !u1.files.contains(f)), "no file of the first run is overwritten");
        let u3 = unpack_fasta(&src, &d, None).unwrap();
        assert_eq!(u3.dir, d.join("seq"));
        assert_eq!(fs::read_dir(&u1.dir).unwrap().count(), 9);
        assert_eq!(fs::read_to_string(u1.dir.join("seq.fasta")).unwrap(), first);
        assert_eq!(
            fs::read_to_string(&src).unwrap(),
            before,
            "the source is untouched"
        );

        // An existing EMPTY folder of that name is reused, not skipped.
        fs::create_dir_all(d.join("empty_one")).unwrap();
        let src2 = d.join("empty_one.fa");
        fs::write(&src2, ">x\nAA\n>y\nCC\n").unwrap();
        assert_eq!(
            unpack_fasta(&src2, &d, None).unwrap().dir,
            d.join("empty_one")
        );
        // A *file* in the way also forces a numbered folder.
        fs::write(d.join("blocked"), "i am a file").unwrap();
        let src3 = d.join("blocked.fa");
        fs::write(&src3, ">x\nAA\n").unwrap();
        assert_eq!(
            unpack_fasta(&src3, &d, None).unwrap().dir,
            d.join("blocked_2")
        );
        let _ = fs::remove_dir_all(d);
    }

    #[test]
    fn file_names_come_from_the_whole_header_made_safe() {
        let d = tmp_dir("names");
        let src = d.join("in.fa");
        fs::write(
            &src,
            ">sp|P12345|PROT_HUMAN a protein\nMK\n>a/b:c*d\nAC\n>\nGG\n>CON\nTT\n>empty one\n>ok.1   spaced   out\nAA\n",
        )
        .unwrap();
        let u = unpack_fasta(&src, &d.join("o"), None).unwrap();
        assert_eq!(
            names(&u.files),
            [
                "sp_P12345_PROT_HUMAN a protein.fasta",
                "a_b_c_d.fasta",
                "sequence_3.fasta",
                "_CON.fasta",
                "ok.1   spaced   out.fasta"
            ]
        );
        assert_eq!(
            u.skipped,
            ["empty one"],
            "an empty record is reported, not written"
        );

        // Very long headers are capped, still unique, and still end in `.fasta`.
        let long = "x".repeat(300);
        fs::write(&src, format!(">{long} one\nAC\n>{long} two\nGG\n")).unwrap();
        let u = unpack_fasta(&src, &d.join("p"), None).unwrap();
        let n = names(&u.files);
        assert!(
            n.iter().all(|f| f.len() <= 120 + ".fasta".len() + 4),
            "{n:?}"
        );
        assert_eq!(n.len(), 2);
        assert_ne!(n[0], n[1], "capping must not make two files collide");
        let _ = fs::remove_dir_all(d);
    }

    #[test]
    fn a_file_whose_records_are_all_empty_is_an_error_and_leaves_no_folder() {
        let d = tmp_dir("allempty");
        let src = d.join("e.fa");
        fs::write(&src, ">a\n>b\n").unwrap();
        assert!(unpack_fasta(&src, &d, None).is_err());
        assert!(!d.join("e").exists(), "the folder it made is cleaned up");
        let _ = fs::remove_dir_all(d);
    }

    #[test]
    fn fasta_paths_are_recognised_by_extension() {
        for p in ["a.fa", "a.FASTA", "x/y.fna", "z.ffn", "z.faa", "z.frn"] {
            assert!(is_fasta_path(Path::new(p)), "{p}");
        }
        for p in ["a.gb", "a.txt", "fasta"] {
            assert!(!is_fasta_path(Path::new(p)), "{p}");
        }
    }
}
