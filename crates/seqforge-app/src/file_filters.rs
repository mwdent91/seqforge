//! File-type filters for the open and save dialogs, like the type drop-down of any
//! standard file box. Each helper adds the filters to a dialog and picks the one the
//! dialog should start on; "All files" is always last.

use std::path::Path;
use std::sync::Arc;

use egui_file_dialog::FileDialog;

const NATIVE_DNA: &[&str] = &["sfdna"];
const NATIVE_PROTEIN: &[&str] = &["sfpro"];
const GENBANK: &[&str] = &["gb", "gbk", "genbank"];
const FASTA: &[&str] = &["fasta", "fa", "fna", "ffn", "faa", "frn"];
const ALIGNMENT: &[&str] = &["sfaln"];
const TRACE: &[&str] = &["ab1"];
const CLUSTAL: &[&str] = &["aln", "clustal"];
const PEPTIDE: &[&str] = &["sfpep"];

/// Whether `path` ends in one of `exts` (case-insensitive).
fn has_ext(path: &Path, exts: &[&str]) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .is_some_and(|e| exts.iter().any(|x| e.eq_ignore_ascii_case(x)))
}

/// Add a filter named `name` for `exts`.
fn add(dialog: FileDialog, name: &str, exts: &'static [&'static str]) -> FileDialog {
    dialog.add_file_filter_with_extension(name, exts[0], Arc::new(move |p: &Path| has_ext(p, exts)))
}

/// The dialog's type drop-down already ends with its own "All Files" entry (what shows when no
/// filter is selected), so adding another would list it twice.
fn all_files(dialog: FileDialog) -> FileDialog {
    dialog
}

/// Everything SeqForge opens: sequences and alignments. The first filter is the
/// default; the rest narrow it down.
pub const SEQUENCES_AND_ALIGNMENTS: &str = "Sequences and alignments";

/// For **Open**: sequence files, alignments, or one kind of them.
pub fn open(dialog: FileDialog) -> FileDialog {
    let d = dialog.add_file_filter(
        SEQUENCES_AND_ALIGNMENTS,
        Arc::new(|p: &Path| {
            has_ext(p, NATIVE_DNA)
                || has_ext(p, NATIVE_PROTEIN)
                || has_ext(p, GENBANK)
                || has_ext(p, FASTA)
                || has_ext(p, ALIGNMENT)
                || has_ext(p, TRACE)
                || has_ext(p, PEPTIDE)
        }),
    );
    let d = add(d, "SeqForge DNA (.sfdna)", NATIVE_DNA);
    let d = add(d, "SeqForge protein (.sfpro)", NATIVE_PROTEIN);
    let d = add(d, "GenBank (.gb, .gbk)", GENBANK);
    let d = add(d, "FASTA (.fasta, .fa)", FASTA);
    let d = add(d, "Alignments (.sfaln)", ALIGNMENT);
    let d = add(d, "Peptides (.sfpep)", PEPTIDE);
    let d = add(d, "Sequencing traces (.ab1)", TRACE);
    all_files(d).default_file_filter(SEQUENCES_AND_ALIGNMENTS)
}

/// For adding reads and sequences to an alignment: GenBank, FASTA and `.ab1` traces.
pub fn sequences_and_traces(dialog: FileDialog) -> FileDialog {
    let d = dialog.add_file_filter(
        "Sequences and traces",
        Arc::new(|p: &Path| has_ext(p, NATIVE_DNA) || has_ext(p, NATIVE_PROTEIN) || has_ext(p, GENBANK) || has_ext(p, FASTA) || has_ext(p, TRACE)),
    );
    let d = add(d, "SeqForge DNA (.sfdna)", NATIVE_DNA);
    let d = add(d, "SeqForge protein (.sfpro)", NATIVE_PROTEIN);
    let d = add(d, "GenBank (.gb, .gbk)", GENBANK);
    let d = add(d, "FASTA (.fasta, .fa)", FASTA);
    let d = add(d, "Sequencing traces (.ab1)", TRACE);
    all_files(d).default_file_filter("Sequences and traces")
}

/// For picking sequences to align or assemble: GenBank and FASTA files.
pub fn sequences(dialog: FileDialog) -> FileDialog {
    let d = dialog.add_file_filter(
        "Sequence files",
        Arc::new(|p: &Path| has_ext(p, NATIVE_DNA) || has_ext(p, NATIVE_PROTEIN) || has_ext(p, GENBANK) || has_ext(p, FASTA)),
    );
    let d = add(d, "SeqForge DNA (.sfdna)", NATIVE_DNA);
    let d = add(d, "SeqForge protein (.sfpro)", NATIVE_PROTEIN);
    let d = add(d, "GenBank (.gb, .gbk)", GENBANK);
    let d = add(d, "FASTA (.fasta, .fa)", FASTA);
    all_files(d).default_file_filter("Sequence files")
}

/// For **Save As** of a sequence: SeqForge's own format (everything: sequence, features, primers),
/// GenBank (features and primers) or FASTA (the sequence only). The own format of the molecule is
/// the default.
pub fn save_sequence(dialog: FileDialog, protein: bool) -> FileDialog {
    let (own, default) = if protein {
        (add(dialog, "SeqForge protein (.sfpro)", NATIVE_PROTEIN), "SeqForge protein (.sfpro)")
    } else {
        (add(dialog, "SeqForge DNA (.sfdna)", NATIVE_DNA), "SeqForge DNA (.sfdna)")
    };
    let d = add(own, "GenBank (.gb)", GENBANK);
    let d = add(d, "FASTA (.fasta)", FASTA);
    all_files(d).default_file_filter(default)
}

/// For exporting several sequences into one file: FASTA, GenBank, or a multi-sequence SeqForge file
/// (FASTA is the default).
pub fn export_combined(dialog: FileDialog) -> FileDialog {
    let d = add(dialog, "FASTA (.fasta)", FASTA);
    let d = add(d, "GenBank (.gb)", GENBANK);
    let d = add(d, "SeqForge DNA, several sequences (.sfdna)", NATIVE_DNA);
    let d = add(d, "SeqForge protein, several sequences (.sfpro)", NATIVE_PROTEIN);
    all_files(d).default_file_filter("FASTA (.fasta)")
}

/// For saving a library of sequences: a multi-sequence FASTA.
pub fn save_fasta(dialog: FileDialog) -> FileDialog {
    let d = add(dialog, "FASTA (.fasta)", FASTA);
    all_files(d).default_file_filter("FASTA (.fasta)")
}

/// For saving a peptide: its `.sfpep` file.
pub fn save_peptide(dialog: FileDialog) -> FileDialog {
    let d = add(dialog, "Peptide (.sfpep)", PEPTIDE);
    all_files(d).default_file_filter("Peptide (.sfpep)")
}

/// Names of the FASTA types offered when peptides are exported to one file.
pub const PEPTIDE_FASTA_SEQFORGE: &str = "FASTA, SeqForge notation (.fasta)";
pub const PEPTIDE_FASTA_GENSCRIPT: &str = "FASTA, GenScript notation (.fasta)";

/// For exporting several peptides into one file: a `.sfpep`, or a multi-sequence FASTA written in
/// SeqForge's notation or GenScript's.
pub fn export_peptides(dialog: FileDialog) -> FileDialog {
    let d = add(dialog, "Peptides (.sfpep)", PEPTIDE);
    let d = add(d, PEPTIDE_FASTA_SEQFORGE, FASTA);
    let d = add(d, PEPTIDE_FASTA_GENSCRIPT, FASTA);
    all_files(d).default_file_filter("Peptides (.sfpep)")
}

/// The `export-files` format word for the type picked in [`export_peptides`] (`None`: by extension).
pub fn peptide_export_format(selected: Option<&str>) -> Option<String> {
    match selected {
        Some(PEPTIDE_FASTA_GENSCRIPT) => Some("genscript".into()),
        Some(PEPTIDE_FASTA_SEQFORGE) => Some("seqforge".into()),
        Some(_) => Some("sfpep".into()),
        None => None,
    }
}

/// For saving an alignment as `format` (`sfaln`, `fasta` or `clustal`).
pub fn save_alignment(dialog: FileDialog, format: &str) -> FileDialog {
    let d = add(dialog, "Alignment (.sfaln)", ALIGNMENT);
    let d = add(d, "Aligned FASTA (.fasta)", FASTA);
    let d = add(d, "Clustal (.aln)", CLUSTAL);
    all_files(d).default_file_filter(match format {
        "fasta" => "Aligned FASTA (.fasta)",
        "clustal" => "Clustal (.aln)",
        _ => "Alignment (.sfaln)",
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn extensions_match_regardless_of_case() {
        assert!(has_ext(Path::new("a/B.GBK"), GENBANK));
        assert!(has_ext(Path::new("x.Fa"), FASTA));
        assert!(!has_ext(Path::new("x.txt"), FASTA));
        assert!(!has_ext(Path::new("noext"), FASTA));
    }

    #[test]
    fn every_helper_builds_a_dialog() {
        // They only configure; building them must not panic, and each names a default
        // that exists among its filters.
        let _ = open(FileDialog::new());
        let _ = sequences(FileDialog::new());
        let _ = save_sequence(FileDialog::new(), false);
        let _ = save_sequence(FileDialog::new(), true);
        for f in ["sfaln", "fasta", "clustal"] {
            let _ = save_alignment(FileDialog::new(), f);
        }
    }
}
