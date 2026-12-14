// seqforge-bio: thin wrappers over gb-io + bio + seqforge-restriction; ported workflows

mod align;
mod antibody;
mod antibody_graft;
mod antibody_refs;
mod antibody_scheme;
mod reformat;
mod antibody_v;
mod align_doc;
mod align_pair;
mod circular;
mod align_stats;
mod assembly;
mod codon;
mod codon_optimize;
mod common_features;
mod common_primers;
mod digest;
mod dna;
mod enzyme_query;
mod export_files;
mod fasta;
mod fc_mutations;
mod genbank;
mod liability;
mod matrix;
mod memo;
mod molecule;
mod antibody_regions;
mod motifs;
mod primer;
mod native;
mod peptide;
mod protein_props;
mod protein_props_data;
mod search;
mod site_clean;
mod trace;
mod translate;

pub use align::{
    AlignMode, AlignParams, Alignment, GAP as ALIGN_GAP, MAX_SEQUENCES as ALIGN_MAX_SEQUENCES,
    align as align_sequences,
};
pub use align_doc::{
    AlignKind, AlignmentDoc, AlnAnnot, AlnRow, AlnTrace, AlnView, EXTENSION as ALIGNMENT_EXTENSION,
    describe_method, pack_lanes, run_alignment, selection_fasta,
};
pub use align_pair::{align_pair, align_to_reference};
pub use circular::{circular_frame, circular_frames, rotate_right};
pub use antibody::{
    Chain as AntibodyChain, NumberedResidue, NumberedStretch, constant_reference, constant_reference_names,
    constant_references, constant_references_id, number_eu, number_eu_with, reference_numbering, reference_residues,
    set_constant_references,
};
pub use antibody_refs::{
    ConstRef as ConstantReference, MIN_REFERENCE_LEN, Via as ConstantVia, builtin_references as builtin_constant_references,
    parse_references as parse_constant_references, references_to_csv as constant_references_to_csv,
};
pub use antibody_scheme::Scheme as NumberingScheme;
pub use reformat::{
    Region as ConstantRegion, RegionKind as ConstantRegionKind, DEFAULT_HEAVY as CROSSMAB_DEFAULT_HEAVY, Edit as ReformatEdit, Options as ReformatOptions, Reformatted, constant_regions, parse_edit as parse_reformat_edit,
    parse_edits as parse_reformat_edits, reformat as reformat_antibody,
};
pub use antibody_graft::{
    Acceptor as GraftAcceptor, CdrSpan as GraftCdr, Graft, GraftParams, LibraryPosition, VernierPos,
    graft as graft_cdrs, library_positions, library_size, library_variant, vernier_positions,
};
pub use antibody_v::{ChainGermlines, Germline, Germlines, NumberedDomain, number_variable};
pub use fc_mutations::{
    FcCategory, FcMutation, FcMutationTable, FcPattern, hint_rgb as fc_hint_rgb, Substitution as FcSubstitution,
};
pub use liability::{
    Liability, Options as LiabilityOptions, ResidueNote, Rule as LiabilityRule, Severity as LiabilitySeverity,
    Site as LiabilitySite, builtin_rules as builtin_liability_rules, parse_rules as parse_liability_rules,
    rules_to_csv as liability_rules_to_csv, scan as scan_liabilities,
};
pub use antibody_regions::{
    Hit as RegionHit, Numbered as RegionResidue, Rule as RegionRule, Stretch as RegionStretch,
    builtin_rules as builtin_region_rules, find as find_regions, parse_rules as parse_region_rules,
    rules_to_csv as region_rules_to_csv,
};
pub use motifs::{
    Hit as MotifHit, Rule as MotifRule, builtin_rules as builtin_motif_rules, parse_rules as parse_motif_rules,
    rules_to_csv as motif_rules_to_csv, scan as scan_motifs,
};
pub use protein_props::{
    DEFAULT_SCALE as DEFAULT_PK_SCALE, PropsOptions, ProteinProps, STANDARD_AMINO_ACIDS,
    amino_acid_name, pk_scale_names, protein_properties, three_letter as amino_acid_three_letter,
};
pub use align_stats::{
    ConsensusOpts, PairClass, PairStats, classify as classify_pair, classify_in, pair_score,
};
pub use assembly::discover::{EnzymeSites, cut_boundaries};
pub use assembly::export::{
    OriginSpec, ProductFormat, parse_combo_spec, resolve_origin, set_origins, set_product_origin,
    write_product, write_products,
};
pub use assembly::join::{
    HarvestedOverhang, JoinProbe, JunctionReport, gibson_overlap, harvest_junction_overhangs,
    join as join_fragments, probe_join,
};
pub use assembly::tokens::{bin_role, normalize_enzymes, parse_bin_token, parse_prepare};
pub use assembly::{
    AssemblyResult, ComboPart, ComboSummary, FileResolver, NamedProduct, RecipeJoinProbe,
    ResolvedSource, SourceResolver, enumerate_combos, expand_glob, first_combo_fidelity_matrix,
    preview_bin, preview_digest_candidates, probe_recipe, run, run_indices,
};
pub use codon::{
    CodonTable, CodonUsage, ReverseMethod, builtin_tables as builtin_codon_tables, codon_aa,
    parse_tables as parse_codon_tables, reverse_translate, reverse_translate_optimized,
};
pub use codon_optimize::{
    Choice as CodonChoice, OptimizeOptions as CodonOptimizeOptions, OptimizeReport as CodonOptimizeReport,
    Standing as CodonStanding,
};
pub use common_features::{
    CommonFeature, DetectOptions, Detection, KINDS as COMMON_FEATURE_KINDS, MIN_SEQUENCE_LEN,
    builtin_features, csv_cell, detect as detect_common_features, detect_in_protein,
    new_feature as new_common_feature, normalize_kind, parse_csv as parse_csv_rows,
    parse_csv_features as parse_common_features_csv, to_csv as common_features_to_csv,
};
pub use common_primers::{
    CommonPrimer, MAX_PRIMER_LEN, MIN_PRIMER_LEN, PrimerHit, builtin_primers, detect_primers,
    new_primer as new_common_primer, parse_csv_primers as parse_common_primers_csv,
    primers_to_csv as common_primers_to_csv,
};
pub use digest::{digest_fragments, digest_projection, digest_resolved};
pub use dna::{complement, reverse_complement};
pub use matrix::{SubMatrix, sym_index};
pub use seqforge_fidelity::{
    Dataset as FidelityDataset, SubsetMatrix as FidelitySubsetMatrix, dataset_for_enzyme,
    junction_fidelity,
};
pub use site_clean::{
    site_hits, CleanOptions, CleanResult, CodingConstraint, CodingRegion, EnzymeCount, SiteChange,
    SitePattern, UnresolvedSite, clean_sites,
};
// Thermodynamics live in the pure, zero-dep `seqforge-thermo` crate (vendored
// seqfold). `bio → thermo` is the only cross-crate edge the primer/thermo work
// adds; `core` never depends on thermo (Tm/GC are derived, never stored). The
// thin `tm`/`gc` surface is re-exported here so `-cli`/`-app` reach it through
// `bio` without naming `thermo` directly — the same boundary shape as
// `restriction` (see docs/architecture.md).
pub use enzyme_query::{
    EnzymePreset, EnzymeQuery, parse_enzyme_query, resolve_query, resolve_query_names,
};
pub use fasta::{
    FastaRecord, FastaScan, Unpacked, is_fasta_path, read_fasta_records, scan_fasta, unpack_fasta,
    unpack_folder_name,
};
pub use molecule::{AMINO_ACIDS, detect_molecule, is_amino_acid};
pub use primer::{
    AnnealSettings, AnnealedBase, AttachmentState, DesignError, EnzymeSpec, PcrError, PcrProduct,
    PrimerAttachment, PrimerBinding, PrimerDecomposition, PrimerQc, PrimerQcPlusAnneal, anneal_tm,
    anneal_tm_span, classify_attachment, decompose_primer, enzyme_catalog, enzyme_cuts,
    find_primer_binding_sites, pcr, primer_infos, primer_qc, primer_qc_with_anneal, primer_sites,
    restriction_tail,
};
pub use primer::{
    DesignedFragment, DesignedPrimer, PrimerDesignParams, PrimerEdit, PrimerSet, design_primers,
    parse_primer_edit,
};
pub use search::{find_cut_sites, find_iupac_matches, methyl_states_for_sites};
pub use seqforge_thermo::{
    DEFAULT_FOLD_TEMP_C, FoldError, TmError, duplex_tm, gc, hairpin_dg, self_dimer_dg, tm,
};
pub use trace::{Trace, complement_base, synthetic_ab1, good_range, load_ab1, parse_ab1, read_orientation};
pub use translate::{Orf, RunOn, RunOnCodon, cds_run_on, find_orfs, translate};

use seqforge_core::{Annotations, Buffer, Document};
use std::path::Path;
use thiserror::Error;

#[derive(Debug, Error)]
pub enum BioError {
    #[error("I/O error: {0}")]
    Io(#[from] std::io::Error),
    #[error("GenBank parse error: {0}")]
    GenBank(#[from] gb_io::reader::GbParserError),
    #[error("FASTA parse error: {0}")]
    Fasta(String),
    #[error("Unsupported file format: {0}")]
    UnsupportedFormat(String),
    #[error("File is empty or contains no sequences")]
    EmptyFile,
    #[error("write error: {0}")]
    Write(String),
}

pub fn load(path: &Path) -> Result<Document, BioError> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    match ext.as_str() {
        "gb" | "gbk" | "genbank" => genbank::load(path),
        "fasta" | "fa" | "fna" | "ffn" | "faa" | "frn" => fasta::load(path),
        "sfdna" | "sfpro" => native::load(path),
        other => Err(BioError::UnsupportedFormat(other.to_owned())),
    }
}

/// Write a buffer + annotations to `path`, dispatching on extension.
/// GenBank preserves features (raw_kind, `Option` qualifiers, provenance);
/// FASTA writes the sequence only.
pub fn save(buf: &Buffer, ann: &Annotations, path: &Path) -> Result<(), BioError> {
    let ext = path
        .extension()
        .and_then(|e| e.to_str())
        .unwrap_or("")
        .to_ascii_lowercase();

    match ext.as_str() {
        "gb" | "gbk" | "genbank" => genbank::write(buf, ann, path),
        "fasta" | "fa" | "fna" | "ffn" | "faa" | "frn" => fasta::write(buf, path),
        "sfdna" | "sfpro" => native::write(buf, ann, path),
        other => Err(BioError::UnsupportedFormat(other.to_owned())),
    }
}

pub use export_files::{Exported, can_convert_to_native, convert_to_native, export_files, peptide_table_csv};
pub use native::{
    DNA_EXTENSION, PROTEIN_EXTENSION, extension_for as native_extension_for, is_native_path, scan as scan_native,
    unpack as unpack_native, write_many as write_native_many,
};
pub use peptide::{
    Bond, BondKind, Code, GroupDef, GroupKind, Library as PeptideLibrary, Peptide, Props as PeptideProps, Res,
    ResidueDef, PeptideRecord, Unpacked as UnpackedPeptides, format_features as format_peptide_features, format_look as format_peptide_look, Feature as PeptideFeature, formula_mass, join_records as join_peptide_records, parse_formula, residue_title,
    split_records as split_peptide_records, file_name_for as peptide_file_name, standard_letters, unpack_records as unpack_peptide_records,
};
