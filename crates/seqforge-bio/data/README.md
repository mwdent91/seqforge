# Common-features library

`common_features.csv` is the built-in library behind **Features → Common
Features…** and the `detect-features` / `common-features` verbs. It is embedded
into `seqforge-bio` at build time (`src/common_features.rs`).

## Columns

| column | meaning |
|---|---|
| `name` | one or two words; becomes the feature label |
| `sequence` | uppercase `ACGTN`, 5'→3' |
| `translation` | protein for a coding entry (`*` = stop codon), empty otherwise |
| `kind` | GenBank feature key: `CDS`, `promoter`, `terminator`, `rep_origin`, `enhancer`, `polyA_signal`, `RBS`, `intron`, `LTR`, `protein_bind`, `primer_bind`, `misc_recomb`, `misc_feature`, `sig_peptide`, `repeat_region`, `oriT`, … |
| `note` | one-sentence description |

`kind` is stored verbatim as the feature's GenBank key when a hit is added, so it
must be a real feature key. The list can grow: `normalize_kind` accepts any
well-formed key, and the Add tab / `common-feature-add` offer the known ones.

A row is **coding** exactly when `translation` is filled. That is every `CDS`
plus the epitope tags, cleavage sites, linkers, 2A peptides and signal peptides
(`misc_feature` / `sig_peptide`), which are detected by protein so that other
codon choices still match. Everything else is detected on nucleotides.

User entries use the same columns, in `common_features.csv` in the config
directory (next to `settings.toml`). They are added with `common-feature-add` or
the dialog's Add tab, and cannot reuse a built-in name.

## Provenance

Curated from the `genepad-commonfeatures` collection (MIT): 314 features in 20
categories, each from an NCBI GenBank record, the iGEM Registry, or a standard
public sequence. Changes made here:

- one flat table, with kinds mapped to GenBank feature keys (the source mixed
  `regulatory`, `misc_feature`, … so a promoter could be filed as either);
- names shortened to one or two words, notes rewritten in English as one sentence;
- translations computed from the sequence (alternative GTG/TTG/CTG starts are
  written as Met);
- dropped: `AAV2 Rep68` and `AAV2 Rep40` (their stored sequence is the *spliced*
  mRNA, never contiguous in genomic AAV DNA), `J23112` (identical to `J23103`),
  and the 8 bp BioBrick scar (too short to detect reliably);
- `MCK promoter` keeps its two ambiguous `N` bases (counted as mismatches).

## Fc mutation tables

`fc_mutations.csv`, `fc_mutation_patterns.csv` and `fc_mutation_categories.csv` are copied
unchanged from the antibody pipeline (`antibody_pipeline/`), so both tools say the same thing
about Fc engineering. They are embedded by `src/fc_mutations.rs` and drive the Mutations tab
and the `mutations` verb.

| file | columns |
|---|---|
| `fc_mutations.csv` | `mutation` (`L234A`: wild-type residue, EU number, new residue; `del447` for a deletion), `category`, `description` |
| `fc_mutation_patterns.csv` | `pattern_name`, `mutations` (joined by `\|`), `description`, `category` (one of the categories table; optional, an older three-column file still reads) — a named engineering set |
| `fc_mutation_categories.csv` | `category`, `display_order`, `color_hint` |

A copy of any of the three in the config directory (next to `settings.toml`) replaces the
shipped one; a file that does not parse is an error that names it. A set is reported when the
sequence has every one of its residues at their EU numbers and at least one of them is a
difference from the wild type of the same isotype; where one set contains another only the
larger is reported.

## Reference constant regions

`constant_references.csv` is the table of reference constant regions the numbering of an
antibody's constant domains finds a chain's isotype and species by (`src/antibody_refs.rs`
reads it; the rows were generated once from the BioCSharp `AntibodyData.IGSequences` table).

| column | meaning |
|---|---|
| `name` | `species isotype`: `human IgG1`, `mouse kappa`, `rat IgG2a`. It is what the Mutations tab shows. |
| `chain` | `heavy` or `light` |
| `via` | The family that gives it its numbers: `heavy` (EU, through human IgG1), `kappa` (through human kappa), `lambda` (through human lambda 1, Kabat 107A–215 from IMGT's IGLC table) or `none` (found, not numbered) |
| `sequence` | The constant domains in amino acids: CH1, hinge, CH2, CH3 for a heavy chain, CL for a light one |

Human IgG1, human kappa and human lambda 1 define the numbers and have to stay. Every other row is
aligned end to end to the defining reference of its family once, takes the numbers of the residues
it lines up with, and is then used to number the chains it matches best; so a new species or
isotype is one more row, and a hinge that differs a lot gets a best-effort numbering.

A copy named `constant_references.csv` in the config directory (next to `settings.toml`) replaces
the shipped table; Tools → Mutation settings… → References edits it (`constant-references`,
`constant-reference-set`, `constant-reference-remove`, `constant-references-reset`).

## The tables are files in the install directory

`liability_rules.csv`, `motif_rules.csv`, `antibody_regions.csv`, `fc_mutations.csv`, `fc_mutation_patterns.csv`,
`fc_mutation_categories.csv`, `constant_references.csv`, `peptide_residues.csv`,
`peptide_groups.csv`, `feature_kinds.csv`, `common_features.csv` and `common_primers.csv` are the
copies here, shipped inside the program. At startup the program writes each one to the `data`
folder beside it, and from then on that file is the table: the settings dialogs, the command line
and a hand edit all change it, and there is no separate "user" copy.

The tables are plain, fully editable files: no row is locked, and the program never changes an
existing file on its own (a file that is missing is written from the shipped table). **Settings →
Restore Defaults** puts any one file back to the table the program ships (it rewrites the file
whole, after warning that your changes to it are lost); `config-csv-restore --table <name>` does
the same from the command line. Edit the files here to change what ships.
