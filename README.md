# SeqForge

[![CI](https://github.com/cmoscy/seqforge/actions/workflows/ci.yml/badge.svg)](https://github.com/cmoscy/seqforge/actions/workflows/ci.yml)

A Rust-based sequence viewer for molecular cloning workflows, with an embedded terminal and a unified command layer — every operation is invokable from both the GUI menu and the terminal.

https://github.com/cmoscy/seqforge

> **Status:** v0.2 editor tagged (`v0.2.0`); v0.3 assembly **A1** (workbench + `assemble`/`digest`) and fidelity **F1** (Tatapov/Potapov overhang %) are in-tree. Gibson / overhang design still next. Still pre-1.0. See [ROADMAP.md](ROADMAP.md) for per-track detail.

---

## Install

**Windows, without building:** download `SeqForge-<version>-setup.exe` from the [latest release](../../releases/latest) and run it. It installs for your user only (no administrator rights), and SeqForge tells you when a newer version is out (**Help → Check for Updates…**). Windows may warn that the installer is unrecognized: **More info → Run anyway**. Maintainers: see [docs/releasing.md](docs/releasing.md).

### Building from source

**Prerequisites:** Rust toolchain via [rustup](https://rustup.rs). The repo pins Rust **1.95.0** in [rust-toolchain.toml](rust-toolchain.toml); rustup installs it automatically on first `cargo` invocation. On Linux you also need the usual GUI build packages (see CI). On Windows, rustup's default MSVC toolchain needs the Visual C++ build tools.

```bash
git clone https://github.com/cmoscy/seqforge.git
cd seqforge
cargo build --release
./target/release/seqforge-app   # Windows: target\release\seqforge-app.exe
```

For a quick debug build (contributors):

```bash
cargo run -p seqforge-app
```

> **Note:** use `cargo build` (not `cargo build -p seqforge-app`) so the `seqforge` CLI binary is built alongside the app. The embedded terminal automatically adds it to `PATH` — no install step needed.

### Making `seqforge` available system-wide (optional)

To also use `seqforge` from any terminal window (not just the embedded one), install it via the GUI or a single flag:

**From the GUI:** `Tools → Install 'seqforge' CLI to PATH`

**Headless / scripted:**
```bash
./target/release/seqforge-app --install-cli
```

Both methods put the bundled CLI on your user `PATH`. On macOS and Linux that is a symlink into `/usr/local/bin` (if writable) or `~/.local/bin`. On Windows it copies `seqforge.exe` into `%LOCALAPPDATA%\SeqForge\bin` and prepends that directory to the user `PATH`. After updating the app, re-run either to refresh.

---

## Usage

### GUI

Open the app, then use the file browser on the left to navigate to a `.gb` or `.fasta` file. Double-click to open it in the viewer.

The viewer shows the dual-strand sequence in high-contrast ink, a position ruler, and stacked annotation bars. The **Inspector** (**Features · Cut sites · Primers**) lists annotations; the **Restriction Sites** panel (`⌘E`) shares the CLI enzyme grammar. Primers show as a map overlay with thermo QC. Map selection highlights the matching Inspector row (and switches tabs unless `inspector.follow_selection = false`).

From **Cut sites**, **Digest** opens a read-only **Fragments** list over the source buffer. For cloning, **File → New Assembly…** builds a recipe of bins (Digest / PCR / AsIs → Ligate or Golden Gate); optional fidelity % appears on the join strip. Products open as normal sequence tabs. Depth: [plans/assembly.md](plans/assembly.md), [plans/fidelity.md](plans/fidelity.md).

**Ctrl+N** (File → New…) asks whether to make a linear DNA sequence, a circular plasmid or a
protein. In a sequence, **Ctrl+C** copies the selection (a DNA's 5' strand, a protein's residues),
**Ctrl+Shift+C** copies the amino acids of the selected DNA, read in frame 1 from its first base,
and **Ctrl+Alt+C** copies its 3' strand, still read 5' to 3' (`copy --reverse`). The amino
acids paste into a protein document (Ctrl+N, then Ctrl+V). A DNA selection's right-click menu
also has **Open Translation in New File**. On macOS Ctrl is Cmd.

### Terminal (embedded)

The bottom pane is an ordinary shell — no special prefix or syntax. It only
differs from any other terminal in that `SEQFORGE_SOCKET` is already exported,
so `seqforge` commands typed there route to the live window automatically (see
[CLI](#cli-standalone-or-from-any-terminal) below).

### CLI (standalone or from any terminal)

The `seqforge` binary works with or without the GUI open. What decides whether a
verb needs a running window is **which document it addresses**, not which verb it
is (ROADMAP decision 27).

Most verbs take a document target:

| target | meaning |
|---|---|
| `--in <path>` | open that file in this process. **No GUI needed.** |
| `--view <n>` | a specific tab in the running SeqForge (ids come from `seqforge buffers`) |
| *omitted* | the running SeqForge's active tab |

The two flags conflict — `--in` with `--view` is rejected by the argument parser,
and by the socket handler for callers that bypass it.

A bare positional path is sugar for `--in`, so the two forms below are the same
request:

```bash
seqforge info plasmid.gb              # sugar
seqforge info --in plasmid.gb         # canonical
seqforge info                         # the running viewer's active tab
seqforge info --view 3                # a specific tab
```

**Reading a file needs nothing running:**

```bash
seqforge info plasmid.gb
seqforge translate plasmid.gb --start 0 --end 30
seqforge orfs plasmid.gb --min-aa 30
seqforge digest plasmid.gb --enzymes EcoRI,BamHI
seqforge primers list plasmid.gb
seqforge primers find plasmid.gb GCGTAC     # sugar for find-primer-sites

seqforge list-features --in plasmid.gb
seqforge list-primers  --in plasmid.gb
seqforge find GAATTC   --in plasmid.gb
seqforge enzymes unique --in plasmid.gb
seqforge find-primer-sites --oligo GCGTAC --in plasmid.gb

seqforge tm GGGACCGCCT                # the exception: addresses no document at all
```

`--in` is **headless by definition**: it resolves in this process against a
workspace that exists for one request. Any view state the verb sets — the enzyme
set, the cursor, the search — is scoped to that request and discarded with it.
So `--in` never touches a running viewer, even if that viewer has the same file
open; use `--view`, or `open` the file first, to act on the session's copy.

Ids in a `--in` result (`FeatureId`, `PrimerId`) are **scoped to that one
invocation** for the same reason. They name entries in a workspace that dies with
the process, so an id read from a file cannot be passed as `--id` to a verb
targeting a running session — mint it from that session instead (decision 12).

### Common features

A built-in library of ~310 well-known elements — promoters, terminators, origins,
resistance and selection markers, fluorescent proteins, reporters, tags, cleavage
sites, recombination sites, primer sites, AAV / lentiviral parts — as
`name, sequence, translation, kind, note` (`crates/seqforge-bio/data/common_features.csv`).
Your own entries live beside `settings.toml` in `common_features.csv`.

```bash
seqforge detect-features plasmid.gb                  # what is in this sequence?
seqforge detect-features plasmid.gb --kind promoter --min-identity 0.85
seqforge detect-features --view 2 --add              # annotate the new hits (one undo step)
seqforge detect-features --view 2 --add --only EGFP --only "loxP@1250"
seqforge common-features cas9                        # browse (name / kind / note)
seqforge common-features --kind CDS --full           # include sequence + translation
seqforge common-feature-add --name "Lab Tag" --sequence GAATTCGAATTCGGATCC --coding
seqforge common-feature-edit "Lab Tag" --new-name "Lab Tag 2" --note "FLAG-like tag"   # change fields of your own entry
seqforge common-feature-remove "Lab Tag"
```

**Coding** entries (genes, tags, peptides) match on the *protein* in all six frames,
so codon choice does not matter and natural alleles / point mutants are tolerated down
to `--min-protein-identity` (default 0.95; `1.0` = exact translation). Everything else
matches on nucleotides, both strands, within `--min-identity` (default 0.90; features
under 20 bp must match exactly). Hits are circular-aware (they may wrap the origin);
near-identical same-kind hits at one locus collapse to the best (`--all` shows every
one); a hit that duplicates an existing feature is reported as `annotated` and skipped
by `--add`. The GUI equivalent is **Features → Common Features…**, whose Detect,
Browse and Add tabs run exactly these verbs.

### Removing restriction sites

Clear a sequence of the recognition sites of a set of enzymes — both strands, overlapping
sites solved together, across the origin of a circular molecule — by changing as few bases
as possible and never creating a new site for any enzyme in the list. Choose the enzymes with
a saved list (`--list`) or a one-time comma/space-separated list (`--enzymes`; names, or a
preset such as `golden gate`). The GUI equivalent is **Tools → Remove Restriction Sites…**,
which ends with a results window (counts per enzyme before and after, every change, anything
that could not be removed).

```bash
seqforge clear-sites --view 2 --enzymes "EcoRI, BsaI, BsmBI"           # edit the open document (one undo step)
seqforge clear-sites --view 2 --list "Golden Gate" --preserve-aa        # coding bases change only synonymously
seqforge clear-sites gene.gb --enzymes BsaI --dry-run                   # report only
seqforge clear-sites gene.gb --enzymes BsaI --out gene_clean.gb         # write a cleaned copy
seqforge clear-sites-batch --all-open --enzymes BsaI                    # every open document, in place
seqforge clear-sites-batch --dir ./parts --out-dir ./parts_clean --enzymes BsaI --recursive
```

The batch form (the dialog's **Apply to** choice) cleans many documents with the same enzymes:
every document open in the session (each edited in place as its own undo step; proteins are
skipped), or every sequence file in a folder, where the cleaned copies are written to `--out-dir`
(never the folder being cleaned) and the originals are not touched. One failing file does not
stop the rest; `--dry-run` reports without editing or writing.

`--preserve-aa` (off by default) keeps the protein unchanged: bases inside coding features
(per the feature-kinds table's *translate* flag) change only to synonymous codons, other bases
are free, and a sequence with no CDS annotated is read as one reading frame from base 1. A
spliced coding feature (a real gap between its pieces) is locked rather than guessed at. The
edit changes bases only — no feature or primer moves.

### Feature kinds

What kinds of feature exist — each GenBank key's display name, its default color on
dark and on light themes, and whether its features are translated under their bar —
is one table, `feature_kinds.csv` beside `settings.toml` (seeded from the shipped
defaults). It replaces the old hard-coded kinds and the per-theme feature colors.

```bash
seqforge feature-kinds                                   # list the table
seqforge feature-kind-set --key mat_peptide --name "Mature peptide"     --color "#2ecc71" --color-light "#27ae60" --translates true
seqforge feature-kind-set --key CDS --color "#00bfa5"    # a system kind: colors only
seqforge feature-kind-remove mat_peptide
seqforge feature-kinds-reset                             # back to the shipped table
```

A few **system** kinds (`CDS`, `gene`, `source`, `misc_feature`) are load-bearing: they can
be recoloured but not renamed, retyped or removed, and are put back (keeping your
colors) whenever the file is loaded without them. The GUI equivalent is
**Features → Edit Feature Kinds…**. A feature can still carry its own color.

### Themes: the whole look, in one portable file

A theme (`themes/<name>.toml`) holds every color — the sequence palette **and** the
application's own panel, dialog, field, button, border, text and accent colors
(`[interface]`) — plus the look settings that were in `settings.toml` (`[view.font]`,
`[view.editor]`, `[view.minimap]`, `[view.translation]`: text sizes, spacing, bases per
line, track and cut-site spacing, minimap geometry). Copy one file to another machine,
import it, choose it, and the look comes with it. A theme without a `[view]` leaves the view
settings in `settings.toml` shared by all themes; the Settings dialog's *This theme also
carries the view settings* switch (or `theme-save`, which always writes them) opts in.

```bash
seqforge themes                                   # the themes and which is active
seqforge theme-save "Big print"                   # copy the active look under a new name
seqforge theme-export look.toml [--theme NAME]    # one portable file
seqforge theme-import look.toml [--name NAME]     # checked whole first: a bad key changes nothing
seqforge theme-delete "Big print"
seqforge config-set theme "Big print"             # choose it
seqforge config-set colors.interface.panel "#20242b"   # an application color
```

In **Edit → Settings…** everything is a collapsed section on open; the *Interface* section
edits the application colors, and *Save, share & delete themes* wraps the verbs above.
Feature-kind colors live in `feature_kinds.csv`, not in theme files.

### The sequence menus: Primers, Enzymes, Translations, Features

Each menu starts with a show/hide switch for that kind of sequence part, and the same
four switches are the square buttons above every sequence (right-click one for its
menu). From the command line:

```bash
seqforge display --primers false --enzymes false     # hide primer arrows and cut sites
seqforge display --translations true --orfs true     # show translations, and all ORFs
seqforge display --orf-min-aa 60 --orf-stop-to-stop true
```

The ORF defaults new views open with are settings: `config-set translation.min_orf_aa 60`
(also `translation.show_orfs`, `translation.orf_stop_to_stop`, `translation.orf_forward_only`).

### CDR grafting

**Tools → CDR Graft…** (for the active antibody protein) grafts the CDRs onto a human (or other
species') germline framework. It ranks the frameworks by identity to the donor, shows the grafted
sequence with the CDRs marked and lists the **Vernier zone** with the back-mutation that would
restore the donor's residue at each position; tick the ones to apply, then **Build**.

```bash
seqforge cdr-graft mouse_vh.gb --scheme kabat                      # ranked acceptors, CDRs, Vernier zone
seqforge cdr-graft mouse_vh.gb --scheme imgt --v-gene IGHV1-69*01   # graft onto a chosen V gene
seqforge cdr-graft mouse_vh.gb --scheme kabat --back-mutate H71 --back-mutate H94 --out graft.fasta
seqforge cdr-graft --view 2 --scheme kabat --build                  # open the graft as a new protein
```

The CDRs are the donor's as the chosen numbering defines them; the Vernier positions are defined in
Kabat numbering whichever you choose. A library of every combination of back-mutations is not made.

### Assembly design

**File → Assembly Wizard…** plans a restriction-ligation, Golden Gate or Gibson assembly: pick the
method and the parts (backbone first, in joining order), say how each is made (as it is, cut with
enzymes, or by PCR with primers designed for the method), and **Preview** the overhangs or overlaps,
the primers to order and the product before **Build** opens it.

```bash
# Gibson: cut the vector once, amplify the insert with at least 20 bp of homology on its primers
seqforge assembly-design --method gibson vec.gb@EcoRI insert.gb@pcr:101-900 --min-overlap 20
# Golden Gate: a BsaI destination vector and two PCR parts, overhangs chosen for the best fidelity
seqforge assembly-design --method golden-gate --enzymes BsaI dest.gb@BsaI a.gb@pcr b.gb@pcr
# Restriction ligation: the backbone runs round from the insert's 3' enzyme to its 5' one
seqforge assembly-design --method ligate vec.gb@BamHI..EcoRI insert.gb@pcr:51-450+EcoRI..BamHI
seqforge assembly-design --method gibson --build buffer:1@NdeI buffer:2@pcr   # on open documents
```

A part is `SOURCE[@HOW]`: `SOURCE` is a file, `buffer:<n>` or an open document's name, and `HOW`
is nothing (as it is), a digest `ENZ1..ENZ2` (or `ENZ`), or `pcr[:START-END]`
(`pcr:START-END+ENZ1..ENZ2` also cuts the product, for a ligation). With `--build` the primers are
added to the source documents and the product opens; without it nothing changes. `--overhangs
AATG,,GCTT` types the Golden Gate overhangs (blank = chosen); `--min-overlap` sets the fewest bases of Gibson homology (the design lengthens it, up to 40, until it melts at 50 degrees C).

### Sanger reads

An `.ab1` file also opens on its own (File → Open, the Files pane, `seqforge open read.ab1`): its bases with the
chromatogram and per-call quality, no reference needed. It opens unsaved, like any new alignment, so **File → Save** keeps it as an alignment.

SeqForge's own file types are **`.sfdna`** (nucleotides, linear or circular), **`.sfpro`** (a protein),
**`.sfaln`** (an alignment) and **`.sfpep`** (a peptide). A `.sfdna` / `.sfpro` is a readable JSON file
holding the sequence, topology, features (with their custom colors) and primers; the rest (cut sites,
liabilities, reading frames) is worked out again on opening. GenBank and FASTA open and save as ever;
in the app, **Save** on a document from one of those asks where to save it as `.sfdna` / `.sfpro`
(Save As still offers GenBank and FASTA as exports).

You can also **drag files onto the window** to open them (a dropped folder opens in the Files pane).

**Tools → Align…** (the same dialog as every other alignment: pick the reads and a **Ref** reference) aligns sequencing reads to reference sequences (open
documents or files), one alignment tab per reference. A read is an `.ab1` trace or a sequence in a
FASTA or GenBank file (no chromatogram for those). Poor-quality ends of a trace are trimmed, a read
that ran the other way is turned round, mismatches are marked, and the chromatogram is drawn under
each read that has one (a button at the top right of the tab hides it). The pairing is
**Automatic** (the default: local for a read much shorter than its reference, global when they are
alike in length, as with whole plasmids), **Global** or **Local** (`--mode`). With several
references each read goes to the one named in its file name, else the one it shares the most
sequence with, or to the one you pick.

```bash
seqforge trace-align reads/ --reference plasmid.gb --open                  # a folder of reads, one reference
seqforge trace-align reads/*.ab1 --reference alpha.gb --reference beta.gb  # several references, sorted automatically
seqforge trace-align a.ab1 b.ab1 --reference alpha.gb --reference beta.gb --pair b=beta
seqforge trace-align reads/ --reference plasmid.gb --out results/          # save .sfaln files (chromatograms included)
seqforge trace-align whole.fasta --reference plasmid.gb --mode global      # a whole-plasmid read, end to end
seqforge align-view --set mismatches=true --set traces=true                # the tab's display switches
seqforge align-view --set columns-per-line=0                               # blocks fit the window (or N columns)
```

### Designing primers

**Primers → Design Primers…** designs a forward and a reverse primer that amplify the selected
region (the whole sequence if nothing is selected), under limits you set for length, Tm, GC
content, GC clamp, runs of one base, hairpins and 3' pairing. It lists ranked sets; add the chosen
one to the sequence, or copy it as a table. Point mutations are built in by overlap-extension PCR
(a pair of mutagenic primers per change, and the fragments that join), and the outer primers can
carry 5' tails: an overlap with the neighbouring part and/or a restriction site.

```bash
seqforge design-primers gene.gb --start 100 --end 900                         # ranked sets, as JSON
seqforge design-primers gene.gb --tm-opt 62 --gc-min 45 --gc-max 55 --slack 0 # exact ends, tighter limits
seqforge design-primers gene.gb --mutation T251A --mutation del400-402        # overlap-extension mutagenesis
seqforge design-primers gene.gb --fwd-tail GGGCCC --rev-enzyme EcoRI          # tails
seqforge design-primers --view 2 --add --set 2                                # put set 2 on the open document
```

Mutation forms: `A123G` (base 123 is A, checked, becomes G), `120-125:ACGTAC` (replace a range),
`del120-125`, `ins120:ACG` (insert after 120); positions count from 1.

### Common primers

A library of well-known primers (T7, T3, SP6, M13, pGEX, CMV, BGH, …) plus your own in
`common_primers.csv`. **Primers → Common Primers…** finds them on the open sequence and
adds the ones you tick (or all of them) as primers bound where they were found.

```bash
seqforge common-primers t7 --full                        # browse
seqforge detect-primers plasmid.gb                       # which of them anneal here?
seqforge detect-primers --view 2 --add                   # add them all (one undo step)
seqforge detect-primers --view 2 --add --only T7 --only "M13 rev@1500"
seqforge common-primer-add --name "Lab fwd" --sequence GATTACAGATTACAGGCATG
seqforge common-primer-edit "Lab fwd" --note "sequencing primer"
seqforge common-primer-remove "Lab fwd"
```

### Alignment

```bash
seqforge align a.gb b.gb c.gb --out alignment.sfaln                 # multiple alignment of files
seqforge align reads.fasta --format clustal --out reads.aln         # every record of a FASTA
seqforge align                                                      # the open documents
seqforge align buffer:1 buffer:3 --penalize-end-gaps                # specific open documents
seqforge align a.fasta b.fasta --kind pairwise --mode local         # best-matching stretch of two
seqforge align reads/*.fasta --reference plasmid --mode local       # each read to a reference
seqforge align a.fasta b.fasta c.fasta --refine 3 --consensus-out cons.fasta
seqforge align a.fasta b.fasta --open                               # show it as a tab in the app
```

Three kinds: **multiple** (the default; a progressive alignment — nearest sequences first,
affine gap costs — that `--refine N` improves with N rounds of realigning each sequence
against the rest), **pairwise** (exactly two), and **to a reference** (`--reference`, a
name or 1-based number; every sequence is aligned to it on its own and stacked on its
columns). `--mode auto` (default) chooses for each pair from the lengths: global when the
shorter sequence is at least half the longer, local when it is shorter than that;
`--mode global` always goes end to end and `--mode local` keeps only the best-matching stretch. `--match`, `--mismatch`, `--gap-open`, `--gap-extend` set the
scores; gaps at the ends are free unless `--penalize-end-gaps`. Nucleotides only.

The reply carries the aligned rows, the consensus, and identity, similarity and alignment
score for every pair. *Similarity* counts identical bases plus transitions (A↔G, C↔T) and
anything involving `N`; a transversion is a mismatch. The consensus is called at
`--consensus-threshold` (default 0.5), with IUPAC codes unless `--consensus-n`.

`--out FILE.sfaln` saves an **alignment document**: the aligned rows, where each came from,
the method and scores, the consensus settings and the display settings, as JSON. It opens
again beside the sequences (`seqforge open x.sfaln`, or File → Open), as it was: features,
primers and notes are kept, and reads from `.ab1` files carry their chromatograms inside the
file, so it shows them even if the `.ab1` files are gone. Saved alignment tabs are reopened at
the next launch. `--out` also writes
aligned FASTA or Clustal (`--format`; a single read also saves as GenBank or FASTA, bases only,
and the file name's extension decides what is written). Circular sequences (a GenBank
file's LOCUS line says so; a FASTA is linear) are turned to start together before aligning, the
second reverse-complemented if it is on the other strand. `--topology SEQUENCE=circular|linear`
(repeatable; `trace-align` takes it for its references) says what a sequence is whatever its file
says, so a plasmid's contig FASTA is aligned around the circle with `--topology contig.fasta=circular`
(the Align dialog's **Circ** box). Linear sequences are compared as written. `reveal PATH` shows a file or folder in the system file
manager (the Files pane's right-click **Show in Explorer**).

The Files pane's right-click menu on a file also has Open, Export File…, Duplicate File, Rename File…,
Copy File Name, Copy File To…, Move File…, Show File Extensions and Delete (to the Recycle Bin). The disk actions are
`seqforge files --action duplicate|rename|move|copy|delete|open-folder PATH [--to NAME-OR-FOLDER]` (never
overwriting). Each row has an icon for what the file is (DNA, protein, alignment, peptide, trace).
Documents that are open but not in the folder shown are listed under it: **Saved elsewhere** (opened from another
location) and **Unsaved** (new, no file yet); a click brings the tab forward.

**A file's own look**: the sliders button at the top left of a sequence or peptide edits the colors, text sizes and
spacing of that file alone and saves them in the file (`.sfdna`, `.sfpro`, `.sfpep`); **Reset to app defaults** drops
them. On the command line: `seqforge look KEY VALUE` (same keys as `config-set`), `seqforge look` to list and
`seqforge look --reset [KEY]`.
**Several files can be selected** (Ctrl-click toggles one, Shift-click takes the range from the last one
clicked, a right-click on a file outside the selection selects just it); the right-click menu then exports
the selection **as One File** (a multi-record FASTA or GenBank, or one `.sfpep` for peptides; the save box
picks the type) or **Each as a Separate File** into a folder you choose, in GenBank (keeps features and
primers), FASTA or SeqForge format. A multi-sequence FASTA counts for all its records; alignments and traces
are left out and named in a message. The command line does the same without the app:
`seqforge export-files A B C --to OUT [--combine] [--format fasta|genbank|native] [--overwrite]`; a batch
never replaces a file (a taken name gets a number) and a combined file is refused if it exists unless
`--overwrite`.
The same menu also has Duplicate Files, Copy File Names (one per line, or tab-separated, for pasting into a spreadsheet), Copy Files To… and Move Files….
**File → Open Recent File** and **Open Recent Location** reopen a recent file or a recent folder of the pane.

In an alignment tab, **drag over the letters to select** a block of sequences and
columns (click a name for a whole sequence, a feature or primer bar for its stretch, the
ruler or consensus for whole columns; Shift extends; Ctrl+A / Escape / Ctrl+C select all /
clear / copy). `align-select` sets the selection (`--rows 2-4 --start 10 --end 40`, `--all`,
`--clear`) and `align-copy` returns it as FASTA (`--ungapped`, `--out`). Each sequence's
**features, primers and restriction sites** can be drawn beneath it — off by default, in the
Display section of the pane (`align-view --set features=true primers=true enzymes=true
enzyme-set=unique`); they are kept with the alignment, including in `.sfaln`.

GUI: **Tools → Align…** has the sequence type (nucleotide or protein — only
documents and files of that type are offered, starting on the type of the active
document) and a darker box of the sequences to pick from: the open documents, the files of the
project folder and files added from the computer (GenBank, FASTA or `.ab1` traces). A check mark
aligns a sequence; **Circ** says it is a circular plasmid (as its file says, unless changed);
**Ref** makes it the sole reference of the whole alignment (the drop-downs
are then unavailable); otherwise a drop-down gives one sequence a reference of its own. Two sequences are aligned as a pair, more as a multiple
alignment, and with a reference each is aligned to it (reads and traces the sequencing-reads
way, above). The options on the right (refinement, pairing, scores with *Reset to defaults*,
trimming, consensus) are grayed out when the picks do not use them. The result opens as an
alignment tab. The tab draws the alignment in blocks with a pane on the right: scores, identity and
similarity (against the reference, or all pairs) and, for a pair or each sequence against a
reference, the **counts** — how many columns are identical and how many identical or similar, out
of the columns of the aligned stretch (`identical`, `similar` and `total` in the `align` reply), display options (columns per line, names,
ruler, position numbers, match line, consensus row, base colors, conservation shading, dots
for matches, and the symbols for match / similar / mismatch / gap / conserved), the consensus
settings, **Make sequence** (the consensus as a new document), and Save / Export. Defaults
for all of it are in **Settings → Alignment**.

**Circular sequences** are aligned as circles. Two circular sequences about as long as each other
(two copies of one plasmid) are turned before aligning: the second is reverse-complemented if it is
on the other strand and rotated to start where the first starts, found by shared 12-mers, so they
line up end to end whatever their origins; a note in the pane says what was done, and features and
primers are turned with the sequence. Against a circular reference (`--kind reference`, and
sequencing reads on a plasmid), a sequence at most half its length may run across the origin: it is
laid whole on the reference carried on past its end, with the features there drawn again. Linear
sequences are never turned.

Open alignments are driven by `align-show`, `align-view --set KEY=VALUE … [--reset]`,
`align-save --out FILE [--format sfaln|fasta|clustal]`, `align-consensus [--out FILE]` and
`align-close`; each takes `--id` (default: the alignment tab in front).

### Peptides

**File → New → Peptide** opens the peptide editor (GUI only: it has no command-line verbs). The tab is
split in two. The top is a picture of the chain from the N-terminus to the C-terminus: residue
circles colored by side chain, branches hanging below, modifications on top, bonds (disulfides,
lactams) arching over. The button at the top right of the picture wraps it to the width of the
pane: the chain then snakes (to the right, down at the edge, back to the left, and so on), each line
as tall as its branches need. Right-click (or double-click) a residue, or click a branch piece, an end or a bond, for its menu; a plain click on a residue only highlights it: change the
residue (the 20 amino acids, D forms, X, or a non-natural residue), switch L and D, add modifications
or a branch (linkers, fatty acids, labels, caps), bond it to another residue, insert or delete.
The bottom is the same peptide as one line of text; edit either and the other follows:

```text
NH2-A(Aib)YMWTSSSGK{PEG4-BrAc}GGGGS(aMeLeu)-COOH
```

| piece | meaning |
|---|---|
| first / last item | the N- and C-terminus (`NH2`, `Ac`, `Pal` … / `COOH`, `NH2`, `OMe` …); always present, and the only places with a hyphen (residues are written together; hyphens between them are read too) |
| `A` / `a` | an L / D amino acid; `X` is unknown |
| `(Aib)` | a non-natural residue from the residue table |
| `K[Ac]` | a modification of the side chain |
| `K{PEG4-BrAc}` | a branch off the side chain: linkers, fatty acids, labels and caps joined by `-` |
| `C^1 … C^1` | two residues with the same ring number are bonded (Cys-Cys disulfide, Lys-Asp/Glu lactam, else a crosslink) |
| `cyc … cyc` | as first and last item: joined head to tail |

A `.sfpep` file holds that line, plus any features (comments on a residue or a range) on `@a-b text` lines after it (`@3 the acylation site`, `@3-6 the helix`); opening it rebuilds the picture. Select residues (Shift-click for a range, in chain order; Ctrl-click to add one) and right-click → **Add feature…** to write one: the **Features** tab beside Peptide on the right lists them, and clicking an entry highlights its residues. What the right-click menu offers applies to every selected residue, with a warning. It may instead hold
several peptides, each after a `>name` line (like a multi-sequence FASTA): opening such a file offers to
unpack it into a folder of one-peptide files or to open them all as tabs, and **File → Save All Peptides
to One File…** writes one. The Properties
pane on the right gives the atomic formula (select it, or press Copy), monoisotopic and average mass, [M+H]⁺ to [M+3H]³⁺, net charge (at the pH set
in Settings → Peptide), pI, ε280 (Trp, Tyr, disulfides), A280 of 1 mg/mL and GRAVY. The residues and
groups behind the menus are two CSV tables, `peptide_residues.csv` and `peptide_groups.csv`, in the `data` folder of the install directory; every row is editable and removable, and **Settings → Data tables → Restore Defaults** rewrites either file from the program's defaults (after warning you). They are edited in **Tools → Peptide library…**, where each row is just a formula and the masses are worked out from it (for a residue, linker, fatty acid, label or cap give the free molecule, e.g. `C7H16N2O2` for N-methyllysine; the water lost on joining is subtracted for you). On a protein,
right-click the sequence → **Peptide from Selection**. Font size and pH are in Settings → Peptide,
the colors in Settings → Appearance → Peptides; the picture's background is the Sequence panel
background in Settings → Appearance.

### Proteins

A document is **DNA or protein for its whole life**: a protein is never edited into DNA —
it is translated or reverse-translated into a *new* document. A protein opens from a
`.faa` file, a FASTA of amino acids, or a GenBank record whose LOCUS says `aa`; **File → New
→ Protein sequence** (`new --protein`) starts an empty one.

A protein is one row of residues, colored by a scheme chosen in Settings → Appearance →
Amino acids — *single color*, *default* (uncharged, aromatic, polar, positive,
negative), *RasMol*, *polar / nonpolar*, *hydrophobic / hydrophilic*, *charged / uncharged*,
*positive / negative* (a third color for uncharged residues) or *per residue*; the colors
offered follow the scheme, the highlighting schemes leave the other residues white (a light gray on a light theme),
and the
same colors paint a protein alignment. A protein has a ruler, features, find, and
the usual editing, typing and pasting restricted to amino acids. Everything about
nucleotides — enzymes, primers, reading frames, reverse complement, circular topology —
is switched off, and the verbs say so (`digest … works on DNA; this document is a
protein`), except **Features → Common Features…** (`detect-features`), which checks a protein
against the library's coding entries — tags, fluorescent proteins, domains — by their
translations, to the same minimum protein identity (nucleotide-only entries cannot occur in
one). Feature kinds include UniProt-style types (domain, region, motif, active site,
binding site, signal, transmembrane, helix, strand…), editable like any other kind in
**Features → Edit Feature Kinds…**.

A protein's inspector shows **Features** and **Properties** (no Enzymes or Primers). The
Properties tab, like SnapGene's, gives length, molecular weight, extinction coefficient
(cysteines reduced, and in disulfide bonds), absorbance of a 1 mg/mL solution, isoelectric
point, charge at a pH (a drop-down) and the amino-acid composition — for the whole protein
and, in a second column, for the selection; with more (aliphatic and instability indices,
GRAVY, residue-group counts) below. The calculations are Pace's extinction coefficients,
Kozlowski's isoelectric-point bisection, Henderson–Hasselbalch charge, Guruprasad's
instability index and Kyte–Doolittle hydropathy. **Settings → Protein** chooses the pK
scale (default **Bjellqvist**, the one ExPASy uses; EMBOSS, Lehninger, IPC, Grimsley and
others), the default pH, average or monoisotopic masses, and what the tab shows.
`protein-properties` is the same calculation on the command line.

**Antibody numbering.** A **numbering button** beside the features button above a protein turns the numbers on and off,
and its right-click menu is **Tools → Antibody numbering**, which has two checkboxes, *Variable domains*
and *Constant regions (EU)*, and a radio list of the variable-domain scheme (IMGT by default;
`display --numbering`). Constant regions alone (`eu`) draw the EU numbers of an antibody's constant regions just above the residues: the
domain (CH1, hinge, CH2, CH3, CL) named over a colored bar, the number at the start of each
domain and at every tenth. It works on **any piece** — a whole chain, an Fc fusion without CH1, a lone
CH2–CH3, a variable domain plus its constant region — because each stretch is aligned to
a reference constant region (human IgG1–4, κ, λ; mouse IgG, κ, λ) and takes the number of
the residue it lines up with; extra residues get an insertion letter (`235A`), a missing one
leaves a gap (IgG2's 236). The numbers are the human IgG1 heavy (EU 118–447) and κ light (108–214)
constant regions, and for λ Kabat's 107A–215 as IMGT tabulates them for IGLC (169, 201 and 202
unassigned); every other isotype and species is numbered through its own closest reference, so
a mouse or alpaca hinge is numbered too. The hinge of IgG2–4 and of other species follows the
alignment, not a published table. The references are a table you can add to (rat IgG, rabbit κ…):
**Tools → Mutation settings… → References** (`constant-references`, `constant-reference-set`,
`constant-reference-remove`, `constant-references-reset`), kept as `constant_references.csv` in the
config directory; a new row needs a name (`species isotype`), a chain, the family that numbers it
and the sequence.
`number` is the same on the command line, and Settings → Protein sets what new views start
with. **Variable domains** are numbered too, in the scheme you choose: **Tools → Antibody
numbering → IMGT / Kabat / Chothia / Martin / AHo** (`display --numbering imgt…`, or `number
--scheme imgt…`; add `-v`, as in `kabat-v`, for the variable domains alone, without EU on the
constant regions). SeqForge finds each variable domain (VH, VL, each of an scFv's) by aligning
the sequence to germline V and J genes, and gives the framework residues the IMGT positions
of the germline residues they line up with; the CDRs are then numbered by each scheme's
own rules. The scheme rules are a port of ANARCI's, and the germlines are ANARCI's tables
(human and mouse, and the other species it carries), so there is no HMMER or Python
involved and it works the same on macOS, Windows and Linux. Constant regions in the same
sequence stay in EU numbering. A variable domain is shown with its framework and CDR
regions, bars colored for the three CDRs.

```bash
seqforge number --in fusion.faa                      # EU numbers of every residue found
seqforge number --in fusion.faa --out numbers.tsv    # …as a table
seqforge liabilities --in ab.faa --min-severity medium --out hits.tsv   # sequence liabilities
seqforge liability-rules                              # the rules the scan applies
seqforge cdrs --in ab.faa --scheme kabat              # the CDRs under a CDR definition
seqforge motifs --in p.faa --classes Tag,Cleavage      # sequons, protease sites, tags…
seqforge motif-rules                                  # the motif table
seqforge mutations --in ab.faa --scheme kabat --include-germline   # isotype, germline, mutations
seqforge new --protein --name p53                     # an empty protein document
seqforge config-set benchling.tenant acme             # once: your tenant (acme.benchling.com)…
seqforge config-set benchling.api_key sk_...          # …and an API key (kept only in this computer's settings.toml)
seqforge benchling-open PL001                         # fetch a plasmid, NT part, DNA fragment or AA part by registry ID
seqforge uniprot-open P00533                          # a protein from UniProt, with its features (no account)
seqforge ncbi-open NM_005228.5                        # a GenBank / RefSeq record (or NP_005219 for a protein)
seqforge record-search uniprot "EGFR" --organism human   # no ID? list the best 10 matches (uniprot | ncbi | benchling)…
seqforge record-search ncbi "EGFR mRNA" --organism cyno --db nucleotide --limit 5   # …species by name or taxon ID (9606)
seqforge blast --in egfr.faa --public-ok --database swissprot --organism "Homo sapiens"   # BLAST at NCBI; the sequence is sent there
seqforge reformat-info --in ab.faa                    # constant regions found, isotypes, mutation patterns
seqforge reformat "human IgG4" --pattern LALA --in ab.faa --check   # would LALA fit IgG4? (it reports the problems)
seqforge reformat "human IgG1" --pattern LALA --mutation "del447,insG264"   # new document: IgG1 with LALA, no C-term Lys
seqforge keybindings                                  # every command's keyboard shortcut
seqforge keybinding-set find alt+f                    # change one (`none` removes it; menus follow)
seqforge keybinding-reset                             # back to the shortcuts the commands come with
seqforge protein-properties --in p.faa --ph 7.4       # weight, pI, charge, composition…
seqforge protein-properties --in p.faa --start 0 --end 120 --scale lehninger --out props.tsv
seqforge translate-to-document --in gene.gb --start 100 --end 1300 --to-stop --out p.faa
seqforge codon-tables                                 # the codon usage tables available
seqforge codon-tables --fetch 9913                    # fetch cattle's from Kazusa; kept locally
seqforge reverse-translate --in p.faa --table human --method most --add-stop --out dna.fasta
seqforge reverse-translate --table 10029 --method weighted --start 0 --end 50
seqforge reverse-translate --in p.faa --gc-target 50 --avoid-sites "BsaI, BsmBI" --avoid-repeats 8 --out dna.fasta
seqforge reverse-translate-batch --dir ./proteins --out-dir ./dna --avoid-list "Golden Gate"   # a folder
seqforge reverse-translate-batch --all-open --gc-target 55                                        # every open protein
seqforge align p1.faa p2.faa p3.faa --matrix pam250   # proteins align by a matrix
```

**Antibody Properties.** A protein's inspector has an **Antibody Properties** tab: one pane that
scrolls, for an antibody (a sequence that is not one says so). At the top is the germline and
constant-region information: the species, the heavy isotype (IgG1–4, mouse IgG…) and light type, the closest
germline V and J gene of each variable domain with its identity, and the named engineering sets
(LALAPG, YTE, LS, knob and hole, the aglycosylation changes, S228P…). Then the **CDRs** (`cdrs`):
each variable domain's CDR1–3 with their sequences and numbers, under a **CDR definition** you
choose in the tab: IMGT, Kabat, Chothia, Martin or AHo, the same schemes as the numbering
(`cdrs --scheme`, `config-set protein.antibody.cdr_definition`), or **Same as numbering**, the
default, which follows the scheme the sequence view's numbering shows (IMGT when it shows none). Click a CDR to select its residues. Then two sections you can fold, both open by default:

- **Liabilities** (`liabilities`) lists the sequence motifs that cause trouble in development, by severity:
  deamidation (NG, NS…), isomerization (DG, DS…), the Asp-Pro bond,
  oxidation (Met, and Trp in a CDR), cysteines that should not be there (any but the two that close a variable domain's disulfide, or one added to a constant region), integrin-binding motifs, glycation,
  terminal pyroglutamate and C-terminal Lys, and CDRs of extreme charge or hydrophobicity. How
  serious a hit is depends on where it sits: the CDR definition tells a CDR from a framework or a constant domain, and a conserved Fc glycan at
  EU 297 is listed as expected. A severity only means something in an antibody, so a protein with
  no numbered antibody domain has no liabilities (see Motifs). Click a row to select its residues; **Annotate as feature** on the
  selected row (`add-feature`) keeps it in the document, and nothing is added otherwise.
  **Tools → Liability settings…** (`config-set protein.liabilities.*`, `liability-rule-set`,
  `liability-rule-remove`, `liability-rules-reset`) chooses the least serious hit
  shown, the CDR thresholds and the rules table: each rule's motif and its severity in a CDR,
  a framework and a constant domain, with rules you can switch off, add or remove (kept in
  `liability_rules.csv` in the config directory). The severity colors are theme colors
  (Settings → Appearance → Amino acids).
- **Mutations** (`mutations`) lists every residue that differs from the wild-type constant
  region of the same isotype (an IgG4 is compared with IgG4), named by EU number (`L234A`,
  `N297A`), each with what it is for and the engineering set it belongs to. Insertions and deletions in a constant region are reported too, against the same isotype's wild type (`insG264`, `del239`), and a chain that ends one or two residues early is
  a C-terminal deletion (`del447`, `del446`). A variable domain joined to the other kind of
  constant domain (VH-CL, VL-CH1, as in a CrossMab domain exchange) is noted at the top of the tab. A checkbox (`--include-germline`) also
  lists the variable-domain residues that differ from the closest germline. Click a row to select
  the residue. Each mutation is drawn in its category's color. Its
  **Settings…** button (and **Tools → Mutation settings…**) opens a dialog with the three tables
  the section names things by — the known **mutations**, the engineering **patterns** and the
  **categories** (each with a color picker), each in its own tab — to view, add, edit and remove rows (`fc-mutations`,
  `fc-mutation-set`, `fc-mutation-remove`, `fc-mutations-reset`). The tables are the antibody
  pipeline's `fc_mutations.csv`, `fc_mutation_patterns.csv` and `fc_mutation_categories.csv`; your
  changes are written as your own copy of the file in the config directory. The two marker
  colors are theme colors (Settings → Appearance → Amino acids).

**Motifs.** A protein's inspector has a **Motifs** tab (`motifs`) for any protein, antibody or not:
the places where a motif of the table is found, grouped by class — N-glycosylation sequons (N-X-S/T,
N-X-C), RGD, ER-retention KDEL / HDEL, N-myristoylation, CaaX prenylation, furin, TEV, thrombin and
enterokinase sites, and the His, FLAG, HA, Myc, Strep and V5 tags. A motif is a residue pattern
(`X` any residue, `[ST]` one of, `[^P]` none of, `^` the start, `$` the end) with no severity.
Click a row to select its residues; **Annotate as feature** keeps it in the document.
**Tools → Motif settings…** (or **Settings…** in the tab) switches motifs off, adds your own and
edits the table (`motif-rules`, `motif-rule-set`, `motif-rule-remove`, `motif-rules-reset`,
`config-set protein.motifs.disabled`; kept in `motif_rules.csv` in the config directory).

**Antibody regions.** The Antibody Properties tab has a **Regions** section (`antibody-regions`):
named sets of residues such as the Protein A or FcRn binding site, the Fc-gamma receptor contacts
or the CH2 glycosylation sequon. Unlike a motif, a region is defined by **position in a numbering
scheme and/or by sequence**: `I253` (that residue at EU 253), `253` (a position), `234-239` (a range),
`N[^P][ST]@297-299` (a motif inside a window of positions), `HEALHNHY` (a motif anywhere). Each region
names its scheme (`eu` for constant regions; `imgt`, `kabat`, `chothia`, `martin` or `aho` for variable
domains) and optionally a chain, and is reported `intact`, `differs` or `partial`. Click a row to
select its residues on the sequence (a region in several pieces lists each; the selection is the
ordinary one, in the selection colour, cleared by clicking empty space). **Tools → Antibody region settings…** edits the table
(`antibody-region-rules`, `antibody-region-set`, `antibody-region-remove`, `antibody-regions-reset`;
kept in `antibody_regions.csv` in the data directory).

**Sequence view buttons.** Next to the show/hide buttons above a sequence, a square button at
the right switches between lines that **fit the window** and a **fixed width** in residues or
bases (`config-set editor.bases_per_line`: 0 fits). Right-click it for the width presets, a
custom width, and **Sequence view settings…**. The Properties, Antibody Properties and Motifs tabs
each have a **Settings…** button for their own settings.

**Tools → Translate to Protein…** makes a new protein document from a DNA selection or the
whole sequence (strand, frame, stop at the first stop codon). **Tools → Reverse
Translate…** makes a new DNA document from a protein, whole or the selection: choose the
species (human, mouse, rat, CHO, *E. coli* K-12, *N. benthamiana* ship with the program;
any other by NCBI taxon ID, fetched from the Kazusa Codon Usage Database and kept locally),
and how each codon is chosen — **most frequent**, **least frequent**, **weighted random**
(in proportion to the species' usage) or **random** (equal weight). The new DNA carries a CDS over all of it and the protein's own
features.

Protein **alignment** uses the same pairwise, local, reference and multiple alignment as
DNA, scored by BLOSUM62 (default) or PAM250 with affine gap costs; *similarity* is a
positive matrix score, and the consensus uses `B`, `Z`, `J` and `X` where no residue
reaches the threshold. A protein alignment can only be of proteins.

### Saving as FASTA

FASTA holds only the sequence. Saving a document that has features or primers to a
`.fasta` file asks first: save as GenBank instead (keeps everything), save the sequence
only, or cancel.

### Panels

**Window → Files / Inspector / Minimap / Terminal** show and hide the panels; the same from the command line (needs the running app):

```bash
seqforge panels --terminal false           # hide the command line
seqforge panels --minimap true --files false
```

### Verbs that name no document

Not drift — these are exempt by design:

| verb | why |
|---|---|
| `tm` | takes an oligo, not a document |
| `common-features`, `common-feature-add`, `common-feature-remove` | act on the feature library in your config folder, not a document (`detect-features` is the per-document verb) |
| `feature-kinds`, `feature-kind-set`, `feature-kind-remove`, `feature-kinds-reset` | act on the feature-kinds table in your config folder |
| `open`, `new`, `benchling-open`, `uniprot-open`, `ncbi-open` | *create* a document rather than naming one |
| `record-search` | searches UniProt, NCBI or Benchling; it reads no document |
| `close`, `buffers` | act on the workspace, not a document |
| `focus <handle>` | names a document by a loose handle — index, path, or basename — deliberately fuzzy because a human types it |
| `assemble` | its inputs are a **recipe** (per-bin prepare specs, globs, `buffer:<n>`, combos), richer than a document target |
| `save-as <path>` | the positional path is the *destination*; `--in`/`--view` still names the *source* |

`primers find` seeds on the oligo's 3' end and extends, so a **cloning primer
finds its site**: the reported footprint is the annealed region and the report
carries the 5' tail (restriction site, overhang, homology arm) and the anneal Tm
separately. A tail also survives loading — SeqForge reads the `sequence: …` note
SnapGene and Benchling write, and emits it alongside its own — which is what lets
a tailed primer be used as a PCR fragment source:

```bash
# One fragment, amplified off a plasmid with its restriction sites added by the
# primer tails — the same thing you would do with DpnI at the bench.
seqforge assemble 'template.gb@pcr:6H8-VH-1F..6H8-VH-1R' \
  --method ligate --topology linear --name-template H1 --out build/pcr/
```

**Session verbs** — these are *about* the window, so they require one:

```bash
seqforge open path/to/plasmid.gb
seqforge buffers                      # list open tabs and their view ids
seqforge close
seqforge goto 500
seqforge find ATGC                    # drop --in to search the active tab
seqforge enzymes "EcoRI BamHI"        # quote multi-enzyme queries — it's one argument
seqforge enzymes "golden gate"        # preset: BsaI, BsmBI, BbsI, SapI
seqforge enzymes --op add SpeI        # union into the active set (also: --op remove)
```

The enzyme query is a **single argument**, so any value with a space — an enzyme list
or a two-word preset — must be quoted (`"golden gate"`, `"EcoRI BamHI, SpeI"`).
Within that argument, names may be separated by spaces or commas. Accepted
presets: `unique`, `unique+dual`, `non-cutters`, `type IIs`, `golden gate`,
`moclo`, `all`, `none`. The same grammar is shared by the GUI Restriction Sites
panel (`⌘E`, where no shell quoting applies) and the CLI.

**Write verbs** (require a running window). Every verb that mutates a sequence
takes the same `--in`/`--view` target as the reads, but a file target is not yet
implemented — `--in` on a write reports that clearly and leaves the file
untouched, rather than half-editing it:

```bash
seqforge insert 100 ATGC
seqforge delete 100 110
seqforge undo                         # also: redo
seqforge save                         # also: save-as <path>

seqforge insert 0 ATGC --in plasmid.gb
# Error: `a write verb against a file target (it needs a session)` is not yet implemented
```

`undo`/`redo` are session verbs by nature — history is per-buffer and lives only
as long as the process, so "reverse the previous command" has no referent in a
one-shot invocation.

`goto` is **1-based**; edit ranges are **0-based**. Feature/primer editing and more verbs are wired the same way — run `seqforge --help` for the full list.

**Cloning** (local; no GUI needed for dry-run):

```bash
seqforge digest plasmid.gb --enzymes EcoRI,BamHI
seqforge assemble vector.gb@EcoRI..PstI insert.gb@EcoRI..PstI --method ligate --dry-run
seqforge assemble parts/*.gb@BsaI..BsaI --method golden-gate --dry-run --fidelity-dataset bsai
```

Drop `--dry-run` to build, and `--out` to keep the products:

```bash
# A combinatorial Golden Gate: each bin is a glob, so all-to-all expands to
# one product per source combination — written as GenBank, named from the
# parts that went in.
seqforge assemble \
  'vector.gb@BsaI@401..BsaI@314' 'parts/pos1/*.gb' 'parts/pos2/*.gb' \
  --method golden-gate --enzymes BsaI \
  --out build/ --name-template 'lib-{bin1}-{bin2}'

# Build every combo but one (indices match the --dry-run combo list):
seqforge assemble recipe.json --combos '0-31,!12' --out build/
```

`--name-template` takes brace-delimited tokens — `roles`, `n` (combo index),
`i` (ordinal), and `bin0`…`binN` (the file stem that bin contributed, optionally
truncated as `bin1:6` or reduced to one `_`-separated field as `bin1/1`). It sets
both the product name and the filename. The field selector is what makes
hierarchical assembly compose: a level-2 product named from level-1 inputs takes
the part that varies (`6H8_VH-PVP_pGGa` → `VH-PVP`) rather than nesting whole
stems.

`--origin` rotates each circular product so a named landmark becomes position 1:

```bash
seqforge assemble ... --origin Start        # a feature label (must be unique)
seqforge assemble ... --origin 0            # or a 0-based index
```

Without it a product opens wherever the first bin's restriction cut fell, which
is arbitrary — with it, a whole combinatorial library opens in the same frame.
The same landmark works on an open document: `seqforge set-origin --feature Start`
(the GUI equivalent is **Set Origin at cursor**).

`assemble` is one verb over two document sources, and **routing follows the
document, not the verb**. Inputs that are all paths run in this process — no
viewer needed. Name a live document with `buffer:<n>`, or pass no inputs at all
(meaning "the recipe open in the workbench"), and the same request is forwarded
to the running SeqForge, which opens each product as a tab *and* writes it:

```bash
seqforge assemble parts/*.gb --method golden-gate --enzymes BsaI --emit-recipe r.json
seqforge assemble r.json --combos '!0' --out build/     # local: r.json is a path
seqforge assemble buffer:2@BsaI..BsaI insert.gb --out build/   # forwarded
```

The workbench's **Run → folder…** button is the same code path. In both faces
the tab cap applies to *tabs only* — every product is still written to disk.

When the GUI is running, it sets `SEQFORGE_SOCKET` in the embedded terminal's environment. Any `seqforge` viewer command executed there — or in any shell that has `SEQFORGE_SOCKET` set — routes to the live viewer. If the variable is absent, viewer commands exit with a clear error.

---

## Supported file formats

| Format | Extensions | Notes |
|--------|------------|-------|
| GenBank | `.gb`, `.gbk`, `.genbank` | Fully supported, DNA (`bp`) and protein (`aa`) records |
| FASTA | `.fasta`, `.fa`, `.fna`, `.faa` | Sequence only; no features; `.faa` and amino-acid FASTA open as proteins |
| Alignment | `.sfaln` | SeqForge alignment document (rows, method, scores, display settings) |
| SnapGene | `.dna` | Planned (post-MVP) |

---

## Development

```bash
cargo check          # fast type-check
cargo test           # run all tests
cargo clippy         # lint
cargo fmt            # format
cargo build          # build everything (app + CLI)
```

### Testing workflow

The embedded terminal finds the `seqforge` CLI as a sibling of the app binary in `target/`, so both must be built. Build once with `cargo build`, then iterate with `cargo run` — the CLI binary persists between runs:

```bash
cargo build                        # first time: builds app + CLI
cargo run -p seqforge-app          # subsequent runs: rebuilds only what changed
```

The workspace has eight crates:

| Crate | Role |
|-------|------|
| `seqforge-core` | data model, typed command surface, `dispatch` — no GUI deps |
| `seqforge-bio` | I/O, DNA utilities, primers/thermo, assembly engine; wraps restriction + thermo |
| `seqforge-restriction` | REBASE enzyme DB + scanner + presets. See [plans/restriction.md](plans/restriction.md) |
| `seqforge-thermo` | Tm/GC/folding (vendored seqfold); via `seqforge-bio` — [docs/architecture.md](docs/architecture.md) |
| `seqforge-fidelity` | overhang ligation fidelity (Potapov/Pryor via tatapov); assembly dry-run / join strip — [crate README](crates/seqforge-fidelity/README.md) |
| `seqforge-session` | `Workspace` (buffers, views, per-buffer undo), the write path, and the `Host` seam. Headless — no egui |
| `seqforge-app` | `eframe` + `egui_dock` + `egui_term` GUI shell |
| `seqforge-cli` | Standalone `seqforge` binary |

All user-visible actions parse to one `ViewerRequest` and go through `dispatch` in `seqforge-core` (reads) or the `seqforge-session` write path (writes). Menu clicks, CLI invocations, and socket requests are three faces of the same value — they differ only in the document target they carry.

### Contributing

- **Bugs and feedback:** [GitHub Issues](https://github.com/cmoscy/seqforge/issues)
- **Architecture:** [docs/architecture.md](docs/architecture.md), [docs/socket-protocol.md](docs/socket-protocol.md)
- **CI:** pushes and PRs to `main` run `cargo fmt --check`, `cargo clippy -D warnings`, and `cargo test` on Ubuntu (see [`.github/workflows/ci.yml`](.github/workflows/ci.yml))

---

## License

SeqForge original source code is licensed under the MIT License — see [LICENSE](LICENSE).

Bundled data and vendored components retain their own terms — see [NOTICE](NOTICE).
Notably: restriction enzyme data is derived from [REBASE](http://rebase.neb.com) (© Dr. Richard J. Roberts);
thermodynamics code vendors [seqfold](https://github.com/Lattice-Automation/seqfold) (MIT);
the common-features library is curated from the open-source `genepad-commonfeatures` collection (MIT) — see [crates/seqforge-bio/data/README.md](crates/seqforge-bio/data/README.md);
ligation-fidelity matrices are from Potapov et al. / Pryor et al. via [tatapov_data](https://github.com/Edinburgh-Genome-Foundry/tatapov_data) (**CC BY-ND 4.0**) — see [crates/seqforge-fidelity/ATTRIBUTION.md](crates/seqforge-fidelity/ATTRIBUTION.md).
