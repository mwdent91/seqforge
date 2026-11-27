# Antibody numbering and protein properties — plan

> **Status: §0 (groundwork), §2 (protein properties) and §1.7 steps 1–2 (EU numbering of constant regions, and its display) are built; the variable-domain engine and schemes (§1.9) are built but wait on the exported germline table.** Two features that share one set of foundations
> (protein-only inspector, per-document derived data, a protein settings page), so they are
> planned — and best built — together. Rules that apply as everywhere: every GUI function has
> a `ViewerRequest` verb (named below), tooltips on every control, `CHANGELOG.md` describes the
> final state, tests are targeted while working and the full suite runs once at the end.

## 0. Shared groundwork (do first)

1. **A protein has no Enzymes or Primers tab.** `inspector/mod.rs` (`InspectorTab`) shows
   *Features*, *Cut sites*, *Primers* for every document today. For a protein it shows
   *Features* and the new *Properties* tab only; the verbs already refuse (`nucleotide_only`),
   so this is the GUI catching up. A DNA document keeps its three tabs and gets no
   *Properties* tab.
2. **A protein settings page.** Settings → *Protein* (new page; the color scheme stays in
   Appearance → *Amino acids*). It holds the properties options (§2.4) and the
   numbering options (§1.6). Settings live in `ProteinSettings` (`seqforge-session::settings`),
   the same struct the colors use.
3. **Where the code lives.** Pure calculation in `seqforge-bio` (`protein_props.rs`,
   `antibody/…`), no egui. Verbs and responses in `seqforge-core`, handlers in
   `seqforge-session`, drawing in `seqforge-app`. The numbering is *derived data* of a view,
   like translations and cut sites: recomputed when the sequence changes, cached by the
   buffer version.

## 1. Antibody numbering

### 1.1 What it must do

| Need | Meaning |
|---|---|
| V-domain numbering | IMGT, Kabat, Chothia, Martin (enhanced Chothia), AHo, chosen per view. |
| Constant-region numbering | **EU** for the heavy chain (CH1, hinge, CH2, CH3) and for the light chain constant domains (Cκ / Cλ), with Kabat-style light numbering available. |
| **Partial sequences** | EU numbering works on an Fc fusion, a lone CH2–CH3, a Fab arm, an scFv, a bispecific — anything containing recognisable pieces, in any order, with any linkers between. |
| **No ANARCI, no HMMER on Windows** | A built-in engine, with no external program required. |
| Display | The numbers sit just above the residues, along with CDR/FR bands. |

### 1.2 The two problems are different, and are solved differently

**Constant regions (EU) do not need an HMM at all.** Constant domains are the same
sequence in every antibody of an isotype, so numbering them is *reference alignment*:

* Ship a table of reference constant-region sequences with the **EU number of every residue**
  — human IgG1/2/3/4, κ, λ1–λ3 (and mouse IgG1/2a/2b/2c/3, κ, λ, for people who work in
  mouse). The sequences and domain boundaries already exist in your
  `BioCSharp/Antibody.cs` (`AntibodyData.IGSequences`: `huighg1:ch1/hinge/ch2/ch3`, `huigkc`,
  `huiglc1`…); EU numbers are added to each (CH1 118–215, hinge 216–230, CH2 231–340,
  CH3 341–447 for IgG1; isotypes whose hinge is shorter or longer than IgG1's get the
  conventional EU gaps and insertion letters, e.g. IgG2/IgG4 hinges, IgG3's extended hinge).
* Number a query by a **local alignment** (our existing aligner, BLOSUM62, affine gaps) of
  each stretch of the sequence to every reference domain; the best-scoring reference domain
  gives the isotype, and each aligned residue takes the reference residue's EU number. A
  query residue inserted relative to the reference gets the previous number plus an
  insertion letter; a deleted reference residue just leaves a gap in the numbers.
* This is why **partial sequences work**: nothing assumes the chain starts at residue 118 or
  that CH1 is present. An Fc fusion (`…linker–EPKSCDKTHTCPPCP–CH2–CH3`) aligns from the hinge
  on, and the numbers start wherever the alignment does (e.g. 216 or 231).
* **Variants stay numbered.** Mismatches are numbered like matches (LALA, N297A, knobs and
  holes, YTE, M252Y…), so the number you read is the EU position you meant; the residue
  that differs from the reference can be marked (a dot under it) with a tooltip naming the
  reference residue.
* Acceptance rule (adjustable constants): a stretch is numbered when ≥ ~30 aligned residues
  and ≥ ~60 % identity to a reference domain; otherwise it stays unnumbered. The
  score and the isotype are reported.
* Free extras that fall out of this: label CH2 *N297* (the N-glycan site), the hinge
  cysteines, and the domain names, as ordinary regions.

**Variable domains (IMGT / Kabat / Chothia / Martin / AHo) need real numbering logic.**
Frameworks are conserved but CDR lengths vary, so the work is to find the conserved anchors
and number the loops by rule. ANARCI does this with HMMER profile HMMs; we cannot use it on
Windows, so the plan has three engines behind one interface, built in this order:

1. **Native germline-anchored engine (the default; built first).** Ship a compact table of
   germline V (and J) sequences, already IMGT-gapped, for human and mouse (rat, rabbit,
   macaque, camelid VHH later), taken from IMGT/GENE-DB or from ANARCI's own germline
   alignments. To number a query: find V domains in the sequence (anchor on the conserved
   C23 … W41 … C104 … FR4 `W/F-G-x-G` motifs, confirmed by alignment), align the query's
   *frameworks* to the best germline with the existing aligner to transfer IMGT positions,
   and number the CDRs by the IMGT length rules (CDR1 27–38, CDR2 56–65, CDR3 105–117 with
   insertions placed symmetrically around 111/112). The result is **IMGT numbering**, the
   base representation.
2. **Scheme conversion.** Kabat, Chothia, Martin and AHo are produced from the IMGT result
   by region rules (which loop gets which insertion letters, e.g. Kabat H52A–C, H82A–C,
   H100A–K; Chothia's shifted CDR-H1 and CDR-L1 insertions; AHo's fixed-length loops). These
   rules are what ANARCI's `schemes.py` implements; port them as data tables plus a short
   function per scheme, and keep ANARCI's BSD-3 notice in `NOTICE` where a table is derived
   from it.
3. **Optional external engines (a setting, off by default).** If `ANARCI` is found (WSL,
   conda, a path in Settings) call it and use its numbering; **NCBI IgBLAST** is another
   option that runs natively on Windows and reports Kabat/IMGT numbering. These exist for
   cross-checking and unusual inputs (VHH, TCR, very divergent species) — never required.

   A later, optional engine 4: a port of ANARCI's profile-HMM Viterbi (it needs only the
   plain-text HMMER3 `.hmm` files and a small Viterbi, not HMMER itself) if the germline
   engine proves too weak on some class of input. It is not needed for a first release.

*How to know it is right.* ANARCI is the oracle: run it once (WSL, Colab, or a Mac/Linux
machine) over a few hundred diverse sequences (therapeutic antibodies from the INN list,
mouse sequences, scFvs, VHH, odd CDR3 lengths), store *sequence → per-residue numbers* for
IMGT/Kabat/Chothia/Martin/AHo as test fixtures, and require the native engine to agree on
frameworks and to be explainable on CDR differences. For EU, use the textbook IgG1 numbering
plus variants whose positions are published (N297, L234/L235, M252, S239, K322…).

### 1.3 Finding the pieces in one document

A document may hold several domains (an scFv is VH–linker–VL; a bispecific has four chains'
worth of domains; an Fc fusion has one constant stretch). The scan is:

1. Find V-domain candidates (anchors above) and constant-region candidates (reference
   alignment), keep non-overlapping best hits, and call each one a **domain** with a chain
   type (H, K, L), an isotype for constants, and a score.
2. Number each domain independently; domains are listed in order.
3. Optional hint (`--chain`, `--species`) narrows the search; the default is automatic.

Result model (bio): `NumberedDomain { kind: V|CH1|Hinge|CH2|CH3|CL, chain, species, isotype,
start, end, scheme, residues: Vec<{ index, label }>, regions: Vec<{ name, start, end }>,
score, identity }`.

### 1.4 Verbs (GUI ⇄ CLI parity)

* `number [--scheme imgt|kabat|chothia|martin|aho|eu] [--chain auto|H|K|L] [--species auto|human|mouse|…] [--start N --end N] [--engine native|anarci|igblast] [--out FILE.tsv]` — the domains, regions and one row per numbered residue (`position, label, residue, region`).
* `display --numbering SCHEME|off` and `display --numbering-eu on|off` — what a view draws (the same switch the toolbar and the menu use).
* Numbering options come from `settings.toml` (`[protein.numbering]`), and are overridable
  per call.

### 1.5 Drawing

A new **numbering track** sits directly above the residue row (protein layout order becomes:
numbering, residues, rail, ruler, features). It draws two things, both from the same cached
result:

* **Region bands**: FR1–FR4 and CDR1–CDR3 as a thin colored strip with the region name
  where it fits; constant domains (CH1, hinge, CH2, CH3, CL) the same way.
* **Numbers.** A 3-digit number with an insertion letter is wider than a residue cell, so the
  default is *ticks*: the number at every region start, every 10th position, and at every
  insertion code, with a short tick over each labelled residue. A setting switches to
  *every residue* (labels rotated 90°, a taller track) for careful reading. A hover tooltip on
  any residue shows its full label (`H52A`, `EU 297`), region, and for EU the reference
  residue where it differs.

The track costs height only when numbering is on; with it off a protein looks as it does
now. Alignment tabs can later show the same numbers on their ruler (not in this plan).

### 1.6 Settings (Settings → Protein → Antibody numbering)

* V-domain scheme (default **IMGT**), constant-region numbering on/off (default on, **EU**).
* Species (auto, human, mouse, …), engine (native / ANARCI / IgBLAST) and, for the external
  ones, their executable path.
* Label density (ticks / every residue), show region bands, color of CDRs.
* CDR definition for the bands, independent of the numbering scheme (IMGT, Kabat, Chothia,
  contact) — a user can read Kabat numbers on IMGT-defined CDRs, or the reverse.
* Minimum identity and length to accept a numbered stretch (advanced).

### 1.8 Built — EU numbering (notes from the build)

* `seqforge-bio/src/antibody.rs` (+ `antibody_refs.rs`, generated from `Antibody.cs`):
  `number_eu`. Each pass aligns the unmasked query locally (the existing protein aligner,
  BLOSUM62, affine gaps) to every reference constant region, keeps the one with most
  identical residues, cuts the alignment to its **densest run** (a variable domain next to
  a constant one lets a local alignment run on, thinly, past the true edge; windows of
  ±7 columns with ≥ 40 % identity) and trims the ends to well-matched windows, numbers it
  through the human IgG1 / κ reference, masks the stretch and repeats (up to eight
  stretches, so two Fc copies or a bispecific number independently).
* Acceptance: ≥ 30 aligned residues and ≥ 50 % identity (`MIN_ALIGNED`, `MIN_IDENTITY`).
* Isotypes other than IgG1 are numbered *through* IgG1 (EU is defined on it). IgG2's missing
  236 is applied by a convention fix-up (`fix_lower_hinge`), because the substitution scores
  alone place the one gap at 234. **Known soft spots:** the IgG3 (62-residue) and IgG2/IgG4
  hinges follow the alignment rather than a verified table. λ is numbered by Kabat's numbers
  as IMGT tabulates them for human IGLC (107A–215); the other species' λ and every non-human
  hinge are numbered through the human reference by alignment.
* `seqforge-session/src/numbering.rs` (`compute`, the `number` verb), `viewer/numbering.rs`
  (the band), `display --numbering`, Tools → Antibody numbering, Settings → Protein.
* Tests anchor on residues every antibody engineer knows: C220/C226/C229, L234/L235, M252,
  N297, K322, T366, K447 on a whole IgG1 constant region, κ C214, IgG4 CPSC = 226–229,
  LALA/N297A variants, insertions (`264A`), a fusion with no CH1.

### 1.9 Built — variable domains (notes from the build)

* **State-vector design.** ANARCI's scheme functions take an alignment onto the 128 IMGT
  positions (match / insert / delete states), not a sequence. `antibody_scheme.rs` ports them
  (IMGT, Kabat, Chothia, Martin, AHo, with ANARCI's quirks) and `antibody_v.rs` builds the
  alignment by germline alignment instead of HMMER: shortlist the germline V genes by shared
  3-residue words, align the best ten locally, take the framework residues' IMGT positions up
  to Cys 104 (finding the Cys if the alignment stops short), find FR4 by aligning the
  following ≤ 70 residues to the J genes, treat everything between as CDR3, and fill in the
  deleted positions. Several domains in one sequence (scFv, bispecific) are found by masking
  each in turn.
* **Data and checking.** `tools/anarci_export.py` (run once in WSL/Linux/macOS) writes
  `crates/seqforge-bio/data/anarci/germlines.json` (ANARCI's gapped V/J tables) and
  `fixtures.json` (ANARCI's numbering of a few hundred generated sequences in all five
  schemes). `the_numbering_agrees_with_anarci_on_the_exported_fixtures` is skipped until they
  exist and then requires agreement.
* `display --numbering` and `number --scheme` accept `eu` (constant regions only) or a
  variable-domain scheme (+ EU on the constant regions).

* **Checked against ANARCI** (run in WSL, `antibody` environment): 205 generated sequences
  (human and mouse VH, Vκ, Vλ, with random framework mutations, CDR3 of 3–31 residues,
  CDR1/CDR2 insertions, truncated N-termini, leaders and constant regions) × five schemes.
  **202 of the 205 numbered identically in every scheme.** The three that differ are ANARCI's
  own incompletenesses, which SeqForge does not copy: ANARCI stops inside a 31-residue CDR3
  (two sequences, no FR4) and leaves out the two N-terminal residues of a truncated mouse VH
  (its HMM alignment starts after them; the local alignment here starts two residues
  earlier, on a matching Val). They are listed in the test.
* Exporting the data surfaced two traps, now handled: ANARCI's `number()` calls kappa `L`, and
  AHo numbers one more C-terminal residue than the other schemes for a light chain.
* Trastuzumab's heavy chain gives the textbook numbers: Kabat CDR-H1 31–35 (DTYIH), CDR-H2
  50–65 with 52a, CDR-H3 95–102 with 100A–C, Chothia CDR-H1 26–32; the IgG1 constant region
  after it is EU 118–447.

### 1.7 Order of work

1. Reference table (human first) + EU numbering by alignment + `number --scheme eu` + tests.
2. The numbering track and display switch (EU only, ticks mode).
3. Germline table + IMGT numbering for V domains + `number --scheme imgt`.
4. Kabat, Chothia, Martin, AHo conversions + ANARCI-fixture tests.
5. Mouse (and other species) tables, scFv/multi-domain scan, settings page.
6. Optional external engines.

## 2. Protein properties (the SnapGene-style panel)

### 2.1 What the panel shows

A new **Properties** tab in the inspector (right pane), for protein documents only, laid out
like SnapGene's: two columns, **Whole Protein** and **Selection** (the selection column is
empty with no selection, and tracks the selection live):

* Length (aa) · Molecular weight (Da) · Extinction coefficient at 280 nm (M⁻¹ cm⁻¹, expandable
  to show the reduced and the disulfide-bonded value) · Absorbance (280 nm, 0.1 %) ·
  Isoelectric point (pI) · **Charge at pH** with a drop-down (default 7.0, other values
  typed).
* Below, the amino-acid table: letter, three-letter code, name, **number** and **percent**,
  for the whole protein and for the selection, with the same alternating rows.
* Further properties that the C# `SeqUtils` already computes, in a collapsible block:
  aliphatic index, instability index (stable < 40), GRAVY, counts of acidic / basic / charged
  / polar / hydrophobic residues.
* Copy buttons: the panel as TSV, and the composition table.

### 2.2 The calculations — ported from `BioCSharp/SeqUtils.cs`

All of it is plain arithmetic on one-letter sequences, so it ports line by line into
`seqforge-bio/src/protein_props.rs` (no dependencies):

| Property | Source in `SeqUtils.cs` | Notes |
|---|---|---|
| Molecular weight | `GetMolecularWeight` | Σ residue weights − (n−1)·18.0153 (average) or 18.010565 (monoisotopic); tables `AverageAAWeights` / `MonoisotopicAAWeights`. Gaps skipped; a non-standard letter is reported, not guessed. |
| Isoelectric point | `GetIsoelectricPoint` (Kozlowski 2016) | Bisection on net charge to ±0.01 using the chosen pK scale; **Bjellqvist** also applies the N-/C-terminal residue pK overrides (`PKNterminal`, `PKCterminal`). |
| Charge at pH | `GetChargeAtPH` | Henderson–Hasselbalch over D, E, C, Y (negative) and H, K, R plus the termini (positive), same scale. |
| Extinction coefficient | `GetMolarExtCoef`, `GetMassExtCoef` | Pace 1995: 5500·W + 1490·Y + 62.5·C (disulfide-bonded Cys count as 125 per pair, i.e. 62.5 each; the *reduced* value omits Cys). Mass coefficient = ε / MW = absorbance of a 1 mg/mL (0.1 %) solution. |
| Aliphatic index | `GetAliphaticIndex` | X(A) + 2.9·X(V) + 3.9·(X(I)+X(L)), X in mole percent. |
| Instability index | `GetInstabilityIndex` | Guruprasad dipeptide table (`InstabilityScores`, 400 entries). |
| GRAVY | `GetGravy` | Kyte–Doolittle mean (`GravyScores`). |
| Composition | `GetDistributionTable` | counts and percent per residue. |

The pK scales to carry over from `ResidueData.PKScales`: **Bjellqvist (default)**, EMBOSS,
DTASelect, Solomon, Sillero, Rodwell, Patrickios, Wikipedia, Grimsley, Lehninger,
IPC_peptide, IPC_protein, Toseland, Thurlkill, Nozaki, Dawson.

### 2.3 Verb

`protein-properties [--start N --end N] [--scale NAME] [--ph 7.4] [--reduced] [--monoisotopic]
[--out FILE.tsv]` → `ViewerResponse::ProteinProperties { whole, selection, scale, composition }`.
The tab calls this verb; the selection column is the same verb with the selection range.
(`--list-scales` is folded into the response so the settings drop-down reads one source.)

### 2.4 Settings (Settings → Protein → Properties)

* **pK scale — default Bjellqvist** (drop-down of the scales above), used for pI and charge.
* Default pH for *Charge at pH* (7.0) and the list offered in its drop-down.
* Extinction coefficient: show reduced (every Cys free), disulfide-bonded, or both (default: both, reduced first — SnapGene's headline value is the reduced one: 7 Trp, 11 Tyr give its 54,890).
* Molecular weight: average (default) or monoisotopic.
* Composition table: counts, percent, or both; show the three-letter and full names (on).
* Which of the extra properties are shown (aliphatic, instability, GRAVY, group counts).
* Show the *Selection* column (on).

### 2.5 Tests

* Port the C# unit tests (or generate golden values from the C# library for ~20 sequences
  that cover short peptides, very acidic / basic proteins, Cys-rich ones, ones that start
  with M/G/P/S (the Bjellqvist N-terminal overrides)) and assert the Rust values agree to the
  displayed precision.
* Cross-check MW / pI / ε / instability / aliphatic / GRAVY against ExPASy ProtParam on
  the same sequences (Bjellqvist is ExPASy's scale).
* The SnapGene screenshot you sent (348 aa, 39,705.24 Da, ε 54,890, A₂₈₀ 1.38, pI 5.82,
  charge −14.28 at pH 7.0) is a ready acceptance test if you can share that sequence.

### 2.6 Built — notes from the build

* `seqforge-bio/src/protein_props.rs` (+ `protein_props_data.rs`, generated from `ResidueData.cs`),
  `seqforge-session/src/props.rs` (`compute`, the `protein-properties` verb), the inspector's
  Properties tab (`inspector/properties.rs`), Settings → Protein.
* **Bjellqvist's terminal-residue pK overrides are applied to the charge as well as the pI**
  (the C# applies them only to the pI), so the charge at the pI is zero.
* **Differences from the SnapGene example you sent** (composition-matched protein): weight
  39,704.69 Da against SnapGene's 39,705.24 (the BioCSharp residue masses are free amino
  acid masses from an older table, about 14 ppm low; ExPASy's residue masses would close
  the gap); pI 5.82 agrees; **charge at pH 7.0 is −5.6 here against −14.28** in SnapGene —
  Henderson–Hasselbalch over the ionisable groups gives −5.6 for 47 Asp/Glu against 41 Lys/Arg,
  so SnapGene is defining the charge differently. Worth settling before relying on it.
* The C# cystine term is 62.5 × Cys rounded half-to-even (an odd Cys count is not rounded
  down to whole disulfide pairs, as ExPASy does); kept as it is.

## 3. Build order for both

1. §0 groundwork: hide Enzymes/Primers tabs for proteins, the Protein settings page.
2. §2 protein properties (small, self-contained, no data tables beyond the C# ones).
3. §1 antibody numbering in the order of §1.7 — EU first, since it is the pinch point you
   named and needs no HMM, then V domains.

Each step ends in a working feature with its verb and tests; none needs the next to be
useful.

## 4. Open questions

* Which species beyond human and mouse matter first (rat, rabbit, macaque, llama VHH)?
* Do TCR chains (α/β/γ/δ) matter? ANARCI numbers them; the germline engine would need
  their tables.
* Should Kabat-for-light-chain constant numbering (rather than EU) be offered for Cκ/Cλ?
  Both exist; EU is the plan's default.
* For the properties, should disulfide-bonded Cys count be user-settable per document (a
  number of bonds), or stay a bonded/reduced switch?
