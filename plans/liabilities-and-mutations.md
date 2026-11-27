# Liability detection and the Mutations tab — plan

> **Status: liabilities (§1) are built — rules table, `liabilities` / `liability-rules*` verbs, the tab, the settings dialog and the color keys; the Mutations tab (§2) is built too — `mutations` verb, summary, constant-region mutations, engineering sets, optional germline differences, and the tab.** Two more protein inspector tabs next to *Properties*, built
> on the antibody numbering that exists (EU constant regions; IMGT / Kabat / Chothia / Martin /
> AHo variable domains). Rules as everywhere: every GUI function has a `ViewerRequest` verb
> (named below), tooltips on every control, `CHANGELOG.md` describes the final state, targeted
> tests while working and the full suite + clippy once at the end, nothing committed unasked.

## 0. Groundwork

1. **The variant dots are removed** from the numbering band (done): the band is domain names,
   numbers and the bar. The per-residue difference from the reference (`differs`) stays in
   `number`'s output and feeds the Mutations tab (§2).
2. **Inspector tabs for a protein:** *Features*, *Properties*, *Liabilities*, *Mutations*.
   *Liabilities* is always offered for a protein. *Mutations* is shown only while a numbering
   mode other than `off` is on **and** it numbered something (§2.1).
3. **Where it lives.** Calculation in `seqforge-bio` (`liability.rs`, `mutations.rs`), no egui.
   Verbs and responses in `seqforge-core`, handlers in `seqforge-session`, tabs and dialogs in
   `seqforge-app`. Both are derived data of a view, cached by buffer version like the numbering.

## 1. Liabilities

### 1.1 What is detected

| Class | Rule | Severity |
|---|---|---|
| Deamidation | N followed by G | high (CDR), medium (other) |
| | N followed by S, T, H, N | medium (CDR), low (other) |
| Isomerization | D followed by G | high (CDR), medium (other) |
| | D followed by S, T, D, H | medium (CDR), low (other) |
| Fragmentation | DP | medium |
| N-glycosylation | N-X-S/T, X not P (N-X-C low) | high (variable domain); the conserved EU N297 is marked *expected* |
| Oxidation | M; W | high in a CDR, low elsewhere |
| Free cysteine | C in a CDR (an odd cysteine count in a domain is not checked: it cannot say which one) | high |
| Integrin binding | RGD, NGR, isoDGR | medium |
| Glycation | K followed by E, D or K | low |
| Terminal | N-terminal Q/E (pyroglutamate); C-terminal K | info |
| CDR charge / hydrophobicity | net charge or hydrophobic fraction of a CDR beyond a threshold (the Properties scales) | medium |

Rules come from the published descriptions; no third-party code is used.

### 1.2 Scope

Works on **any protein**. For a numberable antibody each hit also carries its region (FR1…FR4,
CDR1–3, CH1…) and its number in the numbering on view (IMGT when none is on), and the CDR / framework severity columns
apply. For any other protein the region is "—" and the framework/other severity is used.

### 1.3 Engine and verb

* `seqforge_bio::liability::scan(text, regions) -> Vec<Liability>`; a hit holds the residue
  range, rule id, class, severity, region, and the label (`H:N55` style, in the scheme).
* Rules are a TOML table shipped in `crates/seqforge-bio/data/` — id, class, motif (a short
  residue pattern), severity per region, one-line explanation. Users add, edit or disable
  rules and change thresholds in the settings dialog (§1.5); the **shipped table is the
  editable default**.
* Verb **`liabilities`**: `--scheme`, `--min-severity`, `--classes`, `--start/--end`,
  `--out file.tsv`, and `--annotate` (§1.4). Response `ViewerResponse::Liabilities`; the
  tab shows exactly its rows.

### 1.4 The tab

* A list grouped by severity then class: label, motif, residues, region, short explanation.
  Filters for severity and class, a count per severity, and a button for **Liability
  settings…** (§1.5).
* **Clicking a row selects its residues** in the sequence and scrolls to them.
* **Annotate as feature is optional** and only acts on a row you have selected: an
  *Annotate as feature* button on the selected row adds that hit as a `misc_feature` named
  `Class: label`. The verb is the existing `add-feature`; there is no `--annotate` flag.
  Nothing is added otherwise.
* *Copy table* and *Save as TSV* (`--out`).
* Tools → *Find liabilities* opens the tab and runs the scan.

### 1.5 Settings

* **A dialog** (opened from the tab and from Tools → *Liability settings…*; not a Settings
  page): the rules table (enable/disable, edit severity per region), the thresholds (CDR
  charge, hydrophobic fraction), the minimum
  severity shown, and *Reset to defaults*. Stored as `protein.liabilities` in
  `settings.toml`; reachable from the CLI through `config set protein.liabilities.*`.
* **Colors are in Settings → Appearance** and are theme keys, written in
  `default-dark.toml` / `default-light.toml`: `ui.liability_high`, `ui.liability_medium`,
  `ui.liability_low`, `ui.liability_info`. Added to the `config` key list so the schema test
  keeps the CLI and the typed theme identical.
* No overlay is planned on the sequence unless asked for; the selection from the tab is the
  highlight.

## 2. Mutations tab

### 2.1 When it appears

The tab is always there for a protein, like Liabilities. A sequence that is not an antibody
says so; the numbering shown over the residues makes no difference. Its Settings button opens
the Mutation Settings dialog (the mutations, patterns and categories tables).

### 2.2 What it shows

Laid out like Liabilities (list, filters, click to select, copy, TSV, `--out`):

1. **Summary block:** species; heavy-chain **isotype** (IgG1–4, IgA, IgM … from the best
   constant-region reference) and light-chain type (κ or λ); for each variable domain the
   **closest germline** V and J gene with its identity, and the chain (VH / VL).
2. **Mutations from the wild-type constant region of the same isotype:** each residue that differs from the
   reference CH1 / hinge / CH2 / CH3 / CL, as `L234A` (reference residue, EU number with its
   insertion code, residue), with the domain. Known engineering sets are recognized and named
   (LALAPG, YTE, LS, knob / hole …) from the antibody pipeline's Fc mutation tables (`fc_mutations.csv`, `fc_mutation_patterns.csv`, `fc_mutation_categories.csv`).
3. **Variable-domain differences from germline** (under their own heading, off by default
   in the filter): each framework or CDR residue that differs from the closest germline,
   with its number in the chosen scheme.

### 2.3 Engine and verb

* The data already exists: `number_eu` gives each residue's reference and `differs`;
  `number_variable` gives the V and J gene and identity. New: expose the isotype / species
  summary from the existing stretch results, and the engineering-set table.
* Verb **`mutations`** (`--out`, `--include-germline`); response `ViewerResponse::Mutations`.
  The existing `number` verb keeps its `variant_of` column.
* Color keys (Settings → Appearance and the theme files): `ui.mutation_constant`,
  `ui.mutation_germline`, used for the row marker only.

## 3. Phases

1. **Liabilities engine and rule table**, tested on synthetic motifs and on trastuzumab.
2. **`liabilities` verb**, TSV and CLI tests; `--annotate`.
3. **Liabilities tab**, click-to-select, optional annotate on a selected row, Tools entry.
4. **Liability settings dialog**, `protein.liabilities`, color theme keys and Appearance rows.
5. **Mutations engine** (isotype / germline summary, engineering sets) and the **`mutations`**
   verb, tested on an Fc with LALA/N297A, an scFv and a lambda chain.
6. **Mutations tab**, shown only when numbering is on and numbered something; color keys.
7. README, CHANGELOG, and the full workspace tests and clippy.

## 4. Decisions made

* Liabilities work on any protein; region-based severity only for antibodies.
* The rule table is data and the shipped values are the editable defaults.
* Annotating as features is optional and only for selected hits.
* No structure prediction is planned, so nothing about exposure appears in the output.
* The variant dots are gone; the Mutations tab replaces them.
* Liability settings are a dialog; colors live in Settings → Appearance and the theme files.
