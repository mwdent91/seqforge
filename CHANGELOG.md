# Changelog

What SeqForge can do, as it stands now. Each entry describes the final behavior,
not the steps it took to get there. Every GUI function has a command-line verb
(shown in `code`); see the README for usage.

## Unreleased

### SeqForge's own file types
- **`.sfdna`** (nucleotides, linear or circular), **`.sfpro`** (a protein), **`.sfaln`** (an alignment) and
  **`.sfpep`** (a peptide) are SeqForge's own files. A `.sfdna` / `.sfpro` is one readable JSON object
  with the name, the sequence, the topology, every feature (geometry, qualifiers and custom colors) and
  every primer, so opening it rebuilds the document. What SeqForge finds in a sequence (cut sites,
  liabilities, reading frames) is worked out again on opening and is not stored.
  They open like any sequence (File → Open, the Files pane, `open`, drag and drop) and are accepted
  wherever a sequence file is (Align, assembly parts).
- **GenBank and FASTA still open and can be written** (Save As, or `save-as x.gb`). In the app, **Save**
  on a document from a GenBank or FASTA file asks where to save it as `.sfdna` / `.sfpro` and leaves the
  old file alone; the document then lives in the new file and Save writes it. A new document is offered
  `.sfdna` / `.sfpro`, and a name typed without an extension gets it. The `save` verb on the command line
  still writes the file the document came from.
- **A file can carry its own look.** The button at the top left of a sequence or peptide (sliders icon) opens a menu: **View settings for this file…** shows the Appearance, Sequence view and Minimap pages of Settings (and Peptide on a peptide) for that file alone: colors, text sizes, spacing, the map. Only what differs from the app is saved, in the `.sfdna` / `.sfpro` (a `look` key) or `.sfpep` (a `%look` line), so the file opens the same on any computer and the rest follows the app and its theme. **Reset to app defaults** drops it; the button is highlighted while a file has its own look. Changing it counts as an unsaved change. GenBank and FASTA files cannot hold a look. Command line: `look` (no key lists the file's overrides, `look KEY VALUE` sets one with the same keys and values as `config-set`, `look --reset [KEY]` puts one or all back).
- **The Files pane lists open documents outside the folder.** Below the tree, **Saved elsewhere** holds documents open from another location and **Unsaved** holds new ones with no file yet; clicking one brings its tab to the front. A heading appears only when it has something to list.
### Mass delete
- **Delete Features… and Delete Primers… remove many at once.** Each is its own dialog with the same layout: every feature (or primer) in the file with a checkbox, a **Select all** toggle, and **Delete selected (n)…**, which asks once and removes the ticked ones as one undo step. Open them from the Features / Primers menu (and the right-click menu of the matching show/hide button above the sequence) or the **Delete…** button at the top of the Inspector's Features / Primers tab. Command line: `remove-features --id 1,2,3` and `remove-primers --id 1,2,3` (ids from `list-features` / `list-primers`; a stale id removes nothing).
### Peptides
- **A bond to a residue with no parent still takes its mass off.** A side-chain acid (one N, four O in its formula, like aminoadipic acid) bonded to a lysine-like amine is a lactam, so the formula and masses lose a water; before, only residues whose parent was D, E or K counted.
- **The shipped peptide tables follow GenScript's modification list**: about 160 non-natural residues (N-methyl, N-formyl, D-less specials like Aib, Orn, Nle, Cit, phospho Ser/Thr/Tyr, azido and propargyl, PEGn, halogenated and pyridyl Phe, …), and the N-terminal acids, fluorophores and tags, C-terminal groups, linkers, fatty acids and labels they offer. Each row has a `genscript` column holding GenScript's own name, which **Copy for GenScript** writes.
- **Right-click the peptide notation box for an insert menu**, like the residue menu of the picture but writing text: a residue (standard, D form, non-natural), a `[Modification]`, a `{branch piece}` (added with `-` when the click is inside an existing branch), the next free `^n` bond marker, and the N- and C-terminus groups. Each choice is written at the character clicked, read at once, redrawn, and is one undo step. The same search boxes filter the long lists.
- **Long drop-down lists have a filter box.** A drop-down with more than 20 options shows a text box at the top of its list (empty, with the keyboard in it, each time it opens); typing narrows the options to those containing the text, ignoring case. It is on the lists that can grow: feature kinds, the primer-insert and Golden Gate enzymes, BLAST databases and organisms, graft framework species, reformat isotypes, the alignment reference picker, assembly source documents and open buffers, and the theme list. Shorter lists look as before.
- **The Enzymes pane's Digest button is a menu of every way to digest**: with the Selected enzyme(s), with the Shown enzymes, with a List (a built-in set or one of yours) and with Chosen Enzymes… (the same four as the Enzymes menu; all are `digest --enzymes ...`).
- **Invert Selection is on the sequence's right-click menu**, and the status bar counts a selection that runs through the origin by the bases it covers ("sel 6–3 through the origin (8 bp)"), so an inverted selection no longer shows the length of the one it came from; its Tm / %GC read both arms too. Cut, Copy, Delete and the other edits that need one stretch are off while the selection runs through the origin (they would have acted on the stretch it leaves out).
- **Right-click a tab: Close, Close Others, Close All.** Close Others keeps the tab you clicked and closes every other tab (sequences, alignments, peptides, assembly workbenches and BLAST searches); Close All closes them all and leaves Welcome. A document with unsaved changes is never dropped silently: the first one raises its Save / Discard / Cancel prompt, the rest stay open (a message says how many), and you run Close Others / Close All again once it is dealt with. `close-all` (with `--others` to keep the tab in front) does the same on the command line. **Ctrl+W** (File → Close) closes whichever kind of tab is in front: a sequence, a peptide, an alignment, an assembly workbench or a BLAST search (an alignment used to leave Ctrl+W closing the sequence behind it, or nothing). **File → Close All** does it from the menu, with **Ctrl+Shift+W** (Ctrl+W closes just the tab in front); the shortcut can be changed like any other.
- **Find steps through every match and counts them.** The Find bar (Ctrl+F) shows how many matches there are and which is selected ("3 of 12", "No matches"). Press **Enter** again, or click **Find**, to go to the next match, **Shift+Enter** to go back; the ▲ and ▼ buttons do the same. Both wrap round at the ends. Changing the pattern or the mismatches searches afresh. On the command line `find-next` (`--back` for the previous) steps the hits of the last `find` and reports `index` of `count`. A selection that is not one of the matches steps to the first match after it.
- **SeqForge's own `.sfdna` and `.sfpro` files are found wherever a folder of sequences is read.** The Align dialog's project-folder list left them out ("No protein files in this folder" with several `.sfpro` files there) and took no notice of which molecule they hold; it now lists them and sorts them into Nucleotide and Protein by extension. The same folder scans in batch back-translate / optimize (`.sfpro`) and batch site removal (`.sfdna`) skip them no longer, the Files pane lists `.ffn` and `.frn` like the other FASTA files, and the Browse and sequence-picker file boxes have SeqForge DNA and protein type filters.
- **Features have a note.** A feature's note is its GenBank `/note` qualifier, so it saves, reloads and travels to other tools. The New / Edit Feature form and the Features tab's inline editor have a **Note** box, a selected feature's note shows in the Features tab, `add-feature --note TEXT` and `update-feature --note TEXT` set it (`--note ""` clears it), and `list-features` reports it. **Annotate as feature** on a liability keeps the liability's note.
- **CDR-graft Vernier features say what the position was before the graft.** Each Vernier feature in the built graft starts its note with the residue the donor had at that position before the graft ("Was R before the graft; ..."), then whether it is now the acceptor's residue, back-mutated to the donor's, or inside a CDR.
- **Show in Explorer selects the file.** It opened the Documents folder for a path with a space in it, or with forward slashes or a `\\?\` prefix, because Explorer cannot read the `/select,` argument as the program used to quote it; the argument is now written out the way Explorer reads it, with a clean Windows path.
- **Deselect, and deselecting an antibody region.** **Edit → Deselect** (Ctrl+D, rebindable as `deselect`; `select --clear` on the command line) drops the selection (a caret stays where its moving end was) and the Find highlights. A region in the Antibody Properties tab is an ordinary selection (see Antibody regions): clicking empty space in the sequence, Deselect, or selecting anything else clears it, and the row's mark follows.
- **Invert Selection, and Alt+click round a circular sequence.** **Edit → Invert Selection** (Ctrl+Shift+I, rebindable as `invert_selection`; `select --invert` on the command line) selects everything the current selection leaves out: nothing or a caret selected gives the whole sequence, and on a circular sequence the result is the arc from the selection's end round through the origin to its start. On a linear sequence the selection must touch an end (a stretch in the middle leaves two pieces, which one selection cannot hold, so it says so). On a circular sequence **Alt+click** extends the selection the other way from Shift+click: forward from where the selection began, through the origin, to the clicked base, so everything except the stretch between the two clicks is selected.
- **The peptide notation box keeps the keyboard on the first edit.** A tab's id followed its title, which gains a `*` the moment a document changes, so the first keystroke in a saved peptide replaced the box and dropped focus; tabs now have a stable id.
- **The settings tables are CSV files in the install directory.** Liability rules, motif rules, the Fc mutation tables, reference constant regions, the peptide library, feature kinds and the common features and primers live as plain CSV files in the `data` folder beside the program (set `SEQFORGE_DATA_DIR` to move it); there is no separate user copy and no overlay. The files are fully editable: no row is locked, and the program never changes an existing file on its own (a missing file is written from the shipped table at startup). **Settings → Data tables → Restore Defaults** puts any one table's file back to the table the program ships, after warning that your changes to it are lost (`config-csv-restore --table <name>`). The first time a table file is made, your rows from the older per-user copy in the config folder are carried over (so a custom cap or rule you made before is still there).
- **Open/Save dialogs stay inside the app window.** One that had grown or been dragged past the window's edge (its sidebar cut off on the left) is pulled back and capped to the window's size. The Save dialog's file-name box no longer stretches the window (it could push the file-type drop-down and the Save/Cancel buttons off the screen and make the dialog impossible to shrink).
- **Ctrl+Z and Ctrl+Shift+Z (or Ctrl+Y) undo and redo on a peptide tab**, as the Edit menu already did.
- **The Edit menu works on a peptide tab.** Select All selects every residue; Copy puts the selected residue's notation (the whole peptide when none is selected) on the clipboard as text; Cut, Delete and Paste (notation read from the clipboard, inserted after the selected residue, at the end, or in place of the chain after Select All; pasted bonds get fresh ring numbers) work with their keyboard shortcuts (Ctrl+A, X, C, V). Go to (Ctrl+G) selects a residue by number; Find, which is for sequences, is off on a peptide.
- **Revert to Saved works on a peptide with a file**, asking first only when it has unsaved changes. A saved peptide joins the recent files, and a peptide saved to a `.sfpep` reopens when SeqForge is relaunched (an unsaved one does not).
- **Next and Previous Tab cycle through peptide and alignment tabs** as well as sequences.
- **Save As works on a peptide or alignment tab** when no sequence is open (it was greyed out).
- **A new peptide starts unsaved**, like a new sequence or alignment, so Ctrl+S / Save asks where to put it without going through Save As.
- **Menu lists in the peptide editor** show ten rows before they scroll, and their scroll bar sits at the right edge of the menu. Each list (non-natural residues, modifications, ends, branches, bond partner) has a search box that filters by name, GenScript name and description; several words must all match.
- **Closing or quitting with an unsaved peptide or alignment asks first** (Save / Discard / Cancel; an alignment offers Discard / Cancel). Before, only sequence documents were guarded, so a peptide tab or the whole app closed and dropped the work.
- **Copy for GenScript** in the peptide editor puts the peptide on the clipboard in GenScript's notation: no N- or C-terminal groups, `{Aib}` for a non-natural residue, and `{Lys(Br-AC)}` for a branched one (`PEG4-BrAc` is written `Br-AC`; other branches keep their pieces joined by `-`).
- **A peptide editor** (File → New → Peptide; a `.sfpep` file opens in it). Deliberately GUI-only: it
  has no verbs. A peptide tab shows a picture of the chain above and the same peptide as one line of
  text below; either edits the other. The text is `NH2-A(Aib)…K{PEG4-BrAc}…-COOH`: the first and last
  items are the ends (always there: clearing the text leaves `NH2-COOH`; hyphens only separate them from the chain), `(Name)` a non-natural residue, lower case a D amino acid, `[Mod]` a modification,
  `{piece-piece}` a branch (linkers, fatty acids, labels, caps), `^n` a bond between two residues
  (disulfide, lactam, other), `cyc … cyc` a head-to-tail ring. A plain click on a residue, a modification or a branch piece only highlights it; right-click or double-click opens its menu (an end or a bond opens its menu on a click). Delete (or Backspace) on a highlighted residue, modification or branch piece turns it red, Enter deletes it and Escape backs out, as when deleting from a sequence; the menu (change residue, L/D, modifications, branch, bond, insert, delete) has Delete
  residue too. A `.sfpep`
  file is that text alone; opening it rebuilds the picture. A text that does not read keeps the last
  good picture and says why.
- **A `.sfpep` file can hold several peptides**, each after a `>name` line like a FASTA record (the text
  under it on one line or several; `#` lines are comments). Opening one asks, like a multi-sequence FASTA:
  **Unpack and open folder** writes one `.sfpep` per peptide (named by its header; a folder of that name that already exists is added to, never overwritten; a peptide that does not read skipped and named) and shows the folder in the Files
  pane, **Open all as tabs** opens each as an unsaved tab. **File → Save All Peptides to One File…**
  writes every open peptide as such a file. A file without `>` is one peptide, as before.
- **Peptides export as a multi-sequence FASTA**: select `.sfpep` files in the Files pane, right-click → **Export as One File…**, and pick **FASTA, SeqForge notation** (`NH2-…-COOH`, modifications and branches as the text writes them) or **FASTA, GenScript notation** (no end groups, `{Aib}`, `{Lys(Br-AC)}`) in the type picker; one `>name` record per peptide, features left out. The CLI's `export-files --combine --format genscript|seqforge`.
- **Copy Peptide Data as CSV…** (Files pane, several `.sfpep` files selected → right-click): choose SeqForge or GenScript notation and a table goes on the clipboard, one row per peptide: name, sequence, length in AA, average MW. `export-files --combine --format csv-seqforge|csv-genscript` writes the same table to a file.
- **The Files pane sorts and groups**: the sort button beside Open Folder… orders each folder's files by name or by type (DNA, protein, alignment, peptide, trace, then extension, then name), ascending or descending, and **Group by Type** puts them under a heading per type with a count; a click on a heading folds or unfolds its group (the **Saved elsewhere** and **Unsaved** lists fold the same way), with a little space above each heading and the scrollbar at the pane's right edge. Folders stay first, by name. The choices, folds included, are remembered between runs.
- **Convert to SeqForge Format** (Files pane, right-click a GenBank or FASTA file, or several): writes `name.sfdna` (`.sfpro` for a protein) beside it with its features and primers; the original stays, a taken name is numbered, and a multi-sequence FASTA makes one file per record. The `files` verb with `--action convert`.
- **Save dialogs start in the Files pane's folder**: Save, Save As, Save Alignment, and Save All Peptides to One File open in the folder shown in the Files pane; with no folder open they use the document's own folder as before.
- **A `.sfpep` with a bad residue still opens**: a single file with an unknown residue or a typo opens in a tab with its text in the notation box and the reason under it, so you can fix it there (Save writes the text as typed until it reads; Revert re-reads the file the same way). 
- **Antibody regions** (`antibody-regions`): named sets of residues of an antibody, defined by **position in a numbering scheme and/or by sequence**, listed in a **Regions** section of the Antibody Properties tab, with each region's residues and whether they are as expected (`intact`), `differs` (a residue or pattern is not the expected one) or `partial` (some positions are not in this protein). A region's spec mixes terms: `I253` (this residue at this position), `253` (a position), `234-239` (a range of positions, whatever they are), `N[^P][ST]@297-299` (a motif inside a window of positions) and `HEALHNHY` (a motif anywhere); each region names its scheme (`eu` for constant regions, or `imgt`, `kabat`, `chothia`, `martin`, `aho`) and optionally a chain. Clicking a row selects the region's residues on the sequence like a liability or mutation row does (the selection colour from Settings; clicking empty space in the sequence clears it); a region in several pieces lists each piece, and a click selects the first (`antibody-regions --show ID`, `ID#2` for the second). **Tools → Antibody region settings…** (or **Settings…** in the section) edits the table (`antibody-region-rules`, `antibody-region-set`, `antibody-region-remove`, `antibody-regions-reset`; kept in `antibody_regions.csv`, restorable like the other tables). A starter set covers Protein A, FcRn, the Fc-gamma receptor and C1q contact residues, the CH2 N-glycosylation sequon and the hinge cysteines; it is drawn from the literature and meant to be reviewed and edited.
- **A multi-peptide `.sfpep` unpacks every peptide**: a peptide that does not read (an unknown residue, a typo) is still written as its own `.sfpep`, text as it was, or opened as its own tab with the error, so it can be corrected after opening. Each one is listed with its reason in a window that stays until you close it.
- **The Files pane marks open files**: a dot after a file's name shows it is open in a tab (the tooltip says so too). Group headings are drawn at the normal text size, and a click on the empty part of the pane clears the selection.
- **Peptide snapshot**: the camera button at the top right of a peptide tab saves the picture as an image, or, with **Copy to Clipboard**, puts it on the clipboard (same background choices, transparency kept) to paste into a slide or document. The dialog's choices (format, quality, background, color) are shared by every peptide and remembered between runs (`peptide-snapshot.json` in the config folder). The dialog picks PNG or JPEG (with a quality slider) and the background: as in the pane, white, black, any color, or transparent (PNG only). The whole picture is captured with its selection hidden, a pane at a time when it is longer than the pane; a transparent snapshot keeps soft edges and translucent fills, not a hard cut-out.
- **Residue names use three-letter amino-acid codes throughout** in `peptide_residues.csv`: `aMeLeu`, `aMePhe`, `aMeLys` (were `aMeL`, `aMeF`, `aMeK`), `NMeAla` and `NMeLys` (were `MeA`, `MeK`), matching the existing `NMeArg`, `NMeLeu`, `NMePhe`…. A table you already have keeps the names it has; use Settings → Data tables → Restore Defaults… for it, or rename the rows. Notation using an old name (`(aMeL)`) no longer reads.
- **Pasting from Excel leaves no square**: text pasted into any text box has its carriage returns, trailing newlines and other control characters removed and tabs turned into spaces (a copied cell ends in a line break that no font can draw). The terminal gets the paste untouched.
- **Unpacking a multi-sequence FASTA or multi-peptide `.sfpep` keeps names as written**: the folder and each file keep underscores, spaces, brackets and braces; only characters Windows cannot put in a name (`< > : " / \ | ? *`) become `_`.
- **Unpacking a multi-sequence FASTA or `.sfpep` into a folder that already exists adds to it** (no more `name_2` folder); a file already there is never overwritten, the new one is numbered.
- **File type drop-downs listed "All files" twice**; once now.
- **Delete several files at once in the Files pane**: with more than one file selected, right-click → **Delete Files…** lists them and, after you confirm, moves them all to the Recycle Bin (the `files` verb with `--action delete`, once per file).
- **Multi-select export in the Files pane**: Ctrl-click toggles a file in the selection, Shift-click takes the
  range from the last one clicked, and the right-click menu on the selection exports it **as One File**
  (multi-record FASTA or GenBank by the save box's type, or one `.sfpep` for peptides; peptides and
  sequences cannot share a file) or **Each as a Separate File** into a chosen folder in GenBank, FASTA or
  SeqForge format (names follow the sequences and never replace a file: a taken name gets a number). A
  multi-sequence FASTA counts for all its records; alignments and traces are left out and named. The verb is
  `export-files PATHS --to OUT [--combine] [--format fasta|genbank|native] [--overwrite]`, which also runs
  without the app.
- **Features** (formerly residue notes): a comment on a residue or a range of residues. Select residues (click, Ctrl-click to add or remove one, Shift-click for everything from the part clicked last to this one, in the order the chain writes them: a residue, its modifications, its branch pieces, however the picture draws them), right-click and choose **Add feature…**: the **Features** tab beside Peptide opens on the new feature, ready to type, and lists every feature with its residues (click one to highlight them; the text is edited in place; Delete removes it). A residue in a feature carries a dot and its tooltip shows the text. Features travel with their residues (inserting or deleting residues, editing the text; a feature loses residues that are deleted and goes when none is left) and are undoable. A `.sfpep` file keeps them on `@a-b text` lines after the peptide's text (`@3 text` for one residue; an older note line reads the same), inside each `>name` record of a multi-peptide file; unpacking and Save All keep them.
- **Several selected parts at once**: with several residues selected, the right-click menu, Delete and the shortcuts act on all of them, as one undo step. The menu says so (a warning that what you choose applies to every selected residue; those it does not suit, such as a Gly for a branch, are skipped). Bonding stays one residue at a time. Delete takes every selected residue, modification and branch piece after asking.
- **Undo and redo** (Ctrl+Z, Ctrl+Y or Ctrl+Shift+Z, and Edit → Undo / Redo) step through a peptide's changes: each change from the picture's menus is a step, and a run of typing in the text is one. A new change forgets what was undone.
- **Numbering in the picture**: each residue carries its number; the pieces of a branch carry their place along it and the branch's letter (the first branch is A: 1A, 2A …, the next B: 1B …).
- **Wrapping the picture**: peptides start wrapped to the width of the pane (Settings → Peptide → Wrap,
  `config-set peptide.wrap false` to turn it off). A button at the top right of the picture (like the
  line-width button of a sequence) switches that tab between a chain that wraps and one that runs out to
  the right (scrolling sideways). A wrapped chain snakes: along a line to the right, straight down at the edge,
  back along the next line to the left, down again, and so on. Each line is as tall as its own
  modifications, bonds and branches need, and a residue with a wide branch takes the width it needs.
  A bond between two lines runs straight across, behind the rest.
- **The picture's background** is the Sequence panel background of Settings → Appearance, the same as a sequence.
- **The Properties pane** of a peptide: length, atomic formula (selectable, with a Copy button),
  monoisotopic and average mass, [M+nH]ⁿ⁺, net charge at the chosen pH, pI, ε280, A280 (1 mg/mL), GRAVY,
  residue counts and the bonds. The formula adds up the formulas of the residues, groups and ends
  (the tables' `formula` column; a group's is the atoms it adds, `-NH3` for atoms it takes away, `0` for none);
  an entry with no formula is named and the total left out.
- **The peptide library** (Tools → Peptide library…): the non-natural residues and the groups
  (modifications, linkers, fatty acids, labels, caps, end groups) are CSV tables in the install
  directory (`data` folder; every row editable), edited in a dialog like the liability rules (Apply, Open CSV, Reload),
  each with the mass and the formula it adds. **A row is its formula; the masses are always worked out from it** (IUPAC atomic weights, as an online mass calculator does), so there are no mass columns to fill in. For a residue, a linker, a fatty acid, a label or a cap, the formula is the **free molecule** (N-methyllysine is `C7H16N2O2`) and the water it loses on joining is subtracted for you; for a modification or an end group it is the atoms added (`C2H2O`, `-NH3`, `0`). The CSVs are `name,parent,formula,note` and `name,kind,formula,note`; a table with the old mass columns still reads (its masses are ignored, its formulas converted; a row that had no formula is skipped and named). The dialog shows each row's mono and average mass as it works them out.
- **Peptide from Selection** (right-click a protein sequence) opens the selected residues as a peptide.
- **Settings**: a Peptide page (font size, pH for the charge, wrapping) and Appearance → Peptides (the colors).

### Proteins
- **Reformat Antibody** (Tools → Reformat antibody…; `reformat-info`, `reformat <isotype>`):
  give an antibody's constant region another isotype and chosen mutations, as a **new document**
  (the original is untouched). Any isotype goes on any variable domain, heavy or light: every
  reference constant region is offered (human IgG1–4, κ, λ, mouse…, and any you add in Mutation
  Settings → References). The variable domain is kept; the constant region from the **cut point**
  (shown on the sequence, adjustable at both ends) is replaced by the new isotype's wild type,
  and a chain with only a piece of its constant region (a Fab's CH1) gets the same piece, matched
  by EU number. Mutations are picked from the **patterns** of the mutation tables (LALA, YTE…)
  and/or typed (`L234A`, `del447` or `delK447`, `insG264`), and are read against the **new**
  isotype's wild type in EU numbering. Every problem (a wild-type residue that is not what you
  wrote, a position the new region lacks, two edits of one position) is listed and stops the
  reformat; `--check` reports them without making anything. A chain that lacks its C-terminal
  Lys gets the new isotype's own end (a deletion belongs to the chain that had it; ask for
  `del447` to make it). **CrossMab** (a checkbox; `--crossmab`) makes a CrossMab CH1–CL chain
  with its **spacer**, from an ordinary chain or an existing CrossMab, and **unticking it makes
  an ordinary chain again**. A heavy chain (a VH) gets `SAS` + a kappa CL without its RT
  (V110–C214), then the hinge and Fc of a **heavy isotype you choose (human IgG1 unless you pick
  another; `--heavy-isotype`)**; a light chain (a VL, kappa or lambda) gets `SS` + the CH1 and
  upper hinge (EU 118–220) of a heavy isotype. Ordinary chains become exactly the CrossMab chains
  in use. A CrossMab chain is recognized as one before anything is changed (the dialog says so
  and opens with CrossMab ticked): its spacer is part of the constant region and a heavy chain's
  CL, hinge and Fc are one region, so reformatting replaces all of it and cuts in the right
  place. The new constant region is one feature (`CrossMab constant region (human kappa CL +
  human IgG1)`). The spacer can be changed (`--spacer`, the dialog's Spacer field);
  `--replace 118-215` and `--take 118-215` do swaps by EU number for other cases.
  The mutation **patterns are listed by category** (the mutation tables' patterns now have a
  category column, editable in Mutation Settings → Patterns). The new document carries the
  original's features outside the cut and a region feature for the new constant region.
- **Documents are DNA or protein for life.** A protein loads from `.faa`, an amino-acid
  FASTA or a GenBank `aa` record, saves back the same way, and starts new from **File →
  New → Protein sequence** (`new --protein`). Pasting between the two types is refused.
- **The protein view**: one row of residues colored by a scheme (Settings → Appearance →
  Amino acids: single color, default five categories, RasMol, polar/nonpolar,
  hydrophobic/hydrophilic, charged/uncharged, positive/negative, or per residue — the color
  pickers shown follow the scheme; the highlighting schemes leave the rest white (light gray on a light theme); the same
  colors paint protein alignments), ruler, features, find
  (`X` matches any residue); typing and pasting take amino acids only. Enzymes, primers,
  reading frames, reverse complement and circular topology are off for a protein, in the
  menus, the quick buttons and the verbs.
- **Detect common features works on a protein** (`detect-features`): the library's coding
  entries are matched against the residues by their translations (to the minimum protein
  identity); nucleotide-only entries are skipped. Hits are residue spans and can be added.
- **Antibody numbering (EU, constant regions).** Tools → Antibody numbering (two checkboxes,
  *Variable domains* and *Constant regions (EU)*, and a radio list of the scheme, IMGT by
  default; `display --numbering eu|off`) draws EU numbers above a protein's residues: domain names over a bar,
  numbers at domain starts and every tenth with ticks.
  Constant regions are found by local alignment to reference constant regions (human IgG1–4,
  κ, λ and mouse IgG/κ/λ) and numbered through the closest one: IgG1 and κ define EU 118–447
  and 108–214, λ takes Kabat 107A–215 as IMGT tabulates it, and every other reference is
  aligned to its defining one once, so even a hinge that shares little with IgG1's (mouse,
  alpaca VHH-Fc) is numbered. Partial sequences — an Fc
  fusion, a lone CH2–CH3 — number correctly, and variants keep their numbers. `number`
  (`--scheme eu`, `--start/--end`, `--out`) is the same on the command line; Settings →
  Protein sets the starting numbering, domain names; the colors (numbers, framework, CDR1–3, constant domains) are theme keys `ui.numbering_*`, under Settings → Appearance → Amino acids and in the theme files. A domain that continues onto the next line is named only where it starts.
- **Variable-domain numbering** (IMGT, Kabat, Chothia, Martin, AHo): Tools → Antibody
  numbering, `display --numbering imgt|kabat|chothia|martin|aho`, `number --scheme …`. A `-v` suffix (`display --numbering kabat-v`, Tools → Antibody numbering → … (variable domains only)) numbers the variable domains alone, leaving the constant regions unnumbered. Variable
  domains are found by aligning to germline V and J genes (no HMMER, so it is the same on every
  platform), numbered through IMGT, and renumbered by a port of ANARCI's scheme rules; the
  constant regions in the same sequence keep EU numbers. The bands name the framework and
  CDR regions (CDRs colored). `tools/anarci_export.py` exports ANARCI's germlines and its
  numbering of test sequences, which the engine is checked against.
- **Properties tab for proteins.** A protein's inspector has **Features** and **Properties**
  (the Enzymes and Primers tabs are for nucleotides). Properties shows length, molecular
  weight, extinction coefficient (cysteines reduced and in disulfides), A280 of 1 mg/mL,
  isoelectric point, charge at a chosen pH and the amino-acid table, for the whole protein
  and the selection, plus aliphatic and instability indices, GRAVY and residue-group
  counts, with a Copy button. `protein-properties` (`--start/--end`, `--scale`, `--ph`,
  `--monoisotopic`, `--out`) is the same calculation. **Settings → Protein** sets the pK
  scale (default Bjellqvist; sixteen scales), the default pH, average or monoisotopic
  masses and what is shown.
- **Antibody Properties tab for proteins**: one scrolling pane for an antibody (a protein that
  is not one says so). At the top, the germline and constant-region information: the species, the
  heavy isotype and light type, the closest germline V and J gene of each variable domain with its
  identity, and the engineering sets recognized. Then the **CDRs** (`cdrs`): each variable domain's
  CDR1-3 with their sequences and first and last numbers, under a **CDR definition** chosen in the
  tab: IMGT, Kabat, Chothia, Martin or AHo (the numbering's schemes; `cdrs --scheme`,
  `config-set protein.antibody.cdr_definition`), or the scheme the sequence view's numbering shows
  (IMGT when it shows none), which is the default. Rows select their residues; *Copy* gives the TSV.
  Then two collapsible sections, open by default: **Liabilities** and **Mutations**.
- **Liabilities** (`liabilities`; a section of Antibody Properties, so only an antibody has any):
  deamidation, isomerization, Asp-Pro, oxidation, cysteines that should not be there (not the
  two that close a variable domain's disulfide; engineered ones in a constant region), integrin
  motifs, glycation, terminal residues and CDR charge or hydrophobicity, each with a severity by
  where it sits (CDR, framework, constant domain, from the CDR definition, `--scheme` on the
  command line; a conserved Fc glycan at EU 297 is listed as expected). A protein with no antibody
  domain has no liabilities (its motifs are the Motifs tab's). Rows select their residues;
  *Annotate as feature* on a selected row adds it (`add-feature`); *Copy table* and `--out` give the
  TSV. The rules are a table: `liability-rules`, `liability-rule-set`, `liability-rule-remove`,
  `liability-rules-reset` (your changes live in `liability_rules.csv`); Tools → Liability
  settings… and `config-set protein.liabilities.*` set the least serious hit, the CDR thresholds
  and which rules are off. The severity colors are theme keys `ui.liability_*` (Settings →
  Appearance → Amino acids).
- **Motifs tab for proteins** (`motifs`): the motifs of a table found in any protein, grouped by
  class: N-glycosylation sequons (N-X-S/T, N-X-C), cell-attachment RGD, ER-retention KDEL / HDEL,
  N-myristoylation, CaaX prenylation, furin, TEV, thrombin and enterokinase sites, and the His, FLAG,
  HA, Myc, Strep and V5 tags. A motif is a residue pattern (`X` any, `[ST]` one of, `[^P]` none
  of, `^` / `$` the ends) with no severity. Rows select their residues; *Annotate as feature* on a
  selected row adds it; *Copy table* and `--out` give the TSV. The table is yours to change:
  `motif-rules`, `motif-rule-set`, `motif-rule-remove`, `motif-rules-reset` (your changes live in
  `motif_rules.csv`); Tools → Motif settings… (or *Settings…* in the tab) is the dialog, and
  `config-set protein.motifs.disabled` holds the motifs that are off.
- **Reference constant regions are a table.** The references the numbering finds a chain's isotype
  and species by (human IgG1–4, κ, λ and mouse IgG, κ, λ) are `constant_references.csv`; add a row
  for another species or isotype (rat IgG, rabbit κ…) in Tools → Mutation settings… → References
  (`constant-references`, `constant-reference-set`, `constant-reference-remove`,
  `constant-references-reset`; your copy lives in the config directory). A new reference needs a
  name, a chain, the family that numbers it (heavy → EU, kappa, lambda) and the sequence; its numbers
  come from aligning it to that family's defining reference.
- **Numbering never stalls the window.** Finding a protein's constant regions and variable
  domains takes 50 to 300 ms, so it is done once per sequence (the numbering band and the
  Antibody Properties tab share it, whatever scheme each shows) and off the
  interface thread. While a new answer is on its way the tabs keep the last one, marked
  *Updating…* and not clickable (its rows would point at the old sequence), and the band waits
  for its labels rather than drawing them on the wrong residues; a burst of edits is worked out
  once, after a 150 ms pause.
- **Mutations** (`mutations`; a section of Antibody Properties, whose tab is always there for a
  protein): Species, heavy isotype and light type, the closest germline V and J gene
  of each variable domain, and each residue differing from the wild-type constant region of
  the same isotype (`L234A`; an IgG4 is compared with IgG4), with what it is for and its
  engineering set; insertions and deletions in a constant region are reported against the same isotype's wild type (`insG264`, `del239`; a chain ending at EU 446 or 445 is `del447` / `del446`), and a VH joined to CL or a VL to CH1 (a CrossMab exchange) is noted.
  `--include-germline` (a checkbox in the section) adds the variable-domain
  residues that differ from the closest germline; `--out` writes the table. The section's
  **Settings…** button and Tools → Mutation settings… (also Liability settings…, both available with no document open) open a dialog with the mutations,
  patterns and categories tables (the antibody pipeline's `fc_mutations.csv`,
  `fc_mutation_patterns.csv`, `fc_mutation_categories.csv`) to view, add, edit and remove rows
  (`fc-mutations`, `fc-mutation-set`, `fc-mutation-remove`, `fc-mutations-reset`); each category has
  a color picker and its mutations are drawn in that color in the tab; changes are
  your own copy of a file in the config directory. The marker colors are theme keys
  `ui.mutation_*` (Settings → Appearance → Amino acids).
- **UniProt-style feature kinds** (domain, region, motif, active/binding site, signal,
  transmembrane, helix, strand, …), shipped with the feature kinds table like every other
  kind.
- **Translate to Protein…** (`translate-to-document`) and **Reverse Translate…**
  (`reverse-translate`) make a new document of the other type. Reverse translation picks
  codons from a species' usage table by *most frequent*, *least frequent*, *weighted
  random* or *random*, over the selection or the whole protein; the
  DNA carries a CDS and the protein's features. Tables: human, mouse, rat, CHO, *E. coli*
  K-12 and *N. benthamiana* ship (from the Kazusa Codon Usage Database); any other species
  by NCBI taxon ID is fetched and kept (`codon-tables [--fetch TAXID]`).
  **Codon optimization** (a collapsed section, everything off by default; `--gc-target`,
  `--avoid-sites`, `--avoid-list`, `--avoid-repeats`) swaps synonymous codons after the usage
  choice, so the protein never changes: leave out the sites of chosen enzymes (typed names or a
  saved list; both strands, across codon boundaries), break up direct repeats of a chosen length
  or more, and steer the overall GC content toward a target, in that order of priority. The
  result (GC, sites and repeats before and after, codons swapped) is shown after the run.
  **Reverse Translate… opens with nothing open**: the choices that need a protein (This protein, Every
  open protein) are grayed out when there is none, and a folder of protein files can be picked in the
  dialog itself, so a bulk run needs no document.
  **Apply to** (`reverse-translate-batch`) reverse-translates **every open protein** (a new DNA
  document for each, or files with `--out-dir`) or **every protein file in the folder open in
  the Files pane** (`--dir`, `--recursive`, DNA files written to `--out-dir`, never the source
  folder; GenBank keeps the CDS and features, or `--format fasta`). A document that is not a
  protein or fails is reported and the rest still run; the run ends in a per-protein table
  (copyable as CSV).
- **Protein alignment** with BLOSUM62 or PAM250 (`align --matrix`), in every kind (multiple,
  pairwise, to a reference; automatic, global or local); similarity is a positive matrix score; the
  consensus uses `B`/`Z`/`J`/`X`. Settings → Alignment holds the protein defaults, and the
  Align dialog has a Nucleotide / Protein choice (starting on the active document's type) that
  decides which documents and files it offers and whether scores or a matrix apply. DNA and
  protein are not mixed.

### Menus, quick buttons and layout
- **Submenus** open on hover; clicking a submenu's title (the entry with the arrow)
  dismisses the menu.
- **Menu bar**: File · Edit · **Primers** · **Enzymes** · **Translations** · Features ·
  Tools · Navigate · **Window** · Help. The old View menu is now *Window* (Files,
  Inspector, Minimap, Terminal, Reset Layout) and sits after Navigate; its
  Translation submenu became the Translations menu. The first entry of Primers,
  Enzymes, Translations and Features is a show/hide switch for that kind of
  sequence part (`display --primers/--enzymes/--translations/--features`).
- **Quick buttons** above every sequence: one square, symbol-only button each for
  primers, features, enzyme cut sites and translations. Click to show or hide;
  right-click for the same menu as the menu bar, so every dialog is one right-click
  away. Hiding translations remembers them, so showing restores exactly what was there. The
  translations switch reads off whenever nothing is drawn (no frame, no ORFs, and no
  feature that translates), even if "CDS translations" is ticked on a sequence without a CDS.
- **Antibody numbering button** beside the features button above a protein: click to show or
  hide the numbers (variable domains in IMGT plus constant regions in EU when turning on),
  right-click for the same menu as Tools → Antibody numbering.
- **Residue tooltip** on a protein: hover a residue for its position and three-letter name and,
  when the antibody numbering is on, its number (EU in a constant region, the chosen scheme such
  as IMGT in a variable domain, with the insertion letter and the region it sits in).
- **Line-width button** at the right of the quick buttons: fit the window or a fixed number of
  residues / bases (`config-set editor.bases_per_line`; 0 fits). Right-click for the presets, a
  custom width and Sequence view settings. The Properties, Antibody Properties and Motifs tabs
  each have a Settings… button.
- **Panels** (`panels`): Files, Inspector, Minimap and Terminal can each be hidden.
  Dragging the Inspector's edge works with the minimap hidden.
- **Selections in alignments.** Drag over the letters to select sequences × columns, click a
  name for a sequence, a feature or primer for its stretch, the ruler or consensus for whole
  columns; Shift extends; Ctrl+A, Escape and Ctrl+C select all, clear and copy (FASTA). The
  pane's Selection section shows it and copies it with or without gaps. Verbs:
  `align-select` (`--rows`, `--start`, `--end`, `--all`, `--clear`) and `align-copy`
  (`--ungapped`, `--out`); the selection is session state and is not saved.
- **Features, primers and restriction sites in an alignment**, drawn beneath each sequence
  and off by default (`align-view --set features=…, primers=…, enzymes=…, enzyme-set=…`;
  Display section of the pane). Features and primers are kept with each row (so a saved
  `.sfaln` carries them); overlapping ones stack in lines; sites are found in the stretch
  each row shows.
- **Unnamed new documents are numbered** (`untitled`, `untitled 2`, …), so several stay
  distinguishable; the Files pane is headed by the name of the folder it shows.
- **Dialogs** open centered on the screen, block everything behind them, and can be
  dragged afterwards. Deleting a feature kind, a common feature or primer, or an
  enzyme set asks for confirmation first.

### Primers
- **CDR Graft** (Tools → CDR Graft…; `cdr-graft`) grafts the CDRs of an antibody variable
  domain (the donor, such as a mouse antibody) onto a germline framework. The domain is found and
  numbered; **the numbering you pick** (IMGT, Kabat, Chothia, Martin or AHo) says which residues
  are CDR, and those stay the donor's. Every framework residue comes from the closest germline of
  the species you pick (human by default): the V gene is chosen from a **ranked list** by how many
  framework residues it shares with the donor, then by how many Vernier positions (you can choose
  another), and the J gene gives the fourth framework. The **Vernier zone** (Foote & Winter 1992,
  Kabat numbering, whichever scheme the CDRs use) is listed with the residue the acceptor gave,
  the donor's, and the **back-mutation** that would restore the donor's (`A71R`); tick one to apply
  it (`--back-mutate H71`). **Build** opens the graft as a new protein (the residues round the
  domain kept, unless "just the variable domain"), with the three CDRs and each Vernier position as
  features; a Vernier feature's note records the acceptor's and the donor's residue and the
  back-mutation, so the zone stays tracked once the graft is a document. `--out` writes FASTA.
- **Gibson assembly** is a join method of the assembly engine (`assemble --method gibson`, or
  `gibson:N` for the fewest shared bases, default 20; a Gibson choice with an overlap setting in
  the workbench's Join menu): in bin order, each fragment's last bases must equal the next one's
  first bases (the longest overlap, at least the minimum), the product keeps each overlap once,
  and it closes into a circle when the last end overlaps the first start.
- **A file picker opened from a dialog is in front of it.** The Align, Assembly Wizard, Reverse
  Translate and Remove Restriction Sites dialogs step aside while their file or folder picker is up, so the
  picker is not hidden behind them and its list scrolls with the wheel and the touchpad.
- **Symbols draw everywhere.** Arrows, prime marks, triangles and the like were missing from labels
  (egui's main font lacks them); the symbol font is now a fallback of every label, close and
  check marks use the icon font, and a test checks that every symbol in the interface has a glyph.
- **Assembly Wizard** (File → Assembly Wizard…; `assembly-design`) plans a **restriction digest +
  ligation**, **Golden Gate** or **Gibson** assembly. Choose the method (Golden Gate's enzyme is a list of the Type IIs enzymes that leave an overhang, with BsaI, BsmBI, BbsI, SapI, Esp3I and PaqCI first),
  then the parts in joining
  order, backbone first: each is an open document (or a file) used as it is, cut with enzymes, or
  made by **PCR with primers designed for the method**. **Preview** shows the parts with their true
  ends, every junction, the primers to order (the tail in grey) and the product; **Build** adds
  the primers to their source documents and opens the product as a new document. The tails are the
  point: ligation primers carry the sites of their part's enzymes; Golden Gate primers carry the
  Type IIs enzyme's site and the junction's overhang (a digested part fixes its own; the others are
  typed or chosen as the set with the best published fidelity, which is shown per junction and for
  the whole set); Gibson primers carry homology to the neighbour (two neighbouring PCR parts each
  carry half of the overlap, a PCR part next to one that cannot take a tail carries all of it; the
  overlap is a **minimum**, `--min-overlap`, default 20: the design uses the shortest overlap at or
  above it that melts at 50 degrees C or more, up to 40 bases, and shows its length, Tm and GC; between
  parts that take no primers an existing overlap must be at least the minimum). A junction that does not match, an enzyme that cuts
  inside an amplified region, and ends that share no sequence are reported, and nothing is built
  from parts that do not close. The wizard joins with the same engines as the workbench, not
  through a recipe, because designed primers and chosen digest pieces are not recipe bins.
- **The alignment's scores, display settings and consensus are a tab of the right-hand pane**, the
  **Alignment** tab beside Features, Enzymes and Primers: it comes forward when an alignment's tab is in front
  and goes when a sequence's is, and the alignment itself now has the whole of its tab.
- **Two buttons at the right of the menu bar minimize the side panes separately**: the left one hides
  and shows the Files pane (`panels --files false`), the right one the Inspector and Minimap together
  and brings back the ones it hid (`panels --inspector false --minimap false`). Each button is a caret
  pointing toward the edge its pane minimizes to (left for Files, right for the Inspector side), and the
  opposite way once minimized.
- **The status bar describes an alignment** while its tab is in front (sequences, columns, selection)
  instead of saying no file is open.
- **Hovering a letter of an alignment gives a tooltip** like a plain sequence: a protein's residue and
  position, a DNA base's position, and the alignment column; a gap says so.
- **Open Folder… starts in the folder already open** in the Files pane.
- **Shift-clicking a feature extends the selection to its far end**: its end when it lies ahead of the
  selection's anchor, its start when behind, so the whole feature joins the selection.
- **An `.ab1` file opens by itself**: File → Open, a double-click in the Files pane, a drop on the window or
  `seqforge open read.ab1` shows it as a tab with its called bases (poor calls dimmed), the chromatogram
  and the quality of each call; opening it again brings the same tab forward. It opens unsaved (marked
  with the asterisk). It is a sequence, not an alignment: Ctrl+S and Save As offer GenBank (default) or
  FASTA, bases only, without the trace (`align-save --out read.gb`; the file name's extension decides
  what is written, and a GenBank file takes only a single sequence). (Align it to a reference with
  Align → Sequencing reads.)
- **Drag and drop**: files dropped on the window open like File → Open (several at once, any kind
  `open` takes: sequences, alignments, `.ab1` traces); a dropped folder becomes the folder in the Files
  pane. A "Drop to open" hint covers the window while files are dragged over it.
- **Sequencing read alignment** (Tools → Align… → Sequencing reads; `trace-align`): aligns reads to
  references and keeps the chromatograms. A read is an `.ab1` trace or a sequence in a FASTA or
  GenBank file (each record of a multi-FASTA is a read; a folder gives all three kinds, minus any
  file used as a reference). A trace is trimmed of its poor-quality ends (ten calls in a row must
  average Phred 20; `--min-quality`, `--no-trim`); a FASTA or GenBank read has no quality and is kept
  whole. Each read is turned to match the reference when it ran the other way (found by shared
  12-mers) and aligned to it: **Automatic** (the default), **Global** or **Local** (`--mode auto`,
  `global`, `local`; a choice in the wizard). Reads are scored stricter than other alignments (match +2,
  mismatch -3, gap -5 / -2, which break even at 60% identity rather than 44%), so a read is not stretched
  across an insert its reference lacks: only the stretch that really matches is aligned. The reads that share a reference make one alignment tab. In the tab every base
  that differs from the reference, and every gap inside a read, has a colored background ("Mark
  mismatches"), calls of poor quality are dimmed, and under each read is its **chromatogram**: the
  four channels as lines in the bases' colors (a reversed read in the colors of the strand shown),
  stretched to sit under the aligned letters, with the quality of each call as a bar ("Show
  chromatograms"; the waveform button at the top right of the tab hides and shows them). A read
  from a FASTA or GenBank file has no chromatogram and no trace lines, and an alignment with no
  trace anywhere starts with chromatograms off. **Bulk**: give any number of reads (files, a folder, a glob) and references
  (open documents or files); a read goes to the reference named in its file name, else the one it
  shares the most sequence with, or to the one you choose per read (`--pair READ=REFERENCE`); a
  read that matches nothing is reported, not aligned. `--out` saves the alignments as `.sfaln`
  files, which remember the trace files so the chromatograms come back when reopened.
- **Design Primers…** (Primers menu; `design-primers`) is a wizard that designs a forward and a
  reverse primer to amplify the **selection** (or the whole sequence). The primers' 5' ends sit at
  the target's ends, and if no primer fits there the ends move outward a little at a time (up to
  50 bases; the notes say how far; `--slack N` fixes it, `0` is exact). Each primer meets limits
  you set: length, Tm (nearest-neighbor, of the annealing part only), GC content, a GC clamp, runs
  of one base, hairpin stability and 3' self-pairing; the pair must have close Tm and 3' ends that
  do not pair. Several ranked sets are listed; **Add to document** puts the chosen one on the
  sequence as primers, one undo step (`--add --set N`), and **Copy** gives a table. **Point
  mutations** (`--mutation A123G`, `120-125:ACGTAC`, `del120-125`, `ins120:ACG`, positions from
  1, the old base checked) are built in by overlap-extension PCR: each change gets a pair of
  mutagenic primers that are exact reverse complements across it, and the reply lists the
  fragments that join in the second PCR; changes too close together are refused with advice.
  **Tails** go on the 5' end of an outer primer: any sequence (an overlap with the neighbouring
  part) and/or a restriction site by enzyme name (a Type IIs enzyme takes its overhang), in that
  order before what anneals. When nothing fits, the message says what ruled the candidates out.
- **Primers menu**: Add Primer (Ctrl+R), Edit Primer, Delete Primer, Run PCR, Common
  Primers, Add All Common Primers Found. One dialog (Add · Edit · Delete · PCR)
  carries everything the Primers pane does: the same field editor with live Tm and
  QC, binding sites with Attach / Rescan, and delete with confirmation (`add-primer`,
  `update-primer`, `remove-primer`, `rescan-primer`, `pcr`).
- **Common primers library** (T7, T3, SP6, M13, pGEX, CMV, BGH, …) plus your own, all in
  one `common_primers.csv` in the install `data` folder (a plain editable file). The dialog
  finds the library's primers on the open sequence, lets you tick the ones to add as bound primers
  (or add every one found, one undo step), and browse, edit and remove your own. Verbs: `common-primers`,
  `common-primer-add`, `common-primer-edit`, `common-primer-remove`, `detect-primers`.

### Enzymes
- **Enzymes menu**: Show enzymes, Enzyme Set (built-in sets and your own), Choose
  Enzymes, Manage Enzyme Sets, four ways to digest, and Methylation. Digestion itself
  is unchanged: these are more ways to reach it (`enzymes`, `digest`).
- **Digest with** — *Selected Enzyme(s)* (the selected cut site's enzyme, or both
  enzymes of a shift-selected fragment), *Shown Enzymes* (the Enzymes pane's list,
  saved or not), *List ▸* (one of your saved sets or a built-in set), and *Chosen
  Enzymes…* (tick from the shown enzymes, or widen to the whole catalog). All use
  `digest --enzymes`.
- **Cut-to-cut selection**: click a cut site on the sequence or in the Enzymes pane,
  Shift-click a second; the selection runs from cut to cut on each strand, so the
  two strands may end unevenly. Copy gives the top strand, Copy As → Reverse
  Complement the bottom (`select-cut`).
- **Enzyme Sets dialog** (moved here from Settings): create, edit and delete sets,
  save the shown enzymes as a set, and choose what new views open with
  (`enzyme-lists`, `enzyme-list-save`, `enzyme-list-delete`, `enzyme-default`).
- **Digest dialog**: lists the shown enzymes (all ticked); *Offer every enzyme*
  widens it to the catalog. Digest, show, or add them to the shown set.

### Translations and ORFs
- **Translations menu**: Show translations, CDS translations, run-on, Show All ORFs
  (Ctrl+Shift+O), ORF Options, frame lanes. **ORF Options** is a dialog (shortest
  ORF, start-to-stop or stop-to-stop, strands) acting on the view as you change it
  (`display --orfs --orf-min-aa --orf-stop-to-stop --orf-forward-only`).
- **Show All ORFs draws only the frames that have an ORF**: a frame with none gets no lane, so the
  band is no taller than it needs to be (a frame you turned on yourself stays, empty or not).
- **ORF defaults are part of Settings** (`translation.show_orfs`, `min_orf_aa`,
  `orf_stop_to_stop`, `orf_forward_only`) and persist; the dialog's *Use for new
  views* saves the current options there.
- **Stop codons** are always a red `*` with no background; the color is a setting
  (`colors.translation.stop`).
- **Double-click a residue** selects its whole translation: the ORF, else the
  translated feature that covers it.

### Features and feature kinds
- **Delete from the Inspector**: with a feature or primer selected in the right pane (click its
  row), Delete or Backspace opens the same two-step delete confirm as on the map; nothing happens
  while a field is being edited. The delete itself is `remove-feature` / `remove-primer`.
- **Common features library** — well-known elements plus your own, all in one
  `common_features.csv` in the install `data` folder (a plain editable file). Coding entries match by protein in all six frames,
  everything else by nucleotides within an identity threshold, circular-aware.
  Verbs: `common-features`, `common-feature-add`, `common-feature-edit`,
  `common-feature-remove`, `detect-features` (`--add` annotates the hits, one undo step).
- **Features → Common Features…**: *Detect*, *Browse library* (edit or remove your own
  entries),
  *Add to library*.
- **Feature kinds table** (`feature_kinds.csv`): names, dark/light colors and whether
  each kind is translated. Every row, shipped or your own, is editable and removable;
  Settings → Data tables → Restore Defaults brings the shipped table back. **Features → Edit
  Feature Kinds…** (`feature-kinds`, `feature-kind-set`, `feature-kind-remove`,
  `feature-kinds-reset`).

### Sequence view
- **Find** (Ctrl+F; `find`): the bar stays open after a search (change the pattern or the mismatches
  and press Enter or **Find** to search anew; Enter again steps through the matches, see below) and the hits stay marked in orange. **Clear**, the bar's ✕
  and Escape close the bar and remove the highlights; the selection is left where it is.
- Strand rail, 5'/3' designators, monospaced ink, letter spacing, bases per line
  (fixed or fit to window), rail gap, track spacing and cut-site spacing options;
  enzyme names sit as close to the sequence as what is under them allows; the
  sequence is centered in its window.
- A separate **sequence panel background** color.
- **Clicking blank space deselects** (DNA and protein), including the empty pane below the sequence. A click off the sequence collapses a selected range or object to a caret (the `select` verb makes the same selection).
- **Double-clicking a translation selects all of it**, including the "in frame with …" continuation past the end of a CDS.
- **The status bar counts from 1**: `sel 1–N` (inclusive) matches `pos` and the ruler.
- **Pasting over a selection** replaces it, as typing does, in one undo step: Ctrl+V and the
  menus' Paste with a selected stretch put the clipboard in place of it (previewed first), and
  `paste --pos N --end M` replaces `N..M` (a bare caret still inserts).
- **Pasting text from another program** is read for the kind of document being pasted into, so a plasmid copied from Benchling pastes as DNA even right after working in a protein document.
- **Clicking and dragging** place the caret at the nearest boundary between two bases, as a
  text editor does, so a drag that starts on the last base (right to left) takes it.
- **Double-click a translated residue** selects the whole translation: its ORF, else the
  translated feature, else everything the reading-frame lane translates.
- **The center dock always shows what is open**: every open document has its tab, and Welcome
  shows when nothing is. Opening a file that is already open brings its tab forward, or
  restores it if it was lost.

### Editing tools and files
- **Open from Benchling** (File → Open from Benchling…; `benchling-open <ID>`): type a Benchling
  registry ID and the sequence opens as a new document — a plasmid, NT part or DNA fragment
  (circular or linear, with its annotations and primers) or an AA part (a protein). Only those two
  kinds, and only by registry ID; anything else answers "cannot find item". The tenant and API key
  are Settings → Benchling (`benchling.tenant`, `benchling.api_key`), saved only in this computer's
  `settings.toml`: themes never carry them and `config-list` shows the key as `(set)`.
- **Open from UniProt** and **Open from NCBI** (File menu; `uniprot-open <ID>`, `ncbi-open <ID>
  [--db nucleotide|protein|auto]`): type an accession and the sequence opens as a new document,
  with no account needed. UniProt takes an accession (`P00533`), an isoform (`P00533-2`, no
  features) or an entry name (`EGFR_HUMAN`) and brings the entry's features: signal peptide, mature
  chain, domains and regions, transmembrane stretches, binding and active sites, glycosylation and
  other modified residues, and each disulfide's two cysteines (variants, mutagenesis and secondary
  structure are left out). NCBI takes a nucleotide (GenBank, RefSeq) or protein (GenPept)
  accession, with or without its version, and opens the record as a downloaded `.gb` would.
  Neither has a keyboard shortcut.
- **Search instead of an ID** (the same three dialogs; `record-search <uniprot|ncbi|benchling>
  <WORDS> [--organism SPECIES] [--db nucleotide|protein|auto] [--limit N]`): text that is not an
  accession or registry ID is searched for and the best matches (10; at most 50) are listed with
  their ID, name, description, species and length. Double-click one, or highlight it and press
  Open selected, to open it through the ordinary fetch. An ID that turns out not to exist is
  searched for as words, and the Search button searches even for text that looks like an ID.
  UniProt searches names, genes and descriptions (its own query syntax also works, e.g.
  `gene:EGFR AND reviewed:true`); NCBI searches the nucleotide database, the protein one, or both
  alternating; Benchling searches the names of registered sequences (DNA and amino-acid) with the
  tenant and key from Settings. UniProt and NCBI can be limited to a **species**: Human, Mouse,
  Rat, Cynomolgus monkey, Rhesus macaque, Rabbit, Dog, Pig, Chinese hamster, Chicken, Zebrafish,
  E. coli or yeast from the drop-down, or Other with any NCBI taxon ID (`9606`, `txid10090`) or
  name; `--organism` takes the same (`human`, `cyno`, `Macaca fascicularis`, `9544`). A taxon
  includes its strains and subspecies.
- **BLAST at NCBI** (Tools → BLAST at NCBI…; `blast --public-ok`): search NCBI's public servers with
  the active sequence or its selection (`--start`/`--end`): blastp, tblastn, blastn or blastx
  (those that fit the document), against a chosen database (`nr`, `refseq_protein`, `swissprot`,
  `pdb`, patents … or `core_nt`, `nt`, `refseq_rna` …), optionally limited to an organism (a list of
  common ones, or a name or taxon id; `--organism`), with an E-value cutoff and a hit limit. The
  dialog only chooses the search: it closes when the search starts, and the search runs in its own
  **BLAST tab**, so the rest of the program stays usable while NCBI works (several searches can run
  at once, one tab each). The tab shows what the search is doing, how long it has run and its NCBI
  request ID with a link to that search on the BLAST site, and can cancel or repeat it; closing
  the tab stops the wait. Hits list accession, description, organism, identity, E-value and score;
  **Open** on a hit is `ncbi-open`, and `--out` / Copy table give the TSV. The sequence is sent to
  NCBI and may be logged there, so the dialog opens with a warning not to search confidential or
  proprietary sequences and will not start until the sequence is confirmed public; the verb
  refuses without `--public-ok`. The search is polled no faster than NCBI asks (once a minute).
- **GenBank round trip**: a feature's or primer's name is written as `/label`, so it
  reads back the same even when it also has a `/note` or `/gene`; the loader prefers
  label, then gene, product, note.
- **Shortcuts**: Ctrl+N (File → New…) asks for a linear sequence, a circular plasmid or a
  protein (the `new` verb); Ctrl+C copies the selection, Ctrl+Shift+C the amino acids of the
  selected DNA (frame 1 from its first base) and Ctrl+Alt+C its 3' strand read 5' to 3' (`copy
  --reverse`). Copy As in the menus shows the chords. The amino acids copied from DNA paste
  into a protein document (and are not offered to a DNA document, whose alphabet they overlap).
  A DNA selection's right-click menu has **Open Translation in New File** (frame 1 from the
  selection's first base; `translate-to-document`).
- **Keyboard shortcuts are yours to change** (Settings → Keyboard; `keybindings`,
  `keybinding-set <id> <chord|none>`, `keybinding-reset [id]`). Every command that has a
  shortcut (New, Open, Save, Find, Go to, Add Primer, Show ORFs, tab and pane switching, …, plus
  a few with none to start: Open from Benchling, Settings, the panel toggles) can be rebound or
  unbound, with Change / Remove / Reset per command and Reset all. A combination another command
  uses is refused. **The menus always show the current shortcut**, and a command with none
  shows no text. Changes apply at once and are saved in `keybindings.toml`
  (`command_id = "chord"`, `cmd` being Ctrl on Windows and Linux and Command on a Mac; the older
  `"chord" = "action"` lines still read). Copy, Cut, Paste, Undo, Redo, Select All and the two
  special copies are fixed, and listed as such.
- **Open CSV** in every dialog that is a table (Mutation Settings: the tab's table, including the
  reference constant regions; Liability Settings; Feature Kinds; Common Features; Common
  Primers): opens the table's CSV in your editor, writing it first from the table as it is now when
  the file does not exist yet (Common Features and Primers files hold the shipped entries and yours). **Reload** reads
  the tables from their files again after you edit them.
- **Dialogs can be moved**: they open centered and stay where they are dragged (an idle pause
  between frames no longer counts as reopening them).
- **Dialogs are fixed-size**: they open centered at a set size and scroll, never
  growing with their contents.
- **Restriction-site removal** (`clear-sites`): re-codes sites without changing the
  protein; a fixed-size, scrolling results dialog; one undo step.
  **Apply to** in the dialog (`clear-sites-batch`) cleans **every open document** (each edited in
  place, one undo step each, proteins skipped; `--all-open`) or **every sequence file in the
  folder open in the Files pane** (`--dir`, with `--recursive` for subfolders): cleaned copies go
  to another folder (`--out-dir`, suggested beside the original) and the originals are never
  touched, and a file with no site gets no copy. A file that fails is reported and the rest
  still run; the run ends in a per-document table (sites, bases changed, result; copyable as CSV).
- **Right-click a folder in the Files pane → Show in Explorer** (`reveal PATH`) shows it in Explorer,
  Finder or the file manager. A **file's** menu has Open, Export File… (opens it, then Save As),
  Duplicate File (`name copy.ext`), Rename File…, Copy File Name, Move File…, Show in Explorer, Show File
  Extensions (a tick; the choice is remembered) and Delete (to the Recycle Bin, after a confirmation).
  The disk actions are the `files` verb (`files --action duplicate|rename|move|delete|open-folder PATH
  [--to NAME-OR-FOLDER]`); it never overwrites a file, and a rename keeps the file's extension (the dialog edits only the name; the verb adds it to a bare name and refuses a different one). A file that is open in a tab cannot be renamed; close it first.
- **The Files pane's rows are spaced out and carry an icon** by what the file is: DNA, protein (a
  GenBank `LOCUS … aa` or a FASTA of amino acids is told from DNA by looking at its first lines),
  alignment, peptide or trace.
- **File → Open Recent File and Open Recent Location**: the recently opened files, and the folders
  recently shown in the Files pane (`files --action open-folder`). Both are remembered between runs.
- **The Files pane reopens on the folder it last showed** (with its expanded sub-folders).
- **Save dialogs have the file type drop-down too** (SeqForge DNA, GenBank, FASTA …); picking a type gives the file name that type's extension. (The dialog library is vendored in `vendor/egui-file-dialog` for this.)
- **Open and save dialogs remember pinned folders** between launches (one list shared by every dialog), and right-clicking a file or folder in them offers **Rename…** and **Delete…** (a folder delete removes its contents; both ask first, and Enter never confirms a delete). A pinned folder that is renamed keeps its pin.
- **Files pane: more for a selection, and Copy File To…** — with several files selected the right-click menu has Duplicate Files, Copy File Names (one per line) or (Tab-Separated), Copy Files To… and Move Files…; a single file gains Copy File To… (the `files` verb has a new `copy` action; the others run it once per file).
- **File dialogs have a file-type filter** like any standard open/save box: Open offers
  sequences and alignments, GenBank, FASTA, Alignments, All files; Save As offers GenBank and
  FASTA; alignment saves and the Align dialog's Browse have their own.
- **Documents with no file start unsaved.** A sequence opened from Benchling, UniProt or NCBI,
  and every document a command makes (a PCR product, an assembly, a translation, a reformat) has
  never been saved, so it opens with its tab marked and Ctrl+S asks where to put it; after
  that it is the file's document and Ctrl+S saves in place. Closing it asks first. A blank
  New document stays clean until you edit it.
- **An asterisk after a tab's name** marks a document with unsaved changes.
- **Save As** opens in the document's folder with its name (a FASTA offered as
  `.gb`); a name typed with no extension is GenBank. Saving in a different format
  (FASTA ↔ GenBank) leaves the open document as it was and opens the new file in a
  new tab (`save-as`).
- **Saving as FASTA** warns when it would drop features or primers, and offers to
  save as GenBank instead (or save the sequence only).
- **One Align tool** (**Tools → Align…**) for everything: there is no choice of alignment type and no
  separate Align Sanger Reads dialog. The sequence type (nucleotide or protein) is kept. On the left
  is a darker box of the sequences to pick from, in three sections: the **open documents**, the
  **files of the project folder** (the folder open in the Files pane) and the **files added** with
  Browse or a path or `*` pattern. A file can be GenBank, FASTA or an `.ab1` trace. Each row has a
  check mark to align it, a **Circ** check mark (the sequence is a circular plasmid: as its file says, unless
  changed here), a **Ref** check mark that makes it the reference of the whole alignment
  (the sole one, it is picked too; while it is ticked no sequence can have a reference of its own),
  and a drop-down that gives that sequence a reference of its own, chosen from the others in the list
  (nucleotides only, and only while no Ref is ticked). On the right are the options, grayed out when the
  picks do not use them: refinement rounds only for a multiple alignment, pairing (automatic, global,
  local) only for two sequences or a reference, trimming only when a trace is picked, consensus and
  name not for reads. What runs follows: two sequences are a pairwise alignment, more a multiple
  one; a Ref makes it each-to-a-reference (`align --kind reference`); nucleotides with a trace, or
  with references of their own, run `trace-align` (trimmed, turned to the reference's strand, sorted
  among several references; open documents are reads too: `trace-align buffer:2 --reference buffer:1
  --pair NAME=REFERENCE`, with `--match --mismatch --gap-open --gap-extend` to replace its stricter
  read scores). `align` itself reads `.ab1` files and keeps their chromatograms on the rows.
  The chromatogram under a line runs the whole width of its first and last columns (half a column
  past each end), so a peak at the edge of a line is not cut in half. Chromatograms can be hidden (the waveform button of the tab); while shown, the selected columns of
  a read and the trace and column under the pointer are highlighted.
- **Circular sequences are aligned as circles.** Two circular sequences about as long as each other
  are turned before aligning: the second is reverse-complemented when it is on the other strand and
  rotated to start where the first starts (shared 12-mers vote for the rotation; when the copies differ by
  a deletion each side of it votes for its own rotation, and the one whose alignment scores best is used,
  so the deletion comes out as one gap), with its features
  and primers turned along; the alignment's pane says what was done (`notes` in the `.sfaln`).
  Against a circular reference (`align --kind reference`, `trace-align`), a sequence at most half
  its length may run across the origin: it is aligned to the reference written twice and shown whole
  on the reference carried on past its end, the reference's features there repeated. Which
  sequences are circular is never guessed: a GenBank file says so in its LOCUS line (a FASTA is
  linear), and the request can say otherwise: `align --topology SEQUENCE=circular|linear`
  (repeatable; `trace-align --topology` for its references), the Align dialog's **Circ** box on each
  row (ticked as its file says; only a change is sent). A plasmid and its contig FASTA, ticked
  circular, that differ by one base come out one base different, end to end. Linear sequences are
  never turned.
- **Alignment counts**: the pane's Scores section, and the per-sequence table for a reference
  alignment, give the **identical** and the **similar** columns as counts out of the columns of the
  aligned stretch (gaps inside it count; free end overhangs do not), beside the percentages; the
  `align` reply has `identical`, `similar` and `total` for every pair.
- **Alignment** (`align`, **Tools → Align…**), nucleotides:
  - *Kinds*: multiple (progressive, optionally refined), pairwise, and each sequence to a
    reference. Affine gap costs with adjustable scores; free end gaps unless charged.
  - *Pairing* (pairwise and to a reference): **Automatic** (the default) chooses for each pair from
    the lengths: global when the shorter sequence is at least half the longer (two whole
    plasmids), local when it is shorter than that (a read or an insert against a plasmid);
    **Global** goes end to end and **Local** keeps only the best-matching stretch, whatever the
    lengths. An automatic alignment records the mode it came to (local if any sequence was cut
    to a stretch). `--mode auto|global|local`, the Align dialog and Settings → Alignment choose it.
    A global alignment of long sequences (two plasmids of 10 kb or 50 kb) is split at stretches of 20
    bases (6 residues) that both sequences contain exactly once, in the same order, and aligned piece
    by piece, so it needs no more memory than a pair of 8,000 bases; it can score slightly below the
    best alignment of the whole, and it is refused only when the sequences are long and share no such
    stretch. A local alignment is still limited to about 8,000 × 8,000 bases.
  - *Results*: aligned rows, consensus (threshold, IUPAC codes or `N`), and identity,
    similarity (identical, transitions, `N`) and score for every pair.
  - *Alignment documents*: an alignment is a tab beside the sequences and saves as a `.sfaln`
    file (rows, sources, features and primers, method, scores, consensus, notes and display
    settings, and each read's chromatogram: the `.ab1` bytes are embedded) that reopens as it was,
    even if the `.ab1` files have moved. A saved alignment's tab also comes back when SeqForge
    is restarted. Ctrl+S on an alignment's tab saves it to its `.sfaln` (asking where the first
    time; Save As too) and clears the dot on its tab; the sequence behind it is not touched.
    FASTA and Clustal remain export formats.
  - *The tab*: the alignment on the sequence panel's background (the pane beside it uses the
    panel color), in blocks (ruler, names, position numbers, match symbols,
    consensus, base colors, conservation shading, dots for matches, symbols you can change)
    and a right pane with the scores, display options, consensus options, **Make sequence**,
    and Save / Export. **Reset** returns the display to the Settings defaults. Buttons at the top
    right, like the sequence view's: the **line-width** button switches between blocks that fit
    the window (columns per line 0, the number on screen is in its tooltip) and a fixed number of
    columns, its right-click menu picks 40-120 or another number (`align-view --set
    columns-per-line=N`, `0` fits), and a **chromatograms** button (when a row has a trace).
  - *The dialog*: open documents, the sequence files in the folder the Files pane is showing,
    and other files (all listed by file name; Browse, or a box for paths and `*` patterns) —
    nothing is ticked to begin with — kind, a reference chosen by name from those, method,
    scores with *Reset to defaults*, consensus, a name (default "Alignment"); the result opens
    as a tab. A fixed size that scrolls. Defaults live in Settings → Alignment.
  - *Verbs*: `align` (`--kind --mode --reference --match --mismatch --gap-open --gap-extend
    --refine --consensus-threshold --consensus-n --consensus-out --out --format --open
    --name`), `align-show`, `align-view`, `align-save`, `align-consensus`, `align-close`.

### App icon
- SeqForge has an app icon: the window/taskbar icon is set at startup, the Windows
  executable carries it (embedded by `crates/seqforge-app/build.rs`), and
  `cargo bundle` uses it for macOS. The art lives in `crates/seqforge-app/assets`
  (`icon-512.png`, `icon-256.png`, `icon.ico`, `icon.icns`); replace those files and
  rebuild to change it.

### Settings, themes and colors
- **Settings** (Edit → Settings…): Appearance, Sequence view, Minimap, Alignment,
  Behavior, Files & keys. Every section starts collapsed each time it opens. Appearance, Sequence view and Minimap
  show a **live preview** of a sample sequence drawn with your unapplied changes.
- **Themes carry the whole look**: colors, interface colors and (if the theme opts
  in) view settings in one portable file (`themes`, `theme-save`, `theme-export`,
  `theme-import`, `theme-delete`).
- **Interface colors**: panels, dialogs, fields, table stripes, three button states,
  borders, text, accent.
- **Color pickers have a Hex field** (`#RRGGBB`, `#RGB`, `#RRGGBBAA`); tabbing into
  any text field selects all of it.
