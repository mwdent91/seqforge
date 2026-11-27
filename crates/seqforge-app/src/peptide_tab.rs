//! The peptide editor: a picture of the peptide above, its one-line text under it.
//!
//! A peptide tab (File → New → Peptide, or a `.sfpep` file) is split in two. The top shows the
//! chain from the N-terminus to the C-terminus as residue circles; branches hang below their
//! residue, modifications sit on top of it and bonds (disulfides, lactams) arch over the chain.
//! Click a residue, a branch piece, an end or a bond for its menu: change the residue, add a
//! modification or a branch, bond it to another residue, insert or delete. The bottom is the
//! same peptide as text (see [`seqforge_bio::Peptide`] for the notation); typing there redraws
//! the picture, editing the picture rewrites the text. A `.sfpep` file holds that text and
//! nothing else, so opening it rebuilds the picture.
//!
//! The editor is deliberately GUI-only (no command-line verbs). The residue and group tables
//! behind its menus are CSV files in the config folder, edited in **Tools → Peptide library**.
//! The Properties pane on the right (mass, charge, pI, extinction coefficient …) is
//! [`show_pane`].

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use egui::{Align2, Color32, FontId, Id, Key, Modifiers, Order, Pos2, Rect, Sense, Shape, Stroke, StrokeKind, Ui, Vec2};
use seqforge_bio::{BondKind, Code, GroupKind, Peptide, PeptideLibrary as Library, Res};

use crate::config::Config;

/// The file extension of a saved peptide.
pub const EXTENSION: &str = "sfpep";

/// True for a path that is a peptide file.
pub fn is_peptide_path(path: &Path) -> bool {
    path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case(EXTENSION))
}

/// What a menu is about.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Target {
    Res(usize),
    NTerm,
    CTerm,
    /// Piece `k` of residue `i`'s branch.
    Piece(usize, usize),
    /// The bond with this ring number.
    Bond(u32),
    /// The plus after the last residue.
    Append,
}

/// What a residue pick does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Pick {
    Change,
    Before,
    After,
    Append,
}

/// What a branch-piece pick does.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PiecePick {
    /// Add to the end of residue `i`'s branch.
    Add,
    /// Replace piece `k`.
    Replace(usize),
    /// Insert after piece `k`.
    After(usize),
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Page {
    Main,
    Residues(Pick),
    Mods,
    Branch(PiecePick),
    Link,
}

#[derive(Debug, Clone, Copy)]
struct Menu {
    target: Target,
    page: Page,
    pos: Pos2,
}

/// One edit chosen in a menu.
#[derive(Debug, Clone)]
enum Action {
    SetStd(usize, char),
    SetCustom(usize, String),
    ToggleD(usize),
    ToggleMod(usize, String),
    AddPiece(usize, String),
    ReplacePiece(usize, usize, String),
    InsertPiece(usize, usize, String),
    CutBranch(usize, usize),
    /// Take piece `k` out of residue `i`'s branch (the pieces after it close up).
    RemovePiece(usize, usize),
    Link(usize, usize),
    Unlink(usize),
    RemoveBond(u32),
    InsertStd(usize, char),
    InsertCustom(usize, String),
    Delete(usize),
    /// Switch residue `i` to its D (`true`) or L form.
    SetD(usize, bool),
    /// Put modification `name` on residue `i` (`true`) or take it off.
    SetMod(usize, String, bool),
    /// Remove these residues, modifications and branch pieces (each as its own single action would).
    DeleteSel(Vec<Sel>),
    /// A new feature on these residues; the Features tab opens on it to write its text.
    AddFeature(Vec<usize>),
    /// Delete every feature that covers any of these residues.
    DeleteFeaturesAt(Vec<usize>),
    /// Take every residue out of the chain (the ends stay).
    Clear,
    NTerm(String),
    CTerm(String),
    JoinEnds,
}

/// A selectable part of the chain. The chain order is the order the notation writes them in, not
/// the order the picture draws them: a residue, then its modifications, then its branch pieces.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Sel {
    Res(usize),
    /// Modification `j` of residue `i`.
    Mod(usize, usize),
    /// Piece `k` of the branch on residue `i`.
    Piece(usize, usize),
}

impl Sel {
    /// Where it comes in the chain.
    fn key(self) -> (usize, u8, usize) {
        match self {
            Sel::Res(i) => (i, 0, 0),
            Sel::Mod(i, j) => (i, 1, j),
            Sel::Piece(i, k) => (i, 2, k),
        }
    }
}

impl PartialOrd for Sel {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for Sel {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        self.key().cmp(&other.key())
    }
}

/// Every selectable part of `p`, in chain order.
fn chain_items(p: &Peptide) -> Vec<Sel> {
    let mut out = Vec::new();
    for (i, r) in p.residues.iter().enumerate() {
        out.push(Sel::Res(i));
        out.extend((0..r.mods.len()).map(|j| Sel::Mod(i, j)));
        out.extend((0..r.branch.len()).map(|k| Sel::Piece(i, k)));
    }
    out
}

/// One open peptide.
pub struct PeptideDoc {
    pub name: String,
    pub path: Option<PathBuf>,
    pub peptide: Peptide,
    /// The text under the picture, as typed.
    pub text: String,
    /// Why the text does not read, if it does not (the picture keeps the last good reading).
    pub error: Option<String>,
    /// Changed since it was opened or saved.
    pub dirty: bool,
    /// What is selected, in chain order: residues, modifications and branch pieces.
    sel: Vec<Sel>,
    /// The part last clicked: Shift-click selects from it to the one clicked.
    anchor: Option<Sel>,
    /// Delete was pressed: what is selected is shown in red, and Enter deletes it (Esc or any
    /// other click backs out).
    armed: bool,
    menu: Option<Menu>,
    /// The menu of the notation box (right-click), which writes text instead of editing the picture.
    text_menu: Option<TextMenu>,
    /// The residue menu inserts D amino acids.
    pick_d: bool,
    /// This tab's own choice to wrap the picture to the width of the pane (the chain snakes down
    /// it) or run it out to the right; `None` follows Settings → Peptide.
    pub wrap: Option<bool>,
    /// The peptide as it was before each change (Ctrl+Z steps back through them), and what undo
    /// took off (Ctrl+Y puts back).
    undo: Vec<Peptide>,
    redo: Vec<Peptide>,
    /// The text under the picture is being typed in: its keystrokes make one undo step, until the
    /// box loses focus or the picture changes something.
    typing: bool,
    /// The right-hand pane shows the Features tab rather than the properties.
    pub view_notes: bool,
    /// The text box of this feature takes the keyboard on the next frame (after Add feature…).
    focus_feature: Option<u32>,
    /// Scroll the picture to this residue on the next frame.
    scroll_to: Option<usize>,
    /// This peptide's own look (colors and sizes), the TOML patch its `.sfpep` file keeps on a
    /// `%look` line; `None` follows the app's settings.
    pub look: Option<String>,
    /// Commands the tab's buttons asked for (the view-settings menu); the dock takes them each frame.
    pub commands: Vec<crate::command::AppCommand>,
    /// The snapshot of the picture (the camera button): its dialog and capture.
    snap: crate::peptide_snapshot::Snapshot,
    /// What the capture hid while it ran (the selection, and whether Delete was armed), put back after.
    snap_hidden: Option<(Vec<Sel>, bool)>,
}

/// How many steps back undo remembers.
const MAX_UNDO: usize = 500;

impl PeptideDoc {
    fn new(name: String, path: Option<PathBuf>, peptide: Peptide) -> Self {
        let text = peptide.to_text();
        Self {
            name,
            path,
            peptide,
            text,
            error: None,
            dirty: false,
            sel: Vec::new(),
            anchor: None,
            armed: false,
            menu: None,
            text_menu: None,
            pick_d: false,
            wrap: None,
            undo: Vec::new(),
            redo: Vec::new(),
            typing: false,
            view_notes: false,
            focus_feature: None,
            scroll_to: None,
            look: None,
            commands: Vec::new(),
            snap: Default::default(),
            snap_hidden: None,
        }
    }

    /// The file's text did not read (`bad` says why): show it as written, with the error, so it can
    /// be corrected in the notation box. Saving meanwhile writes that text back unchanged.
    fn keep_unreadable(&mut self, text: &str, bad: Option<String>) {
        if let Some(e) = bad {
            self.text = text.trim().to_string();
            self.error = Some(e);
        }
    }

    /// Remember `before` as a step undo can go back to (a new change forgets what was undone).
    fn remember(&mut self, before: Peptide) {
        self.undo.push(before);
        if self.undo.len() > MAX_UNDO {
            self.undo.remove(0);
        }
        self.redo.clear();
    }

    pub fn can_undo(&self) -> bool {
        !self.undo.is_empty()
    }

    pub fn can_redo(&self) -> bool {
        !self.redo.is_empty()
    }

    /// Step back one change; false when there is none.
    pub fn undo(&mut self) -> bool {
        let Some(before) = self.undo.pop() else { return false };
        self.redo.push(std::mem::replace(&mut self.peptide, before));
        self.resync();
        true
    }

    /// Put back the change undo took off; false when there is none.
    pub fn redo(&mut self) -> bool {
        let Some(after) = self.redo.pop() else { return false };
        self.undo.push(std::mem::replace(&mut self.peptide, after));
        self.resync();
        true
    }

    /// The peptide was set by undo or redo: the text and the rest follow it.
    fn resync(&mut self) {
        self.text = self.peptide.to_text();
        self.error = None;
        self.dirty = true;
        self.typing = false;
        self.menu = None;
        self.armed = false;
        self.prune_selection();
    }

    /// Read `text` as the peptide; on a mistake keep the old reading and say why.
    pub fn set_text(&mut self, text: &str, lib: &Library) {
        // The ends are always there: clearing the text leaves just them.
        if text.trim().is_empty() {
            self.text = Peptide::default().to_text();
            if self.peptide != Peptide::default() {
                self.remember_typing();
                self.peptide = Peptide::default();
                self.dirty = true;
            }
            self.error = None;
            return;
        }
        self.text = text.to_string();
        match Peptide::parse(text, lib) {
            Ok(mut p) => {
                // Edited text carries no features: the residues that are still there keep theirs.
                p.carry_features_from(&self.peptide);
                if p != self.peptide {
                    self.remember_typing();
                    self.peptide = p;
                    self.dirty = true;
                }
                self.error = None;
            }
            Err(e) => self.error = Some(e),
        }
    }

    /// A change from typing: the first of a run of keystrokes is the undo step.
    fn remember_typing(&mut self) {
        if !self.typing {
            self.remember(self.peptide.clone());
            self.typing = true;
        }
    }

    /// Whether the notation box's insert menu is open.
    #[cfg(test)]
    pub fn has_text_menu(&self) -> bool {
        self.text_menu.is_some()
    }

    /// A peptide made from something else has no file yet: it counts as changed.
    pub fn mark_unsaved(&mut self) {
        self.dirty = true;
    }

    /// The picture changed the peptide: rewrite the text.
    fn edited(&mut self) {
        self.text = self.peptide.to_text();
        self.error = None;
        self.dirty = true;
        self.prune_selection();
    }

    /// The selected residues (0-based), in chain order.
    fn sel_residues(&self) -> Vec<usize> {
        self.sel.iter().filter_map(|s| if let Sel::Res(i) = s { Some(*i) } else { None }).collect()
    }

    /// Every residue of the chain is selected (Select All).
    fn all_selected(&self) -> bool {
        let n = self.peptide.residues.len();
        n > 0 && (0..n).all(|i| self.sel.contains(&Sel::Res(i)))
    }

    /// Whether `s` still names something that is in the chain.
    fn exists(&self, s: Sel) -> bool {
        let r = &self.peptide.residues;
        match s {
            Sel::Res(i) => i < r.len(),
            Sel::Mod(i, j) => r.get(i).is_some_and(|x| j < x.mods.len()),
            Sel::Piece(i, k) => r.get(i).is_some_and(|x| k < x.branch.len()),
        }
    }

    /// Drop what the selection names that is no longer there.
    fn prune_selection(&mut self) {
        let keep: Vec<Sel> = self.sel.iter().copied().filter(|s| self.exists(*s)).collect();
        self.sel = keep;
        if self.anchor.is_some_and(|a| !self.exists(a)) {
            self.anchor = None;
        }
    }

    /// Select only `s`.
    fn select_only(&mut self, s: Sel) {
        self.sel = vec![s];
        self.anchor = Some(s);
        self.armed = false;
    }

    /// Clear the selection.
    fn select_none(&mut self) {
        self.sel.clear();
        self.anchor = None;
        self.armed = false;
    }

    /// A click on `s`: alone it selects only `s`; with Ctrl (or Cmd) it adds or takes away `s`;
    /// with Shift it selects every residue, modification and branch piece from the one clicked last
    /// to `s`, in the order they come in the chain.
    fn click_select(&mut self, s: Sel, shift: bool, command: bool) {
        self.armed = false;
        if shift {
            let items = chain_items(&self.peptide);
            let from = self.anchor.filter(|a| self.exists(*a)).or(self.sel.first().copied()).unwrap_or(s);
            if let (Some(a), Some(b)) = (items.iter().position(|x| *x == from), items.iter().position(|x| *x == s)) {
                self.sel = items[a.min(b)..=a.max(b)].to_vec();
                return;
            }
        }
        if command {
            match self.sel.iter().position(|x| *x == s) {
                Some(k) => {
                    self.sel.remove(k);
                }
                None => {
                    self.sel.push(s);
                    self.sel.sort();
                }
            }
            self.anchor = Some(s);
            return;
        }
        self.select_only(s);
    }
}

/// Every open peptide and the library its names come from.
pub struct Peptides {
    docs: BTreeMap<u64, PeptideDoc>,
    next: u64,
    pub lib: Library,
    /// Rows of the library CSVs that did not read.
    pub lib_warnings: Vec<String>,
}

impl Default for Peptides {
    fn default() -> Self {
        let (lib, lib_warnings) = seqforge_session::peptide_tables::load(&seqforge_session::tables::data_dir());
        Self { docs: BTreeMap::new(), next: 1, lib, lib_warnings }
    }
}

impl Peptides {
    /// Open a new tab's worth of peptide.
    pub fn add(&mut self, name: String, path: Option<PathBuf>, peptide: Peptide) -> u64 {
        let id = self.next;
        self.next += 1;
        self.docs.insert(id, PeptideDoc::new(name, path, peptide));
        id
    }

    /// A new, empty peptide: `name` when one is given, else `peptide1`, `peptide2` ….
    pub fn new_untitled(&mut self, name: Option<String>) -> u64 {
        let n = self.docs.values().filter(|d| d.name.starts_with("peptide")).count() + 1;
        let name = name.map(|n| n.trim().to_string()).filter(|n| !n.is_empty()).unwrap_or_else(|| format!("peptide{n}"));
        let id = self.add(name, None, Peptide::default());
        // A new peptide has no file yet: it starts unsaved, so Save (and the close prompt) apply to it.
        if let Some(d) = self.docs.get_mut(&id) {
            d.mark_unsaved();
        }
        id
    }

    /// Read a `.sfpep` file into a new tab (or find the tab it is already in).
    pub fn open(&mut self, path: &Path) -> Result<u64, String> {
        if let Some(id) = self.find_path(path) {
            return Ok(id);
        }
        let records = self.records(path)?;
        let [rec] = records.as_slice() else {
            return Err(format!("{}: holds {} peptides, not one", path.display(), records.len()));
        };
        let (peptide, bad) = self.read_record(rec);
        let name = path.file_stem().and_then(|s| s.to_str()).unwrap_or("peptide").to_string();
        let id = self.add(name, Some(path.to_path_buf()), peptide);
        if let Some(d) = self.docs.get_mut(&id) {
            d.look = rec.look.clone();
            d.keep_unreadable(&rec.text, bad);
        }
        Ok(id)
    }

    /// A file's record as a peptide. A record that does not read (a residue not in the library, a
    /// typo) still opens: the peptide is empty and the reason comes back, so the tab can show the
    /// text in the notation box with the error for the user to fix.
    fn read_record(&self, rec: &seqforge_bio::PeptideRecord) -> (Peptide, Option<String>) {
        match Peptide::parse(&rec.text, &self.lib) {
            Ok(mut p) => {
                p.set_feature_lines(&rec.features);
                (p, None)
            }
            Err(e) => (Peptide::default(), Some(e)),
        }
    }

    /// The peptides a `.sfpep` file holds: `(name, text)` each (a file of one has no name).
    pub fn records(&self, path: &Path) -> Result<Vec<seqforge_bio::PeptideRecord>, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let records = seqforge_bio::split_peptide_records(&text);
        if records.is_empty() {
            return Err(format!("{}: no peptide in the file", path.display()));
        }
        Ok(records)
    }

    /// A tab for a peptide read from `text` that has no file yet.
    /// Text that does not read still gets its tab, with the error to correct (returned too).
    pub fn add_unsaved(&mut self, name: &str, text: &str, features: &[(usize, usize, String)]) -> (u64, Option<String>) {
        let rec = seqforge_bio::PeptideRecord { name: None, text: text.to_string(), features: features.to_vec(), look: None };
        let (peptide, bad) = self.read_record(&rec);
        let why = bad.clone().map(|e| format!("{name}: {e}"));
        let id = self.add(name.to_string(), None, peptide);
        if let Some(d) = self.docs.get_mut(&id) {
            d.keep_unreadable(text, bad);
            d.mark_unsaved();
        }
        (id, why)
    }

    /// Write every open peptide to one file, a `>name` record each; returns how many.
    pub fn save_all(&self, path: &Path) -> Result<usize, String> {
        let path = if path.extension().is_none() { path.with_extension(EXTENSION) } else { path.to_path_buf() };
        let records: Vec<seqforge_bio::PeptideRecord> = self
            .docs
            .values()
            .map(|d| seqforge_bio::PeptideRecord { name: Some(d.name.clone()), text: d.peptide.to_text(), features: d.peptide.feature_lines(), look: d.look.clone() })
            .collect();
        std::fs::write(&path, seqforge_bio::join_peptide_records(&records)).map_err(|e| format!("{}: {e}", path.display()))?;
        Ok(records.len())
    }

    pub fn find_path(&self, path: &Path) -> Option<u64> {
        self.docs.iter().find(|(_, d)| d.path.as_deref() == Some(path)).map(|(id, _)| *id)
    }

    /// Write the peptide's text to `path` (a `.sfpep` file) and call it by that file.
    pub fn save(&mut self, id: u64, path: &Path) -> Result<(), String> {
        let doc = self.docs.get_mut(&id).ok_or("no such peptide")?;
        let path = if path.extension().is_none() { path.with_extension(EXTENSION) } else { path.to_path_buf() };
        // Text that does not read yet is written as typed, so nothing is lost.
        let text = if doc.error.is_some() { doc.text.clone() } else { doc.peptide.to_text() };
        let body = format!(
            "{}\n{}{}",
            text,
            seqforge_bio::format_peptide_features(&doc.peptide.feature_lines()),
            seqforge_bio::format_peptide_look(doc.look.as_deref())
        );
        std::fs::write(&path, body).map_err(|e| format!("{}: {e}", path.display()))?;
        doc.name = path.file_stem().and_then(|s| s.to_str()).unwrap_or("peptide").to_string();
        doc.path = Some(path);
        doc.dirty = false;
        Ok(())
    }

    pub fn get_mut(&mut self, id: u64) -> Option<&mut PeptideDoc> {
        self.docs.get_mut(&id)
    }

    pub fn get(&self, id: u64) -> Option<&PeptideDoc> {
        self.docs.get(&id)
    }

    /// Undo / redo the last change of peptide `id`; false when there is nothing to do.
    pub fn undo(&mut self, id: u64) -> bool {
        self.docs.get_mut(&id).is_some_and(PeptideDoc::undo)
    }

    pub fn redo(&mut self, id: u64) -> bool {
        self.docs.get_mut(&id).is_some_and(PeptideDoc::redo)
    }

    pub fn can_undo(&self, id: u64) -> bool {
        self.docs.get(&id).is_some_and(PeptideDoc::can_undo)
    }

    pub fn can_redo(&self, id: u64) -> bool {
        self.docs.get(&id).is_some_and(PeptideDoc::can_redo)
    }

    pub fn contains(&self, id: u64) -> bool {
        self.docs.contains_key(&id)
    }

    // ── Edit-menu operations (Select All, Copy, Cut, Paste, Delete) ──────────────

    /// Whether peptide `id` has any residue (Select All and Copy have something to work on).
    pub fn has_residues(&self, id: u64) -> bool {
        self.docs.get(&id).is_some_and(|d| !d.peptide.residues.is_empty())
    }

    /// Whether something is selected that Cut and Delete can take away (a residue, a modification, a
    /// branch piece, or everything after Select All).
    pub fn has_selection(&self, id: u64) -> bool {
        self.docs.get(&id).is_some_and(|d| delete_target(d).is_some())
    }

    /// Select every residue.
    pub fn select_all(&mut self, id: u64) -> bool {
        let Some(d) = self.docs.get_mut(&id).filter(|d| !d.peptide.residues.is_empty()) else { return false };
        d.sel = (0..d.peptide.residues.len()).map(Sel::Res).collect();
        d.anchor = d.sel.first().copied();
        d.armed = false;
        d.menu = None;
        true
    }

    /// What Copy puts on the clipboard: the text of the selected residues in chain order (their
    /// bonds left off, since a bond needs two ends), or the whole peptide, ends and all, when every
    /// residue is selected or none is.
    pub fn copy_text(&self, id: u64) -> Option<String> {
        let d = self.docs.get(&id).filter(|d| !d.peptide.residues.is_empty())?;
        let picked = d.sel_residues();
        if picked.is_empty() || d.all_selected() {
            return Some(d.peptide.to_text());
        }
        Some(
            picked
                .iter()
                .map(|i| {
                    let mut r = d.peptide.residues[*i].clone();
                    r.rings.clear();
                    r.text()
                })
                .collect(),
        )
    }

    /// Delete what is selected (as the Delete key does, without the Enter to confirm). The change is
    /// one undo step. False when nothing is selected.
    pub fn delete_selection(&mut self, id: u64) -> bool {
        let Self { docs, lib, .. } = self;
        let Some(d) = docs.get_mut(&id) else { return false };
        let Some((action, _)) = delete_target(d) else { return false };
        apply(d, action, lib);
        d.select_none();
        d.menu = None;
        true
    }

    /// Paste peptide text: after the selected residue, at the end when none is selected, or in place
    /// of the whole chain after Select All (or when the chain is empty). The text is read as peptide
    /// notation; its ends are used only when it names ends other than the plain `NH2`/`COOH` and the
    /// chain is being replaced. Pasted bonds get fresh ring numbers. Returns how many residues went in.
    pub fn paste_text(&mut self, id: u64, text: &str) -> Result<usize, String> {
        let Self { docs, lib, .. } = self;
        let d = docs.get_mut(&id).ok_or("no such peptide")?;
        let parsed = Peptide::parse(text, lib).map_err(|e| format!("The clipboard does not read as a peptide: {e}"))?;
        if parsed.residues.is_empty() {
            return Err("The clipboard holds no residues".into());
        }
        let before = d.peptide.clone();
        let count = parsed.residues.len();
        let replace = d.all_selected() || d.peptide.residues.is_empty();
        let mut incoming = parsed.residues;
        // Fresh ring numbers, so a pasted bond cannot join residues that were already bonded.
        let mut used: Vec<u32> = if replace { Vec::new() } else { d.peptide.residues.iter().flat_map(|r| r.rings.iter().copied()).collect() };
        let mut renumbered: Vec<(u32, u32)> = Vec::new();
        for r in &mut incoming {
            for n in &mut r.rings {
                let new = match renumbered.iter().find(|(old, _)| old == n) {
                    Some((_, new)) => *new,
                    None => {
                        let new = (1..).find(|c| !used.contains(c)).unwrap_or(1);
                        used.push(new);
                        renumbered.push((*n, new));
                        new
                    }
                };
                *n = new;
            }
        }
        let first;
        if replace {
            d.peptide.residues = incoming;
            if parsed.n_term != "NH2" || parsed.c_term != "COOH" {
                d.peptide.n_term = parsed.n_term;
                d.peptide.c_term = parsed.c_term;
            }
            first = 0;
        } else {
            let at = d.sel_residues().last().copied().filter(|i| *i < d.peptide.residues.len()).map_or(d.peptide.residues.len(), |i| i + 1);
            for (k, r) in incoming.into_iter().enumerate() {
                d.peptide.residues.insert(at + k, r);
            }
            first = at;
        }
        if d.peptide != before {
            d.remember(before);
            d.typing = false;
            d.armed = false;
        }
        d.edited();
        // The pasted residues are what is selected.
        d.sel = (first..first + count).map(Sel::Res).collect();
        d.anchor = d.sel.first().copied();
        d.scroll_to = Some(first + count - 1);
        Ok(count)
    }

    /// Select residue `n` (1-based) and bring it into view.
    pub fn go_to(&mut self, id: u64, n: usize) -> Result<(), String> {
        let d = self.docs.get_mut(&id).ok_or("no such peptide")?;
        let len = d.peptide.residues.len();
        if n == 0 || n > len {
            return Err(format!("Residue {n} is out of range: the peptide has {len}"));
        }
        d.select_only(Sel::Res(n - 1));
        d.scroll_to = Some(n - 1);
        Ok(())
    }

    /// Read peptide `id` again from its file, dropping its changes and its undo history. Errors
    /// when it has no file or the file no longer reads.
    pub fn reload(&mut self, id: u64) -> Result<PathBuf, String> {
        let path = self.docs.get(&id).and_then(|d| d.path.clone()).ok_or("this peptide has no file to revert to")?;
        let records = self.records(&path)?;
        let [rec] = records.as_slice() else {
            return Err(format!("{}: holds {} peptides, not one", path.display(), records.len()));
        };
        let (peptide, bad) = self.read_record(rec);
        let d = self.docs.get_mut(&id).ok_or("no such peptide")?;
        let (name, path_keep, wrap, view_notes) = (d.name.clone(), d.path.clone(), d.wrap, d.view_notes);
        *d = PeptideDoc::new(name, path_keep, peptide);
        d.look = rec.look.clone();
        d.keep_unreadable(&rec.text, bad);
        d.wrap = wrap;
        d.view_notes = view_notes;
        Ok(path)
    }

    pub fn remove(&mut self, id: u64) {
        self.docs.remove(&id);
    }

    pub fn ids(&self) -> Vec<u64> {
        self.docs.keys().copied().collect()
    }

    /// The tab's title: the name, starred when changed.
    pub fn title(&self, id: u64) -> String {
        self.docs.get(&id).map_or_else(|| "Peptide".into(), |d| format!("{}{}", d.name, if d.dirty { "*" } else { "" }))
    }

    /// Use new tables and read every peptide's text against them again.
    pub fn set_library(&mut self, lib: Library, warnings: Vec<String>) {
        self.lib = lib;
        self.lib_warnings = warnings;
        let lib = &self.lib;
        for d in self.docs.values_mut() {
            let text = d.text.clone();
            match Peptide::parse(&text, lib) {
                Ok(p) => {
                    d.peptide = p;
                    d.error = None;
                }
                Err(e) => d.error = Some(e),
            }
        }
    }

    /// Draw the peptide in tab `id`.
    pub fn show(&mut self, ui: &mut Ui, id: u64, config: &Config) {
        let Self { docs, lib, .. } = self;
        if let Some(doc) = docs.get_mut(&id) {
            show(ui, id, doc, lib, config);
        }
    }

    /// Draw the Properties pane for peptide `id`.
    pub fn show_pane(&mut self, ui: &mut Ui, id: u64, config: &Config) {
        let Self { docs, lib, .. } = self;
        if let Some(doc) = docs.get_mut(&id) {
            show_pane(ui, doc, lib, config);
        }
    }
}

// ── The picture ───────────────────────────────────────────────────────────────

/// What can be pointed at in the picture.
#[derive(Debug, Clone, Copy)]
enum Hit {
    NTerm,
    CTerm,
    Res(usize),
    Piece(usize, usize),
    Mod(usize, usize),
    Plus,
}

struct Placed {
    hit: Hit,
    rect: Rect,
}

struct Arc {
    ring: u32,
    kind: BondKind,
    a: usize,
    b: usize,
    /// How many bonds it arches over, plus one, above its line (unused across lines).
    level: usize,
    /// The line both ends are on; `None` when the bond runs from one line to another.
    line: Option<usize>,
}

struct Scene {
    items: Vec<Placed>,
    arcs: Vec<Arc>,
    size: Vec2,
    /// Per residue: the rect of its circle, and the y of the top of its modification stack.
    res: Vec<(Rect, f32)>,
    /// Per line of the chain: the y of its row.
    rows: Vec<f32>,
    /// The chain as the corners of one line: along a row, down at the edge, back along the next.
    path: Vec<Pos2>,
}

/// One stop along the chain, with the room it needs either side of its center: a residue with a
/// branch or modifications is as wide as the widest piece (and the branch's labels).
struct Entry {
    hit: Hit,
    left: f32,
    right: f32,
    /// Space between this entry and the one before.
    gap: f32,
}

fn text_width(ui: &Ui, text: &str, font: &FontId) -> f32 {
    ui.fonts(|f| f.layout_no_wrap(text.to_string(), font.clone(), Color32::WHITE).size().x)
}

/// Ink that reads on `fill`.
fn ink_on(fill: Color32) -> Color32 {
    let lum = 0.299 * fill.r() as f32 + 0.587 * fill.g() as f32 + 0.114 * fill.b() as f32;
    if lum > 140.0 { Color32::from_rgb(20, 20, 24) } else { Color32::WHITE }
}

/// A residue's circle color by what its side chain is.
fn residue_color(res: &Res, cfg: &Config) -> Color32 {
    let c = &cfg.theme.peptide;
    match &res.code {
        Code::Std(b'X') => c.unknown.0,
        Code::Custom(_) => c.non_natural.0,
        Code::Std(b) => match b {
            b'K' | b'R' => c.positive.0,
            b'D' | b'E' => c.negative.0,
            b'S' | b'T' | b'N' | b'Q' | b'Y' | b'H' => c.polar.0,
            _ => c.hydrophobic.0,
        },
    }
    // One flat color per class, so the same color always carries the same ink (a slightly darker
    // shade for parentless residues used to tip some labels from black to white).
    .pipe_dim(1.0)
}

/// An opaque color: `c` mixed toward `bg` by `k` (1 = all `c`). Unlike `gamma_multiply` it never
/// leaves any transparency, so a line behind a shape cannot show through it.
fn solid(c: Color32, k: f32, bg: Color32) -> Color32 {
    let mix = |a: u8, b: u8| (b as f32 + (a as f32 - b as f32) * k).round().clamp(0.0, 255.0) as u8;
    Color32::from_rgb(mix(c.r(), bg.r()), mix(c.g(), bg.g()), mix(c.b(), bg.b()))
}

/// Opaque and darkened by `k` (1 = unchanged).
trait PipeDim {
    fn pipe_dim(self, k: f32) -> Color32;
}
impl PipeDim for Color32 {
    fn pipe_dim(self, k: f32) -> Color32 {
        solid(self, k, Color32::BLACK)
    }
}

/// A residue can take a branch when its side chain has something to attach to.
pub fn can_branch(res: &Res, lib: &Library) -> bool {
    matches!(res.parent(lib), Some(b'K' | b'C' | b'D' | b'E' | b'S' | b'T' | b'Y' | b'H'))
}

/// The letter of each residue's branch, in chain order: the first branch is A, the next B …
/// (a residue with no branch has none). Branch pieces are labeled by their place along it and
/// the letter: 1A, 2A, 3A, then 1B ….
fn branch_letters(pep: &Peptide) -> Vec<Option<String>> {
    let mut n = 0usize;
    pep.residues
        .iter()
        .map(|r| {
            if r.branch.is_empty() {
                return None;
            }
            let (mut k, mut s) = (n, String::new());
            loop {
                s.insert(0, (b'A' + (k % 26) as u8) as char);
                if k < 26 {
                    break;
                }
                k = k / 26 - 1;
            }
            n += 1;
            Some(s)
        })
        .collect()
}

/// Lay the peptide out. With `wrap` = the width of the pane, the chain snakes: along a line to the
/// right, straight down at the edge, back along the next line to the left, down again, and so on;
/// each line is as tall as its own modifications, bonds and branches need. Without it the chain is
/// one line as long as it needs to be.
fn scene(ui: &Ui, pep: &Peptide, lib: &Library, f: f32, wrap: Option<f32>) -> Scene {
    let font = FontId::proportional(f);
    let small = FontId::proportional(f * 0.78);
    let (h, gap, pad, margin) = (f * 2.4, f * 1.1, f * 0.9, 14.0);
    let piece_h = f * 1.55;
    let piece_gap = f * 0.95;
    let mod_h = f * 1.25;
    // The room a branch piece's label (1A, 12B ...) takes to its right.
    let tag_w = f * 1.7;
    let wide = |t: &str, font: &FontId| (text_width(ui, t, font) + pad * 2.0).max(h * 0.8);

    // What the chain is made of, in order, and how much room each stop needs.
    let mut entries = vec![{
        let w = wide(&pep.n_term, &font);
        Entry { hit: Hit::NTerm, left: w / 2.0, right: w / 2.0, gap: 0.0 }
    }];
    for (i, r) in pep.residues.iter().enumerate() {
        let w = wide(&r.label(), &font).max(h);
        let (mut left, mut right) = (w / 2.0, w / 2.0);
        for m in &r.mods {
            let half = (text_width(ui, m, &small) + pad) / 2.0;
            left = left.max(half);
            right = right.max(half);
        }
        for c in &r.branch {
            let half = (text_width(ui, c, &small) + pad).max(h * 0.8) / 2.0;
            left = left.max(half);
            right = right.max(half + tag_w);
        }
        entries.push(Entry { hit: Hit::Res(i), left, right, gap });
    }
    let w = wide(&pep.c_term, &font);
    entries.push(Entry { hit: Hit::CTerm, left: w / 2.0, right: w / 2.0, gap });
    entries.push(Entry { hit: Hit::Plus, left: h * 0.3, right: h * 0.3, gap: gap * 0.6 });

    // Cut into lines. A snaking line keeps a margin's width at each edge for the chain to turn in.
    let turn = f * 0.9;
    let (lo, hi) = (margin + turn, wrap.unwrap_or(f32::INFINITY) - margin - turn);
    let mut lines: Vec<Vec<usize>> = vec![Vec::new()];
    let mut used = 0.0f32;
    for (n, e) in entries.iter().enumerate() {
        let cur = lines.last_mut().expect("a line");
        let need = if cur.is_empty() { e.left + e.right } else { e.gap + e.left + e.right };
        if wrap.is_some() && !cur.is_empty() && used + need > hi - lo {
            lines.push(vec![n]);
            used = e.left + e.right;
        } else {
            cur.push(n);
            used += need;
        }
    }

    // Where along each line the stops stand: even lines run to the right from the left edge, odd
    // ones to the left from the right edge.
    let mut cx = vec![0.0f32; entries.len()];
    let mut line_of = vec![0usize; entries.len()];
    let mut ends = Vec::new();
    for (k, line) in lines.iter().enumerate() {
        let rightward = k % 2 == 0;
        let mut cursor = if wrap.is_none() { margin } else if rightward { lo } else { hi };
        for (n, &idx) in line.iter().enumerate() {
            let e = &entries[idx];
            line_of[idx] = k;
            if rightward {
                if n > 0 {
                    cursor += e.gap;
                }
                cx[idx] = cursor + e.left;
                cursor = cx[idx] + e.right;
            } else {
                if n > 0 {
                    cursor -= e.gap;
                }
                cx[idx] = cursor - e.right;
                cursor = cx[idx] - e.left;
            }
        }
        ends.push(cursor);
    }

    // Bonds: nested above their line, or straight across between two lines.
    let res_line: Vec<usize> = (0..pep.residues.len()).map(|i| line_of[i + 1]).collect();
    let bonds = pep.bonds(lib);
    let mut arcs: Vec<Arc> = bonds
        .iter()
        .map(|b| {
            let (a, c) = (b.a.min(b.b), b.a.max(b.b));
            Arc { ring: b.ring, kind: b.kind, a, b: c, level: 1, line: (res_line[a] == res_line[c]).then(|| res_line[a]) }
        })
        .collect();
    arcs.sort_by_key(|a| a.b - a.a);
    for i in 0..arcs.len() {
        if arcs[i].line.is_none() {
            continue;
        }
        let inner = arcs[..i].iter().filter(|o| o.line.is_some() && o.a >= arcs[i].a && o.b <= arcs[i].b).map(|o| o.level).max().unwrap_or(0);
        arcs[i].level = inner + 1;
    }

    // Heights: each line is as tall as its own stacks need.
    let mut rows = Vec::new();
    let mut tops = Vec::new();
    let mut y = 0.0f32;
    let mut bottom = 0.0f32;
    for k in 0..lines.len() {
        let levels = arcs.iter().filter(|a| a.line == Some(k)).map(|a| a.level).max().unwrap_or(0);
        let rl = &res_line;
        let here = || pep.residues.iter().enumerate().filter(move |(i, _)| rl[*i] == k).map(|(_, r)| r);
        let max_mods = here().map(|r| r.mods.len()).max().unwrap_or(0);
        let max_branch = here().map(|r| r.branch.len()).max().unwrap_or(0);
        let row_top = y + if k == 0 { 10.0 } else { 6.0 } + levels as f32 * f * 1.2 + max_mods as f32 * mod_h;
        tops.push(row_top);
        rows.push(row_top + h / 2.0);
        bottom = row_top + h + piece_gap + max_branch as f32 * (piece_h + piece_gap);
        y = bottom + f * 0.5;
    }

    // The pieces, at their places.
    let mut items = Vec::new();
    let mut res = Vec::new();
    for (idx, e) in entries.iter().enumerate() {
        let row_top = tops[line_of[idx]];
        let size = match e.hit {
            Hit::Plus => Vec2::splat(h * 0.6),
            Hit::NTerm => Vec2::new(wide(&pep.n_term, &font), h),
            Hit::CTerm => Vec2::new(wide(&pep.c_term, &font), h),
            Hit::Res(i) => Vec2::new(wide(&pep.residues[i].label(), &font).max(h), h),
            _ => Vec2::new(h, h),
        };
        let top = row_top + if matches!(e.hit, Hit::Plus) { h * 0.2 } else { 0.0 };
        let rect = Rect::from_min_size(Pos2::new(cx[idx] - size.x / 2.0, top), size);
        items.push(Placed { hit: e.hit, rect });
        if let Hit::Res(i) = e.hit {
            let r = &pep.residues[i];
            let mods_top = row_top - r.mods.len() as f32 * mod_h;
            for (j, m) in r.mods.iter().enumerate() {
                let mw = text_width(ui, m, &small) + pad;
                let my = row_top - (j + 1) as f32 * mod_h;
                items.push(Placed {
                    hit: Hit::Mod(i, j),
                    rect: Rect::from_min_size(Pos2::new(rect.center().x - mw / 2.0, my + 2.0), Vec2::new(mw, mod_h - 4.0)),
                });
            }
            for (k, c) in r.branch.iter().enumerate() {
                let bw = (text_width(ui, c, &small) + pad).max(h * 0.8);
                let by = row_top + h + piece_gap + k as f32 * (piece_h + piece_gap);
                items.push(Placed {
                    hit: Hit::Piece(i, k),
                    rect: Rect::from_min_size(Pos2::new(rect.center().x - bw / 2.0, by), Vec2::new(bw, piece_h)),
                });
            }
            res.push((rect, mods_top));
        }
    }

    // The chain's line: along each row, down at the edge to the next.
    let mut path = Vec::new();
    for (k, &row_y) in rows.iter().enumerate() {
        if k == 0 {
            // It starts at the N-terminus's edge, not out at the margin the later lines turn in.
            path.push(Pos2::new(if wrap.is_some() { lo } else { margin }, row_y));
        }
        if k + 1 == rows.len() {
            path.push(Pos2::new(ends[k], row_y));
        } else {
            let edge = if k % 2 == 0 { hi + turn } else { lo - turn };
            path.push(Pos2::new(edge, row_y));
            path.push(Pos2::new(edge, rows[k + 1]));
        }
    }
    // An empty peptide has a line of hint under the row.
    let hint = if pep.residues.is_empty() { f * 2.6 } else { 0.0 };
    let width = wrap.unwrap_or_else(|| ends[0] + margin);
    Scene { items, arcs, size: Vec2::new(width, bottom + 14.0 + hint), res, rows, path }
}

fn show(ui: &mut Ui, id: u64, doc: &mut PeptideDoc, lib: &Library, config: &Config) {
    let f = config.settings.peptide.font_size.clamp(8.0, 40.0);
    // Text under the picture.
    egui::TopBottomPanel::bottom(Id::new(("peptide_text", id)))
        .resizable(true)
        .default_height(f * 7.0)
        .show_inside(ui, |ui| {
            ui.add_space(4.0);
            ui.horizontal(|ui| {
                ui.strong("Notation");
                ui.weak("(Name) non-natural  \u{b7}  [Mod]  \u{b7}  {linker-lipid-cap} branch  \u{b7}  ^1 bond  \u{b7}  lower case = D  \u{b7}  cyc \u{2026} cyc = ring")
                    .on_hover_text("The same peptide as text. Edit either one; the other follows. This line is what a .sfpep file holds.");
            });
            let mut text = doc.text.clone();
            let resp = egui::ScrollArea::vertical()
                .id_salt(("peptide_text_scroll", id))
                .show(ui, |ui| {
                    let out = egui::TextEdit::multiline(&mut text)
                        .id(notation_id(id))
                        .font(FontId::monospace(f))
                        .desired_width(f32::INFINITY)
                        .desired_rows(3)
                        .hint_text("NH2-A(Aib)K{PEG4-BrAc}C^1C^1-COOH")
                        .show(ui);
                    // Right-click: the menu of what can be written here, at the character clicked.
                    let req = out.response.secondary_clicked().then(|| out.response.interact_pointer_pos()).flatten().map(|p| (p, out.galley.cursor_from_pos(p - out.galley_pos).ccursor.index));
                    (out.response.on_hover_text("The peptide as text; what is typed here redraws the picture. Right-click to insert a residue, modification, branch or bond"), req)
                })
                .inner;
            let (resp, menu_req) = resp;
            if let Some((pos, at)) = menu_req {
                doc.text_menu = Some(TextMenu { pos, page: TPage::Main, at });
            }
            if resp.changed() {
                doc.set_text(&text, lib);
            }
            // Leaving the box writes the peptide out in full, so the two ends are always there.
            if resp.lost_focus() {
                doc.typing = false;
                // (Not while the menu is up: it writes at a position of the text as it is.)
                if doc.error.is_none() && doc.text_menu.is_none() {
                    doc.text = doc.peptide.to_text();
                }
            }
            if let Some(e) = &doc.error {
                ui.colored_label(ui.visuals().error_fg_color, format!("Not read: {e}  (the picture still shows the last good text)"));
            }
        });
    // The picture sits on the same background as a sequence (Settings, Appearance, Sequence panel
    // background); unset, it is the ordinary panel color.
    let mut frame = egui::Frame::central_panel(ui.style());
    if let Some(bg) = config.theme.ui.sequence_bg {
        frame = frame.fill(bg.0);
    }
    let pane_bg = config.theme.ui.sequence_bg.map_or(ui.visuals().panel_fill, |c| c.0);
    // A snapshot being taken draws the picture on the background chosen for it.
    if let Some(bg) = doc.snap.capture_background() {
        frame = frame.fill(bg);
    }
    doc.snap.show(ui.ctx(), &doc.name, pane_bg);
    egui::CentralPanel::default().frame(frame).show_inside(ui, |ui| {
        // The view button, at the top right as on a sequence.
        let wrapped = doc.wrap.unwrap_or(config.settings.peptide.wrap);
        ui.horizontal(|ui| {
            // This peptide's own view settings, at the top left as on a sequence.
            crate::quick_bar::look_button(ui, doc.look.is_some(), crate::settings_dialog::LookTarget::Peptide(id), &mut doc.commands);
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let resp = ui
                    .add(
                        egui::Button::new(egui::RichText::new(egui_phosphor::regular::ARROWS_OUT_LINE_HORIZONTAL).size(16.0))
                            .min_size(Vec2::splat(26.0))
                            .selected(wrapped),
                    )
                    .on_hover_text(if wrapped {
                        "The peptide wraps to the width of the pane. Click to run it out to the right instead."
                    } else {
                        "The peptide runs out to the right. Click to wrap it to the width of the pane."
                    });
                if resp.clicked() {
                    doc.wrap = Some(!wrapped);
                }
                let cam = ui
                    .add(egui::Button::new(egui::RichText::new(egui_phosphor::regular::CAMERA).size(16.0)).min_size(Vec2::splat(26.0)))
                    .on_hover_text("Take a snapshot of the picture: save it as an image (PNG or JPEG) or copy it to the clipboard, on a background you choose or transparent");
                if cam.clicked() {
                    doc.snap.open();
                }
            });
        });
        picture(ui, id, doc, lib, config, f);
    });
}

fn picture(ui: &mut Ui, id: u64, doc: &mut PeptideDoc, lib: &Library, config: &Config, f: f32) {
    let colors = &config.theme.peptide;
    // What the opaque backings behind the ends and the plus must match.
    let mut bg = config.theme.ui.sequence_bg.map_or(ui.visuals().panel_fill, |c| c.0);
    // A snapshot hides the selection while it is taken, and draws on its own background.
    doc.snap.receive(ui.ctx(), id);
    if doc.snap.running() {
        if doc.snap_hidden.is_none() {
            doc.snap_hidden = Some((std::mem::take(&mut doc.sel), doc.armed));
            doc.armed = false;
            doc.menu = None;
        }
        if let Some(c) = doc.snap.capture_background() {
            bg = c;
        }
    } else if let Some((sel, armed)) = doc.snap_hidden.take() {
        doc.sel = sel;
        doc.armed = armed;
    }
    // Wrapped, the picture is as wide as the pane (less its scroll bar) and scrolls down.
    let wrap = doc.wrap.unwrap_or(config.settings.peptide.wrap);
    let wrap_w = wrap.then(|| (ui.available_width() - 14.0).max(f * 12.0));
    let sc = scene(ui, &doc.peptide, lib, f, wrap_w);
    let font = FontId::proportional(f);
    let small = FontId::proportional(f * 0.78);
    let number_font = FontId::proportional(f * 0.65);
    let letters = branch_letters(&doc.peptide);
    let weak = ui.visuals().weak_text_color();
    let line = Stroke::new(1.6, weak);
    let mut open: Option<Menu> = None;

    let mut scroll = if wrap { egui::ScrollArea::vertical() } else { egui::ScrollArea::horizontal() };
    if let Some(off) = doc.snap.scroll_offset(ui.available_size(), wrap) {
        scroll = scroll.scroll_offset(off);
    }
    scroll.id_salt(("peptide_scroll", id, wrap)).auto_shrink([false, false]).show(ui, |ui| {
        // Fill the pane and put the drawing halfway down it.
        let want = Vec2::new(if wrap { ui.available_width() } else { sc.size.x.max(ui.available_width()) }, sc.size.y.max(ui.available_height()));
        let (area, background) = ui.allocate_exact_size(want, Sense::click());
        let org = Pos2::new(area.min.x, area.min.y + (want.y - sc.size.y) / 2.0);
        let o = org.to_vec2();
        let painter = ui.painter_at(area);
        let at = |r: Rect| r.translate(o);
        // A snapshot: ask for this frame's screenshot, of the picture's own rectangle.
        if doc.snap.running() {
            let picture = Rect::from_min_size(Pos2::new(0.0, (want.y - sc.size.y) / 2.0), sc.size);
            doc.snap.capture(ui.ctx(), id, area.min, ui.clip_rect(), picture, wrap);
        }

        // The chain: a line through the row, behind the circles.
        painter.add(Shape::line(sc.path.iter().map(|p| *p + o).collect(), line));
        // Branches hang from their residue.
        for (i, r) in doc.peptide.residues.iter().enumerate() {
            let rc = at(sc.res[i].0);
            let mut from = Pos2::new(rc.center().x, rc.bottom());
            for k in 0..r.branch.len() {
                if let Some(p) = sc.items.iter().find(|p| matches!(p.hit, Hit::Piece(a, b) if a == i && b == k)) {
                    let pr = at(p.rect);
                    painter.line_segment([from, Pos2::new(pr.center().x, pr.top())], Stroke::new(1.6, colors.branch.0));
                    from = Pos2::new(pr.center().x, pr.bottom());
                }
            }
        }
        // Modifications hang a short stalk onto their residue.
        for p in &sc.items {
            if let Hit::Mod(i, _) = p.hit {
                let (rc, _) = sc.res[i];
                painter.line_segment(
                    [Pos2::new(at(p.rect).center().x, at(p.rect).bottom()), Pos2::new(at(rc).center().x, at(rc).top())],
                    Stroke::new(1.0, solid(colors.modification.0, 0.6, bg)),
                );
            }
        }
        // Bonds arch over the chain; one between two lines runs straight across, behind the rest.
        let step = f * 1.2;
        for a in &sc.arcs {
            let (ra, rb) = (at(sc.res[a.a].0), at(sc.res[a.b].0));
            let hit = if let Some(k) = a.line {
                let y = org.y + sc.rows[k] - f * 1.2 - a.level as f32 * step + step * 0.4;
                let (ya, yb) = (at(Rect::from_min_size(Pos2::new(0.0, sc.res[a.a].1), Vec2::ZERO)).min.y, at(Rect::from_min_size(Pos2::new(0.0, sc.res[a.b].1), Vec2::ZERO)).min.y);
                let pts = vec![Pos2::new(ra.center().x, ya), Pos2::new(ra.center().x, y), Pos2::new(rb.center().x, y), Pos2::new(rb.center().x, yb)];
                painter.add(Shape::line(pts, Stroke::new(2.0, colors.bond.0)));
                Rect::from_two_pos(Pos2::new(ra.center().x, y - 5.0), Pos2::new(rb.center().x, y + 5.0))
            } else {
                painter.line_segment([ra.center(), rb.center()], Stroke::new(2.0, colors.bond.0));
                let mid = ra.center().lerp(rb.center(), 0.5);
                painter.circle_filled(mid, 4.0, colors.bond.0);
                Rect::from_center_size(mid, Vec2::splat(14.0))
            };
            let tip = format!(
                "{} between residue {} and residue {}  (ring {})\nClick to remove it",
                a.kind.word(),
                a.a + 1,
                a.b + 1,
                a.ring
            );
            let r = ui.interact(hit, Id::new(("pep_bond", id, a.ring)), Sense::click()).on_hover_text(tip).on_hover_cursor(egui::CursorIcon::PointingHand);
            if r.clicked() || r.secondary_clicked() {
                let pos = r.interact_pointer_pos().unwrap_or(hit.center());
                open = Some(Menu { target: Target::Bond(a.ring), page: Page::Main, pos });
            }
        }

        for (n, p) in sc.items.iter().enumerate() {
            let rect = at(p.rect);
            let sid = Id::new(("pep_item", id, n));
            match p.hit {
                Hit::NTerm | Hit::CTerm => {
                    let (name, kind) = match p.hit {
                        Hit::NTerm => (&doc.peptide.n_term, GroupKind::NTerm),
                        _ => (&doc.peptide.c_term, GroupKind::CTerm),
                    };
                    // An opaque backing first, so the chain's line runs under the box, not through it.
                    let term_fill = solid(colors.terminus.0, 0.55, bg);
                    painter.rect_filled(rect, 6.0, term_fill);
                    painter.rect_stroke(rect, 6.0, Stroke::new(1.2, solid(colors.terminus.0, 1.0, bg)), StrokeKind::Inside);
                    painter.text(rect.center(), Align2::CENTER_CENTER, name, font.clone(), ink_on(term_fill));
                    let note = lib.group(name, |k| k == kind).map(|g| format!("{}  ({:+.4} Da)", g.note, g.mono)).unwrap_or_else(|| if name == "cyc" { "ends joined head to tail".into() } else { String::new() });
                    let end = if matches!(p.hit, Hit::NTerm) { "N-terminus" } else { "C-terminus" };
                    let r = ui.interact(rect, sid, Sense::click()).on_hover_text(format!("{end}: {name}\n{note}\nClick to change")).on_hover_cursor(egui::CursorIcon::PointingHand);
                    if r.clicked() || r.secondary_clicked() {
                        let target = if matches!(p.hit, Hit::NTerm) { Target::NTerm } else { Target::CTerm };
                        open = Some(Menu { target, page: Page::Main, pos: r.interact_pointer_pos().unwrap_or(rect.left_bottom()) });
                    }
                }
                Hit::Res(i) => {
                    let r = &doc.peptide.residues[i];
                    let fill = residue_color(r, config);
                    painter.rect_filled(rect, rect.height() / 2.0, fill);
                    let selected = doc.sel.contains(&Sel::Res(i)) || doc.menu.is_some_and(|m| m.target == Target::Res(i));
                    let ring = if selected && doc.armed { ui.visuals().error_fg_color } else { ui.visuals().selection.stroke.color };
                    painter.rect_stroke(rect, rect.height() / 2.0, Stroke::new(if selected { 2.5 } else { 1.0 }, if selected { ring } else { solid(fill, 0.6, bg) }), StrokeKind::Outside);
                    painter.text(rect.center(), Align2::CENTER_CENTER, r.label(), font.clone(), ink_on(fill));
                    // Its number, under the circle beside the branch's stalk.
                    painter.text(Pos2::new(rect.center().x + 3.0, rect.bottom() + 1.0), Align2::LEFT_TOP, (i + 1).to_string(), number_font.clone(), weak);
                    // A residue that is part of a feature carries a dot at its corner.
                    let feature_texts: Vec<String> = r.feats.iter().filter_map(|f| doc.peptide.features.get(f)).map(|t| t.trim().to_string()).filter(|t| !t.is_empty()).collect();
                    if !r.feats.is_empty() {
                        let dot = Pos2::new(rect.right() - 2.0, rect.top() + 2.0);
                        painter.circle_filled(dot, 4.5, ui.visuals().warn_fg_color);
                        painter.circle_stroke(dot, 4.5, Stroke::new(1.0, bg));
                    }
                    let tip = format!(
                        "{}  \u{b7}  residue {}{}{}{}\nClick to select it; right-click or double-click for the menu",
                        seqforge_bio::residue_title(r),
                        i + 1,
                        if r.mods.is_empty() { String::new() } else { format!("\nmodified: {}", r.mods.join(", ")) },
                        if r.branch.is_empty() { String::new() } else { format!("\nbranch: {}", r.branch.join(" \u{2013} ")) },
                        if feature_texts.is_empty() { String::new() } else { format!("\nfeature: {}", feature_texts.join("; ")) },
                    );
                    let resp = ui.interact(rect, sid, Sense::click()).on_hover_text(tip).on_hover_cursor(egui::CursorIcon::PointingHand);
                    // A click only selects (and highlights) the residue; the menu is a right-click or
                    // a double-click away.
                    // Shift-click selects everything from the part clicked last to this one, in chain order;
                    // Ctrl-click adds or removes it.
                    if resp.clicked() {
                        let m = ui.input(|i| i.modifiers);
                        doc.click_select(Sel::Res(i), m.shift, m.command);
                    } else if (resp.secondary_clicked() || resp.double_clicked()) && !doc.sel.contains(&Sel::Res(i)) {
                        doc.select_only(Sel::Res(i));
                    }
                    if resp.secondary_clicked() || resp.double_clicked() {
                        open = Some(Menu { target: Target::Res(i), page: Page::Main, pos: resp.interact_pointer_pos().unwrap_or(rect.left_bottom()) });
                    }
                }
                Hit::Mod(i, j) => {
                    let name = doc.peptide.residues[i].mods[j].clone();
                    painter.rect_filled(rect, 4.0, solid(colors.modification.0, 0.85, bg));
                    painter.text(rect.center(), Align2::CENTER_CENTER, &name, small.clone(), ink_on(colors.modification.0));
                    let note = lib.group(&name, |k| k == GroupKind::Mod).map(|g| format!("{}  ({:+.4} Da)", g.note, g.mono)).unwrap_or_default();
                    if doc.sel.contains(&Sel::Mod(i, j)) {
                        let c = if doc.armed { ui.visuals().error_fg_color } else { ui.visuals().selection.stroke.color };
                        painter.rect_stroke(rect, 4.0, Stroke::new(2.5, c), StrokeKind::Outside);
                    }
                    let resp = ui.interact(rect, sid, Sense::click()).on_hover_text(format!("Modification {name} of residue {}\n{note}\nClick to select it (Delete, then Enter, removes it); right-click or double-click for the residue's menu", i + 1)).on_hover_cursor(egui::CursorIcon::PointingHand);
                    // As on a residue: a click selects, the menu is a right-click or double-click away.
                    if resp.clicked() {
                        let m = ui.input(|i| i.modifiers);
                        doc.click_select(Sel::Mod(i, j), m.shift, m.command);
                    } else if (resp.secondary_clicked() || resp.double_clicked()) && !doc.sel.contains(&Sel::Mod(i, j)) {
                        doc.select_only(Sel::Mod(i, j));
                    }
                    if resp.secondary_clicked() || resp.double_clicked() {
                        open = Some(Menu { target: Target::Res(i), page: Page::Mods, pos: resp.interact_pointer_pos().unwrap_or(rect.left_bottom()) });
                    }
                }
                Hit::Piece(i, k) => {
                    let name = doc.peptide.residues[i].branch[k].clone();
                    painter.rect_filled(rect, 6.0, solid(colors.branch.0, 0.85, bg));
                    painter.text(rect.center(), Align2::CENTER_CENTER, &name, small.clone(), ink_on(colors.branch.0));
                    // Its label: the branch's letter and its place along the branch (1A, 2A, 1B …).
                    let tag = format!("{}{}", k + 1, letters[i].as_deref().unwrap_or(""));
                    painter.text(Pos2::new(rect.right() + 4.0, rect.center().y), Align2::LEFT_CENTER, &tag, number_font.clone(), weak);
                    let note = lib.group(&name, GroupKind::in_branch).map(|g| format!("{}  ({:+.4} Da)", g.note, g.mono)).unwrap_or_default();
                    if doc.sel.contains(&Sel::Piece(i, k)) {
                        let c = if doc.armed { ui.visuals().error_fg_color } else { ui.visuals().selection.stroke.color };
                        painter.rect_stroke(rect, 6.0, Stroke::new(2.5, c), StrokeKind::Outside);
                    }
                    let resp = ui.interact(rect, sid, Sense::click()).on_hover_text(format!("{name}, piece {} of the branch on residue {}\n{note}\nClick to select it (Delete, then Enter, removes it); right-click or double-click to change", k + 1, i + 1)).on_hover_cursor(egui::CursorIcon::PointingHand);
                    if resp.clicked() {
                        let m = ui.input(|i| i.modifiers);
                        doc.click_select(Sel::Piece(i, k), m.shift, m.command);
                    } else if (resp.secondary_clicked() || resp.double_clicked()) && !doc.sel.contains(&Sel::Piece(i, k)) {
                        doc.select_only(Sel::Piece(i, k));
                    }
                    if resp.secondary_clicked() || resp.double_clicked() {
                        open = Some(Menu { target: Target::Piece(i, k), page: Page::Main, pos: resp.interact_pointer_pos().unwrap_or(rect.left_bottom()) });
                    }
                }
                Hit::Plus => {
                    let c = rect.center();
                    painter.circle_filled(c, rect.width() / 2.0, bg);
                    painter.circle_stroke(c, rect.width() / 2.0, Stroke::new(1.4, weak));
                    painter.line_segment([c - Vec2::new(rect.width() * 0.25, 0.0), c + Vec2::new(rect.width() * 0.25, 0.0)], Stroke::new(1.6, weak));
                    painter.line_segment([c - Vec2::new(0.0, rect.width() * 0.25), c + Vec2::new(0.0, rect.width() * 0.25)], Stroke::new(1.6, weak));
                    let resp = ui.interact(rect, sid, Sense::click()).on_hover_text("Add a residue at the C-terminal end").on_hover_cursor(egui::CursorIcon::PointingHand);
                    if resp.clicked() {
                        open = Some(Menu { target: Target::Append, page: Page::Residues(Pick::Append), pos: resp.interact_pointer_pos().unwrap_or(rect.left_bottom()) });
                    }
                }
            }
        }
        // Right-click on the empty picture: the snapshot, as the camera button.
        background.context_menu(|ui| {
            if ui.button("Take Snapshot\u{2026}").on_hover_text("Save the picture as an image (PNG or JPEG) on a background you choose, or transparent").clicked() {
                doc.snap.open();
                ui.close_menu();
            }
        });
        // A click on the background, off every piece, clears the highlight.
        if background.clicked() {
            doc.select_none();
        }
        // A residue picked in the notes list comes into view.
        if let Some(i) = doc.scroll_to.take() {
            if let Some((rc, _)) = sc.res.get(i) {
                ui.scroll_to_rect(at(*rc).expand(24.0), Some(egui::Align::Center));
            }
        }
        if doc.peptide.residues.is_empty() {
            painter.text(
                Pos2::new(org.x + 14.0, org.y + sc.rows[0] + f * 1.8),
                Align2::LEFT_TOP,
                "Empty: press + to add a residue, or type the peptide below",
                small.clone(),
                weak,
            );
        }
    });

    delete_keys(ui, doc, lib);

    // A click on what the menu is already about closes it; on anything else it opens there.
    match (open, doc.menu) {
        (Some(m), Some(cur)) if cur.target == m.target && cur.page == Page::Main && m.page == Page::Main => doc.menu = None,
        (Some(m), _) => doc.menu = Some(m),
        _ => {}
    }
    menu_window(ui, id, doc, lib);
    text_menu_window(ui, id, doc, lib);
}

/// What Delete would remove: everything selected, residues, modifications and branch pieces.
fn delete_target(doc: &PeptideDoc) -> Option<(Action, String)> {
    let sel: Vec<Sel> = doc.sel.iter().copied().filter(|s| doc.exists(*s)).collect();
    if sel.is_empty() {
        return None;
    }
    if doc.all_selected() {
        return Some((Action::Clear, "every residue".into()));
    }
    let r = &doc.peptide.residues;
    if let [one] = sel.as_slice() {
        return Some(match *one {
            Sel::Res(i) => (Action::Delete(i), format!("residue {}", i + 1)),
            Sel::Mod(i, j) => {
                let name = r[i].mods[j].clone();
                (Action::ToggleMod(i, name.clone()), format!("modification {name} of residue {}", i + 1))
            }
            Sel::Piece(i, k) => {
                let name = r[i].branch[k].clone();
                (Action::RemovePiece(i, k), format!("branch piece {name} of residue {}", i + 1))
            }
        });
    }
    let count = |f: fn(&Sel) -> bool| sel.iter().filter(|s| f(s)).count();
    let (res, mods, pieces) = (count(|s| matches!(s, Sel::Res(_))), count(|s| matches!(s, Sel::Mod(..))), count(|s| matches!(s, Sel::Piece(..))));
    let mut parts = Vec::new();
    if res > 0 {
        parts.push(format!("{res} residue{}", if res == 1 { "" } else { "s" }));
    }
    if mods > 0 {
        parts.push(format!("{mods} modification{}", if mods == 1 { "" } else { "s" }));
    }
    if pieces > 0 {
        parts.push(format!("{pieces} branch piece{}", if pieces == 1 { "" } else { "s" }));
    }
    Some((Action::DeleteSel(sel), parts.join(", ")))
}

/// Delete (or Backspace) arms the removal of what is selected, which turns red; Enter then
/// deletes it and Escape backs out: the same two steps as deleting from a sequence. Only while
/// the pointer is over the picture and no text box has the keyboard.
fn delete_keys(ui: &mut Ui, doc: &mut PeptideDoc, lib: &Library) {
    let Some((action, what)) = delete_target(doc) else {
        doc.armed = false;
        return;
    };
    if !ui.ctx().wants_keyboard_input() && ui.rect_contains_pointer(ui.max_rect()) {
        let (del, enter, esc) = ui.input_mut(|i| {
            (
                i.consume_key(Modifiers::NONE, Key::Delete) || i.consume_key(Modifiers::NONE, Key::Backspace),
                doc.armed && i.consume_key(Modifiers::NONE, Key::Enter),
                doc.armed && i.consume_key(Modifiers::NONE, Key::Escape),
            )
        });
        if enter {
            apply(doc, action, lib);
            doc.select_none();
            doc.menu = None;
            return;
        } else if esc {
            doc.armed = false;
        } else if del {
            doc.armed = true;
        }
    }
    if doc.armed {
        let msg = format!("Delete {what}?  Enter to confirm, Esc to cancel");
        ui.painter().text(ui.max_rect().left_top() + Vec2::new(8.0, 8.0), Align2::LEFT_TOP, msg, FontId::proportional(14.0), ui.visuals().error_fg_color);
    }
}

// ── The notation box's menu ───────────────────────────────────────────────────

/// A page of the menu on the notation box.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum TPage {
    Main,
    Residue,
    Mod,
    Branch,
    NTerm,
    CTerm,
}

/// The menu opened by right-clicking the notation box: where it is, its page, and the character
/// the click landed on (what it inserts goes there).
#[derive(Debug, Clone, Copy)]
struct TextMenu {
    pos: Pos2,
    page: TPage,
    at: usize,
}

/// What a choice in the notation menu does.
enum Snip {
    /// Put this text at the character index.
    Insert(usize, String),
    /// Set an end of the peptide (the text is written out again with it).
    NTerm(String),
    CTerm(String),
}

/// The id of the notation text box of peptide `id`.
fn notation_id(id: u64) -> Id {
    Id::new(("peptide_notation", id))
}

/// Where and what to insert for a branch piece `name` at character `at` of `text`: inside a
/// `{…}` it goes on the end of that branch (`-name`), elsewhere it is a branch of its own.
fn branch_snippet(text: &str, at: usize, name: &str) -> (usize, String) {
    let chars: Vec<char> = text.chars().collect();
    let at = at.min(chars.len());
    let open = chars[..at].iter().rposition(|c| *c == '{');
    let close = chars[..at].iter().rposition(|c| *c == '}');
    if open.is_some_and(|o| close.is_none_or(|c| o > c)) {
        if let Some(end) = chars[at..].iter().position(|c| *c == '}') {
            return (at + end, format!("-{name}"));
        }
    }
    (at, format!("{{{name}}}"))
}

/// The lowest bond number that no residue of `text` uses yet (`^1`, `^2` …).
fn next_bond_number(text: &str) -> u32 {
    let mut used = Vec::new();
    let mut it = text.chars().peekable();
    while let Some(c) = it.next() {
        if c == '^' {
            let mut n = String::new();
            while let Some(d) = it.next_if(|d| d.is_ascii_digit()) {
                n.push(d);
            }
            if let Ok(n) = n.parse::<u32>() {
                used.push(n);
            }
        }
    }
    (1..).find(|n| !used.contains(n)).unwrap_or(1)
}

/// Write `s` into the notation at character `at`, read the new text, and leave the caret after it.
fn insert_into_notation(ctx: &egui::Context, id: u64, doc: &mut PeptideDoc, lib: &Library, at: usize, s: &str) {
    let chars: Vec<char> = doc.text.chars().collect();
    let at = at.min(chars.len());
    let mut new: String = chars[..at].iter().collect();
    new.push_str(s);
    new.extend(chars[at..].iter());
    doc.set_text(&new, lib);
    let eid = notation_id(id);
    let mut st = egui::TextEdit::load_state(ctx, eid).unwrap_or_default();
    st.cursor.set_char_range(Some(egui::text::CCursorRange::one(egui::text::CCursor::new(at + s.chars().count()))));
    st.store(ctx, eid);
    ctx.memory_mut(|m| m.request_focus(eid));
}

/// The menu of the notation box: the same choices as the residue menu of the picture, but each one
/// writes the text that makes it into the notation, at the place that was clicked.
fn text_menu_window(ui: &mut Ui, id: u64, doc: &mut PeptideDoc, lib: &Library) {
    let Some(mut menu) = doc.text_menu else { return };
    let ctx = ui.ctx().clone();
    let (page0, mut close) = (menu.page, false);
    let mut snip: Option<Snip> = None;
    let mut pick_d = doc.pick_d;
    let text = doc.text.clone();
    let area = egui::Area::new(Id::new(("peptide_text_menu", id)))
        .order(Order::Foreground)
        .fixed_pos(menu.pos + Vec2::new(4.0, 4.0))
        .constrain(true)
        .show(&ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                ui.spacing_mut().scroll.floating = false;
                let w = &mut ui.visuals_mut().widgets;
                w.inactive.weak_bg_fill = Color32::TRANSPARENT;
                w.inactive.bg_stroke = Stroke::NONE;
                ui.set_min_width(210.0);
                ui.set_max_width(300.0);
                let at = menu.at;
                let back = |ui: &mut Ui, menu: &mut TextMenu| {
                    if ui.small_button("\u{2190} Back").on_hover_text("Back to the menu").clicked() {
                        menu.page = TPage::Main;
                    }
                    ui.separator();
                };
                match menu.page {
                    TPage::Main => {
                        ui.strong("Insert into the notation");
                        ui.separator();
                        if small_button(ui, "Residue\u{2026}", "Write an amino acid, X or a non-natural residue at the caret") {
                            menu.page = TPage::Residue;
                        }
                        if small_button(ui, "Modification\u{2026}", "Write [Name] (click right after the residue it modifies)") {
                            menu.page = TPage::Mod;
                        }
                        if small_button(ui, "Branch piece\u{2026}", "Write {Name}: a linker, fatty acid, label or cap on the side chain before the caret; inside {\u{2026}} it is added to that branch") {
                            menu.page = TPage::Branch;
                        }
                        let n = next_bond_number(&text);
                        if small_button(ui, format!("Bond marker ^{n}"), "Write a bond number after a residue; put the same ^number after the residue it is bonded to") {
                            snip = Some(Snip::Insert(at, format!("^{n}")));
                        }
                        ui.separator();
                        if small_button(ui, "N-terminus\u{2026}", "Change the group at the start of the peptide") {
                            menu.page = TPage::NTerm;
                        }
                        if small_button(ui, "C-terminus\u{2026}", "Change the group at the end of the peptide") {
                            menu.page = TPage::CTerm;
                        }
                    }
                    TPage::Residue => {
                        back(ui, &mut menu);
                        ui.checkbox(&mut pick_d, "D form").on_hover_text("Standard amino acids picked below are the D form (written in lower case)");
                        ui.add_space(2.0);
                        egui::Grid::new("pep_text_letters").spacing([3.0, 3.0]).show(ui, |ui| {
                            for (n, (c, three, name)) in seqforge_bio::standard_letters().enumerate() {
                                let letter = if pick_d { c.to_ascii_lowercase() } else { c };
                                if ui.add(egui::Button::new(letter.to_string()).min_size(Vec2::splat(26.0))).on_hover_text(format!("{three}  {name}")).clicked() {
                                    snip = Some(Snip::Insert(at, letter.to_string()));
                                }
                                if n % 7 == 6 {
                                    ui.end_row();
                                }
                            }
                            if ui.add(egui::Button::new("X").min_size(Vec2::splat(26.0))).on_hover_text("An unknown residue (no mass)").clicked() {
                                snip = Some(Snip::Insert(at, "X".into()));
                            }
                        });
                        if !lib.residues.is_empty() {
                            ui.add_space(4.0);
                            ui.weak("Non-natural");
                            let words = filter_box(ui, "pep_nonnat");
                            list_scroll(ui).id_salt("pep_text_nonnat").show(ui, |ui| {
                                for d in lib.residues.iter().filter(|d| filter_hit(&words, &format!("{} {} {}", d.name, d.genscript, d.note))) {
                                    if small_button(ui, &d.name, &format!("{}\n{:.4} Da  (behaves like {})", d.note, d.mono, if d.parent.is_empty() { "nothing in particular" } else { &d.parent })) {
                                        snip = Some(Snip::Insert(at, format!("({})", d.name)));
                                    }
                                }
                            });
                        }
                    }
                    TPage::Mod => {
                        back(ui, &mut menu);
                        ui.weak("Writes [Name] at the caret");
                        let words = filter_box(ui, "pep_mods");
                        list_scroll(ui).id_salt("pep_text_mods").show(ui, |ui| {
                            for g in lib.groups.iter().filter(|g| g.kind == GroupKind::Mod && filter_hit(&words, &format!("{} {} {}", g.name, g.genscript, g.note))) {
                                if small_button(ui, &g.name, &format!("{}  ({:+.4} Da)", g.note, g.mono)) {
                                    snip = Some(Snip::Insert(at, format!("[{}]", g.name)));
                                }
                            }
                        });
                    }
                    TPage::Branch => {
                        back(ui, &mut menu);
                        branch_list(ui, lib, |name| {
                            let (pos, s) = branch_snippet(&text, at, &name);
                            snip = Some(Snip::Insert(pos, s));
                        });
                    }
                    TPage::NTerm | TPage::CTerm => {
                        back(ui, &mut menu);
                        let n = menu.page == TPage::NTerm;
                        let kind = if n { GroupKind::NTerm } else { GroupKind::CTerm };
                        let words = filter_box(ui, "pep_ends");
                        list_scroll(ui).id_salt("pep_text_ends").show(ui, |ui| {
                            for g in lib.groups.iter().filter(|g| g.kind == kind && filter_hit(&words, &format!("{} {} {}", g.name, g.genscript, g.note))) {
                                if small_button(ui, &g.name, &format!("{}  ({:+.4} Da)", g.note, g.mono)) {
                                    snip = Some(if n { Snip::NTerm(g.name.clone()) } else { Snip::CTerm(g.name.clone()) });
                                }
                            }
                        });
                    }
                }
            });
        });
    doc.pick_d = pick_d;
    let pointer = ctx.input(|i| (i.pointer.any_pressed(), i.pointer.interact_pos(), i.key_pressed(egui::Key::Escape)));
    if pointer.2 || (pointer.0 && pointer.1.is_some_and(|p| !area.response.rect.contains(p))) {
        close = true;
    }
    if let Some(s) = snip {
        match s {
            Snip::Insert(at, s) => insert_into_notation(&ctx, id, doc, lib, at, &s),
            Snip::NTerm(name) => apply(doc, Action::NTerm(name), lib),
            Snip::CTerm(name) => apply(doc, Action::CTerm(name), lib),
        }
        close = true;
    }
    if close || menu.page != page0 {
        clear_filters(&ctx);
    }
    doc.text_menu = if close { None } else { Some(menu) };
}

// ── The menu ──────────────────────────────────────────────────────────────────

fn menu_window(ui: &mut Ui, id: u64, doc: &mut PeptideDoc, lib: &Library) {
    let Some(mut menu) = doc.menu else { return };
    let (page0, target0) = (menu.page, menu.target);
    let ctx = ui.ctx().clone();
    let mut action: Option<Action> = None;
    let mut close = false;
    let pick_d = doc.pick_d;
    let mut new_pick_d = pick_d;
    // A menu on a residue that is one of several selected acts on all of them.
    let targets: Vec<usize> = match menu.target {
        Target::Res(i) if doc.sel.contains(&Sel::Res(i)) && doc.sel_residues().len() > 1 => doc.sel_residues(),
        _ => Vec::new(),
    };
    let area = egui::Area::new(Id::new(("peptide_menu", id)))
        .order(Order::Foreground)
        .fixed_pos(menu.pos + Vec2::new(4.0, 4.0))
        .constrain(true)
        .show(&ctx, |ui| {
            egui::Frame::popup(ui.style()).show(ui, |ui| {
                // Items look flat until the pointer is over them, then they light up.
                // A scroll bar in a list takes its own strip at the edge instead of floating over the names.
                ui.spacing_mut().scroll.floating = false;
                let w = &mut ui.visuals_mut().widgets;
                w.inactive.weak_bg_fill = Color32::TRANSPARENT;
                w.inactive.bg_stroke = Stroke::NONE;
                ui.set_min_width(210.0);
                ui.set_max_width(300.0);
                menu_page(ui, &mut menu, &doc.peptide, lib, &targets, &mut new_pick_d, &mut action, &mut close);
            });
        });
    doc.pick_d = new_pick_d;
    let pointer = ctx.input(|i| (i.pointer.any_pressed(), i.pointer.interact_pos(), i.key_pressed(egui::Key::Escape)));
    if pointer.2 {
        close = true;
    }
    if pointer.0 && pointer.1.is_some_and(|p| !area.response.rect.contains(p)) {
        // A press elsewhere closes the menu; a press on an item reopens it on release.
        close = true;
    }
    if let Some(a) = action {
        apply_menu(doc, menu.target, a, lib);
        close = true;
    }
    if close || menu.page != page0 || menu.target != target0 {
        clear_filters(&ctx);
    }
    doc.menu = if close { None } else { Some(menu) };
}

/// How many rows a menu list shows before it scrolls.
const LIST_ROWS: f32 = 10.0;

/// The scroll area of a menu's list: tall enough for [`LIST_ROWS`] rows, and as wide as the menu so
/// the scroll bar sits at its right edge instead of hugging short names.
fn list_scroll(ui: &Ui) -> egui::ScrollArea {
    let row = ui.spacing().interact_size.y + ui.spacing().item_spacing.y;
    egui::ScrollArea::vertical()
        .min_scrolled_height(LIST_ROWS * row)
        .max_height(LIST_ROWS * row)
        .auto_shrink([false, true])
}

/// Every list that has a search box; [`clear_filters`] forgets what was typed in each.
const FILTER_KEYS: [&str; 5] = ["pep_nonnat", "pep_mods", "pep_link", "pep_ends", "pep_branch"];

/// A search box above a menu list. Returns the lower-cased words typed; a row shows when every word
/// is in its text (see [`filter_hit`]). The box takes the keyboard when it first appears.
fn filter_box(ui: &mut Ui, key: &str) -> Vec<String> {
    let id = Id::new(("pep_filter", key));
    let mut text: String = ui.data_mut(|d| d.get_temp(id)).unwrap_or_default();
    let first = ui.data(|d| d.get_temp::<bool>(id.with("seen"))).is_none();
    let r = ui.add(egui::TextEdit::singleline(&mut text).hint_text("\u{1F50D} Search\u{2026}").desired_width(f32::INFINITY));
    r.clone().on_hover_text("Type part of a name or description to narrow the list; several words must all match");
    if first {
        r.request_focus();
        ui.data_mut(|d| d.insert_temp(id.with("seen"), true));
    }
    ui.data_mut(|d| d.insert_temp(id, text.clone()));
    text.split_whitespace().map(str::to_lowercase).collect()
}

/// Whether a row's text contains every search word (always true with no words).
fn filter_hit(words: &[String], text: &str) -> bool {
    let t = text.to_lowercase();
    words.iter().all(|w| t.contains(w))
}

/// Forget the search text of every menu list (the menu closed or changed page).
fn clear_filters(ctx: &egui::Context) {
    ctx.data_mut(|d| {
        for k in FILTER_KEYS {
            let id = Id::new(("pep_filter", k));
            d.remove_temp::<String>(id);
            d.remove_temp::<bool>(id.with("seen"));
        }
    });
}

fn small_button(ui: &mut Ui, label: impl Into<egui::WidgetText>, tip: &str) -> bool {
    ui.add(egui::Button::new(label).min_size(Vec2::new(ui.available_width(), 0.0)).wrap_mode(egui::TextWrapMode::Extend))
        .on_hover_text(tip)
        .clicked()
}

fn back(ui: &mut Ui, menu: &mut Menu) {
    if ui.small_button("\u{2190} Back").on_hover_text("Back to the menu").clicked() {
        menu.page = Page::Main;
    }
    ui.separator();
}

#[allow(clippy::too_many_arguments)]
fn menu_page(ui: &mut Ui, menu: &mut Menu, pep: &Peptide, lib: &Library, targets: &[usize], pick_d: &mut bool, action: &mut Option<Action>, close: &mut bool) {
    let many = targets.len() > 1;
    match (menu.target, menu.page) {
        // ── a residue ──
        (Target::Res(i), Page::Main) => {
            let Some(r) = pep.residues.get(i) else {
                *close = true;
                return;
            };
            if many {
                ui.strong(format!("{} residues selected", targets.len()));
                ui.colored_label(ui.visuals().warn_fg_color, format!("\u{26a0} What you choose here applies to all {} selected residues (those it does not suit are skipped)", targets.len()));
            } else {
                ui.strong(format!("Residue {}: {}", i + 1, seqforge_bio::residue_title(r)));
            }
            ui.separator();
            if small_button(ui, "Change residue\u{2026}", "Pick another amino acid, X or a non-natural residue") {
                menu.page = Page::Residues(Pick::Change);
            }
            let flippable = matches!(r.code, Code::Std(c) if c != b'X' && c != b'G');
            if ui.add_enabled(flippable, egui::Button::new(if r.d { "Make it L" } else { "Make it D" })).on_hover_text("Switch between the L and D form of a standard amino acid").on_disabled_hover_text("Only the standard chiral amino acids have a D form").clicked() {
                *action = Some(Action::ToggleD(i));
            }
            if small_button(ui, "Modifications\u{2026}", "Acetylation, methylation, phosphorylation and the other modifications of the group table") {
                menu.page = Page::Mods;
            }
            let branch_ok = can_branch(r, lib);
            if ui.add_enabled(branch_ok, egui::Button::new("Add branch\u{2026}")).on_hover_text("Attach a linker, fatty acid, label or cap to the side chain").on_disabled_hover_text("This side chain has nothing a branch can attach to (K, C, D, E, S, T, Y, H and their analogs can take one)").clicked() {
                menu.page = Page::Branch(PiecePick::Add);
            }
            if !r.branch.is_empty() && small_button(ui, "Remove branch", "Take the whole branch off") {
                *action = Some(Action::CutBranch(i, 0));
            }
            if ui.add_enabled(!many, egui::Button::new("Bond to another residue\u{2026}")).on_hover_text("Join this side chain to another residue's: a disulfide, a lactam or another bond").on_disabled_hover_text("A bond joins two residues: select just one residue to bond it").clicked() {
                menu.page = Page::Link;
            }
            if !r.rings.is_empty() && small_button(ui, "Remove bonds", "Break every bond of this residue") {
                *action = Some(Action::Unlink(i));
            }
            ui.separator();
            let all: Vec<usize> = if many { targets.to_vec() } else { vec![i] };
            let covered = all.iter().any(|t| pep.residues.get(*t).is_some_and(|x| !x.feats.is_empty()));
            if small_button(ui, "Add feature\u{2026}", if many { "Write one comment on all the selected residues; the Features tab lists them" } else { "Write a comment on this residue; the Features tab lists them" }) {
                *action = Some(Action::AddFeature(all.clone()));
            }
            if covered && small_button(ui, "Delete feature", "Remove every feature that covers the residue (or any of the selected residues)") {
                *action = Some(Action::DeleteFeaturesAt(all));
            }
            ui.separator();
            if small_button(ui, "Insert residue before\u{2026}", "") {
                menu.page = Page::Residues(Pick::Before);
            }
            if small_button(ui, "Insert residue after\u{2026}", "") {
                menu.page = Page::Residues(Pick::After);
            }
            if small_button(ui, if many { "Delete residues" } else { "Delete residue" }, "Remove it from the chain (its bonds go with it)") {
                *action = Some(Action::Delete(i));
            }
        }
        (target, Page::Residues(pick)) => {
            if pick == Pick::Append {
                ui.strong("Add a residue");
                ui.separator();
            } else {
                back(ui, menu);
            }
            ui.checkbox(pick_d, "D form").on_hover_text("Standard amino acids picked below are the D form (written in lower case)");
            ui.add_space(2.0);
            let at = match target {
                Target::Res(i) => i,
                _ => pep.residues.len(),
            };
            egui::Grid::new("pep_letters").spacing([3.0, 3.0]).show(ui, |ui| {
                for (n, (c, three, name)) in seqforge_bio::standard_letters().enumerate() {
                    let letter = if *pick_d { c.to_ascii_lowercase() } else { c };
                    if ui.add(egui::Button::new(letter.to_string()).min_size(Vec2::splat(26.0))).on_hover_text(format!("{three}  {name}")).clicked() {
                        *action = Some(match pick {
                            Pick::Change => Action::SetStd(at, letter),
                            Pick::Before => Action::InsertStd(at, letter),
                            Pick::After => Action::InsertStd(at + 1, letter),
                            Pick::Append => Action::InsertStd(pep.residues.len(), letter),
                        });
                    }
                    if n % 7 == 6 {
                        ui.end_row();
                    }
                }
                if ui.add(egui::Button::new("X").min_size(Vec2::splat(26.0))).on_hover_text("An unknown residue (no mass)").clicked() {
                    *action = Some(match pick {
                        Pick::Change => Action::SetStd(at, 'X'),
                        Pick::Before => Action::InsertStd(at, 'X'),
                        Pick::After => Action::InsertStd(at + 1, 'X'),
                        Pick::Append => Action::InsertStd(pep.residues.len(), 'X'),
                    });
                }
            });
            if !lib.residues.is_empty() {
                ui.add_space(4.0);
                ui.weak("Non-natural");
                let words = filter_box(ui, "pep_nonnat");
                list_scroll(ui).id_salt("pep_nonnat").show(ui, |ui| {
                    for d in lib.residues.iter().filter(|d| filter_hit(&words, &format!("{} {} {}", d.name, d.genscript, d.note))) {
                        if small_button(ui, &d.name, &format!("{}\n{:.4} Da  (behaves like {})", d.note, d.mono, if d.parent.is_empty() { "nothing in particular" } else { &d.parent })) {
                            *action = Some(match pick {
                                Pick::Change => Action::SetCustom(at, d.name.clone()),
                                Pick::Before => Action::InsertCustom(at, d.name.clone()),
                                Pick::After => Action::InsertCustom(at + 1, d.name.clone()),
                                Pick::Append => Action::InsertCustom(pep.residues.len(), d.name.clone()),
                            });
                        }
                    }
                });
            }
        }
        (Target::Res(i), Page::Mods) => {
            back(ui, menu);
            let Some(r) = pep.residues.get(i) else { return };
            ui.weak("Tick a modification to put it on, untick to take it off");
            let words = filter_box(ui, "pep_mods");
            list_scroll(ui).id_salt("pep_mods").show(ui, |ui| {
                for g in lib.groups.iter().filter(|g| g.kind == GroupKind::Mod && filter_hit(&words, &format!("{} {} {}", g.name, g.genscript, g.note))) {
                    let mut on = r.mods.iter().any(|m| m.eq_ignore_ascii_case(&g.name));
                    if ui.checkbox(&mut on, &g.name).on_hover_text(format!("{}  ({:+.4} Da)", g.note, g.mono)).changed() {
                        *action = Some(Action::ToggleMod(i, g.name.clone()));
                    }
                }
            });
        }
        (Target::Res(i), Page::Branch(pick)) => {
            back(ui, menu);
            branch_list(ui, lib, |name| {
                *action = Some(match pick {
                    PiecePick::Add => Action::AddPiece(i, name),
                    PiecePick::Replace(k) => Action::ReplacePiece(i, k, name),
                    PiecePick::After(k) => Action::InsertPiece(i, k + 1, name),
                })
            });
        }
        (Target::Res(i), Page::Link) => {
            back(ui, menu);
            ui.weak("Bond residue to\u{2026}");
            let words = filter_box(ui, "pep_link");
            list_scroll(ui).id_salt("pep_link").show(ui, |ui| {
                for (j, r) in pep.residues.iter().enumerate().filter(|(j, r)| *j != i && filter_hit(&words, &format!("{} {}", j + 1, r.label()))) {
                    if small_button(ui, format!("{}  {}", j + 1, r.label()), &format!("Residue {}: {}", j + 1, seqforge_bio::residue_title(r))) {
                        *action = Some(Action::Link(i, j));
                    }
                }
            });
        }
        // ── a branch piece ──
        (Target::Piece(i, k), Page::Main) => {
            let name = pep.residues.get(i).and_then(|r| r.branch.get(k)).cloned().unwrap_or_default();
            ui.strong(format!("{name}  (branch of residue {})", i + 1));
            ui.separator();
            if small_button(ui, "Replace\u{2026}", "Use another piece here") {
                menu.target = Target::Res(i);
                menu.page = Page::Branch(PiecePick::Replace(k));
            }
            if small_button(ui, "Add after\u{2026}", "Put another piece after this one") {
                menu.target = Target::Res(i);
                menu.page = Page::Branch(PiecePick::After(k));
            }
            if small_button(ui, "Remove this and what follows", "Cut the branch here") {
                *action = Some(Action::CutBranch(i, k));
            }
        }
        // ── the ends ──
        (Target::NTerm, _) | (Target::CTerm, _) => {
            let n = menu.target == Target::NTerm;
            ui.strong(if n { "N-terminus" } else { "C-terminus" });
            ui.separator();
            let kind = if n { GroupKind::NTerm } else { GroupKind::CTerm };
            let words = filter_box(ui, "pep_ends");
            list_scroll(ui).id_salt("pep_ends").show(ui, |ui| {
                for g in lib.groups.iter().filter(|g| g.kind == kind && filter_hit(&words, &format!("{} {} {}", g.name, g.genscript, g.note))) {
                    if small_button(ui, &g.name, &format!("{}  ({:+.4} Da)", g.note, g.mono)) {
                        *action = Some(if n { Action::NTerm(g.name.clone()) } else { Action::CTerm(g.name.clone()) });
                    }
                }
                ui.separator();
                if small_button(ui, "Join the ends (head to tail)", "Make a cyclic peptide: the N-terminus bonded to the C-terminus") {
                    *action = Some(Action::JoinEnds);
                }
            });
        }
        (Target::Bond(ring), _) => {
            ui.strong("Bond");
            ui.separator();
            if small_button(ui, "Remove bond", "Break this bond") {
                *action = Some(Action::RemoveBond(ring));
            }
        }
        _ => *close = true,
    }
}

/// The branch groups by kind, each a button.
fn branch_list(ui: &mut Ui, lib: &Library, mut pick: impl FnMut(String)) {
    let words = filter_box(ui, "pep_branch");
    list_scroll(ui).id_salt("pep_branch").show(ui, |ui| {
        for (kind, title) in [(GroupKind::Linker, "Linkers"), (GroupKind::Lipid, "Fatty acids"), (GroupKind::Label, "Labels"), (GroupKind::Cap, "Caps")] {
            let list: Vec<_> = lib.groups.iter().filter(|g| g.kind == kind && filter_hit(&words, &format!("{} {} {}", g.name, g.genscript, g.note))).collect();
            if list.is_empty() {
                continue;
            }
            ui.weak(title);
            for g in list {
                if small_button(ui, &g.name, &format!("{}  ({:+.4} Da)", g.note, g.mono)) {
                    pick(g.name.clone());
                }
            }
        }
    });
}

/// Carry out a menu choice.
fn apply(doc: &mut PeptideDoc, a: Action, lib: &Library) {
    apply_all(doc, vec![a], lib);
}

/// Carry out a choice from the menu of `target`. On a residue that is one of several selected, the
/// choice is made for every selected residue it suits, as one undo step.
fn apply_menu(doc: &mut PeptideDoc, target: Target, a: Action, lib: &Library) {
    let picked = doc.sel_residues();
    let clicked = match target {
        Target::Res(i) if picked.len() > 1 && doc.sel.contains(&Sel::Res(i)) => i,
        _ => return apply(doc, a, lib),
    };
    let r = &doc.peptide.residues;
    let flippable = |t: usize| r.get(t).is_some_and(|x| matches!(x.code, Code::Std(c) if c != b'X' && c != b'G'));
    let actions: Vec<Action> = match a {
        Action::SetStd(_, c) => picked.iter().map(|t| Action::SetStd(*t, c)).collect(),
        Action::SetCustom(_, name) => picked.iter().map(|t| Action::SetCustom(*t, name.clone())).collect(),
        Action::ToggleD(_) => {
            let want_d = !r[clicked].d;
            picked.iter().filter(|t| flippable(**t)).map(|t| Action::SetD(*t, want_d)).collect()
        }
        Action::ToggleMod(_, name) => {
            let want = !r[clicked].mods.iter().any(|m| m.eq_ignore_ascii_case(&name));
            picked.iter().map(|t| Action::SetMod(*t, name.clone(), want)).collect()
        }
        Action::AddPiece(_, name) => picked.iter().filter(|t| can_branch(&r[**t], lib)).map(|t| Action::AddPiece(*t, name.clone())).collect(),
        Action::CutBranch(_, k) => picked.iter().map(|t| Action::CutBranch(*t, k)).collect(),
        Action::Unlink(_) => picked.iter().map(|t| Action::Unlink(*t)).collect(),
        Action::Delete(_) => vec![Action::DeleteSel(picked.iter().map(|t| Sel::Res(*t)).collect())],
        // Inserting before or after each selected residue, from the end of the chain back so the
        // places still mean what they did.
        Action::InsertStd(at, c) => {
            let off = at.saturating_sub(clicked);
            picked.iter().rev().map(|t| Action::InsertStd(t + off, c)).collect()
        }
        Action::InsertCustom(at, name) => {
            let off = at.saturating_sub(clicked);
            picked.iter().rev().map(|t| Action::InsertCustom(t + off, name.clone())).collect()
        }
        Action::AddFeature(_) => vec![Action::AddFeature(picked.clone())],
        Action::DeleteFeaturesAt(_) => vec![Action::DeleteFeaturesAt(picked.clone())],
        other => vec![other],
    };
    apply_all(doc, actions, lib);
}

/// Carry out several choices as one change (one undo step).
fn apply_all(doc: &mut PeptideDoc, actions: Vec<Action>, lib: &Library) {
    let before = doc.peptide.clone();
    let mut new_feature: Option<u32> = None;
    for a in actions {
        apply_one(&mut doc.peptide, a, lib, &mut new_feature);
    }
    if let Some(id) = new_feature {
        // Add feature…: the Features tab opens on it, ready to type.
        doc.view_notes = true;
        doc.focus_feature = Some(id);
        doc.scroll_to = doc.peptide.feature_residues(id).first().copied();
    }
    if doc.peptide != before {
        doc.remember(before);
        doc.typing = false;
        // Indices shifted: a delete waiting for Enter no longer points at what it did, and the
        // selection keeps only what is still there.
        doc.armed = false;
        // A selected modification or piece no longer points at what it did.
        doc.sel.retain(|s| matches!(s, Sel::Res(_)));
        if doc.anchor.is_some_and(|a| !matches!(a, Sel::Res(_))) {
            doc.anchor = None;
        }
    }
    doc.edited();
}

/// One choice made to the peptide itself.
fn apply_one(p: &mut Peptide, a: Action, lib: &Library, new_feature: &mut Option<u32>) {
    let n = p.residues.len();
    match a {        Action::SetStd(i, c) if i < n => {
            let r = &mut p.residues[i];
            r.code = Code::Std(c.to_ascii_uppercase() as u8);
            r.d = c.is_ascii_lowercase();
        }
        Action::SetCustom(i, name) if i < n => {
            let r = &mut p.residues[i];
            r.code = Code::Custom(name);
            r.d = false;
        }
        Action::ToggleD(i) if i < n => p.residues[i].d = !p.residues[i].d,
        Action::ToggleMod(i, name) if i < n => {
            let r = &mut p.residues[i];
            if let Some(k) = r.mods.iter().position(|m| m.eq_ignore_ascii_case(&name)) {
                r.mods.remove(k);
            } else {
                r.mods.push(name);
            }
        }
        Action::AddPiece(i, name) if i < n => p.residues[i].branch.push(name),
        Action::ReplacePiece(i, k, name) if i < n && k < p.residues[i].branch.len() => p.residues[i].branch[k] = name,
        Action::InsertPiece(i, k, name) if i < n => {
            let b = &mut p.residues[i].branch;
            b.insert(k.min(b.len()), name);
        }
        Action::CutBranch(i, k) if i < n => p.residues[i].branch.truncate(k),
        Action::RemovePiece(i, k) if i < n && k < p.residues[i].branch.len() => {
            p.residues[i].branch.remove(k);
        }
        Action::Link(a, b) => p.link(a, b),
        Action::Unlink(i) => p.unlink(i),
        Action::RemoveBond(ring) => {
            for r in &mut p.residues {
                r.rings.retain(|x| *x != ring);
            }
        }
        Action::InsertStd(at, c) => p.insert(at, Res::std(c)),
        Action::InsertCustom(at, name) => p.insert(at, Res::custom(&name)),
        Action::Delete(i) if i < n => p.remove(i),
        Action::Clear => p.residues.clear(),
        Action::SetD(i, d) if i < n => p.residues[i].d = d,
        Action::SetMod(i, name, on) if i < n => {
            let r = &mut p.residues[i];
            let at = r.mods.iter().position(|m| m.eq_ignore_ascii_case(&name));
            match (on, at) {
                (true, None) => r.mods.push(name),
                (false, Some(k)) => {
                    r.mods.remove(k);
                }
                _ => {}
            }
        }
        Action::DeleteSel(items) => {
            // Last first, so the places of the rest do not move.
            let mut items = items;
            items.sort();
            for s in items.into_iter().rev() {
                match s {
                    Sel::Piece(i, k) if p.residues.get(i).is_some_and(|r| k < r.branch.len()) => {
                        p.residues[i].branch.remove(k);
                    }
                    Sel::Mod(i, j) if p.residues.get(i).is_some_and(|r| j < r.mods.len()) => {
                        p.residues[i].mods.remove(j);
                    }
                    Sel::Res(i) if i < p.residues.len() => p.remove(i),
                    _ => {}
                }
            }
        }
        Action::AddFeature(idx) => {
            let id = p.add_feature(&idx, "");
            if id != 0 {
                *new_feature = Some(id);
            }
        }
        Action::DeleteFeaturesAt(idx) => {
            let ids: Vec<u32> = idx.iter().filter_map(|i| p.residues.get(*i)).flat_map(|r| r.feats.clone()).collect();
            for id in ids {
                p.remove_feature(id);
            }
        }
        Action::NTerm(name) => {
            if p.n_term == "cyc" {
                p.c_term = "COOH".into();
            }
            p.n_term = name;
        }
        Action::CTerm(name) => {
            if p.c_term == "cyc" {
                p.n_term = "NH2".into();
            }
            p.c_term = name;
        }
        Action::JoinEnds => {
            p.n_term = "cyc".into();
            p.c_term = "cyc".into();
        }
        _ => {}
    }
    let _ = lib;
}

// ── The Features tab ──────────────────────────────────────────────────────────

/// "3" or "3\u{2013}5", or a list of them: the residues of a feature, numbered from 1.
fn span_label(spans: &[(usize, usize)]) -> String {
    spans.iter().map(|(a, b)| if a == b { format!("{}", a + 1) } else { format!("{}\u{2013}{}", a + 1, b + 1) }).collect::<Vec<_>>().join(", ")
}

/// Every feature of the peptide, with its residues; a click highlights them in the picture, and the
/// text of each is edited in place.
fn features_pane(ui: &mut Ui, doc: &mut PeptideDoc) {
    let features = doc.peptide.features();
    let mut remove: Option<u32> = None;
    let mut select: Option<u32> = None;
    egui::ScrollArea::vertical().id_salt("peptide_features").auto_shrink([false, false]).show(ui, |ui| {
        if features.is_empty() {
            ui.add_space(6.0);
            ui.weak("No features yet. Select residues (Shift-click a range), right-click and choose Add feature\u{2026}.");
        }
        for f in &features {
            let on = doc.peptide.feature_residues(f.id).iter().all(|i| doc.sel.contains(&Sel::Res(*i)));
            let fill = if on { ui.visuals().selection.bg_fill } else { egui::Color32::TRANSPARENT };
            egui::Frame::NONE.fill(fill).inner_margin(egui::Margin::symmetric(6, 4)).corner_radius(4.0).show(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.horizontal(|ui| {
                    if ui.link(egui::RichText::new(format!("Residues {}", span_label(&f.spans))).strong()).on_hover_text("Click to highlight these residues in the picture").clicked() {
                        select = Some(f.id);
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui.small_button("Delete").on_hover_text("Remove this feature (the residues stay)").clicked() {
                            remove = Some(f.id);
                        }
                    });
                });
                let mut text = f.text.clone();
                let resp = ui
                    .add(egui::TextEdit::multiline(&mut text).id(Id::new(("pep_feature_edit", f.id))).desired_width(f32::INFINITY).desired_rows(2).hint_text("A comment on these residues"))
                    .on_hover_text("The feature is saved with the peptide in the .sfpep file");
                if doc.focus_feature == Some(f.id) {
                    resp.request_focus();
                    doc.focus_feature = None;
                }
                if resp.changed() {
                    doc.remember_typing();
                    doc.peptide.set_feature_text(f.id, &text);
                    doc.dirty = true;
                }
                if resp.lost_focus() {
                    doc.typing = false;
                }
            });
            ui.add_space(2.0);
        }
    });
    if let Some(id) = select {
        doc.sel = doc.peptide.feature_residues(id).into_iter().map(Sel::Res).collect();
        doc.anchor = doc.sel.first().copied();
        doc.armed = false;
        doc.scroll_to = doc.peptide.feature_residues(id).first().copied();
    }
    if let Some(id) = remove {
        doc.remember(doc.peptide.clone());
        doc.peptide.remove_feature(id);
        doc.dirty = true;
        doc.typing = false;
    }
}

// ── The Properties pane ───────────────────────────────────────────────────────

/// The right-hand pane for a peptide: mass, charge, pI, extinction coefficient and the rest.
pub fn show_pane(ui: &mut Ui, doc: &mut PeptideDoc, lib: &Library, config: &Config) {
    let ph = config.settings.peptide.ph as f64;
    let p = doc.peptide.properties(lib, ph);
    ui.add_space(4.0);
    let noted = doc.peptide.features().len();
    ui.horizontal(|ui| {
        ui.add_space(6.0);
        if ui.selectable_label(!doc.view_notes, "Peptide").on_hover_text("Mass, charge, formula and the rest").clicked() {
            doc.view_notes = false;
        }
        if ui
            .selectable_label(doc.view_notes, format!("Features ({noted})"))
            .on_hover_text("The features of the peptide: comments on a residue or a range of residues")
            .clicked()
        {
            doc.view_notes = true;
        }
    });
    ui.separator();
    if doc.view_notes {
        features_pane(ui, doc);
        return;
    }
    if doc.peptide.residues.is_empty() {
        ui.add_space(8.0);
        ui.vertical_centered(|ui| ui.weak("Empty peptide"));
        return;
    }
    egui::ScrollArea::vertical().id_salt("peptide_props").show(ui, |ui| {
        egui::Grid::new("peptide_props_grid").num_columns(2).spacing([14.0, 5.0]).show(ui, |ui| {
            let row = |ui: &mut Ui, k: &str, v: String, tip: &str| {
                ui.label(k).on_hover_text(tip);
                ui.label(egui::RichText::new(v).monospace()).on_hover_text(tip);
                ui.end_row();
            };
            row(ui, "Length", format!("{}", p.length), "Residues in the chain");
            // The formula: text that can be selected, and a button that copies it.
            ui.label("Formula").on_hover_text("The atoms of the whole peptide (Hill order)");
            ui.horizontal(|ui| match &p.formula {
                Some(f) => {
                    ui.add(egui::Label::new(egui::RichText::new(f).monospace()).selectable(true))
                        .on_hover_text("Select to copy part of it, or use the Copy button");
                    if ui.small_button("Copy").on_hover_text("Put the formula on the clipboard").clicked() {
                        ui.ctx().copy_text(f.clone());
                    }
                }
                None => {
                    ui.label("\u{2013}").on_hover_text(format!(
                        "No formula for: {}. Add one in Tools \u{2192} Peptide library.",
                        p.formula_missing.join(", ")
                    ));
                }
            });
            ui.end_row();
            row(ui, "Monoisotopic mass", format!("{:.4} Da", p.mono), "Mass of the most abundant isotope of each element (what a mass spectrometer resolves)");
            row(ui, "Average mass", format!("{:.2} Da", p.avg), "Mass at the natural isotope mix (what a balance weighs)");
            for z in 1..=3u32 {
                row(
                    ui,
                    &format!("[M+{z}H]{}", if z == 1 { "\u{207a}".to_string() } else { format!("{}\u{207a}", ["", "", "\u{b2}", "\u{b3}"][z as usize]) }),
                    format!("{:.4}", (p.mono + z as f64 * 1.007276) / z as f64),
                    "m/z of the monoisotopic ion with this many protons",
                );
            }
            row(ui, &format!("Net charge, pH {ph:.1}"), format!("{:+.2}", p.charge), "Worked out from the ionizable groups (set the pH in Settings \u{2192} Peptide); an acylated or bonded side chain carries none");
            row(ui, "pI", p.pi.map_or("\u{2013}".into(), |v| format!("{v:.2}")), "The pH at which the net charge is zero");
            row(ui, "\u{3b5}280", format!("{:.0} M\u{207b}\u{b9}cm\u{207b}\u{b9}", p.ext280), "Extinction coefficient at 280 nm: 5500 per Trp, 1490 per Tyr, 125 per disulfide");
            if p.avg > 0.0 {
                row(ui, "A280, 1 mg/mL", format!("{:.3}", p.ext280 / p.avg), "Absorbance at 280 nm of a 1 mg/mL solution in a 1 cm cell");
            }
            row(ui, "GRAVY", p.gravy.map_or("\u{2013}".into(), |v| format!("{v:+.2}")), "Mean Kyte-Doolittle hydropathy; positive is hydrophobic");
            row(ui, "Trp / Tyr / Cys", format!("{} / {} / {}", p.n_trp, p.n_tyr, p.n_cys), "Residues that absorb at 280 nm, and cysteines");
            row(ui, "Disulfides", format!("{}", p.n_ss), "Bonds between two cysteines");
        });
        ui.add_space(6.0);
        if p.cyclic {
            ui.weak("Cyclic head to tail: no terminal water.");
        }
        if p.unknown > 0 {
            ui.colored_label(ui.visuals().warn_fg_color, format!("{} unknown residue{} (X): left out of the mass.", p.unknown, if p.unknown == 1 { "" } else { "s" }));
        }
        let bonds = doc.peptide.bonds(lib);
        if !bonds.is_empty() {
            ui.add_space(4.0);
            ui.strong("Bonds");
            for b in bonds {
                ui.label(format!("{}  {}\u{2013}{}", b.kind.word(), b.a + 1, b.b + 1));
            }
        }
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            if ui.button("Copy notation").on_hover_text("Put the peptide's text on the clipboard").clicked() {
                ui.ctx().copy_text(doc.peptide.to_text());
            }
            if ui
                .button("Copy for GenScript")
                .on_hover_text("Put the peptide on the clipboard the way GenScript writes it: no N- or C-terminal groups, {Aib} for a non-natural residue, {Lys(Br-AC)} for a branched one")
                .clicked()
            {
                ui.ctx().copy_text(doc.peptide.to_genscript(lib));
            }
            if ui.button("Copy as sequence").on_hover_text("Put the one-letter sequence on the clipboard (non-natural residues as X)").clicked() {
                let s: String = doc
                    .peptide
                    .residues
                    .iter()
                    .map(|r| match &r.code {
                        Code::Std(c) => (*c as char).to_string(),
                        Code::Custom(_) => "X".into(),
                    })
                    .collect();
                ui.ctx().copy_text(s);
            }
        });
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lib() -> Library {
        Library::builtin()
    }
    /// The notation box's menu writes the text of each choice: a branch piece is `{Name}`, or `-Name`
    /// on the end of the branch the caret is in; a bond marker takes the next free number.
    #[test]
    fn the_notation_menu_writes_branches_and_bond_markers() {
        assert_eq!(branch_snippet("NH2-AK-COOH", 6, "PEG4"), (6, "{PEG4}".to_string()));
        let t = "NH2-AK{PEG4}-COOH";
        let inside = t.find("EG4").unwrap();
        assert_eq!(branch_snippet(t, inside, "BrAc"), (t.find('}').unwrap(), "-BrAc".to_string()), "inside a branch it joins it");
        assert_eq!(branch_snippet(t, t.len(), "Ac"), (t.len(), "{Ac}".to_string()), "after it, a branch of its own");
        assert_eq!(next_bond_number("NH2-AC^1AC^1-COOH"), 2);
        assert_eq!(next_bond_number("NH2-AK-COOH"), 1);
    }

    /// An insertion from the notation menu is read at once (the picture follows), leaves the caret
    /// after what it wrote, and is one undo step.
    #[test]
    fn an_insertion_from_the_notation_menu_redraws_and_places_the_caret() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::parse("NH2-AK-COOH", &l).unwrap());
        let ctx = egui::Context::default();
        let at = "NH2-AK".chars().count();
        insert_into_notation(&ctx, 7, &mut d, &l, at, "[Ac]");
        assert_eq!(d.text, "NH2-AK[Ac]-COOH");
        assert_eq!(d.peptide.residues[1].mods, ["Ac"], "the picture follows");
        let caret = egui::TextEdit::load_state(&ctx, notation_id(7)).and_then(|s| s.cursor.char_range()).map(|r| r.primary.index);
        assert_eq!(caret, Some(at + "[Ac]".chars().count()));
        assert!(d.undo() && d.text == "NH2-AK-COOH");
    }


    /// The library files are plain tables: a row left out of one stays out, an edited row stays
    /// edited, and a file that is missing is written from the shipped table.
    #[test]
    fn the_library_files_are_read_as_they_are() {
        use seqforge_session::peptide_tables::{load as load_library, residues_path};
        let dir = std::env::temp_dir().join(format!("sf-pep-lib-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(residues_path(&dir), "name,parent,formula,note
Aib,A,C4H9NO2,mine
Mine,K,C6H14N2O2,
").unwrap();
        let (lib, warnings) = load_library(&dir);
        assert!(warnings.is_empty(), "{warnings:?}");
        assert_eq!(lib.residue("Aib").unwrap().note, "mine", "an edited row stays");
        assert!(lib.residue("Mine").is_some() && lib.residue("pSer").is_none(), "a row left out is not put back");
        assert!(lib.groups.iter().any(|g| g.name == "FAM5"), "the group table was written from the shipped one");
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn menu_edits_rewrite_the_text_and_mark_the_peptide_changed() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::parse("AKC", &l).unwrap());
        assert!(!d.dirty);
        apply(&mut d, Action::AddPiece(1, "PEG4".into()), &l);
        apply(&mut d, Action::AddPiece(1, "BrAc".into()), &l);
        apply(&mut d, Action::SetCustom(0, "Aib".into()), &l);
        apply(&mut d, Action::ToggleMod(2, "Ox".into()), &l);
        assert_eq!(d.text, "NH2-(Aib)K{PEG4-BrAc}C[Ox]-COOH");
        assert!(d.dirty);
        apply(&mut d, Action::CutBranch(1, 1), &l);
        apply(&mut d, Action::InsertStd(3, 'C'), &l);
        apply(&mut d, Action::Link(2, 3), &l);
        assert_eq!(d.text, "NH2-(Aib)K{PEG4}C[Ox]^1C^1-COOH");
        apply(&mut d, Action::JoinEnds, &l);
        assert!(d.text.starts_with("cyc-") && d.text.ends_with("-cyc"));
        apply(&mut d, Action::CTerm("NH2".into()), &l);
        assert!(d.text.starts_with("NH2-") && d.text.ends_with("-NH2"), "{}", d.text);
    }

    /// A residue, a modification or a branch piece can each be the delete target; removing a piece
    /// or a modification leaves the rest, and the selection is dropped with the change.
    #[test]
    fn delete_targets_a_residue_a_modification_or_a_piece() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::parse("AK[Ac]{PEG4-BrAc}C", &l).unwrap());
        assert!(delete_target(&d).is_none());
        d.sel = vec![Sel::Piece(1, 0)];
        d.armed = true;
        let (a, what) = delete_target(&d).unwrap();
        assert!(what.contains("PEG4"), "{what}");
        apply(&mut d, a, &l);
        assert_eq!(d.text, "NH2-AK[Ac]{BrAc}C-COOH");
        assert!(d.sel.is_empty() && !d.armed, "a change drops the selection");
        d.sel = vec![Sel::Mod(1, 0)];
        let (a, _) = delete_target(&d).unwrap();
        apply(&mut d, a, &l);
        assert_eq!(d.text, "NH2-AK{BrAc}C-COOH");
        d.sel = vec![Sel::Res(2)];
        let (a, what) = delete_target(&d).unwrap();
        assert_eq!(what, "residue 3");
        apply(&mut d, a, &l);
        assert_eq!(d.text, "NH2-AK{BrAc}-COOH");
        assert!(d.undo() && d.text == "NH2-AK{BrAc}C-COOH");
    }

    /// Each change from the menus is a step; a run of typing is one step; redo puts a step back
    /// and a new change forgets what was undone.
    #[test]
    fn undo_and_redo_step_through_menu_edits_and_typing() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::parse("AKC", &l).unwrap());
        assert!(!d.can_undo());
        apply(&mut d, Action::ToggleMod(1, "Ac".into()), &l);
        apply(&mut d, Action::AddPiece(1, "PEG4".into()), &l);
        assert_eq!(d.text, "NH2-AK[Ac]{PEG4}C-COOH");
        assert!(d.undo());
        assert_eq!(d.text, "NH2-AK[Ac]C-COOH");
        assert!(d.undo());
        assert_eq!(d.text, "NH2-AKC-COOH");
        assert!(!d.undo(), "nothing further back");
        assert!(d.redo());
        assert_eq!(d.text, "NH2-AK[Ac]C-COOH");

        // A new change forgets what was undone.
        apply(&mut d, Action::ToggleD(0), &l);
        assert!(!d.can_redo());

        // Typing: several keystrokes, one step.
        for t in ["NH2-aK[Ac]C-COOH", "NH2-aK[Ac]CG-COOH", "NH2-aK[Ac]CGG-COOH"] {
            d.set_text(t, &l);
        }
        assert!(d.undo());
        assert_eq!(d.text, "NH2-aK[Ac]C-COOH");
        d.typing = false;
        // Clearing the whole text is a step too, and undo brings the peptide back.
        let before = d.text.clone();
        d.set_text("", &l);
        assert_eq!(d.text, "NH2-COOH");
        assert!(d.undo());
        assert_eq!(d.text, before);
    }

    /// Features are added from the menu on one or several residues, undone, kept while the text is
    /// edited and when residues come and go, saved in the file and read back; Add feature… opens the
    /// Features tab on the new one.
    #[test]
    fn features_save_undo_and_follow_their_residues() {
        let l = lib();
        let mut ps = Peptides::default();
        ps.lib = l.clone();
        let id = ps.add("n".into(), None, Peptide::parse("AKCT", &l).unwrap());
        let d = ps.get_mut(id).unwrap();
        apply(d, Action::AddFeature(vec![1, 2]), &l);
        assert!(d.view_notes && d.focus_feature.is_some(), "Add feature… opens the tab on the new feature");
        let fid = d.focus_feature.unwrap();
        d.peptide.set_feature_text(fid, "the lysine and cysteine");
        assert_eq!(d.peptide.feature_lines(), vec![(2, 3, "the lysine and cysteine".to_string())]);
        d.undo();
        assert!(d.peptide.features().is_empty(), "adding a feature is an undo step");
        assert!(d.redo());
        // Editing the text keeps the feature where its residues still are.
        d.set_text("NH2-AAKCT-COOH", &l);
        assert_eq!(d.peptide.feature_lines(), vec![(3, 4, "the lysine and cysteine".to_string())]);
        // Deleting one residue of the range shrinks it; deleting both takes the feature.
        apply(d, Action::Delete(2), &l);
        assert_eq!(d.peptide.feature_lines(), vec![(3, 3, "the lysine and cysteine".to_string())]);
        apply(d, Action::Delete(2), &l);
        assert!(d.peptide.features().is_empty());
        assert!(d.undo() && d.undo());
        // The file keeps the features beside the text; a multi-peptide file keeps each one's.
        let dir = std::env::temp_dir().join(format!("sf-pep-features-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("n.sfpep");
        ps.save(id, &path).unwrap();
        let text = std::fs::read_to_string(&path).unwrap();
        assert_eq!(text, "NH2-AAKCT-COOH
@3-4 the lysine and cysteine
");
        let again = ps.open(&path).unwrap();
        assert_eq!(again, id, "the file is already open");
        ps.remove(id);
        let id2 = ps.open(&path).unwrap();
        assert_eq!(ps.get(id2).unwrap().peptide.feature_lines(), vec![(3, 4, "the lysine and cysteine".to_string())]);
        let other = ps.add("o".into(), None, Peptide::parse("GG", &l).unwrap());
        let _ = other;
        let multi = dir.join("both.sfpep");
        assert_eq!(ps.save_all(&multi).unwrap(), 2);
        let recs = ps.records(&multi).unwrap();
        assert_eq!(recs.len(), 2);
        assert!(recs.iter().any(|r| r.features == vec![(3, 4, "the lysine and cysteine".to_string())]));
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// Shift-click selects everything from the part clicked last to the one clicked, in the order the
    /// chain writes them (a residue, its modifications, its branch pieces), whatever the picture draws
    /// where; Ctrl-click adds or removes one.
    #[test]
    fn a_range_selects_residues_modifications_and_pieces_in_chain_order() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::parse("AK[Ac]{PEG4-BrAc}CT", &l).unwrap());
        d.click_select(Sel::Res(0), false, false);
        d.click_select(Sel::Piece(1, 0), true, false);
        assert_eq!(d.sel, vec![Sel::Res(0), Sel::Res(1), Sel::Mod(1, 0), Sel::Piece(1, 0)]);
        // From a piece back to a residue on the other side of it.
        d.click_select(Sel::Piece(1, 1), false, false);
        d.click_select(Sel::Res(3), true, false);
        assert_eq!(d.sel, vec![Sel::Piece(1, 1), Sel::Res(2), Sel::Res(3)]);
        // Ctrl-click toggles.
        d.click_select(Sel::Res(0), false, true);
        assert_eq!(d.sel, vec![Sel::Res(0), Sel::Piece(1, 1), Sel::Res(2), Sel::Res(3)]);
        d.click_select(Sel::Res(2), false, true);
        assert_eq!(d.sel, vec![Sel::Res(0), Sel::Piece(1, 1), Sel::Res(3)]);
        // Delete takes all of them, last first, in one step.
        let (a, what) = delete_target(&d).unwrap();
        assert_eq!(what, "2 residues, 1 branch piece");
        apply(&mut d, a, &l);
        assert_eq!(d.text, "NH2-K[Ac]{PEG4}C-COOH");
        assert!(d.undo() && d.text == "NH2-AK[Ac]{PEG4-BrAc}CT-COOH");
    }

    /// What can be done to one residue can be done to several selected: one change for all of them,
    /// one undo step.
    #[test]
    fn a_menu_choice_applies_to_every_selected_residue() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::parse("AKGKS", &l).unwrap());
        d.sel = vec![Sel::Res(1), Sel::Res(3)];
        // Make them D: the clicked residue decides which way (both L now, so both become D).
        apply_menu(&mut d, Target::Res(1), Action::ToggleD(1), &l);
        assert_eq!(d.text, "NH2-AkGkS-COOH");
        // A modification goes on both (and off both, by the clicked one's state).
        apply_menu(&mut d, Target::Res(1), Action::ToggleMod(1, "Ac".into()), &l);
        assert_eq!(d.text, "NH2-Ak[Ac]Gk[Ac]S-COOH");
        apply_menu(&mut d, Target::Res(3), Action::ToggleMod(3, "Ac".into()), &l);
        assert_eq!(d.text, "NH2-AkGkS-COOH");
        // A branch goes on the residues that can take one (the Lys), not on a Gly in the selection.
        d.sel = vec![Sel::Res(1), Sel::Res(2), Sel::Res(3)];
        apply_menu(&mut d, Target::Res(1), Action::AddPiece(1, "PEG4".into()), &l);
        assert_eq!(d.text, "NH2-Ak{PEG4}Gk{PEG4}S-COOH");
        // Insert after each selected residue.
        d.sel = vec![Sel::Res(0), Sel::Res(4)];
        apply_menu(&mut d, Target::Res(0), Action::InsertStd(1, 'W'), &l);
        assert_eq!(d.text, "NH2-AWk{PEG4}Gk{PEG4}SW-COOH");
        // One feature over the selected residues.
        d.sel = vec![Sel::Res(0), Sel::Res(1)];
        apply_menu(&mut d, Target::Res(0), Action::AddFeature(vec![0]), &l);
        let fid = d.focus_feature.unwrap();
        assert_eq!(d.peptide.feature_residues(fid), vec![0, 1], "one feature on both residues");
        // Delete takes them all.
        d.sel = vec![Sel::Res(0), Sel::Res(1)];
        apply_menu(&mut d, Target::Res(0), Action::Delete(0), &l);
        assert_eq!(d.text, "NH2-k{PEG4}Gk{PEG4}SW-COOH");
        assert!(d.peptide.features().is_empty(), "its residues went, so did the feature");
    }

    #[test]
    fn typing_redraws_and_a_mistake_keeps_the_last_good_reading() {
        let l = lib();
        let mut d = PeptideDoc::new("t".into(), None, Peptide::default());
        d.set_text("Ac-GAK{gGlu}-NH2", &l);
        // Ends chosen in the picture's menu, then the text cleared: back to the free ends.
        apply(&mut d, Action::NTerm("Pal".into()), &l);
        apply(&mut d, Action::CTerm("OMe".into()), &l);
        assert!(d.text.starts_with("Pal-") && d.text.ends_with("-OMe"));
        d.set_text("", &l);
        assert_eq!((d.peptide.n_term.as_str(), d.peptide.c_term.as_str()), ("NH2", "COOH"), "the defaults are back");
        d.set_text("Ac-GAK{gGlu}-NH2", &l);
        d.set_text("", &l);
        assert_eq!(d.text, "NH2-COOH", "clearing the text leaves the two ends");
        assert!(d.peptide.residues.is_empty());
        d.set_text("Ac-GAK{gGlu}-NH2", &l);
        assert_eq!(d.peptide.residues.len(), 3);
        assert!(d.error.is_none() && d.dirty);
        d.set_text("Ac-GAK{Nope}-NH2", &l);
        assert!(d.error.as_deref().unwrap().contains("Nope"));
        assert_eq!(d.peptide.residues.len(), 3, "the picture keeps the last good text");
    }

    /// Run `scene` for `text` in a headless frame.
    fn laid_out(text: &str, wrap: Option<f32>) -> (Scene, Peptide) {
        let l = Library::builtin();
        let pep = Peptide::parse(text, &l).unwrap();
        let mut out = None;
        let _ = egui::Context::default().run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| out = Some(scene(ui, &pep, &l, 15.0, wrap)));
        });
        (out.unwrap(), pep)
    }

    /// A wrapped chain snakes: lines alternate direction, stay inside the width, and a line with a
    /// branch is taller than the room the branch needs.
    #[test]
    fn a_wrapped_chain_snakes_and_leaves_room_for_branches() {
        let text = "NH2-AGSTVLIMFWAGSTVLIMFWAGK{AEEA-AEEA-gGlu-C18diacid}STVLIMFWAGSTVLIMFWAGSTVLIMFW-COOH";
        let (flat, _) = laid_out(text, None);
        assert_eq!(flat.rows.len(), 1);
        let width = 420.0;
        let (sc, _) = laid_out(text, Some(width));
        assert!(sc.rows.len() >= 3, "{} lines", sc.rows.len());
        assert_eq!(sc.size.x, width);
        for p in &sc.items {
            assert!(p.rect.min.x >= 0.0 && p.rect.max.x <= width, "{:?} {:?} leaves the pane", p.hit, p.rect);
        }
        // Residues step right on even lines and left on odd ones.
        let line_of = |r: &Rect| sc.rows.iter().position(|y| (y - r.center().y).abs() < 1.0).unwrap();
        for w in sc.res.windows(2) {
            let (a, b) = (&w[0].0, &w[1].0);
            if line_of(a) == line_of(b) {
                assert_eq!(b.center().x > a.center().x, line_of(a) % 2 == 0);
            } else {
                assert_eq!(line_of(b), line_of(a) + 1, "the chain goes down one line at a time");
            }
        }
        // Nothing hangs into the next line: the branch pieces end above its row.
        for p in &sc.items {
            if let Hit::Piece(..) = p.hit {
                let k = sc.rows.iter().rposition(|y| *y < p.rect.min.y).unwrap();
                if let Some(next) = sc.rows.get(k + 1) {
                    assert!(p.rect.max.y < next - 15.0 * 1.2, "a branch piece runs into the next line");
                }
            }
        }
        // The path starts at the left edge and goes down the right edge, then back.
        assert_eq!(sc.path.first().unwrap().x, sc.items[0].rect.min.x, "the line starts at the N-terminus");
        assert!(sc.path[1].x > width - 40.0 && sc.path[1].x == sc.path[2].x);
    }

    #[test]
    fn branches_are_lettered_in_chain_order() {
        let l = lib();
        let p = Peptide::parse("AK{PEG4-BrAc}GK{gGlu}C{BrAc}", &l).unwrap();
        let letters: Vec<_> = branch_letters(&p).into_iter().map(|x| x.unwrap_or_default()).collect();
        assert_eq!(letters, ["", "A", "", "B", "C"]);
        let many = Peptide { residues: (0..28).map(|_| Res::std('K')).map(|mut r| { r.branch.push("BrAc".into()); r }).collect(), ..Peptide::default() };
        let l28 = branch_letters(&many);
        assert_eq!((l28[25].as_deref(), l28[26].as_deref(), l28[27].as_deref()), (Some("Z"), Some("AA"), Some("AB")));
    }

    #[test]
    fn only_side_chains_with_chemistry_take_a_branch() {
        let l = lib();
        let p = Peptide::parse("GK(Orn)(Aib)C", &l).unwrap();
        let ok: Vec<bool> = p.residues.iter().map(|r| can_branch(r, &l)).collect();
        assert_eq!(ok, [false, true, true, false, true]);
    }

    #[test]
    fn a_peptide_saves_as_its_text_and_opens_again() {
        let dir = std::env::temp_dir().join(format!("sf-pep-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut ps = Peptides { docs: BTreeMap::new(), next: 1, lib: lib(), lib_warnings: vec![] };
        let text = "NH2-A(Aib)YMWTSSSGK{PEG4-BrAc}GGGGS(aMeLeu)-COOH";
        let id = ps.add("x".into(), None, Peptide::parse(text, &ps.lib).unwrap());
        ps.get_mut(id).unwrap().dirty = true;
        let path = dir.join("pep");
        ps.save(id, &path).unwrap();
        assert!(dir.join("pep.sfpep").exists());
        assert_eq!(std::fs::read_to_string(dir.join("pep.sfpep")).unwrap().trim(), text);
        assert!(!ps.get(id).unwrap().dirty);
        let again = ps.open(&dir.join("pep.sfpep")).unwrap();
        assert_eq!(again, id, "already open: the same tab");
        ps.remove(id);
        let id2 = ps.open(&dir.join("pep.sfpep")).unwrap();
        assert_eq!(ps.get(id2).unwrap().peptide.to_text(), text);
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A peptide's own look is written on a `%look` line of its file and comes back on opening;
    /// one without a look writes no such line.
    #[test]
    fn a_peptides_look_is_saved_in_its_file_and_read_back() {
        let dir = std::env::temp_dir().join(format!("sf_pep_look_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let mut ps = Peptides::default();
        let id = ps.add("x".into(), None, Peptide::parse("AKCT", &ps.lib).unwrap());
        let path = dir.join("look.sfpep");
        ps.save(id, &path).unwrap();
        assert!(!std::fs::read_to_string(&path).unwrap().contains("%look"));
        let look = "[view.peptide]\nfont_size = 22.0\n";
        ps.get_mut(id).unwrap().look = Some(look.into());
        ps.save(id, &path).unwrap();
        ps.remove(id);
        let again = ps.open(&path).unwrap();
        assert_eq!(ps.get(again).unwrap().look.as_deref(), Some(look));
        assert_eq!(ps.get(again).unwrap().peptide.to_text(), "NH2-AKCT-COOH");
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// A file with a residue the library does not have still opens, showing its text and the
    /// error so it can be fixed in the notation box; fixing it reads, and saving works.
    #[test]
    fn a_file_with_a_bad_residue_still_opens_for_fixing() {
        let dir = std::env::temp_dir().join(format!("sf_pep_bad_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("bad.sfpep");
        std::fs::write(&path, "NH2-AK(Nope)T-COOH\n").unwrap();
        let mut ps = Peptides::default();
        let id = ps.open(&path).expect("opens despite the bad residue");
        let d = ps.get(id).unwrap();
        assert!(d.error.is_some());
        assert!(d.text.contains("Nope"));
        let lib = ps.lib.clone();
        let d = ps.get_mut(id).unwrap();
        d.set_text("NH2-AKT-COOH", &lib);
        assert!(d.error.is_none());
        assert_eq!(d.peptide.to_text(), "NH2-AKT-COOH");
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_picture_lays_out_every_piece_without_overlap() {
        let l = lib();
        let p = Peptide::parse("NH2-A-(Aib)-K{PEG4-BrAc}[Ac]-C^1-C^1-COOH", &l).unwrap();
        let ctx = egui::Context::default();
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                let sc = scene(ui, &p, &l, 15.0, None);
                // n-term, 5 residues, 1 mod, 2 branch pieces, c-term, plus.
                assert_eq!(sc.items.len(), 1 + 5 + 1 + 2 + 1 + 1);
                assert_eq!(sc.arcs.len(), 1);
                let row: Vec<_> = sc.items.iter().filter(|i| matches!(i.hit, Hit::NTerm | Hit::Res(_) | Hit::CTerm | Hit::Plus)).collect();
                for w in row.windows(2) {
                    assert!(w[0].rect.max.x < w[1].rect.min.x, "the chain's items sit side by side");
                }
                assert!(sc.size.y > 80.0 && sc.size.x > 200.0);
            });
        });
    }
}
