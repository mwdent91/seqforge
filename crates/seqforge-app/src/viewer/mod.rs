//! Sequence viewer widget. The render engine is a block-aware **Track**
//! abstraction (T2 of the render-track refactor — see `plans/render-tracks.md`):
//! [`track`] holds the `Track` trait + `BlockCtx`/`BlockGeom`/`TrackStack`, the
//! [`tracks`] submodules hold the concrete tracks, and [`translation`] owns the
//! derived reading-frame lanes. This module keeps the widget itself: the staged
//! in-canvas edit state machine, keyboard handling, and the `show` entry point
//! that drives the `TrackStack`.
//!
//! This is a rendering/interaction refactor only — the domain model is untouched
//! (decisions 8/12/13).

mod primer_anneal;
pub(crate) mod residue;
mod track;
mod tracks;
pub(crate) mod numbering;
pub use numbering::{NumberingCache, NumberingMode};
mod translation;

use std::time::Duration;

use egui::{Key, Modifiers, Pos2, Rect, Sense, Stroke, Vec2};
use seqforge_core::{
    Annotations, Buffer, CutSite, CutSiteKey, DeleteIntent, FeatureId, MethylState, Selection,
    Span, Strand, Target, View, ViewId, ViewSelection, ViewerRequest, mutations::apply_splice,
};

#[cfg(test)]
use crate::clipboard::filter_bases as iupac_filter;
use crate::command::{AppCommand, PendingCommand, StagedEdit};
use crate::config::Config;

use primer_anneal::{PrimerAnnealCache, build_primer_anneal_cache};
use track::{
    BlockCtx, FeatureContext, FootprintStrands, Hit, LayoutCache, LayoutKey, Style, TrackStack,
    build_block_layouts, find_hit, open_edit_feature_cmd, screen_to_residue, screen_to_seq, strand_flag,
    y_to_block,
};
use translation::{OrfPromote, TranslationCache, build_translation_cache, codon_extend};

// Re-exports consumed elsewhere in the crate.
pub(crate) use track::greedy_stack;
pub use translation::TranslationDisplay;

/// Cursor blink half-period (ms): the cursor toggles visible/hidden each
/// interval while the viewer has focus.
const BLINK_MS: u64 = 500;

/// A staged in-canvas edit (§6 / ROADMAP decision 10). Armed by keyboard input,
/// previewed, and committed to exactly one `ViewerRequest` on `Enter`. The
/// buffer is never touched until commit, so this is the *only* in-canvas path
/// to a mutation. Clipboard ops (cut/copy/paste), reverse-complement, undo/redo
/// and save are **not** staged — their operands live in `AppState` or they are
/// whole commands, so they post directly (mirroring menu/CLI behavior).
#[derive(Debug, Clone, PartialEq, Eq)]
enum PendingEdit {
    /// Type bases at a cursor; `staged` accumulates the typed IUPAC text.
    Insert { pos: usize, staged: String },
    /// Type bases over a range selection (replaces it on commit).
    Replace {
        start: usize,
        end: usize,
        staged: String,
    },
    /// Backspace/Delete over a selection, or extended ±1 at a cursor.
    Delete { start: usize, end: usize },
    /// ⌘X over a selection. Buffer effect is identical to `Delete` (same
    /// red-struck preview); commit additionally copies the bases to the
    /// clipboard. A distinct variant only so commit lowers to `Cut`, not
    /// `Delete`.
    Cut { start: usize, end: usize },
    /// ⌘V at a cursor / selection start. Buffer effect is identical to an
    /// `Insert` of the clipboard contents (same green-added preview); the
    /// staged bytes come from the clipboard (passed into the preview build),
    /// not from typing, so this variant carries only the position.
    Paste { pos: usize, end: usize },
}

impl PendingEdit {
    /// Lower to the matching `ViewerRequest`, or `None` if there is nothing to
    /// commit yet (empty staged text, or a zero-width delete).
    fn to_request(&self, view: ViewId) -> Option<ViewerRequest> {
        match self {
            PendingEdit::Insert { pos, staged } => {
                (!staged.is_empty()).then(|| ViewerRequest::Insert {
                    pos: *pos,
                    bases: staged.clone(),
                    target: Target::view(view),
                })
            }
            PendingEdit::Replace { start, end, staged } => {
                (!staged.is_empty()).then(|| ViewerRequest::Replace {
                    start: *start,
                    end: *end,
                    bases: staged.clone(),
                    target: Target::view(view),
                })
            }
            PendingEdit::Delete { start, end } => (start < end).then_some(ViewerRequest::Delete {
                start: *start,
                end: *end,
                target: Target::view(view),
            }),
            PendingEdit::Cut { start, end } => (start < end).then_some(ViewerRequest::Cut {
                start: *start,
                end: *end,
                target: Target::view(view),
            }),
            PendingEdit::Paste { pos, end } => Some(ViewerRequest::Paste {
                pos: *pos,
                end: (*end > *pos).then_some(*end),
                target: Target::view(view),
            }),
        }
    }
}

/// Memoized speculative render of the staged edit (Phase 13.6 — realized diff
/// preview). Built by cloning the committed text + annotations and running the
/// real `apply_splice` for `Insert`/`Replace` (so the preview is *provably
/// identical* to the post-commit state — one code path, zero divergence);
/// `Delete` keeps the committed bytes and marks the region struck in place.
///
/// **Transient render-only artifact:** building it never bumps `buf.version`
/// or touches any `Cache<K,V>` — those stay anchored to the committed buffer.
/// Rebuilt only when the fingerprint (`version`, `pending`) changes — never per
/// frame.
#[derive(Debug)]
struct Preview {
    /// Committed `buffer.version` this was built from (half the fingerprint).
    version: u64,
    /// The pending edit that produced it (the other half of the fingerprint).
    pending: PendingEdit,
    /// Speculative sequence bytes to render (== committed text for `Delete`).
    text: Vec<u8>,
    /// Speculative annotations — features reflowed for `Insert`/`Replace`,
    /// untouched for `Delete` (deletions mark in place until commit).
    annotations: Annotations,
    /// `[start, end)` columns of newly added bases (green wash), in render
    /// (preview) coordinates.
    added: Option<(usize, usize)>,
    /// `[start, end)` columns being removed, kept visible + struck (red), in
    /// render coordinates (committed == render for `Delete`).
    deleted: Option<(usize, usize)>,
}

impl Preview {
    /// Build the speculative preview for `pending` over the committed buffer.
    /// `clipboard` supplies the bytes for a staged `Paste` (ignored otherwise).
    fn build(
        buffer: &Buffer,
        annotations: &Annotations,
        pending: &PendingEdit,
        clipboard: Option<&[u8]>,
    ) -> Preview {
        let version = buffer.version;
        // Clone the committed state and run the *real* mutation primitive so
        // the preview can never diverge from what commit produces.
        let mut buf = buffer.clone();
        let mut ann = annotations.clone();
        let seq_len = buffer.text.len();
        let (added, deleted) = match pending {
            PendingEdit::Insert { pos, staged } => {
                // Clamp so a stale caret (e.g. post-undo before rehome) cannot
                // trip apply_splice's debug_assert in the preview path.
                let pos = (*pos).min(seq_len);
                let bytes = staged.as_bytes();
                apply_splice(&mut buf, &mut ann, pos..pos, bytes);
                (Some((pos, pos + bytes.len())), None)
            }
            PendingEdit::Replace { start, end, staged } => {
                let start = (*start).min(seq_len);
                let end = (*end).min(seq_len).max(start);
                let bytes = staged.as_bytes();
                apply_splice(&mut buf, &mut ann, start..end, bytes);
                (Some((start, start + bytes.len())), None)
            }
            // Delete / Cut keep the committed bytes (no virtual buffer): the
            // range is rendered struck-through in place so the user verifies
            // what's leaving. Commit removes it (Cut also copies it first).
            PendingEdit::Delete { start, end } | PendingEdit::Cut { start, end } => {
                let start = (*start).min(seq_len);
                let end = (*end).min(seq_len).max(start);
                (None, Some((start, end)))
            }
            // Paste materializes like an Insert of the clipboard bytes.
            PendingEdit::Paste { pos, end } => {
                // The clipboard replaces the selection it is pasted over, like typing does.
                let pos = (*pos).min(seq_len);
                let end = (*end).min(seq_len).max(pos);
                let bytes = clipboard.unwrap_or_default();
                apply_splice(&mut buf, &mut ann, pos..end, bytes);
                (Some((pos, pos + bytes.len())), None)
            }
        };
        Preview {
            version,
            pending: pending.clone(),
            text: buf.text,
            annotations: ann,
            added,
            deleted,
        }
    }
}

/// Fold one frame's typed bases + backspace/forward-delete counts into the
/// staged edit. **Pure** (no egui) so the staging state machine is unit-tested
/// directly. `range`/`cursor` are the current selection operands; `seq_len`
/// bounds a forward-delete. Typing extends an operand edit or arms one;
/// Backspace trims staged text, else arms/extends a Delete leftward; forward
/// Delete arms/extends rightward. Leaves `pending` `None` if nothing armed.
fn stage_input(
    pending: &mut Option<PendingEdit>,
    bases: &str,
    backspaces: usize,
    del_fwds: usize,
    range: Option<(usize, usize)>,
    cursor: Option<usize>,
    seq_len: usize,
) {
    // 1 · Typed bases extend or arm an operand edit.
    if !bases.is_empty() {
        match pending {
            Some(PendingEdit::Insert { staged, .. })
            | Some(PendingEdit::Replace { staged, .. }) => staged.push_str(bases),
            _ => {
                *pending = match range {
                    Some((start, end)) => Some(PendingEdit::Replace {
                        start,
                        end,
                        staged: bases.to_string(),
                    }),
                    None => cursor.map(|pos| PendingEdit::Insert {
                        pos,
                        staged: bases.to_string(),
                    }),
                };
            }
        }
    }

    // 2 · Backspace trims a staged operand, else arms/extends a Delete left.
    for _ in 0..backspaces {
        match pending {
            Some(PendingEdit::Insert { staged, .. })
            | Some(PendingEdit::Replace { staged, .. })
                if !staged.is_empty() =>
            {
                staged.pop();
            }
            Some(PendingEdit::Delete { start, .. }) | Some(PendingEdit::Cut { start, .. })
                if *start > 0 =>
            {
                *start -= 1
            }
            Some(PendingEdit::Delete { .. }) | Some(PendingEdit::Cut { .. }) => {} // at 0
            _ => {
                *pending = match range {
                    Some((start, end)) => Some(PendingEdit::Delete { start, end }),
                    None => cursor.filter(|&p| p > 0).map(|p| PendingEdit::Delete {
                        start: p - 1,
                        end: p,
                    }),
                };
            }
        }
    }

    // 3 · Forward delete arms/extends a Delete right.
    for _ in 0..del_fwds {
        match pending {
            Some(PendingEdit::Delete { end, .. }) | Some(PendingEdit::Cut { end, .. })
                if *end < seq_len =>
            {
                *end += 1
            }
            Some(PendingEdit::Delete { .. }) | Some(PendingEdit::Cut { .. }) => {}
            _ => {
                *pending = match range {
                    Some((start, end)) => Some(PendingEdit::Delete { start, end }),
                    None => cursor
                        .filter(|&p| p < seq_len)
                        .map(|p| PendingEdit::Delete {
                            start: p,
                            end: p + 1,
                        }),
                };
            }
        }
    }

    // Drop an operand edit whose staged text was fully trimmed away.
    if let Some(PendingEdit::Insert { staged, .. }) | Some(PendingEdit::Replace { staged, .. }) =
        pending
    {
        if staged.is_empty() {
            *pending = None;
        }
    }
}

/// Apply a signed arrow-key step to the selection focus, clamped to the valid
/// cursor range `0..=seq_len` (the upper bound is the insert-at-end position).
/// Pure, so the navigation math is unit-tested without egui.
fn move_focus(base: usize, delta: isize, seq_len: usize) -> usize {
    base.saturating_add_signed(delta).min(seq_len)
}

/// Read this frame's keyboard input on the focused viewer and drive the staged
/// `PendingEdit`. In-canvas edits stage (commit on `Enter`, cancel on `Esc`):
/// typing, Backspace/Delete, **⌘X (Cut)** and **⌘V (Paste)** all arm a staged
/// edit previewed before commit. ⌘C (Copy, read-only) and undo / redo / save
/// post directly — they have no "after" state to preview. Paste reconciles the
/// OS clipboard (via `clipboard`) before arming. Never mutates the buffer or
/// `view.selection`.
fn handle_keyboard(
    pending: &mut Option<PendingEdit>,
    ui: &egui::Ui,
    view: &View,
    buffer: &Buffer,
    line_width: usize,
    clipboard: &mut crate::clipboard::ClipboardState,
    cmds: &mut Vec<PendingCommand>,
) {
    let seq_len = buffer.text.len();
    let circular = buffer.is_circular();
    let vid = view.id;
    let sel = view.selection.text_range();
    // A selection through the origin has no single range to edit (see `Selection::linear_range`).
    let range = sel.and_then(|s| s.linear_range());
    let cursor = match sel {
        Some(s) if s.is_cursor() => Some(s.focus),
        _ => None,
    };
    let post = |cmds: &mut Vec<PendingCommand>, cmd: AppCommand| cmds.push((cmd, None));
    let post_req = |cmds: &mut Vec<PendingCommand>, req: ViewerRequest| {
        cmds.push((AppCommand::Viewer(req), None))
    };

    // ── Commit / cancel ──
    if ui.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Enter)) {
        if let Some(req) = pending.take().and_then(|pe| pe.to_request(vid)) {
            post_req(cmds, req);
        }
        return;
    }
    if ui.input_mut(|i| i.consume_key(Modifiers::NONE, Key::Escape)) {
        *pending = None;
        return;
    }

    // ── Delete on a selected object → delete the OBJECT, not the sequence ──
    // A feature/primer object-selection reinterprets Delete/Backspace as *object*
    // deletion, routed to the Inspector's two-step confirm. `delete_intent`
    // centralizes the dispatch (a new selectable noun is compiler-forced into this
    // match). Only when nothing is staged, so typing-then-backspace still edits the
    // sequence. `consume_key` stops the later staging loop from also counting it.
    // (SnapGene/Benchling convention.) A primer is a reagent (not sequence), so
    // Delete never edits bases there.
    if pending.is_none() {
        let obj_delete = match view.selection.delete_intent() {
            DeleteIntent::Feature(id) => Some(AppCommand::EditFeatureInInspector {
                id,
                arm_delete: true,
            }),
            DeleteIntent::Primer(id) => Some(AppCommand::EditPrimerInInspector {
                id,
                arm_delete: true,
            }),
            DeleteIntent::Sequence => None,
        };
        if let Some(cmd) = obj_delete {
            let del = ui.input_mut(|i| {
                i.consume_key(Modifiers::NONE, Key::Delete)
                    || i.consume_key(Modifiers::NONE, Key::Backspace)
            });
            if del {
                post(cmds, cmd);
                return;
            }
        }
    }

    // ── Arrow-key cursor navigation ───────────────────────────────────────
    // Left/Right move one base, Up/Down one line; Shift extends the selection
    // (anchor fixed, focus moves), else collapse to a cursor. Consumed so the
    // enclosing ScrollArea doesn't also scroll on them. An arrow cancels any
    // active stage — same consistency guard as a click / focus loss.
    let arrow = [
        (Key::ArrowLeft, -1isize),
        (Key::ArrowRight, 1),
        (Key::ArrowUp, -(line_width as isize)),
        (Key::ArrowDown, line_width as isize),
    ]
    .into_iter()
    .find_map(|(key, delta)| {
        if ui.input_mut(|i| i.consume_key(Modifiers::SHIFT, key)) {
            Some((delta, true))
        } else if ui.input_mut(|i| i.consume_key(Modifiers::NONE, key)) {
            Some((delta, false))
        } else {
            None
        }
    });
    if let Some((delta, extend)) = arrow {
        // `delta == 0` only for Up/Down before the first layout sets line_width;
        // consume the key but don't move.
        // Circular wrap-nav is mod `seq_len`; an empty buffer has no origin to
        // wrap around, so fall back to the clamping (linear) path there.
        let circular = circular && seq_len > 0;
        if delta != 0 {
            let base = sel.map_or(0, |s| s.focus);
            let anchor = sel.map_or(base, |s| s.anchor);
            let new_sel = if extend && circular {
                // Circular shift-extend: focus steps mod L, `wrap` toggles at the
                // origin, so the selection grows *through* position 0 (plans/span.md).
                sel.unwrap_or(Selection::cursor(base))
                    .move_focus_circular(delta, seq_len)
            } else if extend {
                Selection {
                    anchor,
                    focus: move_focus(base, delta, seq_len),
                    wrap: false,
                }
            } else if circular {
                // Plain circular nav wraps the cursor mod L rather than clamping.
                Selection::cursor((base as isize + delta).rem_euclid(seq_len as isize) as usize)
            } else {
                Selection::cursor(move_focus(base, delta, seq_len))
            };
            *pending = None;
            // Caret-follow scrolls when focus leaves the viewport; canvas
            // clicks use Select (never scrolls).
            cmds.push((AppCommand::MoveCaret(new_sel), None));
        }
        return;
    }

    // ── Direct-post ops (cancel any staging first) ──
    let cmd = Modifiers::COMMAND;
    let cmd_shift = Modifiers::COMMAND | Modifiers::SHIFT;
    let mut direct: Option<AppCommand> = None;
    // Save / Save-As (⌘S / ⇧⌘S) are handled app-level in the KEYMAP so they
    // fire regardless of which pane holds focus (Phase 15 B3).
    if ui.input_mut(|i| i.consume_key(cmd, Key::Z)) {
        direct = Some(AppCommand::Viewer(ViewerRequest::Undo {
            target: Target::view(vid),
        }));
    } else if ui.input_mut(|i| i.consume_key(cmd_shift, Key::Z))
        || ui.input_mut(|i| i.consume_key(cmd, Key::Y))
    {
        direct = Some(AppCommand::Viewer(ViewerRequest::Redo {
            target: Target::view(vid),
        }));
    }
    // Select All (Ctrl/⌘+A) — whole sequence as one range.
    if direct.is_none() && ui.input_mut(|i| i.consume_key(cmd, Key::A)) {
        direct = Some(AppCommand::SelectAll);
    }
    if let Some(c) = direct {
        *pending = None;
        post(cmds, c);
        return;
    }

    // ── Clipboard ops (⌘X / ⌘C / ⌘V) ──────────────────────────────────────
    // eframe translates the platform clipboard shortcuts into *semantic*
    // events (`Event::Cut` / `Copy` / `Paste`), NOT `Key::X/C/V` + modifier,
    // so `consume_key` silently misses them. Detect the semantic events (with
    // a raw-key fallback for backends that deliver them as keys). ⌘C copies
    // immediately (read-only, nothing to preview); ⌘X / ⌘V stage a Cut / Paste
    // previewed before commit — both lower to the same Cut/Paste the menu/CLI
    // post.
    let (mut want_cut, mut want_copy, mut want_paste) = (false, false, false);
    let mut paste_hint: Option<String> = None;
    ui.input(|i| {
        for ev in &i.events {
            match ev {
                egui::Event::Cut => want_cut = true,
                egui::Event::Copy => want_copy = true,
                egui::Event::Paste(s) => {
                    want_paste = true;
                    paste_hint = Some(s.clone());
                }
                _ => {}
            }
        }
    });
    // The platform turns Ctrl+C, Ctrl+Shift+C and Ctrl+Alt+C alike into a copy event, so the
    // modifiers held say which copy it is: plain copies the selection (the 5' strand of DNA,
    // the residues of a protein), with Shift its amino acids, with Alt its 3' strand.
    let held = ui.input(|i| i.modifiers);
    want_cut |= ui.input_mut(|i| i.consume_key(cmd, Key::X));
    if !held.shift && !held.alt {
        want_copy |= ui.input_mut(|i| i.consume_key(cmd, Key::C));
    }
    want_paste |= ui.input_mut(|i| i.consume_key(cmd, Key::V));

    if want_copy && (held.shift || held.alt) {
        // The translation and the other strand are DNA things; a protein has neither.
        if !buffer.molecule.is_protein() {
            post(
                cmds,
                if held.alt {
                    AppCommand::CopySelectionBottomStrand
                } else {
                    AppCommand::CopySelectionAminoAcids
                },
            );
        }
        return;
    }
    if want_copy {
        // Read-only — leaves any in-progress stage untouched.
        if let Some((start, end)) = range {
            post_req(
                cmds,
                ViewerRequest::Copy {
                    start,
                    end,
                    reverse: false,
                    target: Target::view(vid),
                },
            );
        } else if view.selection.selected_primer().is_some() {
            // A selected primer carries no template range post-1.5e; ⌘C copies the
            // authored oligo (5'→3', tail incl.). `apply_copy` keys off
            // `selected_primer` when the range is a bare cursor, so a zero range
            // suffices as the trigger (the object-vs-range invariant guarantees no
            // conflicting text selection).
            post_req(
                cmds,
                ViewerRequest::Copy {
                    start: 0,
                    end: 0,
                    reverse: false,
                    target: Target::view(vid),
                },
            );
        }
        return;
    }
    if want_cut {
        if let Some((start, end)) = range {
            *pending = Some(PendingEdit::Cut { start, end });
        }
        return;
    }
    if want_paste {
        // OS-authoritative: reconcile (prefer Event::Paste text as the plain
        // hint) then arm only if there is something to paste.
        clipboard.target = buffer.molecule;
        crate::clipboard::sync_with_plain_hint(clipboard, paste_hint.as_deref());
        if let Some((pos, end)) = cursor.map(|c| (c, c)).or(range) {
            if !clipboard.is_empty() {
                *pending = Some(PendingEdit::Paste { pos, end });
            }
        }
        return;
    }

    // ── Staging: typed bases + backspace / forward-delete ──
    let cmd_held = ui.input(|i| i.modifiers.command);
    let events = ui.input(|i| i.events.clone());
    let mut typed = String::new();
    let mut backspaces = 0usize;
    let mut del_fwds = 0usize;
    for ev in &events {
        match ev {
            egui::Event::Text(t) if !cmd_held => typed.push_str(t),
            egui::Event::Key {
                key: Key::Backspace,
                pressed: true,
                modifiers,
                ..
            } if !modifiers.command => backspaces += 1,
            egui::Event::Key {
                key: Key::Delete,
                pressed: true,
                modifiers,
                ..
            } if !modifiers.command => del_fwds += 1,
            _ => {}
        }
    }
    let bases = seqforge_session::bases::filter_sequence(buffer.molecule, &typed);
    stage_input(
        pending, &bases, backspaces, del_fwds, range, cursor, seq_len,
    );
}

// ── Widget state ──────────────────────────────────────────────────────────────

/// Which primer overlays the map shows — the Inspector Primers-tab header
/// toggles. Per-view transient display state, like [`TranslationDisplay`];
/// toggled through `AppCommand::SetPrimerDisplay`. Not persisted.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct PrimerDisplay {
    /// Draw the primer arrow tracks at all.
    pub show: bool,
    /// Show per-base letters inside the arrow (Benchling "Primer bases"); when
    /// false the primer renders as an arrow outline + head only.
    pub bases: bool,
}

impl Default for PrimerDisplay {
    fn default() -> Self {
        Self {
            show: true,
            bases: true,
        }
    }
}

/// Which features the map draws — the features-track analogue of
/// [`PrimerDisplay`] / `active_enzymes`. Per-view, **session-scoped** (not
/// persisted), toggled via `AppCommand::SetFeatureVisibility`.
///
/// The GenBank `source` feature is hidden by default: it's a whole-molecule
/// metadata record (`/organism`, `/mol_type`, …), not a biological annotation,
/// so it only clutters the map as a full-width bar — but it stays in the model +
/// inspector and can be toggled back on. Hiding is layered: a master `show_all`
/// (all/none), a set of hidden **kinds** (stable across reload — this is where
/// `source` lives), and a set of individually hidden **ids** (session-scoped, so
/// they reset on reload, consistent with id re-minting — decision 12).
#[derive(Debug, Clone, PartialEq)]
pub struct FeatureVisibility {
    pub show_all: bool,
    /// Feature-kind keys (`source`, …) hidden on the map.
    pub hidden_kinds: std::collections::HashSet<String>,
    pub hidden_ids: std::collections::HashSet<FeatureId>,
}

impl Default for FeatureVisibility {
    fn default() -> Self {
        Self {
            show_all: true,
            hidden_kinds: std::iter::once("source".to_string()).collect(),
            hidden_ids: std::collections::HashSet::new(),
        }
    }
}

impl FeatureVisibility {
    /// Whether a feature of this kind (`raw_kind`) and `id` is drawn on the map.
    pub fn visible(&self, raw_kind: &str, id: FeatureId) -> bool {
        self.show_all && !self.hidden_kinds.contains(raw_kind) && !self.hidden_ids.contains(&id)
    }
}

/// Per-view render caches for the sequence viewer, keyed by `ViewId`.
///
/// This lives on `AppState`, **not** on `Workspace`: a `SequenceView` holds
/// egui geometry, and `Workspace` is otherwise headless session state the CLI
/// drives with no renderer in scope (ROADMAP decision 27). Keying by `ViewId`
/// rather than `BufferId` keeps two views of one buffer independent — e.g.
/// divergent feature-row stacking once zoom levels differ.
///
/// Entries are minted on demand, so a view that never paints costs nothing;
/// [`SeqViewCache::retain_open`] drops the caches of views that have closed.
#[derive(Debug, Default)]
pub struct SeqViewCache {
    views: std::collections::HashMap<ViewId, SequenceView>,
    /// Translation toggles a freshly minted view starts with (from settings).
    default_translation: TranslationDisplay,
    /// The numbering a freshly minted protein view starts with (from settings).
    default_numbering: NumberingMode,
}

impl SequenceView {
    /// How many residues the last layout put on a line (0 before the first layout).
    pub(crate) fn line_width(&self) -> usize {
        self.last_line_width
    }
}

impl SeqViewCache {
    /// Set the translation toggles new views start with. Existing views keep
    /// their own.
    pub fn set_default_translation(&mut self, display: TranslationDisplay) {
        self.default_translation = display;
    }

    /// Set the antibody numbering new views start with.
    pub fn set_default_numbering(&mut self, mode: NumberingMode) {
        self.default_numbering = mode;
    }

    /// The cache for `id`, read-only. `None` when the view has never painted.
    pub fn get(&self, id: ViewId) -> Option<&SequenceView> {
        self.views.get(&id)
    }

    /// The cache for `id`, creating an empty one if this is its first paint.
    pub fn get_or_default(&mut self, id: ViewId) -> &mut SequenceView {
        let default = &self.default_translation;
        let numbering = self.default_numbering;
        self.views.entry(id).or_insert_with(|| SequenceView {
            translation: default.clone(),
            numbering,
            ..Default::default()
        })
    }

    /// Drop caches whose view is gone. Cheap; call after closing a view.
    pub fn retain_open(&mut self, ws: &seqforge_session::Workspace) {
        self.views.retain(|id, _| ws.view(*id).is_some());
    }
}

/// Per-document state for the sequence viewer widget.
#[derive(Debug, Default)]
pub struct SequenceView {
    drag_start: Option<usize>,
    /// In-canvas staged edit (§6 / ROADMAP decision 10). `None` when not
    /// editing. The buffer is never touched until this commits on `Enter`.
    pending: Option<PendingEdit>,
    /// Memoized realized-diff preview (Phase 13.6), rebuilt only when
    /// `pending` (or the committed version) changes. `None` when not staging.
    preview: Option<Preview>,
    /// Wrap width (bases per line) from the previous frame's layout. Arrow-key
    /// Up/Down navigation needs it, but `line_width` is computed *after*
    /// `handle_keyboard` runs, so we read last frame's value. Only changes on
    /// resize, so the one-frame lag is invisible; `0` until the first layout.
    last_line_width: usize,
    /// The feature under the pointer at the last right-click, captured so the
    /// context menu (Rename / Remove / Translate) can act on a stable
    /// `FeatureId` while the menu is open. `None` when the last secondary click
    /// missed every annotation bar (the sequence / ORF menu is shown instead).
    context_feature: Option<FeatureContext>,
    /// The ORF under the pointer at the last right-click in a frame lane (when no
    /// feature was hit), enabling "Annotate ORF as CDS feature".
    context_orf: Option<OrfPromote>,
    /// Sequence index under the pointer at the last right-click (when no feature
    /// / ORF was hit). Drives Paste position and Set Origin on the sequence
    /// context menu. Falls back to the caret when the click missed the sequence
    /// row. `None` until the first sequence right-click.
    context_seq_pos: Option<usize>,
    /// Which in-canvas translation lanes are shown (Translations menu). Transient
    /// per-view state (like the active enzyme set), toggled through `AppCommand`.
    pub translation: TranslationDisplay,
    /// Which primer overlays the map shows (Inspector Primers header toggles).
    pub primer_display: PrimerDisplay,
    /// Stop drawing the enzyme cut sites (the chosen enzymes stay chosen, so
    /// showing them again is instant). Per-view, session-scoped.
    pub cut_sites_hidden: bool,
    /// The translation layers as they were when "Show translations" was switched
    /// off, so switching it on again restores exactly those.
    translation_stash: Option<TranslationDisplay>,
    /// Which features the map draws (Inspector Features header + per-row toggles).
    /// `source` hidden by default. See [`FeatureVisibility`].
    pub feature_visibility: FeatureVisibility,
    /// Memoized translation lanes, rebuilt only when `(buffer.version, translation)`
    /// changes — never per frame. `None` when no lanes are shown.
    translation_cache: Option<TranslationCache>,
    /// Memoized primer attachment-state (find + classify), rebuilt only when
    /// `buffer.version` changes. `None` while staging (derived overlays suppressed).
    primer_anneal_cache: Option<PrimerAnnealCache>,
    /// Memoized per-block layout (T4 perf), rebuilt only when its fingerprint
    /// (`buffer.version`, wrap width, layout dims, cut-site set, translation
    /// display) changes — not per frame. Bypassed while staging (the preview
    /// buffer differs each keystroke); `None` until the first non-staging frame.
    layout_cache: Option<LayoutCache>,
    /// The codon a translation selection is anchored to (forward nt range),
    /// set when a residue is clicked. Shift-clicking another residue keeps this
    /// whole codon selected in *either* direction — the two nt indices in
    /// `Selection` can't disambiguate which codon the anchor belongs to once
    /// the range is extended past a codon boundary. Cleared on any non-codon
    /// selection. See the shift-click handler below.
    translation_anchor: Option<std::ops::Range<usize>>,
    /// The antibody numbering drawn over a protein's residues (`display --numbering`).
    pub numbering: NumberingMode,
    /// The numbering of the document, worked out on a thread while it is on: the answer for the
    /// version the key names, so the labels line up with the residues only when it is fresh.
    numbering_bg: crate::background::Latest<(u64, NumberingMode, u64), std::sync::Arc<NumberingCache>>,
}

/// The range a double-click on a translated residue selects: the ORF run it sits in
/// (`orf`), else the translated feature that covers it, else everything its reading
/// frame lane translates (`lane`), else just its codon.
/// `translated` are the spans of the features whose translation is on screen.
fn whole_translation(
    codon: &std::ops::Range<usize>,
    orf: Option<(usize, usize)>,
    translated: &[Span],
    lane: Option<(usize, usize)>,
) -> (usize, usize) {
    orf.or_else(|| {
        translated
            .iter()
            .find(|sp| sp.start <= codon.start && codon.end <= sp.start + sp.len)
            .map(|sp| (sp.start, sp.start + sp.len))
    })
    .or(lane)
    .unwrap_or((codon.start, codon.end))
}

impl SequenceView {
    /// Whether the enzyme cut sites are drawn.
    pub fn show_cut_sites(&self) -> bool {
        !self.cut_sites_hidden
    }

    /// Show or hide every translation layer at once. Hiding remembers the layers
    /// (and keeps the ORF options); showing restores them, or — when there is
    /// nothing remembered — turns on the CDS translations.
    ///
    /// `shown` is whether any translation is drawn now ([`TranslationDisplay::is_visible`]):
    /// a view with "CDS translations" on but no CDS counts as off, so showing turns on
    /// whatever there is to show and hiding clears the idle setting.
    pub fn set_translations_visible(&mut self, on: bool, shown: bool) {
        if on == shown {
            return;
        }
        if on {
            let mut restored = self.translation_stash.take().unwrap_or_else(|| {
                let mut d = self.translation.clone();
                d.show_cds = true;
                d
            });
            // Option changes made while hidden (min length, strands…) win.
            restored.orf_min_aa = self.translation.orf_min_aa;
            restored.orf_stop_to_stop = self.translation.orf_stop_to_stop;
            restored.orf_forward_only = self.translation.orf_forward_only;
            restored.show_runon = self.translation.show_runon;
            self.translation = restored;
        } else {
            self.translation_stash = Some(self.translation.clone());
            self.translation.frames = [false; 6];
            self.translation.show_cds = false;
            self.translation.show_orfs = false;
            self.translation.features.clear();
        }
    }

    // ── Stage a destructive edit from outside the canvas (Edit menu) ──────
    // These arm the same `PendingEdit` an in-canvas keystroke would, so a menu
    // Cut/Delete/Paste previews before commit instead of mutating immediately.
    // The caller (`edit::apply_stage_edit`) also focuses the pane so the stage
    // survives (unfocus clears `pending`) and Enter commits it. The preview is
    // built next frame in `show` from `self.pending`; Paste reads the clipboard
    // passed into `show`.

    /// Arm a staged Cut over `[start, end)` (no-op for an empty range).
    pub fn stage_cut(&mut self, start: usize, end: usize) {
        self.pending = (start < end).then_some(PendingEdit::Cut { start, end });
    }

    /// Arm a staged Delete over `[start, end)` (no-op for an empty range).
    pub fn stage_delete(&mut self, start: usize, end: usize) {
        self.pending = (start < end).then_some(PendingEdit::Delete { start, end });
    }

    /// Arm a staged Paste at `pos` (clipboard bytes materialize in the preview).
    pub fn stage_paste(&mut self, pos: usize, end: usize) {
        self.pending = Some(PendingEdit::Paste { pos, end });
    }

    /// One-line summary of the staged edit (op + size), or `None` when nothing
    /// is staged. Derived straight from `pending` (+ clipboard length for a
    /// Paste) so the status bar shows it without waiting on a preview rebuild.
    /// Excludes the `⏎ commit · esc cancel` hint — the status bar appends that.
    pub fn staged_summary(&self, clipboard: Option<&[u8]>) -> Option<String> {
        let summary = match self.pending.as_ref()? {
            PendingEdit::Insert { staged, .. } => format!("Insert {} bp", staged.len()),
            PendingEdit::Replace { start, end, staged } => {
                format!("Replace {}→{} bp", end - start, staged.len())
            }
            PendingEdit::Delete { start, end } => format!("Delete {} bp", end - start),
            PendingEdit::Cut { start, end } => format!("Cut {} bp", end - start),
            PendingEdit::Paste { .. } => {
                format!("Paste {} bp", clipboard.map_or(0, <[u8]>::len))
            }
        };
        Some(summary)
    }

    /// Whether an edit is currently staged (armed, awaiting `Enter`/`Esc`).
    /// Test-only for now — the menu-staging applier asserts arming through it.
    #[cfg(test)]
    pub fn is_staging(&self) -> bool {
        self.pending.is_some()
    }

    /// Rebuild the memoized preview iff the fingerprint changed. Keyed on the
    /// committed `version` + the `pending` edit, so it recomputes ~once per
    /// keystroke (when `pending` mutates), never per frame.
    fn refresh_preview(
        &mut self,
        buffer: &Buffer,
        annotations: &Annotations,
        clipboard: Option<&[u8]>,
    ) {
        let Some(pending) = self.pending.clone() else {
            self.preview = None;
            return;
        };
        if let Some(p) = &self.preview {
            if p.version == buffer.version && p.pending == pending {
                return; // fingerprint unchanged — keep the memo.
            }
        }
        self.preview = Some(Preview::build(buffer, annotations, &pending, clipboard));
    }

    /// Render the sequence viewer. Caller must have already resolved an active
    /// view and locked its buffer for read; this widget is inert if there's no
    /// doc — the placeholder rendering lives in `tabs.rs::ui` so this function
    /// can assume a real buffer.
    ///
    /// Selection / feature highlight mutations go through
    /// `AppCommand::SetSelection` / `SelectFeature` (pushed to `cmds`) so the
    /// single-applier invariant from the focus refactor holds.
    //
    // The render engine is the `TrackStack`: one virtualized block loop over
    // the ordered tracks. Interaction (click / drag / context menu) stays here,
    // resolving the unified `Vec<(Rect, Hit)>` the tracks emit.
    #[allow(clippy::too_many_arguments)]
    pub fn show(
        &mut self,
        ui: &mut egui::Ui,
        view: &mut View,
        buffer: &Buffer,
        annotations: &Annotations,
        cmds: &mut Vec<PendingCommand>,
        cfg: &Config,
        focused: bool,
        clipboard: &mut crate::clipboard::ClipboardState,
    ) {
        // ── Drive in-canvas staging from the keyboard, *before* layout ──
        // Editing must run before sizing so the realized diff preview drives
        // block layout this same frame. Focus is the app-level pane focus;
        // losing it abandons an uncommitted stage.
        if focused {
            handle_keyboard(
                &mut self.pending,
                ui,
                view,
                buffer,
                self.last_line_width,
                clipboard,
                cmds,
            );
            ui.ctx()
                .request_repaint_after(Duration::from_millis(BLINK_MS));
        } else {
            self.pending = None;
        }

        // Rebuild the memoized realized-diff preview iff the fingerprint
        // changed, then take it out as an owned local so the render closure can
        // freely mutate `self` without aliasing the borrow.
        self.refresh_preview(buffer, annotations, clipboard.bytes());
        let preview = self.preview.take();
        let staging = preview.is_some();
        // Render source: the speculative preview while staging, else the
        // committed buffer. Derived overlays (cut sites / search) are suppressed
        // while staging — they're anchored to committed coordinates.
        let (seq, render_ann): (&[u8], &Annotations) = match &preview {
            Some(p) => (p.text.as_slice(), &p.annotations),
            None => (buffer.text.as_slice(), annotations),
        };
        let cut_sites: &[CutSite] = if staging || self.cut_sites_hidden {
            &[]
        } else {
            &view.cut_sites
        };
        // Parallel to cut_sites; both suppressed while staging.
        let methyl_states: &[MethylState] = if staging { &[] } else { &view.methyl_states };
        let seq_len = seq.len();

        // Empty buffers still paint one block so the caret at 0 is visible and
        // clickable — same contract as `build_block_layouts` (`.max(1)`).

        // ── Resolve runtime sizing from config ───────────────────────
        let font_size = cfg.settings.font.sequence_size;
        let label_size = cfg.settings.font.label_size;
        let ruler_size = cfg.settings.font.ruler_size;
        let annot_row_h = (label_size + 2.0 * cfg.settings.editor.label_padding)
            .max(cfg.settings.editor.min_annot_row_height);
        let ruler_h = cfg.settings.editor.ruler_height.max(ruler_size + 2.0);
        let block_gap = cfg.settings.editor.block_gap;
        let left_margin_setting = cfg.settings.editor.left_margin;
        let right_margin = cfg.settings.editor.right_margin;
        // Cut-site labels render at `label_size` (same as feature labels).
        let cut_spacing = cfg.settings.editor.cut_site_spacing;
        let cut_label_row_h = label_size + 3.0 + cut_spacing.row_gap();
        let label_overflow = cfg.settings.editor.label_overflow;

        let font_id = egui::FontId::monospace(font_size);
        let small_font = egui::FontId::proportional(label_size);
        let ruler_font = egui::FontId::proportional(ruler_size);

        // Measure char_width from an actual galley so feature bar positions use
        // the same per-character advance that LayoutJob renders.
        let letter_spacing = cfg.settings.font.letter_spacing.clamp(0.0, 8.0);
        let (char_width, char_height, label_char_w) = ui.fonts(|f| {
            let probe = f.layout_no_wrap("A".repeat(64), font_id.clone(), egui::Color32::BLACK);
            let label_probe =
                f.layout_no_wrap("A".repeat(32), small_font.clone(), egui::Color32::BLACK);
            (
                // One base column: the glyph's advance plus the letter spacing
                // (every column-aligned thing — features, ruler, cut sites —
                // shares this one advance; the strands are laid out to match).
                probe.rect.width() / 64.0 + letter_spacing,
                f.row_height(&font_id),
                label_probe.rect.width() / 32.0,
            )
        });
        // The left margin holds the 5'/3' designators, flush against the sequence,
        // so it never shrinks below their width (two letters and a small gap).
        let left_margin = left_margin_setting.max(2.0 * char_width + 4.0);
        // Half-band = letter row + air to the mid-strand rail (layout-first gutter).
        let spine_gap = (cfg.settings.editor.strand_bar_height - char_height).max(4.0)
            + cfg.settings.editor.rail_gap.clamp(0.0, 30.0);
        let strand_h = char_height + spine_gap;

        // Fit the line width to the available pane width.
        let avail = (ui.available_width() - left_margin - right_margin).max(char_width);
        // A fixed "bases per line" wins over fitting the pane.
        let fixed_line = cfg.settings.editor.bases_per_line;
        let line_width = if fixed_line > 0 {
            fixed_line.max(10)
        } else {
            ((avail / char_width) as usize).max(10)
        };
        // `.max(1)` keeps an empty buffer addressable (caret + click) and matches
        // `build_block_layouts` so `n_blocks` and `block_layouts.len()` agree.
        let n_blocks = seq_len.div_ceil(line_width).max(1);
        self.last_line_width = line_width;

        // ── Translation lanes (memoized on version + display) ────────────
        // Suppressed while staging (like cut sites / search).
        let show_trans = self.translation.is_active() && !staging && !buffer.molecule.is_protein();
        let mut trans_cache = self.translation_cache.take();
        // Which kinds translate comes from the feature-kinds table. Kept on the
        // display itself so a change of table (like any other toggle) is what
        // makes the cache stale — and nothing else does.
        let translating = cfg.theme.kinds.translating_keys();
        if *self.translation.translatable != translating {
            self.translation.translatable = std::sync::Arc::new(translating);
        }
        if show_trans {
            let stale = trans_cache
                .as_ref()
                .is_none_or(|c| c.version != buffer.version || c.display != self.translation);
            if stale {
                trans_cache = Some(build_translation_cache(
                    buffer.text.as_slice(),
                    annotations,
                    buffer.version,
                    self.translation.clone(),
                    buffer.is_circular(),
                ));
            }
        } else {
            trans_cache = None;
        }
        let aa_row_h = char_height;
        // Only the global frame lanes form the position-owned band; per-feature
        // CDS translations ride under their own bar (Features track, T3).
        let frame_band_rows = trans_cache.as_ref().map_or(0, |c| c.frame_band_rows());
        let track_gap = cfg.settings.editor.track_spacing.px();
        let trans_band_h = frame_band_rows as f32 * (aa_row_h + track_gap);

        // ── Primer attachment-state (memoized on version) ─────────────────
        // Suppressed while staging (like cut sites / search / translation).
        let mut primer_anneal_cache = self.primer_anneal_cache.take();
        if !staging {
            let stale = primer_anneal_cache
                .as_ref()
                .is_none_or(|c| c.version != buffer.version);
            if stale {
                let primer_refs: Vec<_> = render_ann.primers().collect();
                primer_anneal_cache = Some(build_primer_anneal_cache(
                    seq,
                    &primer_refs,
                    buffer.is_circular(),
                    buffer.version,
                ));
            }
        } else {
            primer_anneal_cache = None;
        }
        let primer_states: &[seqforge_bio::PrimerAttachment] = primer_anneal_cache
            .as_ref()
            .map(|c| c.attachments.as_slice())
            .unwrap_or(&[]);

        // ── Antibody numbering (worked out on a thread, per version) ──────
        // Off while staging: the numbers belong to the committed sequence. Numbering a protein
        // takes tens to hundreds of milliseconds, so it never runs in a frame: the band is
        // drawn once the answer for this version arrives (the old labels would sit on the wrong
        // residues after an edit), and the band's room is kept meanwhile.
        let protein = buffer.molecule.is_protein();
        let numbering_on = protein && self.numbering != NumberingMode::Off && !staging;
        let numbering_cache: Option<std::sync::Arc<NumberingCache>> = if numbering_on {
            let key = (buffer.version, self.numbering, seqforge_bio::constant_references_id());
            self.numbering_bg.update(key, || {
                let (text, mode, version) = (buffer.text.clone(), self.numbering, buffer.version);
                Box::new(move || std::sync::Arc::new(NumberingCache::build(&text, mode, version)))
            });
            if self.numbering_bg.busy() {
                ui.ctx().request_repaint_after(Duration::from_millis(40));
            }
            self.numbering_bg
                .current()
                .filter(|c| c.version == buffer.version && c.mode == self.numbering)
                .cloned()
        } else {
            self.numbering_bg.clear();
            None
        };
        let numbering_h = if numbering_on {
            numbering::band_height(ruler_size)
        } else {
            0.0
        };

        // Shared per-frame render style (sizing + fonts + colors).
        let style = Style {
            char_width,
            letter_spacing,
            char_height,
            label_char_w,
            ruler_h: ruler_h
                + if buffer.molecule.is_protein() {
                    tracks::ruler::PROTEIN_GAP
                } else {
                    0.0
                },
            strand_h,
            annot_row_h,
            cut_label_row_h,
            aa_row_h,
            track_gap,
            cut_min_leader: cut_spacing.min_leader(),
            // Primer arrows show the oligo's bases (match/mismatch), so the row
            // must fit a monospace glyph — size it to the sequence row height.
            primer_row_h: char_height,
            block_gap,
            protein: buffer.molecule.is_protein(),
            numbering_h,
            numbering_regions: cfg.settings.protein.numbering.show_regions,
            numbering_colours: {
                let u = &cfg.theme.ui;
                numbering::NumberingColours {
                    text: u.numbering_text.map_or(u.ruler_text.0, |c| c.0),
                    framework: u
                        .numbering_framework
                        .map_or(u.ruler_text.0.gamma_multiply(0.45), |c| c.0),
                    cdr: [u.numbering_cdr1.0, u.numbering_cdr2.0, u.numbering_cdr3.0],
                    constant: [
                        u.numbering_constant_1.0,
                        u.numbering_constant_2.0,
                        u.numbering_constant_3.0,
                        u.numbering_constant_4.0,
                    ],
                }
            },
            residue_palette: residue::ResiduePalette::new(
                &cfg.settings.protein,
                cfg.theme.translation.stop.0,
                ui.visuals().text_color().gamma_multiply(0.4),
                ui.visuals().dark_mode,
            ),
            min_above_sequence: cfg.settings.editor.min_above_sequence,
            line_width,
            label_overflow,
            font_id: font_id.clone(),
            small_font: small_font.clone(),
            ruler_font: ruler_font.clone(),
            text_color: ui.visuals().text_color(),
            selection_color: cfg.theme.ui.selection.0,
            hover_wash: cfg.theme.ui.hover_wash.0,
            cursor_color: cfg.theme.ui.cursor.0,
            cut_site_color: cfg.theme.ui.cut_site.0,
            cut_label_color: cfg.theme.cut_label_color(),
            cut_hover_color: cfg.theme.cut_hover_color(),
            label_text_light: cfg.theme.ui.label_text.0,
            label_text_dark: cfg.theme.ui.label_text_alt.0,
            ruler_text: cfg.theme.ui.ruler_text.0,
            strand_rail_color: cfg.theme.ui.strand_rail.map(|c| c.0),
            strand_label_color: cfg.theme.ui.strand_label.map(|c| c.0),
            aa_stop: cfg.theme.translation.stop.0,
            aa_start: cfg.theme.translation.start.0,
            orf_forward: cfg.theme.translation.orf_forward.0,
            orf_reverse: cfg.theme.translation.orf_reverse.0,
            aa_text: cfg.theme.translation.text.map(|c| c.0),
            primer_mismatch: cfg.theme.ui.mismatch.0,
            diff_add_bg: cfg.theme.diff.add_bg.0,
            diff_del_bg: cfg.theme.diff.del_bg.0,
            diff_del_line: cfg.theme.diff.del_line.0,
        };

        // Per-block layout: each block sizes itself to the items it contains
        // (feature rows grow to fit a translated feature's CDS sub-row).
        //
        // Memoized (T4): `build_block_layouts` is O(blocks × features), so it is
        // rebuilt only when the fingerprint changes — not every repaint. While
        // staging, the preview buffer differs each keystroke and the committed
        // memo must survive (staging may cancel), so compute fresh into a local
        // and leave `layout_cache` untouched.
        let feature_visibility = self.feature_visibility.clone();
        let mut layout_cache = self.layout_cache.take();
        let staging_layout: Option<(Vec<_>, Vec<f32>)> = if staging {
            Some(build_block_layouts(
                render_ann,
                cut_sites,
                seq_len,
                &style,
                &feature_visibility,
                trans_band_h,
                trans_cache.as_ref(),
            ))
        } else {
            let key = LayoutKey::new(
                buffer.version,
                seq_len,
                &style,
                cut_sites,
                &self.translation,
                &feature_visibility,
            );
            if layout_cache.as_ref().is_none_or(|c| c.key != key) {
                let (layouts, offsets) = build_block_layouts(
                    render_ann,
                    cut_sites,
                    seq_len,
                    &style,
                    &feature_visibility,
                    trans_band_h,
                    trans_cache.as_ref(),
                );
                layout_cache = Some(LayoutCache {
                    key,
                    layouts,
                    offsets,
                });
            }
            None
        };
        let (block_layouts, block_offsets): (&[_], &[f32]) = match &staging_layout {
            Some((l, o)) => (l, o),
            None => {
                let c = layout_cache
                    .as_ref()
                    .expect("layout cache filled when not staging");
                (&c.layouts, &c.offsets)
            }
        };
        let total_height = *block_offsets.last().unwrap_or(&0.0);
        let content_width = left_margin + line_width as f32 * char_width + right_margin;
        let alloc_width = content_width.max(ui.available_width());
        // Center the sequence block in the pane: whatever the lines leave over
        // (the part-column left by fitting to the window, or all the slack of a
        // fixed "bases per line" narrower than the pane) is split evenly on both
        // sides. Painting origin, hit-testing and the block separators all use it.
        let x_center = ((ui.available_width() - content_width) / 2.0).max(0.0);

        // Consume the one-shot scroll request: center the target block in the
        // viewport this frame, then clear so the user can scroll freely.
        let scroll_offset = view.scroll_to.take().map(|pos| {
            let block_idx = (pos / line_width).min(n_blocks.saturating_sub(1));
            let block_top = block_offsets[block_idx];
            let block_h = block_layouts[block_idx].height;
            let viewport_h = ui.available_height();
            (block_top - viewport_h / 2.0 + block_h / 2.0).max(0.0)
        });

        // Realized-diff column ranges (Sequence-track decorations).
        let (diff_added, diff_deleted) = preview
            .as_ref()
            .map_or((None, None), |p| (p.added, p.deleted));

        let stack = TrackStack::for_molecule(buffer.molecule.is_protein());
        let theme = &cfg.theme;
        let show_orfs = self.translation.show_orfs;
        let primer_display = self.primer_display;
        // Derive the pieces the tracks read from the one `ViewSelection`. A
        // `CutSite` object surfaces its recognition span via `text_range`, so the
        // sequence track washes it just like a feature's span (map-side highlight).
        let selection = view.selection.text_range();
        let selected_feature = view.selection.selected_feature();
        let selected_primer = view.selection.selected_primer();

        // Per-primer decomposition against the render sequence — annealed bases,
        // mismatches, and the 5' tail the Primer tracks draw (Phase 1.1). Aligned
        // positionally with `render_ann.primers()`. Recomputed per frame: a
        // handful of primers × short footprint, far cheaper than the layout it
        // rides alongside (a detached primer yields an empty decomposition).
        let primer_decomps: Vec<seqforge_bio::PrimerDecomposition> = render_ann
            .primers()
            .map(|p| match &p.binding {
                Some(b) => seqforge_bio::decompose_primer(
                    &p.sequence,
                    &(b.start..b.start + b.len),
                    p.strand,
                    seq,
                ),
                None => seqforge_bio::PrimerDecomposition::default(),
            })
            .collect();

        // A fixed line can be wider than the pane: then scroll sideways too.
        let mut scroll_area = if fixed_line > 0 {
            egui::ScrollArea::both()
        } else {
            egui::ScrollArea::vertical()
        }
        .auto_shrink([false, false]);
        if let Some(offset) = scroll_offset {
            scroll_area = scroll_area.vertical_scroll_offset(offset);
        }
        let mut computed_visible: Option<(usize, usize)> = None;
        scroll_area.show(ui, |ui| {
            let (response, painter) = ui.allocate_painter(
                Vec2::new(alloc_width, total_height),
                Sense::click_and_drag(),
            );
            let rect = response.rect;
            let clip = painter.clip_rect();
            let content_x0 = rect.min.x + x_center;
            let seq_x0 = content_x0 + left_margin;

            // Build the read-only per-block context. `blink_on` / `hovered` are
            // only used at paint time; hit collection passes placeholders.
            let make_ctx =
                |block_idx: usize,
                 blink_on: bool,
                 hovered: Option<usize>,
                 hover_footprint: Option<(usize, usize, FootprintStrands)>| {
                    BlockCtx {
                        block_idx,
                        block_start: block_idx * line_width,
                        block_end: ((block_idx + 1) * line_width).min(seq_len),
                        seq,
                        seq_len,
                        render_ann,
                        primer_decomps: &primer_decomps,
                        primer_states,
                        primer_display,
                        cut_sites,
                        methyl_states,
                        search_hits: &view.search_hits,
                        trans_cache: trans_cache.as_ref(),
                        show_orfs,
                        theme,
                        style: &style,
                        staging,
                        added: diff_added,
                        deleted: diff_deleted,
                        selection,
                        selection_bottom: view.selection.bottom_range(),
                        selected_feature,
                        selected_primer,
                        blink_on,
                        hovered_cut_site: hovered,
                        hover_footprint,
                        layout: &block_layouts[block_idx],
                        numbering: numbering_cache.as_deref(),
                    }
                };

            // ── Pass 1: collect interactive rects across every visible block ──
            let mut hits: Vec<(Rect, Hit)> = Vec::new();
            for block_idx in 0..n_blocks {
                let block_y = rect.min.y + block_offsets[block_idx];
                let block_h = block_layouts[block_idx].height;
                if block_y + block_h < clip.min.y {
                    continue;
                }
                if block_y > clip.max.y {
                    break;
                }
                let ctx = make_ctx(block_idx, false, None, None);
                stack.hit_block(&ctx, block_y, seq_x0, content_x0, &mut hits);
            }

            // ── Interactions ──────────────────────────────────────────────
            let ptr = response.interact_pointer_pos();
            let ptr_seq = ptr.and_then(|p| {
                screen_to_seq(
                    p,
                    rect,
                    char_width,
                    line_width,
                    seq_len,
                    block_offsets,
                    left_margin + x_center,
                )
            });

            let shift_held = ui.input(|i| i.modifiers.shift);
            let cmd_held = ui.input(|i| i.modifiers.command);
            let alt_held = ui.input(|i| i.modifiers.alt);

            // One selection setter — the whole intent (range / object) in one
            // atomic `Select(ViewSelection)` (mutual exclusion is structural now).
            let push_select = |cmds: &mut Vec<PendingCommand>, sel: ViewSelection| {
                cmds.push((AppCommand::Select(sel), None));
            };
            // The current editable range anchor (object selections surface theirs).
            let cur_range = view.selection.text_range();

            // The pane below the sequence is blank space too: a click there deselects
            // (the painted canvas is only as tall as its content).
            let viewport = ui.clip_rect();
            if viewport.max.y > rect.max.y + 1.0 {
                let below = Rect::from_min_max(
                    Pos2::new(viewport.min.x, rect.max.y),
                    Pos2::new(viewport.max.x, viewport.max.y),
                );
                let below_click = ui.interact(below, ui.id().with("below_sequence"), Sense::click());
                if below_click.clicked()
                    && seq_len > 0
                    && let Some(sel) = cur_range
                    && !matches!(view.selection, ViewSelection::Text(s) if s.anchor == s.focus)
                {
                    push_select(cmds, ViewSelection::Text(Selection::cursor(sel.focus)));
                }
            }

            if response.clicked() {
                if let Some(pos) = ptr {
                    if shift_held && find_hit(&hits, pos, Hit::as_cut_site).is_some() {
                        // Shift+click on a cut site: select from the selected cut to
                        // this one, cut to cut on both strands.
                        if let Some(site_idx) = find_hit(&hits, pos, Hit::as_cut_site) {
                            let site = &cut_sites[site_idx];
                            cmds.push((
                                AppCommand::ExtendCutSelection {
                                    to: CutSiteKey {
                                        enzyme: site.enzyme.clone(),
                                        recognition_start: site.recognition.start,
                                    },
                                },
                                None,
                            ));
                        }
                    } else if alt_held
                        && !shift_held
                        && buffer.is_circular()
                        && let (Some(sel), Some(p)) = (cur_range, ptr_seq)
                    {
                        // Alt+click on a circular sequence extends the other way round: forward
                        // from the anchor through the origin to the clicked base, so the
                        // selection is everything except the stretch between the two clicks
                        // (shift-click takes that stretch instead).
                        push_select(
                            cmds,
                            ViewSelection::Text(Selection { anchor: sel.anchor, focus: p, wrap: true }),
                        );
                    } else if shift_held {
                        // Shift+click extends the selection. Over a translation
                        // codon cell, keep *both* the origin codon and the
                        // clicked codon whole (see `translation_anchor`).
                        let over_codon = find_hit(&hits, pos, Hit::as_codon);
                        let new_sel = match (over_codon, self.translation_anchor.clone()) {
                            (Some(codon), Some(ac)) => Some(codon_extend(&ac, &codon)),
                            (Some(codon), None) => Some(match cur_range {
                                Some(sel) => {
                                    let focus = if codon.start >= sel.anchor {
                                        codon.end
                                    } else {
                                        codon.start
                                    };
                                    Selection {
                                        anchor: sel.anchor,
                                        focus,
                                        wrap: sel.wrap,
                                    }
                                }
                                None => Selection::range(codon.start, codon.end),
                            }),
                            (None, _) => {
                                // Over a feature, extend to the feature's far end (its end when
                                // it lies ahead of the anchor, its start when behind), so the
                                // whole feature joins the selection; elsewhere, to the base.
                                let feat_span = find_hit(&hits, pos, Hit::as_feature)
                                    .and_then(|i| render_ann.by_position(i))
                                    .map(|f| f.selection_span(seq_len));
                                match (feat_span, cur_range) {
                                    (Some(span), Some(sel)) => {
                                        let focus = if span.start >= sel.anchor {
                                            span.end(seq_len)
                                        } else {
                                            span.start
                                        };
                                        Some(Selection {
                                            anchor: sel.anchor,
                                            focus,
                                            wrap: sel.wrap,
                                        })
                                    }
                                    (Some(span), None) => {
                                        Some(Selection::from_span(span, seq_len))
                                    }
                                    (None, _) => ptr_seq.map(|p| match cur_range {
                                        Some(sel) => Selection {
                                            anchor: sel.anchor,
                                            focus: p,
                                            wrap: sel.wrap,
                                        },
                                        None => Selection::cursor(p),
                                    }),
                                }
                            }
                        };
                        if let Some(sel) = new_sel {
                            push_select(cmds, ViewSelection::Text(sel));
                        }
                    } else {
                        // Any fresh (non-extending) click clears the codon anchor;
                        // a residue click re-sets it in that branch below.
                        self.translation_anchor = None;
                        if let Some(primer) = find_hit(&hits, pos, Hit::as_primer)
                            .and_then(|id| render_ann.primer(id))
                            .filter(|p| p.binding.is_some())
                        {
                            // Cmd-click builds / edits a PCR primer pair (Phase
                            // 3.1b) — the same bounded-pair gesture as the Inspector
                            // list; Shift stays reserved for the future cart.
                            if cmd_held {
                                cmds.push((AppCommand::PromotePrimerPair { id: primer.id }, None));
                            } else {
                                // A plain click selects the oligo *object* (Phase
                                // 1.5e): its own drawn bases highlight on the track,
                                // not a template range (wrong strand for a reverse
                                // primer; a 5' tail has no template column). Drives
                                // the Inspector highlight by id — map↔panel sync.
                                push_select(cmds, ViewSelection::Primer(primer.id));
                            }
                        } else if let Some(feat_idx) = find_hit(&hits, pos, Hit::as_feature) {
                            let feat = render_ann
                                .by_position(feat_idx)
                                .expect("feat_idx from this frame's layout");
                            push_select(
                                cmds,
                                ViewSelection::Feature {
                                    id: feat.id,
                                    // Wrap-aware: an origin-spanning feature selects
                                    // its two arms, not the whole molecule.
                                    range: Selection::from_span(
                                        feat.selection_span(seq_len),
                                        seq_len,
                                    ),
                                },
                            );
                        } else if let Some(hit_idx) = find_hit(&hits, pos, Hit::as_search) {
                            let hit = &view.search_hits[hit_idx];
                            // A wrapping hit selects the origin-crossing arc.
                            push_select(
                                cmds,
                                ViewSelection::Text(Selection::from_span(hit.span, seq_len)),
                            );
                        } else if let Some(site_idx) = find_hit(&hits, pos, Hit::as_cut_site) {
                            // Clicking a cut site selects the site *object* (its
                            // recognition span as the range), so the Cut-sites tab
                            // reflects it (map↔panel sync, single-site granularity).
                            let site = &cut_sites[site_idx];
                            push_select(
                                cmds,
                                ViewSelection::CutSite {
                                    key: CutSiteKey {
                                        enzyme: site.enzyme.clone(),
                                        recognition_start: site.recognition.start,
                                    },
                                    range: Selection::from_span(site.recognition, seq_len),
                                },
                            );
                        } else if let Some(codon) = find_hit(&hits, pos, Hit::as_codon) {
                            // Click a residue → select its codon and anchor to it.
                            self.translation_anchor = Some(codon.clone());
                            push_select(
                                cmds,
                                ViewSelection::Text(Selection::range(codon.start, codon.end)),
                            );
                        } else if let Some(seq_pos) = ptr_seq {
                            push_select(cmds, ViewSelection::Text(Selection::cursor(seq_pos)));
                        } else if seq_len == 0 {
                            // Empty / new buffer: never clear to None from the
                            // canvas — always leave a live caret at 0.
                            push_select(cmds, ViewSelection::Text(Selection::cursor(0)));
                        } else if let Some(sel) = cur_range {
                            // Blank space off the sequence: deselect. The selection
                            // (a range or an object) collapses to a caret where its
                            // focus was — a margin click must not wipe the caret.
                            if !matches!(view.selection, ViewSelection::Text(s) if s.anchor == s.focus)
                            {
                                push_select(cmds, ViewSelection::Text(Selection::cursor(sel.focus)));
                            }
                        }
                    }
                }
            }

            // ── Double-click → inline editor (primer first, then feature) ──
            if response.double_clicked() {
                if let Some(p) = ptr {
                    if let Some(pid) = find_hit(&hits, p, Hit::as_primer) {
                        // A primer object routes into the Inspector's inline primer
                        // editor (Phase 2.1) — the sibling of the feature gesture.
                        cmds.push((
                            AppCommand::EditPrimerInInspector {
                                id: pid,
                                arm_delete: false,
                            },
                            None,
                        ));
                    } else if let Some(codon) = find_hit(&hits, p, Hit::as_codon) {
                        // Double-click a residue → select the whole translation it
                        // belongs to: its ORF run, else the translated feature that
                        // covers it, else the whole reading-frame lane, else the codon.
                        let translated: Vec<Span> = render_ann
                            .iter()
                            .filter(|f| {
                                self.translation
                                    .wants_feature(f.id, cfg.theme.kinds.translates(&f.raw_kind))
                            })
                            .map(|f| {
                                // The run-on ("in frame with …") codons belong to the
                                // feature's translation: include them in what it selects.
                                let own = f.selection_span(seq_len);
                                let runon = trans_cache
                                    .as_ref()
                                    .and_then(|c| c.feature_glyphs.iter().find(|a| a.id == f.id))
                                    .and_then(|a| a.runon_range_in(0, seq_len));
                                match runon {
                                    Some((rs, re)) => {
                                        let (s, e) = (own.start.min(rs), (own.start + own.len).max(re));
                                        Span::new(s, e - s)
                                    }
                                    None => own,
                                }
                            })
                            .collect();
                        let whole = whole_translation(
                            &codon,
                            find_hit(&hits, p, Hit::as_orf).map(|o| (o.start, o.end)),
                            &translated,
                            find_hit(&hits, p, Hit::as_lane).map(|l| (l.start, l.end)),
                        );
                        self.translation_anchor = None;
                        push_select(
                            cmds,
                            ViewSelection::Text(Selection::range(whole.0, whole.1)),
                        );
                    } else if let Some(fc) = find_hit(&hits, p, Hit::as_feature)
                        .and_then(|fi| render_ann.by_position(fi))
                        .map(|f| {
                            FeatureContext::from_feature(
                                f,
                                seq_len,
                                cfg.theme.kinds.translates(&f.raw_kind),
                            )
                        })
                    {
                        cmds.push((open_edit_feature_cmd(&fc), None));
                    }
                }
            }

            // ── Right-click → context menu (feature / ORF / sequence) ─────
            if response.secondary_clicked() {
                self.context_feature = ptr.and_then(|p| {
                    find_hit(&hits, p, Hit::as_feature)
                        .and_then(|fi| render_ann.by_position(fi))
                        .map(|f| {
                            FeatureContext::from_feature(
                                f,
                                seq_len,
                                cfg.theme.kinds.translates(&f.raw_kind),
                            )
                        })
                });
                // If no feature was hit, capture an ORF run under the pointer.
                self.context_orf = if self.context_feature.is_some() {
                    None
                } else {
                    ptr.and_then(|p| find_hit(&hits, p, Hit::as_orf))
                };
                // Sequence menu: remember the click position (or caret fallback).
                self.context_seq_pos =
                    if self.context_feature.is_some() || self.context_orf.is_some() {
                        None
                    } else {
                        ptr_seq.or_else(|| view.selection.text_range().map(|s| s.ordered().0))
                    };
            }
            let ctx_feat = self.context_feature.clone();
            let ctx_orf = self.context_orf;
            let ctx_seq_pos = self.context_seq_pos;
            let feat_translated = ctx_feat
                .as_ref()
                .is_some_and(|fc| self.translation.features.contains(&fc.id));
            // Operands for the sequence menu (feature/ORF branches ignore these).
            let seq_sel_range = selection.and_then(|s| s.linear_range());
            // What "Copy As → Reverse Complement" reads: for a cut fragment, exactly the
            // bottom strand's span.
            let seq_rev_range = view.selection.copy_extent(true);
            let seq_paste_pos = ctx_seq_pos
                .or_else(|| selection.map(|s| s.ordered().0))
                .unwrap_or(0);
            // Pasting over a selection replaces it (as typing does): when the menu was opened inside
            // the selection, or on no particular position.
            let seq_paste_end = match seq_sel_range {
                Some((s, e)) if ctx_seq_pos.is_none_or(|p| (s..=e).contains(&p)) => e,
                _ => seq_paste_pos,
            };
            let seq_can_paste = !clipboard.is_empty();
            let seq_is_circular = buffer.is_circular();
            response.context_menu(|ui| {
                let Some(fc) = ctx_feat else {
                    // No feature under the click — ORF promotion, else sequence menu.
                    if let Some(orf) = ctx_orf {
                        ui.label(egui::RichText::new("ORF").strong());
                        ui.separator();
                        if ui.button("Annotate as CDS feature").clicked() {
                            cmds.push((
                                AppCommand::Viewer(ViewerRequest::AddFeature {
                                    start: orf.start,
                                    end: orf.end,
                                    kind: "CDS".to_string(),
                                    label: "ORF".to_string(),
                                    strand: strand_flag(orf.strand).to_string(),
                                    color: None,
                                    note: None,
                                    target: Target::active(),
                                }),
                                None,
                            ));
                            ui.close_menu();
                        }
                        return;
                    }
                    // ── Sequence context menu ─────────────────────────────
                    let has_range = seq_sel_range.is_some();
                    if ui
                        .add_enabled(
                            seq_len > 0,
                            crate::keymap::menu_item(
                                "Select All",
                                egui::Modifiers::COMMAND,
                                egui::Key::A,
                            ),
                        )
                        .clicked()
                    {
                        cmds.push((AppCommand::SelectAll, None));
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(seq_len > 0, egui::Button::new("Invert Selection"))
                        .on_hover_text(
                            "Select everything outside the current selection (on a circular sequence, the \
                             arc round through the origin)",
                        )
                        .clicked()
                    {
                        cmds.push((AppCommand::InvertSelection, None));
                        ui.close_menu();
                    }
                    ui.separator();
                    if ui
                        .add_enabled(
                            has_range,
                            crate::keymap::menu_item(
                                "Copy",
                                egui::Modifiers::COMMAND,
                                egui::Key::C,
                            ),
                        )
                        .clicked()
                    {
                        if let Some((start, end)) = seq_sel_range {
                            cmds.push((
                                AppCommand::Viewer(ViewerRequest::Copy {
                                    start,
                                    end,
                                    reverse: false,
                                    target: Target::active(),
                                }),
                                None,
                            ));
                        }
                        ui.close_menu();
                    }
                    ui.add_enabled_ui(has_range, |ui| {
                        crate::menus::submenu(ui, "Copy As", |ui| {
                            if ui
                                .add(crate::keymap::menu_item(
                                    "Reverse Complement",
                                    Modifiers::COMMAND | Modifiers::ALT,
                                    Key::C,
                                ))
                                .on_hover_text("The 3' strand of the selection, read 5' to 3'")
                                .clicked()
                            {
                                if let Some((start, end)) = seq_rev_range {
                                    cmds.push((
                                        AppCommand::Viewer(ViewerRequest::Copy {
                                            start,
                                            end,
                                            reverse: true,
                                            target: Target::active(),
                                        }),
                                        None,
                                    ));
                                }
                                ui.close_menu();
                            }
                            if ui
                                .add(crate::keymap::menu_item(
                                    "Amino Acids",
                                    Modifiers::COMMAND | Modifiers::SHIFT,
                                    Key::C,
                                ))
                                .on_hover_text("The amino acids of the selection, read in frame 1 from its first base")
                                .clicked()
                            {
                                if let Some((start, end)) = seq_sel_range {
                                    cmds.push((AppCommand::CopyAminoAcids { start, end }, None));
                                }
                                ui.close_menu();
                            }
                        });
                    });
                    if ui
                        .add_enabled(
                            has_range,
                            crate::keymap::menu_item("Cut", egui::Modifiers::COMMAND, egui::Key::X),
                        )
                        .clicked()
                    {
                        if let Some((start, end)) = seq_sel_range {
                            cmds.push((
                                AppCommand::StageEdit(StagedEdit::Cut { start, end }),
                                None,
                            ));
                        }
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            seq_can_paste,
                            crate::keymap::menu_item(
                                "Paste",
                                egui::Modifiers::COMMAND,
                                egui::Key::V,
                            ),
                        )
                        .clicked()
                    {
                        cmds.push((
                            AppCommand::StageEdit(StagedEdit::Paste { pos: seq_paste_pos, end: seq_paste_end }),
                            None,
                        ));
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(has_range, egui::Button::new("Delete"))
                        .clicked()
                    {
                        if let Some((start, end)) = seq_sel_range {
                            cmds.push((
                                AppCommand::StageEdit(StagedEdit::Delete { start, end }),
                                None,
                            ));
                        }
                        ui.close_menu();
                    }
                    ui.separator();
                    if protein
                        && ui
                            .button("Peptide from Selection")
                            .on_hover_text("Open the selected residues (all of them when nothing is selected) in the peptide editor")
                            .clicked()
                    {
                        cmds.push((AppCommand::PeptideFromSelection, None));
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(has_range, egui::Button::new("New Feature from Selection…"))
                        .clicked()
                    {
                        if let Some((start, end)) = seq_sel_range {
                            cmds.push((
                                AppCommand::OpenFeatureForm {
                                    id: None,
                                    label: String::new(),
                                    kind: "misc_feature".to_string(),
                                    strand: "+".to_string(),
                                    start,
                                    end,
                                },
                                None,
                            ));
                        }
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(has_range, egui::Button::new("Translate in window…"))
                        .clicked()
                    {
                        if let Some((start, end)) = seq_sel_range {
                            cmds.push((
                                AppCommand::OpenTranslation {
                                    title: "Selection".to_string(),
                                    start,
                                    end,
                                    strand: Strand::Forward,
                                    frame: 1,
                                },
                                None,
                            ));
                        }
                        ui.close_menu();
                    }
                    if ui
                        .add_enabled(
                            has_range && !buffer.molecule.is_protein(),
                            egui::Button::new("Open Translation in New File"),
                        )
                        .on_hover_text(
                            "Translate the selection (frame 1 from its first base) into a new protein document (translate-to-document)",
                        )
                        .clicked()
                    {
                        if let Some((start, end)) = seq_sel_range {
                            cmds.push((
                                AppCommand::Viewer(ViewerRequest::TranslateToDocument {
                                    start: Some(start),
                                    end: Some(end),
                                    strand: "+".to_string(),
                                    frame: 1,
                                    to_stop: false,
                                    name: None,
                                    out: None,
                                    target: Target::active(),
                                }),
                                None,
                            ));
                        }
                        ui.close_menu();
                    }
                    if seq_is_circular {
                        ui.separator();
                        if ui.button("Set Origin at cursor").clicked() {
                            cmds.push((
                                AppCommand::Viewer(ViewerRequest::SetOrigin {
                                    index: Some(seq_paste_pos),
                                    feature: None,
                                    target: Target::active(),
                                }),
                                None,
                            ));
                            ui.close_menu();
                        }
                    }
                    return;
                };
                let title = if fc.label.is_empty() {
                    format!("Feature {}", fc.id)
                } else {
                    fc.label.clone()
                };
                ui.label(egui::RichText::new(title).strong());
                ui.separator();
                if ui.button("Edit…").clicked() {
                    cmds.push((open_edit_feature_cmd(&fc), None));
                    ui.close_menu();
                }
                if ui.button("Rename…").clicked() {
                    cmds.push((
                        AppCommand::OpenRenameFeature {
                            id: fc.id,
                            label: fc.label.clone(),
                        },
                        None,
                    ));
                    ui.close_menu();
                }
                if ui.button("Delete…").clicked() {
                    // Route to the Inspector editor with the two-step delete
                    // armed — one confirmation path for all feature deletion.
                    cmds.push((
                        AppCommand::EditFeatureInInspector {
                            id: fc.id,
                            arm_delete: true,
                        },
                        None,
                    ));
                    ui.close_menu();
                }
                ui.separator();
                // Inline translation, anchored to the feature's start + strand.
                let inline_label = if feat_translated {
                    "Hide translation"
                } else {
                    "Show translation"
                };
                if ui.button(inline_label).clicked() {
                    cmds.push((AppCommand::ToggleFeatureTranslation(fc.id), None));
                    ui.close_menu();
                }
                // Separate on-demand window (arbitrary strand/frame, all-6 view).
                if ui.button("Translate in window…").clicked() {
                    cmds.push((
                        AppCommand::OpenTranslation {
                            title: if fc.label.is_empty() {
                                "Feature".to_string()
                            } else {
                                fc.label.clone()
                            },
                            start: fc.start,
                            end: fc.end,
                            strand: fc.strand,
                            frame: if fc.is_cds { fc.codon_start } else { 1 },
                        },
                        None,
                    ));
                    ui.close_menu();
                }
            });

            if response.drag_started() {
                // A drag is only recognized once the pointer has moved a few pixels, so
                // `ptr` is already past where the button went down. The selection starts
                // where it went down.
                let press = ui.input(|i| i.pointer.press_origin()).or(ptr);
                let press_seq = press.and_then(|p| {
                    screen_to_seq(
                        p,
                        rect,
                        char_width,
                        line_width,
                        seq_len,
                        block_offsets,
                        left_margin + x_center,
                    )
                });
                let on_annot = press.is_some_and(|p| find_hit(&hits, p, Hit::as_feature).is_some());
                let on_hit = press.is_some_and(|p| find_hit(&hits, p, Hit::as_search).is_some());
                let on_site = press.is_some_and(|p| find_hit(&hits, p, Hit::as_cut_site).is_some());
                if !on_annot && !on_hit && !on_site {
                    if seq_len == 0 {
                        self.drag_start = Some(0);
                        push_select(cmds, ViewSelection::Text(Selection::cursor(0)));
                    } else if let Some(p) = press_seq {
                        self.drag_start = Some(p);
                        push_select(cmds, ViewSelection::Text(Selection::cursor(p)));
                    }
                    // Non-empty, no seq hit: don't clear selection on drag start.
                }
            }
            if response.dragged() {
                if let (Some(anchor), Some(focus)) = (self.drag_start, ptr_seq) {
                    // Drag stays non-wrapping (plans/span.md): a linear sweep.
                    push_select(cmds, ViewSelection::Text(Selection::range(anchor, focus)));
                }
            }
            if response.drag_stopped() {
                self.drag_start = None;
            }

            // In-canvas editing: a click cancels an active stage (it also moves
            // the cursor). The realized diff renders from `ctx.added/deleted`.
            if response.clicked() {
                self.pending = None;
            }
            // Cursor is solid when unfocused, blinks (~2 Hz) when focused.
            let blink_on =
                !focused || (ui.input(|i| i.time) * 1000.0 / BLINK_MS as f64) as i64 % 2 == 0;
            // The hovered cut site promotes its full staple (paint-time only).
            let hover_pos = response.hover_pos();
            let hovered_site_idx = hover_pos.and_then(|p| find_hit(&hits, p, Hit::as_cut_site));
            // A text caret over the letters (a click there places the insertion
            // point), the ordinary arrow everywhere else. A hovered enzyme label
            // keeps the arrow: that is a button, not text.
            if hovered_site_idx.is_none()
                && hover_pos.is_some_and(|p| find_hit(&hits, p, Hit::as_sequence).is_some())
            {
                ui.ctx().set_cursor_icon(egui::CursorIcon::Text);
            }
            // A protein's residue under the pointer: its position and three-letter name, and its
            // EU / variable-domain number when the numbering is on.
            if protein
                && !staging
                && hovered_site_idx.is_none()
                && let Some(p) = hover_pos.filter(|p| find_hit(&hits, *p, Hit::as_sequence).is_some())
                && let Some(i) = screen_to_residue(
                    p,
                    rect,
                    char_width,
                    line_width,
                    seq_len,
                    block_offsets,
                    left_margin + x_center,
                )
                && let Some(tip) = numbering::residue_tip(&buffer.text, i, numbering_cache.as_deref())
            {
                response.clone().on_hover_ui_at_pointer(|ui| {
                    // One line: a tooltip would otherwise wrap to the width of its first word.
                    ui.add(egui::Label::new(tip).wrap_mode(egui::TextWrapMode::Extend));
                });
            }
            // Hovered primer/enzyme footprint → a neutral wash on the template
            // (paint-time only, ephemeral). A primer under the pointer takes
            // priority (the more specific object): its annealed `binding` range,
            // washed **single-stranded** on its own band (Forward→top,
            // Reverse→bottom — the same predicate `stack_primers` uses). Else the
            // hovered enzyme's recognition site, washed on **both** strands (a
            // recognition site is genuinely double-stranded). See
            // `BlockCtx::hover_footprint`.
            let hover_footprint = hover_pos
                .and_then(|p| find_hit(&hits, p, Hit::as_primer))
                .and_then(|id| render_ann.primer(id))
                .and_then(|pr| pr.binding.map(|b| (b, pr.strand)))
                .map(|(b, strand)| {
                    let strands = if matches!(strand, Strand::Reverse) {
                        FootprintStrands::Bottom
                    } else {
                        FootprintStrands::Top
                    };
                    (b.start, b.start + b.len, strands)
                })
                .or_else(|| {
                    hovered_site_idx.map(|i| {
                        let rec = cut_sites[i].recognition;
                        // Linear extent for the footprint wash (== old recognition_end).
                        (rec.start, rec.start + rec.len, FootprintStrands::Both)
                    })
                });

            // ── Pass 2: paint every visible block via the track stack ─────
            for block_idx in 0..n_blocks {
                let block_y = rect.min.y + block_offsets[block_idx];
                let block_h = block_layouts[block_idx].height;
                if block_y + block_h < clip.min.y {
                    continue;
                }
                if block_y > clip.max.y {
                    break;
                }
                let ctx = make_ctx(block_idx, blink_on, hovered_site_idx, hover_footprint);
                stack.paint_block(&ctx, block_y, seq_x0, content_x0, &painter);

                // Block separator (stack chrome).
                if block_idx + 1 < n_blocks {
                    painter.hline(
                        content_x0..=content_x0 + content_width,
                        block_y + block_h - block_gap * 0.5,
                        Stroke::new(0.5, style.text_color.gamma_multiply(0.18)),
                    );
                }
            }

            // Visible range for the minimap viewport indicator.
            let scroll_top = (clip.min.y - rect.min.y).max(0.0);
            let scroll_bot = scroll_top + clip.height();
            let first_block = y_to_block(scroll_top, block_offsets).unwrap_or(0);
            let last_block =
                y_to_block(scroll_bot, block_offsets).unwrap_or(n_blocks.saturating_sub(1));
            computed_visible = Some((
                (first_block * line_width).min(seq_len),
                ((last_block + 1) * line_width).min(seq_len),
            ));
        });
        view.visible_range = computed_visible;
        // Put the memoized preview + translation + layout caches back (taken out
        // above so the render closure could mutate `self`). While staging,
        // `layout_cache` still holds the committed entry — valid once staging
        // ends or cancels (an actual commit bumps `version`, invalidating it).
        self.preview = preview;
        self.translation_cache = trans_cache;
        self.primer_anneal_cache = primer_anneal_cache;
        self.layout_cache = layout_cache;
    }
}

#[cfg(test)]
mod tests {
    use super::{
        PendingEdit, Preview, SequenceView, apply_splice, iupac_filter, move_focus, stage_input,
        whole_translation,
    };
    use seqforge_core::Span;
    use seqforge_core::{Annotations, Buffer, Topology, ViewId, ViewerRequest};

    #[test]
    fn a_double_click_selects_the_orf_else_the_translated_feature_else_the_codon() {
        let features = [Span::new(100, 300), Span::new(1000, 90)];
        // On an ORF run: the ORF, whatever features lie under it.
        assert_eq!(
            whole_translation(&(150..153), Some((120, 420)), &features, None),
            (120, 420)
        );
        // On a translated feature (no ORF): the whole feature, from any residue.
        assert_eq!(
            whole_translation(&(100..103), None, &features, None),
            (100, 400)
        );
        assert_eq!(
            whole_translation(&(397..400), None, &features, None),
            (100, 400)
        );
        assert_eq!(
            whole_translation(&(1030..1033), None, &features, None),
            (1000, 1090)
        );
        // A codon straddling a feature's edge belongs to neither.
        assert_eq!(
            whole_translation(&(398..401), None, &features, None),
            (398, 401)
        );
        // Nothing around it: just the codon.
        assert_eq!(
            whole_translation(&(600..603), None, &features, None),
            (600, 603)
        );
        // A plain reading-frame lane (no ORF or feature): everything the lane translates.
        assert_eq!(
            whole_translation(&(600..603), None, &features, Some((1, 2998))),
            (1, 2998)
        );
        // An ORF or a translated feature still wins over the lane.
        assert_eq!(
            whole_translation(&(150..153), None, &features, Some((1, 2998))),
            (100, 400)
        );
    }

    #[test]
    fn iupac_filter_uppercases_and_keeps_valid() {
        assert_eq!(iupac_filter("atgc"), "ATGC");
        assert_eq!(iupac_filter("ACGTN"), "ACGTN");
        // ambiguity codes are valid
        assert_eq!(iupac_filter("ryswkm"), "RYSWKM");
    }

    #[test]
    fn iupac_filter_drops_junk_silently() {
        // digits, punctuation, and non-IUPAC letters (e.g. Z, J) are dropped
        assert_eq!(iupac_filter("A1T-G zJ C"), "ATGC");
        assert_eq!(iupac_filter("123"), "");
    }

    // ── Staged-edit state machine (Phase 13) ─────────────────────────────────

    fn stage(
        pending: &mut Option<PendingEdit>,
        bases: &str,
        bs: usize,
        del: usize,
        range: Option<(usize, usize)>,
        cursor: Option<usize>,
    ) {
        stage_input(pending, bases, bs, del, range, cursor, 100);
    }

    #[test]
    fn typing_at_cursor_arms_and_extends_insert() {
        let mut p = None;
        stage(&mut p, "A", 0, 0, None, Some(10));
        assert_eq!(
            p,
            Some(PendingEdit::Insert {
                pos: 10,
                staged: "A".into()
            })
        );
        // more typing extends the same staged edit (still one pending edit)
        stage(&mut p, "TG", 0, 0, None, Some(10));
        assert_eq!(
            p,
            Some(PendingEdit::Insert {
                pos: 10,
                staged: "ATG".into()
            })
        );
    }

    #[test]
    fn typing_over_range_arms_replace() {
        let mut p = None;
        stage(&mut p, "GG", 0, 0, Some((5, 9)), None);
        assert_eq!(
            p,
            Some(PendingEdit::Replace {
                start: 5,
                end: 9,
                staged: "GG".into()
            })
        );
    }

    #[test]
    fn backspace_trims_staged_then_clears() {
        let mut p = Some(PendingEdit::Insert {
            pos: 3,
            staged: "AT".into(),
        });
        stage(&mut p, "", 1, 0, None, Some(3));
        assert_eq!(
            p,
            Some(PendingEdit::Insert {
                pos: 3,
                staged: "A".into()
            })
        );
        // trimming the last char drops the pending edit entirely
        stage(&mut p, "", 1, 0, None, Some(3));
        assert_eq!(p, None);
    }

    #[test]
    fn backspace_over_range_arms_delete() {
        let mut p = None;
        stage(&mut p, "", 1, 0, Some((4, 8)), None);
        assert_eq!(p, Some(PendingEdit::Delete { start: 4, end: 8 }));
    }

    #[test]
    fn backspace_at_cursor_arms_and_extends_delete_left() {
        let mut p = None;
        stage(&mut p, "", 1, 0, None, Some(10));
        assert_eq!(p, Some(PendingEdit::Delete { start: 9, end: 10 }));
        // a second backspace extends the deletion span leftward
        stage(&mut p, "", 1, 0, None, Some(10));
        assert_eq!(p, Some(PendingEdit::Delete { start: 8, end: 10 }));
    }

    #[test]
    fn forward_delete_extends_right_bounded_by_len() {
        let mut p = None;
        stage_input(&mut p, "", 0, 1, None, Some(99), 100);
        assert_eq!(
            p,
            Some(PendingEdit::Delete {
                start: 99,
                end: 100
            })
        );
        // can't extend past seq_len
        stage_input(&mut p, "", 0, 1, None, Some(99), 100);
        assert_eq!(
            p,
            Some(PendingEdit::Delete {
                start: 99,
                end: 100
            })
        );
    }

    #[test]
    fn to_request_lowers_to_viewer_request() {
        let v = ViewId(1);
        assert!(matches!(
            PendingEdit::Insert {
                pos: 2,
                staged: "AT".into()
            }
            .to_request(v),
            Some(ViewerRequest::Insert { pos: 2, .. })
        ));
        assert!(matches!(
            PendingEdit::Delete { start: 1, end: 4 }.to_request(v),
            Some(ViewerRequest::Delete {
                start: 1,
                end: 4,
                ..
            })
        ));
        // nothing to commit: empty staged text / zero-width delete
        assert!(
            PendingEdit::Insert {
                pos: 0,
                staged: String::new()
            }
            .to_request(v)
            .is_none()
        );
        assert!(
            PendingEdit::Delete { start: 5, end: 5 }
                .to_request(v)
                .is_none()
        );
    }

    // ── Realized diff preview (Phase 13.6) ───────────────────────────────────

    fn buf(bytes: &[u8]) -> Buffer {
        Buffer::new("t".into(), None, bytes.to_vec(), Topology::Linear)
    }

    #[test]
    fn insert_preview_is_identical_to_commit() {
        let b = buf(b"AAAAAAAAAA");
        let ann = Annotations::default();
        let pe = PendingEdit::Insert {
            pos: 4,
            staged: "GGG".into(),
        };
        let p = Preview::build(&b, &ann, &pe, None);
        let mut committed = b.clone();
        let mut cann = ann.clone();
        apply_splice(&mut committed, &mut cann, 4..4, b"GGG");
        assert_eq!(p.text, committed.text);
        assert_eq!(p.text, b"AAAAGGGAAAAAA");
        assert_eq!(p.added, Some((4, 7)));
        assert_eq!(p.deleted, None);
    }

    #[test]
    fn replace_preview_is_identical_to_commit() {
        let b = buf(b"AAAAAAAAAA");
        let ann = Annotations::default();
        let pe = PendingEdit::Replace {
            start: 2,
            end: 6,
            staged: "CC".into(),
        };
        let p = Preview::build(&b, &ann, &pe, None);
        let mut committed = b.clone();
        let mut cann = ann.clone();
        apply_splice(&mut committed, &mut cann, 2..6, b"CC");
        assert_eq!(p.text, committed.text);
        assert_eq!(p.text, b"AACCAAAA");
        assert_eq!(p.added, Some((2, 4)));
        assert_eq!(p.deleted, None);
    }

    #[test]
    fn delete_preview_keeps_committed_bytes() {
        let b = buf(b"AAAAAAAAAA");
        let ann = Annotations::default();
        let pe = PendingEdit::Delete { start: 3, end: 7 };
        let p = Preview::build(&b, &ann, &pe, None);
        assert_eq!(p.text, b.text); // unchanged — bases stay visible
        assert_eq!(p.deleted, Some((3, 7)));
        assert_eq!(p.added, None);
    }

    #[test]
    fn cut_preview_matches_delete() {
        let b = buf(b"AAAAAAAAAA");
        let ann = Annotations::default();
        let cut = Preview::build(&b, &ann, &PendingEdit::Cut { start: 3, end: 7 }, None);
        let del = Preview::build(&b, &ann, &PendingEdit::Delete { start: 3, end: 7 }, None);
        assert_eq!(cut.text, del.text);
        assert_eq!(cut.text, b.text); // bytes kept visible
        assert_eq!(cut.deleted, Some((3, 7)));
        assert_eq!(cut.added, None);
        assert!(matches!(
            PendingEdit::Cut { start: 3, end: 7 }.to_request(ViewId(1)),
            Some(ViewerRequest::Cut {
                start: 3,
                end: 7,
                ..
            })
        ));
    }

    #[test]
    fn paste_preview_materializes_clipboard() {
        let b = buf(b"AAAAAAAAAA");
        let ann = Annotations::default();
        let clip = b"CCC";
        let p = Preview::build(&b, &ann, &PendingEdit::Paste { pos: 4, end: 4 }, Some(clip));
        let mut committed = b.clone();
        let mut cann = ann.clone();
        apply_splice(&mut committed, &mut cann, 4..4, clip);
        assert_eq!(p.text, committed.text);
        assert_eq!(p.text, b"AAAACCCAAAAAA");
        assert_eq!(p.added, Some((4, 7)));
        assert_eq!(p.deleted, None);
        assert!(matches!(
            PendingEdit::Paste { pos: 4, end: 4 }.to_request(ViewId(1)),
            Some(ViewerRequest::Paste { pos: 4, .. })
        ));
    }

    #[test]
    fn pasting_over_a_selection_previews_and_commits_a_replacement() {
        let b = buf(b"AAAATTTTAAAA");
        let ann = Annotations::default();
        let pe = PendingEdit::Paste { pos: 4, end: 8 };
        let p = Preview::build(&b, &ann, &pe, Some(b"CCC"));
        assert_eq!(p.text, b"AAAACCCAAAA", "the selected TTTT is replaced");
        assert_eq!(p.added, Some((4, 7)));
        assert!(matches!(
            pe.to_request(ViewId(1)),
            Some(ViewerRequest::Paste { pos: 4, end: Some(8), .. })
        ));
        // A bare caret is a plain insert.
        assert!(matches!(
            PendingEdit::Paste { pos: 4, end: 4 }.to_request(ViewId(1)),
            Some(ViewerRequest::Paste { end: None, .. })
        ));
    }

    #[test]
    fn paste_on_empty_preview_then_escape_drops_cleanly() {
        // Escape clears `pending` and `refresh_preview` drops the memo — the
        // committed buffer stays empty. This is the cancel half of the
        // New → caret → ⌘V → Escape flow (no panic on the empty path).
        let b = buf(b"");
        let ann = Annotations::default();
        let clip = b"ATGC";
        let pe = PendingEdit::Paste { pos: 0, end: 0 };
        let p = Preview::build(&b, &ann, &pe, Some(clip));
        assert_eq!(p.text, b"ATGC");
        assert_eq!(p.added, Some((0, 4)));

        let mut view = SequenceView {
            pending: Some(pe),
            ..Default::default()
        };
        view.refresh_preview(&b, &ann, Some(clip));
        assert!(view.preview.is_some());
        // Escape
        view.pending = None;
        view.refresh_preview(&b, &ann, Some(clip));
        assert!(view.preview.is_none());
        assert_eq!(b.text, b"");
    }

    #[test]
    fn paste_preview_clamps_stale_caret_on_empty_buffer() {
        // Defense: a leftover post-paste caret (pos 105 on len 0) must not
        // panic in Preview::build — clamp to 0 and materialize the clip.
        let b = buf(b"");
        let ann = Annotations::default();
        let clip = b"GG";
        let p = Preview::build(&b, &ann, &PendingEdit::Paste { pos: 105, end: 105 }, Some(clip));
        assert_eq!(p.text, b"GG");
        assert_eq!(p.added, Some((0, 2)));
    }

    #[test]
    fn refresh_preview_is_memoized_on_fingerprint() {
        let b = buf(b"AAAAAAAAAA");
        let ann = Annotations::default();
        let mut view = SequenceView {
            pending: Some(PendingEdit::Insert {
                pos: 0,
                staged: "G".into(),
            }),
            ..Default::default()
        };
        view.refresh_preview(&b, &ann, None);
        // Tamper the cache; a same-fingerprint refresh must NOT rebuild it.
        view.preview.as_mut().unwrap().text = b"SENTINEL".to_vec();
        view.refresh_preview(&b, &ann, None);
        assert_eq!(view.preview.as_ref().unwrap().text, b"SENTINEL");
        // Changing the pending edit changes the fingerprint → rebuild.
        view.pending = Some(PendingEdit::Insert {
            pos: 0,
            staged: "GG".into(),
        });
        view.refresh_preview(&b, &ann, None);
        assert_eq!(view.preview.as_ref().unwrap().text, b"GGAAAAAAAAAA");
        // Clearing pending drops the preview.
        view.pending = None;
        view.refresh_preview(&b, &ann, None);
        assert!(view.preview.is_none());
    }

    #[test]
    fn move_focus_steps_and_clamps() {
        assert_eq!(move_focus(5, 1, 10), 6);
        assert_eq!(move_focus(5, -1, 10), 4);
        assert_eq!(move_focus(2, 4, 100), 6);
        assert_eq!(move_focus(6, -4, 100), 2);
        assert_eq!(move_focus(0, -1, 10), 0);
        assert_eq!(move_focus(10, 1, 10), 10);
        assert_eq!(move_focus(8, 5, 10), 10);
        assert_eq!(move_focus(2, -5, 10), 0);
    }

    #[test]
    fn staged_summary_names_op_and_size() {
        let mut view = SequenceView::default();
        assert_eq!(view.staged_summary(None), None);

        view.pending = Some(PendingEdit::Insert {
            pos: 0,
            staged: "ATG".into(),
        });
        assert_eq!(view.staged_summary(None).as_deref(), Some("Insert 3 bp"));

        view.pending = Some(PendingEdit::Replace {
            start: 2,
            end: 6,
            staged: "AT".into(),
        });
        assert_eq!(view.staged_summary(None).as_deref(), Some("Replace 4→2 bp"));

        view.pending = Some(PendingEdit::Delete { start: 1, end: 5 });
        assert_eq!(view.staged_summary(None).as_deref(), Some("Delete 4 bp"));

        view.pending = Some(PendingEdit::Cut { start: 3, end: 10 });
        assert_eq!(view.staged_summary(None).as_deref(), Some("Cut 7 bp"));

        view.pending = Some(PendingEdit::Paste { pos: 4, end: 4 });
        assert_eq!(
            view.staged_summary(Some(b"CCCCC")).as_deref(),
            Some("Paste 5 bp")
        );
    }
}
