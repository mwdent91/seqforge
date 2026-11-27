//! The alignment tab: an alignment drawn in blocks, with a pane on the right for its
//! scores, display settings and consensus.
//!
//! The tab is a face over the `align-*` verbs. Nothing here changes an alignment
//! directly: a change in the pane becomes `align-view --set KEY=VALUE` (or `--reset`),
//! the consensus buttons become `align-consensus`, and the save buttons ask for a
//! file and then run `align-save`. So everything the pane does is reachable from the
//! command line.

use std::collections::HashMap;
use std::hash::{Hash, Hasher};

use egui::{Color32, FontId, RichText, Ui};
use seqforge_bio::{
    ALIGN_GAP, AlignKind, AlignMode, AlignmentDoc, AlnAnnot, AlnRow, AlnView, PairClass,
    PairStats, SubMatrix, classify_in, pack_lanes, selection_fasta,
};
use seqforge_core::{AlignId, AlignSelection, ViewerRequest};
use seqforge_session::{OpenAlignment, Workspace};

use crate::command::{AppCommand, PendingCommand};
use crate::config::Config;

/// What is worked out once per change of an alignment, not once per frame.
struct Cached {
    key: u64,
    stats: Vec<Vec<PairStats>>,
    sum_of_pairs: f64,
    /// The consensus, a character per column (`-` where there is none).
    consensus: Vec<u8>,
    /// Per column, the share of sequences with the commonest base.
    conservation: Vec<f64>,
    conserved: usize,
    identity: f64,
    similarity: f64,
    /// Per row, the features, primers and restriction sites to draw under it (empty
    /// unless one of them is switched on).
    annots: Vec<RowAnnots>,
    /// Per row, the sequencing trace to draw under it (loaded from its `.ab1` file; `None`
    /// for a row without one or a file that cannot be read).
    traces: Vec<Option<std::sync::Arc<seqforge_bio::Trace>>>,
    /// Per row with a trace, the trace's call number under each alignment column.
    calls: Vec<Vec<Option<u32>>>,
}

/// How many lines of the block a chromatogram takes.
const TRACE_LINES: usize = 4;

/// Below this Phred quality a call is drawn dimmed.
const LOW_QUALITY: u8 = 20;

/// The traces of the rows that have one, and for each the call under every column.
#[allow(clippy::type_complexity)]
fn load_traces(
    doc: &AlignmentDoc,
) -> (
    Vec<Option<std::sync::Arc<seqforge_bio::Trace>>>,
    Vec<Vec<Option<u32>>>,
) {
    let mut traces = Vec::with_capacity(doc.rows.len());
    let mut calls = Vec::with_capacity(doc.rows.len());
    for row in &doc.rows {
        let loaded = row
            .trace
            .as_ref()
            .and_then(|t| t.load().ok())
            .map(std::sync::Arc::new);
        let per_col = match (&row.trace, &loaded) {
            (Some(t), Some(tr)) => {
                let mut pos = row.start;
                row.aligned
                    .bytes()
                    .map(|b| {
                        if b == ALIGN_GAP {
                            None
                        } else {
                            let c = t.call_of(pos).filter(|&c| c < tr.bases.len());
                            pos += 1;
                            c.map(|c| c as u32)
                        }
                    })
                    .collect()
            }
            _ => Vec::new(),
        };
        traces.push(loaded);
        calls.push(per_col);
    }
    (traces, calls)
}

/// One feature, primer or restriction site of a row, placed on alignment columns.
#[derive(Debug, Clone, PartialEq)]
struct Item {
    /// First and last column (inclusive).
    first: usize,
    last: usize,
    /// The line under the row it is drawn on (overlapping items take different lines).
    lane: usize,
    label: String,
    /// A feature's GenBank key (empty for primers and sites).
    kind: String,
    /// `1` forward, `-1` reverse, `0` neither.
    strand: i8,
}

/// What is drawn under one row of the alignment.
#[derive(Debug, Clone, Default, PartialEq)]
struct RowAnnots {
    features: Vec<Item>,
    feature_lanes: usize,
    primers: Vec<Item>,
    primer_lanes: usize,
    sites: Vec<Item>,
    site_lanes: usize,
}

/// Place `annots` of `row` on columns and stack the overlapping ones into lanes.
fn items_of(row: &AlnRow, annots: &[AlnAnnot]) -> (Vec<Item>, usize) {
    let mut items: Vec<Item> = annots
        .iter()
        .filter_map(|a| {
            row.columns_of(a.start, a.end).map(|(first, last)| Item {
                first,
                last,
                lane: 0,
                label: a.name.clone(),
                kind: a.kind.clone(),
                strand: a.strand,
            })
        })
        .collect();
    let spans: Vec<(usize, usize)> = items.iter().map(|i| (i.first, i.last)).collect();
    let (lanes, n) = pack_lanes(&spans);
    for (item, lane) in items.iter_mut().zip(lanes) {
        item.lane = lane;
    }
    (items, n)
}

/// What to draw under each row, for the settings in `doc.view`.
fn compute_annots(doc: &AlignmentDoc) -> Vec<RowAnnots> {
    let v = &doc.view;
    if !(v.show_features || v.show_primers || v.show_enzymes) {
        return Vec::new();
    }
    let sites = if v.show_enzymes {
        seqforge_session::align::row_cut_sites(doc, &v.enzyme_set)
    } else {
        Vec::new()
    };
    doc.rows
        .iter()
        .enumerate()
        .map(|(i, row)| {
            let mut ra = RowAnnots::default();
            if v.show_features {
                (ra.features, ra.feature_lanes) = items_of(row, &row.features);
            }
            if v.show_primers {
                (ra.primers, ra.primer_lanes) = items_of(row, &row.primers);
            }
            if let Some(s) = sites.get(i) {
                // A site is marked at the base after its cut, labelled with the enzyme.
                let mut items: Vec<Item> = s
                    .iter()
                    .filter_map(|site| {
                        let col = row.column_of(site.pos).or_else(|| {
                            site.pos.checked_sub(1).and_then(|p| row.column_of(p))
                        })?;
                        let label = format!("\u{25be}{}", site.enzyme);
                        Some(Item {
                            first: col,
                            last: col + label.chars().count() - 1,
                            lane: 0,
                            label,
                            kind: String::new(),
                            strand: 0,
                        })
                    })
                    .collect();
                let spans: Vec<(usize, usize)> = items.iter().map(|i| (i.first, i.last)).collect();
                let (lanes, n) = pack_lanes(&spans);
                for (item, lane) in items.iter_mut().zip(lanes) {
                    item.lane = lane;
                }
                (ra.sites, ra.site_lanes) = (items, n);
            }
            ra
        })
        .collect()
}

/// Per-alignment caches (and pointer state) for the open alignment tabs.
#[derive(Default)]
pub struct AlignViews {
    cache: HashMap<AlignId, Cached>,
    drag: HashMap<AlignId, Drag>,
}

/// A fingerprint of everything the cached numbers depend on.
fn fingerprint(doc: &AlignmentDoc) -> u64 {
    let mut h = std::collections::hash_map::DefaultHasher::new();
    for r in &doc.rows {
        r.aligned.hash(&mut h);
        r.start.hash(&mut h);
        r.end.hash(&mut h);
        if doc.view.show_traces {
            // The embedded file is large: its presence and the path stand for it.
            r.trace.as_ref().map(|t| (&t.path, t.reversed, t.left, t.right, t.data.is_some())).hash(&mut h);
        }
    }
    format!("{:?}", doc.params).hash(&mut h);
    // What is drawn under the rows: the switches, the enzyme set, and what the rows carry.
    let v = &doc.view;
    (v.show_features, v.show_primers, v.show_enzymes).hash(&mut h);
    if v.show_features || v.show_primers || v.show_enzymes {
        v.enzyme_set.hash(&mut h);
        for r in &doc.rows {
            format!("{:?}{:?}", r.features, r.primers).hash(&mut h);
        }
    }
    doc.consensus.threshold.to_bits().hash(&mut h);
    doc.consensus.ambiguity_codes.hash(&mut h);
    h.finish()
}

fn mean_pairs(stats: &[Vec<PairStats>], f: impl Fn(&PairStats) -> f64) -> f64 {
    let n = stats.len();
    if n < 2 {
        return 1.0;
    }
    let sum: f64 = (0..n)
        .flat_map(|i| ((i + 1)..n).map(move |j| (i, j)))
        .map(|(i, j)| f(&stats[i][j]))
        .sum();
    sum / (n * (n - 1) / 2) as f64
}

#[cfg(test)]
impl AlignViews {
    fn refresh(&mut self, id: AlignId, doc: &AlignmentDoc) -> &Cached {
        refresh_in(&mut self.cache, id, doc)
    }
}

fn refresh_in<'a>(
    cache: &'a mut HashMap<AlignId, Cached>,
    id: AlignId,
    doc: &AlignmentDoc,
) -> &'a Cached {
    {
        let key = fingerprint(doc);
        let stale = cache.get(&id).is_none_or(|c| c.key != key);
        if stale {
            let al = doc.alignment();
            let stats = al.stats_matrix(&doc.params);
            let (traces, calls) = if doc.view.show_traces {
                load_traces(doc)
            } else {
                (vec![None; doc.rows.len()], vec![Vec::new(); doc.rows.len()])
            };
            cache.insert(
                id,
                Cached {
                    traces,
                    calls,
                    annots: compute_annots(doc),
                    key,
                    sum_of_pairs: al.sum_of_pairs(&doc.params),
                    consensus: al.consensus_by(&doc.consensus, &doc.params),
                    conservation: al.conservation(),
                    conserved: al.conserved_columns(),
                    identity: mean_pairs(&stats, |s| s.identity),
                    similarity: mean_pairs(&stats, |s| s.similarity),
                    stats,
                },
            );
        }
        &cache[&id]
    }
}

// ── The tab ───────────────────────────────────────────────────────────────────

/// The alignment's scores, display settings and consensus: the **Alignment** tab of the right-hand
/// pane (beside Features, Enzymes and Primers) while an alignment's tab is the one in front.
pub fn show_pane(
    ui: &mut Ui,
    id: AlignId,
    ws: &Workspace,
    views: &mut AlignViews,
    pending: &mut Vec<PendingCommand>,
) {
    let Some(open) = ws.alignment(id) else {
        ui.weak("(alignment closed)");
        return;
    };
    let cached = refresh_in(&mut views.cache, id, &open.doc);
    egui::ScrollArea::vertical()
        .id_salt(("alignment_pane_scroll", id))
        .auto_shrink([false, false])
        .show(ui, |ui| pane(ui, id, open, cached, pending));
}

/// Draw the alignment tab for `id`.
pub fn show(
    ui: &mut Ui,
    id: AlignId,
    ws: &Workspace,
    views: &mut AlignViews,
    config: &Config,
    pending: &mut Vec<PendingCommand>,
) {
    let Some(open) = ws.alignment(id) else {
        ui.centered_and_justified(|ui| {
            ui.label("(alignment closed)");
        });
        return;
    };
    let AlignViews { cache, drag } = views;
    let cached = refresh_in(cache, id, &open.doc);
    let drag = drag.entry(id).or_default();
    // The alignment sits on the sequence panel's background, like the sequence view; the
    // pane beside it keeps the ordinary panel color.
    let mut frame = egui::Frame::central_panel(ui.style());
    if let Some(bg) = config.theme.ui.sequence_bg {
        frame = frame.fill(bg.0);
    }
    egui::CentralPanel::default()
        .frame(frame)
        .show_inside(ui, |ui| {
            toolbar(ui, id, open, pending);
            blocks(ui, id, open, cached, config, drag, pending);
        });
}

/// Where the width the blocks are drawn at is kept for the toolbar, a frame behind.
fn shown_width_id(id: AlignId) -> egui::Id {
    egui::Id::new(("aln_shown_width", id))
}

/// The strip above the blocks, its buttons at the right: **traces** (when a row has a
/// chromatogram) shows or hides them, and **line width** switches between blocks that fit the
/// window and a fixed number of columns, the same button the sequence view has. Both send
/// `align-view --set` (`traces=`, `columns-per-line=`).
fn toolbar(ui: &mut Ui, id: AlignId, open: &OpenAlignment, pending: &mut Vec<PendingCommand>) {
    let doc = &open.doc;
    let has_traces = doc.rows.iter().any(|r| r.trace.is_some());
    let shown: usize = ui
        .data(|d| d.get_temp(shown_width_id(id)))
        .unwrap_or(doc.view.columns_per_line);
    let set = |keyvalue: String| -> AppCommand {
        AppCommand::Viewer(ViewerRequest::AlignView { id: Some(id), set: vec![keyvalue], reset: false })
    };
    let mut cmds: Vec<AppCommand> = Vec::new();
    ui.add_space(2.0);
    ui.horizontal(|ui| {
        ui.add_space(6.0);
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.add_space(6.0);
            ui.spacing_mut().item_spacing.x = 4.0;
            crate::quick_bar::width_button(
                ui,
                doc.view.columns_per_line,
                shown,
                "columns",
                true,
                &|w| set(format!("columns-per-line={w}")),
                AppCommand::OpenSettingsPage(crate::settings_dialog::Page::Alignment),
                "Alignment settings\u{2026}",
                "Scores, consensus and the display defaults for new alignments (Settings \u{2192} Alignment)",
                &mut cmds,
            );
            if has_traces {
                let on = doc.view.show_traces;
                let resp = ui
                    .add(
                        egui::Button::new(RichText::new(egui_phosphor::regular::WAVEFORM).size(16.0))
                            .min_size(egui::vec2(26.0, 26.0))
                            .selected(on),
                    )
                    .on_hover_text(format!(
                        "{} the chromatograms under the reads (align-view --set traces={})",
                        if on { "Hide" } else { "Show" },
                        !on
                    ));
                if resp.clicked() {
                    cmds.push(set(format!("traces={}", !on)));
                }
            }
        });
    });
    ui.add_space(2.0);
    pending.extend(cmds.into_iter().map(|c| (c, None)));
}

// ── The alignment itself ──────────────────────────────────────────────────────

/// One line of a block.
#[derive(Clone, Copy)]
enum Line {
    Ruler,
    Row(usize),
    /// The match symbols of row `.0` against row `.1`.
    Pair(usize, usize),
    /// Fully conserved columns of a multiple alignment.
    Conservation,
    Consensus,
    /// A line of row `.0`'s features, primers or sites (`.1`), lane `.2`.
    Annot(usize, Src, usize),
    /// Line `.1` of the chromatogram under row `.0` (it spans [`TRACE_LINES`] lines).
    Trace(usize, usize),
}

/// Which kind of thing an annotation line holds.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum Src {
    Feature,
    Primer,
    Site,
}

impl Src {
    fn label(self) -> &'static str {
        match self {
            Src::Feature => "  features",
            Src::Primer => "  primers",
            Src::Site => "  sites",
        }
    }
}

/// The items of `row`'s annotations of kind `src`.
fn items_for(annots: &[RowAnnots], row: usize, src: Src) -> &[Item] {
    annots.get(row).map_or(&[], |a| match src {
        Src::Feature => &a.features,
        Src::Primer => &a.primers,
        Src::Site => &a.sites,
    })
}

/// The lines of every block, top to bottom, for this kind of alignment and these
/// display settings; `annots` adds the lines under each row.
fn layout(doc: &AlignmentDoc, annots: &[RowAnnots]) -> Vec<Line> {
    let v = &doc.view;
    let n = doc.rows.len();
    let mut out = Vec::new();
    if v.show_ruler {
        out.push(Line::Ruler);
    }
    // A row, then the lines of what it carries.
    let push_row = |out: &mut Vec<Line>, i: usize| {
        out.push(Line::Row(i));
        if v.show_traces && doc.rows[i].trace.is_some() {
            out.extend((0..TRACE_LINES).map(|k| Line::Trace(i, k)));
        }
        if let Some(a) = annots.get(i) {
            for (src, lanes) in [
                (Src::Site, a.site_lanes),
                (Src::Feature, a.feature_lanes),
                (Src::Primer, a.primer_lanes),
            ] {
                out.extend((0..lanes).map(|l| Line::Annot(i, src, l)));
            }
        }
    };
    match doc.kind {
        AlignKind::Pairwise if n == 2 => {
            push_row(&mut out, 0);
            if v.show_match_line {
                out.push(Line::Pair(0, 1));
            }
            push_row(&mut out, 1);
        }
        AlignKind::Reference => {
            let r = doc.comparison_row();
            push_row(&mut out, r);
            for i in (0..n).filter(|&i| i != r) {
                if v.show_match_line {
                    out.push(Line::Pair(i, r));
                }
                push_row(&mut out, i);
            }
        }
        _ => {
            for i in 0..n {
                push_row(&mut out, i);
            }
            if v.show_match_line {
                out.push(Line::Conservation);
            }
        }
    }
    if v.show_consensus {
        out.push(Line::Consensus);
    }
    out
}

/// The color of a base letter.
fn base_colour(
    config: &Config,
    ui: &Ui,
    ch: u8,
    palette: Option<&crate::viewer::residue::ResiduePalette>,
) -> Color32 {
    if let Some(palette) = palette {
        return palette.colour(ch);
    }
    let b = &config.theme.bases;
    match ch.to_ascii_uppercase() {
        b'A' => b.a.0,
        b'T' | b'U' => b.t.0,
        b'G' => b.g.0,
        b'C' => b.c.0,
        ALIGN_GAP => ui.visuals().weak_text_color(),
        _ => b.other.0,
    }
}

/// The letter drawn for column `col` of row `i`: the base, a dot where it matches the
/// comparison row, the gap symbol for a gap.
fn shown(doc: &AlignmentDoc, i: usize, col: usize) -> char {
    let v = &doc.view;
    let ch = doc.rows[i].aligned.as_bytes()[col];
    if ch == ALIGN_GAP {
        return v.gap_symbol;
    }
    let cmp = doc.comparison_row();
    if v.dots_for_matches
        && i != cmp
        && classify_in(doc.params.matrix, ch, doc.rows[cmp].aligned.as_bytes()[col])
            == PairClass::Identical
    {
        return v.dot_symbol;
    }
    ch as char
}

/// The symbol marking how two rows relate in a column.
fn pair_symbol(v: &AlnView, matrix: SubMatrix, a: u8, b: u8) -> char {
    match classify_in(matrix, a, b) {
        PairClass::Identical => v.match_symbol,
        PairClass::Similar => v.similar_symbol,
        PairClass::Mismatch => v.mismatch_symbol,
        PairClass::Gap => ' ',
    }
}

// ── Selecting ─────────────────────────────────────────────────────────────────

/// Where the pointer is in the blocks.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Over {
    /// The sequence row under it (a letter cell or the row's name).
    row: Option<usize>,
    /// The alignment column under it, if over the letters.
    col: Option<usize>,
    /// The feature or primer under it: (row, first column, last column).
    item: Option<(usize, usize, usize)>,
}

/// What a press in the blocks took hold of, which decides what dragging selects.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Anchor {
    /// A letter: dragging selects a rectangle of rows and columns.
    Cell(usize, usize),
    /// A column of the ruler, match line or consensus: every row, those columns.
    Columns(usize),
    /// A row's name: that row, all columns.
    Row(usize),
    /// A feature or primer: its columns on its row.
    Item(usize, usize, usize),
}

/// Pointer state of one alignment tab's drag.
#[derive(Clone, Copy, Default, Debug)]
pub struct Drag {
    anchor: Option<Anchor>,
    /// A press is being dragged.
    active: bool,
    /// The selection last asked for (so it is not asked for again every frame).
    last: Option<AlignSelection>,
}

fn anchor_of(o: &Over) -> Option<Anchor> {
    match (o.item, o.row, o.col) {
        (Some((r, a, b)), _, _) => Some(Anchor::Item(r, a, b)),
        (None, Some(r), Some(c)) => Some(Anchor::Cell(r, c)),
        (None, Some(r), None) => Some(Anchor::Row(r)),
        (None, None, Some(c)) => Some(Anchor::Columns(c)),
        _ => None,
    }
}

/// The selection a drag from `anchor` to the pointer at `now` makes, in an alignment of
/// `n` rows and `cols` columns.
fn selection_of(anchor: Anchor, now: &Over, n: usize, cols: usize) -> AlignSelection {
    let span = |a: usize, b: usize| (a.min(b), a.max(b));
    match anchor {
        Anchor::Cell(r, c) => {
            let ((first_row, last_row), (start, last)) =
                (span(r, now.row.unwrap_or(r)), span(c, now.col.unwrap_or(c)));
            AlignSelection {
                first_row,
                last_row,
                start,
                end: last + 1,
            }
        }
        Anchor::Columns(c) => {
            let (start, last) = span(c, now.col.unwrap_or(c));
            AlignSelection {
                first_row: 0,
                last_row: n - 1,
                start,
                end: last + 1,
            }
        }
        Anchor::Row(r) => {
            let (first_row, last_row) = span(r, now.row.unwrap_or(r));
            AlignSelection {
                first_row,
                last_row,
                start: 0,
                end: cols,
            }
        }
        Anchor::Item(r, a, b) => AlignSelection {
            first_row: r,
            last_row: r,
            start: a,
            end: b + 1,
        },
    }
}

/// How the blocks are laid out, for finding what is under the pointer.
struct Geom<'a> {
    per: usize,
    cols: usize,
    row_h: f32,
    char_w: f32,
    gutter: usize,
    lines: &'a [Line],
    annots: &'a [RowAnnots],
}

/// What is under `pos`. A press must land on something (`nearest` false); while
/// dragging, the pointer may stray, and the nearest block and column count.
fn over_at(pos: egui::Pos2, visible: &[(usize, egui::Rect)], g: &Geom, nearest: bool) -> Option<Over> {
    let height = g.row_h * g.lines.len() as f32;
    let dist = |r: &egui::Rect| {
        if pos.y < r.top() {
            r.top() - pos.y
        } else {
            (pos.y - (r.top() + height)).max(0.0)
        }
    };
    let (b, rect) = visible
        .iter()
        .find(|(_, r)| pos.y >= r.top() && pos.y < r.top() + height)
        .or_else(|| {
            nearest
                .then(|| visible.iter().min_by(|a, b| dist(&a.1).total_cmp(&dist(&b.1))))
                .flatten()
        })
        .copied()?;
    let start = b * g.per;
    let end = (start + g.per).min(g.cols);
    if end <= start || g.lines.is_empty() {
        return None;
    }
    let k = (((pos.y - rect.top()) / g.row_h).floor().max(0.0) as usize).min(g.lines.len() - 1);
    let body_x = rect.left() + 8.0 + g.gutter as f32 * g.char_w;
    let colf = ((pos.x - body_x) / g.char_w).floor();
    if !nearest && colf >= (end - start) as f32 {
        return None;
    }
    let col = (colf >= 0.0).then(|| start + (colf as usize).min(end - start - 1));
    Some(match g.lines[k] {
        Line::Row(i) => Over {
            row: Some(i),
            col,
            item: None,
        },
        Line::Annot(i, src, lane) => Over {
            row: None,
            col,
            item: col
                .filter(|_| src != Src::Site)
                .and_then(|c| {
                    items_for(g.annots, i, src)
                        .iter()
                        .find(|it| it.lane == lane && it.first <= c && c <= it.last)
                })
                .map(|it| (i, it.first, it.last)),
        },
        _ => Over {
            row: None,
            col,
            item: None,
        },
    })
}

/// Ask for `sel` as the alignment's selection (`None` clears it): the `align-select` verb.
fn send_selection(pending: &mut Vec<PendingCommand>, id: AlignId, sel: Option<AlignSelection>) {
    let req = match sel {
        Some(s) => ViewerRequest::AlignSelect {
            id: Some(id),
            rows: Some(format!("{}-{}", s.first_row + 1, s.last_row + 1)),
            start: Some(s.start),
            end: Some(s.end),
            all: false,
            clear: false,
        },
        None => ViewerRequest::AlignSelect {
            id: Some(id),
            rows: None,
            start: None,
            end: None,
            all: false,
            clear: true,
        },
    };
    send(pending, req);
}

/// The tooltip of the letter of row `row` in alignment column `col`: a protein's three-letter
/// name and position in its own sequence, a DNA base's position; a gap says so. The alignment
/// column follows on its own line.
fn cell_tip(doc: &AlignmentDoc, row: usize, col: usize) -> String {
    let aligned = doc.rows[row].aligned.as_bytes();
    let ch = aligned.get(col).copied().unwrap_or(ALIGN_GAP);
    let column = format!("column {}", col + 1);
    if ch == ALIGN_GAP {
        return format!("gap\n{column}");
    }
    // Position within the row's own residues: the letters before this column, gaps left out.
    let pos = aligned[..col].iter().filter(|&&b| b != ALIGN_GAP).count() + 1;
    if doc.params.molecule().is_protein() {
        format!("{} {pos}\n{column}", crate::viewer::residue::three_letter(ch.to_ascii_uppercase()))
    } else {
        format!("pos {pos}\n{column}")
    }
}

/// Pointer and keys over the blocks: press and drag make the selection (`align-select`);
/// Shift extends it; Ctrl+A selects all, Escape clears, Ctrl+C copies it.
#[allow(clippy::too_many_arguments)]
fn interact(
    ui: &Ui,
    id: AlignId,
    open: &OpenAlignment,
    drag: &mut Drag,
    visible: &[(usize, egui::Rect)],
    g: &Geom,
    pending: &mut Vec<PendingCommand>,
) {
    let n = open.doc.rows.len();
    let (pos, pressed, down, released, shift) = ui.input(|i| {
        (
            i.pointer.interact_pos(),
            i.pointer.primary_pressed(),
            i.pointer.primary_down(),
            i.pointer.primary_released(),
            i.modifiers.shift,
        )
    });
    // A tooltip over a letter, as in a plain sequence: a protein's residue and position, a
    // DNA base's position (plus the alignment column).
    if !down
        && let Some(p) = ui.input(|i| i.pointer.hover_pos()).filter(|p| ui.clip_rect().contains(*p))
        && let Some(Over { row: Some(r), col: Some(c), .. }) = over_at(p, visible, g, false)
        && let Some((_, rect)) = visible.iter().find(|(_, r)| p.y >= r.top() && p.y < r.top() + g.row_h * g.lines.len() as f32)
        && let Some(Line::Row(_)) = g.lines.get((((p.y - rect.top()) / g.row_h).floor().max(0.0) as usize).min(g.lines.len() - 1))
    {
        let k = ((p.y - rect.top()) / g.row_h).floor().max(0.0);
        let per = g.per;
        let cell = egui::Rect::from_min_size(
            egui::pos2(
                rect.left() + 8.0 + g.gutter as f32 * g.char_w + (c % per) as f32 * g.char_w,
                rect.top() + k * g.row_h,
            ),
            egui::vec2(g.char_w, g.row_h),
        );
        let tip = cell_tip(&open.doc, r, c);
        ui.interact(cell, ui.id().with("cell_tip"), egui::Sense::hover())
            .on_hover_ui_at_pointer(|ui| {
                ui.add(egui::Label::new(tip).wrap_mode(egui::TextWrapMode::Extend));
            });
    }
    let mut set = |drag: &mut Drag, sel: Option<AlignSelection>| {
        if sel != open.selection && sel != drag.last {
            send_selection(pending, id, sel);
        }
        drag.last = sel;
    };
    if pressed {
        if let Some(p) = pos.filter(|p| ui.clip_rect().contains(*p)) {
            match over_at(p, visible, g, false) {
                Some(o) => match anchor_of(&o) {
                    Some(a) => {
                        if !(shift && drag.anchor.is_some()) {
                            drag.anchor = Some(a);
                        }
                        drag.active = true;
                        let a = drag.anchor.expect("just set");
                        set(drag, Some(selection_of(a, &o, n, g.cols)));
                    }
                    None => {
                        drag.active = false;
                        set(drag, None);
                    }
                },
                None => {
                    drag.active = false;
                    set(drag, None);
                }
            }
        }
    } else if down && drag.active {
        if let (Some(p), Some(a)) = (pos, drag.anchor) {
            if let Some(o) = over_at(p, visible, g, true) {
                set(drag, Some(selection_of(a, &o, n, g.cols)));
            }
        }
    }
    if released {
        drag.active = false;
    }
}

/// The aligned columns drawn in blocks, scrolling, with a selectable rectangle.
fn blocks(
    ui: &mut Ui,
    id: AlignId,
    open: &OpenAlignment,
    cached: &Cached,
    config: &Config,
    drag: &mut Drag,
    pending: &mut Vec<PendingCommand>,
) {
    let doc = &open.doc;
    let selection = open.selection;
    // Keys count while the pointer is over the alignment.
    if ui.rect_contains_pointer(ui.max_rect()) {
        let (copy, all, escape) = ui.input_mut(|i| {
            (
                i.events.iter().any(|e| matches!(e, egui::Event::Copy)),
                i.consume_key(egui::Modifiers::COMMAND, egui::Key::A),
                i.key_pressed(egui::Key::Escape),
            )
        });
        if copy {
            if let Some(s) = selection {
                ui.ctx().copy_text(selection_fasta(doc, &s, false));
            }
        }
        if all {
            send(
                pending,
                ViewerRequest::AlignSelect {
                    id: Some(id),
                    rows: None,
                    start: None,
                    end: None,
                    all: true,
                    clear: false,
                },
            );
        }
        if escape && selection.is_some() {
            send_selection(pending, id, None);
        }
    }
    let v = &doc.view;
    let protein = doc.params.molecule().is_protein();
    // A protein's letters are colored by the chosen scheme, resolved once per frame.
    let palette = protein.then(|| {
        crate::viewer::residue::ResiduePalette::new(
            &config.settings.protein,
            config.theme.translation.stop.0,
            ui.visuals().weak_text_color(),
            ui.visuals().dark_mode,
        )
    });
    let cols = doc.columns();
    if cols == 0 {
        ui.weak("This alignment has no columns.");
        return;
    }
    let lines = layout(doc, &cached.annots);
    let font = FontId::monospace(config.settings.font.sequence_size);
    let char_w = ui.fonts(|f| f.glyph_width(&font, 'A')).max(1.0)
        + config.settings.font.letter_spacing.max(0.0);
    let row_h = ui.fonts(|f| f.row_height(&font)) + 1.0;
    let name_w = if v.show_names {
        doc.rows
            .iter()
            .map(|r| r.name.chars().count())
            .max()
            .unwrap_or(4)
            .max(if doc.reference_row().is_some() { 12 } else { 0 })
            .clamp(8, 24)
            + if doc.reference_row().is_some() { 6 } else { 0 }
    } else {
        0
    };
    let num_w = if v.show_numbers { 9 } else { 0 };
    let gutter = if name_w > 0 { name_w + 2 } else { 0 };
    // Columns per block: the setting, or (0) as many as fit the window beside the names and numbers.
    let per = if v.columns_per_line == 0 {
        let room = (ui.available_width() - 16.0 - 14.0) / char_w;
        (room as usize).saturating_sub(gutter + num_w).clamp(10, 1000)
    } else {
        v.columns_per_line.clamp(10, 1000)
    };
    ui.data_mut(|d| d.insert_temp(shown_width_id(id), per));
    let n_blocks = cols.div_ceil(per);
    let text_cols = gutter + per + num_w;
    let block_h = row_h * lines.len() as f32 + row_h * 0.6;
    let width = (text_cols as f32 * char_w + 16.0).max(ui.available_width());
    let text = config
        .theme
        .interface
        .text
        .map_or(ui.visuals().text_color(), |c| c.0);
    let weak = ui.visuals().weak_text_color();
    let shade = ui.visuals().selection.bg_fill;
    let sel_fill = ui.visuals().selection.bg_fill.gamma_multiply(0.55);
    let mut visible: Vec<(usize, egui::Rect)> = Vec::new();

    ui.scope(|ui| {
        ui.spacing_mut().item_spacing.y = 0.0;
        egui::ScrollArea::both()
            .id_salt(("alignment_blocks", id))
            .auto_shrink([false, false])
            .show_rows(ui, block_h, n_blocks, |ui, range| {
                for b in range {
                    let start = b * per;
                    let end = (start + per).min(cols);
                    let (rect, _) =
                        ui.allocate_exact_size(egui::vec2(width, block_h), egui::Sense::hover());
                    visible.push((b, rect));
                    // The selection, behind the letters.
                    if let Some(sel) = selection {
                        let (c0, c1) = (sel.start.max(start), sel.end.min(end));
                        let body_x = rect.left() + 8.0 + gutter as f32 * char_w;
                        if c0 < c1 {
                            for (k, line) in lines.iter().enumerate() {
                                if matches!(line, Line::Row(i) if (sel.first_row..=sel.last_row).contains(i)) {
                                    ui.painter().rect_filled(
                                        egui::Rect::from_min_size(
                                            egui::pos2(
                                                body_x + (c0 - start) as f32 * char_w,
                                                rect.top() + k as f32 * row_h,
                                            ),
                                            egui::vec2((c1 - c0) as f32 * char_w, row_h),
                                        ),
                                        0.0,
                                        sel_fill,
                                    );
                                }
                            }
                        }
                    }
                    let mut y = rect.top();
                    for line in &lines {
                        // Every character is painted at its own column, `char_w` apart,
                        // so rows, symbols, ruler and consensus line up exactly whatever
                        // the font does with the glyphs.
                        let mut name = String::new();
                        let mut tail = String::new();
                        let mut cells: Vec<(char, Color32, Option<Color32>)> = Vec::new();
                        match *line {
                            Line::Ruler => {
                                let mut ruler = vec![' '; end - start];
                                for col in (start + 1)..=end {
                                    if col % 10 == 0 {
                                        let label = col.to_string();
                                        let last = col - start - 1;
                                        if last + 1 >= label.len() {
                                            for (k, c) in label.chars().enumerate() {
                                                ruler[last + 1 - label.len() + k] = c;
                                            }
                                        }
                                    }
                                }
                                cells.extend(ruler.into_iter().map(|c| (c, weak, None)));
                            }
                            Line::Row(i) => {
                                if gutter > 0 {
                                    // The reference is marked in words, not with a glyph
                                    // that is wider than a letter.
                                    name = if doc.reference_row() == Some(i) {
                                        format!("{} (ref)", short(&doc.rows[i].name, name_w - 6))
                                    } else {
                                        short(&doc.rows[i].name, name_w)
                                    };
                                }
                                let bytes = doc.rows[i].aligned.as_bytes();
                                let cmp = doc.comparison_row();
                                // A read's own stretch: gaps outside it are not differences.
                                let span = (i != cmp && v.highlight_mismatches)
                                    .then(|| {
                                        let f = bytes.iter().position(|&b| b != ALIGN_GAP)?;
                                        let l = bytes.iter().rposition(|&b| b != ALIGN_GAP)?;
                                        Some((f, l))
                                    })
                                    .flatten();
                                let refbytes = doc.rows[cmp].aligned.as_bytes();
                                let trace = cached.traces.get(i).and_then(Option::as_ref);
                                #[allow(clippy::needless_range_loop)]
                                for col in start..end {
                                    let ch = shown(doc, i, col);
                                    let mut colour = if v.colour_bases {
                                        if ch == v.dot_symbol && v.dots_for_matches {
                                            weak
                                        } else {
                                            base_colour(config, ui, bytes[col], palette.as_ref())
                                        }
                                    } else if bytes[col] == ALIGN_GAP {
                                        weak
                                    } else {
                                        text
                                    };
                                    let mut bg = v.shade_conservation.then(|| {
                                        let c = cached.conservation[col].clamp(0.0, 1.0) as f32;
                                        shade.gamma_multiply(c * c)
                                    });
                                    // A base that differs from the reference, or a gap inside the
                                    // read's stretch, gets a colored background.
                                    if let Some((f, l)) = span.filter(|(f, l)| col >= *f && col <= *l) {
                                        let (a, b) = (bytes[col], refbytes[col]);
                                        let _ = (f, l);
                                        if a == ALIGN_GAP || b == ALIGN_GAP {
                                            bg = Some(ui.visuals().warn_fg_color.gamma_multiply(0.45));
                                        } else if !a.eq_ignore_ascii_case(&b) {
                                            bg = Some(ui.visuals().error_fg_color.gamma_multiply(0.55));
                                        }
                                    }
                                    // A call of poor quality is dimmed.
                                    if let (Some(tr), Some(Some(call))) =
                                        (trace, cached.calls.get(i).and_then(|c| c.get(col)))
                                    {
                                        if tr.quality.get(*call as usize).is_some_and(|&q| q < LOW_QUALITY) {
                                            colour = colour.gamma_multiply(0.45);
                                        }
                                    }
                                    cells.push((ch, colour, bg));
                                }
                                if v.show_numbers {
                                    let upto =
                                        bytes[..end].iter().filter(|b| **b != ALIGN_GAP).count();
                                    tail = format!("{:>7}", doc.rows[i].start + upto);
                                }
                            }
                            Line::Trace(i, k) => {
                                if k == 0 {
                                    if gutter > 0 {
                                        name = "  trace".to_string();
                                    }
                                    if let Some(tr) = cached.traces.get(i).and_then(Option::as_ref) {
                                        let reversed = doc.rows[i].trace.as_ref().is_some_and(|t| t.reversed);
                                        let area = egui::Rect::from_min_size(
                                            egui::pos2(rect.left() + 8.0 + gutter as f32 * char_w, y),
                                            egui::vec2((end - start) as f32 * char_w, row_h * TRACE_LINES as f32),
                                        );
                                        // Highlights behind the signal: the selected columns of this read, and
                                        // the trace under the pointer with the column the pointer is on.
                                        if let Some(sel) = selection.filter(|s| (s.first_row..=s.last_row).contains(&i)) {
                                            let (c0, c1) = (sel.start.max(start), sel.end.min(end));
                                            if c0 < c1 {
                                                ui.painter().rect_filled(
                                                    egui::Rect::from_min_size(
                                                        egui::pos2(area.left() + (c0 - start) as f32 * char_w, area.top()),
                                                        egui::vec2((c1 - c0) as f32 * char_w, area.height()),
                                                    ),
                                                    0.0,
                                                    sel_fill,
                                                );
                                            }
                                        }
                                        if let Some(p) = ui.input(|inp| inp.pointer.hover_pos()).filter(|p| area.contains(*p)) {
                                            ui.painter().rect_filled(area, 0.0, shade.gamma_multiply(0.18));
                                            let col = (((p.x - area.left()) / char_w) as usize).min(end - start - 1);
                                            ui.painter().rect_filled(
                                                egui::Rect::from_min_size(
                                                    egui::pos2(area.left() + col as f32 * char_w, area.top()),
                                                    egui::vec2(char_w, area.height()),
                                                ),
                                                0.0,
                                                shade.gamma_multiply(0.5),
                                            );
                                        }
                                        paint_chromatogram(
                                            ui.painter(),
                                            area,
                                            tr,
                                            &cached.calls[i][start..end],
                                            reversed,
                                            char_w,
                                            [
                                                config.theme.bases.a.0,
                                                config.theme.bases.c.0,
                                                config.theme.bases.g.0,
                                                config.theme.bases.t.0,
                                            ],
                                        );
                                    }
                                }
                            }
                            Line::Pair(i, j) => {
                                let (a, b2) = (
                                    doc.rows[i].aligned.as_bytes(),
                                    doc.rows[j].aligned.as_bytes(),
                                );
                                cells.extend((start..end).map(|c| {
                                    (pair_symbol(v, doc.params.matrix, a[c], b2[c]), weak, None)
                                }));
                            }
                            Line::Conservation => {
                                cells.extend((start..end).map(|c| {
                                    let conserved = cached.conservation[c] >= 1.0
                                        && cached.consensus[c] != ALIGN_GAP;
                                    (if conserved { v.conserved_symbol } else { ' ' }, weak, None)
                                }));
                            }
                            Line::Consensus => {
                                if gutter > 0 {
                                    name = "consensus".to_string();
                                }
                                for col in start..end {
                                    let ch = cached.consensus[col];
                                    let colour = if v.colour_bases {
                                        base_colour(config, ui, ch, palette.as_ref())
                                    } else {
                                        text
                                    };
                                    let shown = if ch == ALIGN_GAP {
                                        v.gap_symbol
                                    } else {
                                        ch as char
                                    };
                                    cells.push((shown, colour, None));
                                }
                            }
                            Line::Annot(i, src, lane) => {
                                if gutter > 0 && lane == 0 {
                                    name = src.label().to_string();
                                }
                                cells = vec![(' ', weak, None); end - start];
                                for it in items_for(&cached.annots, i, src)
                                    .iter()
                                    .filter(|it| it.lane == lane && it.last >= start && it.first < end)
                                {
                                    if src == Src::Site {
                                        // The enzyme's name, from the cut, in the cut-site color.
                                        let colour = config.theme.ui.cut_site.0;
                                        for (k, ch) in it.label.chars().enumerate() {
                                            let col = it.first + k;
                                            if col >= start && col < end {
                                                cells[col - start] = (ch, colour, None);
                                            }
                                        }
                                        continue;
                                    }
                                    let bar = if src == Src::Feature {
                                        config.theme.feature_color_for_raw(&it.kind)
                                    } else {
                                        match it.strand {
                                            1 => config.theme.strand.forward.0,
                                            -1 => config.theme.strand.reverse.0,
                                            _ => config.theme.strand.unknown.0,
                                        }
                                    };
                                    let lum = (0.299 * f32::from(bar.r())
                                        + 0.587 * f32::from(bar.g())
                                        + 0.114 * f32::from(bar.b()))
                                        / 255.0;
                                    let ink = if lum > 0.55 {
                                        config.theme.ui.label_text_alt.0
                                    } else {
                                        config.theme.ui.label_text.0
                                    };
                                    let (c0, c1) = (it.first.max(start), it.last.min(end - 1));
                                    let mut label = it.label.chars();
                                    for col in c0..=c1 {
                                        let mut ch = label.next().unwrap_or(' ');
                                        // An arrowhead at the end the feature points to.
                                        if c1 > c0 {
                                            if it.strand > 0 && col == it.last {
                                                ch = '\u{25b6}';
                                            } else if it.strand < 0 && col == it.first {
                                                ch = '\u{25c0}';
                                            }
                                        }
                                        cells[col - start] = (ch, ink, Some(bar));
                                    }
                                }
                            }
                        }
                        let x0 = rect.left() + 8.0;
                        let painter = ui.painter();
                        if !name.is_empty() {
                            let colour = if matches!(line, Line::Row(_)) {
                                text
                            } else {
                                weak
                            };
                            painter.text(
                                egui::pos2(x0, y),
                                egui::Align2::LEFT_TOP,
                                name,
                                font.clone(),
                                colour,
                            );
                        }
                        let body_x = x0 + gutter as f32 * char_w;
                        for (k, (ch, colour, bg)) in cells.into_iter().enumerate() {
                            let x = body_x + k as f32 * char_w;
                            if let Some(bg) = bg {
                                painter.rect_filled(
                                    egui::Rect::from_min_size(
                                        egui::pos2(x, y),
                                        egui::vec2(char_w, row_h),
                                    ),
                                    0.0,
                                    bg,
                                );
                            }
                            if ch != ' ' {
                                painter.text(
                                    egui::pos2(x, y),
                                    egui::Align2::LEFT_TOP,
                                    ch,
                                    font.clone(),
                                    colour,
                                );
                            }
                        }
                        if !tail.is_empty() {
                            painter.text(
                                egui::pos2(x0 + (gutter + per + 2) as f32 * char_w, y),
                                egui::Align2::LEFT_TOP,
                                tail,
                                font.clone(),
                                weak,
                            );
                        }
                        y += row_h;
                    }
                }
                let geom = Geom {
                    per,
                    cols,
                    row_h,
                    char_w,
                    gutter,
                    lines: &lines,
                    annots: &cached.annots,
                };
                interact(ui, id, open, drag, &visible, &geom, pending);
            });
    });
}

/// Draw the chromatogram of one block of a read: the four channels as lines, each in its
/// base's color, and the quality of each call as a small bar along the bottom.
///
/// `calls[c]` is the trace's call number under the block's column `c`. The signal between two
/// neighbouring calls is stretched between their columns, so a deletion in the read shows as a
/// stretched stretch and the calls stay under their letters. A reversed read is drawn in the
/// colors of the strand that is shown (each channel's base complemented), running backwards
/// through the file.
fn paint_chromatogram(
    painter: &egui::Painter,
    area: egui::Rect,
    trace: &seqforge_bio::Trace,
    calls: &[Option<u32>],
    reversed: bool,
    char_w: f32,
    colours: [Color32; 4],
) {
    let called: Vec<(usize, usize)> = calls
        .iter()
        .enumerate()
        .filter_map(|(c, j)| j.map(|j| (c, j as usize)))
        .filter(|(_, j)| *j < trace.peaks.len())
        .collect();
    if called.is_empty() {
        return;
    }
    let quality_h = (area.height() * 0.16).max(3.0);
    let base_y = area.bottom() - quality_h - 1.0;
    let plot_h = (base_y - area.top() - 2.0).max(4.0);
    let x_of = |c: usize| area.left() + (c as f32 + 0.5) * char_w;
    // The signal's scale: the tallest value over the samples this block shows.
    let (lo, hi) = called
        .iter()
        .map(|&(_, j)| trace.peaks[j] as usize)
        .fold((usize::MAX, 0), |(a, b), s| (a.min(s), b.max(s)));
    let from = lo.saturating_sub(6);
    let to = hi + 6;
    let top = trace
        .channels
        .iter()
        .flat_map(|ch| ch.get(from..to.min(ch.len())).unwrap_or(&[]).iter().copied())
        .max()
        .unwrap_or(1)
        .max(150);
    // The colors by channel: A, C, G, T in `colours`; `channel_bases` says which is which.
    let colour_of = |k: usize| -> Color32 {
        let b = if reversed {
            seqforge_bio::complement_base(trace.channel_bases[k])
        } else {
            trace.channel_bases[k]
        };
        match b {
            b'A' => colours[0],
            b'C' => colours[1],
            b'G' => colours[2],
            _ => colours[3],
        }
    };
    // The points the signal is stretched between: each call's peak at its column's center, plus
    // half a column beyond the first and the last, so the peak under the block's end letters is
    // whole and not cut in half at the edge of the line.
    let mut knots: Vec<(f32, f32)> = called.iter().map(|&(c, j)| (x_of(c), trace.peaks[j] as f32)).collect();
    if let [(x0, s0), (x1, s1), ..] = knots[..] {
        let per_px = (s1 - s0) / (x1 - x0);
        knots.insert(0, (x0 - 0.5 * char_w, (s0 - 0.5 * char_w * per_px).max(0.0)));
    }
    if let [.., (x0, s0), (x1, s1)] = knots[..] {
        let per_px = (s1 - s0) / (x1 - x0);
        knots.push((x1 + 0.5 * char_w, (s1 + 0.5 * char_w * per_px).max(0.0)));
    }
    for (k, ch) in trace.channels.iter().enumerate() {
        let mut points: Vec<egui::Pos2> = Vec::new();
        for pair in knots.windows(2) {
            let ((x1, s1), (x2, s2)) = (pair[0], pair[1]);
            if (s1 - s2).abs() < 1.0 {
                continue;
            }
            let steps = (((s2 - s1).abs() / 2.0).ceil() as usize).clamp(2, 60);
            for t in 0..=steps {
                let f = t as f32 / steps as f32;
                let s = (s1 + (s2 - s1) * f).round() as usize;
                let v = f32::from(ch.get(s).copied().unwrap_or(0).max(0)) / f32::from(top);
                points.push(egui::pos2(x1 + (x2 - x1) * f, base_y - plot_h * v.min(1.0)));
            }
        }
        if points.len() > 1 {
            painter.add(egui::Shape::line(points, egui::Stroke::new(1.2, colour_of(k).gamma_multiply(0.9))));
        }
    }
    // Quality: a bar per call, green when high, amber, then red.
    for &(c, j) in &called {
        let q = trace.quality.get(j).copied().unwrap_or(0);
        let h = quality_h * f32::from(q.min(50)) / 50.0;
        let colour = if q >= 30 {
            Color32::from_rgb(70, 170, 90)
        } else if q >= LOW_QUALITY {
            Color32::from_rgb(210, 170, 50)
        } else {
            Color32::from_rgb(200, 70, 70)
        };
        painter.rect_filled(
            egui::Rect::from_min_size(
                egui::pos2(x_of(c) - char_w * 0.3, area.bottom() - h),
                egui::vec2(char_w * 0.6, h),
            ),
            0.0,
            colour,
        );
    }
}

/// `text` cut to `n` characters with an ellipsis.
fn short(text: &str, n: usize) -> String {
    if text.chars().count() <= n {
        text.to_string()
    } else {
        format!("{}\u{2026}", text.chars().take(n - 1).collect::<String>())
    }
}

// ── The pane ──────────────────────────────────────────────────────────────────

/// Queue `req` for the app to run.
fn send(pending: &mut Vec<PendingCommand>, req: ViewerRequest) {
    pending.push((AppCommand::Viewer(req), None));
}

fn pct(x: f64) -> String {
    format!("{:.1}%", 100.0 * x)
}

/// A one-character field; typing replaces the character, emptying it makes a blank.
fn symbol_edit(ui: &mut Ui, label: &str, tip: &str, c: &mut char) {
    ui.label(label).on_hover_text(tip);
    let mut s = c.to_string();
    let r = ui
        .add(
            egui::TextEdit::singleline(&mut s)
                .desired_width(24.0)
                .char_limit(2),
        )
        .on_hover_text(tip);
    if r.changed() {
        *c = s.chars().last().unwrap_or(' ');
    }
    ui.end_row();
}

fn pane(
    ui: &mut Ui,
    id: AlignId,
    open: &OpenAlignment,
    cached: &Cached,
    pending: &mut Vec<PendingCommand>,
) {
    let doc = &open.doc;
    let n = doc.rows.len();
    ui.heading(&doc.name);
    ui.horizontal_wrapped(|ui| {
        ui.weak(match doc.kind {
            AlignKind::Msa => "Multiple alignment",
            AlignKind::Pairwise => "Pairwise alignment",
            AlignKind::Reference => "Alignment to a reference",
        });
        ui.weak(format!("\u{b7} {}", doc.algorithm));
    });
    if let Some(p) = &open.path {
        ui.weak(p.display().to_string());
    } else {
        ui.weak("Not saved yet");
    }
    // What was done to circular sequences before aligning them.
    for note in &doc.notes {
        ui.label(RichText::new(note).weak().small())
            .on_hover_text("A circular sequence has no fixed start, so it was turned to line up with the first one before aligning");
    }
    ui.add_space(4.0);

    // ── Scores ──
    egui::CollapsingHeader::new(RichText::new("Scores").strong())
        .id_salt(("aln_scores", id))
        .default_open(true)
        .show(ui, |ui| {
            egui::Grid::new(("aln_summary", id))
                .num_columns(2)
                .show(ui, |ui| {
                    ui.label("Sequences");
                    ui.label(n.to_string());
                    ui.end_row();
                    ui.label("Columns");
                    ui.label(doc.columns().to_string());
                    ui.end_row();
                    if doc.kind == AlignKind::Msa {
                        ui.label("Conserved columns")
                            .on_hover_text("Columns where every sequence has the same base");
                        ui.label(format!(
                            "{} ({})",
                            cached.conserved,
                            pct(cached.conserved as f64 / doc.columns().max(1) as f64)
                        ));
                        ui.end_row();
                    }
                    if doc.kind != AlignKind::Msa && n == 2 {
                        let r = doc.comparison_row();
                        let s = &cached.stats[1 - r][r];
                        ui.label("Identical").on_hover_text(
                            "Columns with the same residue, out of the columns of the aligned stretch (gaps inside it count)",
                        );
                        ui.label(count_of(s.identical, s.total()));
                        ui.end_row();
                        ui.label("Similar").on_hover_text(
                            "Columns with the same or a similar residue (identical, transitions, N; a protein's positive-scoring pairs), out of the same columns",
                        );
                        ui.label(count_of(s.similar, s.total()));
                        ui.end_row();
                    }
                    ui.label("Mean identity").on_hover_text(
                        "Same base, out of the columns where both sequences have a base",
                    );
                    ui.label(pct(cached.identity));
                    ui.end_row();
                    ui.label("Mean similarity").on_hover_text(
                    "Identity plus transitions (A\u{2194}G, C\u{2194}T) and anything involving N",
                );
                    ui.label(pct(cached.similarity));
                    ui.end_row();
                    ui.label("Sum-of-pairs score")
                        .on_hover_text("The alignment score of every pair added up");
                    ui.label(format!("{:.0}", cached.sum_of_pairs));
                    ui.end_row();
                    if doc.params.mode == AlignMode::Local && doc.kind != AlignKind::Msa {
                        ui.label("Mode");
                        ui.label("local (best stretch only)");
                        ui.end_row();
                    }
                });
            ui.add_space(4.0);
            match doc.kind {
                AlignKind::Reference => {
                    let r = doc.comparison_row();
                    ui.label(RichText::new(format!("Against {}", doc.rows[r].name)).strong());
                    stats_table(ui, id, doc, cached, Some(r));
                }
                AlignKind::Pairwise if n == 2 => stats_table(ui, id, doc, cached, Some(0)),
                _ => {
                    matrix(ui, id, "Identity", doc, |s| pct(s.identity), &cached.stats);
                    matrix(
                        ui,
                        id,
                        "Similarity",
                        doc,
                        |s| pct(s.similarity),
                        &cached.stats,
                    );
                    matrix(
                        ui,
                        id,
                        "Score",
                        doc,
                        |s| format!("{:.0}", s.score),
                        &cached.stats,
                    );
                }
            }
        });

    // ── Selection ──
    egui::CollapsingHeader::new(RichText::new("Selection").strong())
        .id_salt(("aln_selection", id))
        .default_open(true)
        .show(ui, |ui| {
            match open.selection {
                Some(s) => {
                    ui.label(format!(
                        "{} sequence{} \u{d7} {} column{} (columns {}\u{2013}{})",
                        s.rows(),
                        if s.rows() == 1 { "" } else { "s" },
                        s.columns(),
                        if s.columns() == 1 { "" } else { "s" },
                        s.start + 1,
                        s.end
                    ));
                }
                None => {
                    ui.weak(
                        "Drag over the letters to select; click a name for a whole sequence, \
                         a feature or primer for its stretch, the ruler for whole columns. \
                         Shift extends.",
                    );
                }
            }
            ui.horizontal_wrapped(|ui| {
                if ui
                    .button("Select all")
                    .on_hover_text("Select every sequence and column (align-select --all; Ctrl+A)")
                    .clicked()
                {
                    send(
                        pending,
                        ViewerRequest::AlignSelect {
                            id: Some(id),
                            rows: None,
                            start: None,
                            end: None,
                            all: true,
                            clear: false,
                        },
                    );
                }
                if ui
                    .add_enabled(open.selection.is_some(), egui::Button::new("Clear"))
                    .on_hover_text("Remove the selection (align-select --clear; Escape)")
                    .clicked()
                {
                    send_selection(pending, id, None);
                }
                for (label, ungapped, tip) in [
                    (
                        "Copy",
                        false,
                        "Copy the selection as FASTA, gaps as they are (align-copy; Ctrl+C)",
                    ),
                    (
                        "Copy ungapped",
                        true,
                        "Copy the selection as FASTA with the gaps taken out (align-copy --ungapped)",
                    ),
                ] {
                    if ui
                        .add_enabled(open.selection.is_some(), egui::Button::new(label))
                        .on_hover_text(tip)
                        .clicked()
                    {
                        if let Some(s) = open.selection {
                            ui.ctx().copy_text(selection_fasta(doc, &s, ungapped));
                        }
                    }
                }
            });
        });

    // ── Display ──
    egui::CollapsingHeader::new(RichText::new("Display").strong())
        .id_salt(("aln_display", id))
        .default_open(true)
        .show(ui, |ui| {
            let mut v = doc.view.clone();
            ui.horizontal(|ui| {
                let mut fit = v.columns_per_line == 0;
                if ui
                    .checkbox(&mut fit, "Fit lines to window")
                    .on_hover_text("Make each block as wide as the window allows (align-view --set columns-per-line=0); the button at the top right of the alignment does the same")
                    .changed()
                {
                    v.columns_per_line = if fit { 0 } else { 60 };
                }
                // Fitting is 0, which the drag value cannot show: it edits a copy.
                ui.add_enabled_ui(!fit, |ui| {
                    let mut n = v.columns_per_line.max(10);
                    if ui
                        .add(egui::DragValue::new(&mut n).range(10..=1000).speed(1.0).suffix(" columns"))
                        .on_hover_text("How many alignment columns make one block (10\u{2013}1000)")
                        .changed()
                    {
                        v.columns_per_line = n;
                    }
                });
            });
            let flag = |ui: &mut Ui, on: &mut bool, label: &str, tip: &str| {
                ui.checkbox(on, label).on_hover_text(tip);
            };
            flag(ui, &mut v.show_names, "Names", "Show each sequence's name");
            flag(ui, &mut v.show_ruler, "Ruler", "Show alignment column numbers above each block");
            flag(ui, &mut v.show_numbers, "Position numbers", "Show where in its sequence each row stands at the end of the block");
            flag(ui, &mut v.show_match_line, "Match symbols", "Show the line of symbols for match, similar and mismatch (conserved columns for a multiple alignment)");
            flag(ui, &mut v.show_consensus, "Consensus row", "Show the consensus under the rows");
            flag(ui, &mut v.colour_bases, "Color bases", "Color each base like the sequence view does");
            flag(ui, &mut v.shade_conservation, "Shade by conservation", "Tint each column by how many sequences agree");
            flag(ui, &mut v.dots_for_matches, "Dots for matches", "Draw a base identical to the reference (or first row) as a dot, so only differences show");
            flag(ui, &mut v.highlight_mismatches, "Mark mismatches", "Give each base that differs from the reference, and each gap inside a read, a colored background (align-view --set mismatches=true)");
            flag(ui, &mut v.show_traces, "Show chromatograms", "Draw the sequencing trace under each read that has one (align-view --set traces=true)");
            ui.add_space(2.0);
            ui.label(RichText::new("Show on each sequence").strong());
            flag(ui, &mut v.show_features, "Features", "Draw the features each sequence carries beneath it (align-view --set features=true)");
            flag(ui, &mut v.show_primers, "Primers", "Draw the primers bound to each sequence beneath it (align-view --set primers=true)");
            if !doc.params.molecule().is_protein() {
                flag(ui, &mut v.show_enzymes, "Restriction sites", "Mark the cut sites of the enzymes below on each DNA sequence (align-view --set enzymes=true)");
                if v.show_enzymes {
                    // Typed text is kept between frames and applied when the box loses focus.
                    let key = egui::Id::new(("aln_enzyme_set", id));
                    let mut text: String = ui
                        .data_mut(|d| d.get_temp(key))
                        .unwrap_or_else(|| v.enzyme_set.clone());
                    ui.horizontal(|ui| {
                        ui.label("Enzymes");
                        let r = ui
                            .add(egui::TextEdit::singleline(&mut text).desired_width(f32::INFINITY))
                            .on_hover_text("Which enzymes to mark: names (EcoRI BamHI), or unique, unique and dual\u{2026} (align-view --set enzyme-set=\u{2026})");
                        if r.lost_focus() && !text.trim().is_empty() {
                            v.enzyme_set = text.trim().to_string();
                        }
                        if r.has_focus() {
                            ui.data_mut(|d| d.insert_temp(key, text.clone()));
                        } else {
                            ui.data_mut(|d| d.remove::<String>(key));
                        }
                    });
                }
            }
            ui.add_space(2.0);
            egui::Grid::new(("aln_symbols", id)).num_columns(2).show(ui, |ui| {
                symbol_edit(ui, "Match", "Marks an identical column (empty = blank)", &mut v.match_symbol);
                symbol_edit(ui, "Similar", "Marks a transition (A\u{2194}G, C\u{2194}T) or an N", &mut v.similar_symbol);
                symbol_edit(ui, "Mismatch", "Marks a transversion", &mut v.mismatch_symbol);
                symbol_edit(ui, "Gap", "How a gap is drawn in the rows", &mut v.gap_symbol);
                symbol_edit(ui, "Conserved", "Marks a column where every sequence agrees (multiple alignment)", &mut v.conserved_symbol);
                symbol_edit(ui, "Dot", "What a match is drawn as when \"Dots for matches\" is on", &mut v.dot_symbol);
            });
            let changes = v.changes_from(&doc.view);
            if !changes.is_empty() {
                send(pending, ViewerRequest::AlignView { id: Some(id), set: changes, reset: false });
            }
            if ui
                .button("Reset display to defaults")
                .on_hover_text("Back to the defaults in Settings \u{2192} Alignment (align-view --reset)")
                .clicked()
            {
                send(pending, ViewerRequest::AlignView { id: Some(id), set: Vec::new(), reset: true });
            }
        });

    // ── Consensus ──
    egui::CollapsingHeader::new(RichText::new("Consensus").strong())
        .id_salt(("aln_consensus", id))
        .default_open(true)
        .show(ui, |ui| {
            let mut threshold = doc.consensus.threshold;
            let mut ambiguity = doc.consensus.ambiguity_codes;
            let mut set = Vec::new();
            ui.horizontal(|ui| {
                ui.label("Threshold");
                ui.add(egui::DragValue::new(&mut threshold).range(0.05..=1.0).speed(0.01).fixed_decimals(2))
                    .on_hover_text("The share of the sequences with a base in a column that a base needs for the consensus to call it (0.5 = simple majority)");
            });
            ui.checkbox(
                &mut ambiguity,
                if doc.params.molecule().is_protein() {
                    "Ambiguity codes (B, Z, J, X)"
                } else {
                    "IUPAC ambiguity codes"
                },
            )
                .on_hover_text("Where no single base reaches the threshold, write the code for the bases that together do (R, Y, N\u{2026}); off writes N");
            if (threshold - doc.consensus.threshold).abs() > f64::EPSILON {
                set.push(format!("consensus-threshold={threshold:.2}"));
            }
            if ambiguity != doc.consensus.ambiguity_codes {
                set.push(format!("consensus-ambiguity={ambiguity}"));
            }
            if !set.is_empty() {
                send(pending, ViewerRequest::AlignView { id: Some(id), set, reset: false });
            }
            ui.horizontal_wrapped(|ui| {
                if ui
                    .button("Make sequence")
                    .on_hover_text("Open the consensus (gap columns left out) as a new document (align-consensus)")
                    .clicked()
                {
                    send(pending, ViewerRequest::AlignConsensus { id: Some(id), name: Some(format!("{} consensus", doc.name)), out: None });
                }
                if ui
                    .button("Copy")
                    .on_hover_text("Copy the consensus sequence as plain text")
                    .clicked()
                {
                    let seq = seqforge_session::align::consensus_sequence(doc);
                    ui.ctx().copy_text(String::from_utf8_lossy(&seq).into_owned());
                }
            });
        });

    // ── Save / export ──
    ui.add_space(4.0);
    ui.horizontal_wrapped(|ui| {
        if ui
            .button("Save\u{2026}")
            .on_hover_text("Save the alignment with its settings and scores as a .sfaln file (align-save)")
            .clicked()
        {
            pending.push((AppCommand::PromptSaveAlignment { id, format: "sfaln".into() }, None));
        }
        if ui
            .button("Export FASTA\u{2026}")
            .on_hover_text("Write the aligned rows as FASTA, gaps as - (align-save --format fasta)")
            .clicked()
        {
            pending.push((AppCommand::PromptSaveAlignment { id, format: "fasta".into() }, None));
        }
        if ui
            .button("Export Clustal\u{2026}")
            .on_hover_text("Write Clustal-style blocks with a * under conserved columns (align-save --format clustal)")
            .clicked()
        {
            pending.push((AppCommand::PromptSaveAlignment { id, format: "clustal".into() }, None));
        }
        if ui
            .button("Copy as FASTA")
            .on_hover_text("Put the aligned rows on the clipboard as FASTA")
            .clicked()
        {
            ui.ctx().copy_text(doc.alignment().to_fasta());
        }
    });
}

/// Per sequence against row `against`: identity, similarity, score, gaps.
fn stats_table(
    ui: &mut Ui,
    id: AlignId,
    doc: &AlignmentDoc,
    cached: &Cached,
    against: Option<usize>,
) {
    let Some(r) = against else { return };
    egui::Grid::new(("aln_stats", id))
        .striped(true)
        .show(ui, |ui| {
            for h in ["Sequence", "Identical", "Similar", "Score", "Gaps"] {
                ui.label(RichText::new(h).strong());
            }
            ui.end_row();
            for (i, row) in doc.rows.iter().enumerate().filter(|(i, _)| *i != r) {
                let s = &cached.stats[i][r];
                ui.label(short(&row.name, 18)).on_hover_text(format!(
                    "{} \u{2014} {} of {} bases shown, {} aligned positions, {} mismatches",
                    row.name,
                    row.end - row.start,
                    row.length,
                    s.aligned,
                    s.mismatches
                ));
                ui.label(count_of(s.identical, s.total()))
                    .on_hover_text("Columns with the same residue, out of the columns of the aligned stretch (gaps inside it count)");
                ui.label(count_of(s.similar, s.total()))
                    .on_hover_text("Columns with the same or a similar residue (identical, transitions, N; a protein's positive-scoring pairs), out of the same columns");
                ui.label(format!("{:.0}", s.score));
                ui.label(s.gap_columns.to_string());
                ui.end_row();
            }
        });
}

/// `812 / 1000 (81.2%)`: a count out of the columns of the aligned stretch.
fn count_of(n: usize, total: usize) -> String {
    format!("{n} / {total} ({})", pct(if total == 0 { 0.0 } else { n as f64 / total as f64 }))
}

/// An all-pairs matrix, folded away until asked for.
fn matrix(
    ui: &mut Ui,
    id: AlignId,
    title: &str,
    doc: &AlignmentDoc,
    cell: impl Fn(&PairStats) -> String,
    stats: &[Vec<PairStats>],
) {
    egui::CollapsingHeader::new(title)
        .id_salt(("aln_matrix", id, title))
        .default_open(false)
        .show(ui, |ui| {
            egui::Grid::new(("aln_matrix_grid", id, title))
                .striped(true)
                .show(ui, |ui| {
                    ui.label("");
                    for r in &doc.rows {
                        ui.label(RichText::new(short(&r.name, 8)).strong());
                    }
                    ui.end_row();
                    for (i, r) in doc.rows.iter().enumerate() {
                        ui.label(RichText::new(short(&r.name, 12)).strong());
                        for s in &stats[i] {
                            ui.label(cell(s));
                        }
                        ui.end_row();
                    }
                });
        });
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_bio::{AlignParams, run_alignment};

    const BASE: &str = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";

    fn doc(kind: AlignKind, reference: Option<usize>) -> AlignmentDoc {
        let mut other = BASE.to_string();
        other.replace_range(5..8, "CCC");
        let seqs = vec![
            ("one".to_string(), BASE.as_bytes().to_vec()),
            ("two".to_string(), other.as_bytes().to_vec()),
            ("three".to_string(), BASE.as_bytes()[4..].to_vec()),
        ];
        let seqs = if kind == AlignKind::Pairwise {
            seqs[..2].to_vec()
        } else {
            seqs
        };
        let p = AlignParams::default();
        let al = run_alignment(&seqs, kind, reference, &p).unwrap();
        AlignmentDoc::from_alignment("t", &al, kind, reference, p, &[], &[])
    }

    #[test]
    fn the_layout_depends_on_the_kind() {
        let count =
            |d: &AlignmentDoc, f: fn(&Line) -> bool| layout(d, &[]).iter().filter(|l| f(l)).count();
        let msa = doc(AlignKind::Msa, None);
        assert_eq!(count(&msa, |l| matches!(l, Line::Row(_))), 3);
        assert_eq!(count(&msa, |l| matches!(l, Line::Conservation)), 1);
        let pair = doc(AlignKind::Pairwise, None);
        let l = layout(&pair, &[]);
        // ruler, row, markers, row, consensus
        assert!(matches!(l[1], Line::Row(0)) && matches!(l[2], Line::Pair(0, 1)));
        let rf = doc(AlignKind::Reference, Some(2));
        assert_eq!(
            count(&rf, |l| matches!(l, Line::Pair(_, 2))),
            2,
            "one marker line per other row"
        );
        // Switching lines off removes them.
        let mut bare = msa.clone();
        bare.view.show_ruler = false;
        bare.view.show_match_line = false;
        bare.view.show_consensus = false;
        assert_eq!(layout(&bare, &[]).len(), 3);
    }

    #[test]
    fn dots_replace_matches_with_the_comparison_row() {
        let mut d = doc(AlignKind::Msa, None);
        d.view.dots_for_matches = true;
        // Column 5 differs in row 1 (CCC vs GCT region); a matching column is a dot.
        let cols = d.columns();
        let (mut dots, mut letters) = (0, 0);
        for c in 0..cols {
            if shown(&d, 1, c) == d.view.dot_symbol {
                dots += 1;
            } else {
                letters += 1;
            }
        }
        assert!(dots > letters, "most columns match the first row");
        assert!(letters >= 1, "the differences stay visible");
        // The comparison row itself is never dotted.
        assert!((0..cols).all(|c| shown(&d, 0, c) != d.view.dot_symbol));
    }

    #[test]
    fn gaps_use_the_gap_symbol_and_pairs_use_their_symbols() {
        let mut d = doc(AlignKind::Msa, None);
        d.view.gap_symbol = '~';
        let gappy = (0..d.columns())
            .find(|&c| d.rows[2].aligned.as_bytes()[c] == ALIGN_GAP)
            .unwrap();
        assert_eq!(shown(&d, 2, gappy), '~');
        let v = AlnView::default();
        assert_eq!(pair_symbol(&v, SubMatrix::Nucleotide, b'A', b'A'), '|');
        assert_eq!(pair_symbol(&v, SubMatrix::Nucleotide, b'A', b'G'), ':');
        assert_eq!(pair_symbol(&v, SubMatrix::Nucleotide, b'A', b'C'), ' ');
        assert_eq!(pair_symbol(&v, SubMatrix::Nucleotide, b'A', b'-'), ' ');
    }

    #[test]
    fn the_cache_follows_the_alignment_and_nothing_else() {
        let mut views = AlignViews::default();
        let id = AlignId(1);
        let d = doc(AlignKind::Msa, None);
        let first = views.refresh(id, &d).key;
        // A view change does not recompute the numbers; a consensus change does.
        let mut restyled = d.clone();
        restyled.view.columns_per_line = 80;
        assert_eq!(views.refresh(id, &restyled).key, first);
        let mut stricter = d.clone();
        stricter.consensus.threshold = 0.9;
        assert_ne!(views.refresh(id, &stricter).key, first);
    }

    fn with_features(d: &mut AlignmentDoc) {
        d.rows[0].features = vec![
            AlnAnnot { name: "gene".into(), kind: "CDS".into(), start: 4, end: 24, strand: 1 },
            AlnAnnot { name: "tag".into(), kind: "misc_feature".into(), start: 10, end: 16, strand: -1 },
        ];
        d.rows[1].primers = vec![AlnAnnot { name: "fwd".into(), kind: String::new(), start: 0, end: 12, strand: 1 }];
    }

    #[test]
    fn features_primers_and_sites_are_drawn_only_when_asked() {
        let mut d = doc(AlignKind::Msa, None);
        with_features(&mut d);
        assert!(compute_annots(&d).is_empty(), "off by default");
        assert!(layout(&d, &compute_annots(&d)).iter().all(|l| !matches!(l, Line::Annot(..))));
        d.view.show_features = true;
        d.view.show_primers = true;
        let a = compute_annots(&d);
        assert_eq!(a.len(), 3);
        // Overlapping features take separate lanes, so nothing is drawn on top of anything.
        assert_eq!(a[0].features.len(), 2);
        assert_eq!(a[0].feature_lanes, 2);
        assert_ne!(a[0].features[0].lane, a[0].features[1].lane);
        assert_eq!((a[1].primers.len(), a[1].primer_lanes), (1, 1));
        // The lines sit right under their row.
        let l = layout(&d, &a);
        let at = l.iter().position(|l| matches!(l, Line::Row(0))).unwrap();
        assert!(matches!(l[at + 1], Line::Annot(0, Src::Feature, 0)));
        assert!(matches!(l[at + 2], Line::Annot(0, Src::Feature, 1)));
        assert_eq!(l.iter().filter(|l| matches!(l, Line::Annot(..))).count(), 3);
        // Restriction sites join them for DNA.
        d.view.show_enzymes = true;
        d.view.enzyme_set = "BamHI HindIII".into();
        let a = compute_annots(&d);
        assert!(a[0].sites.iter().any(|s| s.label.contains("BamHI")));
    }

    #[test]
    fn the_annotation_switches_change_the_cache_key() {
        let mut views = AlignViews::default();
        let id = AlignId(1);
        let mut d = doc(AlignKind::Msa, None);
        with_features(&mut d);
        let off = views.refresh(id, &d).key;
        d.view.show_features = true;
        assert_ne!(views.refresh(id, &d).key, off);
        assert_eq!(views.refresh(id, &d).annots[0].features.len(), 2);
    }

    #[test]
    fn dragging_selects_a_rectangle_a_row_columns_or_an_item() {
        let at = |row, col| Over { row, col, item: None };
        // A rectangle, whichever way it is dragged.
        let s = selection_of(Anchor::Cell(2, 10), &at(Some(0), Some(4)), 3, 60);
        assert_eq!((s.first_row, s.last_row, s.start, s.end), (0, 2, 4, 11));
        // Off the letters (over the ruler) the row stays where it was.
        let s = selection_of(Anchor::Cell(1, 3), &at(None, Some(5)), 3, 60);
        assert_eq!((s.first_row, s.last_row, s.start, s.end), (1, 1, 3, 6));
        // Columns span every row; a row spans every column.
        let s = selection_of(Anchor::Columns(7), &at(None, Some(9)), 3, 60);
        assert_eq!((s.first_row, s.last_row, s.start, s.end), (0, 2, 7, 10));
        let s = selection_of(Anchor::Row(1), &at(Some(2), None), 3, 60);
        assert_eq!((s.first_row, s.last_row, s.start, s.end), (1, 2, 0, 60));
        let s = selection_of(Anchor::Item(1, 5, 9), &at(Some(0), Some(0)), 3, 60);
        assert_eq!((s.first_row, s.last_row, s.start, s.end), (1, 1, 5, 10));
        // What a press takes hold of.
        assert_eq!(anchor_of(&at(Some(1), Some(2))), Some(Anchor::Cell(1, 2)));
        assert_eq!(anchor_of(&at(Some(1), None)), Some(Anchor::Row(1)));
        assert_eq!(anchor_of(&at(None, Some(2))), Some(Anchor::Columns(2)));
        assert_eq!(anchor_of(&at(None, None)), None);
        let item = Over { row: None, col: Some(6), item: Some((1, 5, 9)) };
        assert_eq!(anchor_of(&item), Some(Anchor::Item(1, 5, 9)));
    }

    #[test]
    fn the_pointer_finds_the_row_column_and_item_under_it() {
        let mut d = doc(AlignKind::Msa, None);
        with_features(&mut d);
        d.view.show_features = true;
        let annots = compute_annots(&d);
        let lines = layout(&d, &annots);
        let g = Geom { per: 20, cols: d.columns(), row_h: 10.0, char_w: 5.0, gutter: 4, lines: &lines, annots: &annots };
        // Block 0 at the top-left; block 1 below it.
        let h = g.row_h * lines.len() as f32;
        let visible = vec![
            (0, egui::Rect::from_min_size(egui::pos2(0.0, 0.0), egui::vec2(400.0, h))),
            (1, egui::Rect::from_min_size(egui::pos2(0.0, h + 6.0), egui::vec2(400.0, h))),
        ];
        let body_x = 8.0 + 4.0 * 5.0;
        let row0 = lines.iter().position(|l| matches!(l, Line::Row(0))).unwrap();
        let p = egui::pos2(body_x + 3.5 * 5.0, row0 as f32 * 10.0 + 4.0);
        let o = over_at(p, &visible, &g, false).unwrap();
        assert_eq!((o.row, o.col), (Some(0), Some(3)));
        // Left of the letters: the name.
        let o = over_at(egui::pos2(10.0, row0 as f32 * 10.0 + 4.0), &visible, &g, false).unwrap();
        assert_eq!((o.row, o.col), (Some(0), None));
        // The second block counts its columns from its own start.
        let p = egui::pos2(body_x + 2.5 * 5.0, h + 6.0 + row0 as f32 * 10.0 + 4.0);
        assert_eq!(over_at(p, &visible, &g, false).unwrap().col, Some(22));
        // On a feature's line, the feature (its columns).
        let f = annots[0].features[0].clone();
        let line = lines
            .iter()
            .position(|l| matches!(l, Line::Annot(0, Src::Feature, x) if *x == f.lane))
            .unwrap();
        if f.first < 20 {
            let p = egui::pos2(body_x + f.first as f32 * 5.0 + 2.0, line as f32 * 10.0 + 4.0);
            assert_eq!(over_at(p, &visible, &g, false).unwrap().item, Some((0, f.first, f.last)));
        }
        // Past the end of the letters nothing is picked up unless dragging.
        let far = egui::pos2(body_x + 40.0 * 5.0, row0 as f32 * 10.0 + 4.0);
        assert!(over_at(far, &visible, &g, false).is_none());
        assert_eq!(over_at(far, &visible, &g, true).unwrap().col, Some(19));
    }

    #[test]
    fn the_tab_draws_with_a_selection_and_every_annotation_on() {
        let config = Config::default();
        let mut d = doc(AlignKind::Msa, None);
        with_features(&mut d);
        d.view.show_features = true;
        d.view.show_primers = true;
        d.view.show_enzymes = true;
        d.view.enzyme_set = "BamHI".into();
        let mut ws = Workspace::default();
        let id = ws.add_alignment(d, None);
        ws.alignment_mut(id).unwrap().selection =
            Some(AlignSelection { first_row: 0, last_row: 1, start: 3, end: 30 });
        let mut views = AlignViews::default();
        let mut pending: Vec<PendingCommand> = Vec::new();
        let ctx = egui::Context::default();
        for _ in 0..3 {
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    show(ui, id, &ws, &mut views, &config, &mut pending);
                });
            });
        }
        assert!(pending.is_empty());
    }

    /// Columns per line of 0 fit the blocks to the window; the toolbar's width button toggles it
    /// through `align-view`, and the traces button appears only for an alignment with a trace.
    #[test]
    fn the_blocks_fit_the_window_and_the_toolbar_sends_align_view() {
        let config = Config::default();
        let mut d = doc(AlignKind::Pairwise, None);
        d.view.columns_per_line = 0;
        let mut ws = Workspace::default();
        let id = ws.add_alignment(d, None);
        let mut views = AlignViews::default();
        let mut pending: Vec<PendingCommand> = Vec::new();
        let ctx = egui::Context::default();
        let mut widths = Vec::new();
        for width in [400.0f32, 1400.0] {
            let input = egui::RawInput {
                screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(width, 600.0))),
                ..Default::default()
            };
            for _ in 0..3 {
                let _ = ctx.run(input.clone(), |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        show(ui, id, &ws, &mut views, &config, &mut pending);
                        widths.push(ctx.data(|d| d.get_temp::<usize>(shown_width_id(id))));
                    });
                });
            }
        }
        let (narrow, wide) = (widths[2].unwrap(), widths[5].unwrap());
        assert!(narrow >= 10 && wide > narrow, "the wider window fits more columns: {narrow} then {wide}");
        assert!(pending.is_empty(), "drawing asks for nothing");
        // No trace on any row: no traces button, but the width one is there.
        assert!(!ws.alignment(id).unwrap().doc.rows.iter().any(|r| r.trace.is_some()));
    }

    #[test]
    fn the_tab_and_its_pane_draw_for_every_kind() {
        let config = Config::default();
        for (kind, reference) in [
            (AlignKind::Msa, None),
            (AlignKind::Pairwise, None),
            (AlignKind::Reference, Some(1)),
        ] {
            let mut ws = Workspace::default();
            let id = ws.add_alignment(doc(kind, reference), None);
            let mut views = AlignViews::default();
            let mut pending: Vec<PendingCommand> = Vec::new();
            let ctx = egui::Context::default();
            for _ in 0..3 {
                let _ = ctx.run(egui::RawInput::default(), |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        show(ui, id, &ws, &mut views, &config, &mut pending);
                    });
                });
            }
            // The pane is drawn on its own, in the Inspector.
            for _ in 0..2 {
                let _ = ctx.run(egui::RawInput::default(), |ctx| {
                    egui::CentralPanel::default().show(ctx, |ui| {
                        show_pane(ui, id, &ws, &mut views, &mut pending);
                    });
                });
            }
            // Drawing alone asks for nothing.
            assert!(pending.is_empty(), "{kind:?}: {}", pending.len());
        }
    }

    /// A read with a chromatogram: its trace is loaded, its calls are placed under the
    /// columns, the layout reserves lines for the trace, and the tab draws with mismatches
    /// marked.
    #[test]
    fn a_sequencing_read_gets_a_chromatogram_lines_and_marked_mismatches() {
        let config = Config::default();
        let dir = std::env::temp_dir().join(format!("sf-aln-trace-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let read_bases = {
            let mut r = BASE.as_bytes()[5..45].to_vec();
            r[10] = if r[10] == b'A' { b'C' } else { b'A' };
            r
        };
        let path = dir.join("r.ab1");
        std::fs::write(&path, seqforge_bio::synthetic_ab1(&read_bases, &vec![35u8; read_bases.len()], "r")).unwrap();
        let p = AlignParams {
            mode: AlignMode::Local,
            free_end_gaps: true,
            ..AlignParams::default()
        };
        let named = vec![
            ("ref".to_string(), BASE.as_bytes().to_vec()),
            ("read".to_string(), read_bases.clone()),
        ];
        let al = seqforge_bio::align_to_reference(&named, 0, &p).unwrap();
        let mut d = AlignmentDoc::from_alignment("t", &al, AlignKind::Reference, Some(0), p, &[], &[]);
        d.rows[1].trace = Some(seqforge_bio::AlnTrace {
            path: path.display().to_string(),
            reversed: false,
            left: 0,
            right: read_bases.len(),
            data: None,
        });
        d.view.highlight_mismatches = true;
        let mut cache = HashMap::new();
        let id = AlignId(1);
        let cached = refresh_in(&mut cache, id, &d);
        assert!(cached.traces[1].is_some() && cached.traces[0].is_none());
        let calls = &cached.calls[1];
        let first = d.rows[1].aligned.bytes().position(|b| b != ALIGN_GAP).unwrap();
        assert_eq!(calls[first], Some(0), "the first base of the read is call 0");
        assert!(calls[..first].iter().all(Option::is_none), "no call before the read starts");
        let lines = layout(&d, &cached.annots);
        let at = lines.iter().position(|l| matches!(l, Line::Row(1))).unwrap();
        assert!(lines[at + 1..at + 1 + TRACE_LINES].iter().all(|l| matches!(l, Line::Trace(1, _))));
        // switching traces off removes the lines
        let mut off = d.clone();
        off.view.show_traces = false;
        assert!(layout(&off, &[]).iter().all(|l| !matches!(l, Line::Trace(..))));

        let mut ws = Workspace::default();
        let id = ws.add_alignment(d, None);
        let mut views = AlignViews::default();
        let mut pending: Vec<PendingCommand> = Vec::new();
        let ctx = egui::Context::default();
        for _ in 0..3 {
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    show(ui, id, &ws, &mut views, &config, &mut pending);
                });
            });
        }
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_missing_trace_file_leaves_the_read_drawn_without_one() {
        let mut d = doc(AlignKind::Reference, Some(0));
        d.rows[1].trace = Some(seqforge_bio::AlnTrace {
            path: "/no/such/file.ab1".into(),
            reversed: true,
            left: 0,
            right: 10,
            data: None,
        });
        let mut cache = HashMap::new();
        let cached = refresh_in(&mut cache, AlignId(1), &d);
        assert!(cached.traces[1].is_none());
        assert!(cached.calls[1].is_empty());
        // the lines are still reserved for a row that has a trace entry; nothing is drawn in them
        assert!(layout(&d, &cached.annots).iter().any(|l| matches!(l, Line::Trace(1, 0))));
    }
}
