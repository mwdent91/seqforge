//! Translation domain for the sequence viewer — the memoized reading-frame /
//! CDS amino-acid lanes and the pure glyph builders behind them.
//!
//! This is **derived-on-demand** render data (ROADMAP decision 13): nothing here
//! is stored on the buffer. [`TranslationCache`] is rebuilt only when the
//! sequence version or the display toggles change (see `SequenceView::show`).
//! The [`TranslationTrack`](super::tracks::translation) paints these lanes;
//! this module owns only their computation.

use std::collections::HashSet;

use seqforge_core::{Annotations, FeatureId, Selection, Strand};

/// Which in-canvas translation lanes are active.
///
/// Two independent kinds of translation, matching the biology:
/// - **Feature translations** are *feature-anchored* — a feature's protein reads
///   from its own start in its own strand (`/codon_start`), so it never needs a
///   global frame. `show_cds` auto-enables this for every CDS; `features` adds
///   individually-toggled features (of any kind).
/// - **Global frame lanes** (`frames`, indexed `[+1, +2, +3, −1, −2, −3]`) are
///   the *frameless* whole-sequence scan, where a reading frame must be chosen
///   because there's no feature to anchor to.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TranslationDisplay {
    pub frames: [bool; 6],
    /// Auto-translate every CDS feature (anchored to its start/strand).
    pub show_cds: bool,
    /// Individually-toggled features to translate inline (any kind), by id.
    pub features: HashSet<FeatureId>,
    /// Emphasize ORFs in the frame lanes (stops red, Met green, Met→stop wash).
    /// With **no** frame lane chosen this also *shows* the ORFs — in all six
    /// frames, each lane holding only its ORFs (see [`Self::orfs_only`]).
    pub show_orfs: bool,
    /// Shortest ORF (in residues) shown. Every ATG…stop is technically an ORF,
    /// so without a floor the view is mostly noise.
    pub orf_min_aa: usize,
    /// Count every stop-to-stop stretch as an ORF, with or without a start
    /// codon (default: Met→stop only).
    pub orf_stop_to_stop: bool,
    /// Look for ORFs on the forward strand only.
    pub orf_forward_only: bool,
    /// Continue a translated feature's protein past its 3′ end, in frame, until
    /// the next stop codon (drawn with a dashed "in frame with …" guide). Only
    /// affects features whose own translation doesn't already end in a stop.
    pub show_runon: bool,
    /// Feature kinds (keys) whose features translate under their bar — the
    /// feature-kinds table's `translates` column. Set by the viewer each frame;
    /// the default is just `CDS`.
    pub translatable: std::sync::Arc<Vec<String>>,
}

impl Default for TranslationDisplay {
    fn default() -> Self {
        Self {
            frames: [false; 6],
            show_cds: false,
            features: HashSet::new(),
            show_orfs: false,
            orf_min_aa: DEFAULT_ORF_MIN_AA,
            orf_stop_to_stop: false,
            orf_forward_only: false,
            show_runon: true,
            translatable: std::sync::Arc::new(vec!["CDS".to_string()]),
        }
    }
}

/// Default shortest ORF shown by the all-frames ORF view.
pub const DEFAULT_ORF_MIN_AA: usize = 30;

impl TranslationDisplay {
    /// Any lane visible at all?
    pub fn is_active(&self) -> bool {
        self.show_cds
            || !self.features.is_empty()
            || self.frames.iter().any(|f| *f)
            || self.show_orfs
    }

    /// Is any translation actually drawn on a sequence with these `features`? Stricter than
    /// [`Self::is_active`]: "CDS translations" on a sequence with no translatable feature, or
    /// a feature toggled on that no longer exists, show nothing, so the layer counts as off.
    pub fn is_visible<'a>(&self, mut features: impl Iterator<Item = &'a seqforge_core::Feature>) -> bool {
        self.frames.iter().any(|f| *f)
            || self.show_orfs
            || features.any(|f| {
                let translates = self.translatable.iter().any(|k| k == &f.raw_kind);
                self.wants_feature(f.id, translates)
            })
    }

    /// "Show ORFs" with no frame chosen: every frame, forward and reverse, is
    /// searched and only its ORFs are drawn. Choosing any frame lane switches
    /// back to the ordinary behavior (ORFs just emphasised inside the chosen
    /// lanes).
    pub fn orfs_only(&self) -> bool {
        self.show_orfs && !self.frames.iter().any(|f| *f)
    }

    /// Should this feature get an inline translation lane? Auto for CDS when
    /// `show_cds`, plus any feature explicitly toggled on.
    pub(crate) fn wants_feature(&self, id: FeatureId, translates: bool) -> bool {
        (self.show_cds && translates) || self.features.contains(&id)
    }
}

/// Frame lane index → (strand, codon_start). `0..3` forward, `3..6` reverse.
fn frame_spec(i: usize) -> (Strand, usize) {
    if i < 3 {
        (Strand::Forward, i + 1)
    } else {
        (Strand::Reverse, i - 2)
    }
}

/// Human label for a frame-lane index (`+1`…`−3`).
fn frame_label(i: usize) -> &'static str {
    ["+1", "+2", "+3", "−1", "−2", "−3"][i]
}

/// How to color an amino-acid glyph in a translation lane.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum AaKind {
    Normal,
    /// Start codon (Met) — green when ORFs are emphasized.
    Start,
    /// Stop codon (`*`) — red when ORFs are emphasized.
    Stop,
}

/// One amino acid placed under the sequence. `pos` is the **forward-strand
/// 0-based position of the codon's middle base**, so the glyph aligns under
/// that column regardless of strand.
#[derive(Debug, Clone)]
pub(crate) struct AaGlyph {
    pub pos: usize,
    pub ch: char,
    pub kind: AaKind,
    /// Read past the end of its CDS (the run-on continuation), not part of the
    /// feature's own span. Kept for callers that tell the two apart; a stop codon
    /// is drawn the same (red `*`) either way.
    #[allow(dead_code)]
    pub runon: bool,
}

/// One translation lane (a global frame, or the merged CDS lane).
#[derive(Debug, Clone)]
pub(crate) struct TransLane {
    pub label: String,
    /// The lane's strand — used when promoting one of its ORFs to a feature.
    pub strand: Strand,
    pub glyphs: Vec<AaGlyph>,
    /// Met→stop ORF spans (forward nt `[start, end)`) for the wash + promote;
    /// empty unless ORF emphasis is on.
    pub orf_runs: Vec<(usize, usize)>,
}

/// An ORF the user right-clicked in a frame lane, ready to annotate as a CDS.
#[derive(Debug, Clone, Copy)]
pub(crate) struct OrfPromote {
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
}

/// A feature's own CDS translation — its amino-acid glyphs, painted by the
/// composite Features track directly under that feature's bar (T3 / editor 14e
/// C2). Unlike a global frame lane, this is *feature-owned*: it reads from the
/// feature's start/strand, so it needs no packing into a shared band.
#[derive(Debug, Clone)]
pub(crate) struct FeatureAa {
    pub id: FeatureId,
    pub glyphs: Vec<AaGlyph>,
    /// Forward nt ranges (at most two — a circular run-on may cross the origin)
    /// covered by the run-on codons, for stacking and the dashed guide. Empty
    /// when the translation doesn't run on.
    pub runon_pieces: Vec<std::ops::Range<usize>>,
    /// The feature's strand — decides which end of the guide gets the arrowhead.
    pub strand: Strand,
}

impl FeatureAa {
    /// Hull of the run-on codons' nt range clipped to `[block_start, block_end)`,
    /// or `None` when the run-on doesn't touch the block.
    pub fn runon_range_in(&self, block_start: usize, block_end: usize) -> Option<(usize, usize)> {
        self.runon_pieces
            .iter()
            .filter_map(|p| {
                let (s, e) = (p.start.max(block_start), p.end.min(block_end));
                (s < e).then_some((s, e))
            })
            .reduce(|a, b| (a.0.min(b.0), a.1.max(b.1)))
    }
}

/// Memoized translation for the whole buffer, rebuilt only when the sequence
/// version or the display toggles change.
///
/// The two kinds of translation live apart, matching where they're drawn: the
/// **global frame lanes** are a position-owned band hugging the sequence (the
/// Translation track), while each **feature CDS translation** rides under its
/// own bar (the Features track).
#[derive(Debug, Clone)]
pub(crate) struct TranslationCache {
    pub version: u64,
    pub display: TranslationDisplay,
    /// Forward frame lanes then reverse frame lanes, in display order.
    pub frame_lanes: Vec<TransLane>,
    /// Per-feature CDS translations (auto-CDS + toggled features), keyed by id;
    /// each read from its own start/strand. Drawn under the feature's bar.
    pub feature_glyphs: Vec<FeatureAa>,
}

impl TranslationCache {
    /// Number of global frame lanes — the position-owned band's row count.
    pub fn frame_band_rows(&self) -> usize {
        self.frame_lanes.len()
    }

    /// This feature's translation record (glyphs + run-on extent), if translated.
    pub fn feature_aa(&self, id: FeatureId) -> Option<&FeatureAa> {
        self.feature_glyphs.iter().find(|fa| fa.id == id)
    }

    /// This feature's CDS amino-acid glyphs, if it is translated.
    pub fn feature_glyphs_for(&self, id: FeatureId) -> Option<&[AaGlyph]> {
        self.feature_glyphs
            .iter()
            .find(|fa| fa.id == id)
            .map(|fa| fa.glyphs.as_slice())
    }

    /// Whether this feature has a (non-empty) CDS sub-row to reserve space for.
    pub fn feature_has_aa(&self, id: FeatureId) -> bool {
        self.feature_glyphs_for(id).is_some_and(|g| !g.is_empty())
    }
}

/// Compute AA glyphs for a whole-sequence reading frame. Reverse frames read the
/// reverse complement but map each glyph back to its forward column.
pub(crate) fn frame_glyphs(seq: &[u8], strand: Strand, frame1: usize) -> Vec<AaGlyph> {
    let offset = frame1 - 1;
    let oriented = match strand {
        Strand::Reverse => seqforge_bio::reverse_complement(seq),
        _ => seq.to_vec(),
    };
    let protein = seqforge_bio::translate(&oriented, Strand::Forward, frame1);
    let l = seq.len();
    protein
        .chars()
        .enumerate()
        .filter_map(|(j, ch)| {
            let o_mid = offset + 3 * j + 1;
            if o_mid >= l {
                return None;
            }
            let pos = match strand {
                Strand::Reverse => l - 1 - o_mid,
                _ => o_mid,
            };
            let kind = match ch {
                '*' => AaKind::Stop,
                'M' => AaKind::Start,
                _ => AaKind::Normal,
            };
            Some(AaGlyph {
                pos,
                ch,
                kind,
                runon: false,
            })
        })
        .collect()
}

/// Glyphs for one CDS feature translated in its own frame/strand, placed at
/// forward columns within the feature span.
pub(crate) fn cds_glyphs(
    seq: &[u8],
    range: std::ops::Range<usize>,
    strand: Strand,
    codon_start: usize,
) -> Vec<AaGlyph> {
    let end = range.end.min(seq.len());
    if range.start >= end {
        return Vec::new();
    }
    let sub = &seq[range.start..end];
    let sublen = sub.len();
    let offset = codon_start.clamp(1, 3) - 1;
    let oriented = match strand {
        Strand::Reverse => seqforge_bio::reverse_complement(sub),
        _ => sub.to_vec(),
    };
    let protein = seqforge_bio::translate(&oriented, Strand::Forward, codon_start);
    protein
        .chars()
        .enumerate()
        .filter_map(|(j, ch)| {
            let o_mid = offset + 3 * j + 1;
            if o_mid >= sublen {
                return None;
            }
            let pos = match strand {
                Strand::Reverse => range.start + (sublen - 1 - o_mid),
                _ => range.start + o_mid,
            };
            let kind = match ch {
                '*' => AaKind::Stop,
                'M' => AaKind::Start,
                _ => AaKind::Normal,
            };
            Some(AaGlyph {
                pos,
                ch,
                kind,
                runon: false,
            })
        })
        .collect()
}

/// The run-on glyphs for a CDS (translation continued past its 3′ end to the
/// next stop) plus the forward nt pieces they cover. Empty when the CDS already
/// ends in a stop or nothing follows it.
pub(crate) fn runon_glyphs(
    seq: &[u8],
    range: std::ops::Range<usize>,
    strand: Strand,
    codon_start: usize,
    circular: bool,
) -> (Vec<AaGlyph>, Vec<std::ops::Range<usize>>) {
    let l = seq.len();
    let run = seqforge_bio::cds_run_on(
        seq,
        range.start,
        range.end - range.start,
        strand,
        codon_start,
        circular,
    );
    let glyphs: Vec<AaGlyph> = run
        .codons
        .iter()
        .map(|c| AaGlyph {
            pos: c.mid,
            ch: c.aa,
            kind: if c.aa == '*' {
                AaKind::Stop
            } else {
                AaKind::Normal
            },
            runon: true,
        })
        .collect();
    // Each codon's nt range (split where it crosses the origin), merged into the
    // fewest contiguous pieces.
    let mut parts: Vec<std::ops::Range<usize>> = Vec::new();
    for c in &run.codons {
        let s = (c.mid + l - 1) % l;
        if s + 3 <= l {
            parts.push(s..s + 3);
        } else {
            parts.push(s..l);
            parts.push(0..s + 3 - l);
        }
    }
    parts.sort_by_key(|p| p.start);
    let mut pieces: Vec<std::ops::Range<usize>> = Vec::new();
    for p in parts {
        match pieces.last_mut() {
            Some(last) if p.start <= last.end => last.end = last.end.max(p.end),
            _ => pieces.push(p),
        }
    }
    (glyphs, pieces)
}

/// Extend a codon-anchored translation selection so both the origin codon
/// (`anchor`) and the newly clicked codon (`clicked`) stay whole, preserving
/// drag direction. Reaching right, the range runs from the origin's 5′ edge to
/// the clicked codon's 3′ edge; reaching left, from the origin's 3′ edge to the
/// clicked codon's 5′ edge — so a reverse (3′→5′) selection keeps the origin
/// residue's 3′ bases instead of clipping them. Matches whole-codon selection
/// in Benchling / SnapGene.
pub(crate) fn codon_extend(
    anchor: &std::ops::Range<usize>,
    clicked: &std::ops::Range<usize>,
) -> Selection {
    if clicked.start >= anchor.start {
        Selection::range(anchor.start, clicked.end)
    } else {
        Selection::range(anchor.end, clicked.start)
    }
}

/// Build the memoized translation lanes for the current display toggles.
pub(crate) fn build_translation_cache(
    seq: &[u8],
    annotations: &Annotations,
    version: u64,
    display: TranslationDisplay,
    circular: bool,
) -> TranslationCache {
    // ORF spans (per strand+frame) for the wash, computed once, under the
    // ORF options (length floor, start rule, strands).
    let orfs_only = display.orfs_only();
    let all_orfs = if display.show_orfs {
        seqforge_bio::find_orfs(
            seq,
            display.orf_min_aa.max(1),
            !display.orf_stop_to_stop,
            !display.orf_forward_only,
        )
    } else {
        Vec::new()
    };

    let mut frame_lanes = Vec::new();
    for i in 0..6 {
        // The all-frames ORF view skips the reverse lanes when only the forward
        // strand is searched (they would be empty).
        let reverse_lane = i >= 3;
        if !display.frames[i] && (!orfs_only || (display.orf_forward_only && reverse_lane)) {
            continue;
        }
        let (strand, frame1) = frame_spec(i);
        let mut glyphs = frame_glyphs(seq, strand, frame1);
        let orf_runs: Vec<(usize, usize)> = all_orfs
            .iter()
            .filter(|o| o.strand == strand && o.frame == frame1)
            .map(|o| (o.start, o.end))
            .collect();
        if orfs_only {
            // A frame with no ORF has nothing to show: it gets no lane, so the band is only
            // as tall as the frames that hold something.
            if orf_runs.is_empty() {
                continue;
            }
            // Keep just the residues that sit inside an ORF (Met..stop).
            glyphs.retain(|g| orf_runs.iter().any(|&(s, e)| s <= g.pos && g.pos < e));
        }
        frame_lanes.push(TransLane {
            label: frame_label(i).to_string(),
            strand,
            glyphs,
            orf_runs,
        });
    }

    // Per-feature CDS translations: every feature the display wants (auto-CDS +
    // individually toggled), each read from its own start/strand. No packing —
    // each rides under its own bar (the Features track owns that geometry).
    let feature_glyphs: Vec<FeatureAa> = annotations
        .iter()
        .filter(|f| {
            let translates = display.translatable.iter().any(|k| k == &f.raw_kind);
            display.wants_feature(f.id, translates)
        })
        .filter_map(|f| {
            // Paint AA glyphs only for a single, non-wrapping CDS: a spliced
            // (`Join`) or origin-wrapping CDS has no single linear reading frame,
            // and flattening it to `bounds` (`0..len`) would render a wrong frame.
            // Omit it instead (`plans/span.md` P5a). Segment-aware CDS translation
            // is a feature-model follow-up.
            let span = f.location.as_span().filter(|s| !s.wraps(seq.len()))?;
            let cs = f
                .qualifiers
                .get("codon_start")
                .and_then(|v| v.as_deref())
                .and_then(|s| s.trim().parse::<usize>().ok())
                .filter(|n| (1..=3).contains(n))
                .unwrap_or(1);
            // Non-wrapping (filtered above) → linear extent is `start..start+len`
            // (not `end(len)`, which is `0` for a feature ending exactly at `len`).
            let range = span.start..span.start + span.len;
            let mut glyphs = cds_glyphs(seq, range.clone(), f.strand, cs);
            // Run-on only continues a protein that doesn't already end in a stop
            // (`cds_run_on` returns nothing in that case).
            let mut runon_pieces = Vec::new();
            if display.show_runon && !glyphs.is_empty() {
                let (extra, pieces) = runon_glyphs(seq, range, f.strand, cs, circular);
                glyphs.extend(extra);
                runon_pieces = pieces;
            }
            Some(FeatureAa {
                id: f.id,
                glyphs,
                runon_pieces,
                strand: f.strand,
            })
        })
        .collect();

    TranslationCache {
        version,
        display,
        frame_lanes,
        feature_glyphs,
    }
}

#[cfg(test)]
mod tests {
    use super::{AaKind, TranslationDisplay, build_translation_cache, codon_extend, frame_glyphs};
    use seqforge_core::Strand;

    #[test]
    fn frame_glyphs_forward_positions_and_kinds() {
        // ATG AAA TAA → M(start) K(normal) *(stop) at codon-middle columns 1,4,7.
        let g = frame_glyphs(b"ATGAAATAA", Strand::Forward, 1);
        assert_eq!(g.len(), 3);
        assert_eq!((g[0].pos, g[0].ch, g[0].kind), (1, 'M', AaKind::Start));
        assert_eq!((g[1].pos, g[1].ch), (4, 'K'));
        assert_eq!((g[2].pos, g[2].ch, g[2].kind), (7, '*', AaKind::Stop));
    }

    #[test]
    fn reverse_frame_glyphs_map_to_forward_columns() {
        // revcomp("TTATTTCAT") = "ATGAAATAA" (M K *). On the reverse lane the
        // glyphs anchor to forward columns (descending), still within bounds.
        let g = frame_glyphs(b"TTATTTCAT", Strand::Reverse, 1);
        assert_eq!(g.len(), 3);
        assert!(g.iter().all(|gl| gl.pos < 9));
        assert!(g.iter().any(|gl| gl.ch == 'M'));
    }

    #[test]
    fn translation_cache_builds_enabled_frames_only() {
        let seq = b"ATGAAATAAATGCCC";
        let ann = seqforge_core::Annotations::new(vec![]);
        let mut d = TranslationDisplay::default();
        d.frames[0] = true; // +1 only
        let cache = build_translation_cache(seq, &ann, 1, d, false);
        assert_eq!(cache.frame_lanes.len(), 1);
        assert!(cache.feature_glyphs.is_empty());
    }

    #[test]
    fn non_cds_feature_translates_when_toggled_on() {
        use seqforge_core::{Feature, Strand};
        let seq = b"ATGAAATAA";
        let mut ann = seqforge_core::Annotations::new(vec![]);
        let id = ann.add(Feature {
            id: Default::default(),
            location: seqforge_core::Location::simple(0..9),
            raw_kind: "misc_feature".to_string(),
            label: "region".to_string(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        });
        // show_cds is off; a misc_feature only translates when individually toggled.
        let mut d = TranslationDisplay::default();
        assert!(
            build_translation_cache(seq, &ann, 1, d.clone(), false)
                .feature_glyphs
                .is_empty()
        );
        d.features.insert(id);
        let cache = build_translation_cache(seq, &ann, 1, d, false);
        assert_eq!(
            cache.feature_glyphs.len(),
            1,
            "toggled feature must translate"
        );
        // ATG AAA TAA anchored at the feature start → M K *.
        assert_eq!(
            cache.feature_glyphs[0]
                .glyphs
                .iter()
                .map(|g| g.ch)
                .collect::<String>(),
            "MK*"
        );
    }

    #[test]
    fn codon_extend_keeps_both_codons_whole_in_either_direction() {
        // Codons: A=[0,3), B=[3,6), C=[6,9).
        // Reaching right from A to C → [A.start, C.end) = 0..9.
        let s = codon_extend(&(0..3), &(6..9));
        assert_eq!(s.ordered(), (0, 9));
        // Reaching left from C to A → still 0..9; the origin codon C keeps its
        // 3′ base (index 8), which the old nt-level path clipped.
        let s = codon_extend(&(6..9), &(0..3));
        assert_eq!(s.ordered(), (0, 9));
        assert_eq!(
            s.anchor, 9,
            "reverse selection anchors at the origin's 3′ edge"
        );
        // Clicking the anchor codon itself selects exactly that codon.
        assert_eq!(codon_extend(&(3..6), &(3..6)).ordered(), (3, 6));
    }

    #[test]
    fn each_translated_feature_gets_its_own_glyphs() {
        use seqforge_core::{Feature, Strand};
        let seq = b"ATGAAATAAATGCCCTAA";
        let mut ann = seqforge_core::Annotations::new(vec![]);
        let mk = |range: std::ops::Range<usize>| Feature {
            id: Default::default(),
            location: seqforge_core::Location::simple(range),
            raw_kind: "CDS".to_string(),
            label: "c".to_string(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        };
        // Two overlapping CDS features (0..12 and 6..18 share columns 6..12).
        // No band packing now — each owns its glyphs, drawn under its own bar.
        let id0 = ann.add(mk(0..12));
        let id1 = ann.add(mk(6..18));
        let d = TranslationDisplay {
            show_cds: true,
            ..Default::default()
        };
        let cache = build_translation_cache(seq, &ann, 1, d, false);
        assert_eq!(cache.feature_glyphs.len(), 2);
        assert!(cache.feature_has_aa(id0));
        assert!(cache.feature_has_aa(id1));
    }

    fn cds_feature(
        range: std::ops::Range<usize>,
        strand: seqforge_core::Strand,
    ) -> seqforge_core::Feature {
        seqforge_core::Feature {
            id: Default::default(),
            location: seqforge_core::Location::simple(range),
            raw_kind: "CDS".to_string(),
            label: "c".to_string(),
            strand,
            qualifiers: Default::default(),
            lineage: None,
        }
    }

    #[test]
    fn cds_without_a_stop_runs_on_to_the_next_stop() {
        use seqforge_core::Strand;
        // CDS ATG AAA (0..6) then GGG CCC TAA.
        let seq = b"ATGAAAGGGCCCTAAGG";
        let mut ann = seqforge_core::Annotations::new(vec![]);
        let id = ann.add(cds_feature(0..6, Strand::Forward));
        let d = TranslationDisplay {
            show_cds: true,
            ..Default::default()
        };
        let cache = build_translation_cache(seq, &ann, 1, d.clone(), false);
        let fa = cache.feature_aa(id).unwrap();
        let aas: String = fa.glyphs.iter().map(|g| g.ch).collect();
        assert_eq!(aas, "MKGP*");
        assert!(fa.glyphs[..2].iter().all(|g| !g.runon));
        assert!(fa.glyphs[2..].iter().all(|g| g.runon));
        assert_eq!(fa.runon_pieces, vec![6..15]);
        assert_eq!(fa.runon_range_in(0, 10), Some((6, 10)));
        assert_eq!(fa.runon_range_in(15, 17), None);

        // Toggle off → just the CDS's own residues.
        let off = TranslationDisplay {
            show_runon: false,
            ..d
        };
        let cache = build_translation_cache(seq, &ann, 1, off, false);
        let fa = cache.feature_aa(id).unwrap();
        assert_eq!(fa.glyphs.iter().map(|g| g.ch).collect::<String>(), "MK");
        assert!(fa.runon_pieces.is_empty());
    }

    #[test]
    fn cds_ending_in_a_stop_does_not_run_on() {
        use seqforge_core::Strand;
        let seq = b"ATGAAATAAGGGCCC";
        let mut ann = seqforge_core::Annotations::new(vec![]);
        let id = ann.add(cds_feature(0..9, Strand::Forward));
        let d = TranslationDisplay {
            show_cds: true,
            ..Default::default()
        };
        let cache = build_translation_cache(seq, &ann, 1, d, false);
        let fa = cache.feature_aa(id).unwrap();
        assert_eq!(fa.glyphs.iter().map(|g| g.ch).collect::<String>(), "MK*");
        assert!(fa.runon_pieces.is_empty());
    }

    #[test]
    fn reverse_strand_cds_runs_on_leftward() {
        use seqforge_core::Strand;
        // Oriented ATG AAA GGG CCC TAA; the CDS (ATG AAA) is forward 9..15.
        let seq = seqforge_bio::reverse_complement(b"ATGAAAGGGCCCTAA");
        let mut ann = seqforge_core::Annotations::new(vec![]);
        let id = ann.add(cds_feature(9..15, Strand::Reverse));
        let d = TranslationDisplay {
            show_cds: true,
            ..Default::default()
        };
        let cache = build_translation_cache(&seq, &ann, 1, d, false);
        let fa = cache.feature_aa(id).unwrap();
        assert_eq!(fa.glyphs.iter().map(|g| g.ch).collect::<String>(), "MKGP*");
        assert_eq!(fa.runon_pieces, vec![0..9]);
        assert_eq!(fa.strand, Strand::Reverse);
    }

    #[test]
    fn wrapping_or_spliced_cds_is_omitted_not_mistranslated() {
        // P5a correct-by-omission: a spliced (`Join`) or origin-wrapping CDS has
        // no single linear reading frame, so it produces NO glyphs rather than a
        // wrong frame flattened through `bounds` (`0..len`).
        use seqforge_core::{Feature, Location, Span, Strand};
        let seq = b"ATGAAATAAATGCCCTAA"; // len 18
        let cds = |loc: Location| Feature {
            id: Default::default(),
            location: loc,
            raw_kind: "CDS".to_string(),
            label: "c".to_string(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        };
        let mut ann = seqforge_core::Annotations::new(vec![]);
        let linear = ann.add(cds(Location::simple(0..12)));
        let wrapping = ann.add(cds(Location::from_span(Span::new(15, 6)))); // 15..18 ∪ 0..3
        let spliced = ann.add(cds(Location::Join(vec![
            Location::simple(0..6),
            Location::simple(9..15),
        ])));
        let d = TranslationDisplay {
            show_cds: true,
            ..Default::default()
        };
        let cache = build_translation_cache(seq, &ann, 1, d, false);
        assert!(cache.feature_has_aa(linear), "single linear CDS translates");
        assert!(
            !cache.feature_has_aa(wrapping),
            "origin-wrapping CDS omitted"
        );
        assert!(!cache.feature_has_aa(spliced), "spliced Join CDS omitted");
        // Only the one translatable feature appears at all.
        assert_eq!(cache.feature_glyphs.len(), 1);
    }

    /// `ATG AAA TAA` (a 2-residue ORF) padded so frames 2/3 hold no ORF.
    const ORF_SEQ: &[u8] = b"ATGAAATAAGGGCCC";

    fn orf_display(min_aa: usize) -> TranslationDisplay {
        TranslationDisplay {
            show_orfs: true,
            orf_min_aa: min_aa,
            ..Default::default()
        }
    }

    #[test]
    fn show_orfs_alone_shows_the_frames_that_hold_an_orf_and_only_their_orfs() {
        let d = orf_display(1);
        assert!(d.is_active(), "ORFs alone are enough to show something");
        assert!(d.orfs_only());

        let ann = seqforge_core::Annotations::new(vec![]);
        let cache = build_translation_cache(ORF_SEQ, &ann, 1, d, false);
        let labels: Vec<&str> = cache.frame_lanes.iter().map(|l| l.label.as_str()).collect();
        // Only the frames with an ORF get a lane, never all six by default.
        assert!(labels.contains(&"+1"), "{labels:?}");
        assert!(labels.len() < 6, "frames with no ORF are left out: {labels:?}");
        assert!(cache.frame_lanes.iter().all(|l| !l.orf_runs.is_empty()));

        let plus1 = &cache.frame_lanes[0];
        assert_eq!(plus1.glyphs.iter().map(|g| g.ch).collect::<String>(), "MK*");
        // Every residue drawn in every lane belongs to an ORF of that lane: the
        // non-ORF stretch (GGG CCC) is not painted.
        for lane in &cache.frame_lanes {
            for g in &lane.glyphs {
                assert!(
                    lane.orf_runs.iter().any(|&(s, e)| s <= g.pos && g.pos < e),
                    "{}: residue at {} is outside every ORF",
                    lane.label,
                    g.pos
                );
            }
        }
    }

    #[test]
    fn the_all_frames_view_finds_reverse_strand_orfs_too() {
        let rev = seqforge_bio::reverse_complement(b"ATGAAATAAGGGCCC");
        let ann = seqforge_core::Annotations::new(vec![]);
        let cache = build_translation_cache(&rev, &ann, 1, orf_display(1), false);
        let found: Vec<&super::TransLane> = cache
            .frame_lanes
            .iter()
            .filter(|l| l.strand == Strand::Reverse && !l.glyphs.is_empty())
            .collect();
        assert!(!found.is_empty(), "a reverse-strand ORF is shown");
        assert!(
            found
                .iter()
                .any(|l| l.glyphs.iter().map(|g| g.ch).collect::<String>() == "MK*")
        );
    }

    #[test]
    fn the_length_floor_applies_to_every_orf_shown() {
        let ann = seqforge_core::Annotations::new(vec![]);
        // Floor above the ORF's size: the all-frames view shows nothing, not even empty lanes...
        let cache = build_translation_cache(ORF_SEQ, &ann, 1, orf_display(5), false);
        assert!(cache.frame_lanes.is_empty());

        // ...and so does a lane the user chose: the floor is an ORF option, not a
        // property of one view. The lane still draws the whole frame.
        let mut d = orf_display(5);
        d.frames[0] = true;
        assert!(!d.orfs_only(), "choosing a frame ends the ORFs-only view");
        let cache = build_translation_cache(ORF_SEQ, &ann, 1, d.clone(), false);
        assert_eq!(cache.frame_lanes.len(), 1);
        assert!(cache.frame_lanes[0].orf_runs.is_empty());
        assert_eq!(
            cache.frame_lanes[0]
                .glyphs
                .iter()
                .map(|g| g.ch)
                .collect::<String>(),
            "MK*GP"
        );
        d.orf_min_aa = 2;
        let cache = build_translation_cache(ORF_SEQ, &ann, 1, d, false);
        assert_eq!(cache.frame_lanes[0].orf_runs, vec![(0, 9)]);
    }

    #[test]
    fn orf_options_choose_the_start_rule_and_the_strands() {
        let ann = seqforge_core::Annotations::new(vec![]);
        // Forward only: the three reverse lanes are not drawn at all.
        let mut d = orf_display(1);
        d.orf_forward_only = true;
        let cache = build_translation_cache(ORF_SEQ, &ann, 1, d, false);
        let labels: Vec<&str> = cache.frame_lanes.iter().map(|l| l.label.as_str()).collect();
        assert!(!labels.is_empty() && labels.len() <= 3, "{labels:?}");
        assert!(labels.iter().all(|l| l.starts_with('+')), "{labels:?}");

        // Stop-to-stop counts a stretch with no Met: `GGGCCC` after the stop.
        let seq = b"AAAGGGTAAGGG";
        let met = build_translation_cache(seq, &ann, 1, orf_display(1), false);
        let mut d = orf_display(1);
        d.orf_stop_to_stop = true;
        let any = build_translation_cache(seq, &ann, 1, d, false);
        let runs = |c: &super::TranslationCache| {
            c.frame_lanes
                .iter()
                .map(|l| l.orf_runs.len())
                .sum::<usize>()
        };
        assert!(runs(&any) > runs(&met), "{} vs {}", runs(&any), runs(&met));
    }

    #[test]
    fn without_show_orfs_nothing_changes() {
        let d = TranslationDisplay::default();
        assert!(!d.is_active() && !d.orfs_only());
        let ann = seqforge_core::Annotations::new(vec![]);
        assert!(
            build_translation_cache(ORF_SEQ, &ann, 1, d, false)
                .frame_lanes
                .is_empty()
        );
    }
}
