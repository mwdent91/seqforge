//! Ruler track — the base-position numbers above each block's strands.
//! Position-owned, no interaction.

use egui::{Align2, Painter, Pos2};

use crate::viewer::track::{BlockCtx, BlockGeom, Track};

/// Extra room above a protein's ruler numbers. A protein has one row of residues, so
/// the rail and its ticks sit directly on the ruler; this keeps the numbers clear of
/// them. The layout adds the same amount to the ruler's height.
pub(crate) const PROTEIN_GAP: f32 = 6.0;

pub(crate) struct RulerTrack;

impl Track for RulerTrack {
    fn block_height(&self, ctx: &BlockCtx) -> f32 {
        ctx.style.ruler_h
    }

    fn paint(&self, ctx: &BlockCtx, geom: &BlockGeom, painter: &Painter) {
        let style = ctx.style;
        let block_len = ctx.block_end - ctx.block_start;
        let y = geom.y0 + if style.protein { PROTEIN_GAP } else { 0.0 };
        for col in 0..block_len {
            let abs = ctx.block_start + col;
            if abs == 0 || (abs + 1) % 10 == 0 {
                painter.text(
                    Pos2::new(geom.seq_x0 + col as f32 * style.char_width, y),
                    Align2::LEFT_TOP,
                    format!("{}", abs + 1),
                    style.ruler_font.clone(),
                    style.ruler_text,
                );
            }
        }
    }
}
