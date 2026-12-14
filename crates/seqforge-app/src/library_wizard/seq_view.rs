//! The sequence view of the position step: a monospace grid painted into one rectangle, wrapped
//! at a width that fits (a multiple of 10), with tracks stacked under each row of residues: a
//! residue ruler, the CDR band, one row per antibody numbering scheme found on the record, and
//! the nucleotides for a nucleotide template.

use std::collections::BTreeSet;

use egui::{Align2, Color32, FontId, Pos2, Rect, Sense, Ui, vec2};
use seqforge_library::sites::NumberingTrack;
use seqforge_library::template::{Alphabet, Template};

/// A click on a residue.
pub struct Click {
    pub index: usize,
    pub shift: bool,
    pub ctrl: bool,
}

pub struct SeqView<'a> {
    pub template: &'a Template,
    pub tracks: &'a [NumberingTrack],
    pub cdr: &'a [Option<u8>],
    /// Residues already in the position table.
    pub in_table: &'a BTreeSet<usize>,
    pub selected: &'a BTreeSet<usize>,
}

const MARGIN: f32 = 62.0;
const RULER_H: f32 = 14.0;
const RES_H: f32 = 18.0;
const BAND_H: f32 = 5.0;
const TRACK_H: f32 = 12.0;
const NT_H: f32 = 13.0;
const BLOCK_GAP: f32 = 12.0;

fn cdr_color(k: u8) -> Color32 {
    match k {
        1 => Color32::from_rgb(230, 150, 70),
        2 => Color32::from_rgb(90, 170, 220),
        _ => Color32::from_rgb(130, 200, 110),
    }
}

impl SeqView<'_> {
    fn geometry(&self, width: f32) -> (f32, usize, f32) {
        let nt = self.template.alphabet == Alphabet::Nucleotide;
        let cell = if nt { 24.0 } else { 14.0 };
        let fit = ((width - MARGIN - 8.0) / cell).floor().max(10.0) as usize;
        let wrap = (fit / 10 * 10).max(10);
        let block_h = RULER_H
            + RES_H
            + if self.cdr.iter().any(Option::is_some) { BAND_H } else { 0.0 }
            + TRACK_H * self.tracks.len() as f32
            + if nt { NT_H } else { 0.0 }
            + BLOCK_GAP;
        (cell, wrap, block_h)
    }

    pub fn show(&self, ui: &mut Ui) -> Option<Click> {
        let n = self.template.n_residues();
        let width = ui.available_width();
        let (cell, wrap, block_h) = self.geometry(width);
        let blocks = n.div_ceil(wrap);
        let (rect, resp) = ui.allocate_exact_size(vec2(width, block_h * blocks as f32), Sense::click());
        let painter = ui.painter_at(rect);
        let visuals = ui.visuals().clone();
        let ink = visuals.text_color();
        let weak = visuals.weak_text_color();
        let mono = FontId::monospace(13.0);
        let small = FontId::monospace(9.0);
        let nt = self.template.alphabet == Alphabet::Nucleotide;
        let has_band = self.cdr.iter().any(Option::is_some);
        let hover = resp.hover_pos();
        let mut hovered: Option<usize> = None;
        let clip = ui.clip_rect();

        for b in 0..blocks {
            let top = rect.top() + b as f32 * block_h;
            if top + block_h < clip.top() || top > clip.bottom() {
                continue; // off screen
            }
            let first = b * wrap;
            let last = (first + wrap).min(n);
            let x_of = |i: usize| rect.left() + MARGIN + (i - first) as f32 * cell;
            let mut y = top;
            // Ruler: a tick every 10 residues, labelled.
            painter.text(Pos2::new(rect.left() + 2.0, y + RULER_H * 0.5), Align2::LEFT_CENTER, format!("{}", first + 1), small.clone(), weak);
            for i in first..last {
                if (i + 1) % 10 == 0 {
                    let cx = x_of(i) + cell * 0.5;
                    painter.text(Pos2::new(cx, y + 1.0), Align2::CENTER_TOP, format!("{}", i + 1), small.clone(), weak);
                    painter.line_segment([Pos2::new(cx, y + RULER_H - 3.0), Pos2::new(cx, y + RULER_H)], (1.0, weak));
                }
            }
            y += RULER_H;
            // Residues.
            let res_top = y;
            for i in first..last {
                let r = Rect::from_min_size(Pos2::new(x_of(i), y), vec2(cell, RES_H));
                if self.selected.contains(&i) {
                    painter.rect_filled(r.shrink2(vec2(0.5, 0.0)), 2.0, visuals.selection.bg_fill);
                } else if self.in_table.contains(&i) {
                    painter.rect_filled(r.shrink2(vec2(0.5, 0.0)), 2.0, Color32::from_rgba_unmultiplied(214, 150, 40, 110));
                }
                if hover.is_some_and(|p| r.contains(p)) {
                    painter.rect_stroke(r, 2.0, (1.0, visuals.selection.stroke.color), egui::StrokeKind::Inside);
                    hovered = Some(i);
                }
                let aa = self.template.protein[i] as char;
                painter.text(r.center(), Align2::CENTER_CENTER, aa, mono.clone(), if aa == '*' { Color32::from_rgb(220, 90, 80) } else { ink });
            }
            y += RES_H;
            // CDR band.
            if has_band {
                for i in first..last {
                    if let Some(k) = self.cdr[i] {
                        painter.rect_filled(Rect::from_min_size(Pos2::new(x_of(i), y + 1.0), vec2(cell, BAND_H - 2.0)), 1.0, cdr_color(k));
                    }
                }
                y += BAND_H;
            }
            // Antibody numbering: a label where it is a tens mark, has an insertion code, or starts a
            // run, kept clear of the previous label.
            for t in self.tracks {
                painter.text(Pos2::new(rect.left() + 2.0, y + TRACK_H * 0.5), Align2::LEFT_CENTER, &t.scheme, small.clone(), weak);
                let mut free_from = f32::MIN;
                for i in first..last {
                    let Some(Some(label)) = t.labels.get(i) else { continue };
                    let num_end = label.chars().all(|c| c.is_ascii_digit());
                    let show = !num_end || label.parse::<u32>().is_ok_and(|v| v % 5 == 0) || i == first || t.labels.get(i.wrapping_sub(1)).is_some_and(|p| p.is_none());
                    if !show {
                        continue;
                    }
                    let w = label.len() as f32 * 5.6;
                    let cx = x_of(i) + cell * 0.5;
                    if cx - w * 0.5 < free_from {
                        continue;
                    }
                    free_from = cx + w * 0.5 + 2.0;
                    painter.text(Pos2::new(cx, y + TRACK_H * 0.5), Align2::CENTER_CENTER, label, small.clone(), if num_end { weak } else { ink });
                }
                y += TRACK_H;
            }
            // Nucleotides.
            if nt {
                for i in first..last {
                    let range = self.template.nt_range(i);
                    for (k, p) in range.enumerate() {
                        let base = self.template.coding[p] as char;
                        painter.text(
                            Pos2::new(x_of(i) + cell * (k as f32 + 0.5) / 3.0, y + NT_H * 0.5),
                            Align2::CENTER_CENTER,
                            base,
                            small.clone(),
                            weak,
                        );
                    }
                }
            }
            let _ = res_top;
        }

        if let Some(i) = hovered {
            let aa = self.template.protein[i] as char;
            let mut tip = format!("{aa}{}", i + 1);
            for t in self.tracks {
                if let Some(Some(l)) = t.labels.get(i) {
                    tip.push_str(&format!("\n{} {}", t.scheme, l));
                }
            }
            if let Some(k) = self.cdr.get(i).copied().flatten() {
                tip.push_str(&format!("\nCDR{k}"));
            }
            egui::show_tooltip_at_pointer(ui.ctx(), ui.layer_id(), egui::Id::new("libgen_seq_tip"), |ui: &mut Ui| {
                ui.label(tip);
            });
        }
        if resp.clicked() {
            if let (Some(i), Some(_)) = (hovered, hover) {
                let m = ui.input(|inp| inp.modifiers);
                return Some(Click { index: i, shift: m.shift, ctrl: m.command || m.ctrl });
            }
        }
        None
    }
}
