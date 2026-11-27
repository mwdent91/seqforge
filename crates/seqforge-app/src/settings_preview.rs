//! The live preview inside the Settings dialog.
//!
//! A small, private document (its own workspace — it never touches your open
//! files) drawn by the *real* sequence view and the *real* minimap, but with the
//! **draft** settings and theme instead of the saved ones. So what you see is
//! exactly what Apply would give you, before you apply it: colors, text sizes,
//! spacing, the rail, cut-site labels, translations, the minimap's geometry.
//!
//! The sample is built through the same verbs a user would type
//! (`add-feature`, `add-primer`, `enzymes`), so it also exercises the paths real
//! documents use.

use seqforge_core::{EnzymeOp, Target, Topology, ViewId, ViewerRequest};
use seqforge_session::{NullHost, Workspace, execute_bio};

use crate::clipboard::ClipboardState;
use crate::config::Config;
use crate::minimap::MiniMap;
use crate::viewer::SeqViewCache;

/// A feature of the sample: start, end, kind, label, strand flag.
type SampleFeature = (usize, usize, &'static str, &'static str, &'static str);

/// A sequence to look at: a promoter, a coding sequence and a few unique sites,
/// between filler. Long enough to wrap onto several lines.
fn sample_text() -> (String, Vec<SampleFeature>) {
    let lib = seqforge_bio::builtin_features();
    let get = |name: &str| {
        lib.iter()
            .find(|f| f.name == name)
            .map(|f| f.sequence.clone())
    };
    let filler = |n: usize, seed: usize| -> String {
        (0..n)
            .map(|i| b"ACGT"[(i * 7 + seed * 13 + i / 5) % 4] as char)
            .collect()
    };
    let mut text = String::new();
    let mut features = Vec::new();
    text.push_str(&filler(40, 1));
    if let Some(t7) = get("T7 promoter") {
        features.push((
            text.len(),
            text.len() + t7.len(),
            "promoter",
            "T7 promoter",
            "+",
        ));
        text.push_str(&t7);
    }
    text.push_str(&filler(24, 2));
    // A cloning site with a few well-known enzymes.
    text.push_str("GGATCCGAATTCAAGCTTGCGGCCGC");
    text.push_str(&filler(16, 3));
    let cds = get("EGFP")
        .map(|s| s.chars().take(180).collect::<String>())
        .unwrap_or_else(|| format!("ATG{}TAA", filler(90, 4)));
    features.push((text.len(), text.len() + cds.len(), "CDS", "Sample CDS", "+"));
    text.push_str(&cds);
    text.push_str(&filler(60, 5));
    (text, features)
}

/// The preview's private document, caches and clipboard.
pub struct SettingsPreview {
    ws: Workspace,
    seq_views: SeqViewCache,
    minimap: MiniMap,
    clipboard: ClipboardState,
    view: ViewId,
}

impl SettingsPreview {
    pub fn new() -> Self {
        let (text, features) = sample_text();
        let mut ws = Workspace::default();
        let view = ws.new_buffer(
            "Preview".into(),
            text.clone().into_bytes(),
            Topology::Circular,
        );
        let mut host = NullHost::default();
        let mut run = |req: ViewerRequest| {
            let _ = execute_bio(&mut ws, &mut host, req);
        };
        for (start, end, kind, label, strand) in features {
            run(ViewerRequest::AddFeature {
                start,
                end,
                kind: kind.to_string(),
                label: label.to_string(),
                strand: strand.to_string(),
                color: None,
                note: None,
                target: Target::active(),
            });
        }
        // A forward primer on the T7 site, when it is there.
        if let Some(t7) = seqforge_bio::builtin_primers()
            .iter()
            .find(|p| p.name == "T7")
            && let Some(at) = text.find(&t7.sequence)
        {
            run(ViewerRequest::AddPrimer {
                name: Some("T7".into()),
                sequence: t7.sequence.clone(),
                start: Some(at),
                end: Some(at + t7.sequence.len()),
                strand: "+".into(),
                target: Target::active(),
            });
        }
        run(ViewerRequest::Enzymes {
            query: "BamHI EcoRI HindIII NotI".into(),
            op: EnzymeOp::Set,
            target: Target::active(),
            dam: false,
            dcm: false,
            cpg: false,
        });
        let mut seq_views = SeqViewCache::default();
        let sv = seq_views.get_or_default(view);
        sv.translation.show_cds = true;
        Self {
            ws,
            seq_views,
            minimap: MiniMap::default(),
            clipboard: ClipboardState::default(),
            view,
        }
    }

    /// Draw the sequence view into `ui`, `height` tall, with `cfg` (the draft).
    pub fn show_sequence(&mut self, ui: &mut egui::Ui, cfg: &Config, height: f32) {
        let mut cmds = Vec::new();
        let sv = self.seq_views.get_or_default(self.view);
        let view = self.view;
        let width = ui.available_width();
        ui.allocate_ui(egui::vec2(width, height), |ui| {
            ui.set_min_size(egui::vec2(width, height));
            let rect = ui.max_rect();
            ui.painter().rect_filled(
                rect,
                0.0,
                cfg.theme
                    .ui
                    .sequence_bg
                    .map_or(ui.visuals().panel_fill, |c| c.0),
            );
            egui::ScrollArea::vertical()
                .max_height(height)
                .auto_shrink([false, false])
                .id_salt("settings_preview_seq")
                .show(ui, |ui| {
                    let ws = &mut self.ws;
                    let clipboard = &mut self.clipboard;
                    let _ = ws.with_view_buffer(view, |v, buf, ann| {
                        seqforge_core::rescan_if_stale(v, buf, &seqforge_session::Bio);
                        sv.show(ui, v, buf, ann, &mut cmds, cfg, false, clipboard);
                    });
                });
        });
    }

    /// Draw the minimap into `ui`, a square `size` on a side, with `cfg` (the draft).
    pub fn show_minimap(&mut self, ui: &mut egui::Ui, cfg: &Config, size: f32) {
        let mut cmds = Vec::new();
        ui.allocate_ui(egui::vec2(size, size), |ui| {
            ui.set_min_size(egui::vec2(size, size));
            self.minimap
                .show(ui, &mut self.ws, &self.seq_views, &mut cmds, cfg);
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::theme::HexColor;

    /// One frame of the sequence preview; the shapes it painted, as text.
    fn paint(preview: &mut SettingsPreview, cfg: &Config) -> String {
        let ctx = egui::Context::default();
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(700.0, 500.0),
            )),
            ..Default::default()
        };
        // Two passes: the first lays the fonts out.
        let mut last = String::new();
        for _ in 0..2 {
            let out = ctx.run(raw.clone(), |ctx| {
                egui::CentralPanel::default().show(ctx, |ui| {
                    preview.show_sequence(ui, cfg, 180.0);
                });
            });
            last = format!("{:?}", out.shapes);
        }
        last
    }

    #[test]
    fn the_sample_has_features_a_primer_and_cut_sites() {
        let mut p = SettingsPreview::new();
        let (features, primers, sites) =
            p.ws.with_view_buffer(p.view, |v, _, ann| {
                (ann.len(), ann.primers_len(), v.cut_sites.len())
            })
            .unwrap();
        assert!(features >= 2, "{features} features");
        assert_eq!(primers, 1);
        assert!(sites >= 3, "{sites} cut sites");
    }

    #[test]
    fn the_preview_draws_the_draft_not_the_saved_settings() {
        let mut p = SettingsPreview::new();
        let base = Config::default();
        let plain = paint(&mut p, &base);
        assert!(!plain.is_empty());

        // A bigger text size changes what is drawn.
        let mut big = base.clone();
        big.settings.font.sequence_size += 6.0;
        assert_ne!(paint(&mut p, &big), plain, "text size reaches the preview");

        // So does a color...
        let mut recoloured = base.clone();
        recoloured.theme.bases.a = HexColor(egui::Color32::from_rgb(1, 2, 3));
        assert_ne!(
            paint(&mut p, &recoloured),
            plain,
            "a base color reaches the preview"
        );

        // ...and the sequence panel background.
        let mut bg = base.clone();
        bg.theme.ui.sequence_bg = Some(HexColor(egui::Color32::from_rgb(9, 8, 7)));
        assert_ne!(
            paint(&mut p, &bg),
            plain,
            "the panel background reaches the preview"
        );

        // Drawing the saved config again is unchanged: the preview keeps no residue.
        assert_eq!(paint(&mut p, &base), plain);
    }

    #[test]
    fn the_minimap_preview_draws() {
        let mut p = SettingsPreview::new();
        let cfg = Config::default();
        let ctx = egui::Context::default();
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(600.0, 400.0),
            )),
            ..Default::default()
        };
        let out = ctx.run(raw, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| p.show_minimap(ui, &cfg, 180.0));
        });
        assert!(!out.shapes.is_empty());
    }
}
