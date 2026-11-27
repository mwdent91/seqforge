//! A snapshot of the peptide picture: a dialog for the file format and the background (the pane's
//! own, white, black, any color, or transparent), then the picture is captured from the window and
//! written to an image file. GUI-only, like the rest of the peptide editor.
//!
//! How it captures: the window is asked for a screenshot (eframe's `ViewportCommand::Screenshot`)
//! while the picture is drawn on the chosen background with its selection hidden. A picture longer
//! than the pane is captured a pane at a time, scrolling between shots, and the shots are joined. A
//! transparent snapshot is captured twice, over black and over white; what each pixel shows over
//! the two says how opaque it is and what color it is, so soft edges and translucent fills are
//! right, not cut out with a hard mask.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use egui::{Color32, Context, Pos2, Rect, Vec2};
use egui_file_dialog::FileDialog;

/// The image file formats.
#[derive(Clone, Copy, PartialEq, Eq, Debug, serde::Serialize, serde::Deserialize)]
pub enum Format {
    Png,
    /// No transparency: a transparent background is not offered with it.
    Jpeg,
}

impl Format {
    fn extension(self) -> &'static str {
        match self {
            Format::Png => "png",
            Format::Jpeg => "jpg",
        }
    }
}

/// What the picture is drawn on.
#[derive(Clone, Copy, PartialEq, Eq, Debug, serde::Serialize, serde::Deserialize)]
pub enum Background {
    /// The pane's own background (Settings → Appearance → Sequence panel background).
    Pane,
    White,
    Black,
    Custom,
    Transparent,
}

/// What the dialog chooses.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub format: Format,
    pub background: Background,
    /// The color of `Background::Custom`.
    pub custom: Color32,
    /// JPEG quality, 1–100.
    pub quality: u8,
}

impl Default for Options {
    fn default() -> Self {
        Self { format: Format::Png, background: Background::Pane, custom: Color32::from_rgb(0xf4, 0xf1, 0xe8), quality: 92 }
    }
}

/// `Options` as the file keeps them (the color as four bytes).
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(default)]
struct Saved {
    format: Format,
    background: Background,
    custom: [u8; 4],
    quality: u8,
}

impl Default for Saved {
    fn default() -> Self {
        Saved::from(Options::default())
    }
}

impl From<Options> for Saved {
    fn from(o: Options) -> Self {
        Saved { format: o.format, background: o.background, custom: o.custom.to_array(), quality: o.quality }
    }
}

impl From<Saved> for Options {
    fn from(s: Saved) -> Self {
        let [r, g, b, a] = s.custom;
        Options { format: s.format, background: s.background, custom: Color32::from_rgba_unmultiplied(r, g, b, a), quality: s.quality.clamp(1, 100) }
    }
}

/// Where the snapshot choices are kept: one file for the whole app, so every peptide, and every
/// run of the app, starts from what was chosen last.
fn options_path() -> PathBuf {
    crate::config::paths::config_dir().join("peptide-snapshot.json")
}

/// The choices made last, from any peptide: read from the file the first time, then kept here.
static LAST: std::sync::Mutex<Option<Options>> = std::sync::Mutex::new(None);

/// What the dialog starts from.
fn last_options() -> Options {
    let mut g = LAST.lock().unwrap_or_else(|e| e.into_inner());
    *g.get_or_insert_with(|| {
        std::fs::read_to_string(options_path())
            .ok()
            .and_then(|t| serde_json::from_str::<Saved>(&t).ok())
            .map_or_else(Options::default, Options::from)
    })
}

/// Remember the choices (and write them down when they changed).
fn remember(o: Options) {
    let changed = {
        let mut g = LAST.lock().unwrap_or_else(|e| e.into_inner());
        let changed = g.is_some_and(|p| Saved::from(p).custom != Saved::from(o).custom || p.format != o.format || p.background != o.background || p.quality != o.quality);
        *g = Some(o);
        changed
    };
    if changed {
        // Best effort: a choice that cannot be written is only forgotten at exit.
        if let Ok(json) = serde_json::to_string_pretty(&Saved::from(o)) {
            let path = options_path();
            if let Some(dir) = path.parent() {
                let _ = std::fs::create_dir_all(dir);
            }
            let _ = std::fs::write(path, json);
        }
    }
}

/// One shot of the capture: where it goes in the finished image, and its pixels (RGBA).
struct Part {
    pass: usize,
    x: usize,
    y: usize,
    w: usize,
    h: usize,
    rgba: Vec<u8>,
}

/// A screenshot asked for and not yet back.
struct Request {
    /// The part of the screen it is of (points).
    crop: Rect,
    /// Where that part sits in the picture (points from the picture's top left).
    at: Vec2,
    /// The picture ends in it.
    last: bool,
}

/// A capture in progress.
struct Run {
    options: Options,
    /// Where the image is written; `None` copies it to the clipboard instead.
    path: Option<PathBuf>,
    /// The background of each pass: one, or black then white for a transparent snapshot.
    passes: Vec<Color32>,
    pass: usize,
    tile: usize,
    /// How far the picture scrolls between shots, once known.
    step: f32,
    request: Option<Request>,
    parts: Vec<Part>,
    /// The picture's size in points, from the first frame drawn.
    size: Option<Vec2>,
    /// Frames spent; a capture that does not come back is given up on.
    frames: u32,
}

enum Stage {
    Idle,
    /// The dialog.
    Options(Options),
    /// The Save As dialog, with what was chosen.
    Picking(Options, Box<FileDialog>),
    Running(Run),
    /// The result, until the user closes it.
    Done(Result<Outcome, String>),
}

/// What a finished snapshot did with the image.
enum Outcome {
    Saved(PathBuf),
    Copied,
}

/// A peptide tab's snapshot: closed, in a dialog, capturing, or showing the result.
pub struct Snapshot {
    stage: Stage,
}

impl Default for Snapshot {
    fn default() -> Self {
        Self { stage: Stage::Idle }
    }
}

/// How many shots a capture may take before it is given up on.
const MAX_TILES: usize = 60;
/// Frames to wait for a screenshot before giving up.
const MAX_WAIT: u32 = 600;

impl Snapshot {
    /// Open the dialog.
    pub fn open(&mut self) {
        if matches!(self.stage, Stage::Idle | Stage::Done(_)) {
            self.stage = Stage::Options(last_options());
        }
    }

    /// The picture is being captured: the tab draws it for the camera.
    pub fn running(&self) -> bool {
        matches!(self.stage, Stage::Running(_))
    }

    /// The background to draw the picture on this frame while capturing.
    pub fn capture_background(&self) -> Option<Color32> {
        match &self.stage {
            Stage::Running(r) => r.passes.get(r.pass).copied(),
            _ => None,
        }
    }

    /// Where to scroll the picture to this frame while capturing (`view` is the pane's size).
    pub fn scroll_offset(&mut self, view: Vec2, wrap: bool) -> Option<Vec2> {
        let Stage::Running(r) = &mut self.stage else { return None };
        if r.step <= 0.0 {
            r.step = (0.9 * if wrap { view.y } else { view.x }).max(60.0);
        }
        let at = r.tile as f32 * r.step;
        Some(if wrap { Vec2::new(0.0, at) } else { Vec2::new(at, 0.0) })
    }

    /// Draw whatever window the snapshot has up (the options, the Save As, the result). `name` is
    /// the peptide's, for the file name; `pane` the background of the pane.
    pub fn show(&mut self, ctx: &Context, name: &str, pane: Color32) {
        match &mut self.stage {
            Stage::Idle | Stage::Running(_) => {}
            Stage::Options(o) => {
                let (mut go, mut copy, mut cancel) = (false, false, false);
                let mut open = true;
                crate::modal::window(ctx, "Snapshot of the peptide")
                    .collapsible(false)
                    .resizable(false)
                    .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                    .open(&mut open)
                    .show(ctx, |ui| {
                        egui::Grid::new("peptide_snapshot_fields").num_columns(2).spacing([12.0, 8.0]).show(ui, |ui| {
                            ui.label("Format");
                            ui.horizontal(|ui| {
                                ui.selectable_value(&mut o.format, Format::Png, "PNG").on_hover_text("Lossless, and the only format that can be transparent");
                                ui.selectable_value(&mut o.format, Format::Jpeg, "JPEG").on_hover_text("Smaller, for photos and slides; it cannot be transparent");
                            });
                            ui.end_row();
                            if o.format == Format::Jpeg && o.background == Background::Transparent {
                                o.background = Background::White;
                            }
                            ui.label("Background");
                            ui.vertical(|ui| {
                                ui.radio_value(&mut o.background, Background::Pane, "As in the pane").on_hover_text("The background the picture has on screen");
                                ui.radio_value(&mut o.background, Background::White, "White");
                                ui.radio_value(&mut o.background, Background::Black, "Black");
                                ui.horizontal(|ui| {
                                    ui.radio_value(&mut o.background, Background::Custom, "Color").on_hover_text("Any color you choose");
                                    if egui::color_picker::color_edit_button_srgba(ui, &mut o.custom, egui::color_picker::Alpha::Opaque).on_hover_text("Choose the background color").changed() {
                                        o.background = Background::Custom;
                                    }
                                });
                                ui.add_enabled_ui(o.format == Format::Png, |ui| {
                                    ui.radio_value(&mut o.background, Background::Transparent, "Transparent")
                                        .on_hover_text("No background at all, for laying the picture over a slide or a page (PNG only)")
                                        .on_disabled_hover_text("JPEG cannot be transparent; choose PNG");
                                });
                            });
                            ui.end_row();
                            if o.format == Format::Jpeg {
                                ui.label("Quality");
                                ui.add(egui::Slider::new(&mut o.quality, 40..=100)).on_hover_text("Higher is sharper and a bigger file");
                                ui.end_row();
                            }
                        });
                        ui.add_space(4.0);
                        ui.weak("The whole picture is captured, selection hidden, at the size it has on screen.");
                        ui.add_space(6.0);
                        ui.horizontal(|ui| {
                            if ui.button("Save As\u{2026}").on_hover_text("Choose where to write the image").clicked() {
                                go = true;
                            }
                            if ui.button("Copy to Clipboard").on_hover_text("Put the image on the clipboard to paste into a slide, document or email; nothing is written to disk").clicked() {
                                copy = true;
                            }
                            if ui.button("Cancel").on_hover_text("Take no snapshot").clicked() {
                                cancel = true;
                            }
                        });
                    });
                let chosen = *o;
                remember(chosen);
                if go {
                    let mut d = FileDialog::new().default_file_name(&format!("{}.{}", file_stem(name), chosen.format.extension()));
                    d.save_file();
                    self.stage = Stage::Picking(chosen, Box::new(d));
                } else if copy {
                    self.stage = Stage::Running(Run::new(chosen, None, pane));
                    ctx.request_repaint();
                } else if cancel || !open {
                    self.stage = Stage::Idle;
                }
            }
            Stage::Picking(o, dialog) => {
                dialog.update(ctx);
                let options = *o;
                if let Some(p) = dialog.picked() {
                    let path = with_extension(p, options.format);
                    self.stage = Stage::Running(Run::new(options, Some(path), pane));
                    ctx.request_repaint();
                } else if matches!(dialog.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                    self.stage = Stage::Idle;
                }
            }
            Stage::Done(result) => {
                let mut close = false;
                let mut open = true;
                crate::modal::window(ctx, "Snapshot of the peptide")
                    .collapsible(false)
                    .resizable(false)
                    .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
                    .open(&mut open)
                    .show(ctx, |ui| {
                        match result {
                            Ok(Outcome::Saved(p)) => ui.label(format!("Saved {}", p.display())),
                            Ok(Outcome::Copied) => ui.label("Copied the snapshot to the clipboard"),
                            Err(e) => ui.colored_label(ui.visuals().error_fg_color, format!("No snapshot was written: {e}")),
                        };
                        if ui.button("OK").on_hover_text("Close this").clicked() {
                            close = true;
                        }
                    });
                if close || !open {
                    self.stage = Stage::Idle;
                }
            }
        }
    }

    /// Take in a screenshot that has come back; call it once a frame, before the picture is drawn.
    pub fn receive(&mut self, ctx: &Context, tab: u64) {
        let Stage::Running(r) = &mut self.stage else { return };
        r.frames += 1;
        if r.frames > MAX_WAIT {
            self.stage = Stage::Done(Err("the window did not return a screenshot".into()));
            return;
        }
        ctx.request_repaint();
        let Some(req) = &r.request else { return };
        let got = ctx.input(|i| {
            i.events.iter().find_map(|e| match e {
                egui::Event::Screenshot { user_data, image, .. } if user_data.data.as_ref().and_then(|d| d.downcast_ref::<(&'static str, u64)>()).is_some_and(|m| *m == ("peptide-snapshot", tab)) => {
                    Some(Arc::clone(image))
                }
                _ => None,
            })
        });
        let Some(image) = got else { return };
        let ppp = ctx.pixels_per_point();
        let px = |v: f32| (v * ppp).round().max(0.0) as usize;
        let [iw, ih] = image.size;
        let (x0, y0) = (px(req.crop.min.x).min(iw), px(req.crop.min.y).min(ih));
        let (x1, y1) = (px(req.crop.max.x).min(iw), px(req.crop.max.y).min(ih));
        let (w, h) = (x1.saturating_sub(x0), y1.saturating_sub(y0));
        let mut rgba = Vec::with_capacity(w * h * 4);
        for y in y0..y1 {
            for x in x0..x1 {
                let c = image.pixels[y * iw + x];
                rgba.extend_from_slice(&[c.r(), c.g(), c.b(), 255]);
            }
        }
        r.parts.push(Part { pass: r.pass, x: px(req.at.x), y: px(req.at.y), w, h, rgba });
        let last = req.last;
        r.request = None;
        r.pass += 1;
        if r.pass >= r.passes.len() {
            r.pass = 0;
            if last {
                let size = r.size.unwrap_or(Vec2::ZERO);
                let result = finish(r, size, ppp).and_then(|(w, h, rgba)| match &r.path {
                    Some(path) => write_image(path, r.options, w as u32, h as u32, rgba).map(|()| Outcome::Saved(path.clone())),
                    None => {
                        ctx.copy_image(egui::ColorImage::from_rgba_unmultiplied([w, h], &rgba));
                        Ok(Outcome::Copied)
                    }
                });
                self.stage = Stage::Done(result);
                return;
            }
            r.tile += 1;
            if r.tile >= MAX_TILES {
                self.stage = Stage::Done(Err("the picture is too long to capture".into()));
            }
        }
    }

    /// Ask for the screenshot of what is drawn now. `area_min` is the top left of the picture's
    /// area on screen, `clip` what of it is visible, and `picture` the drawing's rect within the
    /// area (the picture alone, without the empty pane around it). `wrap` says which way it scrolls.
    pub fn capture(&mut self, ctx: &Context, tab: u64, area_min: Pos2, clip: Rect, picture: Rect, wrap: bool) {
        let Stage::Running(r) = &mut self.stage else { return };
        if r.request.is_some() {
            return;
        }
        r.size = Some(picture.size());
        let visible = clip.translate(-area_min.to_vec2()).intersect(picture);
        if visible.width() <= 0.0 || visible.height() <= 0.0 {
            self.stage = Stage::Done(Err("the picture is not on screen".into()));
            return;
        }
        let end = if wrap { visible.max.y >= picture.max.y - 0.5 } else { visible.max.x >= picture.max.x - 0.5 };
        r.request = Some(Request { crop: visible.translate(area_min.to_vec2()), at: visible.min - picture.min, last: end });
        ctx.send_viewport_cmd(egui::ViewportCommand::Screenshot(egui::UserData::new(("peptide-snapshot", tab))));
        ctx.request_repaint();
    }
}

impl Run {
    /// A capture to start: one pass on the chosen background, or black then white for a
    /// transparent one (`pane` is the pane's own background).
    fn new(options: Options, path: Option<PathBuf>, pane: Color32) -> Self {
        let passes = match options.background {
            Background::Pane => vec![pane],
            Background::White => vec![Color32::WHITE],
            Background::Black => vec![Color32::BLACK],
            Background::Custom => vec![options.custom],
            Background::Transparent => vec![Color32::BLACK, Color32::WHITE],
        };
        Run { options, path, passes, pass: 0, tile: 0, step: 0.0, request: None, parts: Vec::new(), size: None, frames: 0 }
    }
}

/// Join the parts into one image: `(width, height, RGBA)` in pixels.
fn finish(r: &Run, size: Vec2, ppp: f32) -> Result<(usize, usize, Vec<u8>), String> {
    let w = (size.x * ppp).round().max(1.0) as usize;
    let h = (size.y * ppp).round().max(1.0) as usize;
    let mut images: Vec<Vec<u8>> = r
        .passes
        .iter()
        .map(|c| (0..w * h).flat_map(|_| [c.r(), c.g(), c.b(), 255]).collect())
        .collect();
    for p in &r.parts {
        let img = &mut images[p.pass];
        for row in 0..p.h {
            let y = p.y + row;
            if y >= h {
                break;
            }
            let n = p.w.min(w.saturating_sub(p.x));
            let (d, s) = ((y * w + p.x) * 4, row * p.w * 4);
            img[d..d + n * 4].copy_from_slice(&p.rgba[s..s + n * 4]);
        }
    }
    let rgba = if images.len() == 2 { unmix(&images[0], &images[1]) } else { images.swap_remove(0) };
    Ok((w, h, rgba))
}

/// The picture over black and over white, as one image with an alpha channel: a pixel that shows
/// the same over both is opaque; one that shows black over black and white over white is clear.
fn unmix(black: &[u8], white: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(black.len());
    for (b, w) in black.chunks_exact(4).zip(white.chunks_exact(4)) {
        let d = ((w[0] as f32 - b[0] as f32) + (w[1] as f32 - b[1] as f32) + (w[2] as f32 - b[2] as f32)) / 3.0;
        let a = (1.0 - d / 255.0).clamp(0.0, 1.0);
        if a < 1.0 / 255.0 {
            out.extend_from_slice(&[0, 0, 0, 0]);
        } else {
            let un = |v: u8| (v as f32 / a).round().clamp(0.0, 255.0) as u8;
            out.extend_from_slice(&[un(b[0]), un(b[1]), un(b[2]), (a * 255.0).round() as u8]);
        }
    }
    out
}

fn write_image(path: &Path, o: Options, w: u32, h: u32, rgba: Vec<u8>) -> Result<(), String> {
    let e = |e: image::ImageError| format!("{}: {e}", path.display());
    match o.format {
        Format::Png => image::save_buffer(path, &rgba, w, h, image::ColorType::Rgba8).map_err(e),
        Format::Jpeg => {
            let rgb: Vec<u8> = rgba.chunks_exact(4).flat_map(|p| [p[0], p[1], p[2]]).collect();
            let file = std::fs::File::create(path).map_err(|x| format!("{}: {x}", path.display()))?;
            let mut enc = image::codecs::jpeg::JpegEncoder::new_with_quality(std::io::BufWriter::new(file), o.quality);
            enc.encode(&rgb, w, h, image::ExtendedColorType::Rgb8).map_err(e)
        }
    }
}

/// A peptide's name as a file name's start: what the file systems allow, nothing else changed.
fn file_stem(name: &str) -> String {
    seqforge_bio::peptide_file_name(name, "peptide")
}

/// `path` with the format's extension unless it has one that fits.
fn with_extension(path: &Path, f: Format) -> PathBuf {
    let ext = path.extension().and_then(|e| e.to_str()).map(str::to_ascii_lowercase);
    let fits = match f {
        Format::Png => ext.as_deref() == Some("png"),
        Format::Jpeg => matches!(ext.as_deref(), Some("jpg" | "jpeg")),
    };
    if fits {
        path.to_path_buf()
    } else {
        let mut s = path.as_os_str().to_owned();
        s.push(".");
        s.push(f.extension());
        PathBuf::from(s)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A pixel's color and opacity come back from the two shots over black and white.
    #[test]
    fn transparency_is_recovered_from_black_and_white_shots() {
        // Opaque red; half-opaque red; nothing.
        let black = [255, 0, 0, 255, 128, 0, 0, 255, 0, 0, 0, 255];
        let white = [255, 0, 0, 255, 255, 127, 127, 255, 255, 255, 255, 255];
        let out = unmix(&black, &white);
        assert_eq!(&out[0..4], &[255, 0, 0, 255]);
        assert!((out[7] as i32 - 128).abs() <= 2, "half opaque: {}", out[7]);
        assert!(out[4] >= 253, "still red: {}", out[4]);
        assert_eq!(&out[8..12], &[0, 0, 0, 0]);
    }

    /// The remembered choices survive their trip through the file, and a short or odd file reads as
    /// the defaults it leaves out.
    #[test]
    fn the_choices_round_trip_through_their_file() {
        let o = Options { format: Format::Jpeg, background: Background::Custom, custom: Color32::from_rgb(1, 2, 3), quality: 70 };
        let back: Options = serde_json::from_str::<Saved>(&serde_json::to_string(&Saved::from(o)).unwrap()).unwrap().into();
        assert_eq!((back.format, back.background, back.custom, back.quality), (o.format, o.background, o.custom, o.quality));
        let partial: Options = serde_json::from_str::<Saved>("{\"quality\": 50}").unwrap().into();
        assert_eq!((partial.format, partial.quality), (Format::Png, 50));
    }

    #[test]
    fn the_file_gets_the_formats_extension() {
        assert_eq!(with_extension(Path::new("a"), Format::Png), PathBuf::from("a.png"));
        assert_eq!(with_extension(Path::new("a.PNG"), Format::Png), PathBuf::from("a.PNG"));
        assert_eq!(with_extension(Path::new("a.png"), Format::Jpeg), PathBuf::from("a.png.jpg"));
        assert_eq!(with_extension(Path::new("a.jpeg"), Format::Jpeg), PathBuf::from("a.jpeg"));
    }
}
