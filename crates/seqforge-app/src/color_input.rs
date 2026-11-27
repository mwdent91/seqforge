//! The color picker used everywhere in the app: egui's swatch button and picker
//! popup, plus a **Hex** field so a color can be typed or pasted as `#RRGGBB`
//! (`#RRGGBBAA` where transparency is editable) instead of only dialled in as
//! red/green/blue.

use egui::color_picker::{Alpha, color_picker_color32};
use egui::{
    Area, Color32, Frame, Id, Key, Order, Response, Sense, StrokeKind, TextEdit, Ui, UiKind,
};

/// `#RRGGBB`, or `#RRGGBBAA` when `alpha` is editable and the color is not opaque.
pub fn to_hex(c: Color32, alpha: Alpha) -> String {
    if matches!(alpha, Alpha::Opaque) || c.a() == 255 {
        format!("#{:02X}{:02X}{:02X}", c.r(), c.g(), c.b())
    } else {
        let [r, g, b, a] = c.to_srgba_unmultiplied();
        format!("#{r:02X}{g:02X}{b:02X}{a:02X}")
    }
}

/// Parse `RGB`, `RRGGBB` or `RRGGBBAA`, with or without a leading `#`. A missing
/// alpha is opaque.
pub fn parse_hex(s: &str) -> Option<Color32> {
    let s = s.trim().trim_start_matches('#');
    if !s.is_ascii() || !s.bytes().all(|b| b.is_ascii_hexdigit()) {
        return None;
    }
    let byte = |i: usize| u8::from_str_radix(&s[i..i + 2], 16).ok();
    match s.len() {
        3 => {
            let d = |i: usize| u8::from_str_radix(&s[i..i + 1], 16).ok().map(|v| v * 17);
            Some(Color32::from_rgb(d(0)?, d(1)?, d(2)?))
        }
        6 => Some(Color32::from_rgb(byte(0)?, byte(2)?, byte(4)?)),
        8 => Some(Color32::from_rgba_unmultiplied(
            byte(0)?,
            byte(2)?,
            byte(4)?,
            byte(6)?,
        )),
        _ => None,
    }
}

/// The swatch button: the color (over mid-gray, so a transparent one shows) in a
/// frame that reacts to the pointer.
fn swatch(ui: &mut Ui, color: Color32, open: bool) -> Response {
    let (rect, response) = ui.allocate_exact_size(ui.spacing().interact_size, Sense::click());
    if ui.is_rect_visible(rect) {
        let v = if open {
            ui.visuals().widgets.open
        } else {
            *ui.style().interact(&response)
        };
        let rect = rect.expand(v.expansion);
        ui.painter()
            .rect_filled(rect, v.corner_radius, Color32::from_gray(128));
        ui.painter().rect_filled(rect, v.corner_radius, color);
        ui.painter()
            .rect_stroke(rect, v.corner_radius, (2.0, v.bg_fill), StrokeKind::Inside);
    }
    response
}

/// A color swatch; clicking it opens the picker with a Hex field.
pub fn color_edit(ui: &mut Ui, color: &mut Color32, alpha: Alpha) -> Response {
    let popup_id = ui.auto_id_with("color_popup");
    let open = ui.memory(|m| m.is_popup_open(popup_id));
    let mut button = swatch(ui, *color, open);
    if ui.style().explanation_tooltips {
        button = button.on_hover_text("Click to edit color");
    }
    if button.clicked() {
        ui.memory_mut(|m| m.toggle_popup(popup_id));
    }
    if ui.memory(|m| m.is_popup_open(popup_id)) {
        let area = Area::new(popup_id)
            .kind(UiKind::Picker)
            .order(Order::Foreground)
            .fixed_pos(button.rect.max)
            .show(ui.ctx(), |ui| {
                ui.spacing_mut().slider_width = 275.0;
                Frame::popup(ui.style()).show(ui, |ui| {
                    if color_picker_color32(ui, color, alpha) {
                        button.mark_changed();
                    }
                    if hex_row(ui, popup_id, color, alpha) {
                        button.mark_changed();
                    }
                });
            })
            .response;
        if !button.clicked()
            && (ui.input(|i| i.key_pressed(Key::Escape)) || area.clicked_elsewhere())
        {
            ui.memory_mut(|m| m.close_popup());
        }
    }
    button
}

/// `[u8; 3]` flavour for the places that store plain RGB.
pub fn color_edit_rgb(ui: &mut Ui, rgb: &mut [u8; 3]) -> Response {
    let mut c = Color32::from_rgb(rgb[0], rgb[1], rgb[2]);
    let r = color_edit(ui, &mut c, Alpha::Opaque);
    *rgb = [c.r(), c.g(), c.b()];
    r
}

/// `Hex  [#RRGGBB]`. While the field is being typed in it keeps what you typed and
/// applies it as soon as it is a valid color; otherwise it shows the current one.
fn hex_row(ui: &mut Ui, popup_id: Id, color: &mut Color32, alpha: Alpha) -> bool {
    let id = popup_id.with("hex");
    let mut text: String = ui
        .data(|d| d.get_temp::<String>(id))
        .unwrap_or_else(|| to_hex(*color, alpha));
    if !ui.memory(|m| m.has_focus(id)) {
        text = to_hex(*color, alpha);
    }
    let mut changed = false;
    ui.horizontal(|ui| {
        ui.label("Hex");
        let r = ui.add(
            TextEdit::singleline(&mut text)
                .id(id)
                .desired_width(90.0)
                .char_limit(9)
                .font(egui::TextStyle::Monospace),
        );
        if r.changed()
            && let Some(mut c) = parse_hex(&text)
        {
            if matches!(alpha, Alpha::Opaque) {
                c = Color32::from_rgb(c.r(), c.g(), c.b());
            }
            if c != *color {
                *color = c;
                changed = true;
            }
        }
        if r.gained_focus() {
            select_all(ui.ctx(), id);
        }
        if parse_hex(&text).is_none() && !text.is_empty() {
            ui.colored_label(ui.visuals().warn_fg_color, "RRGGBB");
        }
    });
    ui.data_mut(|d| d.insert_temp(id, text));
    changed
}

/// Select the whole text of the text field `id`.
pub fn select_all(ctx: &egui::Context, id: Id) {
    use egui::text::{CCursor, CCursorRange};
    if let Some(mut state) = TextEdit::load_state(ctx, id) {
        state.cursor.set_char_range(Some(CCursorRange::two(
            CCursor::new(0),
            CCursor::new(usize::MAX),
        )));
        state.store(ctx, id);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hex_round_trips_and_accepts_the_usual_spellings() {
        let c = Color32::from_rgb(0x1A, 0x2B, 0x3C);
        assert_eq!(to_hex(c, Alpha::Opaque), "#1A2B3C");
        assert_eq!(parse_hex("#1a2b3c"), Some(c));
        assert_eq!(parse_hex("1A2B3C"), Some(c));
        assert_eq!(parse_hex("  #1A2B3C "), Some(c));
        assert_eq!(parse_hex("#fa0"), Some(Color32::from_rgb(0xFF, 0xAA, 0x00)));
        let a = Color32::from_rgba_unmultiplied(200, 100, 50, 0x80);
        let hex = to_hex(a, Alpha::OnlyBlend);
        assert_eq!(hex.len(), 9, "{hex}");
        assert!(hex.ends_with("80"), "{hex}");
        assert_eq!(parse_hex(&hex), Some(a));
        // An opaque color never grows an alpha pair.
        assert_eq!(to_hex(c, Alpha::OnlyBlend), "#1A2B3C");
    }

    #[test]
    fn bad_hex_is_none() {
        for s in ["", "#", "12345", "#GG0000", "#1234567", "é12345"] {
            assert_eq!(parse_hex(s), None, "{s:?}");
        }
    }
}
