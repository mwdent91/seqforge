//! The per-feature color control shared by the New/Edit Feature modal and the
//! Inspector's inline feature editor.

use egui::{Color32, Ui};

/// `[swatch button]  (kind default | Use kind default)`.
///
/// `color` is the feature's own color (`None` = follow its kind). While it is
/// `None` the button shows `default` (the kind's current color) so the user
/// starts from what they see; picking anything stores an explicit color, and
/// "Use kind default" drops it again.
pub(crate) fn picker(ui: &mut Ui, color: &mut Option<[u8; 3]>, default: Color32) {
    ui.horizontal(|ui| {
        let mut rgb = color.unwrap_or([default.r(), default.g(), default.b()]);
        if crate::color_input::color_edit_rgb(ui, &mut rgb).changed() {
            *color = Some(rgb);
        }
        if color.is_some() {
            if ui
                .small_button("Use kind default")
                .on_hover_text("Drop this feature's own color and follow its kind")
                .clicked()
            {
                *color = None;
            }
        } else {
            ui.weak("kind default");
        }
    });
}
