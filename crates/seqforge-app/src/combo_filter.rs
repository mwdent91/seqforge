//! A filter box for long drop-down lists. A drop-down with more than [`THRESHOLD`] options shows a
//! text box at the top of its list; typing narrows the options to those containing the text
//! (case-insensitive). Short lists are untouched.
//!
//! Use it inside a `ComboBox::show_ui` closure:
//!
//! ```ignore
//! .show_ui(ui, |ui| {
//!     let filter = combo_filter::filter_box(ui, options.len());
//!     for o in options.iter().filter(|o| combo_filter::matches(&filter, o)) { ... }
//! });
//! ```
//!
//! The box starts empty, with the keyboard in it, each time the list is opened.

use egui::{TextEdit, Ui};

/// Lists longer than this get a filter box.
pub const THRESHOLD: usize = 20;

/// Draw the filter box when the list has more than [`THRESHOLD`] options (`count`), and return the
/// text to filter by, lower-cased (empty: show everything).
pub fn filter_box(ui: &mut Ui, count: usize) -> String {
    if count <= THRESHOLD {
        return String::new();
    }
    let id = ui.id().with("combo_filter");
    let now = ui.ctx().cumulative_pass_nr();
    let (mut text, last): (String, u64) = ui.data_mut(|d| d.get_temp(id)).unwrap_or_default();
    // The list repaints every pass while open; a gap means it was closed and has just been reopened.
    let fresh = now > last + 2;
    if fresh {
        text.clear();
    }
    let resp = ui.add(
        TextEdit::singleline(&mut text)
            .hint_text(format!("Filter {count} options\u{2026}"))
            .desired_width(f32::INFINITY),
    );
    if fresh {
        resp.request_focus();
    }
    ui.data_mut(|d| d.insert_temp(id, (text.clone(), now)));
    ui.separator();
    text.trim().to_lowercase()
}

/// Whether `label` passes the filter text from [`filter_box`].
pub fn matches(filter: &str, label: &str) -> bool {
    filter.is_empty() || label.to_lowercase().contains(filter)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_empty_filter_keeps_everything_and_text_matches_anywhere_ignoring_case() {
        assert!(matches("", "EcoRI"));
        assert!(matches("eco", "EcoRI"));
        assert!(matches("ri", "EcoRI"));
        assert!(!matches("xyz", "EcoRI"));
    }
}
