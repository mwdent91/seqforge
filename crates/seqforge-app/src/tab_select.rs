//! Tabbing into a text field selects everything in it, so typing overwrites the
//! old value (the convention of every form). egui leaves the caret wherever it
//! was; this nudges it, for every text field in the app at once.

use egui::{Context, Id, Key};

/// What [`select_on_tab`] remembers between frames.
#[derive(Debug, Default)]
pub struct TabSelect {
    /// After a Tab press: the widget focused then, and the frames left to see
    /// focus move off it (egui applies the move at the end of the Tab frame).
    armed: Option<(Option<Id>, u8)>,
    /// A field Tab just focused. A drag-value only turns into a text field once it
    /// has focus, so it gets selected again a frame later, when its text exists.
    pending: Option<Id>,
}

/// Call once per frame, before the panels are drawn. When Tab (or Shift+Tab) has
/// moved keyboard focus onto a text field, select all of its text.
pub fn select_on_tab(ctx: &Context, st: &mut TabSelect) {
    let focused = ctx.memory(|m| m.focused());
    if let Some(id) = st.pending.take()
        && focused == Some(id)
    {
        crate::color_input::select_all(ctx, id);
    }
    if let Some((from, left)) = st.armed.take() {
        match focused {
            Some(id) if Some(id) != from => {
                crate::color_input::select_all(ctx, id);
                st.pending = Some(id);
                ctx.request_repaint();
            }
            _ if left > 1 => st.armed = Some((from, left - 1)),
            _ => {}
        }
    }
    if ctx.input(|i| i.key_pressed(Key::Tab)) {
        st.armed = Some((focused, 3));
        ctx.request_repaint();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, Modifiers, RawInput, TextEdit};

    /// Two text fields; Tab from the first moves focus to the second, which should
    /// then have all of its text selected.
    #[test]
    fn tabbing_into_a_text_field_selects_all_of_it() {
        let ctx = Context::default();
        let mut st = TabSelect::default();
        let (mut first, mut second) = (String::from("one"), String::from("second field"));
        let (a, b) = (Id::new("field_a"), Id::new("field_b"));
        let mut t = 0.0;
        let mut frame = |events: Vec<Event>, focus_a: bool| {
            t += 0.1;
            let _ = ctx.run(
                RawInput {
                    events,
                    time: Some(t),
                    ..Default::default()
                },
                |ctx| {
                    select_on_tab(ctx, &mut st);
                    egui::CentralPanel::default().show(ctx, |ui| {
                        ui.add(TextEdit::singleline(&mut first).id(a));
                        ui.add(TextEdit::singleline(&mut second).id(b));
                        if focus_a {
                            ui.memory_mut(|m| m.request_focus(a));
                        }
                    });
                },
            );
        };
        for _ in 0..2 {
            frame(vec![], true);
        }
        let tab = Event::Key {
            key: Key::Tab,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: Modifiers::NONE,
        };
        frame(vec![tab], false);
        for _ in 0..4 {
            frame(vec![], false);
        }
        assert_eq!(ctx.memory(|m| m.focused()), Some(b), "Tab moved focus to B");
        let range = TextEdit::load_state(&ctx, b)
            .and_then(|s| s.cursor.char_range())
            .expect("B has a cursor");
        let (lo, hi) = (
            range.primary.index.min(range.secondary.index),
            range.primary.index.max(range.secondary.index),
        );
        assert_eq!(
            (lo, hi),
            (0, "second field".chars().count()),
            "all of B is selected"
        );
    }
}
