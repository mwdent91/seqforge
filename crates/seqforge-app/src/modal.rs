//! Dialogs that block the rest of the app.
//!
//! An `egui::Window` is a floating panel, not a dialog: the pane behind it keeps
//! taking clicks and typing. [`window`] is a drop-in for `egui::Window::new` that
//! makes it a real dialog, in three parts:
//!
//! - a full-screen, slightly dimming **blocker** (middle layer) is laid down
//!   under the window (foreground layer), so clicks, drags and scrolls on the menu bar, the sequence view and
//!   the panes behind it land on the blocker and go nowhere;
//! - the window is marked as egui's **modal layer**, which keeps keyboard focus
//!   (text fields) from living anywhere beneath it;
//! - the dialog **takes the keyboard when it opens**: on its second frame, if nothing in it has
//!   focus (a dialog that asks for focus on a field of its own keeps that), the first control
//!   gets it, so Tab, Space and Enter work at once (see [`inject_first_focus`]);
//! - [`active`] reports it, for the places that read keys directly — the global
//!   shortcuts and the focused pane — which egui knows nothing about.
//!
//! Call it every frame the dialog is shown, exactly as `Window::new`. When the
//! dialog stops being shown, the app is live again on the next frame. Stacked
//! dialogs work: the topmost one is the modal.

use egui::{Color32, Context, Id, LayerId, Order, Pos2, Sense};

/// Lay the blocker down once per frame, before the first dialog window of that
/// frame — so it sits just under it and under any dialog opened later.
fn blocker(ctx: &Context) {
    let pass = ctx.cumulative_pass_nr();
    let key = Id::new("modal_blocker_pass");
    if ctx.data(|d| d.get_temp::<u64>(key)) == Some(pass) {
        return;
    }
    ctx.data_mut(|d| d.insert_temp(key, pass));
    let screen = ctx.screen_rect();
    egui::Area::new(Id::new("modal_blocker"))
        .order(Order::Middle)
        .fixed_pos(Pos2::ZERO)
        // The area itself only hovers, so clicking it never raises it over the
        // dialog; the full-screen widget inside is what swallows the pointer.
        .sense(Sense::hover())
        .interactable(true)
        .show(ctx, |ui| {
            ui.painter()
                .rect_filled(screen, 0.0, Color32::from_black_alpha(70));
            // Swallows the pointer, but is never a place for the keyboard focus to land.
            ui.allocate_response(screen.size(), Sense::CLICK | Sense::DRAG);
        });
}

/// A window that blocks everything behind it. Use in place of `egui::Window::new`.
pub fn window(ctx: &Context, title: impl Into<String>) -> egui::Window<'static> {
    let title = title.into();
    blocker(ctx);
    // `Window::new` derives its id from the title text; the dialog is shown in the
    // foreground layer (below), and this is that layer.
    let layer = LayerId::new(Order::Foreground, Id::new(title.as_str()));
    ctx.memory_mut(|m| m.set_modal_layer(layer));

    // The blocker lives in the middle layer and the dialog in the foreground one.
    // egui remembers layer order between runs and, within one layer, only orders
    // what is brand new by that memory — so two layers of the *same* kind could
    // come back dialog-under-blocker (dimmed, and every click swallowed). Layers
    // of different kinds are always ordered by kind, so this can never happen.
    let win = egui::Window::new(title.clone()).order(Order::Foreground);
    take_focus_when_opened(ctx, &title);
    // A dialog that was not on screen a moment ago opens centered on the screen,
    // wherever egui remembers an earlier one (it keeps window positions between
    // runs). The window's size is only known from its second frame, so it is
    // re-centered for its first few frames; after that, dragging moves it as usual.
    if settling(ctx, &title) {
        // `current_pos` is the window's top-left corner, so the corner is the
        // screen center less half the size the window had last frame.
        let size = ctx
            .memory(|m| m.area_rect(Id::new(title.as_str())))
            .map_or(egui::Vec2::ZERO, |r| r.size());
        win.current_pos(ctx.screen_rect().center() - size / 2.0)
    } else {
        win
    }
}

/// Mark a dialog that has just opened as wanting the keyboard. The app's `raw_input_hook`
/// ([`inject_first_focus`]) acts on it at the start of the next frame, once the dialog's widgets
/// exist, by pressing Tab for the user if nothing has focus (a dialog that asked for focus on a
/// field of its own keeps that).
fn take_focus_when_opened(ctx: &Context, title: &str) {
    let seen = Id::new(("modal_focus_seen", title));
    let now = ctx.cumulative_pass_nr();
    let last = ctx.data(|d| d.get_temp::<u64>(seen));
    ctx.data_mut(|d| d.insert_temp(seen, now));
    if last.is_none_or(|p| now.saturating_sub(p) > 1) {
        ctx.data_mut(|d| {
            d.insert_temp(Id::new("modal_focus_pending"), true);
            d.insert_temp(Id::new("modal_focus_window"), Id::new(title));
        });
        ctx.request_repaint();
    }
}

/// Call from the app's `raw_input_hook`: if a dialog opened in the last frame and nothing has
/// focus, press Tab for the user twice, a frame apart. The first Tab lands on the window's own
/// drag handle (every dialog has one, and it comes first); the second on the first control of the
/// dialog's contents.
pub fn inject_first_focus(ctx: &Context, raw: &mut egui::RawInput) {
    let pending = Id::new("modal_focus_pending");
    let presses = Id::new("modal_focus_presses");
    if ctx.data(|d| d.get_temp::<bool>(pending)) != Some(true) {
        return;
    }
    let n: u8 = ctx.data(|d| d.get_temp::<u8>(presses)).unwrap_or(0);
    // Something already has focus before we pressed anything: the dialog asked for it itself.
    if n == 0 && ctx.memory(|m| m.focused()).is_some() || n >= 2 {
        ctx.data_mut(|d| {
            d.insert_temp(pending, false);
            d.insert_temp(presses, 0u8);
        });
        return;
    }
    ctx.data_mut(|d| d.insert_temp(presses, n + 1));
    for pressed in [true, false] {
        raw.events.push(egui::Event::Key {
            key: egui::Key::Tab,
            physical_key: Some(egui::Key::Tab),
            pressed,
            repeat: false,
            modifiers: egui::Modifiers::NONE,
        });
    }
    ctx.request_repaint();
}

/// A dialog of a **fixed size**. It never resizes itself to its contents (a dialog
/// that grows as it fills ends up covering the screen): content that does not fit
/// scrolls. `size` is what the content needs, kept at least a margin inside the
/// screen. Draggable; opens centered like [`window`].
pub fn fixed(ctx: &Context, title: impl Into<String>, size: egui::Vec2) -> egui::Window<'static> {
    let screen = ctx.screen_rect().size();
    let size = egui::vec2(
        size.x.min(screen.x - 60.0).max(240.0),
        size.y.min(screen.y - 100.0).max(160.0),
    );
    window(ctx, title)
        .collapsible(false)
        .fixed_size(size)
        .constrain(true)
}

/// The body of a fixed-size dialog that has no scrolling region of its own: whatever
/// does not fit scrolls instead of stretching the window.
pub fn scroll<R>(ui: &mut egui::Ui, add: impl FnOnce(&mut egui::Ui) -> R) -> R {
    egui::ScrollArea::vertical()
        .auto_shrink([false, false])
        .show(ui, add)
        .inner
}

/// How many frames after it opens a dialog is held at the center while its size settles.
const SETTLE_PASSES: u64 = 3;

/// Whether the dialog called `title` opened a moment ago (and so belongs at the center of the
/// screen). Remembers the pass it opened in and the pass it was last drawn in. It counts
/// **passes**, not seconds: an idle app draws no frames, so a gap in time between two frames
/// means nothing (a dialog being dragged after a pause used to count as freshly opened, and
/// jumped back to the center). A dialog that was not drawn in the previous pass is a new opening.
fn settling(ctx: &Context, title: &str) -> bool {
    let shown_key = Id::new(("modal_last_shown", title));
    let open_key = Id::new(("modal_opened_at", title));
    let now = ctx.cumulative_pass_nr();
    let last = ctx.data(|d| d.get_temp::<u64>(shown_key));
    ctx.data_mut(|d| d.insert_temp(shown_key, now));
    if last.is_none_or(|p| now.saturating_sub(p) > 1) {
        ctx.data_mut(|d| d.insert_temp(open_key, now));
    }
    let opened = ctx.data(|d| d.get_temp::<u64>(open_key)).unwrap_or(now);
    now - opened < SETTLE_PASSES
}

/// A small "are you sure?" dialog. Shows `message` with a red `confirm` button and a
/// Cancel; returns `Some(true)` when confirmed, `Some(false)` when cancelled (or
/// Escape), and `None` while it is still open. Call every frame while pending.
pub fn confirm(ctx: &Context, title: &str, message: &str, confirm: &str) -> Option<bool> {
    let mut answer = None;
    window(ctx, title)
        .collapsible(false)
        .resizable(false)
        .show(ctx, |ui| {
            ui.set_max_width(360.0);
            ui.label(message);
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                let danger = ui.visuals().error_fg_color;
                if ui
                    .add(egui::Button::new(
                        egui::RichText::new(confirm).color(danger),
                    ))
                    .on_hover_text("Delete it. This cannot be undone.")
                    .clicked()
                {
                    answer = Some(true);
                }
                if ui.button("Cancel").on_hover_text("Keep it").clicked() {
                    answer = Some(false);
                }
            });
        });
    if answer.is_none() && ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
        answer = Some(false);
    }
    answer
}

/// A table cell's text: vertically centered in its row, and not selectable, so the
/// pointer stays an arrow and a click anywhere on the row (text included) selects the
/// row instead of being taken by the label.
pub fn cell_label(ui: &mut egui::Ui, text: impl Into<egui::WidgetText>) {
    ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
        ui.add(egui::Label::new(text).selectable(false));
    });
}

/// Whether a modal dialog was shown last frame, so the rest of the app should not
/// react to the keyboard.
pub fn active(ctx: &Context) -> bool {
    ctx.memory(|m| m.top_modal_layer().is_some())
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Event, PointerButton, Pos2, RawInput, Rect, Vec2};

    /// Run one frame with `events`; returns whether the background button was
    /// clicked, and whether the dialog's own button was.
    fn frame(ctx: &Context, with_dialog: bool, events: Vec<Event>) -> (bool, bool) {
        let mut clicked = false;
        let mut dialog_clicked = false;
        let mut input = RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(800.0, 600.0))),
            events,
            ..Default::default()
        };
        input.time = Some(ctx.input(|i| i.time) + 0.1);
        let _ = ctx.run(input, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| {
                // A button at a known place, far from the dialog.
                let r = ui.put(
                    Rect::from_min_size(Pos2::new(20.0, 20.0), Vec2::new(120.0, 30.0)),
                    egui::Button::new("background"),
                );
                clicked |= r.clicked();
            });
            if with_dialog {
                window(ctx, "A dialog").show(ctx, |ui| {
                    let r = ui.button("in the dialog");
                    ctx.data_mut(|d| d.insert_temp(Id::new("dialog_button"), r.rect.center()));
                    dialog_clicked |= r.clicked();
                });
            }
        });
        (clicked, dialog_clicked)
    }

    /// Click at `pos` over three frames; `(background clicked, dialog clicked)`.
    fn click_both(ctx: &Context, with_dialog: bool, pos: Pos2) -> (bool, bool) {
        let move_ = Event::PointerMoved(pos);
        let press = Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed: true,
            modifiers: Default::default(),
        };
        let release = Event::PointerButton {
            pos,
            button: PointerButton::Primary,
            pressed: false,
            modifiers: Default::default(),
        };
        let mut out = (false, false);
        for ev in [move_, press, release] {
            let (bg, dlg) = frame(ctx, with_dialog, vec![ev]);
            out = (out.0 | bg, out.1 | dlg);
        }
        out
    }

    fn click_at(ctx: &Context, with_dialog: bool, pos: Pos2) -> bool {
        click_both(ctx, with_dialog, pos).0
    }

    /// The dialog itself must stay clickable — even after the background was
    /// clicked (a click on the blocker must not raise it over the dialog).
    #[test]
    fn the_dialog_stays_usable_after_clicking_outside_it() {
        let ctx = Context::default();
        // Past the moment the dialog is held at the center while it sizes itself.
        for _ in 0..8 {
            frame(&ctx, true, vec![]);
        }
        let dialog_pos: Pos2 = ctx
            .data(|d| d.get_temp(Id::new("dialog_button")))
            .expect("the dialog was laid out");
        assert!(
            click_both(&ctx, true, dialog_pos).1,
            "the dialog's button works"
        );
        for _ in 0..3 {
            assert!(!click_at(&ctx, true, Pos2::new(60.0, 35.0)), "blocked");
        }
        assert!(
            click_both(&ctx, true, dialog_pos).1,
            "still clickable after clicks on the blocker"
        );
    }

    #[test]
    fn a_dialog_blocks_clicks_on_the_pane_behind_it() {
        let target = Pos2::new(60.0, 35.0);

        // Control: with no dialog the button takes the click.
        let ctx = Context::default();
        for _ in 0..2 {
            frame(&ctx, false, vec![]);
        }
        assert!(
            click_at(&ctx, false, target),
            "the harness must be able to click"
        );

        // With a dialog up, the same click does nothing.
        let ctx = Context::default();
        // Past the moment the dialog is held at the center while it sizes itself.
        for _ in 0..8 {
            frame(&ctx, true, vec![]);
        }
        assert!(active(&ctx), "the dialog is the modal layer");
        assert!(
            !click_at(&ctx, true, target),
            "a click on the background must not reach it while a dialog is open"
        );

        // Close the dialog and the app is live again.
        for _ in 0..3 {
            frame(&ctx, false, vec![]);
        }
        assert!(!active(&ctx));
        assert!(click_at(&ctx, false, target));
    }

    /// egui remembers layer order between runs. If a dialog was left *below* the
    /// blocker (as a restored session can do), it must still end up on top, or it
    /// is dimmed and cannot be clicked.
    #[test]
    fn a_stale_order_with_the_dialog_under_its_blocker_is_repaired() {
        let ctx = Context::default();
        // Lay the two out in the wrong order: dialog first, blocker above it.
        for _ in 0..3 {
            let _ = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(800.0, 600.0))),
                    ..Default::default()
                },
                |ctx| {
                    egui::Window::new("A dialog")
                        .fixed_pos(Pos2::new(400.0, 300.0))
                        .show(ctx, |ui| {
                            let _ = ui.button("in the dialog");
                        });
                    egui::Area::new(Id::new("modal_blocker"))
                        .order(Order::Middle)
                        .fixed_pos(Pos2::ZERO)
                        .show(ctx, |ui| {
                            ui.allocate_response(Vec2::new(800.0, 600.0), Sense::click_and_drag());
                        });
                },
            );
        }
        let before: Vec<egui::LayerId> = ctx.memory(|m| m.layer_ids().collect());
        let at = |id: &str| {
            before
                .iter()
                .position(|l| l.id == Id::new(id))
                .expect("laid out")
        };
        assert!(
            at("A dialog") < at("modal_blocker"),
            "the setup is the bad order"
        );

        // Now the real thing, in the same context.
        // Past the moment the dialog is held at the center while it sizes itself.
        for _ in 0..8 {
            frame(&ctx, true, vec![]);
        }
        let after: Vec<egui::LayerId> = ctx.memory(|m| m.layer_ids().collect());
        // The live dialog is the foreground layer (the seeded one was a stale
        // middle-layer window of the same name).
        let live = after
            .iter()
            .position(|l| l.id == Id::new("A dialog") && l.order == Order::Foreground)
            .expect("the dialog is laid out");
        let blocker = after
            .iter()
            .position(|l| l.id == Id::new("modal_blocker") && l.order == Order::Middle)
            .unwrap();
        assert!(
            live > blocker,
            "the dialog must sit above its blocker: {after:?}"
        );
        let btn: Pos2 = ctx
            .data(|d| d.get_temp(Id::new("dialog_button")))
            .expect("dialog laid out");
        assert!(click_both(&ctx, true, btn).1, "the dialog is clickable");
        assert!(
            !click_at(&ctx, true, Pos2::new(60.0, 35.0)),
            "the background is not"
        );
    }

    #[test]
    fn the_modal_follows_the_topmost_dialog_and_ends_with_the_last() {
        let ctx = Context::default();
        let run = |two: bool, one: bool| {
            let _ = ctx.run(
                RawInput {
                    screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(800.0, 600.0))),
                    ..Default::default()
                },
                |ctx| {
                    if one {
                        window(ctx, "first").show(ctx, |ui| {
                            ui.label("1");
                        });
                    }
                    if two {
                        window(ctx, "second").show(ctx, |ui| {
                            ui.label("2");
                        });
                    }
                },
            );
        };
        for _ in 0..2 {
            run(true, true);
        }
        assert!(active(&ctx));
        run(false, true);
        run(false, true);
        assert!(active(&ctx), "still modal with one dialog left");
        run(false, false);
        run(false, false);
        assert!(!active(&ctx), "nothing blocks once every dialog is gone");
    }

    /// Run one frame at `time` seconds showing (or not) a dialog that sets its own
    /// default position, returning where its window ended up.
    fn dialog_rect(ctx: &Context, time: f64, show: bool) -> Option<Rect> {
        let mut raw = RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(1000.0, 700.0))),
            ..Default::default()
        };
        raw.time = Some(time);
        let mut rect = None;
        let _ = ctx.run(raw, |ctx| {
            if show {
                let r = window(ctx, "Centered dialog")
                    // What a dialog used to do: ask for a corner.
                    .default_pos(Pos2::new(10.0, 10.0))
                    .show(ctx, |ui| {
                        ui.label("hello");
                        ui.allocate_space(egui::vec2(300.0, 200.0));
                    });
                rect = r.map(|r| r.response.rect);
            }
        });
        rect
    }

    /// A dialog opens in the middle of the screen, however long egui remembers an
    /// earlier position, and moves freely once it is up.
    #[test]
    fn a_dialog_opens_centred_and_a_reopened_one_centres_again() {
        let ctx = Context::default();
        let mut t = 0.0;
        let mut last = None;
        for _ in 0..6 {
            t += 0.05;
            last = dialog_rect(&ctx, t, true).or(last);
        }
        let r = last.expect("shown");
        let c = r.center();
        assert!(
            (c.x - 500.0).abs() < 8.0 && (c.y - 350.0).abs() < 8.0,
            "centered, not {c:?}"
        );

        // Closed (a frame without it), then opened again: centered again.
        t += 5.0;
        dialog_rect(&ctx, t, false);
        let mut again = None;
        for _ in 0..6 {
            t += 0.05;
            again = dialog_rect(&ctx, t, true).or(again);
        }
        let c = again.expect("shown").center();
        assert!(
            (c.x - 500.0).abs() < 8.0 && (c.y - 350.0).abs() < 8.0,
            "centered again, not {c:?}"
        );
    }

    /// A fixed-size dialog keeps its size however much its content grows, and
    /// never exceeds the screen however large it asks to be.
    #[test]
    fn a_fixed_dialog_does_not_grow_with_its_content() {
        let ctx = Context::default();
        let mut sizes = Vec::new();
        let mut t = 0.0;
        for rows in [2usize, 2, 40, 400, 400, 4000] {
            t += 0.1;
            let raw = RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(900.0, 600.0))),
                time: Some(t),
                ..Default::default()
            };
            let mut rect = None;
            let _ = ctx.run(raw, |ctx| {
                let r = fixed(ctx, "Fixed", egui::vec2(500.0, 300.0)).show(ctx, |ui| {
                    scroll(ui, |ui| {
                        for i in 0..rows {
                            ui.label(format!("row {i} of the content"));
                        }
                    });
                });
                rect = r.map(|r| r.response.rect);
            });
            if let Some(r) = rect {
                sizes.push(r.size());
            }
        }
        assert!(sizes.len() >= 4, "drawn after its first (hidden) frame");
        for s in &sizes {
            assert!(
                (s.x - sizes[0].x).abs() < 1.0 && (s.y - sizes[0].y).abs() < 1.0,
                "the size changed: {sizes:?}"
            );
        }
        assert!(
            sizes[0].x <= 500.0 + 40.0 && sizes[0].y <= 300.0 + 60.0,
            "{sizes:?}"
        );

        // Asking for more than the screen has is clamped to the screen.
        let ctx = Context::default();
        let mut huge = None;
        for k in 0..3 {
            let raw = RawInput {
                screen_rect: Some(Rect::from_min_size(Pos2::ZERO, Vec2::new(800.0, 500.0))),
                time: Some(0.1 * (k + 1) as f64),
                ..Default::default()
            };
            let _ = ctx.run(raw, |ctx| {
                let r = fixed(ctx, "Huge", egui::vec2(5000.0, 5000.0)).show(ctx, |ui| {
                    ui.label("x");
                });
                huge = r.map(|r| r.response.rect.size()).or(huge);
            });
        }
        let huge = huge.expect("drawn");
        assert!(
            huge.x < 800.0 && huge.y < 500.0,
            "clamped to the screen: {huge:?}"
        );
    }

    #[test]
    fn a_dialog_is_held_at_the_centre_only_just_after_it_opens() {
        let ctx = Context::default();
        let at = |t: f64, shown: bool| {
            let raw = RawInput {
                time: Some(t),
                ..Default::default()
            };
            let mut held = false;
            let _ = ctx.run(raw, |ctx| {
                if shown {
                    held = settling(ctx, "x");
                }
            });
            held
        };
        assert!(at(1.0, true), "the first frame");
        assert!(at(1.1, true), "while its size settles");
        assert!(at(1.2, true));
        assert!(!at(1.3, true), "then it is free to be dragged");
        // A long pause between frames (an idle app) does not make it a new opening.
        assert!(!at(30.0, true), "after an idle pause it is still the same dialog");
        assert!(!at(30.1, true));
        // Gone for a frame, then back: a new opening.
        assert!(!at(31.0, false));
        assert!(at(31.1, true), "a reopened dialog is held at the center again");
        assert!(at(31.2, true));
        assert!(at(31.3, true));
        assert!(!at(31.4, true));
    }
    /// Run a frame the way the app does: the hook first, then the dialog.
    fn hooked_frame(ctx: &Context, t: f64, ids: &mut Vec<Id>, ask_for_second: bool) {
        let mut raw = RawInput { time: Some(t), ..Default::default() };
        inject_first_focus(ctx, &mut raw);
        let _ = ctx.run(raw, |ctx| {
            fixed(ctx, "Focus dialog", Vec2::new(300.0, 200.0)).show(ctx, |ui| {
                let a = ui.button("first");
                let b = ui.button("second");
                if ask_for_second && ctx.cumulative_pass_nr() <= 1 {
                    b.request_focus();
                }
                *ids = vec![a.id, b.id];
            });
        });
    }

    /// A dialog that opens with nothing focused has its first control focused a frame later.
    #[test]
    fn a_dialog_takes_focus_for_its_first_control_when_it_opens() {
        let ctx = Context::default();
        let mut ids = Vec::new();
        for k in 0..6 {
            hooked_frame(&ctx, f64::from(k) * 0.1, &mut ids, false);
        }
        assert_eq!(ctx.memory(|m| m.focused()), Some(ids[0]), "the first control of the contents, not the window's own drag handle");
    }

    /// A dialog that asked for focus on a field of its own keeps it.
    #[test]
    fn a_dialog_that_focused_a_field_itself_is_left_alone() {
        let ctx = Context::default();
        let mut ids = Vec::new();
        for k in 0..5 {
            hooked_frame(&ctx, f64::from(k) * 0.1, &mut ids, true);
        }
        assert_eq!(ctx.memory(|m| m.focused()), Some(ids[1]));
    }
}
