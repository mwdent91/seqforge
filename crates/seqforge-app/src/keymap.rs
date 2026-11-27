//! Declarative keymap.
//!
//! See [`docs/focus-refactor.md`](../../../docs/focus-refactor.md) §2.4.
//!
//! Stage 4 of the focus refactor: every app-level keyboard shortcut is a row of the
//! [`COMMANDS`] table below. [`dispatch`] is called once per frame from
//! `app.rs::update()`; nothing else in the app may call
//! `ctx.input_mut().consume_key(...)` for app-level shortcuts.
//!
//! The table says what each command **does** and where it works; the chord a command has is
//! not here. Each command comes with a default chord and the user can change or remove it
//! (`seqforge_session::keybindings`, Settings → Keyboard, the `keybinding-*` verbs); the
//! result is [`crate::config::KeyBindings`], which both [`dispatch`] and the menus
//! ([`bound_item`]) read, so what a menu shows is always what the keyboard does.
//!
//! ## Adding a new hotkey
//!
//! 1. Add an [`AppCommand`](crate::command::AppCommand) variant if no
//!    existing one fits.
//! 2. Make sure [`is_enabled`](crate::command::is_enabled) returns the
//!    right thing for it.
//! 3. Add the command to `seqforge_session::keybindings::COMMANDS` (id, label, default chord)
//!    and a [`Command`] row to [`COMMANDS`] below with the same id.
//! 4. Give its menu item [`bound_item`] with that id.
//!
//! ## Why commands carry context tags, not pane enums
//!
//! Using `&'static str` tags keeps the keymap table inspectable and
//! lets future overlays and plugins introduce new contexts without
//! changing this module's type signatures. See the `KeyContext`
//! constants on [`crate::focus::KeyContext`] for the canonical set.

use egui::{Key, KeyboardShortcut, ModifierNames, Modifiers};
use seqforge_core::DeleteIntent;

use crate::app::AppState;
use crate::command::{self, AppCommand};
use crate::focus::{FocusScope, FocusState, KeyContext};
use crate::overlay::Overlay;

/// Platform-correct display text for a chord: `⌘S` on macOS, `Ctrl+S` elsewhere.
/// [`Modifiers::COMMAND`] is Cmd on macOS and Ctrl on Windows/Linux, so the label
/// follows the same mapping the binding itself uses.
pub fn shortcut_text(mods: Modifiers, key: Key) -> String {
    let mac = cfg!(target_os = "macos");
    let names = if mac {
        ModifierNames::SYMBOLS
    } else {
        ModifierNames::NAMES
    };
    KeyboardShortcut::new(mods, key).format(&names, mac)
}

/// A menu entry with a **fixed** shortcut right-aligned in the platform's notation (Copy, Undo
/// and the other text shortcuts that cannot be rebound). Rebindable commands use
/// [`bound_item`].
pub fn menu_item(text: &str, mods: Modifiers, key: Key) -> egui::Button<'static> {
    egui::Button::new(text.to_string()).shortcut_text(shortcut_text(mods, key))
}

/// A menu entry whose shortcut is whatever the command is bound to **now** (Settings →
/// Keyboard, `keybindings.toml`): the right-aligned text follows the binding, and a command
/// with no binding shows none.
pub fn bound_item(keys: &crate::config::KeyBindings, id: &str, text: &str) -> egui::Button<'static> {
    let button = egui::Button::new(text.to_string());
    match keys.text(id) {
        Some(shortcut) => button.shortcut_text(shortcut),
        None => button,
    }
}

/// One command that can have a shortcut. It fires when its chord (see
/// [`crate::config::KeyBindings`]: the one it comes with, or the user's) is pressed while
/// **any** of the sets of context tags in `when_any` is entirely present on `focus.context`,
/// and [`command::is_enabled`] reports the command as enabled.
///
/// `consume_key` is called before the enablement check, so a chord whose
/// context matches always eats the keystroke even if the command is
/// disabled — this prevents disabled hotkeys from falling through to
/// the terminal and causing surprising side effects (the legacy
/// pre-Stage-4 behavior was the same).
#[derive(Debug)]
pub struct Command {
    /// The id used in `keybindings.toml`; the same list as
    /// `seqforge_session::keybindings::COMMANDS` (a test keeps them in step).
    pub id: &'static str,
    pub when_any: &'static [&'static [&'static str]],
    pub command: fn() -> AppCommand,
}

/// Where most commands work: anywhere in the workspace.
const WS: &[&[&str]] = &[&[KeyContext::WORKSPACE]];

/// Every command that can have a shortcut. Order is not significant: each one matches
/// independently. A chord is shared between commands only when their contexts are disjoint
/// (the same chord overloaded by pane).
pub const COMMANDS: &[Command] = &[
    // Cmd-letter chords are app-level operations. is_enabled gates availability (e.g. ⌘F is a
    // no-op when no doc is open). Ctrl+Shift+C and Ctrl+Alt+C, the other copies, are read by the
    // sequence view from the copy event it receives: the platform turns every Ctrl+C chord into
    // a copy event, never a key, so they are fixed.
    Command { id: "open_file", when_any: WS, command: || AppCommand::PromptOpenFile },
    Command { id: "new_document", when_any: WS, command: || AppCommand::OpenNewDocument },
    Command { id: "open_benchling", when_any: WS, command: || AppCommand::OpenBenchling },
    Command { id: "close_doc", when_any: WS, command: || AppCommand::CloseDoc },
    Command { id: "close_all", when_any: WS, command: || AppCommand::CloseTabs { keep: None } },
    // Save / Save-As / Quit are workspace-scoped so they fire regardless of which pane holds
    // focus (Phase 15). is_enabled grays Save when the buffer is clean.
    Command {
        id: "save",
        when_any: WS,
        command: || AppCommand::SaveActive,
    },
    Command { id: "save_as", when_any: WS, command: || AppCommand::OpenSaveAs { view: None } },
    Command { id: "quit", when_any: WS, command: || AppCommand::Quit },
    Command { id: "find", when_any: WS, command: || AppCommand::OpenFind },
    // Add a primer. Not while the terminal has focus: there Ctrl+R is the shell's reverse
    // history search.
    Command {
        id: "add_primer",
        when_any: &[&[KeyContext::PANE_VIEWER], &[KeyContext::PANE_INSPECTOR], &[KeyContext::PANE_BROWSER]],
        command: || AppCommand::OpenPrimerDialog(crate::inspector::PrimerMode::Add),
    },
    // Show / hide all ORFs on the active view.
    Command { id: "toggle_orfs", when_any: WS, command: || AppCommand::ToggleOrfs },
    Command { id: "goto", when_any: WS, command: || AppCommand::OpenGoTo },
    // Select what the selection leaves out.
    Command { id: "deselect", when_any: WS, command: || AppCommand::Deselect },
    Command { id: "invert_selection", when_any: WS, command: || AppCommand::InvertSelection },
    // New feature from the current selection. (Disabled, but still consumed, without a range
    // selection.)
    Command { id: "new_feature", when_any: WS, command: || AppCommand::NewFeatureFromSelection },
    Command { id: "enzymes", when_any: WS, command: || AppCommand::OpenEnzymes },
    // Tab cycling. is_enabled returns false when the active pane has fewer than two tabs, so
    // the chord becomes a no-op (but still consumed) in the single-tab case.
    Command { id: "next_tab", when_any: WS, command: || AppCommand::NextTab },
    Command { id: "prev_tab", when_any: WS, command: || AppCommand::PrevTab },
    // Focus the Nth viewer pane in pane_order. Out-of-range indices are a no-op (the chord is
    // still consumed so it doesn't leak into the terminal).
    Command { id: "focus_pane_1", when_any: WS, command: || AppCommand::FocusPaneByIndex(1) },
    Command { id: "focus_pane_2", when_any: WS, command: || AppCommand::FocusPaneByIndex(2) },
    Command { id: "focus_pane_3", when_any: WS, command: || AppCommand::FocusPaneByIndex(3) },
    Command { id: "focus_pane_4", when_any: WS, command: || AppCommand::FocusPaneByIndex(4) },
    Command { id: "focus_pane_5", when_any: WS, command: || AppCommand::FocusPaneByIndex(5) },
    Command { id: "focus_pane_6", when_any: WS, command: || AppCommand::FocusPaneByIndex(6) },
    Command { id: "focus_pane_7", when_any: WS, command: || AppCommand::FocusPaneByIndex(7) },
    Command { id: "focus_pane_8", when_any: WS, command: || AppCommand::FocusPaneByIndex(8) },
    Command { id: "focus_pane_9", when_any: WS, command: || AppCommand::FocusPaneByIndex(9) },
    // Escape dismisses the topmost overlay regardless of which widget (terminal, viewer, bar
    // text field) has egui focus. Gated on the generic `Overlay` tag, which
    // `OverlayStack::context_tags` emits whenever any overlay is on the stack — so Escape
    // passes through to the terminal as usual when no overlay is open.
    Command { id: "dismiss_overlay", when_any: &[&[Overlay::TAG_ACTIVE]], command: || AppCommand::DismissOverlay },
    // No chord out of the box; here so one can be given.
    Command { id: "reformat_antibody", when_any: WS, command: || AppCommand::OpenReformat },
    Command { id: "open_settings", when_any: WS, command: || AppCommand::OpenSettings },
    Command { id: "toggle_inspector", when_any: WS, command: || AppCommand::ToggleInspector },
    Command { id: "toggle_files", when_any: WS, command: || AppCommand::ToggleFiles },
    Command { id: "toggle_minimap", when_any: WS, command: || AppCommand::ToggleMinimap },
    Command { id: "toggle_terminal", when_any: WS, command: || AppCommand::ToggleTerminal },
    Command { id: "reload_config", when_any: WS, command: || AppCommand::ReloadConfig },
];

/// Run the keymap once. Returns every command whose chord fired this
/// frame. The frame lifecycle (`app.rs::update`) appends these to
/// `pending_commands` immediately after the socket drain.
pub fn dispatch(focus: &FocusState, state: &AppState, ctx: &egui::Context) -> Vec<AppCommand> {
    let mut out = Vec::new();
    // Settings, Keyboard is recording a chord: it must not also run what the chord is bound to.
    if state.settings_dialog.as_ref().is_some_and(|d| d.is_capturing_key()) {
        return out;
    }
    // egui ignores an extra Shift or Alt when matching a chord (Ctrl+Shift+O also matches
    // Ctrl+O), so the most specific chords go first: the first to match consumes the key.
    let mut bound: Vec<(&Command, Modifiers, Key)> = COMMANDS
        .iter()
        .filter_map(|c| state.config.keybindings.chord(c.id).map(|(m, k)| (c, m, k)))
        .collect();
    bound.sort_by_key(|(_, m, _)| std::cmp::Reverse(u8::from(m.shift) + u8::from(m.alt)));
    let dialog_up = crate::modal::active(ctx);
    ctx.input_mut(|i| {
        for (c, mods, key) in bound {
            // Context gate first — cheapest filter, and skipping it
            // means we do *not* call `consume_key`, so a chord that
            // doesn't apply to the current pane falls through to
            // whoever is listening (e.g. the terminal).
            // While a dialog is up its text boxes own the keyboard: consuming a key here
            // (Backspace, Delete, plain letters) would starve them. Only Escape runs.
            if dialog_up && c.id != "dismiss_overlay" {
                continue;
            }
            let ctx_ok = c.when_any.iter().any(|set| set.iter().all(|tag| focus.context.contains(tag)));
            if !ctx_ok {
                continue;
            }
            // A chord with no modifier must not fire mid-edit: overlays and an Inspector field
            // edit own the typing.
            let typing = focus.context.contains(Overlay::TAG_ACTIVE)
                || focus.context.contains(KeyContext::PANE_INSPECTOR_EDITING);
            if mods == Modifiers::NONE && typing && c.id != "dismiss_overlay" {
                continue;
            }
            // Consume *before* the enablement check so a context-matched
            // but state-disabled chord still eats the key. Preserves the
            // pre-refactor behavior and avoids leaking disabled shortcuts
            // through to background panes.
            if !i.consume_key(mods, key) {
                continue;
            }
            let cmd = (c.command)();
            if command::is_enabled(&cmd, state) {
                out.push(cmd);
            }
        }
    });
    if let Some(cmd) = inspector_delete(focus, state).filter(|_| !dialog_up) {
        // Consume only once the key is known to mean "delete this object".
        let pressed = ctx.input_mut(|i| {
            i.consume_key(Modifiers::NONE, Key::Delete)
                || i.consume_key(Modifiers::NONE, Key::Backspace)
        });
        if pressed {
            out.push(cmd);
        }
    }
    out
}

/// The command Delete / Backspace runs while the Inspector pane has focus: with a feature or
/// primer selected (by clicking its row, or on the map) it opens that object's two-step delete
/// confirm, exactly as Delete does with the map focused. `None` when the Inspector isn't
/// focused, an editor or overlay owns the typing, or the selection is a stretch of sequence
/// (Delete never edits bases from the pane).
///
/// Fixed rather than a rebindable [`COMMANDS`] row, like the map's own Delete handling in
/// `viewer::handle_keys`. Verbs: `remove-feature` / `remove-primer` (the confirm step is GUI-only).
fn inspector_delete(focus: &FocusState, state: &AppState) -> Option<AppCommand> {
    if focus.scope != FocusScope::Inspector
        || focus.context.contains(Overlay::TAG_ACTIVE)
        || focus.context.contains(KeyContext::PANE_INSPECTOR_EDITING)
    {
        return None;
    }
    match state.workspace.active_view()?.selection.delete_intent() {
        DeleteIntent::Feature(id) => Some(AppCommand::EditFeatureInInspector { id, arm_delete: true }),
        DeleteIntent::Primer(id) => Some(AppCommand::EditPrimerInInspector { id, arm_delete: true }),
        DeleteIntent::Sequence => None,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::overlay::{FeatureForm, Overlay};

    /// Feed a single Escape key-press through a fresh egui context and run the
    /// keymap once.
    fn dispatch_escape(state: &AppState, focus: &FocusState) -> Vec<AppCommand> {
        let ctx = egui::Context::default();
        let mut raw = egui::RawInput::default();
        raw.events.push(egui::Event::Key {
            key: Key::Escape,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: Modifiers::NONE,
        });
        let _ = ctx.run(raw, |_| {});
        // `run` moved the events into InputState; re-inject for the dispatch pass.
        let ctx2 = egui::Context::default();
        let mut raw2 = egui::RawInput::default();
        raw2.events.push(egui::Event::Key {
            key: Key::Escape,
            physical_key: None,
            pressed: true,
            repeat: false,
            modifiers: Modifiers::NONE,
        });
        ctx2.begin_pass(raw2);
        dispatch(focus, state, &ctx2)
    }

    #[test]
    fn escape_dismisses_open_feature_modal() {
        let mut state = AppState::default();
        state
            .overlays
            .push_unique(Overlay::FeatureForm(FeatureForm::create(0, 3)));
        let mut focus = FocusState::default();
        focus.rebuild_context(None, state.overlays.context_tags());
        assert!(
            focus.context.contains(Overlay::TAG_ACTIVE),
            "an open modal must contribute the Overlay tag"
        );

        let cmds = dispatch_escape(&state, &focus);
        assert!(
            cmds.iter().any(|c| matches!(c, AppCommand::DismissOverlay)),
            "Escape should emit DismissOverlay while a modal is open, got {cmds:?}"
        );
    }

    /// The two lists of commands (what each is called and comes bound to, and what each does)
    /// name the same ids.
    #[test]
    fn every_command_with_a_shortcut_is_in_both_tables() {
        for c in seqforge_session::keybindings::COMMANDS {
            assert!(COMMANDS.iter().any(|k| k.id == c.id), "{} has no keymap row", c.id);
        }
        for k in COMMANDS {
            assert!(
                seqforge_session::keybindings::COMMANDS.iter().any(|c| c.id == k.id),
                "{} is not in the shared table",
                k.id
            );
        }
    }

    /// Ctrl+Shift+O must run its own command, not Ctrl+O's (egui ignores an extra Shift).
    #[test]
    fn the_more_specific_chord_wins() {
        let ctx = egui::Context::default();
        let mods = Modifiers::COMMAND | Modifiers::SHIFT;
        let mut raw = egui::RawInput::default();
        raw.modifiers = mods;
        raw.events.push(egui::Event::Key { key: Key::O, physical_key: None, pressed: true, repeat: false, modifiers: mods });
        ctx.begin_pass(raw);
        let mut state = AppState::default();
        state.config = {
            let mut cfg = (*state.config).clone();
            let mut o = seqforge_session::keybindings::Overrides::new();
            o.insert("toggle_orfs".into(), None);
            o.insert("open_benchling".into(), Some("cmd+shift+o".into()));
            cfg.keybindings = crate::config::KeyBindings::from_overrides(&o);
            std::sync::Arc::new(cfg)
        };
        let mut focus = FocusState::default();
        focus.rebuild_context(None, state.overlays.context_tags());
        let cmds = dispatch(&focus, &state, &ctx);
        assert!(cmds.iter().any(|c| matches!(c, AppCommand::OpenBenchling)), "{cmds:?}");
        assert!(!cmds.iter().any(|c| matches!(c, AppCommand::PromptOpenFile)), "{cmds:?}");
    }

    /// Moving a shortcut moves what the keyboard fires, and the menu text follows.
    #[test]
    fn a_rebound_chord_fires_the_command_and_a_removed_one_does_not() {
        use crate::config::KeyBindings;
        let press = |state: &AppState, mods: Modifiers, key: Key| {
            let ctx = egui::Context::default();
            let mut raw = egui::RawInput::default();
            raw.modifiers = mods;
            raw.events.push(egui::Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: mods });
            ctx.begin_pass(raw);
            let mut focus = FocusState::default();
            focus.rebuild_context(None, state.overlays.context_tags());
            dispatch(&focus, state, &ctx)
        };
        let mut state = AppState::default();
        assert!(press(&state, Modifiers::COMMAND, Key::Q).iter().any(|c| matches!(c, AppCommand::Quit)));
        let mut o = seqforge_session::keybindings::Overrides::new();
        o.insert("quit".into(), Some("alt+q".into()));
        o.insert("open_file".into(), None);
        state.config = {
            let mut cfg = (*state.config).clone();
            cfg.keybindings = KeyBindings::from_overrides(&o);
            std::sync::Arc::new(cfg)
        };
        assert!(press(&state, Modifiers::COMMAND, Key::Q).is_empty(), "the old chord does nothing");
        assert!(press(&state, Modifiers::ALT, Key::Q).iter().any(|c| matches!(c, AppCommand::Quit)));
        assert!(press(&state, Modifiers::COMMAND, Key::O).is_empty(), "an unbound command stays quiet");
        assert_eq!(state.config.keybindings.text("open_file"), None, "and shows no shortcut text");
        assert!(state.config.keybindings.text("quit").is_some_and(|t| t.contains("Alt")));
    }
}

#[cfg(test)]
mod shortcut_text_tests {
    use super::*;

    /// Labels follow the platform the binding targets: `Modifiers::COMMAND` is Cmd
    /// on macOS and Ctrl elsewhere, so a Windows/Linux menu must never show the
    /// Mac command symbol.
    #[test]
    fn shortcut_labels_use_the_platform_notation() {
        let save = shortcut_text(Modifiers::COMMAND, Key::S);
        let save_as = shortcut_text(Modifiers::COMMAND | Modifiers::SHIFT, Key::S);
        if cfg!(target_os = "macos") {
            assert_eq!(save, "\u{2318}S");
            assert!(save_as.contains('\u{2318}') && save_as.contains('\u{21E7}'));
        } else {
            assert_eq!(save, "Ctrl+S");
            assert_eq!(save_as, "Ctrl+Shift+S");
            assert!(!save.contains('\u{2318}'));
        }
    }
}

#[cfg(test)]
mod inspector_delete_tests {
    use super::*;
    use seqforge_core::{FeatureId, Topology, ViewKind, ViewSelection};

    fn state_selecting(sel: ViewSelection) -> AppState {
        let mut state = AppState::default();
        let bid = state.workspace.buffers.new_scratch("t".into(), b"ATGCAA".to_vec(), Topology::Linear);
        state.workspace.add_view(bid, ViewKind::TextView);
        state.workspace.active_view_mut().unwrap().selection = sel;
        state
    }

    fn focused(scope: FocusScope, editing: bool) -> FocusState {
        let mut focus = FocusState::default();
        focus.set_scope(scope);
        let tags = editing.then_some(KeyContext::PANE_INSPECTOR_EDITING);
        focus.rebuild_context(None, tags.into_iter());
        focus
    }

    /// Delete with a feature selected from the Inspector arms that feature's delete confirm;
    /// it does nothing when the map has focus (the map handles it), while an inline editor is
    /// open (Delete is typing), or when the selection is sequence rather than an object.
    #[test]
    fn delete_in_the_inspector_removes_the_selected_object_only() {
        let sel = ViewSelection::Feature { id: FeatureId(3), range: seqforge_core::Selection::cursor(0) };
        let state = state_selecting(sel);
        assert!(matches!(
            inspector_delete(&focused(FocusScope::Inspector, false), &state),
            Some(AppCommand::EditFeatureInInspector { id: FeatureId(3), arm_delete: true })
        ));
        assert!(inspector_delete(&focused(FocusScope::Terminal, false), &state).is_none());
        assert!(inspector_delete(&focused(FocusScope::Inspector, true), &state).is_none());

        let bases = state_selecting(ViewSelection::default());
        assert!(inspector_delete(&focused(FocusScope::Inspector, false), &bases).is_none());
    }
}
