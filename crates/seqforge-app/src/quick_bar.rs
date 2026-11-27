//! The quick buttons at the top of a sequence: one square, symbol-only button each
//! for **primers**, **features**, **enzymes** and **translations** (a protein also has an
//! **antibody numbering** button beside features), and at the right the **line width** button.
//!
//! A click shows or hides that kind of sequence part (the `display` verb:
//! `--primers`, `--features`, `--enzymes`, `--translations`); a right-click opens
//! the same menu as the matching entry of the menu bar, so every dialog behind it
//! is one right-click away.
//!
//! The line-width button switches between lines that fit the window and a fixed number of
//! residues (`config-set editor.bases_per_line`: 0 fits, otherwise the count); its
//! right-click menu picks the width and opens the Sequence view settings.

use egui::{RichText, Ui, vec2};

use crate::command::AppCommand;
use crate::menus::{self, Layer, MenuInfo, Shown};

/// Side of a quick button, in points.
const SIDE: f32 = 26.0;

/// Draw the bar. Queues commands into `cmds`.
pub(crate) fn show(
    ui: &mut Ui,
    m: &MenuInfo<'_>,
    fixed_width: usize,
    has_look: bool,
    look_target: crate::settings_dialog::LookTarget,
    cmds: &mut Vec<AppCommand>,
) {
    let s = Shown::of(m);
    ui.add_space(2.0);
    ui.horizontal(|ui| {
        ui.add_space(6.0);
        ui.spacing_mut().item_spacing.x = 4.0;
        // The file's own view settings, at the far left.
        if s.has_view {
            look_button(ui, has_look, look_target, cmds);
            ui.add_space(4.0);
        }
        for (layer, icon, name, plural) in [
            (
                Layer::Primers,
                egui_phosphor::regular::ARROWS_LEFT_RIGHT,
                "primers",
                "Primers",
            ),
            (
                Layer::Features,
                egui_phosphor::regular::ARROW_FAT_RIGHT,
                "features",
                "Features",
            ),
            (
                Layer::Enzymes,
                egui_phosphor::regular::SCISSORS,
                "enzyme cut sites",
                "Enzymes",
            ),
            (
                Layer::Translations,
                egui_phosphor::regular::TEXT_AA,
                "translations",
                "Translations",
            ),
        ] {
            // A protein has features only: no primers, cut sites or reading frames.
            if s.protein && layer != Layer::Features {
                continue;
            }
            let on = s.on(layer);
            let resp = ui
                .add(
                    egui::Button::new(RichText::new(icon).size(16.0))
                        .min_size(vec2(SIDE, SIDE))
                        .selected(on),
                )
                .on_hover_text(format!(
                    "{} {name}. Right-click for the {plural} menu.",
                    if on { "Hide" } else { "Show" },
                ));
            if resp.clicked() && s.has_view {
                cmds.push(menus::set_layer(layer, !on));
            }
            resp.context_menu(|ui| match layer {
                Layer::Primers => menus::primers_menu(ui, m, cmds),
                Layer::Features => menus::features_menu(ui, m, cmds),
                Layer::Enzymes => menus::enzymes_menu(ui, m, cmds),
                Layer::Translations => menus::translations_menu(ui, m, cmds),
            });
            // The antibody numbering button, next to the features button of a protein.
            if s.protein && layer == Layer::Features {
                let mode = m
                    .workspace
                    .active_view
                    .and_then(|v| m.seq_views.get(v))
                    .map(|sv| sv.numbering)
                    .unwrap_or_default();
                let on = mode != crate::viewer::NumberingMode::Off;
                let resp = ui
                    .add(
                        egui::Button::new(RichText::new(egui_phosphor::regular::LIST_NUMBERS).size(16.0))
                            .min_size(vec2(SIDE, SIDE))
                            .selected(on),
                    )
                    .on_hover_text(format!(
                        "{} the antibody numbers over the residues. Right-click to choose what is numbered and the scheme.",
                        if on { "Hide" } else { "Show" },
                    ));
                if resp.clicked() && s.has_view {
                    cmds.push(menus::set_numbering(toggled_numbering(mode).word()));
                }
                resp.context_menu(|ui| menus::numbering_menu(ui, mode, s.has_view, cmds));
            }
        }
        // The line-width button, at the right.
        ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
            ui.add_space(6.0);
            let shown = m
                .workspace
                .active_view
                .and_then(|v| m.seq_views.get(v))
                .map_or(0, |sv| sv.line_width());
            let unit = if s.protein { "residues" } else { "bases" };
            width_button(
                ui,
                fixed_width,
                shown,
                unit,
                s.has_view,
                &set_width,
                AppCommand::OpenSettingsPage(crate::settings_dialog::Page::SequenceView),
                "Sequence view settings\u{2026}",
                "Text sizes, spacing and the other sequence view options (Settings \u{2192} Sequence view)",
                cmds,
            );
        });
    });
    ui.add_space(2.0);
}

/// The view-settings button at the top left of a sequence or peptide: a menu to change the colors
/// and sizes **this file** is drawn with (saved in the file) or put it back to the app's settings.
pub(crate) fn look_button(ui: &mut Ui, has_look: bool, target: crate::settings_dialog::LookTarget, cmds: &mut Vec<AppCommand>) {
    let button = egui::Button::new(RichText::new(egui_phosphor::regular::SLIDERS_HORIZONTAL).size(16.0))
        .min_size(vec2(SIDE, SIDE))
        .selected(has_look);
    let resp = egui::menu::menu_custom_button(ui, button, |ui| {
        if ui
            .button("View settings for this file\u{2026}")
            .on_hover_text("Colors, text sizes and spacing for this file only. They are saved in the file; every other file keeps the app's settings.")
            .clicked()
        {
            cmds.push(AppCommand::OpenFileLook(target));
            ui.close_menu();
        }
        if ui
            .add_enabled(has_look, egui::Button::new("Reset to app defaults"))
            .on_hover_text("Drop this file's own look so it follows the app's settings and theme again")
            .clicked()
        {
            cmds.push(AppCommand::SetFileLook { target, look: None });
            ui.close_menu();
        }
        ui.separator();
        if ui
            .button("App settings\u{2026}")
            .on_hover_text("Edit \u{2192} Settings: the look every file follows")
            .clicked()
        {
            cmds.push(AppCommand::OpenSettings);
            ui.close_menu();
        }
    });
    resp.response.on_hover_text(if has_look {
        "View settings: this file has its own colors and sizes"
    } else {
        "View settings: colors, fonts and sizes for this file"
    });
}

/// The line-width button, shared by the sequence view and the alignment tab: it switches between
/// lines that fit the window (`fixed == 0`) and a fixed number of `unit`s, and its right-click menu
/// picks the width and opens a settings page. `set` makes the command that sets a width (0 fits),
/// so each view sends its own verb (`config-set editor.bases_per_line`, `align-view --set
/// columns-per-line=`); `shown` is the width on screen now.
#[allow(clippy::too_many_arguments)]
pub(crate) fn width_button(
    ui: &mut Ui,
    fixed: usize,
    shown: usize,
    unit: &str,
    enabled: bool,
    set: &dyn Fn(usize) -> AppCommand,
    settings: AppCommand,
    settings_label: &str,
    settings_tip: &str,
    cmds: &mut Vec<AppCommand>,
) {
    let fit = fixed == 0;
    let resp = ui
        .add(
            egui::Button::new(RichText::new(egui_phosphor::regular::ARROWS_OUT_LINE_HORIZONTAL).size(16.0))
                .min_size(vec2(SIDE, SIDE))
                .selected(fit),
        )
        .on_hover_text(if fit {
            format!("Lines fit the window ({shown} {unit} now). Click for a fixed width. Right-click for the width options.")
        } else {
            format!("Lines are {fixed} {unit} wide. Click to fit the window. Right-click for the width options.")
        });
    if resp.clicked() && enabled {
        cmds.push(set(toggled_width(fixed, shown)));
    }
    resp.context_menu(|ui| width_menu(ui, fixed, shown, unit, set, settings, settings_label, settings_tip, cmds));
}

/// What a click on the numbering button asks for: numbering off when any is on, otherwise
/// variable domains (IMGT) and constant regions (EU).
fn toggled_numbering(mode: crate::viewer::NumberingMode) -> crate::viewer::NumberingMode {
    use crate::viewer::NumberingMode;
    if mode == NumberingMode::Off { NumberingMode::Imgt } else { NumberingMode::Off }
}

/// The width a click on the button asks for: from fitting to a fixed width of what is shown
/// now (at least 10), from a fixed width back to fitting.
fn toggled_width(fixed: usize, shown: usize) -> usize {
    if fixed == 0 { shown.max(MIN_WIDTH) } else { 0 }
}

/// The fewest residues a fixed line can have.
const MIN_WIDTH: usize = 10;

/// `config-set editor.bases_per_line`: 0 fits the window, otherwise the residues per line.
pub(crate) fn set_width(width: usize) -> AppCommand {
    AppCommand::Viewer(seqforge_core::ViewerRequest::ConfigSet {
        key: "editor.bases_per_line".to_string(),
        value: width.to_string(),
        theme: None,
    })
}

/// The right-click menu of the line-width button.
#[allow(clippy::too_many_arguments)]
fn width_menu(
    ui: &mut Ui,
    fixed: usize,
    shown: usize,
    unit: &str,
    set_width: &dyn Fn(usize) -> AppCommand,
    settings: AppCommand,
    settings_label: &str,
    settings_tip: &str,
    cmds: &mut Vec<AppCommand>,
) {
    ui.label(RichText::new(format!("{unit} per line")).strong());
    if ui
        .selectable_label(fixed == 0, "Fit to window")
        .on_hover_text("Wrap lines to the width of the pane")
        .clicked()
    {
        cmds.push(set_width(0));
        ui.close_menu();
    }
    ui.separator();
    for w in [40, 60, 80, 100, 120] {
        if ui
            .selectable_label(fixed == w, format!("{w} {unit}"))
            .on_hover_text("A fixed line width")
            .clicked()
        {
            cmds.push(set_width(w));
            ui.close_menu();
        }
    }
    ui.horizontal(|ui| {
        ui.label("Other");
        let start = if fixed > 0 { fixed } else { shown }.clamp(MIN_WIDTH, 1000);
        let mut v = start;
        let r = ui
            .add(egui::DragValue::new(&mut v).range(MIN_WIDTH..=1000).suffix(format!(" {unit}")))
            .on_hover_text("A fixed line width of your choice (set when you let go or press Enter)");
        if (r.drag_stopped() || r.lost_focus()) && v != start {
            cmds.push(set_width(v));
        }
    });
    ui.separator();
    if ui.button(settings_label).on_hover_text(settings_tip).clicked() {
        cmds.push(settings);
        ui.close_menu();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_numbering_button_toggles_all_numbering_on_and_off() {
        use crate::viewer::NumberingMode as M;
        assert_eq!(toggled_numbering(M::Off), M::Imgt);
        for on in [M::Eu, M::Imgt, M::KabatV, M::Aho] {
            assert_eq!(toggled_numbering(on), M::Off);
        }
    }

    #[test]
    fn a_click_toggles_between_fitting_and_the_width_on_screen() {
        assert_eq!(toggled_width(0, 73), 73);
        assert_eq!(toggled_width(0, 4), 10, "never narrower than a line can be");
        assert_eq!(toggled_width(0, 0), 10);
        assert_eq!(toggled_width(60, 73), 0);
    }

    #[test]
    fn the_width_is_set_through_the_config_verb() {
        let AppCommand::Viewer(seqforge_core::ViewerRequest::ConfigSet { key, value, .. }) = set_width(80) else {
            panic!("expected config-set")
        };
        assert_eq!((key.as_str(), value.as_str()), ("editor.bases_per_line", "80"));
    }
}
