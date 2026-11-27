//! The Cut-sites tab — a query **header** (the re-homed ⌘E enzyme verb) over a
//! grouped enzyme→sites **noun** list (Phase 1.5b / decision 15). Read-only: it
//! reuses the `SubmitEnzymes`/`AddEnzymes`/`RemoveEnzyme` commands + emits
//! `RevealCutSite` (single-site object selection, map↔panel sync) and touches
//! only the enzyme-related `InspectorState` fields, so it
//! extracts cleanly as a split `impl` block.

use seqforge_core::{CutSite, CutSiteKey, MethylState, Target};

use super::InspectorState;
use super::row::remove_button;
use crate::command::{AppCommand, PendingCommand};
use crate::config::Theme;
use crate::overlay::{ENZYME_PRESETS as PRESET_MENU, enzyme_rows};

/// Cached methylation verdict for the site keyed by (enzyme, recognition_start),
/// read from the `methyl_states` cache parallel to `cut_sites`. `Cuttable` if the
/// site or its cached verdict is absent.
fn cutsite_state(
    cut_sites: &[CutSite],
    methyl_states: &[MethylState],
    enzyme: &str,
    start: usize,
) -> MethylState {
    cut_sites
        .iter()
        .position(|s| s.enzyme == enzyme && s.recognition.start == start)
        .and_then(|i| methyl_states.get(i).copied())
        .unwrap_or(MethylState::Cuttable)
}

fn worst_methyl_state(states: impl IntoIterator<Item = MethylState>) -> MethylState {
    // `MethylState` is ordered by severity, so the worst is the max.
    states.into_iter().max().unwrap_or(MethylState::Cuttable)
}

fn enzyme_row_methyl(
    row: &crate::overlay::EnzymeRow,
    cut_sites: &[CutSite],
    methyl_states: &[MethylState],
) -> MethylState {
    worst_methyl_state(
        row.sites
            .iter()
            .map(|s| cutsite_state(cut_sites, methyl_states, &row.name, s.recognition_start)),
    )
}

fn methyl_label_suffix(state: MethylState) -> &'static str {
    match state {
        MethylState::Cuttable => "",
        MethylState::Blocked => " (blocked)",
        MethylState::Impaired => " (impaired)",
    }
}

fn preset_label_for_query(query: &str) -> Option<&'static str> {
    let q = query.trim().to_ascii_lowercase();
    PRESET_MENU.iter().find(|(_, qs)| *qs == q).map(|(l, _)| *l)
}

/// Width of the disclosure-triangle gutter every enzyme row reserves.
const GUTTER_W: f32 = 14.0;
/// How far a per-site sub-row is indented past the enzyme-name column.
const SITE_INDENT: f32 = 16.0;

/// A star that marks (and toggles) `entry` as the default enzyme
/// set new views open with. `entry` is a preset query keyword or a list name.
fn default_star(
    ui: &mut egui::Ui,
    entry: &str,
    current_default: Option<&str>,
    pending: &mut Vec<PendingCommand>,
) {
    let is_default = current_default.is_some_and(|d| d.eq_ignore_ascii_case(entry));
    // Plain left-to-right, directly after the label. A right-to-left layout here
    // would make the combo popup claim all the width available to it (the whole
    // screen), because a popup has no natural width to right-align against.
    let star = egui::RichText::new(egui_phosphor::regular::STAR);
    let star = if is_default {
        star.color(ui.visuals().warn_fg_color)
    } else {
        star.weak()
    };
    let hint = if is_default {
        "Default for new views (click to clear)"
    } else {
        "Make this the default for new views"
    };
    if ui.small_button(star).on_hover_text(hint).clicked() {
        pending.push((
            AppCommand::Viewer(seqforge_core::ViewerRequest::EnzymeDefault {
                name: (!is_default).then(|| entry.to_string()),
                clear: is_default,
            }),
            None,
        ));
    }
}

fn methyl_rich_text(text: String, state: MethylState, theme: &Theme) -> egui::RichText {
    let rt = egui::RichText::new(text);
    match state {
        MethylState::Cuttable => rt,
        MethylState::Blocked => rt.weak().color(theme.ui.methyl_blocked.0),
        MethylState::Impaired => rt.weak(),
    }
}

impl InspectorState {
    pub(super) fn show_cutsites(
        &mut self,
        ui: &mut egui::Ui,
        pending: &mut Vec<PendingCommand>,
        theme: &Theme,
    ) {
        // ── Query header (verb) ──────────────────────────────────────────
        ui.add_space(2.0);
        let mut submit_show = false;
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            // Preset dropdown — auto-Show on selection.
            let selected_label =
                preset_label_for_query(&self.enzyme_query).unwrap_or("Presets\u{2026}");
            let combo = egui::ComboBox::from_id_salt("cutsite_presets")
                .selected_text(selected_label)
                .width(120.0);
            combo.show_ui(ui, |ui| {
                // Read the saved lists + default only while the menu is open
                // (this closure doesn't run otherwise), so a list saved from the
                // CLI shows up the next time you look.
                let stored = seqforge_session::EnzymeLists::load(
                    &seqforge_session::enzyme_lists::default_path(),
                )
                .unwrap_or_default();
                let default = stored.default.clone();
                for &(label, query) in PRESET_MENU {
                    ui.horizontal(|ui| {
                        if ui
                            .selectable_label(selected_label == label, label)
                            .clicked()
                        {
                            self.enzyme_query = query.to_string();
                            submit_show = true;
                        }
                        default_star(ui, query, default.as_deref(), pending);
                    });
                }
                if !stored.lists.is_empty() {
                    ui.separator();
                    ui.weak("My lists");
                    for (name, enzymes) in &stored.lists {
                        ui.horizontal(|ui| {
                            if ui
                                .selectable_label(
                                    self.enzyme_query.eq_ignore_ascii_case(name),
                                    name,
                                )
                                .on_hover_text(enzymes.join(", "))
                                .clicked()
                            {
                                self.enzyme_query = name.clone();
                                submit_show = true;
                            }
                            default_star(ui, name, default.as_deref(), pending);
                            if ui
                                .small_button(egui_phosphor::regular::TRASH)
                                .on_hover_text("Delete this list")
                                .clicked()
                            {
                                pending.push((
                                    AppCommand::Viewer(
                                        seqforge_core::ViewerRequest::EnzymeListDelete {
                                            name: name.clone(),
                                        },
                                    ),
                                    None,
                                ));
                            }
                        });
                    }
                }
            });
            let resp = ui.add(
                egui::TextEdit::singleline(&mut self.enzyme_query)
                    .hint_text("EcoRI BamHI \u{2022} HindIII PstI \u{2022} none")
                    .desired_width(ui.available_width() - 6.0),
            );
            if self.focus_enzyme_query {
                resp.request_focus();
                self.focus_enzyme_query = false;
            }
            if resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)) {
                submit_show = true;
            }
        });
        let has_input = !self.enzyme_query.trim().is_empty();
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            if ui.button("Show").clicked() {
                submit_show = true;
            }
            if ui
                .add_enabled(
                    has_input,
                    egui::Button::new(format!("{} Add", egui_phosphor::regular::PLUS)),
                )
                .on_hover_text("Add these enzymes to the current set")
                .clicked()
            {
                pending.push((
                    AppCommand::AddEnzymes {
                        query: self.enzyme_query.clone(),
                    },
                    None,
                ));
            }
            if ui
                .add_enabled(!self.active_enzymes.is_empty(), egui::Button::new("Clear"))
                .clicked()
            {
                pending.push((
                    AppCommand::SubmitEnzymes {
                        query: String::new(),
                    },
                    None,
                ));
            }
            // Digest: every way to choose the enzymes (the Enzymes menu has the same four).
            let has_cut_selected = matches!(
                self.selected,
                Some(super::SelectedNoun::CutSite(_) | super::SelectedNoun::CutFragment(..))
            );
            let n_shown = self.active_enzymes.len();
            ui.menu_button(format!("{} Digest \u{25be}", egui_phosphor::regular::SCISSORS), |ui| {
                if ui
                    .add_enabled(has_cut_selected, egui::Button::new("Digest with Selected Enzyme(s)"))
                    .on_hover_text(
                        "Digest with the enzyme of the selected cut site, or both enzymes of the selected \
                         fragment (click a cut site; Shift-click a second)",
                    )
                    .clicked()
                {
                    pending.push((AppCommand::DigestSelected, None));
                    ui.close_menu();
                }
                if ui
                    .add_enabled(n_shown > 0, egui::Button::new(format!("Digest with Shown Enzymes ({n_shown})")))
                    .on_hover_text("Digest with every enzyme in the list below (digest --enzymes)")
                    .clicked()
                {
                    pending.push((AppCommand::DigestShown, None));
                    ui.close_menu();
                }
                ui.menu_button("Digest with List", |ui| {
                    // Read the saved lists while the menu is open, so one saved from the CLI shows.
                    let stored = seqforge_session::EnzymeLists::load(&seqforge_session::enzyme_lists::default_path())
                        .unwrap_or_default();
                    for &(label, query) in PRESET_MENU {
                        if ui.button(label).on_hover_text(format!("Digest with {query}")).clicked() {
                            pending.push((AppCommand::DigestWithList { name: query.to_string() }, None));
                            ui.close_menu();
                        }
                    }
                    if !stored.lists.is_empty() {
                        ui.separator();
                        ui.weak("My lists");
                        for (name, enzymes) in &stored.lists {
                            if ui.button(name).on_hover_text(enzymes.join(", ")).clicked() {
                                pending.push((AppCommand::DigestWithList { name: name.clone() }, None));
                                ui.close_menu();
                            }
                        }
                    }
                })
                .response
                .on_hover_text("Digest with a built-in set or one of your saved lists");
                if ui
                    .button("Digest with Chosen Enzymes\u{2026}")
                    .on_hover_text("Pick which enzymes to digest with, or widen the choice to every enzyme")
                    .clicked()
                {
                    pending.push((AppCommand::OpenDigestDialog, None));
                    ui.close_menu();
                }
            })
            .response
            .on_hover_text("Open a Fragments view: the digest of this molecule, choosing which enzymes to use");
            if ui
                .add_enabled(
                    !self.active_enzymes.is_empty(),
                    egui::Button::new(format!(
                        "{} Save list\u{2026}",
                        egui_phosphor::regular::FLOPPY_DISK
                    )),
                )
                .on_hover_text(
                    "Save the shown enzymes as a named list you can reuse or make the default",
                )
                .clicked()
            {
                self.saving_list = !self.saving_list;
            }
        });
        // Save the shown enzymes as a named list (one inline row, not a dialog).
        if self.saving_list {
            ui.horizontal(|ui| {
                ui.add_space(6.0);
                let resp = ui.add(
                    egui::TextEdit::singleline(&mut self.new_list_name)
                        .hint_text("List name")
                        .desired_width(ui.available_width() - 120.0),
                );
                let name = self.new_list_name.trim().to_string();
                let enter = resp.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
                let can_save = !name.is_empty() && !self.active_enzymes.is_empty();
                let clicked = ui
                    .add_enabled(can_save, egui::Button::new("Save"))
                    .clicked();
                if clicked || (enter && can_save) {
                    pending.push((
                        AppCommand::Viewer(seqforge_core::ViewerRequest::EnzymeListSave {
                            name,
                            enzymes: Vec::new(),
                            from_view: true,
                            target: Target::active(),
                        }),
                        None,
                    ));
                    self.new_list_name.clear();
                    self.saving_list = false;
                }
                if ui.button("Cancel").clicked() {
                    self.new_list_name.clear();
                    self.saving_list = false;
                }
            });
        }
        if submit_show {
            pending.push((
                AppCommand::SubmitEnzymes {
                    query: self.enzyme_query.clone(),
                },
                None,
            ));
        }
        // Host methylation toggles — verdicts derive at read time; sites stay put.
        let mut methyl = self.methylation;
        let mut methyl_changed = false;
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            methyl_changed |= ui.checkbox(&mut methyl.dam, "Dam").changed();
            methyl_changed |= ui.checkbox(&mut methyl.dcm, "Dcm").changed();
            methyl_changed |= ui.checkbox(&mut methyl.cpg, "CpG").changed();
        });
        if methyl_changed {
            pending.push((
                AppCommand::SetMethylation {
                    dam: methyl.dam,
                    dcm: methyl.dcm,
                    cpg: methyl.cpg,
                },
                None,
            ));
        }
        ui.separator();

        // ── Grouped enzyme→site list (noun) ──────────────────────────────
        let rows = enzyme_rows(&self.active_enzymes, &self.cut_sites);
        if rows.is_empty() {
            ui.add_space(8.0);
            ui.vertical_centered(|ui| {
                ui.weak("No enzymes shown — type a query above (or choose enzymes from the Enzymes menu).")
            });
            return;
        }
        let total: usize = rows.iter().map(|r| r.sites.len()).sum();
        ui.add_space(2.0);
        ui.horizontal(|ui| {
            ui.add_space(6.0);
            ui.weak(format!(
                "{} enzyme{}, {} site{}",
                rows.len(),
                if rows.len() == 1 { "" } else { "s" },
                total,
                if total == 1 { "" } else { "s" },
            ));
        });

        // The selected cut site (map↔panel sync) — read before the mutable
        // `expanded` borrow. A selected multi-site enzyme reveals its sub-rows
        // (so the specific site shows) without fighting the manual expand toggle.
        // One cut site, or both ends of a shift-selected fragment.
        let sel_cuts: Vec<CutSiteKey> = match &self.selected {
            Some(super::SelectedNoun::CutSite(k)) => vec![k.clone()],
            Some(super::SelectedNoun::CutFragment(a, b)) => vec![a.clone(), b.clone()],
            _ => Vec::new(),
        };
        let owns_selected = |r: &crate::overlay::EnzymeRow| {
            sel_cuts.iter().any(|k| {
                k.enzyme == r.name
                    && r.sites
                        .iter()
                        .any(|s| s.recognition_start == k.recognition_start)
            })
        };
        let expanded = &mut self.enzyme_expanded;
        egui::ScrollArea::vertical().show(ui, |ui| {
            for r in &rows {
                let n = r.sites.len();
                let is_expanded = expanded.contains(&r.name);
                let row_selected = owns_selected(r);
                // Show sub-rows when manually expanded OR when this enzyme owns
                // the selected site (so the chosen site is always visible).
                let show_sites = n > 1 && (is_expanded || row_selected);
                let row_methyl = enzyme_row_methyl(r, &self.cut_sites, &self.methyl_states);
                let methyl_star = if row_methyl != MethylState::Cuttable {
                    "*"
                } else {
                    ""
                };
                ui.horizontal(|ui| {
                    ui.add_space(6.0);
                    // Disclosure gutter: a fixed-width cell on *every* row, holding
                    // ▸/▾ only for a multi-site enzyme. Names therefore all start at
                    // the same x (level one); a multi-site enzyme's sites are the
                    // only thing on level two.
                    let mut toggle_from_gutter = false;
                    let (gutter, gutter_resp) = ui.allocate_exact_size(
                        egui::vec2(GUTTER_W, ui.spacing().interact_size.y),
                        if n > 1 {
                            egui::Sense::click()
                        } else {
                            egui::Sense::hover()
                        },
                    );
                    if n > 1 {
                        let tri = if show_sites { "▾" } else { "▸" };
                        ui.painter().text(
                            gutter.center(),
                            egui::Align2::CENTER_CENTER,
                            tri,
                            egui::TextStyle::Monospace.resolve(ui.style()),
                            ui.visuals().weak_text_color(),
                        );
                        toggle_from_gutter = gutter_resp
                            .on_hover_text(if show_sites { "Collapse" } else { "Show sites" })
                            .clicked();
                    }
                    let display_name = format!("{}{methyl_star}", r.name);
                    let name = if n == 0 {
                        egui::RichText::new(display_name).monospace().weak()
                    } else {
                        methyl_rich_text(display_name, row_methyl, theme).monospace()
                    };
                    let hover = match n {
                        0 => "No sites",
                        1 => "Jump to site",
                        _ if show_sites => "Collapse",
                        _ => "Show sites",
                    };
                    // Highlight the row when it owns the selected site (single-site)
                    // or is expanded (multi-site affordance).
                    let highlighted = row_selected || (show_sites && n > 1);
                    let resp = ui
                        .add_enabled(n > 0, egui::SelectableLabel::new(highlighted, name))
                        .on_hover_text(hover);
                    if toggle_from_gutter && n > 1 {
                        if is_expanded {
                            expanded.remove(&r.name);
                        } else {
                            expanded.insert(r.name.clone());
                        }
                    }
                    if resp.clicked() {
                        if n == 1 {
                            let s = &r.sites[0];
                            let key = CutSiteKey {
                                enzyme: r.name.clone(),
                                recognition_start: s.recognition_start,
                            };
                            // Shift-click extends the selection from the selected cut
                            // to this one, cut to cut on both strands.
                            if ui.input(|i| i.modifiers.shift) {
                                pending.push((AppCommand::ExtendCutSelection { to: key }, None));
                            } else {
                                pending.push((
                                    AppCommand::RevealCutSite {
                                        key,
                                        start: s.recognition_start,
                                        end: s.recognition_end,
                                    },
                                    None,
                                ));
                            }
                        } else if n > 1 {
                            if is_expanded {
                                expanded.remove(&r.name);
                            } else {
                                expanded.insert(r.name.clone());
                            }
                        }
                    }
                    ui.label(egui::RichText::new(format!("×{n}")).small().weak());
                    if !r.recognition.is_empty() {
                        ui.label(egui::RichText::new(&r.recognition).monospace().small());
                    }
                    // Shared remove control, pinned right. Enzymes use the ✕ icon:
                    // this drops the enzyme from the displayed set (reversible via
                    // re-query), not a destructive delete — hence ✕, not trash.
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if remove_button(ui, theme, egui_phosphor::regular::X)
                            .on_hover_text(format!("Remove {} from view", r.name))
                            .clicked()
                        {
                            pending.push((
                                AppCommand::RemoveEnzyme {
                                    name: r.name.clone(),
                                },
                                None,
                            ));
                        }
                    });
                });
                // Per-site sub-rows for an expanded / selected multi-site enzyme.
                if show_sites {
                    for s in &r.sites {
                        let site_selected = sel_cuts.iter().any(|k| {
                            k.enzyme == r.name && k.recognition_start == s.recognition_start
                        });
                        let site_methyl = cutsite_state(
                            &self.cut_sites,
                            &self.methyl_states,
                            &r.name,
                            s.recognition_start,
                        );
                        let label = format!(
                            "@ {}{}",
                            s.recognition_start + 1,
                            methyl_label_suffix(site_methyl)
                        );
                        ui.horizontal(|ui| {
                            // One level in from the enzyme names (which sit at
                            // 6 + gutter), not level with them.
                            ui.add_space(6.0 + GUTTER_W + SITE_INDENT);
                            if ui
                                .add(egui::SelectableLabel::new(
                                    site_selected,
                                    methyl_rich_text(label, site_methyl, theme),
                                ))
                                .on_hover_text(
                                    "Click to select this site. Shift-click to select from the \
                                     selected cut to this one, on both strands.",
                                )
                                .clicked()
                            {
                                let key = CutSiteKey {
                                    enzyme: r.name.clone(),
                                    recognition_start: s.recognition_start,
                                };
                                if ui.input(|i| i.modifiers.shift) {
                                    pending
                                        .push((AppCommand::ExtendCutSelection { to: key }, None));
                                } else {
                                    pending.push((
                                        AppCommand::RevealCutSite {
                                            key,
                                            start: s.recognition_start,
                                            end: s.recognition_end,
                                        },
                                        None,
                                    ));
                                }
                            }
                        });
                    }
                }
            }
        });
    }
}
