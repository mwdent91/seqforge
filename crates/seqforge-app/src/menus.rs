//! The menus that act on what a sequence shows: **Primers**, **Enzymes**,
//! **Translations**, **Features**, and the **Window** (panels) menu.
//!
//! Each is one function that fills a menu body, so the same entries serve the
//! menu bar *and* the right-click menu of the matching quick button above the
//! sequence ([`crate::quick_bar`]). The first entry of each of the four sequence
//! menus is a show/hide switch for that kind of sequence part.
//!
//! Menu entries only queue [`AppCommand`]s. Whatever is a display switch is the
//! `display` verb (`seqforge display --primers false`), so every entry here is
//! also reachable from the command line; the dialogs say which verbs they use.

use egui::Ui;
use seqforge_core::{Target, ViewerRequest};

use seqforge_session::Workspace;

use crate::app::AppState;
use crate::command::AppCommand;
use crate::inspector::{BulkKind, PrimerMode};
use crate::overlay::ENZYME_PRESETS;
use crate::viewer::{SeqViewCache, TranslationDisplay};

/// The four kinds of sequence part with a show/hide switch.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Layer {
    Primers,
    Features,
    Enzymes,
    Translations,
}

/// What the menus need to know about the active view, gathered once per frame.
pub(crate) struct Shown {
    pub has_view: bool,
    /// The active document is a protein: the nucleotide menus have nothing to offer.
    pub protein: bool,
    pub primers: bool,
    pub features: bool,
    pub enzymes: bool,
    pub translations: bool,
    pub translation: TranslationDisplay,
    pub n_primers: usize,
    /// The enzymes now shown on the sequence.
    pub shown_enzymes: Vec<String>,
    /// The enzymes of the selected cut site, or of the two ends of a selected
    /// fragment (each once).
    pub selected_enzymes: Vec<String>,
    pub sel_range: Option<(usize, usize)>,
}

/// What the sequence menus read: the workspace and the per-view display state, plus
/// two facts that live in the Inspector. Built from the whole app state for the
/// menu bar, and from the pieces a tab has for the quick buttons.
pub(crate) struct MenuInfo<'a> {
    pub workspace: &'a Workspace,
    pub seq_views: &'a SeqViewCache,
    /// How many primers the sequence has.
    pub n_primers: usize,
    /// The enzyme set chosen in the Cut-sites pane (a preset keyword or a set's name).
    pub enzyme_query: &'a str,
    /// The shortcuts in force, for the text beside menu items.
    pub keys: &'a crate::config::KeyBindings,
}

impl<'a> MenuInfo<'a> {
    pub(crate) fn of(state: &'a AppState) -> Self {
        Self {
            workspace: &state.workspace,
            seq_views: &state.seq_views,
            n_primers: state.inspector.primers().len(),
            enzyme_query: state.inspector.enzyme_query(),
            keys: &state.config.keybindings,
        }
    }
}

impl Shown {
    pub(crate) fn of(m: &MenuInfo<'_>) -> Self {
        let view = m.workspace.active_view();
        let sv = view.and_then(|v| m.seq_views.get(v.id));
        let translation = sv.map(|s| s.translation.clone()).unwrap_or_default();
        Self {
            has_view: view.is_some(),
            protein: view
                .and_then(|v| m.workspace.buffers.get(v.buffer_id))
                .and_then(|arc| arc.read().ok().map(|b| b.molecule.is_protein()))
                .unwrap_or(false),
            primers: sv.is_none_or(|s| s.primer_display.show),
            features: sv.is_none_or(|s| s.feature_visibility.show_all),
            enzymes: sv.is_none_or(|s| s.show_cut_sites()),
            translations: view.is_some_and(|v| translations_shown(m.workspace, v.id, &translation)),
            translation,
            n_primers: m.n_primers,
            shown_enzymes: view.map(|v| v.active_enzymes.clone()).unwrap_or_default(),
            selected_enzymes: view.map_or_else(Vec::new, |v| {
                let mut out: Vec<String> = Vec::new();
                for k in v.selection.selected_cut_sites() {
                    if !out.contains(&k.enzyme) {
                        out.push(k.enzyme.clone());
                    }
                }
                out
            }),
            sel_range: view
                .and_then(|v| v.selection.text_range())
                .filter(|s| !s.is_cursor())
                .map(|s| s.ordered()),
        }
    }

    /// Whether `layer` is currently drawn.
    pub(crate) fn on(&self, layer: Layer) -> bool {
        match layer {
            Layer::Primers => self.primers,
            Layer::Features => self.features,
            Layer::Enzymes => self.enzymes,
            Layer::Translations => self.translations,
        }
    }
}

/// Whether any translation is drawn on the sequence of view `vid` under `display`: a frame,
/// the ORFs, or a feature that translates. Just turning "CDS translations" on does not count
/// on a sequence that has no CDS, so the translations button and menu item read off there.
pub(crate) fn translations_shown(
    workspace: &Workspace,
    vid: seqforge_core::ViewId,
    display: &TranslationDisplay,
) -> bool {
    let features = workspace
        .view(vid)
        .and_then(|v| workspace.buffers.annotations(v.buffer_id));
    display.is_visible(features.into_iter().flat_map(|a| a.iter()))
}

/// The `display` verb, switching one layer on or off.
pub(crate) fn set_layer(layer: Layer, on: bool) -> AppCommand {
    AppCommand::Viewer(ViewerRequest::Display {
        frames: None,
        cds: None,
        orfs: None,
        orf_min_aa: None,
        orf_stop_to_stop: None,
        orf_forward_only: None,
        run_on: None,
        features: (layer == Layer::Features).then_some(on),
        primers: (layer == Layer::Primers).then_some(on),
        enzymes: (layer == Layer::Enzymes).then_some(on),
        translations: (layer == Layer::Translations).then_some(on),
        numbering: None,
        target: Target::active(),
    })
}

/// The contents of the antibody numbering menu (Tools, and the right-click menu of the
/// numbering button): two checkboxes for what is numbered and a radio list of the
/// variable-domain scheme. Every change is one `display --numbering` request.
pub(crate) fn numbering_menu(
    ui: &mut Ui,
    mode: crate::viewer::NumberingMode,
    enabled: bool,
    cmds: &mut Vec<AppCommand>,
) {
    if let Some(m) = numbering_choices(ui, mode, enabled) {
        cmds.push(set_numbering(m.word()));
    }
}

/// The two checkboxes and the scheme radio list: the new mode when one was changed.
pub(crate) fn numbering_choices(
    ui: &mut Ui,
    mode: crate::viewer::NumberingMode,
    enabled: bool,
) -> Option<crate::viewer::NumberingMode> {
    let (mut variable, mut constant, mut scheme) = mode.parts();
    let mut changed = false;
    ui.add_enabled_ui(enabled, |ui| {
        changed |= ui
            .checkbox(&mut variable, "Variable domains")
            .on_hover_text("Number the variable domains (VH, VL, each domain of an scFv) in the scheme chosen below (display --numbering <scheme>)")
            .changed();
        changed |= ui
            .checkbox(&mut constant, "Constant regions (EU)")
            .on_hover_text("Number the CH1, hinge, CH2, CH3 and light-chain constant regions by the EU scheme (display --numbering eu)")
            .changed();
        ui.separator();
        ui.weak("Variable-domain scheme");
        for (word, label) in crate::viewer::numbering::SCHEMES {
            if ui
                .radio(scheme == word, label)
                .on_hover_text(format!("Number the variable domains by the {label} scheme; choosing one turns variable-domain numbering on"))
                .clicked()
            {
                scheme = word;
                variable = true;
                changed = true;
            }
        }
    });
    changed.then(|| crate::viewer::NumberingMode::from_parts(variable, constant, scheme))
}

/// The `display --numbering` verb: `eu` draws antibody numbering over a protein's
/// residues, `off` removes it.
pub(crate) fn set_numbering(mode: &str) -> AppCommand {
    AppCommand::Viewer(ViewerRequest::Display {
        frames: None,
        cds: None,
        orfs: None,
        orf_min_aa: None,
        orf_stop_to_stop: None,
        orf_forward_only: None,
        run_on: None,
        features: None,
        primers: None,
        enzymes: None,
        translations: None,
        numbering: Some(mode.to_string()),
        target: Target::active(),
    })
}

/// A show/hide checkbox for `layer`, queuing the switch when it is clicked.
fn show_switch(
    ui: &mut Ui,
    s: &Shown,
    layer: Layer,
    label: &str,
    hint: &str,
    cmds: &mut Vec<AppCommand>,
) {
    let mut on = s.on(layer);
    ui.add_enabled_ui(s.has_view, |ui| {
        if ui.checkbox(&mut on, label).on_hover_text(hint).changed() {
            cmds.push(set_layer(layer, on));
        }
    });
}

/// A menu button that is greyed out when `enabled` is false and closes the menu
/// when clicked.
fn item(ui: &mut Ui, enabled: bool, label: &str, hint: &str) -> bool {
    let clicked = ui
        .add_enabled(enabled, egui::Button::new(label))
        .on_hover_text(hint)
        .clicked();
    if clicked {
        ui.close_menu();
    }
    clicked
}

/// As [`item`], with the shortcut of command `id` shown (none when it has none).
fn item_key(
    ui: &mut Ui,
    enabled: bool,
    keys: &crate::config::KeyBindings,
    id: &str,
    label: &str,
    hint: &str,
) -> bool {
    let clicked = ui
        .add_enabled(enabled, crate::keymap::bound_item(keys, id, label))
        .on_hover_text(hint)
        .clicked();
    if clicked {
        ui.close_menu();
    }
    clicked
}

// ── Primers ───────────────────────────────────────────────────────────────────

/// **Primers**: show/hide, add / edit / delete a primer, PCR, and the common
/// primers library.
pub(crate) fn primers_menu(ui: &mut Ui, m: &MenuInfo<'_>, cmds: &mut Vec<AppCommand>) {
    let s = Shown::of(m);
    if s.protein {
        ui.weak("Not available for a protein");
        return;
    }
    show_switch(
        ui,
        &s,
        Layer::Primers,
        "Show primers",
        "Draw the primer arrows on the sequence (the display verb: --primers)",
        cmds,
    );
    ui.separator();
    if item_key(
        ui,
        s.has_view,
        m.keys,
        "add_primer",
        "Add Primer\u{2026}",
        "Create a primer from the selection, or type one in",
    ) {
        cmds.push(AppCommand::OpenPrimerDialog(PrimerMode::Add));
    }
    if item(
        ui,
        s.has_view,
        "Design Primers\u{2026}",
        "A wizard that designs primers to amplify the selection (or the whole sequence), with point mutations and tails (design-primers)",
    ) {
        cmds.push(AppCommand::OpenDesignPrimers);
    }
    if item(
        ui,
        s.n_primers > 0,
        "Edit Primer\u{2026}",
        "Change a primer's name, oligo, strand or binding; attach or rescan it",
    ) {
        cmds.push(AppCommand::OpenPrimerDialog(PrimerMode::Edit));
    }
    if item(
        ui,
        s.n_primers > 0,
        "Delete Primer\u{2026}",
        "Remove a primer from this sequence (asks first)",
    ) {
        cmds.push(AppCommand::OpenPrimerDialog(PrimerMode::Delete));
    }
    if item(
        ui,
        s.n_primers > 0,
        "Delete Primers\u{2026}",
        "Pick any number of primers from a list and remove them together (one undo step; remove-primers)",
    ) {
        cmds.push(AppCommand::OpenBulkDelete(BulkKind::Primers));
    }
    if item(
        ui,
        s.n_primers >= 2,
        "Run PCR\u{2026}",
        "Amplify between a forward and a reverse primer into a new sequence",
    ) {
        cmds.push(AppCommand::OpenPrimerDialog(PrimerMode::Pcr));
    }
    ui.separator();
    if item(
        ui,
        true,
        "Common Primers\u{2026}",
        "The library of well-known primers (T7, M13, pGEX\u{2026}): detect, browse, add your own",
    ) {
        cmds.push(AppCommand::OpenCommonPrimers);
    }
    if item(
        ui,
        s.has_view,
        "Add All Common Primers Found",
        "Add every library primer that anneals to this sequence, bound where it was found \
         (one undo step; detect-primers --add)",
    ) {
        cmds.push(AppCommand::Viewer(ViewerRequest::DetectPrimers {
            max_mismatches: 1,
            min_footprint: 14,
            only: Vec::new(),
            add: true,
            input: None,
            target: Target::active(),
        }));
    }
}

// ── Enzymes ───────────────────────────────────────────────────────────────────

/// A nested submenu. egui opens it on hover and keeps it open while the pointer travels
/// toward it; clicking its title (the entry with the arrow) dismisses the menu, so a
/// submenu can always be clicked off.
pub(crate) fn submenu<R>(
    ui: &mut Ui,
    title: &str,
    add_contents: impl FnOnce(&mut Ui) -> R,
) -> egui::InnerResponse<Option<R>> {
    let out = ui.menu_button(title, add_contents);
    if out.response.clicked() {
        ui.close_menu();
    }
    out
}

/// The built-in sets and your saved lists, as menu entries; `pick` gets the name of
/// the one clicked. `current` (lower case) is ticked; `with_none` adds "None".
fn list_choices(ui: &mut Ui, current: &str, with_none: bool, mut pick: impl FnMut(String)) {
    for &(label, query) in ENZYME_PRESETS {
        if ui
            .selectable_label(current == query, label)
            .on_hover_text("A built-in set, worked out for this sequence")
            .clicked()
        {
            pick(query.to_string());
            ui.close_menu();
        }
    }
    let stored =
        seqforge_session::EnzymeLists::load(&seqforge_session::enzyme_lists::default_path())
            .unwrap_or_default();
    if !stored.lists.is_empty() {
        ui.separator();
        ui.weak("My sets");
        for (name, enzymes) in &stored.lists {
            if ui
                .selectable_label(current == name.to_ascii_lowercase(), name)
                .on_hover_text(enzymes.join(", "))
                .clicked()
            {
                pick(name.clone());
                ui.close_menu();
            }
        }
    }
    if with_none {
        ui.separator();
        if ui.button("None").on_hover_text("Show no enzymes").clicked() {
            pick(String::new());
            ui.close_menu();
        }
    }
}

/// **Enzymes**: show/hide, choose the enzyme set shown, manage sets, and digest.
pub(crate) fn enzymes_menu(ui: &mut Ui, m: &MenuInfo<'_>, cmds: &mut Vec<AppCommand>) {
    let s = Shown::of(m);
    if s.protein {
        ui.weak("Not available for a protein");
        return;
    }
    show_switch(
        ui,
        &s,
        Layer::Enzymes,
        "Show enzymes",
        "Draw the enzyme cut sites on the sequence (the display verb: --enzymes). The chosen \
         enzymes stay chosen while hidden.",
        cmds,
    );
    ui.separator();

    let current = m.enzyme_query.trim().to_ascii_lowercase();
    ui.add_enabled_ui(s.has_view, |ui| {
        submenu(ui, "Enzyme Set", |ui| {
            list_choices(ui, &current, true, |name| {
                cmds.push(AppCommand::SubmitEnzymes { query: name });
            });
        })
        .response
        .on_hover_text("Choose which enzymes are shown: a built-in set or one of yours");
    });
    if item_key(
        ui,
        s.has_view,
        m.keys,
        "enzymes",
        "Choose Enzymes\u{2026}",
        "Type enzyme names in the Cut sites pane",
    ) {
        cmds.push(AppCommand::OpenEnzymes);
    }
    if item(
        ui,
        true,
        "Manage Enzyme Sets\u{2026}",
        "Create, edit and delete your enzyme sets, and choose what new views open with",
    ) {
        cmds.push(AppCommand::OpenEnzymeSets);
    }
    ui.separator();

    // Four ways to digest, from the narrowest to the widest choice of enzymes.
    let n_sel = s.selected_enzymes.len();
    if item(
        ui,
        s.has_view && n_sel > 0,
        "Digest with Selected Enzyme(s)",
        &match n_sel {
            0 => "Select a cut site first (click one on the sequence or in the Enzymes pane; \
                  Shift-click a second to use both enzymes)"
                .to_string(),
            1 => format!(
                "Digest with {}, the enzyme of the selected cut site",
                s.selected_enzymes[0]
            ),
            _ => format!(
                "Digest with {}, the enzymes at both ends of the selected fragment",
                s.selected_enzymes.join(" and ")
            ),
        },
    ) {
        cmds.push(AppCommand::DigestSelected);
    }
    if item(
        ui,
        s.has_view && !s.shown_enzymes.is_empty(),
        "Digest with Shown Enzymes",
        "Digest with every enzyme in the Enzymes pane's list, whether or not it is a saved set \
         (digest --enzymes)",
    ) {
        cmds.push(AppCommand::DigestShown);
    }
    ui.add_enabled_ui(s.has_view, |ui| {
        submenu(ui, "Digest with List", |ui| {
            list_choices(ui, "", false, |name| {
                cmds.push(AppCommand::DigestWithList { name });
            });
        })
        .response
        .on_hover_text("Digest with a specific list: one of your saved sets or a built-in one");
    });
    if item(
        ui,
        s.has_view,
        "Digest with Chosen Enzymes\u{2026}",
        "Pick which of the shown enzymes to digest with (or widen the choice to every enzyme)",
    ) {
        cmds.push(AppCommand::OpenDigestDialog);
    }
    ui.separator();

    let methyl = m
        .workspace
        .active_view()
        .map(|v| v.methylation)
        .unwrap_or_default();
    ui.add_enabled_ui(s.has_view, |ui| {
        submenu(ui, "Methylation", |ui| {
            let mut m = methyl;
            let mut changed = false;
            changed |= ui
                .checkbox(&mut m.dam, "Dam (GATC)")
                .on_hover_text("Sites blocked by Dam methylation are marked and not cut")
                .changed();
            changed |= ui
                .checkbox(&mut m.dcm, "Dcm (CCWGG)")
                .on_hover_text("Sites blocked by Dcm methylation are marked and not cut")
                .changed();
            changed |= ui
                .checkbox(&mut m.cpg, "CpG")
                .on_hover_text("Sites blocked by CpG methylation are marked and not cut")
                .changed();
            if changed {
                cmds.push(AppCommand::SetMethylation {
                    dam: m.dam,
                    dcm: m.dcm,
                    cpg: m.cpg,
                });
            }
        })
        .response
        .on_hover_text("Which methylation systems the molecule carries");
    });
}

// ── Translations ──────────────────────────────────────────────────────────────

/// **Translations**: show/hide, CDS translations, ORFs, and the frame lanes.
pub(crate) fn translations_menu(ui: &mut Ui, m: &MenuInfo<'_>, cmds: &mut Vec<AppCommand>) {
    let s = Shown::of(m);
    if s.protein {
        ui.weak("Not available for a protein");
        return;
    }
    show_switch(
        ui,
        &s,
        Layer::Translations,
        "Show translations",
        "Show or hide every translation layer at once. Hiding remembers them, so showing \
         brings back exactly what was there (the display verb: --translations).",
        cmds,
    );
    ui.separator();
    let mut d = s.translation.clone();
    let mut changed = false;
    ui.add_enabled_ui(s.has_view, |ui| {
        changed |= ui
            .checkbox(&mut d.show_cds, "CDS translations")
            .on_hover_text("Translate every coding feature under its bar")
            .changed();
        changed |= ui
            .checkbox(&mut d.show_runon, "Continue past CDS end to stop")
            .on_hover_text(
                "Carry a translation on, in frame, to the next stop codon, with a dashed guide",
            )
            .changed();
    });
    ui.separator();
    // Show All ORFs, with its shortcut, as a checkable entry.
    let orfs_label = if d.show_orfs {
        format!("{} Show All ORFs", egui_phosphor::regular::CHECK)
    } else {
        "     Show All ORFs".to_string()
    };
    if ui
        .add_enabled(
            s.has_view,
            crate::keymap::bound_item(m.keys, "toggle_orfs", &orfs_label),
        )
        .on_hover_text(
            "Outline every open reading frame. With no frame chosen, all six frames are \
             searched and only their ORFs are drawn.",
        )
        .clicked()
    {
        cmds.push(AppCommand::ToggleOrfs);
        ui.close_menu();
    }
    if item(
        ui,
        true,
        "ORF Options\u{2026}",
        "Shortest ORF, start-to-stop or stop-to-stop, and which strands",
    ) {
        cmds.push(AppCommand::OpenOrfOptions);
    }
    ui.separator();
    let labels = [
        "Frame +1",
        "Frame +2",
        "Frame +3",
        "Frame \u{2212}1",
        "Frame \u{2212}2",
        "Frame \u{2212}3",
    ];
    ui.add_enabled_ui(s.has_view, |ui| {
        for (i, lbl) in labels.iter().enumerate() {
            changed |= ui
                .checkbox(&mut d.frames[i], *lbl)
                .on_hover_text("Translate the whole sequence in this reading frame")
                .changed();
        }
    });
    if changed {
        cmds.push(AppCommand::SetTranslationDisplay(d));
    }
}

// ── Features ──────────────────────────────────────────────────────────────────

/// **Features**: show/hide, new feature, common features, feature kinds.
pub(crate) fn features_menu(ui: &mut Ui, m: &MenuInfo<'_>, cmds: &mut Vec<AppCommand>) {
    let s = Shown::of(m);
    show_switch(
        ui,
        &s,
        Layer::Features,
        "Show features",
        "Draw the feature bars on the sequence (the display verb: --features)",
        cmds,
    );
    ui.separator();
    if item_key(
        ui,
        s.sel_range.is_some(),
        m.keys,
        "new_feature",
        "New Feature from Selection\u{2026}",
        "Annotate the selected bases as a feature",
    ) {
        cmds.push(AppCommand::NewFeatureFromSelection);
    }
    if item(
        ui,
        s.has_view,
        "Delete Features\u{2026}",
        "Pick any number of features from a list and remove them together (one undo step; remove-features)",
    ) {
        cmds.push(AppCommand::OpenBulkDelete(BulkKind::Features));
    }
    if item(
        ui,
        true,
        "Common Features\u{2026}",
        "The library of well-known elements (promoters, tags, markers\u{2026}): detect them on the \
         sequence, browse and edit the library, add your own",
    ) {
        cmds.push(AppCommand::OpenCommonFeatures);
    }
    ui.separator();
    if item(
        ui,
        true,
        "Edit Feature Kinds\u{2026}",
        "The table of feature kinds: names, colors and which are translated",
    ) {
        cmds.push(AppCommand::OpenFeatureKinds);
    }
}

// ── Window ────────────────────────────────────────────────────────────────────

/// **Window**: which panels are showing, and Reset Layout.
pub(crate) fn window_menu(ui: &mut Ui, state: &AppState, cmds: &mut Vec<AppCommand>) {
    let keys = &state.config.keybindings;
    for (shown, id, label, hint, cmd) in [
        (
            state.show_files,
            "toggle_files",
            "Files",
            "The file browser on the left",
            AppCommand::ToggleFiles,
        ),
        (
            state.show_inspector,
            "toggle_inspector",
            "Inspector",
            "The Features / Enzymes / Primers pane on the right",
            AppCommand::ToggleInspector,
        ),
        (
            state.show_minimap,
            "toggle_minimap",
            "Minimap",
            "The overview map on the right",
            AppCommand::ToggleMinimap,
        ),
        (
            state.show_terminal,
            "toggle_terminal",
            "Terminal",
            "The command line at the bottom",
            AppCommand::ToggleTerminal,
        ),
    ] {
        if ui
            .add(crate::keymap::bound_item(keys, id, label).selected(shown))
            .on_hover_text(hint)
            .clicked()
        {
            cmds.push(cmd);
            ui.close_menu();
        }
    }
    ui.separator();
    if item(
        ui,
        true,
        "Reset Layout",
        "Show every panel again and restore the default arrangement",
    ) {
        cmds.push(AppCommand::ResetLayout);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The text of everything one menu draws, in drawing order. Nothing is
    /// clicked, so the menu must queue no commands.
    fn drawn(menu: impl Fn(&mut Ui, &MenuInfo<'_>, &mut Vec<AppCommand>)) -> String {
        let state = AppState::default();
        let info = MenuInfo::of(&state);
        let ctx = egui::Context::default();
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(600.0, 800.0),
            )),
            ..Default::default()
        };
        let mut cmds = Vec::new();
        let out = ctx.run(raw, |ctx| {
            egui::CentralPanel::default().show(ctx, |ui| menu(ui, &info, &mut cmds));
        });
        assert!(cmds.is_empty(), "drawing a menu queues nothing");
        let mut text = String::new();
        for clipped in &out.shapes {
            collect_text(&clipped.shape, &mut text);
        }
        text
    }

    fn collect_text(shape: &egui::Shape, out: &mut String) {
        match shape {
            egui::Shape::Text(t) => {
                out.push_str(t.galley.text());
                out.push('\n');
            }
            egui::Shape::Vec(v) => v.iter().for_each(|s| collect_text(s, out)),
            _ => {}
        }
    }

    fn before(text: &str, a: &str, b: &str) {
        let (ia, ib) = (text.find(a), text.find(b));
        assert!(ia.is_some(), "{a:?} missing from {text:?}");
        assert!(ib.is_some(), "{b:?} missing from {text:?}");
        assert!(ia < ib, "{a:?} should come before {b:?}");
    }

    #[test]
    fn every_sequence_menu_opens_with_its_show_switch() {
        let primers = drawn(primers_menu);
        before(&primers, "Show primers", "Add Primer");
        before(&primers, "Add Primer", "Edit Primer");
        before(&primers, "Edit Primer", "Delete Primer");
        before(&primers, "Delete Primer", "Common Primers");
        assert!(
            primers.contains("Ctrl+R") || primers.contains("R"),
            "{primers}"
        );

        let enzymes = drawn(enzymes_menu);
        before(&enzymes, "Show enzymes", "Enzyme Set");
        before(&enzymes, "Enzyme Set", "Manage Enzyme Sets");
        before(
            &enzymes,
            "Manage Enzyme Sets",
            "Digest with Selected Enzyme(s)",
        );
        before(
            &enzymes,
            "Digest with Selected Enzyme(s)",
            "Digest with Shown Enzymes",
        );
        before(&enzymes, "Digest with Shown Enzymes", "Digest with List");
        before(&enzymes, "Digest with List", "Digest with Chosen Enzymes");

        let translations = drawn(translations_menu);
        before(&translations, "Show translations", "CDS translations");
        before(&translations, "Show All ORFs", "ORF Options");
        before(&translations, "ORF Options", "Frame +1");

        let features = drawn(features_menu);
        before(&features, "Show features", "New Feature from Selection");
        before(
            &features,
            "New Feature from Selection",
            "Edit Feature Kinds",
        );
    }

    #[test]
    fn the_layer_switch_names_exactly_one_layer() {
        for (layer, idx) in [
            (Layer::Primers, 0),
            (Layer::Features, 1),
            (Layer::Enzymes, 2),
            (Layer::Translations, 3),
        ] {
            let AppCommand::Viewer(ViewerRequest::Display {
                primers,
                features,
                enzymes,
                translations,
                frames,
                cds,
                orfs,
                ..
            }) = set_layer(layer, true)
            else {
                panic!("a layer switch is the display verb")
            };
            let named = [primers, features, enzymes, translations];
            assert_eq!(named.iter().filter(|o| o.is_some()).count(), 1);
            assert_eq!(named[idx], Some(true), "{layer:?}");
            assert!(frames.is_none() && cds.is_none() && orfs.is_none());
        }
    }

    #[test]
    fn with_no_document_every_layer_reads_as_its_default() {
        let state = AppState::default();
        let s = Shown::of(&MenuInfo::of(&state));
        assert!(!s.has_view);
        assert!(s.on(Layer::Primers) && s.on(Layer::Features) && s.on(Layer::Enzymes));
        assert!(!s.on(Layer::Translations));
        assert_eq!(s.n_primers, 0);
    }
}
