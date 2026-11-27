//! The Settings dialog (Edit → Settings…).
//!
//! Everything that used to need hand-editing `settings.toml` / a theme file lives
//! here: appearance (the color palette, one override set per theme), sequence
//! view metrics, minimap geometry and behavior. The dialog edits a **draft**;
//! nothing reaches disk or the running app until **Apply** / **OK**, which emit
//! [`AppCommand::ApplySettings`]. **Cancel** (or the window's ✕) discards the
//! draft. The TOML files remain the storage format, written by
//! `config::save_settings` / `config::save_theme`.

use std::collections::BTreeMap;

use egui::Ui;

use seqforge_core::ViewerRequest;

use crate::command::AppCommand;
use crate::config::theme::{BaseScheme, BaseSchemeExt, HexColor, Theme};
use crate::config::{self, LabelOverflow, Settings};

/// What **Apply** hands to the command applier: the full settings to write, and
/// every theme whose colors differ from what was on disk when the dialog
/// opened (a theme equal to its built-in has its override file removed).
#[derive(Debug, Clone)]
pub struct SettingsApply {
    pub settings: Settings,
    pub themes: Vec<(String, Theme)>,
}

/// A page of the Settings dialog (`OpenSettingsPage` opens it on one).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Page {
    Appearance,
    SequenceView,
    Minimap,
    Alignment,
    Protein,
    Peptide,
    Behavior,
    Benchling,
    Keyboard,
    Files,
    DataTables,
}

impl Page {
    /// What the page holds, for its tab's tooltip.
    fn hint(self) -> &'static str {
        match self {
            Page::Appearance => "Colors, interface colors and themes",
            Page::SequenceView => "Text sizes, spacing and translation defaults",
            Page::Minimap => "Geometry of the overview map",
            Page::Alignment => "Scores, consensus and display defaults for alignments",
            Page::Protein => "How the Properties tab of a protein calculates and what it shows",
            Page::Peptide => "Text size of the peptide editor and the pH its charge is worked out at",
            Page::Behavior => "How the Inspector and the terminal behave",
            Page::Benchling => "The tenant and API key for File \u{2192} Open from Benchling",
            Page::Keyboard => "Every command's keyboard shortcut: change, remove or reset it",
            Page::Files => "The keybindings file and the config folder",
            Page::DataTables => "The CSV tables behind the settings dialogs: put any one back to the program's defaults",
        }
    }

    const ALL: [(Page, &'static str); 11] = [
        (Page::Appearance, "Appearance"),
        (Page::SequenceView, "Sequence view"),
        (Page::Minimap, "Minimap"),
        (Page::Alignment, "Alignment"),
        (Page::Protein, "Protein"),
        (Page::Peptide, "Peptide"),
        (Page::Behavior, "Behavior"),
        (Page::Benchling, "Benchling"),
        (Page::Keyboard, "Keyboard"),
        (Page::Files, "Files & keys"),
        (Page::DataTables, "Data tables"),
    ];
}

/// One theme's colors: what was loaded, what is being edited, and the shipped
/// palette (the target of every per-color reset).
struct ThemeDraft {
    baseline: Theme,
    draft: Theme,
    builtin: Theme,
}

/// Height of the preview under the Appearance, Sequence view and Minimap pages.
const PREVIEW_H: f32 = 210.0;

/// Distinguishes one opening of the dialog from the next, so its collapsing
/// sections start closed every time (their open state is keyed by it).
static OPENINGS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

pub struct SettingsDialog {
    serial: u64,
    /// True until the dialog has drawn its first frame: the sections are then forced
    /// closed, because egui remembers open/closed state *between runs* and would
    /// otherwise reopen whatever was open last time.
    fresh_headers: bool,
    /// Theme verbs just ran: re-read the theme list next frame.
    refresh: bool,
    new_theme_name: String,
    file_path: String,
    theme_status: Option<String>,
    baseline_settings: String,
    draft: Settings,
    themes: BTreeMap<String, ThemeDraft>,
    theme_names: Vec<String>,
    page: Page,
    /// What the preview draws from: the config as it was when the dialog opened
    /// (the draft settings and theme are laid over it).
    preview_base: config::Config,
    /// The preview's private document; built the first time a page needs it.
    preview: Option<crate::settings_preview::SettingsPreview>,
    /// Settings, Keyboard: the shortcuts as last read from `keybindings.toml`, and when.
    key_rows: Vec<seqforge_core::KeybindingInfo>,
    key_rows_at: f64,
    /// Data tables: the table whose Restore Defaults was clicked, waiting for the confirmation.
    restore_pending: Option<seqforge_session::config_csv::ConfigCsv>,
    /// The command whose new shortcut is being typed.
    capturing: Option<String>,
    /// Set when the dialog edits **one file's look** (the button at the top left of a
    /// sequence or peptide) instead of the app's settings.
    file: Option<FileMode>,
}

/// Which file's look the dialog is editing, and the app settings it is measured against.
struct FileMode {
    target: LookTarget,
    /// The file's name, for the window title.
    name: String,
    /// The app's own config: a look keeps only what differs from it.
    base: config::Config,
}

/// A document that can carry a look of its own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LookTarget {
    /// A sequence (`.sfdna` / `.sfpro`): the view addresses its buffer.
    View(seqforge_core::ViewId),
    /// A peptide tab (`.sfpep`).
    Peptide(u64),
}

fn settings_toml(s: &Settings) -> String {
    toml::to_string(s).unwrap_or_default()
}

impl SettingsDialog {
    /// Open on the current config: the draft starts equal to what is live.
    pub fn new(cfg: &config::Config) -> Self {
        let mut themes = BTreeMap::new();
        let name = cfg.settings.theme.clone();
        themes.insert(
            name.clone(),
            ThemeDraft {
                baseline: cfg.theme.clone(),
                draft: cfg.theme.clone(),
                builtin: Theme::builtin(&name),
            },
        );
        let mut theme_names = config::theme_names();
        if !theme_names.contains(&name) {
            theme_names.push(name);
            theme_names.sort();
        }
        Self {
            serial: OPENINGS.fetch_add(1, std::sync::atomic::Ordering::Relaxed),
            fresh_headers: true,
            refresh: false,
            new_theme_name: String::new(),
            file_path: String::new(),
            theme_status: None,
            baseline_settings: settings_toml(&cfg.settings),
            draft: cfg.settings.clone(),
            themes,
            theme_names,
            page: Page::Appearance,
            preview_base: cfg.clone(),
            preview: None,
            key_rows: Vec::new(),
            key_rows_at: f64::NEG_INFINITY,
            restore_pending: None,
            capturing: None,
            file: None,
        }
    }

    /// Open on one file's look: `shown` is the config that file is drawn with now (the app's
    /// plus its look); `app` is the app's own, which the look is measured against.
    pub fn for_file(app: &config::Config, shown: &config::Config, target: LookTarget, name: String) -> Self {
        let mut d = Self::new(shown);
        d.file = Some(FileMode { target, name, base: app.clone() });
        d.page = Page::Appearance;
        d
    }

    /// The pages offered: all of them, or the look-related ones when editing a file.
    fn pages(&self) -> Vec<(Page, &'static str)> {
        match &self.file {
            None => Page::ALL.to_vec(),
            Some(f) => Page::ALL
                .into_iter()
                .filter(|(p, _)| match p {
                    Page::Appearance | Page::SequenceView | Page::Minimap => true,
                    Page::Peptide => matches!(f.target, LookTarget::Peptide(_)),
                    _ => false,
                })
                .collect(),
        }
    }

    /// The look this draft amounts to: what it changes from the app's own settings, as the
    /// text a file stores (`None` = nothing: the file follows the app).
    fn file_look(&mut self) -> Option<String> {
        self.sync_view();
        let f = self.file.as_ref()?;
        let theme = self.themes.get(&self.draft.theme).map_or(&f.base.theme, |t| &t.draft);
        let edited = crate::file_look::tree(theme, &self.draft);
        let base = crate::file_look::tree(&f.base.theme, &f.base.settings);
        seqforge_session::look::to_text(&seqforge_session::look::diff(&base, &edited))
    }

    /// Hand the file's new look to the command applier and make it the baseline.
    fn apply_file(&mut self, target: LookTarget, cmds: &mut Vec<AppCommand>) {
        let look = self.file_look();
        self.baseline_settings = settings_toml(&self.draft);
        for t in self.themes.values_mut() {
            t.baseline = t.draft.clone();
        }
        cmds.push(AppCommand::SetFileLook { target, look });
    }

    /// Put the draft back to the app's own settings (what Apply then stores as no look).
    fn reset_to_app(&mut self) {
        let Some(f) = &self.file else { return };
        let base = f.base.clone();
        self.draft = base.settings.clone();
        let name = self.draft.theme.clone();
        self.themes.insert(
            name.clone(),
            ThemeDraft { baseline: base.theme.clone(), draft: base.theme.clone(), builtin: Theme::builtin(&name) },
        );
    }

    /// Whether Settings, Keyboard is waiting for a key combination: the keymap then leaves
    /// the keyboard alone, so the chord being recorded does not also run its command.
    pub(crate) fn is_capturing_key(&self) -> bool {
        self.capturing.is_some()
    }

    /// The dialog opened on `page`.
    pub(crate) fn at_page(mut self, page: Page) -> Self {
        self.page = page;
        self
    }

    fn dirty(&self) -> bool {
        settings_toml(&self.draft) != self.baseline_settings
            || self
                .themes
                .values()
                .any(|t| t.draft.to_toml() != t.baseline.to_toml())
    }

    /// Snapshot the draft for `ApplySettings` and make it the new baseline, so
    /// the dialog reads as "no pending changes" and stays open for more edits.
    fn take_apply(&mut self) -> SettingsApply {
        self.sync_view();
        let themes = self
            .themes
            .iter_mut()
            .filter(|(_, t)| t.draft.to_toml() != t.baseline.to_toml())
            .map(|(name, t)| {
                t.baseline = t.draft.clone();
                (name.clone(), t.draft.clone())
            })
            .collect();
        self.baseline_settings = settings_toml(&self.draft);
        SettingsApply {
            settings: self.draft.clone(),
            themes,
        }
    }

    /// Reasons Apply/OK must be blocked (invalid enzyme lists).
    fn problems(&self) -> Vec<String> {
        Vec::new()
    }

    /// `Some(false)` on the dialog's first frame, which forces every section closed;
    /// `None` afterwards, so they open and close as the user likes.
    fn fresh_open(&self) -> Option<bool> {
        self.fresh_headers.then_some(false)
    }

    /// The config as it would be if the draft were applied now: the draft settings
    /// and the active theme's draft over the config the dialog opened with.
    fn draft_config(&self) -> config::Config {
        let mut c = self.preview_base.clone();
        c.settings = self.draft.clone();
        if let Some(td) = self.themes.get(&self.draft.theme) {
            let kinds = c.theme.kinds.clone();
            c.theme = td.draft.clone();
            c.theme.kinds = kinds;
        }
        // A change of epoch makes the minimap and layout caches redraw.
        use std::hash::{Hash, Hasher};
        let mut h = std::collections::hash_map::DefaultHasher::new();
        settings_toml(&c.settings).hash(&mut h);
        c.theme.to_toml().hash(&mut h);
        c.epoch = h.finish();
        c
    }

    /// The preview under the current page: the sequence view (Appearance and
    /// Sequence view) or the minimap (Minimap), drawn with the draft.
    fn preview_ui(&mut self, ui: &mut Ui, ctx: &egui::Context, height: f32) {
        let cfg = self.draft_config();
        let page = self.page;
        let preview = self
            .preview
            .get_or_insert_with(crate::settings_preview::SettingsPreview::new);
        ui.horizontal(|ui| {
            ui.strong("Preview");
            ui.weak("a sample sequence drawn with your unapplied changes");
        });
        ui.scope(|ui| {
            // The preview shows the draft's interface colors too, without
            // changing the real style.
            *ui.visuals_mut() = cfg
                .theme
                .interface_visuals(ctx.theme() == egui::Theme::Light);
            match page {
                Page::Minimap => {
                    ui.vertical_centered(|ui| preview.show_minimap(ui, &cfg, height - 26.0));
                }
                Page::Appearance => {
                    ui.horizontal(|ui| {
                        // A few ordinary widgets, so the interface colors show.
                        let _ = ui
                            .button("Button")
                            .on_hover_text("Interface colors: buttons");
                        let mut on = true;
                        ui.checkbox(&mut on, "Checkbox")
                            .on_hover_text("Interface colors: toggles");
                        let mut text = String::from("Text field");
                        ui.add(egui::TextEdit::singleline(&mut text).desired_width(120.0));
                        ui.weak("weak text");
                    });
                    preview.show_sequence(ui, &cfg, height - 56.0);
                }
                _ => preview.show_sequence(ui, &cfg, height - 26.0),
            }
        });
    }

    /// Make sure `name`'s palette is loaded into the draft set.
    fn ensure_theme(&mut self, name: &str) {
        if self.themes.contains_key(name) {
            return;
        }
        let mut warnings = Vec::new();
        let loaded = config::load_theme(name, &mut warnings);
        self.themes.insert(
            name.to_string(),
            ThemeDraft {
                baseline: loaded.clone(),
                draft: loaded,
                builtin: Theme::builtin(name),
            },
        );
    }

    /// Draw the window. Returns `false` when it should close. Commands to run
    /// (`ApplySettings`, the file helpers) are pushed onto `cmds`.
    pub fn show(&mut self, ctx: &egui::Context, cmds: &mut Vec<AppCommand>) -> bool {
        if self.refresh {
            self.refresh_themes();
        }
        self.sync_view();
        let mut open = true;
        let mut close = false;
        // A fixed size: the page area is `h` tall (from the screen size: a vertical
        // separator inside a horizontal layout fills *all* available height, which
        // used to stretch the window past the screen edge) plus the footer.
        let h = (ctx.screen_rect().height() - 170.0).clamp(240.0, 600.0);
        let title = match &self.file {
            Some(f) => format!("View settings \u{2013} {}", f.name),
            None => "Settings".to_string(),
        };
        let pages = self.pages();
        crate::modal::fixed(ctx, &title, egui::vec2(780.0, h + 70.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), h), |ui| {
                    ui.set_min_height(h);
                    ui.horizontal_top(|ui| {
                        ui.vertical(|ui| {
                            ui.set_width(120.0);
                            for (page, label) in pages.iter().copied() {
                                if ui
                                    .selectable_label(self.page == page, label)
                                    .on_hover_text(page.hint())
                                    .clicked()
                                {
                                    self.page = page;
                                }
                            }
                        });
                        ui.separator();
                        ui.vertical(|ui| {
                            let previewed = matches!(
                                self.page,
                                Page::Appearance | Page::SequenceView | Page::Minimap
                            );
                            let page_h = if previewed { h - PREVIEW_H - 10.0 } else { h };
                            egui::ScrollArea::vertical()
                                .max_height(page_h)
                                .auto_shrink([false, false])
                                .show(ui, |ui| match self.page {
                                    Page::Appearance => self.appearance_page(ui, cmds),
                                    Page::SequenceView => self.sequence_page(ui),
                                    Page::Minimap => self.minimap_page(ui),
                                    Page::Alignment => self.alignment_page(ui),
                                    Page::Protein => self.protein_page(ui),
                                    Page::Peptide => self.peptide_page(ui),
                                    Page::Behavior => self.behavior_page(ui),
                                    Page::Benchling => self.benchling_page(ui),
                                    Page::Keyboard => self.keyboard_page(ui, cmds),
                                    Page::Files => Self::files_page(ui, cmds),
                                    Page::DataTables => self.data_tables_page(ui),
                                });
                            if previewed {
                                ui.separator();
                                self.preview_ui(ui, ctx, PREVIEW_H);
                            }
                        });
                    });
                });
                ui.separator();
                let dirty = self.dirty();
                let problems = self.problems();
                let blocked = dirty && !problems.is_empty();
                let file_target = self.file.as_ref().map(|f| f.target);
                ui.horizontal(|ui| {
                    if file_target.is_some() {
                        if ui
                            .button("Reset to app defaults")
                            .on_hover_text(
                                "Drop this file's own look: it follows the app's settings and theme again (applied on Apply)",
                            )
                            .clicked()
                        {
                            self.reset_to_app();
                        }
                        ui.weak("Saved in the file");
                    }
                    if blocked {
                        ui.colored_label(ui.visuals().warn_fg_color, &problems[0])
                            .on_hover_text(problems.join("\n"));
                    } else if dirty {
                        ui.weak("Unapplied changes");
                    }
                    ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                        if ui
                            .add_enabled(!blocked, egui::Button::new("OK"))
                            .on_hover_text("Apply any changes and close")
                            .clicked()
                        {
                            if dirty {
                                if let Some(t) = file_target {
                                    self.apply_file(t, cmds);
                                } else {
                                    let a = self.take_apply();
                                    cmds.push(AppCommand::ApplySettings(Box::new(a)));
                                }
                            }
                            close = true;
                        }
                        if ui
                            .add_enabled(dirty && !blocked, egui::Button::new("Apply"))
                            .on_hover_text("Apply the changes and keep the dialog open")
                            .clicked()
                        {
                            if let Some(t) = file_target {
                                self.apply_file(t, cmds);
                            } else {
                                let a = self.take_apply();
                                cmds.push(AppCommand::ApplySettings(Box::new(a)));
                            }
                        }
                        if ui
                            .button("Cancel")
                            .on_hover_text("Close and discard unapplied changes")
                            .clicked()
                        {
                            close = true;
                        }
                    });
                });
            });
        self.confirm_restore(ctx, cmds);
        self.fresh_headers = false;
        open && !close
    }

    // ── Appearance ───────────────────────────────────────────────────────

    /// Save / delete / export / import themes. Every one is a theme verb (`themes`,
    /// `theme-save`, `theme-delete`, `theme-export`, `theme-import`) run through the
    /// same path as the command line; they work on what is on disk, so they wait
    /// for Apply.
    fn theme_files_ui(&mut self, ui: &mut Ui, cmds: &mut Vec<AppCommand>) {
        let dirty = self.dirty();
        let active = self.draft.theme.clone();
        let builtin = config::theme::BUILTIN_THEMES.contains(&active.as_str());
        let fresh_open = self.fresh_open();
        egui::CollapsingHeader::new("Save, share & delete themes")
            .id_salt((self.serial, "theme_files"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                ui.weak(
                    "A theme file holds all the colors and the look settings (sizes, \
                     spacing, sequence view, minimap), so it can be moved to another \
                     machine and imported there.",
                );
                if dirty {
                    ui.colored_label(
                        ui.visuals().warn_fg_color,
                        "Apply your changes first: these work on what is saved.",
                    );
                }
                ui.add_enabled_ui(!dirty, |ui| {
                    ui.horizontal(|ui| {
                        ui.add(
                            egui::TextEdit::singleline(&mut self.new_theme_name)
                                .hint_text("New theme name")
                                .desired_width(180.0),
                        );
                        let named = !self.new_theme_name.trim().is_empty();
                        if ui
                            .add_enabled(named, egui::Button::new("Save current look as\u{2026}"))
                            .on_hover_text("Copies the active theme's colors and view settings")
                            .clicked()
                        {
                            let name = self.new_theme_name.trim().to_string();
                            cmds.push(AppCommand::Viewer(ViewerRequest::ThemeSave {
                                name: name.clone(),
                                from: None,
                            }));
                            self.theme_status =
                                Some(format!("Saved \"{name}\". Choose it in the Theme list."));
                            self.new_theme_name.clear();
                            self.refresh = true;
                        }
                    });
                    ui.horizontal(|ui| {
                        ui.add(
                            egui::TextEdit::singleline(&mut self.file_path)
                                .hint_text("Path to a theme .toml file")
                                .desired_width(260.0),
                        );
                        let have = !self.file_path.trim().is_empty();
                        if ui
                            .add_enabled(have, egui::Button::new("Export active"))
                            .on_hover_text("Write the active theme to this file")
                            .clicked()
                        {
                            cmds.push(AppCommand::Viewer(ViewerRequest::ThemeExport {
                                path: self.file_path.trim().into(),
                                theme: Some(active.clone()),
                            }));
                            self.theme_status = Some(format!("Exported \"{active}\"."));
                        }
                        if ui
                            .add_enabled(have, egui::Button::new("Import"))
                            .on_hover_text("Add the theme in this file (named after the file)")
                            .clicked()
                        {
                            cmds.push(AppCommand::Viewer(ViewerRequest::ThemeImport {
                                path: self.file_path.trim().into(),
                                name: None,
                            }));
                            self.theme_status = Some("Imported.".to_string());
                            self.refresh = true;
                        }
                    });
                    if ui
                        .add_enabled(!builtin, egui::Button::new(format!("Delete \"{active}\"")))
                        .on_hover_text("Built-in themes cannot be deleted")
                        .clicked()
                    {
                        cmds.push(AppCommand::Viewer(ViewerRequest::ThemeDelete {
                            name: active.clone(),
                        }));
                        self.theme_status = Some(format!("Deleted \"{active}\"."));
                        self.refresh = true;
                    }
                });
                if let Some(s) = &self.theme_status {
                    ui.weak(s);
                }
                ui.weak(
                    "Command line: seqforge themes, theme-save, theme-delete, \
                     theme-export, theme-import.",
                );
            });
    }

    /// After a theme verb ran: re-read the theme list, and step off a theme that
    /// no longer exists.
    fn refresh_themes(&mut self) {
        self.theme_names = config::theme_names();
        if !self.theme_names.contains(&self.draft.theme) {
            let fallback = config::theme::BUILTIN_THEMES[0].to_string();
            self.themes.remove(&self.draft.theme);
            self.draft.theme = fallback.clone();
            self.baseline_settings = settings_toml(&self.draft);
            self.ensure_theme(&fallback);
        }
        self.refresh = false;
    }

    /// While the active theme carries a look, the draft's view settings are the
    /// theme's own: mirror them into its draft so Apply saves them there.
    fn sync_view(&mut self) {
        let view = self.draft.view();
        if let Some(td) = self.themes.get_mut(&self.draft.theme)
            && td.draft.view.is_some()
        {
            td.draft.view = Some(view);
        }
    }

    fn appearance_page(&mut self, ui: &mut Ui, cmds: &mut Vec<AppCommand>) {
        // Theme picker: switching only changes which palette is active; every
        // theme keeps its own color edits until Apply.
        let file_mode = self.file.is_some();
        let mut chosen = self.draft.theme.clone();
        if !file_mode {
        ui.horizontal(|ui| {
            ui.label("Theme");
            egui::ComboBox::from_id_salt("settings_theme")
                .selected_text(chosen.clone())
                .show_ui(ui, |ui| {
                    let f = crate::combo_filter::filter_box(ui, self.theme_names.len());
                    for n in self.theme_names.iter().filter(|n| crate::combo_filter::matches(&f, n)) {
                        ui.selectable_value(&mut chosen, n.clone(), n);
                    }
                });
        });
        }
        if chosen != self.draft.theme {
            self.draft.theme = chosen.clone();
            self.ensure_theme(&chosen);
            // A theme that carries a look brings it: the view settings follow.
            if let Some(v) = self.themes.get(&chosen).and_then(|t| t.draft.view.clone()) {
                self.draft.apply_view(&v);
            }
        }
        let name = self.draft.theme.clone();
        self.ensure_theme(&name);
        let carries_view = self
            .themes
            .get(&name)
            .is_some_and(|t| t.draft.view.is_some());
        let serial = self.serial;
        let fresh_open = self.fresh_open();
        if file_mode {
            ui.weak("These colors and sizes belong to this file only: they are saved in it and \
                     leave every other file alone. Anything you do not change follows the app.");
        } else {
            ui.weak(format!(
                "Colors below belong to \"{name}\". Each theme keeps its own set."
            ));
        }
        let mut on = carries_view;
        if !file_mode && ui
            .checkbox(&mut on, "This theme also carries the view settings")
            .on_hover_text(
                "On: sizes, spacing, sequence view and minimap settings are saved in the \
                 theme file and change with it. Off: they stay in settings.toml, shared by \
                 every theme",
            )
            .changed()
        {
            let view = self.draft.view();
            if let Some(td) = self.themes.get_mut(&name) {
                td.draft.view = on.then_some(view);
            }
        }
        if !file_mode {
            self.theme_files_ui(ui, cmds);
        }
        let td = self.themes.get_mut(&name).expect("ensured above");
        if !file_mode && ui
            .button("Reset all colors to built-in")
            .on_hover_text("Restore this theme's shipped palette (applied on Apply)")
            .clicked()
        {
            td.draft = td.builtin.clone();
        }
        ui.add_space(6.0);

        let (t, b) = (&mut td.draft, &td.builtin);

        egui::CollapsingHeader::new("Translation")
            .id_salt((serial, "translation"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                // `text` is optional: unset keeps the legacy dimmed UI-text look.
                opt_color_row(
                    ui,
                    "Translation text",
                    "Colors translated residues, run-on residues, codon outlines and the \
                     dashed \"in frame with \u{2026}\" guide. Reset = the default dimmed UI text",
                    &mut t.translation.text,
                    ui.visuals().weak_text_color(),
                );
                color_row(
                    ui,
                    "Start codon (M)",
                    &mut t.translation.start,
                    b.translation.start,
                );
                color_row(
                    ui,
                    "Stop codon (*)",
                    &mut t.translation.stop,
                    b.translation.stop,
                );
                color_row(
                    ui,
                    "ORF, forward (5' to 3')",
                    &mut t.translation.orf_forward,
                    b.translation.orf_forward,
                );
                color_row(
                    ui,
                    "ORF, reverse (3' to 5')",
                    &mut t.translation.orf_reverse,
                    b.translation.orf_reverse,
                );
            });

        egui::CollapsingHeader::new("Peptides")
            .id_salt((serial, "peptides"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                for (label, cur, base) in [
                    ("Hydrophobic residue", &mut t.peptide.hydrophobic, b.peptide.hydrophobic),
                    ("Polar residue", &mut t.peptide.polar, b.peptide.polar),
                    ("Positive residue (K R)", &mut t.peptide.positive, b.peptide.positive),
                    ("Negative residue (D E)", &mut t.peptide.negative, b.peptide.negative),
                    ("Unknown residue (X)", &mut t.peptide.unknown, b.peptide.unknown),
                    ("Non-natural residue", &mut t.peptide.non_natural, b.peptide.non_natural),
                    ("Branch piece", &mut t.peptide.branch, b.peptide.branch),
                    ("Modification", &mut t.peptide.modification, b.peptide.modification),
                    ("Bond", &mut t.peptide.bond, b.peptide.bond),
                    ("N- and C-terminus", &mut t.peptide.terminus, b.peptide.terminus),
                ] {
                    color_row(ui, label, cur, base);
                }
            });

        egui::CollapsingHeader::new("Nucleotides")
            .id_salt((serial, "nucleotides"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                // A scheme is just a shortcut that sets A/T/G/C; each base below
                // can still be tuned afterwards (the picker then reads "Custom").
                let current = BaseScheme::detect(&t.bases, &b.bases);
                ui.horizontal(|ui| {
                    ui.label("Color scheme");
                    egui::ComboBox::from_id_salt("settings_base_scheme")
                        .selected_text(current.map_or("Custom", BaseScheme::label))
                        .show_ui(ui, |ui| {
                            for s in BaseScheme::ALL {
                                if ui
                                    .selectable_label(current == Some(s), s.label())
                                    .on_hover_text(s.hint())
                                    .clicked()
                                {
                                    s.apply(&mut t.bases, &b.bases);
                                }
                            }
                        });
                });
                color_row(ui, "A", &mut t.bases.a, b.bases.a);
                color_row(ui, "T", &mut t.bases.t, b.bases.t);
                color_row(ui, "G", &mut t.bases.g, b.bases.g);
                color_row(ui, "C", &mut t.bases.c, b.bases.c);
                color_row(ui, "Other / ambiguous", &mut t.bases.other, b.bases.other);

                ui.add_space(6.0);
                ui.strong("Strands");
                let fallback = ui.visuals().strong_text_color();
                opt_color_row(
                    ui,
                    "Top strand (5' to 3')",
                    "One color for every letter on the top strand, instead of the \
                     per-base colours above",
                    &mut t.bases.top,
                    fallback,
                );
                opt_color_row(
                    ui,
                    "Bottom strand (3' to 5')",
                    "One color for every letter on the bottom (complementary) strand, \
                     instead of the per-base colours above",
                    &mut t.bases.bottom,
                    fallback,
                );
                ui.horizontal(|ui| {
                    ui.add(
                        egui::Slider::new(&mut t.bases.bottom_opacity, 0.2..=1.0)
                            .fixed_decimals(2)
                            .text("Bottom strand opacity"),
                    );
                    if (t.bases.bottom_opacity - b.bases.bottom_opacity).abs() > f32::EPSILON
                        && ui
                            .small_button("\u{21BA}")
                            .on_hover_text("Reset to built-in")
                            .clicked()
                    {
                        t.bases.bottom_opacity = b.bases.bottom_opacity;
                    }
                });
            });

        egui::CollapsingHeader::new("Amino acids")
            .id_salt((serial, "protein"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                protein_colour_editor(ui, &mut self.draft.protein);
                ui.separator();
                ui.weak("Liabilities");
                color_row(ui, "High", &mut t.ui.liability_high, b.ui.liability_high);
                color_row(ui, "Medium", &mut t.ui.liability_medium, b.ui.liability_medium);
                color_row(ui, "Low", &mut t.ui.liability_low, b.ui.liability_low);
                color_row(ui, "Info", &mut t.ui.liability_info, b.ui.liability_info);
                ui.separator();
                ui.weak("Mutations");
                color_row(ui, "From the constant region", &mut t.ui.mutation_constant, b.ui.mutation_constant);
                color_row(ui, "From germline", &mut t.ui.mutation_germline, b.ui.mutation_germline);
                ui.separator();
                ui.weak("Antibody numbering");
                opt_color_row(
                    ui,
                    "Numbers and ticks",
                    "The numbers over a protein's residues. Off = the ruler text color",
                    &mut t.ui.numbering_text,
                    t.ui.ruler_text.0,
                );
                opt_color_row(
                    ui,
                    "Framework bars and names",
                    "FR1 to FR4. Off = the ruler text color, faded",
                    &mut t.ui.numbering_framework,
                    t.ui.ruler_text.0.gamma_multiply(0.45),
                );
                color_row(ui, "CDR1", &mut t.ui.numbering_cdr1, b.ui.numbering_cdr1);
                color_row(ui, "CDR2", &mut t.ui.numbering_cdr2, b.ui.numbering_cdr2);
                color_row(ui, "CDR3", &mut t.ui.numbering_cdr3, b.ui.numbering_cdr3);
                color_row(ui, "Constant domain 1", &mut t.ui.numbering_constant_1, b.ui.numbering_constant_1);
                color_row(ui, "Constant domain 2", &mut t.ui.numbering_constant_2, b.ui.numbering_constant_2);
                color_row(ui, "Constant domain 3", &mut t.ui.numbering_constant_3, b.ui.numbering_constant_3);
                color_row(ui, "Constant domain 4", &mut t.ui.numbering_constant_4, b.ui.numbering_constant_4);
            });

        ui.weak("Feature colors are set per kind in Features \u{2192} Edit Feature Kinds\u{2026}");

        egui::CollapsingHeader::new("Strand rails")
            .id_salt((serial, "rails"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                color_row(ui, "Forward", &mut t.strand.forward, b.strand.forward);
                color_row(ui, "Reverse", &mut t.strand.reverse, b.strand.reverse);
                color_row(ui, "Unknown", &mut t.strand.unknown, b.strand.unknown);
            });

        egui::CollapsingHeader::new("Selection, cursor & labels")
            .id_salt((serial, "selection"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                let panel = ui.visuals().panel_fill;
                opt_color_row(
                    ui,
                    "Sequence panel background",
                    "The background behind the sequence. Unset = the standard panel color",
                    &mut t.ui.sequence_bg,
                    panel,
                );
                color_row(ui, "Selection", &mut t.ui.selection, b.ui.selection);
                color_row(ui, "Cursor", &mut t.ui.cursor, b.ui.cursor);
                // Three separate cut-site colors. The two optional ones follow the
                // line color until you give them their own.
                let cut_line = t.ui.cut_site.0;
                color_row(ui, "Cut site line", &mut t.ui.cut_site, b.ui.cut_site);
                opt_color_row(
                    ui,
                    "Enzyme name text",
                    "The enzyme names over the sequence. Off = same color as the cut site line",
                    &mut t.ui.cut_label,
                    cut_line,
                );
                opt_color_row(
                    ui,
                    "Hover overlay (cut lines + arrows)",
                    "Drawn through both strands when you hover a site or its name. Off = same \
                 colour as the cut site line",
                    &mut t.ui.cut_hover,
                    cut_line,
                );
                color_row(ui, "Ruler text", &mut t.ui.ruler_text, b.ui.ruler_text);
                opt_color_row(
                    ui,
                    "Rail between the strands",
                    "The spine and tick marks between the top and bottom strand. Off = the \
                 sequence ink, dimmed",
                    &mut t.ui.strand_rail,
                    egui::Color32::GRAY,
                );
                opt_color_row(
                    ui,
                    "5' / 3' designators",
                    "The 5' and 3' marks at the start of the sequence. Off = the sequence ink, \
                 dimmed",
                    &mut t.ui.strand_label,
                    egui::Color32::GRAY,
                );
                color_row(
                    ui,
                    "Label (on dark bars)",
                    &mut t.ui.label_text,
                    b.ui.label_text,
                );
                color_row(
                    ui,
                    "Label (on light bars)",
                    &mut t.ui.label_text_alt,
                    b.ui.label_text_alt,
                );
                color_row(ui, "Primer mismatch", &mut t.ui.mismatch, b.ui.mismatch);
                color_row(ui, "Hover wash", &mut t.ui.hover_wash, b.ui.hover_wash);
                color_row(ui, "Warning", &mut t.ui.warn, b.ui.warn);
                color_row(ui, "Error", &mut t.ui.error, b.ui.error);
                color_row(ui, "Danger", &mut t.ui.danger, b.ui.danger);
                color_row(
                    ui,
                    "Danger (hover)",
                    &mut t.ui.danger_hover,
                    b.ui.danger_hover,
                );
                color_row(
                    ui,
                    "Methylation-blocked",
                    &mut t.ui.methyl_blocked,
                    b.ui.methyl_blocked,
                );
            });

        egui::CollapsingHeader::new("Minimap")
            .id_salt((serial, "minimap"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                color_row(ui, "Viewport", &mut t.minimap.viewport, b.minimap.viewport);
                color_row(
                    ui,
                    "Selection",
                    &mut t.minimap.selection,
                    b.minimap.selection,
                );
                color_row(ui, "Cursor", &mut t.minimap.cursor, b.minimap.cursor);
            });

        egui::CollapsingHeader::new("Interface (panels, buttons, text)")
            .id_salt((serial, "interface"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                ui.weak(
                    "Colors of the app itself, around the sequence. Unset = the standard \
                     light/dark look.",
                );
                interface_rows(ui, t);
            });

        egui::CollapsingHeader::new("Edit preview (diff)")
            .id_salt((serial, "diff"))
            .default_open(false)
            .open(fresh_open)
            .show(ui, |ui| {
                color_row(ui, "Added", &mut t.diff.add_bg, b.diff.add_bg);
                color_row(ui, "Deleted", &mut t.diff.del_bg, b.diff.del_bg);
                color_row(ui, "Deleted line", &mut t.diff.del_line, b.diff.del_line);
            });
    }

    // ── Sequence view ────────────────────────────────────────────────────

    fn sequence_page(&mut self, ui: &mut Ui) {
        let s = &mut self.draft;
        ui.strong("Fonts");
        egui::Grid::new("set_fonts").num_columns(2).show(ui, |ui| {
            drag(
                ui,
                "Sequence letters",
                &mut s.font.sequence_size,
                6.0..=40.0,
            );
            drag(ui, "Feature labels", &mut s.font.label_size, 6.0..=40.0);
            drag(ui, "Ruler labels", &mut s.font.ruler_size, 6.0..=40.0);
            drag(ui, "Letter spacing", &mut s.font.letter_spacing, 0.0..=8.0);
        });
        ui.add_space(8.0);
        ui.strong("Spacing");
        egui::Grid::new("set_editor").num_columns(2).show(ui, |ui| {
            // The 5'/3' designators live in the left margin, flush against the
            // sequence, so it never closes up past their width.
            drag(
                ui,
                "Left margin (holds 5'/3')",
                &mut s.editor.left_margin,
                0.0..=200.0,
            );
            drag(ui, "Right margin", &mut s.editor.right_margin, 0.0..=200.0);
            drag(ui, "Ruler height", &mut s.editor.ruler_height, 6.0..=60.0);
            drag(
                ui,
                "Strand bar height",
                &mut s.editor.strand_bar_height,
                6.0..=80.0,
            );
            drag(ui, "Gap between lines", &mut s.editor.block_gap, 0.0..=80.0);
            drag(
                ui,
                "Gap between letters and rail",
                &mut s.editor.rail_gap,
                0.0..=30.0,
            );
            drag(
                ui,
                "Min. space above sequence",
                &mut s.editor.min_above_sequence,
                0.0..=120.0,
            );
            drag(ui, "Label padding", &mut s.editor.label_padding, 0.0..=20.0);
            drag(
                ui,
                "Min. feature row height",
                &mut s.editor.min_annot_row_height,
                8.0..=60.0,
            );
        });
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.label("Bases per line");
            let mut fit = s.editor.bases_per_line == 0;
            if ui
                .checkbox(&mut fit, "Fit to window")
                .on_hover_text("Wrap the sequence to the width of the window instead of a fixed number of bases")
                .changed()
            {
                s.editor.bases_per_line = if fit { 0 } else { 60 };
            }
            ui.add_enabled(
                !fit,
                egui::DragValue::new(&mut s.editor.bases_per_line)
                    .range(10..=1000)
                    .speed(1.0),
            );
        });
        ui.horizontal(|ui| {
            ui.label("Enzyme cut-site spacing");
            egui::ComboBox::from_id_salt("set_cut_spacing")
                .selected_text(s.editor.cut_site_spacing.label())
                .show_ui(ui, |ui| {
                    for t in crate::config::schema::CutSiteSpacing::ALL {
                        ui.selectable_value(&mut s.editor.cut_site_spacing, t, t.label());
                    }
                });
        });
        ui.horizontal(|ui| {
            ui.label("Space between feature and translation tracks");
            egui::ComboBox::from_id_salt("set_track_spacing")
                .selected_text(s.editor.track_spacing.label())
                .show_ui(ui, |ui| {
                    for t in crate::config::schema::TrackSpacing::ALL {
                        ui.selectable_value(&mut s.editor.track_spacing, t, t.label());
                    }
                });
        });
        ui.horizontal(|ui| {
            ui.label("Feature label wider than its bar");
            egui::ComboBox::from_id_salt("set_label_overflow")
                .selected_text(match s.editor.label_overflow {
                    LabelOverflow::Truncate => "Hide",
                    LabelOverflow::Ellipsis => "Ellipsis",
                    LabelOverflow::Extend => "Overflow",
                })
                .show_ui(ui, |ui| {
                    ui.selectable_value(
                        &mut s.editor.label_overflow,
                        LabelOverflow::Truncate,
                        "Hide",
                    );
                    ui.selectable_value(
                        &mut s.editor.label_overflow,
                        LabelOverflow::Ellipsis,
                        "Ellipsis",
                    );
                    ui.selectable_value(
                        &mut s.editor.label_overflow,
                        LabelOverflow::Extend,
                        "Overflow",
                    );
                });
        });
        ui.add_space(8.0);
        ui.strong("Translation (for newly opened views)");
        ui.checkbox(&mut s.translation.show_cds, "Show CDS translations");
        ui.checkbox(
            &mut s.translation.continue_to_stop,
            "Continue a CDS past its end to the next stop codon",
        );
        ui.checkbox(&mut s.translation.show_orfs, "Show All ORFs in new views")
            .on_hover_text("New views open with every open reading frame outlined");
        ui.horizontal(|ui| {
            ui.label("Shortest ORF shown (residues)");
            ui.add(egui::DragValue::new(&mut s.translation.min_orf_aa).range(1..=2000))
                .on_hover_text(
                    "Every ATG…stop is technically an ORF; a floor keeps the view readable",
                );
        });
        ui.horizontal(|ui| {
            ui.label("An ORF runs from");
            ui.radio_value(
                &mut s.translation.orf_stop_to_stop,
                false,
                "Start codon to stop",
            )
            .on_hover_text("Only stretches that begin at an ATG");
            ui.radio_value(&mut s.translation.orf_stop_to_stop, true, "Stop to stop")
                .on_hover_text("Every stretch between two stops, with or without a start codon");
        });
        ui.horizontal(|ui| {
            ui.label("Strands");
            ui.radio_value(&mut s.translation.orf_forward_only, false, "Both")
                .on_hover_text("Search the forward and the reverse strand");
            ui.radio_value(&mut s.translation.orf_forward_only, true, "Forward only")
                .on_hover_text("Search the forward strand only");
        });
        ui.weak("The Translations menu changes these per open view; Settings are what new views start with.");
        ui.add_space(6.0);
    }

    // ── Protein ──────────────────────────────────────────────────────────

    /// The Properties tab's calculation and display options (the `protein-properties`
    /// verb takes the same scale, pH and mass choices).
    fn protein_page(&mut self, ui: &mut Ui) {
        use seqforge_session::settings::{CompositionShow, ExtinctionShow};
        let p = &mut self.draft.protein.properties;
        ui.strong("Properties");
        ui.weak("What the Properties tab of a protein document calculates and shows.");
        ui.add_space(4.0);
        egui::Grid::new("set_protein_props")
            .num_columns(2)
            .spacing([12.0, 6.0])
            .show(ui, |ui| {
                ui.label("pK scale");
                egui::ComboBox::from_id_salt("set_pk_scale")
                    .selected_text(p.pk_scale.clone())
                    .show_ui(ui, |ui| {
                        for name in seqforge_bio::pk_scale_names() {
                            ui.selectable_value(&mut p.pk_scale, name.to_string(), name);
                        }
                    })
                    .response
                    .on_hover_text(
                        "The pK values of the ionisable groups, for the isoelectric point and the \
                         charge. Bjellqvist is the scale ExPASy uses",
                    );
                ui.end_row();
                ui.label("Charge at pH");
                ui.add(egui::DragValue::new(&mut p.ph).range(0.5..=14.0).speed(0.05).fixed_decimals(1))
                    .on_hover_text("The pH the net charge is reported at (the tab can change it too)");
                ui.end_row();
                ui.label("Molecular weight");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut p.monoisotopic, false, "Average")
                        .on_hover_text("Average residue masses (the usual choice)");
                    ui.radio_value(&mut p.monoisotopic, true, "Monoisotopic")
                        .on_hover_text("Monoisotopic residue masses, for mass spectrometry");
                });
                ui.end_row();
                ui.label("Extinction coefficient");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut p.extinction, ExtinctionShow::Both, "Both")
                        .on_hover_text("Cysteines reduced, then in disulfide bonds");
                    ui.radio_value(&mut p.extinction, ExtinctionShow::Reduced, "Reduced")
                        .on_hover_text("Every cysteine free: Trp and Tyr only");
                    ui.radio_value(&mut p.extinction, ExtinctionShow::Oxidised, "Disulfide-bonded")
                        .on_hover_text("Cysteines counted as cystines (62.5 each)");
                });
                ui.end_row();
                ui.label("Composition");
                ui.horizontal(|ui| {
                    ui.radio_value(&mut p.composition, CompositionShow::Both, "Number and percent")
                        .on_hover_text("Both columns for each amino acid");
                    ui.radio_value(&mut p.composition, CompositionShow::Number, "Number")
                        .on_hover_text("How many of each");
                    ui.radio_value(&mut p.composition, CompositionShow::Percent, "Percent")
                        .on_hover_text("The share of the protein");
                });
                ui.end_row();
            });
        ui.add_space(4.0);
        ui.checkbox(&mut p.show_names, "Amino-acid names")
            .on_hover_text("Show each amino acid's three-letter code and full name in the table");
        ui.checkbox(&mut p.show_selection, "Selection column")
            .on_hover_text("A second column for the properties of the selected stretch");
        ui.checkbox(&mut p.show_extra, "More properties")
            .on_hover_text(
                "Aliphatic index, instability index, GRAVY and the acidic / basic / charged / \
                 polar / hydrophobic residue counts",
            );
        ui.add_space(10.0);
        ui.strong("Antibody numbering");
        ui.weak("Numbers drawn over a protein's residues (Tools \u{2192} Antibody numbering, or the number and display verbs).");
        ui.add_space(4.0);
        let n = &mut self.draft.protein.numbering;
        // The same choices as Tools \u{2192} Antibody numbering: what is numbered, and the scheme.
        ui.label("New protein views start with");
        ui.indent("set_numbering_default", |ui| {
            let current = crate::viewer::NumberingMode::parse(&n.default_mode).unwrap_or_default();
            if let Some(mode) = crate::menus::numbering_choices(ui, current, true) {
                n.default_mode = mode.word().to_string();
            }
        });
        ui.checkbox(&mut n.show_regions, "Domain names")
            .on_hover_text("Name each domain above its numbers");
        ui.weak("The colors of the numbers and bars are under Appearance \u{2192} Amino acids.");
        ui.add_space(4.0);
        if ui
            .button("Reset properties to defaults")
            .on_hover_text("Bjellqvist scale, pH 7.0, average masses, everything shown")
            .clicked()
        {
            *p = Default::default();
            self.draft.protein.numbering = Default::default();
        }
    }

    // ── Minimap ──────────────────────────────────────────────────────────

    fn minimap_page(&mut self, ui: &mut Ui) {
        let m = &mut self.draft.minimap;
        egui::Grid::new("set_minimap")
            .num_columns(2)
            .show(ui, |ui| {
                drag(ui, "Spine stroke", &mut m.spine_stroke, 0.5..=12.0);
                drag(
                    ui,
                    "Feature arc width",
                    &mut m.feature_arc_width,
                    1.0..=24.0,
                );
                drag(ui, "Selected border", &mut m.selected_border, 0.0..=8.0);
                drag(
                    ui,
                    "Cursor tick length",
                    &mut m.cursor_tick_length,
                    2.0..=30.0,
                );
                drag(ui, "Min. arc (degrees)", &mut m.min_arc_degrees, 0.0..=20.0);
                drag(ui, "Min. bar width", &mut m.min_bar_width, 0.5..=12.0);
                drag(
                    ui,
                    "Linear spine height",
                    &mut m.linear_spine_height,
                    2.0..=30.0,
                );
                drag(
                    ui,
                    "Linear feature row height",
                    &mut m.linear_feature_row_height,
                    2.0..=30.0,
                );
                drag(
                    ui,
                    "Spine–feature gap",
                    &mut m.spine_feature_gap,
                    0.0..=20.0,
                );
            });
    }

    // ── Alignment ────────────────────────────────────────────────────────

    /// Defaults for new alignments. An open alignment keeps its own display and
    /// consensus settings; these seed new ones (and what **Reset** returns to).
    fn peptide_page(&mut self, ui: &mut Ui) {
        let p = &mut self.draft.peptide;
        ui.weak("The peptide editor (File, New, Peptide). Its colors are in Appearance, Peptides; its residue and group tables in Tools, Peptide library.");
        ui.add_space(6.0);
        egui::Grid::new("set_peptide_grid").num_columns(2).spacing([12.0, 6.0]).show(ui, |ui| {
            ui.label("Font size");
            ui.add(egui::DragValue::new(&mut p.font_size).range(8.0..=40.0).speed(0.25).suffix(" pt"))
                .on_hover_text("Size of the letters in the peptide's picture and of the notation text under it (the picture scales with it)");
            ui.end_row();
            ui.label("Charge at pH");
            ui.add(egui::DragValue::new(&mut p.ph).range(0.0..=14.0).speed(0.05).fixed_decimals(1))
                .on_hover_text("The pH the Properties pane works the net charge out at (the pI does not depend on it)");
            ui.end_row();
            ui.label("Wrap");
            ui.checkbox(&mut p.wrap, "Wrap to the width of the pane")
                .on_hover_text("Peptides start wrapped: the chain snakes down the pane. Off, it runs out to the right. The button at the top right of a peptide changes that one tab.");
            ui.end_row();
        });
        ui.add_space(8.0);
        if ui.button("Reset").on_hover_text("Back to the shipped size, pH and wrapping").clicked() {
            *p = Default::default();
        }
    }

    fn alignment_page(&mut self, ui: &mut Ui) {
        let fresh_open = self.fresh_open();
        let serial = self.serial;
        let a = &mut self.draft.alignment;
        egui::CollapsingHeader::new("Scores")
            .id_salt(("set_aln_scores", serial))
            .open(fresh_open)
            .show(ui, |ui| {
                egui::Grid::new("set_aln_scores_grid")
                    .num_columns(2)
                    .show(ui, |ui| {
                        ui.label("Match");
                        ui.add(egui::DragValue::new(&mut a.match_score).range(1..=100))
                            .on_hover_text("Score for two identical bases");
                        ui.end_row();
                        ui.label("Mismatch");
                        ui.add(egui::DragValue::new(&mut a.mismatch).range(-100..=0))
                            .on_hover_text("Score for two different bases (zero or negative)");
                        ui.end_row();
                        ui.label("Gap open");
                        ui.add(egui::DragValue::new(&mut a.gap_open).range(-100..=0))
                            .on_hover_text("Cost of starting a gap");
                        ui.end_row();
                        ui.label("Gap extend");
                        ui.add(egui::DragValue::new(&mut a.gap_extend).range(-100..=0))
                            .on_hover_text("Cost of each gap column");
                        ui.end_row();
                        ui.label("Protein matrix");
                        let cur = seqforge_bio::SubMatrix::parse(&a.protein_matrix)
                            .filter(|m| m.molecule().is_protein())
                            .unwrap_or(seqforge_bio::SubMatrix::Blosum62);
                        egui::ComboBox::from_id_salt("set_aln_matrix")
                            .selected_text(
                                seqforge_bio::SubMatrix::PROTEIN
                                    .iter()
                                    .find(|(m, _)| *m == cur)
                                    .map_or("BLOSUM62", |(_, n)| n),
                            )
                            .show_ui(ui, |ui| {
                                for (m, name) in seqforge_bio::SubMatrix::PROTEIN {
                                    if ui.selectable_label(m == cur, name).clicked() {
                                        a.protein_matrix = m.word().to_string();
                                    }
                                }
                            })
                            .response
                            .on_hover_text("How amino-acid pairs score in a protein alignment");
                        ui.end_row();
                        ui.label("Protein gap open");
                        ui.add(egui::DragValue::new(&mut a.protein_gap_open).range(-100..=0))
                            .on_hover_text("Cost of starting a gap in a protein alignment");
                        ui.end_row();
                        ui.label("Protein gap extend");
                        ui.add(egui::DragValue::new(&mut a.protein_gap_extend).range(-100..=0))
                            .on_hover_text("Cost of each gap column in a protein alignment");
                        ui.end_row();
                        ui.label("Refinement rounds");
                        ui.add(egui::DragValue::new(&mut a.refine_rounds).range(0..=20))
                            .on_hover_text("Rounds of realigning each sequence against the rest (multiple alignments); 0 = off");
                        ui.end_row();
                    });
                ui.checkbox(&mut a.free_end_gaps, "End gaps are free")
                    .on_hover_text("A shorter sequence, or one that starts later, is not charged for the part it lacks");
                ui.horizontal(|ui| {
                    ui.label("Pairing");
                    let current = seqforge_bio::AlignMode::parse(&a.mode).unwrap_or(seqforge_bio::AlignMode::Auto);
                    for (mode, label, tip) in [
                        (
                            seqforge_bio::AlignMode::Auto,
                            "Automatic",
                            "Pairwise and to-reference alignments choose from the lengths: global when the sequences are alike in length (whole plasmids), local when one is much shorter",
                        ),
                        (
                            seqforge_bio::AlignMode::Global,
                            "Global",
                            "Pairwise and to-reference alignments go end to end",
                        ),
                        (
                            seqforge_bio::AlignMode::Local,
                            "Local",
                            "Pairwise and to-reference alignments find only the best-matching stretch",
                        ),
                    ] {
                        if ui.selectable_label(current == mode, label).on_hover_text(tip).clicked() {
                            a.mode = mode.word().into();
                        }
                    }
                });
            });
        egui::CollapsingHeader::new("Consensus")
            .id_salt(("set_aln_consensus", serial))
            .open(fresh_open)
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    ui.label("Threshold");
                    ui.add(
                        egui::DragValue::new(&mut a.consensus_threshold)
                            .range(0.05..=1.0)
                            .speed(0.01)
                            .fixed_decimals(2),
                    )
                    .on_hover_text("The share of sequences with a base in a column that a base needs for the consensus to call it (0.5 = simple majority)");
                });
                ui.checkbox(&mut a.consensus_ambiguity, "IUPAC ambiguity codes")
                    .on_hover_text("Where no base reaches the threshold, write R, Y, N\u{2026} (off: N)");
            });
        egui::CollapsingHeader::new("Display")
            .id_salt(("set_aln_display", serial))
            .open(fresh_open)
            .show(ui, |ui| {
                ui.horizontal(|ui| {
                    let mut fit = a.columns_per_line == 0;
                    if ui
                        .checkbox(&mut fit, "Fit lines to window")
                        .on_hover_text("New alignments make each block as wide as the window allows")
                        .changed()
                    {
                        a.columns_per_line = if fit { 0 } else { 60 };
                    }
                    // Fitting is 0, which the drag value cannot show: it edits a copy.
                    ui.add_enabled_ui(!fit, |ui| {
                        let mut n = a.columns_per_line.max(10);
                        if ui
                            .add(egui::DragValue::new(&mut n).range(10..=1000).suffix(" columns"))
                            .on_hover_text("Alignment columns in one block (10\u{2013}1000)")
                            .changed()
                        {
                            a.columns_per_line = n;
                        }
                    });
                });
                for (on, label, tip) in [
                    (&mut a.show_names, "Names", "Show each sequence's name"),
                    (
                        &mut a.show_ruler,
                        "Ruler",
                        "Column numbers above each block",
                    ),
                    (
                        &mut a.show_numbers,
                        "Position numbers",
                        "Where in its sequence each row stands at the end of the block",
                    ),
                    (
                        &mut a.show_match_line,
                        "Match symbols",
                        "The line of match / similar / mismatch symbols",
                    ),
                    (
                        &mut a.show_consensus,
                        "Consensus row",
                        "The consensus under the rows",
                    ),
                    (
                        &mut a.colour_bases,
                        "Color bases",
                        "Color each base like the sequence view",
                    ),
                    (
                        &mut a.shade_conservation,
                        "Shade by conservation",
                        "Tint each column by how many sequences agree",
                    ),
                    (
                        &mut a.dots_for_matches,
                        "Dots for matches",
                        "Draw a base identical to the reference (or first row) as a dot",
                    ),
                ] {
                    ui.checkbox(on, label).on_hover_text(tip);
                }
                egui::Grid::new("set_aln_symbols")
                    .num_columns(2)
                    .show(ui, |ui| {
                        for (sym, label, tip) in [
                            (
                                &mut a.match_symbol,
                                "Match symbol",
                                "Marks an identical column",
                            ),
                            (
                                &mut a.similar_symbol,
                                "Similar symbol",
                                "Marks a transition (A\u{2194}G, C\u{2194}T) or an N",
                            ),
                            (
                                &mut a.mismatch_symbol,
                                "Mismatch symbol",
                                "Marks a transversion",
                            ),
                            (
                                &mut a.gap_symbol,
                                "Gap symbol",
                                "How a gap is drawn in the rows",
                            ),
                            (
                                &mut a.conserved_symbol,
                                "Conserved symbol",
                                "Marks a column where every sequence agrees",
                            ),
                            (
                                &mut a.dot_symbol,
                                "Dot symbol",
                                "What a match is drawn as with \"Dots for matches\"",
                            ),
                        ] {
                            ui.label(label);
                            ui.add(
                                egui::TextEdit::singleline(sym)
                                    .desired_width(40.0)
                                    .char_limit(5),
                            )
                            .on_hover_text(format!(
                                "{tip}. One character, or the word space for a blank."
                            ));
                            ui.end_row();
                        }
                    });
            });
        ui.add_space(6.0);
        if ui
            .button("Reset alignment settings")
            .on_hover_text(
                "Put every alignment setting back to its built-in value (applied with Apply)",
            )
            .clicked()
        {
            self.draft.alignment = seqforge_session::settings::AlignmentSettings::default();
        }
        ui.weak("These seed new alignments; an open alignment keeps its own display settings (its pane has a Reset).");
    }

    // ── Behavior ─────────────────────────────────────────────────────────

    fn behavior_page(&mut self, ui: &mut Ui) {
        let s = &mut self.draft;
        ui.checkbox(
            &mut s.inspector.follow_selection,
            "Inspector follows the selection (switches tab to the selected object)",
        )
        .on_hover_text("Selecting a feature, primer or cut site on the sequence switches the Inspector to its tab");
        ui.add_space(8.0);
        ui.horizontal(|ui| {
            ui.label("Terminal shell");
            ui.add(
                egui::TextEdit::singleline(&mut s.terminal.shell)
                    .hint_text("blank = system default")
                    .desired_width(220.0),
            );
        });
        ui.weak("A shell change takes effect after restarting SeqForge.");
    }

    // ── Benchling ────────────────────────────────────────────────────────

    /// The tenant and API key behind File → Open from Benchling (`config-set benchling.tenant`
    /// and `benchling.api_key`). They are saved in this computer's `settings.toml` only.
    fn benchling_page(&mut self, ui: &mut Ui) {
        let b = &mut self.draft.benchling;
        egui::Grid::new("benchling_settings").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            ui.label("Tenant");
            ui.add(
                egui::TextEdit::singleline(&mut b.tenant)
                    .hint_text("acme  (for acme.benchling.com)")
                    .desired_width(260.0),
            )
            .on_hover_text("Your Benchling tenant: the name before .benchling.com (the full host name or a URL also works)");
            ui.end_row();
            ui.label("API key");
            ui.add(
                egui::TextEdit::singleline(&mut b.api_key)
                    .password(true)
                    .hint_text("sk_\u{2026}")
                    .desired_width(260.0),
            )
            .on_hover_text("An API key from Benchling (Profile \u{2192} Settings \u{2192} API keys); it needs read access to the sequences");
            ui.end_row();
        });
        ui.add_space(6.0);
        ui.weak("Saved only in settings.toml on this computer; themes never carry it, and config-list shows it as (set).");
    }

    // ── Keyboard ─────────────────────────────────────────────────────────

    /// Every command with its shortcut. Changing one is the `keybinding-set` verb (and removing
    /// it, `keybinding-reset`); the menus and the keyboard follow at once.
    fn keyboard_page(&mut self, ui: &mut Ui, cmds: &mut Vec<AppCommand>) {
        use seqforge_core::ViewerRequest;
        let now = ui.input(|i| i.time);
        if now - self.key_rows_at > 0.4 {
            let overrides = seqforge_session::keybindings::load(&config::paths::keybindings_path())
                .map(|l| l.overrides)
                .unwrap_or_default();
            self.key_rows = seqforge_session::keybindings::list(&overrides);
            self.key_rows_at = now;
        }
        // A key combination being recorded.
        if let Some(id) = self.capturing.clone() {
            let events = ui.input(|i| i.events.clone());
            for ev in events {
                let egui::Event::Key { key, pressed: true, modifiers, .. } = ev else { continue };
                if key == egui::Key::Escape && modifiers == egui::Modifiers::NONE {
                    self.capturing = None;
                } else if let Some(chord) = config::keybindings::chord_string(modifiers, key) {
                    cmds.push(AppCommand::Viewer(ViewerRequest::KeybindingSet { id: id.clone(), chord }));
                    self.capturing = None;
                    self.key_rows_at = f64::NEG_INFINITY;
                }
            }
            ui.ctx().request_repaint();
        }
        ui.horizontal(|ui| {
            if ui
                .button("Reset all")
                .on_hover_text("Put every shortcut back to the one it comes with (keybinding-reset)")
                .clicked()
            {
                cmds.push(AppCommand::Viewer(ViewerRequest::KeybindingReset { id: None }));
                self.key_rows_at = f64::NEG_INFINITY;
            }
            ui.weak("Changes apply at once. A command with no shortcut shows none in the menus.");
        });
        ui.add_space(4.0);
        let capturing = self.capturing.clone();
        let mut start = None;
        egui::Grid::new("keyboard_rows").num_columns(3).spacing([14.0, 5.0]).striped(true).show(ui, |ui| {
            for row in &self.key_rows {
                ui.label(&row.label);
                let shown = row
                    .chord
                    .as_deref()
                    .and_then(config::keybindings::parse_chord)
                    .map(|(m, k)| crate::keymap::shortcut_text(m, k));
                if capturing.as_deref() == Some(row.id.as_str()) {
                    ui.colored_label(ui.visuals().warn_fg_color, "press the new keys\u{2026} (Esc cancels)");
                } else {
                    let text = shown.unwrap_or_else(|| "\u{2014}".to_string());
                    let label = egui::RichText::new(text).monospace();
                    ui.label(if row.chord.is_some() { label.strong() } else { label.weak() });
                }
                ui.horizontal(|ui| {
                    if row.fixed {
                        ui.weak("fixed");
                        return;
                    }
                    if ui
                        .small_button("Change")
                        .on_hover_text("Press the new key combination for this command")
                        .clicked()
                    {
                        start = Some(row.id.clone());
                    }
                    if ui
                        .add_enabled(row.chord.is_some(), egui::Button::new("Remove").small())
                        .on_hover_text("Take the shortcut away; the menu then shows none")
                        .clicked()
                    {
                        cmds.push(AppCommand::Viewer(ViewerRequest::KeybindingSet { id: row.id.clone(), chord: "none".into() }));
                        self.key_rows_at = f64::NEG_INFINITY;
                    }
                    if ui
                        .add_enabled(row.custom, egui::Button::new("Reset").small())
                        .on_hover_text("Back to the shortcut this command comes with")
                        .clicked()
                    {
                        cmds.push(AppCommand::Viewer(ViewerRequest::KeybindingReset { id: Some(row.id.clone()) }));
                        self.key_rows_at = f64::NEG_INFINITY;
                    }
                });
                ui.end_row();
            }
        });
        if start.is_some() {
            self.capturing = start;
        }
        ui.add_space(6.0);
        ui.weak("Copy, Cut, Paste, Undo, Redo and Select All are fixed. cmd is Ctrl on Windows and Linux and Command on a Mac.");
    }

    // ── Files & keys ─────────────────────────────────────────────────────

    /// Every CSV table with its own Restore Defaults; the click asks first (see `confirm_restore`).
    fn data_tables_page(&mut self, ui: &mut Ui) {
        ui.label("The tables behind the settings dialogs are plain CSV files in the data folder, and every row can be edited or removed. Any one can be put back to the program's own version here.");
        ui.add_space(6.0);
        egui::Grid::new("data_tables").num_columns(3).spacing([14.0, 6.0]).show(ui, |ui| {
            for which in seqforge_session::config_csv::ConfigCsv::ALL {
                ui.label(which.title());
                ui.weak(which.file_name());
                if ui
                    .button("Restore Defaults\u{2026}")
                    .on_hover_text("Rewrite this one file from the program's built-in defaults (asks first)")
                    .clicked()
                {
                    self.restore_pending = Some(which);
                }
                ui.end_row();
            }
        });
    }

    /// The warning before a table is restored; Restore sends the `config-csv-restore` verb.
    fn confirm_restore(&mut self, ctx: &egui::Context, cmds: &mut Vec<AppCommand>) {
        let Some(which) = self.restore_pending else { return };
        let (mut restore, mut cancel) = (false, false);
        crate::modal::window(ctx, "Restore Defaults")
            .collapsible(false)
            .resizable(false)
            .anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0])
            .show(ctx, |ui| {
                ui.set_max_width(400.0);
                ui.label(format!("Restore {} ({}) to the program's defaults?", which.title(), which.file_name()));
                ui.add_space(4.0);
                ui.label("Every change and addition you made in this file will be lost, and rows you deleted come back. The file is rewritten from the program and this cannot be undone.");
                ui.add_space(8.0);
                ui.horizontal(|ui| {
                    let danger = ui.visuals().error_fg_color;
                    if ui
                        .add(egui::Button::new(egui::RichText::new("Restore").color(danger)))
                        .on_hover_text("Overwrite this file with the program's defaults")
                        .clicked()
                    {
                        restore = true;
                    }
                    if ui.button("Cancel").on_hover_text("Leave the file as it is").clicked() {
                        cancel = true;
                    }
                });
            });
        if restore {
            cmds.push(AppCommand::Viewer(ViewerRequest::ConfigCsvRestore { table: which.title().to_string() }));
        }
        if restore || cancel || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
            self.restore_pending = None;
        }
    }

    fn files_page(ui: &mut Ui, cmds: &mut Vec<AppCommand>) {
        ui.label("Keyboard shortcuts are changed on the Keyboard page; they are saved in a keybindings file.");
        ui.horizontal(|ui| {
            if ui.button("Open keybindings file").clicked() {
                cmds.push(AppCommand::OpenKeybindingsFile);
            }
            if ui
                .button("Reload from disk")
                .on_hover_text("Re-read settings, themes and keybindings")
                .clicked()
            {
                cmds.push(AppCommand::ReloadConfig);
            }
        });
        ui.add_space(8.0);
        ui.weak("Enzyme sets: Enzymes \u{2192} Manage Enzyme Sets\u{2026}");
        ui.add_space(4.0);
        if ui
            .button("Open config folder")
            .on_hover_text("Show the folder holding settings, themes and libraries")
            .clicked()
        {
            cmds.push(AppCommand::OpenConfigDir);
        }
    }
}

/// The interface color rows: panels, dialogs, fields, buttons, borders, text.
/// Each swatch shows the color you are seeing (the light/dark base style's, until
/// one is picked).
fn interface_rows(ui: &mut Ui, t: &mut Theme) {
    let base = config::theme::base_visuals(ui.ctx().theme() == egui::Theme::Light);
    let i = &mut t.interface;
    let rows: [(&str, &str, &mut Option<HexColor>, egui::Color32); 10] = [
        (
            "Panels & window background",
            "Side panels, the menu bar and the status bar",
            &mut i.panel,
            base.panel_fill,
        ),
        (
            "Dialogs & menus",
            "Dialog windows and popup menus",
            &mut i.window,
            base.window_fill,
        ),
        (
            "Text fields & wells",
            "Text boxes, drop-downs and the area tables sit in",
            &mut i.input,
            base.extreme_bg_color,
        ),
        (
            "Table stripes",
            "The alternate shade of table rows",
            &mut i.stripe,
            base.faint_bg_color,
        ),
        (
            "Buttons",
            "Buttons at rest",
            &mut i.button,
            base.widgets.inactive.bg_fill,
        ),
        (
            "Buttons (hover)",
            "Buttons under the pointer",
            &mut i.button_hover,
            base.widgets.hovered.bg_fill,
        ),
        (
            "Buttons (pressed)",
            "Buttons being pressed, and the button of an open menu",
            &mut i.button_active,
            base.widgets.active.bg_fill,
        ),
        (
            "Borders & separators",
            "Frame outlines and the lines between panels",
            &mut i.border,
            base.widgets.noninteractive.bg_stroke.color,
        ),
        (
            "Text",
            "All interface text. Gray (weak) text follows it",
            &mut i.text,
            base.widgets.noninteractive.fg_stroke.color,
        ),
        (
            "Accent (selected, links)",
            "Selected rows and text, hyperlinks",
            &mut i.accent,
            base.selection.bg_fill,
        ),
    ];
    for (label, hint, slot, fallback) in rows {
        opt_color_row(ui, label, hint, slot, fallback);
    }
}

/// `[colour swatch]  label  [↺ reset]` for a color that is optional — laid out
/// exactly like [`color_row`]. Until you pick one the swatch shows `fallback`, the
/// color you are already seeing (what the setting follows or defaults to);
/// picking sets it, and the reset arrow (shown only while it is set) goes back to
/// following the default.
fn opt_color_row(
    ui: &mut Ui,
    label: &str,
    hint: &str,
    value: &mut Option<HexColor>,
    fallback: egui::Color32,
) {
    ui.horizontal(|ui| {
        let mut shown = value.map_or(fallback, |c| c.0);
        if crate::color_input::color_edit(
            ui,
            &mut shown,
            egui::color_picker::Alpha::BlendOrAdditive,
        )
        .changed()
        {
            *value = Some(HexColor(shown));
        }
        ui.label(label).on_hover_text(hint);
        if value.is_some() {
            if ui
                .small_button("\u{21BA}")
                .on_hover_text("Reset to default")
                .clicked()
            {
                *value = None;
            }
        } else {
            ui.weak("(default)");
        }
    });
}

/// Settings → Appearance → Amino acids: the scheme drop-down, then the colors
/// that scheme uses (a fixed RasMol note, one picker per category, or one per amino
/// acid), and a preview of the twenty residues.
fn protein_colour_editor(ui: &mut Ui, p: &mut seqforge_session::settings::ProteinSettings) {
    use crate::viewer::residue::{
        three_letter, ResiduePalette, ResidueScheme as Scheme, AMINO_ACIDS,
    };
    let current = Scheme::parse(&p.colour_scheme);
    ui.horizontal(|ui| {
        ui.label("Protein colors");
        egui::ComboBox::from_id_salt("set_protein_scheme")
            .selected_text(
                Scheme::ALL
                    .iter()
                    .find(|(k, _)| *k == current)
                    .map_or("Default (by category)", |(_, n)| n),
            )
            .show_ui(ui, |ui| {
                for (scheme, name) in Scheme::ALL {
                    if ui.selectable_label(scheme == current, name).clicked() {
                        p.colour_scheme = scheme.word().to_string();
                    }
                }
            })
            .response
            .on_hover_text(
                "How the letters of a protein are colored. The colors offered below depend                  on the scheme",
            );
    });
    let dark = ui.visuals().dark_mode;
    let c = &mut p.colours;
    // `(label, hover text, color)` rows for the picked scheme. A color that suits the
    // theme until one is chosen is a `Themed` slot: shown as what it resolves to, and
    // stored only once edited.
    use seqforge_session::settings::{ProteinColours, Rgb};
    enum Slot<'a> {
        Fixed(&'a mut Rgb),
        Themed(&'a mut Option<Rgb>, Rgb),
    }
    let blank = ProteinColours::blank(dark);
    let single_default = ProteinColours::default()
        .single_rgb(dark);
    let rows: Vec<(&str, &str, Slot)> = match current {
        Scheme::Single => vec![(
            "Color",
            "Every residue",
            Slot::Themed(&mut c.single, single_default),
        )],
        Scheme::Default => vec![
            ("Uncharged", "A V L I M G P", Slot::Fixed(&mut c.uncharged)),
            ("Aromatic", "F W Y", Slot::Fixed(&mut c.aromatic)),
            ("Polar", "S T N Q C", Slot::Fixed(&mut c.polar_uncharged)),
            ("Positively charged", "K R H", Slot::Fixed(&mut c.positive)),
            ("Negatively charged", "D E", Slot::Fixed(&mut c.negative)),
        ],
        Scheme::Polar => vec![
            ("Polar", "R N D Q E H K S T Y C", Slot::Fixed(&mut c.polar)),
            ("Nonpolar", "A G I L M F P W V", Slot::Themed(&mut c.nonpolar, blank)),
        ],
        Scheme::Hydrophobic => vec![
            ("Hydrophobic", "A V L I M F W C", Slot::Fixed(&mut c.hydrophobic)),
            ("Hydrophilic", "Every other residue", Slot::Themed(&mut c.hydrophilic, blank)),
        ],
        Scheme::Charged => vec![
            ("Charged", "K R H D E", Slot::Fixed(&mut c.charged)),
            ("Uncharged", "Every other residue", Slot::Themed(&mut c.neutral, blank)),
        ],
        Scheme::PosNeg => vec![
            ("Positive", "K R H", Slot::Fixed(&mut c.positive)),
            ("Negative", "D E", Slot::Fixed(&mut c.negative)),
            ("Uncharged", "Every other residue", Slot::Themed(&mut c.neutral, blank)),
        ],
        Scheme::RasMol | Scheme::Residue => Vec::new(),
    };
    ui.indent("protein_colour_rows", |ui| {
        for (label, hover, slot) in rows {
            ui.horizontal(|ui| {
                match slot {
                    Slot::Fixed(rgb) => {
                        crate::color_input::color_edit_rgb(ui, rgb).on_hover_text(hover);
                    }
                    Slot::Themed(value, default) => {
                        let mut rgb = value.unwrap_or(default);
                        if crate::color_input::color_edit_rgb(ui, &mut rgb)
                            .on_hover_text(hover)
                            .changed()
                        {
                            *value = Some(rgb);
                        }
                    }
                }
                ui.label(label);
            });
        }
    });
    ui.indent("protein_colour_extra", |ui| {
        match current {
            Scheme::RasMol => {
                ui.weak("The RasMol amino-acid colors; these are fixed.");
            }
            Scheme::Residue => {
                let fallback = c.category_residues();
                egui::Grid::new("protein_residue_colours")
                    .num_columns(4)
                    .show(ui, |ui| {
                        for (i, &aa) in AMINO_ACIDS.iter().enumerate() {
                            let key = (aa as char).to_string();
                            let mut rgb = c
                                .residues
                                .get(&key)
                                .or_else(|| fallback.get(&key))
                                .copied()
                                .unwrap_or(c.other);
                            ui.horizontal(|ui| {
                                crate::color_input::color_edit_rgb(ui, &mut rgb)
                                    .on_hover_text(three_letter(aa));
                                ui.label(format!("{} {}", aa as char, three_letter(aa)));
                            });
                            c.residues.insert(key, rgb);
                            if i % 4 == 3 {
                                ui.end_row();
                            }
                        }
                    });
                ui.horizontal(|ui| {
                    crate::color_input::color_edit_rgb(ui, &mut c.other)
                        .on_hover_text("B, Z, J, X, U, O and any other letter");
                    ui.label("Other");
                });
            }
            _ => {}
        }
        if ui
            .small_button("Reset protein colors")
            .on_hover_text("Put every protein color back to its built-in value")
            .clicked()
        {
            *c = Default::default();
        }
    });
    // A preview of the twenty amino acids in the colors as set.
    let palette = ResiduePalette::new(
        p,
        egui::Color32::RED,
        ui.visuals().weak_text_color(),
        dark,
    );
    ui.horizontal(|ui| {
        ui.spacing_mut().item_spacing.x = 1.0;
        for &aa in AMINO_ACIDS {
            ui.label(
                egui::RichText::new((aa as char).to_string())
                    .monospace()
                    .strong()
                    .color(palette.colour(aa)),
            );
        }
    });
}

/// `label  [colour swatch]  [↺ reset]` — the reset arrow appears only when the
/// color differs from the built-in.
fn color_row(ui: &mut Ui, label: &str, c: &mut HexColor, default: HexColor) {
    ui.horizontal(|ui| {
        crate::color_input::color_edit(ui, &mut c.0, egui::color_picker::Alpha::BlendOrAdditive);
        ui.label(label);
        if c.0 != default.0
            && ui
                .small_button("\u{21BA}")
                .on_hover_text("Reset to built-in")
                .clicked()
        {
            *c = default;
        }
    });
}

/// One `label | drag-value` grid row.
fn drag(ui: &mut Ui, label: &str, v: &mut f32, range: std::ops::RangeInclusive<f32>) {
    ui.label(label);
    ui.add(egui::DragValue::new(v).range(range).speed(0.25));
    ui.end_row();
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::Color32;

    fn dialog() -> SettingsDialog {
        SettingsDialog::new(&config::Config::default())
    }

    /// Editing one file's look keeps only what differs from the app, and "reset to app defaults"
    /// leaves nothing.
    #[test]
    fn a_files_look_is_the_difference_from_the_app() {
        let app = config::Config::default();
        let mut d = SettingsDialog::for_file(&app, &app, LookTarget::Peptide(1), "pep".into());
        assert_eq!(d.pages().iter().map(|(p, _)| *p).collect::<Vec<_>>(), [Page::Appearance, Page::SequenceView, Page::Minimap, Page::Peptide]);
        assert_eq!(d.file_look(), None, "unchanged: no look");
        d.draft.font.sequence_size += 3.0;
        let text = d.file_look().expect("a changed size is a look");
        let look = seqforge_session::look::parse(&text).unwrap();
        let keys: Vec<_> = seqforge_session::look::entries(&look).into_iter().map(|e| e.key).collect();
        assert_eq!(keys, ["font.sequence_size"], "only the changed key");
        d.reset_to_app();
        assert_eq!(d.file_look(), None);
        // A sequence has no peptide page.
        let s = SettingsDialog::for_file(&app, &app, LookTarget::View(seqforge_core::ViewId(1)), "s".into());
        assert!(!s.pages().iter().any(|(p, _)| *p == Page::Peptide));
    }

    /// The Keyboard page draws, and a chord typed while it is recording becomes the
    /// `keybinding-set` verb for the command being changed.
    #[test]
    fn recording_a_chord_on_the_keyboard_page_asks_for_the_keybinding_verb() {
        use seqforge_core::ViewerRequest;
        let mut d = dialog().at_page(Page::Keyboard);
        let ctx = egui::Context::default();
        let mut cmds = Vec::new();
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            d.show(ctx, &mut cmds);
        });
        assert!(d.key_rows.iter().any(|r| r.id == "find"), "the commands are listed");
        d.capturing = Some("find".into());
        assert!(d.is_capturing_key());
        let mods = egui::Modifiers::ALT;
        let raw = egui::RawInput {
            modifiers: mods,
            events: vec![egui::Event::Key {
                key: egui::Key::J,
                physical_key: None,
                pressed: true,
                repeat: false,
                modifiers: mods,
            }],
            ..Default::default()
        };
        let _ = ctx.run(raw, |ctx| {
            d.show(ctx, &mut cmds);
        });
        assert!(
            cmds.iter().any(|c| matches!(
                c,
                AppCommand::Viewer(ViewerRequest::KeybindingSet { id, chord }) if id == "find" && chord == "alt+j"
            )),
            "{cmds:?}"
        );
        assert!(!d.is_capturing_key(), "recording ends with the chord");
    }

    #[test]
    fn fresh_dialog_has_no_pending_changes() {
        assert!(!dialog().dirty());
    }

    #[test]
    fn editing_a_setting_or_a_colour_marks_dirty_and_apply_resets_it() {
        let mut d = dialog();
        d.draft.font.sequence_size += 1.0;
        assert!(d.dirty());
        let a = d.take_apply();
        assert!(!d.dirty(), "apply makes the draft the new baseline");
        assert!(a.themes.is_empty(), "no color was touched");

        let name = d.draft.theme.clone();
        d.themes.get_mut(&name).unwrap().draft.bases.a = HexColor(Color32::RED);
        assert!(d.dirty());
        let a = d.take_apply();
        assert_eq!(a.themes.len(), 1);
        assert_eq!(a.themes[0].0, name);
        assert!(!d.dirty());
    }

    #[test]
    fn theme_toml_round_trips_a_colour_edit() {
        let mut t = Theme::builtin("default-dark");
        t.bases.a = HexColor(Color32::from_rgb(1, 2, 3));
        t.translation.text = Some(HexColor(Color32::from_rgb(9, 8, 7)));
        let back: Theme = toml::from_str(&t.to_toml()).expect("saved theme re-parses");
        assert_eq!(back.bases.a.0, Color32::from_rgb(1, 2, 3));
        assert_eq!(
            back.translation.text.map(|c| c.0),
            Some(Color32::from_rgb(9, 8, 7))
        );
        // Untouched builtins re-serialize identically (the "equals built-in →
        // delete the override file" check relies on this).
        let b = Theme::builtin("default-light");
        let again: Theme = toml::from_str(&b.to_toml()).unwrap();
        assert_eq!(again.to_toml(), b.to_toml());
    }

    #[test]
    fn settings_round_trip_through_toml() {
        let mut s = Settings::default();
        s.font.label_size = 15.0;
        s.translation.continue_to_stop = false;
        s.terminal.shell = "pwsh".into();
        let body = toml::to_string_pretty(&s).unwrap();
        let back: Settings = toml::from_str(&body).expect("saved settings re-parse");
        assert_eq!(settings_toml(&back), settings_toml(&s));
    }

    #[test]
    fn a_theme_carrying_a_look_round_trips_and_follows_the_draft() {
        let mut d = dialog();
        let name = d.draft.theme.clone();
        // Opt the theme in: it takes the current view settings.
        let view = d.draft.view();
        d.themes.get_mut(&name).unwrap().draft.view = Some(view);
        assert!(d.dirty(), "carrying a look is a change to the theme");
        // Editing a view setting now edits the theme too.
        d.draft.font.sequence_size = 21.0;
        let a = d.take_apply();
        let (_, theme) = &a.themes[0];
        assert_eq!(theme.view.as_ref().unwrap().font.sequence_size, 21.0);
        let back: Theme = toml::from_str(&theme.to_toml()).expect("re-parses");
        assert_eq!(back.view.unwrap().font.sequence_size, 21.0);
        assert!(!d.dirty());
    }

    #[test]
    fn a_theme_without_a_look_leaves_the_view_settings_alone() {
        let mut d = dialog();
        d.draft.font.sequence_size = 21.0;
        d.sync_view();
        let name = d.draft.theme.clone();
        assert!(d.themes[&name].draft.view.is_none());
        let a = d.take_apply();
        assert!(a.themes.is_empty());
        assert_eq!(a.settings.font.sequence_size, 21.0);
    }

    /// Text painted by one frame of the dialog.
    fn dialog_text(d: &mut SettingsDialog, ctx: &egui::Context, t: f64) -> String {
        fn walk(shape: &egui::Shape, out: &mut String) {
            match shape {
                egui::Shape::Text(t) => {
                    out.push_str(t.galley.text());
                    out.push('\n');
                }
                egui::Shape::Vec(v) => v.iter().for_each(|s| walk(s, out)),
                _ => {}
            }
        }
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(
                egui::Pos2::ZERO,
                egui::vec2(1200.0, 900.0),
            )),
            time: Some(t),
            ..Default::default()
        };
        let mut cmds = Vec::new();
        let out = ctx.run(raw, |ctx| {
            d.show(ctx, &mut cmds);
        });
        let mut text = String::new();
        for c in &out.shapes {
            walk(&c.shape, &mut text);
        }
        text
    }

    #[test]
    fn the_sections_are_forced_closed_on_the_first_frame_and_free_after() {
        let mut d = dialog();
        assert_eq!(d.fresh_open(), Some(false), "forced closed at first");
        let ctx = egui::Context::default();
        // An egui window lays itself out invisibly on its first frame; it is drawn
        // from the second.
        let _ = dialog_text(&mut d, &ctx, 0.1);
        let text = dialog_text(&mut d, &ctx, 0.2);
        for hidden in [
            "Start codon (M)",
            "Enzyme name text",
            "Table stripes",
            "Viewport",
        ] {
            assert!(
                !text.contains(hidden),
                "{hidden:?} is inside a collapsed section"
            );
        }
        assert!(
            text.contains("Translation") && text.contains("Interface"),
            "the headers show"
        );
        assert_eq!(
            d.fresh_open(),
            None,
            "after the first frame the user is in charge"
        );
    }

    #[test]
    fn every_opening_gets_fresh_collapsed_sections() {
        assert_ne!(dialog().serial, dialog().serial);
    }

    #[test]
    fn interface_colours_are_applied_and_unset_ones_restore_the_base() {
        let ctx = egui::Context::default();
        let mut t = Theme::builtin("default-dark");
        assert!(t.interface.is_empty());
        t.interface.panel = Some(HexColor(Color32::from_rgb(1, 2, 3)));
        t.interface.text = Some(HexColor(Color32::from_rgb(4, 5, 6)));
        t.apply_interface(&ctx);
        let v = ctx.style().visuals.clone();
        assert_eq!(v.panel_fill, Color32::from_rgb(1, 2, 3));
        assert_eq!(v.override_text_color, Some(Color32::from_rgb(4, 5, 6)));
        // Clearing them goes back to the plain base style.
        t.interface = Default::default();
        t.apply_interface(&ctx);
        let v = ctx.style().visuals.clone();
        assert_ne!(v.panel_fill, Color32::from_rgb(1, 2, 3));
        assert_eq!(v.override_text_color, None);
    }
}
