//! The Feature Kinds dialog (Features → Edit Feature Kinds…).
//!
//! Edits the feature-kinds table — the one registry of what kinds of feature
//! exist: each kind's name, its default color on dark and on light themes, and
//! whether its features are translated under their bar. The kinds SeqForge ships
//! are fixed (shown greyed out): they cannot be changed or removed, and one that
//! goes missing from the file is written back when the dialog opens or closes.
//! Your own kinds are free to edit.
//!
//! The dialog edits a **draft**; nothing is written until **Apply** / **OK**,
//! which sends the differences as `feature-kind-set` / `feature-kind-remove`
//! (the very verbs the command line has) and then asks the app to reload its
//! config so every view picks the new colors up. **Cancel** discards the draft.

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use seqforge_core::{
    FeatureKindInfo, ViewerRequest, ViewerResponse, format_rgb_hex, parse_rgb_hex,
};

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

pub struct FeatureKindsDialog {
    /// What the table held when last read.
    baseline: Vec<FeatureKindInfo>,
    /// The draft being edited. A removed row leaves this list.
    rows: Vec<FeatureKindInfo>,
    new_key: String,
    new_name: String,
    /// A row whose Remove was clicked, waiting for the user to confirm.
    pending_remove: Option<usize>,
    needs_init: bool,
    /// Last outcome: `(ok, message)`.
    status: Option<(bool, String)>,
    warnings: Vec<String>,
}

impl FeatureKindsDialog {
    pub fn new() -> Self {
        Self {
            baseline: Vec::new(),
            rows: Vec::new(),
            new_key: String::new(),
            new_name: String::new(),
            pending_remove: None,
            needs_init: true,
            status: None,
            warnings: Vec::new(),
        }
    }

    fn load(&mut self, run: Runner) {
        match run(ViewerRequest::FeatureKinds) {
            Ok(ViewerResponse::FeatureKinds {
                kinds, warnings, ..
            }) => {
                self.baseline = kinds.clone();
                self.rows = kinds;
                self.warnings = warnings;
            }
            Ok(_) => self.status = Some((false, "unexpected response".into())),
            Err(e) => self.status = Some((false, e)),
        }
    }

    fn dirty(&self) -> bool {
        self.rows != self.baseline
    }

    /// The first reason the draft cannot be applied, if any.
    fn problem(&self) -> Option<String> {
        for (i, r) in self.rows.iter().enumerate() {
            if r.name.trim().is_empty() {
                return Some(format!("{} has no name.", r.key));
            }
            if self.rows[..i]
                .iter()
                .any(|o| o.key.eq_ignore_ascii_case(&r.key))
            {
                return Some(format!("Two kinds are keyed {:?}.", r.key));
            }
        }
        None
    }

    /// Why the typed new key cannot be added, if it cannot.
    fn new_key_problem(&self) -> Option<String> {
        let k = self.new_key.trim();
        if k.is_empty() {
            return Some(String::new());
        }
        if let Err(e) = seqforge_session::feature_kinds::validate_key(k) {
            return Some(e);
        }
        if self.rows.iter().any(|r| r.key.eq_ignore_ascii_case(k)) {
            return Some(format!("{k:?} already exists."));
        }
        None
    }

    /// Send the draft's differences as verbs, then re-read the table. Returns
    /// whether it all went through.
    fn apply(&mut self, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(p) = self.problem() {
            self.status = Some((false, p));
            return false;
        }
        let mut errors = Vec::new();
        // Removed rows.
        for b in &self.baseline {
            if !self.rows.iter().any(|r| r.key == b.key)
                && let Err(e) = run(ViewerRequest::FeatureKindRemove { key: b.key.clone() })
            {
                errors.push(e);
            }
        }
        // Added and changed rows.
        for r in &self.rows {
            let old = self.baseline.iter().find(|b| b.key == r.key);
            if old == Some(r) {
                continue;
            }
            let req = ViewerRequest::FeatureKindSet {
                key: r.key.clone(),
                name: old.is_none_or(|o| o.name != r.name).then(|| r.name.trim().to_string()),
                color: Some(r.color.clone()),
                color_light: Some(r.color_light.clone()),
                translates: old.is_none_or(|o| o.translates != r.translates).then_some(r.translates),
            };
            if let Err(e) = run(req) {
                errors.push(format!("{}: {e}", r.key));
            }
        }
        self.load(run);
        // Every view re-reads the table (and so the colors) from disk.
        cmds.push(AppCommand::ReloadConfig);
        if errors.is_empty() {
            self.status = Some((true, "Feature kinds saved.".to_string()));
            true
        } else {
            self.status = Some((false, errors.join("  ")));
            false
        }
    }

    /// Draw the dialog. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if self.needs_init {
            self.needs_init = false;
            self.load(run);
        }
        let mut open = true;
        let mut close = false;
        crate::modal::fixed(ctx, "Feature Kinds", egui::vec2(760.0, 520.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.weak(
                    "The kinds SeqForge ships are fixed (greyed out). \
                     Colours are the defaults — a single feature can still override its own.",
                );
                for w in &self.warnings {
                    ui.colored_label(ui.visuals().warn_fg_color, w);
                }
                ui.add_space(4.0);
                let body_h = (ui.available_height() - 112.0).max(120.0);
                self.table(ui, body_h);
                ui.add_space(6.0);
                self.add_row(ui);
                ui.separator();
                self.footer(ui, run, cmds, &mut close);
            });
        // Removing a kind asks first: features of that kind lose their color.
        if let Some(i) = self.pending_remove {
            let name = self.rows.get(i).map_or(String::new(), |r| r.name.clone());
            match crate::modal::confirm(
                ctx,
                "Remove feature kind",
                &format!(
                    "Remove the feature kind \"{name}\"? Its features keep their key and                      draw in the fallback color. The change is saved with Save."
                ),
                "Remove kind",
            ) {
                Some(true) => {
                    if i < self.rows.len() {
                        self.rows.remove(i);
                    }
                    self.pending_remove = None;
                }
                Some(false) => self.pending_remove = None,
                None => {}
            }
        }
        let keep = open && !close;
        if !keep {
            // Closing makes the table whole again (a shipped kind deleted from the file comes back).
            self.load(run);
        }
        keep
    }

    fn table(&mut self, ui: &mut Ui, height: f32) {
        let mut remove: Option<usize> = None;
        let rows = &mut self.rows;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::auto().at_least(170.0))
            .column(Column::auto().at_least(110.0))
            .column(Column::exact(64.0))
            .column(Column::exact(86.0))
            .column(Column::exact(74.0))
            .column(Column::remainder())
            .header(20.0, |mut h| {
                for t in ["Name", "Key", "Dark", "Light", "Translate", ""] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let r = &mut rows[i];
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut r.name).desired_width(160.0));
                    });
                    row.col(|ui| {
                        ui.label(RichText::new(&r.key).monospace().weak());
                    });
                    row.col(|ui| {
                        colour_button(ui, &mut r.color);
                    });
                    row.col(|ui| {
                        // Blank = same as dark.
                        let mut c = parse_rgb_hex(if r.color_light.is_empty() {
                            &r.color
                        } else {
                            &r.color_light
                        })
                        .unwrap_or([0xBD, 0xC3, 0xC7]);
                        ui.scope(|ui| {
                            ui.horizontal(|ui| {
                                if crate::color_input::color_edit_rgb(ui, &mut c).changed() {
                                    r.color_light = format_rgb_hex(c).to_uppercase();
                                }
                                if !r.color_light.is_empty()
                                    && ui
                                        .small_button("\u{21BA}")
                                        .on_hover_text("Same as the dark-theme color")
                                        .clicked()
                                {
                                    r.color_light.clear();
                                }
                            });
                        });
                    });
                    row.col(|ui| {
                        ui.add(egui::Checkbox::new(&mut r.translates, ""))
                            .on_hover_text("Show this kind's features translated under their bar");
                    });
                    row.col(|ui| {
                        if ui
                            .add(egui::Button::new("Remove").small())
                            .on_hover_text("Features of this kind keep their key and draw in the fallback color")
                            .clicked()
                        {
                            remove = Some(i);
                        }
                    });
                });
            });
        if remove.is_some() {
            self.pending_remove = remove;
        }
    }

    fn add_row(&mut self, ui: &mut Ui) {
        ui.horizontal(|ui| {
            ui.label("New kind");
            ui.add(
                egui::TextEdit::singleline(&mut self.new_name)
                    .hint_text("Name, e.g. Mature peptide")
                    .desired_width(190.0),
            );
            ui.add(
                egui::TextEdit::singleline(&mut self.new_key)
                    .hint_text("GenBank key, e.g. mat_peptide")
                    .desired_width(190.0),
            );
            let problem = self.new_key_problem();
            let ok = problem.is_none() && !self.new_name.trim().is_empty();
            let add = ui.add_enabled(ok, egui::Button::new("Add"));
            let clicked = add.clicked();
            if let Some(p) = &problem
                && !p.is_empty()
            {
                add.on_disabled_hover_text(p);
                ui.colored_label(ui.visuals().warn_fg_color, p);
            }
            if ok && clicked {
                self.rows.push(FeatureKindInfo {
                    key: self.new_key.trim().to_string(),
                    name: self.new_name.trim().to_string(),
                    color: "#BDC3C7".to_string(),
                    color_light: String::new(),
                    translates: false,
                });
                self.new_key.clear();
                self.new_name.clear();
            }
        });
    }

    fn footer(&mut self, ui: &mut Ui, run: Runner, cmds: &mut Vec<AppCommand>, close: &mut bool) {
        let problem = self.problem();
        let dirty = self.dirty();
        ui.horizontal(|ui| {
            if let Some(p) = &problem {
                ui.colored_label(ui.visuals().warn_fg_color, p);
            } else if let Some((ok, msg)) = &self.status {
                let c = if *ok {
                    ui.visuals().text_color()
                } else {
                    ui.visuals().error_fg_color
                };
                ui.colored_label(c, msg);
            } else if dirty {
                ui.weak("Unapplied changes");
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                let can = problem.is_none();
                if ui
                    .add_enabled(can, egui::Button::new("OK"))
                    .on_hover_text("Save the changes and close")
                    .clicked()
                    && (!dirty || self.apply(run, cmds))
                {
                    *close = true;
                }
                if ui
                    .button("Cancel")
                    .on_hover_text("Close without saving")
                    .clicked()
                {
                    *close = true;
                }
                if ui
                    .add_enabled(can && dirty, egui::Button::new("Apply"))
                    .on_hover_text("Save the changes and keep the dialog open")
                    .clicked()
                {
                    self.apply(run, cmds);
                }
                if ui
                    .button("Reload")
                    .on_hover_text("Read the table from its file again (after editing the CSV); unapplied changes are discarded")
                    .clicked()
                {
                    self.load(run);
                    self.status = Some((true, "Reloaded from the files.".into()));
                }
                if ui
                    .button("Open CSV")
                    .on_hover_text("Open the feature kinds as a CSV file in your editor. Save it, then Reload")
                    .clicked()
                {
                    cmds.push(AppCommand::OpenCsv(seqforge_session::config_csv::ConfigCsv::FeatureKinds));
                }
            });
        });
    }
}

fn colour_button(ui: &mut Ui, hex: &mut String) {
    let mut c = parse_rgb_hex(hex).unwrap_or([0xBD, 0xC3, 0xC7]);
    if crate::color_input::color_edit_rgb(ui, &mut c).changed() {
        *hex = format_rgb_hex(c).to_uppercase();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_session::{Bio, NullHost, Workspace, execute};

    fn workspace(path: &std::path::Path) -> Workspace {
        let mut ws = Workspace::default();
        ws.set_feature_kinds_path(Some(path.to_path_buf()));
        ws
    }

    fn run_in(
        ws: &mut Workspace,
    ) -> impl FnMut(ViewerRequest) -> Result<ViewerResponse, String> + '_ {
        |req| {
            execute(ws, &mut NullHost::default(), &Bio, req)
                .map(|e| e.response)
                .map_err(|e| e.to_string())
        }
    }

    fn temp(tag: &str) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("seqforge-fkd-{tag}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&dir);
        dir.join("feature_kinds.csv")
    }

    #[test]
    fn renders_and_loads_the_table() {
        let p = temp("render");
        let mut ws = workspace(&p);
        let mut d = FeatureKindsDialog::new();
        let mut cmds = Vec::new();
        let ctx = egui::Context::default();
        for _ in 0..2 {
            let mut run = run_in(&mut ws);
            let _ = ctx.run(egui::RawInput::default(), |ctx| {
                assert!(d.show(ctx, &mut run, &mut cmds));
            });
        }
        assert!(d.rows.len() >= 4 && !d.dirty());
        assert!(d.rows.iter().any(|r| r.key == "CDS"));
        assert!(cmds.is_empty());
        let _ = std::fs::remove_dir_all(p.parent().unwrap());
    }

    #[test]
    fn apply_sends_only_the_differences_and_reloads_the_config() {
        let p = temp("apply");
        let mut ws = workspace(&p);
        let mut d = FeatureKindsDialog::new();
        let mut cmds = Vec::new();
        {
            let mut run = run_in(&mut ws);
            d.load(&mut run);
        }
        // Two own kinds are added first; then one is edited and one dropped, and a shipped kind is
        // recolored: every row can be changed.
        let own = |key: &str, name: &str| FeatureKindInfo {
            key: key.into(),
            name: name.into(),
            color: "#00FF00".into(),
            color_light: String::new(),
            translates: true,
        };
        d.rows.push(own("mat_peptide", "Mature peptide"));
        d.rows.push(own("gone", "Gone"));
        {
            let mut run = run_in(&mut ws);
            assert!(d.apply(&mut run, &mut cmds), "{:?}", d.status);
        }
        cmds.clear();
        d.rows.iter_mut().find(|r| r.key == "CDS").unwrap().color = "#112233".into();
        {
            let t = d.rows.iter_mut().find(|r| r.key == "mat_peptide").unwrap();
            t.name = "Mature chain".into();
            t.translates = false;
            t.color_light = "#445566".into();
        }
        d.rows.retain(|r| r.key != "gone");
        assert!(d.dirty() && d.problem().is_none());
        {
            let mut run = run_in(&mut ws);
            assert!(d.apply(&mut run, &mut cmds), "{:?}", d.status);
        }
        assert!(matches!(cmds.as_slice(), [AppCommand::ReloadConfig]));
        assert!(!d.dirty(), "re-read after applying");

        let (t, _) = seqforge_session::feature_kinds::KindTable::load_or_seed(&p);
        assert_eq!(t.rgb("CDS", false), [0x11, 0x22, 0x33], "a shipped kind can be recolored");
        let mat = t.get("mat_peptide").unwrap();
        assert_eq!((mat.name.as_str(), mat.translates, mat.color_light.as_str()), ("Mature chain", false, "#445566"));
        assert!(t.get("gone").is_none());
        let _ = std::fs::remove_dir_all(p.parent().unwrap());
    }

    #[test]
    fn invalid_drafts_cannot_be_applied() {
        let p = temp("invalid");
        let mut ws = workspace(&p);
        let mut d = FeatureKindsDialog::new();
        let mut cmds = Vec::new();
        {
            let mut run = run_in(&mut ws);
            d.load(&mut run);
        }
        d.rows
            .iter_mut()
            .find(|r| r.key == "promoter")
            .unwrap()
            .name = "  ".into();
        assert!(d.problem().is_some());
        {
            let mut run = run_in(&mut ws);
            assert!(!d.apply(&mut run, &mut cmds));
        }
        assert!(cmds.is_empty(), "nothing is reloaded for a rejected draft");

        d.new_key = "bad key".into();
        assert!(d.new_key_problem().is_some());
        d.new_key = "promoter".into();
        assert!(d.new_key_problem().is_some(), "duplicate keys are refused");
        d.new_key = "mat_peptide".into();
        assert!(d.new_key_problem().is_none());

        let _ = std::fs::remove_dir_all(p.parent().unwrap());
    }
}
