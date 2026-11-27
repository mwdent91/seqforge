//! The **Enzymes** menu's dialogs: *Enzyme Sets* (the saved lists, moved here from
//! Settings) and *Digest* (pick enzymes from the catalog and digest the sequence
//! with them).
//!
//! Both are faces over existing verbs, so the Cut-sites pane and the command line
//! do the same things: `enzyme-lists`, `enzyme-list-save`, `enzyme-list-delete`,
//! `enzyme-default` for the sets; `enzymes` (set / add) and `digest` for the
//! digest dialog. Nothing about how digestion works changes — this is another way
//! to reach it.

use std::collections::BTreeSet;

use egui::{RichText, Ui};
use seqforge_core::{Target, ViewerRequest, ViewerResponse};

use crate::command::AppCommand;
use crate::overlay::ENZYME_PRESETS;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

// ── Enzyme sets ──────────────────────────────────────────────────────────────

/// One saved set while it is being edited: its name and the enzymes as free text.
#[derive(Clone, Default, PartialEq)]
struct SetDraft {
    /// The name the set is saved under now (`None` for a brand-new set).
    saved_as: Option<String>,
    name: String,
    text: String,
}

/// **Enzymes → Manage Enzyme Sets…**: create, edit and delete named enzyme lists,
/// and choose what new views open with.
pub struct EnzymeSetsDialog {
    needs_init: bool,
    lists: Vec<(String, Vec<String>)>,
    default: Option<String>,
    draft: Option<SetDraft>,
    pending_delete: Option<String>,
    status: Option<(bool, String)>,
}

impl EnzymeSetsDialog {
    pub fn new() -> Self {
        Self {
            needs_init: true,
            lists: Vec::new(),
            default: None,
            draft: None,
            pending_delete: None,
            status: None,
        }
    }

    fn ok(&mut self, m: impl Into<String>) {
        self.status = Some((true, m.into()));
    }

    fn fail(&mut self, m: impl Into<String>) {
        self.status = Some((false, m.into()));
    }

    fn load(&mut self, run: Runner) {
        match run(ViewerRequest::EnzymeLists) {
            Ok(ViewerResponse::EnzymeLists { lists, default }) => {
                self.lists = lists.into_iter().map(|l| (l.name, l.enzymes)).collect();
                self.default = default;
            }
            Ok(_) => self.fail("unexpected response"),
            Err(e) => self.fail(e),
        }
    }

    /// Draw the dialog; `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if self.needs_init {
            self.needs_init = false;
            self.load(run);
        }
        let mut open = true;
        crate::modal::fixed(ctx, "Enzyme Sets", egui::vec2(640.0, 440.0))
            .open(&mut open)
            .show(ctx, |ui| {
                self.defaults_row(ui, run);
                ui.separator();
                let h = (ui.available_height() - 30.0).max(160.0);
                ui.allocate_ui(egui::vec2(ui.available_width(), h), |ui| {
                    ui.set_min_height(h);
                    ui.horizontal_top(|ui| {
                        ui.vertical(|ui| {
                            ui.set_width(190.0);
                            self.list_column(ui, h - 36.0);
                        });
                        ui.separator();
                        ui.vertical(|ui| self.editor(ui, run, cmds));
                    });
                });
                ui.separator();
                match &self.status {
                    Some((true, m)) => {
                        ui.label(m);
                    }
                    Some((false, m)) => {
                        ui.colored_label(ui.visuals().error_fg_color, m);
                    }
                    None => {
                        ui.weak(
                            "Sets are saved in enzymes.toml. Also: seqforge enzyme-lists, \
                             enzyme-list-save, enzyme-list-delete, enzyme-default.",
                        );
                    }
                }
            });
        self.confirm_delete(ctx, run);
        open
    }

    /// "New views open with …": a preset or one of the sets.
    fn defaults_row(&mut self, ui: &mut Ui, run: Runner) {
        let current = self.default.clone();
        let label = |d: &Option<String>| match d {
            None => "No enzymes".to_string(),
            Some(n) => ENZYME_PRESETS
                .iter()
                .find(|(_, q)| q.eq_ignore_ascii_case(n))
                .map_or_else(|| n.clone(), |(l, _)| (*l).to_string()),
        };
        let mut picked = current.clone();
        ui.horizontal(|ui| {
            ui.label("New views open with");
            egui::ComboBox::from_id_salt("enzyme_sets_default")
                .selected_text(label(&current))
                .width(220.0)
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut picked, None, "No enzymes");
                    ui.separator();
                    for (l, q) in ENZYME_PRESETS {
                        ui.selectable_value(&mut picked, Some((*q).to_string()), *l);
                    }
                    if !self.lists.is_empty() {
                        ui.separator();
                        for (n, _) in &self.lists {
                            ui.selectable_value(&mut picked, Some(n.clone()), n);
                        }
                    }
                })
                .response
                .on_hover_text(
                    "The enzymes a sequence shows when you open it. Presets such as \
                     \"Unique cutters\" are worked out per sequence.",
                );
        });
        if picked != current {
            let req = ViewerRequest::EnzymeDefault {
                clear: picked.is_none(),
                name: picked,
            };
            match run(req) {
                Ok(_) => {
                    self.load(run);
                    self.ok("Saved the default for new views.");
                }
                Err(e) => self.fail(e),
            }
        }
    }

    fn list_column(&mut self, ui: &mut Ui, height: f32) {
        egui::ScrollArea::vertical()
            .max_height(height)
            .auto_shrink([false, false])
            .show(ui, |ui| {
                let current = self.draft.as_ref().and_then(|d| d.saved_as.clone());
                for (name, enzymes) in &self.lists {
                    let star = self
                        .default
                        .as_deref()
                        .is_some_and(|d| d.eq_ignore_ascii_case(name));
                    let label = if star {
                        format!("{} {name}", egui_phosphor::regular::STAR)
                    } else {
                        name.clone()
                    };
                    if ui
                        .selectable_label(current.as_deref() == Some(name.as_str()), label)
                        .on_hover_text(enzymes.join(", "))
                        .clicked()
                    {
                        self.draft = Some(SetDraft {
                            saved_as: Some(name.clone()),
                            name: name.clone(),
                            text: enzymes.join(" "),
                        });
                        self.pending_delete = None;
                    }
                }
                if self.lists.is_empty() {
                    ui.weak("No saved sets yet.");
                }
            });
        if ui
            .button(format!("{} New set", egui_phosphor::regular::PLUS))
            .on_hover_text("Start a new list of enzymes")
            .clicked()
        {
            self.draft = Some(SetDraft::default());
        }
    }

    fn editor(&mut self, ui: &mut Ui, run: Runner, cmds: &mut Vec<AppCommand>) {
        let Some(mut d) = self.draft.clone() else {
            ui.weak("Pick a set to edit, or start a new one.");
            return;
        };
        ui.horizontal(|ui| {
            ui.label("Name");
            ui.add(
                egui::TextEdit::singleline(&mut d.name)
                    .hint_text("e.g. Cloning set")
                    .desired_width(240.0),
            );
        });
        ui.label("Enzymes");
        ui.add(
            egui::TextEdit::multiline(&mut d.text)
                .hint_text("EcoRI BamHI HindIII (spaces or commas)")
                .desired_rows(5)
                .desired_width(f32::INFINITY),
        );
        match seqforge_session::enzyme_lists::canonical_names(
            &seqforge_session::Bio,
            std::slice::from_ref(&d.text),
        ) {
            Ok(n) => {
                ui.weak(format!(
                    "{} enzyme{}",
                    n.len(),
                    if n.len() == 1 { "" } else { "s" }
                ));
            }
            Err(e) if !d.text.trim().is_empty() => {
                let s = e.to_string();
                ui.colored_label(
                    ui.visuals().warn_fg_color,
                    s.strip_prefix("invalid input: ").unwrap_or(&s).to_string(),
                );
            }
            Err(_) => {}
        }
        let valid = !d.name.trim().is_empty()
            && seqforge_session::enzyme_lists::canonical_names(
                &seqforge_session::Bio,
                std::slice::from_ref(&d.text),
            )
            .is_ok_and(|n| !n.is_empty());
        let (mut save, mut delete) = (false, false);
        ui.horizontal(|ui| {
            if ui
                .add_enabled(valid, egui::Button::new("Save set"))
                .on_hover_text("Save this list of enzymes under its name")
                .clicked()
            {
                save = true;
            }
            if let Some(name) = d.saved_as.clone() {
                if ui
                    .button(format!("{} Delete", egui_phosphor::regular::TRASH))
                    .on_hover_text("Delete this set (asks first)")
                    .clicked()
                {
                    delete = true;
                }
                if ui
                    .button("Show on sequence")
                    .on_hover_text("Show this set's enzymes on the open sequence")
                    .clicked()
                {
                    cmds.push(AppCommand::SubmitEnzymes { query: name });
                }
            }
            if ui
                .button("Save shown enzymes as set")
                .on_hover_text("Save the enzymes now shown on the sequence under this name")
                .clicked()
                && !d.name.trim().is_empty()
            {
                let req = ViewerRequest::EnzymeListSave {
                    name: d.name.trim().to_string(),
                    enzymes: Vec::new(),
                    from_view: true,
                    target: Target::active(),
                };
                match run(req) {
                    Ok(_) => {
                        self.ok(format!("Saved \"{}\".", d.name.trim()));
                        self.load(run);
                    }
                    Err(e) => self.fail(e),
                }
            }
        });
        if save {
            // Renaming saves under the new name and drops the old one.
            let req = ViewerRequest::EnzymeListSave {
                name: d.name.trim().to_string(),
                enzymes: vec![d.text.clone()],
                from_view: false,
                target: Target::active(),
            };
            match run(req) {
                Ok(_) => {
                    if let Some(old) = &d.saved_as
                        && !old.eq_ignore_ascii_case(d.name.trim())
                    {
                        let _ = run(ViewerRequest::EnzymeListDelete { name: old.clone() });
                    }
                    d.saved_as = Some(d.name.trim().to_string());
                    self.ok(format!("Saved \"{}\".", d.name.trim()));
                    self.load(run);
                }
                Err(e) => self.fail(e),
            }
        }
        if delete {
            self.pending_delete = d.saved_as.clone();
        }
        self.draft = Some(d);
    }

    fn confirm_delete(&mut self, ctx: &egui::Context, run: Runner) {
        let Some(name) = self.pending_delete.clone() else {
            return;
        };
        match crate::modal::confirm(
            ctx,
            "Delete enzyme set",
            &format!("Delete the enzyme set \"{name}\"?"),
            "Delete set",
        ) {
            Some(true) => {
                self.pending_delete = None;
                match run(ViewerRequest::EnzymeListDelete { name: name.clone() }) {
                    Ok(_) => {
                        self.ok(format!("Deleted \"{name}\"."));
                        self.draft = None;
                        self.load(run);
                    }
                    Err(e) => self.fail(e),
                }
            }
            Some(false) => self.pending_delete = None,
            None => {}
        }
    }
}

// ── Digest ───────────────────────────────────────────────────────────────────

/// **Enzymes → Digest…**: tick enzymes from the catalog (any number) and digest the
/// sequence with them, or just show them on it.
pub struct DigestDialog {
    chosen: BTreeSet<String>,
    filter: String,
    circular: bool,
    /// List every enzyme in the catalog, not only the ones shown on the sequence.
    whole_catalog: bool,
}

impl DigestDialog {
    /// Open with the enzymes currently shown on the sequence ticked.
    pub fn new(shown: &[String]) -> Self {
        Self {
            chosen: shown.iter().cloned().collect(),
            filter: String::new(),
            circular: false,
            // With nothing shown there is nothing to pick from but the catalog.
            whole_catalog: shown.is_empty(),
        }
    }

    /// Draw the dialog; `false` once it should close. Digest and Show are sent as
    /// the `digest` / `enzymes` verbs through `cmds`.
    pub fn show(
        &mut self,
        ctx: &egui::Context,
        catalog: &[seqforge_bio::EnzymeSpec],
        shown: &[String],
        cmds: &mut Vec<AppCommand>,
    ) -> bool {
        let mut open = true;
        let mut close = false;
        crate::modal::fixed(ctx, "Digest", egui::vec2(420.0, 520.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    ui.label("Find");
                    ui.add(
                        egui::TextEdit::singleline(&mut self.filter)
                            .hint_text("enzyme name")
                            .desired_width(180.0),
                    );
                    if ui
                        .button("Shown")
                        .on_hover_text("Tick exactly the enzymes now shown on the sequence")
                        .clicked()
                    {
                        self.chosen = shown.iter().cloned().collect();
                    }
                    if ui
                        .button("Clear")
                        .on_hover_text("Untick everything")
                        .clicked()
                    {
                        self.chosen.clear();
                    }
                });
                let q = self.filter.trim().to_ascii_lowercase();
                let h = (ui.available_height() - 74.0).max(120.0);
                egui::ScrollArea::vertical()
                    .max_height(h)
                    .auto_shrink([false, false])
                    .show(ui, |ui| {
                        for e in catalog.iter().filter(|e| {
                            (self.whole_catalog || shown.contains(&e.name))
                                && (q.is_empty() || e.name.to_ascii_lowercase().contains(&q))
                        }) {
                            let mut on = self.chosen.contains(&e.name);
                            let label = if e.type_iis {
                                format!("{}  (Type IIs)", e.name)
                            } else {
                                e.name.clone()
                            };
                            if ui.checkbox(&mut on, label).changed() {
                                if on {
                                    self.chosen.insert(e.name.clone());
                                } else {
                                    self.chosen.remove(&e.name);
                                }
                            }
                        }
                    });
                ui.separator();
                ui.checkbox(
                    &mut self.whole_catalog,
                    "Offer every enzyme, not only the shown ones",
                )
                .on_hover_text(
                    "Off: choose among the enzymes now shown on the sequence. On: the \
                         whole catalog.",
                );
                ui.checkbox(&mut self.circular, "Treat as circular")
                    .on_hover_text("Digest as a circular molecule even if the document is linear");
                let n = self.chosen.len();
                ui.horizontal(|ui| {
                    if ui
                        .add_enabled(n > 0, egui::Button::new(format!("Digest with {n}")))
                        .on_hover_text("Open a Fragments view: the digest with the ticked enzymes")
                        .clicked()
                    {
                        cmds.push(AppCommand::Viewer(ViewerRequest::Digest {
                            enzymes: self.chosen.iter().cloned().collect(),
                            circular: self.circular,
                            input: None,
                            target: Target::active(),
                        }));
                        close = true;
                    }
                    if ui
                        .add_enabled(n > 0, egui::Button::new("Show on sequence"))
                        .on_hover_text(
                            "Show the ticked enzymes' cut sites, replacing the shown set",
                        )
                        .clicked()
                    {
                        cmds.push(AppCommand::SubmitEnzymes {
                            query: self.chosen.iter().cloned().collect::<Vec<_>>().join(" "),
                        });
                    }
                    if ui
                        .add_enabled(n > 0, egui::Button::new("Add to shown"))
                        .on_hover_text("Add the ticked enzymes to the ones already shown")
                        .clicked()
                    {
                        cmds.push(AppCommand::AddEnzymes {
                            query: self.chosen.iter().cloned().collect::<Vec<_>>().join(" "),
                        });
                    }
                    if ui.button("Close").clicked() {
                        close = true;
                    }
                });
                ui.weak(RichText::new(
                    "Same as: seqforge digest --enzymes EcoRI,BamHI",
                ));
            });
        open && !close
    }
}
