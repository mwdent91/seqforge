//! The Mutation Settings dialog (Tools → Mutation settings…, or *Settings…* in the
//! Mutations tab).
//!
//! The three tables the Mutations tab names things by, each in its own tab: the known
//! **mutations** (`L234A`, its category and what it is for), the engineering **patterns**
//! (a named set of mutations) and the **categories** (their order and color word). Rows can
//! be viewed, added, edited and removed.
//!
//! The dialog edits a **draft**; nothing is written until **Apply** / **OK**, which sends the
//! differences as the verbs the command line has (`fc-mutation-set`, `fc-mutation-remove`)
//! and then asks the app to reload its config. **Cancel** discards the draft. Putting the shipped
//! tables back is in the main Settings (Data tables).

use egui::Ui;
use egui_extras::{Column, TableBuilder};
use seqforge_core::{
    ConstantReferenceInfo, FcCategoryRow, FcMutationRow, FcPatternRow, ViewerRequest, ViewerResponse,
};

use crate::command::AppCommand;

/// Runs one request against the live session.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Tab {
    Mutations,
    Patterns,
    Categories,
    /// The reference constant regions the numbering finds isotypes and species by.
    References,
}

/// The three references that give the numbers to the rest: they stay, and are not edited.
const DEFINING: [&str; 3] = ["human IgG1", "human kappa", "human lambda 1"];

/// The four tables, as read.
#[derive(Debug, Clone, PartialEq, Default)]
struct Tables {
    mutations: Vec<FcMutationRow>,
    patterns: Vec<FcPatternRow>,
    categories: Vec<FcCategoryRow>,
    references: Vec<ConstantReferenceInfo>,
}

pub struct FcMutationsDialog {
    tab: Tab,
    /// The tables as last saved, and the draft being edited.
    base: Tables,
    draft: Tables,
    /// The inputs of the three "new row" lines.
    new_mutation: String,
    new_pattern: String,
    new_pattern_mutations: String,
    new_category: String,
    /// The new reference line: name, chain (`heavy`/`light`), the family that numbers it, sequence.
    new_ref: ConstantReferenceInfo,
    needs_init: bool,
    /// Last outcome: `(ok, message)`.
    status: Option<(bool, String)>,
}

impl FcMutationsDialog {
    pub fn new() -> Self {
        Self {
            tab: Tab::Mutations,
            base: Tables::default(),
            draft: Tables::default(),
            new_mutation: String::new(),
            new_pattern: String::new(),
            new_pattern_mutations: String::new(),
            new_category: String::new(),
            new_ref: ConstantReferenceInfo {
                name: String::new(),
                chain: "heavy".into(),
                via: "heavy".into(),
                sequence: String::new(),
            },
            needs_init: true,
            status: None,
        }
    }

    fn load(&mut self, run: Runner) {
        let references = match run(ViewerRequest::ConstantReferences) {
            Ok(ViewerResponse::ConstantReferences { references, .. }) => references,
            _ => Vec::new(),
        };
        match run(ViewerRequest::FcMutations) {
            Ok(ViewerResponse::FcMutations { mutations, patterns, categories, .. }) => {
                self.base = Tables { mutations, patterns, categories, references };
                self.draft = self.base.clone();
            }
            Ok(_) => self.status = Some((false, "unexpected response".into())),
            Err(e) => self.status = Some((false, e)),
        }
    }

    fn dirty(&self) -> bool {
        self.draft != self.base
    }

    /// The first reason the draft cannot be applied, if any.
    fn problem(&self) -> Option<String> {
        let d = &self.draft;
        for (i, m) in d.mutations.iter().enumerate() {
            let n = m.name.trim();
            let del = n.strip_prefix("del").is_some_and(|x| !x.is_empty() && x.chars().all(|c| c.is_ascii_digit()));
            if seqforge_bio::FcSubstitution::parse(n).is_none() && !del {
                return Some(format!("{n:?} is not a mutation: write wild-type residue, EU number and new residue, like L234A."));
            }
            if d.mutations[..i].iter().any(|o| o.name.trim() == n) {
                return Some(format!("Two mutations are named {n}."));
            }
        }
        for (i, p) in d.patterns.iter().enumerate() {
            if p.name.trim().is_empty() {
                return Some("A set has no name.".into());
            }
            if d.patterns[..i].iter().any(|o| o.name.trim() == p.name.trim()) {
                return Some(format!("Two sets are named {}.", p.name.trim()));
            }
        }
        for (i, c) in d.categories.iter().enumerate() {
            if c.name.trim().is_empty() {
                return Some("A category has no name.".into());
            }
            if d.categories[..i].iter().any(|o| o.name.trim() == c.name.trim()) {
                return Some(format!("Two categories are named {}.", c.name.trim()));
            }
        }
        for (i, r) in d.references.iter().enumerate() {
            let n = r.name.trim();
            if n.is_empty() {
                return Some("A reference has no name.".into());
            }
            if d.references[..i].iter().any(|o| o.name.trim() == n) {
                return Some(format!("Two references are named {n}."));
            }
            if let Err(e) = check_reference(r) {
                return Some(format!("{n}: {e}"));
            }
        }
        for name in DEFINING {
            if !d.references.is_empty() && !d.references.iter().any(|r| r.name == name) {
                return Some(format!("{name} gives the numbers to the others and has to stay."));
            }
        }
        for m in &self.draft.mutations {
            if !self.draft.categories.iter().any(|c| c.name == m.category) {
                return Some(format!("{} is in a category that does not exist.", m.name));
            }
        }
        for p in &self.draft.patterns {
            if seqforge_bio::FcMutationTable::parse(
                "mutation,category,description\n",
                &format!("pattern_name,mutations,description\nx,{},\n", p.mutations),
                "category,display_order,color_hint\n",
            )
            .is_err()
            {
                return Some(format!("{} needs mutations like L234A|L235A.", p.name));
            }
        }
        None
    }

    /// The requests that turn what was saved into the draft: categories added or changed
    /// first, then mutations and patterns, then the categories removed.
    fn requests(&self) -> Vec<ViewerRequest> {
        let (b, d) = (&self.base, &self.draft);
        let mut out = Vec::new();
        for r in &b.references {
            if !d.references.iter().any(|x| x.name == r.name) {
                out.push(ViewerRequest::ConstantReferenceRemove { name: r.name.clone() });
            }
        }
        for r in &d.references {
            if b.references.iter().find(|o| o.name == r.name) != Some(r) {
                out.push(ViewerRequest::ConstantReferenceSet {
                    name: r.name.trim().to_string(),
                    chain: Some(r.chain.clone()),
                    via: Some(r.via.clone()),
                    sequence: Some(r.sequence.clone()),
                });
            }
        }
        for c in &d.categories {
            if b.categories.iter().find(|o| o.name == c.name) != Some(c) {
                out.push(ViewerRequest::FcMutationSet {
                    table: "category".into(),
                    name: c.name.clone(),
                    category: None,
                    mutations: None,
                    description: None,
                    order: Some(c.order),
                    color_hint: Some(c.color_hint.clone()),
                });
            }
        }
        for m in &b.mutations {
            if !d.mutations.iter().any(|x| x.name == m.name) {
                out.push(ViewerRequest::FcMutationRemove { table: "mutation".into(), name: m.name.clone() });
            }
        }
        for p in &b.patterns {
            if !d.patterns.iter().any(|x| x.name == p.name) {
                out.push(ViewerRequest::FcMutationRemove { table: "pattern".into(), name: p.name.clone() });
            }
        }
        for m in &d.mutations {
            if b.mutations.iter().find(|o| o.name == m.name) != Some(m) {
                out.push(ViewerRequest::FcMutationSet {
                    table: "mutation".into(),
                    name: m.name.clone(),
                    category: Some(m.category.clone()),
                    mutations: None,
                    description: Some(m.description.clone()),
                    order: None,
                    color_hint: None,
                });
            }
        }
        for p in &d.patterns {
            if b.patterns.iter().find(|o| o.name == p.name) != Some(p) {
                out.push(ViewerRequest::FcMutationSet {
                    table: "pattern".into(),
                    name: p.name.clone(),
                    category: Some(p.category.clone()),
                    mutations: Some(p.mutations.clone()),
                    description: Some(p.description.clone()),
                    order: None,
                    color_hint: None,
                });
            }
        }
        for c in &b.categories {
            if !d.categories.iter().any(|x| x.name == c.name) {
                out.push(ViewerRequest::FcMutationRemove { table: "category".into(), name: c.name.clone() });
            }
        }
        out
    }

    fn apply(&mut self, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if let Some(p) = self.problem() {
            self.status = Some((false, p));
            return false;
        }
        let errors: Vec<String> = self.requests().into_iter().filter_map(|r| run(r).err()).collect();
        self.load(run);
        cmds.push(AppCommand::ReloadConfig);
        if errors.is_empty() {
            self.status = Some((true, "Mutation tables saved.".into()));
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
        crate::modal::fixed(ctx, "Mutation Settings", egui::vec2(840.0, 580.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.horizontal(|ui| {
                    for (tab, label, tip) in [
                        (Tab::Mutations, "Mutations", "The known Fc mutations: name, category and what each is for"),
                        (Tab::Patterns, "Patterns", "Engineering sets: a named group of mutations found together (LALAPG, YTE\u{2026})"),
                        (Tab::Categories, "Categories", "The groups mutations are filed under, and the order they are listed in"),
                        (Tab::References, "References", "The reference constant regions a chain's isotype and species are found by: add one (rat IgG1\u{2026}) to have it recognized and numbered"),
                    ] {
                        if ui.selectable_label(self.tab == tab, label).on_hover_text(tip).clicked() {
                            self.tab = tab;
                        }
                    }
                });
                ui.separator();
                let body_h = (ui.available_height() - 92.0).max(120.0);
                match self.tab {
                    Tab::Mutations => self.mutations_tab(ui, body_h),
                    Tab::Patterns => self.patterns_tab(ui, body_h),
                    Tab::Categories => self.categories_tab(ui, body_h),
                    Tab::References => self.references_tab(ui, body_h),
                }
                ui.add_space(6.0);
                self.add_row(ui);
                ui.separator();
                self.footer(ui, run, cmds, &mut close);
            });
        if !open || close {
            // Closing: make sure the tables still have every built-in row (a deleted one is written back).
            let _ = run(ViewerRequest::FcMutations);
            let _ = run(ViewerRequest::ConstantReferences);
        }
        open && !close
    }

    fn mutations_tab(&mut self, ui: &mut Ui, height: f32) {
        let mut remove = None;
        let categories: Vec<String> = self.draft.categories.iter().map(|c| c.name.clone()).collect();
        let rows = &mut self.draft.mutations;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(80.0))
            .column(Column::exact(150.0))
            .column(Column::remainder().at_least(200.0))
            .column(Column::exact(70.0))
            .header(20.0, |mut h| {
                for t in ["Mutation", "Category", "What it is for", ""] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let m = &mut rows[i];
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut m.name).font(egui::TextStyle::Monospace).desired_width(70.0))
                            .on_hover_text("The mutation: wild-type residue, EU number, new residue (L234A). Editing the name replaces the row");
                    });
                    row.col(|ui| {
                        ui.scope(|ui| {
                        egui::ComboBox::from_id_salt(("fcm_cat", i))
                            .width(138.0)
                            .selected_text(m.category.clone())
                            .show_ui(ui, |ui| {
                                for c in &categories {
                                    if ui.selectable_label(m.category == *c, c).clicked() {
                                        m.category = c.clone();
                                    }
                                }
                            })
                            .response
                            .on_hover_text("The category this mutation is filed under");
                        });
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut m.description).desired_width(f32::INFINITY));
                    });
                    row.col(|ui| {
                        if ui.add(egui::Button::new("Remove").small()).on_hover_text("Delete this mutation from the table").clicked() {
                            remove = Some(i);
                        }
                    });
                });
            });
        if let Some(i) = remove {
            self.draft.mutations.remove(i);
        }
    }

    fn patterns_tab(&mut self, ui: &mut Ui, height: f32) {
        let mut remove = None;
        let categories: Vec<String> = self.draft.categories.iter().map(|c| c.name.clone()).collect();
        let rows = &mut self.draft.patterns;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(150.0))
            .column(Column::exact(130.0))
            .column(Column::exact(190.0))
            .column(Column::remainder().at_least(120.0))
            .column(Column::exact(70.0))
            .header(20.0, |mut h| {
                for t in ["Set", "Category", "Mutations", "What it is for", ""] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let p = &mut rows[i];
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut p.name).desired_width(140.0))
                            .on_hover_text("The name of the set. Editing it replaces the row");
                    });
                    row.col(|ui| {
                        ui.scope(|ui| {
                        egui::ComboBox::from_id_salt(("fcp_cat", i))
                            .width(118.0)
                            .selected_text(if p.category.is_empty() { "(none)".to_string() } else { p.category.clone() })
                            .show_ui(ui, |ui| {
                                if ui.selectable_label(p.category.is_empty(), "(none)").clicked() {
                                    p.category.clear();
                                }
                                for c in &categories {
                                    if ui.selectable_label(p.category == *c, c).clicked() {
                                        p.category = c.clone();
                                    }
                                }
                            })
                            .response
                            .on_hover_text("The category this set is filed under (Reformat Antibody lists the sets by category)");
                        });
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut p.mutations).font(egui::TextStyle::Monospace).desired_width(f32::INFINITY))
                            .on_hover_text("Mutations joined by |, such as L234A|L235A|P329G");
                    });
                    row.col(|ui| {
                        ui.add(egui::TextEdit::singleline(&mut p.description).desired_width(f32::INFINITY));
                    });
                    row.col(|ui| {
                        if ui.add(egui::Button::new("Remove").small()).on_hover_text("Delete this set from the table").clicked() {
                            remove = Some(i);
                        }
                    });
                });
            });
        if let Some(i) = remove {
            self.draft.patterns.remove(i);
        }
    }

    /// A category was renamed: the mutations filed under it follow.
    fn rename_category(&mut self, old: &str, new: &str) {
        for m in self.draft.mutations.iter_mut().filter(|m| m.category == old) {
            m.category = new.to_string();
        }
        for p in self.draft.patterns.iter_mut().filter(|p| p.category == old) {
            p.category = new.to_string();
        }
    }

    fn references_tab(&mut self, ui: &mut Ui, height: f32) {
        let mut remove = None;
        let rows = &mut self.draft.references;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(130.0))
            .column(Column::exact(74.0))
            .column(Column::exact(84.0))
            .column(Column::exact(44.0))
            .column(Column::remainder().at_least(180.0))
            .column(Column::exact(70.0))
            .header(20.0, |mut h| {
                for t in ["Reference", "Chain", "Numbered by", "Length", "Sequence", ""] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let r = &mut rows[i];
                    let fixed = DEFINING.contains(&r.name.as_str());
                    row.col(|ui| {
                        if fixed {
                            ui.label(&r.name).on_hover_text("This reference is built in and cannot be changed");
                        } else {
                            ui.add(egui::TextEdit::singleline(&mut r.name).desired_width(120.0))
                                .on_hover_text("species isotype, such as rat IgG2a. Editing the name replaces the row");
                        }
                    });
                    row.col(|ui| {
                        ui.add_enabled_ui(!fixed, |ui| {
                            egui::ComboBox::from_id_salt(("ref_chain", i))
                                .width(62.0)
                                .selected_text(r.chain.clone())
                                .show_ui(ui, |ui| {
                                    for c in ["heavy", "light"] {
                                        if ui.selectable_label(r.chain == c, c).clicked() {
                                            r.chain = c.to_string();
                                        }
                                    }
                                });
                        });
                    });
                    row.col(|ui| {
                        ui.add_enabled_ui(!fixed, |ui| {
                            egui::ComboBox::from_id_salt(("ref_via", i))
                                .width(72.0)
                                .selected_text(r.via.clone())
                                .show_ui(ui, |ui| {
                                    for v in ["heavy", "kappa", "lambda", "none"] {
                                        if ui.selectable_label(r.via == v, v).clicked() {
                                            r.via = v.to_string();
                                        }
                                    }
                                })
                                .response
                                .on_hover_text("The family that gives it its numbers: heavy (EU, through human IgG1), kappa, lambda, or none (found, not numbered)");
                        });
                    });
                    row.col(|ui| {
                        ui.label(r.sequence.len().to_string());
                    });
                    row.col(|ui| {
                        ui.add_enabled(
                            !fixed,
                            egui::TextEdit::singleline(&mut r.sequence)
                                .font(egui::TextStyle::Monospace)
                                .desired_width(f32::INFINITY),
                        )
                        .on_hover_text("The constant domains: CH1, hinge, CH2, CH3 for a heavy chain, CL for a light one");
                    });
                    row.col(|ui| {
                        if ui
                            .add_enabled(!fixed, egui::Button::new("Remove").small())
                            .on_hover_text("Delete this reference from the table")
                            .clicked()
                        {
                            remove = Some(i);
                        }
                    });
                });
            });
        if let Some(i) = remove {
            self.draft.references.remove(i);
        }
    }

    fn categories_tab(&mut self, ui: &mut Ui, height: f32) {
        let mut remove = None;
        let mut renames: Vec<(String, String)> = Vec::new();
        let used: Vec<String> = self
            .draft
            .mutations
            .iter()
            .map(|m| m.category.clone())
            .chain(self.draft.patterns.iter().map(|p| p.category.clone()))
            .collect();
        let rows = &mut self.draft.categories;
        TableBuilder::new(ui)
            .striped(true)
            .max_scroll_height(height)
            .min_scrolled_height(height)
            .column(Column::exact(190.0))
            .column(Column::exact(90.0))
            .column(Column::exact(140.0))
            .column(Column::remainder())
            .header(20.0, |mut h| {
                for t in ["Category", "Order", "Color", ""] {
                    h.col(|ui| {
                        ui.strong(t);
                    });
                }
            })
            .body(|body| {
                body.rows(24.0, rows.len(), |mut row| {
                    let i = row.index();
                    let c = &mut rows[i];
                    row.col(|ui| {
                        let before = c.name.clone();
                        let edit = ui
                            .add(egui::TextEdit::singleline(&mut c.name).desired_width(180.0))
                            .on_hover_text("The name of the category. Mutations filed under it follow the new name");
                        if edit.changed() {
                            renames.push((before, c.name.clone()));
                        }
                    });
                    row.col(|ui| {
                        ui.add(egui::DragValue::new(&mut c.order).range(0..=999))
                            .on_hover_text("Where this category sorts in lists");
                    });
                    row.col(|ui| {
                        let mut rgb = seqforge_bio::fc_hint_rgb(&c.color_hint).unwrap_or([0x9A, 0xA0, 0xA6]);
                        ui.scope(|ui| {
                            if crate::color_input::color_edit_rgb(ui, &mut rgb)
                                .on_hover_text("The color of this category's mutations in the Antibody Properties tab")
                                .changed()
                            {
                                c.color_hint = format!("#{:02X}{:02X}{:02X}", rgb[0], rgb[1], rgb[2]);
                            }
                        });
                    });
                    row.col(|ui| {
                        let in_use = used.contains(&c.name);
                        if ui
                            .add_enabled(!in_use, egui::Button::new("Remove").small())
                            .on_hover_text("Delete this category")
                            .clicked()
                        {
                            remove = Some(i);
                        }
                    });
                });
            });
        for (old, new) in renames {
            self.rename_category(&old, &new);
        }
        if let Some(i) = remove {
            self.draft.categories.remove(i);
        }
    }

    /// Why the typed new row cannot be added, if it cannot (empty = just not filled in).
    fn new_row_problem(&self) -> Option<String> {
        match self.tab {
            Tab::Mutations => {
                let n = self.new_mutation.trim();
                if n.is_empty() {
                    return Some(String::new());
                }
                if seqforge_bio::FcSubstitution::parse(n).is_none()
                    && !n.strip_prefix("del").is_some_and(|d| !d.is_empty() && d.chars().all(|c| c.is_ascii_digit()))
                {
                    return Some("Write wild-type residue, EU number and new residue, like L234A.".into());
                }
                if self.draft.mutations.iter().any(|m| m.name == n) {
                    return Some(format!("{n} is already in the table."));
                }
                if self.draft.categories.is_empty() {
                    return Some("Add a category first.".into());
                }
                None
            }
            Tab::Patterns => {
                let (n, m) = (self.new_pattern.trim(), self.new_pattern_mutations.trim());
                if n.is_empty() || m.is_empty() {
                    return Some(String::new());
                }
                if self.draft.patterns.iter().any(|p| p.name == n) {
                    return Some(format!("{n} is already in the table."));
                }
                if m.split('|').any(|s| seqforge_bio::FcSubstitution::parse(s).is_none()) {
                    return Some("Mutations are joined by |, like L234A|L235A.".into());
                }
                None
            }
            Tab::References => {
                let n = self.new_ref.name.trim();
                if n.is_empty() || self.new_ref.sequence.trim().is_empty() {
                    return Some(String::new());
                }
                if self.draft.references.iter().any(|r| r.name == n) {
                    return Some(format!("{n} is already in the table."));
                }
                if self.new_ref.chain == "light" && self.new_ref.via == "heavy" {
                    return Some("A light chain is numbered through kappa or lambda.".into());
                }
                check_reference(&self.new_ref).err()
            }
            Tab::Categories => {
                let n = self.new_category.trim();
                if n.is_empty() {
                    return Some(String::new());
                }
                if self.draft.categories.iter().any(|c| c.name == n) {
                    return Some(format!("{n} is already in the table."));
                }
                None
            }
        }
    }

    fn add_row(&mut self, ui: &mut Ui) {
        let problem = self.new_row_problem();
        let ok = problem.is_none();
        let mut clicked = false;
        ui.horizontal(|ui| {
            match self.tab {
                Tab::Mutations => {
                    ui.label("New mutation");
                    ui.add(egui::TextEdit::singleline(&mut self.new_mutation).hint_text("e.g. L234A").desired_width(110.0));
                }
                Tab::Patterns => {
                    ui.label("New set");
                    ui.add(egui::TextEdit::singleline(&mut self.new_pattern).hint_text("name").desired_width(150.0));
                    ui.add(egui::TextEdit::singleline(&mut self.new_pattern_mutations).hint_text("L234A|L235A").desired_width(200.0));
                }
                Tab::Categories => {
                    ui.label("New category");
                    ui.add(egui::TextEdit::singleline(&mut self.new_category).hint_text("name").desired_width(190.0));
                }
                Tab::References => {
                    ui.label("New");
                    ui.add(egui::TextEdit::singleline(&mut self.new_ref.name).hint_text("rat IgG1").desired_width(100.0));
                    egui::ComboBox::from_id_salt("new_ref_chain")
                        .width(60.0)
                        .selected_text(self.new_ref.chain.clone())
                        .show_ui(ui, |ui| {
                            for c in ["heavy", "light"] {
                                if ui.selectable_label(self.new_ref.chain == c, c).clicked() {
                                    self.new_ref.chain = c.to_string();
                                    self.new_ref.via = if c == "heavy" { "heavy".into() } else { "kappa".into() };
                                }
                            }
                        });
                    egui::ComboBox::from_id_salt("new_ref_via")
                        .width(64.0)
                        .selected_text(self.new_ref.via.clone())
                        .show_ui(ui, |ui| {
                            for v in ["heavy", "kappa", "lambda", "none"] {
                                if ui.selectable_label(self.new_ref.via == v, v).clicked() {
                                    self.new_ref.via = v.to_string();
                                }
                            }
                        })
                        .response
                        .on_hover_text("The family that numbers it");
                    ui.add(egui::TextEdit::singleline(&mut self.new_ref.sequence).hint_text("sequence").desired_width(180.0))
                        .on_hover_text("Paste the constant domains: CH1, hinge, CH2, CH3 for a heavy chain, CL for a light one");
                }
            }
            let add = ui.add_enabled(ok, egui::Button::new("Add"));
            clicked = add.clicked();
            if let Some(p) = &problem
                && !p.is_empty()
            {
                add.on_disabled_hover_text(p);
                ui.colored_label(ui.visuals().warn_fg_color, p);
            }
        });
        if ok && clicked {
            match self.tab {
                Tab::Mutations => {
                    let category = self.draft.categories.first().map(|c| c.name.clone()).unwrap_or_default();
                    self.draft.mutations.push(FcMutationRow {
                        name: self.new_mutation.trim().to_string(),
                        category,
                        description: String::new(),
                    });
                    self.new_mutation.clear();
                }
                Tab::Patterns => {
                    self.draft.patterns.push(FcPatternRow {
                        name: self.new_pattern.trim().to_string(),
                        mutations: self.new_pattern_mutations.trim().to_string(),
                        description: String::new(),
                        category: String::new(),
                    });
                    self.new_pattern.clear();
                    self.new_pattern_mutations.clear();
                }
                Tab::References => {
                    let mut r = self.new_ref.clone();
                    r.name = r.name.trim().to_string();
                    r.sequence = r.sequence.chars().filter(|c| !c.is_whitespace()).collect::<String>().to_ascii_uppercase();
                    self.draft.references.push(r);
                    self.new_ref.name.clear();
                    self.new_ref.sequence.clear();
                }
                Tab::Categories => {
                    let order = self.draft.categories.iter().map(|c| c.order).max().map_or(1, |m| m + 1);
                    self.draft.categories.push(FcCategoryRow {
                        name: self.new_category.trim().to_string(),
                        order,
                        color_hint: "gray".into(),
                    });
                    self.new_category.clear();
                }
            }
        }
    }

    fn footer(&mut self, ui: &mut Ui, run: Runner, cmds: &mut Vec<AppCommand>, close: &mut bool) {
        let problem = self.problem();
        let dirty = self.dirty();
        ui.horizontal(|ui| {
            if let Some(p) = &problem {
                ui.colored_label(ui.visuals().warn_fg_color, p);
            } else if let Some((ok, msg)) = &self.status {
                let c = if *ok { ui.visuals().text_color() } else { ui.visuals().error_fg_color };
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
                if ui.button("Cancel").on_hover_text("Close without saving").clicked() {
                    *close = true;
                }
                if ui
                    .add_enabled(can && dirty, egui::Button::new("Apply"))
                    .on_hover_text("Save the changes and keep the dialog open")
                    .clicked()
                {
                    self.apply(run, cmds);
                }
                let csv = match self.tab {
                    Tab::Mutations => seqforge_session::config_csv::ConfigCsv::FcMutations,
                    Tab::Patterns => seqforge_session::config_csv::ConfigCsv::FcPatterns,
                    Tab::Categories => seqforge_session::config_csv::ConfigCsv::FcCategories,
                    Tab::References => seqforge_session::config_csv::ConfigCsv::ConstantReferences,
                };
                if ui
                    .button("Reload")
                    .on_hover_text("Read the tables from their CSV files again (after editing one); unapplied changes are discarded")
                    .clicked()
                {
                    self.load(run);
                    self.status = Some((true, "Reloaded from the files.".into()));
                }
                if ui
                    .button("Open CSV")
                    .on_hover_text("Open this tab's table as a CSV file in your editor. Save it, then Reload")
                    .clicked()
                {
                    cmds.push(AppCommand::OpenCsv(csv));
                }
            });
        });
    }
}

/// Whether a reference row is acceptable: the same checks the table gets when it is read.
fn check_reference(r: &ConstantReferenceInfo) -> Result<(), String> {
    let csv = format!("name,chain,via,sequence\n\"{}\",{},{},{}\n", r.name.replace('"', "\"\""), r.chain, r.via, r.sequence);
    seqforge_bio::parse_constant_references(&csv).map(|_| ()).map_err(|e| {
        // Drop the "line 2: name: " the table reader puts in front.
        e.splitn(3, ": ").last().unwrap_or(&e).to_string()
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dialog() -> FcMutationsDialog {
        let mut d = FcMutationsDialog::new();
        d.needs_init = false;
        d.base = Tables {
            mutations: vec![
                FcMutationRow { name: "L234A".into(), category: "Silencing".into(), description: "a".into() },
                FcMutationRow { name: "N297A".into(), category: "Silencing".into(), description: "b".into() },
            ],
            patterns: vec![FcPatternRow { name: "LALA".into(), mutations: "L234A|L235A".into(), description: "x".into(), category: String::new() }],
            categories: vec![
                FcCategoryRow { name: "Silencing".into(), order: 1, color_hint: "red".into() },
                FcCategoryRow { name: "Old".into(), order: 2, color_hint: "gray".into() },
            ],
            references: Vec::new(),
        };
        d.draft = d.base.clone();
        d
    }

    #[test]
    fn references_are_added_edited_and_removed_but_the_defining_ones_stay() {
        let seq = "A".repeat(40);
        let mut d = dialog();
        let row = |name: &str, chain: &str, via: &str| ConstantReferenceInfo {
            name: name.into(),
            chain: chain.into(),
            via: via.into(),
            sequence: seq.clone(),
        };
        d.base.references = vec![row("human IgG1", "heavy", "heavy"), row("human kappa", "light", "kappa"), row("human lambda 1", "light", "lambda"), row("old", "heavy", "heavy")];
        d.draft = d.base.clone();
        assert!(d.requests().is_empty() && d.problem().is_none());
        // Add one, change one, remove one.
        d.draft.references.push(row("rat IgG1", "heavy", "heavy"));
        d.draft.references.retain(|r| r.name != "old");
        let r: Vec<String> = d.requests().iter().map(|r| format!("{r:?}")).collect();
        assert!(r.iter().any(|x| x.contains("ConstantReferenceRemove { name: \"old\"")), "{r:?}");
        assert!(r.iter().any(|x| x.contains("ConstantReferenceSet") && x.contains("rat IgG1") && x.contains("\"heavy\"")), "{r:?}");
        assert_eq!(r.len(), 2);
        // A defining reference cannot go, and a bad row or name is refused.
        d.draft.references.retain(|r| r.name != "human kappa");
        assert!(d.problem().unwrap().contains("human kappa"));
        d = dialog();
        d.draft.references = vec![row("human IgG1", "heavy", "heavy"), row("human kappa", "light", "kappa"), row("human lambda 1", "light", "lambda")];
        d.draft.references.push(row("", "heavy", "heavy"));
        assert!(d.problem().unwrap().contains("no name"));
        d.draft.references.last_mut().unwrap().name = "human IgG1".into();
        assert!(d.problem().unwrap().contains("Two references"));
        d.draft.references.last_mut().unwrap().name = "x".into();
        d.draft.references.last_mut().unwrap().sequence = "MKT".into();
        assert!(d.problem().unwrap().contains("at least"), "{:?}", d.problem());
        // The new-row line.
        d.tab = Tab::References;
        d.draft.references.pop();
        d.new_ref = row("rat IgG1", "heavy", "heavy");
        assert!(d.new_row_problem().is_none());
        d.new_ref.chain = "light".into();
        assert!(d.new_row_problem().unwrap().contains("kappa or lambda"));
        d.new_ref.via = "kappa".into();
        assert!(d.new_row_problem().is_none());
        d.new_ref.name = "human kappa".into();
        assert!(d.new_row_problem().unwrap().contains("already"));
    }

    #[test]
    fn apply_sends_only_the_differences_in_a_safe_order() {
        let mut d = dialog();
        d.draft.categories.push(FcCategoryRow { name: "New".into(), order: 3, color_hint: "blue".into() });
        d.draft.categories.retain(|c| c.name != "Old");
        d.draft.mutations.retain(|m| m.name != "N297A");
        d.draft.mutations[0].category = "New".into();
        d.draft.patterns[0].description = "changed".into();
        let r: Vec<String> = d.requests().iter().map(|r| format!("{r:?}")).collect();
        let at = |needle: &str| r.iter().position(|x| x.contains(needle)).unwrap_or_else(|| panic!("{needle} in {r:#?}"));
        // The new category exists before a mutation moves into it; the old one goes last.
        assert!(at("name: \"New\"") < at("name: \"L234A\""));
        assert!(at("name: \"L234A\"") < at("FcMutationRemove { table: \"category\", name: \"Old\""));
        assert!(r.iter().any(|x| x.contains("FcMutationRemove { table: \"mutation\", name: \"N297A\"")));
        assert!(r.iter().any(|x| x.contains("table: \"pattern\"") && x.contains("changed")));
        assert_eq!(r.len(), 5, "{r:#?}");
        // Nothing changed, nothing sent.
        assert!(dialog().requests().is_empty());
    }

    #[test]
    fn existing_rows_can_be_renamed_and_a_renamed_category_takes_its_mutations_along() {
        let mut d = dialog();
        // Rename the category: its mutations follow, and the old name is removed after the new
        // one exists and nothing uses the old one.
        d.draft.categories[0].name = "Silenced".into();
        d.rename_category("Silencing", "Silenced");
        assert!(d.draft.mutations.iter().all(|m| m.category == "Silenced"));
        assert!(d.problem().is_none());
        let r: Vec<String> = d.requests().iter().map(|r| format!("{r:?}")).collect();
        let at = |needle: &str| r.iter().position(|x| x.contains(needle)).unwrap_or_else(|| panic!("{needle} in {r:#?}"));
        assert!(at("table: \"category\", name: \"Silenced\"") < at("table: \"mutation\", name: \"L234A\""));
        assert!(at("table: \"mutation\", name: \"L234A\"") < at("FcMutationRemove { table: \"category\", name: \"Silencing\""));
        // Rename a mutation and a set: the old row goes, the new one is added.
        let mut d = dialog();
        d.draft.mutations[0].name = "L234F".into();
        d.draft.patterns[0].name = "LALA2".into();
        let r: Vec<String> = d.requests().iter().map(|r| format!("{r:?}")).collect();
        assert!(r.iter().any(|x| x.contains("FcMutationRemove { table: \"mutation\", name: \"L234A\"")));
        assert!(r.iter().any(|x| x.contains("FcMutationSet") && x.contains("L234F")));
        assert!(r.iter().any(|x| x.contains("FcMutationRemove { table: \"pattern\", name: \"LALA\"")));
        assert!(r.iter().any(|x| x.contains("FcMutationSet") && x.contains("LALA2")));
        // A new name must be valid and unique.
        d.draft.mutations[0].name = "oops".into();
        assert!(d.problem().unwrap().contains("not a mutation"));
        d.draft.mutations[0].name = "N297A".into();
        assert!(d.problem().unwrap().contains("Two mutations"));
        d = dialog();
        d.draft.categories[1].name = "Silencing".into();
        assert!(d.problem().unwrap().contains("Two categories"));
        d.draft.categories[1].name = " ".into();
        assert!(d.problem().unwrap().contains("no name"));
    }

    #[test]
    fn a_bad_draft_is_refused_and_new_rows_are_checked() {
        let mut d = dialog();
        d.draft.mutations[0].category = "Nowhere".into();
        assert!(d.problem().unwrap().contains("L234A"));
        d = dialog();
        d.draft.patterns[0].mutations = "L234A|nope".into();
        assert!(d.problem().unwrap().contains("LALA"));
        d = dialog();
        assert!(d.problem().is_none());
        d.tab = Tab::Mutations;
        d.new_mutation = "L234A".into();
        assert!(d.new_row_problem().unwrap().contains("already"));
        d.new_mutation = "oops".into();
        assert!(d.new_row_problem().unwrap().contains("wild-type"));
        d.new_mutation = "S239D".into();
        assert!(d.new_row_problem().is_none());
        d.tab = Tab::Patterns;
        d.new_pattern = "X".into();
        d.new_pattern_mutations = "S239D|bad".into();
        assert!(d.new_row_problem().is_some());
        d.new_pattern_mutations = "S239D|I332E".into();
        assert!(d.new_row_problem().is_none());
        d.tab = Tab::Categories;
        d.new_category = "Old".into();
        assert!(d.new_row_problem().unwrap().contains("already"));
    }
}
