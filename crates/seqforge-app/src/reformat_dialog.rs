//! **Tools → Reformat Antibody…**: give an antibody's constant region another isotype and chosen
//! mutations, as a new document.
//!
//! The dialog is the `reformat-info` and `reformat` verbs: it reads what the document and the
//! mutation tables offer with the first, checks its inputs with `reformat --check` every time one
//! changes, and **Reformat** sends `reformat`. The cut point (where the new constant region
//! replaces the old) is shown on the sequence and can be moved; any problem is listed and
//! stops the reformat.

use std::collections::BTreeSet;

use egui::{RichText, Ui};
use seqforge_core::{
    FcCategoryRow, FcPatternRow, ReformatIsotypeInfo, ReformatRegionInfo, ViewId, ViewerRequest, ViewerResponse,
};

use crate::command::AppCommand;

/// Runs a verb and gives back its response or an error message.
pub type Runner<'a> = &'a mut dyn FnMut(ViewerRequest) -> Result<ViewerResponse, String>;

/// How many residues of context are shown on each side of a cut.
const CONTEXT: usize = 14;

/// What the last check said.
#[derive(Debug, Clone, Default)]
struct Checked {
    errors: Vec<String>,
    /// The summary lines of a good check.
    summary: Vec<String>,
    /// The EU numbers of what the cut replaces.
    replaced: Option<(String, String)>,
}

/// The dialog's state.
pub struct ReformatDialog {
    view: ViewId,
    /// The sequence being reformatted.
    text: Vec<u8>,
    name: String,
    regions: Vec<ReformatRegionInfo>,
    isotypes: Vec<ReformatIsotypeInfo>,
    patterns: Vec<FcPatternRow>,
    /// The categories the patterns are listed under, in order.
    categories: Vec<FcCategoryRow>,
    /// What the sequence's make-up says (a CrossMab chain).
    notes: Vec<String>,
    /// What could not be loaded (not an antibody, no config…).
    problem: Option<String>,
    // The choices.
    region: usize,
    isotype: String,
    selected: BTreeSet<String>,
    mutations: String,
    /// CrossMab: swap CH1 and CL (the cut is then set by the swap).
    crossmab: bool,
    /// The heavy isotype of a CrossMab heavy chain's hinge and Fc.
    heavy_isotype: String,
    /// A spacer to put before the new region (blank: none, or the CrossMab one).
    spacer: String,
    /// The cut, 0-based `[start, end)`.
    cut_start: usize,
    cut_end: usize,
    new_name: String,
    /// The inputs the last check was made for, and its answer.
    checked_for: Option<String>,
    checked: Checked,
    /// What the last good check said was replaced, `[start, end)` (a CrossMab swap sets its own cut).
    checked_cut: (usize, usize),
    needs_init: bool,
}

impl ReformatDialog {
    /// Open on the protein in `view` (its sequence and name).
    pub fn new(view: ViewId, name: String, text: Vec<u8>) -> Self {
        Self {
            view,
            text,
            name,
            regions: Vec::new(),
            isotypes: Vec::new(),
            patterns: Vec::new(),
            categories: Vec::new(),
            notes: Vec::new(),
            problem: None,
            region: 0,
            isotype: String::new(),
            selected: BTreeSet::new(),
            mutations: String::new(),
            crossmab: false,
            heavy_isotype: seqforge_bio::CROSSMAB_DEFAULT_HEAVY.to_string(),
            spacer: String::new(),
            cut_start: 0,
            cut_end: 0,
            new_name: String::new(),
            checked_for: None,
            checked: Checked::default(),
            checked_cut: (0, 0),
            needs_init: true,
        }
    }

    fn target(&self) -> seqforge_core::Target {
        seqforge_core::Target::view(self.view)
    }

    fn load(&mut self, run: Runner) {
        match run(ViewerRequest::ReformatInfo { target: self.target() }) {
            Ok(ViewerResponse::ReformatInfo { regions, isotypes, patterns, notes }) => {
                self.notes = notes;
                self.problem = regions.is_empty().then(|| {
                    "No constant region was found in this sequence, so there is nothing to reformat. \
                     This tool works on antibody sequences."
                        .to_string()
                });
                self.regions = regions;
                self.isotypes = isotypes;
                self.patterns = patterns;
                self.region = 0;
                self.reset_to_region();
                if let Ok(ViewerResponse::FcMutations { mut categories, .. }) = run(ViewerRequest::FcMutations) {
                    categories.sort_by_key(|c| c.order);
                    self.categories = categories;
                }
            }
            Ok(_) => self.problem = Some("Unexpected answer from reformat-info.".into()),
            Err(e) => self.problem = Some(e),
        }
    }

    /// Start from the chosen region as it is: its cut, and for a CrossMab chain CrossMab already on
    /// with the isotypes it has (a plain chain starts as itself).
    fn reset_to_region(&mut self) {
        let Some(r) = self.regions.get(self.region).cloned() else { return };
        self.cut_start = r.start;
        self.cut_end = r.end;
        self.crossmab = r.kind != "plain";
        self.isotype = match r.kind.as_str() {
            "crossmab-heavy" => r.light_reference.clone().unwrap_or_else(|| r.reference.clone()),
            "crossmab-light" => r.heavy_reference.clone().unwrap_or_else(|| r.reference.clone()),
            _ => r.reference.clone(),
        };
        self.heavy_isotype = r
            .heavy_reference
            .clone()
            .filter(|h| self.isotypes.iter().any(|i| &i.name == h && i.chain == "heavy"))
            .unwrap_or_else(|| seqforge_bio::CROSSMAB_DEFAULT_HEAVY.to_string());
    }

    /// Whether a CrossMab built from the chosen region is a heavy chain (a CL, then the hinge and
    /// Fc) rather than a light chain (a CH1): by what the region is, else by its variable
    /// domain, else by its constant region.
    fn heavy_side(&self) -> bool {
        match self.regions.get(self.region) {
            Some(r) => match (r.kind.as_str(), r.variable.as_deref()) {
                ("crossmab-heavy", _) => true,
                ("crossmab-light", _) => false,
                (_, Some("H")) => true,
                (_, Some(_)) => false,
                _ => r.chain == "heavy",
            },
            None => true,
        }
    }

    /// The `reformat` request for what is chosen.
    fn request(&self, check: bool) -> ViewerRequest {
        let region = self.regions.get(self.region);
        ViewerRequest::Reformat {
            isotype: self.isotype.clone(),
            pattern: self.selected.iter().cloned().collect(),
            mutation: if self.mutations.trim().is_empty() { Vec::new() } else { vec![self.mutations.clone()] },
            region: Some(self.region + 1),
            // Only a cut that differs from the region's own is sent.
            cut_start: region.filter(|r| r.start != self.cut_start).map(|_| self.cut_start),
            cut_end: region.filter(|r| r.end != self.cut_end).map(|_| self.cut_end),
            replace: None,
            take: None,
            crossmab: self.crossmab,
            heavy_isotype: (self.crossmab && self.heavy_side()).then(|| self.heavy_isotype.clone()),
            spacer: (!self.spacer.trim().is_empty()).then(|| self.spacer.trim().to_string()),
            name: (!self.new_name.trim().is_empty()).then(|| self.new_name.trim().to_string()),
            check,
            target: self.target(),
        }
    }

    /// Check the inputs again when any of them changed.
    fn check(&mut self, run: Runner) {
        let key = format!("{:?}", self.request(true));
        if self.checked_for.as_deref() == Some(key.as_str()) {
            return;
        }
        self.checked_for = Some(key);
        self.checked = match run(self.request(true)) {
            Ok(ViewerResponse::Reformatted {
                errors,
                spacer_added,
                length,
                inserted_start,
                inserted_end,
                new_first,
                new_last,
                replaced_first,
                replaced_last,
                mutations,
                cut_start,
                cut_end,
                ..
            }) => {
                let mut summary = Vec::new();
                if errors.is_empty() {
                    self.checked_cut = (cut_start, cut_end);
                    summary.push(format!(
                        "Replaces residues {}\u{2013}{} with {} residues of {} (EU {}\u{2013}{}).",
                        cut_start + 1,
                        cut_end,
                        inserted_end - inserted_start,
                        self.isotype,
                        new_first.clone().unwrap_or_default(),
                        new_last.clone().unwrap_or_default(),
                    ));
                    if !spacer_added.is_empty() {
                        summary.push(format!("Adds the spacer {spacer_added} before it."));
                    }
                    summary.push(format!("The new sequence has {length} residues."));
                    if !mutations.is_empty() {
                        summary.push(format!("Mutations: {}.", mutations.join(", ")));
                    }
                }
                Checked {
                    errors,
                    summary,
                    replaced: replaced_first.zip(replaced_last),
                }
            }
            Ok(_) => Checked { errors: vec!["Unexpected answer from reformat.".into()], ..Default::default() },
            Err(e) => Checked { errors: vec![e], ..Default::default() },
        };
    }

    /// A residue span as text, for the cut preview.
    fn span(&self, a: usize, b: usize) -> String {
        String::from_utf8_lossy(&self.text[a.min(self.text.len())..b.min(self.text.len())]).into_owned()
    }

    /// The sequence around one end of the cut: what stays, a marker, what goes.
    fn context_line(&self, ui: &mut Ui, label: &str, at: usize, replaced_after: bool) {
        let accent = ui.visuals().warn_fg_color;
        let before = self.span(at.saturating_sub(CONTEXT), at);
        let after = self.span(at, at + CONTEXT);
        let mut job = egui::text::LayoutJob::default();
        let font = egui::TextStyle::Monospace.resolve(ui.style());
        let normal = ui.visuals().text_color();
        let (left_color, right_color) = if replaced_after { (normal, accent) } else { (accent, normal) };
        let mut add = |text: &str, color: egui::Color32| {
            job.append(text, 0.0, egui::TextFormat { font_id: font.clone(), color, ..Default::default() });
        };
        add(if at > CONTEXT { "\u{2026}" } else { "" }, normal);
        add(&format!("{before:>CONTEXT$}"), left_color);
        add(" \u{2502} ", normal);
        add(&after, right_color);
        add(if at + CONTEXT < self.text.len() { "\u{2026}" } else { "" }, normal);
        ui.horizontal(|ui| {
            ui.label(label);
            ui.label(job);
        });
    }

    /// A number field for a 1-based residue position, with − and + buttons.
    fn position(ui: &mut Ui, value: &mut usize, min: usize, max: usize, tip: &str) {
        let mut shown = *value + 1;
        if ui.small_button("\u{2212}").on_hover_text("One residue earlier").clicked() && shown > min + 1 {
            shown -= 1;
        }
        ui.add(egui::DragValue::new(&mut shown).range(min + 1..=max + 1).speed(0.2)).on_hover_text(tip);
        if ui.small_button("+").on_hover_text("One residue later").clicked() && shown < max + 1 {
            shown += 1;
        }
        *value = shown - 1;
    }

    /// Draw the dialog. Returns `false` once it should close.
    pub fn show(&mut self, ctx: &egui::Context, run: Runner, cmds: &mut Vec<AppCommand>) -> bool {
        if self.needs_init {
            self.needs_init = false;
            self.load(run);
        }
        let mut open = true;
        let mut close = false;
        let mut go = false;
        crate::modal::fixed(ctx, "Reformat Antibody", egui::vec2(680.0, 700.0))
            .open(&mut open)
            .show(ctx, |ui| {
                if let Some(p) = &self.problem {
                    ui.add_space(6.0);
                    ui.colored_label(ui.visuals().warn_fg_color, p);
                    ui.add_space(8.0);
                    if ui.button("Close").on_hover_text("Close this window").clicked() {
                        close = true;
                    }
                    return;
                }
                self.body(ui, run, &mut go, &mut close);
            });
        if go {
            cmds.push(AppCommand::Viewer(self.request(false)));
            return false;
        }
        open && !close
    }

    fn body(&mut self, ui: &mut Ui, run: Runner, go: &mut bool, close: &mut bool) {
        ui.label(RichText::new(format!("Reformatting {}", self.name)).strong());
        ui.weak("Keeps the variable domain; the constant region from the cut point on is replaced, as a new document.");
        ui.add_space(6.0);

        // Which constant region (only when there is more than one).
        if self.regions.len() > 1 {
            ui.horizontal(|ui| {
                ui.label("Constant region");
                egui::ComboBox::from_id_salt("reformat_region")
                    .selected_text(self.region_label(self.region))
                    .show_ui(ui, |ui| {
                        for i in 0..self.regions.len() {
                            if ui.selectable_label(self.region == i, self.region_label(i)).clicked() && self.region != i {
                                self.region = i;
                                self.reset_to_region();
                            }
                        }
                    })
                    .response
                    .on_hover_text("The sequence has more than one constant region: choose the one to replace");
            });
        } else if let Some(r) = self.regions.first() {
            ui.label(format!(
                "Now: {} ({}), EU {}\u{2013}{}, residues {}\u{2013}{}",
                r.reference,
                r.chain,
                r.first_label,
                r.last_label,
                r.start + 1,
                r.end
            ));
        }

        // What the make-up says (a CrossMab chain), so it is known before anything is changed.
        for n in &self.notes {
            ui.colored_label(ui.visuals().warn_fg_color, n);
        }

        let mut crossmab = self.crossmab;
        let toggled = ui
            .checkbox(&mut crossmab, "CrossMab: swap CH1 and CL")
            .on_hover_text(
                "Make a CrossMab chain: a heavy chain gets a light-chain CL in place of its CH1 (after a short \
                 spacer) with the hinge and Fc of a heavy isotype after it; a light chain gets the CH1 of a \
                 heavy isotype in place of its CL. The whole constant region is replaced, so a chain that is \
                 already a CrossMab can be reformatted too; untick it to make an ordinary chain again.",
            )
            .changed();
        if toggled {
            self.set_crossmab(crossmab);
        }

        // The new isotype: any reference constant region, whatever the variable domain was. For a
        // CrossMab it is the swapped domain's: a light chain's CL on a heavy chain, a heavy
        // isotype's CH1 on a light chain.
        let heavy_side = self.heavy_side();
        let (label, only) = match (self.crossmab, heavy_side) {
            (false, _) => ("New isotype", None),
            (true, true) => ("CL isotype", Some("light")),
            (true, false) => ("CH1 isotype", Some("heavy")),
        };
        ui.horizontal(|ui| {
            ui.label(label);
            egui::ComboBox::from_id_salt("reformat_isotype")
                .selected_text(self.isotype.clone())
                .width(220.0)
                .show_ui(ui, |ui| {
                    let count = self.isotypes.iter().filter(|i| only.is_none_or(|c| i.chain == c)).count();
                    let f = crate::combo_filter::filter_box(ui, count);
                    for i in self.isotypes.iter().filter(|i| only.is_none_or(|c| i.chain == c) && crate::combo_filter::matches(&f, &i.name)) {
                        if ui.selectable_label(self.isotype == i.name, format!("{}  ({})", i.name, i.chain)).clicked() {
                            self.isotype = i.name.clone();
                        }
                    }
                })
                .response
                .on_hover_text("Any isotype can go on any variable domain, heavy or light");
        });
        if self.crossmab && heavy_side {
            ui.horizontal(|ui| {
                ui.label("Hinge and Fc isotype");
                egui::ComboBox::from_id_salt("reformat_heavy_isotype")
                    .selected_text(self.heavy_isotype.clone())
                    .width(220.0)
                    .show_ui(ui, |ui| {
                        for i in self.isotypes.iter().filter(|i| i.chain == "heavy") {
                            if ui.selectable_label(self.heavy_isotype == i.name, &i.name).clicked() {
                                self.heavy_isotype = i.name.clone();
                            }
                        }
                    })
                    .response
                    .on_hover_text("The heavy isotype of the hinge, CH2 and CH3 after the CL (human IgG1 is the usual CrossMab)");
            });
        }
        if self.crossmab {
            ui.horizontal(|ui| {
                ui.label("Spacer");
                ui.add(
                    egui::TextEdit::singleline(&mut self.spacer)
                        .hint_text("blank: SAS on a heavy chain, SS on a light chain")
                        .desired_width(300.0),
                )
                .on_hover_text(
                    "The short spacer between the variable domain and the swapped domain. It is added \
                     unless the sequence already ends with it; type another to use it instead.",
                );
            });
        }

        // The cut.
        ui.add_space(6.0);
        ui.separator();
        ui.label(RichText::new("Cut point").strong());
        let len = self.text.len();
        ui.horizontal(|ui| {
            ui.label("Replace from residue");
            Self::position(ui, &mut self.cut_start, 0, len.saturating_sub(1), "First residue replaced: the junction with the variable domain");
            ui.label("to");
            let min = self.cut_start;
            let mut end = self.cut_end.saturating_sub(1);
            Self::position(ui, &mut end, min, len.saturating_sub(1), "Last residue replaced");
            self.cut_end = end + 1;
            if ui
                .small_button("Reset")
                .on_hover_text("Put the cut back where the constant region starts and ends")
                .clicked()
            {
                if let Some(r) = self.regions.get(self.region) {
                    self.cut_start = r.start;
                    self.cut_end = r.end;
                }
            }
        });
        if self.cut_end <= self.cut_start {
            self.cut_end = (self.cut_start + 1).min(len);
        }
        self.context_line(ui, "Start of the cut: ", self.cut_start, true);
        self.context_line(ui, "End of the cut:   ", self.cut_end, false);
        if let Some((a, b)) = &self.checked.replaced {
            ui.weak(format!("Replaces EU {a}\u{2013}{b} of the current constant region."));
        }

        // Mutations: patterns and typed.
        ui.add_space(6.0);
        ui.separator();
        ui.label(RichText::new("Mutations").strong());
        ui.label("Patterns (from Tools \u{2192} Mutation Settings):");
        // The patterns, listed under their categories (in the categories' order; sets with no
        // category, or one that no longer exists, last).
        let mut groups: Vec<(String, egui::Color32, Vec<usize>)> = Vec::new();
        for c in &self.categories {
            let rgb = seqforge_bio::fc_hint_rgb(&c.color_hint).unwrap_or([0x9A, 0xA0, 0xA6]);
            let members: Vec<usize> =
                self.patterns.iter().enumerate().filter(|(_, p)| p.category == c.name).map(|(i, _)| i).collect();
            if !members.is_empty() {
                groups.push((c.name.clone(), egui::Color32::from_rgb(rgb[0], rgb[1], rgb[2]), members));
            }
        }
        let others: Vec<usize> = self
            .patterns
            .iter()
            .enumerate()
            .filter(|(_, p)| !self.categories.iter().any(|c| c.name == p.category))
            .map(|(i, _)| i)
            .collect();
        if !others.is_empty() {
            groups.push(("Other".to_string(), ui.visuals().weak_text_color(), others));
        }
        egui::ScrollArea::vertical().max_height(150.0).id_salt("reformat_patterns").show(ui, |ui| {
            for (name, color, members) in &groups {
                ui.label(RichText::new(name).strong().color(*color));
                ui.horizontal_wrapped(|ui| {
                    for &i in members {
                        let p = &self.patterns[i];
                        let mut on = self.selected.contains(&p.name);
                        let tip = format!("{}\n{}", p.mutations.replace('|', ", "), p.description);
                        if ui.checkbox(&mut on, &p.name).on_hover_text(tip).changed() {
                            if on {
                                self.selected.insert(p.name.clone());
                            } else {
                                self.selected.remove(&p.name);
                            }
                        }
                    }
                });
            }
        });
        ui.horizontal(|ui| {
            ui.label("Individual");
            ui.add(
                egui::TextEdit::singleline(&mut self.mutations)
                    .hint_text("L234A, del447, insG264")
                    .desired_width(380.0),
            )
            .on_hover_text(
                "Read against the new isotype's wild type, in EU numbering: L234A substitutes, del447 or \
                 delK447 deletes, insG264 inserts a G after 264. Separate with commas.",
            );
        });
        ui.horizontal(|ui| {
            ui.label("Name");
            ui.add(
                egui::TextEdit::singleline(&mut self.new_name)
                    .hint_text("blank = the original's name with the isotype")
                    .desired_width(380.0),
            )
            .on_hover_text("The new document's name");
        });

        // The check.
        self.check(run);
        ui.add_space(6.0);
        ui.separator();
        egui::ScrollArea::vertical().max_height(90.0).id_salt("reformat_check").show(ui, |ui| {
            for e in &self.checked.errors {
                ui.colored_label(ui.visuals().error_fg_color, e);
            }
            for s in &self.checked.summary {
                ui.label(s);
            }
        });
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            let ok = self.checked.errors.is_empty() && self.checked_for.is_some();
            if ui
                .add_enabled(ok, egui::Button::new("Reformat"))
                .on_hover_text("Make the new document (the reformat verb); the original is untouched")
                .on_disabled_hover_text("Fix the problems listed above first")
                .clicked()
            {
                *go = true;
            }
            if ui.button("Cancel").on_hover_text("Close without making anything").clicked() {
                *close = true;
            }
        });
    }

    /// Turn CrossMab on or off. On, the new isotype becomes the swapped domain's: a light chain's
    /// CL on a heavy chain (kappa), a heavy isotype's CH1 on a light chain (IgG1). Off, it is
    /// an ordinary chain's isotype again (IgG1 for a heavy chain, kappa for a light one).
    fn set_crossmab(&mut self, on: bool) {
        self.crossmab = on;
        let heavy_side = self.heavy_side();
        // The chain type the isotype must be, and the one to start from when it is not.
        let (want, preferred) = match (on, heavy_side) {
            (true, true) | (false, false) => ("light", "human kappa"),
            (true, false) | (false, true) => ("heavy", seqforge_bio::CROSSMAB_DEFAULT_HEAVY),
        };
        if !self.isotypes.iter().any(|i| i.name == self.isotype && i.chain == want) {
            let pick = self
                .isotypes
                .iter()
                .find(|i| i.name == preferred)
                .or_else(|| self.isotypes.iter().find(|i| i.chain == want));
            if let Some(i) = pick {
                self.isotype = i.name.clone();
            }
        }
    }
    fn region_label(&self, i: usize) -> String {
        self.regions.get(i).map_or_else(String::new, |r| {
            format!("{} \u{2013} residues {}\u{2013}{} (EU {}\u{2013}{})", r.reference, r.start + 1, r.end, r.first_label, r.last_label)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::{Molecule, Topology};
    use seqforge_session::{Bio, NullHost, Workspace, execute};

    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDYWGQGTLVTVSS";

    /// The dialog, its verbs run against a workspace holding one IgG1 heavy chain.
    fn setup() -> (Workspace, ReformatDialog) {
        let c = seqforge_bio::constant_reference("human IgG1").unwrap();
        let text = format!("{VH}{c}").into_bytes();
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as("mAb".into(), text.clone(), Topology::Linear, Molecule::Protein);
        (ws, ReformatDialog::new(vid, "mAb".into(), text))
    }

    fn frame(d: &mut ReformatDialog, ws: &mut Workspace, cmds: &mut Vec<AppCommand>) {
        let ctx = egui::Context::default();
        let mut run = |req: ViewerRequest| {
            execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response).map_err(|e| e.to_string())
        };
        let _ = ctx.run(egui::RawInput::default(), |ctx| {
            d.show(ctx, &mut run, cmds);
        });
    }

    #[test]
    fn it_opens_on_the_constant_region_and_checks_what_is_chosen() {
        let (mut ws, mut d) = setup();
        let mut cmds = Vec::new();
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.problem.is_none());
        assert_eq!((d.cut_start, d.isotype.as_str()), (VH.len(), "human IgG1"));
        assert!(d.checked.errors.is_empty() && !d.checked.summary.is_empty(), "{:?}", d.checked);
        // LALA does not fit IgG4: the problem is listed and Reformat is not offered.
        d.isotype = "human IgG4".into();
        d.selected.insert("LALA".into());
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.checked.errors.iter().any(|e| e.contains("L234A")), "{:?}", d.checked);
        assert!(cmds.is_empty());
        // Fixed by a pattern that fits, or by not asking for it.
        d.selected.clear();
        d.mutations = "delK447".into();
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.checked.errors.is_empty(), "{:?}", d.checked);
    }

    /// CrossMab picks the partner's constant region and sets its own cut; the patterns are
    /// listed by category.
    #[test]
    fn crossmab_sets_the_partner_isotype_and_patterns_have_categories() {
        let (mut ws, mut d) = setup();
        let mut cmds = Vec::new();
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.patterns.iter().any(|p| p.name == "LALA" && p.category == "Fc silencing"), "{:?}", d.patterns);
        assert!(d.categories.iter().any(|c| c.name == "Fc silencing"));
        d.set_crossmab(true);
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.isotypes.iter().any(|i| i.name == d.isotype && i.chain == "light"), "{}", d.isotype);
        assert!(d.checked.errors.is_empty(), "{:?}", d.checked);
        assert_eq!((d.checked.replaced.clone()).map(|(a, b)| (a, b)), Some(("118".into(), "447".into())));
        let ViewerRequest::Reformat { cut_start, cut_end, crossmab, heavy_isotype, .. } = d.request(false) else { panic!() };
        assert!(crossmab && cut_start.is_none() && cut_end.is_none());
        assert_eq!(heavy_isotype.as_deref(), Some("human IgG1"), "IgG1 for the hinge and Fc unless another is chosen");
    }

    /// A chain that is already a CrossMab opens as one (spacer in the cut, whole constant region),
    /// and unticking CrossMab makes it an ordinary IgG again.
    #[test]
    fn a_crossmab_chain_opens_as_one_and_can_be_made_ordinary() {
        let heavy_c = "SASVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGECDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";
        let text = format!("{VH}{heavy_c}").into_bytes();
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as("cm".into(), text.clone(), Topology::Linear, Molecule::Protein);
        let mut d = ReformatDialog::new(vid, "cm".into(), text.clone());
        let mut cmds = Vec::new();
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.crossmab && d.isotype == "human kappa" && d.heavy_isotype == "human IgG1", "{} {}", d.isotype, d.heavy_isotype);
        assert_eq!((d.cut_start, d.cut_end), (VH.len(), text.len()), "the spacer and everything to the end");
        assert!(d.checked.errors.is_empty(), "{:?}", d.checked);
        // Untick: an ordinary IgG1 replaces the whole of it.
        d.set_crossmab(false);
        assert_eq!(d.isotype, "human IgG1");
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.checked.errors.is_empty(), "{:?}", d.checked);
        assert_eq!(d.checked_cut, (VH.len(), text.len()));
    }

    #[test]
    fn the_cut_point_is_sent_only_when_moved() {
        let (mut ws, mut d) = setup();
        let mut cmds = Vec::new();
        frame(&mut d, &mut ws, &mut cmds);
        let ViewerRequest::Reformat { cut_start, cut_end, .. } = d.request(false) else { panic!() };
        assert!(cut_start.is_none() && cut_end.is_none());
        d.cut_start += 3;
        let ViewerRequest::Reformat { cut_start, .. } = d.request(false) else { panic!() };
        assert_eq!(cut_start, Some(VH.len() + 3));
    }

    #[test]
    fn a_sequence_without_a_constant_region_says_so() {
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as("p".into(), b"MKTAYIAKQRQISFVK".to_vec(), Topology::Linear, Molecule::Protein);
        let mut d = ReformatDialog::new(vid, "p".into(), b"MKTAYIAKQRQISFVK".to_vec());
        let mut cmds = Vec::new();
        frame(&mut d, &mut ws, &mut cmds);
        assert!(d.problem.as_deref().is_some_and(|p| p.contains("antibody")), "{:?}", d.problem);
    }
}
