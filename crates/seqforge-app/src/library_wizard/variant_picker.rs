//! The variant picker: a fixed-size dialog with the twenty residues grouped by property, presets,
//! and a live count, for the point-mutation library.

use std::collections::BTreeSet;

use egui::{Color32, RichText};
use seqforge_library::genetic::three_letter;
use seqforge_library::sites::{AA_GROUPS, Preset, Site};

use super::LibraryWizard;

pub struct VariantPicker {
    /// The positions the choice applies to (0-based).
    pub targets: Vec<usize>,
    pub selected: BTreeSet<u8>,
    pub include_wt: bool,
    /// Drawn at least once: a click that opened it must not also count as a click away from it.
    pub shown: bool,
}

impl VariantPicker {
    pub fn new(targets: Vec<usize>, selected: &[u8], include_wt: bool) -> VariantPicker {
        VariantPicker { targets, selected: selected.iter().copied().collect(), include_wt, shown: false }
    }
}

impl LibraryWizard {
    pub(super) fn open_picker(&mut self, targets: Vec<usize>) {
        let (selected, include_wt) = match targets.as_slice() {
            [one] => self
                .sites
                .iter()
                .find(|s| s.pos == *one)
                .map_or((Vec::new(), false), |s| (s.variants.clone(), s.include_wt)),
            _ => (Vec::new(), false),
        };
        self.picker = Some(VariantPicker::new(targets, &selected, include_wt));
    }

    pub(super) fn variant_picker_dialog(&mut self, ctx: &egui::Context) {
        let Some(mut p) = self.picker.take() else { return };
        let Some(t) = self.template_ok().cloned() else { return };
        let wts: Vec<u8> = p.targets.iter().map(|&i| t.protein[i]).collect();
        let single_wt = (wts.len() == 1).then(|| wts[0]);
        let mut apply = false;
        let mut cancel = false;
        let title = match p.targets.as_slice() {
            [one] => format!("Variants at {}{}", t.protein[*one] as char, one + 1),
            many => format!("Variants at {} positions", many.len()),
        };
        let shown = crate::modal::fixed(ctx, "Choose variants", egui::vec2(480.0, 470.0)).collapsible(false).show(ctx, |ui| {
            ui.label(RichText::new(title).strong());
            ui.add_space(4.0);
            ui.horizontal_wrapped(|ui| {
                for preset in Preset::ALL {
                    if ui.small_button(preset.label()).clicked() {
                        p.selected = preset.residues().into_iter().collect();
                    }
                }
            });
            ui.add_space(6.0);
            for (name, residues) in AA_GROUPS {
                ui.horizontal(|ui| {
                    ui.add_sized([90.0, 20.0], egui::Label::new(RichText::new(*name).weak()));
                    for &aa in *residues {
                        let on = p.selected.contains(&aa);
                        let is_wt = Some(aa) == single_wt;
                        let label = RichText::new(format!("{}", aa as char)).monospace().strong();
                        let label = if is_wt { label.color(Color32::from_rgb(214, 150, 40)) } else { label };
                        let mut tick = on;
                        if ui
                            .toggle_value(&mut tick, label)
                            .on_hover_text(format!("{}{}", three_letter(aa), if is_wt { " (wild type)" } else { "" }))
                            .clicked()
                        {
                            if tick {
                                p.selected.insert(aa);
                            } else {
                                p.selected.remove(&aa);
                            }
                        }
                    }
                });
            }
            ui.add_space(8.0);
            ui.checkbox(&mut p.include_wt, "Include the wild type as one of the choices")
                .on_hover_text("The wild type is the reference, not a variant: leave this off unless the library should keep the parent's residue at these positions");
            let mutants = |wt: u8| p.selected.iter().filter(|&&a| a != wt).count();
            let n = match single_wt {
                Some(wt) => mutants(wt) + usize::from(p.include_wt),
                None => p.selected.len() + usize::from(p.include_wt),
            };
            ui.add_space(4.0);
            ui.label(format!("{n} choice(s) at {}", if p.targets.len() == 1 { "this position" } else { "each position" }));
            if single_wt.is_none() {
                ui.weak("At each position the wild-type residue is dropped from the variants.");
            }
            ui.add_space(10.0);
            ui.horizontal(|ui| {
                if ui.add_enabled(n > 0, egui::Button::new("Add")).clicked() {
                    apply = true;
                }
                if ui.button("Cancel").clicked() {
                    cancel = true;
                }
            });
        });
        // A click anywhere outside the dialog, or Escape, dismisses it.
        if let Some(r) = shown {
            let away = p.shown && ctx.input(|i| i.pointer.any_pressed() && i.pointer.interact_pos().is_some_and(|pos| !r.response.rect.contains(pos)));
            if away || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
                cancel = true;
            }
            p.shown = true;
        }
        if apply {
            for (&pos, &wt) in p.targets.iter().zip(&wts) {
                let variants: Vec<u8> = p.selected.iter().copied().collect();
                self.add_site(Site::point(pos, wt, &variants, p.include_wt));
            }
            self.selection.clear();
        } else if !cancel {
            self.picker = Some(p);
        }
    }
}
