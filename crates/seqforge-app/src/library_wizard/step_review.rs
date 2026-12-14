//! Steps 4 and 5: the review (size, time, warnings, where to save) and the build's progress.

use egui::{Color32, RichText, Ui};
use seqforge_library::build::{HeaderScheme, Tier, duration_words, size_words, tier};
use seqforge_library::plan::OutputMode;
use seqforge_library::report::stats_paths;

use super::{LibraryWizard, count_words, thousands};

const WARN: Color32 = Color32::from_rgb(222, 160, 50);
const BAD: Color32 = Color32::from_rgb(220, 100, 80);

impl LibraryWizard {
    pub(super) fn step_review(&mut self, ui: &mut Ui) {
        let d = &self.derived;
        let degenerate = self.output == OutputMode::Degenerate;
        ui.add_space(4.0);
        egui::Grid::new("libgen_review").num_columns(2).spacing([24.0, 5.0]).show(ui, |ui| {
            let mut row = |k: &str, v: String| {
                ui.label(RichText::new(k).weak());
                ui.label(RichText::new(v).strong());
                ui.end_row();
            };
            row("Template", self.template_ok().map_or("-".into(), |t| format!("{} ({}, frame {})", t.name, t.alphabet.word(), if t.alphabet == seqforge_library::template::Alphabet::Protein { "n/a".into() } else { t.frame.label() })));
            row("Library", format!("{} · {}", self.library_type.word(), if degenerate { "degenerate sequence".to_string() } else { format!("full library, {}", self.shape.word()) }));
            row("Positions", format!("{}", self.sites.len()));
            row("Protein diversity", count_words(d.protein_div));
            row("Nucleotide diversity", count_words(d.nt_div));
            row("Sequences written", count_words(d.count));
            if !degenerate {
                row("File size", format!("{} ({} bytes{})", size_words(d.bytes), thousands(d.bytes), if self.gzip { ", before compression" } else { "" }));
                row("Estimated time", duration_words(d.secs));
            }
        });

        if !degenerate {
            let t = tier(d.count, d.bytes);
            if t != Tier::Ok {
                ui.add_space(8.0);
                let color = if t == Tier::Red { BAD } else { WARN };
                egui::Frame::group(ui.style()).stroke(egui::Stroke::new(1.5, color)).show(ui, |ui| {
                    ui.set_width(ui.available_width());
                    ui.colored_label(
                        color,
                        if t == Tier::Red {
                            format!(
                                "This is a very large library: {} sequences, {}. It will take about {} and fill the disk quickly. You can cancel while it runs.",
                                count_words(d.count),
                                size_words(d.bytes),
                                duration_words(d.secs)
                            )
                        } else {
                            format!("This is a large library: {} sequences, {}, about {}.", count_words(d.count), size_words(d.bytes), duration_words(d.secs))
                        },
                    );
                    if t == Tier::Red {
                        ui.checkbox(&mut self.confirm_large, "I understand, build it anyway");
                    }
                });
            }
        }

        // Enzymes.
        if let Some(plan) = &d.full {
            let e = &plan.enzymes;
            if !e.avoided.is_empty() {
                ui.add_space(8.0);
                ui.label(format!("Enzyme sites: {} repaired by synonymous codons.", e.repaired));
                if !e.unresolved.is_empty() {
                    ui.colored_label(WARN, format!("{} site(s) could not be avoided (listed in the statistics file).", e.unresolved.len()));
                }
                if !e.pre_existing.is_empty() {
                    ui.weak(format!("{} site(s) were already in the template and are left as they are.", e.pre_existing.len()));
                }
                if !e.junction_windows.is_empty() {
                    ui.weak("Some varied positions are close together: sequences are also checked for sites that span two of them.");
                }
            }
        }
        if let Some(p) = &d.deg {
            if !p.possible_sites.is_empty() {
                ui.add_space(8.0);
                ui.colored_label(WARN, format!("{} enzyme site(s) could arise in some members (listed in the statistics file).", p.possible_sites.len()));
            }
        }

        // File options.
        ui.add_space(10.0);
        ui.label(RichText::new("Where to save").strong());
        ui.horizontal(|ui| {
            if ui.button("Choose location…").clicked() {
                let name = self
                    .out_path
                    .as_ref()
                    .and_then(|p| p.file_name())
                    .map(|n| n.to_string_lossy().into_owned())
                    .unwrap_or_else(|| "library".into());
                let mut dlg = if degenerate {
                    crate::file_filters::save_sequence(egui_file_dialog::FileDialog::new(), false)
                } else {
                    crate::file_filters::save_fasta(egui_file_dialog::FileDialog::new())
                }
                .default_file_name(&name);
                if let Some(dir) = self.out_path.as_deref().and_then(std::path::Path::parent).or(Some(self.default_dir.as_path()).filter(|d| !d.as_os_str().is_empty())) {
                    dlg = dlg.initial_directory(dir.to_path_buf());
                }
                dlg.save_file();
                self.save_dialog = Some(dlg);
            }
            if let Some(p) = &self.out_path {
                ui.label(RichText::new(p.display().to_string()).monospace());
            }
        });
        if let Some(p) = &self.out_path {
            let (txt, json) = stats_paths(p);
            ui.weak(format!(
                "Statistics are written beside it: {} and {}",
                txt.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned()),
                json.file_name().map_or(String::new(), |n| n.to_string_lossy().into_owned())
            ));
        }

        if !degenerate {
            ui.add_space(8.0);
            ui.horizontal(|ui| {
                ui.label("Headers");
                egui::ComboBox::from_id_salt("libgen_header").selected_text(self.header.label()).width(420.0).show_ui(ui, |ui| {
                    for h in HeaderScheme::ALL {
                        ui.selectable_value(&mut self.header, h, h.label());
                    }
                });
            });
            if self.header == HeaderScheme::NameMutations && self.sites.len() > 4 {
                ui.weak("With more than four positions the mutation names get long; the index forms keep headers short.");
            }
            ui.horizontal(|ui| {
                ui.label("Line width");
                ui.add(egui::DragValue::new(&mut self.wrap).range(0..=1000).custom_formatter(|v, _| if v == 0.0 { "unwrapped".into() } else { format!("{v:.0}") }));
                ui.checkbox(&mut self.gzip, "Compress (.fasta.gz)");
            });
            // Keep the file extension in step with the compression choice.
            if let Some(p) = &mut self.out_path {
                let s = p.to_string_lossy().into_owned();
                if self.gzip && s.ends_with(".fasta") {
                    *p = format!("{s}.gz").into();
                } else if !self.gzip && s.ends_with(".fasta.gz") {
                    *p = s.trim_end_matches(".gz").to_string().into();
                }
            }
        }
        if let Some(e) = &d.error {
            ui.add_space(6.0);
            ui.colored_label(BAD, e);
        }
    }

    pub(super) fn step_progress(&mut self, ui: &mut Ui) {
        ui.add_space(10.0);
        if let Some(j) = &mut self.job {
            let frac = if j.total == 0 { 0.0 } else { (j.done as f64 / j.total as f64) as f32 };
            ui.add(egui::ProgressBar::new(frac).show_percentage().desired_width(ui.available_width() - 20.0));
            let secs = j.started.elapsed().as_secs_f64();
            let rate = if secs > 0.0 { j.done as f64 / secs } else { 0.0 };
            ui.add_space(6.0);
            ui.label(format!("{} of {} sequences · {} written", count_words(j.done), count_words(j.total), size_words(u128::from(j.bytes))));
            ui.label(format!(
                "{:.0} sequences/s · elapsed {} · {}",
                rate,
                duration_words(secs),
                j.eta.map_or("estimating the time left…".to_string(), |e| format!("about {} left", duration_words(e)))
            ));
            ui.add_space(10.0);
            let mut keep = j.keep_partial.load(std::sync::atomic::Ordering::Relaxed);
            if ui.checkbox(&mut keep, "Keep partial output on cancel").changed() {
                j.keep_partial.store(keep, std::sync::atomic::Ordering::Relaxed);
            }
            ui.horizontal(|ui| {
                if ui.add_enabled(!j.cancelling, egui::Button::new("Cancel build")).clicked() {
                    j.cancel.store(true, std::sync::atomic::Ordering::Relaxed);
                    j.cancelling = true;
                }
                if j.cancelling {
                    ui.weak("Stopping…");
                }
            });
            return;
        }
        let Some(f) = &self.finished else {
            ui.weak("Nothing is running.");
            return;
        };
        if let Some(e) = &f.error {
            ui.colored_label(BAD, format!("The build failed: {e}"));
            return;
        }
        if f.cancelled {
            ui.colored_label(WARN, format!("Cancelled after {} sequences.", count_words(f.records)));
            ui.label(if f.kept_partial { "The partial file was kept." } else { "The partial file was deleted." });
        } else {
            ui.label(RichText::new("Done").strong().size(18.0));
            ui.label(format!("{} sequence(s) · {} · {}", count_words(f.records), size_words(u128::from(f.bytes)), duration_words(f.seconds)));
        }
        if let Some(p) = &f.library {
            ui.add_space(6.0);
            ui.label(RichText::new(p.display().to_string()).monospace());
            if ui.button("Open containing folder").clicked() {
                if let Some(dir) = p.parent() {
                    let _ = open_folder(dir);
                }
            }
        }
        if let Some((txt, json)) = &f.stats {
            ui.weak(format!("Statistics: {} and {}", txt.display(), json.display()));
        }
        if f.unresolved > 0 {
            ui.colored_label(WARN, format!("{} enzyme site(s) are listed in the statistics file.", f.unresolved));
        }
    }
}

fn open_folder(dir: &std::path::Path) -> std::io::Result<()> {
    #[cfg(windows)]
    let cmd = "explorer";
    #[cfg(target_os = "macos")]
    let cmd = "open";
    #[cfg(all(not(windows), not(target_os = "macos")))]
    let cmd = "xdg-open";
    std::process::Command::new(cmd).arg(dir).spawn().map(|_| ())
}
