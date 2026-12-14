//! Step 3: the build options. For a point-mutation library: the shape (combinatorial or
//! single-mutant), the output mode, the codon design table, reverse translation and enzymes to
//! avoid. For a saturation library: the scheme, the WT base frequency and mean-load back-solve,
//! the live statistics, then the same output options. A strip of live statistics stays pinned
//! above the scrolling options.

use egui::{Color32, RichText, Ui};
use seqforge_library::build::{Tier, duration_words, size_words, tier};
use seqforge_library::genetic::triplet;
use seqforge_library::plan::OutputMode;
use seqforge_library::revtrans::fresh_seed;
use seqforge_library::sites::{LibraryType, Shape};
use seqforge_library::stats::{WtFreq, mean_load, solve_wt_freq};
use seqforge_library::template::Alphabet;

use super::{LibraryEnv, LibraryWizard, REV_SCHEMES, count_words};

const WARN: Color32 = Color32::from_rgb(222, 160, 50);
const BAD: Color32 = Color32::from_rgb(220, 100, 80);
const SCHEMES: [&str; 6] = ["NNK", "NNS", "NNN", "NDT", "DBK", "NNT"];

/// The enzyme chooser dialog's state.
pub struct EnzymePicker {
    filter: String,
    saved: Vec<(String, Vec<String>)>,
}

impl EnzymePicker {
    fn new() -> EnzymePicker {
        let lists = seqforge_session::enzyme_lists::EnzymeLists::load(&seqforge_session::enzyme_lists::default_path()).unwrap_or_default();
        EnzymePicker { filter: String::new(), saved: lists.lists.into_iter().collect() }
    }
}

impl LibraryWizard {
    pub(super) fn step_build(&mut self, ui: &mut Ui, env: &LibraryEnv) {
        self.stats_strip(ui);
        ui.separator();
        crate::modal::scroll(ui, |ui| {
            if let Some(e) = self.derived.error.clone() {
                ui.colored_label(BAD, e);
            }
            match self.library_type {
                LibraryType::Point => self.point_options(ui),
                LibraryType::Saturation => self.saturation_options(ui),
            }
            ui.add_space(8.0);
            ui.separator();
            self.output_options_ui(ui, env);
        });
    }

    // ── pinned statistics ──────────────────────────────────────────────────────────────────

    fn stats_strip(&self, ui: &mut Ui) {
        let d = &self.derived;
        let seq_len = self.template_ok().map_or(0, |t| if t.alphabet == Alphabet::Nucleotide { t.coding.len() } else { 3 * t.n_residues() });
        let variants: u128 = self.sites.iter().map(|s| match self.library_type {
            LibraryType::Point => s.choices().len() as u128,
            LibraryType::Saturation => s.scheme.as_deref().or(Some(self.saturation_default.as_str())).and_then(triplet).map_or(0, |t| {
                seqforge_library::genetic::aa_list(t.residues).iter().filter(|&&a| a != b'*').count() as u128
            }),
        }).sum();
        let degenerate = self.output == OutputMode::Degenerate;
        let items: Vec<(String, String)> = vec![
            ("Positions".into(), format!("{} · {} variants", self.sites.len(), variants)),
            (
                "Shape".into(),
                match self.library_type {
                    LibraryType::Point => self.shape.word().to_string(),
                    LibraryType::Saturation => "combinatorial".into(),
                },
            ),
            ("Protein diversity".into(), count_words(if degenerate { d.deg.as_ref().map_or(0, |p| p.protein_diversity()) } else { d.protein_div })),
            ("Nucleotide diversity".into(), count_words(if degenerate { d.deg.as_ref().map_or(0, |p| p.nucleotide_diversity()) } else { d.nt_div })),
            ("Sequence length".into(), format!("{seq_len} nt")),
            ("Output sequences".into(), count_words(d.count)),
            ("File size".into(), if degenerate { format!("{} nt (one sequence)", seq_len) } else { size_words(d.bytes) }),
            ("Build time".into(), if degenerate { "instant".into() } else { format!("≈ {}", duration_words(d.secs)) }),
        ];
        egui::Frame::group(ui.style()).show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.horizontal_wrapped(|ui| {
                for (k, v) in items {
                    ui.label(RichText::new(format!("{k}:")).weak());
                    ui.label(RichText::new(v).strong());
                    ui.add_space(10.0);
                }
            });
        });
    }

    // ── point mutation ───────────────────────────────────────────────────────────────────────

    fn point_options(&mut self, ui: &mut Ui) {
        ui.add_space(6.0);
        ui.label(RichText::new("Library shape").strong());
        let before = self.shape;
        ui.horizontal(|ui| {
            ui.radio_value(&mut self.shape, Shape::Combinatorial, "Combinatorial")
                .on_hover_text("Every combination of every position's variants (the cartesian product)");
            ui.radio_value(&mut self.shape, Shape::SingleMutant, "Single-mutant")
                .on_hover_text("One change per sequence");
        });
        if self.shape != before && self.shape == Shape::SingleMutant {
            // One degenerate sequence cannot hold single mutants.
            self.output = OutputMode::Full;
        }
        ui.checkbox(&mut self.include_parent, "Include the parental sequence as the first record").on_hover_text("Full library only");
        ui.weak(match self.shape {
            Shape::Combinatorial => "N = Π (variants at each position); the wild type counts at a position only if you included it in the variant picker.",
            Shape::SingleMutant => "N = Σ (non-wild-type variants at each position). A single-mutant library is always a full library.",
        });
    }

    // ── saturation ───────────────────────────────────────────────────────────────────────────

    fn saturation_options(&mut self, ui: &mut Ui) {
        ui.add_space(6.0);
        ui.label(RichText::new("Codon scheme").strong());
        ui.horizontal(|ui| {
            ui.label("Default for every position");
            egui::ComboBox::from_id_salt("libgen_default_scheme").selected_text(self.saturation_default.clone()).show_ui(ui, |ui| {
                for s in SCHEMES {
                    ui.selectable_value(&mut self.saturation_default, s.to_string(), s);
                }
            });
            ui.label("or custom");
            let r = ui.add(egui::TextEdit::singleline(&mut self.saturation_default).desired_width(48.0).char_limit(3));
            if r.changed() {
                self.saturation_default = self.saturation_default.to_ascii_uppercase();
            }
            if triplet(&self.saturation_default).is_none() {
                ui.colored_label(BAD, "not an IUPAC triplet");
            }
        });
        if let Some(t) = triplet(&self.saturation_default) {
            let aa: String = seqforge_library::genetic::aa_list(t.residues).iter().map(|&a| a as char).collect();
            ui.weak(format!("{} encodes {} ({} codons)", self.saturation_default, aa, t.codons.len()));
        }
        // Per-site override.
        if self.sites.len() <= 40 {
            ui.collapsing("Per-position scheme", |ui| {
                let flagged: Vec<usize> = self.derived.sat.as_ref().map(|s| s.flagged_sites.clone()).unwrap_or_default();
                let positions: Vec<usize> = self.sites.iter().map(|s| s.pos).collect();
                egui::Grid::new("libgen_site_scheme").striped(true).num_columns(3).spacing([16.0, 3.0]).show(ui, |ui| {
                    for (i, pos) in positions.iter().enumerate() {
                        let site = &mut self.sites[i];
                        let star = if flagged.contains(&i) { "*" } else { "" };
                        ui.label(RichText::new(format!("{}{}{star}", site.wt as char, pos + 1)).monospace()).on_hover_text(if star.is_empty() {
                            ""
                        } else {
                            "The wild-type codon cannot be reproduced exactly: a base of it is not allowed by this scheme"
                        });
                        let mut sel = site.scheme.clone().unwrap_or_else(|| "(default)".into());
                        egui::ComboBox::from_id_salt(("libgen_site_scheme_cb", pos)).selected_text(sel.clone()).show_ui(ui, |ui| {
                            ui.selectable_value(&mut sel, "(default)".to_string(), "(default)");
                            for s in SCHEMES {
                                ui.selectable_value(&mut sel, s.to_string(), s);
                            }
                        });
                        site.scheme = if sel == "(default)" { None } else { Some(sel) };
                        let mut custom = site.scheme.clone().unwrap_or_default();
                        if ui.add(egui::TextEdit::singleline(&mut custom).desired_width(44.0).char_limit(3).hint_text("custom")).changed() {
                            site.scheme = if custom.is_empty() { None } else { Some(custom.to_ascii_uppercase()) };
                        }
                        ui.end_row();
                    }
                });
            });
        }

        ui.add_space(8.0);
        ui.label(RichText::new("Wild-type nucleotide frequency").strong());
        self.wt_controls(ui);

        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.amber, "Amber suppression (TAG read as Gln)").on_hover_text("For phage display in a supE strain");
            ui.label("Coverage depth");
            ui.add(egui::DragValue::new(&mut self.depth).range(1.0..=100.0).speed(0.1).suffix("×"));
        });
        self.saturation_panel(ui);
    }

    fn wt_controls(&mut self, ui: &mut Ui) {
        let Some(sat) = self.derived.sat.clone() else {
            ui.weak("Add positions to see the statistics.");
            return;
        };
        let models = self.derived.models.clone();
        let uniform_f = if self.wt_fixed { self.wt_f } else { 0.25 };
        let mut f_pct = if self.wt_fixed { self.wt_f * 100.0 } else { uniform_f * 100.0 };
        let mut target = if self.wt_fixed { mean_load(&models, WtFreq::Fixed(self.wt_f), self.amber) } else { sat.mean };
        let (t0, f0) = (target, f_pct);
        ui.horizontal(|ui| {
            ui.label("WT base frequency");
            ui.add_enabled(true, egui::DragValue::new(&mut f_pct).range(0.0..=100.0).speed(0.2).suffix(" %"))
                .on_hover_text("Probability that a base stays the wild-type base, where the scheme allows it. Uniform means 1/m for each allowed base: 25% for N, 50% for K.");
            if ui.button("Uniform").on_hover_text("1/m for every allowed base").clicked() {
                self.wt_fixed = false;
                self.load_note = None;
            }
            ui.label(if self.wt_fixed { RichText::new("set").weak() } else { RichText::new("uniform (25% at N, 50% at K)").weak() });
            ui.add_space(16.0);
            ui.label("Mean substitutions per clone");
            ui.add(egui::DragValue::new(&mut target).range(0.0..=1000.0).speed(0.01).fixed_decimals(2));
        });
        if (f_pct - f0).abs() > 1e-9 {
            self.wt_fixed = true;
            self.wt_f = (f_pct / 100.0).clamp(0.0, 1.0);
            self.load_note = None;
        } else if (target - t0).abs() > 1e-9 {
            let s = solve_wt_freq(&models, target, self.amber);
            self.wt_fixed = true;
            self.wt_f = s.f;
            self.load_note = s.clamped;
        }
        ui.weak(format!("Achievable range: {:.2} to {:.2} substitutions per clone.", sat.achievable.0, sat.achievable.1));
        if let Some(n) = &self.load_note {
            ui.colored_label(WARN, n);
        }
        if !sat.flagged_sites.is_empty() {
            ui.colored_label(WARN, format!("{} site(s) marked * cannot keep their wild-type codon under this scheme.", sat.flagged_sites.len()));
        }
    }

    fn saturation_panel(&self, ui: &mut Ui) {
        let Some(s) = &self.derived.sat else { return };
        ui.add_space(8.0);
        egui::Frame::group(ui.style()).show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.label(RichText::new("Library statistics").strong());
            ui.add_space(2.0);
            ui.horizontal_wrapped(|ui| {
                let items = [
                    ("Codon-level diversity", count_words(s.codon_diversity as u128)),
                    ("Protein-level diversity", count_words(s.protein_diversity as u128)),
                    ("Mean substitutions", format!("{:.2} ± {:.2}", s.mean, s.sd)),
                    ("Stop-free clones", format!("{:.1}%", s.stop_free * 100.0)),
                    ("Parental clones", format!("{:.3}%", s.parental * 100.0)),
                    (
                        "Clones for coverage",
                        format!("{} ({:.0}× protein diversity)", count_words(s.clones_for_depth.ceil() as u128), s.depth),
                    ),
                ];
                for (k, v) in items {
                    ui.label(RichText::new(format!("{k}:")).weak());
                    ui.label(RichText::new(v).strong());
                    ui.add_space(10.0);
                }
            });
            ui.add_space(6.0);
            ui.label(RichText::new("Substitutions per clone").weak());
            histogram(ui, &s.distribution);
            ui.add_space(6.0);
            ui.label(RichText::new("Residue frequencies at the first position").weak());
            ui.horizontal_wrapped(|ui| {
                for (a, p) in &s.coverage {
                    ui.label(RichText::new(format!("{} {:.1}%", *a as char, p * 100.0)).monospace());
                }
            });
        });
    }

    // ── output ───────────────────────────────────────────────────────────────────────────────

    fn output_options_ui(&mut self, ui: &mut Ui, env: &LibraryEnv) {
        ui.add_space(6.0);
        ui.label(RichText::new("Output").strong());
        let single = self.library_type == LibraryType::Point && self.shape == Shape::SingleMutant;
        let protein = self.protein_template();
        ui.horizontal(|ui| {
            ui.add_enabled_ui(!single, |ui| {
                ui.radio_value(&mut self.output, OutputMode::Degenerate, "Degenerate sequence (default)")
                    .on_hover_text("One sequence with ambiguity codes at the chosen positions, as a .sfdna file");
            })
            .response
            .on_disabled_hover_text("A single-mutant library cannot be one degenerate sequence");
            ui.radio_value(&mut self.output, OutputMode::Full, "Full library").on_hover_text("Every sequence, enumerated, as multi-FASTA");
        });
        if self.output == OutputMode::Full {
            let d = &self.derived;
            let t = tier(d.count, d.bytes);
            let color = match t {
                Tier::Ok => Color32::GRAY,
                Tier::Amber => WARN,
                Tier::Red => BAD,
            };
            egui::Frame::group(ui.style()).stroke(egui::Stroke::new(1.0, color)).show(ui, |ui| {
                ui.set_width(ui.available_width());
                ui.colored_label(
                    color,
                    format!(
                        "Generating the full library may take several minutes and produce a large file: {} sequences, {}, about {}.",
                        count_words(d.count),
                        size_words(d.bytes),
                        duration_words(d.secs)
                    ),
                );
            });
        }

        // Host codon table: needed to reverse-translate a protein, to write the variants of a full
        // library, and to design degenerate codons.
        ui.add_space(6.0);
        ui.horizontal(|ui| {
            ui.label("Host codon usage");
            let current = env.tables.iter().find(|t| t.key == self.host).map_or(self.host.clone(), |t| t.name.clone());
            egui::ComboBox::from_id_salt("libgen_host").selected_text(current).width(260.0).show_ui(ui, |ui| {
                for t in &env.tables {
                    ui.selectable_value(&mut self.host, t.key.clone(), &t.name);
                }
            });
        });

        // Degenerate: the codon design table.
        if self.output == OutputMode::Degenerate {
            self.design_table(ui);
        }

        // Reverse translation.
        let show_revtrans = self.output == OutputMode::Full || protein;
        if show_revtrans {
            ui.add_space(8.0);
            ui.label(RichText::new("Reverse translation").strong());
            if self.output == OutputMode::Degenerate {
                ui.weak("The protein template is reverse-translated to write the positions that stay fixed.");
            } else if !protein {
                ui.weak("Unmutated codons are copied from the template; this applies to the mutated positions only.");
            }
            ui.horizontal(|ui| {
                egui::ComboBox::from_id_salt("libgen_revscheme").selected_text(REV_SCHEMES[self.rev_scheme]).width(260.0).show_ui(ui, |ui| {
                    for (i, s) in REV_SCHEMES.iter().enumerate() {
                        ui.selectable_value(&mut self.rev_scheme, i, *s);
                    }
                });
                if self.rev_scheme == 3 {
                    ui.label("Minimum usage");
                    ui.add(egui::DragValue::new(&mut self.min_usage).range(0.0..=0.5).speed(0.005).custom_formatter(|v, _| format!("{:.0} %", v * 100.0)));
                }
            });
            if self.rev_scheme != 0 {
                ui.horizontal(|ui| {
                    ui.label("Random seed");
                    if ui.add(egui::TextEdit::singleline(&mut self.seed_text).desired_width(120.0)).changed() {
                        if let Ok(s) = self.seed_text.trim().parse::<u64>() {
                            self.seed = s;
                        }
                    }
                    if ui.button("New seed").clicked() {
                        self.seed = fresh_seed() & 0xFFFF_FFFF;
                        self.seed_text = self.seed.to_string();
                    }
                    ui.weak("Recorded in the output: the same seed and inputs give the same library.");
                });
            }
        }

        // Enzymes.
        ui.add_space(8.0);
        ui.label(RichText::new("Restriction sites to avoid").strong());
        if self.output == OutputMode::Degenerate {
            ui.weak("A degenerate codon cannot be repaired without shrinking its coverage. Instead, the sites that could arise in some members are listed in the statistics file.");
        } else {
            ui.weak("Only codons chosen by the builder are changed; template codons are never altered. Sites that cannot be avoided are listed in the statistics file.");
        }
        ui.horizontal(|ui| {
            if ui.button("Choose enzymes…").clicked() {
                self.enzyme_picker = Some(EnzymePicker::new());
            }
            ui.label("or type names / IUPAC sequences, one per line:");
        });
        ui.add(
            egui::TextEdit::multiline(&mut self.typed_enzymes)
                .desired_rows(2)
                .desired_width(f32::INFINITY)
                .font(egui::TextStyle::Monospace)
                .hint_text("BsaI\nGGTCTC\nGGNCC"),
        );
        let resolved = self.derived.resolved.clone();
        if !resolved.motifs.is_empty() {
            ui.horizontal_wrapped(|ui| {
                for m in &resolved.motifs {
                    let from_picker = self.picked_enzymes.contains(&m.name);
                    let text = if m.name == m.text { m.name.clone() } else { format!("{} {}", m.name, m.text) };
                    if ui.small_button(RichText::new(format!("{text}  ×")).monospace()).on_hover_text("Remove").clicked() {
                        if from_picker {
                            self.picked_enzymes.remove(&m.name);
                        } else {
                            self.typed_enzymes = self
                                .typed_enzymes
                                .split(|c: char| c.is_whitespace() || c == ',' || c == ';')
                                .filter(|t| !t.is_empty() && !t.eq_ignore_ascii_case(&m.name))
                                .collect::<Vec<_>>()
                                .join("\n");
                        }
                    }
                }
            });
        }
        if !resolved.unknown.is_empty() {
            ui.colored_label(BAD, format!("Not an enzyme or IUPAC sequence: {}", resolved.unknown.join(", ")));
        }
    }

    fn design_table(&mut self, ui: &mut Ui) {
        let Some(plan) = self.derived.deg.clone() else { return };
        let spec = self.derived.spec.clone();
        ui.add_space(8.0);
        ui.label(RichText::new("Codon design").strong());
        ui.weak(match self.library_type {
            LibraryType::Point => "Each position's residues are covered by the best-scoring degenerate codon for the host. Off-target residues and stop codons are the cost of using one codon.",
            LibraryType::Saturation => "Each position uses its scheme.",
        });
        let mut set: Option<(usize, String)> = None;
        egui::Grid::new("libgen_design").striped(true).num_columns(9).spacing([14.0, 4.0]).show(ui, |ui| {
            for h in ["Position", "Wanted", "Codon", "Covers", "Off-target", "Stop", "Diversity", "Score", ""] {
                ui.label(RichText::new(h).strong());
            }
            ui.end_row();
            for p in &plan.positions {
                ui.label(RichText::new(format!("{}{}", p.site.wt as char, p.site.pos + 1)).monospace());
                ui.label(RichText::new(String::from_utf8_lossy(&p.targets).into_owned()).monospace());
                ui.label(RichText::new(p.choice.primary()).monospace().strong());
                ui.label(RichText::new(String::from_utf8_lossy(&p.candidate.encoded).into_owned()).monospace());
                if p.off_target.is_empty() {
                    ui.weak("none");
                } else {
                    ui.label(RichText::new(String::from_utf8_lossy(&p.off_target).into_owned()).monospace().color(WARN))
                        .on_hover_text(format!(
                            "Also encodes: {}",
                            p.off_target.iter().map(|&a| seqforge_library::genetic::three_letter(a)).collect::<Vec<_>>().join(", ")
                        ));
                }
                let stop = format!("{:.1}%", p.stop_fraction * 100.0);
                ui.label(if p.stop_fraction > 0.0 { RichText::new(stop).color(WARN) } else { RichText::new(stop).weak() });
                ui.label(format!("{} aa / {} nt", p.actual_residues, p.n_codons));
                ui.label(format!("{:.2}", p.candidate.score));
                if self.library_type == LibraryType::Point {
                    ui.menu_button("…", |ui| {
                        ui.label(RichText::new("Other designs").weak());
                        if let Some(spec) = &spec {
                            for c in seqforge_library::plan::design_for(&p.site, spec, 10) {
                                let off: String = c.off_target.iter().map(|&a| a as char).collect();
                                let text = format!("{}  score {:.2}  off-target {}", c.triplet, c.score, if off.is_empty() { "none".into() } else { off });
                                if ui.button(RichText::new(text).monospace()).clicked() {
                                    set = Some((p.site.pos, c.triplet.clone()));
                                    ui.close_menu();
                                }
                            }
                        }
                        if self.overrides.contains_key(&p.site.pos) && ui.button("Back to the best design").clicked() {
                            set = Some((p.site.pos, String::new()));
                            ui.close_menu();
                        }
                    });
                } else {
                    ui.label("");
                }
                ui.end_row();
            }
        });
        if let Some((pos, code)) = set {
            if code.is_empty() {
                self.overrides.remove(&pos);
            } else {
                self.overrides.insert(pos, code);
            }
        }
        if plan.positions.iter().any(|p| !p.off_target.is_empty()) {
            ui.colored_label(WARN, "Some positions encode residues you did not ask for (shown in colour).");
        }
    }

    // ── enzyme picker dialog ────────────────────────────────────────────────────────────────

    pub(super) fn enzyme_picker_dialog(&mut self, ctx: &egui::Context) {
        let Some(mut p) = self.enzyme_picker.take() else { return };
        let mut done = false;
        crate::modal::fixed(ctx, "Choose enzymes to avoid", egui::vec2(520.0, 540.0)).collapsible(false).show(ctx, |ui| {
            ui.horizontal(|ui| {
                ui.label("Search");
                ui.add(egui::TextEdit::singleline(&mut p.filter).desired_width(180.0));
                if ui.button("Clear selection").clicked() {
                    self.picked_enzymes.clear();
                }
            });
            ui.horizontal_wrapped(|ui| {
                ui.label(RichText::new("Add").weak());
                for (label, names) in [("Golden Gate", &["BsaI", "BsmBI", "Esp3I", "BbsI", "BpiI", "SapI"][..]), ("MoClo", &["BsaI", "BsmBI", "Esp3I"][..])] {
                    if ui.small_button(label).clicked() {
                        self.picked_enzymes.extend(names.iter().map(|s| s.to_string()));
                    }
                }
                for (name, list) in &p.saved {
                    if ui.small_button(format!("list: {name}")).clicked() {
                        self.picked_enzymes.extend(list.iter().cloned());
                    }
                }
            });
            ui.weak(format!("{} selected", self.picked_enzymes.len()));
            ui.separator();
            let needle = p.filter.to_ascii_lowercase();
            egui::ScrollArea::vertical().auto_shrink([false, false]).max_height(370.0).show(ui, |ui| {
                ui.horizontal_wrapped(|ui| {
                    for e in seqforge_restriction::all_enzymes() {
                        if !needle.is_empty() && !e.name.to_ascii_lowercase().contains(&needle) {
                            continue;
                        }
                        let mut on = self.picked_enzymes.contains(e.name);
                        let site: String = e.recognition.iter().map(|&b| b as u8 as char).collect();
                        if ui.toggle_value(&mut on, e.name).on_hover_text(site).clicked() {
                            if on {
                                self.picked_enzymes.insert(e.name.to_string());
                            } else {
                                self.picked_enzymes.remove(e.name);
                            }
                        }
                    }
                });
            });
            ui.separator();
            if ui.button("Done").clicked() {
                done = true;
            }
        });
        if !done {
            self.enzyme_picker = Some(p);
        }
    }
}

/// A small bar chart: P(k substitutions).
fn histogram(ui: &mut Ui, dist: &[f64]) {
    let h = 70.0;
    let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width().min(560.0), h + 16.0), egui::Sense::hover());
    let p = ui.painter_at(rect);
    let n = dist.len().max(1);
    let w = (rect.width() / n as f32).min(34.0);
    let max = dist.iter().cloned().fold(0.0f64, f64::max).max(1e-12);
    let color = ui.visuals().selection.bg_fill;
    for (k, &v) in dist.iter().enumerate() {
        let bh = (v / max) as f32 * h;
        let x = rect.left() + k as f32 * w;
        let bar = egui::Rect::from_min_max(egui::pos2(x + 2.0, rect.top() + h - bh), egui::pos2(x + w - 2.0, rect.top() + h));
        p.rect_filled(bar, 1.0, color);
        p.text(egui::pos2(x + w * 0.5, rect.top() + h + 2.0), egui::Align2::CENTER_TOP, k.to_string(), egui::FontId::monospace(9.0), ui.visuals().weak_text_color());
        if bh > 12.0 {
            p.text(egui::pos2(x + w * 0.5, bar.top() + 1.0), egui::Align2::CENTER_TOP, format!("{:.0}", v * 100.0), egui::FontId::monospace(8.0), ui.visuals().strong_text_color());
        }
    }
}
