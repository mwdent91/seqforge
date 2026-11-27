//! **File → Assembly Wizard…**: the wizard over the `assembly-design` verb.
//!
//! Pick the method (restriction digest and ligation, Golden Gate, or Gibson), then the parts in
//! the order they join, backbone first: for each, the document and how it is made (the whole
//! sequence, a digest, or a PCR with primers designed for it). **Preview** shows what the
//! method needs: the overhangs or overlaps at each junction (with Golden Gate fidelity and the
//! Tm of a Gibson overlap), the primers to order with their tails, and the product. **Build**
//! adds the primers to the source documents and opens the product.

use std::path::Path;

use egui::{RichText, Ui};
use egui_extras::{Column, TableBuilder};
use egui_file_dialog::FileDialog;
use seqforge_core::{AssemblyJunctionInfo, AssemblyPartInfo, AssemblyProductInfo, DesignedPrimerInfo, ViewerRequest, ViewerResponse};

use crate::align_dialog::{DocChoice, Runner};
use crate::protein_dialogs::Outcome;

/// The Type IIs enzymes Golden Gate can use, those that leave an overhang: the usual ones
/// first, then the rest in name order.
fn golden_gate_enzymes() -> (Vec<String>, Vec<String>) {
    const COMMON: [&str; 6] = ["BsaI", "BsmBI", "BbsI", "SapI", "Esp3I", "PaqCI"];
    let all: Vec<String> = seqforge_bio::enzyme_catalog()
        .into_iter()
        .filter(|e| e.type_iis && e.overhang_len.is_some_and(|n| n > 0))
        .map(|e| e.name)
        .collect();
    let common: Vec<String> = COMMON
        .iter()
        .filter_map(|c| all.iter().find(|e| e.eq_ignore_ascii_case(c)).cloned())
        .collect();
    let mut others: Vec<String> = all.into_iter().filter(|e| !common.contains(e)).collect();
    others.sort_by_key(|e| e.to_ascii_lowercase());
    (common, others)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Method {
    Ligate,
    GoldenGate,
    Gibson,
}

impl Method {
    fn word(self) -> &'static str {
        match self {
            Method::Ligate => "ligate",
            Method::GoldenGate => "golden-gate",
            Method::Gibson => "gibson",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum How {
    Whole,
    Digest,
    Pcr,
}

/// One row of the parts list.
#[derive(Clone)]
struct PartForm {
    /// An open document (`buffer:<n>`) or a file path.
    source: String,
    how: How,
    /// PCR region, counting from 1 (blank: all of it).
    start: String,
    end: String,
    /// Enzymes for a ligation: the part's two ends (for the backbone, the enzymes of the
    /// insert's 5' and 3' ends).
    five: String,
    three: String,
}

impl PartForm {
    fn new(source: String, how: How) -> Self {
        Self { source, how, start: String::new(), end: String::new(), five: String::new(), three: String::new() }
    }
}

/// What the last preview found.
struct Preview {
    parts: Vec<AssemblyPartInfo>,
    junctions: Vec<AssemblyJunctionInfo>,
    primers: Vec<DesignedPrimerInfo>,
    product: Option<AssemblyProductInfo>,
    fidelity: Option<f64>,
    warnings: Vec<String>,
}

pub struct AssemblyWizard {
    method: Method,
    circular: bool,
    parts: Vec<PartForm>,
    /// The Golden Gate enzyme and the overhangs typed for the junctions.
    gg_enzyme: String,
    overhangs: String,
    min_overlap: usize,
    primer_tm: f64,
    name: String,
    docs: Vec<DocChoice>,
    browse: Option<(usize, FileDialog)>,
    preview: Option<Preview>,
    error: Option<String>,
}

impl AssemblyWizard {
    pub fn new() -> Self {
        Self {
            method: Method::Gibson,
            circular: true,
            parts: Vec::new(),
            gg_enzyme: "BsaI".to_string(),
            overhangs: String::new(),
            min_overlap: 20,
            primer_tm: 60.0,
            name: String::new(),
            docs: Vec::new(),
            browse: None,
            preview: None,
            error: None,
        }
    }

    /// The label of a part's source.
    fn label_of(&self, source: &str) -> String {
        if let Some(id) = source.strip_prefix("buffer:").and_then(|s| s.parse::<u64>().ok()) {
            if let Some(d) = self.docs.iter().find(|d| d.buffer == id) {
                return d.name.clone();
            }
            return "(closed document)".to_string();
        }
        if source.is_empty() {
            return "choose\u{2026}".to_string();
        }
        Path::new(source).file_name().map_or_else(|| source.to_string(), |n| n.to_string_lossy().into_owned())
    }

    /// One part as the verb's `SOURCE[@HOW]` token.
    fn token(&self, i: usize, p: &PartForm) -> Result<String, String> {
        if p.source.is_empty() {
            return Err(format!("Choose the document for part {}.", i + 1));
        }
        let (e5, e3) = (p.five.trim(), p.three.trim());
        let pair = |a: &str, b: &str, backbone: bool| -> String {
            // The walk runs 5' to 3'; a backbone's runs from the insert's 3' enzyme round to
            // its 5' enzyme.
            if backbone && a != b { format!("{b}..{a}") } else { format!("{a}..{b}") }
        };
        let how = match (self.method, p.how) {
            (_, How::Whole) => String::new(),
            (Method::GoldenGate, How::Digest) => {
                let e = self.gg_enzyme.trim();
                format!("@{e}..{e}")
            }
            (Method::Gibson, How::Digest) => {
                if e5.is_empty() {
                    return Err(format!("Part {}: give the enzyme that cuts it.", i + 1));
                }
                format!("@{e5}..{e5}")
            }
            (Method::Ligate, How::Digest) => {
                if e5.is_empty() || e3.is_empty() {
                    return Err(format!("Part {}: give the two enzymes that cut it.", i + 1));
                }
                format!("@{}", pair(e5, e3, i == 0))
            }
            (m, How::Pcr) => {
                let region = match (p.start.trim(), p.end.trim()) {
                    ("", "") => String::new(),
                    (a, b) if a.parse::<usize>().is_ok() && b.parse::<usize>().is_ok() => format!(":{a}-{b}"),
                    _ => return Err(format!("Part {}: the PCR region is two positions counting from 1.", i + 1)),
                };
                if m == Method::Ligate {
                    if e5.is_empty() || e3.is_empty() {
                        return Err(format!("Part {}: give the two enzymes whose sites its primers carry.", i + 1));
                    }
                    format!("@pcr{region}+{e5}..{e3}")
                } else {
                    format!("@pcr{region}")
                }
            }
        };
        Ok(format!("{}{how}", p.source))
    }

    /// The `assembly-design` request these choices describe.
    pub fn request(&self, build: bool) -> Result<ViewerRequest, String> {
        if self.parts.len() < 2 {
            return Err("Add at least two parts: the backbone and an insert.".to_string());
        }
        let parts = self
            .parts
            .iter()
            .enumerate()
            .map(|(i, p)| self.token(i, p))
            .collect::<Result<Vec<_>, _>>()?;
        let t = |s: &str| (!s.trim().is_empty()).then(|| s.trim().to_string());
        Ok(ViewerRequest::AssemblyDesign {
            method: self.method.word().to_string(),
            parts,
            enzymes: (self.method == Method::GoldenGate).then(|| self.gg_enzyme.trim().to_string()),
            overhangs: if self.method == Method::GoldenGate { t(&self.overhangs) } else { None },
            min_overlap: (self.method == Method::Gibson).then_some(self.min_overlap),
            topology: if self.circular { "circular" } else { "linear" }.to_string(),
            primer_tm: (self.primer_tm != 60.0).then_some(self.primer_tm),
            name: t(&self.name),
            build,
        })
    }

    fn run_preview(&mut self, run: Runner) {
        let req = match self.request(false) {
            Ok(r) => r,
            Err(e) => {
                self.error = Some(e);
                self.preview = None;
                return;
            }
        };
        match run(req) {
            Ok(ViewerResponse::AssemblyDesigned { parts, junctions, primers, product, fidelity, warnings, .. }) => {
                self.preview = Some(Preview { parts, junctions, primers, product, fidelity, warnings });
                self.error = None;
            }
            Ok(_) => self.error = Some("unexpected response".to_string()),
            Err(e) => {
                self.preview = None;
                self.error = Some(e);
            }
        }
    }

    fn primers_table(&self) -> String {
        let Some(p) = &self.preview else { return String::new() };
        let mut out = String::from("name\tsequence\ttail\tlength\ttm\n");
        for x in &p.primers {
            out.push_str(&format!("{}\t{}\t{}\t{}\t{:.1}\n", x.name, x.sequence, x.tail, x.len, x.tm));
        }
        out
    }

    /// Draw the wizard. `docs` are the open documents.
    pub fn show(&mut self, ctx: &egui::Context, docs: &[DocChoice], run: Runner) -> Outcome {
        self.docs = docs.iter().filter(|d| !d.protein).cloned().collect();
        if let Some((i, b)) = &mut self.browse {
            b.update(ctx);
            if let Some(path) = b.picked().map(Path::to_path_buf) {
                if let Some(p) = self.parts.get_mut(*i) {
                    p.source = path.display().to_string();
                }
                self.browse = None;
            } else if matches!(b.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                self.browse = None;
            }
        }
        let mut outcome = Outcome::Keep;
        // While a file picker is up it is the only dialog on screen: this one is modal, so the picker
        // would otherwise open behind it (and its scrolling be blocked by the layer above it).
        if self.browse.is_some() {
            return outcome;
        }
        let mut open = true;
        let mut preview = false;
        const BODY_H: f32 = 600.0;
        crate::modal::fixed(ctx, "Assembly Wizard", egui::vec2(760.0, BODY_H + 70.0))
            .open(&mut open)
            .show(ctx, |ui| {
                ui.allocate_ui(egui::vec2(ui.available_width(), BODY_H), |ui| {
                    crate::modal::scroll(ui, |ui| self.body(ui));
                });
                ui.separator();
                ui.horizontal(|ui| {
                    if ui
                        .button("Preview")
                        .on_hover_text("Design the primers and overhangs or overlaps and show the product, changing nothing (assembly-design)")
                        .clicked()
                    {
                        preview = true;
                    }
                    let buildable = self.preview.as_ref().is_some_and(|p| p.product.is_some());
                    if ui
                        .add_enabled(buildable, egui::Button::new("Build"))
                        .on_hover_text(
                            "Add the designed primers to their documents and open the product as a new document (assembly-design --build)",
                        )
                        .on_disabled_hover_text("Preview an assembly that closes first")
                        .clicked()
                    {
                        match self.request(true) {
                            Ok(r) => outcome = Outcome::Run(Box::new(r)),
                            Err(e) => self.error = Some(e),
                        }
                    }
                    if ui
                        .add_enabled(self.preview.as_ref().is_some_and(|p| !p.primers.is_empty()), egui::Button::new("Copy primers"))
                        .on_hover_text("Copy the primers to order as a table")
                        .clicked()
                    {
                        ui.ctx().copy_text(self.primers_table());
                    }
                    if ui.button("Close").on_hover_text("Close the wizard").clicked() {
                        outcome = Outcome::Close;
                    }
                });
            });
        if preview {
            self.run_preview(run);
        }
        if !open && matches!(outcome, Outcome::Keep) {
            outcome = Outcome::Close;
        }
        outcome
    }

    fn body(&mut self, ui: &mut Ui) {
        ui.label(RichText::new("Method").strong());
        ui.horizontal(|ui| {
            for (m, label, tip) in [
                (Method::Ligate, "Restriction digest + ligation", "Cut the parts with restriction enzymes and ligate the compatible ends"),
                (Method::GoldenGate, "Golden Gate", "Cut and ligate in one pot with a Type IIs enzyme; the parts' overhangs are designed to chain"),
                (Method::Gibson, "Gibson", "Join parts on end homology (overlaps) designed into the PCR primers"),
            ] {
                if ui.radio_value(&mut self.method, m, label).on_hover_text(tip).changed() {
                    self.preview = None;
                }
            }
        });
        ui.horizontal(|ui| {
            ui.checkbox(&mut self.circular, "Circular product")
                .on_hover_text("The last part joins back to the first (a plasmid); off leaves a linear product");
            ui.label("Name");
            ui.add(egui::TextEdit::singleline(&mut self.name).desired_width(200.0).hint_text("optional"))
                .on_hover_text("A name for the product document");
        });
        ui.add_space(6.0);
        match self.method {
            Method::GoldenGate => {
                ui.horizontal(|ui| {
                    ui.label("Enzyme");
                    let before = self.gg_enzyme.clone();
                    egui::ComboBox::from_id_salt("aw_gg_enzyme")
                        .selected_text(self.gg_enzyme.clone())
                        .width(110.0)
                        .show_ui(ui, |ui| {
                            let (common, others) = golden_gate_enzymes();
                            let f = crate::combo_filter::filter_box(ui, common.len() + others.len());
                            for e in common.iter().filter(|e| crate::combo_filter::matches(&f, e)) {
                                ui.selectable_value(&mut self.gg_enzyme, e.clone(), e);
                            }
                            ui.separator();
                            egui::ScrollArea::vertical().max_height(260.0).show(ui, |ui| {
                                for e in others.iter().filter(|e| crate::combo_filter::matches(&f, e)) {
                                    ui.selectable_value(&mut self.gg_enzyme, e.clone(), e);
                                }
                            });
                        })
                        .response
                        .on_hover_text("The Type IIs enzyme that cuts the parts: the usual ones first, then every other that leaves an overhang");
                    if self.gg_enzyme != before {
                        self.preview = None;
                    }
                    ui.label("Overhangs");
                    ui.add(
                        egui::TextEdit::singleline(&mut self.overhangs)
                            .desired_width(260.0)
                            .hint_text("blank = chosen for the best fidelity; or AATG,GCTT,..."),
                    )
                    .on_hover_text("The overhang of each junction in order, comma separated; leave a place blank to have it chosen. A digested part fixes its own.");
                });
            }
            Method::Gibson => {
                ui.horizontal(|ui| {
                    ui.label("Minimum overlap");
                    ui.add(egui::DragValue::new(&mut self.min_overlap).range(15..=40).suffix(" bp"))
                        .on_hover_text("The fewest bases of homology between neighbouring ends. The design uses the shortest overlap at or above this that melts at 50 degrees C or more (up to 40). Two neighbouring PCR parts each carry half; a PCR part next to one that cannot take a tail carries all of it.");
                });
            }
            Method::Ligate => {
                ui.weak("Each digested or PCR part names the two enzymes that cut it.");
            }
        }
        ui.horizontal(|ui| {
            ui.label("Primer Tm");
            ui.add(egui::DragValue::new(&mut self.primer_tm).range(45.0..=75.0).speed(0.2).suffix(" \u{b0}C"))
                .on_hover_text("The melting temperature the designed primers aim for (of the part that anneals)");
        });

        ui.add_space(8.0);
        ui.horizontal(|ui| {
            ui.label(RichText::new("Parts, in the order they join").strong());
            if ui.small_button("Add part").on_hover_text("Add another part after the last").clicked() {
                let doc = self.docs.get(self.parts.len()).or_else(|| self.docs.first());
                self.parts.push(PartForm::new(doc.map_or_else(String::new, |d| format!("buffer:{}", d.buffer)), How::Pcr));
                self.preview = None;
            }
        });
        if self.parts.is_empty() {
            ui.weak("No parts yet. The first is the backbone.");
        }
        let mut remove: Option<usize> = None;
        let mut swap: Option<(usize, usize)> = None;
        let n = self.parts.len();
        for i in 0..n {
            let label = if i == 0 { "Backbone".to_string() } else { format!("Insert {i}") };
            ui.group(|ui| {
                ui.horizontal(|ui| {
                    ui.strong(label);
                    let current = self.label_of(&self.parts[i].source);
                    egui::ComboBox::from_id_salt(("aw_src", i))
                        .selected_text(current)
                        .width(190.0)
                        .show_ui(ui, |ui| {
                            let f = crate::combo_filter::filter_box(ui, self.docs.len());
                            for d in self.docs.clone().into_iter().filter(|d| crate::combo_filter::matches(&f, &d.name)) {
                                let v = format!("buffer:{}", d.buffer);
                                ui.selectable_value(&mut self.parts[i].source, v, d.name);
                            }
                        })
                        .response
                        .on_hover_text("The open document this part is made from");
                    if ui.small_button("File\u{2026}").on_hover_text("Use a sequence file instead").clicked() {
                        let mut d = crate::file_filters::sequences(FileDialog::new());
                        d.pick_file();
                        self.browse = Some((i, d));
                    }
                    egui::ComboBox::from_id_salt(("aw_how", i))
                        .selected_text(match self.parts[i].how {
                            How::Whole => "Use as it is",
                            How::Digest => "Cut with enzymes",
                            How::Pcr => "PCR",
                        })
                        .show_ui(ui, |ui| {
                            ui.selectable_value(&mut self.parts[i].how, How::Whole, "Use as it is")
                                .on_hover_text("The whole sequence with its own ends (it must be linear)");
                            ui.selectable_value(&mut self.parts[i].how, How::Digest, "Cut with enzymes")
                                .on_hover_text("Digest the document and use the piece between the cuts");
                            ui.selectable_value(&mut self.parts[i].how, How::Pcr, "PCR")
                                .on_hover_text("Amplify a region with primers designed for the method");
                        })
                        .response
                        .on_hover_text("How this part is made");
                    if ui.add_enabled(i > 0, egui::Button::new("\u{2191}").small()).on_hover_text("Move earlier").clicked() {
                        swap = Some((i, i - 1));
                    }
                    if ui.add_enabled(i + 1 < n, egui::Button::new("\u{2193}").small()).on_hover_text("Move later").clicked() {
                        swap = Some((i, i + 1));
                    }
                    if ui.small_button(egui_phosphor::regular::X).on_hover_text("Remove this part").clicked() {
                        remove = Some(i);
                    }
                });
                let how = self.parts[i].how;
                let method = self.method;
                if how == How::Pcr {
                    ui.horizontal(|ui| {
                        ui.label("Amplify bases");
                        ui.add(egui::TextEdit::singleline(&mut self.parts[i].start).desired_width(60.0).hint_text("1"))
                            .on_hover_text("First base to amplify, counting from 1 (blank: the whole sequence)");
                        ui.label("to");
                        ui.add(egui::TextEdit::singleline(&mut self.parts[i].end).desired_width(60.0).hint_text("end"))
                            .on_hover_text("Last base to amplify");
                    });
                }
                let needs_two = method == Method::Ligate && how != How::Whole;
                let needs_one = method == Method::Gibson && how == How::Digest;
                if needs_two || needs_one {
                    ui.horizontal(|ui| {
                        let (a, b) = if i == 0 && needs_two {
                            ("Cut with (insert's 5' end)", "and (insert's 3' end)")
                        } else if how == How::Pcr {
                            ("Primer sites: 5' end", "3' end")
                        } else {
                            ("Cut with", "and")
                        };
                        ui.label(a);
                        ui.add(egui::TextEdit::singleline(&mut self.parts[i].five).desired_width(80.0).hint_text("EcoRI"))
                            .on_hover_text("A restriction enzyme");
                        if needs_two {
                            ui.label(b);
                            ui.add(egui::TextEdit::singleline(&mut self.parts[i].three).desired_width(80.0).hint_text("BamHI"))
                                .on_hover_text("A restriction enzyme");
                        }
                    });
                }
            });
        }
        if let Some((a, b)) = swap {
            self.parts.swap(a, b);
            self.preview = None;
        }
        if let Some(i) = remove {
            self.parts.remove(i);
            self.preview = None;
        }

        if let Some(e) = &self.error {
            ui.add_space(6.0);
            ui.colored_label(ui.visuals().error_fg_color, e);
        }
        if self.preview.is_some() {
            ui.add_space(8.0);
            ui.separator();
            self.results(ui);
        }
    }

    fn results(&self, ui: &mut Ui) {
        let Some(p) = &self.preview else { return };
        ui.label(RichText::new("Preview").strong());
        match &p.product {
            Some(prod) => {
                let topo = if matches!(prod.topology, seqforge_core::Topology::Circular) { "circular" } else { "linear" };
                ui.label(format!("Makes {} ({} bp, {topo}).", prod.name, prod.length));
            }
            None => {
                ui.colored_label(ui.visuals().error_fg_color, "These parts do not close into a product.");
            }
        }
        if let Some(f) = p.fidelity {
            ui.label(format!("Golden Gate fidelity: {:.0}% of ligations correct.", f * 100.0));
        }
        for w in &p.warnings {
            ui.colored_label(ui.visuals().warn_fg_color, w);
        }
        ui.add_space(4.0);
        ui.label(RichText::new("Parts").strong());
        egui::Grid::new("aw_parts").num_columns(5).striped(true).spacing([10.0, 3.0]).show(ui, |ui| {
            for h in ["Part", "Made by", "Length", "Left end", "Right end"] {
                ui.strong(h);
            }
            ui.end_row();
            for x in &p.parts {
                ui.label(&x.name);
                ui.label(&x.how);
                ui.label(x.length.to_string());
                ui.label(&x.left);
                ui.label(&x.right);
                ui.end_row();
            }
        });
        ui.add_space(4.0);
        ui.label(RichText::new("Junctions").strong());
        egui::Grid::new("aw_junctions").num_columns(5).striped(true).spacing([10.0, 3.0]).show(ui, |ui| {
            for h in ["From", "To", "Sequence", "Detail", ""] {
                ui.strong(h);
            }
            ui.end_row();
            for j in &p.junctions {
                ui.label(&j.from);
                ui.label(&j.to);
                ui.label(RichText::new(&j.sequence).monospace());
                let detail = match (j.fidelity, j.tm, j.gc) {
                    (Some(f), _, _) => format!("{} fidelity {:.0}%", j.kind, f * 100.0),
                    (_, Some(tm), Some(gc)) => format!("{} bp, Tm {tm:.0}\u{b0}C, GC {gc:.0}%", j.len),
                    _ => j.kind.clone(),
                };
                ui.label(detail);
                if j.ok {
                    ui.label("ok");
                } else {
                    ui.colored_label(ui.visuals().error_fg_color, if j.note.is_empty() { "does not match".to_string() } else { j.note.clone() });
                }
                ui.end_row();
            }
        });
        if !p.primers.is_empty() {
            ui.add_space(4.0);
            ui.label(RichText::new("Primers to order").strong());
            TableBuilder::new(ui)
                .striped(true)
                .id_salt("aw_primers")
                .max_scroll_height(220.0)
                .column(Column::auto())
                .column(Column::remainder().clip(true))
                .column(Column::auto())
                .column(Column::auto())
                .header(20.0, |mut h| {
                    for t in ["Name", "Sequence 5\u{2192}3'", "Len", "Tm"] {
                        h.col(|ui| {
                            ui.strong(t);
                        });
                    }
                })
                .body(|mut body| {
                    for x in &p.primers {
                        body.row(20.0, |mut row| {
                            row.col(|ui| {
                                ui.label(&x.name);
                            });
                            row.col(|ui| {
                                let mut job = egui::text::LayoutJob::default();
                                let mono = egui::FontId::monospace(12.0);
                                job.append(&x.tail, 0.0, egui::TextFormat::simple(mono.clone(), ui.visuals().weak_text_color()));
                                job.append(&x.sequence[x.tail.len()..], 0.0, egui::TextFormat::simple(mono, ui.visuals().text_color()));
                                ui.label(job).on_hover_text("The tail (grey) does not anneal to the template");
                            });
                            row.col(|ui| {
                                ui.label(x.len.to_string());
                            });
                            row.col(|ui| {
                                ui.label(format!("{:.1}", x.tm)).on_hover_text("Tm of the part that anneals");
                            });
                        });
                    }
                });
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn docs() -> Vec<DocChoice> {
        vec![
            DocChoice { buffer: 1, name: "vec".into(), length: 3000, protein: false, circular: true },
            DocChoice { buffer: 2, name: "gene".into(), length: 900, protein: false, circular: false },
            DocChoice { buffer: 3, name: "prot".into(), length: 300, protein: true, circular: false },
        ]
    }

    #[test]
    fn the_request_follows_the_method_and_the_parts() {
        let mut w = AssemblyWizard::new();
        assert!(w.request(false).is_err(), "needs parts");
        let mut backbone = PartForm::new("buffer:1".into(), How::Digest);
        backbone.five = "EcoRI".into();
        backbone.three = "BamHI".into();
        let mut insert = PartForm::new("buffer:2".into(), How::Pcr);
        insert.start = "101".into();
        insert.end = "800".into();
        insert.five = "EcoRI".into();
        insert.three = "BamHI".into();
        w.parts = vec![backbone, insert];

        // Ligation: the backbone's walk runs from the insert's 3' enzyme round to its 5' one.
        w.method = Method::Ligate;
        let ViewerRequest::AssemblyDesign { method, parts, topology, build, .. } = w.request(false).unwrap() else { panic!() };
        assert_eq!(method, "ligate");
        assert_eq!(parts, vec!["buffer:1@BamHI..EcoRI", "buffer:2@pcr:101-800+EcoRI..BamHI"]);
        assert_eq!((topology.as_str(), build), ("circular", false));

        // Golden Gate: the enzyme and typed overhangs; a digest uses the enzyme at both ends.
        w.method = Method::GoldenGate;
        w.overhangs = "AATG,,GCTT".into();
        let ViewerRequest::AssemblyDesign { parts, enzymes, overhangs, min_overlap: overlap, .. } = w.request(true).unwrap() else { panic!() };
        assert_eq!(parts[0], "buffer:1@BsaI..BsaI");
        assert_eq!(parts[1], "buffer:2@pcr:101-800");
        assert_eq!((enzymes.as_deref(), overhangs.as_deref(), overlap), (Some("BsaI"), Some("AATG,,GCTT"), None));

        // Gibson: the overlap, and one enzyme to cut a part.
        w.method = Method::Gibson;
        w.min_overlap = 30;
        w.parts[0].five = "NdeI".into();
        w.circular = false;
        let ViewerRequest::AssemblyDesign { parts, min_overlap: overlap, overhangs, topology, .. } = w.request(false).unwrap() else { panic!() };
        assert_eq!(parts[0], "buffer:1@NdeI..NdeI");
        assert_eq!((overlap, overhangs, topology.as_str()), (Some(30), None, "linear"));
    }

    /// The Golden Gate enzymes are a list to choose from, the usual ones first, each one a Type IIs
    /// enzyme that leaves an overhang.
    #[test]
    fn the_golden_gate_enzymes_are_a_list_with_the_usual_ones_first() {
        let (common, others) = golden_gate_enzymes();
        assert_eq!(common.first().map(String::as_str), Some("BsaI"));
        assert!(common.iter().any(|e| e == "BsmBI") && common.iter().any(|e| e == "BbsI"));
        assert!(common.iter().any(|e| e == "PaqCI"), "PaqCI is among the usual ones");
        assert!(!others.is_empty() && others.iter().all(|e| !common.contains(e)));
        let sorted = others.windows(2).all(|w| w[0].to_ascii_lowercase() <= w[1].to_ascii_lowercase());
        assert!(sorted, "the rest are in name order");
        // every one is something the design can use
        for e in common.iter().chain(&others) {
            let spec = seqforge_bio::enzyme_catalog().into_iter().find(|s| &s.name == e).unwrap();
            assert!(spec.type_iis && spec.overhang_len.is_some_and(|n| n > 0), "{e}");
        }
    }

    #[test]
    fn a_missing_choice_is_named_not_sent() {
        let mut w = AssemblyWizard::new();
        w.method = Method::Ligate;
        w.parts = vec![PartForm::new("buffer:1".into(), How::Digest), PartForm::new("buffer:2".into(), How::Whole)];
        assert!(w.request(false).unwrap_err().contains("two enzymes"));
        w.parts[0] = PartForm::new(String::new(), How::Whole);
        assert!(w.request(false).unwrap_err().contains("Choose the document"));
        w.parts[0] = PartForm::new("buffer:1".into(), How::Pcr);
        w.parts[0].start = "x".into();
        w.parts[0].end = "9".into();
        w.method = Method::Gibson;
        assert!(w.request(false).unwrap_err().contains("region"));
    }

    #[test]
    fn the_wizard_draws_and_previews_through_the_verb() {
        let mut w = AssemblyWizard::new();
        let ctx = egui::Context::default();
        let mut seen: Vec<ViewerRequest> = Vec::new();
        let mut run = |req: ViewerRequest| -> Result<ViewerResponse, String> {
            seen.push(req);
            Err("these parts share no sequence".into())
        };
        for k in 0..3 {
            let input = egui::RawInput { time: Some(f64::from(k) * 0.1), ..Default::default() };
            let _ = ctx.run(input, |ctx| {
                assert!(matches!(w.show(ctx, &docs(), &mut run), Outcome::Keep));
            });
        }
        assert_eq!(w.docs.len(), 2, "only nucleotide documents are offered");
        w.parts = vec![PartForm::new("buffer:1".into(), How::Whole), PartForm::new("buffer:2".into(), How::Pcr)];
        w.run_preview(&mut run);
        assert_eq!(w.error.as_deref(), Some("these parts share no sequence"));
        assert!(matches!(seen.last(), Some(ViewerRequest::AssemblyDesign { build: false, .. })), "a preview never builds");
    }
}
