//! The Files pane: a folder tree of the sequence files in the open folder.
//!
//! Each row shows an icon for what the file is (DNA, protein, alignment, peptide, trace) and
//! the name; a right-click opens the file menu (Open, Export, Duplicate, Rename, Copy File Name,
//! Move, Show in Explorer, Show File Extensions, Delete). What the menu does to the disk goes out
//! as the `files` verb (`requests`), so the command line can do the same.
//!
//! Several files can be selected (Ctrl-click toggles one, Shift-click takes the range from the
//! last one clicked); the menu then exports them as one multi-record file or one file each, which
//! goes out as the `export-files` verb.

use egui::Color32;
use egui_file_dialog::FileDialog;
use seqforge_core::ViewerRequest;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};
use std::path::{Path, PathBuf};
use walkdir::WalkDir;

const SEQUENCE_EXTS: &[&str] = &["gb", "gbk", "genbank", "fasta", "fa", "fna", "ffn", "faa", "frn", "sfdna", "sfpro", "sfaln", "sfpep", "ab1"];

/// How many folders Open Recent Location remembers.
pub const MAX_RECENT_FOLDERS: usize = 10;

#[derive(Debug, Default, Serialize, Deserialize)]
pub struct BrowserState {
    pub root: Option<PathBuf>,
    pub expanded: HashSet<PathBuf>,
    pub selected: Option<PathBuf>,
    /// Every selected file (Ctrl/Shift-click add to it); `selected` is the one clicked last.
    #[serde(skip)]
    pub picked: Vec<PathBuf>,
    /// The file rows in the order they were drawn last frame (what a Shift-click ranges over),
    /// and the ones being drawn this frame.
    #[serde(skip)]
    order: Vec<PathBuf>,
    #[serde(skip)]
    order_now: Vec<PathBuf>,
    /// Folders that were open in the pane, most recent first (File → Open Recent Location).
    #[serde(default)]
    pub recent_folders: Vec<PathBuf>,
    /// Leave the file extension off a row's name (Show File Extensions unticked).
    #[serde(default)]
    pub hide_extensions: bool,
    /// What the files in each folder are ordered by, which way, and whether they are grouped under
    /// a heading per type (folders always come first, by name).
    #[serde(default)]
    pub sort: SortBy,
    #[serde(default)]
    pub sort_descending: bool,
    #[serde(default)]
    pub group_by_type: bool,
    /// Group headings the user folded away (a folder + type, or a list below the tree).
    #[serde(default)]
    pub collapsed: HashSet<String>,
    /// The files open in a tab, set by the app each frame: their rows get a dot.
    #[serde(skip)]
    pub open_now: HashSet<PathBuf>,
    /// Every document open in a tab, set by the app each frame: the ones saved outside the open
    /// folder and the ones never saved are listed under their own headings below the tree.
    #[serde(skip)]
    pub open_docs: Vec<OpenDoc>,
    /// A document the user clicked in one of those lists: the app brings its tab to the front.
    #[serde(skip)]
    pub switch_to: Option<crate::tabs::Tab>,
    #[serde(skip)]
    pub file_dialog: Option<FileDialog>,
    /// A file or folder the user asked (right-click) to show in the system file manager; the
    /// app turns it into the `reveal` verb.
    #[serde(skip)]
    pub reveal: Option<PathBuf>,
    /// What the file menu asks the app to do to files (the `files` verb), drained by the app.
    #[serde(skip)]
    pub requests: Vec<ViewerRequest>,
    /// A file to open and then Save As (Export File…), drained by the app.
    #[serde(skip)]
    pub export: Option<PathBuf>,
    /// A message for the app to show as a toast, drained by the app.
    #[serde(skip)]
    pub notice: Option<String>,
    /// A rename, delete or move in progress.
    #[serde(skip)]
    pending: Option<Pending>,
    /// What each file turned out to be, so a file is read once to tell.
    #[serde(skip)]
    kinds: HashMap<PathBuf, Kind>,
}

impl BrowserState {
    /// Where a Save dialog starts: the folder open in this pane, when there is one.
    pub fn save_dir(&self) -> Option<PathBuf> {
        self.root.clone().filter(|d| d.is_dir())
    }
}

/// A document open in a tab, as the Files pane lists it when it is not in the folder shown.
#[derive(Debug, Clone)]
pub struct OpenDoc {
    pub name: String,
    /// Where it is saved; `None` for one never saved.
    pub path: Option<PathBuf>,
    pub kind: Kind,
    pub tab: crate::tabs::Tab,
}

/// A file action that waits for the user (a name, a destination, a yes).
#[derive(Debug)]
enum Pending {
    Rename { path: PathBuf, name: String },
    /// Files to the Recycle Bin, after a yes.
    Delete(Vec<PathBuf>),
    /// Files to a chosen folder: moved, or (`copy`) copied and left where they are.
    Move { paths: Vec<PathBuf>, copy: bool, dialog: FileDialog },
    /// Several files into one multi-record file: the save box is up.
    Combine { paths: Vec<PathBuf>, dialog: FileDialog },
    /// Peptide files whose table (name, sequence, length, average MW) goes to the clipboard as CSV:
    /// the window asks which notation the sequences are written in.
    Table { paths: Vec<PathBuf>, genscript: bool },
    /// Several files, one file each: a format and a folder to choose.
    Each { paths: Vec<PathBuf>, format: usize, folder: Option<PathBuf>, dialog: Option<FileDialog> },
}

/// The formats a batch export offers: (label, the verb's `--format`).
const EACH_FORMATS: [(&str, &str); 3] = [
    ("GenBank (keeps features and primers)", "genbank"),
    ("FASTA (sequence only)", "fasta"),
    ("SeqForge (.sfdna / .sfpro)", "native"),
];

/// What a row's menu asks for.
enum Act {
    Open(PathBuf),
    Export(PathBuf),
    /// A copy beside each of these files.
    Duplicate(Vec<PathBuf>),
    Rename(PathBuf),
    /// The files' names to the clipboard: one per line (a column when pasted into a
    /// spreadsheet), or, when `tabs`, tab-separated (a row).
    CopyNames { paths: Vec<PathBuf>, tabs: bool },
    /// These files to a folder chosen next (`copy`: leave the originals).
    Move { paths: Vec<PathBuf>, copy: bool },
    Reveal(PathBuf),
    /// These files to the Recycle Bin (asks first).
    Delete(Vec<PathBuf>),
    ToggleExtensions,
    /// A GenBank or FASTA file to SeqForge's own format, beside it.
    Convert(Vec<PathBuf>),
    /// The selected files as one multi-record file.
    ExportOne(Vec<PathBuf>),
    /// The selected files, one file each.
    ExportEach(Vec<PathBuf>),
    /// The selected peptides as a CSV table on the clipboard.
    CopyTable(Vec<PathBuf>),
}

/// A click on the file `path` among the rows `order`: a plain click selects only it, Ctrl (or
/// Cmd) toggles it in the selection, Shift takes every row between the last one clicked (`anchor`)
/// and it. The anchor moves to `path` unless the click was a Shift range.
fn click_pick(picked: &mut Vec<PathBuf>, anchor: &mut Option<PathBuf>, order: &[PathBuf], path: &Path, shift: bool, command: bool) {
    let from = anchor.as_deref().and_then(|a| order.iter().position(|p| p == a));
    let to = order.iter().position(|p| p == path);
    if let (true, Some(a), Some(b)) = (shift, from, to) {
        *picked = order[a.min(b)..=a.max(b)].to_vec();
        return;
    }
    if command {
        if let Some(i) = picked.iter().position(|p| p == path) {
            picked.remove(i);
        } else {
            picked.push(path.to_path_buf());
        }
    } else {
        *picked = vec![path.to_path_buf()];
    }
    *anchor = Some(path.to_path_buf());
}

/// What the Files pane orders files by.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum SortBy {
    #[default]
    Name,
    /// By kind (DNA, protein, alignment, peptide, trace), then extension, then name.
    Type,
}

/// What a file is, for its icon.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Kind {
    Dna,
    Protein,
    Alignment,
    Peptide,
    Trace,
}

impl Kind {
    fn icon(self) -> &'static str {
        match self {
            Kind::Dna => egui_phosphor::regular::DNA,
            Kind::Protein => egui_phosphor::regular::ATOM,
            Kind::Alignment => egui_phosphor::regular::TEXT_ALIGN_LEFT,
            Kind::Peptide => egui_phosphor::regular::CIRCLES_THREE,
            Kind::Trace => egui_phosphor::regular::WAVEFORM,
        }
    }

    fn color(self) -> Color32 {
        match self {
            Kind::Dna => Color32::from_rgb(70, 170, 190),
            Kind::Protein => Color32::from_rgb(225, 150, 70),
            Kind::Alignment => Color32::from_rgb(110, 140, 220),
            Kind::Peptide => Color32::from_rgb(110, 190, 120),
            Kind::Trace => Color32::from_rgb(180, 120, 210),
        }
    }

    /// The heading of a group of this kind.
    fn plural(self) -> &'static str {
        match self {
            Kind::Dna => "DNA sequences",
            Kind::Protein => "Protein sequences",
            Kind::Alignment => "Alignments",
            Kind::Peptide => "Peptides",
            Kind::Trace => "Sequencing traces",
        }
    }

    fn word(self) -> &'static str {
        match self {
            Kind::Dna => "DNA sequence",
            Kind::Protein => "Protein sequence",
            Kind::Alignment => "Alignment",
            Kind::Peptide => "Peptide",
            Kind::Trace => "Sequencing trace",
        }
    }
}

/// What the file at `path` holds, from its extension; a GenBank or FASTA file is looked into
/// (its first lines) to tell a protein from DNA.
fn kind_of(path: &Path) -> Kind {
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    match ext.as_str() {
        "sfdna" => Kind::Dna,
        "sfpro" => Kind::Protein,
        "sfaln" => Kind::Alignment,
        "sfpep" => Kind::Peptide,
        "ab1" => Kind::Trace,
        "faa" => Kind::Protein,
        "fna" => Kind::Dna,
        "gb" | "gbk" | "genbank" | "fasta" | "fa" => sniff(path, matches!(ext.as_str(), "gb" | "gbk" | "genbank")),
        _ => Kind::Dna,
    }
}

fn sniff(path: &Path, genbank: bool) -> Kind {
    use std::io::Read;
    let mut head = Vec::new();
    if std::fs::File::open(path).and_then(|f| f.take(8192).read_to_end(&mut head)).is_err() {
        return Kind::Dna;
    }
    let text = String::from_utf8_lossy(&head);
    if genbank {
        // `LOCUS  name  120 aa` for a protein, `120 bp` for DNA.
        let locus = text.lines().find(|l| l.starts_with("LOCUS")).unwrap_or("");
        return if locus.split_whitespace().any(|w| w.eq_ignore_ascii_case("aa")) { Kind::Protein } else { Kind::Dna };
    }
    let letters: Vec<u8> = text.lines().filter(|l| !l.starts_with('>')).flat_map(|l| l.bytes()).filter(u8::is_ascii_alphabetic).collect();
    let nucleotide = letters.iter().filter(|b| b"ACGTUNacgtun".contains(b)).count();
    if !letters.is_empty() && nucleotide * 10 < letters.len() * 9 { Kind::Protein } else { Kind::Dna }
}

/// `name copy.ext`, or `name copy 2.ext` … when that is taken: the name a duplicate gets.
pub fn duplicate_name(path: &Path) -> PathBuf {
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("file");
    let ext = path.extension().and_then(|e| e.to_str()).map(|e| format!(".{e}")).unwrap_or_default();
    let dir = path.parent().unwrap_or_else(|| Path::new("."));
    let first = dir.join(format!("{stem} copy{ext}"));
    if !first.exists() {
        return first;
    }
    (2..).map(|n| dir.join(format!("{stem} copy {n}{ext}"))).find(|p| !p.exists()).expect("a free name")
}

/// The right-click menu of a row of the tree. A file has the whole menu; a folder only Show in
/// Explorer.
fn row_menu(response: &egui::Response, path: &Path, is_file: bool, show_ext: bool, multi: &[PathBuf], acts: &mut Vec<Act>) {
    response.context_menu(|ui| {
        fn item(ui: &mut egui::Ui, acts: &mut Vec<Act>, label: &str, tip: &str, act: Act) {
            if ui.button(label).on_hover_text(tip).clicked() {
                acts.push(act);
                ui.close_menu();
            }
        }
        // Several files selected: the menu is about all of them.
        if is_file && multi.len() > 1 {
            ui.weak(format!("{} files selected", multi.len()));
            if multi.iter().any(|p| seqforge_bio::can_convert_to_native(p)) {
                let some: Vec<PathBuf> = multi.iter().filter(|p| seqforge_bio::can_convert_to_native(p)).cloned().collect();
                item(ui, acts, "Convert to SeqForge Format", "Write each selected GenBank or FASTA file as a SeqForge file beside it (the others are left alone); the files verb: --action convert, per file", Act::Convert(some));
            }
            item(ui, acts, "Duplicate Files", "Make a copy beside each selected file (the files verb: --action duplicate, per file)", Act::Duplicate(multi.to_vec()));
            item(ui, acts, "Copy File Names", "Put the names on the clipboard, one per line (pastes as a column in a spreadsheet)", Act::CopyNames { paths: multi.to_vec(), tabs: false });
            item(ui, acts, "Copy File Names (Tab-Separated)", "Put the names on the clipboard separated by tabs (pastes as a row in a spreadsheet)", Act::CopyNames { paths: multi.to_vec(), tabs: true });
            item(ui, acts, "Copy Files To\u{2026}", "Put a copy of every selected file in another folder (the files verb: --action copy, per file)", Act::Move { paths: multi.to_vec(), copy: true });
            item(ui, acts, "Move Files\u{2026}", "Move every selected file to another folder (the files verb: --action move, per file)", Act::Move { paths: multi.to_vec(), copy: false });
            item(ui, acts, "Delete Files\u{2026}", "Move every selected file to the Recycle Bin, after asking (the files verb: --action delete, per file)", Act::Delete(multi.to_vec()));
            ui.separator();
            item(
                ui,
                acts,
                "Export as One File\u{2026}",
                "Write every selected sequence into one multi-record FASTA, GenBank or SeqForge (.sfdna / .sfpro) file (peptides into one .sfpep); the export-files verb with --combine",
                Act::ExportOne(multi.to_vec()),
            );
            item(
                ui,
                acts,
                "Export Each as a Separate File\u{2026}",
                "Write one file per sequence into a folder, in GenBank, FASTA or SeqForge format; the export-files verb",
                Act::ExportEach(multi.to_vec()),
            );
            if multi.iter().all(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("sfpep"))) {
                item(
                    ui,
                    acts,
                    "Copy Peptide Data as CSV\u{2026}",
                    "Put a table of the selected peptides on the clipboard: name, sequence (SeqForge or GenScript notation), length in residues, average molecular weight; the export-files verb with --combine --format csv-seqforge or csv-genscript writes the same table to a file",
                    Act::CopyTable(multi.to_vec()),
                );
            }
            return;
        }
        if is_file {
            item(ui, acts, "Open", "Open this file in a tab", Act::Open(path.to_path_buf()));
            item(ui, acts, "Export File\u{2026}", "Open this file and save it under another name or format", Act::Export(path.to_path_buf()));
            if seqforge_bio::can_convert_to_native(path) {
                item(ui, acts, "Convert to SeqForge Format", "Write this file as a SeqForge file (.sfdna for DNA, .sfpro for a protein) beside it, keeping its features; the original stays (the files verb: --action convert)", Act::Convert(vec![path.to_path_buf()]));
            }
            item(ui, acts, "Duplicate File", "Make a copy beside it (the files verb: --action duplicate)", Act::Duplicate(vec![path.to_path_buf()]));
            ui.separator();
            item(ui, acts, "Rename File\u{2026}", "Give the file another name (the files verb: --action rename)", Act::Rename(path.to_path_buf()));
            item(ui, acts, "Copy File Name", "Put the file's name on the clipboard", Act::CopyNames { paths: vec![path.to_path_buf()], tabs: false });
            item(ui, acts, "Copy File To\u{2026}", "Put a copy of the file in another folder (the files verb: --action copy)", Act::Move { paths: vec![path.to_path_buf()], copy: true });
            item(ui, acts, "Move File\u{2026}", "Move the file to another folder (the files verb: --action move)", Act::Move { paths: vec![path.to_path_buf()], copy: false });
            ui.separator();
        }
        item(
            ui,
            acts,
            "Show in Explorer",
            "Show this in the system file manager (a file is selected in its folder)",
            Act::Reveal(path.to_path_buf()),
        );
        if is_file {
            ui.separator();
            let mut on = show_ext;
            if ui.checkbox(&mut on, "Show File Extensions").on_hover_text("Show .gb, .fasta … after the names in this pane").clicked() {
                acts.push(Act::ToggleExtensions);
                ui.close_menu();
            }
            item(ui, acts, "Delete", "Move the file to the Recycle Bin (the files verb: --action delete)", Act::Delete(vec![path.to_path_buf()]));
        }
    });
}

impl BrowserState {
    /// Browse `path` in the pane and remember it as a recent location.
    pub fn set_root(&mut self, path: PathBuf) {
        self.recent_folders.retain(|p| p != &path);
        self.recent_folders.insert(0, path.clone());
        self.recent_folders.truncate(MAX_RECENT_FOLDERS);
        self.root = Some(path);
        self.expanded.clear();
    }

    pub fn show(&mut self, ui: &mut egui::Ui) -> Option<PathBuf> {
        let mut open_file: Option<PathBuf> = None;

        ui.horizontal(|ui| {
            if ui
                .button("Open Folder\u{2026}")
                .on_hover_text("Browse a folder of sequence files in this pane")
                .clicked()
            {
                // Start at the folder already open (when it still exists).
                let mut dialog = FileDialog::new();
                if let Some(root) = self.root.as_ref().filter(|r| r.is_dir()) {
                    dialog = dialog.initial_directory(root.clone());
                }
                dialog.pick_directory();
                self.file_dialog = Some(dialog);
            }
            ui.menu_button(egui_phosphor::regular::SORT_ASCENDING, |ui| {
                ui.radio_value(&mut self.sort, SortBy::Name, "Sort by Name").on_hover_text("Order the files in each folder by name");
                ui.radio_value(&mut self.sort, SortBy::Type, "Sort by Type").on_hover_text("Order the files in each folder by what they are (DNA, protein, alignment, peptide, trace), then by extension and name");
                ui.separator();
                ui.checkbox(&mut self.sort_descending, "Descending").on_hover_text("Reverse the order of the files");
                ui.checkbox(&mut self.group_by_type, "Group by Type").on_hover_text("Put the files of each folder under a heading for their type");
            })
            .response
            .on_hover_text("Sort the files in this pane, and group them by type");
        });

        // Handle drag-and-drop
        if let Some(dropped) = ui.ctx().input(|i| {
            i.raw
                .dropped_files
                .iter()
                .find(|f| f.path.as_ref().is_some_and(|p| p.is_dir()))
                .and_then(|f| f.path.clone())
        }) {
            self.set_root(dropped);
        }

        // File dialog update
        if let Some(dialog) = &mut self.file_dialog {
            dialog.update(ui.ctx());
            if let Some(picked) = dialog.picked() {
                let picked = picked.to_owned();
                self.file_dialog = None;
                self.set_root(picked);
            } else if matches!(
                dialog.state(),
                egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled
            ) {
                self.file_dialog = None;
            }
        }

        ui.separator();

        let mut acts: Vec<Act> = Vec::new();
        if let Some(root) = self.root.clone() {
            // The open folder's name heads the list.
            let heading = ui
                .heading(folder_title(&root))
                .on_hover_text(root.display().to_string());
            row_menu(&heading, &root, false, !self.hide_extensions, &[], &mut acts);
            // Not shrunk to its content, so the scrollbar sits at the pane's right edge.
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                // A little air between the rows.
                ui.spacing_mut().item_spacing.y = 6.0;
                self.order_now.clear();
                let mut tree = Tree {
                    expanded: &mut self.expanded,
                    selected: &mut self.selected,
                    picked: &mut self.picked,
                    order: &self.order,
                    order_now: &mut self.order_now,
                    kinds: &mut self.kinds,
                    open_now: &self.open_now,
                    on_row: false,
                    show_ext: !self.hide_extensions,
                    sort: self.sort,
                    descending: self.sort_descending,
                    group: self.group_by_type,
                    collapsed: &mut self.collapsed,
                    acts: &mut acts,
                };
                open_file = tree.show(ui, &root);
                // A click on the empty part of the pane (not on a row) clears the selection.
                let on_row = tree.on_row;
                let area = ui.clip_rect();
                if !on_row && ui.input(|i| i.pointer.primary_clicked() && i.pointer.interact_pos().is_some_and(|p| area.contains(p))) && !ui.ctx().is_context_menu_open() {
                    self.selected = None;
                    self.picked.clear();
                }
                self.open_sections(ui, Some(&root), &mut acts);
            });
            self.order = std::mem::take(&mut self.order_now);
        } else {
            ui.label("Open a folder to browse files");
            egui::ScrollArea::vertical().auto_shrink([false, false]).show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 6.0;
                self.open_sections(ui, None, &mut acts);
            });
        }

        for act in acts {
            self.apply(ui.ctx(), act, &mut open_file);
        }
        self.pending_ui(ui.ctx());
        open_file
    }

    /// Under the tree: the documents open in a tab that the folder above does not show. **Saved
    /// elsewhere** are files opened from another location; **Unsaved** are new documents with no
    /// file yet. A click brings the document's tab to the front.
    fn open_sections(&mut self, ui: &mut egui::Ui, root: Option<&Path>, acts: &mut Vec<Act>) {
        let (elsewhere, unsaved) = split_open_docs(&self.open_docs, root);
        for (title, tip, docs) in [
            ("Saved elsewhere", "Open in a tab, but saved outside the folder shown above", elsewhere),
            ("Unsaved", "Open in a tab, but not saved to a file yet", unsaved),
        ] {
            if docs.is_empty() {
                continue;
            }
            ui.add_space(12.0);
            let key = format!("open|{title}");
            let folded = self.collapsed.contains(&key);
            if group_heading(ui, egui::RichText::new(format!("{title} ({})", docs.len())).strong(), folded, tip) {
                if folded { self.collapsed.remove(&key); } else { self.collapsed.insert(key); }
            }
            if folded {
                continue;
            }
            for d in docs {
                let mut job = egui::text::LayoutJob::default();
                let font = egui::TextStyle::Button.resolve(ui.style());
                job.append(d.kind.icon(), 0.0, egui::TextFormat { font_id: font.clone(), color: d.kind.color(), ..Default::default() });
                job.append(&format!("  {}", d.name), 0.0, egui::TextFormat { font_id: font, color: ui.visuals().text_color(), ..Default::default() });
                let response = ui
                    .scope(|ui| {
                        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Truncate);
                        ui.selectable_label(false, job)
                    })
                    .inner
                    .on_hover_text(match &d.path {
                        Some(p) => format!("{}\n{}\nClick to switch to its tab", p.display(), d.kind.word()),
                        None => format!("{}\nNot saved yet. Click to switch to its tab", d.kind.word()),
                    });
                if let Some(p) = &d.path {
                    row_menu(&response, p, true, !self.hide_extensions, &[], acts);
                }
                if response.clicked() {
                    self.switch_to = Some(d.tab.clone());
                }
            }
        }
    }

    fn apply(&mut self, ctx: &egui::Context, act: Act, open_file: &mut Option<PathBuf>) {
        let files = |action: &str, path: &Path, to: Option<String>| ViewerRequest::Files {
            action: action.into(),
            path: path.display().to_string(),
            to,
        };
        match act {
            Act::Open(p) => *open_file = Some(p),
            Act::Export(p) => self.export = Some(p),
            Act::Convert(paths) => self.requests.extend(paths.iter().map(|p| files("convert", p, None))),
            Act::Duplicate(paths) => self.requests.extend(paths.iter().map(|p| files("duplicate", p, None))),
            Act::Rename(p) => {
                // Only the name is edited; the extension is the file's own and stays.
                let name = p.file_stem().and_then(|n| n.to_str()).unwrap_or("").to_string();
                self.pending = Some(Pending::Rename { path: p, name });
            }
            Act::CopyNames { paths, tabs } => {
                let names = paths.iter().map(|p| p.file_name().and_then(|n| n.to_str()).unwrap_or("")).collect::<Vec<_>>();
                ctx.copy_text(names.join(if tabs { "\t" } else { "\n" }));
            }
            Act::Move { paths, copy } => {
                let mut dialog = FileDialog::new();
                if let Some(dir) = paths.first().and_then(|p| p.parent()) {
                    dialog = dialog.initial_directory(dir.to_path_buf());
                }
                dialog.pick_directory();
                self.pending = Some(Pending::Move { paths, copy, dialog });
            }
            Act::Reveal(p) => self.reveal = Some(p),
            Act::Delete(paths) => self.pending = Some(Pending::Delete(paths)),
            Act::ToggleExtensions => self.hide_extensions = !self.hide_extensions,
            Act::ExportOne(paths) => {
                // A name to start from, and the types it can take.
                let peptides = paths.iter().all(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("sfpep")));
                let mut dialog = FileDialog::new().default_file_name(if peptides { "peptides.sfpep" } else { "sequences.fasta" });
                dialog = if peptides { crate::file_filters::export_peptides(dialog) } else { crate::file_filters::export_combined(dialog) };
                if let Some(dir) = paths.first().and_then(|p| p.parent()) {
                    dialog = dialog.initial_directory(dir.to_path_buf());
                }
                dialog.save_file();
                self.pending = Some(Pending::Combine { paths, dialog });
            }
            Act::CopyTable(paths) => self.pending = Some(Pending::Table { paths, genscript: false }),
            Act::ExportEach(paths) => self.pending = Some(Pending::Each { paths, format: 0, folder: None, dialog: None }),
        }
    }

    /// The window of a rename, delete or move that is waiting for the user.
    fn pending_ui(&mut self, ctx: &egui::Context) {
        let Some(pending) = self.pending.take() else { return };
        let files = |action: &str, path: &Path, to: Option<String>| ViewerRequest::Files {
            action: action.into(),
            path: path.display().to_string(),
            to,
        };
        self.pending = match pending {
            Pending::Rename { path, mut name } => {
                let (mut go, mut cancel) = (false, false);
                let ext = path.extension().and_then(|e| e.to_str()).map(|e| format!(".{e}")).unwrap_or_default();
                egui::Window::new("Rename File").collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                    let edit = ui
                        .horizontal(|ui| {
                            let edit = ui
                                .add(egui::TextEdit::singleline(&mut name).desired_width(240.0))
                                .on_hover_text("The new name; the extension stays as it is");
                            ui.label(egui::RichText::new(&ext).monospace()).on_hover_text("The file's extension cannot be changed here");
                            edit
                        })
                        .inner;
                    if !edit.has_focus() && !edit.lost_focus() {
                        edit.request_focus();
                    }
                    let ok = !name.trim().is_empty() && !name.contains(['/', '\\']);
                    ui.horizontal(|ui| {
                        if ui.add_enabled(ok, egui::Button::new("Rename")).on_hover_text("Rename the file").clicked()
                            || (ok && edit.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter)))
                        {
                            go = true;
                        }
                        if ui.button("Cancel").on_hover_text("Leave the file as it is").clicked() {
                            cancel = true;
                        }
                    });
                });
                if go {
                    self.requests.push(files("rename", &path, Some(format!("{}{ext}", name.trim()))));
                    None
                } else if cancel || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
                    None
                } else {
                    Some(Pending::Rename { path, name })
                }
            }
            Pending::Delete(paths) => {
                let (mut go, mut cancel) = (false, false);
                let one = paths.len() == 1;
                egui::Window::new(if one { "Delete File" } else { "Delete Files" }).collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                    if one {
                        let name = paths[0].file_name().and_then(|n| n.to_str()).unwrap_or("");
                        ui.label(format!("Move {name} to the Recycle Bin?"));
                    } else {
                        ui.label(format!("Move these {} files to the Recycle Bin?", paths.len()));
                        egui::ScrollArea::vertical().max_height(180.0).show(ui, |ui| {
                            for p in &paths {
                                ui.label(p.file_name().and_then(|n| n.to_str()).unwrap_or(""));
                            }
                        });
                    }
                    ui.horizontal(|ui| {
                        if ui.button("Delete").on_hover_text("Move the file or files to the Recycle Bin").clicked() {
                            go = true;
                        }
                        if ui.button("Cancel").on_hover_text("Keep the files").clicked() {
                            cancel = true;
                        }
                    });
                });
                if go {
                    self.requests.extend(paths.iter().map(|p| files("delete", p, None)));
                    None
                } else if cancel || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
                    None
                } else {
                    Some(Pending::Delete(paths))
                }
            }
            Pending::Move { paths, copy, mut dialog } => {
                dialog.update(ctx);
                if let Some(dest) = dialog.picked() {
                    let action = if copy { "copy" } else { "move" };
                    self.requests.extend(paths.iter().map(|p| files(action, p, Some(dest.display().to_string()))));
                    None
                } else if matches!(dialog.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                    None
                } else {
                    Some(Pending::Move { paths, copy, dialog })
                }
            }
            Pending::Combine { paths, mut dialog } => {
                dialog.update(ctx);
                if let Some(to) = dialog.picked() {
                    // The save box has already asked about replacing a file.
                    let peptides = paths.iter().all(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("sfpep")));
                    let format = if peptides { crate::file_filters::peptide_export_format(dialog.selected_file_filter_name().as_deref()) } else { None };
                    self.requests.push(ViewerRequest::ExportFiles {
                        paths,
                        to: to.to_path_buf(),
                        format,
                        combine: true,
                        overwrite: true,
                    });
                    None
                } else if matches!(dialog.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                    None
                } else {
                    Some(Pending::Combine { paths, dialog })
                }
            }
            Pending::Table { paths, mut genscript } => {
                let (mut go, mut cancel) = (false, false);
                egui::Window::new("Copy Peptide Data as CSV").collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                    ui.label(format!("{} peptide files: write the sequences in", paths.len()));
                    ui.radio_value(&mut genscript, false, "SeqForge notation").on_hover_text("NH2-H(Aib)E-COOH: end groups, modifications and branches as the peptide text writes them");
                    ui.radio_value(&mut genscript, true, "GenScript notation").on_hover_text("H{Aib}E: no end groups, {Aib} for a non-natural residue, {Lys(Br-AC)} for a branched one");
                    ui.weak("Columns: peptide name, sequence, length in AA, average MW.");
                    ui.horizontal(|ui| {
                        if ui.button("Copy").on_hover_text("Put the table on the clipboard (it pastes into a spreadsheet)").clicked() {
                            go = true;
                        }
                        if ui.button("Cancel").on_hover_text("Copy nothing").clicked() {
                            cancel = true;
                        }
                    });
                });
                if go {
                    let (lib, _) = seqforge_session::peptide_tables::load(&seqforge_session::tables::data_dir());
                    match seqforge_bio::peptide_table_csv(&paths, genscript, &lib) {
                        Ok((text, n, skipped)) => {
                            ctx.copy_text(text);
                            self.notice = Some(if skipped.is_empty() { format!("Copied {n} peptides") } else { format!("Copied {n} peptides; left out: {}", skipped.iter().map(|(a, b)| format!("{a}: {b}")).collect::<Vec<_>>().join("; ")) });
                        }
                        Err(e) => self.notice = Some(e.to_string()),
                    }
                    None
                } else if cancel || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
                    None
                } else {
                    Some(Pending::Table { paths, genscript })
                }
            }
            Pending::Each { paths, mut format, mut folder, mut dialog } => {
                // The folder box, when it is open, takes the screen.
                if let Some(d) = &mut dialog {
                    d.update(ctx);
                    if let Some(dir) = d.picked() {
                        folder = Some(dir.to_path_buf());
                        dialog = None;
                    } else if matches!(d.state(), egui_file_dialog::DialogState::Closed | egui_file_dialog::DialogState::Cancelled) {
                        dialog = None;
                    }
                    self.pending = Some(Pending::Each { paths, format, folder, dialog });
                    return;
                }
                let (mut go, mut cancel, mut browse) = (false, false, false);
                let all_peptides = paths.iter().all(|p| p.extension().is_some_and(|e| e.eq_ignore_ascii_case("sfpep")));
                egui::Window::new("Export Files Separately").collapsible(false).resizable(false).anchor(egui::Align2::CENTER_CENTER, [0.0, 0.0]).show(ctx, |ui| {
                    ui.label(format!("{} files, one file each:", paths.len()));
                    if all_peptides {
                        ui.weak("Peptides are written as .sfpep files.");
                    } else {
                        for (i, (label, _)) in EACH_FORMATS.iter().enumerate() {
                            ui.radio_value(&mut format, i, *label).on_hover_text("The format every exported sequence is written in");
                        }
                    }
                    ui.horizontal(|ui| {
                        if ui.button("Choose Folder\u{2026}").on_hover_text("The folder the files go into (made if it does not exist)").clicked() {
                            browse = true;
                        }
                        match &folder {
                            Some(f) => ui.label(f.display().to_string()),
                            None => ui.weak("no folder chosen"),
                        };
                    });
                    ui.horizontal(|ui| {
                        if ui.add_enabled(folder.is_some(), egui::Button::new("Export")).on_hover_text("Write the files; a name already taken gets a number, nothing is replaced").clicked() {
                            go = true;
                        }
                        if ui.button("Cancel").on_hover_text("Export nothing").clicked() {
                            cancel = true;
                        }
                    });
                });
                if go {
                    self.requests.push(ViewerRequest::ExportFiles {
                        paths,
                        to: folder.expect("a folder was chosen"),
                        format: Some(EACH_FORMATS[format].1.to_string()),
                        combine: false,
                        overwrite: false,
                    });
                    None
                } else if cancel || ctx.input(|i| i.key_pressed(egui::Key::Escape)) {
                    None
                } else {
                    if browse {
                        let mut d = FileDialog::new();
                        if let Some(dir) = folder.clone().or_else(|| paths.first().and_then(|p| p.parent()).map(Path::to_path_buf)) {
                            d = d.initial_directory(dir);
                        }
                        d.pick_directory();
                        dialog = Some(d);
                    }
                    Some(Pending::Each { paths, format, folder, dialog })
                }
            }
        };
    }
}

/// The name shown above the file list: the folder's own name (a drive or filesystem
/// root has none, so it shows the whole path).
/// The open documents split for the Files pane: `(saved outside `root`, never saved)`, each by name.
fn split_open_docs<'a>(docs: &'a [OpenDoc], root: Option<&Path>) -> (Vec<&'a OpenDoc>, Vec<&'a OpenDoc>) {
    let mut elsewhere: Vec<&OpenDoc> = docs
        .iter()
        .filter(|d| d.path.as_deref().is_some_and(|p| root.is_none_or(|r| !p.starts_with(r))))
        .collect();
    let mut unsaved: Vec<&OpenDoc> = docs.iter().filter(|d| d.path.is_none()).collect();
    elsewhere.sort_by_key(|d| d.name.to_lowercase());
    unsaved.sort_by_key(|d| d.name.to_lowercase());
    (elsewhere, unsaved)
}

fn folder_title(root: &Path) -> String {
    root.file_name()
        .and_then(|n| n.to_str())
        .map_or_else(|| root.display().to_string(), str::to_owned)
}

fn is_sequence_file(path: &Path) -> bool {
    path.extension()
        .and_then(|e| e.to_str())
        .map(|e| SEQUENCE_EXTS.contains(&e.to_ascii_lowercase().as_str()))
        .unwrap_or(false)
}

/// One line of a folder's listing.
#[derive(Debug, PartialEq)]
enum Row {
    /// A group heading: the kind and how many files are under it.
    Heading(Kind, usize),
    Path(PathBuf),
}

/// A name to order by: case-insensitive.
fn name_key(p: &Path) -> String {
    p.file_name().map(|n| n.to_string_lossy().to_lowercase()).unwrap_or_default()
}

/// The files of a folder in the order the pane shows them: by name, or by type (kind, extension,
/// name), reversed when `descending`; with `group`, the files of each kind together under a heading
/// (the groups keep their order, `descending` reverses the files inside them only).
fn order_files(files: Vec<PathBuf>, kinds: &[Kind], sort: SortBy, descending: bool, group: bool) -> Vec<Row> {
    let ext = |p: &Path| p.extension().map(|e| e.to_string_lossy().to_lowercase()).unwrap_or_default();
    let mut items: Vec<(Kind, PathBuf)> = kinds.iter().copied().zip(files).collect();
    let by_name = |a: &(Kind, PathBuf), b: &(Kind, PathBuf)| name_key(&a.1).cmp(&name_key(&b.1));
    let by_ext = |a: &(Kind, PathBuf), b: &(Kind, PathBuf)| ext(&a.1).cmp(&ext(&b.1)).then_with(|| by_name(a, b));
    if group {
        // Within a group the kind is the same, so Type falls to extension then name.
        let inner = |x: &(Kind, PathBuf), y: &(Kind, PathBuf)| if sort == SortBy::Type { by_ext(x, y) } else { by_name(x, y) };
        items.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| if descending { inner(b, a) } else { inner(a, b) }));
        let mut rows = Vec::new();
        let mut last = None;
        for (k, p) in items {
            if last != Some(k) {
                rows.push(Row::Heading(k, kinds.iter().filter(|x| **x == k).count()));
                last = Some(k);
            }
            rows.push(Row::Path(p));
        }
        return rows;
    }
    if sort == SortBy::Type {
        items.sort_by(|a, b| a.0.cmp(&b.0).then_with(|| by_ext(a, b)));
    } else {
        items.sort_by(by_name);
    }
    if descending {
        items.reverse();
    }
    items.into_iter().map(|(_, p)| Row::Path(p)).collect()
}

/// A group heading with a fold caret; true when it was clicked.
fn group_heading(ui: &mut egui::Ui, text: egui::RichText, folded: bool, tip: &str) -> bool {
    let caret = if folded { egui_phosphor::regular::CARET_RIGHT } else { egui_phosphor::regular::CARET_DOWN };
    let mut job = egui::text::LayoutJob::default();
    let font = egui::TextStyle::Body.resolve(ui.style());
    job.append(&format!("{caret} "), 0.0, egui::TextFormat { font_id: font, color: ui.visuals().weak_text_color(), ..Default::default() });
    let rich = egui::WidgetText::from(text).into_layout_job(ui.style(), egui::FontSelection::Default, egui::Align::LEFT);
    job.sections.extend(rich.sections.iter().cloned().map(|mut s| { s.byte_range = (s.byte_range.start + job.text.len())..(s.byte_range.end + job.text.len()); s }));
    job.text.push_str(&rich.text);
    ui.add(egui::Label::new(job).sense(egui::Sense::click())).on_hover_text(tip).on_hover_cursor(egui::CursorIcon::PointingHand).clicked()
}

/// What drawing the tree works with.
struct Tree<'a> {
    expanded: &'a mut HashSet<PathBuf>,
    selected: &'a mut Option<PathBuf>,
    picked: &'a mut Vec<PathBuf>,
    /// The rows as drawn last frame (a Shift-click's range) and as drawn now.
    order: &'a [PathBuf],
    order_now: &'a mut Vec<PathBuf>,
    kinds: &'a mut HashMap<PathBuf, Kind>,
    /// Files open in a tab.
    open_now: &'a HashSet<PathBuf>,
    /// The pointer was over a row this frame (so a click is not "outside").
    on_row: bool,
    show_ext: bool,
    sort: SortBy,
    descending: bool,
    group: bool,
    /// Group headings folded away (see `BrowserState::collapsed`).
    collapsed: &'a mut HashSet<String>,
    acts: &'a mut Vec<Act>,
}

impl Tree<'_> {
    /// Render a directory tree node. Returns a path if the user double-clicked a sequence file.
    fn show(&mut self, ui: &mut egui::Ui, dir: &Path) -> Option<PathBuf> {
        let mut open_file: Option<PathBuf> = None;

        let found: Vec<PathBuf> = WalkDir::new(dir).min_depth(1).max_depth(1).into_iter().filter_map(|e| e.ok()).map(|e| e.into_path()).collect();
        let (mut dirs, files): (Vec<PathBuf>, Vec<PathBuf>) = found.into_iter().partition(|p| p.is_dir());
        let files: Vec<PathBuf> = files.into_iter().filter(|p| is_sequence_file(p)).collect();
        let files = {
            let kinds: Vec<Kind> = files.iter().map(|p| *self.kinds.entry(p.clone()).or_insert_with(|| kind_of(p))).collect();
            order_files(files, &kinds, self.sort, self.descending, self.group)
        };
        dirs.sort_by_key(|p| name_key(p));
        if self.descending && self.sort == SortBy::Name {
            dirs.reverse();
        }
        let mut entries: Vec<Row> = dirs.into_iter().map(Row::Path).collect();
        entries.extend(files);

        // Set while the group being drawn is folded: its files are skipped up to the next heading.
        let mut folded = false;
        for row in entries {
            let path = match row {
                Row::Heading(kind, n) => {
                    ui.add_space(12.0);
                    let key = format!("{}|{}", dir.display(), kind.plural());
                    folded = self.collapsed.contains(&key);
                    let text = egui::RichText::new(format!("{}  {} ({n})", kind.icon(), kind.plural())).color(kind.color()).strong();
                    if group_heading(ui, text, folded, "Click to fold or unfold this group") {
                        if folded { self.collapsed.remove(&key); } else { self.collapsed.insert(key); }
                        folded = !folded;
                    }
                    continue;
                }
                Row::Path(p) if folded && !p.is_dir() => continue,
                Row::Path(p) => p,
            };
            if path.is_dir() {
                let is_expanded = self.expanded.contains(&path);
                let label = path.file_name().and_then(|n| n.to_str()).unwrap_or("?");

                let caret = if is_expanded { egui_phosphor::regular::CARET_DOWN } else { egui_phosphor::regular::CARET_RIGHT };
                let folder = if is_expanded { egui_phosphor::regular::FOLDER_OPEN } else { egui_phosphor::regular::FOLDER };
                let row = ui.selectable_label(false, format!("{caret} {folder}  {label}"));
                row_menu(&row, &path, false, self.show_ext, &[], self.acts);
                self.on_row |= row.hovered();
                if row.clicked() {
                    if is_expanded {
                        self.expanded.remove(&path);
                    } else {
                        self.expanded.insert(path.clone());
                    }
                }

                if is_expanded {
                    ui.indent(path.to_string_lossy().as_ref(), |ui| {
                        if let Some(p) = self.show(ui, &path) {
                            open_file = Some(p);
                        }
                    });
                }
            } else if is_sequence_file(&path) {
                let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("?");
                let shown = if self.show_ext { name } else { path.file_stem().and_then(|n| n.to_str()).unwrap_or(name) };
                let kind = *self.kinds.entry(path.clone()).or_insert_with(|| kind_of(&path));

                // The icon in the kind's color, then the name.
                let mut job = egui::text::LayoutJob::default();
                let font = egui::TextStyle::Button.resolve(ui.style());
                job.append(kind.icon(), 0.0, egui::TextFormat { font_id: font.clone(), color: kind.color(), ..Default::default() });
                job.append(&format!("  {shown}"), 0.0, egui::TextFormat { font_id: font.clone(), color: ui.visuals().text_color(), ..Default::default() });
                // A dot after the name marks a file that is open in a tab.
                let is_open = self.open_now.contains(&path);
                if is_open {
                    job.append("  \u{25CF}", 0.0, egui::TextFormat { font_id: font, color: ui.visuals().selection.bg_fill, ..Default::default() });
                }

                // One line: a long name is cut with an ellipsis (the tooltip has it whole) rather
                // than wrapped, which would drop the icon onto a line of its own.
                self.order_now.push(path.clone());
                let is_selected = self.picked.contains(&path) || (self.picked.is_empty() && self.selected.as_deref() == Some(&path));
                let response = ui
                    .scope(|ui| {
                        ui.style_mut().wrap_mode = Some(egui::TextWrapMode::Truncate);
                        ui.selectable_label(is_selected, job)
                    })
                    .inner
                    .on_hover_text(format!("{name}\n{}{}", kind.word(), if is_open { "\nOpen in a tab" } else { "" }));
                // A right-click on a file outside the selection selects just that one, as in a file
                // manager; the menu is then about the whole selection.
                if response.secondary_clicked() && !self.picked.contains(&path) {
                    *self.picked = vec![path.clone()];
                    *self.selected = Some(path.clone());
                }
                row_menu(&response, &path, true, self.show_ext, self.picked, self.acts);
                self.on_row |= response.hovered();

                if response.clicked() {
                    let (shift, command) = ui.input(|i| (i.modifiers.shift, i.modifiers.command));
                    click_pick(self.picked, self.selected, self.order, &path, shift, command);
                }

                if response.double_clicked() {
                    open_file = Some(path);
                }
            }
        }

        open_file
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clicks_select_toggle_and_range_over_the_rows() {
        let rows: Vec<PathBuf> = ["a", "b", "c", "d", "e"].iter().map(PathBuf::from).collect();
        let (mut picked, mut anchor) = (Vec::new(), None);
        let click = |p: &str, shift, cmd, picked: &mut Vec<PathBuf>, anchor: &mut Option<PathBuf>| click_pick(picked, anchor, &rows, Path::new(p), shift, cmd);
        click("b", false, false, &mut picked, &mut anchor);
        assert_eq!(picked, [PathBuf::from("b")]);
        click("d", true, false, &mut picked, &mut anchor);
        assert_eq!(picked, ["b", "c", "d"].map(PathBuf::from), "Shift takes the range");
        assert_eq!(anchor, Some(PathBuf::from("b")), "and keeps the anchor");
        click("a", true, false, &mut picked, &mut anchor);
        assert_eq!(picked, ["a", "b"].map(PathBuf::from), "a range upward from the anchor");
        click("e", false, true, &mut picked, &mut anchor);
        assert_eq!(picked, ["a", "b", "e"].map(PathBuf::from), "Ctrl adds one");
        click("a", false, true, &mut picked, &mut anchor);
        assert_eq!(picked, ["b", "e"].map(PathBuf::from), "and takes it off again");
        click("c", false, false, &mut picked, &mut anchor);
        assert_eq!(picked, [PathBuf::from("c")], "a plain click starts over");
    }

    #[test]
    fn files_sort_by_name_or_type_and_group_under_headings() {
        let files: Vec<PathBuf> = ["b.gb", "A.fasta", "c.sfpep", "d.sfdna", "e.sfpep"].iter().map(PathBuf::from).collect();
        let kinds = [Kind::Dna, Kind::Dna, Kind::Peptide, Kind::Dna, Kind::Peptide];
        let names = |rows: &[Row]| -> Vec<String> {
            rows.iter()
                .map(|r| match r {
                    Row::Heading(k, n) => format!("#{}:{n}", k.plural()),
                    Row::Path(p) => p.display().to_string(),
                })
                .collect()
        };
        let r = order_files(files.clone(), &kinds, SortBy::Name, false, false);
        assert_eq!(names(&r), ["A.fasta", "b.gb", "c.sfpep", "d.sfdna", "e.sfpep"], "by name, case-insensitive");
        let r = order_files(files.clone(), &kinds, SortBy::Name, true, false);
        assert_eq!(names(&r), ["e.sfpep", "d.sfdna", "c.sfpep", "b.gb", "A.fasta"]);
        let r = order_files(files.clone(), &kinds, SortBy::Type, false, false);
        assert_eq!(names(&r), ["A.fasta", "b.gb", "d.sfdna", "c.sfpep", "e.sfpep"], "kind, then extension, then name");
        let r = order_files(files.clone(), &kinds, SortBy::Name, false, true);
        assert_eq!(names(&r), ["#DNA sequences:3", "A.fasta", "b.gb", "d.sfdna", "#Peptides:2", "c.sfpep", "e.sfpep"]);
        let r = order_files(files, &kinds, SortBy::Name, true, true);
        assert_eq!(names(&r), ["#DNA sequences:3", "d.sfdna", "b.gb", "A.fasta", "#Peptides:2", "e.sfpep", "c.sfpep"], "descending reverses inside the groups");
    }

    #[test]
    fn the_heading_is_the_folders_own_name() {
        assert_eq!(folder_title(Path::new("/data/plasmids")), "plasmids");
        assert_eq!(folder_title(Path::new("/")), "/");
    }

    #[test]
    fn a_file_is_told_by_its_extension_and_by_what_is_in_it() {
        let dir = std::env::temp_dir().join(format!("sf_kinds_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let w = |n: &str, t: &str| {
            std::fs::write(dir.join(n), t).unwrap();
            dir.join(n)
        };
        assert_eq!(kind_of(&w("a.sfaln", "")), Kind::Alignment);
        assert_eq!(kind_of(&w("a.sfpep", "")), Kind::Peptide);
        assert_eq!(kind_of(&w("a.ab1", "")), Kind::Trace);
        assert_eq!(kind_of(&w("d.fasta", ">x\nACGTACGTAC\nGGTT\n")), Kind::Dna);
        assert_eq!(kind_of(&w("p.fasta", ">x\nMKVLAAGIVGLLLAQ\n")), Kind::Protein);
        assert_eq!(kind_of(&w("p.gb", "LOCUS       P1       120 aa            linear\n")), Kind::Protein);
        assert_eq!(kind_of(&w("d.gb", "LOCUS       D1       120 bp    DNA     linear\n")), Kind::Dna);
        std::fs::remove_dir_all(dir).ok();
    }

    /// Open documents outside the shown folder are "saved elsewhere"; those with no file are
    /// "unsaved"; the ones inside the folder are in neither (the tree shows them).
    #[test]
    fn open_documents_split_into_saved_elsewhere_and_unsaved() {
        let doc = |name: &str, path: Option<&str>| OpenDoc {
            name: name.into(),
            path: path.map(PathBuf::from),
            kind: Kind::Dna,
            tab: crate::tabs::Tab::View(seqforge_core::ViewId(1)),
        };
        let docs = vec![
            doc("inside.gb", Some("/lab/plasmids/inside.gb")),
            doc("Zed.gb", Some("/other/Zed.gb")),
            doc("alpha.gb", Some("/else/alpha.gb")),
            doc("new 2", None),
            doc("new 1", None),
        ];
        let (elsewhere, unsaved) = split_open_docs(&docs, Some(Path::new("/lab/plasmids")));
        assert_eq!(elsewhere.iter().map(|d| d.name.as_str()).collect::<Vec<_>>(), ["alpha.gb", "Zed.gb"]);
        assert_eq!(unsaved.iter().map(|d| d.name.as_str()).collect::<Vec<_>>(), ["new 1", "new 2"]);
        // With no folder open, every saved file is elsewhere.
        assert_eq!(split_open_docs(&docs, None).0.len(), 3);
    }

    #[test]
    fn a_duplicate_is_named_copy_and_never_overwrites() {
        let dir = std::env::temp_dir().join(format!("sf_dup_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let f = dir.join("pUC19.gb");
        std::fs::write(&f, "x").unwrap();
        assert_eq!(duplicate_name(&f), dir.join("pUC19 copy.gb"));
        std::fs::write(dir.join("pUC19 copy.gb"), "x").unwrap();
        assert_eq!(duplicate_name(&f), dir.join("pUC19 copy 2.gb"));
        std::fs::remove_dir_all(dir).ok();
    }

    #[test]
    fn opening_a_folder_remembers_it_most_recent_first_without_repeats() {
        let mut b = BrowserState::default();
        for p in ["/a", "/b", "/a"] {
            b.set_root(PathBuf::from(p));
        }
        assert_eq!(b.recent_folders, vec![PathBuf::from("/a"), PathBuf::from("/b")]);
        for i in 0..20 {
            b.set_root(PathBuf::from(format!("/f{i}")));
        }
        assert_eq!(b.recent_folders.len(), MAX_RECENT_FOLDERS);
    }
}
