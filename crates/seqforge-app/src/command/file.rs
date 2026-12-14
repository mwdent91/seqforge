//! File / document commands: Open, Close, recents, CLI install.

use std::path::{Path, PathBuf};

use egui_file_dialog::FileDialog;
use seqforge_core::{BioOps, DispatchError, Topology, ViewId, ViewerResponse};

use super::{active_selection, emit_selection_diff, layout, snapshot_focus_for_overlay};
use crate::app::AppState;
use crate::cli_install;
use crate::event::AppEvent;
use crate::focus::FocusScope;
use crate::overlay::Overlay;
use crate::tabs::Tab;

pub(super) fn apply_prompt_open(
    state: &mut AppState,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let mut dialog = crate::file_filters::open(FileDialog::new());
    dialog.pick_file();
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state
        .overlays
        .push_unique(Overlay::FileDialog(Box::new(dialog)))
    {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

pub(super) fn apply_clear_recent(
    state: &mut AppState,
) -> Result<Option<ViewerResponse>, DispatchError> {
    state.recent_files.clear();
    Ok(None)
}

/// Open `path`, dedup against already-open views, target the right
/// dock leaf, restore per-file state if a `pending_file_state` entry
/// exists, focus the new view.
pub(super) fn apply_open_file<B: BioOps>(
    state: &mut AppState,
    bio: &B,
    path: PathBuf,
) -> Result<Option<ViewerResponse>, DispatchError> {
    // A peptide opens in the peptide editor.
    if crate::peptide_tab::is_peptide_path(&path) {
        return super::peptide::open_file(state, path);
    }
    // An alignment document opens as its own kind of tab.
    if seqforge_bio::AlignmentDoc::is_alignment_path(&path) {
        return open_alignment_file(state, path);
    }
    // So does a sequencing trace: its bases with the chromatogram under them.
    if path.extension().and_then(|e| e.to_str()).is_some_and(|e| e.eq_ignore_ascii_case("ab1")) {
        return open_trace_file(state, path);
    }

    // A FASTA with several records can't be opened as one document. Rather than
    // erroring, offer to unpack it into a folder of single-sequence files (and
    // show that folder). Nothing is opened or added to recents until then.
    let scan = if seqforge_bio::is_native_path(&path) {
        seqforge_bio::scan_native(&path, UNPACK_PREVIEW_NAMES).ok()
    } else if seqforge_bio::is_fasta_path(&path) {
        seqforge_bio::scan_fasta(&path, UNPACK_PREVIEW_NAMES).ok()
    } else {
        None
    };
    if let Some(scan) = scan
        && scan.count > 1
    {
        return open_unpack_prompt(state, path, scan);
    }

    state.recent_files.retain(|p| p != &path);
    state.recent_files.insert(0, path.clone());
    state.recent_files.truncate(crate::app::MAX_RECENT);

    // Already open? Switch to its tab.
    if let Some(view_id) = state.workspace.find_view_for_path(&path) {
        state.workspace.focus_view(view_id);
        // Its tab may be missing (lost somehow): put it back rather than do nothing.
        if state.dock_state.find_tab(&Tab::View(view_id)).is_none() {
            layout::place_view_tab(state, view_id);
            layout::ensure_welcome_invariant(state);
        }
        layout::dock_activate_view(state, view_id);
        state.focus.set_scope(FocusScope::View(view_id));
        state.events.emit(AppEvent::TabSwitched { view: view_id });
        return Ok(Some(ViewerResponse::Ok));
    }

    let sel_before = active_selection(state);
    let view_id = state
        .workspace
        .open_path(&path, bio)
        .map_err(DispatchError::BioError)?;

    // If we have persisted state for this path (from session restore
    // OR from a prior close+reopen), apply it before the view paints.
    if let Some(fs) = state.pending_file_state.remove(&path) {
        if let Some(view) = state.workspace.view_mut(view_id) {
            view.selection = fs.selection.map_or(
                seqforge_core::ViewSelection::Text(seqforge_core::Selection::cursor(0)),
                seqforge_core::ViewSelection::Text,
            );
            view.scroll_pos = fs.scroll_pos;
        }
    }

    layout::place_view_tab(state, view_id);
    layout::ensure_welcome_invariant(state);
    layout::dock_activate_view(state, view_id);
    state.focus.set_scope(FocusScope::View(view_id));

    if let Some((name, len)) = state.workspace.view(view_id).and_then(|v| {
        state.workspace.buffers.get(v.buffer_id).and_then(|arc| {
            arc.read()
                .ok()
                .map(|b| (seqforge_session::display_name(&b), b.len()))
        })
    }) {
        state.events.emit(AppEvent::DocOpened { name, len });
    }

    emit_selection_diff(state, sel_before);
    Ok(Some(ViewerResponse::Ok))
}

/// Open an `.ab1` sequencing trace as a tab (one already open is brought forward).
fn open_trace_file(
    state: &mut AppState,
    path: PathBuf,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let id = seqforge_session::trace_align::open_read(&mut state.workspace, &path)?;
    state.recent_files.retain(|p| p != &path);
    state.recent_files.insert(0, path.clone());
    state.recent_files.truncate(crate::app::MAX_RECENT);
    layout::show_alignment_tab(state, id);
    Ok(Some(ViewerResponse::Ok))
}

/// `reveal`: show `path` in the system file manager. A file is selected in its folder, a folder
/// is opened.
pub(super) fn apply_reveal(path: &str) -> Result<Option<ViewerResponse>, DispatchError> {
    let p = Path::new(path);
    if !p.exists() {
        return Err(DispatchError::InvalidInput(format!("{path}: no such file or folder")));
    }
    reveal_in_file_manager(p).map_err(|e| DispatchError::InvalidInput(format!("{path}: {e}")))?;
    Ok(Some(ViewerResponse::Ok))
}

/// The files open in a tab (sequences, alignments, peptides): the Files pane marks them, and the
/// `files` verb will not rename them.
pub(crate) fn open_paths(workspace: &seqforge_session::Workspace, peptides: &crate::peptide_tab::Peptides) -> std::collections::HashSet<PathBuf> {
    let mut out: std::collections::HashSet<PathBuf> = std::collections::HashSet::new();
    for view in workspace.views.values() {
        if let Some(arc) = workspace.buffers.get(view.buffer_id) {
            if let Ok(buf) = arc.read() {
                out.extend(buf.source_path.clone());
            }
        }
    }
    out.extend(workspace.alignments.values().filter_map(|a| a.path.clone()));
    out.extend(peptides.ids().into_iter().filter_map(|id| peptides.get(id).and_then(|d| d.path.clone())));
    out
}

/// Every document open in a tab, for the Files pane's **Saved elsewhere** and **Unsaved** lists:
/// sequences (one entry per file, not per view), alignments and peptides.
pub(crate) fn open_docs(workspace: &seqforge_session::Workspace, peptides: &crate::peptide_tab::Peptides) -> Vec<crate::browser::OpenDoc> {
    use crate::browser::{Kind, OpenDoc};
    use crate::tabs::Tab;
    let mut out = Vec::new();
    let mut seen = std::collections::HashSet::new();
    let mut views: Vec<_> = workspace.views.values().filter(|v| v.kind == seqforge_core::ViewKind::TextView).collect();
    views.sort_by_key(|v| v.id.0);
    for view in views {
        if !seen.insert(view.buffer_id) {
            continue;
        }
        if let Some(arc) = workspace.buffers.get(view.buffer_id)
            && let Ok(buf) = arc.read()
        {
            let kind = if buf.molecule.is_protein() { Kind::Protein } else { Kind::Dna };
            out.push(OpenDoc { name: seqforge_session::display_name(&buf), path: buf.source_path.clone(), kind, tab: Tab::View(view.id) });
        }
    }
    for (id, a) in &workspace.alignments {
        out.push(OpenDoc { name: a.doc.name.clone(), path: a.path.clone(), kind: Kind::Alignment, tab: Tab::Alignment(*id) });
    }
    for id in peptides.ids() {
        if let Some(d) = peptides.get(id) {
            out.push(OpenDoc { name: d.name.clone(), path: d.path.clone(), kind: Kind::Peptide, tab: Tab::Peptide(id) });
        }
    }
    out
}

/// The `files` verb: `open-folder`, `duplicate`, `rename`, `move` and `delete` on `path`.
pub(super) fn apply_files(
    state: &mut AppState,
    action: &str,
    path: &str,
    to: Option<&str>,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let bad = |m: String| DispatchError::InvalidInput(m);
    let p = PathBuf::from(path);
    if !p.exists() {
        return Err(bad(format!("{path}: no such file or folder")));
    }
    let need_to = || to.filter(|t| !t.trim().is_empty()).ok_or_else(|| bad(format!("{action} needs --to")));
    let parent = p.parent().unwrap_or_else(|| Path::new(".")).to_path_buf();
    match action {
        "open-folder" => {
            if !p.is_dir() {
                return Err(bad(format!("{path}: not a folder")));
            }
            state.browser.set_root(p);
        }
        "duplicate" => {
            let dest = match to.filter(|t| !t.trim().is_empty()) {
                Some(name) => parent.join(name),
                None => crate::browser::duplicate_name(&p),
            };
            if dest.exists() {
                return Err(bad(format!("{}: already exists", dest.display())));
            }
            std::fs::copy(&p, &dest).map_err(|e| bad(format!("{}: {e}", dest.display())))?;
        }
        "rename" => {
            // An open file's tab points at its name, so the file must be closed first.
            if open_paths(&state.workspace, &state.peptides).contains(&p) {
                return Err(bad(format!("{path}: it is open; close it before renaming")));
            }
            let name = need_to()?;
            if name.contains(['/', '\\']) {
                return Err(bad(format!("{name}: a name, not a path (use move to change folder)")));
            }
            // The extension is the file's own: a name without one keeps it, one with another is refused.
            let own = p.extension().and_then(|e| e.to_str()).unwrap_or("");
            let given = Path::new(name).extension().and_then(|e| e.to_str()).unwrap_or("");
            let name = if given.is_empty() && !own.is_empty() {
                format!("{name}.{own}")
            } else if given.eq_ignore_ascii_case(own) {
                name.to_string()
            } else {
                return Err(bad(format!("{name}: a rename cannot change the extension (.{own})")));
            };
            let dest = parent.join(name);
            if dest.exists() {
                return Err(bad(format!("{}: already exists", dest.display())));
            }
            std::fs::rename(&p, &dest).map_err(|e| bad(format!("{path}: {e}")))?;
            follow(state, &p, Some(&dest));
        }
        "move" => {
            let dir = PathBuf::from(need_to()?);
            if !dir.is_dir() {
                return Err(bad(format!("{}: not a folder", dir.display())));
            }
            let dest = dir.join(p.file_name().ok_or_else(|| bad(format!("{path}: no file name")))?);
            if dest.exists() {
                return Err(bad(format!("{}: already exists", dest.display())));
            }
            // A rename fails across drives; copy and remove then.
            if std::fs::rename(&p, &dest).is_err() {
                std::fs::copy(&p, &dest).map_err(|e| bad(format!("{}: {e}", dest.display())))?;
                std::fs::remove_file(&p).map_err(|e| bad(format!("{path}: {e}")))?;
            }
            follow(state, &p, Some(&dest));
        }
        "copy" => {
            let dir = PathBuf::from(need_to()?);
            if !dir.is_dir() {
                return Err(bad(format!("{}: not a folder", dir.display())));
            }
            let dest = dir.join(p.file_name().ok_or_else(|| bad(format!("{path}: no file name")))?);
            if dest.exists() {
                return Err(bad(format!("{}: already exists", dest.display())));
            }
            std::fs::copy(&p, &dest).map_err(|e| bad(format!("{}: {e}", dest.display())))?;
        }
        "convert" => {
            let written = seqforge_bio::convert_to_native(&p).map_err(|e| bad(e.to_string()))?;
            let names: Vec<String> = written.iter().filter_map(|w| w.file_name().map(|n| n.to_string_lossy().into_owned())).collect();
            state.toasts.success(format!("Converted to {}", names.join(", ")));
        }
        "delete" => {
            trash::delete(&p).map_err(|e| bad(format!("{path}: {e}")))?;
            follow(state, &p, None);
        }
        other => return Err(bad(format!("unknown action {other:?}: use open-folder, duplicate, rename, move, copy, delete or convert"))),
    }
    Ok(Some(ViewerResponse::Ok))
}

/// The `export-files` verb (the Files pane's multi-select export): run it, then say what was
/// written and what was left out.
pub(super) fn apply_export_files<B: BioOps>(
    state: &mut AppState,
    bio: &B,
    req: seqforge_core::ViewerRequest,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let resp = super::dispatch_active(state, bio, req)?;
    if let ViewerResponse::Exported { written, records, skipped } = &resp {
        let files = if written.len() == 1 { "1 file".to_string() } else { format!("{} files", written.len()) };
        state.toasts.info(format!("Exported {records} sequences into {files}"));
        if !skipped.is_empty() {
            state.toasts.warning(format!("Left out: {}", skipped.join("; ")));
        }
    }
    Ok(Some(resp))
}

/// `config-csv-restore`: a settings table's file is rewritten from the program's defaults; what the
/// app holds of it (the peptide library, the config and the tables read from it) is read again.
pub(super) fn apply_config_csv_restore<B: BioOps>(
    state: &mut AppState,
    bio: &B,
    req: seqforge_core::ViewerRequest,
) -> Result<Option<ViewerResponse>, DispatchError> {
    use seqforge_session::config_csv::ConfigCsv;
    let resp = super::dispatch_active(state, bio, req)?;
    if let ViewerResponse::ConfigCsvRestored { table, .. } = &resp {
        if matches!(ConfigCsv::parse(table), Some(ConfigCsv::PeptideResidues | ConfigCsv::PeptideGroups)) {
            let (lib, warnings) = seqforge_session::peptide_tables::load(&state.workspace.data_dir().unwrap_or_else(seqforge_session::tables::data_dir));
            state.peptides.set_library(lib, warnings);
        } else {
            super::reload_config_with(state, false)?;
        }
        state.toasts.success(format!("Restored {table} to defaults"));
    }
    Ok(Some(resp))
}

/// A file moved or went: the recent list and the Files pane's selection follow it.
fn follow(state: &mut AppState, from: &Path, to: Option<&Path>) {
    for r in state.recent_files.iter_mut().filter(|r| r.as_path() == from) {
        if let Some(t) = to {
            *r = t.to_path_buf();
        }
    }
    if to.is_none() {
        state.recent_files.retain(|r| r.as_path() != from);
    }
    if state.browser.selected.as_deref() == Some(from) {
        state.browser.selected = to.map(Path::to_path_buf);
    }
    // The multi-selection follows too (a file that went leaves it).
    let picked = std::mem::take(&mut state.browser.picked);
    state.browser.picked = picked
        .into_iter()
        .filter_map(|p| if p == from { to.map(Path::to_path_buf) } else { Some(p) })
        .collect();
}

/// `p` the way Explorer reads it: absolute, backslashes only, no `\\?\` prefix (Explorer opens
/// Documents instead for a path with forward slashes or the prefix).
#[cfg(any(target_os = "windows", test))]
fn explorer_path(p: &Path) -> String {
    let raw = p.display().to_string();
    let plain = match raw.strip_prefix(r"\\?\UNC\") {
        Some(rest) => format!(r"\\{rest}"),
        None => raw.strip_prefix(r"\\?\").map_or(raw.clone(), str::to_string),
    };
    let plain = plain.replace('/', "\\");
    if Path::new(&plain).is_absolute() {
        return plain;
    }
    std::env::current_dir().map(|d| d.join(&plain).display().to_string()).unwrap_or(plain)
}

/// Start the platform's file manager on `p` (Explorer's `/select,`, Finder's `-R`, `xdg-open` on
/// the containing folder). Does not wait for it: Explorer reports a failure status even when it
/// worked.
pub(crate) fn reveal_in_file_manager(p: &Path) -> Result<(), String> {
    use std::process::Command;
    #[cfg(target_os = "windows")]
    let mut cmd = {
        use std::os::windows::process::CommandExt;
        let mut c = Command::new("explorer");
        let path = explorer_path(p);
        if p.is_dir() {
            c.raw_arg(format!("\"{path}\""));
        } else {
            // `/select,"<path>"` written out by hand: the normal argument quoting wraps the whole
            // of `/select,<path>` in quotes when the path has a space, which Explorer cannot read
            // and answers by opening the Documents folder.
            c.raw_arg(format!("/select,\"{path}\""));
        }
        c
    };
    #[cfg(target_os = "macos")]
    let mut cmd = {
        let mut c = Command::new("open");
        if !p.is_dir() {
            c.arg("-R");
        }
        c.arg(p);
        c
    };
    #[cfg(not(any(target_os = "windows", target_os = "macos")))]
    let mut cmd = {
        let mut c = Command::new("xdg-open");
        c.arg(if p.is_dir() { p } else { p.parent().unwrap_or(p) });
        c
    };
    cmd.spawn().map(|_| ()).map_err(|e| e.to_string())
}

/// Open a `.sfaln` alignment file as a tab (one already open is brought forward).
fn open_alignment_file(
    state: &mut AppState,
    path: PathBuf,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let id = seqforge_session::align::open_file(&mut state.workspace, &path)?;
    state.recent_files.retain(|p| p != &path);
    state.recent_files.insert(0, path.clone());
    state.recent_files.truncate(crate::app::MAX_RECENT);
    layout::show_alignment_tab(state, id);
    Ok(Some(ViewerResponse::Ok))
}

/// Handle `AppCommand::PromptSaveAlignment`: a Save dialog for the alignment, offering
/// its own folder and a name with the right extension. The pick becomes `align-save`.
pub(super) fn apply_prompt_save_alignment(
    state: &mut AppState,
    id: seqforge_core::AlignId,
    format: String,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let Some(open) = state.workspace.alignment(id) else {
        return Err(DispatchError::InvalidInput(format!(
            "no open alignment {}",
            id.0
        )));
    };
    // A single sequence (an opened sequencing read) is saved as a sequence — GenBank or FASTA, with
    // no chromatogram — not as an alignment.
    let read = open.doc.rows.len() == 1;
    let format = if read && format == "sfaln" { "genbank".to_string() } else { format };
    let stem: String = open
        .doc
        .name
        .chars()
        .map(|c| {
            if c.is_alphanumeric() || "-_ ".contains(c) {
                c
            } else {
                '_'
            }
        })
        .collect();
    let name = format!(
        "{}.{}",
        stem.trim(),
        crate::app::alignment_extension(&format)
    );
    let dir = open
        .path
        .as_deref()
        .and_then(Path::parent)
        .filter(|d| d.is_dir())
        .map(Path::to_path_buf);
    let mut dialog = if read && format == "genbank" {
        crate::file_filters::save_sequence(FileDialog::new(), false)
    } else {
        crate::file_filters::save_alignment(FileDialog::new(), &format)
    }
    .default_file_name(&name);
    // The folder open in the Files pane comes first, then the document's own.
    if let Some(dir) = state.browser.save_dir().or(dir) {
        dialog = dialog.initial_directory(dir);
    }
    dialog.save_file();
    state.pending_align_save = Some((id, format));
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state
        .overlays
        .push_unique(Overlay::FileDialog(Box::new(dialog)))
    {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

/// How many record names the unpack prompt previews.
const UNPACK_PREVIEW_NAMES: usize = 8;

/// Push the "Multi-sequence FASTA" prompt for `path`, destination defaulting to
/// the folder the file is in.
fn open_unpack_prompt(
    state: &mut AppState,
    path: PathBuf,
    scan: seqforge_bio::FastaScan,
) -> Result<Option<ViewerResponse>, DispatchError> {
    // The subfolder goes beside the file by default, named for the file.
    let location = path
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .map(Path::to_path_buf)
        .unwrap_or_else(|| PathBuf::from("."));
    let folder = seqforge_bio::unpack_folder_name(&path, None);
    snapshot_focus_for_overlay(state);
    let prompt = crate::overlay::UnpackFasta {
        source: path,
        count: scan.count,
        names: scan.names,
        location: location.display().to_string(),
        folder,
        dialog: None,
    };
    if let Some(tag) = state
        .overlays
        .push_unique(Overlay::UnpackFasta(Box::new(prompt)))
    {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(Some(ViewerResponse::Ok))
}

/// Confirm the unpack prompt: split `source` into one FASTA per record, inside a
/// subfolder `folder` (blank = named for the file) of `location` — the same
/// `unpack-fasta` verb the CLI runs — then show **that subfolder** in the Files
/// pane and close the prompt. If unpacking fails the prompt stays open and the
/// error is toasted, so the location can be corrected.
pub(super) fn apply_confirm_unpack_fasta<B: BioOps>(
    state: &mut AppState,
    bio: &B,
    source: PathBuf,
    location: PathBuf,
    folder: String,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let folder = folder.trim();
    let resp = super::dispatch_active(
        state,
        bio,
        seqforge_core::ViewerRequest::UnpackFasta {
            input: source,
            out: Some(location),
            folder: (!folder.is_empty()).then(|| folder.to_owned()),
        },
    )?;
    if let ViewerResponse::Unpacked {
        count,
        dir,
        skipped,
        ..
    } = &resp
    {
        // The Files pane takes over the subfolder that was actually created (it may
        // be a numbered sibling if the name was taken), and is shown if hidden.
        state.browser.root = Some(PathBuf::from(dir));
        state.browser.expanded.clear();
        state.browser.selected = None;
        state.show_files = true;
        let mut msg = format!("Unpacked {count} sequences into {dir}");
        if !skipped.is_empty() {
            msg.push_str(&format!(" ({} empty skipped)", skipped.len()));
        }
        state.toasts.success(msg);
    }
    super::nav::apply_dismiss_overlay(state)?;
    Ok(Some(resp))
}

/// Test helpers: production New / Pcr / Digest go through
/// [`super::execute_and_present`] via `AppCommand::Viewer`.
#[cfg(test)]
pub(super) fn apply_new(
    state: &mut AppState,
    circular: bool,
    name: Option<String>,
) -> Result<Option<ViewerResponse>, DispatchError> {
    super::execute_and_present(
        state,
        &seqforge_session::Bio,
        seqforge_core::ViewerRequest::New {
            circular,
            name,
            protein: false,
        },
    )
}

#[cfg(test)]
pub(super) fn apply_pcr(
    state: &mut AppState,
    view: Option<ViewId>,
    fwd: seqforge_core::PrimerId,
    rev: seqforge_core::PrimerId,
    name: Option<String>,
) -> Result<Option<ViewerResponse>, DispatchError> {
    super::execute_and_present(
        state,
        &seqforge_session::Bio,
        seqforge_core::ViewerRequest::Pcr {
            fwd,
            rev,
            name,
            target: seqforge_core::Target { view, path: None },
        },
    )
}

/// Materialize one digest fragment as its own buffer — the opt-in single-fragment
/// export (decision 25; the only per-fragment `new_buffer_annotated`). Recomputes
/// the digest on the source, picks `index`, and promotes its slice.
pub(super) fn apply_export_fragment(
    state: &mut AppState,
    source_view: ViewId,
    index: usize,
) -> Result<Option<ViewerResponse>, DispatchError> {
    use seqforge_core::Annotations;

    struct Built {
        name: String,
        bytes: Vec<u8>,
        ann: Annotations,
        topology: Topology,
    }

    let built = state.workspace.with_buffer(source_view, |v, buf, ann| {
        let query = v.fragments_query.clone().unwrap_or_default();
        let methyl = v.methylation;
        let (frags, _, _) = seqforge_bio::digest_resolved(
            &buf.text,
            &buf.name,
            buf.is_circular(),
            ann,
            &query,
            &methyl,
        );
        let frag = frags
            .into_iter()
            .nth(index)
            .ok_or_else(|| DispatchError::InvalidInput(format!("no fragment #{index}")))?;
        Ok::<Built, DispatchError>(Built {
            name: format!("{} fragment {}", buf.name, index + 1),
            topology: frag.topology,
            bytes: frag.slice.bytes,
            ann: Annotations::from_parts(frag.slice.features, frag.slice.primers),
        })
    })??;

    let view_id =
        state
            .workspace
            .new_buffer_annotated(built.name, built.bytes, built.topology, built.ann);
    layout::place_view_tab(state, view_id);
    layout::ensure_welcome_invariant(state);
    layout::dock_activate_view(state, view_id);
    state.focus.set_scope(FocusScope::View(view_id));

    Ok(Some(ViewerResponse::Ok))
}

pub(super) fn apply_close_doc(
    state: &mut AppState,
) -> Result<Option<ViewerResponse>, DispatchError> {
    // Ctrl+W on a peptide's tab closes the peptide.
    if let Some(id) = super::peptide::focused_peptide(state) {
        // With unsaved changes this raises the Save / Discard / Cancel prompt instead.
        if state.peptides.get(id).is_some_and(|d| d.dirty) {
            state.unsaved_prompt = Some((super::UnsavedDoc::Peptide(id), false));
            return Ok(None);
        }
        state.peptides.remove(id);
        state.pane_peptide = None;
        layout::reconcile_dock(state);
        return Ok(Some(ViewerResponse::Ok));
    }
    let view_id = state
        .workspace
        .active_view()
        .ok_or(DispatchError::NoActiveView)?
        .id;
    apply_close_view(state, view_id)
}

/// Close one view: stash its UI state by path (so a subsequent
/// reopen picks up selection/scroll), remove from dock, drop from
/// workspace, drop buffer if last reference, fire events.
pub(super) fn apply_close_view(
    state: &mut AppState,
    view_id: ViewId,
) -> Result<Option<ViewerResponse>, DispatchError> {
    // Data-loss guard: closing the *last* view onto a dirty buffer drops the
    // buffer (and its edits). Prompt first. The modal's Discard path clears
    // `dirty` before re-issuing CloseTab, so this doesn't loop.
    if view_dirty_and_last_ref(state, view_id) {
        push_dirty_close_confirm(state, view_id, false);
        return Ok(None);
    }

    let sel_before = active_selection(state);

    // Capture per-file state under the buffer's path so a later
    // reopen restores selection/scroll. This makes close+reopen
    // feel editor-grade without explicit user action.
    let buffer_id = state
        .workspace
        .view(view_id)
        .ok_or(DispatchError::ViewNotFound(view_id))?
        .buffer_id;
    if let Some(view) = state.workspace.view(view_id) {
        if let Some(arc) = state.workspace.buffers.get(view.buffer_id) {
            if let Ok(buf) = arc.read() {
                if let Some(path) = buf.source_path.clone() {
                    state.pending_file_state.insert(
                        path,
                        crate::persistence::FileState {
                            selection: view.selection.text_range(),
                            scroll_pos: view.scroll_pos,
                        },
                    );
                }
            }
        }
    }

    let last_ref = state
        .workspace
        .views
        .values()
        .filter(|v| v.buffer_id == buffer_id)
        .count()
        == 1;

    if let Some((si, ni, ti)) = state.dock_state.find_tab(&Tab::View(view_id)) {
        let _ = state.dock_state.remove_tab((si, ni, ti));
    }
    state.workspace.close_view(view_id)?;
    // The render cache is keyed by `ViewId` and no longer owned by the
    // workspace, so the close path prunes it explicitly.
    state.seq_views.retain_open(&state.workspace);
    layout::ensure_welcome_invariant(state);

    state.events.emit(AppEvent::TabClosed { view: view_id });
    if last_ref {
        state.events.emit(AppEvent::DocClosed);
    }
    emit_selection_diff(state, sel_before);
    Ok(Some(ViewerResponse::Ok))
}

// ── Editor save (Phase 12e) ────────────────────────────────────────────────--

/// Write `vid`'s buffer + annotations to `path` via `seqforge-bio::save`,
/// clear `dirty` on success, and toast either way. The synchronous core shared
/// by `edit::apply_save` (path known) and the Save-As dialog follow-up.
pub(super) fn save_buffer(
    state: &mut AppState,
    vid: ViewId,
    path: &Path,
    force: bool,
) -> Result<(), DispatchError> {
    // External-change guard: if the file changed on disk since we loaded (or
    // last saved) it, block the write unless `force`. The GUI gets a modal to
    // resolve it; a returned SaveConflict feeds CLI/agent callers (its toast is
    // suppressed in app.rs since the modal already explains it).
    if !force {
        let loaded = state
            .workspace
            .with_buffer(vid, |_, buf, _| buf.loaded_hash)?;
        if let Some(loaded) = loaded {
            if let Some(disk) = seqforge_session::hash_file_bytes(path) {
                if disk != loaded {
                    push_save_conflict(state, vid, path);
                    return Err(DispatchError::SaveConflict(path.display().to_string()));
                }
            }
        }
    }

    let result = state.workspace.with_buffer_mut(vid, |_, buf, ann| {
        let r = seqforge_bio::save(buf, ann, path);
        if r.is_ok() {
            buf.dirty = false;
            // Re-baseline the on-disk hash to what we just wrote, so a later
            // save doesn't spuriously flag our own write as an external change.
            buf.loaded_hash = seqforge_session::hash_file_bytes(path);
        }
        r
    })?;
    match result {
        Ok(()) => {
            state.toasts.success(format!("Saved {}", path.display()));
            Ok(())
        }
        Err(e) => {
            state.toasts.error(format!("Save failed: {e}"));
            Err(DispatchError::BioError(e.to_string()))
        }
    }
}

/// Save a buffer by id (used when recipe export must flush dirty sources that
/// may not be the active view). Finds any view onto the buffer for conflict UI;
/// if none exist, writes without the conflict modal path.
pub(super) fn save_buffer_id(
    state: &mut AppState,
    bid: seqforge_core::BufferId,
    force: bool,
) -> Result<(), DispatchError> {
    let path = state
        .workspace
        .buffers
        .get(bid)
        .and_then(|arc| arc.read().ok().and_then(|b| b.source_path.clone()))
        .ok_or_else(|| DispatchError::InvalidInput(format!("buffer {bid} has no path to save")))?;

    if let Some(vid) = state
        .workspace
        .views
        .values()
        .find(|v| v.buffer_id == bid)
        .map(|v| v.id)
    {
        return save_buffer(state, vid, &path, force);
    }

    // No open view — still persist bytes (recipe source can outlive a closed tab
    // only if the buffer remains; normally there is a view).
    if !force {
        let loaded = state
            .workspace
            .buffers
            .get(bid)
            .and_then(|arc| arc.read().ok().map(|b| b.loaded_hash))
            .flatten();
        if let Some(loaded) = loaded {
            if let Some(disk) = seqforge_session::hash_file_bytes(&path) {
                if disk != loaded {
                    state.toasts.warning(format!(
                        "\"{}\" changed on disk — open the sequence and Save to resolve",
                        path.display()
                    ));
                    return Err(DispatchError::SaveConflict(path.display().to_string()));
                }
            }
        }
    }

    let arc = state
        .workspace
        .buffers
        .get(bid)
        .ok_or_else(|| DispatchError::InvalidInput(format!("buffer {bid} gone")))?;
    let mut buf = arc.write().map_err(|_| DispatchError::PoisonedLock)?;
    let ann = state
        .workspace
        .buffers
        .annotations(bid)
        .cloned()
        .unwrap_or_default();
    match seqforge_bio::save(&buf, &ann, &path) {
        Ok(()) => {
            buf.dirty = false;
            buf.loaded_hash = seqforge_session::hash_file_bytes(&path);
            state.toasts.success(format!("Saved {}", path.display()));
            Ok(())
        }
        Err(e) => {
            state.toasts.error(format!("Save failed: {e}"));
            Err(DispatchError::BioError(e.to_string()))
        }
    }
}

/// Push the Overwrite/Reload/Cancel conflict modal for a save blocked by the
/// external-change guard.
fn push_save_conflict(state: &mut AppState, view_id: ViewId, path: &Path) {
    if let Some(tag) = state.overlays.push_unique(Overlay::SaveConflict {
        view_id,
        path: path.to_path_buf(),
    }) {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
}

/// Is `view_id`'s buffer dirty *and* is this the only view referencing it?
/// (Closing a non-last view loses nothing — the buffer stays alive.)
pub(super) fn view_dirty_and_last_ref(state: &AppState, view_id: ViewId) -> bool {
    let Some(view) = state.workspace.view(view_id) else {
        return false;
    };
    let bid = view.buffer_id;
    let dirty = state
        .workspace
        .buffers
        .get(bid)
        .and_then(|arc| arc.read().ok().map(|b| b.dirty))
        .unwrap_or(false);
    if !dirty {
        return false;
    }
    state
        .workspace
        .views
        .values()
        .filter(|v| v.buffer_id == bid)
        .count()
        == 1
}

/// Push the Save/Discard/Cancel modal for closing/quitting with unsaved work.
pub(crate) fn push_dirty_close_confirm(state: &mut AppState, view_id: ViewId, quitting: bool) {
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state
        .overlays
        .push_unique(Overlay::DirtyCloseConfirm { view_id, quitting })
    {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
}

/// Handle `AppCommand::Quit`: flag the request; the update loop routes it
/// through the same dirty-buffer intercept as an OS window close.
pub(super) fn apply_quit(state: &mut AppState) -> Result<Option<ViewerResponse>, DispatchError> {
    state.quit_requested = true;
    Ok(None)
}

/// Handle `AppCommand::OpenRevertConfirm`: raise the revert confirm modal.
pub(super) fn apply_open_revert_confirm(
    state: &mut AppState,
    view: Option<ViewId>,
) -> Result<Option<ViewerResponse>, DispatchError> {
    // A peptide's tab in front: its own revert (a confirm only when it has unsaved changes).
    if view.is_none()
        && let Some(id) = super::peptide::focused_peptide(state)
    {
        return super::peptide::apply_revert_confirm(state, id);
    }
    let vid = seqforge_session::edit::resolve_target(&state.workspace, view)?;
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state
        .overlays
        .push_unique(Overlay::ConfirmRevert { view_id: vid })
    {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

/// Handle `AppCommand::RevertBuffer`: reload the target buffer from disk,
/// discarding in-memory text, annotations, and undo history.
pub(super) fn apply_revert(
    state: &mut AppState,
    bio: &dyn BioOps,
    view: Option<ViewId>,
) -> Result<Option<ViewerResponse>, DispatchError> {
    if view.is_none()
        && let Some(id) = super::peptide::focused_peptide(state)
    {
        return super::peptide::revert(state, id);
    }
    let vid = seqforge_session::edit::resolve_target(&state.workspace, view)?;
    let path = state
        .workspace
        .with_buffer(vid, |_, buf, _| buf.source_path.clone())?
        .ok_or_else(|| {
            DispatchError::InvalidInput("buffer has no source file to revert to".into())
        })?;
    state.workspace.revert_from_disk(vid, &path, bio)?;
    state
        .toasts
        .success(format!("Reverted to {}", path.display()));
    Ok(Some(ViewerResponse::Ok))
}

/// A save to a FASTA file that would drop annotations, held until the user decides:
/// save as FASTA anyway, save as GenBank instead (which keeps them), or cancel.
#[derive(Debug, Clone)]
pub(crate) struct FastaSavePrompt {
    pub view: ViewId,
    pub path: PathBuf,
    pub features: usize,
    pub primers: usize,
}

impl FastaSavePrompt {
    /// The GenBank file this would be saved as instead: same name, `.gb`.
    pub fn genbank_path(&self) -> PathBuf {
        self.path.with_extension("gb")
    }
}

/// FASTA holds only the sequence. If saving `vid` to `path` would silently drop
/// features or primers, raise the [`FastaSavePrompt`] and return `true` (the save
/// waits for the answer); otherwise `false` and the caller saves.
pub(super) fn guard_fasta_save(state: &mut AppState, vid: ViewId, path: &Path) -> bool {
    if !seqforge_bio::is_fasta_path(path) {
        return false;
    }
    let lost = state
        .workspace
        .with_buffer(vid, |_, _, ann| (ann.len(), ann.primers_len()))
        .ok();
    match lost {
        Some((features, primers)) if features + primers > 0 => {
            state.pending_fasta_save = Some(FastaSavePrompt {
                view: vid,
                path: path.to_path_buf(),
                features,
                primers,
            });
            true
        }
        _ => false,
    }
}

/// Write `path` for a Save-As. Save-As targets a user-chosen path — the external-change
/// guard is about the *original* source — so it forces. When the format differs from
/// the file being edited (FASTA ↔ GenBank), the document stays as it was (still
/// modified if it was) and the file just written opens in a new tab.
fn finish_save_as(state: &mut AppState, vid: ViewId, path: &Path) -> Result<(), DispatchError> {
    let (source, was_dirty, hash) = state.workspace.with_buffer(vid, |_, buf, _| {
        (buf.source_path.clone(), buf.dirty, buf.loaded_hash)
    })?;
    // A GenBank or FASTA document saved in SeqForge's own format moves there: it now lives at
    // `path`, and the next Ctrl+S saves there.
    let moves = seqforge_bio::is_native_path(path) && source.as_deref().is_some_and(|s| !seqforge_bio::is_native_path(s));
    let converts = !moves
        && source
            .as_deref()
            .is_some_and(|s| seqforge_bio::is_fasta_path(s) != seqforge_bio::is_fasta_path(path));
    save_buffer(state, vid, path, true)?;
    // A document that had no file now lives at `path`: its tab takes the file's name and the
    // next Ctrl+S saves there without asking.
    if source.is_none() || moves {
        state.workspace.with_buffer_mut(vid, |_, buf, _| {
            buf.source_path = Some(path.to_path_buf());
        })?;
    }
    if converts {
        state.workspace.with_buffer_mut(vid, |_, buf, _| {
            buf.dirty = was_dirty;
            buf.loaded_hash = hash;
        })?;
        state
            .pending_commands
            .push((super::AppCommand::OpenFile(path.to_path_buf()), None));
    }
    Ok(())
}

/// Handle `AppCommand::SaveDocumentConfirmed`: the user accepted the FASTA warning.
pub(super) fn apply_save_confirmed(
    state: &mut AppState,
    view: ViewId,
    path: PathBuf,
) -> Result<Option<ViewerResponse>, DispatchError> {
    finish_save_as(state, view, &path)?;
    Ok(Some(ViewerResponse::Ok))
}

/// Handle `AppCommand::SaveDocument`: resolve the view and save to `path`.
pub(super) fn apply_save_document(
    state: &mut AppState,
    view: Option<ViewId>,
    path: PathBuf,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let vid = seqforge_session::edit::resolve_target(&state.workspace, view)?;
    // A name typed without an extension is in SeqForge's own format for the molecule.
    let path = if path.extension().is_none() {
        let molecule = state.workspace.with_buffer(vid, |_, buf, _| buf.molecule)?;
        path.with_extension(seqforge_bio::native_extension_for(molecule))
    } else {
        path
    };
    if guard_fasta_save(state, vid, &path) {
        return Ok(None);
    }
    finish_save_as(state, vid, &path)?;
    Ok(Some(ViewerResponse::Ok))
}

/// Handle `AppCommand::SaveActive`: Save, except that a document from a GenBank or FASTA file
/// is offered SeqForge's own format (Save As) rather than overwriting the old file.
pub(super) fn apply_save_active(state: &mut AppState) -> Result<Option<ViewerResponse>, DispatchError> {
    let foreign = super::peptide::focused_peptide(state).is_none()
        && super::focused_alignment(state).is_none()
        && seqforge_session::edit::resolve_target(&state.workspace, None)
            .and_then(|vid| state.workspace.with_buffer(vid, |_, buf, _| buf.source_path.clone()))
            .ok()
            .flatten()
            .is_some_and(|p| !seqforge_bio::is_native_path(&p));
    if foreign {
        return apply_open_save_as(state, None);
    }
    super::edit::apply_save(state, None, false)
}

/// Handle `AppCommand::OpenSaveAs`: open the file dialog in save mode, tagging
/// `pending_save_as` so the pick handler routes to `SaveDocument` (not Open).
pub(super) fn apply_open_save_as(
    state: &mut AppState,
    view: Option<ViewId>,
) -> Result<Option<ViewerResponse>, DispatchError> {
    if view.is_none()
        && let Some(id) = super::peptide::focused_peptide(state)
    {
        return super::peptide::apply_prompt_save(state, id);
    }
    // On an alignment's tab, Save As saves the alignment as a `.sfaln`.
    if view.is_none()
        && let Some(id) = super::focused_alignment(state)
    {
        return apply_prompt_save_alignment(state, id, "sfaln".into());
    }
    let vid = seqforge_session::edit::resolve_target(&state.workspace, view)?;
    // Offer the document's own folder and name; a FASTA source is offered as GenBank.
    // Offer the document's own folder and name, in SeqForge's own format (a GenBank or FASTA
    // source moves to it; one already in it keeps it).
    let (dir, name, protein) = state
        .workspace
        .with_buffer(vid, |_, buf, _| {
            let own = seqforge_bio::native_extension_for(buf.molecule);
            match &buf.source_path {
                Some(p) => {
                    let stem = p.file_stem().and_then(|s| s.to_str()).unwrap_or(&buf.name);
                    (p.parent().map(Path::to_path_buf), format!("{stem}.{own}"), buf.molecule.is_protein())
                }
                None => (None, format!("{}.{own}", buf.name), buf.molecule.is_protein()),
            }
        })?;
    let mut dialog = crate::file_filters::save_sequence(FileDialog::new(), protein).default_file_name(&name);
    // The folder open in the Files pane comes first, then the document's own.
    if let Some(dir) = state.browser.save_dir().or(dir.filter(|d| d.is_dir())) {
        dialog = dialog.initial_directory(dir);
    }
    dialog.save_file();
    state.pending_save_as = Some(vid);
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state
        .overlays
        .push_unique(Overlay::FileDialog(Box::new(dialog)))
    {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

pub(super) fn apply_dismiss_cli_status(
    state: &mut AppState,
) -> Result<Option<ViewerResponse>, DispatchError> {
    if let Some(tag) = state.overlays.pop_kind(Overlay::TAG_CLI_STATUS) {
        state.events.emit(AppEvent::OverlayPopped(tag));
    }
    super::restore_focus_after_overlay(state);
    Ok(None)
}

pub(super) fn apply_install_cli(
    state: &mut AppState,
) -> Result<Option<ViewerResponse>, DispatchError> {
    let msg = match cli_install::install_cli_to_path() {
        Ok(r) => format!(
            "seqforge installed to {}{}",
            r.target.display(),
            if r.was_updated { " (updated)" } else { "" }
        ),
        Err(e) => format!("Install failed: {e}"),
    };
    state.overlays.pop_kind(Overlay::TAG_CLI_STATUS);
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state.overlays.push_unique(Overlay::CliStatus(msg)) {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

#[cfg(test)]
mod phase15_tests {
    use super::*;
    use seqforge_core::{CutSite, Document, SearchHit};
    use std::sync::atomic::{AtomicU64, Ordering};

    /// Minimal `BioOps` that loads real files via `seqforge_bio` and no-ops the
    /// scan methods (unused by the save/close/revert paths under test).
    struct TestBio;
    impl BioOps for TestBio {
        fn load(&self, path: &Path) -> Result<Document, String> {
            seqforge_bio::load(path).map_err(|e| e.to_string())
        }
        fn find_matches(&self, _: &[u8], _: &[u8], _: u8, _: bool) -> Vec<SearchHit> {
            vec![]
        }
        fn find_cut_sites(&self, _: &[u8], _: &[&str], _: bool) -> Vec<CutSite> {
            vec![]
        }
        fn resolve_enzyme_names(&self, _: &[u8], _: &str, _: bool) -> Vec<String> {
            vec![]
        }
        fn primer_infos(
            &self,
            _: &[u8],
            _: &[&seqforge_core::Primer],
            _: bool,
        ) -> Vec<seqforge_core::PrimerInfo> {
            vec![]
        }
        fn methyl_states_for_sites(
            &self,
            sites: &[CutSite],
            _: &[u8],
            _: &seqforge_core::MethylContext,
        ) -> Vec<seqforge_core::MethylState> {
            vec![seqforge_core::MethylState::Cuttable; sites.len()]
        }
    }

    /// A temp FASTA at a path unique to this call.
    ///
    /// The clock is **not** a unique id: `SystemTime::now()` can return the same
    /// value for consecutive calls (measured here — 0 ns apart), and these tests
    /// run in parallel, so a timestamped name let two of them land on one path
    /// and one `fs::write` truncate the file the other was opening. Process id
    /// plus a monotonic counter is unique by construction.
    fn temp_fasta(seq: &str) -> PathBuf {
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let n = COUNTER.fetch_add(1, Ordering::Relaxed);
        let p =
            std::env::temp_dir().join(format!("seqforge_ph15_{}_{n}.fasta", std::process::id()));
        std::fs::write(&p, format!(">test\n{seq}\n")).unwrap();
        p
    }

    /// The helper's whole job is a path no parallel test can collide with.
    #[test]
    fn temp_fasta_paths_are_unique_per_call() {
        let a = temp_fasta("ACGT");
        let b = temp_fasta("ACGT");
        assert_ne!(a, b, "two calls must not share a path");
        // And both must still be readable — a collision truncates one mid-read,
        // which is exactly the flake this guards.
        assert!(std::fs::read_to_string(&a).unwrap().contains("ACGT"));
        assert!(std::fs::read_to_string(&b).unwrap().contains("ACGT"));
        let _ = std::fs::remove_file(a);
        let _ = std::fs::remove_file(b);
    }

    /// Open `path` into a fresh headless state, returning the active view id.
    fn open(path: &Path) -> (AppState, ViewId) {
        let mut state = AppState::default();
        let vid = state.workspace.open_path(path, &TestBio).unwrap();
        state.workspace.focus_view(vid);
        (state, vid)
    }

    #[test]
    fn dirty_close_pushes_confirm_instead_of_closing() {
        let path = temp_fasta("ACGTACGT");
        let (mut state, vid) = open(&path);
        state
            .workspace
            .with_buffer_mut(vid, |_, buf, _| buf.dirty = true)
            .unwrap();

        apply_close_view(&mut state, vid).unwrap();

        assert_eq!(state.overlays.dirty_close_confirm(), Some((vid, false)));
        assert!(
            state.workspace.view(vid).is_some(),
            "the view must not close while the confirm modal is up"
        );
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn external_change_guard_blocks_then_forces() {
        let path = temp_fasta("ACGTACGT");
        let (mut state, vid) = open(&path);

        // Someone edits the file on disk behind our back.
        std::fs::write(&path, ">test\nTTTTTTTT\n").unwrap();

        let blocked = save_buffer(&mut state, vid, &path, false);
        assert!(
            matches!(blocked, Err(DispatchError::SaveConflict(_))),
            "an external change must block a non-forced save, got {blocked:?}"
        );
        assert!(state.overlays.save_conflict().is_some());

        let forced = save_buffer(&mut state, vid, &path, true);
        assert!(forced.is_ok(), "--force must overwrite, got {forced:?}");
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn revert_resets_text_dirty_and_history() {
        let path = temp_fasta("ACGTACGT");
        let (mut state, vid) = open(&path);
        let bid = state.workspace.view(vid).unwrap().buffer_id;
        let original = state
            .workspace
            .with_buffer(vid, |_, buf, _| buf.text.clone())
            .unwrap();

        // Dirty the buffer + fabricate undo history.
        state
            .workspace
            .with_buffer_mut(vid, |_, buf, _| {
                buf.text = b"XXXX".to_vec();
                buf.dirty = true;
            })
            .unwrap();
        state.workspace.buffers.history_mut(bid).record(
            0,
            Vec::new(),
            b"XXXX".to_vec(),
            &Default::default(),
            seqforge_core::EditKind::Other,
        );

        apply_revert(&mut state, &TestBio, Some(vid)).unwrap();

        let (text, dirty) = state
            .workspace
            .with_buffer(vid, |_, buf, _| (buf.text.clone(), buf.dirty))
            .unwrap();
        assert_eq!(text, original, "revert restores the on-disk sequence");
        assert!(!dirty, "revert clears the dirty flag");
        assert!(
            state.workspace.buffers.history(bid).is_none(),
            "revert clears undo history"
        );
        let _ = std::fs::remove_file(&path);
    }
}

#[cfg(test)]
mod files_verb_tests {
    use super::*;

    /// The `files` verb converts a FASTA to a SeqForge file beside it and refuses a native one.
    #[test]
    fn convert_writes_a_native_file_beside_the_original() {
        let dir = std::env::temp_dir().join(format!("sf_files_convert_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let a = dir.join("a.fasta");
        std::fs::write(&a, ">a
ACGTACGT
").unwrap();
        let mut state = AppState::default();
        apply_files(&mut state, "convert", &a.display().to_string(), None).unwrap();
        assert!(dir.join("a.sfdna").exists() && a.exists());
        assert!(apply_files(&mut state, "convert", &dir.join("a.sfdna").display().to_string(), None).is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    /// The `files` verb duplicates, renames, moves and opens folders, refuses to overwrite, and
    /// keeps the recent lists and the pane's selection pointing at the file.
    #[test]
    fn duplicate_rename_move_and_open_folder() {
        let dir = std::env::temp_dir().join(format!("sf_files_verb_{}", std::process::id()));
        let sub = dir.join("sub");
        std::fs::create_dir_all(&sub).unwrap();
        let a = dir.join("a.gb");
        std::fs::write(&a, "x").unwrap();
        let mut state = AppState::default();
        let s = |p: &Path| p.display().to_string();

        apply_files(&mut state, "duplicate", &s(&a), None).unwrap();
        assert!(dir.join("a copy.gb").exists());
        assert!(apply_files(&mut state, "duplicate", &s(&a), Some("a copy.gb")).is_err(), "no overwriting");

        state.recent_files = vec![a.clone()];
        state.browser.selected = Some(a.clone());
        assert!(apply_files(&mut state, "rename", &s(&a), Some("b.fasta")).is_err(), "the extension stays");
        apply_files(&mut state, "rename", &s(&a), Some("b")).unwrap();
        let b = dir.join("b.gb");
        assert!(b.exists() && !a.exists());
        assert_eq!(state.recent_files, vec![b.clone()]);
        assert_eq!(state.browser.selected, Some(b.clone()));
        assert!(apply_files(&mut state, "rename", &s(&b), Some("sub/c.gb")).is_err(), "a name, not a path");

        apply_files(&mut state, "move", &s(&b), Some(&s(&sub))).unwrap();
        assert!(sub.join("b.gb").exists() && !b.exists());

        // Copy leaves the original, and will not overwrite.
        let orig = dir.join("a copy.gb");
        apply_files(&mut state, "copy", &s(&orig), Some(&s(&sub))).unwrap();
        assert!(orig.exists() && sub.join("a copy.gb").exists());
        assert!(apply_files(&mut state, "copy", &s(&orig), Some(&s(&sub))).is_err(), "no overwriting");

        // An open file cannot be renamed.
        let pep = dir.join("p.sfpep");
        std::fs::write(&pep, "ACDE\n").unwrap();
        if state.peptides.open(&pep).is_ok() {
            assert!(apply_files(&mut state, "rename", &s(&pep), Some("q")).is_err(), "open files stay as they are");
            assert!(pep.exists());
        }

        apply_files(&mut state, "open-folder", &s(&sub), None).unwrap();
        assert_eq!(state.browser.root.as_deref(), Some(sub.as_path()));
        assert_eq!(state.browser.recent_folders, vec![sub.clone()]);
        assert!(apply_files(&mut state, "frobnicate", &s(&sub), None).is_err());
        std::fs::remove_dir_all(dir).ok();
    }
}

#[cfg(test)]
mod explorer_path_tests {
    use super::explorer_path;
    use std::path::Path;

    #[test]
    fn explorer_gets_backslashes_and_no_verbatim_prefix() {
        assert_eq!(explorer_path(Path::new(r"C:\Lead Compounds/sub/a b.gb")), r"C:\Lead Compounds\sub\a b.gb");
        assert_eq!(explorer_path(Path::new(r"\\?\C:\x\y.gb")), r"C:\x\y.gb");
        assert_eq!(explorer_path(Path::new(r"\\?\UNC\srv\share\y.gb")), r"\\srv\share\y.gb");
    }
}
