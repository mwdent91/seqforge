//! Peptide commands: New → Peptide, Save, Save As, a peptide from a protein selection and the
//! library dialog. The peptide editor is GUI-only, so none of these is a viewer verb.

use std::path::PathBuf;

use egui_file_dialog::FileDialog;
use seqforge_core::{DispatchError, ViewerResponse};

use super::{layout, snapshot_focus_for_overlay};
use crate::app::AppState;
use crate::event::AppEvent;
use crate::overlay::Overlay;

/// The peptide whose tab is in front: Save and Save As act on it.
pub(crate) fn focused_peptide(state: &AppState) -> Option<u64> {
    state.pane_peptide.filter(|id| state.peptides.contains(*id))
}

/// `NewPeptide`: an empty peptide in a new tab, named as asked (else numbered).
pub(super) fn apply_new(state: &mut AppState, name: Option<String>) -> Result<Option<ViewerResponse>, DispatchError> {
    let id = state.peptides.new_untitled(name);
    layout::show_peptide_tab(state, id);
    Ok(Some(ViewerResponse::Ok))
}

/// A `.sfpep` file opened as a tab (one already open is brought forward).
pub(crate) fn open_file(state: &mut AppState, path: PathBuf) -> Result<Option<ViewerResponse>, DispatchError> {
    // A file of several peptides asks what to do with them first (like a multi-sequence FASTA).
    if state.peptides.find_path(&path).is_none()
        && let Ok(records) = state.peptides.records(&path)
        && records.len() > 1
    {
        let names: Vec<String> = records.iter().enumerate().map(|(i, r)| r.name.clone().unwrap_or_else(|| format!("peptide{}", i + 1))).collect();
        let location = path.parent().filter(|p| !p.as_os_str().is_empty()).map(|p| p.display().to_string()).unwrap_or_else(|| ".".into());
        snapshot_focus_for_overlay(state);
        state.peptide_unpack = Some(crate::peptide_unpack::PeptideUnpack {
            source: path,
            count: names.len(),
            names: names.into_iter().take(crate::peptide_unpack::PREVIEW_NAMES).collect(),
            location,
            folder: String::new(),
            dialog: None,
        });
        return Ok(Some(ViewerResponse::Ok));
    }
    // A file that does not read is listed with the reason, not just flashed in a toast.
    let id = match state.peptides.open(&path) {
        Ok(id) => id,
        Err(e) => {
            let name = path.file_name().map_or_else(|| path.display().to_string(), |n| n.to_string_lossy().into_owned());
            let why = e.strip_prefix(&format!("{}: ", path.display())).unwrap_or(&e).to_string();
            state.peptide_problems = Some(crate::peptide_unpack::Problems { heading: format!("{name} was not opened."), items: vec![(name, why)] });
            return Ok(Some(ViewerResponse::Ok));
        }
    };
    state.recent_files.retain(|p| p != &path);
    state.recent_files.insert(0, path);
    state.recent_files.truncate(crate::app::MAX_RECENT);
    layout::show_peptide_tab(state, id);
    Ok(Some(ViewerResponse::Ok))
}

/// The prompt's Unpack: one `.sfpep` per peptide in a subfolder of `location`, shown in the Files pane.
pub(crate) fn unpack(state: &mut AppState, source: PathBuf, location: PathBuf, folder: String) -> Result<Option<ViewerResponse>, DispatchError> {
    let records = state.peptides.records(&source).map_err(DispatchError::InvalidInput)?;
    let fallback = source.file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_default();
    let u = seqforge_bio::unpack_peptide_records(&records, &state.peptides.lib, &location, &folder, &fallback).map_err(DispatchError::InvalidInput)?;
    state.browser.set_root(u.dir.clone());
    state.browser.selected = None;
    state.show_files = true;
    let msg = format!("Unpacked {} peptides into {}", u.written.len(), u.dir.display());
    if u.unreadable.is_empty() {
        state.toasts.success(msg);
    } else {
        // The ones that do not read are written anyway; they and why stay on screen.
        state.peptide_problems = Some(crate::peptide_unpack::Problems { heading: format!("{msg}; {} do not read yet. Open them to correct the text.", u.unreadable.len()), items: u.unreadable });
    }
    Ok(Some(ViewerResponse::Ok))
}

/// The prompt's Open all as tabs: each peptide of `source` in its own unsaved tab.
pub(crate) fn open_all(state: &mut AppState, source: PathBuf) -> Result<Option<ViewerResponse>, DispatchError> {
    let records = state.peptides.records(&source).map_err(DispatchError::InvalidInput)?;
    let (mut opened, mut bad): (usize, Vec<(String, String)>) = (0, Vec::new());
    for (i, rec) in records.iter().enumerate() {
        let name = rec.name.clone().unwrap_or_else(|| format!("peptide{}", i + 1));
        // One that does not read still gets its tab, with the error, to correct there.
        let (id, why) = state.peptides.add_unsaved(&name, &rec.text, &rec.features);
        layout::show_peptide_tab(state, id);
        opened += 1;
        if let Some(e) = why {
            bad.push((name.clone(), e.strip_prefix(&format!("{name}: ")).unwrap_or(&e).to_string()));
        }
    }
    if !bad.is_empty() {
        state.peptide_problems = Some(crate::peptide_unpack::Problems { heading: format!("{opened} peptides opened; {} do not read yet. Correct their text in the notation box.", bad.len()), items: bad });
    }
    Ok(Some(ViewerResponse::Ok))
}

/// File → Save All Peptides to One File…: a Save dialog for every open peptide.
pub(super) fn apply_prompt_save_all(state: &mut AppState) -> Result<Option<ViewerResponse>, DispatchError> {
    let mut dialog = crate::file_filters::save_peptide(FileDialog::new()).default_file_name(&format!("peptides.{}", crate::peptide_tab::EXTENSION));
    if let Some(dir) = state.browser.save_dir() {
        dialog = dialog.initial_directory(dir);
    }
    dialog.save_file();
    state.pending_peptide_pack = true;
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state.overlays.push_unique(Overlay::FileDialog(Box::new(dialog))) {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

/// `SavePeptidesTo`: every open peptide, one file.
pub(super) fn save_all_to(state: &mut AppState, path: PathBuf) -> Result<Option<ViewerResponse>, DispatchError> {
    let n = state.peptides.save_all(&path).map_err(DispatchError::InvalidInput)?;
    state.toasts.success(format!("Saved {n} peptides to {}", path.display()));
    Ok(Some(ViewerResponse::Ok))
}

/// `PeptideFromSelection`: the selected residues of the protein in front (all of it when only
/// a caret is placed) as a new peptide.
pub(super) fn apply_from_selection(state: &mut AppState) -> Result<Option<ViewerResponse>, DispatchError> {
    let Some(view) = state.workspace.active_view() else {
        return Err(DispatchError::InvalidInput("no sequence is open".into()));
    };
    let (vid, range) = (view.id, view.selection.text_range().filter(|s| !s.is_cursor()).map(|s| s.ordered()));
    let got = state.workspace.with_buffer(vid, |_, buf, _| {
        if !buf.molecule.is_protein() {
            return None;
        }
        let (a, b) = range.map_or((0, buf.text.len()), |(a, b)| (a, b.min(buf.text.len())));
        Some((buf.name.clone(), buf.text[a..b].to_vec()))
    })?;
    let Some((name, seq)) = got else {
        return Err(DispatchError::InvalidInput("a peptide is made from a protein sequence".into()));
    };
    let id = state.peptides.add(name, None, seqforge_bio::Peptide::from_protein(&seq));
    if let Some(d) = state.peptides.get_mut(id) {
        d.mark_unsaved();
    }
    layout::show_peptide_tab(state, id);
    Ok(Some(ViewerResponse::Ok))
}

/// `SavePeptide`: Ctrl+S. A peptide with a file is written; one without asks where.
pub(super) fn apply_save(state: &mut AppState, id: u64) -> Result<Option<ViewerResponse>, DispatchError> {
    match state.peptides.get(id).and_then(|d| d.path.clone()) {
        Some(path) => save_to(state, id, path),
        None => apply_prompt_save(state, id),
    }
}

/// Write peptide `id` to `path` and tell the user.
pub(super) fn save_to(state: &mut AppState, id: u64, path: PathBuf) -> Result<Option<ViewerResponse>, DispatchError> {
    state.peptides.save(id, &path).map_err(DispatchError::InvalidInput)?;
    // A saved peptide is a recent file, as a saved sequence is.
    if let Some(saved) = state.peptides.get(id).and_then(|d| d.path.clone()) {
        state.recent_files.retain(|p| p != &saved);
        state.recent_files.insert(0, saved);
        state.recent_files.truncate(crate::app::MAX_RECENT);
    }
    Ok(Some(ViewerResponse::Ok))
}

/// A Save dialog for peptide `id`: its own folder and name, with the `.sfpep` extension.
pub(crate) fn apply_prompt_save(state: &mut AppState, id: u64) -> Result<Option<ViewerResponse>, DispatchError> {
    let Some(doc) = state.peptides.get(id) else {
        return Err(DispatchError::InvalidInput("no such peptide".into()));
    };
    let mut dialog = crate::file_filters::save_peptide(FileDialog::new()).default_file_name(&format!("{}.{}", doc.name, crate::peptide_tab::EXTENSION));
    // The folder open in the Files pane comes first, then the peptide's own.
    let own = doc.path.as_deref().and_then(|p| p.parent()).filter(|d| d.is_dir()).map(|d| d.to_path_buf());
    if let Some(dir) = state.browser.save_dir().or(own) {
        dialog = dialog.initial_directory(dir);
    }
    dialog.save_file();
    state.pending_peptide_save = Some(id);
    snapshot_focus_for_overlay(state);
    if let Some(tag) = state.overlays.push_unique(Overlay::FileDialog(Box::new(dialog))) {
        state.events.emit(AppEvent::OverlayPushed(tag));
    }
    Ok(None)
}

/// Tools → Peptide library…
pub(super) fn apply_open_library(state: &mut AppState) -> Result<Option<ViewerResponse>, DispatchError> {
    state.peptide_dialog = Some(crate::peptide_library_dialog::PeptideLibraryDialog::new(&state.peptides.lib));
    Ok(None)
}

/// `PeptideEdit`: Select All, Copy, Cut, Paste and Delete on the peptide tab in front. Copy and Cut
/// put the selected residue's notation (the whole peptide when none is selected) on the clipboard
/// as plain text; Paste reads notation from it (see [`crate::peptide_tab::Peptides::paste_text`]).
pub(super) fn apply_edit(state: &mut AppState, op: super::PeptideEditOp) -> Result<Option<ViewerResponse>, DispatchError> {
    use super::PeptideEditOp::*;
    let Some(id) = focused_peptide(state) else {
        return Err(DispatchError::InvalidInput("no peptide is in front".into()));
    };
    match op {
        SelectAll => {
            state.peptides.select_all(id);
        }
        Copy | Cut => {
            let text = state.peptides.copy_text(id).ok_or_else(|| DispatchError::InvalidInput("nothing to copy".into()))?;
            crate::clipboard::set_plain_export(&mut state.clipboard, &text);
            if op == Cut {
                state.peptides.delete_selection(id);
            }
        }
        Delete => {
            state.peptides.delete_selection(id);
        }
        Paste => {
            let text = crate::clipboard::read_plain_text(&state.clipboard).ok_or_else(|| DispatchError::InvalidInput("the clipboard has no text".into()))?;
            state.peptides.paste_text(id, &text).map_err(DispatchError::InvalidInput)?;
        }
    }
    Ok(Some(ViewerResponse::Ok))
}

/// Revert to Saved on a peptide: with unsaved changes it asks first; one that is as saved reloads
/// at once. The reload drops the undo history.
pub(super) fn apply_revert_confirm(state: &mut AppState, id: u64) -> Result<Option<ViewerResponse>, DispatchError> {
    if state.peptides.get(id).is_some_and(|d| d.dirty) {
        state.pending_peptide_revert = Some(id);
        return Ok(None);
    }
    revert(state, id)
}

/// Read peptide `id` again from its file.
pub(crate) fn revert(state: &mut AppState, id: u64) -> Result<Option<ViewerResponse>, DispatchError> {
    state.pending_peptide_revert = None;
    let path = state.peptides.reload(id).map_err(DispatchError::InvalidInput)?;
    state.toasts.success(format!("Reverted to {}", path.display()));
    Ok(Some(ViewerResponse::Ok))
}
