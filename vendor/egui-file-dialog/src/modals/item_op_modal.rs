use std::path::{Path, PathBuf};

use super::{FileDialogModal, ModalAction, ModalState};
use crate::config::{FileDialogConfig, FileDialogKeyBindings};

/// What the modal does to its path.
enum Op {
    /// Rename the item; holds the text being typed.
    Rename(String),
    /// Delete the item after the user confirms.
    Delete,
}

/// The modal behind the "Rename…" and "Delete…" entries of the right-click menu on a file or folder.
///
/// It performs the file system change itself (with `std::fs`) so a failure can be shown in
/// the modal and the user can try again; on success it closes with [`ModalAction::Changed`]
/// so the dialog refreshes its listing and fixes up any pinned folder that moved.
pub struct ItemOpModal {
    /// Current state of the modal.
    state: ModalState,
    /// The file or folder being renamed or deleted.
    path: PathBuf,
    /// Whether `path` is a folder (a delete then also removes everything inside it).
    is_dir: bool,
    /// The pending operation.
    op: Op,
    /// The last failure, shown in red under the prompt.
    error: Option<String>,
    /// True until the first frame has put the keyboard focus in the rename box.
    focus: bool,
}

impl ItemOpModal {
    /// Opens a rename prompt for `path`, pre-filled with its current name.
    pub fn rename(path: PathBuf, is_dir: bool) -> Self {
        let name = path
            .file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_default();
        Self {
            state: ModalState::Pending,
            path,
            is_dir,
            op: Op::Rename(name),
            error: None,
            focus: true,
        }
    }

    /// Opens a delete confirmation for `path`.
    pub const fn delete(path: PathBuf, is_dir: bool) -> Self {
        Self {
            state: ModalState::Pending,
            path,
            is_dir,
            op: Op::Delete,
            error: None,
            focus: false,
        }
    }

    /// Why `name` cannot be used as a new name, or `None` when it is fine.
    fn name_problem(&self, name: &str) -> Option<String> {
        let name = name.trim();
        if name.is_empty() {
            return Some("The name cannot be empty.".into());
        }
        if name.contains(['/', '\\']) || name == "." || name == ".." {
            return Some("The name cannot contain path separators.".into());
        }
        let target = self.path.with_file_name(name);
        if target != self.path && target.exists() {
            return Some("Something with that name already exists here.".into());
        }
        None
    }

    /// Carries out the operation. Stays open (with the error shown) on failure.
    fn submit(&mut self) {
        match &self.op {
            Op::Rename(name) => {
                let name = name.trim().to_string();
                if let Some(problem) = self.name_problem(&name) {
                    self.error = Some(problem);
                    return;
                }
                let target = self.path.with_file_name(&name);
                if target == self.path {
                    self.cancel();
                    return;
                }
                match std::fs::rename(&self.path, &target) {
                    Ok(()) => self.finish(Some(target)),
                    Err(e) => self.error = Some(format!("Could not rename: {e}")),
                }
            }
            Op::Delete => {
                let result = if self.is_dir {
                    std::fs::remove_dir_all(&self.path)
                } else {
                    std::fs::remove_file(&self.path)
                };
                match result {
                    Ok(()) => self.finish(None),
                    Err(e) => self.error = Some(format!("Could not delete: {e}")),
                }
            }
        }
    }

    /// Closes the modal and reports the change to the dialog.
    fn finish(&mut self, to: Option<PathBuf>) {
        self.state = ModalState::Close(ModalAction::Changed {
            from: self.path.clone(),
            to,
        });
    }

    /// Closes the modal without touching the disk.
    fn cancel(&mut self) {
        self.state = ModalState::Close(ModalAction::None);
    }

    /// The path's file name for display.
    fn display_name(path: &Path) -> String {
        path.file_name()
            .map(|n| n.to_string_lossy().into_owned())
            .unwrap_or_else(|| path.to_string_lossy().into_owned())
    }
}

impl FileDialogModal for ItemOpModal {
    fn update(&mut self, config: &FileDialogConfig, ui: &mut egui::Ui) -> ModalState {
        const BUTTON_SIZE: egui::Vec2 = egui::Vec2::new(90.0, 20.0);
        let mut submit = false;
        let mut cancel = false;

        ui.vertical_centered(|ui| {
            ui.add_space(12.0);
            match &mut self.op {
                Op::Rename(name) => {
                    ui.label(format!(
                        "Rename {} '{}' to:",
                        if self.is_dir { "folder" } else { "file" },
                        Self::display_name(&self.path)
                    ));
                    let re = ui.add(egui::TextEdit::singleline(name).desired_width(260.0));
                    if self.focus {
                        re.request_focus();
                        self.focus = false;
                    }
                }
                Op::Delete => {
                    ui.label(
                        egui::RichText::new(&config.warn_icon)
                            .color(ui.visuals().warn_fg_color)
                            .heading(),
                    );
                    ui.label(format!(
                        "Delete {} '{}'?",
                        if self.is_dir { "folder" } else { "file" },
                        Self::display_name(&self.path)
                    ));
                    ui.label(if self.is_dir {
                        "The folder and everything inside it will be removed permanently."
                    } else {
                        "The file will be removed permanently."
                    });
                }
            }
            if let Some(e) = &self.error {
                ui.colored_label(ui.visuals().error_fg_color, e);
            }
            ui.add_space(12.0);

            ui.horizontal(|ui| {
                let width = BUTTON_SIZE.x.mul_add(2.0, ui.style().spacing.item_spacing.x);
                ui.add_space(((ui.available_width() - width) / 2.0).max(0.0));
                if ui
                    .add_sized(BUTTON_SIZE, egui::Button::new(&config.labels.cancel))
                    .on_hover_text("Close this prompt without changing anything")
                    .clicked()
                {
                    cancel = true;
                }
                let (label, tip) = match self.op {
                    Op::Rename(_) => ("Rename", "Give the item its new name"),
                    Op::Delete => ("Delete", "Permanently delete the item"),
                };
                if ui
                    .add_sized(BUTTON_SIZE, egui::Button::new(label))
                    .on_hover_text(tip)
                    .clicked()
                {
                    submit = true;
                }
            });
        });

        if cancel {
            self.cancel();
        } else if submit {
            self.submit();
        }
        self.state.clone()
    }

    fn update_keybindings(&mut self, config: &FileDialogConfig, ctx: &egui::Context) {
        // Enter confirms a rename, but never a delete: that needs a deliberate click.
        if matches!(self.op, Op::Rename(_))
            && FileDialogKeyBindings::any_pressed(ctx, &config.keybindings.submit, true)
        {
            self.submit();
        }
        if FileDialogKeyBindings::any_pressed(ctx, &config.keybindings.cancel, true) {
            self.cancel();
        }
    }
}
