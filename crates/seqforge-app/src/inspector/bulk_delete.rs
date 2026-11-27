//! The **Delete Features** and **Delete Primers** dialogs: mass removal.
//!
//! Two separate dialogs (one per kind, each with its own title and window) that
//! behave identically: every feature (or primer) in the file is listed with a
//! checkbox, a *Select all* toggle ticks or clears the lot, and *Delete selected*
//! asks once, then removes the ticked ones as a single undo step through the
//! `RemoveFeatures` / `RemovePrimers` verbs (the CLI's `remove-features --id 1,2,3`
//! / `remove-primers --id 1,2,3`).
//!
//! The list is rebuilt from the Inspector each frame, so it never shows a stale
//! row; ticks for rows that have gone are dropped.

use std::collections::HashSet;

use seqforge_core::{FeatureId, PrimerId, Target, ViewerRequest};

use super::InspectorState;
use crate::command::AppCommand;

/// Which collection a dialog deletes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BulkKind {
    Features,
    Primers,
}

impl BulkKind {
    /// Window title; also the dialog's identity, so the two never share state.
    fn title(self) -> &'static str {
        match self {
            Self::Features => "Delete Features",
            Self::Primers => "Delete Primers",
        }
    }

    /// Lower-case plural, for messages.
    fn noun(self) -> &'static str {
        match self {
            Self::Features => "features",
            Self::Primers => "primers",
        }
    }
}

/// One listed row: the session id (a feature's or a primer's) plus what to show.
pub(crate) struct BulkItem {
    pub id: u64,
    pub name: String,
    pub detail: String,
}

/// The dialog's state while it is open.
pub(crate) struct BulkDeleteDialog {
    kind: BulkKind,
    /// Ids ticked for removal.
    ticked: HashSet<u64>,
    /// The ticked ids awaiting the user's confirmation.
    confirm: bool,
}

impl BulkDeleteDialog {
    pub(crate) fn new(kind: BulkKind) -> Self {
        Self {
            kind,
            ticked: HashSet::new(),
            confirm: false,
        }
    }

    /// Draw the dialog over `items`; `false` once it should close. The removal is
    /// queued on `cmds` as one request.
    pub(crate) fn show(
        &mut self,
        ctx: &egui::Context,
        items: &[BulkItem],
        cmds: &mut Vec<AppCommand>,
    ) -> bool {
        let mut open = true;
        let mut done = false;
        // Forget ticks for rows that no longer exist.
        let live: HashSet<u64> = items.iter().map(|i| i.id).collect();
        self.ticked.retain(|id| live.contains(id));
        if self.ticked.is_empty() {
            self.confirm = false;
        }
        let noun = self.kind.noun();

        crate::modal::fixed(ctx, self.kind.title(), egui::vec2(480.0, 480.0))
            .open(&mut open)
            .show(ctx, |ui| {
                if items.is_empty() {
                    ui.weak(format!("This sequence has no {noun}."));
                    return;
                }
                // Select all: ticked when every row is; clicking sets them all.
                let mut all = self.ticked.len() == items.len();
                ui.horizontal(|ui| {
                    if ui
                        .checkbox(&mut all, "Select all")
                        .on_hover_text(format!("Tick or clear every one of the {} {noun}", items.len()))
                        .changed()
                    {
                        self.ticked = if all { live.clone() } else { HashSet::new() };
                    }
                    ui.weak(format!("{} of {} selected", self.ticked.len(), items.len()));
                });
                ui.separator();
                let footer = 40.0;
                egui::ScrollArea::vertical()
                    .auto_shrink([false, false])
                    .max_height((ui.available_height() - footer).max(60.0))
                    .show(ui, |ui| {
                        for item in items {
                            let mut on = self.ticked.contains(&item.id);
                            let r = ui
                                .checkbox(&mut on, &item.name)
                                .on_hover_text(&item.detail);
                            if r.changed() {
                                if on {
                                    self.ticked.insert(item.id);
                                } else {
                                    self.ticked.remove(&item.id);
                                }
                            }
                            ui.horizontal(|ui| {
                                ui.add_space(24.0);
                                ui.weak(&item.detail);
                            });
                        }
                    });
                ui.separator();
                ui.horizontal(|ui| {
                    let n = self.ticked.len();
                    let danger = ui.visuals().error_fg_color;
                    if ui
                        .add_enabled(
                            n > 0,
                            egui::Button::new(
                                egui::RichText::new(format!(
                                    "{} Delete selected ({n})\u{2026}",
                                    egui_phosphor::regular::TRASH
                                ))
                                .color(danger),
                            ),
                        )
                        .on_hover_text(format!("Remove the ticked {noun} (asks first; one undo step)"))
                        .clicked()
                    {
                        self.confirm = true;
                    }
                    if ui.button("Close").on_hover_text("Close without deleting").clicked() {
                        done = true;
                    }
                });
            });

        if self.confirm {
            let n = self.ticked.len();
            match crate::modal::confirm(
                ctx,
                &format!("Confirm {}", self.kind.title()),
                &format!("Delete {n} {noun} from this sequence? You can undo it afterwards."),
                &format!("Delete {n}"),
            ) {
                Some(true) => {
                    cmds.push(AppCommand::Viewer(self.request()));
                    done = true;
                }
                Some(false) => self.confirm = false,
                None => {}
            }
        }
        open && !done
    }

    /// The one verb that removes the ticked rows (ids in ascending order).
    fn request(&self) -> ViewerRequest {
        let mut ids: Vec<u64> = self.ticked.iter().copied().collect();
        ids.sort_unstable();
        let target = Target::active();
        match self.kind {
            BulkKind::Features => ViewerRequest::RemoveFeatures {
                ids: ids.into_iter().map(FeatureId).collect(),
                target,
            },
            BulkKind::Primers => ViewerRequest::RemovePrimers {
                ids: ids.into_iter().map(PrimerId).collect(),
                target,
            },
        }
    }
}

impl InspectorState {
    /// Every feature or primer of the active file, in sequence order, as dialog rows.
    pub(crate) fn bulk_items(&self, kind: BulkKind) -> Vec<BulkItem> {
        match kind {
            BulkKind::Features => {
                let mut rows: Vec<_> = self.features.iter().collect();
                rows.sort_by_key(|f| f.span.start);
                rows.into_iter()
                    .map(|f| BulkItem {
                        id: f.id.0,
                        name: if f.label.is_empty() {
                            f.kind.clone()
                        } else {
                            f.label.clone()
                        },
                        detail: format!(
                            "{}  {}..{}",
                            f.kind,
                            f.span.start + 1,
                            f.span.start + f.span.len
                        ),
                    })
                    .collect()
            }
            BulkKind::Primers => {
                let mut rows: Vec<_> = self.primers().iter().collect();
                rows.sort_by_key(|p| p.binding.as_ref().map_or(usize::MAX, |b| b.start));
                rows.into_iter()
                    .map(|p| BulkItem {
                        id: p.id.0,
                        name: p.name.clone(),
                        detail: match &p.binding {
                            Some(b) => {
                                format!("{} nt, binds {}..{}", p.len, b.start + 1, b.start + b.len)
                            }
                            None => format!("{} nt, floating", p.len),
                        },
                    })
                    .collect()
            }
        }
    }
}
