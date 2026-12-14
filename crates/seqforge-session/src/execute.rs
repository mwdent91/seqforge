//! The single document-verb interpreter.
//!
//! Loaders (CLI file path, GUI live workspace) only load. This module only
//! computes — routing each request to **edit**, **query**, or **produce**.
//! The shell that called it prints or docks. See ROADMAP decision 27 and
//! `docs/architecture.md`.

use std::path::Path;

use seqforge_core::{
    AlignId, BioOps, DispatchError, TargetKind, Topology, ViewId, ViewerRequest, ViewerResponse,
};

use crate::bio::Bio;
use crate::edit::{self, resolve_target};
use crate::enzyme_lists::EnzymeLists;
use crate::feature_kinds;
use crate::host::Host;
use crate::produce::{self, AssembleOpts, ComboSelection};
use crate::query;
use crate::site_clean;
use crate::workspace::Workspace;
use crate::{common_features, common_primers};

/// Cap on product tabs opened into a live workspace. Every product is still
/// written when `--out` is set; only the dock/tab count is capped.
pub const MAX_MATERIALIZED: usize = 24;

/// Outcome of [`execute`]: the typed response plus any views the verb created
/// that a GUI shell should dock.
#[derive(Debug)]
pub struct Executed {
    pub response: ViewerResponse,
    pub opened: Vec<ViewId>,
    /// Alignment documents the verb opened, for the shell to show as tabs.
    pub opened_alignments: Vec<AlignId>,
}

fn done(response: ViewerResponse) -> Result<Executed, DispatchError> {
    Ok(Executed {
        response,
        opened: Vec::new(),
        opened_alignments: Vec::new(),
    })
}

fn done_opened(response: ViewerResponse, opened: Vec<ViewId>) -> Result<Executed, DispatchError> {
    Ok(Executed {
        response,
        opened,
        opened_alignments: Vec::new(),
    })
}

fn from_edit(r: Result<Option<ViewerResponse>, DispatchError>) -> Result<Executed, DispatchError> {
    done(r?.unwrap_or(ViewerResponse::Ok))
}

/// The verbs that only make sense on nucleotides (restriction sites, primers, strands,
/// translation of a DNA reading frame, topology), by the name a person knows them by.
pub fn nucleotide_only(req: &ViewerRequest) -> Option<&'static str> {
    Some(match req {
        ViewerRequest::Digest { .. } => "digest",
        ViewerRequest::Pcr { .. } => "pcr",
        ViewerRequest::Enzymes { .. } => "enzymes",
        ViewerRequest::FindPrimerSites { .. } => "find-primer-sites",
        ViewerRequest::AddPrimer { .. } => "add-primer",
        ViewerRequest::UpdatePrimer { .. } => "update-primer",
        ViewerRequest::RescanPrimer { .. } => "rescan-primer",
        ViewerRequest::AddPrimerSite { .. } => "add-primer-site",
        ViewerRequest::RemovePrimer { .. } => "remove-primer",
        ViewerRequest::RemovePrimers { .. } => "remove-primers",
        ViewerRequest::DetectPrimers { .. } => "detect-primers",
        ViewerRequest::ClearSites { .. } => "clear-sites",
        ViewerRequest::DesignPrimers { .. } => "design-primers",
        ViewerRequest::ReverseComplement { .. } => "reverse-complement",
        ViewerRequest::Translate { .. } => "translate",
        ViewerRequest::TranslateToDocument { .. } => "translate-to-document",
        ViewerRequest::Orfs { .. } => "orfs",
        ViewerRequest::SetOrigin { .. } => "set-origin",
        ViewerRequest::Linearize { .. } => "linearize",
        ViewerRequest::Circularize { .. } => "circularize",
        ViewerRequest::SelectCut { .. } => "select-cut",
        _ => return None,
    })
}

/// Resolve the document a request names inside an already-loaded workspace.
///
/// A `Target::Path` means the loader already opened that file (CLI one-shot);
/// the active view is that document.
fn resolve_view(ws: &Workspace, target: &seqforge_core::Target) -> Result<ViewId, DispatchError> {
    match target.kind()? {
        TargetKind::Active | TargetKind::Path(_) => resolve_target(ws, None),
        TargetKind::View(v) => resolve_target(ws, Some(v)),
    }
}

/// Run a document verb against an already-loaded workspace.
///
/// `bio` is the production [`Bio`] in both shells; the parameter exists so
/// tests can inject a stub where needed. Clipboard and notifications go
/// through `host`.
pub fn execute(
    ws: &mut Workspace,
    host: &mut dyn Host,
    bio: &dyn BioOps,
    req: ViewerRequest,
) -> Result<Executed, DispatchError> {
    // A blank `new` document is a clean slate; every other document a verb opens (a fetched
    // sequence, a PCR product, an assembly, a translation...) has never been saved, so it
    // starts unsaved: Ctrl+S asks where to put it, and closing it asks first.
    let blank = matches!(req, ViewerRequest::New { .. });
    let done = execute_verb(ws, host, bio, req)?;
    if !blank {
        for vid in &done.opened {
            mark_unsaved(ws, *vid);
        }
    }
    Ok(done)
}

/// Flag a document that has no file as unsaved.
pub(crate) fn mark_unsaved(ws: &Workspace, vid: ViewId) {
    if let Some(buf) = ws.views.get(&vid).and_then(|v| ws.buffers.get(v.buffer_id)) {
        if let Ok(mut b) = buf.write() {
            if b.source_path.is_none() {
                b.dirty = true;
            }
        }
    }
}

fn execute_verb(
    ws: &mut Workspace,
    host: &mut dyn Host,
    bio: &dyn BioOps,
    req: ViewerRequest,
) -> Result<Executed, DispatchError> {
    // A saved list's name is valid wherever an enzyme query is: expand it to the
    // list's enzymes before the grammar sees it (`enzymes "Cloning set"`).
    let req = match req {
        ViewerRequest::Enzymes {
            query,
            op,
            target,
            dam,
            dcm,
            cpg,
        } => {
            let query = ws
                .enzyme_lists_path()
                .and_then(|p| EnzymeLists::load(p).ok())
                .map_or(query.clone(), |l| l.expand_query(&query));
            ViewerRequest::Enzymes {
                query,
                op,
                target,
                dam,
                dcm,
                cpg,
            }
        }
        other => other,
    };
    // Verbs that read nucleotides refuse a protein, and say so.
    if let Some(verb) = nucleotide_only(&req) {
        if let Some(t) = req.target() {
            if let Ok(vid) = resolve_view(ws, t) {
                if edit::molecule_of(ws, vid).is_ok_and(seqforge_core::Molecule::is_protein) {
                    return Err(DispatchError::InvalidInput(format!(
                        "{verb} works on DNA; this document is a protein"
                    )));
                }
            }
        }
    }
    match req {
        // ── Shell/lifecycle verbs the GUI still presents specially ─────────
        // Open / Close / Buffers / Focus / Save / SaveAs need dock order,
        // recent-files, or conflict dialogs. They are not interpreted here.
        ViewerRequest::Open { .. }
        | ViewerRequest::Close
        | ViewerRequest::CloseAll { .. }
        | ViewerRequest::Buffers
        | ViewerRequest::Panels { .. } | ViewerRequest::Reveal { .. } | ViewerRequest::Files { .. }
        | ViewerRequest::Focus { .. }
        | ViewerRequest::Save { .. }
        | ViewerRequest::SaveAs { .. } => Err(DispatchError::Unimplemented(
            "a shell lifecycle verb (open/close/buffers/focus/save) — the GUI presents it",
        )),
        ViewerRequest::Display { .. } => Err(DispatchError::Unimplemented(
            "display: per-view display state belongs to the running app",
        )),
        ViewerRequest::ConfigReload => Err(DispatchError::Unimplemented(
            "config-reload — it refreshes a running SeqForge, so only the app can answer it",
        )),

        // ── Produce: mint buffers or panes ─────────────────────────────────
        ViewerRequest::New {
            circular,
            name,
            protein,
        } => {
            if protein && circular {
                return Err(DispatchError::InvalidInput(
                    "a protein cannot be circular".into(),
                ));
            }
            let topology = if circular {
                Topology::Circular
            } else {
                Topology::Linear
            };
            // Unnamed documents are numbered so several stay distinguishable.
            let name = name.unwrap_or_else(|| ws.buffers.unique_name("untitled"));
            let molecule = if protein {
                seqforge_core::Molecule::Protein
            } else {
                seqforge_core::Molecule::Dna
            };
            let vid = ws.new_buffer_as(name, Vec::new(), topology, molecule);
            done_opened(ViewerResponse::Ok, vec![vid])
        }
        ViewerRequest::BenchlingOpen { id } => {
            let settings = config_store(ws)?.load_settings()?.benchling;
            let fetched = crate::benchling::fetch(&settings, &id)?;
            let vid = crate::benchling::open(ws, fetched);
            done_opened(ViewerResponse::Ok, vec![vid])
        }
        ViewerRequest::UniprotOpen { id } => {
            let fetched = crate::uniprot::fetch(&id)?;
            let vid = crate::benchling::open(ws, fetched);
            done_opened(ViewerResponse::Ok, vec![vid])
        }
        ViewerRequest::NcbiOpen { id, db } => {
            let db = match db.as_deref() {
                None => crate::ncbi::Db::Auto,
                Some(d) => crate::ncbi::Db::parse(d).ok_or_else(|| {
                    DispatchError::InvalidInput(format!("unknown database {d:?}: use auto, nucleotide or protein"))
                })?,
            };
            let fetched = crate::ncbi::fetch(&id, db)?;
            let vid = crate::benchling::open(ws, fetched);
            done_opened(ViewerResponse::Ok, vec![vid])
        }
        ViewerRequest::RecordSearch { source, query, organism, db, limit } => {
            // Only Benchling needs the user's settings (tenant and key).
            let settings = if source.trim().eq_ignore_ascii_case("benchling") {
                config_store(ws)?.load_settings()?.benchling
            } else {
                Default::default()
            };
            let found = crate::record_search::search(&source, &query, organism.as_deref(), db.as_deref(), limit, &settings)?;
            done(ViewerResponse::RecordMatches { source: source.to_ascii_lowercase(), query, hits: found })
        }
        ViewerRequest::Blast {
            program,
            database,
            organism,
            evalue,
            max_hits,
            start,
            end,
            public_ok,
            out,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            let args = crate::blast::Args { program, database, organism, evalue, max_hits, start, end, public_ok };
            done(crate::blast::blast(ws, vid, &args, out.as_deref())?)
        }
        ViewerRequest::Digest {
            enzymes,
            circular,
            target,
            ..
        } => {
            let vid = resolve_view(ws, &target)?;
            produce::digest(ws, host, vid, &enzymes, circular)
        }
        ViewerRequest::Pcr {
            fwd,
            rev,
            name,
            target,
        } => produce::pcr(ws, host, target.view, fwd, rev, name),
        ViewerRequest::AssemblyDesign {
            method,
            parts,
            enzymes,
            overhangs,
            min_overlap,
            topology,
            primer_tm,
            name,
            build,
        } => crate::assembly_design::design(
            ws,
            crate::assembly_design::Spec {
                method,
                parts,
                enzymes,
                overhangs,
                min_overlap,
                topology,
                primer_tm,
                name,
                build,
            },
        ),
        ViewerRequest::TraceAlign {
            reads,
            references,
            pairs,
            min_quality,
            no_trim,
            mode,
            match_score,
            mismatch,
            gap_open,
            gap_extend,
            out,
            open,
            topology,
        } => crate::trace_align::run(
            ws,
            crate::trace_align::Params {
                reads,
                references,
                pairs,
                min_quality,
                no_trim,
                mode,
                match_score,
                mismatch,
                gap_open,
                gap_extend,
                out,
                open,
                topology,
            },
        ),
        ViewerRequest::Align {
            inputs,
            out,
            format,
            penalize_end_gaps,
            kind,
            mode,
            reference,
            match_score,
            mismatch,
            gap_open,
            gap_extend,
            refine,
            matrix,
            consensus_threshold,
            consensus_n,
            consensus_out,
            open,
            name,
            topology,
        } => {
            let run = crate::align::run(
                ws,
                crate::align::AlignOpts {
                    inputs,
                    out,
                    format,
                    penalize_end_gaps,
                    kind,
                    mode,
                    reference,
                    match_score,
                    mismatch,
                    gap_open,
                    gap_extend,
                    refine,
                    matrix,
                    consensus_threshold,
                    consensus_n,
                    consensus_out,
                    open,
                    name,
                    topology,
                },
            )?;
            Ok(Executed {
                response: run.response,
                opened: Vec::new(),
                opened_alignments: run.opened.into_iter().collect(),
            })
        }
        ViewerRequest::AlignShow { id } => done(crate::align::show(ws, id)?),
        ViewerRequest::AlignView { id, set, reset } => {
            done(crate::align::view(ws, id, &set, reset)?)
        }
        ViewerRequest::AlignSelect {
            id,
            rows,
            start,
            end,
            all,
            clear,
        } => done(crate::align::select(
            ws,
            id,
            rows.as_deref(),
            start,
            end,
            all,
            clear,
        )?),
        ViewerRequest::AlignCopy { id, ungapped, out } => {
            done(crate::align::copy(ws, id, ungapped, out.as_deref())?)
        }
        ViewerRequest::AlignSave { id, out, format } => {
            done(crate::align::save(ws, id, &out, &format)?)
        }
        ViewerRequest::AlignClose { id } => {
            let id = ws.resolve_alignment(id)?;
            ws.close_alignment(id);
            done(ViewerResponse::Ok)
        }
        ViewerRequest::AlignConsensus { id, name, out } => {
            let id = ws.resolve_alignment(id)?;
            let doc = ws.alignment(id).expect("resolved").doc.clone();
            if let Some(path) = out {
                crate::align::write_consensus(&doc, &path)?;
                return done(crate::align::response_of(
                    &doc,
                    Some(id),
                    Some(path.display().to_string()),
                ));
            }
            let seq = crate::align::consensus_sequence(&doc);
            if seq.is_empty() {
                return Err(DispatchError::InvalidInput(
                    "the alignment has no consensus to make a document from".into(),
                ));
            }
            let vid = ws.new_buffer_as(
                name.unwrap_or_else(|| "consensus".to_string()),
                seq,
                Topology::Linear,
                doc.params.molecule(),
            );
            done_opened(ViewerResponse::Ok, vec![vid])
        }
        ViewerRequest::Assemble {
            inputs,
            method,
            topology,
            enzymes,
            expand,
            emit_recipe,
            dry_run,
            fidelity_dataset,
            fidelity_matrix,
            out,
            format,
            name_template,
            combos,
            origin,
        } => {
            let mut recipe = produce::recipe_from_flags(
                &inputs,
                &method,
                &topology,
                enzymes.as_deref(),
                &expand,
            )?;
            if let Some(t) = name_template {
                recipe.name_template = Some(t);
            }
            produce::assemble(
                ws,
                host,
                AssembleOpts {
                    recipe,
                    dry_run,
                    fidelity_dataset,
                    fidelity_matrix,
                    emit_recipe,
                    out,
                    format,
                    combos: ComboSelection::Spec(combos),
                    origin,
                },
            )
        }

        // ── Edit: mutate this buffer ───────────────────────────────────────
        ViewerRequest::Insert { pos, bases, target } => {
            from_edit(edit::apply_insert(ws, target.view, pos, bases))
        }
        ViewerRequest::Delete { start, end, target } => {
            from_edit(edit::apply_delete(ws, target.view, start, end))
        }
        ViewerRequest::Replace {
            start,
            end,
            bases,
            target,
        } => from_edit(edit::apply_replace(ws, target.view, start, end, bases)),
        ViewerRequest::ReverseComplement { start, end, target } => {
            from_edit(edit::apply_reverse_complement(ws, target.view, start, end))
        }
        ViewerRequest::Cut { start, end, target } => {
            from_edit(edit::apply_cut(ws, host, target.view, start, end))
        }
        ViewerRequest::Copy {
            start,
            end,
            reverse,
            target,
        } => from_edit(edit::apply_copy(ws, host, target.view, start, end, reverse)),
        ViewerRequest::Paste { pos, end, target } => {
            from_edit(edit::apply_paste(ws, host, target.view, pos, end))
        }
        ViewerRequest::Undo { target } => from_edit(edit::apply_undo(ws, target.view)),
        ViewerRequest::Redo { target } => from_edit(edit::apply_redo(ws, target.view)),
        ViewerRequest::SetOrigin {
            index,
            feature,
            target,
        } => from_edit(edit::apply_set_origin(ws, target.view, index, feature)),
        ViewerRequest::Look { key, value, reset, target } => {
            done(apply_look(ws, target.view, key, value, reset)?)
        }
        ViewerRequest::Linearize { at, target } => {
            from_edit(edit::apply_linearize(ws, target.view, at))
        }
        ViewerRequest::Circularize { origin, target } => {
            from_edit(edit::apply_circularize(ws, target.view, origin))
        }
        ViewerRequest::AddFeature {
            start,
            end,
            kind,
            label,
            strand,
            color,
            note,
            target,
        } => from_edit(edit::apply_add_feature_full(
            ws,
            target.view,
            start,
            end,
            kind,
            label,
            strand,
            color,
            note,
        )),
        ViewerRequest::RemoveFeature { id, target } => {
            from_edit(edit::apply_remove_feature(ws, target.view, id))
        }
        ViewerRequest::RenameFeature { id, label, target } => {
            from_edit(edit::apply_rename_feature(ws, target.view, id, label))
        }
        ViewerRequest::UpdateFeature {
            id,
            kind,
            label,
            strand,
            start,
            end,
            color,
            note,
            target,
        } => from_edit(edit::apply_update_feature_full(
            ws,
            target.view,
            id,
            kind,
            label,
            strand,
            start,
            end,
            color,
            note,
        )),
        ViewerRequest::AddPrimer {
            name,
            sequence,
            start,
            end,
            strand,
            target,
        } => from_edit(edit::apply_add_primer(
            ws,
            target.view,
            name,
            sequence,
            start,
            end,
            strand,
        )),
        ViewerRequest::UpdatePrimer {
            id,
            name,
            sequence,
            strand,
            start,
            end,
            detach,
            target,
        } => from_edit(edit::apply_update_primer(
            ws,
            target.view,
            id,
            name,
            sequence,
            strand,
            start,
            end,
            detach,
        )),
        ViewerRequest::RescanPrimer { id, target } => {
            from_edit(edit::apply_rescan_primer(ws, target.view, id))
        }
        ViewerRequest::AddPrimerSite {
            id,
            enzyme,
            overhang,
            flank,
            target,
        } => from_edit(edit::apply_add_primer_site(
            ws,
            target.view,
            id,
            enzyme,
            overhang,
            flank,
        )),
        ViewerRequest::RemovePrimer { id, target } => {
            from_edit(edit::apply_remove_primer(ws, target.view, id))
        }
        ViewerRequest::RemoveFeatures { ids, target } => {
            from_edit(edit::apply_remove_features(ws, target.view, ids))
        }
        ViewerRequest::RemovePrimers { ids, target } => {
            from_edit(edit::apply_remove_primers(ws, target.view, ids))
        }

        // ── Config: enzyme lists + default (`enzymes.toml`) ────────────────
        ViewerRequest::EnzymeLists => {
            let (_, lists) = load_lists(ws)?;
            done(lists_response(&lists))
        }
        ViewerRequest::EnzymeListSave {
            name,
            enzymes,
            from_view,
            target,
        } => {
            let names = if from_view {
                let vid = resolve_view(ws, &target)?;
                // Materialize a pending preset default and refresh before reading.
                let shown = ws.with_buffer(vid, |view, buf, _| {
                    seqforge_core::rescan_if_stale(view, buf, bio);
                    view.active_enzymes.clone()
                })?;
                if shown.is_empty() {
                    return Err(DispatchError::InvalidInput(
                        "no enzymes are shown in that view; show some first or pass names".into(),
                    ));
                }
                shown
            } else {
                enzymes
            };
            let (path, mut lists) = load_lists(ws)?;
            lists.save_list(bio, &name, &names)?;
            save_lists(&path, &lists)?;
            done(lists_response(&lists))
        }
        ViewerRequest::EnzymeListDelete { name } => {
            let (path, mut lists) = load_lists(ws)?;
            lists.delete_list(&name)?;
            save_lists(&path, &lists)?;
            done(lists_response(&lists))
        }
        ViewerRequest::EnzymeDefault { name, clear } => {
            let (path, mut lists) = load_lists(ws)?;
            lists.set_default(if clear { None } else { name.as_deref() })?;
            save_lists(&path, &lists)?;
            done(lists_response(&lists))
        }

        // ── File utility: split a multi-sequence FASTA ─────────────────────
        ViewerRequest::UnpackFasta { input, out, folder } => {
            // The subfolder goes inside `out`, by default the FASTA's own folder.
            let location = out.unwrap_or_else(|| {
                input
                    .parent()
                    .filter(|p| !p.as_os_str().is_empty())
                    .map(Path::to_path_buf)
                    .unwrap_or_else(|| std::path::PathBuf::from("."))
            });
            let u = if seqforge_bio::is_native_path(&input) {
                seqforge_bio::unpack_native(&input, &location, folder.as_deref())
            } else {
                seqforge_bio::unpack_fasta(&input, &location, folder.as_deref())
            }
            .map_err(|e| DispatchError::BioError(e.to_string()))?;
            let files: Vec<String> = u
                .files
                .iter()
                .filter_map(|f| f.file_name().map(|n| n.to_string_lossy().into_owned()))
                .collect();
            done(ViewerResponse::Unpacked {
                source: input.display().to_string(),
                dir: u.dir.display().to_string(),
                count: files.len(),
                files,
                skipped: u.skipped,
            })
        }

        // ── File utility: export several files as one, or each in a folder ──
        ViewerRequest::ExportFiles { paths, to, format, combine, overwrite } => {
            // Peptide notation needs the residue and group tables (the user's, when they are there).
            let dir = ws.data_dir().unwrap_or_default();
            let table = |n: &str| std::fs::read_to_string(dir.join(n)).ok();
            let lib = match (table("peptide_residues.csv"), table("peptide_groups.csv")) {
                (Some(r), Some(g)) => seqforge_bio::PeptideLibrary::from_csv(&r, &g).0,
                _ => seqforge_bio::PeptideLibrary::builtin(),
            };
            let r = seqforge_bio::export_files(&paths, &to, format.as_deref(), combine, overwrite, &lib)
                .map_err(|e| DispatchError::BioError(e.to_string()))?;
            done(ViewerResponse::Exported {
                written: r.written.iter().map(|p| p.display().to_string()).collect(),
                records: r.records,
                skipped: r.skipped.iter().map(|(n, w)| format!("{n}: {w}")).collect(),
            })
        }

        // ── Common features: the library, and matching it to a document ────
        ViewerRequest::CommonFeatures { query, kind, full } => done(common_features::list(
            ws,
            query.as_deref(),
            kind.as_deref(),
            full,
        )?),
        ViewerRequest::CommonFeatureAdd {
            name,
            sequence,
            kind,
            note,
            coding,
        } => done(common_features::add_entry(
            ws, &name, &sequence, &kind, &note, coding,
        )?),
        ViewerRequest::CommonFeatureEdit {
            name,
            new_name,
            sequence,
            kind,
            note,
            coding,
        } => done(common_features::edit_entry(
            ws,
            &name,
            new_name.as_deref(),
            sequence.as_deref(),
            kind.as_deref(),
            note.as_deref(),
            coding,
        )?),
        ViewerRequest::CommonFeatureRemove { name } => {
            done(common_features::remove_entry(ws, &name)?)
        }
        ViewerRequest::CommonPrimers { query, full } => {
            done(common_primers::list(ws, query.as_deref(), full)?)
        }
        ViewerRequest::CommonPrimerAdd {
            name,
            sequence,
            note,
        } => done(common_primers::add_entry(ws, &name, &sequence, &note)?),
        ViewerRequest::CommonPrimerEdit {
            name,
            new_name,
            sequence,
            note,
        } => done(common_primers::edit_entry(
            ws,
            &name,
            new_name.as_deref(),
            sequence.as_deref(),
            note.as_deref(),
        )?),
        ViewerRequest::CommonPrimerRemove { name } => {
            done(common_primers::remove_entry(ws, &name)?)
        }
        ViewerRequest::DetectPrimers {
            max_mismatches,
            min_footprint,
            only,
            add,
            target,
            ..
        } => {
            let vid = resolve_view(ws, &target)?;
            done(common_primers::detect(
                ws,
                vid,
                common_primers::DetectParams {
                    max_mismatches,
                    min_footprint,
                    add,
                    only,
                },
            )?)
        }
        ViewerRequest::DetectFeatures {
            min_identity,
            min_protein_identity,
            kind,
            all,
            add,
            only,
            include_annotated,
            target,
            ..
        } => {
            let vid = resolve_view(ws, &target)?;
            done(common_features::detect(
                ws,
                vid,
                common_features::DetectParams {
                    min_identity,
                    min_protein_identity,
                    kinds: kind,
                    all,
                    add,
                    only,
                    include_annotated,
                },
            )?)
        }

        // ── Design primers ─────────────────────────────────────────────────
        ViewerRequest::DesignPrimers {
            start,
            end,
            mutations,
            len_min,
            len_opt,
            len_max,
            tm_min,
            tm_opt,
            tm_max,
            gc_min,
            gc_max,
            no_gc_clamp,
            max_run,
            max_hairpin_dg,
            max_end_pair,
            max_tm_diff,
            slack,
            min_flank,
            alternatives,
            fwd_tail,
            rev_tail,
            fwd_enzyme,
            rev_enzyme,
            fwd_overhang,
            rev_overhang,
            name,
            add,
            set,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            done(crate::primer_design::design(
                ws,
                vid,
                crate::primer_design::Params {
                    start,
                    end,
                    mutations,
                    len_min,
                    len_opt,
                    len_max,
                    tm_min,
                    tm_opt,
                    tm_max,
                    gc_min,
                    gc_max,
                    no_gc_clamp,
                    max_run,
                    max_hairpin_dg,
                    max_end_pair,
                    max_tm_diff,
                    slack,
                    min_flank,
                    alternatives,
                    fwd_tail,
                    rev_tail,
                    fwd_enzyme,
                    rev_enzyme,
                    fwd_overhang,
                    rev_overhang,
                    name,
                    add,
                    set,
                },
            )?)
        }

        // ── Remove restriction sites ───────────────────────────────────────
        ViewerRequest::ClearSites {
            list,
            enzymes,
            preserve_aa,
            dry_run,
            out,
            target,
            ..
        } => {
            let vid = resolve_view(ws, &target)?;
            done(site_clean::clear_sites(
                ws,
                vid,
                site_clean::ClearParams {
                    list,
                    enzymes,
                    preserve_aa,
                    dry_run,
                    out,
                },
            )?)
        }

        ViewerRequest::ClearSitesBatch {
            list,
            enzymes,
            preserve_aa,
            dry_run,
            all_open,
            dir,
            recursive,
            out_dir,
        } => done(site_clean::clear_sites_batch(
            ws,
            site_clean::BatchParams {
                list,
                enzymes,
                preserve_aa,
                dry_run,
                all_open,
                dir,
                recursive,
                out_dir,
            },
        )?),

        // ── Feature kinds: the kind registry ───────────────────────────────
        ViewerRequest::CodonTables { fetch } => {
            if let Some(taxon) = fetch {
                crate::codon::fetch(ws, taxon)?;
            }
            done(crate::codon::info(ws))
        }
        ViewerRequest::ReverseTranslate {
            table,
            pick,
            start,
            end,
            add_stop,
            name,
            out,
            gc_target,
            avoid_sites,
            avoid_list,
            avoid_repeats,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            crate::codon::reverse_translate(
                ws,
                vid,
                &table,
                &pick,
                start,
                end,
                add_stop,
                name,
                out,
                &crate::codon::Optimize {
                    gc_target,
                    avoid_sites,
                    avoid_list,
                    avoid_repeats,
                },
            )
        }
        ViewerRequest::ReverseTranslateBatch {
            table,
            pick,
            add_stop,
            gc_target,
            avoid_sites,
            avoid_list,
            avoid_repeats,
            all_open,
            dir,
            recursive,
            out_dir,
            format,
        } => crate::codon::reverse_translate_batch(
            ws,
            crate::codon::BatchParams {
                table,
                pick,
                add_stop,
                optimize: crate::codon::Optimize {
                    gc_target,
                    avoid_sites,
                    avoid_list,
                    avoid_repeats,
                },
                all_open,
                dir,
                recursive,
                out_dir,
                format,
            },
        ),
        ViewerRequest::TranslateToDocument {
            start,
            end,
            strand,
            frame,
            to_stop,
            name,
            out,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            crate::codon::translate_to_document(
                ws, vid, start, end, &strand, frame, to_stop, name, out,
            )
        }
        ViewerRequest::Number {
            scheme,
            start,
            end,
            out,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            done(crate::numbering::number(ws, vid, scheme, start, end, out.as_deref())?)
        }
        ViewerRequest::Liabilities {
            scheme,
            start,
            end,
            min_severity,
            classes,
            disable,
            rules,
            cdr_charge,
            cdr_hydrophobic,
            out,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            let args = crate::liabilities::Args {
                scheme,
                start,
                end,
                min_severity,
                classes,
                disable,
                rules,
                cdr_charge,
                cdr_hydrophobic,
                rules_csv: None,
            };
            done(crate::liabilities::liabilities(ws, vid, args, out.as_deref())?)
        }
        ViewerRequest::Motifs { start, end, classes, disable, rules, out, target } => {
            let vid = resolve_view(ws, &target)?;
            let args = crate::motifs::Args { start, end, classes, disable, rules, rules_csv: None };
            done(crate::motifs::motifs(ws, vid, args, out.as_deref())?)
        }
        ViewerRequest::AntibodyRegions { classes, disable, rules, out, show, target } => {
            let vid = resolve_view(ws, &target)?;
            let args = crate::antibody_regions::Args { classes, disable, rules, rules_csv: None };
            done(crate::antibody_regions::antibody_regions(ws, vid, args, out.as_deref(), show.as_deref())?)
        }
        ViewerRequest::Cdrs { scheme, target } => {
            let vid = resolve_view(ws, &target)?;
            done(crate::cdrs::cdrs(ws, vid, scheme)?)
        }
        ViewerRequest::CdrGraft {
            scheme,
            species,
            v_gene,
            j_gene,
            candidates,
            back_mutate,
            start,
            end,
            no_flanks,
            name,
            build,
            out,
            library,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            crate::cdr_graft::run(
                ws,
                vid,
                crate::cdr_graft::Args {
                    scheme,
                    species,
                    v_gene,
                    j_gene,
                    candidates,
                    back_mutate,
                    start,
                    end,
                    no_flanks,
                    name,
                    build,
                    out,
                    library,
                },
            )
        }
        ViewerRequest::Mutations {
            scheme,
            include_germline,
            out,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            done(crate::mutations::mutations(ws, vid, scheme, include_germline, out.as_deref())?)
        }
        ViewerRequest::ReformatInfo { target } => {
            let vid = resolve_view(ws, &target)?;
            done(crate::reformat::info(ws, vid)?)
        }
        ViewerRequest::Reformat {
            isotype,
            pattern,
            mutation,
            region,
            cut_start,
            cut_end,
            replace,
            take,
            crossmab,
            heavy_isotype,
            spacer,
            name,
            check,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            let (response, opened) = crate::reformat::run(
                ws,
                vid,
                crate::reformat::Request {
                    isotype,
                    patterns: pattern,
                    mutations: mutation,
                    region,
                    cut_start,
                    cut_end,
                    replace,
                    take,
                    crossmab,
                    heavy_isotype,
                    spacer,
                    name,
                    check,
                },
            )?;
            done_opened(response, opened)
        }
        ViewerRequest::ProteinProperties {
            start,
            end,
            scale,
            ph,
            monoisotopic,
            out,
            target,
        } => {
            let vid = resolve_view(ws, &target)?;
            done(crate::props::properties(
                ws,
                vid,
                start,
                end,
                scale,
                ph,
                monoisotopic,
                out.as_deref(),
            )?)
        }
        ViewerRequest::FeatureKinds => done(feature_kinds::list(ws)),
        ViewerRequest::FeatureKindSet {
            key,
            name,
            color,
            color_light,
            translates,
        } => done(feature_kinds::set(
            ws,
            feature_kinds::KindEdit {
                key,
                name,
                color,
                color_light,
                translates,
            },
        )?),
        ViewerRequest::FeatureKindRemove { key } => done(feature_kinds::remove(ws, &key)?),
        ViewerRequest::FeatureKindsReset => done(feature_kinds::reset(ws)?),
        ViewerRequest::LiabilityRules => done(crate::liabilities::rules_list(ws)?),
        ViewerRequest::LiabilityRuleSet {
            id,
            class,
            motif,
            cdr,
            framework,
            constant,
            note,
        } => done(crate::liabilities::rule_set(
            ws, &id, class, motif, cdr, framework, constant, note,
        )?),
        ViewerRequest::MotifRules => done(crate::motifs::rules_list(ws)?),
        ViewerRequest::MotifRuleSet { id, class, motif, note } => {
            done(crate::motifs::rule_set(ws, &id, class, motif, note)?)
        }
        ViewerRequest::MotifRuleRemove { id } => done(crate::motifs::rule_remove(ws, &id)?),
        ViewerRequest::MotifRulesReset => done(crate::motifs::rules_reset(ws)?),
        ViewerRequest::AntibodyRegionRules => done(crate::antibody_regions::rules_list(ws)?),
        ViewerRequest::AntibodyRegionSet { id, class, scheme, chain, spec, note } => {
            done(crate::antibody_regions::rule_set(ws, &id, class, scheme, chain, spec, note)?)
        }
        ViewerRequest::AntibodyRegionRemove { id } => done(crate::antibody_regions::rule_remove(ws, &id)?),
        ViewerRequest::AntibodyRegionsReset => done(crate::antibody_regions::rules_reset(ws)?),
        ViewerRequest::ConfigCsvRestore { table } => {
            let which = crate::config_csv::ConfigCsv::parse(&table).ok_or_else(|| {
                let names: Vec<&str> = crate::config_csv::ConfigCsv::ALL.iter().map(|t| t.title()).collect();
                DispatchError::InvalidInput(format!("no table {table:?}: use one of {}", names.join(", ")))
            })?;
            let path = crate::config_csv::restore(ws, which)?;
            done(ViewerResponse::ConfigCsvRestored { table: which.title().to_string(), path: path.display().to_string() })
        }
        ViewerRequest::LiabilityRuleRemove { id } => done(crate::liabilities::rule_remove(ws, &id)?),
        ViewerRequest::LiabilityRulesReset => done(crate::liabilities::rules_reset(ws)?),
        ViewerRequest::ConstantReferences => done(crate::constant_refs::list(ws)?),
        ViewerRequest::ConstantReferenceSet { name, chain, via, sequence } => {
            done(crate::constant_refs::set(ws, &name, chain, via, sequence)?)
        }
        ViewerRequest::ConstantReferenceRemove { name } => done(crate::constant_refs::remove(ws, &name)?),
        ViewerRequest::ConstantReferencesReset => done(crate::constant_refs::reset(ws)?),
        ViewerRequest::Keybindings => {
            let path = config_store(ws)?.keybindings_path();
            let overrides = crate::keybindings::load(&path)?.overrides;
            done(ViewerResponse::Keybindings { bindings: crate::keybindings::list(&overrides) })
        }
        ViewerRequest::KeybindingSet { id, chord } => {
            let path = config_store(ws)?.keybindings_path();
            done(ViewerResponse::Keybindings { bindings: crate::keybindings::set(&path, &id, &chord)? })
        }
        ViewerRequest::KeybindingReset { id } => {
            let path = config_store(ws)?.keybindings_path();
            done(ViewerResponse::Keybindings { bindings: crate::keybindings::reset(&path, id.as_deref())? })
        }
        ViewerRequest::FcMutations => done(crate::mutations::tables_list(ws)?),
        ViewerRequest::FcMutationSet {
            table,
            name,
            category,
            mutations,
            description,
            order,
            color_hint,
        } => done(crate::mutations::table_set(
            ws,
            &table,
            &name,
            crate::mutations::Fields { category, mutations, description, order, color_hint },
        )?),
        ViewerRequest::FcMutationRemove { table, name } => done(crate::mutations::table_remove(ws, &table, &name)?),
        ViewerRequest::FcMutationsReset { table } => done(crate::mutations::tables_reset(ws, table.as_deref())?),

        // ── Themes: colors + look-and-feel, as portable files ─────────────
        ViewerRequest::Themes => done(themes_response(&config_store(ws)?)?),
        ViewerRequest::ThemeSave { name, from } => {
            let store = config_store(ws)?;
            store.theme_save(&name, from.as_deref())?;
            done(themes_response(&store)?)
        }
        ViewerRequest::ThemeDelete { name } => {
            let store = config_store(ws)?;
            store.theme_delete(&name)?;
            done(themes_response(&store)?)
        }
        ViewerRequest::ThemeExport { path, theme } => {
            let store = config_store(ws)?;
            store.theme_export(theme.as_deref(), &path)?;
            done(themes_response(&store)?)
        }
        ViewerRequest::ThemeImport { path, name } => {
            let store = config_store(ws)?;
            store.theme_import(&path, name.as_deref())?;
            done(themes_response(&store)?)
        }

        // ── Config: settings + theme colors by dotted key ─────────────────
        ViewerRequest::ConfigList {
            settings,
            colors,
            theme,
        } => {
            let scope = match (settings, colors) {
                (true, false) => crate::config::ListScope::Settings,
                (false, true) => crate::config::ListScope::Colors,
                _ => crate::config::ListScope::All,
            };
            let store = config_store(ws)?;
            done(config_response(store.list(theme.as_deref(), scope)?))
        }
        ViewerRequest::ConfigGet { key, theme } => {
            let store = config_store(ws)?;
            done(config_response(vec![store.get(&key, theme.as_deref())?]))
        }
        ViewerRequest::ConfigSet { key, value, theme } => {
            let store = config_store(ws)?;
            done(config_response(vec![store.set(
                &key,
                &value,
                theme.as_deref(),
            )?]))
        }
        ViewerRequest::ConfigReset { key, theme } => {
            let store = config_store(ws)?;
            done(config_response(vec![store.reset(&key, theme.as_deref())?]))
        }
        ViewerRequest::ConfigScheme { name, theme } => {
            let store = config_store(ws)?;
            done(config_response(store.set_scheme(&name, theme.as_deref())?))
        }

        // ── Query: answer about this buffer ────────────────────────────────
        other => {
            let target = other.target().ok_or_else(|| {
                DispatchError::InvalidInput("internal: view-scoped verb without a target".into())
            })?;
            let vid = resolve_view(ws, target)?;
            let resp = ws
                .with_buffer(vid, |view, buf, ann| {
                    query::dispatch(view, buf, ann, bio, other)
                })
                .and_then(|inner| inner)?;
            done(resp)
        }
    }
}

fn config_store(ws: &Workspace) -> Result<crate::config::ConfigStore, DispatchError> {
    ws.config_store().ok_or_else(|| {
        DispatchError::InvalidInput("no config location is configured for this workspace".into())
    })
}

fn themes_response(store: &crate::config::ConfigStore) -> Result<ViewerResponse, DispatchError> {
    let (active, themes) = store.themes_info()?;
    Ok(ViewerResponse::Themes { active, themes })
}

/// `look`: list, set or reset the look a view's file carries. A change marks the buffer
/// unsaved, because the look is written into the `.sfdna` / `.sfpro` file on save.
fn apply_look(
    ws: &mut Workspace,
    view: Option<seqforge_core::ViewId>,
    key: Option<String>,
    value: Option<String>,
    reset: bool,
) -> Result<ViewerResponse, DispatchError> {
    let vid = resolve_target(ws, view)?;
    let changing = reset || value.is_some();
    let entries = ws.with_buffer_mut(vid, |_view, buf, ann| {
        let mut look = match ann.look.as_deref() {
            Some(text) => crate::look::parse(text).map_err(DispatchError::InvalidInput)?,
            None => Default::default(),
        };
        if reset {
            crate::look::reset(&mut look, key.as_deref())?;
        } else if let (Some(k), Some(v)) = (key.as_deref(), value.as_deref()) {
            let base = crate::look::app_base()?;
            crate::look::set(&base, &mut look, k, v)?;
        }
        if changing {
            ann.look = crate::look::to_text(&look);
            buf.dirty = true;
        }
        let all = crate::look::entries(&look);
        Ok::<_, DispatchError>(match key.as_deref() {
            Some(k) if !changing => all.into_iter().filter(|e| e.key == k).collect(),
            _ => all,
        })
    })??;
    Ok(config_response(entries))
}

fn config_response(entries: Vec<seqforge_core::ConfigEntry>) -> ViewerResponse {
    ViewerResponse::Config { entries }
}

/// The workspace's `enzymes.toml` path and its current contents.
fn load_lists(ws: &Workspace) -> Result<(std::path::PathBuf, EnzymeLists), DispatchError> {
    let path = ws
        .enzyme_lists_path()
        .map(Path::to_path_buf)
        .ok_or_else(|| {
            DispatchError::InvalidInput(
                "no enzyme-list location is configured for this workspace".into(),
            )
        })?;
    let lists = EnzymeLists::load(&path).map_err(DispatchError::InvalidInput)?;
    Ok((path, lists))
}

fn save_lists(path: &Path, lists: &EnzymeLists) -> Result<(), DispatchError> {
    lists.save(path).map_err(DispatchError::InvalidInput)
}

fn lists_response(lists: &EnzymeLists) -> ViewerResponse {
    ViewerResponse::EnzymeLists {
        lists: lists.infos(),
        default: lists.default.clone(),
    }
}

/// Convenience: run [`execute`] with the production [`Bio`].
pub fn execute_bio(
    ws: &mut Workspace,
    host: &mut dyn Host,
    req: ViewerRequest,
) -> Result<Executed, DispatchError> {
    execute(ws, host, &Bio, req)
}

/// Whether a file-addressed request's result is observable without a live
/// viewer (the CLI loader's gate before calling [`execute`]).
///
/// Framed as the three kinds under `execute`:
/// - **query** — always ok (JSON is the result).
/// - **produce** — ok when the result is observable without a live session
///   (digest list, assemble print / `--dry-run` / `--out`). PCR is refused:
///   the product is only an in-memory buffer.
/// - **edit** — refused on a file.
pub fn file_address_observable(req: &ViewerRequest) -> bool {
    match req {
        // query
        ViewerRequest::Info { .. }
        | ViewerRequest::Translate { .. }
        | ViewerRequest::Orfs { .. }
        | ViewerRequest::FindPrimerSites { .. }
        | ViewerRequest::ListFeatures { .. }
        | ViewerRequest::ListPrimers { .. }
        | ViewerRequest::GoTo { .. }
        | ViewerRequest::Select { .. }
        | ViewerRequest::Find { .. }
        | ViewerRequest::ProteinProperties { .. }
        | ViewerRequest::Number { .. }
        | ViewerRequest::Liabilities { .. }
        | ViewerRequest::Motifs { .. }
        | ViewerRequest::AntibodyRegions { .. }
        | ViewerRequest::Cdrs { .. }
        | ViewerRequest::Blast { .. }
        | ViewerRequest::Mutations { .. }
        | ViewerRequest::ReformatInfo { .. }
        | ViewerRequest::Enzymes { .. } => true,
        // a graft that only reports, or writes a file, reads; opening a document needs a session
        ViewerRequest::CdrGraft { build, .. } => !*build,
        // a reformat that creates a document is a produce verb; a check only reads
        ViewerRequest::Reformat { check, .. } => *check,

        // clear-sites reads (`--dry-run`) or writes a copy (`--out`); editing the
        // document itself is something a file cannot keep
        ViewerRequest::ClearSites { dry_run, out, .. } => *dry_run || out.is_some(),
        // the batch works on the session's open documents or a folder of files, never on a
        // file the command line addresses
        // designing only reads; adding the primers edits the document, which a file cannot keep
        ViewerRequest::DesignPrimers { add, .. } => !*add,
        ViewerRequest::ClearSitesBatch { .. } => false,
        // stepping through hits needs the hits of a live `find`, which a file does not keep
        ViewerRequest::FindNext { .. } => false,
        // an assembly design reads the session's documents (or files) and names its own parts
        ViewerRequest::AssemblyDesign { .. } => false,
        ViewerRequest::ReverseTranslateBatch { .. } => false,

        // detect-features reads; with `--add` it writes, which a file cannot keep
        ViewerRequest::DetectFeatures { add, .. } => !*add,
        ViewerRequest::DetectPrimers { add, .. } => !*add,

        // produce — observable without a live session
        ViewerRequest::Digest { .. } => true,
        ViewerRequest::Assemble { .. } => true,
        ViewerRequest::Align { open, .. } => !*open,
        ViewerRequest::TraceAlign { open, .. } => !*open,
        // the open alignments are session state; a file has none
        ViewerRequest::AlignShow { .. }
        | ViewerRequest::AlignView { .. }
        | ViewerRequest::AlignSelect { .. }
        | ViewerRequest::AlignCopy { .. }
        | ViewerRequest::AlignSave { .. }
        | ViewerRequest::AlignConsensus { .. }
        | ViewerRequest::AlignClose { .. } => false,
        ViewerRequest::Pcr { .. }
        | ViewerRequest::New { .. }
        | ViewerRequest::BenchlingOpen { .. }
        | ViewerRequest::UniprotOpen { .. }
        | ViewerRequest::NcbiOpen { .. }
        | ViewerRequest::RecordSearch { .. } => false,

        // reverse-translate / translate-to-document read a document and write a file
        // (`--out`), or open a new document, which a file cannot keep
        ViewerRequest::ReverseTranslate { out, .. }
        | ViewerRequest::TranslateToDocument { out, .. } => out.is_some(),
        // the codon tables are config, not a document
        ViewerRequest::CodonTables { .. } => false,

        // select-cut needs the enzymes shown on a live view; a file has none
        ViewerRequest::SelectCut { .. } => false,

        // config — name no document, so there is nothing for `--in` to address
        ViewerRequest::EnzymeLists
        | ViewerRequest::EnzymeListSave { .. }
        | ViewerRequest::EnzymeListDelete { .. }
        | ViewerRequest::EnzymeDefault { .. }
        | ViewerRequest::CommonFeatures { .. }
        | ViewerRequest::CommonFeatureAdd { .. }
        | ViewerRequest::CommonFeatureEdit { .. }
        | ViewerRequest::CommonFeatureRemove { .. }
        | ViewerRequest::CommonPrimers { .. }
        | ViewerRequest::CommonPrimerAdd { .. }
        | ViewerRequest::CommonPrimerEdit { .. }
        | ViewerRequest::CommonPrimerRemove { .. }
        | ViewerRequest::FeatureKinds
        | ViewerRequest::FeatureKindSet { .. }
        | ViewerRequest::FeatureKindRemove { .. }
        | ViewerRequest::FeatureKindsReset
        | ViewerRequest::LiabilityRules
        | ViewerRequest::LiabilityRuleSet { .. }
        | ViewerRequest::LiabilityRuleRemove { .. }
        | ViewerRequest::LiabilityRulesReset
        | ViewerRequest::MotifRules
        | ViewerRequest::MotifRuleSet { .. }
        | ViewerRequest::MotifRuleRemove { .. }
        | ViewerRequest::MotifRulesReset
        | ViewerRequest::AntibodyRegionRules
        | ViewerRequest::AntibodyRegionSet { .. }
        | ViewerRequest::AntibodyRegionRemove { .. }
        | ViewerRequest::AntibodyRegionsReset
        | ViewerRequest::ConfigCsvRestore { .. }
        | ViewerRequest::ConstantReferences
        | ViewerRequest::ConstantReferenceSet { .. }
        | ViewerRequest::ConstantReferenceRemove { .. }
        | ViewerRequest::ConstantReferencesReset
        | ViewerRequest::Keybindings
        | ViewerRequest::KeybindingSet { .. }
        | ViewerRequest::KeybindingReset { .. }
        | ViewerRequest::FcMutations
        | ViewerRequest::FcMutationSet { .. }
        | ViewerRequest::FcMutationRemove { .. }
        | ViewerRequest::FcMutationsReset { .. }
        | ViewerRequest::Themes
        | ViewerRequest::ThemeSave { .. }
        | ViewerRequest::ThemeDelete { .. }
        | ViewerRequest::ThemeExport { .. }
        | ViewerRequest::ThemeImport { .. }
        | ViewerRequest::ConfigList { .. }
        | ViewerRequest::ConfigGet { .. }
        | ViewerRequest::ConfigSet { .. }
        | ViewerRequest::ConfigReset { .. }
        | ViewerRequest::ConfigScheme { .. }
        | ViewerRequest::ConfigReload
        | ViewerRequest::UnpackFasta { .. }
        | ViewerRequest::ExportFiles { .. }
        | ViewerRequest::Display { .. } => false,

        // edit
        ViewerRequest::Insert { .. }
        | ViewerRequest::Delete { .. }
        | ViewerRequest::Replace { .. }
        | ViewerRequest::ReverseComplement { .. }
        | ViewerRequest::Cut { .. }
        | ViewerRequest::Copy { .. }
        | ViewerRequest::Paste { .. }
        | ViewerRequest::AddFeature { .. }
        | ViewerRequest::RemoveFeature { .. }
        | ViewerRequest::RemoveFeatures { .. }
        | ViewerRequest::RenameFeature { .. }
        | ViewerRequest::UpdateFeature { .. }
        | ViewerRequest::AddPrimer { .. }
        | ViewerRequest::UpdatePrimer { .. }
        | ViewerRequest::RescanPrimer { .. }
        | ViewerRequest::AddPrimerSite { .. }
        | ViewerRequest::RemovePrimer { .. }
        | ViewerRequest::RemovePrimers { .. }
        | ViewerRequest::Undo { .. }
        | ViewerRequest::Redo { .. }
        | ViewerRequest::SetOrigin { .. }
        | ViewerRequest::Look { .. }
        | ViewerRequest::Linearize { .. }
        | ViewerRequest::Circularize { .. } => false,

        // lifecycle (shell presents)
        ViewerRequest::Open { .. }
        | ViewerRequest::Close
        | ViewerRequest::CloseAll { .. }
        | ViewerRequest::Buffers
        | ViewerRequest::Panels { .. } | ViewerRequest::Reveal { .. } | ViewerRequest::Files { .. }
        | ViewerRequest::Focus { .. }
        | ViewerRequest::Save { .. }
        | ViewerRequest::SaveAs { .. } => false,
    }
}

/// Error message when a file-addressed write is refused by the CLI loader.
pub fn file_write_refused_msg(req: &ViewerRequest) -> String {
    let verb = match req {
        ViewerRequest::Pcr { .. } => "pcr",
        ViewerRequest::Align { .. } => "align --open (it needs the running app)",
        ViewerRequest::TraceAlign { .. } => "trace-align --open (it needs the running app)",
        ViewerRequest::Insert { .. } => "insert",
        ViewerRequest::Save { .. } | ViewerRequest::SaveAs { .. } => "save",
        ViewerRequest::Display { .. } => "display",
        ViewerRequest::DetectFeatures { .. } => "detect-features --add",
        ViewerRequest::DetectPrimers { .. } => "detect-primers --add",
        ViewerRequest::SelectCut { .. } => "select-cut (it needs enzymes shown on a live view)",
        ViewerRequest::ClearSites { .. } => "clear-sites (add --dry-run, or --out FILE)",
        _ => "this write",
    };
    format!(
        "{verb} against a file needs a live session (or a future persist step); \
         the result would be an in-memory buffer this process is about to drop. \
         Open the file in SeqForge and use --view, or pass --in only for reads / digest / assemble"
    )
}

/// Open `path` into a throwaway workspace and [`execute`] `req`.
pub fn execute_on_file(
    path: &Path,
    mut req: ViewerRequest,
) -> Result<ViewerResponse, DispatchError> {
    if let Some(t) = req.target_mut() {
        // Ensure the request still carries the path for documentation; resolve
        // uses the active view after open.
        if t.path.is_none() {
            t.path = Some(path.to_path_buf());
        }
    }
    if !file_address_observable(&req) {
        return Err(DispatchError::Unimplemented(
            "a write verb against a file target (it needs a session)",
        ));
    }
    let bio = Bio;
    let mut ws = Workspace::default();
    // Codon tables fetched before are found (and ones fetched now are kept).
    ws.set_config_dir(Some(crate::config_dir()));
    if matches!(req, ViewerRequest::DetectFeatures { .. }) {
        // The user's own entries are part of the library a file is checked against.
        ws.set_common_features_path(Some(common_features::default_path()));
    }
    if matches!(req, ViewerRequest::DetectPrimers { .. }) {
        ws.set_common_primers_path(Some(common_primers::default_path()));
    }
    if matches!(req, ViewerRequest::ClearSites { .. }) {
        // Saved enzyme lists and the kinds table (which kinds translate) are the
        // user's, wherever the document comes from.
        ws.set_enzyme_lists_path(Some(crate::enzyme_lists::default_path()));
        ws.set_feature_kinds_path(Some(crate::feature_kinds::default_path()));
    }
    ws.open_path(path, &bio).map_err(DispatchError::BioError)?;
    let mut host = crate::NullHost::default();
    let Executed { response, .. } = execute(&mut ws, &mut host, &bio, req)?;
    Ok(response)
}

#[cfg(test)]
mod protein_tests {
    use super::*;
    use crate::{Bio, NullHost};
    use seqforge_core::{Molecule, Target};

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn protein_ws() -> Workspace {
        let mut ws = Workspace::default();
        run(
            &mut ws,
            ViewerRequest::New {
                circular: false,
                name: Some("p".into()),
                protein: true,
            },
        )
        .unwrap();
        ws
    }

    #[test]
    fn unnamed_new_documents_are_numbered() {
        let mut ws = Workspace::default();
        let new = |ws: &mut Workspace| {
            run(
                ws,
                ViewerRequest::New {
                    circular: false,
                    name: None,
                    protein: false,
                },
            )
            .unwrap();
        };
        for _ in 0..3 {
            new(&mut ws);
        }
        let mut names: Vec<String> = ws
            .views
            .values()
            .filter_map(|v| ws.buffers.get(v.buffer_id))
            .filter_map(|b| b.read().ok().map(|b| crate::display_name(&b)))
            .collect();
        names.sort();
        assert_eq!(names, ["untitled", "untitled 2", "untitled 3"]);
        // A named one keeps its name.
        assert_eq!(ws.buffers.unique_name("other"), "other");
    }

    #[test]
    fn a_new_protein_is_a_protein_and_cannot_be_circular() {
        let ws = protein_ws();
        let vid = ws.active_view.expect("opened");
        assert_eq!(edit::molecule_of(&ws, vid).unwrap(), Molecule::Protein);
        let mut ws2 = Workspace::default();
        assert!(
            run(
                &mut ws2,
                ViewerRequest::New {
                    circular: true,
                    name: None,
                    protein: true
                }
            )
            .is_err()
        );
    }

    #[test]
    fn a_protein_takes_residues_not_bases_and_is_searched_by_residue() {
        let mut ws = protein_ws();
        let ins = |bases: &str| ViewerRequest::Insert {
            pos: 0,
            bases: bases.into(),
            target: Target::active(),
        };
        run(&mut ws, ins("MKTAYIAKQRL")).unwrap();
        assert!(
            run(&mut ws, ins("MK1")).is_err(),
            "a digit is not a residue"
        );
        let ViewerResponse::SearchResults { count, hits } = run(
            &mut ws,
            ViewerRequest::Find {
                pattern: "TAY".into(),
                mismatches: 0,
                target: Target::active(),
            },
        )
        .unwrap() else {
            panic!()
        };
        assert_eq!((count, hits[0].span.start), (1, 2));
        // `X` matches anything; one mismatch is allowed when asked for.
        let mut n = |p: &str, m: u8| match run(
            &mut ws,
            ViewerRequest::Find {
                pattern: p.into(),
                mismatches: m,
                target: Target::active(),
            },
        )
        .unwrap()
        {
            ViewerResponse::SearchResults { count, .. } => count,
            _ => panic!(),
        };
        assert_eq!(n("TXY", 0), 1);
        assert_eq!(n("TGY", 0), 0);
        assert_eq!(n("TGY", 1), 1);
    }

    #[test]
    fn nucleotide_verbs_refuse_a_protein_and_say_why() {
        let mut ws = protein_ws();
        for req in [
            ViewerRequest::Digest {
                enzymes: vec!["EcoRI".into()],
                circular: false,
                input: None,
                target: Target::active(),
            },
            ViewerRequest::ReverseComplement {
                start: 0,
                end: 0,
                target: Target::active(),
            },
            ViewerRequest::Orfs {
                min_aa: 30,
                stop_to_stop: false,
                forward_only: false,
                input: None,
                target: Target::active(),
            },
        ] {
            let e = run(&mut ws, req).unwrap_err().to_string();
            assert!(e.contains("protein") && e.contains("works on DNA"), "{e}");
        }
    }

    #[test]
    fn a_dna_copy_cannot_be_pasted_into_a_protein_nor_the_reverse() {
        let mut ws = Workspace::default();
        let dna = ws.new_buffer("d".into(), b"ATGAAACCC".to_vec(), Topology::Linear);
        let prot = ws.new_buffer_as(
            "p".into(),
            b"MKP".to_vec(),
            Topology::Linear,
            Molecule::Protein,
        );
        let mut host = NullHost::default();
        let mut go =
            |ws: &mut Workspace, req| execute(ws, &mut host, &Bio, req).map(|e| e.response);
        // Copy from the DNA, paste into the protein: refused, and the protein is untouched.
        go(
            &mut ws,
            ViewerRequest::Copy {
                start: 0,
                end: 3,
                reverse: false,
                target: Target::view(dna),
            },
        )
        .unwrap();
        let e = go(
            &mut ws,
            ViewerRequest::Paste {
                pos: 0,
                end: None,
                target: Target::view(prot),
            },
        )
        .unwrap_err()
        .to_string();
        assert!(e.contains("cannot paste dna into a protein"), "{e}");
        assert_eq!(edit::molecule_of(&ws, prot).unwrap(), Molecule::Protein);
        // Copy from the protein, paste into the DNA: refused too.
        go(
            &mut ws,
            ViewerRequest::Copy {
                start: 0,
                end: 2,
                reverse: false,
                target: Target::view(prot),
            },
        )
        .unwrap();
        assert!(
            go(
                &mut ws,
                ViewerRequest::Paste {
                    pos: 0,
                    end: None,
                    target: Target::view(dna)
                }
            )
            .is_err()
        );
        // Within a type it works.
        go(
            &mut ws,
            ViewerRequest::Paste {
                pos: 3,
                end: None,
                target: Target::view(prot),
            },
        )
        .unwrap();
    }
}
