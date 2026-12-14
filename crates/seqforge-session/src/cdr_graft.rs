//! `cdr-graft`: graft the CDRs of an antibody variable domain onto a germline framework.
//!
//! The engine is `seqforge_bio::graft_cdrs`; this module reads the open protein, runs it, lays
//! the result over the residues round the domain, and (with `--build`) opens it as a new protein
//! document whose features are the CDRs and the Vernier positions. A Vernier feature's note says
//! what the acceptor gave, what the donor had and the back-mutation that would restore the donor's
//! residue, which is how the zone is tracked once the graft is a document of its own.

use std::collections::BTreeMap;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};

use seqforge_bio::{
    CodonTable, Germlines, GraftParams, LibraryPosition, NumberingScheme, ReverseMethod, graft_cdrs, library_positions,
    library_size, library_variant,
};
use seqforge_core::{
    Annotations, DispatchError, Feature, GraftAcceptorInfo, GraftCdrInfo, GraftLibraryInfo, GraftLibrarySpec,
    GraftVernierInfo, Location, Molecule, Strand, Topology, ViewId, ViewerResponse,
};

use crate::execute::Executed;
use crate::workspace::{Workspace, display_name};

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// `cdr-graft` arguments, after the request is unpacked.
#[derive(Debug, Clone, Default)]
pub struct Args {
    pub scheme: Option<String>,
    pub species: Option<String>,
    pub v_gene: Option<String>,
    pub j_gene: Option<String>,
    pub candidates: Option<usize>,
    pub back_mutate: Vec<String>,
    pub start: Option<usize>,
    pub end: Option<usize>,
    pub no_flanks: bool,
    pub name: Option<String>,
    pub build: bool,
    pub out: Option<PathBuf>,
    pub library: GraftLibrarySpec,
}

/// How a library write is going, readable from another thread while it runs.
#[derive(Debug, Default)]
pub struct LibraryProgress {
    /// Variants gone through (written or skipped).
    pub done: AtomicU64,
    /// How many variants there are in all (known once the run starts).
    pub total: AtomicU64,
    /// DNA variants left out so far.
    pub skipped: AtomicU64,
    cancel: AtomicBool,
}

impl LibraryProgress {
    /// Ask the run to stop; it removes the partial file and fails with `cancelled`.
    pub fn cancel(&self) {
        self.cancel.store(true, Ordering::Relaxed);
    }

    fn cancelled(&self) -> bool {
        self.cancel.load(Ordering::Relaxed)
    }
}

/// The message of the error a cancelled library write ends with.
pub const CANCELLED: &str = "cancelled";

/// How the DNA of a DNA library is made.
struct DnaSpec {
    table: CodonTable,
    method: ReverseMethod,
    opts: seqforge_bio::CodonOptimizeOptions,
}

/// A header-safe form of `name`: letters, digits and `-_.`, spaces turned to `_`.
fn header_name(name: &str) -> String {
    let mut out = String::new();
    for c in name.trim().chars() {
        let c = if c.is_whitespace() { '_' } else { c };
        if (c.is_alphanumeric() || matches!(c, '-' | '_' | '.')) && !(c == '_' && out.ends_with('_')) {
            out.push(c);
        }
    }
    let out = out.trim_matches('_').to_string();
    if out.is_empty() { "graft".to_string() } else { out }
}

/// Write the library over `base`: every combination of `positions`, as a multi-sequence FASTA
/// (`>name_0001_A71R_T73K`, numbered as written). A DNA library reverse-translates each variant
/// and leaves out one that still holds an avoided site.
fn write_library(
    path: &Path,
    kind: &str,
    dna: Option<&DnaSpec>,
    name: &str,
    base: &[u8],
    positions: &[LibraryPosition],
    progress: &LibraryProgress,
) -> Result<GraftLibraryInfo, DispatchError> {
    let size = library_size(positions.len());
    progress.done.store(0, Ordering::Relaxed);
    progress.skipped.store(0, Ordering::Relaxed);
    progress.total.store(size, Ordering::Relaxed);
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    }
    let file = std::fs::File::create(path).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    let mut w = std::io::BufWriter::new(file);
    // Which mutations each numbered sequence has, beside the library (the names carry only numbers).
    let mut map_path = path.with_extension("tsv");
    if map_path == path {
        map_path = PathBuf::from(format!("{}.tsv", path.display()));
    }
    let map_file =
        std::fs::File::create(&map_path).map_err(|e| invalid(format!("{}: {e}", map_path.display())))?;
    let mut map_w = std::io::BufWriter::new(map_file);
    let (stem, width) = (header_name(name), size.to_string().len());
    let (mut written, mut skipped) = (0u64, 0u64);
    let run = (|| -> Result<(), DispatchError> {
        map_w
            .write_all(b"name\tmutations\n")
            .map_err(|e| invalid(format!("{}: {e}", map_path.display())))?;
        for i in 0..size {
            if progress.cancelled() {
                return Err(invalid(CANCELLED));
            }
            let (protein, muts) = library_variant(base, positions, i);
            let seq = match dna {
                None => Some(protein),
                Some(d) => {
                    let (dna_seq, report) =
                        seqforge_bio::reverse_translate_optimized(&protein, &d.table, d.method, false, &d.opts)
                            .map_err(invalid)?;
                    (report.after.sites == 0).then_some(dna_seq)
                }
            };
            match seq {
                Some(seq) => {
                    written += 1;
                    let id = format!("{stem}_{written:0width$}");
                    map_w
                        .write_all(format!("{id}\t{muts}\n").as_bytes())
                        .map_err(|e| invalid(format!("{}: {e}", map_path.display())))?;
                    let mut rec = format!(">{id}\n");
                    for chunk in seq.chunks(70) {
                        rec.push_str(&String::from_utf8_lossy(chunk));
                        rec.push('\n');
                    }
                    w.write_all(rec.as_bytes()).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
                }
                None => {
                    skipped += 1;
                    progress.skipped.store(skipped, Ordering::Relaxed);
                }
            }
            progress.done.store(i + 1, Ordering::Relaxed);
        }
        map_w.flush().map_err(|e| invalid(format!("{}: {e}", map_path.display())))?;
        w.flush().map_err(|e| invalid(format!("{}: {e}", path.display())))
    })();
    if let Err(e) = run {
        drop((w, map_w));
        let _ = std::fs::remove_file(path);
        let _ = std::fs::remove_file(&map_path);
        return Err(e);
    }
    Ok(GraftLibraryInfo {
        path: path.display().to_string(),
        mapping: map_path.display().to_string(),
        kind: kind.to_string(),
        varied: positions.iter().map(|p| p.mutation.clone()).collect(),
        size,
        written,
        skipped,
    })
}

/// The library `spec` asks for, over `base`, or `None` when it asks for none.
fn make_library(
    ws: &Workspace,
    spec: &GraftLibrarySpec,
    name: &str,
    base: &[u8],
    positions: &[LibraryPosition],
    progress: &LibraryProgress,
) -> Result<Option<GraftLibraryInfo>, DispatchError> {
    let Some(path) = &spec.file else { return Ok(None) };
    if positions.is_empty() {
        return Err(invalid(
            "there is nothing to vary: no Vernier position outside the CDRs differs between the acceptor and the donor (or all are excluded)",
        ));
    }
    let kind = match spec.kind.as_deref().map(|k| k.trim().to_ascii_lowercase()).as_deref() {
        None | Some("") | Some("protein") | Some("aa") => "protein",
        Some("dna") | Some("nt") | Some("nucleotide") => "dna",
        Some(other) => return Err(invalid(format!("unknown library kind {other:?}: use protein or dna"))),
    };
    let dna = if kind == "dna" {
        let pick = spec.method.as_deref().filter(|m| !m.trim().is_empty()).unwrap_or("most");
        let method = ReverseMethod::parse(pick)
            .ok_or_else(|| invalid(format!("unknown codon choice {pick:?}: use most, least, weighted or random")))?;
        let table = crate::codon::find(ws, spec.table.as_deref().filter(|t| !t.trim().is_empty()).unwrap_or("human"))?;
        let opts = crate::codon::Optimize {
            gc_target: None,
            avoid_sites: spec.avoid_sites.clone(),
            avoid_list: spec.avoid_list.clone(),
            avoid_repeats: None,
        }
        .options(ws)?;
        Some(DnaSpec { table, method, opts })
    } else {
        None
    };
    write_library(path, kind, dna.as_ref(), name, base, positions, progress).map(Some)
}

fn feature(kind: &str, label: String, range: std::ops::Range<usize>, note: Option<String>) -> Feature {
    let mut qualifiers: BTreeMap<String, Option<String>> = BTreeMap::new();
    if let Some(n) = note {
        qualifiers.insert("note".to_string(), Some(n));
    }
    Feature {
        id: Default::default(),
        location: Location::simple(range),
        raw_kind: kind.to_string(),
        label,
        strand: Strand::Forward,
        qualifiers,
        lineage: None,
    }
}

/// `cdr-graft`.
pub fn run(ws: &mut Workspace, vid: ViewId, a: Args) -> Result<Executed, DispatchError> {
    run_with_progress(ws, vid, a, &LibraryProgress::default())
}

/// `cdr-graft`, reporting how a library write is going (and stopping it on request).
pub fn run_with_progress(
    ws: &mut Workspace,
    vid: ViewId,
    a: Args,
    progress: &LibraryProgress,
) -> Result<Executed, DispatchError> {
    let (text, molecule, donor_name) = ws.with_buffer(vid, |_, b, _| (b.text.clone(), b.molecule, display_name(b)))?;
    if molecule != Molecule::Protein {
        return Err(invalid("cdr-graft works on a protein: translate the DNA first (translate-to-document)"));
    }
    let scheme = match a.scheme.as_deref().map(str::trim).filter(|s| !s.is_empty()) {
        None => NumberingScheme::Imgt,
        Some(s) => NumberingScheme::parse(s)
            .ok_or_else(|| invalid(format!("unknown numbering {s:?}: use imgt, kabat, chothia, martin or aho")))?,
    };
    let (start, end) = (a.start.unwrap_or(0), a.end.unwrap_or(text.len()));
    if start >= end || end > text.len() {
        return Err(invalid(format!("the stretch {start}..{end} is not inside a sequence of {} residues", text.len())));
    }
    let params = GraftParams {
        scheme,
        species: a.species.clone().filter(|s| !s.trim().is_empty()).unwrap_or_else(|| "human".to_string()),
        v_gene: a.v_gene.clone(),
        j_gene: a.j_gene.clone(),
        candidates: a.candidates.unwrap_or(5).clamp(1, 50),
        back_mutate: a.back_mutate.clone(),
    };
    let g = graft_cdrs(Germlines::builtin(), &text[start..end], &params).map_err(invalid)?;

    // The graft sits where the donor's domain was, between the residues round it.
    let (d0, d1) = (start + g.domain.0, start + g.domain.1);
    let (prefix, suffix): (&[u8], &[u8]) = if a.no_flanks { (&[], &[]) } else { (&text[..d0], &text[d1..]) };
    let mut sequence = prefix.to_vec();
    sequence.extend_from_slice(&g.grafted);
    sequence.extend_from_slice(suffix);
    let mut donor_sequence = prefix.to_vec();
    donor_sequence.extend_from_slice(&g.donor);
    donor_sequence.extend_from_slice(suffix);
    let shift = prefix.len();
    let chain_word = match g.chain {
        'H' => "heavy",
        'K' => "kappa",
        _ => "lambda",
    };

    let cdrs: Vec<GraftCdrInfo> = g
        .cdrs
        .iter()
        .map(|c| GraftCdrInfo {
            name: c.name.to_string(),
            start: shift + c.start + 1,
            end: shift + c.end,
            sequence: String::from_utf8_lossy(&g.grafted[c.start..c.end]).into_owned(),
        })
        .collect();
    let vernier: Vec<GraftVernierInfo> = g
        .vernier
        .iter()
        .map(|v| GraftVernierInfo {
            label: v.label.clone(),
            position: shift + v.offset + 1,
            imgt: v.imgt.clone(),
            acceptor: (v.acceptor as char).to_string(),
            donor: (v.donor as char).to_string(),
            kept: (v.kept as char).to_string(),
            back_mutation: v.back_mutation(),
            in_cdr: v.in_cdr,
            applied: v.applied,
            cdr_mutation: v.cdr_mutation(),
        })
        .collect();
    let acceptors: Vec<GraftAcceptorInfo> = g
        .acceptors
        .iter()
        .map(|c| GraftAcceptorInfo {
            gene: c.gene.clone(),
            identity: c.identity,
            compared: c.compared,
            vernier_same: c.vernier_same,
            vernier_total: c.vernier_total,
        })
        .collect();

    let name = a
        .name
        .clone()
        .filter(|n| !n.trim().is_empty())
        .unwrap_or_else(|| format!("{donor_name} (grafted)"));
    // The library starts from the plain graft: a back-mutation applied above is undone here.
    let library = if a.library.file.is_some() {
        let mut base = sequence.clone();
        for v in g.vernier.iter().filter(|v| v.applied) {
            base[shift + v.offset] = v.acceptor;
        }
        let mut positions = library_positions(&g, &a.library.exclude, a.library.cdrs).map_err(invalid)?;
        for p in &mut positions {
            p.offset += shift;
        }
        make_library(ws, &a.library, &name, &base, &positions, progress)?
    } else {
        None
    };
    let mut written = None;
    if let Some(path) = &a.out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        let mut fasta = format!(">{name}\n");
        for chunk in sequence.chunks(70) {
            fasta.push_str(&String::from_utf8_lossy(chunk));
            fasta.push('\n');
        }
        std::fs::write(path, fasta).map_err(|e| invalid(format!("{}: {e}", path.display())))?;
        written = Some(path.display().to_string());
    }

    let mut opened = Vec::new();
    if a.build {
        let mut features: Vec<Feature> = Vec::new();
        let scheme_word = scheme.word();
        for c in &g.cdrs {
            features.push(feature(
                "Region",
                format!("CDR-{}{}", if g.chain == 'H' { 'H' } else { 'L' }, &c.name[3..]),
                shift + c.start..shift + c.end,
                Some(format!("{} CDR ({scheme_word} definition), from the donor", c.name)),
            ));
        }
        for v in &g.vernier {
            // What the equivalent position held before the graft is the donor's residue; every note
            // starts with it, then says what the grafted protein has there now.
            let was = v.donor as char;
            let note = if v.in_cdr {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; inside a CDR in this definition, so it is the donor's {was}",
                    v.label
                )
            } else if v.applied {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; back-mutated, so it is {was} again (the acceptor has {})",
                    v.label, v.acceptor as char
                )
            } else if let Some(bm) = v.back_mutation() {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; now the acceptor's {}. Back-mutation to restore the donor: {bm}",
                    v.label, v.acceptor as char
                )
            } else {
                format!(
                    "Vernier position {} (Kabat). Was {was} before the graft; unchanged (acceptor and donor agree)",
                    v.label
                )
            };
            features.push(feature("Site", format!("Vernier {}", v.label), shift + v.offset..shift + v.offset + 1, Some(note)));
        }
        let ann = Annotations::from_parts(features, Vec::new());
        let new_vid = ws.new_buffer_from(name.clone(), sequence.clone(), Topology::Linear, Molecule::Protein, ann);
        opened.push(new_vid);
    }

    Ok(Executed {
        response: ViewerResponse::CdrGrafted {
            chain: chain_word.to_string(),
            scheme: scheme.word().to_string(),
            donor: donor_name,
            species: g.species.clone(),
            v_gene: g.v_gene.clone(),
            j_gene: g.j_gene.clone(),
            donor_identity: g.donor_identity,
            acceptors,
            cdrs,
            vernier,
            donor_sequence: String::from_utf8_lossy(&donor_sequence).into_owned(),
            sequence: String::from_utf8_lossy(&sequence).into_owned(),
            warnings: g.warnings.clone(),
            built: a.build,
            out: written,
            library,
        },
        opened,
        opened_alignments: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Target, ViewerRequest};

    /// A mouse heavy-chain variable domain, with a leader before it and a CH1 start after it.
    fn donor() -> Vec<u8> {
        let g = Germlines::builtin();
        let v = g
            .chain('H')
            .unwrap()
            .v
            .iter()
            .find(|x| x.species == "mouse" && x.gene.starts_with("IGHV1-"))
            .unwrap();
        let mut s = b"MGWSCIILFLVATATGVHS".to_vec();
        s.extend_from_slice(v.sequence());
        s.extend_from_slice(b"GGYDYAMDYWGQGTSVTVSS");
        s.extend_from_slice(b"AKTTPPSVYPLAP");
        s
    }

    fn req(f: impl FnOnce(&mut Args)) -> ViewerRequest {
        let mut a = Args::default();
        f(&mut a);
        ViewerRequest::CdrGraft {
            scheme: a.scheme,
            species: a.species,
            v_gene: a.v_gene,
            j_gene: a.j_gene,
            candidates: a.candidates,
            back_mutate: a.back_mutate,
            start: a.start,
            end: a.end,
            no_flanks: a.no_flanks,
            name: a.name,
            build: a.build,
            out: a.out,
            library: a.library,
            target: Target::active(),
        }
    }

    fn ws_with(seq: Vec<u8>) -> Workspace {
        let mut ws = Workspace::default();
        ws.new_buffer_as("mouse VH".into(), seq, Topology::Linear, Molecule::Protein);
        ws
    }

    fn run_req(ws: &mut Workspace, r: ViewerRequest) -> Result<Executed, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, r)
    }

    #[test]
    fn a_graft_keeps_the_residues_round_the_domain_and_reports_the_vernier_zone() {
        let seq = donor();
        let mut ws = ws_with(seq.clone());
        let e = run_req(&mut ws, req(|a| a.scheme = Some("kabat".into()))).unwrap();
        let ViewerResponse::CdrGrafted { chain, sequence, donor_sequence, cdrs, vernier, acceptors, v_gene, built, .. } = e.response else {
            panic!()
        };
        assert_eq!(chain, "heavy");
        assert!(!built && e.opened.is_empty(), "a preview opens nothing");
        assert!(sequence.starts_with("MGWSCIILFLVATATGVHS") && sequence.ends_with("AKTTPPSVYPLAP"), "{sequence}");
        assert_eq!(donor_sequence, String::from_utf8(seq).unwrap());
        assert_eq!(sequence.len(), donor_sequence.len());
        assert_eq!(cdrs.len(), 3);
        for c in &cdrs {
            // the CDR positions are into the sequence returned
            assert_eq!(&sequence[c.start - 1..c.end], c.sequence);
            assert_eq!(&donor_sequence[c.start - 1..c.end], c.sequence, "CDRs are the donor's");
        }
        assert!(v_gene.starts_with("IGHV") && acceptors.len() >= 2);
        assert!(vernier.iter().any(|v| v.back_mutation.is_some()));
        let v = vernier.iter().find(|v| v.back_mutation.is_some()).unwrap();
        assert_eq!(&sequence[v.position - 1..v.position], v.kept);
    }

    #[test]
    fn building_opens_a_protein_with_cdr_and_vernier_features_noting_the_back_mutations() {
        let mut ws = ws_with(donor());
        let e = run_req(&mut ws, req(|a| {
            a.scheme = Some("kabat".into());
            a.build = true;
            a.back_mutate = vec!["H71".into()];
        }))
        .unwrap();
        assert_eq!(e.opened.len(), 1);
        let vid = e.opened[0];
        let (name, protein, feats) = {
            let view = ws.view(vid).unwrap();
            let arc = ws.buffers.get(view.buffer_id).unwrap();
            let b = arc.read().unwrap();
            let feats: Vec<(String, String, Option<String>)> = ws
                .buffers
                .annotations(view.buffer_id)
                .unwrap()
                .iter()
                .map(|f| (f.raw_kind.clone(), f.label.clone(), f.qualifiers.get("note").cloned().flatten()))
                .collect();
            (b.name.clone(), b.molecule == Molecule::Protein, feats)
        };
        assert_eq!(name, "mouse VH (grafted)");
        assert!(protein);
        assert_eq!(feats.iter().filter(|f| f.0 == "Region").count(), 3);
        assert!(feats.iter().filter(|f| f.0 == "Site").count() >= 10);
        let h71 = feats.iter().find(|f| f.1 == "Vernier H71").unwrap();
        assert!(h71.2.as_deref().is_some_and(|n| n.contains("back-mutated") || n.contains("agree")), "{h71:?}");
        let h2 = feats.iter().find(|f| f.1 == "Vernier H2").unwrap();
        assert!(h2.2.as_deref().is_some_and(|n| n.contains("Back-mutation to restore the donor") || n.contains("agree")), "{h2:?}");
        // Every Vernier note names the residue the position held before the graft.
        for f in feats.iter().filter(|f| f.0 == "Site") {
            assert!(f.2.as_deref().is_some_and(|n| n.contains(" before the graft")), "{f:?}");
        }
    }

    fn records(path: &Path) -> Vec<(String, String)> {
        let text = std::fs::read_to_string(path).unwrap();
        text.split('>')
            .filter(|r| !r.is_empty())
            .map(|r| {
                let (h, s) = r.split_once('\n').unwrap();
                (h.to_string(), s.replace('\n', ""))
            })
            .collect()
    }

    #[test]
    fn a_library_holds_every_combination_numbered_and_named_by_its_mutations() {
        let dir = std::env::temp_dir().join(format!("sf-lib-{}", std::process::id()));
        let path = dir.join("lib.fasta");
        let mut ws = ws_with(donor());
        let plain = {
            let e = run_req(&mut ws, req(|a| a.scheme = Some("kabat".into()))).unwrap();
            let ViewerResponse::CdrGrafted { sequence, .. } = e.response else { panic!() };
            sequence
        };
        // a back-mutation ticked for the graft does not touch the library
        let e = run_req(&mut ws, req(|a| {
            a.scheme = Some("kabat".into());
            a.back_mutate = vec!["H71".into()];
            a.name = Some("my graft".into());
            a.library.file = Some(path.clone());
        }))
        .unwrap();
        let ViewerResponse::CdrGrafted { library: Some(lib), .. } = e.response else { panic!("no library") };
        assert_eq!((lib.kind.as_str(), lib.skipped), ("protein", 0));
        assert_eq!(lib.size, 1u64 << lib.varied.len());
        assert_eq!(lib.written, lib.size);
        let recs = records(&path);
        assert_eq!(recs.len() as u64, lib.size);
        assert_eq!(recs[0].1, plain, "the first is the plain graft");
        assert!(recs[0].0.starts_with("my_graft_") && !recs[0].0.contains("plain"), "names carry only a number: {}", recs[0].0);
        assert_eq!(recs[0].0.rsplit('_').next().unwrap().len(), lib.size.to_string().len());
        assert!(recs.iter().all(|(_, s)| s.len() == plain.len()));
        // the mutations are in the table beside the library
        let map = std::fs::read_to_string(&lib.mapping).unwrap();
        let rows: Vec<(&str, &str)> = map.lines().skip(1).map(|l| l.split_once('\t').unwrap()).collect();
        assert!(lib.mapping.ends_with("lib.tsv") && rows.len() == recs.len());
        assert_eq!((rows[0].0, rows[0].1), (recs[0].0.as_str(), "plain"));
        let last = rows[rows.len() - 1];
        assert_eq!(last.0, recs[recs.len() - 1].0);
        assert!(lib.varied.iter().all(|m| last.1.split(',').any(|x| x == m)), "{}", last.1);
        let mut seqs: Vec<&String> = recs.iter().map(|r| &r.1).collect();
        seqs.sort();
        seqs.dedup();
        assert_eq!(seqs.len(), recs.len(), "every variant differs");

        // an excluded position is left out, so the library halves
        let first = lib.varied[0].clone();
        let n = first.trim_start_matches(|c: char| c.is_ascii_alphabetic()).trim_end_matches(|c: char| c.is_ascii_alphabetic()).to_string();
        let e = run_req(&mut ws, req(|a| {
            a.scheme = Some("kabat".into());
            a.library.file = Some(path.clone());
            a.library.exclude = vec![n.clone()];
        }))
        .unwrap();
        let ViewerResponse::CdrGrafted { library: Some(half), .. } = e.response else { panic!() };
        assert_eq!(half.size, lib.size / 2);
        assert!(!half.varied.contains(&first));

        // with the CDRs in, the Vernier positions inside a CDR vary too, toward the germline
        let e = run_req(&mut ws, req(|a| {
            a.scheme = Some("imgt".into()); // IMGT's CDR1 starts at 27, over the Vernier positions 27-30
            a.library.file = Some(path.clone());
            a.library.cdrs = true;
        }))
        .unwrap();
        let ViewerResponse::CdrGrafted { library: Some(with), vernier, .. } = e.response else { panic!() };
        let cdr_changes: Vec<String> = vernier.iter().filter_map(|v| v.cdr_mutation.clone()).collect();
        let framework = vernier.iter().filter(|v| v.back_mutation.is_some()).count();
        assert!(!cdr_changes.is_empty(), "the donor differs from the germline inside a CDR Vernier position");
        assert_eq!(with.varied.len(), framework + cdr_changes.len());
        assert!(cdr_changes.iter().all(|m| with.varied.contains(m)));
        assert_eq!(with.size, 1u64 << with.varied.len());

        // a DNA library: three bases a residue, and a variant keeping an avoided site is skipped
        let e = run_req(&mut ws, req(|a| {
            a.scheme = Some("kabat".into());
            a.library.file = Some(path.clone());
            a.library.kind = Some("dna".into());
            a.library.method = Some("random".into());
            a.library.avoid_sites = Some("EcoRI BamHI".into());
        }))
        .unwrap();
        let ViewerResponse::CdrGrafted { library: Some(nt), .. } = e.response else { panic!() };
        assert_eq!(nt.written + nt.skipped, nt.size);
        let recs = records(&path);
        assert_eq!(recs.len() as u64, nt.written);
        assert!(recs.iter().all(|(_, s)| s.len() == plain.len() * 3 && !s.contains("GAATTC") && !s.contains("GGATCC")));
        assert!(run_req(&mut ws, req(|a| {
            a.library.file = Some(path.clone());
            a.library.kind = Some("rna".into());
        }))
        .is_err());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn a_cancelled_library_leaves_no_file() {
        let dir = std::env::temp_dir().join(format!("sf-libc-{}", std::process::id()));
        let path = dir.join("lib.fasta");
        let mut ws = Workspace::default();
        let vid = ws.new_buffer_as("mouse VH".into(), donor(), Topology::Linear, Molecule::Protein);
        let progress = LibraryProgress::default();
        progress.cancel();
        let mut args = Args { scheme: Some("kabat".into()), ..Default::default() };
        args.library.file = Some(path.clone());
        let err = run_with_progress(&mut ws, vid, args, &progress).unwrap_err();
        assert!(err.to_string().contains(CANCELLED));
        assert!(!path.exists());
        let _ = std::fs::remove_dir_all(&dir);
    }

    #[test]
    fn the_choices_flanks_range_and_file_output_and_refusals() {
        let mut ws = ws_with(donor());
        let e = run_req(&mut ws, req(|a| a.no_flanks = true)).unwrap();
        let ViewerResponse::CdrGrafted { sequence, .. } = e.response else { panic!() };
        assert!(sequence.starts_with("QVQL") || sequence.starts_with("QIQL") || sequence.starts_with("EVQL"), "{sequence}");
        assert!(sequence.ends_with("VTVSS"));
        let dir = std::env::temp_dir().join(format!("sf-graft-{}", std::process::id()));
        let path = dir.join("g.fasta");
        let e = run_req(&mut ws, req(|a| a.out = Some(path.clone()))).unwrap();
        let ViewerResponse::CdrGrafted { out, .. } = e.response else { panic!() };
        assert!(out.is_some());
        let fasta = std::fs::read_to_string(&path).unwrap();
        assert!(fasta.starts_with(">mouse VH (grafted)\n"));
        let _ = std::fs::remove_dir_all(&dir);
        // unknown scheme, a stretch outside the sequence, DNA
        assert!(run_req(&mut ws, req(|a| a.scheme = Some("nope".into()))).is_err());
        assert!(run_req(&mut ws, req(|a| a.start = Some(900))).is_err());
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ATGAAAGGG".to_vec(), Topology::Linear);
        assert!(run_req(&mut dna, req(|_| {})).unwrap_err().to_string().contains("protein"));
    }
}
