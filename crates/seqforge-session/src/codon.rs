//! Codon usage tables (shipped, fetched and kept) and the verbs that use them:
//! `codon-tables`, `reverse-translate` and `translate-to-document`.
//!
//! The six tables that ship (human, mouse, rat, CHO, *E. coli* K-12, *N. benthamiana*)
//! are `seqforge_bio::builtin_codon_tables`. Any other species is fetched by NCBI
//! taxon ID from the Kazusa Codon Usage Database and kept in the config folder
//! (`codon_tables/<taxon>.csv`), so it is only ever downloaded once.

use std::io::Read as _;
use std::path::{Path, PathBuf};

use seqforge_bio::{CodonTable, ReverseMethod, builtin_codon_tables};
use seqforge_core::{
    Annotations, CodonTableInfo, DispatchError, Feature, Location, Molecule, Span, Strand,
    Topology, ViewId, ViewerResponse,
};

use crate::execute::Executed;
use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// Where fetched tables are kept, if the workspace has a config folder.
pub fn cache_dir(ws: &Workspace) -> Option<PathBuf> {
    ws.config_store().map(|c| c.dir().join("codon_tables"))
}

/// The tables fetched and kept so far.
fn cached(ws: &Workspace) -> Vec<CodonTable> {
    let Some(dir) = cache_dir(ws) else {
        return Vec::new();
    };
    let mut out = Vec::new();
    let Ok(rd) = std::fs::read_dir(dir) else {
        return out;
    };
    let mut files: Vec<PathBuf> = rd
        .filter_map(Result::ok)
        .map(|e| e.path())
        .filter(|p| p.extension().is_some_and(|e| e == "csv"))
        .collect();
    files.sort();
    for f in files {
        if let Ok(text) = std::fs::read_to_string(&f) {
            if let Ok(t) = seqforge_bio::parse_codon_tables(&text) {
                out.extend(t);
            }
        }
    }
    out
}

/// Every table available: the shipped ones, then the kept ones. `true` = shipped.
pub fn tables(ws: &Workspace) -> Vec<(CodonTable, bool)> {
    let mut out: Vec<(CodonTable, bool)> = builtin_codon_tables()
        .into_iter()
        .map(|t| (t, true))
        .collect();
    for t in cached(ws) {
        if !out
            .iter()
            .any(|(b, _)| b.key == t.key || (b.taxon.is_some() && b.taxon == t.taxon))
        {
            out.push((t, false));
        }
    }
    out
}

/// `codon-tables`: what is available.
pub fn info(ws: &Workspace) -> ViewerResponse {
    let tables: Vec<CodonTableInfo> = tables(ws)
        .into_iter()
        .map(|(t, builtin)| CodonTableInfo {
            key: t.key,
            name: t.name,
            taxon: t.taxon,
            source: t.source,
            builtin,
        })
        .collect();
    ViewerResponse::CodonTables {
        count: tables.len(),
        tables,
    }
}

/// The Kazusa page for a taxon ID.
fn kazusa_url(taxon: u32) -> String {
    format!("https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species={taxon}&aa=1&style=N")
}

/// Download the table for `taxon` from the Kazusa Codon Usage Database and keep it.
pub fn fetch(ws: &Workspace, taxon: u32) -> Result<CodonTable, DispatchError> {
    let resp = ureq::get(&kazusa_url(taxon))
        .set("User-Agent", "SeqForge")
        .timeout(std::time::Duration::from_secs(30))
        .call()
        .map_err(|e| {
            invalid(format!(
                "could not reach the Kazusa Codon Usage Database for taxon {taxon}: {e}"
            ))
        })?;
    let mut bytes = Vec::new();
    resp.into_reader()
        .take(4_000_000)
        .read_to_end(&mut bytes)
        .map_err(|e| invalid(format!("reading the codon table for taxon {taxon}: {e}")))?;
    // The page is Latin-1; the table itself is plain ASCII.
    let html: String = bytes.iter().map(|&b| b as char).collect();
    let table = CodonTable::from_kazusa_html(&html, &taxon.to_string(), taxon)
        .map_err(|e| invalid(format!("taxon {taxon}: {e}")))?;
    if let Some(dir) = cache_dir(ws) {
        std::fs::create_dir_all(&dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        let path = dir.join(format!("{taxon}.csv"));
        std::fs::write(&path, table.to_csv())
            .map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(table)
}

/// The table `spec` names: a shipped or kept table by name (`human`, `cho`…), or by
/// taxon ID. A taxon ID that is not local yet is fetched (and kept).
pub fn find(ws: &Workspace, spec: &str) -> Result<CodonTable, DispatchError> {
    let spec = spec.trim();
    let all = tables(ws);
    if let Some((t, _)) = all
        .iter()
        .find(|(t, _)| t.key.eq_ignore_ascii_case(spec) || t.name.eq_ignore_ascii_case(spec))
    {
        return Ok(t.clone());
    }
    if let Ok(taxon) = spec.parse::<u32>() {
        if let Some((t, _)) = all.iter().find(|(t, _)| t.taxon == Some(taxon)) {
            return Ok(t.clone());
        }
        return fetch(ws, taxon);
    }
    let names: Vec<String> = all.iter().map(|(t, _)| t.key.clone()).collect();
    Err(invalid(format!(
        "no codon table {spec:?}: use one of {} or an NCBI taxon ID",
        names.join(", ")
    )))
}

fn range_of(
    start: Option<usize>,
    end: Option<usize>,
    len: usize,
) -> Result<(usize, usize), DispatchError> {
    let (s, e) = (start.unwrap_or(0), end.unwrap_or(len));
    if s > e || e > len {
        return Err(invalid(format!(
            "range {s}..{e} is not inside a sequence of length {len}"
        )));
    }
    Ok((s, e))
}

fn fasta_text(name: &str, seq: &[u8]) -> String {
    let mut s = format!(">{name}\n");
    for chunk in seq.chunks(70) {
        s.push_str(&String::from_utf8_lossy(chunk));
        s.push('\n');
    }
    s
}

fn write_fasta(path: &Path, name: &str, seq: &[u8]) -> Result<(), DispatchError> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    }
    std::fs::write(path, fasta_text(name, seq))
        .map_err(|e| invalid(format!("{}: {e}", path.display())))
}

/// What a verb needs of its source document.
struct Source {
    name: String,
    text: Vec<u8>,
    molecule: Molecule,
    features: Vec<Feature>,
}

fn source(ws: &Workspace, vid: ViewId) -> Result<Source, DispatchError> {
    let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
    let bid = view.buffer_id;
    let arc = ws
        .buffers
        .get(bid)
        .ok_or(DispatchError::ViewNotFound(vid))?;
    let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
    let features = ws
        .buffers
        .annotations(bid)
        .map(|a: &Annotations| a.iter().cloned().collect())
        .unwrap_or_default();
    Ok(Source {
        name: crate::workspace::display_name(&buf),
        text: buf.text.clone(),
        molecule: buf.molecule,
        features,
    })
}

/// The codon-optimization part of a reverse-translate request: what to aim for and avoid.
/// All off by default (then the DNA is exactly the usage-method's choice).
#[derive(Debug, Clone, Default)]
pub struct Optimize {
    pub gc_target: Option<f64>,
    /// Enzyme names, comma or space separated.
    pub avoid_sites: Option<String>,
    /// A saved enzyme list.
    pub avoid_list: Option<String>,
    pub avoid_repeats: Option<usize>,
}

impl Optimize {
    /// Whether any option is on.
    pub fn is_set(&self) -> bool {
        self.gc_target.is_some()
            || self.avoid_sites.as_deref().is_some_and(|s| !s.trim().is_empty())
            || self.avoid_list.is_some()
            || self.avoid_repeats.is_some()
    }

    /// The optimizer's options, with the avoided enzymes looked up (a typo is an error).
    pub(crate) fn options(&self, ws: &Workspace) -> Result<seqforge_bio::CodonOptimizeOptions, DispatchError> {
        if let Some(g) = self.gc_target {
            if !(0.0..=100.0).contains(&g) {
                return Err(invalid(format!("the GC target {g} must be between 0 and 100 percent")));
            }
        }
        if let Some(n) = self.avoid_repeats {
            if n < 4 {
                return Err(invalid("avoid repeats of at least 4 bases"));
            }
        }
        let typed = self.avoid_sites.as_deref().filter(|s| !s.trim().is_empty());
        let sites = if typed.is_some() || self.avoid_list.is_some() {
            crate::site_clean::resolve_sites(ws, self.avoid_list.as_deref(), typed, b"A", false)?
        } else {
            Vec::new()
        };
        Ok(seqforge_bio::CodonOptimizeOptions {
            gc_target: self.gc_target,
            sites,
            repeat_len: self.avoid_repeats,
        })
    }
}

/// A protein turned into DNA: the sequence, the CDS and protein features laid over it, and
/// how the optimizer got on.
struct BackTranslated {
    dna: Vec<u8>,
    features: Vec<Feature>,
    report: seqforge_bio::CodonOptimizeReport,
}

/// Reverse-translate `src.text[s..e]` and lay the protein's features over the DNA.
fn back_translate(
    src: &Source,
    table: &CodonTable,
    method: ReverseMethod,
    s: usize,
    e: usize,
    add_stop: bool,
    opts: &seqforge_bio::CodonOptimizeOptions,
) -> Result<BackTranslated, DispatchError> {
    let (dna, report) =
        seqforge_bio::reverse_translate_optimized(&src.text[s..e], table, method, add_stop, opts)
            .map_err(invalid)?;
    // The DNA carries a CDS over all of it, and the protein's own simple features,
    // each residue three bases.
    let mut features = vec![Feature {
        id: Default::default(),
        location: Location::simple(0..dna.len()),
        raw_kind: "CDS".to_string(),
        label: src.name.clone(),
        strand: Strand::Forward,
        qualifiers: Default::default(),
        lineage: None,
    }];
    for f in &src.features {
        if let Location::Simple { span, .. } = &f.location {
            if span.start >= s && span.start + span.len <= e && span.len > 0 {
                let mut g = f.clone();
                g.id = Default::default();
                g.strand = Strand::Forward;
                g.location = Location::from_span(Span::new((span.start - s) * 3, span.len * 3));
                features.push(g);
            }
        }
    }
    Ok(BackTranslated { dna, features, report })
}

fn doc_info(name: String, residues: usize, b: &BackTranslated) -> seqforge_core::ReverseDocInfo {
    let r = &b.report;
    seqforge_core::ReverseDocInfo {
        name,
        residues,
        bases: b.dna.len(),
        gc: r.after.gc,
        sites_before: r.before.sites,
        sites_after: r.after.sites,
        repeats_before: r.before.repeats,
        repeats_after: r.after.repeats,
        codons_changed: r.codons_changed,
        out: None,
        opened: false,
        problem: None,
    }
}

fn failed_doc(name: String, problem: String) -> seqforge_core::ReverseDocInfo {
    seqforge_core::ReverseDocInfo {
        name,
        residues: 0,
        bases: 0,
        gc: 0.0,
        sites_before: 0,
        sites_after: 0,
        repeats_before: 0,
        repeats_after: 0,
        codons_changed: 0,
        out: None,
        opened: false,
        problem: Some(problem),
    }
}

/// `reverse-translate`: protein → a new DNA document (or a FASTA file).
#[allow(clippy::too_many_arguments)]
pub fn reverse_translate(
    ws: &mut Workspace,
    vid: ViewId,
    table: &str,
    pick: &str,
    start: Option<usize>,
    end: Option<usize>,
    add_stop: bool,
    name: Option<String>,
    out: Option<PathBuf>,
    optimize: &Optimize,
) -> Result<Executed, DispatchError> {
    let src = source(ws, vid)?;
    if !src.molecule.is_protein() {
        return Err(invalid(
            "reverse-translate works on a protein; this document is DNA",
        ));
    }
    let method = ReverseMethod::parse(pick).ok_or_else(|| {
        invalid(format!(
            "unknown codon choice {pick:?}: use most, least, weighted or random"
        ))
    })?;
    let (s, e) = range_of(start, end, src.text.len())?;
    let table = find(ws, table)?;
    let opts = optimize.options(ws)?;
    let b = back_translate(&src, &table, method, s, e, add_stop, &opts)?;
    let name = name.unwrap_or_else(|| format!("{} (back-translated)", src.name));
    // Optimizing answers with how it went; a plain reverse translation just succeeds.
    let respond = |info: seqforge_core::ReverseDocInfo| {
        if optimize.is_set() {
            ViewerResponse::ReverseTranslated {
                scope: src.name.clone(),
                documents: vec![info],
            }
        } else {
            ViewerResponse::Ok
        }
    };
    let mut info = doc_info(name.clone(), e - s, &b);
    if let Some(path) = out {
        write_fasta(&path, &name, &b.dna)?;
        info.out = Some(path.display().to_string());
        return Ok(Executed {
            response: respond(info),
            opened: Vec::new(),
            opened_alignments: Vec::new(),
        });
    }
    let ann = Annotations::from_parts(b.features, Vec::new());
    let new_vid = ws.new_buffer_annotated(name, b.dna, Topology::Linear, ann);
    info.opened = true;
    Ok(Executed {
        response: respond(info),
        opened: vec![new_vid],
        opened_alignments: Vec::new(),
    })
}

/// `reverse-translate-batch` arguments, after the request is unpacked.
pub struct BatchParams {
    pub table: String,
    pub pick: String,
    pub add_stop: bool,
    pub optimize: Optimize,
    pub all_open: bool,
    pub dir: Option<PathBuf>,
    pub recursive: bool,
    pub out_dir: Option<PathBuf>,
    pub format: String,
}

/// Sequence files under `dir` (what `seqforge_bio::load` reads), sorted.
fn sequence_files(dir: &Path, recursive: bool) -> Result<Vec<PathBuf>, DispatchError> {
    const EXTS: &[&str] = &["gb", "gbk", "genbank", "fasta", "fa", "fna", "ffn", "faa", "frn", "sfdna", "sfpro"];
    fn walk(dir: &Path, recursive: bool, out: &mut Vec<PathBuf>) -> std::io::Result<()> {
        for entry in std::fs::read_dir(dir)? {
            let path = entry?.path();
            if path.is_dir() {
                if recursive {
                    walk(&path, recursive, out)?;
                }
            } else if path
                .extension()
                .and_then(|e| e.to_str())
                .is_some_and(|e| EXTS.contains(&e.to_ascii_lowercase().as_str()))
            {
                out.push(path);
            }
        }
        Ok(())
    }
    let mut files = Vec::new();
    walk(dir, recursive, &mut files).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    files.sort();
    Ok(files)
}

/// Write the DNA and its features as `path` (GenBank keeps the CDS and features; FASTA is the
/// sequence only).
fn write_dna(path: &Path, name: &str, b: &BackTranslated) -> Result<(), DispatchError> {
    if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
        std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
    }
    let buf = seqforge_core::Buffer::new(name.to_string(), None, b.dna.clone(), Topology::Linear);
    let ann = Annotations::from_parts(b.features.clone(), Vec::new());
    seqforge_bio::save(&buf, &ann, path)
        .map_err(|e| DispatchError::BioError(format!("{}: {e}", path.display())))
}

/// `reverse-translate-batch`: the same reverse translation for many proteins, open or in a
/// folder. Only a mistake in the request itself is an error for the whole run; a document
/// that is not a protein or fails is reported and the rest still run.
pub fn reverse_translate_batch(
    ws: &mut Workspace,
    p: BatchParams,
) -> Result<Executed, DispatchError> {
    if p.all_open == p.dir.is_some() {
        return Err(invalid(
            "choose what to translate: every open protein (--all-open) or a folder (--dir)",
        ));
    }
    let method = ReverseMethod::parse(&p.pick).ok_or_else(|| {
        invalid(format!("unknown codon choice {:?}: use most, least, weighted or random", p.pick))
    })?;
    let ext = match p.format.trim().to_ascii_lowercase().as_str() {
        "gb" | "gbk" | "genbank" => "gb",
        "fasta" | "fa" => "fasta",
        other => return Err(invalid(format!("unknown format {other:?}: use gb or fasta"))),
    };
    let table = find(ws, &p.table)?;
    let opts = p.optimize.options(ws)?;
    if p.dir.is_some() && p.out_dir.is_none() {
        return Err(invalid("give the folder for the DNA files (--out-dir)"));
    }

    let mut documents = Vec::new();
    let mut opened = Vec::new();
    let scope;
    if p.all_open {
        scope = "open documents".to_string();
        let mut ids: Vec<_> = ws.views.values().map(|v| (v.buffer_id, v.id)).collect();
        ids.sort_by_key(|(b, v)| (format!("{b:?}"), format!("{v:?}")));
        let mut seen = std::collections::HashSet::new();
        for (bid, vid) in ids {
            if !seen.insert(bid) {
                continue;
            }
            let src = source(ws, vid)?;
            if !src.molecule.is_protein() {
                documents.push(failed_doc(src.name, "skipped: not a protein".into()));
                continue;
            }
            match back_translate(&src, &table, method, 0, src.text.len(), p.add_stop, &opts) {
                Err(e) => documents.push(failed_doc(src.name, e.to_string())),
                Ok(b) => {
                    let dna_name = format!("{} (back-translated)", src.name);
                    let mut info = doc_info(dna_name.clone(), src.text.len(), &b);
                    if let Some(dir) = &p.out_dir {
                        let stem = Path::new(&src.name)
                            .file_stem()
                            .map_or(src.name.clone(), |s| s.to_string_lossy().into_owned());
                        let path = dir.join(format!("{stem}.{ext}"));
                        match write_dna(&path, &dna_name, &b) {
                            Ok(()) => info.out = Some(path.display().to_string()),
                            Err(e) => info.problem = Some(e.to_string()),
                        }
                    } else {
                        let ann = Annotations::from_parts(b.features, Vec::new());
                        opened.push(ws.new_buffer_annotated(dna_name, b.dna, Topology::Linear, ann));
                        info.opened = true;
                    }
                    documents.push(info);
                }
            }
        }
    } else {
        let dir = p.dir.clone().expect("checked above");
        let out_dir = p.out_dir.clone().expect("checked above");
        scope = dir.display().to_string();
        if !dir.is_dir() {
            return Err(invalid(format!("{} is not a folder", dir.display())));
        }
        if matches!((out_dir.canonicalize(), dir.canonicalize()), (Ok(a), Ok(b)) if a == b) {
            return Err(invalid(
                "the output folder must differ from the folder being translated",
            ));
        }
        for path in sequence_files(&dir, p.recursive)? {
            let rel = path.strip_prefix(&dir).unwrap_or(&path).to_path_buf();
            let name = rel.display().to_string();
            let doc = match seqforge_bio::load(&path) {
                Ok(d) => d,
                Err(e) => {
                    documents.push(failed_doc(name, e.to_string()));
                    continue;
                }
            };
            if !doc.molecule.is_protein() {
                documents.push(failed_doc(name, "skipped: not a protein".into()));
                continue;
            }
            let src = Source {
                name: doc.name.clone(),
                text: doc.sequence.clone(),
                molecule: doc.molecule,
                features: doc.features.clone(),
            };
            match back_translate(&src, &table, method, 0, src.text.len(), p.add_stop, &opts) {
                Err(e) => documents.push(failed_doc(name, e.to_string())),
                Ok(b) => {
                    let mut info = doc_info(name, src.text.len(), &b);
                    let dest = out_dir.join(&rel).with_extension(ext);
                    match write_dna(&dest, &format!("{} (back-translated)", src.name), &b) {
                        Ok(()) => info.out = Some(dest.display().to_string()),
                        Err(e) => info.problem = Some(e.to_string()),
                    }
                    documents.push(info);
                }
            }
        }
    }
    Ok(Executed {
        response: ViewerResponse::ReverseTranslated { scope, documents },
        opened,
        opened_alignments: Vec::new(),
    })
}

/// `translate-to-document`: DNA → a new protein document (or a FASTA file).
#[allow(clippy::too_many_arguments)]
pub fn translate_to_document(
    ws: &mut Workspace,
    vid: ViewId,
    start: Option<usize>,
    end: Option<usize>,
    strand: &str,
    frame: usize,
    to_stop: bool,
    name: Option<String>,
    out: Option<PathBuf>,
) -> Result<Executed, DispatchError> {
    let src = source(ws, vid)?;
    if src.molecule.is_protein() {
        return Err(invalid(
            "translate-to-document works on DNA; this document is already a protein",
        ));
    }
    if !(1..=3).contains(&frame) {
        return Err(invalid("the reading frame is 1, 2 or 3"));
    }
    let strand = match strand.trim() {
        "+" | "fwd" | "forward" => Strand::Forward,
        "-" | "rev" | "reverse" => Strand::Reverse,
        other => return Err(invalid(format!("strand {other:?}: use + or -"))),
    };
    let (s, e) = range_of(start, end, src.text.len())?;
    let mut protein = seqforge_bio::translate(&src.text[s..e], strand, frame).into_bytes();
    if to_stop {
        if let Some(i) = protein.iter().position(|&a| a == b'*') {
            protein.truncate(i);
        }
    }
    if protein.is_empty() {
        return Err(invalid("there is nothing to translate in that range"));
    }
    let name = name.unwrap_or_else(|| format!("{} protein", src.name));
    if let Some(path) = out {
        write_fasta(&path, &name, &protein)?;
        return Ok(Executed {
            response: ViewerResponse::Ok,
            opened: Vec::new(),
            opened_alignments: Vec::new(),
        });
    }
    let new_vid = ws.new_buffer_as(name, protein, Topology::Linear, Molecule::Protein);
    Ok(Executed {
        response: ViewerResponse::Ok,
        opened: vec![new_vid],
        opened_alignments: Vec::new(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Target, ViewerRequest};

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<Executed, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req)
    }

    fn protein_ws(seq: &str) -> Workspace {
        let mut ws = Workspace::default();
        ws.new_buffer_as(
            "prot".into(),
            seq.as_bytes().to_vec(),
            Topology::Linear,
            Molecule::Protein,
        );
        ws
    }

    fn rt(table: &str, pick: &str) -> ViewerRequest {
        ViewerRequest::ReverseTranslate {
            table: table.into(),
            pick: pick.into(),
            start: None,
            end: None,
            add_stop: false,
            name: None,
            out: None,
            gc_target: None,
            avoid_sites: None,
            avoid_list: None,
            avoid_repeats: None,
            target: Target::active(),
        }
    }

    fn text_of(ws: &Workspace, vid: ViewId) -> (Vec<u8>, Molecule) {
        let view = ws.view(vid).unwrap();
        let arc = ws.buffers.get(view.buffer_id).unwrap();
        let b = arc.read().unwrap();
        (b.text.clone(), b.molecule)
    }

    #[test]
    fn the_listing_has_the_six_shipped_tables() {
        let ws = Workspace::default();
        let ViewerResponse::CodonTables { count, tables } = info(&ws) else {
            panic!()
        };
        assert_eq!(count, 6);
        assert!(tables.iter().all(|t| t.builtin && t.taxon.is_some()));
        for key in ["human", "mouse", "rat", "cho", "ecoli", "nbenthamiana"] {
            assert!(tables.iter().any(|t| t.key == key), "{key}");
        }
        // Found by name, by case, by species name and by a shipped taxon ID, offline.
        assert_eq!(find(&ws, "Human").unwrap().key, "human");
        assert_eq!(find(&ws, "10090").unwrap().key, "mouse");
        assert!(find(&ws, "not a table").is_err());
    }

    #[test]
    fn a_protein_becomes_a_dna_document_with_a_cds_and_its_features() {
        let mut ws = protein_ws("MKLWRAAA");
        // A protein feature over residues 2..5 (0-based).
        let vid = ws.active_view.unwrap();
        let bid = ws.view(vid).unwrap().buffer_id;
        ws.buffers.annotations_mut(bid).unwrap().add(Feature {
            id: Default::default(),
            location: Location::simple(2..5),
            raw_kind: "domain".into(),
            label: "dom".into(),
            strand: Strand::Forward,
            qualifiers: Default::default(),
            lineage: None,
        });
        let exec = run(&mut ws, rt("human", "most")).unwrap();
        let new = exec.opened[0];
        let (dna, mol) = text_of(&ws, new);
        assert_eq!(mol, Molecule::Dna);
        assert_eq!(
            String::from_utf8(dna.clone()).unwrap(),
            "ATGAAGCTGTGGAGAGCCGCCGCC"
        );
        let nb = ws.view(new).unwrap().buffer_id;
        let kinds: Vec<(String, std::ops::Range<usize>)> = ws
            .buffers
            .annotations(nb)
            .unwrap()
            .iter()
            .map(|f| (f.raw_kind.clone(), f.location.bounds(dna.len())))
            .collect();
        assert!(kinds.contains(&("CDS".to_string(), 0..24)), "{kinds:?}");
        assert!(kinds.contains(&("domain".to_string(), 6..15)), "{kinds:?}");
    }

    #[test]
    fn a_range_a_stop_a_fasta_file_and_the_refusals() {
        let mut ws = protein_ws("MKLWRAAA");
        let prot = ws.active_view.unwrap();
        let mut req = rt("ecoli", "least");
        if let ViewerRequest::ReverseTranslate {
            start,
            end,
            add_stop,
            ..
        } = &mut req
        {
            *start = Some(1);
            *end = Some(4);
            *add_stop = true;
        }
        let exec = run(&mut ws, req).unwrap();
        let (dna, _) = text_of(&ws, exec.opened[0]);
        assert_eq!(dna.len(), 12, "three residues and a stop");
        assert_eq!(
            dna.chunks(3)
                .map(|c| seqforge_bio::codon_aa(c).unwrap())
                .collect::<Vec<_>>(),
            b"KLW*"
        );

        // The new DNA document took the focus; go back to the protein.
        ws.focus_view(prot);
        let dir = std::env::temp_dir().join(format!("seqforge-codon-{}", std::process::id()));
        let out = dir.join("x.fasta");
        let mut to_file = rt("human", "random");
        if let ViewerRequest::ReverseTranslate { out: o, name, .. } = &mut to_file {
            *o = Some(out.clone());
            *name = Some("mine".into());
        }
        let n_views = ws.views.len();
        run(&mut ws, to_file).unwrap();
        assert_eq!(ws.views.len(), n_views, "a file, not a document");
        let text = std::fs::read_to_string(&out).unwrap();
        assert!(text.starts_with(">mine\n") && text.len() > 20);
        let _ = std::fs::remove_dir_all(&dir);

        // Bad choices say why; a DNA document is refused.
        assert!(
            run(&mut ws, rt("human", "sometimes"))
                .unwrap_err()
                .to_string()
                .contains("codon choice")
        );
        assert!(run(&mut ws, rt("no-such", "most")).is_err());
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ATGAAA".to_vec(), Topology::Linear);
        assert!(
            run(&mut dna, rt("human", "most"))
                .unwrap_err()
                .to_string()
                .contains("protein")
        );
    }

    #[test]
    fn dna_translates_to_a_protein_document() {
        let mut ws = Workspace::default();
        ws.new_buffer(
            "gene".into(),
            b"ATGAAGCTGTGGTAACCC".to_vec(),
            Topology::Linear,
        );
        let req = |to_stop: bool, strand: &str| ViewerRequest::TranslateToDocument {
            start: None,
            end: None,
            strand: strand.into(),
            frame: 1,
            to_stop,
            name: None,
            out: None,
            target: Target::active(),
        };
        let exec = run(&mut ws, req(false, "+")).unwrap();
        let (p, mol) = text_of(&ws, exec.opened[0]);
        assert_eq!(
            (p.as_slice(), mol),
            (b"MKLW*P".as_slice(), Molecule::Protein)
        );
        let nb = ws.view(exec.opened[0]).unwrap().buffer_id;
        assert_eq!(
            ws.buffers.get(nb).unwrap().read().unwrap().name,
            "gene protein"
        );
        // Back on the DNA, stopping at the stop codon.
        ws.focus_view(ws.views.keys().copied().min().unwrap());
        let exec = run(&mut ws, req(true, "+")).unwrap();
        assert_eq!(text_of(&ws, exec.opened[0]).0, b"MKLW");
        // A protein cannot be translated again.
        ws.focus_view(exec.opened[0]);
        assert!(run(&mut ws, req(false, "+")).is_err());
    }
    fn batch(extra: impl FnOnce(&mut ViewerRequest)) -> ViewerRequest {
        let mut r = ViewerRequest::ReverseTranslateBatch {
            table: "human".into(),
            pick: "most".into(),
            add_stop: false,
            gc_target: None,
            avoid_sites: None,
            avoid_list: None,
            avoid_repeats: None,
            all_open: false,
            dir: None,
            recursive: false,
            out_dir: None,
            format: "gb".into(),
        };
        extra(&mut r);
        r
    }

    fn reversed(e: Executed) -> Vec<seqforge_core::ReverseDocInfo> {
        match e.response {
            ViewerResponse::ReverseTranslated { documents, .. } => documents,
            other => panic!("expected ReverseTranslated, got {other:?}"),
        }
    }

    #[test]
    fn optimizing_one_protein_reports_how_it_went() {
        // Glu then Phe: GAG TTC by usage, no EcoRI site; Glu GAA + Phe TTC would make one,
        // so ask for the least frequent codons and to avoid EcoRI.
        let mut ws = protein_ws("EFEF");
        let mut r = rt("human", "least");
        if let ViewerRequest::ReverseTranslate { avoid_sites, .. } = &mut r {
            *avoid_sites = Some("EcoRI".into());
        }
        let exec = run(&mut ws, r).unwrap();
        let docs = reversed(Executed { opened: Vec::new(), ..exec });
        assert_eq!(docs.len(), 1);
        assert_eq!(docs[0].sites_after, 0);
        assert!(docs[0].opened);
    }

    #[test]
    fn a_batch_over_the_open_proteins_makes_a_dna_document_for_each() {
        let mut ws = protein_ws("MKLW");
        ws.new_buffer_as("p2".into(), b"MAAA".to_vec(), Topology::Linear, Molecule::Protein);
        ws.new_buffer("dna".into(), b"ATGAAA".to_vec(), Topology::Linear);
        let n = ws.views.len();
        let exec = run(&mut ws, batch(|r| {
            if let ViewerRequest::ReverseTranslateBatch { all_open, .. } = r {
                *all_open = true;
            }
        }))
        .unwrap();
        assert_eq!(exec.opened.len(), 2, "one new document per protein");
        assert_eq!(ws.views.len(), n + 2);
        let docs = reversed(exec);
        assert_eq!(docs.iter().filter(|d| d.opened).count(), 2);
        assert!(docs.iter().any(|d| d.problem.as_deref().is_some_and(|m| m.contains("not a protein"))));
    }

    #[test]
    fn a_batch_over_a_folder_writes_a_dna_file_for_each_protein() {
        let base = std::env::temp_dir().join(format!("sf-rtbatch-{}", std::process::id()));
        let (dir, out) = (base.join("in"), base.join("out"));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("a.fasta"), ">a
MKLWRAAA
").unwrap();
        std::fs::write(dir.join("b.fasta"), ">b
MAAAEF
").unwrap();
        let mut ws = Workspace::default();
        let exec = run(&mut ws, batch(|r| {
            if let ViewerRequest::ReverseTranslateBatch { dir: d, out_dir, format, .. } = r {
                *d = Some(dir.clone());
                *out_dir = Some(out.clone());
                *format = "fasta".into();
            }
        }))
        .unwrap();
        assert!(exec.opened.is_empty());
        let docs = reversed(exec);
        assert_eq!(docs.len(), 2, "{docs:?}");
        let a = std::fs::read_to_string(out.join("a.fasta")).unwrap();
        assert!(a.starts_with(">a") && a.len() > 24, "{a}");
        // the output folder may not be the folder being translated
        let same = run(&mut ws, batch(|r| {
            if let ViewerRequest::ReverseTranslateBatch { dir: d, out_dir, .. } = r {
                *d = Some(dir.clone());
                *out_dir = Some(dir.clone());
            }
        }));
        assert!(same.is_err());
        let _ = std::fs::remove_dir_all(&base);
    }
}
