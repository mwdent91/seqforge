//! `protein-properties`: the properties of a protein document, whole and for a
//! stretch of it. The arithmetic is `seqforge_bio::protein_properties`; this module
//! reads the document, checks the range, and shapes the response (and the TSV file).

use std::path::Path;

use seqforge_bio::{PropsOptions, ProteinProps};
use seqforge_core::{
    AminoAcidCount, DispatchError, ProteinPropsInfo, ViewId, ViewerResponse,
};

use crate::workspace::Workspace;

fn invalid(msg: impl Into<String>) -> DispatchError {
    DispatchError::InvalidInput(msg.into())
}

/// The response shape of `props`.
fn info_of(p: &ProteinProps) -> ProteinPropsInfo {
    ProteinPropsInfo {
        length: p.length,
        unknown: p.unknown,
        weight: p.weight,
        ext_reduced: p.ext_reduced,
        ext_oxidised: p.ext_oxidised,
        abs_reduced: p.abs_reduced,
        abs_oxidised: p.abs_oxidised,
        pi: p.pi,
        charge: p.charge,
        ph: p.ph,
        scale: p.scale.clone(),
        aliphatic_index: p.aliphatic_index,
        instability_index: p.instability_index,
        gravy: p.gravy,
        composition: seqforge_bio::STANDARD_AMINO_ACIDS
            .iter()
            .enumerate()
            .map(|(i, &aa)| AminoAcidCount {
                aa: aa as char,
                three: seqforge_bio::amino_acid_three_letter(aa).to_string(),
                name: seqforge_bio::amino_acid_name(aa).to_string(),
                count: p.composition[i],
                percent: p.percent(i),
            })
            .collect(),
    }
}

/// The properties and composition as a tab-separated table (what `--out` writes and the
/// Properties tab copies): a `whole` column and, when
/// a stretch was asked for, a `selection` column.
pub fn tsv(whole: &ProteinPropsInfo, selection: Option<&ProteinPropsInfo>) -> String {
    let mut out = String::from("property\twhole");
    if selection.is_some() {
        out.push_str("\tselection");
    }
    out.push('\n');
    let mut row = |name: &str, f: &dyn Fn(&ProteinPropsInfo) -> String| {
        out.push_str(name);
        out.push('\t');
        out.push_str(&f(whole));
        if let Some(s) = selection {
            out.push('\t');
            out.push_str(&f(s));
        }
        out.push('\n');
    };
    row("length (aa)", &|p| p.length.to_string());
    row("molecular weight (Da)", &|p| format!("{:.2}", p.weight));
    row("extinction coefficient, reduced (M-1 cm-1)", &|p| p.ext_reduced.to_string());
    row("extinction coefficient, disulfide-bonded (M-1 cm-1)", &|p| p.ext_oxidised.to_string());
    row("absorbance 0.1%, reduced", &|p| format!("{:.2}", p.abs_reduced));
    row("absorbance 0.1%, disulfide-bonded", &|p| format!("{:.2}", p.abs_oxidised));
    row("isoelectric point", &|p| format!("{:.2}", p.pi));
    row(&format!("charge at pH {}", whole.ph), &|p| format!("{:.2}", p.charge));
    row("aliphatic index", &|p| format!("{:.2}", p.aliphatic_index));
    row("instability index", &|p| format!("{:.2}", p.instability_index));
    row("GRAVY", &|p| format!("{:.3}", p.gravy));
    for (i, aa) in whole.composition.iter().enumerate() {
        row(&format!("{} {} count", aa.aa, aa.three), &|p| p.composition[i].count.to_string());
        row(&format!("{} {} percent", aa.aa, aa.three), &|p| format!("{:.2}", p.composition[i].percent));
    }
    out
}

/// The properties of `text` (a protein, one-letter codes) and, when `start` or `end` is
/// given, of that stretch. Shared by the `protein-properties` verb and the inspector's
/// Properties tab, so they cannot differ.
pub fn compute(
    text: &[u8],
    start: Option<usize>,
    end: Option<usize>,
    scale: Option<&str>,
    ph: Option<f64>,
    monoisotopic: bool,
) -> Result<(ProteinPropsInfo, Option<ProteinPropsInfo>), DispatchError> {
    let mut opts = PropsOptions {
        monoisotopic,
        ..PropsOptions::default()
    };
    if let Some(s) = scale {
        opts.scale = s.to_string();
    }
    if let Some(p) = ph {
        opts.ph = p;
    }
    let whole = seqforge_bio::protein_properties(text, &opts).map_err(invalid)?;
    let selection = if start.is_some() || end.is_some() {
        let (s, e) = (start.unwrap_or(0), end.unwrap_or(text.len()));
        if s >= e || e > text.len() {
            return Err(invalid(format!(
                "range {s}..{e} is not inside a protein of {} residues (end exclusive)",
                text.len()
            )));
        }
        Some(seqforge_bio::protein_properties(&text[s..e], &opts).map_err(invalid)?)
    } else {
        None
    };
    Ok((info_of(&whole), selection.as_ref().map(info_of)))
}

/// `protein-properties`.
#[allow(clippy::too_many_arguments)]
pub fn properties(
    ws: &mut Workspace,
    vid: ViewId,
    start: Option<usize>,
    end: Option<usize>,
    scale: Option<String>,
    ph: Option<f64>,
    monoisotopic: bool,
    out: Option<&Path>,
) -> Result<ViewerResponse, DispatchError> {
    let (text, protein) = {
        let view = ws.view(vid).ok_or(DispatchError::ViewNotFound(vid))?;
        let arc = ws
            .buffers
            .get(view.buffer_id)
            .ok_or(DispatchError::ViewNotFound(vid))?;
        let buf = arc.read().map_err(|_| DispatchError::PoisonedLock)?;
        (buf.text.clone(), buf.molecule.is_protein())
    };
    if !protein {
        return Err(invalid(
            "protein-properties works on a protein; this document is DNA",
        ));
    }
    let (whole, selection) = compute(&text, start, end, scale.as_deref(), ph, monoisotopic)?;
    if let Some(path) = out {
        if let Some(dir) = path.parent().filter(|d| !d.as_os_str().is_empty()) {
            std::fs::create_dir_all(dir).map_err(|e| invalid(format!("{}: {e}", dir.display())))?;
        }
        std::fs::write(path, tsv(&whole, selection.as_ref()))
            .map_err(|e| invalid(format!("{}: {e}", path.display())))?;
    }
    Ok(ViewerResponse::ProteinProperties {
        whole,
        selection,
        scales: seqforge_bio::pk_scale_names()
            .into_iter()
            .map(str::to_string)
            .collect(),
        written: out.map(|p| p.display().to_string()),
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bio, NullHost, execute};
    use seqforge_core::{Molecule, Target, Topology, ViewerRequest};

    fn run(ws: &mut Workspace, req: ViewerRequest) -> Result<ViewerResponse, DispatchError> {
        execute(ws, &mut NullHost::default(), &Bio, req).map(|e| e.response)
    }

    fn req(start: Option<usize>, end: Option<usize>) -> ViewerRequest {
        ViewerRequest::ProteinProperties {
            start,
            end,
            scale: None,
            ph: None,
            monoisotopic: false,
            out: None,
            target: Target::active(),
        }
    }

    fn protein(ws: &mut Workspace, seq: &str) {
        ws.new_buffer_as(
            "p".into(),
            seq.as_bytes().to_vec(),
            Topology::Linear,
            Molecule::Protein,
        );
    }

    #[test]
    fn the_whole_protein_and_a_selection_are_reported() {
        let mut ws = Workspace::default();
        protein(&mut ws, "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ");
        let ViewerResponse::ProteinProperties { whole, selection, scales, .. } =
            run(&mut ws, req(Some(0), Some(10))).unwrap()
        else {
            panic!()
        };
        assert_eq!(whole.length, 33);
        assert_eq!(selection.as_ref().unwrap().length, 10);
        assert_eq!(whole.scale, "Bjellqvist");
        assert_eq!(whole.composition.len(), 20);
        assert_eq!(whole.composition[0].aa, 'A');
        assert!(scales.contains(&"EMBOSS".to_string()));
        // Without a range there is no selection set.
        let ViewerResponse::ProteinProperties { selection, .. } =
            run(&mut ws, req(None, None)).unwrap()
        else {
            panic!()
        };
        assert!(selection.is_none());
    }

    #[test]
    fn options_and_errors() {
        let mut ws = Workspace::default();
        protein(&mut ws, "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ");
        let with = |scale: Option<&str>, ph: Option<f64>| ViewerRequest::ProteinProperties {
            start: None,
            end: None,
            scale: scale.map(str::to_string),
            ph,
            monoisotopic: true,
            out: None,
            target: Target::active(),
        };
        let ViewerResponse::ProteinProperties { whole, .. } =
            run(&mut ws, with(Some("emboss"), Some(8.0))).unwrap()
        else {
            panic!()
        };
        assert_eq!((whole.scale.as_str(), whole.ph), ("EMBOSS", 8.0));
        assert!(run(&mut ws, with(Some("nope"), None)).is_err());
        assert!(run(&mut ws, with(None, Some(15.0))).is_err());
        assert!(run(&mut ws, req(Some(5), Some(5))).is_err());
        assert!(run(&mut ws, req(Some(0), Some(999))).is_err());
        // A DNA document has no protein properties.
        let mut dna = Workspace::default();
        dna.new_buffer("d".into(), b"ACGTACGT".to_vec(), Topology::Linear);
        assert!(run(&mut dna, req(None, None)).is_err());
    }

    #[test]
    fn the_table_is_written_on_request() {
        let mut ws = Workspace::default();
        protein(&mut ws, "MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQ");
        let path = std::env::temp_dir().join(format!("seqforge-props-{}.tsv", std::process::id()));
        let r = ViewerRequest::ProteinProperties {
            start: Some(0),
            end: Some(8),
            scale: None,
            ph: Some(7.4),
            monoisotopic: false,
            out: Some(path.clone()),
            target: Target::active(),
        };
        let ViewerResponse::ProteinProperties { written, .. } = run(&mut ws, r).unwrap() else {
            panic!()
        };
        assert!(written.is_some());
        let text = std::fs::read_to_string(&path).unwrap();
        assert!(text.starts_with("property\twhole\tselection\n"));
        assert!(text.contains("charge at pH 7.4"));
        assert!(text.contains("A Ala count"));
        let _ = std::fs::remove_file(&path);
    }
}
