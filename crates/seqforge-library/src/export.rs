//! The degenerate export: one sequence carrying IUPAC ambiguity codes at the varied codons,
//! written as a `.sfdna` file (SeqForge's native nucleotide format, a JSON file that already
//! holds any letters in a sequence and per-feature qualifiers).
//!
//! The file holds the degenerate sequence, with a feature on every degenerate codon (target
//! residues, chosen codon, off-target residues, stop fraction and diversity as qualifiers) and a
//! provenance feature that also carries the parental sequence as a linked reference. (SeqForge
//! opens one sequence per file, so the reference is not a second record.)

use std::collections::BTreeMap;
use std::path::Path;

use seqforge_core::{Feature, FeatureId, Location, Molecule, Span, Strand, Topology};

use crate::plan::DegeneratePlan;
use crate::report::now_iso;
use crate::template::Template;
use crate::{LibError, VERSION};

fn q(map: &mut BTreeMap<String, Option<String>>, k: &str, v: impl Into<String>) {
    map.insert(k.to_string(), Some(v.into()));
}

fn residues(v: &[u8]) -> String {
    String::from_utf8_lossy(v).into_owned()
}

/// The features of the degenerate record.
pub fn features(plan: &DegeneratePlan, template: &Template, seed: u64) -> Vec<Feature> {
    let mut out = Vec::new();
    let mut prov = BTreeMap::new();
    q(&mut prov, "note", "Degenerate library built by the SeqForge Library Generator");
    q(&mut prov, "library_type", plan.library_type.word());
    q(&mut prov, "template_name", &template.name);
    q(&mut prov, "template_sha256", template.sha256());
    q(&mut prov, "template_alphabet", template.alphabet.word());
    q(&mut prov, "reading_frame", template.frame.label());
    q(&mut prov, "wizard_version", VERSION);
    q(&mut prov, "built", now_iso());
    q(&mut prov, "random_seed", seed.to_string());
    q(&mut prov, "parental_sequence", String::from_utf8_lossy(&plan.parent));
    q(&mut prov, "nucleotide_diversity", plan.nucleotide_diversity().to_string());
    q(&mut prov, "protein_diversity", plan.protein_diversity().to_string());
    out.push(Feature {
        id: FeatureId::default(),
        location: Location::Simple { span: Span::new(0, plan.sequence.len()), before: false, after: false },
        raw_kind: "misc_feature".into(),
        label: format!("{} library", plan.library_type.word()),
        strand: Strand::Forward,
        qualifiers: prov,
        lineage: None,
    });
    for p in &plan.positions {
        let mut ql = BTreeMap::new();
        let code = p.choice.primary().to_string();
        q(&mut ql, "note", format!("{code} at {}{}: encodes {}", p.site.wt as char, p.site.name(), residues(&p.candidate.encoded)));
        q(&mut ql, "wild_type", (p.site.wt as char).to_string());
        q(&mut ql, "position", (p.site.pos + 1).to_string());
        for (scheme, label) in &p.site.numbering {
            q(&mut ql, &format!("numbering_{}", scheme.to_ascii_lowercase()), label.clone());
        }
        q(&mut ql, "target_residues", residues(&p.targets));
        q(&mut ql, "chosen_codon", code.clone());
        q(&mut ql, "encodes", residues(&p.candidate.encoded));
        q(&mut ql, "off_target_residues", residues(&p.off_target));
        q(&mut ql, "stop_fraction", format!("{:.4}", p.stop_fraction));
        q(&mut ql, "codons", p.n_codons.to_string());
        q(&mut ql, "diversity", p.actual_residues.to_string());
        out.push(Feature {
            id: FeatureId::default(),
            location: Location::Simple { span: Span::from_range(p.nt.clone()), before: false, after: false },
            raw_kind: "misc_feature".into(),
            label: format!("{code} {}{}", p.site.wt as char, p.site.name()),
            strand: Strand::Forward,
            qualifiers: ql,
            lineage: None,
        });
    }
    out
}

/// Write the degenerate library to `path` (a `.sfdna` file).
pub fn write_degenerate(plan: &DegeneratePlan, template: &Template, seed: u64, path: &Path) -> Result<(), LibError> {
    let name = if template.name.is_empty() { "library".to_string() } else { template.name.clone() };
    let degenerate_json = serde_json::json!({
        "name": format!("{name} ({} library)", plan.library_type.word()),
        "molecule": serde_json::to_value(Molecule::Dna).map_err(|e| LibError(e.to_string()))?,
        "topology": serde_json::to_value(Topology::Linear).map_err(|e| LibError(e.to_string()))?,
        "sequence": String::from_utf8_lossy(&plan.sequence),
        "features": serde_json::to_value(features(plan, template, seed)).map_err(|e| LibError(e.to_string()))?,
    });
    let mut degenerate_json = degenerate_json;
    degenerate_json["format"] = "sfdna".into();
    degenerate_json["version"] = 1.into();
    // One sequence per file (that is what SeqForge opens): the parental sequence rides along as a
    // qualifier of the provenance feature, so it is never separated from the library.
    let file = degenerate_json;
    let text = serde_json::to_string_pretty(&file).map_err(|e| LibError(e.to_string()))?;
    std::fs::write(path, text)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::plan::{OutputMode, Spec, resolve_degenerate};
    use crate::revtrans::test_table;
    use crate::sites::{LibraryType, Site};
    use crate::template::Frame;

    #[test]
    fn sfdna_round_trips_iupac_and_position_metadata() {
        let t = Template::nucleotide("VHtest", b"ATGGCTAGCACCGGCAAAG", Frame::Plus(1)).unwrap();
        let mut s = Spec::new(LibraryType::Saturation, test_table());
        assert_eq!(s.output, OutputMode::Degenerate);
        s.sites = vec![Site::saturation(1, b'A', None), Site::saturation(2, b'S', Some("NDT"))];
        let plan = resolve_degenerate(&t, &s, &Default::default()).unwrap();
        let dir = std::env::temp_dir().join(format!("sflib_sfdna_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join("lib.sfdna");
        write_degenerate(&plan, &t, 42, &path).unwrap();
        // The app's own reader opens it.
        let doc = seqforge_bio::load(&path).unwrap();
        assert_eq!(doc.sequence, b"ATGNNKNDTACCGGCAAAG".to_vec()); // extended IUPAC codes survive
        let f: Vec<_> = doc.features.iter().filter(|f| f.qualifiers.contains_key("chosen_codon")).collect();
        assert_eq!(f.len(), 2);
        assert_eq!(f[0].qualifiers["chosen_codon"].as_deref(), Some("NNK"));
        assert_eq!(f[1].qualifiers["chosen_codon"].as_deref(), Some("NDT"));
        assert_eq!(f[0].location.bounds(doc.sequence.len()).start, 3);
        let prov = doc.features.iter().find(|f| f.qualifiers.contains_key("template_sha256")).unwrap();
        assert_eq!(prov.qualifiers["template_sha256"].as_deref(), Some(t.sha256().as_str()));
        assert_eq!(prov.qualifiers["random_seed"].as_deref(), Some("42"));
        assert_eq!(prov.qualifiers["parental_sequence"].as_deref(), Some(String::from_utf8_lossy(&t.coding).as_ref())); // the parent
        std::fs::remove_dir_all(dir).ok();
    }
}
