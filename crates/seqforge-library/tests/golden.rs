//! Golden-file tests: small libraries in every mode, byte-compared with committed output.
//! Regenerate deliberately with `UPDATE_GOLDEN=1 cargo test -p seqforge-library --test golden`
//! and read the diff: a change here changes users' libraries.

use std::collections::BTreeMap;
use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

use seqforge_library::build::{OutputOptions, build};
use seqforge_library::enzymes::{MotifSet, resolve};
use seqforge_library::plan::{OutputMode, Spec, resolve_degenerate, resolve_full};
use seqforge_library::revtrans::Scheme;
use seqforge_library::sites::{LibraryType, Shape, Site};
use seqforge_library::stats::{saturation_stats, WtFreq};
use seqforge_library::template::{Frame, Template};

fn host() -> seqforge_bio::CodonTable {
    seqforge_bio::builtin_codon_tables().into_iter().find(|t| t.key == "human").unwrap()
}

fn golden(name: &str, actual: &str) {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/golden").join(name);
    if std::env::var_os("UPDATE_GOLDEN").is_some() {
        std::fs::write(&path, actual).unwrap();
        return;
    }
    let want = std::fs::read_to_string(&path).unwrap_or_else(|_| panic!("missing golden file {name}; run with UPDATE_GOLDEN=1"));
    assert_eq!(actual.replace("\r\n", "\n"), want.replace("\r\n", "\n"), "golden file {name} differs");
}

/// A 16-codon template (M A S T G K L V Q E E F A R D N).
fn nt_template() -> Template {
    Template::nucleotide("tpl", b"ATGGCTAGCACCGGCAAACTGGTGCAGGAAGAATTCGCTCGCGATAAC", Frame::Plus(1)).unwrap()
}

fn fasta(plan: &seqforge_library::plan::FullPlan, o: &OutputOptions, tag: &str) -> String {
    let path = std::env::temp_dir().join(format!("sflib_golden_{}_{tag}.fasta", std::process::id()));
    let (tx, _rx) = std::sync::mpsc::channel();
    build(plan, o, &path, &tx, &AtomicBool::new(false), &AtomicBool::new(false)).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    std::fs::remove_file(path).ok();
    text
}

fn point_sites() -> Vec<Site> {
    vec![
        Site::point(1, b'A', b"GV", false),
        Site::point(2, b'S', b"TN", true),
        Site::point(4, b'G', b"AS", false),
        Site::point(8, b'Q', b"EK", false),
        Site::point(12, b'A', b"V", true),
    ]
}

#[test]
fn point_library_combinatorial_full() {
    let mut s = Spec::new(LibraryType::Point, host());
    s.output = OutputMode::Full;
    s.scheme = Scheme::Weighted;
    s.seed = 2024;
    s.include_parent = true;
    s.sites = point_sites();
    let p = resolve_full(&nt_template(), &s).unwrap();
    assert_eq!(p.count(), 1 + 2 * 3 * 2 * 2 * 2);
    golden("point5_combinatorial.fasta", &fasta(&p, &OutputOptions::default(), "pc"));
}

#[test]
fn point_library_single_mutant_full() {
    let mut s = Spec::new(LibraryType::Point, host());
    s.output = OutputMode::Full;
    s.shape = Shape::SingleMutant;
    s.include_parent = true;
    s.sites = point_sites();
    let p = resolve_full(&nt_template(), &s).unwrap();
    let o = OutputOptions { header: seqforge_library::build::HeaderScheme::NameIndexMutations, wrap: 0, gzip: false };
    golden("point5_single.fasta", &fasta(&p, &o, "ps"));
}

#[test]
fn point_library_with_enzyme_avoidance_full() {
    let mut s = Spec::new(LibraryType::Point, host());
    s.output = OutputMode::Full;
    s.scheme = Scheme::Random;
    s.seed = 7;
    s.avoid = MotifSet::new(resolve("EcoRI BsaI").motifs);
    s.sites = point_sites();
    let p = resolve_full(&nt_template(), &s).unwrap();
    let text = fasta(&p, &OutputOptions { wrap: 0, ..Default::default() }, "pe");
    // EcoRI (GAATTC) is already in the template (GAA GAA TTC): reported, not changed.
    assert_eq!(p.enzymes.pre_existing.len(), 1);
    golden("point5_enzymes.fasta", &text);
}

#[test]
fn point_library_degenerate() {
    let mut s = Spec::new(LibraryType::Point, host());
    s.sites = point_sites();
    let p = resolve_degenerate(&nt_template(), &s, &BTreeMap::new()).unwrap();
    let mut out = format!("{}\n", String::from_utf8_lossy(&p.sequence));
    for pos in &p.positions {
        out.push_str(&format!(
            "{}{} wanted={} codon={} covers={} off={} stop={:.4} codons={}\n",
            pos.site.wt as char,
            pos.site.pos + 1,
            String::from_utf8_lossy(&pos.targets),
            pos.choice.primary(),
            String::from_utf8_lossy(&pos.candidate.encoded),
            String::from_utf8_lossy(&pos.off_target),
            pos.stop_fraction,
            pos.n_codons
        ));
    }
    golden("point5_degenerate.txt", &out);
}

fn nnk3_sites() -> Vec<Site> {
    vec![Site::saturation(1, b'A', None), Site::saturation(3, b'T', None), Site::saturation(5, b'K', Some("NNS"))]
}

#[test]
fn nnk_library_degenerate_and_statistics() {
    let mut s = Spec::new(LibraryType::Saturation, host());
    s.sites = nnk3_sites();
    let t = nt_template();
    let p = resolve_degenerate(&t, &s, &BTreeMap::new()).unwrap();
    let models = seqforge_library::plan::site_models(&t, &s);
    let st = saturation_stats(&models, WtFreq::Uniform, false, 3.0);
    let mut out = format!("{}\n", String::from_utf8_lossy(&p.sequence));
    out.push_str(&format!("codon diversity {}\nprotein diversity {}\n", p.nucleotide_diversity(), p.protein_diversity()));
    out.push_str(&format!("mean {:.6} sd {:.6}\nstop-free {:.6}\nparental {:.8}\n", st.mean, st.sd, st.stop_free, st.parental));
    for (k, v) in st.distribution.iter().enumerate() {
        out.push_str(&format!("P({k}) = {v:.8}\n"));
    }
    golden("nnk3_degenerate.txt", &out);
}

#[test]
fn nnk_library_full_small() {
    // Two NNS-like sites of the reduced set NDT would be 12^2 = 144 sequences; use NDT.
    let mut s = Spec::new(LibraryType::Saturation, host());
    s.output = OutputMode::Full;
    s.default_scheme = "NDT".into();
    s.sites = vec![Site::saturation(1, b'A', None), Site::saturation(3, b'T', None)];
    let p = resolve_full(&nt_template(), &s).unwrap();
    assert_eq!(p.count(), 144 - 0); // 12 residues at each site, wild type among them or not
    golden("ndt2_full.fasta", &fasta(&p, &OutputOptions { header: seqforge_library::build::HeaderScheme::IndexOnly, ..Default::default() }, "nf"));
}
