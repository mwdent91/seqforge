//! The statistics sidecar: `<name>_stats.json` (machine-readable, a stable versioned schema)
//! and `<name>_stats.txt` (for people), written next to every library.

use std::path::{Path, PathBuf};

use serde::Serialize;

use crate::build::{BuildOutcome, HeaderScheme, OutputOptions};
use crate::plan::{DegeneratePlan, FullPlan, OutputMode, Spec};
use crate::sites::LibraryType;
use crate::stats::{SaturationStats, WtFreq};
use crate::template::Template;
use crate::{Count, LibError, VERSION};

/// The JSON schema this writes. Bump on any breaking change.
pub const SCHEMA_VERSION: u32 = 1;

/// The current time as `YYYY-MM-DDTHH:MM:SSZ` (UTC).
pub fn now_iso() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map_or(0, |d| d.as_secs() as i64);
    iso_of(secs)
}

fn iso_of(secs: i64) -> String {
    let days = secs.div_euclid(86_400);
    let rem = secs.rem_euclid(86_400);
    // Civil-from-days (Howard Hinnant).
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    format!("{y:04}-{m:02}-{d:02}T{:02}:{:02}:{:02}Z", rem / 3600, (rem % 3600) / 60, rem % 60)
}

/// A count written as a decimal string (it can exceed what JSON numbers hold exactly).
fn big(c: Count) -> String {
    c.to_string()
}

#[derive(Debug, Clone, Serialize)]
pub struct TemplateBlock {
    pub name: String,
    pub length: usize,
    pub alphabet: String,
    pub frame: String,
    pub sha256: String,
    pub residues: usize,
}

#[derive(Debug, Clone, Serialize)]
pub struct LibraryBlock {
    pub library_type: String,
    pub shape: String,
    pub output_mode: String,
    pub include_parent: bool,
    pub default_scheme: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct PositionRow {
    /// 1-based residue index.
    pub position: usize,
    pub numbering: Vec<String>,
    pub wild_type: String,
    /// The residues (point mutation) or the scheme (saturation) the user chose.
    pub variants_or_scheme: String,
    pub codon: Option<String>,
    pub covers: Option<String>,
    pub off_target: Option<String>,
    pub stop_percent: Option<f64>,
    pub intended_diversity: Option<String>,
    pub actual_diversity: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct DiversityBlock {
    pub protein_intended: Option<String>,
    pub protein_actual: Option<String>,
    pub nucleotide: Option<String>,
    pub sequence_count: String,
    pub output_bytes: Option<String>,
}

#[derive(Debug, Clone, Serialize)]
pub struct SaturationBlock {
    pub wt_base_frequency: String,
    pub amber_suppression: bool,
    pub mean_substitutions: f64,
    pub sd_substitutions: f64,
    /// P(k substitutions), index = k.
    pub substitution_distribution: Vec<f64>,
    pub stop_free_fraction: f64,
    pub parental_fraction: f64,
    /// Residue frequencies at the first site.
    pub residue_coverage: Vec<(String, f64)>,
    pub coverage_depth: f64,
    pub clones_for_depth: f64,
    pub achievable_mean_range: (f64, f64),
}

#[derive(Debug, Clone, Serialize)]
pub struct CodonBlock {
    pub reverse_translation_scheme: String,
    pub host_codon_table: String,
    pub minimum_usage_cutoff: Option<f64>,
}

#[derive(Debug, Clone, Serialize)]
pub struct EnzymeRow {
    pub enzyme: String,
    pub position: usize,
    pub detail: String,
}

#[derive(Debug, Clone, Serialize, Default)]
pub struct EnzymeBlock {
    pub avoided: Vec<String>,
    pub sites_repaired: usize,
    pub unresolvable: Vec<EnzymeRow>,
    pub unresolvable_junction_total: u64,
    pub pre_existing_in_template: Vec<EnzymeRow>,
    /// Degenerate output: sites that could arise in some library members.
    pub possible_in_degenerate_library: Vec<EnzymeRow>,
}

#[derive(Debug, Clone, Serialize)]
pub struct BuildBlock {
    pub seconds: f64,
    pub records_written: String,
    pub cancelled: bool,
    pub partial_file_kept: bool,
    pub header_scheme: String,
    pub wrap: usize,
    pub gzip: bool,
}

#[derive(Debug, Clone, Serialize)]
pub struct Report {
    pub schema: String,
    pub schema_version: u32,
    pub seqforge_library_version: String,
    pub date: String,
    pub random_seed: u64,
    pub template: TemplateBlock,
    pub library: LibraryBlock,
    pub positions: Vec<PositionRow>,
    pub diversity: DiversityBlock,
    pub saturation: Option<SaturationBlock>,
    pub codon: CodonBlock,
    pub enzymes: EnzymeBlock,
    pub build: Option<BuildBlock>,
    pub output_file: Option<String>,
}

fn template_block(t: &Template) -> TemplateBlock {
    TemplateBlock {
        name: t.name.clone(),
        length: t.source.len(),
        alphabet: t.alphabet.word().into(),
        frame: if t.alphabet == crate::template::Alphabet::Protein { "n/a".into() } else { t.frame.label() },
        sha256: t.sha256(),
        residues: t.n_residues(),
    }
}

fn wt_text(w: WtFreq) -> String {
    match w {
        WtFreq::Uniform => "uniform (1/m per allowed base)".into(),
        WtFreq::Fixed(f) => format!("{f:.4}"),
    }
}

fn codon_block(spec: &Spec) -> CodonBlock {
    CodonBlock {
        reverse_translation_scheme: spec.scheme.label(),
        host_codon_table: format!("{} ({})", spec.host.name, spec.host.key),
        minimum_usage_cutoff: match spec.scheme {
            crate::revtrans::Scheme::WeightedMin(c) => Some(c),
            _ => None,
        },
    }
}

fn sat_block(s: &SaturationStats, spec: &Spec) -> SaturationBlock {
    SaturationBlock {
        wt_base_frequency: wt_text(spec.wt_freq),
        amber_suppression: spec.amber,
        mean_substitutions: s.mean,
        sd_substitutions: s.sd,
        substitution_distribution: s.distribution.clone(),
        stop_free_fraction: s.stop_free,
        parental_fraction: s.parental,
        residue_coverage: s.coverage.iter().map(|(a, p)| ((*a as char).to_string(), *p)).collect(),
        coverage_depth: s.depth,
        clones_for_depth: s.clones_for_depth,
        achievable_mean_range: s.achievable,
    }
}

fn site_text(spec: &Spec, site: &crate::sites::Site) -> String {
    match spec.library_type {
        LibraryType::Point => {
            let v = String::from_utf8_lossy(&site.choices()).into_owned();
            v
        }
        LibraryType::Saturation => spec.scheme_of(site).to_string(),
    }
}

fn header(spec: &Spec, template: &Template, mode: OutputMode, seed: u64) -> Report {
    Report {
        schema: "seqforge.library.stats".into(),
        schema_version: SCHEMA_VERSION,
        seqforge_library_version: VERSION.into(),
        date: now_iso(),
        random_seed: seed,
        template: template_block(template),
        library: LibraryBlock {
            library_type: spec.library_type.word().into(),
            shape: spec.effective_shape().word().into(),
            output_mode: match mode {
                OutputMode::Degenerate => "degenerate".into(),
                OutputMode::Full => "full".into(),
            },
            include_parent: spec.include_parent,
            default_scheme: (spec.library_type == LibraryType::Saturation).then(|| spec.default_scheme.clone()),
        },
        positions: Vec::new(),
        diversity: DiversityBlock { protein_intended: None, protein_actual: None, nucleotide: None, sequence_count: "0".into(), output_bytes: None },
        saturation: None,
        codon: codon_block(spec),
        enzymes: EnzymeBlock::default(),
        build: None,
        output_file: None,
    }
}

/// The report of a degenerate library.
pub fn degenerate_report(spec: &Spec, template: &Template, plan: &DegeneratePlan, sat: Option<&SaturationStats>, out: Option<&Path>) -> Report {
    let mut r = header(spec, template, OutputMode::Degenerate, spec.seed);
    r.positions = plan
        .positions
        .iter()
        .map(|p| PositionRow {
            position: p.site.pos + 1,
            numbering: p.site.numbering.iter().map(|(s, l)| format!("{s} {l}")).collect(),
            wild_type: (p.site.wt as char).to_string(),
            variants_or_scheme: site_text(spec, &p.site),
            codon: Some(p.choice.primary().to_string()),
            covers: Some(String::from_utf8_lossy(&p.candidate.encoded).into_owned()),
            off_target: Some(String::from_utf8_lossy(&p.off_target).into_owned()),
            stop_percent: Some(p.stop_fraction * 100.0),
            intended_diversity: Some(p.targets.len().to_string()),
            actual_diversity: Some(p.actual_residues.to_string()),
        })
        .collect();
    r.diversity = DiversityBlock {
        protein_intended: Some(big(plan.intended_diversity())),
        protein_actual: Some(big(plan.protein_diversity())),
        nucleotide: Some(big(plan.nucleotide_diversity())),
        sequence_count: "1".into(),
        output_bytes: out.and_then(|p| std::fs::metadata(p).ok()).map(|m| m.len().to_string()),
    };
    r.saturation = sat.map(|s| sat_block(s, spec));
    r.enzymes = EnzymeBlock {
        avoided: plan.avoided.clone(),
        possible_in_degenerate_library: plan
            .possible_sites
            .iter()
            .map(|h| EnzymeRow { enzyme: h.enzyme.clone(), position: h.start, detail: format!("could arise in some members (base {}{})", h.start, if h.reverse { ", reverse strand" } else { "" }) })
            .collect(),
        ..Default::default()
    };
    r.output_file = out.map(|p| p.display().to_string());
    r
}

/// The report of a full library.
pub fn full_report(spec: &Spec, template: &Template, plan: &FullPlan, sat: Option<&SaturationStats>, o: &OutputOptions, outcome: Option<&BuildOutcome>) -> Report {
    let mut r = header(spec, template, OutputMode::Full, spec.seed);
    r.positions = plan
        .positions
        .iter()
        .map(|p| PositionRow {
            position: p.site.pos + 1,
            numbering: p.site.numbering.iter().map(|(s, l)| format!("{s} {l}")).collect(),
            wild_type: (p.site.wt as char).to_string(),
            variants_or_scheme: site_text(spec, &p.site),
            codon: None,
            covers: Some(p.choices.iter().map(|c| c.aa as char).collect()),
            off_target: None,
            stop_percent: None,
            intended_diversity: Some(p.choices.len().to_string()),
            actual_diversity: Some(p.choices.len().to_string()),
        })
        .collect();
    let counts = plan.choice_counts();
    r.diversity = DiversityBlock {
        protein_intended: Some(big(crate::stats::product(&counts))),
        protein_actual: Some(big(crate::stats::product(&counts))),
        nucleotide: Some(big(crate::stats::product(&counts))),
        sequence_count: big(outcome.map_or_else(|| plan.count(), |b| b.records)),
        output_bytes: Some(big(crate::build::exact_size(plan, o))),
    };
    r.saturation = sat.map(|s| sat_block(s, spec));
    let set = &plan.avoid;
    let name_of = |i: usize| set.motifs[i].name.clone();
    let _ = name_of;
    r.enzymes = EnzymeBlock {
        avoided: plan.enzymes.avoided.clone(),
        sites_repaired: plan.enzymes.repaired,
        unresolvable: plan
            .enzymes
            .unresolved
            .iter()
            .chain(outcome.map(|b| b.junction_samples.iter()).into_iter().flatten())
            .map(|u| EnzymeRow { enzyme: u.enzyme.clone(), position: u.position, detail: u.variant.clone() })
            .collect(),
        unresolvable_junction_total: outcome.map_or(0, |b| b.junction_unresolved),
        pre_existing_in_template: plan
            .enzymes
            .pre_existing
            .iter()
            .map(|h| EnzymeRow { enzyme: h.enzyme.clone(), position: h.start, detail: format!("already in the template, base {}{}", h.start, if h.reverse { " (reverse strand)" } else { "" }) })
            .collect(),
        possible_in_degenerate_library: Vec::new(),
    };
    if let Some(b) = outcome {
        r.build = Some(BuildBlock {
            seconds: b.seconds,
            records_written: big(b.records),
            cancelled: b.cancelled,
            partial_file_kept: b.kept_partial,
            header_scheme: o.header.key().into(),
            wrap: o.wrap,
            gzip: o.gzip,
        });
        r.output_file = b.path.as_ref().map(|p| p.display().to_string());
    }
    r
}

impl Report {
    pub fn json(&self) -> Result<String, LibError> {
        serde_json::to_string_pretty(self).map_err(|e| LibError(e.to_string()))
    }

    /// The report for people.
    pub fn text(&self) -> String {
        use std::fmt::Write;
        let mut s = String::new();
        let _ = writeln!(s, "SeqForge Library Generator — statistics");
        let _ = writeln!(s, "=======================================");
        let _ = writeln!(s, "Date:            {}", self.date);
        let _ = writeln!(s, "Version:         seqforge-library {}", self.seqforge_library_version);
        let _ = writeln!(s, "Random seed:     {}", self.random_seed);
        let _ = writeln!(s);
        let t = &self.template;
        let _ = writeln!(s, "Template:        {} ({} {}, {} residues)", t.name, t.length, if t.alphabet == "protein" { "aa" } else { "nt" }, t.residues);
        let _ = writeln!(s, "  alphabet:      {}", t.alphabet);
        let _ = writeln!(s, "  frame:         {}", t.frame);
        let _ = writeln!(s, "  SHA-256:       {}", t.sha256);
        let l = &self.library;
        let _ = writeln!(s, "Library:         {} ({}), {} output", l.library_type, l.shape, l.output_mode);
        if let Some(d) = &l.default_scheme {
            let _ = writeln!(s, "  default scheme: {d}");
        }
        let _ = writeln!(s);
        let _ = writeln!(s, "Positions");
        let _ = writeln!(s, "  pos  numbering        wt  variants/scheme      codon  covers               off-target   stop%");
        for p in &self.positions {
            let _ = writeln!(
                s,
                "  {:<4} {:<16} {:<3} {:<19} {:<6} {:<20} {:<12} {}",
                p.position,
                p.numbering.join(", "),
                p.wild_type,
                p.variants_or_scheme,
                p.codon.as_deref().unwrap_or("-"),
                p.covers.as_deref().unwrap_or("-"),
                p.off_target.as_deref().filter(|x| !x.is_empty()).unwrap_or("-"),
                p.stop_percent.map_or("-".into(), |x| format!("{x:.1}")),
            );
        }
        let _ = writeln!(s);
        let d = &self.diversity;
        let _ = writeln!(s, "Diversity");
        if let Some(x) = &d.protein_intended {
            let _ = writeln!(s, "  protein (intended):   {}", crate::count_words_str(x));
        }
        if let Some(x) = &d.protein_actual {
            let _ = writeln!(s, "  protein (encoded):    {}", crate::count_words_str(x));
        }
        if let Some(x) = &d.nucleotide {
            let _ = writeln!(s, "  nucleotide:           {}", crate::count_words_str(x));
        }
        let _ = writeln!(s, "  sequences written:    {}", crate::count_words_str(&d.sequence_count));
        if let Some(x) = &d.output_bytes {
            let _ = writeln!(s, "  output size (bytes):  {}", crate::count_words_str(x));
        }
        if let Some(x) = &self.saturation {
            let _ = writeln!(s);
            let _ = writeln!(s, "Site saturation");
            let _ = writeln!(s, "  WT base frequency:    {}", x.wt_base_frequency);
            let _ = writeln!(s, "  amber suppression:    {}", if x.amber_suppression { "on (TAG read as Gln)" } else { "off" });
            let _ = writeln!(s, "  mean substitutions:   {:.3} ± {:.3}", x.mean_substitutions, x.sd_substitutions);
            let _ = writeln!(s, "  achievable mean:      {:.3} to {:.3}", x.achievable_mean_range.0, x.achievable_mean_range.1);
            let _ = writeln!(s, "  stop-free clones:     {:.2}%", x.stop_free_fraction * 100.0);
            let _ = writeln!(s, "  parental clones:      {:.4}%", x.parental_fraction * 100.0);
            let _ = writeln!(s, "  clones for {}x depth: {}", x.coverage_depth, crate::count_words(x.clones_for_depth.ceil() as crate::Count));
            let _ = writeln!(s, "  substitutions per clone:");
            for (k, p) in x.substitution_distribution.iter().enumerate() {
                let _ = writeln!(s, "    {k:>2}: {:.4}%", p * 100.0);
            }
            let _ = writeln!(s, "  residue coverage (first site):");
            for (a, p) in &x.residue_coverage {
                let _ = writeln!(s, "    {a}: {:.2}%", p * 100.0);
            }
        }
        let c = &self.codon;
        let _ = writeln!(s);
        let _ = writeln!(s, "Codons");
        let _ = writeln!(s, "  reverse translation:  {}", c.reverse_translation_scheme);
        let _ = writeln!(s, "  host table:           {}", c.host_codon_table);
        if let Some(m) = c.minimum_usage_cutoff {
            let _ = writeln!(s, "  minimum usage:        {:.0}%", m * 100.0);
        }
        let e = &self.enzymes;
        let _ = writeln!(s);
        let _ = writeln!(s, "Enzymes");
        if e.avoided.is_empty() {
            let _ = writeln!(s, "  none avoided");
        } else {
            let _ = writeln!(s, "  avoided:              {}", e.avoided.join(", "));
            let _ = writeln!(s, "  sites repaired:       {}", e.sites_repaired);
            let _ = writeln!(s, "  unresolvable:         {}{}", e.unresolvable.len(), if e.unresolvable_junction_total > e.unresolvable.len() as u64 { format!(" listed ({} junction sites in all)", e.unresolvable_junction_total) } else { String::new() });
            for u in &e.unresolvable {
                let _ = writeln!(s, "    {} at residue {}: {}", u.enzyme, u.position, u.detail);
            }
            let _ = writeln!(s, "  already in template:  {}", e.pre_existing_in_template.len());
            for u in &e.pre_existing_in_template {
                let _ = writeln!(s, "    {}: {}", u.enzyme, u.detail);
            }
            if !e.possible_in_degenerate_library.is_empty() {
                let _ = writeln!(s, "  could arise in some members of the degenerate library:");
                for u in &e.possible_in_degenerate_library {
                    let _ = writeln!(s, "    {}: {}", u.enzyme, u.detail);
                }
            }
        }
        if let Some(b) = &self.build {
            let _ = writeln!(s);
            let _ = writeln!(s, "Build");
            let _ = writeln!(s, "  duration:             {:.1} s", b.seconds);
            let _ = writeln!(s, "  records written:      {}", crate::count_words_str(&b.records_written));
            if b.cancelled {
                let _ = writeln!(s, "  CANCELLED — {} records were written{}", b.records_written, if b.partial_file_kept { "; the partial file was kept" } else { "; the partial file was deleted" });
            }
            let _ = writeln!(s, "  headers:              {}  wrap {}{}", b.header_scheme, b.wrap, if b.gzip { "  (gzip)" } else { "" });
        }
        if let Some(f) = &self.output_file {
            let _ = writeln!(s);
            let _ = writeln!(s, "Library file: {f}");
        }
        s
    }
}

/// Where the sidecar files of a library go: `<name>_stats.txt` and `<name>_stats.json` in the
/// library's folder.
pub fn stats_paths(library: &Path) -> (PathBuf, PathBuf) {
    let s = library.to_string_lossy();
    let stem = [".fasta.gz", ".partial.fasta.gz", ".partial.fasta", ".fasta", ".sfdna"]
        .iter()
        .find_map(|e| s.strip_suffix(e))
        .unwrap_or(&s)
        .to_string();
    (PathBuf::from(format!("{stem}_stats.txt")), PathBuf::from(format!("{stem}_stats.json")))
}

/// Write both statistics files. Returns their paths.
pub fn write(report: &Report, library: &Path) -> Result<(PathBuf, PathBuf), LibError> {
    let (txt, json) = stats_paths(library);
    std::fs::write(&txt, report.text())?;
    std::fs::write(&json, report.json()?)?;
    Ok((txt, json))
}

/// The header scheme from its key (for reading a saved choice back).
pub fn header_from_key(k: &str) -> Option<HeaderScheme> {
    HeaderScheme::ALL.into_iter().find(|h| h.key() == k)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn iso_dates() {
        assert_eq!(iso_of(0), "1970-01-01T00:00:00Z");
        assert_eq!(iso_of(951_782_400), "2000-02-29T00:00:00Z");
        assert_eq!(iso_of(1_700_000_000), "2023-11-14T22:13:20Z");
    }

    #[test]
    fn stats_paths_replace_the_library_extension() {
        let (t, j) = stats_paths(Path::new("out/lib.fasta"));
        assert_eq!(t, PathBuf::from("out/lib_stats.txt"));
        assert_eq!(j, PathBuf::from("out/lib_stats.json"));
        assert_eq!(stats_paths(Path::new("lib.fasta.gz")).1, PathBuf::from("lib_stats.json"));
        assert_eq!(stats_paths(Path::new("lib.sfdna")).0, PathBuf::from("lib_stats.txt"));
        assert_eq!(stats_paths(Path::new("lib.partial.fasta")).0, PathBuf::from("lib_stats.txt"));
    }

    #[test]
    fn header_keys_round_trip() {
        for h in HeaderScheme::ALL {
            assert_eq!(header_from_key(h.key()), Some(h));
        }
    }
}
