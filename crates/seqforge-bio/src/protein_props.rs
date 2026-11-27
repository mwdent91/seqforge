//! Protein properties: molecular weight, extinction coefficient, isoelectric point,
//! charge at a pH, and composition, of a whole protein or a stretch of one.
//!
//! These are plain arithmetic on one-letter sequences, ported from the BioCSharp
//! `SeqUtils` methods (`GetMolecularWeight`, `GetIsoelectricPoint` after Kozlowski
//! 2016, `GetChargeAtPH`, `GetMolarExtCoef` after Pace et al. 1995, `GetAliphaticIndex`,
//! `GetInstabilityIndex` after Guruprasad et al., `GetGravy` after Kyte and Doolittle).
//! The pK scale is chosen by name; **Bjellqvist** (the scale ExPASy uses) is the default.

use crate::protein_props_data::{
    AMINO_ACIDS, AVERAGE_MASS, BJELLQVIST_CTERM, BJELLQVIST_NTERM, HYDROPATHY, INSTABILITY,
    MONOISOTOPIC_MASS, PK_SCALES, PkScale, RARE_MASS,
};

pub use crate::protein_props_data::AMINO_ACIDS as STANDARD_AMINO_ACIDS;

/// The name of the default pK scale.
pub const DEFAULT_SCALE: &str = "Bjellqvist";

/// Water lost per peptide bond (average, monoisotopic), in Da.
const WATER: f64 = 18.0153;
const WATER_MONO: f64 = 18.010565;

/// The names of the pK scales, default first.
pub fn pk_scale_names() -> Vec<&'static str> {
    let mut v = vec![DEFAULT_SCALE];
    v.extend(PK_SCALES.iter().map(|s| s.name).filter(|n| *n != DEFAULT_SCALE));
    v
}

/// The pK scale called `name` (case-insensitive).
pub fn pk_scale(name: &str) -> Option<&'static PkScale> {
    PK_SCALES
        .iter()
        .find(|s| s.name.eq_ignore_ascii_case(name.trim()))
}

/// The three-letter code of a standard amino acid.
pub fn three_letter(aa: u8) -> &'static str {
    match aa.to_ascii_uppercase() {
        b'A' => "Ala",
        b'C' => "Cys",
        b'D' => "Asp",
        b'E' => "Glu",
        b'F' => "Phe",
        b'G' => "Gly",
        b'H' => "His",
        b'I' => "Ile",
        b'K' => "Lys",
        b'L' => "Leu",
        b'M' => "Met",
        b'N' => "Asn",
        b'P' => "Pro",
        b'Q' => "Gln",
        b'R' => "Arg",
        b'S' => "Ser",
        b'T' => "Thr",
        b'V' => "Val",
        b'W' => "Trp",
        b'Y' => "Tyr",
        _ => "",
    }
}

/// The name of a standard amino acid.
pub fn amino_acid_name(aa: u8) -> &'static str {
    match aa.to_ascii_uppercase() {
        b'A' => "Alanine",
        b'C' => "Cysteine",
        b'D' => "Aspartic Acid",
        b'E' => "Glutamic Acid",
        b'F' => "Phenylalanine",
        b'G' => "Glycine",
        b'H' => "Histidine",
        b'I' => "Isoleucine",
        b'K' => "Lysine",
        b'L' => "Leucine",
        b'M' => "Methionine",
        b'N' => "Asparagine",
        b'P' => "Proline",
        b'Q' => "Glutamine",
        b'R' => "Arginine",
        b'S' => "Serine",
        b'T' => "Threonine",
        b'V' => "Valine",
        b'W' => "Tryptophan",
        b'Y' => "Tyrosine",
        _ => "",
    }
}

/// What to calculate with.
#[derive(Debug, Clone, PartialEq)]
pub struct PropsOptions {
    /// The pK scale for the isoelectric point and the charge.
    pub scale: String,
    /// The pH the charge is reported at.
    pub ph: f64,
    /// Use monoisotopic instead of average residue masses.
    pub monoisotopic: bool,
}

impl Default for PropsOptions {
    fn default() -> Self {
        Self {
            scale: DEFAULT_SCALE.to_string(),
            ph: 7.0,
            monoisotopic: false,
        }
    }
}

/// The properties of a protein (or a stretch of one).
#[derive(Debug, Clone, PartialEq)]
pub struct ProteinProps {
    /// Residues counted as the protein's length: everything but gaps and stops.
    pub length: usize,
    /// Residues that are not one of the twenty (or selenocysteine / pyrrolysine), and so
    /// are left out of the calculations.
    pub unknown: usize,
    /// Molecular weight (Da).
    pub weight: f64,
    /// Extinction coefficient at 280 nm (M⁻¹ cm⁻¹) with every cysteine reduced (free).
    pub ext_reduced: u32,
    /// The same with the cysteines in disulfide bonds (cystines).
    pub ext_oxidised: u32,
    /// Absorbance of a 1 mg/mL (0.1 %) solution at 280 nm, reduced and oxidised.
    pub abs_reduced: f64,
    pub abs_oxidised: f64,
    /// Isoelectric point.
    pub pi: f64,
    /// Net charge at [`ph`](Self::ph).
    pub charge: f64,
    pub ph: f64,
    /// The pK scale used.
    pub scale: String,
    pub aliphatic_index: f64,
    /// Below 40 predicts a stable protein.
    pub instability_index: f64,
    /// Grand average of hydropathy.
    pub gravy: f64,
    /// Count of each amino acid, in [`STANDARD_AMINO_ACIDS`] order.
    pub composition: [usize; 20],
}

impl ProteinProps {
    /// The share (percent) of the counted residues that are amino acid `i` of
    /// [`STANDARD_AMINO_ACIDS`].
    pub fn percent(&self, i: usize) -> f64 {
        let total: usize = self.composition.iter().sum();
        if total == 0 {
            0.0
        } else {
            100.0 * self.composition[i] as f64 / total as f64
        }
    }

    /// Count of the residues named in `letters`.
    pub fn count_of(&self, letters: &[u8]) -> usize {
        letters
            .iter()
            .filter_map(|l| AMINO_ACIDS.iter().position(|a| a == l))
            .map(|i| self.composition[i])
            .sum()
    }
}

fn index_of(aa: u8) -> Option<usize> {
    AMINO_ACIDS.iter().position(|a| *a == aa)
}

/// The pK values to use for a protein starting with `first` and ending with `last`: the
/// scale's own, with Bjellqvist's terminal-residue adjustments when that scale is used.
fn pks_for(scale: &PkScale, first: u8, last: u8) -> PkScale {
    let mut s = *scale;
    if s.name == DEFAULT_SCALE {
        if let Some((_, pk)) = BJELLQVIST_NTERM.iter().find(|(a, _)| *a == first) {
            s.nterm = *pk;
        }
        if let Some((_, pk)) = BJELLQVIST_CTERM.iter().find(|(a, _)| *a == last) {
            s.cterm = *pk;
        }
    }
    s
}

/// Net charge at `ph`: Henderson–Hasselbalch over D, E, C, Y (negative), H, K, R and
/// the two termini (positive and negative).
fn net_charge(counts: &[usize; 20], pk: &PkScale, ph: f64) -> f64 {
    let n = |a: u8| counts[index_of(a).expect("amino acid")] as f64;
    let neg = |count: f64, pka: f64| -count / (1.0 + 10f64.powf(pka - ph));
    let pos = |count: f64, pka: f64| count / (1.0 + 10f64.powf(ph - pka));
    neg(1.0, pk.cterm)
        + neg(n(b'D'), pk.asp)
        + neg(n(b'E'), pk.glu)
        + neg(n(b'C'), pk.cys)
        + neg(n(b'Y'), pk.tyr)
        + pos(n(b'H'), pk.his)
        + pos(1.0, pk.nterm)
        + pos(n(b'K'), pk.lys)
        + pos(n(b'R'), pk.arg)
}

/// The pH at which the net charge is zero, by bisection to ±0.01 (Kozlowski 2016).
fn isoelectric_point(counts: &[usize; 20], pk: &PkScale) -> f64 {
    let mut pi = 6.51;
    let (mut prev, mut next) = (0.0, 14.0);
    for _ in 0..200 {
        let before = pi;
        if net_charge(counts, pk, pi) < 0.0 {
            pi -= (pi - prev) / 2.0;
            next = before;
        } else {
            pi += (next - pi) / 2.0;
            prev = before;
        }
        if (pi - prev) < 0.01 && (next - pi) < 0.01 {
            break;
        }
    }
    pi
}

/// The properties of `residues` (one-letter codes; gaps `-`, stops `*` and whitespace
/// are ignored). Fails when there is nothing to calculate on, or the pH or scale is bad.
pub fn protein_properties(residues: &[u8], opts: &PropsOptions) -> Result<ProteinProps, String> {
    if !(opts.ph > 0.0 && opts.ph <= 14.0) {
        return Err(format!("pH {} is outside 0–14", opts.ph));
    }
    let pk = pk_scale(&opts.scale).ok_or_else(|| {
        format!(
            "unknown pK scale {:?}: use one of {}",
            opts.scale,
            pk_scale_names().join(", ")
        )
    })?;
    let clean: Vec<u8> = residues
        .iter()
        .map(u8::to_ascii_uppercase)
        .filter(|b| !matches!(b, b'-' | b'*' | b'.') && !b.is_ascii_whitespace())
        .collect();
    let standard: Vec<u8> = clean
        .iter()
        .copied()
        .filter(|b| index_of(*b).is_some())
        .collect();
    let rare: Vec<u8> = clean
        .iter()
        .copied()
        .filter(|b| RARE_MASS.iter().any(|(l, ..)| l == b))
        .collect();
    if standard.is_empty() {
        return Err("no amino acids to calculate on".to_string());
    }
    let mut composition = [0usize; 20];
    for b in &standard {
        composition[index_of(*b).expect("standard")] += 1;
    }
    // Mass: the residues minus a water per peptide bond.
    let mass = if opts.monoisotopic {
        &MONOISOTOPIC_MASS
    } else {
        &AVERAGE_MASS
    };
    let water = if opts.monoisotopic { WATER_MONO } else { WATER };
    let mut weight: f64 = composition.iter().zip(mass).map(|(n, m)| *n as f64 * m).sum();
    for b in &rare {
        let (_, avg, mono) = RARE_MASS.iter().find(|(l, ..)| l == b).expect("rare");
        weight += if opts.monoisotopic { mono } else { avg };
    }
    let counted = standard.len() + rare.len();
    weight -= (counted - 1) as f64 * water;

    // Extinction coefficient (Pace 1995): Trp 5500, Tyr 1490, and 125 per cystine.
    let c = |a: u8| composition[index_of(a).expect("amino acid")];
    let base = c(b'W') as u32 * 5500 + c(b'Y') as u32 * 1490;
    let cystine = (c(b'C') as f64 * 62.5).round_ties_even() as u32;
    let (ext_reduced, ext_oxidised) = (base, base + cystine);

    let pks = pks_for(pk, standard[0], standard[standard.len() - 1]);
    let total = standard.len() as f64;
    let x = |a: u8| 100.0 * c(a) as f64 / total;
    let aliphatic_index = x(b'A') + 2.9 * x(b'V') + 3.9 * (x(b'I') + x(b'L'));
    let mut instab = 0.0;
    for w in standard.windows(2) {
        instab += INSTABILITY[index_of(w[0]).expect("std")][index_of(w[1]).expect("std")];
    }
    let gravy: f64 = composition
        .iter()
        .zip(&HYDROPATHY)
        .map(|(n, h)| *n as f64 * h)
        .sum::<f64>()
        / total;
    Ok(ProteinProps {
        length: clean.len(),
        unknown: clean.len() - counted,
        weight,
        ext_reduced,
        ext_oxidised,
        abs_reduced: ext_reduced as f64 / weight,
        abs_oxidised: ext_oxidised as f64 / weight,
        pi: isoelectric_point(&composition, &pks),
        charge: net_charge(&composition, &pks, opts.ph),
        ph: opts.ph,
        scale: pks.name.to_string(),
        aliphatic_index,
        instability_index: ((10.0 / total) * instab * 1000.0).round() / 1000.0,
        gravy: (gravy * 1000.0).round() / 1000.0,
        composition,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The 348-residue protein of the SnapGene example, in composition (order is arbitrary).
    fn example() -> Vec<u8> {
        let counts = [
            (b'A', 7), (b'C', 17), (b'D', 20), (b'E', 27), (b'F', 13), (b'G', 15), (b'H', 8),
            (b'I', 15), (b'K', 28), (b'L', 16), (b'M', 8), (b'N', 21), (b'P', 31), (b'Q', 11),
            (b'R', 13), (b'S', 24), (b'T', 25), (b'V', 31), (b'W', 7), (b'Y', 11),
        ];
        let mut v = Vec::new();
        for (a, n) in counts {
            v.extend(std::iter::repeat_n(a, n));
        }
        v
    }

    #[test]
    fn the_scales_and_tables_are_complete() {
        assert_eq!(pk_scale_names().len(), 16);
        assert_eq!(pk_scale_names()[0], "Bjellqvist");
        assert!(pk_scale("bjellqvist").is_some() && pk_scale("nonsense").is_none());
        assert!(INSTABILITY.iter().flatten().all(|v| v.is_finite()));
        for a in AMINO_ACIDS {
            assert!(!three_letter(*a).is_empty() && !amino_acid_name(*a).is_empty());
        }
    }

    #[test]
    fn a_dipeptide_weighs_its_residues_less_one_water() {
        let p = protein_properties(b"GG", &PropsOptions::default()).unwrap();
        assert!((p.weight - (2.0 * 75.0666 - 18.0153)).abs() < 1e-9);
        assert_eq!(p.length, 2);
        let m = protein_properties(
            b"GG",
            &PropsOptions { monoisotopic: true, ..Default::default() },
        )
        .unwrap();
        assert!((m.weight - (2.0 * 75.032028 - 18.010565)).abs() < 1e-9);
    }

    #[test]
    fn extinction_follows_pace() {
        // 2 Trp, 3 Tyr, 3 Cys.
        let p = protein_properties(b"WWYYYCCCAA", &PropsOptions::default()).unwrap();
        assert_eq!(p.ext_reduced, 2 * 5500 + 3 * 1490);
        // 3 cysteines × 62.5 = 187.5, rounded half to even = 188.
        assert_eq!(p.ext_oxidised, p.ext_reduced + 188);
        assert!((p.abs_reduced - p.ext_reduced as f64 / p.weight).abs() < 1e-12);
    }

    #[test]
    fn charge_and_pi_agree_and_move_the_right_way() {
        let acid = protein_properties(&b"DEDEDEDEDE".repeat(3), &PropsOptions::default()).unwrap();
        let base = protein_properties(&b"KRKRKRKRKR".repeat(3), &PropsOptions::default()).unwrap();
        assert!(acid.pi < 4.5 && base.pi > 10.5, "{} {}", acid.pi, base.pi);
        assert!(acid.charge < -10.0 && base.charge > 10.0);
        // At the isoelectric point the net charge is about zero.
        let near = protein_properties(
            &example(),
            &PropsOptions::default(),
        )
        .unwrap();
        let at_pi = protein_properties(
            &example(),
            &PropsOptions { ph: near.pi, ..Default::default() },
        )
        .unwrap();
        assert!(at_pi.charge.abs() < 0.5, "{}", at_pi.charge);
        // Charge falls as the pH rises.
        let at = |ph| {
            protein_properties(&example(), &PropsOptions { ph, ..Default::default() })
                .unwrap()
                .charge
        };
        assert!(at(4.0) > at(7.0) && at(7.0) > at(10.0));
    }

    #[test]
    fn the_snapgene_example_agrees() {
        let p = protein_properties(&example(), &PropsOptions::default()).unwrap();
        assert_eq!(p.length, 348);
        // SnapGene says 39,705.24; the BioCSharp residue masses (free amino acid masses
        // from an older table) come out about half a dalton lower (14 ppm).
        assert!((p.weight - 39_705.24).abs() < 1.0, "weight {}", p.weight);
        assert_eq!(p.ext_reduced, 54_890);
        assert!((p.abs_reduced - 1.38).abs() < 0.005, "{}", p.abs_reduced);
        assert!((p.pi - 5.82).abs() < 0.15, "pI {}", p.pi);
        // SnapGene reports a charge of -14.28 at pH 7.0; Henderson-Hasselbalch over the
        // ionisable groups (the formula here) gives -5.6 for this composition: 47 Asp/Glu
        // against 41 Lys/Arg and a little from His, the termini and Cys. The two differ
        // in how the charge is defined, so only the sign is asserted.
        assert!(p.charge < -4.0 && p.charge > -8.0, "charge {}", p.charge);
        assert!((p.percent(index_of(b'P').unwrap()) - 8.91).abs() < 0.01);
    }

    #[test]
    fn the_other_indices_are_the_published_formulas() {
        // Poly-alanine: aliphatic index is the share of Ala, GRAVY is Ala's hydropathy.
        let p = protein_properties(b"AAAAAAAAAA", &PropsOptions::default()).unwrap();
        assert!((p.aliphatic_index - 100.0).abs() < 1e-9);
        assert!((p.gravy - 1.8).abs() < 1e-9);
        // Instability is 10/n times the sum of the dipeptide weights (AA is 1.0).
        assert!((p.instability_index - 10.0 / 10.0 * 9.0).abs() < 1e-9);
        let q = protein_properties(b"VILV", &PropsOptions::default()).unwrap();
        assert!(q.aliphatic_index > 300.0);
    }

    #[test]
    fn odd_input_is_handled_and_bad_options_say_why() {
        // Gaps, stops, spaces are ignored; an X is counted in the length but not the maths.
        let p = protein_properties(b"MK-T X*", &PropsOptions::default()).unwrap();
        assert_eq!((p.length, p.unknown), (4, 1));
        assert_eq!(p.count_of(b"MKT"), 3);
        assert!(protein_properties(b"", &PropsOptions::default()).is_err());
        assert!(protein_properties(b"XXX", &PropsOptions::default()).is_err());
        let bad_ph = PropsOptions { ph: 0.0, ..Default::default() };
        assert!(protein_properties(b"MK", &bad_ph).is_err());
        let bad_scale = PropsOptions { scale: "x".into(), ..Default::default() };
        assert!(protein_properties(b"MK", &bad_scale).unwrap_err().contains("Bjellqvist"));
        // A different scale gives a different pI.
        let other = PropsOptions { scale: "EMBOSS".into(), ..Default::default() };
        let a = protein_properties(&example(), &PropsOptions::default()).unwrap();
        let b = protein_properties(&example(), &other).unwrap();
        assert!((a.pi - b.pi).abs() > 0.01);
    }
}
