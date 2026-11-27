//! Data tables for [`crate::protein_props`], from the BioCSharp `ResidueData` tables.
//! Generated once; edit `protein_props.rs` for behavior, this file for numbers only.

/// The amino acids, in the order every table below is indexed by.
pub const AMINO_ACIDS: &[u8; 20] = b"ACDEFGHIKLMNPQRSTVWY";

/// Average residue masses (Da), by [`AMINO_ACIDS`] index.
pub const AVERAGE_MASS: [f64; 20] = [89.0932, 121.1582, 133.1027, 147.1293, 165.1891, 75.0666, 155.1546, 131.1729, 146.1876, 131.1729, 149.2113, 132.1179, 115.1305, 146.1445, 174.201, 105.0926, 119.1192, 117.1463, 204.2252, 181.1885];

/// Monoisotopic residue masses (Da), by [`AMINO_ACIDS`] index.
pub const MONOISOTOPIC_MASS: [f64; 20] = [89.047678, 121.019749, 133.037508, 147.053158, 165.078979, 75.032028, 155.069477, 131.094629, 146.105528, 131.094629, 149.051049, 132.053492, 115.063329, 146.069142, 174.111676, 105.042593, 119.058243, 117.078979, 204.089878, 181.073893];

/// Selenocysteine and pyrrolysine, which have masses but no other data: (letter, average, monoisotopic).
pub const RARE_MASS: [(u8, f64, f64); 2] = [(b'U', 168.0532, 168.964203), (b'O', 255.3134, 255.158292)];

/// Kyte-Doolittle hydropathy, by [`AMINO_ACIDS`] index.
pub const HYDROPATHY: [f64; 20] = [1.8, 2.5, -3.5, -3.5, 2.8, -0.4, -3.2, 4.5, -3.9, 3.8, 1.9, -3.5, -1.6, -3.5, -4.5, -0.8, -0.7, 4.2, -0.9, -1.3];

/// Guruprasad dipeptide instability weights, `[first][second]` by [`AMINO_ACIDS`] index.
pub const INSTABILITY: [[f64; 20]; 20] = [
    [1.0, 44.94, -7.49, 1.0, 1.0, 1.0, -7.49, 1.0, 1.0, 1.0, 1.0, 1.0, 20.26, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 20.26, 1.0, 1.0, 1.0, 33.6, 1.0, 1.0, 20.26, 33.6, 1.0, 20.26, -6.54, 1.0, 1.0, 33.6, -6.54, 24.68, 1.0],
    [1.0, 1.0, 1.0, 1.0, -6.54, 1.0, 1.0, 1.0, -7.49, 1.0, 1.0, 1.0, 1.0, 1.0, -6.54, 20.26, -14.03, 1.0, 1.0, 1.0],
    [1.0, 44.94, 20.26, 33.6, 1.0, 1.0, -6.54, 20.26, 1.0, 1.0, 1.0, 1.0, 20.26, 20.26, 1.0, 20.26, 1.0, 1.0, -14.03, 1.0],
    [1.0, 1.0, 13.34, 1.0, 1.0, 1.0, 1.0, 1.0, -14.03, 1.0, 1.0, 1.0, 20.26, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 33.601],
    [-7.49, 1.0, 1.0, -6.54, 1.0, 13.34, 1.0, -7.49, -7.49, 1.0, 1.0, -7.49, 1.0, 1.0, 1.0, 1.0, -7.49, 1.0, 13.34, -7.49],
    [1.0, 1.0, 1.0, 1.0, -9.37, -9.37, 1.0, 44.94, 24.68, 1.0, 1.0, 24.68, -1.88, 1.0, 1.0, 1.0, -6.54, 1.0, -1.88, 44.94],
    [1.0, 1.0, 1.0, 44.94, 1.0, 1.0, 13.34, 1.0, -7.49, 20.26, 1.0, 1.0, -1.88, 1.0, 1.0, 1.0, 1.0, -7.49, 1.0, 1.0],
    [1.0, 1.0, 1.0, 1.0, 1.0, -7.49, 1.0, -7.49, 1.0, -7.49, 33.6, 1.0, -6.54, 24.64, 33.6, 1.0, 1.0, -7.49, 1.0, 1.0],
    [1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, -7.49, 1.0, 1.0, 1.0, 20.26, 33.6, 20.26, 1.0, 1.0, 1.0, 24.68, 1.0],
    [13.34, 1.0, 1.0, 1.0, 1.0, 1.0, 58.28, 1.0, 1.0, 1.0, -1.88, 1.0, 44.94, -6.54, -6.54, 44.94, -1.88, 1.0, 1.0, 24.68],
    [1.0, -1.88, 1.0, 1.0, -14.03, -14.03, 1.0, 44.94, 24.68, 1.0, 1.0, 1.0, -1.88, -6.54, 1.0, 1.0, -7.49, 1.0, -9.37, 1.0],
    [20.26, -6.54, -6.54, 18.38, 20.26, 1.0, 1.0, 1.0, 1.0, 1.0, -6.54, 1.0, 20.26, 20.26, -6.54, 20.26, 1.0, 20.26, -1.88, 1.0],
    [1.0, -6.54, 20.26, 20.26, -6.54, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 20.26, 20.26, 1.0, 44.94, 1.0, -6.54, 1.0, -6.54],
    [1.0, 1.0, 1.0, 1.0, 1.0, -7.49, 20.26, 1.0, 1.0, 1.0, 1.0, 13.34, 20.26, 20.26, 58.28, 44.94, 1.0, 1.0, 58.28, -6.54],
    [1.0, 33.6, 1.0, 20.26, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0, 44.94, 20.26, 20.26, 20.26, 1.0, 1.0, 1.0, 1.0],
    [1.0, 1.0, 1.0, 20.26, 13.34, -7.49, 1.0, 1.0, 1.0, 1.0, 1.0, -14.03, 1.0, -6.54, 1.0, 1.0, 1.0, 1.0, -14.03, 1.0],
    [1.0, 1.0, -14.03, 1.0, 1.0, -7.49, 1.0, 1.0, -1.88, 1.0, 1.0, 1.0, 20.26, 1.0, 1.0, 1.0, -7.49, 1.0, 1.0, -6.54],
    [-14.03, 1.0, 1.0, 1.0, 1.0, -9.37, 24.68, 1.0, 1.0, 13.34, 24.68, 13.34, 1.0, 1.0, 1.0, 1.0, -14.03, -7.49, 1.0, 1.0],
    [24.68, 1.0, 24.68, -6.54, 1.0, -7.49, 13.34, 1.0, 1.0, 1.0, 44.94, 1.0, 13.34, 1.0, -15.91, 1.0, -7.49, 1.0, -9.37, 13.34],
];

/// One pK scale: the pK of each ionisable group.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PkScale {
    pub name: &'static str,
    pub cterm: f64,
    pub asp: f64,
    pub glu: f64,
    pub cys: f64,
    pub tyr: f64,
    pub his: f64,
    pub nterm: f64,
    pub lys: f64,
    pub arg: f64,
}

/// Every pK scale; `Bjellqvist` (ExPASy's) is the default.
pub const PK_SCALES: [PkScale; 16] = [
    PkScale { name: "EMBOSS", cterm: 3.6, asp: 3.9, glu: 4.1, cys: 8.5, tyr: 10.1, his: 6.5, nterm: 8.6, lys: 10.8, arg: 12.5 },
    PkScale { name: "DTASelect", cterm: 3.1, asp: 4.4, glu: 4.4, cys: 8.5, tyr: 10.0, his: 6.5, nterm: 8.0, lys: 10.0, arg: 12.0 },
    PkScale { name: "Solomon", cterm: 2.4, asp: 3.9, glu: 4.3, cys: 8.3, tyr: 10.1, his: 6.0, nterm: 9.6, lys: 10.5, arg: 12.5 },
    PkScale { name: "Sillero", cterm: 3.2, asp: 4.0, glu: 4.5, cys: 9.0, tyr: 10.0, his: 6.4, nterm: 8.2, lys: 10.4, arg: 12.0 },
    PkScale { name: "Rodwell", cterm: 3.1, asp: 3.68, glu: 4.25, cys: 8.33, tyr: 10.07, his: 6.0, nterm: 8.0, lys: 11.5, arg: 11.5 },
    PkScale { name: "Patrickios", cterm: 4.2, asp: 4.2, glu: 4.2, cys: 0.0, tyr: 0.0, his: 0.0, nterm: 11.2, lys: 11.2, arg: 11.2 },
    PkScale { name: "Wikipedia", cterm: 3.65, asp: 3.9, glu: 4.07, cys: 8.18, tyr: 10.46, his: 6.04, nterm: 8.2, lys: 10.54, arg: 12.48 },
    PkScale { name: "Grimsley", cterm: 3.3, asp: 3.5, glu: 4.2, cys: 6.8, tyr: 10.3, his: 6.6, nterm: 7.7, lys: 10.5, arg: 12.04 },
    PkScale { name: "Lehninger", cterm: 2.34, asp: 3.86, glu: 4.25, cys: 8.33, tyr: 10.0, his: 6.0, nterm: 9.69, lys: 10.5, arg: 12.4 },
    PkScale { name: "Bjellqvist", cterm: 3.55, asp: 4.05, glu: 4.45, cys: 9.0, tyr: 10.0, his: 5.98, nterm: 7.5, lys: 10.0, arg: 12.0 },
    PkScale { name: "IPC_peptide", cterm: 2.383, asp: 3.887, glu: 4.317, cys: 8.297, tyr: 10.071, his: 6.018, nterm: 9.564, lys: 10.517, arg: 12.503 },
    PkScale { name: "IPC_protein", cterm: 2.869, asp: 3.872, glu: 4.412, cys: 7.555, tyr: 10.85, his: 5.637, nterm: 9.094, lys: 9.052, arg: 11.84 },
    PkScale { name: "Toseland", cterm: 3.19, asp: 3.6, glu: 4.29, cys: 6.87, tyr: 9.61, his: 6.33, nterm: 8.71, lys: 10.45, arg: 12.0 },
    PkScale { name: "Thurlkill", cterm: 3.67, asp: 3.67, glu: 4.25, cys: 8.55, tyr: 9.84, his: 6.54, nterm: 8.0, lys: 10.4, arg: 12.0 },
    PkScale { name: "Nozaki", cterm: 3.8, asp: 4.0, glu: 4.4, cys: 9.5, tyr: 9.6, his: 6.3, nterm: 7.5, lys: 10.4, arg: 12.0 },
    PkScale { name: "Dawson", cterm: 3.2, asp: 3.9, glu: 4.3, cys: 8.3, tyr: 10.1, his: 6.0, nterm: 8.2, lys: 10.5, arg: 12.0 },
];

/// Bjellqvist N-terminal pK by first residue (overrides the scale's N-terminal pK).
pub const BJELLQVIST_NTERM: [(u8, f64); 7] = [(b'A', 7.59), (b'M', 7.0), (b'S', 6.93), (b'P', 8.36), (b'T', 6.82), (b'V', 7.44), (b'E', 7.7)];

/// Bjellqvist C-terminal pK by last residue (overrides the scale's C-terminal pK).
pub const BJELLQVIST_CTERM: [(u8, f64); 2] = [(b'D', 4.55), (b'E', 4.75)];
