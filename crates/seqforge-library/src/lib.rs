//! The headless engine behind the Library Generator wizard.
//!
//! Builds **site-saturation** and **point-mutation** libraries from a protein or nucleotide
//! template and exports either a full enumerated library (multi-FASTA, nucleotide) or a single
//! degenerate sequence (a `.sfdna` file). Nothing here knows about a GUI.
//!
//! | module | job |
//! |---|---|
//! | [`genetic`] | genetic code, IUPAC expansion |
//! | [`template`] | template ingest, reading frames, translation, index map |
//! | [`sites`] | the positions to vary, variant presets, position-list parsing |
//! | [`degenerate`] | ambiguous-codon design (CodonGenie algorithm) |
//! | [`stats`] | diversity, mutation load, Poisson-binomial, back-solve |
//! | [`revtrans`] | seeded reverse translation |
//! | [`enzymes`] | restriction-site scanning and synonymous repair |
//! | [`plan`] | everything a build needs, resolved from the choices |
//! | [`build`] | enumeration, streaming writers, cancellation, size/time estimates |
//! | [`export`] | the degenerate `.sfdna` export |
//! | [`report`] | the statistics sidecar (`.txt` + `.json`) |

pub mod build;
pub mod degenerate;
pub mod enzymes;
pub mod export;
pub mod genetic;
pub mod plan;
pub mod report;
pub mod revtrans;
pub mod sha256;
pub mod sites;
pub mod stats;
pub mod template;

/// The wizard / engine version written into every output.
pub const VERSION: &str = env!("CARGO_PKG_VERSION");

/// Anything that can go wrong before a build starts.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LibError(pub String);

impl std::fmt::Display for LibError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.0)
    }
}
impl std::error::Error for LibError {}

impl From<std::io::Error> for LibError {
    fn from(e: std::io::Error) -> Self {
        LibError(e.to_string())
    }
}

pub(crate) fn err<T>(msg: impl Into<String>) -> Result<T, LibError> {
    Err(LibError(msg.into()))
}

/// A count that can be astronomically large (a 10-site NNK library has 10^15 members).
pub type Count = u128;
