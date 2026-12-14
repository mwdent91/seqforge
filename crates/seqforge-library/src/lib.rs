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

/// A number with thousands separators.
pub fn thousands(n: Count) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// Counts up to 1000 in full; anything larger in scientific notation (`1.05e6`, `2.5e12`), with
/// trailing zeros dropped from the mantissa. One rule for every count shown.
pub fn count_words(n: Count) -> String {
    if n <= 1000 {
        return n.to_string();
    }
    let s = format!("{:.2e}", n as f64);
    let (mant, exp) = s.split_once('e').unwrap_or((&s, "0"));
    let mant = if mant.contains('.') { mant.trim_end_matches('0').trim_end_matches('.') } else { mant };
    format!("{mant}e{exp}")
}

/// `count_words` for a count held as a decimal string (the JSON form); other text is untouched.
pub fn count_words_str(s: &str) -> String {
    s.parse::<Count>().map_or_else(|_| s.to_string(), count_words)
}
