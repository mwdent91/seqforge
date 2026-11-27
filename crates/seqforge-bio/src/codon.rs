//! Codon usage tables and reverse translation (protein → DNA).
//!
//! A [`CodonTable`] says how often each of the 64 codons is used by a species (the
//! Kazusa Codon Usage Database's "per thousand" figures). Six tables ship with the
//! program — human, mouse, rat, CHO, *E. coli* K-12 and *N. benthamiana*, taken from
//! that database — and any other species can be fetched by NCBI taxon ID
//! (`seqforge_session::codon`), then kept locally.
//!
//! [`reverse_translate`] writes a DNA sequence for a protein, choosing among each
//! amino acid's synonymous codons by one of four [`ReverseMethod`]s.

use std::fmt::Write as _;

use serde::{Deserialize, Serialize};

/// The standard genetic code in TCAG order (first base slowest): `F F L L S S S S …`.
const STANDARD_CODE: &[u8; 64] =
    b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";

/// The amino acid (`*` for a stop) a DNA codon (upper case, `T` not `U`) stands for
/// in the standard code.
pub fn codon_aa(codon: &[u8]) -> Option<u8> {
    let idx = |b: u8| match b {
        b'T' => Some(0usize),
        b'C' => Some(1),
        b'A' => Some(2),
        b'G' => Some(3),
        _ => None,
    };
    if codon.len() != 3 {
        return None;
    }
    let i = idx(codon[0])? * 16 + idx(codon[1])? * 4 + idx(codon[2])?;
    Some(STANDARD_CODE[i])
}

/// One codon's usage in a table.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CodonUsage {
    /// Three letters, `ACGT`.
    pub codon: String,
    /// The amino acid it codes for (`*` = stop).
    pub aa: u8,
    /// Occurrences per thousand codons.
    pub per_thousand: f64,
    /// The number of times it was counted.
    pub count: u64,
}

/// A species' codon usage: all 64 codons.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CodonTable {
    /// The short name it is chosen by (`human`, `cho`, or a taxon ID).
    pub key: String,
    /// The species, for people.
    pub name: String,
    /// The NCBI taxon ID it was taken from, if known.
    pub taxon: Option<u32>,
    /// Where the numbers came from.
    pub source: String,
    pub codons: Vec<CodonUsage>,
}

impl CodonTable {
    /// The usages of the codons for `aa` (a stop for `*`), in codon order.
    pub fn codons_for(&self, aa: u8) -> Vec<&CodonUsage> {
        self.codons.iter().filter(|c| c.aa == aa).collect()
    }

    /// The number of codons counted.
    pub fn total(&self) -> u64 {
        self.codons.iter().map(|c| c.count).sum()
    }

    /// The table as CSV (a `#meta` row, then one row per codon), which
    /// [`parse_tables`] reads back.
    pub fn to_csv(&self) -> String {
        let mut s = String::from("table,codon,aa,per_thousand,count\n");
        let _ = writeln!(
            s,
            "#meta,{},{},{},{}",
            self.key,
            self.name.replace(',', ";"),
            self.taxon.map_or(String::new(), |t| t.to_string()),
            self.source.replace(',', ";")
        );
        for c in &self.codons {
            let _ = writeln!(
                s,
                "{},{},{},{},{}",
                self.key, c.codon, c.aa as char, c.per_thousand, c.count
            );
        }
        s
    }

    /// Read a table from the HTML of a Kazusa Codon Usage Database page
    /// (`showcodon.cgi?species=<taxon>&aa=1&style=N`).
    pub fn from_kazusa_html(html: &str, key: &str, taxon: u32) -> Result<Self, String> {
        let pre = html
            .find("<PRE>")
            .map(|i| &html[i + 5..])
            .ok_or("that page has no codon table (is the taxon ID in the database?)")?;
        let pre = pre.split("</PRE>").next().unwrap_or(pre);
        let toks: Vec<&str> = pre.split_whitespace().collect();
        let mut codons: Vec<CodonUsage> = Vec::new();
        let mut i = 0;
        while i + 4 < toks.len() {
            let t = toks[i];
            let is_codon =
                t.len() == 3 && t.bytes().all(|b| matches!(b, b'A' | b'C' | b'G' | b'U'));
            if is_codon && toks[i + 1].len() == 1 {
                if let Ok(per) = toks[i + 3].parse::<f64>() {
                    // The count is `(123456)` or `( 40285)` (a space inside the bracket).
                    let mut j = i + 4;
                    let mut digits = String::new();
                    while j < toks.len() {
                        digits.extend(toks[j].chars().filter(char::is_ascii_digit));
                        let done = toks[j].ends_with(')');
                        j += 1;
                        if done {
                            break;
                        }
                    }
                    codons.push(CodonUsage {
                        codon: t.replace('U', "T"),
                        aa: toks[i + 1].as_bytes()[0],
                        per_thousand: per,
                        count: digits.parse().unwrap_or(0),
                    });
                    i = j;
                    continue;
                }
            }
            i += 1;
        }
        if codons.len() != 64 {
            return Err(format!(
                "expected 64 codons in the table, found {}",
                codons.len()
            ));
        }
        // The first bold line names the species: `<i>Homo sapiens </i>[gbpri]: …`.
        let name = html
            .split("<i>")
            .nth(1)
            .and_then(|s| s.split("</i>").next())
            .map_or_else(|| format!("taxon {taxon}"), |s| s.trim().to_string());
        Ok(Self {
            key: key.to_string(),
            name,
            taxon: Some(taxon),
            source: "Kazusa Codon Usage Database".to_string(),
            codons,
        })
    }
}

/// Read every table in `csv` (the shipped data, or a saved table).
pub fn parse_tables(csv: &str) -> Result<Vec<CodonTable>, String> {
    let mut tables: Vec<CodonTable> = Vec::new();
    for (n, line) in csv.lines().enumerate() {
        let line = line.trim();
        if line.is_empty() || line.starts_with("table,") {
            continue;
        }
        let cells: Vec<&str> = line.split(',').collect();
        if cells[0] == "#meta" {
            if cells.len() < 5 {
                return Err(format!("line {}: a #meta row has 5 fields", n + 1));
            }
            tables.push(CodonTable {
                key: cells[1].to_string(),
                name: cells[2].to_string(),
                taxon: cells[3].parse().ok(),
                source: cells[4].to_string(),
                codons: Vec::new(),
            });
            continue;
        }
        if cells.len() != 5 {
            return Err(format!("line {}: expected 5 fields", n + 1));
        }
        let t = tables
            .iter_mut()
            .rfind(|t| t.key == cells[0])
            .ok_or_else(|| format!("line {}: no #meta row for table {:?}", n + 1, cells[0]))?;
        let aa = cells[2]
            .bytes()
            .next()
            .ok_or_else(|| format!("line {}: no amino acid", n + 1))?;
        let per_thousand: f64 = cells[3]
            .parse()
            .map_err(|_| format!("line {}: bad frequency {:?}", n + 1, cells[3]))?;
        t.codons.push(CodonUsage {
            codon: cells[1].to_ascii_uppercase(),
            aa,
            per_thousand,
            count: cells[4].parse().unwrap_or(0),
        });
    }
    for t in &tables {
        if t.codons.len() != 64 {
            return Err(format!(
                "table {:?} has {} codons, not 64",
                t.key,
                t.codons.len()
            ));
        }
        if let Some(c) = t
            .codons
            .iter()
            .find(|c| codon_aa(c.codon.as_bytes()) != Some(c.aa))
        {
            return Err(format!(
                "table {:?}: {} does not code for {} in the standard code",
                t.key, c.codon, c.aa as char
            ));
        }
    }
    Ok(tables)
}

/// The tables that ship with the program (human, mouse, rat, CHO, *E. coli* K-12,
/// *N. benthamiana*), from the Kazusa Codon Usage Database.
pub fn builtin_tables() -> Vec<CodonTable> {
    parse_tables(include_str!("codon_tables.csv")).expect("the shipped codon tables are valid")
}

// ── Reverse translation ───────────────────────────────────────────────────────

/// How a codon is chosen for each amino acid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ReverseMethod {
    /// Any synonymous codon, all with equal weight.
    Random,
    /// The rarest synonymous codon, every time.
    LeastFrequent,
    /// Any synonymous codon, chosen in proportion to how often the species uses it.
    WeightedRandom,
    /// The commonest synonymous codon, every time.
    #[default]
    MostFrequent,
}

impl ReverseMethod {
    /// The word used on the command line and in files.
    pub fn word(self) -> &'static str {
        match self {
            Self::Random => "random",
            Self::LeastFrequent => "least",
            Self::WeightedRandom => "weighted",
            Self::MostFrequent => "most",
        }
    }

    /// Parse [`word`](Self::word) (and a few longer spellings).
    pub fn parse(s: &str) -> Option<Self> {
        match s
            .trim()
            .to_ascii_lowercase()
            .replace(['-', '_', ' '], "")
            .as_str()
        {
            "random" => Some(Self::Random),
            "least" | "leastfrequent" | "rarest" => Some(Self::LeastFrequent),
            "weighted" | "weightedrandom" => Some(Self::WeightedRandom),
            "most" | "mostfrequent" | "commonest" => Some(Self::MostFrequent),
            _ => None,
        }
    }

    /// Every method, with the name and the explanation a dialog shows.
    pub const ALL: [(ReverseMethod, &'static str, &'static str); 4] = [
        (
            ReverseMethod::MostFrequent,
            "Most frequent",
            "The species' commonest codon for every amino acid",
        ),
        (
            ReverseMethod::WeightedRandom,
            "Weighted random",
            "Codons chosen at random, in proportion to how often the species uses them",
        ),
        (
            ReverseMethod::Random,
            "Random",
            "Any synonymous codon, every one with equal weight",
        ),
        (
            ReverseMethod::LeastFrequent,
            "Least frequent",
            "The species' rarest codon for every amino acid",
        ),
    ];
}

/// A small generator (SplitMix64), seeded from the clock for a real run and fixed in
/// tests so they repeat.
struct Rng(u64);

impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// A number in `[0, 1)`.
    fn unit(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// An index below `n`.
    fn below(&mut self, n: usize) -> usize {
        (self.unit() * n as f64) as usize % n.max(1)
    }
}

/// The amino acids an ambiguity code stands for (`None` = not an amino acid we can
/// back-translate).
fn expand(aa: u8) -> Option<Vec<u8>> {
    Some(match aa.to_ascii_uppercase() {
        b'B' => b"DN".to_vec(),
        b'Z' => b"EQ".to_vec(),
        b'J' => b"IL".to_vec(),
        b'X' => b"ACDEFGHIKLMNPQRSTVWY".to_vec(),
        c if b"ACDEFGHIKLMNPQRSTVWY*".contains(&c) => vec![c],
        _ => return None,
    })
}

/// A fresh seed for the random methods: the clock, so every run differs.
fn fresh_seed() -> u64 {
    std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .map_or(1, |d| d.as_nanos() as u64)
}

/// Write DNA for `protein`: each residue becomes a codon from `table`, chosen by
/// `method` (the random methods differ every run; weighted random follows the table's
/// frequencies exactly). Gaps (`-`) are skipped;
/// `B`, `Z`, `J` and `X` pick among the codons of the amino acids they may be; `U`
/// and `O` cannot be back-translated. `add_stop` appends a stop codon (the table's
/// choice by the same method) when the protein does not end in one.
pub fn reverse_translate(
    protein: &[u8],
    table: &CodonTable,
    method: ReverseMethod,
    add_stop: bool,
) -> Result<Vec<u8>, String> {
    reverse_translate_seeded(protein, table, method, fresh_seed(), add_stop)
}

/// [`reverse_translate`], then swap synonymous codons to meet `opts` (a GC target, restriction
/// sites to leave out, direct repeats to leave out; see [`crate::codon_optimize`]). With no
/// constraint on, this is exactly [`reverse_translate`]. The protein is never changed.
pub fn reverse_translate_optimized(
    protein: &[u8],
    table: &CodonTable,
    method: ReverseMethod,
    add_stop: bool,
    opts: &crate::codon_optimize::OptimizeOptions,
) -> Result<(Vec<u8>, crate::codon_optimize::OptimizeReport), String> {
    let mut dna = reverse_translate(protein, table, method, add_stop)?;
    if !opts.is_active() {
        let s = crate::codon_optimize::standing(&dna, opts);
        return Ok((
            dna,
            crate::codon_optimize::OptimizeReport {
                before: s,
                after: s,
                codons_changed: 0,
            },
        ));
    }
    // The amino acids each codon position may stand for (an ambiguity code allows several).
    let mut positions: Vec<Vec<u8>> = Vec::new();
    let mut last_stop = false;
    for &aa in protein.iter().filter(|&&a| a != b'-') {
        let aas = expand(aa).ok_or_else(|| format!("`{}` is not an amino-acid code", aa as char))?;
        last_stop = aas == [b'*'];
        positions.push(aas);
    }
    if add_stop && !last_stop {
        positions.push(vec![b'*']);
    }
    let choices: Vec<Vec<crate::codon_optimize::Choice>> = positions
        .iter()
        .map(|aas| {
            let mut out = Vec::new();
            for &aa in aas {
                let cands = table.codons_for(aa);
                let top = cands.iter().map(|c| c.per_thousand).fold(0.0_f64, f64::max);
                for c in cands {
                    let b = c.codon.as_bytes();
                    if b.len() == 3 {
                        out.push(crate::codon_optimize::Choice {
                            codon: [b[0], b[1], b[2]],
                            relative: if top > 0.0 { c.per_thousand / top } else { 1.0 },
                        });
                    }
                }
            }
            out
        })
        .collect();
    let report = crate::codon_optimize::optimize(&mut dna, &choices, opts);
    Ok((dna, report))
}

/// [`reverse_translate`] with the random generator's seed fixed (for repeatable tests).
fn reverse_translate_seeded(
    protein: &[u8],
    table: &CodonTable,
    method: ReverseMethod,
    seed: u64,
    add_stop: bool,
) -> Result<Vec<u8>, String> {
    let mut rng = Rng(seed);
    let mut out: Vec<u8> = Vec::with_capacity(protein.len() * 3 + 3);
    let pick = |rng: &mut Rng, aas: &[u8]| -> Result<&CodonUsage, String> {
        let cands: Vec<&CodonUsage> = aas.iter().flat_map(|&a| table.codons_for(a)).collect();
        if cands.is_empty() {
            return Err(format!("the table has no codon for {}", aas[0] as char));
        }
        Ok(match method {
            ReverseMethod::Random => cands[rng.below(cands.len())],
            ReverseMethod::MostFrequent => cands
                .iter()
                .copied()
                .max_by(|a, b| {
                    a.per_thousand
                        .total_cmp(&b.per_thousand)
                        .then_with(|| b.codon.cmp(&a.codon))
                })
                .expect("non-empty"),
            ReverseMethod::LeastFrequent => cands
                .iter()
                .copied()
                .min_by(|a, b| {
                    a.per_thousand
                        .total_cmp(&b.per_thousand)
                        .then_with(|| a.codon.cmp(&b.codon))
                })
                .expect("non-empty"),
            ReverseMethod::WeightedRandom => {
                let total: f64 = cands.iter().map(|c| c.per_thousand).sum();
                if total <= 0.0 {
                    cands[rng.below(cands.len())]
                } else {
                    let mut x = rng.unit() * total;
                    let mut chosen = cands[cands.len() - 1];
                    for c in &cands {
                        if x < c.per_thousand {
                            chosen = c;
                            break;
                        }
                        x -= c.per_thousand;
                    }
                    chosen
                }
            }
        })
    };
    let mut last_stop = false;
    for &aa in protein {
        if aa == b'-' {
            continue;
        }
        let aas = expand(aa).ok_or_else(|| match aa.to_ascii_uppercase() {
            b'U' | b'O' => format!(
                "{} (selenocysteine / pyrrolysine) cannot be back-translated with the standard code",
                aa as char
            ),
            _ => format!("`{}` is not an amino-acid code", aa as char),
        })?;
        last_stop = aas == [b'*'];
        out.extend_from_slice(pick(&mut rng, &aas)?.codon.as_bytes());
    }
    if add_stop && !last_stop {
        out.extend_from_slice(pick(&mut rng, b"*")?.codon.as_bytes());
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn table(key: &str) -> CodonTable {
        builtin_tables()
            .into_iter()
            .find(|t| t.key == key)
            .unwrap_or_else(|| panic!("{key} ships"))
    }

    fn back(dna: &[u8]) -> Vec<u8> {
        dna.chunks(3).map(|c| codon_aa(c).unwrap()).collect()
    }

    #[test]
    fn the_standard_code_is_right() {
        assert_eq!(codon_aa(b"ATG"), Some(b'M'));
        assert_eq!(codon_aa(b"TGG"), Some(b'W'));
        assert_eq!(codon_aa(b"TAA"), Some(b'*'));
        assert_eq!(codon_aa(b"GGC"), Some(b'G'));
        assert_eq!(codon_aa(b"CTG"), Some(b'L'));
        assert_eq!(codon_aa(b"AAA"), Some(b'K'));
        assert_eq!(codon_aa(b"NNN"), None);
        assert_eq!(codon_aa(b"AT"), None);
    }

    #[test]
    fn the_six_shipped_tables_are_complete_and_sane() {
        let all = builtin_tables();
        let keys: Vec<&str> = all.iter().map(|t| t.key.as_str()).collect();
        assert_eq!(
            keys,
            ["human", "mouse", "rat", "cho", "ecoli", "nbenthamiana"]
        );
        for t in &all {
            assert_eq!(t.codons.len(), 64, "{}", t.key);
            let total: f64 = t.codons.iter().map(|c| c.per_thousand).sum();
            assert!((total - 1000.0).abs() < 8.0, "{} sums to {total}", t.key);
            assert!(t.taxon.is_some() && !t.name.is_empty());
        }
        // Well-known facts: human Leu is mostly CTG; E. coli Leu is mostly CTG too, and
        // its Arg uses CGT/CGC far more than AGG.
        let human = table("human");
        let leu = human.codons_for(b'L');
        let top = leu
            .iter()
            .max_by(|a, b| a.per_thousand.total_cmp(&b.per_thousand))
            .unwrap();
        assert_eq!(top.codon, "CTG");
        let ecoli = table("ecoli");
        let get = |c: &str| {
            ecoli
                .codons
                .iter()
                .find(|x| x.codon == c)
                .unwrap()
                .per_thousand
        };
        assert!(get("CGT") > 4.0 * get("AGG"));
    }

    #[test]
    fn a_table_round_trips_through_csv() {
        let t = table("rat");
        let again = parse_tables(&t.to_csv()).unwrap();
        assert_eq!(again, vec![t]);
        assert!(parse_tables("table,codon,aa,per_thousand,count\nx,ATG,M,1,1\n").is_err());
    }

    #[test]
    fn a_kazusa_page_is_read() {
        // The shape of the real page: four codons a row, counts in brackets, with a
        // space inside the bracket for short counts.
        let mut rows = String::new();
        let t = table("human");
        for c in &t.codons {
            rows.push_str(&format!(
                "{} {} 0.50 {:4.1} ({:>6})  ",
                c.codon.replace('T', "U"),
                c.aa as char,
                c.per_thousand,
                c.count
            ));
        }
        let html = format!(
            "<HTML><STRONG><i>Homo sapiens </i>[gbpri]: 93487 CDS's</STRONG>\n<PRE>\n{rows}\n</PRE></HTML>"
        );
        let parsed = CodonTable::from_kazusa_html(&html, "9606", 9606).unwrap();
        assert_eq!(parsed.name, "Homo sapiens");
        assert_eq!(parsed.taxon, Some(9606));
        assert_eq!(parsed.codons.len(), 64);
        assert_eq!(parsed.codons[0].codon, "TTT");
        assert!(CodonTable::from_kazusa_html("<html>nothing</html>", "1", 1).is_err());
    }

    #[test]
    fn most_and_least_frequent_pick_the_extremes() {
        let t = table("human");
        let most = reverse_translate_seeded(b"MKLWR", &t, ReverseMethod::MostFrequent, 1, false).unwrap();
        assert_eq!(String::from_utf8(most.clone()).unwrap(), "ATGAAGCTGTGGAGA");
        assert_eq!(back(&most), b"MKLWR");
        let least = reverse_translate_seeded(b"L", &t, ReverseMethod::LeastFrequent, 1, false).unwrap();
        assert_eq!(least, b"CTA", "the rarest human Leu codon");
        // Methionine and tryptophan have one codon whatever the method.
        for m in [ReverseMethod::Random, ReverseMethod::WeightedRandom] {
            assert_eq!(
                reverse_translate_seeded(b"MW", &t, m, 9, false).unwrap(),
                b"ATGTGG"
            );
        }
    }

    #[test]
    fn random_methods_are_repeatable_and_weighted_follows_usage() {
        let t = table("human");
        let leu = vec![b'L'; 4000];
        let a = reverse_translate_seeded(&leu, &t, ReverseMethod::WeightedRandom, 7, false).unwrap();
        let b = reverse_translate_seeded(&leu, &t, ReverseMethod::WeightedRandom, 7, false).unwrap();
        let c = reverse_translate_seeded(&leu, &t, ReverseMethod::WeightedRandom, 8, false).unwrap();
        assert_eq!(a, b, "the same seed gives the same DNA");
        assert_ne!(a, c);
        assert_eq!(back(&a), leu);
        let share = |dna: &[u8], codon: &str| {
            dna.chunks(3).filter(|x| *x == codon.as_bytes()).count() as f64 / 4000.0
        };
        // CTG is 39.6 of Leu's 100.2 per thousand: about 40% of the codons.
        assert!(
            (share(&a, "CTG") - 0.395).abs() < 0.04,
            "{}",
            share(&a, "CTG")
        );
        // Uniform picks each of the six Leu codons about a sixth of the time.
        let u = reverse_translate_seeded(&leu, &t, ReverseMethod::Random, 3, false).unwrap();
        assert!((share(&u, "CTG") - 1.0 / 6.0).abs() < 0.04);
        assert!((share(&u, "TTA") - 1.0 / 6.0).abs() < 0.04);
    }

    #[test]
    fn stops_gaps_ambiguity_codes_and_bad_letters() {
        let t = table("ecoli");
        let dna = reverse_translate_seeded(b"M-K*", &t, ReverseMethod::MostFrequent, 1, false).unwrap();
        assert_eq!(dna.len(), 9, "the gap is skipped");
        assert_eq!(back(&dna), b"MK*");
        // add_stop appends one only when the protein lacks it.
        let with = reverse_translate_seeded(b"MK", &t, ReverseMethod::MostFrequent, 1, true).unwrap();
        assert_eq!(back(&with), b"MK*");
        let kept = reverse_translate_seeded(b"MK*", &t, ReverseMethod::MostFrequent, 1, true).unwrap();
        assert_eq!(kept.len(), 9);
        // B is D or N; X is anything; each yields a codon of one of them.
        let b = reverse_translate_seeded(b"B", &t, ReverseMethod::Random, 5, false).unwrap();
        assert!(matches!(back(&b)[0], b'D' | b'N'));
        assert!(reverse_translate_seeded(b"X", &t, ReverseMethod::Random, 5, false).is_ok());
        assert!(reverse_translate_seeded(b"U", &t, ReverseMethod::Random, 5, false).is_err());
        assert!(reverse_translate_seeded(b"M1", &t, ReverseMethod::Random, 5, false).is_err());
    }

    #[test]
    fn method_words_parse() {
        for (m, _, _) in ReverseMethod::ALL {
            assert_eq!(ReverseMethod::parse(m.word()), Some(m));
        }
        assert_eq!(
            ReverseMethod::parse("Weighted random"),
            Some(ReverseMethod::WeightedRandom)
        );
        assert_eq!(
            ReverseMethod::parse("least-frequent"),
            Some(ReverseMethod::LeastFrequent)
        );
        assert_eq!(ReverseMethod::parse("whatever"), None);
    }
}
