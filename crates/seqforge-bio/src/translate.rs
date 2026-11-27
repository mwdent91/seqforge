//! DNA → protein translation (standard genetic code, NCBI table 1).
//!
//! Translation is **derived, read-only data** (ROADMAP decision 8): a pure
//! function of DNA + frame + strand, computed on demand, never stored on
//! `core`, never on the mutation/undo path, never serialized. The GUI shows it
//! for CDS features; the `seqforge translate` CLI command exposes it for files.

use seqforge_core::Strand;

/// Concrete bases an IUPAC nucleotide code stands for (uppercase; `U`→`T`).
/// Returns an empty slice for gaps / unknown bytes so the caller yields `X`.
fn iupac_bases(b: u8) -> &'static [u8] {
    match b.to_ascii_uppercase() {
        b'A' => b"A",
        b'C' => b"C",
        b'G' => b"G",
        b'T' | b'U' => b"T",
        b'R' => b"AG",
        b'Y' => b"CT",
        b'S' => b"CG",
        b'W' => b"AT",
        b'K' => b"GT",
        b'M' => b"AC",
        b'B' => b"CGT",
        b'D' => b"AGT",
        b'H' => b"ACT",
        b'V' => b"ACG",
        b'N' => b"ACGT",
        _ => b"",
    }
}

/// Map a codon to its amino acid, resolving IUPAC ambiguity by consensus: expand
/// each position to its possible bases, translate every concrete combination,
/// and return the amino acid only if they all agree — otherwise `X` (the
/// EMBOSS/BioPython convention). So `GGN`→`G`, `CTN`→`L`, `MGR`→`R`, `TAR`→`*`,
/// but a codon spanning two amino acids (`RAT` = Asn|Asp) → `X`. A base that
/// isn't a valid IUPAC code (gap, `N`-adjacent junk) also yields `X`.
fn codon_to_aa(codon: &[u8]) -> u8 {
    let (b0, b1, b2) = (
        iupac_bases(codon[0]),
        iupac_bases(codon[1]),
        iupac_bases(codon[2]),
    );
    if b0.is_empty() || b1.is_empty() || b2.is_empty() {
        return b'X';
    }
    let mut consensus: Option<u8> = None;
    for &x in b0 {
        for &y in b1 {
            for &z in b2 {
                let aa = concrete_codon_to_aa(x, y, z);
                match consensus {
                    None => consensus = Some(aa),
                    Some(prev) if prev == aa => {}
                    Some(_) => return b'X', // maps to >1 amino acid
                }
            }
        }
    }
    consensus.unwrap_or(b'X')
}

/// Standard genetic code (NCBI transl_table 1) over **concrete** bases only —
/// the three args are unambiguous uppercase `A`/`C`/`G`/`T` (the caller expands
/// IUPAC codes and normalizes `U`→`T` before calling).
fn concrete_codon_to_aa(a: u8, b: u8, c: u8) -> u8 {
    let c = [a, b, c];
    match &c {
        b"TTT" | b"TTC" => b'F',
        b"TTA" | b"TTG" | b"CTT" | b"CTC" | b"CTA" | b"CTG" => b'L',
        b"ATT" | b"ATC" | b"ATA" => b'I',
        b"ATG" => b'M',
        b"GTT" | b"GTC" | b"GTA" | b"GTG" => b'V',
        b"TCT" | b"TCC" | b"TCA" | b"TCG" | b"AGT" | b"AGC" => b'S',
        b"CCT" | b"CCC" | b"CCA" | b"CCG" => b'P',
        b"ACT" | b"ACC" | b"ACA" | b"ACG" => b'T',
        b"GCT" | b"GCC" | b"GCA" | b"GCG" => b'A',
        b"TAT" | b"TAC" => b'Y',
        b"TAA" | b"TAG" | b"TGA" => b'*',
        b"CAT" | b"CAC" => b'H',
        b"CAA" | b"CAG" => b'Q',
        b"AAT" | b"AAC" => b'N',
        b"AAA" | b"AAG" => b'K',
        b"GAT" | b"GAC" => b'D',
        b"GAA" | b"GAG" => b'E',
        b"TGT" | b"TGC" => b'C',
        b"TGG" => b'W',
        b"CGT" | b"CGC" | b"CGA" | b"CGG" | b"AGA" | b"AGG" => b'R',
        b"GGT" | b"GGC" | b"GGA" | b"GGG" => b'G',
        _ => b'X',
    }
}

/// Translate `seq` to a protein string.
///
/// - `strand`: [`Strand::Reverse`] translates the reverse complement (5'→3' on
///   the bottom strand); anything else translates `seq` as given.
/// - `codon_start`: the GenBank convention — `1`, `2`, or `3` — the 1-based
///   position (after strand handling) of the first base of the first codon.
///   Values outside `1..=3` are clamped into range.
///
/// Stop codons render as `*` and are included (callers decide whether to trim).
/// A trailing partial codon is dropped.
pub fn translate(seq: &[u8], strand: Strand, codon_start: usize) -> String {
    let oriented = match strand {
        Strand::Reverse => crate::reverse_complement(seq),
        _ => seq.to_vec(),
    };
    let offset = codon_start.clamp(1, 3) - 1;
    if oriented.len() <= offset {
        return String::new();
    }
    oriented[offset..]
        .chunks_exact(3)
        .map(|codon| codon_to_aa(codon) as char)
        .collect()
}

/// One codon read past the end of a CDS by [`cds_run_on`]. `mid` is the
/// **forward-strand** 0-based position of the codon's middle base (the same
/// anchor the viewer uses for amino-acid glyphs); `aa` is the residue, `'*'` for
/// a stop.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RunOnCodon {
    pub mid: usize,
    pub aa: char,
}

/// Translation continued past the 3' end of a CDS until the next stop codon.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct RunOn {
    /// Codons beyond the CDS in reading order, including the terminating stop
    /// when `stopped`. Empty when the CDS already ends in a stop codon.
    pub codons: Vec<RunOnCodon>,
    /// Whether a stop codon ended the run (vs. running off the end of a linear
    /// molecule, or a full lap of a circular one).
    pub stopped: bool,
}

/// Continue translating a CDS past its end until a stop codon.
///
/// The CDS occupies forward `[start, start + len)`, is read on `strand` from
/// `codon_start` (GenBank 1..=3), and is assumed **non-wrapping** (spliced and
/// origin-wrapping CDS features have no single linear frame; callers omit
/// them). If the last whole codon of the CDS is already a stop, nothing is
/// added. A trailing partial codon is completed with the bases that follow it.
///
/// On a linear molecule the run stops at the sequence end; on a circular one it
/// crosses the origin and stops after at most one lap.
pub fn cds_run_on(
    seq: &[u8],
    start: usize,
    len: usize,
    strand: Strand,
    codon_start: usize,
    circular: bool,
) -> RunOn {
    let l = seq.len();
    if l < 3 || len == 0 || start + len > l {
        return RunOn::default();
    }
    let offset = codon_start.clamp(1, 3) - 1;
    if len <= offset {
        return RunOn::default();
    }
    let n_full = (len - offset) / 3;
    let reverse = matches!(strand, Strand::Reverse);
    let end = start + len;

    // Forward start of the k-th codon's three bases (may fall outside `0..l`).
    let triple_start = |k: usize| -> isize {
        if reverse {
            end as isize - offset as isize - 3 * k as isize - 3
        } else {
            (start + offset + 3 * k) as isize
        }
    };
    // Read codon `k`; `None` if it runs off a linear molecule.
    let codon = |k: usize| -> Option<RunOnCodon> {
        let t = triple_start(k);
        if !circular && (t < 0 || t as usize + 3 > l) {
            return None;
        }
        // One lap at most: codons from the frame start must stay distinct bases,
        // so the run never re-reads the CDS it is continuing.
        if circular && offset + 3 * (k + 1) > l {
            return None;
        }
        let bases: Vec<u8> = (0..3)
            .map(|i| seq[(t + i).rem_euclid(l as isize) as usize])
            .collect();
        let aa = translate(&bases, strand, 1).chars().next()?;
        Some(RunOnCodon {
            mid: (t + 1).rem_euclid(l as isize) as usize,
            aa,
        })
    };

    if n_full > 0 && codon(n_full - 1).is_some_and(|c| c.aa == '*') {
        return RunOn::default();
    }

    let mut out = RunOn::default();
    // Never read more than one lap (3 * codons <= l).
    let mut k = n_full;
    while let Some(c) = codon(k) {
        out.codons.push(c);
        if c.aa == '*' {
            out.stopped = true;
            break;
        }
        k += 1;
    }
    out
}

/// An open reading frame located by [`find_orfs`]. Coordinates are always on
/// the **forward** strand (0-based, half-open) and include the stop codon, so an
/// ORF can be annotated as a CDS feature directly. Translation is derived data
/// (decision 8) — ORFs are *not* stored; this is a pure analysis.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Orf {
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// Reading frame within the oriented strand: 1, 2, or 3.
    pub frame: usize,
    /// Number of amino acids (Met through the last residue before the stop).
    pub aa_len: usize,
}

/// Scan a protein string for ORFs, returning `(start_aa_idx, stop_aa_idx)` pairs
/// where `stop_aa_idx` is the `*` position.
///
/// - `met_to_stop`: each ORF runs from the first `M` after a stop (or sequence
///   start) to the next `*` — the standard "longest ORF from the first Met".
/// - otherwise (`stop_to_stop`): each inter-stop segment is an ORF regardless of
///   a start codon.
fn scan_orf_indices(protein: &str, met_to_stop: bool) -> Vec<(usize, usize)> {
    let mut orfs = Vec::new();
    if met_to_stop {
        let mut current_met: Option<usize> = None;
        for (i, ch) in protein.char_indices() {
            if ch == '*' {
                if let Some(m) = current_met.take() {
                    orfs.push((m, i));
                }
            } else if ch == 'M' && current_met.is_none() {
                current_met = Some(i);
            }
        }
    } else {
        let mut seg_start = 0usize;
        for (i, ch) in protein.char_indices() {
            if ch == '*' {
                orfs.push((seg_start, i));
                seg_start = i + 1;
            }
        }
    }
    orfs
}

/// Find open reading frames in all 3 forward frames (and 3 reverse frames when
/// `include_reverse`). `min_aa` filters by protein length; `met_to_stop`
/// selects Met→stop (default) vs stop→stop. Results are forward-coordinate and
/// sorted by position — ready to render as lanes or annotate as CDS features.
pub fn find_orfs(seq: &[u8], min_aa: usize, met_to_stop: bool, include_reverse: bool) -> Vec<Orf> {
    let len = seq.len();
    let strands: &[Strand] = if include_reverse {
        &[Strand::Forward, Strand::Reverse]
    } else {
        &[Strand::Forward]
    };
    let mut orfs = Vec::new();
    for &strand in strands {
        let oriented = match strand {
            Strand::Reverse => crate::reverse_complement(seq),
            _ => seq.to_vec(),
        };
        for offset in 0..3usize {
            let protein = translate(&oriented, Strand::Forward, offset + 1);
            for (m, t) in scan_orf_indices(&protein, met_to_stop) {
                let aa_len = t - m;
                if aa_len < min_aa {
                    continue;
                }
                // Oriented-strand nt span (include the stop codon).
                let o_start = offset + 3 * m;
                let o_end = (offset + 3 * (t + 1)).min(len);
                // Map back to forward coordinates for reverse-strand ORFs.
                let (start, end) = match strand {
                    Strand::Reverse => (len - o_end, len - o_start),
                    _ => (o_start, o_end),
                };
                orfs.push(Orf {
                    start,
                    end,
                    strand,
                    frame: offset + 1,
                    aa_len,
                });
            }
        }
    }
    orfs.sort_by_key(|o| (o.start, o.end));
    orfs
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn forward_start_codon_and_stop() {
        // ATG AAA TAA → M K *
        assert_eq!(translate(b"ATGAAATAA", Strand::Forward, 1), "MK*");
    }

    #[test]
    fn trailing_partial_codon_dropped() {
        // ATG AA → M (the dangling "AA" is ignored)
        assert_eq!(translate(b"ATGAA", Strand::Forward, 1), "M");
    }

    #[test]
    fn codon_start_offsets_frame() {
        // codon_start=2 skips the leading G: ATG AAA → M K
        assert_eq!(translate(b"GATGAAA", Strand::Forward, 2), "MK");
    }

    #[test]
    fn reverse_strand_translates_bottom_strand() {
        // revcomp("TTATTTCAT") = "ATGAAATAA" → M K *
        assert_eq!(translate(b"TTATTTCAT", Strand::Reverse, 1), "MK*");
    }

    #[test]
    fn fully_ambiguous_codon_is_x() {
        assert_eq!(translate(b"NNN", Strand::Forward, 1), "X");
    }

    #[test]
    fn unambiguous_degenerate_codons_resolve() {
        // Four-fold degenerate boxes: the wobble base is irrelevant.
        assert_eq!(translate(b"GGN", Strand::Forward, 1), "G"); // Gly
        assert_eq!(translate(b"CTN", Strand::Forward, 1), "L"); // Leu
        assert_eq!(translate(b"TCN", Strand::Forward, 1), "S"); // Ser
        assert_eq!(translate(b"ACN", Strand::Forward, 1), "T"); // Thr
        // Leucine also via YTR (CTA/CTG/TTA/TTG).
        assert_eq!(translate(b"YTR", Strand::Forward, 1), "L");
        // Arginine via MGR (AGA/AGG/CGA/CGG).
        assert_eq!(translate(b"MGR", Strand::Forward, 1), "R");
        // Both stop codons in the box → still a stop.
        assert_eq!(translate(b"TAR", Strand::Forward, 1), "*"); // TAA/TAG
    }

    #[test]
    fn ambiguity_spanning_two_amino_acids_is_x() {
        // RAT = AAT (Asn) | GAT (Asp) → ambiguous → X.
        assert_eq!(translate(b"RAT", Strand::Forward, 1), "X");
    }

    #[test]
    fn find_orf_forward_met_to_stop() {
        // ATG AAA AAA TAA = M K K * → one ORF, 3 aa, frame 1, forward.
        let orfs = find_orfs(b"ATGAAAAAATAA", 1, true, false);
        assert_eq!(orfs.len(), 1);
        let o = &orfs[0];
        assert_eq!((o.start, o.end), (0, 12));
        assert_eq!(o.strand, Strand::Forward);
        assert_eq!(o.frame, 1);
        assert_eq!(o.aa_len, 3);
    }

    #[test]
    fn find_orf_min_length_filters() {
        // The 3-aa ORF above is excluded when min_aa = 4.
        assert!(find_orfs(b"ATGAAAAAATAA", 4, true, false).is_empty());
    }

    #[test]
    fn find_orf_reverse_strand_maps_to_forward_coords() {
        // revcomp = ATGAAATAA (M K *). The ORF lives on the reverse strand but
        // its coordinates are reported on the forward strand.
        let fwd = crate::reverse_complement(b"ATGAAATAA");
        let orfs = find_orfs(&fwd, 1, true, true);
        let rev: Vec<_> = orfs
            .iter()
            .filter(|o| o.strand == Strand::Reverse)
            .collect();
        assert_eq!(rev.len(), 1);
        assert_eq!((rev[0].start, rev[0].end), (0, fwd.len()));
        assert_eq!(rev[0].aa_len, 2); // M K (stop excluded)
    }

    fn run_on_aas(r: &RunOn) -> String {
        r.codons.iter().map(|c| c.aa).collect()
    }

    #[test]
    fn run_on_forward_reads_to_next_stop() {
        // CDS = ATG AAA (0..6); beyond: GGG CCC TAA.
        let seq = b"ATGAAAGGGCCCTAAGG";
        let r = cds_run_on(seq, 0, 6, Strand::Forward, 1, false);
        assert_eq!(run_on_aas(&r), "GP*");
        assert!(r.stopped);
        // Middle-base columns of GGG (6..9), CCC (9..12), TAA (12..15).
        assert_eq!(
            r.codons.iter().map(|c| c.mid).collect::<Vec<_>>(),
            vec![7, 10, 13]
        );
    }

    #[test]
    fn run_on_is_empty_when_cds_already_ends_in_stop() {
        let r = cds_run_on(b"ATGAAATAAGGG", 0, 9, Strand::Forward, 1, false);
        assert!(r.codons.is_empty());
    }

    #[test]
    fn run_on_completes_a_partial_trailing_codon() {
        // CDS 0..7 = ATG AAA + a dangling G, which the next codon (6..9) completes.
        let seq = b"ATGAAAGGGTAA";
        let r = cds_run_on(seq, 0, 7, Strand::Forward, 1, false);
        // Codon at 6..9 = GGG (G), then TAA.
        assert_eq!(run_on_aas(&r), "G*");
    }

    #[test]
    fn run_on_without_stop_runs_to_linear_end() {
        let r = cds_run_on(b"ATGAAAGGGCCCGG", 0, 6, Strand::Forward, 1, false);
        assert_eq!(run_on_aas(&r), "GP"); // trailing "GG" is a partial codon
        assert!(!r.stopped);
    }

    #[test]
    fn run_on_reverse_strand_extends_leftward() {
        // Oriented (reverse-strand) reading: ATG AAA GGG CCC TAA; the forward
        // text is its reverse complement, TTA GGG CCC TTT CAT.
        let fwd = crate::reverse_complement(b"ATGAAAGGGCCCTAA");
        assert_eq!(&fwd[..], b"TTAGGGCCCTTTCAT");
        // The CDS (ATG AAA) sits at forward 9..15.
        let r = cds_run_on(&fwd, 9, 6, Strand::Reverse, 1, false);
        assert_eq!(run_on_aas(&r), "GP*");
        assert!(r.stopped);
        // GGG at forward 6..9 → mid 7; CCC at 3..6 → 4; TAA at 0..3 → 1.
        assert_eq!(
            r.codons.iter().map(|c| c.mid).collect::<Vec<_>>(),
            vec![7, 4, 1]
        );
    }

    #[test]
    fn run_on_crosses_the_origin_on_a_circle_and_is_lap_bounded() {
        // CDS ATG AAA at 0..6 on a 12-nt circle: next codons GGG, CCC, then the
        // lap is exhausted (no stop) → bounded, not infinite.
        let r = cds_run_on(b"ATGAAAGGGCCC", 0, 6, Strand::Forward, 1, true);
        assert_eq!(run_on_aas(&r), "GP");
        assert!(!r.stopped);
        // A CDS near the end reads across the origin: ATG at 9..12, then AAA TAA.
        let seq = b"AAATAAGGGATG";
        let r = cds_run_on(seq, 9, 3, Strand::Forward, 1, true);
        assert_eq!(run_on_aas(&r), "K*");
        assert_eq!(r.codons[0].mid, 1); // wrapped to column 1
    }

    #[test]
    fn u_treated_as_t() {
        assert_eq!(translate(b"AUG", Strand::Forward, 1), "M");
    }
}
