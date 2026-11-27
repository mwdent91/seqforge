//! Pairwise alignment (global or local) and alignment of several sequences to one
//! reference.
//!
//! Both use the same scores and affine gap costs as the multiple alignment
//! ([`AlignParams`]):
//!
//! * **Global** is Needleman–Wunsch with Gotoh's affine gaps — the same dynamic
//!   program the multiple alignment uses to join two groups, here on two single
//!   sequences. End gaps are free unless `free_end_gaps` is off.
//! * **Local** is Smith–Waterman with Gotoh's affine gaps: only the best-scoring
//!   stretch is aligned, and the rest of each sequence is left out (each row's
//!   [`Alignment::spans`] says which stretch it shows).
//! * **To a reference** aligns every other sequence to the reference on its own and
//!   stacks the results on the reference's columns (a "star" alignment). A base a
//!   sequence has and the reference lacks becomes extra columns, shared by every
//!   sequence that has an insertion there. Sequences are never aligned to each
//!   other, so they can disagree where the reference is silent.

use crate::align::{
    AlignMode, AlignParams, Alignment, GAP, MAX_CELLS, MAX_SEQUENCES, Op, align_profiles_big,
    normalise, profile_of, sub_score,
};
use crate::matrix::{IDX_N, sym_index};

const NEG: f32 = f32::MIN / 4.0;

/// A named sequence.
pub type Named = (String, Vec<u8>);

/// Check a request for sequences and normalise them.
fn prepare(seqs: &[Named], min: usize, p: &AlignParams) -> Result<Vec<Vec<u8>>, String> {
    if seqs.len() < min {
        return Err(if min == 2 {
            "an alignment needs at least two sequences".to_string()
        } else {
            format!("needs at least {min} sequences")
        });
    }
    if seqs.len() > MAX_SEQUENCES {
        return Err(format!(
            "too many sequences to align ({}; the limit is {MAX_SEQUENCES})",
            seqs.len()
        ));
    }
    let cleaned: Vec<Vec<u8>> = seqs
        .iter()
        .map(|(_, s)| normalise(s, p.molecule()))
        .collect();
    if let Some(i) = cleaned.iter().position(Vec::is_empty) {
        return Err(format!("{:?} has no sequence to align", seqs[i].0));
    }
    Ok(cleaned)
}

fn too_long(a: usize, b: usize) -> String {
    format!(
        "these sequences are too long for a local alignment ({a} × {b} bases; the limit is about 8,000 bases each). A global alignment takes longer ones"
    )
}

/// The two rows a path describes.
fn rows_from_path(a: &[u8], b: &[u8], path: &[Op]) -> (Vec<u8>, Vec<u8>) {
    let (mut ra, mut rb) = (
        Vec::with_capacity(path.len()),
        Vec::with_capacity(path.len()),
    );
    let (mut i, mut j) = (0, 0);
    for op in path {
        match op {
            Op::Both => {
                ra.push(a[i]);
                rb.push(b[j]);
                i += 1;
                j += 1;
            }
            Op::OnlyA => {
                ra.push(a[i]);
                rb.push(GAP);
                i += 1;
            }
            Op::OnlyB => {
                ra.push(GAP);
                rb.push(b[j]);
                j += 1;
            }
        }
    }
    (ra, rb)
}

/// The best local alignment of `a` and `b`: its path and where it starts and ends.
struct Local {
    path: Vec<Op>,
    a: (usize, usize),
    b: (usize, usize),
}

/// Smith–Waterman with affine gaps (Gotoh). `None` when nothing scores above zero.
fn local_align(p: &AlignParams, a: &[u8], b: &[u8]) -> Result<Option<Local>, String> {
    let (n, m) = (a.len(), b.len());
    if n.saturating_mul(m) > MAX_CELLS {
        return Err(too_long(n, m));
    }
    let open = p.gap_open as f32;
    let ext = p.gap_extend as f32;
    let w = m + 1;
    // Traceback, one byte a cell: bits 0-1 where M came from (0 = a fresh start,
    // 1 = M, 2 = X, 3 = Y), bit 2 where X came from (0 = M, 1 = X), bit 3 for Y.
    // X consumes a base of `a` (a gap in `b`); Y a base of `b`.
    let mut tb = vec![0u8; (n + 1) * w];
    let ai: Vec<usize> = a.iter().map(|&x| sym_index(x).unwrap_or(IDX_N)).collect();
    let bi: Vec<usize> = b.iter().map(|&x| sym_index(x).unwrap_or(IDX_N)).collect();
    let (mut m_prev, mut x_prev, mut y_prev) = (vec![NEG; w], vec![NEG; w], vec![NEG; w]);
    let (mut m_cur, mut x_cur, mut y_cur) = (vec![NEG; w], vec![NEG; w], vec![NEG; w]);
    let mut best = (0.0f32, 0usize, 0usize);
    for i in 1..=n {
        m_cur[0] = NEG;
        x_cur[0] = NEG;
        y_cur[0] = NEG;
        for j in 1..=m {
            let s = sub_score(p, ai[i - 1], bi[j - 1]);
            let diag = [m_prev[j - 1], x_prev[j - 1], y_prev[j - 1]];
            let (mut from, mut base) = (0u8, 0.0f32);
            for (k, &v) in diag.iter().enumerate() {
                if v > base {
                    base = v;
                    from = k as u8 + 1;
                }
            }
            let v = base + s;
            m_cur[j] = if v > 0.0 { v } else { NEG };
            if v <= 0.0 {
                from = 0;
            }
            let (fx, vx) = if m_prev[j] + open + ext >= x_prev[j] + ext {
                (0u8, m_prev[j] + open + ext)
            } else {
                (1, x_prev[j] + ext)
            };
            x_cur[j] = vx;
            let (fy, vy) = if m_cur[j - 1] + open + ext >= y_cur[j - 1] + ext {
                (0u8, m_cur[j - 1] + open + ext)
            } else {
                (1, y_cur[j - 1] + ext)
            };
            y_cur[j] = vy;
            tb[i * w + j] = from | (fx << 2) | (fy << 3);
            if m_cur[j] > best.0 {
                best = (m_cur[j], i, j);
            }
        }
        std::mem::swap(&mut m_prev, &mut m_cur);
        std::mem::swap(&mut x_prev, &mut x_cur);
        std::mem::swap(&mut y_prev, &mut y_cur);
    }
    if best.0 <= 0.0 {
        return Ok(None);
    }
    let (_, ei, ej) = best;
    let (mut i, mut j, mut state) = (ei, ej, 0u8);
    let mut path = Vec::new();
    loop {
        let cell = tb[i * w + j];
        match state {
            0 => {
                path.push(Op::Both);
                i -= 1;
                j -= 1;
                match cell & 3 {
                    0 => break,
                    1 => state = 0,
                    2 => state = 1,
                    _ => state = 2,
                }
            }
            1 => {
                path.push(Op::OnlyA);
                i -= 1;
                state = if cell & 4 == 0 { 0 } else { 1 };
            }
            _ => {
                path.push(Op::OnlyB);
                j -= 1;
                state = if cell & 8 == 0 { 0 } else { 2 };
            }
        }
    }
    path.reverse();
    Ok(Some(Local {
        path,
        a: (i, ei),
        b: (j, ej),
    }))
}

/// One sequence laid against the reference: for each reference position the base
/// (or a gap) it has there, and the bases it inserts before each position.
struct Placed {
    at: Vec<u8>,
    before: Vec<Vec<u8>>,
    span: (usize, usize),
}

/// Align `b` to the reference `a` (already normalized), globally or locally.
fn place(p: &AlignParams, a: &[u8], b: &[u8]) -> Result<Placed, String> {
    let l = a.len();
    let mut placed = Placed {
        at: vec![GAP; l],
        before: vec![Vec::new(); l + 1],
        span: (0, 0),
    };
    let (ra, rb, a_start, span) = match p.mode.resolve(l, b.len()) {
        AlignMode::Global | AlignMode::Auto => {
            let path = align_profiles_big(p, &profile_of(a), &profile_of(b))?;
            let (ra, rb) = rows_from_path(a, b, &path);
            (ra, rb, 0, (0, b.len()))
        }
        AlignMode::Local => match local_align(p, a, b)? {
            Some(loc) => {
                let (ra, rb) =
                    rows_from_path(&a[loc.a.0..loc.a.1], &b[loc.b.0..loc.b.1], &loc.path);
                (ra, rb, loc.a.0, loc.b)
            }
            None => return Ok(placed),
        },
    };
    placed.span = span;
    let mut pos = a_start;
    for (x, y) in ra.iter().zip(&rb) {
        if *x == GAP {
            placed.before[pos].push(*y);
        } else {
            placed.at[pos] = *y;
            pos += 1;
        }
    }
    Ok(placed)
}

/// Align two sequences, globally or locally (`params.mode`).
pub fn align_pair(a: &Named, b: &Named, params: &AlignParams) -> Result<Alignment, String> {
    let seqs = [a.clone(), b.clone()];
    let cleaned = prepare(&seqs, 2, params)?;
    let names = vec![a.0.clone(), b.0.clone()];
    match params.mode.resolve(cleaned[0].len(), cleaned[1].len()) {
        AlignMode::Global | AlignMode::Auto => {
            let p = AlignParams {
                refine_rounds: 0,
                ..*params
            };
            crate::align::align(&seqs, p)
        }
        AlignMode::Local => {
            let Some(loc) = local_align(params, &cleaned[0], &cleaned[1])? else {
                return Err("no local similarity found between the two sequences".to_string());
            };
            let (ra, rb) = rows_from_path(
                &cleaned[0][loc.a.0..loc.a.1],
                &cleaned[1][loc.b.0..loc.b.1],
                &loc.path,
            );
            Ok(Alignment {
                names,
                rows: vec![ra, rb],
                spans: vec![loc.a, loc.b],
            })
        }
    }
}

/// Align every sequence to `seqs[reference]` and stack them on its columns. The
/// reference is row `reference` of the result, the others keep their order.
pub fn align_to_reference(
    seqs: &[Named],
    reference: usize,
    params: &AlignParams,
) -> Result<Alignment, String> {
    let cleaned = prepare(seqs, 2, params)?;
    if reference >= seqs.len() {
        return Err(format!(
            "the reference is sequence {} but only {} were given",
            reference + 1,
            seqs.len()
        ));
    }
    let a0 = &cleaned[reference];
    let l0 = a0.len();
    // On a circular reference, a sequence at most half its length may run across the origin: it is
    // laid on the reference written twice, and whatever of it runs past the end makes the
    // reference carry on (`ext` bases of its start repeated after its end).
    let wraps = |b: &[u8]| params.circular_reference && l0 > 1 && b.len() * 2 <= l0;
    let doubled: Vec<u8> = if params.circular_reference { [a0.as_slice(), a0.as_slice()].concat() } else { Vec::new() };
    let mut trial: Vec<Option<(Placed, usize)>> = Vec::with_capacity(seqs.len());
    let mut ext = 0usize;
    for (k, b) in cleaned.iter().enumerate() {
        if k == reference {
            trial.push(None);
            continue;
        }
        // Too big for the table twice over: the plain, linear placement.
        let wrapped = if wraps(b) { place(params, &doubled, b).ok() } else { None };
        match wrapped {
            Some(pd) => {
                let at = |i: usize| pd.at[i] != GAP;
                let first = (0..doubled.len()).find(|&i| at(i));
                let last = (0..doubled.len()).rev().find(|&i| at(i));
                // A footprint in the second copy is the same as one in the first.
                let shift = if first.is_some_and(|f| f >= l0) { l0 } else { 0 };
                if let Some(e) = last {
                    ext = ext.max((e + 1).saturating_sub(shift).saturating_sub(l0));
                }
                trial.push(Some((pd, shift)));
            }
            None => trial.push(Some((place(params, a0, b)?, 0))),
        }
    }
    let ext = ext.min(l0);
    let a_ext: Vec<u8> = [a0.as_slice(), &a0[..ext]].concat();
    let a = &a_ext;
    let l = a.len();
    let placed: Vec<Option<Placed>> = trial
        .into_iter()
        .map(|t| {
            t.map(|(pd, shift)| {
                if pd.at.len() == l0 && shift == 0 {
                    // A linear placement on the reference as it was: pad out to the carried-on end.
                    let mut p = pd;
                    p.at.resize(l, GAP);
                    p.before.resize(l + 1, Vec::new());
                    return p;
                }
                let mut p = Placed { at: vec![GAP; l], before: vec![Vec::new(); l + 1], span: pd.span };
                for i in 0..l {
                    if let Some(&x) = pd.at.get(i + shift) {
                        p.at[i] = x;
                    }
                }
                for i in 0..=l {
                    if let Some(ins) = pd.before.get(i + shift) {
                        p.before[i].clone_from(ins);
                    }
                }
                p
            })
        })
        .collect();
    // The room each reference position needs for insertions: the longest of them.
    let mut room = vec![0usize; l + 1];
    for pl in placed.iter().flatten() {
        for (pos, ins) in pl.before.iter().enumerate() {
            room[pos] = room[pos].max(ins.len());
        }
    }
    let mut rows: Vec<Vec<u8>> = Vec::with_capacity(seqs.len());
    for pl in &placed {
        let mut row = Vec::with_capacity(l + room.iter().sum::<usize>());
        for pos in 0..=l {
            let ins: &[u8] = pl.as_ref().map_or(&[], |p| p.before[pos].as_slice());
            row.extend_from_slice(ins);
            row.extend(std::iter::repeat_n(GAP, room[pos] - ins.len()));
            if pos < l {
                row.push(match pl {
                    Some(p) => p.at[pos],
                    None => a[pos],
                });
            }
        }
        rows.push(row);
    }
    let spans = placed
        .iter()
        .map(|pl| pl.as_ref().map_or((0, l), |p| p.span))
        .collect();
    Ok(Alignment {
        names: seqs.iter().map(|(n, _)| n.clone()).collect(),
        rows,
        spans,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const BASE: &str = "ATGGCTAGCTAGGATCCGATTACAGGCATGCAAGCTTGCGGCCGCTAACGGTTAACCGGAT";

    fn named(n: &str, s: &str) -> Named {
        (n.to_string(), s.as_bytes().to_vec())
    }

    fn text(a: &Alignment, i: usize) -> String {
        String::from_utf8(a.rows[i].clone()).unwrap()
    }

    #[test]
    fn global_pairwise_is_end_to_end() {
        let part = &BASE[10..50];
        let a = align_pair(
            &named("full", BASE),
            &named("part", part),
            &AlignParams::default(),
        )
        .unwrap();
        assert_eq!(a.len(), BASE.len());
        assert_eq!(a.spans, vec![(0, BASE.len()), (0, part.len())]);
        assert_eq!(text(&a, 1).replace('-', ""), part);
    }

    /// A read across the origin of a circular reference lies in one piece on the reference carried
    /// on past its end; on a linear reference it is cut in two.
    #[test]
    fn a_read_across_the_origin_of_a_circular_reference_is_laid_whole() {
        let l = BASE.len();
        let read = format!("{}{}", &BASE[l - 15..], &BASE[..12]); // 27 bases over the origin
        let seqs = [named("plasmid", BASE), named("read", &read)];
        let p = AlignParams { mode: AlignMode::Local, circular_reference: true, ..AlignParams::default() };
        let a = align_to_reference(&seqs, 0, &p).unwrap();
        assert_eq!(a.spans[1], (0, read.len()), "the whole read is aligned");
        assert_eq!(a.spans[0], (0, l + 12), "the reference carries on 12 bases past its end");
        assert_eq!(text(&a, 1).replace('-', ""), read);
        assert_eq!(&text(&a, 0)[l..], &BASE[..12], "the carried-on part is the start again");
        assert_eq!(text(&a, 1), format!("{}{}", "-".repeat(l - 15), read));

        // A linear reference can only show part of it.
        let lin = AlignParams { circular_reference: false, ..p };
        let b = align_to_reference(&seqs, 0, &lin).unwrap();
        assert!(b.spans[1].1 - b.spans[1].0 < read.len());

        // A read inside the reference is placed as before, with no carry-on.
        let inner = named("inner", &BASE[10..40]);
        let c = align_to_reference(&[named("plasmid", BASE), inner], 0, &p).unwrap();
        assert_eq!(c.spans[0], (0, l));
        assert_eq!(c.spans[1], (0, 30));
    }

    #[test]
    fn auto_goes_end_to_end_for_alike_lengths_and_local_for_a_much_shorter_sequence() {
        use crate::align::AlignMode;
        assert_eq!(AlignMode::Auto.resolve(5000, 4000), AlignMode::Global);
        assert_eq!(AlignMode::Auto.resolve(1000, 2000), AlignMode::Global, "exactly half is still alike");
        assert_eq!(AlignMode::Auto.resolve(800, 6000), AlignMode::Local);
        assert_eq!(AlignMode::Auto.resolve(6000, 800), AlignMode::Local, "whichever is the longer");
        assert_eq!(AlignMode::Local.resolve(5000, 4900), AlignMode::Local, "a manual choice is kept");
        assert_eq!(AlignMode::Global.resolve(10, 6000), AlignMode::Global);
        assert_eq!(AlignMode::parse("Auto"), Some(AlignMode::Auto));
        assert_eq!(AlignMode::parse("nope"), None);

        // The same pair, chosen by length: a short stretch of a long sequence lands local (only
        // the stretch is shown); two sequences of alike length are laid end to end.
        let long = format!("{BASE}{BASE}{BASE}{BASE}");
        let short = &BASE[10..50];
        let p = AlignParams { mode: AlignMode::Auto, ..AlignParams::default() };
        let a = align_pair(&named("long", &long), &named("short", short), &p).unwrap();
        assert_eq!(a.spans[1], (0, short.len()));
        assert!(a.spans[0].1 - a.spans[0].0 < long.len(), "local: only the matching stretch of the long one");
        let b = align_pair(&named("x", BASE), &named("y", &BASE[3..]), &p).unwrap();
        assert_eq!(b.spans[0], (0, BASE.len()), "global: both whole");
        assert_eq!(b.spans[1], (0, BASE.len() - 3));
    }

    #[test]
    fn local_pairwise_finds_the_shared_stretch_only() {
        // A common core with different flanks: global would drag the flanks along.
        let core = "GGATCCGATTACAGGCATGCAAGCTTGCGGCCGC";
        let x = format!("TTTTTTTTTT{core}CCCCCCCCCC");
        let y = format!("AAAAAAAAAAAA{core}GGGGGGGGGGGGG");
        let p = AlignParams {
            mode: AlignMode::Local,
            ..AlignParams::default()
        };
        let a = align_pair(&named("x", &x), &named("y", &y), &p).unwrap();
        assert_eq!(text(&a, 0), core);
        assert_eq!(text(&a, 1), core);
        assert_eq!(a.spans[0], (10, 10 + core.len()));
        assert_eq!(a.spans[1], (12, 12 + core.len()));
    }

    #[test]
    fn local_pairwise_bridges_a_gap_and_reports_unrelated_sequences() {
        let left = "GGATCCGATTACAGGCATGC";
        let right = "AAGCTTGCGGCCGCTAACGG";
        let x = format!("{left}{right}");
        let y = format!("{left}TTT{right}");
        let p = AlignParams {
            mode: AlignMode::Local,
            ..AlignParams::default()
        };
        let a = align_pair(&named("x", &x), &named("y", &y), &p).unwrap();
        assert_eq!(text(&a, 0).matches('-').count(), 3);
        assert_eq!(text(&a, 1).replace('-', ""), y);
        // Nothing in common scores nothing.
        let none = align_pair(&named("a", "AAAAAAAA"), &named("b", "CCCCCCCC"), &p);
        assert!(none.unwrap_err().contains("no local similarity"));
    }

    #[test]
    fn reference_alignment_stacks_every_sequence_on_the_reference() {
        let mut ins = BASE.to_string();
        ins.insert_str(30, "TTTTTT");
        let mut sub = BASE.as_bytes().to_vec();
        sub[5] = b'A';
        let seqs = vec![
            named("ref", BASE),
            named("ins", &ins),
            named("sub", std::str::from_utf8(&sub).unwrap()),
            named("short", &BASE[8..40]),
        ];
        let a = align_to_reference(&seqs, 0, &AlignParams::default()).unwrap();
        // The reference gains six gap columns for the insertion; nothing is lost.
        assert_eq!(a.len(), BASE.len() + 6);
        assert_eq!(text(&a, 0).replace('-', ""), BASE);
        assert_eq!(text(&a, 0).matches('-').count(), 6);
        assert_eq!(text(&a, 1).replace('-', ""), ins);
        assert_eq!(
            text(&a, 2).replace('-', ""),
            std::str::from_utf8(&sub).unwrap()
        );
        assert_eq!(text(&a, 3).replace('-', ""), &BASE[8..40]);
        // The others carry no bases in the inserted columns.
        let ref_row = text(&a, 0);
        let first_gap = ref_row.find('-').unwrap();
        assert_eq!(&text(&a, 2)[first_gap..first_gap + 6], "------");
    }

    #[test]
    fn a_reference_can_be_any_row_and_bad_input_is_refused() {
        let seqs = vec![named("a", &BASE[..40]), named("ref", BASE)];
        let a = align_to_reference(&seqs, 1, &AlignParams::default()).unwrap();
        assert_eq!(a.names, ["a", "ref"]);
        assert_eq!(text(&a, 1), BASE, "the reference shows whole");
        assert!(align_to_reference(&seqs, 5, &AlignParams::default()).is_err());
        assert!(align_to_reference(&seqs[..1], 0, &AlignParams::default()).is_err());
    }

    #[test]
    fn local_reference_alignment_leaves_the_flanks_out() {
        let core = "GGATCCGATTACAGGCATGCAAGCTTGCGGCCGC";
        let reference = format!("TTTTTTTTTT{core}TTTTTTTTTT");
        let read = format!("AAAAAAAA{core}AAAAAAAA");
        let p = AlignParams {
            mode: AlignMode::Local,
            ..AlignParams::default()
        };
        let seqs = vec![named("ref", &reference), named("read", &read)];
        let a = align_to_reference(&seqs, 0, &p).unwrap();
        assert_eq!(a.len(), reference.len());
        let row = text(&a, 1);
        assert_eq!(&row[10..10 + core.len()], core);
        assert!(row[..10].bytes().all(|b| b == b'-'));
        assert_eq!(a.spans[1], (8, 8 + core.len()));
    }
}
