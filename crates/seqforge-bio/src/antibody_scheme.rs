//! Antibody variable-domain numbering schemes: IMGT, Kabat, Chothia, Martin and AHo.
//!
//! This is a port of the scheme functions of ANARCI (`anarci/schemes.py`, Dunbar and
//! Deane, Oxford Protein Informatics Group, BSD 3-Clause — see NOTICE). They do not look
//! at the sequence's chemistry: they take an alignment of the sequence to the 128 IMGT
//! positions — a *state vector* of match (`m`), insert (`i`) and delete (`d`) states, each
//! with the index of the residue it holds — and renumber it: the framework positions
//! follow IMGT's, the CDRs are renumbered by each scheme's own rules (where its
//! insertion letters go, which positions are dropped first in a short loop).
//! ANARCI makes the alignment with HMMER; SeqForge makes it by aligning to germlines
//! (`antibody_v`), which is why this module has no HMM in it.
//!
//! The functions are written in ANARCI's style and keep its quirks (for instance the
//! Martin heavy chain's CDR2 reverting to the alignment's numbering when the third
//! framework has no insertion) so that the numbers agree with ANARCI's.

/// One state of the alignment: the IMGT position it is at, its type, and the residue held.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Sv {
    /// IMGT position, 1–128.
    pub id: i32,
    /// `b'm'` match, `b'i'` insert (after `id`), `b'd'` delete.
    pub kind: u8,
    /// Index into the sequence (`None` for a delete).
    pub si: Option<usize>,
}

impl Sv {
    pub fn m(id: i32, si: usize) -> Self {
        Self { id, kind: b'm', si: Some(si) }
    }
    pub fn i(id: i32, si: usize) -> Self {
        Self { id, kind: b'i', si: Some(si) }
    }
    pub fn d(id: i32) -> Self {
        Self { id, kind: b'd', si: None }
    }
}

/// A position label: number and insertion code (`" "` for none).
pub type Ann = (i32, String);
/// A numbered residue (its index in the sequence); `None` for a position with no residue.
type Cell = (Ann, Option<usize>);

/// The schemes.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scheme {
    Imgt,
    Kabat,
    Chothia,
    Martin,
    Aho,
}

impl Scheme {
    pub const ALL: [Scheme; 5] = [
        Scheme::Imgt,
        Scheme::Kabat,
        Scheme::Chothia,
        Scheme::Martin,
        Scheme::Aho,
    ];

    pub fn word(self) -> &'static str {
        match self {
            Scheme::Imgt => "imgt",
            Scheme::Kabat => "kabat",
            Scheme::Chothia => "chothia",
            Scheme::Martin => "martin",
            Scheme::Aho => "aho",
        }
    }

    pub fn parse(s: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|x| x.word().eq_ignore_ascii_case(s.trim()))
    }
}

/// The numbering of a domain: one entry per numbered position, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Numbering {
    /// `(number, insertion code or "", residue index)`; positions with no residue
    /// (deletions) are left out.
    pub residues: Vec<(i32, String, usize)>,
}

/// Letters for insertion codes: `A`…`Z`, then `AA`…`ZZ`; the last, a blank, means none.
fn alphabet(i: i32) -> String {
    const AZ: &str = "ABCDEFGHIJKLMNOPQRSTUVWXYZ";
    if i < 0 {
        return " ".to_string();
    }
    let i = i as usize;
    if i < 26 {
        AZ[i..=i].to_string()
    } else if i < 52 {
        AZ[i - 26..=i - 26].repeat(2)
    } else {
        " ".to_string()
    }
}

fn blank() -> String {
    " ".to_string()
}

/// `ann(n)`: position `n` with no insertion code.
fn pos(n: i32) -> Ann {
    (n, blank())
}

/// `v[..n]` with Python's rule for a negative `n` (counted from the end).
fn head<T: Clone>(v: &[T], n: i64) -> Vec<T> {
    let len = v.len() as i64;
    let end = if n < 0 { (len + n).max(0) } else { n.min(len) };
    v[..end as usize].to_vec()
}

/// `v[n..]` with Python's rule for a negative `n`.
fn tail<T: Clone>(v: &[T], n: i64) -> Vec<T> {
    let len = v.len() as i64;
    let start = if n < 0 { (len + n).max(0) } else { n.min(len) };
    v[start as usize..].to_vec()
}

// ── Insertion smoothing ──────────────────────────────────────────────────────────────

/// Correct the alignment to the expected IMGT one: an insertion an aligner put at the end or
/// the start of a framework, where a conserved residue was mutated, is moved into the CDR,
/// and N-terminal insertions are allowed only after the N-terminal deletions are used up.
fn smooth_insertions(state_vector: &[Sv]) -> Vec<Sv> {
    const ENFORCED: [[(i32, u8); 4]; 6] = [
        [(25, b'm'), (26, b'm'), (27, b'm'), (28, b'i')],
        [(38, b'i'), (38, b'm'), (39, b'm'), (40, b'm')],
        [(54, b'm'), (55, b'm'), (56, b'm'), (57, b'i')],
        [(65, b'i'), (65, b'm'), (66, b'm'), (67, b'm')],
        [(103, b'm'), (104, b'm'), (105, b'm'), (106, b'i')],
        [(117, b'i'), (117, b'm'), (118, b'm'), (119, b'm')],
    ];
    let mut buffer: Vec<Sv> = Vec::new();
    let mut sv: Vec<Sv> = Vec::new();
    let mut reg: i32 = 0;
    for &e in state_vector {
        let id = e.id;
        if id < 23 {
            buffer.push(e);
            reg = -1;
        } else if (25..28).contains(&id) {
            buffer.push(e);
            reg = 0;
        } else if 37 < id && id <= 40 {
            buffer.push(e);
            reg = 1;
        } else if (54..57).contains(&id) {
            buffer.push(e);
            reg = 2;
        } else if 64 < id && id <= 67 {
            buffer.push(e);
            reg = 3;
        } else if (103..106).contains(&id) {
            buffer.push(e);
            reg = 4;
        } else if 116 < id && id <= 119 {
            buffer.push(e);
            reg = 5;
        } else if !buffer.is_empty() {
            let nins = buffer.iter().filter(|s| s.kind == b'i').count();
            if nins > 0 {
                if reg == -1 {
                    // FW1: only adjust if there are as many N-terminal deletions as insertions.
                    let mut nt_dels = buffer[0].id - 1;
                    for s in &buffer {
                        if s.kind == b'd' || s.si.is_none() {
                            nt_dels += 1;
                        } else {
                            break;
                        }
                    }
                    if nt_dels as usize >= nins {
                        let new_ms: Vec<i32> =
                            buffer.iter().filter(|s| s.kind == b'm').map(|s| s.id).collect();
                        if new_ms.is_empty() {
                            sv.extend(buffer.iter().copied());
                            sv.push(e);
                            buffer.clear();
                            continue;
                        }
                        let first = new_ms[0];
                        buffer.retain(|s| s.kind != b'd');
                        let add = buffer.len() as i32 - new_ms.len() as i32;
                        let mut new_states: Vec<i32> = (first - add..first).collect();
                        new_states.extend(new_ms);
                        for (k, s) in buffer.iter().enumerate() {
                            sv.push(Sv {
                                id: new_states[k],
                                kind: b'm',
                                si: s.si,
                            });
                        }
                    } else {
                        sv.extend(buffer.iter().copied());
                    }
                } else {
                    buffer.retain(|s| s.kind != b'd');
                    let r = reg as usize;
                    let len = buffer.len();
                    let new_states: Vec<(i32, u8)> = if reg % 2 == 1 {
                        // N-terminal framework.
                        let mut v = vec![ENFORCED[r][0]; len.saturating_sub(3)];
                        let from = (4i64 - len as i64).max(1) as usize;
                        v.extend_from_slice(&ENFORCED[r][from..]);
                        v
                    } else {
                        // C-terminal framework.
                        let mut v = ENFORCED[r][..3].to_vec();
                        v.extend(vec![ENFORCED[r][2]; len.saturating_sub(3)]);
                        v
                    };
                    for (k, s) in buffer.iter().enumerate() {
                        sv.push(Sv {
                            id: new_states[k].0,
                            kind: new_states[k].1,
                            si: s.si,
                        });
                    }
                }
            } else {
                sv.extend(buffer.iter().copied());
            }
            sv.push(e);
            buffer.clear();
        } else {
            sv.push(e);
        }
    }
    sv
}

/// The numbered regions, and the first and last residue indices they use.
type Regions = (Vec<Vec<Cell>>, Option<usize>, Option<usize>);

/// Number the regions that map directly onto the IMGT states, as ANARCI's `_number_regions`.
/// Returns the numbered regions and the first and last residue indices used, or `None` when an
/// insertion code runs out of letters.
#[allow(clippy::too_many_arguments)]
fn number_regions(
    _sequence: &[u8],
    state_vector: &[Sv],
    state_string: &[u8],
    region_string: &[u8],
    region_index: &dyn Fn(u8) -> usize,
    rels: &mut [i32],
    n_regions: usize,
    exclude_deletions: &[usize],
) -> Option<Regions> {
    let sv = smooth_insertions(state_vector);
    let mut regions: Vec<Vec<Cell>> = vec![Vec::new(); n_regions];
    let mut insertion: i32 = -1;
    let mut previous_state_id: i32 = 1;
    let mut previous_state_type = b'd';
    let (mut start_index, mut end_index): (Option<usize>, Option<usize>) = (None, None);
    let mut region: Option<usize> = None;
    for e in &sv {
        if e.kind != b'i' || region.is_none() {
            region = Some(region_index(region_string[(e.id - 1) as usize]));
        }
        let reg = region.expect("set above");
        match e.kind {
            b'm' => {
                let si = e.si.expect("a match has a residue");
                if state_string[(e.id - 1) as usize] == b'I' {
                    if previous_state_type != b'd' {
                        insertion += 1;
                    }
                    rels[reg] -= 1;
                } else {
                    insertion = -1;
                }
                regions[reg].push(((e.id + rels[reg], alphabet(insertion)), Some(si)));
                previous_state_id = e.id;
                start_index.get_or_insert(si);
                end_index = Some(si);
                previous_state_type = b'm';
            }
            b'i' => {
                let si = e.si.expect("an insert has a residue");
                insertion += 1;
                regions[reg].push((
                    (previous_state_id + rels[reg], alphabet(insertion)),
                    Some(si),
                ));
                start_index.get_or_insert(si);
                end_index = Some(si);
                previous_state_type = b'i';
            }
            _ => {
                previous_state_type = b'd';
                if state_string[(e.id - 1) as usize] == b'I' {
                    rels[reg] -= 1;
                    continue;
                }
                insertion = -1;
                previous_state_id = e.id;
            }
        }
        if insertion >= 25 && exclude_deletions.contains(&reg) {
            insertion = 0;
        }
        if insertion >= 25 {
            return None;
        }
    }
    Some((regions, start_index, end_index))
}

/// The residues of a region, gaps dropped.
fn seq_of(region: &[Cell]) -> Vec<usize> {
    region.iter().filter_map(|c| c.1).collect()
}

/// Zip `annotations` with the residues of `region`.
fn apply(annotations: &[Ann], region: &[Cell]) -> Vec<Cell> {
    (0..region.len())
        .map(|i| (annotations[i].clone(), region[i].1))
        .collect()
}

/// Fill the numbers that are missing between the first and last with gaps (`-`).
fn gap_missing(numbering: Vec<Vec<Cell>>) -> Vec<Cell> {
    let mut num: Vec<Cell> = vec![((0, blank()), None)];
    for (p, a) in numbering.into_iter().flatten() {
        let last = num.last().expect("seeded").0.0;
        if p.0 > last + 1 {
            for i in last + 1..p.0 {
                num.push(((i, blank()), None));
            }
        }
        num.push((p, a));
    }
    num.remove(0);
    num
}

/// Symmetric numbering of a CDR loop (IMGT's L1/H2…): `length` residues into `maxlength`
/// positions from `start` to `end` (exclusive), gaps in the middle, insertions around it.
fn get_imgt_cdr(length: usize, maxlength: usize, start: i32, end: i32) -> Vec<Option<Ann>> {
    let n = length.max(maxlength);
    let mut annotations: Vec<Option<Ann>> = vec![None; n];
    if length == 0 {
        return annotations;
    }
    if length == 1 {
        annotations[0] = Some((start, blank()));
        return annotations;
    }
    let (mut front, mut back): (i64, i64) = (0, -1);
    let idx = |k: i64| -> usize { if k < 0 { (n as i64 + k) as usize } else { k as usize } };
    for i in 0..length.min(maxlength) {
        if i % 2 == 1 {
            annotations[idx(back)] = Some(((end as i64 + back) as i32, blank()));
            back -= 1;
        } else {
            annotations[idx(front)] = Some(((start as i64 + front) as i32, blank()));
            front += 1;
        }
    }
    let centrepoint: Vec<usize> = annotations
        .iter()
        .enumerate()
        .filter(|(_, v)| v.is_none())
        .map(|(i, _)| i)
        .collect();
    if centrepoint.is_empty() {
        return annotations;
    }
    let centre_left = annotations[centrepoint.iter().min().copied().expect("non-empty") - 1]
        .as_ref()
        .expect("numbered")
        .0;
    let centre_right = annotations[centrepoint.iter().max().copied().expect("non-empty") + 1]
        .as_ref()
        .expect("numbered")
        .0;
    let (frontfactor, backfactor): (i64, i64) = if maxlength % 2 == 0 {
        ((maxlength / 2) as i64, (maxlength / 2) as i64)
    } else {
        ((maxlength / 2) as i64 + 1, (maxlength / 2) as i64)
    };
    let az: Vec<String> = (0..26).map(alphabet).collect();
    let za: Vec<String> = az.iter().rev().cloned().collect();
    // Python lists accept a negative index (counted from the end), and ANARCI relies on it.
    let py = |v: &[String], i: i64| -> String {
        v[if i < 0 { (v.len() as i64 + i) as usize } else { i as usize }].clone()
    };
    for i in 0..length.saturating_sub(maxlength) {
        if i % 2 == 0 {
            annotations[idx(back)] = Some((centre_right, py(&za, back + backfactor)));
            back -= 1;
        } else {
            annotations[idx(front)] = Some((centre_left, py(&az, front - frontfactor)));
            front += 1;
        }
    }
    annotations
}

/// IMGT numbering (all `X`).
fn number_imgt(sv: &[Sv], sequence: &[u8]) -> Option<(Vec<Cell>, usize, usize)> {
    let state_string = vec![b'X'; 128];
    let region_string = b"11111111111111111111111111222222222222333333333333333334444444444555555555555555555555555555555555555555666666666666677777777777";
    let mut rels = vec![0i32; 8];
    let (regions, start, end) = number_regions(
        sequence,
        sv,
        &state_string,
        region_string,
        &|c| usize::from(c - b'1'),
        &mut rels,
        7,
        &[1, 3, 5],
    )?;
    let (start, end) = (start?, end?);
    let mut numbering: Vec<Vec<Cell>> = vec![
        regions[0].clone(),
        Vec::new(),
        regions[2].clone(),
        Vec::new(),
        regions[4].clone(),
        Vec::new(),
        regions[6].clone(),
    ];
    // CDR1 (27–38, up to 12), CDR2 (56–65, up to 10), CDR3 (105–117, up to 13 then insertions
    // on 111 and 112).
    for (slot, region, max, a, b) in [(1usize, 1usize, 12usize, 27i32, 39i32), (3, 3, 10, 56, 66)] {
        let s = seq_of(&regions[region]);
        let mut si = 0;
        let mut prev = a - 1;
        for ann in get_imgt_cdr(s.len(), max, a, b) {
            match ann {
                None => {
                    numbering[slot].push(((prev + 1, blank()), None));
                    prev += 1;
                }
                Some(ann) => {
                    prev = ann.0;
                    numbering[slot].push((ann, Some(s[si])));
                    si += 1;
                }
            }
        }
    }
    let s3 = seq_of(&regions[5]);
    if s3.len() > 117 {
        return None;
    }
    let mut si = 0;
    let mut prev = 104;
    for ann in get_imgt_cdr(s3.len(), 13, 105, 118) {
        match ann {
            None => {
                numbering[5].push(((prev + 1, blank()), None));
                prev += 1;
            }
            Some(ann) => {
                prev = ann.0;
                numbering[5].push((ann, Some(s3[si])));
                si += 1;
            }
        }
    }
    Some((gap_missing(numbering), start, end))
}

/// CDR3 annotations for Chothia and Kabat (insertions on 100 / 95).
fn cdr3_annotations(length: usize, heavy: bool) -> Vec<Ann> {
    let az: Vec<String> = (0..26).map(alphabet).collect();
    if heavy {
        let insertions = length.saturating_sub(10).min(26);
        let ordered: [i32; 10] = [100, 99, 98, 97, 96, 95, 101, 102, 94, 93];
        let mut v: Vec<Ann> = ordered[10usize.saturating_sub(length)..]
            .iter()
            .map(|&n| pos(n))
            .collect();
        v.extend(az[..insertions].iter().map(|a| (100, a.clone())));
        v.sort_by(sort_ann);
        v
    } else {
        let insertions = length.saturating_sub(9).min(26);
        let ordered: [i32; 9] = [95, 94, 93, 92, 91, 96, 97, 90, 89];
        let mut v: Vec<Ann> = ordered[9usize.saturating_sub(length)..]
            .iter()
            .map(|&n| pos(n))
            .collect();
        v.extend(az[..insertions].iter().map(|a| (95, a.clone())));
        v.sort_by(sort_ann);
        v
    }
}

/// Order by number, then insertion code with a blank first (as Python orders the tuples).
fn sort_ann(a: &Ann, b: &Ann) -> std::cmp::Ordering {
    a.0.cmp(&b.0).then_with(|| a.1.cmp(&b.1))
}

/// Shared parts of the Chothia, Kabat and Martin heavy-chain functions.
struct HeavyRegions {
    regions: Vec<Vec<Cell>>,
    start: Option<usize>,
    end: Option<usize>,
}

const HEAVY_REGION: &[u8] = b"11111111112222222222222333333333333333444444444444444455555555555666666666666666666666666666666666666666777777777777788888888888";
const KABAT_HEAVY_REGION: &[u8] = b"11111111112222222222222333333333333333334444444444444455555555555666666666666666666666666666666666666666777777777777788888888888";
const HEAVY_RELS: [i32; 8] = [0, -1, -1, -5, -5, -8, -12, -15];

const MARTIN_HEAVY_STATE: &[u8] = b"XXXXXXXXXIXXXXXXXXXXXXXXXXXXXXIIIIXXXXXXXXXXXXXXXXXXXXXXXIXIIXXXXXXXXXXXIXXXXXXXXIIIXXXXXXXXXXXXXXXXXXXXXXXXXXXXIIIXXXXXXXXXXXXX";
const CHOTHIA_HEAVY_STATE: &[u8] = b"XXXXXXXXXIXXXXXXXXXXXXXXXXXXXXIIIIXXXXXXXXXXXXXXXXXXXXXXXIXIIXXXXXXXXXXXIXXXXXXXXXXXXXXXXXXIIIXXXXXXXXXXXXXXXXXXIIIXXXXXXXXXXXXX";
const KABAT_HEAVY_STATE: &[u8] = b"XXXXXXXXXIXXXXXXXXXXXXXXXXXXXXIIIIXXXXXXXXXXXXXXXXXXXXXXXIXIIXXXXXXXXXXXIXXXXXXXXXXXXXXXXXXIIIXXXXXXXXXXXXXXXXXXIIIXXXXXXXXXXXXX";

fn heavy_regions(
    sv: &[Sv],
    sequence: &[u8],
    state: &[u8],
    region: &[u8],
    exclude: &[usize],
) -> Option<HeavyRegions> {
    let mut rels = HEAVY_RELS.to_vec();
    let (regions, start, end) = number_regions(
        sequence,
        sv,
        state,
        region,
        &|c| usize::from(c - b'1'),
        &mut rels,
        8,
        exclude,
    )?;
    Some(HeavyRegions { regions, start, end })
}

/// Framework-1 insertions placed on one position (`at`): Chothia/Kabat 6, Martin 8.
fn heavy_fw1(regions: &[Vec<Cell>], at: i32, tail_positions: &[i32]) -> Vec<Cell> {
    let insertions = regions[0].iter().filter(|c| c.0.1 != " ").count();
    if insertions == 0 {
        return regions[0].clone();
    }
    let start = regions[0][0].0.0;
    let length = regions[0].len();
    let mut annotations: Vec<Ann> = (start..=at).map(pos).collect();
    annotations.extend((0..insertions).map(|k| (at, alphabet(k as i32))));
    annotations.extend(tail_positions.iter().map(|&n| pos(n)));
    apply(&annotations[..length.min(annotations.len())], &regions[0][..length.min(annotations.len())])
}

/// CDR2 of the heavy chain (50–57, insertions on 52): shared by Chothia, Kabat and Martin.
fn heavy_cdr2(region: &[Cell]) -> Vec<Cell> {
    let length = region.len() as i64;
    let insertions = (length - 8).max(0);
    let mut annotations: Vec<Ann> = head(&[pos(50), pos(51), pos(52)], (length - 5).max(0));
    annotations.extend((0..insertions).map(|k| (52, alphabet(k as i32))));
    annotations.extend(tail(
        &[pos(53), pos(54), pos(55), pos(56), pos(57)],
        (length - 5).min(0).abs(),
    ));
    apply(&annotations, region)
}

fn number_chothia_heavy(sv: &[Sv], sequence: &[u8]) -> Option<(Vec<Cell>, usize, usize)> {
    let h = heavy_regions(sv, sequence, CHOTHIA_HEAVY_STATE, HEAVY_REGION, &[0, 2, 4, 6])?;
    let (start, end) = (h.start?, h.end?);
    let r = &h.regions;
    let mut numbering: Vec<Vec<Cell>> = vec![
        Vec::new(),
        r[1].clone(),
        Vec::new(),
        r[3].clone(),
        Vec::new(),
        r[5].clone(),
        Vec::new(),
        r[7].clone(),
    ];
    numbering[0] = heavy_fw1(r, 6, &[7, 8, 9]);
    // CDR1: insertions on 31.
    let length = r[2].len();
    let insertions = length.saturating_sub(11);
    let annotations: Vec<Ann> = if insertions > 0 {
        let mut v: Vec<Ann> = (23..32).map(pos).collect();
        v.extend((0..insertions).map(|k| (31, alphabet(k as i32))));
        v.extend([pos(32), pos(33)]);
        v
    } else {
        let mut v = head(&(23..32).map(pos).collect::<Vec<_>>(), length as i64 - 2);
        v.extend(head(&[pos(32), pos(33)], length as i64));
        v
    };
    numbering[2] = apply(&annotations, &r[2]);
    numbering[4] = heavy_cdr2(&r[4]);
    let len3 = r[6].len();
    if len3 > 36 {
        return None;
    }
    numbering[6] = apply(&cdr3_annotations(len3, true), &r[6]);
    Some((gap_missing(numbering), start, end))
}

fn number_kabat_heavy(sv: &[Sv], sequence: &[u8]) -> Option<(Vec<Cell>, usize, usize)> {
    let h = heavy_regions(sv, sequence, KABAT_HEAVY_STATE, KABAT_HEAVY_REGION, &[2, 4, 6])?;
    let (start, end) = (h.start?, h.end?);
    let r = &h.regions;
    let mut numbering: Vec<Vec<Cell>> = vec![
        Vec::new(),
        r[1].clone(),
        Vec::new(),
        r[3].clone(),
        Vec::new(),
        r[5].clone(),
        Vec::new(),
        r[7].clone(),
    ];
    numbering[0] = heavy_fw1(r, 6, &[7, 8, 9]);
    // CDR1: insertions on 35, deleting from 35 backwards.
    let length = r[2].len();
    let insertions = length.saturating_sub(13);
    let mut annotations: Vec<Ann> = (23..36).map(pos).collect::<Vec<_>>()[..length.min(13)].to_vec();
    annotations.extend((0..insertions).map(|k| (35, alphabet(k as i32))));
    numbering[2] = apply(&annotations, &r[2]);
    numbering[4] = heavy_cdr2(&r[4]);
    let len3 = r[6].len();
    if len3 > 36 {
        return None;
    }
    numbering[6] = apply(&cdr3_annotations(len3, true), &r[6]);
    Some((gap_missing(numbering), start, end))
}

fn number_martin_heavy(sv: &[Sv], sequence: &[u8]) -> Option<(Vec<Cell>, usize, usize)> {
    let h = heavy_regions(sv, sequence, MARTIN_HEAVY_STATE, HEAVY_REGION, &[2, 4, 5, 6])?;
    let (start, end) = (h.start?, h.end?);
    let r = &h.regions;
    let mut numbering: Vec<Vec<Cell>> = vec![
        Vec::new(),
        r[1].clone(),
        Vec::new(),
        r[3].clone(),
        Vec::new(),
        r[5].clone(),
        Vec::new(),
        r[7].clone(),
    ];
    numbering[0] = heavy_fw1(r, 8, &[9]);
    // CDR1: insertions on 31.
    let length = r[2].len();
    let insertions = length.saturating_sub(11);
    let annotations: Vec<Ann> = if insertions > 0 {
        let mut v: Vec<Ann> = (23..32).map(pos).collect();
        v.extend((0..insertions).map(|k| (31, alphabet(k as i32))));
        v.extend([pos(32), pos(33)]);
        v
    } else {
        let mut v = head(&(23..32).map(pos).collect::<Vec<_>>(), length as i64 - 2);
        v.extend(head(&[pos(32), pos(33)], length as i64));
        v
    };
    numbering[2] = apply(&annotations, &r[2]);
    numbering[4] = heavy_cdr2(&r[4]);
    // FW3: all insertions on 72. (ANARCI's Martin heavy puts CDR2 back to the alignment's
    // own numbering when there is no such insertion; kept.)
    let length = r[5].len();
    let insertions = length.saturating_sub(35);
    if insertions > 0 {
        let mut a: Vec<Ann> = (58..73).map(pos).collect();
        a.extend((0..insertions).map(|k| (72, alphabet(k as i32))));
        a.extend((73..93).map(pos));
        numbering[5] = apply(&a, &r[5]);
    } else {
        numbering[4] = r[4].clone();
    }
    let len3 = r[6].len();
    if len3 > 36 {
        return None;
    }
    numbering[6] = apply(&cdr3_annotations(len3, true), &r[6]);
    Some((gap_missing(numbering), start, end))
}

const LIGHT_REGION: &[u8] = b"11111111111111111111111222222222222222223333333333333333444444444445555555555555555555555555555555555555666666666666677777777777";
const CHOTHIA_LIGHT_STATE: &[u8] = b"XXXXXXXXXXXXXXXXXXXXXXXXXXXXXIIIIIIXXXXXXXXXXXXXXXXXXXXXXIIIIIIIXXXXXXXXIXXXXXXXIIXXXXXXXXXXXXXXXXXXXXXXXXXXXIIIIXXXXXXXXXXXXXXX";
const KABAT_LIGHT_STATE: &[u8] = b"XXXXXXXXXXXXXXXXXXXXXXXXXXXXXIIIIIIXXXXXXXXXXXXXXXXXXXXXXIIIIIIIXXXXXXXXIXXXXXXXIIXXXXXXXXXXXXXXXXXXXXXXXXXXXIIIIXXXXXXXXXXXXXXX";

fn light_regions(
    sv: &[Sv],
    sequence: &[u8],
    state: &[u8],
    rels: [i32; 7],
    exclude: &[usize],
) -> Option<(Vec<Vec<Cell>>, usize, usize)> {
    let mut rels = rels.to_vec();
    let (regions, start, end) = number_regions(
        sequence,
        sv,
        state,
        LIGHT_REGION,
        &|c| usize::from(c - b'1'),
        &mut rels,
        7,
        exclude,
    )?;
    Some((regions, start?, end?))
}

/// CDRL2 (51–54, insertions on 52), shared by Chothia/Martin and Kabat light.
fn light_cdr2(region: &[Cell]) -> Vec<Cell> {
    let length = region.len();
    let insertions = length.saturating_sub(4);
    if insertions > 0 {
        let mut a = vec![pos(51), pos(52)];
        a.extend((0..insertions).map(|k| (52, alphabet(k as i32))));
        a.extend([pos(53), pos(54)]);
        apply(&a, region)
    } else {
        region.to_vec()
    }
}

fn number_chothia_light(sv: &[Sv], sequence: &[u8]) -> Option<(Vec<Cell>, usize, usize)> {
    let (r, start, end) = light_regions(
        sv,
        sequence,
        CHOTHIA_LIGHT_STATE,
        [0, 0, -6, -6, -13, -16, -20],
        &[1, 3, 4, 5],
    )?;
    let mut numbering: Vec<Vec<Cell>> = vec![
        r[0].clone(),
        Vec::new(),
        r[2].clone(),
        Vec::new(),
        r[4].clone(),
        Vec::new(),
        r[6].clone(),
    ];
    // CDR1: insertions on 30.
    let length = r[1].len() as i64;
    let insertions = (length - 11).max(0);
    let mut a: Vec<Ann> = head(&[24, 25, 26, 27, 28, 29, 30].map(pos), length.max(0));
    a.extend((0..insertions).map(|k| (30, alphabet(k as i32))));
    a.extend(tail(&[31, 32, 33, 34].map(pos), (length - 11).min(0).abs()));
    numbering[1] = apply(&a, &r[1]);
    numbering[3] = light_cdr2(&r[3]);
    // FW3: insertions on 68; the first deletion is 68; other deletions as aligned.
    let length = r[4].len();
    let insertions = length.saturating_sub(34);
    if insertions > 0 {
        let mut a: Vec<Ann> = (55..69).map(pos).collect();
        a.extend((0..insertions).map(|k| (68, alphabet(k as i32))));
        a.extend((69..89).map(pos));
        numbering[4] = apply(&a, &r[4]);
    } else if length == 33 {
        let a: Vec<Ann> = (55..68).chain(69..89).map(pos).collect();
        numbering[4] = apply(&a, &r[4]);
    }
    let len3 = r[5].len();
    if len3 > 35 {
        return None;
    }
    numbering[5] = apply(&cdr3_annotations(len3, false), &r[5]);
    Some((gap_missing(numbering), start, end))
}

fn number_kabat_light(sv: &[Sv], sequence: &[u8]) -> Option<(Vec<Cell>, usize, usize)> {
    let (r, start, end) = light_regions(
        sv,
        sequence,
        KABAT_LIGHT_STATE,
        [0, 0, -6, -6, -13, -16, -20],
        &[1, 3, 5],
    )?;
    let mut numbering: Vec<Vec<Cell>> = vec![
        r[0].clone(),
        Vec::new(),
        r[2].clone(),
        Vec::new(),
        r[4].clone(),
        Vec::new(),
        r[6].clone(),
    ];
    // CDR1: insertions on 27.
    let length = r[1].len() as i64;
    let insertions = (length - 11).max(0);
    let mut a: Vec<Ann> = head(&[24, 25, 26, 27].map(pos), length.max(0));
    a.extend((0..insertions).map(|k| (27, alphabet(k as i32))));
    a.extend(tail(
        &[28, 29, 30, 31, 32, 33, 34].map(pos),
        (length - 11).min(0).abs(),
    ));
    numbering[1] = apply(&a, &r[1]);
    numbering[3] = light_cdr2(&r[3]);
    let len3 = r[5].len();
    if len3 > 35 {
        return None;
    }
    numbering[5] = apply(&cdr3_annotations(len3, false), &r[5]);
    Some((gap_missing(numbering), start, end))
}

// ── AHo ──────────────────────────────────────────────────────────────────────────────

/// Place the residues of an AHo region into the positions left after dropping the
/// `ordered_deletions` the region is too short for, with any insertions on `insert_at`
/// (lettered), directly after it in the position order.
fn aho_region(
    region: &[Cell],
    ordered_deletions: &[i32],
    capacity: usize,
    insert_at: i32,
) -> Option<Vec<Cell>> {
    let length = region.len();
    let mut positions: Vec<i32> = ordered_deletions[capacity.saturating_sub(length)..].to_vec();
    positions.sort_unstable();
    let mut annotations: Vec<Ann> = positions.iter().map(|&n| pos(n)).collect();
    let insertions = length.saturating_sub(capacity);
    if insertions > 26 {
        return None;
    }
    if insertions > 0 {
        let at = annotations.iter().position(|a| *a == pos(insert_at))? + 1;
        let extra: Vec<Ann> = (0..insertions).map(|k| (insert_at, alphabet(k as i32))).collect();
        annotations.splice(at..at, extra);
    }
    Some(apply(&annotations, region))
}

fn number_aho(sv: &[Sv], sequence: &[u8], chain: char) -> Option<(Vec<Cell>, usize, usize)> {
    let state_string = vec![b'X'; 128];
    let region_string = b"BBBBBBBBBBCCCCCCCCCCCCCCDDDDDDDDDDDDDDDDEEEEEEEEEEEEEEEFFFFFFFFFFFFFFFFFFFFHHHHHHHHHHHHHHHHIIIIIIIIIIIIIJJJJJJJJJJJJJKKKKKKKKKKK";
    let mut rels = vec![0, 0, 0, 0, 2, 2, 2, 2, 2, 2, 21];
    let (regions, start, end) = number_regions(
        sequence,
        sv,
        &state_string,
        region_string,
        &|c| usize::from(c - b'A'),
        &mut rels,
        11,
        &[1, 3, 4, 5, 7, 9],
    )?;
    let (start, end) = (start?, end?);
    let mut numbering: Vec<Vec<Cell>> = vec![
        regions[0].clone(),
        regions[1].clone(),
        regions[2].clone(),
        Vec::new(),
        regions[4].clone(),
        Vec::new(),
        regions[6].clone(),
        Vec::new(),
        regions[8].clone(),
        regions[9].clone(),
        regions[10].clone(),
    ];
    // Indels in framework 1 go on 8.
    let length = regions[1].len();
    if length > 0 {
        let first = regions[1][0].0.0;
        let stretch_len = 10 - (first - 1);
        let annotations: Vec<Ann> = if length as i32 > stretch_len {
            let mut v: Vec<Ann> = (first..9).map(pos).collect();
            v.extend((0..(length as i32 - stretch_len)).map(|k| (8, alphabet(k))));
            v.extend([pos(9), pos(10)]);
            v
        } else {
            let mut ordered: Vec<Ann> = vec![pos(8)];
            ordered.extend((first..11).filter(|&n| n != 8).map(pos));
            let mut v = tail(&ordered, (stretch_len - length as i32).max(0) as i64);
            v.sort_by(sort_ann);
            v
        };
        numbering[1] = (0..length)
            .map(|i| (annotations[i].clone(), regions[1][i].1))
            .collect();
    }
    // CDR1 (25–42): the order positions are dropped in depends on the chain.
    let order: &[i32] = match chain {
        'L' => &[28, 36, 35, 37, 34, 38, 27, 29, 33, 39, 32, 40, 26, 30, 25, 31, 41, 42],
        'K' => &[28, 27, 36, 35, 37, 34, 38, 33, 39, 32, 40, 29, 26, 30, 25, 31, 41, 42],
        'H' | 'D' | 'G' => &[28, 36, 35, 37, 34, 38, 27, 33, 39, 32, 40, 29, 26, 30, 25, 31, 41, 42],
        _ => &[28, 36, 35, 37, 34, 38, 33, 39, 27, 32, 40, 29, 26, 30, 25, 31, 41, 42],
    };
    numbering[3] = aho_region(&regions[3], order, 18, 36)?;
    // CDR2 (58–77): gaps symmetrical about 63.
    let order2: &[i32] = if chain == 'A' {
        &[74, 73, 63, 62, 64, 61, 65, 60, 66, 59, 67, 58, 68, 69, 70, 71, 72, 75, 76, 77]
    } else {
        &[63, 62, 64, 61, 65, 60, 66, 59, 67, 58, 68, 69, 70, 71, 72, 73, 74, 75, 76, 77]
    };
    numbering[5] = aho_region(&regions[5], order2, 20, 63)?;
    // FW3 (78–93): deletions on 86 then 85, insertions on 85.
    numbering[7] = aho_region(
        &regions[7],
        &[86, 85, 87, 84, 88, 83, 89, 82, 90, 81, 91, 80, 92, 79, 93, 78],
        16,
        85,
    )?;
    // CDR3 (107–138): deletions on 123.
    numbering[9] = aho_region(
        &regions[9],
        &[
            123, 124, 122, 125, 121, 126, 120, 127, 119, 128, 118, 129, 117, 130, 116, 131, 115, 132,
            114, 133, 113, 134, 112, 135, 111, 136, 110, 137, 109, 138, 108, 107,
        ],
        32,
        123,
    )?;
    let mut out = gap_missing(numbering);
    let mut end = end;
    // AHo takes one more residue than IMGT for the variable domain of a light chain.
    if let Some(last) = out.last() {
        if last.0 == pos(148) && last.1.is_some() && end + 1 < sequence.len() {
            out.push((pos(149), Some(end + 1)));
            end += 1;
        }
    }
    Some((out, start, end))
}

/// Add the delete states an alignment leaves out: every IMGT position between the first and
/// the last state that no match or delete state holds. (HMMER reports them; the schemes count
/// on them — a deleted position moves the numbers that follow it in some regions.)
pub fn fill_deletes(sv: &[Sv]) -> Vec<Sv> {
    let mut out = Vec::with_capacity(sv.len() + 16);
    let mut expected: Option<i32> = None;
    for &e in sv {
        if e.kind == b'i' {
            out.push(e);
            continue;
        }
        if let Some(next) = expected {
            for id in next..e.id {
                out.push(Sv::d(id));
            }
        }
        out.push(e);
        expected = Some(e.id + 1);
    }
    out
}

/// Number a domain from its alignment. `chain` is `'H'`, `'K'` or `'L'`. `None` when the
/// scheme cannot number it (a loop with more insertions than it has letters for).
pub fn number(scheme: Scheme, sv: &[Sv], sequence: &[u8], chain: char) -> Option<Numbering> {
    let heavy = chain == 'H';
    let (cells, _start, _end) = match scheme {
        Scheme::Imgt => number_imgt(sv, sequence)?,
        Scheme::Kabat if heavy => number_kabat_heavy(sv, sequence)?,
        Scheme::Kabat => number_kabat_light(sv, sequence)?,
        Scheme::Chothia if heavy => number_chothia_heavy(sv, sequence)?,
        Scheme::Chothia | Scheme::Martin if !heavy => number_chothia_light(sv, sequence)?,
        Scheme::Martin => number_martin_heavy(sv, sequence)?,
        Scheme::Aho => number_aho(sv, sequence, chain)?,
        Scheme::Chothia => unreachable!("handled above"),
    };
    let residues = cells
        .into_iter()
        .filter_map(|((n, ins), si)| si.map(|si| (n, ins.trim().to_string(), si)))
        .collect();
    Some(Numbering { residues })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A heavy-chain-like sequence with every IMGT position but 10 (IMGT leaves it empty in
    /// most VH domains) and the CDR3 of 8 residues, as a clean state vector.
    fn vh_state_vector() -> (Vec<u8>, Vec<Sv>) {
        let (seq, sv) = vh_matches();
        (seq, fill_deletes(&sv))
    }

    fn vh_matches() -> (Vec<u8>, Vec<Sv>) {
        // FR1 (1–26, no 10), CDR1 8, FR2 (39–55), CDR2 8, FR3 (66–104, no 73), CDR3 8, FR4 (118–128).
        let fr1 = "EVQLVESGGLVQPGGSLRLSCAAS"; // 24 residues: 1–9, 11–26 less two: use IMGT ids below
        let _ = fr1;
        let mut seq = Vec::new();
        let mut sv = Vec::new();
        let push = |ids: &[i32], text: &str, seq: &mut Vec<u8>, sv: &mut Vec<Sv>| {
            assert_eq!(ids.len(), text.len(), "{text}");
            for (id, c) in ids.iter().zip(text.bytes()) {
                sv.push(Sv::m(*id, seq.len()));
                seq.push(c);
            }
        };
        let ids = |a: i32, b: i32| (a..=b).collect::<Vec<_>>();
        // FR1: E1 V2 Q3 L4 V5 E6 S7 G8 G9 (10 deleted) G11 L12 V13 Q14 P15 G16 G17 S18 L19 R20 L21 S22 C23 A24 A25 S26
        let mut fr1_ids = ids(1, 9);
        fr1_ids.extend(ids(11, 26));
        push(&fr1_ids, "EVQLVESGGGLVQPGGSLRLSCAAS", &mut seq, &mut sv);
        // CDR1 (IMGT 27–38, 8 residues: 27 28 29 30 35 36 37 38).
        push(&[27, 28, 29, 30, 35, 36, 37, 38], "GFTFSSYA", &mut seq, &mut sv);
        // FR2 39–55.
        push(&ids(39, 55), "MSWVRQAPGKGLEWVSA", &mut seq, &mut sv);
        // CDR2 56–65 (8 residues: 56 57 58 59 62 63 64 65).
        push(&[56, 57, 58, 59, 62, 63, 64, 65], "ISGSGGST", &mut seq, &mut sv);
        // FR3 66–104 without 73.
        let mut fr3 = ids(66, 72);
        fr3.extend(ids(74, 104));
        push(&fr3, "YYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYC", &mut seq, &mut sv);
        // CDR3: 8 residues at 105–110 and 113–117 less … use 105–108, 114–117.
        push(&[105, 106, 107, 108, 114, 115, 116, 117], "AKDYYGMD", &mut seq, &mut sv);
        // FR4 118–128.
        push(&ids(118, 128), "WGQGTTVTVSS", &mut seq, &mut sv);
        (seq, sv)
    }

    fn label_of(n: &Numbering, seq: &[u8], c: u8, nth: usize) -> String {
        let (num, ins, _) = n
            .residues
            .iter()
            .filter(|(_, _, si)| seq[*si] == c)
            .nth(nth)
            .expect("residue");
        format!("{num}{ins}")
    }

    #[test]
    fn imgt_keeps_the_framework_and_the_conserved_residues_where_imgt_puts_them() {
        let (seq, sv) = vh_state_vector();
        let n = number(Scheme::Imgt, &sv, &seq, 'H').expect("numbered");
        // Cys 23, Trp 41, Cys 104 (the first C, the W of FR2, the second C).
        assert_eq!(label_of(&n, &seq, b'C', 0), "23");
        assert_eq!(label_of(&n, &seq, b'W', 0), "41");
        assert_eq!(label_of(&n, &seq, b'C', 1), "104");
        // Every residue is numbered once, in order, with no repeated label.
        assert_eq!(n.residues.len(), seq.len());
        let labels: Vec<String> = n.residues.iter().map(|(a, b, _)| format!("{a}{b}")).collect();
        let unique: std::collections::HashSet<_> = labels.iter().collect();
        assert_eq!(unique.len(), labels.len());
        // CDR3 of eight residues is numbered symmetrically: 105–108 and 114–117.
        let cdr3: Vec<&str> = labels[labels.iter().position(|l| l == "105").unwrap()..][..8]
            .iter()
            .map(String::as_str)
            .collect();
        assert_eq!(cdr3, ["105", "106", "107", "108", "114", "115", "116", "117"]);
    }

    #[test]
    fn kabat_chothia_and_martin_put_the_conserved_residues_at_their_own_numbers() {
        let (seq, sv) = vh_state_vector();
        // Heavy chain: Cys 22, Trp 36, Cys 92 in Kabat, Chothia and Martin.
        for scheme in [Scheme::Kabat, Scheme::Chothia, Scheme::Martin] {
            let n = number(scheme, &sv, &seq, 'H').unwrap_or_else(|| panic!("{scheme:?}"));
            assert_eq!(label_of(&n, &seq, b'C', 0), "22", "{scheme:?}");
            assert_eq!(label_of(&n, &seq, b'W', 0), "36", "{scheme:?}");
            assert_eq!(label_of(&n, &seq, b'C', 1), "92", "{scheme:?}");
            assert_eq!(n.residues.len(), seq.len(), "{scheme:?}");
        }
        // A heavy CDR3 of 8 in Kabat/Chothia: 93–102 less two (the last two before 103), then FR4 at 103.
        let n = number(Scheme::Kabat, &sv, &seq, 'H').unwrap();
        let w = n.residues.iter().find(|(_, _, si)| seq[*si] == b'W' && *si > 100).unwrap();
        assert_eq!(w.0, 103, "the W of FR4 is 103 in Kabat");
    }

    #[test]
    fn schemes_parse_and_every_scheme_numbers_the_same_residues() {
        for s in Scheme::ALL {
            assert_eq!(Scheme::parse(s.word()), Some(s));
        }
        let (seq, sv) = vh_state_vector();
        for s in Scheme::ALL {
            let n = number(s, &sv, &seq, 'H').unwrap_or_else(|| panic!("{s:?}"));
            let idx: Vec<usize> = n.residues.iter().map(|r| r.2).collect();
            assert_eq!(idx, (0..seq.len()).collect::<Vec<_>>(), "{s:?}");
        }
    }

    #[test]
    fn long_loops_get_insertion_codes_in_the_schemes_own_places() {
        // A CDR1 of 12 residues (IMGT's maximum) and a CDR3 of 20.
        let mut seq = Vec::new();
        let mut sv = Vec::new();
        let add = |id: i32, kind: u8, c: u8, seq: &mut Vec<u8>, sv: &mut Vec<Sv>| {
            sv.push(Sv { id, kind, si: Some(seq.len()) });
            seq.push(c);
        };
        for id in 1..=26 {
            if id != 10 {
                add(id, b'm', b'A', &mut seq, &mut sv);
            }
        }
        for id in 27..=38 {
            add(id, b'm', b'G', &mut seq, &mut sv);
        }
        for id in 39..=55 {
            add(id, b'm', b'A', &mut seq, &mut sv);
        }
        for id in 56..=65 {
            add(id, b'm', b'S', &mut seq, &mut sv);
        }
        for id in 66..=104 {
            if id != 73 {
                add(id, b'm', b'A', &mut seq, &mut sv);
            }
        }
        for id in 105..=117 {
            add(id, b'm', b'D', &mut seq, &mut sv);
        }
        for _ in 0..7 {
            add(111, b'i', b'D', &mut seq, &mut sv);
        }
        for id in 118..=128 {
            add(id, b'm', b'W', &mut seq, &mut sv);
        }
        let n = number(Scheme::Imgt, &sv, &seq, 'H').unwrap();
        let labels: Vec<String> = n.residues.iter().map(|(a, b, _)| format!("{a}{b}")).collect();
        // Seven extra CDR3 residues land on 111 and 112, alternating, around the center.
        assert!(labels.contains(&"111A".to_string()) && labels.contains(&"112A".to_string()));
        assert!(labels.iter().filter(|l| l.starts_with("111") || l.starts_with("112")).count() >= 8);
        let kabat = number(Scheme::Kabat, &sv, &seq, 'H').unwrap();
        let k: Vec<String> = kabat.residues.iter().map(|(a, b, _)| format!("{a}{b}")).collect();
        // A CDR1 of 12 residues takes 35A–35B in Kabat; CDR3 of 20 takes 100A–100J.
        assert!(k.contains(&"35A".to_string()) && k.contains(&"100A".to_string()));
        assert!(k.contains(&"100J".to_string()));
    }
}
