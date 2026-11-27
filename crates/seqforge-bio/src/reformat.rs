//! **Antibody reformatting**: give an antibody sequence another constant region and, on it,
//! chosen mutations.
//!
//! The constant region of a chain is found (`crate::antibody::number_eu`) and replaced, from a
//! *cut point* at the junction with the variable domain to the end of the region, by the wild type
//! of the isotype asked for (`human IgG4`, `mouse kappa`…: any reference constant region, whatever
//! chain the variable domain came from). The mutations are then made on that new region, written
//! against the **new isotype's wild type** in EU numbering:
//!
//! * `L234A` — a substitution (the wild-type residue is checked);
//! * `del447` or `delK447` — a deletion;
//! * `insG264` or `insGS264` — residues inserted after position 264 (`264A` for after an
//!   insertion position).
//!
//! Every problem (a wild-type residue that is not what was written, a position the new region
//! does not have, two edits of one position) is reported together, and nothing is made while any
//! remain. When the chain has only a piece of its constant region (a Fab's CH1, an Fc from the
//! hinge) the same piece of the new isotype is taken, matched by EU number; a chain with the
//! whole region gets the whole new one.

use crate::antibody::{Chain, NumberedResidue, NumberedStretch, constant_references, number_eu, reference_residues};
use crate::fc_mutations::Substitution;

/// One edit of the new constant region.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Edit {
    /// `L234A`: wild-type residue, EU label (`234`, `235A`), new residue.
    Sub { label: String, from: char, to: char },
    /// `del447` / `delK447`: the residue at the label, and the residue it must be when given.
    Del { label: String, from: Option<char> },
    /// `insG264`: residues inserted after the label.
    Ins { after: String, residues: String },
}

impl Edit {
    /// The edit as it is written.
    pub fn name(&self) -> String {
        match self {
            Edit::Sub { label, from, to } => format!("{from}{label}{to}"),
            Edit::Del { label, from } => format!("del{}{label}", from.map(String::from).unwrap_or_default()),
            Edit::Ins { after, residues } => format!("ins{residues}{after}"),
        }
    }

    /// The label the edit is made at.
    fn label(&self) -> &str {
        match self {
            Edit::Sub { label, .. } | Edit::Del { label, .. } => label,
            Edit::Ins { after, .. } => after,
        }
    }
}

/// An EU label in order: its number, then its insertion letter (`235` before `235A`).
fn label_key(label: &str) -> Option<(u32, u8)> {
    let digits: String = label.chars().take_while(char::is_ascii_digit).collect();
    let rest = &label[digits.len()..];
    let letter = match rest.len() {
        0 => 0,
        1 if rest.as_bytes()[0].is_ascii_alphabetic() => rest.as_bytes()[0].to_ascii_uppercase() - b'A' + 1,
        _ => return None,
    };
    Some((digits.parse().ok()?, letter))
}

/// `234` or `235A` as a canonical label, or `None`.
fn parse_label(s: &str) -> Option<String> {
    let s = s.trim();
    label_key(s)?;
    Some(s.to_ascii_uppercase())
}

/// Parse one edit: `L234A`, `del447`, `delK447`, `insG264`, `insGS235A`.
pub fn parse_edit(text: &str) -> Result<Edit, String> {
    let t = text.trim();
    let lower = t.to_ascii_lowercase();
    let bad = || format!("{t:?} is not a mutation: write L234A, del447 or delK447, insG264");
    if lower.starts_with("del") {
        let rest = &t[3..];
        let (from, label) = match rest.chars().next() {
            Some(c) if c.is_ascii_alphabetic() && rest.len() > 1 && rest[1..].starts_with(|d: char| d.is_ascii_digit()) => {
                (Some(c.to_ascii_uppercase()), &rest[1..])
            }
            _ => (None, rest),
        };
        let label = parse_label(label).ok_or_else(bad)?;
        return Ok(Edit::Del { label, from });
    }
    if lower.starts_with("ins") {
        let rest = &t[3..];
        let residues: String = rest.chars().take_while(char::is_ascii_alphabetic).collect();
        let label = &rest[residues.len()..];
        if residues.is_empty() {
            return Err(format!("{t:?}: say which residue to insert, such as insG264 (a G after 264)"));
        }
        // A trailing insertion letter belongs to the label (`insG235A`), not the residues.
        let label = parse_label(label).ok_or_else(bad)?;
        let residues = residues.to_ascii_uppercase();
        if !residues.bytes().all(crate::molecule::is_amino_acid) {
            return Err(format!("{t:?}: {residues} is not made of amino-acid letters"));
        }
        return Ok(Edit::Ins { after: label, residues });
    }
    let s = Substitution::parse(t).ok_or_else(bad)?;
    Ok(Edit::Sub { label: s.label.to_ascii_uppercase(), from: s.reference, to: s.residue })
}

/// Parse edits separated by commas, `|`, `;` or spaces.
pub fn parse_edits(text: &str) -> Result<Vec<Edit>, String> {
    text.split(|c: char| c == ',' || c == '|' || c == ';' || c.is_whitespace())
        .filter(|p| !p.trim().is_empty())
        .map(parse_edit)
        .collect()
}

/// What a constant region is, by how the chain is put together.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RegionKind {
    /// An ordinary constant region: a VH with CH1…, a VL with CL.
    Plain,
    /// A CrossMab heavy chain: a VH joined to a light-chain CL (after a short spacer), the hinge
    /// and Fc following it.
    CrossmabHeavy,
    /// A CrossMab light chain: a VL joined to a heavy-chain CH1 (after a short spacer).
    CrossmabLight,
}

/// The short spacer before the swapped domain on a CrossMab heavy chain (before its CL), and on a
/// CrossMab light chain (before its CH1).
pub const SPACER_HEAVY: &str = "SAS";
pub const SPACER_LIGHT: &str = "SS";

/// The kappa CL on a CrossMab heavy chain starts at V110: its `RT` (108-109) is not there.
const KAPPA_ON_HEAVY: (&str, &str) = ("110", "214");
/// What a CrossMab light chain takes from a heavy isotype: CH1 and the upper hinge to its first
/// cysteine.
const CH1_HINGE: (&str, &str) = ("118", "220");
/// The Fc of a CrossMab heavy chain starts after the CL's last residue (EU 221, past the hinge's
/// first cysteine, which the CL's own last cysteine stands in for).
const FC_FROM: &str = "221";
/// The isotype a CrossMab's hinge and Fc come from unless another is chosen.
pub const DEFAULT_HEAVY: &str = "human IgG1";

/// A constant region found in a sequence.
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    /// `[start, end)` in the sequence: what a reformat replaces unless told otherwise. A
    /// CrossMab's spacer is part of it.
    pub start: usize,
    pub end: usize,
    /// The chain the constant region belongs to (a CrossMab heavy chain is heavy).
    pub chain: Chain,
    /// What it matched: `human IgG1`, `mouse kappa`; for a CrossMab heavy chain
    /// `human kappa + human IgG1`.
    pub reference: String,
    /// The EU labels of its first and last numbered residue.
    pub first_label: String,
    pub last_label: String,
    pub kind: RegionKind,
    /// The chain of the variable domain just before it (`H`, `K` or `L`), when one was found.
    pub variable: Option<char>,
    /// How many residues of CrossMab spacer the region starts with.
    pub spacer_len: usize,
    /// For a CrossMab: the light-chain CL and the heavy isotype it carries.
    pub light_ref: Option<String>,
    pub heavy_ref: Option<String>,
}

/// A region with the numbered residues behind it.
struct Found {
    region: Region,
    residues: Vec<NumberedResidue>,
    /// The single reference it matched (none for a CrossMab's two joined parts).
    source: Option<String>,
}

/// Find the constant regions of `seq`: each numbered stretch, a light-chain CL followed closely
/// by a heavy-chain stretch joined into one CrossMab heavy-chain constant region, and each
/// region's kind and spacer by what joins it to the variable domain before it.
fn analyze(seq: &[u8]) -> Vec<Found> {
    let mut stretches: Vec<NumberedStretch> = number_eu(seq).into_iter().filter(|s| s.numbered && !s.residues.is_empty()).collect();
    stretches.sort_by_key(|s| s.start);
    let domains: Vec<(char, usize)> =
        crate::antibody_v::number_variable(crate::antibody_v::Germlines::builtin(), seq, crate::antibody_scheme::Scheme::Imgt)
            .iter()
            .map(|d| (d.chain, d.end))
            .collect();
    let mut out = Vec::new();
    let mut i = 0;
    while i < stretches.len() {
        let s = &stretches[i];
        // A light-chain CL with a heavy-chain stretch right behind it: a CrossMab heavy chain's
        // CL, hinge and Fc.
        let joined = stretches
            .get(i + 1)
            .filter(|t| s.chain == Chain::Light && t.chain == Chain::Heavy && t.start >= s.end && t.start - s.end <= 10);
        let variable = domains
            .iter()
            .filter(|(_, end)| *end <= s.start && s.start - *end <= 12)
            .max_by_key(|(_, end)| *end)
            .map(|(c, _)| *c);
        let kind = match (joined.is_some(), s.chain, variable) {
            (true, ..) | (_, Chain::Light, Some('H')) => RegionKind::CrossmabHeavy,
            (_, Chain::Heavy, Some('K' | 'L')) => RegionKind::CrossmabLight,
            _ => RegionKind::Plain,
        };
        let spacer = match kind {
            RegionKind::CrossmabHeavy => SPACER_HEAVY,
            RegionKind::CrossmabLight => SPACER_LIGHT,
            RegionKind::Plain => "",
        };
        let spacer_len = if !spacer.is_empty() && s.start >= spacer.len() && seq[s.start - spacer.len()..s.start].eq_ignore_ascii_case(spacer.as_bytes()) {
            spacer.len()
        } else {
            0
        };
        let mut residues = s.residues.clone();
        let (end, reference, last_label, source, heavy_ref) = match joined {
            Some(t) => {
                residues.extend(t.residues.iter().cloned());
                (
                    t.end,
                    format!("{} + {}", s.reference, t.reference),
                    t.residues.last().map(|r| r.label()),
                    None,
                    Some(t.reference.clone()),
                )
            }
            None => (
                s.end,
                s.reference.clone(),
                s.residues.last().map(|r| r.label()),
                Some(s.reference.clone()),
                (s.chain == Chain::Heavy).then(|| s.reference.clone()),
            ),
        };
        let light_ref = (s.chain == Chain::Light && kind == RegionKind::CrossmabHeavy).then(|| s.reference.clone());
        out.push(Found {
            region: Region {
                start: s.start - spacer_len,
                end,
                chain: if joined.is_some() { Chain::Heavy } else { s.chain },
                reference,
                first_label: s.residues.first().map(|r| r.label()).unwrap_or_default(),
                last_label: last_label.unwrap_or_default(),
                kind,
                variable,
                spacer_len,
                light_ref,
                heavy_ref: if kind == RegionKind::Plain { None } else { heavy_ref },
            },
            residues,
            source,
        });
        i += if joined.is_some() { 2 } else { 1 };
    }
    out
}

/// The constant regions in `seq` that could be numbered.
pub fn constant_regions(seq: &[u8]) -> Vec<Region> {
    analyze(seq).into_iter().map(|f| f.region).collect()
}

/// What to make.
#[derive(Debug, Clone)]
pub struct Options<'a> {
    /// Which constant region of the sequence (an index into [`constant_regions`]).
    pub region: usize,
    /// The cut, `[start, end)` of what is replaced; the region's own extent when not given.
    pub cut: Option<(usize, usize)>,
    /// Instead of a cut by position: replace the residues of the constant region from EU label
    /// `.0` to `.1`, inclusive (`118`, `215` is CH1).
    pub replace: Option<(&'a str, &'a str)>,
    /// The reference constant region to give it: `human IgG4`. With `crossmab`, the isotype of
    /// the swapped domain: a light-chain CL on a heavy chain, a heavy isotype's CH1 on a light
    /// chain.
    pub target: &'a str,
    /// Use only the piece of the new isotype from EU label `.0` to `.1`, inclusive, instead of
    /// the piece that matches what is replaced.
    pub take: Option<(&'a str, &'a str)>,
    /// Residues joined between what stays and the new region: added unless the sequence before
    /// the cut already ends with them. A CrossMab supplies its own.
    pub spacer: Option<&'a str>,
    /// Make a **CrossMab** chain: a heavy chain (VH) gets a light-chain CL after its spacer and
    /// then the hinge and Fc of the `heavy` isotype; a light chain (VL) gets the CH1 of the
    /// `target` heavy isotype after its spacer. The whole constant region is replaced, so
    /// reformatting an existing CrossMab, spacer included, works the same.
    pub crossmab: bool,
    /// The heavy isotype of a CrossMab heavy chain's hinge and Fc (default `human IgG1`).
    pub heavy: Option<&'a str>,
    pub edits: &'a [Edit],
}

/// A reformatted sequence and what was done.
#[derive(Debug, Clone, PartialEq)]
pub struct Reformatted {
    pub sequence: Vec<u8>,
    /// What was replaced in the original, `[start, end)`.
    pub cut: (usize, usize),
    /// The EU labels of the first and last numbered residue replaced (none when the cut holds
    /// no numbered residue).
    pub replaced_first: Option<String>,
    pub replaced_last: Option<String>,
    /// The new constant region as it went in (mutations made), `[start, end)` of `sequence`.
    pub inserted: (usize, usize),
    /// The EU labels of the new region's first and last numbered residue.
    pub new_first: Option<String>,
    pub new_last: Option<String>,
    /// The edits made, as written.
    pub applied: Vec<String>,
    /// The spacer that was added before the new region (empty when none was asked for, or the
    /// sequence already had it).
    pub spacer_added: String,
    /// What the new constant region is: `human IgG4`, or for a CrossMab
    /// `human kappa CL + human IgG1` / `human IgG1 CH1`.
    pub description: String,
    /// Whether it is a CrossMab chain.
    pub crossmab: bool,
}

/// The indices `[lo, hi]` of `target` from EU label `from` to `to` inclusive (to the end when
/// `to` is `None`).
fn piece_range(target: &[(Option<String>, char)], name: &str, from: &str, to: Option<&str>) -> Result<(usize, usize), String> {
    let (kf, kt) = (label_key(from), to.and_then(label_key));
    let lo = target.iter().position(|(l, _)| l.as_deref().and_then(label_key).zip(kf).is_some_and(|(x, y)| x >= y));
    let hi = match to {
        Some(_) => target.iter().rposition(|(l, _)| l.as_deref().and_then(label_key).zip(kt).is_some_and(|(x, y)| x <= y)),
        None => Some(target.len().saturating_sub(1)),
    };
    match (lo, hi) {
        (Some(l), Some(h)) if l <= h => Ok((l, h)),
        _ => Err(format!("{name} has no residues from EU {from} to {}", to.unwrap_or("its end"))),
    }
}

/// The residues of `target` from EU label `from` to `to` inclusive (to the end when `None`).
fn piece<'a>(target: &'a [(Option<String>, char)], name: &str, from: &str, to: Option<&str>) -> Result<&'a [(Option<String>, char)], String> {
    piece_range(target, name, from, to).map(|(l, h)| &target[l..=h])
}

/// Reformat `seq`. All the problems found come back together.
pub fn reformat(seq: &[u8], o: &Options<'_>) -> Result<Reformatted, Vec<String>> {
    let found = analyze(seq);
    let Some(found) = found.get(o.region) else {
        return Err(vec![if found.is_empty() {
            "no constant region was found in this sequence, so there is nothing to reformat".to_string()
        } else {
            format!("this sequence has {} constant region(s); there is no number {}", found.len(), o.region + 1)
        }]);
    };
    let region = &found.region;
    let (cut_start, cut_end) = match (o.replace, o.cut) {
        (Some((a, b)), _) => {
            let (ka, kb) = (label_key(a), label_key(b));
            let inside = |r: &&NumberedResidue| {
                let k = label_key(&r.label());
                k.zip(ka).is_some_and(|(k, a)| k >= a) && k.zip(kb).is_some_and(|(k, b)| k <= b)
            };
            let first = found.residues.iter().find(inside);
            let last = found.residues.iter().rev().find(inside);
            match first.zip(last) {
                Some((f, l)) => (f.index, l.index + 1),
                None => {
                    return Err(vec![format!("this sequence's constant region has no residues from EU {a} to {b}")]);
                }
            }
        }
        (None, cut) => cut.unwrap_or((region.start, region.end)),
    };
    if cut_start >= cut_end || cut_end > seq.len() {
        return Err(vec![format!("the cut {cut_start}\u{2013}{cut_end} is not inside the sequence (length {})", seq.len())]);
    }

    // What the cut replaces, by EU label.
    let inside: Vec<&NumberedResidue> = found.residues.iter().filter(|r| r.index >= cut_start && r.index < cut_end).collect();
    let replaced_first = inside.first().map(|r| r.label());
    let replaced_last = inside.last().map(|r| r.label());

    let refs = constant_references();
    let chain_of = |name: &str| refs.iter().find(|r| r.name == name).map(|r| r.chain);
    let labeled = |v: &[(Option<String>, char)]| {
        (v.iter().find_map(|(l, _)| l.clone()), v.iter().rev().find_map(|(l, _)| l.clone()))
    };

    // The new constant region: its residues with their EU labels, what it is, and the spacer
    // that goes before it.
    let mut errors = Vec::new();
    let mut default_spacer: Option<&str> = None;
    let mut description = o.target.to_string();
    let segment: Vec<(Option<String>, char)>;
    if o.crossmab {
        // A heavy chain (what carries a VH, or whose constant region is heavy) gets a CL and Fc;
        // a light chain a CH1.
        let heavy_build = match (region.kind, region.variable) {
            (RegionKind::CrossmabHeavy, _) => true,
            (RegionKind::CrossmabLight, _) => false,
            (RegionKind::Plain, Some('H')) => true,
            (RegionKind::Plain, Some(_)) => false,
            (RegionKind::Plain, None) => region.chain == Chain::Heavy,
        };
        let Some(target) = reference_residues(o.target) else {
            return Err(vec![format!("{:?} is not a constant region that can be numbered (see `reformat-info`)", o.target)]);
        };
        if heavy_build {
            if chain_of(o.target) != Some(Chain::Light) {
                return Err(vec![format!(
                    "a CrossMab heavy chain takes a light-chain constant region ({} is not): choose human kappa or a lambda",
                    o.target
                )]);
            }
            let kappa = refs.iter().any(|r| r.name == o.target && r.via == crate::antibody_refs::Via::Kappa);
            let mut parts: Vec<(Option<String>, char)> = if kappa {
                match piece(&target, o.target, KAPPA_ON_HEAVY.0, Some(KAPPA_ON_HEAVY.1)) {
                    Ok(p) => p.to_vec(),
                    Err(e) => return Err(vec![e]),
                }
            } else {
                target.clone()
            };
            description = format!("{} CL", o.target);
            // The hinge and Fc follow when the chain has them (a Fab-like VH-CL does not).
            let has_fc = region.last_label.parse::<u32>().is_ok_and(|n| n >= 221)
                || label_key(&region.last_label).is_some_and(|(n, _)| n >= 221);
            if has_fc {
                let heavy = o.heavy.unwrap_or(DEFAULT_HEAVY);
                if chain_of(heavy) != Some(Chain::Heavy) {
                    return Err(vec![format!("{heavy:?} is not a heavy-chain isotype (the hinge and Fc of a CrossMab heavy chain)")]);
                }
                let Some(fc) = reference_residues(heavy) else {
                    return Err(vec![format!("{heavy:?} is not a constant region that can be numbered")]);
                };
                match piece(&fc, heavy, FC_FROM, None) {
                    Ok(p) => parts.extend(p.iter().cloned()),
                    Err(e) => return Err(vec![e]),
                }
                description = format!("{} CL + {heavy}", o.target);
            }
            default_spacer = Some(SPACER_HEAVY);
            segment = parts;
        } else {
            if chain_of(o.target) != Some(Chain::Heavy) {
                return Err(vec![format!(
                    "a CrossMab light chain takes the CH1 of a heavy isotype ({} is not): choose human IgG1 or another IgG",
                    o.target
                )]);
            }
            segment = match piece(&target, o.target, CH1_HINGE.0, Some(CH1_HINGE.1)) {
                Ok(p) => p.to_vec(),
                Err(e) => return Err(vec![e]),
            };
            description = format!("{} CH1", o.target);
            default_spacer = Some(SPACER_LIGHT);
        }
    } else {
        // The target's whole sequence with its labels.
        let Some(target) = reference_residues(o.target) else {
            return Err(vec![format!("{:?} is not a constant region that can be numbered (see `reformat-info`)", o.target)]);
        };
        let (src_first, src_last) = found.source.as_deref().and_then(reference_residues).as_deref().map_or((None, None), labeled);
        // A chain joined as a CrossMab, or one whose labels are not its own reference's, has
        // the whole new region.
        let own = found.source.is_some() && region.kind == RegionKind::Plain;
        let same_family = chain_of(o.target) == Some(region.chain);
        let mut lo = 0usize;
        let mut hi = target.len() - 1;
        // A chain that stops one or two residues short of its reference's last (the C-terminal
        // Lys of an IgG) still has the whole region: the new isotype keeps *its own* end.
        let reaches = |label: &Option<String>, edge: &Option<String>, near: u32, upward: bool| {
            match (label.as_deref().and_then(label_key), edge.as_deref().and_then(label_key)) {
                (Some(l), Some(e)) => {
                    if upward { l.0 + near >= e.0 } else { l.0 <= e.0 + near }
                }
                _ => false,
            }
        };
        if let Some((a, b)) = o.take {
            match piece_range(&target, o.target, a, Some(b)) {
                Ok((l, h)) => (lo, hi) = (l, h),
                Err(e) => return Err(vec![e]),
            }
        } else if own && same_family {
            if let (Some(first), false) = (replaced_first.as_deref(), reaches(&replaced_first, &src_first, 0, false)) {
                let k = label_key(first);
                lo = target
                    .iter()
                    .position(|(l, _)| l.as_deref().and_then(label_key).zip(k).is_some_and(|(a, b)| a >= b))
                    .unwrap_or(target.len());
            }
            if let (Some(last), false) = (replaced_last.as_deref(), reaches(&replaced_last, &src_last, 2, true)) {
                let k = label_key(last);
                hi = target
                    .iter()
                    .rposition(|(l, _)| l.as_deref().and_then(label_key).zip(k).is_some_and(|(a, b)| a <= b))
                    .unwrap_or(0);
            }
        }
        if lo > hi || lo >= target.len() {
            return Err(vec![format!(
                "{} has no residues in the region being replaced ({} to {})",
                o.target,
                replaced_first.clone().unwrap_or_default(),
                replaced_last.clone().unwrap_or_default()
            )]);
        }
        segment = target[lo..=hi].to_vec();
    }
    let segment = &segment[..];
    let (seg_first, seg_last) = labeled(segment);

    // Make the edits, against the segment's labels.
    let find = |label: &str| segment.iter().position(|(l, _)| l.as_deref() == Some(label));
    let range = match (&seg_first, &seg_last) {
        (Some(a), Some(b)) => format!("{a}\u{2013}{b}"),
        _ => String::new(),
    };
    let missing = |label: &str, what: &str| {
        format!("{what}{label}: {description} has no position {label} in the replaced region ({range})")
    };
    let mut subs: Vec<Option<char>> = vec![None; segment.len()];
    let mut dels = vec![false; segment.len()];
    let mut inserts: Vec<String> = vec![String::new(); segment.len()];
    let mut touched: std::collections::HashMap<usize, String> = std::collections::HashMap::new();
    for e in o.edits {
        let Some(i) = find(e.label()) else {
            errors.push(missing(e.label(), &format!("{}: ", e.name())));
            continue;
        };
        let have = segment[i].1;
        // One position is edited once (an insertion after it does not count: it adds beside it).
        if !matches!(e, Edit::Ins { .. }) {
            if let Some(prev) = touched.insert(i, e.name()) {
                errors.push(format!("{} and {prev} both change position {}", e.name(), e.label()));
                continue;
            }
        }
        match e {
            Edit::Sub { from, to, label } => {
                if have != *from {
                    errors.push(format!("{}: position {label} of {description} is {have}, not {from}", e.name()));
                } else {
                    subs[i] = Some(*to);
                }
            }
            Edit::Del { from, label } => match from {
                Some(f) if *f != have => {
                    errors.push(format!("{}: position {label} of {description} is {have}, not {f}", e.name()));
                }
                _ => dels[i] = true,
            },
            Edit::Ins { residues, .. } => inserts[i].push_str(residues),
        }
    }
    if !errors.is_empty() {
        return Err(errors);
    }

    let mut new_region: Vec<u8> = Vec::new();
    // The spacer joins the variable domain to the new region, unless it is already there.
    let mut spacer_added = String::new();
    if let Some(sp) = o.spacer.or(default_spacer).map(|s| s.trim().to_ascii_uppercase()).filter(|s| !s.is_empty()) {
        let before = &seq[..cut_start];
        if !before.to_ascii_uppercase().ends_with(sp.as_bytes()) {
            new_region.extend(sp.bytes());
            spacer_added = sp;
        }
    }
    // Where each kept residue ends up, to give the new region's first and last label.
    let mut first_new: Option<String> = None;
    let mut last_new: Option<String> = None;
    for (i, (label, aa)) in segment.iter().enumerate() {
        if !dels[i] {
            new_region.push(subs[i].unwrap_or(*aa) as u8);
            if let Some(l) = label {
                first_new.get_or_insert_with(|| l.clone());
                last_new = Some(l.clone());
            }
        }
        new_region.extend(inserts[i].bytes());
    }
    if new_region.is_empty() {
        return Err(vec!["the edits delete the whole constant region".to_string()]);
    }

    let mut sequence = seq[..cut_start].to_vec();
    let inserted_start = sequence.len();
    sequence.extend(&new_region);
    let inserted = (inserted_start, sequence.len());
    sequence.extend(&seq[cut_end..]);
    Ok(Reformatted {
        sequence,
        cut: (cut_start, cut_end),
        replaced_first,
        replaced_last,
        inserted,
        new_first: first_new,
        new_last: last_new,
        applied: o.edits.iter().map(Edit::name).collect(),
        spacer_added,
        description,
        crossmab: o.crossmab,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The variable domain of the test heavy chain.
    const VH: &str = "EVQLVESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKDYWGQGTLVTVSS";

    /// A human IgG1 heavy chain: a VH, then the whole constant region.
    fn igg1_heavy() -> Vec<u8> {
        let vh = VH;
        let c = crate::antibody::constant_reference("human IgG1").unwrap();
        format!("{vh}{c}").into_bytes()
    }

    fn residue_at(seq: &[u8], reference: &str, label: &str) -> char {
        let r = reference_residues(reference).unwrap();
        let _ = seq;
        r.iter().find(|(l, _)| l.as_deref() == Some(label)).unwrap().1
    }

    #[test]
    fn edits_are_written_three_ways() {
        assert_eq!(parse_edit("L234A").unwrap(), Edit::Sub { label: "234".into(), from: 'L', to: 'A' });
        assert_eq!(parse_edit("p235Ag").unwrap(), Edit::Sub { label: "235A".into(), from: 'P', to: 'G' });
        assert_eq!(parse_edit("del447").unwrap(), Edit::Del { label: "447".into(), from: None });
        assert_eq!(parse_edit("delK447").unwrap(), Edit::Del { label: "447".into(), from: Some('K') });
        assert_eq!(parse_edit("insG264").unwrap(), Edit::Ins { after: "264".into(), residues: "G".into() });
        assert_eq!(parse_edit("insGS235A").unwrap(), Edit::Ins { after: "235A".into(), residues: "GS".into() });
        assert!(parse_edit("ins264A").unwrap_err().contains("which residue"));
        assert!(parse_edit("hello").is_err());
        assert_eq!(parse_edits("L234A, L235A|P329G del447").unwrap().len(), 4);
        assert_eq!(parse_edit("L234A").unwrap().name(), "L234A");
        assert_eq!(parse_edit("delK447").unwrap().name(), "delK447");
    }

    #[test]
    fn the_constant_region_is_found_and_the_variable_domain_kept() {
        let seq = igg1_heavy();
        let regions = constant_regions(&seq);
        assert_eq!(regions.len(), 1);
        let r = &regions[0];
        assert_eq!(r.reference, "human IgG1");
        assert_eq!((r.first_label.as_str(), r.last_label.as_str()), ("118", "447"));
        assert_eq!(r.start, VH.len(), "the constant region starts where the VH ends");
    }

    #[test]
    fn igg1_becomes_igg4_with_the_variable_domain_untouched() {
        let seq = igg1_heavy();
        let out = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG4", edits: &[] }).unwrap();
        let igg4 = crate::antibody::constant_reference("human IgG4").unwrap();
        assert_eq!(&out.sequence[..VH.len()], &seq[..VH.len()]);
        assert_eq!(&out.sequence[VH.len()..], igg4.as_bytes());
        assert_eq!(out.cut, (VH.len(), seq.len()));
        assert_eq!(out.replaced_first.as_deref(), Some("118"));
    }

    #[test]
    fn mutations_are_read_against_the_new_isotypes_wild_type() {
        let seq = igg1_heavy();
        // LALA on IgG1 itself, then on IgG4, where position 234 is not a leucine.
        let lala = parse_edits("L234A,L235A").unwrap();
        let ok = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &lala }).unwrap();
        let igg1 = crate::antibody::constant_reference("human IgG1").unwrap();
        let mut expected = igg1.into_bytes();
        for (i, (l, _)) in reference_residues("human IgG1").unwrap().iter().enumerate() {
            if matches!(l.as_deref(), Some("234" | "235")) {
                expected[i] = b'A';
            }
        }
        assert_eq!(&ok.sequence[VH.len()..], expected.as_slice());
        let w234 = residue_at(&seq, "human IgG4", "234");
        assert_ne!(w234, 'L', "IgG4 has {w234} at 234");
        let e = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG4", edits: &lala }).unwrap_err();
        assert!(e.iter().any(|m| m.contains("L234A") && m.contains("not L")), "{e:?}");
    }

    #[test]
    fn deletions_and_insertions_change_the_length() {
        let seq = igg1_heavy();
        let base = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &[] }).unwrap();
        let del = parse_edits("delK447").unwrap();
        let out = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &del }).unwrap();
        assert_eq!(out.sequence.len(), base.sequence.len() - 1);
        assert_eq!(out.new_last.as_deref(), Some("446"));
        let ins = parse_edits("insGS264").unwrap();
        let out = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &ins }).unwrap();
        assert_eq!(out.sequence.len(), base.sequence.len() + 2);
        // A wrong wild-type letter on a deletion is refused.
        let bad = parse_edits("delA447").unwrap();
        assert!(reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &bad }).is_err());
    }

    #[test]
    fn every_problem_is_reported_and_nothing_is_made() {
        let seq = igg1_heavy();
        let edits = parse_edits("L234A,L234G,K9999A,G999A").unwrap();
        let e = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &edits }).unwrap_err();
        assert!(e.iter().any(|m| m.contains("both change position 234")), "{e:?}");
        assert!(e.iter().filter(|m| m.contains("no position")).count() == 2, "{e:?}");
        assert!(reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "nope", edits: &[] }).is_err());
        assert!(reformat(&seq[..100], &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &[] }).is_err());
    }

    #[test]
    fn any_isotype_goes_on_any_variable_domain_and_a_fab_keeps_its_piece() {
        let seq = igg1_heavy();
        // A heavy chain given a kappa constant region: the whole of it.
        let kappa = crate::antibody::constant_reference("human kappa").unwrap();
        let out = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human kappa", edits: &[] }).unwrap();
        assert_eq!(&out.sequence[VH.len()..], kappa.as_bytes());
        // A Fab heavy chain (VH-CH1 only) given IgG4: CH1 only, matched by EU number.
        let r = &constant_regions(&seq)[0];
        let ch1_end = r.start
            + crate::antibody::reference_residues("human IgG1")
                .unwrap()
                .iter()
                .position(|(l, _)| l.as_deref() == Some("216"))
                .unwrap();
        let fab = &seq[..ch1_end];
        let out = reformat(fab, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG4", edits: &[] }).unwrap();
        let igg4 = reference_residues("human IgG4").unwrap();
        let ch1_len = igg4.iter().position(|(l, _)| l.as_deref() == Some("216")).unwrap();
        assert_eq!(out.sequence.len(), VH.len() + ch1_len, "VH + IgG4 CH1");
        assert_eq!(out.new_last.as_deref(), Some("215"));
    }

    /// An IgG4 that lacks its C-terminal Lys reformatted to IgG1 gets IgG1's own end, Lys and all:
    /// a deletion belongs to the chain that had it, not to the new isotype.
    #[test]
    fn a_missing_c_terminal_lysine_does_not_follow_the_chain_to_a_new_isotype() {
        let igg4 = crate::antibody::constant_reference("human IgG4").unwrap();
        let igg4_no_k = igg4[..igg4.len() - 1].to_string();
        let seq = format!("{VH}{igg4_no_k}").into_bytes();
        let out = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &[] }).unwrap();
        let igg1 = crate::antibody::constant_reference("human IgG1").unwrap();
        assert_eq!(&out.sequence[VH.len()..], igg1.as_bytes(), "the whole IgG1, K447 included");
        assert_eq!(out.new_last.as_deref(), Some("447"));
    }

    /// CrossMab CH1-CL: the heavy chain's CH1 (EU 118-215) is replaced by a whole light-chain
    /// constant region; the light chain's CL by the CH1 of a heavy isotype.
    #[test]
    fn crossmab_swaps_ch1_and_cl() {
        let seq = igg1_heavy();
        let kappa = crate::antibody::constant_reference("human kappa").unwrap();
        let out = reformat(
            &seq,
            &Options { region: 0, replace: Some(("118", "215")), take: None, spacer: None, crossmab: false, heavy: None, cut: None, target: "human kappa", edits: &[] },
        )
        .unwrap();
        // VH + kappa CL + the rest (hinge, CH2, CH3) of the heavy chain.
        let igg1 = reference_residues("human IgG1").unwrap();
        let ch1_len = igg1.iter().position(|(l, _)| l.as_deref() == Some("216")).unwrap();
        let rest = &seq[VH.len() + ch1_len..];
        assert_eq!(&out.sequence[VH.len()..VH.len() + kappa.len()], kappa.as_bytes());
        assert_eq!(&out.sequence[VH.len() + kappa.len()..], rest);
        assert_eq!(out.replaced_last.as_deref(), Some("215"));
        // The light chain: VL + kappa CL becomes VL + IgG1 CH1.
        let vl = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGQGTKVEIK";
        let light = format!("{vl}{kappa}").into_bytes();
        let out = reformat(
            &light,
            &Options { region: 0, replace: None, take: Some(("118", "215")), spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &[] },
        )
        .unwrap();
        let ch1: Vec<u8> = igg1[..ch1_len].iter().map(|(_, c)| *c as u8).collect();
        assert_eq!(&out.sequence[vl.len()..], ch1.as_slice());
        assert!(reformat(
            &light,
            &Options { region: 0, replace: None, take: Some(("900", "950")), spacer: None, crossmab: false, heavy: None, cut: None, target: "human IgG1", edits: &[] }
        )
        .is_err());
    }

    const VL: &str = "DIQMTQSPSSLSASVGDRVTITCRASQSISSYLNWYQQKPGKAPKLLIYAASSLQSGVPSRFSGSGSGTDFTLTISSLQPEDFATYYCQQSYSTPLTFGQGTKVEIK";
    /// The constant parts of the CrossMab chains in use: each starts with its short spacer.
    const LIGHT_C: &str = "SSASTKGPSVFPLAPSSKSTSGGTAALGCLVKDYFPEPVTVSWNSGALTSGVHTFPAVLQSSGLYSLSSVVTVPSSSLGTQTYICNVNHKPSNTKVDKKVEPKSC";
    const HEAVY_C: &str = "SASVAAPSVFIFPPSDEQLKSGTASVVCLLNNFYPREAKVQWKVDNALQSGNSQESVTEQDSKDSTYSLSSTLTLSKADYEKHKVYACEVTHQGLSSPVTKSFNRGECDKTHTCPPCPAPELLGGPSVFLFPPKPKDTLMISRTPEVTCVVVDVSHEDPEVKFNWYVDGVEVHNAKTKPREEQYNSTYRVVSVLTVLHQDWLNGKEYKCKVSNKALPAPIEKTISKAKGQPREPQVYTLPPSRDELTKNQVSLTCLVKGFYPSDIAVEWESNGQPENNYKTTPPVLDSDGSFFLYSKLTVDKSRWQQGNVFSCSVMHEALHNHYTQKSLSLSPGK";

    fn opts<'a>(target: &'a str, crossmab: bool, heavy: Option<&'a str>) -> Options<'a> {
        Options { region: 0, replace: None, take: None, spacer: None, crossmab, heavy, cut: None, target, edits: &[] }
    }

    /// A CrossMab's chains are recognized as such, spacer included, and the whole constant region
    /// (a heavy chain's CL, hinge and Fc together) is one region.
    #[test]
    fn crossmab_chains_are_recognized_with_their_spacers_and_as_one_region() {
        let light = format!("{VL}{LIGHT_C}").into_bytes();
        let r = &constant_regions(&light)[0];
        assert_eq!(r.kind, RegionKind::CrossmabLight);
        assert_eq!((r.start, r.spacer_len), (VL.len(), 2), "the SS spacer is part of the region");
        assert_eq!((r.reference.as_str(), r.first_label.as_str(), r.last_label.as_str()), ("human IgG1", "118", "220"));
        let heavy = format!("{VH}{HEAVY_C}").into_bytes();
        let regions = constant_regions(&heavy);
        assert_eq!(regions.len(), 1, "the CL and the Fc are one region");
        let r = &regions[0];
        assert_eq!(r.kind, RegionKind::CrossmabHeavy);
        assert_eq!((r.start, r.end, r.spacer_len), (VH.len(), heavy.len(), 3), "SAS, then everything to the end");
        assert_eq!(r.reference, "human kappa + human IgG1");
        assert_eq!((r.light_ref.as_deref(), r.heavy_ref.as_deref()), (Some("human kappa"), Some("human IgG1")));
    }

    /// Ordinary chains become the CrossMab chains in use, and a CrossMab becomes an ordinary
    /// chain again: the cut takes the spacer and all of the constant region.
    #[test]
    fn crossmab_chains_are_made_and_made_ordinary_again() {
        let ordinary_heavy = igg1_heavy();
        let out = reformat(&ordinary_heavy, &opts("human kappa", true, None)).unwrap();
        assert_eq!(out.sequence, format!("{VH}{HEAVY_C}").into_bytes());
        assert_eq!((out.spacer_added.as_str(), out.description.as_str()), ("SAS", "human kappa CL + human IgG1"));
        // And back: the whole CrossMab constant region is replaced by an ordinary IgG1.
        let back = reformat(&out.sequence, &opts("human IgG1", false, None)).unwrap();
        assert_eq!(back.sequence, ordinary_heavy);
        assert_eq!(back.cut, (VH.len(), out.sequence.len()));
        // The light chain, the same way.
        let kappa = crate::antibody::constant_reference("human kappa").unwrap();
        let ordinary_light = format!("{VL}{kappa}").into_bytes();
        let out = reformat(&ordinary_light, &opts("human IgG1", true, None)).unwrap();
        assert_eq!(out.sequence, format!("{VL}{LIGHT_C}").into_bytes());
        let back = reformat(&out.sequence, &opts("human kappa", false, None)).unwrap();
        assert_eq!(back.sequence, ordinary_light, "the SS spacer goes with the CH1");
    }

    /// A CrossMab heavy chain's hinge and Fc can be another isotype (IgG1 unless chosen).
    #[test]
    fn a_crossmab_heavy_chain_takes_the_chosen_heavy_isotype_for_its_hinge_and_fc() {
        let seq = igg1_heavy();
        let igg4 = crate::antibody::reference_residues("human IgG4").unwrap();
        let fc: String = igg4
            .iter()
            .filter(|(l, _)| l.as_deref().and_then(label_key).is_some_and(|k| k >= (221, 0)))
            .map(|(_, c)| *c)
            .collect();
        let out = reformat(&seq, &opts("human kappa", true, Some("human IgG4"))).unwrap();
        let kappa_part = &HEAVY_C[..HEAVY_C.find("DKTHT").unwrap()];
        assert_eq!(out.sequence, format!("{VH}{kappa_part}{fc}").into_bytes());
        assert_eq!(out.description, "human kappa CL + human IgG4");
        // A light-chain isotype is needed for the CL, and a heavy one for the Fc.
        assert!(reformat(&seq, &opts("human IgG4", true, None)).is_err());
        assert!(reformat(&seq, &opts("human kappa", true, Some("human kappa"))).is_err());
        // Mutations on the Fc part are read against it.
        let lala = parse_edits("L234A,L235A").unwrap();
        let ok = reformat(&seq, &Options { edits: &lala, ..opts("human kappa", true, None) }).unwrap();
        assert!(ok.applied.contains(&"L234A".to_string()));
    }
    #[test]
    fn the_cut_can_be_moved() {
        let seq = igg1_heavy();
        // Keep the first residues of CH1 as they are: start the cut later.
        let out = reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: Some((118, seq.len())), target: "human IgG4", edits: &[] }).unwrap();
        assert_eq!(&out.sequence[..118], &seq[..118]);
        assert_eq!(out.cut.0, 118);
        assert!(reformat(&seq, &Options { region: 0, replace: None, take: None, spacer: None, crossmab: false, heavy: None, cut: Some((500, 600)), target: "human IgG4", edits: &[] }).is_err());
    }
}
