//! Circular sequences in alignments: where one plasmid starts relative to another.
//!
//! A circular sequence has no fixed start, so two copies of one plasmid can be written from
//! different places (or on opposite strands) and a plain end-to-end alignment of them is
//! nonsense. [`circular_frame`] finds the strand and rotation that make the second line up with
//! the first, by voting with shared 12-mers; [`rotate_right`] applies it.

use std::collections::HashMap;

use crate::dna::reverse_complement;

const K: usize = 12;
/// The fewest shared 12-mers that agree on one rotation for it to be believed.
const MIN_VOTES: usize = 8;
/// A 12-mer that occurs more often than this in the first sequence is a repeat and does not vote.
const MAX_REPEAT: usize = 4;

/// `s` turned so that its last `by` bases come first (`by` taken modulo its length).
pub fn rotate_right(s: &[u8], by: usize) -> Vec<u8> {
    if s.is_empty() {
        return Vec::new();
    }
    let by = by % s.len();
    let mut out = Vec::with_capacity(s.len());
    out.extend_from_slice(&s[s.len() - by..]);
    out.extend_from_slice(&s[..s.len() - by]);
    out
}

/// How to turn the circular sequence `b` so that it starts where the circular `a` starts:
/// `(reverse, shift)` means reverse-complement `b` first if `reverse`, then [`rotate_right`] it by
/// `shift`. `None` when the two share too little sequence to tell.
///
/// This is the best-supported frame; see [`circular_frames`] for the others.
pub fn circular_frame(a: &[u8], b: &[u8]) -> Option<(bool, usize)> {
    circular_frames(a, b).into_iter().next()
}

/// The frames `(reverse, shift)` that make `b` line up with `a`, the best-supported first (at most
/// four). Two copies of a plasmid that differ by a deletion agree on one frame in front of it and
/// on another behind it, so the frame with most shared 12-mers is not always the one that lines the
/// whole molecule up: the caller aligns under each and keeps the best. Empty when the two share too
/// little sequence to tell.
pub fn circular_frames(a: &[u8], b: &[u8]) -> Vec<(bool, usize)> {
    if a.len() < K || b.len() < K {
        return Vec::new();
    }
    let a: Vec<u8> = a.iter().map(u8::to_ascii_uppercase).collect();
    let b: Vec<u8> = b.iter().map(u8::to_ascii_uppercase).collect();
    let mut index: HashMap<&[u8], Vec<usize>> = HashMap::new();
    for (p, w) in a.windows(K).enumerate() {
        index.entry(w).or_default().push(p);
    }
    let lb = b.len();
    // Every rotation some shared 12-mers agree on, with how many.
    let vote = |seq: &[u8]| -> Vec<(usize, usize)> {
        let mut votes: HashMap<usize, usize> = HashMap::new();
        for (i, w) in seq.windows(K).enumerate() {
            let Some(at) = index.get(w) else { continue };
            if at.len() > MAX_REPEAT {
                continue;
            }
            for &p in at {
                // b[i] sits at a[p], so b must be rotated right by (p - i) to start with a.
                *votes.entry((p % lb + lb - i % lb) % lb).or_default() += 1;
            }
        }
        let mut v: Vec<(usize, usize)> = votes.into_iter().collect();
        v.sort_by_key(|&(shift, n)| (std::cmp::Reverse(n), shift));
        v
    };
    let (fwd, rev) = (vote(&b), vote(&reverse_complement(&b)));
    let total = |v: &[(usize, usize)]| v.first().map_or(0, |c| c.1);
    let (reverse, clusters) = if total(&rev) > total(&fwd) { (true, rev) } else { (false, fwd) };
    let best = total(&clusters);
    if best < MIN_VOTES {
        return Vec::new();
    }
    let mut out: Vec<(bool, usize)> = Vec::new();
    for (shift, n) in clusters {
        // A frame must be believed on its own and carry some real share (a fortieth) of the best one's support;
        // a shift a few bases from one already taken is the same block with a small indel in it.
        let near = |t: &usize| shift.abs_diff(*t).min(lb - shift.abs_diff(*t)) <= 20;
        if n >= MIN_VOTES.max(best / 40) && !out.iter().any(|(_, t)| near(t)) {
            out.push((reverse, shift));
        }
        if out.len() == 4 {
            break;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn seq(seed: u64, n: usize) -> Vec<u8> {
        let mut x = seed.wrapping_mul(7919).wrapping_add(1);
        (0..n)
            .map(|_| {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                b"ACGT"[(x >> 33) as usize % 4]
            })
            .collect()
    }

    #[test]
    fn rotating_right_brings_the_end_to_the_front() {
        assert_eq!(rotate_right(b"ABCDEF", 2), b"EFABCD");
        assert_eq!(rotate_right(b"ABCDEF", 0), b"ABCDEF");
        assert_eq!(rotate_right(b"ABCDEF", 8), b"EFABCD", "modulo the length");
        assert!(rotate_right(b"", 3).is_empty());
    }

    #[test]
    fn the_frame_undoes_a_rotation_and_a_strand_flip() {
        let a = seq(1, 900);
        // b is a written from base 300 on, so it must be rotated right by 600 to start with a.
        let b = rotate_right(&a, 600);
        assert_eq!(circular_frame(&a, &b), Some((false, 300)));
        assert_eq!(rotate_right(&b, 300), a);
        // The other strand, from another place: flip, then rotate.
        let c = reverse_complement(&rotate_right(&a, 123));
        let (rev, shift) = circular_frame(&a, &c).unwrap();
        assert!(rev);
        assert_eq!(rotate_right(&reverse_complement(&c), 0), rotate_right(&a, 123));
        assert_eq!(rotate_right(&reverse_complement(&c), shift), a);
        // Already in frame: nothing to do.
        assert_eq!(circular_frame(&a, &a), Some((false, 0)));
        // Unrelated sequences, or ones too short to say: no answer.
        assert_eq!(circular_frame(&a, &seq(2, 900)), None);
        assert_eq!(circular_frame(b"ACGT", b"ACGT"), None);
    }

    /// A deletion makes the two halves vote for different rotations; both are offered, the bigger
    /// half first.
    #[test]
    fn a_deletion_gives_a_frame_for_each_side_of_it() {
        let a = seq(21, 3000);
        let mut b = a[..400].to_vec();
        b.extend_from_slice(&a[1000..]);
        let b = rotate_right(&b, 1700);
        let frames = circular_frames(&a, &b);
        assert_eq!(frames.len(), 2, "{frames:?}");
        assert!(frames.iter().all(|f| !f.0));
        // Turned by the second, the contig starts where the plasmid does, then skips the deletion.
        let turned = rotate_right(&b, frames[1].1);
        assert_eq!(&turned[..400], &a[..400]);
        assert_eq!(circular_frame(&a, &b), Some(frames[0]));
        assert!(circular_frames(&a, &seq(5, 3000)).is_empty());
    }
}
