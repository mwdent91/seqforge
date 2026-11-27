//! **Gibson** assembly (`JoinKind::Gibson`): fragments that share end homology are chewed back,
//! annealed on that homology and filled in. Here that is: in bin order and prepared
//! orientation, each fragment's last `k` bases must equal the next one's first `k` bases (the
//! overlap, `k >= min_overlap`, the longest that fits); the product is the fragments laid end
//! to end with each overlap kept once. When the last fragment's end also overlaps the first
//! fragment's start, the product can close into a circle.
//!
//! Overlaps are compared on the top strand, case-insensitively. Like every join the order and
//! orientation are the author's: nothing is reordered or flipped to find a match.

use seqforge_core::document::{Lineage, LineageOp};
use seqforge_core::{
    Annotations, End, Fragment, Orient, PartialPolicy, SeqSlice, Span, Topology, TopologyIntent,
    transport,
};

/// Fragments beyond this number are not tried (matches the other joins).
const MAX_FRAGMENTS: usize = 8;

/// The longest overlap looked for.
const MAX_OVERLAP: usize = 200;

/// The longest `k` in `min..=max` with `a`'s last `k` bases equal to `b`'s first `k`.
pub fn overlap(a: &[u8], b: &[u8], min: usize) -> Option<usize> {
    let max = a.len().min(b.len()).min(MAX_OVERLAP);
    (min.max(1)..=max)
        .rev()
        .find(|&k| a[a.len() - k..].eq_ignore_ascii_case(&b[..k]))
}

/// The overlaps of a combo in order: `n - 1` between neighbours, then (when `closing`) the
/// one from the last fragment back to the first. `None` where there is none.
pub(super) fn overlaps(frags: &[Fragment], min: usize) -> (Vec<Option<usize>>, Option<usize>) {
    let n = frags.len();
    let chain = (0..n.saturating_sub(1))
        .map(|i| overlap(frags[i].bytes(), frags[i + 1].bytes(), min))
        .collect();
    let close = if n >= 2 {
        overlap(frags[n - 1].bytes(), frags[0].bytes(), min)
    } else {
        None
    };
    (chain, close)
}

pub(super) fn gibson(frags: Vec<Fragment>, min_overlap: usize, intent: TopologyIntent) -> Vec<Fragment> {
    let n = frags.len();
    if !(2..=MAX_FRAGMENTS).contains(&n) {
        return Vec::new();
    }
    let (chain, close) = overlaps(&frags, min_overlap);
    if chain.iter().any(Option::is_none) {
        return Vec::new();
    }
    let chain: Vec<usize> = chain.into_iter().flatten().collect();

    // Lay the fragments end to end, each later one starting after its overlap. Its first
    // `k` bases are dropped (the previous fragment already holds them); the features of that
    // stretch go with the previous fragment.
    let mut bytes: Vec<u8> = frags[0].bytes().to_vec();
    let mut parts: Vec<(usize, SeqSlice)> = vec![(0, frags[0].slice.clone())];
    for (i, f) in frags.iter().enumerate().skip(1) {
        let k = chain[i - 1];
        let at = bytes.len();
        bytes.extend_from_slice(&f.bytes()[k..]);
        let ann = Annotations::from_parts(f.slice.features.clone(), f.slice.primers.clone());
        let trimmed = transport::extract(
            f.bytes(),
            &ann,
            Span::new(k, f.len() - k),
            PartialPolicy::TruncatePartials,
            "assembly",
        );
        parts.push((at, trimmed));
    }

    let mut out = Vec::new();
    let mut candidates = Vec::new();
    if matches!(intent, TopologyIntent::Linear | TopologyIntent::Any) {
        candidates.push(Topology::Linear);
    }
    if close.is_some() && matches!(intent, TopologyIntent::Circular | TopologyIntent::Any) {
        candidates.push(Topology::Circular);
    }
    for topo in candidates {
        // A circle's closing overlap is held at both ends: keep it once, at the start.
        let mut b = bytes.clone();
        if topo == Topology::Circular {
            if let Some(k) = close {
                b.truncate(b.len().saturating_sub(k));
            }
        }
        let total = b.len();
        let mut ann = Annotations::default();
        for (at, slice) in &parts {
            if *at < total {
                transport::place(&mut ann, slice, *at, Orient::Identity, true, total);
            }
        }
        let (left, right) = match topo {
            Topology::Circular => (End::Blunt, End::Blunt),
            Topology::Linear => (End::Blunt, End::Blunt),
        };
        out.push(Fragment {
            slice: SeqSlice {
                molecule: Default::default(),
                bytes: b,
                features: ann.iter().cloned().collect(),
                primers: ann.primers().cloned().collect(),
            },
            left,
            right,
            topology: topo,
            lineage: Lineage {
                source_doc: "assembly".to_string(),
                source_range: 0..total,
                op: LineageOp::Extract,
            },
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn frag(bytes: &[u8]) -> Fragment {
        Fragment {
            slice: SeqSlice {
                molecule: Default::default(),
                bytes: bytes.to_vec(),
                features: Vec::new(),
                primers: Vec::new(),
            },
            left: End::Blunt,
            right: End::Blunt,
            topology: Topology::Linear,
            lineage: Lineage {
                source_doc: "t".into(),
                source_range: 0..bytes.len(),
                op: LineageOp::Extract,
            },
        }
    }

    const A: &[u8] = b"AAAACCCCGGGGTTTTACGT";
    const B: &[u8] = b"CCCCGGGGTTTTACGTACACAGAGAGTG"; // starts with A's last 16
    const C: &[u8] = b"CAGAGAGTGAAAACCCCGGGG"; // starts with B's last 9? checked below

    #[test]
    fn the_longest_overlap_is_found_and_kept_once() {
        assert_eq!(overlap(A, B, 8), Some(16));
        assert_eq!(overlap(A, b"TTTTTTTTTTTTTTTT", 8), None);
        let products = gibson(vec![frag(A), frag(B)], 8, TopologyIntent::Linear);
        assert_eq!(products.len(), 1);
        let mut want = A.to_vec();
        want.extend_from_slice(&B[16..]);
        assert_eq!(products[0].bytes(), want.as_slice());
        assert_eq!(products[0].topology, Topology::Linear);
    }

    #[test]
    fn a_circle_closes_when_the_last_end_overlaps_the_first_start() {
        // A -> B -> C where C's end repeats A's start.
        let c: Vec<u8> = {
            let mut c = B[B.len() - 9..].to_vec();
            c.extend_from_slice(b"TGCATGCATGCA");
            c.extend_from_slice(&A[..12]);
            c
        };
        let products = gibson(vec![frag(A), frag(B), frag(&c)], 8, TopologyIntent::Circular);
        assert_eq!(products.len(), 1, "one circular product");
        assert_eq!(products[0].topology, Topology::Circular);
        // A, B's tail, C's middle: the closing 12 bases are held once
        let want_len = A.len() + (B.len() - 16) + (c.len() - 9) - 12;
        assert_eq!(products[0].len(), want_len);
        // a linear intent still gets the open product
        assert_eq!(gibson(vec![frag(A), frag(B), frag(&c)], 8, TopologyIntent::Linear)[0].topology, Topology::Linear);
        let _ = C;
    }

    #[test]
    fn no_overlap_or_too_short_an_overlap_gives_nothing() {
        assert!(gibson(vec![frag(A), frag(b"GGGGGGGGGGGGGGGG")], 8, TopologyIntent::Any).is_empty());
        // 16 shared, but a minimum of 20 is asked
        assert!(gibson(vec![frag(A), frag(B)], 20, TopologyIntent::Any).is_empty());
        assert!(gibson(vec![frag(A)], 8, TopologyIntent::Any).is_empty(), "one piece is not an assembly");
        // the circle does not close without the last-to-first overlap
        let none = gibson(vec![frag(A), frag(B)], 8, TopologyIntent::Circular);
        assert!(none.is_empty());
    }

    #[test]
    fn overlap_is_not_case_sensitive() {
        assert_eq!(overlap(b"aaaaCCCCGGGG", b"ccccgggg", 8), Some(8));
    }
}
