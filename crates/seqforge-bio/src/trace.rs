//! Sanger sequencing traces (`.ab1`, the ABIF format): reading one, trimming its poor ends and
//! telling which strand it read.
//!
//! An ABIF file is a table of tagged records. A trace needs five of them:
//!
//! | tag        | what it holds                                                   |
//! |------------|-----------------------------------------------------------------|
//! | `PBAS`     | the base calls (number 2 is the edited calls, 1 the original)   |
//! | `PCON`     | a Phred quality for each call                                   |
//! | `PLOC`     | the sample number of each call's peak                           |
//! | `DATA` 9–12| the four channels, signal against sample number                 |
//! | `FWO_`     | which base each of those four channels is (e.g. `GATC`)         |
//!
//! Everything is big-endian. A record of 4 bytes or fewer keeps its data in the offset field.

use std::ops::Range;
use std::path::Path;

use crate::dna::reverse_complement;

/// One read: its calls, their quality and the signal they came from.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Trace {
    /// The sample's name from the file, or the file's stem.
    pub name: String,
    /// The base calls, upper case.
    pub bases: Vec<u8>,
    /// A Phred quality for each call.
    pub quality: Vec<u8>,
    /// The sample number of each call's peak, in the channels.
    pub peaks: Vec<u32>,
    /// The four channels, in the order of `channel_bases`.
    pub channels: [Vec<i16>; 4],
    /// Which base each channel is (`G`, `A`, `T`, `C` in the file's order).
    pub channel_bases: [u8; 4],
}

impl Trace {
    /// The number of samples in the channels.
    pub fn samples(&self) -> usize {
        self.channels.iter().map(Vec::len).max().unwrap_or(0)
    }
}

/// One record of the ABIF directory.
struct Entry {
    name: [u8; 4],
    number: i32,
    size: usize,
    offset: usize,
    /// The 4 bytes of the offset field, where a small record keeps its data.
    inline: [u8; 4],
}

fn be32(b: &[u8], at: usize) -> Option<u32> {
    Some(u32::from_be_bytes(b.get(at..at + 4)?.try_into().ok()?))
}

fn directory(b: &[u8]) -> Result<Vec<Entry>, String> {
    if b.len() < 34 || &b[..4] != b"ABIF" {
        return Err("not an ABIF (.ab1) file".to_string());
    }
    // The root entry at byte 6 says where the directory is and how long.
    let count = be32(b, 6 + 12).ok_or("truncated ABIF header")? as usize;
    let at = be32(b, 6 + 20).ok_or("truncated ABIF header")? as usize;
    let mut out = Vec::with_capacity(count.min(10_000));
    for i in 0..count.min(10_000) {
        let o = at + i * 28;
        let rec = b.get(o..o + 28).ok_or("the ABIF directory runs past the end of the file")?;
        out.push(Entry {
            name: rec[..4].try_into().expect("4 bytes"),
            number: i32::from_be_bytes(rec[4..8].try_into().expect("4 bytes")),
            size: be32(rec, 16).unwrap_or(0) as usize,
            offset: be32(rec, 20).unwrap_or(0) as usize,
            inline: rec[20..24].try_into().expect("4 bytes"),
        });
    }
    Ok(out)
}

/// The bytes of one record.
fn data<'a>(b: &'a [u8], e: &'a Entry) -> Option<&'a [u8]> {
    if e.size <= 4 {
        Some(&e.inline[..e.size])
    } else {
        b.get(e.offset..e.offset + e.size)
    }
}

fn find<'a>(dir: &'a [Entry], name: &[u8; 4], numbers: &[i32]) -> Option<&'a Entry> {
    numbers
        .iter()
        .find_map(|n| dir.iter().find(|e| &e.name == name && e.number == *n))
}

/// Read a trace from the bytes of an `.ab1` file.
pub fn parse_ab1(bytes: &[u8], fallback_name: &str) -> Result<Trace, String> {
    let dir = directory(bytes)?;
    let need = |name: &[u8; 4], numbers: &[i32]| -> Result<Vec<u8>, String> {
        let e = find(&dir, name, numbers).ok_or_else(|| {
            format!("the file has no {} record: it is not a sequencing trace", String::from_utf8_lossy(name))
        })?;
        data(bytes, e)
            .map(<[u8]>::to_vec)
            .ok_or_else(|| format!("the {} record runs past the end of the file", String::from_utf8_lossy(name)))
    };
    let bases: Vec<u8> = need(b"PBAS", &[2, 1])?
        .iter()
        .map(|b| b.to_ascii_uppercase())
        .collect();
    let quality = need(b"PCON", &[2, 1])?;
    let peaks: Vec<u32> = need(b"PLOC", &[2, 1])?
        .chunks_exact(2)
        .map(|c| u32::from(u16::from_be_bytes([c[0], c[1]])))
        .collect();
    if bases.is_empty() {
        return Err("the trace has no base calls".to_string());
    }
    if quality.len() != bases.len() || peaks.len() != bases.len() {
        return Err(format!(
            "the trace's records disagree: {} calls, {} qualities, {} peaks",
            bases.len(),
            quality.len(),
            peaks.len()
        ));
    }
    // Which base each of DATA 9..12 is; the usual order is G A T C.
    let fwo = need(b"FWO_", &[1]).unwrap_or_else(|_| b"GATC".to_vec());
    let mut channel_bases = [b'G', b'A', b'T', b'C'];
    if fwo.len() >= 4 {
        for (slot, b) in channel_bases.iter_mut().zip(&fwo) {
            *slot = b.to_ascii_uppercase();
        }
    }
    let mut channels: [Vec<i16>; 4] = Default::default();
    for (k, ch) in channels.iter_mut().enumerate() {
        let raw = need(b"DATA", &[9 + k as i32])?;
        *ch = raw
            .chunks_exact(2)
            .map(|c| i16::from_be_bytes([c[0], c[1]]))
            .collect();
    }
    // SMPL is a Pascal string: a length byte, then the text.
    let name = find(&dir, b"SMPL", &[1])
        .and_then(|e| data(bytes, e))
        .and_then(|d| {
            let n = *d.first()? as usize;
            let s = String::from_utf8_lossy(d.get(1..1 + n)?).trim().to_string();
            (!s.is_empty()).then_some(s)
        })
        .unwrap_or_else(|| fallback_name.to_string());
    Ok(Trace {
        name,
        bases,
        quality,
        peaks,
        channels,
        channel_bases,
    })
}

/// Read a trace from an `.ab1` file.
pub fn load_ab1(path: &Path) -> Result<Trace, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("{}: {e}", path.display()))?;
    let stem = path
        .file_stem()
        .map_or_else(|| "read".to_string(), |s| s.to_string_lossy().into_owned());
    parse_ab1(&bytes, &stem).map_err(|e| format!("{}: {e}", path.display()))
}

/// The part of a read worth keeping: the stretch from the first to the last window of
/// `window` calls whose mean quality reaches `min_quality`, narrowed to the first and last
/// call that reaches it itself. Empty when no window does.
pub fn good_range(quality: &[u8], min_quality: u8, window: usize) -> Range<usize> {
    let w = window.clamp(1, quality.len().max(1));
    if quality.len() < w {
        return 0..0;
    }
    let ok = |i: usize| -> bool {
        let s: u32 = quality[i..i + w].iter().map(|&q| u32::from(q)).sum();
        s >= u32::from(min_quality) * w as u32
    };
    let Some(first_w) = (0..=quality.len() - w).find(|&i| ok(i)) else {
        return 0..0;
    };
    let last_w = (0..=quality.len() - w).rev().find(|&i| ok(i)).unwrap_or(first_w);
    let start = (first_w..first_w + w)
        .find(|&i| quality[i] >= min_quality)
        .unwrap_or(first_w);
    let end = (last_w..last_w + w)
        .rev()
        .find(|&i| quality[i] >= min_quality)
        .map_or(last_w + w, |i| i + 1);
    start..end.max(start)
}

/// How many `k`-mers of `read` occur in `reference`.
fn shared_kmers(reference: &std::collections::HashSet<&[u8]>, read: &[u8], k: usize) -> usize {
    if read.len() < k {
        return 0;
    }
    read.windows(k).filter(|w| reference.contains(w)).count()
}

/// Which strand `read` is on, relative to `reference`, by shared 12-mers: `(reversed, hits)`
/// where `hits` is the count for the better orientation. A read that shares nothing returns
/// `(false, 0)`.
pub fn read_orientation(reference: &[u8], read: &[u8]) -> (bool, usize) {
    const K: usize = 12;
    let reference: Vec<u8> = reference.iter().map(u8::to_ascii_uppercase).collect();
    let set: std::collections::HashSet<&[u8]> = if reference.len() >= K {
        reference.windows(K).collect()
    } else {
        std::collections::HashSet::new()
    };
    let read: Vec<u8> = read.iter().map(u8::to_ascii_uppercase).collect();
    let fwd = shared_kmers(&set, &read, K);
    let rev = shared_kmers(&set, &reverse_complement(&read), K);
    if rev > fwd { (true, rev) } else { (false, fwd) }
}

/// The complement of a base, for drawing a reversed read's channels in the colors of the
/// strand that is shown.
pub fn complement_base(b: u8) -> u8 {
    match b.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        o => o,
    }
}

/// Build a minimal ABIF file: the five records a trace needs plus a name. For tests and
/// examples that need a trace without a sequencer.
#[doc(hidden)]
pub fn synthetic_ab1(bases: &[u8], quality: &[u8], name: &str) -> Vec<u8> {
    struct Rec {
        tag: [u8; 4],
        number: i32,
        etype: i16,
        esize: i16,
        count: usize,
        data: Vec<u8>,
    }
    let n = bases.len();
    let peaks: Vec<u8> = (0..n).flat_map(|i| ((i * 10 + 5) as u16).to_be_bytes()).collect();
    let samples = n * 10 + 10;
    // Channel `c` peaks where a base of that channel is called.
    let order = *b"GATC";
    let chan = |c: usize| -> Vec<u8> {
        (0..samples)
            .flat_map(|s| {
                let near = bases.iter().enumerate().any(|(i, &b)| b == order[c] && (s as i32 - (i * 10 + 5) as i32).abs() <= 2);
                (if near { 900i16 } else { 20 }).to_be_bytes()
            })
            .collect()
    };
    let mut smpl = vec![name.len() as u8];
    smpl.extend_from_slice(name.as_bytes());
    let recs = vec![
        Rec { tag: *b"PBAS", number: 2, etype: 2, esize: 1, count: n, data: bases.to_vec() },
        Rec { tag: *b"PCON", number: 2, etype: 1, esize: 1, count: n, data: quality.to_vec() },
        Rec { tag: *b"PLOC", number: 2, etype: 4, esize: 2, count: n, data: peaks },
        Rec { tag: *b"FWO_", number: 1, etype: 2, esize: 1, count: 4, data: order.to_vec() },
        Rec { tag: *b"DATA", number: 9, etype: 4, esize: 2, count: samples, data: chan(0) },
        Rec { tag: *b"DATA", number: 10, etype: 4, esize: 2, count: samples, data: chan(1) },
        Rec { tag: *b"DATA", number: 11, etype: 4, esize: 2, count: samples, data: chan(2) },
        Rec { tag: *b"DATA", number: 12, etype: 4, esize: 2, count: samples, data: chan(3) },
        Rec { tag: *b"SMPL", number: 1, etype: 18, esize: 1, count: smpl.len(), data: smpl },
    ];
    // Header (6 bytes) + root entry (28), then the data, then the directory.
    let mut body: Vec<u8> = Vec::new();
    let mut entries: Vec<[u8; 28]> = Vec::new();
    let base = 34usize;
    for r in &recs {
        let mut e = [0u8; 28];
        e[..4].copy_from_slice(&r.tag);
        e[4..8].copy_from_slice(&r.number.to_be_bytes());
        e[8..10].copy_from_slice(&r.etype.to_be_bytes());
        e[10..12].copy_from_slice(&r.esize.to_be_bytes());
        e[12..16].copy_from_slice(&(r.count as u32).to_be_bytes());
        e[16..20].copy_from_slice(&(r.data.len() as u32).to_be_bytes());
        if r.data.len() <= 4 {
            e[20..20 + r.data.len()].copy_from_slice(&r.data);
        } else {
            e[20..24].copy_from_slice(&((base + body.len()) as u32).to_be_bytes());
            body.extend_from_slice(&r.data);
        }
        entries.push(e);
    }
    let dir_at = base + body.len();
    let mut out = Vec::new();
    out.extend_from_slice(b"ABIF");
    out.extend_from_slice(&101u16.to_be_bytes());
    // the root entry
    let mut root = [0u8; 28];
    root[..4].copy_from_slice(b"tdir");
    root[4..8].copy_from_slice(&1i32.to_be_bytes());
    root[8..10].copy_from_slice(&1023i16.to_be_bytes());
    root[10..12].copy_from_slice(&28i16.to_be_bytes());
    root[12..16].copy_from_slice(&(recs.len() as u32).to_be_bytes());
    root[16..20].copy_from_slice(&((recs.len() * 28) as u32).to_be_bytes());
    root[20..24].copy_from_slice(&(dir_at as u32).to_be_bytes());
    out.extend_from_slice(&root);
    out.extend_from_slice(&body);
    for e in entries {
        out.extend_from_slice(&e);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_trace_is_read_with_its_calls_quality_peaks_and_channels() {
        let bytes = synthetic_ab1(b"ACGTTGCA", &[10, 20, 30, 40, 40, 30, 20, 10], "sample 1");
        let t = parse_ab1(&bytes, "fallback").unwrap();
        assert_eq!(t.name, "sample 1");
        assert_eq!(t.bases, b"ACGTTGCA");
        assert_eq!(t.quality, vec![10, 20, 30, 40, 40, 30, 20, 10]);
        assert_eq!(t.peaks, vec![5, 15, 25, 35, 45, 55, 65, 75]);
        assert_eq!(t.channel_bases, *b"GATC");
        assert_eq!(t.samples(), 90);
        // the G channel peaks where a G was called (call 3 is G at sample 25)
        assert!(t.channels[0][25] > 500 && t.channels[0][5] < 100);
    }

    #[test]
    fn a_file_that_is_not_a_trace_says_so() {
        assert!(parse_ab1(b"hello world, this is not abif data at all", "x").unwrap_err().contains("ABIF"));
        let mut bytes = synthetic_ab1(b"ACGT", &[30; 4], "s");
        // break the directory
        let n = bytes.len();
        bytes.truncate(n - 20);
        assert!(parse_ab1(&bytes, "x").is_err());
    }

    #[test]
    fn the_ends_below_quality_are_trimmed() {
        let mut q = vec![5u8; 12];
        q.extend(vec![35u8; 40]);
        q.extend(vec![8u8; 15]);
        let r = good_range(&q, 20, 10);
        assert_eq!(r, 12..52);
        assert_eq!(good_range(&[5; 30], 20, 10), 0..0, "nothing reaches the limit");
        assert_eq!(good_range(&[40; 30], 20, 10), 0..30);
    }

    #[test]
    fn the_strand_is_found_by_shared_kmers() {
        let reference: Vec<u8> = (0..400u32)
            .map(|i| b"ACGT"[((i * i + 7 * i / 3 + i / 5) % 4) as usize])
            .collect();
        let read = reference[100..220].to_vec();
        assert_eq!(read_orientation(&reference, &read), (false, 109));
        let rc = reverse_complement(&read);
        assert_eq!(read_orientation(&reference, &rc), (true, 109));
        assert_eq!(read_orientation(&reference, b"AAAAAAAAAAAAAAAAAAAA").1, 0);
        assert_eq!(complement_base(b'a'), b'T');
    }
}
