//! A tiny memo of what was last computed for a sequence, shared by whoever asks.
//!
//! Finding the constant regions and the variable domains of a protein costs tens to hundreds
//! of milliseconds (a good many local alignments). The numbering band and the Antibody
//! Properties tab all need them for the same sequence, in different schemes; the memo makes
//! the second and third ask free. It holds the last few sequences by their exact residues, so a
//! hit can never be a stale answer.

use std::sync::{Arc, Mutex};

/// One remembered result: the salt and residues it was computed from, and the result.
type Slot<T> = (u64, Vec<u8>, Arc<T>);

/// The most recent results, newest first, keyed by the exact residues they were computed from.
pub(crate) struct Memo<T> {
    slots: Mutex<Vec<Slot<T>>>,
    keep: usize,
}

impl<T> Memo<T> {
    pub(crate) const fn new(keep: usize) -> Self {
        Self { slots: Mutex::new(Vec::new()), keep }
    }

    /// The result for `seq`: the remembered one, or `compute()` (remembered from now on).
    /// The lock is not held while computing, so two askers may both compute the same thing
    /// once; the answers are equal.
    pub(crate) fn get_or(&self, seq: &[u8], compute: impl FnOnce() -> T) -> Arc<T> {
        self.get_or_salted(seq, 0, compute)
    }

    /// As [`get_or`](Self::get_or), for results that also depend on something else that can
    /// change (`salt`, such as the id of the reference set in force).
    pub(crate) fn get_or_salted(&self, seq: &[u8], salt: u64, compute: impl FnOnce() -> T) -> Arc<T> {
        if let Ok(mut slots) = self.slots.lock() {
            if let Some(i) = slots.iter().position(|(s, k, _)| *s == salt && k == seq) {
                let hit = slots.remove(i);
                let value = hit.2.clone();
                slots.insert(0, hit);
                return value;
            }
        }
        let value = Arc::new(compute());
        if let Ok(mut slots) = self.slots.lock() {
            slots.insert(0, (salt, seq.to_vec(), value.clone()));
            slots.truncate(self.keep);
        }
        value
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::sync::atomic::{AtomicUsize, Ordering};

    #[test]
    fn a_repeat_is_remembered_and_the_oldest_is_forgotten() {
        let memo: Memo<usize> = Memo::new(2);
        let calls = AtomicUsize::new(0);
        let ask = |s: &[u8]| {
            *memo.get_or(s, || {
                calls.fetch_add(1, Ordering::SeqCst);
                s.len()
            })
        };
        assert_eq!(ask(b"AAA"), 3);
        assert_eq!(ask(b"AAA"), 3);
        assert_eq!(calls.load(Ordering::SeqCst), 1, "the second ask was remembered");
        ask(b"BB");
        ask(b"C"); // pushes AAA out (two kept)
        assert_eq!(calls.load(Ordering::SeqCst), 3);
        ask(b"AAA");
        assert_eq!(calls.load(Ordering::SeqCst), 4, "AAA was forgotten");
        // A different sequence is never mistaken for a remembered one.
        assert_eq!(ask(b"AAB"), 3);
    }
}
