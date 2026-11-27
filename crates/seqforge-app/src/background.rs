//! Work that is too slow for a frame, done off the interface thread, newest request winning.
//!
//! Numbering a protein takes tens to hundreds of milliseconds. The numbering band and the
//! Antibody Properties tab needs it for every edit, so they ask a [`Latest`] for it
//! instead of computing inline: the last finished answer stays on screen (marked as out of
//! date) while the next is worked out on a thread, and a burst of edits starts one job for the
//! last of them, not one per keystroke.
//!
//! The pattern each frame is [`Latest::update`] with what the answer should be for (the key) and
//! a way to start the job; then read [`Latest::current`]. [`Latest::busy`] says a repaint is
//! wanted soon, to collect the answer when it lands.

use std::sync::mpsc::{Receiver, TryRecvError, channel};
use std::time::{Duration, Instant};

/// How long the key must hold still before a job starts: typing stays smooth, and a burst of
/// edits is worked out once.
pub const SETTLE: Duration = Duration::from_millis(150);

/// A job to run on a thread.
pub type Job<V> = Box<dyn FnOnce() -> V + Send + 'static>;

/// The newest answer for a key, worked out in the background.
pub struct Latest<K, V> {
    /// The last finished answer, and the key it was made for.
    shown: Option<(K, V)>,
    /// How many answers have been taken in (changes when `current` does).
    generation: u64,
    /// The job in flight, and the key it is for.
    running: Option<(K, Receiver<V>)>,
    /// The newest key asked for that has no answer yet, and since when.
    wanted: Option<(K, Instant)>,
    /// Run each job on the calling thread at once (tests: no waiting, no threads).
    inline: bool,
}

impl<K, V> std::fmt::Debug for Latest<K, V> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Latest")
            .field("has_answer", &self.shown.is_some())
            .field("running", &self.running.is_some())
            .field("waiting", &self.wanted.is_some())
            .finish()
    }
}

impl<K, V> Default for Latest<K, V> {
    fn default() -> Self {
        Self { shown: None, generation: 0, running: None, wanted: None, inline: cfg!(test) }
    }
}

impl<K: PartialEq + Clone, V: Send + 'static> Latest<K, V> {
    /// Make sure the answer for `key` is on its way. `start` is called only when a job is
    /// actually begun, and returns it. Takes in a finished answer first.
    pub fn update(&mut self, key: K, start: impl FnOnce() -> Job<V>) {
        self.poll();
        if self.shown.as_ref().is_some_and(|(k, _)| *k == key) {
            self.wanted = None;
            return;
        }
        if self.running.as_ref().is_some_and(|(k, _)| *k == key) {
            return;
        }
        // Not asked for before, or the key moved on: the clock restarts.
        let since = match &self.wanted {
            Some((k, t)) if *k == key => *t,
            _ => Instant::now(),
        };
        self.wanted = Some((key.clone(), since));
        let settled = self.inline || since.elapsed() >= SETTLE;
        if self.running.is_none() && settled {
            let job = start();
            if self.inline {
                self.shown = Some((key, job()));
                self.generation += 1;
                self.wanted = None;
            } else {
                let (tx, rx) = channel();
                std::thread::spawn(move || {
                    let _ = tx.send(job());
                });
                self.running = Some((key, rx));
            }
        }
    }

    /// Take in the finished job, if there is one.
    pub fn poll(&mut self) {
        let Some((key, rx)) = &self.running else { return };
        match rx.try_recv() {
            Ok(v) => {
                let key = key.clone();
                self.shown = Some((key, v));
                self.generation += 1;
                self.running = None;
            }
            Err(TryRecvError::Disconnected) => self.running = None, // the job panicked
            Err(TryRecvError::Empty) => {}
        }
    }

    /// The last finished answer, whatever key it was for.
    pub fn current(&self) -> Option<&V> {
        self.shown.as_ref().map(|(_, v)| v)
    }

    /// The key of [`current`](Self::current).
    pub fn current_key(&self) -> Option<&K> {
        self.shown.as_ref().map(|(k, _)| k)
    }

    /// Whether [`current`](Self::current) is the answer for `key` (not out of date).
    pub fn is_fresh(&self, key: &K) -> bool {
        self.shown.as_ref().is_some_and(|(k, _)| k == key)
    }

    /// A job is running or waiting to start: ask for a repaint soon.
    pub fn busy(&self) -> bool {
        self.running.is_some() || self.wanted.is_some()
    }

    /// Changes every time a new answer is taken in.
    pub fn generation(&self) -> u64 {
        self.generation
    }

    /// Forget everything (the document changed under the key).
    pub fn clear(&mut self) {
        self.shown = None;
        self.running = None;
        self.wanted = None;
    }

    /// Work on threads even under test (the test that checks the background path).
    #[cfg(test)]
    pub fn threaded(mut self) -> Self {
        self.inline = false;
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn job(n: u32, ms: u64) -> Job<u32> {
        Box::new(move || {
            std::thread::sleep(Duration::from_millis(ms));
            n
        })
    }

    #[test]
    fn inline_mode_answers_at_once() {
        let mut l: Latest<u32, u32> = Latest::default();
        l.update(1, || job(10, 0));
        assert_eq!(l.current(), Some(&10));
        assert!(l.is_fresh(&1) && !l.busy());
        // The same key is not worked out again.
        l.update(1, || panic!("already known"));
        l.update(2, || job(20, 0));
        assert_eq!((l.current(), l.current_key()), (Some(&20), Some(&2)));
        assert_eq!(l.generation(), 2);
    }

    #[test]
    fn a_burst_of_keys_gives_one_job_for_the_last_and_the_old_answer_stays_meanwhile() {
        let mut l: Latest<u32, u32> = Latest::default().threaded();
        let started = std::sync::atomic::AtomicUsize::new(0);
        // Everything asked for within the settle time is only waiting.
        for k in 1..=5 {
            l.update(k, || {
                started.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                job(k, 0)
            });
        }
        assert_eq!(started.load(std::sync::atomic::Ordering::SeqCst), 0);
        assert!(l.busy() && l.current().is_none());
        // Once the key has held still, one job starts, for the newest key.
        std::thread::sleep(SETTLE + Duration::from_millis(30));
        l.update(5, || {
            started.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
            job(50, 20)
        });
        assert_eq!(started.load(std::sync::atomic::Ordering::SeqCst), 1);
        assert!(l.busy() && !l.is_fresh(&5));
        let t0 = Instant::now();
        while !l.is_fresh(&5) && t0.elapsed() < Duration::from_secs(5) {
            l.update(5, || panic!("already running"));
            std::thread::sleep(Duration::from_millis(5));
        }
        assert_eq!(l.current(), Some(&50));
        assert!(!l.busy());

        // The old answer stays while a new one is worked out.
        std::thread::sleep(SETTLE + Duration::from_millis(30));
        l.update(6, || job(60, 60));
        l.update(6, || panic!("already waiting or running"));
        assert_eq!(l.current(), Some(&50), "the last answer is still shown");
        assert!(!l.is_fresh(&6));
    }
}
