//! OS-authoritative clipboard with a rich in-process cache.
//!
//! ## Model
//!
//! - **Copy/cut** write a [`SeqSlice`] into [`ClipboardState`] and mirror the
//!   bases as plain text onto the system clipboard (`arboard`).
//! - **Paste / enablement / preview** call [`sync_from_os`] (or
//!   [`sync_with_plain_hint`]) so the cache reflects the *current* OS clipboard.
//! - The rich annotated slice is kept only while pasteboard **generation**
//!   still matches the value recorded after our last write. An external copy
//!   bumps generation → cache becomes bytes-only from the new OS text.
//!
//! Headless unit tests use `memory_only` (default under `cfg(test)`): no OS I/O,
//! so existing tests that fill the cache directly keep working.

use seqforge_core::SeqSlice;

use crate::app::AppState;

#[cfg(test)]
pub use seqforge_session::bases::filter_bases;

/// Session clipboard: rich cache + ownership metadata for OS sync.
#[derive(Debug, Clone)]
pub struct ClipboardState {
    /// What paste will insert (annotated when we still own the OS clipboard).
    pub slice: Option<SeqSlice>,
    /// Pasteboard generation recorded after our last successful OS write.
    owned_gen: Option<u64>,
    /// Plain text we last wrote (Linux ownership fallback; debugging).
    last_text: Option<String>,
    /// Last OS generation we reconciled against (skips redundant reads).
    last_seen_gen: Option<u64>,
    /// When true, never touch the OS clipboard (tests / degraded headless).
    memory_only: bool,
    /// `slice` was made from our own plain-text (amino-acid) export so a protein document can
    /// paste it; it is dropped again when the document pasted into is not a protein.
    plain_adopted: bool,
    /// What the document being pasted into holds: foreign text is filtered to its
    /// alphabet (nucleotide codes, or amino acids). Set by the pane that pastes.
    pub target: seqforge_core::Molecule,
}

#[allow(clippy::derivable_impls)] // `memory_only: cfg!(test)` is not derivable
impl Default for ClipboardState {
    fn default() -> Self {
        Self {
            slice: None,
            owned_gen: None,
            last_text: None,
            last_seen_gen: None,
            // Unit tests construct `AppState::default()` without a display;
            // keep them memory-only. The GUI opts into OS I/O via [`for_gui`].
            memory_only: cfg!(test),
            plain_adopted: false,
            target: seqforge_core::Molecule::Dna,
        }
    }
}

impl ClipboardState {
    /// GUI session: mirror to / sync from the system clipboard.
    pub fn for_gui() -> Self {
        Self {
            slice: None,
            owned_gen: None,
            last_text: None,
            last_seen_gen: None,
            memory_only: false,
            plain_adopted: false,
            target: seqforge_core::Molecule::Dna,
        }
    }

    pub fn bytes(&self) -> Option<&[u8]> {
        self.slice.as_ref().map(|s| s.bytes())
    }

    pub fn is_empty(&self) -> bool {
        self.slice.as_ref().is_none_or(|c| c.is_empty())
    }

    /// The last text put on the clipboard (tests).
    #[cfg(test)]
    pub fn plain_text(&self) -> Option<&str> {
        self.last_text.as_deref()
    }

    /// Test / headless: force memory-only (or re-enable OS for ownership tests).
    #[cfg(test)]
    pub fn set_memory_only(&mut self, memory_only: bool) {
        self.memory_only = memory_only;
    }

    #[cfg(test)]
    pub fn memory_only(&self) -> bool {
        self.memory_only
    }
}

/// Write into a [`ClipboardState`] directly (same as [`set_slice`]).
pub fn set_slice_cache(clip: &mut ClipboardState, slice: SeqSlice) {
    let text = String::from_utf8_lossy(&slice.bytes).into_owned();
    clip.slice = Some(slice);
    clip.plain_adopted = false;
    clip.last_text = Some(text.clone());

    if clip.memory_only {
        clip.owned_gen = Some(0);
        clip.last_seen_gen = Some(0);
        return;
    }

    match os_set_text(&text) {
        Ok(()) => {
            let pb_gen = os_generation();
            clip.owned_gen = pb_gen;
            clip.last_seen_gen = pb_gen;
            #[cfg(test)]
            test_os::note_write(&text, pb_gen);
        }
        Err(_) => {
            // Degrade: keep the rich cache, stop talking to the OS.
            clip.memory_only = true;
            clip.owned_gen = Some(0);
            clip.last_seen_gen = Some(0);
        }
    }
}

/// Write plain text to the OS clipboard **without** adopting it as a pasteable
/// sequence. Clears the session [`SeqSlice`] so Paste stays empty / gray.
///
/// Used for amino-acid export: protein letters overlap the IUPAC alphabet, so
/// putting them through [`set_slice_cache`] / [`sync_with_plain_hint`] would
/// leave a bogus DNA paste payload.
pub fn set_plain_export(clip: &mut ClipboardState, text: &str) {
    clip.slice = None;
    clip.plain_adopted = false;
    clip.last_text = Some(text.to_owned());

    if clip.memory_only {
        clip.owned_gen = Some(0);
        clip.last_seen_gen = Some(0);
        return;
    }

    match os_set_text(text) {
        Ok(()) => {
            let pb_gen = os_generation();
            clip.owned_gen = pb_gen;
            clip.last_seen_gen = pb_gen;
            #[cfg(test)]
            test_os::note_write(text, pb_gen);
        }
        Err(_) => {
            clip.memory_only = true;
            clip.owned_gen = Some(0);
            clip.last_seen_gen = Some(0);
        }
    }
}

/// The text on the clipboard right now, whoever put it there (the last text this session wrote when
/// the system clipboard is out of reach). Used where plain text is wanted, such as pasting peptide
/// notation.
pub fn read_plain_text(clip: &ClipboardState) -> Option<String> {
    if clip.memory_only {
        return clip.last_text.clone();
    }
    os_get_text().ok().or_else(|| clip.last_text.clone())
}

/// Reconcile the cache with the system clipboard (no paste-event hint).
pub fn sync_from_os(state: &mut AppState) {
    sync_with_plain_hint(&mut state.clipboard, None);
}

/// Reconcile using optional plain text from `egui::Event::Paste` (avoids an
/// extra OS read on the paste keystroke). Generation still decides rich vs
/// bytes-only.
pub fn sync_with_plain_hint(clip: &mut ClipboardState, plain_hint: Option<&str>) {
    sync_from_system(clip, plain_hint);
    adopt_plain_export(clip);
}

/// Amino acids copied from a DNA document (Ctrl+Shift+C) are plain text, not a [`SeqSlice`]:
/// their letters overlap the nucleotide codes, so a DNA document must not paste them as
/// bases. A **protein** document is what they are for, so while one is the paste target the
/// text we still own is offered to it as residues (the same filter foreign text gets); for
/// any other target it is withdrawn again.
fn adopt_plain_export(clip: &mut ClipboardState) {
    if clip.plain_adopted && !clip.target.is_protein() {
        clip.slice = None;
        clip.plain_adopted = false;
    }
    if clip.slice.is_some() || !clip.target.is_protein() || clip.owned_gen.is_none() {
        return;
    }
    let Some(text) = clip.last_text.as_deref() else { return };
    let residues = seqforge_session::bases::filter_residues(text);
    if residues.is_empty() {
        return;
    }
    clip.slice = Some(SeqSlice {
        molecule: clip.target,
        bytes: residues.into_bytes(),
        features: Vec::new(),
        primers: Vec::new(),
    });
    clip.plain_adopted = true;
}

fn sync_from_system(clip: &mut ClipboardState, plain_hint: Option<&str>) {
    if clip.memory_only {
        return;
    }

    let pb_gen = os_generation();

    if we_still_own(clip, pb_gen, plain_hint) {
        clip.last_seen_gen = pb_gen.or(clip.last_seen_gen);
        return;
    }

    // Already reconciled this foreign generation and have a cache entry — for the kind of
    // document now being pasted into (the text was filtered to the alphabet of whichever one
    // was current when it was read, so after switching documents it is read again).
    if pb_gen.is_some()
        && clip.last_seen_gen == pb_gen
        && clip.slice.as_ref().is_some_and(|s| s.molecule == clip.target)
    {
        return;
    }

    let text = plain_hint
        .map(str::to_owned)
        .or_else(|| os_get_text().ok())
        .unwrap_or_default();

    let filtered = seqforge_session::bases::filter_sequence(clip.target, &text);
    clip.slice = if filtered.is_empty() {
        None
    } else {
        Some(SeqSlice {
            molecule: clip.target,
            bytes: filtered.into_bytes(),
            features: Vec::new(),
            primers: Vec::new(),
        })
    };
    clip.owned_gen = None;
    clip.last_text = None;
    clip.last_seen_gen = pb_gen;
}

fn we_still_own(clip: &ClipboardState, os_gen: Option<u64>, plain_hint: Option<&str>) -> bool {
    let Some(owned) = clip.owned_gen else {
        return false;
    };
    match os_gen {
        Some(cur) => cur == owned,
        None => {
            // No platform generation (e.g. Linux): text-equality fallback.
            let os_text = plain_hint
                .map(str::to_owned)
                .or_else(|| os_get_text().ok())
                .unwrap_or_default();
            clip.last_text.as_deref() == Some(os_text.as_str())
        }
    }
}

// ── OS I/O ────────────────────────────────────────────────────────────────────

fn os_set_text(text: &str) -> Result<(), ()> {
    #[cfg(test)]
    if let Some(r) = test_os::try_set_text(text) {
        return r;
    }
    arboard::Clipboard::new()
        .and_then(|mut c| c.set_text(text.to_owned()))
        .map_err(|_| ())
}

/// Pasted text made fit for a text box. Excel (and web tables) put a carriage return and line
/// feed after a copied cell and tabs between cells; no font has a glyph for those, so they showed
/// as a square. Line ends become a plain newline, the newlines at the end go, a tab becomes a
/// space, and any other control character is dropped.
pub fn clean_paste(text: &str) -> String {
    let unified = text.replace("\r\n", "\n").replace('\r', "\n");
    unified
        .trim_end_matches('\n')
        .chars()
        .filter_map(|c| match c {
            '\n' => Some('\n'),
            '\t' => Some(' '),
            c if c.is_control() => None,
            c => Some(c),
        })
        .collect()
}

fn os_get_text() -> Result<String, ()> {
    #[cfg(test)]
    if let Some(r) = test_os::try_get_text() {
        return r;
    }
    arboard::Clipboard::new()
        .and_then(|mut c| c.get_text())
        .map(|t| clean_paste(&t))
        .map_err(|_| ())
}

fn os_generation() -> Option<u64> {
    #[cfg(test)]
    if let Some(g) = test_os::try_generation() {
        return g;
    }
    platform_generation()
}

#[cfg(target_os = "macos")]
fn platform_generation() -> Option<u64> {
    use objc2_app_kit::NSPasteboard;
    // `changeCount` bumps on every write to the general pasteboard.
    Some(NSPasteboard::generalPasteboard().changeCount() as u64)
}

#[cfg(windows)]
fn platform_generation() -> Option<u64> {
    // SAFETY: Win32 clipboard sequence number is a process-wide counter.
    Some(unsafe { windows_sys::Win32::System::DataExchange::GetClipboardSequenceNumber() } as u64)
}

#[cfg(not(any(target_os = "macos", windows)))]
fn platform_generation() -> Option<u64> {
    None
}

// ── Test double (ownership / foreign-copy unit tests) ─────────────────────────

#[cfg(test)]
mod test_os {
    use std::cell::RefCell;

    #[derive(Clone, Default)]
    struct FakeOs {
        text: Option<String>,
        generation: u64,
        /// When false, fall through to real arboard (unused in unit tests).
        active: bool,
    }

    thread_local! {
        static FAKE: RefCell<FakeOs> = const { RefCell::new(FakeOs {
            text: None,
            generation: 0,
            active: false,
        }) };
    }

    pub fn install() {
        FAKE.with(|f| {
            *f.borrow_mut() = FakeOs {
                text: None,
                generation: 1,
                active: true,
            };
        });
    }

    pub fn clear() {
        FAKE.with(|f| {
            *f.borrow_mut() = FakeOs {
                text: None,
                generation: 0,
                active: false,
            };
        });
    }

    /// Simulate an external app writing `text` (bumps generation).
    pub fn foreign_write(text: &str) {
        FAKE.with(|f| {
            let mut g = f.borrow_mut();
            assert!(g.active, "test OS not installed");
            g.generation = g.generation.wrapping_add(1);
            g.text = Some(text.to_owned());
        });
    }

    pub fn note_write(text: &str, pb_gen: Option<u64>) {
        FAKE.with(|f| {
            let mut g = f.borrow_mut();
            if !g.active {
                return;
            }
            g.text = Some(text.to_owned());
            if let Some(pb_gen) = pb_gen {
                g.generation = pb_gen;
            }
        });
    }

    pub fn try_set_text(text: &str) -> Option<Result<(), ()>> {
        FAKE.with(|f| {
            let mut g = f.borrow_mut();
            if !g.active {
                return None;
            }
            g.generation = g.generation.wrapping_add(1);
            g.text = Some(text.to_owned());
            Some(Ok(()))
        })
    }

    pub fn try_get_text() -> Option<Result<String, ()>> {
        FAKE.with(|f| {
            let g = f.borrow();
            if !g.active {
                return None;
            }
            Some(g.text.clone().ok_or(()))
        })
    }

    pub fn try_generation() -> Option<Option<u64>> {
        FAKE.with(|f| {
            let g = f.borrow();
            if !g.active {
                return None;
            }
            Some(Some(g.generation))
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use seqforge_core::{Feature, Location, Strand};

    /// A cell copied from Excel ends in CR LF and a row has tabs between its cells: none of it
    /// reaches a text box as an unprintable square.
    #[test]
    fn pasted_spreadsheet_text_loses_its_line_ends_and_tabs() {
        assert_eq!(clean_paste("ACDEF\r\n"), "ACDEF");
        assert_eq!(clean_paste("ACDEF\r"), "ACDEF");
        assert_eq!(clean_paste("a\tb\tc\r\n"), "a b c");
        assert_eq!(clean_paste("one\r\ntwo\r\n"), "one\ntwo");
        assert_eq!(clean_paste(&format!("x{}y{}z", char::from(0u8), char::from(7u8))), "xyz");
        assert_eq!(clean_paste("NH2-A(Aib)K-COOH"), "NH2-A(Aib)K-COOH");
    }

    fn rich_slice() -> SeqSlice {
        SeqSlice {
            molecule: Default::default(),
            bytes: b"ATGC".to_vec(),
            features: vec![Feature {
                id: Default::default(),
                location: Location::simple(0..4),
                raw_kind: "misc_feature".into(),
                label: "x".into(),
                strand: Strand::Forward,
                qualifiers: Default::default(),
                lineage: None,
            }],
            primers: Vec::new(),
        }
    }

    fn state_gui() -> AppState {
        let mut s = AppState::default();
        s.clipboard.set_memory_only(false);
        test_os::install();
        s
    }

    #[test]
    fn set_slice_keeps_rich_while_generation_ours() {
        let mut s = state_gui();
        set_slice_cache(&mut s.clipboard, rich_slice());
        assert_eq!(s.clipboard.slice.as_ref().unwrap().features.len(), 1);

        sync_from_os(&mut s);
        assert_eq!(
            s.clipboard.slice.as_ref().unwrap().features.len(),
            1,
            "unchanged generation keeps annotations"
        );
        test_os::clear();
    }

    #[test]
    fn foreign_copy_replaces_with_bytes_only() {
        let mut s = state_gui();
        set_slice_cache(&mut s.clipboard, rich_slice());
        test_os::foreign_write("GGCC");

        sync_from_os(&mut s);
        let slice = s.clipboard.slice.as_ref().expect("foreign bases");
        assert_eq!(slice.bytes(), b"GGCC");
        assert!(slice.features.is_empty(), "external paste is bytes-only");
        assert!(slice.primers.is_empty());
        test_os::clear();
    }

    #[test]
    fn identical_text_foreign_copy_still_drops_rich() {
        // Generation bumps even when the sequence text matches — no collision.
        let mut s = state_gui();
        set_slice_cache(&mut s.clipboard, rich_slice());
        test_os::foreign_write("ATGC");

        sync_from_os(&mut s);
        let slice = s.clipboard.slice.as_ref().unwrap();
        assert_eq!(slice.bytes(), b"ATGC");
        assert!(
            slice.features.is_empty(),
            "same bases from outside must not revive features"
        );
        test_os::clear();
    }

    #[test]
    fn paste_hint_filters_non_iupac() {
        let mut s = state_gui();
        // No prior ownership — hint alone populates the cache.
        sync_with_plain_hint(&mut s.clipboard, Some("at gc\nZZ"));
        assert_eq!(s.clipboard.bytes(), Some(b"ATGC".as_slice()));
        test_os::clear();
    }

    #[test]
    fn plain_export_clears_slice_and_survives_sync() {
        // Amino-acid export must not leave a pasteable SeqSlice (protein letters
        // overlap IUPAC). Ownership keeps sync from re-adopting the OS text.
        let mut s = state_gui();
        set_slice_cache(&mut s.clipboard, rich_slice());
        set_plain_export(&mut s.clipboard, "MKT*");
        assert!(s.clipboard.is_empty(), "session slice cleared");
        sync_from_os(&mut s);
        assert!(
            s.clipboard.is_empty(),
            "owned plain export must not become a DNA paste"
        );
        test_os::clear();
    }

    #[test]
    fn amino_acids_copied_from_dna_paste_into_a_protein_document_and_only_there() {
        use seqforge_core::Molecule;
        // On the system clipboard, as the GUI has it.
        let mut s = state_gui();
        set_plain_export(&mut s.clipboard, "MKT*");
        s.clipboard.target = Molecule::Protein;
        sync_with_plain_hint(&mut s.clipboard, Some("MKT*"));
        assert_eq!(s.clipboard.bytes(), Some(b"MKT*".as_slice()), "a protein document can paste it");
        // The same clipboard, now over a DNA document: not a nucleotide paste.
        s.clipboard.target = Molecule::Dna;
        sync_from_os(&mut s);
        assert!(s.clipboard.is_empty(), "a DNA document must not adopt amino acids as bases");
        // And back again.
        s.clipboard.target = Molecule::Protein;
        sync_from_os(&mut s);
        assert_eq!(s.clipboard.bytes(), Some(b"MKT*".as_slice()));
        // Copying bases afterwards replaces it, for any document.
        set_slice_cache(&mut s.clipboard, rich_slice());
        s.clipboard.target = Molecule::Dna;
        sync_from_os(&mut s);
        assert!(!s.clipboard.is_empty());
        test_os::clear();

        // Without a system clipboard (memory only) it works the same.
        let mut m = AppState::default();
        assert!(m.clipboard.memory_only());
        set_plain_export(&mut m.clipboard, "MKT*");
        m.clipboard.target = Molecule::Protein;
        sync_from_os(&mut m);
        assert_eq!(m.clipboard.bytes(), Some(b"MKT*".as_slice()));
        m.clipboard.target = Molecule::Dna;
        sync_from_os(&mut m);
        assert!(m.clipboard.is_empty());
    }

    /// Text copied from another program is read as the alphabet of the document that was
    /// current when it was first seen; switching to a document of the other kind must read it
    /// again (a plasmid pasted from Benchling after a protein document was refused as protein).
    #[test]
    fn foreign_text_is_read_again_for_the_document_pasted_into() {
        use seqforge_core::Molecule;
        let mut s = state_gui();
        s.clipboard.target = Molecule::Protein;
        test_os::foreign_write("GATTACAGATTACA");
        sync_from_os(&mut s);
        assert_eq!(s.clipboard.slice.as_ref().unwrap().molecule, Molecule::Protein);
        s.clipboard.target = Molecule::Dna;
        sync_from_os(&mut s);
        let slice = s.clipboard.slice.as_ref().expect("bases");
        assert_eq!(slice.molecule, Molecule::Dna, "the plasmid gets DNA, not residues");
        assert_eq!(slice.bytes(), b"GATTACAGATTACA");
        test_os::clear();
    }

    #[test]
    fn memory_only_ignores_os() {
        let mut s = AppState::default();
        assert!(s.clipboard.memory_only());
        s.clipboard.slice = Some(rich_slice());
        test_os::install();
        test_os::foreign_write("AAAA");
        sync_from_os(&mut s);
        assert_eq!(
            s.clipboard.slice.as_ref().unwrap().features.len(),
            1,
            "memory_only must not clobber the cache"
        );
        test_os::clear();
    }

    #[test]
    fn filter_bases_uppercases_and_drops_junk() {
        assert_eq!(filter_bases("atgc"), "ATGC");
        assert_eq!(filter_bases("A1T-G zJ C"), "ATGC");
        assert_eq!(filter_bases("123"), "");
    }
}

// ── Host bridge ───────────────────────────────────────────────────────────────

/// The GUI's [`Host`](seqforge_session::Host): toasts for notification, the OS
/// pasteboard for the clipboard.
///
/// It borrows `AppState`'s fields individually rather than holding the whole
/// struct, so a handler can take `&mut Workspace` and `&mut dyn Host` at the
/// same time — the same disjoint-borrow shape `TabViewer` already uses.
pub struct AppHost<'a> {
    pub toasts: &'a mut egui_notify::Toasts,
    pub clipboard: &'a mut ClipboardState,
}

impl seqforge_session::Host for AppHost<'_> {
    fn notify(&mut self, level: seqforge_session::Level, msg: String) {
        use seqforge_session::Level;
        match level {
            Level::Info => self.toasts.info(msg),
            Level::Success => self.toasts.success(msg),
            Level::Warning => self.toasts.warning(msg),
            Level::Error => self.toasts.error(msg),
        };
    }

    fn clipboard_set(&mut self, slice: SeqSlice) {
        set_slice_cache(self.clipboard, slice);
    }

    fn clipboard_get(&mut self) -> Option<SeqSlice> {
        // The OS pasteboard is authoritative — reconcile before trusting the
        // session cache, so a copy made in another app is pasteable here.
        sync_with_plain_hint(self.clipboard, None);
        self.clipboard.slice.clone()
    }
}
