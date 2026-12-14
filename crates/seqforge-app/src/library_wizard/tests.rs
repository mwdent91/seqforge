use super::*;

fn env() -> LibraryEnv {
    let seq = b"ATGGCTAGCACCGGCAAACTGGTGCAGGAAGAATTCGCT".to_vec();
    LibraryEnv {
        records: vec![RecordSource { name: "tpl".into(), protein: false, text: seq, cds: Vec::new() }],
        active: Some(0),
        tables: seqforge_bio::builtin_codon_tables(),
        save_dir: std::env::temp_dir(),
    }
}

/// Run `n` frames and return the wizard window's rect.
fn frames(ctx: &egui::Context, w: &mut LibraryWizard, env: &LibraryEnv, n: usize) -> egui::Rect {
    let mut rect = egui::Rect::NOTHING;
    for _ in 0..n {
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, egui::vec2(1700.0, 1000.0))),
            ..Default::default()
        };
        let _ = ctx.run(raw, |ctx| {
            let _ = w.show(ctx, env);
        });
        rect = ctx.memory(|m| m.area_rect(egui::Id::new(TITLE))).unwrap_or(egui::Rect::NOTHING);
    }
    rect
}

/// The regression the fixed-size contract exists for: the window is the same rectangle on every
/// step and on both branches.
#[test]
fn the_window_rect_is_identical_at_every_step() {
    let env = env();
    for library_type in [LibraryType::Saturation, LibraryType::Point] {
        for output in [OutputMode::Degenerate, OutputMode::Full] {
            let ctx = egui::Context::default();
            let mut w = LibraryWizard::new();
            w.library_type = library_type;
            let first = frames(&ctx, &mut w, &env, 6);
            assert!(first.width() > 100.0, "the window was not drawn");
            // The outer rect is the fixed content size plus the window frame and title bar.
            assert!(first.width() >= WIZARD_SIZE.x && first.width() < WIZARD_SIZE.x + 60.0, "{:?}", first.size());
            assert!(first.height() >= WIZARD_SIZE.y && first.height() < WIZARD_SIZE.y + 80.0, "{:?}", first.size());
            // Add two positions through the same path the UI uses.
            w.add_site(match library_type {
                LibraryType::Saturation => seqforge_library::sites::Site::saturation(2, b'S', None),
                LibraryType::Point => seqforge_library::sites::Site::point(2, b'S', b"AVT", false),
            });
            w.add_site(match library_type {
                LibraryType::Saturation => seqforge_library::sites::Site::saturation(4, b'G', None),
                LibraryType::Point => seqforge_library::sites::Site::point(4, b'G', b"ASD", true),
            });
            w.output = output;
            for step in Step::FLOW {
                if step == Step::Progress {
                    w.step = Step::Review;
                    w.default_out_path();
                    w.out_path = Some(std::env::temp_dir().join(format!("sflib_ui_{}_{:?}.sfdna", std::process::id(), output)));
                    w.build();
                    // Let a full-library build finish.
                    for _ in 0..200 {
                        frames(&ctx, &mut w, &env, 1);
                        if w.job.is_none() {
                            break;
                        }
                        std::thread::sleep(std::time::Duration::from_millis(10));
                    }
                } else {
                    w.step = step;
                }
                let r = frames(&ctx, &mut w, &env, 4);
                assert_eq!(r.size(), first.size(), "{library_type:?}/{output:?} step {step:?} resized");
                assert_eq!(r.min, first.min, "{library_type:?}/{output:?} step {step:?} moved");
            }
        }
    }
}

#[test]
fn changing_the_frame_with_positions_asks_first() {
    let env = env();
    let ctx = egui::Context::default();
    let mut w = LibraryWizard::new();
    frames(&ctx, &mut w, &env, 4);
    w.add_site(seqforge_library::sites::Site::saturation(1, b'A', None));
    assert_eq!(w.sites.len(), 1);
    // The radio asks instead of moving.
    w.pending = Some(Pending::Frame(FrameUi::Plus(2)));
    frames(&ctx, &mut w, &env, 3);
    assert_eq!(w.frame, FrameUi::Plus(1));
    assert_eq!(w.sites.len(), 1, "the table was cleared without confirmation");
}

#[test]
fn an_empty_table_changes_frame_silently_and_a_protein_has_no_frame() {
    let env = env();
    let ctx = egui::Context::default();
    let mut w = LibraryWizard::new();
    frames(&ctx, &mut w, &env, 3);
    w.frame = FrameUi::Plus(2);
    frames(&ctx, &mut w, &env, 3);
    assert_eq!(w.template_ok().unwrap().region_start, 1);
    w.alphabet = Some(Alphabet::Protein);
    frames(&ctx, &mut w, &env, 3);
    assert!(w.protein_template());
}

/// A real antibody heavy chain: the numbering tracks and CDR band appear, and the position
/// step draws and takes a numbered position (`Kabat 52`) from the text box.
#[test]
fn antibody_numbering_tracks_are_found_and_addressable() {
    let vh = b"QVQLVQSGAEVKKPGASVKVSCKASGYTFTSYYMHWVRQAPGQGLEWMGIINPSGGSTSYAQKFQGRVTMTRDTSTSTVYMELSSLRSEDTAVYYCARDYGDYFDYWGQGTLVTVSS".to_vec();
    let env = LibraryEnv {
        records: vec![RecordSource { name: "VH".into(), protein: true, text: vh.clone(), cds: Vec::new() }],
        active: Some(0),
        tables: seqforge_bio::builtin_codon_tables(),
        save_dir: std::env::temp_dir(),
    };
    let ctx = egui::Context::default();
    let mut w = LibraryWizard::new();
    frames(&ctx, &mut w, &env, 4);
    assert!(w.protein_template());
    assert!(!w.tracks.is_empty(), "no antibody numbering was found on a VH");
    assert!(w.cdr_band.iter().any(|c| c.is_some()), "no CDR band");
    let kabat = w.tracks.iter().find(|t| t.scheme == "Kabat").expect("a Kabat track");
    let idx = kabat.index_of("52").expect("residue 52");
    w.step = Step::Sites;
    w.positions_text = "Kabat 52".into();
    let parsed = seqforge_library::sites::parse_positions(&w.positions_text, vh.len(), &w.tracks).unwrap();
    assert_eq!(parsed, vec![idx]);
    w.add_site(seqforge_library::sites::Site::saturation(idx, vh[idx], None));
    assert_eq!(w.sites[0].numbering.iter().find(|(s, _)| s == "Kabat").map(|x| x.1.as_str()), Some("52"));
    let r1 = frames(&ctx, &mut w, &env, 3);
    w.step = Step::Template;
    let r2 = frames(&ctx, &mut w, &env, 3);
    assert_eq!(r1.size(), r2.size());
}
