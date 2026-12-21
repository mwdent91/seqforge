mod align_dialog;
mod alignment_view;
mod app;
mod assembly;
mod browser;
mod cache;
mod cli_install;
mod background;
mod clipboard;
mod color_input;
mod combo_filter;
mod command;
mod common_features_dialog;
mod common_primers_dialog;
mod config;
mod enzyme_dialogs;
mod event;
mod fc_mutations_dialog;
mod fonts;
mod feature_color_ui;
mod feature_kinds_dialog;
mod file_filters;
mod focus;
mod fragments;
mod inspector;
mod keymap;
mod liability_dialog;
mod motif_dialog;
mod region_dialog;
mod menus;
mod minimap;
mod modal;
mod accession_dialog;
mod benchling_dialog;
mod record_search_ui;
mod blast_dialog;
mod blast_tab;
mod new_doc_dialog;
mod peptide_library_dialog;
mod file_look;
mod peptide_snapshot;
mod peptide_tab;
mod peptide_unpack;
mod reformat_dialog;
mod orf_dialog;
mod overlay;
mod persistence;
mod protein_dialogs;
mod quick_bar;
mod settings_dialog;
mod settings_preview;
mod assembly_wizard;
mod graft_wizard;
mod library_wizard;
mod primer_design_dialog;
mod site_clean_dialog;
mod socket;
mod tab_select;
mod tabs;
mod terminal;
mod ui_icon;
mod update_check;
mod viewer;

use clap::Parser;

#[derive(Parser)]
#[command(name = "SeqForge", about = "SeqForge sequence viewer")]
struct Args {
    /// Install the bundled `seqforge` CLI to PATH and exit.
    /// On Unix, symlinks into /usr/local/bin or ~/.local/bin.
    /// On Windows, copies to %LOCALAPPDATA%\\SeqForge\\bin and updates the user PATH.
    #[arg(long)]
    install_cli: bool,

    /// Sequence files to open on start (also what `seqforge gui FILE...` passes).
    files: Vec<std::path::PathBuf>,
}

/// Make a panic leave a trace: the message, where it happened and a backtrace are appended to
/// `crash.log` in the config folder (the console of a double-clicked app is invisible), then
/// the usual report goes to stderr as before.
fn install_crash_log() {
    let default_hook = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let path = config::paths::config_dir().join("crash.log");
        let entry = format!("{info}\n{}\n\n", std::backtrace::Backtrace::force_capture());
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(&path) {
            use std::io::Write;
            let _ = f.write_all(entry.as_bytes());
        }
        default_hook(info);
    }));
}

fn main() -> eframe::Result {
    let args = Args::parse();

    // Leave a note of where this executable is so `seqforge gui` (the CLI, which
    // may live in a different folder) can launch it. Best effort.
    if let Ok(exe) = std::env::current_exe() {
        let _ = seqforge_session::config::record_app_path(&exe);
    }

    if args.install_cli {
        match cli_install::install_cli_to_path() {
            Ok(r) => {
                println!(
                    "seqforge installed to {}{}",
                    r.target.display(),
                    if r.was_updated { " (updated)" } else { "" }
                );
                println!(
                    "Make sure {} is on your PATH.",
                    r.target.parent().unwrap().display()
                );
            }
            Err(e) => {
                eprintln!("Install failed: {e}");
                std::process::exit(1);
            }
        }
        return Ok(());
    }

    install_crash_log();

    let files = args.files;
    // The window, taskbar and Alt-Tab icon.
    let mut viewport = egui::ViewportBuilder::default()
        .with_title("SeqForge")
        .with_app_id("SeqForge");
    if let Ok(icon) = eframe::icon_data::from_png_bytes(include_bytes!("../assets/icon-256.png")) {
        viewport = viewport.with_icon(std::sync::Arc::new(icon));
    }
    let options = eframe::NativeOptions {
        viewport,
        persist_window: true,
        ..Default::default()
    };
    eframe::run_native(
        "SeqForge",
        options,
        Box::new(move |cc| Ok(Box::new(app::SeqForgeApp::new(cc, files)))),
    )
}
