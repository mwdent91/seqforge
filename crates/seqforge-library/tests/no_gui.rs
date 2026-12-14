//! The engine must compile without any GUI crate: check that none is among its dependencies.

#[test]
fn engine_has_no_gui_dependencies() {
    let manifest: String = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"))
        .unwrap()
        .lines()
        .filter(|l| !l.trim_start().starts_with('#'))
        .collect::<Vec<_>>()
        .join("\n");
    for gui in ["egui", "eframe", "egui_extras", "egui_dock", "egui-file-dialog", "winit"] {
        assert!(!manifest.contains(gui), "seqforge-library must not depend on {gui}");
    }
    // ... and none of its sources may mention one.
    for entry in std::fs::read_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/src")).unwrap() {
        let path = entry.unwrap().path();
        let text = std::fs::read_to_string(&path).unwrap();
        let code: String = text.lines().filter(|l| !l.trim_start().starts_with("//")).collect::<Vec<_>>().join("\n");
        assert!(!code.contains("use egui") && !code.contains("egui::"), "{} uses egui", path.display());
    }
}
