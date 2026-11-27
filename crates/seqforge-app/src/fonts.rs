//! The fonts the app draws with.
//!
//! egui's default proportional font has no arrows, prime marks or triangles, so a label such as
//! `Oligo 5'->3'` lost its symbols. The default monospace font (Hack) has them, so it is added as a
//! fallback of the proportional family: a character the main font lacks is taken from it. What neither
//! has (check marks, crosses) is drawn with the icon font (Phosphor), which is also in the family.
//! A test reads every non-ASCII character in a string literal of the app and checks that it can be drawn.

/// The font definitions: egui's defaults, the icon font, and the symbol fallback.
pub fn definitions() -> egui::FontDefinitions {
    let mut fonts = egui::FontDefinitions::default();
    egui_phosphor::add_to_fonts(&mut fonts, egui_phosphor::Variant::Regular);
    if let Some(family) = fonts.families.get_mut(&egui::FontFamily::Proportional) {
        // After the icon font, so the icons keep their code points.
        family.push("Hack".to_string());
    }
    fonts
}

#[cfg(test)]
mod tests {
    use std::collections::BTreeMap;

    /// The characters inside the string literals of a source line (a `\u{..}` escape decoded),
    /// leaving out comments.
    fn literal_chars(line: &str) -> Vec<char> {
        if line.trim_start().starts_with("//") {
            return Vec::new();
        }
        let chars: Vec<char> = line.chars().collect();
        let (mut out, mut in_str, mut i) = (Vec::new(), false, 0);
        let backslash = '\u{5c}';
        while i < chars.len() {
            let c = chars[i];
            if c == '"' && (i == 0 || chars[i - 1] != backslash) {
                in_str = !in_str;
            } else if !in_str && c == '/' && chars.get(i + 1) == Some(&'/') {
                break;
            } else if in_str {
                if c == backslash && chars.get(i + 1) == Some(&'u') && chars.get(i + 2) == Some(&'{') {
                    if let Some(end) = chars[i..].iter().position(|&x| x == '}').map(|p| i + p) {
                        let hex: String = chars[i + 3..end].iter().collect();
                        if let Some(ch) = u32::from_str_radix(&hex, 16).ok().and_then(char::from_u32) {
                            out.push(ch);
                        }
                        i = end;
                    }
                } else if !c.is_ascii() {
                    out.push(c);
                }
            }
            i += 1;
        }
        out
    }

    /// Every symbol the app puts in a label or a button can be drawn by the fonts it loads, in the
    /// proportional and in the monospace face.
    #[test]
    fn every_symbol_in_the_interface_has_a_glyph() {
        let ctx = egui::Context::default();
        ctx.set_fonts(super::definitions());
        let _ = ctx.run(egui::RawInput::default(), |_| {});
        let mut uses: BTreeMap<char, Vec<String>> = BTreeMap::new();
        let mut stack = vec![std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("src")];
        while let Some(dir) = stack.pop() {
            for entry in std::fs::read_dir(&dir).unwrap().flatten() {
                let path = entry.path();
                if path.is_dir() {
                    stack.push(path);
                } else if path.extension().is_some_and(|x| x == "rs") {
                    let text = std::fs::read_to_string(&path).unwrap();
                    for (n, line) in text.lines().enumerate() {
                        for c in literal_chars(line) {
                            uses.entry(c).or_default().push(format!("{}:{}", path.file_name().unwrap().to_string_lossy(), n + 1));
                        }
                    }
                }
            }
        }
        let mut missing = Vec::new();
        for (c, places) in &uses {
            // Some literals are not drawn (test text, file contents); only the app's own
            // interface strings matter, and those are checked by name below.
            let drawn = ctx.fonts(|f| {
                f.has_glyph(&egui::FontId::proportional(14.0), *c) && f.has_glyph(&egui::FontId::monospace(14.0), *c)
            });
            if !drawn {
                missing.push(format!("U+{:04X} {} at {:?}", *c as u32, c, &places[..places.len().min(3)]));
            }
        }
        assert!(missing.is_empty(), "symbols no font can draw:\n{}", missing.join("\n"));
    }
}
