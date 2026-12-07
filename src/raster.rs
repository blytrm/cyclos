//! SVG to PNG rasterisation with `resvg`.

use anyhow::{anyhow, Context, Result};
use resvg::{tiny_skia, usvg};
use std::sync::{Arc, OnceLock};

/// SVG user-agent pixels per inch.
const SVG_DPI: f32 = 96.0;

/// System fonts, loaded once per process.
fn fonts() -> Arc<usvg::fontdb::Database> {
    static FONTS: OnceLock<Arc<usvg::fontdb::Database>> = OnceLock::new();
    FONTS
        .get_or_init(|| {
            let mut db = usvg::fontdb::Database::new();
            db.load_system_fonts();
            let has_times = db
                .faces()
                .any(|f| f.families.iter().any(|(name, _)| name == "Times New Roman"));
            if has_times {
                db.set_serif_family("Times New Roman");
            }
            Arc::new(db)
        })
        .clone()
}

/// Render an SVG document to PNG bytes at the given resolution.
pub fn svg_to_png(svg: &str, dpi: f32) -> Result<Vec<u8>> {
    let options = usvg::Options {
        fontdb: fonts(),
        ..usvg::Options::default()
    };
    let tree = usvg::Tree::from_str(svg, &options).context("cannot parse generated SVG")?;
    let scale = dpi / SVG_DPI;
    let size = tree.size();
    let width = (size.width() * scale).ceil() as u32;
    let height = (size.height() * scale).ceil() as u32;
    let mut pixmap = tiny_skia::Pixmap::new(width, height)
        .ok_or_else(|| anyhow!("invalid image size {width}x{height}"))?;
    resvg::render(
        &tree,
        tiny_skia::Transform::from_scale(scale, scale),
        &mut pixmap.as_mut(),
    );
    pixmap.encode_png().context("cannot encode PNG")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn renders_a_png_of_the_expected_size() {
        let svg = r#"<svg xmlns="http://www.w3.org/2000/svg" width="72pt" height="36pt" viewBox="0 0 72 36"><rect width="72" height="36" fill="red"/></svg>"#;
        let png = svg_to_png(svg, 300.0).unwrap();
        assert_eq!(&png[1..4], b"PNG");
        // IHDR width and height are big-endian u32s at bytes 16..24
        let w = u32::from_be_bytes([png[16], png[17], png[18], png[19]]);
        let h = u32::from_be_bytes([png[20], png[21], png[22], png[23]]);
        assert_eq!((w, h), (300, 150));
    }

    #[test]
    fn invalid_svg_is_an_error() {
        assert!(svg_to_png("not svg", 300.0).is_err());
    }
}
