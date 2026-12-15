//! 2D DXF R12 and SVG laser-profile export from HLR projections or 2D segments (`exchange`).

use std::fmt::Write as _;

use crate::hlr::HlrDrawing;

/// Exports visible/hidden 2D HLR edges to ASCII DXF R12 (`VISIBLE` and `HIDDEN` layers).
pub fn export_hlr_to_dxf(drawing: &HlrDrawing) -> String {
    let mut out = String::from("0\nSECTION\n2\nENTITIES\n");
    for &(a, b) in &drawing.visible {
        let _ = writeln!(
            out,
            "0\nLINE\n8\nVISIBLE\n10\n{:.6}\n20\n{:.6}\n30\n0.0\n11\n{:.6}\n21\n{:.6}\n31\n0.0",
            a[0], a[1], b[0], b[1]
        );
    }
    for &(a, b) in &drawing.hidden {
        let _ = writeln!(
            out,
            "0\nLINE\n8\nHIDDEN\n10\n{:.6}\n20\n{:.6}\n30\n0.0\n11\n{:.6}\n21\n{:.6}\n31\n0.0",
            a[0], a[1], b[0], b[1]
        );
    }
    out.push_str("0\nENDSEC\n0\nEOF\n");
    out
}

/// Exports 2D segments to clean laser-cutting SVG.
pub fn export_segments_to_svg(segments: &[([f64; 2], [f64; 2])], stroke_mm: f64) -> String {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    for (a, b) in segments {
        for p in [a, b] {
            min_x = min_x.min(p[0]);
            min_y = min_y.min(p[1]);
            max_x = max_x.max(p[0]);
            max_y = max_y.max(p[1]);
        }
    }
    if !min_x.is_finite() {
        min_x = 0.0;
        min_y = 0.0;
        max_x = 100.0;
        max_y = 100.0;
    }
    let w = (max_x - min_x).max(1.0);
    let h = (max_y - min_y).max(1.0);
    let mut svg = format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"{min_x:.3} {min_y:.3} {w:.3} {h:.3}\">\n"
    );
    for (a, b) in segments {
        let _ = writeln!(
            svg,
            "  <line x1=\"{:.4}\" y1=\"{:.4}\" x2=\"{:.4}\" y2=\"{:.4}\" stroke=\"#000\" stroke-width=\"{stroke_mm:.3}\" />",
            a[0], a[1], b[0], b[1]
        );
    }
    svg.push_str("</svg>\n");
    svg
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hlr::HlrDrawing;

    #[test]
    fn exports_valid_dxf_and_svg_entities() {
        let drawing = HlrDrawing {
            visible: vec![([0.0, 0.0], [10.0, 0.0])],
            hidden: vec![([0.0, 5.0], [10.0, 5.0])],
        };
        let dxf = export_hlr_to_dxf(&drawing);
        assert!(dxf.contains("ENTITIES") && dxf.contains("VISIBLE") && dxf.contains("EOF"));
        let svg = export_segments_to_svg(&[([0.0, 0.0], [10.0, 5.0])], 0.2);
        assert!(svg.contains("<svg") && svg.contains("<line"));
    }
}
