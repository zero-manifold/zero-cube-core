//! 2.5D CNC contour toolpath & G-Code generator (`G90 G21 G00/G01`).

use std::fmt::Write as _;

/// Generates multi-pass 2.5D CNC contour G-Code for a closed 2D polygon `loop_xy`.
pub fn generate_contour_gcode(
    loop_xy: &[[f64; 2]],
    safe_z: f64,
    total_depth: f64,
    step_down: f64,
    feed_mm_min: f64,
) -> String {
    let mut gcode = String::from("G90 G21 G17\n");
    if loop_xy.len() < 3 {
        gcode.push_str("M30\n");
        return gcode;
    }
    let sd = step_down.abs().max(0.2);
    let depth = total_depth.abs().max(sd);
    let feed = feed_mm_min.abs().max(50.0);
    let passes = (depth / sd).ceil() as usize;

    let _ = writeln!(gcode, "G00 Z{safe_z:.3}");
    for p in 1..=passes {
        let z = -(p as f64 * sd).min(depth);
        let start = loop_xy[0];
        let _ = writeln!(gcode, "G00 X{:.3} Y{:.3}", start[0], start[1]);
        let _ = writeln!(gcode, "G01 Z{z:.3} F{:.1}", feed * 0.5);
        for pt in loop_xy.iter().skip(1) {
            let _ = writeln!(gcode, "G01 X{:.3} Y{:.3} F{feed:.1}", pt[0], pt[1]);
        }
        let _ = writeln!(gcode, "G01 X{:.3} Y{:.3} F{feed:.1}", start[0], start[1]);
        let _ = writeln!(gcode, "G00 Z{safe_z:.3}");
    }
    gcode.push_str("M30\n");
    gcode
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn emits_valid_multipass_contour_gcode() {
        let sq = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        let g = generate_contour_gcode(&sq, 5.0, 6.0, 2.0, 600.0);
        assert!(g.contains("G90 G21 G17") && g.contains("Z-6.000") && g.contains("M30"));
    }
}
