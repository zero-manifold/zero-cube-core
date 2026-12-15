//! Exact 2D regular polygon and centerline slot segment generators (`Sketcher`).

use std::f64::consts::TAU;

/// Generates `sides` (`>= 3`) closed 2D segments for a regular polygon inscribed in `radius`.
pub fn regular_polygon_segments(
    center: [f64; 2],
    radius: f64,
    sides: usize,
) -> Vec<([f64; 2], [f64; 2])> {
    let n = sides.max(3);
    let r = radius.abs().max(1e-6);
    let pts: Vec<[f64; 2]> = (0..n)
        .map(|i| {
            let a = TAU * (i as f64) / (n as f64);
            [center[0] + r * a.cos(), center[1] + r * a.sin()]
        })
        .collect();
    (0..n).map(|i| (pts[i], pts[(i + 1) % n])).collect()
}

/// Generates a closed 2D stadium/slot contour between `p0` and `p1` with `radius`.
pub fn slot_segments(
    p0: [f64; 2],
    p1: [f64; 2],
    radius: f64,
    arc_segs: usize,
) -> Vec<([f64; 2], [f64; 2])> {
    let r = radius.abs().max(1e-6);
    let dx = p1[0] - p0[0];
    let dy = p1[1] - p0[1];
    let len = dx.hypot(dy);
    if len <= 1e-6 {
        return regular_polygon_segments(p0, r, arc_segs.max(8) * 2);
    }
    let ux = dx / len;
    let uy = dy / len;
    let base_ang = uy.atan2(ux);
    let n = arc_segs.max(4);
    let mut pts = Vec::with_capacity(n * 2 + 2);
    for i in 0..=n {
        let a =
            base_ang - std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * (i as f64) / (n as f64);
        pts.push([p1[0] + r * a.cos(), p1[1] + r * a.sin()]);
    }
    for i in 0..=n {
        let a =
            base_ang + std::f64::consts::FRAC_PI_2 + std::f64::consts::PI * (i as f64) / (n as f64);
        pts.push([p0[0] + r * a.cos(), p0[1] + r * a.sin()]);
    }
    (0..pts.len())
        .map(|i| (pts[i], pts[(i + 1) % pts.len()]))
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn generates_hexagon_and_closed_slot() {
        let hex = regular_polygon_segments([0.0, 0.0], 10.0, 6);
        assert_eq!(hex.len(), 6);
        let slot = slot_segments([0.0, 0.0], [20.0, 0.0], 5.0, 8);
        assert_eq!(slot.len(), 18);
    }
}
