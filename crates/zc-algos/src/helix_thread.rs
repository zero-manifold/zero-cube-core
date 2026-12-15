//! 3D helix generator and parametric spur-gear 2D profile (`Part` / `feature-shaft-spline`).

use std::f64::consts::TAU;

/// Generates 3D polyline points along a helical path.
pub fn generate_helix_points(
    radius: f64,
    pitch: f64,
    turns: f64,
    segs_per_turn: usize,
) -> Vec<[f64; 3]> {
    let r = radius.abs().max(1e-4);
    let spt = segs_per_turn.max(8);
    let total_segs = ((turns.abs().max(0.1)) * spt as f64).ceil() as usize;
    (0..=total_segs)
        .map(|i| {
            let t = (i as f64) / (spt as f64);
            let a = TAU * t;
            [r * a.cos(), r * a.sin(), pitch * t]
        })
        .collect()
}

/// Generates an approximate involute spur-gear 2D closed polygon (`module_mm`, `teeth`).
pub fn spur_gear_profile_2d(module_mm: f64, teeth: usize) -> Vec<[f64; 2]> {
    let z = teeth.max(6);
    let m = module_mm.abs().max(0.2);
    let r_pitch = 0.5 * m * z as f64;
    let r_add = r_pitch + m;
    let r_ded = (r_pitch - 1.25 * m).max(0.2);
    let mut pts = Vec::with_capacity(z * 4);
    for i in 0..z {
        let a0 = TAU * (i as f64) / (z as f64);
        let step = TAU / (z as f64);
        let p = [
            (r_ded, a0),
            (r_add, a0 + step * 0.2),
            (r_add, a0 + step * 0.45),
            (r_ded, a0 + step * 0.65),
        ];
        for (rad, ang) in p {
            pts.push([rad * ang.cos(), rad * ang.sin()]);
        }
    }
    pts
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn helix_height_and_gear_tooth_count_match() {
        let h = generate_helix_points(10.0, 2.0, 3.0, 16);
        assert_eq!(h.len(), 49);
        assert!((h[48][2] - 6.0).abs() < 1e-6);
        let g = spur_gear_profile_2d(2.0, 12);
        assert_eq!(g.len(), 48);
    }
}
