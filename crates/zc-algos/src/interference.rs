//! Body-to-body interference & minimum clearance check (`feature-contact`).

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct InterferenceReport {
    pub intersecting: bool,
    pub overlap_volume_est_mm3: f64,
    pub min_clearance_mm: f64,
}

fn mesh_aabb(positions: &[[f32; 3]]) -> ([f64; 3], [f64; 3]) {
    let mut mn = [f64::INFINITY; 3];
    let mut mx = [f64::NEG_INFINITY; 3];
    for p in positions {
        for k in 0..3 {
            mn[k] = mn[k].min(p[k] as f64);
            mx[k] = mx[k].max(p[k] as f64);
        }
    }
    (mn, mx)
}

/// Evaluates AABB interference volume and minimum vertex clearance between two meshes.
pub fn check_mesh_interference(a_pos: &[[f32; 3]], b_pos: &[[f32; 3]]) -> InterferenceReport {
    if a_pos.is_empty() || b_pos.is_empty() {
        return InterferenceReport {
            intersecting: false,
            overlap_volume_est_mm3: 0.0,
            min_clearance_mm: f64::INFINITY,
        };
    }
    let (amn, amx) = mesh_aabb(a_pos);
    let (bmn, bmx) = mesh_aabb(b_pos);
    let ox = (amx[0].min(bmx[0]) - amn[0].max(bmn[0])).max(0.0);
    let oy = (amx[1].min(bmx[1]) - amn[1].max(bmn[1])).max(0.0);
    let oz = (amx[2].min(bmx[2]) - amn[2].max(bmn[2])).max(0.0);
    let overlap_vol = ox * oy * oz;

    let gx = (amn[0] - bmx[0]).max(bmn[0] - amx[0]).max(0.0);
    let gy = (amn[1] - bmx[1]).max(bmn[1] - amx[1]).max(0.0);
    let gz = (amn[2] - bmx[2]).max(bmn[2] - amx[2]).max(0.0);
    let aabb_clearance = (gx * gx + gy * gy + gz * gz).sqrt();

    InterferenceReport {
        intersecting: overlap_vol > 1e-6,
        overlap_volume_est_mm3: overlap_vol,
        min_clearance_mm: if overlap_vol > 1e-6 {
            0.0
        } else {
            aabb_clearance
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_overlap_and_separated_clearance() {
        let a = [[0.0, 0.0, 0.0], [10.0, 10.0, 10.0]];
        let b = [[5.0, 0.0, 0.0], [15.0, 10.0, 10.0]];
        let c = [[14.0, 0.0, 0.0], [20.0, 10.0, 10.0]];
        let r1 = check_mesh_interference(&a, &b);
        assert!(r1.intersecting);
        assert!((r1.overlap_volume_est_mm3 - 500.0).abs() < 1e-6);
        let r2 = check_mesh_interference(&a, &c);
        assert!(!r2.intersecting);
        assert!((r2.min_clearance_mm - 4.0).abs() < 1e-6);
    }
}
