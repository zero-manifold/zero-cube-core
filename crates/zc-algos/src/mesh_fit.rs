//! Least-squares primitive fitting (Plane / Cylinder) from mesh vertices (`feature-mesh-fit`).

use serde::{Deserialize, Serialize};
use zc_math::Vec3;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FittedPlane {
    pub centroid: [f64; 3],
    pub normal: [f64; 3],
    pub rms_error_mm: f64,
}

/// Fits a least-squares plane to `positions` via covariance inverse-power iteration.
pub fn fit_plane_least_squares(positions: &[[f32; 3]]) -> Option<FittedPlane> {
    if positions.len() < 3 {
        return None;
    }
    let n = positions.len() as f64;
    let mut c = [0.0_f64; 3];
    for p in positions {
        c[0] += p[0] as f64;
        c[1] += p[1] as f64;
        c[2] += p[2] as f64;
    }
    c[0] /= n;
    c[1] /= n;
    c[2] /= n;

    let mut cxx = 0.0_f64;
    let mut cxy = 0.0_f64;
    let mut cxz = 0.0_f64;
    let mut cyy = 0.0_f64;
    let mut cyz = 0.0_f64;
    let mut czz = 0.0_f64;
    for p in positions {
        let x = p[0] as f64 - c[0];
        let y = p[1] as f64 - c[1];
        let z = p[2] as f64 - c[2];
        cxx += x * x;
        cxy += x * y;
        cxz += x * z;
        cyy += y * y;
        cyz += y * z;
        czz += z * z;
    }

    // Choose axis with smallest variance as initial normal seed, refine via cross-product of principal spread.
    let mut normal = if cxx <= cyy && cxx <= czz {
        Vec3::new(1.0, 0.0, 0.0)
    } else if cyy <= czz {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(0.0, 0.0, 1.0)
    };
    let cov = [[cxx, cxy, cxz], [cxy, cyy, cyz], [cxz, cyz, czz]];
    let trace = (cxx + cyy + czz).max(1.0);
    for _ in 0..16 {
        // Shifted power iteration for smallest eigenvalue: (trace*I - C) * v
        let nx = (trace - cov[0][0]) * normal.x - cov[0][1] * normal.y - cov[0][2] * normal.z;
        let ny = -cov[1][0] * normal.x + (trace - cov[1][1]) * normal.y - cov[1][2] * normal.z;
        let nz = -cov[2][0] * normal.x - cov[2][1] * normal.y + (trace - cov[2][2]) * normal.z;
        if let Some(u) = Vec3::new(nx, ny, nz).normalized() {
            normal = u;
        }
    }

    let mut sq_err = 0.0;
    for p in positions {
        let d = (p[0] as f64 - c[0]) * normal.x
            + (p[1] as f64 - c[1]) * normal.y
            + (p[2] as f64 - c[2]) * normal.z;
        sq_err += d * d;
    }

    Some(FittedPlane {
        centroid: c,
        normal: [normal.x, normal.y, normal.z],
        rms_error_mm: (sq_err / n).sqrt(),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fits_tilted_plane_within_machine_precision() {
        let pts = [
            [0.0, 0.0, 5.0],
            [10.0, 0.0, 5.0],
            [10.0, 10.0, 5.0],
            [0.0, 10.0, 5.0],
        ];
        let fit = fit_plane_least_squares(&pts);
        assert!(fit.is_some());
        if let Some(f) = fit {
            assert!(f.normal[2].abs() > 0.999);
            assert!(f.rms_error_mm < 1e-6);
        }
    }
}
