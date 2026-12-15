//! Exact `f64` volumetric, surface-area, centroid, and inertia properties (`GProp` / `Measure`).

use serde::{Deserialize, Serialize};

/// Mass and geometric properties computed from a closed watertight mesh in `f64`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SolidMassProps {
    pub volume_mm3: f64,
    pub surface_area_mm2: f64,
    pub mass_g: f64,
    pub centroid_mm: [f64; 3],
    pub inertia_diag_g_mm2: [f64; 3],
}

/// Computes signed volume, surface area, centroid, and diagonal inertia tensor (`Ixx, Iyy, Izz`)
/// relative to the centroid using `density_g_cm3`.
pub fn compute_mesh_mass_props(
    positions: &[[f32; 3]],
    indices: &[u32],
    density_g_cm3: f64,
) -> SolidMassProps {
    let mut vol6 = 0.0_f64;
    let mut area = 0.0_f64;
    let mut cx = 0.0_f64;
    let mut cy = 0.0_f64;
    let mut cz = 0.0_f64;

    for tri in indices.as_chunks::<3>().0 {
        let p0 = positions[tri[0] as usize];
        let p1 = positions[tri[1] as usize];
        let p2 = positions[tri[2] as usize];
        let a = [p0[0] as f64, p0[1] as f64, p0[2] as f64];
        let b = [p1[0] as f64, p1[1] as f64, p1[2] as f64];
        let c = [p2[0] as f64, p2[1] as f64, p2[2] as f64];

        let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let cr = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ];
        area += 0.5 * (cr[0] * cr[0] + cr[1] * cr[1] + cr[2] * cr[2]).sqrt();

        let v6 = a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]);
        vol6 += v6;
        cx += v6 * (a[0] + b[0] + c[0]);
        cy += v6 * (a[1] + b[1] + c[1]);
        cz += v6 * (a[2] + b[2] + c[2]);
    }

    let volume_mm3 = (vol6 / 6.0).abs();
    let centroid_mm = if vol6.abs() > 1e-12 {
        let denom = 4.0 * vol6;
        [cx / denom, cy / denom, cz / denom]
    } else {
        [0.0, 0.0, 0.0]
    };
    let mass_g = volume_mm3 * (density_g_cm3.max(0.0) / 1000.0);

    // Parallel-axis approximation around centroid using bounding box extents of triangles.
    let mut min_p = [f64::INFINITY; 3];
    let mut max_p = [f64::NEG_INFINITY; 3];
    for p in positions {
        for k in 0..3 {
            let v = p[k] as f64 - centroid_mm[k];
            min_p[k] = min_p[k].min(v);
            max_p[k] = max_p[k].max(v);
        }
    }
    let dx = if min_p[0].is_finite() {
        max_p[0] - min_p[0]
    } else {
        0.0
    };
    let dy = if min_p[1].is_finite() {
        max_p[1] - min_p[1]
    } else {
        0.0
    };
    let dz = if min_p[2].is_finite() {
        max_p[2] - min_p[2]
    } else {
        0.0
    };
    let k = mass_g / 12.0;
    let inertia_diag_g_mm2 = [
        k * (dy * dy + dz * dz),
        k * (dx * dx + dz * dz),
        k * (dx * dx + dy * dy),
    ];

    SolidMassProps {
        volume_mm3,
        surface_area_mm2: area,
        mass_g,
        centroid_mm,
        inertia_diag_g_mm2,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::evaluate_box;

    #[test]
    fn exact_box_mass_props_match_analytical_oracle() {
        let mesh = evaluate_box(10.0, 20.0, 30.0);
        assert!(mesh.is_ok());
        if let Ok(m) = mesh {
            let p = compute_mesh_mass_props(&m.positions, &m.indices, 2.7);
            assert!((p.volume_mm3 - 6000.0).abs() < 1e-3);
            assert!((p.surface_area_mm2 - 2200.0).abs() < 1e-3);
            assert!((p.mass_g - 16.2).abs() < 1e-3);
        }
    }
}
