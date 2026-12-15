//! Sheet Metal bend allowance (`K-factor`), bend deduction, and flat-pattern unfold.

use serde::{Deserialize, Serialize};
use zc_topo::{Brep, Kernel, SolidId};

use crate::extrude::{extrude_profile, ExtrudeParams};
use crate::profile::{Loop2D, Profile2D};
use crate::AlgosError;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SheetBendParams {
    pub thickness: f64,
    pub inner_radius: f64,
    pub bend_angle_deg: f64,
    pub k_factor: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct UnfoldReport {
    pub bend_allowance_mm: f64,
    pub bend_deduction_mm: f64,
    pub flat_length_mm: f64,
}

/// Computes Bend Allowance (`BA`), Bend Deduction (`BD`), and unfolded flat length for a two-flange bend.
pub fn compute_sheet_unfold(
    leg_a: f64,
    leg_b: f64,
    p: SheetBendParams,
) -> Result<UnfoldReport, AlgosError> {
    if p.thickness <= 0.0
        || p.inner_radius < 0.0
        || p.bend_angle_deg <= 0.0
        || p.bend_angle_deg >= 180.0
    {
        return Err(AlgosError::InvalidParameter(
            "invalid sheet metal bend parameters",
        ));
    }
    let k = p.k_factor.clamp(0.0, 1.0);
    let ang_rad = p.bend_angle_deg.to_radians();
    let ba = ang_rad * (p.inner_radius + k * p.thickness);
    let ossb = (p.inner_radius + p.thickness) * (ang_rad * 0.5).tan();
    let bd = 2.0 * ossb - ba;
    Ok(UnfoldReport {
        bend_allowance_mm: ba,
        bend_deduction_mm: bd,
        flat_length_mm: (leg_a + leg_b - bd).max(0.0),
    })
}

/// Creates a rectangular base sheet-metal flange B-Rep solid.
pub fn create_base_flange(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    width: f64,
    length: f64,
    thickness: f64,
) -> Result<SolidId, AlgosError> {
    if width <= 1e-4 || length <= 1e-4 || thickness <= 1e-4 {
        return Err(AlgosError::InvalidParameter(
            "flange dimensions must be positive",
        ));
    }
    let poly = vec![[0.0, 0.0], [width, 0.0], [width, length], [0.0, length]];
    let prof = Profile2D {
        outer: Loop2D {
            points: poly,
            area: width * length,
        },
        holes: Vec::new(),
    };
    extrude_profile(
        brep,
        kernel,
        feature_id,
        &prof,
        ExtrudeParams {
            distance: thickness,
            symmetric: false,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ninety_deg_bend_deduction_oracle() {
        let rep = compute_sheet_unfold(
            30.0,
            20.0,
            SheetBendParams {
                thickness: 2.0,
                inner_radius: 2.0,
                bend_angle_deg: 90.0,
                k_factor: 0.44,
            },
        );
        assert!(rep.is_ok());
        if let Ok(r) = rep {
            let expected_ba = std::f64::consts::FRAC_PI_2 * (2.0 + 0.44 * 2.0);
            assert!((r.bend_allowance_mm - expected_ba).abs() < 1e-6);
            assert!((r.flat_length_mm - (50.0 - r.bend_deduction_mm)).abs() < 1e-6);
        }
    }
}
