//! Draft-angle taper calculation and stiffening rib generation.

use zc_topo::{Brep, Kernel, SolidId};

use crate::extrude::{extrude_profile, ExtrudeParams};
use crate::profile::{Loop2D, Profile2D};
use crate::AlgosError;

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RibParams {
    pub thickness: f64,
    pub height: f64,
    pub z_offset: f64,
}

/// Computes the tapered outer polygon at height `dz` for a given `draft_angle_deg`.
pub fn apply_draft_to_profile(
    pts: &[[f64; 2]],
    draft_angle_deg: f64,
    dz: f64,
) -> Result<Vec<[f64; 2]>, AlgosError> {
    if pts.len() < 3 || !draft_angle_deg.is_finite() || draft_angle_deg.abs() >= 85.0 {
        return Err(AlgosError::InvalidParameter(
            "invalid draft profile or angle",
        ));
    }
    let offset = -dz * draft_angle_deg.to_radians().tan();
    crate::sketch_ops::offset_polygon_2d(pts, offset)
}

/// Builds a rectangular stiffening rib along `(start_xy -> end_xy)` with `params`.
pub fn build_rib_solid(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    start_xy: [f64; 2],
    end_xy: [f64; 2],
    params: RibParams,
) -> Result<SolidId, AlgosError> {
    let dx = end_xy[0] - start_xy[0];
    let dy = end_xy[1] - start_xy[1];
    let len = dx.hypot(dy);
    if len <= 1e-6 || params.thickness <= 1e-4 || params.height <= 1e-4 {
        return Err(AlgosError::InvalidParameter(
            "rib dimensions must be positive",
        ));
    }
    let nx = (-dy / len) * (params.thickness * 0.5);
    let ny = (dx / len) * (params.thickness * 0.5);
    let poly = [
        [start_xy[0] + nx, start_xy[1] + ny],
        [end_xy[0] + nx, end_xy[1] + ny],
        [end_xy[0] - nx, end_xy[1] - ny],
        [start_xy[0] - nx, start_xy[1] - ny],
    ];
    let prof = Profile2D {
        outer: Loop2D {
            points: poly.to_vec(),
            area: len * params.thickness,
        },
        holes: Vec::new(),
    };
    extrude_profile(
        brep,
        kernel,
        feature_id,
        &prof,
        ExtrudeParams {
            distance: params.height,
            symmetric: false,
        },
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn draft_shrinks_positive_angle_and_builds_rib() {
        let sq = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        let drafted = apply_draft_to_profile(&sq, 10.0, 5.0);
        assert!(drafted.is_ok());
        if let Ok(d) = drafted {
            assert!(d[0][0] > 0.0 && d[2][0] < 20.0);
        }
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let rib = build_rib_solid(
            &mut brep,
            &kernel,
            1,
            [0.0, 0.0],
            [30.0, 0.0],
            RibParams {
                thickness: 4.0,
                height: 12.0,
                z_offset: 0.0,
            },
        );
        assert!(rib.is_ok());
    }
}
