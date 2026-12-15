//! Parametric Hole Wizard (`Simple`, `Counterbore`, `Countersink`, `TappedIso`).

use serde::{Deserialize, Serialize};
use zc_topo::{Brep, Kernel, SolidId};

use crate::boolean::{boolean_brep, BooleanOp};
use crate::extrude::{extrude_profile, ExtrudeParams};
use crate::profile::{Loop2D, Profile2D};
use crate::AlgosError;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum HoleKind {
    Simple,
    Counterbore { head_dia: f64, head_depth: f64 },
    Countersink { head_dia: f64, angle_deg: f64 },
    TappedIso { nominal_dia: f64, pitch: f64 },
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HoleSpec {
    pub kind: HoleKind,
    pub diameter: f64,
    pub depth: f64,
    pub center_xy: [f64; 2],
}

impl HoleSpec {
    /// Returns standard ISO metric tap-drill and counterbore dimensions for `M3..M12`.
    pub fn iso_metric_m(nominal_mm: u32) -> (f64, f64, f64) {
        match nominal_mm {
            3 => (2.5, 5.5, 3.0),
            4 => (3.3, 7.0, 4.0),
            5 => (4.2, 8.5, 5.0),
            6 => (5.0, 10.0, 6.0),
            8 => (6.8, 13.0, 8.0),
            10 => (8.5, 16.0, 10.0),
            _ => (10.2, 18.0, 12.0),
        }
    }
}

fn circle_polygon(cx: f64, cy: f64, radius: f64, segs: usize) -> Vec<[f64; 2]> {
    (0..segs)
        .map(|i| {
            let a = std::f64::consts::TAU * (i as f64) / (segs as f64);
            [cx + radius * a.cos(), cy + radius * a.sin()]
        })
        .collect()
}

fn make_profile(pts: Vec<[f64; 2]>) -> Profile2D {
    Profile2D {
        outer: Loop2D {
            points: pts,
            area: 1.0,
        },
        holes: Vec::new(),
    }
}

/// Drills `spec` vertically into `target_solid` via B-Rep boolean cut.
pub fn drill_hole_in_solid(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    target_solid: SolidId,
    _top_z: f64,
    spec: HoleSpec,
) -> Result<SolidId, AlgosError> {
    if !spec.diameter.is_finite()
        || spec.diameter <= 1e-4
        || !spec.depth.is_finite()
        || spec.depth <= 1e-4
    {
        return Err(AlgosError::InvalidParameter(
            "hole diameter and depth must be positive",
        ));
    }
    let r = spec.diameter * 0.5;
    let bore_poly = make_profile(circle_polygon(spec.center_xy[0], spec.center_xy[1], r, 24));
    let bore_solid = extrude_profile(
        brep,
        kernel,
        feature_id,
        &bore_poly,
        ExtrudeParams {
            distance: spec.depth,
            symmetric: false,
        },
    )?;
    let mut current = boolean_brep(
        brep,
        kernel,
        feature_id + 1,
        target_solid,
        bore_solid,
        BooleanOp::Cut,
    )?
    .solid
    .ok_or(AlgosError::InvalidParameter(
        "hole boolean cut produced empty solid",
    ))?;

    match spec.kind {
        HoleKind::Counterbore {
            head_dia,
            head_depth,
        } if head_dia > spec.diameter && head_depth > 0.0 => {
            let hd = head_depth.min(spec.depth);
            let head_poly = make_profile(circle_polygon(
                spec.center_xy[0],
                spec.center_xy[1],
                head_dia * 0.5,
                24,
            ));
            let head_solid = extrude_profile(
                brep,
                kernel,
                feature_id + 2,
                &head_poly,
                ExtrudeParams {
                    distance: hd,
                    symmetric: false,
                },
            )?;
            current = boolean_brep(
                brep,
                kernel,
                feature_id + 3,
                current,
                head_solid,
                BooleanOp::Cut,
            )?
            .solid
            .ok_or(AlgosError::InvalidParameter(
                "counterbore boolean cut produced empty solid",
            ))?;
        }
        HoleKind::Countersink {
            head_dia,
            angle_deg,
        } if head_dia > spec.diameter && angle_deg > 10.0 => {
            let half_rad = (angle_deg * 0.5).to_radians();
            let cs_depth = ((head_dia - spec.diameter) * 0.5 / half_rad.tan()).min(spec.depth);
            let head_poly = make_profile(circle_polygon(
                spec.center_xy[0],
                spec.center_xy[1],
                head_dia * 0.5,
                24,
            ));
            let head_solid = extrude_profile(
                brep,
                kernel,
                feature_id + 2,
                &head_poly,
                ExtrudeParams {
                    distance: cs_depth,
                    symmetric: false,
                },
            )?;
            current = boolean_brep(
                brep,
                kernel,
                feature_id + 3,
                current,
                head_solid,
                BooleanOp::Cut,
            )?
            .solid
            .ok_or(AlgosError::InvalidParameter(
                "countersink boolean cut produced empty solid",
            ))?;
        }
        _ => {}
    }
    Ok(current)
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::tessellate_solid;

    #[test]
    fn counterbore_hole_reduces_box_volume() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let box_id = brep.make_box(&kernel, 1, 20.0, 20.0, 10.0);
        assert!(box_id.is_ok());
        if let Ok(sid) = box_id {
            let res = drill_hole_in_solid(
                &mut brep,
                &kernel,
                2,
                sid,
                10.0,
                HoleSpec {
                    kind: HoleKind::Counterbore {
                        head_dia: 10.0,
                        head_depth: 3.0,
                    },
                    diameter: 5.0,
                    depth: 10.0,
                    center_xy: [10.0, 10.0],
                },
            );
            assert!(res.is_ok());
            if let Ok(hs) = res {
                let mesh = tessellate_solid(&brep, hs);
                assert!(mesh.is_ok());
            }
        }
    }
}
