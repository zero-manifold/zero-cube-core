//! 3D modeling algorithms (`F41-F43`): closed profile detection, `Extrude`, and `Revolve`.

pub mod extrude;
pub mod profile;
pub mod revolve;
pub mod sweep_loft;

pub use extrude::{extrude_profile, ExtrudeParams};
pub use profile::{extract_closed_profiles, Loop2D, Profile2D, Segment2D};
pub use revolve::{revolve_profile, RevolveAxis, RevolveParams};
pub use sweep_loft::{loft_profiles, sweep_profile};

use thiserror::Error;
use zc_topo::TopoError;

/// Errors produced by 3D modeling algorithms.
#[derive(Debug, Clone, Error, PartialEq)]
pub enum AlgosError {
    /// No valid closed profile could be extracted from the input segments.
    #[error("invalid or open 2D profile: {0}")]
    InvalidProfile(&'static str),
    /// Invalid extrusion/revolution parameters.
    #[error("invalid operation parameter: {0}")]
    InvalidParameter(&'static str),
    /// Underlying B-Rep topology or cancellation error.
    #[error("topology error: {0}")]
    Topo(#[from] TopoError),
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::tessellate_solid;
    use zc_topo::{Brep, Kernel};

    fn rect_segments(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment2D> {
        vec![
            Segment2D::new([x0, y0], [x1, y0]),
            Segment2D::new([x1, y0], [x1, y1]),
            // Intentionally reversed to test strict start->end orientation healing:
            Segment2D::new([x0, y1], [x1, y1]),
            Segment2D::new([x0, y1], [x0, y0]),
        ]
    }

    #[test]
    fn profile_detector_heals_orientation_and_assigns_holes() {
        let mut segs = rect_segments(0.0, 0.0, 20.0, 10.0);
        segs.extend(rect_segments(4.0, 2.0, 8.0, 6.0));

        let profiles = extract_closed_profiles(&segs, 1e-6);
        assert!(profiles.is_ok(), "unexpected error: {profiles:?}");
        if let Ok(profs) = profiles {
            assert_eq!(profs.len(), 1);
            assert!(profs[0].outer.area > 0.0);
            assert_eq!(profs[0].holes.len(), 1);
            assert!(profs[0].holes[0].area < 0.0);
        }
    }

    #[test]
    fn extrude_and_tessellate_closed_profile() {
        let segs = rect_segments(-10.0, -5.0, 10.0, 5.0);
        let profs = extract_closed_profiles(&segs, 1e-6);
        assert!(profs.is_ok());
        if let Ok(profs) = profs {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid = extrude_profile(
                &mut brep,
                &kernel,
                7,
                &profs[0],
                ExtrudeParams {
                    distance: 12.0,
                    symmetric: true,
                },
            );
            assert!(solid.is_ok(), "extrude failed: {solid:?}");
            if let Ok(solid_id) = solid {
                assert_eq!(brep.euler_characteristic(), 2);
                assert!(brep.shells[0].closed);
                assert_eq!(brep.faces[0].tag.to_string(), "F7:bottom");
                assert_eq!(brep.faces[1].tag.to_string(), "F7:top");

                let mesh = tessellate_solid(&brep, solid_id);
                assert!(mesh.is_ok());
                if let Ok(m) = mesh {
                    assert_eq!(m.indices.len() % 3, 0);
                    assert!(!m.positions.is_empty());
                }
            }
        }
    }

    #[test]
    fn revolve_profile_around_y_axis_tessellates_cleanly() {
        let segs = rect_segments(5.0, -4.0, 10.0, 4.0);
        let profs = extract_closed_profiles(&segs, 1e-6);
        assert!(profs.is_ok());
        if let Ok(profs) = profs {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid = revolve_profile(
                &mut brep,
                &kernel,
                8,
                &profs[0],
                RevolveAxis::Y,
                RevolveParams {
                    angle_radians: std::f64::consts::PI,
                    segments: 16,
                },
            );
            assert!(solid.is_ok(), "revolve failed: {solid:?}");
            if let Ok(solid_id) = solid {
                assert!(brep.shells[0].closed);
                let mesh = tessellate_solid(&brep, solid_id);
                assert!(mesh.is_ok());
                if let Ok(m) = mesh {
                    assert_eq!(m.indices.len() % 3, 0);
                    assert!(m.positions.iter().flatten().all(|v| v.is_finite()));
                }
            }
        }
    }

    #[test]
    fn sweep_and_loft_produce_closed_tessellated_solids() {
        let p0_segs = rect_segments(-2.0, -2.0, 2.0, 2.0);
        let p1_segs = rect_segments(-4.0, -4.0, 4.0, 4.0);
        if let (Ok(p0), Ok(p1)) = (
            extract_closed_profiles(&p0_segs, 1e-6),
            extract_closed_profiles(&p1_segs, 1e-6),
        ) {
            let kernel = Kernel::default();
            let mut sweep_brep = Brep::new();
            let guide = [[0.0, 0.0, 0.0], [0.0, 0.0, 10.0], [5.0, 0.0, 20.0]];
            let s_id = sweep_profile(&mut sweep_brep, &kernel, 9, &p0[0], &guide);
            assert!(s_id.is_ok(), "sweep failed: {s_id:?}");
            if let Ok(sid) = s_id {
                assert!(sweep_brep.shells[0].closed);
                assert!(tessellate_solid(&sweep_brep, sid).is_ok());
            }

            let mut loft_brep = Brep::new();
            let l_id = loft_profiles(&mut loft_brep, &kernel, 10, &p0[0], 0.0, &p1[0], 12.0);
            assert!(l_id.is_ok(), "loft failed: {l_id:?}");
            if let Ok(lid) = l_id {
                assert!(loft_brep.shells[0].closed);
                assert!(tessellate_solid(&loft_brep, lid).is_ok());
            }
        }
    }
}
