//! 3D modeling algorithms (`F41-F48`): closed profile detection, `Extrude`, `Revolve`, `Sweep`, `Loft`, `SSI`, and B-Rep Booleans.

pub mod boolean;
pub mod cad_script;
pub mod cam_toolpath;
pub mod chamfer;
pub mod draft_analysis;
pub mod draft_rib;
pub mod dxf_svg;
pub mod edge_chain;
pub mod extrude;
pub mod fillet;
pub mod frames;
pub mod helix_thread;
pub mod hlr;
pub mod holes;
pub mod interference;
pub mod mass_props;
pub mod mesh_export;
pub mod mesh_fit;
pub mod pattern;
pub mod profile;
pub mod revolve;
pub mod sheet_metal;
pub mod shell;
pub mod sketch_ops;
pub mod ssi;
mod ssi_newton;
pub mod ssi_surface;
pub mod step;
pub mod sweep_loft;

pub use boolean::{boolean_brep, BooleanOp, BooleanResult};
pub use cad_script::{CadRunReport, CadSession, CadStep};
pub use cam_toolpath::generate_contour_gcode;
pub use chamfer::{chamfer_solid_edges, ChamferParams};
pub use draft_analysis::{analyze_draft_and_overhang, DraftAnalysisReport};
pub use draft_rib::{apply_draft_to_profile, build_rib_solid, RibParams};
pub use dxf_svg::{export_hlr_to_dxf, export_segments_to_svg};
pub use edge_chain::expand_tangent_edge_chain;
pub use extrude::{extrude_profile, ExtrudeParams};
pub use fillet::{fillet_solid_edges, FilletParams};
pub use frames::{build_frame_member, FrameSection};
pub use helix_thread::{generate_helix_points, spur_gear_profile_2d};
pub use hlr::{project_solid_hlr, HlrDrawing, HlrView};
pub use holes::{drill_hole_in_solid, HoleKind, HoleSpec};
pub use interference::{check_mesh_interference, InterferenceReport};
pub use mass_props::{compute_mesh_mass_props, SolidMassProps};
pub use mesh_export::{
    check_solid_printability, export_solid_3mf_watertight, export_solid_stl_watertight,
    repair_watertight_mesh, PrintabilityReport, StlFormat, WatertightReport,
};
pub use mesh_fit::{fit_plane_least_squares, FittedPlane};
pub use pattern::{pattern_solid, CircularPatternParams, LinearPatternParams, PatternParams};
pub use profile::{extract_closed_profiles, Loop2D, Profile2D, Segment2D};
pub use revolve::{revolve_profile, RevolveAxis, RevolveParams};
pub use sheet_metal::{compute_sheet_unfold, create_base_flange, SheetBendParams, UnfoldReport};
pub use shell::{shell_solid, ShellParams};
pub use sketch_ops::{
    chamfer_corner_2d, circular_pattern_segments_2d, ellipse_segments_2d, extend_segment_2d,
    fillet_corner_2d, linear_pattern_segments_2d, mirror_segments_2d, offset_polygon_2d,
    trim_segment_2d,
};
pub use ssi::{
    intersect_planar_faces, intersect_solids_ssi, trim_polygon_by_plane, Plane, SsiSegment,
    TouchKind,
};
pub use ssi_surface::{
    intersect_plane_circle, intersect_plane_parametric_curve, intersect_plane_surface,
    intersect_surfaces_marching, BoundedSurface, SsiCurve3D, SsiSurfaceResult,
};
pub use step::{export_step, import_step, StepExportItem, StepImportedBody};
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

    #[test]
    fn ssi_planar_intersection_and_polygon_trim() {
        use zc_math::{Point3, Vec3};
        use zc_topo::FaceId;

        let poly_a = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];
        let poly_b = vec![
            Point3::new(5.0, 2.0, -5.0),
            Point3::new(5.0, 8.0, -5.0),
            Point3::new(5.0, 8.0, 5.0),
            Point3::new(5.0, 2.0, 5.0),
        ];
        let (kind, seg) = intersect_planar_faces(
            &poly_a,
            FaceId::from_index(0),
            &poly_b,
            FaceId::from_index(1),
            1e-6,
        );
        assert_eq!(kind, TouchKind::Transversal);
        assert!(seg.is_some());
        if let Some(s) = seg {
            let len = s.end.dist(s.start);
            assert!((len - 6.0).abs() < 1e-6, "expected len 6, got {len}");
        }

        let cut_plane = Plane {
            origin: Point3::new(5.0, 0.0, 0.0),
            normal: Vec3::new(1.0, 0.0, 0.0),
        };
        let split = trim_polygon_by_plane(&poly_a, cut_plane, 1e-6);
        assert!(split.front.is_some());
        assert!(split.back.is_some());
        assert!(split.on_segment.is_some());
    }

    #[test]
    fn boolean_union_cut_intersect_boxes() {
        let segs_a = rect_segments(0.0, 0.0, 10.0, 10.0);
        let segs_b = rect_segments(5.0, 0.0, 15.0, 10.0);
        let prof_a = extract_closed_profiles(&segs_a, 1e-6);
        let prof_b = extract_closed_profiles(&segs_b, 1e-6);
        assert!(prof_a.is_ok() && prof_b.is_ok());

        if let (Ok(pa), Ok(pb)) = (prof_a, prof_b) {
            let kernel = Kernel::default();
            let mut brep = Brep::new();
            let sa = extrude_profile(
                &mut brep,
                &kernel,
                11,
                &pa[0],
                ExtrudeParams {
                    distance: 10.0,
                    symmetric: false,
                },
            );
            let sb = extrude_profile(
                &mut brep,
                &kernel,
                12,
                &pb[0],
                ExtrudeParams {
                    distance: 10.0,
                    symmetric: false,
                },
            );
            assert!(sa.is_ok() && sb.is_ok());

            if let (Ok(sa), Ok(sb)) = (sa, sb) {
                let union_res = boolean_brep(&mut brep, &kernel, 13, sa, sb, BooleanOp::Union);
                assert!(union_res.is_ok());
                if let Ok(ur) = union_res {
                    assert!(ur.solid.is_some());
                    if let Some(uid) = ur.solid {
                        let bbox = brep.solids[uid.index() as usize].bbox;
                        assert!((bbox.min.x - 0.0).abs() < 1e-6);
                        assert!((bbox.max.x - 15.0).abs() < 1e-6);
                        assert!(tessellate_solid(&brep, uid).is_ok());
                    }
                }

                let cut_res = boolean_brep(&mut brep, &kernel, 14, sa, sb, BooleanOp::Cut);
                assert!(cut_res.is_ok());
                if let Ok(cr) = cut_res {
                    assert!(cr.solid.is_some());
                    if let Some(cid) = cr.solid {
                        let bbox = brep.solids[cid.index() as usize].bbox;
                        assert!((bbox.min.x - 0.0).abs() < 1e-6);
                        assert!((bbox.max.x - 5.0).abs() < 1e-6);
                        assert!(tessellate_solid(&brep, cid).is_ok());
                    }
                }

                let int_res = boolean_brep(&mut brep, &kernel, 15, sa, sb, BooleanOp::Intersect);
                assert!(int_res.is_ok());
                if let Ok(ir) = int_res {
                    assert!(ir.solid.is_some());
                    if let Some(iid) = ir.solid {
                        let bbox = brep.solids[iid.index() as usize].bbox;
                        assert!((bbox.min.x - 5.0).abs() < 1e-6);
                        assert!((bbox.max.x - 10.0).abs() < 1e-6);
                        assert!(tessellate_solid(&brep, iid).is_ok());
                    }
                }
            }
        }
    }

    #[test]
    fn boolean_2d_point_contact_detected() {
        let segs_a = rect_segments(0.0, 0.0, 10.0, 10.0);
        let segs_b = rect_segments(10.0, 10.0, 20.0, 20.0);
        let prof_a = extract_closed_profiles(&segs_a, 1e-6);
        let prof_b = extract_closed_profiles(&segs_b, 1e-6);
        assert!(prof_a.is_ok() && prof_b.is_ok());

        if let (Ok(pa), Ok(pb)) = (prof_a, prof_b) {
            let kernel = Kernel::default();
            let mut brep = Brep::new();
            let sa = extrude_profile(
                &mut brep,
                &kernel,
                21,
                &pa[0],
                ExtrudeParams {
                    distance: 10.0,
                    symmetric: false,
                },
            );
            let sb = extrude_profile(
                &mut brep,
                &kernel,
                22,
                &pb[0],
                ExtrudeParams {
                    distance: 10.0,
                    symmetric: false,
                },
            );
            assert!(sa.is_ok() && sb.is_ok());

            if let (Ok(sa), Ok(sb)) = (sa, sb) {
                let res = boolean_brep(&mut brep, &kernel, 23, sa, sb, BooleanOp::Intersect);
                assert!(res.is_ok());
                if let Ok(r) = res {
                    assert!(r.solid.is_none());
                    assert!(!r.contact_points.is_empty());
                }
            }
        }
    }
}
