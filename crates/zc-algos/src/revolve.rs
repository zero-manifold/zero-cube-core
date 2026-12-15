//! Parametric B-Rep `Revolve` around X or Y axis with semantic TNP tags (`F43`).

use std::f64::consts::TAU;

use zc_math::{BBox3, Point3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::profile::Profile2D;
use crate::AlgosError;

/// Axis of revolution in the 2D sketch plane (embedded in 3D as `z = 0`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RevolveAxis {
    /// Revolve around the X axis (`y` becomes radial distance).
    X,
    /// Revolve around the Y axis (`x` becomes radial distance).
    Y,
}

/// Parameters for [`revolve_profile`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RevolveParams {
    /// Sweep angle in radians (`0 < angle <= 2π`).
    pub angle_radians: f64,
    /// Angular tessellation segments.
    pub segments: u32,
}

/// Revolves a closed 2D profile around `axis`, returning a watertight B-Rep solid.
pub fn revolve_profile(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    profile: &Profile2D,
    axis: RevolveAxis,
    params: RevolveParams,
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.min_dim_tol;
    if !params.angle_radians.is_finite()
        || params.angle_radians <= tol
        || params.angle_radians > TAU + 1e-6
    {
        return Err(AlgosError::InvalidParameter(
            "revolve angle must be in (0, 2*PI]",
        ));
    }

    let pts = &profile.outer.points;
    let n = pts.len();
    if n < 3 {
        return Err(AlgosError::InvalidProfile(
            "outer loop must have at least 3 vertices",
        ));
    }

    for &[x, y] in pts {
        let r = match axis {
            RevolveAxis::X => y,
            RevolveAxis::Y => x,
        };
        if r <= tol {
            return Err(AlgosError::InvalidProfile(
                "all profile vertices must lie strictly on the positive side of the revolve axis",
            ));
        }
    }

    let full_turn = (params.angle_radians - TAU).abs() <= 1e-6;
    let segs = params.segments.clamp(4, 256) as usize;
    let ring_count = if full_turn { segs } else { segs + 1 };

    let mut rings: Vec<Vec<VertexId>> = Vec::with_capacity(ring_count);
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut v_tag_idx = 0_u32;

    for s in 0..ring_count {
        let theta = (s as f64 / segs as f64) * params.angle_radians;
        let (sin_t, cos_t) = theta.sin_cos();
        let mut ring = Vec::with_capacity(n);
        for &[x, y] in pts {
            let p3 = match axis {
                RevolveAxis::X => Point3::new(x, y * cos_t, y * sin_t),
                RevolveAxis::Y => Point3::new(x * cos_t, y, -x * sin_t),
            };
            min_pt.x = min_pt.x.min(p3.x);
            min_pt.y = min_pt.y.min(p3.y);
            min_pt.z = min_pt.z.min(p3.z);
            max_pt.x = max_pt.x.max(p3.x);
            max_pt.y = max_pt.y.max(p3.y);
            max_pt.z = max_pt.z.max(p3.z);

            let vid = VertexId::from_index(brep.vertices.len() as u32);
            brep.vertices.push(Vertex {
                point: p3,
                tag: TopoTag::new(feature_id, TopoRole::Vertex(v_tag_idx)),
            });
            v_tag_idx += 1;
            ring.push(vid);
        }
        rings.push(ring);
    }

    let mut face_ids = Vec::new();
    let mut e_tag_idx = 0_u32;

    if !full_turn {
        let start_verts: Vec<VertexId> = rings[0].iter().copied().rev().collect();
        face_ids.push(push_ring_face(
            brep,
            feature_id,
            TopoRole::Bottom,
            &start_verts,
            &mut e_tag_idx,
        ));
        let end_verts = rings[ring_count - 1].clone();
        face_ids.push(push_ring_face(
            brep,
            feature_id,
            TopoRole::Top,
            &end_verts,
            &mut e_tag_idx,
        ));
    }

    for s in 0..segs {
        let next_s = if full_turn { (s + 1) % segs } else { s + 1 };
        for i in 0..n {
            let next_i = (i + 1) % n;
            let quad = [
                rings[s][i],
                rings[s][next_i],
                rings[next_s][next_i],
                rings[next_s][i],
            ];
            let role = TopoRole::Side((s * n + i) as u32);
            face_ids.push(push_ring_face(
                brep,
                feature_id,
                role,
                &quad,
                &mut e_tag_idx,
            ));
        }
    }

    let shell_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids,
        closed: true,
    });

    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![shell_id],
        bbox: BBox3::new(min_pt, max_pt),
    });
    Ok(solid_id)
}

fn push_ring_face(
    brep: &mut Brep,
    feature_id: u64,
    role: TopoRole,
    verts: &[VertexId],
    e_tag_idx: &mut u32,
) -> FaceId {
    let mut coedges = Vec::with_capacity(verts.len());
    for i in 0..verts.len() {
        let next = (i + 1) % verts.len();
        let eid = EdgeId::from_index(brep.edges.len() as u32);
        brep.edges.push(Edge {
            start: verts[i],
            end: verts[next],
            tag: TopoTag::new(feature_id, TopoRole::Edge(*e_tag_idx)),
        });
        *e_tag_idx += 1;
        coedges.push(CoEdge {
            edge: eid,
            forward: true,
        });
    }
    let loop_id = LoopId::from_index(brep.loops.len() as u32);
    brep.loops.push(Loop {
        coedges,
        vertices: verts.to_vec(),
    });
    let face_id = FaceId::from_index(brep.faces.len() as u32);
    brep.faces.push(Face {
        outer_loop: loop_id,
        inner_loops: Vec::new(),
        surface: FaceSurface::Planar,
        tag: TopoTag::new(feature_id, role),
    });
    face_id
}
