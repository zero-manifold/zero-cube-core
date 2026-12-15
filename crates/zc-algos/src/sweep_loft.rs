//! `Sweep` along a 3D polyline guide and `Loft` between two closed 2D profiles (`F44`).

use zc_math::{BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::profile::Profile2D;
use crate::AlgosError;

/// Sweeps a closed 2D profile along a 3D polyline `guide` using parallel-transport frames.
pub fn sweep_profile(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    profile: &Profile2D,
    guide: &[[f64; 3]],
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.min_dim_tol;
    if guide.len() < 2 {
        return Err(AlgosError::InvalidParameter(
            "sweep guide needs at least 2 points",
        ));
    }
    let pts = &profile.outer.points;
    let n = pts.len();
    if n < 3 {
        return Err(AlgosError::InvalidProfile(
            "outer loop must have at least 3 vertices",
        ));
    }

    let mut tangents = Vec::with_capacity(guide.len());
    for i in 0..guide.len() {
        let (a, b) = if i + 1 < guide.len() {
            (guide[i], guide[i + 1])
        } else {
            (guide[i - 1], guide[i])
        };
        let t = Vec3::new(b[0] - a[0], b[1] - a[1], b[2] - a[2])
            .normalized()
            .ok_or(AlgosError::InvalidParameter("zero-length sweep segment"))?;
        tangents.push(t);
    }

    // Build initial frame
    let t0 = tangents[0];
    let hint = if t0.y.abs() < 0.9 {
        Vec3::new(0.0, 1.0, 0.0)
    } else {
        Vec3::new(1.0, 0.0, 0.0)
    };
    let mut right = hint
        .cross(t0)
        .normalized()
        .ok_or(AlgosError::InvalidParameter(
            "degenerate initial sweep frame",
        ))?;
    let mut up = t0.cross(right);

    let mut rings: Vec<Vec<VertexId>> = Vec::with_capacity(guide.len());
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut v_idx = 0_u32;

    for (s, &origin) in guide.iter().enumerate() {
        if s > 0 {
            let t = tangents[s];
            // Re-orthogonalize previous `up` against new tangent `t` (parallel transport).
            let dot = up.dot(t);
            let proj = Vec3::new(up.x - dot * t.x, up.y - dot * t.y, up.z - dot * t.z);
            if let Some(new_up) = proj.normalized() {
                up = new_up;
                right = up
                    .cross(t)
                    .normalized()
                    .unwrap_or_else(|| Vec3::new(1.0, 0.0, 0.0));
            }
        }
        if !tol.is_finite() {
            return Err(AlgosError::InvalidParameter("invalid tolerance"));
        }

        let mut ring = Vec::with_capacity(n);
        for &[px, py] in pts {
            let p3 = Point3::new(
                origin[0] + px * right.x + py * up.x,
                origin[1] + px * right.y + py * up.y,
                origin[2] + px * right.z + py * up.z,
            );
            update_bbox(&mut min_pt, &mut max_pt, p3);
            let vid = VertexId::from_index(brep.vertices.len() as u32);
            brep.vertices.push(Vertex {
                point: p3,
                tag: TopoTag::new(feature_id, TopoRole::Vertex(v_idx)),
            });
            v_idx += 1;
            ring.push(vid);
        }
        rings.push(ring);
    }

    build_lofted_solid(brep, feature_id, &rings, min_pt, max_pt)
}

/// Lofts a watertight B-Rep solid between two closed profiles at `z0` and `z1`.
pub fn loft_profiles(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    p0: &Profile2D,
    z0: f64,
    p1: &Profile2D,
    z1: f64,
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.min_dim_tol;
    if !z0.is_finite() || !z1.is_finite() || (z1 - z0).abs() <= tol {
        return Err(AlgosError::InvalidParameter(
            "loft section Z coordinates must be distinct and finite",
        ));
    }
    if p0.outer.points.len() != p1.outer.points.len() || p0.outer.points.len() < 3 {
        return Err(AlgosError::InvalidProfile(
            "loft requires two profiles with matching vertex count >= 3",
        ));
    }

    let (low_p, low_z, high_p, high_z) = if z0 < z1 {
        (p0, z0, p1, z1)
    } else {
        (p1, z1, p0, z0)
    };

    let n = low_p.outer.points.len();
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);

    let mut ring0 = Vec::with_capacity(n);
    let mut ring1 = Vec::with_capacity(n);
    for (i, &[x, y]) in low_p.outer.points.iter().enumerate() {
        let p = Point3::new(x, y, low_z);
        update_bbox(&mut min_pt, &mut max_pt, p);
        let vid = VertexId::from_index(brep.vertices.len() as u32);
        brep.vertices.push(Vertex {
            point: p,
            tag: TopoTag::new(feature_id, TopoRole::Vertex(i as u32)),
        });
        ring0.push(vid);
    }
    for (i, &[x, y]) in high_p.outer.points.iter().enumerate() {
        let p = Point3::new(x, y, high_z);
        update_bbox(&mut min_pt, &mut max_pt, p);
        let vid = VertexId::from_index(brep.vertices.len() as u32);
        brep.vertices.push(Vertex {
            point: p,
            tag: TopoTag::new(feature_id, TopoRole::Vertex((n + i) as u32)),
        });
        ring1.push(vid);
    }

    build_lofted_solid(brep, feature_id, &[ring0, ring1], min_pt, max_pt)
}

fn build_lofted_solid(
    brep: &mut Brep,
    feature_id: u64,
    rings: &[Vec<VertexId>],
    min_pt: Point3,
    max_pt: Point3,
) -> Result<SolidId, AlgosError> {
    let n = rings[0].len();
    let mut face_ids = Vec::new();
    let mut e_idx = 0_u32;

    let bot_verts: Vec<VertexId> = rings[0].iter().copied().rev().collect();
    face_ids.push(push_face(
        brep,
        feature_id,
        TopoRole::Bottom,
        &bot_verts,
        &mut e_idx,
    ));

    let top_verts = rings[rings.len() - 1].clone();
    face_ids.push(push_face(
        brep,
        feature_id,
        TopoRole::Top,
        &top_verts,
        &mut e_idx,
    ));

    for s in 0..(rings.len() - 1) {
        for i in 0..n {
            let next_i = (i + 1) % n;
            let quad = [
                rings[s][i],
                rings[s][next_i],
                rings[s + 1][next_i],
                rings[s + 1][i],
            ];
            face_ids.push(push_face(
                brep,
                feature_id,
                TopoRole::Side((s * n + i) as u32),
                &quad,
                &mut e_idx,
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

fn push_face(
    brep: &mut Brep,
    feature_id: u64,
    role: TopoRole,
    verts: &[VertexId],
    e_idx: &mut u32,
) -> FaceId {
    let mut coedges = Vec::with_capacity(verts.len());
    for i in 0..verts.len() {
        let next = (i + 1) % verts.len();
        let eid = EdgeId::from_index(brep.edges.len() as u32);
        brep.edges.push(Edge {
            start: verts[i],
            end: verts[next],
            tag: TopoTag::new(feature_id, TopoRole::Edge(*e_idx)),
        });
        *e_idx += 1;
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

fn update_bbox(min_pt: &mut Point3, max_pt: &mut Point3, p: Point3) {
    min_pt.x = min_pt.x.min(p.x);
    min_pt.y = min_pt.y.min(p.y);
    min_pt.z = min_pt.z.min(p.z);
    max_pt.x = max_pt.x.max(p.x);
    max_pt.y = max_pt.y.max(p.y);
    max_pt.z = max_pt.z.max(p.z);
}
