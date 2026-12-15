//! B-Rep wall shelling / hollowing (`Ciclo 3 #3`).

use zc_math::{BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::boolean::{boolean_brep, BooleanOp};
use crate::ssi::{
    add_pv, bbox_from_points, collect_solid_faces, scale_v, sub_p, trim_polygon_by_plane, Plane,
};
use crate::AlgosError;

/// Parameters for [`shell_solid`].
#[derive(Debug, Clone, PartialEq)]
pub struct ShellParams {
    /// Positive wall thickness (inward offset).
    pub thickness: f64,
    /// Indices of faces to open (remove) in the resulting shell.
    pub open_face_indices: Vec<usize>,
}

/// Hollows `solid_id` inward by `params.thickness`, opening `params.open_face_indices`.
pub fn shell_solid(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    solid_id: SolidId,
    params: &ShellParams,
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.zone_tol_3d;
    if !params.thickness.is_finite() || params.thickness <= tol {
        return Err(AlgosError::InvalidParameter(
            "shell thickness must be finite and positive",
        ));
    }

    let raw_faces = collect_solid_faces(brep, solid_id);
    if raw_faces.is_empty() {
        return Err(AlgosError::InvalidParameter("solid has no faces"));
    }

    let mut solid_bbox = BBox3::new(
        Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
        Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
    );
    let mut face_planes = Vec::with_capacity(raw_faces.len());
    for (fid, pts, _) in &raw_faces {
        if let Some(fb) = bbox_from_points(pts) {
            solid_bbox = BBox3::new(
                Point3::new(
                    solid_bbox.min.x.min(fb.min.x),
                    solid_bbox.min.y.min(fb.min.y),
                    solid_bbox.min.z.min(fb.min.z),
                ),
                Point3::new(
                    solid_bbox.max.x.max(fb.max.x),
                    solid_bbox.max.y.max(fb.max.y),
                    solid_bbox.max.z.max(fb.max.z),
                ),
            );
        }
        let plane = Plane::from_polygon(pts)
            .ok_or(AlgosError::InvalidParameter("degenerate face in solid"))?;
        let tag = brep
            .faces
            .get(fid.index() as usize)
            .map(|f| f.tag)
            .unwrap_or(TopoTag::new(feature_id, TopoRole::Side(0)));
        face_planes.push((plane, tag));
    }

    let dx = solid_bbox.max.x - solid_bbox.min.x;
    let dy = solid_bbox.max.y - solid_bbox.min.y;
    let dz = solid_bbox.max.z - solid_bbox.min.z;
    let min_dim = dx.min(dy).min(dz);
    if 2.0 * params.thickness >= min_dim - tol {
        return Err(AlgosError::InvalidParameter(
            "shell thickness exceeds half of minimum solid dimension",
        ));
    }

    for &idx in &params.open_face_indices {
        if idx >= face_planes.len() {
            return Err(AlgosError::InvalidParameter("open face index out of range"));
        }
    }

    // Build shifted half-space planes for the inner cavity solid.
    let mut clip_planes = Vec::with_capacity(face_planes.len());
    for (idx, (plane, tag)) in face_planes.iter().enumerate() {
        let is_open = params.open_face_indices.contains(&idx);
        let shift = if is_open {
            params.thickness * 0.5
        } else {
            -params.thickness
        };
        let shifted_origin = add_pv(plane.origin, scale_v(plane.normal, shift));
        clip_planes.push((
            Plane {
                origin: shifted_origin,
                normal: plane.normal,
            },
            *tag,
        ));
    }

    let cavity_faces =
        build_halfspace_polyhedron(&solid_bbox, params.thickness, &clip_planes, tol)?;
    if cavity_faces.len() < 4 {
        return Err(AlgosError::InvalidParameter(
            "shell thickness leaves no valid inner cavity",
        ));
    }

    if params.open_face_indices.is_empty() {
        let mut outer_faces = Vec::with_capacity(raw_faces.len());
        for (i, (_, pts, _)) in raw_faces.into_iter().enumerate() {
            let (_, tag) = face_planes[i];
            outer_faces.push((pts, tag));
        }
        let inner_faces: Vec<(Vec<Point3>, TopoTag)> = cavity_faces
            .into_iter()
            .enumerate()
            .map(|(i, (mut pts, _, _))| {
                pts.reverse();
                let tag = TopoTag::new(feature_id, TopoRole::Side(i as u32 + 1000));
                (pts, tag)
            })
            .collect();
        return Ok(insert_two_shell_solid(
            brep,
            feature_id,
            &outer_faces,
            &inner_faces,
        ));
    }

    let inner_items: Vec<(Vec<Point3>, TopoTag)> = cavity_faces
        .into_iter()
        .map(|(pts, _, tag)| (pts, tag))
        .collect();
    let inner_solid = insert_single_shell_solid(brep, feature_id + 1, &inner_items);
    let res = boolean_brep(
        brep,
        kernel,
        feature_id,
        solid_id,
        inner_solid,
        BooleanOp::Cut,
    )?;
    res.solid.ok_or(AlgosError::InvalidParameter(
        "shell boolean cut produced empty solid",
    ))
}

fn build_halfspace_polyhedron(
    bbox: &BBox3,
    margin: f64,
    planes: &[(Plane, TopoTag)],
    tol: f64,
) -> Result<Vec<(Vec<Point3>, Plane, TopoTag)>, AlgosError> {
    let pad = margin + 10.0;
    let extent = (bbox.max.x - bbox.min.x)
        .max(bbox.max.y - bbox.min.y)
        .max(bbox.max.z - bbox.min.z)
        + pad * 2.0;

    let mut result = Vec::new();
    for (i, (plane, tag)) in planes.iter().enumerate() {
        let mut poly = make_plane_quad(*plane, extent)?;
        for (j, (clip_p, _)) in planes.iter().enumerate() {
            if i == j {
                continue;
            }
            poly = trim_polygon_by_plane(&poly, *clip_p, tol)
                .back
                .unwrap_or_default();
            if poly.len() < 3 {
                break;
            }
        }
        if poly.len() >= 3 && polygon_area(&poly) > tol * tol {
            result.push((poly, *plane, *tag));
        }
    }
    Ok(result)
}

fn make_plane_quad(plane: Plane, half_size: f64) -> Result<Vec<Point3>, AlgosError> {
    let n = plane.normal;
    let ref_axis = if n.x.abs() < 0.8 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = n
        .cross(ref_axis)
        .normalized()
        .ok_or(AlgosError::InvalidParameter("degenerate plane normal"))?;
    let v = n
        .cross(u)
        .normalized()
        .ok_or(AlgosError::InvalidParameter("degenerate plane normal"))?;
    let c = plane.origin;
    Ok(vec![
        add_pv(c, add_vv(scale_v(u, -half_size), scale_v(v, -half_size))),
        add_pv(c, add_vv(scale_v(u, half_size), scale_v(v, -half_size))),
        add_pv(c, add_vv(scale_v(u, half_size), scale_v(v, half_size))),
        add_pv(c, add_vv(scale_v(u, -half_size), scale_v(v, half_size))),
    ])
}

fn add_vv(a: Vec3, b: Vec3) -> Vec3 {
    Vec3::new(a.x + b.x, a.y + b.y, a.z + b.z)
}

fn polygon_area(pts: &[Point3]) -> f64 {
    if pts.len() < 3 {
        return 0.0;
    }
    let p0 = pts[0];
    let mut sum = Vec3::new(0.0, 0.0, 0.0);
    for i in 1..pts.len() - 1 {
        let a = sub_p(pts[i], p0);
        let b = sub_p(pts[i + 1], p0);
        let c = a.cross(b);
        sum = add_vv(sum, c);
    }
    0.5 * sum.len()
}

fn compute_bbox(faces: &[(Vec<Point3>, TopoTag)]) -> BBox3 {
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for (pts, _) in faces {
        for p in pts {
            min_pt = Point3::new(min_pt.x.min(p.x), min_pt.y.min(p.y), min_pt.z.min(p.z));
            max_pt = Point3::new(max_pt.x.max(p.x), max_pt.y.max(p.y), max_pt.z.max(p.z));
        }
    }
    BBox3::new(min_pt, max_pt)
}

fn insert_single_shell_solid(
    brep: &mut Brep,
    feature_id: u64,
    faces: &[(Vec<Point3>, TopoTag)],
) -> SolidId {
    let shell_id = append_shell_faces(brep, feature_id, faces);
    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![shell_id],
        bbox: compute_bbox(faces),
    });
    solid_id
}

fn insert_two_shell_solid(
    brep: &mut Brep,
    feature_id: u64,
    outer: &[(Vec<Point3>, TopoTag)],
    inner: &[(Vec<Point3>, TopoTag)],
) -> SolidId {
    let outer_shell = append_shell_faces(brep, feature_id, outer);
    let inner_shell = append_shell_faces(brep, feature_id + 1, inner);
    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![outer_shell, inner_shell],
        bbox: compute_bbox(outer),
    });
    solid_id
}

fn append_shell_faces(
    brep: &mut Brep,
    feature_id: u64,
    faces: &[(Vec<Point3>, TopoTag)],
) -> ShellId {
    let mut face_ids = Vec::with_capacity(faces.len());
    let mut edge_ord = 0_u32;
    for (pts, tag) in faces {
        if pts.len() < 3 {
            continue;
        }
        let mut v_ids = Vec::with_capacity(pts.len());
        for &pt in pts {
            let vid = VertexId::from_index(brep.vertices.len() as u32);
            brep.vertices.push(Vertex {
                point: pt,
                tag: *tag,
            });
            v_ids.push(vid);
        }

        let mut coedges = Vec::with_capacity(pts.len());
        for i in 0..pts.len() {
            let v0 = v_ids[i];
            let v1 = v_ids[(i + 1) % pts.len()];
            let eid = EdgeId::from_index(brep.edges.len() as u32);
            brep.edges.push(Edge {
                start: v0,
                end: v1,
                tag: TopoTag::new(feature_id, TopoRole::Edge(edge_ord)),
            });
            edge_ord += 1;
            coedges.push(CoEdge {
                edge: eid,
                forward: true,
            });
        }

        let loop_id = LoopId::from_index(brep.loops.len() as u32);
        brep.loops.push(Loop {
            coedges,
            vertices: v_ids,
        });

        let face_id = FaceId::from_index(brep.faces.len() as u32);
        brep.faces.push(Face {
            outer_loop: loop_id,
            inner_loops: Vec::new(),
            surface: FaceSurface::Planar,
            tag: *tag,
        });
        face_ids.push(face_id);
    }

    let shell_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids,
        closed: true,
    });
    shell_id
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::tessellate_solid;

    fn solid_volume(brep: &Brep, solid_id: SolidId) -> f64 {
        let mut signed_vol_6 = 0.0_f64;
        for &sh_id in &brep.solids[solid_id.index() as usize].shells {
            for &fid in &brep.shells[sh_id.index() as usize].faces {
                let lp = &brep.loops[brep.faces[fid.index() as usize].outer_loop.index() as usize];
                let p0 = brep.vertices[lp.vertices[0].index() as usize].point;
                let v0 = Vec3::new(p0.x, p0.y, p0.z);
                for i in 1..(lp.vertices.len() - 1) {
                    let p1 = brep.vertices[lp.vertices[i].index() as usize].point;
                    let p2 = brep.vertices[lp.vertices[i + 1].index() as usize].point;
                    let v1 = Vec3::new(p1.x, p1.y, p1.z);
                    let v2 = Vec3::new(p2.x, p2.y, p2.z);
                    signed_vol_6 += v0.dot(v1.cross(v2));
                }
            }
        }
        signed_vol_6.abs() / 6.0
    }

    #[test]
    fn shell_box_with_open_top_face_reduces_volume_accurately() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let solid = brep.make_box(&kernel, 1, 20.0, 10.0, 10.0).ok();
        assert!(solid.is_some());
        if let Some(sid) = solid {
            // In make_box, face 1 is +Z top face.
            let shelled = shell_solid(
                &mut brep,
                &kernel,
                2,
                sid,
                &ShellParams {
                    thickness: 1.5,
                    open_face_indices: vec![1],
                },
            );
            assert!(shelled.is_ok(), "shell failed: {shelled:?}");
            if let Ok(sh_id) = shelled {
                assert!(tessellate_solid(&brep, sh_id).is_ok());
                let vol = solid_volume(&brep, sh_id);
                // Outer 20*10*10 = 2000; inner (20-3)*(10-3)*(10-1.5) = 17*7*8.5 = 1011.5; shell = 988.5
                assert!((vol - 988.5).abs() < 1e-3, "expected 988.5, got {vol}");
            }
        }
    }

    #[test]
    fn shell_closed_box_creates_two_shells_and_reduces_volume() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let solid = brep.make_box(&kernel, 1, 10.0, 10.0, 10.0).ok();
        assert!(solid.is_some());
        if let Some(sid) = solid {
            let shelled = shell_solid(
                &mut brep,
                &kernel,
                2,
                sid,
                &ShellParams {
                    thickness: 1.0,
                    open_face_indices: Vec::new(),
                },
            );
            assert!(shelled.is_ok(), "closed shell failed: {shelled:?}");
            if let Ok(sh_id) = shelled {
                assert_eq!(brep.solids[sh_id.index() as usize].shells.len(), 2);
                assert!(tessellate_solid(&brep, sh_id).is_ok());
                let vol = solid_volume(&brep, sh_id);
                // 10^3 - 8^3 = 1000 - 512 = 488
                assert!((vol - 488.0).abs() < 1e-3, "expected 488.0, got {vol}");
            }
        }
    }

    #[test]
    fn shell_rejects_oversized_thickness_on_thin_post() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let solid = brep.make_box(&kernel, 1, 2.0, 2.0, 20.0).ok();
        assert!(solid.is_some());
        if let Some(sid) = solid {
            let res = shell_solid(
                &mut brep,
                &kernel,
                2,
                sid,
                &ShellParams {
                    thickness: 1.0,
                    open_face_indices: vec![1],
                },
            );
            assert!(matches!(res, Err(AlgosError::InvalidParameter(_))));
        }
    }
}
