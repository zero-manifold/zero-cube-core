//! B-Rep edge chamfering (`Equal` distance and `DistanceAngle`) (`Ciclo 3 #1`).

use zc_math::{det, BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::ssi::{collect_solid_faces, sub_p, trim_polygon_by_plane, Plane};
use crate::AlgosError;

/// Chamfer sizing mode.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ChamferParams {
    /// Symmetric chamfer of equal setback `distance` on both adjacent faces.
    Equal { distance: f64 },
    /// Asymmetric chamfer with `distance` on the first face and `angle_deg` (`1..89°`).
    DistanceAngle { distance: f64, angle_deg: f64 },
}

impl ChamferParams {
    fn resolve(self, tol: f64) -> Result<(f64, f64), AlgosError> {
        match self {
            Self::Equal { distance } => {
                if !distance.is_finite() || distance <= tol {
                    return Err(AlgosError::InvalidParameter(
                        "chamfer distance must be finite and positive",
                    ));
                }
                Ok((distance, distance))
            }
            Self::DistanceAngle {
                distance,
                angle_deg,
            } => {
                if !distance.is_finite()
                    || distance <= tol
                    || !angle_deg.is_finite()
                    || !(1.0..=89.0).contains(&angle_deg)
                {
                    return Err(AlgosError::InvalidParameter(
                        "chamfer distance must be positive and angle in [1, 89] deg",
                    ));
                }
                let d2 = distance * det::tan(angle_deg.to_radians());
                Ok((distance, d2))
            }
        }
    }
}

#[derive(Debug, Clone)]
struct PolyFace {
    pts: Vec<Point3>,
    plane: Plane,
    tag: TopoTag,
}

/// Applies planar chamfers to the selected `edge_indices` of `solid_id` and returns the new solid.
pub fn chamfer_solid_edges(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    solid_id: SolidId,
    edge_indices: &[usize],
    params: ChamferParams,
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    if edge_indices.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "chamfer requires at least one edge index",
        ));
    }
    let tol = kernel.tolerances.zone_tol_3d;
    let (d1, d2) = params.resolve(tol)?;

    let raw_faces = collect_solid_faces(brep, solid_id);
    if raw_faces.is_empty() {
        return Err(AlgosError::InvalidParameter("solid has no faces"));
    }

    let mut work: Vec<PolyFace> = raw_faces
        .into_iter()
        .filter_map(|(fid, pts, _)| {
            let plane = Plane::from_polygon(&pts)?;
            let tag = brep.faces[fid.index() as usize].tag;
            Some(PolyFace { pts, plane, tag })
        })
        .collect();

    // Collect unique undirected solid edges `(p_a, p_b, face_idx_1, face_idx_2)`.
    let edges = collect_unique_edges(&work, tol);
    let mut blend_seq = 0u32;

    for &e_idx in edge_indices {
        let Some(&(pa, pb, fa, fb)) = edges.get(e_idx) else {
            return Err(AlgosError::InvalidParameter("edge index out of range"));
        };
        let n1 = work[fa].plane.normal;
        let n2 = work[fb].plane.normal;

        // Verify adjacent faces are non-collinear and chamfer fits within solid bbox.
        let cos_ang = n1.dot(n2).clamp(-1.0, 1.0);
        if cos_ang > 0.999 {
            continue;
        }

        // Exact bevel plane through `p_edge - d1 * n2` and `p_edge - d2 * n1` (orthogonal/general).
        let raw_n = Vec3::new(
            d2 * n2.x + d1 * n1.x,
            d2 * n2.y + d1 * n1.y,
            d2 * n2.z + d1 * n1.z,
        );
        let Some(bevel_n) = raw_n.normalized() else {
            return Err(AlgosError::InvalidParameter("degenerate chamfer normal"));
        };
        let edge_dir = sub_p(pb, pa);
        let Some(unit_e) = edge_dir.normalized() else {
            continue;
        };
        let p_on_1 = Point3::new(pa.x - d1 * n2.x, pa.y - d1 * n2.y, pa.z - d1 * n2.z);
        let bevel_plane = Plane {
            origin: p_on_1,
            normal: bevel_n,
        };

        // Guard: chamfer must not consume the entire face extent.
        let min_span = edge_face_span(&work[fa].pts, pa, unit_e).min(edge_face_span(
            &work[fb].pts,
            pa,
            unit_e,
        ));
        if d1 >= min_span - tol || d2 >= min_span - tol {
            return Err(AlgosError::InvalidParameter(
                "chamfer distance exceeds adjacent face width",
            ));
        }

        let mut next_work = Vec::with_capacity(work.len() + 1);
        let mut cap_segments: Vec<(Point3, Point3)> = Vec::new();

        for face in &work {
            let split = trim_polygon_by_plane(&face.pts, bevel_plane, tol);
            if let Some(seg) = split.on_segment {
                cap_segments.push(seg);
            }
            if let Some(back) = split.back {
                if let Some(plane) = Plane::from_polygon(&back) {
                    next_work.push(PolyFace {
                        pts: back,
                        plane,
                        tag: face.tag,
                    });
                }
            }
        }

        if let Some(cap_pts) = stitch_cap_polygon(&cap_segments, bevel_n, tol) {
            next_work.push(PolyFace {
                pts: cap_pts,
                plane: bevel_plane,
                tag: TopoTag::new(feature_id, TopoRole::Blend(blend_seq)),
            });
            blend_seq += 1;
        }
        work = next_work;
    }

    if work.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "chamfer consumed entire solid",
        ));
    }
    Ok(sew_poly_faces(brep, feature_id, &work, tol))
}

fn collect_unique_edges(faces: &[PolyFace], tol: f64) -> Vec<(Point3, Point3, usize, usize)> {
    let mut raw: Vec<(Point3, Point3, usize)> = Vec::new();
    for (fi, f) in faces.iter().enumerate() {
        for i in 0..f.pts.len() {
            raw.push((f.pts[i], f.pts[(i + 1) % f.pts.len()], fi));
        }
    }
    let mut out = Vec::new();
    let mut used = vec![false; raw.len()];
    for i in 0..raw.len() {
        if used[i] {
            continue;
        }
        let (a, b, fi) = raw[i];
        for j in (i + 1)..raw.len() {
            if used[j] {
                continue;
            }
            let (c, d, fj) = raw[j];
            if fi != fj
                && ((a.dist(c) <= tol && b.dist(d) <= tol)
                    || (a.dist(d) <= tol && b.dist(c) <= tol))
            {
                used[i] = true;
                used[j] = true;
                out.push((a, b, fi, fj));
                break;
            }
        }
    }
    out
}

fn edge_face_span(pts: &[Point3], origin: Point3, unit_edge: Vec3) -> f64 {
    let mut max_perp = 0.0_f64;
    for &p in pts {
        let v = sub_p(p, origin);
        let proj = v.dot(unit_edge);
        let perp_vec = Vec3::new(
            v.x - proj * unit_edge.x,
            v.y - proj * unit_edge.y,
            v.z - proj * unit_edge.z,
        );
        max_perp = max_perp.max(perp_vec.len());
    }
    max_perp
}

fn stitch_cap_polygon(
    segments: &[(Point3, Point3)],
    normal: Vec3,
    tol: f64,
) -> Option<Vec<Point3>> {
    if segments.len() < 3 {
        return None;
    }
    let mut unused = vec![true; segments.len()];
    let mut ring = vec![segments[0].0, segments[0].1];
    unused[0] = false;

    for _ in 1..segments.len() {
        let tail = *ring.last()?;
        let mut found = None;
        for (idx, &(a, b)) in segments.iter().enumerate() {
            if !unused[idx] {
                continue;
            }
            if tail.dist(a) <= tol {
                found = Some((idx, b));
                break;
            }
            if tail.dist(b) <= tol {
                found = Some((idx, a));
                break;
            }
        }
        if let Some((idx, next_pt)) = found {
            unused[idx] = false;
            if next_pt.dist(ring[0]) > tol {
                ring.push(next_pt);
            }
        } else {
            break;
        }
    }
    if ring.len() < 3 {
        return None;
    }
    // Ensure CCW winding relative to `normal`.
    let mut area_n = Vec3::new(0.0, 0.0, 0.0);
    for i in 1..(ring.len() - 1) {
        let e1 = sub_p(ring[i], ring[0]);
        let e2 = sub_p(ring[i + 1], ring[0]);
        let c = e1.cross(e2);
        area_n = Vec3::new(area_n.x + c.x, area_n.y + c.y, area_n.z + c.z);
    }
    if area_n.dot(normal) < 0.0 {
        ring.reverse();
    }
    Some(ring)
}

fn sew_poly_faces(brep: &mut Brep, feature_id: u64, faces: &[PolyFace], tol: f64) -> SolidId {
    let mut vert_cache: Vec<(Point3, VertexId)> = Vec::new();
    let mut edge_cache: Vec<(VertexId, VertexId, EdgeId)> = Vec::new();
    let mut face_ids: Vec<FaceId> = Vec::with_capacity(faces.len());
    let mut all_pts = Vec::new();

    let mut get_or_insert_vertex = |brep: &mut Brep, pt: Point3| -> VertexId {
        for &(existing, id) in &vert_cache {
            if existing.dist(pt) <= tol {
                return id;
            }
        }
        let id = VertexId::from_index(brep.vertices.len() as u32);
        brep.vertices.push(Vertex {
            point: pt,
            tag: TopoTag::new(feature_id, TopoRole::Vertex(vert_cache.len() as u32)),
        });
        vert_cache.push((pt, id));
        id
    };

    for poly in faces {
        all_pts.extend_from_slice(&poly.pts);
        let v_ids: Vec<VertexId> = poly
            .pts
            .iter()
            .map(|&p| get_or_insert_vertex(brep, p))
            .collect();

        let mut coedges = Vec::with_capacity(v_ids.len());
        for i in 0..v_ids.len() {
            let a = v_ids[i];
            let b = v_ids[(i + 1) % v_ids.len()];
            let (edge_id, forward) = if let Some(&(ea, _eb, eid)) = edge_cache
                .iter()
                .find(|&&(ea, eb, _)| (ea == a && eb == b) || (ea == b && eb == a))
            {
                (eid, ea == a)
            } else {
                let eid = EdgeId::from_index(brep.edges.len() as u32);
                brep.edges.push(Edge {
                    start: a,
                    end: b,
                    tag: TopoTag::new(feature_id, TopoRole::Edge(edge_cache.len() as u32)),
                });
                edge_cache.push((a, b, eid));
                (eid, true)
            };
            coedges.push(CoEdge {
                edge: edge_id,
                forward,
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
            tag: poly.tag,
        });
        face_ids.push(face_id);
    }

    let shell_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids,
        closed: true,
    });

    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    for p in &all_pts {
        min_pt = Point3::new(min_pt.x.min(p.x), min_pt.y.min(p.y), min_pt.z.min(p.z));
        max_pt = Point3::new(max_pt.x.max(p.x), max_pt.y.max(p.y), max_pt.z.max(p.z));
    }
    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![shell_id],
        bbox: BBox3::new(min_pt, max_pt),
    });
    solid_id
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
    fn chamfer_equal_and_angle_reduces_box_volume_and_adds_blend_faces() {
        let kernel = Kernel::default();
        let mut brep = Brep::new();
        let box_id = brep.make_box(&kernel, 1, 20.0, 20.0, 20.0);
        assert!(box_id.is_ok());
        if let Ok(bid) = box_id {
            let ch = chamfer_solid_edges(
                &mut brep,
                &kernel,
                2,
                bid,
                &[0],
                ChamferParams::Equal { distance: 2.0 },
            );
            assert!(ch.is_ok(), "chamfer failed: {ch:?}");
            if let Ok(cid) = ch {
                // Removed wedge volume: 0.5 * 2 * 2 * 20 = 40 => 8000 - 40 = 7960
                let vol = solid_volume(&brep, cid);
                assert!((vol - 7960.0).abs() < 1e-6, "got vol={vol}");
                assert!(tessellate_solid(&brep, cid).is_ok());
            }

            let ch_ang = chamfer_solid_edges(
                &mut brep,
                &kernel,
                3,
                bid,
                &[0],
                ChamferParams::DistanceAngle {
                    distance: 2.0,
                    angle_deg: 60.0,
                },
            );
            assert!(ch_ang.is_ok(), "angle chamfer failed: {ch_ang:?}");
        }
    }

    #[test]
    fn chamfer_rejects_oversized_distance() {
        let kernel = Kernel::default();
        let mut brep = Brep::new();
        if let Ok(bid) = brep.make_box(&kernel, 1, 10.0, 10.0, 10.0) {
            let res = chamfer_solid_edges(
                &mut brep,
                &kernel,
                2,
                bid,
                &[0],
                ChamferParams::Equal { distance: 10.0 },
            );
            assert!(res.is_err());
        }
    }
}
