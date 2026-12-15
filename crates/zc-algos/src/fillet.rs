//! B-Rep constant-radius edge filleting (`Ciclo 3 #2`).

use zc_math::{det, BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::ssi::{collect_solid_faces, sub_p, trim_polygon_by_plane, Plane};
use crate::AlgosError;

/// Constant-radius fillet parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FilletParams {
    /// Blend radius in model units (`> tolerance`).
    pub radius: f64,
    /// Number of angular chord strips approximating the cylindrical blend (`>= 2`).
    pub segments: u32,
}

#[derive(Debug, Clone)]
struct PolyFace {
    pts: Vec<Point3>,
    plane: Plane,
    tag: TopoTag,
}

/// Applies constant-radius fillets to the selected `edge_indices` of `solid_id`.
pub fn fillet_solid_edges(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    solid_id: SolidId,
    edge_indices: &[usize],
    params: FilletParams,
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.zone_tol_3d;
    if edge_indices.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "fillet requires at least one edge index",
        ));
    }
    if !params.radius.is_finite() || params.radius <= tol {
        return Err(AlgosError::InvalidParameter(
            "fillet radius must be finite and positive",
        ));
    }
    let segs = params.segments.clamp(2, 32);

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

    let edges = collect_unique_edges(&work, tol);
    let mut blend_seq = 0u32;

    for &e_idx in edge_indices {
        let Some(&(pa, pb, fa, fb)) = edges.get(e_idx) else {
            return Err(AlgosError::InvalidParameter("edge index out of range"));
        };
        let n1 = work[fa].plane.normal;
        let n2 = work[fb].plane.normal;
        let cos_ang = n1.dot(n2).clamp(-1.0, 1.0);
        if cos_ang > 0.999 {
            continue;
        }
        let Some(unit_e) = sub_p(pb, pa).normalized() else {
            continue;
        };

        let r = params.radius;
        let min_span = edge_face_span(&work[fa].pts, pa, unit_e).min(edge_face_span(
            &work[fb].pts,
            pa,
            unit_e,
        ));
        if r >= min_span - tol {
            return Err(AlgosError::InvalidParameter(
                "fillet radius exceeds adjacent face width",
            ));
        }

        // Cylindrical fillet center `c = p_edge - r * (n1 + n2) / (1 + cos_ang)` for general angle.
        let denom = (1.0 + cos_ang).max(1e-6);
        let center_offset = r / denom;
        let center = Point3::new(
            pa.x - center_offset * (n1.x + n2.x),
            pa.y - center_offset * (n1.y + n2.y),
            pa.z - center_offset * (n1.z + n2.z),
        );

        let total_ang = det::acos(cos_ang);
        for k in 0..segs {
            let t = (k as f64 + 0.5) / (segs as f64);
            let ang = t * total_ang;
            // Slerp between n1 and n2
            let sin_tot = det::sin(total_ang).max(1e-9);
            let w1 = det::sin(total_ang - ang) / sin_tot;
            let w2 = det::sin(ang) / sin_tot;
            let raw_n = Vec3::new(
                w1 * n1.x + w2 * n2.x,
                w1 * n1.y + w2 * n2.y,
                w1 * n1.z + w2 * n2.z,
            );
            let Some(tan_n) = raw_n.normalized() else {
                continue;
            };
            let tan_pt = Point3::new(
                center.x + r * tan_n.x,
                center.y + r * tan_n.y,
                center.z + r * tan_n.z,
            );
            let tan_plane = Plane {
                origin: tan_pt,
                normal: tan_n,
            };

            let mut next_work = Vec::with_capacity(work.len() + 1);
            let mut cap_segments: Vec<(Point3, Point3)> = Vec::new();
            for face in &work {
                let split = trim_polygon_by_plane(&face.pts, tan_plane, tol);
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
            if let Some(cap_pts) = stitch_cap_polygon(&cap_segments, tan_n, tol) {
                next_work.push(PolyFace {
                    pts: cap_pts,
                    plane: tan_plane,
                    tag: TopoTag::new(feature_id, TopoRole::Blend(blend_seq)),
                });
                blend_seq += 1;
            }
            work = next_work;
        }
    }

    if work.is_empty() {
        return Err(AlgosError::InvalidParameter("fillet consumed entire solid"));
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
    fn fillet_approximates_spandrel_volume_and_tessellates() {
        let kernel = Kernel::default();
        let mut brep = Brep::new();
        if let Ok(bid) = brep.make_box(&kernel, 1, 40.0, 20.0, 10.0) {
            let r = 2.0_f64;
            let res = fillet_solid_edges(
                &mut brep,
                &kernel,
                2,
                bid,
                &[0],
                FilletParams {
                    radius: r,
                    segments: 12,
                },
            );
            assert!(res.is_ok(), "fillet failed: {res:?}");
            if let Ok(fid) = res {
                let vol = solid_volume(&brep, fid);
                // Box (8000) minus spandrel (1 - pi/4) * r^2 * L (where L = 40 or 20 depending on edge 0)
                assert!(vol < 8000.0 && vol > 7940.0, "unexpected vol={vol}");
                assert!(tessellate_solid(&brep, fid).is_ok());
            }
        }
    }

    #[test]
    fn fillet_rejects_oversized_radius() {
        let kernel = Kernel::default();
        let mut brep = Brep::new();
        if let Ok(bid) = brep.make_box(&kernel, 1, 10.0, 10.0, 10.0) {
            let res = fillet_solid_edges(
                &mut brep,
                &kernel,
                2,
                bid,
                &[0],
                FilletParams {
                    radius: 10.0,
                    segments: 8,
                },
            );
            assert!(res.is_err());
        }
    }
}
