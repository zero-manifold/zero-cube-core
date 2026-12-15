//! B-Rep Boolean operations (`Union`, `Cut`, `Intersect`) and 2D touch handling (`F48`).

use zc_math::{BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::ssi::{
    add_pv, bbox_from_points, bboxes_overlap, centroid, collect_solid_faces, intersect_solids_ssi,
    neg_v, point_in_polygon_3d, scale_v, sub_p, trim_polygon_by_plane, Plane, SsiSegment,
};
use crate::AlgosError;

/// Supported B-Rep boolean operations (`F48`).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BooleanOp {
    /// Solid union (`A ∪ B`).
    Union,
    /// Solid difference (`A \ B`).
    Cut,
    /// Solid intersection (`A ∩ B`).
    Intersect,
}

/// Output of [`boolean_brep`].
#[derive(Debug, Clone, PartialEq)]
pub struct BooleanResult {
    /// Resulting closed B-Rep solid, if non-empty in 3D volume.
    pub solid: Option<SolidId>,
    /// 2D/3D point contacts detected between operands.
    pub contact_points: Vec<Point3>,
    /// Trimmed SSI intersection segments between operands.
    pub contact_segments: Vec<SsiSegment>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum PointClass {
    In,
    Out,
    OnSame,
    OnOpposite,
}

#[derive(Debug, Clone)]
struct PolyFace {
    pts: Vec<Point3>,
    plane: Plane,
    tag: TopoTag,
}

/// Executes a B-Rep boolean operation (`Union`, `Cut`, `Intersect`) between `solid_a` and `solid_b` (`F48`).
pub fn boolean_brep(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    solid_a: SolidId,
    solid_b: SolidId,
    op: BooleanOp,
) -> Result<BooleanResult, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.xsect_tol_3d;
    let (contact_segments, contact_points) = intersect_solids_ssi(brep, solid_a, solid_b, tol);

    let faces_a = extract_poly_faces(brep, solid_a);
    let faces_b = extract_poly_faces(brep, solid_b);
    if faces_a.is_empty() || faces_b.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "boolean operands must be valid closed solids",
        ));
    }

    let split_a = split_faces_against(&faces_a, &faces_b, tol);
    let split_b = split_faces_against(&faces_b, &faces_a, tol);

    let mut kept_faces: Vec<PolyFace> = Vec::new();

    for f in split_a {
        let class = classify_face(&f, &faces_b, tol);
        let keep = matches!(
            (op, class),
            (BooleanOp::Union, PointClass::Out | PointClass::OnSame)
                | (BooleanOp::Cut, PointClass::Out | PointClass::OnOpposite)
                | (BooleanOp::Intersect, PointClass::In | PointClass::OnSame)
        );
        if keep {
            kept_faces.push(f);
        }
    }

    for mut f in split_b {
        let class = classify_face(&f, &faces_a, tol);
        let (keep, flip) = match (op, class) {
            (BooleanOp::Union, PointClass::Out) => (true, false),
            (BooleanOp::Cut, PointClass::In) => (true, true),
            (BooleanOp::Intersect, PointClass::In) => (true, false),
            _ => (false, false),
        };
        if keep {
            if flip {
                f.pts.reverse();
                f.plane.normal = neg_v(f.plane.normal);
            }
            kept_faces.push(f);
        }
    }

    if kept_faces.is_empty() {
        return Ok(BooleanResult {
            solid: None,
            contact_points,
            contact_segments,
        });
    }

    let solid_id = sew_poly_faces(brep, feature_id, &kept_faces, tol);
    Ok(BooleanResult {
        solid: Some(solid_id),
        contact_points,
        contact_segments,
    })
}

fn extract_poly_faces(brep: &Brep, solid_id: SolidId) -> Vec<PolyFace> {
    collect_solid_faces(brep, solid_id)
        .into_iter()
        .filter_map(|(fid, pts, _)| {
            let plane = Plane::from_polygon(&pts)?;
            let tag = brep.faces[fid.index() as usize].tag;
            Some(PolyFace { pts, plane, tag })
        })
        .collect()
}

fn split_faces_against(subjects: &[PolyFace], cutters: &[PolyFace], tol: f64) -> Vec<PolyFace> {
    let cutter_boxes: Vec<Option<BBox3>> =
        cutters.iter().map(|c| bbox_from_points(&c.pts)).collect();
    let mut work: Vec<PolyFace> = subjects.to_vec();

    for (cutter, cbox_opt) in cutters.iter().zip(cutter_boxes.iter()) {
        let Some(cbox) = *cbox_opt else {
            continue;
        };
        let mut next_work = Vec::with_capacity(work.len());
        for face in work {
            let Some(fbox) = bbox_from_points(&face.pts) else {
                continue;
            };
            if !bboxes_overlap(fbox, cbox, tol) {
                next_work.push(face);
                continue;
            }
            let split = trim_polygon_by_plane(&face.pts, cutter.plane, tol);
            if let Some(front) = split.front {
                if let Some(plane) = Plane::from_polygon(&front) {
                    next_work.push(PolyFace {
                        pts: front,
                        plane,
                        tag: face.tag,
                    });
                }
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
        work = next_work;
    }

    work
}

fn classify_face(face: &PolyFace, other_solid: &[PolyFace], tol: f64) -> PointClass {
    let pt = centroid(&face.pts);
    for other in other_solid {
        if other.plane.signed_distance(pt).abs() <= tol
            && point_in_polygon_3d(pt, &other.pts, other.plane.normal, tol)
        {
            return if face.plane.normal.dot(other.plane.normal) >= 0.0 {
                PointClass::OnSame
            } else {
                PointClass::OnOpposite
            };
        }
    }

    // Ray-casting along an asymmetric irrational direction to avoid hitting box edges/vertices.
    let ray_dir = Vec3::new(0.613_940_613_5, 0.517_281_931_1, 0.596_410_231_7)
        .normalized()
        .unwrap_or_else(|| Vec3::new(1.0, 0.0, 0.0));
    let mut hits = 0usize;
    for other in other_solid {
        let denom = other.plane.normal.dot(ray_dir);
        if denom.abs() <= 1e-10 {
            continue;
        }
        let t = sub_p(other.plane.origin, pt).dot(other.plane.normal) / denom;
        if t > tol {
            let hit = add_pv(pt, scale_v(ray_dir, t));
            if point_in_polygon_3d(hit, &other.pts, other.plane.normal, tol) {
                hits += 1;
            }
        }
    }
    if hits % 2 == 1 {
        PointClass::In
    } else {
        PointClass::Out
    }
}

fn sew_poly_faces(brep: &mut Brep, feature_id: u64, faces: &[PolyFace], tol: f64) -> SolidId {
    let mut vert_cache: Vec<(Point3, VertexId)> = Vec::new();
    let mut edge_cache: Vec<(VertexId, VertexId, EdgeId)> = Vec::new();
    let mut face_ids = Vec::with_capacity(faces.len());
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

    for (f_idx, poly) in faces.iter().enumerate() {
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
            tag: TopoTag::new(poly.tag.feature.0, TopoRole::Side(f_idx as u32)),
        });
        face_ids.push(face_id);
    }

    let shell_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids,
        closed: true,
    });

    let bbox = bbox_from_points(&all_pts)
        .unwrap_or_else(|| BBox3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)));
    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![shell_id],
        bbox,
    });
    solid_id
}
