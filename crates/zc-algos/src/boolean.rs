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

/// Parent face lineage entry for split boolean faces: `(source_face_id, original_tag, children)`.
pub type SplitFaceGroup = (FaceId, TopoTag, Vec<(FaceId, TopoTag)>);

/// Mapping of input operand faces to output solid faces for TNP propagation (`F50`).
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct BooleanTnpMap {
    /// Unsplit surviving faces: `(source_face_id, result_face_id, preserved_tag)`.
    pub survivors: Vec<(FaceId, FaceId, TopoTag)>,
    /// Split parent faces: `(source_face_id, original_tag, [(child_face_id, split_tag), ...])`.
    pub split_children: Vec<SplitFaceGroup>,
    /// Input faces completely discarded by the boolean operation.
    pub removed: Vec<(FaceId, TopoTag)>,
}

impl BooleanTnpMap {
    /// Resolves an input `FaceId` to all resulting `FaceId`s (1 for survivor, N for split, 0 for removed).
    pub fn resolve_face(&self, source_face: FaceId) -> Vec<FaceId> {
        if let Some((_, res_id, _)) = self
            .survivors
            .iter()
            .find(|&&(src, _, _)| src == source_face)
        {
            return vec![*res_id];
        }
        if let Some((_, _, children)) = self
            .split_children
            .iter()
            .find(|&&(src, _, _)| src == source_face)
        {
            return children.iter().map(|&(cid, _)| cid).collect();
        }
        Vec::new()
    }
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
    /// TNP face lineage map (`F50`).
    pub tnp_map: BooleanTnpMap,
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
    source_face: FaceId,
    pts: Vec<Point3>,
    plane: Plane,
    tag: TopoTag,
    was_split: bool,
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
        let removed = faces_a
            .iter()
            .chain(faces_b.iter())
            .map(|f| (f.source_face, f.tag))
            .collect();
        return Ok(BooleanResult {
            solid: None,
            contact_points,
            contact_segments,
            tnp_map: BooleanTnpMap {
                removed,
                ..BooleanTnpMap::default()
            },
        });
    }

    // Assign deterministic TNP tags before sewing (`F50`):
    // unsplit survivors keep their original `TopoTag`; split fragments get `TopoRole::Split(i)`.
    let mut count_by_source: std::collections::HashMap<FaceId, usize> =
        std::collections::HashMap::new();
    for f in &kept_faces {
        *count_by_source.entry(f.source_face).or_insert(0) += 1;
    }
    let mut split_seq = 0u32;
    let mut output_tags: Vec<(FaceId, TopoTag, TopoTag, bool)> =
        Vec::with_capacity(kept_faces.len());
    for f in &mut kept_faces {
        let count = count_by_source.get(&f.source_face).copied().unwrap_or(0);
        let is_split = f.was_split || count > 1;
        let orig_tag = f.tag;
        if is_split {
            f.tag = TopoTag::new(feature_id, TopoRole::Split(split_seq));
            split_seq += 1;
        }
        output_tags.push((f.source_face, orig_tag, f.tag, is_split));
    }

    let (solid_id, sewn_face_ids) = sew_poly_faces(brep, feature_id, &kept_faces, tol);
    let mut tnp_map = BooleanTnpMap::default();
    let mut split_groups: std::collections::HashMap<FaceId, (TopoTag, Vec<(FaceId, TopoTag)>)> =
        std::collections::HashMap::new();
    for (res_fid, (src_fid, orig_tag, final_tag, is_split)) in
        sewn_face_ids.into_iter().zip(output_tags)
    {
        if is_split {
            let entry = split_groups
                .entry(src_fid)
                .or_insert_with(|| (orig_tag, Vec::new()));
            entry.1.push((res_fid, final_tag));
        } else {
            tnp_map.survivors.push((src_fid, res_fid, final_tag));
        }
    }
    for (src_fid, (orig_tag, children)) in split_groups {
        tnp_map.split_children.push((src_fid, orig_tag, children));
    }
    for f in faces_a.iter().chain(faces_b.iter()) {
        if !count_by_source.contains_key(&f.source_face) {
            tnp_map.removed.push((f.source_face, f.tag));
        }
    }

    Ok(BooleanResult {
        solid: Some(solid_id),
        contact_points,
        contact_segments,
        tnp_map,
    })
}

fn extract_poly_faces(brep: &Brep, solid_id: SolidId) -> Vec<PolyFace> {
    collect_solid_faces(brep, solid_id)
        .into_iter()
        .filter_map(|(fid, pts, _)| {
            let plane = Plane::from_polygon(&pts)?;
            let tag = brep.faces[fid.index() as usize].tag;
            Some(PolyFace {
                source_face: fid,
                pts,
                plane,
                tag,
                was_split: false,
            })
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
            let did_split = split.front.is_some() && split.back.is_some();
            if let Some(front) = split.front {
                if let Some(plane) = Plane::from_polygon(&front) {
                    next_work.push(PolyFace {
                        source_face: face.source_face,
                        pts: front,
                        plane,
                        tag: face.tag,
                        was_split: face.was_split || did_split,
                    });
                }
            }
            if let Some(back) = split.back {
                if let Some(plane) = Plane::from_polygon(&back) {
                    next_work.push(PolyFace {
                        source_face: face.source_face,
                        pts: back,
                        plane,
                        tag: face.tag,
                        was_split: face.was_split || did_split,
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

fn sew_poly_faces(
    brep: &mut Brep,
    feature_id: u64,
    faces: &[PolyFace],
    tol: f64,
) -> (SolidId, Vec<FaceId>) {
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

    for poly in faces.iter() {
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
            surface: FaceSurface::Planar,
            tag: poly.tag,
        });
        face_ids.push(face_id);
    }

    let shell_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids.clone(),
        closed: true,
    });

    let bbox = bbox_from_points(&all_pts)
        .unwrap_or_else(|| BBox3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 0.0, 0.0)));
    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![shell_id],
        bbox,
    });
    (solid_id, face_ids)
}
