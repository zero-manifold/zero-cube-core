//! Differential Oracle Suite (`F49`) & Boolean TNP verification (`F50`).
//! Computes exact B-Rep solid volume, surface area, bounding box, and topological integrity
//! to validate Boolean results against analytic/OCCT references within `1e-7`.

use zc_math::{BBox3, Point3, Vec3};
use zc_topo::{Brep, SolidId};

pub const ORACLE_TOL: f64 = 1e-7;

/// Integrated geometric & topological properties of a B-Rep solid.
#[derive(Debug, Clone, PartialEq)]
pub struct SolidProperties {
    pub volume: f64,
    pub surface_area: f64,
    pub bbox: BBox3,
    pub face_count: usize,
    pub edge_count: usize,
    pub vertex_count: usize,
}

/// Verifies that every shell, face, loop, coedge, edge, and vertex in `solid_id` is in-bounds
/// and free of dangling references.
pub fn check_brep_integrity(brep: &Brep, solid_id: SolidId) -> Result<(), String> {
    let solid = brep
        .solids
        .get(solid_id.index() as usize)
        .ok_or_else(|| format!("solid {solid_id:?} out of bounds"))?;
    if solid.shells.is_empty() {
        return Err("solid has no shells".to_string());
    }
    for &sh_id in &solid.shells {
        let shell = brep
            .shells
            .get(sh_id.index() as usize)
            .ok_or_else(|| format!("shell {sh_id:?} out of bounds"))?;
        if shell.faces.is_empty() {
            return Err(format!("shell {sh_id:?} has no faces"));
        }
        for &fid in &shell.faces {
            let face = brep
                .faces
                .get(fid.index() as usize)
                .ok_or_else(|| format!("face {fid:?} out of bounds"))?;
            let lp = brep
                .loops
                .get(face.outer_loop.index() as usize)
                .ok_or_else(|| format!("loop {:?} out of bounds", face.outer_loop))?;
            if lp.vertices.len() < 3 {
                return Err(format!("face {fid:?} has fewer than 3 vertices"));
            }
            for &vid in &lp.vertices {
                if brep.vertices.get(vid.index() as usize).is_none() {
                    return Err(format!("face {fid:?} references dangling vertex {vid:?}"));
                }
            }
            for ce in &lp.coedges {
                let edge = brep
                    .edges
                    .get(ce.edge.index() as usize)
                    .ok_or_else(|| format!("coedge references dangling edge {:?}", ce.edge))?;
                if brep.vertices.get(edge.start.index() as usize).is_none()
                    || brep.vertices.get(edge.end.index() as usize).is_none()
                {
                    return Err(format!("edge {:?} references dangling vertex", ce.edge));
                }
            }
        }
    }
    Ok(())
}

/// Computes exact volume (divergence theorem), surface area, bbox, and entity counts for `solid_id`.
pub fn compute_solid_properties(brep: &Brep, solid_id: SolidId) -> Result<SolidProperties, String> {
    check_brep_integrity(brep, solid_id)?;
    let solid = &brep.solids[solid_id.index() as usize];

    let mut signed_vol_6 = 0.0_f64;
    let mut area_2 = 0.0_f64;
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);

    let mut face_count = 0usize;
    let mut edge_set = std::collections::HashSet::new();
    let mut vert_set = std::collections::HashSet::new();

    for &sh_id in &solid.shells {
        let shell = &brep.shells[sh_id.index() as usize];
        for &fid in &shell.faces {
            face_count += 1;
            let face = &brep.faces[fid.index() as usize];
            let lp = &brep.loops[face.outer_loop.index() as usize];
            for ce in &lp.coedges {
                edge_set.insert(ce.edge);
            }
            let pts: Vec<Point3> = lp
                .vertices
                .iter()
                .map(|vid| {
                    vert_set.insert(*vid);
                    let p = brep.vertices[vid.index() as usize].point;
                    min_pt = Point3::new(min_pt.x.min(p.x), min_pt.y.min(p.y), min_pt.z.min(p.z));
                    max_pt = Point3::new(max_pt.x.max(p.x), max_pt.y.max(p.y), max_pt.z.max(p.z));
                    p
                })
                .collect();

            let p0 = pts[0];
            for i in 1..(pts.len() - 1) {
                let p1 = pts[i];
                let p2 = pts[i + 1];
                let v0 = Vec3::new(p0.x, p0.y, p0.z);
                let v1 = Vec3::new(p1.x, p1.y, p1.z);
                let v2 = Vec3::new(p2.x, p2.y, p2.z);

                let e1 = Vec3::new(p1.x - p0.x, p1.y - p0.y, p1.z - p0.z);
                let e2 = Vec3::new(p2.x - p0.x, p2.y - p0.y, p2.z - p0.z);
                let cross = e1.cross(e2);
                area_2 += cross.len();
                signed_vol_6 += v0.dot(v1.cross(v2));
            }
        }
    }

    Ok(SolidProperties {
        volume: signed_vol_6.abs() / 6.0,
        surface_area: area_2 * 0.5,
        bbox: BBox3::new(min_pt, max_pt),
        face_count,
        edge_count: edge_set.len(),
        vertex_count: vert_set.len(),
    })
}

/// Compares `props` against expected analytic/OCCT reference values within [`ORACLE_TOL`].
pub fn assert_oracle_match(
    name: &str,
    props: &SolidProperties,
    expected_volume: f64,
    expected_area: f64,
    expected_bbox: BBox3,
) -> Result<(), String> {
    if (props.volume - expected_volume).abs() > ORACLE_TOL * expected_volume.max(1.0) {
        return Err(format!(
            "[{name}] volume mismatch: got {}, expected {expected_volume}",
            props.volume
        ));
    }
    if (props.surface_area - expected_area).abs() > ORACLE_TOL * expected_area.max(1.0) {
        return Err(format!(
            "[{name}] surface_area mismatch: got {}, expected {expected_area}",
            props.surface_area
        ));
    }
    let bbox_err = props
        .bbox
        .min
        .dist(expected_bbox.min)
        .max(props.bbox.max.dist(expected_bbox.max));
    if bbox_err > ORACLE_TOL {
        return Err(format!(
            "[{name}] bbox mismatch (err={bbox_err}): got {:?}, expected {:?}",
            props.bbox, expected_bbox
        ));
    }
    Ok(())
}
