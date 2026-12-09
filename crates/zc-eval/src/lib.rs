//! Evaluation graph and B-Rep tessellation for `zero-cube-core`.

use zc_math::Point3;
use zc_protocol::{CoreError, ErrorCode, MeshData};
use zc_topo::{Brep, Kernel, SolidId, TopoError};

/// Builds and tessellates a box primitive into GPU-ready triangles and edge lines.
pub fn evaluate_box(width: f64, height: f64, depth: f64) -> Result<MeshData, CoreError> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid_id = brep.make_box(&kernel, 1, width, height, depth).map_err(topo_to_core_err)?;
    tessellate_solid(&brep, solid_id)
}

/// Tessellates a planar-face solid into crisp per-face triangles and B-Rep edges.
pub fn tessellate_solid(brep: &Brep, solid_id: SolidId) -> Result<MeshData, CoreError> {
    let solid = brep.solids.get(solid_id.0).ok_or_else(|| CoreError {
        code: ErrorCode::KernelError,
        message: format!("solid {:?} not found in arena", solid_id),
    })?;

    let mut positions = Vec::with_capacity(solid.faces.len() * 4);
    let mut normals = Vec::with_capacity(solid.faces.len() * 4);
    let mut indices = Vec::with_capacity(solid.faces.len() * 6);

    for face_id in &solid.faces {
        let face = brep.faces.get(face_id.0).ok_or_else(|| CoreError {
            code: ErrorCode::KernelError,
            message: format!("face {:?} not found in arena", face_id),
        })?;

        let pts: [Point3; 4] = [
            get_point(brep, face.corners[0].0)?,
            get_point(brep, face.corners[1].0)?,
            get_point(brep, face.corners[2].0)?,
            get_point(brep, face.corners[3].0)?,
        ];
        let normal = compute_face_normal(pts[0], pts[1], pts[2]);

        let base = positions.len() as u32;
        for pt in pts {
            positions.push([pt.x as f32, pt.y as f32, pt.z as f32]);
            normals.push(normal);
        }
        indices.extend_from_slice(&[base, base + 1, base + 2, base, base + 2, base + 3]);
    }

    let mut edge_lines = Vec::with_capacity(brep.edges.len() * 2);
    for edge in &brep.edges {
        let p0 = get_point(brep, edge.start.0)?;
        let p1 = get_point(brep, edge.end.0)?;
        edge_lines.push([p0.x as f32, p0.y as f32, p0.z as f32]);
        edge_lines.push([p1.x as f32, p1.y as f32, p1.z as f32]);
    }

    Ok(MeshData {
        positions,
        normals,
        indices,
        edge_lines,
    })
}

fn get_point(brep: &Brep, idx: usize) -> Result<Point3, CoreError> {
    brep.vertices
        .get(idx)
        .map(|v| v.point)
        .ok_or_else(|| CoreError {
            code: ErrorCode::KernelError,
            message: format!("vertex index {} not found in arena", idx),
        })
}

fn compute_face_normal(a: Point3, b: Point3, c: Point3) -> [f32; 3] {
    let ux = b.x - a.x;
    let uy = b.y - a.y;
    let uz = b.z - a.z;
    let vx = c.x - a.x;
    let vy = c.y - a.y;
    let vz = c.z - a.z;
    let nx = uy * vz - uz * vy;
    let ny = uz * vx - ux * vz;
    let nz = ux * vy - uy * vx;
    let len = (nx * nx + ny * ny + nz * nz).sqrt();
    if len <= 1e-12 {
        return [0.0, 0.0, 1.0];
    }
    [(nx / len) as f32, (ny / len) as f32, (nz / len) as f32]
}

fn topo_to_core_err(err: TopoError) -> CoreError {
    CoreError {
        code: ErrorCode::InvalidGeometry,
        message: err.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tessellated_box_counts_match() {
        let mesh = match evaluate_box(10.0, 10.0, 10.0) {
            Ok(m) => m,
            Err(e) => {
                assert!(false, "unexpected error: {e}");
                return;
            }
        };
        assert_eq!(mesh.positions.len(), 24);
        assert_eq!(mesh.normals.len(), 24);
        assert_eq!(mesh.indices.len(), 36);
        assert_eq!(mesh.edge_lines.len(), 24);
    }
}
