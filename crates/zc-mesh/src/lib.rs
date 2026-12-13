//! Whole-body mesh operations (`F48a`), cleanup (`F48b`), and STL/OBJ/3MF I/O. No TNP face naming.

pub mod cleanup;
pub mod io;

use thiserror::Error;
use zc_math::{BBox3, Point3, Vec3};
use zc_protocol::MeshData;

/// Errors produced by mesh operations or file parsers.
#[derive(Debug, Clone, Error, PartialEq, Eq)]
pub enum MeshError {
    /// Invalid mesh topology or empty body.
    #[error("invalid mesh: {0}")]
    InvalidMesh(&'static str),
    /// Invalid input file format.
    #[error("invalid mesh format: {0}")]
    InvalidFormat(&'static str),
    /// Invalid transform or pattern parameter.
    #[error("invalid parameter: {0}")]
    InvalidParameter(&'static str),
}

/// Triangle-mesh body without topological face naming (`F48a`).
#[derive(Debug, Clone, PartialEq)]
pub struct MeshBody {
    /// Vertex positions in double precision.
    pub vertices: Vec<Point3>,
    /// Triangle index triplets.
    pub triangles: Vec<[u32; 3]>,
}

impl MeshBody {
    /// Creates a new [`MeshBody`].
    #[must_use]
    pub fn new(vertices: Vec<Point3>, triangles: Vec<[u32; 3]>) -> Self {
        Self {
            vertices,
            triangles,
        }
    }

    /// Translates all vertices by `delta`.
    pub fn translate(&mut self, delta: Vec3) {
        for v in &mut self.vertices {
            v.x += delta.x;
            v.y += delta.y;
            v.z += delta.z;
        }
    }

    /// Scales all vertices by `(sx, sy, sz)` around the origin, flipping winding if determinant < 0.
    pub fn scale(&mut self, sx: f64, sy: f64, sz: f64) -> Result<(), MeshError> {
        if ![sx, sy, sz]
            .iter()
            .all(|s| s.is_finite() && s.abs() > 1e-12)
        {
            return Err(MeshError::InvalidParameter(
                "scale factors must be finite and non-zero",
            ));
        }
        for v in &mut self.vertices {
            v.x *= sx;
            v.y *= sy;
            v.z *= sz;
        }
        if sx * sy * sz < 0.0 {
            for tri in &mut self.triangles {
                tri.swap(1, 2);
            }
        }
        Ok(())
    }

    /// Mirrors the mesh across a plane defined by `(origin, normal)`, reversing triangle winding.
    pub fn mirror(&mut self, plane_origin: Point3, plane_normal: Vec3) -> Result<(), MeshError> {
        let n = plane_normal
            .normalized()
            .ok_or(MeshError::InvalidParameter(
                "mirror plane normal cannot be zero",
            ))?;
        for v in &mut self.vertices {
            let d = (v.x - plane_origin.x) * n.x
                + (v.y - plane_origin.y) * n.y
                + (v.z - plane_origin.z) * n.z;
            v.x -= 2.0 * d * n.x;
            v.y -= 2.0 * d * n.y;
            v.z -= 2.0 * d * n.z;
        }
        for tri in &mut self.triangles {
            tri.swap(1, 2);
        }
        Ok(())
    }

    /// Rotates all vertices around `(axis_origin, axis_dir)` by `angle_rad` (Rodrigues formula).
    pub fn rotate_axis(
        &mut self,
        axis_origin: Point3,
        axis_dir: Vec3,
        angle_rad: f64,
    ) -> Result<(), MeshError> {
        if !angle_rad.is_finite() {
            return Err(MeshError::InvalidParameter("rotation angle must be finite"));
        }
        let k = axis_dir
            .normalized()
            .ok_or(MeshError::InvalidParameter("rotation axis cannot be zero"))?;
        let cos_a = angle_rad.cos();
        let sin_a = angle_rad.sin();

        for v in &mut self.vertices {
            let p = Vec3::new(
                v.x - axis_origin.x,
                v.y - axis_origin.y,
                v.z - axis_origin.z,
            );
            let k_cross_p = k.cross(p);
            let k_dot_p = k.dot(p);
            let r = Vec3::new(
                p.x * cos_a + k_cross_p.x * sin_a + k.x * k_dot_p * (1.0 - cos_a),
                p.y * cos_a + k_cross_p.y * sin_a + k.y * k_dot_p * (1.0 - cos_a),
                p.z * cos_a + k_cross_p.z * sin_a + k.z * k_dot_p * (1.0 - cos_a),
            );
            v.x = axis_origin.x + r.x;
            v.y = axis_origin.y + r.y;
            v.z = axis_origin.z + r.z;
        }
        Ok(())
    }

    /// Applies an affine 4x4 row-major matrix to all vertices.
    pub fn transform_matrix(&mut self, m: &[[f64; 4]; 4]) {
        for v in &mut self.vertices {
            let x = m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z + m[0][3];
            let y = m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z + m[1][3];
            let z = m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z + m[2][3];
            *v = Point3::new(x, y, z);
        }
    }

    /// Generates `count` linearly patterned instances along `dir` spaced by `spacing`.
    pub fn linear_pattern(
        &self,
        dir: Vec3,
        spacing: f64,
        count: usize,
    ) -> Result<Vec<MeshBody>, MeshError> {
        if count == 0 || !spacing.is_finite() {
            return Err(MeshError::InvalidParameter(
                "invalid linear pattern parameters",
            ));
        }
        let unit = dir.normalized().ok_or(MeshError::InvalidParameter(
            "pattern direction cannot be zero",
        ))?;
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            let mut copy = self.clone();
            let dist = spacing * i as f64;
            copy.translate(Vec3::new(unit.x * dist, unit.y * dist, unit.z * dist));
            out.push(copy);
        }
        Ok(out)
    }

    /// Generates `count` circularly patterned instances around `(axis_origin, axis_dir)` over `total_angle_rad`.
    pub fn circular_pattern(
        &self,
        axis_origin: Point3,
        axis_dir: Vec3,
        total_angle_rad: f64,
        count: usize,
    ) -> Result<Vec<MeshBody>, MeshError> {
        if count == 0 || !total_angle_rad.is_finite() {
            return Err(MeshError::InvalidParameter(
                "invalid circular pattern parameters",
            ));
        }
        let step = if count > 1 {
            total_angle_rad / count as f64
        } else {
            0.0
        };
        let mut out = Vec::with_capacity(count);
        for i in 0..count {
            let mut copy = self.clone();
            copy.rotate_axis(axis_origin, axis_dir, step * i as f64)?;
            out.push(copy);
        }
        Ok(out)
    }

    /// Computes the axis-aligned bounding box of the mesh.
    #[must_use]
    pub fn bbox(&self) -> Option<BBox3> {
        let first = *self.vertices.first()?;
        let mut min = first;
        let mut max = first;
        for &p in &self.vertices[1..] {
            min.x = min.x.min(p.x);
            min.y = min.y.min(p.y);
            min.z = min.z.min(p.z);
            max.x = max.x.max(p.x);
            max.y = max.y.max(p.y);
            max.z = max.z.max(p.z);
        }
        Some(BBox3::new(min, max))
    }

    /// Computes signed enclosed volume using divergence theorem.
    #[must_use]
    pub fn signed_volume(&self) -> f64 {
        let mut sum = 0.0;
        for &[ia, ib, ic] in &self.triangles {
            let a = self.vertices[ia as usize];
            let b = self.vertices[ib as usize];
            let c = self.vertices[ic as usize];
            let va = Vec3::new(a.x, a.y, a.z);
            let vb = Vec3::new(b.x, b.y, b.z);
            let vc = Vec3::new(c.x, c.y, c.z);
            sum += va.dot(vb.cross(vc));
        }
        sum / 6.0
    }

    /// Computes positive enclosed volume.
    #[must_use]
    pub fn volume(&self) -> f64 {
        self.signed_volume().abs()
    }

    /// Converts this mesh into GPU-ready [`MeshData`] with flat face normals.
    #[must_use]
    pub fn to_mesh_data(&self) -> MeshData {
        let mut positions = Vec::with_capacity(self.triangles.len() * 3);
        let mut normals = Vec::with_capacity(self.triangles.len() * 3);
        let mut indices = Vec::with_capacity(self.triangles.len() * 3);
        let mut edge_lines = Vec::with_capacity(self.triangles.len() * 6);

        for &[ia, ib, ic] in &self.triangles {
            let a = self.vertices[ia as usize];
            let b = self.vertices[ib as usize];
            let c = self.vertices[ic as usize];
            let n = triangle_normal(a, b, c);
            let n3 = [n.x as f32, n.y as f32, n.z as f32];
            let pa = [a.x as f32, a.y as f32, a.z as f32];
            let pb = [b.x as f32, b.y as f32, b.z as f32];
            let pc = [c.x as f32, c.y as f32, c.z as f32];

            let base = positions.len() as u32;
            positions.extend_from_slice(&[pa, pb, pc]);
            normals.extend_from_slice(&[n3, n3, n3]);
            indices.extend_from_slice(&[base, base + 1, base + 2]);
            edge_lines.extend_from_slice(&[pa, pb, pb, pc, pc, pa]);
        }

        MeshData {
            positions,
            normals,
            indices,
            edge_lines,
        }
    }
}

pub(crate) fn triangle_normal(a: Point3, b: Point3, c: Point3) -> Vec3 {
    let ab = Vec3::new(b.x - a.x, b.y - a.y, b.z - a.z);
    let ac = Vec3::new(c.x - a.x, c.y - a.y, c.z - a.z);
    ab.cross(ac)
        .normalized()
        .unwrap_or_else(|| Vec3::new(0.0, 0.0, 1.0))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::{from_3mf, from_obj, from_stl, to_3mf, to_obj, to_stl_ascii, to_stl_binary};

    fn unit_cube_mesh() -> MeshBody {
        let vertices = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(0.0, 0.0, 1.0),
            Point3::new(1.0, 0.0, 1.0),
            Point3::new(1.0, 1.0, 1.0),
            Point3::new(0.0, 1.0, 1.0),
        ];
        let triangles = vec![
            [0, 2, 1],
            [0, 3, 2],
            [4, 5, 6],
            [4, 6, 7],
            [0, 1, 5],
            [0, 5, 4],
            [1, 2, 6],
            [1, 6, 5],
            [2, 3, 7],
            [2, 7, 6],
            [3, 0, 4],
            [3, 4, 7],
        ];
        MeshBody::new(vertices, triangles)
    }

    #[test]
    fn volume_transform_mirror_and_patterns() {
        let mut cube = unit_cube_mesh();
        assert!((cube.volume() - 1.0).abs() < 1e-9);
        assert!(cube.scale(2.0, 3.0, 4.0).is_ok());
        assert!((cube.volume() - 24.0).abs() < 1e-9);

        assert!(cube
            .mirror(Point3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 0.0, 0.0))
            .is_ok());
        assert!((cube.signed_volume() - 24.0).abs() < 1e-9);

        let lin = cube.linear_pattern(Vec3::new(1.0, 0.0, 0.0), 5.0, 3);
        assert!(lin.is_ok());
        if let Ok(items) = lin {
            assert_eq!(items.len(), 3);
        }

        let circ = cube.circular_pattern(
            Point3::new(0.0, 0.0, 0.0),
            Vec3::new(0.0, 0.0, 1.0),
            std::f64::consts::TAU,
            4,
        );
        assert!(circ.is_ok());
        if let Ok(items) = circ {
            assert_eq!(items.len(), 4);
        }
    }

    #[test]
    fn stl_obj_and_3mf_roundtrip() {
        let cube = unit_cube_mesh();

        let ascii = to_stl_ascii(&cube, "cube");
        let parsed_ascii = from_stl(ascii.as_bytes());
        assert!(parsed_ascii.is_ok());
        if let Ok(m) = parsed_ascii {
            assert_eq!(m.triangles.len(), 12);
            assert!((m.volume() - 1.0).abs() < 1e-5);
        }

        let bin = to_stl_binary(&cube);
        let parsed_bin = from_stl(&bin);
        assert!(parsed_bin.is_ok());
        if let Ok(m) = parsed_bin {
            assert_eq!(m.triangles.len(), 12);
        }

        let obj = to_obj(&cube);
        let parsed_obj = from_obj(&obj);
        assert!(parsed_obj.is_ok());
        if let Ok(m) = parsed_obj {
            assert_eq!(m.triangles.len(), 12);
        }

        let mf = to_3mf(&cube);
        let parsed_3mf = from_3mf(&mf);
        assert!(parsed_3mf.is_ok());
        if let Ok(m) = parsed_3mf {
            assert_eq!(m.triangles.len(), 12);
            assert!((m.volume() - 1.0).abs() < 1e-5);
        }
    }

    #[test]
    fn cleanup_weld_fill_reorient_decimate_and_smooth() {
        let mut cube = unit_cube_mesh();
        // STL ASCII produces unshared vertices (36 vertices); weld back to 8.
        let stl = to_stl_ascii(&cube, "cube");
        if let Ok(mut unshared) = from_stl(stl.as_bytes()) {
            assert_eq!(unshared.vertices.len(), 36);
            unshared.weld_vertices(1e-5);
            assert_eq!(unshared.vertices.len(), 8);

            // Flip one face and verify reorient fixes winding.
            unshared.triangles[0].swap(1, 2);
            unshared.reorient_normals();
            assert!((unshared.signed_volume() - 1.0).abs() < 1e-5);
        }

        // Remove 2 triangles (one face hole) and verify fill_holes closes it.
        cube.triangles.pop();
        cube.triangles.pop();
        let open_count = cube.triangles.len();
        cube.fill_holes();
        assert!(cube.triangles.len() > open_count);

        cube.smooth(2, 0.25);
        cube.decimate(8);
        assert!(cube.triangles.len() <= 10);
    }
}
