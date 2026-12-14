//! Evaluation graph and B-Rep tessellation for `zero-cube-core`.

pub mod depsgraph;
pub mod fields;
mod pattern_mesh;
pub mod surface_eval;

pub use depsgraph::{Depsgraph, FeatureOp, NodeId};
pub use fields::{generate_field_lattice_mesh, FieldExpr, FieldPatternParams, MAX_FIELD_CELLS};
pub use surface_eval::{evaluate_surface_uv, SurfaceEval};

use zc_math::{Point3, DEFAULT_TOLERANCE};
use zc_mesh::MeshBody;
use zc_protocol::{CoreError, ErrorCode, MeshData};
use zc_topo::{Brep, FaceSurface, Kernel, SolidId, TopoError};

/// Unified evaluated body representation: exact B-Rep solid or non-parametric mesh body (`F48a`).
#[derive(Debug, Clone, PartialEq)]
pub enum Body {
    /// Exact topological B-Rep solid in the active [`Brep`] arena.
    BRep(SolidId),
    /// Triangle mesh body without face naming.
    Mesh(MeshBody),
}

/// Tessellates any [`Body`] (`BRep` or `Mesh`) into GPU-ready [`MeshData`] (`F48a`).
pub fn tessellate_body(brep: &Brep, body: &Body) -> Result<MeshData, CoreError> {
    match body {
        Body::BRep(solid_id) => tessellate_solid(brep, *solid_id),
        Body::Mesh(mesh) => Ok(mesh.to_mesh_data()),
    }
}

/// Builds and tessellates a box primitive into GPU-ready triangles and edge lines.
pub fn evaluate_box(width: f64, height: f64, depth: f64) -> Result<MeshData, CoreError> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid_id = brep
        .make_box(&kernel, 1, width, height, depth)
        .map_err(topo_to_core_err)?;
    tessellate_solid(&brep, solid_id)
}

/// Builds and tessellates a cylinder primitive into GPU-ready triangles and edge lines.
pub fn evaluate_cylinder(radius: f64, height: f64, segments: u32) -> Result<MeshData, CoreError> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid_id = brep
        .make_cylinder(&kernel, 1, radius, height, segments)
        .map_err(topo_to_core_err)?;
    tessellate_solid(&brep, solid_id)
}

/// Builds and tessellates a cone or frustum primitive into GPU-ready triangles and edge lines.
pub fn evaluate_cone(
    bottom_radius: f64,
    top_radius: f64,
    height: f64,
    segments: u32,
) -> Result<MeshData, CoreError> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid_id = brep
        .make_cone(&kernel, 1, bottom_radius, top_radius, height, segments)
        .map_err(topo_to_core_err)?;
    tessellate_solid(&brep, solid_id)
}

/// Builds and tessellates a sphere primitive into GPU-ready triangles and edge lines.
pub fn evaluate_sphere(radius: f64, rings: u32, sectors: u32) -> Result<MeshData, CoreError> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid_id = brep
        .make_sphere(&kernel, 1, radius, rings, sectors)
        .map_err(topo_to_core_err)?;
    tessellate_solid(&brep, solid_id)
}

/// Tessellates a planar-face solid into crisp per-face triangles and B-Rep edges.
pub fn tessellate_solid(brep: &Brep, solid_id: SolidId) -> Result<MeshData, CoreError> {
    let solid = brep
        .solids
        .get(solid_id.as_usize())
        .ok_or_else(|| CoreError {
            code: ErrorCode::KernelError,
            message: format!("solid {:?} not found in arena", solid_id),
        })?;

    let mut positions = Vec::new();
    let mut normals = Vec::new();
    let mut indices = Vec::new();

    for shell_id in &solid.shells {
        let shell = brep
            .shells
            .get(shell_id.as_usize())
            .ok_or_else(|| CoreError {
                code: ErrorCode::KernelError,
                message: format!("shell {:?} not found in arena", shell_id),
            })?;

        for face_id in &shell.faces {
            let face = brep
                .faces
                .get(face_id.as_usize())
                .ok_or_else(|| CoreError {
                    code: ErrorCode::KernelError,
                    message: format!("face {:?} not found in arena", face_id),
                })?;

            match face.surface {
                FaceSurface::Planar => {
                    let outer_loop =
                        brep.loops
                            .get(face.outer_loop.as_usize())
                            .ok_or_else(|| CoreError {
                                code: ErrorCode::KernelError,
                                message: format!("loop {:?} not found in arena", face.outer_loop),
                            })?;

                    if outer_loop.vertices.len() < 3 {
                        continue;
                    }

                    let pts: Vec<Point3> = outer_loop
                        .vertices
                        .iter()
                        .map(|vid| get_point(brep, vid.index() as usize))
                        .collect::<Result<Vec<_>, _>>()?;

                    let normal = compute_face_normal(pts[0], pts[1], pts[2]);
                    let base = positions.len() as u32;
                    for pt in &pts {
                        positions.push([pt.x as f32, pt.y as f32, pt.z as f32]);
                        normals.push(normal);
                    }
                    for i in 1..(pts.len() as u32 - 1) {
                        indices.extend_from_slice(&[base, base + i, base + i + 1]);
                    }
                }
                FaceSurface::Cylindrical {
                    z_min,
                    z_max,
                    radius,
                    segments,
                } => {
                    tessellate_cylinder_face(
                        z_min,
                        z_max,
                        radius,
                        segments,
                        &mut positions,
                        &mut normals,
                        &mut indices,
                    );
                }
                FaceSurface::Conical {
                    z_min,
                    z_max,
                    bottom_radius,
                    top_radius,
                    segments,
                } => {
                    tessellate_cone_face(
                        z_min,
                        z_max,
                        bottom_radius,
                        top_radius,
                        segments,
                        &mut positions,
                        &mut normals,
                        &mut indices,
                    );
                }
                FaceSurface::Spherical {
                    radius,
                    rings,
                    sectors,
                } => {
                    tessellate_sphere_face(
                        radius,
                        rings,
                        sectors,
                        &mut positions,
                        &mut normals,
                        &mut indices,
                    );
                }
                FaceSurface::Toroidal { .. } => {
                    surface_eval::tessellate_torus_face(
                        brep,
                        face.surface,
                        &mut positions,
                        &mut normals,
                        &mut indices,
                    );
                }
                FaceSurface::BSplinePatch {
                    surface_idx,
                    u_samples,
                    v_samples,
                } => {
                    surface_eval::tessellate_bspline_face(
                        brep,
                        surface_idx,
                        u_samples,
                        v_samples,
                        &mut positions,
                        &mut normals,
                        &mut indices,
                    );
                }
            }
        }
    }

    let mut edge_lines = Vec::with_capacity(brep.edges.len() * 2);
    for edge in &brep.edges {
        let p0 = get_point(brep, edge.start.as_usize())?;
        let p1 = get_point(brep, edge.end.as_usize())?;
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

fn tessellate_cylinder_face(
    z_min: f64,
    z_max: f64,
    radius: f64,
    segments: u32,
    positions: &mut Vec<[f32; 3]>,
    normals: &mut Vec<[f32; 3]>,
    indices: &mut Vec<u32>,
) {
    let base = positions.len() as u32;
    let z0 = z_min as f32;
    let z1 = z_max as f32;

    for i in 0..=segments {
        let idx = if i == segments { 0 } else { i };
        let theta = (idx as f64 / segments as f64) * std::f64::consts::TAU;
        let (sin_t, cos_t) = theta.sin_cos();
        let x = (radius * cos_t) as f32;
        let y = (radius * sin_t) as f32;
        let n = [cos_t as f32, sin_t as f32, 0.0];

        positions.push([x, y, z0]);
        normals.push(n);
        positions.push([x, y, z1]);
        normals.push(n);
    }

    for i in 0..segments {
        let b0 = base + i * 2;
        let t0 = b0 + 1;
        let b1 = b0 + 2;
        let t1 = b0 + 3;
        indices.extend_from_slice(&[b0, b1, t1, b0, t1, t0]);
    }
}

#[allow(clippy::too_many_arguments)]
fn tessellate_cone_face(
    z_min: f64,
    z_max: f64,
    bottom_radius: f64,
    top_radius: f64,
    segments: u32,
    positions: &mut Vec<[f32; 3]>,
    normals: &mut Vec<[f32; 3]>,
    indices: &mut Vec<u32>,
) {
    let h = z_max - z_min;
    let dr = bottom_radius - top_radius;
    let n_len = (h * h + dr * dr).sqrt().max(1e-12);
    let nr = h / n_len;
    let nz = dr / n_len;
    let z0 = z_min as f32;
    let z1 = z_max as f32;

    if top_radius <= DEFAULT_TOLERANCE {
        let base = positions.len() as u32;
        for i in 0..=segments {
            let idx = if i == segments { 0 } else { i };
            let theta = (idx as f64 / segments as f64) * std::f64::consts::TAU;
            let (sin_t, cos_t) = theta.sin_cos();
            let n = [(nr * cos_t) as f32, (nr * sin_t) as f32, nz as f32];
            positions.push([
                (bottom_radius * cos_t) as f32,
                (bottom_radius * sin_t) as f32,
                z0,
            ]);
            normals.push(n);
        }
        for i in 0..segments {
            let mid_theta = ((i as f64 + 0.5) / segments as f64) * std::f64::consts::TAU;
            let (sin_m, cos_m) = mid_theta.sin_cos();
            let apex_idx = positions.len() as u32;
            positions.push([0.0, 0.0, z1]);
            normals.push([(nr * cos_m) as f32, (nr * sin_m) as f32, nz as f32]);
            indices.extend_from_slice(&[base + i, base + i + 1, apex_idx]);
        }
        return;
    }

    if bottom_radius <= DEFAULT_TOLERANCE {
        let base = positions.len() as u32;
        for i in 0..=segments {
            let idx = if i == segments { 0 } else { i };
            let theta = (idx as f64 / segments as f64) * std::f64::consts::TAU;
            let (sin_t, cos_t) = theta.sin_cos();
            let n = [(nr * cos_t) as f32, (nr * sin_t) as f32, nz as f32];
            positions.push([(top_radius * cos_t) as f32, (top_radius * sin_t) as f32, z1]);
            normals.push(n);
        }
        for i in 0..segments {
            let mid_theta = ((i as f64 + 0.5) / segments as f64) * std::f64::consts::TAU;
            let (sin_m, cos_m) = mid_theta.sin_cos();
            let apex_idx = positions.len() as u32;
            positions.push([0.0, 0.0, z0]);
            normals.push([(nr * cos_m) as f32, (nr * sin_m) as f32, nz as f32]);
            indices.extend_from_slice(&[apex_idx, base + i + 1, base + i]);
        }
        return;
    }

    let base = positions.len() as u32;
    for i in 0..=segments {
        let idx = if i == segments { 0 } else { i };
        let theta = (idx as f64 / segments as f64) * std::f64::consts::TAU;
        let (sin_t, cos_t) = theta.sin_cos();
        let n = [(nr * cos_t) as f32, (nr * sin_t) as f32, nz as f32];
        positions.push([
            (bottom_radius * cos_t) as f32,
            (bottom_radius * sin_t) as f32,
            z0,
        ]);
        normals.push(n);
        positions.push([(top_radius * cos_t) as f32, (top_radius * sin_t) as f32, z1]);
        normals.push(n);
    }

    for i in 0..segments {
        let b0 = base + i * 2;
        let t0 = b0 + 1;
        let b1 = b0 + 2;
        let t1 = b0 + 3;
        indices.extend_from_slice(&[b0, b1, t1, b0, t1, t0]);
    }
}

fn tessellate_sphere_face(
    radius: f64,
    rings: u32,
    sectors: u32,
    positions: &mut Vec<[f32; 3]>,
    normals: &mut Vec<[f32; 3]>,
    indices: &mut Vec<u32>,
) {
    let base = positions.len() as u32;
    let stride = sectors + 1;

    for r in 0..=rings {
        let v = r as f64 / rings as f64;
        let phi = -std::f64::consts::FRAC_PI_2 + v * std::f64::consts::PI;
        let (sin_p, cos_p) = phi.sin_cos();
        for s in 0..=sectors {
            let s_idx = if s == sectors { 0 } else { s };
            let theta = (s_idx as f64 / sectors as f64) * std::f64::consts::TAU;
            let (sin_t, cos_t) = theta.sin_cos();
            let nx = cos_p * cos_t;
            let ny = cos_p * sin_t;
            let nz = sin_p;
            positions.push([
                (radius * nx) as f32,
                (radius * ny) as f32,
                (radius * nz) as f32,
            ]);
            normals.push([nx as f32, ny as f32, nz as f32]);
        }
    }

    for r in 0..rings {
        for s in 0..sectors {
            let a = base + r * stride + s;
            let b = a + 1;
            let c = a + stride;
            let d = c + 1;
            if r != 0 {
                indices.extend_from_slice(&[a, b, d]);
            }
            if r + 1 != rings {
                indices.extend_from_slice(&[a, d, c]);
            }
        }
    }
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
        let res = evaluate_box(10.0, 10.0, 10.0);
        assert!(res.is_ok(), "unexpected error: {res:?}");
        if let Ok(mesh) = res {
            assert_eq!(mesh.positions.len(), 24);
            assert_eq!(mesh.normals.len(), 24);
            assert_eq!(mesh.indices.len(), 36);
            assert_eq!(mesh.edge_lines.len(), 24);
        }
    }

    #[test]
    fn tessellated_primitives_are_valid_and_finite() {
        for res in [
            evaluate_cylinder(5.0, 12.0, 24),
            evaluate_cone(6.0, 0.0, 10.0, 24),
            evaluate_cone(6.0, 3.0, 10.0, 24),
            evaluate_sphere(8.0, 12, 24),
        ] {
            assert!(res.is_ok(), "primitive tessellation failed: {res:?}");
            if let Ok(mesh) = res {
                assert!(!mesh.positions.is_empty());
                assert_eq!(mesh.positions.len(), mesh.normals.len());
                assert_eq!(mesh.indices.len() % 3, 0);
                assert!(mesh.positions.iter().flatten().all(|v| v.is_finite()));
                assert!(mesh.normals.iter().flatten().all(|v| v.is_finite()));
                let max_idx = mesh.positions.len() as u32;
                assert!(mesh.indices.iter().all(|&i| i < max_idx));
            }
        }
    }

    #[test]
    fn tessellation_is_deterministic_and_normals_are_unit() {
        let a = evaluate_cylinder(7.5, 14.0, 32);
        let b = evaluate_cylinder(7.5, 14.0, 32);
        assert_eq!(a, b);

        let sphere = evaluate_sphere(10.0, 16, 32);
        assert!(sphere.is_ok());
        if let Ok(mesh) = sphere {
            for (p, n) in mesh.positions.iter().zip(mesh.normals.iter()) {
                let p_len = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
                let n_len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
                assert!((p_len - 10.0).abs() < 1e-4);
                assert!((n_len - 1.0).abs() < 1e-5);
            }
        }
    }
}
