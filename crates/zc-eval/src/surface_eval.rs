//! Analytical surface UV evaluation, derivatives, and smooth tessellation.

use std::f64::consts::TAU;
use zc_math::{Point3, Vec3};
use zc_topo::{Brep, FaceSurface};

/// Result of evaluating a surface at `(u, v)`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SurfaceEval {
    /// 3D point `P(u, v)`.
    pub point: Point3,
    /// Partial derivative `dP/du`.
    pub du: Vec3,
    /// Partial derivative `dP/dv`.
    pub dv: Vec3,
    /// Unit outward normal at `(u, v)`.
    pub normal: Vec3,
}

/// Evaluates an analytical or B-Spline [`FaceSurface`] at parameters `(u, v)`.
pub fn evaluate_surface_uv(
    brep: &Brep,
    surface: FaceSurface,
    u: f64,
    v: f64,
) -> Option<SurfaceEval> {
    if !u.is_finite() || !v.is_finite() {
        return None;
    }
    match surface {
        FaceSurface::Planar => None,
        FaceSurface::Cylindrical {
            z_min,
            z_max,
            radius,
            ..
        } => {
            let (sin_u, cos_u) = u.sin_cos();
            let dz = z_max - z_min;
            let point = Point3::new(radius * cos_u, radius * sin_u, z_min + v * dz);
            let du = Vec3::new(-radius * sin_u, radius * cos_u, 0.0);
            let dv = Vec3::new(0.0, 0.0, dz);
            let normal = du
                .cross(dv)
                .normalized()
                .unwrap_or(Vec3::new(cos_u, sin_u, 0.0));
            Some(SurfaceEval {
                point,
                du,
                dv,
                normal,
            })
        }
        FaceSurface::Conical {
            z_min,
            z_max,
            bottom_radius,
            top_radius,
            ..
        } => {
            let (sin_u, cos_u) = u.sin_cos();
            let dr = top_radius - bottom_radius;
            let dz = z_max - z_min;
            let r = bottom_radius + v * dr;
            let point = Point3::new(r * cos_u, r * sin_u, z_min + v * dz);
            let du = Vec3::new(-r * sin_u, r * cos_u, 0.0);
            let dv = Vec3::new(dr * cos_u, dr * sin_u, dz);
            let normal = du
                .cross(dv)
                .normalized()
                .or_else(|| Vec3::new(dz * cos_u, dz * sin_u, -dr).normalized())?;
            Some(SurfaceEval {
                point,
                du,
                dv,
                normal,
            })
        }
        FaceSurface::Spherical { radius, .. } => {
            let (sin_u, cos_u) = u.sin_cos();
            let (sin_v, cos_v) = v.sin_cos();
            let point = Point3::new(
                radius * cos_v * cos_u,
                radius * cos_v * sin_u,
                radius * sin_v,
            );
            let du = Vec3::new(-radius * cos_v * sin_u, radius * cos_v * cos_u, 0.0);
            let dv = Vec3::new(
                -radius * sin_v * cos_u,
                -radius * sin_v * sin_u,
                radius * cos_v,
            );
            let normal = du
                .cross(dv)
                .normalized()
                .or_else(|| Vec3::new(cos_v * cos_u, cos_v * sin_u, sin_v).normalized())?;
            Some(SurfaceEval {
                point,
                du,
                dv,
                normal,
            })
        }
        FaceSurface::Toroidal {
            major_radius,
            minor_radius,
            ..
        } => {
            let (sin_u, cos_u) = u.sin_cos();
            let (sin_v, cos_v) = v.sin_cos();
            let ring_r = major_radius + minor_radius * cos_v;
            let point = Point3::new(ring_r * cos_u, ring_r * sin_u, minor_radius * sin_v);
            let du = Vec3::new(-ring_r * sin_u, ring_r * cos_u, 0.0);
            let dv = Vec3::new(
                -minor_radius * sin_v * cos_u,
                -minor_radius * sin_v * sin_u,
                minor_radius * cos_v,
            );
            let normal = du
                .cross(dv)
                .normalized()
                .or_else(|| Vec3::new(cos_v * cos_u, cos_v * sin_u, sin_v).normalized())?;
            Some(SurfaceEval {
                point,
                du,
                dv,
                normal,
            })
        }
        FaceSurface::BSplinePatch { surface_idx, .. } => {
            let surf = brep.bspline_surfaces.get(surface_idx as usize)?;
            let (point, du, dv) = surf.evaluate_with_derivatives(u, v)?;
            let normal = du
                .cross(dv)
                .normalized()
                .unwrap_or(Vec3::new(0.0, 0.0, 1.0));
            Some(SurfaceEval {
                point,
                du,
                dv,
                normal,
            })
        }
    }
}

/// Tessellates a closed toroidal face using analytical UV evaluation.
pub(crate) fn tessellate_torus_face(
    brep: &Brep,
    surface: FaceSurface,
    positions: &mut Vec<[f32; 3]>,
    normals: &mut Vec<[f32; 3]>,
    indices: &mut Vec<u32>,
) {
    let FaceSurface::Toroidal { rings, sectors, .. } = surface else {
        return;
    };
    let base = positions.len() as u32;
    let stride = rings + 1;

    for i in 0..=sectors {
        let u = (i as f64 / sectors as f64) * TAU;
        for j in 0..=rings {
            let v = (j as f64 / rings as f64) * TAU;
            if let Some(eval) = evaluate_surface_uv(brep, surface, u, v) {
                positions.push([
                    eval.point.x as f32,
                    eval.point.y as f32,
                    eval.point.z as f32,
                ]);
                normals.push([
                    eval.normal.x as f32,
                    eval.normal.y as f32,
                    eval.normal.z as f32,
                ]);
            }
        }
    }

    for i in 0..sectors {
        for j in 0..rings {
            let a = base + i * stride + j;
            let b = base + (i + 1) * stride + j;
            let c = base + (i + 1) * stride + (j + 1);
            let d = base + i * stride + (j + 1);
            indices.extend_from_slice(&[a, b, c, a, c, d]);
        }
    }
}

/// Tessellates a B-Spline surface patch over its `(u, v)` parameter domain.
pub(crate) fn tessellate_bspline_face(
    brep: &Brep,
    surface_idx: u32,
    u_samples: u32,
    v_samples: u32,
    positions: &mut Vec<[f32; 3]>,
    normals: &mut Vec<[f32; 3]>,
    indices: &mut Vec<u32>,
) {
    let Some(surf) = brep.bspline_surfaces.get(surface_idx as usize) else {
        return;
    };
    let (u0, u1) = surf.domain_u();
    let (v0, v1) = surf.domain_v();
    let surface = FaceSurface::BSplinePatch {
        surface_idx,
        u_samples,
        v_samples,
    };

    let base = positions.len() as u32;
    let stride = v_samples + 1;
    for i in 0..=u_samples {
        let tu = i as f64 / u_samples as f64;
        let u = u0 + tu * (u1 - u0);
        for j in 0..=v_samples {
            let tv = j as f64 / v_samples as f64;
            let v = v0 + tv * (v1 - v0);
            if let Some(eval) = evaluate_surface_uv(brep, surface, u, v) {
                positions.push([
                    eval.point.x as f32,
                    eval.point.y as f32,
                    eval.point.z as f32,
                ]);
                normals.push([
                    eval.normal.x as f32,
                    eval.normal.y as f32,
                    eval.normal.z as f32,
                ]);
            }
        }
    }

    for i in 0..u_samples {
        for j in 0..v_samples {
            let a = base + i * stride + j;
            let b = base + (i + 1) * stride + j;
            let c = base + (i + 1) * stride + (j + 1);
            let d = base + i * stride + (j + 1);
            indices.extend_from_slice(&[a, b, c, a, c, d]);
        }
    }
}
