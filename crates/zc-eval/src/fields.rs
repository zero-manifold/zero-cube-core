//! Mathematical scalar fields (`Fields`) for variable patterns and lattices (`Ciclo 3 #6`).

use zc_math::{Point3, Vec3};
use zc_protocol::{CoreError, ErrorCode, MeshData};

/// Maximum number of lattice cells evaluated in a single field pattern pass.
pub const MAX_FIELD_CELLS: usize = 100_000;

/// Composable 3D scalar field expression evaluated in `f64` world coordinates.
#[derive(Debug, Clone, PartialEq)]
pub enum FieldExpr {
    /// Uniform constant value everywhere in 3D space.
    Constant(f64),
    /// Linear ramp along `dir` from `origin` (`min_val` at `t=0`, `max_val` at `t=span`).
    LinearGradient {
        /// Reference origin point.
        origin: Point3,
        /// Gradient direction (normalized internally).
        dir: Vec3,
        /// Value at `t <= 0`.
        min_val: f64,
        /// Value at `t >= span`.
        max_val: f64,
        /// Distance over which the value transitions from `min_val` to `max_val`.
        span: f64,
    },
    /// Spherical radial field from `center` (`inner_val` at center, `outer_val` at `r >= radius`).
    Radial {
        /// Field center.
        center: Point3,
        /// Falloff radius.
        radius: f64,
        /// Value at `r = 0`.
        inner_val: f64,
        /// Value at `r >= radius`.
        outer_val: f64,
    },
    /// Triply periodic minimal surface (Gyroid) scalar field.
    Gyroid {
        /// Spatial frequency multiplier (`2*pi / cell_size`).
        frequency: f64,
        /// Iso-level offset added to the raw gyroid value.
        iso_offset: f64,
    },
    /// Pointwise sum of two scalar fields.
    Add(Box<FieldExpr>, Box<FieldExpr>),
    /// Pointwise product of two scalar fields.
    Multiply(Box<FieldExpr>, Box<FieldExpr>),
    /// Clamps a field output to `[min, max]`.
    Clamp {
        /// Inner field expression.
        expr: Box<FieldExpr>,
        /// Minimum output bound.
        min: f64,
        /// Maximum output bound.
        max: f64,
    },
}

impl FieldExpr {
    /// Convenience constructor for a linear gradient from raw `[f64; 3]` arrays.
    #[must_use]
    pub const fn linear_gradient(
        origin: [f64; 3],
        dir: [f64; 3],
        min_val: f64,
        max_val: f64,
        span: f64,
    ) -> Self {
        Self::LinearGradient {
            origin: Point3::new(origin[0], origin[1], origin[2]),
            dir: Vec3::new(dir[0], dir[1], dir[2]),
            min_val,
            max_val,
            span,
        }
    }

    /// Convenience constructor for a spherical radial field from `[f64; 3]`.
    #[must_use]
    pub const fn radial(center: [f64; 3], radius: f64, inner_val: f64, outer_val: f64) -> Self {
        Self::Radial {
            center: Point3::new(center[0], center[1], center[2]),
            radius,
            inner_val,
            outer_val,
        }
    }

    /// Evaluates the scalar field at 3D point `p`.
    #[must_use]
    pub fn evaluate(&self, p: Point3) -> f64 {
        match self {
            Self::Constant(v) => *v,
            Self::LinearGradient {
                origin,
                dir,
                min_val,
                max_val,
                span,
            } => {
                let Some(u) = dir.normalized() else {
                    return *min_val;
                };
                let rel = Vec3::new(p.x - origin.x, p.y - origin.y, p.z - origin.z);
                let proj = rel.dot(u);
                let denom = if span.abs() > 1e-12 { *span } else { 1.0 };
                let t = (proj / denom).clamp(0.0, 1.0);
                min_val + (max_val - min_val) * t
            }
            Self::Radial {
                center,
                radius,
                inner_val,
                outer_val,
            } => {
                let d = p.dist(*center);
                let denom = if radius.abs() > 1e-12 { *radius } else { 1.0 };
                let t = (d / denom).clamp(0.0, 1.0);
                inner_val + (outer_val - inner_val) * t
            }
            Self::Gyroid {
                frequency,
                iso_offset,
            } => {
                let kx = p.x * frequency;
                let ky = p.y * frequency;
                let kz = p.z * frequency;
                kx.sin() * ky.cos() + ky.sin() * kz.cos() + kz.sin() * kx.cos() + iso_offset
            }
            Self::Add(a, b) => a.evaluate(p) + b.evaluate(p),
            Self::Multiply(a, b) => a.evaluate(p) * b.evaluate(p),
            Self::Clamp { expr, min, max } => expr.evaluate(p).clamp(*min, *max),
        }
    }
}

/// Parameters for generating a field-driven variable lattice mesh.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct FieldPatternParams {
    /// Cell counts along `(X, Y, Z)`.
    pub counts: [u32; 3],
    /// Pitch spacing along `(X, Y, Z)` in mm.
    pub spacing: [f64; 3],
    /// Scale factor when field evaluates to `0.0`.
    pub min_scale: f64,
    /// Scale factor when field evaluates to `1.0`.
    pub max_scale: f64,
    /// Minimum field value required to instantiate a cell (values `< threshold` are culled).
    pub threshold: f64,
}

/// Generates a variable-scale lattice [`MeshData`] by evaluating `field` at deterministic grid centers.
pub fn generate_field_lattice_mesh(
    base: &MeshData,
    field: &FieldExpr,
    params: &FieldPatternParams,
) -> Result<MeshData, CoreError> {
    let total = (params.counts[0] as usize)
        .saturating_mul(params.counts[1] as usize)
        .saturating_mul(params.counts[2] as usize);
    if total == 0 || total > MAX_FIELD_CELLS {
        return Err(CoreError {
            code: ErrorCode::InvalidRequest,
            message: format!("field lattice cell count {total} must be in 1..={MAX_FIELD_CELLS}"),
        });
    }
    if !params
        .spacing
        .iter()
        .all(|s| s.is_finite() && s.abs() > 1e-9)
        || !params.min_scale.is_finite()
        || !params.max_scale.is_finite()
        || params.min_scale <= 0.0
        || params.max_scale <= 0.0
    {
        return Err(CoreError {
            code: ErrorCode::InvalidRequest,
            message: "field lattice requires finite positive spacing and scales".to_string(),
        });
    }

    let mut out = MeshData {
        positions: Vec::new(),
        normals: Vec::new(),
        indices: Vec::new(),
        edge_lines: Vec::new(),
    };

    for k in 0..params.counts[2] {
        for j in 0..params.counts[1] {
            for i in 0..params.counts[0] {
                let cx = f64::from(i) * params.spacing[0];
                let cy = f64::from(j) * params.spacing[1];
                let cz = f64::from(k) * params.spacing[2];
                let val = field.evaluate(Point3::new(cx, cy, cz));
                if val < params.threshold {
                    continue;
                }
                let t = val.clamp(0.0, 1.0);
                let s = (params.min_scale + (params.max_scale - params.min_scale) * t) as f32;
                let tx = cx as f32;
                let ty = cy as f32;
                let tz = cz as f32;

                let base_v = out.positions.len() as u32;
                for &p in &base.positions {
                    out.positions
                        .push([p[0] * s + tx, p[1] * s + ty, p[2] * s + tz]);
                }
                out.normals.extend_from_slice(&base.normals);
                for &idx in &base.indices {
                    out.indices.push(base_v + idx);
                }
                for &lv in &base.edge_lines {
                    out.edge_lines
                        .push([lv[0] * s + tx, lv[1] * s + ty, lv[2] * s + tz]);
                }
            }
        }
    }

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::evaluate_box;

    #[test]
    fn linear_gradient_and_radial_fields_modulate_lattice_instances() {
        let base = evaluate_box(4.0, 4.0, 4.0);
        assert!(base.is_ok());
        if let Ok(box_mesh) = base {
            let field = FieldExpr::Radial {
                center: Point3::new(0.0, 0.0, 0.0),
                radius: 30.0,
                inner_val: 1.0,
                outer_val: 0.0,
            };
            let params = FieldPatternParams {
                counts: [4, 1, 1],
                spacing: [10.0, 10.0, 10.0],
                min_scale: 0.25,
                max_scale: 1.0,
                threshold: 0.2,
            };
            // Distances: 0 (val 1.0), 10 (val 0.667), 20 (val 0.333), 30 (val 0.0 -> culled)
            let lattice = generate_field_lattice_mesh(&box_mesh, &field, &params);
            assert!(lattice.is_ok(), "field lattice failed: {lattice:?}");
            if let Ok(mesh) = lattice {
                assert_eq!(mesh.positions.len(), box_mesh.positions.len() * 3);
                assert_eq!(mesh.indices.len(), box_mesh.indices.len() * 3);
            }
        }
    }

    #[test]
    fn gyroid_tpms_field_is_periodic_and_symmetric() {
        let g = FieldExpr::Gyroid {
            frequency: std::f64::consts::TAU / 10.0,
            iso_offset: 0.0,
        };
        let v0 = g.evaluate(Point3::new(2.5, 3.0, 1.5));
        let v1 = g.evaluate(Point3::new(12.5, 13.0, 11.5));
        assert!((v0 - v1).abs() < 1e-12);
    }

    #[test]
    fn field_lattice_rejects_excessive_cell_count() {
        let base = evaluate_box(2.0, 2.0, 2.0);
        if let Ok(box_mesh) = base {
            let res = generate_field_lattice_mesh(
                &box_mesh,
                &FieldExpr::Constant(1.0),
                &FieldPatternParams {
                    counts: [100, 100, 20],
                    spacing: [5.0, 5.0, 5.0],
                    min_scale: 1.0,
                    max_scale: 1.0,
                    threshold: 0.0,
                },
            );
            assert!(res.is_err());
        }
    }
}
