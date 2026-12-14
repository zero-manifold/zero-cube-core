//! Tensor-product B-Spline surface evaluation and analytical derivatives (`f64`).

use crate::{Point3, Vec3};

/// Tensor-product B-Spline surface in 3D space.
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineSurface {
    /// Polynomial degree in the `u` direction (`>= 1`).
    pub degree_u: usize,
    /// Polynomial degree in the `v` direction (`>= 1`).
    pub degree_v: usize,
    /// Non-decreasing knot vector in `u` (`len == nu + degree_u + 1`).
    pub knots_u: Vec<f64>,
    /// Non-decreasing knot vector in `v` (`len == nv + degree_v + 1`).
    pub knots_v: Vec<f64>,
    /// Control point grid `[u_idx][v_idx]` with `nu` rows and `nv` columns.
    pub control_points: Vec<Vec<Point3>>,
}

impl BSplineSurface {
    /// Constructs and validates a tensor-product B-Spline surface.
    pub fn new(
        degree_u: usize,
        degree_v: usize,
        knots_u: Vec<f64>,
        knots_v: Vec<f64>,
        control_points: Vec<Vec<Point3>>,
    ) -> Result<Self, &'static str> {
        if degree_u == 0 || degree_v == 0 {
            return Err("B-spline degrees must be >= 1");
        }
        let nu = control_points.len();
        if nu <= degree_u {
            return Err("insufficient control points in u for degree");
        }
        let nv = control_points[0].len();
        if nv <= degree_v {
            return Err("insufficient control points in v for degree");
        }
        if !control_points
            .iter()
            .all(|row| row.len() == nv && row.iter().all(|p| p.is_finite()))
        {
            return Err("control point grid must be rectangular and finite");
        }
        validate_knots(&knots_u, nu, degree_u)?;
        validate_knots(&knots_v, nv, degree_v)?;

        Ok(Self {
            degree_u,
            degree_v,
            knots_u,
            knots_v,
            control_points,
        })
    }

    /// Valid parameter domain `(u_min, u_max)`.
    pub fn domain_u(&self) -> (f64, f64) {
        let nu = self.control_points.len();
        (self.knots_u[self.degree_u], self.knots_u[nu])
    }

    /// Valid parameter domain `(v_min, v_max)`.
    pub fn domain_v(&self) -> (f64, f64) {
        let nv = self.control_points[0].len();
        (self.knots_v[self.degree_v], self.knots_v[nv])
    }

    /// Evaluates the surface point `P(u, v)` using Cox-de Boor recursion.
    pub fn evaluate(&self, u: f64, v: f64) -> Option<Point3> {
        let (pt, _, _) = self.evaluate_with_derivatives(u, v)?;
        Some(pt)
    }

    /// Evaluates `(P(u, v), dP/du, dP/dv)` at parameter `(u, v)`.
    pub fn evaluate_with_derivatives(&self, u: f64, v: f64) -> Option<(Point3, Vec3, Vec3)> {
        if !u.is_finite() || !v.is_finite() {
            return None;
        }
        let nu = self.control_points.len();
        let nv = self.control_points[0].len();

        let (u_min, u_max) = self.domain_u();
        let (v_min, v_max) = self.domain_v();
        let u_clamped = u.clamp(u_min, u_max);
        let v_clamped = v.clamp(v_min, v_max);

        let span_u = find_span(nu, self.degree_u, u_clamped, &self.knots_u);
        let span_v = find_span(nv, self.degree_v, v_clamped, &self.knots_v);

        let (nu_vals, dnu_vals) = basis_and_derivs(span_u, u_clamped, self.degree_u, &self.knots_u);
        let (nv_vals, dnv_vals) = basis_and_derivs(span_v, v_clamped, self.degree_v, &self.knots_v);

        let mut p = [0.0_f64; 3];
        let mut du = [0.0_f64; 3];
        let mut dv = [0.0_f64; 3];

        for (i, (&bi, &dbi)) in nu_vals.iter().zip(dnu_vals.iter()).enumerate() {
            let cp_row = &self.control_points[span_u - self.degree_u + i];
            for (j, (&bj, &dbj)) in nv_vals.iter().zip(dnv_vals.iter()).enumerate() {
                let cp = cp_row[span_v - self.degree_v + j];
                let w_p = bi * bj;
                let w_du = dbi * bj;
                let w_dv = bi * dbj;

                p[0] += w_p * cp.x;
                p[1] += w_p * cp.y;
                p[2] += w_p * cp.z;

                du[0] += w_du * cp.x;
                du[1] += w_du * cp.y;
                du[2] += w_du * cp.z;

                dv[0] += w_dv * cp.x;
                dv[1] += w_dv * cp.y;
                dv[2] += w_dv * cp.z;
            }
        }

        Some((
            Point3::new(p[0], p[1], p[2]),
            Vec3::new(du[0], du[1], du[2]),
            Vec3::new(dv[0], dv[1], dv[2]),
        ))
    }

    /// Evaluates the unit surface normal `(dP/du x dP/dv).normalized()` at `(u, v)`.
    pub fn normal(&self, u: f64, v: f64) -> Option<Vec3> {
        let (_, du, dv) = self.evaluate_with_derivatives(u, v)?;
        du.cross(dv).normalized()
    }
}

fn validate_knots(knots: &[f64], n_ctrl: usize, degree: usize) -> Result<(), &'static str> {
    if knots.len() != n_ctrl + degree + 1 {
        return Err("knot vector length mismatch");
    }
    if knots.iter().any(|k| !k.is_finite()) {
        return Err("knot vector must be finite");
    }
    if knots.windows(2).any(|w| w[1] < w[0]) {
        return Err("knot vector must be non-decreasing");
    }
    if knots[n_ctrl] <= knots[degree] {
        return Err("knot parameter domain must have positive width");
    }
    Ok(())
}

fn find_span(n_ctrl: usize, degree: usize, u: f64, knots: &[f64]) -> usize {
    let last_ctrl = n_ctrl - 1;
    if u >= knots[n_ctrl] {
        return last_ctrl;
    }
    if u <= knots[degree] {
        return degree;
    }
    let mut low = degree;
    let mut high = n_ctrl;
    let mut mid = (low + high) / 2;
    while u < knots[mid] || u >= knots[mid + 1] {
        if u < knots[mid] {
            high = mid;
        } else {
            low = mid;
        }
        mid = (low + high) / 2;
    }
    mid
}

/// Evaluates non-zero B-spline basis functions `N_{i,p}(u)` and first derivatives `N'_{i,p}(u)`.
fn basis_and_derivs(span: usize, u: f64, degree: usize, knots: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let order = degree + 1;
    let mut ndu = vec![vec![0.0_f64; order]; order];
    let mut left = vec![0.0_f64; order];
    let mut right = vec![0.0_f64; order];
    ndu[0][0] = 1.0;

    for j in 1..=degree {
        left[j] = u - knots[span + 1 - j];
        right[j] = knots[span + j] - u;
        let mut saved = 0.0;
        for r in 0..j {
            ndu[j][r] = right[r + 1] + left[j - r];
            let temp = if ndu[j][r].abs() > f64::EPSILON {
                ndu[r][j - 1] / ndu[j][r]
            } else {
                0.0
            };
            ndu[r][j] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }

    let mut basis = vec![0.0_f64; order];
    for j in 0..=degree {
        basis[j] = ndu[j][degree];
    }

    let mut derivs = vec![0.0_f64; order];
    for r in 0..=degree {
        // Standard Cox-de Boor derivative formula for k = 1:
        // N'_{i,p}(u) = p * (N_{i,p-1}(u)/(u_{i+p}-u_i) - N_{i+1,p-1}(u)/(u_{i+p+1}-u_{i+1}))
        let p_f = degree as f64;
        let i_base = span - degree + r;
        let left_term = if r > 0 {
            let denom = knots[i_base + degree] - knots[i_base];
            if denom.abs() > f64::EPSILON {
                ndu[r - 1][degree - 1] / denom
            } else {
                0.0
            }
        } else {
            0.0
        };
        let right_term = if r < degree {
            let denom = knots[i_base + degree + 1] - knots[i_base + 1];
            if denom.abs() > f64::EPSILON {
                ndu[r][degree - 1] / denom
            } else {
                0.0
            }
        } else {
            0.0
        };
        derivs[r] = p_f * (left_term - right_term);
    }

    (basis, derivs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DEFAULT_TOLERANCE;

    #[test]
    fn bilinear_patch_evaluates_exact_midpoint_and_normal() {
        let cps = vec![
            vec![Point3::new(0.0, 0.0, 0.0), Point3::new(0.0, 2.0, 0.0)],
            vec![Point3::new(2.0, 0.0, 0.0), Point3::new(2.0, 2.0, 0.0)],
        ];
        let surf = BSplineSurface::new(
            1,
            1,
            vec![0.0, 0.0, 1.0, 1.0],
            vec![0.0, 0.0, 1.0, 1.0],
            cps,
        );
        assert!(surf.is_ok());
        let Ok(surf) = surf else { return };

        let pt = surf.evaluate(0.5, 0.5);
        assert_eq!(pt, Some(Point3::new(1.0, 1.0, 0.0)));
        let n = surf.normal(0.5, 0.5);
        assert!(n.is_some());
        if let Some(n) = n {
            assert!((n.x).abs() <= DEFAULT_TOLERANCE);
            assert!((n.y).abs() <= DEFAULT_TOLERANCE);
            assert!((n.z - 1.0).abs() <= DEFAULT_TOLERANCE);
        }
    }

    #[test]
    fn bicubic_patch_derivatives_match_finite_difference() {
        let mut cps = Vec::new();
        for i in 0..4 {
            let mut row = Vec::new();
            for j in 0..4 {
                let x = i as f64;
                let y = j as f64;
                let z = 0.25 * (x - 1.5).powi(2) - 0.15 * (y - 1.5).powi(2);
                row.push(Point3::new(x, y, z));
            }
            cps.push(row);
        }
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let surf = BSplineSurface::new(3, 3, knots.clone(), knots, cps);
        assert!(surf.is_ok());
        let Ok(surf) = surf else { return };

        let u = 0.37;
        let v = 0.64;
        let eps = 1e-7;
        let eval = surf.evaluate_with_derivatives(u, v);
        let pu_p = surf.evaluate(u + eps, v);
        let pu_m = surf.evaluate(u - eps, v);
        let pv_p = surf.evaluate(u, v + eps);
        let pv_m = surf.evaluate(u, v - eps);

        assert!(matches!(
            (eval, pu_p, pu_m, pv_p, pv_m),
            (Some(_), Some(_), Some(_), Some(_), Some(_))
        ));
        if let (Some((_, du, dv)), Some(up), Some(um), Some(vp), Some(vm)) =
            (eval, pu_p, pu_m, pv_p, pv_m)
        {
            let fd_du = Vec3::new(
                (up.x - um.x) / (2.0 * eps),
                (up.y - um.y) / (2.0 * eps),
                (up.z - um.z) / (2.0 * eps),
            );
            let fd_dv = Vec3::new(
                (vp.x - vm.x) / (2.0 * eps),
                (vp.y - vm.y) / (2.0 * eps),
                (vp.z - vm.z) / (2.0 * eps),
            );
            assert!((du.x - fd_du.x).abs() < 1e-6);
            assert!((du.y - fd_du.y).abs() < 1e-6);
            assert!((du.z - fd_du.z).abs() < 1e-6);
            assert!((dv.x - fd_dv.x).abs() < 1e-6);
            assert!((dv.y - fd_dv.y).abs() < 1e-6);
            assert!((dv.z - fd_dv.z).abs() < 1e-6);
        }
    }
}
