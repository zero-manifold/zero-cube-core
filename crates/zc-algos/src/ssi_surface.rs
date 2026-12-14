//! Plane-curve and surface-surface intersection (`K02`) via marching + Newton-Raphson.

use std::f64::consts::TAU;

use zc_eval::evaluate_surface_uv;
use zc_math::{Point3, Vec3};
use zc_topo::{Brep, FaceSurface};

use crate::ssi::Plane;
use crate::ssi_newton::{
    newton_plane_surface, newton_surface_surface, uv_step_for_tangent, wrap_or_clamp,
};

/// Bounded parametric surface patch for SSI marching.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BoundedSurface {
    /// Underlying analytical or B-Spline face surface.
    pub surface: FaceSurface,
    /// `(u_min, u_max)` parameter domain.
    pub u_range: (f64, f64),
    /// `(v_min, v_max)` parameter domain.
    pub v_range: (f64, f64),
    /// Whether `u` wraps periodically (`[0, TAU)`).
    pub u_periodic: bool,
    /// Whether `v` wraps periodically (`[0, TAU)`).
    pub v_periodic: bool,
}

impl BoundedSurface {
    /// Derives natural UV bounds for any supported [`FaceSurface`].
    pub fn from_face_surface(brep: &Brep, surface: FaceSurface) -> Option<Self> {
        match surface {
            FaceSurface::Planar => None,
            FaceSurface::Cylindrical { .. } | FaceSurface::Conical { .. } => Some(Self {
                surface,
                u_range: (0.0, TAU),
                v_range: (0.0, 1.0),
                u_periodic: true,
                v_periodic: false,
            }),
            FaceSurface::Spherical { .. } => Some(Self {
                surface,
                u_range: (0.0, TAU),
                v_range: (
                    -std::f64::consts::FRAC_PI_2 + 1e-4,
                    std::f64::consts::FRAC_PI_2 - 1e-4,
                ),
                u_periodic: true,
                v_periodic: false,
            }),
            FaceSurface::Toroidal { .. } => Some(Self {
                surface,
                u_range: (0.0, TAU),
                v_range: (0.0, TAU),
                u_periodic: true,
                v_periodic: true,
            }),
            FaceSurface::BSplinePatch { surface_idx, .. } => {
                let s = brep.bspline_surfaces.get(surface_idx as usize)?;
                Some(Self {
                    surface,
                    u_range: s.domain_u(),
                    v_range: s.domain_v(),
                    u_periodic: false,
                    v_periodic: false,
                })
            }
        }
    }
}

/// Intersection polyline produced by surface-surface or plane-surface marching.
#[derive(Debug, Clone, PartialEq)]
pub struct SsiCurve3D {
    /// Ordered 3D points along the intersection curve.
    pub points: Vec<Point3>,
    /// `true` if the curve forms a closed loop.
    pub closed: bool,
}

/// Output of a surface-surface intersection query.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct SsiSurfaceResult {
    /// Extracted intersection curves.
    pub curves: Vec<SsiCurve3D>,
    /// Maximum 3D residual `||P1 - P2||` or `|(P - P0)·n|` across all curve points.
    pub max_residual: f64,
}

/// Intersects a [`Plane`] with a parametric 3D curve `eval(t)` over `[t_min, t_max]`.
pub fn intersect_plane_parametric_curve<F>(
    plane: &Plane,
    t_min: f64,
    t_max: f64,
    samples: usize,
    eval: F,
) -> Vec<Point3>
where
    F: Fn(f64) -> Point3,
{
    let n_samples = samples.max(8);
    let mut hits = Vec::new();
    let dt = (t_max - t_min) / (n_samples as f64);
    let mut t0 = t_min;
    let mut f0 = plane.signed_distance(eval(t0));

    if f0.abs() <= 1e-9 {
        hits.push(eval(t0));
    }

    for i in 1..=n_samples {
        let t1 = t_min + (i as f64) * dt;
        let f1 = plane.signed_distance(eval(t1));

        if (f0 < 0.0 && f1 > 0.0) || (f0 > 0.0 && f1 < 0.0) {
            let mut a = t0;
            let mut b = t1;
            let mut fa = f0;
            for _ in 0..48 {
                let mid = 0.5 * (a + b);
                let fm = plane.signed_distance(eval(mid));
                if fm.abs() <= 1e-12 {
                    a = mid;
                    b = mid;
                    break;
                }
                if (fa < 0.0 && fm < 0.0) || (fa > 0.0 && fm > 0.0) {
                    a = mid;
                    fa = fm;
                } else {
                    b = mid;
                }
            }
            let pt = eval(0.5 * (a + b));
            if !hits.iter().any(|p: &Point3| p.dist(pt) < 1e-6) {
                hits.push(pt);
            }
        } else if f1.abs() <= 1e-9 {
            let pt = eval(t1);
            if !hits.iter().any(|p: &Point3| p.dist(pt) < 1e-6) {
                hits.push(pt);
            }
        }
        t0 = t1;
        f0 = f1;
    }
    hits
}

/// Intersects a [`Plane`] with a 3D circle `(center, normal, radius)`.
pub fn intersect_plane_circle(
    plane: &Plane,
    center: Point3,
    circle_normal: Vec3,
    radius: f64,
) -> Vec<Point3> {
    let Some(cn) = circle_normal.normalized() else {
        return Vec::new();
    };
    let ref_axis = if cn.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let Some(u_axis) = cn.cross(ref_axis).normalized() else {
        return Vec::new();
    };
    let v_axis = cn.cross(u_axis);
    intersect_plane_parametric_curve(plane, 0.0, TAU, 128, |t| {
        let (s, c) = t.sin_cos();
        Point3::new(
            center.x + radius * (c * u_axis.x + s * v_axis.x),
            center.y + radius * (c * u_axis.y + s * v_axis.y),
            center.z + radius * (c * u_axis.z + s * v_axis.z),
        )
    })
}

/// Intersects a [`Plane`] with a bounded [`FaceSurface`] via marching + Newton refinement.
pub fn intersect_plane_surface(
    brep: &Brep,
    plane: &Plane,
    surf: &BoundedSurface,
    step_size: f64,
) -> SsiSurfaceResult {
    let Some(pn) = plane.normal.normalized() else {
        return SsiSurfaceResult::default();
    };
    let step = step_size.max(0.05);
    let nu = 32_usize;
    let nv = 32_usize;
    let (u0, u1) = surf.u_range;
    let (v0, v1) = surf.v_range;

    let mut grid_f = vec![vec![0.0_f64; nv + 1]; nu + 1];
    for (i, row) in grid_f.iter_mut().enumerate() {
        let u = u0 + (i as f64 / nu as f64) * (u1 - u0);
        for (j, cell) in row.iter_mut().enumerate() {
            let v = v0 + (j as f64 / nv as f64) * (v1 - v0);
            if let Some(ev) = evaluate_surface_uv(brep, surf.surface, u, v) {
                *cell = plane.signed_distance(ev.point);
            }
        }
    }

    let mut seeds: Vec<(f64, f64, Point3)> = Vec::new();
    for i in 0..nu {
        for j in 0..nv {
            let u_a = u0 + (i as f64 / nu as f64) * (u1 - u0);
            let u_b = u0 + ((i + 1) as f64 / nu as f64) * (u1 - u0);
            let v_a = v0 + (j as f64 / nv as f64) * (v1 - v0);
            let v_b = v0 + ((j + 1) as f64 / nv as f64) * (v1 - v0);

            let corners = [
                (u_a, v_a, grid_f[i][j]),
                (u_b, v_a, grid_f[i + 1][j]),
                (u_b, v_b, grid_f[i + 1][j + 1]),
                (u_a, v_b, grid_f[i][j + 1]),
            ];
            for e in 0..4 {
                let (ua, va, fa) = corners[e];
                let (ub, vb, fb) = corners[(e + 1) % 4];
                if (fa <= 0.0 && fb >= 0.0) || (fa >= 0.0 && fb <= 0.0) {
                    let denom = fa - fb;
                    let t = if denom.abs() > 1e-12 {
                        (fa / denom).clamp(0.0, 1.0)
                    } else {
                        0.5
                    };
                    let u_init = ua + t * (ub - ua);
                    let v_init = va + t * (vb - va);
                    if let Some((ur, vr, pt, res)) =
                        newton_plane_surface(brep, plane, pn, surf, u_init, v_init)
                    {
                        if res <= 1e-6 && !seeds.iter().any(|(_, _, p)| p.dist(pt) < step * 0.6) {
                            seeds.push((ur, vr, pt));
                        }
                    }
                }
            }
        }
    }

    let mut out = SsiSurfaceResult::default();
    let mut visited: Vec<Point3> = Vec::new();
    for (su, sv, sp) in seeds {
        if visited.iter().any(|p| p.dist(sp) < step * 1.2) {
            continue;
        }
        let mut pts = Vec::new();
        let mut u = su;
        let mut v = sv;
        let mut cur_pt = sp;
        let mut closed = false;
        pts.push(cur_pt);
        visited.push(cur_pt);

        for iter in 0..1024 {
            let Some(ev) = evaluate_surface_uv(brep, surf.surface, u, v) else {
                break;
            };
            let Some(tangent) = ev.normal.cross(pn).normalized() else {
                break;
            };
            let Some((du, dv)) = uv_step_for_tangent(ev.du, ev.dv, tangent, step) else {
                break;
            };
            let (nu_cand, nv_cand) = wrap_or_clamp(surf, u + du, v + dv);
            let Some((u_next, v_next, next_pt, res)) =
                newton_plane_surface(brep, plane, pn, surf, nu_cand, nv_cand)
            else {
                break;
            };
            if res > 1e-5 {
                break;
            }
            out.max_residual = out.max_residual.max(res);
            if iter > 4 && next_pt.dist(sp) < step * 0.9 {
                closed = true;
                break;
            }
            if next_pt.dist(cur_pt) < 1e-7 {
                break;
            }
            u = u_next;
            v = v_next;
            cur_pt = next_pt;
            pts.push(cur_pt);
            visited.push(cur_pt);
            if !surf.u_periodic && (u <= u0 + 1e-7 || u >= u1 - 1e-7) {
                break;
            }
            if !surf.v_periodic && (v <= v0 + 1e-7 || v >= v1 - 1e-7) {
                break;
            }
        }

        if pts.len() >= 2 {
            out.curves.push(SsiCurve3D {
                points: pts,
                closed,
            });
        }
    }
    out
}

/// Intersects two bounded surfaces via seed search + 4D Newton-Raphson marching.
pub fn intersect_surfaces_marching(
    brep: &Brep,
    s1: &BoundedSurface,
    s2: &BoundedSurface,
    step_size: f64,
) -> SsiSurfaceResult {
    let step = step_size.max(0.05);
    let n = 20_usize;
    let mut samples1 = Vec::with_capacity((n + 1) * (n + 1));
    let mut samples2 = Vec::with_capacity((n + 1) * (n + 1));

    for i in 0..=n {
        let u1 = s1.u_range.0 + (i as f64 / n as f64) * (s1.u_range.1 - s1.u_range.0);
        let u2 = s2.u_range.0 + (i as f64 / n as f64) * (s2.u_range.1 - s2.u_range.0);
        for j in 0..=n {
            let v1 = s1.v_range.0 + (j as f64 / n as f64) * (s1.v_range.1 - s1.v_range.0);
            let v2 = s2.v_range.0 + (j as f64 / n as f64) * (s2.v_range.1 - s2.v_range.0);
            if let Some(ev1) = evaluate_surface_uv(brep, s1.surface, u1, v1) {
                samples1.push((u1, v1, ev1.point));
            }
            if let Some(ev2) = evaluate_surface_uv(brep, s2.surface, u2, v2) {
                samples2.push((u2, v2, ev2.point));
            }
        }
    }

    let mut seeds: Vec<(f64, f64, f64, f64, Point3)> = Vec::new();
    let seed_thresh = (step * 4.0).max(2.0);
    for &(u1, v1, p1) in &samples1 {
        let mut best: Option<(f64, f64, f64)> = None;
        for &(u2, v2, p2) in &samples2 {
            let d = p1.dist(p2);
            if d < seed_thresh && best.is_none_or(|b| d < b.0) {
                best = Some((d, u2, v2));
            }
        }
        if let Some((_, u2, v2)) = best {
            if let Some((ru1, rv1, ru2, rv2, pt, res)) =
                newton_surface_surface(brep, s1, s2, u1, v1, u2, v2, None)
            {
                if res <= 1e-6 && !seeds.iter().any(|s| s.4.dist(pt) < step * 0.8) {
                    seeds.push((ru1, rv1, ru2, rv2, pt));
                }
            }
        }
    }

    let mut out = SsiSurfaceResult::default();
    let mut visited: Vec<Point3> = Vec::new();
    for (su1, sv1, su2, sv2, sp) in seeds {
        if visited.iter().any(|p| p.dist(sp) < step * 1.2) {
            continue;
        }
        let mut pts = vec![sp];
        visited.push(sp);
        let mut u1 = su1;
        let mut v1 = sv1;
        let mut u2 = su2;
        let mut v2 = sv2;
        let mut cur_pt = sp;
        let mut closed = false;

        for iter in 0..512 {
            let (Some(ev1), Some(ev2)) = (
                evaluate_surface_uv(brep, s1.surface, u1, v1),
                evaluate_surface_uv(brep, s2.surface, u2, v2),
            ) else {
                break;
            };
            let Some(tangent) = ev1.normal.cross(ev2.normal).normalized() else {
                break;
            };
            let target = Point3::new(
                cur_pt.x + tangent.x * step,
                cur_pt.y + tangent.y * step,
                cur_pt.z + tangent.z * step,
            );
            let Some((du1, dv1)) = uv_step_for_tangent(ev1.du, ev1.dv, tangent, step) else {
                break;
            };
            let Some((du2, dv2)) = uv_step_for_tangent(ev2.du, ev2.dv, tangent, step) else {
                break;
            };
            let (cu1, cv1) = wrap_or_clamp(s1, u1 + du1, v1 + dv1);
            let (cu2, cv2) = wrap_or_clamp(s2, u2 + du2, v2 + dv2);
            let Some((nu1, nv1, nu2, nv2, next_pt, res)) =
                newton_surface_surface(brep, s1, s2, cu1, cv1, cu2, cv2, Some((target, tangent)))
            else {
                break;
            };
            if res > 1e-5 {
                break;
            }
            out.max_residual = out.max_residual.max(res);
            if iter > 4 && next_pt.dist(sp) < step * 0.95 {
                closed = true;
                break;
            }
            if next_pt.dist(cur_pt) < 1e-7 {
                break;
            }
            u1 = nu1;
            v1 = nv1;
            u2 = nu2;
            v2 = nv2;
            cur_pt = next_pt;
            pts.push(cur_pt);
            visited.push(cur_pt);
        }

        if pts.len() >= 2 {
            out.curves.push(SsiCurve3D {
                points: pts,
                closed,
            });
        }
    }
    out
}
