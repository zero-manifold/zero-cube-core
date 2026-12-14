//! Newton-Raphson refinement and UV tangent stepping helpers for surface-surface intersection.

use std::f64::consts::TAU;

use zc_eval::evaluate_surface_uv;
use zc_math::{Point3, Vec3};
use zc_topo::Brep;

use crate::ssi::Plane;
use crate::ssi_surface::BoundedSurface;

pub(crate) fn wrap_or_clamp(surf: &BoundedSurface, u: f64, v: f64) -> (f64, f64) {
    let uu = if surf.u_periodic {
        u.rem_euclid(TAU)
    } else {
        u.clamp(surf.u_range.0, surf.u_range.1)
    };
    let vv = if surf.v_periodic {
        v.rem_euclid(TAU)
    } else {
        v.clamp(surf.v_range.0, surf.v_range.1)
    };
    (uu, vv)
}

pub(crate) fn uv_step_for_tangent(
    du: Vec3,
    dv: Vec3,
    tangent: Vec3,
    step: f64,
) -> Option<(f64, f64)> {
    let a00 = du.dot(du);
    let a01 = du.dot(dv);
    let a11 = dv.dot(dv);
    let det = a00 * a11 - a01 * a01;
    if det.abs() <= 1e-14 {
        return None;
    }
    let rhs0 = du.dot(tangent) * step;
    let rhs1 = dv.dot(tangent) * step;
    let su = (rhs0 * a11 - rhs1 * a01) / det;
    let sv = (a00 * rhs1 - a01 * rhs0) / det;
    Some((su, sv))
}

pub(crate) fn newton_plane_surface(
    brep: &Brep,
    plane: &Plane,
    pn: Vec3,
    surf: &BoundedSurface,
    mut u: f64,
    mut v: f64,
) -> Option<(f64, f64, Point3, f64)> {
    for _ in 0..16 {
        let ev = evaluate_surface_uv(brep, surf.surface, u, v)?;
        let f = plane.signed_distance(ev.point);
        if f.abs() <= 1e-11 {
            return Some((u, v, ev.point, f.abs()));
        }
        let gu = ev.du.dot(pn);
        let gv = ev.dv.dot(pn);
        let g_sq = gu * gu + gv * gv;
        if g_sq <= 1e-16 {
            return None;
        }
        let step_u = -f * gu / g_sq;
        let step_v = -f * gv / g_sq;
        let (nu, nv) = wrap_or_clamp(surf, u + step_u, v + step_v);
        u = nu;
        v = nv;
    }
    let ev = evaluate_surface_uv(brep, surf.surface, u, v)?;
    Some((u, v, ev.point, plane.signed_distance(ev.point).abs()))
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn newton_surface_surface(
    brep: &Brep,
    s1: &BoundedSurface,
    s2: &BoundedSurface,
    mut u1: f64,
    mut v1: f64,
    mut u2: f64,
    mut v2: f64,
    march_plane: Option<(Point3, Vec3)>,
) -> Option<(f64, f64, f64, f64, Point3, f64)> {
    for _ in 0..16 {
        let ev1 = evaluate_surface_uv(brep, s1.surface, u1, v1)?;
        let ev2 = evaluate_surface_uv(brep, s2.surface, u2, v2)?;
        let diff = Vec3::new(
            ev1.point.x - ev2.point.x,
            ev1.point.y - ev2.point.y,
            ev1.point.z - ev2.point.z,
        );
        let res = diff.len();
        if res <= 1e-10 {
            let mid = Point3::new(
                0.5 * (ev1.point.x + ev2.point.x),
                0.5 * (ev1.point.y + ev2.point.y),
                0.5 * (ev1.point.z + ev2.point.z),
            );
            return Some((u1, v1, u2, v2, mid, res));
        }

        let (p_target, dir) = march_plane.unwrap_or_else(|| {
            let t = ev1
                .normal
                .cross(ev2.normal)
                .normalized()
                .unwrap_or(Vec3::new(0.0, 0.0, 1.0));
            (ev1.point, t)
        });
        let f_plane = (ev1.point.x - p_target.x) * dir.x
            + (ev1.point.y - p_target.y) * dir.y
            + (ev1.point.z - p_target.z) * dir.z;

        let mut a = [
            [ev1.du.x, ev1.dv.x, -ev2.du.x, -ev2.dv.x],
            [ev1.du.y, ev1.dv.y, -ev2.du.y, -ev2.dv.y],
            [ev1.du.z, ev1.dv.z, -ev2.du.z, -ev2.dv.z],
            [ev1.du.dot(dir), ev1.dv.dot(dir), 0.0, 0.0],
        ];
        let mut b = [-diff.x, -diff.y, -diff.z, -f_plane];
        let delta = solve_4x4(&mut a, &mut b)?;

        let (nu1, nv1) = wrap_or_clamp(s1, u1 + delta[0], v1 + delta[1]);
        let (nu2, nv2) = wrap_or_clamp(s2, u2 + delta[2], v2 + delta[3]);
        u1 = nu1;
        v1 = nv1;
        u2 = nu2;
        v2 = nv2;
    }

    let ev1 = evaluate_surface_uv(brep, s1.surface, u1, v1)?;
    let ev2 = evaluate_surface_uv(brep, s2.surface, u2, v2)?;
    let res = ev1.point.dist(ev2.point);
    let mid = Point3::new(
        0.5 * (ev1.point.x + ev2.point.x),
        0.5 * (ev1.point.y + ev2.point.y),
        0.5 * (ev1.point.z + ev2.point.z),
    );
    Some((u1, v1, u2, v2, mid, res))
}

fn solve_4x4(a: &mut [[f64; 4]; 4], b: &mut [f64; 4]) -> Option<[f64; 4]> {
    for col in 0..4 {
        let mut pivot = col;
        let mut max_val = a[col][col].abs();
        for (row, r_vals) in a.iter().enumerate().skip(col + 1) {
            if r_vals[col].abs() > max_val {
                max_val = r_vals[col].abs();
                pivot = row;
            }
        }
        if max_val <= 1e-14 {
            return None;
        }
        if pivot != col {
            a.swap(col, pivot);
            b.swap(col, pivot);
        }
        let diag = a[col][col];
        for row in (col + 1)..4 {
            let factor = a[row][col] / diag;
            for k in col..4 {
                a[row][k] -= factor * a[col][k];
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = [0.0_f64; 4];
    for row in (0..4).rev() {
        let mut sum = b[row];
        for k in (row + 1)..4 {
            sum -= a[row][k] * x[k];
        }
        x[row] = sum / a[row][row];
    }
    Some(x)
}
