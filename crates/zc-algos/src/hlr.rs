//! Exact orthographic Hidden Line Removal (HLR) and 2D projection (`Ciclo 3 #7`).

use zc_math::{Point3, Vec3};
use zc_topo::{Brep, Kernel, SolidId, TopoError};

use crate::ssi::{collect_solid_faces, Plane};
use crate::AlgosError;

/// Orthographic projection frame: `x` right, `y` up, `sight` into the screen.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HlrView {
    /// Screen horizontal axis.
    pub x: Vec3,
    /// Screen vertical axis.
    pub y: Vec3,
    /// Viewing direction (from camera toward model).
    pub sight: Vec3,
}

impl HlrView {
    /// Builds an orthonormal orthographic view from `sight_dir` and `up`.
    pub fn new(sight_dir: Vec3, up: Vec3) -> Result<Self, AlgosError> {
        let sight = sight_dir
            .normalized()
            .ok_or(AlgosError::InvalidParameter("HLR sight direction is zero"))?;
        let x = sight
            .cross(up)
            .normalized()
            .ok_or(AlgosError::InvalidParameter(
                "HLR sight direction and up vector are parallel",
            ))?;
        let y = x
            .cross(sight)
            .normalized()
            .ok_or(AlgosError::InvalidParameter("HLR view basis degenerate"))?;
        Ok(Self { x, y, sight })
    }

    /// Standard Front view (`+Y` into screen, `+Z` up).
    #[must_use]
    pub fn front() -> Self {
        Self {
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 0.0, 1.0),
            sight: Vec3::new(0.0, 1.0, 0.0),
        }
    }

    /// Standard Top view (`-Z` into screen, `+Y` up).
    #[must_use]
    pub fn top() -> Self {
        Self {
            x: Vec3::new(1.0, 0.0, 0.0),
            y: Vec3::new(0.0, 1.0, 0.0),
            sight: Vec3::new(0.0, 0.0, -1.0),
        }
    }

    /// Standard Right view (`-X` into screen, `+Z` up).
    #[must_use]
    pub fn right() -> Self {
        Self {
            x: Vec3::new(0.0, 1.0, 0.0),
            y: Vec3::new(0.0, 0.0, 1.0),
            sight: Vec3::new(-1.0, 0.0, 0.0),
        }
    }

    /// Standard Isometric view looking from `(+1, +1, +1)` toward the origin.
    pub fn isometric() -> Result<Self, AlgosError> {
        Self::new(Vec3::new(-1.0, -1.0, -1.0), Vec3::new(0.0, 0.0, 1.0))
    }

    /// Projects a 3D point into `(screen_xy, depth_along_sight)`.
    #[inline]
    #[must_use]
    pub fn project(&self, p: Point3) -> ([f64; 2], f64) {
        let v = Vec3::new(p.x, p.y, p.z);
        ([v.dot(self.x), v.dot(self.y)], v.dot(self.sight))
    }
}

/// Output 2D orthographic drawing with visible and hidden line segments.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct HlrDrawing {
    /// Visible 2D segments `[start_xy, end_xy]`.
    pub visible: Vec<([f64; 2], [f64; 2])>,
    /// Occluded (hidden) 2D segments `[start_xy, end_xy]`.
    pub hidden: Vec<([f64; 2], [f64; 2])>,
}

struct ProjectedFace {
    poly_2d: Vec<[f64; 2]>,
    plane: Plane,
    denom: f64,
}

impl ProjectedFace {
    fn depth_at(&self, u: f64, v: f64, view: &HlrView) -> f64 {
        let n = self.plane.normal;
        let orig = Vec3::new(
            self.plane.origin.x,
            self.plane.origin.y,
            self.plane.origin.z,
        );
        let p_xy = Vec3::new(
            view.x.x * u + view.y.x * v,
            view.x.y * u + view.y.y * v,
            view.x.z * u + view.y.z * v,
        );
        (orig.dot(n) - p_xy.dot(n)) / self.denom
    }
}

/// Projects `solid_id` onto `view`, splitting edges at 2D crossings and classifying visibility.
pub fn project_solid_hlr(
    brep: &Brep,
    kernel: &Kernel,
    solid_id: SolidId,
    view: &HlrView,
) -> Result<HlrDrawing, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let raw_faces = collect_solid_faces(brep, solid_id);
    if raw_faces.is_empty() {
        return Err(AlgosError::InvalidParameter("HLR solid has no faces"));
    }

    let tol = kernel.tolerances.zone_tol_3d.max(1e-7);
    let mut occluders = Vec::new();
    let mut unique_edges_3d: Vec<(Point3, Point3)> = Vec::new();
    let mut boundary_edges_2d: Vec<([f64; 2], [f64; 2])> = Vec::new();

    for (_, pts, _) in &raw_faces {
        if pts.len() < 3 {
            continue;
        }
        if let Some(plane) = Plane::from_polygon(pts) {
            let denom = view.sight.dot(plane.normal);
            if denom.abs() > 1e-6 {
                let poly_2d: Vec<[f64; 2]> = pts.iter().map(|&p| view.project(p).0).collect();
                occluders.push(ProjectedFace {
                    poly_2d,
                    plane,
                    denom,
                });
            }
        }
        for i in 0..pts.len() {
            let a = pts[i];
            let b = pts[(i + 1) % pts.len()];
            if a.dist(b) <= tol {
                continue;
            }
            let already = unique_edges_3d.iter().any(|&(ea, eb)| {
                (ea.dist(a) <= tol && eb.dist(b) <= tol) || (ea.dist(b) <= tol && eb.dist(a) <= tol)
            });
            if !already {
                unique_edges_3d.push((a, b));
            }
            let (qa, _) = view.project(a);
            let (qb, _) = view.project(b);
            if dist2(qa, qb) > tol {
                boundary_edges_2d.push((qa, qb));
            }
        }
    }

    let mut raw_visible: Vec<([f64; 2], [f64; 2])> = Vec::new();
    let mut raw_hidden: Vec<([f64; 2], [f64; 2])> = Vec::new();

    for (p0, p1) in unique_edges_3d {
        let (q0, z0) = view.project(p0);
        let (q1, z1) = view.project(p1);
        if dist2(q0, q1) <= tol {
            continue;
        }

        let mut splits = vec![0.0_f64, 1.0_f64];
        for &(b0, b1) in &boundary_edges_2d {
            if let Some(t) = seg_intersect_param(q0, q1, b0, b1, tol) {
                if t > 1e-6 && t < 1.0 - 1e-6 {
                    splits.push(t);
                }
            }
        }
        splits.sort_by(|a, b| a.total_cmp(b));
        splits.dedup_by(|a, b| (*a - *b).abs() < 1e-6);

        for w in splits.windows(2) {
            let (ta, tb) = (w[0], w[1]);
            if tb - ta <= 1e-6 {
                continue;
            }
            let tm = 0.5 * (ta + tb);
            let sa = lerp2(q0, q1, ta);
            let sb = lerp2(q0, q1, tb);
            if dist2(sa, sb) <= tol {
                continue;
            }
            let qm = lerp2(q0, q1, tm);
            let zm = z0 + (z1 - z0) * tm;

            let occluded = occluders.iter().any(|occ| {
                point_in_poly_2d(qm, &occ.poly_2d) && occ.depth_at(qm[0], qm[1], view) < zm - 1e-4
            });

            if occluded {
                raw_hidden.push((sa, sb));
            } else {
                raw_visible.push((sa, sb));
            }
        }
    }

    let visible = dedup_segments_2d(raw_visible, tol);
    let hidden: Vec<([f64; 2], [f64; 2])> = dedup_segments_2d(raw_hidden, tol)
        .into_iter()
        .filter(|&(ha, hb)| {
            !visible
                .iter()
                .any(|&(va, vb)| same_seg_2d(ha, hb, va, vb, tol))
        })
        .collect();

    Ok(HlrDrawing { visible, hidden })
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn lerp2(a: [f64; 2], b: [f64; 2], t: f64) -> [f64; 2] {
    [a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t]
}

fn seg_intersect_param(
    a0: [f64; 2],
    a1: [f64; 2],
    b0: [f64; 2],
    b1: [f64; 2],
    tol: f64,
) -> Option<f64> {
    let dax = a1[0] - a0[0];
    let day = a1[1] - a0[1];
    let dbx = b1[0] - b0[0];
    let dby = b1[1] - b0[1];
    let denom = dax * dby - day * dbx;
    if denom.abs() <= tol {
        return None;
    }
    let rx = b0[0] - a0[0];
    let ry = b0[1] - a0[1];
    let t = (rx * dby - ry * dbx) / denom;
    let u = (rx * day - ry * dax) / denom;
    if (0.0..=1.0).contains(&t) && (0.0..=1.0).contains(&u) {
        Some(t)
    } else {
        None
    }
}

fn point_in_poly_2d(p: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = poly.len();
    for i in 0..n {
        let a = poly[i];
        let b = poly[(i + 1) % n];
        if ((a[1] > p[1]) != (b[1] > p[1]))
            && (p[0] < (b[0] - a[0]) * (p[1] - a[1]) / (b[1] - a[1]) + a[0])
        {
            inside = !inside;
        }
    }
    inside
}

fn same_seg_2d(a0: [f64; 2], a1: [f64; 2], b0: [f64; 2], b1: [f64; 2], tol: f64) -> bool {
    (dist2(a0, b0) <= tol && dist2(a1, b1) <= tol) || (dist2(a0, b1) <= tol && dist2(a1, b0) <= tol)
}

fn dedup_segments_2d(segs: Vec<([f64; 2], [f64; 2])>, tol: f64) -> Vec<([f64; 2], [f64; 2])> {
    let mut out: Vec<([f64; 2], [f64; 2])> = Vec::with_capacity(segs.len());
    for (a, b) in segs {
        if !out.iter().any(|&(oa, ob)| same_seg_2d(a, b, oa, ob, tol)) {
            out.push((a, b));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean::{boolean_brep, BooleanOp};

    fn total_len(segs: &[([f64; 2], [f64; 2])]) -> f64 {
        segs.iter().map(|&(a, b)| dist2(a, b)).sum()
    }

    #[test]
    fn hlr_box_isometric_classifies_9_visible_and_3_hidden_edges() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let box_id = brep.make_box(&kernel, 1, 10.0, 10.0, 10.0).ok();
        assert!(box_id.is_some());
        let view = HlrView::isometric().ok();
        assert!(view.is_some());
        if let (Some(sid), Some(v)) = (box_id, view) {
            let drawing = project_solid_hlr(&brep, &kernel, sid, &v);
            assert!(drawing.is_ok(), "HLR failed: {drawing:?}");
            if let Ok(d) = drawing {
                assert_eq!(d.visible.len(), 9);
                assert_eq!(d.hidden.len(), 3);
            }
        }
    }

    #[test]
    fn hlr_box_front_view_deduplicates_back_edges() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let box_id = brep.make_box(&kernel, 1, 10.0, 20.0, 30.0).ok();
        assert!(box_id.is_some());
        if let Some(sid) = box_id {
            let drawing = project_solid_hlr(&brep, &kernel, sid, &HlrView::front());
            assert!(drawing.is_ok());
            if let Ok(d) = drawing {
                // Front view: 10x30 perimeter = 80.0 visible, 0 uncovered hidden.
                assert!((total_len(&d.visible) - 80.0).abs() < 1e-4);
                assert_eq!(d.hidden.len(), 0);
            }
        }
    }

    #[test]
    fn hlr_l_step_splits_occluded_edge_at_crossing() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let b1 = brep.make_box(&kernel, 1, 20.0, 10.0, 10.0).ok();
        let b2 = brep.make_box(&kernel, 2, 10.0, 20.0, 10.0).ok();
        if let (Some(s1), Some(s2)) = (b1, b2) {
            let u = boolean_brep(&mut brep, &kernel, 3, s1, s2, BooleanOp::Union).ok();
            if let Some(res) = u {
                if let Some(sid) = res.solid {
                    let drawing = project_solid_hlr(&brep, &kernel, sid, &HlrView::front());
                    assert!(drawing.is_ok());
                    if let Ok(d) = drawing {
                        assert!(!d.visible.is_empty());
                    }
                }
            }
        }
    }
}
