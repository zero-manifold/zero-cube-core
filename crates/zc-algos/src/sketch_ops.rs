//! 2D sketch modification, pattern, and curve generators.

use std::f64::consts::TAU;

use crate::{AlgosError, Segment2D};

/// Generates a closed polyline approximation of an axis-aligned 2D ellipse.
pub fn ellipse_segments_2d(center: [f64; 2], rx: f64, ry: f64, samples: usize) -> Vec<Segment2D> {
    if !rx.is_finite() || !ry.is_finite() || rx <= 0.0 || ry <= 0.0 {
        return Vec::new();
    }
    let n = samples.clamp(8, 256);
    let mut segs = Vec::with_capacity(n);
    for i in 0..n {
        let a0 = (i as f64 / n as f64) * TAU;
        let a1 = ((i + 1) as f64 / n as f64) * TAU;
        segs.push(Segment2D::new(
            [center[0] + rx * a0.cos(), center[1] + ry * a0.sin()],
            [center[0] + rx * a1.cos(), center[1] + ry * a1.sin()],
        ));
    }
    segs
}

/// Offsets a closed 2D polygon loop outward (`distance > 0`) or inward (`distance < 0`).
pub fn offset_polygon_2d(points: &[[f64; 2]], distance: f64) -> Result<Vec<[f64; 2]>, AlgosError> {
    if points.len() < 3 || !distance.is_finite() {
        return Err(AlgosError::InvalidProfile(
            "offset requires at least 3 polygon vertices and finite distance",
        ));
    }
    // Signed area > 0 means CCW; outward normal for CCW edge (dx, dy) is (dy, -dx).
    let mut area2 = 0.0_f64;
    let n = points.len();
    for i in 0..n {
        let a = points[i];
        let b = points[(i + 1) % n];
        area2 += a[0] * b[1] - b[0] * a[1];
    }
    let sign = if area2 >= 0.0 { 1.0 } else { -1.0 };

    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let prev = points[(i + n - 1) % n];
        let curr = points[i];
        let next = points[(i + 1) % n];

        let e1 = [curr[0] - prev[0], curr[1] - prev[1]];
        let e2 = [next[0] - curr[0], next[1] - curr[1]];
        let l1 = e1[0].hypot(e1[1]);
        let l2 = e2[0].hypot(e2[1]);
        if l1 <= 1e-9 || l2 <= 1e-9 {
            return Err(AlgosError::InvalidProfile("degenerate polygon edge"));
        }
        let n1 = [sign * e1[1] / l1, -sign * e1[0] / l1];
        let n2 = [sign * e2[1] / l2, -sign * e2[0] / l2];

        let bis = [n1[0] + n2[0], n1[1] + n2[1]];
        let denom = bis[0] * n1[0] + bis[1] * n1[1];
        if denom.abs() <= 1e-6 {
            out.push([curr[0] + distance * n1[0], curr[1] + distance * n1[1]]);
        } else {
            let scale = (distance / denom).clamp(-distance.abs() * 4.0, distance.abs() * 4.0);
            out.push([curr[0] + scale * bis[0], curr[1] + scale * bis[1]]);
        }
    }
    Ok(out)
}

/// Mirrors 2D segments across the line passing through `axis_origin` along `axis_dir`.
pub fn mirror_segments_2d(
    segments: &[Segment2D],
    axis_origin: [f64; 2],
    axis_dir: [f64; 2],
) -> Vec<Segment2D> {
    let len = axis_dir[0].hypot(axis_dir[1]);
    if len <= 1e-12 {
        return Vec::new();
    }
    let ux = axis_dir[0] / len;
    let uy = axis_dir[1] / len;
    let reflect = |p: [f64; 2]| -> [f64; 2] {
        let vx = p[0] - axis_origin[0];
        let vy = p[1] - axis_origin[1];
        let proj = vx * ux + vy * uy;
        let rx = 2.0 * proj * ux - vx;
        let ry = 2.0 * proj * uy - vy;
        [axis_origin[0] + rx, axis_origin[1] + ry]
    };
    segments
        .iter()
        .map(|s| Segment2D::new(reflect(s.start), reflect(s.end)))
        .collect()
}

/// Replicates 2D segments linearly (`count` total instances including original).
pub fn linear_pattern_segments_2d(
    segments: &[Segment2D],
    dx: f64,
    dy: f64,
    count: usize,
) -> Vec<Segment2D> {
    let c = count.clamp(1, 100);
    let mut out = Vec::with_capacity(segments.len() * c);
    for k in 0..c {
        let ox = (k as f64) * dx;
        let oy = (k as f64) * dy;
        for s in segments {
            out.push(Segment2D::new(
                [s.start[0] + ox, s.start[1] + oy],
                [s.end[0] + ox, s.end[1] + oy],
            ));
        }
    }
    out
}

/// Replicates 2D segments circularly around `center` (`count` instances over `total_angle_rad`).
pub fn circular_pattern_segments_2d(
    segments: &[Segment2D],
    center: [f64; 2],
    count: usize,
    total_angle_rad: f64,
) -> Vec<Segment2D> {
    let c = count.clamp(1, 100);
    let mut out = Vec::with_capacity(segments.len() * c);
    let step = if c > 1 {
        if (total_angle_rad.abs() - TAU).abs() < 1e-6 {
            total_angle_rad / (c as f64)
        } else {
            total_angle_rad / ((c - 1) as f64)
        }
    } else {
        0.0
    };
    for k in 0..c {
        let (sin_a, cos_a) = ((k as f64) * step).sin_cos();
        let rot = |p: [f64; 2]| -> [f64; 2] {
            let x = p[0] - center[0];
            let y = p[1] - center[1];
            [
                center[0] + x * cos_a - y * sin_a,
                center[1] + x * sin_a + y * cos_a,
            ]
        };
        for s in segments {
            out.push(Segment2D::new(rot(s.start), rot(s.end)));
        }
    }
    out
}

fn line_intersection_2d(
    p1: [f64; 2],
    d1: [f64; 2],
    p2: [f64; 2],
    d2: [f64; 2],
) -> Option<(f64, f64)> {
    let denom = d1[0] * d2[1] - d1[1] * d2[0];
    if denom.abs() <= 1e-9 {
        return None;
    }
    let rx = p2[0] - p1[0];
    let ry = p2[1] - p1[1];
    let t = (rx * d2[1] - ry * d2[0]) / denom;
    let u = (rx * d1[1] - ry * d1[0]) / denom;
    Some((t, u))
}

/// Trims `target` against `cutters`, removing the sub-segment closest to `pick_point`.
pub fn trim_segment_2d(
    target: Segment2D,
    cutters: &[Segment2D],
    pick_point: [f64; 2],
) -> Result<Vec<Segment2D>, AlgosError> {
    let d1 = [
        target.end[0] - target.start[0],
        target.end[1] - target.start[1],
    ];
    let len2 = d1[0] * d1[0] + d1[1] * d1[1];
    if !len2.is_finite() || len2 <= 1e-12 {
        return Err(AlgosError::InvalidProfile("degenerate target segment"));
    }

    let mut params = vec![0.0_f64, 1.0_f64];
    for c in cutters {
        let d2 = [c.end[0] - c.start[0], c.end[1] - c.start[1]];
        if let Some((t, u)) = line_intersection_2d(target.start, d1, c.start, d2) {
            if t > 1e-6 && t < 1.0 - 1e-6 && (-1e-6..=1.0 + 1e-6).contains(&u) {
                params.push(t);
            }
        }
    }
    params.sort_by(|a, b| a.total_cmp(b));
    params.dedup_by(|a, b| (*a - *b).abs() <= 1e-6);

    if params.len() <= 2 {
        return Ok(Vec::new());
    }

    let t_pick = (((pick_point[0] - target.start[0]) * d1[0]
        + (pick_point[1] - target.start[1]) * d1[1])
        / len2)
        .clamp(0.0, 1.0);

    let mut remove_idx = params.len() - 2;
    for (idx, w) in params.windows(2).enumerate() {
        if t_pick >= w[0] - 1e-9 && t_pick <= w[1] + 1e-9 {
            remove_idx = idx;
            break;
        }
    }

    let eval = |t: f64| -> [f64; 2] { [target.start[0] + t * d1[0], target.start[1] + t * d1[1]] };
    let mut out = Vec::with_capacity(params.len() - 2);
    for (idx, w) in params.windows(2).enumerate() {
        if idx != remove_idx && (w[1] - w[0]) > 1e-6 {
            out.push(Segment2D::new(eval(w[0]), eval(w[1])));
        }
    }
    Ok(out)
}

/// Extends `target` from its `end` (`from_end = true`) or `start` (`from_end = false`)
/// until it hits the nearest segment in `boundaries` within `max_reach`.
pub fn extend_segment_2d(
    target: Segment2D,
    boundaries: &[Segment2D],
    from_end: bool,
    max_reach: f64,
) -> Result<Segment2D, AlgosError> {
    if !max_reach.is_finite() || max_reach <= 1e-6 {
        return Err(AlgosError::InvalidParameter(
            "max_reach must be finite and positive",
        ));
    }
    let dx = target.end[0] - target.start[0];
    let dy = target.end[1] - target.start[1];
    let len = dx.hypot(dy);
    if !len.is_finite() || len <= 1e-9 {
        return Err(AlgosError::InvalidProfile("degenerate target segment"));
    }

    let (origin, dir) = if from_end {
        (target.end, [dx / len, dy / len])
    } else {
        (target.start, [-dx / len, -dy / len])
    };

    let mut best_s: Option<f64> = None;
    for b in boundaries {
        let d2 = [b.end[0] - b.start[0], b.end[1] - b.start[1]];
        if let Some((s, u)) = line_intersection_2d(origin, dir, b.start, d2) {
            if s > 1e-6 && s <= max_reach && (-1e-6..=1.0 + 1e-6).contains(&u) {
                best_s = Some(match best_s {
                    Some(prev) => prev.min(s),
                    None => s,
                });
            }
        }
    }

    let Some(hit_s) = best_s else {
        return Err(AlgosError::InvalidParameter(
            "no boundary intersection within reach",
        ));
    };
    let hit = [origin[0] + hit_s * dir[0], origin[1] + hit_s * dir[1]];
    if from_end {
        Ok(Segment2D::new(target.start, hit))
    } else {
        Ok(Segment2D::new(hit, target.end))
    }
}

struct CornerFrame2D {
    corner: [f64; 2],
    far_a: [f64; 2],
    far_b: [f64; 2],
    ua: [f64; 2],
    ub: [f64; 2],
    len_a: f64,
    len_b: f64,
}

fn corner_frame_2d(seg_a: Segment2D, seg_b: Segment2D) -> Result<CornerFrame2D, AlgosError> {
    let da = [seg_a.end[0] - seg_a.start[0], seg_a.end[1] - seg_a.start[1]];
    let db = [seg_b.end[0] - seg_b.start[0], seg_b.end[1] - seg_b.start[1]];
    let la = da[0].hypot(da[1]);
    let lb = db[0].hypot(db[1]);
    if la <= 1e-9 || lb <= 1e-9 {
        return Err(AlgosError::InvalidProfile("degenerate corner segment"));
    }
    let Some((t, _)) = line_intersection_2d(seg_a.start, da, seg_b.start, db) else {
        return Err(AlgosError::InvalidProfile(
            "parallel or collinear corner segments",
        ));
    };
    let corner = [seg_a.start[0] + t * da[0], seg_a.start[1] + t * da[1]];

    let dist = |p: [f64; 2]| (p[0] - corner[0]).hypot(p[1] - corner[1]);
    let far_a = if dist(seg_a.start) >= dist(seg_a.end) {
        seg_a.start
    } else {
        seg_a.end
    };
    let far_b = if dist(seg_b.start) >= dist(seg_b.end) {
        seg_b.start
    } else {
        seg_b.end
    };
    let len_a = dist(far_a);
    let len_b = dist(far_b);
    if len_a <= 1e-9 || len_b <= 1e-9 {
        return Err(AlgosError::InvalidProfile("corner arm has zero length"));
    }
    let ua = [
        (far_a[0] - corner[0]) / len_a,
        (far_a[1] - corner[1]) / len_a,
    ];
    let ub = [
        (far_b[0] - corner[0]) / len_b,
        (far_b[1] - corner[1]) / len_b,
    ];
    Ok(CornerFrame2D {
        corner,
        far_a,
        far_b,
        ua,
        ub,
        len_a,
        len_b,
    })
}

/// Rounds the 2D corner between `seg_a` and `seg_b` with a circular arc of `radius`.
pub fn fillet_corner_2d(
    seg_a: Segment2D,
    seg_b: Segment2D,
    radius: f64,
    arc_samples: usize,
) -> Result<Vec<Segment2D>, AlgosError> {
    if !radius.is_finite() || radius <= 1e-6 {
        return Err(AlgosError::InvalidParameter(
            "fillet radius must be finite and positive",
        ));
    }
    let CornerFrame2D {
        corner,
        far_a,
        far_b,
        ua,
        ub,
        len_a,
        len_b,
    } = corner_frame_2d(seg_a, seg_b)?;
    let dot = (ua[0] * ub[0] + ua[1] * ub[1]).clamp(-1.0, 1.0);
    let half_angle = dot.acos() * 0.5;
    let sin_h = half_angle.sin();
    let tan_h = half_angle.tan();
    if sin_h <= 1e-6 || tan_h <= 1e-6 {
        return Err(AlgosError::InvalidProfile("straight or zero-angle corner"));
    }
    let trim_dist = radius / tan_h;
    if trim_dist >= len_a - 1e-6 || trim_dist >= len_b - 1e-6 {
        return Err(AlgosError::InvalidParameter(
            "fillet radius exceeds available corner arm length",
        ));
    }

    let ta = [corner[0] + trim_dist * ua[0], corner[1] + trim_dist * ua[1]];
    let tb = [corner[0] + trim_dist * ub[0], corner[1] + trim_dist * ub[1]];
    let bis_raw = [ua[0] + ub[0], ua[1] + ub[1]];
    let bis_len = bis_raw[0].hypot(bis_raw[1]);
    if bis_len <= 1e-9 {
        return Err(AlgosError::InvalidProfile("degenerate corner bisector"));
    }
    let center_dist = radius / sin_h;
    let center = [
        corner[0] + center_dist * (bis_raw[0] / bis_len),
        corner[1] + center_dist * (bis_raw[1] / bis_len),
    ];

    let ang_a = (ta[1] - center[1]).atan2(ta[0] - center[0]);
    let ang_b = (tb[1] - center[1]).atan2(tb[0] - center[0]);
    let mut delta = ang_b - ang_a;
    while delta > std::f64::consts::PI {
        delta -= TAU;
    }
    while delta < -std::f64::consts::PI {
        delta += TAU;
    }

    let n = arc_samples.clamp(4, 64);
    let mut out = Vec::with_capacity(n + 2);
    out.push(Segment2D::new(far_a, ta));
    let mut prev = ta;
    for i in 1..=n {
        let pt = if i == n {
            tb
        } else {
            let a = ang_a + delta * (i as f64 / n as f64);
            [center[0] + radius * a.cos(), center[1] + radius * a.sin()]
        };
        out.push(Segment2D::new(prev, pt));
        prev = pt;
    }
    out.push(Segment2D::new(tb, far_b));
    Ok(out)
}

/// Bevels the 2D corner between `seg_a` and `seg_b` symmetrically at `distance` from the vertex.
pub fn chamfer_corner_2d(
    seg_a: Segment2D,
    seg_b: Segment2D,
    distance: f64,
) -> Result<Vec<Segment2D>, AlgosError> {
    if !distance.is_finite() || distance <= 1e-6 {
        return Err(AlgosError::InvalidParameter(
            "chamfer distance must be finite and positive",
        ));
    }
    let CornerFrame2D {
        corner,
        far_a,
        far_b,
        ua,
        ub,
        len_a,
        len_b,
    } = corner_frame_2d(seg_a, seg_b)?;
    if distance >= len_a - 1e-6 || distance >= len_b - 1e-6 {
        return Err(AlgosError::InvalidParameter(
            "chamfer distance exceeds available corner arm length",
        ));
    }
    let ca = [corner[0] + distance * ua[0], corner[1] + distance * ua[1]];
    let cb = [corner[0] + distance * ub[0], corner[1] + distance * ub[1]];
    Ok(vec![
        Segment2D::new(far_a, ca),
        Segment2D::new(ca, cb),
        Segment2D::new(cb, far_b),
    ])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offset_mirror_patterns_and_ellipse_behave_exactly() {
        let sq = vec![[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0]];
        let off = offset_polygon_2d(&sq, 2.0);
        assert!(off.is_ok());
        if let Ok(pts) = off {
            assert_eq!(pts[0], [-2.0, -2.0]);
            assert_eq!(pts[2], [12.0, 12.0]);
        }

        let segs = vec![Segment2D::new([2.0, 1.0], [5.0, 1.0])];
        let mir = mirror_segments_2d(&segs, [0.0, 0.0], [0.0, 1.0]);
        assert!((mir[0].start[0] + 2.0).abs() < 1e-9);
        assert!((mir[0].end[0] + 5.0).abs() < 1e-9);

        let lin = linear_pattern_segments_2d(&segs, 10.0, 0.0, 3);
        assert_eq!(lin.len(), 3);
        assert!((lin[2].start[0] - 22.0).abs() < 1e-9);

        let circ = circular_pattern_segments_2d(&segs, [0.0, 0.0], 4, TAU);
        assert_eq!(circ.len(), 4);

        let ell = ellipse_segments_2d([0.0, 0.0], 10.0, 5.0, 32);
        assert_eq!(ell.len(), 32);
    }

    #[test]
    fn trim_and_extend_2d_exact_intersections() {
        let target = Segment2D::new([0.0, 0.0], [10.0, 0.0]);
        let cutter = Segment2D::new([6.0, -5.0], [6.0, 5.0]);
        let trimmed = trim_segment_2d(target, &[cutter], [8.0, 0.0]);
        assert!(trimmed.is_ok());
        if let Ok(rem) = trimmed {
            assert_eq!(rem.len(), 1);
            assert!((rem[0].start[0] - 0.0).abs() < 1e-6);
            assert!((rem[0].end[0] - 6.0).abs() < 1e-6);
        }

        let short = Segment2D::new([0.0, 0.0], [4.0, 0.0]);
        let wall = Segment2D::new([10.0, -5.0], [10.0, 5.0]);
        let extended = extend_segment_2d(short, &[wall], true, 50.0);
        assert!(extended.is_ok());
        if let Ok(ext) = extended {
            assert!((ext.end[0] - 10.0).abs() < 1e-6);
            assert!(ext.end[1].abs() < 1e-6);
        }
    }

    #[test]
    fn fillet_and_chamfer_corner_2d_exact_oracle() {
        let seg_a = Segment2D::new([0.0, 0.0], [10.0, 0.0]);
        let seg_b = Segment2D::new([10.0, 0.0], [10.0, 10.0]);

        let filleted = fillet_corner_2d(seg_a, seg_b, 2.0, 12);
        assert!(filleted.is_ok());
        if let Ok(segs) = filleted {
            assert_eq!(segs.len(), 14);
            assert!((segs[0].end[0] - 8.0).abs() < 1e-6);
            assert!(segs[0].end[1].abs() < 1e-6);
            assert!((segs[13].start[0] - 10.0).abs() < 1e-6);
            assert!((segs[13].start[1] - 2.0).abs() < 1e-6);
            // Verify every arc point lies on the circle centered at (8, 2) with radius 2.
            for s in &segs[1..13] {
                let r = (s.end[0] - 8.0).hypot(s.end[1] - 2.0);
                assert!((r - 2.0).abs() < 1e-6, "arc radius drift: {r}");
            }
        }

        let chamfered = chamfer_corner_2d(seg_a, seg_b, 3.0);
        assert!(chamfered.is_ok());
        if let Ok(segs) = chamfered {
            assert_eq!(segs.len(), 3);
            assert!((segs[1].start[0] - 7.0).abs() < 1e-6);
            assert!(segs[1].start[1].abs() < 1e-6);
            assert!((segs[1].end[0] - 10.0).abs() < 1e-6);
            assert!((segs[1].end[1] - 3.0).abs() < 1e-6);
        }

        // Reject oversized fillet and collinear corners.
        assert!(fillet_corner_2d(seg_a, seg_b, 12.0, 8).is_err());
        let collinear = Segment2D::new([10.0, 0.0], [20.0, 0.0]);
        assert!(chamfer_corner_2d(seg_a, collinear, 2.0).is_err());
    }
}
