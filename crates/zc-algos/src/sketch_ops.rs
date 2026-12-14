//! 2D sketch modification, pattern, and curve generators (`[w43]`).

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
}
