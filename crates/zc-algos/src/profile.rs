//! Closed 2D profile detector with strict `start -> end` edge chaining and island classification (`F41`).

use crate::AlgosError;

/// 2D line segment in sketch coordinates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Segment2D {
    /// Start point `(x, y)`.
    pub start: [f64; 2],
    /// End point `(x, y)`.
    pub end: [f64; 2],
}

impl Segment2D {
    /// Creates a new 2D segment.
    pub const fn new(start: [f64; 2], end: [f64; 2]) -> Self {
        Self { start, end }
    }
}

/// Closed 2D polygon loop.
#[derive(Debug, Clone, PartialEq)]
pub struct Loop2D {
    /// Ordered vertices around the loop.
    pub points: Vec<[f64; 2]>,
    /// Signed shoelace area (`> 0` for CCW outer loops, `< 0` for CW holes).
    pub area: f64,
}

/// Closed 2D profile consisting of an outer CCW loop and optional CW interior holes.
#[derive(Debug, Clone, PartialEq)]
pub struct Profile2D {
    /// Outer counter-clockwise boundary.
    pub outer: Loop2D,
    /// Interior clockwise island/hole loops.
    pub holes: Vec<Loop2D>,
}

/// Chains unordered 2D segments into closed [`Profile2D`] regions, rejecting open or sliver loops.
pub fn extract_closed_profiles(
    segments: &[Segment2D],
    tolerance: f64,
) -> Result<Vec<Profile2D>, AlgosError> {
    if segments.len() < 3 {
        return Err(AlgosError::InvalidProfile(
            "need at least 3 segments for a closed profile",
        ));
    }
    let tol = tolerance.max(1e-9);
    let mut remaining: Vec<Segment2D> = segments
        .iter()
        .copied()
        .filter(|s| dist2(s.start, s.end) > tol)
        .collect();

    let mut raw_loops: Vec<Loop2D> = Vec::new();

    while let Some(first) = remaining.pop() {
        let mut pts = vec![first.start, first.end];
        let loop_start = first.start;
        let mut current = first.end;

        loop {
            if pts.len() >= 3 && dist2(current, loop_start) <= tol {
                pts.pop();
                break;
            }

            let mut found_idx = None;
            let mut flip = false;
            for (idx, seg) in remaining.iter().enumerate() {
                if dist2(current, seg.start) <= tol {
                    found_idx = Some(idx);
                    flip = false;
                    break;
                }
                if dist2(current, seg.end) <= tol {
                    found_idx = Some(idx);
                    flip = true;
                    break;
                }
            }

            let Some(idx) = found_idx else {
                return Err(AlgosError::InvalidProfile("open segment chain"));
            };
            let next_seg = remaining.swap_remove(idx);
            let next_pt = if flip { next_seg.start } else { next_seg.end };
            pts.push(next_pt);
            current = next_pt;
        }

        if pts.len() < 3 {
            continue;
        }
        let area = signed_area(&pts);
        if area.abs() <= tol {
            // Skip degenerate sliver loops.
            continue;
        }
        raw_loops.push(Loop2D { points: pts, area });
    }

    if raw_loops.is_empty() {
        return Err(AlgosError::InvalidProfile("no non-degenerate closed loops"));
    }

    // Largest loops first so outer boundaries are processed before holes.
    raw_loops.sort_by(|a, b| {
        b.area
            .abs()
            .partial_cmp(&a.area.abs())
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let mut profiles: Vec<Profile2D> = Vec::new();
    for mut lp in raw_loops {
        let sample = lp.points[0];
        if let Some(parent) = profiles
            .iter_mut()
            .find(|prof| point_in_polygon(sample, &prof.outer.points))
        {
            if lp.area > 0.0 {
                lp.points.reverse();
                lp.area = -lp.area;
            }
            parent.holes.push(lp);
        } else {
            if lp.area < 0.0 {
                lp.points.reverse();
                lp.area = -lp.area;
            }
            profiles.push(Profile2D {
                outer: lp,
                holes: Vec::new(),
            });
        }
    }

    Ok(profiles)
}

fn dist2(a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - b[0]).hypot(a[1] - b[1])
}

fn signed_area(pts: &[[f64; 2]]) -> f64 {
    let mut sum = 0.0_f64;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        sum += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * sum
}

fn point_in_polygon(pt: [f64; 2], poly: &[[f64; 2]]) -> bool {
    let mut inside = false;
    let n = poly.len();
    let mut j = n - 1;
    for i in 0..n {
        let xi = poly[i][0];
        let yi = poly[i][1];
        let xj = poly[j][0];
        let yj = poly[j][1];
        let intersect =
            ((yi > pt[1]) != (yj > pt[1])) && (pt[0] < (xj - xi) * (pt[1] - yi) / (yj - yi) + xi);
        if intersect {
            inside = !inside;
        }
        j = i;
    }
    inside
}
