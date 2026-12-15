//! `f64` ear-clipping and hole-bridging triangulation for planar B-Rep faces with `inner_loops`.

use zc_math::{Point3, Vec3};

/// Triangulates a planar 3D polygon with zero or more `inner_loops` (holes) using
/// an orthonormal `(u, v)` projection in `f64`, hole-bridging, and ear clipping.
/// Returns triangle vertex triplets `(p0, p1, p2)` in original 3D coordinates.
pub fn triangulate_planar_face(outer: &[Point3], holes: &[Vec<Point3>]) -> Vec<[Point3; 3]> {
    if outer.len() < 3 {
        return Vec::new();
    }
    let normal = newell_normal(outer);
    let len = normal.len();
    if len <= 1e-12 {
        return Vec::new();
    }
    let n = Vec3::new(normal.x / len, normal.y / len, normal.z / len);
    let ref_axis = if n.x.abs() < 0.9 {
        Vec3::new(1.0, 0.0, 0.0)
    } else {
        Vec3::new(0.0, 1.0, 0.0)
    };
    let u = n
        .cross(ref_axis)
        .normalized()
        .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
    let v = n.cross(u).normalized().unwrap_or(Vec3::new(0.0, 1.0, 0.0));
    let origin = outer[0];

    let project = |p: Point3| -> [f64; 2] {
        let d = Vec3::new(p.x - origin.x, p.y - origin.y, p.z - origin.z);
        [d.dot(u), d.dot(v)]
    };

    let mut ring3d: Vec<Point3> = outer.to_vec();
    let mut ring2d: Vec<[f64; 2]> = ring3d.iter().copied().map(project).collect();
    if signed_area_2d(&ring2d) < 0.0 {
        ring3d.reverse();
        ring2d.reverse();
    }

    // Bridge each hole into the outer ring (rightmost hole vertex -> visible outer vertex).
    let mut sorted_holes: Vec<(f64, Vec<Point3>, Vec<[f64; 2]>)> = holes
        .iter()
        .filter(|h| h.len() >= 3)
        .map(|h| {
            let mut h3 = h.clone();
            let mut h2: Vec<[f64; 2]> = h3.iter().copied().map(project).collect();
            if signed_area_2d(&h2) > 0.0 {
                h3.reverse();
                h2.reverse();
            }
            let max_x = h2.iter().map(|p| p[0]).fold(f64::NEG_INFINITY, f64::max);
            (max_x, h3, h2)
        })
        .collect();
    sorted_holes.sort_by(|a, b| b.0.total_cmp(&a.0));

    for (_, h3, h2) in sorted_holes {
        if let Some((hole_idx, outer_idx)) = find_bridge(&ring2d, &h2) {
            let m = h3.len();
            let mut merged3 = Vec::with_capacity(ring3d.len() + m + 2);
            let mut merged2 = Vec::with_capacity(ring2d.len() + m + 2);
            merged3.extend_from_slice(&ring3d[..=outer_idx]);
            merged2.extend_from_slice(&ring2d[..=outer_idx]);
            for k in 0..=m {
                let idx = (hole_idx + k) % m;
                merged3.push(h3[idx]);
                merged2.push(h2[idx]);
            }
            merged3.push(ring3d[outer_idx]);
            merged2.push(ring2d[outer_idx]);
            if outer_idx + 1 < ring3d.len() {
                merged3.extend_from_slice(&ring3d[outer_idx + 1..]);
                merged2.extend_from_slice(&ring2d[outer_idx + 1..]);
            }
            ring3d = merged3;
            ring2d = merged2;
        }
    }

    ear_clip(&ring3d, &ring2d)
}

fn newell_normal(pts: &[Point3]) -> Vec3 {
    let mut nx = 0.0;
    let mut ny = 0.0;
    let mut nz = 0.0;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        nx += (a.y - b.y) * (a.z + b.z);
        ny += (a.z - b.z) * (a.x + b.x);
        nz += (a.x - b.x) * (a.y + b.y);
    }
    Vec3::new(nx, ny, nz)
}

fn signed_area_2d(pts: &[[f64; 2]]) -> f64 {
    let mut sum = 0.0;
    for i in 0..pts.len() {
        let a = pts[i];
        let b = pts[(i + 1) % pts.len()];
        sum += a[0] * b[1] - b[0] * a[1];
    }
    0.5 * sum
}

fn cross_2d(o: [f64; 2], a: [f64; 2], b: [f64; 2]) -> f64 {
    (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
}

fn point_in_tri(p: [f64; 2], a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> bool {
    let c1 = cross_2d(a, b, p);
    let c2 = cross_2d(b, c, p);
    let c3 = cross_2d(c, a, p);
    c1 >= -1e-10 && c2 >= -1e-10 && c3 >= -1e-10
}

fn segments_intersect_strict(a: [f64; 2], b: [f64; 2], c: [f64; 2], d: [f64; 2]) -> bool {
    let d1 = cross_2d(c, d, a);
    let d2 = cross_2d(c, d, b);
    let d3 = cross_2d(a, b, c);
    let d4 = cross_2d(a, b, d);
    ((d1 > 1e-10 && d2 < -1e-10) || (d1 < -1e-10 && d2 > 1e-10))
        && ((d3 > 1e-10 && d4 < -1e-10) || (d3 < -1e-10 && d4 > 1e-10))
}

fn find_bridge(outer: &[[f64; 2]], hole: &[[f64; 2]]) -> Option<(usize, usize)> {
    let hole_idx = hole
        .iter()
        .enumerate()
        .max_by(|a, b| a.1[0].total_cmp(&b.1[0]))?
        .0;
    let m = hole[hole_idx];
    let mut best: Option<(usize, f64)> = None;
    for (i, &p) in outer.iter().enumerate() {
        let mut clear = true;
        for j in 0..outer.len() {
            let a = outer[j];
            let b = outer[(j + 1) % outer.len()];
            if j != i && (j + 1) % outer.len() != i && segments_intersect_strict(m, p, a, b) {
                clear = false;
                break;
            }
        }
        if !clear {
            continue;
        }
        let d2 = (p[0] - m[0]).powi(2) + (p[1] - m[1]).powi(2);
        if best.map(|(_, bd)| d2 < bd).unwrap_or(true) {
            best = Some((i, d2));
        }
    }
    best.map(|(oi, _)| (hole_idx, oi))
}

fn ear_clip(pts3: &[Point3], pts2: &[[f64; 2]]) -> Vec<[Point3; 3]> {
    let mut idx: Vec<usize> = (0..pts2.len()).collect();
    let mut tris = Vec::with_capacity(pts2.len().saturating_sub(2));
    let mut guard = idx.len() * idx.len() + 16;

    while idx.len() > 3 && guard > 0 {
        guard -= 1;
        let mut clipped = false;
        let n = idx.len();
        for i in 0..n {
            let i_prev = idx[(i + n - 1) % n];
            let i_curr = idx[i];
            let i_next = idx[(i + 1) % n];
            let a = pts2[i_prev];
            let b = pts2[i_curr];
            let c = pts2[i_next];
            if cross_2d(a, b, c) <= 1e-12 {
                continue;
            }
            let mut empty = true;
            for &other in &idx {
                if other == i_prev || other == i_curr || other == i_next {
                    continue;
                }
                let p = pts2[other];
                let same_as_corner = [a, b, c]
                    .iter()
                    .any(|q| (p[0] - q[0]).hypot(p[1] - q[1]) <= 1e-10);
                if same_as_corner {
                    continue;
                }
                if point_in_tri(p, a, b, c) {
                    empty = false;
                    break;
                }
            }
            if empty {
                tris.push([pts3[i_prev], pts3[i_curr], pts3[i_next]]);
                idx.remove(i);
                clipped = true;
                break;
            }
        }
        if !clipped {
            break;
        }
    }
    if idx.len() == 3 {
        tris.push([pts3[idx[0]], pts3[idx[1]], pts3[idx[2]]]);
    }
    tris
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn triangulates_planar_face_with_inner_hole_exact_area() {
        let outer = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];
        let hole = vec![
            Point3::new(3.0, 3.0, 0.0),
            Point3::new(7.0, 3.0, 0.0),
            Point3::new(7.0, 7.0, 0.0),
            Point3::new(3.0, 7.0, 0.0),
        ];
        let tris = triangulate_planar_face(&outer, &[hole]);
        assert_eq!(tris.len(), 8);
        let area: f64 = tris
            .iter()
            .map(|[a, b, c]| {
                let ab = Vec3::new(b.x - a.x, b.y - a.y, b.z - a.z);
                let ac = Vec3::new(c.x - a.x, c.y - a.y, c.z - a.z);
                0.5 * ab.cross(ac).len()
            })
            .sum();
        assert!((area - 84.0).abs() < 1e-6, "area={area}");
    }
}
