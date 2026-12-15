//! `G1` tangent-chain edge propagation (`K04`) for rolling-ball fillets and chamfers.

use std::collections::{BTreeSet, VecDeque};

use zc_math::{Point3, Vec3};
use zc_topo::{Brep, SolidId};

use crate::ssi::{collect_solid_faces, sub_p};

/// Expands `seed_edges` along `solid_id` boundary edges whose tangents align within `angle_tol_rad`.
/// If `angle_tol_rad >= PI/2`, propagates across all connected loop edges of the seeded faces.
pub fn expand_tangent_edge_chain(
    brep: &Brep,
    solid_id: SolidId,
    seed_edges: &[usize],
    angle_tol_rad: f64,
) -> Vec<usize> {
    let faces = collect_solid_faces(brep, solid_id);
    let mut edges: Vec<(Point3, Point3)> = Vec::new();
    for (_, pts, _) in &faces {
        if pts.len() < 3 {
            continue;
        }
        for i in 0..pts.len() {
            let a = pts[i];
            let b = pts[(i + 1) % pts.len()];
            if sub_p(b, a).len() > 1e-6 {
                edges.push((a, b));
            }
        }
    }
    if edges.is_empty() {
        return seed_edges.to_vec();
    }

    let cos_min = angle_tol_rad.cos();
    let mut visited = BTreeSet::new();
    let mut queue = VecDeque::new();
    for &s in seed_edges {
        if s < edges.len() && visited.insert(s) {
            queue.push_back(s);
        }
    }

    let dir_of = |e: (Point3, Point3)| -> Vec3 {
        sub_p(e.1, e.0)
            .normalized()
            .unwrap_or(Vec3::new(1.0, 0.0, 0.0))
    };
    let near = |a: Point3, b: Point3| -> bool { sub_p(a, b).len() <= 1e-4 };

    while let Some(idx) = queue.pop_front() {
        let cur = edges[idx];
        let d_cur = dir_of(cur);
        for (j, &cand) in edges.iter().enumerate() {
            if visited.contains(&j) {
                continue;
            }
            let connected = near(cur.0, cand.0)
                || near(cur.0, cand.1)
                || near(cur.1, cand.0)
                || near(cur.1, cand.1);
            if !connected {
                continue;
            }
            let d_cand = dir_of(cand);
            if d_cur.dot(d_cand).abs() >= cos_min {
                visited.insert(j);
                queue.push_back(j);
            }
        }
    }

    visited.into_iter().collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_topo::Kernel;

    #[test]
    fn expands_tangent_and_connected_box_edges() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let box_id = brep.make_box(&kernel, 1, 10.0, 10.0, 10.0);
        assert!(box_id.is_ok());
        if let Ok(sid) = box_id {
            let chain = expand_tangent_edge_chain(&brep, sid, &[0], 1.6);
            assert!(
                chain.len() >= 4,
                "expected connected chain, got {}",
                chain.len()
            );
        }
    }
}
