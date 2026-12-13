//! Level-3 mesh cleanup operations (`F48b`): weld vertices, fill holes, reorient normals, decimate, and smooth.

use std::collections::{HashMap, HashSet, VecDeque};

use zc_math::Point3;

use crate::MeshBody;

impl MeshBody {
    /// Welds duplicate vertices within `tol` and removes degenerate triangles (`F48b`).
    pub fn weld_vertices(&mut self, tol: f64) {
        let tol = tol.max(1e-9);
        let inv = 1.0 / tol;
        let mut cell_map: HashMap<(i64, i64, i64), Vec<u32>> = HashMap::new();
        let mut new_verts: Vec<Point3> = Vec::with_capacity(self.vertices.len());
        let mut remap = vec![0_u32; self.vertices.len()];

        for (old_idx, &pt) in self.vertices.iter().enumerate() {
            let key = (
                (pt.x * inv).round() as i64,
                (pt.y * inv).round() as i64,
                (pt.z * inv).round() as i64,
            );
            let mut found = None;
            for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(bucket) = cell_map.get(&(key.0 + dx, key.1 + dy, key.2 + dz)) {
                            for &cand in bucket {
                                if new_verts[cand as usize].dist(pt) <= tol {
                                    found = Some(cand);
                                    break;
                                }
                            }
                        }
                        if found.is_some() {
                            break;
                        }
                    }
                    if found.is_some() {
                        break;
                    }
                }
                if found.is_some() {
                    break;
                }
            }

            let id = match found {
                Some(id) => id,
                None => {
                    let id = new_verts.len() as u32;
                    new_verts.push(pt);
                    cell_map.entry(key).or_default().push(id);
                    id
                }
            };
            remap[old_idx] = id;
        }

        let mut new_tris = Vec::with_capacity(self.triangles.len());
        for &[a, b, c] in &self.triangles {
            let ra = remap[a as usize];
            let rb = remap[b as usize];
            let rc = remap[c as usize];
            if ra != rb && rb != rc && rc != ra {
                new_tris.push([ra, rb, rc]);
            }
        }
        self.vertices = new_verts;
        self.triangles = new_tris;
    }

    /// Reorients triangle winding consistently across shared edges and ensures positive signed volume (`F48b`).
    pub fn reorient_normals(&mut self) {
        let n = self.triangles.len();
        if n == 0 {
            return;
        }

        let mut edge_to_tris: HashMap<(u32, u32), Vec<(usize, bool)>> = HashMap::new();
        for (ti, &[a, b, c]) in self.triangles.iter().enumerate() {
            for (u, v) in [(a, b), (b, c), (c, a)] {
                let key = if u < v { (u, v) } else { (v, u) };
                edge_to_tris.entry(key).or_default().push((ti, u < v));
            }
        }

        let mut visited = vec![false; n];
        let mut queue = VecDeque::new();

        for start in 0..n {
            if visited[start] {
                continue;
            }
            visited[start] = true;
            queue.push_back(start);

            while let Some(cur) = queue.pop_front() {
                let [a, b, c] = self.triangles[cur];
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    let key = if u < v { (u, v) } else { (v, u) };
                    let cur_dir = u < v;
                    if let Some(adj) = edge_to_tris.get(&key) {
                        for &(other, other_dir) in adj {
                            if !visited[other] {
                                // Adjacent manifold triangles must traverse shared edge in opposite directions.
                                if other_dir == cur_dir {
                                    self.triangles[other].swap(1, 2);
                                }
                                visited[other] = true;
                                queue.push_back(other);
                            }
                        }
                    }
                }
            }
        }

        if self.signed_volume() < 0.0 {
            for tri in &mut self.triangles {
                tri.swap(1, 2);
            }
        }
    }

    /// Fills open boundary loops by inserting centroid fan triangles (`F48b`).
    pub fn fill_holes(&mut self) {
        let mut directed: HashSet<(u32, u32)> = HashSet::new();
        for &[a, b, c] in &self.triangles {
            directed.insert((a, b));
            directed.insert((b, c));
            directed.insert((c, a));
        }

        let mut next_map: HashMap<u32, Vec<u32>> = HashMap::new();
        for &(u, v) in &directed {
            if !directed.contains(&(v, u)) {
                // Boundary edge of hole: fan should traverse opposite (v -> u).
                next_map.entry(v).or_default().push(u);
            }
        }

        let mut visited_edges: HashSet<(u32, u32)> = HashSet::new();
        let keys: Vec<u32> = next_map.keys().copied().collect();

        for start in keys {
            let Some(targets) = next_map.get(&start) else {
                continue;
            };
            for &first_next in targets {
                if visited_edges.contains(&(start, first_next)) {
                    continue;
                }
                let mut loop_verts = vec![start];
                let mut prev = start;
                let mut cur = first_next;
                visited_edges.insert((prev, cur));

                while cur != start && loop_verts.len() < 10_000 {
                    loop_verts.push(cur);
                    let Some(cands) = next_map.get(&cur) else {
                        break;
                    };
                    let Some(&nxt) = cands.iter().find(|&&v| !visited_edges.contains(&(cur, v)))
                    else {
                        break;
                    };
                    prev = cur;
                    cur = nxt;
                    visited_edges.insert((prev, cur));
                }

                if cur == start && loop_verts.len() >= 3 {
                    let inv = 1.0 / loop_verts.len() as f64;
                    let mut cx = 0.0;
                    let mut cy = 0.0;
                    let mut cz = 0.0;
                    for &vid in &loop_verts {
                        let p = self.vertices[vid as usize];
                        cx += p.x;
                        cy += p.y;
                        cz += p.z;
                    }
                    let center_id = self.vertices.len() as u32;
                    self.vertices
                        .push(Point3::new(cx * inv, cy * inv, cz * inv));
                    for i in 0..loop_verts.len() {
                        let a = loop_verts[i];
                        let b = loop_verts[(i + 1) % loop_verts.len()];
                        self.triangles.push([a, b, center_id]);
                    }
                }
            }
        }
    }

    /// Decimates the mesh down toward `target_triangles` via shortest-edge collapses (`F48b`).
    pub fn decimate(&mut self, target_triangles: usize) {
        let target = target_triangles.max(4);
        while self.triangles.len() > target {
            let mut best_edge: Option<(u32, u32, f64)> = None;
            for &[a, b, c] in &self.triangles {
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    if u == v {
                        continue;
                    }
                    let d = self.vertices[u as usize].dist(self.vertices[v as usize]);
                    if best_edge.is_none_or(|(_, _, bd)| d < bd) {
                        best_edge = Some((u, v, d));
                    }
                }
            }
            let Some((keep, drop, _)) = best_edge else {
                break;
            };

            let p_keep = self.vertices[keep as usize];
            let p_drop = self.vertices[drop as usize];
            self.vertices[keep as usize] = Point3::new(
                (p_keep.x + p_drop.x) * 0.5,
                (p_keep.y + p_drop.y) * 0.5,
                (p_keep.z + p_drop.z) * 0.5,
            );

            let mut next_tris = Vec::with_capacity(self.triangles.len());
            for &[mut a, mut b, mut c] in &self.triangles {
                if a == drop {
                    a = keep;
                }
                if b == drop {
                    b = keep;
                }
                if c == drop {
                    c = keep;
                }
                if a != b && b != c && c != a {
                    next_tris.push([a, b, c]);
                }
            }
            if next_tris.len() >= self.triangles.len() {
                break;
            }
            self.triangles = next_tris;
        }
    }

    /// Applies Laplacian smoothing over `iterations` steps with damping factor `lambda` (`0.0..=1.0`) (`F48b`).
    pub fn smooth(&mut self, iterations: usize, lambda: f64) {
        let lambda = lambda.clamp(0.0, 1.0);
        if iterations == 0 || lambda == 0.0 || self.vertices.is_empty() {
            return;
        }

        let mut neighbors: Vec<HashSet<u32>> = vec![HashSet::new(); self.vertices.len()];
        for &[a, b, c] in &self.triangles {
            neighbors[a as usize].insert(b);
            neighbors[a as usize].insert(c);
            neighbors[b as usize].insert(a);
            neighbors[b as usize].insert(c);
            neighbors[c as usize].insert(a);
            neighbors[c as usize].insert(b);
        }

        for _ in 0..iterations {
            let mut next = self.vertices.clone();
            for (i, nbrs) in neighbors.iter().enumerate() {
                if nbrs.is_empty() {
                    continue;
                }
                let inv = 1.0 / nbrs.len() as f64;
                let mut ax = 0.0;
                let mut ay = 0.0;
                let mut az = 0.0;
                for &n_id in nbrs {
                    let p = self.vertices[n_id as usize];
                    ax += p.x;
                    ay += p.y;
                    az += p.z;
                }
                let cur = self.vertices[i];
                next[i] = Point3::new(
                    cur.x + lambda * (ax * inv - cur.x),
                    cur.y + lambda * (ay * inv - cur.y),
                    cur.z + lambda * (az * inv - cur.z),
                );
            }
            self.vertices = next;
        }
    }
}
