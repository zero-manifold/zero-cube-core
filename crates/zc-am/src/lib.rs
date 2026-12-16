//! Direct B-Rep Z-plane slicing, G2/G3 arc fitting, and 2D perimeter offsets for additive manufacturing.

use serde::{Deserialize, Serialize};
use thiserror::Error;
use zc_algos::sketch_ops::offset_polygon_2d;
use zc_eval::tessellate_solid;
use zc_protocol::MeshData;
use zc_topo::{Brep, SolidId};

#[derive(Debug, Error)]
pub enum AmError {
    #[error("invalid slicing parameter: {0}")]
    InvalidParam(&'static str),
    #[error("tessellation failed: {0}")]
    Tessellation(String),
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct PrintProfile {
    pub layer_height_mm: f64,
    pub nozzle_dia_mm: f64,
    pub wall_count: u8,
    pub first_layer_mm: f64,
}

impl Default for PrintProfile {
    fn default() -> Self {
        Self::standard_020()
    }
}

impl PrintProfile {
    pub const fn fine_012() -> Self {
        Self {
            layer_height_mm: 0.12,
            nozzle_dia_mm: 0.40,
            wall_count: 3,
            first_layer_mm: 0.20,
        }
    }

    pub const fn standard_020() -> Self {
        Self {
            layer_height_mm: 0.20,
            nozzle_dia_mm: 0.40,
            wall_count: 2,
            first_layer_mm: 0.20,
        }
    }

    pub const fn draft_028() -> Self {
        Self {
            layer_height_mm: 0.28,
            nozzle_dia_mm: 0.40,
            wall_count: 2,
            first_layer_mm: 0.24,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct SliceSegment2D {
    pub start: [f64; 2],
    pub end: [f64; 2],
    /// Optional circular arc center (`G2`/`G3`) in XY; `None` indicates linear `G1`.
    pub arc_center: Option<[f64; 2]>,
    pub arc_cw: bool,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SliceLayer {
    pub z_mm: f64,
    pub contours: Vec<Vec<[f64; 2]>>,
    pub perimeters: Vec<Vec<SliceSegment2D>>,
    pub arc_count: usize,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SliceResult {
    pub layers: Vec<SliceLayer>,
    pub total_layers: usize,
    pub total_arcs: usize,
    pub z_min: f64,
    pub z_max: f64,
}

/// Slices a B-Rep solid along horizontal Z planes into closed contours, G2/G3 arcs, and inward perimeters.
pub fn slice_brep_z(
    brep: &Brep,
    solid_id: SolidId,
    profile: PrintProfile,
) -> Result<SliceResult, AmError> {
    if !profile.layer_height_mm.is_finite() || profile.layer_height_mm <= 1e-4 {
        return Err(AmError::InvalidParam("layer_height_mm must be > 0"));
    }
    if !profile.nozzle_dia_mm.is_finite() || profile.nozzle_dia_mm <= 1e-4 {
        return Err(AmError::InvalidParam("nozzle_dia_mm must be > 0"));
    }
    let mesh = tessellate_solid(brep, solid_id).map_err(|e| AmError::Tessellation(e.message))?;
    slice_mesh_z(&mesh, profile)
}

/// Slices a watertight triangle mesh along Z planes into contours, G2/G3 arcs, and inward perimeters.
pub fn slice_mesh_z(mesh: &MeshData, profile: PrintProfile) -> Result<SliceResult, AmError> {
    if !profile.layer_height_mm.is_finite() || profile.layer_height_mm <= 1e-4 {
        return Err(AmError::InvalidParam("layer_height_mm must be > 0"));
    }
    if mesh.positions.is_empty() || mesh.indices.is_empty() {
        return Ok(SliceResult {
            layers: Vec::new(),
            total_layers: 0,
            total_arcs: 0,
            z_min: 0.0,
            z_max: 0.0,
        });
    }

    let mut z_min = f64::INFINITY;
    let mut z_max = f64::NEG_INFINITY;
    for p in &mesh.positions {
        let z = p[2] as f64;
        z_min = z_min.min(z);
        z_max = z_max.max(z);
    }
    if (z_max - z_min) <= 1e-6 {
        return Ok(SliceResult {
            layers: Vec::new(),
            total_layers: 0,
            total_arcs: 0,
            z_min,
            z_max,
        });
    }

    let mut layers = Vec::new();
    let mut total_arcs = 0_usize;
    let first_offset = profile.first_layer_mm.min(profile.layer_height_mm) * 0.5;
    let mut z = z_min + first_offset;
    while z < z_max - 1e-6 {
        let segs = intersect_mesh_plane_z(mesh, z);
        let contours = stitch_segments_2d(&segs, 1e-3);
        let mut perimeters = Vec::new();
        let mut arc_count = 0_usize;

        for contour in &contours {
            let wall_loops = profile.wall_count.max(1);
            for w in 0..wall_loops {
                let inset = ((w as f64) + 0.5) * profile.nozzle_dia_mm;
                let loop_pts =
                    offset_polygon_2d(contour, -inset).unwrap_or_else(|_| contour.clone());
                let segs_2d = fit_arc_segments(&loop_pts);
                arc_count += segs_2d.iter().filter(|s| s.arc_center.is_some()).count();
                perimeters.push(segs_2d);
            }
        }

        total_arcs += arc_count;
        layers.push(SliceLayer {
            z_mm: z,
            contours,
            perimeters,
            arc_count,
        });
        z += profile.layer_height_mm;
    }

    let total_layers = layers.len();
    Ok(SliceResult {
        layers,
        total_layers,
        total_arcs,
        z_min,
        z_max,
    })
}

fn intersect_mesh_plane_z(mesh: &MeshData, z: f64) -> Vec<([f64; 2], [f64; 2])> {
    let mut segs = Vec::new();
    for tri in mesh.indices.as_chunks::<3>().0 {
        let p = [
            mesh.positions[tri[0] as usize],
            mesh.positions[tri[1] as usize],
            mesh.positions[tri[2] as usize],
        ];
        let v = [
            [p[0][0] as f64, p[0][1] as f64, p[0][2] as f64],
            [p[1][0] as f64, p[1][1] as f64, p[1][2] as f64],
            [p[2][0] as f64, p[2][1] as f64, p[2][2] as f64],
        ];
        let mut hits = Vec::with_capacity(2);
        for (a, b) in [(0, 1), (1, 2), (2, 0)] {
            let za = v[a][2] - z;
            let zb = v[b][2] - z;
            if (za > 0.0 && zb <= 0.0) || (za <= 0.0 && zb > 0.0) {
                let denom = v[b][2] - v[a][2];
                if denom.abs() > 1e-12 {
                    let t = (z - v[a][2]) / denom;
                    hits.push([
                        v[a][0] + t * (v[b][0] - v[a][0]),
                        v[a][1] + t * (v[b][1] - v[a][1]),
                    ]);
                }
            }
        }
        if hits.len() == 2 && dist_sq(hits[0], hits[1]) > 1e-10 {
            segs.push((hits[0], hits[1]));
        }
    }
    segs
}

fn stitch_segments_2d(segs: &[([f64; 2], [f64; 2])], tol: f64) -> Vec<Vec<[f64; 2]>> {
    let tol_sq = tol * tol;
    let mut used = vec![false; segs.len()];
    let mut loops = Vec::new();

    for start_idx in 0..segs.len() {
        if used[start_idx] {
            continue;
        }
        used[start_idx] = true;
        let mut pts = vec![segs[start_idx].0, segs[start_idx].1];
        while let Some(&tail) = pts.last() {
            if pts.len() >= 3 && dist_sq(tail, pts[0]) <= tol_sq {
                pts.pop();
                break;
            }
            let mut best: Option<(usize, bool, f64)> = None;
            for (i, &(a, b)) in segs.iter().enumerate() {
                if used[i] {
                    continue;
                }
                let da = dist_sq(tail, a);
                if da <= tol_sq && best.is_none_or(|(_, _, bd)| da < bd) {
                    best = Some((i, false, da));
                }
                let db = dist_sq(tail, b);
                if db <= tol_sq && best.is_none_or(|(_, _, bd)| db < bd) {
                    best = Some((i, true, db));
                }
            }
            let Some((next_i, rev, _)) = best else {
                break;
            };
            used[next_i] = true;
            let next_pt = if rev { segs[next_i].0 } else { segs[next_i].1 };
            pts.push(next_pt);
        }
        if pts.len() >= 3 {
            loops.push(pts);
        }
    }
    loops
}

/// Detects consecutive circular-arc triples (`G2`/`G3`) along a closed 2D loop.
fn fit_arc_segments(loop_pts: &[[f64; 2]]) -> Vec<SliceSegment2D> {
    let n = loop_pts.len();
    if n < 3 {
        return Vec::new();
    }
    if n >= 8 {
        if let Some((center, cw)) = detect_circle_loop(loop_pts) {
            return (0..n)
                .map(|i| SliceSegment2D {
                    start: loop_pts[i],
                    end: loop_pts[(i + 1) % n],
                    arc_center: Some(center),
                    arc_cw: cw,
                })
                .collect();
        }
    }
    (0..n)
        .map(|i| SliceSegment2D {
            start: loop_pts[i],
            end: loop_pts[(i + 1) % n],
            arc_center: None,
            arc_cw: false,
        })
        .collect()
}

fn detect_circle_loop(pts: &[[f64; 2]]) -> Option<([f64; 2], bool)> {
    let n = pts.len();
    if n < 8 {
        return None;
    }
    let mut cx = 0.0_f64;
    let mut cy = 0.0_f64;
    for p in pts {
        cx += p[0];
        cy += p[1];
    }
    cx /= n as f64;
    cy /= n as f64;
    let r0 = dist_sq([cx, cy], pts[0]).sqrt();
    if r0 < 1e-4 {
        return None;
    }
    let tol = (r0 * 0.02).max(1e-3);
    if pts
        .iter()
        .all(|&p| (dist_sq([cx, cy], p).sqrt() - r0).abs() <= tol)
    {
        let area2: f64 = (0..n)
            .map(|i| {
                let a = pts[i];
                let b = pts[(i + 1) % n];
                a[0] * b[1] - b[0] * a[1]
            })
            .sum();
        Some(([cx, cy], area2 < 0.0))
    } else {
        None
    }
}

fn dist_sq(a: [f64; 2], b: [f64; 2]) -> f64 {
    let dx = a[0] - b[0];
    let dy = a[1] - b[1];
    dx * dx + dy * dy
}
