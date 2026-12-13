//! Lazy dependency graph (`Depsgraph` v1) with per-node B-Rep and mesh caching.

use crate::tessellate_solid;
use zc_protocol::{CoreError, ErrorCode, MeshData};
use zc_topo::{Brep, Kernel, SolidId, TopoError};

/// Identifier of a parametric feature node in [`Depsgraph`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct NodeId(pub u32);

/// Operation represented by a feature node.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FeatureOp {
    /// Axis-aligned box primitive centered at the origin.
    Box {
        /// Width along X.
        width: f64,
        /// Height along Y.
        height: f64,
        /// Depth along Z.
        depth: f64,
    },
    /// Cylinder primitive along Z centered at the origin.
    Cylinder {
        /// Cylinder radius.
        radius: f64,
        /// Cylinder height.
        height: f64,
        /// Angular segments.
        segments: u32,
    },
    /// Cone or frustum primitive along Z centered at the origin.
    Cone {
        /// Bottom radius.
        bottom_radius: f64,
        /// Top radius.
        top_radius: f64,
        /// Height along Z.
        height: f64,
        /// Angular segments.
        segments: u32,
    },
    /// Sphere primitive centered at the origin.
    Sphere {
        /// Sphere radius.
        radius: f64,
        /// Latitude rings.
        rings: u32,
        /// Longitude sectors.
        sectors: u32,
    },
    /// 1D/2D linear pattern over the first upstream dependency (`Ciclo 3 #3`).
    LinearPattern {
        /// Primary pattern direction.
        dir1: [f64; 3],
        /// Instance count along `dir1`.
        count1: u32,
        /// Step spacing along `dir1`.
        spacing1: f64,
        /// Optional secondary direction.
        dir2: Option<[f64; 3]>,
        /// Instance count along `dir2`.
        count2: u32,
        /// Step spacing along `dir2`.
        spacing2: f64,
    },
    /// Circular pattern over the first upstream dependency (`Ciclo 3 #3`).
    CircularPattern {
        /// Point on the rotation axis.
        axis_origin: [f64; 3],
        /// Rotation axis direction.
        axis_dir: [f64; 3],
        /// Total instance count.
        count: u32,
        /// Total sweep angle in degrees.
        total_angle_deg: f64,
    },
}

#[derive(Debug, Clone)]
struct CachedResult {
    brep: Brep,
    solid_id: SolidId,
    mesh: MeshData,
}

#[derive(Debug, Clone)]
struct FeatureNode {
    id: NodeId,
    op: FeatureOp,
    deps: Vec<NodeId>,
    dirty: bool,
    cache: Option<CachedResult>,
    eval_count: u64,
}

/// Parametric feature dependency graph inspired by Blender's `Depsgraph`.
///
/// Only dirty nodes and their downstream dependents are re-evaluated on change.
#[derive(Debug, Default)]
pub struct Depsgraph {
    nodes: Vec<FeatureNode>,
}

impl Depsgraph {
    /// Creates an empty dependency graph.
    pub fn new() -> Self {
        Self::default()
    }

    /// Appends a feature node with explicit upstream dependencies.
    pub fn add_node(&mut self, op: FeatureOp, deps: Vec<NodeId>) -> NodeId {
        let id = NodeId(self.nodes.len() as u32);
        self.nodes.push(FeatureNode {
            id,
            op,
            deps,
            dirty: true,
            cache: None,
            eval_count: 0,
        });
        id
    }

    /// Updates a node's operation and marks it + all downstream dependents dirty.
    pub fn update_op(&mut self, id: NodeId, op: FeatureOp) -> Result<(), CoreError> {
        let idx = id.0 as usize;
        let node = self.nodes.get_mut(idx).ok_or_else(|| CoreError {
            code: ErrorCode::InvalidRequest,
            message: format!("node {:?} not found in depsgraph", id),
        })?;
        if node.op != op {
            node.op = op;
            self.mark_dirty(id);
        }
        Ok(())
    }

    /// Marks `root` and every node that transitively depends on it as dirty.
    pub fn mark_dirty(&mut self, root: NodeId) {
        let mut stack = vec![root];
        while let Some(target) = stack.pop() {
            if let Some(node) = self.nodes.get_mut(target.0 as usize) {
                if !node.dirty {
                    node.dirty = true;
                }
            }
            for idx in 0..self.nodes.len() {
                if self.nodes[idx].deps.contains(&target) && !self.nodes[idx].dirty {
                    self.nodes[idx].dirty = true;
                    stack.push(self.nodes[idx].id);
                }
            }
        }
    }

    /// Evaluates `target` (and any dirty upstream dependencies), returning its cached mesh.
    pub fn evaluate_mesh(
        &mut self,
        kernel: &Kernel,
        target: NodeId,
    ) -> Result<&MeshData, CoreError> {
        self.ensure_evaluated(kernel, target)?;
        let node = self.nodes.get(target.0 as usize).ok_or_else(|| CoreError {
            code: ErrorCode::InvalidRequest,
            message: format!("node {:?} not found in depsgraph", target),
        })?;
        node.cache
            .as_ref()
            .map(|c| &c.mesh)
            .ok_or_else(|| CoreError {
                code: ErrorCode::KernelError,
                message: format!("node {:?} produced no cached mesh", target),
            })
    }

    /// Returns how many times `id` has been re-evaluated (for cache/laziness verification).
    pub fn eval_count(&self, id: NodeId) -> Option<u64> {
        self.nodes.get(id.0 as usize).map(|n| n.eval_count)
    }

    fn ensure_evaluated(&mut self, kernel: &Kernel, id: NodeId) -> Result<(), CoreError> {
        let idx = id.0 as usize;
        let (deps, dirty, op) = {
            let node = self.nodes.get(idx).ok_or_else(|| CoreError {
                code: ErrorCode::InvalidRequest,
                message: format!("node {:?} not found in depsgraph", id),
            })?;
            (node.deps.clone(), node.dirty, node.op)
        };

        for dep in deps {
            self.ensure_evaluated(kernel, dep)?;
        }

        if !dirty && self.nodes[idx].cache.is_some() {
            return Ok(());
        }

        let result = match op {
            FeatureOp::Box {
                width,
                height,
                depth,
            } => {
                let mut brep = Brep::new();
                let solid_id = brep
                    .make_box(kernel, u64::from(id.0) + 1, width, height, depth)
                    .map_err(topo_to_core_err)?;
                let mesh = tessellate_solid(&brep, solid_id)?;
                CachedResult {
                    brep,
                    solid_id,
                    mesh,
                }
            }
            FeatureOp::Cylinder {
                radius,
                height,
                segments,
            } => {
                let mut brep = Brep::new();
                let solid_id = brep
                    .make_cylinder(kernel, u64::from(id.0) + 1, radius, height, segments)
                    .map_err(topo_to_core_err)?;
                let mesh = tessellate_solid(&brep, solid_id)?;
                CachedResult {
                    brep,
                    solid_id,
                    mesh,
                }
            }
            FeatureOp::Cone {
                bottom_radius,
                top_radius,
                height,
                segments,
            } => {
                let mut brep = Brep::new();
                let solid_id = brep
                    .make_cone(
                        kernel,
                        u64::from(id.0) + 1,
                        bottom_radius,
                        top_radius,
                        height,
                        segments,
                    )
                    .map_err(topo_to_core_err)?;
                let mesh = tessellate_solid(&brep, solid_id)?;
                CachedResult {
                    brep,
                    solid_id,
                    mesh,
                }
            }
            FeatureOp::Sphere {
                radius,
                rings,
                sectors,
            } => {
                let mut brep = Brep::new();
                let solid_id = brep
                    .make_sphere(kernel, u64::from(id.0) + 1, radius, rings, sectors)
                    .map_err(topo_to_core_err)?;
                let mesh = tessellate_solid(&brep, solid_id)?;
                CachedResult {
                    brep,
                    solid_id,
                    mesh,
                }
            }
            FeatureOp::LinearPattern {
                dir1,
                count1,
                spacing1,
                dir2,
                count2,
                spacing2,
            } => {
                let src = self.upstream_cached(id, idx)?;
                let mesh = build_linear_pattern_mesh(
                    &src.mesh, dir1, count1, spacing1, dir2, count2, spacing2,
                )?;
                CachedResult {
                    brep: src.brep.clone(),
                    solid_id: src.solid_id,
                    mesh,
                }
            }
            FeatureOp::CircularPattern {
                axis_origin,
                axis_dir,
                count,
                total_angle_deg,
            } => {
                let src = self.upstream_cached(id, idx)?;
                let mesh = build_circular_pattern_mesh(
                    &src.mesh,
                    axis_origin,
                    axis_dir,
                    count,
                    total_angle_deg,
                )?;
                CachedResult {
                    brep: src.brep.clone(),
                    solid_id: src.solid_id,
                    mesh,
                }
            }
        };

        // Keep `brep` and `solid_id` alive in cache for downstream feature queries.
        let _ = (&result.brep, result.solid_id);
        let node = &mut self.nodes[idx];
        node.cache = Some(result);
        node.dirty = false;
        node.eval_count += 1;
        Ok(())
    }

    fn upstream_cached(&self, id: NodeId, idx: usize) -> Result<&CachedResult, CoreError> {
        let dep_id = self
            .nodes
            .get(idx)
            .and_then(|n| n.deps.first().copied())
            .ok_or_else(|| CoreError {
                code: ErrorCode::InvalidRequest,
                message: format!("pattern node {:?} requires an upstream dependency", id),
            })?;
        self.nodes
            .get(dep_id.0 as usize)
            .and_then(|n| n.cache.as_ref())
            .ok_or_else(|| CoreError {
                code: ErrorCode::KernelError,
                message: format!("upstream node {:?} has no cached result", dep_id),
            })
    }
}

fn norm3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn normalize3(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm3(v);
    if !n.is_finite() || n <= 1e-12 {
        None
    } else {
        Some([v[0] / n, v[1] / n, v[2] / n])
    }
}

fn append_transformed_mesh(
    out: &mut MeshData,
    base: &MeshData,
    transform_pt: impl Fn([f32; 3]) -> [f32; 3],
    transform_n: impl Fn([f32; 3]) -> [f32; 3],
) {
    let base_v = out.positions.len() as u32;
    for &p in &base.positions {
        out.positions.push(transform_pt(p));
    }
    for &n in &base.normals {
        out.normals.push(transform_n(n));
    }
    for &idx in &base.indices {
        out.indices.push(base_v + idx);
    }
    for &line_v in &base.edge_lines {
        out.edge_lines.push(transform_pt(line_v));
    }
}

fn build_linear_pattern_mesh(
    base: &MeshData,
    dir1: [f64; 3],
    count1: u32,
    spacing1: f64,
    dir2: Option<[f64; 3]>,
    count2: u32,
    spacing2: f64,
) -> Result<MeshData, CoreError> {
    let d1 = normalize3(dir1).ok_or_else(|| CoreError {
        code: ErrorCode::InvalidRequest,
        message: "linear pattern dir1 must be non-zero".to_string(),
    })?;
    if count1 == 0 || !spacing1.is_finite() {
        return Err(CoreError {
            code: ErrorCode::InvalidRequest,
            message: "linear pattern count1 >= 1 and finite spacing1 required".to_string(),
        });
    }
    let (d2, c2, s2) = match dir2 {
        Some(v2) => {
            let n2 = normalize3(v2).ok_or_else(|| CoreError {
                code: ErrorCode::InvalidRequest,
                message: "linear pattern dir2 must be non-zero".to_string(),
            })?;
            if count2 == 0 || !spacing2.is_finite() {
                return Err(CoreError {
                    code: ErrorCode::InvalidRequest,
                    message: "linear pattern count2 >= 1 and finite spacing2 required".to_string(),
                });
            }
            (n2, count2, spacing2)
        }
        None => ([0.0, 0.0, 0.0], 1, 0.0),
    };

    let mut out = MeshData {
        positions: Vec::new(),
        normals: Vec::new(),
        indices: Vec::new(),
        edge_lines: Vec::new(),
    };
    for j in 0..c2 {
        for i in 0..count1 {
            let o1 = f64::from(i) * spacing1;
            let o2 = f64::from(j) * s2;
            let tx = (d1[0] * o1 + d2[0] * o2) as f32;
            let ty = (d1[1] * o1 + d2[1] * o2) as f32;
            let tz = (d1[2] * o1 + d2[2] * o2) as f32;
            append_transformed_mesh(&mut out, base, |p| [p[0] + tx, p[1] + ty, p[2] + tz], |n| n);
        }
    }
    Ok(out)
}

fn rotate_vec3_f32(v: [f32; 3], axis: [f64; 3], angle_rad: f64) -> [f32; 3] {
    let (s, c) = angle_rad.sin_cos();
    let vx = f64::from(v[0]);
    let vy = f64::from(v[1]);
    let vz = f64::from(v[2]);
    let k_dot_v = axis[0] * vx + axis[1] * vy + axis[2] * vz;
    let cx = axis[1] * vz - axis[2] * vy;
    let cy = axis[2] * vx - axis[0] * vz;
    let cz = axis[0] * vy - axis[1] * vx;
    [
        (vx * c + cx * s + axis[0] * k_dot_v * (1.0 - c)) as f32,
        (vy * c + cy * s + axis[1] * k_dot_v * (1.0 - c)) as f32,
        (vz * c + cz * s + axis[2] * k_dot_v * (1.0 - c)) as f32,
    ]
}

fn build_circular_pattern_mesh(
    base: &MeshData,
    origin: [f64; 3],
    axis_dir: [f64; 3],
    count: u32,
    total_angle_deg: f64,
) -> Result<MeshData, CoreError> {
    let axis = normalize3(axis_dir).ok_or_else(|| CoreError {
        code: ErrorCode::InvalidRequest,
        message: "circular pattern axis_dir must be non-zero".to_string(),
    })?;
    if count == 0 || !total_angle_deg.is_finite() {
        return Err(CoreError {
            code: ErrorCode::InvalidRequest,
            message: "circular pattern count >= 1 and finite angle required".to_string(),
        });
    }
    let full_rad = total_angle_deg.to_radians();
    let step = if (total_angle_deg.abs() - 360.0).abs() < 1e-6 || count == 1 {
        full_rad / f64::from(count)
    } else {
        full_rad / f64::from(count - 1)
    };
    let ox = origin[0] as f32;
    let oy = origin[1] as f32;
    let oz = origin[2] as f32;

    let mut out = MeshData {
        positions: Vec::new(),
        normals: Vec::new(),
        indices: Vec::new(),
        edge_lines: Vec::new(),
    };
    for i in 0..count {
        let angle = f64::from(i) * step;
        append_transformed_mesh(
            &mut out,
            base,
            |p| {
                let rel = [p[0] - ox, p[1] - oy, p[2] - oz];
                let rot = rotate_vec3_f32(rel, axis, angle);
                [ox + rot[0], oy + rot[1], oz + rot[2]]
            },
            |n| rotate_vec3_f32(n, axis, angle),
        );
    }
    Ok(out)
}

fn topo_to_core_err(err: TopoError) -> CoreError {
    CoreError {
        code: ErrorCode::InvalidGeometry,
        message: err.to_string(),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn clean_upstream_nodes_are_not_reevaluated() {
        let mut graph = Depsgraph::new();
        let kernel = Kernel::default();

        let n0 = graph.add_node(
            FeatureOp::Box {
                width: 10.0,
                height: 10.0,
                depth: 10.0,
            },
            vec![],
        );
        let n1 = graph.add_node(
            FeatureOp::Box {
                width: 20.0,
                height: 10.0,
                depth: 10.0,
            },
            vec![n0],
        );

        assert!(graph.evaluate_mesh(&kernel, n1).is_ok());
        assert_eq!(graph.eval_count(n0), Some(1));
        assert_eq!(graph.eval_count(n1), Some(1));

        // Second evaluation without changes hits cache for both.
        assert!(graph.evaluate_mesh(&kernel, n1).is_ok());
        assert_eq!(graph.eval_count(n0), Some(1));
        assert_eq!(graph.eval_count(n1), Some(1));

        // Editing n1 only re-evaluates n1, leaving n0 untouched.
        assert!(graph
            .update_op(
                n1,
                FeatureOp::Box {
                    width: 25.0,
                    height: 10.0,
                    depth: 10.0,
                }
            )
            .is_ok());
        assert!(graph.evaluate_mesh(&kernel, n1).is_ok());
        assert_eq!(graph.eval_count(n0), Some(1));
        assert_eq!(graph.eval_count(n1), Some(2));
    }

    #[test]
    fn pattern_node_reuses_clean_upstream_cache() {
        let mut graph = Depsgraph::new();
        let kernel = Kernel::default();

        let base = graph.add_node(
            FeatureOp::Box {
                width: 4.0,
                height: 4.0,
                depth: 4.0,
            },
            vec![],
        );
        let pat = graph.add_node(
            FeatureOp::LinearPattern {
                dir1: [1.0, 0.0, 0.0],
                count1: 3,
                spacing1: 10.0,
                dir2: None,
                count2: 1,
                spacing2: 0.0,
            },
            vec![base],
        );

        let m1 = graph.evaluate_mesh(&kernel, pat);
        assert!(m1.is_ok());
        assert_eq!(graph.eval_count(base), Some(1));
        assert_eq!(graph.eval_count(pat), Some(1));

        assert!(graph
            .update_op(
                pat,
                FeatureOp::LinearPattern {
                    dir1: [1.0, 0.0, 0.0],
                    count1: 5,
                    spacing1: 10.0,
                    dir2: None,
                    count2: 1,
                    spacing2: 0.0,
                }
            )
            .is_ok());
        let m2 = graph.evaluate_mesh(&kernel, pat);
        assert!(m2.is_ok());
        assert_eq!(graph.eval_count(base), Some(1));
        assert_eq!(graph.eval_count(pat), Some(2));
    }
}
