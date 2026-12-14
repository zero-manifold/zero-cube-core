//! Lazy dependency graph (`Depsgraph` v1) with per-node B-Rep and mesh caching.

use crate::pattern_mesh::{build_circular_pattern_mesh, build_linear_pattern_mesh};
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

/// Parametric feature dependency graph with per-node lazy caching.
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
