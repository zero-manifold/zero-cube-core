//! Typed-arena B-Rep topology (`F08`) and semantic TNP + `Kernel` context (`F09`).

pub mod ids;
pub mod kernel;
pub mod tnp;

pub use ids::{ArenaId, EdgeId, FaceId, LoopId, ShellId, SolidId, VertexId};
pub use kernel::{CancelToken, Kernel, Tolerances};
pub use tnp::{FeatureId, TopoRole, TopoTag};

use thiserror::Error;
use zc_math::{BBox3, Point3};

/// Errors produced during B-Rep construction or validation.
#[derive(Debug, Clone, Error, PartialEq)]
pub enum TopoError {
    /// Dimension is non-finite or below kernel tolerance.
    #[error("invalid dimension {name}={value}: must be finite and > tolerance")]
    InvalidDimension {
        /// Parameter name.
        name: &'static str,
        /// Provided value.
        value: f64,
    },
    /// Operation was cancelled or exceeded its fuel budget.
    #[error("operation cancelled or out of fuel")]
    Cancelled,
}

/// Topological vertex record.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vertex {
    /// 3D position.
    pub point: Point3,
    /// Semantic TNP tag.
    pub tag: TopoTag,
}

/// Topological edge connecting two vertices.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Edge {
    /// Start vertex.
    pub start: VertexId,
    /// End vertex.
    pub end: VertexId,
    /// Semantic TNP tag.
    pub tag: TopoTag,
}

/// Directed edge reference inside a boundary [`Loop`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CoEdge {
    /// Underlying topological edge.
    pub edge: EdgeId,
    /// `true` if traversed from `start -> end`, `false` if reversed.
    pub forward: bool,
}

/// Closed boundary loop of directed edges enclosing a [`Face`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Loop {
    /// Ordered co-edges around the loop.
    pub coedges: Vec<CoEdge>,
    /// Ordered corner vertex ids (fast path for planar polygon tessellation).
    pub vertices: Vec<VertexId>,
}

/// Topological face bounded by an outer [`Loop`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Face {
    /// Outer boundary loop.
    pub outer_loop: LoopId,
    /// Semantic TNP tag.
    pub tag: TopoTag,
}

/// Connected shell of faces enclosing a region.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Shell {
    /// Faces forming this shell.
    pub faces: Vec<FaceId>,
    /// `true` if the shell is watertight/closed.
    pub closed: bool,
}

/// Solid record referencing its boundary shells.
#[derive(Debug, Clone, PartialEq)]
pub struct Solid {
    /// Outer (and optional inner void) boundary shells.
    pub shells: Vec<ShellId>,
    /// Axis-aligned bounding box.
    pub bbox: BBox3,
}

/// Flat-arena Boundary Representation (B-Rep) container.
#[derive(Debug, Default, Clone)]
pub struct Brep {
    /// Vertices arena.
    pub vertices: Vec<Vertex>,
    /// Edges arena.
    pub edges: Vec<Edge>,
    /// Loops arena.
    pub loops: Vec<Loop>,
    /// Faces arena.
    pub faces: Vec<Face>,
    /// Shells arena.
    pub shells: Vec<Shell>,
    /// Solids arena.
    pub solids: Vec<Solid>,
}

impl Brep {
    /// Creates an empty B-Rep arena.
    pub fn new() -> Self {
        Self::default()
    }

    /// Euler-Poincare characteristic `V - E + F` for single-shell genus-0 check (`== 2`).
    pub fn euler_characteristic(&self) -> isize {
        self.vertices.len() as isize - self.edges.len() as isize + self.faces.len() as isize
    }

    /// Builds an axis-aligned box centered at the origin.
    pub fn make_box(
        &mut self,
        kernel: &Kernel,
        feature_id: u64,
        width: f64,
        height: f64,
        depth: f64,
    ) -> Result<SolidId, TopoError> {
        if !kernel.cancel.consume_fuel() {
            return Err(TopoError::Cancelled);
        }
        let tol = kernel.tolerances.min_dim_tol;
        validate_dim("width", width, tol)?;
        validate_dim("height", height, tol)?;
        validate_dim("depth", depth, tol)?;

        let hx = width * 0.5;
        let hy = height * 0.5;
        let hz = depth * 0.5;

        let corners = [
            Point3::new(-hx, -hy, -hz), // 0: ---
            Point3::new(hx, -hy, -hz),  // 1: +--
            Point3::new(hx, hy, -hz),   // 2: ++-
            Point3::new(-hx, hy, -hz),  // 3: -+-
            Point3::new(-hx, -hy, hz),  // 4: --+
            Point3::new(hx, -hy, hz),   // 5: +-+
            Point3::new(hx, hy, hz),    // 6: +++
            Point3::new(-hx, hy, hz),   // 7: -++
        ];

        let base_v = self.vertices.len() as u32;
        for (i, point) in corners.into_iter().enumerate() {
            self.vertices.push(Vertex {
                point,
                tag: TopoTag::new(feature_id, TopoRole::Vertex(i as u32)),
            });
        }
        let v = |idx: u32| VertexId::from_index(base_v + idx);

        let edge_pairs: [(u32, u32); 12] = [
            (0, 1),
            (1, 2),
            (2, 3),
            (3, 0),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (0, 4),
            (1, 5),
            (2, 6),
            (3, 7),
        ];
        let base_e = self.edges.len() as u32;
        for (i, (a, b)) in edge_pairs.into_iter().enumerate() {
            self.edges.push(Edge {
                start: v(a),
                end: v(b),
                tag: TopoTag::new(feature_id, TopoRole::Edge(i as u32)),
            });
        }
        let e = |idx: u32, forward: bool| CoEdge {
            edge: EdgeId::from_index(base_e + idx),
            forward,
        };

        // 6 faces in counter-clockwise outward winding with semantic TNP roles.
        let face_specs: [([u32; 4], [CoEdge; 4], TopoRole); 6] = [
            (
                [4, 5, 6, 7],
                [e(4, true), e(5, true), e(6, true), e(7, true)],
                TopoRole::Top,
            ),
            (
                [1, 0, 3, 2],
                [e(0, false), e(3, false), e(2, false), e(1, false)],
                TopoRole::Bottom,
            ),
            (
                [1, 2, 6, 5],
                [e(1, true), e(10, true), e(5, false), e(9, false)],
                TopoRole::Side(0),
            ),
            (
                [3, 0, 4, 7],
                [e(3, true), e(8, true), e(7, false), e(11, false)],
                TopoRole::Side(1),
            ),
            (
                [2, 3, 7, 6],
                [e(2, true), e(11, true), e(6, false), e(10, false)],
                TopoRole::Side(2),
            ),
            (
                [0, 1, 5, 4],
                [e(0, true), e(9, true), e(4, false), e(8, false)],
                TopoRole::Side(3),
            ),
        ];

        let mut face_ids = Vec::with_capacity(6);
        for (quad, coedges, role) in face_specs {
            let loop_id = LoopId::from_index(self.loops.len() as u32);
            self.loops.push(Loop {
                coedges: coedges.to_vec(),
                vertices: quad.into_iter().map(v).collect(),
            });
            let face_id = FaceId::from_index(self.faces.len() as u32);
            self.faces.push(Face {
                outer_loop: loop_id,
                tag: TopoTag::new(feature_id, role),
            });
            face_ids.push(face_id);
        }

        let shell_id = ShellId::from_index(self.shells.len() as u32);
        self.shells.push(Shell {
            faces: face_ids,
            closed: true,
        });

        let solid_id = SolidId::from_index(self.solids.len() as u32);
        self.solids.push(Solid {
            shells: vec![shell_id],
            bbox: BBox3::new(Point3::new(-hx, -hy, -hz), Point3::new(hx, hy, hz)),
        });
        Ok(solid_id)
    }
}

fn validate_dim(name: &'static str, value: f64, tolerance: f64) -> Result<(), TopoError> {
    if !value.is_finite() || value <= tolerance {
        return Err(TopoError::InvalidDimension { name, value });
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn box_satisfies_euler_and_tnp_tags() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let res = brep.make_box(&kernel, 42, 10.0, 20.0, 30.0);
        assert!(res.is_ok());
        assert_eq!(brep.euler_characteristic(), 2);
        assert_eq!(brep.shells.len(), 1);
        assert_eq!(brep.loops.len(), 6);
        assert_eq!(brep.faces[0].tag.to_string(), "F42:top");
        assert_eq!(brep.faces[1].tag.to_string(), "F42:bottom");
    }

    #[test]
    fn cancel_token_stops_operation() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        kernel.cancel.cancel();
        let res = brep.make_box(&kernel, 1, 10.0, 10.0, 10.0);
        assert_eq!(res, Err(TopoError::Cancelled));
    }

    #[test]
    fn box_rejects_non_positive_or_nan() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        assert!(brep.make_box(&kernel, 1, 0.0, 10.0, 10.0).is_err());
        assert!(brep.make_box(&kernel, 1, f64::NAN, 10.0, 10.0).is_err());
    }
}
