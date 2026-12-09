//! Typed-arena B-Rep topology and semantic Topological Naming (TNP) for `zero-cube-core`.

use thiserror::Error;
use zc_math::{BBox3, Point3, DEFAULT_TOLERANCE};

/// Typed handle to a vertex in a [`Brep`] arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VertexId(pub usize);

/// Typed handle to an edge in a [`Brep`] arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct EdgeId(pub usize);

/// Typed handle to a face in a [`Brep`] arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct FaceId(pub usize);

/// Typed handle to a solid in a [`Brep`] arena.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct SolidId(pub usize);

/// Semantic topological tag (TNP v1) linking an entity to the feature that created it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TopoTag {
    /// Feature/operation identifier in the parametric history.
    pub feature_id: u64,
    /// Deterministic local sub-element index within that feature.
    pub local_index: u32,
}

/// Stateless-global kernel context passed explicitly to topological operations.
#[derive(Debug, Clone, Copy)]
pub struct Kernel {
    /// Linear geometric tolerance.
    pub tolerance: f64,
}

impl Default for Kernel {
    fn default() -> Self {
        Self {
            tolerance: DEFAULT_TOLERANCE,
        }
    }
}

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

/// Topological planar face bounded by 4 corner vertices (v1 box primitive).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Face {
    /// Ordered counter-clockwise corner vertices.
    pub corners: [VertexId; 4],
    /// Semantic TNP tag.
    pub tag: TopoTag,
}

/// Solid record referencing its boundary faces.
#[derive(Debug, Clone, PartialEq)]
pub struct Solid {
    /// Faces enclosing the solid.
    pub faces: Vec<FaceId>,
    /// Bounding box.
    pub bbox: BBox3,
}

/// Flat-arena Boundary Representation (B-Rep) container.
#[derive(Debug, Default, Clone)]
pub struct Brep {
    /// Vertices arena.
    pub vertices: Vec<Vertex>,
    /// Edges arena.
    pub edges: Vec<Edge>,
    /// Faces arena.
    pub faces: Vec<Face>,
    /// Solids arena.
    pub solids: Vec<Solid>,
}

impl Brep {
    /// Creates an empty B-Rep arena.
    pub fn new() -> Self {
        Self::default()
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
        validate_dim("width", width, kernel.tolerance)?;
        validate_dim("height", height, kernel.tolerance)?;
        validate_dim("depth", depth, kernel.tolerance)?;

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

        let base_v = self.vertices.len();
        for (i, point) in corners.into_iter().enumerate() {
            self.vertices.push(Vertex {
                point,
                tag: TopoTag {
                    feature_id,
                    local_index: i as u32,
                },
            });
        }
        let v = |idx: usize| VertexId(base_v + idx);

        let edge_pairs = [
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
        for (i, (a, b)) in edge_pairs.into_iter().enumerate() {
            self.edges.push(Edge {
                start: v(a),
                end: v(b),
                tag: TopoTag {
                    feature_id,
                    local_index: 100 + i as u32,
                },
            });
        }

        // 6 faces in counter-clockwise outward winding.
        let face_quads = [
            [4, 5, 6, 7], // +Z (top)
            [1, 0, 3, 2], // -Z (bottom)
            [1, 2, 6, 5], // +X (right)
            [3, 0, 4, 7], // -X (left)
            [2, 3, 7, 6], // +Y (back)
            [0, 1, 5, 4], // -Y (front)
        ];
        let mut face_ids = Vec::with_capacity(6);
        for (i, [a, b, c, d]) in face_quads.into_iter().enumerate() {
            let fid = FaceId(self.faces.len());
            self.faces.push(Face {
                corners: [v(a), v(b), v(c), v(d)],
                tag: TopoTag {
                    feature_id,
                    local_index: 200 + i as u32,
                },
            });
            face_ids.push(fid);
        }

        let solid_id = SolidId(self.solids.len());
        self.solids.push(Solid {
            faces: face_ids,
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
    fn box_has_euler_counts() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let res = brep.make_box(&kernel, 1, 10.0, 20.0, 30.0);
        assert!(res.is_ok());
        // Euler characteristic for a box: V - E + F = 8 - 12 + 6 = 2.
        assert_eq!(brep.vertices.len(), 8);
        assert_eq!(brep.edges.len(), 12);
        assert_eq!(brep.faces.len(), 6);
    }

    #[test]
    fn box_rejects_non_positive_or_nan() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        assert!(brep.make_box(&kernel, 1, 0.0, 10.0, 10.0).is_err());
        assert!(brep.make_box(&kernel, 1, f64::NAN, 10.0, 10.0).is_err());
    }
}
