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

/// Analytical surface attached to a topological [`Face`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum FaceSurface {
    /// Planar face whose normal is derived from its outer loop.
    Planar,
    /// Cylindrical lateral surface along Z centered at `(0, 0, z)`.
    Cylindrical {
        /// Base Z coordinate.
        z_min: f64,
        /// Top Z coordinate.
        z_max: f64,
        /// Cylinder radius.
        radius: f64,
        /// Angular tessellation segments.
        segments: u32,
    },
    /// Conical or frustum lateral surface along Z centered at `(0, 0, z)`.
    Conical {
        /// Base Z coordinate.
        z_min: f64,
        /// Top Z coordinate.
        z_max: f64,
        /// Radius at `z_min`.
        bottom_radius: f64,
        /// Radius at `z_max`.
        top_radius: f64,
        /// Angular tessellation segments.
        segments: u32,
    },
    /// Spherical surface centered at `(0, 0, 0)`.
    Spherical {
        /// Sphere radius.
        radius: f64,
        /// Latitude rings.
        rings: u32,
        /// Longitude sectors.
        sectors: u32,
    },
}

/// Topological face bounded by an outer [`Loop`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Face {
    /// Outer boundary loop.
    pub outer_loop: LoopId,
    /// Analytical surface definition.
    pub surface: FaceSurface,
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
                surface: FaceSurface::Planar,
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

    /// Builds a cylinder along Z centered at the origin.
    pub fn make_cylinder(
        &mut self,
        kernel: &Kernel,
        feature_id: u64,
        radius: f64,
        height: f64,
        segments: u32,
    ) -> Result<SolidId, TopoError> {
        if !kernel.cancel.consume_fuel() {
            return Err(TopoError::Cancelled);
        }
        let tol = kernel.tolerances.min_dim_tol;
        validate_dim("radius", radius, tol)?;
        validate_dim("height", height, tol)?;

        let segs = segments.clamp(3, 512);
        let hz = height * 0.5;
        let z_min = -hz;
        let z_max = hz;

        let (bot_verts, bot_edges) = self.push_circle_ring(feature_id, 0, radius, z_min, segs);
        let (top_verts, top_edges) = self.push_circle_ring(feature_id, segs, radius, z_max, segs);

        let mut face_ids = Vec::with_capacity(3);
        face_ids.push(self.push_cap_face(
            feature_id,
            TopoRole::Bottom,
            &bot_verts,
            &bot_edges,
            true,
        ));
        face_ids.push(self.push_cap_face(feature_id, TopoRole::Top, &top_verts, &top_edges, false));

        // Lateral cylindrical surface with seam reference loop.
        let side_loop = LoopId::from_index(self.loops.len() as u32);
        self.loops.push(Loop {
            coedges: Vec::new(),
            vertices: vec![bot_verts[0], top_verts[0]],
        });
        let side_face = FaceId::from_index(self.faces.len() as u32);
        self.faces.push(Face {
            outer_loop: side_loop,
            surface: FaceSurface::Cylindrical {
                z_min,
                z_max,
                radius,
                segments: segs,
            },
            tag: TopoTag::new(feature_id, TopoRole::Side(0)),
        });
        face_ids.push(side_face);

        let shell_id = ShellId::from_index(self.shells.len() as u32);
        self.shells.push(Shell {
            faces: face_ids,
            closed: true,
        });

        let solid_id = SolidId::from_index(self.solids.len() as u32);
        self.solids.push(Solid {
            shells: vec![shell_id],
            bbox: BBox3::new(
                Point3::new(-radius, -radius, z_min),
                Point3::new(radius, radius, z_max),
            ),
        });
        Ok(solid_id)
    }

    /// Builds a cone or frustum along Z centered at the origin.
    pub fn make_cone(
        &mut self,
        kernel: &Kernel,
        feature_id: u64,
        bottom_radius: f64,
        top_radius: f64,
        height: f64,
        segments: u32,
    ) -> Result<SolidId, TopoError> {
        if !kernel.cancel.consume_fuel() {
            return Err(TopoError::Cancelled);
        }
        let tol = kernel.tolerances.min_dim_tol;
        validate_dim("height", height, tol)?;
        validate_non_negative("bottom_radius", bottom_radius)?;
        validate_non_negative("top_radius", top_radius)?;
        if bottom_radius <= tol && top_radius <= tol {
            return Err(TopoError::InvalidDimension {
                name: "bottom_radius/top_radius",
                value: bottom_radius.max(top_radius),
            });
        }

        let segs = segments.clamp(3, 512);
        let hz = height * 0.5;
        let z_min = -hz;
        let z_max = hz;
        let mut face_ids = Vec::with_capacity(3);
        let mut side_verts = Vec::with_capacity(2);

        if bottom_radius > tol {
            let (bot_verts, bot_edges) =
                self.push_circle_ring(feature_id, 0, bottom_radius, z_min, segs);
            side_verts.push(bot_verts[0]);
            face_ids.push(self.push_cap_face(
                feature_id,
                TopoRole::Bottom,
                &bot_verts,
                &bot_edges,
                true,
            ));
        } else {
            let apex = VertexId::from_index(self.vertices.len() as u32);
            self.vertices.push(Vertex {
                point: Point3::new(0.0, 0.0, z_min),
                tag: TopoTag::new(feature_id, TopoRole::Vertex(0)),
            });
            side_verts.push(apex);
        }

        if top_radius > tol {
            let (top_verts, top_edges) =
                self.push_circle_ring(feature_id, segs, top_radius, z_max, segs);
            side_verts.push(top_verts[0]);
            face_ids.push(self.push_cap_face(
                feature_id,
                TopoRole::Top,
                &top_verts,
                &top_edges,
                false,
            ));
        } else {
            let apex = VertexId::from_index(self.vertices.len() as u32);
            self.vertices.push(Vertex {
                point: Point3::new(0.0, 0.0, z_max),
                tag: TopoTag::new(feature_id, TopoRole::Vertex(segs)),
            });
            side_verts.push(apex);
        }

        let side_loop = LoopId::from_index(self.loops.len() as u32);
        self.loops.push(Loop {
            coedges: Vec::new(),
            vertices: side_verts,
        });
        let side_face = FaceId::from_index(self.faces.len() as u32);
        self.faces.push(Face {
            outer_loop: side_loop,
            surface: FaceSurface::Conical {
                z_min,
                z_max,
                bottom_radius,
                top_radius,
                segments: segs,
            },
            tag: TopoTag::new(feature_id, TopoRole::Side(0)),
        });
        face_ids.push(side_face);

        let shell_id = ShellId::from_index(self.shells.len() as u32);
        self.shells.push(Shell {
            faces: face_ids,
            closed: true,
        });

        let max_r = bottom_radius.max(top_radius);
        let solid_id = SolidId::from_index(self.solids.len() as u32);
        self.solids.push(Solid {
            shells: vec![shell_id],
            bbox: BBox3::new(
                Point3::new(-max_r, -max_r, z_min),
                Point3::new(max_r, max_r, z_max),
            ),
        });
        Ok(solid_id)
    }

    /// Builds a sphere centered at the origin.
    pub fn make_sphere(
        &mut self,
        kernel: &Kernel,
        feature_id: u64,
        radius: f64,
        rings: u32,
        sectors: u32,
    ) -> Result<SolidId, TopoError> {
        if !kernel.cancel.consume_fuel() {
            return Err(TopoError::Cancelled);
        }
        let tol = kernel.tolerances.min_dim_tol;
        validate_dim("radius", radius, tol)?;

        let rings = rings.clamp(4, 256);
        let sectors = sectors.clamp(6, 512);

        let south = VertexId::from_index(self.vertices.len() as u32);
        self.vertices.push(Vertex {
            point: Point3::new(0.0, 0.0, -radius),
            tag: TopoTag::new(feature_id, TopoRole::Vertex(0)),
        });
        let north = VertexId::from_index(self.vertices.len() as u32);
        self.vertices.push(Vertex {
            point: Point3::new(0.0, 0.0, radius),
            tag: TopoTag::new(feature_id, TopoRole::Vertex(1)),
        });

        let loop_id = LoopId::from_index(self.loops.len() as u32);
        self.loops.push(Loop {
            coedges: Vec::new(),
            vertices: vec![south, north],
        });
        let face_id = FaceId::from_index(self.faces.len() as u32);
        self.faces.push(Face {
            outer_loop: loop_id,
            surface: FaceSurface::Spherical {
                radius,
                rings,
                sectors,
            },
            tag: TopoTag::new(feature_id, TopoRole::Side(0)),
        });

        let shell_id = ShellId::from_index(self.shells.len() as u32);
        self.shells.push(Shell {
            faces: vec![face_id],
            closed: true,
        });

        let solid_id = SolidId::from_index(self.solids.len() as u32);
        self.solids.push(Solid {
            shells: vec![shell_id],
            bbox: BBox3::new(
                Point3::new(-radius, -radius, -radius),
                Point3::new(radius, radius, radius),
            ),
        });
        Ok(solid_id)
    }

    fn push_circle_ring(
        &mut self,
        feature_id: u64,
        tag_offset: u32,
        radius: f64,
        z: f64,
        segments: u32,
    ) -> (Vec<VertexId>, Vec<EdgeId>) {
        let mut verts = Vec::with_capacity(segments as usize);
        let mut edges = Vec::with_capacity(segments as usize);
        for i in 0..segments {
            let theta = (i as f64 / segments as f64) * std::f64::consts::TAU;
            let vid = VertexId::from_index(self.vertices.len() as u32);
            self.vertices.push(Vertex {
                point: Point3::new(radius * theta.cos(), radius * theta.sin(), z),
                tag: TopoTag::new(feature_id, TopoRole::Vertex(tag_offset + i)),
            });
            verts.push(vid);
        }
        for i in 0..segments {
            let a = verts[i as usize];
            let b = verts[((i + 1) % segments) as usize];
            let eid = EdgeId::from_index(self.edges.len() as u32);
            self.edges.push(Edge {
                start: a,
                end: b,
                tag: TopoTag::new(feature_id, TopoRole::Edge(tag_offset + i)),
            });
            edges.push(eid);
        }
        (verts, edges)
    }

    fn push_cap_face(
        &mut self,
        feature_id: u64,
        role: TopoRole,
        verts: &[VertexId],
        edges: &[EdgeId],
        reverse: bool,
    ) -> FaceId {
        let mut loop_verts = verts.to_vec();
        let mut coedges: Vec<CoEdge> = edges
            .iter()
            .map(|&edge| CoEdge {
                edge,
                forward: !reverse,
            })
            .collect();
        if reverse {
            loop_verts.reverse();
            coedges.reverse();
        }
        let loop_id = LoopId::from_index(self.loops.len() as u32);
        self.loops.push(Loop {
            coedges,
            vertices: loop_verts,
        });
        let face_id = FaceId::from_index(self.faces.len() as u32);
        self.faces.push(Face {
            outer_loop: loop_id,
            surface: FaceSurface::Planar,
            tag: TopoTag::new(feature_id, role),
        });
        face_id
    }
}

fn validate_dim(name: &'static str, value: f64, tolerance: f64) -> Result<(), TopoError> {
    if !value.is_finite() || value <= tolerance {
        return Err(TopoError::InvalidDimension { name, value });
    }
    Ok(())
}

fn validate_non_negative(name: &'static str, value: f64) -> Result<(), TopoError> {
    if !value.is_finite() || value < 0.0 {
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

    #[test]
    fn cylinder_cone_and_sphere_build_closed_solids() {
        let kernel = Kernel::default();

        let mut cyl_brep = Brep::new();
        let cyl = cyl_brep.make_cylinder(&kernel, 10, 5.0, 12.0, 24);
        assert!(cyl.is_ok());
        assert_eq!(cyl_brep.faces.len(), 3);
        assert!(cyl_brep.shells[0].closed);

        let mut cone_brep = Brep::new();
        let cone = cone_brep.make_cone(&kernel, 11, 6.0, 0.0, 10.0, 24);
        assert!(cone.is_ok());
        assert_eq!(cone_brep.faces.len(), 2);
        assert!(cone_brep.shells[0].closed);

        let mut frustum_brep = Brep::new();
        let frustum = frustum_brep.make_cone(&kernel, 12, 6.0, 3.0, 10.0, 24);
        assert!(frustum.is_ok());
        assert_eq!(frustum_brep.faces.len(), 3);

        let mut sphere_brep = Brep::new();
        let sphere = sphere_brep.make_sphere(&kernel, 13, 8.0, 12, 24);
        assert!(sphere.is_ok());
        assert_eq!(sphere_brep.faces.len(), 1);
        assert!(sphere_brep.shells[0].closed);

        assert!(cone_brep
            .make_cone(&kernel, 14, 0.0, 0.0, 10.0, 24)
            .is_err());
        assert!(sphere_brep.make_sphere(&kernel, 15, -2.0, 12, 24).is_err());
    }

    #[test]
    fn tolerance_boundary_and_fuel_budget_are_enforced() {
        let tol = zc_math::DEFAULT_TOLERANCE;
        let kernel = Kernel::default();
        let mut brep = Brep::new();
        assert!(brep.make_box(&kernel, 1, tol, 1.0, 1.0).is_err());
        assert!(brep.make_box(&kernel, 2, tol * 2.0, 1.0, 1.0).is_ok());

        let empty_fuel = Kernel {
            tolerances: Tolerances::default(),
            cancel: CancelToken::with_fuel(0),
        };
        assert_eq!(
            brep.make_sphere(&empty_fuel, 3, 5.0, 8, 12),
            Err(TopoError::Cancelled)
        );
    }
}
