//! Toroidal and B-Spline surface solid constructors for [`Brep`].

use zc_math::{BBox3, BSplineSurface, Point3};

use crate::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

impl Brep {
    /// Builds a closed toroidal solid centered at the origin with Z axis of revolution.
    pub fn make_torus(
        &mut self,
        kernel: &Kernel,
        feature_id: u64,
        major_radius: f64,
        minor_radius: f64,
        rings: u32,
        sectors: u32,
    ) -> Result<SolidId, TopoError> {
        if !kernel.cancel.consume_fuel() {
            return Err(TopoError::Cancelled);
        }
        let tol = kernel.tolerances.min_dim_tol;
        if !major_radius.is_finite() || major_radius <= tol {
            return Err(TopoError::InvalidDimension {
                name: "major_radius",
                value: major_radius,
            });
        }
        if !minor_radius.is_finite() || minor_radius <= tol {
            return Err(TopoError::InvalidDimension {
                name: "minor_radius",
                value: minor_radius,
            });
        }
        if major_radius <= minor_radius + tol {
            return Err(TopoError::InvalidDimension {
                name: "major_radius",
                value: major_radius,
            });
        }

        let rings = rings.clamp(6, 256);
        let sectors = sectors.clamp(6, 512);

        let outer_v = VertexId::from_index(self.vertices.len() as u32);
        self.vertices.push(Vertex {
            point: Point3::new(major_radius + minor_radius, 0.0, 0.0),
            tag: TopoTag::new(feature_id, TopoRole::Vertex(0)),
        });

        let loop_id = LoopId::from_index(self.loops.len() as u32);
        self.loops.push(Loop {
            coedges: Vec::new(),
            vertices: vec![outer_v],
        });
        let face_id = FaceId::from_index(self.faces.len() as u32);
        self.faces.push(Face {
            outer_loop: loop_id,
            inner_loops: Vec::new(),
            surface: FaceSurface::Toroidal {
                major_radius,
                minor_radius,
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

        let max_xy = major_radius + minor_radius;
        let solid_id = SolidId::from_index(self.solids.len() as u32);
        self.solids.push(Solid {
            shells: vec![shell_id],
            bbox: BBox3::new(
                Point3::new(-max_xy, -max_xy, -minor_radius),
                Point3::new(max_xy, max_xy, minor_radius),
            ),
        });
        Ok(solid_id)
    }

    /// Builds an open single-face B-Spline surface patch solid.
    pub fn make_bspline_patch(
        &mut self,
        kernel: &Kernel,
        feature_id: u64,
        surface: BSplineSurface,
        u_samples: u32,
        v_samples: u32,
    ) -> Result<SolidId, TopoError> {
        if !kernel.cancel.consume_fuel() {
            return Err(TopoError::Cancelled);
        }
        let u_samples = u_samples.clamp(2, 256);
        let v_samples = v_samples.clamp(2, 256);

        let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for row in &surface.control_points {
            for pt in row {
                min_pt.x = min_pt.x.min(pt.x);
                min_pt.y = min_pt.y.min(pt.y);
                min_pt.z = min_pt.z.min(pt.z);
                max_pt.x = max_pt.x.max(pt.x);
                max_pt.y = max_pt.y.max(pt.y);
                max_pt.z = max_pt.z.max(pt.z);
            }
        }

        let (u0, u1) = surface.domain_u();
        let (v0, v1) = surface.domain_v();
        let corners = [
            surface.evaluate(u0, v0).unwrap_or(min_pt),
            surface.evaluate(u1, v0).unwrap_or(min_pt),
            surface.evaluate(u1, v1).unwrap_or(max_pt),
            surface.evaluate(u0, v1).unwrap_or(max_pt),
        ];

        let base_v = self.vertices.len() as u32;
        let mut loop_verts = Vec::with_capacity(4);
        for (i, pt) in corners.into_iter().enumerate() {
            let vid = VertexId::from_index(base_v + i as u32);
            self.vertices.push(Vertex {
                point: pt,
                tag: TopoTag::new(feature_id, TopoRole::Vertex(i as u32)),
            });
            loop_verts.push(vid);
        }

        let mut coedges = Vec::with_capacity(4);
        for i in 0..4 {
            let eid = EdgeId::from_index(self.edges.len() as u32);
            self.edges.push(Edge {
                start: loop_verts[i],
                end: loop_verts[(i + 1) % 4],
                tag: TopoTag::new(feature_id, TopoRole::Edge(i as u32)),
            });
            coedges.push(CoEdge {
                edge: eid,
                forward: true,
            });
        }

        let surface_idx = self.bspline_surfaces.len() as u32;
        self.bspline_surfaces.push(surface);

        let loop_id = LoopId::from_index(self.loops.len() as u32);
        self.loops.push(Loop {
            coedges,
            vertices: loop_verts,
        });
        let face_id = FaceId::from_index(self.faces.len() as u32);
        self.faces.push(Face {
            outer_loop: loop_id,
            inner_loops: Vec::new(),
            surface: FaceSurface::BSplinePatch {
                surface_idx,
                u_samples,
                v_samples,
            },
            tag: TopoTag::new(feature_id, TopoRole::Side(0)),
        });

        let shell_id = ShellId::from_index(self.shells.len() as u32);
        self.shells.push(Shell {
            faces: vec![face_id],
            closed: false,
        });

        let solid_id = SolidId::from_index(self.solids.len() as u32);
        self.solids.push(Solid {
            shells: vec![shell_id],
            bbox: BBox3::new(min_pt, max_pt),
        });
        Ok(solid_id)
    }
}
