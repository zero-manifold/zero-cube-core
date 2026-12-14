//! Primitive B-Rep solid constructors (`make_box`, `make_cylinder`, `make_cone`, `make_sphere`).

use super::*;

impl Brep {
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
        validate_dim("major_radius", major_radius, tol)?;
        validate_dim("minor_radius", minor_radius, tol)?;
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
