//! Parametric B-Rep `Extrude` over closed 2D profiles with semantic TNP tags (`F42`).

use zc_math::{BBox3, Point3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use crate::profile::Profile2D;
use crate::AlgosError;

/// Parameters for [`extrude_profile`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ExtrudeParams {
    /// Extrusion distance along +Z (must be finite and `> tolerance`).
    pub distance: f64,
    /// If `true`, extrudes `[-distance/2, +distance/2]`; otherwise `[0, distance]`.
    pub symmetric: bool,
}

/// Extrudes a closed outer [`Profile2D`] loop into a watertight B-Rep solid with semantic [`TopoTag`]s.
pub fn extrude_profile(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    profile: &Profile2D,
    params: ExtrudeParams,
) -> Result<SolidId, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let tol = kernel.tolerances.min_dim_tol;
    if !params.distance.is_finite() || params.distance <= tol {
        return Err(AlgosError::InvalidParameter(
            "extrude distance must be finite and > tolerance",
        ));
    }
    let pts = &profile.outer.points;
    let n = pts.len();
    if n < 3 {
        return Err(AlgosError::InvalidProfile(
            "outer loop must have at least 3 vertices",
        ));
    }

    let (z0, z1) = if params.symmetric {
        (-params.distance * 0.5, params.distance * 0.5)
    } else {
        (0.0, params.distance)
    };

    let mut bot_verts = Vec::with_capacity(n);
    let mut top_verts = Vec::with_capacity(n);
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;

    for (i, &[x, y]) in pts.iter().enumerate() {
        min_x = min_x.min(x);
        min_y = min_y.min(y);
        max_x = max_x.max(x);
        max_y = max_y.max(y);

        let bv = VertexId::from_index(brep.vertices.len() as u32);
        brep.vertices.push(Vertex {
            point: Point3::new(x, y, z0),
            tag: TopoTag::new(feature_id, TopoRole::Vertex(i as u32)),
        });
        bot_verts.push(bv);
    }

    for (i, &[x, y]) in pts.iter().enumerate() {
        let tv = VertexId::from_index(brep.vertices.len() as u32);
        brep.vertices.push(Vertex {
            point: Point3::new(x, y, z1),
            tag: TopoTag::new(feature_id, TopoRole::Vertex((n + i) as u32)),
        });
        top_verts.push(tv);
    }

    let mut bot_edges = Vec::with_capacity(n);
    let mut top_edges = Vec::with_capacity(n);
    let mut side_edges = Vec::with_capacity(n);

    for i in 0..n {
        let next = (i + 1) % n;
        let be = EdgeId::from_index(brep.edges.len() as u32);
        brep.edges.push(Edge {
            start: bot_verts[i],
            end: bot_verts[next],
            tag: TopoTag::new(feature_id, TopoRole::Edge(i as u32)),
        });
        bot_edges.push(be);
    }
    for i in 0..n {
        let next = (i + 1) % n;
        let te = EdgeId::from_index(brep.edges.len() as u32);
        brep.edges.push(Edge {
            start: top_verts[i],
            end: top_verts[next],
            tag: TopoTag::new(feature_id, TopoRole::Edge((n + i) as u32)),
        });
        top_edges.push(te);
    }
    for i in 0..n {
        let se = EdgeId::from_index(brep.edges.len() as u32);
        brep.edges.push(Edge {
            start: bot_verts[i],
            end: top_verts[i],
            tag: TopoTag::new(feature_id, TopoRole::Edge((2 * n + i) as u32)),
        });
        side_edges.push(se);
    }

    let mut face_ids = Vec::with_capacity(n + 2);

    // Bottom cap (outward normal -Z -> reverse CCW outer loop).
    let bot_loop_verts: Vec<VertexId> = bot_verts.iter().copied().rev().collect();
    let bot_coedges: Vec<CoEdge> = bot_edges
        .iter()
        .rev()
        .map(|&edge| CoEdge {
            edge,
            forward: false,
        })
        .collect();
    face_ids.push(push_planar_face(
        brep,
        feature_id,
        TopoRole::Bottom,
        bot_loop_verts,
        bot_coedges,
    ));

    // Top cap (outward normal +Z -> keep CCW outer loop).
    let top_coedges: Vec<CoEdge> = top_edges
        .iter()
        .map(|&edge| CoEdge {
            edge,
            forward: true,
        })
        .collect();
    face_ids.push(push_planar_face(
        brep,
        feature_id,
        TopoRole::Top,
        top_verts.clone(),
        top_coedges,
    ));

    // Lateral faces: Side(i)
    for i in 0..n {
        let next = (i + 1) % n;
        let quad = [bot_verts[i], bot_verts[next], top_verts[next], top_verts[i]];
        let coedges = vec![
            CoEdge {
                edge: bot_edges[i],
                forward: true,
            },
            CoEdge {
                edge: side_edges[next],
                forward: true,
            },
            CoEdge {
                edge: top_edges[i],
                forward: false,
            },
            CoEdge {
                edge: side_edges[i],
                forward: false,
            },
        ];
        face_ids.push(push_planar_face(
            brep,
            feature_id,
            TopoRole::Side(i as u32),
            quad.to_vec(),
            coedges,
        ));
    }

    let shell_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids,
        closed: true,
    });

    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![shell_id],
        bbox: BBox3::new(Point3::new(min_x, min_y, z0), Point3::new(max_x, max_y, z1)),
    });
    Ok(solid_id)
}

fn push_planar_face(
    brep: &mut Brep,
    feature_id: u64,
    role: TopoRole,
    vertices: Vec<VertexId>,
    coedges: Vec<CoEdge>,
) -> FaceId {
    let loop_id = LoopId::from_index(brep.loops.len() as u32);
    brep.loops.push(Loop { coedges, vertices });
    let face_id = FaceId::from_index(brep.faces.len() as u32);
    brep.faces.push(Face {
        outer_loop: loop_id,
        inner_loops: Vec::new(),
        surface: FaceSurface::Planar,
        tag: TopoTag::new(feature_id, role),
    });
    face_id
}
