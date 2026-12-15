use zc_algos::{
    chamfer_solid_edges, fillet_solid_edges, shell_solid, ChamferParams, FilletParams, ShellParams,
};
use zc_eval::{tessellate_solid, Depsgraph, FeatureOp};
use zc_protocol::{CorePayload, ErrorCode, Response};
use zc_topo::{Brep, Kernel};

pub(crate) fn handle_chamfer_box(
    req_id: u64,
    width: f64,
    height: f64,
    depth: f64,
    edge_indices: &[usize],
    distance: f64,
    angle_deg: f64,
) -> Response {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    let params = if (angle_deg - 45.0).abs() <= 1e-6 {
        ChamferParams::Equal { distance }
    } else {
        ChamferParams::DistanceAngle {
            distance,
            angle_deg,
        }
    };
    match chamfer_solid_edges(&mut brep, &kernel, 2, box_id, edge_indices, params) {
        Ok(cid) => match tessellate_solid(&brep, cid) {
            Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req_id, err.code, err.message),
        },
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

pub(crate) fn handle_fillet_box(
    req_id: u64,
    width: f64,
    height: f64,
    depth: f64,
    edge_indices: &[usize],
    radius: f64,
    segments: u32,
) -> Response {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    match fillet_solid_edges(
        &mut brep,
        &kernel,
        2,
        box_id,
        edge_indices,
        FilletParams { radius, segments },
    ) {
        Ok(fid) => match tessellate_solid(&brep, fid) {
            Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req_id, err.code, err.message),
        },
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

pub(crate) fn handle_shell_box(
    req_id: u64,
    width: f64,
    height: f64,
    depth: f64,
    open_face_indices: Vec<usize>,
    thickness: f64,
) -> Response {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    match shell_solid(
        &mut brep,
        &kernel,
        2,
        box_id,
        &ShellParams {
            thickness,
            open_face_indices,
        },
    ) {
        Ok(sid) => match tessellate_solid(&brep, sid) {
            Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req_id, err.code, err.message),
        },
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn handle_pattern_box(
    req_id: u64,
    width: f64,
    height: f64,
    depth: f64,
    circular: bool,
    count1: u32,
    spacing1: f64,
    count2: u32,
    spacing2: f64,
    total_angle_deg: f64,
) -> Response {
    let mut graph = Depsgraph::new();
    let kernel = Kernel::default();
    let base = graph.add_node(
        FeatureOp::Box {
            width,
            height,
            depth,
        },
        Vec::new(),
    );
    let pat_op = if circular {
        FeatureOp::CircularPattern {
            axis_origin: [spacing1, 0.0, 0.0],
            axis_dir: [0.0, 0.0, 1.0],
            count: count1,
            total_angle_deg,
        }
    } else {
        FeatureOp::LinearPattern {
            dir1: [1.0, 0.0, 0.0],
            count1,
            spacing1,
            dir2: Some([0.0, 1.0, 0.0]),
            count2: count2.max(1),
            spacing2,
        }
    };
    let pat = graph.add_node(pat_op, vec![base]);
    match graph.evaluate_mesh(&kernel, pat) {
        Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh.clone())),
        Err(err) => Response::err(req_id, err.code, err.message),
    }
}
