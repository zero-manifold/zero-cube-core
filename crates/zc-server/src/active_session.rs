//! Stateful active-solid session for chaining modeling operations (`Extrude -> Chamfer -> Fillet -> Shell`).

use std::sync::Mutex;

use zc_algos::{
    chamfer_solid_edges, fillet_solid_edges, shell_solid, ChamferParams, FilletParams, ShellParams,
};
use zc_eval::tessellate_solid;
use zc_protocol::{CorePayload, ErrorCode, Response};
use zc_topo::{Brep, Kernel, SolidId};

pub(crate) struct ActiveSolid {
    pub brep: Brep,
    pub kernel: Kernel,
    pub solid_id: SolidId,
    pub next_feature_id: u64,
}

static ACTIVE_SOLID: Mutex<Option<ActiveSolid>> = Mutex::new(None);

pub(crate) fn set_active_solid(brep: Brep, kernel: Kernel, solid_id: SolidId) {
    if let Ok(mut guard) = ACTIVE_SOLID.lock() {
        *guard = Some(ActiveSolid {
            brep,
            kernel,
            solid_id,
            next_feature_id: 2,
        });
    }
}

pub(crate) fn set_active_box(width: f64, height: f64, depth: f64) {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    if let Ok(solid_id) = brep.make_box(&kernel, 1, width, height, depth) {
        set_active_solid(brep, kernel, solid_id);
    }
}

pub(crate) fn apply_active_chamfer(
    req_id: u64,
    edge_indices: &[usize],
    distance: f64,
    angle_deg: f64,
) -> Response {
    let Ok(mut guard) = ACTIVE_SOLID.lock() else {
        return Response::err(req_id, ErrorCode::KernelError, "session lock poisoned");
    };
    let Some(active) = guard.as_mut() else {
        return Response::err(
            req_id,
            ErrorCode::InvalidRequest,
            "no active solid in session; create or extrude a body first",
        );
    };
    let params = if (angle_deg - 45.0).abs() <= 1e-6 {
        ChamferParams::Equal { distance }
    } else {
        ChamferParams::DistanceAngle {
            distance,
            angle_deg,
        }
    };
    let fid = active.next_feature_id;
    match chamfer_solid_edges(
        &mut active.brep,
        &active.kernel,
        fid,
        active.solid_id,
        edge_indices,
        params,
    ) {
        Ok(cid) => {
            active.solid_id = cid;
            active.next_feature_id += 1;
            match tessellate_solid(&active.brep, cid) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

pub(crate) fn apply_active_fillet(
    req_id: u64,
    edge_indices: &[usize],
    radius: f64,
    segments: u32,
) -> Response {
    let Ok(mut guard) = ACTIVE_SOLID.lock() else {
        return Response::err(req_id, ErrorCode::KernelError, "session lock poisoned");
    };
    let Some(active) = guard.as_mut() else {
        return Response::err(
            req_id,
            ErrorCode::InvalidRequest,
            "no active solid in session; create or extrude a body first",
        );
    };
    let fid = active.next_feature_id;
    match fillet_solid_edges(
        &mut active.brep,
        &active.kernel,
        fid,
        active.solid_id,
        edge_indices,
        FilletParams { radius, segments },
    ) {
        Ok(fid_out) => {
            active.solid_id = fid_out;
            active.next_feature_id += 1;
            match tessellate_solid(&active.brep, fid_out) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

pub(crate) fn apply_active_shell(
    req_id: u64,
    open_face_indices: &[usize],
    thickness: f64,
) -> Response {
    let Ok(mut guard) = ACTIVE_SOLID.lock() else {
        return Response::err(req_id, ErrorCode::KernelError, "session lock poisoned");
    };
    let Some(active) = guard.as_mut() else {
        return Response::err(
            req_id,
            ErrorCode::InvalidRequest,
            "no active solid in session; create or extrude a body first",
        );
    };
    let fid = active.next_feature_id;
    match shell_solid(
        &mut active.brep,
        &active.kernel,
        fid,
        active.solid_id,
        &ShellParams {
            open_face_indices: open_face_indices.to_vec(),
            thickness,
        },
    ) {
        Ok(sid) => {
            active.solid_id = sid;
            active.next_feature_id += 1;
            match tessellate_solid(&active.brep, sid) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}
