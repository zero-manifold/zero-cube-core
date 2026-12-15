//! Stateful active-solid session for chaining modeling operations (`Extrude -> Chamfer -> Fillet -> Shell`).

use std::sync::Mutex;

use zc_algos::{
    boolean_brep, chamfer_solid_edges, export_solid_3mf_watertight, export_solid_stl_watertight,
    export_step, extrude_profile, fillet_solid_edges, shell_solid, BooleanOp, ChamferParams,
    ExtrudeParams, FilletParams, Profile2D, ShellParams, StepExportItem, StlFormat,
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

pub(crate) fn tessellate_active() -> Option<Result<zc_protocol::MeshData, zc_protocol::CoreError>> {
    let guard = ACTIVE_SOLID.lock().ok()?;
    let active = guard.as_ref()?;
    Some(tessellate_solid(&active.brep, active.solid_id))
}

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

pub(crate) fn apply_active_extrude(
    req_id: u64,
    profile: &Profile2D,
    distance: f64,
    symmetric: bool,
    operation: Option<&str>,
) -> Response {
    let op_mode = operation.unwrap_or("new").to_ascii_lowercase();
    if op_mode == "join" || op_mode == "cut" {
        if let Ok(mut guard) = ACTIVE_SOLID.lock() {
            if let Some(active) = guard.as_mut() {
                let fid_tool = active.next_feature_id;
                let tool_id = match extrude_profile(
                    &mut active.brep,
                    &active.kernel,
                    fid_tool,
                    profile,
                    ExtrudeParams {
                        distance,
                        symmetric,
                    },
                ) {
                    Ok(id) => id,
                    Err(e) => {
                        return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                };
                let bool_op = if op_mode == "cut" {
                    BooleanOp::Cut
                } else {
                    BooleanOp::Union
                };
                let fid_bool = fid_tool + 1;
                return match boolean_brep(
                    &mut active.brep,
                    &active.kernel,
                    fid_bool,
                    active.solid_id,
                    tool_id,
                    bool_op,
                ) {
                    Ok(res) => match res.solid {
                        Some(out_id) => {
                            active.solid_id = out_id;
                            active.next_feature_id = fid_bool + 1;
                            match tessellate_solid(&active.brep, out_id) {
                                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                                Err(err) => Response::err(req_id, err.code, err.message),
                            }
                        }
                        None => Response::err(
                            req_id,
                            ErrorCode::InvalidGeometry,
                            "boolean extrude resulted in empty solid",
                        ),
                    },
                    Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
                };
            }
        }
    }

    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid_id = match extrude_profile(
        &mut brep,
        &kernel,
        1,
        profile,
        ExtrudeParams {
            distance,
            symmetric,
        },
    ) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    match tessellate_solid(&brep, solid_id) {
        Ok(mesh) => {
            set_active_solid(brep, kernel, solid_id);
            Response::ok(req_id, CorePayload::Mesh(mesh))
        }
        Err(err) => Response::err(req_id, err.code, err.message),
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

pub(crate) fn export_active_step(
    req_id: u64,
    name: String,
    fallback_dims: [f64; 3],
    material: Option<String>,
    density_kg_m3: Option<f64>,
    placement: [f64; 3],
) -> Response {
    if let Ok(guard) = ACTIVE_SOLID.lock() {
        if let Some(active) = guard.as_ref() {
            return match export_step(
                &active.brep,
                &active.kernel,
                &[StepExportItem {
                    name,
                    solid_id: active.solid_id,
                    material,
                    density_kg_m3,
                    placement,
                }],
            ) {
                Ok(step_text) => Response::ok(req_id, CorePayload::StepText { step_text }),
                Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            };
        }
    }
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(
        &kernel,
        1,
        fallback_dims[0],
        fallback_dims[1],
        fallback_dims[2],
    ) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    match export_step(
        &brep,
        &kernel,
        &[StepExportItem {
            name,
            solid_id: box_id,
            material,
            density_kg_m3,
            placement,
        }],
    ) {
        Ok(step_text) => Response::ok(req_id, CorePayload::StepText { step_text }),
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

pub(crate) fn export_active_mesh(
    req_id: u64,
    name: String,
    width: f64,
    height: f64,
    depth: f64,
    format: String,
) -> Response {
    let fmt_lower = format.to_ascii_lowercase();
    if let Ok(guard) = ACTIVE_SOLID.lock() {
        if let Some(active) = guard.as_ref() {
            return export_solid_with_format(
                req_id,
                &active.brep,
                &active.kernel,
                active.solid_id,
                &name,
                &fmt_lower,
            );
        }
    }
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    export_solid_with_format(req_id, &brep, &kernel, box_id, &name, &fmt_lower)
}

fn export_solid_with_format(
    req_id: u64,
    brep: &Brep,
    kernel: &Kernel,
    solid_id: SolidId,
    name: &str,
    fmt_lower: &str,
) -> Response {
    if fmt_lower == "3mf" {
        match export_solid_3mf_watertight(brep, kernel, solid_id) {
            Ok((bytes, rep)) => Response::ok(
                req_id,
                CorePayload::ExportedMesh {
                    format: "3mf".to_string(),
                    content: String::from_utf8_lossy(&bytes).into_owned(),
                    watertight: rep.is_watertight,
                    slivers_removed: rep.slivers_removed,
                },
            ),
            Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
        }
    } else {
        match export_solid_stl_watertight(brep, kernel, solid_id, name, StlFormat::Ascii) {
            Ok((bytes, rep)) => Response::ok(
                req_id,
                CorePayload::ExportedMesh {
                    format: "stl".to_string(),
                    content: String::from_utf8_lossy(&bytes).into_owned(),
                    watertight: rep.is_watertight,
                    slivers_removed: rep.slivers_removed,
                },
            ),
            Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_algos::{extract_closed_profiles, Segment2D};

    #[test]
    fn chained_extrude_new_and_cut_updates_active_solid() {
        let base_pts = [[0.0, 0.0], [20.0, 0.0], [20.0, 20.0], [0.0, 20.0]];
        let base_segs: Vec<Segment2D> = (0..4)
            .map(|i| Segment2D::new(base_pts[i], base_pts[(i + 1) % 4]))
            .collect();
        let base_profs = extract_closed_profiles(&base_segs, 1e-6);
        assert!(base_profs.is_ok());
        if let Ok(profs) = base_profs {
            let r1 = apply_active_extrude(1, &profs[0], 10.0, false, Some("new"));
            assert!(matches!(r1.outcome, zc_protocol::Outcome::Ok { .. }));
        }

        let r3 = apply_active_chamfer(2, &[0], 1.0, 45.0);
        assert!(matches!(r3.outcome, zc_protocol::Outcome::Ok { .. }));

        let r5 = export_active_mesh(3, "Part1".to_string(), 20.0, 20.0, 10.0, "stl".to_string());
        assert!(
            matches!(r5.outcome, zc_protocol::Outcome::Ok { .. }),
            "r5 failed: {:?}",
            r5.outcome
        );

        let cut_pts = [[5.0, 5.0], [15.0, 5.0], [15.0, 15.0], [5.0, 15.0]];
        let cut_segs: Vec<Segment2D> = (0..4)
            .map(|i| Segment2D::new(cut_pts[i], cut_pts[(i + 1) % 4]))
            .collect();
        let cut_profs = extract_closed_profiles(&cut_segs, 1e-6);
        assert!(cut_profs.is_ok());
        if let Ok(profs) = cut_profs {
            let r2 = apply_active_extrude(4, &profs[0], 10.0, false, Some("cut"));
            assert!(matches!(r2.outcome, zc_protocol::Outcome::Ok { .. }));
        }

        let r4 = export_active_step(
            5,
            "Part1".to_string(),
            [20.0, 20.0, 10.0],
            Some("Aluminum 6061".to_string()),
            Some(2700.0),
            [0.0, 0.0, 0.0],
        );
        assert!(matches!(r4.outcome, zc_protocol::Outcome::Ok { .. }));
    }
}
