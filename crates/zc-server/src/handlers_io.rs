use zc_algos::{check_solid_printability, import_step, project_solid_hlr, HlrView};
use zc_eval::{
    evaluate_box, generate_field_lattice_mesh, tessellate_solid, FieldExpr, FieldPatternParams,
};
use zc_protocol::{Command, CorePayload, ErrorCode, Response};
use zc_topo::{Brep, Kernel};

pub(crate) fn try_handle(req_id: u64, cmd: Command) -> Result<Response, Command> {
    if !matches!(
        cmd,
        Command::ExportStep { .. }
            | Command::ImportStep { .. }
            | Command::ExportMesh { .. }
            | Command::FieldPatternBox { .. }
            | Command::ProjectHlrBox { .. }
            | Command::CheckPrintabilityBox { .. }
    ) {
        return Err(cmd);
    }
    Ok(handle_inner(req_id, cmd))
}

fn handle_inner(req_id: u64, cmd: Command) -> Response {
    match cmd {
        Command::ExportStep {
            name,
            width,
            height,
            depth,
            material,
            density_kg_m3,
            placement,
        } => crate::active_session::export_active_step(
            req_id,
            name,
            [width, height, depth],
            material,
            density_kg_m3,
            placement,
        ),
        Command::ImportStep { step_text } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match import_step(&mut brep, &kernel, 1, &step_text) {
                Ok(bodies) => match bodies.first() {
                    Some(first) => {
                        let sid = first.solid_id;
                        match tessellate_solid(&brep, sid) {
                            Ok(mesh) => {
                                crate::active_session::set_active_solid(brep, kernel, sid);
                                Response::ok(req_id, CorePayload::Mesh(mesh))
                            }
                            Err(err) => Response::err(req_id, err.code, err.message),
                        }
                    }
                    None => Response::err(
                        req_id,
                        ErrorCode::InvalidGeometry,
                        "STEP import produced no solids".to_string(),
                    ),
                },
                Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::ExportMesh {
            name,
            width,
            height,
            depth,
            format,
        } => crate::active_session::export_active_mesh(req_id, name, width, height, depth, format),
        Command::FieldPatternBox {
            width,
            height,
            depth,
            counts,
            spacing,
            field_kind,
            min_scale,
            max_scale,
            threshold,
        } => {
            let base = match evaluate_box(width, height, depth) {
                Ok(m) => m,
                Err(err) => return Response::err(req_id, err.code, err.message),
            };
            let field = match field_kind.to_ascii_lowercase().as_str() {
                "gyroid" => FieldExpr::Gyroid {
                    frequency: std::f64::consts::TAU / (spacing[0].max(1.0) * 2.0),
                    iso_offset: 0.5,
                },
                "linear" => FieldExpr::linear_gradient(
                    [0.0, 0.0, 0.0],
                    [1.0, 0.0, 0.0],
                    0.2,
                    1.0,
                    (f64::from(counts[0].max(1)) * spacing[0]).max(1.0),
                ),
                _ => FieldExpr::radial(
                    [0.0, 0.0, 0.0],
                    (f64::from(counts[0].max(1)) * spacing[0]).max(1.0),
                    1.0,
                    0.1,
                ),
            };
            let params = FieldPatternParams {
                counts,
                spacing,
                min_scale,
                max_scale,
                threshold,
            };
            match generate_field_lattice_mesh(&base, &field, &params) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        Command::ProjectHlrBox {
            width,
            height,
            depth,
            view,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            let hlr_view = match view.to_ascii_lowercase().as_str() {
                "top" => HlrView::top(),
                "right" => HlrView::right(),
                "iso" | "isometric" => match HlrView::isometric() {
                    Ok(v) => v,
                    Err(e) => {
                        return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                },
                _ => HlrView::front(),
            };
            match project_solid_hlr(&brep, &kernel, box_id, &hlr_view) {
                Ok(drawing) => {
                    let visible = drawing
                        .visible
                        .into_iter()
                        .map(|(a, b)| [a[0], a[1], b[0], b[1]])
                        .collect();
                    let hidden = drawing
                        .hidden
                        .into_iter()
                        .map(|(a, b)| [a[0], a[1], b[0], b[1]])
                        .collect();
                    Response::ok(
                        req_id,
                        CorePayload::HlrProjection {
                            view,
                            visible,
                            hidden,
                        },
                    )
                }
                Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::CheckPrintabilityBox {
            width,
            height,
            depth,
            min_wall_mm,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match check_solid_printability(&brep, &kernel, box_id, min_wall_mm, 45.0) {
                Ok(rep) => Response::ok(
                    req_id,
                    CorePayload::Printability {
                        printable: rep.printable,
                        watertight: rep.watertight,
                        min_dim_mm: rep.min_dim_mm,
                        overhang_faces: rep.overhang_faces,
                        warnings: rep.warnings,
                    },
                ),
                Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        _ => unreachable!(),
    }
}
