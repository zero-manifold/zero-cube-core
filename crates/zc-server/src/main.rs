//! Sidecar IPC server for `zero-cube-core` communicating over newline-delimited JSON.

mod active_session;
mod handlers_batch;
mod handlers_box_ops;
mod handlers_io;
mod handlers_modeling;
mod handlers_sketch_bool;

use std::io::{self, BufRead, Write};
use zc_eval::{evaluate_box, evaluate_cone, evaluate_cylinder, evaluate_sphere};
use zc_protocol::{Command, CorePayload, ErrorCode, Request, Response, PROTOCOL_VERSION};

fn main() -> io::Result<()> {
    if std::env::args().any(|arg| arg == "--version") {
        println!(
            "zc-server {} (protocol {})",
            env!("CARGO_PKG_VERSION"),
            PROTOCOL_VERSION
        );
        return Ok(());
    }

    let stdin = io::stdin();
    let stdout = io::stdout();
    let mut out = io::BufWriter::new(stdout.lock());

    for line_res in stdin.lock().lines() {
        let line = line_res?;
        let trimmed = line.trim();
        if trimmed.is_empty() {
            continue;
        }

        let response = handle_line(trimmed);
        let serialized = match serde_json::to_string(&response) {
            Ok(s) => s,
            Err(err) => {
                let fallback = Response::err(0, ErrorCode::KernelError, err.to_string());
                serde_json::to_string(&fallback).unwrap_or_default()
            }
        };

        writeln!(out, "{serialized}")?;
        out.flush()?;
    }

    Ok(())
}

fn handle_line(line: &str) -> Response {
    let req: Request = match serde_json::from_str(line) {
        Ok(r) => r,
        Err(err) => {
            return Response::err(
                0,
                ErrorCode::InvalidRequest,
                format!("malformed request: {err}"),
            );
        }
    };

    dispatch(req)
}

fn dispatch(req: Request) -> Response {
    match req.command {
        Command::Ping => Response::ok(
            req.id,
            CorePayload::Pong {
                protocol_version: PROTOCOL_VERSION.to_string(),
                core_version: env!("CARGO_PKG_VERSION").to_string(),
            },
        ),
        Command::CreateBox {
            width,
            height,
            depth,
        } => match evaluate_box(width, height, depth) {
            Ok(mesh) => {
                active_session::set_active_box(width, height, depth);
                Response::ok(req.id, CorePayload::Mesh(mesh))
            }
            Err(err) => Response::err(req.id, err.code, err.message),
        },
        Command::CreateCylinder {
            radius,
            height,
            segments,
        } => match evaluate_cylinder(radius, height, segments) {
            Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req.id, err.code, err.message),
        },
        Command::CreateSphere {
            radius,
            rings,
            sectors,
        } => match evaluate_sphere(radius, rings, sectors) {
            Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req.id, err.code, err.message),
        },
        Command::CreateCone {
            bottom_radius,
            top_radius,
            height,
            segments,
        } => match evaluate_cone(bottom_radius, top_radius, height, segments) {
            Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
            Err(err) => Response::err(req.id, err.code, err.message),
        },
        other => match handlers_modeling::try_handle(req.id, other) {
            Ok(resp) => resp,
            Err(other) => match handlers_io::try_handle(req.id, other) {
                Ok(resp) => resp,
                Err(other) => match handlers_batch::try_handle(req.id, other) {
                    Ok(resp) => resp,
                    Err(_) => {
                        Response::err(req.id, ErrorCode::InvalidRequest, "unsupported command")
                    }
                },
            },
        },
    }
}
#[cfg(test)]
mod tests {
    use super::*;
    use zc_protocol::Outcome;

    #[test]
    fn ping_and_create_box_roundtrip() {
        let pong = handle_line(r#"{"id":1,"command":{"type":"ping"}}"#);
        assert_eq!(pong.id, 1);
        assert!(matches!(
            pong.outcome,
            Outcome::Ok {
                payload: CorePayload::Pong { .. }
            }
        ));

        let box_resp = handle_line(
            r#"{"id":2,"command":{"type":"create_box","width":2.0,"height":3.0,"depth":4.0}}"#,
        );
        assert_eq!(box_resp.id, 2);
        assert!(matches!(
            box_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let cyl_resp = handle_line(
            r#"{"id":3,"command":{"type":"create_cylinder","radius":5.0,"height":10.0,"segments":24}}"#,
        );
        assert_eq!(cyl_resp.id, 3);
        assert!(matches!(
            cyl_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let torus_resp = handle_line(
            r#"{"id":4,"command":{"type":"create_torus","major_radius":10.0,"minor_radius":3.0,"rings":24,"sectors":36}}"#,
        );
        assert_eq!(torus_resp.id, 4);
        assert!(matches!(
            torus_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let bsp_resp = handle_line(
            r#"{"id":5,"command":{"type":"create_bspline_patch","degree_u":1,"degree_v":1,"knots_u":[0.0,0.0,1.0,1.0],"knots_v":[0.0,0.0,1.0,1.0],"control_points":[[[0.0,0.0,0.0],[0.0,5.0,0.0]],[[5.0,0.0,0.0],[5.0,5.0,2.0]]],"u_samples":8,"v_samples":8}}"#,
        );
        assert_eq!(bsp_resp.id, 5);
        assert!(matches!(
            bsp_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let ext_resp = handle_line(
            r#"{"id":6,"command":{"type":"extrude_profile","points":[[0,0],[30,0],[30,20],[0,20]],"distance":10.0,"symmetric":false}}"#,
        );
        assert!(matches!(
            ext_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));
        let ch_resp = handle_line(
            r#"{"id":7,"command":{"type":"chamfer_active","edge_indices":[0],"distance":2.0,"angle_deg":45.0}}"#,
        );
        assert!(
            matches!(
                ch_resp.outcome,
                Outcome::Ok {
                    payload: CorePayload::Mesh(_)
                }
            ),
            "ch_resp={ch_resp:?}"
        );

        let sphere_resp = handle_line(
            r#"{"id":4,"command":{"type":"create_sphere","radius":5.0,"rings":12,"sectors":24}}"#,
        );
        assert_eq!(sphere_resp.id, 4);
        assert!(matches!(
            sphere_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let cone_resp = handle_line(
            r#"{"id":5,"command":{"type":"create_cone","bottom_radius":5.0,"top_radius":2.0,"height":10.0,"segments":24}}"#,
        );
        assert_eq!(cone_resp.id, 5);
        assert!(matches!(
            cone_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));
    }

    #[test]
    fn invalid_json_returns_error_without_panic() {
        let resp = handle_line("not-json");
        assert!(matches!(resp.outcome, Outcome::Err { .. }));
    }

    #[test]
    fn invalid_geometry_returns_structured_error() {
        let resp = handle_line(
            r#"{"id":9,"command":{"type":"create_cylinder","radius":-5.0,"height":10.0,"segments":24}}"#,
        );
        assert_eq!(resp.id, 9);
        assert!(matches!(
            resp.outcome,
            Outcome::Err {
                error: zc_protocol::CoreError {
                    code: ErrorCode::InvalidGeometry,
                    ..
                }
            }
        ));
    }

    #[test]
    fn v02_solve_sketch_and_boolean_boxes_roundtrip() {
        let sk_resp = handle_line(
            r#"{"id":10,"command":{"type":"solve_sketch","points":[[0.2,-0.1],[9.5,0.4]],"lines":[[0,1]],"constraints":[{"kind":"fixed_point","point":0,"x":0.0,"y":0.0},{"kind":"horizontal","line":0},{"kind":"distance","p1":0,"p2":1,"value":10.0}],"max_iters":50,"tol":1e-8}}"#,
        );
        assert_eq!(sk_resp.id, 10);
        assert!(matches!(
            sk_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::SketchSolved {
                    converged: true,
                    ..
                }
            }
        ));

        let bool_resp = handle_line(
            r#"{"id":11,"command":{"type":"boolean_boxes","op":"cut","a":{"origin":[0.0,0.0,0.0],"size":[10.0,10.0,10.0]},"b":{"origin":[5.0,0.0,0.0],"size":[10.0,10.0,10.0]}}}"#,
        );
        assert_eq!(bool_resp.id, 11);
        assert!(matches!(
            bool_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::BooleanMesh { mesh: Some(_), .. }
            }
        ));

        let ch_resp = handle_line(
            r#"{"id":12,"command":{"type":"chamfer_box","width":20.0,"height":20.0,"depth":20.0,"edge_indices":[0],"distance":2.0,"angle_deg":45.0}}"#,
        );
        assert_eq!(ch_resp.id, 12);
        assert!(
            matches!(
                ch_resp.outcome,
                Outcome::Ok {
                    payload: CorePayload::Mesh(_)
                }
            ),
            "ch_resp={ch_resp:?}"
        );

        let fil_resp = handle_line(
            r#"{"id":13,"command":{"type":"fillet_box","width":20.0,"height":20.0,"depth":20.0,"edge_indices":[0],"radius":2.0,"segments":8}}"#,
        );
        assert_eq!(fil_resp.id, 13);
        assert!(matches!(
            fil_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let sh_resp = handle_line(
            r#"{"id":14,"command":{"type":"shell_box","width":20.0,"height":10.0,"depth":10.0,"open_face_indices":[1],"thickness":1.5}}"#,
        );
        assert_eq!(sh_resp.id, 14);
        assert!(matches!(
            sh_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let pat_resp = handle_line(
            r#"{"id":15,"command":{"type":"pattern_box","width":4.0,"height":4.0,"depth":4.0,"circular":false,"count1":3,"spacing1":6.0,"count2":2,"spacing2":6.0,"total_angle_deg":360.0}}"#,
        );
        assert_eq!(pat_resp.id, 15);
        assert!(matches!(
            pat_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let step_exp = handle_line(
            r#"{"id":16,"command":{"type":"export_step","name":"Part1","width":10.0,"height":10.0,"depth":10.0,"material":"Aluminum 6061","density_kg_m3":2700.0,"placement":[0.0,0.0,0.0]}}"#,
        );
        assert_eq!(step_exp.id, 16);
        assert!(matches!(
            step_exp.outcome,
            Outcome::Ok {
                payload: CorePayload::StepText { .. }
            }
        ));
        if let Outcome::Ok {
            payload: CorePayload::StepText { step_text },
        } = step_exp.outcome
        {
            let req = serde_json::json!({
                "id": 17,
                "command": {
                    "type": "import_step",
                    "step_text": step_text
                }
            });
            let step_imp = handle_line(&req.to_string());
            assert_eq!(step_imp.id, 17);
            assert!(matches!(
                step_imp.outcome,
                Outcome::Ok {
                    payload: CorePayload::Mesh(_)
                }
            ));
        }

        let stl_exp = handle_line(
            r#"{"id":18,"command":{"type":"export_mesh","name":"Part1","width":10.0,"height":10.0,"depth":10.0,"format":"stl"}}"#,
        );
        assert_eq!(stl_exp.id, 18);
        assert!(matches!(
            stl_exp.outcome,
            Outcome::Ok {
                payload: CorePayload::ExportedMesh {
                    watertight: true,
                    ..
                }
            }
        ));

        let mf_exp = handle_line(
            r#"{"id":19,"command":{"type":"export_mesh","name":"Part1","width":10.0,"height":10.0,"depth":10.0,"format":"3mf"}}"#,
        );
        assert_eq!(mf_exp.id, 19);
        assert!(matches!(
            mf_exp.outcome,
            Outcome::Ok {
                payload: CorePayload::ExportedMesh {
                    watertight: true,
                    ..
                }
            }
        ));

        let fld_resp = handle_line(
            r#"{"id":20,"command":{"type":"field_pattern_box","width":4.0,"height":4.0,"depth":4.0,"counts":[3,3,1],"spacing":[8.0,8.0,8.0],"field_kind":"radial","min_scale":0.3,"max_scale":1.0,"threshold":0.1}}"#,
        );
        assert_eq!(fld_resp.id, 20);
        assert!(matches!(
            fld_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

        let hlr_resp = handle_line(
            r#"{"id":21,"command":{"type":"project_hlr_box","width":10.0,"height":10.0,"depth":10.0,"view":"iso"}}"#,
        );
        assert_eq!(hlr_resp.id, 21);
        assert!(matches!(
            hlr_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::HlrProjection { .. }
            }
        ));

        let dfm_resp = handle_line(
            r#"{"id":22,"command":{"type":"check_printability_box","width":10.0,"height":10.0,"depth":10.0,"min_wall_mm":0.8}}"#,
        );
        assert_eq!(dfm_resp.id, 22);
        assert!(matches!(
            dfm_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Printability {
                    printable: true,
                    watertight: true,
                    ..
                }
            }
        ));
    }
}
