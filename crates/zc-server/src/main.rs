//! Sidecar IPC server for `zero-cube-core` communicating over newline-delimited JSON.

use std::io::{self, BufRead, Write};
use zc_algos::{
    extract_closed_profiles, extrude_profile, revolve_profile, ExtrudeParams, RevolveAxis,
    RevolveParams, Segment2D,
};
use zc_eval::{evaluate_box, evaluate_cone, evaluate_cylinder, evaluate_sphere, tessellate_solid};
use zc_protocol::{Command, CorePayload, ErrorCode, Request, Response, PROTOCOL_VERSION};
use zc_topo::{Brep, Kernel};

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
            Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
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
        Command::ExtrudeProfile {
            points,
            distance,
            symmetric,
        } => {
            if points.len() < 3 {
                return Response::err(
                    req.id,
                    ErrorCode::InvalidGeometry,
                    "extrude_profile requires at least 3 points",
                );
            }
            let segs: Vec<Segment2D> = (0..points.len())
                .map(|i| Segment2D::new(points[i], points[(i + 1) % points.len()]))
                .collect();
            let profiles = match extract_closed_profiles(&segs, 1e-6) {
                Ok(p) => p,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid_id = match extrude_profile(
                &mut brep,
                &kernel,
                1,
                &profiles[0],
                ExtrudeParams {
                    distance,
                    symmetric,
                },
            ) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match tessellate_solid(&brep, solid_id) {
                Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req.id, err.code, err.message),
            }
        }
        Command::RevolveProfile {
            points,
            axis,
            angle_radians,
            segments,
        } => {
            if points.len() < 3 {
                return Response::err(
                    req.id,
                    ErrorCode::InvalidGeometry,
                    "revolve_profile requires at least 3 points",
                );
            }
            let rev_axis = match axis.to_ascii_lowercase().as_str() {
                "x" => RevolveAxis::X,
                "y" => RevolveAxis::Y,
                _ => {
                    return Response::err(
                        req.id,
                        ErrorCode::InvalidRequest,
                        "revolve axis must be \"x\" or \"y\"",
                    );
                }
            };
            let segs: Vec<Segment2D> = (0..points.len())
                .map(|i| Segment2D::new(points[i], points[(i + 1) % points.len()]))
                .collect();
            let profiles = match extract_closed_profiles(&segs, 1e-6) {
                Ok(p) => p,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid_id = match revolve_profile(
                &mut brep,
                &kernel,
                1,
                &profiles[0],
                rev_axis,
                RevolveParams {
                    angle_radians,
                    segments,
                },
            ) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match tessellate_solid(&brep, solid_id) {
                Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req.id, err.code, err.message),
            }
        }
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
}
