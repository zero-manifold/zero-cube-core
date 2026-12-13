//! Sidecar IPC server for `zero-cube-core` communicating over newline-delimited JSON.

use std::io::{self, BufRead, Write};
use zc_algos::{
    boolean_brep, chamfer_solid_edges, check_solid_printability, export_solid_3mf_watertight,
    export_solid_stl_watertight, export_step, extract_closed_profiles, extrude_profile,
    fillet_solid_edges, import_step, project_solid_hlr, revolve_profile, shell_solid, BooleanOp,
    ChamferParams, ExtrudeParams, FilletParams, HlrView, RevolveAxis, RevolveParams, Segment2D,
    ShellParams, StepExportItem, StlFormat,
};
use zc_eval::{
    evaluate_box, evaluate_cone, evaluate_cylinder, evaluate_sphere, generate_field_lattice_mesh,
    tessellate_solid, Depsgraph, FeatureOp, FieldExpr, FieldPatternParams,
};
use zc_protocol::{
    BooleanOpKind, Command, CorePayload, ErrorCode, Request, Response, SketchConstraintSpec,
    PROTOCOL_VERSION,
};
use zc_sketch::{solve_sketch, Constraint2D, Sketch2D, SolveStatus};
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
        Command::SolveSketch {
            points,
            lines,
            constraints,
            max_iters,
            tol,
        } => {
            let mut sk = Sketch2D::new();
            let mut pt_ids = Vec::with_capacity(points.len());
            for [x, y] in points {
                match sk.add_point(x, y) {
                    Ok(id) => pt_ids.push(id),
                    Err(e) => {
                        return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                }
            }
            let mut line_ids = Vec::with_capacity(lines.len());
            for [a, b] in lines {
                let (Some(&pa), Some(&pb)) = (pt_ids.get(a), pt_ids.get(b)) else {
                    return Response::err(
                        req.id,
                        ErrorCode::InvalidRequest,
                        "line point index out of bounds",
                    );
                };
                match sk.add_line(pa, pb) {
                    Ok(id) => line_ids.push(id),
                    Err(e) => {
                        return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                }
            }
            for c in constraints {
                let mapped = match c {
                    SketchConstraintSpec::FixedPoint { point, x, y } => {
                        let Some(&pt) = pt_ids.get(point) else {
                            return Response::err(
                                req.id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::FixedPoint { point: pt, x, y }
                    }
                    SketchConstraintSpec::Horizontal { line } => {
                        let Some(&ln) = line_ids.get(line) else {
                            return Response::err(
                                req.id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Horizontal { line: ln }
                    }
                    SketchConstraintSpec::Vertical { line } => {
                        let Some(&ln) = line_ids.get(line) else {
                            return Response::err(
                                req.id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Vertical { line: ln }
                    }
                    SketchConstraintSpec::Distance { p1, p2, value } => {
                        let (Some(&pa), Some(&pb)) = (pt_ids.get(p1), pt_ids.get(p2)) else {
                            return Response::err(
                                req.id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::Distance {
                            p1: pa,
                            p2: pb,
                            value,
                        }
                    }
                    SketchConstraintSpec::EqualLength { l1, l2 } => {
                        let (Some(&la), Some(&lb)) = (line_ids.get(l1), line_ids.get(l2)) else {
                            return Response::err(
                                req.id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::EqualLength { l1: la, l2: lb }
                    }
                };
                if let Err(e) = sk.add_constraint(mapped) {
                    return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string());
                }
            }

            let dof = sk.dof();
            match solve_sketch(&mut sk, max_iters as usize, tol) {
                Ok(status) => {
                    let (converged, max_residual) = match status {
                        SolveStatus::Solved { max_residual, .. } => (true, max_residual),
                        SolveStatus::OverConstrained { .. } => {
                            return Response::err(
                                req.id,
                                ErrorCode::InvalidGeometry,
                                "sketch is over-constrained",
                            );
                        }
                        _ => (false, 1.0),
                    };
                    let out_pts: Vec<[f64; 2]> = pt_ids
                        .iter()
                        .filter_map(|&pid| {
                            let p = sk.point(pid).ok()?;
                            let x = sk.params.get(p.x).ok()?;
                            let y = sk.params.get(p.y).ok()?;
                            Some([x, y])
                        })
                        .collect();
                    Response::ok(
                        req.id,
                        CorePayload::SketchSolved {
                            points: out_pts,
                            dof,
                            converged,
                            max_residual,
                        },
                    )
                }
                Err(e) => Response::err(req.id, ErrorCode::KernelError, e.to_string()),
            }
        }
        Command::BooleanBoxes { op, a, b } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let build_box = |brep: &mut Brep,
                             fid: u64,
                             origin: [f64; 3],
                             size: [f64; 3]|
             -> Result<zc_topo::SolidId, Response> {
                if size.iter().any(|&v| !v.is_finite() || v <= 1e-9) {
                    return Err(Response::err(
                        req.id,
                        ErrorCode::InvalidGeometry,
                        "box operand dimensions must be finite and > 1e-9",
                    ));
                }
                let segs = [
                    Segment2D::new([origin[0], origin[1]], [origin[0] + size[0], origin[1]]),
                    Segment2D::new(
                        [origin[0] + size[0], origin[1]],
                        [origin[0] + size[0], origin[1] + size[1]],
                    ),
                    Segment2D::new(
                        [origin[0] + size[0], origin[1] + size[1]],
                        [origin[0], origin[1] + size[1]],
                    ),
                    Segment2D::new([origin[0], origin[1] + size[1]], [origin[0], origin[1]]),
                ];
                let profs = extract_closed_profiles(&segs, 1e-6).map_err(|e| {
                    Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string())
                })?;
                let sid = extrude_profile(
                    brep,
                    &kernel,
                    fid,
                    &profs[0],
                    ExtrudeParams {
                        distance: size[2],
                        symmetric: false,
                    },
                )
                .map_err(|e| Response::err(req.id, ErrorCode::KernelError, e.to_string()))?;
                if origin[2].abs() > 0.0 {
                    let s = &brep.solids[sid.index() as usize];
                    let mut seen = std::collections::HashSet::new();
                    for &sh in &s.shells {
                        for &f in &brep.shells[sh.index() as usize].faces {
                            let lp = brep.faces[f.index() as usize].outer_loop;
                            for &v in &brep.loops[lp.index() as usize].vertices {
                                if seen.insert(v) {
                                    brep.vertices[v.index() as usize].point.z += origin[2];
                                }
                            }
                        }
                    }
                }
                Ok(sid)
            };

            let sa = match build_box(&mut brep, 1, a.origin, a.size) {
                Ok(id) => id,
                Err(resp) => return resp,
            };
            let sb = match build_box(&mut brep, 2, b.origin, b.size) {
                Ok(id) => id,
                Err(resp) => return resp,
            };
            let bop = match op {
                BooleanOpKind::Union => BooleanOp::Union,
                BooleanOpKind::Cut => BooleanOp::Cut,
                BooleanOpKind::Intersect => BooleanOp::Intersect,
            };
            match boolean_brep(&mut brep, &kernel, 3, sa, sb, bop) {
                Ok(res) => {
                    let mesh = match res.solid {
                        Some(sid) => match tessellate_solid(&brep, sid) {
                            Ok(m) => Some(m),
                            Err(err) => return Response::err(req.id, err.code, err.message),
                        },
                        None => None,
                    };
                    Response::ok(
                        req.id,
                        CorePayload::BooleanMesh {
                            mesh,
                            contact_points: res.contact_points.len(),
                            contact_segments: res.contact_segments.len(),
                        },
                    )
                }
                Err(e) => Response::err(req.id, ErrorCode::KernelError, e.to_string()),
            }
        }
        Command::ChamferBox {
            width,
            height,
            depth,
            edge_indices,
            distance,
            angle_deg,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            let params = if (angle_deg - 45.0).abs() <= 1e-6 {
                ChamferParams::Equal { distance }
            } else {
                ChamferParams::DistanceAngle {
                    distance,
                    angle_deg,
                }
            };
            match chamfer_solid_edges(&mut brep, &kernel, 2, box_id, &edge_indices, params) {
                Ok(cid) => match tessellate_solid(&brep, cid) {
                    Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                    Err(err) => Response::err(req.id, err.code, err.message),
                },
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::FilletBox {
            width,
            height,
            depth,
            edge_indices,
            radius,
            segments,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match fillet_solid_edges(
                &mut brep,
                &kernel,
                2,
                box_id,
                &edge_indices,
                FilletParams { radius, segments },
            ) {
                Ok(fid) => match tessellate_solid(&brep, fid) {
                    Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                    Err(err) => Response::err(req.id, err.code, err.message),
                },
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::ShellBox {
            width,
            height,
            depth,
            open_face_indices,
            thickness,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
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
                    Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                    Err(err) => Response::err(req.id, err.code, err.message),
                },
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::PatternBox {
            width,
            height,
            depth,
            circular,
            count1,
            spacing1,
            count2,
            spacing2,
            total_angle_deg,
        } => {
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
                Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh.clone())),
                Err(err) => Response::err(req.id, err.code, err.message),
            }
        }
        Command::ExportStep {
            name,
            width,
            height,
            depth,
            material,
            density_kg_m3,
            placement,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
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
                Ok(step_text) => Response::ok(req.id, CorePayload::StepText { step_text }),
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::ImportStep { step_text } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match import_step(&mut brep, &kernel, 1, &step_text) {
                Ok(bodies) => match bodies.first() {
                    Some(first) => match tessellate_solid(&brep, first.solid_id) {
                        Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                        Err(err) => Response::err(req.id, err.code, err.message),
                    },
                    None => Response::err(
                        req.id,
                        ErrorCode::InvalidGeometry,
                        "STEP import produced no solids".to_string(),
                    ),
                },
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            }
        }
        Command::ExportMesh {
            name,
            width,
            height,
            depth,
            format,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
                Ok(id) => id,
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            let fmt_lower = format.to_ascii_lowercase();
            if fmt_lower == "3mf" {
                match export_solid_3mf_watertight(&brep, &kernel, box_id) {
                    Ok((bytes, rep)) => Response::ok(
                        req.id,
                        CorePayload::ExportedMesh {
                            format: "3mf".to_string(),
                            content: String::from_utf8_lossy(&bytes).into_owned(),
                            watertight: rep.is_watertight,
                            slivers_removed: rep.slivers_removed,
                        },
                    ),
                    Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
                }
            } else {
                match export_solid_stl_watertight(&brep, &kernel, box_id, &name, StlFormat::Ascii) {
                    Ok((bytes, rep)) => {
                        let content = String::from_utf8_lossy(&bytes).into_owned();
                        Response::ok(
                            req.id,
                            CorePayload::ExportedMesh {
                                format: "stl".to_string(),
                                content,
                                watertight: rep.is_watertight,
                                slivers_removed: rep.slivers_removed,
                            },
                        )
                    }
                    Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
                }
            }
        }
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
                Err(err) => return Response::err(req.id, err.code, err.message),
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
                Ok(mesh) => Response::ok(req.id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req.id, err.code, err.message),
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
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            let hlr_view = match view.to_ascii_lowercase().as_str() {
                "top" => HlrView::top(),
                "right" => HlrView::right(),
                "iso" | "isometric" => match HlrView::isometric() {
                    Ok(v) => v,
                    Err(e) => {
                        return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string())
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
                        req.id,
                        CorePayload::HlrProjection {
                            view,
                            visible,
                            hidden,
                        },
                    )
                }
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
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
                Err(e) => return Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match check_solid_printability(&brep, &kernel, box_id, min_wall_mm, 45.0) {
                Ok(rep) => Response::ok(
                    req.id,
                    CorePayload::Printability {
                        printable: rep.printable,
                        watertight: rep.watertight,
                        min_dim_mm: rep.min_dim_mm,
                        overhang_faces: rep.overhang_faces,
                        warnings: rep.warnings,
                    },
                ),
                Err(e) => Response::err(req.id, ErrorCode::InvalidGeometry, e.to_string()),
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
        assert!(matches!(
            ch_resp.outcome,
            Outcome::Ok {
                payload: CorePayload::Mesh(_)
            }
        ));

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
