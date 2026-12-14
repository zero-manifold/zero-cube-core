use zc_algos::{
    boolean_brep, chamfer_corner_2d, chamfer_solid_edges, circular_pattern_segments_2d,
    extend_segment_2d, extract_closed_profiles, extrude_profile, fillet_corner_2d,
    fillet_solid_edges, intersect_plane_surface, intersect_surfaces_marching,
    linear_pattern_segments_2d, mirror_segments_2d, offset_polygon_2d, revolve_profile,
    shell_solid, trim_segment_2d, BooleanOp, BoundedSurface, CadSession, CadStep, ChamferParams,
    ExtrudeParams, FilletParams, Plane, RevolveAxis, RevolveParams, Segment2D, ShellParams,
};
use zc_eval::{tessellate_solid, Depsgraph, FeatureOp};
use zc_math::{BSplineSurface, Point3, Vec3};
use zc_protocol::{BooleanOpKind, Command, CorePayload, ErrorCode, Response, SketchConstraintSpec};
use zc_sketch::{solve_sketch, Constraint2D, Sketch2D, SolveStatus};
use zc_topo::{Brep, FaceSurface, Kernel};

pub(crate) fn try_handle(req_id: u64, cmd: Command) -> Result<Response, Command> {
    if !matches!(
        cmd,
        Command::ExtrudeProfile { .. }
            | Command::RevolveProfile { .. }
            | Command::SolveSketch { .. }
            | Command::BooleanBoxes { .. }
            | Command::ChamferBox { .. }
            | Command::FilletBox { .. }
            | Command::ShellBox { .. }
            | Command::PatternBox { .. }
            | Command::CreateTorus { .. }
            | Command::CreateBSplinePatch { .. }
            | Command::RunCadScript { .. }
            | Command::IntersectSurfaces { .. }
            | Command::ChamferActive { .. }
            | Command::FilletActive { .. }
            | Command::ShellActive { .. }
            | Command::SketchOp2D { .. }
    ) {
        return Err(cmd);
    }
    Ok(handle_inner(req_id, cmd))
}

fn handle_inner(req_id: u64, cmd: Command) -> Response {
    match cmd {
        Command::IntersectSurfaces {
            radius_a,
            radius_b,
            z_offset,
            step_size,
        } => {
            if !radius_a.is_finite()
                || radius_a <= 0.0
                || !step_size.is_finite()
                || step_size <= 0.0
            {
                return Response::err(
                    req_id,
                    ErrorCode::InvalidGeometry,
                    "intersect_surfaces requires finite positive radius_a and step_size",
                );
            }
            let brep = Brep::new();
            let extent = radius_b.abs().max(radius_a) * 1.5;
            let Some(cyl) = BoundedSurface::from_face_surface(
                &brep,
                FaceSurface::Cylindrical {
                    z_min: -extent,
                    z_max: extent,
                    radius: radius_a,
                    segments: 32,
                },
            ) else {
                return Response::err(req_id, ErrorCode::KernelError, "invalid cylinder surface");
            };
            let res = if radius_b > 0.0 {
                let Some(sph) = BoundedSurface::from_face_surface(
                    &brep,
                    FaceSurface::Spherical {
                        radius: radius_b,
                        rings: 24,
                        sectors: 32,
                    },
                ) else {
                    return Response::err(req_id, ErrorCode::KernelError, "invalid sphere surface");
                };
                intersect_surfaces_marching(&brep, &cyl, &sph, step_size)
            } else {
                let plane = Plane {
                    origin: Point3::new(0.0, 0.0, z_offset),
                    normal: Vec3::new(0.0, 0.0, 1.0),
                };
                intersect_plane_surface(&brep, &plane, &cyl, step_size)
            };
            let curves = res
                .curves
                .into_iter()
                .map(|c| {
                    c.points
                        .into_iter()
                        .map(|p| [p.x, p.y, p.z])
                        .collect::<Vec<_>>()
                })
                .collect();
            Response::ok(
                req_id,
                CorePayload::SsiCurves {
                    curves,
                    max_residual: res.max_residual,
                },
            )
        }
        Command::RunCadScript { script_json } => {
            let steps: Vec<CadStep> = match serde_json::from_str(&script_json) {
                Ok(s) => s,
                Err(err) => {
                    return Response::err(
                        req_id,
                        ErrorCode::InvalidRequest,
                        format!("invalid cad script json: {err}"),
                    );
                }
            };
            let mut session = CadSession::new();
            match session.execute_steps(&steps) {
                Ok(report) => Response::ok(
                    req_id,
                    CorePayload::CadReport {
                        steps_executed: report.steps_executed,
                        volume_mm3: report.volume_mm3,
                        mass_g: report.mass_g,
                        construction_points: report.construction_points,
                        step_bytes: report.step_bytes,
                        exported_files: report.exported_files,
                    },
                ),
                Err(err) => Response::err(req_id, ErrorCode::InvalidGeometry, err.to_string()),
            }
        }
        Command::ChamferActive {
            edge_indices,
            distance,
            angle_deg,
        } => {
            crate::active_session::apply_active_chamfer(req_id, &edge_indices, distance, angle_deg)
        }
        Command::FilletActive {
            edge_indices,
            radius,
            segments,
        } => crate::active_session::apply_active_fillet(req_id, &edge_indices, radius, segments),
        Command::ShellActive {
            open_face_indices,
            thickness,
        } => crate::active_session::apply_active_shell(req_id, &open_face_indices, thickness),
        Command::SketchOp2D {
            op,
            segments,
            param,
            vec_a,
            vec_b,
            count,
        } => {
            let segs: Vec<Segment2D> = segments
                .iter()
                .map(|&[x0, y0, x1, y1]| Segment2D::new([x0, y0], [x1, y1]))
                .collect();
            let out: Vec<Segment2D> = match op.as_str() {
                "offset" => {
                    let pts: Vec<[f64; 2]> = segs.iter().map(|s| s.start).collect();
                    match offset_polygon_2d(&pts, param) {
                        Ok(o) => (0..o.len())
                            .map(|i| Segment2D::new(o[i], o[(i + 1) % o.len()]))
                            .collect(),
                        Err(e) => {
                            return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                        }
                    }
                }
                "mirror" => mirror_segments_2d(&segs, vec_a, vec_b),
                "linear_pattern" => linear_pattern_segments_2d(&segs, vec_a[0], vec_a[1], count),
                "circular_pattern" => circular_pattern_segments_2d(&segs, vec_a, count, param),
                "trim" => {
                    let Some((&target, cutters)) = segs.split_first() else {
                        return Response::err(
                            req_id,
                            ErrorCode::InvalidRequest,
                            "trim requires at least one target segment",
                        );
                    };
                    match trim_segment_2d(target, cutters, vec_a) {
                        Ok(o) => o,
                        Err(e) => {
                            return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                        }
                    }
                }
                "extend" => {
                    let Some((&target, boundaries)) = segs.split_first() else {
                        return Response::err(
                            req_id,
                            ErrorCode::InvalidRequest,
                            "extend requires at least one target segment",
                        );
                    };
                    let from_end = count != 0;
                    let reach = if param > 0.0 { param } else { 50.0 };
                    match extend_segment_2d(target, boundaries, from_end, reach) {
                        Ok(o) => vec![o],
                        Err(e) => {
                            return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                        }
                    }
                }
                "fillet_2d" => {
                    if segs.len() < 2 {
                        return Response::err(
                            req_id,
                            ErrorCode::InvalidRequest,
                            "fillet_2d requires two segments",
                        );
                    }
                    let samples = if count >= 4 { count } else { 12 };
                    match fillet_corner_2d(segs[0], segs[1], param, samples) {
                        Ok(o) => o,
                        Err(e) => {
                            return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                        }
                    }
                }
                "chamfer_2d" => {
                    if segs.len() < 2 {
                        return Response::err(
                            req_id,
                            ErrorCode::InvalidRequest,
                            "chamfer_2d requires two segments",
                        );
                    }
                    match chamfer_corner_2d(segs[0], segs[1], param) {
                        Ok(o) => o,
                        Err(e) => {
                            return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                        }
                    }
                }
                _ => {
                    return Response::err(
                        req_id,
                        ErrorCode::InvalidRequest,
                        format!("unknown sketch_op_2d: {op}"),
                    )
                }
            };
            let packed = out
                .into_iter()
                .map(|s| [s.start[0], s.start[1], s.end[0], s.end[1]])
                .collect();
            Response::ok(req_id, CorePayload::SketchSegments { segments: packed })
        }
        Command::ExtrudeProfile {
            points,
            distance,
            symmetric,
        } => {
            if points.len() < 3 {
                return Response::err(
                    req_id,
                    ErrorCode::InvalidGeometry,
                    "extrude_profile requires at least 3 points",
                );
            }
            let segs: Vec<Segment2D> = (0..points.len())
                .map(|i| Segment2D::new(points[i], points[(i + 1) % points.len()]))
                .collect();
            let profiles = match extract_closed_profiles(&segs, 1e-6) {
                Ok(p) => p,
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match tessellate_solid(&brep, solid_id) {
                Ok(mesh) => {
                    crate::active_session::set_active_solid(brep, kernel, solid_id);
                    Response::ok(req_id, CorePayload::Mesh(mesh))
                }
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        Command::CreateTorus {
            major_radius,
            minor_radius,
            rings,
            sectors,
        } => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid_id =
                match brep.make_torus(&kernel, 1, major_radius, minor_radius, rings, sectors) {
                    Ok(id) => id,
                    Err(e) => {
                        return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                };
            match tessellate_solid(&brep, solid_id) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        Command::CreateBSplinePatch {
            degree_u,
            degree_v,
            knots_u,
            knots_v,
            control_points,
            u_samples,
            v_samples,
        } => {
            let cps: Vec<Vec<Point3>> = control_points
                .into_iter()
                .map(|row| {
                    row.into_iter()
                        .map(|[x, y, z]| Point3::new(x, y, z))
                        .collect()
                })
                .collect();
            let surf = match BSplineSurface::new(degree_u, degree_v, knots_u, knots_v, cps) {
                Ok(s) => s,
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e),
            };
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid_id = match brep.make_bspline_patch(&kernel, 1, surf, u_samples, v_samples) {
                Ok(id) => id,
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match tessellate_solid(&brep, solid_id) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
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
                    req_id,
                    ErrorCode::InvalidGeometry,
                    "revolve_profile requires at least 3 points",
                );
            }
            let rev_axis = match axis.to_ascii_lowercase().as_str() {
                "x" => RevolveAxis::X,
                "y" => RevolveAxis::Y,
                _ => {
                    return Response::err(
                        req_id,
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
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
            };
            match tessellate_solid(&brep, solid_id) {
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                Err(err) => Response::err(req_id, err.code, err.message),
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
                        return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                }
            }
            let mut line_ids = Vec::with_capacity(lines.len());
            for [a, b] in lines {
                let (Some(&pa), Some(&pb)) = (pt_ids.get(a), pt_ids.get(b)) else {
                    return Response::err(
                        req_id,
                        ErrorCode::InvalidRequest,
                        "line point index out of bounds",
                    );
                };
                match sk.add_line(pa, pb) {
                    Ok(id) => line_ids.push(id),
                    Err(e) => {
                        return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
                    }
                }
            }
            for c in constraints {
                let mapped = match c {
                    SketchConstraintSpec::FixedPoint { point, x, y } => {
                        let Some(&pt) = pt_ids.get(point) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::FixedPoint { point: pt, x, y }
                    }
                    SketchConstraintSpec::Horizontal { line } => {
                        let Some(&ln) = line_ids.get(line) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Horizontal { line: ln }
                    }
                    SketchConstraintSpec::Vertical { line } => {
                        let Some(&ln) = line_ids.get(line) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Vertical { line: ln }
                    }
                    SketchConstraintSpec::Distance { p1, p2, value } => {
                        let (Some(&pa), Some(&pb)) = (pt_ids.get(p1), pt_ids.get(p2)) else {
                            return Response::err(
                                req_id,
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
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::EqualLength { l1: la, l2: lb }
                    }
                    SketchConstraintSpec::Coincident { p1, p2 } => {
                        let (Some(&pa), Some(&pb)) = (pt_ids.get(p1), pt_ids.get(p2)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::Coincident { p1: pa, p2: pb }
                    }
                    SketchConstraintSpec::Parallel { l1, l2 } => {
                        let (Some(&la), Some(&lb)) = (line_ids.get(l1), line_ids.get(l2)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Parallel { l1: la, l2: lb }
                    }
                    SketchConstraintSpec::Perpendicular { l1, l2 } => {
                        let (Some(&la), Some(&lb)) = (line_ids.get(l1), line_ids.get(l2)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Perpendicular { l1: la, l2: lb }
                    }
                    SketchConstraintSpec::Angle { l1, l2, radians } => {
                        let (Some(&la), Some(&lb)) = (line_ids.get(l1), line_ids.get(l2)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint line index out of bounds",
                            );
                        };
                        Constraint2D::Angle {
                            l1: la,
                            l2: lb,
                            radians,
                        }
                    }
                    SketchConstraintSpec::DistanceX { p1, p2, value } => {
                        let (Some(&pa), Some(&pb)) = (pt_ids.get(p1), pt_ids.get(p2)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::DistanceX {
                            p1: pa,
                            p2: pb,
                            value,
                        }
                    }
                    SketchConstraintSpec::DistanceY { p1, p2, value } => {
                        let (Some(&pa), Some(&pb)) = (pt_ids.get(p1), pt_ids.get(p2)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::DistanceY {
                            p1: pa,
                            p2: pb,
                            value,
                        }
                    }
                    SketchConstraintSpec::PointOnLine { point, line } => {
                        let (Some(&pt), Some(&ln)) = (pt_ids.get(point), line_ids.get(line)) else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint entity index out of bounds",
                            );
                        };
                        Constraint2D::PointOnLine {
                            point: pt,
                            line: ln,
                        }
                    }
                    SketchConstraintSpec::SymmetricPoints { p1, p2, center } => {
                        let (Some(&pa), Some(&pb), Some(&pc)) =
                            (pt_ids.get(p1), pt_ids.get(p2), pt_ids.get(center))
                        else {
                            return Response::err(
                                req_id,
                                ErrorCode::InvalidRequest,
                                "constraint point index out of bounds",
                            );
                        };
                        Constraint2D::SymmetricPoints {
                            p1: pa,
                            p2: pb,
                            center: pc,
                        }
                    }
                };
                if let Err(e) = sk.add_constraint(mapped) {
                    return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string());
                }
            }

            let dof = sk.dof();
            match solve_sketch(&mut sk, max_iters as usize, tol) {
                Ok(status) => {
                    let (converged, max_residual) = match status {
                        SolveStatus::Solved { max_residual, .. } => (true, max_residual),
                        SolveStatus::OverConstrained { .. } => {
                            return Response::err(
                                req_id,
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
                        req_id,
                        CorePayload::SketchSolved {
                            points: out_pts,
                            dof,
                            converged,
                            max_residual,
                        },
                    )
                }
                Err(e) => Response::err(req_id, ErrorCode::KernelError, e.to_string()),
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
                        req_id,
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
                    Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string())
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
                .map_err(|e| Response::err(req_id, ErrorCode::KernelError, e.to_string()))?;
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
                            Err(err) => return Response::err(req_id, err.code, err.message),
                        },
                        None => None,
                    };
                    Response::ok(
                        req_id,
                        CorePayload::BooleanMesh {
                            mesh,
                            contact_points: res.contact_points.len(),
                            contact_segments: res.contact_segments.len(),
                        },
                    )
                }
                Err(e) => Response::err(req_id, ErrorCode::KernelError, e.to_string()),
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
            match chamfer_solid_edges(&mut brep, &kernel, 2, box_id, &edge_indices, params) {
                Ok(cid) => match tessellate_solid(&brep, cid) {
                    Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                    Err(err) => Response::err(req_id, err.code, err.message),
                },
                Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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
                Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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
                    Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
                    Err(err) => Response::err(req_id, err.code, err.message),
                },
                Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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
                Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh.clone())),
                Err(err) => Response::err(req_id, err.code, err.message),
            }
        }
        _ => unreachable!(),
    }
}
