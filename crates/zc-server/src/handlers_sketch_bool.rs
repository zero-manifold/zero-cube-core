//! IPC handlers for 2D constraint solving (`SolveSketch`) and B-Rep box booleans (`BooleanBoxes`).

use zc_algos::{
    boolean_brep, extract_closed_profiles, extrude_profile, BooleanOp, ExtrudeParams, Segment2D,
};
use zc_eval::tessellate_solid;
use zc_protocol::{
    BooleanOpKind, BoxOperand, CorePayload, ErrorCode, Response, SketchConstraintSpec,
};
use zc_sketch::{solve_sketch, Constraint2D, Sketch2D, SolveStatus};
use zc_topo::{Brep, Kernel};

pub(crate) fn handle_solve_sketch(
    req_id: u64,
    points: Vec<[f64; 2]>,
    lines: Vec<[usize; 2]>,
    constraints: Vec<SketchConstraintSpec>,
    max_iters: u32,
    tol: f64,
) -> Response {
    let mut sk = Sketch2D::new();
    let mut pt_ids = Vec::with_capacity(points.len());
    for [x, y] in points {
        match sk.add_point(x, y) {
            Ok(id) => pt_ids.push(id),
            Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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
            Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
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

pub(crate) fn handle_boolean_boxes(
    req_id: u64,
    op: BooleanOpKind,
    a: BoxOperand,
    b: BoxOperand,
) -> Response {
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
        let profs = extract_closed_profiles(&segs, 1e-6)
            .map_err(|e| Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()))?;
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
