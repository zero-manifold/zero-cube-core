//! Symbolic 2D sketch expressions, exact automatic differentiation, 2D entities, and DOF (`F31-F33`).

pub mod constraints;
pub mod curves_2d;
pub mod diagnostics;
pub mod entities;
pub mod expr;
pub mod solver;

pub use constraints::Constraint2D;
pub use curves_2d::{regular_polygon_segments, slot_segments};
pub use diagnostics::{compute_sketch_diagnostics, SketchConstraintStatus, SketchDiagnostics};
pub use entities::{Arc2D, Circle2D, Entity2D, EntityId, Line2D, Point2D, Sketch2D};
pub use expr::{Expr, ParamId, ParamStore};
pub use solver::{solve_sketch, SolveStatus};

use thiserror::Error;

/// Errors produced by 2D sketch construction, expression evaluation, or Jacobian computation.
#[derive(Debug, Clone, Error, PartialEq)]
pub enum SketchError {
    /// Referenced parameter ID does not exist in [`ParamStore`].
    #[error("unknown parameter id {0:?}")]
    UnknownParam(ParamId),
    /// Referenced entity ID does not exist in [`Sketch2D`].
    #[error("unknown entity id {0:?}")]
    UnknownEntity(EntityId),
    /// Parameter value is non-finite (`NaN` or `Inf`).
    #[error("non-finite parameter value for {0:?}")]
    NonFiniteParam(ParamId),
    /// Division by zero or square root of a negative value during evaluation.
    #[error("math domain error: {0}")]
    DomainError(&'static str),
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::expr::evaluate_jacobian;
    use std::ops::{Add, Mul};

    #[test]
    fn exact_gradient_matches_finite_difference_on_nonlinear_expr() {
        let mut store = ParamStore::new();
        let px = store.add(3.0);
        let py = store.add(4.0);
        assert!(px.is_ok() && py.is_ok());
        if let (Ok(px), Ok(py)) = (px, py) {
            // f(x, y) = sqrt(x^2 + y^2) + sin(x) * cos(y)
            let expr = Expr::param(px)
                .square()
                .add(Expr::param(py).square())
                .sqrt()
                .add(Expr::param(px).sin().mul(Expr::param(py).cos()));

            let res = expr.eval_and_grad(&store);
            assert!(res.is_ok(), "eval_and_grad failed: {res:?}");
            if let Ok((val, grad)) = res {
                let sym_dx = expr.diff(px).eval(&store);
                let sym_dy = expr.diff(py).eval(&store);
                assert!(sym_dx.is_ok() && sym_dy.is_ok());
                if let (Ok(sdx), Ok(sdy)) = (sym_dx, sym_dy) {
                    assert!((grad[0] - sdx).abs() < 1e-12);
                    assert!((grad[1] - sdy).abs() < 1e-12);
                }

                // Compare against central finite difference
                let eps = 1e-6;
                let mut sx = store.clone();
                let _ = sx.set(px, 3.0 + eps);
                let f_px = expr.eval(&sx);
                let _ = sx.set(px, 3.0 - eps);
                let f_mx = expr.eval(&sx);
                if let (Ok(fp), Ok(fm)) = (f_px, f_mx) {
                    let fd_x = (fp - fm) / (2.0 * eps);
                    assert!((grad[0] - fd_x).abs() < 1e-8);
                }
                assert!(val.is_finite());
            }
        }
    }

    #[test]
    fn sketch_entities_and_dof_tracking() {
        let mut sk = Sketch2D::new();
        let p1 = sk.add_point(0.0, 0.0);
        let p2 = sk.add_point(10.0, 0.0);
        let p3 = sk.add_point(0.0, 10.0);
        assert!(p1.is_ok() && p2.is_ok() && p3.is_ok());

        if let (Ok(p1), Ok(p2), Ok(p3)) = (p1, p2, p3) {
            assert!(!sk.is_construction(p1));
            sk.set_construction(p1, true);
            assert!(sk.is_construction(p1));
            assert_eq!(sk.param_count(), 6);
            assert_eq!(sk.dof(), 6);

            assert!(sk.add_line(p1, p2).is_ok());
            assert_eq!(sk.dof(), 6);

            assert!(sk.add_circle(p1, 5.0).is_ok());
            assert_eq!(sk.param_count(), 7);
            assert_eq!(sk.dof(), 7);

            assert!(sk.add_arc(p1, p2, p3).is_ok());
            let eqs = sk.implicit_equations();
            assert_eq!(eqs.len(), 1);
            assert_eq!(sk.equation_count(), 1);
            assert_eq!(sk.dof(), 6);

            let jac = evaluate_jacobian(&eqs, &sk.params);
            assert!(jac.is_ok());
            if let Ok((residuals, matrix)) = jac {
                assert!(residuals[0].abs() < 1e-12);
                assert_eq!(matrix.len(), 1);
                assert_eq!(matrix[0].len(), 7);
            }
        }
    }

    #[test]
    fn solver_converges_square_and_tangent_circle() {
        let mut sk = Sketch2D::new();
        let p0 = sk.add_point(0.3, -0.2);
        let p1 = sk.add_point(9.0, 1.5);
        let p2 = sk.add_point(11.0, 9.0);
        let p3 = sk.add_point(1.0, 12.0);
        let c_pt = sk.add_point(15.0, 6.0);
        assert!(p0.is_ok() && p1.is_ok() && p2.is_ok() && p3.is_ok() && c_pt.is_ok());
        if let (Ok(p0), Ok(p1), Ok(p2), Ok(p3), Ok(c_pt)) = (p0, p1, p2, p3, c_pt) {
            if let (Ok(l0), Ok(l1), Ok(l2), Ok(l3), Ok(circ)) = (
                sk.add_line(p0, p1),
                sk.add_line(p1, p2),
                sk.add_line(p2, p3),
                sk.add_line(p3, p0),
                sk.add_circle(c_pt, 4.0),
            ) {
                let _ = sk.add_constraint(Constraint2D::FixedPoint {
                    point: p0,
                    x: 0.0,
                    y: 0.0,
                });
                let _ = sk.add_constraint(Constraint2D::Horizontal { line: l0 });
                let _ = sk.add_constraint(Constraint2D::Vertical { line: l1 });
                let _ = sk.add_constraint(Constraint2D::Horizontal { line: l2 });
                let _ = sk.add_constraint(Constraint2D::Vertical { line: l3 });
                let _ = sk.add_constraint(Constraint2D::Distance {
                    p1: p0,
                    p2: p1,
                    value: 10.0,
                });
                let _ = sk.add_constraint(Constraint2D::EqualLength { l1: l0, l2: l1 });
                let _ = sk.add_constraint(Constraint2D::Radius {
                    circle: circ,
                    value: 5.0,
                });
                let _ = sk.add_constraint(Constraint2D::TangentLineCircle {
                    line: l1,
                    circle: circ,
                });

                let status = solve_sketch(&mut sk, 100, 1e-9);
                assert!(
                    matches!(status, Ok(SolveStatus::Solved { max_residual, .. }) if max_residual <= 1e-9),
                    "unexpected status: {status:?}"
                );
                if let Ok(pt1) = sk.point(p1) {
                    if let (Ok(x1), Ok(y1)) = (sk.params.get(pt1.x), sk.params.get(pt1.y)) {
                        assert!((x1 - 10.0).abs() < 1e-7);
                        assert!(y1.abs() < 1e-7);
                    }
                }
            }
        }
    }

    #[test]
    fn solver_detects_overconstrained_system() {
        let mut sk = Sketch2D::new();
        if let (Ok(p0), Ok(p1)) = (sk.add_point(0.0, 0.0), sk.add_point(5.0, 0.0)) {
            let _ = sk.add_constraint(Constraint2D::FixedPoint {
                point: p0,
                x: 0.0,
                y: 0.0,
            });
            let _ = sk.add_constraint(Constraint2D::Distance {
                p1: p0,
                p2: p1,
                value: 10.0,
            });
            let _ = sk.add_constraint(Constraint2D::Distance {
                p1: p0,
                p2: p1,
                value: 20.0,
            });
            let _ = sk.add_constraint(Constraint2D::FixedPoint {
                point: p1,
                x: 5.0,
                y: 0.0,
            });
            let status = solve_sketch(&mut sk, 32, 1e-9);
            assert!(matches!(status, Ok(SolveStatus::OverConstrained { .. })));
        }
    }

    #[test]
    fn new_constraints_distance_xy_point_on_line_and_symmetric_converge() {
        let mut sk = Sketch2D::new();
        if let (Ok(p0), Ok(p1), Ok(p2), Ok(p3)) = (
            sk.add_point(0.0, 0.0),
            sk.add_point(4.0, 1.0),
            sk.add_point(-3.0, -1.0),
            sk.add_point(2.0, 2.0),
        ) {
            let _ = sk.add_constraint(Constraint2D::FixedPoint {
                point: p0,
                x: 0.0,
                y: 0.0,
            });
            let _ = sk.add_constraint(Constraint2D::DistanceX {
                p1: p0,
                p2: p1,
                value: 10.0,
            });
            let _ = sk.add_constraint(Constraint2D::DistanceY {
                p1: p0,
                p2: p1,
                value: 4.0,
            });
            let _ = sk.add_constraint(Constraint2D::SymmetricPoints { p1, p2, center: p0 });
            if let Ok(line) = sk.add_line(p0, p1) {
                let _ = sk.add_constraint(Constraint2D::PointOnLine { point: p3, line });
                let _ = sk.add_constraint(Constraint2D::DistanceX {
                    p1: p0,
                    p2: p3,
                    value: 5.0,
                });
            }
            let status = solve_sketch(&mut sk, 80, 1e-9);
            assert!(
                matches!(status, Ok(SolveStatus::Solved { max_residual, .. }) if max_residual <= 1e-8),
                "unexpected status: {status:?}"
            );
            if let (Ok(pt2), Ok(pt3)) = (sk.point(p2), sk.point(p3)) {
                assert!((sk.params.get(pt2.x).unwrap_or(0.0) + 10.0).abs() < 1e-7);
                assert!((sk.params.get(pt2.y).unwrap_or(0.0) + 4.0).abs() < 1e-7);
                assert!((sk.params.get(pt3.y).unwrap_or(0.0) - 2.0).abs() < 1e-7);
            }
        }
    }
}
