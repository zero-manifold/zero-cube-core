//! Symbolic 2D sketch expressions, exact automatic differentiation, 2D entities, and DOF (`F31-F33`).

pub mod entities;
pub mod expr;

pub use entities::{Arc2D, Circle2D, Entity2D, EntityId, Line2D, Point2D, Sketch2D};
pub use expr::{Expr, ParamId, ParamStore};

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
}
