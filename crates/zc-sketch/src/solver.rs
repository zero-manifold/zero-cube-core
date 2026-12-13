//! Damped Newton-Raphson / Levenberg-Marquardt 2D sketch solver (`F36`).

use zc_math::DEFAULT_TOLERANCE;

use crate::entities::Sketch2D;
use crate::expr::evaluate_jacobian;
use crate::SketchError;

/// Outcome of solving a [`Sketch2D`] constraint system.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SolveStatus {
    /// All constraint residuals converged below tolerance.
    Solved {
        /// Iterations executed.
        iterations: usize,
        /// Final maximum absolute residual.
        max_residual: f64,
        /// Remaining degrees of freedom.
        dof: usize,
    },
    /// More equations than free parameters or conflicting constraints prevented convergence.
    OverConstrained {
        /// Final maximum absolute residual.
        max_residual: f64,
        /// Excess equations over parameters (`0` if conflicting at equal/under count).
        excess_equations: usize,
    },
    /// Solver hit the iteration budget without converging within tolerance.
    DidNotConverge {
        /// Final maximum absolute residual.
        max_residual: f64,
    },
}

/// Solves `sketch` parameters in place using Levenberg-Marquardt damping.
pub fn solve_sketch(
    sketch: &mut Sketch2D,
    max_iters: usize,
    tolerance: f64,
) -> Result<SolveStatus, SketchError> {
    let eqs = sketch.all_equations()?;
    let n = sketch.param_count();
    let m = eqs.len();
    let tol = tolerance.max(DEFAULT_TOLERANCE);

    if m == 0 || n == 0 {
        return Ok(SolveStatus::Solved {
            iterations: 0,
            max_residual: 0.0,
            dof: sketch.dof(),
        });
    }

    let mut lambda = 1e-6_f64;

    for iter in 0..max_iters {
        let (residuals, jac) = evaluate_jacobian(&eqs, &sketch.params)?;
        let max_residual = residuals.iter().map(|r| r.abs()).fold(0.0_f64, f64::max);
        if max_residual <= tol {
            if m > n {
                return Ok(SolveStatus::OverConstrained {
                    max_residual,
                    excess_equations: m - n,
                });
            }
            return Ok(SolveStatus::Solved {
                iterations: iter,
                max_residual,
                dof: sketch.dof(),
            });
        }

        let current_norm_sq: f64 = residuals.iter().map(|r| r * r).sum();
        let (mut normal, rhs) = build_normal_system(&jac, &residuals, n, lambda);

        let Some(delta) = solve_dense_linear(&mut normal, &rhs) else {
            lambda *= 10.0;
            if lambda > 1e12 {
                return Ok(SolveStatus::OverConstrained {
                    max_residual,
                    excess_equations: m.saturating_sub(n),
                });
            }
            continue;
        };

        let mut candidate = sketch.params.clone();
        for (i, &dp) in delta.iter().enumerate() {
            let pid = crate::expr::ParamId(i as u32);
            let cur = candidate.get(pid)?;
            candidate.set(pid, cur + dp)?;
        }

        let (next_res, _) = evaluate_jacobian(&eqs, &candidate)?;
        let next_norm_sq: f64 = next_res.iter().map(|r| r * r).sum();

        if next_norm_sq < current_norm_sq {
            sketch.params = candidate;
            lambda = (lambda * 0.3).max(1e-12);
        } else {
            lambda *= 10.0;
            if lambda > 1e12 {
                return Ok(if m > n {
                    SolveStatus::OverConstrained {
                        max_residual,
                        excess_equations: m - n,
                    }
                } else {
                    SolveStatus::DidNotConverge { max_residual }
                });
            }
        }
    }

    let (residuals, _) = evaluate_jacobian(&eqs, &sketch.params)?;
    let max_residual = residuals.iter().map(|r| r.abs()).fold(0.0_f64, f64::max);
    if max_residual <= tol && m <= n {
        return Ok(SolveStatus::Solved {
            iterations: max_iters,
            max_residual,
            dof: sketch.dof(),
        });
    }
    Ok(if m > n {
        SolveStatus::OverConstrained {
            max_residual,
            excess_equations: m - n,
        }
    } else {
        SolveStatus::DidNotConverge { max_residual }
    })
}

fn build_normal_system(
    jac: &[Vec<f64>],
    residuals: &[f64],
    n: usize,
    lambda: f64,
) -> (Vec<Vec<f64>>, Vec<f64>) {
    let mut a = vec![vec![0.0_f64; n]; n];
    let mut b = vec![0.0_f64; n];

    for (row, &r) in jac.iter().zip(residuals.iter()) {
        for j in 0..n {
            let j_rj = row[j];
            if j_rj == 0.0 {
                continue;
            }
            b[j] -= j_rj * r;
            for k in 0..n {
                a[j][k] += j_rj * row[k];
            }
        }
    }

    for (i, row) in a.iter_mut().enumerate() {
        row[i] += lambda * (1.0 + row[i].abs());
    }

    (a, b)
}

fn solve_dense_linear(a: &mut [Vec<f64>], b: &[f64]) -> Option<Vec<f64>> {
    let n = b.len();
    let mut rhs = b.to_vec();

    for col in 0..n {
        let mut pivot_row = col;
        let mut pivot_val = a[col][col].abs();
        for (r, row) in a.iter().enumerate().skip(col + 1) {
            let v = row[col].abs();
            if v > pivot_val {
                pivot_val = v;
                pivot_row = r;
            }
        }
        if !pivot_val.is_finite() || pivot_val <= 1e-15 {
            return None;
        }
        if pivot_row != col {
            a.swap(col, pivot_row);
            rhs.swap(col, pivot_row);
        }

        let diag = a[col][col];
        for r in (col + 1)..n {
            let factor = a[r][col] / diag;
            if factor == 0.0 {
                continue;
            }
            a[r][col] = 0.0;
            for c in (col + 1)..n {
                a[r][c] -= factor * a[col][c];
            }
            rhs[r] -= factor * rhs[col];
        }
    }

    let mut x = vec![0.0_f64; n];
    for i in (0..n).rev() {
        let mut sum = rhs[i];
        for c in (i + 1)..n {
            sum -= a[i][c] * x[c];
        }
        let diag = a[i][i];
        if diag.abs() <= 1e-15 || !sum.is_finite() {
            return None;
        }
        x[i] = sum / diag;
    }
    Some(x)
}
