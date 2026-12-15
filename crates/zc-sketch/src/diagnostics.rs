//! Sketch DOF and constraint status diagnostics (`Sketcher` solver parity).

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum SketchConstraintStatus {
    UnderConstrained,
    FullyConstrained,
    OverConstrained,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct SketchDiagnostics {
    pub total_vars: usize,
    pub total_equations: usize,
    pub dof: isize,
    pub status: SketchConstraintStatus,
}

/// Computes structural degrees of freedom (`total_vars - total_equations`) and status.
pub fn compute_sketch_diagnostics(total_vars: usize, total_equations: usize) -> SketchDiagnostics {
    let dof = total_vars as isize - total_equations as isize;
    let status = if dof > 0 {
        SketchConstraintStatus::UnderConstrained
    } else if dof == 0 {
        SketchConstraintStatus::FullyConstrained
    } else {
        SketchConstraintStatus::OverConstrained
    };
    SketchDiagnostics {
        total_vars,
        total_equations,
        dof,
        status,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn classifies_under_fully_and_over_constrained() {
        assert_eq!(
            compute_sketch_diagnostics(8, 6).status,
            SketchConstraintStatus::UnderConstrained
        );
        assert_eq!(
            compute_sketch_diagnostics(8, 8).status,
            SketchConstraintStatus::FullyConstrained
        );
        assert_eq!(
            compute_sketch_diagnostics(8, 10).status,
            SketchConstraintStatus::OverConstrained
        );
    }
}
