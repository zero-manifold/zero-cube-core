//! Mold draft-angle and 3D-printing overhang face analysis (`Inspection`).

use serde::{Deserialize, Serialize};
use zc_math::Vec3;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct DraftAnalysisReport {
    pub positive_draft_tris: usize,
    pub vertical_or_marginal_tris: usize,
    pub undercut_or_overhang_tris: usize,
}

/// Classifies mesh triangles against `pull_dir` (e.g. `+Z`) with `min_draft_deg`.
pub fn analyze_draft_and_overhang(
    normals: &[[f32; 3]],
    pull_dir: [f64; 3],
    min_draft_deg: f64,
) -> DraftAnalysisReport {
    let dir = Vec3::new(pull_dir[0], pull_dir[1], pull_dir[2])
        .normalized()
        .unwrap_or(Vec3::new(0.0, 0.0, 1.0));
    let sin_min = min_draft_deg.abs().to_radians().sin();
    let mut rep = DraftAnalysisReport {
        positive_draft_tris: 0,
        vertical_or_marginal_tris: 0,
        undercut_or_overhang_tris: 0,
    };
    for n in normals.as_chunks::<3>().0 {
        let avg = Vec3::new(
            (n[0][0] + n[1][0] + n[2][0]) as f64 / 3.0,
            (n[0][1] + n[1][1] + n[2][1]) as f64 / 3.0,
            (n[0][2] + n[1][2] + n[2][2]) as f64 / 3.0,
        );
        let dot = avg.dot(dir);
        if dot < -sin_min {
            rep.undercut_or_overhang_tris += 1;
        } else if dot >= sin_min {
            rep.positive_draft_tris += 1;
        } else {
            rep.vertical_or_marginal_tris += 1;
        }
    }
    rep
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::evaluate_box;

    #[test]
    fn classifies_box_top_bottom_and_vertical_walls() {
        let m = evaluate_box(10.0, 10.0, 10.0);
        assert!(m.is_ok());
        if let Ok(mesh) = m {
            let r = analyze_draft_and_overhang(&mesh.normals, [0.0, 0.0, 1.0], 2.0);
            assert!(r.positive_draft_tris > 0);
            assert!(r.undercut_or_overhang_tris > 0);
        }
    }
}
