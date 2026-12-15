use super::*;

#[test]
fn tessellated_box_counts_match() {
    let res = evaluate_box(10.0, 10.0, 10.0);
    assert!(res.is_ok(), "unexpected error: {res:?}");
    if let Ok(mesh) = res {
        assert_eq!(mesh.positions.len(), 24);
        assert_eq!(mesh.normals.len(), 24);
        assert_eq!(mesh.indices.len(), 36);
        assert_eq!(mesh.edge_lines.len(), 24);
    }
}

#[test]
fn tessellated_primitives_are_valid_and_finite() {
    for res in [
        evaluate_cylinder(5.0, 12.0, 24),
        evaluate_cone(6.0, 0.0, 10.0, 24),
        evaluate_cone(6.0, 3.0, 10.0, 24),
        evaluate_sphere(8.0, 12, 24),
    ] {
        assert!(res.is_ok(), "primitive tessellation failed: {res:?}");
        if let Ok(mesh) = res {
            assert!(!mesh.positions.is_empty());
            assert_eq!(mesh.positions.len(), mesh.normals.len());
            assert_eq!(mesh.indices.len() % 3, 0);
            assert!(mesh.positions.iter().flatten().all(|v| v.is_finite()));
            assert!(mesh.normals.iter().flatten().all(|v| v.is_finite()));
            let max_idx = mesh.positions.len() as u32;
            assert!(mesh.indices.iter().all(|&i| i < max_idx));
        }
    }
}

#[test]
fn tessellation_is_deterministic_and_normals_are_unit() {
    let a = evaluate_cylinder(7.5, 14.0, 32);
    let b = evaluate_cylinder(7.5, 14.0, 32);
    assert_eq!(a, b);

    let sphere = evaluate_sphere(10.0, 16, 32);
    assert!(sphere.is_ok());
    if let Ok(mesh) = sphere {
        for (p, n) in mesh.positions.iter().zip(mesh.normals.iter()) {
            let p_len = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
            let n_len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
            assert!((p_len - 10.0).abs() < 1e-4);
            assert!((n_len - 1.0).abs() < 1e-5);
        }
    }
}
