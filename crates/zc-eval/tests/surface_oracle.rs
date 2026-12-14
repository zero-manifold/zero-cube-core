//! Analytical and differential oracle tests for K01 surfaces.

use std::f64::consts::{FRAC_PI_4, PI, TAU};
use zc_eval::{evaluate_surface_uv, tessellate_solid};
use zc_math::{BSplineSurface, Point3, Vec3};
use zc_topo::{Brep, FaceSurface, Kernel};

fn mesh_area_and_volume(positions: &[[f32; 3]], indices: &[u32]) -> (f64, f64) {
    let mut area = 0.0_f64;
    let mut volume6 = 0.0_f64;
    for tri in indices.as_chunks::<3>().0 {
        let p0 = positions[tri[0] as usize];
        let p1 = positions[tri[1] as usize];
        let p2 = positions[tri[2] as usize];
        let a = Vec3::new(p0[0] as f64, p0[1] as f64, p0[2] as f64);
        let b = Vec3::new(p1[0] as f64, p1[1] as f64, p1[2] as f64);
        let c = Vec3::new(p2[0] as f64, p2[1] as f64, p2[2] as f64);
        let ab = Vec3::new(b.x - a.x, b.y - a.y, b.z - a.z);
        let ac = Vec3::new(c.x - a.x, c.y - a.y, c.z - a.z);
        let cross = ab.cross(ac);
        area += 0.5 * cross.len();
        volume6 += a.dot(b.cross(c));
    }
    (area, volume6 / 6.0)
}

#[test]
fn torus_tessellation_matches_analytical_area_and_volume() {
    let kernel = Kernel::default();
    let mut brep = Brep::new();
    let major_r = 12.0;
    let minor_r = 3.5;
    let solid_res = brep.make_torus(&kernel, 1, major_r, minor_r, 96, 128);
    assert!(solid_res.is_ok());
    let Ok(solid) = solid_res else {
        return;
    };
    let mesh_res = tessellate_solid(&brep, solid);
    assert!(mesh_res.is_ok());
    let Ok(mesh) = mesh_res else {
        return;
    };

    let (area, volume) = mesh_area_and_volume(&mesh.positions, &mesh.indices);
    let exact_area = 4.0 * PI * PI * major_r * minor_r;
    let exact_volume = 2.0 * PI * PI * major_r * minor_r * minor_r;

    let area_rel_err = ((area - exact_area) / exact_area).abs();
    let vol_rel_err = ((volume - exact_volume) / exact_volume).abs();
    assert!(area_rel_err < 0.005, "area rel err {area_rel_err} too high");
    assert!(vol_rel_err < 0.01, "volume rel err {vol_rel_err} too high");
}

#[test]
fn analytical_surfaces_uv_derivatives_and_normals_match_oracle() {
    let brep = Brep::new();
    let eps = 1e-7;

    let surfaces = [
        (
            FaceSurface::Cylindrical {
                z_min: -5.0,
                z_max: 5.0,
                radius: 4.0,
                segments: 32,
            },
            1.1,
            0.4,
        ),
        (
            FaceSurface::Conical {
                z_min: 0.0,
                z_max: 8.0,
                bottom_radius: 5.0,
                top_radius: 2.0,
                segments: 32,
            },
            2.2,
            0.35,
        ),
        (
            FaceSurface::Spherical {
                radius: 6.0,
                rings: 24,
                sectors: 32,
            },
            0.9,
            FRAC_PI_4,
        ),
        (
            FaceSurface::Toroidal {
                major_radius: 10.0,
                minor_radius: 2.5,
                rings: 24,
                sectors: 32,
            },
            TAU * 0.3,
            TAU * 0.2,
        ),
    ];

    for (surface, u, v) in surfaces {
        let eval_opt = evaluate_surface_uv(&brep, surface, u, v);
        let up_opt = evaluate_surface_uv(&brep, surface, u + eps, v);
        let um_opt = evaluate_surface_uv(&brep, surface, u - eps, v);
        let vp_opt = evaluate_surface_uv(&brep, surface, u, v + eps);
        let vm_opt = evaluate_surface_uv(&brep, surface, u, v - eps);
        assert!(matches!(
            (eval_opt, up_opt, um_opt, vp_opt, vm_opt),
            (Some(_), Some(_), Some(_), Some(_), Some(_))
        ));
        let (Some(eval), Some(up), Some(um), Some(vp), Some(vm)) =
            (eval_opt, up_opt, um_opt, vp_opt, vm_opt)
        else {
            return;
        };

        let fd_du = Vec3::new(
            (up.point.x - um.point.x) / (2.0 * eps),
            (up.point.y - um.point.y) / (2.0 * eps),
            (up.point.z - um.point.z) / (2.0 * eps),
        );
        let fd_dv = Vec3::new(
            (vp.point.x - vm.point.x) / (2.0 * eps),
            (vp.point.y - vm.point.y) / (2.0 * eps),
            (vp.point.z - vm.point.z) / (2.0 * eps),
        );

        assert!((eval.du.x - fd_du.x).abs() < 1e-6);
        assert!((eval.du.y - fd_du.y).abs() < 1e-6);
        assert!((eval.du.z - fd_du.z).abs() < 1e-6);
        assert!((eval.dv.x - fd_dv.x).abs() < 1e-6);
        assert!((eval.dv.y - fd_dv.y).abs() < 1e-6);
        assert!((eval.dv.z - fd_dv.z).abs() < 1e-6);
        assert!((eval.normal.len() - 1.0).abs() < 1e-6);
        assert!(eval.normal.dot(eval.du).abs() < 1e-6);
        assert!(eval.normal.dot(eval.dv).abs() < 1e-6);
    }
}

#[test]
fn bspline_patch_tessellation_and_uv_oracle() {
    let kernel = Kernel::default();
    let mut brep = Brep::new();
    let mut cps = Vec::new();
    for i in 0..4 {
        let mut row = Vec::new();
        for j in 0..4 {
            let x = (i as f64) * 5.0 - 7.5;
            let y = (j as f64) * 5.0 - 7.5;
            let z = 1.5 * ((i as f64 - 1.5).powi(2) + (j as f64 - 1.5).powi(2)) * 0.25;
            row.push(Point3::new(x, y, z));
        }
        cps.push(row);
    }
    let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
    let surf_res = BSplineSurface::new(3, 3, knots.clone(), knots, cps);
    assert!(surf_res.is_ok());
    let Ok(surf) = surf_res else {
        return;
    };
    let solid_res = brep.make_bspline_patch(&kernel, 2, surf, 16, 16);
    assert!(solid_res.is_ok());
    let Ok(solid) = solid_res else {
        return;
    };
    let mesh_res = tessellate_solid(&brep, solid);
    assert!(mesh_res.is_ok());
    let Ok(mesh) = mesh_res else {
        return;
    };

    assert_eq!(mesh.positions.len(), 17 * 17);
    assert_eq!(mesh.indices.len(), 16 * 16 * 6);
    for n in &mesh.normals {
        let len = (n[0] * n[0] + n[1] * n[1] + n[2] * n[2]).sqrt();
        assert!((len - 1.0).abs() < 1e-5);
    }
}
