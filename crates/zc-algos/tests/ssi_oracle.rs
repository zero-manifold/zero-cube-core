//! Analytical oracle tests for `K02` plane-curve and surface-surface intersection.

use zc_algos::{
    intersect_plane_circle, intersect_plane_surface, intersect_surfaces_marching, BoundedSurface,
    Plane,
};
use zc_math::{Point3, Vec3};
use zc_topo::{Brep, FaceSurface};

#[test]
fn k02_plane_circle_intersection_finds_exact_points() {
    let plane = Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 1.0, 0.0),
    };
    let hits = intersect_plane_circle(
        &plane,
        Point3::new(0.0, 0.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
        5.0,
    );
    assert_eq!(hits.len(), 2);
    for pt in hits {
        assert!(pt.y.abs() < 1e-8);
        assert!((pt.x.abs() - 5.0).abs() < 1e-8);
    }
}

#[test]
fn k02_plane_cylinder_and_sphere_marching_match_exact_radii() {
    let brep = Brep::new();
    let plane = Plane {
        origin: Point3::new(0.0, 0.0, 3.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };

    let cyl = BoundedSurface::from_face_surface(
        &brep,
        FaceSurface::Cylindrical {
            z_min: -5.0,
            z_max: 5.0,
            radius: 7.0,
            segments: 32,
        },
    );
    assert!(cyl.is_some());
    if let Some(cyl) = cyl {
        let res = intersect_plane_surface(&brep, &plane, &cyl, 0.5);
        assert!(!res.curves.is_empty());
        assert!(res.max_residual < 1e-6);
        for pt in &res.curves[0].points {
            let r = (pt.x * pt.x + pt.y * pt.y).sqrt();
            assert!((r - 7.0).abs() < 1e-6);
            assert!((pt.z - 3.0).abs() < 1e-6);
        }
    }

    let sph = BoundedSurface::from_face_surface(
        &brep,
        FaceSurface::Spherical {
            radius: 5.0,
            rings: 24,
            sectors: 32,
        },
    );
    assert!(sph.is_some());
    if let Some(sph) = sph {
        let res = intersect_plane_surface(&brep, &plane, &sph, 0.5);
        assert!(!res.curves.is_empty());
        assert!(res.max_residual < 1e-6);
        // At z = 3 on sphere R = 5 -> circle of radius 4.0
        for pt in &res.curves[0].points {
            let r = (pt.x * pt.x + pt.y * pt.y).sqrt();
            assert!((r - 4.0).abs() < 1e-6);
            assert!((pt.z - 3.0).abs() < 1e-6);
        }
    }
}

#[test]
fn k02_plane_torus_and_cylinder_sphere_marching_converge() {
    let brep = Brep::new();
    let plane = Plane {
        origin: Point3::new(0.0, 0.0, 0.0),
        normal: Vec3::new(0.0, 0.0, 1.0),
    };
    let torus = BoundedSurface::from_face_surface(
        &brep,
        FaceSurface::Toroidal {
            major_radius: 10.0,
            minor_radius: 3.0,
            rings: 24,
            sectors: 32,
        },
    );
    assert!(torus.is_some());
    if let Some(torus) = torus {
        let res = intersect_plane_surface(&brep, &plane, &torus, 0.6);
        // Equatorial plane z = 0 cuts torus in two circles: r = 13 and r = 7.
        assert!(res.curves.len() >= 2);
        assert!(res.max_residual < 1e-6);
    }

    let cyl = BoundedSurface::from_face_surface(
        &brep,
        FaceSurface::Cylindrical {
            z_min: -8.0,
            z_max: 8.0,
            radius: 3.0,
            segments: 32,
        },
    );
    let sph = BoundedSurface::from_face_surface(
        &brep,
        FaceSurface::Spherical {
            radius: 5.0,
            rings: 24,
            sectors: 32,
        },
    );
    if let (Some(c), Some(s)) = (cyl, sph) {
        let res = intersect_surfaces_marching(&brep, &c, &s, 0.5);
        assert!(!res.curves.is_empty());
        assert!(res.max_residual < 1e-5);
        for curve in &res.curves {
            for pt in &curve.points {
                let r_cyl = (pt.x * pt.x + pt.y * pt.y).sqrt();
                let z_abs = pt.z.abs();
                assert!((r_cyl - 3.0).abs() < 1e-4);
                assert!((z_abs - 4.0).abs() < 1e-4);
            }
        }
    }
}
