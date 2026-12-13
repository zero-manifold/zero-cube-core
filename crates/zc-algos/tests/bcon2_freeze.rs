//! `Bcon2` Freeze Mes 2 (`F53–F54`):
//! - `F53`: TNP stress tests with 5+ dependent operations after parent sketch edits.
//! - `F54`: Numerical stability (`zc-sketch` far from origin, `two_sum`, `det` transcendentals, coplanar booleans).

use std::collections::HashSet;

use zc_algos::{
    boolean_brep, extract_closed_profiles, extrude_profile, revolve_profile, BooleanOp,
    ExtrudeParams, RevolveAxis, RevolveParams, Segment2D,
};
use zc_math::{compensated_sum, det, local_dist, Point3, Vec3};
use zc_sketch::{solve_sketch, Constraint2D, Sketch2D, SolveStatus};
use zc_topo::{Brep, Kernel, SolidId};

fn rect_segments(x0: f64, y0: f64, x1: f64, y1: f64) -> Vec<Segment2D> {
    vec![
        Segment2D::new([x0, y0], [x1, y0]),
        Segment2D::new([x1, y0], [x1, y1]),
        Segment2D::new([x1, y1], [x0, y1]),
        Segment2D::new([x0, y1], [x0, y0]),
    ]
}

fn solid_volume_and_faces(brep: &Brep, solid_id: SolidId) -> Result<(f64, usize), String> {
    let solid = brep
        .solids
        .get(solid_id.index() as usize)
        .ok_or("solid out of bounds")?;
    let mut signed_vol_6 = 0.0_f64;
    let mut faces = 0usize;
    for &sh_id in &solid.shells {
        for &fid in &brep.shells[sh_id.index() as usize].faces {
            faces += 1;
            let lp = &brep.loops[brep.faces[fid.index() as usize].outer_loop.index() as usize];
            if lp.vertices.len() < 3 {
                return Err("degenerate face loop".to_string());
            }
            let p0 = brep.vertices[lp.vertices[0].index() as usize].point;
            let v0 = Vec3::new(p0.x, p0.y, p0.z);
            for i in 1..(lp.vertices.len() - 1) {
                let p1 = brep.vertices[lp.vertices[i].index() as usize].point;
                let p2 = brep.vertices[lp.vertices[i + 1].index() as usize].point;
                let v1 = Vec3::new(p1.x, p1.y, p1.z);
                let v2 = Vec3::new(p2.x, p2.y, p2.z);
                signed_vol_6 += v0.dot(v1.cross(v2));
            }
        }
    }
    Ok((signed_vol_6.abs() / 6.0, faces))
}

fn run_five_op_chain(base_w: f64, base_h: f64) -> Result<(f64, usize), String> {
    let kernel = Kernel::default();
    let mut brep = Brep::new();

    // Op 1: Base Extrude from parent sketch [0..base_w] x [0..base_h] x [0..10]
    let p_base = extract_closed_profiles(&rect_segments(0.0, 0.0, base_w, base_h), 1e-6)
        .map_err(|e| format!("{e:?}"))?;
    let mut current = extrude_profile(
        &mut brep,
        &kernel,
        1,
        &p_base[0],
        ExtrudeParams {
            distance: 10.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;

    // Ops 2..=5: 4 sequential dependent boolean additions/cuts
    for step in 0..4_u64 {
        let offset = (step as f64) * 3.0 + 1.0;
        let boss_segs = rect_segments(offset, 1.0, offset + 2.0, 3.0);
        let p_boss = extract_closed_profiles(&boss_segs, 1e-6).map_err(|e| format!("{e:?}"))?;
        let tool = extrude_profile(
            &mut brep,
            &kernel,
            10 + step,
            &p_boss[0],
            ExtrudeParams {
                distance: 14.0,
                symmetric: false,
            },
        )
        .map_err(|e| format!("{e:?}"))?;

        let op = if step % 2 == 0 {
            BooleanOp::Union
        } else {
            BooleanOp::Cut
        };
        let res = boolean_brep(&mut brep, &kernel, 20 + step, current, tool, op)
            .map_err(|e| format!("{e:?}"))?;
        let next_solid = res.solid.ok_or("chain boolean produced empty solid")?;

        let mut tags = HashSet::new();
        let sh = brep.solids[next_solid.index() as usize].shells[0];
        for &fid in &brep.shells[sh.index() as usize].faces {
            let t = brep.faces[fid.index() as usize].tag;
            if !tags.insert(t) {
                return Err(format!("duplicate TopoTag {t} at step {step}"));
            }
        }
        current = next_solid;
    }

    solid_volume_and_faces(&brep, current)
}

#[test]
fn f53_tnp_stress_five_dependent_operations_after_sketch_edit() -> Result<(), String> {
    let (vol_initial, faces_initial) = run_five_op_chain(20.0, 10.0)?;
    let (vol_edited, faces_edited) = run_five_op_chain(25.0, 12.0)?;

    if vol_edited <= vol_initial + 900.0 {
        return Err(format!(
            "expected edited volume ({vol_edited}) to exceed initial ({vol_initial}) by ~1000"
        ));
    }
    if faces_initial < 6 || faces_edited < 6 {
        return Err("invalid face count after 5-op TNP chain".to_string());
    }
    Ok(())
}

#[test]
fn f54_sketch_solver_stability_far_from_origin() -> Result<(), String> {
    let ox = 1_000_000.0_f64;
    let oy = 1_000_000.0_f64;
    let mut sk = Sketch2D::new();
    let p0 = sk
        .add_point(ox + 0.1, oy - 0.1)
        .map_err(|e| format!("{e:?}"))?;
    let p1 = sk
        .add_point(ox + 9.2, oy + 0.8)
        .map_err(|e| format!("{e:?}"))?;
    let p2 = sk
        .add_point(ox + 10.7, oy + 5.4)
        .map_err(|e| format!("{e:?}"))?;
    let p3 = sk
        .add_point(ox - 0.4, oy + 4.9)
        .map_err(|e| format!("{e:?}"))?;

    let l0 = sk.add_line(p0, p1).map_err(|e| format!("{e:?}"))?;
    let l1 = sk.add_line(p1, p2).map_err(|e| format!("{e:?}"))?;
    let l2 = sk.add_line(p2, p3).map_err(|e| format!("{e:?}"))?;
    let l3 = sk.add_line(p3, p0).map_err(|e| format!("{e:?}"))?;

    let _ = sk.add_constraint(Constraint2D::FixedPoint {
        point: p0,
        x: ox,
        y: oy,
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
    let _ = sk.add_constraint(Constraint2D::Distance { p1, p2, value: 5.0 });

    let status = solve_sketch(&mut sk, 100, 1e-8).map_err(|e| format!("{e:?}"))?;
    match status {
        SolveStatus::Solved { max_residual, .. } if max_residual <= 1e-8 => Ok(()),
        other => Err(format!("sketch solver far from origin failed: {other:?}")),
    }
}

#[test]
fn f54_revolve_micro_hole_and_coplanar_boolean_stability() -> Result<(), String> {
    let kernel = Kernel::default();
    let mut brep = Brep::new();
    let far_x = 10_000.0_f64;
    let prof = extract_closed_profiles(
        &rect_segments(far_x + 0.0001, 0.0, far_x + 1.0001, 2.0),
        1e-9,
    )
    .map_err(|e| format!("{e:?}"))?;
    let rev = revolve_profile(
        &mut brep,
        &kernel,
        1,
        &prof[0],
        RevolveAxis::Y,
        RevolveParams {
            angle_radians: std::f64::consts::TAU,
            segments: 16,
        },
    )
    .map_err(|e| format!("{e:?}"))?;
    let (rev_vol, _) = solid_volume_and_faces(&brep, rev)?;
    if rev_vol <= 0.0 {
        return Err("revolve micro hole produced zero volume".to_string());
    }

    let pa = extract_closed_profiles(&rect_segments(0.0, 0.0, 10.0, 10.0), 1e-6)
        .map_err(|e| format!("{e:?}"))?;
    let pb = extract_closed_profiles(&rect_segments(10.0, 0.0, 20.0, 10.0), 1e-6)
        .map_err(|e| format!("{e:?}"))?;
    let sa = extrude_profile(
        &mut brep,
        &kernel,
        2,
        &pa[0],
        ExtrudeParams {
            distance: 10.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;
    let sb = extrude_profile(
        &mut brep,
        &kernel,
        3,
        &pb[0],
        ExtrudeParams {
            distance: 10.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;
    let coplanar = boolean_brep(&mut brep, &kernel, 4, sa, sb, BooleanOp::Union)
        .map_err(|e| format!("{e:?}"))?;
    let c_solid = coplanar.solid.ok_or("coplanar union yielded None")?;
    let (c_vol, _) = solid_volume_and_faces(&brep, c_solid)?;
    if (c_vol - 2000.0).abs() > 1e-6 {
        return Err(format!("coplanar union volume mismatch: {c_vol}"));
    }

    let sum = compensated_sum(&[1e12, 0.125, -1e12]);
    let d = local_dist(
        Point3::new(far_x, 0.0, 0.0),
        Point3::new(far_x, 0.0, 0.0),
        Point3::new(far_x + 0.0001, 0.0, 0.0),
    );
    if (sum - 0.125).abs() > 1e-12 || (d - 0.0001).abs() > 1e-12 || det::cos(0.0) != 1.0 {
        return Err("F54 numeric stability check failed".to_string());
    }
    Ok(())
}
