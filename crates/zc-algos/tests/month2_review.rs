//! Month-2 Review (`F60`): 3 mechanical parts modeled from constrained 2D sketches,
//! extrusions, boolean unions/cuts, and tessellated B-Rep verification.

use zc_algos::{
    boolean_brep, extract_closed_profiles, extrude_profile, BooleanOp, ExtrudeParams, Segment2D,
};
use zc_eval::tessellate_solid;
use zc_math::Vec3;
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

fn solve_constrained_rect(w: f64, h: f64) -> Result<Vec<Segment2D>, String> {
    let mut sk = Sketch2D::new();
    let p0 = sk.add_point(0.2, -0.1).map_err(|e| format!("{e:?}"))?;
    let p1 = sk.add_point(w - 0.5, 0.4).map_err(|e| format!("{e:?}"))?;
    let p2 = sk
        .add_point(w + 0.6, h - 0.3)
        .map_err(|e| format!("{e:?}"))?;
    let p3 = sk.add_point(-0.3, h + 0.2).map_err(|e| format!("{e:?}"))?;

    let l0 = sk.add_line(p0, p1).map_err(|e| format!("{e:?}"))?;
    let l1 = sk.add_line(p1, p2).map_err(|e| format!("{e:?}"))?;
    let l2 = sk.add_line(p2, p3).map_err(|e| format!("{e:?}"))?;
    let l3 = sk.add_line(p3, p0).map_err(|e| format!("{e:?}"))?;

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
        value: w,
    });
    let _ = sk.add_constraint(Constraint2D::Distance { p1, p2, value: h });

    let status = solve_sketch(&mut sk, 100, 1e-8).map_err(|e| format!("{e:?}"))?;
    if !matches!(status, SolveStatus::Solved { max_residual, .. } if max_residual <= 1e-8) {
        return Err(format!("sketch did not converge: {status:?}"));
    }

    let pts: Vec<[f64; 2]> = [p0, p1, p2, p3]
        .iter()
        .map(|&pid| {
            let p = sk.point(pid).map_err(|e| format!("{e:?}"))?;
            let x = sk.params.get(p.x).map_err(|e| format!("{e:?}"))?;
            let y = sk.params.get(p.y).map_err(|e| format!("{e:?}"))?;
            Ok([x, y])
        })
        .collect::<Result<Vec<_>, String>>()?;

    Ok(vec![
        Segment2D::new(pts[0], pts[1]),
        Segment2D::new(pts[1], pts[2]),
        Segment2D::new(pts[2], pts[3]),
        Segment2D::new(pts[3], pts[0]),
    ])
}

fn solid_volume(brep: &Brep, solid_id: SolidId) -> Result<f64, String> {
    let solid = brep
        .solids
        .get(solid_id.index() as usize)
        .ok_or("solid out of bounds")?;
    let mut signed_vol_6 = 0.0_f64;
    for &sh_id in &solid.shells {
        for &fid in &brep.shells[sh_id.index() as usize].faces {
            let lp = &brep.loops[brep.faces[fid.index() as usize].outer_loop.index() as usize];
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
    Ok(signed_vol_6.abs() / 6.0)
}

#[test]
fn f60_part1_l_bracket_with_mounting_cutout() -> Result<(), String> {
    let kernel = Kernel::default();
    let mut brep = Brep::new();

    // Base plate 40x25x8 from constrained sketch
    let base_segs = solve_constrained_rect(40.0, 25.0)?;
    let base_prof = extract_closed_profiles(&base_segs, 1e-6).map_err(|e| format!("{e:?}"))?;
    let base = extrude_profile(
        &mut brep,
        &kernel,
        1,
        &base_prof[0],
        ExtrudeParams {
            distance: 8.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;

    // Vertical flange 8x25x30 at x=[0..8]
    let flange_prof = extract_closed_profiles(&rect_segments(0.0, 0.0, 8.0, 25.0), 1e-6)
        .map_err(|e| format!("{e:?}"))?;
    let flange = extrude_profile(
        &mut brep,
        &kernel,
        2,
        &flange_prof[0],
        ExtrudeParams {
            distance: 30.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;
    let bracket = boolean_brep(&mut brep, &kernel, 3, base, flange, BooleanOp::Union)
        .map_err(|e| format!("{e:?}"))?
        .solid
        .ok_or("bracket union failed")?;

    // Cut mounting slot 10x9 through base at x=[20..30], y=[8..17]
    let slot_prof = extract_closed_profiles(&rect_segments(20.0, 8.0, 30.0, 17.0), 1e-6)
        .map_err(|e| format!("{e:?}"))?;
    let slot = extrude_profile(
        &mut brep,
        &kernel,
        4,
        &slot_prof[0],
        ExtrudeParams {
            distance: 24.0,
            symmetric: true,
        },
    )
    .map_err(|e| format!("{e:?}"))?;
    let final_part = boolean_brep(&mut brep, &kernel, 5, bracket, slot, BooleanOp::Cut)
        .map_err(|e| format!("{e:?}"))?
        .solid
        .ok_or("bracket cut failed")?;

    let vol = solid_volume(&brep, final_part)?;
    // Base(8000) + Flange(6000) - Overlap(1600) - Slot(10*9*8=720) = 11680
    if (vol - 11680.0).abs() > 1e-4 {
        return Err(format!("L-bracket volume mismatch: {vol}"));
    }
    let mesh = tessellate_solid(&brep, final_part).map_err(|e| format!("{e:?}"))?;
    if mesh.indices.is_empty() {
        return Err("empty L-bracket mesh".to_string());
    }
    Ok(())
}

#[test]
fn f60_part2_flanged_housing_with_pocket() -> Result<(), String> {
    let kernel = Kernel::default();
    let mut brep = Brep::new();

    // Outer housing 50x50x20 from constrained sketch
    let outer_segs = solve_constrained_rect(50.0, 50.0)?;
    let outer_prof = extract_closed_profiles(&outer_segs, 1e-6).map_err(|e| format!("{e:?}"))?;
    let body = extrude_profile(
        &mut brep,
        &kernel,
        10,
        &outer_prof[0],
        ExtrudeParams {
            distance: 20.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;

    // Through pocket 30x30 at [10..40]x[10..40]
    let pocket_prof = extract_closed_profiles(&rect_segments(10.0, 10.0, 40.0, 40.0), 1e-6)
        .map_err(|e| format!("{e:?}"))?;
    let pocket = extrude_profile(
        &mut brep,
        &kernel,
        11,
        &pocket_prof[0],
        ExtrudeParams {
            distance: 50.0,
            symmetric: true,
        },
    )
    .map_err(|e| format!("{e:?}"))?;

    let housing = boolean_brep(&mut brep, &kernel, 12, body, pocket, BooleanOp::Cut)
        .map_err(|e| format!("{e:?}"))?
        .solid
        .ok_or("housing cut failed")?;

    let vol = solid_volume(&brep, housing)?;
    // 50*50*20 - 30*30*20 = 50000 - 18000 = 32000
    if (vol - 32000.0).abs() > 1e-4 {
        return Err(format!("housing volume mismatch: {vol}"));
    }
    let mesh = tessellate_solid(&brep, housing).map_err(|e| format!("{e:?}"))?;
    if mesh.positions.is_empty() {
        return Err("empty housing mesh".to_string());
    }
    Ok(())
}

#[test]
fn f60_part3_slotted_mounting_plate() -> Result<(), String> {
    let kernel = Kernel::default();
    let mut brep = Brep::new();

    // Plate 60x30x6 from constrained sketch
    let plate_segs = solve_constrained_rect(60.0, 30.0)?;
    let plate_prof = extract_closed_profiles(&plate_segs, 1e-6).map_err(|e| format!("{e:?}"))?;
    let mut plate = extrude_profile(
        &mut brep,
        &kernel,
        20,
        &plate_prof[0],
        ExtrudeParams {
            distance: 6.0,
            symmetric: false,
        },
    )
    .map_err(|e| format!("{e:?}"))?;

    // Two symmetric mounting slots: [8..18]x[10..20] and [42..52]x[10..20]
    for (idx, x0) in [(21_u64, 8.0_f64), (22_u64, 42.0_f64)] {
        let slot_prof = extract_closed_profiles(&rect_segments(x0, 10.0, x0 + 10.0, 20.0), 1e-6)
            .map_err(|e| format!("{e:?}"))?;
        let slot = extrude_profile(
            &mut brep,
            &kernel,
            idx,
            &slot_prof[0],
            ExtrudeParams {
                distance: 20.0,
                symmetric: true,
            },
        )
        .map_err(|e| format!("{e:?}"))?;
        plate = boolean_brep(&mut brep, &kernel, idx + 10, plate, slot, BooleanOp::Cut)
            .map_err(|e| format!("{e:?}"))?
            .solid
            .ok_or("plate slot cut failed")?;
    }

    let vol = solid_volume(&brep, plate)?;
    // 60*30*6 - 2*(10*10*6) = 10800 - 1200 = 9600
    if (vol - 9600.0).abs() > 1e-4 {
        return Err(format!("slotted plate volume mismatch: {vol}"));
    }
    let mesh = tessellate_solid(&brep, plate).map_err(|e| format!("{e:?}"))?;
    if mesh.indices.is_empty() {
        return Err("empty slotted plate mesh".to_string());
    }
    Ok(())
}
