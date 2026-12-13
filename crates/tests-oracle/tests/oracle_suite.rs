use std::collections::HashSet;

use tests_oracle::{assert_oracle_match, check_brep_integrity, compute_solid_properties};
use zc_algos::{boolean_brep, BooleanOp};
use zc_math::{BBox3, Point3};
use zc_topo::{Brep, Kernel, TopoRole};

fn make_box_at(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    origin: Point3,
    w: f64,
    h: f64,
    d: f64,
) -> Result<zc_topo::SolidId, String> {
    let solid = brep
        .make_box(kernel, feature_id, w, h, d)
        .map_err(|e| format!("{e:?}"))?;
    let s = &brep.solids[solid.index() as usize];
    let cur_min = s.bbox.min;
    let dx = origin.x - cur_min.x;
    let dy = origin.y - cur_min.y;
    let dz = origin.z - cur_min.z;
    let mut visited = HashSet::new();
    for &sh_id in &s.shells {
        for &fid in &brep.shells[sh_id.index() as usize].faces {
            let lp_id = brep.faces[fid.index() as usize].outer_loop;
            for &vid in &brep.loops[lp_id.index() as usize].vertices {
                if visited.insert(vid) {
                    let p = &mut brep.vertices[vid.index() as usize].point;
                    p.x += dx;
                    p.y += dy;
                    p.z += dz;
                }
            }
        }
    }
    Ok(solid)
}

#[test]
fn oracle_box_box_union_cut_intersect() -> Result<(), String> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();

    // A = [0,10]^3 (V=1000, A=600), B = [5,15]^3 (V=1000, A=600)
    // Overlap = [5,10]^3 (V=125, A=150)
    // Union: V = 1875, A = 1050, bbox = [0,15]^3
    // Cut (A \ B): V = 875, A = 600, bbox = [0,10]^3
    // Intersect: V = 125, A = 150, bbox = [5,10]^3
    let sa = make_box_at(
        &mut brep,
        &kernel,
        1,
        Point3::new(0.0, 0.0, 0.0),
        10.0,
        10.0,
        10.0,
    )?;
    let sb = make_box_at(
        &mut brep,
        &kernel,
        2,
        Point3::new(5.0, 5.0, 5.0),
        10.0,
        10.0,
        10.0,
    )?;

    let u = boolean_brep(&mut brep, &kernel, 10, sa, sb, BooleanOp::Union)
        .map_err(|e| format!("{e:?}"))?;
    let u_solid = u.solid.ok_or("union produced empty solid")?;
    let u_props = compute_solid_properties(&brep, u_solid)?;
    assert_oracle_match(
        "box_box_union",
        &u_props,
        1875.0,
        1050.0,
        BBox3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(15.0, 15.0, 15.0)),
    )?;

    let c = boolean_brep(&mut brep, &kernel, 11, sa, sb, BooleanOp::Cut)
        .map_err(|e| format!("{e:?}"))?;
    let c_solid = c.solid.ok_or("cut produced empty solid")?;
    let c_props = compute_solid_properties(&brep, c_solid)?;
    assert_oracle_match(
        "box_box_cut",
        &c_props,
        875.0,
        600.0,
        BBox3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(10.0, 10.0, 10.0)),
    )?;

    let i = boolean_brep(&mut brep, &kernel, 12, sa, sb, BooleanOp::Intersect)
        .map_err(|e| format!("{e:?}"))?;
    let i_solid = i.solid.ok_or("intersect produced empty solid")?;
    let i_props = compute_solid_properties(&brep, i_solid)?;
    assert_oracle_match(
        "box_box_intersect",
        &i_props,
        125.0,
        150.0,
        BBox3::new(Point3::new(5.0, 5.0, 5.0), Point3::new(10.0, 10.0, 10.0)),
    )?;
    Ok(())
}

#[test]
fn oracle_self_cut_is_empty_and_disjoint_union_adds() -> Result<(), String> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();

    let sa = make_box_at(
        &mut brep,
        &kernel,
        1,
        Point3::new(0.0, 0.0, 0.0),
        10.0,
        10.0,
        10.0,
    )?;
    let sb = make_box_at(
        &mut brep,
        &kernel,
        2,
        Point3::new(0.0, 0.0, 0.0),
        10.0,
        10.0,
        10.0,
    )?;
    let self_cut = boolean_brep(&mut brep, &kernel, 20, sa, sb, BooleanOp::Cut)
        .map_err(|e| format!("{e:?}"))?;
    if self_cut.solid.is_some() {
        return Err("self-cut A \\ A should yield None".to_string());
    }

    let sc = make_box_at(
        &mut brep,
        &kernel,
        3,
        Point3::new(20.0, 0.0, 0.0),
        10.0,
        10.0,
        10.0,
    )?;
    let disj = boolean_brep(&mut brep, &kernel, 21, sa, sc, BooleanOp::Union)
        .map_err(|e| format!("{e:?}"))?;
    let d_solid = disj.solid.ok_or("disjoint union produced empty solid")?;
    let d_props = compute_solid_properties(&brep, d_solid)?;
    assert_oracle_match(
        "disjoint_union",
        &d_props,
        2000.0,
        1200.0,
        BBox3::new(Point3::new(0.0, 0.0, 0.0), Point3::new(30.0, 10.0, 10.0)),
    )?;
    Ok(())
}

#[test]
fn oracle_tnp_propagation_preserves_survivors_and_tags_splits() -> Result<(), String> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();

    let sa = make_box_at(
        &mut brep,
        &kernel,
        1,
        Point3::new(0.0, 0.0, 0.0),
        10.0,
        10.0,
        10.0,
    )?;
    let sb = make_box_at(
        &mut brep,
        &kernel,
        2,
        Point3::new(5.0, 5.0, 5.0),
        10.0,
        10.0,
        10.0,
    )?;

    let res = boolean_brep(&mut brep, &kernel, 30, sa, sb, BooleanOp::Union)
        .map_err(|e| format!("{e:?}"))?;
    let solid = res.solid.ok_or("union solid missing")?;
    check_brep_integrity(&brep, solid)?;

    if res.tnp_map.survivors.is_empty() {
        return Err("expected unsplit surviving faces in tnp_map".to_string());
    }
    if res.tnp_map.split_children.is_empty() {
        return Err("expected split faces in tnp_map".to_string());
    }

    // Verify every face in the resulting solid has a unique TopoTag
    let mut seen_tags = HashSet::new();
    let shell_id = brep.solids[solid.index() as usize].shells[0];
    for &fid in &brep.shells[shell_id.index() as usize].faces {
        let tag = brep.faces[fid.index() as usize].tag;
        if !seen_tags.insert(tag) {
            return Err(format!("duplicate TopoTag {tag} in boolean output solid"));
        }
    }

    // Verify split children carry TopoRole::Split(_) under feature 30
    for &(src_face, _, ref children) in &res.tnp_map.split_children {
        let resolved = res.tnp_map.resolve_face(src_face);
        if resolved.len() != children.len() {
            return Err("resolve_face count mismatch for split parent".to_string());
        }
        for &(_, child_tag) in children {
            if child_tag.feature.0 != 30 || !matches!(child_tag.role, TopoRole::Split(_)) {
                return Err(format!("unexpected split child tag: {child_tag}"));
            }
        }
    }
    Ok(())
}
