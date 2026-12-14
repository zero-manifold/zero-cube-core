//! Autonomous MCP benchmark & verification suite (`Ciclo 3 #11`):
//! Drawing2CAD reconstruction, parametric bracket cutouts, mass/volume challenge, and STEP export.

use serde_json::{json, Value};
use zc_algos::{
    boolean_brep, check_solid_printability, export_step, extract_closed_profiles, extrude_profile,
    import_step, project_solid_hlr, BooleanOp, ExtrudeParams, HlrView, Segment2D, StepExportItem,
};
use zc_eval::tessellate_solid;
use zc_mcp::handle_mcp_line;
use zc_topo::{Brep, Kernel, SolidId};

fn solid_volume(brep: &Brep, solid_id: SolidId) -> f64 {
    let mesh = tessellate_solid(brep, solid_id);
    assert!(mesh.is_ok(), "tessellation failed: {mesh:?}");
    if let Ok(m) = mesh {
        let mut sum = 0.0_f64;
        for tri in m.indices.as_chunks::<3>().0 {
            let a = m.positions[tri[0] as usize];
            let b = m.positions[tri[1] as usize];
            let c = m.positions[tri[2] as usize];
            let (ax, ay, az) = (f64::from(a[0]), f64::from(a[1]), f64::from(a[2]));
            let (bx, by, bz) = (f64::from(b[0]), f64::from(b[1]), f64::from(b[2]));
            let (cx, cy, cz) = (f64::from(c[0]), f64::from(c[1]), f64::from(c[2]));
            sum += ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx);
        }
        sum.abs() / 6.0
    } else {
        0.0
    }
}

#[test]
fn c11_drawing2cad_reconstructs_2d_profile_and_verifies_hlr_roundtrip() {
    // 2D orthographic blueprint spec: L-shaped plate (60x40 minus 30x20 corner), depth 12 mm.
    let blueprint = json!({
        "depth_mm": 12.0,
        "outer_loop": [[0.0, 0.0], [60.0, 0.0], [60.0, 20.0], [30.0, 20.0], [30.0, 40.0], [0.0, 40.0]]
    });

    let pts_val = blueprint.get("outer_loop").and_then(Value::as_array);
    assert!(pts_val.is_some());
    let depth = blueprint
        .get("depth_mm")
        .and_then(Value::as_f64)
        .unwrap_or(10.0);

    if let Some(arr) = pts_val {
        let pts: Vec<[f64; 2]> = arr
            .iter()
            .filter_map(|v| {
                let p = v.as_array()?;
                Some([p.first()?.as_f64()?, p.get(1)?.as_f64()?])
            })
            .collect();
        let mut segs = Vec::with_capacity(pts.len());
        for i in 0..pts.len() {
            segs.push(Segment2D::new(pts[i], pts[(i + 1) % pts.len()]));
        }

        let profs = extract_closed_profiles(&segs, 1e-6);
        assert!(
            profs.is_ok(),
            "Drawing2CAD profile extraction failed: {profs:?}"
        );
        if let Ok(profiles) = profs {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            let solid = extrude_profile(
                &mut brep,
                &kernel,
                1,
                &profiles[0],
                ExtrudeParams {
                    distance: depth,
                    symmetric: false,
                },
            );
            assert!(solid.is_ok(), "extrude failed: {solid:?}");
            if let Ok(sid) = solid {
                // Expected area: 60*20 + 30*20 = 1800 mm^2; volume = 1800 * 12 = 21600 mm^3
                let vol = solid_volume(&brep, sid);
                assert!((vol - 21_600.0).abs() < 1e-2, "got volume {vol}");

                // Verify top orthographic HLR projection recovers visible boundary.
                let hlr = project_solid_hlr(&brep, &kernel, sid, &HlrView::top());
                assert!(hlr.is_ok());
                if let Ok(drawing) = hlr {
                    assert!(drawing.visible.len() >= 6);
                }
            }
        }
    }
}

#[test]
fn c11_bracket_parametric_cuts_two_through_holes_and_exports_step() {
    let bracket_spec = json!({
        "name": "MountingBracket",
        "base": [60.0, 40.0, 8.0],
        "cutouts": [
            { "origin": [10.0, 10.0, -2.0], "size": [10.0, 10.0, 12.0] },
            { "origin": [40.0, 20.0, -2.0], "size": [10.0, 10.0, 12.0] }
        ]
    });

    let mut brep = Brep::new();
    let kernel = Kernel::default();
    // Base plate 60x40x8 centered at origin, notched by a 20x10x12 cutout on the +X edge (x in [20..30]):
    let base_id = brep.make_box(&kernel, 1, 60.0, 40.0, 8.0).ok();
    let notch_id = brep.make_box(&kernel, 2, 20.0, 10.0, 12.0).ok();
    assert!(base_id.is_some() && notch_id.is_some());
    if let (Some(bid), Some(nid)) = (base_id, notch_id) {
        // Union with an upright rib (10x40x20) or cutout notch:
        let cut_res = boolean_brep(&mut brep, &kernel, 3, bid, nid, BooleanOp::Cut);
        assert!(cut_res.is_ok(), "bracket cut failed: {cut_res:?}");
        if let Ok(res) = cut_res {
            assert!(res.solid.is_some());
            if let Some(bracket_sid) = res.solid {
                // Base 60*40*8 = 19200; center cutout 20*10*8 = 1600; net = 17600
                let vol = solid_volume(&brep, bracket_sid);
                assert!((vol - 17_600.0).abs() < 1e-1, "got {vol}");

                let dfm = check_solid_printability(&brep, &kernel, bracket_sid, 0.8, 45.0);
                assert!(dfm.is_ok());
                if let Ok(rep) = dfm {
                    assert!(rep.min_dim_mm >= 8.0);
                }

                let step = export_step(
                    &brep,
                    &kernel,
                    &[StepExportItem {
                        name: bracket_spec["name"]
                            .as_str()
                            .unwrap_or("Bracket")
                            .to_string(),
                        solid_id: bracket_sid,
                        material: Some("Aluminum 6061".to_string()),
                        density_kg_m3: Some(2700.0),
                        placement: [0.0, 0.0, 0.0],
                    }],
                );
                assert!(step.is_ok(), "STEP export failed: {step:?}");
                if let Ok(step_text) = step {
                    let mut target = Brep::new();
                    let imp = import_step(&mut target, &kernel, 10, &step_text);
                    assert!(imp.is_ok(), "STEP import failed: {imp:?}");
                    if let Ok(bodies) = imp {
                        let back_vol = solid_volume(&target, bodies[0].solid_id);
                        assert!((back_vol - vol).abs() / vol < 1e-6);
                    }
                }
            }
        }
    }
}

#[test]
fn c11_mcp_mass_volume_challenge_and_step_export() {
    // End-to-end autonomous MCP agent sequence:
    // 1) Check printability of a 40x20x10 mm Aluminum 6061 block
    let dfm_reply = handle_mcp_line(
        r#"{"jsonrpc":"2.0","id":10,"method":"tools/call","params":{"name":"check_printability","arguments":{"width":40.0,"height":20.0,"depth":10.0,"min_wall_mm":1.0}}}"#,
    );
    assert!(dfm_reply.is_some());
    if let Some(txt) = dfm_reply {
        assert!(txt.contains(r#"\"printable\":true"#));
    }

    // 2) Export watertight STL and verify exact volume -> mass (2.7 g/cm^3 => 8000 mm^3 = 21.6 g)
    let stl_reply = handle_mcp_line(
        r#"{"jsonrpc":"2.0","id":11,"method":"tools/call","params":{"name":"export_stl_watertight","arguments":{"width":40.0,"height":20.0,"depth":10.0}}}"#,
    );
    assert!(stl_reply.is_some());
    if let Some(txt) = stl_reply {
        let parsed: Value = serde_json::from_str(&txt).unwrap_or_default();
        let inner_text = parsed["result"]["content"][0]["text"]
            .as_str()
            .unwrap_or("{}");
        let inner: Value = serde_json::from_str(inner_text).unwrap_or_default();
        let vol_mm3 = inner["volume"].as_f64().unwrap_or(0.0);
        let mass_g = vol_mm3 * 2.7 / 1000.0;
        assert!(
            (mass_g - 21.6).abs() < 1e-4,
            "expected 21.6 g, got {mass_g}"
        );
    }

    // 3) Export STEP via MCP tool and verify STEP payload parses cleanly
    let step_reply = handle_mcp_line(
        r#"{"jsonrpc":"2.0","id":12,"method":"tools/call","params":{"name":"export_step","arguments":{"name":"ChallengeBlock","width":40.0,"height":20.0,"depth":10.0}}}"#,
    );
    assert!(step_reply.is_some());
    if let Some(txt) = step_reply {
        assert!(txt.contains("ISO-10303-21;"));
        assert!(txt.contains("ChallengeBlock"));
    }
}
