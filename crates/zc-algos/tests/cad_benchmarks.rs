//! Headless CAD benchmark suite (`$forge`): step-by-step parametric exercises.

use std::f64::consts::PI;
use zc_algos::{CadSession, CadStep};

#[test]
fn forge_exercise_01_flange_plate_countersunk_matches_analytical_volume_and_mass() {
    let step_path = std::env::temp_dir().join("cad_bench_ex01.step");
    let stl_path = std::env::temp_dir().join("cad_bench_ex01.stl");
    let step_str = step_path.to_string_lossy().to_string();
    let stl_str = stl_path.to_string_lossy().to_string();

    let steps = vec![
        CadStep::NewSketch {
            plane: "xy".to_string(),
        },
        CadStep::SketchRect {
            cx: 0.0,
            cy: 0.0,
            width: 100.0,
            height: 100.0,
            construction: false,
        },
        CadStep::CloseSketch,
        CadStep::Extrude {
            distance: 5.0,
            symmetric: false,
        },
        CadStep::ChamferCorners { distance: 10.0 },
        CadStep::CutPocket {
            cx: 0.0,
            cy: 0.0,
            diameter: 59.0,
            depth: 4.0,
        },
        CadStep::NewSketch {
            plane: "top_face".to_string(),
        },
        CadStep::SketchRect {
            cx: 0.0,
            cy: 0.0,
            width: 80.0,
            height: 80.0,
            construction: true,
        },
        CadStep::CloseSketch,
        CadStep::DrillCountersink {
            use_construction_points: true,
            centers: Vec::new(),
            through_diameter: 5.0,
            countersink_diameter: 8.0,
            countersink_angle_deg: 90.0,
        },
        CadStep::ComputeMass {
            density_g_cm3: 2.70,
        },
        CadStep::ExportStep {
            path: step_str.clone(),
        },
        CadStep::ExportStl {
            path: stl_str.clone(),
        },
    ];

    let mut session = CadSession::new();
    let res = session.execute_steps(&steps);
    assert!(res.is_ok(), "exercise 01 failed: {res:?}");
    let Ok(report) = res else { return };

    assert_eq!(report.steps_executed, 13);
    assert_eq!(report.exported_files.len(), 2);
    assert!(step_path.exists());
    assert!(stl_path.exists());
    let _ = std::fs::remove_file(&step_path);
    let _ = std::fs::remove_file(&stl_path);
    assert_eq!(report.construction_points, 4);
    assert!(report.step_bytes > 100);

    // Exact analytical volume:
    // Base plate (100x100 - 4 * 0.5*10*10) * 5 = 49,000 mm^3
    // Central pocket: pi * 29.5^2 * 4 = 10,935.8840... mm^3
    // 4x CSK holes (O5 through, O8 90 deg): 4 * (50.65818 + 68.72234) = 477.52208 mm^3
    let exact_base = 49_000.0;
    let exact_pocket = PI * 29.5 * 29.5 * 4.0;
    let exact_holes = 4.0 * (16.125 + 21.875) * PI;
    let exact_vol = exact_base - exact_pocket - exact_holes;
    let exact_mass = exact_vol * 2.70e-3;

    assert!((report.volume_mm3 - exact_vol).abs() < 1e-3);
    assert!((report.mass_g - exact_mass).abs() < 1e-3);
}

#[test]
fn forge_exercise_02_mounting_plate_with_through_holes() {
    let steps = vec![
        CadStep::NewSketch {
            plane: "xy".to_string(),
        },
        CadStep::SketchRect {
            cx: 0.0,
            cy: 0.0,
            width: 80.0,
            height: 50.0,
            construction: false,
        },
        CadStep::CloseSketch,
        CadStep::Extrude {
            distance: 10.0,
            symmetric: false,
        },
        CadStep::ChamferCorners { distance: 5.0 },
        CadStep::DrillCountersink {
            use_construction_points: false,
            centers: vec![[-25.0, 0.0], [25.0, 0.0]],
            through_diameter: 8.0,
            countersink_diameter: 8.0,
            countersink_angle_deg: 90.0,
        },
        CadStep::ComputeMass {
            density_g_cm3: 7.85,
        },
    ];

    let mut session = CadSession::new();
    let res = session.execute_steps(&steps);
    assert!(res.is_ok());
    let Ok(report) = res else { return };

    let exact_vol = (80.0 * 50.0 - 2.0 * 5.0 * 5.0) * 10.0 - 2.0 * PI * 16.0 * 10.0;
    assert!((report.volume_mm3 - exact_vol).abs() < 1e-3);
    assert!((report.mass_g - exact_vol * 7.85e-3).abs() < 1e-3);
}

#[test]
fn forge_exercise_03_circular_hub_with_central_bore() {
    let steps = vec![
        CadStep::NewSketch {
            plane: "xy".to_string(),
        },
        CadStep::SketchCircle {
            cx: 0.0,
            cy: 0.0,
            diameter: 60.0,
            construction: false,
        },
        CadStep::CloseSketch,
        CadStep::Extrude {
            distance: 12.0,
            symmetric: false,
        },
        CadStep::CutPocket {
            cx: 0.0,
            cy: 0.0,
            diameter: 16.0,
            depth: 12.0,
        },
        CadStep::ComputeMass {
            density_g_cm3: 2.70,
        },
    ];

    let mut session = CadSession::new();
    let res = session.execute_steps(&steps);
    assert!(res.is_ok());
    let Ok(report) = res else { return };

    // 64-gon circle approximation is within 0.2% of exact cylinder volume.
    let exact_vol = PI * (30.0 * 30.0 - 8.0 * 8.0) * 12.0;
    let rel_err = ((report.volume_mm3 - exact_vol) / exact_vol).abs();
    assert!(rel_err < 0.003, "rel_err={rel_err}");
}
