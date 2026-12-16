use zc_am::{slice_brep_z, PrintProfile};
use zc_topo::{Brep, Kernel};

#[test]
fn slice_box_produces_expected_layers_and_perimeters() -> Result<(), Box<dyn std::error::Error>> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid = brep.make_box(&kernel, 1, 20.0, 20.0, 10.0)?;
    let profile = PrintProfile {
        layer_height_mm: 2.0,
        nozzle_dia_mm: 0.4,
        wall_count: 2,
        first_layer_mm: 2.0,
    };
    let res = slice_brep_z(&brep, solid, profile)?;
    assert_eq!(res.total_layers, 5);
    for layer in &res.layers {
        assert_eq!(layer.contours.len(), 1);
        assert_eq!(layer.perimeters.len(), 2);
    }
    Ok(())
}

#[test]
fn slice_cylinder_detects_circular_arcs() -> Result<(), Box<dyn std::error::Error>> {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let solid = brep.make_cylinder(&kernel, 1, 10.0, 10.0, 32)?;
    let profile = PrintProfile {
        layer_height_mm: 2.5,
        nozzle_dia_mm: 0.4,
        wall_count: 2,
        first_layer_mm: 2.5,
    };
    let res = slice_brep_z(&brep, solid, profile)?;
    assert_eq!(res.total_layers, 4);
    assert!(res.total_arcs > 0, "expected G2/G3 arcs on cylinder");
    Ok(())
}
