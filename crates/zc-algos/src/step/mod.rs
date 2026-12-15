//! ISO 10303-21 (STEP AP242) B-Rep import and export (Ciclo 3 #4).

mod export;
mod import;

pub use export::{export_step, StepExportItem};
pub use import::import_step;

use zc_topo::SolidId;

/// Imported B-Rep solid and metadata returned by [import_step].
#[derive(Debug, Clone, PartialEq)]
pub struct StepImportedBody {
    /// Product / body name recovered from the STEP file.
    pub name: String,
    /// Newly created B-Rep solid in the target [zc_topo::Brep].
    pub solid_id: SolidId,
    /// Material designation if present in the STEP file.
    pub material: Option<String>,
    /// Material density in kg/m^3 if present.
    pub density_kg_m3: Option<f64>,
    /// Translation offset [x, y, z] recovered from the STEP placement.
    pub placement: [f64; 3],
}
#[cfg(test)]
mod tests {
    use super::export::filter_zero_length_loop;
    use super::*;
    use zc_eval::tessellate_solid;
    use zc_math::{Point3, Vec3};
    use zc_topo::{Brep, Kernel};

    fn solid_volume(brep: &Brep, solid_id: SolidId) -> f64 {
        let mut signed_vol_6 = 0.0_f64;
        for &sh_id in &brep.solids[solid_id.index() as usize].shells {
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
        signed_vol_6.abs() / 6.0
    }

    #[test]
    fn step_export_and_import_roundtrip_preserves_volume_material_and_assembly_names() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let box_id = brep.make_box(&kernel, 1, 20.0, 10.0, 5.0).ok();
        assert!(box_id.is_some());
        if let Some(sid) = box_id {
            let exported = export_step(
                &brep,
                &kernel,
                &[StepExportItem {
                    name: "BracketBase".to_string(),
                    solid_id: sid,
                    material: Some("Aluminum 6061".to_string()),
                    density_kg_m3: Some(2700.0),
                    placement: [25.0, 0.0, 0.0],
                }],
            );
            assert!(exported.is_ok(), "STEP export failed: {exported:?}");
            if let Ok(step_text) = exported {
                assert!(step_text.starts_with("ISO-10303-21;"));
                assert!(step_text.contains("AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF"));
                assert!(step_text.contains("Aluminum 6061"));
                assert!(step_text.trim_end().ends_with("END-ISO-10303-21;"));

                let mut target_brep = Brep::new();
                let imported = import_step(&mut target_brep, &kernel, 10, &step_text);
                assert!(imported.is_ok(), "STEP import failed: {imported:?}");
                if let Ok(bodies) = imported {
                    assert_eq!(bodies.len(), 1);
                    assert_eq!(bodies[0].name, "BracketBase");
                    assert_eq!(bodies[0].material.as_deref(), Some("Aluminum 6061"));
                    assert_eq!(bodies[0].density_kg_m3, Some(2700.0));
                    assert_eq!(bodies[0].placement, [25.0, 0.0, 0.0]);
                    let vol = solid_volume(&target_brep, bodies[0].solid_id);
                    assert!((vol - 1000.0).abs() < 1e-6, "expected 1000.0, got {vol}");
                    assert!(tessellate_solid(&target_brep, bodies[0].solid_id).is_ok());
                }
            }
        }
    }

    #[test]
    fn step_export_filters_zero_length_edges() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];
        let cleaned = filter_zero_length_loop(&pts, 1e-9);
        assert_eq!(cleaned.len(), 4);
    }

    #[test]
    fn step_import_rejects_malformed_or_empty_payload() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        assert!(import_step(&mut brep, &kernel, 1, "not a step file").is_err());
        assert!(import_step(&mut brep, &kernel, 1, "ISO-10303-21;\nDATA;\nENDSEC;").is_err());
    }
}
