//! High-precision STL and 3MF export with watertight & sliver repair (`Ciclo 3 #5`).

use std::collections::HashMap;

use zc_math::Point3;
use zc_mesh::io::{to_3mf, to_stl_ascii, to_stl_binary};
use zc_mesh::MeshBody;
use zc_topo::{Brep, Kernel, SolidId, TopoError};

use crate::ssi::{collect_solid_faces, sub_p};
use crate::AlgosError;

/// Target STL encoding format.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StlFormat {
    /// Human-readable ASCII STL.
    Ascii,
    /// Compact little-endian binary STL.
    Binary,
}

/// Diagnostic summary from [`repair_watertight_mesh`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WatertightReport {
    /// Number of sliver/degenerate triangles dropped.
    pub slivers_removed: usize,
    /// Number of boundary edges remaining after repair (`0` means watertight).
    pub boundary_edges: usize,
    /// Whether the repaired mesh is strictly closed (`boundary_edges == 0` and non-empty).
    pub is_watertight: bool,
    /// Signed volume after outward reorientation.
    pub volume: f64,
}

/// Filters sliver faces, welds seams, fills boundary gaps, and ensures outward orientation.
pub fn repair_watertight_mesh(mesh: &mut MeshBody, tol: f64) -> WatertightReport {
    let tol = tol.max(1e-9);
    let min_area = tol * tol;

    let before = mesh.triangles.len();
    mesh.triangles.retain(|&[ia, ib, ic]| {
        let (Some(&a), Some(&b), Some(&c)) = (
            mesh.vertices.get(ia as usize),
            mesh.vertices.get(ib as usize),
            mesh.vertices.get(ic as usize),
        ) else {
            return false;
        };
        let ab = sub_p(b, a);
        let ac = sub_p(c, a);
        let bc = sub_p(c, b);
        let cross_len = ab.cross(ac).len();
        let area = 0.5 * cross_len;
        if area <= min_area {
            return false;
        }
        let max_edge = ab.len().max(ac.len()).max(bc.len());
        let min_altitude = cross_len / max_edge.max(tol);
        min_altitude >= tol
    });
    let slivers_removed = before.saturating_sub(mesh.triangles.len());

    mesh.weld_vertices(tol);
    mesh.fill_holes();
    mesh.reorient_normals();

    if mesh.signed_volume() < 0.0 {
        for tri in &mut mesh.triangles {
            tri.swap(1, 2);
        }
    }

    let boundary_edges = count_boundary_edges(mesh);
    let volume = mesh.signed_volume().abs();
    WatertightReport {
        slivers_removed,
        boundary_edges,
        is_watertight: !mesh.triangles.is_empty() && boundary_edges == 0,
        volume,
    }
}

fn count_boundary_edges(mesh: &MeshBody) -> usize {
    let mut directed: HashMap<(u32, u32), usize> = HashMap::new();
    for &[a, b, c] in &mesh.triangles {
        for (u, v) in [(a, b), (b, c), (c, a)] {
            *directed.entry((u, v)).or_insert(0) += 1;
        }
    }
    let mut open = 0;
    for (&(u, v), &cnt) in &directed {
        let rev = directed.get(&(v, u)).copied().unwrap_or(0);
        if cnt != rev {
            open += cnt.abs_diff(rev);
        }
    }
    open
}

fn tessellate_solid_f64(brep: &Brep, solid_id: SolidId) -> Result<MeshBody, AlgosError> {
    let faces = collect_solid_faces(brep, solid_id);
    if faces.is_empty() {
        return Err(AlgosError::InvalidParameter("solid has no faces"));
    }

    let mut vertices: Vec<Point3> = Vec::new();
    let mut triangles: Vec<[u32; 3]> = Vec::new();
    for (_, pts, _) in faces {
        if pts.len() < 3 {
            continue;
        }
        let base = vertices.len() as u32;
        vertices.extend(pts.iter().copied());
        for i in 1..(pts.len() - 1) {
            triangles.push([base, base + i as u32, base + (i + 1) as u32]);
        }
    }
    if triangles.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "solid tessellation produced zero triangles",
        ));
    }
    Ok(MeshBody::new(vertices, triangles))
}

fn solid_relative_tol(mesh: &MeshBody, base_tol: f64) -> f64 {
    if let Some(bbox) = mesh.bbox() {
        let size = (bbox.max.x - bbox.min.x)
            .max(bbox.max.y - bbox.min.y)
            .max(bbox.max.z - bbox.min.z);
        (size * 1e-6).max(base_tol)
    } else {
        base_tol
    }
}

/// Exports `solid_id` to high-precision ASCII or binary STL after watertight & sliver repair.
pub fn export_solid_stl_watertight(
    brep: &Brep,
    kernel: &Kernel,
    solid_id: SolidId,
    name: &str,
    format: StlFormat,
) -> Result<(Vec<u8>, WatertightReport), AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let mut mesh = tessellate_solid_f64(brep, solid_id)?;
    let tol = solid_relative_tol(&mesh, kernel.tolerances.zone_tol_3d);
    let report = repair_watertight_mesh(&mut mesh, tol);
    if !report.is_watertight {
        return Err(AlgosError::InvalidParameter(
            "STL export failed watertightness check",
        ));
    }
    let bytes = match format {
        StlFormat::Ascii => to_stl_ascii(&mesh, name).into_bytes(),
        StlFormat::Binary => to_stl_binary(&mesh),
    };
    Ok((bytes, report))
}

/// Exports `solid_id` to high-precision 3MF archive after watertight & sliver repair.
pub fn export_solid_3mf_watertight(
    brep: &Brep,
    kernel: &Kernel,
    solid_id: SolidId,
) -> Result<(Vec<u8>, WatertightReport), AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let mut mesh = tessellate_solid_f64(brep, solid_id)?;
    let tol = solid_relative_tol(&mesh, kernel.tolerances.zone_tol_3d);
    let report = repair_watertight_mesh(&mut mesh, tol);
    if !report.is_watertight {
        return Err(AlgosError::InvalidParameter(
            "3MF export failed watertightness check",
        ));
    }
    Ok((to_3mf(&mesh), report))
}

/// Printability / DFM diagnostic report for a B-Rep solid (`Ciclo 3 #10`).
#[derive(Debug, Clone, PartialEq)]
pub struct PrintabilityReport {
    /// `true` when the solid is watertight and triggers zero DFM warnings.
    pub printable: bool,
    /// `true` when the repaired mesh has zero open boundary edges.
    pub watertight: bool,
    /// Minimum bounding box extent in mm.
    pub min_dim_mm: f64,
    /// Number of downward-facing overhang faces exceeding `max_overhang_deg`.
    pub overhang_faces: usize,
    /// Human-readable DFM warnings.
    pub warnings: Vec<String>,
}

/// Evaluates watertightness, minimum wall dimension, and overhangs for 3D printing (`Ciclo 3 #10`).
pub fn check_solid_printability(
    brep: &Brep,
    kernel: &Kernel,
    solid_id: SolidId,
    min_wall_mm: f64,
    max_overhang_deg: f64,
) -> Result<PrintabilityReport, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    let mut mesh = tessellate_solid_f64(brep, solid_id)?;
    let tol = solid_relative_tol(&mesh, kernel.tolerances.zone_tol_3d);
    let rep = repair_watertight_mesh(&mut mesh, tol);

    let mut warnings = Vec::new();
    if !rep.is_watertight {
        warnings.push(format!(
            "mesh is not watertight ({} boundary edges)",
            rep.boundary_edges
        ));
    }

    let (min_dim_mm, min_z) = if let Some(bbox) = mesh.bbox() {
        let dx = bbox.max.x - bbox.min.x;
        let dy = bbox.max.y - bbox.min.y;
        let dz = bbox.max.z - bbox.min.z;
        (dx.min(dy).min(dz), bbox.min.z)
    } else {
        (0.0, 0.0)
    };
    if min_dim_mm < min_wall_mm {
        warnings.push(format!(
            "minimum dimension {min_dim_mm:.2} mm is below {min_wall_mm:.2} mm"
        ));
    }

    let cos_limit = -(max_overhang_deg.clamp(0.0, 89.0).to_radians().cos());
    let mut overhang_faces = 0_usize;
    for (_, pts, _) in collect_solid_faces(brep, solid_id) {
        if let Some(plane) = crate::ssi::Plane::from_polygon(&pts) {
            let resting_on_bed = pts.iter().all(|p| (p.z - min_z).abs() <= tol * 10.0);
            if !resting_on_bed && plane.normal.z < cos_limit {
                overhang_faces += 1;
            }
        }
    }
    if overhang_faces > 0 {
        warnings.push(format!(
            "{overhang_faces} overhang face(s) exceed {max_overhang_deg:.0} deg"
        ));
    }

    Ok(PrintabilityReport {
        printable: rep.is_watertight && warnings.is_empty(),
        watertight: rep.is_watertight,
        min_dim_mm,
        overhang_faces,
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn watertight_stl_and_3mf_export_for_box_has_zero_boundary_edges() {
        let mut brep = Brep::new();
        let kernel = Kernel::default();
        let box_id = brep.make_box(&kernel, 1, 10.0, 20.0, 30.0).ok();
        assert!(box_id.is_some());
        if let Some(sid) = box_id {
            let stl_bin =
                export_solid_stl_watertight(&brep, &kernel, sid, "Part1", StlFormat::Binary);
            assert!(stl_bin.is_ok(), "binary STL failed: {stl_bin:?}");
            if let Ok((bytes, rep)) = stl_bin {
                assert!(rep.is_watertight);
                assert_eq!(rep.boundary_edges, 0);
                assert!((rep.volume - 6000.0).abs() < 1e-3);
                assert!(bytes.len() > 84);
            }

            let stl_ascii =
                export_solid_stl_watertight(&brep, &kernel, sid, "Part1", StlFormat::Ascii);
            assert!(stl_ascii.is_ok());

            let threemf = export_solid_3mf_watertight(&brep, &kernel, sid);
            assert!(threemf.is_ok(), "3MF failed: {threemf:?}");
            if let Ok((bytes, rep)) = threemf {
                assert!(rep.is_watertight);
                assert!(zc_mesh::io::from_3mf(&bytes).is_ok());
            }
        }
    }

    #[test]
    fn repair_watertight_removes_slivers_and_closes_inclined_seam_cone() {
        // Build an 8-sided cone with an inclined seam split (unwelded seam) + a sliver triangle.
        let segs = 8_usize;
        let r = 10.0_f64;
        let h = 20.0_f64;
        let mut verts = vec![
            Point3::new(0.0, 0.0, h),   // 0: apex
            Point3::new(0.0, 0.0, 0.0), // 1: base center
        ];
        // Ring with duplicate seam vertex slightly perturbed within tol (inclined seam).
        for i in 0..=segs {
            let ang = (i as f64) * std::f64::consts::TAU / (segs as f64);
            let jitter = if i == segs { 1e-6 } else { 0.0 };
            verts.push(Point3::new(
                r * ang.cos() + jitter,
                r * ang.sin() + jitter,
                0.0,
            ));
        }
        let mut tris = Vec::new();
        for i in 0..segs {
            let v0 = (2 + i) as u32;
            let v1 = (2 + i + 1) as u32;
            tris.push([0, v0, v1]); // side
            tris.push([1, v1, v0]); // base
        }
        // Inject a degenerate sliver triangle along the inclined seam.
        let sliver_idx = verts.len() as u32;
        verts.push(Point3::new(r, 1e-9, 0.0));
        tris.push([0, 2, sliver_idx]);

        let mut mesh = MeshBody::new(verts, tris);
        let rep = repair_watertight_mesh(&mut mesh, 1e-4);
        assert_eq!(rep.slivers_removed, 1);
        assert!(rep.is_watertight, "cone seam not watertight: {rep:?}");
        assert_eq!(rep.boundary_edges, 0);
        assert!(rep.volume > 0.0);
    }
}
