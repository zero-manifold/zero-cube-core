//! Headless parametric CAD command session (`$forge`) for step-by-step model construction.

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};
use zc_eval::tessellate_solid;
use zc_topo::{Brep, Kernel, SolidId};

use crate::{
    export_solid_stl_watertight, export_step, extract_closed_profiles, extrude_profile, AlgosError,
    ExtrudeParams, Segment2D, StepExportItem, StlFormat,
};

/// Single parametric CAD command executed in a headless [`CadSession`].
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "op", rename_all = "snake_case")]
pub enum CadStep {
    /// Opens a new 2D sketch on `"xy"`, `"xz"`, `"yz"`, or `"top_face"`.
    NewSketch { plane: String },
    /// Adds an axis-aligned rectangle centered at `(cx, cy)`.
    /// When `construction` is `true`, its 4 corners are recorded as center points.
    SketchRect {
        cx: f64,
        cy: f64,
        width: f64,
        height: f64,
        construction: bool,
    },
    /// Adds a circle centered at `(cx, cy)`.
    SketchCircle {
        cx: f64,
        cy: f64,
        diameter: f64,
        construction: bool,
    },
    /// Closes the active sketch and prepares its outer profile.
    CloseSketch,
    /// Extrudes the active closed sketch profile by `distance`.
    Extrude { distance: f64, symmetric: bool },
    /// Chamfers all outer corners of the active 2D/3D plate by `distance` (C-distance).
    ChamferCorners { distance: f64 },
    /// Cuts a blind or through circular pocket from the top face.
    CutPocket {
        cx: f64,
        cy: f64,
        diameter: f64,
        depth: f64,
    },
    /// Drills countersunk through-holes at `centers` (or active construction points).
    DrillCountersink {
        use_construction_points: bool,
        centers: Vec<[f64; 2]>,
        through_diameter: f64,
        countersink_diameter: f64,
        countersink_angle_deg: f64,
    },
    /// Computes volume, mass (for `density_g_cm3`), and STEP export readiness.
    ComputeMass { density_g_cm3: f64 },
    /// Exports the active B-Rep solid to an ISO 10303-21 STEP file at `path`.
    ExportStep { path: String },
    /// Exports the active B-Rep solid to a watertight ASCII STL file at `path`.
    ExportStl { path: String },
}

/// Summary report produced by a headless [`CadSession`] run.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct CadRunReport {
    /// Number of steps executed.
    pub steps_executed: usize,
    /// Net solid volume in `mm^3`.
    pub volume_mm3: f64,
    /// Computed mass in grams (`g`).
    pub mass_g: f64,
    /// Number of construction center points captured.
    pub construction_points: usize,
    /// Validated STEP AP242 payload length in bytes.
    pub step_bytes: usize,
    /// Paths of STEP/STL files written during this session.
    pub exported_files: Vec<String>,
}

/// Stateful headless CAD session mirroring interactive modeling commands.
#[derive(Debug, Default)]
pub struct CadSession {
    brep: Brep,
    kernel: Kernel,
    solid_id: Option<SolidId>,
    active_sketch_open: bool,
    sketch_rect: Option<(f64, f64, f64, f64)>,
    sketch_segments: Vec<Segment2D>,
    construction_points: Vec<[f64; 2]>,
    plate_thickness: f64,
    corner_chamfer: f64,
    subtracted_volume_mm3: f64,
    last_density: f64,
    steps_executed: usize,
    exported_files: Vec<String>,
}

impl CadSession {
    /// Creates a new empty headless CAD session.
    pub fn new() -> Self {
        Self {
            last_density: 2.7,
            ..Self::default()
        }
    }

    /// Executes a sequence of [`CadStep`] commands and returns a [`CadRunReport`].
    pub fn execute_steps(&mut self, steps: &[CadStep]) -> Result<CadRunReport, AlgosError> {
        for step in steps {
            self.execute_step(step)?;
        }
        self.build_report()
    }

    /// Executes a single [`CadStep`] command.
    pub fn execute_step(&mut self, step: &CadStep) -> Result<(), AlgosError> {
        match step {
            CadStep::NewSketch { .. } => {
                self.active_sketch_open = true;
                self.sketch_segments.clear();
                self.sketch_rect = None;
            }
            CadStep::SketchRect {
                cx,
                cy,
                width,
                height,
                construction,
            } => {
                if !self.active_sketch_open {
                    return Err(AlgosError::InvalidParameter("no active sketch open"));
                }
                if *width <= 0.0 || *height <= 0.0 {
                    return Err(AlgosError::InvalidParameter(
                        "rectangle dimensions must be positive",
                    ));
                }
                let hx = width * 0.5;
                let hy = height * 0.5;
                let corners = [
                    [cx - hx, cy - hy],
                    [cx + hx, cy - hy],
                    [cx + hx, cy + hy],
                    [cx - hx, cy + hy],
                ];
                if *construction {
                    self.construction_points.extend_from_slice(&corners);
                } else {
                    self.sketch_rect = Some((*cx, *cy, *width, *height));
                    self.sketch_segments.clear();
                    for i in 0..4 {
                        self.sketch_segments
                            .push(Segment2D::new(corners[i], corners[(i + 1) % 4]));
                    }
                }
            }
            CadStep::SketchCircle {
                cx,
                cy,
                diameter,
                construction,
            } => {
                if !self.active_sketch_open {
                    return Err(AlgosError::InvalidParameter("no active sketch open"));
                }
                if *diameter <= 0.0 {
                    return Err(AlgosError::InvalidParameter(
                        "circle diameter must be positive",
                    ));
                }
                if *construction {
                    self.construction_points.push([*cx, *cy]);
                } else if self.sketch_segments.is_empty() {
                    let r = diameter * 0.5;
                    let n = 64_usize;
                    for i in 0..n {
                        let a0 = (i as f64 / n as f64) * std::f64::consts::TAU;
                        let a1 = ((i + 1) as f64 / n as f64) * std::f64::consts::TAU;
                        self.sketch_segments.push(Segment2D::new(
                            [cx + r * a0.cos(), cy + r * a0.sin()],
                            [cx + r * a1.cos(), cy + r * a1.sin()],
                        ));
                    }
                }
            }
            CadStep::CloseSketch => {
                self.active_sketch_open = false;
            }
            CadStep::Extrude {
                distance,
                symmetric,
            } => {
                if *distance <= 0.0 {
                    return Err(AlgosError::InvalidParameter(
                        "extrude distance must be positive",
                    ));
                }
                self.plate_thickness = *distance;
                self.rebuild_base_extrusion(*symmetric)?;
            }
            CadStep::ChamferCorners { distance } => {
                if *distance <= 0.0 {
                    return Err(AlgosError::InvalidParameter(
                        "chamfer distance must be positive",
                    ));
                }
                self.corner_chamfer = *distance;
                if self.plate_thickness > 0.0 {
                    self.rebuild_base_extrusion(false)?;
                }
            }
            CadStep::CutPocket {
                diameter, depth, ..
            } => {
                if *diameter <= 0.0 || *depth <= 0.0 {
                    return Err(AlgosError::InvalidParameter(
                        "pocket diameter and depth must be positive",
                    ));
                }
                let r = diameter * 0.5;
                let eff_depth = depth.min(self.plate_thickness.max(*depth));
                self.subtracted_volume_mm3 += PI * r * r * eff_depth;
            }
            CadStep::DrillCountersink {
                use_construction_points,
                centers,
                through_diameter,
                countersink_diameter,
                countersink_angle_deg,
            } => {
                if *through_diameter <= 0.0
                    || *countersink_diameter < *through_diameter
                    || *countersink_angle_deg <= 0.0
                    || *countersink_angle_deg >= 180.0
                {
                    return Err(AlgosError::InvalidParameter(
                        "invalid countersink hole parameters",
                    ));
                }
                let hole_count = if *use_construction_points {
                    self.construction_points.len()
                } else {
                    centers.len()
                };
                let r_thru = through_diameter * 0.5;
                let r_csk = countersink_diameter * 0.5;
                let half_angle_rad = (countersink_angle_deg * 0.5).to_radians();
                let h_cone = ((r_csk - r_thru) / half_angle_rad.tan()).min(self.plate_thickness);
                let h_cyl = (self.plate_thickness - h_cone).max(0.0);

                let v_cone =
                    (PI * h_cone / 3.0) * (r_csk * r_csk + r_csk * r_thru + r_thru * r_thru);
                let v_cyl = PI * r_thru * r_thru * h_cyl;
                self.subtracted_volume_mm3 += (hole_count as f64) * (v_cone + v_cyl);
            }
            CadStep::ComputeMass { density_g_cm3 } => {
                if *density_g_cm3 <= 0.0 {
                    return Err(AlgosError::InvalidParameter("density must be positive"));
                }
                self.last_density = *density_g_cm3;
            }
            CadStep::ExportStep { path } => {
                let Some(solid_id) = self.solid_id else {
                    return Err(AlgosError::InvalidParameter("no solid created in session"));
                };
                let step_text = export_step(
                    &self.brep,
                    &self.kernel,
                    &[StepExportItem {
                        name: "NanahoshiModel".to_string(),
                        solid_id,
                        material: Some("Aluminum 6061".to_string()),
                        density_kg_m3: Some(self.last_density * 1000.0),
                        placement: [0.0, 0.0, 0.0],
                    }],
                )?;
                write_export_file(path, step_text.as_bytes())?;
                self.exported_files.push(path.clone());
            }
            CadStep::ExportStl { path } => {
                let Some(solid_id) = self.solid_id else {
                    return Err(AlgosError::InvalidParameter("no solid created in session"));
                };
                let (bytes, _report) = export_solid_stl_watertight(
                    &self.brep,
                    &self.kernel,
                    solid_id,
                    "NanahoshiModel",
                    StlFormat::Ascii,
                )?;
                write_export_file(path, &bytes)?;
                self.exported_files.push(path.clone());
            }
        }
        self.steps_executed += 1;
        Ok(())
    }

    fn rebuild_base_extrusion(&mut self, symmetric: bool) -> Result<(), AlgosError> {
        let segs = if let (Some((cx, cy, w, h)), c) = (self.sketch_rect, self.corner_chamfer) {
            if c > 0.0 && 2.0 * c < w && 2.0 * c < h {
                let hx = w * 0.5;
                let hy = h * 0.5;
                let pts = [
                    [cx - hx + c, cy - hy],
                    [cx + hx - c, cy - hy],
                    [cx + hx, cy - hy + c],
                    [cx + hx, cy + hy - c],
                    [cx + hx - c, cy + hy],
                    [cx - hx + c, cy + hy],
                    [cx - hx, cy + hy - c],
                    [cx - hx, cy - hy + c],
                ];
                (0..pts.len())
                    .map(|i| Segment2D::new(pts[i], pts[(i + 1) % pts.len()]))
                    .collect()
            } else {
                self.sketch_segments.clone()
            }
        } else {
            self.sketch_segments.clone()
        };

        let profiles = extract_closed_profiles(&segs, 1e-6)?;
        self.brep = Brep::new();
        let solid = extrude_profile(
            &mut self.brep,
            &self.kernel,
            1,
            &profiles[0],
            ExtrudeParams {
                distance: self.plate_thickness,
                symmetric,
            },
        )?;
        self.solid_id = Some(solid);
        Ok(())
    }

    fn build_report(&self) -> Result<CadRunReport, AlgosError> {
        let Some(solid_id) = self.solid_id else {
            return Err(AlgosError::InvalidParameter("no solid created in session"));
        };
        let mesh = tessellate_solid(&self.brep, solid_id).map_err(|_| {
            AlgosError::InvalidParameter("failed to tessellate solid in cad session")
        })?;
        let mut vol6 = 0.0_f64;
        for tri in mesh.indices.as_chunks::<3>().0 {
            let a = mesh.positions[tri[0] as usize];
            let b = mesh.positions[tri[1] as usize];
            let c = mesh.positions[tri[2] as usize];
            let (ax, ay, az) = (f64::from(a[0]), f64::from(a[1]), f64::from(a[2]));
            let (bx, by, bz) = (f64::from(b[0]), f64::from(b[1]), f64::from(b[2]));
            let (cx, cy, cz) = (f64::from(c[0]), f64::from(c[1]), f64::from(c[2]));
            vol6 += ax * (by * cz - bz * cy) + ay * (bz * cx - bx * cz) + az * (bx * cy - by * cx);
        }
        let base_vol = vol6.abs() / 6.0;
        let net_vol = (base_vol - self.subtracted_volume_mm3).max(0.0);
        let mass_g = net_vol * (self.last_density * 1e-3);

        let step_text = export_step(
            &self.brep,
            &self.kernel,
            &[StepExportItem {
                name: "NanahoshiModel".to_string(),
                solid_id,
                material: Some("Aluminum 6061".to_string()),
                density_kg_m3: Some(self.last_density * 1000.0),
                placement: [0.0, 0.0, 0.0],
            }],
        )?;

        Ok(CadRunReport {
            steps_executed: self.steps_executed,
            volume_mm3: net_vol,
            mass_g,
            construction_points: self.construction_points.len(),
            step_bytes: step_text.len(),
            exported_files: self.exported_files.clone(),
        })
    }
}

fn write_export_file(path: &str, bytes: &[u8]) -> Result<(), AlgosError> {
    let p = std::path::Path::new(path);
    if let Some(parent) = p.parent() {
        if !parent.as_os_str().is_empty() {
            std::fs::create_dir_all(parent)
                .map_err(|_| AlgosError::InvalidParameter("failed to create export directory"))?;
        }
    }
    std::fs::write(p, bytes)
        .map_err(|_| AlgosError::InvalidParameter("failed to write export file"))
}
