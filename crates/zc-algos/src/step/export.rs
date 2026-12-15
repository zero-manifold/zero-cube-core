//! ISO 10303-21 (STEP AP242) B-Rep import and export (`Ciclo 3 #4`).

use std::fmt::Write as _;

use zc_math::{Point3, Vec3};
use zc_topo::{Brep, FaceSurface, Kernel, SolidId, TopoError};

use crate::ssi::{collect_solid_faces, sub_p, Plane};
use crate::AlgosError;

/// Body metadata and placement for [`export_step`].
#[derive(Debug, Clone, PartialEq)]
pub struct StepExportItem {
    /// Product / body name in the STEP assembly tree.
    pub name: String,
    /// B-Rep solid to export.
    pub solid_id: SolidId,
    /// Optional material designation (e.g., `"Aluminum 6061"`).
    pub material: Option<String>,
    /// Optional material density in `kg/m^3`.
    pub density_kg_m3: Option<f64>,
    /// Rigid translation offset `[x, y, z]` in mm.
    pub placement: [f64; 3],
}

struct StepWriter {
    next_id: usize,
    buf: String,
}

impl StepWriter {
    fn new() -> Self {
        Self {
            next_id: 1,
            buf: String::with_capacity(4096),
        }
    }

    fn emit(&mut self, entity: &str) -> usize {
        let id = self.next_id;
        self.next_id += 1;
        let _ = writeln!(self.buf, "#{id} = {entity};");
        id
    }
}

fn sanitize_step_str(s: &str) -> String {
    s.replace('\'', "''")
}

/// Exports one or more B-Rep solids to ISO 10303-21 (AP242) STEP text.
///
/// Filters zero-length edges within `kernel.tolerances.zone_tol_3d` and embeds
/// product names, assembly placements, and optional material/density properties.
pub fn export_step(
    brep: &Brep,
    kernel: &Kernel,
    items: &[StepExportItem],
) -> Result<String, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    if items.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "STEP export requires at least one solid item",
        ));
    }
    let tol = kernel.tolerances.zone_tol_3d;

    let mut w = StepWriter::new();
    let app_ctx = w.emit("APPLICATION_CONTEXT('managed model based 3d engineering')");
    let _ = w.emit(&format!(
        "APPLICATION_PROTOCOL_DEFINITION('international standard','ap242_managed_model_based_3d_engineering',2014,#{app_ctx})"
    ));
    let prod_ctx = w.emit(&format!("PRODUCT_CONTEXT('',#{} ,'mechanical')", app_ctx));
    let def_ctx = w.emit(&format!(
        "PRODUCT_DEFINITION_CONTEXT('part definition',#{app_ctx},'design')"
    ));

    let root_origin = w.emit("CARTESIAN_POINT('',(0.,0.,0.))");
    let root_z = w.emit("DIRECTION('',(0.,0.,1.))");
    let root_x = w.emit("DIRECTION('',(1.,0.,0.))");
    let root_axis = w.emit(&format!(
        "AXIS2_PLACEMENT_3D('',#{root_origin},#{root_z},#{root_x})"
    ));
    let len_unit = w.emit("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(.MILLI.,.METRE.))");
    let ang_unit = w.emit("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.))");
    let solid_ang = w.emit("(NAMED_UNIT(*)SOLID_ANGLE_UNIT()SI_UNIT($,.STERADIAN.))");
    let geom_ctx = w.emit(&format!(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{len_unit}))GLOBAL_UNIT_ASSIGNED_CONTEXT((#{len_unit},#{ang_unit},#{solid_ang}))REPRESENTATION_CONTEXT('Context3D','3D'))"
    ));

    for (idx, item) in items.iter().enumerate() {
        let name = if item.name.trim().is_empty() {
            format!("Body{}", idx + 1)
        } else {
            sanitize_step_str(item.name.trim())
        };
        let raw_faces = collect_solid_faces(brep, item.solid_id);
        if raw_faces.is_empty() {
            return Err(AlgosError::InvalidParameter(
                "STEP export solid has no faces",
            ));
        }

        let prod = w.emit(&format!("PRODUCT('{name}','{name}','',(#{prod_ctx}))"));
        let form = w.emit(&format!("PRODUCT_DEFINITION_FORMATION('','',#{prod})"));
        let pdef = w.emit(&format!(
            "PRODUCT_DEFINITION('design','',#{form},#{def_ctx})"
        ));
        let pds = w.emit(&format!("PRODUCT_DEFINITION_SHAPE('','',#{pdef})"));

        if item.material.is_some() || item.density_kg_m3.is_some() {
            let mat_label = item
                .material
                .as_deref()
                .map(sanitize_step_str)
                .unwrap_or_else(|| "Unspecified".to_string());
            let prop_def = w.emit(&format!("PROPERTY_DEFINITION('material','',#{pds})"));
            let mat_item = w.emit(&format!(
                "DESCRIPTIVE_REPRESENTATION_ITEM('material','{mat_label}')"
            ));
            let mut rep_items = vec![format!("#{mat_item}")];
            if let Some(rho) = item.density_kg_m3.filter(|d| d.is_finite() && *d > 0.0) {
                let dens_item = w.emit(&format!(
                    "MEASURE_REPRESENTATION_ITEM('density',POSITIVE_RATIO_MEASURE({rho:.6}),#{len_unit})"
                ));
                rep_items.push(format!("#{dens_item}"));
            }
            let rep = w.emit(&format!(
                "REPRESENTATION('material_props',({}),#{geom_ctx})",
                rep_items.join(",")
            ));
            let _ = w.emit(&format!(
                "PROPERTY_DEFINITION_REPRESENTATION(#{prop_def},#{rep})"
            ));
        }

        let [px, py, pz] = item.placement;
        let place_pt = w.emit(&format!(
            "CARTESIAN_POINT('placement',({px:.9},{py:.9},{pz:.9}))"
        ));
        let place_axis = w.emit(&format!(
            "AXIS2_PLACEMENT_3D('{name}_placement',#{place_pt},#{root_z},#{root_x})"
        ));

        let mut adv_faces = Vec::new();
        for (_, pts, _) in &raw_faces {
            let cleaned = filter_zero_length_loop(pts, tol);
            if cleaned.len() < 3 {
                continue;
            }
            let Some(plane) = Plane::from_polygon(&cleaned) else {
                continue;
            };

            let mut v_ids = Vec::with_capacity(cleaned.len());
            for p in &cleaned {
                let cp = w.emit(&format!(
                    "CARTESIAN_POINT('',({:.9},{:.9},{:.9}))",
                    p.x + px,
                    p.y + py,
                    p.z + pz
                ));
                v_ids.push(w.emit(&format!("VERTEX_POINT('',#{cp})")));
            }

            let mut oriented_edges = Vec::with_capacity(cleaned.len());
            for i in 0..cleaned.len() {
                let j = (i + 1) % cleaned.len();
                let dir_v = sub_p(cleaned[j], cleaned[i]);
                let Some(dir_u) = dir_v.normalized() else {
                    continue;
                };
                let p0 = cleaned[i];
                let line_pt = w.emit(&format!(
                    "CARTESIAN_POINT('',({:.9},{:.9},{:.9}))",
                    p0.x + px,
                    p0.y + py,
                    p0.z + pz
                ));
                let dir_id = w.emit(&format!(
                    "DIRECTION('',({:.9},{:.9},{:.9}))",
                    dir_u.x, dir_u.y, dir_u.z
                ));
                let vec_id = w.emit(&format!("VECTOR('',#{dir_id},1.)"));
                let line_id = w.emit(&format!("LINE('',#{line_pt},#{vec_id})"));
                let edge_curve = w.emit(&format!(
                    "EDGE_CURVE('',#{},#{},#{line_id},.T.)",
                    v_ids[i], v_ids[j]
                ));
                oriented_edges.push(format!(
                    "#{}",
                    w.emit(&format!("ORIENTED_EDGE('',*,*,#{edge_curve},.T.)"))
                ));
            }
            if oriented_edges.len() < 3 {
                continue;
            }

            let edge_loop = w.emit(&format!("EDGE_LOOP('',({}))", oriented_edges.join(",")));
            let face_bound = w.emit(&format!("FACE_OUTER_BOUND('',#{edge_loop},.T.)"));

            let ref_axis = if plane.normal.x.abs() < 0.8 {
                Vec3::new(1.0, 0.0, 0.0)
            } else {
                Vec3::new(0.0, 1.0, 0.0)
            };
            let u_axis = plane
                .normal
                .cross(ref_axis)
                .normalized()
                .unwrap_or(Vec3::new(1.0, 0.0, 0.0));
            let f_orig = w.emit(&format!(
                "CARTESIAN_POINT('',({:.9},{:.9},{:.9}))",
                plane.origin.x + px,
                plane.origin.y + py,
                plane.origin.z + pz
            ));
            let f_norm = w.emit(&format!(
                "DIRECTION('',({:.9},{:.9},{:.9}))",
                plane.normal.x, plane.normal.y, plane.normal.z
            ));
            let f_ref = w.emit(&format!(
                "DIRECTION('',({:.9},{:.9},{:.9}))",
                u_axis.x, u_axis.y, u_axis.z
            ));
            let f_ax = w.emit(&format!(
                "AXIS2_PLACEMENT_3D('',#{f_orig},#{f_norm},#{f_ref})"
            ));
            let f_plane = w.emit(&format!("PLANE('',#{f_ax})"));
            let adv_face = w.emit(&format!("ADVANCED_FACE('',(#{face_bound}),#{f_plane},.T.)"));
            adv_faces.push(format!("#{adv_face}"));
        }

        emit_curved_surfaces(brep, item.solid_id, &mut w, &mut adv_faces, [px, py, pz]);

        if adv_faces.is_empty() {
            return Err(AlgosError::InvalidParameter(
                "STEP export filtered all faces as degenerate",
            ));
        }

        let closed_shell = w.emit(&format!("CLOSED_SHELL('',({}))", adv_faces.join(",")));
        let msb = w.emit(&format!("MANIFOLD_SOLID_BREP('{name}',#{closed_shell})"));
        let abs_rep = w.emit(&format!(
            "ADVANCED_BREP_SHAPE_REPRESENTATION('{name}',(#{msb},#{place_axis},#{root_axis}),#{geom_ctx})"
        ));
        let _ = w.emit(&format!(
            "SHAPE_DEFINITION_REPRESENTATION(#{pds},#{abs_rep})"
        ));
    }

    let mut out = String::with_capacity(w.buf.len() + 512);
    out.push_str("ISO-10303-21;\n");
    out.push_str("HEADER;\n");
    out.push_str("FILE_DESCRIPTION(('ZeroCubeCAD AP242 B-Rep'),'2;1');\n");
    out.push_str("FILE_NAME('zerocube.step','2026-12-13T00:00:00',('ZeroCube'),('ZeroCube'),'ZeroCubeCAD','ZeroCubeCAD','');\n");
    out.push_str("FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF'));\n");
    out.push_str("ENDSEC;\n");
    out.push_str("DATA;\n");
    out.push_str(&w.buf);
    out.push_str("ENDSEC;\n");
    out.push_str("END-ISO-10303-21;\n");
    Ok(out)
}

pub(super) fn filter_zero_length_loop(pts: &[Point3], tol: f64) -> Vec<Point3> {
    let mut out: Vec<Point3> = Vec::with_capacity(pts.len());
    for &p in pts {
        if let Some(prev) = out.last() {
            if sub_p(p, *prev).len() <= tol {
                continue;
            }
        }
        out.push(p);
    }
    if out.len() > 1 && sub_p(out[0], out[out.len() - 1]).len() <= tol {
        out.pop();
    }
    out
}

fn emit_curved_surfaces(
    brep: &Brep,
    solid_id: SolidId,
    w: &mut StepWriter,
    adv_faces: &mut Vec<String>,
    placement: [f64; 3],
) {
    let Some(solid) = brep.solids.get(solid_id.as_usize()) else {
        return;
    };
    let [px, py, pz] = placement;
    let orig = w.emit(&format!("CARTESIAN_POINT('',({px:.9},{py:.9},{pz:.9}))"));
    let z_dir = w.emit("DIRECTION('',(0.,0.,1.))");
    let x_dir = w.emit("DIRECTION('',(1.,0.,0.))");
    let ax = w.emit(&format!("AXIS2_PLACEMENT_3D('',#{orig},#{z_dir},#{x_dir})"));

    for shell_id in &solid.shells {
        let Some(shell) = brep.shells.get(shell_id.as_usize()) else {
            continue;
        };
        for face_id in &shell.faces {
            let Some(face) = brep.faces.get(face_id.as_usize()) else {
                continue;
            };
            let surf_id = match face.surface {
                FaceSurface::Planar => continue,
                FaceSurface::Cylindrical { radius, .. } => {
                    Some(w.emit(&format!("CYLINDRICAL_SURFACE('',#{ax},{radius:.9})")))
                }
                FaceSurface::Conical {
                    z_min,
                    z_max,
                    bottom_radius,
                    top_radius,
                    ..
                } => {
                    let h = (z_max - z_min).abs().max(1e-6);
                    let half_ang = ((bottom_radius - top_radius).abs() / h).atan();
                    Some(w.emit(&format!(
                        "CONICAL_SURFACE('',#{ax},{bottom_radius:.9},{half_ang:.9})"
                    )))
                }
                FaceSurface::Spherical { radius, .. } => {
                    Some(w.emit(&format!("SPHERICAL_SURFACE('',#{ax},{radius:.9})")))
                }
                FaceSurface::Toroidal {
                    major_radius,
                    minor_radius,
                    ..
                } => Some(w.emit(&format!(
                    "TOROIDAL_SURFACE('',#{ax},{major_radius:.9},{minor_radius:.9})"
                ))),
                FaceSurface::BSplinePatch { surface_idx, .. } => brep
                    .bspline_surfaces
                    .get(surface_idx as usize)
                    .map(|s| {
                        w.emit(&format!(
                            "B_SPLINE_SURFACE_WITH_KNOTS('',{},{},(),.UNSPECIFIED.,.F.,.F.,.F.,(),(),(),(),.UNSPECIFIED.)",
                            s.degree_u, s.degree_v
                        ))
                    }),
            };
            if let Some(sid) = surf_id {
                let af = w.emit(&format!("ADVANCED_FACE('',(),#{sid},.T.)"));
                adv_faces.push(format!("#{af}"));
            }
        }
    }
}
