//! ISO 10303-21 (STEP AP242) B-Rep import and export (`Ciclo 3 #4`).

use std::collections::HashMap;
use std::fmt::Write as _;

use zc_math::{BBox3, Point3, Vec3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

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

/// Imported B-Rep solid and metadata returned by [`import_step`].
#[derive(Debug, Clone, PartialEq)]
pub struct StepImportedBody {
    /// Product / body name recovered from the STEP file.
    pub name: String,
    /// Newly created B-Rep solid in the target [`Brep`].
    pub solid_id: SolidId,
    /// Material designation if present in the STEP file.
    pub material: Option<String>,
    /// Material density in `kg/m^3` if present.
    pub density_kg_m3: Option<f64>,
    /// Translation offset `[x, y, z]` recovered from the STEP placement.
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

fn filter_zero_length_loop(pts: &[Point3], tol: f64) -> Vec<Point3> {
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

/// Imports solids and assembly/material metadata from ISO 10303-21 STEP text.
pub fn import_step(
    brep: &mut Brep,
    kernel: &Kernel,
    feature_id: u64,
    step_text: &str,
) -> Result<Vec<StepImportedBody>, AlgosError> {
    if !kernel.cancel.consume_fuel() {
        return Err(AlgosError::Topo(TopoError::Cancelled));
    }
    if !step_text.contains("ISO-10303-21") || !step_text.contains("DATA;") {
        return Err(AlgosError::InvalidParameter(
            "invalid STEP payload: missing ISO-10303-21 DATA section",
        ));
    }

    let entities = parse_step_entities(step_text);
    if entities.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "STEP payload contains no parseable entities",
        ));
    }

    let tol = kernel.tolerances.zone_tol_3d;
    let mut placements_by_name: HashMap<String, [f64; 3]> = HashMap::new();
    for (kind, args) in entities.values() {
        if kind == "AXIS2_PLACEMENT_3D" {
            let parts = split_top_level_args(args);
            if parts.len() >= 2 {
                let label = unquote_step(parts[0].trim());
                if let Some(pt_id) = parse_ref(parts[1].trim()) {
                    if let Some(pt) = resolve_cartesian_point(&entities, pt_id) {
                        if let Some(prefix) = label.strip_suffix("_placement") {
                            placements_by_name.insert(prefix.to_string(), [pt.x, pt.y, pt.z]);
                        }
                    }
                }
            }
        }
    }

    let mut global_material: Option<String> = None;
    let mut global_density: Option<f64> = None;
    for (kind, args) in entities.values() {
        if kind == "DESCRIPTIVE_REPRESENTATION_ITEM" {
            let parts = split_top_level_args(args);
            if parts.len() >= 2 && unquote_step(parts[0].trim()) == "material" {
                global_material = Some(unquote_step(parts[1].trim()));
            }
        } else if kind == "MEASURE_REPRESENTATION_ITEM" {
            let parts = split_top_level_args(args);
            if parts.len() >= 2 && unquote_step(parts[0].trim()) == "density" {
                if let Some(v) = extract_inner_number(parts[1].trim()) {
                    global_density = Some(v);
                }
            }
        }
    }

    let mut msb_ids: Vec<usize> = entities
        .iter()
        .filter_map(|(&id, (kind, _))| {
            if kind == "MANIFOLD_SOLID_BREP" {
                Some(id)
            } else {
                None
            }
        })
        .collect();
    msb_ids.sort_unstable();

    if msb_ids.is_empty() {
        return Err(AlgosError::InvalidParameter(
            "STEP payload contains no MANIFOLD_SOLID_BREP entities",
        ));
    }

    let mut imported = Vec::with_capacity(msb_ids.len());
    for (ord, msb_id) in msb_ids.into_iter().enumerate() {
        let (_, args) = &entities[&msb_id];
        let parts = split_top_level_args(args);
        if parts.len() < 2 {
            continue;
        }
        let name = unquote_step(parts[0].trim());
        let shell_ref = parse_ref(parts[1].trim()).ok_or(AlgosError::InvalidParameter(
            "MANIFOLD_SOLID_BREP missing CLOSED_SHELL reference",
        ))?;

        let face_refs = resolve_closed_shell_faces(&entities, shell_ref)?;
        let mut solid_faces = Vec::with_capacity(face_refs.len());
        for (face_ord, face_id) in face_refs.into_iter().enumerate() {
            let pts = resolve_advanced_face_loop(&entities, face_id, tol)?;
            if pts.len() >= 3 {
                solid_faces.push((
                    pts,
                    TopoTag::new(feature_id + ord as u64, TopoRole::Side(face_ord as u32)),
                ));
            }
        }
        if solid_faces.is_empty() {
            return Err(AlgosError::InvalidParameter(
                "STEP solid reconstructed zero valid faces",
            ));
        }

        let solid_id = insert_imported_solid(brep, feature_id + ord as u64, &solid_faces);
        let placement = placements_by_name.get(&name).copied().unwrap_or([0.0; 3]);
        imported.push(StepImportedBody {
            name,
            solid_id,
            material: global_material.clone(),
            density_kg_m3: global_density,
            placement,
        });
    }

    Ok(imported)
}

fn parse_step_entities(text: &str) -> HashMap<usize, (String, String)> {
    let mut map = HashMap::new();
    let body = text
        .split("DATA;")
        .nth(1)
        .and_then(|s| s.split("ENDSEC;").next())
        .unwrap_or("");

    for stmt in body.split(';') {
        let s = stmt.trim();
        if !s.starts_with('#') {
            continue;
        }
        let Some(eq_pos) = s.find('=') else {
            continue;
        };
        let Ok(id) = s[1..eq_pos].trim().parse::<usize>() else {
            continue;
        };
        let rhs = s[eq_pos + 1..].trim();
        let Some(open_paren) = rhs.find('(') else {
            continue;
        };
        let Some(close_paren) = rhs.rfind(')') else {
            continue;
        };
        if close_paren <= open_paren {
            continue;
        }
        let kind = rhs[..open_paren].trim().to_ascii_uppercase();
        let args = rhs[open_paren + 1..close_paren].to_string();
        map.insert(id, (kind, args));
    }
    map
}

fn split_top_level_args(s: &str) -> Vec<&str> {
    let mut out = Vec::new();
    let mut depth = 0_i32;
    let mut in_str = false;
    let mut start = 0;
    let bytes = s.as_bytes();
    for (i, &b) in bytes.iter().enumerate() {
        if b == b'\'' {
            in_str = !in_str;
        } else if !in_str {
            if b == b'(' {
                depth += 1;
            } else if b == b')' {
                depth -= 1;
            } else if b == b',' && depth == 0 {
                out.push(&s[start..i]);
                start = i + 1;
            }
        }
    }
    out.push(&s[start..]);
    out
}

fn unquote_step(s: &str) -> String {
    let t = s.trim();
    if t.len() >= 2 && t.starts_with('\'') && t.ends_with('\'') {
        t[1..t.len() - 1].replace("''", "'")
    } else {
        t.to_string()
    }
}

fn parse_ref(s: &str) -> Option<usize> {
    s.trim().strip_prefix('#')?.trim().parse::<usize>().ok()
}

fn parse_ref_list(s: &str) -> Vec<usize> {
    let trimmed = s.trim();
    let inner = trimmed
        .strip_prefix('(')
        .and_then(|x| x.strip_suffix(')'))
        .unwrap_or(trimmed);
    inner
        .split(',')
        .filter_map(|tok| parse_ref(tok.trim()))
        .collect()
}

fn extract_inner_number(s: &str) -> Option<f64> {
    let start = s.find('(')?;
    let end = s.rfind(')')?;
    s[start + 1..end].trim().parse::<f64>().ok()
}

fn resolve_cartesian_point(
    entities: &HashMap<usize, (String, String)>,
    id: usize,
) -> Option<Point3> {
    let (kind, args) = entities.get(&id)?;
    if kind != "CARTESIAN_POINT" {
        return None;
    }
    let parts = split_top_level_args(args);
    if parts.len() < 2 {
        return None;
    }
    let coords_str = parts[1]
        .trim()
        .strip_prefix('(')
        .and_then(|x| x.strip_suffix(')'))?;
    let coords: Vec<f64> = coords_str
        .split(',')
        .filter_map(|v| v.trim().parse::<f64>().ok())
        .collect();
    if coords.len() >= 3 {
        Some(Point3::new(coords[0], coords[1], coords[2]))
    } else {
        None
    }
}

fn resolve_closed_shell_faces(
    entities: &HashMap<usize, (String, String)>,
    shell_id: usize,
) -> Result<Vec<usize>, AlgosError> {
    let (kind, args) = entities
        .get(&shell_id)
        .ok_or(AlgosError::InvalidParameter("missing CLOSED_SHELL entity"))?;
    if kind != "CLOSED_SHELL" {
        return Err(AlgosError::InvalidParameter("expected CLOSED_SHELL entity"));
    }
    let parts = split_top_level_args(args);
    if parts.len() < 2 {
        return Err(AlgosError::InvalidParameter("malformed CLOSED_SHELL"));
    }
    Ok(parse_ref_list(parts[1]))
}

fn resolve_advanced_face_loop(
    entities: &HashMap<usize, (String, String)>,
    face_id: usize,
    tol: f64,
) -> Result<Vec<Point3>, AlgosError> {
    let (kind, args) = entities
        .get(&face_id)
        .ok_or(AlgosError::InvalidParameter("missing ADVANCED_FACE entity"))?;
    if kind != "ADVANCED_FACE" {
        return Err(AlgosError::InvalidParameter(
            "expected ADVANCED_FACE entity",
        ));
    }
    let parts = split_top_level_args(args);
    if parts.len() < 2 {
        return Err(AlgosError::InvalidParameter("malformed ADVANCED_FACE"));
    }
    let bound_ids = parse_ref_list(parts[1]);
    let bound_id = bound_ids
        .first()
        .copied()
        .ok_or(AlgosError::InvalidParameter("ADVANCED_FACE has no bound"))?;
    let (_, bound_args) = entities
        .get(&bound_id)
        .ok_or(AlgosError::InvalidParameter("missing FACE_OUTER_BOUND"))?;
    let b_parts = split_top_level_args(bound_args);
    let loop_id = b_parts
        .get(1)
        .and_then(|s| parse_ref(s))
        .ok_or(AlgosError::InvalidParameter("missing EDGE_LOOP reference"))?;
    let (_, loop_args) = entities
        .get(&loop_id)
        .ok_or(AlgosError::InvalidParameter("missing EDGE_LOOP"))?;
    let l_parts = split_top_level_args(loop_args);
    let oe_ids = parse_ref_list(l_parts.get(1).copied().unwrap_or(""));

    let mut pts = Vec::with_capacity(oe_ids.len());
    for oe_id in oe_ids {
        let (_, oe_args) = entities
            .get(&oe_id)
            .ok_or(AlgosError::InvalidParameter("missing ORIENTED_EDGE"))?;
        let oe_parts = split_top_level_args(oe_args);
        let ec_id = oe_parts
            .get(3)
            .and_then(|s| parse_ref(s))
            .ok_or(AlgosError::InvalidParameter("missing EDGE_CURVE"))?;
        let forward = oe_parts.get(4).is_none_or(|s| s.trim() != ".F.");
        let (_, ec_args) = entities
            .get(&ec_id)
            .ok_or(AlgosError::InvalidParameter("missing EDGE_CURVE entity"))?;
        let ec_parts = split_top_level_args(ec_args);
        let vp_id = if forward {
            ec_parts.get(1).and_then(|s| parse_ref(s))
        } else {
            ec_parts.get(2).and_then(|s| parse_ref(s))
        }
        .ok_or(AlgosError::InvalidParameter("missing VERTEX_POINT"))?;
        let (_, vp_args) = entities
            .get(&vp_id)
            .ok_or(AlgosError::InvalidParameter("missing VERTEX_POINT entity"))?;
        let vp_parts = split_top_level_args(vp_args);
        let cp_id = vp_parts
            .get(1)
            .and_then(|s| parse_ref(s))
            .ok_or(AlgosError::InvalidParameter("missing CARTESIAN_POINT"))?;
        let pt = resolve_cartesian_point(entities, cp_id)
            .ok_or(AlgosError::InvalidParameter("invalid CARTESIAN_POINT"))?;
        pts.push(pt);
    }

    Ok(filter_zero_length_loop(&pts, tol))
}

fn insert_imported_solid(
    brep: &mut Brep,
    feature_id: u64,
    faces: &[(Vec<Point3>, TopoTag)],
) -> SolidId {
    let mut face_ids = Vec::with_capacity(faces.len());
    let mut min_pt = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
    let mut max_pt = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
    let mut edge_ord = 0_u32;

    for (pts, tag) in faces {
        let mut v_ids = Vec::with_capacity(pts.len());
        for &pt in pts {
            min_pt = Point3::new(min_pt.x.min(pt.x), min_pt.y.min(pt.y), min_pt.z.min(pt.z));
            max_pt = Point3::new(max_pt.x.max(pt.x), max_pt.y.max(pt.y), max_pt.z.max(pt.z));
            let vid = VertexId::from_index(brep.vertices.len() as u32);
            brep.vertices.push(Vertex {
                point: pt,
                tag: *tag,
            });
            v_ids.push(vid);
        }
        let mut coedges = Vec::with_capacity(pts.len());
        for i in 0..pts.len() {
            let eid = EdgeId::from_index(brep.edges.len() as u32);
            brep.edges.push(Edge {
                start: v_ids[i],
                end: v_ids[(i + 1) % pts.len()],
                tag: TopoTag::new(feature_id, TopoRole::Edge(edge_ord)),
            });
            edge_ord += 1;
            coedges.push(CoEdge {
                edge: eid,
                forward: true,
            });
        }
        let lid = LoopId::from_index(brep.loops.len() as u32);
        brep.loops.push(Loop {
            coedges,
            vertices: v_ids,
        });
        let fid = FaceId::from_index(brep.faces.len() as u32);
        brep.faces.push(Face {
            outer_loop: lid,
            surface: FaceSurface::Planar,
            tag: *tag,
        });
        face_ids.push(fid);
    }

    let sh_id = ShellId::from_index(brep.shells.len() as u32);
    brep.shells.push(Shell {
        faces: face_ids,
        closed: true,
    });
    let solid_id = SolidId::from_index(brep.solids.len() as u32);
    brep.solids.push(Solid {
        shells: vec![sh_id],
        bbox: BBox3::new(min_pt, max_pt),
    });
    solid_id
}

#[cfg(test)]
mod tests {
    use super::*;
    use zc_eval::tessellate_solid;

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
