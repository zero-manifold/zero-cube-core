use std::collections::HashMap;

use zc_math::{BBox3, Point3};
use zc_topo::{
    Brep, CoEdge, Edge, EdgeId, Face, FaceId, FaceSurface, Kernel, Loop, LoopId, Shell, ShellId,
    Solid, SolidId, TopoError, TopoRole, TopoTag, Vertex, VertexId,
};

use super::export::filter_zero_length_loop;
use super::StepImportedBody;
use crate::AlgosError;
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
            inner_loops: Vec::new(),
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
