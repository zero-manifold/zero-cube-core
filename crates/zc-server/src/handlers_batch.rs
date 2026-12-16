use zc_algos::{
    analyze_draft_and_overhang, build_frame_member, compute_mesh_mass_props, compute_sheet_unfold,
    create_base_flange, drill_hole_in_solid, export_hlr_to_dxf, generate_contour_gcode,
    project_solid_hlr, FrameSection, HlrView, HoleKind, HoleSpec, SheetBendParams,
};
use zc_eval::{evaluate_box, tessellate_solid};
use zc_protocol::{Command, CorePayload, ErrorCode, Response};
use zc_topo::{Brep, Kernel};

use crate::active_session;

pub(crate) fn try_handle(req_id: u64, cmd: Command) -> Result<Response, Command> {
    match cmd {
        Command::MeasureSolid { density_g_cm3 } => Ok(handle_measure(req_id, density_g_cm3)),
        Command::DrillHole {
            diameter,
            depth,
            center_xy,
            head_dia,
            head_depth,
        } => Ok(handle_drill_hole(
            req_id, diameter, depth, center_xy, head_dia, head_depth,
        )),
        Command::SheetUnfold {
            leg_a,
            leg_b,
            thickness,
            inner_radius,
            bend_angle_deg,
            k_factor,
        } => Ok(handle_sheet_unfold(
            req_id,
            leg_a,
            leg_b,
            thickness,
            inner_radius,
            bend_angle_deg,
            k_factor,
        )),
        Command::BuildFrame {
            section_kind,
            size,
            wall,
            length_mm,
        } => Ok(handle_build_frame(
            req_id,
            &section_kind,
            size,
            wall,
            length_mm,
        )),
        Command::AnalyzeDraft { min_draft_deg } => Ok(handle_analyze_draft(req_id, min_draft_deg)),
        Command::GenerateGcode {
            profile_points,
            total_depth,
            step_down,
            feed_mm_min,
        } => Ok(Response::ok(
            req_id,
            CorePayload::TextOutput {
                format: "gcode".to_string(),
                content: generate_contour_gcode(
                    &profile_points,
                    5.0,
                    total_depth,
                    step_down,
                    feed_mm_min,
                ),
            },
        )),
        Command::ExportDxf {
            width,
            height,
            depth,
            view,
        } => Ok(handle_export_dxf(req_id, width, height, depth, &view)),
        Command::SliceBrep {
            layer_height_mm,
            nozzle_dia_mm,
            wall_count,
        } => Ok(handle_slice_brep(
            req_id,
            layer_height_mm,
            nozzle_dia_mm,
            wall_count,
        )),
        other => Err(other),
    }
}

fn handle_slice_brep(
    req_id: u64,
    layer_height_mm: f64,
    nozzle_dia_mm: f64,
    wall_count: u8,
) -> Response {
    let mesh = match active_or_default_mesh() {
        Ok(m) => m,
        Err(mut r) => {
            r.id = req_id;
            return r;
        }
    };
    let profile = zc_am::PrintProfile {
        layer_height_mm,
        nozzle_dia_mm,
        wall_count,
        first_layer_mm: layer_height_mm,
    };
    match zc_am::slice_mesh_z(&mesh, profile) {
        Ok(res) => Response::ok(
            req_id,
            CorePayload::AmSliceSummary {
                total_layers: res.total_layers,
                total_arcs: res.total_arcs,
                z_min: res.z_min,
                z_max: res.z_max,
            },
        ),
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

fn active_or_default_mesh() -> Result<zc_protocol::MeshData, Response> {
    if let Some(Ok(mesh)) = active_session::tessellate_active() {
        return Ok(mesh);
    }
    evaluate_box(20.0, 20.0, 10.0).map_err(|e| Response::err(0, e.code, e.message))
}

fn handle_measure(req_id: u64, density_g_cm3: f64) -> Response {
    let mesh = match active_or_default_mesh() {
        Ok(m) => m,
        Err(mut r) => {
            r.id = req_id;
            return r;
        }
    };
    let props = compute_mesh_mass_props(&mesh.positions, &mesh.indices, density_g_cm3);
    Response::ok(
        req_id,
        CorePayload::MassProps {
            volume_mm3: props.volume_mm3,
            surface_area_mm2: props.surface_area_mm2,
            mass_g: props.mass_g,
            centroid_mm: props.centroid_mm,
        },
    )
}

fn handle_drill_hole(
    req_id: u64,
    diameter: f64,
    depth: f64,
    center_xy: [f64; 2],
    head_dia: Option<f64>,
    head_depth: Option<f64>,
) -> Response {
    let kind = match (head_dia, head_depth) {
        (Some(hd), Some(hdep)) => HoleKind::Counterbore {
            head_dia: hd,
            head_depth: hdep,
        },
        _ => HoleKind::Simple,
    };
    let spec = HoleSpec {
        kind,
        diameter,
        depth,
        center_xy,
    };
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(&kernel, 1, 30.0, 30.0, depth.max(10.0)) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    match drill_hole_in_solid(&mut brep, &kernel, 2, box_id, depth.max(10.0), spec) {
        Ok(sid) => match tessellate_solid(&brep, sid) {
            Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
            Err(e) => Response::err(req_id, e.code, e.message),
        },
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

fn handle_sheet_unfold(
    req_id: u64,
    leg_a: f64,
    leg_b: f64,
    thickness: f64,
    inner_radius: f64,
    bend_angle_deg: f64,
    k_factor: f64,
) -> Response {
    let rep = match compute_sheet_unfold(
        leg_a,
        leg_b,
        SheetBendParams {
            thickness,
            inner_radius,
            bend_angle_deg,
            k_factor,
        },
    ) {
        Ok(r) => r,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    match create_base_flange(
        &mut brep,
        &kernel,
        1,
        leg_a.max(10.0),
        rep.flat_length_mm.max(10.0),
        thickness,
    ) {
        Ok(sid) => match tessellate_solid(&brep, sid) {
            Ok(mesh) => Response::ok(
                req_id,
                CorePayload::SheetUnfold {
                    bend_allowance_mm: rep.bend_allowance_mm,
                    bend_deduction_mm: rep.bend_deduction_mm,
                    flat_length_mm: rep.flat_length_mm,
                    mesh: Box::new(mesh),
                },
            ),
            Err(e) => Response::err(req_id, e.code, e.message),
        },
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

fn handle_build_frame(
    req_id: u64,
    section_kind: &str,
    size: f64,
    wall: f64,
    length_mm: f64,
) -> Response {
    let sec = match section_kind {
        "channel_c" => FrameSection::ChannelC {
            height: size,
            width: size * 0.6,
            thickness: wall,
        },
        "i_beam" => FrameSection::IBeam {
            height: size,
            width: size * 0.7,
            thickness: wall,
        },
        _ => FrameSection::SquareTube { size, wall },
    };
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    match build_frame_member(&mut brep, &kernel, 1, sec, length_mm) {
        Ok(sid) => match tessellate_solid(&brep, sid) {
            Ok(mesh) => Response::ok(req_id, CorePayload::Mesh(mesh)),
            Err(e) => Response::err(req_id, e.code, e.message),
        },
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}

fn handle_analyze_draft(req_id: u64, min_draft_deg: f64) -> Response {
    let mesh = match active_or_default_mesh() {
        Ok(m) => m,
        Err(mut r) => {
            r.id = req_id;
            return r;
        }
    };
    let r = analyze_draft_and_overhang(&mesh.normals, [0.0, 0.0, 1.0], min_draft_deg);
    Response::ok(
        req_id,
        CorePayload::DraftReport {
            positive_tris: r.positive_draft_tris,
            marginal_tris: r.vertical_or_marginal_tris,
            undercut_tris: r.undercut_or_overhang_tris,
        },
    )
}

fn handle_export_dxf(req_id: u64, width: f64, height: f64, depth: f64, view: &str) -> Response {
    let mut brep = Brep::new();
    let kernel = Kernel::default();
    let box_id = match brep.make_box(&kernel, 1, width, height, depth) {
        Ok(id) => id,
        Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    };
    let hlr_view = match view {
        "top" => HlrView::top(),
        "right" => HlrView::right(),
        "iso" => match HlrView::isometric() {
            Ok(v) => v,
            Err(e) => return Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
        },
        _ => HlrView::front(),
    };
    match project_solid_hlr(&brep, &kernel, box_id, &hlr_view) {
        Ok(d) => Response::ok(
            req_id,
            CorePayload::TextOutput {
                format: "dxf".to_string(),
                content: export_hlr_to_dxf(&d),
            },
        ),
        Err(e) => Response::err(req_id, ErrorCode::InvalidGeometry, e.to_string()),
    }
}
