//! Model Context Protocol (MCP) JSON-RPC 2.0 server exposing `zc-protocol` and printability checks (`Ciclo 3 #10`).

use serde::Deserialize;
use serde_json::{json, Value};
use zc_algos::{
    chamfer_solid_edges, check_solid_printability, export_solid_stl_watertight, export_step,
    fillet_solid_edges, shell_solid, ChamferParams, FilletParams, ShellParams, StepExportItem,
    StlFormat,
};
use zc_eval::evaluate_box;
use zc_topo::{Brep, Kernel};

/// Supported MCP JSON-RPC protocol revision.
pub const MCP_PROTOCOL_VERSION: &str = "2024-11-05";

#[derive(Debug, Deserialize)]
struct JsonRpcRequest {
    #[serde(default)]
    id: Option<Value>,
    method: String,
    #[serde(default)]
    params: Value,
}

/// Processes a single JSON-RPC 2.0 MCP line and returns an optional serialized response.
#[must_use]
pub fn handle_mcp_line(line: &str) -> Option<String> {
    let trimmed = line.trim();
    if trimmed.is_empty() {
        return None;
    }
    let req: JsonRpcRequest = match serde_json::from_str(trimmed) {
        Ok(r) => r,
        Err(err) => {
            return Some(
                json!({
                    "jsonrpc": "2.0",
                    "id": Value::Null,
                    "error": { "code": -32700, "message": format!("parse error: {err}") }
                })
                .to_string(),
            );
        }
    };

    let id = req.id.clone()?;
    let resp = match req.method.as_str() {
        "initialize" => json!({
            "jsonrpc": "2.0",
            "id": id,
            "result": {
                "protocolVersion": MCP_PROTOCOL_VERSION,
                "capabilities": { "tools": {} },
                "serverInfo": {
                    "name": "zc-mcp",
                    "version": env!("CARGO_PKG_VERSION")
                }
            }
        }),
        "tools/list" => json!({
            "jsonrpc": "2.0",
            "id": id,
            "result": { "tools": tool_definitions() }
        }),
        "tools/call" => {
            let name = req
                .params
                .get("name")
                .and_then(Value::as_str)
                .unwrap_or_default();
            let args = req
                .params
                .get("arguments")
                .cloned()
                .unwrap_or_else(|| json!({}));
            let (payload, is_error) = execute_tool(name, &args);
            json!({
                "jsonrpc": "2.0",
                "id": id,
                "result": {
                    "content": [{ "type": "text", "text": payload.to_string() }],
                    "isError": is_error
                }
            })
        }
        other => json!({
            "jsonrpc": "2.0",
            "id": id,
            "error": { "code": -32601, "message": format!("method not found: {other}") }
        }),
    };
    Some(resp.to_string())
}

/// Returns the JSON Schema definitions of all `zc-protocol` MCP tools.
#[must_use]
pub fn tool_definitions() -> Vec<Value> {
    vec![
        json!({
            "name": "create_box",
            "description": "Create and tessellate a parametric box solid via zc-protocol.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" }
                },
                "required": ["width", "height", "depth"]
            }
        }),
        json!({
            "name": "chamfer_box",
            "description": "Apply a planar chamfer to edges of a box.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" },
                    "distance": { "type": "number" }
                },
                "required": ["width", "height", "depth", "distance"]
            }
        }),
        json!({
            "name": "fillet_box",
            "description": "Apply a constant-radius fillet to edges of a box.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" },
                    "radius": { "type": "number" }
                },
                "required": ["width", "height", "depth", "radius"]
            }
        }),
        json!({
            "name": "shell_box",
            "description": "Hollow a box inward by wall thickness, opening top face.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" },
                    "thickness": { "type": "number" }
                },
                "required": ["width", "height", "depth", "thickness"]
            }
        }),
        json!({
            "name": "export_step",
            "description": "Export a box solid to ISO 10303-21 STEP AP242 text.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "name": { "type": "string" },
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" }
                },
                "required": ["width", "height", "depth"]
            }
        }),
        json!({
            "name": "export_stl_watertight",
            "description": "Export a watertight ASCII STL after sliver repair.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" }
                },
                "required": ["width", "height", "depth"]
            }
        }),
        json!({
            "name": "check_printability",
            "description": "Check 3D printability: watertightness, minimum wall thickness, and overhangs.",
            "inputSchema": {
                "type": "object",
                "properties": {
                    "width": { "type": "number" },
                    "height": { "type": "number" },
                    "depth": { "type": "number" },
                    "min_wall_mm": { "type": "number" }
                },
                "required": ["width", "height", "depth"]
            }
        }),
    ]
}

fn arg_f64(args: &Value, key: &str, default: f64) -> f64 {
    args.get(key).and_then(Value::as_f64).unwrap_or(default)
}

fn execute_tool(name: &str, args: &Value) -> (Value, bool) {
    let w = arg_f64(args, "width", 10.0);
    let h = arg_f64(args, "height", 10.0);
    let d = arg_f64(args, "depth", 10.0);

    match name {
        "create_box" => match evaluate_box(w, h, d) {
            Ok(mesh) => (
                json!({ "vertices": mesh.positions.len(), "triangles": mesh.indices.len() / 3 }),
                false,
            ),
            Err(err) => (json!({ "error": err.message }), true),
        },
        "chamfer_box" => {
            let dist = arg_f64(args, "distance", 1.0);
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match brep
                .make_box(&kernel, 1, w, h, d)
                .map_err(zc_algos::AlgosError::from)
                .and_then(|sid| {
                    chamfer_solid_edges(
                        &mut brep,
                        &kernel,
                        2,
                        sid,
                        &[0],
                        ChamferParams::Equal { distance: dist },
                    )
                }) {
                Ok(_) => (json!({ "ok": true, "operation": "chamfer" }), false),
                Err(err) => (json!({ "error": err.to_string() }), true),
            }
        }
        "fillet_box" => {
            let radius = arg_f64(args, "radius", 1.0);
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match brep
                .make_box(&kernel, 1, w, h, d)
                .map_err(zc_algos::AlgosError::from)
                .and_then(|sid| {
                    fillet_solid_edges(
                        &mut brep,
                        &kernel,
                        2,
                        sid,
                        &[0],
                        FilletParams {
                            radius,
                            segments: 8,
                        },
                    )
                }) {
                Ok(_) => (json!({ "ok": true, "operation": "fillet" }), false),
                Err(err) => (json!({ "error": err.to_string() }), true),
            }
        }
        "shell_box" => {
            let thickness = arg_f64(args, "thickness", 1.5);
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match brep
                .make_box(&kernel, 1, w, h, d)
                .map_err(zc_algos::AlgosError::from)
                .and_then(|sid| {
                    shell_solid(
                        &mut brep,
                        &kernel,
                        2,
                        sid,
                        &ShellParams {
                            thickness,
                            open_face_indices: vec![1],
                        },
                    )
                }) {
                Ok(_) => (json!({ "ok": true, "operation": "shell" }), false),
                Err(err) => (json!({ "error": err.to_string() }), true),
            }
        }
        "export_step" => {
            let part_name = args
                .get("name")
                .and_then(Value::as_str)
                .unwrap_or("Part1")
                .to_string();
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match brep.make_box(&kernel, 1, w, h, d) {
                Ok(sid) => match export_step(
                    &brep,
                    &kernel,
                    &[StepExportItem {
                        name: part_name,
                        solid_id: sid,
                        material: None,
                        density_kg_m3: None,
                        placement: [0.0, 0.0, 0.0],
                    }],
                ) {
                    Ok(step_text) => (
                        json!({ "step_bytes": step_text.len(), "step_text": step_text }),
                        false,
                    ),
                    Err(err) => (json!({ "error": err.to_string() }), true),
                },
                Err(err) => (json!({ "error": err.to_string() }), true),
            }
        }
        "export_stl_watertight" => {
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match brep.make_box(&kernel, 1, w, h, d) {
                Ok(sid) => {
                    match export_solid_stl_watertight(
                        &brep,
                        &kernel,
                        sid,
                        "Part1",
                        StlFormat::Ascii,
                    ) {
                        Ok((bytes, rep)) => (
                            json!({
                                "stl_bytes": bytes.len(),
                                "watertight": rep.is_watertight,
                                "volume": rep.volume
                            }),
                            false,
                        ),
                        Err(err) => (json!({ "error": err.to_string() }), true),
                    }
                }
                Err(err) => (json!({ "error": err.to_string() }), true),
            }
        }
        "check_printability" => {
            let min_wall = arg_f64(args, "min_wall_mm", 0.8);
            let mut brep = Brep::new();
            let kernel = Kernel::default();
            match brep.make_box(&kernel, 1, w, h, d) {
                Ok(sid) => match check_solid_printability(&brep, &kernel, sid, min_wall, 45.0) {
                    Ok(rep) => (
                        json!({
                            "printable": rep.printable,
                            "watertight": rep.watertight,
                            "min_dim_mm": rep.min_dim_mm,
                            "overhang_faces": rep.overhang_faces,
                            "warnings": rep.warnings
                        }),
                        false,
                    ),
                    Err(err) => (json!({ "error": err.to_string() }), true),
                },
                Err(err) => (json!({ "error": err.to_string() }), true),
            }
        }
        unknown => (json!({ "error": format!("unknown tool: {unknown}") }), true),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mcp_initialize_and_tools_list_expose_zc_protocol_tools() {
        let init = handle_mcp_line(r#"{"jsonrpc":"2.0","id":1,"method":"initialize","params":{}}"#);
        assert!(init.is_some());
        if let Some(txt) = init {
            assert!(txt.contains("zc-mcp"));
            assert!(txt.contains(MCP_PROTOCOL_VERSION));
        }

        let list = handle_mcp_line(r#"{"jsonrpc":"2.0","id":2,"method":"tools/list"}"#);
        assert!(list.is_some());
        if let Some(txt) = list {
            assert!(txt.contains("check_printability"));
            assert!(txt.contains("export_step"));
        }
    }

    #[test]
    fn mcp_tools_call_create_box_and_check_printability() {
        let ok_call = handle_mcp_line(
            r#"{"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"check_printability","arguments":{"width":10.0,"height":10.0,"depth":10.0,"min_wall_mm":0.8}}}"#,
        );
        assert!(ok_call.is_some());
        if let Some(txt) = ok_call {
            assert!(txt.contains(r#"\"printable\":true"#));
            assert!(txt.contains(r#"\"watertight\":true"#));
        }

        let thin_call = handle_mcp_line(
            r#"{"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"check_printability","arguments":{"width":0.4,"height":10.0,"depth":10.0,"min_wall_mm":0.8}}}"#,
        );
        assert!(thin_call.is_some());
        if let Some(txt) = thin_call {
            assert!(txt.contains(r#"\"printable\":false"#));
            assert!(txt.contains("below 0.80 mm"));
        }
    }
}
