//! Response, payload, and structured error types for `zc-protocol`.

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Response envelope returned by `zc-server`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Response {
    /// Correlation identifier matching the originating `Request`.
    pub id: u64,
    /// Execution outcome.
    pub outcome: Outcome,
}

/// Outcome of a core command.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "status", rename_all = "snake_case")]
pub enum Outcome {
    /// Successful execution payload.
    Ok {
        /// Returned payload.
        payload: CorePayload,
    },
    /// Domain or protocol error.
    Err {
        /// Structured error details.
        error: CoreError,
    },
}

/// Data returned on successful command execution.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum CorePayload {
    /// Handshake response.
    Pong {
        /// Wire protocol version supported by the server.
        protocol_version: String,
        /// Semantic version of `zero-cube-core`.
        core_version: String,
    },
    /// Tessellated triangle + edge mesh ready for GPU upload.
    Mesh(MeshData),
    /// Solved 2D sketch coordinates and DOF status (`v0.2`).
    SketchSolved {
        /// Solved 2D point coordinates.
        points: Vec<[f64; 2]>,
        /// Remaining degrees of freedom.
        dof: usize,
        /// Whether residual converged within tolerance.
        converged: bool,
        /// Maximum constraint residual.
        max_residual: f64,
    },
    /// Boolean result mesh (optional if empty, e.g. `A \ A`) (`v0.2`).
    BooleanMesh {
        /// Resulting solid mesh, if non-empty.
        mesh: Option<MeshData>,
        /// Number of contact points detected.
        contact_points: usize,
        /// Number of SSI intersection segments detected.
        contact_segments: usize,
    },
    /// ISO 10303-21 STEP text payload.
    StepText {
        /// Complete STEP AP242 file text.
        step_text: String,
    },
    /// Watertight STL/3MF export payload.
    ExportedMesh {
        /// Format (`"stl"` or `"3mf"`).
        format: String,
        /// UTF-8 payload (ASCII STL or 3MF XML).
        content: String,
        /// Whether the exported mesh passed watertightness (`boundary_edges == 0`).
        watertight: bool,
        /// Number of sliver triangles removed during repair.
        slivers_removed: usize,
    },
    /// Orthographic 2D HLR projection segments.
    HlrProjection {
        /// View preset name.
        view: String,
        /// Visible 2D line segments `[x0, y0, x1, y1]`.
        visible: Vec<[f64; 4]>,
        /// Hidden 2D line segments `[x0, y0, x1, y1]`.
        hidden: Vec<[f64; 4]>,
    },
    /// Printability / DFM check summary.
    Printability {
        /// Whether the solid is printable without warnings.
        printable: bool,
        /// Whether the mesh is watertight.
        watertight: bool,
        /// Minimum dimension in mm.
        min_dim_mm: f64,
        /// Overhang faces exceeding threshold.
        overhang_faces: usize,
        /// DFM warnings.
        warnings: Vec<String>,
    },
    /// Summary of a headless parametric CAD script run.
    CadReport {
        /// Number of modeling steps executed.
        steps_executed: usize,
        /// Net solid volume in `mm^3`.
        volume_mm3: f64,
        /// Computed mass in grams (`g`).
        mass_g: f64,
        /// Number of construction center points captured.
        construction_points: usize,
        /// Generated STEP AP242 byte length.
        step_bytes: usize,
        /// Paths of STEP/STL files written during the script run.
        #[serde(default)]
        exported_files: Vec<String>,
    },
    /// Surface-surface intersection curves.
    SsiCurves {
        /// Polylines of 3D intersection points.
        curves: Vec<Vec<[f64; 3]>>,
        /// Maximum 3D Newton-Raphson residual.
        max_residual: f64,
    },
    /// Transformed/patterned 2D sketch segments (`[x0, y0, x1, y1]`).
    SketchSegments {
        /// Output 2D segments.
        segments: Vec<[f64; 4]>,
    },
    /// Exact solid mass, surface area, and centroid properties.
    MassProps {
        /// Volume in `mm^3`.
        volume_mm3: f64,
        /// Surface area in `mm^2`.
        surface_area_mm2: f64,
        /// Mass in grams.
        mass_g: f64,
        /// Centroid `[x, y, z]` in mm.
        centroid_mm: [f64; 3],
    },
    /// Sheet-metal unfold report and base flange mesh.
    SheetUnfold {
        /// Bend allowance in mm.
        bend_allowance_mm: f64,
        /// Bend deduction in mm.
        bend_deduction_mm: f64,
        /// Developed flat length in mm.
        flat_length_mm: f64,
        /// Base flange mesh.
        mesh: Box<MeshData>,
    },
    /// Mold draft and overhang triangle counts.
    DraftReport {
        /// Triangles with positive draft.
        positive_tris: usize,
        /// Vertical or marginal triangles.
        marginal_tris: usize,
        /// Undercut or overhang triangles.
        undercut_tris: usize,
    },
    /// Generic text payload (`"dxf"`, `"svg"`, `"gcode"`).
    TextOutput {
        /// Format identifier.
        format: String,
        /// Generated ASCII/UTF-8 text.
        content: String,
    },
    /// Direct B-Rep Z-plane slicing summary for additive manufacturing.
    AmSliceSummary {
        /// Number of sliced layers.
        total_layers: usize,
        /// Detected G2/G3 circular arc segments across all layers.
        total_arcs: usize,
        /// Minimum Z bound in mm.
        z_min: f64,
        /// Maximum Z bound in mm.
        z_max: f64,
    },
}

/// GPU-ready triangle mesh and B-Rep silhouette/crease edge segments.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct MeshData {
    /// Vertex positions in 3D space.
    pub positions: Vec<[f32; 3]>,
    /// Per-vertex normals matching `positions`.
    pub normals: Vec<[f32; 3]>,
    /// Triangle indices (counter-clockwise).
    pub indices: Vec<u32>,
    /// Line-list pairs `[start, end, ...]` for crisp B-Rep edge rendering.
    pub edge_lines: Vec<[f32; 3]>,
}

/// Machine-readable error categories returned across IPC.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ErrorCode {
    /// Malformed request or unsupported command.
    InvalidRequest,
    /// Invalid geometric dimensions or topology input.
    InvalidGeometry,
    /// Internal kernel failure.
    KernelError,
}

/// Structured error returned by `zc-server`.
#[derive(Debug, Clone, Error, Serialize, Deserialize, PartialEq, Eq)]
#[error("{message}")]
pub struct CoreError {
    /// Error category.
    pub code: ErrorCode,
    /// Human-readable diagnostic message.
    pub message: String,
}

impl Response {
    /// Constructs a success response.
    pub fn ok(id: u64, payload: CorePayload) -> Self {
        Self {
            id,
            outcome: Outcome::Ok { payload },
        }
    }

    /// Constructs an error response.
    pub fn err(id: u64, code: ErrorCode, message: impl Into<String>) -> Self {
        Self {
            id,
            outcome: Outcome::Err {
                error: CoreError {
                    code,
                    message: message.into(),
                },
            },
        }
    }
}
