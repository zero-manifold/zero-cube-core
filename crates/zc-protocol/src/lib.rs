//! Neutral IPC protocol types shared between `zero-cube-core` and `zero-cube-cad`.

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Current IPC wire protocol version.
pub const PROTOCOL_VERSION: &str = "0.2";

/// Request envelope sent from the CAD client to `zc-server`.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
pub struct Request {
    /// Client-assigned correlation identifier.
    pub id: u64,
    /// Command to execute in the geometry core.
    pub command: Command,
}

/// 2D sketch constraint specification for IPC (`v0.2`).
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SketchConstraintSpec {
    /// Fix a 2D point at `(x, y)`.
    FixedPoint { point: usize, x: f64, y: f64 },
    /// Force a 2D line horizontal.
    Horizontal { line: usize },
    /// Force a 2D line vertical.
    Vertical { line: usize },
    /// Constrain Euclidean distance between two points.
    Distance { p1: usize, p2: usize, value: f64 },
    /// Constrain two lines to equal length.
    EqualLength { l1: usize, l2: usize },
    /// Make two 2D points coincident.
    Coincident { p1: usize, p2: usize },
    /// Force two 2D lines parallel.
    Parallel { l1: usize, l2: usize },
    /// Force two 2D lines perpendicular.
    Perpendicular { l1: usize, l2: usize },
    /// Constrain angle between two lines in radians.
    Angle { l1: usize, l2: usize, radians: f64 },
    /// Constrain horizontal offset `p2.x - p1.x = value`.
    DistanceX { p1: usize, p2: usize, value: f64 },
    /// Constrain vertical offset `p2.y - p1.y = value`.
    DistanceY { p1: usize, p2: usize, value: f64 },
    /// Constrain a point to lie on a line.
    PointOnLine { point: usize, line: usize },
    /// Constrain `p1` and `p2` symmetric about `center`.
    SymmetricPoints { p1: usize, p2: usize, center: usize },
}

/// Supported B-Rep boolean operations over IPC (`v0.2`).
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum BooleanOpKind {
    /// Solid union (`A ∪ B`).
    Union,
    /// Solid difference (`A \ B`).
    Cut,
    /// Solid intersection (`A ∩ B`).
    Intersect,
}

/// Axis-aligned box operand for IPC boolean commands (`v0.2`).
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq)]
pub struct BoxOperand {
    /// Minimum corner `[x, y, z]`.
    pub origin: [f64; 3],
    /// Positive dimensions `[width, height, depth]`.
    pub size: [f64; 3],
}

/// Commands supported by the geometry core over IPC.
#[derive(Debug, Clone, Serialize, Deserialize, PartialEq)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum Command {
    /// Health and protocol handshake check.
    Ping,
    /// Creates an axis-aligned box centered at the origin and returns its tessellation.
    CreateBox {
        /// Extent along X (must be finite and > tolerance).
        width: f64,
        /// Extent along Y (must be finite and > tolerance).
        height: f64,
        /// Extent along Z (must be finite and > tolerance).
        depth: f64,
    },
    /// Creates a cylinder along Z centered at the origin and returns its tessellation.
    CreateCylinder {
        /// Cylinder radius (must be finite and > tolerance).
        radius: f64,
        /// Cylinder height along Z (must be finite and > tolerance).
        height: f64,
        /// Angular tessellation segments.
        segments: u32,
    },
    /// Creates a sphere centered at the origin and returns its tessellation.
    CreateSphere {
        /// Sphere radius (must be finite and > tolerance).
        radius: f64,
        /// Latitude rings.
        rings: u32,
        /// Longitude sectors.
        sectors: u32,
    },
    /// Creates a cone or frustum along Z centered at the origin and returns its tessellation.
    CreateCone {
        /// Radius at `z = -height / 2` (`>= 0`).
        bottom_radius: f64,
        /// Radius at `z = +height / 2` (`>= 0`).
        top_radius: f64,
        /// Cone height along Z (must be finite and > tolerance).
        height: f64,
        /// Angular tessellation segments.
        segments: u32,
    },
    /// Extrudes a closed 2D polygon loop `[ [x, y], ... ]` along Z.
    ExtrudeProfile {
        /// Closed 2D polygon vertices.
        points: Vec<[f64; 2]>,
        /// Extrusion distance (`> tolerance`).
        distance: f64,
        /// Extrude symmetrically about `z = 0`.
        symmetric: bool,
    },
    /// Revolves a closed 2D polygon loop around the X (`axis = "x"`) or Y (`axis = "y"`) axis.
    RevolveProfile {
        /// Closed 2D polygon vertices.
        points: Vec<[f64; 2]>,
        /// `"x"` or `"y"`.
        axis: String,
        /// Sweep angle in radians.
        angle_radians: f64,
        /// Angular segments.
        segments: u32,
    },
    /// Solves a 2D constrained sketch (`v0.2`).
    SolveSketch {
        /// Initial 2D point coordinates `[x, y]`.
        points: Vec<[f64; 2]>,
        /// Line segments `[p_start, p_end]` indexing into `points`.
        lines: Vec<[usize; 2]>,
        /// Geometric and dimensional constraints.
        constraints: Vec<SketchConstraintSpec>,
        /// Maximum solver iterations.
        max_iters: u32,
        /// Residual convergence tolerance.
        tol: f64,
    },
    /// Executes a B-Rep boolean operation between two boxes (`v0.2`).
    BooleanBoxes {
        /// Boolean operation kind.
        op: BooleanOpKind,
        /// Subject box operand.
        a: BoxOperand,
        /// Tool box operand.
        b: BoxOperand,
    },
    /// Applies a planar chamfer to selected edges of a box (`Ciclo 3 #1`).
    ChamferBox {
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// Edge indices (`0..11`) to chamfer.
        edge_indices: Vec<usize>,
        /// Setback distance.
        distance: f64,
        /// Angle in degrees (`45.0` for equal chamfer).
        angle_deg: f64,
    },
    /// Applies a constant-radius fillet to selected edges of a box (`Ciclo 3 #2`).
    FilletBox {
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// Edge indices (`0..11`) to fillet.
        edge_indices: Vec<usize>,
        /// Blend radius.
        radius: f64,
        /// Angular arc segments.
        segments: u32,
    },
    /// Hollows a box inward by `thickness`, opening `open_face_indices` (`Ciclo 3 #3`).
    ShellBox {
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// Face indices (`0..5`) to open.
        open_face_indices: Vec<usize>,
        /// Positive wall thickness.
        thickness: f64,
    },
    /// Generates a linear or circular pattern of a box accelerated by `Depsgraph` (`Ciclo 3 #3`).
    PatternBox {
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// `true` for circular pattern around Z; `false` for 1D/2D linear pattern.
        circular: bool,
        /// Primary instance count (or total count if circular).
        count1: u32,
        /// Spacing along X (linear) or radial X offset from origin (circular).
        spacing1: f64,
        /// Secondary instance count along Y (linear only).
        count2: u32,
        /// Spacing along Y (linear only).
        spacing2: f64,
        /// Total sweep angle in degrees (circular only).
        total_angle_deg: f64,
    },
    /// Exports a box solid to ISO 10303-21 (STEP AP242) text (`Ciclo 3 #4`).
    ExportStep {
        /// Product name in the STEP assembly.
        name: String,
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// Optional material designation.
        material: Option<String>,
        /// Optional material density in `kg/m^3`.
        density_kg_m3: Option<f64>,
        /// Rigid placement offset `[x, y, z]` in mm.
        placement: [f64; 3],
    },
    /// Imports ISO 10303-21 STEP text and returns the tessellated solid mesh (`Ciclo 3 #4`).
    ImportStep {
        /// Raw ISO 10303-21 STEP payload.
        step_text: String,
    },
    /// Exports a box solid as watertight STL (ASCII) or 3MF XML (`Ciclo 3 #5`).
    ExportMesh {
        /// Solid name.
        name: String,
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// `"stl"` or `"3mf"`.
        format: String,
    },
    /// Generates a field-modulated variable lattice of boxes (`Ciclo 3 #6`).
    FieldPatternBox {
        /// Base cell box width along X.
        width: f64,
        /// Base cell box height along Y.
        height: f64,
        /// Base cell box depth along Z.
        depth: f64,
        /// Grid counts `[nx, ny, nz]`.
        counts: [u32; 3],
        /// Grid pitch `[sx, sy, sz]` in mm.
        spacing: [f64; 3],
        /// Field kind: `"radial"`, `"linear"`, or `"gyroid"`.
        field_kind: String,
        /// Minimum instance scale.
        min_scale: f64,
        /// Maximum instance scale.
        max_scale: f64,
        /// Field culling threshold.
        threshold: f64,
    },
    /// Projects a box solid onto an orthographic 2D view with HLR (`Ciclo 3 #7`).
    ProjectHlrBox {
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// View preset: `"front"`, `"top"`, `"right"`, or `"iso"`.
        view: String,
    },
    /// Checks 3D printability (watertightness, min wall, overhangs) (`Ciclo 3 #10`).
    CheckPrintabilityBox {
        /// Box width along X.
        width: f64,
        /// Box height along Y.
        height: f64,
        /// Box depth along Z.
        depth: f64,
        /// Minimum allowed wall/dimension in mm.
        min_wall_mm: f64,
    },
    /// Creates a closed toroidal solid centered at the origin and returns its tessellation.
    CreateTorus {
        /// Major radius (center of torus to center of tube).
        major_radius: f64,
        /// Minor radius (tube radius).
        minor_radius: f64,
        /// Tube poloidal rings.
        rings: u32,
        /// Toroidal sectors.
        sectors: u32,
    },
    /// Creates an open B-Spline surface patch and returns its tessellation.
    #[serde(rename = "create_bspline_patch")]
    CreateBSplinePatch {
        /// Polynomial degree in `u`.
        degree_u: usize,
        /// Polynomial degree in `v`.
        degree_v: usize,
        /// Knot vector in `u`.
        knots_u: Vec<f64>,
        /// Knot vector in `v`.
        knots_v: Vec<f64>,
        /// Control point grid `[u_idx][v_idx]` of `[x, y, z]`.
        control_points: Vec<Vec<[f64; 3]>>,
        /// Tessellation grid subdivisions in `u`.
        u_samples: u32,
        /// Tessellation grid subdivisions in `v`.
        v_samples: u32,
    },
    /// Executes a headless sequence of parametric CAD steps.
    RunCadScript {
        /// JSON array of `zc_algos::CadStep` operations.
        script_json: String,
    },
    /// Intersects two analytical surfaces (`Cylinder` vs `Sphere` or `Plane`) via SSI marching (`K02`).
    IntersectSurfaces {
        /// Primary cylinder radius (`> 0`).
        radius_a: f64,
        /// Secondary sphere radius (`<= 0` uses horizontal plane at `z_offset`).
        radius_b: f64,
        /// Plane Z offset when `radius_b <= 0`.
        z_offset: f64,
        /// Marching step size.
        step_size: f64,
    },
    /// Chamfers edges on the active B-Rep solid in session (`Extrude -> Chamfer` chain).
    ChamferActive {
        /// Edge indices on the active solid.
        edge_indices: Vec<usize>,
        /// Chamfer distance (`> tolerance`).
        distance: f64,
        /// Chamfer angle in degrees (`45.0` = equal distance).
        angle_deg: f64,
    },
    /// Fillets edges on the active B-Rep solid in session (`Extrude -> Fillet` chain).
    FilletActive {
        /// Edge indices on the active solid.
        edge_indices: Vec<usize>,
        /// Fillet radius (`> tolerance`).
        radius: f64,
        /// Arc tessellation segments.
        segments: u32,
    },
    /// Shells the active B-Rep solid in session (`Extrude -> Shell` chain).
    ShellActive {
        /// Face indices to leave open.
        open_face_indices: Vec<usize>,
        /// Wall thickness (`> tolerance`).
        thickness: f64,
    },
    /// Executes a 2D sketch transform/pattern (`"offset"`, `"mirror"`, `"linear_pattern"`, `"circular_pattern"`).
    SketchOp2D {
        /// Operation kind.
        op: String,
        /// Input 2D segments `[x0, y0, x1, y1]`.
        segments: Vec<[f64; 4]>,
        /// Scalar parameter (offset distance or total angle radians).
        param: f64,
        /// Vector parameter (`[dx, dy]` or axis origin `[ox, oy]`).
        vec_a: [f64; 2],
        /// Secondary vector parameter (mirror axis dir `[ux, uy]` or pattern center).
        vec_b: [f64; 2],
        /// Pattern instance count.
        count: usize,
    },
}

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
    /// ISO 10303-21 STEP text payload (`Ciclo 3 #4`).
    StepText {
        /// Complete STEP AP242 file text.
        step_text: String,
    },
    /// Watertight STL/3MF export payload (`Ciclo 3 #5`).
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
    /// Orthographic 2D HLR projection segments (`Ciclo 3 #7`).
    HlrProjection {
        /// View preset name.
        view: String,
        /// Visible 2D line segments `[x0, y0, x1, y1]`.
        visible: Vec<[f64; 4]>,
        /// Hidden 2D line segments `[x0, y0, x1, y1]`.
        hidden: Vec<[f64; 4]>,
    },
    /// Printability / DFM check summary (`Ciclo 3 #10`).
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
    /// Surface-surface intersection curves (`K02`).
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
