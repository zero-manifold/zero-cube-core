//! Mesh instancing helpers for linear and circular patterns in [`crate::Depsgraph`].

use zc_protocol::{CoreError, ErrorCode, MeshData};

fn norm3(v: [f64; 3]) -> f64 {
    (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt()
}

fn normalize3(v: [f64; 3]) -> Option<[f64; 3]> {
    let n = norm3(v);
    if !n.is_finite() || n <= 1e-12 {
        None
    } else {
        Some([v[0] / n, v[1] / n, v[2] / n])
    }
}

fn append_transformed_mesh(
    out: &mut MeshData,
    base: &MeshData,
    transform_pt: impl Fn([f32; 3]) -> [f32; 3],
    transform_n: impl Fn([f32; 3]) -> [f32; 3],
) {
    let base_v = out.positions.len() as u32;
    for &p in &base.positions {
        out.positions.push(transform_pt(p));
    }
    for &n in &base.normals {
        out.normals.push(transform_n(n));
    }
    for &idx in &base.indices {
        out.indices.push(base_v + idx);
    }
    for &line_v in &base.edge_lines {
        out.edge_lines.push(transform_pt(line_v));
    }
}

pub(crate) fn build_linear_pattern_mesh(
    base: &MeshData,
    dir1: [f64; 3],
    count1: u32,
    spacing1: f64,
    dir2: Option<[f64; 3]>,
    count2: u32,
    spacing2: f64,
) -> Result<MeshData, CoreError> {
    let d1 = normalize3(dir1).ok_or_else(|| CoreError {
        code: ErrorCode::InvalidRequest,
        message: "linear pattern dir1 must be non-zero".to_string(),
    })?;
    if count1 == 0 || !spacing1.is_finite() {
        return Err(CoreError {
            code: ErrorCode::InvalidRequest,
            message: "linear pattern count1 >= 1 and finite spacing1 required".to_string(),
        });
    }
    let (d2, c2, s2) = match dir2 {
        Some(v2) => {
            let n2 = normalize3(v2).ok_or_else(|| CoreError {
                code: ErrorCode::InvalidRequest,
                message: "linear pattern dir2 must be non-zero".to_string(),
            })?;
            if count2 == 0 || !spacing2.is_finite() {
                return Err(CoreError {
                    code: ErrorCode::InvalidRequest,
                    message: "linear pattern count2 >= 1 and finite spacing2 required".to_string(),
                });
            }
            (n2, count2, spacing2)
        }
        None => ([0.0, 0.0, 0.0], 1, 0.0),
    };

    let mut out = MeshData {
        positions: Vec::new(),
        normals: Vec::new(),
        indices: Vec::new(),
        edge_lines: Vec::new(),
    };
    for j in 0..c2 {
        for i in 0..count1 {
            let o1 = f64::from(i) * spacing1;
            let o2 = f64::from(j) * s2;
            let tx = (d1[0] * o1 + d2[0] * o2) as f32;
            let ty = (d1[1] * o1 + d2[1] * o2) as f32;
            let tz = (d1[2] * o1 + d2[2] * o2) as f32;
            append_transformed_mesh(&mut out, base, |p| [p[0] + tx, p[1] + ty, p[2] + tz], |n| n);
        }
    }
    Ok(out)
}

fn rotate_vec3_f32(v: [f32; 3], axis: [f64; 3], angle_rad: f64) -> [f32; 3] {
    let (s, c) = angle_rad.sin_cos();
    let vx = f64::from(v[0]);
    let vy = f64::from(v[1]);
    let vz = f64::from(v[2]);
    let k_dot_v = axis[0] * vx + axis[1] * vy + axis[2] * vz;
    let cx = axis[1] * vz - axis[2] * vy;
    let cy = axis[2] * vx - axis[0] * vz;
    let cz = axis[0] * vy - axis[1] * vx;
    [
        (vx * c + cx * s + axis[0] * k_dot_v * (1.0 - c)) as f32,
        (vy * c + cy * s + axis[1] * k_dot_v * (1.0 - c)) as f32,
        (vz * c + cz * s + axis[2] * k_dot_v * (1.0 - c)) as f32,
    ]
}

pub(crate) fn build_circular_pattern_mesh(
    base: &MeshData,
    origin: [f64; 3],
    axis_dir: [f64; 3],
    count: u32,
    total_angle_deg: f64,
) -> Result<MeshData, CoreError> {
    let axis = normalize3(axis_dir).ok_or_else(|| CoreError {
        code: ErrorCode::InvalidRequest,
        message: "circular pattern axis_dir must be non-zero".to_string(),
    })?;
    if count == 0 || !total_angle_deg.is_finite() {
        return Err(CoreError {
            code: ErrorCode::InvalidRequest,
            message: "circular pattern count >= 1 and finite angle required".to_string(),
        });
    }
    let full_rad = total_angle_deg.to_radians();
    let step = if (total_angle_deg.abs() - 360.0).abs() < 1e-6 || count == 1 {
        full_rad / f64::from(count)
    } else {
        full_rad / f64::from(count - 1)
    };
    let ox = origin[0] as f32;
    let oy = origin[1] as f32;
    let oz = origin[2] as f32;

    let mut out = MeshData {
        positions: Vec::new(),
        normals: Vec::new(),
        indices: Vec::new(),
        edge_lines: Vec::new(),
    };
    for i in 0..count {
        let angle = f64::from(i) * step;
        append_transformed_mesh(
            &mut out,
            base,
            |p| {
                let rel = [p[0] - ox, p[1] - oy, p[2] - oz];
                let rot = rotate_vec3_f32(rel, axis, angle);
                [ox + rot[0], oy + rot[1], oz + rot[2]]
            },
            |n| rotate_vec3_f32(n, axis, angle),
        );
    }
    Ok(out)
}
