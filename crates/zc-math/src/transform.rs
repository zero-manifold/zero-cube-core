//! 4x4 affine matrices and rigid/scale 3D transforms.

use crate::{MathError, Point3, Vec3};

/// Row-major 4x4 transformation matrix in `f64`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Mat4 {
    /// Matrix rows.
    pub m: [[f64; 4]; 4],
}

impl Mat4 {
    /// Identity matrix.
    pub const IDENTITY: Self = Self {
        m: [
            [1.0, 0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0, 0.0],
            [0.0, 0.0, 0.0, 1.0],
        ],
    };

    /// Pure translation matrix.
    pub const fn translation(v: Vec3) -> Self {
        Self {
            m: [
                [1.0, 0.0, 0.0, v.x],
                [0.0, 1.0, 0.0, v.y],
                [0.0, 0.0, 1.0, v.z],
                [0.0, 0.0, 0.0, 1.0],
            ],
        }
    }

    /// Pure non-uniform scale matrix.
    pub const fn scale(sx: f64, sy: f64, sz: f64) -> Self {
        Self {
            m: [
                [sx, 0.0, 0.0, 0.0],
                [0.0, sy, 0.0, 0.0],
                [0.0, 0.0, sz, 0.0],
                [0.0, 0.0, 0.0, 1.0],
            ],
        }
    }

    /// Rotation around arbitrary unit `axis` by `angle_rad` (Rodrigues' formula).
    pub fn rotation_axis(axis: Vec3, angle_rad: f64) -> Result<Self, MathError> {
        if !angle_rad.is_finite() {
            return Err(MathError::InvalidParameter("angle_rad"));
        }
        let u = axis.normalize()?;
        let (s, c) = angle_rad.sin_cos();
        let t = 1.0 - c;
        Ok(Self {
            m: [
                [
                    t * u.x * u.x + c,
                    t * u.x * u.y - s * u.z,
                    t * u.x * u.z + s * u.y,
                    0.0,
                ],
                [
                    t * u.x * u.y + s * u.z,
                    t * u.y * u.y + c,
                    t * u.y * u.z - s * u.x,
                    0.0,
                ],
                [
                    t * u.x * u.z - s * u.y,
                    t * u.y * u.z + s * u.x,
                    t * u.z * u.z + c,
                    0.0,
                ],
                [0.0, 0.0, 0.0, 1.0],
            ],
        })
    }

    /// Transforms a 3D point (`w = 1`).
    pub fn transform_point(self, p: Point3) -> Point3 {
        Point3::new(
            self.m[0][0] * p.x + self.m[0][1] * p.y + self.m[0][2] * p.z + self.m[0][3],
            self.m[1][0] * p.x + self.m[1][1] * p.y + self.m[1][2] * p.z + self.m[1][3],
            self.m[2][0] * p.x + self.m[2][1] * p.y + self.m[2][2] * p.z + self.m[2][3],
        )
    }

    /// Transforms a 3D direction vector (`w = 0`).
    pub fn transform_vec(self, v: Vec3) -> Vec3 {
        Vec3::new(
            self.m[0][0] * v.x + self.m[0][1] * v.y + self.m[0][2] * v.z,
            self.m[1][0] * v.x + self.m[1][1] * v.y + self.m[1][2] * v.z,
            self.m[2][0] * v.x + self.m[2][1] * v.y + self.m[2][2] * v.z,
        )
    }
}

/// Wrapper representing a 3D coordinate transformation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Transform {
    /// Underlying 4x4 matrix.
    pub matrix: Mat4,
}

impl Default for Transform {
    fn default() -> Self {
        Self::identity()
    }
}

impl Transform {
    /// Identity transform.
    pub const fn identity() -> Self {
        Self {
            matrix: Mat4::IDENTITY,
        }
    }

    /// Translation transform.
    pub const fn from_translation(v: Vec3) -> Self {
        Self {
            matrix: Mat4::translation(v),
        }
    }

    /// Axis-angle rotation transform.
    pub fn from_rotation_axis(axis: Vec3, angle_rad: f64) -> Result<Self, MathError> {
        Ok(Self {
            matrix: Mat4::rotation_axis(axis, angle_rad)?,
        })
    }

    /// Composes `self` after `other` (`self * other`).
    pub fn then(self, other: Self) -> Self {
        Self {
            matrix: self.matrix * other.matrix,
        }
    }

    /// Applies transform to a point.
    pub fn apply_point(self, p: Point3) -> Point3 {
        self.matrix.transform_point(p)
    }

    /// Applies transform to a vector.
    pub fn apply_vec(self, v: Vec3) -> Vec3 {
        self.matrix.transform_vec(v)
    }
}

impl std::ops::Mul for Mat4 {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        let mut out = [[0.0; 4]; 4];
        for (i, row) in out.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate() {
                *cell = self.m[i][0] * rhs.m[0][j]
                    + self.m[i][1] * rhs.m[1][j]
                    + self.m[i][2] * rhs.m[2][j]
                    + self.m[i][3] * rhs.m[3][j];
            }
        }
        Self { m: out }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DEFAULT_TOLERANCE;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn rotate_z_then_translate() {
        let rot = Transform::from_rotation_axis(Vec3::Z, FRAC_PI_2);
        assert!(rot.is_ok());
        if let Ok(r) = rot {
            let t = Transform::from_translation(Vec3::new(10.0, 0.0, 0.0)).then(r);
            let p = t.apply_point(Point3::new(1.0, 0.0, 0.0));
            assert!((p.x - 10.0).abs() < DEFAULT_TOLERANCE);
            assert!((p.y - 1.0).abs() < DEFAULT_TOLERANCE);
            assert!(p.z.abs() < DEFAULT_TOLERANCE);
        }
    }
}
