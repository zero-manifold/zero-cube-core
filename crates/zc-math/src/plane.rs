//! Orthonormal 3D planes used for sketches, datum features, and planar faces.

use crate::{MathError, Point2, Point3, Vec3};

/// Oriented 3D plane defined by an origin and a right-handed orthonormal basis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Plane {
    /// Plane origin `(u=0, v=0)`.
    pub origin: Point3,
    /// Unit X axis in the plane.
    pub x_axis: Vec3,
    /// Unit Y axis in the plane.
    pub y_axis: Vec3,
    /// Unit normal (`x_axis x y_axis`).
    pub normal: Vec3,
}

impl Plane {
    /// Standard XY plane at origin with normal `+Z`.
    pub const XY: Self = Self {
        origin: Point3::ORIGIN,
        x_axis: Vec3::X,
        y_axis: Vec3::Y,
        normal: Vec3::Z,
    };

    /// Standard XZ plane at origin with normal `-Y`.
    pub const XZ: Self = Self {
        origin: Point3::ORIGIN,
        x_axis: Vec3::X,
        y_axis: Vec3::Z,
        normal: Vec3::new(0.0, -1.0, 0.0),
    };

    /// Standard YZ plane at origin with normal `+X`.
    pub const YZ: Self = Self {
        origin: Point3::ORIGIN,
        x_axis: Vec3::Y,
        y_axis: Vec3::Z,
        normal: Vec3::X,
    };

    /// Constructs a plane from `origin` and `normal`, choosing a deterministic tangent basis.
    pub fn from_origin_normal(origin: Point3, normal: Vec3) -> Result<Self, MathError> {
        if !origin.is_finite() {
            return Err(MathError::InvalidParameter("origin"));
        }
        let n = normal.normalize()?;
        let ref_vec = if n.z.abs() < 0.9 { Vec3::Z } else { Vec3::X };
        let x_axis = ref_vec.cross(n).normalize()?;
        let y_axis = n.cross(x_axis).normalize()?;
        Ok(Self {
            origin,
            x_axis,
            y_axis,
            normal: n,
        })
    }

    /// Evaluates a 3D point from 2D plane coordinates `(u, v)`.
    pub fn point_at(self, u: f64, v: f64) -> Point3 {
        self.origin
            .add_vec(self.x_axis.scale(u))
            .add_vec(self.y_axis.scale(v))
    }

    /// Signed distance from `point` to the plane along `normal`.
    pub fn signed_distance(self, point: Point3) -> f64 {
        point.sub_point(self.origin).dot(self.normal)
    }

    /// Projects a 3D point orthogonally onto local 2D plane coordinates `(u, v)`.
    pub fn project_to_2d(self, point: Point3) -> Point2 {
        let d = point.sub_point(self.origin);
        Point2::new(d.dot(self.x_axis), d.dot(self.y_axis))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::DEFAULT_TOLERANCE;

    #[test]
    fn plane_roundtrip_projection() {
        let plane = Plane::from_origin_normal(Point3::new(0.0, 0.0, 5.0), Vec3::new(0.0, 0.0, 2.0));
        assert!(plane.is_ok());
        if let Ok(p) = plane {
            let p3 = p.point_at(3.0, -4.0);
            assert!((p3.z - 5.0).abs() < DEFAULT_TOLERANCE);
            let uv = p.project_to_2d(p3);
            assert!((uv.x - 3.0).abs() < DEFAULT_TOLERANCE);
            assert!((uv.y + 4.0).abs() < DEFAULT_TOLERANCE);
        }
    }
}
