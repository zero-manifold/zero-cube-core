//! Core geometric math primitives (`f64`) for `zero-cube-core`.

/// Default relative/linear geometric tolerance.
pub const DEFAULT_TOLERANCE: f64 = 1e-9;

/// 3D point in double precision.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Point3 {
    /// X coordinate.
    pub x: f64,
    /// Y coordinate.
    pub y: f64,
    /// Z coordinate.
    pub z: f64,
}

impl Point3 {
    /// Creates a new 3D point.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Returns `true` if all coordinates are finite.
    pub fn is_finite(self) -> bool {
        self.x.is_finite() && self.y.is_finite() && self.z.is_finite()
    }

    /// Euclidean distance to another point.
    pub fn dist(self, other: Self) -> f64 {
        let dx = self.x - other.x;
        let dy = self.y - other.y;
        let dz = self.z - other.z;
        (dx * dx + dy * dy + dz * dz).sqrt()
    }
}

/// 3D vector in double precision.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Vec3 {
    /// X component.
    pub x: f64,
    /// Y component.
    pub y: f64,
    /// Z component.
    pub z: f64,
}

impl Vec3 {
    /// Creates a new 3D vector.
    pub const fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    /// Dot product.
    pub fn dot(self, other: Self) -> f64 {
        self.x * other.x + self.y * other.y + self.z * other.z
    }

    /// Cross product.
    pub fn cross(self, other: Self) -> Self {
        Self {
            x: self.y * other.z - self.z * other.y,
            y: self.z * other.x - self.x * other.z,
            z: self.x * other.y - self.y * other.x,
        }
    }

    /// Euclidean length.
    pub fn len(self) -> f64 {
        self.dot(self).sqrt()
    }

    /// Unit vector, or `None` if length is within `DEFAULT_TOLERANCE` or non-finite.
    pub fn normalized(self) -> Option<Self> {
        let l = self.len();
        if !l.is_finite() || l <= DEFAULT_TOLERANCE {
            return None;
        }
        Some(Self::new(self.x / l, self.y / l, self.z / l))
    }
}

/// Axis-aligned 3D bounding box.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BBox3 {
    /// Minimum corner.
    pub min: Point3,
    /// Maximum corner.
    pub max: Point3,
}

impl BBox3 {
    /// Creates a bounding box from min and max corners.
    pub const fn new(min: Point3, max: Point3) -> Self {
        Self { min, max }
    }

    /// Returns `true` if corners are finite and `min <= max` on all axes.
    pub fn is_valid(self) -> bool {
        self.min.is_finite()
            && self.max.is_finite()
            && self.min.x <= self.max.x
            && self.min.y <= self.max.y
            && self.min.z <= self.max.z
    }

    /// Returns `true` if `p` lies inside the box within `DEFAULT_TOLERANCE`.
    pub fn contains(self, p: Point3) -> bool {
        p.is_finite()
            && p.x >= self.min.x - DEFAULT_TOLERANCE
            && p.x <= self.max.x + DEFAULT_TOLERANCE
            && p.y >= self.min.y - DEFAULT_TOLERANCE
            && p.y <= self.max.y + DEFAULT_TOLERANCE
            && p.z >= self.min.z - DEFAULT_TOLERANCE
            && p.z <= self.max.z + DEFAULT_TOLERANCE
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn default_tolerance_is_1e_9() {
        assert!((DEFAULT_TOLERANCE - 1e-9).abs() < f64::EPSILON);
    }

    #[test]
    fn vec3_ops_and_zero_normalized_never_nan() {
        let x = Vec3::new(1.0, 0.0, 0.0);
        let y = Vec3::new(0.0, 1.0, 0.0);
        let z = x.cross(y);
        assert!((z.z - 1.0).abs() <= DEFAULT_TOLERANCE);
        assert!(Vec3::new(0.0, 0.0, 0.0).normalized().is_none());
        assert!(Vec3::new(f64::NAN, 1.0, 0.0).normalized().is_none());
        assert!(Point3::new(0.0, 0.0, 0.0)
            .dist(Point3::new(3.0, 4.0, 0.0))
            .is_finite());
    }

    #[test]
    fn bbox_contains_and_validity() {
        let b = BBox3::new(Point3::new(-1.0, -2.0, -3.0), Point3::new(1.0, 2.0, 3.0));
        assert!(b.is_valid());
        assert!(b.contains(Point3::new(1.0 + 0.5 * DEFAULT_TOLERANCE, 0.0, 0.0)));
        assert!(!b.contains(Point3::new(1.1, 0.0, 0.0)));
    }
}
