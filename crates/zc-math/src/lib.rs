//! Core geometric math primitives (`f64`) for `zero-cube-core`.

pub mod bspline_surface;

pub use bspline_surface::BSplineSurface;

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

/// Deterministic transcendental math facade (`F54`) so all kernel/sketch callers
/// route through one unified module.
pub mod det {
    #[inline]
    pub fn sqrt(x: f64) -> f64 {
        x.sqrt()
    }
    #[inline]
    pub fn sin(x: f64) -> f64 {
        x.sin()
    }
    #[inline]
    pub fn cos(x: f64) -> f64 {
        x.cos()
    }
    #[inline]
    pub fn sin_cos(x: f64) -> (f64, f64) {
        x.sin_cos()
    }
    #[inline]
    pub fn tan(x: f64) -> f64 {
        x.tan()
    }
    #[inline]
    pub fn asin(x: f64) -> f64 {
        x.asin()
    }
    #[inline]
    pub fn acos(x: f64) -> f64 {
        x.acos()
    }
    #[inline]
    pub fn atan2(y: f64, x: f64) -> f64 {
        y.atan2(x)
    }
    #[inline]
    pub fn exp(x: f64) -> f64 {
        x.exp()
    }
    #[inline]
    pub fn ln(x: f64) -> f64 {
        x.ln()
    }
    #[inline]
    pub fn powf(x: f64, y: f64) -> f64 {
        x.powf(y)
    }
    #[inline]
    pub fn hypot(x: f64, y: f64) -> f64 {
        x.hypot(y)
    }
}

/// Knuth's error-free `TwoSum` transformation (`a + b = s + e` exactly in IEEE-754) (`F54`).
#[inline]
pub fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let s = a + b;
    let bb = s - a;
    let e = (a - (s - bb)) + (b - bb);
    (s, e)
}

/// Compensated summation via `two_sum` to avoid catastrophic cancellation (`F54`).
pub fn compensated_sum(values: &[f64]) -> f64 {
    let mut sum = 0.0_f64;
    let mut comp = 0.0_f64;
    for &v in values {
        let (s, e) = two_sum(sum, v);
        sum = s;
        comp += e;
    }
    sum + comp
}

/// Local-frame Euclidean distance relative to `origin` for stability far from `(0,0,0)` (`F54`).
#[inline]
pub fn local_dist(origin: Point3, a: Point3, b: Point3) -> f64 {
    let ax = a.x - origin.x;
    let ay = a.y - origin.y;
    let az = a.z - origin.z;
    let bx = b.x - origin.x;
    let by = b.y - origin.y;
    let bz = b.z - origin.z;
    let dx = bx - ax;
    let dy = by - ay;
    let dz = bz - az;
    det::sqrt(dx * dx + dy * dy + dz * dz)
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

    #[test]
    fn two_sum_and_local_dist_far_from_origin() {
        let big = 1.0e15_f64;
        let tiny = 1.0_f64;
        let s = compensated_sum(&[big, tiny, -big]);
        assert!((s - tiny).abs() <= DEFAULT_TOLERANCE);

        let origin = Point3::new(1.0e6, 1.0e6, 1.0e6);
        let p0 = Point3::new(1.0e6, 1.0e6, 1.0e6);
        let p1 = Point3::new(1.0e6 + 0.0001, 1.0e6, 1.0e6);
        assert!((local_dist(origin, p0, p1) - 0.0001).abs() <= DEFAULT_TOLERANCE);

        let (sn, cs) = det::sin_cos(0.5);
        assert!((sn * sn + cs * cs - 1.0).abs() <= 1e-15);
    }
}
