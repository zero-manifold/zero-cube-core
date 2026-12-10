//! Analytic 3D curves and clamped B-spline evaluation for `zero-cube-core`.

use crate::{MathError, Plane, Point3, Vec3, DEFAULT_TOLERANCE};

/// Infinite or parameterized 3D line `origin + t * dir` (`dir` unit length).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Line3 {
    /// Line origin (`t = 0`).
    pub origin: Point3,
    /// Unit direction vector.
    pub dir: Vec3,
}

impl Line3 {
    /// Creates a normalized 3D line.
    pub fn new(origin: Point3, dir: Vec3) -> Result<Self, MathError> {
        if !origin.is_finite() {
            return Err(MathError::InvalidParameter("origin"));
        }
        Ok(Self {
            origin,
            dir: dir.normalize()?,
        })
    }

    /// Evaluates the point at parameter `t`.
    pub fn evaluate(self, t: f64) -> Point3 {
        self.origin.add_vec(self.dir.scale(t))
    }
}

/// 3D circle lying on a [`Plane`] with positive `radius`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Circle3 {
    /// Supporting plane (origin = circle center).
    pub plane: Plane,
    /// Circle radius (`> tolerance`).
    pub radius: f64,
}

impl Circle3 {
    /// Creates a 3D circle on `plane`.
    pub fn new(plane: Plane, radius: f64) -> Result<Self, MathError> {
        if !radius.is_finite() || radius <= DEFAULT_TOLERANCE {
            return Err(MathError::InvalidParameter("radius"));
        }
        Ok(Self { plane, radius })
    }

    /// Evaluates the point at angle `theta` (radians).
    pub fn evaluate(self, theta: f64) -> Point3 {
        let (s, c) = theta.sin_cos();
        self.plane.point_at(self.radius * c, self.radius * s)
    }

    /// Circumference `2 * pi * radius`.
    pub fn circumference(self) -> f64 {
        2.0 * std::f64::consts::PI * self.radius
    }
}

/// 3D ellipse lying on a [`Plane`] with semi-axes `major >= minor > 0`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ellipse3 {
    /// Supporting plane (origin = ellipse center).
    pub plane: Plane,
    /// Major semi-axis along `plane.x_axis`.
    pub major_radius: f64,
    /// Minor semi-axis along `plane.y_axis`.
    pub minor_radius: f64,
}

impl Ellipse3 {
    /// Creates a 3D ellipse on `plane`.
    pub fn new(plane: Plane, major_radius: f64, minor_radius: f64) -> Result<Self, MathError> {
        if !major_radius.is_finite() || major_radius <= DEFAULT_TOLERANCE {
            return Err(MathError::InvalidParameter("major_radius"));
        }
        if !minor_radius.is_finite() || minor_radius <= DEFAULT_TOLERANCE {
            return Err(MathError::InvalidParameter("minor_radius"));
        }
        Ok(Self {
            plane,
            major_radius,
            minor_radius,
        })
    }

    /// Evaluates the point at eccentric angle `theta` (radians).
    pub fn evaluate(self, theta: f64) -> Point3 {
        let (s, c) = theta.sin_cos();
        self.plane
            .point_at(self.major_radius * c, self.minor_radius * s)
    }
}

/// Bounded circular arc in 3D from `start_angle` to `end_angle` (radians).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Arc3 {
    /// Underlying full circle.
    pub circle: Circle3,
    /// Start angle in radians.
    pub start_angle: f64,
    /// End angle in radians.
    pub end_angle: f64,
}

impl Arc3 {
    /// Creates a bounded circular arc.
    pub fn new(circle: Circle3, start_angle: f64, end_angle: f64) -> Result<Self, MathError> {
        if !start_angle.is_finite() || !end_angle.is_finite() {
            return Err(MathError::InvalidParameter("arc_angle"));
        }
        if (end_angle - start_angle).abs() <= DEFAULT_TOLERANCE {
            return Err(MathError::InvalidParameter("arc_sweep"));
        }
        Ok(Self {
            circle,
            start_angle,
            end_angle,
        })
    }

    /// Evaluates the arc at normalized parameter `t` in `[0, 1]`.
    pub fn evaluate_normalized(self, t: f64) -> Point3 {
        let theta = self.start_angle + (self.end_angle - self.start_angle) * t;
        self.circle.evaluate(theta)
    }
}

/// Non-rational 3D B-spline curve evaluated via Cox-de Boor.
#[derive(Debug, Clone, PartialEq)]
pub struct BSplineCurve {
    /// Polynomial degree `p >= 1`.
    pub degree: usize,
    /// Control points (`len >= degree + 1`).
    pub control_points: Vec<Point3>,
    /// Non-decreasing knot vector (`len == control_points.len() + degree + 1`).
    pub knots: Vec<f64>,
}

impl BSplineCurve {
    /// Validates and constructs a B-spline curve.
    pub fn new(
        degree: usize,
        control_points: Vec<Point3>,
        knots: Vec<f64>,
    ) -> Result<Self, MathError> {
        if degree == 0 {
            return Err(MathError::InvalidBSpline("degree must be >= 1"));
        }
        if control_points.len() <= degree {
            return Err(MathError::InvalidBSpline(
                "control_points.len() must be > degree",
            ));
        }
        if knots.len() != control_points.len() + degree + 1 {
            return Err(MathError::InvalidBSpline(
                "knots.len() must equal control_points.len() + degree + 1",
            ));
        }
        if control_points.iter().any(|p| !p.is_finite()) {
            return Err(MathError::InvalidBSpline("non-finite control point"));
        }
        for pair in knots.windows(2) {
            if !pair[0].is_finite() || !pair[1].is_finite() || pair[1] < pair[0] {
                return Err(MathError::InvalidBSpline(
                    "knots must be finite and non-decreasing",
                ));
            }
        }
        Ok(Self {
            degree,
            control_points,
            knots,
        })
    }

    /// Valid parameter domain `[u_min, u_max]`.
    pub fn domain(&self) -> (f64, f64) {
        let u_min = self.knots[self.degree];
        let u_max = self.knots[self.control_points.len()];
        (u_min, u_max)
    }

    /// Evaluates the curve at parameter `u` using de Boor's algorithm.
    pub fn evaluate(&self, u: f64) -> Result<Point3, MathError> {
        if !u.is_finite() {
            return Err(MathError::InvalidParameter("u"));
        }
        let (u_min, u_max) = self.domain();
        let u_clamped = u.clamp(u_min, u_max);
        let n = self.control_points.len() - 1;
        let p = self.degree;

        let span = if (u_clamped - u_max).abs() <= DEFAULT_TOLERANCE {
            n
        } else {
            let mut k = p;
            while k < n && !(self.knots[k] <= u_clamped && u_clamped < self.knots[k + 1]) {
                k += 1;
            }
            k
        };

        let mut d: Vec<Point3> = (0..=p).map(|j| self.control_points[span - p + j]).collect();

        for r in 1..=p {
            for j in (r..=p).rev() {
                let i = span - p + j;
                let denom = self.knots[i + p + 1 - r] - self.knots[i];
                let alpha = if denom.abs() <= DEFAULT_TOLERANCE {
                    0.0
                } else {
                    (u_clamped - self.knots[i]) / denom
                };
                let left = d[j - 1];
                let right = d[j];
                d[j] = Point3::new(
                    (1.0 - alpha) * left.x + alpha * right.x,
                    (1.0 - alpha) * left.y + alpha * right.y,
                    (1.0 - alpha) * left.z + alpha * right.z,
                );
            }
        }

        Ok(d[p])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::FRAC_PI_2;

    #[test]
    fn circle_and_arc_endpoints() {
        let circle = Circle3::new(Plane::XY, 10.0);
        assert!(circle.is_ok());
        if let Ok(c) = circle {
            let arc = Arc3::new(c, 0.0, FRAC_PI_2);
            assert!(arc.is_ok());
            if let Ok(a) = arc {
                let p0 = a.evaluate_normalized(0.0);
                let p1 = a.evaluate_normalized(1.0);
                assert!((p0.x - 10.0).abs() < DEFAULT_TOLERANCE && p0.y.abs() < DEFAULT_TOLERANCE);
                assert!(p1.x.abs() < DEFAULT_TOLERANCE && (p1.y - 10.0).abs() < DEFAULT_TOLERANCE);
            }
        }
    }

    #[test]
    fn cubic_bezier_as_bspline_midpoint() {
        let pts = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
        ];
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let bspline = BSplineCurve::new(3, pts, knots);
        assert!(bspline.is_ok());
        if let Ok(c) = bspline {
            let mid = c.evaluate(0.5);
            assert!(mid.is_ok());
            if let Ok(p) = mid {
                assert!((p.x - 5.0).abs() < DEFAULT_TOLERANCE);
                assert!((p.y - 7.5).abs() < DEFAULT_TOLERANCE);
                assert!(p.z.abs() < DEFAULT_TOLERANCE);
            }
        }
    }
}
