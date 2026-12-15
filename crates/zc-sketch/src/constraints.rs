//! Geometric (`F34`) and dimensional (`F35`) 2D sketch constraints compiled into [`Expr`] equations.

use serde::{Deserialize, Serialize};

use crate::entities::{Circle2D, EntityId, Line2D, Point2D, Sketch2D};
use crate::expr::Expr;
use crate::SketchError;

/// Geometric and dimensional constraints for 2D sketches.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum Constraint2D {
    /// Anchors a [`Point2D`] at fixed `(x, y)` coordinates (2 equations).
    FixedPoint {
        /// Target point entity.
        point: EntityId,
        /// Fixed X value.
        x: f64,
        /// Fixed Y value.
        y: f64,
    },
    /// Makes two [`Point2D`] entities coincident (2 equations).
    Coincident {
        /// First point.
        p1: EntityId,
        /// Second point.
        p2: EntityId,
    },
    /// Constrains a [`Line2D`] to be horizontal (`p1.y = p2.y`, 1 equation).
    Horizontal {
        /// Line entity.
        line: EntityId,
    },
    /// Constrains a [`Line2D`] to be vertical (`p1.x = p2.x`, 1 equation).
    Vertical {
        /// Line entity.
        line: EntityId,
    },
    /// Constrains two [`Line2D`] entities to be parallel (`dx1 * dy2 - dy1 * dx2 = 0`, 1 equation).
    Parallel {
        /// First line.
        l1: EntityId,
        /// Second line.
        l2: EntityId,
    },
    /// Constrains two [`Line2D`] entities to be perpendicular (`dx1 * dx2 + dy1 * dy2 = 0`, 1 equation).
    Perpendicular {
        /// First line.
        l1: EntityId,
        /// Second line.
        l2: EntityId,
    },
    /// Constrains distance between two [`Point2D`] entities (`|p2 - p1|^2 = value^2`, 1 equation).
    Distance {
        /// First point.
        p1: EntityId,
        /// Second point.
        p2: EntityId,
        /// Target distance (`>= 0`).
        value: f64,
    },
    /// Constrains angle from `l1` to `l2` in radians (`cross * cos(a) - dot * sin(a) = 0`, 1 equation).
    Angle {
        /// First line.
        l1: EntityId,
        /// Second line.
        l2: EntityId,
        /// Target angle in radians.
        radians: f64,
    },
    /// Constrains [`Circle2D`] radius (`circle.radius = value`, 1 equation).
    Radius {
        /// Circle entity.
        circle: EntityId,
        /// Target radius.
        value: f64,
    },
    /// Constrains two [`Line2D`] entities to have equal length (1 equation).
    EqualLength {
        /// First line.
        l1: EntityId,
        /// Second line.
        l2: EntityId,
    },
    /// Constrains a [`Line2D`] to be tangent to a [`Circle2D`] (1 equation).
    TangentLineCircle {
        /// Line entity.
        line: EntityId,
        /// Circle entity.
        circle: EntityId,
    },
    /// Constrains horizontal delta `p2.x - p1.x = value` (1 equation).
    DistanceX {
        /// First point.
        p1: EntityId,
        /// Second point.
        p2: EntityId,
        /// Signed X offset.
        value: f64,
    },
    /// Constrains vertical delta `p2.y - p1.y = value` (1 equation).
    DistanceY {
        /// First point.
        p1: EntityId,
        /// Second point.
        p2: EntityId,
        /// Signed Y offset.
        value: f64,
    },
    /// Constrains a [`Point2D`] to lie on the infinite line through `line` (1 equation).
    PointOnLine {
        /// Point entity.
        point: EntityId,
        /// Line entity.
        line: EntityId,
    },
    /// Constrains a [`Point2D`] to lie on a [`Circle2D`] (1 equation).
    PointOnCircle {
        /// Point entity.
        point: EntityId,
        /// Circle entity.
        circle: EntityId,
    },
    /// Constrains `p1` and `p2` to be symmetric about `center` (2 equations: `(p1+p2)/2 = center`).
    SymmetricPoints {
        /// First point.
        p1: EntityId,
        /// Second point.
        p2: EntityId,
        /// Symmetry center point.
        center: EntityId,
    },
}

impl Constraint2D {
    /// Number of scalar equations contributed by this constraint.
    pub fn equation_count(&self) -> usize {
        match self {
            Self::FixedPoint { .. } | Self::Coincident { .. } | Self::SymmetricPoints { .. } => 2,
            Self::Horizontal { .. }
            | Self::Vertical { .. }
            | Self::Parallel { .. }
            | Self::Perpendicular { .. }
            | Self::Distance { .. }
            | Self::DistanceX { .. }
            | Self::DistanceY { .. }
            | Self::Angle { .. }
            | Self::Radius { .. }
            | Self::EqualLength { .. }
            | Self::TangentLineCircle { .. }
            | Self::PointOnLine { .. }
            | Self::PointOnCircle { .. } => 1,
        }
    }

    /// Compiles the constraint into residual expressions (`eq = 0`).
    pub fn compile(&self, sketch: &Sketch2D) -> Result<Vec<Expr>, SketchError> {
        match *self {
            Self::FixedPoint { point, x, y } => {
                let p = sketch.point(point)?;
                Ok(vec![
                    Expr::param(p.x).minus(Expr::constant(x)),
                    Expr::param(p.y).minus(Expr::constant(y)),
                ])
            }
            Self::Coincident { p1, p2 } => {
                let a = sketch.point(p1)?;
                let b = sketch.point(p2)?;
                Ok(vec![
                    Expr::param(a.x).minus(Expr::param(b.x)),
                    Expr::param(a.y).minus(Expr::param(b.y)),
                ])
            }
            Self::Horizontal { line } => {
                let (a, b) = line_points(sketch, line)?;
                Ok(vec![Expr::param(a.y).minus(Expr::param(b.y))])
            }
            Self::Vertical { line } => {
                let (a, b) = line_points(sketch, line)?;
                Ok(vec![Expr::param(a.x).minus(Expr::param(b.x))])
            }
            Self::Parallel { l1, l2 } => {
                let (dx1, dy1) = line_delta(sketch, l1)?;
                let (dx2, dy2) = line_delta(sketch, l2)?;
                Ok(vec![dx1.times(dy2).minus(dy1.times(dx2))])
            }
            Self::Perpendicular { l1, l2 } => {
                let (dx1, dy1) = line_delta(sketch, l1)?;
                let (dx2, dy2) = line_delta(sketch, l2)?;
                Ok(vec![dx1.times(dx2).plus(dy1.times(dy2))])
            }
            Self::Distance { p1, p2, value } => {
                if !value.is_finite() || value < 0.0 {
                    return Err(SketchError::DomainError("distance must be finite and >= 0"));
                }
                let a = sketch.point(p1)?;
                let b = sketch.point(p2)?;
                let dx = Expr::param(b.x).minus(Expr::param(a.x));
                let dy = Expr::param(b.y).minus(Expr::param(a.y));
                let dist_sq = dx.square().plus(dy.square());
                if value <= zc_math::DEFAULT_TOLERANCE {
                    Ok(vec![dist_sq])
                } else {
                    Ok(vec![dist_sq.sqrt().minus(Expr::constant(value))])
                }
            }
            Self::Angle { l1, l2, radians } => {
                if !radians.is_finite() {
                    return Err(SketchError::DomainError("angle must be finite"));
                }
                let (dx1, dy1) = line_delta(sketch, l1)?;
                let (dx2, dy2) = line_delta(sketch, l2)?;
                let cross = dx1
                    .clone()
                    .times(dy2.clone())
                    .minus(dy1.clone().times(dx2.clone()));
                let dot = dx1.times(dx2).plus(dy1.times(dy2));
                let (sin_a, cos_a) = radians.sin_cos();
                Ok(vec![cross
                    .times(Expr::constant(cos_a))
                    .minus(dot.times(Expr::constant(sin_a)))])
            }
            Self::DistanceX { p1, p2, value } => {
                if !value.is_finite() {
                    return Err(SketchError::DomainError("distance_x must be finite"));
                }
                let a = sketch.point(p1)?;
                let b = sketch.point(p2)?;
                Ok(vec![Expr::param(b.x)
                    .minus(Expr::param(a.x))
                    .minus(Expr::constant(value))])
            }
            Self::DistanceY { p1, p2, value } => {
                if !value.is_finite() {
                    return Err(SketchError::DomainError("distance_y must be finite"));
                }
                let a = sketch.point(p1)?;
                let b = sketch.point(p2)?;
                Ok(vec![Expr::param(b.y)
                    .minus(Expr::param(a.y))
                    .minus(Expr::constant(value))])
            }
            Self::PointOnLine { point, line } => {
                let p = sketch.point(point)?;
                let (a, b) = line_points(sketch, line)?;
                let dx = Expr::param(b.x).minus(Expr::param(a.x));
                let dy = Expr::param(b.y).minus(Expr::param(a.y));
                let px = Expr::param(p.x).minus(Expr::param(a.x));
                let py = Expr::param(p.y).minus(Expr::param(a.y));
                Ok(vec![dx.times(py).minus(dy.times(px))])
            }
            Self::PointOnCircle { point, circle } => {
                let p = sketch.point(point)?;
                let c = sketch.circle(circle)?;
                let ctr = sketch.point(c.center)?;
                let dx = Expr::param(p.x).minus(Expr::param(ctr.x));
                let dy = Expr::param(p.y).minus(Expr::param(ctr.y));
                Ok(vec![dx
                    .square()
                    .plus(dy.square())
                    .minus(Expr::param(c.radius).square())])
            }
            Self::SymmetricPoints { p1, p2, center } => {
                let a = sketch.point(p1)?;
                let b = sketch.point(p2)?;
                let c = sketch.point(center)?;
                let two = Expr::constant(2.0);
                Ok(vec![
                    Expr::param(a.x)
                        .plus(Expr::param(b.x))
                        .minus(two.clone().times(Expr::param(c.x))),
                    Expr::param(a.y)
                        .plus(Expr::param(b.y))
                        .minus(two.times(Expr::param(c.y))),
                ])
            }
            Self::Radius { circle, value } => {
                if !value.is_finite() || value <= 0.0 {
                    return Err(SketchError::DomainError("radius must be finite and > 0"));
                }
                let c = sketch.circle(circle)?;
                Ok(vec![Expr::param(c.radius).minus(Expr::constant(value))])
            }
            Self::EqualLength { l1, l2 } => {
                let (dx1, dy1) = line_delta(sketch, l1)?;
                let (dx2, dy2) = line_delta(sketch, l2)?;
                let len1_sq = dx1.square().plus(dy1.square());
                let len2_sq = dx2.square().plus(dy2.square());
                Ok(vec![len1_sq.minus(len2_sq)])
            }
            Self::TangentLineCircle { line, circle } => {
                let (a, b) = line_points(sketch, line)?;
                let c_ent: Circle2D = sketch.circle(circle)?;
                let center = sketch.point(c_ent.center)?;
                let dx = Expr::param(b.x).minus(Expr::param(a.x));
                let dy = Expr::param(b.y).minus(Expr::param(a.y));
                let cx = Expr::param(center.x).minus(Expr::param(a.x));
                let cy = Expr::param(center.y).minus(Expr::param(a.y));
                let cross = cx.times(dy.clone()).minus(cy.times(dx.clone()));
                let len = dx.square().plus(dy.square()).sqrt();
                let dist_sq = cross.over(len).square();
                let r_sq = Expr::param(c_ent.radius).square();
                Ok(vec![dist_sq.minus(r_sq)])
            }
        }
    }
}

fn line_points(sketch: &Sketch2D, id: EntityId) -> Result<(Point2D, Point2D), SketchError> {
    let Line2D { p1, p2 } = sketch.line(id)?;
    Ok((sketch.point(p1)?, sketch.point(p2)?))
}

fn line_delta(sketch: &Sketch2D, id: EntityId) -> Result<(Expr, Expr), SketchError> {
    let (a, b) = line_points(sketch, id)?;
    Ok((
        Expr::param(b.x).minus(Expr::param(a.x)),
        Expr::param(b.y).minus(Expr::param(a.y)),
    ))
}
