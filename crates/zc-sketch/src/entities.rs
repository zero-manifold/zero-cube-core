//! 2D sketch entities (`Point2D`, `Line2D`, `Circle2D`, `Arc2D`) and DOF calculation (`F33`).

use std::ops::{Add, Sub};

use serde::{Deserialize, Serialize};

use crate::constraints::Constraint2D;
use crate::expr::{Expr, ParamId, ParamStore};
use crate::SketchError;

/// Typed identifier for a 2D entity inside [`Sketch2D`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct EntityId(pub u32);

/// 2D point backed by two free scalar parameters `(x, y)`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Point2D {
    /// X parameter.
    pub x: ParamId,
    /// Y parameter.
    pub y: ParamId,
}

/// 2D line segment connecting two [`Point2D`] entities.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Line2D {
    /// Start point entity.
    pub p1: EntityId,
    /// End point entity.
    pub p2: EntityId,
}

/// 2D circle defined by a center [`Point2D`] entity and a radius parameter.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Circle2D {
    /// Center point entity.
    pub center: EntityId,
    /// Radius parameter.
    pub radius: ParamId,
}

/// 2D circular arc defined by center, start, and end [`Point2D`] entities.
///
/// Implicitly contributes 1 geometric equation (`|start - center|^2 = |end - center|^2`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct Arc2D {
    /// Center point entity.
    pub center: EntityId,
    /// Start point entity.
    pub start: EntityId,
    /// End point entity.
    pub end: EntityId,
}

/// Variant over all 2D sketch entity types.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Entity2D {
    /// 2D point.
    Point(Point2D),
    /// 2D line segment.
    Line(Line2D),
    /// 2D circle.
    Circle(Circle2D),
    /// 2D arc.
    Arc(Arc2D),
}

/// 2D parametric sketch container tracking entities, free parameters, and DOF.
#[derive(Debug, Default, Clone, Serialize, Deserialize)]
pub struct Sketch2D {
    /// Free scalar parameters.
    pub params: ParamStore,
    /// Registered 2D entities.
    pub entities: Vec<Entity2D>,
    /// Per-entity construction geometry flag (`true` = construction/reference only).
    #[serde(default)]
    pub construction_flags: Vec<bool>,
    /// Applied geometric and dimensional constraints.
    pub constraints: Vec<Constraint2D>,
}

impl Sketch2D {
    /// Creates an empty 2D sketch.
    pub fn new() -> Self {
        Self::default()
    }

    /// Marks an entity as construction/reference geometry (`true`) or solid profile (`false`).
    pub fn set_construction(&mut self, id: EntityId, construction: bool) {
        if self.construction_flags.len() < self.entities.len() {
            self.construction_flags.resize(self.entities.len(), false);
        }
        if let Some(flag) = self.construction_flags.get_mut(id.0 as usize) {
            *flag = construction;
        }
    }

    /// Returns `true` if `id` is marked as construction geometry.
    pub fn is_construction(&self, id: EntityId) -> bool {
        self.construction_flags
            .get(id.0 as usize)
            .copied()
            .unwrap_or(false)
    }

    /// Adds a free 2D point at `(x, y)` (+2 DOF).
    pub fn add_point(&mut self, x: f64, y: f64) -> Result<EntityId, SketchError> {
        let px = self.params.add(x)?;
        let py = self.params.add(y)?;
        let id = EntityId(self.entities.len() as u32);
        self.entities
            .push(Entity2D::Point(Point2D { x: px, y: py }));
        Ok(id)
    }

    /// Adds a 2D line segment referencing two existing point entities.
    pub fn add_line(&mut self, p1: EntityId, p2: EntityId) -> Result<EntityId, SketchError> {
        self.ensure_point(p1)?;
        self.ensure_point(p2)?;
        let id = EntityId(self.entities.len() as u32);
        self.entities.push(Entity2D::Line(Line2D { p1, p2 }));
        Ok(id)
    }

    /// Adds a 2D circle referencing an existing center point and a new radius parameter (+1 DOF).
    pub fn add_circle(&mut self, center: EntityId, radius: f64) -> Result<EntityId, SketchError> {
        self.ensure_point(center)?;
        let pr = self.params.add(radius)?;
        let id = EntityId(self.entities.len() as u32);
        self.entities
            .push(Entity2D::Circle(Circle2D { center, radius: pr }));
        Ok(id)
    }

    /// Adds a 2D arc referencing existing `center`, `start`, and `end` points (+1 implicit equation).
    pub fn add_arc(
        &mut self,
        center: EntityId,
        start: EntityId,
        end: EntityId,
    ) -> Result<EntityId, SketchError> {
        self.ensure_point(center)?;
        self.ensure_point(start)?;
        self.ensure_point(end)?;
        let id = EntityId(self.entities.len() as u32);
        self.entities
            .push(Entity2D::Arc(Arc2D { center, start, end }));
        Ok(id)
    }

    /// Returns implicit geometric equations (e.g. equal-radius on arcs).
    pub fn implicit_equations(&self) -> Vec<Expr> {
        let mut eqs = Vec::new();
        for entity in &self.entities {
            if let Entity2D::Arc(arc) = entity {
                if let (Ok(c), Ok(s), Ok(e)) = (
                    self.point(arc.center),
                    self.point(arc.start),
                    self.point(arc.end),
                ) {
                    let ds_sq = Expr::param(s.x)
                        .sub(Expr::param(c.x))
                        .square()
                        .add(Expr::param(s.y).sub(Expr::param(c.y)).square());
                    let de_sq = Expr::param(e.x)
                        .sub(Expr::param(c.x))
                        .square()
                        .add(Expr::param(e.y).sub(Expr::param(c.y)).square());
                    eqs.push(ds_sq.sub(de_sq));
                }
            }
        }
        eqs
    }

    /// Adds a constraint to the sketch after validating entity references.
    pub fn add_constraint(&mut self, constraint: Constraint2D) -> Result<usize, SketchError> {
        let _ = constraint.compile(self)?;
        let idx = self.constraints.len();
        self.constraints.push(constraint);
        Ok(idx)
    }

    /// Compiles all explicit and implicit constraint equations into residual expressions.
    pub fn all_equations(&self) -> Result<Vec<Expr>, SketchError> {
        let mut eqs = self.implicit_equations();
        for c in &self.constraints {
            eqs.extend(c.compile(self)?);
        }
        Ok(eqs)
    }

    /// Total number of scalar parameters in the sketch.
    pub fn param_count(&self) -> usize {
        self.params.len()
    }

    /// Total equations (`explicit_equations + implicit_equations`).
    pub fn equation_count(&self) -> usize {
        let explicit: usize = self.constraints.iter().map(|c| c.equation_count()).sum();
        let implicit = self
            .entities
            .iter()
            .filter(|e| matches!(e, Entity2D::Arc(_)))
            .count();
        explicit + implicit
    }

    /// Degrees of freedom (`max(0, param_count - equation_count)`).
    pub fn dof(&self) -> usize {
        self.param_count().saturating_sub(self.equation_count())
    }

    /// Returns the [`Point2D`] record for `id`.
    pub fn point(&self, id: EntityId) -> Result<Point2D, SketchError> {
        match self.entities.get(id.0 as usize) {
            Some(Entity2D::Point(pt)) => Ok(*pt),
            _ => Err(SketchError::UnknownEntity(id)),
        }
    }

    /// Returns the [`Line2D`] record for `id`.
    pub fn line(&self, id: EntityId) -> Result<Line2D, SketchError> {
        match self.entities.get(id.0 as usize) {
            Some(Entity2D::Line(line)) => Ok(*line),
            _ => Err(SketchError::UnknownEntity(id)),
        }
    }

    /// Returns the [`Circle2D`] record for `id`.
    pub fn circle(&self, id: EntityId) -> Result<Circle2D, SketchError> {
        match self.entities.get(id.0 as usize) {
            Some(Entity2D::Circle(circle)) => Ok(*circle),
            _ => Err(SketchError::UnknownEntity(id)),
        }
    }

    fn ensure_point(&self, id: EntityId) -> Result<(), SketchError> {
        self.point(id).map(|_| ())
    }
}
