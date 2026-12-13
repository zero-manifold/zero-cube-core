//! Free parameters (`f64`), symbolic [`Expr`] tree, and exact Jacobian differentiation (`F31-F32`).

use std::ops::{Add, Div, Mul, Neg, Sub};

use serde::{Deserialize, Serialize};
use zc_math::DEFAULT_TOLERANCE;

use crate::SketchError;

/// Typed identifier for a free scalar parameter in [`ParamStore`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
pub struct ParamId(pub u32);

/// Flat arena of free scalar sketch parameters (`f64`).
#[derive(Debug, Default, Clone, PartialEq, Serialize, Deserialize)]
pub struct ParamStore {
    values: Vec<f64>,
}

impl ParamStore {
    /// Creates an empty parameter store.
    pub fn new() -> Self {
        Self::default()
    }

    /// Allocates a new free parameter initialized to `value`.
    pub fn add(&mut self, value: f64) -> Result<ParamId, SketchError> {
        let id = ParamId(self.values.len() as u32);
        if !value.is_finite() {
            return Err(SketchError::NonFiniteParam(id));
        }
        self.values.push(value);
        Ok(id)
    }

    /// Reads the current value of `id`.
    pub fn get(&self, id: ParamId) -> Result<f64, SketchError> {
        self.values
            .get(id.0 as usize)
            .copied()
            .ok_or(SketchError::UnknownParam(id))
    }

    /// Updates the value of `id`.
    pub fn set(&mut self, id: ParamId, value: f64) -> Result<(), SketchError> {
        if !value.is_finite() {
            return Err(SketchError::NonFiniteParam(id));
        }
        let slot = self
            .values
            .get_mut(id.0 as usize)
            .ok_or(SketchError::UnknownParam(id))?;
        *slot = value;
        Ok(())
    }

    /// Number of parameters stored.
    pub fn len(&self) -> usize {
        self.values.len()
    }

    /// Returns `true` if no parameters are stored.
    pub fn is_empty(&self) -> bool {
        self.values.is_empty()
    }

    /// Immutable slice of parameter values.
    pub fn values(&self) -> &[f64] {
        &self.values
    }
}

/// Symbolic expression tree for sketch constraint residuals.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Expr {
    /// Constant scalar.
    Const(f64),
    /// Reference to a free parameter.
    Param(ParamId),
    /// `a + b`
    Add(Box<Expr>, Box<Expr>),
    /// `a - b`
    Sub(Box<Expr>, Box<Expr>),
    /// `a * b`
    Mul(Box<Expr>, Box<Expr>),
    /// `a / b`
    Div(Box<Expr>, Box<Expr>),
    /// `-a`
    Neg(Box<Expr>),
    /// `a^2`
    Square(Box<Expr>),
    /// `sqrt(a)`
    Sqrt(Box<Expr>),
    /// `sin(a)`
    Sin(Box<Expr>),
    /// `cos(a)`
    Cos(Box<Expr>),
}

impl Expr {
    /// Constant expression.
    pub fn constant(v: f64) -> Self {
        Self::Const(v)
    }

    /// Parameter reference expression.
    pub fn param(id: ParamId) -> Self {
        Self::Param(id)
    }

    /// Addition `self + rhs`.
    pub fn plus(self, rhs: Self) -> Self {
        Self::Add(Box::new(self), Box::new(rhs))
    }

    /// Subtraction `self - rhs`.
    pub fn minus(self, rhs: Self) -> Self {
        Self::Sub(Box::new(self), Box::new(rhs))
    }

    /// Multiplication `self * rhs`.
    pub fn times(self, rhs: Self) -> Self {
        Self::Mul(Box::new(self), Box::new(rhs))
    }

    /// Division `self / rhs`.
    pub fn over(self, rhs: Self) -> Self {
        Self::Div(Box::new(self), Box::new(rhs))
    }

    /// Negation `-self`.
    pub fn negate(self) -> Self {
        Self::Neg(Box::new(self))
    }

    /// Square `self^2`.
    pub fn square(self) -> Self {
        Self::Square(Box::new(self))
    }

    /// Square root `sqrt(self)`.
    pub fn sqrt(self) -> Self {
        Self::Sqrt(Box::new(self))
    }

    /// Sine `sin(self)`.
    pub fn sin(self) -> Self {
        Self::Sin(Box::new(self))
    }

    /// Cosine `cos(self)`.
    pub fn cos(self) -> Self {
        Self::Cos(Box::new(self))
    }

    /// Evaluates the expression at the current parameter values.
    pub fn eval(&self, store: &ParamStore) -> Result<f64, SketchError> {
        match self {
            Self::Const(v) => Ok(*v),
            Self::Param(id) => store.get(*id),
            Self::Add(a, b) => Ok(a.eval(store)? + b.eval(store)?),
            Self::Sub(a, b) => Ok(a.eval(store)? - b.eval(store)?),
            Self::Mul(a, b) => Ok(a.eval(store)? * b.eval(store)?),
            Self::Div(a, b) => {
                let av = a.eval(store)?;
                let bv = b.eval(store)?;
                if bv.abs() <= DEFAULT_TOLERANCE * DEFAULT_TOLERANCE {
                    return Err(SketchError::DomainError("division by zero"));
                }
                Ok(av / bv)
            }
            Self::Neg(a) => Ok(-a.eval(store)?),
            Self::Square(a) => {
                let av = a.eval(store)?;
                Ok(av * av)
            }
            Self::Sqrt(a) => {
                let av = a.eval(store)?;
                if av < 0.0 {
                    return Err(SketchError::DomainError("sqrt of negative value"));
                }
                Ok(av.sqrt())
            }
            Self::Sin(a) => Ok(a.eval(store)?.sin()),
            Self::Cos(a) => Ok(a.eval(store)?.cos()),
        }
    }

    /// Symbolic partial derivative `d(self)/d(target)`.
    pub fn diff(&self, target: ParamId) -> Self {
        match self {
            Self::Const(_) => Self::Const(0.0),
            Self::Param(id) => Self::Const(if *id == target { 1.0 } else { 0.0 }),
            Self::Add(a, b) => a.diff(target).add(b.diff(target)),
            Self::Sub(a, b) => a.diff(target).sub(b.diff(target)),
            Self::Mul(a, b) => {
                let da = a.diff(target);
                let db = b.diff(target);
                da.mul((**b).clone()).add((**a).clone().mul(db))
            }
            Self::Div(a, b) => {
                let da = a.diff(target);
                let db = b.diff(target);
                let num = da.mul((**b).clone()).sub((**a).clone().mul(db));
                num.div((**b).clone().square())
            }
            Self::Neg(a) => a.diff(target).neg(),
            Self::Square(a) => Self::Const(2.0).mul((**a).clone()).mul(a.diff(target)),
            Self::Sqrt(a) => a
                .diff(target)
                .div(Self::Const(2.0).mul((**a).clone().sqrt())),
            Self::Sin(a) => (**a).clone().cos().mul(a.diff(target)),
            Self::Cos(a) => (**a).clone().sin().neg().mul(a.diff(target)),
        }
    }

    /// Evaluates `(value, gradient)` in a single pass using exact reverse-mode accumulation.
    pub fn eval_and_grad(&self, store: &ParamStore) -> Result<(f64, Vec<f64>), SketchError> {
        let mut grad = vec![0.0_f64; store.len()];
        let val = self.eval_reverse(store, 1.0, &mut grad)?;
        Ok((val, grad))
    }

    fn eval_reverse(
        &self,
        store: &ParamStore,
        seed: f64,
        grad: &mut [f64],
    ) -> Result<f64, SketchError> {
        match self {
            Self::Const(v) => Ok(*v),
            Self::Param(id) => {
                let val = store.get(*id)?;
                if let Some(slot) = grad.get_mut(id.0 as usize) {
                    *slot += seed;
                }
                Ok(val)
            }
            Self::Add(a, b) => {
                let av = a.eval_reverse(store, seed, grad)?;
                let bv = b.eval_reverse(store, seed, grad)?;
                Ok(av + bv)
            }
            Self::Sub(a, b) => {
                let av = a.eval_reverse(store, seed, grad)?;
                let bv = b.eval_reverse(store, -seed, grad)?;
                Ok(av - bv)
            }
            Self::Mul(a, b) => {
                let av = a.eval(store)?;
                let bv = b.eval(store)?;
                let _ = a.eval_reverse(store, seed * bv, grad)?;
                let _ = b.eval_reverse(store, seed * av, grad)?;
                Ok(av * bv)
            }
            Self::Div(a, b) => {
                let av = a.eval(store)?;
                let bv = b.eval(store)?;
                if bv.abs() <= DEFAULT_TOLERANCE * DEFAULT_TOLERANCE {
                    return Err(SketchError::DomainError("division by zero"));
                }
                let _ = a.eval_reverse(store, seed / bv, grad)?;
                let _ = b.eval_reverse(store, -seed * av / (bv * bv), grad)?;
                Ok(av / bv)
            }
            Self::Neg(a) => Ok(-a.eval_reverse(store, -seed, grad)?),
            Self::Square(a) => {
                let av = a.eval(store)?;
                let _ = a.eval_reverse(store, seed * 2.0 * av, grad)?;
                Ok(av * av)
            }
            Self::Sqrt(a) => {
                let av = a.eval(store)?;
                if av <= DEFAULT_TOLERANCE * DEFAULT_TOLERANCE {
                    return Err(SketchError::DomainError(
                        "sqrt derivative undefined at <= 0",
                    ));
                }
                let s = av.sqrt();
                let _ = a.eval_reverse(store, seed / (2.0 * s), grad)?;
                Ok(s)
            }
            Self::Sin(a) => {
                let av = a.eval(store)?;
                let _ = a.eval_reverse(store, seed * av.cos(), grad)?;
                Ok(av.sin())
            }
            Self::Cos(a) => {
                let av = a.eval(store)?;
                let _ = a.eval_reverse(store, -seed * av.sin(), grad)?;
                Ok(av.cos())
            }
        }
    }
}

impl std::ops::Add for Expr {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        self.plus(rhs)
    }
}

impl std::ops::Sub for Expr {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        self.minus(rhs)
    }
}

impl std::ops::Mul for Expr {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self::Output {
        self.times(rhs)
    }
}

impl std::ops::Div for Expr {
    type Output = Self;
    fn div(self, rhs: Self) -> Self::Output {
        self.over(rhs)
    }
}

impl std::ops::Neg for Expr {
    type Output = Self;
    fn neg(self) -> Self::Output {
        self.negate()
    }
}

/// Evaluates a system of constraint equations, returning `(residuals, jacobian_rows)`.
pub fn evaluate_jacobian(
    equations: &[Expr],
    store: &ParamStore,
) -> Result<(Vec<f64>, Vec<Vec<f64>>), SketchError> {
    let mut residuals = Vec::with_capacity(equations.len());
    let mut jac = Vec::with_capacity(equations.len());
    for eq in equations {
        let (r, row) = eq.eval_and_grad(store)?;
        residuals.push(r);
        jac.push(row);
    }
    Ok((residuals, jac))
}
