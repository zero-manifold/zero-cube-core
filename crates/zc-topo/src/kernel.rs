//! Stateless-global kernel context: tolerances, cooperative cancellation, and fuel budget.

use core::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use zc_math::DEFAULT_TOLERANCE;

/// Geometric tolerances in model units (aligned with `solidcore` defaults).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Tolerances {
    /// Local coincidence neighborhood (`1e-5`).
    pub zone_tol_3d: f64,
    /// Intersection tolerance (`2e-5`).
    pub xsect_tol_3d: f64,
    /// Curve/surface approximation tolerance (`5e-6`).
    pub approx_tol_3d: f64,
    /// Angular tolerance in degrees (`0.5`).
    pub ang_tol_deg: f64,
    /// Minimum valid feature dimension (`1e-9`).
    pub min_dim_tol: f64,
}

impl Default for Tolerances {
    fn default() -> Self {
        let zone = 1.0e-5;
        Self {
            zone_tol_3d: zone,
            xsect_tol_3d: 2.0 * zone,
            approx_tol_3d: zone * 0.5,
            ang_tol_deg: 0.5,
            min_dim_tol: DEFAULT_TOLERANCE,
        }
    }
}

/// Cooperative cancellation and deterministic work budget (`fuel`) token.
#[derive(Debug, Clone, Default)]
pub struct CancelToken {
    cancelled: Arc<AtomicBool>,
    fuel_remaining: Option<Arc<AtomicU64>>,
}

impl CancelToken {
    /// Creates an unbounded, non-cancelled token.
    pub fn new() -> Self {
        Self::default()
    }

    /// Creates a token with a deterministic operation budget.
    pub fn with_fuel(fuel: u64) -> Self {
        Self {
            cancelled: Arc::new(AtomicBool::new(false)),
            fuel_remaining: Some(Arc::new(AtomicU64::new(fuel))),
        }
    }

    /// Requests cancellation of any operation observing this token.
    pub fn cancel(&self) {
        self.cancelled.store(true, Ordering::Relaxed);
    }

    /// Returns `true` if cancellation was requested.
    pub fn is_cancelled(&self) -> bool {
        self.cancelled.load(Ordering::Relaxed)
    }

    /// Consumes one unit of fuel, returning `false` if exhausted or cancelled.
    pub fn consume_fuel(&self) -> bool {
        if self.is_cancelled() {
            return false;
        }
        if let Some(ref fuel) = self.fuel_remaining {
            let mut cur = fuel.load(Ordering::Relaxed);
            loop {
                let Some(next) = cur.checked_sub(1) else {
                    return false;
                };
                match fuel.compare_exchange_weak(cur, next, Ordering::Relaxed, Ordering::Relaxed) {
                    Ok(_) => return true,
                    Err(actual) => cur = actual,
                }
            }
        }
        true
    }
}

/// Explicit kernel context passed to all B-Rep operations (no global mutable state).
#[derive(Debug, Clone, Default)]
pub struct Kernel {
    /// Active geometric tolerances.
    pub tolerances: Tolerances,
    /// Cooperative cancellation & fuel budget.
    pub cancel: CancelToken,
}

impl Kernel {
    /// Creates a kernel context with custom tolerances.
    pub fn with_tolerances(tolerances: Tolerances) -> Self {
        Self {
            tolerances,
            cancel: CancelToken::new(),
        }
    }
}
