//! Scalar bracketed root finding via Brent's (1973) Dekker-Brent algorithm.
//!
//! Reference: R. P. Brent (1973), *Algorithms for Minimization without Derivatives*,
//! Prentice-Hall, Chapter 4 (combining bisection, secant, and inverse quadratic interpolation).

use crate::{CratermakerError, Result};

/// Default absolute tolerance for [`brentq`].
pub const BRENTQ_XTOL: f64 = 2e-12;

/// Default relative tolerance for [`brentq`] (`4 * f64::EPSILON`).
pub const BRENTQ_RTOL: f64 = 4.0 * f64::EPSILON;

/// Default maximum number of iterations for [`brentq`].
pub const BRENTQ_MAXITER: usize = 100;

/// Outcome of a bracketed root search.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum BrentqResult {
    /// Root converged within `xtol + rtol * |x|`.
    Converged(f64),
    /// Iteration limit reached; carries the best iterate so far.
    NotConverged(f64),
    /// Endpoints do not bracket a sign change.
    SignError,
}

/// Find a root of `f` on `[xa, xb]` using Brent's (1973) bracketed method.
///
/// # Arguments
///
/// * `f` - Scalar objective function, which may return an error.
/// * `xa`, `xb` - Initial bracket endpoints (`f(xa)` and `f(xb)` must have opposite signs or vanish).
/// * `xtol`, `rtol` - Absolute and relative stopping tolerances (`xtol + rtol * |b|`).
/// * `maxiter` - Maximum number of iterations.
pub fn brentq<F>(
    mut f: F,
    xa: f64,
    xb: f64,
    xtol: f64,
    rtol: f64,
    maxiter: usize,
) -> Result<BrentqResult>
where
    F: FnMut(f64) -> Result<f64>,
{
    let mut eval = |x: f64| -> Result<f64> {
        let fx = f(x)?;
        if fx.is_nan() {
            return Err(CratermakerError::ConvergenceFailure(format!(
                "The function value at x={x:.6} is NaN; solver cannot converge."
            )));
        }
        Ok(fx)
    };

    let mut a = xa;
    let mut b = xb;
    let mut fa = eval(a)?;
    let mut fb = eval(b)?;
    if fa == 0.0 {
        return Ok(BrentqResult::Converged(a));
    }
    if fb == 0.0 {
        return Ok(BrentqResult::Converged(b));
    }
    if fa.is_sign_negative() == fb.is_sign_negative() {
        return Ok(BrentqResult::SignError);
    }

    // `c` is the contrapoint (`fb` and `fc` straddle zero); `a` is the previous iterate `b`.
    let mut c = a;
    let mut fc = fa;
    let mut d = b - a;
    let mut e = d;

    for _ in 0..maxiter {
        if fb != 0.0 && fc != 0.0 && fb.is_sign_negative() == fc.is_sign_negative() {
            c = a;
            fc = fa;
            d = b - a;
            e = d;
        }
        if fc.abs() < fb.abs() {
            a = b;
            b = c;
            c = a;
            fa = fb;
            fb = fc;
            fc = fa;
        }

        let tol = 0.5 * (xtol + rtol * b.abs());
        let mid = 0.5 * (c - b);
        if fb == 0.0 || mid.abs() <= tol {
            return Ok(BrentqResult::Converged(b));
        }

        if e.abs() >= tol && fa.abs() > fb.abs() {
            let s = fb / fa;
            let (mut p, mut q) = if a == c {
                // Secant step
                (2.0 * mid * s, 1.0 - s)
            } else {
                // Inverse quadratic interpolation through `(a, fa)`, `(b, fb)`, `(c, fc)`
                let q_ratio = fa / fc;
                let r_ratio = fb / fc;
                (
                    s * (2.0 * mid * q_ratio * (q_ratio - r_ratio) - (b - a) * (r_ratio - 1.0)),
                    (q_ratio - 1.0) * (r_ratio - 1.0) * (s - 1.0),
                )
            };
            if p > 0.0 {
                q = -q;
            } else {
                p = -p;
            }
            if 2.0 * p < (3.0 * mid * q - (tol * q).abs()).min((e * q).abs()) {
                e = d;
                d = p / q;
            } else {
                d = mid;
                e = mid;
            }
        } else {
            d = mid;
            e = mid;
        }

        a = b;
        fa = fb;
        if d.abs() > tol {
            b += d;
        } else {
            b += tol.copysign(mid);
        }
        fb = eval(b)?;
    }
    Ok(BrentqResult::NotConverged(b))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_simple_roots() {
        let root = |f: &dyn Fn(f64) -> f64, a, b| match brentq(
            |x| Ok(f(x)),
            a,
            b,
            BRENTQ_XTOL,
            BRENTQ_RTOL,
            BRENTQ_MAXITER,
        )
        .unwrap()
        {
            BrentqResult::Converged(x) => x,
            other => panic!("did not converge: {other:?}"),
        };
        assert!((root(&|x| x * x - 2.0, 0.0, 2.0) - 2f64.sqrt()).abs() < 1e-11);
        assert!((root(&|x| x.cos() - x, 0.0, 1.0) - 0.739_085_133_215_160_6).abs() < 1e-11);
    }

    #[test]
    fn endpoint_roots_and_sign_errors() {
        let r = brentq(Ok, 0.0, 1.0, BRENTQ_XTOL, BRENTQ_RTOL, BRENTQ_MAXITER).unwrap();
        assert_eq!(r, BrentqResult::Converged(0.0));
        let r = brentq(
            |x| Ok(x + 5.0),
            0.0,
            1.0,
            BRENTQ_XTOL,
            BRENTQ_RTOL,
            BRENTQ_MAXITER,
        )
        .unwrap();
        assert_eq!(r, BrentqResult::SignError);
        assert!(
            brentq(
                |_| Ok(f64::NAN),
                0.0,
                1.0,
                BRENTQ_XTOL,
                BRENTQ_RTOL,
                BRENTQ_MAXITER
            )
            .is_err()
        );
    }
}
