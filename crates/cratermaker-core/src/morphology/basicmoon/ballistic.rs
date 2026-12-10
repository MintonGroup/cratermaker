//! Slope-dependent ballistic warping of ejecta deposits (Ross, 1968; Soderblom, 1970;
//! Richardson, 2009; Minton et al., 2019, Section 3 & Fig. 6).
//!
//! Ejecta parcels emerge from the transient crater cavity (`0 < r_e < R_t`) in a conical curtain
//! tilted perpendicular to the local pre-impact target plane `z(x, y) = a x + b y + c`. Parcels
//! launched downslope travel farther before intersecting the falling terrain, whereas parcels
//! launched upslope intersect the rising terrain earlier (or turn around before reaching steep
//! upslope elevations), producing the downslope ejecta mass asymmetry illustrated in Fig. 6 of
//! Minton et al. (2019).

use crate::{ArrayResult, CratermakerError};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::f64::consts::{FRAC_PI_2, PI};

/// Proportionality constant `K_t` in the transient-cavity excavation-velocity scaling of
/// Richardson (2009, Eqs. 15 & 20; CTEM `module_globals.f90`).
pub const CTEM_KT: f64 = 0.85;

/// Default Holsapple (1993) velocity-scaling exponent `mu` used for ballistic ejecta warping
/// (`"Soft Rock"`, the default lunar crustal material in [`crate::target::TARGET_CATALOGUE`]).
pub const DEFAULT_BALLISTIC_MU: f64 = 0.55;

/// Minimum impact-site reference-plane slope magnitude `hypot(a, b)` required to activate
/// ballistic ejecta warping; flatter surfaces return radial distances unchanged.
pub const BALLISTIC_SLOPE_EPSILON: f64 = 1.0e-9;

/// Minimum array length for Rayon parallelization in [`ballistic_ejecta_distances`].
const BALLISTIC_PAR_MIN_LEN: usize = 4096;

/// Precomputed `mu`-dependent excavation constants for Richardson (2009) / CTEM `ejecta_blanket`.
#[derive(Clone, Copy, Debug)]
struct BallisticConstants {
    ce1sq: f64,
    p: f64,
    inv_p: f64,
}

impl BallisticConstants {
    #[inline]
    fn new(mu: f64) -> Self {
        let mu_eff = if mu.is_finite() && mu > 0.0 {
            mu.clamp(0.2, 1.0)
        } else {
            DEFAULT_BALLISTIC_MU
        };
        let ct = CTEM_KT * (PI / 3.0).powf(1.0 / 6.0);
        let mu_ratio = mu_eff / (1.0 + mu_eff);
        let ce1sq = (2.0 / (ct * ct)) * mu_ratio * mu_ratio;
        let p = 6.0 / mu_eff;
        Self {
            ce1sq,
            p,
            inv_p: 1.0 / p,
        }
    }

    /// Solve `u^-p - u = delta` for `u in (0, 1]` using 2 safeguarded Newton steps from `(1 + delta)^(-1/p)`.
    #[inline]
    fn invert_velocity_dim(self, delta: f64) -> f64 {
        if delta <= 0.0 {
            return 1.0;
        }
        // Lower bound `(1 + delta)^(-1/p)` and upper bound `delta^(-1/p)` strictly bracket the unique root on `(0, 1)`.
        let mut u = (1.0 + delta).powf(-self.inv_p);
        for _ in 0..3 {
            let up = u.powf(-self.p);
            let h = up - u - delta;
            let neg_dh = self.p * up / u + 1.0;
            u = (u + h / neg_dh).clamp(1.0e-9, 1.0);
        }
        u
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn eval_ballistic_distance_with_consts(
    r: f64,
    proj_x: f64,
    proj_y: f64,
    surface_elevation: f64,
    plane_a: f64,
    plane_b: f64,
    plane_c: f64,
    transient_radius: f64,
    consts: BallisticConstants,
) -> f64 {
    if !r.is_finite()
        || r <= 0.0
        || !transient_radius.is_finite()
        || transient_radius <= 0.0
        || !plane_a.is_finite()
        || !plane_b.is_finite()
        || !plane_c.is_finite()
        || !surface_elevation.is_finite()
    {
        return r;
    }

    let slope_sq = plane_a * plane_a + plane_b * plane_b;
    if slope_sq <= BALLISTIC_SLOPE_EPSILON * BALLISTIC_SLOPE_EPSILON || r <= transient_radius {
        return r;
    }

    let baseline = plane_a * proj_x + plane_b * proj_y;
    let alpha = baseline.atan2(r);
    if alpha.abs() <= f64::EPSILON
        && (surface_elevation - plane_c).abs() <= BALLISTIC_SLOPE_EPSILON * r
    {
        return r;
    }

    // Forward horizontal flight requires `psi_0(u) = (55 - 20*u)_deg + alpha < 90_deg`.
    let u_min = ((alpha.to_degrees() - 35.0) / 20.0 + 1.0e-7).max(1.0e-7);
    let u_max = (1.0_f64 - 1.0e-12).min((r / transient_radius) * (1.0 - 1.0e-12));
    if u_min >= u_max {
        return f64::INFINITY;
    }

    let delta_flat = ((r / transient_radius) - 1.0).max(0.0) / consts.ce1sq;
    let mut u = consts.invert_velocity_dim(delta_flat).clamp(u_min, u_max);
    let (sin_alpha, cos_alpha) = alpha.sin_cos();

    for iter in 0..32 {
        let erad = u * transient_radius;
        let lrange = r - erad;
        if lrange <= 0.0 {
            return f64::INFINITY;
        }
        let ejtheta = (55.0 - 20.0 * u).to_radians();
        let psi0 = ejtheta + alpha;
        let ejheight = plane_c + erad * sin_alpha;
        let landslope = (surface_elevation - ejheight).atan2(lrange);

        if psi0 >= FRAC_PI_2 - 1.0e-9 {
            return f64::INFINITY;
        }
        if psi0 <= landslope + 1.0e-9 {
            // Smaller `u` (closer to crater center) launches at steeper `ejtheta` up to 55 deg.
            if u > u_min + 1.0e-6 {
                u = 0.5 * (u + u_min);
                continue;
            }
            return f64::INFINITY;
        }

        let denom = (2.0 * psi0 - landslope).sin() - landslope.sin();
        if denom <= 1.0e-12 {
            return f64::INFINITY;
        }

        let v_req_dim = (lrange / transient_radius) * cos_alpha / denom;
        if !(v_req_dim.is_finite() && v_req_dim >= 0.0) {
            return f64::INFINITY;
        }

        let u_raw = consts.invert_velocity_dim(v_req_dim / consts.ce1sq);
        if !u_raw.is_finite() || u_raw < u_min {
            return f64::INFINITY;
        }
        let u_cand = u_raw.min(u_max);
        if (u_cand - u).abs() <= 1.0e-9 * u {
            u = u_cand;
            break;
        }
        u = if iter >= 12 {
            0.5 * (u + u_cand)
        } else {
            u_cand
        };
    }

    let ejtheta = (55.0 - 20.0 * u).to_radians();
    let v_ej_dim = consts.ce1sq * (u.powf(-consts.p) - u).max(0.0);
    transient_radius * (u + v_ej_dim * (2.0 * ejtheta).sin())
}

/// Compute the flat-plane equivalent landing distance `r_eq` (m) at a single point `(r, proj_x, proj_y)`
/// with pre-impact elevation `surface_elevation` relative to impact-site plane `(plane_a, plane_b, plane_c)`.
///
/// Returns `f64::INFINITY` when no forward ballistic trajectory from `(0, transient_radius)` can reach the point.
#[inline]
#[allow(clippy::too_many_arguments)]
pub fn ballistic_ejecta_distance_one(
    r: f64,
    proj_x: f64,
    proj_y: f64,
    surface_elevation: f64,
    plane_a: f64,
    plane_b: f64,
    plane_c: f64,
    transient_radius: f64,
    mu: f64,
) -> f64 {
    eval_ballistic_distance_with_consts(
        r,
        proj_x,
        proj_y,
        surface_elevation,
        plane_a,
        plane_b,
        plane_c,
        transient_radius,
        BallisticConstants::new(mu),
    )
}

/// Vectorized evaluation of [`ballistic_ejecta_distance_one`] across 1-D region arrays.
pub fn ballistic_ejecta_distances(
    radial_distances: ArrayView1<'_, f64>,
    proj_x: ArrayView1<'_, f64>,
    proj_y: ArrayView1<'_, f64>,
    surface_elevation: ArrayView1<'_, f64>,
    plane: (f64, f64, f64),
    transient_radius: f64,
    mu: f64,
) -> ArrayResult {
    let n = radial_distances.len();
    if proj_x.len() != n || proj_y.len() != n || surface_elevation.len() != n {
        return Err(CratermakerError::DimensionMismatch(format!(
            "radial_distances ({n}), proj_x ({}), proj_y ({}), and surface_elevation ({}) must have identical lengths",
            proj_x.len(),
            proj_y.len(),
            surface_elevation.len(),
        )));
    }
    let (a, b, c) = plane;
    let slope_sq = a * a + b * b;
    if !(a.is_finite() && b.is_finite() && c.is_finite())
        || slope_sq <= BALLISTIC_SLOPE_EPSILON * BALLISTIC_SLOPE_EPSILON
        || !(transient_radius.is_finite() && transient_radius > 0.0)
    {
        return Ok(radial_distances.to_owned());
    }

    let consts = BallisticConstants::new(mu);
    let eval_idx = |i: usize| {
        eval_ballistic_distance_with_consts(
            radial_distances[i],
            proj_x[i],
            proj_y[i],
            surface_elevation[i],
            a,
            b,
            c,
            transient_radius,
            consts,
        )
    };

    let out =
        if n < BALLISTIC_PAR_MIN_LEN || (rayon::current_thread_index().is_some() && n < 16_384) {
            (0..n).map(eval_idx).collect::<Vec<f64>>()
        } else {
            (0..n)
                .into_par_iter()
                .with_min_len(BALLISTIC_PAR_MIN_LEN)
                .map(eval_idx)
                .collect::<Vec<f64>>()
        };
    Ok(Array1::from_vec(out))
}
