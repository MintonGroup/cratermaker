//! Slope-dependent ballistic warping of ejecta deposits (Soderblom, 1970; Richardson, 2009; Minton et al., 2019, Section 3 &
//! Fig. 6).
//!
//! Ejecta parcels emerge from the transient crater cavity (`0 < r_e < R_t`) in a conical curtain tilted with the local
//! pre-impact target plane `z(x, y) = a x + b y + c`. The component of gravity along the plane carries every parcel down the
//! slope as it flies: parcels launched downslope land farther away than on flat ground, parcels launched upslope land closer,
//! and parcels launched across the slope drift downslope, so that the deposit as a whole moves downslope (Soderblom, 1970).

use crate::CratermakerError;
use ndarray::prelude::*;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Proportionality constant `K_t` in the transient-cavity excavation-velocity scaling of
/// Richardson (2009, Eqs. 15 & 20; CTEM `module_globals.f90`).
pub const CTEM_KT: f64 = 0.85;

/// Default Holsapple (1993) velocity-scaling exponent `mu` used for ballistic ejecta warping
/// (`"Soft Rock"`, the default lunar crustal material in [`crate::target::TARGET_CATALOGUE`]).
pub const DEFAULT_BALLISTIC_MU: f64 = 0.55;

/// Minimum impact-site reference-plane slope magnitude `hypot(a, b)` required to activate
/// ballistic ejecta warping; flatter surfaces return radial distances unchanged.
pub const BALLISTIC_SLOPE_EPSILON: f64 = 1.0e-9;

/// Minimum array length for Rayon parallelization in [`ballistic_ejecta_landing`].
const BALLISTIC_PAR_MIN_LEN: usize = 4096;

/// The relative step in the launch radius of a parcel over which the derivatives of its flight are taken.
const U_STEP: f64 = 1.0e-7;

/// Precomputed `mu`-dependent excavation constants for Richardson (2009) / CTEM `ejecta_blanket`.
#[derive(Clone, Copy, Debug)]
struct BallisticConstants {
    ce1sq: f64,
    p: f64,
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
        Self { ce1sq, p }
    }
}

/// The impact-site plane `z = a x + b y + c` as a tilted frame: the horizontal unit vectors pointing down the slope and across it
/// (90 degrees anticlockwise from downslope), and the slope angle `phi`.
#[derive(Clone, Copy, Debug)]
struct SlopeFrame {
    down: [f64; 2],
    across: [f64; 2],
    cos_phi: f64,
    sin_phi: f64,
}

impl SlopeFrame {
    fn new(a: f64, b: f64) -> Self {
        let tan_phi = a.hypot(b);
        let cos_phi = 1.0 / tan_phi.mul_add(tan_phi, 1.0).sqrt();
        let down = [-a / tan_phi, -b / tan_phi];
        Self {
            down,
            across: [-down[1], down[0]],
            cos_phi,
            sin_phi: tan_phi * cos_phi,
        }
    }
}

/// The flight of the parcel launched from radius `u` (in units of the transient radius) to a height `h` above the impact-site plane.
#[derive(Clone, Copy, Debug)]
struct Flight {
    /// Distance from the center at which the parcel lands on flat ground.
    flat_range: f64,
    /// Distance from the center, in the plane, that the parcel travels toward its azimuth.
    travel: f64,
    /// Distance that the parcel drifts down the slope.
    drift: f64,
}

impl Flight {
    /// The flight of the parcel launched from radius `u`, at speed `v(u)` and at angle `theta(u) = (55 - 20 u)` degrees from the
    /// plane, or `None` if it cannot rise to the height `h`. It rises along the normal of the plane against the normal component
    /// of gravity, `g cos(phi)`, and accelerates down the slope with its component in the plane, `g sin(phi)`, so that it lands at
    /// time `t` after traveling `v cos(theta) t` toward its azimuth and `g sin(phi) t^2 / 2` down the slope, whatever its azimuth
    /// (Soderblom, 1970). Lengths are in units of the transient radius and times in units of `sqrt(R_t / g)`.
    #[inline]
    fn new(u: f64, h: f64, frame: SlopeFrame, consts: BallisticConstants) -> Option<Self> {
        let v2 = consts.ce1sq * (u.powf(-consts.p) - u).max(0.0);
        let v = v2.sqrt();
        let (sin_t, cos_t) = (55.0 - 20.0 * u).to_radians().sin_cos();
        let vn = v * sin_t;
        let disc = vn.mul_add(vn, -2.0 * frame.cos_phi * h);
        if disc < 0.0 {
            return None;
        }
        let t = (vn + disc.sqrt()) / frame.cos_phi;
        Some(Self {
            flat_range: (2.0 * v2 * sin_t).mul_add(cos_t, u),
            travel: (v * cos_t).mul_add(t, u),
            drift: 0.5 * frame.sin_phi * t * t,
        })
    }
}

/// The flat-ground landing point, in units of the transient radius, of the ejecta that lands at the point `(x, y)` (horizontal
/// coordinates in units of the transient radius) at height `h` above the impact-site plane (along its normal, in units of the
/// transient radius), and the ratio of the area on flat ground to the horizontal area on the slope, or `None` if no ejecta
/// reaches the point.
///
/// The point is reached by the parcel whose travel toward its azimuth and drift down the slope (see [`Flight::new`]) add up to
/// the in-plane position of the point. Its radius `u` is found by safeguarded Newton iteration, and the same parcel lands at
/// `u + v^2 sin(2 theta) / g` from the center toward its azimuth on flat ground.
fn flat_landing_point(
    x: f64,
    y: f64,
    h: f64,
    frame: SlopeFrame,
    consts: BallisticConstants,
) -> Option<([f64; 2], f64)> {
    // In-plane coordinates of the point, down and across the slope
    let sd = (x * frame.down[0] + y * frame.down[1]) / frame.cos_phi;
    let sa = x * frame.across[0] + y * frame.across[1];
    let s = sd.hypot(sa);
    if s <= 1.0 {
        return Some(([x, y], 1.0));
    }
    let flight = |u: f64| Flight::new(u, h, frame, consts);
    // Positive when the parcel lands beyond the point; parcels that cannot reach its height fall short
    let miss = |u: f64| -> f64 {
        flight(u).map_or(f64::NEG_INFINITY, |f| f.travel - (sd - f.drift).hypot(sa))
    };

    // Faster parcels come from closer to the center: `miss` is negative at the rim of the transient crater, where the speed is
    // zero, and on slopes gentler than `cot(55 deg)` (35 degrees) it is positive for small `u`. On steeper slopes the fastest
    // parcels launched upslope are carried back down past the crater, and the slowest parcel that reaches the point is taken.
    const U_MIN: f64 = 1.0e-3;
    let (mut lo, f_lo) = (U_MIN, miss(U_MIN));
    let mut hi = 1.0;
    if f_lo.is_nan() || f_lo <= 0.0 {
        const N_SCAN: usize = 64;
        lo = (1..=N_SCAN).find_map(|k| {
            let u = 1.0 - (1.0 - U_MIN) * k as f64 / N_SCAN as f64;
            if miss(u) > 0.0 {
                Some(u)
            } else {
                hi = u;
                None
            }
        })?;
    }

    // Newton iteration from the parcel that lands at the distance of the point on flat ground (`u^-p - u = (s - u) / c_e1^2`, with
    // `sin(2 theta)` taken as 1 and `u` on its right side as 1), falling back to bisection when a step leaves the bracket
    let mut u = (1.0 + (s - 1.0) / consts.ce1sq)
        .powf(-1.0 / consts.p)
        .clamp(lo, hi);
    let mut f_u = miss(u);
    for _ in 0..100 {
        if f_u > 0.0 {
            lo = u;
        } else {
            hi = u;
        }
        if f_u.abs() <= 1.0e-12 * s || hi - lo <= 1.0e-15 {
            break;
        }
        let du = U_STEP * u;
        let slope = (miss(u - du) - f_u) / -du;
        let next = u - f_u / slope;
        u = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
        f_u = miss(u);
    }
    // No parcel reaches a point above the line of its launch (the bracket then closes on the edge of the reachable heights)
    if f_u.is_nan() || f_u.abs() > 1.0e-9 * s {
        return None;
    }

    let f = flight(u)?;
    // The azimuth of the launch, in the plane, measured from the downslope direction, carried onto flat ground
    let (wd, wa) = (sd - f.drift, sa);
    let w = wd.hypot(wa);
    if !(w > 0.0 && f.flat_range.is_finite()) {
        return None;
    }
    let (cos_b, sin_b) = (wd / w, wa / w);
    let q = [
        f.flat_range * cos_b.mul_add(frame.down[0], sin_b * frame.across[0]),
        f.flat_range * cos_b.mul_add(frame.down[1], sin_b * frame.across[1]),
    ];

    // The ratio of the areas: the flat-ground point `flat_range(u) (cos b, sin b)` and the in-plane point
    // `travel(u) (cos b, sin b) + drift(u) (1, 0)` (down and across the slope) span areas `flat_range flat_range' du db` and
    // `travel (travel' + drift' cos b) du db`, and the horizontal area is `cos(phi)` times the area in the plane
    let du = U_STEP * u;
    let jacobian = match (flight(u + du), flight(u - du)) {
        (Some(fp), Some(fm)) => {
            let d_flat = (fp.flat_range - fm.flat_range) / (2.0 * du);
            let d_travel = (fp.travel - fm.travel) / (2.0 * du);
            let d_drift = (fp.drift - fm.drift) / (2.0 * du);
            (f.flat_range * d_flat / (frame.cos_phi * w * d_drift.mul_add(cos_b, d_travel)))
                .max(0.0)
        }
        _ => 0.0,
    };
    Some((q, if jacobian.is_finite() { jacobian } else { 0.0 }))
}

/// The flat-ground origin of the ejecta that lands at each point of a sloped impact site: see [`ballistic_ejecta_landing`].
#[derive(Clone, Debug)]
pub struct BallisticLanding {
    /// Distance (m) from the crater center at which the same ejecta lands on flat ground (`f64::INFINITY` where no ejecta lands).
    pub distance: Array1<f64>,
    /// Bearing (radians clockwise from north) along which the same ejecta lands on flat ground.
    pub bearing: Array1<f64>,
    /// Area on flat ground per unit area on the slope of the ejecta that lands there (`0` where no ejecta lands).
    pub jacobian: Array1<f64>,
}

/// Finds, for each point of a sloped impact site, where the ejecta that lands there would land on flat ground (Soderblom, 1970).
///
/// The ejecta of a crater on the plane `z = a x + b y + c` is launched from the transient cavity in a conical curtain tilted with
/// the plane, at the speeds of the excavation flow of Richardson (2009) and at angles from the plane that steepen from 35 degrees
/// at the rim of the transient crater to 55 degrees at its center. The component of gravity in the plane carries each parcel down
/// the slope as it flies, so that the parcels launched downslope land farther away than on flat ground and those launched upslope
/// land closer, and those launched across the slope drift downslope. Each point is mapped to the flat-ground landing point of the
/// parcel that reaches it, and the thickness of the deposit there is the flat-ground thickness at that point times the ratio of
/// the areas (the `jacobian`), which keeps the volume of the ejecta.
///
/// # Arguments
///
/// * `radial_distances` - Distance (m) of each point from the crater center.
/// * `proj_x`, `proj_y` - East and north coordinates (m) of each point in the tangent plane of the crater center, giving its
///   direction.
/// * `surface_elevation` - Elevation (m) of the surface at each point, in the datum of the plane.
/// * `plane` - The coefficients `(a, b, c)` of the impact-site plane.
/// * `transient_radius` - Radius (m) of the transient crater.
/// * `mu` - Velocity-scaling exponent of the target.
///
/// On a level plane, and at points within the transient crater, each point is its own flat-ground landing point.
pub fn ballistic_ejecta_landing(
    radial_distances: ArrayView1<'_, f64>,
    proj_x: ArrayView1<'_, f64>,
    proj_y: ArrayView1<'_, f64>,
    surface_elevation: ArrayView1<'_, f64>,
    plane: (f64, f64, f64),
    transient_radius: f64,
    mu: f64,
) -> crate::Result<BallisticLanding> {
    let n = radial_distances.len();
    if proj_x.len() != n || proj_y.len() != n || surface_elevation.len() != n {
        return Err(CratermakerError::DimensionMismatch(format!(
            "radial_distances ({n}), proj_x ({}), proj_y ({}), and surface_elevation ({}) must have identical lengths",
            proj_x.len(),
            proj_y.len(),
            surface_elevation.len(),
        )));
    }
    let bearing_of = |x: f64, y: f64| x.atan2(y).rem_euclid(TAU);
    let (a, b, c) = plane;
    let level = !(a.is_finite() && b.is_finite() && c.is_finite())
        || a.hypot(b) <= BALLISTIC_SLOPE_EPSILON
        || !(transient_radius.is_finite() && transient_radius > 0.0);
    if level {
        return Ok(BallisticLanding {
            distance: radial_distances.to_owned(),
            bearing: Array1::from_iter(
                proj_x
                    .iter()
                    .zip(proj_y.iter())
                    .map(|(&x, &y)| bearing_of(x, y)),
            ),
            jacobian: Array1::ones(n),
        });
    }

    let frame = SlopeFrame::new(a, b);
    let consts = BallisticConstants::new(mu);
    let rt = transient_radius;
    // Returns the flat-ground distance, bearing, and area ratio of point `i`
    let eval = |i: usize| -> (f64, f64, f64) {
        let r = radial_distances[i];
        let (px, py) = (proj_x[i], proj_y[i]);
        let p = px.hypot(py);
        if !(r.is_finite() && r > 0.0 && p > 0.0 && surface_elevation[i].is_finite()) {
            return (r, bearing_of(px, py), 1.0);
        }
        // The point on the plane at distance `r` in the direction of the point, in units of the transient radius, and its height
        // above the plane along the normal
        let (x, y) = (r * px / (p * rt), r * py / (p * rt));
        let h = (surface_elevation[i] - c - a * px * r / p - b * py * r / p) * frame.cos_phi / rt;
        let Some((q, jacobian)) = flat_landing_point(x, y, h, frame, consts) else {
            return (f64::INFINITY, bearing_of(px, py), 0.0);
        };
        (rt * q[0].hypot(q[1]), bearing_of(q[0], q[1]), jacobian)
    };

    let out: Vec<(f64, f64, f64)> =
        if n < BALLISTIC_PAR_MIN_LEN || (rayon::current_thread_index().is_some() && n < 16_384) {
            (0..n).map(eval).collect()
        } else {
            (0..n)
                .into_par_iter()
                .with_min_len(BALLISTIC_PAR_MIN_LEN)
                .map(eval)
                .collect()
        };
    let mut landing = BallisticLanding {
        distance: Array1::zeros(n),
        bearing: Array1::zeros(n),
        jacobian: Array1::zeros(n),
    };
    for (i, (d, br, j)) in out.into_iter().enumerate() {
        landing.distance[i] = d;
        landing.bearing[i] = br;
        landing.jacobian[i] = j;
    }
    Ok(landing)
}
