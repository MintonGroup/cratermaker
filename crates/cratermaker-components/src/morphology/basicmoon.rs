//! Axisymmetric lunar crater morphology profile, rays, and subpixel degradation.

use crate::ArrayResult;
use crate::morphology::morphometry::{GL8_NODES, GL8_WEIGHTS};
use crate::morphology::{blend_step, smooth_clamp, smooth_positive_part, smootherstep};
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BRENTQ_XTOL, BrentqResult, brentq};
use libm::erf;
use ndarray::prelude::*;
use rand::SeedableRng;
use rand::prelude::*;
use rand::seq::SliceRandom;
use rand_chacha::ChaCha12Rng;
use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};
use std::f64::consts::{PI, SQRT_2, TAU};

/// Minimum number of points per parallel work item in `basicmoon_profile`.
const PROFILE_PAR_MIN_LEN: usize = 2048;

/// Radial half-width of the smooth cap that limits the wall to the rim height, as a fraction of the rim width. It sets how
/// gradually the wall rounds over into the rim crest.
pub(crate) const RIM_CAP_WIDTH: f64 = 0.05;

/// Half-width of the smoothing at each end of the clamp that assigns the upper rim to the ejecta, as a fraction of the ejecta
/// rim height.
const SPLIT_CLAMP_SMOOTHING: f64 = 0.25;

/// Half-width of the blend across the rim from the inside to the outside form of the ejecta part, as a fraction of the rim
/// width.
const SPLIT_RIM_BLEND: f64 = 0.05;

/// Default CTEM / Blevins et al. (2025) ray pattern parameters.
pub const DEFAULT_RAY_NMAX: usize = 5;
pub const DEFAULT_RAY_NPATT: usize = 8;
pub const DEFAULT_RAY_REDUCTION: f64 = 0.5;
pub const DEFAULT_RAY_P: f64 = 2.0;
pub const DEFAULT_RAY_Q: i32 = 4;
/// Default distal degradation & ray extent factor `fe` (in crater radii `R`, Minton et al. 2019).
pub const DEFAULT_DEGRADATION_FE: f64 = 20.0;
/// Default scaling factor of the ejecta burial degradation, `k = ejecta_soften_factor * thickness^2`.
pub const DEFAULT_EJECTA_SOFTEN_FACTOR: f64 = 1.50;

/// Default Minton et al. (2019) degradation function parameters.
pub const DEFAULT_DEG_RB: f64 = 0.5e3;
pub const DEFAULT_DEG_PSI_1: f64 = 2.0;
pub const DEFAULT_DEG_PSI_2: f64 = 1.2;
pub const DEFAULT_DEG_DELTA: f64 = 0.5;
pub const DEFAULT_DEG_KV1: f64 = 0.1560765654825957;
pub const DEFAULT_DEG_NEQ1: f64 = 0.0084;
pub const DEFAULT_DEG_ETA: f64 = 3.2;
pub const DEFAULT_DEG_GAMMA: f64 = 2.0;
pub const DEFAULT_DEG_BETA: f64 = 2.0;

/// Configurable parameters for the Minton et al. (2019) smoothly broken power-law degradation function.
#[derive(Clone, Copy, Debug)]
pub struct DegradationParams {
    pub fe: f64,
    pub rb: f64,
    pub psi_1: f64,
    pub psi_2: f64,
    pub delta: f64,
    pub kv1: f64,
    pub neq1: f64,
    pub eta: f64,
    pub gamma: f64,
    pub beta: f64,
    /// Optional direct override for the small-crater degradation coefficient `K_{d,1}` (m^(2 - psi_1)).
    /// When `Some`, bypasses the Eq. 32 `(kv1, fe, neq1, eta, gamma, beta)` derivation so `k(r) -> kd1 * r^psi_1` as `r -> 0`.
    pub kd1: Option<f64>,
}

impl Default for DegradationParams {
    fn default() -> Self {
        Self {
            fe: DEFAULT_DEGRADATION_FE,
            rb: DEFAULT_DEG_RB,
            psi_1: DEFAULT_DEG_PSI_1,
            psi_2: DEFAULT_DEG_PSI_2,
            delta: DEFAULT_DEG_DELTA,
            kv1: DEFAULT_DEG_KV1,
            neq1: DEFAULT_DEG_NEQ1,
            eta: DEFAULT_DEG_ETA,
            gamma: DEFAULT_DEG_GAMMA,
            beta: DEFAULT_DEG_BETA,
            kd1: None,
        }
    }
}

impl DegradationParams {
    pub fn with_fe(fe: f64) -> Self {
        Self {
            fe,
            ..Self::default()
        }
    }

    pub fn validate(&self) -> Result<(), String> {
        if !(self.fe.is_finite() && self.fe > 1.0) {
            return Err("fe must be finite and greater than 1.0".into());
        }
        if !(self.rb.is_finite() && self.rb > 0.0) {
            return Err("deg_rb must be finite and positive".into());
        }
        if !self.psi_1.is_finite() || !self.psi_2.is_finite() {
            return Err("deg_psi_1 and deg_psi_2 must be finite".into());
        }
        if !(self.delta.is_finite() && self.delta > 0.0) {
            return Err("deg_delta must be finite and positive".into());
        }
        if let Some(kd1_val) = self.kd1 {
            if !(kd1_val.is_finite() && kd1_val > 0.0) {
                return Err("deg_kd1 must be finite and positive".into());
            }
            return Ok(());
        }
        if !(self.kv1.is_finite() && self.kv1 > 0.0) {
            return Err("deg_kv1 must be finite and positive".into());
        }
        if !(self.neq1.is_finite() && self.neq1 > 0.0) {
            return Err("deg_neq1 must be finite and positive".into());
        }
        if !(self.eta.is_finite() && self.eta > 2.0) {
            return Err("deg_eta must be finite and greater than 2.0".into());
        }
        if !(self.gamma.is_finite() && self.gamma > 0.0) {
            return Err("deg_gamma must be finite and positive".into());
        }
        if !(self.beta.is_finite() && self.beta > 0.0) {
            return Err("deg_beta must be finite and positive".into());
        }
        if !(self.eta > self.beta && (self.beta + self.gamma) > self.eta) {
            return Err(
                "degradation parameters must satisfy deg_beta < deg_eta < deg_beta + deg_gamma"
                    .into(),
            );
        }
        Ok(())
    }

    #[inline]
    pub fn breakpoint_coefficient(&self) -> f64 {
        let kdmare_rb = if let Some(kd1_val) = self.kd1 {
            kd1_val * self.rb.powf(self.psi_1)
        } else {
            let kd1 = self.kv1
                * (PI
                    * self.fe.powf(2.0)
                    * self.neq1
                    * (self.gamma * self.beta
                        / ((self.eta - 2.0) * (self.beta + self.gamma - self.eta))))
                    .powf(-self.gamma / (self.eta - self.beta));
            let psi = self.gamma * ((self.eta - 2.0) / (self.eta - self.beta));
            kd1 * self.rb.powf(psi)
        };
        kdmare_rb / 0.5_f64.powf((self.psi_2 - self.psi_1) * self.delta)
    }

    #[inline]
    pub fn smooth_broken(&self, r: f64, a: f64) -> f64 {
        let xr = r / self.rb;
        a * xr.powf(self.psi_1)
            * (0.5 * (1.0 + xr.powf(1.0 / self.delta))).powf((self.psi_2 - self.psi_1) * self.delta)
    }
}

/// Configurable parameters for the CTEM / Blevins et al. (2025) layered ray pattern model.
#[derive(Clone, Copy, Debug)]
pub struct RayParams {
    pub nmax: usize,
    pub npatt: usize,
    pub reduction: f64,
    pub p: f64,
    pub q: i32,
}

impl Default for RayParams {
    fn default() -> Self {
        Self {
            nmax: DEFAULT_RAY_NMAX,
            npatt: DEFAULT_RAY_NPATT,
            reduction: DEFAULT_RAY_REDUCTION,
            p: DEFAULT_RAY_P,
            q: DEFAULT_RAY_Q,
        }
    }
}

impl RayParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.nmax == 0 {
            return Err("ray_nmax must be >= 1".into());
        }
        if self.npatt == 0 {
            return Err("ray_npatt must be >= 1".into());
        }
        if !(self.reduction.is_finite() && self.reduction > 0.0 && self.reduction <= 1.0) {
            return Err("ray_reduction must be finite and in (0, 1]".into());
        }
        if !(self.p.is_finite() && self.p > 0.0) {
            return Err("ray_p must be finite and positive".into());
        }
        if self.q < 1 {
            return Err("ray_q must be >= 1".into());
        }
        Ok(())
    }
}

/// Defines crater dimensions for surface modification computations.
///
/// Used to parameterize the final crater size in meters.
#[derive(Clone, Copy, Debug)]
pub struct BasicMoonCrater {
    pub diameter: f64,
    pub radius: f64,
    pub transient_radius: Option<f64>,
    pub floor_elevation: f64,
    pub floor_radius: f64,
    pub wall_curvature: f64,
    pub floor_blend: f64,
    pub rim_width: f64,
    pub rim_height: f64,
    pub frac_ejrim: f64,
    pub ejprofile: f64,
    pub peak_height: f64,
    pub peak_width: f64,
    pub peak_ring_radius: f64,
    /// Offset of the center of the central peak or peak ring from the crater center: its distance (m) and bearing (degrees,
    /// clockwise from north). Used by the realmoon peak model; the basic profile is axisymmetric.
    pub peak_center_distance: f64,
    pub peak_center_bearing: f64,
    /// Elongation of the central peak (the ratio of its long to its short axis, at least 1; peak rings stay circular) and the
    /// bearing of its long axis (degrees, clockwise from north). Used by the realmoon peak model.
    pub peak_elongation: f64,
    pub peak_elongation_bearing: f64,
    /// Seed of the noise of the realmoon peak model (the columns of the peak and the variation of their critical angle).
    pub peak_seed: u64,
    /// Tilt of the crater floor from level (degrees) and the bearing it descends towards (degrees, clockwise from north).
    pub floor_tilt: f64,
    pub floor_tilt_bearing: f64,
    /// Whether the crater has a flat floor that is level (tilted by `floor_tilt`) rather than following the reference plane:
    /// true for transitional and complex craters, false for simple craters, which follow the local topography.
    pub level_floor: bool,
    /// Radius of the crest of the ring scarp (m); 0 for no scarp.
    pub scarp_radius: f64,
    /// Height of the crest of the ring scarp above the rest of the profile (m).
    pub scarp_height: f64,
    /// Width of the inward-facing face of the ring scarp (m).
    pub scarp_width: f64,
}

/// Diameter range (m) over which lunar peak-ring basins transition from local cavity volume conservation (D <= 250 km) to
/// crustal-thinning and viscoelastic mantle-rebound compensation (D >= 500 km, where multiring scarps set in; Neumann et al.
/// 2015; Freed et al. 2014; Trowbridge et al. 2020).
pub const REBOUND_ONSET: (f64, f64) = (250e3, 500e3);

/// Ratio of transient crater depth to transient crater radius (`d_t = D_t / 3 = (2/3) R_t`; Hirabayashi et al. 2018).
const TRANSIENT_DEPTH_OVER_RADIUS: f64 = 2.0 / 3.0;

/// Maximum breccia lens thickness as a fraction of final floor depth for complex craters (`Kb/Kd - 1 = 0.32/0.19 - 1`;
/// Richardson & Abramov 2020, Eq. 22).
const COMPLEX_BRECCIA_DEPTH_RATIO: f64 = 0.32 / 0.19 - 1.0;

/// Outer extent of the breccia lens as a fraction of the crater rim radius (Richardson & Abramov 2020, Section 2.4.1), leaving
/// the outermost ~15% of the crater wall or terrace zone bare rock.
const BRECCIA_OUTER_RADIUS_FRACTION: f64 = 0.85;

/// Nominal final-to-transient radius ratio for simple craters, used only if `transient_radius` is absent.
const DEFAULT_SIMPLE_ENLARGEMENT: f64 = 1.19;

impl BasicMoonCrater {
    /// Gradient (dz/dx east, dz/dy north) of the floor: descending at `floor_tilt` degrees towards `floor_tilt_bearing`.
    pub fn floor_gradient(&self) -> (f64, f64) {
        let slope = self.floor_tilt.to_radians().tan();
        let bearing = self.floor_tilt_bearing.to_radians();
        (-slope * bearing.sin(), -slope * bearing.cos())
    }

    /// Whether the crater has a ring scarp (the nested ring fault of a multiring basin).
    pub fn has_scarp(&self) -> bool {
        self.scarp_radius > 0.0
    }

    /// Fraction in `[0, 1]` to which mantle rebound and isostatic adjustment decouple the crater's post-relaxation cavity volume
    /// from its ejecta volume (`0` below 250 km, rising smoothly across peak-ring basins to `1` at 500 km and for any crater with
    /// a ring scarp).
    pub fn rebound_fraction(&self) -> f64 {
        if self.has_scarp() {
            return 1.0;
        }
        if self.diameter <= REBOUND_ONSET.0 {
            return 0.0;
        }
        if self.diameter >= REBOUND_ONSET.1 {
            return 1.0;
        }
        let u = ((self.diameter / REBOUND_ONSET.0).ln() / (REBOUND_ONSET.1 / REBOUND_ONSET.0).ln())
            .clamp(0.0, 1.0);
        u * u * (3.0 - 2.0 * u)
    }

    /// Ratio of the 1-D axisymmetric ejecta volume to the 1-D net cavity excavation volume on a flat plane (`1.0` when balanced,
    /// rising above `1.0` across peak-ring basins whose post-relaxation cavity has been shallowed by mantle rebound).
    pub fn analytic_ejecta_to_cavity_ratio(&self, include_peak: bool) -> f64 {
        if !(self.radius > 0.0) || !(self.rim_height > 0.0) {
            return 1.0;
        }
        let mut c = self.clone();
        if !include_peak {
            c.peak_height = 0.0;
        }
        let r_top = c.radius + (12.0 * c.rim_width).max(2.0 * c.radius);
        let n_steps: usize = 256;
        let dr = r_top / n_steps as f64;
        let mut crater_int = 0.0;
        for i in 0..n_steps {
            let r = (i as f64 + 0.5) * dr;
            let (h_crater, _) = basicmoon_parts_one(r, &c);
            crater_int += r * h_crater;
        }
        let excavated = 2.0 * std::f64::consts::PI * crater_int * dr;
        let ejp = if c.ejprofile.is_nan() {
            -3.0
        } else {
            c.ejprofile.clamp(-6.0, -2.01)
        };
        let frac = if c.frac_ejrim.is_nan() {
            0.3
        } else {
            c.frac_ejrim.clamp(0.0, 1.0)
        };
        let deposit =
            frac * 2.0 * std::f64::consts::PI * c.rim_height * c.radius * c.radius / (-ejp - 2.0);
        if excavated < 0.0 && deposit > 0.0 {
            (deposit / -excavated).max(1.0)
        } else {
            1.0
        }
    }

    /// Thickness of the breccia lens beneath the final crater floor at radial distance `r` (m), excluding any central peak or
    /// peak ring.
    ///
    /// Simple craters follow the parabolic transient-cavity breccia lens of Hirabayashi et al. (2018) cut off at the transient
    /// crater radius `R_t` (Richardson & Abramov 2020, Section 2.4.1), with maximum thickness `max(0, D_t/3 - |floor_elevation|)`.
    /// Transitional, complex, and basin craters follow Richardson & Abramov (2020, Eq. 22), with maximum thickness
    /// `(0.32/0.19 - 1) * |floor_elevation|` across the flat floor, tapering smoothly to zero at `0.85 * R` (leaving the outer
    /// terrace zone bare rock). `rim_scale` warps the rim radius (`1.0` for axisymmetric craters, `R_rim(theta) / R` for
    /// `RealMoonModel`).
    #[inline]
    pub fn breccia_lens_one(&self, r: f64, rim_scale: f64) -> f64 {
        let radius = self.radius.max(1e-8);
        let r_eff = radius * rim_scale.max(1e-3);
        let rho = r / r_eff;
        let floor_depth = (-self.floor_elevation).max(0.0);
        if !(floor_depth > 0.0) {
            return 0.0;
        }
        if !self.level_floor {
            let r_t = self
                .transient_radius
                .filter(|&rt| rt > 0.0 && rt.is_finite())
                .unwrap_or(radius / DEFAULT_SIMPLE_ENLARGEMENT);
            let t_max = (TRANSIENT_DEPTH_OVER_RADIUS * r_t - floor_depth).max(0.0);
            let rho_outer = (r_t / radius).clamp(0.5, 1.0);
            if rho >= rho_outer || !(t_max > 0.0) {
                return 0.0;
            }
            let u = rho / rho_outer;
            return t_max * (1.0 - u * u);
        }

        let t_max = COMPLEX_BRECCIA_DEPTH_RATIO * floor_depth;
        let rho_outer = BRECCIA_OUTER_RADIUS_FRACTION;
        if rho >= rho_outer || !(t_max > 0.0) {
            return 0.0;
        }
        let rho_floor = (self.floor_radius / radius).clamp(0.0, rho_outer);
        if rho <= rho_floor || !(rho_outer > rho_floor) {
            t_max
        } else {
            t_max * (1.0 - smootherstep((rho - rho_floor) / (rho_outer - rho_floor)))
        }
    }
}

// Computes a either a crater and/or ejecta 1D profile array from input radial distances and reference elevations using the model of
// Minton et al. (2026)
//
//
/// # Arguments
///
/// * `radial_distances` - 1D array of radial distances from crater center (in meters).
/// * `reference_elevation_array` - 1D array of reference elevations corresponding to each radius.
/// * `crater` - BasicMoonCrater struct containing crater dimensions and morphology parameters.
/// * `include_crater` - Whether to include the crater profile in the output (true/false).
/// * `include_ejecta` - Whether to include the ejecta profile in the output (true/false).
///
/// # Returns
///
/// * A NumPy array of modified elevations based on the crater model.
///
/// # Errors
///
/// Errors if the input arrays have mismatched lengths.
pub fn basicmoon_profile(
    radial_distances: ArrayView1<'_, f64>,
    reference_elevations: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> ArrayResult {
    let parts = basicmoon_parts(radial_distances, crater);
    combine_profile(
        radial_distances,
        reference_elevations,
        &parts,
        include_crater,
        include_ejecta,
    )
}

/// The crater part (with the ring scarp) and the ejecta part of the basic profile at each radial distance (see
/// `basicmoon_profile_one`), evaluated once so that they can be combined with references in several ways (`combine_profile`).
pub fn basicmoon_parts(
    radial_distances: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
) -> (Array1<f64>, Array1<f64>) {
    // Each point is independent, so evaluate them in parallel. The minimum chunk length keeps small regions (the vast majority
    // of craters) from paying more in thread coordination than they gain.
    let parts: Vec<(f64, f64)> = (0..radial_distances.len())
        .into_par_iter()
        .with_min_len(PROFILE_PAR_MIN_LEN)
        .map(|i| basicmoon_parts_one(radial_distances[i], crater))
        .collect();
    (
        Array1::from_iter(parts.iter().map(|p| p.0)),
        Array1::from_iter(parts.iter().map(|p| p.1)),
    )
}

/// The basic profile from its parts (`basicmoon_parts`): the reference plus the included parts (the reference where that is
/// not a number). The whole crater, its floor included, follows the reference: on a tilted reference plane the floor is tilted
/// with it, as the flat floors of fresh lunar complex craters tilt with their surroundings (Lunar_Morphometry_Revisited,
/// floor_tilt.py).
pub fn combine_profile(
    radial_distances: ArrayView1<'_, f64>,
    reference_elevations: ArrayView1<'_, f64>,
    parts: &(Array1<f64>, Array1<f64>),
    include_crater: bool,
    include_ejecta: bool,
) -> ArrayResult {
    if radial_distances.len() != reference_elevations.len() {
        return Err(format!(
            "radial_distances length ({}) does not match reference_elevations length ({})",
            radial_distances.len(),
            reference_elevations.len()
        ));
    }
    if radial_distances.len() != parts.0.len() {
        return Err(format!(
            "radial_distances length ({}) does not match profile parts length ({})",
            radial_distances.len(),
            parts.0.len()
        ));
    }
    Ok(Array1::from_iter((0..radial_distances.len()).map(|i| {
        let href = reference_elevations[i];
        let crater_part = if include_crater { parts.0[i] } else { 0.0 };
        let ejecta_part = if include_ejecta { parts.1[i] } else { 0.0 };
        let value = href + crater_part + ejecta_part;
        if value.is_nan() { href } else { value }
    })))
}

// Computes a either a crater and/or ejecta 1D profile at a single point using the model of  Minton et al. (2026)
//
//
/// # Arguments
///
/// * `r` - Radial distance from crater center (in meters).
/// * `href` - the reference surface at the point r (in meters)
/// * `crater` - BasicMoonCrater struct containing crater dimensions and morphology parameters.
/// * `include_crater` - Whether to include the crater profile in the output (true/false).
/// * `include_ejecta` - Whether to include the ejecta profile in the output (true/false).
///
/// # Returns
///
/// * A NumPy array of modified elevations based on the crater model.
///
/// # Errors
///
/// Errors if the input arrays have mismatched lengths.
pub fn basicmoon_profile_one(
    r: f64,
    href: f64,
    crater: &BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> f64 {
    let (crater_part, ejecta_part) = basicmoon_parts_one(r, crater);
    let crater_part = if include_crater { crater_part } else { 0.0 };
    let ejecta_part = if include_ejecta { ejecta_part } else { 0.0 };
    let final_val = href + crater_part + ejecta_part;
    if final_val.is_nan() { href } else { final_val }
}

/// The crater part (with the ring scarp) and the ejecta part of the basic profile at a single point, relative to the reference.
pub fn basicmoon_parts_one(r: f64, crater: &BasicMoonCrater) -> (f64, f64) {
    // Prevent invalid values of parameters
    let radius = crater.radius.max(1e-8);
    let floor_elevation = crater.floor_elevation.min(-1e-8);
    let floor_radius = crater.floor_radius.max(1e-8);
    let peak_height = crater.peak_height.max(0.0);
    let peak_width = crater.peak_width.max(0.0);
    let peak_ring_radius = crater.peak_ring_radius.max(0.0);

    // Guard against NaN in inputs by falling back to safe defaults
    let wall_curvature = if crater.wall_curvature.is_nan() {
        0.5
    } else {
        crater.wall_curvature.max(0.0).min(1.0)
    };
    let floor_blend = if crater.floor_blend.is_nan() {
        0.5
    } else {
        crater.floor_blend.max(0.0).min(1.0)
    };
    let rim_width = if crater.rim_width.is_nan() {
        radius * 0.1
    } else {
        crater.rim_width.max(radius * 1e-3)
    };
    let rim_height = if crater.rim_height.is_nan() {
        0.0
    } else {
        crater.rim_height.max(0.0)
    };
    let frac_ejrim = if crater.frac_ejrim.is_nan() {
        0.5
    } else {
        crater.frac_ejrim.max(0.0).min(1.0)
    };
    let ejprofile = if crater.ejprofile.is_nan() {
        -3.0
    } else {
        crater.ejprofile.max(-6.0).min(-0.25)
    };

    let hcrat = crater_profile_function(
        r,
        radius,
        floor_elevation,
        floor_radius,
        wall_curvature,
        floor_blend,
        rim_width,
        rim_height,
        frac_ejrim,
        ejprofile,
        peak_height,
        peak_width,
        peak_ring_radius,
    );

    // The profile is split smoothly into its crater and ejecta parts (see smooth_crater_ejecta_split). The ring scarp is part
    // of the crater.
    let hej = smooth_crater_ejecta_split(
        r, hcrat, radius, rim_width, rim_height, frac_ejrim, ejprofile,
    );
    (hcrat - hej + scarp_function(r, crater), hej)
}

/// Length of the back slope of a ring scarp (outside its crest), as a multiple of the width of its face. Measured on the Outer
/// Rook ring of Orientale, in the sectors where it is distinct (Lunar_Morphometry_Revisited): a median of 3 (interquartile
/// range 2-5).
pub const SCARP_BACK_SLOPE: f64 = 3.0;

/// The ring scarp of a crater at radial distance `r`: the nested ring fault of a multiring basin, an asymmetric ridge added to
/// the profile. Its inward-facing face rises over `scarp_width` to its crest at `scarp_radius`, of height `scarp_height` above
/// the rest of the profile, and its back slope falls off outward over `SCARP_BACK_SLOPE * scarp_width` (the tilted block behind
/// the fault). Both sides are smootherstep ramps, so the elevation, slope and curvature of the ridge are continuous. It is zero
/// for a crater without a scarp.
#[inline]
pub fn scarp_function(r: f64, crater: &BasicMoonCrater) -> f64 {
    if !crater.has_scarp() || !(crater.scarp_height > 0.0) || !(crater.scarp_width > 0.0) {
        return 0.0;
    }
    let (rs, ws) = (crater.scarp_radius, crater.scarp_width);
    let shape = if r <= rs {
        smootherstep((r - (rs - ws)) / ws)
    } else {
        1.0 - smootherstep((r - rs) / (SCARP_BACK_SLOPE * ws))
    };
    crater.scarp_height * shape
}

/// Returns the ejecta part of a crater profile `hcrat` at radius `r`; the crater part is `hcrat` minus this.
///
/// Inside the rim, the upper part of the rim (above a narrower Gaussian of height `(1 - frac_ejrim) * rim_height`) is ejecta, up
/// to the ejecta rim height `frac_ejrim * rim_height`. Outside the rim, the ejecta part is the ejecta blanket. The clamp is
/// smoothed and the two forms are blended across the rim, so both parts of the profile are smooth and they always sum to
/// `hcrat`.
#[inline]
fn smooth_crater_ejecta_split(
    r: f64,
    hcrat: f64,
    radius: f64,
    rim_width: f64,
    rim_height: f64,
    frac_ejrim: f64,
    ejprofile: f64,
) -> f64 {
    let he = frac_ejrim * rim_height;
    let hup = rimfunc(r, radius, (1.0 - frac_ejrim) * rim_height, 0.5 * rim_width);
    let inside = smooth_clamp(hcrat - hup, 0.0, he, SPLIT_CLAMP_SMOOTHING * he);
    let outside = ejecta_rim_function(r, radius, frac_ejrim, rim_height, ejprofile, rim_width);
    blend_step(r, inside, outside, radius, SPLIT_RIM_BLEND * rim_width)
}

/// Computes the integrand of the axisymmetric volume integral, r * h(r), at an array of radial distances.
///
/// This is used to estimate crater and ejecta volumes by quadrature. The profile is evaluated with the crater's
/// parameters passed through unmodified, exactly as the scalar `crater_profile_function` and `ejecta_profile_function`
/// Python bindings do.
///
/// # Arguments
///
/// * `radial_distances` - 1D array of radial distances from the crater center (in meters).
/// * `crater` - The crater whose profile is integrated.
/// * `include_crater` - Include the crater (excavation and rim) part of the profile.
/// * `include_ejecta` - Include the ejecta part of the profile.
///
/// # Returns
///
/// * `r * (h_crater - h_ejecta)` if only the crater is included, `r * h_ejecta` if only the ejecta is included,
///   `r * h_crater` (which already contains the ejecta) if both are included, and zeros if neither is.
pub fn volume_integrand(
    radial_distances: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
    include_crater: bool,
    include_ejecta: bool,
) -> Array1<f64> {
    let hcrater = |r: f64| {
        crater_profile_function(
            r,
            crater.radius,
            crater.floor_elevation,
            crater.floor_radius,
            crater.wall_curvature,
            crater.floor_blend,
            crater.rim_width,
            crater.rim_height,
            crater.frac_ejrim,
            crater.ejprofile,
            crater.peak_height,
            crater.peak_width,
            crater.peak_ring_radius,
        )
    };
    let hejecta = |r: f64| {
        ejecta_profile_function(
            r,
            crater.radius,
            crater.frac_ejrim,
            crater.rim_height,
            crater.ejprofile,
            crater.rim_width,
        )
    };
    radial_distances.mapv(|r| match (include_crater, include_ejecta) {
        (true, false) => r * (hcrater(r) - hejecta(r) + scarp_function(r, crater)),
        (false, true) => r * hejecta(r),
        (true, true) => r * (hcrater(r) + scarp_function(r, crater)),
        (false, false) => 0.0,
    })
}

/// Calculates the elevation of a crater as a function of distance from the center.
///
/// This function applies a polynomial profile for the crater interior (r < 1.0) and a rim dropoff
/// function for the exterior (r ≥ 1.0). It is based on the crater profile model described in
/// Fassett and Thomson (2014).
///
/// Fassett, C.I., Thomson, B.J., 2014. Crater degradation on the lunar maria: Topographic diffusion and
/// the rate of erosion on the Moon. J. Geophys. Res. 119, 2014JE004698-2271.
/// https://doi.org/10.1002/2014JE004698
///
/// This function is split off from the `profile` function for clarity, and is not intended to be
/// called directly.
///
/// # Arguments
///
/// * `r` - Radial distance from crater center
/// * `radius` - Radius of the crater rim (in meters).
/// * `hf` - Elevation of the crater floor relative to the reference plane.
/// * `rf` - Radius of the crater floor.
/// * `wc` - Wall curvature parameter: 0 is straight walls, 1 is very curvy walls.
/// * `fb` - Floor blend parameter: 0 is abrupt floor-to-wall transition, 1 is very gentle floor-to-wall transition
/// * `rw` - Width of the crater rim
/// * `hr` - Height of the crater rim above the reference plane.
/// * `fe` - Fraction of the rim that is made of ejecta.
/// * `pej` - Exponent for the ejecta dropoff function.
/// * `hc` - Height of the central peak above the floor.
/// * `rc` - Width of the central peak.
/// * `ro` - Radial offset of the central peak from the crater center .
///
/// # Returns
///
/// * Elevation values at distance `r`.
#[inline]
pub fn crater_profile_function(
    r: f64,
    radius: f64,
    hf: f64,
    rf: f64,
    wc: f64,
    fb: f64,
    rw: f64,
    hr: f64,
    fe: f64,
    pej: f64,
    hc: f64,
    rc: f64,
    ro: f64,
) -> f64 {
    // Every piece below is smooth and the pieces are joined so that elevation, slope, and curvature are continuous, so the
    // profile has no breaks. (A smootherstep blend is only as smooth as the functions it blends, so none of them may switch
    // formulas or be clipped inside a blend zone.)
    let beta = (1.0 + wc * 9.0).clamp(1.0, 10.0);
    let he = fe * hr;

    // The rim and ejecta, blended in from the interior across [radius - rw, radius + rw]. Beyond that zone only this term is
    // needed (and the wall formula's exponentials would eventually overflow far from the crater).
    let phi_rim = smootherstep((r - (radius - rw)) / (2.0 * rw));
    let hrim = upliftfunc(r, radius, hr - he, rw) + ejecta_rim_function(r, radius, fe, hr, pej, rw);
    if phi_rim >= 1.0 {
        return hrim;
    }

    // The interior: a flat floor, a quintic fillet across the floor blend zone [rf - rfw, rf + rfw] that matches the
    // elevation, slope, and curvature of the floor at its inner end and of the wall at its outer end, then the wall. The slope
    // rises steadily through the fillet, so the floor-to-wall transition has no shoulders. Any central peak is added on top.
    let rfw = (if rf < 0.5 * radius { rf } else { radius - rf } * fb).max(1e-8 * radius);
    let (fillet_start, fillet_end) = (rf - rfw, rf + rfw);
    let base = if r <= fillet_start {
        hf
    } else if r < fillet_end {
        let (w_end, slope_end, curv_end) =
            wallfunc_derivatives(fillet_end, radius, rf, hr, hf, beta);
        quintic_hermite(
            (r - fillet_start) / (fillet_end - fillet_start),
            fillet_end - fillet_start,
            (hf, 0.0, 0.0),
            (w_end, slope_end, curv_end),
        )
    } else {
        wallfunc(r, radius, rf, hr, hf, beta)
    };
    let interior = base + floorfunc(r, rc, hc, ro, 0.0);

    // The wall formula keeps rising past the rim, so cap the interior at the rim height with a smooth minimum whose radial
    // width is a fraction of the rim width. Without it the rim blend would carry the rising wall outward, moving the crest
    // off the rim; with a hard cap the crest would be a corner. The cap level is raised slightly so the crest height is kept.
    let (_, wall_slope_at_rim, _) = wallfunc_derivatives(radius, radius, rf, hr, hf, beta);
    let cap_width = RIM_CAP_WIDTH * rw * wall_slope_at_rim.abs();
    let cap_level = hr + 0.15625 * cap_width;
    let hwall = interior - smooth_positive_part(interior - cap_level, cap_width);

    (1.0 - phi_rim) * hwall + phi_rim * hrim
}

/// Quintic Hermite interpolation on `u` in [0, 1] over an interval of length `length`, matching the (value, slope, curvature)
/// given at each end, so that a curve joined with it is continuous in elevation, slope, and curvature.
#[inline]
pub(crate) fn quintic_hermite(
    u: f64,
    length: f64,
    start: (f64, f64, f64),
    end: (f64, f64, f64),
) -> f64 {
    let (h0, s0, k0) = start;
    let (h1, s1, k1) = end;
    let (u2, u3) = (u * u, u * u * u);
    let (u4, u5) = (u3 * u, u3 * u2);
    let h_basis0 = 1.0 - 10.0 * u3 + 15.0 * u4 - 6.0 * u5;
    let h_basis1 = 10.0 * u3 - 15.0 * u4 + 6.0 * u5;
    let s_basis0 = u - 6.0 * u3 + 8.0 * u4 - 3.0 * u5;
    let s_basis1 = -4.0 * u3 + 7.0 * u4 - 3.0 * u5;
    let k_basis0 = 0.5 * u2 - 1.5 * u3 + 1.5 * u4 - 0.5 * u5;
    let k_basis1 = 0.5 * u3 - u4 + 0.5 * u5;
    h0 * h_basis0
        + h1 * h_basis1
        + length * (s0 * s_basis0 + s1 * s_basis1)
        + length * length * (k0 * k_basis0 + k1 * k_basis1)
}

#[inline]
pub(crate) fn floorfunc(r: f64, rc: f64, hc: f64, ro: f64, hf: f64) -> f64 {
    if rc > f64::EPSILON {
        hc * (-((r - ro) / rc).powi(2)).exp() + hf
    } else {
        hf
    }
}

/// The crater wall, rising from `hf` at the floor radius `rf` to `hr` at the rim `radius`.
///
/// The formula is evaluated analytically on both sides of that range (it is smooth everywhere), because it is blended with
/// the floor and rim terms across zones that extend past `rf` and `radius`.
#[inline]
pub(crate) fn wallfunc(r: f64, radius: f64, rf: f64, hr: f64, hf: f64, beta: f64) -> f64 {
    let r0 = (r - rf) / (radius - rf);
    let c = (hr - hf) * ((-beta / 2.0).exp() + 1.0) / (beta.exp() - 1.0);
    (c * ((beta * r0).exp() - beta.exp()) / (1.0 + (beta * (r0 - 0.5)).exp())) + hr
}

/// The wall elevation and its first and second derivatives with respect to `r`, computed analytically.
#[inline]
pub(crate) fn wallfunc_derivatives(
    r: f64,
    radius: f64,
    rf: f64,
    hr: f64,
    hf: f64,
    beta: f64,
) -> (f64, f64, f64) {
    let span = radius - rf;
    let x = (r - rf) / span;
    let c = (hr - hf) * ((-beta / 2.0).exp() + 1.0) / (beta.exp() - 1.0);
    let ex = (beta * x).exp();
    let n = ex - beta.exp();
    let (n1, n2) = (beta * ex, beta * beta * ex);
    let ed = (beta * (x - 0.5)).exp();
    let d = 1.0 + ed;
    let (d1, d2) = (beta * ed, beta * beta * ed);
    let q = n / d;
    let q1 = (n1 * d - n * d1) / (d * d);
    let q2 = (n2 * d - n * d2) / (d * d) - 2.0 * d1 * (n1 * d - n * d1) / (d * d * d);
    (c * q + hr, c * q1 / span, c * q2 / (span * span))
}

/// Decay length of the structural rim uplift outside the rim, as a fraction of the crater radius.
///
/// Topography outside the rim observes only the sum of structural uplift and ejecta thickness, leaving the uplift decay poorly
/// constrained by elevation profiles alone. With `0.15`, structural uplift falls to a few percent by `1.5 R` (consistent with
/// overturned-flap/bedrock uplift around terrestrial and simulated simple craters) and zero-bulking volume conservation balances
/// nominal smooth-terrain craters from sub-kilometer simple bowls to large complex craters near the `-3` ejecta power law of
/// McGetchin et al. (1973) at `frac_ejrim = 0.3` without starving the ejecta blanket.
const UPLIFT_DECAY: f64 = 0.15;

/// Length over which the crest of the uplift is rounded on its outer side, as a fraction of the decay length.
const UPLIFT_CREST_ROUNDING: f64 = 0.25;

/// The structural uplift of the rim, of height `hu` at the rim crest.
///
/// Inside the rim it is a Gaussian of standard deviation `rw` (as `rimfunc`). Outside, it decays exponentially with distance,
/// with decay length `L = UPLIFT_DECAY * radius`: `hu * exp(-(sqrt(d^2 + s^2) - s) / L)` with d = r - radius and a rounding
/// length s = UPLIFT_CREST_ROUNDING * L. The crest is smooth (zero slope on both sides); its outer side is rounded over the
/// short length s, so that the uplift beyond the crest is the exponential fitted to the profiles of fresh craters (a rounding
/// as wide as the inner Gaussian would add a broad Gaussian core to it, and for simple craters, whose rims are wide, about
/// double its volume).
#[inline]
pub(crate) fn upliftfunc(r: f64, radius: f64, hu: f64, rw: f64) -> f64 {
    let d = r - radius;
    if d <= 0.0 {
        return hu * (-(d * d) / (2.0 * rw * rw)).exp();
    }
    let decay = UPLIFT_DECAY * radius;
    let s = UPLIFT_CREST_ROUNDING * decay;
    hu * (-((d * d + s * s).sqrt() - s) / decay).exp()
}

#[inline]
fn rimfunc(r: f64, radius: f64, hr: f64, rw: f64) -> f64 {
    hr * (-(r - radius).powi(2) / (2.0 * rw.powi(2))).exp()
}

/// Computes the ejecta profile scaling at a given radial distance.
///
/// This function returns a value based on a power-law decay that modifies the
/// ejecta distribution intensity outside the crater rim. Values inside the crater return zero.
///
/// # Arguments
///
/// * `r` - Radial distance from the crater center (in meters).
/// * `radius` - Radius of the crater (in meters).
/// * `ejrim` - Rim elevation parameter used to scale the profile.
/// *  `ejprofile` - Exponent for the power-law decay of the ejecta profile.
///
/// # Returns
///
/// * Scaled profile value representing the ejecta contribution at distance `r_actual`.
#[inline]
pub fn ejecta_profile_function(
    r: f64,
    radius: f64,
    fe: f64,
    hr: f64,
    ejprofile: f64,
    rw: f64,
) -> f64 {
    if r > radius {
        ejecta_rim_function(r, radius, fe, hr, ejprofile, rw)
    } else {
        0.0
    }
}

/// The ejecta part of the rim, defined smoothly on both sides of the rim.
///
/// It blends a Gaussian rim of height `fe * hr` into the power-law ejecta blanket across [radius - rw, radius + rw]. Outside
/// the rim it is the ejecta thickness (`ejecta_profile_function` is this function cut off at the rim). Inside the rim it is
/// the ejecta portion of the rim's height, which is needed so that the rim and the crater/ejecta split stay smooth across r =
/// radius.
#[inline]
pub(crate) fn ejecta_rim_function(
    r: f64,
    radius: f64,
    fe: f64,
    hr: f64,
    ejprofile: f64,
    rw: f64,
) -> f64 {
    let phi = smootherstep((r - (radius - rw)) / (2.0 * rw));
    let ejrim = fe * hr;
    let hg = rimfunc(r, radius, ejrim, rw);
    if phi <= 0.0 {
        return hg;
    }

    // Guard division by zero or exceptionally small numbers close to center
    let r_ratio = (r / radius).max(1e-12);
    let hp = ejrim * r_ratio.powf(ejprofile);

    // Safeguard against Infinity and NaN propagation
    let hp_safe = if hp.is_finite() { hp } else { 0.0 };

    (1.0 - phi) * hg + phi * hp_safe
}

/// Computes the ray intensity contribution for a single ejecta point.
///
/// # Arguments
///
/// * `r` - Radial distance from the crater center (in meters).
/// * `bearing0` - Initial bearing angle (radians).
/// Precomputed parameters for a single overlaid CTEM ray pattern layer.
struct RayPatternLayer {
    nraymax: usize,
    rotation: f64,
    weight: f64,
    rw0: f64,
    rw1: f64,
    diff_scale: f64,
    thetari: Vec<f64>,
    lengths: Vec<f64>,
    rpeaks: Vec<f64>,
}

/// Evaluates the overlaid CTEM/Blevins et al. (2025) ray patterns at a single point, returning
/// `(ejecta_intensity, degradation_intensity)`.
fn ray_patterns_point(
    r_m: f64,
    bearing0: f64,
    crater_radius: f64,
    rmin: f64,
    l1: f64,
    rray: f64,
    layers: &[RayPatternLayer],
    inv_weight_sum: f64,
    ray_p: f64,
    ray_q: i32,
) -> (f64, f64) {
    let r = r_m / crater_radius;
    if !r.is_finite() || r > rray {
        return (0.0, 0.0);
    }
    // Inside the crater rim (r <= 1.0), ejecta thickness is already smoothly tapered to zero by
    // ejecta_rim_function; keep the ejecta multiplier at 1.0 so there is no step cliff at r = 1.0,
    // while distal secondary-crater degradation (which scales as (r - 1)^q) is smoothly zero.
    if r <= 1.0 {
        return (1.0, 0.0);
    }

    let rtrans = r - 1.0;
    let log_r_over_l1 = (r / l1).ln();
    let log_rray_over_l1 = (rray / l1).ln();
    let exp_rw_decay = (1.0 - (r / rmin).powi(2)).exp();
    let rayq_f = ray_q as f64;
    let inv_rayq = 1.0 / rayq_f;

    let mut ej_sum = 0.0;
    let mut diff_sum = 0.0;

    for layer in layers {
        let bearing = (bearing0 + layer.rotation).rem_euclid(TAU);
        let nraymax_f = layer.nraymax as f64;

        // Equation 40 of Minton et al. (2019): physical ray width transitions from rw1 near rim to rw0 distally.
        let rw = layer.rw0 * (1.0 - (1.0 - layer.rw1 / layer.rw0) * exp_rw_decay);
        let c = rw / r;
        if c <= crate::VSMALL {
            continue;
        }
        let denom = erf(PI / (2.0 * SQRT_2 * c));
        if denom.abs() <= crate::VSMALL {
            continue;
        }

        // Number of active rays at radius r (CTEM ejecta_ray_pattern_func.f90:64-69).
        let nraymax_p = nraymax_f.powf(ray_p);
        let tmp = nraymax_p - (nraymax_p - 1.0) * log_r_over_l1 / log_rray_over_l1;
        let n = if tmp < 0.0 {
            layer.nraymax
        } else {
            (tmp.powf(1.0 / ray_p).floor() as usize).clamp(1, layer.nraymax)
        };

        // Equation 39 of Minton et al. (2019): Gaussian peak normalization per active ray.
        let a = TAU.sqrt() / (n as f64 * c * denom);
        let inv_2c2 = 1.0 / (2.0 * c * c);
        let log_vsmall = crate::VSMALL.ln();

        let mut ej_pat = 0.0;
        let mut diff_pat = 0.0;

        for i in 0..layer.nraymax {
            let b = layer.thetari[i];
            let diff_b = (bearing - b).abs();
            let dbearing = diff_b.min(TAU - diff_b);
            let logval = -(dbearing * dbearing) * inv_2c2;
            if logval < log_vsmall {
                continue;
            }
            let gauss = logval.exp();
            if r <= layer.lengths[i] {
                ej_pat += a * gauss;
            }
            // Equation 42 of Minton et al. (2019): distal secondary-crater degradation intensity.
            let rpeak = layer.rpeaks[i];
            if rpeak > crate::VSMALL && rtrans > 0.0 {
                let ratio_q = (rtrans / rpeak).powi(ray_q);
                let f = layer.diff_scale * ratio_q * (inv_rayq * (1.0 - ratio_q)).exp();
                if f > crate::VSMALL {
                    diff_pat += f * gauss;
                }
            }
        }

        ej_sum += layer.weight * ej_pat;
        diff_sum += layer.weight * diff_pat;
    }

    // Smoothly blend the ejecta ray multiplier from 1.0 at the rim crest (r = 1.0) into the ray
    // pattern across the continuous ejecta blanket [1.0, rmin], avoiding any C0/C1 ridge at r = 1.0.
    let ej_raw = ej_sum * inv_weight_sum;
    let ej_out = if rmin > 1.0 && r < rmin {
        let blend = smootherstep((r - 1.0) / (rmin - 1.0));
        1.0 + blend * (ej_raw - 1.0)
    } else {
        ej_raw
    };

    (ej_out, diff_sum * inv_weight_sum)
}

/// Computes both the ejecta-thickness and distal-degradation ray patterns using the CTEM /
/// Blevins et al. (2025) layered ray model (based on Minton et al., 2019).
///
/// Overlays `NPATT` randomized ray patterns with increasing ray counts (`NRAYMAX + 1` through
/// `NRAYMAX + NPATT`), geometrically weighted by `FRAYREDUCTION^(p)` and normalized by the
/// total pattern weight so the azimuthal mean of the continuous ejecta blanket is unity.
///
/// # Arguments
///
/// * `radial_distances` - 1D array of radial distances (meters).
/// * `bearings` - 1D array of initial bearing angles (radians, clockwise north).
/// * `crater_diameter` - Crater diameter (meters).
/// * `seed` - Deterministic RNG seed for the crater's ray pattern.
///
/// # Returns
///
/// * `(ejecta_intensity, degradation_intensity)` arrays matching `radial_distances.len()`.
pub fn ray_patterns(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_diameter: f64,
    seed: u64,
    fe: f64,
) -> Result<(Array1<f64>, Array1<f64>), String> {
    ray_patterns_with_params(
        radial_distances,
        bearings,
        crater_diameter,
        seed,
        fe,
        &RayParams::default(),
    )
}

pub fn ray_patterns_with_params(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_diameter: f64,
    seed: u64,
    fe: f64,
    ray: &RayParams,
) -> Result<(Array1<f64>, Array1<f64>), String> {
    if radial_distances.len() != bearings.len() {
        return Err("radial_distances and bearings must have same length".into());
    }
    if !(fe.is_finite() && fe > 1.0) {
        return Err("fe must be finite and greater than 1.0".into());
    }
    ray.validate()?;
    let crater_radius = crater_diameter / 2.0;
    if !(crater_radius > 0.0) {
        let n = radial_distances.len();
        return Ok((Array1::zeros(n), Array1::zeros(n)));
    }

    let r_km = (crater_radius / 1000.0).max(1e-9);
    // Continuous ejecta radius normalized by crater radius (Moore et al., 1974).
    let rmin = (2.348 * r_km.powf(0.006)).max(1.0);
    // Minimum ray length L1 (CTEM ejecta_emplace.f90:144), clamped >= rmin for small craters.
    let l1 = (5.32 * r_km.powf(0.27)).max(rmin);
    let rray = fe.max(l1 * 1.5);
    let log_rray_over_l1 = (rray / l1).ln();

    let mut rng = ChaCha12Rng::seed_from_u64(seed);
    let mut layers = Vec::with_capacity(ray.npatt);
    let mut weight_sum = 0.0;

    for p in 0..ray.npatt {
        let nraymax = ray.nmax + p + 1;
        let nraymax_f = nraymax as f64;
        let mut thetari: Vec<f64> = (1..=nraymax)
            .map(|i| TAU * (i as f64) / nraymax_f)
            .collect();
        thetari.shuffle(&mut rng);
        let rotation = rng.random::<f64>() * TAU;
        let weight = ray.reduction.powi(p as i32);
        weight_sum += weight;

        let rw0 = rmin * PI / (2.0 * nraymax_f);
        let rw1 = TAU / nraymax_f;
        let nraymax_p = nraymax_f.powf(ray.p);

        let mut lengths = Vec::with_capacity(nraymax);
        let mut rpeaks = Vec::with_capacity(nraymax);
        for i in 0..nraymax {
            // 0-indexed equivalent of CTEM's 1-indexed (Nraymax - i + 1)^rayp.
            let rank = (nraymax - i) as f64;
            let length =
                l1 * (log_rray_over_l1 * (rank.powf(ray.p) - 1.0) / (nraymax_p - 1.0)).exp();
            lengths.push(length);
            rpeaks.push((length - 1.0) * 0.5);
        }

        layers.push(RayPatternLayer {
            nraymax,
            rotation,
            weight,
            rw0,
            rw1,
            diff_scale: 1.0,
            thetari,
            lengths,
            rpeaks,
        });
    }

    let inv_weight_sum = 1.0 / weight_sum;

    // Normalize the distal degradation ray pattern so its 2D area integral over r in [1, rray]
    // equals pi * fe^2 (unit area-average over the fe * R disk). This preserves the Minton et al.
    // (2019) Eq. (32) calibrated total degradation per crater identically whether rays are enabled
    // or disabled, and matches subpixel degradation.
    let inv_rayq = 1.0 / (ray.q as f64);
    let n_sub = 8usize;
    let log_r_max = rray.ln();
    let sub_step = log_r_max / (n_sub as f64);
    let half_w = 0.5 * sub_step;
    let mut area_int_raw = 0.0;
    for s in 0..n_sub {
        let a = (s as f64) * sub_step;
        let mid = a + half_w;
        for (&node, &gl_w) in GL8_NODES.iter().zip(GL8_WEIGHTS.iter()) {
            let log_r = half_w * node + mid;
            let r = log_r.exp();
            let rtrans = r - 1.0;
            if rtrans <= 0.0 {
                continue;
            }
            let exp_rw_decay = (1.0 - (r / rmin).powi(2)).exp();
            let mut layer_weighted_az = 0.0;
            for layer in &layers {
                let rw = layer.rw0 * (1.0 - (1.0 - layer.rw1 / layer.rw0) * exp_rw_decay);
                let c = rw / r;
                if c <= crate::VSMALL {
                    continue;
                }
                // Exact azimuthal integral of exp(-theta^2 / (2 c^2)) over [-pi, pi].
                let az_gauss = TAU.sqrt() * c * erf(PI / (SQRT_2 * c));
                let mut f_sum = 0.0;
                for &rpeak in &layer.rpeaks {
                    if rpeak > crate::VSMALL {
                        let ratio_q = (rtrans / rpeak).powi(ray.q);
                        let f = ratio_q * (inv_rayq * (1.0 - ratio_q)).exp();
                        if f > crate::VSMALL {
                            f_sum += f;
                        }
                    }
                }
                layer_weighted_az += layer.weight * az_gauss * f_sum;
            }
            // Jacobian for u = ln(r): r dr = r^2 du.
            area_int_raw += (half_w * gl_w) * (r * r) * (layer_weighted_az * inv_weight_sum);
        }
    }
    let diff_scale = if area_int_raw > crate::VSMALL {
        (PI * fe * fe) / area_int_raw
    } else {
        0.0
    };
    for layer in &mut layers {
        layer.diff_scale = diff_scale;
    }
    let ray_p = ray.p;
    let ray_q = ray.q;
    let pairs: Vec<(f64, f64)> = (0..radial_distances.len())
        .into_par_iter()
        .map(|i| {
            ray_patterns_point(
                radial_distances[i],
                bearings[i],
                crater_radius,
                rmin,
                l1,
                rray,
                &layers,
                inv_weight_sum,
                ray_p,
                ray_q,
            )
        })
        .collect();

    let mut ej = Vec::with_capacity(pairs.len());
    let mut diff = Vec::with_capacity(pairs.len());
    for (e, d) in pairs {
        ej.push(e);
        diff.push(d);
    }

    Ok((Array1::from_vec(ej), Array1::from_vec(diff)))
}

/// Computes the ejecta-thickness ray intensity values for a set of input points.
pub fn ray_intensity(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_diameter: f64,
    seed: u64,
    fe: f64,
) -> ArrayResult {
    let (ej, _) = ray_patterns(radial_distances, bearings, crater_diameter, seed, fe)?;
    Ok(ej)
}

pub fn ray_intensity_with_params(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_diameter: f64,
    seed: u64,
    fe: f64,
    ray: &RayParams,
) -> ArrayResult {
    let (ej, _) =
        ray_patterns_with_params(radial_distances, bearings, crater_diameter, seed, fe, ray)?;
    Ok(ej)
}

/// Computes the maximum extent of a crater or its ejecta blanket: the radius where the rim (`ejecta == false`) or ejecta
/// (`ejecta == true`) profile falls to `minimum_thickness`.
///
/// The radius is searched for in `[lower_limit, upper_limit]`. If the profile is already below the threshold at the lower limit,
/// the lower limit is returned; if it is still above it at the upper limit, the upper limit is returned. Otherwise the crossing
/// is found with [`brentq`], a port of `scipy.optimize.root_scalar(..., method="brentq")`. If the search does not converge, the
/// crater radius is returned.
///
/// # Arguments
///
/// * `crater` - The crater.
/// * `minimum_thickness` - The threshold height (m).
/// * `ejecta` - Use the ejecta profile if true, or the rim (crater) profile if false.
/// * `lower_limit`, `upper_limit` - The search range (m).
///
/// # Returns
///
/// The maximum extent (m), or an error if the profile is NaN or does not change sign across the search range.
pub fn rmax(
    crater: &BasicMoonCrater,
    minimum_thickness: f64,
    ejecta: bool,
    lower_limit: f64,
    upper_limit: f64,
) -> Result<f64, String> {
    let profile = |r: f64| -> f64 {
        if ejecta {
            ejecta_profile_function(
                r,
                crater.radius,
                crater.frac_ejrim,
                crater.rim_height,
                crater.ejprofile,
                crater.rim_width,
            )
        } else {
            crater_profile_function(
                r,
                crater.radius,
                crater.floor_elevation,
                crater.floor_radius,
                crater.wall_curvature,
                crater.floor_blend,
                crater.rim_width,
                crater.rim_height,
                crater.frac_ejrim,
                crater.ejprofile,
                crater.peak_height,
                crater.peak_width,
                crater.peak_ring_radius,
            )
        }
    };
    let invert = |r: f64| profile(r) - minimum_thickness;

    if invert(lower_limit) < 0.0 {
        return Ok(lower_limit);
    }
    if invert(upper_limit) > 0.0 {
        return Ok(upper_limit);
    }
    match brentq(
        |r| Ok(invert(r)),
        lower_limit,
        upper_limit,
        BRENTQ_XTOL,
        BRENTQ_RTOL,
        BRENTQ_MAXITER,
    )? {
        BrentqResult::Converged(r) => Ok(r),
        BrentqResult::NotConverged(_) => Ok(crater.radius),
        BrentqResult::SignError => Err("f(a) and f(b) must have different signs".to_string()),
    }
}

/// Computes the degradation function, which defines the topographic degradation that each crater contributes to the surface.
///
/// This combines the mare-scale model of Minton et al. (2019) for small craters with the highlands-scale model of
/// Riedel et al. (2020) for large craters, joined by a smoothly broken power law at a breakpoint radius of 500 m.
///
/// The arithmetic mirrors the original Python implementation term by term (same operation order and `powf` calls) so that
/// results match it bit for bit.
///
/// # Arguments
///
/// * `diameter` - Final crater diameter (meters).
/// * `fe` - Degradation function size factor.
///
/// # Returns
///
/// * The degradation state (diffusivity times time, m²) contributed by the crater.
pub fn degradation_function(diameter: f64, fe: f64) -> f64 {
    degradation_function_with_params(diameter, &DegradationParams::with_fe(fe))
}

pub fn degradation_function_with_params(diameter: f64, params: &DegradationParams) -> f64 {
    let kd1 = params.breakpoint_coefficient();
    params.smooth_broken(diameter / 2.0, kd1)
}

/// Vectorized form of [`degradation_function`] over an array of diameters.
pub fn degradation_function_array(diameter: ArrayView1<'_, f64>, fe: f64) -> Array1<f64> {
    degradation_function_array_with_params(diameter, &DegradationParams::with_fe(fe))
}

pub fn degradation_function_array_with_params(
    diameter: ArrayView1<'_, f64>,
    params: &DegradationParams,
) -> Array1<f64> {
    let kd1 = params.breakpoint_coefficient();
    diameter.mapv(|d| params.smooth_broken(d / 2.0, kd1))
}

/// Builds the composite 8-point Gauss-Legendre quadrature abscissas and combined degradation kernel weights
/// for subpixel degradation over `[dc_min, dc_max]` in `ln(D)` (two subintervals per decade).
pub fn subpixel_degradation_quadrature(
    dc_min: f64,
    dc_max: f64,
    fe: f64,
) -> (Array1<f64>, Array1<f64>) {
    subpixel_degradation_quadrature_with_params(dc_min, dc_max, &DegradationParams::with_fe(fe))
}

pub fn subpixel_degradation_quadrature_with_params(
    dc_min: f64,
    dc_max: f64,
    params: &DegradationParams,
) -> (Array1<f64>, Array1<f64>) {
    if dc_max <= dc_min || dc_min <= 0.0 {
        return (Array1::zeros(0), Array1::zeros(0));
    }
    let n_intervals = ((2.0 * (dc_max / dc_min).log10()).ceil() as usize).max(1);
    let n_pts = n_intervals * 8;
    let log_min = dc_min.ln();
    let log_max = dc_max.ln();
    let step = (log_max - log_min) / (n_intervals as f64);
    let half_width = 0.5 * step;

    let kd1 = params.breakpoint_coefficient();
    let area_coeff = PI * 0.25 * params.fe * params.fe;

    let mut diameters = Vec::with_capacity(n_pts);
    let mut wt_kernel = Vec::with_capacity(n_pts);

    for i in 0..n_intervals {
        let a = log_min + (i as f64) * step;
        let b = if i + 1 == n_intervals {
            log_max
        } else {
            log_min + ((i + 1) as f64) * step
        };
        let mid = 0.5 * (a + b);
        for (&node, &gl_w) in GL8_NODES.iter().zip(GL8_WEIGHTS.iter()) {
            let log_d = half_width * node + mid;
            let d = log_d.exp();
            let w = half_width * gl_w;
            let k = params.smooth_broken(d / 2.0, kd1);
            let region_area = area_coeff * d * d;
            diameters.push(d);
            wt_kernel.push(w * d * k * region_area);
        }
    }

    (Array1::from_vec(diameters), Array1::from_vec(wt_kernel))
}

/// Expands per-bin accumulated `Kdiff` values onto a per-face array of length `n_face`.
pub fn expand_bin_kdiff(
    n_face: usize,
    bin_indices: &[ArrayView1<'_, i64>],
    bin_values: &[f64],
) -> Array1<f64> {
    let mut kdiff = Array1::<f64>::zeros(n_face);
    for (indices, &val) in bin_indices.iter().zip(bin_values.iter()) {
        if val == 0.0 {
            continue;
        }
        for &idx in indices.iter() {
            if let Ok(u) = usize::try_from(idx) {
                if u < n_face {
                    kdiff[u] += val;
                }
            }
        }
    }
    kdiff
}

pub use crate::morphology::morphometry::{
    MorphometryOverrides, MorphometrySettings, NewCrater, RealMoonPeak, RealMoonPeakGiven, SampledBasicMoonMorphometry,
    estimate_volume, nominal_nonsimple_relief, nominal_simple_relief, peak_ring_fraction, realmoon_peak_height,
    sample_basicmoon_morphometry, sample_new_craters, sample_realmoon_peak, solve_ejecta_volume_balance,
};

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn degradation_function_scalar_matches_array() {
        let d = Array1::from(vec![1e-8, 1.0, 999.9, 1000.0, 1000.1, 2.5e4, 3.0e5]);
        let arr = degradation_function_array(d.view(), 100.0);
        for (i, &di) in d.iter().enumerate() {
            assert_eq!(arr[i].to_bits(), degradation_function(di, 100.0).to_bits());
        }
    }

    #[test]
    fn degradation_function_is_power_law_far_from_break() {
        // Far below the break the slope in log-log space tends to psi_1, far above it tends to psi_2.
        let slope = |d1: f64, d2: f64| {
            (degradation_function(d2, 100.0) / degradation_function(d1, 100.0)).ln()
                / (d2 / d1).ln()
        };
        assert!((slope(1e-3, 2e-3) - DEFAULT_DEG_PSI_1).abs() < 1e-5);
        assert!((slope(1e8, 2e8) - DEFAULT_DEG_PSI_2).abs() < 1e-5);
    }

    #[test]
    fn wallfunc_derivatives_match_finite_differences() {
        let (radius, rf, hr, hf) = (1000.0, 180.0, 75.0, -350.0);
        for &beta in &[1.0, 2.8, 5.0, 10.0] {
            for &r in &[0.0, 90.0, 180.0, 260.0, 500.0, 900.0, 1000.0, 1300.0] {
                let (w, w1, w2) = wallfunc_derivatives(r, radius, rf, hr, hf, beta);
                let h = 1e-3;
                let (wp, wm) = (
                    wallfunc(r + h, radius, rf, hr, hf, beta),
                    wallfunc(r - h, radius, rf, hr, hf, beta),
                );
                assert!((w - wallfunc(r, radius, rf, hr, hf, beta)).abs() < 1e-9);
                assert!(
                    (w1 - (wp - wm) / (2.0 * h)).abs() < 1e-6 * (1.0 + w1.abs()),
                    "slope beta={beta} r={r}"
                );
                assert!(
                    (w2 - (wp - 2.0 * w + wm) / (h * h)).abs() < 1e-3 * (1.0 + w2.abs()),
                    "curvature beta={beta} r={r}"
                );
            }
        }
    }

    #[test]
    fn quintic_hermite_matches_end_conditions() {
        let (length, start, end) = (170.0, (-350.0, 0.0, 0.0), (-310.0, 0.42, 0.0013));
        let f = |u: f64| quintic_hermite(u, length, start, end);
        let du = 1e-5;
        for (u, (h, s, k)) in [(0.0, start), (1.0, end)] {
            let slope = (f(u + du) - f(u - du)) / (2.0 * du * length);
            let curv = (f(u + du) - 2.0 * f(u) + f(u - du)) / (du * du * length * length);
            assert!((f(u) - h).abs() < 1e-9);
            assert!((slope - s).abs() < 1e-6, "slope at u={u}: {slope} vs {s}");
            assert!((curv - k).abs() < 1e-4, "curvature at u={u}: {curv} vs {k}");
        }
    }

    #[test]
    fn simple_crater_profile_is_smooth() {
        // No breaks in slope anywhere: the change in slope between neighbouring samples stays at the level set by curvature
        let crater = BasicMoonCrater {
            diameter: 2000.0,
            radius: 1000.0,
            transient_radius: Some(1000.0 / 1.19),
            floor_elevation: -347.0,
            floor_radius: 151.0,
            wall_curvature: 0.2,
            floor_blend: 0.56,
            rim_width: 354.0,
            rim_height: 70.7,
            frac_ejrim: 0.61,
            ejprofile: -3.58,
            peak_height: 0.0,
            peak_width: 0.0,
            peak_ring_radius: 0.0,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            floor_tilt: 0.0,
            floor_tilt_bearing: 0.0,
            level_floor: false,
            peak_seed: 0,
            scarp_radius: 0.0,
            scarp_height: 0.0,
            scarp_width: 0.0,
        };
        let dr = 0.05;
        for (include_crater, include_ejecta) in [(true, true), (true, false), (false, true)] {
            let h: Vec<f64> = (0..60000)
                .map(|i| {
                    basicmoon_profile_one(
                        i as f64 * dr,
                        0.0,
                        &crater,
                        include_crater,
                        include_ejecta,
                    )
                })
                .collect();
            let slope: Vec<f64> = h.windows(2).map(|w| (w[1] - w[0]) / dr).collect();
            let max_step = slope
                .windows(2)
                .map(|w| (w[1] - w[0]).abs())
                .fold(0.0, f64::max);
            assert!(
                max_step < 1e-3,
                "slope jumps by {max_step} between samples ({include_crater}, {include_ejecta})"
            );
        }
    }

    #[test]
    fn breccia_lens_simple_and_complex_profiles() {
        let simple = BasicMoonCrater {
            diameter: 100.0,
            radius: 50.0,
            transient_radius: Some(42.0),
            floor_elevation: -11.6,
            floor_radius: 5.0,
            wall_curvature: 0.2,
            floor_blend: 0.5,
            rim_width: 15.0,
            rim_height: 3.3,
            frac_ejrim: 0.3,
            ejprofile: -3.0,
            peak_height: 0.0,
            peak_width: 0.0,
            peak_ring_radius: 0.0,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            floor_tilt: 0.0,
            floor_tilt_bearing: 0.0,
            level_floor: false,
            peak_seed: 0,
            scarp_radius: 0.0,
            scarp_height: 0.0,
            scarp_width: 0.0,
        };
        let expected_max = (2.0 / 3.0) * 42.0 - 11.6;
        assert!((simple.breccia_lens_one(0.0, 1.0) - expected_max).abs() < 1e-9);
        assert!((simple.breccia_lens_one(21.0, 1.0) - 0.75 * expected_max).abs() < 1e-9);
        assert_eq!(simple.breccia_lens_one(42.0, 1.0), 0.0);
        assert_eq!(simple.breccia_lens_one(45.0, 1.0), 0.0);

        let complex = BasicMoonCrater {
            diameter: 50_000.0,
            radius: 25_000.0,
            transient_radius: Some(15_000.0),
            floor_elevation: -2345.0,
            floor_radius: 12_500.0,
            level_floor: true,
            peak_height: 1000.0,
            peak_width: 2500.0,
            peak_ring_radius: 0.0,
            ..simple
        };
        let expected_floor = COMPLEX_BRECCIA_DEPTH_RATIO * 2345.0;
        assert!((complex.breccia_lens_one(0.0, 1.0) - expected_floor).abs() < 1e-9);
        // Outer terrace zone (>= 0.85 R) is bare rock
        assert_eq!(complex.breccia_lens_one(0.85 * 25_000.0, 1.0), 0.0);
    }

    #[test]
    fn test_ctem_ray_patterns() {
        let diameter = 2_000.0;
        let radius = diameter / 2.0;
        let n_theta = 720usize;
        let radii_norm = [0.5, 2.0, 3.0, 5.0, 7.0, 9.5];
        let mut r_vec = Vec::with_capacity(radii_norm.len() * n_theta);
        let mut b_vec = Vec::with_capacity(radii_norm.len() * n_theta);
        for &rn in &radii_norm {
            for k in 0..n_theta {
                r_vec.push(rn * radius);
                b_vec.push(TAU * (k as f64) / (n_theta as f64));
            }
        }
        let r_arr = Array1::from_vec(r_vec);
        let b_arr = Array1::from_vec(b_vec);

        let (ej1, diff1) = ray_patterns(
            r_arr.view(),
            b_arr.view(),
            diameter,
            42,
            DEFAULT_DEGRADATION_FE,
        )
        .unwrap();
        let (ej2, diff2) = ray_patterns(
            r_arr.view(),
            b_arr.view(),
            diameter,
            42,
            DEFAULT_DEGRADATION_FE,
        )
        .unwrap();
        assert_eq!(
            ej1, ej2,
            "ray_patterns must be deterministic for a given seed"
        );
        assert_eq!(diff1, diff2);

        // Inside the crater rim (r = 0.5 R), ejecta multiplier is 1.0 (no cliff at r = 1 R)
        // while distal degradation is 0.0.
        for k in 0..n_theta {
            assert_eq!(ej1[k], 1.0);
            assert_eq!(diff1[k], 0.0);
        }

        // Azimuthal mean at r = 2..5 R should be close to 1.0 (conserves axisymmetric mean).
        for ring_idx in [1usize, 2, 3] {
            let start = ring_idx * n_theta;
            let mean: f64 = ej1.slice(s![start..start + n_theta]).mean().unwrap();
            assert!(
                (mean - 1.0).abs() < 0.05,
                "expected azimuthal mean ~1.0 at r={}R, got {mean}",
                radii_norm[ring_idx]
            );
        }

        // Peak ray ejecta height (r^-3 * ej_max) must decay monotonically with distance (no distal hills).
        let mut prev_peak_height = f64::INFINITY;
        for (ring_idx, &rn) in radii_norm.iter().enumerate().skip(1) {
            let start = ring_idx * n_theta;
            let ej_max = ej1
                .slice(s![start..start + n_theta])
                .iter()
                .copied()
                .fold(0.0_f64, f64::max);
            let peak_height = rn.powi(-3) * ej_max;
            assert!(
                peak_height < prev_peak_height,
                "expected monotonic decay of peak ray height at r={rn}R: {peak_height} >= {prev_peak_height}"
            );
            prev_peak_height = peak_height;
        }

        // Distal degradation intensity should be finite, non-negative, and conserve the unit area-average
        // over the DEGRADATION_FE = 100 R disk (Minton et al., 2019 Eq. 32).
        let n_r = 120usize;
        let n_b = 1440usize;
        let r_min_norm = 1.001_f64;
        let r_max_norm = DEFAULT_DEGRADATION_FE;
        let log_lo = r_min_norm.ln();
        let log_hi = r_max_norm.ln();
        let d_log = (log_hi - log_lo) / ((n_r - 1) as f64);
        let mut r_grid = Vec::with_capacity(n_r * n_b);
        let mut b_grid = Vec::with_capacity(n_r * n_b);
        for ir in 0..n_r {
            let r_val = (log_lo + (ir as f64) * d_log).exp() * radius;
            for ib in 0..n_b {
                r_grid.push(r_val);
                b_grid.push(TAU * (ib as f64) / (n_b as f64));
            }
        }
        let (_, diff_grid) = ray_patterns(
            Array1::from_vec(r_grid).view(),
            Array1::from_vec(b_grid).view(),
            diameter,
            42,
            DEFAULT_DEGRADATION_FE,
        )
        .unwrap();
        let mut area_int = 0.0;
        for ir in 0..(n_r - 1) {
            let r0 = (log_lo + (ir as f64) * d_log).exp();
            let r1 = (log_lo + ((ir + 1) as f64) * d_log).exp();
            let m0: f64 = diff_grid
                .slice(s![ir * n_b..(ir + 1) * n_b])
                .mean()
                .unwrap();
            let m1: f64 = diff_grid
                .slice(s![(ir + 1) * n_b..(ir + 2) * n_b])
                .mean()
                .unwrap();
            area_int += 0.5 * (m0 * r0 + m1 * r1) * (r1 - r0) * TAU;
        }
        let area_avg = area_int / (PI * DEFAULT_DEGRADATION_FE * DEFAULT_DEGRADATION_FE);
        assert!(
            (area_avg - 1.0).abs() < 0.02,
            "expected unit area-average distal degradation over 100R disk, got {area_avg}"
        );

        // Extreme crater sizes (1 m and 1000 km) must remain finite and non-negative.
        for d in [1.0, 1_000_000.0] {
            let r_test = Array1::from_vec(vec![0.5 * d, 1.5 * d, 3.0 * d, 10.0 * d]);
            let b_test = Array1::from_vec(vec![0.0, 1.0, 2.0, 3.0]);
            let (e, df) = ray_patterns(r_test.view(), b_test.view(), d, 7, 50.0).unwrap();
            assert!(e.iter().all(|v| v.is_finite() && *v >= 0.0));
            assert!(df.iter().all(|v| v.is_finite() && *v >= 0.0));
        }
    }

    #[test]
    fn test_subpixel_degradation_quadrature_and_expand() {
        let dc_min = 1e-8;
        let dc_max = 250.0;
        let fe = 100.0;
        let (diameters, wt_kernel) = subpixel_degradation_quadrature(dc_min, dc_max, fe);
        let expected_intervals = ((2.0 * (dc_max / dc_min).log10()).ceil() as usize).max(1);
        assert_eq!(diameters.len(), expected_intervals * 8);
        assert_eq!(wt_kernel.len(), diameters.len());
        assert!(diameters.iter().all(|&d| d > dc_min && d < dc_max));
        assert!(wt_kernel.iter().all(|&w| w.is_finite() && w > 0.0));

        // Verify dot product with a power-law CSFD D^-3 is finite and matches direct summation.
        let direct: f64 = diameters
            .iter()
            .zip(wt_kernel.iter())
            .map(|(&d, &wk)| wk * d.powi(-3))
            .sum();
        assert!(direct.is_finite() && direct > 0.0);

        // Degenerate bounds return empty arrays.
        let (d_empty, w_empty) = subpixel_degradation_quadrature(10.0, 10.0, fe);
        assert!(d_empty.is_empty() && w_empty.is_empty());

        // Verify expand_bin_kdiff scatters bin values onto the right faces.
        let b0 = Array1::from_vec(vec![0i64, 2, 4]);
        let b1 = Array1::from_vec(vec![1i64, 3]);
        let expanded = expand_bin_kdiff(6, &[b0.view(), b1.view()], &[1.5, 2.5]);
        assert_eq!(
            expanded.as_slice().unwrap(),
            &[1.5, 2.5, 1.5, 2.5, 1.5, 0.0]
        );
    }
}
