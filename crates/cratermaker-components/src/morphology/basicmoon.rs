use crate::ArrayResult;
use crate::morphology::{blend_step, smooth_clamp, smooth_positive_part, smootherstep, standard_normal};
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BRENTQ_XTOL, BrentqResult, brentq};
use libm::erf;
use numpy::ndarray::prelude::*;
use pyo3::FromPyObject;
use rand::SeedableRng;
use rand::prelude::*;
use rand::seq::SliceRandom;
use rand_chacha::{ChaCha8Rng, ChaCha12Rng};
use rayon::iter::{IndexedParallelIterator, IntoParallelIterator, ParallelIterator};
use std::f64::consts::{PI, SQRT_2, TAU};

/// Minimum number of points per parallel work item in `basicmoon_profile`.
const PROFILE_PAR_MIN_LEN: usize = 2048;

/// Radial half-width of the smooth cap that limits the wall to the rim height, as a fraction of the rim width. It sets how
/// gradually the wall rounds over into the rim crest.
const RIM_CAP_WIDTH: f64 = 0.05;

/// Half-width of the smoothing at each end of the clamp that assigns the upper rim to the ejecta, as a fraction of the ejecta
/// rim height.
const SPLIT_CLAMP_SMOOTHING: f64 = 0.25;

/// Half-width of the blend across the rim from the inside to the outside form of the ejecta part, as a fraction of the rim
/// width.
const SPLIT_RIM_BLEND: f64 = 0.05;

const NRAYMAX: usize = 5;
const NPATT: usize = 8;
const FRAYREDUCTION: f64 = 0.5;
const RAYP: f64 = 2.0;
const RAYQ: i32 = 4;
const FPEAK: f64 = 8000.0;
const RRAY_MAX: f64 = 100.0;

/// Defines crater dimensions for surface modification computations.
///
/// Used to parameterize the final crater size in meters.
#[derive(FromPyObject, Clone, Copy, Debug)]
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
        let u = ((self.diameter / REBOUND_ONSET.0).ln() / (REBOUND_ONSET.1 / REBOUND_ONSET.0).ln()).clamp(0.0, 1.0);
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
        let deposit = frac * 2.0 * std::f64::consts::PI * c.rim_height * c.radius * c.radius / (-ejp - 2.0);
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
    combine_profile(radial_distances, reference_elevations, &parts, include_crater, include_ejecta)
}

/// The crater part (with the ring scarp) and the ejecta part of the basic profile at each radial distance (see
/// `basicmoon_profile_one`), evaluated once so that they can be combined with references in several ways (`combine_profile`).
pub fn basicmoon_parts(radial_distances: ArrayView1<'_, f64>, crater: &BasicMoonCrater) -> (Array1<f64>, Array1<f64>) {
    // Each point is independent, so evaluate them in parallel. The minimum chunk length keeps small regions (the vast majority
    // of craters) from paying more in thread coordination than they gain.
    let parts: Vec<(f64, f64)> = (0..radial_distances.len())
        .into_par_iter()
        .with_min_len(PROFILE_PAR_MIN_LEN)
        .map(|i| basicmoon_parts_one(radial_distances[i], crater))
        .collect();
    (Array1::from_iter(parts.iter().map(|p| p.0)), Array1::from_iter(parts.iter().map(|p| p.1)))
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
    assert_eq!(radial_distances.len(), reference_elevations.len());
    assert_eq!(radial_distances.len(), parts.0.len());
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
fn quintic_hermite(u: f64, length: f64, start: (f64, f64, f64), end: (f64, f64, f64)) -> f64 {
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
fn floorfunc(r: f64, rc: f64, hc: f64, ro: f64, hf: f64) -> f64 {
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
fn wallfunc(r: f64, radius: f64, rf: f64, hr: f64, hf: f64, beta: f64) -> f64 {
    let r0 = (r - rf) / (radius - rf);
    let c = (hr - hf) * ((-beta / 2.0).exp() + 1.0) / (beta.exp() - 1.0);
    (c * ((beta * r0).exp() - beta.exp()) / (1.0 + (beta * (r0 - 0.5)).exp())) + hr
}

/// The wall elevation and its first and second derivatives with respect to `r`, computed analytically.
#[inline]
fn wallfunc_derivatives(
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
fn upliftfunc(r: f64, radius: f64, hu: f64, rw: f64) -> f64 {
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
fn ejecta_rim_function(r: f64, radius: f64, fe: f64, hr: f64, ejprofile: f64, rw: f64) -> f64 {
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
    ff: f64,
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
) -> (f64, f64) {
    let r = r_m / crater_radius;
    if !r.is_finite() || r < 1.0 || r > rray {
        return (0.0, 0.0);
    }

    let rtrans = r - 1.0;
    let log_r_over_l1 = (r / l1).ln();
    let log_rray_over_l1 = (rray / l1).ln();
    let exp_rw_decay = (1.0 - (r / rmin).powi(2)).exp();
    let rayq_f = RAYQ as f64;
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
        let nraymax_p = nraymax_f.powf(RAYP);
        let tmp = nraymax_p - (nraymax_p - 1.0) * log_r_over_l1 / log_rray_over_l1;
        let n = if tmp < 0.0 {
            layer.nraymax
        } else {
            (tmp.powf(1.0 / RAYP).floor() as usize).clamp(1, layer.nraymax)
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
                let ratio_q = (rtrans / rpeak).powi(RAYQ);
                let f = layer.ff * FPEAK * ratio_q * (inv_rayq * (1.0 - ratio_q)).exp();
                if f > crate::VSMALL {
                    diff_pat += f * gauss;
                }
            }
        }

        ej_sum += layer.weight * ej_pat;
        diff_sum += layer.weight * diff_pat;
    }

    (ej_sum * inv_weight_sum, diff_sum * inv_weight_sum)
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
) -> Result<(Array1<f64>, Array1<f64>), String> {
    if radial_distances.len() != bearings.len() {
        return Err("radial_distances and bearings must have same length".into());
    }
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
    let rray = RRAY_MAX.max(l1 * 1.5);
    let log_rray_over_l1 = (rray / l1).ln();
    let rayfmult = 5.0_f64.powf(-4.0 / 1.2);
    let ff = rayfmult * (20.0 / rray).sqrt() * 0.25;

    let mut rng = ChaCha12Rng::seed_from_u64(seed);
    let mut layers = Vec::with_capacity(NPATT);
    let mut weight_sum = 0.0;

    for p in 0..NPATT {
        let nraymax = NRAYMAX + p + 1;
        let nraymax_f = nraymax as f64;
        let mut thetari: Vec<f64> = (1..=nraymax)
            .map(|i| TAU * (i as f64) / nraymax_f)
            .collect();
        thetari.shuffle(&mut rng);
        let rotation = rng.random::<f64>() * TAU;
        let weight = FRAYREDUCTION.powi(p as i32);
        weight_sum += weight;

        let rw0 = rmin * PI / (2.0 * nraymax_f);
        let rw1 = TAU / nraymax_f;
        let nraymax_p = nraymax_f.powf(RAYP);

        let mut lengths = Vec::with_capacity(nraymax);
        let mut rpeaks = Vec::with_capacity(nraymax);
        for i in 0..nraymax {
            // 0-indexed equivalent of CTEM's 1-indexed (Nraymax - i + 1)^rayp.
            let rank = (nraymax - i) as f64;
            let length = l1
                * (log_rray_over_l1 * (rank.powf(RAYP) - 1.0) / (nraymax_p - 1.0)).exp();
            lengths.push(length);
            rpeaks.push((length - 1.0) * 0.5);
        }

        layers.push(RayPatternLayer {
            nraymax,
            rotation,
            weight,
            rw0,
            rw1,
            ff,
            thetari,
            lengths,
            rpeaks,
        });
    }

    let inv_weight_sum = 1.0 / weight_sum;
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
/// * A 1D array of ray-modulated ejecta thickness multipliers.
pub fn ray_intensity(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_diameter: f64,
    seed: u64,
) -> ArrayResult {
    let (ej, _) = ray_patterns(radial_distances, bearings, crater_diameter, seed)?;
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
    let kd1 = degradation_breakpoint_coefficient(fe);
    degradation_smooth_broken(diameter / 2.0, kd1)
}

/// Vectorized form of [`degradation_function`] over an array of diameters.
///
/// # Arguments
///
/// * `diameter` - 1D array of final crater diameters (meters).
/// * `fe` - Degradation function size factor.
///
/// # Returns
///
/// * A 1D array of degradation states, one per diameter.
pub fn degradation_function_array(diameter: ArrayView1<'_, f64>, fe: f64) -> Array1<f64> {
    let kd1 = degradation_breakpoint_coefficient(fe);
    diameter.mapv(|d| degradation_smooth_broken(d / 2.0, kd1))
}

/// Builds the composite 8-point Gauss-Legendre quadrature abscissas and combined degradation kernel weights
/// for subpixel degradation over `[dc_min, dc_max]` in `ln(D)` (two subintervals per decade).
///
/// For any separable production function `n(D, t_start, t_end) = csfd(D) * chronology(t_start, t_end)`,
/// the base subpixel degradation rate per unit chronology for a bin with maximum subpixel crater
/// diameter `dc_max` is `dot(weights_times_kernel, csfd(diameters))`.
///
/// # Arguments
///
/// * `dc_min` - Minimum crater diameter (meters, must be > 0).
/// * `dc_max` - Maximum subpixel crater diameter for the bin (meters).
/// * `fe` - Degradation function size factor.
///
/// # Returns
///
/// * `(diameters, weights_times_kernel)` where `weights_times_kernel[i] = w_i * D_i * k(D_i, fe) * pi * (D_i / 2)^2 * fe^2`.
pub fn subpixel_degradation_quadrature(
    dc_min: f64,
    dc_max: f64,
    fe: f64,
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

    let kd1 = degradation_breakpoint_coefficient(fe);
    let area_coeff = PI * 0.25 * fe * fe;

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
            let k = degradation_smooth_broken(d / 2.0, kd1);
            let region_area = area_coeff * d * d;
            diameters.push(d);
            wt_kernel.push(w * d * k * region_area);
        }
    }

    (Array1::from_vec(diameters), Array1::from_vec(wt_kernel))
}

/// Expands per-bin accumulated `Kdiff` values onto a per-face array of length `n_face`.
///
/// # Arguments
///
/// * `n_face` - Total number of faces on the surface mesh.
/// * `bin_indices` - Slice of 1D face-index arrays, one per face-size bin.
/// * `bin_values` - Slice of accumulated `Kdiff` scalars, one per bin.
///
/// # Returns
///
/// * A length-`n_face` array with each bin's `Kdiff` value accumulated onto its member faces.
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

// Breakpoint radius (m) between the mare-scale and highlands-scale degradation power laws.
const DEG_RB: f64 = 0.5e3;
// Mare-scale and highlands-scale power-law exponents.
const DEG_PSI_1: f64 = 2.0;
const DEG_PSI_2: f64 = 1.2;
// Smoothing width of the broken power law.
const DEG_DELTA: f64 = 1.0e0;

// Calibrated normalized visibility threshold Kv(r_b) / r_b^2 at the breakpoint radius DEG_RB (D = 1 km)
// for (d/D)_cutoff = 0.050 (Minton et al. 2019, eq. 32; recalibrated with BasicMoonMorphology).
const DEG_KV1: f64 = 0.1560765654825957;

/// The amplitude of the smoothly broken power law, derived from the mare-scale degradation function of Minton et al. (2019)
/// eq. (32) evaluated at the breakpoint radius.
fn degradation_breakpoint_coefficient(fe: f64) -> f64 {
    let kv1 = DEG_KV1;
    let neq1 = 0.0084;
    let eta = 3.2;
    let gamma = 2.0;
    let beta = 2.0;
    let kd1 = kv1
        * (PI * fe.powf(2.0) * neq1 * (gamma * beta / ((eta - 2.0) * (beta + gamma - eta))))
            .powf(-gamma / (eta - beta));
    let psi = gamma * ((eta - 2.0) / (eta - beta));
    let kdmare_rb = kd1 * DEG_RB.powf(psi);
    kdmare_rb / (1.0 + (DEG_PSI_1 - DEG_PSI_2) / DEG_PSI_1).powf(2.0)
}

/// Smoothly broken power law in crater radius `r` with amplitude `a`.
#[inline]
fn degradation_smooth_broken(r: f64, a: f64) -> f64 {
    let xr = r / DEG_RB;
    a * xr.powf(DEG_PSI_1)
        * (0.5 * (1.0 + xr.powf(1.0 / DEG_DELTA))).powf((DEG_PSI_2 - DEG_PSI_1) / DEG_DELTA)
}

/// 8-point Gauss-Legendre nodes and weights on [-1, 1] (matching `np.polynomial.legendre.leggauss(8)`).
const GL8_NODES: [f64; 8] = [
    -0.9602898564975363,
    -0.7966664774136267,
    -0.5255324099163290,
    -0.1834346424956498,
    0.1834346424956498,
    0.5255324099163290,
    0.7966664774136267,
    0.9602898564975363,
];
const GL8_WEIGHTS: [f64; 8] = [
    0.10122853629037626,
    0.22238103445337447,
    0.3137066458778873,
    0.3626837833783620,
    0.3626837833783620,
    0.3137066458778873,
    0.22238103445337447,
    0.10122853629037626,
];

const EJPROFILE_MAX: f64 = -2.05;
const EJPROFILE_LIMIT: f64 = -6.0;
const FRAC_EJRIM_LOGIT_SIGMA: f64 = 0.35;
const EJPROFILE_LOG_SIGMA: f64 = 0.50;
const VOLUME_SOLVE_TOLERANCE: f64 = 1e-6;
const VOLUME_SOLVE_ITERATIONS: usize = 10;
const MULTIRING_FRAC_EJRIM: f64 = 0.4047612450358902;
const MULTIRING_EJPROFILE: f64 = -2.8211551267661767;

/// Solve for the volume-conserving `(frac_ejrim, ejprofile)` pair for a `BasicMoonCrater`.
///
/// Exploits the exact algebraic linearity of `volume_integrand(r, include_crater=true, include_ejecta=false)` in
/// `frac_ejrim`:
///   `V(f, pej) = V_base + (1 - f) * V_uplift + f * V_ej_diff(pej)`
/// where `V_base` and `V_uplift` are integrated once per crater, and `V_ej_diff(pej)` is only nonzero on the rim blend
/// zone `[radius - rim_width, radius + rim_width]`.
pub fn solve_ejecta_volume_balance(
    crater: &BasicMoonCrater,
    ejecta_truncation: f64,
    rebound: f64,
) -> (f64, f64) {
    let mut frac_out = crater.frac_ejrim;
    let mut ejp_out = crater.ejprofile;
    if crater.rim_height <= 0.0 || !crater.radius.is_finite() || crater.radius <= 0.0 {
        return (frac_out, ejp_out);
    }

    let radius = crater.radius;
    let floor_radius = crater.floor_radius;
    let rim_width = crater.rim_width;
    let floor_blend_width =
        (if floor_radius < 0.5 * radius { floor_radius } else { radius - floor_radius })
            * crater.floor_blend;
    let rim_outer = radius + rim_width;
    let rmax = ejecta_truncation * radius;
    let top = rmax.min(radius + (12.0 * rim_width).max(2.0 * radius));
    if !top.is_finite() || top <= 0.0 {
        return (frac_out, ejp_out);
    }

    // Build sorted unique subinterval edges matching BasicMoonMorphology._volume_quadrature_edges
    let mut pts = Vec::with_capacity(20);
    pts.push(0.0);
    pts.push(floor_radius - floor_blend_width);
    pts.push(floor_radius);
    pts.push(floor_radius + floor_blend_width);
    pts.push(radius - rim_width);
    pts.push(radius);
    if crater.peak_width > 0.0 {
        pts.push(crater.peak_ring_radius - 3.0 * crater.peak_width);
        pts.push(crater.peak_ring_radius);
        pts.push(crater.peak_ring_radius + 3.0 * crater.peak_width);
    }
    if rim_outer < top {
        for i in 0..4 {
            pts.push(rim_outer + (top - rim_outer) * (i as f64 / 3.0));
        }
    }
    pts.push(top);

    if pts.iter().any(|x| !x.is_finite()) {
        return (frac_out, ejp_out);
    }
    for x in &mut pts {
        *x = x.clamp(0.0, top);
    }
    pts.sort_by(|a, b| a.total_cmp(b));
    pts.dedup();
    if pts.len() < 2 {
        return (frac_out, ejp_out);
    }

    // Split each subinterval in two, matching `np.sort(np.concatenate((edges, 0.5*(edges[1:]+edges[:-1]))))`
    let mut edges = Vec::with_capacity(pts.len() * 2 - 1);
    for i in 0..pts.len() - 1 {
        edges.push(pts[i]);
        edges.push(0.5 * (pts[i] + pts[i + 1]));
    }
    edges.push(*pts.last().unwrap());

    // Precompute V_base, V_uplift, and the rim-zone quadrature points for V_ej_diff(pej)
    let beta = (1.0 + crater.wall_curvature * 9.0).clamp(1.0, 10.0);
    let rfw = (if floor_radius < 0.5 * radius {
        floor_radius
    } else {
        radius - floor_radius
    } * crater.floor_blend)
        .max(1e-8 * radius);
    let (fillet_start, fillet_end) = (floor_radius - rfw, floor_radius + rfw);
    let (w_end, slope_end, curv_end) = wallfunc_derivatives(
        fillet_end,
        radius,
        floor_radius,
        crater.rim_height,
        crater.floor_elevation,
        beta,
    );
    let (_, wall_slope_at_rim, _) = wallfunc_derivatives(
        radius,
        radius,
        floor_radius,
        crater.rim_height,
        crater.floor_elevation,
        beta,
    );
    let cap_width = RIM_CAP_WIDTH * rim_width * wall_slope_at_rim.abs();
    let cap_level = crater.rim_height + 0.15625 * cap_width;
    let inv_2rw = 1.0 / (2.0 * rim_width);
    let rim_inner = radius - rim_width;

    let mut v_base_acc = 0.0f64;
    let mut v_uplift_acc = 0.0f64;
    // Only points strictly inside (rim_inner, rim_outer) contribute to V_ej_diff(pej)
    let mut ej_zone: Vec<(f64, f64, f64)> = Vec::with_capacity(32); // (r, wr, phi_rim)

    for seg in edges.windows(2) {
        let a = seg[0];
        let b = seg[1];
        let half = 0.5 * (b - a);
        let mid = 0.5 * (a + b);
        for k in 0..8 {
            let r = mid + half * GL8_NODES[k];
            let wr = half * GL8_WEIGHTS[k] * r;
            let phi_rim = smootherstep((r - rim_inner) * inv_2rw);
            let scarp = scarp_function(r, crater);

            if phi_rim < 1.0 {
                let base = if r <= fillet_start {
                    crater.floor_elevation
                } else if r < fillet_end {
                    quintic_hermite(
                        (r - fillet_start) / (fillet_end - fillet_start),
                        fillet_end - fillet_start,
                        (crater.floor_elevation, 0.0, 0.0),
                        (w_end, slope_end, curv_end),
                    )
                } else {
                    wallfunc(
                        r,
                        radius,
                        floor_radius,
                        crater.rim_height,
                        crater.floor_elevation,
                        beta,
                    )
                };
                let interior = base
                    + floorfunc(
                        r,
                        crater.peak_width,
                        crater.peak_height,
                        crater.peak_ring_radius,
                        0.0,
                    );
                let hwall = interior - smooth_positive_part(interior - cap_level, cap_width);
                v_base_acc += wr * ((1.0 - phi_rim) * hwall + scarp);
            } else if scarp != 0.0 {
                v_base_acc += wr * scarp;
            }

            if phi_rim > 0.0 {
                v_uplift_acc += wr * phi_rim * upliftfunc(r, radius, crater.rim_height, rim_width);
                if phi_rim < 1.0 {
                    ej_zone.push((r, wr, phi_rim));
                }
            }
        }
    }

    let v_base = TAU * v_base_acc;
    let v_uplift = TAU * v_uplift_acc;

    let v_ej_diff = |pej: f64| -> f64 {
        let mut acc = 0.0f64;
        for &(r, wr, phi_rim) in &ej_zone {
            let ej_rim = ejecta_rim_function(r, radius, 1.0, crater.rim_height, pej, rim_width);
            let ej_prof = if r > radius { ej_rim } else { 0.0 };
            acc += wr * (phi_rim * ej_rim - ej_prof);
        }
        TAU * acc
    };

    let rim_area = TAU * crater.rim_height * radius * radius;
    let frac0 = crater.frac_ejrim;
    let frac_ref = frac0.clamp(1e-3, 1.0 - 1e-3);
    let logit0 = (frac_ref / (1.0 - frac_ref)).ln();
    let ej_ref = crater.ejprofile.clamp(EJPROFILE_LIMIT, EJPROFILE_MAX);
    let ln_p0 = (-ej_ref - 2.0).ln();

    let candidate = |f: f64, excavated: f64| -> (f64, f64, bool) {
        if excavated >= 0.0 {
            return (f64::NAN, f64::INFINITY, false);
        }
        let ejp = if f > 0.0 {
            (-2.0 - f * rim_area / (-excavated)).clamp(EJPROFILE_LIMIT, EJPROFILE_MAX)
        } else {
            EJPROFILE_LIMIT
        };
        let deposit = f * rim_area / (-ejp - 2.0);
        (ejp, (deposit + excavated).abs() / (-excavated), true)
    };

    let balanced = |imb: f64| if imb < 1e-9 { 0.0 } else { imb };

    let penalty = |f: f64, ejp: f64| -> f64 {
        if !(f > 0.0 && f < 1.0) {
            return f64::INFINITY;
        }
        let df = ((f / (1.0 - f)).ln() - logit0) / FRAC_EJRIM_LOGIT_SIGMA;
        let dp = ((-ejp - 2.0).ln() - ln_p0) / EJPROFILE_LOG_SIGMA;
        df * df + dp * dp
    };

    let evaluate_grid = |grid: &[f64], cur_ejp: f64| -> Option<(f64, f64, f64, usize)> {
        let ved = v_ej_diff(cur_ejp);
        let mut best: Option<(f64, f64, f64, f64, f64, usize)> = None;
        for (idx, &f) in grid.iter().enumerate() {
            let v = v_base + (1.0 - f) * v_uplift + f * ved;
            let (ejp, imb_raw, ok) = candidate(f, v);
            if ok {
                let key = (balanced(imb_raw), penalty(f, ejp), (f - frac0).abs());
                let replace = match best {
                    None => true,
                    Some((b0, b1, b2, _, _, _)) => {
                        key.0 < b0
                            || (key.0 == b0 && (key.1 < b1 || (key.1 == b1 && key.2 < b2)))
                    }
                };
                if replace {
                    best = Some((key.0, key.1, key.2, f, ejp, idx));
                }
            }
        }
        best.map(|(imb, _, _, f, ejp, idx)| (f, ejp, imb, idx))
    };

    // Coarse scan across (0, 1]
    let mut coarse = Vec::with_capacity(52);
    coarse.push(frac_ref);
    for i in 0..50 {
        coarse.push(0.01 + (0.99 - 0.01) * (i as f64 / 49.0));
    }
    coarse.push(1.0);
    coarse.sort_by(|a, b| a.total_cmp(b));
    coarse.dedup();

    if let Some((mut f_best, mut ejp_best, _, idx_best)) = evaluate_grid(&coarse, ejp_out) {
        let lo_f = coarse[idx_best.saturating_sub(1)];
        let hi_f = coarse[(idx_best + 1).min(coarse.len() - 1)];
        let mut fine = Vec::with_capacity(26);
        for _ in 0..2 {
            fine.clear();
            fine.push(f_best);
            for i in 0..25 {
                fine.push(lo_f + (hi_f - lo_f) * (i as f64 / 24.0));
            }
            fine.sort_by(|a, b| a.total_cmp(b));
            fine.dedup();
            let Some((f_ref, ejp_ref, _, _)) = evaluate_grid(&fine, ejp_best) else {
                break;
            };
            let prev_ejp = ejp_best;
            f_best = f_ref;
            ejp_best = ejp_ref;
            if (ejp_best - prev_ejp).abs() <= 1e-3 {
                break;
            }
        }

        // Fixed-point convergence of ejprofile at f_best
        let mut ejp = ejp_best;
        let mut imb = f64::INFINITY;
        for _ in 0..VOLUME_SOLVE_ITERATIONS {
            let v = v_base + (1.0 - f_best) * v_uplift + f_best * v_ej_diff(ejp);
            let (updated, imb_raw, excavates) = candidate(f_best, v);
            if !excavates {
                imb = f64::INFINITY;
                break;
            }
            let step = (updated - ejp).abs();
            ejp = updated;
            imb = balanced(imb_raw);
            if step <= VOLUME_SOLVE_TOLERANCE {
                break;
            }
        }
        if imb.is_finite() {
            frac_out = f_best;
            ejp_out = ejp;
        }
    }

    if rebound > 0.0 {
        let f_bal = frac_out.clamp(1e-4, 1.0 - 1e-4);
        let logit_blend = (1.0 - rebound) * (f_bal / (1.0 - f_bal)).ln()
            + rebound * (MULTIRING_FRAC_EJRIM / (1.0 - MULTIRING_FRAC_EJRIM)).ln();
        frac_out = 1.0 / (1.0 + (-logit_blend).exp());
        let ejp_bal = ejp_out.clamp(EJPROFILE_LIMIT, EJPROFILE_MAX);
        let ln_p_blend = (1.0 - rebound) * (-ejp_bal - 2.0).ln()
            + rebound * (-MULTIRING_EJPROFILE - 2.0).ln();
        ejp_out = -2.0 - ln_p_blend.exp();
    }

    (frac_out, ejp_out)
}

/// Sampled morphometric parameters for a `BasicMoonCrater`.
#[derive(Clone, Copy, Debug)]
pub struct SampledBasicMoonMorphometry {
    pub rim_height: f64,
    pub rim_width: f64,
    pub floor_elevation: f64,
    pub floor_radius: f64,
    pub wall_curvature: f64,
    pub floor_blend: f64,
    pub frac_ejrim: f64,
    pub ejprofile: f64,
    pub peak_height: f64,
    pub peak_width: f64,
    pub peak_ring_radius: f64,
    pub floor_tilt: f64,
    pub floor_tilt_bearing: f64,
    pub scarp_radius: f64,
    pub scarp_height: f64,
    pub scarp_width: f64,
}

#[derive(Clone, Copy)]
enum FitScale {
    LogLog,
    LogX,
}

#[derive(Clone, Copy)]
enum ScatterModel {
    Normal,
    LogNormal,
}

#[derive(Clone, Copy)]
struct MorphFit {
    coeffs: [f64; 3],
    c: f64,
    alpha: f64,
    fit_scale: FitScale,
    scatter: ScatterModel,
    x_min: f64,
    x_max: f64,
    x_ref: f64,
    upper_slope: f64,
}

#[inline]
fn eval_morph_fit(fit: &MorphFit, x: f64, compute_nominal: bool, deviate: Option<f64>, rng: &mut ChaCha8Rng) -> f64 {
    let xc = x.clamp(fit.x_min, fit.x_max);
    let xval = xc.ln();
    let poly = fit.coeffs[0] + fit.coeffs[1] * xval + fit.coeffs[2] * xval * xval;
    let y = match fit.fit_scale {
        FitScale::LogLog => poly.exp(),
        FitScale::LogX => poly,
    };
    let scale = match fit.fit_scale {
        FitScale::LogLog => {
            if x > fit.x_max {
                (x / xc).powf(fit.upper_slope)
            } else {
                x / xc
            }
        }
        FitScale::LogX => 1.0,
    };
    if compute_nominal {
        return y * scale;
    }
    let dev = deviate.unwrap_or_else(|| standard_normal(rng));
    match fit.scatter {
        ScatterModel::LogNormal => {
            let sigma_ln = (fit.c + fit.alpha * (xc.ln() - fit.x_ref)).exp().sqrt();
            y * (sigma_ln * dev).exp() * scale
        }
        ScatterModel::Normal => {
            let sigma = match fit.fit_scale {
                FitScale::LogLog => (0.5 * fit.c).exp() * y.powf(0.5 * fit.alpha),
                FitScale::LogX => (fit.c + fit.alpha * y).max(0.0).sqrt(),
            };
            (y + sigma * dev) * scale
        }
    }
}

#[inline]
fn smoothstep_unit(x: f64) -> f64 {
    let t = x.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

#[inline]
fn log_step(diameter: f64, lo: f64, hi: f64) -> f64 {
    smoothstep_unit((diameter / lo).ln() / (hi / lo).ln())
}

/// Sample all baseline morphometric parameters (and solve ejecta volume balance when requested)
/// for a `BasicMoonCrater` in a single Rust call, matching `BasicMoonCrater.maker` in `basicmoon.py`.
#[allow(clippy::too_many_arguments)]
pub fn sample_basicmoon_morphometry(
    diameter: f64,
    morphology_type: &str,
    valid_d_min: f64,
    valid_d_max: f64,
    compute_nominal: bool,
    conserve_volume: bool,
    peak_in_profile: bool,
    ejecta_truncation: f64,
    seed: u64,
) -> SampledBasicMoonMorphometry {
    const NON_SIMPLE_X_MIN: f64 = 12060.776126394443;
    const NON_SIMPLE_X_MAX: f64 = 136569.08247240804;
    const NON_SIMPLE_FLOOR_COEFFS: [f64; 3] = [6.228704419081566, 0.043398512731655174, 0.009068374449593998];
    const NON_SIMPLE_RIM_COEFFS: [f64; 3] = [5.20361715198334, -0.11453436847617142, 0.025105808138771373];
    const RING_DATA_MAX_D: f64 = 988.6e3;
    let non_simple_vslope = NON_SIMPLE_FLOOR_COEFFS[1] + 2.0 * NON_SIMPLE_FLOOR_COEFFS[2] * NON_SIMPLE_X_MAX.ln();

    let non_simple = matches!(
        morphology_type,
        "complex" | "transitional" | "basin" | "multiring" | "peakring" | "ring"
    );

    let floor_fit = if non_simple {
        MorphFit {
            coeffs: NON_SIMPLE_FLOOR_COEFFS,
            c: -3.896394812514182,
            alpha: -0.5546987550121527,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 10.30162133305592,
            upper_slope: non_simple_vslope,
        }
    } else {
        MorphFit {
            coeffs: [-3.979752385199293, 1.54381759221194, -0.03334186751664677],
            c: -3.9931109902489275,
            alpha: -0.26071155480588115,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 8.389456184881865,
            upper_slope: 1.0,
        }
    };
    let rim_h_fit = if non_simple {
        MorphFit {
            coeffs: NON_SIMPLE_RIM_COEFFS,
            c: -3.0876568483154343,
            alpha: 1.6511977607612571,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: non_simple_vslope,
        }
    } else {
        MorphFit {
            coeffs: [-3.5542617608388096, 1.0093247782469095, 0.00444650891791272],
            c: -5.699394633460731,
            alpha: -0.19890505427968827,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: 114.29288745466218,
            x_max: 12863.21277570362,
            x_ref: 7.950114248785894,
            upper_slope: 1.0,
        }
    };
    let rim_w_fit = if non_simple {
        MorphFit {
            coeffs: [19.09819682376756, -3.0444968967088917, 0.18658559498130467],
            c: -4.019524610605341,
            alpha: 2.1406629022085246,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [-3.1580381994811417, 1.4800170697740265, -0.03936837662995788],
            c: -3.1229375645622865,
            alpha: 1.9553060602140493,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::Normal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let floor_r_fit = if non_simple {
        MorphFit {
            coeffs: [-15.93569252908765, 3.5759345794649127, -0.11275862232298753],
            c: -4.112698583745451,
            alpha: -1.1089376740320276,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 10.30162133305592,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [-1.977448632884101, 0.7739798351891516, 0.023992241532671363],
            c: -2.917365314699089,
            alpha: -0.46252594459213675,
            fit_scale: FitScale::LogLog,
            scatter: ScatterModel::LogNormal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 8.389456184881865,
            upper_slope: 1.0,
        }
    };
    let wall_c_fit = if non_simple {
        MorphFit {
            coeffs: [8.487150118544074, -1.6751371267568027, 0.08324044638098378],
            c: -5.749831239704206,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [0.04276154426076039, 0.08274120819561653, -0.008220292162235484],
            c: -4.9704008369860535,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let floor_b_fit = if non_simple {
        MorphFit {
            coeffs: [-8.446081548018446, 1.791107986657214, -0.08645564637214528],
            c: -3.7768924080345405,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: NON_SIMPLE_X_MIN,
            x_max: NON_SIMPLE_X_MAX,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    } else {
        MorphFit {
            coeffs: [1.0970431931049336, -0.12376285402087304, 0.007579980711761793],
            c: -3.3198599210894835,
            alpha: 0.0,
            fit_scale: FitScale::LogX,
            scatter: ScatterModel::Normal,
            x_min: 114.29288745466218,
            x_max: 15869.094334407944,
            x_ref: 0.0,
            upper_slope: 1.0,
        }
    };
    let peak_h_fit = MorphFit {
        coeffs: [3446.114633388009, -888.9879125470408, 58.43540553673689],
        c: 49177.29323139237,
        alpha: 108.72351648253827,
        fit_scale: FitScale::LogX,
        scatter: ScatterModel::Normal,
        x_min: 0.0,
        x_max: NON_SIMPLE_X_MAX,
        x_ref: 0.0,
        upper_slope: 1.0,
    };
    let peak_w_fit = MorphFit {
        coeffs: [370074.37674616196, -73224.92406382009, 3630.2460325568773],
        c: 3843578.4915611,
        alpha: 252.2461102371035,
        fit_scale: FitScale::LogX,
        scatter: ScatterModel::Normal,
        x_min: 0.0,
        x_max: NON_SIMPLE_X_MAX,
        x_ref: 0.0,
        upper_slope: 1.0,
    };

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let radius = 0.5 * diameter;
    let diameter_m = diameter.clamp(valid_d_min, valid_d_max);
    let fcorrection = diameter / diameter_m;

    let (rim_dev, floor_dev) = if !compute_nominal {
        let rho = if non_simple { 0.821 } else { -0.496 };
        let z0 = standard_normal(&mut rng);
        let z1 = standard_normal(&mut rng);
        (Some(z0), Some(rho * z0 + (1.0 - rho * rho).sqrt() * z1))
    } else {
        (None, None)
    };

    let min_rim_frac = if non_simple { 0.0041 } else { 0.0291 };
    let (min_rim, rim_fcorr) = if non_simple && diameter > NON_SIMPLE_X_MAX {
        (
            min_rim_frac * 0.5 * NON_SIMPLE_X_MAX * (diameter / NON_SIMPLE_X_MAX).powf(non_simple_vslope),
            fcorrection.powf(non_simple_vslope),
        )
    } else {
        (min_rim_frac * radius, fcorrection)
    };
    let rim_height = (eval_morph_fit(&rim_h_fit, diameter_m, compute_nominal, rim_dev, &mut rng) * rim_fcorr).max(min_rim);

    let min_rw_frac = if non_simple { 0.0520 } else { 0.1489 };
    let rim_width = (eval_morph_fit(&rim_w_fit, diameter_m, compute_nominal, None, &mut rng) * fcorrection).max(min_rw_frac * radius);

    let (mut frac_ejrim, mut ejprofile) = if morphology_type == "multiring" {
        (MULTIRING_FRAC_EJRIM, MULTIRING_EJPROFILE)
    } else {
        (if rim_height > 0.0 { 0.3 } else { 0.0 }, -3.0)
    };
    frac_ejrim = frac_ejrim.clamp(0.0, 1.0);

    let floor_fcorr = if non_simple && diameter > NON_SIMPLE_X_MAX {
        fcorrection.powf(non_simple_vslope)
    } else {
        fcorrection
    };
    let floor_elevation = (-eval_morph_fit(&floor_fit, diameter_m, compute_nominal, floor_dev, &mut rng) * floor_fcorr).min(0.0);

    let min_fr_frac = if non_simple { 0.2850 } else { 0.0119 };
    let floor_radius = (eval_morph_fit(&floor_r_fit, diameter_m, compute_nominal, None, &mut rng) * fcorrection)
        .max(min_fr_frac * radius)
        .min(0.8 * radius);

    let peaked = matches!(morphology_type, "complex" | "multiring");
    let ring_fraction = log_step(diameter, 200e3, 300e3);
    let peak_height = if peaked {
        let central_h = eval_morph_fit(&peak_h_fit, diameter_m, compute_nominal, None, &mut rng).max(0.0);
        if ring_fraction > 0.0 {
            let mut ring_h = 0.22 * (rim_height - floor_elevation).max(0.0);
            if !compute_nominal {
                ring_h *= (0.18 * standard_normal(&mut rng)).exp();
            }
            (1.0 - ring_fraction) * central_h + ring_fraction * ring_h
        } else {
            central_h
        }
    } else {
        0.0
    };
    let peak_width = if peaked {
        let central_w = eval_morph_fit(&peak_w_fit, diameter_m, compute_nominal, None, &mut rng).max(0.0);
        (1.0 - ring_fraction) * central_w + ring_fraction * 0.084 * radius
    } else {
        0.0
    };
    let peak_ring_radius = if peak_height > 0.0 && ring_fraction > 0.0 {
        let mut ratio = 0.460 * (diameter.min(RING_DATA_MAX_D) / 340.2e3).powf(0.107);
        if !compute_nominal {
            ratio *= (0.086 * (RING_DATA_MAX_D / diameter).min(1.0) * standard_normal(&mut rng)).exp();
        }
        ring_fraction * ratio * radius
    } else {
        0.0
    };

    let (floor_tilt, floor_tilt_bearing) = if compute_nominal || morphology_type == "simple" {
        (0.0, 0.0)
    } else {
        let sigma = 0.366 * (diameter / 50e3).powf(-0.380);
        let east = sigma * standard_normal(&mut rng);
        let north = sigma * standard_normal(&mut rng);
        (east.hypot(north), east.atan2(north).to_degrees().rem_euclid(360.0))
    };

    let wall_curvature = eval_morph_fit(&wall_c_fit, diameter_m, compute_nominal, None, &mut rng).clamp(0.0, 1.0);
    let floor_blend = eval_morph_fit(&floor_b_fit, diameter_m, compute_nominal, None, &mut rng).clamp(0.0, 1.0);

    let (scarp_radius, scarp_height, scarp_width) = if morphology_type == "multiring" {
        let mut ratio = 0.682;
        if !compute_nominal {
            ratio *= (0.04 * (RING_DATA_MAX_D / diameter).min(1.0) * standard_normal(&mut rng)).exp();
        }
        let h = 0.30 * (rim_height - floor_elevation).max(0.0) * log_step(diameter, 500e3, 650e3);
        (ratio * radius, h, 0.074 * radius)
    } else {
        (0.0, 0.0, 0.0)
    };

    let has_scarp = scarp_radius > 0.0;
    let rebound = if has_scarp { 1.0 } else { log_step(diameter, 250e3, 500e3) };
    if conserve_volume && rebound < 1.0 {
        let crater_for_solve = BasicMoonCrater {
            diameter,
            radius,
            transient_radius: None,
            floor_elevation,
            floor_radius,
            wall_curvature,
            floor_blend,
            rim_width,
            rim_height,
            frac_ejrim,
            ejprofile,
            peak_height: if peak_in_profile { peak_height } else { 0.0 },
            peak_width,
            peak_ring_radius,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            peak_seed: 0,
            floor_tilt,
            floor_tilt_bearing,
            level_floor: morphology_type != "simple",
            scarp_radius,
            scarp_height,
            scarp_width,
        };
        let (sf, se) = solve_ejecta_volume_balance(&crater_for_solve, ejecta_truncation, rebound);
        frac_ejrim = sf;
        ejprofile = se;
    }

    SampledBasicMoonMorphometry {
        rim_height,
        rim_width,
        floor_elevation,
        floor_radius,
        wall_curvature,
        floor_blend,
        frac_ejrim,
        ejprofile,
        peak_height,
        peak_width,
        peak_ring_radius,
        floor_tilt,
        floor_tilt_bearing,
        scarp_radius,
        scarp_height,
        scarp_width,
    }
}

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
        assert!((slope(1e-3, 2e-3) - DEG_PSI_1).abs() < 1e-5);
        assert!((slope(1e8, 2e8) - DEG_PSI_2).abs() < 1e-5);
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

        let (ej1, diff1) = ray_patterns(r_arr.view(), b_arr.view(), diameter, 42).unwrap();
        let (ej2, diff2) = ray_patterns(r_arr.view(), b_arr.view(), diameter, 42).unwrap();
        assert_eq!(ej1, ej2, "ray_patterns must be deterministic for a given seed");
        assert_eq!(diff1, diff2);

        // Inside the crater rim (r = 0.5 R), both ejecta and degradation patterns must be zero.
        for k in 0..n_theta {
            assert_eq!(ej1[k], 0.0);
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

        // Distal degradation intensity should be finite, non-negative, and active in the secondary zone (r = 5 R).
        let start_5r = 3 * n_theta;
        let diff_5r_max = diff1
            .slice(s![start_5r..start_5r + n_theta])
            .iter()
            .copied()
            .fold(0.0_f64, f64::max);
        assert!(diff_5r_max > 0.5 && diff_5r_max.is_finite());

        // Extreme crater sizes (1 m and 1000 km) must remain finite and non-negative.
        for d in [1.0, 1_000_000.0] {
            let r_test = Array1::from_vec(vec![0.5 * d, 1.5 * d, 3.0 * d, 10.0 * d]);
            let b_test = Array1::from_vec(vec![0.0, 1.0, 2.0, 3.0]);
            let (e, df) = ray_patterns(r_test.view(), b_test.view(), d, 7).unwrap();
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
        assert_eq!(expanded.as_slice().unwrap(), &[1.5, 2.5, 1.5, 2.5, 1.5, 0.0]);
    }
}
