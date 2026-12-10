//! Axisymmetric lunar crater, rim uplift, ring scarp, and ejecta elevation profiles.

use super::crater::BasicMoonCrater;
use super::degradation::degradation_function_with_params;
use super::params::DegradationParams;
use crate::morphology::{blend_step, smooth_clamp, smooth_positive_part, smootherstep};
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BRENTQ_XTOL, BrentqResult, brentq};
use crate::{ArrayResult, CratermakerError, Result};
use ndarray::prelude::*;
use rayon::prelude::*;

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
pub(crate) const SPLIT_RIM_BLEND: f64 = 0.05;

/// Evaluate the 1-D axisymmetric lunar crater and/or ejecta profile relative to `reference_elevations`.
///
/// # Arguments
///
/// * `radial_distances` - 1-D array of radial distances from crater center (m).
/// * `reference_elevations` - 1-D array of reference elevations corresponding to each radius (m).
/// * `crater` - [`BasicMoonCrater`] containing crater dimensions and morphology parameters.
/// * `include_crater` - Whether to include the crater cavity, uplift, and scarp part in the output.
/// * `include_ejecta` - Whether to include the ejecta blanket part in the output.
///
/// # Returns
///
/// * A 1-D array of modified elevations based on the crater model.
///
/// # Errors
///
/// Errors if `radial_distances` and `reference_elevations` have mismatched lengths.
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
    let n = radial_distances.len();
    let mut crater_part = vec![0.0_f64; n];
    let mut ejecta_part = vec![0.0_f64; n];
    if n < PROFILE_PAR_MIN_LEN {
        for i in 0..n {
            let (c, e) = basicmoon_parts_one(radial_distances[i], crater);
            crater_part[i] = c;
            ejecta_part[i] = e;
        }
    } else {
        crater_part
            .par_iter_mut()
            .zip(ejecta_part.par_iter_mut())
            .enumerate()
            .with_min_len(PROFILE_PAR_MIN_LEN)
            .for_each(|(i, (c_dst, e_dst))| {
                let (c, e) = basicmoon_parts_one(radial_distances[i], crater);
                *c_dst = c;
                *e_dst = e;
            });
    }
    (Array1::from_vec(crater_part), Array1::from_vec(ejecta_part))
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
        return Err(crate::CratermakerError::DimensionMismatch(format!(
            "radial_distances length ({}) does not match reference_elevations length ({})",
            radial_distances.len(),
            reference_elevations.len()
        )));
    }
    if radial_distances.len() != parts.0.len() {
        return Err(crate::CratermakerError::DimensionMismatch(format!(
            "radial_distances length ({}) does not match profile parts length ({})",
            radial_distances.len(),
            parts.0.len()
        )));
    }
    Ok(Array1::from_iter((0..radial_distances.len()).map(|i| {
        let href = reference_elevations[i];
        let crater_part = if include_crater { parts.0[i] } else { 0.0 };
        let ejecta_part = if include_ejecta { parts.1[i] } else { 0.0 };
        let value = href + crater_part + ejecta_part;
        if value.is_nan() { href } else { value }
    })))
}

/// Evaluate the 1-D axisymmetric lunar crater and/or ejecta profile at a single radial distance `r`.
///
/// # Arguments
///
/// * `r` - Radial distance from crater center (m).
/// * `href` - Reference surface elevation at `r` (m).
/// * `crater` - [`BasicMoonCrater`] containing crater dimensions and morphology parameters.
/// * `include_crater` - Whether to include the crater cavity, uplift, and scarp part in the output.
/// * `include_ejecta` - Whether to include the ejecta blanket part in the output.
///
/// # Returns
///
/// * Modified elevation at radius `r` based on the crater model.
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
        crater.wall_curvature.clamp(0.0, 1.0)
    };
    let floor_blend = if crater.floor_blend.is_nan() {
        0.5
    } else {
        crater.floor_blend.clamp(0.0, 1.0)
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
        crater.frac_ejrim.clamp(0.0, 1.0)
    };
    let ejprofile = if crater.ejprofile.is_nan() {
        -3.0
    } else {
        crater.ejprofile.clamp(-6.0, -0.25)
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
    if !crater.has_scarp()
        || crater.scarp_height.is_nan()
        || crater.scarp_height <= 0.0
        || crater.scarp_width.is_nan()
        || crater.scarp_width <= 0.0
    {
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

/// Computes the integrand of the axisymmetric volume integral, `r * h(r)`, at an array of radial distances.
///
/// Used to estimate crater and ejecta volumes by quadrature, evaluating [`crater_profile_function`] and
/// [`ejecta_profile_function`] directly from `crater`'s fields.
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

/// Evaluate the cavity volume integrand (`include_crater = true`, `include_ejecta = false`) across a grid of
/// trial `frac_ejrim` values `fracs`, returning a `(fracs.len(), r.len())` array.
pub fn volume_integrand_fracs(
    r: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
    fracs: ArrayView1<'_, f64>,
) -> Array2<f64> {
    volume_integrand_fracs_parts(r, crater, fracs, true, false)
}

/// Evaluate [`volume_integrand`] across a grid of trial `frac_ejrim` values `fracs` for arbitrary
/// `(include_crater, include_ejecta)` flags, returning a `(fracs.len(), r.len())` array.
pub fn volume_integrand_fracs_parts(
    r: ArrayView1<'_, f64>,
    crater: &BasicMoonCrater,
    fracs: ArrayView1<'_, f64>,
    include_crater: bool,
    include_ejecta: bool,
) -> Array2<f64> {
    let mut out = Array2::<f64>::zeros((fracs.len(), r.len()));
    for (mut row, &frac) in out.rows_mut().into_iter().zip(fracs.iter()) {
        let trial = BasicMoonCrater {
            frac_ejrim: frac,
            ..*crater
        };
        let values = volume_integrand(r, &trial, include_crater, include_ejecta);
        row.assign(&values);
    }
    out
}

/// Evaluates the capped interior wall + floor + central-peak elevation `h_wall(r)` inside the rim blend zone.
#[inline]
#[allow(clippy::too_many_arguments)]
pub(crate) fn interior_wall_elevation(
    r: f64,
    radius: f64,
    hf: f64,
    rf: f64,
    wc: f64,
    fb: f64,
    rw: f64,
    hr: f64,
    hc: f64,
    rc: f64,
    ro: f64,
) -> f64 {
    let beta = (1.0 + wc * 9.0).clamp(1.0, 10.0);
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
    let (_, wall_slope_at_rim, _) = wallfunc_derivatives(radius, radius, rf, hr, hf, beta);
    let cap_width = RIM_CAP_WIDTH * rw * wall_slope_at_rim.abs();
    let cap_level = hr + 0.15625 * cap_width;
    interior - smooth_positive_part(interior - cap_level, cap_width)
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
#[allow(clippy::too_many_arguments)]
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
    let he = fe * hr;

    // The rim and ejecta, blended in from the interior across [radius - rw, radius + rw]. Beyond that zone only this term is
    // needed (and the wall formula's exponentials would eventually overflow far from the crater).
    let phi_rim = smootherstep((r - (radius - rw)) / (2.0 * rw));
    let hrim = upliftfunc(r, radius, hr - he, rw) + ejecta_rim_function(r, radius, fe, hr, pej, rw);
    if phi_rim >= 1.0 {
        return hrim;
    }

    let hwall = interior_wall_elevation(r, radius, hf, rf, wc, fb, rw, hr, hc, rc, ro);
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

/// Computes the exterior ejecta blanket thickness at radial distance `r`.
///
/// Smoothly blends the rim-crest ejecta cap `fe * hr` into the power-law falloff outside `radius`,
/// returning `0.0` inside `r <= radius`.
///
/// # Arguments
///
/// * `r` - Radial distance from the crater center (m).
/// * `radius` - Crater rim radius (m).
/// * `fe` - Fraction of rim height composed of ejecta.
/// * `hr` - Total rim-crest height above the reference plane (m).
/// * `ejprofile` - Power-law decay exponent of the exterior ejecta blanket.
/// * `rw` - Radial width of the rim blend zone (m).
///
/// # Returns
///
/// * Ejecta thickness (m) at radial distance `r`.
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

/// Computes the maximum extent of a crater or its ejecta blanket: the radius where the rim (`ejecta == false`) or ejecta
/// (`ejecta == true`) profile falls to `minimum_thickness`.
///
/// The radius is searched for in `[lower_limit, upper_limit]`. If the profile is already below the threshold at the lower limit,
/// the lower limit is returned; if it is still above it at the upper limit, the upper limit is returned. Otherwise the crossing
/// is found with Brent's (1973) bracketed root-finding algorithm ([`crate::rootfind::brentq`]). If the search does not converge,
/// the crater radius is returned.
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
) -> Result<f64> {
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
        BrentqResult::SignError => Err(CratermakerError::InvalidInput(
            "profile minus minimum_thickness does not bracket a root on [lower_limit, upper_limit] (Brent 1973)"
                .into(),
        )),
    }
}

/// Compute the maximum crater or ejecta radial extent (m), including distal secondary-crater ray
/// degradation out to `fe * R` (capped at `upper_limit`) when `ejecta` is `true` and the crater's
/// degradation diffusivity exceeds `5e-6 * min_face_area`.
pub fn rmax_with_degradation(
    crater: &BasicMoonCrater,
    minimum_thickness: f64,
    ejecta: bool,
    lower_limit: f64,
    upper_limit: f64,
    min_face_area: Option<f64>,
    deg_params: &DegradationParams,
) -> Result<f64> {
    let mut r_ext = rmax(crater, minimum_thickness, ejecta, lower_limit, upper_limit)?;
    if ejecta
        && let Some(mfa) = min_face_area
        && mfa > 0.0
        && mfa.is_finite()
    {
        let kd = degradation_function_with_params(crater.diameter, deg_params);
        if kd >= 5e-6 * mfa {
            let r_deg = (deg_params.fe * crater.radius).min(upper_limit);
            if r_deg > r_ext {
                r_ext = r_deg;
            }
        }
    }
    Ok(r_ext)
}

/// Compute `(crater_rmax, ejecta_rmax)` for a slice of craters in one call, parallelizing via Rayon
/// when the batch is large.
pub fn rmax_pair_batch(
    craters: &[BasicMoonCrater],
    minimum_thickness: f64,
    ejecta_truncation: Option<f64>,
    max_surface_distance: f64,
    min_face_area: Option<f64>,
    deg_params: &DegradationParams,
) -> Result<(Array1<f64>, Array1<f64>)> {
    let eval_one = |c: &BasicMoonCrater| -> Result<(f64, f64)> {
        let lower = c.radius * 1.0001;
        let upper = match ejecta_truncation {
            Some(trunc) => trunc * c.radius,
            None => max_surface_distance,
        };
        let cr = rmax(c, minimum_thickness, false, lower, upper)?;
        let er = rmax_with_degradation(
            c,
            minimum_thickness,
            true,
            lower,
            upper,
            min_face_area,
            deg_params,
        )?;
        Ok((cr, er))
    };
    let n = craters.len();
    let pairs: Vec<(f64, f64)> = if n < 32 {
        craters.iter().map(eval_one).collect::<Result<_>>()?
    } else {
        craters
            .par_iter()
            .with_min_len(16)
            .map(eval_one)
            .collect::<Result<_>>()?
    };
    let mut crater_out = Vec::with_capacity(n);
    let mut ejecta_out = Vec::with_capacity(n);
    for (cr, er) in pairs {
        crater_out.push(cr);
        ejecta_out.push(er);
    }
    Ok((Array1::from_vec(crater_out), Array1::from_vec(ejecta_out)))
}
