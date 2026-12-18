//! Native morphometric profile, reference-plane, floor-tilt, central-peak, and uncertainty measurement.
//!
//! Measures all major axisymmetric and 3-D crater morphometric parameters directly from surface
//! topography (either on a pre-extracted [`CountingRegionView`] or in parallel across global surface
//! arrays via [`measure_craters_morphometry_global`]):
//!
//! 1. **Exterior-annulus reference plane with iterative ejecta taring**: Fits a Tukey-biweight plane
//!    $z = a x + b y + c$ on an exterior annulus (default $2.4 R$–$3.0 R$, adapting automatically on
//!    smaller regions) and iteratively subtracts the fitted 1-D model's predicted distal ejecta
//!    thickness so the vertical datum $c$ has zero rim/ejecta offset bias.
//! 2. **Azimuthal rim-outline warping**: Uses [`super::rim::measure_rim_with_outline`] to trace the
//!    smooth Fourier rim outline ($k \le 8$) and warp radial distances by $R_{\text{geom}} / R_{\text{crest}}(\theta)$,
//!    eliminating lobate/polygonal rim-crest smearing while remaining an exact identity on axisymmetric craters.
//! 3. **Area-weighted radial binning & noise-adaptive QR Levenberg-Marquardt**: Bins faces at uniform
//!    radial spacing using area-weighted bin centers $\bar{r}_b$ and elevations $\bar{h}_b$ (avoiding
//!    flat-floor inverse-variance collapse and origin radius bias), and solves for physical parameters
//!    using column-pivoted Householder QR Levenberg-Marquardt with a smooth $C^\infty$ soft-$L_1$ loss
//!    and noise-adaptive regularization ($\gamma \to 0$ on clean synthetic craters, $\gamma \to 1$ on
//!    rough/degraded terrain).
//! 4. **3-D floor tilt, central peaks / peak rings, and correlated-residual uncertainties**: Measures
//!    `floor_tilt` and `floor_tilt_bearing` (with azimuthal-octant jackknife uncertainties) on non-simple
//!    flat floors, distinguishes axisymmetric Gaussian peaks/rings from 3-D massif summits, and propagates
//!    autocorrelation-inflated parameter covariance plus exterior reference-plane datum uncertainty.

use super::rim::{
    RimMeasurement, RimOutline, measure_rim, measure_rim_with_outline, qr_least_squares,
};
use super::{
    BFS_MARKS, CountingRegionView, EXTERIOR_PLANE_OUTER, TAG_EXTENT, fit_tared_exterior_plane,
};
use crate::morphology::basicmoon::{
    BasicMoonCrater, MorphometryOverrides, MorphometrySettings, basicmoon_profile_one,
    sample_basicmoon_morphometry,
};
use crate::morphology::smoothstep;
use crate::scaling::LUNAR_TRANSITION_DIAMETER;
use crate::surface::point_distance_bearing_proj;
use crate::surface::reference::median_in_place as median;
use crate::{CratermakerError, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use std::collections::VecDeque;
use std::f64::consts::TAU;
use std::sync::atomic::AtomicBool;

/// Tukey biweight tuning constant for annulus and flat-floor plane fits.
const BIWEIGHT_C: f64 = 4.685;
/// Maximum IRLS iterations for plane fitting.
const PLANE_MAX_ITER: usize = 20;
/// Smallest outer `fit_range` (in crater radii) at which the vertical datum is fitted with the profile rather than
/// taken from the exterior-annulus plane: the profile must extend well past the rim (here, past the `TAG_EXTENT`
/// ring used for the initial datum estimate) for the crater's own exterior to pin the datum apart from the rim height.
const DATUM_FIT_MIN_RANGE: f64 = 2.0;
/// Number of parameter slots in the profile optimizer.
const N_PARAMS: usize = 15;

const IDX_RADIUS: usize = 0;
const IDX_RIM_HEIGHT: usize = 1;
const IDX_FLOOR_ELEV: usize = 2;
const IDX_FLOOR_RADIUS: usize = 3;
const IDX_RIM_WIDTH: usize = 4;
const IDX_WALL_CURV: usize = 5;
const IDX_FLOOR_BLEND: usize = 6;
const IDX_FRAC_EJRIM: usize = 7;
const IDX_EJPROFILE: usize = 8;
const IDX_PEAK_HEIGHT: usize = 9;
const IDX_PEAK_WIDTH: usize = 10;
const IDX_PEAK_RING_RADIUS: usize = 11;
const IDX_SCARP_RADIUS: usize = 12;
const IDX_SCARP_HEIGHT: usize = 13;
const IDX_SCARP_WIDTH: usize = 14;

const PARAM_NAMES: [&str; N_PARAMS] = [
    "radius",
    "rim_height",
    "floor_elevation",
    "floor_radius",
    "rim_width",
    "wall_curvature",
    "floor_blend",
    "frac_ejrim",
    "ejprofile",
    "peak_height",
    "peak_width",
    "peak_ring_radius",
    "scarp_radius",
    "scarp_height",
    "scarp_width",
];

/// Input crater specification and initial morphometric guess for [`measure_crater_morphometry_region`]
/// and [`measure_craters_morphometry_global`].
#[derive(Clone, Debug)]
pub struct MorphometryCraterInput {
    /// Optional deterministic 64-bit crater identifier for matching `crater_id` surface tags.
    pub id: Option<u64>,
    /// Crater center longitude (degrees).
    pub lon_deg: f64,
    /// Crater center latitude (degrees).
    pub lat_deg: f64,
    /// Optional global face index hint near the crater center (accelerates untagged lookup).
    pub seed_face: Option<usize>,
    /// Morphology regime (`"simple"`, `"transitional"`, `"complex"`, `"peakring"`, `"multiring"`).
    pub morphology_type: String,
    /// Initial morphometric guess (e.g. from the emplaced crater or nominal scaling relations).
    pub initial: BasicMoonCrater,
}

impl MorphometryCraterInput {
    /// Construct an input from `(lon_deg, lat_deg, diameter)` using nominal lunar scaling relations
    /// for the initial guess.
    pub fn from_nominal(
        id: Option<u64>,
        lon_deg: f64,
        lat_deg: f64,
        diameter: f64,
        morphology_type: Option<&str>,
        transition_diameter: f64,
    ) -> Self {
        let inferred_type = match morphology_type {
            Some(s) if !s.is_empty() && s != "unknown" => s.to_string(),
            _ => infer_morphology_type(diameter, transition_diameter).to_string(),
        };
        let settings = MorphometrySettings {
            valid_d_min: 0.0,
            valid_d_max: f64::INFINITY,
            compute_nominal: true,
            conserve_volume: true,
            peak_in_profile: true,
            ejecta_truncation: 20.0,
            transition_diameter,
        };
        let initial = sample_basicmoon_morphometry(
            diameter,
            &inferred_type,
            &settings,
            &MorphometryOverrides::default(),
            0,
        )
        .crater(diameter, &inferred_type);
        Self {
            id,
            lon_deg,
            lat_deg,
            seed_face: None,
            morphology_type: inferred_type,
            initial,
        }
    }
}

/// Infer default morphology regime from diameter and simple-to-complex transition diameter.
pub fn infer_morphology_type(diameter: f64, transition_diameter: f64) -> &'static str {
    let scale = if transition_diameter > 0.0 && transition_diameter.is_finite() {
        LUNAR_TRANSITION_DIAMETER / transition_diameter
    } else {
        1.0
    };
    let d_eq = diameter * scale;
    if d_eq < LUNAR_TRANSITION_DIAMETER {
        "simple"
    } else if d_eq < 28_000.0 {
        "transitional"
    } else if d_eq < 250_000.0 {
        "complex"
    } else if d_eq < 570_000.0 {
        "peakring"
    } else {
        "multiring"
    }
}

/// Configuration options controlling morphometric measurement.
#[derive(Clone, Debug)]
pub struct MorphometryMeasureOptions {
    /// Radial fitting interval `(r_min, r_max)` in multiples of `initial.radius` (default `(0.0, 2.5)`). When
    /// `r_max >= 2`, the vertical datum is fitted together with the profile instead of taken from `plane_annulus`.
    pub fit_range: (f64, f64),
    /// Exterior annulus `(r_inner, r_outer)` in multiples of `initial.radius` for fitting the
    /// background reference plane (default `(2.4, 3.0)`). It sets the plane's tilt; it sets the plane's
    /// elevation only when `fit_range.1 < 2`.
    pub plane_annulus: (f64, f64),
    /// Number of uniform radial bins across `fit_range` (default `200`).
    pub n_radial_bins: usize,
    /// Trace the Fourier rim outline and warp radial distances by `R_geom / R_crest(theta)` (default `true`).
    pub warp_to_rim: bool,
    /// Subtract the fitted model's distal ejecta thickness when refining the exterior reference plane (default `true`).
    /// Used only when `fit_range.1 < 2`; a fitted datum already accounts for it.
    pub tare_ejecta_in_plane: bool,
    /// Restrict interior/rim faces (`r <= 1.5 R`) to faces carrying the crater's `crater_id` tag when present (default `true`).
    pub use_tags: bool,
    /// Skip craters that have zero surviving `crater_id` tags instead of falling back to untagged geometric lookup (default `false`).
    pub require_tags: bool,
    /// Fit `radius` during profile optimization when `fit_vars` is `None` (default `true`).
    pub fit_rim: bool,
    /// Optional explicit list of parameter names to optimize; unlisted parameters remain fixed.
    pub fit_vars: Option<Vec<String>>,
    /// When `true`, run only the fast exterior-plane + rim/floor detector (`tally` path), populating
    /// `diameter`, `radius`, `rim_height`, `floor_elevation`, `depth`, `depth_to_diameter`, and
    /// `reference_plane` while setting unfitted shape parameters and uncertainties to `NaN`.
    pub fast: bool,
}

impl Default for MorphometryMeasureOptions {
    fn default() -> Self {
        Self {
            fit_range: (0.0, 2.5),
            plane_annulus: (2.4, 3.0),
            n_radial_bins: 200,
            warp_to_rim: true,
            tare_ejecta_in_plane: true,
            use_tags: true,
            require_tags: false,
            fit_rim: true,
            fit_vars: None,
            fast: false,
        }
    }
}

impl MorphometryMeasureOptions {
    /// Construct options for the fast rim-and-floor measurement path (`fast = true`).
    pub fn fast() -> Self {
        Self {
            fast: true,
            ..Self::default()
        }
    }
}

/// Complete measured morphometry, 1-sigma uncertainties, reference-plane diagnostics, and radial profiles
/// of a crater evaluated on surface topography.
#[derive(Clone, Debug)]
pub struct MeasuredMorphometry {
    /// Crater identifier, if known.
    pub crater_id: Option<u64>,
    /// Center longitude (degrees).
    pub lon_deg: f64,
    /// Center latitude (degrees).
    pub lat_deg: f64,
    /// Morphology regime label.
    pub morphology_type: String,
    /// Measured rim-crest diameter `2 * radius` (m).
    pub diameter: f64,
    /// 1-sigma uncertainty of `diameter` (m).
    pub diameter_std: f64,
    /// Measured rim-crest radius (m).
    pub radius: f64,
    /// 1-sigma uncertainty of `radius` (m).
    pub radius_std: f64,
    /// Measured rim-crest height above the reference plane (m).
    pub rim_height: f64,
    /// 1-sigma uncertainty of `rim_height` (m).
    pub rim_height_std: f64,
    /// Measured radial width parameter of the rim flank (m).
    pub rim_width: f64,
    /// 1-sigma uncertainty of `rim_width` (m).
    pub rim_width_std: f64,
    /// Measured crater floor elevation relative to the reference plane (m, negative).
    pub floor_elevation: f64,
    /// 1-sigma uncertainty of `floor_elevation` (m).
    pub floor_elevation_std: f64,
    /// Measured flat-floor radius (m).
    pub floor_radius: f64,
    /// 1-sigma uncertainty of `floor_radius` (m).
    pub floor_radius_std: f64,
    /// Measured dimensionless wall curvature parameter in `[0, 1]`.
    pub wall_curvature: f64,
    /// 1-sigma uncertainty of `wall_curvature`.
    pub wall_curvature_std: f64,
    /// Measured dimensionless floor-to-wall fillet blend parameter in `[0, 1]`.
    pub floor_blend: f64,
    /// 1-sigma uncertainty of `floor_blend`.
    pub floor_blend_std: f64,
    /// Measured fraction of rim-crest height composed of ejecta in `[0, 1]`.
    pub frac_ejrim: f64,
    /// 1-sigma uncertainty of `frac_ejrim`.
    pub frac_ejrim_std: f64,
    /// Measured exterior ejecta thickness power-law exponent (negative).
    pub ejprofile: f64,
    /// 1-sigma uncertainty of `ejprofile`.
    pub ejprofile_std: f64,
    /// Measured rim-to-floor total depth `rim_height - floor_elevation` (m).
    pub depth: f64,
    /// 1-sigma uncertainty of `depth` (m; reference-plane vertical offset cancels).
    pub depth_std: f64,
    /// Measured rim-to-floor depth-to-diameter ratio `depth / diameter`.
    pub depth_to_diameter: f64,
    /// 1-sigma uncertainty of `depth_to_diameter`.
    pub depth_to_diameter_std: f64,
    /// Measured height of the central peak or peak ring above the floor (m).
    pub peak_height: f64,
    /// 1-sigma uncertainty of `peak_height` (m).
    pub peak_height_std: f64,
    /// Measured Gaussian radial width of the central peak or peak ring (m).
    pub peak_width: f64,
    /// 1-sigma uncertainty of `peak_width` (m).
    pub peak_width_std: f64,
    /// Measured radial offset of the peak-ring crest from the crater center (m; `0` for central peaks).
    pub peak_ring_radius: f64,
    /// 1-sigma uncertainty of `peak_ring_radius` (m).
    pub peak_ring_radius_std: f64,
    /// Measured tilt of the crater floor from horizontal (degrees).
    pub floor_tilt: f64,
    /// 1-sigma uncertainty of `floor_tilt` (degrees).
    pub floor_tilt_std: f64,
    /// Measured azimuth towards which the tilted crater floor descends (degrees clockwise from north).
    pub floor_tilt_bearing: f64,
    /// 1-sigma uncertainty of `floor_tilt_bearing` (degrees).
    pub floor_tilt_bearing_std: f64,
    /// Measured radius of the multiring basin scarp crest (m; `0` for no scarp).
    pub scarp_radius: f64,
    /// 1-sigma uncertainty of `scarp_radius` (m).
    pub scarp_radius_std: f64,
    /// Measured height of the multiring basin scarp crest above the rest of the profile (m).
    pub scarp_height: f64,
    /// 1-sigma uncertainty of `scarp_height` (m).
    pub scarp_height_std: f64,
    /// Measured width of the inward-facing multiring basin scarp face (m).
    pub scarp_width: f64,
    /// 1-sigma uncertainty of `scarp_width` (m).
    pub scarp_width_std: f64,
    /// Root-mean-square residual between `binned_elevation` and `fitted_profile` (m).
    pub rms_misfit: f64,
    /// Relative root-mean-square residual `rms_misfit / depth`.
    pub rms_misfit_rel: f64,
    /// Fitted exterior background reference plane `(dz/dx_east, dz/dy_north, z_center_m)`.
    pub reference_plane: (f64, f64, f64),
    /// Robust residual scatter (`1.4826 * MAD`) of the exterior reference-plane annulus (m).
    pub plane_rms: f64,
    /// Total number of surface faces used in the measurement region.
    pub n_faces: usize,
    /// Number of faces carrying the crater's `crater_id` tag (`0` when untagged).
    pub n_tagged_faces: usize,
    /// Whether the nonlinear profile solver satisfied step/gradient convergence criteria.
    pub converged: bool,
    /// Area-weighted radial bin centers (m).
    pub radial_bins: Array1<f64>,
    /// Area-weighted desloped mean elevations in each radial bin (m).
    pub binned_elevation: Array1<f64>,
    /// Area-weighted azimuthal elevation standard deviations in each radial bin (m).
    pub binned_std: Array1<f64>,
    /// Best-fit 1-D axisymmetric crater + ejecta profile evaluated at `radial_bins` (m).
    pub fitted_profile: Array1<f64>,
}

impl MeasuredMorphometry {
    /// Build a [`MeasuredMorphometry`] from a fast rim-and-floor measurement (`fast = true`),
    /// setting unfitted profile-shape parameters, uncertainties, and misfit scalars to `NaN`
    /// and radial profile arrays to empty `Array1`s.
    pub fn from_fast(
        input: &MorphometryCraterInput,
        rim: RimMeasurement,
        reference_plane: (f64, f64, f64),
        n_faces: usize,
        n_tagged_faces: usize,
    ) -> Self {
        let diameter = 2.0 * rim.radius;
        let depth = (rim.rim_height - rim.floor_elevation).max(0.0);
        let depth_to_diameter = if diameter.is_finite() && diameter > 0.0 {
            depth / diameter
        } else {
            0.0
        };
        Self {
            crater_id: input.id,
            lon_deg: input.lon_deg,
            lat_deg: input.lat_deg,
            morphology_type: input.morphology_type.clone(),
            diameter,
            diameter_std: f64::NAN,
            radius: rim.radius,
            radius_std: f64::NAN,
            rim_height: rim.rim_height,
            rim_height_std: f64::NAN,
            rim_width: f64::NAN,
            rim_width_std: f64::NAN,
            floor_elevation: rim.floor_elevation,
            floor_elevation_std: f64::NAN,
            floor_radius: f64::NAN,
            floor_radius_std: f64::NAN,
            wall_curvature: f64::NAN,
            wall_curvature_std: f64::NAN,
            floor_blend: f64::NAN,
            floor_blend_std: f64::NAN,
            frac_ejrim: f64::NAN,
            frac_ejrim_std: f64::NAN,
            ejprofile: f64::NAN,
            ejprofile_std: f64::NAN,
            depth,
            depth_std: f64::NAN,
            depth_to_diameter,
            depth_to_diameter_std: f64::NAN,
            peak_height: f64::NAN,
            peak_height_std: f64::NAN,
            peak_width: f64::NAN,
            peak_width_std: f64::NAN,
            peak_ring_radius: f64::NAN,
            peak_ring_radius_std: f64::NAN,
            floor_tilt: f64::NAN,
            floor_tilt_std: f64::NAN,
            floor_tilt_bearing: f64::NAN,
            floor_tilt_bearing_std: f64::NAN,
            scarp_radius: f64::NAN,
            scarp_radius_std: f64::NAN,
            scarp_height: f64::NAN,
            scarp_height_std: f64::NAN,
            scarp_width: f64::NAN,
            scarp_width_std: f64::NAN,
            rms_misfit: f64::NAN,
            rms_misfit_rel: f64::NAN,
            reference_plane,
            plane_rms: f64::NAN,
            n_faces,
            n_tagged_faces,
            converged: true,
            radial_bins: Array1::zeros(0),
            binned_elevation: Array1::zeros(0),
            binned_std: Array1::zeros(0),
            fitted_profile: Array1::zeros(0),
        }
    }

    /// Convert the measured parameters back into a [`BasicMoonCrater`] struct.
    pub fn to_basicmoon_crater(&self, template: Option<&BasicMoonCrater>) -> BasicMoonCrater {
        let level_floor = self.morphology_type != "simple";
        BasicMoonCrater {
            diameter: self.diameter,
            radius: self.radius,
            transient_radius: template.and_then(|t| t.transient_radius),
            floor_elevation: self.floor_elevation,
            floor_radius: self.floor_radius,
            wall_curvature: self.wall_curvature,
            floor_blend: self.floor_blend,
            rim_width: self.rim_width,
            rim_height: self.rim_height,
            frac_ejrim: self.frac_ejrim,
            ejprofile: self.ejprofile,
            peak_height: self.peak_height,
            peak_width: self.peak_width,
            peak_ring_radius: self.peak_ring_radius,
            peak_center_distance: template.map_or(0.0, |t| t.peak_center_distance),
            peak_center_bearing: template.map_or(0.0, |t| t.peak_center_bearing),
            peak_elongation: template.map_or(1.0, |t| t.peak_elongation),
            peak_elongation_bearing: template.map_or(0.0, |t| t.peak_elongation_bearing),
            peak_seed: template.map_or(0, |t| t.peak_seed),
            floor_tilt: self.floor_tilt,
            floor_tilt_bearing: self.floor_tilt_bearing,
            level_floor,
            scarp_radius: self.scarp_radius,
            scarp_height: self.scarp_height,
            scarp_width: self.scarp_width,
        }
    }
}

/// Fast rim-and-floor measurement (`options.fast == true`) on gathered local slices.
#[allow(clippy::too_many_arguments)]
fn measure_crater_fast_from_slices(
    input: &MorphometryCraterInput,
    px: &[f64],
    py: &[f64],
    z_raw: &[f64],
    area: &[f64],
    dist: &[f64],
    bearing_rad: &[f64],
    interior_valid: &[bool],
    pre_desloped: Option<&[f64]>,
    has_xy_projection: bool,
    n_tagged_faces: usize,
    fallback_pix: f64,
) -> Result<MeasuredMorphometry> {
    let n_faces = z_raw.len();
    let r_init = input.initial.radius;
    if !(r_init > 0.0 && r_init.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "initial crater radius must be positive and finite".into(),
        ));
    }
    let r_cut = TAG_EXTENT * r_init;

    let (plane, computed_desloped): ((f64, f64, f64), Option<Vec<f64>>) =
        if pre_desloped.is_some() || !has_xy_projection {
            ((0.0, 0.0, 0.0), None)
        } else {
            let mut ext_pts = Vec::new();
            let mut int_pts = Vec::new();
            for i in 0..n_faces {
                if !z_raw[i].is_finite() {
                    continue;
                }
                let item = (px[i], py[i], z_raw[i], dist[i]);
                if dist[i] >= r_cut {
                    ext_pts.push(item);
                } else {
                    int_pts.push(item);
                }
            }
            match fit_tared_exterior_plane(&ext_pts, &int_pts, r_init) {
                Some((a, b, c)) => (
                    (a, b, c),
                    Some(
                        (0..n_faces)
                            .map(|i| z_raw[i] - (a * px[i] + b * py[i] + c))
                            .collect(),
                    ),
                ),
                None => ((0.0, 0.0, 0.0), None),
            }
        };

    let mut z_rim = Vec::new();
    let mut d_rim = Vec::new();
    let mut b_rim = Vec::new();
    let mut area_sum = 0.0;
    let mut area_cnt = 0usize;
    for i in 0..n_faces {
        if !interior_valid[i] || dist[i] > r_cut {
            continue;
        }
        let z_val = match (pre_desloped, &computed_desloped) {
            (Some(ds), _) => ds[i],
            (None, Some(ds)) => ds[i],
            (None, None) => z_raw[i],
        };
        if !z_val.is_finite() {
            continue;
        }
        z_rim.push(z_val);
        d_rim.push(dist[i]);
        b_rim.push(bearing_rad[i]);
        if area[i] > 0.0 && area[i].is_finite() {
            area_sum += area[i];
            area_cnt += 1;
        }
    }
    let pix = if area_cnt > 0 {
        (area_sum / area_cnt as f64).sqrt()
    } else {
        fallback_pix
    };
    let is_multiring = input.morphology_type == "multiring";
    match measure_rim(&z_rim, &d_rim, &b_rim, pix, r_init, is_multiring) {
        Ok(rim) => Ok(MeasuredMorphometry::from_fast(
            input,
            rim,
            plane,
            n_faces,
            n_tagged_faces,
        )),
        Err(_) if n_faces >= 4 && pix.is_finite() && pix > 0.0 => {
            let mut m = MeasuredMorphometry::from_fast(
                input,
                RimMeasurement {
                    radius: r_init,
                    rim_height: 0.0,
                    floor_elevation: 0.0,
                },
                plane,
                n_faces,
                n_tagged_faces,
            );
            m.converged = false;
            Ok(m)
        }
        Err(e) => Err(e),
    }
}

#[inline]
fn sigmoid(u: f64) -> f64 {
    if u >= 0.0 {
        let e = (-u).exp();
        1.0 / (1.0 + e)
    } else {
        let e = u.exp();
        e / (1.0 + e)
    }
}

#[inline]
fn inv_sigmoid(p: f64) -> f64 {
    let q = p.clamp(1e-6, 1.0 - 1e-6);
    (q / (1.0 - q)).ln()
}

#[inline]
fn to_bounded(u: f64, lo: f64, hi: f64) -> f64 {
    lo + (hi - lo) * sigmoid(u)
}

#[inline]
fn from_bounded(x: f64, lo: f64, hi: f64) -> f64 {
    inv_sigmoid((x - lo) / (hi - lo))
}

/// Smooth $C^\infty$ soft-$L_1$ residual transform $\tilde{r}(d) = \frac{\sqrt{2}\,d}{\sqrt{\sqrt{1 + (d/c)^2} + 1}}$
/// satisfying $\frac{1}{2}\tilde{r}(d)^2 = c^2 (\sqrt{1 + (d/c)^2} - 1)$ with zero branching at $d = 0$.
#[inline]
fn soft_l1_residual(diff: f64, scale: f64) -> f64 {
    let t = diff / scale;
    let denom = ((1.0 + t * t).sqrt() + 1.0).sqrt();
    std::f64::consts::SQRT_2 * diff / denom
}

/// Anchors and bounds mapping unconstrained optimizer coordinates `u` to physical [`BasicMoonCrater`] parameters.
#[derive(Clone, Copy, Debug)]
struct ParamTransform {
    r_anchor: f64,
    relief_anchor: f64,
    hr_anchor: f64,
    fd_anchor: f64,
}

impl ParamTransform {
    fn new(r_anchor: f64, hr_anchor: f64, fd_anchor: f64) -> Self {
        let r_a = r_anchor.max(1e-3);
        let hr_a = hr_anchor.max(1e-4 * r_a);
        let fd_a = fd_anchor.max(1e-4 * r_a);
        let relief_a = (hr_a + fd_a).max(1e-3 * r_a);
        Self {
            r_anchor: r_a,
            relief_anchor: relief_a,
            hr_anchor: hr_a,
            fd_anchor: fd_a,
        }
    }

    fn crater_to_u(&self, c: &BasicMoonCrater) -> [f64; N_PARAMS] {
        let r = c.radius.max(1e-6);
        [
            from_bounded(r / self.r_anchor, 0.40, 2.20),
            (c.rim_height.max(1e-6 * self.relief_anchor) / self.hr_anchor)
                .ln()
                .clamp(-7.5, 3.0),
            ((-c.floor_elevation).max(1e-6 * self.relief_anchor) / self.fd_anchor)
                .ln()
                .clamp(-7.5, 3.0),
            from_bounded((c.floor_radius / r).clamp(0.006, 0.879), 0.005, 0.880),
            from_bounded((c.rim_width / r).clamp(0.011, 0.849), 0.010, 0.850),
            from_bounded(c.wall_curvature.clamp(0.002, 0.998), 0.001, 0.999),
            from_bounded(c.floor_blend.clamp(0.002, 0.998), 0.001, 0.999),
            from_bounded(c.frac_ejrim.clamp(0.006, 0.994), 0.005, 0.995),
            from_bounded(c.ejprofile.clamp(-5.99, -1.51), -6.0, -1.5),
            from_bounded(
                (c.peak_height / self.relief_anchor).clamp(1e-5, 1.499),
                0.0,
                1.5,
            ),
            from_bounded((c.peak_width / r).clamp(0.013, 0.399), 0.012, 0.400),
            from_bounded((c.peak_ring_radius / r).clamp(0.001, 0.649), 0.0, 0.650),
            from_bounded((c.scarp_radius / r).clamp(0.451, 0.879), 0.450, 0.880),
            from_bounded(
                (c.scarp_height / self.relief_anchor).clamp(1e-5, 0.999),
                0.0,
                1.0,
            ),
            from_bounded((c.scarp_width / r).clamp(0.016, 0.249), 0.015, 0.250),
        ]
    }

    fn u_to_crater(
        &self,
        u: &[f64; N_PARAMS],
        pinned: &BasicMoonCrater,
        active_mask: &[bool; N_PARAMS],
        peak_enabled: bool,
        peak_ring_enabled: bool,
        scarp_enabled: bool,
    ) -> BasicMoonCrater {
        let radius = if active_mask[IDX_RADIUS] {
            self.r_anchor * to_bounded(u[IDX_RADIUS], 0.40, 2.20)
        } else {
            pinned.radius.max(1e-6)
        };
        let rim_height = if active_mask[IDX_RIM_HEIGHT] {
            self.hr_anchor * u[IDX_RIM_HEIGHT].clamp(-8.0, 3.5).exp()
        } else {
            pinned.rim_height.max(0.0)
        };
        let floor_elevation = if active_mask[IDX_FLOOR_ELEV] {
            -(self.fd_anchor * u[IDX_FLOOR_ELEV].clamp(-8.0, 3.5).exp())
        } else {
            pinned.floor_elevation.min(-1e-8)
        };
        let floor_radius = if active_mask[IDX_FLOOR_RADIUS] {
            radius * to_bounded(u[IDX_FLOOR_RADIUS], 0.005, 0.880)
        } else {
            pinned.floor_radius.clamp(0.005 * radius, 0.880 * radius)
        };
        let rim_width = if active_mask[IDX_RIM_WIDTH] {
            radius * to_bounded(u[IDX_RIM_WIDTH], 0.010, 0.850)
        } else {
            pinned.rim_width.clamp(0.010 * radius, 0.850 * radius)
        };
        let wall_curvature = if active_mask[IDX_WALL_CURV] {
            to_bounded(u[IDX_WALL_CURV], 0.001, 0.999)
        } else {
            pinned.wall_curvature.clamp(0.0, 1.0)
        };
        let floor_blend = if active_mask[IDX_FLOOR_BLEND] {
            to_bounded(u[IDX_FLOOR_BLEND], 0.001, 0.999)
        } else {
            pinned.floor_blend.clamp(0.0, 1.0)
        };
        let frac_ejrim = if active_mask[IDX_FRAC_EJRIM] {
            to_bounded(u[IDX_FRAC_EJRIM], 0.005, 0.995)
        } else {
            pinned.frac_ejrim.clamp(0.0, 1.0)
        };
        let ejprofile = if active_mask[IDX_EJPROFILE] {
            to_bounded(u[IDX_EJPROFILE], -6.0, -1.5)
        } else {
            pinned.ejprofile.clamp(-6.0, -0.25)
        };

        let (peak_height, peak_width, peak_ring_radius) = if peak_enabled {
            let ph = if active_mask[IDX_PEAK_HEIGHT] {
                self.relief_anchor * to_bounded(u[IDX_PEAK_HEIGHT], 0.0, 1.5)
            } else {
                pinned.peak_height.max(0.0)
            };
            let pw = if active_mask[IDX_PEAK_WIDTH] {
                radius * to_bounded(u[IDX_PEAK_WIDTH], 0.012, 0.400)
            } else {
                pinned.peak_width.clamp(0.012 * radius, 0.400 * radius)
            };
            let pr = if peak_ring_enabled {
                if active_mask[IDX_PEAK_RING_RADIUS] {
                    radius * to_bounded(u[IDX_PEAK_RING_RADIUS], 0.0, 0.650)
                } else {
                    pinned.peak_ring_radius.clamp(0.0, 0.650 * radius)
                }
            } else {
                0.0
            };
            (ph, pw, pr)
        } else {
            (0.0, 0.0, 0.0)
        };

        let (scarp_radius, scarp_height, scarp_width) = if scarp_enabled {
            let sr = if active_mask[IDX_SCARP_RADIUS] {
                radius * to_bounded(u[IDX_SCARP_RADIUS], 0.450, 0.880)
            } else {
                pinned.scarp_radius.clamp(0.450 * radius, 0.880 * radius)
            };
            let sh = if active_mask[IDX_SCARP_HEIGHT] {
                self.relief_anchor * to_bounded(u[IDX_SCARP_HEIGHT], 0.0, 1.0)
            } else {
                pinned.scarp_height.max(0.0)
            };
            let sw = if active_mask[IDX_SCARP_WIDTH] {
                radius * to_bounded(u[IDX_SCARP_WIDTH], 0.015, 0.250)
            } else {
                pinned.scarp_width.clamp(0.015 * radius, 0.250 * radius)
            };
            (sr, sh, sw)
        } else {
            (0.0, 0.0, 0.0)
        };

        BasicMoonCrater {
            diameter: 2.0 * radius,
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
            scarp_radius,
            scarp_height,
            scarp_width,
            ..*pinned
        }
    }
}

/// Prior standard deviations in unconstrained `u` space (used when terrain/azimuthal noise `gamma > 0`).
const PRIOR_SIGMA_U: [f64; N_PARAMS] = [
    0.80, // radius
    1.20, // rim_height
    1.20, // floor_elevation
    1.40, // floor_radius
    1.40, // rim_width
    1.60, // wall_curvature
    1.60, // floor_blend
    1.10, // frac_ejrim
    1.00, // ejprofile
    1.50, // peak_height
    1.20, // peak_width
    1.00, // peak_ring_radius
    0.80, // scarp_radius
    1.20, // scarp_height
    1.00, // scarp_width
];

fn get_physical_param(c: &BasicMoonCrater, idx: usize) -> f64 {
    match idx {
        IDX_RADIUS => c.radius,
        IDX_RIM_HEIGHT => c.rim_height,
        IDX_FLOOR_ELEV => c.floor_elevation,
        IDX_FLOOR_RADIUS => c.floor_radius,
        IDX_RIM_WIDTH => c.rim_width,
        IDX_WALL_CURV => c.wall_curvature,
        IDX_FLOOR_BLEND => c.floor_blend,
        IDX_FRAC_EJRIM => c.frac_ejrim,
        IDX_EJPROFILE => c.ejprofile,
        IDX_PEAK_HEIGHT => c.peak_height,
        IDX_PEAK_WIDTH => c.peak_width,
        IDX_PEAK_RING_RADIUS => c.peak_ring_radius,
        IDX_SCARP_RADIUS => c.scarp_radius,
        IDX_SCARP_HEIGHT => c.scarp_height,
        IDX_SCARP_WIDTH => c.scarp_width,
        _ => 0.0,
    }
}

fn set_physical_param(c: &mut BasicMoonCrater, idx: usize, val: f64) {
    match idx {
        IDX_RADIUS => {
            let r = val.max(1e-6);
            c.radius = r;
            c.diameter = 2.0 * r;
            c.floor_radius = c.floor_radius.min(0.92 * r);
        }
        IDX_RIM_HEIGHT => c.rim_height = val.max(0.0),
        IDX_FLOOR_ELEV => c.floor_elevation = val.min(-1e-8),
        IDX_FLOOR_RADIUS => c.floor_radius = val.clamp(1e-4 * c.radius, 0.92 * c.radius),
        IDX_RIM_WIDTH => c.rim_width = val.max(1e-3 * c.radius),
        IDX_WALL_CURV => c.wall_curvature = val.clamp(0.0, 1.0),
        IDX_FLOOR_BLEND => c.floor_blend = val.clamp(0.0, 1.0),
        IDX_FRAC_EJRIM => c.frac_ejrim = val.clamp(0.0, 1.0),
        IDX_EJPROFILE => c.ejprofile = val.clamp(-6.0, -0.25),
        IDX_PEAK_HEIGHT => c.peak_height = val.max(0.0),
        IDX_PEAK_WIDTH => c.peak_width = val.max(0.0),
        IDX_PEAK_RING_RADIUS => c.peak_ring_radius = val.max(0.0),
        IDX_SCARP_RADIUS => c.scarp_radius = val.max(0.0),
        IDX_SCARP_HEIGHT => c.scarp_height = val.max(0.0),
        IDX_SCARP_WIDTH => c.scarp_width = val.max(0.0),
        _ => {}
    }
}

fn physical_scale(c: &BasicMoonCrater, idx: usize, relief: f64) -> f64 {
    let r = c.radius.max(1.0);
    let rel = relief.max(1e-3 * r);
    match idx {
        IDX_RADIUS | IDX_FLOOR_RADIUS | IDX_RIM_WIDTH | IDX_PEAK_WIDTH | IDX_PEAK_RING_RADIUS
        | IDX_SCARP_RADIUS | IDX_SCARP_WIDTH => r,
        IDX_RIM_HEIGHT | IDX_FLOOR_ELEV | IDX_PEAK_HEIGHT | IDX_SCARP_HEIGHT => rel,
        IDX_WALL_CURV | IDX_FLOOR_BLEND | IDX_FRAC_EJRIM | IDX_EJPROFILE => 1.0,
        _ => 1.0,
    }
}

/// Solve centered weighted least-squares plane `z = a*x + b*y + c`.
fn weighted_plane_fit(x: &[f64], y: &[f64], z: &[f64], w: &[f64]) -> Option<(f64, f64, f64)> {
    let (mut sw, mut xm, mut ym, mut zm) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..z.len() {
        sw += w[i];
        xm += w[i] * x[i];
        ym += w[i] * y[i];
        zm += w[i] * z[i];
    }
    if !(sw > 0.0 && sw.is_finite()) {
        return None;
    }
    xm /= sw;
    ym /= sw;
    zm /= sw;
    let (mut sxx, mut sxy, mut syy, mut sxz, mut syz) = (0.0, 0.0, 0.0, 0.0, 0.0);
    for i in 0..z.len() {
        let dx = x[i] - xm;
        let dy = y[i] - ym;
        let dz = z[i] - zm;
        sxx += w[i] * dx * dx;
        sxy += w[i] * dx * dy;
        syy += w[i] * dy * dy;
        sxz += w[i] * dx * dz;
        syz += w[i] * dy * dz;
    }
    let trace = sxx + syy;
    let (a, b) = if trace <= 0.0 {
        (0.0, 0.0)
    } else {
        let det = sxx * syy - sxy * sxy;
        if det > 1e-12 * trace * trace {
            ((sxz * syy - syz * sxy) / det, (syz * sxx - sxz * sxy) / det)
        } else {
            let (vx, vy) = if sxx >= syy { (sxx, sxy) } else { (sxy, syy) };
            let norm = vx.hypot(vy);
            if norm > 0.0 {
                let (ux, uy) = (vx / norm, vy / norm);
                let s = (ux * sxz + uy * syz) / trace;
                (s * ux, s * uy)
            } else {
                (0.0, 0.0)
            }
        }
    };
    Some((a, b, zm - a * xm - b * ym))
}

/// Fit a robust Tukey-biweight plane `z = a*x + b*y + c` to `(x, y, z)` with initial weights `w_base`,
/// returning `(a, b, c, robust_sigma)`.
fn fit_biweight_plane(
    x: &[f64],
    y: &[f64],
    z: &[f64],
    w_base: &[f64],
    span_scale: f64,
) -> Option<(f64, f64, f64, f64)> {
    if z.len() < 5 {
        return None;
    }
    let mut w: Vec<f64> = w_base.to_vec();
    let mut plane = weighted_plane_fit(x, y, z, &w)?;
    let mut res = vec![0.0; z.len()];
    let mut work = vec![0.0; z.len()];
    let mut robust_sigma = 0.0;
    for _ in 0..PLANE_MAX_ITER {
        let (a, b, c) = plane;
        for i in 0..z.len() {
            res[i] = z[i] - (a * x[i] + b * y[i] + c);
        }
        work.copy_from_slice(&res);
        let med = median(&mut work);
        for (wv, &rv) in work.iter_mut().zip(&res) {
            *wv = (rv - med).abs();
        }
        let s = 1.4826 * median(&mut work);
        robust_sigma = s;
        if !(s > 0.0 && s.is_finite()) {
            break;
        }
        let cut = BIWEIGHT_C * s;
        for i in 0..z.len() {
            let u = (res[i] - med) / cut;
            w[i] = if u.abs() < 1.0 {
                w_base[i] * (1.0 - u * u).powi(2)
            } else {
                0.0
            };
        }
        let Some(next) = weighted_plane_fit(x, y, z, &w) else {
            break;
        };
        let change =
            (next.0 - a).abs() * span_scale + (next.1 - b).abs() * span_scale + (next.2 - c).abs();
        plane = next;
        if change <= 1e-6 * s {
            break;
        }
    }
    Some((plane.0, plane.1, plane.2, robust_sigma))
}

struct ExteriorPlaneFit {
    plane: (f64, f64, f64),
    rms: f64,
    n_sectors: usize,
    quad_nodes: Vec<(f64, f64)>,
}

/// Fit the exterior reference plane on `[r_lo, r_hi]` (adapting gracefully if the region is smaller),
/// optionally subtracting `tare_fn(i)` from each annulus face's elevation.
#[allow(clippy::too_many_arguments)]
fn fit_exterior_reference_plane(
    px: &[f64],
    py: &[f64],
    z_raw: &[f64],
    area: &[f64],
    dist: &[f64],
    r_warp: &[f64],
    bearing_rad: &[f64],
    r_ref: f64,
    annulus: (f64, f64),
    mut tare_fn: impl FnMut(usize) -> f64,
) -> ExteriorPlaneFit {
    let r_max_avail = dist
        .iter()
        .copied()
        .filter(|d| d.is_finite())
        .fold(0.0_f64, f64::max);

    let (target_lo, target_hi) = (annulus.0 * r_ref, annulus.1 * r_ref);
    let mut candidates: Vec<usize> = (0..z_raw.len())
        .filter(|&i| z_raw[i].is_finite() && dist[i] >= target_lo && dist[i] <= target_hi)
        .collect();
    let mut used_lo = target_lo;
    let mut used_hi = target_hi;

    if candidates.len() < 12 && r_max_avail > 1.05 * r_ref {
        let adapt_lo = (0.78 * r_max_avail)
            .max(1.20 * r_ref)
            .min(0.95 * r_max_avail);
        let adapted: Vec<usize> = (0..z_raw.len())
            .filter(|&i| z_raw[i].is_finite() && dist[i] >= adapt_lo && dist[i] <= r_max_avail)
            .collect();
        if adapted.len() >= candidates.len() {
            candidates = adapted;
            used_lo = adapt_lo;
            used_hi = r_max_avail;
        }
    }

    if candidates.len() < 5 {
        return ExteriorPlaneFit {
            plane: (0.0, 0.0, 0.0),
            rms: 0.0,
            n_sectors: 1,
            quad_nodes: Vec::new(),
        };
    }

    let mut sector_mask = [false; 12];
    let mut xs = Vec::with_capacity(candidates.len());
    let mut ys = Vec::with_capacity(candidates.len());
    let mut zs = Vec::with_capacity(candidates.len());
    let mut ws = Vec::with_capacity(candidates.len());
    for &i in &candidates {
        xs.push(px[i]);
        ys.push(py[i]);
        zs.push(z_raw[i] - tare_fn(i));
        ws.push(area[i].max(1e-12));
        let sec = ((bearing_rad[i].rem_euclid(TAU) / TAU * 12.0) as usize).min(11);
        sector_mask[sec] = true;
    }
    let n_sectors = sector_mask.iter().filter(|&&b| b).count().max(1);

    // Build 8-bin area-weighted radial quadrature nodes `(r_mean, weight_fraction)` over the annulus
    // so `solve_lm` can account for residual distal ejecta in `c_raw` simultaneously during optimization.
    let mut quad_nodes = Vec::new();
    if used_lo >= 1.15 * r_ref && used_hi > used_lo {
        let n_q = 8usize;
        let dq = (used_hi - used_lo) / n_q as f64;
        let mut q_w = [0.0_f64; 8];
        let mut q_rw = [0.0_f64; 8];
        let mut total_w = 0.0;
        for &i in &candidates {
            let rw = r_warp[i];
            if rw.is_finite() && rw > 0.0 {
                let b = (((dist[i] - used_lo) / dq).floor() as usize).min(n_q - 1);
                let w = area[i].max(1e-12);
                q_w[b] += w;
                q_rw[b] += w * rw;
                total_w += w;
            }
        }
        if total_w > 0.0 {
            for b in 0..n_q {
                if q_w[b] > 0.0 {
                    quad_nodes.push((q_rw[b] / q_w[b], q_w[b] / total_w));
                }
            }
        }
    }

    let span = r_max_avail.max(r_ref);
    match fit_biweight_plane(&xs, &ys, &zs, &ws, span) {
        Some((a, b, c, rms)) => ExteriorPlaneFit {
            plane: (a, b, c),
            rms,
            n_sectors,
            quad_nodes,
        },
        None => ExteriorPlaneFit {
            plane: (0.0, 0.0, 0.0),
            rms: 0.0,
            n_sectors,
            quad_nodes,
        },
    }
}

/// Compute desloped per-face elevations relative to exterior reference plane `(a, b, c)` and optional
/// non-simple interior floor gradient `(gx, gy)`.
fn compute_desloped_elevations(
    px: &[f64],
    py: &[f64],
    z_raw: &[f64],
    dist: &[f64],
    plane: (f64, f64, f64),
    floor_grad: Option<(f64, f64, f64, f64)>,
) -> Vec<f64> {
    let (a, b, c) = plane;
    match floor_grad {
        None => (0..z_raw.len())
            .map(|i| z_raw[i] - (a * px[i] + b * py[i] + c))
            .collect(),
        Some((gx, gy, floor_radius, radius)) => {
            let blend_start = floor_radius.clamp(0.0, radius).max(0.85 * radius);
            (0..z_raw.len())
                .map(|i| {
                    let plane_z = a * px[i] + b * py[i] + c;
                    if dist[i] > radius {
                        z_raw[i] - plane_z
                    } else {
                        let base_z = c + gx * px[i] + gy * py[i];
                        let w = if radius > blend_start {
                            smoothstep((dist[i] - blend_start) / (radius - blend_start))
                        } else {
                            1.0
                        };
                        z_raw[i] - (base_z + w * (plane_z - base_z))
                    }
                })
                .collect()
        }
    }
}

/// Move the vertical datum up by `datum`: raise the reference plane and lower the desloped elevations and
/// binned profile by the same amount. Binning commutes with a constant shift, so this matches re-binning.
fn shift_datum(
    datum: f64,
    plane: &mut (f64, f64, f64),
    z_desloped: &mut [f64],
    binned: &mut BinnedProfile,
) {
    if datum == 0.0 {
        return;
    }
    plane.2 += datum;
    for z in z_desloped.iter_mut() {
        *z -= datum;
    }
    for h in &mut binned.h {
        *h -= datum;
    }
}

/// Area-weighted radial binning with distal catastrophic-pit protection.
struct BinnedProfile {
    r: Vec<f64>,
    h: Vec<f64>,
    std: Vec<f64>,
    noise_scale: f64,
}

#[allow(clippy::too_many_arguments)]
fn bin_radial_profile(
    r_warp: &[f64],
    z_desloped: &[f64],
    area: &[f64],
    valid: &[bool],
    r_min: f64,
    r_max: f64,
    n_bins: usize,
    r_tag_limit: f64,
    relief_est: f64,
) -> Result<BinnedProfile> {
    let n_b = n_bins.max(16);
    if !(r_max > r_min && r_min >= 0.0 && r_max.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "invalid radial fit_range".into(),
        ));
    }
    let dr = (r_max - r_min) / n_b as f64;
    let mut buckets: Vec<Vec<usize>> = vec![Vec::new(); n_b];
    for i in 0..z_desloped.len() {
        if !valid[i] || !z_desloped[i].is_finite() || !r_warp[i].is_finite() {
            continue;
        }
        if r_warp[i] < r_min || r_warp[i] > r_max {
            continue;
        }
        let b = (((r_warp[i] - r_min) / dr).floor() as usize).min(n_b - 1);
        buckets[b].push(i);
    }

    let mut r_out = Vec::with_capacity(n_b);
    let mut h_out = Vec::with_capacity(n_b);
    let mut std_out = Vec::with_capacity(n_b);
    let mut low_slope_ses = Vec::new();
    let mut scratch = Vec::new();

    for idx_list in &buckets {
        if idx_list.is_empty() {
            continue;
        }
        // Reject >4.5-sigma catastrophic pits/rims from smaller superposed craters at any radius
        // while keeping normal azimuthal ray/terrace/texture fluctuations untouched.
        let _ = r_tag_limit;
        let (med_b, cut) = if idx_list.len() >= 8 {
            scratch.clear();
            scratch.extend(idx_list.iter().map(|&i| z_desloped[i]));
            let m = median(&mut scratch);
            for v in &mut scratch {
                *v = (*v - m).abs();
            }
            let s = 1.4826 * median(&mut scratch);
            (m, (4.5 * s).max(0.06 * relief_est))
        } else {
            (0.0, f64::INFINITY)
        };

        let (mut sw, mut sr, mut sh) = (0.0, 0.0, 0.0);
        let mut n_kept = 0usize;
        for &i in idx_list {
            if (z_desloped[i] - med_b).abs() > cut {
                continue;
            }
            let w = area[i].max(1e-12);
            sw += w;
            sr += w * r_warp[i];
            sh += w * z_desloped[i];
            n_kept += 1;
        }
        if sw <= 0.0 {
            for &i in idx_list {
                let w = area[i].max(1e-12);
                sw += w;
                sr += w * r_warp[i];
                sh += w * z_desloped[i];
                n_kept += 1;
            }
        }
        let r_mean = sr / sw;
        let h_mean = sh / sw;
        let mut var_num = 0.0;
        for &i in idx_list {
            if (z_desloped[i] - med_b).abs() <= cut || n_kept == idx_list.len() {
                let w = area[i].max(1e-12);
                let dh = z_desloped[i] - h_mean;
                var_num += w * dh * dh;
            }
        }
        let sd = (var_num / sw).max(0.0).sqrt();
        r_out.push(r_mean);
        h_out.push(h_mean);
        std_out.push(sd);
        if n_kept >= 4 {
            low_slope_ses.push((sd / (n_kept as f64).sqrt(), r_out.len() - 1));
        }
    }

    if r_out.len() < 8 {
        return Err(CratermakerError::InvalidInput(
            "too few non-empty radial bins to fit crater morphometry".into(),
        ));
    }

    // Second-difference bin-to-bin noise estimator (near zero on smooth curves, captures rough terrain).
    let mut diff2: Vec<f64> = h_out
        .windows(3)
        .map(|w| (w[0] - 2.0 * w[1] + w[2]).abs() / 6.0_f64.sqrt())
        .collect();
    let s_diff = if diff2.is_empty() {
        0.0
    } else {
        1.4826 * median(&mut diff2)
    };

    // Azimuthal standard-error estimator restricted to nearly flat bins (floor and distal ejecta).
    let mut flat_ses: Vec<f64> = low_slope_ses
        .into_iter()
        .filter_map(|(se, b)| {
            if b > 0 && b + 1 < r_out.len() {
                let span_r = (r_out[b + 1] - r_out[b - 1]).max(1e-9);
                let slope = ((h_out[b + 1] - h_out[b - 1]) / span_r).abs();
                (slope < 0.03).then_some(se)
            } else {
                None
            }
        })
        .collect();
    let s_flat = if flat_ses.is_empty() {
        0.0
    } else {
        median(&mut flat_ses)
    };

    Ok(BinnedProfile {
        r: r_out,
        h: h_out,
        std: std_out,
        noise_scale: s_diff.max(0.5 * s_flat),
    })
}

struct LmResult {
    crater: BasicMoonCrater,
    /// Vertical datum offset that best aligns `h_bins` with the fitted profile (zero unless `fit_datum`).
    datum: f64,
    cost: f64,
    converged: bool,
}

/// Column-pivoted Householder QR Levenberg-Marquardt optimizer over active unconstrained coordinates.
///
/// When `fit_datum` is `true`, a vertical datum offset is solved alongside the crater parameters by variable
/// projection: for each trial crater the offset is the mean residual over the used bins, so the predicted profile
/// is `basicmoon_profile_one(r) + datum` and the returned `LmResult::datum` is the offset at the solution.
#[allow(clippy::too_many_arguments)]
fn solve_lm(
    r_bins: &[f64],
    h_bins: &[f64],
    bin_mask: &[bool],
    annulus_tare_nodes: &[(f64, f64)],
    fit_datum: bool,
    transform: &ParamTransform,
    start_crater: &BasicMoonCrater,
    prior_center_crater: &BasicMoonCrater,
    active_mask: &[bool; N_PARAMS],
    peak_enabled: bool,
    peak_ring_enabled: bool,
    scarp_enabled: bool,
    loss_scale: f64,
    gamma: f64,
    gamma_ej: f64,
    max_iter: usize,
) -> LmResult {
    let active_indices: Vec<usize> = (0..N_PARAMS).filter(|&j| active_mask[j]).collect();
    let p = active_indices.len();
    let used_bins: Vec<usize> = (0..r_bins.len()).filter(|&b| bin_mask[b]).collect();
    if p == 0 || used_bins.is_empty() {
        return LmResult {
            crater: *start_crater,
            datum: 0.0,
            cost: 0.0,
            converged: true,
        };
    }

    let u_prior = transform.crater_to_u(prior_center_crater);
    let mut u = transform.crater_to_u(start_crater);
    let pinned = *start_crater;

    let prior_weight = |idx: usize| -> f64 {
        let g = if idx == IDX_FRAC_EJRIM || idx == IDX_EJPROFILE {
            gamma_ej
        } else {
            gamma
        };
        if g > 0.0 {
            // Scale prior residual in meters so it balances data residuals seamlessly.
            (g.sqrt() * loss_scale) / PRIOR_SIGMA_U[idx]
        } else {
            0.0
        }
    };

    // Fills `out` with the residuals at `u_vec` and returns the datum offset used.
    let eval_residuals = |u_vec: &[f64; N_PARAMS], out: &mut Vec<f64>| -> f64 {
        out.clear();
        let c = transform.u_to_crater(
            u_vec,
            &pinned,
            active_mask,
            peak_enabled,
            peak_ring_enabled,
            scarp_enabled,
        );
        let ann_shift: f64 = annulus_tare_nodes
            .iter()
            .map(|&(rq, wq)| wq * basicmoon_profile_one(rq, 0.0, &c, true, true).max(0.0))
            .sum();
        for &b in &used_bins {
            let pred = basicmoon_profile_one(r_bins[b], 0.0, &c, true, true) - ann_shift;
            out.push(pred - h_bins[b]);
        }
        let datum = if fit_datum {
            -out.iter().sum::<f64>() / out.len() as f64
        } else {
            0.0
        };
        for v in out.iter_mut() {
            *v = soft_l1_residual(*v + datum, loss_scale);
        }
        for &idx in &active_indices {
            let pw = prior_weight(idx);
            if pw > 0.0 {
                out.push(pw * (u_vec[idx] - u_prior[idx]));
            }
        }
        datum
    };

    let mut res = Vec::with_capacity(used_bins.len() + p);
    let mut res_plus = Vec::with_capacity(used_bins.len() + p);
    let mut res_minus = Vec::with_capacity(used_bins.len() + p);
    let mut res_trial = Vec::with_capacity(used_bins.len() + p);

    let mut datum = eval_residuals(&u, &mut res);
    let mut cost: f64 = 0.5 * res.iter().map(|&v| v * v).sum::<f64>();
    let m_res = res.len();

    let mut lambda = 1e-3_f64;
    let mut nu = 2.0_f64;
    let mut converged = false;

    for _iter in 0..max_iter {
        let mut jac = Array2::<f64>::zeros((m_res, p));
        let mut col_scales = vec![1.0_f64; p];
        let mut max_grad = 0.0_f64;

        for (col, &idx) in active_indices.iter().enumerate() {
            let eps = 1e-5 * (1.0 + u[idx].abs());
            let mut u_p = u;
            let mut u_m = u;
            u_p[idx] += eps;
            u_m[idx] -= eps;
            eval_residuals(&u_p, &mut res_plus);
            eval_residuals(&u_m, &mut res_minus);
            let inv_2eps = 0.5 / eps;
            let mut norm2 = 0.0;
            let mut grad_j = 0.0;
            for i in 0..m_res {
                let d = (res_plus[i] - res_minus[i]) * inv_2eps;
                jac[[i, col]] = d;
                norm2 += d * d;
                grad_j += d * res[i];
            }
            col_scales[col] = norm2.sqrt().max(1e-3 * loss_scale);
            max_grad = max_grad.max(grad_j.abs());
        }

        if max_grad <= 1e-8 * (loss_scale * loss_scale + cost) {
            converged = true;
            break;
        }

        // Sub-loop over trust-region damping `lambda` until descent or step collapse.
        let mut step_accepted = false;
        for _ in 0..10 {
            let n_aug = m_res + p;
            let mut a_aug = Array2::<f64>::zeros((n_aug, p));
            let mut b_aug = vec![0.0_f64; n_aug];
            for i in 0..m_res {
                b_aug[i] = -res[i];
                for col in 0..p {
                    a_aug[[i, col]] = jac[[i, col]];
                }
            }
            let root_lam = lambda.sqrt();
            for col in 0..p {
                a_aug[[m_res + col, col]] = root_lam * col_scales[col];
            }

            let Some(mut step) = qr_least_squares(a_aug, b_aug, 1e-12) else {
                lambda *= 10.0;
                continue;
            };

            // Clamp step norm in unconstrained space so sigmoids never saturate in a single jump.
            let step_norm = step.iter().map(|&s| s * s).sum::<f64>().sqrt();
            if step_norm > 2.0 {
                let scale = 2.0 / step_norm;
                for s in &mut step {
                    *s *= scale;
                }
            }
            if step_norm <= 1e-7 {
                converged = true;
                break;
            }

            let mut u_trial = u;
            for (col, &idx) in active_indices.iter().enumerate() {
                u_trial[idx] = (u[idx] + step[col]).clamp(-9.0, 9.0);
            }
            let trial_datum = eval_residuals(&u_trial, &mut res_trial);
            let trial_cost: f64 = 0.5 * res_trial.iter().map(|&v| v * v).sum::<f64>();

            // Predicted linear model reduction `0.5 * (||r||^2 - ||r + J step||^2)`.
            let mut lin_norm2 = 0.0;
            for i in 0..m_res {
                let mut pred_r = res[i];
                for col in 0..p {
                    pred_r +=
                        jac[[i, col]] * (u_trial[active_indices[col]] - u[active_indices[col]]);
                }
                lin_norm2 += pred_r * pred_r;
            }
            let pred_decrease = (cost - 0.5 * lin_norm2).max(1e-30);
            let actual_decrease = cost - trial_cost;
            let rho = actual_decrease / pred_decrease;

            if trial_cost.is_finite() && actual_decrease > 0.0 {
                let rel_impr = actual_decrease / cost.max(1e-30);
                u = u_trial;
                datum = trial_datum;
                std::mem::swap(&mut res, &mut res_trial);
                cost = trial_cost;
                let factor = (1.0_f64 - (2.0 * rho - 1.0).powi(3)).max(1.0 / 3.0);
                lambda = (lambda * factor).clamp(1e-11, 1e8);
                nu = 2.0;
                step_accepted = true;
                if rel_impr < 1e-9 && step_norm < 1e-4 {
                    converged = true;
                }
                break;
            } else {
                lambda = (lambda * nu).min(1e10);
                nu *= 2.0;
            }
        }

        if converged || !step_accepted {
            break;
        }
    }

    let final_crater = transform.u_to_crater(
        &u,
        &pinned,
        active_mask,
        peak_enabled,
        peak_ring_enabled,
        scarp_enabled,
    );
    LmResult {
        crater: final_crater,
        datum,
        cost,
        converged,
    }
}

/// Measure 3-D flat-floor gradient `(gx, gy)` and azimuthal-octant jackknife 1-sigma uncertainties
/// `(tilt_deg, tilt_std_deg, bearing_deg, bearing_std_deg)`.
#[allow(clippy::too_many_arguments)]
fn measure_floor_tilt(
    px: &[f64],
    py: &[f64],
    z_raw: &[f64],
    area: &[f64],
    r_warp: &[f64],
    bearing_rad: &[f64],
    valid: &[bool],
    floor_radius: f64,
    peak_exclusion_r: f64,
    peak_ring_excl: Option<(f64, f64)>,
) -> Option<(f64, f64, f64, f64, f64, f64)> {
    let r_hi = 0.85 * floor_radius;
    if !(r_hi > peak_exclusion_r && r_hi > 0.0) {
        return None;
    }
    let idx: Vec<usize> = (0..z_raw.len())
        .filter(|&i| {
            if !valid[i] || !z_raw[i].is_finite() {
                return false;
            }
            let rw = r_warp[i];
            if rw < peak_exclusion_r || rw > r_hi {
                return false;
            }
            if let Some((pr, pw)) = peak_ring_excl
                && (rw - pr).abs() < 1.8 * pw
            {
                return false;
            }
            true
        })
        .collect();
    if idx.len() < 12 {
        return None;
    }

    let mut oct_counts = [0usize; 8];
    let mut xs = Vec::with_capacity(idx.len());
    let mut ys = Vec::with_capacity(idx.len());
    let mut zs = Vec::with_capacity(idx.len());
    let mut ws = Vec::with_capacity(idx.len());
    let mut octs = Vec::with_capacity(idx.len());
    for &i in &idx {
        let oct = ((bearing_rad[i].rem_euclid(TAU) / TAU * 8.0) as usize).min(7);
        oct_counts[oct] += 1;
        xs.push(px[i]);
        ys.push(py[i]);
        zs.push(z_raw[i]);
        ws.push(area[i].max(1e-12));
        octs.push(oct);
    }
    let n_oct = oct_counts.iter().filter(|&&c| c > 0).count();
    if n_oct < 4 {
        return None;
    }

    // Pre-clip elevated central-peak / hummock outliers above the 70th percentile if spread is large,
    // then fit the full Tukey biweight plane.
    let (gx0, gy0, c0, s0) = fit_biweight_plane(&xs, &ys, &zs, &ws, r_hi)?;
    let cut_hi = (2.5 * s0).max(1e-6);
    let mut xs_clean = Vec::with_capacity(xs.len());
    let mut ys_clean = Vec::with_capacity(xs.len());
    let mut zs_clean = Vec::with_capacity(xs.len());
    let mut ws_clean = Vec::with_capacity(xs.len());
    let mut oct_clean = Vec::with_capacity(xs.len());
    for k in 0..xs.len() {
        let res = zs[k] - (gx0 * xs[k] + gy0 * ys[k] + c0);
        if res <= cut_hi {
            xs_clean.push(xs[k]);
            ys_clean.push(ys[k]);
            zs_clean.push(zs[k]);
            ws_clean.push(ws[k]);
            oct_clean.push(octs[k]);
        }
    }
    let (gx, gy) = if xs_clean.len() >= 12 {
        let (a, b, _, _) = fit_biweight_plane(&xs_clean, &ys_clean, &zs_clean, &ws_clean, r_hi)?;
        (a, b)
    } else {
        (gx0, gy0)
    };

    let slope = gx.hypot(gy);
    let tilt_deg = slope.atan().to_degrees();
    let bearing_deg = if slope > 1e-12 {
        (-gx).atan2(-gy).rem_euclid(TAU).to_degrees()
    } else {
        0.0
    };

    // Leave-one-octant-out jackknife for `(gx, gy)` covariance.
    let mut jk_grads = Vec::with_capacity(8);
    let (use_x, use_y, use_z, use_w, use_oct) = if xs_clean.len() >= 16 {
        (&xs_clean, &ys_clean, &zs_clean, &ws_clean, &oct_clean)
    } else {
        (&xs, &ys, &zs, &ws, &octs)
    };
    for (leave_out, &cnt) in oct_counts.iter().enumerate() {
        if cnt == 0 {
            continue;
        }
        let mut sub_x = Vec::with_capacity(use_x.len());
        let mut sub_y = Vec::with_capacity(use_x.len());
        let mut sub_z = Vec::with_capacity(use_x.len());
        let mut sub_w = Vec::with_capacity(use_x.len());
        for k in 0..use_x.len() {
            if use_oct[k] != leave_out {
                sub_x.push(use_x[k]);
                sub_y.push(use_y[k]);
                sub_z.push(use_z[k]);
                sub_w.push(use_w[k]);
            }
        }
        if sub_x.len() >= 8
            && let Some((ax, ay, _, _)) = fit_biweight_plane(&sub_x, &sub_y, &sub_z, &sub_w, r_hi)
        {
            jk_grads.push((ax, ay));
        }
    }

    let (tilt_std_deg, bearing_std_deg) = if jk_grads.len() >= 3 {
        let m = jk_grads.len() as f64;
        let mx = jk_grads.iter().map(|g| g.0).sum::<f64>() / m;
        let my = jk_grads.iter().map(|g| g.1).sum::<f64>() / m;
        let scale = (m - 1.0) / m;
        let mut cxx = 0.0;
        let mut cxy = 0.0;
        let mut cyy = 0.0;
        for &(ax, ay) in &jk_grads {
            cxx += (ax - mx) * (ax - mx);
            cxy += (ax - mx) * (ay - my);
            cyy += (ay - my) * (ay - my);
        }
        cxx *= scale;
        cxy *= scale;
        cyy *= scale;
        if slope > 1e-9 {
            let ux = gx / slope;
            let uy = gy / slope;
            let var_par = (ux * ux * cxx + 2.0 * ux * uy * cxy + uy * uy * cyy).max(0.0);
            let var_perp = (uy * uy * cxx - 2.0 * ux * uy * cxy + ux * ux * cyy).max(0.0);
            let d_atan = 1.0 / (1.0 + slope * slope);
            let t_std = (var_par.sqrt() * d_atan).to_degrees();
            let b_std = ((var_perp.sqrt() / slope).atan()).to_degrees().min(180.0);
            (t_std, b_std)
        } else {
            let iso = (0.5 * (cxx + cyy)).max(0.0).sqrt();
            (iso.atan().to_degrees(), 180.0)
        }
    } else {
        (0.0, 0.0)
    };

    Some((gx, gy, tilt_deg, tilt_std_deg, bearing_deg, bearing_std_deg))
}

/// Integrated positive lag autocorrelation factor $\tau \ge 1$ of binned profile residuals.
fn residual_correlation_factor(residuals: &[f64]) -> f64 {
    let n = residuals.len();
    if n < 6 {
        return 1.0;
    }
    let mean = residuals.iter().sum::<f64>() / n as f64;
    let c0: f64 = residuals.iter().map(|&r| (r - mean).powi(2)).sum();
    if !(c0 > 0.0 && c0.is_finite()) {
        return 1.0;
    }
    let max_lag = (n / 4).max(1);
    let mut tau = 1.0;
    for lag in 1..=max_lag {
        let ck: f64 = (0..(n - lag))
            .map(|i| (residuals[i] - mean) * (residuals[i + lag] - mean))
            .sum();
        let rho = ck / c0;
        if rho <= 0.05 {
            break;
        }
        tau += 2.0 * (1.0 - lag as f64 / n as f64) * rho;
    }
    tau.clamp(1.0, (n as f64 / 3.0).max(1.0))
}

/// Invert a small symmetric positive-definite matrix `h` (`p x p`) column-by-column via Householder QR.
fn invert_small_spd(h: &Array2<f64>) -> Option<Array2<f64>> {
    let p = h.nrows();
    if h.ncols() != p || p == 0 {
        return None;
    }
    let mut inv = Array2::<f64>::zeros((p, p));
    for col in 0..p {
        let mut rhs = vec![0.0_f64; p];
        rhs[col] = 1.0;
        let sol = qr_least_squares(h.clone(), rhs, 1e-14)?;
        for row in 0..p {
            inv[[row, col]] = sol[row];
        }
    }
    Some(inv)
}

/// Core morphometry measurement routine operating on flat per-face slices around one crater.
#[allow(clippy::too_many_arguments)]
fn measure_crater_from_slices(
    input: &MorphometryCraterInput,
    options: &MorphometryMeasureOptions,
    px: &[f64],
    py: &[f64],
    z_raw: &[f64],
    area: &[f64],
    dist: &[f64],
    bearing_rad: &[f64],
    interior_valid: &[bool],
    n_tagged_faces: usize,
    fallback_pix: f64,
) -> Result<MeasuredMorphometry> {
    let n_faces = z_raw.len();
    if n_faces < 16 {
        return Err(CratermakerError::InvalidInput(
            "too few faces around crater to measure morphometry".into(),
        ));
    }
    let r_init = input.initial.radius;
    if !(r_init > 0.0 && r_init.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "initial crater radius must be positive and finite".into(),
        ));
    }
    if !(options.fit_range.1 > options.fit_range.0 && options.fit_range.0 >= 0.0) {
        return Err(CratermakerError::InvalidInput(
            "fit_range must satisfy 0 <= r_min < r_max".into(),
        ));
    }

    // Characteristic linear face size inside `1.5 * r_init`.
    let (mut a_sum, mut a_cnt) = (0.0, 0usize);
    for i in 0..n_faces {
        if interior_valid[i]
            && dist[i] <= TAG_EXTENT * r_init
            && area[i] > 0.0
            && area[i].is_finite()
        {
            a_sum += area[i];
            a_cnt += 1;
        }
    }
    let pix = if a_cnt > 0 {
        (a_sum / a_cnt as f64).sqrt()
    } else if fallback_pix > 0.0 && fallback_pix.is_finite() {
        fallback_pix
    } else {
        let total_a: f64 = area.iter().copied().filter(|a| *a > 0.0).sum();
        (total_a / n_faces as f64).sqrt().max(1e-3 * r_init)
    };

    // 1. Initial exterior-annulus reference plane.
    let is_multiring = input.morphology_type == "multiring" || input.initial.has_scarp();
    let ExteriorPlaneFit {
        mut plane,
        rms: mut plane_rms,
        n_sectors: mut n_plane_sectors,
        quad_nodes: mut ann_quad,
    } = fit_exterior_reference_plane(
        px,
        py,
        z_raw,
        area,
        dist,
        dist,
        bearing_rad,
        r_init,
        options.plane_annulus,
        |_| 0.0,
    );

    let mut z_desloped = compute_desloped_elevations(px, py, z_raw, dist, plane, None);

    // The exterior annulus only fixes the regional tilt: when the fit reaches far enough past the rim to see the
    // crater's own exterior, the vertical datum is solved jointly with the profile, so terrain in the annulus that
    // sits above or below the crater's surroundings cannot push the whole exterior off the model's zero level.
    // Start the datum at the median offset of the exterior ring `[TAG_EXTENT, fit_range.1] R` from the initial
    // crater's profile, so the rim trace and the data-driven seed below are measured from it.
    let fit_datum = options.fit_range.1 >= DATUM_FIT_MIN_RANGE;
    if fit_datum {
        let (ring_lo, ring_hi) = (TAG_EXTENT * r_init, options.fit_range.1 * r_init);
        let mut offsets: Vec<f64> = (0..n_faces)
            .filter(|&i| interior_valid[i] && dist[i] >= ring_lo && dist[i] <= ring_hi)
            .map(|i| {
                z_desloped[i] - basicmoon_profile_one(dist[i], 0.0, &input.initial, true, true)
            })
            .filter(|v| v.is_finite())
            .collect();
        if offsets.len() >= 16 {
            let datum0 = median(&mut offsets);
            plane.2 += datum0;
            for z in &mut z_desloped {
                *z -= datum0;
            }
        }
    }

    // 2. Determine active parameter sets from `options.fit_vars` / morphology regime.
    let explicit_vars = options.fit_vars.as_ref();
    let var_requested =
        |name: &str| -> bool { explicit_vars.is_some_and(|list| list.iter().any(|v| v == name)) };

    let is_nonsimple = input.morphology_type != "simple"
        || input.initial.level_floor
        || var_requested("floor_tilt");
    let scarp_enabled = is_multiring
        || var_requested("scarp_height")
        || var_requested("scarp_radius")
        || var_requested("scarp_width");
    let check_peak = is_nonsimple
        || input.initial.peak_height > 0.0
        || var_requested("peak_height")
        || var_requested("peak_width")
        || var_requested("peak_ring_radius");

    // Preliminary flat-floor tilt detrending BEFORE rim-outline tracing so a tilted complex floor's
    // `[0.85 R, R]` wall blend does not induce a spurious k=1 dipole in the rim outline.
    let mut floor_tilt_deg = 0.0;
    let mut floor_tilt_std_deg = 0.0;
    let mut floor_tilt_bearing_deg = 0.0;
    let mut floor_tilt_bearing_std_deg = 0.0;
    let mut current_floor_grad: Option<(f64, f64, f64, f64)> = None;

    if is_nonsimple {
        let prelim_fr = input
            .initial
            .floor_radius
            .max(0.22 * r_init)
            .min(0.70 * r_init);
        let prelim_pk_excl = if input.initial.peak_ring_radius > 0.0 {
            0.0
        } else {
            (0.25 * r_init).min(0.55 * prelim_fr)
        };
        let prelim_ring_excl = (input.initial.peak_ring_radius > 0.0).then_some((
            input.initial.peak_ring_radius,
            input.initial.peak_width.max(0.06 * r_init),
        ));
        if let Some((gx, gy, td, tsd, bd, bsd)) = measure_floor_tilt(
            px,
            py,
            z_raw,
            area,
            dist,
            bearing_rad,
            interior_valid,
            prelim_fr,
            prelim_pk_excl,
            prelim_ring_excl,
        ) {
            floor_tilt_deg = td;
            floor_tilt_std_deg = tsd;
            floor_tilt_bearing_deg = bd;
            floor_tilt_bearing_std_deg = bsd;
            current_floor_grad = Some((gx, gy, prelim_fr, r_init));
            z_desloped =
                compute_desloped_elevations(px, py, z_raw, dist, plane, current_floor_grad);
        }
    }

    // 3. Rim crest & azimuthal Fourier outline on desloped interior/rim faces (`d <= 1.5 * r_init`).
    let mut z_rim = Vec::new();
    let mut d_rim = Vec::new();
    let mut b_rim = Vec::new();
    for i in 0..n_faces {
        if interior_valid[i] && dist[i] <= TAG_EXTENT * r_init {
            z_rim.push(z_desloped[i]);
            d_rim.push(dist[i]);
            b_rim.push(bearing_rad[i]);
        }
    }
    let rim_result: Option<(_, RimOutline)> =
        measure_rim_with_outline(&z_rim, &d_rim, &b_rim, pix, r_init, is_multiring).ok();

    let r_warp: Vec<f64> = match (&rim_result, options.warp_to_rim) {
        (Some((_, outline)), true) => (0..n_faces)
            .map(|i| dist[i] * outline.warp_factor(bearing_rad[i]))
            .collect(),
        _ => dist.to_vec(),
    };
    if options.warp_to_rim && rim_result.is_some() {
        ann_quad = fit_exterior_reference_plane(
            px,
            py,
            z_raw,
            area,
            dist,
            &r_warp,
            bearing_rad,
            r_init,
            options.plane_annulus,
            |_| 0.0,
        )
        .quad_nodes;
    }
    let azimuthal_ln_rms = rim_result
        .as_ref()
        .map_or(0.0, |(_, outline)| outline.azimuthal_ln_rms);

    let mut stage1_active = [false; N_PARAMS];
    if let Some(list) = explicit_vars {
        for (idx, &name) in PARAM_NAMES.iter().enumerate() {
            if list
                .iter()
                .any(|v| v == name || (name == "radius" && v == "diameter"))
            {
                stage1_active[idx] = true;
            }
        }
        // Hold peak parameters out of Stage 1 so baseline cavity is established cleanly first.
        stage1_active[IDX_PEAK_HEIGHT] = false;
        stage1_active[IDX_PEAK_WIDTH] = false;
        stage1_active[IDX_PEAK_RING_RADIUS] = false;
    } else {
        stage1_active[IDX_RADIUS] = options.fit_rim;
        stage1_active[IDX_RIM_HEIGHT] = true;
        stage1_active[IDX_FLOOR_ELEV] = true;
        stage1_active[IDX_FLOOR_RADIUS] = true;
        stage1_active[IDX_RIM_WIDTH] = true;
        stage1_active[IDX_WALL_CURV] = true;
        stage1_active[IDX_FLOOR_BLEND] = true;
        if options.fit_range.1 > 1.08 {
            stage1_active[IDX_FRAC_EJRIM] = true;
            stage1_active[IDX_EJPROFILE] = options.fit_range.1 > 1.22;
        }
        if scarp_enabled {
            stage1_active[IDX_SCARP_RADIUS] = true;
            stage1_active[IDX_SCARP_HEIGHT] = true;
            stage1_active[IDX_SCARP_WIDTH] = true;
        }
    }

    // 4. Initial radial binning across `[fit_r_min, fit_r_max]`.
    let fit_r_min = options.fit_range.0 * r_init;
    let fit_r_max = options.fit_range.1 * r_init;
    let relief_guess =
        (input.initial.rim_height - input.initial.floor_elevation).max(0.02 * r_init);
    let r_tag_limit = if n_tagged_faces > 0 && options.use_tags {
        TAG_EXTENT * r_init
    } else {
        f64::INFINITY
    };

    let mut binned = bin_radial_profile(
        &r_warp,
        &z_desloped,
        area,
        interior_valid,
        fit_r_min,
        fit_r_max,
        options.n_radial_bins,
        r_tag_limit,
        relief_guess,
    )?;

    // Build data-driven seed alongside `input.initial`.
    let (data_r, data_hr, data_hf) = match &rim_result {
        Some((m, _)) => (
            m.radius,
            m.rim_height.max(1e-4 * relief_guess),
            m.floor_elevation.min(-1e-4 * relief_guess),
        ),
        None => {
            let h_max = binned
                .h
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max)
                .max(1e-4 * relief_guess);
            let h_min = binned
                .h
                .iter()
                .copied()
                .fold(f64::INFINITY, f64::min)
                .min(-1e-4 * relief_guess);
            (r_init, h_max, h_min)
        }
    };
    let relief_est = (data_hr - data_hf).max(1e-3 * data_r);

    // Estimate data-driven `floor_radius` from the outermost inner bin within 4% of `data_hf`.
    let floor_thresh = data_hf + 0.04 * relief_est;
    let data_rf = binned
        .r
        .iter()
        .zip(&binned.h)
        .filter(|&(&rb, &hb)| rb < 0.80 * data_r && hb <= floor_thresh)
        .map(|(&rb, _)| rb)
        .fold(0.08 * data_r, f64::max)
        .clamp(0.04 * data_r, 0.78 * data_r);

    // Estimate data-driven `rim_width` from where outer flank drops below `0.5 * data_hr`.
    let data_rw = binned
        .r
        .iter()
        .zip(&binned.h)
        .find(|&(&rb, &hb)| rb > data_r && hb <= 0.5 * data_hr)
        .map(|(&rb, _)| ((rb - data_r) * 1.2).clamp(0.04 * data_r, 0.55 * data_r))
        .unwrap_or_else(|| input.initial.rim_width.clamp(0.05 * data_r, 0.50 * data_r));

    let mut seed_data = BasicMoonCrater {
        diameter: 2.0 * data_r,
        radius: data_r,
        rim_height: data_hr,
        floor_elevation: data_hf,
        floor_radius: data_rf,
        rim_width: data_rw,
        wall_curvature: 0.35,
        floor_blend: 0.45,
        frac_ejrim: input.initial.frac_ejrim.clamp(0.15, 0.75),
        ejprofile: input.initial.ejprofile.clamp(-4.5, -2.3),
        peak_height: 0.0,
        peak_width: 0.0,
        peak_ring_radius: 0.0,
        ..input.initial
    };
    // Respect pinned fields when `stage1_active[j] == false`.
    for (idx, &is_act) in stage1_active.iter().enumerate() {
        if !is_act {
            set_physical_param(&mut seed_data, idx, get_physical_param(&input.initial, idx));
        }
    }
    let mut seed_init = input.initial;
    seed_init.peak_height = 0.0;
    seed_init.peak_width = 0.0;
    seed_init.peak_ring_radius = 0.0;

    let transform = ParamTransform::new(data_r, data_hr, (-data_hf).max(1e-4 * data_r));

    // Helper computing Stage 1 bin mask (masking elevated central-peak / peak-ring bins inside `0.62 R`).
    let build_stage1_mask = |b_prof: &BinnedProfile, r_cur: f64, rel_cur: f64| -> Vec<bool> {
        if !check_peak {
            return vec![true; b_prof.r.len()];
        }
        let mut inner_h: Vec<f64> = b_prof
            .r
            .iter()
            .zip(&b_prof.h)
            .filter_map(|(&rb, &hb)| (rb <= 0.58 * r_cur).then_some(hb))
            .collect();
        if inner_h.len() < 4 {
            return vec![true; b_prof.r.len()];
        }
        inner_h.sort_by(f64::total_cmp);
        let floor_base = inner_h[inner_h.len() / 8];
        let peak_gate = floor_base + (3.5 * b_prof.noise_scale).max(0.025 * rel_cur);
        // Find onset of the main outer wall (outermost point inside `0.78 R` still near `floor_base`
        // before monotonic climb to the rim).
        let wall_onset_r = b_prof
            .r
            .iter()
            .zip(&b_prof.h)
            .rev()
            .find(|&(&rb, &hb)| rb <= 0.65 * r_cur && hb <= peak_gate)
            .map(|(&rb, _)| rb)
            .unwrap_or(0.28 * r_cur);

        b_prof
            .r
            .iter()
            .zip(&b_prof.h)
            .map(|(&rb, &hb)| !(rb < wall_onset_r && hb > peak_gate))
            .collect()
    };

    let compute_loss_and_gamma = |noise_s: f64, rel_cur: f64| -> (f64, f64, f64) {
        let loss_s = (3.0 * noise_s).max(0.015 * rel_cur).max(1e-6);
        let snr_inv = (noise_s / (0.015 * rel_cur.max(1e-6))).clamp(0.0, 1.0);
        let g = snr_inv * snr_inv;
        let short_range_boost = if options.fit_range.1 < 1.6 {
            0.05 * ((1.6 - options.fit_range.1) / 0.5).clamp(0.0, 1.0)
        } else {
            0.0
        };
        (loss_s, g, g.max(short_range_boost))
    };

    let mask1 = build_stage1_mask(&binned, data_r, relief_est);
    let (mut loss_scale, mut gamma, mut gamma_ej) =
        compute_loss_and_gamma(binned.noise_scale, relief_est);

    let tare_nodes: &[(f64, f64)] = if options.tare_ejecta_in_plane && !fit_datum {
        &ann_quad
    } else {
        &[]
    };

    // 5. Stage 1 multi-start LM (data-driven seed vs initial crater guess), jointly accounting for
    //    any predicted distal ejecta present in the exterior reference-plane annulus.
    let res_a = solve_lm(
        &binned.r,
        &binned.h,
        &mask1,
        tare_nodes,
        fit_datum,
        &transform,
        &seed_data,
        &input.initial,
        &stage1_active,
        false,
        false,
        scarp_enabled,
        loss_scale,
        gamma,
        gamma_ej,
        65,
    );
    let res_b = solve_lm(
        &binned.r,
        &binned.h,
        &mask1,
        tare_nodes,
        fit_datum,
        &transform,
        &seed_init,
        &input.initial,
        &stage1_active,
        false,
        false,
        scarp_enabled,
        loss_scale,
        gamma,
        gamma_ej,
        65,
    );
    let mut best = if res_b.cost < res_a.cost {
        res_b
    } else {
        res_a
    };
    shift_datum(best.datum, &mut plane, &mut z_desloped, &mut binned);

    // 6. Apply exact per-face distal-ejecta tare to the exterior reference plane and polish LM.
    if options.tare_ejecta_in_plane && !fit_datum && !ann_quad.is_empty() {
        let c_tare = best.crater;
        let tared = fit_exterior_reference_plane(
            px,
            py,
            z_raw,
            area,
            dist,
            &r_warp,
            bearing_rad,
            best.crater.radius,
            options.plane_annulus,
            |i| basicmoon_profile_one(r_warp[i], 0.0, &c_tare, true, true).max(0.0),
        );
        plane = tared.plane;
        plane_rms = tared.rms;
        n_plane_sectors = tared.n_sectors;

        if let Some((gx, gy, _, _)) = current_floor_grad {
            current_floor_grad = Some((gx, gy, best.crater.floor_radius, best.crater.radius));
        }
        z_desloped = compute_desloped_elevations(px, py, z_raw, dist, plane, current_floor_grad);
        let rel_cur =
            (best.crater.rim_height - best.crater.floor_elevation).max(1e-3 * best.crater.radius);
        binned = bin_radial_profile(
            &r_warp,
            &z_desloped,
            area,
            interior_valid,
            fit_r_min,
            fit_r_max,
            options.n_radial_bins,
            r_tag_limit,
            rel_cur,
        )?;
        let mask_tare = build_stage1_mask(&binned, best.crater.radius, rel_cur);
        let (ls, g, gej) = compute_loss_and_gamma(binned.noise_scale, rel_cur);
        loss_scale = ls;
        gamma = g;
        gamma_ej = gej;
        best = solve_lm(
            &binned.r,
            &binned.h,
            &mask_tare,
            &[],
            false,
            &transform,
            &best.crater,
            &input.initial,
            &stage1_active,
            false,
            false,
            scarp_enabled,
            loss_scale,
            gamma,
            gamma_ej,
            30,
        );
    }

    // Refine 3-D `floor_tilt` after subtracting the 1-D baseline bowl/fillet profile `h_base(r_warp)`
    // so floor-to-wall fillet curvature never attenuates the measured floor gradient.
    if is_nonsimple {
        let base_c = best.crater;
        let rel_cur = (base_c.rim_height - base_c.floor_elevation).max(1e-3 * base_c.radius);
        let z_minus_bowl: Vec<f64> = (0..n_faces)
            .map(|i| z_raw[i] - basicmoon_profile_one(r_warp[i], 0.0, &base_c, true, true))
            .collect();
        let pk_excl = if input.initial.peak_ring_radius > 0.0 {
            0.0
        } else {
            (0.24 * base_c.radius).min(0.55 * base_c.floor_radius)
        };
        let ring_excl = (input.initial.peak_ring_radius > 0.0).then_some((
            input.initial.peak_ring_radius,
            input.initial.peak_width.max(0.06 * base_c.radius),
        ));
        if let Some((gx, gy, td, tsd, bd, bsd)) = measure_floor_tilt(
            px,
            py,
            &z_minus_bowl,
            area,
            &r_warp,
            bearing_rad,
            interior_valid,
            base_c.floor_radius.max(0.25 * base_c.radius) / 0.85,
            pk_excl,
            ring_excl,
        ) {
            floor_tilt_deg = td;
            floor_tilt_std_deg = tsd;
            floor_tilt_bearing_deg = bd;
            floor_tilt_bearing_std_deg = bsd;
            current_floor_grad = Some((gx, gy, base_c.floor_radius, base_c.radius));
            z_desloped =
                compute_desloped_elevations(px, py, z_raw, dist, plane, current_floor_grad);
            binned = bin_radial_profile(
                &r_warp,
                &z_desloped,
                area,
                interior_valid,
                fit_r_min,
                fit_r_max,
                options.n_radial_bins,
                r_tag_limit,
                rel_cur,
            )?;
            let mask_ft = build_stage1_mask(&binned, base_c.radius, rel_cur);
            best = solve_lm(
                &binned.r,
                &binned.h,
                &mask_ft,
                &[],
                fit_datum,
                &transform,
                &best.crater,
                &input.initial,
                &stage1_active,
                false,
                false,
                scarp_enabled,
                loss_scale,
                gamma,
                gamma_ej,
                20,
            );
            shift_datum(best.datum, &mut plane, &mut z_desloped, &mut binned);
        }
    }

    // 7. Stage 2: Central Peak / Peak Ring analysis.
    let base_crater = best.crater;
    let rel_base =
        (base_crater.rim_height - base_crater.floor_elevation).max(1e-3 * base_crater.radius);
    let mut final_active = stage1_active;
    let mut peak_enabled = false;
    let mut patchy_peak_stds: Option<(f64, f64, f64)> = None;

    if check_peak {
        let r_pk_zone = (base_crater.floor_radius * 1.05).min(0.62 * base_crater.radius);
        let mut max_bin_excess = 0.0_f64;
        let mut r_at_max_bin = 0.0_f64;
        for (&rb, &hb) in binned.r.iter().zip(&binned.h) {
            if rb <= r_pk_zone {
                let ex = hb - basicmoon_profile_one(rb, 0.0, &base_crater, true, true);
                if ex > max_bin_excess {
                    max_bin_excess = ex;
                    r_at_max_bin = rb;
                }
            }
        }

        let mut face_excesses: Vec<(f64, f64, f64, usize)> = Vec::new();
        for i in 0..n_faces {
            if interior_valid[i] && r_warp[i] <= r_pk_zone {
                let ex =
                    z_desloped[i] - basicmoon_profile_one(r_warp[i], 0.0, &base_crater, true, true);
                if ex.is_finite() {
                    let oct = ((bearing_rad[i].rem_euclid(TAU) / TAU * 8.0) as usize).min(7);
                    face_excesses.push((ex, r_warp[i], area[i].max(1e-12), oct));
                }
            }
        }
        // `p98_face_excess` is the summit prominence of a patchy peak. `face_tail_asymmetry` is how far the upper
        // tail of the face excesses reaches beyond the lower one, measured from the median: a rough floor (small
        // superposed craters, blocks) spreads both tails about equally, while a peak raises only the upper tail.
        let (p98_face_excess, face_tail_asymmetry) = if face_excesses.len() >= 8 {
            let mut vals: Vec<f64> = face_excesses.iter().map(|t| t.0).collect();
            vals.sort_by(f64::total_cmp);
            let quantile =
                |q: f64| vals[((q * (vals.len() - 1) as f64).round() as usize).min(vals.len() - 1)];
            let (p02, p50, p98) = (quantile(0.02), quantile(0.50), quantile(0.98));
            (p98.max(0.0), (p98 - p50) - (p50 - p02))
        } else {
            (max_bin_excess, max_bin_excess)
        };

        let min_peak = (3.5 * binned.noise_scale).max(0.010 * rel_base);
        if max_bin_excess > min_peak || face_tail_asymmetry > 2.0 * min_peak {
            let is_axisymmetric_peak = max_bin_excess >= 0.65 * p98_face_excess.max(1e-12);
            let allow_ring = input.morphology_type == "peakring"
                || input.morphology_type == "multiring"
                || input.initial.peak_ring_radius > 0.0
                || base_crater.diameter >= 160_000.0
                || r_at_max_bin > 0.16 * base_crater.radius
                || var_requested("peak_ring_radius");

            if is_axisymmetric_peak {
                peak_enabled = true;
                let pw_guess = binned
                    .r
                    .iter()
                    .zip(&binned.h)
                    .filter(|&(&rb, &hb)| {
                        rb <= r_pk_zone
                            && (hb - basicmoon_profile_one(rb, 0.0, &base_crater, true, true))
                                >= 0.5 * max_bin_excess
                    })
                    .map(|(&rb, _)| (rb - if allow_ring { r_at_max_bin } else { 0.0 }).abs())
                    .fold(0.04 * base_crater.radius, f64::max)
                    .div_euclid(1.0)
                    .max(0.04 * base_crater.radius)
                    .min(0.28 * base_crater.radius);

                let mut pk_seed = base_crater;
                pk_seed.peak_height = max_bin_excess;
                pk_seed.peak_width = (pw_guess / std::f64::consts::LN_2.sqrt())
                    .clamp(0.02 * base_crater.radius, 0.32 * base_crater.radius);
                pk_seed.peak_ring_radius = if allow_ring { r_at_max_bin } else { 0.0 };

                let mut pk_only_mask = [false; N_PARAMS];
                pk_only_mask[IDX_PEAK_HEIGHT] =
                    explicit_vars.is_none() || var_requested("peak_height");
                pk_only_mask[IDX_PEAK_WIDTH] =
                    explicit_vars.is_none() || var_requested("peak_width");
                pk_only_mask[IDX_PEAK_RING_RADIUS] =
                    allow_ring && (explicit_vars.is_none() || var_requested("peak_ring_radius"));

                let inner_bins: Vec<bool> = binned
                    .r
                    .iter()
                    .map(|&rb| rb <= 0.68 * base_crater.radius)
                    .collect();
                let pk_fit = solve_lm(
                    &binned.r,
                    &binned.h,
                    &inner_bins,
                    &[],
                    false,
                    &transform,
                    &pk_seed,
                    &pk_seed,
                    &pk_only_mask,
                    true,
                    allow_ring,
                    scarp_enabled,
                    loss_scale,
                    gamma,
                    gamma_ej,
                    30,
                );

                // Full-profile joint polish over all active baseline + peak parameters.
                for idx in [IDX_PEAK_HEIGHT, IDX_PEAK_WIDTH, IDX_PEAK_RING_RADIUS] {
                    final_active[idx] = pk_only_mask[idx];
                }
                let all_bins = vec![true; binned.r.len()];
                let mut prior_full = input.initial;
                if prior_full.peak_height <= 0.0 {
                    prior_full.peak_height = pk_fit.crater.peak_height;
                    prior_full.peak_width = pk_fit.crater.peak_width;
                    prior_full.peak_ring_radius = pk_fit.crater.peak_ring_radius;
                }
                best = solve_lm(
                    &binned.r,
                    &binned.h,
                    &all_bins,
                    &[],
                    fit_datum,
                    &transform,
                    &pk_fit.crater,
                    &prior_full,
                    &final_active,
                    true,
                    allow_ring,
                    scarp_enabled,
                    loss_scale,
                    gamma,
                    gamma_ej,
                    30,
                );
                shift_datum(best.datum, &mut plane, &mut z_desloped, &mut binned);
            } else {
                // 3-D patchy massif peak / peak ring (e.g. RealMoon central_peak): preserve the clean
                // ringless cavity fit and measure summit prominence + positive-excess radial moments.
                let thresh = 0.25 * p98_face_excess;
                let (mut sw, mut sr, mut sr2) = (0.0, 0.0, 0.0);
                for &(ex, rw, aw, _) in &face_excesses {
                    if ex > thresh {
                        let w = aw * (ex - thresh);
                        sw += w;
                        sr += w * rw;
                        sr2 += w * rw * rw;
                    }
                }
                let (pr_meas, pw_meas) = if sw > 0.0 {
                    let r_mean = sr / sw;
                    let r_var = (sr2 / sw - r_mean * r_mean).max(0.0);
                    let r_sd = r_var.sqrt();
                    if allow_ring && r_mean > 1.35 * r_sd {
                        (
                            r_mean,
                            (std::f64::consts::SQRT_2 * r_sd)
                                .clamp(0.02 * base_crater.radius, 0.30 * base_crater.radius),
                        )
                    } else {
                        (
                            0.0,
                            (sr2 / sw)
                                .sqrt()
                                .clamp(0.02 * base_crater.radius, 0.30 * base_crater.radius),
                        )
                    }
                } else {
                    (0.0, 0.06 * base_crater.radius)
                };

                // Octant jackknife for `p98_face_excess` uncertainty.
                let mut jk_ph = Vec::with_capacity(8);
                for leave_oct in 0..8 {
                    let mut sub: Vec<f64> = face_excesses
                        .iter()
                        .filter_map(|&(ex, _, _, oct)| (oct != leave_oct).then_some(ex))
                        .collect();
                    if sub.len() >= 8 {
                        sub.sort_by(f64::total_cmp);
                        let i98 =
                            ((0.98 * (sub.len() - 1) as f64).round() as usize).min(sub.len() - 1);
                        jk_ph.push(sub[i98].max(0.0));
                    }
                }
                let ph_std = if jk_ph.len() >= 3 {
                    let m = jk_ph.len() as f64;
                    let mean_ph = jk_ph.iter().sum::<f64>() / m;
                    (((m - 1.0) / m) * jk_ph.iter().map(|&v| (v - mean_ph).powi(2)).sum::<f64>())
                        .max(0.0)
                        .sqrt()
                } else {
                    0.10 * p98_face_excess
                };

                best.crater.peak_height = p98_face_excess;
                best.crater.peak_width = pw_meas;
                best.crater.peak_ring_radius = pr_meas;
                patchy_peak_stds = Some((
                    ph_std,
                    0.15 * pw_meas,
                    if pr_meas > 0.0 { 0.10 * pr_meas } else { 0.0 },
                ));
            }
        }
    }

    // 8. Final fitted profile, RMS misfit, and physical parameter covariance `Sigma`.
    let opt = best.crater;
    let fitted_vec: Vec<f64> = binned
        .r
        .iter()
        .map(|&rb| basicmoon_profile_one(rb, 0.0, &opt, true, true))
        .collect();

    // Evaluate misfit & covariance on the bins governed by the 1-D model (all bins when peak is
    // axisymmetric or absent; baseline-unmasked bins when peak is a 3-D patchy massif).
    let cov_mask = if patchy_peak_stds.is_some() {
        let mut base_only = opt;
        base_only.peak_height = 0.0;
        build_stage1_mask(&binned, base_only.radius, rel_base)
    } else {
        vec![true; binned.r.len()]
    };
    let mut eval_crater_for_cov = opt;
    if patchy_peak_stds.is_some() {
        eval_crater_for_cov.peak_height = 0.0;
    }

    let cov_bins: Vec<usize> = (0..binned.r.len()).filter(|&b| cov_mask[b]).collect();
    let residuals_cov: Vec<f64> = cov_bins
        .iter()
        .map(|&b| {
            basicmoon_profile_one(binned.r[b], 0.0, &eval_crater_for_cov, true, true) - binned.h[b]
        })
        .collect();

    let n_cov = residuals_cov.len().max(1);
    let rss: f64 = residuals_cov.iter().map(|&e| e * e).sum();
    let rms_misfit = (rss / n_cov as f64).sqrt();
    let depth = (opt.rim_height - opt.floor_elevation).max(0.0);
    let rms_misfit_rel = if depth > 0.0 { rms_misfit / depth } else { 0.0 };

    let active_cov_indices: Vec<usize> = (0..N_PARAMS)
        .filter(|&j| {
            final_active[j]
                && (peak_enabled
                    || !matches!(j, IDX_PEAK_HEIGHT | IDX_PEAK_WIDTH | IDX_PEAK_RING_RADIUS))
        })
        .collect();
    let p_cov = active_cov_indices.len();
    // A fitted datum adds one column of ones to the Jacobian (the last column), so its trade-off with
    // `rim_height` and `floor_elevation` enters their marginal variances.
    let n_datum = usize::from(fit_datum);
    let dof = n_cov.saturating_sub(p_cov + n_datum).max(1) as f64;
    let s2 = rss / dof;
    let tau = residual_correlation_factor(&residuals_cov);

    let mut param_stds = [0.0_f64; N_PARAMS];
    let mut cov_full = Array2::<f64>::zeros((N_PARAMS, N_PARAMS));

    if p_cov > 0 && n_cov > 0 {
        let relief_opt = (opt.rim_height - opt.floor_elevation).max(1e-3 * opt.radius);
        let mut j_phys = Array2::<f64>::zeros((n_cov, p_cov + n_datum));
        if fit_datum {
            j_phys.column_mut(p_cov).fill(1.0);
        }
        for (col, &idx) in active_cov_indices.iter().enumerate() {
            let val0 = get_physical_param(&eval_crater_for_cov, idx);
            let scale_j = physical_scale(&eval_crater_for_cov, idx, relief_opt);
            let step = 1e-5 * val0.abs().max(scale_j);
            let mut c_p = eval_crater_for_cov;
            let mut c_m = eval_crater_for_cov;
            set_physical_param(&mut c_p, idx, val0 + step);
            set_physical_param(&mut c_m, idx, val0 - step);
            let actual_span = (get_physical_param(&c_p, idx) - get_physical_param(&c_m, idx)).abs();
            if actual_span > 0.0 {
                for (row, &b) in cov_bins.iter().enumerate() {
                    let hp = basicmoon_profile_one(binned.r[b], 0.0, &c_p, true, true);
                    let hm = basicmoon_profile_one(binned.r[b], 0.0, &c_m, true, true);
                    j_phys[[row, col]] = (hp - hm) / actual_span;
                }
            }
        }

        let mut h_mat = j_phys.t().dot(&j_phys);
        for (col, &idx) in active_cov_indices.iter().enumerate() {
            let scale_j = physical_scale(&eval_crater_for_cov, idx, relief_opt);
            let prior_prec = if gamma > 0.0 {
                gamma / (0.35 * scale_j).powi(2)
            } else {
                0.0
            };
            let floor_prec = 1e-16 / (scale_j * scale_j);
            h_mat[[col, col]] += prior_prec + floor_prec;
        }
        if fit_datum {
            h_mat[[p_cov, p_cov]] += 1e-16 / (relief_opt * relief_opt);
        }

        if let Some(h_inv) = invert_small_spd(&h_mat) {
            let factor = s2 * tau;
            for (r_i, &idx_i) in active_cov_indices.iter().enumerate() {
                for (c_j, &idx_j) in active_cov_indices.iter().enumerate() {
                    cov_full[[idx_i, idx_j]] = factor * h_inv[[r_i, c_j]];
                }
                param_stds[idx_i] = cov_full[[idx_i, idx_i]].max(0.0).sqrt();
            }
        }
    }

    if let Some((ph_s, pw_s, pr_s)) = patchy_peak_stds {
        param_stds[IDX_PEAK_HEIGHT] = ph_s;
        param_stds[IDX_PEAK_WIDTH] = pw_s;
        param_stds[IDX_PEAK_RING_RADIUS] = pr_s;
    }

    // Derived `depth_std` BEFORE adding exterior reference-plane vertical datum variance
    // (vertical plane offset shifts `rim_height` and `floor_elevation` identically, cancelling in `depth`).
    let depth_var = (cov_full[[IDX_RIM_HEIGHT, IDX_RIM_HEIGHT]]
        + cov_full[[IDX_FLOOR_ELEV, IDX_FLOOR_ELEV]]
        - 2.0 * cov_full[[IDX_RIM_HEIGHT, IDX_FLOOR_ELEV]])
    .max(0.0);
    let depth_std = depth_var.sqrt();

    // Exterior reference-plane vertical datum uncertainty, when the datum comes from the annulus plane rather than
    // the profile fit (whose datum uncertainty is already in the covariance).
    let plane_vert_std = if fit_datum {
        0.0
    } else {
        plane_rms / (n_plane_sectors.max(1) as f64).sqrt()
    };
    let rim_height_std = param_stds[IDX_RIM_HEIGHT].hypot(plane_vert_std);
    let floor_elevation_std = param_stds[IDX_FLOOR_ELEV].hypot(plane_vert_std);

    // Azimuthal rim-outline uncertainty combined into `radius_std` and `diameter_std` when `radius` is fitted.
    let radius_std = if final_active[IDX_RADIUS] {
        let r_azim_std = opt.radius * azimuthal_ln_rms / (n_plane_sectors.max(1) as f64).sqrt();
        param_stds[IDX_RADIUS].hypot(r_azim_std)
    } else {
        0.0
    };
    let diameter = 2.0 * opt.radius;
    let diameter_std = 2.0 * radius_std;

    let depth_to_diameter = if diameter > 0.0 {
        depth / diameter
    } else {
        0.0
    };
    let cov_depth_diam =
        2.0 * (cov_full[[IDX_RIM_HEIGHT, IDX_RADIUS]] - cov_full[[IDX_FLOOR_ELEV, IDX_RADIUS]]);
    let d_over_d_std = if depth > 0.0 && diameter > 0.0 {
        let rel_var = (depth_std / depth).powi(2) + (diameter_std / diameter).powi(2)
            - 2.0 * cov_depth_diam / (depth * diameter);
        depth_to_diameter * rel_var.max(0.0).sqrt()
    } else {
        0.0
    };

    Ok(MeasuredMorphometry {
        crater_id: input.id,
        lon_deg: input.lon_deg,
        lat_deg: input.lat_deg,
        morphology_type: input.morphology_type.clone(),
        diameter,
        diameter_std,
        radius: opt.radius,
        radius_std,
        rim_height: opt.rim_height,
        rim_height_std,
        rim_width: opt.rim_width,
        rim_width_std: param_stds[IDX_RIM_WIDTH],
        floor_elevation: opt.floor_elevation,
        floor_elevation_std,
        floor_radius: opt.floor_radius,
        floor_radius_std: param_stds[IDX_FLOOR_RADIUS],
        wall_curvature: opt.wall_curvature,
        wall_curvature_std: param_stds[IDX_WALL_CURV],
        floor_blend: opt.floor_blend,
        floor_blend_std: param_stds[IDX_FLOOR_BLEND],
        frac_ejrim: opt.frac_ejrim,
        frac_ejrim_std: param_stds[IDX_FRAC_EJRIM],
        ejprofile: opt.ejprofile,
        ejprofile_std: param_stds[IDX_EJPROFILE],
        depth,
        depth_std,
        depth_to_diameter,
        depth_to_diameter_std: d_over_d_std,
        peak_height: opt.peak_height,
        peak_height_std: param_stds[IDX_PEAK_HEIGHT],
        peak_width: opt.peak_width,
        peak_width_std: param_stds[IDX_PEAK_WIDTH],
        peak_ring_radius: opt.peak_ring_radius,
        peak_ring_radius_std: param_stds[IDX_PEAK_RING_RADIUS],
        floor_tilt: floor_tilt_deg,
        floor_tilt_std: floor_tilt_std_deg,
        floor_tilt_bearing: floor_tilt_bearing_deg,
        floor_tilt_bearing_std: floor_tilt_bearing_std_deg,
        scarp_radius: opt.scarp_radius,
        scarp_radius_std: param_stds[IDX_SCARP_RADIUS],
        scarp_height: opt.scarp_height,
        scarp_height_std: param_stds[IDX_SCARP_HEIGHT],
        scarp_width: opt.scarp_width,
        scarp_width_std: param_stds[IDX_SCARP_WIDTH],
        rms_misfit,
        rms_misfit_rel,
        reference_plane: plane,
        plane_rms,
        n_faces,
        n_tagged_faces,
        converged: best.converged,
        radial_bins: Array1::from_vec(binned.r),
        binned_elevation: Array1::from_vec(binned.h),
        binned_std: Array1::from_vec(binned.std),
        fitted_profile: Array1::from_vec(fitted_vec),
    })
}

/// Measure all morphometric parameters of a single crater on an extracted [`CountingRegionView`].
pub fn measure_crater_morphometry_region(
    region: &CountingRegionView<'_>,
    input: &MorphometryCraterInput,
    options: &MorphometryMeasureOptions,
) -> Result<MeasuredMorphometry> {
    let n_face = region.face_elevation.len();
    if region.face_distance.len() != n_face
        || region.face_bearing.len() != n_face
        || region.face_area.len() != n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "region face_elevation, face_distance, face_bearing, and face_area must have identical lengths".into(),
        ));
    }
    if let Some(ids) = region.crater_id
        && ids.nrows() != n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "region crater_id row count must match face_elevation length".into(),
        ));
    }

    let bearing_rad: Vec<f64> = region.face_bearing.iter().map(|b| b.to_radians()).collect();
    let (px, py): (Vec<f64>, Vec<f64>) = match (region.face_proj_x, region.face_proj_y) {
        (Some(x), Some(y)) => {
            if x.len() != n_face || y.len() != n_face {
                return Err(CratermakerError::DimensionMismatch(
                    "region face_proj_x and face_proj_y must match face_elevation length".into(),
                ));
            }
            (x.to_vec(), y.to_vec())
        }
        _ => (0..n_face)
            .map(|i| {
                let d = region.face_distance[i];
                let b = bearing_rad[i];
                (d * b.sin(), d * b.cos())
            })
            .collect::<Vec<_>>()
            .into_iter()
            .unzip(),
    };

    let mut n_tagged = 0usize;
    let mut has_tag_on_face = vec![false; n_face];
    if options.use_tags
        && let Some(id_target) = input.id
        && id_target != 0
        && let Some(ids) = region.crater_id
    {
        for (f, has_tag) in has_tag_on_face.iter_mut().enumerate() {
            if ids.row(f).iter().any(|&v| v == id_target) {
                *has_tag = true;
                n_tagged += 1;
            }
        }
    }
    if options.require_tags && n_tagged == 0 {
        return Err(CratermakerError::NotFound(
            "no surface faces carry the requested crater_id tag".into(),
        ));
    }

    let r_tag_cut = TAG_EXTENT * input.initial.radius;
    let interior_valid: Vec<bool> = (0..n_face)
        .map(|f| {
            if n_tagged > 0 && options.use_tags && region.face_distance[f] <= r_tag_cut {
                has_tag_on_face[f]
            } else {
                true
            }
        })
        .collect();

    let z_vec = region.face_elevation.to_vec();
    let area_vec = region.face_area.to_vec();
    let dist_vec = region.face_distance.to_vec();

    if options.fast {
        let pre_ds: Option<Vec<f64>> = region.desloped_face_elevation.map(|a| a.to_vec());
        let has_xy = region.face_proj_x.is_some() && region.face_proj_y.is_some();
        return measure_crater_fast_from_slices(
            input,
            &px,
            &py,
            &z_vec,
            &area_vec,
            &dist_vec,
            &bearing_rad,
            &interior_valid,
            pre_ds.as_deref(),
            has_xy,
            n_tagged,
            region.pix,
        );
    }

    measure_crater_from_slices(
        input,
        options,
        &px,
        &py,
        &z_vec,
        &area_vec,
        &dist_vec,
        &bearing_rad,
        &interior_valid,
        n_tagged,
        region.pix,
    )
}

/// Locate the nearest allowed face to `(lon1_rad, lat1_rad)` using greedy connectivity descent
/// with linear-scan fallback if disconnected or outside `2 * r_init`.
#[allow(clippy::too_many_arguments)]
fn find_seed_face(
    lon1: f64,
    lat1: f64,
    sin_lat1: f64,
    cos_lat1: f64,
    r_init: f64,
    hint: Option<usize>,
    face_lon: &[f64],
    face_lat: &[f64],
    face_face: &[i64],
    ff_ncols: usize,
    allowed: Option<&[bool]>,
    surface_radius: f64,
) -> Option<usize> {
    let n_face = face_lon.len();
    if n_face == 0 {
        return None;
    }
    let dist_of = |f: usize| -> f64 {
        point_distance_bearing_proj(
            lon1,
            lat1,
            sin_lat1,
            cos_lat1,
            face_lon[f],
            face_lat[f],
            surface_radius,
        )
        .0
    };
    let is_ok = |f: usize| -> bool { f < n_face && allowed.is_none_or(|m| m[f]) };

    let start = hint
        .filter(|&f| is_ok(f))
        .or_else(|| (0..n_face).find(|&f| is_ok(f)))?;

    let mut curr = start;
    let mut best_d = dist_of(curr);
    for _ in 0..n_face {
        let mut improved = false;
        let row = &face_face[curr * ff_ncols..(curr + 1) * ff_ncols];
        for &nb_raw in row {
            if nb_raw < 0 {
                continue;
            }
            let nb = nb_raw as usize;
            if !is_ok(nb) {
                continue;
            }
            let d = dist_of(nb);
            if d < best_d {
                best_d = d;
                curr = nb;
                improved = true;
            }
        }
        if !improved {
            break;
        }
    }

    if best_d <= 1.5 * r_init {
        return Some(curr);
    }

    // Fallback linear scan in case `face_face` had disconnected islands or superdomain boundary jumps.
    (0..n_face)
        .filter(|&f| is_ok(f))
        .min_by(|&a, &b| dist_of(a).total_cmp(&dist_of(b)))
}

/// Measure morphometric parameters for a batch of craters in parallel directly on global surface arrays
/// (`face_lon` and `face_lat` in degrees, matching [`super::tally_craters`]) without constructing `LocalSurface` objects.
#[allow(clippy::too_many_arguments)]
pub fn measure_craters_morphometry_global(
    craters: &[MorphometryCraterInput],
    options: &MorphometryMeasureOptions,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_id_csr: Option<(&[u64], &[u64])>,
    allowed_faces: Option<ArrayView1<'_, i64>>,
    surface_radius: f64,
) -> Result<Vec<Option<MeasuredMorphometry>>> {
    measure_craters_morphometry_global_cancellable(
        craters,
        options,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        crater_id_csr,
        allowed_faces,
        surface_radius,
        None,
    )
}

/// Measure morphometric parameters for a batch of craters in parallel directly from `RaggedFaceData`
/// without packing CSR arrays.
#[allow(clippy::too_many_arguments)]
pub fn measure_craters_morphometry_ragged(
    craters: &[MorphometryCraterInput],
    options: &MorphometryMeasureOptions,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: Option<&crate::surface::ragged::RaggedFaceData>,
    allowed_faces: Option<ArrayView1<'_, i64>>,
    surface_radius: f64,
) -> Result<Vec<Option<MeasuredMorphometry>>> {
    measure_craters_morphometry_ragged_cancellable(
        craters,
        options,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        crater_tags,
        allowed_faces,
        surface_radius,
        None,
    )
}

/// Cancellable variant of [`measure_craters_morphometry_ragged`].
#[allow(clippy::too_many_arguments)]
pub fn measure_craters_morphometry_ragged_cancellable(
    craters: &[MorphometryCraterInput],
    options: &MorphometryMeasureOptions,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: Option<&crate::surface::ragged::RaggedFaceData>,
    allowed_faces: Option<ArrayView1<'_, i64>>,
    surface_radius: f64,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<Option<MeasuredMorphometry>>> {
    let n_face = face_elevation.len();
    let lists_opt = match crater_tags {
        Some(tags) => {
            if tags.n_face() != n_face {
                return Err(CratermakerError::DimensionMismatch(
                    "crater_tags.n_face() must match face_elevation length".into(),
                ));
            }
            Some(tags.u64_lists()?)
        }
        None => None,
    };
    let has_any_tags = lists_opt.is_some_and(|lists| lists.iter().any(|v| !v.is_empty()));
    measure_craters_morphometry_with_tags(
        craters,
        options,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        has_any_tags,
        |f| lists_opt.map_or(&[][..], |lists| lists[f].as_slice()),
        allowed_faces,
        surface_radius,
        cancel,
    )
}

/// Cancellable variant of [`measure_craters_morphometry_global`].
#[allow(clippy::too_many_arguments)]
pub fn measure_craters_morphometry_global_cancellable(
    craters: &[MorphometryCraterInput],
    options: &MorphometryMeasureOptions,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_id_csr: Option<(&[u64], &[u64])>,
    allowed_faces: Option<ArrayView1<'_, i64>>,
    surface_radius: f64,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<Option<MeasuredMorphometry>>> {
    let n_face = face_elevation.len();
    if let Some((offsets, values)) = crater_id_csr {
        if offsets.len() != n_face + 1 {
            return Err(CratermakerError::DimensionMismatch(
                "crater_id_offsets length must equal n_face + 1".into(),
            ));
        }
        let n_val = values.len() as u64;
        if offsets.last().is_some_and(|&end| end > n_val) || offsets.windows(2).any(|w| w[1] < w[0])
        {
            return Err(CratermakerError::DataCorruption(
                "crater_id_offsets must be monotonic and bounded by crater_id_values.len()".into(),
            ));
        }
    }
    let has_any_tags = crater_id_csr.is_some_and(|(_, values)| !values.is_empty());
    measure_craters_morphometry_with_tags(
        craters,
        options,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        has_any_tags,
        |f| match crater_id_csr {
            Some((offsets, values)) => {
                let s = offsets[f] as usize;
                let e = offsets[f + 1] as usize;
                &values[s..e]
            }
            None => &[],
        },
        allowed_faces,
        surface_radius,
        cancel,
    )
}

#[allow(clippy::too_many_arguments)]
fn measure_craters_morphometry_with_tags<'a>(
    craters: &[MorphometryCraterInput],
    options: &MorphometryMeasureOptions,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    has_any_tags: bool,
    face_tags: impl Fn(usize) -> &'a [u64],
    allowed_faces: Option<ArrayView1<'_, i64>>,
    surface_radius: f64,
    cancel: Option<&AtomicBool>,
) -> Result<Vec<Option<MeasuredMorphometry>>> {
    check_cancelled(cancel)?;
    if craters.is_empty() {
        return Ok(Vec::new());
    }
    let n_face = face_elevation.len();
    if face_area.len() != n_face
        || face_lon.len() != n_face
        || face_lat.len() != n_face
        || face_face_connectivity.nrows() != n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "global surface arrays must all match n_face".into(),
        ));
    }

    let elev_cow = face_elevation.as_standard_layout();
    let area_cow = face_area.as_standard_layout();
    let lon_cow = face_lon.as_standard_layout();
    let lat_cow = face_lat.as_standard_layout();
    let ff_cow = face_face_connectivity.as_standard_layout();

    let elev_slice = elev_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_elevation".into()))?;
    let area_slice = area_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_area".into()))?;
    let lon_slice = lon_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_lon".into()))?;
    let lat_slice = lat_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_lat".into()))?;
    let ff_slice = ff_cow.as_slice().ok_or_else(|| {
        CratermakerError::InvalidInput("non-contiguous face_face_connectivity".into())
    })?;
    let ff_ncols = ff_cow.ncols();

    let allowed_mask: Option<Vec<bool>> = if let Some(sub) = allowed_faces {
        let mut mask = vec![false; n_face];
        for &f_raw in sub.iter() {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "allowed face index {f_raw} out of range [0, {n_face})"
                )));
            }
            mask[f_raw as usize] = true;
        }
        Some(mask)
    } else {
        None
    };

    // Single linear pass over per-face tags to collect tagged faces for all requested crater IDs.
    let n_craters = craters.len();
    let mut tagged_faces: Vec<Vec<usize>> = vec![Vec::new(); n_craters];
    if options.use_tags && has_any_tags {
        let mut id_to_slots: FxHashMap<u64, Vec<usize>> =
            FxHashMap::with_capacity_and_hasher(n_craters * 2, Default::default());
        for (k, c) in craters.iter().enumerate() {
            if let Some(id) = c.id
                && id != 0
            {
                id_to_slots.entry(id).or_default().push(k);
            }
        }
        if !id_to_slots.is_empty() {
            for f in 0..n_face {
                if let Some(mask) = &allowed_mask
                    && !mask[f]
                {
                    continue;
                }
                for &id in face_tags(f) {
                    if id == 0 {
                        continue;
                    }
                    if let Some(slots) = id_to_slots.get(&id) {
                        for &k in slots {
                            if tagged_faces[k].last() != Some(&f) {
                                tagged_faces[k].push(f);
                            }
                        }
                    }
                }
            }
        }
    }

    let max_mult = if options.fast {
        EXTERIOR_PLANE_OUTER.max(TAG_EXTENT)
    } else {
        options
            .fit_range
            .1
            .max(options.plane_annulus.1)
            .max(TAG_EXTENT)
    };
    let min_gathered = if options.fast { 4 } else { 16 };

    craters
        .par_iter()
        .enumerate()
        .map(|(k, crater)| -> Result<Option<MeasuredMorphometry>> {
            if k & 0x1F == 0 {
                check_cancelled(cancel)?;
            }
            let r_init = crater.initial.radius;
            if !(r_init > 0.0 && r_init.is_finite()) {
                return Ok(None);
            }

            let tags_k = &tagged_faces[k];
            if options.require_tags && tags_k.is_empty() {
                return Ok(None);
            }

            let lon1 = crater.lon_deg.to_radians();
            let lat1 = crater.lat_deg.to_radians();
            let (sin_lat1, cos_lat1) = lat1.sin_cos();

            // Seed faces for BFS: either all surviving tagged faces or the nearest allowed face.
            let seed_list: Vec<usize> = if !tags_k.is_empty() {
                tags_k.clone()
            } else {
                match find_seed_face(
                    lon1,
                    lat1,
                    sin_lat1,
                    cos_lat1,
                    r_init,
                    crater.seed_face,
                    lon_slice,
                    lat_slice,
                    ff_slice,
                    ff_ncols,
                    allowed_mask.as_deref(),
                    surface_radius,
                ) {
                    Some(sf) => vec![sf],
                    None => return Ok(None),
                }
            };

            let mut seed_area_sum = 0.0;
            let mut seed_area_cnt = 0usize;
            for &f in &seed_list {
                let a = area_slice[f];
                if a > 0.0 && a.is_finite() {
                    seed_area_sum += a;
                    seed_area_cnt += 1;
                }
            }
            let local_pix = if seed_area_cnt > 0 {
                (seed_area_sum / seed_area_cnt as f64).sqrt()
            } else {
                0.0
            };

            let outer_r = max_mult * r_init;
            let search_r = outer_r + 3.0 * local_pix;

            // Gather `(global_face_idx, px, py, dist, bearing_rad, has_tag)` deterministically via BFS.
            let mut gathered: Vec<(usize, f64, f64, f64, f64, bool)> =
                Vec::with_capacity(seed_list.len() * 4);

            BFS_MARKS.with(|cell| {
                let mut guard = cell.borrow_mut();
                let (marks, gen_id) = &mut *guard;
                if marks.len() < n_face {
                    marks.resize(n_face, 0);
                }
                if *gen_id == u32::MAX {
                    marks.fill(0);
                    *gen_id = 1;
                } else {
                    *gen_id += 1;
                }
                let stamp = *gen_id;

                let has_tags = !tags_k.is_empty();
                let mut queue: VecDeque<(usize, f64)> =
                    VecDeque::with_capacity(seed_list.len() * 2);

                for &f in &seed_list {
                    if marks[f] == stamp {
                        continue;
                    }
                    marks[f] = stamp;
                    let (d, b_rad, x, y) = point_distance_bearing_proj(
                        lon1,
                        lat1,
                        sin_lat1,
                        cos_lat1,
                        lon_slice[f],
                        lat_slice[f],
                        surface_radius,
                    );
                    queue.push_back((f, d));
                    if d <= outer_r {
                        gathered.push((f, x, y, d, b_rad, has_tags));
                    }
                }

                while let Some((curr_f, curr_d)) = queue.pop_front() {
                    let row = &ff_slice[curr_f * ff_ncols..(curr_f + 1) * ff_ncols];
                    for &nb_raw in row {
                        if nb_raw < 0 {
                            continue;
                        }
                        let nb = nb_raw as usize;
                        if nb >= n_face || marks[nb] == stamp {
                            continue;
                        }
                        if let Some(mask) = &allowed_mask
                            && !mask[nb]
                        {
                            continue;
                        }
                        marks[nb] = stamp;
                        let (d_nb, b_nb, x_nb, y_nb) = point_distance_bearing_proj(
                            lon1,
                            lat1,
                            sin_lat1,
                            cos_lat1,
                            lon_slice[nb],
                            lat_slice[nb],
                            surface_radius,
                        );
                        if d_nb <= outer_r {
                            gathered.push((nb, x_nb, y_nb, d_nb, b_nb, false));
                        }
                        if d_nb <= search_r || d_nb < curr_d {
                            queue.push_back((nb, d_nb));
                        }
                    }
                }
            });

            if gathered.len() < min_gathered {
                return Ok(None);
            }
            // Sort by global face index for deterministic floating-point reductions regardless of BFS order.
            gathered.sort_unstable_by_key(|item| item.0);

            let n_loc = gathered.len();
            let mut px = Vec::with_capacity(n_loc);
            let mut py = Vec::with_capacity(n_loc);
            let mut z_raw = Vec::with_capacity(n_loc);
            let mut area = Vec::with_capacity(n_loc);
            let mut dist = Vec::with_capacity(n_loc);
            let mut bearing_rad = Vec::with_capacity(n_loc);
            let mut interior_valid = Vec::with_capacity(n_loc);

            let n_tagged = tags_k.len();
            let r_tag_cut = TAG_EXTENT * r_init;
            for &(f, x, y, d, b_rad, is_tagged) in &gathered {
                px.push(x);
                py.push(y);
                z_raw.push(elev_slice[f]);
                area.push(area_slice[f]);
                dist.push(d);
                bearing_rad.push(b_rad);
                let ok = if n_tagged > 0 && options.use_tags && d <= r_tag_cut {
                    is_tagged
                } else {
                    true
                };
                interior_valid.push(ok);
            }

            if options.fast {
                return Ok(measure_crater_fast_from_slices(
                    crater,
                    &px,
                    &py,
                    &z_raw,
                    &area,
                    &dist,
                    &bearing_rad,
                    &interior_valid,
                    None,
                    true,
                    n_tagged,
                    local_pix,
                )
                .ok());
            }

            Ok(measure_crater_from_slices(
                crater,
                options,
                &px,
                &py,
                &z_raw,
                &area,
                &dist,
                &bearing_rad,
                &interior_valid,
                n_tagged,
                local_pix,
            )
            .ok())
        })
        .collect()
}

/// Fast single-crater morphometry evaluation via localized BFS around `seed_face` (`O(local_faces)`).
///
/// Unlike [`measure_craters_morphometry_global`], this never scans global `crater_id` buffers across
/// the entire mesh; instead it expands from `seed_face` (e.g. from a KD-tree query) out to
/// `max(fit_range.1, plane_annulus.1, 1.5) * r_init` and queries `crater_tags` only on visited faces.
#[allow(clippy::too_many_arguments)]
pub fn measure_single_crater_morphometry_bfs(
    crater: &MorphometryCraterInput,
    options: &MorphometryMeasureOptions,
    seed_face: usize,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: Option<&crate::surface::ragged::RaggedFaceData>,
    surface_radius: f64,
) -> Result<MeasuredMorphometry> {
    measure_single_crater_morphometry_bfs_filtered(
        crater,
        options,
        seed_face,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        crater_tags,
        None,
        surface_radius,
    )
}

/// Variant of [`measure_single_crater_morphometry_bfs`] with an optional `allowed_faces` subset mask.
#[allow(clippy::too_many_arguments)]
pub fn measure_single_crater_morphometry_bfs_filtered(
    crater: &MorphometryCraterInput,
    options: &MorphometryMeasureOptions,
    seed_face: usize,
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: Option<&crate::surface::ragged::RaggedFaceData>,
    allowed_faces: Option<ArrayView1<'_, i64>>,
    surface_radius: f64,
) -> Result<MeasuredMorphometry> {
    let n_face = face_elevation.len();
    if seed_face >= n_face
        || face_area.len() != n_face
        || face_lon.len() != n_face
        || face_lat.len() != n_face
        || face_face_connectivity.nrows() != n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "surface array lengths or seed_face out of bounds".into(),
        ));
    }
    let r_init = crater.initial.radius;
    if !(r_init > 0.0 && r_init.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "initial crater radius must be positive and finite".into(),
        ));
    }

    let allowed_mask: Option<Vec<bool>> = if let Some(sub) = allowed_faces {
        let mut mask = vec![false; n_face];
        for &f_raw in sub.iter() {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "allowed face index {f_raw} out of range [0, {n_face})"
                )));
            }
            mask[f_raw as usize] = true;
        }
        Some(mask)
    } else {
        None
    };

    let elev_cow = face_elevation.as_standard_layout();
    let area_cow = face_area.as_standard_layout();
    let lon_cow = face_lon.as_standard_layout();
    let lat_cow = face_lat.as_standard_layout();
    let ff_cow = face_face_connectivity.as_standard_layout();

    let elev_slice = elev_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_elevation".into()))?;
    let area_slice = area_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_area".into()))?;
    let lon_slice = lon_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_lon".into()))?;
    let lat_slice = lat_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_lat".into()))?;
    let ff_slice = ff_cow.as_slice().ok_or_else(|| {
        CratermakerError::InvalidInput("non-contiguous face_face_connectivity".into())
    })?;
    let ff_ncols = ff_cow.ncols();

    let lon1 = crater.lon_deg.to_radians();
    let lat1 = crater.lat_deg.to_radians();
    let (sin_lat1, cos_lat1) = lat1.sin_cos();

    let seed_face = find_seed_face(
        lon1,
        lat1,
        sin_lat1,
        cos_lat1,
        r_init,
        Some(seed_face),
        lon_slice,
        lat_slice,
        ff_slice,
        ff_ncols,
        allowed_mask.as_deref(),
        surface_radius,
    )
    .ok_or_else(|| CratermakerError::NotFound("no allowed faces available around crater".into()))?;

    let local_pix = area_slice[seed_face].max(0.0).sqrt();
    let max_mult = if options.fast {
        EXTERIOR_PLANE_OUTER.max(TAG_EXTENT)
    } else {
        options
            .fit_range
            .1
            .max(options.plane_annulus.1)
            .max(TAG_EXTENT)
    };
    let min_gathered = if options.fast { 4 } else { 16 };
    let outer_r = max_mult * r_init;
    let search_r = outer_r + 3.5 * local_pix;
    let target_id = if options.use_tags {
        crater.id.filter(|&id| id != 0)
    } else {
        None
    };

    let mut gathered: Vec<(usize, f64, f64, f64, f64, bool)> = Vec::with_capacity(512);
    BFS_MARKS.with(|cell| {
        let mut guard = cell.borrow_mut();
        let (marks, gen_id) = &mut *guard;
        if marks.len() < n_face {
            marks.resize(n_face, 0);
        }
        if *gen_id == u32::MAX {
            marks.fill(0);
            *gen_id = 1;
        } else {
            *gen_id += 1;
        }
        let stamp = *gen_id;

        let mut queue: VecDeque<(usize, f64)> = VecDeque::with_capacity(256);
        marks[seed_face] = stamp;
        let (d0, b0, x0, y0) = point_distance_bearing_proj(
            lon1,
            lat1,
            sin_lat1,
            cos_lat1,
            lon_slice[seed_face],
            lat_slice[seed_face],
            surface_radius,
        );
        queue.push_back((seed_face, d0));
        if d0 <= outer_r {
            let tagged = match (crater_tags, target_id) {
                (Some(tags), Some(id)) => tags.face_has_u64(seed_face, id),
                _ => false,
            };
            gathered.push((seed_face, x0, y0, d0, b0, tagged));
        }

        while let Some((curr_f, curr_d)) = queue.pop_front() {
            let row = &ff_slice[curr_f * ff_ncols..(curr_f + 1) * ff_ncols];
            for &nb_raw in row {
                if nb_raw < 0 {
                    continue;
                }
                let nb = nb_raw as usize;
                if nb >= n_face || marks[nb] == stamp {
                    continue;
                }
                if let Some(mask) = &allowed_mask
                    && !mask[nb]
                {
                    continue;
                }
                marks[nb] = stamp;
                let (d_nb, b_nb, x_nb, y_nb) = point_distance_bearing_proj(
                    lon1,
                    lat1,
                    sin_lat1,
                    cos_lat1,
                    lon_slice[nb],
                    lat_slice[nb],
                    surface_radius,
                );
                if d_nb <= outer_r {
                    let tagged = match (crater_tags, target_id) {
                        (Some(tags), Some(id)) => tags.face_has_u64(nb, id),
                        _ => false,
                    };
                    gathered.push((nb, x_nb, y_nb, d_nb, b_nb, tagged));
                }
                if d_nb <= search_r || d_nb < curr_d {
                    queue.push_back((nb, d_nb));
                }
            }
        }
    });

    if gathered.len() < min_gathered {
        return Err(CratermakerError::InvalidInput(
            "too few faces around crater to measure morphometry".into(),
        ));
    }
    gathered.sort_unstable_by_key(|item| item.0);

    let r_tag_cut = TAG_EXTENT * r_init;
    let n_tagged = gathered
        .iter()
        .filter(|&&(_, _, _, d, _, t)| t && d <= r_tag_cut)
        .count();
    if options.require_tags && n_tagged == 0 {
        return Err(CratermakerError::NotFound(
            "no surface faces carry the requested crater_id tag".into(),
        ));
    }

    let n_loc = gathered.len();
    let mut px = Vec::with_capacity(n_loc);
    let mut py = Vec::with_capacity(n_loc);
    let mut z_raw = Vec::with_capacity(n_loc);
    let mut area = Vec::with_capacity(n_loc);
    let mut dist = Vec::with_capacity(n_loc);
    let mut bearing_rad = Vec::with_capacity(n_loc);
    let mut interior_valid = Vec::with_capacity(n_loc);

    for &(f, x, y, d, b_rad, is_tagged) in &gathered {
        px.push(x);
        py.push(y);
        z_raw.push(elev_slice[f]);
        area.push(area_slice[f]);
        dist.push(d);
        bearing_rad.push(b_rad);
        let ok = if n_tagged > 0 && options.use_tags && d <= r_tag_cut {
            is_tagged
        } else {
            true
        };
        interior_valid.push(ok);
    }

    if options.fast {
        return measure_crater_fast_from_slices(
            crater,
            &px,
            &py,
            &z_raw,
            &area,
            &dist,
            &bearing_rad,
            &interior_valid,
            None,
            true,
            n_tagged,
            local_pix,
        );
    }

    measure_crater_from_slices(
        crater,
        options,
        &px,
        &py,
        &z_raw,
        &area,
        &dist,
        &bearing_rad,
        &interior_valid,
        n_tagged,
        local_pix,
    )
}

/// Convenience wrapper around [`measure_single_crater_morphometry_bfs`] taking a [`crate::surface::grid::SurfaceGrid`]
/// and a flat `face_elevation` slice (`m`).
pub fn measure_single_crater_morphometry_on_grid(
    crater: &MorphometryCraterInput,
    options: &MorphometryMeasureOptions,
    seed_face: usize,
    face_elevation: &[f64],
    body_radius_m: f64,
    grid: &crate::surface::grid::SurfaceGrid,
    crater_tags: Option<&crate::surface::ragged::RaggedFaceData>,
) -> Result<MeasuredMorphometry> {
    let face_area_m2 = grid.face_area.mapv(|sr| sr * body_radius_m * body_radius_m);
    measure_single_crater_morphometry_bfs(
        crater,
        options,
        seed_face,
        ArrayView1::from(face_elevation),
        face_area_m2.view(),
        grid.face_lon.view(),
        grid.face_lat.view(),
        grid.face_face_connectivity.view(),
        crater_tags,
        body_radius_m,
    )
}

#[cfg(test)]
mod tests {
    use super::*;

    struct SyntheticRegion {
        pix: f64,
        area: Array1<f64>,
        elev: Array1<f64>,
        dist: Array1<f64>,
        bearing_deg: Array1<f64>,
        px: Array1<f64>,
        py: Array1<f64>,
        crater_id: Option<Array2<u64>>,
    }

    impl SyntheticRegion {
        fn build(
            crater: &BasicMoonCrater,
            max_r_mult: f64,
            pix: f64,
            plane: (f64, f64, f64),
            rim_warp_fn: impl Fn(f64) -> f64,
        ) -> Self {
            let max_r = max_r_mult * crater.radius;
            let n = (max_r / pix).ceil() as i64;
            let (gx, gy) = crater.floor_gradient();
            let blend_start = crater
                .floor_radius
                .clamp(0.0, crater.radius)
                .max(0.85 * crater.radius);

            let mut area = Vec::new();
            let mut elev = Vec::new();
            let mut dist = Vec::new();
            let mut bearing_deg = Vec::new();
            let mut px = Vec::new();
            let mut py = Vec::new();

            for ix in -n..=n {
                for iy in -n..=n {
                    let (x, y) = (ix as f64 * pix, iy as f64 * pix);
                    let d = x.hypot(y);
                    if d > max_r {
                        continue;
                    }
                    let b_rad = x.atan2(y).rem_euclid(TAU);
                    let plane_z = plane.0 * x + plane.1 * y + plane.2;
                    let ref_z = if crater.level_floor && d <= crater.radius {
                        let base_z = plane.2 + gx * x + gy * y;
                        let w = if crater.radius > blend_start {
                            smoothstep((d - blend_start) / (crater.radius - blend_start))
                        } else {
                            1.0
                        };
                        base_z + w * (plane_z - base_z)
                    } else {
                        plane_z
                    };
                    let s_theta = rim_warp_fn(b_rad);
                    let z = basicmoon_profile_one(d / s_theta, ref_z, crater, true, true);
                    area.push(pix * pix);
                    elev.push(z);
                    dist.push(d);
                    bearing_deg.push(b_rad.to_degrees());
                    px.push(x);
                    py.push(y);
                }
            }

            Self {
                pix,
                area: Array1::from_vec(area),
                elev: Array1::from_vec(elev),
                dist: Array1::from_vec(dist),
                bearing_deg: Array1::from_vec(bearing_deg),
                px: Array1::from_vec(px),
                py: Array1::from_vec(py),
                crater_id: None,
            }
        }

        fn view(&self) -> CountingRegionView<'_> {
            CountingRegionView {
                pix: self.pix,
                face_area: self.area.view(),
                face_elevation: self.elev.view(),
                face_distance: self.dist.view(),
                face_bearing: self.bearing_deg.view(),
                face_proj_x: Some(self.px.view()),
                face_proj_y: Some(self.py.view()),
                crater_id: self.crater_id.as_ref().map(|a| a.view()),
                desloped_face_elevation: None,
            }
        }
    }

    #[test]
    fn simple_crater_recovers_exact_rim_height_and_shape_from_wrong_initial_guess() {
        // Matches user's `sandbox/morphometry_rim_test.py` (`D = 1000 m`, `rim_height = 41 m`, no volume conservation)
        // placed on a tilted regional slope, while initialized from a generic nominal crater (`rim_height ~ 20 m`).
        let mut truth = MorphometryCraterInput::from_nominal(
            Some(42),
            0.0,
            0.0,
            1000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        truth.rim_height = 41.0;
        truth.floor_elevation = -114.22;
        truth.floor_radius = 95.0;
        truth.rim_width = 165.0;
        truth.wall_curvature = 0.28;
        truth.floor_blend = 0.52;
        truth.frac_ejrim = 0.34;
        truth.ejprofile = -2.85;

        let slope_plane = (0.025, -0.018, 312.5);
        let region = SyntheticRegion::build(&truth, 3.1, 8.0, slope_plane, |_| 1.0);

        // Deliberately pass a nominal un-customized initial guess whose rim_height/floor/ejecta differ strongly!
        let nominal_input = MorphometryCraterInput::from_nominal(
            Some(42),
            0.0,
            0.0,
            1000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        );

        let fit = measure_crater_morphometry_region(
            &region.view(),
            &nominal_input,
            &MorphometryMeasureOptions::default(),
        )
        .unwrap();

        assert!(fit.converged);
        assert!(
            (fit.rim_height - 41.0).abs() < 0.15,
            "rim_height {} vs 41.0",
            fit.rim_height
        );
        assert!(
            (fit.floor_elevation - truth.floor_elevation).abs() < 0.25,
            "floor_elevation {} vs {}",
            fit.floor_elevation,
            truth.floor_elevation
        );
        assert!(
            (fit.radius - 500.0).abs() < 1.5,
            "radius {} vs 500.0",
            fit.radius
        );
        assert!(
            (fit.rim_width - truth.rim_width).abs() < 3.0,
            "rim_width {} vs {}",
            fit.rim_width,
            truth.rim_width
        );
        assert!(
            (fit.floor_radius - truth.floor_radius).abs() < 3.0,
            "floor_radius {} vs {}",
            fit.floor_radius,
            truth.floor_radius
        );
        assert!(
            (fit.wall_curvature - truth.wall_curvature).abs() < 0.03,
            "wall_curvature {} vs {}",
            fit.wall_curvature,
            truth.wall_curvature
        );
        assert!(
            (fit.floor_blend - truth.floor_blend).abs() < 0.04,
            "floor_blend {} vs {}",
            fit.floor_blend,
            truth.floor_blend
        );
        assert!(
            (fit.frac_ejrim - truth.frac_ejrim).abs() < 0.03,
            "frac_ejrim {} vs {}",
            fit.frac_ejrim,
            truth.frac_ejrim
        );
        assert!(
            (fit.ejprofile - truth.ejprofile).abs() < 0.08,
            "ejprofile {} vs {}",
            fit.ejprofile,
            truth.ejprofile
        );
        assert!((fit.reference_plane.0 - slope_plane.0).abs() < 2e-4);
        assert!((fit.reference_plane.1 - slope_plane.1).abs() < 2e-4);
        assert!((fit.reference_plane.2 - slope_plane.2).abs() < 0.15);
        assert!(
            fit.rms_misfit_rel < 2e-3,
            "rms_misfit_rel = {}",
            fit.rms_misfit_rel
        );
    }

    #[test]
    fn complex_crater_recovers_central_peak_and_tilted_floor() {
        let mut truth = MorphometryCraterInput::from_nominal(
            Some(7),
            12.0,
            -8.0,
            50_000.0,
            Some("complex"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        truth.rim_height = 1050.0;
        truth.floor_elevation = -2350.0;
        truth.floor_radius = 12_500.0;
        truth.rim_width = 4_800.0;
        truth.peak_height = 920.0;
        truth.peak_width = 2_100.0;
        truth.peak_ring_radius = 0.0;
        truth.level_floor = true;
        truth.floor_tilt = 2.1;
        truth.floor_tilt_bearing = 65.0;

        let region = SyntheticRegion::build(&truth, 3.0, 400.0, (0.015, -0.010, -500.0), |_| 1.0);
        let nominal_input = MorphometryCraterInput::from_nominal(
            Some(7),
            12.0,
            -8.0,
            50_000.0,
            Some("complex"),
            LUNAR_TRANSITION_DIAMETER,
        );

        let fit = measure_crater_morphometry_region(
            &region.view(),
            &nominal_input,
            &MorphometryMeasureOptions::default(),
        )
        .unwrap();

        assert!(
            (fit.rim_height - truth.rim_height).abs() < 12.0,
            "rim_height {} vs {}",
            fit.rim_height,
            truth.rim_height
        );
        assert!(
            (fit.floor_elevation - truth.floor_elevation).abs() < 15.0,
            "floor_elevation {} vs {}",
            fit.floor_elevation,
            truth.floor_elevation
        );
        assert!(
            (fit.peak_height - truth.peak_height).abs() < 25.0,
            "peak_height {} vs {}",
            fit.peak_height,
            truth.peak_height
        );
        assert!(
            (fit.peak_width - truth.peak_width).abs() < 120.0,
            "peak_width {} vs {}",
            fit.peak_width,
            truth.peak_width
        );
        assert!(
            (fit.floor_tilt - truth.floor_tilt).abs() < 0.08,
            "floor_tilt {} vs {}",
            fit.floor_tilt,
            truth.floor_tilt
        );
        assert!(
            (fit.floor_tilt_bearing - truth.floor_tilt_bearing).abs() < 2.0,
            "floor_tilt_bearing {} vs {}",
            fit.floor_tilt_bearing,
            truth.floor_tilt_bearing
        );
    }

    #[test]
    fn raised_terrain_in_plane_annulus_does_not_shift_datum() {
        // Issue #212: the crater sits in a regional low, and the terrain under the default `(2.4, 3.0) R` plane
        // annulus stands well above the crater's own surroundings. The datum must follow the crater's exterior,
        // not the annulus.
        let mut truth = MorphometryCraterInput::from_nominal(
            Some(212),
            0.0,
            0.0,
            50_000.0,
            Some("complex"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        truth.rim_height = 400.0;
        truth.floor_elevation = -3000.0;
        truth.peak_height = 0.0;
        truth.level_floor = false;

        let datum = -700.0;
        let mut region = SyntheticRegion::build(&truth, 3.1, 400.0, (0.0, 0.0, datum), |_| 1.0);
        let r = truth.radius;
        for (z, &d) in region.elev.iter_mut().zip(region.dist.iter()) {
            *z += 800.0 * smoothstep((d - 2.5 * r) / (0.1 * r));
        }

        let nominal_input = MorphometryCraterInput::from_nominal(
            Some(212),
            0.0,
            0.0,
            50_000.0,
            Some("complex"),
            LUNAR_TRANSITION_DIAMETER,
        );
        let fit = measure_crater_morphometry_region(
            &region.view(),
            &nominal_input,
            &MorphometryMeasureOptions::default(),
        )
        .unwrap();

        assert!(
            (fit.reference_plane.2 - datum).abs() < 25.0,
            "datum {} vs {}",
            fit.reference_plane.2,
            datum
        );
        assert!(
            (fit.rim_height - truth.rim_height).abs() < 40.0,
            "rim_height {} vs {}",
            fit.rim_height,
            truth.rim_height
        );
        assert!(
            (fit.floor_elevation - truth.floor_elevation).abs() < 40.0,
            "floor_elevation {} vs {}",
            fit.floor_elevation,
            truth.floor_elevation
        );
        assert!(
            (fit.radius - r).abs() < 0.02 * r,
            "radius {} vs {}",
            fit.radius,
            r
        );
    }

    /// Deterministic, spatially uncorrelated Laplace-distributed roughness of scale `b` for face `i`.
    fn laplace_roughness(i: usize, b: f64) -> f64 {
        let mut z = (i as u64).wrapping_add(0x9E37_79B9_7F4A_7C15);
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^= z >> 31;
        let u = ((z >> 11) as f64 + 0.5) / (1u64 << 53) as f64 - 0.5;
        -b * u.signum() * (1.0 - 2.0 * u.abs()).ln()
    }

    fn rough_complex_crater_region(massif_height: f64) -> (BasicMoonCrater, SyntheticRegion) {
        let mut truth = MorphometryCraterInput::from_nominal(
            Some(5),
            0.0,
            0.0,
            50_000.0,
            Some("complex"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        truth.rim_height = 400.0;
        truth.floor_elevation = -3000.0;
        truth.floor_radius = 11_000.0;
        truth.peak_height = 0.0;
        truth.level_floor = false;
        let mut region = SyntheticRegion::build(&truth, 3.1, 400.0, (0.0, 0.0, 0.0), |_| 1.0);
        // An off-center massif on one side of the floor: its azimuthal average is much lower than its summit.
        let (mx, my, mw) = (0.12 * truth.radius, 0.0, 0.05 * truth.radius);
        for (i, z) in region.elev.iter_mut().enumerate() {
            let (x, y) = (region.px[i], region.py[i]);
            let massif = massif_height * (-((x - mx).powi(2) + (y - my).powi(2)) / (mw * mw)).exp();
            *z += laplace_roughness(i, 50.0) + massif;
        }
        (truth, region)
    }

    fn measure_nominal_complex(region: &SyntheticRegion) -> MeasuredMorphometry {
        let nominal_input = MorphometryCraterInput::from_nominal(
            Some(5),
            0.0,
            0.0,
            50_000.0,
            Some("complex"),
            LUNAR_TRANSITION_DIAMETER,
        );
        measure_crater_morphometry_region(
            &region.view(),
            &nominal_input,
            &MorphometryMeasureOptions::default(),
        )
        .unwrap()
    }

    #[test]
    fn rough_peakless_floor_reports_no_peak() {
        // Symmetric floor roughness raises the upper tail of the face excesses as much as it lowers the lower tail;
        // it must not be mistaken for a patchy central peak.
        let (truth, region) = rough_complex_crater_region(0.0);
        let fit = measure_nominal_complex(&region);
        assert_eq!(fit.peak_height, 0.0, "peak_height {}", fit.peak_height);
        assert!(
            (fit.floor_elevation - truth.floor_elevation).abs() < 40.0,
            "floor_elevation {} vs {}",
            fit.floor_elevation,
            truth.floor_elevation
        );
    }

    #[test]
    fn patchy_massif_on_rough_floor_is_detected() {
        // Detection only: the patchy estimator reports the 98th percentile of the peak-zone faces, which sits
        // below the summit of a massif covering only a few percent of them.
        let (_, region) = rough_complex_crater_region(600.0);
        let fit = measure_nominal_complex(&region);
        assert!(fit.peak_height > 100.0, "peak_height {}", fit.peak_height);
    }

    #[test]
    fn lobate_rim_warping_prevents_crest_smearing() {
        let truth = MorphometryCraterInput::from_nominal(
            Some(99),
            0.0,
            0.0,
            4_000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;

        // Strong polygonal rim outline (`+/- 8%` radial modulation at k = 3 and k = 5).
        let region = SyntheticRegion::build(&truth, 3.0, 30.0, (0.0, 0.0, 0.0), |theta| {
            (0.06 * (3.0 * theta).cos() - 0.04 * (5.0 * theta).sin()).exp()
        });
        let input = MorphometryCraterInput {
            id: Some(99),
            lon_deg: 0.0,
            lat_deg: 0.0,
            seed_face: None,
            morphology_type: "simple".into(),
            initial: truth,
        };

        let warped = measure_crater_morphometry_region(
            &region.view(),
            &input,
            &MorphometryMeasureOptions {
                warp_to_rim: true,
                ..Default::default()
            },
        )
        .unwrap();
        let unwarped = measure_crater_morphometry_region(
            &region.view(),
            &input,
            &MorphometryMeasureOptions {
                warp_to_rim: false,
                ..Default::default()
            },
        )
        .unwrap();

        assert!(
            (warped.rim_height - truth.rim_height).abs() < 1.5,
            "warped rim_height {} vs {}",
            warped.rim_height,
            truth.rim_height
        );
        assert!(
            warped.rms_misfit < 0.35 * unwarped.rms_misfit,
            "expected rim warping to sharply reduce misfit: {} vs {}",
            warped.rms_misfit,
            unwarped.rms_misfit
        );
    }

    #[test]
    fn cookie_cut_tags_and_fit_vars_pinning_work() {
        let truth = MorphometryCraterInput::from_nominal(
            Some(500),
            0.0,
            0.0,
            2_000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        let mut region = SyntheticRegion::build(&truth, 3.0, 20.0, (0.0, 0.0, 0.0), |_| 1.0);
        let nf = region.elev.len();
        let mut tags = Array2::<u64>::zeros((nf, 1));

        // Punch a deep 400-m younger crater pit into the eastern rim `(x = 950, y = 0)` and strip
        // `500`'s tag there, simulating `save_observed=True` cookie-cutting.
        for i in 0..nf {
            let d_young = (region.px[i] - 950.0).hypot(region.py[i]);
            if d_young <= 350.0 {
                region.elev[i] -= 220.0;
                tags[[i, 0]] = 501;
            } else if region.dist[i] <= TAG_EXTENT * truth.radius {
                tags[[i, 0]] = 500;
            }
        }
        region.crater_id = Some(tags);

        let input = MorphometryCraterInput::from_nominal(
            Some(500),
            0.0,
            0.0,
            2_000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        );

        let fit_tagged = measure_crater_morphometry_region(
            &region.view(),
            &input,
            &MorphometryMeasureOptions {
                use_tags: true,
                fit_rim: false,
                fit_vars: Some(vec!["rim_height".into(), "floor_elevation".into()]),
                ..Default::default()
            },
        )
        .unwrap();

        assert_eq!(fit_tagged.radius, input.initial.radius);
        assert_eq!(fit_tagged.radius_std, 0.0);
        assert!((fit_tagged.rim_height - truth.rim_height).abs() < 1.0);
        assert!((fit_tagged.floor_elevation - truth.floor_elevation).abs() < 1.5);
    }

    #[test]
    fn global_batch_bfs_tagged_and_untagged_measurement() {
        use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
        use crate::surface::meshgen::build_icosphere_voronoi;

        let sphere_r = 100_000.0;
        let mesh = build_icosphere_voronoi(5, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity).unwrap();
        let grid = SurfaceGrid::from_topology(
            Array1::from(mesh.node_lon),
            Array1::from(mesh.node_lat),
            fnc,
        )
        .unwrap();

        let n_face = grid.n_face;
        let face_area = &grid.face_area * (sphere_r * sphere_r);

        // Place two craters on opposite hemispheres: crater 1 (tagged) at (0, 0), crater 2 (untagged) at (180, 0).
        let mut c1_truth = MorphometryCraterInput::from_nominal(
            Some(1001),
            0.0,
            0.0,
            24_000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        c1_truth.rim_height = 520.0;
        c1_truth.floor_elevation = -2100.0;

        let mut c2_truth = MorphometryCraterInput::from_nominal(
            Some(1002),
            180.0,
            0.0,
            24_000.0,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        )
        .initial;
        c2_truth.rim_height = 430.0;
        c2_truth.floor_elevation = -1950.0;

        let mut elev = Array1::<f64>::zeros(n_face);
        let mut offsets = vec![0u64; n_face + 1];
        let mut values = Vec::<u64>::new();

        for f in 0..n_face {
            let (d1, _, _, _) = point_distance_bearing_proj(
                0.0,
                0.0,
                0.0,
                1.0,
                grid.face_lon[f],
                grid.face_lat[f],
                sphere_r,
            );
            let (d2, _, _, _) = point_distance_bearing_proj(
                std::f64::consts::PI,
                0.0,
                0.0,
                1.0,
                grid.face_lon[f],
                grid.face_lat[f],
                sphere_r,
            );
            elev[f] += basicmoon_profile_one(d1, 0.0, &c1_truth, true, true);
            elev[f] += basicmoon_profile_one(d2, 0.0, &c2_truth, true, true);
            if d1 <= TAG_EXTENT * c1_truth.radius {
                values.push(1001);
            }
            offsets[f + 1] = values.len() as u64;
        }

        let inputs = vec![
            MorphometryCraterInput::from_nominal(
                Some(1001),
                0.0,
                0.0,
                24_000.0,
                Some("simple"),
                LUNAR_TRANSITION_DIAMETER,
            ),
            MorphometryCraterInput::from_nominal(
                None,
                180.0,
                0.0,
                24_000.0,
                Some("simple"),
                LUNAR_TRANSITION_DIAMETER,
            ),
        ];

        let batch = measure_craters_morphometry_global(
            &inputs,
            &MorphometryMeasureOptions::default(),
            elev.view(),
            face_area.view(),
            grid.face_lon.view(),
            grid.face_lat.view(),
            grid.face_face_connectivity.view(),
            Some((&offsets, &values)),
            None,
            sphere_r,
        )
        .unwrap();

        assert_eq!(batch.len(), 2);
        let m1 = batch[0].as_ref().unwrap();
        let m2 = batch[1].as_ref().unwrap();
        assert!(m1.n_tagged_faces > 0);
        assert_eq!(m2.n_tagged_faces, 0);
        assert!(
            (m1.rim_height - 520.0).abs() < 15.0,
            "m1 hr={}",
            m1.rim_height
        );
        assert!(
            (m1.floor_elevation - (-2100.0)).abs() < 25.0,
            "m1 hf={}",
            m1.floor_elevation
        );
        assert!(
            (m2.rim_height - 430.0).abs() < 15.0,
            "m2 hr={}",
            m2.rim_height
        );
        assert!(
            (m2.floor_elevation - (-1950.0)).abs() < 25.0,
            "m2 hf={}",
            m2.floor_elevation
        );
    }

    #[test]
    fn degraded_or_breached_rim_fast_returns_zero_not_nan() {
        let r_init = 500.0_f64;
        let pix = 10.0_f64;
        let mut px = Vec::new();
        let mut py = Vec::new();
        let mut z = Vec::new();
        let mut area = Vec::new();
        let mut dist = Vec::new();
        let mut bearing = Vec::new();
        let mut ids_flat = Vec::new();

        // Build a local grid where surviving crater_id tags exist only in a narrow 60° wedge
        // (< 180° arc, so `measure_rim` cannot fit a closed Fourier rim outline).
        for ix in -160..=160 {
            for iy in -160..=160 {
                let x = ix as f64 * pix;
                let y = iy as f64 * pix;
                let d = x.hypot(y);
                if d > 3.0 * r_init {
                    continue;
                }
                let b = x.atan2(y).to_degrees().rem_euclid(360.0);
                px.push(x);
                py.push(y);
                z.push(0.0);
                area.push(pix * pix);
                dist.push(d);
                bearing.push(b);
                ids_flat.push(if d <= TAG_EXTENT * r_init && b <= 60.0 {
                    42_u64
                } else {
                    0_u64
                });
            }
        }
        let n_face = z.len();
        let crater_id_arr = Array2::from_shape_vec((n_face, 1), ids_flat).unwrap();
        let view = CountingRegionView {
            face_elevation: ndarray::ArrayView1::from(&z),
            desloped_face_elevation: None,
            face_distance: ndarray::ArrayView1::from(&dist),
            face_bearing: ndarray::ArrayView1::from(&bearing),
            face_area: ndarray::ArrayView1::from(&area),
            face_proj_x: Some(ndarray::ArrayView1::from(&px)),
            face_proj_y: Some(ndarray::ArrayView1::from(&py)),
            crater_id: Some(crater_id_arr.view()),
            pix,
        };
        let input = MorphometryCraterInput::from_nominal(
            Some(42),
            0.0,
            0.0,
            2.0 * r_init,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        );
        let opts = MorphometryMeasureOptions {
            fast: true,
            ..MorphometryMeasureOptions::default()
        };
        let m = measure_crater_morphometry_region(&view, &input, &opts).unwrap();
        assert!(!m.converged);
        assert_eq!(m.rim_height, 0.0);
        assert_eq!(m.floor_elevation, 0.0);
        assert_eq!(m.depth, 0.0);
        assert_eq!(m.depth_to_diameter, 0.0);
        assert!(m.radius.is_finite() && (m.radius - r_init).abs() < 1e-12);
    }
}
