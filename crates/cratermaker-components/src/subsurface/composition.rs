//! Rust-backed depositional composition layer stack for Cratermaker's `Subsurface` component.
//!
//! Each mesh face owns a bottom-to-top [`FaceColumn`] of [`Layer`]s sitting above a semi-infinite
//! basement material. Crater formation excavates material from cavity faces and deposits it
//! downrange via either well-mixed or volume-matched inverted-stratigraphy (Maxwell Z-model-style)
//! transport, conserving material volumes to machine precision.

use crate::surface::ragged::{RaggedCol, RaggedDtype, RaggedFaceData};
use ndarray::{Array1, ArrayView1};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};
use std::collections::BTreeMap;

/// Fast, stateless SplitMix64 hash mapping a `u64` seed to a uniform `f64` in `[0.0, 1.0)`.
///
/// Replaces per-face `ChaCha12Rng::seed_from_u64` key-schedule setup for single-draw Poisson sampling.
#[inline]
fn splitmix64_unit_f64(seed: u64) -> f64 {
    let mut z = seed.wrapping_add(0x9E37_79B9_7F4A_7C15);
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^= z >> 31;
    ((z >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

fn default_albedo() -> f64 {
    0.15
}

/// Metadata describing a tracked material in a [`CompositionStack`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MaterialSpec {
    pub name: String,
    pub bulk_density: f64,
    pub conductivity: f64,
    #[serde(default = "default_albedo")]
    pub albedo: f64,
    pub flow: bool,
    pub track_age: bool,
}

impl MaterialSpec {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            bulk_density: 2800.0,
            conductivity: 2.5,
            albedo: default_albedo(),
            flow: false,
            track_age: false,
        }
    }
}

/// How excavated cavity material is mapped to deposited ejecta faces.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TransportMode {
    /// All excavated cavity material is homogenized into a single bulk ejecta composition.
    WellMixed,
    /// Cumulative volume-matched inverted stratigraphy: inner/deep cavity material maps to
    /// distal ejecta (and rays), while outer/shallow cavity material maps to proximal rim ejecta.
    InvertedStratigraphy,
}

/// Age-binning grid for age-tracked materials (e.g. Huang et al., 2018: 50 Ma bins over 3 Ga).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct AgeBinConfig {
    /// Oldest lookback age edge (Ma, e.g. 3000.0).
    pub time_start: f64,
    /// Youngest lookback age edge (Ma, e.g. 0.0).
    pub time_end: f64,
    /// Width of each age bin (Ma, e.g. 50.0).
    pub bin_width: f64,
}

impl AgeBinConfig {
    pub fn new(time_start: f64, time_end: f64, bin_width: f64) -> Result<Self, String> {
        if !time_start.is_finite() || !time_end.is_finite() || !bin_width.is_finite() || bin_width <= 0.0 {
            return Err("time_start, time_end must be finite and bin_width must be positive".into());
        }
        if time_start <= time_end {
            return Err("time_start (oldest age, Ma) must be greater than time_end (youngest age, Ma)".into());
        }
        Ok(Self {
            time_start,
            time_end,
            bin_width,
        })
    }

    pub fn n_bins(&self) -> usize {
        ((self.time_start - self.time_end) / self.bin_width)
            .ceil()
            .max(1.0) as usize
    }

    /// Map lookback age (Ma) to bin index `0..n_bins` (bin 0 = youngest `[time_end, time_end + bin_width)`).
    pub fn bin_index(&self, age_ma: f64) -> Option<u16> {
        if !age_ma.is_finite() || age_ma < self.time_end || age_ma > self.time_start {
            return None;
        }
        let n = self.n_bins();
        let idx = ((age_ma - self.time_end) / self.bin_width).floor() as isize;
        let clamped = idx.clamp(0, (n as isize) - 1) as usize;
        u16::try_from(clamped).ok()
    }

    pub fn bin_centers(&self) -> Vec<f64> {
        let n = self.n_bins();
        (0..n)
            .map(|i| self.time_end + (i as f64 + 0.5) * self.bin_width)
            .collect()
    }
}

/// Deterministic 64-bit FNV-1a hash of a crater name for fast `Copy` matching in `CraterEventInfo`.
#[inline]
pub fn hash_crater_name(name: &str) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in name.trim().as_bytes() {
        h ^= b.to_ascii_lowercase() as u64;
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// Tier-1 impact glass spherule production & shock/melt destruction parameters (Huang et al., 2018).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GlassProductionConfig {
    /// Material index in `CompositionStack::materials` for the produced glass (e.g. `"impact glass"`).
    pub material_id: usize,
    /// Fraction of excavated melt volume that quenches into glass spherules (`(0, 1]`).
    pub glass_fraction: f64,
    /// Minimum ejecta landing distance (in final crater radii `r / R`) where newly formed glass
    /// spherules are deposited (Huang et al., 2018: 0, 2.5, 10, or 20).
    pub onset_radius_ratio: f64,
    /// Shock-destruction zone radius as a multiple of the melt-zone radius (`r_shock = ratio * r_melt`,
    /// Zone III > 5 GPa in Huang et al., 2018; default 1.5).
    pub shock_radius_ratio: f64,
    /// Specific melting energy E_m [J/kg] for Abramov et al. (2012) melt scaling (default 3.4e6).
    pub melt_energy: f64,
    /// Optional parent lithology material index; if `Some`, glass is produced only in proportion to
    /// this material's excavated volume (e.g. mare basalt -> local mare glass). If `None`, all
    /// excavated material contributes.
    #[serde(default)]
    pub source_material_id: Option<usize>,
    /// Optional minimum crater-center distance (m) from the local region center for this rule to apply.
    #[serde(default)]
    pub min_crater_distance: Option<f64>,
    /// Optional maximum crater-center distance (m) from the local region center for this rule to apply.
    #[serde(default)]
    pub max_crater_distance: Option<f64>,
    /// Optional case-insensitive crater name filter (e.g. `"Copernicus"` or `"Smythii"`).
    /// When at least one rule matches an incoming crater's name, generic (`crater_name = None`) rules
    /// are skipped for that crater so its glass is attributed exclusively to the named rule(s).
    #[serde(default)]
    pub crater_name: Option<String>,
    /// If `true` (`model="impact_melt"`), emplace the retained interior melt volume
    /// `(f_m - f_{m,ej}) * V_tc` as a coherent (`fragmented_fraction = 0.0`) melt sheet ponded
    /// in the lowest elevation contours of the crater floor on top of the floor breccia lens.
    #[serde(default)]
    pub emplace_interior_melt: bool,
    /// Whether the target material has `track_age == true`; when `false`, no age-bin entries are
    /// stamped for this rule (avoiding unnecessary memory and CPU overhead for non-age-tracked materials).
    #[serde(default = "default_true")]
    pub track_age: bool,
}

fn default_true() -> bool {
    true
}

impl GlassProductionConfig {
    #[inline]
    pub fn crater_name_hash(&self) -> Option<u64> {
        self.crater_name
            .as_deref()
            .filter(|s| !s.trim().is_empty())
            .map(hash_crater_name)
    }
}

/// Per-crater event metadata passed into [`apply_crater_transport`] for impact glass/melt production
/// and ballistic-sedimentation scaling.
#[derive(Clone, Copy, Debug, Default)]
pub struct CraterEventInfo {
    /// Final crater radius (m).
    pub radius: f64,
    /// Transient crater radius (m), or `0.0` if unavailable.
    pub transient_radius: f64,
    /// Lookback formation age (Ma), if known.
    pub age_ma: Option<f64>,
    /// Melt volume fraction `V_melt / V_tc` (fallback when `projectile_diameter <= 0.0`).
    pub melt_fraction: f64,
    /// Projectile diameter (m), if available (enables per-rule `melt_energy` evaluation).
    pub projectile_diameter: f64,
    /// Projectile impact velocity (m/s), if available.
    pub impact_velocity: f64,
    /// Target surface gravity (m/s^2); defaults to lunar gravity (`1.62`) if `<= 0.0`.
    pub gravity: f64,
    /// Great-circle distance (m) from the crater center to the local region center (`HiResLocalSurface`), if available.
    pub distance_from_local: Option<f64>,
    /// Optional FNV-1a hash of the crater's name (via [`hash_crater_name`]) for named-crater glass rules.
    pub crater_name_hash: Option<u64>,
}

impl CraterEventInfo {
    /// Effective surface gravity (m/s^2), defaulting to `1.62` (Moon) if unset.
    #[inline]
    pub fn effective_gravity(&self) -> f64 {
        if self.gravity > 0.0 && self.gravity.is_finite() {
            self.gravity
        } else {
            1.62
        }
    }

    /// Evaluate `V_melt / V_tc` for a rule's `melt_energy` [J/kg], falling back to `self.melt_fraction`
    /// when projectile kinematics are not supplied.
    #[inline]
    pub fn melt_fraction_for(&self, melt_energy: f64) -> f64 {
        if self.projectile_diameter > 0.0 && self.impact_velocity > 0.0 && melt_energy > 0.0 {
            abramov_melt_fraction(
                self.projectile_diameter,
                self.effective_gravity(),
                self.impact_velocity,
                melt_energy,
            )
        } else {
            self.melt_fraction.clamp(0.0, 1.0)
        }
    }
}

/// Compute Abramov et al. (2012) / Huang et al. (2018) SI Eq. 5 melt volume fraction `V_melt / V_tc`.
pub fn abramov_melt_fraction(
    projectile_diameter: f64,
    gravity: f64,
    impact_velocity: f64,
    melt_energy: f64,
) -> f64 {
    if !(projectile_diameter > 0.0)
        || !(gravity > 0.0)
        || !(impact_velocity > 0.0)
        || !(melt_energy > 0.0)
    {
        return 0.0;
    }
    let f = 2.9
        * melt_energy.powf(-0.85)
        * projectile_diameter.powf(0.66)
        * gravity.powf(0.66)
        * impact_velocity.powf(0.37);
    f.clamp(0.0, 1.0)
}

/// Excavated melt volume fraction `V_melt,ej / V_tc` accounting for interior melt-sheet retention
/// in large craters (Cintala & Grieve, 1998; Maxwell Z=3 maximum excavation depth `z_exc = 0.25 R_tc`).
pub fn ejected_melt_fraction(melt_fraction: f64) -> f64 {
    let fm = melt_fraction.clamp(0.0, 1.0);
    if !(fm > 0.0) {
        return 0.0;
    }
    let rho_m = fm.cbrt();
    const ZETA_EXC: f64 = 0.25;
    let eta = if rho_m <= ZETA_EXC {
        1.0
    } else {
        let x = ZETA_EXC / rho_m;
        (1.5 * x - 0.5 * x * x * x).clamp(0.0, 1.0)
    };
    (fm * eta).clamp(0.0, 1.0)
}

/// Solve the Maxwell Z=3 streamtube volume integral `4 u_m - 3 u_m^(4/3) = fm_ej` for the
/// cumulative distal ejecta volume fraction `u_m = (r_m / R_tc)^3` inside which streamtubes
/// lie wholly within the hemispherical melt zone (100% impact melt).
pub fn maxwell_z_melt_u(ejected_melt_frac: f64) -> f64 {
    if !(ejected_melt_frac > 0.0) || !ejected_melt_frac.is_finite() {
        return 0.0;
    }
    if ejected_melt_frac >= 1.0 {
        return 1.0;
    }
    // Let x = u_m^(1/3) in (0, 1), solving h(x) = 4 x^3 - 3 x^4 = fm_ej (strictly increasing).
    let mut lo = 0.0_f64;
    let mut hi = 1.0_f64;
    let mut x = (ejected_melt_frac / 4.0).cbrt().clamp(1e-12, 1.0 - 1e-12);
    for _ in 0..32 {
        let x2 = x * x;
        let x3 = x2 * x;
        let f = 4.0 * x3 - 3.0 * x3 * x - ejected_melt_frac;
        if f.abs() <= 1e-15 {
            break;
        }
        if f < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let df = 12.0 * x2 * (1.0 - x);
        let cand = if df > 1e-30 {
            x - f / df
        } else {
            0.5 * (lo + hi)
        };
        x = if cand > lo && cand < hi {
            cand
        } else {
            0.5 * (lo + hi)
        };
    }
    (x * x * x).clamp(0.0, 1.0)
}

/// Exact average Maxwell Z=3 streamtube melt fraction over a cumulative distal ejecta volume
/// interval `[u0, u1]` (where `u = 0` is the farthest distal ejecta and `u = 1` is the crater rim).
///
/// Along a Maxwell Z=3 streamtube (`r(theta) = r0 * (1 - cos theta)`), streamtubes with
/// `u <= u_m` originate wholly inside the hemispherical melt zone (`f = 1`), while outer
/// streamtubes (`u > u_m`) have melt fraction `(u_m / u)^(4/3)`, so distal ejecta is strongly
/// enriched in impact melt relative to proximal rim ejecta (Huang et al., 2018; Liu et al., 2022;
/// Blevins et al., 2025a,b) while conserving the total ejected melt volume `fm_ej * V_dep` exactly.
pub fn maxwell_z_streamtube_melt_fraction(u0: f64, u1: f64, u_m: f64) -> f64 {
    let a = u0.clamp(0.0, 1.0);
    let b = u1.clamp(0.0, 1.0);
    if !(u_m > 0.0) || !(b > a) {
        return 0.0;
    }
    if u_m >= 1.0 || b <= u_m {
        return 1.0;
    }
    if a >= u_m {
        // Cancellation-free exact average of (u_m / u)^(4/3) over [a, b]:
        //   3 * u_m^(4/3) / (p * q * (p^2 + p*q + q^2)) with p = a^(1/3), q = b^(1/3).
        let p = a.cbrt();
        let q = b.cbrt();
        let um_43 = u_m * u_m.cbrt();
        return (3.0 * um_43 / (p * q * (p * p + p * q + q * q))).clamp(0.0, 1.0);
    }
    // Straddles u_m: integral over [a, u_m] is (u_m - a); over [u_m, b] is 3*u_m*(1 - (u_m/b)^(1/3)).
    let integ = (u_m - a) + 3.0 * u_m * (1.0 - (u_m / b).cbrt());
    (integ / (b - a)).clamp(0.0, 1.0)
}

/// Oberbeck (1975) / Morrison & Oberbeck (1975) / Petro & Pieters (2006) ballistic-sedimentation
/// local-to-primary mixing ratio `mu'(r)` for ejecta landing at radial distance `distance_m` (m).
pub fn oberbeck_mixing_ratio(distance_m: f64, gravity: f64) -> f64 {
    if !(distance_m > 0.0) || !distance_m.is_finite() {
        return 0.0;
    }
    let g_eff = if gravity > 0.0 && gravity.is_finite() {
        gravity
    } else {
        1.62
    };
    let r_km_eq = (g_eff / 1.62) * (distance_m * 1e-3);
    let mu = 0.0183 * r_km_eq.powf(0.87);
    if mu <= 5.0 {
        mu
    } else {
        0.5 * mu + 2.5
    }
}

/// Default constants for the Minton et al. (2019) -> Costello et al. (2018, 2020) equivalent
/// secondary-crater gardening conversion:
/// - `SEC_MAX_FRAC = 0.05`: maximum secondary crater diameter as a fraction of primary diameter
///   (Shoemaker, 1965; McEwen et al., 2005; Costello et al., 2018).
/// - `SEC_D_MIN = 2.5e-3` m: minimum secondary crater diameter (2.5 mm, overturning ~0.2 mm skin).
/// - `SEC_H_RATIO = 0.08`: secondary crater excavation depth-to-diameter ratio `d_exc / D_s`
///   (Costello et al., 2018 Table 2 gives 1/11 ≈ 0.091; Costello et al., 2020 gives 0.04).
/// - `SEC_KP1 = 0.27`: proximal single-crater degradation coefficient `K_{d,1}` for `f_e = 1`
///   (Minton et al., 2019 §3.1).
pub const SEC_MAX_FRAC: f64 = 0.05;
pub const SEC_D_MIN: f64 = 2.5e-3;
pub const SEC_H_RATIO: f64 = 0.08;
pub const SEC_KP1: f64 = 0.27;

/// Configurable parameters for the Minton et al. (2019) -> Costello et al. (2018, 2020)
/// equivalent secondary-crater gardening conversion.
#[derive(Clone, Copy, Debug)]
pub struct SecondaryMixingParams {
    pub max_frac: f64,
    pub d_min: f64,
    pub h_ratio: f64,
    pub kp1: f64,
}

impl Default for SecondaryMixingParams {
    fn default() -> Self {
        Self {
            max_frac: SEC_MAX_FRAC,
            d_min: SEC_D_MIN,
            h_ratio: SEC_H_RATIO,
            kp1: SEC_KP1,
        }
    }
}

impl SecondaryMixingParams {
    pub fn validate(&self) -> Result<(), String> {
        if !(self.max_frac.is_finite() && self.max_frac > 0.0) {
            return Err("sec_max_frac must be finite and positive".into());
        }
        if !(self.d_min.is_finite() && self.d_min > 0.0) {
            return Err("sec_d_min must be finite and positive".into());
        }
        if !(self.h_ratio.is_finite() && self.h_ratio > 0.0) {
            return Err("sec_h_ratio must be finite and positive".into());
        }
        if !(self.kp1.is_finite() && self.kp1 > 0.0) {
            return Err("sec_kp1 must be finite and positive".into());
        }
        Ok(())
    }
}

/// Expected number of secondary-crater overturns `lambda_sec(z)` at depth `z` (m) produced by a
/// Minton et al. (2019) diffusive degradation increment `delta_k` (m^2) from a primary crater of
/// diameter `primary_diameter` (m), converted to an equivalent `N_sec(>D_s) ~ D_s^-4` population
/// integrated over a parabolic excavation bowl (Costello et al., 2018, 2020).
#[inline]
pub fn minton_costello_secondary_lambda(
    depth: f64,
    delta_k: f64,
    primary_diameter: f64,
    scale_factor: f64,
) -> f64 {
    minton_costello_secondary_lambda_with_params(
        depth,
        delta_k,
        primary_diameter,
        scale_factor,
        &SecondaryMixingParams::default(),
    )
}

#[inline]
pub fn minton_costello_secondary_lambda_with_params(
    depth: f64,
    delta_k: f64,
    primary_diameter: f64,
    scale_factor: f64,
    params: &SecondaryMixingParams,
) -> f64 {
    if !(depth > 0.0) || !(delta_k > 0.0) || !(primary_diameter > 0.0) || !(scale_factor > 0.0) {
        return 0.0;
    }
    let ds_max = (params.max_frac * primary_diameter).max(2.0 * params.d_min);
    let z_max = params.h_ratio * ds_max;
    if depth >= z_max {
        return 0.0;
    }
    let ln_span = (ds_max / params.d_min).ln().max(1.0);
    let pref = (2.0 * params.h_ratio * params.h_ratio) / (3.0 * params.kp1 * ln_span);
    let q = depth / z_max;
    let taper = (1.0 - 3.0 * q * q + 2.0 * q * q * q).max(0.0);
    scale_factor * pref * (delta_k / (depth * depth)) * taper
}

/// Draw a stochastic secondary-crater overturning depth `z_sec` (m) on face `face_id` from the
/// Minton et al. (2019) -> Costello et al. (2018, 2020) equivalent secondary Poisson distribution
/// for a resolved crater of `primary_diameter` (m) delivering ray degradation `delta_k` (m^2).
pub fn sample_secondary_poisson_depth(
    delta_k: f64,
    primary_diameter: f64,
    scale_factor: f64,
    min_depth: f64,
    seed: u64,
    face_id: usize,
) -> f64 {
    sample_secondary_poisson_depth_with_params(
        delta_k,
        primary_diameter,
        scale_factor,
        min_depth,
        seed,
        face_id,
        &SecondaryMixingParams::default(),
    )
}

pub fn sample_secondary_poisson_depth_with_params(
    delta_k: f64,
    primary_diameter: f64,
    scale_factor: f64,
    min_depth: f64,
    seed: u64,
    face_id: usize,
    params: &SecondaryMixingParams,
) -> f64 {
    if !(delta_k > 0.0) || !(primary_diameter > 0.0) || !(scale_factor > 0.0) {
        return 0.0;
    }
    let ds_max = (params.max_frac * primary_diameter).max(2.0 * params.d_min);
    let z_max = params.h_ratio * ds_max;
    let z_lo = min_depth.max(1e-4);
    if z_max <= z_lo {
        return 0.0;
    }

    let face_seed = seed
        .wrapping_add(0xD1B5_4A32_D192_ED03)
        ^ (face_id as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let u: f64 = splitmix64_unit_f64(face_seed);
    if !(u > 0.0 && u < 1.0) {
        return 0.0;
    }
    let target_lam = -(1.0 - u).ln();

    let lam_lo = minton_costello_secondary_lambda_with_params(
        z_lo,
        delta_k,
        primary_diameter,
        scale_factor,
        params,
    );
    if lam_lo <= target_lam {
        return 0.0;
    }

    // Analytic q -> 0 initial guess, clamped inside (z_lo, z_max), refined by safeguarded Newton-bisection
    let ln_span = (ds_max / params.d_min).ln().max(1.0);
    let pref = scale_factor * (2.0 * params.h_ratio * params.h_ratio) / (3.0 * params.kp1 * ln_span);
    let mut lo = z_lo;
    let mut hi = z_max;
    let mut z = ((pref * delta_k / target_lam).sqrt()).clamp(lo * 1.0001, hi * 0.9999);

    for _ in 0..8 {
        let q = z / z_max;
        let taper = (1.0 - 3.0 * q * q + 2.0 * q * q * q).max(0.0);
        let lam = pref * (delta_k / (z * z)) * taper;
        let f = lam - target_lam;
        if f.abs() <= 1e-10 * target_lam {
            break;
        }
        if f > 0.0 {
            lo = z;
        } else {
            hi = z;
        }
        // Derivative d(lam)/dz = -2 * pref * delta_k / z^3 * (1 - 3 q^3 + ... -> exact: d/dz [z^-2 - 3 z_max^-2 + 2 z / z_max^3] = -2 z^-3 + 2 z_max^-3)
        let dlam_dz = pref * delta_k * (-2.0 / (z * z * z) + 2.0 / (z_max * z_max * z_max));
        let next = if dlam_dz < -1e-30 { z - f / dlam_dz } else { 0.5 * (lo + hi) };
        z = if next > lo && next < hi {
            next
        } else {
            0.5 * (lo + hi)
        };
    }
    z
}

/// Minimum fractional abundance kept in a layer's sparse age histogram (0.1 ppm).
///
/// Pruning sub-0.1-ppm diffusion dust keeps age histograms genuinely sparse over multi-Ga
/// simulations with 80+ age bins (e.g. Blevins et al., 2025a,b basin melt distributions).
const AGE_ENTRY_EPS: f32 = 1e-7;

/// Compact 8-byte `(material_id, bin_id, fraction)` entry for a layer's flat sorted age histogram.
///
/// `key` packs `((mat_id as u32) << 16) | (bin_id as u32)` so entries sort, merge, and search by a single `u32`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AgeEntry {
    pub key: u32,
    pub val: f32,
}

impl AgeEntry {
    #[inline]
    pub fn new(mat: usize, bin: u16, val: f32) -> Self {
        Self {
            key: ((mat as u32) << 16) | (bin as u32),
            val,
        }
    }

    #[inline]
    pub fn mat(self) -> usize {
        (self.key >> 16) as usize
    }

    #[inline]
    pub fn bin(self) -> u16 {
        (self.key & 0xFFFF) as u16
    }
}

/// Linear-time sorted merge of two flat `AgeEntry` slices: `w_a * a + w_b * b`, pruning `<= AGE_ENTRY_EPS`.
fn merge_age_entries(a: &[AgeEntry], w_a: f64, b: &[AgeEntry], w_b: f64) -> Box<[AgeEntry]> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let ea = a[i];
        let eb = b[j];
        if ea.key == eb.key {
            let v = (ea.val as f64 * w_a + eb.val as f64 * w_b) as f32;
            if v > AGE_ENTRY_EPS {
                out.push(AgeEntry { key: ea.key, val: v });
            }
            i += 1;
            j += 1;
        } else if ea.key < eb.key {
            let v = (ea.val as f64 * w_a) as f32;
            if v > AGE_ENTRY_EPS {
                out.push(AgeEntry { key: ea.key, val: v });
            }
            i += 1;
        } else {
            let v = (eb.val as f64 * w_b) as f32;
            if v > AGE_ENTRY_EPS {
                out.push(AgeEntry { key: eb.key, val: v });
            }
            j += 1;
        }
    }
    while i < a.len() {
        let ea = a[i];
        let v = (ea.val as f64 * w_a) as f32;
        if v > AGE_ENTRY_EPS {
            out.push(AgeEntry { key: ea.key, val: v });
        }
        i += 1;
    }
    while j < b.len() {
        let eb = b[j];
        let v = (eb.val as f64 * w_b) as f32;
        if v > AGE_ENTRY_EPS {
            out.push(AgeEntry { key: eb.key, val: v });
        }
        j += 1;
    }
    out.into_boxed_slice()
}

/// L1 difference between two sorted flat `AgeEntry` slices across all materials.
fn age_entries_l1_diff(a: &[AgeEntry], b: &[AgeEntry]) -> f64 {
    let (mut i, mut j) = (0, 0);
    let mut diff = 0.0_f64;
    while i < a.len() && j < b.len() {
        let ea = a[i];
        let eb = b[j];
        if ea.key == eb.key {
            diff += (ea.val as f64 - eb.val as f64).abs();
            i += 1;
            j += 1;
        } else if ea.key < eb.key {
            diff += (ea.val as f64).abs();
            i += 1;
        } else {
            diff += (eb.val as f64).abs();
            j += 1;
        }
    }
    while i < a.len() {
        diff += (a[i].val as f64).abs();
        i += 1;
    }
    while j < b.len() {
        diff += (b[j].val as f64).abs();
        j += 1;
    }
    diff
}

/// Add `scale * src` (from `AgeEntry` fractions) in `f64` into a sorted `(key, val)` accumulator.
fn add_age_entries_to_vol(acc: &mut Vec<(u32, f64)>, src: &[AgeEntry], scale: f64) {
    if src.is_empty() || !(scale > 0.0) {
        return;
    }
    if acc.is_empty() {
        acc.extend(src.iter().filter_map(|e| {
            let sv = (e.val as f64) * scale;
            if sv > 1e-18 { Some((e.key, sv)) } else { None }
        }));
        return;
    }
    if src.len() == 1 {
        let e = src[0];
        let sv = (e.val as f64) * scale;
        if !(sv > 1e-18) {
            return;
        }
        match acc.binary_search_by_key(&e.key, |&(k, _)| k) {
            Ok(pos) => acc[pos].1 += sv,
            Err(pos) => acc.insert(pos, (e.key, sv)),
        }
        return;
    }
    let mut out = Vec::with_capacity(acc.len() + src.len());
    let (mut i, mut j) = (0, 0);
    while i < acc.len() && j < src.len() {
        let (ka, va) = acc[i];
        let eb = src[j];
        if ka == eb.key {
            let v = va + (eb.val as f64) * scale;
            if v > 1e-18 {
                out.push((ka, v));
            }
            i += 1;
            j += 1;
        } else if ka < eb.key {
            out.push((ka, va));
            i += 1;
        } else {
            let v = (eb.val as f64) * scale;
            if v > 1e-18 {
                out.push((eb.key, v));
            }
            j += 1;
        }
    }
    out.extend_from_slice(&acc[i..]);
    while j < src.len() {
        let eb = src[j];
        let v = (eb.val as f64) * scale;
        if v > 1e-18 {
            out.push((eb.key, v));
        }
        j += 1;
    }
    *acc = out;
}

/// Add `scale * src` in-place into a sorted `(key, f64)` volume accumulator.
fn add_vol_pairs_in_place(acc: &mut Vec<(u32, f64)>, src: &[(u32, f64)], scale: f64) {
    if src.is_empty() || !(scale > 0.0) {
        return;
    }
    if acc.is_empty() {
        acc.extend(src.iter().filter_map(|&(k, v)| {
            let sv = v * scale;
            if sv > 1e-18 { Some((k, sv)) } else { None }
        }));
        return;
    }
    if src.len() == 1 {
        let (k, v) = src[0];
        let sv = v * scale;
        if !(sv > 1e-18) {
            return;
        }
        match acc.binary_search_by_key(&k, |&(ak, _)| ak) {
            Ok(pos) => acc[pos].1 += sv,
            Err(pos) => acc.insert(pos, (k, sv)),
        }
        return;
    }
    let mut out = Vec::with_capacity(acc.len() + src.len());
    let (mut i, mut j) = (0, 0);
    while i < acc.len() && j < src.len() {
        let (ka, va) = acc[i];
        let (kb, vb) = src[j];
        if ka == kb {
            let v = va + vb * scale;
            if v > 1e-18 {
                out.push((ka, v));
            }
            i += 1;
            j += 1;
        } else if ka < kb {
            out.push((ka, va));
            i += 1;
        } else {
            let v = vb * scale;
            if v > 1e-18 {
                out.push((kb, v));
            }
            j += 1;
        }
    }
    out.extend_from_slice(&acc[i..]);
    while j < src.len() {
        let (kb, vb) = src[j];
        let v = vb * scale;
        if v > 1e-18 {
            out.push((kb, v));
        }
        j += 1;
    }
    *acc = out;
}

/// Add a single `(mat, bin, frac)` into a sorted `Vec<AgeEntry>` in-place.
#[inline]
fn add_age_entry_in_place(acc: &mut Vec<AgeEntry>, mat: usize, bin: u16, delta: f64) {
    let dv = delta as f32;
    if !(dv > AGE_ENTRY_EPS) {
        return;
    }
    let key = ((mat as u32) << 16) | (bin as u32);
    match acc.binary_search_by_key(&key, |e| e.key) {
        Ok(pos) => acc[pos].val += dv,
        Err(pos) => acc.insert(pos, AgeEntry { key, val: dv }),
    }
}

/// Convert sorted `(key, volume)` pairs into normalized `AgeEntry` fractions (`val / total > AGE_ENTRY_EPS`).
#[inline]
fn normalize_age_vols(vols: &[(u32, f64)], total: f64) -> Vec<AgeEntry> {
    if vols.is_empty() || !(total > 0.0) {
        return Vec::new();
    }
    vols.iter()
        .filter_map(|&(key, v)| {
            let f = (v / total) as f32;
            if f > AGE_ENTRY_EPS {
                Some(AgeEntry { key, val: f })
            } else {
                None
            }
        })
        .collect()
}

/// A single compositional stratum inside a [`FaceColumn`].
#[derive(Clone, Debug, PartialEq)]
pub struct Layer {
    pub thickness: f64,
    pub fractions: Box<[f64]>,
    /// Fragmented (regolith/breccia) fraction in `[0.0, 1.0]` (`0.0` = competent bedrock, `1.0` = fragmented).
    pub fragmented_fraction: f64,
    /// Optional flat sorted sparse age histogram across all age-tracked materials.
    /// Empty (`Box::default()`, 0 heap bytes) when no age-tracked material is present.
    pub age_bins: Box<[AgeEntry]>,
}

/// Bottom-to-top stack of compositional layers on a single mesh face above a semi-infinite basement.
#[derive(Clone, Debug)]
pub struct FaceColumn {
    /// Explicit strata ordered from deepest (`layers[0]`) to surface (`layers.last()`).
    pub layers: Vec<Layer>,
    /// Index into `CompositionStack::materials` for the underlying semi-infinite basement.
    pub basement_id: usize,
    /// Fragmented fraction of the semi-infinite basement (`0.0` = competent bedrock by default).
    pub basement_fragmented: f64,
}

impl FaceColumn {
    pub fn new(basement_id: usize) -> Self {
        Self {
            layers: Vec::new(),
            basement_id,
            basement_fragmented: 0.0,
        }
    }

    /// Total thickness of explicit layers above the basement (m).
    #[inline]
    pub fn total_thickness(&self) -> f64 {
        self.layers.iter().map(|l| l.thickness).sum()
    }

    /// Contiguous surface regolith thickness (m): thickness summed top-down while
    /// `layer.fragmented_fraction >= threshold`.
    pub fn regolith_thickness(&self, threshold: f64) -> f64 {
        let mut depth = 0.0_f64;
        for layer in self.layers.iter().rev() {
            if layer.fragmented_fraction >= threshold {
                depth += layer.thickness;
            } else {
                break;
            }
        }
        depth
    }

    /// Total integrated fragmented (regolith) thickness across all explicit layers (m).
    pub fn fragmented_thickness(&self) -> f64 {
        self.layers
            .iter()
            .map(|l| l.thickness * l.fragmented_fraction)
            .sum()
    }

    /// Thickness-weighted average fragmented fraction over the top `depth` meters (`[0, 1]`).
    /// If `depth <= 0.0`, returns the top explicit layer's fragmented fraction (or `basement_fragmented`).
    pub fn surface_fragmented_fraction(&self, depth: f64) -> f64 {
        if !(depth > 0.0) {
            return self
                .layers
                .last()
                .map(|l| l.fragmented_fraction)
                .unwrap_or(self.basement_fragmented);
        }
        let mut rem = depth;
        let mut acc = 0.0_f64;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            acc += take * layer.fragmented_fraction;
            rem -= take;
        }
        if rem > 0.0 {
            acc += rem * self.basement_fragmented;
        }
        (acc / depth).clamp(0.0, 1.0)
    }

    /// Push a layer of `thickness` (m), normalized `fractions`, and `fragmented_fraction` onto the top of the column.
    pub fn push(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        self.push_with_ages(
            thickness,
            fractions,
            fragmented_fraction,
            &[],
            merge_tolerance,
            min_layer_thickness,
            max_layers,
        );
    }

    /// Push a layer with optional flat sorted sparse age histogram (`age_bins: &[AgeEntry]`).
    #[allow(clippy::too_many_arguments)]
    pub fn push_with_ages(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        age_bins: &[AgeEntry],
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !(thickness > 0.0) || !thickness.is_finite() || fractions.is_empty() {
            return;
        }
        // Normalize fractions defensively
        let sum: f64 = fractions.iter().copied().filter(|v| *v > 0.0).sum();
        if !(sum > 0.0) {
            return;
        }
        let inv = 1.0 / sum;
        let frag = fragmented_fraction.clamp(0.0, 1.0);
        let has_ages = !age_bins.is_empty();

        // Pure-basement deposits onto bare basement only stay implicit if composition,
        // mechanical state, and absence of age-tracked material all match the basement.
        if self.layers.is_empty()
            && !has_ages
            && self.basement_id < fractions.len()
            && (frag - self.basement_fragmented).abs() <= merge_tolerance
        {
            let mut matches_basement = true;
            for (m, &f) in fractions.iter().enumerate() {
                let target = if m == self.basement_id { 1.0 } else { 0.0 };
                if (f.max(0.0) * inv - target).abs() > merge_tolerance {
                    matches_basement = false;
                    break;
                }
            }
            if matches_basement {
                return;
            }
        }

        if let Some(top) = self.layers.last_mut() {
            let mut max_diff = top
                .fractions
                .iter()
                .zip(fractions.iter())
                .map(|(&a, &b)| (a - b.max(0.0) * inv).abs())
                .fold(0.0_f64, f64::max)
                .max((top.fragmented_fraction - frag).abs());

            if has_ages || !top.age_bins.is_empty() {
                max_diff = max_diff.max(age_entries_l1_diff(&top.age_bins, age_bins));
            }

            if max_diff <= merge_tolerance || thickness < min_layer_thickness {
                let new_t = top.thickness + thickness;
                let w_old = top.thickness / new_t;
                let w_new = thickness / new_t;
                let mut fsum = 0.0;
                for (a, &b) in top.fractions.iter_mut().zip(fractions.iter()) {
                    *a = (*a * w_old + b.max(0.0) * inv * w_new).clamp(0.0, 1.0);
                    fsum += *a;
                }
                if fsum > 0.0 {
                    let finv = 1.0 / fsum;
                    for a in &mut top.fractions {
                        *a = (*a * finv).clamp(0.0, 1.0);
                    }
                }
                top.fragmented_fraction =
                    (top.fragmented_fraction * w_old + frag * w_new).clamp(0.0, 1.0);
                if has_ages || !top.age_bins.is_empty() {
                    top.age_bins = merge_age_entries(&top.age_bins, w_old, age_bins, w_new * inv);
                }
                top.thickness = new_t;
                return;
            }
        }

        let norm_fracs: Box<[f64]> = fractions
            .iter()
            .map(|&v| v.max(0.0) * inv)
            .collect::<Vec<f64>>()
            .into_boxed_slice();
        let norm_ages: Box<[AgeEntry]> = if has_ages {
            age_bins
                .iter()
                .filter_map(|e| {
                    let nv = (e.val as f64 * inv) as f32;
                    if nv > AGE_ENTRY_EPS {
                        Some(AgeEntry { key: e.key, val: nv })
                    } else {
                        None
                    }
                })
                .collect::<Vec<AgeEntry>>()
                .into_boxed_slice()
        } else {
            Box::default()
        };
        self.layers.push(Layer {
            thickness,
            fractions: norm_fracs,
            fragmented_fraction: frag,
            age_bins: norm_ages,
        });

        if max_layers >= 2 && self.layers.len() > max_layers {
            self.compress_one();
        }
    }

    /// Insert a structural uplift stratum at the base of the explicit column (`layers[0]`, directly
    /// above the semi-infinite basement), preserving overlying surface stratigraphy in place.
    #[allow(clippy::too_many_arguments)]
    pub fn push_bottom_with_ages(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        age_bins: &[AgeEntry],
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !(thickness > 0.0) || !thickness.is_finite() || fractions.is_empty() {
            return;
        }
        let sum: f64 = fractions.iter().copied().filter(|v| *v > 0.0).sum();
        if !(sum > 0.0) {
            return;
        }
        let inv = 1.0 / sum;
        let frag = fragmented_fraction.clamp(0.0, 1.0);
        let has_ages = !age_bins.is_empty();

        // Because the bottom of `self.layers` sits directly atop the semi-infinite `basement_id`,
        // uplifting pure matching basement from below is already represented implicitly by the
        // surface elevation increase without adding an explicit bottom layer.
        if !has_ages
            && self.basement_id < fractions.len()
            && (frag - self.basement_fragmented).abs() <= merge_tolerance
        {
            let mut matches_basement = true;
            for (m, &f) in fractions.iter().enumerate() {
                let target = if m == self.basement_id { 1.0 } else { 0.0 };
                if (f.max(0.0) * inv - target).abs() > merge_tolerance {
                    matches_basement = false;
                    break;
                }
            }
            if matches_basement {
                return;
            }
        }

        if let Some(bot) = self.layers.first_mut() {
            let mut max_diff = bot
                .fractions
                .iter()
                .zip(fractions.iter())
                .map(|(&a, &b)| (a - b.max(0.0) * inv).abs())
                .fold(0.0_f64, f64::max)
                .max((bot.fragmented_fraction - frag).abs());

            if has_ages || !bot.age_bins.is_empty() {
                max_diff = max_diff.max(age_entries_l1_diff(&bot.age_bins, age_bins));
            }

            if max_diff <= merge_tolerance || thickness < min_layer_thickness {
                let new_t = bot.thickness + thickness;
                let w_old = bot.thickness / new_t;
                let w_new = thickness / new_t;
                let mut fsum = 0.0;
                for (a, &b) in bot.fractions.iter_mut().zip(fractions.iter()) {
                    *a = (*a * w_old + b.max(0.0) * inv * w_new).clamp(0.0, 1.0);
                    fsum += *a;
                }
                if fsum > 0.0 {
                    let finv = 1.0 / fsum;
                    for a in &mut bot.fractions {
                        *a = (*a * finv).clamp(0.0, 1.0);
                    }
                }
                bot.fragmented_fraction =
                    (bot.fragmented_fraction * w_old + frag * w_new).clamp(0.0, 1.0);
                if has_ages || !bot.age_bins.is_empty() {
                    bot.age_bins = merge_age_entries(&bot.age_bins, w_old, age_bins, w_new * inv);
                }
                bot.thickness = new_t;
                return;
            }
        }

        let norm_fracs: Box<[f64]> = fractions
            .iter()
            .map(|&v| v.max(0.0) * inv)
            .collect::<Vec<f64>>()
            .into_boxed_slice();
        let norm_ages: Box<[AgeEntry]> = if has_ages {
            age_bins
                .iter()
                .filter_map(|e| {
                    let nv = (e.val as f64 * inv) as f32;
                    if nv > AGE_ENTRY_EPS {
                        Some(AgeEntry { key: e.key, val: nv })
                    } else {
                        None
                    }
                })
                .collect::<Vec<AgeEntry>>()
                .into_boxed_slice()
        } else {
            Box::default()
        };
        self.layers.insert(
            0,
            Layer {
                thickness,
                fractions: norm_fracs,
                fragmented_fraction: frag,
                age_bins: norm_ages,
            },
        );

        if max_layers >= 2 && self.layers.len() > max_layers {
            self.compress_one();
        }
    }

    /// Remove `depth` meters from the base of the explicit column (`layers[0..]`, drawing any
    /// remainder from `self.basement_id`), preserving overlying surficial layers intact.
    pub fn pop_bottom_with_ages(
        &mut self,
        depth: f64,
        n_materials: usize,
    ) -> (Vec<f64>, Vec<(u32, f64)>) {
        let mut out = vec![0.0_f64; n_materials];
        let mut out_ages: Vec<(u32, f64)> = Vec::new();
        if !(depth > 0.0) || !depth.is_finite() || n_materials == 0 {
            return (out, out_ages);
        }
        let mut rem = depth;
        while rem > 0.0 {
            if let Some(bot) = self.layers.first_mut() {
                let take = bot.thickness.min(rem);
                for (m, &f) in bot.fractions.iter().enumerate() {
                    out[m] += take * f;
                }
                if !bot.age_bins.is_empty() {
                    add_age_entries_to_vol(&mut out_ages, &bot.age_bins, take);
                }
                if bot.thickness <= rem {
                    rem -= take;
                    self.layers.remove(0);
                } else {
                    bot.thickness -= rem;
                    rem = 0.0;
                }
            } else {
                if self.basement_id < n_materials {
                    out[self.basement_id] += rem;
                }
                rem = 0.0;
            }
        }
        (out, out_ages)
    }

    /// Merge the two adjacent deep layers (excluding the top surface layer) with the smallest
    /// composition + mechanical-state + age-histogram distance so memory stays bounded.
    fn compress_one(&mut self) {
        let len = self.layers.len();
        if len < 3 {
            return;
        }
        // Search pairs (i, i+1) for i in 0..len-2 (keeps the surface layer len-1 intact)
        let mut best_i = 0usize;
        let mut best_cost = f64::INFINITY;
        for i in 0..(len - 2) {
            let a = &self.layers[i];
            let b = &self.layers[i + 1];
            let mut diff: f64 = a
                .fractions
                .iter()
                .zip(b.fractions.iter())
                .map(|(&fa, &fb)| (fa - fb).abs())
                .sum::<f64>()
                + (a.fragmented_fraction - b.fragmented_fraction).abs();
            if !a.age_bins.is_empty() || !b.age_bins.is_empty() {
                diff += age_entries_l1_diff(&a.age_bins, &b.age_bins);
            }
            // Slightly prefer merging thinner layers when compositions are equally close
            let cost = diff * (a.thickness + b.thickness).sqrt();
            if cost < best_cost {
                best_cost = cost;
                best_i = i;
            }
        }
        let upper = self.layers.remove(best_i + 1);
        let lower = &mut self.layers[best_i];
        let new_t = lower.thickness + upper.thickness;
        if new_t > 0.0 {
            let w_lo = lower.thickness / new_t;
            let w_hi = upper.thickness / new_t;
            for (fa, fb) in lower.fractions.iter_mut().zip(upper.fractions.iter()) {
                *fa = *fa * w_lo + *fb * w_hi;
            }
            lower.fragmented_fraction =
                (lower.fragmented_fraction * w_lo + upper.fragmented_fraction * w_hi).clamp(0.0, 1.0);
            if !lower.age_bins.is_empty() || !upper.age_bins.is_empty() {
                lower.age_bins = merge_age_entries(&lower.age_bins, w_lo, &upper.age_bins, w_hi);
            }
            lower.thickness = new_t;
        }
    }

    /// Excavate `depth` meters from the top of the column, returning the thickness of each
    /// material removed (`out[m]` sums to `depth`). Any depth beyond explicit layers is drawn
    /// from `self.basement_id`.
    pub fn pop(&mut self, depth: f64, n_materials: usize) -> Vec<f64> {
        self.pop_with_ages(depth, n_materials).0
    }

    /// Excavate `depth` meters from the top of the column, returning both per-material thicknesses
    /// and flat sorted sparse age-bin thicknesses (`(key, thickness_m)`).
    pub fn pop_with_ages(
        &mut self,
        depth: f64,
        n_materials: usize,
    ) -> (Vec<f64>, Vec<(u32, f64)>) {
        let mut out = vec![0.0_f64; n_materials];
        let mut out_ages: Vec<(u32, f64)> = Vec::new();
        if !(depth > 0.0) || !depth.is_finite() || n_materials == 0 {
            return (out, out_ages);
        }
        let mut rem = depth;
        while rem > 0.0 {
            if let Some(top) = self.layers.last_mut() {
                let take = top.thickness.min(rem);
                for (m, &f) in top.fractions.iter().enumerate() {
                    out[m] += take * f;
                }
                if !top.age_bins.is_empty() {
                    add_age_entries_to_vol(&mut out_ages, &top.age_bins, take);
                }
                if top.thickness <= rem {
                    rem -= take;
                    self.layers.pop();
                } else {
                    top.thickness -= rem;
                    rem = 0.0;
                }
            } else {
                if self.basement_id < n_materials {
                    out[self.basement_id] += rem;
                }
                rem = 0.0;
            }
        }
        (out, out_ages)
    }

    /// Homogenize and fragment the top `depth` meters of the column in place (vertical impact gardening).
    ///
    /// Pops `depth` meters from the top (drawing from basement if explicit layers are thinner
    /// than `depth`), computes the thickness-weighted composition and age histograms, and pushes
    /// back a single well-mixed, fragmented (`fragmented_fraction = 1.0`) layer of thickness `depth`.
    /// Conserves every material's thickness and age distribution identically.
    pub fn mix_top(
        &mut self,
        depth: f64,
        n_materials: usize,
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !(depth > 0.0) || !depth.is_finite() || n_materials == 0 {
            return;
        }
        // Fast path: if the column is bare already-fragmented basement, no-op.
        if self.layers.is_empty() && (self.basement_fragmented - 1.0).abs() <= merge_tolerance {
            return;
        }
        // Fast path: if the top layer is already thicker than `depth` AND already fragmented, no-op.
        if let Some(top) = self.layers.last() {
            if top.thickness >= depth && (top.fragmented_fraction - 1.0).abs() <= merge_tolerance {
                return;
            }
        }
        let (popped, popped_ages) = self.pop_with_ages(depth, n_materials);
        let sum: f64 = popped.iter().sum();
        if !(sum > 0.0) {
            return;
        }
        let inv = 1.0 / sum;
        let fracs: Vec<f64> = popped.into_iter().map(|v| v * inv).collect();
        let norm_ages = normalize_age_vols(&popped_ages, sum);
        self.push_with_ages(
            sum,
            &fracs,
            1.0,
            &norm_ages,
            merge_tolerance,
            min_layer_thickness,
            max_layers,
        );
    }

    /// Thickness-weighted age histogram for `material_id` averaged over the top `depth` meters
    /// (returns a dense vector of length `n_bins` with fractional abundance in each age bin).
    pub fn surface_age_histogram(
        &self,
        material_id: usize,
        depth: f64,
        n_bins: usize,
    ) -> Vec<f64> {
        let mut hist = vec![0.0_f64; n_bins];
        if n_bins == 0 {
            return hist;
        }
        if !(depth > 0.0) {
            if let Some(top) = self.layers.last() {
                for &e in top.age_bins.iter() {
                    if e.mat() == material_id {
                        let b = e.bin() as usize;
                        if b < n_bins {
                            hist[b] += e.val as f64;
                        }
                    }
                }
            }
            return hist;
        }
        let mut rem = depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            for &e in layer.age_bins.iter() {
                if e.mat() == material_id {
                    let b = e.bin() as usize;
                    if b < n_bins {
                        hist[b] += take * (e.val as f64);
                    }
                }
            }
            rem -= take;
        }
        let inv = 1.0 / depth;
        for h in &mut hist {
            *h *= inv;
        }
        hist
    }

    /// Thickness-weighted average composition over the top `depth` meters of the column.
    /// If `depth <= 0.0`, returns the top explicit layer's composition (or pure basement).
    pub fn surface_fractions(&self, depth: f64, n_materials: usize) -> Vec<f64> {
        let mut out = vec![0.0_f64; n_materials];
        if n_materials == 0 {
            return out;
        }
        if !(depth > 0.0) {
            if let Some(top) = self.layers.last() {
                out.copy_from_slice(&top.fractions);
            } else if self.basement_id < n_materials {
                out[self.basement_id] = 1.0;
            }
            return out;
        }

        let mut rem = depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            for (m, &f) in layer.fractions.iter().enumerate() {
                out[m] += take * f;
            }
            rem -= take;
        }
        if rem > 0.0 && self.basement_id < n_materials {
            out[self.basement_id] += rem;
        }
        let inv = 1.0 / depth;
        for v in &mut out {
            *v = (*v * inv).clamp(0.0, 1.0);
        }
        out
    }

    /// Return a top-down virtual drill core down to `max_depth` meters as `(thickness, fractions, fragmented_fraction)`.
    pub fn sample_core(&self, max_depth: f64, n_materials: usize) -> Vec<(f64, Vec<f64>, f64)> {
        let mut core = Vec::new();
        if !(max_depth > 0.0) || n_materials == 0 {
            return core;
        }
        let mut rem = max_depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            core.push((take, layer.fractions.to_vec(), layer.fragmented_fraction));
            rem -= take;
        }
        if rem > 0.0 && self.basement_id < n_materials {
            let mut base = vec![0.0; n_materials];
            base[self.basement_id] = 1.0;
            core.push((rem, base, self.basement_fragmented));
        }
        core
    }
}

/// Global per-face compositional stratigraphy container backed by Rust vectors.
#[derive(Clone, Debug)]
pub struct CompositionStack {
    pub n_face: usize,
    pub materials: Vec<MaterialSpec>,
    pub columns: Vec<FaceColumn>,
    pub merge_tolerance: f64,
    pub min_layer_thickness: f64,
    pub max_layers_per_face: usize,
    pub transport_mode: TransportMode,
    /// Secondary-crater / ballistic-sedimentation mixing multiplier (`z_sec = factor * sqrt(2 * K_c)`).
    pub secondary_mixing_factor: f64,
    /// Minton et al. (2019) -> Costello et al. (2018, 2020) secondary-gardening conversion parameters.
    pub secondary_mixing_params: SecondaryMixingParams,
    /// Optional age-binning configuration for age-tracked materials (e.g. 50 Ma bins over 3 Ga).
    pub age_bin_config: Option<AgeBinConfig>,
    /// Tier-1 impact glass spherule production & shock/melt destruction rules.
    pub glass_productions: Vec<GlassProductionConfig>,
    /// Optional registered material ID into which emplaced crater ejecta is converted.
    pub ejecta_material_id: Option<usize>,
    /// Optional registered material ID into which crater floor breccia lenses are converted.
    pub breccia_material_id: Option<usize>,
}

impl CompositionStack {
    pub fn new(n_face: usize) -> Self {
        Self {
            n_face,
            materials: Vec::new(),
            columns: (0..n_face).map(|_| FaceColumn::new(0)).collect(),
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.1,
            secondary_mixing_params: SecondaryMixingParams::default(),
            age_bin_config: None,
            glass_productions: Vec::new(),
            ejecta_material_id: None,
            breccia_material_id: None,
        }
    }

    pub fn set_deposit_materials(
        &mut self,
        ejecta: Option<&str>,
        breccia: Option<&str>,
    ) -> Result<(), String> {
        let eid = match ejecta {
            Some(name) => Some(
                self.material_index(name)
                    .ok_or_else(|| format!("Unknown ejecta material '{name}'"))?,
            ),
            None => None,
        };
        let bid = match breccia {
            Some(name) => Some(
                self.material_index(name)
                    .ok_or_else(|| format!("Unknown breccia material '{name}'"))?,
            ),
            None => None,
        };
        self.ejecta_material_id = eid;
        self.breccia_material_id = bid;
        Ok(())
    }

    pub fn set_age_bins(
        &mut self,
        time_start: f64,
        time_end: f64,
        bin_width: f64,
    ) -> Result<(), String> {
        self.age_bin_config = Some(AgeBinConfig::new(time_start, time_end, bin_width)?);
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_glass_production(
        &mut self,
        material_name: &str,
        glass_fraction: f64,
        onset_radius_ratio: f64,
        shock_radius_ratio: f64,
        melt_energy: f64,
        source_material: Option<&str>,
        min_crater_distance: Option<f64>,
        max_crater_distance: Option<f64>,
        crater_name: Option<&str>,
        emplace_interior_melt: bool,
    ) -> Result<(), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let source_material_id = match source_material {
            Some(name) => Some(
                self.material_index(name)
                    .ok_or_else(|| format!("Unknown source material {name:?}"))?,
            ),
            None => None,
        };
        if !glass_fraction.is_finite() || !(0.0..=1.0).contains(&glass_fraction) {
            return Err("glass_fraction must be in [0, 1]".into());
        }
        if !onset_radius_ratio.is_finite() || onset_radius_ratio < 0.0 {
            return Err("onset_radius_ratio must be finite and non-negative".into());
        }
        if !shock_radius_ratio.is_finite() || shock_radius_ratio < 1.0 {
            return Err("shock_radius_ratio must be >= 1.0".into());
        }
        if !melt_energy.is_finite() || melt_energy <= 0.0 {
            return Err("melt_energy must be positive".into());
        }
        if let Some(d) = min_crater_distance {
            if !d.is_finite() || d < 0.0 {
                return Err("min_crater_distance must be finite and non-negative".into());
            }
        }
        if let Some(d) = max_crater_distance {
            if !d.is_finite() || d < 0.0 {
                return Err("max_crater_distance must be finite and non-negative".into());
            }
        }
        let track_age = self.materials[idx].track_age;
        let clean_name = crater_name
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty());
        let cfg = GlassProductionConfig {
            material_id: idx,
            glass_fraction,
            onset_radius_ratio,
            shock_radius_ratio,
            melt_energy,
            source_material_id,
            min_crater_distance,
            max_crater_distance,
            crater_name: clean_name,
            emplace_interior_melt,
            track_age,
        };
        if let Some(existing) = self.glass_productions.iter_mut().find(|g| g.material_id == idx) {
            *existing = cfg;
        } else {
            self.glass_productions.push(cfg);
        }
        Ok(())
    }

    /// Compute the mean age-binned abundance of `material_name` averaged over the top `depth`
    /// meters across `face_indices` (or all faces if `None`).
    pub fn age_distribution(
        &self,
        material_name: &str,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Result<(Vec<f64>, Vec<f64>), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let cfg = self
            .age_bin_config
            .ok_or_else(|| "Age bins are not configured; call set_age_bins() first".to_string())?;
        let n_bins = cfg.n_bins();
        let centers = cfg.bin_centers();

        let (sum_hist, count): (Vec<f64>, usize) = match face_indices {
            None => {
                let s = self
                    .columns
                    .par_iter()
                    .map(|col| col.surface_age_histogram(idx, depth, n_bins))
                    .reduce(
                        || vec![0.0_f64; n_bins],
                        |mut a, b| {
                            for (va, vb) in a.iter_mut().zip(b.iter()) {
                                *va += *vb;
                            }
                            a
                        },
                    );
                (s, self.columns.len())
            }
            Some(indices) => {
                let s = indices
                    .par_iter()
                    .map(|&fi| self.columns[fi as usize].surface_age_histogram(idx, depth, n_bins))
                    .reduce(
                        || vec![0.0_f64; n_bins],
                        |mut a, b| {
                            for (va, vb) in a.iter_mut().zip(b.iter()) {
                                *va += *vb;
                            }
                            a
                        },
                    );
                (s, indices.len())
            }
        };
        let inv = if count > 0 { 1.0 / count as f64 } else { 0.0 };
        let mean_hist: Vec<f64> = sum_hist.into_iter().map(|v| v * inv).collect();
        Ok((centers, mean_hist))
    }

    pub fn n_materials(&self) -> usize {
        self.materials.len()
    }

    pub fn material_index(&self, name: &str) -> Option<usize> {
        self.materials.iter().position(|m| m.name == name)
    }

    /// Register a new material, extending all existing layer fraction vectors with `0.0`.
    pub fn add_material(&mut self, spec: MaterialSpec) -> Result<usize, String> {
        if !spec.albedo.is_finite() || !(0.0..=1.0).contains(&spec.albedo) {
            return Err(format!(
                "Material albedo must be between 0.0 and 1.0, got {}",
                spec.albedo
            ));
        }
        if let Some(idx) = self.material_index(&spec.name) {
            self.materials[idx] = spec;
            return Ok(idx);
        }
        let idx = self.materials.len();
        self.materials.push(spec);
        for col in &mut self.columns {
            for layer in &mut col.layers {
                let mut v = layer.fractions.to_vec();
                v.push(0.0);
                layer.fractions = v.into_boxed_slice();
            }
        }
        Ok(idx)
    }

    /// Estimate total heap + inline memory footprint of this `CompositionStack` in bytes.
    pub fn memory_bytes(&self) -> usize {
        let mut bytes = std::mem::size_of::<Self>()
            + self.columns.capacity() * std::mem::size_of::<FaceColumn>();
        for col in &self.columns {
            bytes += col.layers.capacity() * std::mem::size_of::<Layer>();
            for l in &col.layers {
                bytes += l.fractions.len() * std::mem::size_of::<f64>();
                bytes += l.age_bins.len() * std::mem::size_of::<AgeEntry>();
            }
        }
        bytes
    }

    /// Set the semi-infinite basement material uniformly across all faces.
    pub fn set_basement_uniform(
        &mut self,
        material_name: &str,
        fragmented: f64,
    ) -> Result<(), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let frag = fragmented.clamp(0.0, 1.0);
        for col in &mut self.columns {
            col.basement_id = idx;
            col.basement_fragmented = frag;
        }
        Ok(())
    }

    /// Set the semi-infinite basement material per face from an array of material indices.
    pub fn set_basement_per_face(
        &mut self,
        basement_ids: &[usize],
        fragmented: f64,
    ) -> Result<(), String> {
        if basement_ids.len() != self.n_face {
            return Err(format!(
                "basement_ids length ({}) does not match n_face ({})",
                basement_ids.len(),
                self.n_face
            ));
        }
        let nm = self.n_materials();
        if basement_ids.iter().any(|&id| id >= nm) {
            return Err(format!("basement_id out of bounds (n_materials={nm})"));
        }
        let frag = fragmented.clamp(0.0, 1.0);
        for (col, &id) in self.columns.iter_mut().zip(basement_ids.iter()) {
            col.basement_id = id;
            col.basement_fragmented = frag;
        }
        Ok(())
    }

    /// Push a pure initial layer of `material_name` with per-face `thicknesses` (m) and
    /// `fragmented_fraction` in `[0, 1]` (`0.0` = competent bedrock, `1.0` = fragmented regolith).
    pub fn add_initial_layer(
        &mut self,
        material_name: &str,
        thicknesses: &[f64],
        fragmented: f64,
    ) -> Result<(), String> {
        if thicknesses.len() != self.n_face {
            return Err(format!(
                "thicknesses length ({}) does not match n_face ({})",
                thicknesses.len(),
                self.n_face
            ));
        }
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let mut fracs = vec![0.0_f64; self.n_materials()];
        fracs[idx] = 1.0;

        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let frag = fragmented.clamp(0.0, 1.0);
        self.columns
            .par_iter_mut()
            .zip(thicknesses.par_iter())
            .for_each(|(col, &t)| {
                if t > 0.0 {
                    col.push(t, &fracs, frag, merge_tol, min_thick, max_layers);
                }
            });
        Ok(())
    }

    /// Compute contiguous surface regolith thickness (m) per face (layers with
    /// `fragmented_fraction >= threshold` summed top-down).
    pub fn regolith_thickness(
        &self,
        threshold: f64,
        face_indices: Option<&[i64]>,
    ) -> Array1<f64> {
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.regolith_thickness(threshold))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi as usize].regolith_thickness(threshold))
                .collect(),
        };
        Array1::from_vec(out)
    }

    /// Compute total integrated fragmented (regolith) thickness (m) across all explicit layers per face.
    pub fn fragmented_thickness(&self, face_indices: Option<&[i64]>) -> Array1<f64> {
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.fragmented_thickness())
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi as usize].fragmented_thickness())
                .collect(),
        };
        Array1::from_vec(out)
    }

    /// Compute total integrated thickness (m) of a specific material across all explicit layers per face.
    pub fn material_thickness(
        &self,
        material: &str,
        face_indices: Option<&[i64]>,
    ) -> Result<Array1<f64>, String> {
        let mid = self
            .material_index(material)
            .ok_or_else(|| format!("Unknown material '{material}'"))?;
        let col_thick = |col: &FaceColumn| -> f64 {
            col.layers
                .iter()
                .map(|l| l.thickness * l.fractions.get(mid).copied().unwrap_or(0.0))
                .sum()
        };
        let out: Vec<f64> = match face_indices {
            None => self.columns.par_iter().map(col_thick).collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| col_thick(&self.columns[fi as usize]))
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute thickness-weighted average fragmented fraction over the top `depth` meters per face.
    pub fn surface_fragmented_fraction(
        &self,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Array1<f64> {
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.surface_fragmented_fraction(depth))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi as usize].surface_fragmented_fraction(depth))
                .collect(),
        };
        Array1::from_vec(out)
    }

    /// Compute the surface fraction of `material_name` averaged over the top `depth` meters
    /// for all faces (or a subset of `face_indices`).
    pub fn surface_fraction(
        &self,
        material_name: &str,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Result<Array1<f64>, String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let nm = self.n_materials();

        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.surface_fractions(depth, nm)[idx])
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| {
                    let f = fi as usize;
                    if f < self.n_face {
                        self.columns[f].surface_fractions(depth, nm)[idx]
                    } else {
                        f64::NAN
                    }
                })
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute the surface albedo (weighted sum of material albedos) averaged over the top
    /// `depth` meters for all faces (or a subset of `face_indices`).
    pub fn surface_albedo(
        &self,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Result<Array1<f64>, String> {
        let nm = self.n_materials();
        if nm == 0 {
            let len = face_indices.map_or(self.n_face, |fi| fi.len());
            return Ok(Array1::from_elem(len, default_albedo()));
        }
        let albedos: Vec<f64> = self.materials.iter().map(|m| m.albedo).collect();
        let eval_col = |col: &FaceColumn| -> f64 {
            let fracs = col.surface_fractions(depth, nm);
            fracs
                .iter()
                .zip(albedos.iter())
                .map(|(&f, &a)| f * a)
                .sum::<f64>()
                .clamp(0.0, 1.0)
        };
        let out: Vec<f64> = match face_indices {
            None => self.columns.par_iter().map(eval_col).collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| {
                    let f = fi as usize;
                    if f < self.n_face {
                        eval_col(&self.columns[f])
                    } else {
                        f64::NAN
                    }
                })
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Sample a virtual drill core on face `face_index` down to `max_depth` meters.
    pub fn sample_core(
        &self,
        face_index: usize,
        max_depth: f64,
    ) -> Result<Vec<(f64, Vec<f64>, f64)>, String> {
        if face_index >= self.n_face {
            return Err(format!(
                "face_index {face_index} out of bounds (n_face={})",
                self.n_face
            ));
        }
        Ok(self.columns[face_index].sample_core(max_depth, self.n_materials()))
    }

    /// Vertically mix (garden) the top `mixing_depths[f]` meters of each face column in parallel.
    pub fn apply_vertical_mixing(&mut self, mixing_depths: &[f64]) -> Result<(), String> {
        if mixing_depths.len() != self.n_face {
            return Err(format!(
                "mixing_depths length ({}) does not match n_face ({})",
                mixing_depths.len(),
                self.n_face
            ));
        }
        let nm = self.n_materials();
        if nm == 0 {
            return Ok(());
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        self.columns
            .par_iter_mut()
            .zip(mixing_depths.par_iter())
            .for_each(|(col, &d)| {
                if d > 0.0 {
                    col.mix_top(d, nm, merge_tol, min_thick, max_layers);
                }
            });
        Ok(())
    }

    /// Apply stochastic Gault (1974) / Costello et al. (2018) Poisson overturning to a subset of faces.
    ///
    /// `depths` must be strictly increasing positive depths (m) and `probs` must be the corresponding
    /// non-increasing cumulative probability `P(>=1 overturn to depth >= z)` in `[0, 1]`.
    /// Each face independently samples a stochastic mixing depth `z_mix` using a deterministic RNG
    /// seeded from `(seed, face_index)` so results are reproducible and parallel-safe.
    pub fn apply_poisson_mixing(
        &mut self,
        face_indices: &[i64],
        depths: &[f64],
        probs: &[f64],
        seed: u64,
    ) -> Result<usize, String> {
        if depths.len() != probs.len() {
            return Err("depths and probs must have the same length".into());
        }
        let nm = self.n_materials();
        if nm == 0 || depths.is_empty() || face_indices.is_empty() {
            return Ok(0);
        }
        let p_max = probs[0];
        if !(p_max > 0.0) {
            return Ok(0);
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let n_bins = depths.len();
        let log_depths: Vec<f64> = depths.iter().map(|&d| d.ln()).collect();

        let sample_face = |fi: i64| -> Option<(usize, f64)> {
            let f = fi as usize;
            if f >= self.n_face {
                return None;
            }
            let col = &self.columns[f];
            if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                return None;
            }
            let face_seed = seed ^ (fi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let u: f64 = splitmix64_unit_f64(face_seed);
            if u >= p_max {
                return None;
            }
            // `probs` is non-increasing: find largest index k where probs[k] >= u
            let mut lo = 0usize;
            let mut hi = n_bins;
            while lo + 1 < hi {
                let mid = (lo + hi) / 2;
                if probs[mid] >= u {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let z_mix = if lo + 1 < n_bins && probs[lo] > probs[lo + 1] {
                let frac = (probs[lo] - u) / (probs[lo] - probs[lo + 1]);
                (log_depths[lo] + frac * (log_depths[lo + 1] - log_depths[lo])).exp()
            } else {
                depths[lo]
            };
            if !(z_mix > 0.0) {
                return None;
            }
            // Skip faces whose top layer is already thicker than `z_mix` and already fragmented.
            if let Some(top) = col.layers.last() {
                if top.thickness >= z_mix && (top.fragmented_fraction - 1.0).abs() <= merge_tol {
                    return None;
                }
            }
            Some((f, z_mix))
        };

        let sampled: Vec<(usize, f64)> = if face_indices.len() >= 1024 {
            face_indices.par_iter().filter_map(|&fi| sample_face(fi)).collect()
        } else {
            face_indices.iter().filter_map(|&fi| sample_face(fi)).collect()
        };

        let n_mixed = sampled.len();
        if n_mixed == 0 {
            return Ok(0);
        }
        if n_mixed >= 64 {
            let mut z_mix = vec![0.0_f64; self.n_face];
            for &(f, z) in &sampled {
                z_mix[f] = z;
            }
            self.columns
                .par_iter_mut()
                .zip(z_mix.par_iter())
                .for_each(|(col, &z)| {
                    if z > 0.0 {
                        col.mix_top(z, nm, merge_tol, min_thick, max_layers);
                    }
                });
        } else {
            for (f, z_mix) in sampled {
                self.columns[f].mix_top(z_mix, nm, merge_tol, min_thick, max_layers);
            }
        }
        Ok(n_mixed)
    }

    /// Apply stochastic Poisson vertical mixing across all face-size bins in a single call.
    ///
    /// Returns the total number of faces whose columns were actually mixed.
    pub fn apply_poisson_mixing_binned(
        &mut self,
        bin_indices: &[&[i64]],
        bin_depths: &[&[f64]],
        bin_probs: &[&[f64]],
        seed: u64,
    ) -> Result<usize, String> {
        if bin_indices.len() != bin_depths.len() || bin_indices.len() != bin_probs.len() {
            return Err("bin_indices, bin_depths, and bin_probs must have the same length".into());
        }
        let nm = self.n_materials();
        if nm == 0 || bin_indices.is_empty() {
            return Ok(0);
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let mut z_mix = vec![0.0_f64; self.n_face];
        let mut total_sampled = 0usize;

        for (b, ((fi, depths), probs)) in bin_indices
            .iter()
            .zip(bin_depths.iter())
            .zip(bin_probs.iter())
            .enumerate()
        {
            if depths.len() != probs.len() {
                return Err("depths and probs must have the same length".into());
            }
            if depths.is_empty() || fi.is_empty() || !(probs[0] > 0.0) {
                continue;
            }
            let p_max = probs[0];
            let n_bins = depths.len();
            let log_depths: Vec<f64> = depths.iter().map(|&d| d.ln()).collect();
            let bin_seed = seed ^ ((b as u64).wrapping_add(1)).wrapping_mul(0xD1B5_4A32_D192_ED03);

            let sample_face = |face_i: i64| -> Option<(usize, f64)> {
                let f = face_i as usize;
                if f >= self.n_face {
                    return None;
                }
                let col = &self.columns[f];
                if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                    return None;
                }
                let face_seed = bin_seed ^ (face_i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                let u: f64 = splitmix64_unit_f64(face_seed);
                if u >= p_max {
                    return None;
                }
                let mut lo = 0usize;
                let mut hi = n_bins;
                while lo + 1 < hi {
                    let mid = (lo + hi) / 2;
                    if probs[mid] >= u {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                }
                let z = if lo + 1 < n_bins && probs[lo] > probs[lo + 1] {
                    let frac = (probs[lo] - u) / (probs[lo] - probs[lo + 1]);
                    (log_depths[lo] + frac * (log_depths[lo + 1] - log_depths[lo])).exp()
                } else {
                    depths[lo]
                };
                if !(z > 0.0) {
                    return None;
                }
                if let Some(top) = col.layers.last() {
                    if top.thickness >= z && (top.fragmented_fraction - 1.0).abs() <= merge_tol {
                        return None;
                    }
                }
                Some((f, z))
            };

            let sampled: Vec<(usize, f64)> = if fi.len() >= 1024 {
                fi.par_iter().filter_map(|&face_i| sample_face(face_i)).collect()
            } else {
                fi.iter().filter_map(|&face_i| sample_face(face_i)).collect()
            };
            total_sampled += sampled.len();
            for (f, z) in sampled {
                if z > z_mix[f] {
                    z_mix[f] = z;
                }
            }
        }

        if total_sampled == 0 {
            return Ok(0);
        }

        self.columns
            .par_iter_mut()
            .zip(z_mix.par_iter())
            .for_each(|(col, &z)| {
                if z > 0.0 {
                    col.mix_top(z, nm, merge_tol, min_thick, max_layers);
                }
            });
        Ok(total_sampled)
    }

    /// Per-face count of explicit layers.
    pub fn layer_counts(&self) -> Array1<u64> {
        Array1::from_vec(self.columns.iter().map(|c| c.layers.len() as u64).collect())
    }

    /// Return the total volume [m^3] of each material above a fixed elevation `datum` across
    /// `face_indices` (or all faces if `None`), including both explicit layers and the underlying
    /// semi-infinite basement down to `datum`.
    ///
    /// Because this accounts for material compressed into or excavated from the basement, it is
    /// strictly conserved under lateral diffusion, slope collapse, vertical mixing, and layer
    /// compression whenever `datum` lies below the deepest disturbance.
    pub fn material_volumes_above_datum(
        &self,
        face_area: ArrayView1<'_, f64>,
        face_elevation: ArrayView1<'_, f64>,
        datum: f64,
        face_indices: Option<&[usize]>,
    ) -> Vec<f64> {
        let nm = self.n_materials();
        let mut vols = vec![0.0_f64; nm];
        if nm == 0 {
            return vols;
        }
        let mut accum_face = |col: &FaceColumn, area: f64, elev: f64| {
            if !(area > 0.0) {
                return;
            }
            let mut rem = (elev - datum).max(0.0);
            for l in col.layers.iter().rev() {
                if !(rem > 0.0) {
                    break;
                }
                let take = l.thickness.min(rem);
                let lv = take * area;
                for m in 0..nm {
                    vols[m] += lv * l.fractions[m];
                }
                rem -= take;
            }
            if rem > 0.0 && col.basement_id < nm {
                vols[col.basement_id] += rem * area;
            }
        };
        match face_indices {
            Some(indices) => {
                for (i, &g) in indices.iter().enumerate() {
                    if g < self.n_face {
                        accum_face(&self.columns[g], face_area[i], face_elevation[i]);
                    }
                }
            }
            None => {
                for g in 0..self.n_face {
                    accum_face(&self.columns[g], face_area[g], face_elevation[g]);
                }
            }
        }
        vols
    }

    /// Return the total volume [m^3] of each material currently stored in explicit layers across
    /// `face_indices` (or all faces if `None`). Useful for volume-conservation auditing.
    pub fn explicit_material_volumes(
        &self,
        face_area: ArrayView1<'_, f64>,
        face_indices: Option<&[usize]>,
    ) -> Vec<f64> {
        let nm = self.n_materials();
        let mut vols = vec![0.0_f64; nm];
        if nm == 0 {
            return vols;
        }
        match face_indices {
            Some(indices) => {
                for (i, &g) in indices.iter().enumerate() {
                    let area = face_area[i];
                    if g < self.n_face && area > 0.0 {
                        for l in &self.columns[g].layers {
                            let lv = l.thickness * area;
                            for m in 0..nm {
                                vols[m] += lv * l.fractions[m];
                            }
                        }
                    }
                }
            }
            None => {
                for (g, col) in self.columns.iter().enumerate() {
                    let area = face_area[g];
                    if area > 0.0 {
                        for l in &col.layers {
                            let lv = l.thickness * area;
                            for m in 0..nm {
                                vols[m] += lv * l.fractions[m];
                            }
                        }
                    }
                }
            }
        }
        vols
    }

    /// Apply exact volume-conserving lateral material transport across mesh edges on either a
    /// local region (`face_indices = Some(...)`) or the full surface (`None`).
    pub fn apply_lateral_transport_subset(
        &mut self,
        face_indices: Option<&[usize]>,
        face_area: ArrayView1<'_, f64>,
        transfers: &[crate::surface::EdgeTransfer],
    ) {
        let nm = self.n_materials();
        if nm == 0 || transfers.is_empty() {
            return;
        }
        let cfg = CraterTransportConfig {
            n_materials: nm,
            transport_mode: self.transport_mode,
            merge_tolerance: self.merge_tolerance,
            min_layer_thickness: self.min_layer_thickness,
            max_layers_per_face: self.max_layers_per_face,
            secondary_mixing_factor: self.secondary_mixing_factor,
            secondary_mixing_params: self.secondary_mixing_params,
            age_bin_config: self.age_bin_config,
            glass_productions: self.glass_productions.clone(),
            ejecta_material_id: self.ejecta_material_id,
            breccia_material_id: self.breccia_material_id,
            ejecta_track_age: self
                .ejecta_material_id
                .and_then(|id| self.materials.get(id))
                .is_some_and(|m| m.track_age),
            breccia_track_age: self
                .breccia_material_id
                .and_then(|id| self.materials.get(id))
                .is_some_and(|m| m.track_age),
        };
        match face_indices {
            Some(indices) => {
                let mut local_cols: Vec<FaceColumn> = indices
                    .iter()
                    .map(|&g| std::mem::replace(&mut self.columns[g], FaceColumn::new(0)))
                    .collect();
                apply_lateral_transport(&mut local_cols, face_area, transfers, &cfg);
                for (&g, col) in indices.iter().zip(local_cols.into_iter()) {
                    self.columns[g] = col;
                }
            }
            None => {
                apply_lateral_transport(&mut self.columns, face_area, transfers, &cfg);
            }
        }
    }

    /// Export this `CompositionStack` into a [`RaggedFaceData`] (`kind="record"`) suitable for
    /// attaching to `Surface.ragged` and persisting in `surface.zarr/ragged_shards/`.
    pub fn to_ragged_face_data(&self) -> Result<RaggedFaceData, String> {
        let mut fields = BTreeMap::new();
        fields.insert("thickness".to_string(), RaggedDtype::F64);
        fields.insert("fragmented".to_string(), RaggedDtype::F32);
        for mat in &self.materials {
            fields.insert(mat.name.clone(), RaggedDtype::F32);
        }

        // Check if any layer across the mesh has sparse age entries; if so, emit a compact
        // 2-level nested ragged dataset (`age_entries: [{key: u32, frac: f32}]`) rather than
        // expanding every populated `(material, bin)` into a dense per-layer f32 column.
        let has_any_ages = self
            .columns
            .iter()
            .any(|col| col.layers.iter().any(|l| !l.age_bins.is_empty()));

        let mut attrs = Map::new();
        attrs.insert(
            "materials".to_string(),
            serde_json::to_value(&self.materials).map_err(|e| e.to_string())?,
        );
        attrs.insert(
            "transport_mode".to_string(),
            serde_json::to_value(self.transport_mode).map_err(|e| e.to_string())?,
        );
        attrs.insert("merge_tolerance".to_string(), Value::from(self.merge_tolerance));
        attrs.insert(
            "min_layer_thickness".to_string(),
            Value::from(self.min_layer_thickness),
        );
        attrs.insert(
            "max_layers_per_face".to_string(),
            Value::from(self.max_layers_per_face as u64),
        );
        attrs.insert(
            "secondary_mixing_factor".to_string(),
            Value::from(self.secondary_mixing_factor),
        );
        if let Some(ab) = self.age_bin_config {
            attrs.insert(
                "age_bin_config".to_string(),
                serde_json::to_value(ab).map_err(|e| e.to_string())?,
            );
        }
        if !self.glass_productions.is_empty() {
            attrs.insert(
                "glass_productions".to_string(),
                serde_json::to_value(&self.glass_productions).map_err(|e| e.to_string())?,
            );
        }
        if let Some(eid) = self.ejecta_material_id {
            attrs.insert("ejecta_material_id".to_string(), Value::from(eid as u64));
        }
        if let Some(bid) = self.breccia_material_id {
            attrs.insert("breccia_material_id".to_string(), Value::from(bid as u64));
        }
        // Store per-face basement IDs compactly (uniform scalar if all identical, else array)
        let first_base = self.columns.first().map(|c| c.basement_id).unwrap_or(0);
        if self.columns.iter().all(|c| c.basement_id == first_base) {
            attrs.insert("basement_uniform".to_string(), Value::from(first_base as u64));
        } else {
            let bases: Vec<u64> = self.columns.iter().map(|c| c.basement_id as u64).collect();
            attrs.insert(
                "basement_per_face".to_string(),
                serde_json::to_value(bases).map_err(|e| e.to_string())?,
            );
        }
        let first_frag = self
            .columns
            .first()
            .map(|c| c.basement_fragmented)
            .unwrap_or(0.0);
        if self
            .columns
            .iter()
            .all(|c| (c.basement_fragmented - first_frag).abs() <= 1e-12)
        {
            attrs.insert(
                "basement_fragmented_uniform".to_string(),
                Value::from(first_frag),
            );
        } else {
            let frags: Vec<f64> = self.columns.iter().map(|c| c.basement_fragmented).collect();
            attrs.insert(
                "basement_fragmented_per_face".to_string(),
                serde_json::to_value(frags).map_err(|e| e.to_string())?,
            );
        }

        let nm = self.n_materials();
        if has_any_ages {
            let mut inner_fields = BTreeMap::new();
            inner_fields.insert("key".to_string(), RaggedDtype::U32);
            inner_fields.insert("frac".to_string(), RaggedDtype::F32);
            let mut rdata = RaggedFaceData::new_nested(
                self.n_face,
                fields,
                "age_entries".to_string(),
                inner_fields,
                attrs,
            );
            for (f, col) in self.columns.iter().enumerate() {
                if col.layers.is_empty() {
                    continue;
                }
                let n_l = col.layers.len();
                let mut outer_map = BTreeMap::new();
                let mut thicks = Vec::with_capacity(n_l);
                let mut frags = Vec::with_capacity(n_l);
                let mut mat_vecs: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(n_l)).collect();
                let mut inner_offsets = Vec::with_capacity(n_l + 1);
                inner_offsets.push(0u64);
                let total_entries: usize = col.layers.iter().map(|l| l.age_bins.len()).sum();
                let mut keys = Vec::with_capacity(total_entries);
                let mut vals = Vec::with_capacity(total_entries);
                for l in &col.layers {
                    thicks.push(l.thickness);
                    frags.push(l.fragmented_fraction as f32);
                    for m in 0..nm {
                        mat_vecs[m].push(l.fractions[m] as f32);
                    }
                    for &e in l.age_bins.iter() {
                        keys.push(e.key);
                        vals.push(e.val);
                    }
                    inner_offsets.push(keys.len() as u64);
                }
                outer_map.insert("thickness".to_string(), RaggedCol::F64(thicks));
                outer_map.insert("fragmented".to_string(), RaggedCol::F32(frags));
                for (m, mat) in self.materials.iter().enumerate() {
                    outer_map.insert(
                        mat.name.clone(),
                        RaggedCol::F32(std::mem::take(&mut mat_vecs[m])),
                    );
                }
                let mut inner_map = BTreeMap::new();
                inner_map.insert("key".to_string(), RaggedCol::U32(keys));
                inner_map.insert("frac".to_string(), RaggedCol::F32(vals));
                rdata.set_face_nested(f, outer_map, inner_offsets, inner_map)?;
            }
            return Ok(rdata);
        }

        let mut rdata = RaggedFaceData::new_record(self.n_face, fields, attrs);
        for (f, col) in self.columns.iter().enumerate() {
            if col.layers.is_empty() {
                continue;
            }
            let n_l = col.layers.len();
            let mut map = BTreeMap::new();
            let mut thicks = Vec::with_capacity(n_l);
            let mut frags = Vec::with_capacity(n_l);
            let mut mat_vecs: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(n_l)).collect();
            for l in &col.layers {
                thicks.push(l.thickness);
                frags.push(l.fragmented_fraction as f32);
                for m in 0..nm {
                    mat_vecs[m].push(l.fractions[m] as f32);
                }
            }
            map.insert("thickness".to_string(), RaggedCol::F64(thicks));
            map.insert("fragmented".to_string(), RaggedCol::F32(frags));
            for (m, mat) in self.materials.iter().enumerate() {
                map.insert(mat.name.clone(), RaggedCol::F32(std::mem::take(&mut mat_vecs[m])));
            }
            rdata.set_face_record(f, map)?;
        }
        Ok(rdata)
    }

    /// Reconstruct a [`CompositionStack`] from a saved [`RaggedFaceData`] record dataset.
    pub fn from_ragged_face_data(rdata: &RaggedFaceData) -> Result<Self, String> {
        let mut stack = Self::new(rdata.n_face());
        let attrs = rdata.attrs();
        if let Some(mats_val) = attrs.get("materials") {
            let mats: Vec<MaterialSpec> =
                serde_json::from_value(mats_val.clone()).map_err(|e| e.to_string())?;
            stack.materials = mats;
        }
        if let Some(tm_val) = attrs.get("transport_mode") {
            if let Ok(tm) = serde_json::from_value::<TransportMode>(tm_val.clone()) {
                stack.transport_mode = tm;
            }
        }
        if let Some(v) = attrs.get("merge_tolerance").and_then(|v| v.as_f64()) {
            stack.merge_tolerance = v;
        }
        if let Some(v) = attrs.get("min_layer_thickness").and_then(|v| v.as_f64()) {
            stack.min_layer_thickness = v;
        }
        if let Some(v) = attrs.get("max_layers_per_face").and_then(|v| v.as_u64()) {
            stack.max_layers_per_face = v as usize;
        }
        if let Some(v) = attrs
            .get("secondary_mixing_factor")
            .and_then(|v| v.as_f64())
        {
            stack.secondary_mixing_factor = v.max(0.0);
        }
        if let Some(ab_val) = attrs.get("age_bin_config") {
            if let Ok(ab) = serde_json::from_value::<AgeBinConfig>(ab_val.clone()) {
                stack.age_bin_config = Some(ab);
            }
        }
        if let Some(gps_val) = attrs.get("glass_productions") {
            if let Ok(gps) = serde_json::from_value::<Vec<GlassProductionConfig>>(gps_val.clone()) {
                stack.glass_productions = gps;
            }
        } else if let Some(gp_val) = attrs.get("glass_production") {
            if let Ok(gp) = serde_json::from_value::<GlassProductionConfig>(gp_val.clone()) {
                stack.glass_productions = vec![gp];
            }
        }
        if let Some(eid) = attrs.get("ejecta_material_id").and_then(|v| v.as_u64()) {
            let eid_u = eid as usize;
            if eid_u < stack.materials.len() {
                stack.ejecta_material_id = Some(eid_u);
            }
        }
        if let Some(bid) = attrs.get("breccia_material_id").and_then(|v| v.as_u64()) {
            let bid_u = bid as usize;
            if bid_u < stack.materials.len() {
                stack.breccia_material_id = Some(bid_u);
            }
        }
        if let Some(b) = attrs.get("basement_uniform").and_then(|v| v.as_u64()) {
            for col in &mut stack.columns {
                col.basement_id = b as usize;
            }
        } else if let Some(arr) = attrs.get("basement_per_face").and_then(|v| v.as_array()) {
            for (col, val) in stack.columns.iter_mut().zip(arr.iter()) {
                if let Some(b) = val.as_u64() {
                    col.basement_id = b as usize;
                }
            }
        }
        if let Some(bf) = attrs
            .get("basement_fragmented_uniform")
            .and_then(|v| v.as_f64())
        {
            for col in &mut stack.columns {
                col.basement_fragmented = bf.clamp(0.0, 1.0);
            }
        } else if let Some(arr) = attrs
            .get("basement_fragmented_per_face")
            .and_then(|v| v.as_array())
        {
            for (col, val) in stack.columns.iter_mut().zip(arr.iter()) {
                if let Some(bf) = val.as_f64() {
                    col.basement_fragmented = bf.clamp(0.0, 1.0);
                }
            }
        }

        let csr = rdata.to_csr(None)?;
        let offsets = &csr.outer_offsets;
        let thicks = match csr.outer_cols.get("thickness") {
            Some(RaggedCol::F64(v)) => v,
            _ => return Err("Missing f64 'thickness' column in composition ragged data".into()),
        };
        let frag_col: Option<&[f32]> = match csr.outer_cols.get("fragmented") {
            Some(RaggedCol::F32(v)) => Some(v.as_slice()),
            _ => None,
        };
        let nm = stack.n_materials();
        let mut mat_cols: Vec<&[f32]> = Vec::with_capacity(nm);
        for mat in &stack.materials {
            match csr.outer_cols.get(&mat.name) {
                Some(RaggedCol::F32(v)) => mat_cols.push(v.as_slice()),
                _ => return Err(format!("Missing f32 column {:?} in composition ragged data", mat.name)),
            }
        }
        // New compact sparse nested format: inner_offsets + inner_cols["key"], inner_cols["frac"]
        let nested_ages: Option<(&[u64], &[u32], &[f32])> = match (
            csr.inner_offsets.as_deref(),
            csr.inner_cols.get("key"),
            csr.inner_cols.get("frac"),
        ) {
            (Some(ioff), Some(RaggedCol::U32(keys)), Some(RaggedCol::F32(vals))) => {
                Some((ioff, keys.as_slice(), vals.as_slice()))
            }
            _ => None,
        };
        // Legacy dense age_columns format (backwards compatibility)
        let mut legacy_age_cols: Vec<(usize, u16, &[f32])> = Vec::new();
        if nested_ages.is_none() {
            if let Some(ac_val) = attrs.get("age_columns") {
                if let Ok(meta) = serde_json::from_value::<Vec<(usize, u16, String)>>(ac_val.clone()) {
                    for (m, b, name) in meta {
                        if let Some(RaggedCol::F32(v)) = csr.outer_cols.get(&name) {
                            legacy_age_cols.push((m, b, v.as_slice()));
                        }
                    }
                }
            }
        }
        for f in 0..rdata.n_face() {
            let s = offsets[f] as usize;
            let e = offsets[f + 1] as usize;
            if e > s {
                let mut layers = Vec::with_capacity(e - s);
                for k in s..e {
                    let mut fracs = Vec::with_capacity(nm);
                    let mut fsum = 0.0_f64;
                    for col in &mat_cols {
                        let v = (col[k] as f64).max(0.0);
                        fracs.push(v);
                        fsum += v;
                    }
                    let inv = if fsum > 0.0 { 1.0 / fsum } else { 0.0 };
                    if inv > 0.0 {
                        for v in &mut fracs {
                            *v = (*v * inv).clamp(0.0, 1.0);
                        }
                    }
                    let fragmented_fraction = frag_col
                        .map(|c| (c[k] as f64).clamp(0.0, 1.0))
                        .unwrap_or(0.0);
                    let scale = if inv > 0.0 { inv } else { 1.0 };
                    let age_bins: Box<[AgeEntry]> = if let Some((ioff, keys, vals)) = nested_ages {
                        let is = ioff[k] as usize;
                        let ie = ioff[k + 1] as usize;
                        if ie > is {
                            let mut entries: Vec<AgeEntry> = (is..ie)
                                .filter_map(|p| {
                                    let key = keys[p];
                                    let m = (key >> 16) as usize;
                                    let val = ((vals[p] as f64) * scale) as f32;
                                    if val > AGE_ENTRY_EPS && m < nm {
                                        Some(AgeEntry { key, val })
                                    } else {
                                        None
                                    }
                                })
                                .collect();
                            entries.sort_unstable_by_key(|en| en.key);
                            entries.into_boxed_slice()
                        } else {
                            Box::default()
                        }
                    } else if !legacy_age_cols.is_empty() {
                        let mut entries = Vec::new();
                        for &(m, b, col) in &legacy_age_cols {
                            let val = ((col[k] as f64) * scale) as f32;
                            if val > AGE_ENTRY_EPS && m < nm {
                                entries.push(AgeEntry::new(m, b, val));
                            }
                        }
                        entries.sort_unstable_by_key(|en| en.key);
                        entries.into_boxed_slice()
                    } else {
                        Box::default()
                    };
                    layers.push(Layer {
                        thickness: thicks[k],
                        fractions: fracs.into_boxed_slice(),
                        fragmented_fraction,
                        age_bins,
                    });
                }
                stack.columns[f].layers = layers;
            }
        }
        Ok(stack)
    }
}

/// Configuration passed into [`apply_crater_transport`] for a single crater.
#[derive(Clone, Debug)]
pub struct CraterTransportConfig {
    pub n_materials: usize,
    pub merge_tolerance: f64,
    pub min_layer_thickness: f64,
    pub max_layers_per_face: usize,
    pub transport_mode: TransportMode,
    /// Secondary-crater / ballistic-sedimentation mixing multiplier (`z_sec = factor * sqrt(2 * K_c)`).
    pub secondary_mixing_factor: f64,
    /// Minton et al. (2019) -> Costello et al. (2018, 2020) secondary-gardening conversion parameters.
    pub secondary_mixing_params: SecondaryMixingParams,
    /// Optional age-binning configuration.
    pub age_bin_config: Option<AgeBinConfig>,
    /// Impact glass spherule production & shock/melt destruction rules.
    pub glass_productions: Vec<GlassProductionConfig>,
    /// Optional registered material ID into which emplaced crater ejecta is converted.
    pub ejecta_material_id: Option<usize>,
    /// Optional registered material ID into which crater floor breccia lenses are converted.
    pub breccia_material_id: Option<usize>,
    /// Whether `ejecta_material_id` has age tracking enabled.
    pub ejecta_track_age: bool,
    /// Whether `breccia_material_id` has age tracking enabled.
    pub breccia_track_age: bool,
}

/// Apply crater excavation, floor breccia deposition, and ejecta deposition to a crater's local
/// face columns, including optional Huang et al. (2018) impact glass production & shock/melt destruction.
#[allow(clippy::too_many_arguments)]
pub fn apply_crater_transport(
    columns: &mut [FaceColumn],
    face_distance: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    crater_elevation_change: ArrayView1<'_, f64>,
    breccia_thickness: Option<ArrayView1<'_, f64>>,
    ejecta_thickness: ArrayView1<'_, f64>,
    cfg: &CraterTransportConfig,
    crater_event: Option<CraterEventInfo>,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 {
        return;
    }

    // Active glass rules with valid target material IDs
    let valid_glass_rules: Vec<GlassProductionConfig> = cfg
        .glass_productions
        .iter()
        .cloned()
        .filter(|gp| gp.material_id < nm)
        .collect();
    let glass_id_set: Vec<bool> = {
        let mut s = vec![false; nm];
        for gp in &valid_glass_rules {
            s[gp.material_id] = true;
        }
        s
    };

    // Precompute shock-destruction radius for each valid glass rule using each rule's own `melt_energy`
    let rule_r_shock: Vec<(GlassProductionConfig, f64)> = valid_glass_rules
        .iter()
        .map(|gp| {
            let r_s = match crater_event {
                Some(ev) => {
                    let fm = ev.melt_fraction_for(gp.melt_energy);
                    if fm > 0.0 {
                        let r_tc = if ev.transient_radius > 0.0 {
                            ev.transient_radius
                        } else {
                            0.85 * ev.radius
                        };
                        let r_melt = r_tc * fm.cbrt();
                        (gp.shock_radius_ratio * r_melt).min(r_tc)
                    } else {
                        0.0
                    }
                }
                None => 0.0,
            };
            (gp.clone(), r_s)
        })
        .collect();

    let event_age_bin: Option<u16> = match (cfg.age_bin_config, crater_event) {
        (Some(ab), Some(ev)) => ev.age_ma.and_then(|t| ab.bin_index(t)),
        _ => None,
    };
    let new_glass_bin: Option<u16> = if !valid_glass_rules.is_empty() {
        event_age_bin
    } else {
        None
    };
    let track_any_ages = cfg.age_bin_config.is_some();

    let destroy_shocked_glass =
        |f: usize, basement_id: usize, popped: &mut [f64], popped_ages: &mut Vec<(u32, f64)>| {
            for &(ref gp, r_shock) in &rule_r_shock {
                if face_distance[f] < r_shock && popped[gp.material_id] > 0.0 {
                    let destroyed = popped[gp.material_id];
                    popped[gp.material_id] = 0.0;
                    if !popped_ages.is_empty() {
                        let mid = gp.material_id as u32;
                        popped_ages.retain(|&(k, _)| (k >> 16) != mid);
                    }
                    let host = gp
                        .source_material_id
                        .filter(|&sid| sid < nm && !glass_id_set[sid])
                        .unwrap_or_else(|| {
                            if basement_id < nm && !glass_id_set[basement_id] {
                                basement_id
                            } else {
                                (0..nm).find(|&m| !glass_id_set[m]).unwrap_or(0)
                            }
                        });
                    popped[host] += destroyed;
                }
            }
        };

    // Measure cavity cut volume (dz < 0), structural rim uplift volume (dz > 0), and ejecta deposit volume.
    // Separating ballistically excavated upper cavity (`f_ej * |dz| -> ejecta`) from structurally displaced
    // lower cavity (`(1 - f_ej) * |dz| -> uplifted rim base`) eliminates artificial material sinks.
    let mut v_cut = 0.0_f64;
    let mut v_uplift = 0.0_f64;
    let mut v_dep = 0.0_f64;
    for f in 0..nf {
        let area = face_area[f];
        if !(area > 0.0) {
            continue;
        }
        let dz = crater_elevation_change[f];
        if dz < 0.0 {
            v_cut += (-dz) * area;
        } else if dz > 0.0 {
            v_uplift += dz * area;
        }
        let et = ejecta_thickness[f];
        if et > 0.0 {
            v_dep += et * area;
        }
    }

    if !(v_cut > 0.0) {
        return;
    }

    let f_ej = if !(v_dep > 0.0) {
        0.0
    } else if v_dep < v_cut {
        (v_dep / v_cut).clamp(0.0, 1.0)
    } else {
        1.0
    };

    // 1. Excavate upper `f_ej * |dz|` into the ballistic ejecta stream, and displace lower
    //    `(1 - f_ej) * |dz|` into the structural rim uplift (`dz > 0`).
    struct ExcItem {
        dist: f64,
        vol_total: f64,
        vol_mat: Vec<f64>,
        vol_ages: Vec<(u32, f64)>,
    }

    let mut exc_items: Vec<ExcItem> = Vec::new();
    let mut total_exc_mat = vec![0.0_f64; nm];
    let mut total_exc_ages: Vec<(u32, f64)> = Vec::new();
    let mut total_exc_vol = 0.0_f64;

    let mut disp_mat = vec![0.0_f64; nm];
    let mut disp_ages: Vec<(u32, f64)> = Vec::new();
    let mut total_disp_vol = 0.0_f64;

    for f in 0..nf {
        let dz = crater_elevation_change[f];
        if dz < 0.0 {
            let depth = -dz;
            let area = face_area[f];
            if !(area > 0.0) {
                continue;
            }
            let d_ej = depth * f_ej;
            let d_disp = depth - d_ej;
            let basement_id = columns[f].basement_id;

            if d_ej > 0.0 {
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(d_ej, nm);
                destroy_shocked_glass(f, basement_id, &mut popped, &mut popped_ages);

                let mut vol_mat = vec![0.0_f64; nm];
                let mut v_tot = 0.0;
                for m in 0..nm {
                    let vm = popped[m] * area;
                    vol_mat[m] = vm;
                    total_exc_mat[m] += vm;
                    v_tot += vm;
                }
                let vol_ages: Vec<(u32, f64)> = if track_any_ages && !popped_ages.is_empty() {
                    for (_, h) in &mut popped_ages {
                        *h *= area;
                    }
                    add_vol_pairs_in_place(&mut total_exc_ages, &popped_ages, 1.0);
                    popped_ages
                } else {
                    Vec::new()
                };
                if v_tot > 0.0 {
                    total_exc_vol += v_tot;
                    exc_items.push(ExcItem {
                        dist: face_distance[f],
                        vol_total: v_tot,
                        vol_mat,
                        vol_ages,
                    });
                }
            }

            if d_disp > 0.0 {
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(d_disp, nm);
                destroy_shocked_glass(f, basement_id, &mut popped, &mut popped_ages);
                for m in 0..nm {
                    let vm = popped[m] * area;
                    disp_mat[m] += vm;
                    total_disp_vol += vm;
                }
                if track_any_ages && !popped_ages.is_empty() {
                    add_vol_pairs_in_place(&mut disp_ages, &popped_ages, area);
                }
            }
        }
    }

    // Emplace structurally displaced deep-cavity rock at the base of uplifted rim columns (`dz > 0`).
    if v_uplift > 0.0 {
        if total_disp_vol > 0.0 {
            let disp_frac: Vec<f64> = disp_mat.iter().map(|&v| v / total_disp_vol).collect();
            let disp_age_fracs: Vec<AgeEntry> = if track_any_ages {
                normalize_age_vols(&disp_ages, total_disp_vol)
            } else {
                Vec::new()
            };
            for f in 0..nf {
                let dz = crater_elevation_change[f];
                if dz > 0.0 && face_area[f] > 0.0 {
                    columns[f].push_bottom_with_ages(
                        dz,
                        &disp_frac,
                        0.0,
                        &disp_age_fracs,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        } else {
            // Unconserved fallback (`v_dep >= v_cut`): thicken the local bottom unit rather than basement
            for f in 0..nf {
                let dz = crater_elevation_change[f];
                if dz > 0.0 && face_area[f] > 0.0 {
                    if let Some(bot) = columns[f].layers.first_mut() {
                        bot.thickness += dz;
                    }
                }
            }
        }
    }

    // 2. Floor breccia lens: volume-conserving in-cavity brecciation / slumping pool.
    if let Some(breccia) = breccia_thickness {
        let mut breccia_mat = vec![0.0_f64; nm];
        let mut breccia_ages: Vec<(u32, f64)> = Vec::new();
        let mut breccia_vol = 0.0_f64;
        for f in 0..nf {
            let bt = breccia[f];
            let area = face_area[f];
            if bt > 0.0 && area > 0.0 {
                let basement_id = columns[f].basement_id;
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(bt, nm);
                destroy_shocked_glass(f, basement_id, &mut popped, &mut popped_ages);
                for m in 0..nm {
                    let vm = popped[m] * area;
                    breccia_mat[m] += vm;
                    breccia_vol += vm;
                }
                if track_any_ages && !popped_ages.is_empty() {
                    add_vol_pairs_in_place(&mut breccia_ages, &popped_ages, area);
                }
            }
        }
        if breccia_vol > 0.0 {
            let (breccia_frac, breccia_age_fracs): (Vec<f64>, Vec<AgeEntry>) =
                if let Some(bid) = cfg.breccia_material_id.filter(|&id| id < nm) {
                    let mut frac = vec![0.0_f64; nm];
                    frac[bid] = 1.0;
                    let mut ages_out = Vec::new();
                    if cfg.breccia_track_age {
                        if let Some(b) = event_age_bin {
                            add_age_entry_in_place(&mut ages_out, bid, b, 1.0);
                        }
                    }
                    (frac, ages_out)
                } else {
                    let frac: Vec<f64> = breccia_mat.iter().map(|&v| v / breccia_vol).collect();
                    let ages_out: Vec<AgeEntry> = if track_any_ages {
                        normalize_age_vols(&breccia_ages, breccia_vol)
                    } else {
                        Vec::new()
                    };
                    (frac, ages_out)
                };
            for f in 0..nf {
                let bt = breccia[f];
                if bt > 0.0 {
                    columns[f].push_with_ages(
                        bt,
                        &breccia_frac,
                        1.0,
                        &breccia_age_fracs,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
    }

    if !(total_exc_vol > 0.0) || !(v_dep > 0.0) {
        return;
    }

    let mixed_frac: Vec<f64> = total_exc_mat.iter().map(|&v| v / total_exc_vol).collect();
    let mixed_ages: Vec<AgeEntry> = if track_any_ages {
        normalize_age_vols(&total_exc_ages, total_exc_vol)
    } else {
        Vec::new()
    };

    // Precompute streamtube-local distal glass/melt conversion parameters per matching production rule
    // (Huang et al., 2018 SI; Cintala & Grieve, 1998; Liu et al., 2022; Blevins et al., 2025a,b):
    // under `InvertedStratigraphy`, each deposit face receives the exact Maxwell Z=3 streamtube melt
    // fraction for its cumulative distal volume interval `[u0, u1]` (melt-rich distally, clast-rich
    // proximally, conserving total ejected melt volume `fm_ej * V_dep` to machine precision); under
    // `WellMixed`, the cavity-averaged rate `fm_ej * glass_fraction` is applied uniformly.
    struct ActiveGlassInjection {
        material_id: usize,
        source_material_id: Option<usize>,
        r_onset: f64,
        glass_fraction: f64,
        fm_ej: f64,
        u_m: f64,
        track_age: bool,
    }
    let mut active_injections: Vec<ActiveGlassInjection> = Vec::new();
    if let Some(ev) = crater_event {
        let claimed_by_named_rule = ev.crater_name_hash.is_some_and(|h| {
            valid_glass_rules
                .iter()
                .any(|gp| gp.crater_name_hash() == Some(h))
        });
        for gp in &valid_glass_rules {
            if let Some(rule_h) = gp.crater_name_hash() {
                if ev.crater_name_hash != Some(rule_h) {
                    continue;
                }
            } else if claimed_by_named_rule {
                continue;
            }
            if let Some(min_d) = gp.min_crater_distance {
                if !ev.distance_from_local.is_some_and(|d| d >= min_d) {
                    continue;
                }
            }
            if let Some(max_d) = gp.max_crater_distance {
                if !ev.distance_from_local.is_some_and(|d| d <= max_d) {
                    continue;
                }
            }
            if let Some(sid) = gp.source_material_id {
                if sid >= nm || glass_id_set[sid] {
                    continue;
                }
            }
            let fm = ev.melt_fraction_for(gp.melt_energy);
            let fm_ej = ejected_melt_fraction(fm);
            let glass_fraction = gp.glass_fraction.clamp(0.0, 1.0);
            if fm_ej > 0.0 && glass_fraction > 0.0 {
                active_injections.push(ActiveGlassInjection {
                    material_id: gp.material_id,
                    source_material_id: gp.source_material_id,
                    r_onset: gp.onset_radius_ratio * ev.radius,
                    glass_fraction,
                    fm_ej,
                    u_m: maxwell_z_melt_u(fm_ej),
                    track_age: gp.track_age,
                });
            }
        }
    }

    let has_source_specific_rules = active_injections
        .iter()
        .any(|inj| inj.source_material_id.is_some());

    let inject_new_glass = |dist: f64,
                            u_interval: Option<(f64, f64)>,
                            fracs: &mut Vec<f64>,
                            ages: &mut Vec<AgeEntry>| {
        if active_injections.is_empty() {
            return;
        }
        let any_eligible = active_injections.iter().any(|inj| dist >= inj.r_onset);
        if !any_eligible {
            return;
        }

        let rate_for = |inj: &ActiveGlassInjection| -> f64 {
            let melt_f = match u_interval {
                Some((u0, u1)) => maxwell_z_streamtube_melt_fraction(u0, u1, inj.u_m),
                None => inj.fm_ej,
            };
            (melt_f * inj.glass_fraction).clamp(0.0, 1.0)
        };

        // 1. Source-specific rules (`source_material_id = Some(sid)`)
        if has_source_specific_rules {
            let orig_fracs = fracs.clone();
            for sid in 0..nm {
                if glass_id_set[sid] || !(orig_fracs[sid] > 0.0) {
                    continue;
                }
                let mut sum_conv = 0.0_f64;
                for inj in &active_injections {
                    if dist >= inj.r_onset && inj.source_material_id == Some(sid) {
                        sum_conv += rate_for(inj);
                    }
                }
                if !(sum_conv > 0.0) {
                    continue;
                }
                let scale = if sum_conv > 1.0 { 1.0 / sum_conv } else { 1.0 };
                let removed_frac = (sum_conv * scale).clamp(0.0, 1.0);
                let keep = (1.0 - removed_frac).max(0.0);
                fracs[sid] = orig_fracs[sid] * keep;
                if !ages.is_empty() {
                    let sid_u32 = sid as u32;
                    for e in ages.iter_mut() {
                        if (e.key >> 16) == sid_u32 {
                            e.val = ((e.val as f64) * keep) as f32;
                        }
                    }
                }
                for inj in &active_injections {
                    if dist >= inj.r_onset && inj.source_material_id == Some(sid) {
                        let add = orig_fracs[sid] * (rate_for(inj) * scale);
                        fracs[inj.material_id] += add;
                        if inj.track_age {
                            if let Some(b) = new_glass_bin {
                                add_age_entry_in_place(ages, inj.material_id, b, add);
                            }
                        }
                    }
                }
            }
        }

        // 2. Bulk host-rock rules (`source_material_id = None`): convert proportionally from any
        //    remaining non-glass host rock while leaving surviving Zone II glasses untouched.
        let mut sum_bulk_conv = 0.0_f64;
        for inj in &active_injections {
            if dist >= inj.r_onset && inj.source_material_id.is_none() {
                sum_bulk_conv += rate_for(inj);
            }
        }
        if sum_bulk_conv > 0.0 {
            let host_sum: f64 = (0..nm)
                .filter(|&m| !glass_id_set[m])
                .map(|m| fracs[m])
                .sum();
            if host_sum > 0.0 {
                let scale = if sum_bulk_conv > 1.0 {
                    1.0 / sum_bulk_conv
                } else {
                    1.0
                };
                let removed_frac = (sum_bulk_conv * scale).clamp(0.0, 1.0);
                let keep = (1.0 - removed_frac).max(0.0);
                for m in 0..nm {
                    if !glass_id_set[m] {
                        fracs[m] *= keep;
                    }
                }
                if !ages.is_empty() {
                    for e in ages.iter_mut() {
                        let m = e.mat();
                        if m < nm && !glass_id_set[m] {
                            e.val = ((e.val as f64) * keep) as f32;
                        }
                    }
                }
                for inj in &active_injections {
                    if dist >= inj.r_onset && inj.source_material_id.is_none() {
                        let add = host_sum * (rate_for(inj) * scale);
                        fracs[inj.material_id] += add;
                        if inj.track_age {
                            if let Some(b) = new_glass_bin {
                                add_age_entry_in_place(ages, inj.material_id, b, add);
                            }
                        }
                    }
                }
            }
        }
    };

    // Optional host-ejecta material conversion (preserving any pre-existing glass/melt if glass rules are active)
    let convert_ejecta_material = |fracs: &mut Vec<f64>, ages: &mut Vec<AgeEntry>| {
        if let Some(eid) = cfg.ejecta_material_id.filter(|&id| id < nm) {
            let mut host_sum = 0.0_f64;
            for m in 0..nm {
                if !glass_id_set[m] {
                    host_sum += fracs[m];
                    fracs[m] = 0.0;
                }
            }
            if host_sum > 0.0 {
                fracs[eid] += host_sum;
                if !ages.is_empty() {
                    ages.retain(|e| {
                        let mid = (e.key >> 16) as usize;
                        mid < nm && glass_id_set[mid]
                    });
                }
                if cfg.ejecta_track_age {
                    if let Some(b) = event_age_bin {
                        add_age_entry_in_place(ages, eid, b, host_sum);
                    }
                }
            }
        }
    };

    // 3. Ejecta deposition
    match cfg.transport_mode {
        TransportMode::WellMixed => {
            for f in 0..nf {
                let et = ejecta_thickness[f];
                if et > 0.0 {
                    let mut fracs = mixed_frac.clone();
                    let mut ages = mixed_ages.clone();
                    convert_ejecta_material(&mut fracs, &mut ages);
                    inject_new_glass(face_distance[f], None, &mut fracs, &mut ages);
                    columns[f].push_with_ages(
                        et,
                        &fracs,
                        1.0,
                        &ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
        TransportMode::InvertedStratigraphy => {
            // Collect deposit faces
            let mut dep_faces: Vec<(usize, f64, f64)> = Vec::new();
            let mut total_dep_vol = 0.0_f64;
            for f in 0..nf {
                let et = ejecta_thickness[f];
                if et > 0.0 {
                    let v = et * face_area[f];
                    if v > 0.0 {
                        total_dep_vol += v;
                        dep_faces.push((f, face_distance[f], v));
                    }
                }
            }
            if dep_faces.is_empty() || !(total_dep_vol > 0.0) {
                return;
            }

            // Sort excavation items: inner/deepest (smallest r) first
            exc_items.sort_unstable_by(|a, b| a.dist.total_cmp(&b.dist));
            // Sort deposit faces: farthest/distal (largest r) first
            dep_faces.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));

            // Scale excavated volumes so total excavated stream == total deposited stream
            // (equals 1.0 whenever `v_dep <= v_cut`, preserving 100% of surficial layers).
            let scale = total_dep_vol / total_exc_vol;
            let mut exc_idx = 0usize;
            let mut exc_rem = exc_items[0].vol_total * scale;
            let mut cum_dep_vol = 0.0_f64;
            let mut dep_frac = vec![0.0_f64; nm];
            let mut dep_age_vols: Vec<(u32, f64)> = Vec::new();
            let mut dep_ages: Vec<AgeEntry> = Vec::new();

            for (f, dist, dep_vol) in dep_faces {
                let u0 = cum_dep_vol / total_dep_vol;
                cum_dep_vol += dep_vol;
                let u1 = (cum_dep_vol / total_dep_vol).min(1.0);

                dep_frac.fill(0.0);
                dep_age_vols.clear();
                let mut need = dep_vol;
                while need > 0.0 && exc_idx < exc_items.len() {
                    let take = need.min(exc_rem);
                    let item = &exc_items[exc_idx];
                    let item_tot = item.vol_total;
                    if item_tot > 0.0 {
                        let ratio = take / item_tot;
                        for m in 0..nm {
                            dep_frac[m] += item.vol_mat[m] * ratio;
                        }
                        if track_any_ages && !item.vol_ages.is_empty() {
                            add_vol_pairs_in_place(&mut dep_age_vols, &item.vol_ages, ratio);
                        }
                    }
                    need -= take;
                    exc_rem -= take;
                    if exc_rem <= 1e-15 * total_dep_vol {
                        exc_idx += 1;
                        if exc_idx < exc_items.len() {
                            exc_rem = exc_items[exc_idx].vol_total * scale;
                        }
                    }
                }
                // Normalize dep_frac & dep_ages, inject newly formed melt/glass via Maxwell Z=3
                // streamtube melt fraction for `[u0, u1]` if dist >= r_onset, and push
                let fsum: f64 = dep_frac.iter().sum();
                if fsum > 0.0 {
                    let inv = 1.0 / fsum;
                    for v in &mut dep_frac {
                        *v *= inv;
                    }
                    dep_ages.clear();
                    if !dep_age_vols.is_empty() {
                        for &(key, v) in &dep_age_vols {
                            let fv = (v * inv) as f32;
                            if fv > AGE_ENTRY_EPS {
                                dep_ages.push(AgeEntry { key, val: fv });
                            }
                        }
                    }
                    convert_ejecta_material(&mut dep_frac, &mut dep_ages);
                    inject_new_glass(dist, Some((u0, u1)), &mut dep_frac, &mut dep_ages);
                    columns[f].push_with_ages(
                        ejecta_thickness[f],
                        &dep_frac,
                        1.0,
                        &dep_ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                } else {
                    let mut fracs = mixed_frac.clone();
                    let mut ages = mixed_ages.clone();
                    inject_new_glass(dist, Some((u0, u1)), &mut fracs, &mut ages);
                    columns[f].push_with_ages(
                        ejecta_thickness[f],
                        &fracs,
                        1.0,
                        &ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
    }
}

/// Emplace the retained interior impact melt volume `(f_m - f_{m,ej}) * V_tc * glass_fraction`
/// as a coherent (`fragmented_fraction = 0.0`) melt sheet ponded in the lowest elevation contours
/// of the crater floor on top of the floor breccia lens.
///
/// Uses exact hypsometric water-filling across interior faces (`face_distance[f] < ev.radius`)
/// so the melt sheet naturally fills the flat crater floor and laps around any central peak,
/// peak ring, or crater walls without overflowing the rim. Does not alter `face_elevation`;
/// instead replaces the top `h_melt = z_pool - z_f` meters of each submerged column in-place with
/// coherent impact melt. Returns the list of face indices where coherent melt was emplaced.
pub fn apply_interior_melt_sheet(
    columns: &mut [FaceColumn],
    face_distance: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_elevation: ArrayView1<'_, f64>,
    cfg: &CraterTransportConfig,
    crater_event: Option<CraterEventInfo>,
) -> Vec<usize> {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 || cfg.glass_productions.is_empty() {
        return Vec::new();
    }
    let Some(ev) = crater_event else {
        return Vec::new();
    };
    if !(ev.radius > 0.0) || !ev.radius.is_finite() {
        return Vec::new();
    }

    let valid_glass_rules: Vec<&GlassProductionConfig> = cfg
        .glass_productions
        .iter()
        .filter(|gp| gp.material_id < nm)
        .collect();
    if valid_glass_rules.is_empty() {
        return Vec::new();
    }
    let mut glass_id_set = vec![false; nm];
    for gp in &valid_glass_rules {
        glass_id_set[gp.material_id] = true;
    }

    let claimed_by_named_rule = ev.crater_name_hash.is_some_and(|h| {
        valid_glass_rules
            .iter()
            .any(|gp| gp.crater_name_hash() == Some(h))
    });

    // Collect interior faces (`r < R`) sorted ascending by post-impact floor elevation.
    let mut interior: Vec<(usize, f64, f64)> = Vec::new();
    for f in 0..nf {
        let d = face_distance[f];
        let a = face_area[f];
        let z = face_elevation[f];
        if d < ev.radius && a > 0.0 && z.is_finite() {
            interior.push((f, z, a));
        }
    }
    if interior.is_empty() {
        return Vec::new();
    }

    // Optional interior lithology weights if any active rule filters on `source_material_id`.
    let needs_source_weights = valid_glass_rules
        .iter()
        .any(|gp| gp.emplace_interior_melt && gp.source_material_id.is_some());
    let interior_source_fracs: Vec<f64> = if needs_source_weights {
        let mut sums = vec![0.0_f64; nm];
        let mut area_sum = 0.0_f64;
        for &(f, _, a) in &interior {
            let fracs = columns[f].surface_fractions(1.0, nm);
            for m in 0..nm {
                sums[m] += fracs[m] * a;
            }
            area_sum += a;
        }
        if area_sum > 0.0 {
            sums.into_iter().map(|s| s / area_sum).collect()
        } else {
            vec![0.0_f64; nm]
        }
    } else {
        Vec::new()
    };

    let r_tc = if ev.transient_radius > 0.0 && ev.transient_radius.is_finite() {
        ev.transient_radius
    } else {
        0.85 * ev.radius
    };
    let v_tc = (std::f64::consts::PI / 3.0) * r_tc * r_tc * r_tc;
    if !(v_tc > 0.0) || !v_tc.is_finite() {
        return Vec::new();
    }

    let mut rule_vols = vec![0.0_f64; nm];
    let mut v_tot = 0.0_f64;
    for gp in &valid_glass_rules {
        if !gp.emplace_interior_melt {
            continue;
        }
        if let Some(rule_h) = gp.crater_name_hash() {
            if ev.crater_name_hash != Some(rule_h) {
                continue;
            }
        } else if claimed_by_named_rule {
            continue;
        }
        if let Some(min_d) = gp.min_crater_distance {
            if !ev.distance_from_local.is_some_and(|d| d >= min_d) {
                continue;
            }
        }
        if let Some(max_d) = gp.max_crater_distance {
            if !ev.distance_from_local.is_some_and(|d| d <= max_d) {
                continue;
            }
        }
        let source_weight = if let Some(sid) = gp.source_material_id {
            if sid >= nm || glass_id_set[sid] {
                continue;
            }
            interior_source_fracs[sid]
        } else {
            1.0
        };
        if !(source_weight > 0.0) {
            continue;
        }
        let fm = ev.melt_fraction_for(gp.melt_energy);
        let fm_ej = ejected_melt_fraction(fm);
        let fm_ret = (fm - fm_ej).max(0.0);
        let v_ret = fm_ret * v_tc * gp.glass_fraction * source_weight;
        if v_ret > 0.0 {
            rule_vols[gp.material_id] += v_ret;
            v_tot += v_ret;
        }
    }
    if !(v_tot > 0.0) {
        return Vec::new();
    }

    // Exact hypsometric water-filling across interior faces sorted ascending by elevation.
    interior.sort_unstable_by(|a, b| a.1.total_cmp(&b.1));
    let z_min = interior[0].1;
    let z_max = interior[interior.len() - 1].1;
    let total_area: f64 = interior.iter().map(|x| x.2).sum();
    if !(total_area > 0.0) {
        return Vec::new();
    }
    let z_pool = if z_max <= z_min + 1e-12 {
        // Uniform-elevation floor: pond uniformly across the interior, capped at 0.25 R
        z_min + (v_tot / total_area).min(0.25 * ev.radius)
    } else {
        let mut cum_area = 0.0_f64;
        let mut cum_vol = 0.0_f64;
        let mut found_z = None;
        for i in 0..(interior.len() - 1) {
            cum_area += interior[i].2;
            let dz = interior[i + 1].1 - interior[i].1;
            if dz > 0.0 {
                let next_vol = cum_vol + cum_area * dz;
                if next_vol >= v_tot {
                    found_z = Some(interior[i].1 + (v_tot - cum_vol) / cum_area);
                    break;
                }
                cum_vol = next_vol;
            }
        }
        // Cap at z_max so the ponded melt sheet never overflows the crater rim
        found_z.unwrap_or(z_max)
    };

    let inv_v = 1.0 / v_tot;
    let melt_fracs: Vec<f64> = rule_vols.iter().map(|&v| v * inv_v).collect();
    let new_glass_bin: Option<u16> = cfg
        .age_bin_config
        .and_then(|ab| ev.age_ma.and_then(|age| ab.bin_index(age)));
    let melt_ages: Vec<AgeEntry> = if let Some(b) = new_glass_bin {
        melt_fracs
            .iter()
            .enumerate()
            .filter_map(|(m, &f)| {
                let tracks = valid_glass_rules
                    .iter()
                    .any(|gp| gp.material_id == m && gp.track_age);
                let fv = f as f32;
                if tracks && fv > AGE_ENTRY_EPS {
                    Some(AgeEntry::new(m, b, fv))
                } else {
                    None
                }
            })
            .collect()
    } else {
        Vec::new()
    };

    let mut modified_faces = Vec::new();
    for &(f, z_f, _) in &interior {
        let h_melt = z_pool - z_f;
        if !(h_melt > 0.0) {
            break;
        }
        // Replace the top `h_melt` meters of the floor column in-place with coherent
        // (`fragmented_fraction = 0.0`) impact melt sitting on top of the breccia lens.
        columns[f].pop(h_melt, nm);
        columns[f].push_with_ages(
            h_melt,
            &melt_fracs,
            0.0,
            &melt_ages,
            cfg.merge_tolerance,
            cfg.min_layer_thickness,
            cfg.max_layers_per_face,
        );
        modified_faces.push(f);
    }
    modified_faces
}

/// Apply volume-conserving deep structural deformation (e.g., central peak / peak ring uplift
/// coupled to surrounding crater-floor subsidence, where `sum(elevation_delta * face_area) == 0`).
pub fn apply_structural_deformation(
    columns: &mut [FaceColumn],
    face_area: ArrayView1<'_, f64>,
    elevation_delta: ArrayView1<'_, f64>,
    cfg: &CraterTransportConfig,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 {
        return;
    }
    let track_any_ages = cfg.age_bin_config.is_some();
    let mut sub_mat = vec![0.0_f64; nm];
    let mut sub_ages: Vec<(u32, f64)> = Vec::new();
    let mut sub_vol = 0.0_f64;
    let mut up_vol = 0.0_f64;

    for f in 0..nf {
        let area = face_area[f];
        if !(area > 0.0) {
            continue;
        }
        let dz = elevation_delta[f];
        if dz < 0.0 {
            let depth = -dz;
            let (popped, popped_ages) = columns[f].pop_bottom_with_ages(depth, nm);
            for m in 0..nm {
                let vm = popped[m] * area;
                sub_mat[m] += vm;
                sub_vol += vm;
            }
            if track_any_ages && !popped_ages.is_empty() {
                add_vol_pairs_in_place(&mut sub_ages, &popped_ages, area);
            }
        } else if dz > 0.0 {
            up_vol += dz * area;
        }
    }

    if !(up_vol > 0.0) {
        return;
    }

    if sub_vol > 0.0 {
        let up_frac: Vec<f64> = sub_mat.iter().map(|&v| v / sub_vol).collect();
        let up_ages: Vec<AgeEntry> = if track_any_ages {
            normalize_age_vols(&sub_ages, sub_vol)
        } else {
            Vec::new()
        };
        for f in 0..nf {
            let dz = elevation_delta[f];
            if dz > 0.0 && face_area[f] > 0.0 {
                // Central peaks expose deep uplifted rock (`fragmented_fraction = 0.0`) at the summit/flanks
                columns[f].push_with_ages(
                    dz,
                    &up_frac,
                    0.0,
                    &up_ages,
                    cfg.merge_tolerance,
                    cfg.min_layer_thickness,
                    cfg.max_layers_per_face,
                );
            }
        }
    }
}

/// Apply exact volume-conserving lateral material transport across mesh edges from a diffusion
/// or slope-collapse step (preserving both material fractions and sparse age histograms).
pub fn apply_lateral_transport(
    columns: &mut [FaceColumn],
    face_area: ArrayView1<'_, f64>,
    transfers: &[crate::surface::EdgeTransfer],
    cfg: &CraterTransportConfig,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 || transfers.is_empty() {
        return;
    }
    let track_any_ages = cfg.age_bin_config.is_some();

    // 1. Accumulate total outgoing volume per donor face
    let mut out_vol = vec![0.0_f64; nf];
    for t in transfers {
        if t.volume > 0.0 && t.src < nf && t.dst < nf {
            out_vol[t.src] += t.volume;
        }
    }

    // 2. Pop total outgoing thickness from each donor face -> exact popped material volumes & age volumes [m^3]
    let mut popped_mat_vol = vec![0.0_f64; nf * nm];
    let mut has_popped = vec![false; nf];
    let mut popped_age_vol: Vec<Vec<(u32, f64)>> = if track_any_ages {
        vec![Vec::new(); nf]
    } else {
        Vec::new()
    };
    for f in 0..nf {
        let vo = out_vol[f];
        let area = face_area[f];
        if vo > 0.0 && area > 0.0 {
            let depth = vo / area;
            let (popped, mut popped_ages) = columns[f].pop_with_ages(depth, nm);
            let base = f * nm;
            for m in 0..nm {
                popped_mat_vol[base + m] = popped[m] * area;
            }
            has_popped[f] = true;
            if track_any_ages && !popped_ages.is_empty() {
                for (_, h) in &mut popped_ages {
                    *h *= area;
                }
                popped_age_vol[f] = popped_ages;
            }
        }
    }

    // 3. Route each edge's exact fractional share of donor material & age volume to its receiver face
    let mut in_mat_vol = vec![0.0_f64; nf * nm];
    let mut has_in = vec![false; nf];
    let mut in_age_vol: Vec<Vec<(u32, f64)>> = if track_any_ages {
        vec![Vec::new(); nf]
    } else {
        Vec::new()
    };
    for t in transfers {
        if !(t.volume > 0.0) || t.src >= nf || t.dst >= nf {
            continue;
        }
        let vo = out_vol[t.src];
        if !(vo > 0.0) || !has_popped[t.src] {
            continue;
        }
        let share = t.volume / vo;
        let src_base = t.src * nm;
        let dst_base = t.dst * nm;
        for m in 0..nm {
            in_mat_vol[dst_base + m] += popped_mat_vol[src_base + m] * share;
        }
        has_in[t.dst] = true;
        if track_any_ages && !popped_age_vol[t.src].is_empty() {
            add_vol_pairs_in_place(&mut in_age_vol[t.dst], &popped_age_vol[t.src], share);
        }
    }

    // 4. Push combined incoming deposit onto each receiver face
    let mut frac = vec![0.0_f64; nm];
    let mut ages_buf: Vec<AgeEntry> = Vec::new();
    for f in 0..nf {
        if !has_in[f] {
            continue;
        }
        let area = face_area[f];
        if !(area > 0.0) {
            continue;
        }
        let base = f * nm;
        let mut tot_vol = 0.0_f64;
        for m in 0..nm {
            tot_vol += in_mat_vol[base + m];
        }
        if !(tot_vol > 0.0) {
            continue;
        }
        let thickness = tot_vol / area;
        for m in 0..nm {
            frac[m] = in_mat_vol[base + m] / tot_vol;
        }
        ages_buf.clear();
        if track_any_ages && !in_age_vol[f].is_empty() {
            for &(key, v) in &in_age_vol[f] {
                let fv = (v / tot_vol) as f32;
                if fv > AGE_ENTRY_EPS {
                    ages_buf.push(AgeEntry { key, val: fv });
                }
            }
        }
        columns[f].push_with_ages(
            thickness,
            &frac,
            1.0,
            &ages_buf,
            cfg.merge_tolerance,
            cfg.min_layer_thickness,
            cfg.max_layers_per_face,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::array;

    #[test]
    fn test_column_push_pop_and_surface_fraction() {
        let mut col = FaceColumn::new(0); // basement = anorthosite (0)
        // Push 10 m of basalt (1)
        col.push(10.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        assert_eq!(col.layers.len(), 1);
        assert_eq!(col.surface_fractions(5.0, 2), vec![0.0, 1.0]);

        // Surface fraction over 20 m mixes 10 m basalt + 10 m basement anorthosite
        let sf = col.surface_fractions(20.0, 2);
        assert!((sf[0] - 0.5).abs() < 1e-12);
        assert!((sf[1] - 0.5).abs() < 1e-12);

        // Pop 15 m: removes all 10 m basalt + 5 m basement anorthosite
        let popped = col.pop(15.0, 2);
        assert!((popped[0] - 5.0).abs() < 1e-12);
        assert!((popped[1] - 10.0).abs() < 1e-12);
        assert!(col.layers.is_empty());
    }

    #[test]
    fn test_inverted_stratigraphy_conserves_material_volumes() {
        // 4 faces: 2 cavity faces (inner r=100 has deep anorthosite under 5m basalt, outer r=400 has 20m basalt)
        //          2 ejecta faces (proximal r=1200, distal r=3000)
        let mut cols = vec![
            FaceColumn::new(0),
            FaceColumn::new(0),
            FaceColumn::new(0),
            FaceColumn::new(0),
        ];
        // Face 0 (center): 5 m basalt over anorthosite basement
        cols[0].push(5.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        // Face 1 (outer cavity): 20 m basalt over anorthosite basement
        cols[1].push(20.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);

        let dist = array![100.0, 400.0, 1200.0, 3000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        // Excavate 15 m at center (5 m basalt + 10 m anorthosite) and 10 m at outer cavity (10 m basalt)
        // Total excavated: 15 m*100 = 1500 basalt, 10 m*100 = 1000 anorthosite (2500 total)
        let crater_dz = array![-15.0, -10.0, 0.0, 0.0];
        // Deposit 15 m at proximal (1500 vol) and 10 m at distal (1000 vol) = 2500 total
        let ejecta = array![0.0, 0.0, 15.0, 10.0];

        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: Vec::new(),
        };
        apply_crater_transport(
            &mut cols,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            None,
        );

        // Distal face (index 3) should receive inner-cavity material (richer in anorthosite = 10/15 = 2/3)
        let distal_f = cols[3].surface_fractions(10.0, 2);
        let prox_f = cols[2].surface_fractions(15.0, 2);
        assert!(
            distal_f[0] > prox_f[0],
            "expected distal ejecta ({}) to be richer in deep anorthosite than proximal ({})",
            distal_f[0],
            prox_f[0]
        );

        // Exact per-material volume conservation across ejecta faces:
        let dep_anorth = distal_f[0] * 10.0 * 100.0 + prox_f[0] * 15.0 * 100.0;
        let dep_basalt = distal_f[1] * 10.0 * 100.0 + prox_f[1] * 15.0 * 100.0;
        assert!((dep_anorth - 1000.0).abs() < 1e-9, "anorthosite vol={dep_anorth}");
        assert!((dep_basalt - 1500.0).abs() < 1e-9, "basalt vol={dep_basalt}");
    }

    #[test]
    fn test_ragged_roundtrip() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack.add_initial_layer("basalt", &[0.0, 10.0, 20.0, 0.0], 0.0).unwrap();

        let rdata = stack.to_ragged_face_data().unwrap();
        let restored = CompositionStack::from_ragged_face_data(&rdata).unwrap();
        assert_eq!(restored.n_face, 4);
        assert_eq!(restored.n_materials(), 2);
        assert_eq!(
            restored.surface_fraction("basalt", 5.0, None).unwrap(),
            array![0.0, 1.0, 1.0, 0.0]
        );
    }

    #[test]
    fn test_vertical_mixing_conserves_material_and_dilutes_thin_veneer() {
        let mut stack = CompositionStack::new(2);
        let mut anorth = MaterialSpec::new("anorthosite");
        anorth.albedo = 0.35;
        let mut basalt = MaterialSpec::new("basalt");
        basalt.albedo = 0.09;
        stack.add_material(anorth).unwrap();
        stack.add_material(basalt).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Face 0: 100 m competent basalt with a 0.1 m fragmented anorthosite ray veneer on top
        // Face 1: bare competent anorthosite basement (mixing converts top 1.0 m into fragmented regolith)
        stack.add_initial_layer("basalt", &[100.0, 0.0], 0.0).unwrap();
        stack.add_initial_layer("anorthosite", &[0.1, 0.0], 1.0).unwrap();

        // Before mixing: top layer (depth=0) on face 0 is 100% anorthosite veneer; regolith is 0.1 m on face 0, 0 m on face 1
        assert!((stack.surface_fraction("anorthosite", 0.0, None).unwrap()[0] - 1.0).abs() < 1e-12);
        assert!((stack.regolith_thickness(0.5, None)[0] - 0.1).abs() < 1e-12);
        assert!((stack.regolith_thickness(0.5, None)[1] - 0.0).abs() < 1e-12);

        // Mix top 1.0 m -> 0.1 m anorthosite + 0.9 m basalt => 10% anorthosite / 90% basalt, and 1.0 m regolith on both faces
        stack.apply_vertical_mixing(&[1.0, 1.0]).unwrap();
        let af = stack.surface_fraction("anorthosite", 0.0, None).unwrap();
        let bf = stack.surface_fraction("basalt", 0.0, None).unwrap();
        let reg = stack.regolith_thickness(0.5, None);
        assert!((af[0] - 0.1).abs() < 1e-12);
        assert!((bf[0] - 0.9).abs() < 1e-12);
        assert!((af[1] - 1.0).abs() < 1e-12);
        assert!((reg[0] - 1.0).abs() < 1e-12);
        assert!((reg[1] - 1.0).abs() < 1e-12);

        // Surface albedo reflects the 10/90 mix: 0.1*0.35 + 0.9*0.09 = 0.116
        let alb = stack.surface_albedo(0.0, None).unwrap();
        assert!((alb[0] - 0.116).abs() < 1e-12);
        assert!((alb[1] - 0.35).abs() < 1e-12);
    }

    #[test]
    fn test_lateral_transport_conserves_volume_exactly() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Thick explicit layers on all 4 faces so pops never hit basement:
        // Face 0,1: 50 m basalt; Face 2,3: 50 m anorthosite
        stack.add_initial_layer("basalt", &[50.0, 50.0, 0.0, 0.0], 0.0).unwrap();
        stack.add_initial_layer("anorthosite", &[0.0, 0.0, 50.0, 50.0], 0.0).unwrap();

        let areas = array![100.0, 150.0, 120.0, 80.0];
        let mut elev = array![100.0, 100.0, 100.0, 100.0];
        let datum = 0.0;
        let before = stack.material_volumes_above_datum(areas.view(), elev.view(), datum, None);

        // Directed edge transfers including erosion, through-flow (face 1), and multi-donor deposition (face 2)
        let transfers = vec![
            crate::surface::EdgeTransfer { src: 0, dst: 1, volume: 300.0 },
            crate::surface::EdgeTransfer { src: 1, dst: 2, volume: 450.0 },
            crate::surface::EdgeTransfer { src: 3, dst: 2, volume: 200.0 },
            crate::surface::EdgeTransfer { src: 0, dst: 2, volume: 100.0 },
        ];
        stack.apply_lateral_transport_subset(None, areas.view(), &transfers);
        for t in &transfers {
            elev[t.src] -= t.volume / areas[t.src];
            elev[t.dst] += t.volume / areas[t.dst];
        }

        let after = stack.material_volumes_above_datum(areas.view(), elev.view(), datum, None);
        for m in 0..2 {
            let rel_err = (after[m] - before[m]).abs() / before[m].max(1.0);
            assert!(
                rel_err < 1e-14,
                "material {m} volume not conserved: before={}, after={}, rel_err={rel_err}",
                before[m],
                after[m]
            );
        }
        // Face 2 (originally 100% anorthosite) must now have basalt transported onto its surface
        let bf = stack.surface_fraction("basalt", 1.0, None).unwrap();
        assert!(bf[2] > 0.5, "expected basalt deposited onto face 2, got {}", bf[2]);
    }

    #[test]
    fn test_huang2018_glass_production_destruction_and_onset_cutoff() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("regolith")).unwrap();
        let mut glass_spec = MaterialSpec::new("impact glass");
        glass_spec.track_age = true;
        stack.add_material(glass_spec).unwrap();
        stack.set_basement_uniform("regolith", 0.0).unwrap();
        stack.set_age_bins(3000.0, 0.0, 50.0).unwrap();
        // Onset distance = 10 R; crater radius = 500 m -> onset = 5000 m
        stack
            .set_glass_production("impact glass", 0.1, 10.0, 1.5, 3.4e6, None, None, None, None, false)
            .unwrap();

        // Seed preexisting old glass (age bin 40 -> ~2025 Ma) on BOTH inner (Zone I/III) and outer (Zone II) cavity faces
        let old_bin = stack.age_bin_config.unwrap().bin_index(2025.0).unwrap();
        let old_ages = vec![AgeEntry::new(1, old_bin, 0.2)];
        stack.columns[0].push_with_ages(10.0, &[0.8, 0.2], 1.0, &old_ages, 1e-3, 1e-4, 64);
        stack.columns[1].push_with_ages(10.0, &[0.8, 0.2], 1.0, &old_ages, 1e-3, 1e-4, 64);

        // Crater radius = 500 m, transient_radius = 400 m, melt_fraction = 0.02 -> r_melt ≈ 109 m, r_shock ≈ 163 m
        // Face 0 (r=50 m < r_shock): Zone I/III -> preexisting old glass destroyed!
        // Face 1 (r=350 m > r_shock): Zone II -> preexisting old glass survives!
        // Face 2 (r=1500 m = 3 R < 10 R): proximal ejecta -> receives surviving old glass, NO newly formed glass!
        // Face 3 (r=8000 m = 16 R >= 10 R): distal ejecta -> receives newly formed young glass (bin for 25 Ma = bin 0)!
        let dist = array![50.0, 350.0, 1500.0, 8000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-10.0, -10.0, 0.0, 0.0];
        let ejecta = array![0.0, 0.0, 10.0, 10.0];
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: stack.age_bin_config,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 500.0,
            transient_radius: 400.0,
            age_ma: Some(25.0),
            melt_fraction: 0.02,
            ..Default::default()
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            Some(ev),
        );

        let n_bins = stack.age_bin_config.unwrap().n_bins();
        let young_bin = stack.age_bin_config.unwrap().bin_index(25.0).unwrap() as usize;
        let prox_hist = stack.columns[2].surface_age_histogram(1, 10.0, n_bins);
        let dist_hist = stack.columns[3].surface_age_histogram(1, 10.0, n_bins);

        // Proximal face (3 R < 10 R): NO newly formed young glass, HAS surviving old glass from Zone II
        assert_eq!(prox_hist[young_bin], 0.0, "proximal ejecta inside onset should have no new glass");
        assert!(prox_hist[old_bin as usize] > 0.15, "proximal ejecta should retain surviving old glass from Zone II");

        // Distal face (16 R >= 10 R): HAS newly formed young glass, and old glass from Zone I was destroyed
        assert!(dist_hist[young_bin] > 0.0, "distal ejecta beyond onset must receive newly formed young glass");
        assert!(dist_hist[old_bin as usize] < 1e-12, "old glass in Zone I/III must be destroyed");

        // Ragged roundtrip must preserve age histograms identically
        let rdata = stack.to_ragged_face_data().unwrap();
        let restored = CompositionStack::from_ragged_face_data(&rdata).unwrap();
        let (_, h_orig) = stack.age_distribution("impact glass", 10.0, None).unwrap();
        let (_, h_rest) = restored.age_distribution("impact glass", 10.0, None).unwrap();
        for (a, b) in h_orig.iter().zip(h_rest.iter()) {
            assert!((a - b).abs() < 1e-6, "age histogram mismatch after ragged roundtrip: {a} vs {b}");
        }
    }

    #[test]
    fn test_rim_uplift_and_cavity_conserve_every_material_and_tracer() {
        // 4 faces: Face 0 (bowl, dz = -100 m), Face 1 (structural rim uplift, dz = +43 m, ejecta = +20 m),
        //          Face 2 (ejecta, +37 m), Face 3 (untouched) => V_cut = 10000, V_uplift = 4300, V_dep = 5700.
        // Shallow crater in 1000 m basalt over anorthosite basement, capped by 1 m inert surface tracer.
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.add_material(MaterialSpec::new("tracer")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack.add_initial_layer("basalt", &[1000.0, 1000.0, 1000.0, 1000.0], 0.0).unwrap();
        stack.add_initial_layer("tracer", &[1.0, 1.0, 1.0, 1.0], 1.0).unwrap();

        let dist = array![200.0, 1100.0, 2500.0, 5000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let mut elev = array![0.0, 0.0, 0.0, 0.0];
        let crater_dz = array![-100.0, 43.0, 0.0, 0.0];
        let ejecta = array![0.0, 20.0, 37.0, 0.0];
        let datum = -3000.0;

        let before_datum = stack.material_volumes_above_datum(area.view(), elev.view(), datum, None);
        let before_explicit = stack.explicit_material_volumes(area.view(), None);

        let cfg = CraterTransportConfig {
            n_materials: 3,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: Vec::new(),
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            None,
        );
        elev += &(&crater_dz + &ejecta);

        let after_datum = stack.material_volumes_above_datum(area.view(), elev.view(), datum, None);
        let after_explicit = stack.explicit_material_volumes(area.view(), None);

        for m in 0..3 {
            let err = (after_datum[m] - before_datum[m]).abs();
            assert!(
                err < 1e-9,
                "material {m} above datum not conserved: before={}, after={}, err={err}",
                before_datum[m],
                after_datum[m]
            );
            let exp_err = (after_explicit[m] - before_explicit[m]).abs();
            assert!(
                exp_err < 1e-9,
                "explicit material {m} lost/created: before={}, after={}, err={exp_err}",
                before_explicit[m],
                after_explicit[m]
            );
        }
    }

    #[test]
    fn test_source_specific_glass_preserves_surviving_glass_and_other_lithologies() {
        // Inner cavity (Face 0, r=200 > r_shock=150 -> Zone II!) has pure anorthosite + 10% surviving old glass;
        // Outer cavity (Face 1, r=400 > r_shock) has pure basalt.
        // Distal Face 3 (r=8000 >= 10 R) receives inner cavity (anorthosite + old glass):
        // mare_glass rule (source="basalt") must produce ZERO mare_glass on Face 3, highland_glass rule
        // (source="anorthosite") must convert only from anorthosite, and old_glass must remain 0.10 intact!
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap(); // 0
        stack.add_material(MaterialSpec::new("basalt")).unwrap(); // 1
        stack.add_material(MaterialSpec::new("mare_glass")).unwrap(); // 2
        stack.add_material(MaterialSpec::new("highland_glass")).unwrap(); // 3
        stack.add_material(MaterialSpec::new("old_glass")).unwrap(); // 4
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack
            .set_glass_production("mare_glass", 0.10, 10.0, 1.5, 3.4e6, Some("basalt"), None, None, None, false)
            .unwrap();
        stack
            .set_glass_production("highland_glass", 0.10, 10.0, 1.5, 3.4e6, Some("anorthosite"), None, None, None, false)
            .unwrap();
        stack
            .set_glass_production("old_glass", 0.0, 10.0, 1.5, 3.4e6, None, None, None, None, false)
            .unwrap();

        // Face 0: 90% anorthosite + 10% old_glass (at r=200 > r_shock ~ 163, so Zone II survives!)
        stack.columns[0].push(10.0, &[0.9, 0.0, 0.0, 0.0, 0.1], 1.0, 1e-3, 1e-4, 64);
        // Face 1: 100% basalt
        stack.columns[1].push(10.0, &[0.0, 1.0, 0.0, 0.0, 0.0], 1.0, 1e-3, 1e-4, 64);

        let dist = array![200.0, 400.0, 1500.0, 8000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-10.0, -10.0, 0.0, 0.0];
        let ejecta = array![0.0, 0.0, 10.0, 10.0];
        let cfg = CraterTransportConfig {
            n_materials: 5,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 500.0,
            transient_radius: 400.0,
            melt_fraction: 0.02,
            ..Default::default()
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            Some(ev),
        );

        let distal = stack.columns[3].surface_fractions(10.0, 5);
        assert_eq!(distal[2], 0.0, "mare_glass must not form from pure anorthosite streamtube");
        assert!(distal[3] > 0.0 && distal[3] < 0.01, "highland_glass must form at realistic streamtube rate: {}", distal[3]);
        assert!((distal[4] - 0.1).abs() < 1e-12, "surviving Zone II old_glass must not be overwritten: {}", distal[4]);
        assert!((distal.iter().sum::<f64>() - 1.0).abs() < 1e-14);
    }

    #[test]
    fn test_poisson_mixing_gardens_bare_unfragmented_basement() {
        let mut stack = CompositionStack::new(2);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        assert!(stack.columns[0].layers.is_empty());

        stack
            .apply_poisson_mixing(&[0, 1], &[0.5, 1.0], &[1.0, 1.0], 42)
            .unwrap();
        let reg = stack.regolith_thickness(0.5, None);
        assert!((reg[0] - 1.0).abs() < 1e-12);
        assert!((reg[1] - 1.0).abs() < 1e-12);
    }

    #[test]
    fn test_minton_costello_secondary_poisson_distribution() {
        let delta_k = 83.3_f64; // ~100 Myr lunar NPF degradation state (m^2)
        let d_primary = 10_000.0_f64; // d_sec_max = 500 m -> z_max = 40 m
        let z_max = SEC_H_RATIO * SEC_MAX_FRAC * d_primary;

        let l_shallow = minton_costello_secondary_lambda(0.05, delta_k, d_primary, 1.0);
        let l_mid = minton_costello_secondary_lambda(0.40, delta_k, d_primary, 1.0);
        let l_deep = minton_costello_secondary_lambda(5.0, delta_k, d_primary, 1.0);
        let l_beyond = minton_costello_secondary_lambda(z_max + 0.1, delta_k, d_primary, 1.0);

        assert!(l_shallow > l_mid && l_mid > l_deep && l_deep > 0.0);
        assert_eq!(l_beyond, 0.0);

        // Across 4,000 face draws, empirical median z_50 must satisfy lambda(z_50) ~= ln(2) (~0.34 m at 100 Myr)
        let mut draws: Vec<f64> = (0..4000)
            .map(|fid| sample_secondary_poisson_depth(delta_k, d_primary, 1.0, 1e-4, 2026, fid))
            .collect();
        draws.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let z_50 = 0.5 * (draws[1999] + draws[2000]);
        let lam_at_z50 = minton_costello_secondary_lambda(z_50, delta_k, d_primary, 1.0);
        assert!(
            (lam_at_z50 - std::f64::consts::LN_2).abs() < 0.05,
            "Expected lambda(z_50) ~= ln(2), got {lam_at_z50} at z_50={z_50}"
        );
        assert!(
            (0.25..=0.55).contains(&z_50),
            "Unexpected 100 Myr median secondary gardening depth z_50={z_50} m"
        );
    }

    #[test]
    fn test_interior_melt_sheet_ponds_in_lowest_floor_contours() {
        // 5 faces inside/outside a crater of R = 1000 m, R_tc = 850 m:
        //   Face 0 (r=300 m, z=-200 m): deepest flat floor ring
        //   Face 1 (r=500 m, z=-195 m): slightly higher floor ring
        //   Face 2 (r=50  m, z=-100 m): central peak summit (above melt pool!)
        //   Face 3 (r=850 m, z=-50  m): crater wall (above melt pool!)
        //   Face 4 (r=1500m, z=-250 m): outside crater rim (must NOT receive interior melt!)
        let mut stack = CompositionStack::new(5);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap(); // 0
        stack.add_material(MaterialSpec::new("impact melt")).unwrap(); // 1
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Seed 50 m of fragmented floor breccia on all faces so we verify melt sits coherently on top
        stack
            .add_initial_layer("anorthosite", &[50.0, 50.0, 50.0, 50.0, 50.0], 1.0)
            .unwrap();
        stack
            .set_glass_production(
                "impact melt",
                1.0,
                0.0,
                1.5,
                3.4e6,
                None,
                None,
                None,
                None,
                true,
            )
            .unwrap();

        let dist = array![300.0, 500.0, 50.0, 850.0, 1500.0];
        let area = array![1.0e6, 1.0e6, 2.0e5, 1.0e6, 1.0e6];
        let elev = array![-200.0, -198.0, -100.0, -50.0, -250.0];
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 1000.0,
            transient_radius: 850.0,
            melt_fraction: 0.05,
            ..Default::default()
        };

        let fm_ret = (0.05 - ejected_melt_fraction(0.05)).max(0.0);
        let expected_v_ret = fm_ret * (std::f64::consts::PI / 3.0) * 850.0_f64.powi(3);
        assert!(expected_v_ret > 0.0);

        let before_total_vol: f64 = stack
            .explicit_material_volumes(area.view(), None)
            .iter()
            .sum();

        let modified = apply_interior_melt_sheet(
            &mut stack.columns,
            dist.view(),
            area.view(),
            elev.view(),
            &cfg,
            Some(ev),
        );

        let after_vols = stack.explicit_material_volumes(area.view(), None);
        let after_total_vol: f64 = after_vols.iter().sum();

        // Total column volume is strictly conserved (in-place replacement)
        assert!((after_total_vol - before_total_vol).abs() < 1e-6);
        // Emplaced melt volume matches V_ret to machine precision
        assert!(
            (after_vols[1] - expected_v_ret).abs() / expected_v_ret < 1e-9,
            "emplaced melt vol {} != expected {}",
            after_vols[1],
            expected_v_ret
        );
        // Only the two low floor faces (0 and 1) are submerged; central peak (2), wall (3), and exterior (4) stay unmelted
        assert_eq!(modified.len(), 2);
        assert!(modified.contains(&0) && modified.contains(&1));
        // Face 0 (deepest) has thicker melt sheet than Face 1 (2 m higher)
        let h0 = stack.columns[0].layers.last().unwrap().thickness;
        let h1 = stack.columns[1].layers.last().unwrap().thickness;
        assert!((h0 - h1 - 2.0).abs() < 1e-9, "expected h0 - h1 == 2 m, got {h0} vs {h1}");
        // Melt sheet is coherent (fragmented_fraction == 0.0) on top of fragmented breccia (1.0)
        assert_eq!(stack.columns[0].layers.last().unwrap().fragmented_fraction, 0.0);
        assert_eq!(stack.columns[0].regolith_thickness(0.5), 0.0);
        assert_eq!(stack.columns[1].regolith_thickness(0.5), 0.0);
        // Central peak, wall, and exterior keep their original 50 m regolith and 0% melt
        for f in [2usize, 3, 4] {
            assert_eq!(stack.columns[f].surface_fractions(1.0, 2)[1], 0.0);
            assert!((stack.columns[f].regolith_thickness(0.5) - 50.0).abs() < 1e-9);
        }
    }

    #[test]
    fn test_maxwell_z_streamtube_radial_melt_enrichment_and_conservation() {
        // 1. Direct verification of Maxwell Z=3 streamtube solver and exact integral conservation
        for &fm_ej in &[1e-4, 0.01, 0.05, 0.25, 0.75, 0.99] {
            let u_m = maxwell_z_melt_u(fm_ej);
            assert!(u_m > 0.0 && u_m < 1.0);
            let check = 4.0 * u_m - 3.0 * u_m.powf(4.0 / 3.0);
            assert!(
                (check - fm_ej).abs() < 1e-13,
                "maxwell_z_melt_u({fm_ej}) = {u_m}, residual = {}",
                (check - fm_ej).abs()
            );

            // Partition [0, 1] into 20 non-uniform intervals; weighted average must equal fm_ej
            let edges: Vec<f64> = (0..=20).map(|i| (i as f64 / 20.0).powi(2)).collect();
            let mut prev_f = 1.0_f64;
            let mut total_integ = 0.0_f64;
            for w in edges.windows(2) {
                let f_avg = maxwell_z_streamtube_melt_fraction(w[0], w[1], u_m);
                assert!(f_avg <= prev_f + 1e-14, "melt fraction must decrease monotonically with u");
                prev_f = f_avg;
                total_integ += f_avg * (w[1] - w[0]);
            }
            assert!(
                (total_integ - fm_ej).abs() < 1e-12,
                "streamtube integral {total_integ} != fm_ej {fm_ej}"
            );
        }

        // 2. End-to-end apply_crater_transport with 1 cavity face and 4 radial ejecta rings
        let mut stack = CompositionStack::new(5);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap(); // 0
        stack.add_material(MaterialSpec::new("impact melt")).unwrap(); // 1
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack
            .set_glass_production("impact melt", 1.0, 0.0, 1.0, 3.4e6, None, None, None, None, true)
            .unwrap();

        // Face 0: cavity (r=200 m, dz=-40 m)
        // Faces 1..4: ejecta rings at 1.5 R (proximal), 3 R, 6 R, 12 R (distal)
        let dist = array![200.0, 1500.0, 3000.0, 6000.0, 12000.0];
        let area = array![100.0, 100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-40.0, 0.0, 0.0, 0.0, 0.0];
        let ejecta = array![0.0, 25.0, 10.0, 4.0, 1.0]; // V_dep = 4000 m^3 == V_cut
        let fm = 0.08_f64;
        let fm_ej = ejected_melt_fraction(fm);
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-6,
            min_layer_thickness: 1e-6,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            secondary_mixing_params: SecondaryMixingParams::default(),
            ejecta_material_id: None,
            breccia_material_id: None,
            ejecta_track_age: false,
            breccia_track_age: false,
            age_bin_config: None,
            glass_productions: stack.glass_productions.clone(),
        };
        let ev = CraterEventInfo {
            radius: 1000.0,
            transient_radius: 850.0,
            melt_fraction: fm,
            ..Default::default()
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            &cfg,
            Some(ev),
        );

        let f_prox = stack.columns[1].surface_fractions(1.0, 2)[1];
        let f_mid1 = stack.columns[2].surface_fractions(1.0, 2)[1];
        let f_mid2 = stack.columns[3].surface_fractions(1.0, 2)[1];
        let f_dist = stack.columns[4].surface_fractions(1.0, 2)[1];

        // Strictly increasing melt fraction with distance from crater rim
        assert!(
            f_dist > f_mid2 && f_mid2 > f_mid1 && f_mid1 > f_prox && f_prox > 0.0,
            "expected strictly increasing radial melt enrichment: prox={f_prox}, mid1={f_mid1}, mid2={f_mid2}, dist={f_dist}"
        );
        // Distal ejecta should be strongly melt-enriched compared to average fm_ej, and proximal depleted
        assert!(f_dist > 5.0 * fm_ej, "distal melt fraction {f_dist} should greatly exceed average {fm_ej}");
        assert!(f_prox < 0.5 * fm_ej, "proximal melt fraction {f_prox} should be well below average {fm_ej}");

        // Total ejected melt volume must equal fm_ej * V_dep to machine precision
        let total_melt_vol = stack.explicit_material_volumes(area.view(), None)[1];
        let expected_melt_vol = fm_ej * 4000.0;
        assert!(
            (total_melt_vol - expected_melt_vol).abs() / expected_melt_vol < 1e-12,
            "total ejected melt volume {total_melt_vol} != expected {expected_melt_vol}"
        );
    }
}
