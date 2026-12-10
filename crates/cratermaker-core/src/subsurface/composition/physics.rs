//! Impact melt scaling, Maxwell Z-model streamtubes, Oberbeck mixing, and Poisson gardening.

use super::types::{DEFAULT_SECONDARY_MIXING_FACTOR, hash_unit_f64, not_positive_normal};
use ndarray::{Array1, Array2};
use serde::{Deserialize, Serialize};

/// Compute Abramov et al. (2012) / Huang et al. (2018) SI Eq. 5 melt volume fraction `V_melt / V_tc`.
pub fn abramov_melt_fraction(
    projectile_diameter: f64,
    gravity: f64,
    impact_velocity: f64,
    melt_energy: f64,
) -> f64 {
    if not_positive_normal(projectile_diameter)
        || not_positive_normal(gravity)
        || not_positive_normal(impact_velocity)
        || not_positive_normal(melt_energy)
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
    if not_positive_normal(fm) {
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
    if !ejected_melt_frac.is_finite() || ejected_melt_frac <= 0.0 {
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
    if not_positive_normal(u_m) || a.is_nan() || b.is_nan() || b <= a {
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
    if !distance_m.is_finite() || distance_m <= 0.0 {
        return 0.0;
    }
    let g_moon = crate::target::LUNAR_SURFACE_GRAVITY;
    let g_eff = if gravity > 0.0 && gravity.is_finite() {
        gravity
    } else {
        g_moon
    };
    let r_km_eq = (g_eff / g_moon) * (distance_m * 1e-3);
    let mu = 0.0183 * r_km_eq.powf(0.87);
    if mu <= 5.0 { mu } else { 0.5 * mu + 2.5 }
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
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct SecondaryMixingParams {
    /// Maximum secondary crater diameter as a fraction of primary crater diameter (`D_s,max / D`).
    pub max_frac: f64,
    /// Minimum secondary crater diameter (m).
    pub d_min: f64,
    /// Secondary crater excavation depth-to-diameter ratio (`d_exc / D_s`).
    pub h_ratio: f64,
    /// Proximal single-crater diffusive degradation coefficient `K_{d,1}`.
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
    pub fn validate(&self) -> crate::Result<()> {
        if !(self.max_frac.is_finite() && self.max_frac > 0.0) {
            return Err(crate::CratermakerError::InvalidInput(
                "sec_max_frac must be finite and positive".into(),
            ));
        }
        if !(self.d_min.is_finite() && self.d_min > 0.0) {
            return Err(crate::CratermakerError::InvalidInput(
                "sec_d_min must be finite and positive".into(),
            ));
        }
        if !(self.h_ratio.is_finite() && self.h_ratio > 0.0) {
            return Err(crate::CratermakerError::InvalidInput(
                "sec_h_ratio must be finite and positive".into(),
            ));
        }
        if !(self.kp1.is_finite() && self.kp1 > 0.0) {
            return Err(crate::CratermakerError::InvalidInput(
                "sec_kp1 must be finite and positive".into(),
            ));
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
    if not_positive_normal(depth)
        || not_positive_normal(delta_k)
        || not_positive_normal(primary_diameter)
        || not_positive_normal(scale_factor)
    {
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

/// Precomputed crater-invariant constants for [`sample_secondary_poisson_depth_with_params`],
/// avoiding redundant per-face logarithms and divisions across distal ray blankets.
#[derive(Clone, Copy, Debug)]
pub struct PreparedSecondarySampler {
    pub z_lo: f64,
    pub z_max: f64,
    pref: f64,
    lam_lo_per_dk: f64,
}

impl PreparedSecondarySampler {
    #[inline]
    pub fn new(
        primary_diameter: f64,
        scale_factor: f64,
        min_depth: f64,
        params: &SecondaryMixingParams,
    ) -> Option<Self> {
        if not_positive_normal(primary_diameter) || not_positive_normal(scale_factor) {
            return None;
        }
        let ds_max = (params.max_frac * primary_diameter).max(2.0 * params.d_min);
        let z_max = params.h_ratio * ds_max;
        let z_lo = min_depth.max(1e-4);
        if z_max <= z_lo {
            return None;
        }
        let ln_span = (ds_max / params.d_min).ln().max(1.0);
        let pref =
            scale_factor * (2.0 * params.h_ratio * params.h_ratio) / (3.0 * params.kp1 * ln_span);
        let q_lo = z_lo / z_max;
        let taper_lo = (1.0 - 3.0 * q_lo * q_lo + 2.0 * q_lo * q_lo * q_lo).max(0.0);
        let lam_lo_per_dk = pref * taper_lo / (z_lo * z_lo);
        if not_positive_normal(lam_lo_per_dk) {
            return None;
        }
        Some(Self {
            z_lo,
            z_max,
            pref,
            lam_lo_per_dk,
        })
    }

    #[inline]
    pub fn sample(&self, delta_k: f64, seed: u64, face_id: usize) -> f64 {
        if not_positive_normal(delta_k) {
            return 0.0;
        }
        let face_seed = seed.wrapping_add(0xD1B5_4A32_D192_ED03)
            ^ (face_id as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
        let u: f64 = hash_unit_f64(face_seed);
        if !(u > 0.0 && u < 1.0) {
            return 0.0;
        }
        let target_lam = -(1.0 - u).ln();
        if delta_k * self.lam_lo_per_dk <= target_lam {
            return 0.0;
        }
        // Exact closed-form root of `pref * (delta_k / z^2) * (1 - 3 q^2 + 2 q^3) = target_lam` on `q = z / z_max in (0, 1)`
        // via depressed cubic `u^3 - (3 + c) u + 2 = 0` in `u = 1 / q > 1`, where `c = target_lam * z_max^2 / (pref * delta_k)`.
        let c = target_lam * self.z_max * self.z_max / (self.pref * delta_k);
        let p_over_3 = 1.0 + c / 3.0;
        let cos_3theta = (-p_over_3.powf(-1.5)).clamp(-1.0, 0.0);
        let u_root = 2.0 * p_over_3.sqrt() * (cos_3theta.acos() / 3.0).cos();
        (self.z_max / u_root).clamp(self.z_lo, self.z_max)
    }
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
    let Some(sampler) =
        PreparedSecondarySampler::new(primary_diameter, scale_factor, min_depth, params)
    else {
        return 0.0;
    };
    sampler.sample(delta_k, seed, face_id)
}

/// Single quadrature matrix term in a [`PoissonMixingBin`].
#[derive(Clone, Debug)]
pub struct PoissonMixingTerm {
    /// Start index into [`PoissonMixingPlan::crater_edges`].
    pub edge_offset: usize,
    /// Number of diameter edges (`matrix.ncols() + 1`).
    pub n_edges: usize,
    /// Quadrature kernel `(n_depths, n_edges - 1)` mapping differential counts `dn` to expected overturns `λ(z)`.
    pub matrix: Array2<f64>,
}

/// Precomputed Poisson overturning geometry for one face-size bin.
#[derive(Clone, Debug)]
pub struct PoissonMixingBin {
    /// Global face indices belonging to this bin.
    pub face_indices: Vec<usize>,
    /// Geometric depth grid `z` (m) of length `n_depths`.
    pub depths: Vec<f64>,
    /// Primary and (optional) secondary quadrature terms.
    pub terms: Vec<PoissonMixingTerm>,
}

/// Cached quadrature plan for subpixel primary + Minton/Costello secondary Poisson overturning.
#[derive(Clone, Debug)]
pub struct PoissonMixingPlan {
    /// Active face-size bins with non-empty faces and valid depth ranges.
    pub bins: Vec<PoissonMixingBin>,
    /// Concatenated crater-diameter edges across every term of every bin.
    pub crater_edges: Array1<f64>,
}

use crate::math::{geomspace as geomspace_vec, interp_clamped_bounds as interp_clamped};

impl PoissonMixingPlan {
    /// Return the midpoint crater diameters for each active bin's secondary overturning term
    /// when caller-supplied secondary degradation values override [`crate::morphology::basicmoon::DegradationParams`].
    pub fn secondary_midpoints(
        bin_face_counts: &[usize],
        bin_max_sizes: &[f64],
        smallest_length: f64,
        excavation_ratio: f64,
        include_secondaries: bool,
        sec_params: &SecondaryMixingParams,
        has_radial_profile: bool,
    ) -> Vec<Option<Array1<f64>>> {
        let mut out = Vec::new();
        if !include_secondaries {
            return out;
        }
        let d_sec_cap = bin_max_sizes.last().copied().unwrap_or(100e3).max(100e3);
        let z_min = smallest_length.clamp(1e-4, 1e-3);
        let base_d_max = bin_max_sizes.first().copied().unwrap_or(0.0);
        for (&n_faces, &dc_max_f) in bin_face_counts.iter().zip(bin_max_sizes.iter()) {
            if n_faces == 0 || dc_max_f <= 0.0 {
                continue;
            }
            let is_local_bin = has_radial_profile && dc_max_f <= 1.05 * base_d_max;
            let d_upper_sec = if is_local_bin { d_sec_cap } else { dc_max_f };
            let z_max_pri = excavation_ratio * dc_max_f;
            let z_max_sec = sec_params.h_ratio * sec_params.max_frac * d_upper_sec;
            let z_max = z_max_pri.max(z_max_sec.min(z_max_pri.max(50.0)));
            if z_max <= z_min {
                continue;
            }
            let d_thresh = 2.0 * sec_params.d_min / sec_params.max_frac;
            let d_min_sec_p = d_thresh.max(z_min / (sec_params.h_ratio * sec_params.max_frac));
            if d_upper_sec > d_thresh && d_upper_sec > d_min_sec_p {
                let edges = geomspace_vec(d_min_sec_p, d_upper_sec, 97);
                let mids = Array1::from_iter((0..96).map(|j| (edges[j] * edges[j + 1]).sqrt()));
                out.push(Some(mids));
            } else {
                out.push(None);
            }
        }
        out
    }

    /// Build a cached [`PoissonMixingPlan`] across all mesh face-size bins.
    #[allow(clippy::too_many_arguments)]
    pub fn build(
        bin_face_indices: Vec<Vec<usize>>,
        bin_max_sizes: &[f64],
        smallest_length: f64,
        target_radius: f64,
        excavation_ratio: f64,
        include_secondaries: bool,
        secondary_mixing_factor: f64,
        sec_params: &SecondaryMixingParams,
        degradation_params: &crate::morphology::basicmoon::DegradationParams,
        radial_profile: Option<(&[f64], &[f64])>,
        custom_secondary_kd: Option<&[Option<Vec<f64>>]>,
    ) -> Self {
        let alpha = excavation_ratio;
        let sec_scale = (secondary_mixing_factor / DEFAULT_SECONDARY_MIXING_FACTOR).max(0.0);
        let fe = degradation_params.fe;
        let max_globe_r = std::f64::consts::PI * target_radius;
        let d_sec_cap = bin_max_sizes.last().copied().unwrap_or(100e3).max(100e3);
        let n_grid = 80usize;
        let z_min = smallest_length.clamp(1e-4, 1e-3);
        let base_d_max = bin_max_sizes.first().copied().unwrap_or(0.0);

        let mut bins = Vec::new();
        let mut all_edges = Vec::new();
        let mut active_bin_idx = 0usize;

        for (face_indices, &dc_max_f) in bin_face_indices.into_iter().zip(bin_max_sizes.iter()) {
            if face_indices.is_empty() || dc_max_f <= 0.0 {
                continue;
            }
            let is_local_bin = radial_profile.is_some() && dc_max_f <= 1.05 * base_d_max;
            let d_upper_sec = if is_local_bin { d_sec_cap } else { dc_max_f };
            let z_max_pri = alpha * dc_max_f;
            let z_max_sec = if include_secondaries {
                sec_params.h_ratio * sec_params.max_frac * d_upper_sec
            } else {
                0.0
            };
            let z_max = z_max_pri.max(z_max_sec.min(z_max_pri.max(50.0)));
            if z_max <= z_min {
                continue;
            }

            let depths = geomspace_vec(z_min, z_max, n_grid);
            let mut terms = Vec::new();

            // 1. Subpixel primary overturning (`D <= dc_max`)
            let d_min_pri = z_min / alpha;
            if dc_max_f > d_min_pri {
                let d_edges_pri = geomspace_vec(d_min_pri, dc_max_f, n_grid + 1);
                let mut area_mat = Array2::<f64>::zeros((n_grid, n_grid));
                for j in 0..n_grid {
                    let d_mid = (d_edges_pri[j] * d_edges_pri[j + 1]).sqrt();
                    let r_mid = 0.5 * d_mid;
                    let area = std::f64::consts::PI * r_mid * r_mid;
                    let inv_z_exc = 1.0 / (alpha * d_mid);
                    for i in 0..n_grid {
                        let factor = (1.0 - depths[i] * inv_z_exc).max(0.0);
                        area_mat[[i, j]] = area * factor;
                    }
                }
                let edge_offset = all_edges.len();
                let n_edges = d_edges_pri.len();
                all_edges.extend_from_slice(&d_edges_pri);
                terms.push(PoissonMixingTerm {
                    edge_offset,
                    n_edges,
                    matrix: area_mat,
                });
            }

            // 2. Minton et al. (2019) -> Costello et al. (2018, 2020) secondary overturning
            let d_thresh = 2.0 * sec_params.d_min / sec_params.max_frac;
            if include_secondaries && d_upper_sec > d_thresh {
                let d_min_sec_p = d_thresh.max(z_min / (sec_params.h_ratio * sec_params.max_frac));
                if d_upper_sec > d_min_sec_p {
                    let n_sec = 96usize;
                    let d_edges_sec = geomspace_vec(d_min_sec_p, d_upper_sec, n_sec + 1);
                    let d_mid_sec: Vec<f64> = (0..n_sec)
                        .map(|j| (d_edges_sec[j] * d_edges_sec[j + 1]).sqrt())
                        .collect();
                    let custom_kd = custom_secondary_kd
                        .and_then(|v| v.get(active_bin_idx))
                        .and_then(|opt| opt.as_deref());

                    let mut sec_mat = Array2::<f64>::zeros((n_grid, n_sec));
                    for j in 0..n_sec {
                        let dm = d_mid_sec[j];
                        let f_unres =
                            if is_local_bin && let Some((bin_d_min, bin_r_max)) = radial_profile {
                                if dm <= dc_max_f {
                                    1.0
                                } else {
                                    let r_res =
                                        interp_clamped(dm, bin_d_min, bin_r_max, 0.0, max_globe_r);
                                    let r_deg = (0.5 * fe * dm).max(1e-9);
                                    (1.0 - (r_res / r_deg).powi(2)).clamp(0.0, 1.0)
                                }
                            } else {
                                1.0
                            };
                        let kd = match custom_kd {
                            Some(slice) if j < slice.len() => slice[j],
                            _ => crate::morphology::basicmoon::degradation_function_with_params(
                                dm,
                                degradation_params,
                            ),
                        };
                        let dk_per_crater =
                            f_unres * kd * (std::f64::consts::PI * (0.5 * dm).powi(2) * fe * fe);
                        let ds_max = (sec_params.max_frac * dm).max(2.0 * sec_params.d_min);
                        let z_sec_max = sec_params.h_ratio * ds_max;
                        let ln_span = (ds_max / sec_params.d_min).ln().max(1.0);
                        let pref = sec_scale * (2.0 * sec_params.h_ratio.powi(2))
                            / (3.0 * sec_params.kp1 * ln_span);
                        let col_scale = pref * dk_per_crater;
                        for i in 0..n_grid {
                            let z = depths[i];
                            let q = z / z_sec_max;
                            if q < 1.0 {
                                let taper = (1.0 - 3.0 * q * q + 2.0 * q * q * q).max(0.0);
                                sec_mat[[i, j]] = (col_scale * taper) / (z * z);
                            }
                        }
                    }
                    let edge_offset = all_edges.len();
                    let n_edges = d_edges_sec.len();
                    all_edges.extend_from_slice(&d_edges_sec);
                    terms.push(PoissonMixingTerm {
                        edge_offset,
                        n_edges,
                        matrix: sec_mat,
                    });
                }
            }

            active_bin_idx += 1;
            bins.push(PoissonMixingBin {
                face_indices,
                depths,
                terms,
            });
        }

        Self {
            bins,
            crater_edges: Array1::from_vec(all_edges),
        }
    }

    /// Return `true` if `n_formed` produces at least one positive differential count `dn > 0` across any term.
    pub fn has_active_overturn(&self, n_formed: &[f64]) -> bool {
        if n_formed.len() != self.crater_edges.len() {
            return false;
        }
        for bin in &self.bins {
            for term in &bin.terms {
                let n_cum = &n_formed[term.edge_offset..term.edge_offset + term.n_edges];
                if n_cum.windows(2).any(|w| w[0] > w[1]) {
                    return true;
                }
            }
        }
        false
    }

    /// Precompute per-bin 1-My expected overturn rate vectors `λ_1(z)` from unit cumulative counts
    /// `unit_n_formed` (`prod_model.csfd(edge)`).
    ///
    /// Because every [`crate::production::ProductionModel`] factors as `N(D, t_a, t_b) = csfd(D) * chronology(t_a, t_b)`,
    /// the expected overturns over any interval with chronology increment `ΔΦ = chronology(t_a, t_b)` equal
    /// `ΔΦ * λ_1(z)` identically.
    pub fn compute_unit_lambdas(&self, unit_n_formed: &[f64]) -> crate::Result<Vec<Vec<f64>>> {
        if unit_n_formed.len() != self.crater_edges.len() {
            return Err(crate::CratermakerError::DimensionMismatch(format!(
                "unit_n_formed length ({}) must match crater_edges length ({})",
                unit_n_formed.len(),
                self.crater_edges.len()
            )));
        }
        let mut out = Vec::with_capacity(self.bins.len());
        let mut dn_buf = Vec::new();
        for bin in &self.bins {
            let n_d = bin.depths.len();
            let mut lam = vec![0.0_f64; n_d];
            for term in &bin.terms {
                let n_cum = &unit_n_formed[term.edge_offset..term.edge_offset + term.n_edges];
                let n_cols = term.n_edges.saturating_sub(1);
                dn_buf.clear();
                dn_buf.extend((0..n_cols).map(|j| (n_cum[j] - n_cum[j + 1]).max(0.0)));
                for (i, lam_i) in lam.iter_mut().enumerate() {
                    let row = term.matrix.row(i);
                    let mut acc = 0.0_f64;
                    for (m_ij, &dn_j) in row.iter().zip(dn_buf.iter()) {
                        acc += m_ij * dn_j;
                    }
                    *lam_i += acc;
                }
            }
            for v in &mut lam {
                *v = v.max(0.0);
            }
            for i in 1..n_d {
                if lam[i] > lam[i - 1] {
                    lam[i] = lam[i - 1];
                }
            }
            out.push(lam);
        }
        Ok(out)
    }

    /// Evaluate per-bin overturn probabilities $1 - \exp(-\lambda(z))$ from cumulative counts `n_formed`.
    /// Returns `Ok(None)` when every probability is zero across all bins.
    pub fn evaluate_probs(&self, n_formed: &[f64]) -> crate::Result<Option<Vec<Vec<f64>>>> {
        let lambdas = self.compute_unit_lambdas(n_formed)?;
        let mut out = Vec::with_capacity(lambdas.len());
        let mut any_positive = false;
        for lam in lambdas {
            let probs: Vec<f64> = lam
                .into_iter()
                .map(|l| {
                    let p = -(-l.max(0.0)).exp_m1();
                    if p > 0.0 {
                        any_positive = true;
                    }
                    p
                })
                .collect();
            out.push(probs);
        }
        if any_positive {
            Ok(Some(out))
        } else {
            Ok(None)
        }
    }
}

/// Per-face lazy chronology accumulator for exact deferred subpixel Poisson vertical overturning.
///
/// On any face untouched by resolved craters or global diffusion over `[Φ_a, Φ_b]`, sequential
/// `mix_top(Z_k)` steps reduce to `mix_top(max_k Z_k)`, where `max_k Z_k` has exact survival
/// probability `1 - exp(-(Φ_b - Φ_a) * λ_1(z))`. Deferring evaluation until a face is actually
/// touched by a resolved crater batch or a global diffusion flush avoids scanning the entire mesh
/// between small non-overlapping crater batches.
#[derive(Clone, Debug)]
pub struct LazyPoissonTracker<'a> {
    pub plan: &'a PoissonMixingPlan,
    pub unit_lambdas: Vec<Vec<f64>>,
    pub log_depths: Vec<Vec<f64>>,
    pub face_to_bin: Vec<u32>,
    pub face_last_chron: Vec<f64>,
    pub chron_cursor: f64,
    pub seed_base: Option<u64>,
    pub has_any_rate: bool,
}

impl<'a> LazyPoissonTracker<'a> {
    /// Precompute per-bin 1-My overturn rates and face-to-bin lookup tables from `unit_n_formed`.
    pub fn new(plan: &'a PoissonMixingPlan, unit_n_formed: &[f64]) -> crate::Result<Self> {
        let unit_lambdas = plan.compute_unit_lambdas(unit_n_formed)?;
        let has_any_rate = unit_lambdas
            .iter()
            .any(|lam| lam.first().copied().unwrap_or(0.0) > 0.0);
        let log_depths: Vec<Vec<f64>> = plan
            .bins
            .iter()
            .map(|b| b.depths.iter().map(|&d| d.ln()).collect())
            .collect();
        let n_slots = if has_any_rate {
            plan.bins
                .iter()
                .flat_map(|b| b.face_indices.iter().copied())
                .max()
                .map_or(0, |m| m + 1)
        } else {
            0
        };
        let mut face_to_bin = vec![u32::MAX; n_slots];
        if has_any_rate {
            for (b, bin) in plan.bins.iter().enumerate() {
                if unit_lambdas[b].first().copied().unwrap_or(0.0) > 0.0 {
                    for &f in &bin.face_indices {
                        if f < n_slots {
                            face_to_bin[f] = b as u32;
                        }
                    }
                }
            }
        }
        Ok(Self {
            plan,
            unit_lambdas,
            log_depths,
            face_to_bin,
            face_last_chron: vec![0.0_f64; n_slots],
            chron_cursor: 0.0,
            seed_base: None,
            has_any_rate,
        })
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    pub(super) fn sample_face_depth(
        &self,
        face_idx: usize,
        bin_idx: usize,
        last_chron: f64,
        chron_cursor: f64,
        seed_base: u64,
        col: &super::column::FaceColumn,
        merge_tol: f64,
    ) -> Option<f64> {
        sample_lazy_poisson_depth(
            &self.plan.bins,
            &self.unit_lambdas,
            &self.log_depths,
            face_idx,
            bin_idx,
            last_chron,
            chron_cursor,
            seed_base,
            col,
            merge_tol,
        )
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
pub(super) fn sample_lazy_poisson_depth(
    bins: &[PoissonMixingBin],
    unit_lambdas: &[Vec<f64>],
    log_depths: &[Vec<f64>],
    face_idx: usize,
    bin_idx: usize,
    last_chron: f64,
    chron_cursor: f64,
    seed_base: u64,
    col: &super::column::FaceColumn,
    merge_tol: f64,
) -> Option<f64> {
    if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
        return None;
    }
    let delta_chron = chron_cursor - last_chron;
    if not_positive_normal(delta_chron) {
        return None;
    }
    let unit_lam = &unit_lambdas[bin_idx];
    let depths = &bins[bin_idx].depths;
    let n_d = depths.len();
    if n_d == 0 {
        return None;
    }
    let lam0 = unit_lam[0];
    if not_positive_normal(lam0) {
        return None;
    }

    let face_seed = seed_base
        ^ ((bin_idx as u64).wrapping_add(1)).wrapping_mul(0xD1B5_4A32_D192_ED03)
        ^ (face_idx as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15)
        ^ chron_cursor.to_bits().rotate_left(17)
        ^ last_chron.to_bits().rotate_right(13);
    let u = hash_unit_f64(face_seed);
    if !(0.0..1.0).contains(&u) {
        return None;
    }

    if u > 0.0 {
        let target_lam1 = -(1.0 - u).ln() / delta_chron;
        if lam0 <= target_lam1 {
            return None;
        }
        let mut lo = 0usize;
        let mut hi = n_d;
        while lo + 1 < hi {
            let mid = (lo + hi) / 2;
            if unit_lam[mid] >= target_lam1 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let z_upper = depths[(lo + 1).min(n_d - 1)];
        if let Some(top) = col.layers.last()
            && top.thickness >= z_upper
            && (top.fragmented_fraction - 1.0).abs() <= merge_tol
        {
            return None;
        }
        let p_lo = -(-(delta_chron * unit_lam[lo])).exp_m1();
        let z = if lo + 1 < n_d {
            let p_hi = -(-(delta_chron * unit_lam[lo + 1])).exp_m1();
            if p_lo > p_hi {
                let frac = ((p_lo - u) / (p_lo - p_hi)).clamp(0.0, 1.0);
                let log_d = &log_depths[bin_idx];
                (log_d[lo] + frac * (log_d[lo + 1] - log_d[lo])).exp()
            } else {
                depths[lo]
            }
        } else {
            depths[lo]
        };
        if not_positive_normal(z) {
            return None;
        }
        if let Some(top) = col.layers.last()
            && top.thickness >= z
            && (top.fragmented_fraction - 1.0).abs() <= merge_tol
        {
            return None;
        }
        Some(z)
    } else {
        let mut lo = 0usize;
        let mut hi = n_d;
        while lo + 1 < hi {
            let mid = (lo + hi) / 2;
            if unit_lam[mid] > 0.0 {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let z = depths[lo];
        if not_positive_normal(z) {
            return None;
        }
        if let Some(top) = col.layers.last()
            && top.thickness >= z
            && (top.fragmented_fraction - 1.0).abs() <= merge_tol
        {
            return None;
        }
        Some(z)
    }
}
