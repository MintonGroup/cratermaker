//! CTEM ray-system intensity and target-alignment solvers (`Blevins25`, `Minton19`, `Huang17`).

use super::params::{
    DEFAULT_HUANG17_FLOWER_EXTENT, DEFAULT_HUANG17_FLOWER_M, DEFAULT_HUANG17_SPIKE_MAX,
    DEFAULT_HUANG17_SPIKE_MIN, RayModel, RayParams,
};
use crate::morphology::morphometry::{GL8_NODES, GL8_WEIGHTS};
use crate::morphology::smootherstep;
use crate::{ArrayResult, CratermakerError, Result};
use libm::erf;
use ndarray::prelude::*;
use rand::SeedableRng;
use rand::prelude::*;
use rand::seq::SliceRandom;
use rand_chacha::ChaCha8Rng;
use rayon::prelude::*;
use std::f64::consts::{PI, SQRT_2, TAU};

/// Azimuthal lookup resolution for the Huang et al. (2017) Superformula contour.
const HUANG17_N_THETA: usize = 2048;
/// Log-radial lookup resolution for the Huang et al. (2017) azimuthal coverage fraction `f(r)`.
const HUANG17_N_RAD: usize = 256;
/// Fractional radial half-width used to feather the Superformula ray edge smoothly on arbitrary meshes.
const HUANG17_FEATHER_FRAC: f64 = 0.08;
/// Fractional radial half-width used to feather each `Blevins25` ray tip smoothly around its nominal `length`.
const BLEVINS25_TIP_FEATHER_FRAC: f64 = 0.18;
/// Fractional outer annulus width over which `Blevins25` rays taper smoothly to zero at `r = rray`.
const BLEVINS25_OUTER_TAPER_FRAC: f64 = 0.15;

/// Smooth `C^2` radial weight in `[0, 1]` for a `Blevins25` ray of nominal extent `length` inside `rray`.
#[inline]
fn blevins25_ray_taper(r: f64, length: f64, rmin: f64, rray: f64) -> f64 {
    if r >= rray {
        return 0.0;
    }
    let outer_lo = (rray * (1.0 - BLEVINS25_OUTER_TAPER_FRAC)).max(rmin);
    let outer_w = if r <= outer_lo || rray - outer_lo <= crate::VSMALL {
        1.0
    } else {
        smootherstep((rray - r) / (rray - outer_lo)).clamp(0.0, 1.0)
    };
    if outer_w <= 0.0 {
        return 0.0;
    }

    let dr = BLEVINS25_TIP_FEATHER_FRAC * length;
    let r_lo = (length - dr).max(rmin);
    let r_hi = (length + dr).min(rray);
    let tip_w = if r <= r_lo || r_hi - r_lo <= crate::VSMALL {
        if r <= r_hi { 1.0 } else { 0.0 }
    } else if r >= r_hi {
        0.0
    } else {
        smootherstep((r_hi - r) / (r_hi - r_lo)).clamp(0.0, 1.0)
    };
    outer_w * tip_w
}

/// Precomputed parameters for a single overlaid CTEM Gaussian ray pattern layer.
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

/// Evaluates a single-layer (`Minton19`) or multi-layer (`Blevins25`) Gaussian ray pattern at one
/// point, returning `(ejecta_intensity, degradation_intensity)`.
#[allow(clippy::too_many_arguments)]
fn ray_patterns_point_gaussian(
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
    gate_degradation_by_length: bool,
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

        // Equation 40/41 of Minton et al. (2019): physical ray width transitions from rw1 near rim to rw0 distally.
        let rw = layer.rw0 * (1.0 - (1.0 - layer.rw1 / layer.rw0) * exp_rw_decay);
        let c = rw / r;
        if c <= crate::VSMALL {
            continue;
        }
        let denom = erf(PI / (2.0 * SQRT_2 * c));
        if denom.abs() <= crate::VSMALL {
            continue;
        }

        // Number of active rays at radius r: continuous for Blevins25 (eliminating concentric ring
        // steps across layers) and integer staircase for historical Minton19 parity.
        let nraymax_p = nraymax_f.powf(ray_p);
        let tmp = nraymax_p - (nraymax_p - 1.0) * log_r_over_l1 / log_rray_over_l1;
        let n_eff = if gate_degradation_by_length {
            let n_int = if tmp < 0.0 {
                layer.nraymax
            } else {
                (tmp.powf(1.0 / ray_p).floor() as usize).clamp(1, layer.nraymax)
            };
            n_int as f64
        } else if tmp <= 1.0 {
            1.0
        } else if r <= l1 || tmp >= nraymax_p {
            nraymax_f
        } else {
            tmp.powf(1.0 / ray_p).clamp(1.0, nraymax_f)
        };

        // Equation 39 of Minton et al. (2019): Gaussian peak normalization per active ray.
        let a = TAU.sqrt() / (n_eff * c * denom);
        let inv_2c2 = 1.0 / (2.0 * c * c);
        let log_vsmall = crate::VSMALL.ln();

        let mut ej_pat = 0.0;
        let mut diff_pat = 0.0;

        for ((&b, &length), &rpeak) in layer.thetari.iter().zip(&layer.lengths).zip(&layer.rpeaks) {
            let tip_w = if gate_degradation_by_length {
                if r <= length { 1.0 } else { 0.0 }
            } else {
                blevins25_ray_taper(r, length, rmin, rray)
            };
            if tip_w <= crate::VSMALL {
                continue;
            }
            let diff_b = (bearing - b).abs();
            let dbearing = diff_b.min(TAU - diff_b);
            let logval = -(dbearing * dbearing) * inv_2c2;
            if logval < log_vsmall {
                continue;
            }
            let w_gauss = tip_w * logval.exp();
            ej_pat += a * w_gauss;

            // Equation 42 of Minton et al. (2019): distal secondary-crater degradation intensity,
            // modulated 1-to-1 by the ray's radial extent weight `tip_w`.
            if rpeak > crate::VSMALL && rtrans > 0.0 {
                let ratio_q = (rtrans / rpeak).powi(ray_q);
                let f = layer.diff_scale * ratio_q * (inv_rayq * (1.0 - ratio_q)).exp();
                if f > crate::VSMALL {
                    diff_pat += f * w_gauss;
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

/// Evaluates the symmetric Gielis (2003) Superformula (`a = b = 1`, `n_2 = n_3`; Huang et al. 2017 Eq. 8).
#[inline]
fn gielis_superformula(theta: f64, m: f64, n1: f64, n2: f64) -> f64 {
    let arg = 0.25 * m * theta;
    let (s, c) = arg.sin_cos();
    let sum = c.abs().powf(n2) + s.abs().powf(n2);
    if sum <= crate::VSMALL {
        1.0
    } else {
        sum.powf(-1.0 / n1)
    }
}

/// Deterministic `(phi0, m_spike, n2_spike, flower_extent)` parameters for the Huang et al. (2017)
/// Superformula ray model on a crater with seed `seed` and distal truncation `fe`.
#[inline]
fn huang17_seed_params(seed: u64, fe: f64) -> (f64, usize, f64, f64) {
    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let phi0 = rng.random::<f64>() * TAU;
    let m_spike = rng.random_range(DEFAULT_HUANG17_SPIKE_MIN..=DEFAULT_HUANG17_SPIKE_MAX);
    // CTEM b8c4e80: default spike extent mvrldsc = 100 r_CE (scaled by 1/1.5 in R units), extended
    // proportionally if `fe` exceeds ~44 so spike rays always span the entire `fe * R` domain
    // without pinching to zero width before `r = fe`.
    let s_max = (100.0_f64 / 1.5_f64).max(1.5 * fe);
    let n2_spike = 8.0 * s_max.log2() + 2.0;
    let flower_extent = DEFAULT_HUANG17_FLOWER_EXTENT.min(0.6 * fe);
    (phi0, m_spike, n2_spike, flower_extent)
}

/// Superposed dimensionless Superformula ray contour `r_p(bearing)` (in crater radii `R`) for `Huang17`.
#[inline]
fn huang17_contour_radius(
    bearing: f64,
    phi0: f64,
    m_spike: usize,
    n2_spike: f64,
    flower_extent: f64,
) -> f64 {
    let theta = (bearing + phi0).rem_euclid(TAU);
    let mag_spike = gielis_superformula(theta, m_spike as f64, 4.0, n2_spike);
    let mag_flower =
        flower_extent * gielis_superformula(theta, DEFAULT_HUANG17_FLOWER_M as f64, 1.0, 0.5);
    mag_spike + mag_flower
}

/// Smooth radial ray-interior indicator in `[0, 1]` with fractional edge feathering `HUANG17_FEATHER_FRAC`.
#[inline]
fn huang17_indicator(r: f64, rp: f64) -> f64 {
    let dr = HUANG17_FEATHER_FRAC * rp;
    let r_lo = rp - dr;
    let r_hi = rp + dr;
    if r <= r_lo {
        1.0
    } else if r >= r_hi || dr <= crate::VSMALL {
        0.0
    } else {
        smootherstep((r_hi - r) / (2.0 * dr)).clamp(0.0, 1.0)
    }
}

#[inline]
fn interp_periodic_table(table: &[f64; HUANG17_N_THETA], angle: f64) -> f64 {
    let scaled = angle.rem_euclid(TAU) * (HUANG17_N_THETA as f64 / TAU);
    let idx0 = (scaled.floor() as usize) % HUANG17_N_THETA;
    let idx1 = (idx0 + 1) % HUANG17_N_THETA;
    let frac = scaled - scaled.floor();
    table[idx0] + frac * (table[idx1] - table[idx0])
}

#[inline]
fn interp_log_radial_table(table: &[f64; HUANG17_N_RAD], r: f64, log_r_max: f64) -> f64 {
    if log_r_max <= crate::VSMALL || r <= 1.0 {
        return table[0];
    }
    let u = (r.ln() / log_r_max).clamp(0.0, 1.0) * ((HUANG17_N_RAD - 1) as f64);
    let idx0 = (u.floor() as usize).min(HUANG17_N_RAD - 1);
    let idx1 = (idx0 + 1).min(HUANG17_N_RAD - 1);
    let frac = u - (idx0 as f64);
    table[idx0] + frac * (table[idx1] - table[idx0])
}

/// Evaluates the Huang et al. (2017) Gielis Superformula ray pattern at one point, returning
/// `(ejecta_intensity, degradation_intensity)` with 1-to-1 degradation modulation.
#[inline]
#[allow(clippy::too_many_arguments)]
fn ray_patterns_point_huang17(
    r_m: f64,
    bearing0: f64,
    crater_radius: f64,
    rmin: f64,
    rray: f64,
    log_r_max: f64,
    phi0: f64,
    rp_table: &[f64; HUANG17_N_THETA],
    inv_f_table: &[f64; HUANG17_N_RAD],
    diff_scale: f64,
) -> (f64, f64) {
    let r = r_m / crater_radius;
    if !r.is_finite() || r > rray {
        return (0.0, 0.0);
    }
    if r <= 1.0 {
        return (1.0, 0.0);
    }

    let theta = (bearing0 + phi0).rem_euclid(TAU);
    let rp = interp_periodic_table(rp_table, theta);
    let w = huang17_indicator(r, rp);
    let ej_raw = w * interp_log_radial_table(inv_f_table, r, log_r_max);
    let ej_out = if rmin > 1.0 && r < rmin {
        let blend = smootherstep((r - 1.0) / (rmin - 1.0)).clamp(0.0, 1.0);
        (1.0 + blend * (ej_raw - 1.0)).max(0.0)
    } else {
        ej_raw.max(0.0)
    };
    // 1-to-1 connection between ejecta thickness ray modulation and distal degradation power.
    (ej_out, (diff_scale * ej_out).max(0.0))
}

/// Evaluates the Huang et al. (2017) Superformula ray patterns across `radial_distances`.
fn ray_patterns_huang17(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_radius: f64,
    rmin: f64,
    seed: u64,
    fe: f64,
) -> (Array1<f64>, Array1<f64>) {
    let rray = fe;
    let log_r_max = rray.ln();
    let (phi0, m_spike, n2_spike, flower_extent) = huang17_seed_params(seed, fe);

    // Precompute superposed Superformula contour r_p(theta) around the full azimuth [0, 2*pi).
    let mut rp_table = [0.0_f64; HUANG17_N_THETA];
    for (k, dst) in rp_table.iter_mut().enumerate() {
        let theta = TAU * (k as f64) / (HUANG17_N_THETA as f64);
        *dst = huang17_contour_radius(theta, 0.0, m_spike, n2_spike, flower_extent);
    }

    // Precompute inverse azimuthal ray coverage 1 / f(r) so the azimuthal mean of distal ejecta
    // equals unity at every radius (Huang et al. 2017 Section 3.2).
    let mut inv_f_table = [1.0_f64; HUANG17_N_RAD];
    let inv_n_theta = 1.0 / (HUANG17_N_THETA as f64);
    for (j, dst) in inv_f_table.iter_mut().enumerate() {
        let r = if HUANG17_N_RAD > 1 {
            (log_r_max * (j as f64) / ((HUANG17_N_RAD - 1) as f64)).exp()
        } else {
            1.0
        };
        let cov = rp_table
            .iter()
            .map(|&rp| huang17_indicator(r, rp))
            .sum::<f64>()
            * inv_n_theta;
        *dst = if cov > 1e-4 { 1.0 / cov } else { 0.0 };
    }

    // Normalize distal degradation so its 2D area integral over 1 < r <= fe equals pi * fe^2.
    let n_sub = 8usize;
    let sub_step = log_r_max / (n_sub as f64);
    let half_w = 0.5 * sub_step;
    let mut area_int_raw = 0.0;
    for s in 0..n_sub {
        let mid = (s as f64) * sub_step + half_w;
        for (&node, &gl_w) in GL8_NODES.iter().zip(GL8_WEIGHTS.iter()) {
            let r = (half_w * node + mid).exp();
            if r <= 1.0 {
                continue;
            }
            let cov = rp_table
                .iter()
                .map(|&rp| huang17_indicator(r, rp))
                .sum::<f64>()
                * inv_n_theta;
            let raw_mean = cov * interp_log_radial_table(&inv_f_table, r, log_r_max);
            let ej_mean = if rmin > 1.0 && r < rmin {
                let blend = smootherstep((r - 1.0) / (rmin - 1.0));
                1.0 + blend * (raw_mean - 1.0)
            } else {
                raw_mean
            };
            area_int_raw += (half_w * gl_w) * (r * r) * (TAU * ej_mean);
        }
    }
    let diff_scale = if area_int_raw > crate::VSMALL {
        (PI * fe * fe) / area_int_raw
    } else {
        0.0
    };

    let n = radial_distances.len();
    let mut ej = vec![0.0_f64; n];
    let mut diff = vec![0.0_f64; n];
    if n < 2048 || (rayon::current_thread_index().is_some() && n < 16_384) {
        for (i, (ej_dst, diff_dst)) in ej.iter_mut().zip(diff.iter_mut()).enumerate() {
            let (e, d) = ray_patterns_point_huang17(
                radial_distances[i],
                bearings[i],
                crater_radius,
                rmin,
                rray,
                log_r_max,
                phi0,
                &rp_table,
                &inv_f_table,
                diff_scale,
            );
            *ej_dst = e;
            *diff_dst = d;
        }
    } else {
        ej.par_iter_mut()
            .zip(diff.par_iter_mut())
            .enumerate()
            .with_min_len(2048)
            .for_each(|(i, (ej_dst, diff_dst))| {
                let (e, d) = ray_patterns_point_huang17(
                    radial_distances[i],
                    bearings[i],
                    crater_radius,
                    rmin,
                    rray,
                    log_r_max,
                    phi0,
                    &rp_table,
                    &inv_f_table,
                    diff_scale,
                );
                *ej_dst = e;
                *diff_dst = d;
            });
    }

    (Array1::from_vec(ej), Array1::from_vec(diff))
}

/// Computes both the ejecta-thickness and distal-degradation ray patterns using the default
/// CTEM / Blevins et al. (2025) layered ray model (`RayModel::Blevins25`).
///
/// # Arguments
///
/// * `radial_distances` - 1D array of radial distances (meters).
/// * `bearings` - 1D array of initial bearing angles (radians, clockwise north).
/// * `crater_diameter` - Crater diameter (meters).
/// * `seed` - Deterministic RNG seed for the crater's ray pattern.
/// * `fe` - Distal ray and secondary-degradation extent in crater radii.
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
) -> Result<(Array1<f64>, Array1<f64>)> {
    ray_patterns_with_params(
        radial_distances,
        bearings,
        crater_diameter,
        seed,
        fe,
        &RayParams::default(),
    )
}

/// Evaluate `(ejecta_intensity, degradation_intensity)` ray patterns with explicit [`RayParams`].
pub fn ray_patterns_with_params(
    radial_distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    crater_diameter: f64,
    seed: u64,
    fe: f64,
    ray: &RayParams,
) -> Result<(Array1<f64>, Array1<f64>)> {
    if radial_distances.len() != bearings.len() {
        return Err(CratermakerError::DimensionMismatch(
            "radial_distances and bearings must have same length".into(),
        ));
    }
    if !(fe.is_finite() && fe > 1.0) {
        return Err(CratermakerError::InvalidInput(
            "fe must be finite and greater than 1.0".into(),
        ));
    }
    ray.validate()?;
    let crater_radius = crater_diameter / 2.0;
    if crater_radius.is_nan() || crater_radius <= 0.0 {
        let n = radial_distances.len();
        return Ok((Array1::zeros(n), Array1::zeros(n)));
    }

    let r_km = (crater_radius / 1000.0).max(1e-9);
    // Continuous ejecta radius normalized by crater radius (Moore et al., 1974).
    let rmin = (2.348 * r_km.powf(0.006)).max(1.0);

    if ray.model == RayModel::Huang17 {
        return Ok(ray_patterns_huang17(
            radial_distances,
            bearings,
            crater_radius,
            rmin,
            seed,
            fe,
        ));
    }

    let (l1, rray, gate_degradation_by_length) = match ray.model {
        RayModel::Blevins25 => {
            // Minimum ray length L1 (CTEM ejecta_emplace.f90:144), clamped >= rmin for small craters.
            let l1_blevins = (5.32 * r_km.powf(0.27)).max(rmin);
            (l1_blevins, fe.max(l1_blevins * 1.5), false)
        }
        RayModel::Minton19 => {
            // Minton et al. (2019) Ray Model 2 (CTEM 2508127): minray = 3 * rmin, clamped <= fe / 1.5
            // when fe is very small so all rays fit within the fe * R degradation region.
            let l1_minton = (3.0 * rmin).min(fe / 1.5).max(rmin);
            (l1_minton, fe.max(l1_minton * 1.5), true)
        }
        RayModel::Huang17 => unreachable!(),
    };
    let log_rray_over_l1 = (rray / l1).ln();

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
    let mut layers = Vec::with_capacity(ray.npatt);
    let mut weight_sum = 0.0;

    for p in 0..ray.npatt {
        let nraymax = match ray.model {
            // Blevins et al. (2025): base offset `nmax` produces layers of `nmax + 1 ..= nmax + npatt` rays.
            RayModel::Blevins25 => ray.nmax + p + 1,
            // Minton et al. (2019) Ray Model 2: single layer of `N_rays = nmax` (`16` by default) narrow rays.
            RayModel::Minton19 => ray.nmax + p,
            RayModel::Huang17 => unreachable!(),
        };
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
            let length = if (nraymax_p - 1.0).abs() <= crate::VSMALL {
                rray
            } else {
                l1 * (log_rray_over_l1 * (rank.powf(ray.p) - 1.0) / (nraymax_p - 1.0)).exp()
            };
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
                for (&length, &rpeak) in layer.lengths.iter().zip(&layer.rpeaks) {
                    if rpeak <= crate::VSMALL {
                        continue;
                    }
                    let tip_w = if gate_degradation_by_length {
                        if r <= length { 1.0 } else { 0.0 }
                    } else {
                        blevins25_ray_taper(r, length, rmin, rray)
                    };
                    if tip_w > crate::VSMALL {
                        let ratio_q = (rtrans / rpeak).powi(ray.q);
                        let f = tip_w * ratio_q * (inv_rayq * (1.0 - ratio_q)).exp();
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
    let n = radial_distances.len();
    let mut ej = vec![0.0_f64; n];
    let mut diff = vec![0.0_f64; n];
    if n < 2048 || (rayon::current_thread_index().is_some() && n < 16_384) {
        for (i, (ej_dst, diff_dst)) in ej.iter_mut().zip(diff.iter_mut()).enumerate() {
            let (e, d) = ray_patterns_point_gaussian(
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
                gate_degradation_by_length,
            );
            *ej_dst = e;
            *diff_dst = d;
        }
    } else {
        ej.par_iter_mut()
            .zip(diff.par_iter_mut())
            .enumerate()
            .with_min_len(2048)
            .for_each(|(i, (ej_dst, diff_dst))| {
                let (e, d) = ray_patterns_point_gaussian(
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
                    gate_degradation_by_length,
                );
                *ej_dst = e;
                *diff_dst = d;
            });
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

/// Evaluate ejecta-thickness ray intensity values with explicit [`RayParams`].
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

/// Resolve the clockwise ray-pattern rotation in `[0, 2π)` (radians) that aligns the dominant ray
/// peak at `r_target` with `target_bearing_rad`.
pub fn resolve_ray_rotation_rad(
    r_target: f64,
    target_bearing_rad: f64,
    crater_diameter: f64,
    seed: u64,
    fe: f64,
    ray: &RayParams,
) -> crate::Result<f64> {
    if !(fe.is_finite() && fe > 1.0) {
        return Err(CratermakerError::InvalidInput(
            "fe must be finite and greater than 1.0".into(),
        ));
    }
    ray.validate()?;

    const N_COARSE: usize = 3600;
    const N_FINE: usize = 201;

    if ray.model == RayModel::Huang17 {
        let (phi0, m_spike, n2_spike, flower_extent) = huang17_seed_params(seed, fe);
        let mut best_phi = 0.0_f64;
        let mut best_rp = f64::NEG_INFINITY;
        for i in 0..N_COARSE {
            let phi = TAU * (i as f64) / (N_COARSE as f64);
            let rp = huang17_contour_radius(phi, phi0, m_spike, n2_spike, flower_extent);
            if rp > best_rp {
                best_rp = rp;
                best_phi = phi;
            }
        }
        let mut fine_best_phi = best_phi;
        let mut fine_best_rp = best_rp;
        for i in 0..N_FINE {
            let offset = -0.002 + 0.004 * (i as f64) / ((N_FINE - 1) as f64);
            let phi = (best_phi + offset).rem_euclid(TAU);
            let rp = huang17_contour_radius(phi, phi0, m_spike, n2_spike, flower_extent);
            if rp > fine_best_rp {
                fine_best_rp = rp;
                fine_best_phi = phi;
            }
        }
        return Ok((target_bearing_rad - fine_best_phi).rem_euclid(TAU));
    }

    let radius = 0.5 * crater_diameter;
    let r_eval = r_target.clamp(2.5 * radius, (0.95 * fe * radius).max(2.5 * radius));
    let coarse_phi = Array1::from_iter((0..N_COARSE).map(|i| TAU * (i as f64) / (N_COARSE as f64)));
    let coarse_r = Array1::from_elem(N_COARSE, r_eval);
    let coarse_int = ray_intensity_with_params(
        coarse_r.view(),
        coarse_phi.view(),
        crater_diameter,
        seed,
        fe,
        ray,
    )?;
    let mut best_idx = 0usize;
    let mut best_val = f64::NEG_INFINITY;
    for (i, &v) in coarse_int.iter().enumerate() {
        if v > best_val {
            best_val = v;
            best_idx = i;
        }
    }
    let phi0 = coarse_phi[best_idx];

    let fine_phi = Array1::from_iter((0..N_FINE).map(|i| {
        let offset = -0.002 + 0.004 * (i as f64) / ((N_FINE - 1) as f64);
        (phi0 + offset).rem_euclid(TAU)
    }));
    let fine_r = Array1::from_elem(N_FINE, r_eval);
    let fine_int = ray_intensity_with_params(
        fine_r.view(),
        fine_phi.view(),
        crater_diameter,
        seed,
        fe,
        ray,
    )?;
    let mut fine_best_idx = 0usize;
    let mut fine_best_val = f64::NEG_INFINITY;
    for (i, &v) in fine_int.iter().enumerate() {
        if v > fine_best_val {
            fine_best_val = v;
            fine_best_idx = i;
        }
    }
    let phi_peak = fine_phi[fine_best_idx];
    Ok((target_bearing_rad - phi_peak).rem_euclid(TAU))
}
