//! Overlaid CTEM ray-system intensity and target-alignment solver.

use super::params::RayParams;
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
#[allow(clippy::too_many_arguments)]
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
    // Minimum ray length L1 (CTEM ejecta_emplace.f90:144), clamped >= rmin for small craters.
    let l1 = (5.32 * r_km.powf(0.27)).max(rmin);
    let rray = fe.max(l1 * 1.5);
    let log_rray_over_l1 = (rray / l1).ln();

    let mut rng = ChaCha8Rng::seed_from_u64(seed);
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
    let n = radial_distances.len();
    let mut ej = vec![0.0_f64; n];
    let mut diff = vec![0.0_f64; n];
    if n < 2048 || (rayon::current_thread_index().is_some() && n < 16_384) {
        for i in 0..n {
            let (e, d) = ray_patterns_point(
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
            );
            ej[i] = e;
            diff[i] = d;
        }
    } else {
        ej.par_iter_mut()
            .zip(diff.par_iter_mut())
            .enumerate()
            .with_min_len(2048)
            .for_each(|(i, (ej_dst, diff_dst))| {
                let (e, d) = ray_patterns_point(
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
    let radius = 0.5 * crater_diameter;
    let r_eval = r_target.clamp(2.5 * radius, (0.95 * fe * radius).max(2.5 * radius));
    const N_COARSE: usize = 3600;
    let coarse_phi = Array1::from_iter(
        (0..N_COARSE).map(|i| std::f64::consts::TAU * (i as f64) / (N_COARSE as f64)),
    );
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

    const N_FINE: usize = 201;
    let fine_phi = Array1::from_iter((0..N_FINE).map(|i| {
        let offset = -0.002 + 0.004 * (i as f64) / ((N_FINE - 1) as f64);
        (phi0 + offset).rem_euclid(std::f64::consts::TAU)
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
    Ok((target_bearing_rad - phi_peak).rem_euclid(std::f64::consts::TAU))
}
