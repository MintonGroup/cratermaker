//! Minton et al. (2019) / Riedel et al. (2020) degradation state and subpixel Gauss-Legendre quadrature.

use super::params::DegradationParams;
use crate::morphology::morphometry::{GL8_NODES, GL8_WEIGHTS};
use ndarray::prelude::*;
use std::f64::consts::PI;

/// Computes the degradation function, which defines the topographic degradation that each crater contributes to the surface.
///
/// This combines the mare-scale model of Minton et al. (2019) for small craters with the highlands-scale model of
/// Riedel et al. (2020) for large craters, joined by a smoothly broken power law at a breakpoint radius of 500 m.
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

/// Evaluate the per-crater diffusive degradation state `K_d` (`m^2`) using explicit [`DegradationParams`].
pub fn degradation_function_with_params(diameter: f64, params: &DegradationParams) -> f64 {
    let kd1 = params.breakpoint_coefficient();
    params.smooth_broken(diameter / 2.0, kd1)
}

/// Vectorized form of [`degradation_function`] over an array of diameters.
pub fn degradation_function_array(diameter: ArrayView1<'_, f64>, fe: f64) -> Array1<f64> {
    degradation_function_array_with_params(diameter, &DegradationParams::with_fe(fe))
}

/// Vectorized form of [`degradation_function_with_params`] over an array of diameters.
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

/// Build subpixel degradation Gauss-Legendre abscissas and kernel weights with explicit [`DegradationParams`].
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
            if let Ok(u) = usize::try_from(idx)
                && u < n_face
            {
                kdiff[u] += val;
            }
        }
    }
    kdiff
}
