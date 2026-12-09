//! Robust least-squares reference plane fitting for local crater regions.

use crate::ArrayResult;
use ndarray::prelude::*;

/// Tukey biweight tuning constant of the robust reference plane fit, in robust standard deviations of the residuals.
const REFERENCE_BIWEIGHT_C: f64 = 4.685;
/// Largest number of reweighting iterations of the robust reference plane fit.
const REFERENCE_ITERATIONS: usize = 20;

/// The plane `z = a*x + b*y + c` through the points (weighted), fitted on coordinates centered on their weighted mean (which
/// keeps the 2x2 normal equations well conditioned although the projected coordinates can be many orders of magnitude larger
/// than the elevations). Returns None if the weights sum to zero.
fn weighted_plane(x: &[f64], y: &[f64], z: &[f64], w: &[f64]) -> Option<(f64, f64, f64)> {
    let (mut sw, mut xm, mut ym, mut zm) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..z.len() {
        sw += w[i];
        xm += w[i] * x[i];
        ym += w[i] * y[i];
        zm += w[i] * z[i];
    }
    if sw <= 0.0 {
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
    let (a, b) = solve_plane_slopes(sxx, sxy, syy, sxz, syz);
    Some((a, b, zm - a * xm - b * ym))
}

/// Median of a slice (reordered in place) in linear time via `select_nth_unstable_by`.
pub(crate) fn median_in_place(v: &mut [f64]) -> f64 {
    let n = v.len();
    let mid = n / 2;
    let (_, &mut upper, _) = v.select_nth_unstable_by(mid, |a, b| a.total_cmp(b));
    if n % 2 == 1 {
        upper
    } else {
        let lower = v[..mid].iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        0.5 * (lower + upper)
    }
}

/// Robustly fits `z = a*x + b*y + c` to pre-filtered coordinate slices `(xs, ys, zs)` using Tukey's biweight,
/// scaling slope convergence by `scale_radius`. Returns `None` if fewer than 5 points are given.
pub(crate) fn fit_reference_plane_slices(
    xs: &[f64],
    ys: &[f64],
    zs: &[f64],
    scale_radius: f64,
) -> Option<(f64, f64, f64)> {
    if zs.len() < 5 || xs.len() != zs.len() || ys.len() != zs.len() {
        return None;
    }
    let mut w = vec![1.0; zs.len()];
    let mut plane = weighted_plane(xs, ys, zs, &w)?;
    let mut res = vec![0.0; zs.len()];
    let mut work = vec![0.0; zs.len()];
    for _ in 0..REFERENCE_ITERATIONS {
        let (a, b, c) = plane;
        for i in 0..zs.len() {
            res[i] = zs[i] - (a * xs[i] + b * ys[i] + c);
        }
        work.copy_from_slice(&res);
        let med = median_in_place(&mut work);
        for (wv, r) in work.iter_mut().zip(&res) {
            *wv = (r - med).abs();
        }
        let s = 1.4826 * median_in_place(&mut work);
        if s.is_nan() || s <= 0.0 {
            break;
        }
        // Residuals are measured from their median: the plane being refined may still be offset by the points it is
        // learning to ignore, so the bulk of the surface need not lie at zero residual
        let cut = REFERENCE_BIWEIGHT_C * s;
        for i in 0..zs.len() {
            let u = (res[i] - med) / cut;
            w[i] = if u.abs() < 1.0 {
                (1.0 - u * u).powi(2)
            } else {
                0.0
            };
        }
        let Some(new) = weighted_plane(xs, ys, zs, &w) else {
            break;
        };
        // Converged when the plane moves by less than 1e-6 of the scatter anywhere within the radius
        let change =
            (new.0 - a).abs() * scale_radius + (new.1 - b).abs() * scale_radius + (new.2 - c).abs();
        plane = new;
        if change <= 1e-6 * s {
            break;
        }
    }
    Some(plane)
}

/// Fits the reference plane `z = a*x + b*y + c` to the points within `reference_radius`, robustly.
///
/// The plane is fitted by iteratively reweighted least squares with Tukey's biweight: starting from the least-squares plane,
/// each point is weighted by (1 - (r / (C s))^2)^2 for |r| < C s and 0 beyond, where r is its residual from the median
/// residual, s the robust standard deviation of the residuals (1.4826 times their median absolute deviation) and
/// C = `REFERENCE_BIWEIGHT_C`, until the plane no longer changes. The plane so follows the bulk of the surface, and rims, ridges and cavities that stand well above or below
/// it (as the rim and cavity of an older crater the new crater overlaps) do not drag it up or down. On a surface the plane fits
/// exactly (e.g. a level surface), it is the least-squares plane.
///
/// Returns None if fewer than 5 points lie within the radius.
pub fn fit_reference_plane(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    elevation: ArrayView1<'_, f64>,
    distance: ArrayView1<'_, f64>,
    reference_radius: f64,
) -> Option<(f64, f64, f64)> {
    let idx: Vec<usize> = (0..elevation.len())
        .filter(|&i| distance[i] <= reference_radius)
        .collect();
    if idx.len() < 5 {
        return None;
    }
    let xs: Vec<f64> = idx.iter().map(|&i| x[i]).collect();
    let ys: Vec<f64> = idx.iter().map(|&i| y[i]).collect();
    let zs: Vec<f64> = idx.iter().map(|&i| elevation[i]).collect();
    fit_reference_plane_slices(&xs, &ys, &zs, reference_radius)
}

/// Computes the elevation of the reference plane fitted to the points within a reference radius of a region's center.
///
/// The plane is fitted robustly (see [`fit_reference_plane`]) to the points whose radial distance is at most
/// `reference_radius`, using coordinates projected onto the local tangent plane. Points inside the radius are replaced by the
/// plane's elevation; points outside it keep their original elevation. If fewer than 5 points lie within the radius, the
/// original elevations are returned unchanged.
///
/// # Arguments
///
/// * `x` - 1D array of projected x coordinates (meters).
/// * `y` - 1D array of projected y coordinates (meters).
/// * `elevation` - 1D array of elevations (meters).
/// * `distance` - 1D array of radial distances from the region center (meters).
/// * `reference_radius` - Radius of the region used to fit the reference plane (meters).
///
/// # Returns
///
/// A 1D array of reference elevations, one per input point.
///
/// # Errors
///
/// Returns an error if the input arrays have mismatched lengths.
pub fn reference_surface(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    elevation: ArrayView1<'_, f64>,
    distance: ArrayView1<'_, f64>,
    reference_radius: f64,
) -> ArrayResult {
    let n = elevation.len();
    if x.len() != n || y.len() != n || distance.len() != n {
        return Err(crate::CratermakerError::DimensionMismatch(
            "x, y, elevation, and distance must all have the same length".to_string(),
        ));
    }
    let Some((a, b, c)) = fit_reference_plane(x, y, elevation, distance, reference_radius) else {
        return Ok(elevation.to_owned());
    };
    Ok(Array1::from_shape_fn(n, |i| {
        if distance[i] <= reference_radius {
            a * x[i] + b * y[i] + c
        } else {
            elevation[i]
        }
    }))
}

/// Solves the centered 2x2 normal equations `[[sxx, sxy], [sxy, syy]] [a, b] = [sxz, syz]` for the plane slopes.
///
/// When the system is singular (all fitted points collinear or coincident), returns the minimum-norm solution, matching the
/// behavior of a least-squares solver.
fn solve_plane_slopes(sxx: f64, sxy: f64, syy: f64, sxz: f64, syz: f64) -> (f64, f64) {
    let trace = sxx + syy;
    if trace <= 0.0 {
        return (0.0, 0.0);
    }
    let det = sxx * syy - sxy * sxy;
    if det > 1e-12 * trace * trace {
        return ((sxz * syy - syz * sxy) / det, (syz * sxx - sxz * sxy) / det);
    }
    // Rank-1: the matrix is trace * v v^T for the unit vector v along the points' line, and the minimum-norm solution is
    // (v . rhs) / trace * v.
    let (vx, vy) = if sxx >= syy { (sxx, sxy) } else { (sxy, syy) };
    let norm = (vx * vx + vy * vy).sqrt();
    let (vx, vy) = (vx / norm, vy / norm);
    let s = (vx * sxz + vy * syz) / trace;
    (s * vx, s * vy)
}

#[cfg(test)]
mod reference_surface_tests {
    use super::*;

    #[test]
    fn recovers_exact_plane_and_leaves_outside_points() {
        let n = 50;
        let x = Array1::from_shape_fn(n, |i| 1.0e5 * ((i as f64) * 0.37).cos());
        let y = Array1::from_shape_fn(n, |i| 1.0e5 * ((i as f64) * 0.61).sin());
        let d = Array1::from_shape_fn(n, |i| (x[i] * x[i] + y[i] * y[i]).sqrt());
        let z = Array1::from_shape_fn(n, |i| 1.0e-3 * x[i] - 2.0e-3 * y[i] + 1234.5);
        let r = 8.0e4;
        let out = reference_surface(x.view(), y.view(), z.view(), d.view(), r).unwrap();
        for i in 0..n {
            if d[i] > r {
                assert_eq!(out[i], z[i]);
            } else {
                assert!((out[i] - z[i]).abs() < 1e-6);
            }
        }
    }

    #[test]
    fn robust_plane_ignores_raised_outliers() {
        // A sloping plane with small noise, and a fifth of the points on a 1 km high ridge (e.g. the rim of an older crater)
        let n = 2000;
        let x = Array1::from_shape_fn(n, |i| 1.0e4 * (((i * 7919) % 2000) as f64 / 1000.0 - 1.0));
        let y = Array1::from_shape_fn(n, |i| 1.0e4 * (((i * 104729) % 2003) as f64 / 1001.5 - 1.0));
        let d = Array1::from_shape_fn(n, |i| (x[i] * x[i] + y[i] * y[i]).sqrt());
        let z = Array1::from_shape_fn(n, |i| {
            let noise = 5.0 * ((i as f64) * 1.7).sin();
            let ridge = if i % 5 == 0 { 1000.0 } else { 0.0 };
            0.02 * x[i] - 0.01 * y[i] + 100.0 + noise + ridge
        });
        let (a, b, c) = fit_reference_plane(x.view(), y.view(), z.view(), d.view(), 2.0e4).unwrap();
        assert!((a - 0.02).abs() < 1e-3, "a = {a}");
        assert!((b + 0.01).abs() < 1e-3, "b = {b}");
        assert!((c - 100.0).abs() < 5.0, "c = {c}");
    }

    #[test]
    fn too_few_points_returns_input() {
        let x = Array1::from(vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
        let d = x.clone();
        let z = Array1::from(vec![1.0, 2.0, 0.0, 5.0, 3.0, 9.0]);
        let out = reference_surface(x.view(), x.view(), z.view(), d.view(), 3.0).unwrap();
        assert_eq!(out, z);
    }

    #[test]
    fn collinear_points_give_min_norm_slopes() {
        // Points on the line y = x: only the slope along the line is determined
        let x = Array1::from(vec![0.0, 1.0, 2.0, 3.0, 4.0, 5.0]);
        let z = Array1::from_shape_fn(6, |i| 2.0 * x[i]);
        let d = Array1::zeros(6);
        let out = reference_surface(x.view(), x.view(), z.view(), d.view(), 1.0).unwrap();
        for i in 0..6 {
            assert!((out[i] - z[i]).abs() < 1e-12);
        }
    }
}
