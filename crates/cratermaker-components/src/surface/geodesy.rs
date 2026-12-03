//! Spherical geodesic distances, bearings, projections, and coordinate utilities.

use crate::surface::LocalSurfaceView;
use crate::{ArrayResult, ArrayResult2D};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Constructs the edge-other distances for a surface mesh
///
/// This will compute the haversine distance between the coordinates of the two components (faces, nodes, etc) that are associated with each edge.
///
/// # Arguments
/// * `edge_connectivity` - Indices of the elements associated each edge. (2D array of shape n_edge x 2).
/// * `lon1`, `lat1` - Coordinates of the reference point in radians.
///
/// # Returns
/// A 1D NumPy array of edge-other distances in meters, one for each edge.
pub fn compute_edge_distances(
    edge_connectivity: ArrayView2<'_, i64>,
    lon: ArrayView1<'_, f64>,
    lat: ArrayView1<'_, f64>,
    radius: f64,
) -> ArrayResult {
    let n_edge = edge_connectivity.nrows();
    let edge_distances_vec: Vec<f64> = (0..n_edge)
        .into_par_iter()
        .map(|e| {
            let other = edge_connectivity.row(e);
            let o1 = other[0];
            let o2 = other[1];
            if o1 < 0 || o2 < 0 {
                0.0
            } else {
                let o1u = o1 as usize;
                let o2u = o2 as usize;
                compute_one_distance(lon[o1u], lat[o1u], lon[o2u], lat[o2u], radius)
            }
        })
        .collect();
    Ok(Array1::from_vec(edge_distances_vec))
}

/// Computes the Haversine distance between a single point and an array of points on a sphere given their longitude and latitude in radians.
///
/// # Arguments
/// * `lon1`, `lat1` - Coordinates of the first point in radians.
/// * `lon2`, `lat2` - Array of coordinates of the second point in radians.
/// * `radius` - Radius of the sphere in meters.
///
/// # Returns
/// Distance in meters between the pairs of points along the surface of the sphere.
pub fn compute_distances(
    lon1: f64,
    lat1: f64,
    lon2: ArrayView1<'_, f64>,
    lat2: ArrayView1<'_, f64>,
    radius: f64,
) -> ArrayResult {
    let n = lon2.len();

    let result_vec: Vec<f64> = (0..n)
        .into_par_iter()
        .map(|i| {
            let lon2_i = lon2[i];
            let lat2_i = lat2[i];
            compute_one_distance(lon1, lat1, lon2_i, lat2_i, radius)
        })
        .collect();

    Ok(Array1::from_vec(result_vec))
}

/// Computes the (lon, lat) coordinates of a point on a sphere given a distance and bearing.
///
/// # Arguments
/// * `lon1`, `lat` - Coordinates of the origin point in radians
/// * `distance` - Distance from origin in meters.
/// * `bearing` - Initial bearing from the origin in radians.
/// * `radius` - Radius of the sphere in meters
///
/// # Returns
///
/// The (lon, lat) coordinates in radians.
#[inline]
fn compute_one_location_from_distance_bearing(
    lon1: f64,
    lat1: f64,
    distance: f64,
    bearing: f64,
    radius: f64,
) -> (f64, f64) {
    let lat2 = (lat1.sin() * (distance / radius).cos()
        + lat1.cos() * (distance / radius).sin() * bearing.cos())
    .asin();
    let lon2 = lon1
        + (bearing.sin() * (distance / radius).sin() * lat1.cos())
            .atan2((distance / radius).cos() - lat1.sin() * lat2.sin());
    (lon2, lat2)
}

pub fn compute_location_from_distance_bearing(
    lon1: f64,
    lat1: f64,
    distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    radius: f64,
) -> ArrayResult2D {
    let n = distances.len();
    let mut result = Array2::<f64>::zeros((n, 2));
    for i in 0..n {
        let (lon2, lat2) = compute_one_location_from_distance_bearing(
            lon1,
            lat1,
            distances[i],
            bearings[i],
            radius,
        );
        result[[i, 0]] = positive_mod(lon2 + PI, TAU) - PI;
        result[[i, 1]] = positive_mod(lat2 + PI, TAU) - PI;
    }
    Ok(result)
}

/// Computes the Haversine distance between two points on a sphere given their longitude and latitude in radians.
///
/// # Arguments
/// * `lon1`, `lat1` - Coordinates of the first point in radians.
/// * `lon2`, `lat2` - Coordinates of the second point in radians.
/// * `radius` - Radius of the sphere in meters.
///
/// # Returns
///
/// Distance in meters between the two points along the surface of the sphere.
#[inline]
fn compute_one_distance(lon1: f64, lat1: f64, lon2: f64, lat2: f64, radius: f64) -> f64 {
    // Make sure to deal with edge cases near the dateline
    let dlon = positive_mod(lon2 - lon1 + PI, TAU) - PI;
    let dlat = lat2 - lat1;
    let a = (dlat / 2.0).sin().powi(2) + lat1.cos() * lat2.cos() * (dlon / 2.0).sin().powi(2);
    let c = 2.0 * a.sqrt().asin();
    radius * c
}

/// Degrees to radians, computed exactly as NumPy's `np.radians` does (`x * (π / 180)`), so results are bit-identical.
#[inline(always)]
fn deg_to_rad(x: f64) -> f64 {
    x * (PI / 180.0)
}

/// Radians to degrees, computed exactly as NumPy's `np.degrees` does (`x * (180 / π)`), so results are bit-identical.
#[inline(always)]
fn rad_to_deg(x: f64) -> f64 {
    x * (180.0 / PI)
}

/// Minimum number of points per rayon task for the distance/bearing calculations, so small regions are not dominated by
/// fork/join overhead. This only affects scheduling, not results.
const DISTANCE_MIN_PAR_LEN: usize = 4096;

/// Computes great-circle distances and/or initial bearings from origin points to a subset of points given in degrees.
///
/// The points are `(lon[i], lat[i])` for each `i` in `indices` (or every point if `indices` is `None`). The distance to each
/// point is computed from `distance_origin`, and the bearing from `bearing_origin`; either output is skipped if its origin is
/// `None`. Each value is identical to what `compute_distances` and `compute_bearings` return for the same points after
/// converting their coordinates to radians with NumPy, and the bearings are converted back to degrees in the same way.
///
/// # Arguments
///
/// * `lon`, `lat` - Longitude and latitude of all points, in degrees.
/// * `indices` - Indices of the points to use, or `None` for all of them.
/// * `distance_origin` - `(lon, lat)` in degrees of the point to measure distances from, or `None` to skip distances.
/// * `bearing_origin` - `(lon, lat)` in degrees of the point to measure bearings from, or `None` to skip bearings.
/// * `radius` - Radius of the sphere in meters.
/// * `with_projection` - If true, also return the projected coordinates `x = distance * sin(bearing)` and
///   `y = distance * cos(bearing)` (an azimuthal equidistant projection about the origin). Requires both origins.
///
/// # Returns
///
/// * `(distances in meters, bearings in degrees in [0, 360), projected x in meters, projected y in meters)`, each `None` if it
///   was not requested.
#[allow(clippy::type_complexity)]
pub fn compute_distances_and_bearings(
    lon: ArrayView1<'_, f64>,
    lat: ArrayView1<'_, f64>,
    indices: Option<ArrayView1<'_, i64>>,
    distance_origin: Option<(f64, f64)>,
    bearing_origin: Option<(f64, f64)>,
    radius: f64,
    with_projection: bool,
) -> Result<(Option<Array1<f64>>, Option<Array1<f64>>, Option<Array1<f64>>, Option<Array1<f64>>), String> {
    if with_projection && (distance_origin.is_none() || bearing_origin.is_none()) {
        return Err("with_projection requires both a distance origin and a bearing origin".to_string());
    }
    if lon.len() != lat.len() {
        return Err(format!("lon and lat have different lengths ({} and {})", lon.len(), lat.len()));
    }
    let n_total = lon.len();
    let idx: Option<Vec<usize>> = match indices {
        Some(ind) => Some(
            ind.iter()
                .map(|&i| {
                    if i >= 0 && (i as usize) < n_total {
                        Ok(i as usize)
                    } else {
                        Err(format!("index {i} is out of range [0, {n_total})"))
                    }
                })
                .collect::<Result<_, _>>()?,
        ),
        None => None,
    };
    let n = idx.as_ref().map_or(n_total, |v| v.len());
    let point = |k: usize| -> (f64, f64) {
        let i = idx.as_ref().map_or(k, |v| v[k]);
        (deg_to_rad(lon[i]), deg_to_rad(lat[i]))
    };
    // Per-origin constants (cos and sin of the origin latitude) are computed once, and per-point terms (cos and sin of the
    // point latitude, and the longitude difference when both outputs share an origin longitude) are shared between the distance
    // and bearing calculations. The formulas are the same as compute_one_distance and compute_one_bearing, but the results can
    // differ from those functions in the last bits because the compiler is free to evaluate the shared sin/cos differently.
    let origin = |(lo, la): (f64, f64)| {
        let (lon1, lat1) = (deg_to_rad(lo), deg_to_rad(la));
        let (sin_lat1, cos_lat1) = lat1.sin_cos();
        (lon1, lat1, cos_lat1, sin_lat1)
    };
    let d_origin = distance_origin.map(origin);
    let b_origin = bearing_origin.map(origin);
    let shared_dlon = matches!((d_origin, b_origin), (Some(d), Some(b)) if d.0.to_bits() == b.0.to_bits());

    let values: Vec<[f64; 4]> = (0..n)
        .into_par_iter()
        .with_min_len(DISTANCE_MIN_PAR_LEN)
        .map(|k| {
            let (lon2, lat2) = point(k);
            let (sin_lat2, cos_lat2) = lat2.sin_cos();
            let mut dlon_d = f64::NAN;
            let distance = match d_origin {
                Some((lon1, lat1, cos_lat1, _)) => {
                    // Haversine distance, as in compute_one_distance
                    dlon_d = positive_mod(lon2 - lon1 + PI, TAU) - PI;
                    let dlat = lat2 - lat1;
                    let a = (dlat / 2.0).sin().powi(2) + cos_lat1 * cos_lat2 * (dlon_d / 2.0).sin().powi(2);
                    radius * (2.0 * a.sqrt().asin())
                }
                None => f64::NAN,
            };
            let bearing_rad = match b_origin {
                Some((lon1, _, cos_lat1, sin_lat1)) => {
                    // Initial bearing, as in compute_one_bearing, normalized to [0, 2π)
                    let dlon = if shared_dlon { dlon_d } else { positive_mod(lon2 - lon1 + PI, TAU) - PI };
                    let (sin_dlon, cos_dlon) = dlon.sin_cos();
                    let x = sin_dlon * cos_lat2;
                    let y = cos_lat1 * sin_lat2 - sin_lat1 * cos_lat2 * cos_dlon;
                    positive_mod(x.atan2(y), TAU)
                }
                None => f64::NAN,
            };
            let (proj_x, proj_y) = if with_projection {
                let (sin_b, cos_b) = bearing_rad.sin_cos();
                (distance * sin_b, distance * cos_b)
            } else {
                (f64::NAN, f64::NAN)
            };
            [distance, rad_to_deg(bearing_rad), proj_x, proj_y]
        })
        .collect();

    let column = |j: usize| Array1::from_iter(values.iter().map(|v| v[j]));
    Ok((
        distance_origin.map(|_| column(0)),
        bearing_origin.map(|_| column(1)),
        with_projection.then(|| column(2)),
        with_projection.then(|| column(3)),
    ))
}

/// Computes the initial bearing (forward azimuth) from a fixed point to each of a set of destination points.
///
/// The bearing is calculated on a spherical surface using great-circle paths and returned in radians,
/// normalized to the range [0, 2π).
///
/// # Arguments
///
/// * `lon1` - Longitude of the reference point, in radians.
/// * `lat1` - Latitude of the reference point, in radians.
/// * `lon2` - Longitudes of destination points, in radians.
/// * `lat2` - Latitudes of destination points, in radians.
///
/// # Returns
///
/// * A NumPy array of initial bearing angles (degrees), one for each (lon2, lat2) pair.
pub fn compute_bearings(
    lon1: f64,
    lat1: f64,
    lon2: ArrayView1<'_, f64>,
    lat2: ArrayView1<'_, f64>,
) -> ArrayResult {
    let n = lon2.len();
    let result_vec: Vec<f64> = (0..n)
        .into_par_iter()
        .map(|i| {
            let lon2_i = lon2[i];
            let lat2_i = lat2[i];
            let initial_bearing = compute_one_bearing(lon1, lat1, lon2_i, lat2_i);
            // Normalize bearing to 0 to 2*PI radians
            positive_mod(initial_bearing, TAU)
        })
        .collect();
    Ok(Array1::from_vec(result_vec))
}

/// Computes the initial bearing (forward azimuth) from point 1 to point 2 on a sphere in radians.
#[inline]
pub(crate) fn compute_one_bearing(lon1: f64, lat1: f64, lon2: f64, lat2: f64) -> f64 {
    let dlon = positive_mod(lon2 - lon1 + PI, TAU) - PI;
    let x = dlon.sin() * lat2.cos();
    let y = lat1.cos() * lat2.sin() - lat1.sin() * lat2.cos() * dlon.cos();
    x.atan2(y)
}

/// Computes the positive modulus of `x` with respect to `m`.
/// Ensures the result is always in the range `[0, m)`.
#[inline]
fn positive_mod(x: f64, m: f64) -> f64 {
    ((x % m) + m) % m
}

/// Computes a conservative explicit timestep for stability using per-face aggregated flux contributions.
///
/// This method loops over all edges and accumulates inverse dt estimates for each face.
/// The final dt is the minimum over all faces of the reciprocal flux sum.
///
/// # Arguments
/// * `face_kappa` - Topographic diffusivity (1D array of length n_face)
/// * `region` - A LocalSurfaceView object representing the local mesh region.
///
/// # Returns
/// A single f64 value giving the maximum stable timestep for the diffusion operation.
///
pub(crate) fn compute_dt_max(face_kappa: ArrayView1<'_, f64>, region: &LocalSurfaceView<'_>) -> f64 {
    let mut inverse_dt_sum = Array1::<f64>::zeros(region.n_face);

    for (e, faces) in region.edge_face_connectivity.outer_iter().enumerate() {
        let distance = region.edge_face_distance[e];
        if distance <= 0.0 {
            continue;
        }

        let (f1, f2) = match extract_edge_faces(faces, e, region.n_face, "compute_dt_max") {
            Some(pair) => pair,
            None => continue,
        };

        let k1 = face_kappa[f1];
        let k2 = face_kappa[f2];
        let k_avg = 0.5 * (k1 + k2);
        let length = region.edge_length[e];
        if k_avg > 0.0 {
            let contrib_f1 = 2.0 * k_avg * length / (distance * region.face_area[f1]);
            let contrib_f2 = 2.0 * k_avg * length / (distance * region.face_area[f2]);
            inverse_dt_sum[f1] += contrib_f1;
            inverse_dt_sum[f2] += contrib_f2;
        }
    }

    inverse_dt_sum
        .iter()
        .filter(|&&x| x > 0.0)
        .map(|&x| 1.0 / x)
        .fold(f64::INFINITY, f64::min)
}

/// Safely extract a pair of face indices (f1, f2) from an edge-face row.
///
/// Returns `Some((f1, f2))` if:
/// - the row is contiguous,
/// - it has exactly two entries,
/// - both are within `[0, n_face)`.
/// Otherwise logs a message with `context` and returns `None`.
pub(crate) fn extract_edge_faces(
    row: ArrayView1<'_, i64>,
    edge_id: usize,
    n_face: usize,
    context: &str,
) -> Option<(usize, usize)> {
    let slice = match row.as_slice() {
        Some(s) => s,
        None => {
            eprintln!(
                "{}: non-contiguous edge_face row at edge {}, skipping",
                context, edge_id
            );
            return None;
        }
    };

    let [f1_raw, f2_raw] = match <[i64; 2]>::try_from(slice) {
        Ok(pair) => pair,
        Err(_) => {
            eprintln!(
                "{}: invalid face pair at edge {}, slice = {:?}",
                context, edge_id, slice
            );
            return None;
        }
    };

    // Negative entries are standard UXarray fill values (boundary/one-sided edges); skip silently.
    if f1_raw < 0 || f2_raw < 0 {
        return None;
    }

    let f1 = f1_raw as usize;
    let f2 = f2_raw as usize;
    if f1 >= n_face || f2 >= n_face {
        eprintln!(
            "{}: face index out of range at edge {}, f1={}, f2={}, n_face={}",
            context, edge_id, f1, f2, n_face
        );
        return None;
    }

    Some((f1, f2))
}

// This function takes arrays of x, y, z coordinates and a target radius, and returns new arrays where each point is projected radially to the specified radius from the origin.
//
// # Arguments
// * `x`, `y`, `z` - 1D arrays of the same length giving 3D positions.
// * `radius` - The target radius to project points onto.
//
// # Returns
// A tuple of three 1D NumPy arrays (x_out, y_out, z_out) where each point has been scaled to lie on the sphere of the given radius.
pub fn reset_radial_distances(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    z: ArrayView1<'_, f64>,
    r: ArrayView1<'_, f64>,
) -> Result<(Array1<f64>, Array1<f64>, Array1<f64>), String> {
    let n = x.len();
    if y.len() != n || z.len() != n || r.len() != n {
        return Err("Input arrays must have the same length".to_string());
    }

    let mut x_out = Array1::<f64>::zeros(n);
    let mut y_out = Array1::<f64>::zeros(n);
    let mut z_out = Array1::<f64>::zeros(n);
    for i in 0..n {
        let (xh, yh, zh, rh) = (x[i], y[i], z[i], r[i]);
        let mag = (xh * xh + yh * yh + zh * zh).sqrt();
        if mag > 0.0 {
            x_out[i] = rh * xh / mag;
            y_out[i] = rh * yh / mag;
            z_out[i] = rh * zh / mag;
        }
    }

    Ok((x_out, y_out, z_out))
}

