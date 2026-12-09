//! Spherical geodesic distances, bearings, projections, and coordinate utilities.

use crate::surface::LocalSurfaceView;
use crate::{ArrayResult, ArrayResult2D, CratermakerError, Result};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};

/// Constructs the edge-element distances for a surface mesh.
///
/// Computes the haversine distance between the coordinates of the two elements (faces, nodes, etc.)
/// associated with each edge.
///
/// # Arguments
/// * `edge_connectivity` - Indices of the elements associated with each edge, shape `(n_edge, 2)`.
/// * `lon`, `lat` - Element coordinates in radians.
/// * `radius` - Sphere radius in meters.
///
/// # Returns
/// A 1D array of edge-element distances in meters, one per edge.
pub fn compute_edge_distances(
    edge_connectivity: ArrayView2<'_, i64>,
    lon: ArrayView1<'_, f64>,
    lat: ArrayView1<'_, f64>,
    radius: f64,
) -> ArrayResult {
    if lon.len() != lat.len() {
        return Err(CratermakerError::DimensionMismatch(format!(
            "lon and lat have different lengths ({} and {})",
            lon.len(),
            lat.len()
        )));
    }
    if edge_connectivity.ncols() < 2 {
        return Err(CratermakerError::DimensionMismatch(
            "edge_connectivity must have at least 2 columns".into(),
        ));
    }
    let n_elem = lon.len();
    let n_edge = edge_connectivity.nrows();
    let edge_distances_vec: Vec<f64> = (0..n_edge)
        .into_par_iter()
        .with_min_len(512)
        .map(|e| {
            let other = edge_connectivity.row(e);
            let o1 = other[0];
            let o2 = other[1];
            if o1 < 0 || o2 < 0 {
                0.0
            } else {
                let o1u = o1 as usize;
                let o2u = o2 as usize;
                if o1u < n_elem && o2u < n_elem {
                    compute_one_distance(lon[o1u], lat[o1u], lon[o2u], lat[o2u], radius)
                } else {
                    0.0
                }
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
    if lon2.len() != lat2.len() {
        return Err(CratermakerError::DimensionMismatch(format!(
            "lon2 and lat2 have different lengths ({} and {})",
            lon2.len(),
            lat2.len()
        )));
    }
    let n = lon2.len();

    let result_vec: Vec<f64> =
        if n < 2048 || (rayon::current_thread_index().is_some() && n < 16_384) {
            (0..n)
                .map(|i| compute_one_distance(lon1, lat1, lon2[i], lat2[i], radius))
                .collect()
        } else {
            (0..n)
                .into_par_iter()
                .with_min_len(2048)
                .map(|i| compute_one_distance(lon1, lat1, lon2[i], lat2[i], radius))
                .collect()
        };

    Ok(Array1::from_vec(result_vec))
}

/// Computes the (lon, lat) coordinates of a point on a sphere given a distance and bearing.
///
/// # Arguments
/// * `lon1`, `lat1` - Coordinates of the origin point in radians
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
    let ang = distance / radius;
    let (sin_ang, cos_ang) = ang.sin_cos();
    let (sin_lat1, cos_lat1) = lat1.sin_cos();
    let (sin_b, cos_b) = bearing.sin_cos();
    let sin_lat2 = (sin_lat1 * cos_ang + cos_lat1 * sin_ang * cos_b).clamp(-1.0, 1.0);
    let lat2 = sin_lat2.asin();
    let lon2 = lon1 + (sin_b * sin_ang * cos_lat1).atan2(cos_ang - sin_lat1 * sin_lat2);
    (lon2, lat2)
}

/// Computes `(lon, lat)` destination coordinates in radians from an origin `(lon1, lat1)` in radians,
/// great-circle `distances` in meters, and initial `bearings` in radians.
pub fn compute_location_from_distance_bearing(
    lon1: f64,
    lat1: f64,
    distances: ArrayView1<'_, f64>,
    bearings: ArrayView1<'_, f64>,
    radius: f64,
) -> ArrayResult2D {
    if distances.len() != bearings.len() {
        return Err(CratermakerError::DimensionMismatch(format!(
            "distances and bearings have different lengths ({} and {})",
            distances.len(),
            bearings.len()
        )));
    }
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
        result[[i, 1]] = lat2;
    }
    Ok(result)
}

/// Shoot `n` vertices of a geodesic crater-rim ellipse centered at `(lon_deg, lat_deg)` on a sphere of `radius_m`.
///
/// Matches `pyproj.Geod(a=radius_m, b=radius_m).fwd` with polar tangent-plane radius
/// `r(theta) = (a * b) / hypot(b * cos(theta), a * sin(theta))` and bearings `theta + orientation_deg % 360`.
pub fn geodesic_ellipse_lonlat(
    lon_deg: f64,
    lat_deg: f64,
    semimajor_m: f64,
    semiminor_m: f64,
    orientation_deg: f64,
    radius_m: f64,
    n: usize,
) -> (Vec<f64>, Vec<f64>) {
    if n == 0 {
        return (Vec::new(), Vec::new());
    }
    let lon1 = lon_deg.to_radians();
    let lat1 = lat_deg.to_radians();
    let phi_mod = orientation_deg.rem_euclid(360.0);
    let mut poly_lon = Vec::with_capacity(n);
    let mut poly_lat = Vec::with_capacity(n);
    let denom_n = if n > 1 { (n - 1) as f64 } else { 1.0 };

    for i in 0..n {
        let theta_deg = if n > 1 {
            360.0 * (i as f64) / denom_n
        } else {
            0.0
        };
        let (st, ct) = theta_deg.to_radians().sin_cos();
        let h = (semiminor_m * ct).hypot(semimajor_m * st);
        let r = if h > 0.0 {
            (semimajor_m * semiminor_m) / h
        } else {
            0.0
        };
        let bearing_rad = (theta_deg + phi_mod).to_radians();
        let (lon2, lat2) =
            compute_one_location_from_distance_bearing(lon1, lat1, r, bearing_rad, radius_m);
        let lon2_wrapped = positive_mod(lon2 + PI, TAU) - PI;
        poly_lon.push(lon2_wrapped.to_degrees());
        poly_lat.push(lat2.to_degrees());
    }
    (poly_lon, poly_lat)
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
pub(crate) fn compute_one_distance(lon1: f64, lat1: f64, lon2: f64, lat2: f64, radius: f64) -> f64 {
    // Make sure to deal with edge cases near the dateline and antipodes
    let dlon = positive_mod(lon2 - lon1 + PI, TAU) - PI;
    let dlat = lat2 - lat1;
    let a = (dlat / 2.0).sin().powi(2) + lat1.cos() * lat2.cos() * (dlon / 2.0).sin().powi(2);
    let c = 2.0 * a.clamp(0.0, 1.0).sqrt().asin();
    radius * c
}

/// Computes great-circle distance (m), initial bearing (radians in `[0, 2π)`), and azimuthal equidistant
/// coordinates `(x = dist * sin(bearing), y = dist * cos(bearing))` from a precomputed origin `(lon1_rad, lat1_rad)`
/// to a target `(lon2_deg, lat2_deg)` on a sphere of `surface_radius`.
#[inline]
pub fn point_distance_bearing_proj(
    lon1: f64,
    lat1: f64,
    sin_lat1: f64,
    cos_lat1: f64,
    lon2_deg: f64,
    lat2_deg: f64,
    surface_radius: f64,
) -> (f64, f64, f64, f64) {
    let lon2 = lon2_deg.to_radians();
    let lat2 = lat2_deg.to_radians();
    let (sin_lat2, cos_lat2) = lat2.sin_cos();
    let dlon = positive_mod(lon2 - lon1 + PI, TAU) - PI;
    let dlat = lat2 - lat1;
    let a = (0.5 * dlat).sin().powi(2) + cos_lat1 * cos_lat2 * (0.5 * dlon).sin().powi(2);
    let dist = surface_radius * (2.0 * a.clamp(0.0, 1.0).sqrt().asin());
    let (sin_dlon, cos_dlon) = dlon.sin_cos();
    let bx = sin_dlon * cos_lat2;
    let by = cos_lat1 * sin_lat2 - sin_lat1 * cos_lat2 * cos_dlon;
    let bearing_rad = positive_mod(bx.atan2(by), TAU);
    let (sin_b, cos_b) = bearing_rad.sin_cos();
    (dist, bearing_rad, dist * sin_b, dist * cos_b)
}

/// Convert geographic `(lon_deg, lat_deg)` coordinates in degrees into a 3D unit-sphere
/// Cartesian vector `[x, y, z]`.
#[inline]
pub fn lonlat_deg_to_unit_xyz(lon_deg: f64, lat_deg: f64) -> [f64; 3] {
    let lon = lon_deg.to_radians();
    let lat = lat_deg.to_radians();
    let (sin_lat, cos_lat) = lat.sin_cos();
    let (sin_lon, cos_lon) = lon.sin_cos();
    [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat]
}

/// Convert arrays of `(lon_deg, lat_deg)` (degrees) and `elevation` (m) on a sphere of `surface_radius` (m)
/// into 3D Cartesian coordinates `[x, y, z]` (m), optionally adding `offset_scale * extra_offset[i]` to each radial height.
pub fn lonlat_elev_to_xyz(
    lon_deg: &[f64],
    lat_deg: &[f64],
    elevation: &[f64],
    surface_radius: f64,
    extra_offset: Option<(&[f64], f64)>,
) -> Result<Vec<[f64; 3]>> {
    let n = lon_deg.len();
    if lat_deg.len() != n || elevation.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "lon_deg, lat_deg, and elevation must have the same length".into(),
        ));
    }
    if let Some((off, _)) = extra_offset
        && off.len() != n
    {
        return Err(CratermakerError::DimensionMismatch(
            "extra_offset length must match lon_deg length".into(),
        ));
    }
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let u = lonlat_deg_to_unit_xyz(lon_deg[i], lat_deg[i]);
        let dz = extra_offset.map_or(0.0, |(off, scale)| scale * off[i]);
        let r = surface_radius + elevation[i] + dz;
        out.push([r * u[0], r * u[1], r * u[2]]);
    }
    Ok(out)
}

/// Convert a 3D Cartesian direction vector `[x, y, z]` into geographic `(lon_deg, lat_deg)` in degrees.
#[inline]
pub fn unit_xyz_to_lonlat_deg(v: [f64; 3]) -> (f64, f64) {
    let norm2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
    if norm2 <= 0.0 || !norm2.is_finite() {
        return (0.0, 0.0);
    }
    let lon_deg = v[1].atan2(v[0]).to_degrees();
    let lat_deg = (v[2] / norm2.sqrt()).clamp(-1.0, 1.0).asin().to_degrees();
    (lon_deg, lat_deg)
}

/// Great-circle distance in meters between two `(lon_deg, lat_deg)` points on a sphere of `radius_m`.
#[inline]
pub fn spherical_distance_m(
    a_lonlat_deg: (f64, f64),
    b_lonlat_deg: (f64, f64),
    radius_m: f64,
) -> f64 {
    compute_one_distance(
        a_lonlat_deg.0.to_radians(),
        a_lonlat_deg.1.to_radians(),
        b_lonlat_deg.0.to_radians(),
        b_lonlat_deg.1.to_radians(),
        radius_m,
    )
}

/// Local East-North-Up (`ENU`) tangent-plane coordinate frame centered at `(center_lon_deg, center_lat_deg)`
/// on a spherical body of radius `body_radius_m`, normalized horizontally by `cap_radius_m`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LocalTangentFrame {
    pub east: [f64; 3],
    pub north: [f64; 3],
    pub up: [f64; 3],
    pub center_lon_deg: f64,
    pub center_lat_deg: f64,
    pub cap_radius_m: f64,
    pub body_radius_m: f64,
}

impl LocalTangentFrame {
    /// Construct an orthonormal East-North-Up tangent frame at `(center_lon_deg, center_lat_deg)`.
    #[inline]
    pub fn new(
        center_lon_deg: f64,
        center_lat_deg: f64,
        cap_radius_m: f64,
        body_radius_m: f64,
    ) -> Self {
        let lon = center_lon_deg.to_radians();
        let lat = center_lat_deg.to_radians();
        let (sin_lon, cos_lon) = lon.sin_cos();
        let (sin_lat, cos_lat) = lat.sin_cos();
        Self {
            east: [-sin_lon, cos_lon, 0.0],
            north: [-sin_lat * cos_lon, -sin_lat * sin_lon, cos_lat],
            up: [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat],
            center_lon_deg,
            center_lat_deg,
            cap_radius_m: cap_radius_m.max(10.0),
            body_radius_m: body_radius_m.max(1.0),
        }
    }

    /// Cosine angular threshold `cos(min(cap_angle * margin_factor, π))` for horizon/cap culling.
    #[inline]
    pub fn cos_horizon_threshold(&self, margin_factor: f64) -> f64 {
        let cap_rad = (self.cap_radius_m / self.body_radius_m).clamp(1.0e-5, PI);
        (cap_rad * margin_factor.max(0.0)).min(PI).cos()
    }

    /// Project a precomputed unit-sphere vector `u` and radial elevation `elev_m` into normalized
    /// local ENU coordinates `[x_east, y_north, z_up]` without horizon culling.
    #[inline]
    pub fn project_unit_xyz_norm(
        &self,
        u: [f64; 3],
        elev_m: f64,
        mean_elev_m: f64,
        vertical_exag: f64,
    ) -> [f32; 3] {
        let r0 = self.body_radius_m.max(1.0);
        let cap_scale_m = self.cap_radius_m.max(10.0);
        let exag = vertical_exag.max(0.0);
        let dx = (u[0] - self.up[0]) * r0;
        let dy = (u[1] - self.up[1]) * r0;
        let dz = (u[2] - self.up[2]) * r0;
        let x = (dx * self.east[0] + dy * self.east[1] + dz * self.east[2]) / cap_scale_m;
        let y = (dx * self.north[0] + dy * self.north[1] + dz * self.north[2]) / cap_scale_m;
        let z = ((elev_m - mean_elev_m) * exag) / cap_scale_m;
        [x as f32, y as f32, z as f32]
    }

    /// Project `(lon_deg, lat_deg, elev_m)` into normalized local ENU coordinates `[x_east, y_north, z_up]`,
    /// returning `None` if the point lies outside the cap margin (`margin_factor = 1.15`).
    #[inline]
    pub fn project_lonlat_norm(
        &self,
        lon_deg: f64,
        lat_deg: f64,
        elev_m: f64,
        mean_elev_m: f64,
        vertical_exag: f64,
    ) -> Option<[f32; 3]> {
        let u = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
        let dot = u[0] * self.up[0] + u[1] * self.up[1] + u[2] * self.up[2];
        if dot < self.cos_horizon_threshold(1.15) {
            return None;
        }
        Some(self.project_unit_xyz_norm(u, elev_m, mean_elev_m, vertical_exag))
    }

    /// Inverse-project normalized local horizontal coordinates `(x_norm, y_norm)` on the `z = 0`
    /// tangent plane back onto `(lon_deg, lat_deg)` on the target sphere.
    #[inline]
    pub fn unproject_xy_norm(&self, x_norm: f64, y_norm: f64) -> Option<(f64, f64)> {
        if !x_norm.is_finite() || !y_norm.is_finite() || x_norm.hypot(y_norm) > 2.2 {
            return None;
        }
        let r0 = self.body_radius_m.max(1.0);
        let cap_scale_m = self.cap_radius_m.max(10.0);
        let ux = (x_norm * cap_scale_m) / r0;
        let uy = (y_norm * cap_scale_m) / r0;
        let horiz2 = ux * ux + uy * uy;
        let v = if horiz2 <= 1.0 {
            let uz = (1.0 - horiz2).max(0.0).sqrt();
            [
                uz * self.up[0] + ux * self.east[0] + uy * self.north[0],
                uz * self.up[1] + ux * self.east[1] + uy * self.north[1],
                uz * self.up[2] + ux * self.east[2] + uy * self.north[2],
            ]
        } else {
            [
                self.up[0] + ux * self.east[0] + uy * self.north[0],
                self.up[1] + ux * self.east[1] + uy * self.north[1],
                self.up[2] + ux * self.east[2] + uy * self.north[2],
            ]
        };
        let norm2 = v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
        if norm2 <= 1.0e-24 {
            return None;
        }
        Some(unit_xyz_to_lonlat_deg(v))
    }
}

/// Subdivide great-circle edges of a `(lon_deg, lat_deg)` polyline or closed polygon into `substeps`
/// spherical-linearly interpolated segments per edge so arcs follow true geodesics on the sphere.
pub fn subdivide_geodesic_polygon(
    verts: &[(f64, f64)],
    substeps: usize,
    closed: bool,
) -> Vec<(f64, f64)> {
    if verts.len() < 2 {
        return verts.to_vec();
    }
    let n_seg = if closed { verts.len() } else { verts.len() - 1 };
    let steps = substeps.max(1);
    let mut out = Vec::with_capacity(n_seg * steps + usize::from(!closed));

    for i in 0..n_seg {
        let a = lonlat_deg_to_unit_xyz(verts[i].0, verts[i].1);
        let b = lonlat_deg_to_unit_xyz(
            verts[(i + 1) % verts.len()].0,
            verts[(i + 1) % verts.len()].1,
        );
        let dot = (a[0] * b[0] + a[1] * b[1] + a[2] * b[2]).clamp(-1.0, 1.0);
        let omega = dot.acos();
        let sin_omega = omega.sin();

        for s in 0..steps {
            let t = (s as f64) / (steps as f64);
            let p = if sin_omega > 1.0e-6 {
                let wa = ((1.0 - t) * omega).sin() / sin_omega;
                let wb = (t * omega).sin() / sin_omega;
                [
                    wa * a[0] + wb * b[0],
                    wa * a[1] + wb * b[1],
                    wa * a[2] + wb * b[2],
                ]
            } else {
                [
                    (1.0 - t) * a[0] + t * b[0],
                    (1.0 - t) * a[1] + t * b[1],
                    (1.0 - t) * a[2] + t * b[2],
                ]
            };
            out.push(unit_xyz_to_lonlat_deg(p));
        }
    }
    if !closed && let Some(&last) = verts.last() {
        out.push(last);
    }
    out
}

/// Minimum number of points per rayon task for the distance/bearing calculations, so small regions are not dominated by
/// fork/join overhead. This only affects scheduling, not results.
const DISTANCE_MIN_PAR_LEN: usize = 4096;

/// Computes great-circle distances and/or initial bearings from origin points to a subset of points given in degrees.
///
/// The points are `(lon[i], lat[i])` for each `i` in `indices` (or every point if `indices` is `None`). The distance to each
/// point is computed from `distance_origin`, and the bearing from `bearing_origin`; either output is skipped if its origin is
/// `None`. Each value is identical to what `compute_distances` and `compute_bearings` return for the same points after
/// converting their coordinates to radians, and the bearings are converted back to degrees in the same way.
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
) -> Result<(
    Option<Array1<f64>>,
    Option<Array1<f64>>,
    Option<Array1<f64>>,
    Option<Array1<f64>>,
)> {
    if with_projection && (distance_origin.is_none() || bearing_origin.is_none()) {
        return Err(CratermakerError::InvalidInput(
            "with_projection requires both a distance origin and a bearing origin".into(),
        ));
    }
    if lon.len() != lat.len() {
        return Err(CratermakerError::DimensionMismatch(format!(
            "lon and lat have different lengths ({} and {})",
            lon.len(),
            lat.len()
        )));
    }
    let n_total = lon.len();
    let idx: Option<Vec<usize>> = match indices {
        Some(ind) => Some(
            ind.iter()
                .map(|&i| {
                    if i >= 0 && (i as usize) < n_total {
                        Ok(i as usize)
                    } else {
                        Err(CratermakerError::IndexOutOfBounds(format!(
                            "index {i} is out of range [0, {n_total})"
                        )))
                    }
                })
                .collect::<Result<_>>()?,
        ),
        None => None,
    };
    let n = idx.as_ref().map_or(n_total, |v| v.len());
    let point = |k: usize| -> (f64, f64) {
        let i = idx.as_ref().map_or(k, |v| v[k]);
        (lon[i].to_radians(), lat[i].to_radians())
    };
    // Per-origin constants (cos and sin of the origin latitude) are computed once, and per-point terms (cos and sin of the
    // point latitude, and the longitude difference when both outputs share an origin longitude) are shared between the distance
    // and bearing calculations. The formulas are the same as compute_one_distance and compute_one_bearing, but the results can
    // differ from those functions in the last bits because the compiler is free to evaluate the shared sin/cos differently.
    let origin = |(lo, la): (f64, f64)| {
        let (lon1, lat1) = (lo.to_radians(), la.to_radians());
        let (sin_lat1, cos_lat1) = lat1.sin_cos();
        (lon1, lat1, cos_lat1, sin_lat1)
    };
    let d_origin = distance_origin.map(origin);
    let b_origin = bearing_origin.map(origin);
    let shared_dlon =
        matches!((d_origin, b_origin), (Some(d), Some(b)) if d.0.to_bits() == b.0.to_bits());

    let eval_one = |k: usize| -> [f64; 4] {
        let (lon2, lat2) = point(k);
        let (sin_lat2, cos_lat2) = lat2.sin_cos();
        let mut dlon_d = f64::NAN;
        let distance = match d_origin {
            Some((lon1, lat1, cos_lat1, _)) => {
                // Haversine distance, as in compute_one_distance
                dlon_d = positive_mod(lon2 - lon1 + PI, TAU) - PI;
                let dlat = lat2 - lat1;
                let a =
                    (dlat / 2.0).sin().powi(2) + cos_lat1 * cos_lat2 * (dlon_d / 2.0).sin().powi(2);
                radius * (2.0 * a.clamp(0.0, 1.0).sqrt().asin())
            }
            None => f64::NAN,
        };
        let bearing_rad = match b_origin {
            Some((lon1, _, cos_lat1, sin_lat1)) => {
                // Initial bearing, as in compute_one_bearing, normalized to [0, 2π)
                let dlon = if shared_dlon {
                    dlon_d
                } else {
                    positive_mod(lon2 - lon1 + PI, TAU) - PI
                };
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
        let bearing_deg = bearing_rad.to_degrees();
        let bearing_deg = if bearing_deg >= 360.0 {
            0.0
        } else {
            bearing_deg
        };
        [distance, bearing_deg, proj_x, proj_y]
    };

    let values: Vec<[f64; 4]> =
        if n <= DISTANCE_MIN_PAR_LEN || (rayon::current_thread_index().is_some() && n < 16_384) {
            (0..n).map(eval_one).collect()
        } else {
            (0..n)
                .into_par_iter()
                .with_min_len(DISTANCE_MIN_PAR_LEN)
                .map(eval_one)
                .collect()
        };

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
/// * A 1D array of initial bearing angles in radians in `[0, 2π)`, one for each `(lon2, lat2)` pair.
pub fn compute_bearings(
    lon1: f64,
    lat1: f64,
    lon2: ArrayView1<'_, f64>,
    lat2: ArrayView1<'_, f64>,
) -> ArrayResult {
    if lon2.len() != lat2.len() {
        return Err(CratermakerError::DimensionMismatch(format!(
            "lon2 and lat2 have different lengths ({} and {})",
            lon2.len(),
            lat2.len()
        )));
    }
    let n = lon2.len();
    let result_vec: Vec<f64> =
        if n < 2048 || (rayon::current_thread_index().is_some() && n < 16_384) {
            (0..n)
                .map(|i| positive_mod(compute_one_bearing(lon1, lat1, lon2[i], lat2[i]), TAU))
                .collect()
        } else {
            (0..n)
                .into_par_iter()
                .with_min_len(2048)
                .map(|i| positive_mod(compute_one_bearing(lon1, lat1, lon2[i], lat2[i]), TAU))
                .collect()
        };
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
#[allow(dead_code)]
pub(crate) fn compute_dt_max(
    face_kappa: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> f64 {
    let mut inverse_dt_sum = Array1::<f64>::zeros(region.n_face);

    for (e, faces) in region.edge_face_connectivity.outer_iter().enumerate() {
        let distance = region.edge_face_distance[e];
        if distance <= 0.0 {
            continue;
        }

        let (f1, f2) = match extract_edge_faces(faces, region.n_face) {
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

/// Safely extract a pair of interior face indices `(f1, f2)` in `[0, n_face)` from an edge-face connectivity row.
///
/// Boundary/one-sided edges (negative fill values) and out-of-range rows return `None` silently.
#[inline]
pub(crate) fn extract_edge_faces(
    row: ArrayView1<'_, i64>,
    n_face: usize,
) -> Option<(usize, usize)> {
    if row.len() != 2 {
        return None;
    }
    let f1_raw = row[0];
    let f2_raw = row[1];
    if f1_raw < 0 || f2_raw < 0 {
        return None;
    }
    let f1 = f1_raw as usize;
    let f2 = f2_raw as usize;
    if f1 >= n_face || f2 >= n_face {
        return None;
    }
    Some((f1, f2))
}

/// Projects `(x, y, z)` Cartesian coordinates radially onto specified radii `r` from the origin.
///
/// # Arguments
/// * `x`, `y`, `z` - 1D arrays of equal length giving 3D positions.
/// * `r` - 1D array of target radial distances from the origin.
///
/// # Returns
/// A tuple `(x_out, y_out, z_out)` scaled to the specified radial distances.
pub fn reset_radial_distances(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    z: ArrayView1<'_, f64>,
    r: ArrayView1<'_, f64>,
) -> Result<(Array1<f64>, Array1<f64>, Array1<f64>)> {
    let n = x.len();
    if y.len() != n || z.len() != n || r.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "Input arrays must have the same length".into(),
        ));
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

/// Normalize `(lon_deg, lat_deg)` so longitude lies in `[-180, 180)` and latitude lies in `[-90, 90]`,
/// reflecting polar overshoot across the pole and flipping longitude by 180°.
#[inline]
pub fn normalize_coords_deg_one(lon_deg: f64, lat_deg: f64) -> (f64, f64) {
    let mut norm_lon = (lon_deg + 180.0).rem_euclid(360.0) - 180.0;
    let norm_lat = if lat_deg > 90.0 {
        norm_lon = lon_deg.rem_euclid(360.0) - 180.0;
        180.0 - lat_deg
    } else if lat_deg < -90.0 {
        norm_lon = lon_deg.rem_euclid(360.0) - 180.0;
        -180.0 - lat_deg
    } else {
        lat_deg
    };
    (norm_lon, norm_lat.clamp(-90.0, 90.0))
}

/// Compute `(lon_min, lon_max, lat_min, lat_max)` in degrees bounding a circular region of radius
/// `region_radius_m` around `(lon_deg, lat_deg)` on a sphere of `body_radius_m`.
#[inline]
pub fn location_extents_deg(
    lon_deg: f64,
    lat_deg: f64,
    region_radius_m: f64,
    body_radius_m: f64,
) -> (f64, f64, f64, f64) {
    let alpha_deg = (region_radius_m / body_radius_m).to_degrees();
    let lat_min = (-90.0_f64).max(lat_deg - alpha_deg);
    let lat_max = 90.0_f64.min(lat_deg + alpha_deg);
    let (lon_min, lon_max) = if lat_deg.abs() + alpha_deg >= 90.0 {
        (-180.0, 180.0)
    } else {
        let half_lon_span = (alpha_deg / lat_deg.to_radians().cos()).min(180.0);
        (lon_deg - half_lon_span, lon_deg + half_lon_span)
    };
    (lon_min, lon_max, lat_min, lat_max)
}

/// Partition mesh faces into dyadic area bins (`floor(log2(max(area / min_area, 1)))`) in a single O(N) pass.
///
/// Returns `(bin_indices, bin_total_area, bin_argmin, bin_argmax)` ordered by ascending bin index.
pub fn compute_face_bins(face_area: &[f64]) -> (Vec<Vec<i64>>, Vec<f64>, Vec<usize>, Vec<usize>) {
    if face_area.is_empty() {
        return (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    }
    let min_area = face_area
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min)
        .max(f64::MIN_POSITIVE);

    struct BinAcc {
        indices: Vec<i64>,
        sum_area: f64,
        min_val: f64,
        argmin: usize,
        max_val: f64,
        argmax: usize,
    }

    let mut bins: std::collections::BTreeMap<i64, BinAcc> = std::collections::BTreeMap::new();
    for (idx, &a) in face_area.iter().enumerate() {
        let ratio = (a / min_area).max(1.0);
        let bin_id = if ratio.is_finite() {
            ratio.log2().floor() as i64
        } else {
            0
        };
        bins.entry(bin_id)
            .and_modify(|acc| {
                acc.indices.push(idx as i64);
                acc.sum_area += a;
                if a < acc.min_val {
                    acc.min_val = a;
                    acc.argmin = idx;
                }
                if a > acc.max_val {
                    acc.max_val = a;
                    acc.argmax = idx;
                }
            })
            .or_insert_with(|| BinAcc {
                indices: vec![idx as i64],
                sum_area: a,
                min_val: a,
                argmin: idx,
                max_val: a,
                argmax: idx,
            });
    }

    let k = bins.len();
    let mut out_indices = Vec::with_capacity(k);
    let mut out_areas = Vec::with_capacity(k);
    let mut out_argmin = Vec::with_capacity(k);
    let mut out_argmax = Vec::with_capacity(k);
    for (_, acc) in bins {
        out_indices.push(acc.indices);
        out_areas.push(acc.sum_area);
        out_argmin.push(acc.argmin);
        out_argmax.push(acc.argmax);
    }
    (out_indices, out_areas, out_argmin, out_argmax)
}

#[cfg(test)]
mod tests {
    use super::*;
    use ndarray::array;

    #[test]
    fn haversine_bearing_and_destination_roundtrip() {
        let radius = 1737.4e3;
        let lon1 = 15.0_f64.to_radians();
        let lat1 = -25.0_f64.to_radians();
        let dists = array![0.0, 100.0e3, 1500.0e3];
        let bearings = array![0.0, 0.75 * PI, 1.6 * PI];

        let dest = compute_location_from_distance_bearing(
            lon1,
            lat1,
            dists.view(),
            bearings.view(),
            radius,
        )
        .unwrap();
        let lon2 = dest.column(0);
        let lat2 = dest.column(1);
        let recovered_d = compute_distances(lon1, lat1, lon2, lat2, radius).unwrap();
        for i in 0..dists.len() {
            assert!((recovered_d[i] - dists[i]).abs() < 1e-6);
        }

        // Dateline wrap-around: (-179 deg, 0) to (+179 deg, 0) is 2 degrees, not 358 degrees
        let d_wrap = compute_distances(
            (-179.0_f64).to_radians(),
            0.0,
            array![179.0_f64.to_radians()].view(),
            array![0.0].view(),
            radius,
        )
        .unwrap();
        let expected = radius * 2.0_f64.to_radians();
        assert!((d_wrap[0] - expected).abs() < 1e-6);
    }

    #[test]
    fn distances_and_bearings_with_projection_and_errors() {
        let radius = 1737.4e3;
        let lon = array![0.0, 10.0, 0.0];
        let lat = array![0.0, 0.0, 10.0];
        let (d, b, px, py) = compute_distances_and_bearings(
            lon.view(),
            lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            radius,
            true,
        )
        .unwrap();
        let (d, b, px, py) = (d.unwrap(), b.unwrap(), px.unwrap(), py.unwrap());
        assert!(d[0].abs() < 1e-12);
        // Point (10, 0) is due east (bearing 90 deg -> px > 0, py ~ 0)
        assert!((b[1] - 90.0).abs() < 1e-9);
        assert!((px[1] - d[1]).abs() < 1e-9 && py[1].abs() < 1e-6);
        // Point (0, 10) is due north (bearing 0 deg -> px ~ 0, py > 0)
        assert!(b[2].abs() < 1e-9);
        assert!(px[2].abs() < 1e-6 && (py[2] - d[2]).abs() < 1e-9);

        // Out-of-bounds index and missing origin with_projection return typed errors
        assert!(
            compute_distances_and_bearings(
                lon.view(),
                lat.view(),
                Some(array![5_i64].view()),
                Some((0.0, 0.0)),
                None,
                radius,
                false,
            )
            .is_err()
        );
        assert!(
            compute_distances_and_bearings(
                lon.view(),
                lat.view(),
                None,
                Some((0.0, 0.0)),
                None,
                radius,
                true,
            )
            .is_err()
        );

        // Radial rescaling preserves direction and sets magnitudes
        let (rx, ry, rz) = reset_radial_distances(
            array![3.0, 0.0].view(),
            array![4.0, 0.0].view(),
            array![0.0, 2.0].view(),
            array![10.0, 5.0].view(),
        )
        .unwrap();
        assert!((rx[0] - 6.0).abs() < 1e-12 && (ry[0] - 8.0).abs() < 1e-12);
        assert!((rz[1] - 5.0).abs() < 1e-12);
    }

    #[test]
    fn normalize_extents_face_bins_and_ellipse() {
        let (lon1, lat1) = normalize_coords_deg_one(370.0, 95.0);
        assert!((lon1 - -170.0).abs() < 1e-12 && (lat1 - 85.0).abs() < 1e-12);
        let (lon2, lat2) = normalize_coords_deg_one(-185.0, -100.0);
        assert!((lon2 - -5.0).abs() < 1e-12 && (lat2 - -80.0).abs() < 1e-12);

        let (lmin, lmax, bmin, bmax) = location_extents_deg(0.0, 85.0, 200e3, 1737.4e3);
        assert_eq!((lmin, lmax), (-180.0, 180.0));
        assert!(bmin < 85.0 && (bmax - 90.0).abs() < 1e-12);

        let (empty_idx, empty_area, _, _) = compute_face_bins(&[]);
        assert!(empty_idx.is_empty() && empty_area.is_empty());

        let (bins, areas, argmin, argmax) = compute_face_bins(&[1.0, 1.5, 2.2, 4.8]);
        assert_eq!(bins.len(), 3);
        assert_eq!(bins[0], vec![0, 1]);
        assert!((areas[0] - 2.5).abs() < 1e-12);
        assert_eq!(argmin[0], 0);
        assert_eq!(argmax[0], 1);

        let (elon, elat) = geodesic_ellipse_lonlat(10.0, -20.0, 50e3, 30e3, 45.0, 1737.4e3, 65);
        assert_eq!(elon.len(), 65);
        assert!((elon[0] - elon[64]).abs() < 1e-12 && (elat[0] - elat[64]).abs() < 1e-12);
    }

    #[test]
    fn local_tangent_frame_and_geodesic_subdivision_roundtrip() {
        let r_moon = 1737.53e3;
        let frame = LocalTangentFrame::new(24.5, -17.25, 220.0e3, r_moon);
        assert!(frame.cos_horizon_threshold(1.0) < 1.0);
        assert!(frame.cos_horizon_threshold(1.15) < frame.cos_horizon_threshold(1.0));

        // Origin projects to (0, 0, 0) when elev == mean_elev
        let p0 = frame
            .project_lonlat_norm(24.5, -17.25, 500.0, 500.0, 2.0)
            .expect("origin inside cap");
        assert!(p0[0].abs() < 1e-6 && p0[1].abs() < 1e-6 && p0[2].abs() < 1e-6);

        // Interior point round-trips through project_lonlat_norm -> unproject_xy_norm
        let test_lon = 27.2;
        let test_lat = -15.4;
        let p = frame
            .project_lonlat_norm(test_lon, test_lat, 1200.0, 200.0, 3.0)
            .expect("interior point inside cap");
        let expected_z = ((1200.0 - 200.0) * 3.0 / 220.0e3) as f32;
        assert!((p[2] - expected_z).abs() < 1e-6);

        let (rec_lon, rec_lat) = frame
            .unproject_xy_norm(p[0] as f64, p[1] as f64)
            .expect("valid unproject");
        assert!((rec_lon - test_lon).abs() < 1e-4, "rec_lon={rec_lon}");
        assert!((rec_lat - test_lat).abs() < 1e-4, "rec_lat={rec_lat}");

        // Antipodal point is culled by horizon threshold
        assert!(
            frame
                .project_lonlat_norm(24.5 - 180.0, 17.25, 0.0, 0.0, 1.0)
                .is_none()
        );

        // Geodesic polygon subdivision preserves unit-sphere great-circle arcs
        let tri = [(0.0, 0.0), (60.0, 0.0), (0.0, 60.0)];
        let sub_closed = subdivide_geodesic_polygon(&tri, 8, true);
        assert_eq!(sub_closed.len(), 24);
        let sub_open = subdivide_geodesic_polygon(&tri, 8, false);
        assert_eq!(sub_open.len(), 17);
        assert!((sub_open.last().unwrap().1 - 60.0).abs() < 1e-10);

        let d = spherical_distance_m((0.0, 0.0), (0.0, 10.0), r_moon);
        assert!((d - r_moon * 10.0_f64.to_radians()).abs() < 1e-6);
    }
}
