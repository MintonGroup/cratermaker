//! The rim crest, rim height and floor of a crater measured from the topography around it, as in the morphometry of fresh lunar
//! craters (Lunar_Morphometry_Revisited, `hfield.rim_radius` and `hfield.extract_crater`).
//!
//! The elevations (relative to the crater's reference plane) are averaged on a polar grid about the crater center, in units of
//! a reference radius (the crater's radius when it formed). On a smoothed copy of the grid, the rim crest at each bearing is the
//! first high point reached climbing out of the crater: going outward from [`RIM_START`] of the typical crest radius, the first
//! point at least [`RIM_LEVEL`] of the way from the floor to the typical crest height that is also the highest point over the
//! next [`RIM_AHEAD`] of the radius, so that terraces, which are followed by more of the wall, are passed over. The typical crest
//! radius and height are the medians over bearings of the highest point within [`RIM_SEARCH`]. The logarithm of the crest radius
//! is then fitted by a Fourier series of wavenumbers up to [`KMAX_RIM`], robustly, so that bearings where the crest strays from
//! the outline (a younger crater on the rim, a bearing without a clear crest) are dropped.
//!
//! The measured radius is the geometric mean of the fitted crest radius, so it follows the rim as it moves outward when the
//! crater degrades. The elevation is averaged over bearings at each fraction of the crest radius: the rim height is this mean
//! profile at the crest, and the floor is its lowest point within [`FLOOR_RHO`] of the crest radius, below any central peak or
//! peak ring.

use super::TAG_EXTENT;
use crate::surface::reference::median_in_place as median;
use crate::{CratermakerError, Result};
use ndarray::Array2;
use std::f64::consts::TAU;

/// The range of radii (reference radii) searched for the highest point at each bearing, which sets the typical crest radius. It
/// reaches as far out as the crest can still be followed by [`RIM_AHEAD`] within the faces the crater is tagged on, since the
/// crest moves outward as the crater degrades (to about 1.4 radii once the crater has lost 60% of its depth to diffusion).
pub const RIM_SEARCH: (f64, f64) = (0.75, TAG_EXTENT - RIM_AHEAD);
/// The rim crest is searched outward from this fraction of the typical crest radius ...
pub const RIM_START: f64 = 0.7;
/// ... or this fraction for multiring basins, outside their ring scarp.
pub const RIM_START_MULTIRING: f64 = 0.85;
/// The crest stands at least this fraction of the way from the floor to the typical crest height ...
pub const RIM_LEVEL: f64 = 0.6;
/// ... and is the highest point over the next this fraction of the typical crest radius.
pub const RIM_AHEAD: f64 = 0.1;
/// The elevation is low-passed to this wavenumber along bearing before the crest is searched ...
const RIM_SMOOTH_K: usize = 30;
/// ... and averaged over this half-width (reference radii) along the radius.
const RIM_SMOOTH_R: f64 = 0.02;
/// The highest wavenumber of the fitted outline of the crest.
pub use crate::morphology::realmoon::KMAX_RIM;
/// The floor is the lowest point of the mean profile within this fraction of the crest radius.
pub const FLOOR_RHO: f64 = 0.5;
/// The finest radial spacing of the grid (reference radii). On coarser meshes it is [`FACES_PER_RADIAL_BIN`] of a face, so that
/// the profile at the crest comes from the faces nearest to it (bins a face wide average the crest with the slopes around it).
const MIN_RADIAL_SPACING: f64 = 0.0025;
const FACES_PER_RADIAL_BIN: f64 = 0.25;
/// The number of bearings of the grid is the number of faces around the rim, within these limits.
const MIN_BEARINGS: usize = 16;
const MAX_BEARINGS: usize = 720;
/// Bearings beyond this many robust standard deviations of the outline are dropped, and the fit repeated up to the given count.
const OUTLINE_CLIP: f64 = 3.0;
const OUTLINE_ITERATIONS: usize = 5;

/// Fitted Fourier outline of a crater's rim crest as a dimensionless multiple of `reference_radius`.
#[derive(Clone, Debug, PartialEq)]
pub struct RimOutline {
    /// Highest azimuthal wavenumber retained in `coef`.
    pub kmax: usize,
    /// Fourier coefficients `[c0, a1, b1, ..., ak, bk]` of `ln(R_crest(theta) / reference_radius)`.
    pub coef: Vec<f64>,
    /// Robust scatter (`1.4826 * MAD`) of `ln(R_crest)` residuals across valid bearings.
    pub azimuthal_ln_rms: f64,
    /// Number of azimuthal bearing bins with valid rim data.
    pub n_valid_bearings: usize,
}

impl RimOutline {
    /// Dimensionless rim radius `R_crest(bearing_rad) / reference_radius` at `bearing_rad` (radians clockwise from north).
    #[inline]
    pub fn eval_scale(&self, bearing_rad: f64) -> f64 {
        if self.coef.is_empty() {
            return 1.0;
        }
        let mut v = self.coef[0];
        for k in 1..=self.kmax {
            if 2 * k < self.coef.len() {
                v += self.coef[2 * k - 1] * (k as f64 * bearing_rad).cos()
                    + self.coef[2 * k] * (k as f64 * bearing_rad).sin();
            }
        }
        v.exp()
    }

    /// Purely azimuthal warp factor `R_geom / R_crest(bearing_rad) = exp(-sum_{k>=1} ...)`.
    ///
    /// Multiplying a face's radial distance `d` by `warp_factor(bearing_rad)` straightens lobate or polygonal
    /// rim outlines onto a circle of radius `R_geom` while remaining identically `1.0` on axisymmetric craters.
    #[inline]
    pub fn warp_factor(&self, bearing_rad: f64) -> f64 {
        if self.coef.len() < 3 || self.kmax == 0 {
            return 1.0;
        }
        let mut v = 0.0;
        for k in 1..=self.kmax {
            if 2 * k < self.coef.len() {
                v += self.coef[2 * k - 1] * (k as f64 * bearing_rad).cos()
                    + self.coef[2 * k] * (k as f64 * bearing_rad).sin();
            }
        }
        (-v).exp()
    }
}

/// A crater measured from the topography around it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct RimMeasurement {
    /// The radius of the rim crest (m): the geometric mean of the fitted crest radius over bearings.
    pub radius: f64,
    /// The height of the rim crest above the reference plane (m): the mean profile at the crest.
    pub rim_height: f64,
    /// The elevation of the floor relative to the reference plane (m): the lowest point of the mean profile within
    /// [`FLOOR_RHO`] of the crest radius.
    pub floor_elevation: f64,
}

/// The polar grid of the elevations around a crater: `n_theta` bearings by `n_r` radii, stored contiguously row-major.
struct PolarGrid {
    n_theta: usize,
    n_r: usize,
    radial_spacing: f64,
    /// Flattened row-major `(n_theta, n_r)` elevation array, filled where no face falls.
    elevation: Vec<f64>,
    /// Whether any face falls within [`RIM_SEARCH`] at each bearing.
    has_rim_data: Vec<bool>,
}

impl PolarGrid {
    #[inline]
    fn n_r(&self) -> usize {
        self.n_r
    }

    #[inline]
    fn row(&self, i: usize) -> &[f64] {
        &self.elevation[i * self.n_r..(i + 1) * self.n_r]
    }

    #[inline]
    fn radius(&self, j: usize) -> f64 {
        j as f64 * self.radial_spacing
    }

    #[inline]
    fn bin(&self, s: f64) -> usize {
        (s / self.radial_spacing).ceil() as usize
    }

    /// Average the elevations of faces on the grid. Cells without a face are filled along their ring (periodically) where the
    /// ring has faces, then along their bearing.
    fn new(
        elevation: &[f64],
        distance: &[f64],
        bearing: &[f64],
        pix: f64,
        reference_radius: f64,
    ) -> Option<Self> {
        let n_theta =
            ((TAU * reference_radius / pix).round() as usize).clamp(MIN_BEARINGS, MAX_BEARINGS);
        let radial_spacing =
            (FACES_PER_RADIAL_BIN * pix / reference_radius).max(MIN_RADIAL_SPACING);
        let n_r = (TAG_EXTENT / radial_spacing).floor() as usize + 1;
        let total = n_theta * n_r;
        let mut sum = vec![0.0; total];
        let mut count = vec![0u32; total];
        for ((&z, &d), &b) in elevation.iter().zip(distance).zip(bearing) {
            if !(z.is_finite() && d.is_finite() && b.is_finite()) {
                continue;
            }
            let j = (d / reference_radius / radial_spacing).round() as usize;
            if j >= n_r {
                continue;
            }
            let i = ((b.rem_euclid(TAU) / TAU * n_theta as f64) as usize).min(n_theta - 1);
            let idx = i * n_r + j;
            sum[idx] += z;
            count[idx] += 1;
        }
        let mut grid = vec![f64::NAN; total];
        for idx in 0..total {
            if count[idx] > 0 {
                grid[idx] = sum[idx] / count[idx] as f64;
            }
        }
        let j_search = (
            (RIM_SEARCH.0 / radial_spacing).ceil() as usize,
            ((RIM_SEARCH.1 / radial_spacing).floor() as usize).min(n_r - 1),
        );
        let has_rim_data = (0..n_theta)
            .map(|i| (j_search.0..=j_search.1).any(|j| count[i * n_r + j] > 0))
            .collect();

        // Fill along each ring that has faces, then along each bearing
        let mut known: Vec<usize> = Vec::with_capacity(n_theta);
        for j in 0..n_r {
            known.clear();
            known.extend((0..n_theta).filter(|&i| grid[i * n_r + j].is_finite()));
            if known.is_empty() || known.len() == n_theta {
                continue;
            }
            for (a, &i0) in known.iter().enumerate() {
                let i1 = known[(a + 1) % known.len()];
                let gap = (i1 + n_theta - i0 - 1) % n_theta + 1;
                let (z0, z1) = (grid[i0 * n_r + j], grid[i1 * n_r + j]);
                for g in 1..gap {
                    grid[((i0 + g) % n_theta) * n_r + j] = z0 + (z1 - z0) * g as f64 / gap as f64;
                }
            }
        }
        for row in grid.chunks_exact_mut(n_r) {
            if !fill_line(row) {
                return None;
            }
        }
        Some(Self {
            n_theta,
            n_r,
            radial_spacing,
            elevation: grid,
            has_rim_data,
        })
    }

    /// A flattened `(n_theta, n_r)` copy low-passed along bearing (to [`RIM_SMOOTH_K`]) and averaged along radius (over [`RIM_SMOOTH_R`]).
    fn smoothed(&self) -> Vec<f64> {
        let n_r = self.n_r;
        let mut s = self.elevation.clone();
        let mut ring = vec![0.0; self.n_theta];
        for j in 0..n_r {
            for i in 0..self.n_theta {
                ring[i] = s[i * n_r + j];
            }
            crate::fft::lowpass_periodic(&mut ring, RIM_SMOOTH_K);
            for i in 0..self.n_theta {
                s[i * n_r + j] = ring[i];
            }
        }
        let w = (RIM_SMOOTH_R / self.radial_spacing).round() as usize;
        if w > 0 {
            let mut prefix = vec![0.0; n_r + 1];
            for row in s.chunks_exact_mut(n_r) {
                prefix[0] = 0.0;
                for (j, &v) in row.iter().enumerate() {
                    prefix[j + 1] = prefix[j] + v;
                }
                for (j, v) in row.iter_mut().enumerate() {
                    let (lo, hi) = (j.saturating_sub(w), (j + w).min(n_r - 1));
                    *v = (prefix[hi + 1] - prefix[lo]) / (hi + 1 - lo) as f64;
                }
            }
        }
        s
    }
}

/// Fill the NaN entries of a line by linear interpolation between its finite entries, holding the end values beyond them.
/// Returns false if no entry is finite.
fn fill_line(v: &mut [f64]) -> bool {
    let known: Vec<usize> = (0..v.len()).filter(|&j| v[j].is_finite()).collect();
    let (Some(&first), Some(&last)) = (known.first(), known.last()) else {
        return false;
    };
    for j in 0..first {
        v[j] = v[first];
    }
    for j in last + 1..v.len() {
        v[j] = v[last];
    }
    for pair in known.windows(2) {
        let (j0, j1) = (pair[0], pair[1]);
        for j in j0 + 1..j1 {
            v[j] = v[j0] + (v[j1] - v[j0]) * (j - j0) as f64 / (j1 - j0) as f64;
        }
    }
    true
}

/// A line sampled at `x` (in units of its spacing `dx`), linearly interpolated and held at its ends.
fn interpolate(line: &[f64], x: f64) -> f64 {
    let t = x.clamp(0.0, (line.len() - 1) as f64);
    let j = (t.floor() as usize).min(line.len() - 2);
    let f = t - j as f64;
    line[j] * (1.0 - f) + line[j + 1] * f
}

/// Largest azimuthal gap (radians) around the full circle among sorted bearing indices `rows`.
fn max_azimuthal_gap(theta: &[f64], rows: &[usize]) -> f64 {
    if rows.len() <= 1 {
        return std::f64::consts::TAU;
    }
    let mut gap = std::f64::consts::TAU - (theta[*rows.last().unwrap()] - theta[rows[0]]);
    for pair in rows.windows(2) {
        gap = gap.max(theta[pair[1]] - theta[pair[0]]);
    }
    gap
}

/// Solve the linear least-squares problem $\min_x \|A x - b\|_2$ ($m \ge p$) via column-pivoted Householder QR,
/// truncating numerical rank at `rtol * |R_{0,0}|`.
pub(super) fn qr_least_squares(mut a: Array2<f64>, mut b: Vec<f64>, rtol: f64) -> Option<Vec<f64>> {
    let (m, p) = a.dim();
    if m < p || b.len() != m || p == 0 {
        return None;
    }
    let mut perm: Vec<usize> = (0..p).collect();
    let mut v = vec![0.0_f64; m];
    let mut r_max = 0.0_f64;
    let mut rank = p;

    for k in 0..p {
        // Pivot on the remaining column with largest 2-norm
        let (best_j, best_norm2) = (k..p)
            .map(|j| {
                let norm2: f64 = (k..m).map(|i| a[[i, j]] * a[[i, j]]).sum();
                (j, norm2)
            })
            .max_by(|x, y| x.1.total_cmp(&y.1))?;
        let alpha = best_norm2.sqrt();
        if k == 0 {
            if !(alpha > rtol && alpha.is_finite()) {
                return None;
            }
            r_max = alpha;
        } else if !(alpha > rtol * r_max && alpha.is_finite()) {
            rank = k;
            break;
        }
        if best_j != k {
            perm.swap(k, best_j);
            for i in 0..m {
                a.swap((i, k), (i, best_j));
            }
        }

        let x0 = a[[k, k]];
        let sigma = if x0 >= 0.0 { -alpha } else { alpha };
        v[k] = x0 - sigma;
        for i in (k + 1)..m {
            v[i] = a[[i, k]];
        }
        let v_norm2: f64 = v[k..m].iter().map(|&val| val * val).sum();
        if v_norm2 > 0.0 {
            let two_over_v2 = 2.0 / v_norm2;
            a[[k, k]] = sigma;
            for i in (k + 1)..m {
                a[[i, k]] = 0.0;
            }
            for j in (k + 1)..p {
                let dot: f64 = (k..m).map(|i| v[i] * a[[i, j]]).sum();
                let tau = two_over_v2 * dot;
                for i in k..m {
                    a[[i, j]] -= tau * v[i];
                }
            }
            let dot_b: f64 = (k..m).map(|i| v[i] * b[i]).sum();
            let tau_b = two_over_v2 * dot_b;
            for i in k..m {
                b[i] -= tau_b * v[i];
            }
        }
    }

    let mut z = vec![0.0_f64; p];
    for i in (0..rank).rev() {
        let mut s = b[i];
        for j in (i + 1)..rank {
            s -= a[[i, j]] * z[j];
        }
        z[i] = s / a[[i, i]];
        if !z[i].is_finite() {
            return None;
        }
    }
    let mut x = vec![0.0_f64; p];
    for (j, &col) in perm.iter().enumerate() {
        x[col] = z[j];
    }
    Some(x)
}

/// The Fourier series of wavenumbers up to `kmax` fitted to `y` at the bearings `theta` (radians), robustly: points beyond
/// [`OUTLINE_CLIP`] robust standard deviations (`1.4826` times the median absolute residual) of the fit are dropped and the fit
/// repeated. Returns the coefficients (the mean, then the cosine and sine of each wavenumber).
fn robust_fourier_fit(theta: &[f64], y: &[f64], kmax: usize, min_sigma: f64) -> Option<Vec<f64>> {
    if theta.len() < 3 {
        return None;
    }
    let all_rows: Vec<usize> = (0..theta.len()).collect();
    if max_azimuthal_gap(theta, &all_rows) >= std::f64::consts::PI {
        return None;
    }
    let n_coef = 2 * kmax + 1;
    let design = Array2::from_shape_fn((theta.len(), n_coef), |(i, c)| match c {
        0 => 1.0,
        _ => {
            let k = c.div_ceil(2);
            if c % 2 == 1 {
                (k as f64 * theta[i]).cos()
            } else {
                (k as f64 * theta[i]).sin()
            }
        }
    });
    let mut keep = vec![true; theta.len()];
    let mut coef = None;
    for _ in 0..OUTLINE_ITERATIONS {
        let rows: Vec<usize> = (0..theta.len()).filter(|&i| keep[i]).collect();
        if rows.len() < 3 {
            break;
        }
        let max_gap = max_azimuthal_gap(theta, &rows);
        if max_gap >= std::f64::consts::PI {
            break;
        }
        let k_gap = if max_gap > 0.0 {
            (0.75 * std::f64::consts::PI / max_gap).floor() as usize
        } else {
            kmax
        };
        let k_active = kmax.min(rows.len().saturating_sub(1) / 4).min(k_gap);
        let active_cols = 2 * k_active + 1;
        if rows.len() < active_cols {
            break;
        }
        let a = Array2::from_shape_fn((rows.len(), active_cols), |(r, c)| design[[rows[r], c]]);
        let b: Vec<f64> = rows.iter().map(|&i| y[i]).collect();
        let c_active = qr_least_squares(a, b, 1e-12)?;
        let mut c = vec![0.0_f64; n_coef];
        c[..active_cols].copy_from_slice(&c_active);
        let residual: Vec<f64> = (0..theta.len())
            .map(|i| {
                let pred: f64 = (0..active_cols).map(|col| design[[i, col]] * c[col]).sum();
                pred - y[i]
            })
            .collect();
        let mut kept_abs: Vec<f64> = rows.iter().map(|&i| residual[i].abs()).collect();
        let sigma = (1.4826 * median(&mut kept_abs)).max(min_sigma);
        let new_keep: Vec<bool> = residual
            .iter()
            .map(|r| r.abs() <= OUTLINE_CLIP * sigma)
            .collect();
        coef = Some(c);
        if new_keep == keep {
            break;
        }
        let next_rows: Vec<usize> = (0..theta.len()).filter(|&i| new_keep[i]).collect();
        if max_azimuthal_gap(theta, &next_rows) >= std::f64::consts::PI {
            break;
        }
        keep = new_keep;
    }
    coef
}

/// Measure the rim crest, rim height and floor of a crater from the elevations (relative to its reference plane, m) of the faces
/// around it, their distances from its center (m) and bearings (radians clockwise from north).
///
/// `pix` is the typical size of the faces (m), `reference_radius` the radius of the crater when it formed (m), which sets the
/// grid and the range searched for the crest (so the measurement does not depend on earlier ones), and `multiring` starts the
/// search outside the ring scarp of a multiring basin.
pub fn measure_rim(
    elevation: &[f64],
    distance: &[f64],
    bearing: &[f64],
    pix: f64,
    reference_radius: f64,
    multiring: bool,
) -> Result<RimMeasurement> {
    measure_rim_with_outline(
        elevation,
        distance,
        bearing,
        pix,
        reference_radius,
        multiring,
    )
    .map(|(m, _)| m)
}

/// Measure the rim crest, rim height, floor elevation, and Fourier rim outline [`RimOutline`] of a crater.
pub fn measure_rim_with_outline(
    elevation: &[f64],
    distance: &[f64],
    bearing: &[f64],
    pix: f64,
    reference_radius: f64,
    multiring: bool,
) -> Result<(RimMeasurement, RimOutline)> {
    if !(reference_radius > 0.0 && reference_radius.is_finite() && pix > 0.0 && pix.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "the reference radius and face size must be positive and finite".into(),
        ));
    }
    if distance.len() != elevation.len() || bearing.len() != elevation.len() {
        return Err(CratermakerError::DimensionMismatch(
            "elevation, distance and bearing must have the same length".into(),
        ));
    }
    let grid =
        PolarGrid::new(elevation, distance, bearing, pix, reference_radius).ok_or_else(|| {
            CratermakerError::InvalidInput("no faces with data around the crater".into())
        })?;
    let valid: Vec<usize> = (0..grid.n_theta)
        .filter(|&i| grid.has_rim_data[i])
        .collect();
    if valid.is_empty() {
        return Err(CratermakerError::InvalidInput(
            "no faces around the rim".into(),
        ));
    }
    let smooth = grid.smoothed();
    let n_r = grid.n_r();
    let smooth_row = |i: usize| &smooth[i * n_r..(i + 1) * n_r];
    let j_search = (
        grid.bin(RIM_SEARCH.0),
        (grid.bin(RIM_SEARCH.1)).min(n_r - 1),
    );
    if j_search.0 > j_search.1 {
        return Err(CratermakerError::InvalidInput(
            "the grid does not reach the rim".into(),
        ));
    }

    // The typical crest radius and height, and the floor
    let j_max: Vec<usize> = valid
        .iter()
        .map(|&i| {
            let row = smooth_row(i);
            (j_search.0..=j_search.1)
                .max_by(|&a, &b| row[a].total_cmp(&row[b]))
                .unwrap()
        })
        .collect();
    let r_typ = median(&mut j_max.iter().map(|&j| grid.radius(j)).collect::<Vec<_>>());
    let z_crest = median(
        &mut valid
            .iter()
            .zip(&j_max)
            .map(|(&i, &j)| smooth_row(i)[j])
            .collect::<Vec<_>>(),
    );
    let j_floor = ((0.5 * r_typ / grid.radial_spacing).floor() as usize).min(n_r - 1);
    let z_floor = median(
        &mut valid
            .iter()
            .flat_map(|&i| smooth_row(i)[..=j_floor].iter().copied())
            .collect::<Vec<_>>(),
    );
    let level = z_floor + RIM_LEVEL * (z_crest - z_floor);

    // The crest at each bearing: the first point above the level that is the highest over the next RIM_AHEAD, at the vertex of
    // the parabola through it and its neighbors
    let start = if multiring {
        RIM_START_MULTIRING
    } else {
        RIM_START
    };
    let j0 = grid.bin(start * r_typ);
    let ahead = ((RIM_AHEAD * r_typ / grid.radial_spacing).round() as usize).max(1);
    let theta: Vec<f64> = valid
        .iter()
        .map(|&i| (i as f64 + 0.5) * TAU / grid.n_theta as f64)
        .collect();
    let log_crest: Vec<f64> = valid
        .iter()
        .zip(&j_max)
        .map(|(&i, &jm)| {
            let z = smooth_row(i);
            let crest = (j0..=j_search.1).find(|&j| {
                let top = z[j..=(j + ahead).min(n_r - 1)]
                    .iter()
                    .copied()
                    .fold(f64::NEG_INFINITY, f64::max);
                z[j] >= level && z[j] >= top
            });
            let j = crest.unwrap_or(jm);
            let mut s = grid.radius(j);
            if j > 0 && j + 1 < n_r {
                let curvature = z[j - 1] - 2.0 * z[j] + z[j + 1];
                if curvature < 0.0 {
                    s += (0.5 * (z[j - 1] - z[j + 1]) / curvature).clamp(-0.5, 0.5)
                        * grid.radial_spacing;
                }
            }
            s.max(0.5 * grid.radial_spacing).ln()
        })
        .collect();

    // The outline of the crest: at least four bearings per coefficient
    let kmax = KMAX_RIM.min(valid.len().saturating_sub(1) / 8);
    let coef = robust_fourier_fit(
        &theta,
        &log_crest,
        kmax,
        (0.5 * grid.radial_spacing).max(1e-9),
    )
    .ok_or_else(|| {
        CratermakerError::ConvergenceFailure("the outline of the rim could not be fitted".into())
    })?;
    let mut abs_ln_res: Vec<f64> = theta
        .iter()
        .zip(&log_crest)
        .map(|(&t, &lc)| {
            let mut pred = coef[0];
            for k in 1..=kmax {
                pred += coef[2 * k - 1] * (k as f64 * t).cos() + coef[2 * k] * (k as f64 * t).sin();
            }
            (lc - pred).abs()
        })
        .collect();
    let azimuthal_ln_rms = if abs_ln_res.is_empty() {
        0.0
    } else {
        1.4826 * median(&mut abs_ln_res)
    };
    let rim_outline = RimOutline {
        kmax,
        coef,
        azimuthal_ln_rms,
        n_valid_bearings: valid.len(),
    };

    // The mean profile in fractions of the crest radius, from the unsmoothed grid.
    // For bearings that are inliers of `rim_outline`, sample `rim_height` at that bearing's own
    // crest radius `s_i` so high-wavenumber rim meanders (e.g. RealMoon) are measured at their
    // true crest rather than down the flank; outlier bearings (e.g. a younger crater on the rim)
    // sample along the smooth outline `rim_outline.eval_scale(t)`.
    let outline_tol = OUTLINE_CLIP * azimuthal_ln_rms.max(0.5 * grid.radial_spacing).max(1e-9);
    let d_rho = grid.radial_spacing.max(0.005);
    let n_rho = (FLOOR_RHO / d_rho).floor() as usize + 1;
    let mut floor_profile = vec![0.0; n_rho];
    let mut rim_height = 0.0;
    for ((&i, &t), &lc) in valid.iter().zip(&theta).zip(&log_crest) {
        let crest = rim_outline.eval_scale(t);
        let crest_sample = if (lc - crest.ln()).abs() <= outline_tol {
            lc.exp()
        } else {
            crest
        };
        let row = grid.row(i);
        rim_height += interpolate(row, crest_sample / grid.radial_spacing);
        for (m, v) in floor_profile.iter_mut().enumerate() {
            *v += interpolate(row, m as f64 * d_rho * crest / grid.radial_spacing);
        }
    }
    let n = valid.len() as f64;
    for v in &mut floor_profile {
        *v /= n;
    }
    // Lightly average `floor_profile` across a ~0.04 R radial window so floor hummocks/pits on
    // textured complex craters average out rather than biasing `.min()` downward, while keeping
    // simple crater bowls unbiased.
    let w_floor = (0.04 / d_rho).round() as usize;
    let floor_elevation = if w_floor > 0 && floor_profile.len() > 2 * w_floor {
        (0..floor_profile.len())
            .map(|m| {
                let lo = m.saturating_sub(w_floor);
                let hi = (m + w_floor).min(floor_profile.len() - 1);
                floor_profile[lo..=hi].iter().sum::<f64>() / (hi - lo + 1) as f64
            })
            .fold(f64::INFINITY, f64::min)
    } else {
        floor_profile.iter().copied().fold(f64::INFINITY, f64::min)
    };
    let radius = reference_radius * rim_outline.coef[0].exp();
    let rim_height = rim_height / n;
    if !(radius > 0.0
        && radius.is_finite()
        && rim_height.is_finite()
        && floor_elevation.is_finite())
    {
        return Err(CratermakerError::ConvergenceFailure(
            "non-finite or non-positive rim measurement".into(),
        ));
    }
    Ok((
        RimMeasurement {
            radius,
            rim_height,
            floor_elevation,
        },
        rim_outline,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::morphology::basicmoon::{
        BasicMoonCrater, MorphometryOverrides, MorphometrySettings, basicmoon_profile_one,
        sample_basicmoon_morphometry,
    };

    /// The nominal basic crater of the given diameter (m) and type.
    fn nominal(diameter: f64, morphology_type: &str) -> BasicMoonCrater {
        let settings = MorphometrySettings {
            valid_d_min: 0.0,
            valid_d_max: f64::INFINITY,
            compute_nominal: true,
            conserve_volume: true,
            peak_in_profile: true,
            ejecta_truncation: 20.0,
            transition_diameter: crate::scaling::LUNAR_TRANSITION_DIAMETER,
        };
        sample_basicmoon_morphometry(
            diameter,
            morphology_type,
            &settings,
            &MorphometryOverrides::default(),
            0,
        )
        .crater(diameter, morphology_type)
    }

    /// The radius of the highest point of a crater's profile, its height there, and its lowest point within half that radius.
    fn profile_crest(crater: &BasicMoonCrater) -> (f64, f64, f64) {
        let z = |r: f64| basicmoon_profile_one(r, 0.0, crater, true, true);
        let rs: Vec<f64> = (0..30000)
            .map(|i| i as f64 * 1.5e-4 * crater.radius)
            .collect();
        let crest = rs
            .iter()
            .copied()
            .max_by(|&a, &b| z(a).total_cmp(&z(b)))
            .unwrap();
        let floor = rs
            .iter()
            .filter(|&&r| r <= 0.5 * crest)
            .map(|&r| z(r))
            .fold(f64::INFINITY, f64::min);
        (crest, z(crest), floor)
    }

    /// The elevations, distances and bearings of faces on a square lattice of spacing `pix` out to [`TAG_EXTENT`] reference radii, with
    /// the elevation of the crater's profile plus `extra(r, bearing)`.
    fn faces(
        crater: &BasicMoonCrater,
        reference_radius: f64,
        pix: f64,
        extra: impl Fn(f64, f64) -> f64,
    ) -> [Vec<f64>; 3] {
        let n = (TAG_EXTENT * reference_radius / pix).ceil() as i64;
        let [mut z, mut d, mut b] = [Vec::new(), Vec::new(), Vec::new()];
        for ix in -n..=n {
            for iy in -n..=n {
                let (x, y) = (ix as f64 * pix, iy as f64 * pix);
                let r = x.hypot(y);
                if r <= TAG_EXTENT * reference_radius {
                    let bearing = x.atan2(y).rem_euclid(TAU);
                    z.push(basicmoon_profile_one(r, 0.0, crater, true, true) + extra(r, bearing));
                    d.push(r);
                    b.push(bearing);
                }
            }
        }
        [z, d, b]
    }

    #[test]
    fn fresh_craters_are_measured_at_their_crest() {
        for (diameter, morphology_type) in [(2e3, "simple"), (40e3, "complex")] {
            let crater = nominal(diameter, morphology_type);
            let (crest, height, floor) = profile_crest(&crater);
            let relief = height - floor;
            for faces_across in [200.0, 40.0, 12.0] {
                let pix = diameter / faces_across;
                let [z, d, b] = faces(&crater, crater.radius, pix, |_, _| 0.0);
                let m = measure_rim(&z, &d, &b, pix, crater.radius, false).unwrap();
                let label = format!("{morphology_type} D={diameter} pix={pix}");
                assert!(
                    (m.radius - crest).abs() < (0.01 * crest).max(0.25 * pix),
                    "{label}: radius {} vs {crest}",
                    m.radius
                );
                assert!(
                    (m.rim_height - height).abs() < 0.05 * relief,
                    "{label}: rim {} vs {height}",
                    m.rim_height
                );
                assert!(
                    (m.floor_elevation - floor).abs() < 0.05 * relief,
                    "{label}: floor {} vs {floor}",
                    m.floor_elevation
                );
            }
        }
    }

    #[test]
    fn a_widened_crater_is_measured_at_its_new_crest() {
        // A crater 1.2 times wider than its original radius is measured at its own crest
        let original = 1e3;
        let crater = nominal(2.4e3, "simple");
        let (crest, _, _) = profile_crest(&crater);
        let [z, d, b] = faces(&crater, original, 10.0, |_, _| 0.0);
        let m = measure_rim(&z, &d, &b, 10.0, original, false).unwrap();
        assert!(
            (m.radius / crest - 1.0).abs() < 0.01,
            "radius {} vs {crest}",
            m.radius
        );
    }

    #[test]
    fn high_ground_beyond_the_rim_is_ignored() {
        // A younger crater on the rim (its rim and ejecta, outside its interior, keep the older crater's tags) does not move
        // the crest
        let crater = nominal(2e3, "simple");
        let (crest, _, _) = profile_crest(&crater);
        let young = nominal(400.0, "simple");
        let (cx, cy) = (1.1 * crest * 1.0f64.sin(), 1.1 * crest * 1.0f64.cos());
        let on_rim = |r: f64, t: f64| {
            let dr = (r * t.sin() - cx).hypot(r * t.cos() - cy);
            basicmoon_profile_one(dr, 0.0, &young, true, true)
        };
        let [z, d, b] = faces(&crater, crater.radius, 10.0, on_rim);
        let m = measure_rim(&z, &d, &b, 10.0, crater.radius, false).unwrap();
        assert!(
            (m.radius / crest - 1.0).abs() < 0.01,
            "radius {} vs {crest}",
            m.radius
        );
    }

    #[test]
    fn missing_faces_are_an_error() {
        assert!(measure_rim(&[], &[], &[], 10.0, 1000.0, false).is_err());
    }

    #[test]
    fn partial_arc_faces_remain_well_conditioned() {
        let crater = nominal(40e3, "complex");
        let (crest, height, floor) = profile_crest(&crater);
        let relief = height - floor;
        let pix = 500.0;
        let [z_all, d_all, b_all] = faces(&crater, crater.radius, pix, |_, _| 0.0);

        // 1. A single-sided sliver (< 180 deg, e.g. uncounted offside crater) is rejected rather than extrapolated
        let (mut z_one, mut d_one, mut b_one) = (Vec::new(), Vec::new(), Vec::new());
        for ((&zi, &di), &bi) in z_all.iter().zip(&d_all).zip(&b_all) {
            if bi <= std::f64::consts::FRAC_PI_3 {
                z_one.push(zi);
                d_one.push(di);
                b_one.push(bi);
            }
        }
        assert!(measure_rim(&z_one, &d_one, &b_one, pix, crater.radius, false).is_err());

        // 2. A crater with a large missing sector (120 deg gap, 240 deg present) remains well-conditioned and accurate
        let (mut z, mut d, mut b) = (Vec::new(), Vec::new(), Vec::new());
        for ((zi, di), bi) in z_all.into_iter().zip(d_all).zip(b_all) {
            if bi <= 4.0 * std::f64::consts::FRAC_PI_3 {
                z.push(zi);
                d.push(di);
                b.push(bi);
            }
        }
        let m = measure_rim(&z, &d, &b, pix, crater.radius, false).unwrap();
        assert!(
            (m.radius - crest).abs() < 0.02 * crest,
            "radius {} vs {crest}",
            m.radius
        );
        assert!(
            (m.rim_height - height).abs() < 0.05 * relief,
            "{}: rim {} vs {height}",
            m.radius,
            m.rim_height
        );
        assert!(
            (m.floor_elevation - floor).abs() < 0.05 * relief,
            "floor {} vs {floor}",
            m.floor_elevation
        );
    }
}
