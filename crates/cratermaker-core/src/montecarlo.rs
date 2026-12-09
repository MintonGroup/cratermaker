//! Monte Carlo sampling of crater populations: diameters and formation times from a production function tabulated in
//! diameter and time ([`ProductionTable`]), diameters from a cumulative size-frequency distribution, and impact locations
//! within mesh faces.
//!
//! Every function draws from the generator it is given, so a simulation's draws come from its one stream
//! ([`crate::rng`]) whichever language calls them.

use crate::math::{geomspace, linspace};
use crate::rng::{self, sample_weighted, uniform, weighted_sampler};
use crate::surface::grid::unit_xyz_to_lonlat_deg_ugrid;
use crate::{CratermakerError, Result};
use ndarray::{Array2, ArrayView2};
use rand::Rng;
use rand_distr::weighted::WeightedIndex;

/// Diameters drawn from a cumulative size-frequency distribution.
///
/// The distribution is tabulated as the cumulative number `cumulative[i]` of objects larger than `diameters[i]` (the
/// table may be in any order of diameter; the cumulative number must not decrease as the diameter decreases). The
/// diameters are drawn between the smallest and largest tabulated diameter, by inverting the distribution with
/// interpolation that is linear in log(N) and log(D), so that a power law is sampled exactly.
///
/// # Arguments
///
/// * `rng` - The generator to draw from (one uniform deviate per diameter).
/// * `diameters` - The tabulated diameters (positive, at least two).
/// * `cumulative` - The cumulative number larger than each diameter (positive).
/// * `n` - The number of diameters to draw.
pub fn sample_diameters<R: Rng + ?Sized>(
    rng: &mut R,
    diameters: &[f64],
    cumulative: &[f64],
    n: usize,
) -> Result<Vec<f64>> {
    if diameters.len() != cumulative.len() {
        return Err(CratermakerError::DimensionMismatch(
            "diameters and cumulative must have the same length".into(),
        ));
    }
    if diameters.len() < 2 {
        return Err(CratermakerError::InvalidInput(
            "the distribution must be tabulated at two or more diameters".into(),
        ));
    }
    if diameters.iter().any(|&d| !(d > 0.0 && d.is_finite())) {
        return Err(CratermakerError::InvalidInput(
            "All values in diameters must be positive".into(),
        ));
    }
    if cumulative.iter().any(|&c| !(c > 0.0 && c.is_finite())) {
        return Err(CratermakerError::InvalidInput(
            "All values in cumulative counts must be non-negative".into(),
        ));
    }
    // Sort by decreasing diameter, so the cumulative number increases along the table
    let mut order: Vec<usize> = (0..diameters.len()).collect();
    order.sort_by(|&a, &b| diameters[b].total_cmp(&diameters[a]));
    let log_d: Vec<f64> = order.iter().map(|&i| diameters[i].ln()).collect();
    let total = cumulative[order[order.len() - 1]];
    let log_c: Vec<f64> = order
        .iter()
        .map(|&i| (cumulative[i] / total).ln())
        .collect();
    if log_c.windows(2).any(|w| w[1] < w[0]) {
        return Err(CratermakerError::InvalidInput(
            "The CDF must be monotonically increasing with decreasing diameter.".into(),
        ));
    }
    let c_min = log_c[0].exp();
    let last = log_c.len() - 1;
    Ok((0..n)
        .map(|_| {
            let lu = uniform(rng, c_min, 1.0).ln();
            // The table interval that holds lu: log_c[k - 1] <= lu < log_c[k]
            let k = log_c.partition_point(|&c| c <= lu).clamp(1, last);
            let span = log_c[k] - log_c[k - 1];
            let f = if span > 0.0 {
                (lu - log_c[k - 1]) / span
            } else {
                0.0
            };
            (log_d[k - 1] + f * (log_d[k] - log_d[k - 1])).exp()
        })
        .collect())
}

/// The number of time steps of the grid on which a production function is tabulated for sampling.
pub const POPULATION_TIME_STEPS: usize = 1000;

/// The number of diameters of the grid on which a production function is tabulated for sampling.
pub const POPULATION_DIAMETERS: usize = 50;

/// The grids on which a production function is tabulated for sampling a population formed between `time_start` and
/// `time_end` (My before present) with diameters between `dmin` and `dmax`: [`POPULATION_TIME_STEPS`] equal steps of time
/// from `time_end` to `time_start`, and [`POPULATION_DIAMETERS`] diameters evenly spaced in log(D) from `dmin` to `dmax`.
pub fn population_grids(
    time_start: f64,
    time_end: f64,
    dmin: f64,
    dmax: f64,
) -> Result<(Vec<f64>, Vec<f64>)> {
    if !time_start.is_finite() || !time_end.is_finite() || time_start <= time_end {
        return Err(CratermakerError::InvalidInput(format!(
            "time_start ({time_start}) must be finite and greater than time_end ({time_end})"
        )));
    }
    if !(dmin > 0.0 && dmax > dmin && dmax.is_finite()) {
        return Err(CratermakerError::InvalidInput(format!(
            "Diameter range invalid: ({dmin}, {dmax})"
        )));
    }
    let times = linspace(time_end, time_start, POPULATION_TIME_STEPS + 1);
    let diameters = geomspace(dmin, dmax, POPULATION_DIAMETERS);
    Ok((times, diameters))
}

/// A diameter range that spans the given diameters with a margin of 2% on each side, for [`population_grids`] when
/// drawing the formation times of craters of known diameters ([`ProductionTable::sample_times`]).
pub fn spanning_diameter_range(diameters: &[f64]) -> Result<(f64, f64)> {
    let lo = diameters.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = diameters.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    if !(lo > 0.0 && hi.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "diameters must be positive and finite".into(),
        ));
    }
    Ok((lo / 1.02, hi * 1.02))
}

/// A production function tabulated in time and diameter, from which crater populations are drawn.
///
/// `cumulative[[k, j]]` is the number of craters per unit area larger than `diameters[j]` formed in step `k` of the time
/// grid, between `times[k]` and `times[k + 1]`. The size distribution may differ from step to step, so the production
/// function need not be separable into a size distribution and a chronology.
pub struct ProductionTable {
    times: Vec<f64>,
    log_d: Vec<f64>,
    cumulative: Array2<f64>,
}

impl ProductionTable {
    /// A table from an increasing time grid (`n + 1` times, in any units), an increasing diameter grid (`m` diameters,
    /// positive), and the cumulative numbers (`n` by `m`, non-negative and not increasing with diameter).
    pub fn new(times: Vec<f64>, diameters: &[f64], cumulative: Array2<f64>) -> Result<Self> {
        let (n, m) = cumulative.dim();
        if times.len() != n + 1 || diameters.len() != m {
            return Err(CratermakerError::DimensionMismatch(format!(
                "the table of cumulative numbers ({n} by {m}) must have one row per time step ({} times) and one column \
                 per diameter ({} diameters)",
                times.len(),
                diameters.len()
            )));
        }
        if n < 1 || m < 2 {
            return Err(CratermakerError::InvalidInput(
                "the table needs at least one time step and two diameters".into(),
            ));
        }
        if times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|w| w[1] <= w[0]) {
            return Err(CratermakerError::InvalidInput(
                "times must be strictly increasing".into(),
            ));
        }
        if diameters.iter().any(|&d| !(d > 0.0 && d.is_finite()))
            || diameters.windows(2).any(|w| w[1] <= w[0])
        {
            return Err(CratermakerError::InvalidInput(
                "diameters must be positive and strictly increasing".into(),
            ));
        }
        if cumulative.iter().any(|&c| !(c >= 0.0 && c.is_finite())) {
            return Err(CratermakerError::InvalidInput(
                "the cumulative numbers must be finite and non-negative".into(),
            ));
        }
        if cumulative
            .rows()
            .into_iter()
            .any(|row| row.iter().zip(row.iter().skip(1)).any(|(a, b)| b > a))
        {
            return Err(CratermakerError::InvalidInput(
                "the cumulative number must not increase with diameter".into(),
            ));
        }
        Ok(Self {
            times,
            log_d: diameters.iter().map(|d| d.ln()).collect(),
            cumulative,
        })
    }

    /// A random population formed on `area`: the number of craters with diameters within the grid is drawn from a Poisson
    /// distribution, then each crater's time step is chosen with probability proportional to the number formed in it, its
    /// diameter from the size distribution of that step, and its time uniformly within the step (three uniform deviates
    /// per crater). Returns the diameters and times, sorted from oldest (largest time) to youngest.
    pub fn sample<R: Rng + ?Sized>(&self, rng: &mut R, area: f64) -> Result<(Vec<f64>, Vec<f64>)> {
        if !(area >= 0.0 && area.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "area must be finite and non-negative, got {area}"
            )));
        }
        let last = self.log_d.len() - 1;
        let weights: Vec<f64> = self
            .cumulative
            .rows()
            .into_iter()
            .map(|row| row[0] - row[last])
            .collect();
        let n = rng::poisson(rng, weights.iter().sum::<f64>() * area)? as usize;
        if n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let sampler = weighted_sampler(&weights)?;
        let mut population: Vec<(f64, f64)> = (0..n)
            .map(|_| {
                let k = sample_weighted(rng, &sampler);
                let row = self.cumulative.row(k);
                let target = row[last] + rng::random(rng) * (row[0] - row[last]);
                let d = self.invert(k, target);
                (d, uniform(rng, self.times[k], self.times[k + 1]))
            })
            .collect();
        population.sort_by(|a, b| b.1.total_cmp(&a.1));
        Ok(population.into_iter().unzip())
    }

    /// Formation times of craters of the given diameters (within the diameter grid): for each, a time step is chosen with
    /// probability proportional to the number of craters of that diameter formed in it (the difference of the cumulative
    /// numbers across the diameter interval that holds it), and a time uniformly within the step (two uniform deviates
    /// per crater). The times are in the order of the diameters.
    pub fn sample_times<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        diameters: &[f64],
    ) -> Result<Vec<f64>> {
        let last = self.log_d.len() - 1;
        let (lo, hi) = (self.log_d[0].exp(), self.log_d[last].exp());
        let mut samplers: Vec<Option<WeightedIndex<f64>>> = vec![None; last];
        diameters
            .iter()
            .map(|&d| {
                if !(d >= lo && d <= hi) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "diameter {d} is outside the table ({lo}, {hi})"
                    )));
                }
                let j = self
                    .log_d
                    .partition_point(|&x| x <= d.ln())
                    .saturating_sub(1)
                    .min(last - 1);
                if samplers[j].is_none() {
                    let w: Vec<f64> = self
                        .cumulative
                        .rows()
                        .into_iter()
                        .map(|row| row[j] - row[j + 1])
                        .collect();
                    let sampler = weighted_sampler(&w).map_err(|_| {
                        CratermakerError::InvalidInput(format!(
                            "no craters of diameter {d} form between the times"
                        ))
                    })?;
                    samplers[j] = Some(sampler);
                }
                let k = sample_weighted(rng, samplers[j].as_ref().unwrap());
                Ok(uniform(rng, self.times[k], self.times[k + 1]))
            })
            .collect()
    }

    /// The diameter larger than which `target` craters formed in step `k`, interpolated linearly in log(N) and log(D) (so
    /// that a power law is exact), or linearly in N where the larger diameter of the interval has no craters.
    fn invert(&self, k: usize, target: f64) -> f64 {
        let row = self.cumulative.row(k);
        if let Some(r) = row.as_slice() {
            return invert_decreasing_1d(&self.log_d, r, target);
        }
        let last = self.log_d.len() - 1;
        let first_below = row.iter().position(|&c| c < target).unwrap_or(last + 1);
        let j = first_below.saturating_sub(1).min(last - 1);
        let (c0, c1) = (row[j], row[j + 1]);
        let f = if c0 <= c1 {
            0.0
        } else if c1 > 0.0 {
            let (l0, l1) = (c0.ln(), c1.ln());
            (target.ln() - l0) / (l1 - l0)
        } else {
            (c0 - target) / (c0 - c1)
        };
        (self.log_d[j] + f.clamp(0.0, 1.0) * (self.log_d[j + 1] - self.log_d[j])).exp()
    }
}

/// Invert a non-increasing 1D cumulative distribution `row` tabulated at increasing `log_d = ln(diameters)`
/// using lazy log-log interpolation on the bracketing interval (or linear fallback when `c1 == 0`).
#[inline]
pub(crate) fn invert_decreasing_1d(log_d: &[f64], row: &[f64], target: f64) -> f64 {
    let last = log_d.len() - 1;
    let first_below = row.partition_point(|&c| c >= target);
    let j = first_below.saturating_sub(1).min(last - 1);
    let (c0, c1) = (row[j], row[j + 1]);
    let f = if c0 <= c1 {
        0.0
    } else if c1 > 0.0 {
        let (l0, l1) = (c0.ln(), c1.ln());
        (target.ln() - l0) / (l1 - l0)
    } else {
        (c0 - target) / (c0 - c1)
    };
    (log_d[j] + f.clamp(0.0, 1.0) * (log_d[j + 1] - log_d[j])).exp()
}

/// Random locations, uniform in area, within mesh faces.
///
/// Each face is split into a fan of triangles from its first node, a triangle is chosen with probability proportional
/// to its (planar) area, and a point is drawn uniformly within it; the point is projected onto the sphere. Three
/// uniform deviates are drawn per face.
///
/// # Arguments
///
/// * `rng` - The generator to draw from.
/// * `face_node_connectivity` - The nodes of each face, padded with negative values.
/// * `node_x`, `node_y`, `node_z` - The Cartesian coordinates of the nodes.
/// * `faces` - The faces to draw a location in (repeats allowed).
///
/// # Returns
///
/// The longitude (in [-180, 180)) and latitude of each location, in degrees.
pub fn random_locations_on_faces<R: Rng + ?Sized>(
    rng: &mut R,
    face_node_connectivity: ArrayView2<'_, i64>,
    node_x: &[f64],
    node_y: &[f64],
    node_z: &[f64],
    faces: &[usize],
) -> Result<(Vec<f64>, Vec<f64>)> {
    let n_node = node_x.len();
    if node_y.len() != n_node || node_z.len() != n_node {
        return Err(CratermakerError::DimensionMismatch(
            "node_x, node_y, and node_z must have equal lengths".into(),
        ));
    }
    let n_face = face_node_connectivity.nrows();
    let mut lon = Vec::with_capacity(faces.len());
    let mut lat = Vec::with_capacity(faces.len());
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    let mut cum_area: Vec<f64> = Vec::new();
    for &face in faces {
        if face >= n_face {
            return Err(CratermakerError::IndexOutOfBounds(format!(
                "face index {face} is out of range (the mesh has {n_face} faces)"
            )));
        }
        vertices.clear();
        for &node in face_node_connectivity.row(face).iter().filter(|&&j| j >= 0) {
            let j = node as usize;
            if j >= n_node {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "node index {j} on face {face} is out of range (the mesh has {n_node} nodes)"
                )));
            }
            vertices.push([node_x[j], node_y[j], node_z[j]]);
        }
        if vertices.len() < 3 {
            return Err(CratermakerError::InvalidInput(format!(
                "face {face} has fewer than three nodes"
            )));
        }
        let u = [rng::random(rng), rng::random(rng), rng::random(rng)];
        // Fan triangles (0, j, j + 1) and their cumulative areas
        cum_area.clear();
        let mut total = 0.0;
        for j in 1..vertices.len() - 1 {
            total += triangle_area(vertices[0], vertices[j], vertices[j + 1]);
            cum_area.push(total);
        }
        let target = u[0] * total;
        let t = cum_area
            .partition_point(|&c| c < target)
            .min(cum_area.len() - 1);
        let (v0, v1, v2) = (vertices[0], vertices[t + 1], vertices[t + 2]);
        let (mut r1, mut r2) = (u[1], u[2]);
        if r1 + r2 > 1.0 {
            (r1, r2) = (1.0 - r1, 1.0 - r2);
        }
        let r0 = 1.0 - r1 - r2;
        let p: [f64; 3] = std::array::from_fn(|k| r0 * v0[k] + r1 * v1[k] + r2 * v2[k]);
        let norm = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        let (lo, la) = unit_xyz_to_lonlat_deg_ugrid(p[0] / norm, p[1] / norm, p[2] / norm);
        lon.push(lo);
        lat.push(la);
    }
    Ok((lon, lat))
}

#[inline]
fn triangle_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    let (u, v) = (
        [b[0] - a[0], b[1] - a[1], b[2] - a[2]],
        [c[0] - a[0], c[1] - a[1], c[2] - a[2]],
    );
    let cross = [
        u[1] * v[2] - u[2] * v[1],
        u[2] * v[0] - u[0] * v[2],
        u[0] * v[1] - u[1] * v[0],
    ];
    0.5 * (cross[0] * cross[0] + cross[1] * cross[1] + cross[2] * cross[2]).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::new_rng;
    use ndarray::array;

    #[test]
    fn diameters_follow_a_power_law() {
        // N(>D) = D^-2 between 1 and 100: the fraction larger than 10 is (10^-2 - 100^-2) / (1 - 100^-2)
        let d: Vec<f64> = (0..=20).map(|i| 10f64.powf(i as f64 / 10.0)).collect();
        let c: Vec<f64> = d.iter().map(|x| x.powi(-2)).collect();
        let mut rng = new_rng(Some(3), 0);
        let s = sample_diameters(&mut rng, &d, &c, 200_000).unwrap();
        assert!(s.iter().all(|&x| (1.0..=100.0).contains(&x)));
        let frac = s.iter().filter(|&&x| x > 10.0).count() as f64 / s.len() as f64;
        let expected = (1e-2 - 1e-4) / (1.0 - 1e-4);
        assert!((frac - expected).abs() < 1e-3, "{frac} vs {expected}");
    }

    #[test]
    fn diameters_reject_bad_tables() {
        let mut rng = new_rng(Some(3), 0);
        assert!(sample_diameters(&mut rng, &[1.0, 2.0], &[1.0, -1.0], 1).is_err());
        assert!(sample_diameters(&mut rng, &[1.0, 2.0], &[0.5, 1.0], 1).is_err()); // more objects larger than 2 than 1
    }

    /// A table of the power law N(>D) = D^slope per unit time between D = 1 and 100 over times 0 to 100, at the rate
    /// `rate(t)`, with a slope that steepens from -2 (time 0) to -2 - `slope_change` (time 100)
    fn power_law_table(rate: impl Fn(f64) -> f64, slope_change: f64) -> ProductionTable {
        let (t, d) = population_grids(100.0, 0.0, 1.0, 100.0).unwrap();
        let mut c = Array2::zeros((t.len() - 1, d.len()));
        for k in 0..t.len() - 1 {
            let tm = 0.5 * (t[k] + t[k + 1]);
            let slope = -2.0 - slope_change * tm / 100.0;
            for j in 0..d.len() {
                c[[k, j]] = rate(tm) * (t[k + 1] - t[k]) * d[j].powf(slope);
            }
        }
        ProductionTable::new(t, &d, c).unwrap()
    }

    #[test]
    fn populations_follow_the_production_rate() {
        // A constant rate: times uniform over [0, 100], sorted from oldest to youngest, and diameters on the power law
        let table = power_law_table(|_| 1.0, 0.0);
        let mut rng = new_rng(Some(5), 0);
        let area = 2e3;
        let (d, t) = table.sample(&mut rng, area).unwrap();
        let expected = 100.0 * area * (1.0 - 1e-4);
        assert!(
            ((d.len() as f64) - expected).abs() < 5.0 * expected.sqrt(),
            "{} vs {expected}",
            d.len()
        );
        assert!(t.windows(2).all(|w| w[0] >= w[1]));
        let young = t.iter().filter(|&&x| x < 20.0).count() as f64 / t.len() as f64;
        assert!((young - 0.2).abs() < 0.005, "{young}");
        let frac = d.iter().filter(|&&x| x > 10.0).count() as f64 / d.len() as f64;
        assert!(
            (frac - (1e-2 - 1e-4) / (1.0 - 1e-4)).abs() < 1.5e-3,
            "{frac}"
        );
        // A rate that rises with age (cumulative t^2): the fraction younger than 50 is 1/4
        let (_, t) = power_law_table(|t| t, 0.0).sample(&mut rng, 40.0).unwrap();
        let young = t.iter().filter(|&&x| x < 50.0).count() as f64 / t.len() as f64;
        assert!((young - 0.25).abs() < 0.005, "{young}");
    }

    #[test]
    fn the_size_distribution_can_change_with_time() {
        // The slope steepens from -2 (young) to -3 (old), so large craters are younger on average than small ones
        let table = power_law_table(|_| 1.0, 1.0);
        let mut rng = new_rng(Some(9), 0);
        let (d, t) = table.sample(&mut rng, 3e3).unwrap();
        let mean_age = |keep: &dyn Fn(f64) -> bool| {
            let v: Vec<f64> = d
                .iter()
                .zip(&t)
                .filter(|(d, _)| keep(**d))
                .map(|(_, t)| *t)
                .collect();
            v.iter().sum::<f64>() / v.len() as f64
        };
        let (small, large) = (mean_age(&|d| d < 1.5), mean_age(&|d| d > 10.0));
        assert!(large < small - 10.0, "large {large} small {small}");
        // Times drawn for given diameters follow the same dependence
        let small_t = table.sample_times(&mut rng, &[1.2; 20_000]).unwrap();
        let large_t = table.sample_times(&mut rng, &[30.0; 20_000]).unwrap();
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        assert!(
            (mean(&small_t) - small).abs() < 2.0,
            "{} vs {small}",
            mean(&small_t)
        );
        assert!(mean(&large_t) < mean(&small_t) - 10.0);
    }

    #[test]
    fn tables_are_checked() {
        let (t, d) = population_grids(1.0, 0.0, 1.0, 10.0).unwrap();
        let rising = Array2::from_shape_fn((t.len() - 1, d.len()), |(_, j)| j as f64);
        assert!(ProductionTable::new(t.clone(), &d, rising).is_err());
        let zeros = Array2::zeros((POPULATION_TIME_STEPS, POPULATION_DIAMETERS));
        assert!(ProductionTable::new(t.clone(), &d[1..], zeros.clone()).is_err());
        assert!(population_grids(0.0, 1.0, 1.0, 10.0).is_err());
        // A population with no craters in the grid is empty
        let empty = ProductionTable::new(t, &d, zeros).unwrap();
        assert_eq!(
            empty.sample(&mut new_rng(Some(1), 0), 1.0).unwrap().0.len(),
            0
        );
    }

    #[test]
    fn locations_lie_within_their_face() {
        // A square face around the +x axis (lon 0, lat 0), spanning about +-10 degrees
        let h = 10f64.to_radians().tan();
        let (x, y, z) = (
            vec![1.0, 1.0, 1.0, 1.0],
            vec![-h, h, h, -h],
            vec![-h, -h, h, h],
        );
        let conn = array![[0i64, 1, 2, 3, i64::MIN]];
        let mut rng = new_rng(Some(8), 0);
        let (lon, lat) =
            random_locations_on_faces(&mut rng, conn.view(), &x, &y, &z, &[0; 5000]).unwrap();
        assert!(lon.iter().chain(&lat).all(|v| v.abs() < 10.0 + 1e-9));
        let mean_lon = lon.iter().sum::<f64>() / lon.len() as f64;
        assert!(mean_lon.abs() < 0.3, "{mean_lon}");
    }
}
