//! Monte Carlo sampling of crater populations: diameters from a cumulative size-frequency distribution, formation
//! times from a chronology, and impact locations within mesh faces.
//!
//! Every function draws from the generator it is given, so a simulation's draws come from its one stream
//! ([`crate::rng`]) whichever language calls them.

use crate::rng::{self, uniform, weighted_index, weights_to_cdf};
use crate::surface::grid::unit_xyz_to_lonlat_deg_ugrid;
use ndarray::ArrayView2;
use rand::Rng;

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
pub fn sample_diameters<R: Rng + ?Sized>(rng: &mut R, diameters: &[f64], cumulative: &[f64], n: usize) -> Result<Vec<f64>, String> {
    if diameters.len() != cumulative.len() {
        return Err("diameters and cumulative must have the same length".into());
    }
    if diameters.len() < 2 {
        return Err("the distribution must be tabulated at two or more diameters".into());
    }
    if diameters.iter().any(|&d| !(d > 0.0 && d.is_finite())) {
        return Err("All values in the 'diameters' argument must be positive".into());
    }
    if cumulative.iter().any(|&c| !(c > 0.0 && c.is_finite())) {
        return Err("All values in the 'cdf' argument must be positive".into());
    }
    // Sort by decreasing diameter, so the cumulative number increases along the table
    let mut order: Vec<usize> = (0..diameters.len()).collect();
    order.sort_by(|&a, &b| diameters[b].total_cmp(&diameters[a]));
    let log_d: Vec<f64> = order.iter().map(|&i| diameters[i].ln()).collect();
    let total = cumulative[order[order.len() - 1]];
    let log_c: Vec<f64> = order.iter().map(|&i| (cumulative[i] / total).ln()).collect();
    if log_c.windows(2).any(|w| w[1] < w[0]) {
        return Err("The CDF must be monotonically increasing with decreasing diameter.".into());
    }
    let c_min = log_c[0].exp();
    let last = log_c.len() - 1;
    Ok((0..n)
        .map(|_| {
            let lu = uniform(rng, c_min, 1.0).ln();
            // The table interval that holds lu: log_c[k - 1] <= lu < log_c[k]
            let k = log_c.partition_point(|&c| c <= lu).clamp(1, last);
            let span = log_c[k] - log_c[k - 1];
            let f = if span > 0.0 { (lu - log_c[k - 1]) / span } else { 0.0 };
            (log_d[k - 1] + f * (log_d[k] - log_d[k - 1])).exp()
        })
        .collect())
}

/// Formation times drawn from a chronology.
///
/// `times` is an increasing grid of times (ages, in My before present) spanning the interval, and `cumulative[i]` is the
/// number of craters produced between `times[0]` and `times[i]` (in any units: only differences matter). Each time is
/// drawn by choosing a step of the grid with probability proportional to the production in it, then a time uniformly
/// within that step (two uniform deviates per time).
pub fn sample_times<R: Rng + ?Sized>(rng: &mut R, times: &[f64], cumulative: &[f64], n: usize) -> Result<Vec<f64>, String> {
    if times.len() != cumulative.len() {
        return Err("times and cumulative must have the same length".into());
    }
    if times.len() < 2 {
        return Err("the chronology must be tabulated at two or more times".into());
    }
    if times.windows(2).any(|w| w[1] <= w[0]) {
        return Err("times must be strictly increasing".into());
    }
    let steps: Vec<f64> = cumulative.windows(2).map(|w| w[1] - w[0]).collect();
    if steps.iter().any(|&s| s < 0.0) {
        return Err("the cumulative production must not decrease with age".into());
    }
    let cdf = weights_to_cdf(&steps).map_err(|e| format!("no craters are produced over the interval ({e})"))?;
    Ok((0..n)
        .map(|_| {
            let k = weighted_index(rng, &cdf);
            uniform(rng, times[k], times[k + 1])
        })
        .collect())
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
) -> Result<(Vec<f64>, Vec<f64>), String> {
    let n_face = face_node_connectivity.nrows();
    let mut lon = Vec::with_capacity(faces.len());
    let mut lat = Vec::with_capacity(faces.len());
    let mut vertices: Vec<[f64; 3]> = Vec::new();
    let mut cum_area: Vec<f64> = Vec::new();
    for &face in faces {
        if face >= n_face {
            return Err(format!("face index {face} is out of range (the mesh has {n_face} faces)"));
        }
        vertices.clear();
        for &node in face_node_connectivity.row(face).iter().filter(|&&j| j >= 0) {
            let j = node as usize;
            vertices.push([node_x[j], node_y[j], node_z[j]]);
        }
        if vertices.len() < 3 {
            return Err(format!("face {face} has fewer than three nodes"));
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
        let t = cum_area.partition_point(|&c| c < target).min(cum_area.len() - 1);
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
    let (u, v) = ([b[0] - a[0], b[1] - a[1], b[2] - a[2]], [c[0] - a[0], c[1] - a[1], c[2] - a[2]]);
    let cross = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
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

    #[test]
    fn times_follow_the_production_rate() {
        // A constant rate: times uniform over [0, 100]
        let t: Vec<f64> = (0..=1000).map(|i| i as f64 * 0.1).collect();
        let mut rng = new_rng(Some(5), 0);
        let s = sample_times(&mut rng, &t, &t, 100_000).unwrap();
        let young = s.iter().filter(|&&x| x < 20.0).count() as f64 / s.len() as f64;
        assert!((young - 0.2).abs() < 0.005, "{young}");
        // A rate that rises with age, cumulative t^2: the fraction younger than 50 is 1/4
        let c: Vec<f64> = t.iter().map(|x| x * x).collect();
        let s = sample_times(&mut rng, &t, &c, 100_000).unwrap();
        let young = s.iter().filter(|&&x| x < 50.0).count() as f64 / s.len() as f64;
        assert!((young - 0.25).abs() < 0.005, "{young}");
    }

    #[test]
    fn locations_lie_within_their_face() {
        // A square face around the +x axis (lon 0, lat 0), spanning about +-10 degrees
        let h = 10f64.to_radians().tan();
        let (x, y, z) = (vec![1.0, 1.0, 1.0, 1.0], vec![-h, h, h, -h], vec![-h, -h, h, h]);
        let conn = array![[0i64, 1, 2, 3, i64::MIN]];
        let mut rng = new_rng(Some(8), 0);
        let (lon, lat) = random_locations_on_faces(&mut rng, conn.view(), &x, &y, &z, &[0; 5000]).unwrap();
        assert!(lon.iter().chain(&lat).all(|v| v.abs() < 10.0 + 1e-9));
        let mean_lon = lon.iter().sum::<f64>() / lon.len() as f64;
        assert!(mean_lon.abs() < 0.3, "{mean_lon}");
    }
}
