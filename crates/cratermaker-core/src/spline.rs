//! B-spline interpolation of a 2D grid at fractional coordinates, equivalent to
//! `scipy.ndimage.map_coordinates(grid, [rows, cols], order=order, mode="nearest")`.
//!
//! Order 0 is nearest neighbour, 1 bilinear, 3 cubic; orders up to 5 are supported. For orders above
//! 1 the grid is first converted to B-spline coefficients (Unser's recursive prefilter), after
//! padding it with 12 copies of its edge values, as scipy does for `mode="nearest"`.

use crate::{CratermakerError, Result};

/// Highest supported spline order.
pub const MAX_SPLINE_ORDER: u8 = 5;

/// Edge padding applied before prefiltering, matching scipy's `_prepad_for_spline_filter`.
const PREFILTER_PAD: usize = 12;

/// A grid prepared for B-spline interpolation of one order.
pub struct SplineGrid {
    order: usize,
    /// Row-major coefficients (the grid itself for orders 0 and 1), `height x width`.
    coeffs: Vec<f64>,
    width: usize,
    height: usize,
    /// Padding added on every side of `coeffs`.
    pad: usize,
}

impl SplineGrid {
    /// Prepare the row-major `height x width` `grid` for interpolation with a spline of `order`.
    pub fn new(grid: &[f64], width: usize, height: usize, order: u8) -> Result<Self> {
        if order > MAX_SPLINE_ORDER {
            return Err(CratermakerError::InvalidInput(format!(
                "Spline order must be between 0 and {MAX_SPLINE_ORDER}, got {order}"
            )));
        }
        if width == 0 || height == 0 || grid.len() != width * height {
            return Err(CratermakerError::DimensionMismatch(format!(
                "Grid of {} values does not match {width} x {height}",
                grid.len()
            )));
        }
        let order = usize::from(order);
        if order <= 1 {
            return Ok(Self {
                order,
                coeffs: grid.to_vec(),
                width,
                height,
                pad: 0,
            });
        }

        let pad = PREFILTER_PAD;
        let pw = width + 2 * pad;
        let ph = height + 2 * pad;
        let mut coeffs = vec![0.0; pw * ph];
        for r in 0..ph {
            let src_r = r.saturating_sub(pad).min(height - 1);
            for c in 0..pw {
                let src_c = c.saturating_sub(pad).min(width - 1);
                coeffs[r * pw + c] = grid[src_r * width + src_c];
            }
        }
        let poles = spline_poles(order);
        // Rows, then columns.
        for row in coeffs.chunks_exact_mut(pw) {
            prefilter_line(row, &poles);
        }
        let mut column = vec![0.0; ph];
        for c in 0..pw {
            for r in 0..ph {
                column[r] = coeffs[r * pw + c];
            }
            prefilter_line(&mut column, &poles);
            for r in 0..ph {
                coeffs[r * pw + c] = column[r];
            }
        }
        Ok(Self {
            order,
            coeffs,
            width: pw,
            height: ph,
            pad,
        })
    }

    /// Interpolated value at fractional `(row, col)`, where integer coordinates are the centres of
    /// grid cells. Points outside the grid take the value of the nearest edge.
    pub fn sample(&self, row: f64, col: f64) -> f64 {
        let row = row + self.pad as f64;
        let col = col + self.pad as f64;
        let n = self.order + 1;
        let mut wr = [0.0; MAX_SPLINE_ORDER as usize + 1];
        let mut wc = [0.0; MAX_SPLINE_ORDER as usize + 1];
        let r0 = spline_weights(row, self.order, &mut wr);
        let c0 = spline_weights(col, self.order, &mut wc);

        let clamp = |i: i64, len: usize| i.clamp(0, len as i64 - 1) as usize;
        let mut cols = [0usize; MAX_SPLINE_ORDER as usize + 1];
        for (j, slot) in cols.iter_mut().take(n).enumerate() {
            *slot = clamp(c0 + j as i64, self.width);
        }
        let mut sum = 0.0;
        for (i, &w_r) in wr.iter().take(n).enumerate() {
            let r = clamp(r0 + i as i64, self.height);
            let line = &self.coeffs[r * self.width..(r + 1) * self.width];
            let mut acc = 0.0;
            for (j, &w_c) in wc.iter().take(n).enumerate() {
                acc += w_c * line[cols[j]];
            }
            sum += w_r * acc;
        }
        sum
    }
}

/// Poles of the B-spline prefilter of `order` (2 to 5).
fn spline_poles(order: usize) -> Vec<f64> {
    match order {
        2 => vec![8.0_f64.sqrt() - 3.0],
        3 => vec![3.0_f64.sqrt() - 2.0],
        4 => vec![
            (664.0 - 438_976.0_f64.sqrt()).sqrt() + 304.0_f64.sqrt() - 19.0,
            (664.0 + 438_976.0_f64.sqrt()).sqrt() - 304.0_f64.sqrt() - 19.0,
        ],
        5 => vec![
            (67.5 - 4_436.25_f64.sqrt()).sqrt() + 26.25_f64.sqrt() - 6.5,
            (67.5 + 4_436.25_f64.sqrt()).sqrt() - 26.25_f64.sqrt() - 6.5,
        ],
        _ => Vec::new(),
    }
}

/// Convert one line of samples to B-spline coefficients in place, with the mirror-symmetric
/// ("reflect") boundary conditions scipy uses for `mode="nearest"`.
fn prefilter_line(line: &mut [f64], poles: &[f64]) {
    let n = line.len();
    if n < 2 {
        return;
    }
    let gain: f64 = poles.iter().map(|&z| (1.0 - z) * (1.0 - 1.0 / z)).product();
    for v in line.iter_mut() {
        *v *= gain;
    }
    for &z in poles {
        // Causal initialisation for a half-sample symmetric extension.
        let z_n = z.powi(n as i32);
        let c0 = line[0];
        let mut first = line[0] + z_n * line[n - 1];
        let mut z_i = z;
        for i in 1..n {
            first += z_i * (line[i] + z_n * line[n - 1 - i]);
            z_i *= z;
        }
        line[0] = first * z / (1.0 - z_n * z_n) + c0;
        for i in 1..n {
            line[i] += z * line[i - 1];
        }
        // Anti-causal initialisation and recursion.
        line[n - 1] *= z / (z - 1.0);
        for i in (0..n - 1).rev() {
            line[i] = z * (line[i + 1] - line[i]);
        }
    }
}

/// Fill `weights[..=order]` with the B-spline weights of the `order + 1` grid points around `x`
/// and return the index of the first of them.
fn spline_weights(x: f64, order: usize, weights: &mut [f64]) -> i64 {
    if order == 0 {
        weights[0] = 1.0;
        return (x + 0.5).floor() as i64;
    }
    let start = if order % 2 == 1 {
        x.floor() as i64 - (order / 2) as i64
    } else {
        (x + 0.5).floor() as i64 - (order / 2) as i64
    };
    for (j, w) in weights.iter_mut().take(order + 1).enumerate() {
        *w = bspline(x - (start + j as i64) as f64, order);
    }
    start
}

/// Centred cardinal B-spline of degree `order` at `t`.
fn bspline(t: f64, order: usize) -> f64 {
    let half = (order as f64 + 1.0) / 2.0;
    let mut sum = 0.0;
    let mut binom = 1.0;
    let mut factorial = 1.0;
    for k in 1..=order {
        factorial *= k as f64;
    }
    for k in 0..=order + 1 {
        let u = t + half - k as f64;
        if u > 0.0 {
            let term = binom * u.powi(order as i32);
            sum += if k % 2 == 0 { term } else { -term };
        }
        binom = binom * (order + 1 - k) as f64 / (k + 1) as f64;
    }
    sum / factorial
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn weights_sum_to_one_and_reproduce_grid_values() {
        let w = 7;
        let h = 5;
        let grid: Vec<f64> = (0..w * h).map(|i| ((i * 37) % 11) as f64).collect();
        for order in 0..=MAX_SPLINE_ORDER {
            let s = SplineGrid::new(&grid, w, h, order).unwrap();
            for r in 0..h {
                for c in 0..w {
                    let v = s.sample(r as f64, c as f64);
                    assert!(
                        (v - grid[r * w + c]).abs() < 1e-9,
                        "order {order} at ({r}, {c}): {v} != {}",
                        grid[r * w + c]
                    );
                }
            }
        }
        let mut wts = [0.0; 6];
        for order in 1..=5 {
            for x in [0.0, 0.25, 0.5, 0.75, 3.9] {
                spline_weights(x, order, &mut wts);
                let total: f64 = wts.iter().take(order + 1).sum();
                assert!((total - 1.0).abs() < 1e-12);
            }
        }
    }

    /// Values from `scipy.ndimage.map_coordinates(grid, [rows, cols], order=order, mode="nearest")`
    /// (scipy 1.16), at points inside, on the edge of and outside the grid.
    #[test]
    #[allow(clippy::excessive_precision)] // scipy's values, as printed
    fn matches_scipy_map_coordinates() {
        let (h, w) = (6, 8);
        let grid: Vec<f64> = (0..h)
            .flat_map(|r| {
                (0..w).map(move |c| {
                    (0.9 * r as f64).sin() * 10.0 + ((r * 7 + c * 3) % 5) as f64
                        - 0.3 * (c * c) as f64
                })
            })
            .collect();
        let points = [
            (0.0, 0.0),
            (2.3, 4.6),
            (5.0, 7.0),
            (-0.7, 3.2),
            (6.4, -1.1),
            (1.5, 6.5),
            (3.75, 0.25),
        ];
        let expected: [[f64; 7]; 6] = [
            [
                0.0,
                6.2384763087819515,
                -23.475301176650973,
                1.3000000000000003,
                -9.7753011766509701,
                -4.9615236912180496,
                -1.4252044329485249,
            ],
            [
                0.0,
                4.179073056848857,
                -23.475301176650973,
                0.47999999999999954,
                -9.7753011766509701,
                -2.7141272974716077,
                -0.012953624126819219,
            ],
            [
                0.0,
                4.86667992372199,
                -23.475301176650966,
                0.80005294184695352,
                -9.6179863277897084,
                -2.4230300136796776,
                -0.0045772459629444956,
            ],
            [
                0.0,
                4.5972851484603021,
                -23.475301176650976,
                0.81190388874994468,
                -9.5200450436928321,
                -2.4540491767866404,
                -0.093314110822335011,
            ],
            [
                0.0,
                4.3686339703733221,
                -23.47530117665098,
                0.9361326342235553,
                -9.4082235391970528,
                -2.4965828165370474,
                -0.11436108669500968,
            ],
            [
                0.0,
                4.1991249735115357,
                -23.475301176650962,
                1.0103697238409493,
                -9.3456283209270961,
                -2.521239526320556,
                -0.14135812255731975,
            ],
        ];
        for order in 0..=MAX_SPLINE_ORDER {
            let s = SplineGrid::new(&grid, w, h, order).unwrap();
            for (&(r, c), &want) in points.iter().zip(&expected[usize::from(order)]) {
                let got = s.sample(r, c);
                assert!(
                    (got - want).abs() < 1e-9,
                    "order {order} at ({r}, {c}): {got} != {want}"
                );
            }
        }
    }
}
