//! Shared numerical primitives: smooth transition functions, piecewise-linear interpolation,
//! and evenly spaced linear/logarithmic grids.

/// First-order Hermite smoothstep ($3t^2 - 2t^3$) clamped to `[0, 1]`.
#[inline]
pub fn smoothstep(x: f64) -> f64 {
    let t = x.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Second-order Perlin smootherstep ($6t^5 - 15t^4 + 10t^3$) clamped to `[0, 1]`.
#[inline]
pub fn smootherstep(x: f64) -> f64 {
    let t = x.clamp(0.0, 1.0);
    t * t * t * (t * (6.0 * t - 15.0) + 10.0)
}

/// Cosine ramp: `0` at `x <= x0`, `1` at `x >= x1` (or the reverse when `x1 < x0`),
/// and $0.5(1 - \cos(\pi t))$ in between with $t = (x - x_0)/(x_1 - x_0)$.
#[inline]
pub fn cosine_step(x: f64, x0: f64, x1: f64) -> f64 {
    let t = ((x - x0) / (x1 - x0)).clamp(0.0, 1.0);
    0.5 * (1.0 - (std::f64::consts::PI * t).cos())
}

/// Smoothly blend `yinner` (`x <= xtransition - xwidth`) to `youter` (`x >= xtransition + xwidth`)
/// via [`smootherstep`].
#[inline]
pub fn blend_step(x: f64, yinner: f64, youter: f64, xtransition: f64, xwidth: f64) -> f64 {
    let phi = smootherstep((x - (xtransition - xwidth)) / (2.0 * xwidth));
    (1.0 - phi) * yinner + phi * youter
}

/// $C^3$-smooth positive part $\max(x, 0)$ with transition half-width `w` around `0`.
#[inline]
pub fn smooth_positive_part(x: f64, w: f64) -> f64 {
    if w <= 0.0 {
        return x.max(0.0);
    }
    if x <= -w {
        0.0
    } else if x >= w {
        x
    } else {
        let t = (x + w) / (2.0 * w);
        2.0 * w * (t.powi(6) - 3.0 * t.powi(5) + 2.5 * t.powi(4))
    }
}

/// $C^3$-smooth clamp to `[lo, hi]` with transition half-width `w` at each bound.
#[inline]
pub fn smooth_clamp(x: f64, lo: f64, hi: f64, w: f64) -> f64 {
    lo + smooth_positive_part(x - lo, w) - smooth_positive_part(x - hi, w)
}

/// Piecewise-linear interpolation of `x` on sorted `(xp, fp)` clamped to endpoint values `(fp[0], fp[last])`.
#[inline]
pub fn interp_clamped(x: f64, xp: &[f64], fp: &[f64]) -> f64 {
    debug_assert_eq!(xp.len(), fp.len());
    if xp.is_empty() {
        return 0.0;
    }
    let last = xp.len() - 1;
    if x <= xp[0] {
        fp[0]
    } else if x >= xp[last] {
        fp[last]
    } else {
        let j = xp
            .partition_point(|&v| v <= x)
            .saturating_sub(1)
            .min(last - 1);
        let dx = xp[j + 1] - xp[j];
        if dx <= 0.0 {
            fp[j]
        } else {
            fp[j] + (x - xp[j]) / dx * (fp[j + 1] - fp[j])
        }
    }
}

/// Piecewise-linear interpolation of `x` on sorted `(xp, fp)` returning `left` for `x < xp[0]` and `right` for `x > xp[last]`.
#[inline]
pub fn interp_clamped_bounds(x: f64, xp: &[f64], fp: &[f64], left: f64, right: f64) -> f64 {
    if xp.is_empty() {
        return right;
    }
    if x < xp[0] {
        return left;
    }
    let last = xp.len() - 1;
    if x > xp[last] {
        return right;
    }
    interp_clamped(x, xp, fp)
}

/// `num` points evenly spaced from `start` to `stop` (inclusive when `num >= 2`).
pub fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    match num {
        0 => Vec::new(),
        1 => vec![start],
        _ => {
            let last = (num - 1) as f64;
            let mut out: Vec<f64> = (0..num)
                .map(|i| start + (stop - start) * (i as f64 / last))
                .collect();
            out[0] = start;
            out[num - 1] = stop;
            out
        }
    }
}

/// `num` positive points logarithmically spaced from `start` to `stop` (inclusive when `num >= 2`).
pub fn geomspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    match num {
        0 => Vec::new(),
        1 => vec![start],
        _ => {
            let log_start = start.ln();
            let log_stop = stop.ln();
            let step = (log_stop - log_start) / (num - 1) as f64;
            let mut out: Vec<f64> = (0..num)
                .map(|i| (log_start + i as f64 * step).exp())
                .collect();
            out[0] = start;
            out[num - 1] = stop;
            out
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn smooth_transitions_match_boundaries() {
        assert_eq!(smoothstep(-1.0), 0.0);
        assert_eq!(smoothstep(0.5), 0.5);
        assert_eq!(smoothstep(2.0), 1.0);
        assert_eq!(smootherstep(-1.0), 0.0);
        assert_eq!(smootherstep(0.5), 0.5);
        assert_eq!(smootherstep(2.0), 1.0);
        assert!((cosine_step(0.5, 0.0, 1.0) - 0.5).abs() < 1e-15);
    }

    #[test]
    fn grids_and_interp_are_exact_at_endpoints() {
        let g = geomspace(10.0, 1000.0, 3);
        assert_eq!(g[0], 10.0);
        assert!((g[1] - 100.0).abs() < 1e-12);
        assert_eq!(g[2], 1000.0);
        let l = linspace(2.0, 6.0, 5);
        assert_eq!(l, vec![2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!(interp_clamped(3.5, &[2.0, 4.0], &[10.0, 20.0]), 17.5);
        assert_eq!(
            interp_clamped_bounds(1.0, &[2.0, 4.0], &[10.0, 20.0], -1.0, 99.0),
            -1.0
        );
    }
}
