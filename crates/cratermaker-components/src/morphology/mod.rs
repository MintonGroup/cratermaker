pub mod basicmoon;
pub mod morphometry;
pub mod central_peak;
pub mod form_crater;
pub mod realmoon;
pub mod realmoon_texture;

pub use crate::rng::standard_normal;

/// A cosine ramp: 0 at x <= x0, 1 at x >= x1 (or the reverse, if x1 < x0), 0.5 (1 - cos(pi t)) between, t = (x - x0) / (x1 - x0).
#[inline]
pub fn cosine_step(x: f64, x0: f64, x1: f64) -> f64 {
    let t = ((x - x0) / (x1 - x0)).clamp(0.0, 1.0);
    0.5 * (1.0 - (std::f64::consts::PI * t).cos())
}

/// The second-order smootherstep function of Ken Perlin.
///
/// # Arguments
///
/// * `x` - The parameter to smooth.
///
/// # Returns
///
/// * 0 for `x < 0` and 1 for `x > 1` with a smooth and symmetric transition between them.
#[inline]
pub fn smootherstep(x: f64) -> f64 {
    if x <= 0.0 {
        0.0
    } else if x <= 1.0 {
        6.0 * x.powi(5) - 15.0 * x.powi(4) + 10.0 * x.powi(3)
    } else {
        1.0
    }
}

/// Blends two values across a single step transition boundary.
///
/// # Arguments
///
/// * `x` - The evaluation distance or coordinate.
/// * `yinner` - The value returned deep inside the inner zone (where `x <= xtransition - xwidth`).
/// * `youter` - The value returned deep in the outer zone (where `x >= xtransition + xwidth`).
/// * `xtransition` - The location of the step transition boundary midpoint.
/// * `xwidth` - Half-width of the transition zone across which interpolation occurs.
///
/// # Returns
///
/// * A smoothly blended value transition from `yinner` to `youter` using the second-order smootherstep function.
#[inline]
pub fn blend_step(x: f64, yinner: f64, youter: f64, xtransition: f64, xwidth: f64) -> f64 {
    let t = (x - (xtransition - xwidth)) / (2.0 * xwidth);
    let phi = smootherstep(t);
    (1.0 - phi) * yinner + phi * youter
}

/// A smooth (C3) version of the positive part `max(x, 0)`.
///
/// Its derivative is the smootherstep function across `[-w, w]`, so it is exactly 0 for `x <= -w`,
/// exactly `x` for `x >= w`, and never below `max(x, 0)` in between (it equals `0.15625 * w` at `x = 0`).
///
/// # Arguments
///
/// * `x` - The value to take the positive part of.
/// * `w` - Half-width of the smoothing zone around 0. If `w <= 0`, this is exactly `max(x, 0)`.
///
/// # Returns
///
/// * The smoothed positive part of `x`.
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
        // Integral of smootherstep(t) from 0 to t, scaled to the zone width
        let t = (x + w) / (2.0 * w);
        2.0 * w * (t.powi(6) - 3.0 * t.powi(5) + 2.5 * t.powi(4))
    }
}

/// A smooth (C3) version of `clamp(x, lo, hi)`, built from two smoothed positive parts.
///
/// It is exactly `lo` for `x <= lo - w`, exactly `hi` for `x >= hi + w`, and exactly `x` for `lo + w <= x <= hi - w`.
///
/// # Arguments
///
/// * `x` - The value to clamp.
/// * `lo`, `hi` - The clamp bounds (`lo <= hi`).
/// * `w` - Half-width of the smoothing zone at each bound. If `w <= 0`, this is exactly `clamp(x, lo, hi)`.
///
/// # Returns
///
/// * The smoothly clamped value.
#[inline]
pub fn smooth_clamp(x: f64, lo: f64, hi: f64, w: f64) -> f64 {
    lo + smooth_positive_part(x - lo, w) - smooth_positive_part(x - hi, w)
}

/// Generation-stamped O(1)-reset node and face reservation tracker for non-overlapping crater batching.
#[derive(Default, Debug)]
pub struct OverlapReservationTracker {
    node_stamps: Vec<u32>,
    face_stamps: Vec<u32>,
    generation: u32,
}

impl OverlapReservationTracker {
    pub fn new() -> Self {
        Self::default()
    }

    /// Begin a new non-overlapping batch pass in O(1) time without zeroing previous buffers.
    pub fn begin_batch(&mut self) {
        if self.generation == u32::MAX {
            self.node_stamps.fill(0);
            self.face_stamps.fill(0);
            self.generation = 1;
        } else {
            self.generation += 1;
        }
    }

    /// Return `true` and mark `nodes` and `faces` as reserved if none of them were already reserved
    /// in the current batch; return `false` without mutating stamps if any index collides.
    pub fn try_reserve(&mut self, nodes: &[i64], faces: &[i64]) -> bool {
        let stamp = self.generation;
        for &n in nodes {
            if n >= 0 {
                let u = n as usize;
                if u < self.node_stamps.len() && self.node_stamps[u] == stamp {
                    return false;
                }
            }
        }
        for &f in faces {
            if f >= 0 {
                let u = f as usize;
                if u < self.face_stamps.len() && self.face_stamps[u] == stamp {
                    return false;
                }
            }
        }
        if let Some(&max_n) = nodes.iter().max()
            && max_n >= 0
        {
            let needed = max_n as usize + 1;
            if needed > self.node_stamps.len() {
                self.node_stamps.resize(needed.max(self.node_stamps.len() * 2), 0);
            }
        }
        if let Some(&max_f) = faces.iter().max()
            && max_f >= 0
        {
            let needed = max_f as usize + 1;
            if needed > self.face_stamps.len() {
                self.face_stamps.resize(needed.max(self.face_stamps.len() * 2), 0);
            }
        }
        for &n in nodes {
            if n >= 0 {
                self.node_stamps[n as usize] = stamp;
            }
        }
        for &f in faces {
            if f >= 0 {
                self.face_stamps[f as usize] = stamp;
            }
        }
        true
    }
}
