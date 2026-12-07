//! Random number generator of a simulation and the distributions drawn from it.
//!
//! One generator, a ChaCha8 stream from `rand_chacha`, drives every stochastic step of a simulation, so that a run
//! is reproducible from its seed and can be resumed exactly from its saved [`RngState`]. Per-crater draws that must
//! not depend on the order craters are made in use their own generator, seeded from a value drawn from the main one.

use crate::{CratermakerError, Result};
use rand::{Rng, RngExt, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rand_distr::weighted::WeightedIndex;
use rand_distr::{Distribution, Poisson, StandardNormal};
use std::f64::consts::{FRAC_1_SQRT_2, TAU};

/// The generator type of a simulation.
pub type SimRng = ChaCha8Rng;

/// The name of the generator algorithm, saved with its state.
pub const GENERATOR_NAME: &str = "ChaCha8";

/// The complete state of a [`SimRng`]: the 256-bit key, the stream number and the position in the stream (in 32-bit words).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RngState {
    /// 256-bit ChaCha8 key.
    pub seed: [u8; 32],
    /// ChaCha8 stream selector.
    pub stream: u64,
    /// Position in the stream in 32-bit words.
    pub word_pos: u128,
}

impl RngState {
    /// Encode the 32-byte key as a 64-character lowercase hexadecimal string.
    pub fn seed_hex(&self) -> String {
        self.seed.iter().map(|b| format!("{b:02x}")).collect()
    }

    /// Reconstruct an [`RngState`] from a 64-character hexadecimal seed, stream index, and word position.
    pub fn from_parts(
        generator: &str,
        seed_hex: &str,
        stream: u64,
        word_pos: u128,
    ) -> Result<Self> {
        if generator != GENERATOR_NAME {
            return Err(CratermakerError::InvalidInput(format!(
                "unsupported generator {generator:?} (expected {GENERATOR_NAME:?})"
            )));
        }
        if seed_hex.len() != 64 || !seed_hex.is_ascii() {
            return Err(CratermakerError::InvalidInput(
                "RngState seed hex must be 64 hex digits".into(),
            ));
        }
        let mut seed = [0u8; 32];
        for (i, slot) in seed.iter_mut().enumerate() {
            *slot = u8::from_str_radix(&seed_hex[2 * i..2 * i + 2], 16).map_err(|_| {
                CratermakerError::InvalidInput("RngState seed hex must be 64 hex digits".into())
            })?;
        }
        Ok(Self {
            seed,
            stream,
            word_pos,
        })
    }
}

/// A new generator: from a 64-bit seed if one is given, otherwise from operating-system entropy.
pub fn new_rng(seed: Option<u64>, stream: u64) -> SimRng {
    let mut rng = match seed {
        Some(s) => SimRng::seed_from_u64(s),
        None => rand::make_rng::<SimRng>(),
    };
    rng.set_stream(stream);
    rng
}

/// The state of a generator.
pub fn get_state(rng: &SimRng) -> RngState {
    RngState {
        seed: rng.get_seed(),
        stream: rng.get_stream(),
        word_pos: rng.get_word_pos(),
    }
}

/// A generator in the given state.
pub fn from_state(state: &RngState) -> SimRng {
    let mut rng = SimRng::from_seed(state.seed);
    rng.set_stream(state.stream);
    rng.set_word_pos(state.word_pos);
    rng
}

/// A uniform deviate in `[0, 1)` with 53 bits of precision.
#[inline]
pub fn random<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    rng.random::<f64>()
}

/// A uniform deviate in `[low, high)`: `low + (high - low) * u`.
#[inline]
pub fn uniform<R: Rng + ?Sized>(rng: &mut R, low: f64, high: f64) -> f64 {
    low + (high - low) * random(rng)
}

/// A standard normal deviate (the ziggurat method of `rand_distr`).
#[inline]
pub fn standard_normal<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    rng.sample::<f64, _>(StandardNormal)
}

/// A normal deviate: `loc + scale * z`.
#[inline]
pub fn normal<R: Rng + ?Sized>(rng: &mut R, loc: f64, scale: f64) -> f64 {
    loc + scale * standard_normal(rng)
}

/// Standard normal cumulative distribution function $\Phi(x)$ with full precision in the lower tail.
#[inline]
pub fn standard_normal_cdf(x: f64) -> f64 {
    0.5 * libm::erfc(-x * FRAC_1_SQRT_2)
}

/// Standard normal quantile function $\Phi^{-1}(p)$ evaluated to full 53-bit IEEE-754 precision via the
/// U.S. Government public-domain Abramowitz & Stegun (1964, NBS AMS 55, §26.2.23) rational approximation
/// refined by three Halley steps against `libm::erfc`.
///
/// Boundary behavior: `p <= 0.0` returns `-infinity`, `p >= 1.0` returns `+infinity`, `p == 0.5` returns `0.0`,
/// and `NaN` propagates.
pub fn standard_normal_inv_cdf(p: f64) -> f64 {
    if p.is_nan() {
        return f64::NAN;
    }
    if p <= 0.0 {
        return f64::NEG_INFINITY;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    if p == 0.5 {
        return 0.0;
    }

    let upper = p > 0.5;
    let tail_p = if upper { 1.0 - p } else { p };

    // Abramowitz & Stegun (1964, NBS AMS 55, §26.2.23) rational approximation on `tail_p in (0, 0.5)`.
    const C0: f64 = 2.515_517;
    const C1: f64 = 0.802_853;
    const C2: f64 = 0.010_328;
    const D1: f64 = 1.432_788;
    const D2: f64 = 0.189_269;
    const D3: f64 = 0.001_308;

    let t = (-2.0 * tail_p.ln()).sqrt();
    let num = (C2 * t + C1) * t + C0;
    let den = ((D3 * t + D2) * t + D1) * t + 1.0;
    let mut x = -(t - num / den);

    // Refine to full f64 machine precision via three cubic Halley steps on `Phi(x) - tail_p = 0` (`x < 0`
    // avoids `1 - p` cancellation; deep subnormal tails scale numerator and PDF together to avoid underflow).
    let inv_sqrt_2pi = 1.0 / TAU.sqrt();
    for _ in 0..3 {
        let err = standard_normal_cdf(x) - tail_p;
        if err == 0.0 {
            break;
        }
        let u = if x < -36.0 {
            let scale = 512.0_f64.exp();
            (err * scale) / (inv_sqrt_2pi * (512.0 - 0.5 * x * x).exp())
        } else {
            let pdf = inv_sqrt_2pi * (-0.5 * x * x).exp();
            if pdf <= 0.0 {
                break;
            }
            err / pdf
        };
        let denom = 1.0 + 0.5 * x * u;
        if denom > 0.0 && u.is_finite() {
            x -= u / denom;
        }
    }

    if upper { -x } else { x }
}

/// Draw `n` deviates from the normal distribution with `mean` and `std_dev` truncated to `[low, high]`.
///
/// Precomputes the standardized tail bounds once for the entire batch while producing the exact same
/// sequence of draws as calling [`truncated_normal`] `n` times.
pub fn truncated_normals<R: Rng + ?Sized>(
    rng: &mut R,
    mean: f64,
    std_dev: f64,
    low: f64,
    high: f64,
    n: usize,
) -> Result<Vec<f64>> {
    let a = (low - mean) / std_dev;
    let b = (high - mean) / std_dev;
    if !(std_dev > 0.0 && std_dev.is_finite() && low.is_finite() && high.is_finite() && a < b) {
        return Err(CratermakerError::InvalidInput(format!(
            "truncated normal needs a positive finite scale and lower < upper: scale={std_dev}, lower={low}, upper={high}"
        )));
    }
    let flip = a > 0.0;
    let (lo, hi) = if flip { (-b, -a) } else { (a, b) };
    let cdf_lo = standard_normal_cdf(lo);
    let cdf_hi = standard_normal_cdf(hi);
    let cdf_span = cdf_hi - cdf_lo;

    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let q = random(rng);
        let raw = if cdf_hi > cdf_lo {
            let p = if flip { 1.0 - q } else { q };
            let x = standard_normal_inv_cdf(
                (cdf_lo + p * cdf_span).clamp(f64::MIN_POSITIVE, 1.0 - f64::EPSILON),
            );
            (if flip { -x } else { x }) * std_dev + mean
        } else {
            low + q * (high - low)
        };
        out.push(raw.clamp(low, high));
    }
    Ok(out)
}

/// A deviate of the normal distribution of mean `loc` and standard deviation `scale` truncated to `[lower, upper]`,
/// drawn by inverting the cumulative distribution. Bounds that lie entirely above the mean are mirrored below it,
/// where the normal cumulative distribution does not lose precision to rounding near 1.
pub fn truncated_normal<R: Rng + ?Sized>(
    rng: &mut R,
    loc: f64,
    scale: f64,
    lower: f64,
    upper: f64,
) -> Result<f64> {
    let a = (lower - loc) / scale;
    let b = (upper - loc) / scale;
    if !(scale > 0.0 && scale.is_finite() && lower.is_finite() && upper.is_finite() && a < b) {
        return Err(CratermakerError::InvalidInput(format!(
            "truncated normal needs a positive finite scale and lower < upper: scale={scale}, lower={lower}, upper={upper}"
        )));
    }
    let q = random(rng);
    let flip = a > 0.0;
    let (lo, hi, p) = if flip { (-b, -a, 1.0 - q) } else { (a, b, q) };
    let cdf_lo = standard_normal_cdf(lo);
    let cdf_hi = standard_normal_cdf(hi);
    let raw = if cdf_hi > cdf_lo {
        let x = standard_normal_inv_cdf(
            (cdf_lo + p * (cdf_hi - cdf_lo)).clamp(f64::MIN_POSITIVE, 1.0 - f64::EPSILON),
        );
        (if flip { -x } else { x }) * scale + loc
    } else {
        lower + q * (upper - lower)
    };
    Ok(raw.clamp(lower, upper))
}

/// A uniform integer in `[low, high)`; the range must lie within `i64` (so `high` may be `2^63`).
pub fn integer<R: Rng + ?Sized>(rng: &mut R, low: i128, high: i128) -> Result<i64> {
    if high <= low {
        return Err(CratermakerError::InvalidInput(format!(
            "integer range is empty: low={low}, high={high}"
        )));
    }
    if low < i64::MIN as i128 || high - 1 > i64::MAX as i128 {
        return Err(CratermakerError::InvalidInput(format!(
            "integer range [{low}, {high}) does not fit in i64"
        )));
    }
    Ok(rng.random_range(low..high) as i64)
}

/// A Poisson deviate with mean `lam` (0 when `lam` is 0).
pub fn poisson<R: Rng + ?Sized>(rng: &mut R, lam: f64) -> Result<u64> {
    if lam == 0.0 {
        return Ok(0);
    }
    let dist = Poisson::new(lam)
        .map_err(|e| CratermakerError::InvalidInput(format!("invalid Poisson mean {lam}: {e}")))?;
    Ok(dist.sample(rng) as u64)
}

/// Build a discrete weighted index distribution (`rand_distr::weighted::WeightedIndex`) from non-negative finite weights.
pub fn weighted_sampler(weights: &[f64]) -> Result<WeightedIndex<f64>> {
    if weights.is_empty() {
        return Err(CratermakerError::InvalidInput(
            "weights must not be empty".into(),
        ));
    }
    if weights.iter().any(|w| !(w.is_finite() && *w >= 0.0)) {
        return Err(CratermakerError::InvalidInput(
            "weights must be finite and non-negative".into(),
        ));
    }
    WeightedIndex::new(weights)
        .map_err(|e| CratermakerError::InvalidInput(format!("weights must not all be zero: {e}")))
}

/// Draw one index from a [`WeightedIndex`] sampler.
#[inline]
pub fn sample_weighted<R: Rng + ?Sized>(rng: &mut R, dist: &WeightedIndex<f64>) -> usize {
    dist.sample(rng)
}

/// Draw `count` indices in `[0, n)`, either uniformly (`weights = None`) or weighted by `weights`.
pub fn choice_indices<R: Rng + ?Sized>(
    rng: &mut R,
    n: usize,
    count: usize,
    weights: Option<&[f64]>,
) -> Result<Vec<i64>> {
    if n == 0 {
        return Err(CratermakerError::InvalidInput(
            "cannot choose from an empty population".into(),
        ));
    }
    match weights {
        None => (0..count).map(|_| integer(rng, 0, n as i128)).collect(),
        Some(w) => {
            if w.len() != n {
                return Err(CratermakerError::DimensionMismatch(format!(
                    "weights slice has {} entries, expected {n}",
                    w.len()
                )));
            }
            let sampler = weighted_sampler(w)?;
            Ok((0..count)
                .map(|_| sample_weighted(rng, &sampler) as i64)
                .collect())
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn state_round_trip_resumes_the_stream() {
        let mut rng = new_rng(Some(42), 3);
        for _ in 0..1001 {
            standard_normal(&mut rng);
        }
        let state = get_state(&rng);
        let ahead: Vec<f64> = (0..10).map(|_| random(&mut rng)).collect();
        let mut resumed = from_state(&state);
        let again: Vec<f64> = (0..10).map(|_| random(&mut resumed)).collect();
        assert_eq!(ahead, again);
        assert_eq!(state.stream, 3);
    }

    #[test]
    fn streams_differ() {
        let a = random(&mut new_rng(Some(1), 0));
        let b = random(&mut new_rng(Some(1), 1));
        assert_ne!(a, b);
    }

    #[test]
    fn weighted_sampler_follows_weights() {
        let sampler = weighted_sampler(&[0.0, 1.0, 0.0, 3.0]).unwrap();
        let mut rng = new_rng(Some(7), 0);
        let mut counts = [0usize; 4];
        for _ in 0..40_000 {
            counts[sample_weighted(&mut rng, &sampler)] += 1;
        }
        assert_eq!(counts[0] + counts[2], 0);
        let frac = counts[3] as f64 / 40_000.0;
        assert!((frac - 0.75).abs() < 0.01, "{frac}");
    }

    #[test]
    fn poisson_mean() {
        let mut rng = new_rng(Some(9), 0);
        let n = 20_000;
        let mean = (0..n)
            .map(|_| poisson(&mut rng, 4.5).unwrap() as f64)
            .sum::<f64>()
            / n as f64;
        assert!((mean - 4.5).abs() < 0.05, "{mean}");
        assert_eq!(poisson(&mut rng, 0.0).unwrap(), 0);
    }

    #[test]
    fn standard_normal_cdf_and_inv_cdf_round_trip() {
        assert_eq!(standard_normal_inv_cdf(0.0), f64::NEG_INFINITY);
        assert_eq!(standard_normal_inv_cdf(-0.5), f64::NEG_INFINITY);
        assert_eq!(standard_normal_inv_cdf(1.0), f64::INFINITY);
        assert_eq!(standard_normal_inv_cdf(1.5), f64::INFINITY);
        assert_eq!(standard_normal_inv_cdf(0.5), 0.0);
        assert!(standard_normal_inv_cdf(f64::NAN).is_nan());

        for i in -80..=0 {
            let x = i as f64 * 0.1;
            let p = standard_normal_cdf(x);
            let x_rec = standard_normal_inv_cdf(p);
            assert!((x_rec - x).abs() < 1e-14, "x={x}, p={p}, x_rec={x_rec}");
        }
        for i in 1..=35 {
            let x = i as f64 * 0.1;
            let p = standard_normal_cdf(x);
            let x_rec = standard_normal_inv_cdf(p);
            assert!((x_rec - x).abs() < 1e-12, "x={x}, p={p}, x_rec={x_rec}");
        }
        // Extreme lower tail across normal f64 probabilities down to ~1e-299
        for x in [-15.0, -25.0, -37.0] {
            let p = standard_normal_cdf(x);
            let x_rec = standard_normal_inv_cdf(p);
            assert!((x_rec - x).abs() < 1e-13, "x={x}, p={p}, x_rec={x_rec}");
        }
        // Deep subnormal tail (`p ~ 2.9e-315` has ~30 mantissa bits): forward CDF round-trips within 1 subnormal ULP
        let p_sub = standard_normal_cdf(-38.0);
        let x_sub = standard_normal_inv_cdf(p_sub);
        assert!((x_sub + 38.0).abs() < 1e-9, "x_sub={x_sub}");
        assert!((standard_normal_cdf(x_sub) - p_sub).abs() <= f64::from_bits(1));
    }

    #[test]
    fn truncated_normals_matches_scalar_draws() {
        let mut rng_a = new_rng(Some(123), 0);
        let mut rng_b = new_rng(Some(123), 0);
        let batch = truncated_normals(&mut rng_a, 2.0, 0.5, 2.5, 4.0, 32).unwrap();
        let scalar: Vec<f64> = (0..32)
            .map(|_| truncated_normal(&mut rng_b, 2.0, 0.5, 2.5, 4.0).unwrap())
            .collect();
        assert_eq!(batch, scalar);
    }
}
