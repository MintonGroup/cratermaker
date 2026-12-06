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
                "rng_state['seed'] must be 64 hex digits".into(),
            ));
        }
        let mut seed = [0u8; 32];
        for (i, slot) in seed.iter_mut().enumerate() {
            *slot = u8::from_str_radix(&seed_hex[2 * i..2 * i + 2], 16).map_err(|_| {
                CratermakerError::InvalidInput("rng_state['seed'] must be 64 hex digits".into())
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

/// Standard normal quantile function $\Phi^{-1}(p)$ for $p \in (0, 1)$, evaluated to full 53-bit IEEE-754
/// precision via Acklam's rational initial approximation followed by two Halley steps against `libm::erfc`.
#[allow(clippy::excessive_precision)]
pub fn standard_normal_inv_cdf(p: f64) -> f64 {
    if p <= 0.0 {
        return if p < 0.0 { f64::NAN } else { f64::NEG_INFINITY };
    }
    if p >= 1.0 {
        return if p > 1.0 { f64::NAN } else { f64::INFINITY };
    }
    if p == 0.5 {
        return 0.0;
    }

    let upper = p > 0.5;
    let tail_p = if upper { 1.0 - p } else { p };

    // Acklam's rational approximation on `tail_p in (0, 0.5]` (`x <= 0`)
    let mut x = if tail_p >= 0.02425 {
        let q = tail_p - 0.5;
        let r = q * q;
        let num = ((((-3.969683028665376e1 * r + 2.209460984245205e2) * r - 2.759285104469687e2)
            * r
            + 1.383577518672690e2)
            * r
            - 3.066479806614716e1)
            * r
            + 2.506628277459239;
        let den = ((((-5.447609879822406e1 * r + 1.615858368580409e2) * r - 1.556989798598866e2)
            * r
            + 6.680131188771972e1)
            * r
            - 1.328068155288572e1)
            * r
            + 1.0;
        q * num / den
    } else {
        let q = (-2.0 * tail_p.ln()).sqrt();
        let num = ((((-7.784894002430293e-3 * q - 3.223964580411365e-1) * q - 2.400758277161838)
            * q
            - 2.549732539343734)
            * q
            + 4.374664141464968)
            * q
            + 2.938163982698783;
        let den = (((7.784695709041462e-3 * q + 3.224671290700398e-1) * q + 2.445134137142996) * q
            + 3.754408661907416)
            * q
            + 1.0;
        num / den
    };

    // Refine to machine precision via Halley's method on `Phi(x) - tail_p = 0` (`x < 0` avoids `1 - p` cancellation)
    let inv_sqrt_2pi = 1.0 / TAU.sqrt();
    for _ in 0..2 {
        let pdf = inv_sqrt_2pi * (-0.5 * x * x).exp();
        if pdf <= f64::MIN_POSITIVE {
            break;
        }
        let err = standard_normal_cdf(x) - tail_p;
        let u = err / pdf;
        let denom = 1.0 + 0.5 * x * u;
        if denom > 0.0 {
            x -= u / denom;
        }
    }

    if upper { -x } else { x }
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
            "integer range [{low}, {high}) does not fit in int64"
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
                    "p has {} entries but the population has {n}",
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
    }
}
