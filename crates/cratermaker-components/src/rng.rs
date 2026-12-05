//! Random number generator of a simulation and the distributions drawn from it.
//!
//! One generator, a ChaCha8 stream from `rand_chacha`, drives every stochastic step of a simulation, so that a run
//! is reproducible from its seed and can be resumed exactly from its saved [`RngState`]. Per-crater draws that must
//! not depend on the order craters are made in use their own generator, seeded from a value drawn from the main one.

use crate::{CratermakerError, Result};
use rand::{Rng, RngExt, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rand_distr::{Distribution, Poisson, StandardNormal};
use std::f64::consts::FRAC_1_SQRT_2;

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
    pub fn from_parts(generator: &str, seed_hex: &str, stream: u64, word_pos: u128) -> Result<Self> {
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
    RngState { seed: rng.get_seed(), stream: rng.get_stream(), word_pos: rng.get_word_pos() }
}

/// A generator in the given state.
pub fn from_state(state: &RngState) -> SimRng {
    let mut rng = SimRng::from_seed(state.seed);
    rng.set_stream(state.stream);
    rng.set_word_pos(state.word_pos);
    rng
}

/// A uniform deviate in [0, 1) with 53 bits of precision.
#[inline]
pub fn random<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    rng.random::<f64>()
}

/// A uniform deviate in [low, high): `low + (high - low) * u`.
#[inline]
pub fn uniform<R: Rng + ?Sized>(rng: &mut R, low: f64, high: f64) -> f64 {
    low + (high - low) * random(rng)
}

/// A standard normal deviate (the ziggurat method of rand_distr).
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

/// Standard normal quantile function $\Phi^{-1}(p)$ for $p \in (0, 1)$ (Wichura Algorithm AS 241,
/// *Applied Statistics* 37, 477–484, 1988; accurate to ~16 significant digits across `(0, 1)`).
#[allow(clippy::excessive_precision)]
pub fn standard_normal_inv_cdf(p: f64) -> f64 {
    let q = p - 0.5;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        let num = ((((((2.5090809287301226727e3 * r + 3.3430575583588128105e4) * r
            + 6.7265770927008700853e4)
            * r
            + 4.5921953931549871457e4)
            * r
            + 1.3731693765509461125e4)
            * r
            + 1.9715909503065514427e3)
            * r
            + 1.3314166789178437745e2)
            * r
            + 3.3871328727963666080;
        let den = ((((((5.2264952788528545610e3 * r + 2.8729085735721942674e4) * r
            + 3.9307895800092710610e4)
            * r
            + 2.1213794301586595867e4)
            * r
            + 5.3941960214247511077e3)
            * r
            + 6.8718700749205790830e2)
            * r
            + 4.2313330701600911252e1)
            * r
            + 1.0;
        return q * num / den;
    }

    let r_prob = if q < 0.0 { p } else { 1.0 - p };
    if r_prob <= 0.0 {
        return if q < 0.0 { f64::NEG_INFINITY } else { f64::INFINITY };
    }
    let r = (-r_prob.ln()).sqrt();
    let x = if r <= 5.0 {
        let s = r - 1.6;
        let num = ((((((7.74545014278341407640e-4 * s + 2.27238449892691845833e-2) * s
            + 2.41780725177450611770e-1)
            * s
            + 1.27045825245236838258)
            * s
            + 3.64784832476320460504)
            * s
            + 5.76949722146069140550)
            * s
            + 4.63033784615654529590)
            * s
            + 1.42343711074968357734;
        let den = ((((((1.05075007164441684324e-9 * s + 5.47593808499534494600e-4) * s
            + 1.51986665636164571966e-2)
            * s
            + 1.48103976427480074590e-1)
            * s
            + 6.89767334985100004550e-1)
            * s
            + 1.67638483018380384940)
            * s
            + 2.05319162663775882187)
            * s
            + 1.0;
        num / den
    } else {
        let s = r - 5.0;
        let num = ((((((2.01033439929228813265e-7 * s + 2.71155556874348757815e-5) * s
            + 1.24266094738807843860e-3)
            * s
            + 2.65321895265761230930e-2)
            * s
            + 2.96560571828504891230e-1)
            * s
            + 1.78482653991729133580)
            * s
            + 5.46378491116411436990)
            * s
            + 6.65790464350110377720;
        let den = ((((((2.04426310338993978564e-15 * s + 1.42151175831644588870e-7) * s
            + 1.84631831751005468180e-5)
            * s
            + 7.86869131145613259100e-4)
            * s
            + 1.48753612908506148525e-2)
            * s
            + 1.36929880922735805310e-1)
            * s
            + 5.99832206555887937690e-1)
            * s
            + 1.0;
        num / den
    };
    if q < 0.0 { -x } else { x }
}

/// A deviate of the normal distribution of mean `loc` and standard deviation `scale` truncated to [lower, upper], drawn by
/// inverting the cumulative distribution. Bounds that lie entirely above the mean are mirrored below it, where the normal
/// cumulative distribution does not lose precision to rounding near 1.
pub fn truncated_normal<R: Rng + ?Sized>(rng: &mut R, loc: f64, scale: f64, lower: f64, upper: f64) -> Result<f64> {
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
        let x = standard_normal_inv_cdf((cdf_lo + p * (cdf_hi - cdf_lo)).clamp(f64::MIN_POSITIVE, 1.0 - f64::EPSILON));
        (if flip { -x } else { x }) * scale + loc
    } else {
        lower + q * (upper - lower)
    };
    Ok(raw.clamp(lower, upper))
}

/// A uniform integer in [low, high); the range must lie within int64 (so `high` may be 2^63).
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

/// The cumulative distribution of a set of weights, normalized to end at 1.
pub fn weights_to_cdf(weights: &[f64]) -> Result<Vec<f64>> {
    if weights.is_empty() {
        return Err(CratermakerError::InvalidInput("weights must not be empty".into()));
    }
    if weights.iter().any(|w| !(w.is_finite() && *w >= 0.0)) {
        return Err(CratermakerError::InvalidInput(
            "weights must be finite and non-negative".into(),
        ));
    }
    let mut cdf = Vec::with_capacity(weights.len());
    let mut total = 0.0;
    for w in weights {
        total += w;
        cdf.push(total);
    }
    if total <= 0.0 {
        return Err(CratermakerError::InvalidInput(
            "weights must not all be zero".into(),
        ));
    }
    cdf.iter_mut().for_each(|c| *c /= total);
    Ok(cdf)
}

/// An index drawn with the probabilities of a cumulative distribution from [`weights_to_cdf`].
#[inline]
pub fn weighted_index<R: Rng + ?Sized>(rng: &mut R, cdf: &[f64]) -> usize {
    if cdf.is_empty() {
        return 0;
    }
    let u = random(rng);
    cdf.partition_point(|&c| c <= u).min(cdf.len() - 1)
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
    fn weighted_index_follows_weights() {
        let cdf = weights_to_cdf(&[0.0, 1.0, 0.0, 3.0]).unwrap();
        let mut rng = new_rng(Some(7), 0);
        let mut counts = [0usize; 4];
        for _ in 0..40_000 {
            counts[weighted_index(&mut rng, &cdf)] += 1;
        }
        assert_eq!(counts[0] + counts[2], 0);
        let frac = counts[3] as f64 / 40_000.0;
        assert!((frac - 0.75).abs() < 0.01, "{frac}");
    }

    #[test]
    fn poisson_mean() {
        let mut rng = new_rng(Some(9), 0);
        let n = 20_000;
        let mean = (0..n).map(|_| poisson(&mut rng, 4.5).unwrap() as f64).sum::<f64>() / n as f64;
        assert!((mean - 4.5).abs() < 0.05, "{mean}");
        assert_eq!(poisson(&mut rng, 0.0).unwrap(), 0);
    }

    #[test]
    fn standard_normal_cdf_and_inv_cdf_round_trip() {
        // Lower tail (x <= 0) retains all 53 IEEE-754 significand bits in p = Phi(x)
        for i in -80..=0 {
            let x = i as f64 * 0.1;
            let p = standard_normal_cdf(x);
            let x_rec = standard_normal_inv_cdf(p);
            assert!((x_rec - x).abs() < 1e-14, "x={x}, p={p}, x_rec={x_rec}");
        }
        // Central + moderate upper tail (where 1 - p retains >= 40 significand bits)
        for i in 1..=35 {
            let x = i as f64 * 0.1;
            let p = standard_normal_cdf(x);
            let x_rec = standard_normal_inv_cdf(p);
            assert!((x_rec - x).abs() < 1e-12, "x={x}, p={p}, x_rec={x_rec}");
        }
    }
}
