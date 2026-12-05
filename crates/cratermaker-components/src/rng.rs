//! The random number generator of a simulation and the distributions drawn from it.
//!
//! One generator, a ChaCha8 stream from `rand_chacha`, drives every stochastic step of a simulation, so that a run
//! is reproducible from its seed and can be resumed exactly from its saved [`RngState`]. Per-crater draws that must
//! not depend on the order craters are made in use their own generator, seeded from a value drawn from the main one.
//!
//! The distributions follow the definitions of numpy's `Generator` where it has one (the uniform deviate is
//! `low + (high - low) * u`), but the random streams are not numpy's.

use rand::{Rng, RngExt, SeedableRng};
use rand_chacha::ChaCha8Rng;
use rand_distr::{Distribution, Poisson, StandardNormal};
use statrs::distribution::ContinuousCDF;

/// The generator type of a simulation.
pub type SimRng = ChaCha8Rng;

/// The name of the generator algorithm, saved with its state.
pub const GENERATOR_NAME: &str = "ChaCha8";

/// The complete state of a [`SimRng`]: the 256-bit key, the stream number and the position in the stream (in 32-bit words).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct RngState {
    pub seed: [u8; 32],
    pub stream: u64,
    pub word_pos: u128,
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

/// A deviate of the normal distribution of mean `loc` and standard deviation `scale` truncated to [lower, upper], drawn by
/// inverting the cumulative distribution. Bounds that lie entirely above the mean are mirrored below it, where the normal
/// cumulative distribution does not lose precision to rounding near 1.
pub fn truncated_normal<R: Rng + ?Sized>(rng: &mut R, loc: f64, scale: f64, lower: f64, upper: f64) -> Result<f64, String> {
    let a = (lower - loc) / scale;
    let b = (upper - loc) / scale;
    if !(scale > 0.0 && a < b) {
        return Err(format!(
            "truncated normal needs a positive scale and lower < upper: scale={scale}, lower={lower}, upper={upper}"
        ));
    }
    let q = random(rng);
    let flip = a > 0.0;
    let (lo, hi, p) = if flip { (-b, -a, 1.0 - q) } else { (a, b, q) };
    let n = statrs::distribution::Normal::standard();
    let cdf_lo = n.cdf(lo);
    let x = n.inverse_cdf(cdf_lo + p * (n.cdf(hi) - cdf_lo));
    Ok((if flip { -x } else { x }) * scale + loc)
}

/// A uniform integer in [low, high); the range must lie within int64 (so `high` may be 2^63).
pub fn integer<R: Rng + ?Sized>(rng: &mut R, low: i128, high: i128) -> Result<i64, String> {
    if high <= low {
        return Err(format!("integer range is empty: low={low}, high={high}"));
    }
    if low < i64::MIN as i128 || high - 1 > i64::MAX as i128 {
        return Err(format!("integer range [{low}, {high}) does not fit in int64"));
    }
    Ok(rng.random_range(low..high) as i64)
}

/// A Poisson deviate with mean `lam` (0 when `lam` is 0).
pub fn poisson<R: Rng + ?Sized>(rng: &mut R, lam: f64) -> Result<u64, String> {
    if lam == 0.0 {
        return Ok(0);
    }
    let dist = Poisson::new(lam).map_err(|e| format!("invalid Poisson mean {lam}: {e}"))?;
    Ok(dist.sample(rng) as u64)
}

/// The cumulative distribution of a set of weights, normalized to end at 1.
pub fn weights_to_cdf(weights: &[f64]) -> Result<Vec<f64>, String> {
    if weights.is_empty() {
        return Err("weights must not be empty".into());
    }
    if weights.iter().any(|w| !(w.is_finite() && *w >= 0.0)) {
        return Err("weights must be finite and non-negative".into());
    }
    let mut cdf = Vec::with_capacity(weights.len());
    let mut total = 0.0;
    for w in weights {
        total += w;
        cdf.push(total);
    }
    if total <= 0.0 {
        return Err("weights must not all be zero".into());
    }
    cdf.iter_mut().for_each(|c| *c /= total);
    Ok(cdf)
}

/// An index drawn with the probabilities of a cumulative distribution from [`weights_to_cdf`].
#[inline]
pub fn weighted_index<R: Rng + ?Sized>(rng: &mut R, cdf: &[f64]) -> usize {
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
}
