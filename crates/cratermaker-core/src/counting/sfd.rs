//! Crater size-frequency distribution (SFD) statistics, credible bounds, binning,
//! Shifted Adaptive Smooth Histograms (SASH), Gaussian KDE, and saturation/equilibrium models.
//!
//! Implements CATWG (1979), Michael (2013), Robbins et al. (2018), Minton et al. (2019),
//! and Bell & Robbins (2026) in pure Rust.

use crate::math::{geomspace, interp_clamped as interp_clamped_slice};
use crate::rng::standard_normal_inv_cdf;
use crate::{CratermakerError, Result};
use std::f64::consts::{LN_10, PI, SQRT_2, TAU};

/// Central 1-sigma Gaussian-equivalent lower tail probability `(1 - erf(1/sqrt(2))) / 2`.
pub const P_1SIGMA_LO: f64 = 0.15865525393145707;
/// Central 1-sigma Gaussian-equivalent upper tail probability `(1 + erf(1/sqrt(2))) / 2`.
pub const P_1SIGMA_HI: f64 = 0.8413447460685429;
/// One-sided 1-sigma upper credible probability when `N = 0` (`erf(1/sqrt(2))`).
pub const P_1SIGMA_UPPER_0: f64 = 0.6826894921370859;

/// Melosh (1989) geometric crater saturation coefficient (`N(>D) = 1.54 D^-2`).
pub const MELOSH_GEOM_SATURATION_COEF: f64 = 1.54;

/// Radius-normalized geometric saturation coefficient `N(>r) * r^2 = 1.54 / 4 = 0.385` (Melosh 1989; Minton et al. 2019).
pub const NEQ1_GEOM_SATURATION_COEF: f64 = 0.25 * MELOSH_GEOM_SATURATION_COEF;

/// Hartmann (1984) empirical equilibrium fraction of geometric saturation (`0.10`; Minton et al. 2019).
pub const HARTMANN_EQUILIBRIUM_FACTOR: f64 = 0.10;

/// Default number of face-tag layers used for crater counting.
pub const COUNTING_N_LAYER: usize = 8;

/// Minimum number of mesh faces required in a crater tagging region for recognition.
pub const MIN_FACE_FOR_COUNTING: usize = 100;

/// Default evaluation grid point count for the SASH differential estimator.
pub const DEFAULT_SASH_N_POINTS: usize = 500;
/// Default logarithmic bin density per decade for the SASH estimator.
pub const DEFAULT_SASH_BINS_PER_DECADE: f64 = 12.0;
/// Default adaptive bin-width growth multiplier when fewer than [`DEFAULT_SASH_MIN_COUNT`] craters fall in a bin.
pub const DEFAULT_SASH_GROWTH_RATE: f64 = 1.25;
/// Default minimum crater count required before closing an adaptive SASH bin.
pub const DEFAULT_SASH_MIN_COUNT: usize = 2;
/// Default number of shifted histogram grids averaged in SASH.
pub const DEFAULT_SASH_N_SHIFTS: usize = 60;
/// Default number of local power-law slope refinement iterations in SASH.
pub const DEFAULT_SASH_N_ITERATIONS: usize = 5;
/// Default minimum fractional width (in base log-bin units) of the smallest SASH bin.
pub const DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION: f64 = 0.3;
/// Standard reference crater diameters `D` in meters (`0.1, 1, 4, 10, 20, 64 km`) used in `N(D)` chronology reporting.
pub const STANDARD_REF_DIAMETERS_M: [f64; 6] =
    [100.0, 1_000.0, 4_000.0, 10_000.0, 20_000.0, 64_000.0];

/// Built-in crater equilibrium models expressed as `(name, f_geometric, label)`.
pub fn equilibrium_models() -> [(&'static str, f64, &'static str); 3] {
    [
        ("minton2019", 0.0218, "Equilibrium (Minton et al. 2019)"),
        (
            "trask1966",
            10.0_f64.powf(-1.1) / MELOSH_GEOM_SATURATION_COEF,
            "Equilibrium (Trask 1966)",
        ),
        ("hartmann1984", 0.10, "Equilibrium (Hartmann 1984)"),
    ]
}

/// Mesh-tagging completeness diameter (m) from the finest face area (m²).
#[inline]
pub fn completeness_diameter(min_face_area: f64) -> f64 {
    2.0 * (MIN_FACE_FOR_COUNTING as f64 * min_face_area.max(0.0) / PI).sqrt()
}

/// Canonical SFD y-axis presentation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Presentation {
    /// Cumulative number density `N(>D)` (`m^-2`).
    Cumulative,
    /// Differential number density `-dN/dD` (`m^-3`).
    Differential,
    /// Relative (R-plot) dimensionless density `D^3 (-dN/dD)`.
    Relative,
    /// Hartmann incremental density normalized to `sqrt(2)` bins (`m^-2`).
    Hartmann,
}

impl Presentation {
    /// Canonical lowercase string identifier.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Cumulative => "cumulative",
            Self::Differential => "differential",
            Self::Relative => "relative",
            Self::Hartmann => "hartmann",
        }
    }

    /// Parse a presentation string or alias (`"csfd"`, `"dsfd"`, `"rplot"`, `"r-plot"`, `"r"`).
    pub fn parse(value: &str) -> Result<Self> {
        match value.trim().to_ascii_lowercase().as_str() {
            "cumulative" | "csfd" => Ok(Self::Cumulative),
            "differential" | "dsfd" => Ok(Self::Differential),
            "relative" | "rplot" | "r-plot" | "r" => Ok(Self::Relative),
            "hartmann" => Ok(Self::Hartmann),
            _ => Err(CratermakerError::InvalidInput(format!(
                "Unknown SFD presentation '{value}'. Valid options: cumulative, differential, hartmann, relative."
            ))),
        }
    }

    /// Default estimation method for this presentation.
    pub fn default_method(self) -> &'static str {
        match self {
            Self::Cumulative => "step",
            Self::Differential | Self::Relative => "sash",
            Self::Hartmann => "binned",
        }
    }

    /// Compatible estimation methods for this presentation.
    pub fn valid_methods(self) -> &'static [&'static str] {
        match self {
            Self::Cumulative => &["step", "points", "binned"],
            Self::Differential | Self::Relative => &["sash", "binned", "kde"],
            Self::Hartmann => &["binned"],
        }
    }

    /// Validate or resolve `"auto"` to a canonical method string.
    pub fn validate_method(self, method: &str) -> Result<&'static str> {
        let m = method.trim().to_ascii_lowercase();
        if m == "auto" {
            return Ok(self.default_method());
        }
        let valid = self.valid_methods();
        for &v in valid {
            if v == m {
                return Ok(v);
            }
        }
        Err(CratermakerError::InvalidInput(format!(
            "Method '{method}' is not compatible with '{}' y-axis. Valid methods for '{}': {valid:?}.",
            self.as_str(),
            self.as_str(),
        )))
    }
}

/// Cancellation-free evaluation of `a * ln(x) - x - ln(Gamma(a))` for `a > 0`, `x > 0`.
fn log_gamma_kernel(a: f64, x: f64) -> f64 {
    if a < 10.0 {
        return a * x.ln() - x - libm::lgamma(a);
    }
    let inv_a = 1.0 / a;
    let inv_a2 = inv_a * inv_a;
    let stirling_rem = inv_a
        * (1.0 / 12.0
            + inv_a2
                * (-1.0 / 360.0
                    + inv_a2 * (1.0 / 1260.0 + inv_a2 * (-1.0 / 1680.0 + inv_a2 / 1188.0))));
    let u = (x - a) * inv_a;
    let deviance = if u.abs() < 1e-2 {
        let mut s = 0.0_f64;
        let mut pow = 1.0_f64;
        for m in 0..12 {
            s += pow / (m + 2) as f64;
            pow *= -u;
        }
        -a * u * u * s
    } else {
        a * (u.ln_1p() - u)
    };
    deviance + 0.5 * (a / TAU).ln() - stirling_rem
}

/// Regularized lower and upper incomplete gamma `(P(a, x), Q(a, x))` for `a > 0`, `x >= 0`,
/// evaluated from the NIST DLMF §8.7.3 ascending power series (`x < a + 1`) and NIST DLMF §8.9.2
/// Legendre continued fraction (`x >= a + 1`) via rescaled Euler-Wallis continuants.
fn regularized_gamma_pq(a: f64, x: f64) -> (f64, f64) {
    if x <= 0.0 {
        return (0.0, 1.0);
    }
    let log_pref = log_gamma_kernel(a, x);
    if log_pref < -745.0 {
        return if x < a { (0.0, 1.0) } else { (1.0, 0.0) };
    }
    let pref = log_pref.exp();
    let max_terms = 300 + (15.0 * a.sqrt()) as usize;
    if x < a + 1.0 {
        // NIST DLMF 8.7.3: P(a, x) = (x^a e^-x / Gamma(a)) * sum_{k=0}^inf x^k / (a (a + 1) ... (a + k))
        let mut denom = a;
        let mut term = 1.0 / a;
        let mut series = term;
        for _ in 0..max_terms {
            denom += 1.0;
            term *= x / denom;
            series += term;
            if term.abs() <= series.abs() * 1e-16 {
                break;
            }
        }
        let p = (pref * series).clamp(0.0, 1.0);
        (p, 1.0 - p)
    } else {
        // NIST DLMF 8.9.2: Q(a, x) = (x^a e^-x / Gamma(a)) / (beta_0 + K_{k=1}^inf (alpha_k / beta_k))
        // with beta_k = x + 2k + 1 - a and alpha_k = -k (k - a).
        let beta0 = (x + 1.0 - a).max(f64::MIN_POSITIVE);
        let mut p_prev = 0.0_f64;
        let mut q_prev = 1.0_f64;
        let mut p_curr = 1.0_f64;
        let mut q_curr = beta0;
        let mut ratio = p_curr / q_curr;
        for k in 1..=max_terms {
            let kf = k as f64;
            let alpha = -kf * (kf - a);
            let beta = x + 2.0 * kf + 1.0 - a;
            let p_next = beta * p_curr + alpha * p_prev;
            let q_next = beta * q_curr + alpha * q_prev;
            p_prev = p_curr;
            q_prev = q_curr;
            p_curr = p_next;
            q_curr = q_next;

            let scale = q_curr.abs();
            if scale > 1e100 || (scale > 0.0 && scale < 1e-100) {
                let inv = 1.0 / scale;
                p_prev *= inv;
                q_prev *= inv;
                p_curr *= inv;
                q_curr *= inv;
            }
            if q_curr != 0.0 {
                let next_ratio = p_curr / q_curr;
                if (next_ratio - ratio).abs() <= 1e-16 * next_ratio.abs() {
                    ratio = next_ratio;
                    break;
                }
                ratio = next_ratio;
            }
        }
        let q = (pref * ratio).clamp(0.0, 1.0);
        (1.0 - q, q)
    }
}

/// Quantile (inverse CDF) of the standard `Gamma(a, scale=1)` distribution for `a > 0` and `p in (0, 1)`.
pub fn gamma_ppf(p: f64, a: f64) -> f64 {
    if p <= 0.0 {
        return 0.0;
    }
    if p >= 1.0 {
        return f64::INFINITY;
    }
    if (a - 1.0).abs() <= 1e-15 {
        return -(-p).ln_1p();
    }

    let mut x = if a >= 0.5 {
        let z = standard_normal_inv_cdf(p);
        let inv_9a = 1.0 / (9.0 * a);
        let w = (1.0 - inv_9a + z * inv_9a.sqrt()).max(0.05);
        (a * w * w * w).max(1e-12)
    } else {
        (p * libm::tgamma(a + 1.0)).powf(1.0 / a).max(1e-12)
    };

    let mut lo = 0.0_f64;
    let mut hi = f64::INFINITY;
    let q_target = 1.0 - p;

    for _ in 0..32 {
        let (p_cur, q_cur) = regularized_gamma_pq(a, x);
        let err = if p <= 0.5 {
            p_cur - p
        } else {
            q_target - q_cur
        };
        if err.abs() <= 1e-15 * p.min(q_target) {
            break;
        }
        if err < 0.0 {
            lo = lo.max(x);
        } else {
            hi = hi.min(x);
        }
        let log_pdf = log_gamma_kernel(a, x) - x.ln();
        let pdf = log_pdf.exp();
        let next_x = if pdf > 0.0 && pdf.is_finite() {
            let t = err / pdf;
            let ratio_d2_d1 = (a - 1.0) / x - 1.0;
            let denom = (1.0 - 0.5 * t * ratio_d2_d1).clamp(0.2, 5.0);
            x - t / denom
        } else {
            f64::NAN
        };
        let x_new = if next_x.is_finite() && next_x > lo && next_x < hi {
            next_x
        } else if hi.is_finite() {
            if lo > 0.0 { (lo * hi).sqrt() } else { 0.5 * hi }
        } else {
            x * 2.0
        };
        if (x_new - x).abs() <= 1e-15 * x {
            x = x_new;
            break;
        }
        x = x_new;
    }
    x
}

/// Compute 1-sigma lower and upper count bounds `(lo, hi)` for Poisson counts `N`.
pub fn compute_count_errors(counts: &[f64], method: &str) -> Result<(Vec<f64>, Vec<f64>)> {
    let m = method.trim().to_ascii_lowercase();
    let n_len = counts.len();
    let mut lo = Vec::with_capacity(n_len);
    let mut hi = Vec::with_capacity(n_len);
    match m.as_str() {
        "sqrt" => {
            for &n in counts {
                let err = n.max(0.0).sqrt();
                lo.push((n - err).max(0.0));
                hi.push(n + err);
            }
            Ok((lo, hi))
        }
        "gamma_log" | "gamma_linear" => {
            let hi_zero = gamma_ppf(P_1SIGMA_UPPER_0, 1.0);
            for &n in counts {
                if n <= 0.0 {
                    lo.push(0.0);
                    hi.push(hi_zero);
                } else {
                    lo.push(gamma_ppf(P_1SIGMA_LO, n + 1.0));
                    hi.push(gamma_ppf(P_1SIGMA_HI, n + 1.0));
                }
            }
            Ok((lo, hi))
        }
        _ => Err(CratermakerError::InvalidInput(format!(
            "Unknown error method '{method}'. Choose from 'gamma_log', 'gamma_linear', or 'sqrt'."
        ))),
    }
}

/// Generate standard logarithmic crater diameter bin edges covering `[d_min, d_max]`.
pub fn make_diameter_bins(d_min: f64, d_max: f64, binning: &str) -> Result<Vec<f64>> {
    if !(d_min > 0.0 && d_max > d_min && d_min.is_finite() && d_max.is_finite()) {
        return Err(CratermakerError::InvalidInput(format!(
            "Expected 0 < d_min < d_max, got d_min={d_min}, d_max={d_max}."
        )));
    }
    let bins: Vec<f64> = if binning == "pseudo-log" {
        const BASE_VALS: [f64; 18] = [
            1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0,
            9.0,
        ];
        let lo_exp = d_min.log10().floor() as i32;
        let hi_exp = (d_max.log10() + 0.1).ceil() as i32;
        let mut out = Vec::with_capacity(((hi_exp - lo_exp + 1).max(1) as usize) * BASE_VALS.len());
        for exp in lo_exp..=hi_exp {
            let dec = 10.0_f64.powi(exp);
            for &bv in &BASE_VALS {
                out.push(dec * bv);
            }
        }
        out
    } else {
        let log10_2 = 2.0_f64.log10();
        let bpd = match binning {
            "x2" => 1.0 / log10_2,
            "root-2" => 2.0 / log10_2,
            "4th-root-2" => 4.0 / log10_2,
            "10/decade" => 10.0,
            "20/decade" => 20.0,
            _ => {
                return Err(CratermakerError::InvalidInput(format!(
                    "Unknown binning '{binning}'. Valid options: ('x2', 'root-2', '4th-root-2', '10/decade', '20/decade', 'pseudo-log')."
                )));
            }
        };
        let b_start = (d_min.log10() * bpd).floor() as i64 - 1;
        let b_end = (d_max.log10() * bpd).ceil() as i64 + 1;
        (b_start..=b_end)
            .map(|b| 10.0_f64.powf(b as f64 / bpd))
            .collect()
    };

    // Include one bin edge below d_min and one strictly above d_max
    let i0 = bins.partition_point(|&v| v <= d_min).saturating_sub(1);
    let i1 = (bins.partition_point(|&v| v < d_max) + 1).min(bins.len());
    Ok(bins[i0..i1].to_vec())
}

/// Exponential binning bias correction factor from Michael (2013), Section 5.
#[inline]
pub fn bin_bias_correction_scalar(beta: f64, slope_k: f64) -> f64 {
    if slope_k.abs() < 1e-6 {
        1.0
    } else {
        let num = beta.powf(0.5 * slope_k) - beta.powf(-0.5 * slope_k);
        let root_b = beta.sqrt();
        let den = slope_k * (root_b - 1.0 / root_b);
        num / den
    }
}

/// Computed crater size-frequency distribution arrays.
#[derive(Clone, Debug)]
pub struct SfdData {
    /// Canonical presentation identifier (`"cumulative"`, `"differential"`, `"relative"`, or `"hartmann"`).
    pub presentation: &'static str,
    /// Estimator method used (`"step"`, `"points"`, `"binned"`, `"sash"`, or `"kde"`).
    pub method: String,
    /// Representative crater diameters for each SFD evaluation point.
    pub x: Vec<f64>,
    /// Evaluated SFD values at `x`.
    pub y: Vec<f64>,
    /// Optional lower 1-sigma credible bounds corresponding to `y`.
    pub y_lo: Option<Vec<f64>>,
    /// Optional upper 1-sigma credible bounds corresponding to `y`.
    pub y_hi: Option<Vec<f64>>,
    /// Optional bin or step edges associated with the estimator.
    pub edges: Option<Vec<f64>>,
    /// Optional raw or cumulative crater counts per point/bin.
    pub counts: Option<Vec<f64>>,
    /// Number of valid craters included in the SFD calculation.
    pub n_craters: usize,
}

/// Filter finite positive crater diameters in `[d_min, d_max]`.
pub fn clean_diameters(diameters: &[f64], d_min: Option<f64>, d_max: Option<f64>) -> Vec<f64> {
    diameters
        .iter()
        .copied()
        .filter(|&d| {
            d.is_finite()
                && d > 0.0
                && d_min.is_none_or(|lo| d >= lo)
                && d_max.is_none_or(|hi| d <= hi)
        })
        .collect()
}

/// Extract crater diameters in meters from columnar arrays (`radius`, `diameter`, or `semimajor_axis`),
/// optionally coalescing non-NaN measured equivalents (`measured_radius`, `measured_diameter`, or `measured_semimajor_axis`)
/// and filtering to finite positive values within `[d_min, d_max]`.
#[allow(clippy::too_many_arguments)]
pub fn resolve_diameters_from_columns(
    radius: Option<&[f64]>,
    diameter: Option<&[f64]>,
    semimajor_axis: Option<&[f64]>,
    measured_radius: Option<&[f64]>,
    measured_diameter: Option<&[f64]>,
    measured_semimajor_axis: Option<&[f64]>,
    use_measured_properties: bool,
    filter_bounds: bool,
    d_min: Option<f64>,
    d_max: Option<f64>,
) -> Result<Vec<f64>> {
    let mut out: Vec<f64> = if let Some(r) = radius {
        r.iter().map(|&v| 2.0 * v).collect()
    } else if let Some(d) = diameter {
        d.to_vec()
    } else if let Some(a) = semimajor_axis {
        a.iter().map(|&v| 2.0 * v).collect()
    } else {
        return Ok(Vec::new());
    };
    let n = out.len();

    if use_measured_properties {
        if let Some(mr) = measured_radius {
            if mr.len() != n {
                return Err(CratermakerError::DimensionMismatch(
                    "measured_radius length mismatch".into(),
                ));
            }
            for i in 0..n {
                let dm = 2.0 * mr[i];
                if !dm.is_nan() {
                    out[i] = dm;
                }
            }
        } else if let Some(md) = measured_diameter {
            if md.len() != n {
                return Err(CratermakerError::DimensionMismatch(
                    "measured_diameter length mismatch".into(),
                ));
            }
            for i in 0..n {
                let dm = md[i];
                if !dm.is_nan() {
                    out[i] = dm;
                }
            }
        } else if let Some(ma) = measured_semimajor_axis {
            if ma.len() != n {
                return Err(CratermakerError::DimensionMismatch(
                    "measured_semimajor_axis length mismatch".into(),
                ));
            }
            for i in 0..n {
                let dm = 2.0 * ma[i];
                if !dm.is_nan() {
                    out[i] = dm;
                }
            }
        }
    }

    if filter_bounds {
        Ok(clean_diameters(&out, d_min, d_max))
    } else {
        Ok(out)
    }
}

/// Histogram counts over monotonically increasing bin edges where the final bin is right-inclusive.
fn histogram_counts(diameters: &[f64], bins: &[f64]) -> Vec<usize> {
    let n_bins = bins.len().saturating_sub(1);
    let mut counts = vec![0usize; n_bins];
    if n_bins == 0 {
        return counts;
    }
    let first = bins[0];
    let last = bins[n_bins];
    for &d in diameters {
        if d < first || d > last {
            continue;
        }
        let idx = if d == last {
            n_bins - 1
        } else {
            let p = bins.partition_point(|&edge| edge <= d);
            if p == 0 {
                continue;
            }
            (p - 1).min(n_bins - 1)
        };
        counts[idx] += 1;
    }
    counts
}

/// Compute a cumulative crater size-frequency distribution `N(>D)`.
#[allow(clippy::too_many_arguments)]
pub fn compute_cumulative(
    diameters: &[f64],
    area: f64,
    method: &str,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
    step_midpoints: bool,
) -> Result<SfdData> {
    if !(area > 0.0 && area.is_finite()) {
        return Err(CratermakerError::InvalidInput(format!(
            "Counting area must be positive, got {area}."
        )));
    }
    let mut d = clean_diameters(diameters, d_min, d_max);
    let n_craters = d.len();
    if n_craters == 0 {
        return Ok(SfdData {
            presentation: "cumulative",
            method: method.to_string(),
            x: Vec::new(),
            y: Vec::new(),
            y_lo: Some(Vec::new()),
            y_hi: Some(Vec::new()),
            edges: Some(Vec::new()),
            counts: Some(Vec::new()),
            n_craters: 0,
        });
    }

    match method {
        "step" => {
            d.sort_by(|a, b| b.total_cmp(a));
            let n_arr: Vec<f64> = (1..=n_craters).map(|i| i as f64).collect();
            let d_hi = d_max.map_or(d[0] * 1.5, |hi| hi.max(d[0] * 1.5));
            let d_lo = d_min.map_or(d[n_craters - 1], |lo| lo.min(d[n_craters - 1]));
            let mut edges = Vec::with_capacity(n_craters + 2);
            edges.push(d_hi);
            edges.extend_from_slice(&d);
            edges.push(d_lo);

            let mut y = Vec::with_capacity(n_craters + 1);
            y.push(f64::NAN);
            for &ni in &n_arr {
                y.push(ni / area);
            }

            let (y_lo, y_hi) = if let Some(em) = error_method {
                let (lo_n, hi_n) = compute_count_errors(&n_arr, em)?;
                let (lo_0, hi_0) = compute_count_errors(&[0.0], em)?;
                let mut yl = Vec::with_capacity(n_craters + 1);
                let mut yh = Vec::with_capacity(n_craters + 1);
                yl.push(lo_0[0] / area);
                yh.push(hi_0[0] / area);
                for i in 0..n_craters {
                    yl.push(lo_n[i] / area);
                    yh.push(hi_n[i] / area);
                }
                (Some(yl), Some(yh))
            } else {
                (None, None)
            };

            Ok(SfdData {
                presentation: "cumulative",
                method: "step".to_string(),
                x: d,
                y,
                y_lo,
                y_hi,
                edges: Some(edges),
                counts: Some(n_arr),
                n_craters,
            })
        }
        "points" => {
            d.sort_by(|a, b| b.total_cmp(a));
            let mut n_arr: Vec<f64> = (1..=n_craters).map(|i| i as f64).collect();
            let x_pts = if step_midpoints && n_craters > 1 {
                let mut xp: Vec<f64> = (0..n_craters - 1)
                    .map(|i| (d[i] * d[i + 1]).sqrt())
                    .collect();
                if let Some(lo) = d_min {
                    xp.push((d[n_craters - 1] * lo).sqrt());
                } else {
                    n_arr.pop();
                }
                xp
            } else {
                d
            };
            let y: Vec<f64> = n_arr.iter().map(|&ni| ni / area).collect();
            let (y_lo, y_hi) = if let Some(em) = error_method {
                let (lo_n, hi_n) = compute_count_errors(&n_arr, em)?;
                (
                    Some(lo_n.into_iter().map(|v| v / area).collect()),
                    Some(hi_n.into_iter().map(|v| v / area).collect()),
                )
            } else {
                (None, None)
            };
            Ok(SfdData {
                presentation: "cumulative",
                method: "points".to_string(),
                x: x_pts,
                y,
                y_lo,
                y_hi,
                edges: None,
                counts: Some(n_arr),
                n_craters,
            })
        }
        "binned" => {
            let d_min_obs = d.iter().copied().fold(f64::INFINITY, f64::min);
            let d_max_obs = d.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let lo_edge = d_min.unwrap_or(d_min_obs);
            let mut hi_edge = d_max.unwrap_or(d_max_obs);
            if hi_edge <= lo_edge {
                hi_edge = lo_edge * 1.1;
            }
            let bins = make_diameter_bins(lo_edge, hi_edge, binning)?;
            let counts = histogram_counts(&d, &bins);
            let n_bins = counts.len();
            let mut ncum = vec![0.0_f64; n_bins];
            let mut running = 0usize;
            for j in (0..n_bins).rev() {
                running += counts[j];
                ncum[j] = running as f64;
            }
            let mut x_pts = Vec::new();
            let mut n_use = Vec::new();
            for j in 0..n_bins {
                if counts[j] > 0 {
                    x_pts.push(bins[j]);
                    n_use.push(ncum[j]);
                }
            }
            let y: Vec<f64> = n_use.iter().map(|&ni| ni / area).collect();
            let (y_lo, y_hi) = if let Some(em) = error_method {
                let (lo_n, hi_n) = compute_count_errors(&n_use, em)?;
                (
                    Some(lo_n.into_iter().map(|v| v / area).collect()),
                    Some(hi_n.into_iter().map(|v| v / area).collect()),
                )
            } else {
                (None, None)
            };
            Ok(SfdData {
                presentation: "cumulative",
                method: "binned".to_string(),
                x: x_pts,
                y,
                y_lo,
                y_hi,
                edges: Some(bins),
                counts: Some(n_use),
                n_craters,
            })
        }
        _ => Err(CratermakerError::InvalidInput(format!(
            "Unsupported cumulative method '{method}'."
        ))),
    }
}

#[inline]
fn tp_pdf_in_bin(x: f64, d_lo: f64, d_hi: f64, alpha: f64) -> f64 {
    if alpha.abs() < 1e-4 {
        return 1.0 / (x * (d_hi / d_lo).ln());
    }
    let ratio = d_lo / d_hi;
    if alpha > 0.0 {
        (alpha / d_lo) * (x / d_lo).powf(-(alpha + 1.0)) / (1.0 - ratio.powf(alpha))
    } else {
        (-alpha / d_hi) * (x / d_hi).powf(-(alpha + 1.0)) / (1.0 - ratio.powf(-alpha))
    }
}

#[allow(clippy::too_many_arguments)]
fn adaptive_sash_bins(
    ds_sorted: &[f64],
    d_min: f64,
    d_max: f64,
    w0: f64,
    shift_frac: f64,
    growth_rate: f64,
    min_count: usize,
    smallest_bin_min_fraction: f64,
) -> Vec<f64> {
    let mut edges = vec![d_min];
    let first_frac = shift_frac.max(smallest_bin_min_fraction);
    let mut cur = d_min * w0.powf(first_frac);
    let mut i_start = ds_sorted.partition_point(|&v| v < d_min);
    let n_tot = ds_sorted.len();
    let d_last = ds_sorted[n_tot - 1];
    let mut step = w0;
    while cur < d_max {
        let i_end = ds_sorted.partition_point(|&v| v < cur);
        if (i_end - i_start) >= min_count || cur >= d_last {
            edges.push(cur);
            i_start = i_end;
            step = w0;
            cur *= step;
        } else {
            step *= growth_rate;
            cur *= step;
        }
        if i_start >= n_tot && *edges.last().unwrap_or(&0.0) >= d_last {
            break;
        }
    }
    if *edges.last().unwrap_or(&0.0) < d_max {
        edges.push(d_max);
    }
    edges
}

/// Configuration parameters for the Shifted Adaptive Smooth Histogram (SASH) estimator.
#[derive(Clone, Copy, Debug)]
pub struct SashConfig {
    /// Base logarithmic bin density per decade.
    pub bins_per_decade: f64,
    /// Multiplicative bin-width expansion factor when count is below `min_count`.
    pub growth_rate: f64,
    /// Minimum crater count sought per adaptive bin.
    pub min_count: usize,
    /// Number of shifted histogram grids averaged across `[0, 1]` bin phases.
    pub n_shifts: usize,
    /// Number of within-bin power-law slope refinement iterations.
    pub n_iterations: usize,
    /// Number of log-spaced diameter evaluation points.
    pub n_points: usize,
    /// Minimum fractional width of the first shifted bin at `d_min`.
    pub smallest_bin_min_fraction: f64,
}

impl Default for SashConfig {
    fn default() -> Self {
        Self {
            bins_per_decade: DEFAULT_SASH_BINS_PER_DECADE,
            growth_rate: DEFAULT_SASH_GROWTH_RATE,
            min_count: DEFAULT_SASH_MIN_COUNT,
            n_shifts: DEFAULT_SASH_N_SHIFTS,
            n_iterations: DEFAULT_SASH_N_ITERATIONS,
            n_points: DEFAULT_SASH_N_POINTS,
            smallest_bin_min_fraction: DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION,
        }
    }
}

/// Compute Bell & Robbins (2026) Shifted Adaptive Smooth Histogram (SASH) differential density.
pub fn compute_sash_differential(
    diameters: &[f64],
    area: f64,
    d_min: Option<f64>,
    d_max: Option<f64>,
    cfg: &SashConfig,
) -> (Vec<f64>, Vec<f64>) {
    let mut ds = diameters.to_vec();
    ds.sort_by(|a, b| a.total_cmp(b));
    let lo = d_min.unwrap_or_else(|| ds[0] * 0.999);
    let mut hi = d_max.unwrap_or_else(|| ds[ds.len() - 1] * 1.5);
    if hi <= lo {
        hi = lo * 2.0;
    }
    ds.retain(|&v| v >= lo && v <= hi);
    if ds.len() < 2 {
        let n_grid = cfg.n_points.max(10);
        let x_grid = geomspace(lo, hi, n_grid);
        let y_nan = vec![f64::NAN; n_grid];
        return (x_grid, y_nan);
    }

    let n_points = cfg.n_points.max(2);
    let x_grid = geomspace(lo, hi, n_points);
    let w0 = 10.0_f64.powf(1.0 / cfg.bins_per_decade);
    let n_shifts = cfg.n_shifts.max(1);
    let eff_min_count = cfg.min_count.min((ds.len() / 4).max(1));

    let bins_list: Vec<Vec<f64>> = (0..n_shifts)
        .map(|s| {
            let frac = 1.0 - (s as f64) / (n_shifts as f64);
            adaptive_sash_bins(
                &ds,
                lo,
                hi,
                w0,
                frac,
                cfg.growth_rate,
                eff_min_count,
                cfg.smallest_bin_min_fraction,
            )
        })
        .collect();
    let counts_list: Vec<Vec<f64>> = bins_list
        .iter()
        .map(|b| {
            histogram_counts(&ds, b)
                .into_iter()
                .map(|c| c as f64)
                .collect()
        })
        .collect();
    let idx_list: Vec<Vec<usize>> = bins_list
        .iter()
        .map(|b| {
            b.iter()
                .map(|&edge| x_grid.partition_point(|&xg| xg < edge))
                .collect()
        })
        .collect();
    let mut alphas_list: Vec<Vec<f64>> = bins_list
        .iter()
        .map(|b| vec![2.5_f64; b.len() - 1])
        .collect();

    let eval_mean = |a_list: &[Vec<f64>]| -> Vec<f64> {
        let mut acc = vec![0.0_f64; n_points];
        for s in 0..n_shifts {
            let b = &bins_list[s];
            let cnt = &counts_list[s];
            let idx = &idx_list[s];
            let alp = &a_list[s];
            let n_bins = cnt.len();
            for j in 0..n_bins {
                if cnt[j] <= 0.0 {
                    continue;
                }
                let i0 = idx[j];
                let i1 = if j == n_bins - 1 {
                    n_points
                } else {
                    idx[j + 1]
                };
                let scale = cnt[j] / area;
                let (d_lo, d_hi, alpha) = (b[j], b[j + 1], alp[j]);
                for i in i0..i1 {
                    acc[i] += scale * tp_pdf_in_bin(x_grid[i], d_lo, d_hi, alpha);
                }
            }
        }
        let inv_shifts = 1.0 / n_shifts as f64;
        for v in &mut acc {
            *v *= inv_shifts;
        }
        acc
    };

    let mut mean_y = eval_mean(&alphas_list);
    let log_x: Vec<f64> = x_grid.iter().map(|&v| v.log10()).collect();
    let d_max_obs = ds[ds.len() - 1];
    let d_cap = d_max_obs * 1.25;

    for _ in 0..cfg.n_iterations {
        let log_y: Vec<f64> = mean_y.iter().map(|&v| v.max(1e-300).log10()).collect();
        for (s, b) in bins_list.iter().enumerate() {
            let alp = &mut alphas_list[s];
            for j in 0..alp.len() {
                let e_lo = b[j];
                let e_hi = b[j + 1].min(d_cap).max(e_lo * 1.001);
                let ly0 = interp_clamped_slice(e_lo.log10(), &log_x, &log_y);
                let ly1 = interp_clamped_slice(e_hi.log10(), &log_x, &log_y);
                let run = (e_hi / e_lo).log10().max(1e-6);
                let slope = -(ly1 - ly0) / run - 1.0;
                alp[j] = slope.clamp(-1.5, 8.0);
            }
        }
        mean_y = eval_mean(&alphas_list);
    }

    let mut out_x = Vec::with_capacity(n_points);
    let mut out_y = Vec::with_capacity(n_points);
    for (x, y) in x_grid.into_iter().zip(mean_y) {
        if x <= d_max_obs {
            out_x.push(x);
            out_y.push(y);
        }
    }
    (out_x, out_y)
}

/// Bandwidth rule for 1-D Gaussian KDE in `log10(D)` space.
#[derive(Clone, Copy, Debug)]
pub enum KdeBandwidth {
    /// Silverman's rule of thumb `(3 n / 4)^(-1/5)`.
    Silverman,
    /// Scott's rule `n^(-1/5)`.
    Scott,
    /// Explicit positive dimensionless bandwidth multiplier relative to `std(log10 D)`.
    Scalar(f64),
}

impl KdeBandwidth {
    /// Parse a named bandwidth rule (`"silverman"` or `"scott"`, case-insensitive).
    pub fn from_str_rule(name: &str) -> Result<Self> {
        match name.trim().to_ascii_lowercase().as_str() {
            "silverman" => Ok(Self::Silverman),
            "scott" => Ok(Self::Scott),
            _ => Err(CratermakerError::InvalidInput(format!(
                "Unknown KDE bandwidth rule '{name}'. Expected 'silverman' or 'scott'."
            ))),
        }
    }
}

/// Compute Robbins et al. (2018) 1-D Gaussian KDE differential SFD in `log10(D)` space.
pub fn compute_kde_differential(
    diameters: &[f64],
    area: f64,
    d_min: Option<f64>,
    d_max: Option<f64>,
    bandwidth: KdeBandwidth,
    n_points: usize,
) -> Result<(Vec<f64>, Vec<f64>)> {
    let n = diameters.len();
    let d_min_obs = diameters.iter().copied().fold(f64::INFINITY, f64::min);
    let d_max_obs = diameters.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let lo = d_min.unwrap_or(d_min_obs);
    let hi = d_max.unwrap_or(d_max_obs);
    if hi <= lo || n < 2 {
        return Ok((Vec::new(), Vec::new()));
    }
    let log_d: Vec<f64> = diameters.iter().map(|&v| v.log10()).collect();
    let mean = log_d.iter().sum::<f64>() / n as f64;
    let var = log_d
        .iter()
        .map(|&u| {
            let diff = u - mean;
            diff * diff
        })
        .sum::<f64>()
        / (n - 1) as f64;
    let std_dev = var.max(0.0).sqrt();
    let factor = match bandwidth {
        KdeBandwidth::Scott => (n as f64).powf(-0.2),
        KdeBandwidth::Silverman => (0.75 * n as f64).powf(-0.2),
        KdeBandwidth::Scalar(f) => {
            if !(f > 0.0 && f.is_finite()) {
                return Err(CratermakerError::InvalidInput(format!(
                    "KDE bandwidth factor must be positive and finite, got {f}."
                )));
            }
            f
        }
    };
    let x_grid = geomspace(lo, hi.min(d_max_obs), n_points.max(2));
    let bw = factor * std_dev;
    if !(bw > 0.0 && bw.is_finite()) {
        return Ok((x_grid.clone(), vec![0.0; x_grid.len()]));
    }
    let inv_bw = 1.0 / bw;
    let norm = (n as f64 / area) / (n as f64 * bw * TAU.sqrt() * LN_10);
    let y: Vec<f64> = x_grid
        .iter()
        .map(|&xj| {
            let vj = xj.log10();
            let mut sum_exp = 0.0_f64;
            for &ui in &log_d {
                let z = (vj - ui) * inv_bw;
                sum_exp += (-0.5 * z * z).exp();
            }
            norm * sum_exp / xj
        })
        .collect();
    Ok((x_grid, y))
}

/// Compute a differential crater size-frequency distribution `-dN/dD`.
#[allow(clippy::too_many_arguments)]
pub fn compute_differential(
    diameters: &[f64],
    area: f64,
    method: &str,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
    apply_bin_bias: bool,
    kde_bandwidth: KdeBandwidth,
    sash_cfg: &SashConfig,
) -> Result<SfdData> {
    if !(area > 0.0 && area.is_finite()) {
        return Err(CratermakerError::InvalidInput(format!(
            "Counting area must be positive, got {area}."
        )));
    }
    let d = clean_diameters(diameters, d_min, d_max);
    let n_craters = d.len();
    if n_craters == 0 {
        return Ok(SfdData {
            presentation: "differential",
            method: method.to_string(),
            x: Vec::new(),
            y: Vec::new(),
            y_lo: Some(Vec::new()),
            y_hi: Some(Vec::new()),
            edges: Some(Vec::new()),
            counts: Some(Vec::new()),
            n_craters: 0,
        });
    }

    match method {
        "sash" => {
            let (x, y) = compute_sash_differential(&d, area, d_min, d_max, sash_cfg);
            Ok(SfdData {
                presentation: "differential",
                method: "sash".to_string(),
                x,
                y,
                y_lo: None,
                y_hi: None,
                edges: None,
                counts: None,
                n_craters,
            })
        }
        "kde" => {
            let (x, y) =
                compute_kde_differential(&d, area, d_min, d_max, kde_bandwidth, sash_cfg.n_points)?;
            Ok(SfdData {
                presentation: "differential",
                method: "kde".to_string(),
                x,
                y,
                y_lo: None,
                y_hi: None,
                edges: None,
                counts: None,
                n_craters,
            })
        }
        "binned" => {
            let d_min_obs = d.iter().copied().fold(f64::INFINITY, f64::min);
            let d_max_obs = d.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let lo = d_min.unwrap_or(d_min_obs);
            let mut hi = d_max.unwrap_or(d_max_obs);
            if hi <= lo {
                hi = lo * 1.1;
            }
            let bins = make_diameter_bins(lo, hi, binning)?;
            let counts = histogram_counts(&d, &bins);
            let mut x_pts = Vec::new();
            let mut n_use = Vec::new();
            let mut scales = Vec::new();
            for (j, &cnt) in counts.iter().enumerate() {
                if cnt > 0 {
                    let b0 = bins[j];
                    let b1 = bins[j + 1];
                    let width = b1 - b0;
                    let mut scale = 1.0 / (width * area);
                    if apply_bin_bias {
                        scale /= bin_bias_correction_scalar(b1 / b0, -3.0);
                    }
                    x_pts.push((b0 * b1).sqrt());
                    n_use.push(cnt as f64);
                    scales.push(scale);
                }
            }
            let y: Vec<f64> = n_use
                .iter()
                .zip(&scales)
                .map(|(&ni, &sc)| ni * sc)
                .collect();
            let (y_lo, y_hi) = if let Some(em) = error_method {
                let (lo_n, hi_n) = compute_count_errors(&n_use, em)?;
                (
                    Some(
                        lo_n.into_iter()
                            .zip(&scales)
                            .map(|(v, &sc)| v * sc)
                            .collect(),
                    ),
                    Some(
                        hi_n.into_iter()
                            .zip(&scales)
                            .map(|(v, &sc)| v * sc)
                            .collect(),
                    ),
                )
            } else {
                (None, None)
            };
            Ok(SfdData {
                presentation: "differential",
                method: "binned".to_string(),
                x: x_pts,
                y,
                y_lo,
                y_hi,
                edges: Some(bins),
                counts: Some(n_use),
                n_craters,
            })
        }
        _ => Err(CratermakerError::InvalidInput(format!(
            "Unsupported differential method '{method}'."
        ))),
    }
}

/// Compute a relative crater size-frequency distribution (`R(D) = D^3 (-dN/dD)`).
#[allow(clippy::too_many_arguments)]
pub fn compute_relative(
    diameters: &[f64],
    area: f64,
    method: &str,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
    kde_bandwidth: KdeBandwidth,
    sash_cfg: &SashConfig,
) -> Result<SfdData> {
    let mut res = compute_differential(
        diameters,
        area,
        method,
        binning,
        error_method,
        d_min,
        d_max,
        false,
        kde_bandwidth,
        sash_cfg,
    )?;
    res.presentation = "relative";
    for (i, &xi) in res.x.iter().enumerate() {
        let f = xi * xi * xi;
        res.y[i] *= f;
        if let Some(ref mut yl) = res.y_lo
            && i < yl.len()
        {
            yl[i] *= f;
        }
        if let Some(ref mut yh) = res.y_hi
            && i < yh.len()
        {
            yh[i] *= f;
        }
    }
    Ok(res)
}

/// Compute a Hartmann incremental crater size-frequency distribution (normalized to `sqrt(2)` bins).
pub fn compute_hartmann(
    diameters: &[f64],
    area: f64,
    binning: &str,
    error_method: Option<&str>,
    d_min: Option<f64>,
    d_max: Option<f64>,
) -> Result<SfdData> {
    let mut res = compute_differential(
        diameters,
        area,
        "binned",
        binning,
        error_method,
        d_min,
        d_max,
        false,
        KdeBandwidth::Silverman,
        &SashConfig::default(),
    )?;
    res.presentation = "hartmann";
    let c = SQRT_2 - 1.0;
    for (i, &xi) in res.x.iter().enumerate() {
        let f = xi * c;
        res.y[i] *= f;
        if let Some(ref mut yl) = res.y_lo
            && i < yl.len()
        {
            yl[i] *= f;
        }
        if let Some(ref mut yh) = res.y_hi
            && i < yh.len()
        {
            yh[i] *= f;
        }
    }
    Ok(res)
}

/// Evaluate Melosh (1989) geometric crater saturation (`N(>D) = 1.54 D^-2`) in `presentation`.
pub fn geometric_saturation_sfd(diameters: &[f64], presentation: Presentation) -> Vec<f64> {
    let c2 = 2.0 * MELOSH_GEOM_SATURATION_COEF;
    let hart_c = c2 * (SQRT_2 - 1.0);
    match presentation {
        Presentation::Cumulative => diameters
            .iter()
            .map(|&d| MELOSH_GEOM_SATURATION_COEF / (d * d))
            .collect(),
        Presentation::Differential => diameters.iter().map(|&d| c2 / (d * d * d)).collect(),
        Presentation::Relative => vec![c2; diameters.len()],
        Presentation::Hartmann => diameters.iter().map(|&d| hart_c / (d * d)).collect(),
    }
}

/// Evaluate an equilibrium SFD curve (`f_geometric * geometric_saturation_sfd`) in `presentation`.
pub fn equilibrium_sfd_curve(
    diameters: &[f64],
    presentation: Presentation,
    f_geometric: f64,
) -> Vec<f64> {
    let mut vals = geometric_saturation_sfd(diameters, presentation);
    for v in &mut vals {
        *v *= f_geometric;
    }
    vals
}

/// Compute shifted stencil evaluation diameters `(d * exp(-eps), d * exp(eps))` for [`cumulative_stencil_to_presentation`].
pub fn cumulative_stencil_grid(diameters: &[f64], eps: f64) -> (Vec<f64>, Vec<f64>) {
    let f_lo = (-eps).exp();
    let f_hi = eps.exp();
    let d_lo = diameters.iter().map(|&d| d * f_lo).collect();
    let d_hi = diameters.iter().map(|&d| d * f_hi).collect();
    (d_lo, d_hi)
}

/// Convert cumulative production evaluations `(n_cum, n_lo, n_hi)` at `(d, d * exp(-eps), d * exp(eps))`
/// into any SFD presentation.
pub fn cumulative_stencil_to_presentation(
    diameters: &[f64],
    n_cum: &[f64],
    n_lo: &[f64],
    n_hi: &[f64],
    eps: f64,
    presentation: Presentation,
) -> Vec<f64> {
    if presentation == Presentation::Cumulative {
        return n_cum.to_vec();
    }
    let inv_2eps = 1.0 / (2.0 * eps);
    let hart_c = SQRT_2 - 1.0;
    (0..diameters.len())
        .map(|i| {
            let d = diameters[i];
            let dln_n = (n_hi[i] / n_lo[i]).ln() * inv_2eps;
            let dif = -n_cum[i] * dln_n / d;
            match presentation {
                Presentation::Cumulative => n_cum[i],
                Presentation::Differential => dif,
                Presentation::Relative => d * d * d * dif,
                Presentation::Hartmann => dif * d * hart_c,
            }
        })
        .collect()
}

/// Generate the `sqrt(2)`-spaced midpoint evaluation grid `[D_mid_0, D_mid_1, ...]` and bin widths
/// for `R_to_CSFD` integration from `d` up to `d_lim`.
pub fn r_to_csfd_quadrature_nodes(d_start: f64, d_lim: f64) -> (Vec<f64>, Vec<f64>) {
    let mut mids = Vec::new();
    let mut widths = Vec::new();
    if !(d_start > 0.0 && d_start.is_finite() && d_lim > d_start) {
        return (mids, widths);
    }
    let mut d = d_start;
    while d < d_lim {
        let next = d * SQRT_2;
        mids.push(0.5 * (d + next));
        widths.push(next - d);
        d = next;
    }
    (mids, widths)
}

/// Integrate `R(D) / D^3` over `sqrt(2)`-spaced quadrature nodes `(mids, widths)`.
pub fn r_to_csfd_integrate(mids: &[f64], widths: &[f64], r_vals: &[f64]) -> Result<f64> {
    if mids.len() != widths.len() || r_vals.len() != mids.len() {
        return Err(CratermakerError::DimensionMismatch(
            "mids, widths, and r_vals must have the same length".into(),
        ));
    }
    let mut acc = 0.0_f64;
    for i in 0..mids.len() {
        let m = mids[i];
        acc += (r_vals[i] / (m * m * m)) * widths[i];
    }
    Ok(acc)
}

/// Presentation mode for [`compute_sfd_summary`].
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SfdSummaryMode {
    /// Cumulative size-frequency distribution `N(>D)` in `km^-2`.
    Cumulative,
    /// Relative (R-plot) dimensionless size-frequency distribution `R(D) = D^3 (-dN/dD)`.
    Relative,
}

/// Single point on a summarized region SFD curve with 1-sigma Michael (2013) credible bounds.
#[derive(Clone, Copy, Debug)]
pub struct SfdCurvePoint {
    /// Crater diameter in kilometers.
    pub diameter_km: f64,
    /// Central SFD density (`km^-2` for [`SfdSummaryMode::Cumulative`], dimensionless for [`SfdSummaryMode::Relative`]).
    pub y: f64,
    /// Lower 1-sigma Poisson credible bound.
    pub y_lo: f64,
    /// Upper 1-sigma Poisson credible bound.
    pub y_hi: f64,
}

/// Front-end-agnostic SFD summary and standard `N(D)` densities for a counting region.
#[derive(Clone, Debug)]
pub struct RegionSfdSummary {
    /// Effective counting area in `km^2` (clamped to at least `1e-6`).
    pub area_km2: f64,
    /// Number of finite positive crater diameters in `diameters_m`.
    pub crater_count: usize,
    /// Cumulative density `N(D >= 1 km)` per `10^6 km^2`.
    pub n1_per_1e6km2: f64,
    /// Cumulative density `N(D >= 10 km)` per `10^6 km^2`.
    pub n10_per_1e6km2: f64,
    /// Cumulative density `N(D >= 20 km)` per `10^6 km^2`.
    pub n20_per_1e6km2: f64,
    /// Binned SFD curve points ordered by diameter.
    pub points: Vec<SfdCurvePoint>,
}

/// Compute standard `N(1)`/`N(10)`/`N(20)` densities (per `10^6 km^2`) and a binned SFD curve
/// with Michael (2013) `"gamma_log"` 1-sigma credible bounds from SI crater `diameters_m` (m)
/// and counting `area_m2` (`m^2`).
pub fn compute_sfd_summary(
    diameters_m: &[f64],
    area_m2: f64,
    mode: SfdSummaryMode,
) -> RegionSfdSummary {
    let area_km2 = if area_m2.is_finite() {
        (area_m2 * 1.0e-6).max(1.0e-6)
    } else {
        1.0e-6
    };
    let area_m2_safe = area_km2 * 1.0e6;
    let valid_m = clean_diameters(diameters_m, None, None);
    let crater_count = valid_m.len();
    if crater_count == 0 {
        return RegionSfdSummary {
            area_km2,
            crater_count: 0,
            n1_per_1e6km2: 0.0,
            n10_per_1e6km2: 0.0,
            n20_per_1e6km2: 0.0,
            points: Vec::new(),
        };
    }

    let (mut c1, mut c10, mut c20) = (0usize, 0usize, 0usize);
    for &d in &valid_m {
        if d >= 1_000.0 {
            c1 += 1;
            if d >= 10_000.0 {
                c10 += 1;
                if d >= 20_000.0 {
                    c20 += 1;
                }
            }
        }
    }
    let norm_1e6 = 1.0e6 / area_km2;
    let n1_per_1e6km2 = c1 as f64 * norm_1e6;
    let n10_per_1e6km2 = c10 as f64 * norm_1e6;
    let n20_per_1e6km2 = c20 as f64 * norm_1e6;

    let (sfd_res, x_to_km) = match mode {
        SfdSummaryMode::Cumulative => {
            let diameters_km: Vec<f64> = valid_m.iter().map(|&d| d * 1.0e-3).collect();
            (
                compute_cumulative(
                    &diameters_km,
                    area_km2,
                    "binned",
                    "pseudo-log",
                    Some("gamma_log"),
                    None,
                    None,
                    false,
                ),
                1.0,
            )
        }
        SfdSummaryMode::Relative => (
            compute_relative(
                &valid_m,
                area_m2_safe,
                "binned",
                "root-2",
                Some("gamma_log"),
                None,
                None,
                KdeBandwidth::Silverman,
                &SashConfig::default(),
            ),
            1.0e-3,
        ),
    };

    let mut points = Vec::new();
    if let Ok(sfd) = sfd_res
        && let (Some(ylo), Some(yhi)) = (&sfd.y_lo, &sfd.y_hi)
    {
        points.reserve(sfd.x.len());
        for i in 0..sfd.x.len() {
            let diameter_km = sfd.x[i] * x_to_km;
            let y = sfd.y[i];
            let y_lo = ylo[i];
            let y_hi = yhi[i];
            if diameter_km > 0.0
                && diameter_km.is_finite()
                && y > 0.0
                && y.is_finite()
                && y_lo.is_finite()
                && y_hi.is_finite()
            {
                points.push(SfdCurvePoint {
                    diameter_km,
                    y,
                    y_lo: y_lo.max(0.0),
                    y_hi: y_hi.max(y),
                });
            }
        }
    }

    RegionSfdSummary {
        area_km2,
        crater_count,
        n1_per_1e6km2,
        n10_per_1e6km2,
        n20_per_1e6km2,
        points,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gamma_ppf_matches_reference_quantiles() {
        // Exact analytical value at a = 1: -ln(1 - p)
        let hi_0 = gamma_ppf(P_1SIGMA_UPPER_0, 1.0);
        assert!((hi_0 - (-(-P_1SIGMA_UPPER_0).ln_1p())).abs() < 1e-14);
        assert!(hi_0 > 1.147 && hi_0 < 1.149);

        // N = 1 -> Gamma(2, 1): P(2, x) = 1 - (1 + x) exp(-x)
        let lo_1 = gamma_ppf(P_1SIGMA_LO, 2.0);
        let hi_1 = gamma_ppf(P_1SIGMA_HI, 2.0);
        let p_lo_1 = 1.0 - (1.0 + lo_1) * (-lo_1).exp();
        let p_hi_1 = 1.0 - (1.0 + hi_1) * (-hi_1).exp();
        assert!((p_lo_1 - P_1SIGMA_LO).abs() < 1e-14);
        assert!((p_hi_1 - P_1SIGMA_HI).abs() < 1e-14);

        // Large N = 1000 and N = 1_000_000
        let lo_1000 = gamma_ppf(P_1SIGMA_LO, 1001.0);
        let hi_1000 = gamma_ppf(P_1SIGMA_HI, 1001.0);
        assert!((regularized_gamma_pq(1001.0, lo_1000).0 - P_1SIGMA_LO).abs() < 1e-13);
        assert!((regularized_gamma_pq(1001.0, hi_1000).0 - P_1SIGMA_HI).abs() < 1e-13);
        assert!(((1000.0 - lo_1000) - 1000.0_f64.sqrt()).abs() / 1000.0_f64.sqrt() < 0.05);
        assert!(((hi_1000 - 1000.0) - 1000.0_f64.sqrt()).abs() / 1000.0_f64.sqrt() < 0.05);

        let lo_1m = gamma_ppf(P_1SIGMA_LO, 1_000_001.0);
        let hi_1m = gamma_ppf(P_1SIGMA_HI, 1_000_001.0);
        assert!((regularized_gamma_pq(1_000_001.0, lo_1m).0 - P_1SIGMA_LO).abs() < 1e-12);
        assert!((regularized_gamma_pq(1_000_001.0, hi_1m).0 - P_1SIGMA_HI).abs() < 1e-12);
    }

    #[test]
    fn bins_and_saturation_identities() {
        for binning in [
            "root-2",
            "4th-root-2",
            "pseudo-log",
            "x2",
            "10/decade",
            "20/decade",
        ] {
            let bins = make_diameter_bins(100.0, 2000.0, binning).unwrap();
            assert!(bins[0] <= 100.0);
            assert!(*bins.last().unwrap() >= 2000.0);
            assert!(bins.windows(2).all(|w| w[1] > w[0]));
        }
        let d = [100.0, 500.0, 2000.0];
        let c = geometric_saturation_sfd(&d, Presentation::Cumulative);
        let dif = geometric_saturation_sfd(&d, Presentation::Differential);
        let rel = geometric_saturation_sfd(&d, Presentation::Relative);
        for i in 0..d.len() {
            assert!((c[i] - 1.54 / (d[i] * d[i])).abs() < 1e-15);
            assert!((dif[i] * d[i].powi(3) - rel[i]).abs() < 1e-14);
            assert!((rel[i] - 3.08).abs() < 1e-15);
        }
    }

    #[test]
    fn cumulative_differential_relative_and_hartmann_estimators() {
        // Synthetic power-law sample: 200 craters between 100 m and 2000 m on a 1e8 m^2 area
        let diameters: Vec<f64> = (0..200)
            .map(|i| {
                let u = (i as f64 + 0.5) / 200.0;
                100.0 * (1.0 - 0.9975 * u).powf(-0.5)
            })
            .collect();
        let area = 1.0e8;

        let cum_pts = compute_cumulative(
            &diameters,
            area,
            "points",
            "root-2",
            Some("gamma_log"),
            None,
            None,
            false,
        )
        .unwrap();
        assert_eq!(cum_pts.n_craters, 200);
        assert_eq!(cum_pts.x.len(), 200);
        let (lo, hi) = (
            cum_pts.y_lo.as_ref().unwrap(),
            cum_pts.y_hi.as_ref().unwrap(),
        );
        assert!(
            cum_pts
                .y
                .iter()
                .enumerate()
                .all(|(i, &y)| lo[i] < y && y < hi[i])
        );

        let cum_bin = compute_cumulative(
            &diameters,
            area,
            "binned",
            "root-2",
            Some("sqrt"),
            None,
            None,
            false,
        )
        .unwrap();
        assert!(!cum_bin.x.is_empty());

        let sash_cfg = SashConfig::default();
        let diff_std = compute_differential(
            &diameters,
            area,
            "binned",
            "root-2",
            Some("gamma_log"),
            None,
            None,
            true,
            KdeBandwidth::Silverman,
            &sash_cfg,
        )
        .unwrap();
        assert!(!diff_std.x.is_empty());
        assert!(diff_std.y.iter().all(|&v| v > 0.0 && v.is_finite()));

        let diff_sash = compute_differential(
            &diameters,
            area,
            "sash",
            "root-2",
            Some("gamma_log"),
            None,
            None,
            false,
            KdeBandwidth::Silverman,
            &sash_cfg,
        )
        .unwrap();
        assert!(!diff_sash.x.is_empty());
        assert!(diff_sash.y.iter().all(|&v| v >= 0.0 && v.is_finite()));

        let rel = compute_relative(
            &diameters,
            area,
            "binned",
            "root-2",
            Some("gamma_log"),
            None,
            None,
            KdeBandwidth::Silverman,
            &sash_cfg,
        )
        .unwrap();
        assert_eq!(rel.x.len(), diff_std.x.len());

        let hart =
            compute_hartmann(&diameters, area, "root-2", Some("gamma_log"), None, None).unwrap();
        assert!(!hart.x.is_empty());

        let (mids, widths) = r_to_csfd_quadrature_nodes(100.0, 1000.0);
        assert_eq!(mids.len(), widths.len());
        assert!(!mids.is_empty() && mids.windows(2).all(|w| w[1] > w[0]));

        let summary_cum = compute_sfd_summary(&diameters, area, SfdSummaryMode::Cumulative);
        assert_eq!(summary_cum.crater_count, 200);
        assert!((summary_cum.area_km2 - 100.0).abs() < 1e-12);
        assert!(!summary_cum.points.is_empty());
        assert!(
            summary_cum
                .points
                .iter()
                .all(|p| p.y_lo < p.y && p.y < p.y_hi)
        );
        // Total cumulative density at smallest bin must equal 200 / 100 km^2 = 2.0 km^-2
        assert!((summary_cum.points[0].y - 2.0).abs() < 1e-12);

        let summary_rel = compute_sfd_summary(&diameters, area, SfdSummaryMode::Relative);
        assert!(!summary_rel.points.is_empty());
        assert!(
            summary_rel
                .points
                .iter()
                .all(|p| p.y_lo < p.y && p.y < p.y_hi)
        );
    }
}
