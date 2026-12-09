//! Crater and projectile production functions.
//!
//! Every model here is separable: the cumulative number of craters (or projectiles) larger than a diameter `D` formed per m²
//! between `time_start` and `time_end` (in My before present) is `csfd(D) * chronology(time_start, time_end)`, where
//! `csfd` is the cumulative size-frequency distribution per m² over the last 1 My and the chronology is the number formed
//! over the interval relative to the number formed in the last 1 My.
//!
//! The models are:
//!
//! * [`ProductionModel::neukum`]: the Neukum production function for the Moon and Mars, and the projectile function of
//!   Ivanov, Neukum and Wagner (2001), with the chronology of Neukum, Ivanov and Hartmann (2001).
//! * [`ProductionModel::robbins`]: the lunar Neukum size distribution with the chronology of Robbins (2014).
//! * [`ProductionModel::power_law`]: a power law with a constant impact rate.
//! * [`ProductionModel::zahnle`]: ecliptic-comet projectiles in the outer Solar System (Zahnle et al., 2003).
//! * [`ProductionModel::kuiper_belt`]: the knee-and-elbow Kuiper Belt projectile distribution (Singer et al., 2019;
//!   Greenstreet et al., 2019).

use crate::montecarlo::{
    ProductionTable, invert_decreasing_1d, population_grids, spanning_diameter_range,
};
use crate::rng::{self, sample_weighted, uniform, weighted_sampler};
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BrentqResult, brentq};
use crate::{CratermakerError, Result};
use ndarray::Array2;
use rand::Rng;
use std::f64::consts::PI;

/// Coefficients of the Neukum production polynomials, log10 N(>D) = sum a_i log10(D/km)^i, for N per km² at 1 Gy.
///
/// The lunar a0 is -3.0768, correcting a typo (-3.0876) in Table 1 of Neukum et al. (2001): the linear term of the
/// chronology is 10^a0 = 8.38e-4. The projectile coefficients are those of an R-plot (Ivanov et al., 2001).
pub const NEUKUM_MOON: [f64; 12] = [
    -3.0768, -3.557528, 0.781027, 1.021521, -0.156012, -0.444058, 0.019977, 0.086850, -0.005874,
    -0.006809, 8.25e-4, 5.54e-5,
];
/// Martian Neukum production polynomial coefficients, `log10 N(>D) = sum a_i log10(D/km)^i`, for `N` per km² at 1 Gy.
pub const NEUKUM_MARS: [f64; 12] = [
    -3.384, -3.197, 1.257, 0.7915, -0.4861, -0.3630, 0.1016, 6.756e-2, -1.181e-2, -4.753e-3,
    6.233e-4, 5.805e-5,
];
/// Projectile R-plot polynomial coefficients from Ivanov et al. (2001).
pub const NEUKUM_PROJECTILE: [f64; 15] = [
    0.0,
    1.375458,
    1.272521e-1,
    -1.282166,
    -3.074558e-1,
    4.149280e-1,
    1.910668e-1,
    -4.260980e-2,
    -3.976305e-2,
    -3.180179e-3,
    2.799369e-3,
    6.892223e-4,
    2.614385e-6,
    -1.416178e-5,
    -1.191124e-6,
];

/// The versions of the Neukum production function.
pub const NEUKUM_VERSIONS: [&str; 3] = ["Moon", "Mars", "Projectile"];

/// Projectile impact flux per unit area relative to the Moon for inner Solar System bodies.
///
/// Terrestrial planet ratios come from Le Feuvre & Wieczorek (2011, Table 3, long-term average for Mars),
/// Martian satellite ratios scale the Mars encounter flux to orbital gravitational focusing, and Vesta/Ceres
/// reflect Main-Belt Asteroid intrinsic collision probabilities relative to lunar NEO flux (Marchi et al.,
/// 2012; O'Brien et al., 2014; Marchi et al., 2016).
pub const NEUKUM_PROJECTILE_FLUX_RATIO: [(&str, f64); 9] = [
    ("Moon", 1.0),
    ("Mercury", 1.82),
    ("Venus", 1.75),
    ("Earth", 1.58),
    ("Mars", 2.76),
    ("Phobos", 2.50),
    ("Deimos", 2.41),
    ("Vesta", 42.0),
    ("Ceres", 34.0),
];

/// The exponential coefficient of the lunar Neukum chronology (per km² for D > 1 km).
const NEUKUM_CEXP_MOON: f64 = 5.44e-14;
/// The time constant of the Neukum chronology (Gy).
const NEUKUM_TAU: f64 = 1.0 / 6.93;
/// The normalization that brings the projectile distribution close to the lunar crater distribution.
const NEUKUM_PROJECTILE_RNORM: f64 = 2.94e-5;
/// The upper limit (km) of the integral of the projectile R-plot.
const NEUKUM_R_TO_CSFD_DLIM_KM: f64 = 1e6;
/// The valid time range of the Neukum and Robbins chronologies (My).
const LUNAR_VALID_TIME: (f64, f64) = (0.0, 4500.0);

/// The (alpha, beta, gamma, delta) chronology coefficients of Robbins (2014), Table 2 ("Original Data"): the quadratic
/// (recommended) and linear fits.
pub const ROBBINS_FITS: [(&str, [f64; 4]); 2] = [
    ("quadratic", [7.26e-41, 22.6, 9.49e-4, 1.88e-4]),
    ("linear", [9.83e-31, 16.7, 1.19e-3, 0.0]),
];

/// The ecliptic-comet impact probability of outer Solar System bodies relative to Jupiter (Table 1 of Zahnle et al.,
/// 2003; Arrokoth from Greenstreet et al., 2019, about twice Pluto's flux per unit area).
pub const ZAHNLE_PEC: [(&str, f64); 50] = [
    ("Metis", 2.8e-7),
    ("Amalthea", 7.7e-7),
    ("Thebe", 2.9e-8),
    ("Io", 1.4e-4),
    ("Europa", 6.6e-5),
    ("Ganymede", 1.2e-4),
    ("Callisto", 6.1e-5),
    ("Himalia", 1.4e-8),
    ("Prometheus", 1.7e-7),
    ("Pandora", 1.0e-7),
    ("Epimetheus", 1.8e-7),
    ("Janus", 4.5e-7),
    ("Mimas", 1.7e-6),
    ("Enceladus", 2.2e-6),
    ("Tethys", 7.9e-6),
    ("Telesto", 3.5e-9),
    ("Calypso", 3.5e-9),
    ("Dione", 7.1e-6),
    ("Helene", 5.8e-9),
    ("Rhea", 9.6e-6),
    ("Titan", 5.4e-5),
    ("Hyperion", 1.0e-7),
    ("Iapetus", 1.4e-6),
    ("Phoebe", 8.7e-9),
    ("Cordelia", 3.3e-8),
    ("Ophelia", 4.2e-8),
    ("Bianca", 8.2e-8),
    ("Cressida", 1.6e-7),
    ("Desdemona", 1.2e-7),
    ("Juliet", 3.0e-7),
    ("Portia", 4.7e-7),
    ("Rosalind", 1.3e-7),
    ("Belinda", 1.4e-7),
    ("Puck", 6.6e-7),
    ("Miranda", 5.2e-6),
    ("Ariel", 2.1e-5),
    ("Umbriel", 1.6e-5),
    ("Titania", 1.8e-5),
    ("Oberon", 1.3e-5),
    ("Naiad", 2.0e-7),
    ("Thalassa", 3.8e-7),
    ("Despina", 1.2e-6),
    ("Galatea", 1.2e-6),
    ("Larissa", 1.6e-6),
    ("Proteus", 4.8e-6),
    ("Triton", 7.5e-5),
    ("Nereid", 1.2e-7),
    ("Pluto", 2.0e-4),
    ("Charon", 3.2e-5),
    ("Arrokoth", 2.36e-8),
];

/// The cumulative flux of projectiles of 2 km and larger, per m² per My (Greenstreet et al., 2019, Table 1): Arrokoth,
/// 0.017 per Gyr on an effective 10 km sphere; Pluto, half of Arrokoth's flux per unit area; Charon, 16% of Pluto's
/// impact rate scaled by surface area.
pub fn kuiper_belt_elbow_fluxes() -> [(&'static str, f64); 3] {
    let arrokoth = 0.017e-3 / (4.0 * PI * (10.0e3f64).powi(2));
    let pluto = 0.5 * arrokoth;
    [
        ("Arrokoth", arrokoth),
        ("Pluto", pluto),
        ("Charon", 0.16 * (1188.3f64 / 606.0).powi(2) * pluto),
    ]
}

/// Default `N(>1 m)` per m² per My for `PowerLaw` crater mode (fit to lunar NPF).
pub const DEFAULT_POWERLAW_CRATER_N1: f64 = 5.429e-3;
/// Default cumulative power-law slope for `PowerLaw` crater mode (fit to lunar NPF).
pub const DEFAULT_POWERLAW_CRATER_SLOPE: f64 = -3.155;
/// Default `N(>1 m)` per m² per My for `PowerLaw` projectile mode (fit to lunar NPF).
pub const DEFAULT_POWERLAW_PROJ_N1: f64 = 7.989e-7;
/// Default cumulative power-law slope for `PowerLaw` projectile mode (fit to lunar NPF).
pub const DEFAULT_POWERLAW_PROJ_SLOPE: f64 = -2.634;
/// Default present-day annual Jupiter impact rate for `d > 1.5 km` (`yr^-1`; Zahnle et al., 2003).
pub const ZAHNLE_DEFAULT_NJ15: f64 = 0.005;

/// The age of the Solar System (My), from which the 1/t decay of the outer Solar System impact rate starts.
const SOLAR_SYSTEM_AGE_MY: f64 = 4560.0;
/// The smallest time since the formation of the Solar System (My) in the 1/t decay, which keeps it finite.
const MIN_TAU_MY: f64 = 10.0;

/// The absolute tolerance of the root finding of ages (My) and diameters (m).
const ROOT_XTOL: f64 = 1e-8;
/// The bracket of the diameters (m) searched by [`ProductionModel::d_from_n_age`].
const D_BRACKET: (f64, f64) = (1e-6, 1e6);
/// The bracket of ages (My) searched by [`ProductionModel::age_from_d_n`] when the model has no valid time range.
const AGE_BRACKET: (f64, f64) = (0.0, 1e6);

/// Whether a production model generates crater diameters or projectile diameters.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GeneratorType {
    /// Final crater diameters.
    Crater,
    /// Impactor (projectile) diameters.
    Projectile,
}

impl GeneratorType {
    /// Canonical lowercase string representation (`"crater"` or `"projectile"`).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Crater => "crater",
            Self::Projectile => "projectile",
        }
    }

    /// Parse `"crater"` or `"projectile"` (case-insensitive).
    pub fn parse(name: &str) -> Result<Self> {
        match name.to_ascii_lowercase().as_str() {
            "crater" => Ok(Self::Crater),
            "projectile" => Ok(Self::Projectile),
            _ => Err(CratermakerError::InvalidInput(format!(
                "generator_type must be 'crater' or 'projectile', got {name:?}"
            ))),
        }
    }
}

/// The size distribution case of the Zahnle et al. (2003) ecliptic-comet model (Eqs. 14-16).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZahnleCase {
    /// Case A: shallow sub-1.5 km comet slope (derived from Galilean satellites).
    A,
    /// Case B: steeper sub-1.5 km comet slope (Triton-like).
    B,
    /// Case C: steep single slope below 6.3 km.
    C,
}

impl ZahnleCase {
    /// Canonical uppercase label (`"A"`, `"B"`, or `"C"`).
    pub fn as_str(self) -> &'static str {
        match self {
            Self::A => "A",
            Self::B => "B",
            Self::C => "C",
        }
    }

    /// Parse `"A"`, `"B"`, or `"C"` (case-insensitive).
    pub fn parse(case: &str) -> Result<Self> {
        match case.to_ascii_uppercase().as_str() {
            "A" => Ok(Self::A),
            "B" => Ok(Self::B),
            "C" => Ok(Self::C),
            _ => Err(CratermakerError::InvalidInput(format!(
                "case must be 'A', 'B', or 'C', got {case:?}"
            ))),
        }
    }
}

/// A production function.
#[derive(Debug, Clone, PartialEq)]
pub enum ProductionModel {
    /// Neukum polynomial crater or projectile production model.
    Neukum {
        /// Polynomial coefficients of `log10 N` in `log10(D/km)`.
        coef: Vec<f64>,
        /// Valid polynomial diameter range `(d_min_km, d_max_km)`.
        d_range_km: (f64, f64),
        /// Precomputed `(10^P(lo), P'(lo))` lower power-law extrapolation anchor.
        lo_anchor: (f64, f64),
        /// Precomputed `(10^P(hi), P'(hi) - 5)` upper power-law extrapolation anchor.
        hi_anchor: (f64, f64),
        /// Exponential chronology amplitude.
        cexp: f64,
        /// Linear chronology coefficient.
        clin: f64,
        /// Exponential chronology decay constant (Gy).
        tau: f64,
        /// Precomputed `neukum_n1(cexp, clin, tau, 1.0)` denominator for 1 My normalization.
        n1_1my: f64,
        /// Precomputed `flux_multiplier * (1000.0 / chronology(1000.0, 0.0)) * 1e-9` factor for `csfd`.
        csfd_scale: f64,
        /// Multiplicative flux ratio relative to the reference population.
        flux_multiplier: f64,
        /// Whether `coef` parameterizes projectile R-plot (`true`) or crater CSFD (`false`).
        projectile: bool,
    },
    /// Robbins (2014) lunar chronology paired with the lunar Neukum CSFD shape.
    Robbins {
        /// `(alpha, beta, gamma, delta)` chronology coefficients.
        coef: [f64; 4],
        /// Precomputed `robbins_n1(&coef, 1.0)` denominator for 1 My normalization.
        n1_1my: f64,
        /// Precomputed `robbins_n1(&coef, 1.0) * 1e-6 / neukum_csfd_1gy(1.0)` factor for `csfd`.
        csfd_scale: f64,
        /// Precomputed `(10^P(lo), P'(lo))` lower lunar NPF extrapolation anchor.
        lo_anchor: (f64, f64),
        /// Precomputed `(10^P(hi), P'(hi) - 5)` upper lunar NPF extrapolation anchor.
        hi_anchor: (f64, f64),
    },
    /// Constant-rate power-law size-frequency distribution.
    PowerLaw {
        /// Cumulative number density at `D = 1 m` per m² per My.
        n1_coef: f64,
        /// Power-law cumulative exponent.
        slope: f64,
        /// Whether diameters represent projectiles (`true`) or craters (`false`).
        projectile: bool,
    },
    /// Zahnle et al. (2003) outer Solar System ecliptic-comet model.
    Zahnle {
        /// Impactor SFD case (`A`, `B`, or `C`).
        case: ZahnleCase,
        /// Whether the impact rate decays as `1/t` from Solar System formation.
        decay: bool,
        /// Present-day Jupiter impact rate for `d > 1.5 km` (`yr^-1`).
        nj_15: f64,
        /// Target ecliptic-comet impact probability relative to Jupiter.
        p_ec: f64,
        /// Target radius (m).
        target_radius: f64,
        /// Precomputed `p_ec * nj_15 * 1e6 / (4 * pi * target_radius^2)` flux factor (`m^-2 My^-1`).
        flux_scale: f64,
        /// Precomputed `(c15, c5, c30, c63)` piecewise continuity factors.
        branch_consts: [f64; 4],
    },
    /// Singer et al. (2019) / Greenstreet et al. (2019) Kuiper Belt impactor model.
    KuiperBelt {
        /// Cumulative projectile flux for `d >= 2 km` (`m^-2 My^-1`).
        elbow_flux: f64,
        /// Whether the impact rate decays as `1/t` from Solar System formation.
        decay: bool,
    },
}

/// Front-end-agnostic SI summary of a [`ProductionModel`]'s parameters.
#[derive(Debug, Clone, PartialEq)]
pub struct ProductionParametersSi {
    /// Canonical lowercase model identifier (`"neukum"`, `"robbins"`, `"powerlaw"`, `"zahnle"`, `"kuiperbelt"`).
    pub model: &'static str,
    /// Size-frequency polynomial coefficients (`Neukum` only).
    pub sfd_coef: Option<Vec<f64>>,
    /// Valid polynomial diameter range `(d_min_m, d_max_m)` in meters (`Neukum` only).
    pub sfd_range_m: Option<(f64, f64)>,
    /// Exponential chronology amplitude (`Neukum` and `Robbins`).
    pub cexp: Option<f64>,
    /// Linear chronology coefficient (`Neukum` and `Robbins`).
    pub clin: Option<f64>,
    /// Quadratic chronology coefficient (`Robbins` only).
    pub cquad: Option<f64>,
    /// Exponential chronology time constant in Gy (`Neukum` and `Robbins`, with `1 / beta` precomputed for `Robbins`).
    pub tau: Option<f64>,
    /// Multiplicative flux ratio (`Neukum` only).
    pub flux_multiplier: Option<f64>,
    /// Whether diameters represent projectiles (`Neukum` and `PowerLaw`).
    pub projectile: Option<bool>,
    /// Reference cumulative density at `D = 1 m` per m² per My (`PowerLaw` only).
    pub n1_coef: Option<f64>,
    /// Cumulative power-law exponent (`PowerLaw` only).
    pub slope: Option<f64>,
    /// Whether outer Solar System impact rate decays as `1/t` (`Zahnle` and `KuiperBelt`).
    pub decay: Option<bool>,
    /// Present-day Jupiter impact rate for `d > 1.5 km` in `yr^-1` (`Zahnle` only).
    pub nj_15: Option<f64>,
    /// Target ecliptic-comet impact probability relative to Jupiter (`Zahnle` only).
    pub p_ec: Option<f64>,
    /// Target radius in meters (`Zahnle` only).
    pub target_radius_m: Option<f64>,
    /// Cumulative projectile flux at `d >= 2 km` in `m^-2 My^-1` (`KuiperBelt` only).
    pub elbow_flux: Option<f64>,
}

/// The entry of a named table, matched without regard to case.
fn lookup<T: Copy>(
    table: &[(&'static str, T)],
    name: &str,
    what: &str,
) -> Result<(&'static str, T)> {
    table
        .iter()
        .find(|(k, _)| k.eq_ignore_ascii_case(name))
        .copied()
        .ok_or_else(|| {
            let valid: Vec<&str> = table.iter().map(|(k, _)| *k).collect();
            CratermakerError::InvalidInput(format!(
                "Unknown {what} {name:?}. Valid options are {valid:?}"
            ))
        })
}

/// Evaluate `sum_i coef[i] * x^i` via Horner's rule.
#[inline]
fn poly_log10_at_x(coef: &[f64], x: f64) -> f64 {
    coef.iter().rev().fold(0.0, |acc, &c| acc * x + c)
}

/// log10 N from a polynomial in log10(D/km).
#[inline]
fn poly_log10(coef: &[f64], d_km: f64) -> f64 {
    poly_log10_at_x(coef, d_km.log10())
}

/// Neukum's chronology N(D > 1 km) per km² at an age in My: Cexp (exp(t / tau) - 1) + Clin t, with t in Gy.
#[inline]
fn neukum_n1(cexp: f64, clin: f64, tau: f64, age_my: f64) -> f64 {
    cexp * ((age_my * 1e-3 / tau).exp() - 1.0) + clin * age_my * 1e-3
}

/// Robbins' chronology N(D > 1 km) per km² at an age in My: alpha (exp(beta t) - 1) + gamma t + delta t², with t in Gy.
#[inline]
fn robbins_n1(c: &[f64; 4], age_my: f64) -> f64 {
    let t = age_my * 1e-3;
    c[0] * ((t * c[1]).exp() - 1.0) + c[2] * t + c[3] * t * t
}

/// Evaluate `sum_{i >= 1} i * coef[i] * x^(i - 1)` via Horner's rule.
#[inline]
fn poly_log10_slope_at_x(coef: &[f64], x: f64) -> f64 {
    coef.iter()
        .enumerate()
        .skip(1)
        .rev()
        .fold(0.0, |acc, (i, &c)| acc * x + (i as f64) * c)
}

#[inline]
fn neukum_anchors(coef: &[f64], (lo, hi): (f64, f64)) -> ((f64, f64), (f64, f64)) {
    let x_lo = lo.log10();
    let x_hi = hi.log10();
    let lo_anchor = (
        10f64.powf(poly_log10_at_x(coef, x_lo)),
        poly_log10_slope_at_x(coef, x_lo),
    );
    let hi_anchor = (
        10f64.powf(poly_log10_at_x(coef, x_hi)),
        poly_log10_slope_at_x(coef, x_hi) - 5.0,
    );
    (lo_anchor, hi_anchor)
}

#[inline]
fn neukum_csfd_1gy_anchored(
    coef: &[f64],
    (lo, hi): (f64, f64),
    lo_anchor: (f64, f64),
    hi_anchor: (f64, f64),
    d_km: f64,
) -> f64 {
    if d_km < lo {
        lo_anchor.0 * (d_km / lo).powf(lo_anchor.1)
    } else if d_km > hi {
        hi_anchor.0 * (d_km / hi).powf(hi_anchor.1)
    } else {
        10f64.powf(poly_log10(coef, d_km))
    }
}

/// The Neukum size distribution at 1 Gy (per km², D in km), extrapolated as power laws outside its valid range.
///
/// Each extrapolation continues the polynomial from the end of the range with the polynomial's value and slope there,
/// and the upper branch is steepened by 5 to keep anomalously large craters from forming.
#[cfg_attr(not(test), allow(dead_code))]
fn neukum_csfd_1gy(coef: &[f64], (lo, hi): (f64, f64), d_km: f64) -> f64 {
    let (lo_anchor, hi_anchor) = neukum_anchors(coef, (lo, hi));
    neukum_csfd_1gy_anchored(coef, (lo, hi), lo_anchor, hi_anchor, d_km)
}

/// The cumulative number larger than `d_km` from an R-plot function, integrated in steps of √2 in diameter up to 10⁶ km.
fn r_to_csfd(r: impl Fn(f64) -> f64, d_km: f64) -> f64 {
    if !(d_km > 0.0 && d_km.is_finite()) {
        return f64::NAN;
    }
    let mut n = 0.0;
    let mut d = d_km;
    while d < NEUKUM_R_TO_CSFD_DLIM_KM {
        let next = d * std::f64::consts::SQRT_2;
        let mid = 0.5 * (d + next);
        n += r(mid) / mid.powi(3) * (next - d);
        d = next;
    }
    n
}

/// The 1/t decay of the outer Solar System impact rate integrated over an interval, relative to 1 My at the present rate.
#[inline]
fn decay_chronology(time_start: f64, time_end: f64) -> f64 {
    let tau_start = (SOLAR_SYSTEM_AGE_MY - time_start).max(MIN_TAU_MY);
    let tau_end = (SOLAR_SYSTEM_AGE_MY - time_end).max(MIN_TAU_MY);
    SOLAR_SYSTEM_AGE_MY * (tau_end / tau_start).ln()
}

impl ProductionModel {
    /// The Neukum production function: version "Moon" or "Mars" (craters) or "Projectile", with unit flux multiplier.
    pub fn neukum(version: &str) -> Result<Self> {
        Self::neukum_with_flux(version, 1.0)
    }

    /// The Neukum production function scaled by `flux_multiplier` (e.g. target projectile flux ratio relative to the Moon).
    pub fn neukum_with_flux(version: &str, flux_multiplier: f64) -> Result<Self> {
        if !(flux_multiplier > 0.0 && flux_multiplier.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "flux_multiplier must be positive and finite, got {flux_multiplier}"
            )));
        }
        let clin_moon = 10f64.powf(NEUKUM_MOON[0]);
        let (coef, d_range_m, projectile): (&[f64], (f64, f64), bool) =
            match version.to_ascii_lowercase().as_str() {
                "moon" => (&NEUKUM_MOON, (10.0, 1000.0e3), false),
                "mars" => (&NEUKUM_MARS, (15.0, 362.0e3), false),
                // Estimated from Fig. 16 of Ivanov et al. (2001)
                "projectile" => (&NEUKUM_PROJECTILE, (0.1, 200.0e3), true),
                _ => {
                    return Err(CratermakerError::InvalidInput(format!(
                        "Invalid version '{version}'. Valid options are {NEUKUM_VERSIONS:?}"
                    )));
                }
            };
        let clin = 10f64.powf(coef[0]);
        // The exponential term scales with the linear one from the lunar value
        let cexp = if version.eq_ignore_ascii_case("moon") {
            NEUKUM_CEXP_MOON
        } else {
            NEUKUM_CEXP_MOON * clin / clin_moon
        };
        let d_range_km = (d_range_m.0 * 1e-3, d_range_m.1 * 1e-3);
        let (lo_anchor, hi_anchor) = neukum_anchors(coef, d_range_km);
        let tau = NEUKUM_TAU;
        let n1_1my = neukum_n1(cexp, clin, tau, 1.0);
        let chron_1gy =
            (neukum_n1(cexp, clin, tau, 1000.0) - neukum_n1(cexp, clin, tau, 0.0)) / n1_1my;
        let csfd_scale = flux_multiplier * (1000.0 / chron_1gy) * 1e-9;
        Ok(ProductionModel::Neukum {
            coef: coef.to_vec(),
            d_range_km,
            lo_anchor,
            hi_anchor,
            cexp,
            clin,
            tau,
            n1_1my,
            csfd_scale,
            flux_multiplier,
            projectile,
        })
    }

    /// Look up the inner Solar System projectile flux multiplier relative to the Moon for `target_name`, if tabulated.
    pub fn neukum_projectile_flux_ratio(target_name: &str) -> Option<f64> {
        NEUKUM_PROJECTILE_FLUX_RATIO
            .iter()
            .find(|(k, _)| k.eq_ignore_ascii_case(target_name))
            .map(|(_, r)| *r)
    }

    /// The Robbins (2014) lunar chronology with the lunar Neukum size distribution: fit "quadratic" or "linear".
    pub fn robbins(fit: &str) -> Result<Self> {
        let (_, coef) = lookup(&ROBBINS_FITS, fit, "Robbins fit")?;
        let range = (10.0e-3, 1000.0);
        let (lo_anchor, hi_anchor) = neukum_anchors(&NEUKUM_MOON, range);
        let n1_1my = robbins_n1(&coef, 1.0);
        let neukum_1km = neukum_csfd_1gy_anchored(&NEUKUM_MOON, range, lo_anchor, hi_anchor, 1.0);
        let csfd_scale = n1_1my * 1e-6 / neukum_1km;
        Ok(ProductionModel::Robbins {
            coef,
            n1_1my,
            csfd_scale,
            lo_anchor,
            hi_anchor,
        })
    }

    /// A power law N(>D) = n1_coef D^slope per m² per My (D in m), with a constant impact rate.
    pub fn power_law(n1_coef: f64, slope: f64, projectile: bool) -> Result<Self> {
        if !(n1_coef >= 0.0 && n1_coef.is_finite()) {
            return Err(CratermakerError::InvalidInput(
                "power-law reference density must be non-negative".into(),
            ));
        }
        Ok(ProductionModel::PowerLaw {
            n1_coef,
            slope,
            projectile,
        })
    }

    /// The Zahnle et al. (2003) ecliptic-comet projectiles on an outer Solar System body of radius `target_radius` (m).
    pub fn zahnle(
        version: &str,
        case: ZahnleCase,
        decay: bool,
        nj_15: f64,
        target_radius: f64,
    ) -> Result<Self> {
        let (_, p_ec) = lookup(&ZAHNLE_PEC, version, "Zahnle target body")?;
        if !nj_15.is_finite() || nj_15 <= 0.0 {
            return Err(CratermakerError::InvalidInput(
                "nj_15 flux parameter must be positive".into(),
            ));
        }
        if !target_radius.is_finite() || target_radius <= 0.0 {
            return Err(CratermakerError::InvalidInput(
                "the target radius must be positive".into(),
            ));
        }
        let c15 = (5.0f64 / 1.5).powf(0.8);
        let c5 = (1.5f64 / 5.0).powf(1.7);
        let c30 = c5 * (5.0f64 / 30.0).powf(2.5);
        let c63 = c30 * (30.0f64 / 6.3).powf(3.2);
        let flux_scale = p_ec * nj_15 * 1.0e6 / (4.0 * PI * target_radius * target_radius);
        Ok(ProductionModel::Zahnle {
            case,
            decay,
            nj_15,
            p_ec,
            target_radius,
            flux_scale,
            branch_consts: [c15, c5, c30, c63],
        })
    }

    /// The Kuiper Belt projectiles on "Pluto", "Charon" or "Arrokoth".
    pub fn kuiper_belt(version: &str, decay: bool) -> Result<Self> {
        let (_, elbow_flux) = lookup(
            &kuiper_belt_elbow_fluxes(),
            version,
            "Kuiper Belt target body",
        )?;
        Ok(ProductionModel::KuiperBelt { elbow_flux, decay })
    }

    /// Canonical lowercase name of the production model variant.
    pub fn model_name(&self) -> &'static str {
        match self {
            ProductionModel::Neukum { .. } => "neukum",
            ProductionModel::Robbins { .. } => "robbins",
            ProductionModel::PowerLaw { .. } => "powerlaw",
            ProductionModel::Zahnle { .. } => "zahnle",
            ProductionModel::KuiperBelt { .. } => "kuiperbelt",
        }
    }

    /// Valid diameter range `(d_min_m, d_max_m)` in SI meters before power-law extrapolation.
    pub fn valid_diameter_m(&self) -> (f64, f64) {
        match self {
            ProductionModel::Neukum { d_range_km, .. } => {
                (d_range_km.0 * 1.0e3, d_range_km.1 * 1.0e3)
            }
            ProductionModel::Robbins { .. } => (10.0, 1.0e6),
            ProductionModel::PowerLaw { .. }
            | ProductionModel::Zahnle { .. }
            | ProductionModel::KuiperBelt { .. } => (0.0, f64::INFINITY),
        }
    }

    /// Exponential chronology decay time constant `tau = 1 / beta` (Gy) for [`ProductionModel::Robbins`].
    pub fn robbins_tau(&self) -> Option<f64> {
        match self {
            ProductionModel::Robbins { coef, .. } => Some(1.0 / coef[1]),
            _ => None,
        }
    }

    /// Underlying polynomial or chronology coefficient slice, if applicable.
    pub fn coefficients(&self) -> Option<&[f64]> {
        match self {
            ProductionModel::Neukum { coef, .. } => Some(coef.as_slice()),
            ProductionModel::Robbins { coef, .. } => Some(coef.as_slice()),
            _ => None,
        }
    }

    /// Return all model parameters converted to SI units (`m`, `My`/`Gy` as documented).
    pub fn parameters_si(&self) -> ProductionParametersSi {
        let mut out = ProductionParametersSi {
            model: self.model_name(),
            sfd_coef: None,
            sfd_range_m: None,
            cexp: None,
            clin: None,
            cquad: None,
            tau: None,
            flux_multiplier: None,
            projectile: None,
            n1_coef: None,
            slope: None,
            decay: None,
            nj_15: None,
            p_ec: None,
            target_radius_m: None,
            elbow_flux: None,
        };
        match self {
            ProductionModel::Neukum {
                coef,
                d_range_km,
                cexp,
                clin,
                tau,
                flux_multiplier,
                projectile,
                ..
            } => {
                out.sfd_coef = Some(coef.clone());
                out.sfd_range_m = Some((d_range_km.0 * 1.0e3, d_range_km.1 * 1.0e3));
                out.cexp = Some(*cexp);
                out.clin = Some(*clin);
                out.tau = Some(*tau);
                out.flux_multiplier = Some(*flux_multiplier);
                out.projectile = Some(*projectile);
            }
            ProductionModel::Robbins { coef, .. } => {
                out.cexp = Some(coef[0]);
                out.tau = Some(1.0 / coef[1]);
                out.clin = Some(coef[2]);
                out.cquad = Some(coef[3]);
            }
            ProductionModel::PowerLaw {
                n1_coef,
                slope,
                projectile,
            } => {
                out.n1_coef = Some(*n1_coef);
                out.slope = Some(*slope);
                out.projectile = Some(*projectile);
            }
            ProductionModel::Zahnle {
                decay,
                nj_15,
                p_ec,
                target_radius,
                ..
            } => {
                out.decay = Some(*decay);
                out.nj_15 = Some(*nj_15);
                out.p_ec = Some(*p_ec);
                out.target_radius_m = Some(*target_radius);
            }
            ProductionModel::KuiperBelt { elbow_flux, decay } => {
                out.elbow_flux = Some(*elbow_flux);
                out.decay = Some(*decay);
            }
        }
        out
    }

    /// Typed generator kind ([`GeneratorType::Crater`] or [`GeneratorType::Projectile`]).
    pub fn generator_kind(&self) -> GeneratorType {
        match self {
            ProductionModel::Neukum {
                projectile: true, ..
            }
            | ProductionModel::PowerLaw {
                projectile: true, ..
            }
            | ProductionModel::Zahnle { .. }
            | ProductionModel::KuiperBelt { .. } => GeneratorType::Projectile,
            _ => GeneratorType::Crater,
        }
    }

    /// Whether the diameters are of projectiles ("projectile") or of craters ("crater").
    pub fn generator_type(&self) -> &'static str {
        self.generator_kind().as_str()
    }

    /// The range of ages (My) over which the chronology is valid, if it has one.
    pub fn valid_time(&self) -> (Option<f64>, Option<f64>) {
        match self {
            ProductionModel::Neukum { .. } | ProductionModel::Robbins { .. } => {
                (Some(LUNAR_VALID_TIME.0), Some(LUNAR_VALID_TIME.1))
            }
            _ => (None, None),
        }
    }

    /// The number formed between `time_start` and `time_end` (My before present), relative to the number in the last 1 My.
    pub fn chronology(&self, time_start: f64, time_end: f64) -> f64 {
        match self {
            ProductionModel::Neukum {
                cexp,
                clin,
                tau,
                n1_1my,
                ..
            } => {
                (neukum_n1(*cexp, *clin, *tau, time_start)
                    - neukum_n1(*cexp, *clin, *tau, time_end))
                    / n1_1my
            }
            ProductionModel::Robbins { coef, n1_1my, .. } => {
                (robbins_n1(coef, time_start) - robbins_n1(coef, time_end)) / n1_1my
            }
            ProductionModel::PowerLaw { .. } => time_start - time_end,
            ProductionModel::Zahnle { decay, .. } | ProductionModel::KuiperBelt { decay, .. } => {
                if *decay {
                    decay_chronology(time_start, time_end)
                } else {
                    time_start - time_end
                }
            }
        }
    }

    /// The cumulative number larger than `diameter` (m) per m² formed in the last 1 My.
    pub fn csfd(&self, diameter: f64) -> f64 {
        if !(diameter > 0.0 && diameter.is_finite()) {
            return f64::NAN;
        }
        let d_km = diameter * 1e-3;
        match self {
            ProductionModel::Neukum {
                coef,
                d_range_km,
                lo_anchor,
                hi_anchor,
                csfd_scale,
                projectile,
                ..
            } => {
                let n = if *projectile {
                    r_to_csfd(
                        |d| neukum_csfd_1gy_anchored(coef, *d_range_km, *lo_anchor, *hi_anchor, d),
                        d_km,
                    ) * NEUKUM_PROJECTILE_RNORM
                } else {
                    neukum_csfd_1gy_anchored(coef, *d_range_km, *lo_anchor, *hi_anchor, d_km)
                };
                n * csfd_scale
            }
            ProductionModel::Robbins {
                csfd_scale,
                lo_anchor,
                hi_anchor,
                ..
            } => {
                neukum_csfd_1gy_anchored(
                    &NEUKUM_MOON,
                    (10.0e-3, 1000.0),
                    *lo_anchor,
                    *hi_anchor,
                    d_km,
                ) * csfd_scale
            }
            ProductionModel::PowerLaw { n1_coef, slope, .. } => n1_coef * diameter.powf(*slope),
            ProductionModel::Zahnle {
                case,
                flux_scale,
                branch_consts: [c15, c5, c30, c63],
                ..
            } => {
                let shape = match case {
                    // Eq. 14
                    ZahnleCase::A => {
                        if d_km < 1.5 {
                            1.5 / d_km
                        } else if d_km < 5.0 {
                            (d_km / 1.5).powf(-1.7)
                        } else if d_km < 30.0 {
                            c5 * (d_km / 5.0).powf(-2.5)
                        } else {
                            c30 * (d_km / 30.0).powf(-3.2)
                        }
                    }
                    // Eq. 15
                    ZahnleCase::B => {
                        if d_km < 1.5 {
                            c15 * (d_km / 1.5).powf(-1.7)
                        } else if d_km < 30.0 {
                            c5 * (d_km / 5.0).powf(-2.5)
                        } else {
                            c30 * (d_km / 30.0).powf(-3.2)
                        }
                    }
                    // Eq. 16
                    ZahnleCase::C => {
                        if d_km < 6.3 {
                            c63 * (d_km / 6.3).powf(-2.5)
                        } else {
                            c30 * (d_km / 30.0).powf(-3.2)
                        }
                    }
                };
                flux_scale * shape
            }
            ProductionModel::KuiperBelt { elbow_flux, .. } => {
                // A continuous broken power law with slopes 0.75 (d <= 2 km), 2.0 (2 < d <= 100 km) and 4.0 (d > 100 km)
                if d_km <= 2.0 {
                    elbow_flux * (d_km * 0.5).powf(-0.75)
                } else if d_km <= 100.0 {
                    let r = 2.0 / d_km;
                    elbow_flux * r * r
                } else {
                    let knee = elbow_flux * 4.0e-4;
                    let r = 100.0 / d_km;
                    let r2 = r * r;
                    knee * r2 * r2
                }
            }
        }
    }

    /// Differential cumulative density `-dN(>D)/d(ln D)` (`>= 0`, per m²) over the last 1 My.
    pub fn csfd_dn_dln_d(&self, diameter: f64) -> f64 {
        if !(diameter > 0.0 && diameter.is_finite()) {
            return f64::NAN;
        }
        match self {
            ProductionModel::PowerLaw { n1_coef, slope, .. } => {
                (-slope * n1_coef * diameter.powf(*slope)).max(0.0)
            }
            ProductionModel::Neukum {
                coef,
                d_range_km,
                lo_anchor,
                hi_anchor,
                csfd_scale,
                projectile: false,
                ..
            } => {
                let d_km = diameter * 1e-3;
                let (n_1gy, slope) = if d_km < d_range_km.0 {
                    (
                        lo_anchor.0 * (d_km / d_range_km.0).powf(lo_anchor.1),
                        lo_anchor.1,
                    )
                } else if d_km > d_range_km.1 {
                    (
                        hi_anchor.0 * (d_km / d_range_km.1).powf(hi_anchor.1),
                        hi_anchor.1,
                    )
                } else {
                    let x = d_km.log10();
                    (
                        10f64.powf(poly_log10_at_x(coef, x)),
                        poly_log10_slope_at_x(coef, x),
                    )
                };
                (-slope * n_1gy * csfd_scale).max(0.0)
            }
            ProductionModel::Robbins {
                lo_anchor,
                hi_anchor,
                csfd_scale,
                ..
            } => {
                let d_km = diameter * 1e-3;
                let (lo, hi) = (10.0e-3, 1000.0);
                let (n_1gy, slope) = if d_km < lo {
                    (lo_anchor.0 * (d_km / lo).powf(lo_anchor.1), lo_anchor.1)
                } else if d_km > hi {
                    (hi_anchor.0 * (d_km / hi).powf(hi_anchor.1), hi_anchor.1)
                } else {
                    let x = d_km.log10();
                    (
                        10f64.powf(poly_log10_at_x(&NEUKUM_MOON, x)),
                        poly_log10_slope_at_x(&NEUKUM_MOON, x),
                    )
                };
                (-slope * n_1gy * csfd_scale).max(0.0)
            }
            ProductionModel::Zahnle { case, .. } => {
                let d_km = diameter * 1e-3;
                let slope = match case {
                    ZahnleCase::A => {
                        if d_km < 1.5 {
                            1.0
                        } else if d_km < 5.0 {
                            1.7
                        } else if d_km < 30.0 {
                            2.5
                        } else {
                            3.2
                        }
                    }
                    ZahnleCase::B => {
                        if d_km < 1.5 {
                            1.7
                        } else if d_km < 30.0 {
                            2.5
                        } else {
                            3.2
                        }
                    }
                    ZahnleCase::C => {
                        if d_km < 6.3 {
                            2.5
                        } else {
                            3.2
                        }
                    }
                };
                (slope * self.csfd(diameter)).max(0.0)
            }
            ProductionModel::KuiperBelt { .. } => {
                let d_km = diameter * 1e-3;
                let slope = if d_km <= 2.0 {
                    0.75
                } else if d_km <= 100.0 {
                    2.0
                } else {
                    4.0
                };
                (slope * self.csfd(diameter)).max(0.0)
            }
            ProductionModel::Neukum {
                projectile: true, ..
            } => {
                const H: f64 = 1.0e-4;
                let lo = self.csfd(diameter * (-H).exp());
                let hi = self.csfd(diameter * H.exp());
                ((lo - hi) / (2.0 * H)).max(0.0)
            }
        }
    }

    /// Differential cumulative density `-dN(>D)/d(ln D)` (`>= 0`, per m²) formed between `time_start` and `time_end` (My).
    #[inline]
    pub fn dn_dln_d(&self, diameter: f64, time_start: f64, time_end: f64) -> f64 {
        let base = self.csfd_dn_dln_d(diameter);
        if base.is_nan() {
            return f64::NAN;
        }
        (base * self.chronology(time_start, time_end)).max(0.0)
    }

    /// Batch evaluation of [`Self::csfd_dn_dln_d`] over a slice of diameters (m).
    pub fn csfd_dn_dln_d_slice(&self, diameters: &[f64]) -> Vec<f64> {
        diameters.iter().map(|&d| self.csfd_dn_dln_d(d)).collect()
    }

    /// The cumulative number larger than `diameter` (m) per m² formed between `time_start` and `time_end` (My).
    #[inline]
    pub fn function(&self, diameter: f64, time_start: f64, time_end: f64) -> f64 {
        self.csfd(diameter) * self.chronology(time_start, time_end)
    }

    /// The age (My) at which a surface has `cumulative_number_density` objects larger than `diameter` (m) per m².
    pub fn age_from_d_n(&self, diameter: f64, cumulative_number_density: f64) -> Result<f64> {
        if !(diameter > 0.0 && diameter.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "diameter must be positive and finite, got {diameter}"
            )));
        }
        let (lo, hi) = self.valid_time();
        let (lo, hi) = (lo.unwrap_or(AGE_BRACKET.0), hi.unwrap_or(AGE_BRACKET.1));
        let csfd = self.csfd(diameter);
        let f = |t: f64| Ok(csfd * self.chronology(t, 0.0) - cumulative_number_density);
        root(
            brentq(f, lo, hi, ROOT_XTOL, BRENTQ_RTOL, BRENTQ_MAXITER)?,
            "diameter and cumulative number",
        )
    }

    /// The diameter (m) larger than which `cumulative_number_density` objects per m² form between the two times (My).
    pub fn d_from_n_age(
        &self,
        cumulative_number_density: f64,
        time_start: f64,
        time_end: f64,
    ) -> Result<f64> {
        let chron = self.chronology(time_start, time_end);
        let f = |d: f64| Ok(self.csfd(d) * chron - cumulative_number_density);
        root(
            brentq(
                f,
                D_BRACKET.0,
                D_BRACKET.1,
                ROOT_XTOL,
                BRENTQ_RTOL,
                BRENTQ_MAXITER,
            )?,
            "cumulative number and age",
        )
    }

    /// Batch evaluation of [`Self::csfd`] over a slice of diameters (m).
    pub fn csfd_slice(&self, diameters: &[f64]) -> Vec<f64> {
        diameters.iter().map(|&d| self.csfd(d)).collect()
    }

    /// Batch evaluation of [`Self::chronology`] over matching `time_starts` and `time_ends` slices (My).
    pub fn chronology_slice(&self, time_starts: &[f64], time_ends: &[f64]) -> Result<Vec<f64>> {
        if time_starts.len() != time_ends.len() {
            return Err(CratermakerError::DimensionMismatch(format!(
                "time_starts and time_ends have different lengths ({} and {})",
                time_starts.len(),
                time_ends.len()
            )));
        }
        Ok(time_starts
            .iter()
            .zip(time_ends.iter())
            .map(|(&ts, &te)| self.chronology(ts, te))
            .collect())
    }

    /// Batch evaluation of [`Self::age_from_d_n`] over matching slices.
    pub fn age_from_d_n_slice(&self, diameters: &[f64], cnd: &[f64]) -> Result<Vec<f64>> {
        if diameters.len() != cnd.len() {
            return Err(CratermakerError::DimensionMismatch(format!(
                "diameters and cumulative_number_density have different lengths ({} and {})",
                diameters.len(),
                cnd.len()
            )));
        }
        diameters
            .iter()
            .zip(cnd.iter())
            .map(|(&d, &n)| self.age_from_d_n(d, n))
            .collect()
    }

    /// Batch evaluation of [`Self::d_from_n_age`] over matching slices.
    pub fn d_from_n_age_slice(
        &self,
        cnd: &[f64],
        time_starts: &[f64],
        time_ends: &[f64],
    ) -> Result<Vec<f64>> {
        if cnd.len() != time_starts.len() || cnd.len() != time_ends.len() {
            return Err(CratermakerError::DimensionMismatch(format!(
                "cnd, time_starts, and time_ends must have matching lengths ({}, {}, {})",
                cnd.len(),
                time_starts.len(),
                time_ends.len()
            )));
        }
        cnd.iter()
            .zip(time_starts.iter().zip(time_ends.iter()))
            .map(|(&n, (&ts, &te))| self.d_from_n_age(n, ts, te))
            .collect()
    }

    /// The model tabulated for sampling between `time_start` and `time_end` (My) with diameters (m) from `dmin` to `dmax`,
    /// on the grids of [`population_grids`]: the size distribution times the chronology of each time step.
    pub fn table(
        &self,
        time_start: f64,
        time_end: f64,
        dmin: f64,
        dmax: f64,
    ) -> Result<ProductionTable> {
        let (times, diameters) = population_grids(time_start, time_end, dmin, dmax)?;
        let csfd: Vec<f64> = diameters.iter().map(|&d| self.csfd(d)).collect();
        let chronology: Vec<f64> = times
            .windows(2)
            .map(|w| self.chronology(w[1], w[0]))
            .collect();
        let cumulative = Array2::from_shape_fn((chronology.len(), csfd.len()), |(k, j)| {
            csfd[j] * chronology[k]
        });
        ProductionTable::new(times, &diameters, cumulative)
    }

    /// Formation times between `time_end` and `time_start` (My) of craters of the given diameters (m), in their order.
    pub fn sample_times<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        time_start: f64,
        time_end: f64,
        diameters: &[f64],
    ) -> Result<Vec<f64>> {
        if diameters.is_empty() {
            return Ok(Vec::new());
        }
        let (dmin, dmax) = spanning_diameter_range(diameters)?;
        let (times, grid_diameters) = population_grids(time_start, time_end, dmin, dmax)?;
        let lo = grid_diameters[0];
        let hi = *grid_diameters.last().unwrap();
        let c_lo = self.csfd(lo);
        let c_hi = self.csfd(hi);
        if !(c_lo.is_finite() && c_hi.is_finite() && c_lo > c_hi) {
            return Err(CratermakerError::InvalidInput(format!(
                "no craters of diameter {} form between the times",
                diameters[0]
            )));
        }
        let chron_weights: Vec<f64> = times
            .windows(2)
            .map(|w| self.chronology(w[1], w[0]))
            .collect();
        let sampler = weighted_sampler(&chron_weights).map_err(|_| {
            CratermakerError::InvalidInput(format!(
                "no craters of diameter {} form between the times",
                diameters[0]
            ))
        })?;
        diameters
            .iter()
            .map(|&d| {
                if !(d >= lo && d <= hi) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "diameter {d} is outside the table ({lo}, {hi})"
                    )));
                }
                let k = sample_weighted(rng, &sampler);
                Ok(uniform(rng, times[k], times[k + 1]))
            })
            .collect()
    }

    /// A random population formed on `area` m² between `time_start` and `time_end` (My), with diameters (m) in
    /// `diameter_range` ([`ProductionTable::sample`]). Returns the diameters and times, from oldest to youngest.
    ///
    /// Uses a separable 1D fast path: checks the expected Poisson count first (returning immediately with zero
    /// allocations when `count == 0`) and samples directly from 1D `chronology[1000]` and `csfd[50]` arrays when
    /// `count > 0`, producing identical RNG draws and diameters to [`ProductionTable::sample`].
    pub fn sample<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        time_start: f64,
        time_end: f64,
        diameter_range: (f64, f64),
        area: f64,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        let (dmin, dmax) = diameter_range;
        if !(dmin > 0.0 && dmax >= dmin && dmax.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "Diameter range invalid: ({dmin}, {dmax})"
            )));
        }
        if !time_start.is_finite() || !time_end.is_finite() {
            return Err(CratermakerError::InvalidInput(format!(
                "time_start ({time_start}) and time_end ({time_end}) must be finite"
            )));
        }
        if !(area >= 0.0 && area.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "area must be finite and non-negative, got {area}"
            )));
        }
        if dmax == dmin || time_start <= time_end || area == 0.0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let c_min = self.csfd(dmin);
        let c_max = self.csfd(dmax);
        let chron_total = self.chronology(time_start, time_end);
        if !(c_min >= 0.0
            && c_min.is_finite()
            && c_max >= 0.0
            && c_max.is_finite()
            && chron_total >= 0.0
            && chron_total.is_finite())
        {
            return Err(CratermakerError::InvalidInput(
                "the cumulative numbers must be finite and non-negative".into(),
            ));
        }
        if c_max > c_min {
            return Err(CratermakerError::InvalidInput(
                "the cumulative number must not increase with diameter".into(),
            ));
        }
        let span = c_min - c_max;
        let expected = span * chron_total * area;
        let n = rng::poisson(rng, expected)? as usize;
        if n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let (times, diameters) = population_grids(time_start, time_end, dmin, dmax)?;
        let csfd: Vec<f64> = diameters.iter().map(|&d| self.csfd(d)).collect();
        let log_d: Vec<f64> = diameters.iter().map(|&d| d.ln()).collect();
        let weights: Vec<f64> = times
            .windows(2)
            .map(|w| span * self.chronology(w[1], w[0]))
            .collect();
        let sampler = weighted_sampler(&weights)?;
        let last = csfd.len() - 1;
        let mut population: Vec<(f64, f64)> = (0..n)
            .map(|_| {
                let k = sample_weighted(rng, &sampler);
                let target = csfd[last] + rng::random(rng) * (csfd[0] - csfd[last]);
                let d = invert_decreasing_1d(&log_d, &csfd, target);
                (d, uniform(rng, times[k], times[k + 1]))
            })
            .collect();
        population.sort_by(|a, b| b.1.total_cmp(&a.1));
        Ok(population.into_iter().unzip())
    }
}

fn root(result: BrentqResult, what: &str) -> Result<f64> {
    match result {
        BrentqResult::Converged(x) => Ok(x),
        BrentqResult::NotConverged(_) => Err(CratermakerError::ConvergenceFailure(format!(
            "The root finding algorithm did not converge for the {what}"
        ))),
        BrentqResult::SignError => Err(CratermakerError::InvalidInput(format!(
            "No root lies in the search bracket for the {what}"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::new_rng;

    #[test]
    fn neukum_moon_matches_the_published_value_at_1_gy() {
        // N(D > 1 km) at 1 Gy is 10^a0 + Cexp (exp(1/tau) - 1) per km², and csfd * chronology(1000) reproduces it
        let m = ProductionModel::neukum("Moon").unwrap();
        let n = m.function(1000.0, 1000.0, 0.0) * 1e6;
        let expected = 10f64.powf(NEUKUM_MOON[0]);
        assert!((n / expected - 1.0).abs() < 1e-3, "{n} vs {expected}");
    }

    #[test]
    fn neukum_extrapolation_continues_the_polynomial_slope() {
        // Below the range the extension has the polynomial's value and local slope at the edge; above it, the slope
        // steepened by 5
        for coef in [&NEUKUM_MOON[..], &NEUKUM_MARS[..]] {
            let (lo, hi) = (0.01, 362.0);
            let slope = |d0: f64, d1: f64| {
                (neukum_csfd_1gy(coef, (lo, hi), d1) / neukum_csfd_1gy(coef, (lo, hi), d0)).log10()
                    / (d1 / d0).log10()
            };
            let h = 1e-6;
            assert!(
                (slope(lo * (1.0 - 2.0 * h), lo * (1.0 - h))
                    - slope(lo * (1.0 + h), lo * (1.0 + 2.0 * h)))
                .abs()
                    < 1e-4
            );
            assert!(
                (slope(hi * (1.0 + h), hi * (1.0 + 2.0 * h))
                    - (slope(hi * (1.0 - 2.0 * h), hi * (1.0 - h)) - 5.0))
                    .abs()
                    < 1e-4
            );
            let edge = neukum_csfd_1gy(coef, (lo, hi), lo);
            assert!(
                (neukum_csfd_1gy(coef, (lo, hi), lo * (1.0 - 1e-12)) / edge - 1.0).abs() < 1e-9
            );
        }
    }

    #[test]
    fn age_and_diameter_roots_invert_the_function() {
        for m in [
            ProductionModel::neukum("Moon").unwrap(),
            ProductionModel::robbins("quadratic").unwrap(),
            ProductionModel::power_law(5.429e-3, -3.155, false).unwrap(),
            ProductionModel::kuiper_belt("Pluto", true).unwrap(),
        ] {
            let n = m.function(2000.0, 3500.0, 0.0);
            let age = m.age_from_d_n(2000.0, n).unwrap();
            assert!((age - 3500.0).abs() < 1e-6, "{m:?}: {age}");
            let n = m.function(5000.0, 3000.0, 100.0);
            let d = m.d_from_n_age(n, 3000.0, 100.0).unwrap();
            assert!((d / 5000.0 - 1.0).abs() < 1e-9, "{m:?}: {d}");
        }
    }

    #[test]
    fn versions_are_case_insensitive_and_checked() {
        assert!(ProductionModel::zahnle("europa", ZahnleCase::A, true, 0.005, 1.56e6).is_ok());
        assert!(ProductionModel::zahnle("Vulcan", ZahnleCase::A, true, 0.005, 1.56e6).is_err());
        assert!(ProductionModel::neukum("Venus").is_err());
        assert_eq!(
            ProductionModel::kuiper_belt("CHARON", false)
                .unwrap()
                .generator_type(),
            "projectile"
        );
    }

    #[test]
    fn sample_draws_the_expected_number() {
        let m = ProductionModel::power_law(1e-2, -2.0, false).unwrap();
        // Expected number larger than 10 m on 1e6 m² over 2 My: 1e-2 * 10^-2 * 2 * 1e6 = 200
        let mut rng = new_rng(Some(4), 0);
        let total: usize = (0..200)
            .map(|_| {
                m.sample(&mut rng, 2.0, 0.0, (10.0, 1000.0), 1e6)
                    .unwrap()
                    .0
                    .len()
            })
            .sum();
        let mean = total as f64 / 200.0;
        assert!((mean - 200.0).abs() < 3.0, "{mean}");
        let (d, t) = m.sample(&mut rng, 2.0, 0.0, (10.0, 1000.0), 1e6).unwrap();
        assert_eq!(d.len(), t.len());
        assert!(t.windows(2).all(|w| w[0] >= w[1]));
    }

    #[test]
    fn dn_dln_d_matches_symmetric_finite_difference_and_separable_sample_matches_table() {
        let models = [
            ProductionModel::neukum("Moon").unwrap(),
            ProductionModel::neukum("Mars").unwrap(),
            ProductionModel::neukum("Projectile").unwrap(),
            ProductionModel::robbins("quadratic").unwrap(),
            ProductionModel::power_law(5.429e-3, -3.155, false).unwrap(),
            ProductionModel::zahnle("Europa", ZahnleCase::A, true, 0.005, 1.56e6).unwrap(),
            ProductionModel::kuiper_belt("Pluto", true).unwrap(),
        ];
        let h = 1.0e-5_f64;
        for m in &models {
            for &d in &[2.0, 50.0, 800.0, 10_000.0, 2.5e6] {
                let got = m.csfd_dn_dln_d(d);
                let fd = (m.csfd(d * (-h).exp()) - m.csfd(d * h.exp())).max(0.0) / (2.0 * h);
                assert!(
                    (got - fd).abs() <= 1e-7 * fd.max(1e-300),
                    "{m:?} d={d}: got={got} fd={fd}"
                );
                let got_t = m.dn_dln_d(d, 3500.0, 500.0);
                let fd_t = fd * m.chronology(3500.0, 500.0);
                assert!(
                    (got_t - fd_t).abs() <= 1e-7 * fd_t.max(1e-300),
                    "{m:?} d={d}: got_t={got_t} fd_t={fd_t}"
                );
            }

            // Separable 1D sample matches full 2D ProductionTable::sample
            let mut rng_1d = new_rng(Some(21), 0);
            let mut rng_2d = new_rng(Some(21), 0);
            let (d1, t1) = m
                .sample(&mut rng_1d, 500.0, 0.0, (100.0, 1e4), 1e9)
                .unwrap();
            let tbl = m.table(500.0, 0.0, 100.0, 1e4).unwrap();
            let (d2, t2) = tbl.sample(&mut rng_2d, 1e9).unwrap();
            assert_eq!(d1.len(), d2.len());
            for (a, b) in d1.iter().zip(&d2) {
                assert!((a - b).abs() <= 1e-12 * b.abs(), "{a} vs {b}");
            }
            assert_eq!(t1, t2);
        }
    }
}
