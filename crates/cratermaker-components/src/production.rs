//! Crater and projectile production functions.
//!
//! Every model is separable: the cumulative number of craters (or projectiles) larger than a diameter `D` formed per m²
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

use crate::montecarlo::{sample_diameters, sample_times};
use crate::rng::poisson;
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BrentqResult, brentq};
use rand::Rng;
use std::f64::consts::PI;

/// Coefficients of the Neukum production polynomials, log10 N(>D) = sum a_i log10(D/km)^i, for N per km² at 1 Gy.
///
/// The lunar a0 is -3.0768, correcting a typo (-3.0876) in Table 1 of Neukum et al. (2001): the linear term of the
/// chronology is 10^a0 = 8.38e-4. The projectile coefficients are those of an R-plot (Ivanov et al., 2001).
pub const NEUKUM_MOON: [f64; 12] = [
    -3.0768, -3.557528, 0.781027, 1.021521, -0.156012, -0.444058, 0.019977, 0.086850, -0.005874, -0.006809, 8.25e-4, 5.54e-5,
];
pub const NEUKUM_MARS: [f64; 12] = [
    -3.384, -3.197, 1.257, 0.7915, -0.4861, -0.3630, 0.1016, 6.756e-2, -1.181e-2, -4.753e-3, 6.233e-4, 5.805e-5,
];
pub const NEUKUM_PROJECTILE: [f64; 15] = [
    0.0, 1.375458, 1.272521e-1, -1.282166, -3.074558e-1, 4.149280e-1, 1.910668e-1, -4.260980e-2, -3.976305e-2,
    -3.180179e-3, 2.799369e-3, 6.892223e-4, 2.614385e-6, -1.416178e-5, -1.191124e-6,
];

/// The versions of the Neukum production function.
pub const NEUKUM_VERSIONS: [&str; 3] = ["Moon", "Mars", "Projectile"];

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
pub const ROBBINS_FITS: [(&str, [f64; 4]); 2] =
    [("quadratic", [7.26e-41, 22.6, 9.49e-4, 1.88e-4]), ("linear", [9.83e-31, 16.7, 1.19e-3, 0.0])];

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
    [("Arrokoth", arrokoth), ("Pluto", pluto), ("Charon", 0.16 * (1188.3f64 / 606.0).powi(2) * pluto)]
}

/// The age of the Solar System (My), from which the 1/t decay of the outer Solar System impact rate starts.
const SOLAR_SYSTEM_AGE_MY: f64 = 4560.0;
/// The smallest time since the formation of the Solar System (My) in the 1/t decay, which keeps it finite.
const MIN_TAU_MY: f64 = 10.0;

/// The number of diameters at which the size distribution is tabulated for sampling.
const SAMPLE_N_DIAMETERS: usize = 50;
/// The number of steps of an interval at which the chronology is tabulated for sampling times.
const SAMPLE_N_TIME_STEPS: usize = 1000;
/// The absolute tolerance of the root finding of ages (My) and diameters (m).
const ROOT_XTOL: f64 = 1e-8;
/// The bracket of the diameters (m) searched by [`ProductionModel::d_from_n_age`].
const D_BRACKET: (f64, f64) = (1e-6, 1e6);
/// The bracket of ages (My) searched by [`ProductionModel::age_from_d_n`] when the model has no valid time range.
const AGE_BRACKET: (f64, f64) = (0.0, 1e6);

/// The size distribution case of the Zahnle et al. (2003) ecliptic-comet model (Eqs. 14-16).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ZahnleCase {
    A,
    B,
    C,
}

/// A production function.
#[derive(Debug, Clone, PartialEq)]
pub enum ProductionModel {
    Neukum { coef: Vec<f64>, d_range_km: (f64, f64), cexp: f64, clin: f64, tau: f64, projectile: bool },
    Robbins { coef: [f64; 4] },
    PowerLaw { n1_coef: f64, slope: f64, projectile: bool },
    Zahnle { case: ZahnleCase, decay: bool, nj_15: f64, p_ec: f64, target_radius: f64 },
    KuiperBelt { elbow_flux: f64, decay: bool },
}

/// The entry of a named table, matched without regard to case.
fn lookup<T: Copy>(table: &[(&'static str, T)], name: &str, what: &str) -> Result<(&'static str, T), String> {
    table.iter().find(|(k, _)| k.eq_ignore_ascii_case(name)).copied().ok_or_else(|| {
        let valid: Vec<&str> = table.iter().map(|(k, _)| *k).collect();
        format!("Unknown {what} {name:?}. Valid options are {valid:?}")
    })
}

/// log10 N from a polynomial in log10(D/km).
#[inline]
fn poly_log10(coef: &[f64], d_km: f64) -> f64 {
    let x = d_km.log10();
    coef.iter().enumerate().map(|(i, c)| c * x.powi(i as i32)).sum()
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
    c[0] * ((t / (1.0 / c[1])).exp() - 1.0) + c[2] * t + c[3] * t * t
}

/// The slope d(log10 N) / d(log10 D) of a polynomial in log10(D/km).
#[inline]
fn poly_log10_slope(coef: &[f64], d_km: f64) -> f64 {
    let x = d_km.log10();
    coef.iter().enumerate().skip(1).map(|(i, c)| i as f64 * c * x.powi(i as i32 - 1)).sum()
}

/// The Neukum size distribution at 1 Gy (per km², D in km), extrapolated as power laws outside its valid range.
///
/// Each extrapolation continues the polynomial from the end of the range with the polynomial's value and slope there,
/// and the upper branch is steepened by 5 to keep anomalously large craters from forming.
fn neukum_csfd_1gy(coef: &[f64], (lo, hi): (f64, f64), d_km: f64) -> f64 {
    if d_km < lo {
        let (a, p) = (10f64.powf(poly_log10(coef, lo)), poly_log10_slope(coef, lo));
        a * (d_km / lo).powf(p)
    } else if d_km > hi {
        let (a, p) = (10f64.powf(poly_log10(coef, hi)), poly_log10_slope(coef, hi) - 5.0);
        a * (d_km / hi).powf(p)
    } else {
        10f64.powf(poly_log10(coef, d_km))
    }
}

/// The cumulative number larger than `d_km` from an R-plot function, integrated in steps of √2 in diameter up to 10⁶ km.
fn r_to_csfd(r: impl Fn(f64) -> f64, d_km: f64) -> f64 {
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
    /// The Neukum production function: version "Moon" or "Mars" (craters) or "Projectile".
    pub fn neukum(version: &str) -> Result<Self, String> {
        let clin_moon = 10f64.powf(NEUKUM_MOON[0]);
        let (coef, d_range_m, projectile): (&[f64], (f64, f64), bool) = match version.to_ascii_lowercase().as_str() {
            "moon" => (&NEUKUM_MOON, (10.0, 1000.0e3), false),
            "mars" => (&NEUKUM_MARS, (15.0, 362.0e3), false),
            // Estimated from Fig. 16 of Ivanov et al. (2001)
            "projectile" => (&NEUKUM_PROJECTILE, (0.1, 200.0e3), true),
            _ => return Err(format!("Invalid version '{version}'. Valid options are {NEUKUM_VERSIONS:?}")),
        };
        let clin = 10f64.powf(coef[0]);
        // The exponential term scales with the linear one from the lunar value
        let cexp = if version.eq_ignore_ascii_case("moon") { NEUKUM_CEXP_MOON } else { NEUKUM_CEXP_MOON * clin / clin_moon };
        Ok(ProductionModel::Neukum {
            coef: coef.to_vec(),
            d_range_km: (d_range_m.0 * 1e-3, d_range_m.1 * 1e-3),
            cexp,
            clin,
            tau: NEUKUM_TAU,
            projectile,
        })
    }

    /// The Robbins (2014) lunar chronology with the lunar Neukum size distribution: fit "quadratic" or "linear".
    pub fn robbins(fit: &str) -> Result<Self, String> {
        let (_, coef) = lookup(&ROBBINS_FITS, fit, "Robbins fit")?;
        Ok(ProductionModel::Robbins { coef })
    }

    /// A power law N(>D) = n1_coef D^slope per m² per My (D in m), with a constant impact rate.
    pub fn power_law(n1_coef: f64, slope: f64, projectile: bool) -> Result<Self, String> {
        if !(n1_coef >= 0.0 && n1_coef.is_finite()) {
            return Err("N1_coef must be positive".into());
        }
        Ok(ProductionModel::PowerLaw { n1_coef, slope, projectile })
    }

    /// The Zahnle et al. (2003) ecliptic-comet projectiles on an outer Solar System body of radius `target_radius` (m).
    pub fn zahnle(version: &str, case: ZahnleCase, decay: bool, nj_15: f64, target_radius: f64) -> Result<Self, String> {
        let (_, p_ec) = lookup(&ZAHNLE_PEC, version, "ZahnleProduction version")?;
        if nj_15.is_nan() || nj_15 <= 0.0 {
            return Err("nj_15 must be a positive float".into());
        }
        if target_radius.is_nan() || target_radius <= 0.0 {
            return Err("the target radius must be positive".into());
        }
        Ok(ProductionModel::Zahnle { case, decay, nj_15, p_ec, target_radius })
    }

    /// The Kuiper Belt projectiles on "Pluto", "Charon" or "Arrokoth".
    pub fn kuiper_belt(version: &str, decay: bool) -> Result<Self, String> {
        let (_, elbow_flux) = lookup(&kuiper_belt_elbow_fluxes(), version, "KuiperBeltProduction version")?;
        Ok(ProductionModel::KuiperBelt { elbow_flux, decay })
    }

    /// Whether the diameters are of projectiles ("projectile") or of craters ("crater").
    pub fn generator_type(&self) -> &'static str {
        match self {
            ProductionModel::Neukum { projectile: true, .. }
            | ProductionModel::PowerLaw { projectile: true, .. }
            | ProductionModel::Zahnle { .. }
            | ProductionModel::KuiperBelt { .. } => "projectile",
            _ => "crater",
        }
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
            ProductionModel::Neukum { cexp, clin, tau, .. } => {
                (neukum_n1(*cexp, *clin, *tau, time_start) - neukum_n1(*cexp, *clin, *tau, time_end))
                    / neukum_n1(*cexp, *clin, *tau, 1.0)
            }
            ProductionModel::Robbins { coef } => {
                (robbins_n1(coef, time_start) - robbins_n1(coef, time_end)) / robbins_n1(coef, 1.0)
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
        let d_km = diameter * 1e-3;
        match self {
            ProductionModel::Neukum { coef, d_range_km, projectile, .. } => {
                // Cratermaker's reference age is 1 My, not 1 Gy: this makes the value at 1 Gy exactly the Neukum value
                let age_norm = 1000.0 / self.chronology(1000.0, 0.0);
                let n = if *projectile {
                    r_to_csfd(|d| neukum_csfd_1gy(coef, *d_range_km, d), d_km) * NEUKUM_PROJECTILE_RNORM
                } else {
                    neukum_csfd_1gy(coef, *d_range_km, d_km)
                };
                n * age_norm * 1e-9 // from per Gy per km² to per My per m²
            }
            ProductionModel::Robbins { coef } => {
                // The lunar Neukum shape, normalized to Robbins' N(1 km) at 1 My
                let range = (10.0e-3, 1000.0);
                neukum_csfd_1gy(&NEUKUM_MOON, range, d_km) / neukum_csfd_1gy(&NEUKUM_MOON, range, 1.0)
                    * robbins_n1(coef, 1.0)
                    * 1e-6
            }
            ProductionModel::PowerLaw { n1_coef, slope, .. } => n1_coef * diameter.powf(*slope),
            ProductionModel::Zahnle { case, nj_15: nj, p_ec, target_radius, .. } => {
                let rate_j = match case {
                    // Eq. 14
                    ZahnleCase::A => {
                        let c5 = (1.5f64 / 5.0).powf(1.7);
                        let c30 = c5 * (5.0f64 / 30.0).powf(2.5);
                        if d_km < 1.5 {
                            nj * (d_km / 1.5).powf(-1.0)
                        } else if d_km < 5.0 {
                            nj * (d_km / 1.5).powf(-1.7)
                        } else if d_km < 30.0 {
                            nj * c5 * (d_km / 5.0).powf(-2.5)
                        } else {
                            nj * c30 * (d_km / 30.0).powf(-3.2)
                        }
                    }
                    // Eq. 15
                    ZahnleCase::B => {
                        let c15 = (5.0f64 / 1.5).powf(0.8);
                        let c5 = (1.5f64 / 5.0).powf(1.7);
                        let c30 = c5 * (5.0f64 / 30.0).powf(2.5);
                        if d_km < 1.5 {
                            nj * c15 * (d_km / 1.5).powf(-1.7)
                        } else if d_km < 30.0 {
                            nj * c5 * (d_km / 5.0).powf(-2.5)
                        } else {
                            nj * c30 * (d_km / 30.0).powf(-3.2)
                        }
                    }
                    // Eq. 16
                    ZahnleCase::C => {
                        let c30 = (1.5f64 / 5.0).powf(1.7) * (5.0f64 / 30.0).powf(2.5);
                        let c63 = c30 * (30.0f64 / 6.3).powf(3.2);
                        if d_km < 6.3 { nj * c63 * (d_km / 6.3).powf(-2.5) } else { nj * c30 * (d_km / 30.0).powf(-3.2) }
                    }
                };
                p_ec * rate_j * 1.0e6 / (4.0 * PI * target_radius * target_radius)
            }
            ProductionModel::KuiperBelt { elbow_flux, .. } => {
                // A continuous broken power law with slopes 0.75 (d <= 2 km), 2.0 (2 < d <= 100 km) and 4.0 (d > 100 km)
                let knee = elbow_flux * (100.0f64 / 2.0).powf(-2.0);
                if d_km <= 2.0 {
                    elbow_flux * (d_km / 2.0).powf(-0.75)
                } else if d_km <= 100.0 {
                    elbow_flux * (d_km / 2.0).powf(-2.0)
                } else {
                    knee * (d_km / 100.0).powf(-4.0)
                }
            }
        }
    }

    /// The cumulative number larger than `diameter` (m) per m² formed between `time_start` and `time_end` (My).
    #[inline]
    pub fn function(&self, diameter: f64, time_start: f64, time_end: f64) -> f64 {
        self.csfd(diameter) * self.chronology(time_start, time_end)
    }

    /// The age (My) at which a surface has `cumulative_number_density` objects larger than `diameter` (m) per m².
    pub fn age_from_d_n(&self, diameter: f64, cumulative_number_density: f64) -> Result<f64, String> {
        let (lo, hi) = self.valid_time();
        let (lo, hi) = (lo.unwrap_or(AGE_BRACKET.0), hi.unwrap_or(AGE_BRACKET.1));
        let csfd = self.csfd(diameter);
        let f = |t: f64| Ok(csfd * self.chronology(t, 0.0) - cumulative_number_density);
        root(brentq(f, lo, hi, ROOT_XTOL, BRENTQ_RTOL, BRENTQ_MAXITER)?, "diameter and cumulative number")
    }

    /// The diameter (m) larger than which `cumulative_number_density` objects per m² form between the two times (My).
    pub fn d_from_n_age(&self, cumulative_number_density: f64, time_start: f64, time_end: f64) -> Result<f64, String> {
        let chron = self.chronology(time_start, time_end);
        let f = |d: f64| Ok(self.csfd(d) * chron - cumulative_number_density);
        root(brentq(f, D_BRACKET.0, D_BRACKET.1, ROOT_XTOL, BRENTQ_RTOL, BRENTQ_MAXITER)?, "cumulative number and age")
    }

    /// `n` formation times between `time_end` and `time_start` (My), sorted from oldest to youngest.
    ///
    /// Since the model is separable, the times do not depend on the diameters they are paired with.
    pub fn sample_times<R: Rng + ?Sized>(&self, rng: &mut R, time_start: f64, time_end: f64, n: usize) -> Result<Vec<f64>, String> {
        if n == 0 {
            return Ok(Vec::new());
        }
        let times = linspace(time_end, time_start, SAMPLE_N_TIME_STEPS + 1);
        let cumulative: Vec<f64> = times.iter().map(|&t| self.chronology(t, time_end)).collect();
        let mut out = sample_times(rng, &times, &cumulative, n)?;
        out.sort_by(|a, b| b.total_cmp(a));
        Ok(out)
    }

    /// A random population formed on `area` m² between `time_start` and `time_end` (My), with diameters (m) in
    /// `diameter_range`: the number is drawn from a Poisson distribution with the expected number, the diameters from the
    /// size distribution, and the times from the chronology (sorted from oldest to youngest).
    pub fn sample<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        time_start: f64,
        time_end: f64,
        diameter_range: (f64, f64),
        area: f64,
        compute_time: bool,
    ) -> Result<(Vec<f64>, Vec<f64>), String> {
        let (dmin, dmax) = diameter_range;
        if !(dmin > 0.0 && dmax >= dmin) {
            return Err(format!("Diameter range invalid: ({dmin}, {dmax})"));
        }
        let diameters: Vec<f64> =
            linspace(dmin.log10(), dmax.log10(), SAMPLE_N_DIAMETERS).into_iter().map(|x| 10f64.powf(x)).collect();
        let cumulative: Vec<f64> = diameters.iter().map(|&d| self.function(d, time_start, time_end)).collect();
        let n = poisson(rng, cumulative[0] * area)? as usize;
        if n == 0 {
            return Ok((Vec::new(), Vec::new()));
        }
        let sampled = sample_diameters(rng, &diameters, &cumulative, n)?;
        let times = if compute_time { self.sample_times(rng, time_start, time_end, n)? } else { Vec::new() };
        Ok((sampled, times))
    }
}

fn root(result: BrentqResult, what: &str) -> Result<f64, String> {
    match result {
        BrentqResult::Converged(x) => Ok(x),
        BrentqResult::NotConverged(_) => Err(format!("The root finding algorithm did not converge for the {what}")),
        BrentqResult::SignError => Err(format!("No root lies in the search bracket for the {what}")),
    }
}

/// numpy's linspace: `num` evenly spaced values from `start` to `stop`, the last exactly `stop`.
fn linspace(start: f64, stop: f64, num: usize) -> Vec<f64> {
    let step = (stop - start) / (num - 1) as f64;
    let mut v: Vec<f64> = (0..num).map(|i| start + i as f64 * step).collect();
    v[num - 1] = stop;
    v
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
                (neukum_csfd_1gy(coef, (lo, hi), d1) / neukum_csfd_1gy(coef, (lo, hi), d0)).log10() / (d1 / d0).log10()
            };
            let h = 1e-6;
            assert!((slope(lo * (1.0 - 2.0 * h), lo * (1.0 - h)) - slope(lo * (1.0 + h), lo * (1.0 + 2.0 * h))).abs() < 1e-4);
            assert!((slope(hi * (1.0 + h), hi * (1.0 + 2.0 * h)) - (slope(hi * (1.0 - 2.0 * h), hi * (1.0 - h)) - 5.0)).abs() < 1e-4);
            let edge = neukum_csfd_1gy(coef, (lo, hi), lo);
            assert!((neukum_csfd_1gy(coef, (lo, hi), lo * (1.0 - 1e-12)) / edge - 1.0).abs() < 1e-9);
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
        assert_eq!(ProductionModel::kuiper_belt("CHARON", false).unwrap().generator_type(), "projectile");
    }

    #[test]
    fn sample_draws_the_expected_number() {
        let m = ProductionModel::power_law(1e-2, -2.0, false).unwrap();
        // Expected number larger than 10 m on 1e6 m² over 2 My: 1e-2 * 10^-2 * 2 * 1e6 = 200
        let mut rng = new_rng(Some(4), 0);
        let total: usize = (0..200).map(|_| m.sample(&mut rng, 2.0, 0.0, (10.0, 1000.0), 1e6, true).unwrap().0.len()).sum();
        let mean = total as f64 / 200.0;
        assert!((mean - 200.0).abs() < 3.0, "{mean}");
        let (d, t) = m.sample(&mut rng, 2.0, 0.0, (10.0, 1000.0), 1e6, true).unwrap();
        assert_eq!(d.len(), t.len());
        assert!(t.windows(2).all(|w| w[0] >= w[1]));
    }
}
