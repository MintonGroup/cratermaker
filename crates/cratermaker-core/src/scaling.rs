//! Crater scaling relationships between projectiles and transient craters.

use crate::rng::{normal, random, truncated_normal};
use crate::rootfind::{BRENTQ_MAXITER, BRENTQ_RTOL, BRENTQ_XTOL, BrentqResult, brentq};
use crate::target::TransitionScaleType;
use crate::{CratermakerError, Result};
use rand::Rng;
use std::f64::consts::PI;

/// Nominal lunar simple-to-complex transition diameter (m) for silicate crust (Pike 1980; Schenk et al. 2021).
pub const LUNAR_TRANSITION_DIAMETER: f64 = 14.4e3;

/// Nominal lunar simple-to-complex transition diameter (m) for icy crust (Schenk et al. 2004, 2021).
pub const LUNAR_ICE_TRANSITION_DIAMETER: f64 = 7.0e3;

/// Nominal lunar multiring basin onset diameter (m), corresponding to ~34.72x [`LUNAR_TRANSITION_DIAMETER`].
pub const LUNAR_MULTIRING_TRANSITION: f64 = 500.0e3;

/// Ratio of nominal multiring basin onset diameter to simple-to-complex transition diameter (`500 / 14.4`).
pub const MULTIRING_TRANSITION_RATIO: f64 = LUNAR_MULTIRING_TRANSITION / LUNAR_TRANSITION_DIAMETER;

/// Canonical Holsapple (1993) / Richardson (2009) / Kraus et al. (2011) material scaling parameters:
/// `(name, k1, mu, ybar_pa, density_kg_m3)`.
///
/// For `"Ice"`, `k1 = 1.17` and `mu = 0.381` convert Kraus et al. (2011, Eqs. 21-24, `C_D = 2.5`,
/// `beta = 0.16`) into the Richardson (2009) `(pi_2, pi_V)` convention (`K_1 = (pi/24) * 2.5^3 * 3.22^-0.48`),
/// paired with `ybar = 1.0e6` Pa cold water-ice effective strength (Holsapple 1993).
pub const MATERIAL_CATALOGUE: [(&str, f64, f64, f64, f64); 7] = [
    ("Water", 2.30, 0.55, 0.0, 1000.0),
    ("Sand", 0.24, 0.41, 0.0, 1750.0),
    ("Wet Soil", 0.20, 0.55, 1.14e6, 2000.0),
    ("Dry Soil", 0.24, 0.41, 0.18e6, 1500.0),
    ("Soft Rock", 0.20, 0.55, 7.60e6, 2250.0),
    ("Hard Rock", 0.20, 0.55, 18.0e6, 2500.0),
    ("Ice", 1.17, 0.381, 1.0e6, 920.0),
];

/// Look up canonical material scaling parameters `(k1, mu, ybar, density)` by case-insensitive name.
pub fn lookup_material_params(name: &str) -> Option<(&'static str, f64, f64, f64, f64)> {
    MATERIAL_CATALOGUE
        .iter()
        .copied()
        .find(|(n, _, _, _, _)| n.eq_ignore_ascii_case(name))
}

/// The target, projectile, and material properties that set the size of a transient crater (Holsapple 1993).
#[derive(Clone, Copy, Debug)]
pub struct TransientScaling {
    /// Material scaling coefficient K1.
    pub k1: f64,
    /// Material scaling exponent mu.
    pub mu: f64,
    /// Target strength (Pa).
    pub ybar: f64,
    /// Target density (kg/m³).
    pub target_density: f64,
    /// Projectile density (kg/m³).
    pub projectile_density: f64,
    /// Target surface gravity (m/s²).
    pub gravity: f64,
    /// Vertical component of the impact velocity (m/s).
    pub vertical_velocity: f64,
}

/// Computes the transient crater diameter made by a projectile, using the Holsapple (1993) scaling law that combines the
/// gravity and strength regimes. The transient crater is never smaller than the projectile.
///
/// # Arguments
///
/// * `projectile_diameter` - The projectile diameter (m).
/// * `s` - The scaling properties.
///
/// # Returns
///
/// The transient crater diameter (m).
pub fn projectile_to_transient(projectile_diameter: f64, s: &TransientScaling) -> f64 {
    let projectile_radius = projectile_diameter / 2.0;
    let projectile_mass = (4.0 / 3.0) * PI * projectile_radius.powi(3) * s.projectile_density;
    let c1 = 1.0 + 0.5 * s.mu;
    let c2 = (-3.0 * s.mu) / (2.0 + s.mu);

    // Dimensionless quantities
    let vv2 = s.vertical_velocity.powi(2);
    let pitwo = (s.gravity * projectile_radius) / vv2;
    let pithree = s.ybar / (s.target_density * vv2);
    let pifour = s.target_density / s.projectile_density;
    let pivol = s.k1 * ((pitwo * pifour.powf(-1.0 / 3.0)) + pithree.powf(c1)).powf(c2);

    // Transient crater volume and diameter (depth = 1/3 diameter)
    let cvol = pivol * (projectile_mass / s.target_density);
    let transient_diameter = 2.0 * (3.0 * cvol / PI).powf(1.0 / 3.0);
    transient_diameter.max(projectile_diameter)
}

/// Precomputed projectile-diameter-independent constants for fast evaluation and inversion of
/// [`projectile_to_transient`].
struct PreparedTransientScaling {
    a: f64,
    b: f64,
    p: f64,
    s_fac: f64,
    ln_s: f64,
    ln_a: f64,
    ln_b: f64,
    inv_1_plus_p: f64,
}

impl PreparedTransientScaling {
    #[inline]
    fn new(s: &TransientScaling) -> Option<Self> {
        let vv2 = s.vertical_velocity * s.vertical_velocity;
        let pifour = s.target_density / s.projectile_density;
        if !(vv2 > 0.0
            && vv2.is_finite()
            && pifour > 0.0
            && pifour.is_finite()
            && s.k1 > 0.0
            && s.k1.is_finite()
            && s.mu >= 0.0
            && s.mu.is_finite()
            && s.gravity >= 0.0
            && s.gravity.is_finite()
            && s.ybar >= 0.0
            && s.ybar.is_finite()
            && s.target_density > 0.0
            && s.target_density.is_finite())
        {
            return None;
        }
        let c1 = 1.0 + 0.5 * s.mu;
        let p = -s.mu / (2.0 + s.mu);
        let a = (0.5 * s.gravity / vv2) / pifour.cbrt();
        let pithree = s.ybar / (s.target_density * vv2);
        let b = if pithree > 0.0 { pithree.powf(c1) } else { 0.0 };
        if !(a > 0.0 || b > 0.0) || !a.is_finite() || !b.is_finite() {
            return None;
        }
        let s_fac = 2.0 * (0.5 * s.k1 / pifour).cbrt();
        if !(s_fac > 0.0 && s_fac.is_finite()) {
            return None;
        }
        Some(Self {
            a,
            b,
            p,
            s_fac,
            ln_s: s_fac.ln(),
            ln_a: if a > 0.0 { a.ln() } else { f64::NEG_INFINITY },
            ln_b: if b > 0.0 { b.ln() } else { f64::NEG_INFINITY },
            inv_1_plus_p: 1.0 / (1.0 + p),
        })
    }

    #[inline]
    fn eval_raw(&self, d: f64) -> f64 {
        self.s_fac * d * (self.a * d + self.b).powf(self.p)
    }

    #[inline]
    fn eval(&self, d: f64) -> f64 {
        self.eval_raw(d).max(d)
    }

    fn invert(&self, transient_diameter: f64, fallback_s: &TransientScaling) -> Result<f64> {
        let lo_bound = 1e-5 * transient_diameter;
        let hi_bound = 1.2 * transient_diameter;
        let f_lo = self.eval(lo_bound) - transient_diameter;
        let f_hi = self.eval(hi_bound) - transient_diameter;
        if !f_lo.is_finite() || !f_hi.is_finite() {
            return transient_to_projectile_brentq(transient_diameter, fallback_s);
        }
        if f_lo == 0.0 {
            return Ok(lo_bound);
        }
        if f_hi == 0.0 {
            return Ok(hi_bound);
        }
        if (f_lo > 0.0) == (f_hi > 0.0) {
            return Err(CratermakerError::InvalidInput(format!(
                "no projectile between {:e} and {:e} m makes a transient crater of diameter {transient_diameter:e} m",
                lo_bound, hi_bound
            )));
        }
        // If raw(D_tr) <= D_tr, the `.max(d)` floor dominates at `d = D_tr` and `d = D_tr` is the exact unique root.
        if self.eval_raw(transient_diameter) <= transient_diameter {
            return Ok(transient_diameter);
        }

        // Smooth root `raw(d) = D_tr` strictly inside `(lo_bound, transient_diameter)`.
        let ln_dt = transient_diameter.ln();
        let mut u_lo = lo_bound.ln();
        let mut u_hi = transient_diameter.ln();
        let u_grav = if self.a > 0.0 {
            (ln_dt - self.ln_s - self.p * self.ln_a) * self.inv_1_plus_p
        } else {
            f64::NEG_INFINITY
        };
        let u_str = if self.b > 0.0 {
            ln_dt - self.ln_s - self.p * self.ln_b
        } else {
            f64::NEG_INFINITY
        };
        let mut u = u_grav.max(u_str).clamp(u_lo, u_hi);

        for _ in 0..8 {
            let d = u.exp();
            let adb = self.a * d + self.b;
            let h = self.ln_s + u + self.p * adb.ln() - ln_dt;
            if h == 0.0 {
                return Ok(d);
            }
            if h < 0.0 {
                u_lo = u;
            } else {
                u_hi = u;
            }
            let dh = 1.0 + self.p * self.a * d / adb;
            let du = h / dh;
            let u_cand = u - du;
            let tol_u = BRENTQ_RTOL + BRENTQ_XTOL / d.max(f64::MIN_POSITIVE);
            if du.abs() <= tol_u {
                return Ok(u_cand.clamp(u_lo, u_hi).exp());
            }
            if (u_hi - u_lo) <= tol_u {
                return Ok((0.5 * (u_lo + u_hi)).exp());
            }
            u = if u_cand > u_lo && u_cand < u_hi {
                u_cand
            } else {
                0.5 * (u_lo + u_hi)
            };
        }
        transient_to_projectile_brentq(transient_diameter, fallback_s)
    }
}

fn transient_to_projectile_brentq(transient_diameter: f64, s: &TransientScaling) -> Result<f64> {
    let f = |d: f64| Ok(projectile_to_transient(d, s) - transient_diameter);
    match brentq(
        f,
        1e-5 * transient_diameter,
        1.2 * transient_diameter,
        BRENTQ_XTOL,
        BRENTQ_RTOL,
        BRENTQ_MAXITER,
    )? {
        BrentqResult::Converged(d) => Ok(d),
        BrentqResult::NotConverged(d) => Err(CratermakerError::ConvergenceFailure(format!(
            "transient_to_projectile failed to converge within {BRENTQ_MAXITER} iterations for transient_diameter={transient_diameter:e} m (last estimate {d:e} m)"
        ))),
        BrentqResult::SignError => Err(CratermakerError::InvalidInput(format!(
            "no projectile between {:e} and {:e} m makes a transient crater of diameter {transient_diameter:e} m",
            1e-5 * transient_diameter,
            1.2 * transient_diameter
        ))),
    }
}

/// Computes the diameter of the projectile that makes a transient crater of the given diameter, by inverting
/// [`projectile_to_transient`] over projectile diameters from 1e-5 to 1.2 times the crater diameter using
/// safeguarded log-space Newton-Raphson (falling back to Brent's method for degenerate inputs).
///
/// # Arguments
///
/// * `transient_diameter` - The transient crater diameter (m).
/// * `s` - The scaling properties.
///
/// # Returns
///
/// The projectile diameter (m), or an error if the crater cannot be made by a projectile in the search range.
pub fn transient_to_projectile(transient_diameter: f64, s: &TransientScaling) -> Result<f64> {
    if !(transient_diameter > 0.0 && transient_diameter.is_finite()) {
        return Err(CratermakerError::InvalidInput(format!(
            "transient_diameter must be positive and finite, got {transient_diameter}"
        )));
    }
    if let Some(prep) = PreparedTransientScaling::new(s) {
        prep.invert(transient_diameter, s)
    } else {
        transient_to_projectile_brentq(transient_diameter, s)
    }
}

/// The morphology type of a crater.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MorphologyType {
    /// Bowl-shaped simple crater.
    Simple,
    /// Transitional (immature complex) crater.
    Transitional,
    /// Mature complex crater or peak-ring basin.
    Complex,
    /// Multiring impact basin.
    Multiring,
}

impl MorphologyType {
    /// The name of the type.
    pub fn as_str(self) -> &'static str {
        match self {
            MorphologyType::Simple => "simple",
            MorphologyType::Transitional => "transitional",
            MorphologyType::Complex => "complex",
            MorphologyType::Multiring => "multiring",
        }
    }

    /// The type of the given name.
    pub fn parse(name: &str) -> Result<Self> {
        match name {
            "simple" => Ok(MorphologyType::Simple),
            "transitional" => Ok(MorphologyType::Transitional),
            "complex" => Ok(MorphologyType::Complex),
            "multiring" => Ok(MorphologyType::Multiring),
            _ => Err(CratermakerError::InvalidInput(format!(
                "unknown morphology type {name:?}"
            ))),
        }
    }
}

/// The width in ln D of the logistic step from simple to transitional (immature complex) craters, which sets in at the
/// transition diameter (see [`FinalScaling::morphology_type`]).
pub const SIMPLE_TRANSITION_WIDTH: f64 = 0.12;
/// Complex (central peak) craters set in at this multiple of the transition diameter.
pub const COMPLEX_TRANSITION_RATIO: f64 = 1.8;
/// The width in ln D of the logistic step from transitional to complex craters.
pub const COMPLEX_TRANSITION_WIDTH: f64 = 0.13;

/// The relationship between transient and final craters, and its scatter from crater to crater.
///
/// A simple crater is `1 / simple_enlargement` times as wide as its transient crater, and a complex crater is wider than
/// the simple crater of the same transient crater by `complex_enlargement (D / D_transition)^final_exp` (the form of
/// Holsapple 1993, eq. 28). Each crater draws its own factors ([`FinalScaling::draw`]): the enlargement of simple craters
/// and the exponent from normal distributions truncated at one standard deviation, and the transition diameter from a
/// lognormal distribution about the nominal one.
#[derive(Clone, Copy, Debug)]
pub struct FinalScaling {
    /// The nominal diameter of the transition from simple to complex craters (m).
    pub transition_nominal: f64,
    /// The standard deviation of log10 of the transition diameter.
    pub transition_log10_sigma: f64,
    /// The ratio of the transient to the final diameter of simple craters.
    pub simple_enlargement: f64,
    /// The standard deviation of `simple_enlargement`.
    pub simple_enlargement_sigma: f64,
    /// The enlargement of complex craters at the transition diameter.
    pub complex_enlargement: f64,
    /// The exponent of the enlargement of complex craters.
    pub final_exp: f64,
    /// The standard deviation of `final_exp`.
    pub final_exp_sigma: f64,
    /// Craters at least this wide are multiring basins, if set (m).
    pub multiring_transition: Option<f64>,
}

/// The scaling factors of one crater, drawn by [`FinalScaling::draw`] or nominal ([`FinalScaling::nominal`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ScalingFactors {
    /// The diameter of the transition from simple to complex craters (m).
    pub transition_diameter: f64,
    /// The ratio of the final to the transient diameter of simple craters.
    pub simple_enlargement_factor: f64,
    /// The enlargement of complex craters at the transition diameter.
    pub complex_enlargement_factor: f64,
    /// The exponent of the enlargement of complex craters.
    pub final_exp: f64,
}

/// Nominal simple-to-complex transition diameter (m) as a function of surface gravity (m/s²)
/// and crustal regime (Schenk et al. 2021).
pub fn transition_diameter_from_gravity(
    gravity: f64,
    transition_scale_type: TransitionScaleType,
) -> Result<f64> {
    if !(gravity > 0.0 && gravity.is_finite()) {
        return Err(CratermakerError::InvalidInput(format!(
            "gravity must be positive and finite, got {gravity}"
        )));
    }
    let (a, b) = match transition_scale_type {
        TransitionScaleType::Ice => (-0.706_698_561_723_086_4, 3.522_686_336_318_02),
        TransitionScaleType::Silicate => (-0.548_457_569_457_569_7, 4.273_339),
    };
    Ok(10.0_f64.powf(a * gravity.log10() + b))
}

impl FinalScaling {
    /// Construct the default Cratermaker Monte Carlo final-crater scaling model from target gravity (m/s²)
    /// and crustal transition regime (Schenk et al. 2021; Melosh 1989; Holsapple 1993; Croft 1985).
    pub fn montecarlo(
        gravity: f64,
        transition_scale_type: TransitionScaleType,
        multiring_transition: Option<f64>,
    ) -> Result<Self> {
        let transition_nominal = transition_diameter_from_gravity(gravity, transition_scale_type)?;
        let sigma = match transition_scale_type {
            TransitionScaleType::Ice => 0.103_378_900_915_265_12,
            TransitionScaleType::Silicate => 0.069_989_882_289_072_5,
        };
        let multiring =
            multiring_transition.unwrap_or(MULTIRING_TRANSITION_RATIO * transition_nominal);
        Ok(Self {
            transition_nominal,
            transition_log10_sigma: sigma,
            simple_enlargement: 0.84,
            simple_enlargement_sigma: 0.04,
            complex_enlargement: 1.10,
            final_exp: 0.19,
            final_exp_sigma: 0.0001,
            multiring_transition: Some(multiring),
        })
    }

    /// Construct the deterministic CTEM final-crater scaling model from target gravity (m/s²)
    /// and crustal transition regime (Richardson 2009; Pike 1980; Croft 1985; Schenk et al. 2004).
    pub fn ctem(
        gravity: f64,
        transition_scale_type: TransitionScaleType,
        multiring_transition: Option<f64>,
    ) -> Result<Self> {
        if !(gravity > 0.0 && gravity.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "gravity must be positive and finite, got {gravity}"
            )));
        }
        let (final_exp, simple_complex_fac, simple_complex_exp) = match transition_scale_type {
            TransitionScaleType::Ice => (0.155, 3081.39, -1.22486),
            TransitionScaleType::Silicate => (1.0 / 0.885 - 1.0, 23_671.5, -1.0303),
        };
        let transition_nominal = simple_complex_fac * gravity.powf(simple_complex_exp);
        Ok(Self {
            transition_nominal,
            transition_log10_sigma: 0.0,
            simple_enlargement: 0.84,
            simple_enlargement_sigma: 0.0,
            complex_enlargement: 1.02,
            final_exp,
            final_exp_sigma: 0.0,
            multiring_transition,
        })
    }

    /// Convert a slice of final crater diameters (m) to nominal projectile diameters (m) without advancing an RNG.
    pub fn nominal_final_to_projectile(
        &self,
        final_diameters: &[f64],
        ts: &TransientScaling,
    ) -> Result<Vec<f64>> {
        let nom = self.nominal();
        let prep = PreparedTransientScaling::new(ts);
        let mut out = Vec::with_capacity(final_diameters.len());
        for &d_f in final_diameters {
            if !(d_f > 0.0 && d_f.is_finite()) {
                return Err(CratermakerError::InvalidInput(format!(
                    "final_diameter must be positive and finite, got {d_f}"
                )));
            }
            let mtype = if d_f < nom.transition_diameter {
                MorphologyType::Simple
            } else {
                MorphologyType::Complex
            };
            let dt = nom.final_to_transient(d_f, mtype);
            let dp = match &prep {
                Some(p) => p.invert(dt, ts)?,
                None => transient_to_projectile_brentq(dt, ts)?,
            };
            out.push(dp);
        }
        Ok(out)
    }

    /// Deterministic nominal morphology type of a crater of final diameter `diameter` (m) without touching an RNG.
    #[inline]
    pub fn morphology_type_nominal(&self, diameter: f64) -> MorphologyType {
        if self.multiring_transition.is_some_and(|d| diameter >= d) {
            return MorphologyType::Multiring;
        }
        let x = (diameter / self.transition_nominal).ln();
        if x < 0.0 {
            MorphologyType::Simple
        } else if x < COMPLEX_TRANSITION_RATIO.ln() {
            MorphologyType::Transitional
        } else {
            MorphologyType::Complex
        }
    }

    /// Deterministic nominal `(final_diameter, morphology_type)` from `transient_diameter` (m) without touching an RNG.
    #[inline]
    pub fn transient_to_final_nominal(
        &self,
        factors: &ScalingFactors,
        transient_diameter: f64,
    ) -> (f64, MorphologyType) {
        let simple = transient_diameter * factors.simple_enlargement_factor;
        let complex = factors.complex_transient_to_final(transient_diameter);
        let simple_type = self.morphology_type_nominal(simple);
        let complex_type = self.morphology_type_nominal(complex);
        if simple_type == complex_type {
            let d = if simple_type == MorphologyType::Simple {
                simple
            } else {
                complex
            };
            return (d, simple_type);
        }
        if simple_type == MorphologyType::Simple || complex_type == MorphologyType::Simple {
            let denom = (simple - complex).abs();
            let is_simple =
                denom == 0.0 || 0.5 < (complex - factors.transition_diameter).abs() / denom;
            return if is_simple {
                (simple, simple_type)
            } else {
                (complex, complex_type)
            };
        }
        (complex, complex_type)
    }

    /// Pure-math extreme diameter bound matching `Simulation._get_diameter_limit` (`monte_carlo = false`)
    /// without instantiating `Crater` objects or mutating scaling/projectile state:
    /// * Forward (`projectile_diameter = Some(pd)`): `limit_smallest` uses `(angle = 1 deg, v = 0.1 * mean_velocity)`;
    ///   `!limit_smallest` uses `(angle = 90 deg, v = 10.0 * mean_velocity)`; result clamped to `[min_crater_d, max_crater_d]`.
    /// * Inverse (`crater_diameter = Some(cd)`): `limit_smallest` uses `(angle = 90 deg, v = 10.0 * mean_velocity)` on
    ///   `cd.max(min_crater_d)`; `!limit_smallest` uses `(angle = 1 deg, v = 0.1 * mean_velocity)` on `cd.min(max_crater_d)`.
    #[allow(clippy::too_many_arguments)]
    pub fn diameter_limit(
        &self,
        limit_smallest: bool,
        crater_diameter: Option<f64>,
        projectile_diameter: Option<f64>,
        min_crater_d: f64,
        max_crater_d: f64,
        k1: f64,
        mu: f64,
        ybar: f64,
        target_density: f64,
        projectile_density: f64,
        gravity: f64,
        mean_velocity: f64,
    ) -> Result<f64> {
        if crater_diameter.is_some() == projectile_diameter.is_some() {
            return Err(CratermakerError::InvalidInput(
                "Must provide exactly one of either crater_diameter or projectile_diameter".into(),
            ));
        }
        if !(mean_velocity > 0.0 && mean_velocity.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "mean_velocity must be positive and finite, got {mean_velocity}"
            )));
        }
        let factors = self.nominal();
        if let Some(pd) = projectile_diameter {
            if !(pd > 0.0 && pd.is_finite()) {
                return Err(CratermakerError::InvalidInput(format!(
                    "projectile_diameter must be positive and finite, got {pd}"
                )));
            }
            let (angle_deg, vel) = if limit_smallest {
                (1.0_f64, 0.1 * mean_velocity)
            } else {
                (90.0_f64, 10.0 * mean_velocity)
            };
            let ts = TransientScaling {
                k1,
                mu,
                ybar,
                target_density,
                projectile_density,
                gravity,
                vertical_velocity: vel * angle_deg.to_radians().sin(),
            };
            let td = projectile_to_transient(pd, &ts);
            let (fd, _) = self.transient_to_final_nominal(&factors, td);
            return Ok(fd.clamp(min_crater_d, max_crater_d));
        }

        let raw_cd = crater_diameter.unwrap();
        let (angle_deg, vel, cd) = if limit_smallest {
            (90.0_f64, 10.0 * mean_velocity, raw_cd.max(min_crater_d))
        } else {
            (1.0_f64, 0.1 * mean_velocity, raw_cd.min(max_crater_d))
        };
        if !(cd > 0.0 && cd.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "crater_diameter must be positive and finite, got {cd}"
            )));
        }
        let ts = TransientScaling {
            k1,
            mu,
            ybar,
            target_density,
            projectile_density,
            gravity,
            vertical_velocity: vel * angle_deg.to_radians().sin(),
        };
        let mt = self.morphology_type_nominal(cd);
        let td = factors.final_to_transient(cd, mt);
        transient_to_projectile(td, &ts)
    }

    /// The nominal factors.
    pub fn nominal(&self) -> ScalingFactors {
        ScalingFactors {
            transition_diameter: self.transition_nominal,
            simple_enlargement_factor: 1.0 / self.simple_enlargement,
            complex_enlargement_factor: self.complex_enlargement,
            final_exp: self.final_exp,
        }
    }

    /// The factors of a crater, drawn from their distributions (a factor whose standard deviation is 0 is nominal).
    pub fn draw<R: Rng + ?Sized>(&self, rng: &mut R) -> Result<ScalingFactors> {
        let bounded = |rng: &mut R, mean: f64, sigma: f64| {
            if sigma > 0.0 {
                truncated_normal(rng, mean, sigma, mean - sigma, mean + sigma)
            } else {
                Ok(mean)
            }
        };
        let simple_enlargement =
            bounded(rng, self.simple_enlargement, self.simple_enlargement_sigma)?;
        let final_exp = bounded(rng, self.final_exp, self.final_exp_sigma)?;
        let transition_diameter = if self.transition_log10_sigma > 0.0 {
            self.transition_nominal * 10f64.powf(normal(rng, 0.0, self.transition_log10_sigma))
        } else {
            self.transition_nominal
        };
        Ok(ScalingFactors {
            transition_diameter,
            simple_enlargement_factor: 1.0 / simple_enlargement,
            complex_enlargement_factor: self.complex_enlargement,
            final_exp,
        })
    }

    /// The morphology type of a crater of final diameter `diameter` (m).
    ///
    /// The types follow the staggered transitions of Pike (1980) and Schenk et al. (2021): simple craters give way to
    /// transitional (immature complex) craters at the nominal transition diameter, and those to (mature, central peak) complex
    /// craters at [`COMPLEX_TRANSITION_RATIO`] times it. With `monte_carlo`, each transition is a logistic step in ln D, with the
    /// widths fitted to the morphology types of the curated fresh lunar craters (50% not simple at 14.4 km, 50% complex at
    /// 25.8 km), and one uniform deviate picks the type; otherwise the steps are sharp. Craters at least as wide as the
    /// multiring transition are multiring basins.
    pub fn morphology_type<R: Rng + ?Sized>(
        &self,
        diameter: f64,
        rng: &mut R,
        monte_carlo: bool,
    ) -> MorphologyType {
        if self.multiring_transition.is_some_and(|d| diameter >= d) {
            return MorphologyType::Multiring;
        }
        let x = (diameter / self.transition_nominal).ln();
        let ln_ratio = COMPLEX_TRANSITION_RATIO.ln();
        if monte_carlo {
            let p_not_simple = 1.0 / (1.0 + (-x / SIMPLE_TRANSITION_WIDTH).exp());
            let p_complex = (1.0 / (1.0 + (-(x - ln_ratio) / COMPLEX_TRANSITION_WIDTH).exp()))
                .min(p_not_simple);
            let u = random(rng);
            if u < p_complex {
                MorphologyType::Complex
            } else if u < p_not_simple {
                MorphologyType::Transitional
            } else {
                MorphologyType::Simple
            }
        } else if x < 0.0 {
            MorphologyType::Simple
        } else if x < ln_ratio {
            MorphologyType::Transitional
        } else {
            MorphologyType::Complex
        }
    }

    /// The final diameter and morphology type of a crater with the given transient diameter (m).
    ///
    /// A transient crater near the transition could become a simple crater (`simple_enlargement_factor` times as wide) or a
    /// complex one (wider still); each candidate gets its own morphology type. If they agree, that type and its diameter are
    /// the crater's. If one is simple, the simple candidate is chosen with a probability that grows as the complex candidate
    /// nears the transition diameter (1/2 of the way without `monte_carlo`). Otherwise the crater takes the complex diameter and
    /// either candidate's type at random (the type of the complex candidate without `monte_carlo`).
    pub fn transient_to_final<R: Rng + ?Sized>(
        &self,
        factors: &ScalingFactors,
        transient_diameter: f64,
        rng: &mut R,
        monte_carlo: bool,
    ) -> (f64, MorphologyType) {
        let simple = transient_diameter * factors.simple_enlargement_factor;
        let complex = factors.complex_transient_to_final(transient_diameter);
        let simple_type = self.morphology_type(simple, rng, monte_carlo);
        let complex_type = self.morphology_type(complex, rng, monte_carlo);
        if simple_type == complex_type {
            let d = if simple_type == MorphologyType::Simple {
                simple
            } else {
                complex
            };
            return (d, simple_type);
        }
        if simple_type == MorphologyType::Simple || complex_type == MorphologyType::Simple {
            let p = if monte_carlo { random(rng) } else { 0.5 };
            let denom = (simple - complex).abs();
            let is_simple =
                denom == 0.0 || p < (complex - factors.transition_diameter).abs() / denom;
            return if is_simple {
                (simple, simple_type)
            } else {
                (complex, complex_type)
            };
        }
        let t = if monte_carlo && random(rng) < 0.5 {
            simple_type
        } else {
            complex_type
        };
        (complex, t)
    }
}

impl ScalingFactors {
    /// The transient diameter of a crater of the given final diameter (m) and type.
    pub fn final_to_transient(&self, diameter: f64, morphology_type: MorphologyType) -> f64 {
        match morphology_type {
            MorphologyType::Simple => diameter / self.simple_enlargement_factor,
            _ => {
                diameter / (self.simple_enlargement_factor * self.complex_enlargement_factor)
                    * (diameter / self.transition_diameter).powf(-self.final_exp)
            }
        }
    }

    /// The final diameter of the complex crater of the given transient diameter (m): the inverse of
    /// [`ScalingFactors::final_to_transient`] for complex craters.
    pub fn complex_transient_to_final(&self, transient_diameter: f64) -> f64 {
        (transient_diameter
            * self.simple_enlargement_factor
            * self.complex_enlargement_factor
            * self.transition_diameter.powf(-self.final_exp))
        .powf(1.0 / (1.0 - self.final_exp))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn moon() -> TransientScaling {
        TransientScaling {
            k1: 0.20,
            mu: 0.55,
            ybar: 7.6e6,
            target_density: 2250.0,
            projectile_density: 2500.0,
            gravity: 1.62,
            vertical_velocity: 15e3,
        }
    }

    fn lunar_final_scaling() -> FinalScaling {
        FinalScaling {
            transition_nominal: 14.4e3,
            transition_log10_sigma: 0.07,
            simple_enlargement: 0.84,
            simple_enlargement_sigma: 0.04,
            complex_enlargement: 1.10,
            final_exp: 0.19,
            final_exp_sigma: 1e-4,
            multiring_transition: Some(500e3),
        }
    }

    #[test]
    fn complex_final_diameter_inverts_the_transient_diameter() {
        let f = lunar_final_scaling().nominal();
        for &d in &[20e3, 80e3, 300e3] {
            let td = f.final_to_transient(d, MorphologyType::Complex);
            let back = f.complex_transient_to_final(td);
            assert!((back - d).abs() <= 1e-12 * d, "d={d} back={back}");
        }
    }

    #[test]
    fn drawn_factors_stay_within_their_bounds() {
        let fs = lunar_final_scaling();
        let mut rng = crate::rng::new_rng(Some(5), 0);
        for _ in 0..1000 {
            let f = fs.draw(&mut rng).unwrap();
            let s = 1.0 / f.simple_enlargement_factor;
            assert!((0.80..=0.88).contains(&s), "simple enlargement {s}");
            assert!((f.final_exp - 0.19).abs() <= 1e-4 * (1.0 + 1e-9));
        }
    }

    #[test]
    fn nominal_morphology_types_step_at_the_transitions() {
        let fs = lunar_final_scaling();
        let mut rng = crate::rng::new_rng(Some(1), 0);
        let t = |d: f64, rng: &mut crate::rng::SimRng| fs.morphology_type(d, rng, false);
        assert_eq!(t(10e3, &mut rng), MorphologyType::Simple);
        assert_eq!(t(20e3, &mut rng), MorphologyType::Transitional);
        assert_eq!(t(30e3, &mut rng), MorphologyType::Complex);
        assert_eq!(t(600e3, &mut rng), MorphologyType::Multiring);
    }

    #[test]
    fn inverse_recovers_projectile() {
        let s = moon();
        for &pd in &[1e-2, 1.0, 30.0, 1e3, 3e4, 5e5] {
            let td = projectile_to_transient(pd, &s);
            let back = transient_to_projectile(td, &s).unwrap();
            let brent = transient_to_projectile_brentq(td, &s).unwrap();
            assert!(
                (back - pd).abs() <= 1e-12 * pd,
                "pd={pd} td={td} back={back}"
            );
            assert!(
                (back - brent).abs() <= 1e-12 * brent,
                "pd={pd} back={back} brent={brent}"
            );
        }

        // Verify all materials (including strengthless Water/Sand and high-strength Hard Rock/Ice)
        // and the ultra-slow clamped `td == pd` regime.
        for &(_, k1, mu, ybar, rho_t) in &MATERIAL_CATALOGUE {
            for &vv in &[0.5, 500.0, 20_000.0] {
                let ts = TransientScaling {
                    k1,
                    mu,
                    ybar,
                    target_density: rho_t,
                    projectile_density: 2500.0,
                    gravity: 1.62,
                    vertical_velocity: vv,
                };
                for &pd in &[0.1, 50.0, 1e4] {
                    let td = projectile_to_transient(pd, &ts);
                    let back = transient_to_projectile(td, &ts).unwrap();
                    let td_check = projectile_to_transient(back, &ts);
                    assert!(
                        (td_check - td).abs() <= 1e-11 * td,
                        "td={td} td_check={td_check} vv={vv} ybar={ybar}"
                    );
                }
            }
        }
    }
}
