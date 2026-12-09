//! The impacts of a crater population: the projectile's velocity, angle and direction, the crater's scaling factors, the
//! sizes of the projectile and of the transient and final craters, and the crater's morphology type.

use crate::rng::{random, standard_normal, uniform};
use crate::scaling::{
    FinalScaling, MorphologyType, ScalingFactors, TransientScaling, projectile_to_transient,
    transient_to_projectile,
};
use crate::{CratermakerError, Result};
use rand::Rng;
use std::f64::consts::PI;

/// Default bulk density (kg/m³) of asteroidal impactors.
pub const DEFAULT_ASTEROID_DENSITY: f64 = 2250.0;

/// Default bulk density (kg/m³) of cometary and Kuiper Belt impactors.
pub const DEFAULT_COMET_DENSITY: f64 = 500.0;

/// Default bulk density (kg/m³) of generic user-configured impactors.
pub const DEFAULT_GENERIC_DENSITY: f64 = 1000.0;

/// Default mean impact velocity (m/s) for generic Monte Carlo impactors.
pub const DEFAULT_GENERIC_VELOCITY: f64 = 20_000.0;

/// Default deterministic impact angle from horizontal (degrees) when `monte_carlo = false`.
pub const DEFAULT_NOMINAL_ANGLE: f64 = 45.0;

/// Default deterministic impact azimuth clockwise from north (degrees) when `monte_carlo = false`.
pub const DEFAULT_NOMINAL_DIRECTION: f64 = 0.0;

/// Mean asteroidal impact speeds (m/s) for inner solar system bodies and the main asteroid belt
/// (Minton & Malhotra 2010; Yue et al. 2013; Marchi et al. 2012, 2016; O'Brien et al. 2014).
pub const ASTEROID_VELOCITIES: [(&str, f64); 10] = [
    ("Mercury", 40_500.0),
    ("Venus", 25_900.0),
    ("Earth", 20_300.0),
    ("Moon", 17_400.0),
    ("Mars", 13_100.0),
    ("Phobos", 12_650.0),
    ("Deimos", 12_320.0),
    ("Ceres", 4_800.0),
    ("Vesta", 5_300.0),
    ("MBA", 5_300.0),
];

/// Mean cometary and Kuiper Belt impact speeds (m/s) across the solar system
/// (Zahnle et al. 2003; Greenstreet et al. 2019; Jeffers et al. 2001; Anslow et al. 2023).
pub const COMET_VELOCITIES: [(&str, f64); 60] = [
    ("Mercury", 42_500.0),
    ("Venus", 28_700.0),
    ("Earth", 24_000.0),
    ("Moon", 21_300.0),
    ("Mars", 17_000.0),
    ("Phobos", 16_600.0),
    ("Deimos", 16_400.0),
    ("Vesta", 10_500.0),
    ("Ceres", 8_800.0),
    ("Metis", 59_000.0),
    ("Amalthea", 50_000.0),
    ("Thebe", 45_000.0),
    ("Io", 32_000.0),
    ("Europa", 26_000.0),
    ("Ganymede", 20_000.0),
    ("Callisto", 15_000.0),
    ("Himalia", 6_100.0),
    ("Prometheus", 32_000.0),
    ("Pandora", 31_000.0),
    ("Epimetheus", 30_000.0),
    ("Janus", 30_000.0),
    ("Mimas", 27_000.0),
    ("Enceladus", 24_000.0),
    ("Tethys", 21_000.0),
    ("Telesto", 21_000.0),
    ("Calypso", 21_000.0),
    ("Dione", 19_000.0),
    ("Helene", 19_000.0),
    ("Rhea", 16_000.0),
    ("Titan", 10_500.0),
    ("Hyperion", 9_400.0),
    ("Iapetus", 6_100.0),
    ("Phoebe", 3_200.0),
    ("Cordelia", 20_000.0),
    ("Ophelia", 19_000.0),
    ("Bianca", 18_000.0),
    ("Cressida", 18_000.0),
    ("Desdemona", 18_000.0),
    ("Juliet", 18_000.0),
    ("Portia", 18_000.0),
    ("Rosalind", 17_000.0),
    ("Belinda", 16_000.0),
    ("Puck", 15_000.0),
    ("Miranda", 12_500.0),
    ("Ariel", 10_300.0),
    ("Umbriel", 8_700.0),
    ("Titania", 6_800.0),
    ("Oberon", 5_900.0),
    ("Naiad", 22_000.0),
    ("Thalassa", 22_000.0),
    ("Despina", 21_000.0),
    ("Galatea", 20_000.0),
    ("Larissa", 18_000.0),
    ("Proteus", 14_000.0),
    ("Triton", 8_200.0),
    ("Nereid", 2_800.0),
    ("Pluto", 1_900.0),
    ("Charon", 1_800.0),
    ("Arrokoth", 500.0),
    ("KBO", 1_800.0),
];

/// Look up the mean asteroidal impact speed (m/s) for `target` (case-insensitive).
pub fn lookup_asteroid_velocity(target: &str) -> Option<f64> {
    ASTEROID_VELOCITIES
        .iter()
        .copied()
        .find(|(name, _)| name.eq_ignore_ascii_case(target))
        .map(|(_, v)| v)
}

/// Look up the mean cometary/KBO impact speed (m/s) for `target` (case-insensitive).
pub fn lookup_comet_velocity(target: &str) -> Option<f64> {
    COMET_VELOCITIES
        .iter()
        .copied()
        .find(|(name, _)| name.eq_ignore_ascii_case(target))
        .map(|(_, v)| v)
}

/// A speed drawn from the Maxwell distribution of mean `mean` (the magnitude of a vector of three normal components).
pub fn maxwellian_speed<R: Rng + ?Sized>(rng: &mut R, mean: f64) -> f64 {
    if !(mean > 0.0 && mean.is_finite()) {
        return 0.0;
    }
    let sigma = mean / (8.0 / PI).sqrt();
    let (x, y, z) = (
        standard_normal(rng),
        standard_normal(rng),
        standard_normal(rng),
    );
    sigma * (x * x + y * y + z * z).sqrt()
}

/// An impact velocity (m/s) for projectiles of mean velocity `mean` on a body of escape velocity `escape`.
///
/// If the mean exceeds the escape velocity, the encounter velocity (Maxwellian, with the mean that gives `mean` on impact)
/// and the escape velocity add in quadrature, so no impact is slower than escape. Otherwise, when `escape > 0`, the speed
/// is Maxwellian truncated below `escape` (falling back to a uniform draw in `[0, escape)` if `escape` is vanishingly small
/// relative to `mean`).
pub fn impact_velocity<R: Rng + ?Sized>(rng: &mut R, mean: f64, escape: f64) -> f64 {
    if !(mean > 0.0 && mean.is_finite()) {
        return 0.0;
    }
    let esc = if escape.is_finite() && escape > 0.0 {
        escape
    } else {
        0.0
    };
    if esc == 0.0 {
        return maxwellian_speed(rng, mean);
    }
    if mean > esc {
        let encounter = (mean * mean - esc * esc).sqrt();
        maxwellian_speed(rng, encounter).hypot(esc)
    } else {
        for _ in 0..1024 {
            let v = maxwellian_speed(rng, mean);
            if v < esc {
                return v;
            }
        }
        uniform(rng, 0.0, esc)
    }
}

/// An impact angle from the horizontal (degrees), drawn from the distribution of Shoemaker (1962), whose density is
/// proportional to sin(2 angle).
pub fn impact_angle<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    random(rng).sqrt().asin().to_degrees()
}

/// An impact direction (degrees clockwise from north), uniform in [0, 360).
pub fn impact_direction<R: Rng + ?Sized>(rng: &mut R) -> f64 {
    uniform(rng, 0.0, 360.0)
}

/// A location uniform on the sphere, as (longitude, latitude) in degrees with longitude in [-180, 180).
pub fn random_location<R: Rng + ?Sized>(rng: &mut R) -> (f64, f64) {
    let theta = 2.0 * PI * random(rng);
    let phi = (2.0 * random(rng) - 1.0).acos();
    ((theta - PI).to_degrees(), (phi - PI / 2.0).to_degrees())
}

/// Draw `n` impact velocities (m/s) for mean velocity `mean` and optional body `escape` velocity (Maxwellian if `None`).
pub fn impact_velocities<R: Rng + ?Sized>(
    rng: &mut R,
    mean: f64,
    n: usize,
    escape: Option<f64>,
) -> Vec<f64> {
    match escape {
        Some(e) => (0..n).map(|_| impact_velocity(rng, mean, e)).collect(),
        None => (0..n).map(|_| maxwellian_speed(rng, mean)).collect(),
    }
}

/// Draw `n` impact angles from horizontal (degrees) from the Shoemaker (1962) $\sin(2\theta)$ distribution.
pub fn impact_angles<R: Rng + ?Sized>(rng: &mut R, n: usize) -> Vec<f64> {
    (0..n).map(|_| impact_angle(rng)).collect()
}

/// Draw `n` impact azimuths (degrees clockwise from north) uniformly in `[0, 360)`.
pub fn impact_directions<R: Rng + ?Sized>(rng: &mut R, n: usize) -> Vec<f64> {
    (0..n).map(|_| impact_direction(rng)).collect()
}

/// Draw `n` uniform locations on the sphere as `(longitudes_deg, latitudes_deg)`.
pub fn random_locations<R: Rng + ?Sized>(rng: &mut R, n: usize) -> (Vec<f64>, Vec<f64>) {
    (0..n).map(|_| random_location(rng)).unzip()
}

/// The quantity that sets the size of an impact.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum SizeKind {
    /// The final crater diameter.
    Final,
    /// The transient crater diameter.
    Transient,
    /// The projectile diameter.
    Projectile,
}

impl SizeKind {
    /// The kind of the given name: "diameter" (or "final_diameter"), "transient_diameter" or "projectile_diameter".
    pub fn parse(name: &str) -> Result<Self> {
        match name {
            "diameter" | "final_diameter" => Ok(SizeKind::Final),
            "transient_diameter" => Ok(SizeKind::Transient),
            "projectile_diameter" => Ok(SizeKind::Projectile),
            _ => Err(CratermakerError::InvalidInput(format!(
                "unknown size kind {name:?}"
            ))),
        }
    }
}

/// The projectiles, target and scaling relationships of a crater population.
#[derive(Clone, Copy, Debug)]
pub struct ImpactModel {
    /// Material scaling coefficient K1.
    pub k1: f64,
    /// Material scaling exponent mu.
    pub mu: f64,
    /// Target strength (Pa).
    pub ybar: f64,
    /// Target density (kg/m³).
    pub target_density: f64,
    /// Target surface gravity (m/s²).
    pub gravity: f64,
    /// Target escape velocity (m/s).
    pub escape_velocity: f64,
    /// Projectile density (kg/m³).
    pub projectile_density: f64,
    /// Mean projectile velocity (m/s).
    pub mean_velocity: f64,
    /// The relationship between transient and final craters.
    pub final_scaling: FinalScaling,
    /// Draw the projectile's velocity, angle and direction, the scaling factors and the morphology types. Otherwise they are
    /// nominal: the mean velocity, `nominal_angle`, `nominal_direction` and the nominal factors.
    pub monte_carlo: bool,
    /// The impact angle without `monte_carlo` (degrees).
    pub nominal_angle: f64,
    /// The impact direction without `monte_carlo` (degrees).
    pub nominal_direction: f64,
}

/// One impact.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Impact {
    /// The final crater diameter (m).
    pub diameter: f64,
    /// The transient crater diameter (m).
    pub transient_diameter: f64,
    /// The projectile diameter (m).
    pub projectile_diameter: f64,
    /// The projectile mass (kg).
    pub projectile_mass: f64,
    /// The impact velocity (m/s).
    pub velocity: f64,
    /// The impact angle from the horizontal (degrees).
    pub angle: f64,
    /// The impact direction (degrees clockwise from north).
    pub direction: f64,
    /// The morphology type of the crater.
    pub morphology_type: MorphologyType,
    /// The scaling factors of the crater.
    pub factors: ScalingFactors,
}

/// Values of an impact that are given rather than drawn.
#[derive(Clone, Copy, Debug, Default)]
pub struct Given {
    /// Explicit impact velocity (m/s), if fixed.
    pub velocity: Option<f64>,
    /// Explicit impact angle from horizontal (degrees), if fixed.
    pub angle: Option<f64>,
    /// Explicit impact azimuth clockwise from north (degrees), if fixed.
    pub direction: Option<f64>,
    /// Explicit morphology regime, if fixed.
    pub morphology_type: Option<MorphologyType>,
}

impl ImpactModel {
    fn transient_scaling(&self, vertical_velocity: f64) -> TransientScaling {
        TransientScaling {
            k1: self.k1,
            mu: self.mu,
            ybar: self.ybar,
            target_density: self.target_density,
            projectile_density: self.projectile_density,
            gravity: self.gravity,
            vertical_velocity,
        }
    }

    /// An impact of the given size (m): the projectile's velocity, angle and direction (unless given), then the crater's
    /// scaling factors, then the sizes and the morphology type (unless given) that follow.
    pub fn sample<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        kind: SizeKind,
        size: f64,
        given: &Given,
    ) -> Result<Impact> {
        if !(size > 0.0 && size.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "impact size must be positive and finite, not {size}"
            )));
        }
        if given.velocity.is_none() && !(self.mean_velocity > 0.0 && self.mean_velocity.is_finite())
        {
            return Err(CratermakerError::InvalidInput(format!(
                "mean_velocity must be positive and finite, not {}",
                self.mean_velocity
            )));
        }
        if !(self.escape_velocity >= 0.0 && self.escape_velocity.is_finite()) {
            return Err(CratermakerError::InvalidInput(format!(
                "escape_velocity must be non-negative and finite, not {}",
                self.escape_velocity
            )));
        }
        let mc = self.monte_carlo;
        let velocity = given.velocity.unwrap_or_else(|| {
            if mc {
                impact_velocity(rng, self.mean_velocity, self.escape_velocity)
            } else {
                self.mean_velocity
            }
        });
        let angle = given.angle.unwrap_or_else(|| {
            if mc {
                impact_angle(rng)
            } else {
                self.nominal_angle
            }
        });
        let direction = given.direction.unwrap_or_else(|| {
            if mc {
                impact_direction(rng)
            } else {
                self.nominal_direction
            }
        });
        let factors = if mc {
            self.final_scaling.draw(rng)?
        } else {
            self.final_scaling.nominal()
        };
        let ts = self.transient_scaling(velocity * angle.to_radians().sin());

        let (diameter, transient_diameter, projectile_diameter, morphology_type) = match kind {
            SizeKind::Final => {
                let t = given
                    .morphology_type
                    .unwrap_or_else(|| self.final_scaling.morphology_type(size, rng, mc));
                let td = factors.final_to_transient(size, t);
                (size, td, transient_to_projectile(td, &ts)?, t)
            }
            SizeKind::Transient => {
                let (d, t) = self
                    .final_scaling
                    .transient_to_final(&factors, size, rng, mc);
                (
                    d,
                    size,
                    transient_to_projectile(size, &ts)?,
                    given.morphology_type.unwrap_or(t),
                )
            }
            SizeKind::Projectile => {
                let td = projectile_to_transient(size, &ts);
                let (d, t) = self.final_scaling.transient_to_final(&factors, td, rng, mc);
                (d, td, size, given.morphology_type.unwrap_or(t))
            }
        };
        let projectile_mass =
            (4.0 / 3.0) * PI * (0.5 * projectile_diameter).powi(3) * self.projectile_density;
        Ok(Impact {
            diameter,
            transient_diameter,
            projectile_diameter,
            projectile_mass,
            velocity,
            angle,
            direction,
            morphology_type,
            factors,
        })
    }

    /// Impacts of the given sizes (m), one after the other from the same generator.
    pub fn sample_many<R: Rng + ?Sized>(
        &self,
        rng: &mut R,
        kind: SizeKind,
        sizes: &[f64],
    ) -> Result<Vec<Impact>> {
        let given = Given::default();
        sizes
            .iter()
            .map(|&s| self.sample(rng, kind, s, &given))
            .collect()
    }

    /// Pure-math extreme crater/projectile diameter limit matching `Simulation._get_diameter_limit`
    /// without touching an RNG or mutating state.
    pub fn diameter_limit(
        &self,
        limit_smallest: bool,
        crater_diameter: Option<f64>,
        projectile_diameter: Option<f64>,
        min_crater_d: f64,
        max_crater_d: f64,
    ) -> Result<f64> {
        self.final_scaling.diameter_limit(
            limit_smallest,
            crater_diameter,
            projectile_diameter,
            min_crater_d,
            max_crater_d,
            self.k1,
            self.mu,
            self.ybar,
            self.target_density,
            self.projectile_density,
            self.gravity,
            self.mean_velocity,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rng::new_rng;

    fn moon(monte_carlo: bool) -> ImpactModel {
        let entry = crate::target::lookup_target_entry("Moon").unwrap();
        ImpactModel {
            k1: 0.20,
            mu: 0.55,
            ybar: 7.6e6,
            target_density: 2250.0,
            gravity: crate::target::surface_gravity(entry.mass, entry.radius),
            escape_velocity: crate::target::escape_velocity(entry.mass, entry.radius),
            projectile_density: DEFAULT_ASTEROID_DENSITY,
            mean_velocity: lookup_asteroid_velocity("Moon").unwrap(),
            final_scaling: FinalScaling {
                transition_nominal: 14.4e3,
                transition_log10_sigma: 0.07,
                simple_enlargement: 0.84,
                simple_enlargement_sigma: 0.04,
                complex_enlargement: 1.10,
                final_exp: 0.19,
                final_exp_sigma: 1e-4,
                multiring_transition: Some(500e3),
            },
            monte_carlo,
            nominal_angle: 45.0,
            nominal_direction: 0.0,
        }
    }

    #[test]
    fn velocities_have_the_requested_mean_and_respect_escape() {
        let mut rng = new_rng(Some(3), 0);
        let n = 200_000;
        let fast: f64 = (0..n)
            .map(|_| impact_velocity(&mut rng, 20e3, 2.4e3))
            .sum::<f64>()
            / n as f64;
        assert!((fast / 20e3 - 1.0).abs() < 0.01, "mean {fast}");
        let slow: Vec<f64> = (0..10_000)
            .map(|_| impact_velocity(&mut rng, 2e3, 2.4e3))
            .collect();
        assert!(slow.iter().all(|&v| v < 2.4e3));
    }

    #[test]
    fn impact_angles_follow_shoemaker() {
        // The fraction steeper than 45 degrees is 1/2 for a density proportional to sin(2 angle)
        let mut rng = new_rng(Some(4), 0);
        let n = 100_000;
        let steep = (0..n).filter(|_| impact_angle(&mut rng) > 45.0).count() as f64 / n as f64;
        assert!((steep - 0.5).abs() < 0.01, "{steep}");
    }

    #[test]
    fn sizes_round_trip_between_kinds() {
        let model = moon(false);
        let mut rng = new_rng(Some(1), 0);
        let g = Given::default();
        for &d in &[100.0, 5e3, 40e3, 200e3] {
            let a = model.sample(&mut rng, SizeKind::Final, d, &g).unwrap();
            let b = model
                .sample(&mut rng, SizeKind::Projectile, a.projectile_diameter, &g)
                .unwrap();
            assert!((b.transient_diameter / a.transient_diameter - 1.0).abs() < 1e-9);
            if a.morphology_type == b.morphology_type {
                assert!(
                    (b.diameter / d - 1.0).abs() < 1e-9,
                    "d={d} back={}",
                    b.diameter
                );
            }
        }
    }

    #[test]
    fn monte_carlo_impacts_are_reproducible() {
        let model = moon(true);
        let sizes = [1e3, 10e3, 30e3, 100e3];
        let a = model
            .sample_many(&mut new_rng(Some(9), 0), SizeKind::Final, &sizes)
            .unwrap();
        let b = model
            .sample_many(&mut new_rng(Some(9), 0), SizeKind::Final, &sizes)
            .unwrap();
        assert_eq!(a, b);
    }

    #[test]
    fn diameter_limit_matches_deterministic_extreme_impacts() {
        let model = moon(false);
        let mut rng = new_rng(Some(1), 0);
        let d_small = model
            .diameter_limit(true, None, Some(100.0), 10.0, 3.4e6)
            .unwrap();
        let d_large = model
            .diameter_limit(false, None, Some(100.0), 10.0, 3.4e6)
            .unwrap();
        let exp_small = model
            .sample(
                &mut rng,
                SizeKind::Projectile,
                100.0,
                &Given {
                    velocity: Some(0.1 * model.mean_velocity),
                    angle: Some(1.0),
                    ..Default::default()
                },
            )
            .unwrap()
            .diameter
            .clamp(10.0, 3.4e6);
        let exp_large = model
            .sample(
                &mut rng,
                SizeKind::Projectile,
                100.0,
                &Given {
                    velocity: Some(10.0 * model.mean_velocity),
                    angle: Some(90.0),
                    ..Default::default()
                },
            )
            .unwrap()
            .diameter
            .clamp(10.0, 3.4e6);
        assert!((d_small - exp_small).abs() <= 1e-12 * exp_small);
        assert!((d_large - exp_large).abs() <= 1e-12 * exp_large);
        assert!(d_small < d_large);

        let p_small = model
            .diameter_limit(true, Some(5_000.0), None, 10.0, 3.4e6)
            .unwrap();
        let p_large = model
            .diameter_limit(false, Some(5_000.0), None, 10.0, 3.4e6)
            .unwrap();
        assert!(p_small < p_large);
    }
}
