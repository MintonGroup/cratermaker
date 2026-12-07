//! Solar system target body catalogue, derived gravitational/geometric properties,
//! and default impactor/production routing.

use crate::impact::{ASTEROID_VELOCITIES, COMET_VELOCITIES};
use crate::production::{NEUKUM_PROJECTILE_FLUX_RATIO, ZAHNLE_PEC, kuiper_belt_elbow_fluxes};
use crate::scaling::lookup_material_params;
use crate::{CratermakerError, Result};
use std::f64::consts::PI;

/// CODATA 2022 Newtonian constant of gravitation (m³ kg⁻¹ s⁻²).
pub const GRAVITATIONAL_CONSTANT: f64 = 6.67430e-11;

/// Nominal lunar mean volumetric radius (m).
pub const LUNAR_RADIUS_M: f64 = 1737.53e3;

/// Nominal lunar bulk mass (kg).
pub const LUNAR_MASS_KG: f64 = 7.345789e22;

/// Nominal lunar surface gravity `G * M_Moon / R_Moon²` (m/s²) derived from [`TARGET_CATALOGUE`].
pub const LUNAR_SURFACE_GRAVITY: f64 =
    GRAVITATIONAL_CONSTANT * LUNAR_MASS_KG / (LUNAR_RADIUS_M * LUNAR_RADIUS_M);

/// Crustal regime governing the simple-to-complex transition diameter scaling law.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TransitionScaleType {
    /// Silicate rock crust (terrestrial planets, Moon, Vesta, Io, rocky asteroids).
    Silicate,
    /// Volatile/icy crust (Ceres, outer-planet icy satellites, Kuiper Belt objects).
    Ice,
}

impl TransitionScaleType {
    /// Canonical lowercase string identifier (`"silicate"` or `"ice"`).
    pub fn as_str(self) -> &'static str {
        match self {
            TransitionScaleType::Silicate => "silicate",
            TransitionScaleType::Ice => "ice",
        }
    }

    /// Parse `"silicate"` or `"ice"` (case-insensitive).
    pub fn parse(value: &str) -> Result<Self> {
        if value.eq_ignore_ascii_case("silicate") {
            Ok(TransitionScaleType::Silicate)
        } else if value.eq_ignore_ascii_case("ice") {
            Ok(TransitionScaleType::Ice)
        } else {
            Err(CratermakerError::InvalidInput(format!(
                "Invalid transition_scale_type: {value}. Must be 'silicate' or 'ice'"
            )))
        }
    }
}

/// Static catalogue entry for a solar system target body.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TargetCatalogueEntry {
    /// Canonical body name (e.g. `"Moon"`, `"Mars"`, `"Europa"`).
    pub name: &'static str,
    /// Mean volumetric radius (m).
    pub radius: f64,
    /// Bulk mass (kg).
    pub mass: f64,
    /// Default target material name in [`crate::scaling::MATERIAL_CATALOGUE`].
    pub material: &'static str,
    /// Default simple-to-complex transition scaling regime.
    pub transition_scale_type: TransitionScaleType,
}

use TransitionScaleType::{Ice, Silicate};

/// Built-in catalogue of 59 solar system target bodies (derived from Swiftest ephemerides).
pub const TARGET_CATALOGUE: [TargetCatalogueEntry; 59] = [
    TargetCatalogueEntry {
        name: "Mercury",
        radius: 2439.40e3,
        mass: 3.301001e23,
        material: "Soft Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Venus",
        radius: 6051.84e3,
        mass: 4.867306e24,
        material: "Hard Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Earth",
        radius: 6371.01e3,
        mass: 5.972168e24,
        material: "Wet Soil",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Moon",
        radius: LUNAR_RADIUS_M,
        mass: LUNAR_MASS_KG,
        material: "Soft Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Mars",
        radius: 3389.92e3,
        mass: 6.416909e23,
        material: "Soft Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Phobos",
        radius: 11.17e3,
        mass: 1.080000e16,
        material: "Soft Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Deimos",
        radius: 6.30e3,
        mass: 1.800000e15,
        material: "Soft Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Ceres",
        radius: 469.70e3,
        mass: 9.383516e20,
        material: "Soft Rock",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Vesta",
        radius: 262.70e3,
        mass: 2.590270e20,
        material: "Soft Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Io",
        radius: 1821.49e3,
        mass: 8.929649e22,
        material: "Hard Rock",
        transition_scale_type: Silicate,
    },
    TargetCatalogueEntry {
        name: "Europa",
        radius: 1560.80e3,
        mass: 4.798574e22,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Ganymede",
        radius: 2631.20e3,
        mass: 1.481479e23,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Callisto",
        radius: 2410.30e3,
        mass: 1.075661e23,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Metis",
        radius: 21.50e3,
        mass: 3.745711e16,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Amalthea",
        radius: 83.50e3,
        mass: 2.466176e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Thebe",
        radius: 49.30e3,
        mass: 4.509836e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Himalia",
        radius: 85.00e3,
        mass: 2.270680e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Titan",
        radius: 2575.50e3,
        mass: 1.345181e23,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Rhea",
        radius: 764.50e3,
        mass: 2.306459e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Dione",
        radius: 562.50e3,
        mass: 1.095486e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Tethys",
        radius: 536.30e3,
        mass: 6.174430e20,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Enceladus",
        radius: 252.30e3,
        mass: 1.080318e20,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Mimas",
        radius: 198.80e3,
        mass: 3.750939e19,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Prometheus",
        radius: 46.00e3,
        mass: 1.400000e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Pandora",
        radius: 41.50e3,
        mass: 1.300000e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Epimetheus",
        radius: 58.40e3,
        mass: 5.500000e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Janus",
        radius: 90.33e3,
        mass: 1.980000e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Telesto",
        radius: 12.63e3,
        mass: 7.191765e15,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Calypso",
        radius: 10.30e3,
        mass: 3.595883e15,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Helene",
        radius: 16.00e3,
        mass: 7.127939e15,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Hyperion",
        radius: 133.00e3,
        mass: 5.551144e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Iapetus",
        radius: 734.50e3,
        mass: 1.805732e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Phoebe",
        radius: 106.60e3,
        mass: 8.312482e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Ariel",
        radius: 578.90e3,
        mass: 1.250019e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Umbriel",
        radius: 584.70e3,
        mass: 1.279535e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Titania",
        radius: 788.90e3,
        mass: 3.338178e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Oberon",
        radius: 761.40e3,
        mass: 3.076577e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Miranda",
        radius: 235.70e3,
        mass: 6.442623e19,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Cordelia",
        radius: 13.00e3,
        mass: 9.2e15,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Ophelia",
        radius: 16.00e3,
        mass: 1.7e16,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Bianca",
        radius: 22.00e3,
        mass: 4.5e16,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Cressida",
        radius: 33.00e3,
        mass: 1.5e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Desdemona",
        radius: 29.00e3,
        mass: 1.0e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Juliet",
        radius: 42.00e3,
        mass: 3.1e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Portia",
        radius: 55.00e3,
        mass: 7.0e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Rosalind",
        radius: 29.00e3,
        mass: 1.0e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Belinda",
        radius: 34.00e3,
        mass: 1.6e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Puck",
        radius: 77.00e3,
        mass: 1.9e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Triton",
        radius: 1352.60e3,
        mass: 2.140292e22,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Naiad",
        radius: 29.00e3,
        mass: 1.278037e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Thalassa",
        radius: 40.00e3,
        mass: 3.534453e17,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Despina",
        radius: 74.00e3,
        mass: 1.748947e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Galatea",
        radius: 79.00e3,
        mass: 2.845242e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Larissa",
        radius: 96.00e3,
        mass: 3.818228e18,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Proteus",
        radius: 208.00e3,
        mass: 3.865574e19,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Nereid",
        radius: 170.00e3,
        mass: 2.1e19,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Charon",
        radius: 606.00e3,
        mass: 1.589680e21,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Pluto",
        radius: 1188.30e3,
        mass: 1.302498e22,
        material: "Ice",
        transition_scale_type: Ice,
    },
    TargetCatalogueEntry {
        name: "Arrokoth",
        radius: 9.13e3,
        mass: 7.485000e14,
        material: "Ice",
        transition_scale_type: Ice,
    },
];

/// Look up a solar system target body by name (case-insensitive).
pub fn lookup_target_entry(name: &str) -> Option<TargetCatalogueEntry> {
    TARGET_CATALOGUE
        .iter()
        .copied()
        .find(|entry| entry.name.eq_ignore_ascii_case(name))
}

/// Infer the closest matching solar system body name in [`TARGET_CATALOGUE`] from a mean
/// volumetric radius `radius_m` (meters) within relative tolerance `rel_tol` (`|R - R_cat| / R_cat <= rel_tol`).
pub fn infer_body_name_from_radius(radius_m: f64, rel_tol: f64) -> Option<&'static str> {
    if !(radius_m > 0.0 && radius_m.is_finite() && rel_tol >= 0.0 && rel_tol.is_finite()) {
        return None;
    }
    let mut best_name: Option<&'static str> = None;
    let mut best_rel = f64::INFINITY;
    for entry in TARGET_CATALOGUE {
        let rel = (radius_m - entry.radius).abs() / entry.radius;
        if rel <= rel_tol && rel < best_rel {
            best_rel = rel;
            best_name = Some(entry.name);
        }
    }
    best_name
}

/// Infer the default simple-to-complex transition scaling regime from a material name.
///
/// Returns `Some(Ice)` for `"Ice"`, `Some(Silicate)` for all other solid materials in
/// [`crate::scaling::MATERIAL_CATALOGUE`], and `None` for `"Water"` or unknown materials.
pub fn infer_transition_scale_type(material: &str) -> Option<TransitionScaleType> {
    let (canonical, _, _, _, _) = lookup_material_params(material)?;
    if canonical == "Ice" {
        Some(TransitionScaleType::Ice)
    } else if canonical != "Water" {
        Some(TransitionScaleType::Silicate)
    } else {
        None
    }
}

/// Surface gravitational acceleration `g = G M / R²` (m/s²).
#[inline]
pub fn surface_gravity(mass: f64, radius: f64) -> f64 {
    GRAVITATIONAL_CONSTANT * mass / (radius * radius)
}

/// Surface escape speed `v_esc = sqrt(2 G M / R)` (m/s).
#[inline]
pub fn escape_velocity(mass: f64, radius: f64) -> f64 {
    (2.0 * GRAVITATIONAL_CONSTANT * mass / radius).sqrt()
}

/// Surface area of a sphere `4 π R²` (m²).
#[inline]
pub fn surface_area(radius: f64) -> f64 {
    4.0 * PI * radius * radius
}

/// Volume of a sphere `(4/3) π R³` (m³).
#[inline]
pub fn sphere_volume(radius: f64) -> f64 {
    (4.0 / 3.0) * PI * radius * radius * radius
}

/// Equatorial/great-circle circumference `2 π R` (m).
#[inline]
pub fn circumference(radius: f64) -> f64 {
    2.0 * PI * radius
}

/// Default projectile population model (`"asteroids"` or `"comets"`) for a catalogued target body,
/// or `None` for uncatalogued custom targets.
pub fn default_projectile_model(target_name: &str) -> Option<&'static str> {
    if ASTEROID_VELOCITIES
        .iter()
        .any(|(name, _)| *name != "MBA" && name.eq_ignore_ascii_case(target_name))
    {
        Some("asteroids")
    } else if COMET_VELOCITIES
        .iter()
        .any(|(name, _)| *name != "KBO" && name.eq_ignore_ascii_case(target_name))
    {
        Some("comets")
    } else {
        None
    }
}

/// Default `(production_model, version)` pair for a target body under the Principle of Reasonable Defaults,
/// or `None` for custom targets without a built-in impactor flux model.
pub fn default_production_model(
    target_name: &str,
    explicit_neukum: bool,
    requested_version: Option<&str>,
) -> Option<(&'static str, &'static str)> {
    let in_neukum = NEUKUM_PROJECTILE_FLUX_RATIO
        .iter()
        .any(|(name, _)| name.eq_ignore_ascii_case(target_name));
    if explicit_neukum || in_neukum {
        let version = match requested_version {
            Some(v) if v.eq_ignore_ascii_case("projectile") => "projectile",
            _ if target_name.eq_ignore_ascii_case("Moon") => "Moon",
            _ if target_name.eq_ignore_ascii_case("Mars") => "Mars",
            _ => "projectile",
        };
        return Some(("neukum", version));
    }
    if let Some((name, _)) = kuiper_belt_elbow_fluxes()
        .into_iter()
        .find(|(name, _)| name.eq_ignore_ascii_case(target_name))
    {
        return Some(("kuiperbelt", name));
    }
    if let Some((name, _)) = ZAHNLE_PEC
        .iter()
        .find(|(name, _)| name.eq_ignore_ascii_case(target_name))
    {
        return Some(("zahnle", *name));
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lunar_gravity_and_escape_velocity_match_expected() {
        let moon = lookup_target_entry("Moon").unwrap();
        let g = surface_gravity(moon.mass, moon.radius);
        let v_esc = escape_velocity(moon.mass, moon.radius);
        assert!((g - 1.6236).abs() < 0.005, "g={g}");
        assert!((v_esc - 2375.5).abs() < 5.0, "v_esc={v_esc}");
    }

    #[test]
    fn default_routing_covers_inner_outer_kbo_and_custom() {
        assert_eq!(default_projectile_model("Moon"), Some("asteroids"));
        assert_eq!(default_projectile_model("Vesta"), Some("asteroids"));
        assert_eq!(default_projectile_model("Europa"), Some("comets"));
        assert_eq!(default_projectile_model("Pluto"), Some("comets"));
        assert_eq!(default_projectile_model("CustomBody"), None);

        assert_eq!(
            default_production_model("Moon", false, None),
            Some(("neukum", "Moon"))
        );
        assert_eq!(
            default_production_model("Mercury", false, None),
            Some(("neukum", "projectile"))
        );
        assert_eq!(
            default_production_model("Triton", false, None),
            Some(("zahnle", "Triton"))
        );
        assert_eq!(
            default_production_model("Pluto", false, None),
            Some(("kuiperbelt", "Pluto"))
        );
        assert_eq!(default_production_model("CustomBody", false, None), None);

        assert_eq!(
            infer_body_name_from_radius(LUNAR_RADIUS_M, 0.08),
            Some("Moon")
        );
        assert_eq!(infer_body_name_from_radius(6371.0e3, 0.08), Some("Earth"));
        assert_eq!(infer_body_name_from_radius(6052.0e3, 0.08), Some("Venus"));
        assert_eq!(infer_body_name_from_radius(3396.0e3, 0.08), Some("Mars"));
        assert_eq!(infer_body_name_from_radius(11.1e3, 0.08), Some("Phobos"));
        assert_eq!(infer_body_name_from_radius(5.0e8, 0.08), None);
    }
}
