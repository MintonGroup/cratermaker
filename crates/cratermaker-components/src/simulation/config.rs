//! Pure-Rust configuration model and `cratermaker.yaml` reader/writer for all 8 Cratermaker components.
//!
//! Serializes and deserializes the exact YAML schema written by Python `Simulation.save_config()`
//! (`cratermaker.yaml`) so Python scripts and `cratermaker-gui` share `sim_dir`s seamlessly.

use crate::counting::depthcount::D_OVER_D_CUTOFF;
use crate::impact::{
    DEFAULT_ASTEROID_DENSITY, DEFAULT_COMET_DENSITY, DEFAULT_GENERIC_DENSITY,
    DEFAULT_GENERIC_VELOCITY, DEFAULT_NOMINAL_ANGLE, DEFAULT_NOMINAL_DIRECTION,
    lookup_asteroid_velocity, lookup_comet_velocity,
};
use crate::morphology::basicmoon::{
    DEFAULT_CRITICAL_SLOPE_ANGLE, DEFAULT_EJECTA_SOFTEN_FACTOR, DegradationParams, RayParams,
};
use crate::morphology::form_crater::RegolithSources;
use crate::production::{
    DEFAULT_POWERLAW_CRATER_N1, DEFAULT_POWERLAW_CRATER_SLOPE, GeneratorType, ProductionModel,
    ZAHNLE_DEFAULT_NJ15, ZahnleCase,
};
use crate::quasimc::{ProtectedZone, QuasiMcRecord, RawQuasiMcAnchor};
use crate::rng::{GENERATOR_NAME, RngState};
use crate::scaling::lookup_material_params;
use crate::simulation::polygon::RegionShape;
use crate::subsurface::composition::{
    AgeBinConfig, GlassProductionConfig, MaterialSpec, SecondaryMixingParams, TransportMode,
};
use crate::target::{
    TransitionScaleType, default_production_model, default_projectile_model, escape_velocity,
    infer_transition_scale_type, lookup_target_entry, surface_gravity,
};
use crate::{CratermakerError, Result};
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::{Path, PathBuf};
use yaml_rust2::yaml::Hash as YamlHash;
use yaml_rust2::{Yaml, YamlEmitter, YamlLoader};

/// Target body configuration (`Target` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct TargetConfig {
    pub name: String,
    pub radius_m: f64,
    pub mass_kg: f64,
    pub material: String,
    pub transition_scale_type: String,
    pub target_density: f64,
}

impl Default for TargetConfig {
    fn default() -> Self {
        let moon = lookup_target_entry("Moon").expect("Moon in catalogue");
        let (_, _, _, _, density) =
            lookup_material_params(moon.material).unwrap_or(("Soft Rock", 0.2, 0.55, 7.6e6, 2250.0));
        Self {
            name: moon.name.to_string(),
            radius_m: moon.radius,
            mass_kg: moon.mass,
            material: moon.material.to_string(),
            transition_scale_type: moon.transition_scale_type.as_str().to_string(),
            target_density: density,
        }
    }
}

impl TargetConfig {
    /// Derived surface gravity `g = G M / R^2` (`m/s^2`).
    pub fn gravity(&self) -> f64 {
        surface_gravity(self.mass_kg, self.radius_m.max(1.0))
    }

    /// Derived surface escape speed `v_esc = sqrt(2 G M / R)` (`m/s`).
    pub fn escape_velocity(&self) -> f64 {
        escape_velocity(self.mass_kg, self.radius_m.max(1.0))
    }

    /// Parsed [`TransitionScaleType`] (`Silicate` fallback if unrecognized).
    pub fn parsed_transition_type(&self) -> TransitionScaleType {
        TransitionScaleType::parse(&self.transition_scale_type)
            .unwrap_or(TransitionScaleType::Silicate)
    }
}

/// Surface mesh model kind.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum SurfaceModelKind {
    Icosphere,
    HiResLocal,
    DataSurface,
    Arbitrary,
}

impl SurfaceModelKind {
    pub const ALL: [SurfaceModelKind; 4] = [
        Self::Icosphere,
        Self::HiResLocal,
        Self::DataSurface,
        Self::Arbitrary,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Icosphere => "icosphere",
            Self::HiResLocal => "hireslocal",
            Self::DataSurface => "datasurface",
            Self::Arbitrary => "arbitrary",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "hireslocal" | "hireslocalsurface" => Self::HiResLocal,
            "datasurface" => Self::DataSurface,
            "arbitrary" | "arbitrarysurface" => Self::Arbitrary,
            _ => Self::Icosphere,
        }
    }
}

impl std::fmt::Display for SurfaceModelKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Surface mesh configuration (`Surface` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SurfaceConfig {
    pub model: SurfaceModelKind,
    /// Icosphere subdivision level (`n_face = 10 * 4^grid_level + 2`).
    pub grid_level: usize,
    /// Local target pixel resolution `pix` (`m`) for `hireslocal` / `datasurface` / `arbitrary`.
    pub pix: f64,
    /// Local cap center `(lon_deg, lat_deg)` for `hireslocal` / `datasurface`.
    pub local_location: (f64, f64),
    /// Local cap radius (`m`) for `hireslocal` / `datasurface`.
    pub local_radius: f64,
    /// Superdomain scale factor (`<= 0` means auto-fit via `fit_superdomain_parameters`).
    pub superdomain_scale_factor: f64,
    pub superdomain_function_slope: Option<f64>,
    pub superdomain_function_exponent: Option<f64>,
    /// Raster DEM file paths or URLs for `datasurface`.
    pub dem_files: Vec<String>,
    pub superdomain_dem_file: Option<String>,
    /// Target face count for `arbitrary` Deserno sphere mesh.
    pub arbitrary_n_face: usize,
}

impl Default for SurfaceConfig {
    fn default() -> Self {
        Self {
            model: SurfaceModelKind::Icosphere,
            grid_level: 6,
            pix: 100.0,
            local_location: (0.0, 0.0),
            local_radius: 10_000.0,
            superdomain_scale_factor: -1.0,
            superdomain_function_slope: None,
            superdomain_function_exponent: None,
            dem_files: Vec::new(),
            superdomain_dem_file: None,
            arbitrary_n_face: 40_000,
        }
    }
}

impl SurfaceConfig {
    /// Estimated face count for UI preview before building the grid.
    pub fn estimated_faces(&self, body_radius_m: f64) -> usize {
        match self.model {
            SurfaceModelKind::Icosphere => 10 * 4_usize.saturating_pow(self.grid_level as u32) + 2,
            SurfaceModelKind::Arbitrary => self.arbitrary_n_face.max(12),
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => {
                let r_loc = self.local_radius.max(1.0);
                let pix = self.pix.max(0.1);
                let local_faces =
                    ((std::f64::consts::PI * r_loc * r_loc) / (pix * pix)).round() as usize;
                let super_est = ((body_radius_m / r_loc).ln().max(1.0) * 6000.0) as usize;
                local_faces.saturating_add(super_est).max(100)
            }
        }
    }

    /// Estimated effective pixel size (`m`) in the primary domain.
    pub fn estimated_pix_m(&self, body_radius_m: f64) -> f64 {
        match self.model {
            SurfaceModelKind::Icosphere => {
                let nf = self.estimated_faces(body_radius_m) as f64;
                (4.0 * std::f64::consts::PI * body_radius_m * body_radius_m / nf).sqrt()
            }
            SurfaceModelKind::Arbitrary => {
                let nf = self.arbitrary_n_face.max(12) as f64;
                (4.0 * std::f64::consts::PI * body_radius_m * body_radius_m / nf).sqrt()
            }
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => self.pix.max(0.1),
        }
    }
}

/// Regional or uniform stratigraphic deposit specification (`Subsurface` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SubsurfaceDepositSpec {
    pub label: String,
    pub material_name: String,
    pub thickness_m: f64,
    pub fragmented: f64,
    pub age_ma: Option<f64>,
    pub add_to_surface_elevation: bool,
    pub shape: RegionShape,
}

/// Subsurface composition tracker configuration (`Subsurface` section).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SubsurfaceConfig {
    pub enabled: bool,
    pub materials: Vec<MaterialSpec>,
    pub basement_material: String,
    pub basement_fragmented: f64,
    pub initial_regolith_m: f64,
    pub ejecta_material: Option<String>,
    pub breccia_material: Option<String>,
    pub transport_mode: TransportMode,
    pub secondary_mixing_factor: f64,
    pub secondary_mixing_params: SecondaryMixingParams,
    pub age_bin_config: Option<AgeBinConfig>,
    pub glass_productions: Vec<GlassProductionConfig>,
    pub max_layers_per_face: usize,
    pub min_layer_thickness: f64,
    pub merge_tolerance: f64,
    pub deposits: Vec<SubsurfaceDepositSpec>,
}

impl Default for SubsurfaceConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            materials: vec![
                MaterialSpec {
                    name: "highlands".to_string(),
                    bulk_density: 2550.0,
                    conductivity: 1.5,
                    albedo: 0.16,
                    flow: false,
                    track_age: false,
                },
                MaterialSpec {
                    name: "mare_basalt".to_string(),
                    bulk_density: 3000.0,
                    conductivity: 2.0,
                    albedo: 0.07,
                    flow: true,
                    track_age: true,
                },
            ],
            basement_material: "highlands".to_string(),
            basement_fragmented: 0.0,
            initial_regolith_m: 0.0,
            ejecta_material: None,
            breccia_material: None,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.1,
            secondary_mixing_params: SecondaryMixingParams::default(),
            age_bin_config: None,
            glass_productions: Vec::new(),
            max_layers_per_face: 64,
            min_layer_thickness: 1e-4,
            merge_tolerance: 1e-3,
            deposits: Vec::new(),
        }
    }
}

/// Crater counting configuration (`Counting` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct CountingConfig {
    pub enabled: bool,
    pub count_superdomain: bool,
    pub save_observed: bool,
    pub save_emplaced: bool,
    pub d_over_d_cutoff: f64,
    pub shard_size: usize,
}

impl Default for CountingConfig {
    fn default() -> Self {
        Self {
            enabled: true,
            count_superdomain: false,
            save_observed: true,
            save_emplaced: true,
            d_over_d_cutoff: D_OVER_D_CUTOFF,
            shard_size: 50,
        }
    }
}

/// Projectile population model kind (`Projectile` section).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ProjectileModelKind {
    Asteroids,
    Comets,
    Generic,
}

impl ProjectileModelKind {
    pub const ALL: [ProjectileModelKind; 3] = [Self::Asteroids, Self::Comets, Self::Generic];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Asteroids => "asteroids",
            Self::Comets => "comets",
            Self::Generic => "generic",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "comets" | "comet" => Self::Comets,
            "generic" => Self::Generic,
            _ => Self::Asteroids,
        }
    }
}

impl std::fmt::Display for ProjectileModelKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Projectile impactor configuration (`Projectile` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProjectileConfig {
    pub model: ProjectileModelKind,
    pub monte_carlo: bool,
    pub mean_velocity: f64,
    pub velocity: f64,
    pub angle_deg: f64,
    pub direction_deg: f64,
    pub location: Option<(f64, f64)>,
    pub density: f64,
}

impl Default for ProjectileConfig {
    fn default() -> Self {
        let v = lookup_asteroid_velocity("Moon").unwrap_or(DEFAULT_GENERIC_VELOCITY);
        Self {
            model: ProjectileModelKind::Asteroids,
            monte_carlo: true,
            mean_velocity: v,
            velocity: v,
            angle_deg: DEFAULT_NOMINAL_ANGLE,
            direction_deg: DEFAULT_NOMINAL_DIRECTION,
            location: None,
            density: DEFAULT_ASTEROID_DENSITY,
        }
    }
}

/// Crater scaling model kind (`Scaling` section).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ScalingModelKind {
    MonteCarlo,
    Richardson,
}

impl ScalingModelKind {
    pub const ALL: [ScalingModelKind; 2] = [Self::MonteCarlo, Self::Richardson];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::MonteCarlo => "montecarlo",
            Self::Richardson => "richardson",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "richardson" => Self::Richardson,
            _ => Self::MonteCarlo,
        }
    }
}

impl std::fmt::Display for ScalingModelKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Scaling model configuration (`Scaling` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ScalingConfig {
    pub model: ScalingModelKind,
    pub material: String,
    pub k1: f64,
    pub mu: f64,
    pub ybar: f64,
    pub simple_enlargement: f64,
    pub complex_enlargement: f64,
    pub final_exp: f64,
    pub transition_diameter_override: Option<f64>,
}

impl Default for ScalingConfig {
    fn default() -> Self {
        let (_, k1, mu, ybar, _) =
            lookup_material_params("Soft Rock").unwrap_or(("Soft Rock", 0.2, 0.55, 7.6e6, 2250.0));
        Self {
            model: ScalingModelKind::MonteCarlo,
            material: "Soft Rock".to_string(),
            k1,
            mu,
            ybar,
            simple_enlargement: 0.84,
            complex_enlargement: 1.10,
            final_exp: 0.19,
            transition_diameter_override: None,
        }
    }
}

/// Production chronology/SFD model kind (`Production` section).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ProductionModelKind {
    Neukum,
    Robbins,
    Zahnle,
    KuiperBelt,
    PowerLaw,
}

impl ProductionModelKind {
    pub const ALL: [ProductionModelKind; 5] = [
        Self::Neukum,
        Self::Robbins,
        Self::Zahnle,
        Self::KuiperBelt,
        Self::PowerLaw,
    ];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Neukum => "neukum",
            Self::Robbins => "robbins",
            Self::Zahnle => "zahnle",
            Self::KuiperBelt => "kuiperbelt",
            Self::PowerLaw => "powerlaw",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "robbins" => Self::Robbins,
            "zahnle" => Self::Zahnle,
            "kuiperbelt" | "kuiper_belt" => Self::KuiperBelt,
            "powerlaw" | "power_law" => Self::PowerLaw,
            _ => Self::Neukum,
        }
    }
}

impl std::fmt::Display for ProductionModelKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Named Quasi-Monte Carlo crater entry loaded from CSV or configured in the GUI.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct QuasiMcEntry {
    pub name: String,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub diameter_m: f64,
    pub sequence: Option<i64>,
    pub time_ma: Option<f64>,
    pub time_stdev_ma: Option<f64>,
    pub prod_d_m: Option<f64>,
    pub prod_n_si: Option<f64>,
    pub prod_n_stdev_si: Option<f64>,
}

impl QuasiMcEntry {
    pub fn to_record(&self) -> QuasiMcRecord {
        let anchor = if let Some(tm) = self.time_ma {
            RawQuasiMcAnchor::Time {
                tmean: tm,
                tsig: self.time_stdev_ma.unwrap_or(0.0).max(0.0),
            }
        } else if let (Some(pd), Some(pn)) = (self.prod_d_m, self.prod_n_si) {
            RawQuasiMcAnchor::Nd {
                prod_diam_m: pd,
                nmean_si: pn,
                nsig_si: self.prod_n_stdev_si.unwrap_or(0.0).max(0.0),
            }
        } else {
            RawQuasiMcAnchor::Unanchored
        };
        QuasiMcRecord {
            sequence: self.sequence,
            anchor,
        }
    }
}

/// Serializable ProtectedZone wrapper for config persistence.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProtectedZoneSpec {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub radius_m: f64,
    pub max_diameter_m: f64,
    pub standoff_radii: f64,
    pub time_start_ma: Option<f64>,
    pub time_end_ma: Option<f64>,
}

impl From<ProtectedZoneSpec> for ProtectedZone {
    fn from(z: ProtectedZoneSpec) -> Self {
        Self {
            lon_deg: z.lon_deg,
            lat_deg: z.lat_deg,
            radius: z.radius_m,
            max_diameter: z.max_diameter_m,
            standoff_radii: z.standoff_radii,
            time_start: z.time_start_ma,
            time_end: z.time_end_ma,
        }
    }
}

/// Production function configuration (`Production` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ProductionConfig {
    pub model: ProductionModelKind,
    /// Version string (`"Moon"`, `"Mars"`, `"Projectile"` for Neukum; `"quadratic"`/`"linear"` for Robbins;
    /// target name for Zahnle/KuiperBelt).
    pub version: String,
    pub zahnle_case: String,
    pub decay: bool,
    pub nj_15: f64,
    pub powerlaw_n1: f64,
    pub powerlaw_slope: f64,
    pub generator_type: String,
    pub d_conversion_factor: f64,
    pub n_conversion_factor: f64,
    pub quasimc_file: Option<String>,
    pub quasimc_craters: Vec<QuasiMcEntry>,
    pub protected_zones: Vec<ProtectedZoneSpec>,
}

impl Default for ProductionConfig {
    fn default() -> Self {
        Self {
            model: ProductionModelKind::Neukum,
            version: "Moon".to_string(),
            zahnle_case: "A".to_string(),
            decay: true,
            nj_15: ZAHNLE_DEFAULT_NJ15,
            powerlaw_n1: DEFAULT_POWERLAW_CRATER_N1,
            powerlaw_slope: DEFAULT_POWERLAW_CRATER_SLOPE,
            generator_type: "crater".to_string(),
            d_conversion_factor: 1000.0,
            n_conversion_factor: 1.0e12,
            quasimc_file: None,
            quasimc_craters: Vec::new(),
            protected_zones: Vec::new(),
        }
    }
}

impl ProductionConfig {
    /// Instantiate the pure-Rust [`ProductionModel`] corresponding to this configuration.
    pub fn build_model(&self, target_name: &str, target_radius_m: f64) -> Result<ProductionModel> {
        match self.model {
            ProductionModelKind::Neukum => {
                let flux = if self.version.eq_ignore_ascii_case("projectile") {
                    ProductionModel::neukum_projectile_flux_ratio(target_name).unwrap_or(1.0)
                } else {
                    1.0
                };
                ProductionModel::neukum_with_flux(&self.version, flux)
            }
            ProductionModelKind::Robbins => ProductionModel::robbins(&self.version),
            ProductionModelKind::Zahnle => {
                let case = ZahnleCase::parse(&self.zahnle_case).unwrap_or(ZahnleCase::A);
                let body = if self.version.trim().is_empty() {
                    target_name
                } else {
                    self.version.as_str()
                };
                ProductionModel::zahnle(body, case, self.decay, self.nj_15, target_radius_m)
            }
            ProductionModelKind::KuiperBelt => {
                let body = if self.version.trim().is_empty() {
                    target_name
                } else {
                    self.version.as_str()
                };
                ProductionModel::kuiper_belt(body, self.decay)
            }
            ProductionModelKind::PowerLaw => {
                let is_proj = GeneratorType::parse(&self.generator_type)
                    .map(|g| g == GeneratorType::Projectile)
                    .unwrap_or(false);
                ProductionModel::power_law(self.powerlaw_n1, self.powerlaw_slope, is_proj)
            }
        }
    }
}

/// Morphology model kind (`Morphology` section).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum MorphologyModelKind {
    RealMoon,
    BasicMoon,
}

impl MorphologyModelKind {
    pub const ALL: [MorphologyModelKind; 2] = [Self::RealMoon, Self::BasicMoon];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::RealMoon => "realmoon",
            Self::BasicMoon => "basicmoon",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "basicmoon" => Self::BasicMoon,
            _ => Self::RealMoon,
        }
    }
}

impl std::fmt::Display for MorphologyModelKind {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Morphology model configuration (`Morphology` section).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct MorphologyConfig {
    pub model: MorphologyModelKind,
    pub do_rays: bool,
    pub do_slope_collapse: bool,
    pub do_subpixel_degradation: bool,
    pub conserve_volume: bool,
    pub ejecta_soften_factor: f64,
    pub critical_slope_angle_deg: f64,
    pub fe: f64,
    pub deg_rb: f64,
    pub deg_psi_1: f64,
    pub deg_psi_2: f64,
    pub deg_delta: f64,
    pub deg_kv1: f64,
    pub deg_neq1: f64,
    pub deg_eta: f64,
    pub deg_gamma: f64,
    pub deg_beta: f64,
    pub ray_nmax: usize,
    pub ray_npatt: usize,
    pub ray_reduction: f64,
    pub ray_p: f64,
    pub ray_q: i32,
    pub regolith_ejecta: bool,
    pub regolith_breccia_lens: bool,
    pub regolith_diffusion: bool,
    pub regolith_slope_collapse: bool,
}

impl Default for MorphologyConfig {
    fn default() -> Self {
        let deg = DegradationParams::default();
        let ray = RayParams::default();
        Self {
            model: MorphologyModelKind::RealMoon,
            do_rays: true,
            do_slope_collapse: true,
            do_subpixel_degradation: true,
            conserve_volume: true,
            ejecta_soften_factor: DEFAULT_EJECTA_SOFTEN_FACTOR,
            critical_slope_angle_deg: DEFAULT_CRITICAL_SLOPE_ANGLE,
            fe: deg.fe,
            deg_rb: deg.rb,
            deg_psi_1: deg.psi_1,
            deg_psi_2: deg.psi_2,
            deg_delta: deg.delta,
            deg_kv1: deg.kv1,
            deg_neq1: deg.neq1,
            deg_eta: deg.eta,
            deg_gamma: deg.gamma,
            deg_beta: deg.beta,
            ray_nmax: ray.nmax,
            ray_npatt: ray.npatt,
            ray_reduction: ray.reduction,
            ray_p: ray.p,
            ray_q: ray.q,
            regolith_ejecta: true,
            regolith_breccia_lens: true,
            regolith_diffusion: true,
            regolith_slope_collapse: true,
        }
    }
}

impl MorphologyConfig {
    pub fn degradation_params(&self) -> DegradationParams {
        DegradationParams {
            fe: self.fe,
            rb: self.deg_rb,
            psi_1: self.deg_psi_1,
            psi_2: self.deg_psi_2,
            delta: self.deg_delta,
            kv1: self.deg_kv1,
            neq1: self.deg_neq1,
            eta: self.deg_eta,
            gamma: self.deg_gamma,
            beta: self.deg_beta,
            kd1: None,
        }
    }

    pub fn ray_params(&self) -> RayParams {
        RayParams {
            nmax: self.ray_nmax,
            npatt: self.ray_npatt,
            reduction: self.ray_reduction,
            p: self.ray_p,
            q: self.ray_q,
        }
    }

    pub fn regolith_sources(&self) -> RegolithSources {
        RegolithSources {
            ejecta: self.regolith_ejecta,
            breccia_lens: self.regolith_breccia_lens,
            diffusion: self.regolith_diffusion,
            slope_collapse: self.regolith_slope_collapse,
        }
    }
}

/// Phase 2 run schedule specification (Time mode vs `N(D)` density mode).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RunScheduleMode {
    Time,
    NumberDensity,
}

impl std::fmt::Display for RunScheduleMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Time => f.write_str("Time (Ma)"),
            Self::NumberDensity => f.write_str("N(D) Density"),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RunScheduleSpec {
    pub mode: RunScheduleMode,
    pub time_start_ma: f64,
    pub time_end_ma: f64,
    /// Reference diameter `D` (`m`) for `N(D)` mode (default `1000.0` m = `N(1)`).
    pub d_ref_m: f64,
    /// Starting cumulative density `N(>D_ref)` per `10^6 km^2`.
    pub n_start_per_1e6km2: f64,
    /// Ending cumulative density `N(>D_ref)` per `10^6 km^2`.
    pub n_end_per_1e6km2: f64,
    pub ninterval: usize,
}

impl Default for RunScheduleSpec {
    fn default() -> Self {
        Self {
            mode: RunScheduleMode::Time,
            time_start_ma: 3800.0,
            time_end_ma: 0.0,
            d_ref_m: 1000.0,
            n_start_per_1e6km2: 10_000.0,
            n_end_per_1e6km2: 0.0,
            ninterval: 10,
        }
    }
}

impl RunScheduleSpec {
    /// Resolve monotonically decreasing `(time_start_ma, time_end_ma)` interval pairs using `model`.
    pub fn resolve_intervals(&self, model: &ProductionModel) -> Result<Vec<(f64, f64)>> {
        let n = self.ninterval.max(1);
        match self.mode {
            RunScheduleMode::Time => {
                if !(self.time_start_ma > self.time_end_ma && self.time_end_ma >= 0.0) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "time_start ({}) must be > time_end ({}) >= 0",
                        self.time_start_ma, self.time_end_ma
                    )));
                }
                let dt = (self.time_start_ma - self.time_end_ma) / (n as f64);
                Ok((0..n)
                    .map(|k| {
                        let t0 = self.time_start_ma - (k as f64) * dt;
                        let t1 = if k + 1 == n {
                            self.time_end_ma
                        } else {
                            self.time_start_ma - ((k + 1) as f64) * dt
                        };
                        (t0, t1)
                    })
                    .collect())
            }
            RunScheduleMode::NumberDensity => {
                if !(self.n_start_per_1e6km2 > self.n_end_per_1e6km2
                    && self.n_end_per_1e6km2 >= 0.0)
                {
                    return Err(CratermakerError::InvalidInput(format!(
                        "N_start ({}) must be > N_end ({}) >= 0",
                        self.n_start_per_1e6km2, self.n_end_per_1e6km2
                    )));
                }
                // 1 per 10^6 km^2 = 1e-12 per m^2
                let dn = (self.n_start_per_1e6km2 - self.n_end_per_1e6km2) / (n as f64);
                let mut edges_ma = Vec::with_capacity(n + 1);
                for k in 0..=n {
                    let n_val = if k == n {
                        self.n_end_per_1e6km2
                    } else {
                        self.n_start_per_1e6km2 - (k as f64) * dn
                    };
                    let age = if n_val <= 0.0 {
                        0.0
                    } else {
                        model.age_from_d_n(self.d_ref_m.max(1.0), n_val * 1.0e-12)?
                    };
                    edges_ma.push(age);
                }
                Ok(edges_ma.windows(2).map(|w| (w[0], w[1])).collect())
            }
        }
    }
}

/// Manual single-crater emplacement specification (`Morphology` / Viewport Emplace tool).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct ManualCraterSpec {
    pub lon_deg: f64,
    pub lat_deg: f64,
    /// Final crater diameter (`m`), if sizing by final crater.
    pub diameter_m: Option<f64>,
    /// Projectile diameter (`m`), if sizing by projectile instead of final crater.
    pub projectile_diameter_m: Option<f64>,
    pub velocity_m_s: Option<f64>,
    pub angle_deg: Option<f64>,
    pub direction_deg: Option<f64>,
    pub morphology_override: Option<String>,
    pub age_ma: Option<f64>,
    pub name: Option<String>,
}

impl Default for ManualCraterSpec {
    fn default() -> Self {
        Self {
            lon_deg: 0.0,
            lat_deg: 0.0,
            diameter_m: Some(25_000.0),
            projectile_diameter_m: None,
            velocity_m_s: None,
            angle_deg: None,
            direction_deg: None,
            morphology_override: None,
            age_ma: None,
            name: None,
        }
    }
}

/// Top-level Cratermaker simulation configuration (`cratermaker.yaml`).
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct SimulationConfig {
    pub sim_dir: PathBuf,
    pub ask_overwrite: bool,
    pub seed: Option<u64>,
    #[serde(skip)]
    pub rng_state: Option<RngState>,
    pub interval: i64,
    pub time_ma: f64,
    pub elapsed_time_ma: f64,
    pub elapsed_n1: f64,
    pub smallest_crater: Option<f64>,
    pub largest_crater: Option<f64>,
    pub target: TargetConfig,
    pub surface: SurfaceConfig,
    pub subsurface: SubsurfaceConfig,
    pub counting: CountingConfig,
    pub projectile: ProjectileConfig,
    pub scaling: ScalingConfig,
    pub production: ProductionConfig,
    pub morphology: MorphologyConfig,
}

impl Default for SimulationConfig {
    fn default() -> Self {
        Self {
            sim_dir: PathBuf::from("cratermaker_run"),
            ask_overwrite: false,
            seed: Some(42),
            rng_state: None,
            interval: 0,
            time_ma: 3800.0,
            elapsed_time_ma: 0.0,
            elapsed_n1: 0.0,
            smallest_crater: None,
            largest_crater: None,
            target: TargetConfig::default(),
            surface: SurfaceConfig::default(),
            subsurface: SubsurfaceConfig::default(),
            counting: CountingConfig::default(),
            projectile: ProjectileConfig::default(),
            scaling: ScalingConfig::default(),
            production: ProductionConfig::default(),
            morphology: MorphologyConfig::default(),
        }
    }
}

impl SimulationConfig {
    /// Apply Cratermaker's *Principle of Reasonable Defaults* when the user selects a new target body
    /// in the GUI (`Target` -> `Scaling`, `Projectile`, `Production`).
    pub fn apply_target_defaults(&mut self, target_name: &str) {
        if let Some(entry) = lookup_target_entry(target_name) {
            self.target.name = entry.name.to_string();
            self.target.radius_m = entry.radius;
            self.target.mass_kg = entry.mass;
            self.target.material = entry.material.to_string();
            self.target.transition_scale_type = entry.transition_scale_type.as_str().to_string();
            if let Some((canon, k1, mu, ybar, density)) = lookup_material_params(entry.material) {
                self.target.target_density = density;
                self.scaling.material = canon.to_string();
                self.scaling.k1 = k1;
                self.scaling.mu = mu;
                self.scaling.ybar = ybar;
            }
        } else {
            self.target.name = target_name.to_string();
        }

        match default_projectile_model(&self.target.name) {
            Some("asteroids") => {
                self.projectile.model = ProjectileModelKind::Asteroids;
                self.projectile.density = DEFAULT_ASTEROID_DENSITY;
                let v = lookup_asteroid_velocity(&self.target.name)
                    .unwrap_or(DEFAULT_GENERIC_VELOCITY);
                self.projectile.mean_velocity = v;
                self.projectile.velocity = v;
            }
            Some("comets") => {
                self.projectile.model = ProjectileModelKind::Comets;
                self.projectile.density = DEFAULT_COMET_DENSITY;
                let v =
                    lookup_comet_velocity(&self.target.name).unwrap_or(DEFAULT_GENERIC_VELOCITY);
                self.projectile.mean_velocity = v;
                self.projectile.velocity = v;
            }
            _ => {
                self.projectile.model = ProjectileModelKind::Generic;
                self.projectile.density = DEFAULT_GENERIC_DENSITY;
                self.projectile.mean_velocity = DEFAULT_GENERIC_VELOCITY;
                self.projectile.velocity = DEFAULT_GENERIC_VELOCITY;
            }
        }

        if let Some((prod_name, version)) = default_production_model(&self.target.name, false, None)
        {
            self.production.model = ProductionModelKind::parse(prod_name);
            self.production.version = version.to_string();
            self.production.generator_type = match self.production.model {
                ProductionModelKind::Neukum
                    if !version.eq_ignore_ascii_case("projectile") =>
                {
                    "crater".to_string()
                }
                ProductionModelKind::Robbins => "crater".to_string(),
                _ => "projectile".to_string(),
            };
        } else {
            self.production.model = ProductionModelKind::PowerLaw;
            self.production.generator_type = "crater".to_string();
        }
    }

    /// Apply canonical Holsapple material parameters when `material` changes.
    pub fn apply_material_preset(&mut self, material_name: &str) {
        if let Some((canon, k1, mu, ybar, density)) = lookup_material_params(material_name) {
            self.target.material = canon.to_string();
            self.target.target_density = density;
            if let Some(tst) = infer_transition_scale_type(canon) {
                self.target.transition_scale_type = tst.as_str().to_string();
            }
            self.scaling.material = canon.to_string();
            self.scaling.k1 = k1;
            self.scaling.mu = mu;
            self.scaling.ybar = ybar;
        }
    }

    /// Load a [`SimulationConfig`] from `<sim_dir>/cratermaker.yaml` (or directly from a `.yaml` file path).
    pub fn from_yaml_file(path: &Path) -> Result<Self> {
        let yaml_path = if path.is_dir() {
            path.join("cratermaker.yaml")
        } else {
            path.to_path_buf()
        };
        let text = fs::read_to_string(&yaml_path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to read {}: {e}", yaml_path.display()))
        })?;
        let mut cfg = Self::from_yaml_str(&text)?;
        if let Some(parent) = yaml_path.parent()
            && !parent.as_os_str().is_empty()
        {
            cfg.sim_dir = parent.to_path_buf();
        }
        Ok(cfg)
    }

    /// Parse a [`SimulationConfig`] from YAML text matching `cratermaker.yaml`.
    pub fn from_yaml_str(yaml_text: &str) -> Result<Self> {
        let docs = YamlLoader::load_from_str(yaml_text)
            .map_err(|e| CratermakerError::Storage(format!("Invalid cratermaker.yaml: {e}")))?;
        let Some(root) = docs.first() else {
            return Ok(Self::default());
        };
        let mut cfg = Self::default();

        if let Some(target_name) = yaml_str(root, "target") {
            cfg.apply_target_defaults(&target_name);
        }
        if let Some(s) = yaml_str(root, "sim_dir") {
            cfg.sim_dir = PathBuf::from(s);
        }
        if let Some(b) = yaml_bool(root, "ask_overwrite") {
            cfg.ask_overwrite = b;
        }
        if let Some(seed) = yaml_i64(root, "seed")
            && seed >= 0
        {
            cfg.seed = Some(seed as u64);
        }
        if let Some(iv) = yaml_i64(root, "interval") {
            cfg.interval = iv;
        }
        if let Some(t) = yaml_f64(root, "time") {
            cfg.time_ma = t;
        }
        if let Some(et) = yaml_f64(root, "elapsed_time") {
            cfg.elapsed_time_ma = et;
        }
        if let Some(en1) = yaml_f64(root, "elapsed_n1") {
            cfg.elapsed_n1 = en1;
        }
        cfg.smallest_crater = yaml_f64(root, "smallest_crater");
        cfg.largest_crater = yaml_f64(root, "largest_crater");

        // RNG state
        if let Some(rs) = yaml_map_get(root, "rng_state")
            && let (Some(rgen), Some(rseed)) = (yaml_str(rs, "generator"), yaml_str(rs, "seed"))
        {
            let stream = yaml_i64(rs, "stream").unwrap_or(0).max(0) as u64;
            let word_pos = yaml_u128(rs, "word_pos").unwrap_or(0);
            if let Ok(state) = RngState::from_parts(&rgen, &rseed, stream, word_pos) {
                cfg.rng_state = Some(state);
            }
        }

        // Target config overrides
        if let Some(tc) = yaml_map_get(root, "target_config") {
            if let Some(r) = yaml_f64(tc, "radius") {
                cfg.target.radius_m = r;
            }
            if let Some(m) = yaml_f64(tc, "mass") {
                cfg.target.mass_kg = m;
            }
            if let Some(mat) = yaml_str(tc, "material") {
                cfg.target.material = mat;
            }
            if let Some(tst) = yaml_str(tc, "transition_scale_type") {
                cfg.target.transition_scale_type = tst;
            }
            if let Some(td) = yaml_f64(tc, "target_density") {
                cfg.target.target_density = td;
            }
        }

        // Surface config
        if let Some(s_kind) = yaml_str(root, "surface") {
            cfg.surface.model = SurfaceModelKind::parse(&s_kind);
        }
        if let Some(sc) = yaml_map_get(root, "surface_config") {
            if let Some(gl) = yaml_i64(sc, "grid_level").or_else(|| yaml_i64(sc, "gridlevel")) {
                cfg.surface.grid_level = gl.max(0) as usize;
            }
            if let Some(pix) = yaml_f64(sc, "pix") {
                cfg.surface.pix = pix;
            }
            if let Some(lr) = yaml_f64(sc, "local_radius") {
                cfg.surface.local_radius = lr;
            }
            if let Some(loc) = yaml_pair_f64(sc, "local_location") {
                cfg.surface.local_location = loc;
            }
            if let Some(sf) = yaml_f64(sc, "superdomain_scale_factor") {
                cfg.surface.superdomain_scale_factor = sf;
            }
            cfg.surface.superdomain_function_slope = yaml_f64(sc, "superdomain_function_slope");
            cfg.surface.superdomain_function_exponent =
                yaml_f64(sc, "superdomain_function_exponent");
            if let Some(dems) = yaml_str_list(sc, "dem_file_list") {
                cfg.surface.dem_files = dems;
            } else if let Some(dem) = yaml_str(sc, "dem_file") {
                cfg.surface.dem_files = vec![dem];
            }
            cfg.surface.superdomain_dem_file = yaml_str(sc, "superdomain_dem_file");
            if let Some(nf) = yaml_i64(sc, "n_face") {
                cfg.surface.arbitrary_n_face = nf.max(12) as usize;
            }
        }

        // Subsurface config
        if let Some(sub_name) = yaml_str(root, "subsurface") {
            cfg.subsurface.enabled =
                !sub_name.eq_ignore_ascii_case("none") && !sub_name.trim().is_empty();
        }
        if let Some(subc) = yaml_map_get(root, "subsurface_config") {
            if let Some(en) = yaml_bool(subc, "enabled") {
                cfg.subsurface.enabled = en;
            }
            if let Some(bm) = yaml_str(subc, "basement_material") {
                cfg.subsurface.basement_material = bm;
            }
            if let Some(bf) = yaml_f64(subc, "basement_fragmented") {
                cfg.subsurface.basement_fragmented = bf;
            }
            if let Some(ir) = yaml_f64(subc, "initial_regolith_m") {
                cfg.subsurface.initial_regolith_m = ir;
            }
            if let Some(smf) = yaml_f64(subc, "secondary_mixing_factor") {
                cfg.subsurface.secondary_mixing_factor = smf;
            }
            if let Some(ml) = yaml_i64(subc, "max_layers_per_face") {
                cfg.subsurface.max_layers_per_face = ml.max(4) as usize;
            }
            if let Some(mt) = yaml_f64(subc, "min_layer_thickness") {
                cfg.subsurface.min_layer_thickness = mt;
            }
            if let Some(tol) = yaml_f64(subc, "merge_tolerance") {
                cfg.subsurface.merge_tolerance = tol;
            }
            if let Some(tm_s) = yaml_str(subc, "transport_mode")
                && tm_s.eq_ignore_ascii_case("well_mixed")
            {
                cfg.subsurface.transport_mode = TransportMode::WellMixed;
            }
            if let Some(json_str) = yaml_str(subc, "materials_json")
                && let Ok(mats) = serde_json::from_str::<Vec<MaterialSpec>>(&json_str)
            {
                cfg.subsurface.materials = mats;
            }
            if let Some(json_str) = yaml_str(subc, "deposits_json")
                && let Ok(deps) = serde_json::from_str::<Vec<SubsurfaceDepositSpec>>(&json_str)
            {
                cfg.subsurface.deposits = deps;
            }
        }

        // Counting config
        if let Some(cnt) = yaml_str(root, "counting") {
            cfg.counting.enabled = !cnt.eq_ignore_ascii_case("none") && !cnt.trim().is_empty();
        }
        if let Some(cc) = yaml_map_get(root, "counting_config") {
            if let Some(cs) = yaml_bool(cc, "count_superdomain") {
                cfg.counting.count_superdomain = cs;
            }
            if let Some(co) = yaml_f64(cc, "d_over_D_cutoff")
                .or_else(|| yaml_f64(cc, "d_over_d_cutoff"))
            {
                cfg.counting.d_over_d_cutoff = co;
            }
            if let Some(ss) = yaml_i64(cc, "shard_size") {
                cfg.counting.shard_size = ss.max(1) as usize;
            }
        }

        // Projectile config
        if let Some(pm) = yaml_str(root, "projectile") {
            cfg.projectile.model = ProjectileModelKind::parse(&pm);
        }
        if let Some(pc) = yaml_map_get(root, "projectile_config") {
            if let Some(mc) = yaml_bool(pc, "monte_carlo") {
                cfg.projectile.monte_carlo = mc;
            }
            if let Some(mv) = yaml_f64(pc, "projectile_mean_velocity") {
                cfg.projectile.mean_velocity = mv;
            }
            if let Some(v) = yaml_f64(pc, "projectile_velocity") {
                cfg.projectile.velocity = v;
            }
            if let Some(ang) = yaml_f64(pc, "projectile_angle") {
                cfg.projectile.angle_deg = ang;
            }
            if let Some(dir) = yaml_f64(pc, "projectile_direction") {
                cfg.projectile.direction_deg = dir;
            }
            if let Some(loc) = yaml_pair_f64(pc, "projectile_location") {
                cfg.projectile.location = Some(loc);
            }
            if let Some(dens) = yaml_f64(pc, "projectile_density") {
                cfg.projectile.density = dens;
            }
        }

        // Scaling config
        if let Some(sm) = yaml_str(root, "scaling") {
            cfg.scaling.model = ScalingModelKind::parse(&sm);
        }
        if let Some(sc) = yaml_map_get(root, "scaling_config") {
            if let Some(mat) = yaml_str(sc, "material") {
                cfg.scaling.material = mat;
            }
            if let Some(k1) = yaml_f64(sc, "K1").or_else(|| yaml_f64(sc, "k1")) {
                cfg.scaling.k1 = k1;
            }
            if let Some(mu) = yaml_f64(sc, "mu") {
                cfg.scaling.mu = mu;
            }
            if let Some(yb) = yaml_f64(sc, "Ybar").or_else(|| yaml_f64(sc, "ybar")) {
                cfg.scaling.ybar = yb;
            }
        }

        // Production config
        if let Some(pr) = yaml_str(root, "production") {
            cfg.production.model = ProductionModelKind::parse(&pr);
        }
        if let Some(prc) = yaml_map_get(root, "production_config") {
            if let Some(ver) = yaml_str(prc, "version") {
                cfg.production.version = ver;
            }
            if let Some(zc) = yaml_str(prc, "case") {
                cfg.production.zahnle_case = zc;
            }
            if let Some(dec) = yaml_bool(prc, "decay") {
                cfg.production.decay = dec;
            }
            if let Some(nj) = yaml_f64(prc, "nj_15") {
                cfg.production.nj_15 = nj;
            }
            if let Some(n1) = yaml_f64(prc, "N1_coef") {
                cfg.production.powerlaw_n1 = n1;
            }
            if let Some(sl) = yaml_f64(prc, "slope") {
                cfg.production.powerlaw_slope = sl;
            }
            if let Some(gt) = yaml_str(prc, "generator_type") {
                cfg.production.generator_type = gt;
            }
            if let Some(dc) = yaml_f64(prc, "D_conversion_factor") {
                cfg.production.d_conversion_factor = dc;
            }
            if let Some(nc) = yaml_f64(prc, "N_conversion_factor") {
                cfg.production.n_conversion_factor = nc;
            }
            if let Some(qf) = yaml_str(prc, "quasimc_file") {
                if let Ok(entries) = load_quasimc_csv(
                    Path::new(&qf),
                    cfg.production.d_conversion_factor,
                    cfg.production.n_conversion_factor,
                ) {
                    cfg.production.quasimc_craters = entries;
                }
                cfg.production.quasimc_file = Some(qf);
            }
            if let Some(pz_json) = yaml_str(prc, "protected_zones_json")
                && let Ok(zones) = serde_json::from_str::<Vec<ProtectedZoneSpec>>(&pz_json)
            {
                cfg.production.protected_zones = zones;
            }
        }

        // Morphology config
        if let Some(mm) = yaml_str(root, "morphology") {
            cfg.morphology.model = MorphologyModelKind::parse(&mm);
        }
        if let Some(mc) = yaml_map_get(root, "morphology_config") {
            if let Some(v) = yaml_bool(mc, "do_rays") {
                cfg.morphology.do_rays = v;
            }
            if let Some(v) = yaml_bool(mc, "do_slope_collapse") {
                cfg.morphology.do_slope_collapse = v;
            }
            if let Some(v) = yaml_bool(mc, "do_subpixel_degradation") {
                cfg.morphology.do_subpixel_degradation = v;
            }
            if let Some(v) = yaml_bool(mc, "conserve_volume") {
                cfg.morphology.conserve_volume = v;
            }
            if let Some(v) = yaml_f64(mc, "ejecta_soften_factor") {
                cfg.morphology.ejecta_soften_factor = v;
            }
            if let Some(v) = yaml_f64(mc, "fe") {
                cfg.morphology.fe = v;
            }
            if let Some(v) = yaml_bool(mc, "save_observed") {
                cfg.counting.save_observed = v;
            }
            if let Some(v) = yaml_bool(mc, "save_emplaced") {
                cfg.counting.save_emplaced = v;
            }
            if let Some(rs) = yaml_map_get(mc, "regolith_sources") {
                if let Some(v) = yaml_bool(rs, "ejecta") {
                    cfg.morphology.regolith_ejecta = v;
                }
                if let Some(v) = yaml_bool(rs, "breccia_lens") {
                    cfg.morphology.regolith_breccia_lens = v;
                }
                if let Some(v) = yaml_bool(rs, "diffusion") {
                    cfg.morphology.regolith_diffusion = v;
                }
                if let Some(v) = yaml_bool(rs, "slope_collapse") {
                    cfg.morphology.regolith_slope_collapse = v;
                }
            }
        }

        Ok(cfg)
    }

    /// Serialize this configuration to canonical `cratermaker.yaml` text.
    pub fn to_yaml_string(&self) -> Result<String> {
        let mut root = YamlHash::new();

        yaml_put_bool(&mut root, "ask_overwrite", self.ask_overwrite);
        yaml_put_str(
            &mut root,
            "counting",
            if self.counting.enabled {
                "depthcount"
            } else {
                "none"
            },
        );
        let mut counting_cfg = YamlHash::new();
        yaml_put_bool(
            &mut counting_cfg,
            "count_superdomain",
            self.counting.count_superdomain,
        );
        yaml_put_f64(
            &mut counting_cfg,
            "d_over_D_cutoff",
            self.counting.d_over_d_cutoff,
        );
        yaml_put_i64(
            &mut counting_cfg,
            "shard_size",
            self.counting.shard_size as i64,
        );
        root.insert(
            Yaml::String("counting_config".into()),
            Yaml::Hash(counting_cfg),
        );

        yaml_put_f64(&mut root, "elapsed_n1", self.elapsed_n1);
        yaml_put_f64(&mut root, "elapsed_time", self.elapsed_time_ma);
        yaml_put_i64(&mut root, "interval", self.interval);
        if let Some(lc) = self.largest_crater {
            yaml_put_f64(&mut root, "largest_crater", lc);
        }

        yaml_put_str(&mut root, "morphology", self.morphology.model.as_str());
        let mut morph_cfg = YamlHash::new();
        yaml_put_bool(
            &mut morph_cfg,
            "conserve_volume",
            self.morphology.conserve_volume,
        );
        yaml_put_bool(&mut morph_cfg, "do_rays", self.morphology.do_rays);
        yaml_put_bool(
            &mut morph_cfg,
            "do_slope_collapse",
            self.morphology.do_slope_collapse,
        );
        yaml_put_bool(
            &mut morph_cfg,
            "do_subpixel_degradation",
            self.morphology.do_subpixel_degradation,
        );
        yaml_put_f64(
            &mut morph_cfg,
            "ejecta_soften_factor",
            self.morphology.ejecta_soften_factor,
        );
        yaml_put_f64(&mut morph_cfg, "fe", self.morphology.fe);
        let mut reg_src = YamlHash::new();
        yaml_put_bool(
            &mut reg_src,
            "breccia_lens",
            self.morphology.regolith_breccia_lens,
        );
        yaml_put_bool(
            &mut reg_src,
            "diffusion",
            self.morphology.regolith_diffusion,
        );
        yaml_put_bool(&mut reg_src, "ejecta", self.morphology.regolith_ejecta);
        yaml_put_bool(
            &mut reg_src,
            "slope_collapse",
            self.morphology.regolith_slope_collapse,
        );
        morph_cfg.insert(
            Yaml::String("regolith_sources".into()),
            Yaml::Hash(reg_src),
        );
        yaml_put_bool(
            &mut morph_cfg,
            "save_emplaced",
            self.counting.save_emplaced,
        );
        yaml_put_bool(
            &mut morph_cfg,
            "save_observed",
            self.counting.save_observed,
        );
        root.insert(
            Yaml::String("morphology_config".into()),
            Yaml::Hash(morph_cfg),
        );

        yaml_put_str(&mut root, "production", self.production.model.as_str());
        let mut prod_cfg = YamlHash::new();
        yaml_put_f64(
            &mut prod_cfg,
            "D_conversion_factor",
            self.production.d_conversion_factor,
        );
        yaml_put_f64(
            &mut prod_cfg,
            "N_conversion_factor",
            self.production.n_conversion_factor,
        );
        yaml_put_str(&mut prod_cfg, "version", &self.production.version);
        if self.production.model == ProductionModelKind::Zahnle {
            yaml_put_str(&mut prod_cfg, "case", &self.production.zahnle_case);
            yaml_put_bool(&mut prod_cfg, "decay", self.production.decay);
            yaml_put_f64(&mut prod_cfg, "nj_15", self.production.nj_15);
        } else if self.production.model == ProductionModelKind::KuiperBelt {
            yaml_put_bool(&mut prod_cfg, "decay", self.production.decay);
        } else if self.production.model == ProductionModelKind::PowerLaw {
            yaml_put_f64(&mut prod_cfg, "N1_coef", self.production.powerlaw_n1);
            yaml_put_f64(&mut prod_cfg, "slope", self.production.powerlaw_slope);
            yaml_put_str(
                &mut prod_cfg,
                "generator_type",
                &self.production.generator_type,
            );
        }
        if let Some(qf) = &self.production.quasimc_file {
            yaml_put_str(&mut prod_cfg, "quasimc_file", qf);
        }
        if !self.production.protected_zones.is_empty()
            && let Ok(pz_json) = serde_json::to_string(&self.production.protected_zones)
        {
            yaml_put_str(&mut prod_cfg, "protected_zones_json", &pz_json);
        }
        root.insert(
            Yaml::String("production_config".into()),
            Yaml::Hash(prod_cfg),
        );

        yaml_put_str(&mut root, "projectile", self.projectile.model.as_str());
        let mut proj_cfg = YamlHash::new();
        yaml_put_bool(&mut proj_cfg, "monte_carlo", self.projectile.monte_carlo);
        yaml_put_f64(&mut proj_cfg, "projectile_density", self.projectile.density);
        if self.projectile.monte_carlo {
            yaml_put_f64(
                &mut proj_cfg,
                "projectile_mean_velocity",
                self.projectile.mean_velocity,
            );
        } else {
            yaml_put_f64(
                &mut proj_cfg,
                "projectile_velocity",
                self.projectile.velocity,
            );
            yaml_put_f64(
                &mut proj_cfg,
                "projectile_angle",
                self.projectile.angle_deg,
            );
            yaml_put_f64(
                &mut proj_cfg,
                "projectile_direction",
                self.projectile.direction_deg,
            );
        }
        root.insert(
            Yaml::String("projectile_config".into()),
            Yaml::Hash(proj_cfg),
        );

        if let Some(rs) = &self.rng_state {
            let mut rng_map = YamlHash::new();
            yaml_put_str(&mut rng_map, "generator", GENERATOR_NAME);
            yaml_put_str(&mut rng_map, "seed", &rs.seed_hex());
            yaml_put_i64(&mut rng_map, "stream", rs.stream as i64);
            if let Ok(wp_i64) = i64::try_from(rs.word_pos) {
                yaml_put_i64(&mut rng_map, "word_pos", wp_i64);
            } else {
                yaml_put_str(&mut rng_map, "word_pos", &rs.word_pos.to_string());
            }
            root.insert(Yaml::String("rng_state".into()), Yaml::Hash(rng_map));
        }

        yaml_put_str(&mut root, "scaling", self.scaling.model.as_str());
        let mut scal_cfg = YamlHash::new();
        yaml_put_f64(&mut scal_cfg, "K1", self.scaling.k1);
        yaml_put_f64(&mut scal_cfg, "Ybar", self.scaling.ybar);
        yaml_put_str(&mut scal_cfg, "material", &self.scaling.material);
        yaml_put_f64(&mut scal_cfg, "mu", self.scaling.mu);
        root.insert(Yaml::String("scaling_config".into()), Yaml::Hash(scal_cfg));

        if let Some(seed) = self.seed {
            yaml_put_i64(&mut root, "seed", seed as i64);
        }
        yaml_put_str(&mut root, "sim_dir", &self.sim_dir.display().to_string());
        if let Some(sc) = self.smallest_crater {
            yaml_put_f64(&mut root, "smallest_crater", sc);
        }

        if self.subsurface.enabled {
            yaml_put_str(&mut root, "subsurface", "composition");
            let mut sub_cfg = YamlHash::new();
            yaml_put_bool(&mut sub_cfg, "enabled", true);
            yaml_put_str(
                &mut sub_cfg,
                "basement_material",
                &self.subsurface.basement_material,
            );
            yaml_put_f64(
                &mut sub_cfg,
                "basement_fragmented",
                self.subsurface.basement_fragmented,
            );
            yaml_put_f64(
                &mut sub_cfg,
                "initial_regolith_m",
                self.subsurface.initial_regolith_m,
            );
            yaml_put_f64(
                &mut sub_cfg,
                "secondary_mixing_factor",
                self.subsurface.secondary_mixing_factor,
            );
            yaml_put_i64(
                &mut sub_cfg,
                "max_layers_per_face",
                self.subsurface.max_layers_per_face as i64,
            );
            yaml_put_f64(
                &mut sub_cfg,
                "min_layer_thickness",
                self.subsurface.min_layer_thickness,
            );
            yaml_put_f64(
                &mut sub_cfg,
                "merge_tolerance",
                self.subsurface.merge_tolerance,
            );
            if let Ok(mj) = serde_json::to_string(&self.subsurface.materials) {
                yaml_put_str(&mut sub_cfg, "materials_json", &mj);
            }
            if !self.subsurface.deposits.is_empty()
                && let Ok(dj) = serde_json::to_string(&self.subsurface.deposits)
            {
                yaml_put_str(&mut sub_cfg, "deposits_json", &dj);
            }
            root.insert(
                Yaml::String("subsurface_config".into()),
                Yaml::Hash(sub_cfg),
            );
        }

        yaml_put_str(&mut root, "surface", self.surface.model.as_str());
        let mut surf_cfg = YamlHash::new();
        match self.surface.model {
            SurfaceModelKind::Icosphere => {
                yaml_put_i64(&mut surf_cfg, "grid_level", self.surface.grid_level as i64);
            }
            SurfaceModelKind::Arbitrary => {
                yaml_put_i64(
                    &mut surf_cfg,
                    "n_face",
                    self.surface.arbitrary_n_face as i64,
                );
            }
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => {
                yaml_put_f64(&mut surf_cfg, "pix", self.surface.pix);
                yaml_put_f64(&mut surf_cfg, "local_radius", self.surface.local_radius);
                surf_cfg.insert(
                    Yaml::String("local_location".into()),
                    Yaml::Array(vec![
                        Yaml::Real(format!("{:?}", self.surface.local_location.0)),
                        Yaml::Real(format!("{:?}", self.surface.local_location.1)),
                    ]),
                );
                yaml_put_f64(
                    &mut surf_cfg,
                    "superdomain_scale_factor",
                    self.surface.superdomain_scale_factor,
                );
                if self.surface.model == SurfaceModelKind::DataSurface {
                    surf_cfg.insert(
                        Yaml::String("dem_file_list".into()),
                        Yaml::Array(
                            self.surface
                                .dem_files
                                .iter()
                                .map(|s| Yaml::String(s.clone()))
                                .collect(),
                        ),
                    );
                    if let Some(sd) = &self.surface.superdomain_dem_file {
                        yaml_put_str(&mut surf_cfg, "superdomain_dem_file", sd);
                    }
                }
            }
        }
        root.insert(Yaml::String("surface_config".into()), Yaml::Hash(surf_cfg));

        yaml_put_str(&mut root, "target", &self.target.name);
        let mut targ_cfg = YamlHash::new();
        yaml_put_f64(&mut targ_cfg, "radius", self.target.radius_m);
        yaml_put_f64(&mut targ_cfg, "mass", self.target.mass_kg);
        yaml_put_str(&mut targ_cfg, "material", &self.target.material);
        yaml_put_str(
            &mut targ_cfg,
            "transition_scale_type",
            &self.target.transition_scale_type,
        );
        yaml_put_f64(&mut targ_cfg, "target_density", self.target.target_density);
        root.insert(Yaml::String("target_config".into()), Yaml::Hash(targ_cfg));

        yaml_put_f64(&mut root, "time", self.time_ma);

        let mut out = String::new();
        let mut emitter = YamlEmitter::new(&mut out);
        emitter
            .dump(&Yaml::Hash(root))
            .map_err(|e| CratermakerError::Storage(format!("YAML emit error: {e}")))?;
        let trimmed = out.strip_prefix("---\n").unwrap_or(&out);
        Ok(format!("{trimmed}\n"))
    }

    /// Atomically write `cratermaker.yaml` to `path` (or `<path>/cratermaker.yaml` if `path` is a directory).
    pub fn save_yaml_file(&self, path: &Path) -> Result<PathBuf> {
        let yaml_path = if path.extension().and_then(|s| s.to_str()) == Some("yaml")
            || path.extension().and_then(|s| s.to_str()) == Some("yml")
        {
            path.to_path_buf()
        } else {
            fs::create_dir_all(path).map_err(|e| {
                CratermakerError::Storage(format!("Failed to create {}: {e}", path.display()))
            })?;
            path.join("cratermaker.yaml")
        };
        if let Some(parent) = yaml_path.parent() {
            fs::create_dir_all(parent).map_err(|e| {
                CratermakerError::Storage(format!("Failed to create {}: {e}", parent.display()))
            })?;
        }
        let content = self.to_yaml_string()?;
        let tmp = yaml_path.with_extension("yaml.tmp");
        fs::write(&tmp, content.as_bytes()).map_err(|e| {
            CratermakerError::Storage(format!("Failed to write {}: {e}", tmp.display()))
        })?;
        fs::rename(&tmp, &yaml_path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to rename {}: {e}", yaml_path.display()))
        })?;
        Ok(yaml_path)
    }
}

/// Parse a Cratermaker Quasi-Monte Carlo CSV file (`name,latitude,longitude,diameter,production_time,...`).
pub fn load_quasimc_csv(
    path: &Path,
    d_conversion_factor: f64,
    n_conversion_factor: f64,
) -> Result<Vec<QuasiMcEntry>> {
    let text = fs::read_to_string(path).map_err(|e| {
        CratermakerError::Storage(format!("Failed to read QuasiMC CSV {}: {e}", path.display()))
    })?;
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let Some(header_line) = lines.next() else {
        return Ok(Vec::new());
    };
    let headers: Vec<String> = header_line
        .split(',')
        .map(|h| h.trim().to_ascii_lowercase())
        .collect();
    let col = |name: &str| headers.iter().position(|h| h == name);

    let i_name = col("name");
    let i_lat = col("latitude").or_else(|| col("lat"));
    let i_lon = col("longitude").or_else(|| col("lon"));
    let i_diam = col("diameter");
    let i_t = col("production_time");
    let i_ts = col("production_time_stdev");
    let i_pd = col("production_d");
    let i_pn = col("production_n");
    let i_pns = col("production_n_stdev");
    let i_seq = col("production_sequence");

    let (Some(i_lat), Some(i_lon), Some(i_diam)) = (i_lat, i_lon, i_diam) else {
        return Err(CratermakerError::InvalidInput(format!(
            "QuasiMC CSV {} must contain latitude, longitude, and diameter columns",
            path.display()
        )));
    };

    let mut entries = Vec::new();
    for line in lines {
        let fields: Vec<&str> = line.split(',').map(str::trim).collect();
        let get_f64 = |idx: Option<usize>| -> Option<f64> {
            idx.and_then(|i| fields.get(i))
                .filter(|s| !s.is_empty())
                .and_then(|s| s.parse::<f64>().ok())
        };
        let get_i64 = |idx: Option<usize>| -> Option<i64> {
            idx.and_then(|i| fields.get(i))
                .filter(|s| !s.is_empty())
                .and_then(|s| s.parse::<i64>().ok())
        };
        let (Some(lat), Some(raw_lon), Some(diam)) =
            (get_f64(Some(i_lat)), get_f64(Some(i_lon)), get_f64(Some(i_diam)))
        else {
            continue;
        };
        let lon = (raw_lon + 180.0).rem_euclid(360.0) - 180.0;
        let name = i_name
            .and_then(|i| fields.get(i))
            .map(|s| (*s).to_string())
            .unwrap_or_default();

        entries.push(QuasiMcEntry {
            name,
            lon_deg: lon,
            lat_deg: lat,
            diameter_m: diam,
            sequence: get_i64(i_seq),
            time_ma: get_f64(i_t),
            time_stdev_ma: get_f64(i_ts),
            prod_d_m: get_f64(i_pd).map(|d| d * d_conversion_factor),
            prod_n_si: get_f64(i_pn).map(|n| n / n_conversion_factor),
            prod_n_stdev_si: get_f64(i_pns).map(|s| s / n_conversion_factor),
        });
    }
    Ok(entries)
}

fn yaml_map_get<'a>(node: &'a Yaml, key: &str) -> Option<&'a Yaml> {
    match node {
        Yaml::Hash(map) => map.get(&Yaml::String(key.to_string())),
        _ => None,
    }
}

fn yaml_str(node: &Yaml, key: &str) -> Option<String> {
    match yaml_map_get(node, key)? {
        Yaml::String(s) => Some(s.clone()),
        Yaml::Integer(i) => Some(i.to_string()),
        Yaml::Real(r) => Some(r.clone()),
        _ => None,
    }
}

fn yaml_bool(node: &Yaml, key: &str) -> Option<bool> {
    match yaml_map_get(node, key)? {
        Yaml::Boolean(b) => Some(*b),
        _ => None,
    }
}

fn yaml_i64(node: &Yaml, key: &str) -> Option<i64> {
    match yaml_map_get(node, key)? {
        Yaml::Integer(i) => Some(*i),
        Yaml::Real(r) => r.parse::<f64>().ok().map(|v| v as i64),
        Yaml::String(s) => s.parse::<i64>().ok(),
        _ => None,
    }
}

fn yaml_u128(node: &Yaml, key: &str) -> Option<u128> {
    match yaml_map_get(node, key)? {
        Yaml::Integer(i) if *i >= 0 => Some(*i as u128),
        Yaml::Real(r) => r.parse::<u128>().ok(),
        Yaml::String(s) => s.parse::<u128>().ok(),
        _ => None,
    }
}

fn yaml_f64(node: &Yaml, key: &str) -> Option<f64> {
    match yaml_map_get(node, key)? {
        Yaml::Real(r) => r.parse::<f64>().ok(),
        Yaml::Integer(i) => Some(*i as f64),
        Yaml::String(s) => s.parse::<f64>().ok(),
        _ => None,
    }
}

fn yaml_pair_f64(node: &Yaml, key: &str) -> Option<(f64, f64)> {
    let Yaml::Array(arr) = yaml_map_get(node, key)? else {
        return None;
    };
    if arr.len() < 2 {
        return None;
    }
    let parse_elem = |y: &Yaml| -> Option<f64> {
        match y {
            Yaml::Real(r) => r.parse::<f64>().ok(),
            Yaml::Integer(i) => Some(*i as f64),
            Yaml::String(s) => s.parse::<f64>().ok(),
            _ => None,
        }
    };
    Some((parse_elem(&arr[0])?, parse_elem(&arr[1])?))
}

fn yaml_str_list(node: &Yaml, key: &str) -> Option<Vec<String>> {
    let Yaml::Array(arr) = yaml_map_get(node, key)? else {
        return None;
    };
    let mut out = Vec::with_capacity(arr.len());
    for item in arr {
        if let Yaml::String(s) = item {
            out.push(s.clone());
        }
    }
    Some(out)
}

fn yaml_put_str(map: &mut YamlHash, key: &str, val: &str) {
    map.insert(
        Yaml::String(key.to_string()),
        Yaml::String(val.to_string()),
    );
}

fn yaml_put_bool(map: &mut YamlHash, key: &str, val: bool) {
    map.insert(Yaml::String(key.to_string()), Yaml::Boolean(val));
}

fn yaml_put_i64(map: &mut YamlHash, key: &str, val: i64) {
    map.insert(Yaml::String(key.to_string()), Yaml::Integer(val));
}

fn yaml_put_f64(map: &mut YamlHash, key: &str, val: f64) {
    let formatted = if val.fract() == 0.0 && val.abs() < 1e15 {
        format!("{val:.1}")
    } else {
        format!("{val}")
    };
    map.insert(Yaml::String(key.to_string()), Yaml::Real(formatted));
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn yaml_roundtrips_and_loads_real_qmc_csv() {
        let mut cfg = SimulationConfig::default();
        cfg.apply_target_defaults("Mars");
        assert_eq!(cfg.target.name, "Mars");
        assert_eq!(cfg.production.model, ProductionModelKind::Neukum);
        assert_eq!(cfg.production.version, "Mars");

        let yaml = cfg.to_yaml_string().expect("emit yaml");
        let parsed = SimulationConfig::from_yaml_str(&yaml).expect("parse yaml");
        assert_eq!(parsed.target.name, "Mars");
        assert_eq!(parsed.production.version, "Mars");
        assert!((parsed.target.radius_m - cfg.target.radius_m).abs() < 1.0);

        // Load real docs/_static/qmc_input.csv if present in workspace
        let qmc_path = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .parent()
            .and_then(Path::parent)
            .map(|r| r.join("docs/_static/qmc_input.csv"));
        if let Some(p) = qmc_path
            && p.is_file()
        {
            let entries = load_quasimc_csv(&p, 1000.0, 1.0e12).expect("load qmc csv");
            assert!(entries.len() >= 50);
            assert_eq!(entries[0].name, "South Pole-Aitken");
            assert!((entries[0].diameter_m - 2.4e6).abs() < 1.0);
        }
    }
}
