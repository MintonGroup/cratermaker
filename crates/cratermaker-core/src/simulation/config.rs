//! Front-end-agnostic configuration model and lossless `cratermaker.yaml` reader/writer
//! for all 8 Cratermaker components.

use crate::counting::depthcount::D_OVER_D_CUTOFF;
use crate::impact::{
    DEFAULT_ASTEROID_DENSITY, DEFAULT_COMET_DENSITY, DEFAULT_GENERIC_DENSITY,
    DEFAULT_GENERIC_VELOCITY, DEFAULT_NOMINAL_ANGLE, DEFAULT_NOMINAL_DIRECTION,
    lookup_asteroid_velocity, lookup_comet_velocity,
};
pub use crate::morphology::basicmoon::RayModel;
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
use crate::scaling::{FinalScaling, lookup_material_params};
use crate::simulation::polygon::RegionShape;
use crate::storage_common::DEFAULT_SHARD_SIZE;
use crate::subsurface::composition::{
    AgeBinConfig, GlassProductionConfig, MaterialSpec, SecondaryMixingParams, TransportMode,
};
use crate::surface::DiffusionModel;
pub use crate::surface::meshgen::MAX_SAFE_GRID_FACES;
use crate::surface::meshgen::{HIRESLOCAL_PIX_THRESHOLD_FACTOR, superdomain_pix};
use crate::target::{
    TransitionScaleType, default_production_model, default_projectile_model, escape_velocity,
    infer_transition_scale_type, lookup_target_entry, surface_gravity,
};
use crate::{CratermakerError, Result};
use serde::de::DeserializeOwned;
use serde::{Deserialize, Serialize};
use std::fs;
use std::path::{Path, PathBuf};
use yaml_rust2::yaml::Hash as YamlHash;
use yaml_rust2::{Yaml, YamlEmitter, YamlLoader};

/// Default zero-porosity bulk density (`kg/m^3`) for custom subsurface materials.
pub const DEFAULT_MATERIAL_DENSITY: f64 = 2800.0;

/// Default thermal conductivity (`W/(m·K)`) for custom subsurface materials.
pub const DEFAULT_MATERIAL_CONDUCTIVITY: f64 = 2.5;

/// Default surface reflectance (`[0, 1]`) for custom subsurface materials.
pub const DEFAULT_MATERIAL_ALBEDO: f64 = 0.15;

/// Default camera focus `(lon_deg, lat_deg)` for [`crate::simulation::Simulation::create_showcase_demo`].
pub const SHOWCASE_DEMO_FOCUS_LONLAT: (f64, f64) = (18.0, 16.0);

/// Default borehole inspection `(lon_deg, lat_deg)` for [`crate::simulation::Simulation::create_showcase_demo`].
pub const SHOWCASE_DEMO_INSPECT_LONLAT: (f64, f64) = (22.0, 18.0);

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
        let (_, _, _, _, density) = lookup_material_params(moon.material).unwrap_or((
            "Soft Rock",
            0.2,
            0.55,
            7.6e6,
            2250.0,
        ));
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
            grid_level: 8,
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
    /// Estimated face count before building the grid.
    pub fn estimated_faces(&self, body_radius_m: f64) -> usize {
        let (total, _, _) = self.estimate_face_breakdown(body_radius_m);
        total.min(usize::MAX as u64) as usize
    }

    /// Estimated `(total_faces, local_faces, superdomain_faces)` using `u64` saturating math so
    /// accidental extreme parameters never overflow `usize`.
    pub fn estimate_face_breakdown(&self, body_radius_m: f64) -> (u64, Option<u64>, Option<u64>) {
        let r_body = body_radius_m.max(1.0);
        match self.model {
            SurfaceModelKind::Icosphere => {
                let gl = self.grid_level.min(24) as u32;
                let pow4 = 4_u64.saturating_pow(gl);
                let nf = 10_u64.saturating_mul(pow4).saturating_add(2);
                (nf, None, None)
            }
            SurfaceModelKind::Arbitrary => ((self.arbitrary_n_face.max(12)) as u64, None, None),
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => {
                let pix = self.pix.max(0.01);
                let loc_r = self
                    .local_radius
                    .max(2.0 * pix)
                    .min(std::f64::consts::PI * r_body);
                let n_grid = (loc_r / pix).floor();
                let local_faces = if n_grid <= 512.0 {
                    let ni = n_grid as i64;
                    let n2 = ni * ni;
                    let mut count = 0_u64;
                    for i in -ni..=ni {
                        let rem = (n2 - i * i).max(0) as f64;
                        let j_max = rem.sqrt().floor() as u64;
                        count = count.saturating_add(2 * j_max + 1);
                    }
                    count.max(1)
                } else {
                    let est = (std::f64::consts::PI * n_grid * n_grid).round();
                    if est >= u64::MAX as f64 {
                        u64::MAX
                    } else {
                        (est as u64).max(1)
                    }
                };

                let super_faces = estimate_superdomain_exterior_faces(
                    pix,
                    loc_r,
                    r_body,
                    self.superdomain_scale_factor,
                    self.superdomain_function_slope,
                    self.superdomain_function_exponent,
                );
                let total = local_faces.saturating_add(super_faces).max(12);
                (total, Some(local_faces), Some(super_faces))
            }
        }
    }

    /// Estimated effective pixel size (`m`) in the primary domain.
    pub fn estimated_pix_m(&self, body_radius_m: f64) -> f64 {
        let r_body = body_radius_m.max(1.0);
        match self.model {
            SurfaceModelKind::Icosphere | SurfaceModelKind::Arbitrary => {
                let (nf, _, _) = self.estimate_face_breakdown(r_body);
                (4.0 * std::f64::consts::PI * r_body * r_body / (nf.max(1) as f64)).sqrt()
            }
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface => self.pix.max(0.01),
        }
    }
}

fn estimate_superdomain_exterior_faces(
    pix: f64,
    loc_r: f64,
    r_body: f64,
    scale_factor: f64,
    explicit_slope: Option<f64>,
    explicit_exponent: Option<f64>,
) -> u64 {
    let pi = std::f64::consts::PI;
    let tau = std::f64::consts::TAU;
    let antipode = pi * r_body;
    if loc_r >= antipode {
        return 0;
    }

    let slope_exp: Option<(f64, f64)> =
        if let (Some(s), Some(e)) = (explicit_slope, explicit_exponent) {
            Some((s.max(0.0), e.max(0.1)))
        } else if scale_factor > 0.0 {
            let max_pix = (scale_factor * pix).max(pix);
            let span = (antipode - loc_r).max(pix);
            Some(((max_pix - pix) / span, 1.0))
        } else {
            None
        };

    let Some((slope, exponent)) = slope_exp else {
        // Default auto-fitted superdomain transitions smoothly from `pix` at `loc_r` to coarse antipodal cells.
        return (((r_body / loc_r.max(1.0)).ln().max(1.0)) * 6_500.0).round() as u64;
    };

    let theta_start = ((loc_r + 0.5 * pix) / r_body).clamp(0.0, pi);
    if theta_start >= pi {
        return 0;
    }

    // Attempt exact ring walk up to 2,048 rings; fall back to 256-bin spherical quadrature if rings are ultra-dense.
    let mut theta = theta_start;
    let mut rings = 0_usize;
    let mut sum = 0_u64;
    while theta < pi && rings < 2048 {
        let arc_d = r_body * theta;
        let pix_loc = superdomain_pix(arc_d, pix, loc_r, slope, exponent).max(0.01);
        if (antipode - arc_d) < pix_loc {
            break;
        }
        let n_phi =
            ((tau * r_body * theta.sin() / pix_loc).round().max(1.0)).min(u64::MAX as f64) as u64;
        sum = sum.saturating_add(n_phi);
        theta += pix_loc / r_body;
        rings += 1;
    }
    if theta >= pi
        || (antipode - r_body * theta)
            <= superdomain_pix(r_body * theta, pix, loc_r, slope, exponent)
    {
        return sum;
    }

    // Continuous midpoint quadrature over `[theta_start, pi]` for extreme uniform/near-uniform superdomains
    let bins = 256_usize;
    let dtheta = (pi - theta_start) / (bins as f64);
    let mut quad = 0.0_f64;
    for k in 0..bins {
        let th = theta_start + (k as f64 + 0.5) * dtheta;
        let arc_d = r_body * th;
        let p_loc = superdomain_pix(arc_d, pix, loc_r, slope, exponent).max(0.01);
        let ring_area = tau * r_body * r_body * th.sin() * dtheta;
        quad += ring_area / (p_loc * p_loc);
    }
    if quad >= u64::MAX as f64 {
        u64::MAX
    } else {
        quad.round().max(0.0) as u64
    }
}

/// Resource severity classification for a proposed surface mesh configuration.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Serialize, Deserialize)]
pub enum GridResourceSeverity {
    /// Comfortable desktop mesh (`< 1.5 GiB` peak RAM and `< 1.2M` faces).
    Nominal,
    /// Medium-to-large desktop mesh (`1.5–6 GiB` peak RAM or `1.2M–5M` faces).
    Moderate,
    /// Heavy desktop mesh (`6–24 GiB` peak RAM or `5M–20M` faces); build may take ~30–120 s.
    Heavy,
    /// Extreme or invalid mesh (`>= 24 GiB` peak RAM, `> 20M` faces, or `pix` below precision limit).
    Extreme,
}

/// Pre-build estimate of mesh topology counts, RAM footprint, and Zarr disk usage for a [`SimulationConfig`].
#[derive(Clone, Debug, PartialEq)]
pub struct GridResourceEstimate {
    /// Total spherical Voronoi faces across the mesh.
    pub total_faces: u64,
    /// Interior local-cap faces (`Some` for `hireslocal` / `datasurface`).
    pub local_faces: Option<u64>,
    /// Exterior variable-resolution superdomain faces (`Some` for `hireslocal` / `datasurface`).
    pub superdomain_faces: Option<u64>,
    /// Estimated Voronoi vertex (node) count (`~2 * total_faces - 4`).
    pub total_nodes: u64,
    /// Estimated Voronoi edge count (`~3 * total_faces - 6`).
    pub total_edges: u64,
    /// Effective primary-domain cell resolution (`m`).
    pub effective_pix_m: f64,
    /// Steady-state RAM (`bytes`) held by `Simulation` + 3D viewport buffers once built.
    pub steady_ram_bytes: u64,
    /// Peak RAM (`bytes`) required during convex-hull / Voronoi / half-edge topology construction.
    pub peak_build_ram_bytes: u64,
    /// Initial disk footprint (`bytes`) for `grid.zarr` + `Interval 0` in `surface.zarr` (zstd-compressed).
    pub initial_disk_bytes: u64,
    /// Incremental disk footprint (`bytes`) added per saved simulation interval in `surface.zarr`.
    pub per_interval_disk_bytes: u64,
    /// True if `pix / target_radius < HIRESLOCAL_PIX_THRESHOLD_FACTOR` on a local mesh.
    pub pix_below_precision_limit: bool,
    /// Minimum allowed `pix` (`m`) when `pix_below_precision_limit` is true.
    pub min_allowed_pix_m: f64,
    /// Overall resource warning tier.
    pub severity: GridResourceSeverity,
}

impl GridResourceEstimate {
    /// Human-readable guidance banner when `severity >= Heavy` or `pix_below_precision_limit`.
    pub fn warning_message(&self) -> Option<String> {
        if self.pix_below_precision_limit {
            return Some(format!(
                "Pixel size is below the f64 spherical precision limit (must be > {:.3} m for this body).",
                self.min_allowed_pix_m
            ));
        }
        if self.total_faces > MAX_SAFE_GRID_FACES {
            return Some(format!(
                "Mesh exceeds the {} face safety limit ({} faces, ~{} peak RAM). Increase pixel size or reduce cap radius.",
                format_element_count(MAX_SAFE_GRID_FACES),
                format_element_count(self.total_faces),
                format_byte_size(self.peak_build_ram_bytes),
            ));
        }
        match self.severity {
            GridResourceSeverity::Nominal | GridResourceSeverity::Moderate => None,
            GridResourceSeverity::Heavy => Some(format!(
                "Large mesh ({} faces, ~{} peak RAM): generation may take a minute — you can cancel at any time.",
                format_element_count(self.total_faces),
                format_byte_size(self.peak_build_ram_bytes),
            )),
            GridResourceSeverity::Extreme => Some(format!(
                "Very large mesh ({} faces, ~{} peak RAM): may exhaust system memory or swap heavily. Consider coarser resolution or HPC.",
                format_element_count(self.total_faces),
                format_byte_size(self.peak_build_ram_bytes),
            )),
        }
    }
}

/// Format a byte count using binary (`KiB` / `MiB` / `GiB` / `TiB` -> `KB` / `MB` / `GB` / `TB`) units.
pub fn format_byte_size(bytes: u64) -> String {
    const KB: f64 = 1024.0;
    const MB: f64 = KB * 1024.0;
    const GB: f64 = MB * 1024.0;
    const TB: f64 = GB * 1024.0;
    let b = bytes as f64;
    if b >= TB {
        format!("{:.2} TB", b / TB)
    } else if b >= GB {
        format!("{:.2} GB", b / GB)
    } else if b >= MB {
        if b >= 100.0 * MB {
            format!("{:.0} MB", b / MB)
        } else {
            format!("{:.1} MB", b / MB)
        }
    } else if b >= KB {
        format!("{:.0} KB", b / KB)
    } else {
        format!("{bytes} B")
    }
}

/// Format a large mesh element count with thousands separators (e.g. `1_310_720` -> `"1,310,720"`).
pub fn format_element_count(n: u64) -> String {
    let s = n.to_string();
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len() + s.len() / 3);
    for (idx, &ch) in bytes.iter().enumerate() {
        if idx > 0 && (bytes.len() - idx).is_multiple_of(3) {
            out.push(',');
        }
        out.push(ch as char);
    }
    out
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

/// What a raster sampled onto the mesh is written to.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum RasterTarget {
    /// Face and node elevation (`m`; rasters in kilometres are converted).
    Elevation,
    /// A named face data layer, created (filled with 0) if it does not exist yet. `long_name` and
    /// `units` are recorded only when the layer is created.
    DataLayer {
        name: String,
        long_name: Option<String>,
        units: Option<String>,
    },
}

/// Sample one or more georeferenced rasters (local paths or http(s)/ftp URLs, which are read in
/// ranges through GDAL's `/vsicurl/`) onto the mesh points inside `region`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RasterApplySpec {
    /// Rasters in order: where they overlap, a later one wins.
    pub sources: Vec<String>,
    pub target: RasterTarget,
    pub region: RegionShape,
    /// Replace the old values (`true`) or add to them (`false`). Points no raster covers keep
    /// their old values either way.
    pub overwrite: bool,
    /// B-spline order of the resampling, 0 (nearest) to 5, as in `scipy.ndimage.map_coordinates`.
    pub resampling_order: u8,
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
            shard_size: DEFAULT_SHARD_SIZE,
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
    #[serde(alias = "richardson")]
    Ctem,
}

impl ScalingModelKind {
    pub const ALL: [ScalingModelKind; 2] = [Self::MonteCarlo, Self::Ctem];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::MonteCarlo => "montecarlo",
            Self::Ctem => "ctem",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "ctem" | "richardson" => Self::Ctem,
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

/// Named Quasi-Monte Carlo crater entry loaded from CSV or configured programmatically.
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

/// Serializable [`ProtectedZone`] specification for configuration persistence.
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
    /// Instantiate the [`ProductionModel`] corresponding to this configuration.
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
    pub diffusion_model: DiffusionModel,
    pub fe: f64,
    pub deg_factor: f64,
    pub deg_rb: f64,
    pub deg_psi_1: f64,
    pub deg_psi_2: f64,
    pub deg_delta: f64,
    pub deg_kv1: f64,
    pub deg_neq1: f64,
    pub deg_eta: f64,
    pub deg_gamma: f64,
    pub deg_beta: f64,
    pub deg_kd1: Option<f64>,
    pub ray_model: RayModel,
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
            diffusion_model: DiffusionModel::default(),
            fe: deg.fe,
            deg_factor: deg.factor,
            deg_rb: deg.rb,
            deg_psi_1: deg.psi_1,
            deg_psi_2: deg.psi_2,
            deg_delta: deg.delta,
            deg_kv1: deg.kv1,
            deg_neq1: deg.neq1,
            deg_eta: deg.eta,
            deg_gamma: deg.gamma,
            deg_beta: deg.beta,
            deg_kd1: deg.kd1,
            ray_model: ray.model,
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
            factor: self.deg_factor,
            kv1: self.deg_kv1,
            neq1: self.deg_neq1,
            eta: self.deg_eta,
            gamma: self.deg_gamma,
            beta: self.deg_beta,
            kd1: self.deg_kd1,
        }
    }

    pub fn ray_params(&self) -> RayParams {
        RayParams {
            model: self.ray_model,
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

/// Run schedule specification (`"time"` vs `"number_density"`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RunScheduleMode {
    Time,
    NumberDensity,
}

impl RunScheduleMode {
    pub const ALL: [RunScheduleMode; 2] = [Self::Time, Self::NumberDensity];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Time => "time",
            Self::NumberDensity => "number_density",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "number_density" | "n_d" | "n>d" => Self::NumberDensity,
            _ => Self::Time,
        }
    }
}

impl std::fmt::Display for RunScheduleMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Subdivision mode for multi-interval simulation runs (`"count"` vs `"time_interval"`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IntervalSubdivisionMode {
    #[default]
    Count,
    TimeInterval,
}

impl IntervalSubdivisionMode {
    pub const ALL: [IntervalSubdivisionMode; 2] = [Self::Count, Self::TimeInterval];

    pub fn as_str(self) -> &'static str {
        match self {
            Self::Count => "count",
            Self::TimeInterval => "time_interval",
        }
    }

    pub fn parse(s: &str) -> Self {
        match s.trim().to_ascii_lowercase().as_str() {
            "time_interval" => Self::TimeInterval,
            _ => Self::Count,
        }
    }
}

impl std::fmt::Display for IntervalSubdivisionMode {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(self.as_str())
    }
}

fn default_time_interval_ma() -> f64 {
    250.0
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct RunScheduleSpec {
    pub mode: RunScheduleMode,
    #[serde(default)]
    pub subdivision: IntervalSubdivisionMode,
    pub time_start_ma: f64,
    pub time_end_ma: f64,
    /// Reference diameter `D` (`m`) for `N > D` mode (default `1000.0` m = `1 km`).
    pub d_ref_m: f64,
    /// Starting cumulative density `N(>D_ref)` per `10^6 km^2`.
    pub n_start_per_1e6km2: f64,
    /// Ending cumulative density `N(>D_ref)` per `10^6 km^2`.
    pub n_end_per_1e6km2: f64,
    pub ninterval: usize,
    /// Equal step duration (`Ma`) when `subdivision == IntervalSubdivisionMode::TimeInterval`.
    #[serde(default = "default_time_interval_ma")]
    pub time_interval_ma: f64,
}

impl Default for RunScheduleSpec {
    fn default() -> Self {
        Self {
            mode: RunScheduleMode::Time,
            subdivision: IntervalSubdivisionMode::Count,
            time_start_ma: 3800.0,
            time_end_ma: 0.0,
            d_ref_m: 1000.0,
            n_start_per_1e6km2: 10_000.0,
            n_end_per_1e6km2: 0.0,
            ninterval: 10,
            time_interval_ma: 250.0,
        }
    }
}

impl RunScheduleSpec {
    /// Resolve monotonically decreasing `(time_start_ma, time_end_ma)` interval pairs using `model`.
    pub fn resolve_intervals(&self, model: &ProductionModel) -> Result<Vec<(f64, f64)>> {
        if self.subdivision == IntervalSubdivisionMode::TimeInterval {
            let (t_start, t_end) = match self.mode {
                RunScheduleMode::Time => {
                    if !(self.time_start_ma > self.time_end_ma && self.time_end_ma >= 0.0) {
                        return Err(CratermakerError::InvalidInput(format!(
                            "Start time ({}) must be > end time ({}) >= 0",
                            self.time_start_ma, self.time_end_ma
                        )));
                    }
                    (self.time_start_ma, self.time_end_ma)
                }
                RunScheduleMode::NumberDensity => {
                    if !(self.n_start_per_1e6km2 > self.n_end_per_1e6km2
                        && self.n_end_per_1e6km2 >= 0.0)
                    {
                        return Err(CratermakerError::InvalidInput(format!(
                            "Start N ({}) must be > end N ({}) >= 0",
                            self.n_start_per_1e6km2, self.n_end_per_1e6km2
                        )));
                    }
                    let d_m = self.d_ref_m.max(1.0);
                    let t0 = model.age_from_d_n(d_m, self.n_start_per_1e6km2 * 1.0e-12)?;
                    let t1 = if self.n_end_per_1e6km2 <= 0.0 {
                        0.0
                    } else {
                        model.age_from_d_n(d_m, self.n_end_per_1e6km2 * 1.0e-12)?
                    };
                    (t0, t1.max(0.0))
                }
            };

            let dt = self.time_interval_ma;
            if !(dt > 0.0 && dt.is_finite()) {
                return Err(CratermakerError::InvalidInput(
                    "Time interval (Ma) must be positive".into(),
                ));
            }
            let span = t_start - t_end;
            if span <= 0.0 {
                return Err(CratermakerError::InvalidInput(
                    "Resolved time span must be greater than zero".into(),
                ));
            }
            let n = ((span / dt).ceil() as usize).max(1);
            return Ok((0..n)
                .filter_map(|k| {
                    let t0 = (t_start - (k as f64) * dt).max(t_end);
                    let t1 = if k + 1 == n {
                        t_end
                    } else {
                        (t_start - ((k + 1) as f64) * dt).max(t_end)
                    };
                    (t0 > t1).then_some((t0, t1))
                })
                .collect());
        }

        let n = self.ninterval.max(1);
        match self.mode {
            RunScheduleMode::Time => {
                if !(self.time_start_ma > self.time_end_ma && self.time_end_ma >= 0.0) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "Start time ({}) must be > end time ({}) >= 0",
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
                        "Start N ({}) must be > end N ({}) >= 0",
                        self.n_start_per_1e6km2, self.n_end_per_1e6km2
                    )));
                }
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

/// Single-interval population draw specification (`populate` action).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct PopulateSpec {
    pub mode: RunScheduleMode,
    pub time_start_ma: f64,
    pub time_end_ma: f64,
    /// Reference diameter `D` (`m`) for `N > D` mode (default `1000.0` m = `1 km`).
    pub d_ref_m: f64,
    /// Cumulative crater density `N(>D)` per `10^6 km^2` to sample and apply.
    pub n_per_1e6km2: f64,
}

impl Default for PopulateSpec {
    fn default() -> Self {
        Self {
            mode: RunScheduleMode::NumberDensity,
            time_start_ma: 3500.0,
            time_end_ma: 0.0,
            d_ref_m: 1000.0,
            n_per_1e6km2: 1_000.0,
        }
    }
}

impl PopulateSpec {
    /// Convert this `Populate` draw specification into its equivalent production function
    /// `(time_start_ma, time_end_ma)` sampling window.
    pub fn resolve_time_span(&self, model: &ProductionModel) -> Result<(f64, f64)> {
        match self.mode {
            RunScheduleMode::Time => {
                if !(self.time_start_ma > self.time_end_ma && self.time_end_ma >= 0.0) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "Start time ({}) must be > end time ({}) >= 0",
                        self.time_start_ma, self.time_end_ma
                    )));
                }
                Ok((self.time_start_ma, self.time_end_ma))
            }
            RunScheduleMode::NumberDensity => {
                if !(self.n_per_1e6km2 > 0.0 && self.n_per_1e6km2.is_finite()) {
                    return Err(CratermakerError::InvalidInput(
                        "Cumulative count N must be > 0".into(),
                    ));
                }
                let age = model.age_from_d_n(self.d_ref_m.max(1.0), self.n_per_1e6km2 * 1.0e-12)?;
                Ok((age, 0.0))
            }
        }
    }
}

/// Manual single-crater emplacement specification (`emplace_crater`).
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
    /// Estimate mesh element counts, steady/peak RAM, and Zarr disk space for the current target
    /// and surface parameters without allocating or building the mesh.
    pub fn estimate_grid_resources(&self) -> GridResourceEstimate {
        const MODERATE_RAM_BYTES: u64 = 3 * 512 * 1024 * 1024; // 1.5 GiB
        const HEAVY_RAM_BYTES: u64 = 6 * 1024 * 1024 * 1024; // 6 GiB
        const EXTREME_RAM_BYTES: u64 = 24 * 1024 * 1024 * 1024; // 24 GiB
        const MODERATE_FACES: u64 = 1_200_000;
        const HEAVY_FACES: u64 = 5_000_000;
        const EXTREME_FACES: u64 = 20_000_000;
        const ZARR_META_OVERHEAD_BYTES: u64 = 64 * 1024;

        let r_body = self.target.radius_m.max(1.0);
        let (total_faces, local_faces, superdomain_faces) =
            self.surface.estimate_face_breakdown(r_body);
        let effective_pix_m = self.surface.estimated_pix_m(r_body);

        let is_icosphere = self.surface.model == SurfaceModelKind::Icosphere;
        let is_local_model = matches!(
            self.surface.model,
            SurfaceModelKind::HiResLocal | SurfaceModelKind::DataSurface
        );

        let min_allowed_pix_m = HIRESLOCAL_PIX_THRESHOLD_FACTOR * r_body;
        let pix_below_precision_limit = is_local_model && self.surface.pix < min_allowed_pix_m;

        let total_nodes = if is_icosphere {
            let gl = self.surface.grid_level.min(24) as u32;
            20_u64.saturating_mul(4_u64.saturating_pow(gl))
        } else {
            total_faces.saturating_mul(2).saturating_sub(4)
        };
        let total_edges = if is_icosphere {
            let gl = self.surface.grid_level.min(24) as u32;
            30_u64.saturating_mul(4_u64.saturating_pow(gl))
        } else {
            total_faces.saturating_mul(3).saturating_sub(6)
        };

        let max_face_nodes: u64 = if is_icosphere { 6 } else { 8 };
        let max_node_faces: u64 = if is_icosphere { 3 } else { 4 };

        // 1. `SurfaceGrid` arrays (nodes, faces, and 6 UGRID connectivity arrays)
        let grid_ram = total_nodes
            .saturating_mul(40 + 8 * max_node_faces)
            .saturating_add(total_faces.saturating_mul(56 + 24 * max_face_nodes))
            .saturating_add(total_edges.saturating_mul(32));

        // 2. `Simulation` state (`face_area_m2`, `WeightedIndex`, `edge_length_m`, `edge_face_distance_m`,
        //    `SphericalKDTree`, `face_elevation`, `node_elevation`, `regolith_thickness`, `crater_tags`,
        //    optional `local_region`, and optional `CompositionStack`)
        let mut sim_ram = total_faces
            .saturating_mul(88)
            .saturating_add(total_nodes.saturating_mul(8))
            .saturating_add(total_edges.saturating_mul(16));
        if let Some(lf) = local_faces {
            sim_ram = sim_ram.saturating_add(lf.saturating_mul(48));
        }
        if self.subsurface.enabled {
            let n_mat = (self.subsurface.materials.len().max(1)) as u64;
            sim_ram = sim_ram.saturating_add(total_faces.saturating_mul(72 + 8 * n_mat));
        }

        // 3. 3D viewport render mesh (`wgpu` vertex/index/scalar buffers)
        let render_ram = total_nodes
            .saturating_mul(28)
            .saturating_add(total_faces.saturating_mul(36));

        let steady_ram_bytes = grid_ram.saturating_add(sim_ram).saturating_add(render_ram);

        // 4. Peak temporary memory during convex hull / Voronoi / half-edge bucket sort
        let build_scratch = total_faces
            .saturating_mul(16 * max_face_nodes)
            .saturating_add(total_nodes.saturating_mul(if is_icosphere { 16 } else { 48 }));
        let peak_build_ram_bytes = steady_ram_bytes.saturating_add(build_scratch);

        // 5. Disk space (`grid.zarr` + `surface.zarr` zstd-compressed intervals)
        let raw_grid_bytes = total_nodes
            .saturating_mul(16)
            .saturating_add(total_faces.saturating_mul(8 * max_face_nodes))
            .saturating_add(local_faces.unwrap_or(0).saturating_mul(48));
        let compressed_grid_bytes = ((raw_grid_bytes as f64) * 0.58) as u64;

        let raw_interval_bytes = total_faces
            .saturating_mul(if self.subsurface.enabled { 60 } else { 28 })
            .saturating_add(total_nodes.saturating_mul(8));
        let per_interval_disk_bytes = (((raw_interval_bytes as f64) * 0.55) as u64).max(4096);

        let initial_disk_bytes = compressed_grid_bytes
            .saturating_add(per_interval_disk_bytes)
            .saturating_add(ZARR_META_OVERHEAD_BYTES);

        let severity = if pix_below_precision_limit
            || total_faces > MAX_SAFE_GRID_FACES
            || total_faces >= EXTREME_FACES
            || peak_build_ram_bytes >= EXTREME_RAM_BYTES
        {
            GridResourceSeverity::Extreme
        } else if total_faces >= HEAVY_FACES || peak_build_ram_bytes >= HEAVY_RAM_BYTES {
            GridResourceSeverity::Heavy
        } else if total_faces >= MODERATE_FACES || peak_build_ram_bytes >= MODERATE_RAM_BYTES {
            GridResourceSeverity::Moderate
        } else {
            GridResourceSeverity::Nominal
        };

        GridResourceEstimate {
            total_faces,
            local_faces,
            superdomain_faces,
            total_nodes,
            total_edges,
            effective_pix_m,
            steady_ram_bytes,
            peak_build_ram_bytes,
            initial_disk_bytes,
            per_interval_disk_bytes,
            pix_below_precision_limit,
            min_allowed_pix_m,
            severity,
        }
    }

    /// Construct the fast multi-interval lunar showcase preset configuration in `sim_dir`.
    pub fn showcase_demo(sim_dir: PathBuf) -> Self {
        const SHOWCASE_GRID_LEVEL: usize = 5;
        const SHOWCASE_INITIAL_REGOLITH_M: f64 = 8.0;
        const SHOWCASE_SMALLEST_CRATER_M: f64 = 130_000.0;
        const SHOWCASE_PZ_LON_DEG: f64 = -14.0;
        const SHOWCASE_PZ_LAT_DEG: f64 = -8.0;
        const SHOWCASE_PZ_RADIUS_M: f64 = 180_000.0;
        const SHOWCASE_PZ_MAX_DIAM_M: f64 = 250_000.0;
        const SHOWCASE_PZ_STANDOFF_RADII: f64 = 2.0;

        let mut cfg = Self {
            sim_dir,
            ..Self::default()
        };
        cfg.surface.grid_level = SHOWCASE_GRID_LEVEL;
        cfg.subsurface.enabled = true;
        cfg.subsurface.initial_regolith_m = SHOWCASE_INITIAL_REGOLITH_M;
        cfg.smallest_crater = Some(SHOWCASE_SMALLEST_CRATER_M);
        cfg.production.protected_zones.push(ProtectedZoneSpec {
            lon_deg: SHOWCASE_PZ_LON_DEG,
            lat_deg: SHOWCASE_PZ_LAT_DEG,
            radius_m: SHOWCASE_PZ_RADIUS_M,
            max_diameter_m: SHOWCASE_PZ_MAX_DIAM_M,
            standoff_radii: SHOWCASE_PZ_STANDOFF_RADII,
            time_start_ma: None,
            time_end_ma: None,
        });
        cfg
    }

    /// Set the projectile population model and update default impactor density and velocity
    /// for `self.target.name`.
    pub fn set_projectile_population(&mut self, model: ProjectileModelKind) {
        self.projectile.model = model;
        match model {
            ProjectileModelKind::Asteroids => {
                self.projectile.density = DEFAULT_ASTEROID_DENSITY;
                let v =
                    lookup_asteroid_velocity(&self.target.name).unwrap_or(DEFAULT_GENERIC_VELOCITY);
                self.projectile.mean_velocity = v;
                self.projectile.velocity = v;
            }
            ProjectileModelKind::Comets => {
                self.projectile.density = DEFAULT_COMET_DENSITY;
                let v =
                    lookup_comet_velocity(&self.target.name).unwrap_or(DEFAULT_GENERIC_VELOCITY);
                self.projectile.mean_velocity = v;
                self.projectile.velocity = v;
            }
            ProjectileModelKind::Generic => {
                self.projectile.density = DEFAULT_GENERIC_DENSITY;
                self.projectile.mean_velocity = DEFAULT_GENERIC_VELOCITY;
                self.projectile.velocity = DEFAULT_GENERIC_VELOCITY;
            }
        }
    }

    /// Set the crater scaling model and update nominal enlargement/exponent defaults for the current target.
    pub fn set_scaling_model(&mut self, model: ScalingModelKind) {
        self.scaling.model = model;
        let g = self.target.gravity();
        let tst = self.target.parsed_transition_type();
        let res = match model {
            ScalingModelKind::MonteCarlo => FinalScaling::montecarlo(g, tst, None),
            ScalingModelKind::Ctem => FinalScaling::ctem(g, tst, None),
        };
        if let Ok(fs) = res {
            self.scaling.simple_enlargement = fs.simple_enlargement;
            self.scaling.complex_enlargement = fs.complex_enlargement;
            self.scaling.final_exp = fs.final_exp;
        }
    }

    /// Apply Cratermaker's *Principle of Reasonable Defaults* when selecting a target body
    /// (`Target` -> `Scaling`, `Projectile`, `Production`).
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

        let proj_kind = match default_projectile_model(&self.target.name) {
            Some("asteroids") => ProjectileModelKind::Asteroids,
            Some("comets") => ProjectileModelKind::Comets,
            _ => ProjectileModelKind::Generic,
        };
        self.set_projectile_population(proj_kind);

        if let Some((prod_name, version)) = default_production_model(&self.target.name, false, None)
        {
            self.production.model = ProductionModelKind::parse(prod_name);
            self.production.version = version.to_string();
            self.production.generator_type = match self.production.model {
                ProductionModelKind::Neukum if !version.eq_ignore_ascii_case("projectile") => {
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
        if let Some(seed_node) = yaml_map_get(root, "seed") {
            if matches!(seed_node, Yaml::Null) {
                cfg.seed = None;
            } else if let Some(seed) = yaml_i64(root, "seed")
                && seed >= 0
            {
                cfg.seed = Some(seed as u64);
            }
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
        if let Some(sub_node) = yaml_map_get(root, "subsurface") {
            match sub_node {
                Yaml::Null => cfg.subsurface.enabled = false,
                Yaml::String(sub_name) => {
                    cfg.subsurface.enabled =
                        !sub_name.eq_ignore_ascii_case("none") && !sub_name.trim().is_empty();
                }
                Yaml::Array(arr) => {
                    cfg.subsurface.enabled = !arr.is_empty();
                }
                _ => {}
            }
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
            if let Some(ej) = yaml_str(subc, "ejecta_material") {
                cfg.subsurface.ejecta_material = Some(ej);
            } else if matches!(yaml_map_get(subc, "ejecta_material"), Some(Yaml::Null)) {
                cfg.subsurface.ejecta_material = None;
            }
            if let Some(br) = yaml_str(subc, "breccia_material") {
                cfg.subsurface.breccia_material = Some(br);
            } else if matches!(yaml_map_get(subc, "breccia_material"), Some(Yaml::Null)) {
                cfg.subsurface.breccia_material = None;
            }
            if let Some(tm_s) = yaml_str(subc, "transport_mode")
                && let Ok(tm) = TransportMode::parse(&tm_s)
            {
                cfg.subsurface.transport_mode = tm;
            }
            if let Some(smf) = yaml_f64(subc, "secondary_mixing_factor") {
                cfg.subsurface.secondary_mixing_factor = smf;
            }
            if let Some(smp) =
                yaml_deserialize_field::<SecondaryMixingParams>(subc, "secondary_mixing_params")
            {
                cfg.subsurface.secondary_mixing_params = smp;
            }
            if let Some(abc) = yaml_deserialize_field::<AgeBinConfig>(subc, "age_bin_config") {
                cfg.subsurface.age_bin_config = Some(abc);
            } else if matches!(yaml_map_get(subc, "age_bin_config"), Some(Yaml::Null)) {
                cfg.subsurface.age_bin_config = None;
            }
            if let Some(gps) =
                yaml_deserialize_field::<Vec<GlassProductionConfig>>(subc, "glass_productions")
            {
                cfg.subsurface.glass_productions = gps;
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
            if let Some(mats) = yaml_deserialize_field::<Vec<MaterialSpec>>(subc, "materials") {
                cfg.subsurface.materials = mats;
            } else if let Some(json_str) = yaml_str(subc, "materials_json")
                && let Ok(mats) = serde_json::from_str::<Vec<MaterialSpec>>(&json_str)
            {
                cfg.subsurface.materials = mats;
            }
            if let Some(deps) =
                yaml_deserialize_field::<Vec<SubsurfaceDepositSpec>>(subc, "deposits")
            {
                cfg.subsurface.deposits = deps;
            } else if let Some(json_str) = yaml_str(subc, "deposits_json")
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
            if let Some(so) = yaml_bool(cc, "save_observed") {
                cfg.counting.save_observed = so;
            }
            if let Some(se) = yaml_bool(cc, "save_emplaced") {
                cfg.counting.save_emplaced = se;
            }
            if let Some(co) =
                yaml_f64(cc, "d_over_D_cutoff").or_else(|| yaml_f64(cc, "d_over_d_cutoff"))
            {
                cfg.counting.d_over_d_cutoff = co;
            }
            if let Some(ss) = yaml_i64(cc, "shard_size") {
                cfg.counting.shard_size = ss.max(1) as usize;
            }
        }

        // Projectile config
        if let Some(pm) = yaml_str(root, "projectile") {
            cfg.set_projectile_population(ProjectileModelKind::parse(&pm));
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
            } else if matches!(yaml_map_get(pc, "projectile_location"), Some(Yaml::Null)) {
                cfg.projectile.location = None;
            }
            if let Some(dens) = yaml_f64(pc, "projectile_density") {
                cfg.projectile.density = dens;
            }
        }

        // Scaling config
        if let Some(sm) = yaml_str(root, "scaling") {
            cfg.set_scaling_model(ScalingModelKind::parse(&sm));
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
            if let Some(se) = yaml_f64(sc, "simple_enlargement") {
                cfg.scaling.simple_enlargement = se;
            }
            if let Some(ce) = yaml_f64(sc, "complex_enlargement") {
                cfg.scaling.complex_enlargement = ce;
            }
            if let Some(fe) = yaml_f64(sc, "final_exp") {
                cfg.scaling.final_exp = fe;
            }
            if let Some(dtr) = yaml_f64(sc, "transition_diameter_override") {
                cfg.scaling.transition_diameter_override = Some(dtr);
            } else if matches!(
                yaml_map_get(sc, "transition_diameter_override"),
                Some(Yaml::Null)
            ) {
                cfg.scaling.transition_diameter_override = None;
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
            if let Some(qmc_inline) =
                yaml_deserialize_field::<Vec<QuasiMcEntry>>(prc, "quasimc_craters")
            {
                cfg.production.quasimc_craters = qmc_inline;
            }
            if let Some(qf) = yaml_str(prc, "quasimc_file") {
                if cfg.production.quasimc_craters.is_empty()
                    && let Ok(entries) = load_quasimc_csv(
                        Path::new(&qf),
                        cfg.production.d_conversion_factor,
                        cfg.production.n_conversion_factor,
                    )
                {
                    cfg.production.quasimc_craters = entries;
                }
                cfg.production.quasimc_file = Some(qf);
            }
            if let Some(zones) =
                yaml_deserialize_field::<Vec<ProtectedZoneSpec>>(prc, "protected_zones")
            {
                cfg.production.protected_zones = zones;
            } else if let Some(pz_json) = yaml_str(prc, "protected_zones_json")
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
            if let Some(v) = yaml_f64(mc, "critical_slope_angle")
                .or_else(|| yaml_f64(mc, "critical_slope_angle_deg"))
            {
                cfg.morphology.critical_slope_angle_deg = v;
            }
            let diffusion_angle = yaml_f64(mc, "diffusion_critical_slope_angle");
            if let Some(name) = yaml_str(mc, "diffusion_model") {
                cfg.morphology.diffusion_model = DiffusionModel::from_name(&name, diffusion_angle)?;
            } else if diffusion_angle.is_some() {
                cfg.morphology.diffusion_model =
                    DiffusionModel::from_name("transport_length", diffusion_angle)?;
            }
            if let Some(v) = yaml_f64(mc, "fe") {
                cfg.morphology.fe = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_factor") {
                cfg.morphology.deg_factor = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_rb") {
                cfg.morphology.deg_rb = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_psi_1") {
                cfg.morphology.deg_psi_1 = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_psi_2") {
                cfg.morphology.deg_psi_2 = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_delta") {
                cfg.morphology.deg_delta = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_kv1") {
                cfg.morphology.deg_kv1 = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_neq1") {
                cfg.morphology.deg_neq1 = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_eta") {
                cfg.morphology.deg_eta = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_gamma") {
                cfg.morphology.deg_gamma = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_beta") {
                cfg.morphology.deg_beta = v;
            }
            if let Some(v) = yaml_f64(mc, "deg_kd1") {
                cfg.morphology.deg_kd1 = Some(v);
            } else if matches!(yaml_map_get(mc, "deg_kd1"), Some(Yaml::Null)) {
                cfg.morphology.deg_kd1 = None;
            }
            if let Some(v) = yaml_str(mc, "ray_model") {
                let rm = RayModel::parse(&v)?;
                let defaults = RayParams::for_model(rm);
                cfg.morphology.ray_model = rm;
                cfg.morphology.ray_nmax = defaults.nmax;
                cfg.morphology.ray_npatt = defaults.npatt;
                cfg.morphology.ray_reduction = defaults.reduction;
                cfg.morphology.ray_p = defaults.p;
                cfg.morphology.ray_q = defaults.q;
            }
            if let Some(v) = yaml_i64(mc, "ray_nmax") {
                cfg.morphology.ray_nmax = v.max(0) as usize;
            }
            if let Some(v) = yaml_i64(mc, "ray_npatt") {
                cfg.morphology.ray_npatt = v.max(0) as usize;
            }
            if let Some(v) = yaml_f64(mc, "ray_reduction") {
                cfg.morphology.ray_reduction = v;
            }
            if let Some(v) = yaml_f64(mc, "ray_p") {
                cfg.morphology.ray_p = v;
            }
            if let Some(v) = yaml_i64(mc, "ray_q") {
                cfg.morphology.ray_q = v as i32;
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

    /// Serialize this configuration to canonical, lossless `cratermaker.yaml` text.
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
        yaml_put_bool(
            &mut counting_cfg,
            "save_emplaced",
            self.counting.save_emplaced,
        );
        yaml_put_bool(
            &mut counting_cfg,
            "save_observed",
            self.counting.save_observed,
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

        // Morphology
        yaml_put_str(&mut root, "morphology", self.morphology.model.as_str());
        let mut morph_cfg = YamlHash::new();
        yaml_put_bool(
            &mut morph_cfg,
            "conserve_volume",
            self.morphology.conserve_volume,
        );
        yaml_put_f64(
            &mut morph_cfg,
            "critical_slope_angle",
            self.morphology.critical_slope_angle_deg,
        );
        yaml_put_str(
            &mut morph_cfg,
            "diffusion_model",
            self.morphology.diffusion_model.as_str(),
        );
        if let Some(angle) = self.morphology.diffusion_model.critical_slope_angle() {
            yaml_put_f64(&mut morph_cfg, "diffusion_critical_slope_angle", angle);
        }
        yaml_put_f64(&mut morph_cfg, "deg_beta", self.morphology.deg_beta);
        yaml_put_f64(&mut morph_cfg, "deg_delta", self.morphology.deg_delta);
        yaml_put_f64(&mut morph_cfg, "deg_eta", self.morphology.deg_eta);
        yaml_put_f64(&mut morph_cfg, "deg_factor", self.morphology.deg_factor);
        yaml_put_f64(&mut morph_cfg, "deg_gamma", self.morphology.deg_gamma);
        if let Some(kd1) = self.morphology.deg_kd1 {
            yaml_put_f64(&mut morph_cfg, "deg_kd1", kd1);
        }
        yaml_put_f64(&mut morph_cfg, "deg_kv1", self.morphology.deg_kv1);
        yaml_put_f64(&mut morph_cfg, "deg_neq1", self.morphology.deg_neq1);
        yaml_put_f64(&mut morph_cfg, "deg_psi_1", self.morphology.deg_psi_1);
        yaml_put_f64(&mut morph_cfg, "deg_psi_2", self.morphology.deg_psi_2);
        yaml_put_f64(&mut morph_cfg, "deg_rb", self.morphology.deg_rb);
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
        yaml_put_str(
            &mut morph_cfg,
            "ray_model",
            self.morphology.ray_model.as_str(),
        );
        yaml_put_i64(&mut morph_cfg, "ray_nmax", self.morphology.ray_nmax as i64);
        yaml_put_i64(
            &mut morph_cfg,
            "ray_npatt",
            self.morphology.ray_npatt as i64,
        );
        yaml_put_f64(&mut morph_cfg, "ray_p", self.morphology.ray_p);
        yaml_put_i64(&mut morph_cfg, "ray_q", self.morphology.ray_q as i64);
        yaml_put_f64(
            &mut morph_cfg,
            "ray_reduction",
            self.morphology.ray_reduction,
        );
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
        morph_cfg.insert(Yaml::String("regolith_sources".into()), Yaml::Hash(reg_src));
        yaml_put_bool(&mut morph_cfg, "save_emplaced", self.counting.save_emplaced);
        yaml_put_bool(&mut morph_cfg, "save_observed", self.counting.save_observed);
        root.insert(
            Yaml::String("morphology_config".into()),
            Yaml::Hash(morph_cfg),
        );

        // Production
        yaml_put_str(&mut root, "production", self.production.model.as_str());
        let mut prod_cfg = YamlHash::new();
        yaml_put_f64(
            &mut prod_cfg,
            "D_conversion_factor",
            self.production.d_conversion_factor,
        );
        yaml_put_f64(&mut prod_cfg, "N1_coef", self.production.powerlaw_n1);
        yaml_put_f64(
            &mut prod_cfg,
            "N_conversion_factor",
            self.production.n_conversion_factor,
        );
        yaml_put_str(&mut prod_cfg, "case", &self.production.zahnle_case);
        yaml_put_bool(&mut prod_cfg, "decay", self.production.decay);
        yaml_put_str(
            &mut prod_cfg,
            "generator_type",
            &self.production.generator_type,
        );
        yaml_put_f64(&mut prod_cfg, "nj_15", self.production.nj_15);
        yaml_put_f64(&mut prod_cfg, "slope", self.production.powerlaw_slope);
        yaml_put_str(&mut prod_cfg, "version", &self.production.version);
        if let Some(qf) = &self.production.quasimc_file {
            yaml_put_str(&mut prod_cfg, "quasimc_file", qf);
        }
        if !self.production.quasimc_craters.is_empty() && self.production.quasimc_file.is_none() {
            yaml_put_serialized(
                &mut prod_cfg,
                "quasimc_craters",
                &self.production.quasimc_craters,
            )?;
        }
        if !self.production.protected_zones.is_empty() {
            yaml_put_serialized(
                &mut prod_cfg,
                "protected_zones",
                &self.production.protected_zones,
            )?;
        }
        root.insert(
            Yaml::String("production_config".into()),
            Yaml::Hash(prod_cfg),
        );

        // Projectile
        yaml_put_str(&mut root, "projectile", self.projectile.model.as_str());
        let mut proj_cfg = YamlHash::new();
        yaml_put_bool(&mut proj_cfg, "monte_carlo", self.projectile.monte_carlo);
        yaml_put_f64(&mut proj_cfg, "projectile_angle", self.projectile.angle_deg);
        yaml_put_f64(&mut proj_cfg, "projectile_density", self.projectile.density);
        yaml_put_f64(
            &mut proj_cfg,
            "projectile_direction",
            self.projectile.direction_deg,
        );
        if let Some((lon, lat)) = self.projectile.location {
            yaml_put_pair_f64(&mut proj_cfg, "projectile_location", (lon, lat));
        }
        yaml_put_f64(
            &mut proj_cfg,
            "projectile_mean_velocity",
            self.projectile.mean_velocity,
        );
        yaml_put_f64(
            &mut proj_cfg,
            "projectile_velocity",
            self.projectile.velocity,
        );
        root.insert(
            Yaml::String("projectile_config".into()),
            Yaml::Hash(proj_cfg),
        );

        // RNG state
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

        // Scaling
        yaml_put_str(&mut root, "scaling", self.scaling.model.as_str());
        let mut scal_cfg = YamlHash::new();
        yaml_put_f64(&mut scal_cfg, "K1", self.scaling.k1);
        yaml_put_f64(&mut scal_cfg, "Ybar", self.scaling.ybar);
        yaml_put_f64(
            &mut scal_cfg,
            "complex_enlargement",
            self.scaling.complex_enlargement,
        );
        yaml_put_f64(&mut scal_cfg, "final_exp", self.scaling.final_exp);
        yaml_put_str(&mut scal_cfg, "material", &self.scaling.material);
        yaml_put_f64(&mut scal_cfg, "mu", self.scaling.mu);
        yaml_put_f64(
            &mut scal_cfg,
            "simple_enlargement",
            self.scaling.simple_enlargement,
        );
        if let Some(dtr) = self.scaling.transition_diameter_override {
            yaml_put_f64(&mut scal_cfg, "transition_diameter_override", dtr);
        }
        root.insert(Yaml::String("scaling_config".into()), Yaml::Hash(scal_cfg));

        match self.seed {
            Some(seed) => yaml_put_i64(&mut root, "seed", seed as i64),
            None => {
                root.insert(Yaml::String("seed".into()), Yaml::Null);
            }
        }
        yaml_put_str(&mut root, "sim_dir", &self.sim_dir.display().to_string());
        if let Some(sc) = self.smallest_crater {
            yaml_put_f64(&mut root, "smallest_crater", sc);
        }

        // Subsurface (native YAML sequences of maps for `materials` and `deposits`)
        if self.subsurface.enabled {
            yaml_put_str(&mut root, "subsurface", "composition");
        }
        let mut sub_cfg = YamlHash::new();
        yaml_put_bool(&mut sub_cfg, "enabled", self.subsurface.enabled);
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
        if let Some(ref ej) = self.subsurface.ejecta_material {
            yaml_put_str(&mut sub_cfg, "ejecta_material", ej);
        }
        if let Some(ref br) = self.subsurface.breccia_material {
            yaml_put_str(&mut sub_cfg, "breccia_material", br);
        }
        let tm_str = match self.subsurface.transport_mode {
            TransportMode::InvertedStratigraphy => "inverted_stratigraphy",
            TransportMode::WellMixed => "well_mixed",
        };
        yaml_put_str(&mut sub_cfg, "transport_mode", tm_str);
        yaml_put_f64(
            &mut sub_cfg,
            "secondary_mixing_factor",
            self.subsurface.secondary_mixing_factor,
        );
        yaml_put_serialized(
            &mut sub_cfg,
            "secondary_mixing_params",
            &self.subsurface.secondary_mixing_params,
        )?;
        if let Some(ref abc) = self.subsurface.age_bin_config {
            yaml_put_serialized(&mut sub_cfg, "age_bin_config", abc)?;
        }
        if !self.subsurface.glass_productions.is_empty() {
            yaml_put_serialized(
                &mut sub_cfg,
                "glass_productions",
                &self.subsurface.glass_productions,
            )?;
        }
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
        yaml_put_serialized(&mut sub_cfg, "materials", &self.subsurface.materials)?;
        if !self.subsurface.deposits.is_empty() {
            yaml_put_serialized(&mut sub_cfg, "deposits", &self.subsurface.deposits)?;
        }
        root.insert(
            Yaml::String("subsurface_config".into()),
            Yaml::Hash(sub_cfg),
        );

        // Surface
        yaml_put_str(&mut root, "surface", self.surface.model.as_str());
        let mut surf_cfg = YamlHash::new();
        yaml_put_i64(&mut surf_cfg, "grid_level", self.surface.grid_level as i64);
        yaml_put_i64(
            &mut surf_cfg,
            "n_face",
            self.surface.arbitrary_n_face as i64,
        );
        yaml_put_f64(&mut surf_cfg, "pix", self.surface.pix);
        yaml_put_f64(&mut surf_cfg, "local_radius", self.surface.local_radius);
        yaml_put_pair_f64(&mut surf_cfg, "local_location", self.surface.local_location);
        if (self.surface.superdomain_scale_factor - (-1.0)).abs() > f64::EPSILON {
            yaml_put_f64(
                &mut surf_cfg,
                "superdomain_scale_factor",
                self.surface.superdomain_scale_factor,
            );
        }
        if let Some(slope) = self.surface.superdomain_function_slope {
            yaml_put_f64(&mut surf_cfg, "superdomain_function_slope", slope);
        }
        if let Some(exp) = self.surface.superdomain_function_exponent {
            yaml_put_f64(&mut surf_cfg, "superdomain_function_exponent", exp);
        }
        if !self.surface.dem_files.is_empty() {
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
        }
        if let Some(ref sd) = self.surface.superdomain_dem_file {
            yaml_put_str(&mut surf_cfg, "superdomain_dem_file", sd);
        }
        root.insert(Yaml::String("surface_config".into()), Yaml::Hash(surf_cfg));

        // Target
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

/// Split a single RFC 4180 CSV line into trimmed fields, honoring `"..."` quoted fields
/// (including commas inside quotes and escaped `""` double-quotes).
fn parse_csv_fields(line: &str) -> Vec<String> {
    let mut fields = Vec::new();
    let mut chars = line.chars().peekable();

    loop {
        while matches!(chars.peek(), Some(' ' | '\t')) {
            chars.next();
        }
        if chars.peek() == Some(&'"') {
            chars.next();
            let mut val = String::new();
            while let Some(ch) = chars.next() {
                if ch == '"' {
                    if chars.peek() == Some(&'"') {
                        chars.next();
                        val.push('"');
                    } else {
                        break;
                    }
                } else {
                    val.push(ch);
                }
            }
            fields.push(val.trim().to_string());
            while let Some(ch) = chars.next() {
                if ch == ',' {
                    if chars.peek().is_none() {
                        fields.push(String::new());
                        return fields;
                    }
                    break;
                }
            }
            if chars.peek().is_none() {
                break;
            }
        } else {
            let mut val = String::new();
            let mut hit_comma = false;
            for ch in chars.by_ref() {
                if ch == ',' {
                    hit_comma = true;
                    break;
                }
                val.push(ch);
            }
            fields.push(val.trim().to_string());
            if !hit_comma {
                break;
            }
            if chars.peek().is_none() {
                fields.push(String::new());
                break;
            }
        }
    }
    fields
}

/// Parse a Cratermaker Quasi-Monte Carlo CSV file (`name,latitude,longitude,diameter,production_time,...`).
pub fn load_quasimc_csv(
    path: &Path,
    d_conversion_factor: f64,
    n_conversion_factor: f64,
) -> Result<Vec<QuasiMcEntry>> {
    let text = fs::read_to_string(path).map_err(|e| {
        CratermakerError::Storage(format!(
            "Failed to read QuasiMC CSV {}: {e}",
            path.display()
        ))
    })?;
    load_quasimc_csv_str(&text, path, d_conversion_factor, n_conversion_factor)
}

fn load_quasimc_csv_str(
    text: &str,
    source_path: &Path,
    d_conversion_factor: f64,
    n_conversion_factor: f64,
) -> Result<Vec<QuasiMcEntry>> {
    let mut lines = text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'));
    let Some(header_line) = lines.next() else {
        return Ok(Vec::new());
    };
    let headers: Vec<String> = parse_csv_fields(header_line)
        .into_iter()
        .map(|h| h.to_ascii_lowercase())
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
            source_path.display()
        )));
    };

    let mut entries = Vec::new();
    for line in lines {
        let fields = parse_csv_fields(line);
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
        let (Some(lat), Some(raw_lon), Some(diam)) = (
            get_f64(Some(i_lat)),
            get_f64(Some(i_lon)),
            get_f64(Some(i_diam)),
        ) else {
            continue;
        };
        let lon = (raw_lon + 180.0).rem_euclid(360.0) - 180.0;
        let name = i_name
            .and_then(|i| fields.get(i))
            .cloned()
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

fn serde_value_to_yaml(val: &serde_json::Value) -> Yaml {
    match val {
        serde_json::Value::Null => Yaml::Null,
        serde_json::Value::Bool(b) => Yaml::Boolean(*b),
        serde_json::Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                Yaml::Integer(i)
            } else if let Some(u) = n.as_u64() {
                match i64::try_from(u) {
                    Ok(i) => Yaml::Integer(i),
                    Err(_) => Yaml::Real(u.to_string()),
                }
            } else if let Some(f) = n.as_f64() {
                Yaml::Real(format_yaml_f64(f))
            } else {
                Yaml::Null
            }
        }
        serde_json::Value::String(s) => Yaml::String(s.clone()),
        serde_json::Value::Array(arr) => Yaml::Array(arr.iter().map(serde_value_to_yaml).collect()),
        serde_json::Value::Object(map) => {
            let mut hash = YamlHash::new();
            for (k, v) in map {
                hash.insert(Yaml::String(k.clone()), serde_value_to_yaml(v));
            }
            Yaml::Hash(hash)
        }
    }
}

fn yaml_to_serde_value(node: &Yaml) -> serde_json::Value {
    match node {
        Yaml::Null | Yaml::BadValue => serde_json::Value::Null,
        Yaml::Boolean(b) => serde_json::Value::Bool(*b),
        Yaml::Integer(i) => serde_json::Value::Number((*i).into()),
        Yaml::Real(r) => r
            .parse::<f64>()
            .ok()
            .and_then(serde_json::Number::from_f64)
            .map(serde_json::Value::Number)
            .unwrap_or_else(|| serde_json::Value::String(r.clone())),
        Yaml::String(s) => serde_json::Value::String(s.clone()),
        Yaml::Array(arr) => serde_json::Value::Array(arr.iter().map(yaml_to_serde_value).collect()),
        Yaml::Hash(map) => {
            let mut obj = serde_json::Map::new();
            for (k, v) in map {
                let key = match k {
                    Yaml::String(s) => s.clone(),
                    Yaml::Integer(i) => i.to_string(),
                    Yaml::Real(r) => r.clone(),
                    Yaml::Boolean(b) => b.to_string(),
                    _ => continue,
                };
                obj.insert(key, yaml_to_serde_value(v));
            }
            serde_json::Value::Object(obj)
        }
        Yaml::Alias(_) => serde_json::Value::Null,
    }
}

fn yaml_put_serialized<T: Serialize>(map: &mut YamlHash, key: &str, value: &T) -> Result<()> {
    let v = serde_json::to_value(value)?;
    map.insert(Yaml::String(key.to_string()), serde_value_to_yaml(&v));
    Ok(())
}

fn yaml_deserialize_field<T: DeserializeOwned>(node: &Yaml, key: &str) -> Option<T> {
    let field = yaml_map_get(node, key)?;
    if matches!(field, Yaml::Null) {
        return None;
    }
    serde_json::from_value(yaml_to_serde_value(field)).ok()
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
    map.insert(Yaml::String(key.to_string()), Yaml::String(val.to_string()));
}

fn yaml_put_bool(map: &mut YamlHash, key: &str, val: bool) {
    map.insert(Yaml::String(key.to_string()), Yaml::Boolean(val));
}

fn yaml_put_i64(map: &mut YamlHash, key: &str, val: i64) {
    map.insert(Yaml::String(key.to_string()), Yaml::Integer(val));
}

fn format_yaml_f64(val: f64) -> String {
    if val.fract() == 0.0 && val.abs() < 1e15 {
        format!("{val:.1}")
    } else {
        format!("{val}")
    }
}

fn yaml_put_f64(map: &mut YamlHash, key: &str, val: f64) {
    map.insert(
        Yaml::String(key.to_string()),
        Yaml::Real(format_yaml_f64(val)),
    );
}

fn yaml_put_pair_f64(map: &mut YamlHash, key: &str, pair: (f64, f64)) {
    map.insert(
        Yaml::String(key.to_string()),
        Yaml::Array(vec![
            Yaml::Real(format_yaml_f64(pair.0)),
            Yaml::Real(format_yaml_f64(pair.1)),
        ]),
    );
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

    #[test]
    fn lossless_yaml_roundtrip_all_components_ctem_and_quoted_qmc() {
        // Verify ScalingModelKind::Ctem canonical string and "richardson" alias
        assert_eq!(ScalingModelKind::Ctem.as_str(), "ctem");
        assert_eq!(ScalingModelKind::parse("ctem"), ScalingModelKind::Ctem);
        assert_eq!(
            ScalingModelKind::parse("richardson"),
            ScalingModelKind::Ctem
        );
        let deser_ctem: ScalingModelKind = serde_json::from_str("\"ctem\"").unwrap();
        let deser_rich: ScalingModelKind = serde_json::from_str("\"richardson\"").unwrap();
        assert_eq!(deser_ctem, ScalingModelKind::Ctem);
        assert_eq!(deser_rich, ScalingModelKind::Ctem);

        // Verify canonical Display identifiers on schedule enums
        assert_eq!(RunScheduleMode::Time.to_string(), "time");
        assert_eq!(RunScheduleMode::NumberDensity.to_string(), "number_density");
        assert_eq!(IntervalSubdivisionMode::Count.to_string(), "count");
        assert_eq!(
            IntervalSubdivisionMode::TimeInterval.to_string(),
            "time_interval"
        );

        let cfg = SimulationConfig {
            sim_dir: PathBuf::from("/tmp/test_sim_roundtrip"),
            ask_overwrite: true,
            seed: None,
            rng_state: Some(
                RngState::from_parts(
                    GENERATOR_NAME,
                    "0102030405060708090a0b0c0d0e0f101112131415161718191a1b1c1d1e1f20",
                    3,
                    98765,
                )
                .unwrap(),
            ),
            interval: 7,
            time_ma: 2450.5,
            elapsed_time_ma: 1349.5,
            elapsed_n1: 42.25,
            smallest_crater: Some(850.0),
            largest_crater: Some(950_000.0),
            target: TargetConfig {
                name: "Europa".to_string(),
                radius_m: 1560.8e3,
                mass_kg: 4.798574e22,
                material: "Ice".to_string(),
                transition_scale_type: "ice".to_string(),
                target_density: 920.0,
            },
            surface: SurfaceConfig {
                model: SurfaceModelKind::DataSurface,
                grid_level: 6,
                pix: 75.0,
                local_location: (-42.5, 19.25),
                local_radius: 35_000.0,
                superdomain_scale_factor: 120.0,
                superdomain_function_slope: Some(0.085),
                superdomain_function_exponent: Some(1.12),
                dem_files: vec!["tile_a.tif".to_string(), "tile_b.tif".to_string()],
                superdomain_dem_file: Some("global_dem.tif".to_string()),
                arbitrary_n_face: 55_000,
            },
            subsurface: SubsurfaceConfig {
                enabled: true,
                materials: vec![
                    MaterialSpec {
                        name: "ice_shell".to_string(),
                        bulk_density: 920.0,
                        conductivity: 2.2,
                        albedo: 0.65,
                        flow: false,
                        track_age: false,
                    },
                    MaterialSpec {
                        name: "ejecta_blanket".to_string(),
                        bulk_density: 850.0,
                        conductivity: 1.1,
                        albedo: 0.72,
                        flow: false,
                        track_age: true,
                    },
                ],
                basement_material: "ice_shell".to_string(),
                basement_fragmented: 0.15,
                initial_regolith_m: 3.5,
                ejecta_material: Some("ejecta_blanket".to_string()),
                breccia_material: Some("ice_shell".to_string()),
                transport_mode: TransportMode::WellMixed,
                secondary_mixing_factor: 0.25,
                secondary_mixing_params: SecondaryMixingParams {
                    max_frac: 0.06,
                    d_min: 0.005,
                    h_ratio: 0.09,
                    kp1: 0.31,
                },
                age_bin_config: Some(AgeBinConfig::new(3000.0, 0.0, 100.0).unwrap()),
                glass_productions: vec![GlassProductionConfig {
                    material_id: 1,
                    glass_fraction: 0.08,
                    onset_radius_ratio: 5.0,
                    shock_radius_ratio: 1.6,
                    melt_energy: 3.1e6,
                    source_material_id: Some(0),
                    min_crater_distance: Some(1000.0),
                    max_crater_distance: Some(500_000.0),
                    crater_name: Some("Pwyll".to_string()),
                    emplace_interior_melt: true,
                    track_age: true,
                }],
                max_layers_per_face: 48,
                min_layer_thickness: 2e-4,
                merge_tolerance: 5e-3,
                deposits: vec![SubsurfaceDepositSpec {
                    label: "Cryovolcanic Unit".to_string(),
                    material_name: "ejecta_blanket".to_string(),
                    thickness_m: 45.0,
                    fragmented: 0.2,
                    age_ma: Some(1800.0),
                    add_to_surface_elevation: true,
                    shape: RegionShape::SphericalPolygon {
                        vertices_lonlat: vec![(-10.0, -5.0), (10.0, -5.0), (0.0, 12.0)],
                    },
                }],
            },
            counting: CountingConfig {
                enabled: true,
                count_superdomain: true,
                save_observed: false,
                save_emplaced: true,
                d_over_d_cutoff: 0.032,
                shard_size: 25,
            },
            projectile: ProjectileConfig {
                model: ProjectileModelKind::Comets,
                monte_carlo: true,
                mean_velocity: 26_500.0,
                velocity: 21_200.0,
                angle_deg: 37.5,
                direction_deg: 128.0,
                location: Some((14.2, -33.8)),
                density: 950.0,
            },
            scaling: ScalingConfig {
                model: ScalingModelKind::Ctem,
                material: "Ice".to_string(),
                k1: 0.18,
                mu: 0.52,
                ybar: 1.2e6,
                simple_enlargement: 0.86,
                complex_enlargement: 1.07,
                final_exp: 0.165,
                transition_diameter_override: Some(3_400.0),
            },
            production: ProductionConfig {
                model: ProductionModelKind::Zahnle,
                version: "Europa".to_string(),
                zahnle_case: "B".to_string(),
                decay: false,
                nj_15: 2.4e-7,
                powerlaw_n1: 1.2e-4,
                powerlaw_slope: -2.8,
                generator_type: "projectile".to_string(),
                d_conversion_factor: 500.0,
                n_conversion_factor: 1.0e10,
                quasimc_file: None,
                quasimc_craters: vec![QuasiMcEntry {
                    name: "Pwyll".to_string(),
                    lon_deg: -88.6,
                    lat_deg: -25.2,
                    diameter_m: 45_000.0,
                    sequence: Some(1),
                    time_ma: Some(50.0),
                    time_stdev_ma: Some(10.0),
                    prod_d_m: None,
                    prod_n_si: None,
                    prod_n_stdev_si: None,
                }],
                protected_zones: vec![ProtectedZoneSpec {
                    lon_deg: -88.6,
                    lat_deg: -25.2,
                    radius_m: 60_000.0,
                    max_diameter_m: 20_000.0,
                    standoff_radii: 2.5,
                    time_start_ma: Some(500.0),
                    time_end_ma: Some(10.0),
                }],
            },
            morphology: MorphologyConfig {
                model: MorphologyModelKind::BasicMoon,
                do_rays: false,
                do_slope_collapse: false,
                do_subpixel_degradation: false,
                conserve_volume: false,
                ejecta_soften_factor: 0.65,
                critical_slope_angle_deg: 29.5,
                diffusion_model: DiffusionModel::TransportLength {
                    critical_slope_angle: 35.5,
                },
                fe: 75.0,
                deg_factor: 1.45,
                deg_rb: 1200.0,
                deg_psi_1: 1.8,
                deg_psi_2: 2.1,
                deg_delta: 0.42,
                deg_kv1: 0.33,
                deg_neq1: 0.08,
                deg_eta: 1.9,
                deg_gamma: 2.35,
                deg_beta: 1.75,
                deg_kd1: Some(2.5e-3),
                ray_model: RayModel::Minton19,
                ray_nmax: 24,
                ray_npatt: 12,
                ray_reduction: 0.45,
                ray_p: 3.5,
                ray_q: 7,
                regolith_ejecta: false,
                regolith_breccia_lens: true,
                regolith_diffusion: false,
                regolith_slope_collapse: true,
            },
        };

        let yaml = cfg.to_yaml_string().expect("emit lossless yaml");
        // Verify native YAML sequences are emitted instead of legacy *_json strings
        assert!(!yaml.contains("materials_json"));
        assert!(!yaml.contains("deposits_json"));
        assert!(!yaml.contains("protected_zones_json"));
        assert!(yaml.contains("scaling: ctem"));
        assert!(yaml.contains("ray_model: Minton19"));

        let rt = SimulationConfig::from_yaml_str(&yaml).expect("parse lossless yaml");
        assert_eq!(rt.morphology.ray_model, RayModel::Minton19);

        // Minimal YAML specifying only ray_model should populate that model's published defaults.
        let min_yaml = "morphology_config:\n  ray_model: minton19\n";
        let min_cfg = SimulationConfig::from_yaml_str(min_yaml).expect("parse minimal ray_model");
        assert_eq!(min_cfg.morphology.ray_model, RayModel::Minton19);
        assert_eq!(min_cfg.morphology.ray_nmax, 16);
        assert_eq!(min_cfg.morphology.ray_npatt, 1);
        assert_eq!(rt.seed, None);
        assert_eq!(rt.rng_state, cfg.rng_state);
        assert_eq!(rt.target, cfg.target);
        assert_eq!(rt.surface, cfg.surface);
        assert_eq!(rt.counting, cfg.counting);
        assert_eq!(rt.projectile, cfg.projectile);
        assert_eq!(rt.scaling, cfg.scaling);
        assert_eq!(rt.production, cfg.production);
        assert_eq!(rt.morphology, cfg.morphology);
        assert_eq!(rt.subsurface.enabled, cfg.subsurface.enabled);
        assert_eq!(rt.subsurface.transport_mode, TransportMode::WellMixed);
        assert_eq!(
            rt.subsurface.ejecta_material,
            cfg.subsurface.ejecta_material
        );
        assert_eq!(
            rt.subsurface.breccia_material,
            cfg.subsurface.breccia_material
        );
        assert_eq!(
            rt.subsurface.secondary_mixing_params,
            cfg.subsurface.secondary_mixing_params
        );
        assert_eq!(rt.subsurface.age_bin_config, cfg.subsurface.age_bin_config);
        assert_eq!(
            rt.subsurface.glass_productions,
            cfg.subsurface.glass_productions
        );
        assert_eq!(rt.subsurface.deposits, cfg.subsurface.deposits);
        assert_eq!(rt.subsurface.materials.len(), 2);

        // Verify legacy *_json fallback + "richardson" alias still parse cleanly
        let legacy_yaml = format!(
            "scaling: richardson\n\
             production_config:\n\
             \x20 protected_zones_json: '{}'\n\
             subsurface: composition\n\
             subsurface_config:\n\
             \x20 materials_json: '{}'\n\
             \x20 deposits_json: '{}'\n",
            serde_json::to_string(&cfg.production.protected_zones).unwrap(),
            serde_json::to_string(&cfg.subsurface.materials).unwrap(),
            serde_json::to_string(&cfg.subsurface.deposits).unwrap(),
        );
        let legacy = SimulationConfig::from_yaml_str(&legacy_yaml).expect("parse legacy yaml");
        assert_eq!(legacy.scaling.model, ScalingModelKind::Ctem);
        assert_eq!(
            legacy.production.protected_zones,
            cfg.production.protected_zones
        );
        assert_eq!(legacy.subsurface.deposits, cfg.subsurface.deposits);
        assert_eq!(legacy.subsurface.materials.len(), 2);
        assert_eq!(legacy.subsurface.materials[0].name, "ice_shell");

        // Verify quoted CSV fields in load_quasimc_csv
        let csv_sample = "name,latitude,longitude,diameter,production_time\n\
                          \"Basin, North\",12.5,-45.0,120000.0,3850.0\n\
                          \"\"\"Quoted\"\" Rim, East\",-8.25,210.0,64000.0,3200.0\n";
        let qmc = load_quasimc_csv_str(csv_sample, Path::new("mem.csv"), 1000.0, 1e12).unwrap();
        assert_eq!(qmc.len(), 2);
        assert_eq!(qmc[0].name, "Basin, North");
        assert!((qmc[0].diameter_m - 120_000.0).abs() < 1e-6);
        assert_eq!(qmc[1].name, "\"Quoted\" Rim, East");
        assert!((qmc[1].lon_deg - (-150.0)).abs() < 1e-6);

        // Verify set_projectile_population updates velocity and density for target
        let mut pcfg = SimulationConfig::default();
        pcfg.apply_target_defaults("Moon");
        pcfg.set_projectile_population(ProjectileModelKind::Comets);
        assert_eq!(pcfg.projectile.model, ProjectileModelKind::Comets);
        assert!((pcfg.projectile.density - DEFAULT_COMET_DENSITY).abs() < 1e-9);
    }

    #[test]
    fn grid_resource_estimator_tracks_models_subsurface_and_extreme_inputs() {
        let mut cfg = SimulationConfig::default();
        cfg.surface.model = SurfaceModelKind::Icosphere;
        cfg.surface.grid_level = 5;
        cfg.subsurface.enabled = false;
        let est_base = cfg.estimate_grid_resources();
        assert_eq!(est_base.total_faces, 10_242);
        assert_eq!(est_base.total_nodes, 20_480);
        assert_eq!(est_base.total_edges, 30_720);
        assert_eq!(est_base.severity, GridResourceSeverity::Nominal);
        assert!(est_base.warning_message().is_none());

        cfg.subsurface.enabled = true;
        let est_sub = cfg.estimate_grid_resources();
        assert!(est_sub.steady_ram_bytes > est_base.steady_ram_bytes);
        assert!(est_sub.per_interval_disk_bytes > est_base.per_interval_disk_bytes);

        // Icosphere level 12 exceeds MAX_SAFE_GRID_FACES
        cfg.surface.grid_level = 12;
        let est_l12 = cfg.estimate_grid_resources();
        assert!(est_l12.total_faces > MAX_SAFE_GRID_FACES);
        assert_eq!(est_l12.severity, GridResourceSeverity::Extreme);
        assert!(est_l12.warning_message().is_some());

        // HiResLocal normal vs accidental extreme typo (must never overflow or panic)
        cfg.surface.model = SurfaceModelKind::HiResLocal;
        cfg.surface.pix = 250.0;
        cfg.surface.local_radius = 10_000.0;
        let est_local = cfg.estimate_grid_resources();
        let loc = est_local.local_faces.expect("local_faces populated");
        let sup = est_local
            .superdomain_faces
            .expect("superdomain_faces populated");
        assert_eq!(est_local.total_faces, loc + sup);
        assert!(loc > 4_000 && sup > 100);

        cfg.surface.pix = 1.0;
        cfg.surface.local_radius = 500_000.0;
        let est_typo = cfg.estimate_grid_resources();
        assert!(est_typo.total_faces > MAX_SAFE_GRID_FACES);
        assert_eq!(est_typo.severity, GridResourceSeverity::Extreme);
        assert!(est_typo.warning_message().is_some());

        cfg.surface.pix = 0.01;
        let est_sub_prec = cfg.estimate_grid_resources();
        assert!(est_sub_prec.pix_below_precision_limit);
        assert_eq!(est_sub_prec.severity, GridResourceSeverity::Extreme);
        assert!(!format_byte_size(est_typo.peak_build_ram_bytes).is_empty());
        assert!(!format_element_count(est_typo.total_faces).is_empty());
    }
}
