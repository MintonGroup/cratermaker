//! Configuration types, material specs, and crater event metadata for subsurface stratigraphy.

use super::physics::abramov_melt_fraction;
use crate::{CratermakerError, Result};
use serde::{Deserialize, Serialize};

/// Default bulk density (`kg/m^3`) for a tracked subsurface material.
pub const DEFAULT_MATERIAL_DENSITY: f64 = 2800.0;
/// Default thermal conductivity (`W/(m K)`) for a tracked subsurface material.
pub const DEFAULT_MATERIAL_CONDUCTIVITY: f64 = 2.5;
/// Default normal albedo (`[0, 1]`) for a tracked subsurface material.
pub const DEFAULT_MATERIAL_ALBEDO: f64 = 0.15;
/// Default fragmented-fraction threshold defining contiguous surficial regolith.
pub const DEFAULT_REGOLITH_THRESHOLD: f64 = 0.5;
/// Default fraction of excavated impact melt quenched into distal glass spherules (Huang et al., 2018).
pub const DEFAULT_GLASS_FRACTION: f64 = 0.05;
/// Default minimum ejecta landing distance (`r / R`) for newly formed glass spherules (Huang et al., 2018).
pub const DEFAULT_GLASS_ONSET_RADIUS_RATIO: f64 = 10.0;
/// Default shock-destruction radius multiple (`r_shock / r_melt`, >5 GPa Zone III; Huang et al., 2018).
pub const DEFAULT_SHOCK_RADIUS_RATIO: f64 = 1.5;
/// Default specific melting energy (`J/kg`) in Abramov et al. (2012) melt scaling.
pub const DEFAULT_MELT_ENERGY_J_KG: f64 = 3.4e6;
/// Default surface sampling depth (m) for age-tracked regolith/glass distributions.
pub const DEFAULT_AGE_SAMPLE_DEPTH_M: f64 = 0.10;
/// Default Gaussian kernel bandwidth `sigma` (Ma) for smoothed age probability density curves.
pub const DEFAULT_AGE_SIGMA_MA: f64 = 50.0;
/// Default number of evaluation points on smoothed age probability density curves.
pub const DEFAULT_AGE_PDF_POINTS: usize = 601;
/// Default primary crater excavation depth-to-diameter ratio (`z_exc / D`).
pub const DEFAULT_EXCAVATION_RATIO: f64 = 0.1;
/// Default secondary-crater / ballistic-sedimentation mixing scale factor.
pub const DEFAULT_SECONDARY_MIXING_FACTOR: f64 = 0.1;
/// Default maximum number of explicit layers retained per [`super::column::FaceColumn`] before compression.
pub const DEFAULT_MAX_LAYERS_PER_FACE: usize = 64;
/// Default minimum explicit layer thickness (m) before automatic merging into the adjacent layer.
pub const DEFAULT_MIN_LAYER_THICKNESS_M: f64 = 1.0e-4;
/// Default L1 composition/fragmentation tolerance below which adjacent layers merge automatically.
pub const DEFAULT_MERGE_TOLERANCE_M: f64 = 1.0e-3;

/// Stateless XXH3-64 hash mapping a `u64` seed to a uniform `f64` in `[0.0, 1.0)`.
///
/// Replaces per-face PRNG key-schedule setup for single-draw Poisson overturning.
#[inline]
pub(super) fn hash_unit_f64(seed: u64) -> f64 {
    let z = xxhash_rust::xxh3::xxh3_64(&seed.to_le_bytes());
    ((z >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
}

pub(super) fn default_albedo() -> f64 {
    DEFAULT_MATERIAL_ALBEDO
}

/// Metadata describing a tracked material in a [`super::stack::CompositionStack`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MaterialSpec {
    /// Unique material identifier (e.g. `"anorthosite"`, `"basalt"`, `"impact glass"`).
    pub name: String,
    /// Bulk density (`kg/m^3`).
    pub bulk_density: f64,
    /// Thermal conductivity (`W/(m K)`).
    pub conductivity: f64,
    /// Optical normal albedo in `[0.0, 1.0]`.
    #[serde(default = "default_albedo")]
    pub albedo: f64,
    /// Whether this material represents a fluid/lava flow unit.
    pub flow: bool,
    /// Whether emplacement ages of this material are tracked in [`AgeBinConfig`] histograms.
    pub track_age: bool,
}

impl MaterialSpec {
    /// Construct a [`MaterialSpec`] with standard silicate crust defaults.
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            bulk_density: DEFAULT_MATERIAL_DENSITY,
            conductivity: DEFAULT_MATERIAL_CONDUCTIVITY,
            albedo: default_albedo(),
            flow: false,
            track_age: false,
        }
    }
}

/// How excavated cavity material is mapped to deposited ejecta faces.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TransportMode {
    /// All excavated cavity material is homogenized into a single bulk ejecta composition.
    WellMixed,
    /// Cumulative volume-matched inverted stratigraphy: inner/deep cavity material maps to
    /// distal ejecta (and rays), while outer/shallow cavity material maps to proximal rim ejecta.
    /// The mapping is applied within azimuthal sectors of matching volume share, so ejecta lands
    /// on the side of the crater it was excavated from.
    InvertedStratigraphy,
}

impl Default for MaterialSpec {
    fn default() -> Self {
        Self::new("default")
    }
}

impl TransportMode {
    /// Parse a transport mode identifier (`"inverted_stratigraphy"` / `"maxwell_z"` / `"well_mixed"`).
    pub fn parse(mode: &str) -> Result<Self> {
        match mode.to_lowercase().as_str() {
            "inverted_stratigraphy" | "maxwell_z" | "inverted" => Ok(Self::InvertedStratigraphy),
            "well_mixed" | "mixed" => Ok(Self::WellMixed),
            other => Err(CratermakerError::InvalidInput(format!(
                "Unknown transport mode {other:?}; expected 'maxwell_z'/'inverted_stratigraphy' or 'well_mixed'"
            ))),
        }
    }
}

/// Age-binning grid for age-tracked materials (e.g. Huang et al., 2018: 50 Ma bins over 3 Ga).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
pub struct AgeBinConfig {
    /// Oldest lookback age edge (Ma, e.g. 3000.0).
    pub time_start: f64,
    /// Youngest lookback age edge (Ma, e.g. 0.0).
    pub time_end: f64,
    /// Width of each age bin (Ma, e.g. 50.0).
    pub bin_width: f64,
}

impl AgeBinConfig {
    pub fn new(time_start: f64, time_end: f64, bin_width: f64) -> Result<Self> {
        if !time_start.is_finite()
            || !time_end.is_finite()
            || !bin_width.is_finite()
            || bin_width <= 0.0
        {
            return Err(CratermakerError::InvalidInput(
                "time_start, time_end must be finite and bin_width must be positive".into(),
            ));
        }
        if time_start <= time_end {
            return Err(CratermakerError::InvalidInput(
                "time_start (oldest age, Ma) must be greater than time_end (youngest age, Ma)"
                    .into(),
            ));
        }
        Ok(Self {
            time_start,
            time_end,
            bin_width,
        })
    }

    pub fn n_bins(&self) -> usize {
        ((self.time_start - self.time_end) / self.bin_width)
            .ceil()
            .max(1.0) as usize
    }

    /// Map lookback age (Ma) to bin index `0..n_bins` (bin 0 = youngest `[time_end, time_end + bin_width)`).
    pub fn bin_index(&self, age_ma: f64) -> Option<u16> {
        if !age_ma.is_finite() || age_ma < self.time_end || age_ma > self.time_start {
            return None;
        }
        let n = self.n_bins();
        let idx = ((age_ma - self.time_end) / self.bin_width).floor() as isize;
        let clamped = idx.clamp(0, (n as isize) - 1) as usize;
        u16::try_from(clamped).ok()
    }

    pub fn bin_centers(&self) -> Vec<f64> {
        let n = self.n_bins();
        (0..n)
            .map(|i| self.time_end + (i as f64 + 0.5) * self.bin_width)
            .collect()
    }
}

/// Deterministic 64-bit XXH3 hash of a trimmed, ASCII-lowercased crater name for fast `Copy` matching in `CraterEventInfo`.
#[inline]
pub fn hash_crater_name(name: &str) -> u64 {
    let trimmed = name.trim();
    if trimmed.bytes().all(|b| !b.is_ascii_uppercase()) {
        xxhash_rust::xxh3::xxh3_64(trimmed.as_bytes())
    } else {
        let lower = trimmed.to_ascii_lowercase();
        xxhash_rust::xxh3::xxh3_64(lower.as_bytes())
    }
}

/// Tier-1 impact glass spherule production & shock/melt destruction parameters (Huang et al., 2018).
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GlassProductionConfig {
    /// Material index in `CompositionStack::materials` for the produced glass (e.g. `"impact glass"`).
    pub material_id: usize,
    /// Fraction of excavated melt volume that quenches into glass spherules (`(0, 1]`).
    pub glass_fraction: f64,
    /// Minimum ejecta landing distance (in final crater radii `r / R`) where newly formed glass
    /// spherules are deposited (Huang et al., 2018: 0, 2.5, 10, or 20).
    pub onset_radius_ratio: f64,
    /// Shock-destruction zone radius as a multiple of the melt-zone radius (`r_shock = ratio * r_melt`,
    /// Zone III > 5 GPa in Huang et al., 2018; default 1.5).
    pub shock_radius_ratio: f64,
    /// Specific melting energy E_m [J/kg] for Abramov et al. (2012) melt scaling (default 3.4e6).
    pub melt_energy: f64,
    /// Optional parent lithology material index; if `Some`, glass is produced only in proportion to
    /// this material's excavated volume (e.g. mare basalt -> local mare glass). If `None`, all
    /// excavated material contributes.
    #[serde(default)]
    pub source_material_id: Option<usize>,
    /// Optional minimum crater-center distance (m) from the local region center for this rule to apply.
    #[serde(default)]
    pub min_crater_distance: Option<f64>,
    /// Optional maximum crater-center distance (m) from the local region center for this rule to apply.
    #[serde(default)]
    pub max_crater_distance: Option<f64>,
    /// Optional case-insensitive crater name filter (e.g. `"Copernicus"` or `"Smythii"`).
    /// When at least one rule matches an incoming crater's name, generic (`crater_name = None`) rules
    /// are skipped for that crater so its glass is attributed exclusively to the named rule(s).
    #[serde(default)]
    pub crater_name: Option<String>,
    /// If `true` (`model="impact_melt"`), emplace the retained interior melt volume
    /// `(f_m - f_{m,ej}) * V_tc` as a coherent (`fragmented_fraction = 0.0`) melt sheet ponded
    /// in the lowest elevation contours of the crater floor on top of the floor breccia lens.
    #[serde(default)]
    pub emplace_interior_melt: bool,
    /// Whether the target material has `track_age == true`; when `false`, no age-bin entries are
    /// stamped for this rule (avoiding unnecessary memory and CPU overhead for non-age-tracked materials).
    #[serde(default = "default_true")]
    pub track_age: bool,
}

fn default_true() -> bool {
    true
}

impl GlassProductionConfig {
    #[inline]
    pub fn crater_name_hash(&self) -> Option<u64> {
        self.crater_name
            .as_deref()
            .filter(|s| !s.trim().is_empty())
            .map(hash_crater_name)
    }
}

/// Per-crater event metadata passed into [`apply_crater_transport`] for impact glass/melt production
/// and ballistic-sedimentation scaling.
#[derive(Clone, Copy, Debug, Default)]
pub struct CraterEventInfo {
    /// Final crater radius (m).
    pub radius: f64,
    /// Transient crater radius (m), or `0.0` if unavailable.
    pub transient_radius: f64,
    /// Lookback formation age (Ma), if known.
    pub age_ma: Option<f64>,
    /// Melt volume fraction `V_melt / V_tc` (fallback when `projectile_diameter <= 0.0`).
    pub melt_fraction: f64,
    /// Projectile diameter (m), if available (enables per-rule `melt_energy` evaluation).
    pub projectile_diameter: f64,
    /// Projectile impact velocity (m/s), if available.
    pub impact_velocity: f64,
    /// Target surface gravity (m/s^2); defaults to [`crate::target::LUNAR_SURFACE_GRAVITY`] if `<= 0.0`.
    pub gravity: f64,
    /// Great-circle distance (m) from the crater center to the local region center (`HiResLocalSurface`), if available.
    pub distance_from_local: Option<f64>,
    /// Optional XXH3-64 hash of the crater's name (via [`hash_crater_name`]) for named-crater glass rules.
    pub crater_name_hash: Option<u64>,
}

impl CraterEventInfo {
    /// Effective surface gravity (m/s^2), defaulting to [`crate::target::LUNAR_SURFACE_GRAVITY`] if unset.
    #[inline]
    pub fn effective_gravity(&self) -> f64 {
        if self.gravity > 0.0 && self.gravity.is_finite() {
            self.gravity
        } else {
            crate::target::LUNAR_SURFACE_GRAVITY
        }
    }

    /// Evaluate `V_melt / V_tc` for a rule's `melt_energy` [J/kg], falling back to `self.melt_fraction`
    /// when projectile kinematics are not supplied.
    #[inline]
    pub fn melt_fraction_for(&self, melt_energy: f64) -> f64 {
        if self.projectile_diameter > 0.0 && self.impact_velocity > 0.0 && melt_energy > 0.0 {
            abramov_melt_fraction(
                self.projectile_diameter,
                self.effective_gravity(),
                self.impact_velocity,
                melt_energy,
            )
        } else {
            self.melt_fraction.clamp(0.0, 1.0)
        }
    }
}

/// Dense `(thicknesses, material_fractions_2d, fragmented_fractions)` drill core arrays.
pub type SampledCoreArrays = (Vec<f64>, ndarray::Array2<f64>, Vec<f64>);

/// True if `x` is not a positive normal number: zero, negative, NaN, or subnormal (whose reciprocal overflows to infinity, so
/// that normalizing zero volumes by it would give NaN).
#[inline]
pub(super) fn not_positive_normal(x: f64) -> bool {
    x.is_nan() || x < f64::MIN_POSITIVE
}
