//! Global mesh-wide `CompositionStack` queries, vertical mixing, and parallel column dispatch.

use super::age::AgeEntry;
use super::column::{FaceColumn, Layer};
use super::physics::{
    LazyPoissonTracker, PoissonMixingPlan, SecondaryMixingParams, sample_lazy_poisson_depth,
};
use super::transport::{CraterTransportConfig, apply_lateral_transport};
use super::types::{
    AgeBinConfig, DEFAULT_GLASS_FRACTION, DEFAULT_GLASS_ONSET_RADIUS_RATIO,
    DEFAULT_MAX_LAYERS_PER_FACE, DEFAULT_MERGE_TOLERANCE_M, DEFAULT_MIN_LAYER_THICKNESS_M,
    DEFAULT_REGOLITH_THRESHOLD, DEFAULT_SECONDARY_MIXING_FACTOR, GlassProductionConfig,
    MaterialSpec, SampledCoreArrays, TransportMode, default_albedo, hash_unit_f64,
    non_positive_or_nan,
};
use crate::math::linspace;
use crate::surface::ragged::{RaggedCol, RaggedCsr, RaggedDtype, RaggedSchema};
use crate::{CratermakerError, Result};
use ndarray::{Array1, ArrayView1};
use rayon::prelude::*;
use std::collections::BTreeMap;
use xxhash_rust::xxh3::Xxh3;

/// Mix `cols[f - col_offset]` in parallel across strictly-increasing sparse `(f, z_mix)` pairs
/// using safe divide-and-conquer `split_at_mut` without any `O(n_face)` allocation.
fn mix_sparse_sorted(
    cols: &mut [FaceColumn],
    col_offset: usize,
    sampled: &[(usize, f64)],
    nm: usize,
    merge_tol: f64,
    min_thick: f64,
    max_layers: usize,
) {
    if sampled.len() < 64 {
        for &(f, z) in sampled {
            cols[f - col_offset].mix_top(z, nm, merge_tol, min_thick, max_layers);
        }
        return;
    }
    let mid = sampled.len() / 2;
    let split_face = sampled[mid].0;
    let (left_cols, right_cols) = cols.split_at_mut(split_face - col_offset);
    let (left_s, right_s) = sampled.split_at(mid);
    rayon::join(
        || {
            mix_sparse_sorted(
                left_cols, col_offset, left_s, nm, merge_tol, min_thick, max_layers,
            )
        },
        || {
            mix_sparse_sorted(
                right_cols, split_face, right_s, nm, merge_tol, min_thick, max_layers,
            )
        },
    );
}

fn sort_and_coalesce_sparse_mix(sampled: &mut Vec<(usize, f64)>) {
    if sampled.len() <= 1 {
        return;
    }
    if sampled.windows(2).all(|w| w[0].0 < w[1].0) {
        return;
    }
    sampled.sort_unstable_by_key(|&(f, _)| f);
    let mut write = 0usize;
    for i in 1..sampled.len() {
        if sampled[i].0 == sampled[write].0 {
            if sampled[i].1 > sampled[write].1 {
                sampled[write].1 = sampled[i].1;
            }
        } else {
            write += 1;
            sampled[write] = sampled[i];
        }
    }
    sampled.truncate(write + 1);
}

/// Summary of a single explicit stratigraphic layer in a 1D borehole column, ordered top-down.
#[derive(Clone, Debug, PartialEq)]
pub struct BoreholeLayerSummary {
    /// Display label of the dominant material (with `(XX%)` suffix when mixed `< 92%`).
    pub material_name: String,
    /// Index of the dominant material in [`CompositionStack::materials`], if any.
    pub dominant_material_index: Option<usize>,
    /// Depth of the layer top below the local surface (m).
    pub depth_top_m: f64,
    /// Depth of the layer base below the local surface (m).
    pub depth_bottom_m: f64,
    /// Layer thickness (m).
    pub thickness_m: f64,
    /// Fragmented (regolith/breccia) fraction in `[0.0, 1.0]`.
    pub fragmented: f64,
    /// Normalized material volume fractions across all registered materials.
    pub material_fractions: Vec<f64>,
}

/// Front-end-agnostic 1D stratigraphic borehole column summary for a single mesh face.
#[derive(Clone, Debug, PartialEq)]
pub struct BoreholeSummary {
    /// Mesh face index.
    pub face_idx: usize,
    /// Explicit stratigraphic layers ordered from the surface (`depth_top_m = 0`) downward.
    pub layers: Vec<BoreholeLayerSummary>,
    /// Total thickness of explicit layers above the semi-infinite basement (m).
    pub total_depth_m: f64,
    /// Name of the underlying semi-infinite basement lithology.
    pub basement_name: String,
    /// Index of the basement material in [`CompositionStack::materials`], if valid.
    pub basement_material_index: Option<usize>,
}

/// Construct a two-unit fallback [`BoreholeSummary`] from scalar `regolith_thickness_m` over `basement_name`
/// when full compositional stratigraphy is unavailable.
pub fn extract_regolith_fallback_borehole(
    face_idx: usize,
    regolith_thickness_m: f64,
    basement_name: &str,
) -> BoreholeSummary {
    let mut layers = Vec::new();
    let total_depth_m = if regolith_thickness_m.is_finite() && regolith_thickness_m > 1.0e-3 {
        layers.push(BoreholeLayerSummary {
            material_name: "regolith".to_string(),
            dominant_material_index: None,
            depth_top_m: 0.0,
            depth_bottom_m: regolith_thickness_m,
            thickness_m: regolith_thickness_m,
            fragmented: 1.0,
            material_fractions: vec![1.0],
        });
        regolith_thickness_m
    } else {
        0.0
    };
    BoreholeSummary {
        face_idx,
        layers,
        total_depth_m,
        basement_name: basement_name.to_string(),
        basement_material_index: None,
    }
}

/// Global per-face compositional stratigraphy container backed by Rust vectors.
#[derive(Clone, Debug)]
pub struct CompositionStack {
    /// Number of mesh faces tracked by this stack.
    pub n_face: usize,
    /// Registered materials indexed by `material_id`.
    pub materials: Vec<MaterialSpec>,
    /// Per-face stratigraphic columns (`columns.len() == n_face`).
    pub columns: Vec<FaceColumn>,
    /// Maximum L1 composition/fragmentation difference for merging adjacent layers.
    pub merge_tolerance: f64,
    /// Minimum layer thickness (m) before automatic merging into the adjacent layer.
    pub min_layer_thickness: f64,
    /// Maximum number of explicit layers retained per face before compression.
    pub max_layers_per_face: usize,
    /// Cavity-to-ejecta stratigraphic mapping mode.
    pub transport_mode: TransportMode,
    /// Secondary-crater / ballistic-sedimentation mixing multiplier (`z_sec = factor * sqrt(2 * K_c)`).
    pub secondary_mixing_factor: f64,
    /// Minton et al. (2019) -> Costello et al. (2018, 2020) secondary-gardening conversion parameters.
    pub secondary_mixing_params: SecondaryMixingParams,
    /// Optional age-binning configuration for age-tracked materials (e.g. 50 Ma bins over 3 Ga).
    pub age_bin_config: Option<AgeBinConfig>,
    /// Tier-1 impact glass spherule production & shock/melt destruction rules.
    pub glass_productions: Vec<GlassProductionConfig>,
    /// Optional registered material ID into which emplaced crater ejecta is converted.
    pub ejecta_material_id: Option<usize>,
    /// Optional registered material ID into which crater floor breccia lenses are converted.
    pub breccia_material_id: Option<usize>,
}

impl CompositionStack {
    /// Construct an empty [`CompositionStack`] with `n_face` columns initialized to default tolerances.
    pub fn new(n_face: usize) -> Self {
        Self {
            n_face,
            materials: Vec::new(),
            columns: (0..n_face).map(|_| FaceColumn::new(0)).collect(),
            merge_tolerance: DEFAULT_MERGE_TOLERANCE_M,
            min_layer_thickness: DEFAULT_MIN_LAYER_THICKNESS_M,
            max_layers_per_face: DEFAULT_MAX_LAYERS_PER_FACE,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: DEFAULT_SECONDARY_MIXING_FACTOR,
            secondary_mixing_params: SecondaryMixingParams::default(),
            age_bin_config: None,
            glass_productions: Vec::new(),
            ejecta_material_id: None,
            breccia_material_id: None,
        }
    }

    /// Snapshot this stack's transport, merging, age-tracking, and glass-production settings into a [`CraterTransportConfig`].
    pub fn transport_config(&self) -> CraterTransportConfig {
        CraterTransportConfig {
            n_materials: self.n_materials(),
            transport_mode: self.transport_mode,
            merge_tolerance: self.merge_tolerance,
            min_layer_thickness: self.min_layer_thickness,
            max_layers_per_face: self.max_layers_per_face,
            secondary_mixing_factor: self.secondary_mixing_factor,
            secondary_mixing_params: self.secondary_mixing_params,
            age_bin_config: self.age_bin_config,
            glass_productions: self.glass_productions.clone(),
            ejecta_material_id: self.ejecta_material_id,
            breccia_material_id: self.breccia_material_id,
            ejecta_track_age: self
                .ejecta_material_id
                .and_then(|id| self.materials.get(id))
                .is_some_and(|m| m.track_age),
            breccia_track_age: self
                .breccia_material_id
                .and_then(|id| self.materials.get(id))
                .is_some_and(|m| m.track_age),
        }
    }

    /// Extract a top-down 1D [`BoreholeSummary`] for `face_idx`, returning `None` if `face_idx >= n_face`.
    pub fn extract_borehole(&self, face_idx: usize) -> Option<BoreholeSummary> {
        let col = self.columns.get(face_idx)?;
        let mut layers = Vec::with_capacity(col.layers.len());
        let mut cum_depth = 0.0_f64;

        for layer in col.layers.iter().rev() {
            if !layer.thickness.is_finite() || layer.thickness <= 1.0e-6 {
                continue;
            }
            let mut dom_idx: Option<usize> = None;
            let mut dom_frac = -1.0_f64;
            for (idx, &frac) in layer.fractions.iter().enumerate() {
                if frac > dom_frac {
                    dom_frac = frac;
                    dom_idx = Some(idx);
                }
            }
            let base_name = dom_idx
                .and_then(|i| self.materials.get(i))
                .map(|m| m.name.as_str())
                .unwrap_or("unknown");
            let material_name = if dom_idx.is_some() && dom_frac < 0.92 {
                format!("{base_name} ({:.0}%)", dom_frac * 100.0)
            } else {
                base_name.to_string()
            };
            let top = cum_depth;
            cum_depth += layer.thickness;
            layers.push(BoreholeLayerSummary {
                material_name,
                dominant_material_index: dom_idx,
                depth_top_m: top,
                depth_bottom_m: cum_depth,
                thickness_m: layer.thickness,
                fragmented: layer.fragmented_fraction,
                material_fractions: layer.fractions.to_vec(),
            });
        }

        let basement_material_index = if col.basement_id < self.materials.len() {
            Some(col.basement_id)
        } else {
            None
        };
        let basement_name = basement_material_index
            .map(|i| self.materials[i].name.clone())
            .unwrap_or_else(|| "bedrock".to_string());

        Some(BoreholeSummary {
            face_idx,
            layers,
            total_depth_m: cum_depth,
            basement_name,
            basement_material_index,
        })
    }

    fn check_face_indices(&self, face_indices: Option<&[usize]>) -> Result<()> {
        if let Some(indices) = face_indices {
            for &f in indices {
                if f >= self.n_face {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "face index {f} out of bounds (n_face={})",
                        self.n_face
                    )));
                }
            }
        }
        Ok(())
    }

    pub fn set_deposit_materials(
        &mut self,
        ejecta: Option<&str>,
        breccia: Option<&str>,
    ) -> Result<()> {
        let eid = match ejecta {
            Some(name) => Some(self.material_index(name).ok_or_else(|| {
                CratermakerError::InvalidInput(format!("Unknown ejecta material '{name}'"))
            })?),
            None => None,
        };
        let bid = match breccia {
            Some(name) => Some(self.material_index(name).ok_or_else(|| {
                CratermakerError::InvalidInput(format!("Unknown breccia material '{name}'"))
            })?),
            None => None,
        };
        self.ejecta_material_id = eid;
        self.breccia_material_id = bid;
        Ok(())
    }

    pub fn set_age_bins(&mut self, time_start: f64, time_end: f64, bin_width: f64) -> Result<()> {
        self.age_bin_config = Some(AgeBinConfig::new(time_start, time_end, bin_width)?);
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    pub fn set_glass_production(
        &mut self,
        material_name: &str,
        glass_fraction: f64,
        onset_radius_ratio: f64,
        shock_radius_ratio: f64,
        melt_energy: f64,
        source_material: Option<&str>,
        min_crater_distance: Option<f64>,
        max_crater_distance: Option<f64>,
        crater_name: Option<&str>,
        emplace_interior_melt: bool,
    ) -> Result<()> {
        let idx = self.material_index(material_name).ok_or_else(|| {
            CratermakerError::InvalidInput(format!("Unknown material {material_name:?}"))
        })?;
        let source_material_id = match source_material {
            Some(name) => Some(self.material_index(name).ok_or_else(|| {
                CratermakerError::InvalidInput(format!("Unknown source material {name:?}"))
            })?),
            None => None,
        };
        if !glass_fraction.is_finite() || !(0.0..=1.0).contains(&glass_fraction) {
            return Err(CratermakerError::InvalidInput(
                "glass_fraction must be in [0, 1]".into(),
            ));
        }
        if !onset_radius_ratio.is_finite() || onset_radius_ratio < 0.0 {
            return Err(CratermakerError::InvalidInput(
                "onset_radius_ratio must be finite and non-negative".into(),
            ));
        }
        if !shock_radius_ratio.is_finite() || shock_radius_ratio < 1.0 {
            return Err(CratermakerError::InvalidInput(
                "shock_radius_ratio must be >= 1.0".into(),
            ));
        }
        if !melt_energy.is_finite() || melt_energy <= 0.0 {
            return Err(CratermakerError::InvalidInput(
                "melt_energy must be positive".into(),
            ));
        }
        if let Some(d) = min_crater_distance
            && (!d.is_finite() || d < 0.0)
        {
            return Err(CratermakerError::InvalidInput(
                "min_crater_distance must be finite and non-negative".into(),
            ));
        }
        if let Some(d) = max_crater_distance
            && (!d.is_finite() || d < 0.0)
        {
            return Err(CratermakerError::InvalidInput(
                "max_crater_distance must be finite and non-negative".into(),
            ));
        }
        let track_age = self.materials[idx].track_age;
        let clean_name = crater_name
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty());
        let cfg = GlassProductionConfig {
            material_id: idx,
            glass_fraction,
            onset_radius_ratio,
            shock_radius_ratio,
            melt_energy,
            source_material_id,
            min_crater_distance,
            max_crater_distance,
            crater_name: clean_name,
            emplace_interior_melt,
            track_age,
        };
        if let Some(existing) = self.glass_productions.iter_mut().find(|g| {
            g.material_id == idx
                && g.source_material_id == source_material_id
                && g.crater_name == cfg.crater_name
        }) {
            *existing = cfg;
        } else {
            self.glass_productions.push(cfg);
        }
        Ok(())
    }

    /// Configure an impact-glass or impact-melt production rule from a named preset model
    /// (`"huang2018_glass"`, `"cintala_grieve_glass"`, `"impact_glass"`, or `"impact_melt"`).
    #[allow(clippy::too_many_arguments)]
    pub fn set_glass_production_model(
        &mut self,
        material_name: &str,
        model: &str,
        glass_fraction: Option<f64>,
        onset_radius_ratio: Option<f64>,
        shock_radius_ratio: f64,
        melt_energy: f64,
        source_material: Option<&str>,
        min_crater_distance: Option<f64>,
        max_crater_distance: Option<f64>,
        crater_name: Option<&str>,
    ) -> Result<()> {
        let (emplace_interior_melt, eff_frac, eff_onset) = match model.to_ascii_lowercase().as_str()
        {
            "impact_melt" => (
                true,
                glass_fraction.unwrap_or(1.0),
                onset_radius_ratio.unwrap_or(0.0),
            ),
            "huang2018_glass" | "cintala_grieve_glass" | "impact_glass" => (
                false,
                glass_fraction.unwrap_or(DEFAULT_GLASS_FRACTION),
                onset_radius_ratio.unwrap_or(DEFAULT_GLASS_ONSET_RADIUS_RATIO),
            ),
            _ => {
                return Err(CratermakerError::InvalidInput(format!(
                    "Unknown production model {model:?}; expected 'huang2018_glass', 'cintala_grieve_glass', or 'impact_melt'"
                )));
            }
        };
        self.set_glass_production(
            material_name,
            eff_frac,
            eff_onset,
            shock_radius_ratio,
            melt_energy,
            source_material,
            min_crater_distance,
            max_crater_distance,
            crater_name,
            emplace_interior_melt,
        )
    }

    /// Clear all configured impact-glass / impact-melt production rules.
    pub fn clear_glass_productions(&mut self) {
        self.glass_productions.clear();
    }

    /// Compute the mean age-binned abundance of `material_name` averaged over the top `depth`
    /// meters across `face_indices` (or all faces if `None`).
    pub fn age_distribution(
        &self,
        material_name: &str,
        depth: f64,
        face_indices: Option<&[usize]>,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        self.check_face_indices(face_indices)?;
        let idx = self.material_index(material_name).ok_or_else(|| {
            CratermakerError::InvalidInput(format!("Unknown material {material_name:?}"))
        })?;
        let cfg = self.age_bin_config.ok_or_else(|| {
            CratermakerError::InvalidInput(
                "Age bins are not configured; call set_age_bins() first".to_string(),
            )
        })?;
        let n_bins = cfg.n_bins();
        let centers = cfg.bin_centers();

        let (sum_hist, count): (Vec<f64>, usize) = match face_indices {
            None => {
                let s = self
                    .columns
                    .par_iter()
                    .map(|col| col.surface_age_histogram(idx, depth, n_bins))
                    .reduce(
                        || vec![0.0_f64; n_bins],
                        |mut a, b| {
                            for (va, vb) in a.iter_mut().zip(b.iter()) {
                                *va += *vb;
                            }
                            a
                        },
                    );
                (s, self.columns.len())
            }
            Some(indices) => {
                let s = indices
                    .par_iter()
                    .map(|&fi| self.columns[fi].surface_age_histogram(idx, depth, n_bins))
                    .reduce(
                        || vec![0.0_f64; n_bins],
                        |mut a, b| {
                            for (va, vb) in a.iter_mut().zip(b.iter()) {
                                *va += *vb;
                            }
                            a
                        },
                    );
                (s, indices.len())
            }
        };
        let inv = if count > 0 { 1.0 / count as f64 } else { 0.0 };
        let mean_hist: Vec<f64> = sum_hist.into_iter().map(|v| v * inv).collect();
        Ok((centers, mean_hist))
    }

    /// Compute `(bin_centers, abundances, ages_grid, relative_probability)` with Gaussian kernel
    /// smoothing of width `sigma` (Ma) normalized to unit trapezoidal area (Huang et al. 2018 §2).
    /// Smooth a discrete `(centers, abundances)` age histogram into a unit-area Gaussian PDF
    /// `(ages_grid, relative_probability)` over `[0, max_age]`.
    pub fn smooth_age_distribution_pdf(
        centers: &[f64],
        abundances: &[f64],
        sigma: f64,
        n_points: usize,
    ) -> Result<(Vec<f64>, Vec<f64>)> {
        if centers.len() != abundances.len() {
            return Err(CratermakerError::DimensionMismatch(format!(
                "centers length ({}) must match abundances length ({})",
                centers.len(),
                abundances.len()
            )));
        }
        let max_age = if centers.len() > 1 {
            centers.iter().copied().fold(0.0_f64, f64::max) + 0.5 * (centers[1] - centers[0])
        } else {
            3000.0
        };
        let n_grid = n_points.max(2);
        let ages_grid = linspace(0.0, max_age, n_grid);
        let mut rel_prob = vec![0.0_f64; n_grid];
        let total: f64 = abundances.iter().sum();
        if total > 0.0 && sigma > 0.0 && sigma.is_finite() {
            let inv_norm = 1.0 / ((std::f64::consts::TAU).sqrt() * sigma * total);
            let inv_2s2 = 0.5 / (sigma * sigma);
            for (k, &age) in ages_grid.iter().enumerate() {
                let mut sum = 0.0_f64;
                for (&c, &ab) in centers.iter().zip(abundances.iter()) {
                    if ab > 0.0 {
                        let d = age - c;
                        sum += ab * (-inv_2s2 * d * d).exp();
                    }
                }
                rel_prob[k] = sum * inv_norm;
            }
            let mut area = 0.0_f64;
            for i in 0..n_grid - 1 {
                area += 0.5 * (rel_prob[i] + rel_prob[i + 1]) * (ages_grid[i + 1] - ages_grid[i]);
            }
            if area > 0.0 {
                let inv_area = 1.0 / area;
                for p in &mut rel_prob {
                    *p *= inv_area;
                }
            }
        }
        Ok((ages_grid, rel_prob))
    }

    /// Average an ensemble of age-bin `runs` sharing `centers` and evaluate the unit-area Gaussian PDF
    /// `(mean_abundances, ages_grid, relative_probability)`.
    pub fn average_age_distributions_pdf(
        centers: &[f64],
        runs: &[&[f64]],
        sigma: f64,
        n_points: usize,
    ) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
        if runs.is_empty() {
            return Err(CratermakerError::InvalidInput(
                "average_age_distributions_pdf requires at least one run".into(),
            ));
        }
        let n_bins = centers.len();
        let mut mean_ab = vec![0.0_f64; n_bins];
        for run in runs {
            if run.len() != n_bins {
                return Err(CratermakerError::DimensionMismatch(format!(
                    "run abundance length ({}) must match centers length ({n_bins})",
                    run.len()
                )));
            }
            for (dst, &v) in mean_ab.iter_mut().zip(run.iter()) {
                *dst += v;
            }
        }
        let inv_runs = 1.0 / (runs.len() as f64);
        for v in &mut mean_ab {
            *v *= inv_runs;
        }
        let (ages_grid, rel_prob) =
            Self::smooth_age_distribution_pdf(centers, &mean_ab, sigma, n_points)?;
        Ok((mean_ab, ages_grid, rel_prob))
    }

    #[allow(clippy::type_complexity)]
    pub fn age_distribution_pdf(
        &self,
        material_name: &str,
        depth: f64,
        sigma: f64,
        n_points: usize,
        face_indices: Option<&[usize]>,
    ) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
        let (centers, abundances) = self.age_distribution(material_name, depth, face_indices)?;
        let (ages_grid, rel_prob) =
            Self::smooth_age_distribution_pdf(&centers, &abundances, sigma, n_points)?;
        Ok((centers, abundances, ages_grid, rel_prob))
    }

    pub fn n_materials(&self) -> usize {
        self.materials.len()
    }

    pub fn material_index(&self, name: &str) -> Option<usize> {
        self.materials.iter().position(|m| m.name == name)
    }

    /// Register a new material, extending all existing layer fraction vectors with `0.0`.
    pub fn add_material(&mut self, spec: MaterialSpec) -> Result<usize> {
        if !spec.albedo.is_finite() || !(0.0..=1.0).contains(&spec.albedo) {
            return Err(CratermakerError::InvalidInput(format!(
                "Material albedo must be between 0.0 and 1.0, got {}",
                spec.albedo
            )));
        }
        if let Some(idx) = self.material_index(&spec.name) {
            self.materials[idx] = spec;
            return Ok(idx);
        }
        let idx = self.materials.len();
        self.materials.push(spec);
        for col in &mut self.columns {
            for layer in &mut col.layers {
                let mut v = layer.fractions.to_vec();
                v.push(0.0);
                layer.fractions = v.into_boxed_slice();
            }
        }
        Ok(idx)
    }

    /// Estimate total heap + inline memory footprint of this `CompositionStack` in bytes.
    pub fn memory_bytes(&self) -> usize {
        let mut bytes = std::mem::size_of::<Self>()
            + self.columns.capacity() * std::mem::size_of::<FaceColumn>();
        for col in &self.columns {
            bytes += col.layers.capacity() * std::mem::size_of::<Layer>();
            for l in &col.layers {
                bytes += l.fractions.len() * std::mem::size_of::<f64>();
                bytes += l.age_bins.len() * std::mem::size_of::<AgeEntry>();
            }
        }
        bytes
    }

    /// Set the semi-infinite basement material uniformly across all faces.
    pub fn set_basement_uniform(&mut self, material_name: &str, fragmented: f64) -> Result<()> {
        let idx = self.material_index(material_name).ok_or_else(|| {
            CratermakerError::InvalidInput(format!("Unknown material {material_name:?}"))
        })?;
        let frag = fragmented.clamp(0.0, 1.0);
        for col in &mut self.columns {
            col.basement_id = idx;
            col.basement_fragmented = frag;
        }
        Ok(())
    }

    /// Set the semi-infinite basement material per face from an array of material indices.
    pub fn set_basement_per_face(&mut self, basement_ids: &[usize], fragmented: f64) -> Result<()> {
        if basement_ids.len() != self.n_face {
            return Err(CratermakerError::DimensionMismatch(format!(
                "basement_ids length ({}) does not match n_face ({})",
                basement_ids.len(),
                self.n_face
            )));
        }
        let nm = self.n_materials();
        if basement_ids.iter().any(|&id| id >= nm) {
            return Err(CratermakerError::IndexOutOfBounds(format!(
                "basement_id out of bounds (n_materials={nm})"
            )));
        }
        let frag = fragmented.clamp(0.0, 1.0);
        for (col, &id) in self.columns.iter_mut().zip(basement_ids.iter()) {
            col.basement_id = id;
            col.basement_fragmented = frag;
        }
        Ok(())
    }

    /// Push a pure initial layer of `material_name` with per-face `thicknesses` (m) and
    /// `fragmented_fraction` in `[0, 1]` (`0.0` = competent bedrock, `1.0` = fragmented regolith).
    pub fn add_initial_layer(
        &mut self,
        material_name: &str,
        thicknesses: &[f64],
        fragmented: f64,
    ) -> Result<()> {
        if thicknesses.len() != self.n_face {
            return Err(CratermakerError::DimensionMismatch(format!(
                "thicknesses length ({}) does not match n_face ({})",
                thicknesses.len(),
                self.n_face
            )));
        }
        let idx = self.material_index(material_name).ok_or_else(|| {
            CratermakerError::InvalidInput(format!("Unknown material {material_name:?}"))
        })?;
        let mut fracs = vec![0.0_f64; self.n_materials()];
        fracs[idx] = 1.0;

        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let frag = fragmented.clamp(0.0, 1.0);
        self.columns
            .par_iter_mut()
            .zip(thicknesses.par_iter())
            .for_each(|(col, &t)| {
                if t > 0.0 {
                    col.push(t, &fracs, frag, merge_tol, min_thick, max_layers);
                }
            });
        Ok(())
    }

    /// Compute contiguous surface regolith thickness (m) on a subset of global `face_indices`
    /// without scanning or allocating across the full mesh.
    pub fn regolith_thickness_subset(&self, threshold: f64, face_indices: &[usize]) -> Vec<f64> {
        if face_indices.len() >= 1024 {
            face_indices
                .par_iter()
                .map(|&fi| {
                    self.columns
                        .get(fi)
                        .map_or(0.0, |col| col.regolith_thickness(threshold))
                })
                .collect()
        } else {
            face_indices
                .iter()
                .map(|&fi| {
                    self.columns
                        .get(fi)
                        .map_or(0.0, |col| col.regolith_thickness(threshold))
                })
                .collect()
        }
    }

    /// Compute contiguous surface regolith thickness (m) per face (layers with
    /// `fragmented_fraction >= threshold` summed top-down).
    pub fn regolith_thickness(
        &self,
        threshold: f64,
        face_indices: Option<&[usize]>,
    ) -> Result<Array1<f64>> {
        self.check_face_indices(face_indices)?;
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.regolith_thickness(threshold))
                .collect(),
            Some(indices) => self.regolith_thickness_subset(threshold, indices),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute total integrated fragmented (regolith) thickness (m) across all explicit layers per face.
    pub fn fragmented_thickness(&self, face_indices: Option<&[usize]>) -> Result<Array1<f64>> {
        self.check_face_indices(face_indices)?;
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.fragmented_thickness())
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi].fragmented_thickness())
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute total integrated thickness (m) of a specific material across all explicit layers per face.
    pub fn material_thickness(
        &self,
        material: &str,
        face_indices: Option<&[usize]>,
    ) -> Result<Array1<f64>> {
        self.check_face_indices(face_indices)?;
        let mid = self.material_index(material).ok_or_else(|| {
            CratermakerError::InvalidInput(format!("Unknown material '{material}'"))
        })?;
        let col_thick = |col: &FaceColumn| -> f64 {
            col.layers
                .iter()
                .map(|l| l.thickness * l.fractions.get(mid).copied().unwrap_or(0.0))
                .sum()
        };
        let out: Vec<f64> = match face_indices {
            None => self.columns.par_iter().map(col_thick).collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| col_thick(&self.columns[fi]))
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute thickness-weighted average fragmented fraction over the top `depth` meters per face.
    pub fn surface_fragmented_fraction(
        &self,
        depth: f64,
        face_indices: Option<&[usize]>,
    ) -> Result<Array1<f64>> {
        self.check_face_indices(face_indices)?;
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.surface_fragmented_fraction(depth))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi].surface_fragmented_fraction(depth))
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute the surface fraction of `material_name` averaged over the top `depth` meters
    /// for all faces (or a subset of `face_indices`).
    pub fn surface_fraction(
        &self,
        material_name: &str,
        depth: f64,
        face_indices: Option<&[usize]>,
    ) -> Result<Array1<f64>> {
        self.check_face_indices(face_indices)?;
        let idx = self.material_index(material_name).ok_or_else(|| {
            CratermakerError::InvalidInput(format!("Unknown material {material_name:?}"))
        })?;

        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.material_surface_fraction(depth, idx))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi].material_surface_fraction(depth, idx))
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute the surface albedo (weighted sum of material albedos) averaged over the top
    /// `depth` meters for all faces (or a subset of `face_indices`).
    pub fn surface_albedo(
        &self,
        depth: f64,
        face_indices: Option<&[usize]>,
    ) -> Result<Array1<f64>> {
        self.check_face_indices(face_indices)?;
        let nm = self.n_materials();
        if nm == 0 {
            let len = face_indices.map_or(self.n_face, |fi| fi.len());
            return Ok(Array1::from_elem(len, default_albedo()));
        }
        let albedos: Vec<f64> = self.materials.iter().map(|m| m.albedo).collect();
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.weighted_surface_albedo(depth, &albedos))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi].weighted_surface_albedo(depth, &albedos))
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Sample a virtual drill core on face `face_index` down to `max_depth` meters.
    pub fn sample_core(
        &self,
        face_index: usize,
        max_depth: f64,
    ) -> Result<Vec<(f64, Vec<f64>, f64)>> {
        if face_index >= self.n_face {
            return Err(CratermakerError::IndexOutOfBounds(format!(
                "face_index {face_index} out of bounds (n_face={})",
                self.n_face
            )));
        }
        Ok(self.columns[face_index].sample_core(max_depth, self.n_materials()))
    }

    /// Sample a virtual drill core on `face_index` down to `max_depth` meters and return dense
    /// `(thicknesses, material_fractions_2d, fragmented_fractions)` arrays.
    pub fn sample_core_arrays(
        &self,
        face_index: usize,
        max_depth: f64,
    ) -> Result<SampledCoreArrays> {
        let core = self.sample_core(face_index, max_depth)?;
        let n_layers = core.len();
        let nm = self.n_materials();
        let mut thicks = Vec::with_capacity(n_layers);
        let mut fracs = ndarray::Array2::<f64>::zeros((n_layers, nm));
        let mut frags = Vec::with_capacity(n_layers);
        for (i, (t, fvec, frag)) in core.into_iter().enumerate() {
            thicks.push(t);
            frags.push(frag);
            for (m, v) in fvec.into_iter().enumerate() {
                fracs[[i, m]] = v;
            }
        }
        Ok((thicks, fracs, frags))
    }

    /// Validate and set the secondary crater mixing factor.
    pub fn set_secondary_mixing_factor(&mut self, factor: f64) -> Result<()> {
        if !factor.is_finite() || factor < 0.0 {
            return Err(CratermakerError::InvalidInput(
                "secondary_mixing_factor must be finite and non-negative".into(),
            ));
        }
        self.secondary_mixing_factor = factor;
        Ok(())
    }

    /// Update selected secondary mixing parameters and validate the resulting parameter set.
    pub fn set_secondary_mixing_params_partial(
        &mut self,
        max_frac: Option<f64>,
        d_min: Option<f64>,
        h_ratio: Option<f64>,
        kp1: Option<f64>,
    ) -> Result<()> {
        let mut p = self.secondary_mixing_params;
        if let Some(v) = max_frac {
            p.max_frac = v;
        }
        if let Some(v) = d_min {
            p.d_min = v;
        }
        if let Some(v) = h_ratio {
            p.h_ratio = v;
        }
        if let Some(v) = kp1 {
            p.kp1 = v;
        }
        p.validate()?;
        self.secondary_mixing_params = p;
        Ok(())
    }

    /// Vertically mix (garden) the top `mixing_depths[f]` meters of each face column in parallel.
    pub fn apply_vertical_mixing(&mut self, mixing_depths: &[f64]) -> Result<()> {
        if mixing_depths.len() != self.n_face {
            return Err(CratermakerError::DimensionMismatch(format!(
                "mixing_depths length ({}) does not match n_face ({})",
                mixing_depths.len(),
                self.n_face
            )));
        }
        let nm = self.n_materials();
        if nm == 0 {
            return Ok(());
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        self.columns
            .par_iter_mut()
            .zip(mixing_depths.par_iter())
            .for_each(|(col, &d)| {
                if d > 0.0 {
                    col.mix_top(d, nm, merge_tol, min_thick, max_layers);
                }
            });
        Ok(())
    }

    /// Apply stochastic Gault (1974) / Costello et al. (2018) Poisson overturning to a subset of faces.
    pub fn apply_poisson_mixing(
        &mut self,
        face_indices: &[usize],
        depths: &[f64],
        probs: &[f64],
        seed: u64,
    ) -> Result<usize> {
        if depths.len() != probs.len() {
            return Err(CratermakerError::DimensionMismatch(
                "depths and probs must have the same length".into(),
            ));
        }
        let nm = self.n_materials();
        if nm == 0 || depths.is_empty() || face_indices.is_empty() {
            return Ok(0);
        }
        let p_max = probs[0];
        if non_positive_or_nan(p_max) {
            return Ok(0);
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let n_bins = depths.len();
        let log_depths: Vec<f64> = depths.iter().map(|&d| d.ln()).collect();

        let sample_face = |f: usize| -> Option<(usize, f64)> {
            if f >= self.n_face {
                return None;
            }
            let col = &self.columns[f];
            if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                return None;
            }
            let face_seed = seed ^ (f as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let u: f64 = hash_unit_f64(face_seed);
            if u >= p_max {
                return None;
            }
            let mut lo = 0usize;
            let mut hi = n_bins;
            while lo + 1 < hi {
                let mid = (lo + hi) / 2;
                if probs[mid] >= u {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let z_mix = if lo + 1 < n_bins && probs[lo] > probs[lo + 1] {
                let frac = (probs[lo] - u) / (probs[lo] - probs[lo + 1]);
                (log_depths[lo] + frac * (log_depths[lo + 1] - log_depths[lo])).exp()
            } else {
                depths[lo]
            };
            if non_positive_or_nan(z_mix) {
                return None;
            }
            if let Some(top) = col.layers.last()
                && top.thickness >= z_mix
                && (top.fragmented_fraction - 1.0).abs() <= merge_tol
            {
                return None;
            }
            Some((f, z_mix))
        };

        let sampled: Vec<(usize, f64)> = if face_indices.len() >= 1024 {
            face_indices
                .par_iter()
                .filter_map(|&fi| sample_face(fi))
                .collect()
        } else {
            face_indices
                .iter()
                .filter_map(|&fi| sample_face(fi))
                .collect()
        };

        let n_mixed = sampled.len();
        if n_mixed == 0 {
            return Ok(0);
        }
        let mut sparse = sampled;
        sort_and_coalesce_sparse_mix(&mut sparse);
        mix_sparse_sorted(
            &mut self.columns,
            0,
            &sparse,
            nm,
            merge_tol,
            min_thick,
            max_layers,
        );
        Ok(n_mixed)
    }

    /// Apply stochastic Poisson vertical mixing across all face-size bins in a single call.
    pub fn apply_poisson_mixing_binned(
        &mut self,
        bin_indices: &[&[usize]],
        bin_depths: &[&[f64]],
        bin_probs: &[&[f64]],
        seed: u64,
    ) -> Result<usize> {
        if bin_indices.len() != bin_depths.len() || bin_indices.len() != bin_probs.len() {
            return Err(CratermakerError::DimensionMismatch(
                "bin_indices, bin_depths, and bin_probs must have the same length".into(),
            ));
        }
        let nm = self.n_materials();
        if nm == 0 || bin_indices.is_empty() {
            return Ok(0);
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        struct ActiveBin<'a> {
            fi: &'a [usize],
            depths: &'a [f64],
            probs: &'a [f64],
            log_depths: Vec<f64>,
            bin_seed: u64,
        }

        let mut active_bins: Vec<ActiveBin<'_>> = Vec::with_capacity(bin_indices.len());
        let mut total_faces = 0usize;
        for (b, ((fi, depths), probs)) in bin_indices
            .iter()
            .zip(bin_depths.iter())
            .zip(bin_probs.iter())
            .enumerate()
        {
            if depths.len() != probs.len() {
                return Err(CratermakerError::DimensionMismatch(
                    "depths and probs must have the same length".into(),
                ));
            }
            if depths.is_empty() || fi.is_empty() || non_positive_or_nan(probs[0]) {
                continue;
            }
            total_faces += fi.len();
            active_bins.push(ActiveBin {
                fi,
                depths,
                probs,
                log_depths: depths.iter().map(|&d| d.ln()).collect(),
                bin_seed: seed ^ ((b as u64).wrapping_add(1)).wrapping_mul(0xD1B5_4A32_D192_ED03),
            });
        }

        if active_bins.is_empty() {
            return Ok(0);
        }

        let sample_bin_face = |ab: &ActiveBin<'_>, f: usize| -> Option<(usize, f64)> {
            if f >= self.n_face {
                return None;
            }
            let col = &self.columns[f];
            if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                return None;
            }
            let face_seed = ab.bin_seed ^ (f as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let u: f64 = hash_unit_f64(face_seed);
            if u >= ab.probs[0] {
                return None;
            }
            let n_bins = ab.depths.len();
            let mut lo = 0usize;
            let mut hi = n_bins;
            while lo + 1 < hi {
                let mid = (lo + hi) / 2;
                if ab.probs[mid] >= u {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            let z_upper = ab.depths[(lo + 1).min(n_bins - 1)];
            if let Some(top) = col.layers.last()
                && top.thickness >= z_upper
                && (top.fragmented_fraction - 1.0).abs() <= merge_tol
            {
                return None;
            }
            let z = if lo + 1 < n_bins && ab.probs[lo] > ab.probs[lo + 1] {
                let frac = (ab.probs[lo] - u) / (ab.probs[lo] - ab.probs[lo + 1]);
                (ab.log_depths[lo] + frac * (ab.log_depths[lo + 1] - ab.log_depths[lo])).exp()
            } else {
                ab.depths[lo]
            };
            if non_positive_or_nan(z) {
                return None;
            }
            if let Some(top) = col.layers.last()
                && top.thickness >= z
                && (top.fragmented_fraction - 1.0).abs() <= merge_tol
            {
                return None;
            }
            Some((f, z))
        };

        let mut all_sampled: Vec<(usize, f64)> = if total_faces >= 1024 {
            active_bins
                .par_iter()
                .flat_map(|ab| {
                    ab.fi
                        .par_iter()
                        .filter_map(move |&face_i| sample_bin_face(ab, face_i))
                })
                .collect()
        } else {
            let mut out = Vec::new();
            for ab in &active_bins {
                out.extend(
                    ab.fi
                        .iter()
                        .filter_map(|&face_i| sample_bin_face(ab, face_i)),
                );
            }
            out
        };
        let total_sampled = all_sampled.len();

        if total_sampled == 0 {
            return Ok(0);
        }

        sort_and_coalesce_sparse_mix(&mut all_sampled);
        mix_sparse_sorted(
            &mut self.columns,
            0,
            &all_sampled,
            nm,
            merge_tol,
            min_thick,
            max_layers,
        );
        Ok(total_sampled)
    }

    /// Synchronize deferred subpixel Poisson vertical overturning onto the subset of faces in
    /// `face_slices` up to `tracker.chron_cursor`, updating `regolith_thickness` on mixed faces.
    pub fn sync_lazy_poisson_faces(
        &mut self,
        tracker: &mut LazyPoissonTracker<'_>,
        face_slices: &[&[i64]],
        regolith_thickness: &mut [f64],
    ) -> usize {
        let nm = self.n_materials();
        let Some(seed_base) = tracker.seed_base else {
            return 0;
        };
        if nm == 0 || !tracker.has_any_rate || tracker.chron_cursor <= 0.0 || face_slices.is_empty()
        {
            return 0;
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let total_faces: usize = face_slices.iter().map(|s| s.len()).sum();

        if total_faces < 4096 {
            let mut n_mixed = 0usize;
            let chron_cursor = tracker.chron_cursor;
            let n_slots = tracker.face_to_bin.len();
            for &slice in face_slices {
                for &fi_i64 in slice {
                    if fi_i64 < 0 {
                        continue;
                    }
                    let f = fi_i64 as usize;
                    if f >= self.n_face || f >= n_slots {
                        continue;
                    }
                    let last_c = tracker.face_last_chron[f];
                    if chron_cursor <= last_c {
                        continue;
                    }
                    tracker.face_last_chron[f] = chron_cursor;
                    let b = tracker.face_to_bin[f];
                    if b == u32::MAX {
                        continue;
                    }
                    if let Some(z) = tracker.sample_face_depth(
                        f,
                        b as usize,
                        last_c,
                        chron_cursor,
                        seed_base,
                        &self.columns[f],
                        merge_tol,
                    ) {
                        self.columns[f].mix_top(z, nm, merge_tol, min_thick, max_layers);
                        if f < regolith_thickness.len() {
                            regolith_thickness[f] =
                                self.columns[f].regolith_thickness(DEFAULT_REGOLITH_THRESHOLD);
                        }
                        n_mixed += 1;
                    }
                }
            }
            return n_mixed;
        }

        let chron_cursor = tracker.chron_cursor;
        let n_face = self.n_face;
        let n_slots = tracker.face_to_bin.len();
        let mut sampled: Vec<(usize, f64)> = {
            let cols_ref = &self.columns;
            let tracker_ref = &*tracker;
            face_slices
                .par_iter()
                .flat_map(|&slice| {
                    slice.par_iter().filter_map(move |&fi_i64| {
                        if fi_i64 < 0 {
                            return None;
                        }
                        let f = fi_i64 as usize;
                        if f >= n_face || f >= n_slots {
                            return None;
                        }
                        let last_c = tracker_ref.face_last_chron[f];
                        if chron_cursor <= last_c {
                            return None;
                        }
                        let b = tracker_ref.face_to_bin[f];
                        if b == u32::MAX {
                            return None;
                        }
                        tracker_ref
                            .sample_face_depth(
                                f,
                                b as usize,
                                last_c,
                                chron_cursor,
                                seed_base,
                                &cols_ref[f],
                                merge_tol,
                            )
                            .map(|z| (f, z))
                    })
                })
                .collect()
        };

        for &slice in face_slices {
            for &fi_i64 in slice {
                if fi_i64 >= 0 {
                    let f = fi_i64 as usize;
                    if f < n_face && f < n_slots && tracker.face_last_chron[f] < chron_cursor {
                        tracker.face_last_chron[f] = chron_cursor;
                    }
                }
            }
        }

        if sampled.is_empty() {
            return 0;
        }
        sort_and_coalesce_sparse_mix(&mut sampled);
        let n_mixed = sampled.len();
        mix_sparse_sorted(
            &mut self.columns,
            0,
            &sampled,
            nm,
            merge_tol,
            min_thick,
            max_layers,
        );
        for &(f, _) in &sampled {
            if f < regolith_thickness.len() {
                regolith_thickness[f] =
                    self.columns[f].regolith_thickness(DEFAULT_REGOLITH_THRESHOLD);
            }
        }
        n_mixed
    }

    /// Flush deferred subpixel Poisson vertical overturning across all mesh faces up to
    /// `tracker.chron_cursor` in a single allocation-free parallel pass.
    pub fn flush_lazy_poisson_all(
        &mut self,
        tracker: &mut LazyPoissonTracker<'_>,
        regolith_thickness: &mut [f64],
        update_regolith: bool,
    ) -> usize {
        let nm = self.n_materials();
        let Some(seed_base) = tracker.seed_base else {
            return 0;
        };
        if nm == 0 || !tracker.has_any_rate || tracker.chron_cursor <= 0.0 {
            return 0;
        }
        let n = self.n_face.min(tracker.face_to_bin.len());
        if n == 0 {
            return 0;
        }
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let LazyPoissonTracker {
            plan,
            ref unit_lambdas,
            ref log_depths,
            ref face_to_bin,
            ref mut face_last_chron,
            chron_cursor,
            ..
        } = *tracker;
        let bins = &plan.bins;

        if update_regolith && regolith_thickness.len() >= n {
            if n >= 2048 {
                self.columns[..n]
                    .par_iter_mut()
                    .zip(&mut face_last_chron[..n])
                    .zip(&face_to_bin[..n])
                    .zip(&mut regolith_thickness[..n])
                    .enumerate()
                    .with_min_len(2048)
                    .map(|(f, (((col, last_c), &b), rt))| {
                        let prev_c = *last_c;
                        if chron_cursor <= prev_c {
                            return 0usize;
                        }
                        *last_c = chron_cursor;
                        if b == u32::MAX {
                            return 0usize;
                        }
                        if let Some(z) = sample_lazy_poisson_depth(
                            bins,
                            unit_lambdas,
                            log_depths,
                            f,
                            b as usize,
                            prev_c,
                            chron_cursor,
                            seed_base,
                            col,
                            merge_tol,
                        ) {
                            col.mix_top(z, nm, merge_tol, min_thick, max_layers);
                            *rt = col.regolith_thickness(DEFAULT_REGOLITH_THRESHOLD);
                            1usize
                        } else {
                            0usize
                        }
                    })
                    .sum()
            } else {
                let mut n_mixed = 0usize;
                for f in 0..n {
                    let prev_c = face_last_chron[f];
                    if chron_cursor <= prev_c {
                        continue;
                    }
                    face_last_chron[f] = chron_cursor;
                    let b = face_to_bin[f];
                    if b == u32::MAX {
                        continue;
                    }
                    if let Some(z) = sample_lazy_poisson_depth(
                        bins,
                        unit_lambdas,
                        log_depths,
                        f,
                        b as usize,
                        prev_c,
                        chron_cursor,
                        seed_base,
                        &self.columns[f],
                        merge_tol,
                    ) {
                        self.columns[f].mix_top(z, nm, merge_tol, min_thick, max_layers);
                        regolith_thickness[f] =
                            self.columns[f].regolith_thickness(DEFAULT_REGOLITH_THRESHOLD);
                        n_mixed += 1;
                    }
                }
                n_mixed
            }
        } else if n >= 2048 {
            self.columns[..n]
                .par_iter_mut()
                .zip(&mut face_last_chron[..n])
                .zip(&face_to_bin[..n])
                .enumerate()
                .with_min_len(2048)
                .map(|(f, ((col, last_c), &b))| {
                    let prev_c = *last_c;
                    if chron_cursor <= prev_c {
                        return 0usize;
                    }
                    *last_c = chron_cursor;
                    if b == u32::MAX {
                        return 0usize;
                    }
                    if let Some(z) = sample_lazy_poisson_depth(
                        bins,
                        unit_lambdas,
                        log_depths,
                        f,
                        b as usize,
                        prev_c,
                        chron_cursor,
                        seed_base,
                        col,
                        merge_tol,
                    ) {
                        col.mix_top(z, nm, merge_tol, min_thick, max_layers);
                        1usize
                    } else {
                        0usize
                    }
                })
                .sum()
        } else {
            let mut n_mixed = 0usize;
            for f in 0..n {
                let prev_c = face_last_chron[f];
                if chron_cursor <= prev_c {
                    continue;
                }
                face_last_chron[f] = chron_cursor;
                let b = face_to_bin[f];
                if b == u32::MAX {
                    continue;
                }
                if let Some(z) = sample_lazy_poisson_depth(
                    bins,
                    unit_lambdas,
                    log_depths,
                    f,
                    b as usize,
                    prev_c,
                    chron_cursor,
                    seed_base,
                    &self.columns[f],
                    merge_tol,
                ) {
                    self.columns[f].mix_top(z, nm, merge_tol, min_thick, max_layers);
                    n_mixed += 1;
                }
            }
            n_mixed
        }
    }

    /// Evaluate per-bin Poisson overturn probabilities from a prebuilt [`PoissonMixingPlan`] and cumulative
    /// crater counts `n_formed`, then apply stochastic vertical mixing in one Rust pass.
    pub fn apply_poisson_mixing_plan(
        &mut self,
        plan: &PoissonMixingPlan,
        n_formed: &[f64],
        seed: u64,
    ) -> Result<usize> {
        let Some(probs_owned) = plan.evaluate_probs(n_formed)? else {
            return Ok(0);
        };
        let bin_fi: Vec<&[usize]> = plan
            .bins
            .iter()
            .map(|b| b.face_indices.as_slice())
            .collect();
        let bin_depths: Vec<&[f64]> = plan.bins.iter().map(|b| b.depths.as_slice()).collect();
        let bin_probs: Vec<&[f64]> = probs_owned.iter().map(|p| p.as_slice()).collect();
        self.apply_poisson_mixing_binned(&bin_fi, &bin_depths, &bin_probs, seed)
    }

    /// Per-face count of explicit layers.
    pub fn layer_counts(&self) -> Array1<u64> {
        Array1::from_vec(self.columns.iter().map(|c| c.layers.len() as u64).collect())
    }

    /// Return the total volume [m^3] of each material above a fixed elevation `datum` across
    /// `face_indices` (or all faces if `None`), including both explicit layers and the underlying
    /// semi-infinite basement down to `datum`.
    ///
    /// Because this accounts for material compressed into or excavated from the basement, it is
    /// strictly conserved under lateral diffusion, slope collapse, vertical mixing, and layer
    /// compression whenever `datum` lies below the deepest disturbance.
    pub fn material_volumes_above_datum(
        &self,
        face_area: ArrayView1<'_, f64>,
        face_elevation: ArrayView1<'_, f64>,
        datum: f64,
        face_indices: Option<&[usize]>,
    ) -> Vec<f64> {
        let nm = self.n_materials();
        let mut vols = vec![0.0_f64; nm];
        if nm == 0 {
            return vols;
        }
        let mut accum_face = |col: &FaceColumn, area: f64, elev: f64| {
            if non_positive_or_nan(area) {
                return;
            }
            let mut rem = (elev - datum).max(0.0);
            for l in col.layers.iter().rev() {
                if non_positive_or_nan(rem) {
                    break;
                }
                let take = l.thickness.min(rem);
                let lv = take * area;
                for (vol, &frac) in vols.iter_mut().zip(l.fractions.iter()) {
                    *vol += lv * frac;
                }
                rem -= take;
            }
            if rem > 0.0 && col.basement_id < nm {
                vols[col.basement_id] += rem * area;
            }
        };
        match face_indices {
            Some(indices) => {
                for (i, &g) in indices.iter().enumerate() {
                    if g < self.n_face {
                        accum_face(&self.columns[g], face_area[i], face_elevation[i]);
                    }
                }
            }
            None => {
                for g in 0..self.n_face {
                    accum_face(&self.columns[g], face_area[g], face_elevation[g]);
                }
            }
        }
        vols
    }

    /// Return the total volume [m^3] of each material currently stored in explicit layers across
    /// `face_indices` (or all faces if `None`). Useful for volume-conservation auditing.
    pub fn explicit_material_volumes(
        &self,
        face_area: ArrayView1<'_, f64>,
        face_indices: Option<&[usize]>,
    ) -> Vec<f64> {
        let nm = self.n_materials();
        let mut vols = vec![0.0_f64; nm];
        if nm == 0 {
            return vols;
        }
        match face_indices {
            Some(indices) => {
                for (i, &g) in indices.iter().enumerate() {
                    let area = face_area[i];
                    if g < self.n_face && area > 0.0 {
                        for l in &self.columns[g].layers {
                            let lv = l.thickness * area;
                            for (vol, &frac) in vols.iter_mut().zip(l.fractions.iter()) {
                                *vol += lv * frac;
                            }
                        }
                    }
                }
            }
            None => {
                for (g, col) in self.columns.iter().enumerate() {
                    let area = face_area[g];
                    if area > 0.0 {
                        for l in &col.layers {
                            let lv = l.thickness * area;
                            for (vol, &frac) in vols.iter_mut().zip(l.fractions.iter()) {
                                *vol += lv * frac;
                            }
                        }
                    }
                }
            }
        }
        vols
    }

    /// Apply exact volume-conserving lateral material transport across mesh edges on either a
    /// local region (`face_indices = Some(...)`) or the full surface (`None`).
    pub fn apply_lateral_transport_subset(
        &mut self,
        face_indices: Option<&[usize]>,
        face_area: ArrayView1<'_, f64>,
        transfers: &[crate::surface::EdgeTransfer],
    ) {
        let nm = self.n_materials();
        if nm == 0 || transfers.is_empty() {
            return;
        }
        let cfg = self.transport_config();
        match face_indices {
            Some(indices) => {
                struct SubsetGuard<'a> {
                    stack_cols: &'a mut [FaceColumn],
                    indices: &'a [usize],
                    local_cols: Vec<FaceColumn>,
                }
                impl Drop for SubsetGuard<'_> {
                    fn drop(&mut self) {
                        for (&g, col) in self.indices.iter().zip(self.local_cols.drain(..)) {
                            self.stack_cols[g] = col;
                        }
                    }
                }
                let local_cols: Vec<FaceColumn> = indices
                    .iter()
                    .map(|&g| std::mem::replace(&mut self.columns[g], FaceColumn::new(0)))
                    .collect();
                let mut guard = SubsetGuard {
                    stack_cols: &mut self.columns,
                    indices,
                    local_cols,
                };
                apply_lateral_transport(&mut guard.local_cols, face_area, transfers, &cfg);
            }
            None => {
                apply_lateral_transport(&mut self.columns, face_area, transfers, &cfg);
            }
        }
    }

    /// Return `true` if any layer across the mesh carries sparse age entries.
    pub fn has_any_ages(&self) -> bool {
        if self.columns.len() >= 2048 {
            self.columns
                .par_iter()
                .any(|col| col.layers.iter().any(|l| !l.age_bins.is_empty()))
        } else {
            self.columns
                .iter()
                .any(|col| col.layers.iter().any(|l| !l.age_bins.is_empty()))
        }
    }

    /// Build the JSON metadata attributes dictionary describing this `CompositionStack`.
    pub fn metadata_attrs(&self) -> serde_json::Map<String, serde_json::Value> {
        use serde_json::Value;
        let mut attrs = serde_json::Map::new();
        if let Ok(v) = serde_json::to_value(&self.materials) {
            attrs.insert("materials".to_string(), v);
        }
        if let Ok(v) = serde_json::to_value(self.transport_mode) {
            attrs.insert("transport_mode".to_string(), v);
        }
        attrs.insert(
            "merge_tolerance".to_string(),
            Value::from(self.merge_tolerance),
        );
        attrs.insert(
            "min_layer_thickness".to_string(),
            Value::from(self.min_layer_thickness),
        );
        attrs.insert(
            "max_layers_per_face".to_string(),
            Value::from(self.max_layers_per_face as u64),
        );
        attrs.insert(
            "secondary_mixing_factor".to_string(),
            Value::from(self.secondary_mixing_factor),
        );
        if let Ok(v) = serde_json::to_value(self.secondary_mixing_params) {
            attrs.insert("secondary_mixing_params".to_string(), v);
        }
        if let Some(ab) = self.age_bin_config
            && let Ok(v) = serde_json::to_value(ab)
        {
            attrs.insert("age_bin_config".to_string(), v);
        }
        if !self.glass_productions.is_empty()
            && let Ok(v) = serde_json::to_value(&self.glass_productions)
        {
            attrs.insert("glass_productions".to_string(), v);
        }
        if let Some(eid) = self.ejecta_material_id {
            attrs.insert("ejecta_material_id".to_string(), Value::from(eid as u64));
        }
        if let Some(bid) = self.breccia_material_id {
            attrs.insert("breccia_material_id".to_string(), Value::from(bid as u64));
        }
        let first_base = self.columns.first().map(|c| c.basement_id).unwrap_or(0);
        if self.columns.iter().all(|c| c.basement_id == first_base) {
            attrs.insert(
                "basement_uniform".to_string(),
                Value::from(first_base as u64),
            );
        } else {
            let bases: Vec<u64> = self.columns.iter().map(|c| c.basement_id as u64).collect();
            if let Ok(v) = serde_json::to_value(bases) {
                attrs.insert("basement_per_face".to_string(), v);
            }
        }
        let first_frag = self
            .columns
            .first()
            .map(|c| c.basement_fragmented)
            .unwrap_or(0.0);
        if self
            .columns
            .iter()
            .all(|c| (c.basement_fragmented - first_frag).abs() <= 1e-12)
        {
            attrs.insert(
                "basement_fragmented_uniform".to_string(),
                Value::from(first_frag),
            );
        } else {
            let frags: Vec<f64> = self.columns.iter().map(|c| c.basement_fragmented).collect();
            if let Ok(v) = serde_json::to_value(frags) {
                attrs.insert("basement_fragmented_per_face".to_string(), v);
            }
        }
        attrs
    }

    fn resolve_mat_names<'a>(&'a self, material_names: &'a [String]) -> Vec<&'a str> {
        let nm = self.n_materials();
        if material_names.len() == nm {
            material_names.iter().map(String::as_str).collect()
        } else {
            self.materials.iter().map(|m| m.name.as_str()).collect()
        }
    }

    /// Return the [`RaggedSchema`] corresponding to [`Self::to_csr`].
    pub fn ragged_schema(&self, material_names: &[String], has_any_ages: bool) -> RaggedSchema {
        let names = self.resolve_mat_names(material_names);
        let mut fields = BTreeMap::new();
        fields.insert("thickness".to_string(), RaggedDtype::F64);
        fields.insert("fragmented".to_string(), RaggedDtype::F32);
        for name in names {
            fields.insert(name.to_string(), RaggedDtype::F32);
        }
        if has_any_ages {
            let mut inner_fields = BTreeMap::new();
            inner_fields.insert("key".to_string(), RaggedDtype::U32);
            inner_fields.insert("frac".to_string(), RaggedDtype::F32);
            RaggedSchema::NestedRecord {
                outer_fields: fields,
                inner_field_name: "age_entries".to_string(),
                inner_fields,
            }
        } else {
            RaggedSchema::Record { fields }
        }
    }

    /// Compute canonical 128-bit per-face hashes matching [`crate::surface::ragged::RaggedFaceData::face_hashes`]
    /// without constructing a `RaggedFaceData` or `RaggedCsr`.
    pub fn ragged_face_hashes(&self, material_names: &[String], has_any_ages: bool) -> Vec<u128> {
        #[derive(Clone, Copy)]
        enum FieldKind {
            Thickness,
            Fragmented,
            Material(usize),
        }
        let names = self.resolve_mat_names(material_names);
        let mut ordered: Vec<(&str, FieldKind)> = Vec::with_capacity(names.len() + 2);
        ordered.push(("thickness", FieldKind::Thickness));
        ordered.push(("fragmented", FieldKind::Fragmented));
        for (m, &nm_str) in names.iter().enumerate() {
            ordered.push((nm_str, FieldKind::Material(m)));
        }
        ordered.sort_unstable_by(|a, b| a.0.cmp(b.0));

        let hash_col = |col: &FaceColumn| -> u128 {
            let n_l = col.layers.len();
            if n_l == 0 {
                return 0;
            }
            let mut h = Xxh3::new();
            h.update(&(n_l as u64).to_le_bytes());
            for &(_, kind) in &ordered {
                match kind {
                    FieldKind::Thickness => {
                        for l in &col.layers {
                            h.update(&l.thickness.to_bits().to_le_bytes());
                        }
                    }
                    FieldKind::Fragmented => {
                        for l in &col.layers {
                            h.update(&(l.fragmented_fraction as f32).to_bits().to_le_bytes());
                        }
                    }
                    FieldKind::Material(m) => {
                        for l in &col.layers {
                            let v = l.fractions.get(m).copied().unwrap_or(0.0) as f32;
                            h.update(&v.to_bits().to_le_bytes());
                        }
                    }
                }
            }
            if has_any_ages {
                let mut ioff = 0u64;
                h.update(&0u64.to_le_bytes());
                for l in &col.layers {
                    ioff += l.age_bins.len() as u64;
                    h.update(&ioff.to_le_bytes());
                }
                // Sorted inner_fields order: "frac" (F32) then "key" (U32)
                for l in &col.layers {
                    for e in l.age_bins.iter() {
                        h.update(&e.val.to_bits().to_le_bytes());
                    }
                }
                for l in &col.layers {
                    for e in l.age_bins.iter() {
                        h.update(&e.key.to_le_bytes());
                    }
                }
            }
            let d = h.digest128();
            if d == 0 { 1 } else { d }
        };

        if self.n_face >= 2048 {
            self.columns.par_iter().map(hash_col).collect()
        } else {
            self.columns.iter().map(hash_col).collect()
        }
    }

    /// Pack all face columns directly into a [`RaggedCsr`] in parallel via Rayon without materializing
    /// intermediate per-face `BTreeMap`s or `RaggedFaceData`.
    pub fn to_csr(
        &self,
        material_names: &[String],
        attrs: serde_json::Map<String, serde_json::Value>,
    ) -> RaggedCsr {
        let has_any_ages = self.has_any_ages();
        self.to_csr_with_mode(material_names, attrs, has_any_ages)
    }

    pub(crate) fn to_csr_with_mode(
        &self,
        material_names: &[String],
        attrs: serde_json::Map<String, serde_json::Value>,
        has_any_ages: bool,
    ) -> RaggedCsr {
        let mut full_attrs = self.metadata_attrs();
        for (k, v) in attrs {
            full_attrs.insert(k, v);
        }
        let nm = self.n_materials();
        let names = self.resolve_mat_names(material_names);
        let schema = self.ragged_schema(material_names, has_any_ages);

        const CHUNK_SIZE: usize = 4096;
        struct ChunkBuf {
            layer_counts: Vec<u64>,
            thicks: Vec<f64>,
            frags: Vec<f32>,
            mats: Vec<Vec<f32>>,
            inner_counts: Vec<u64>,
            keys: Vec<u32>,
            vals: Vec<f32>,
        }

        let pack_chunk = |slice: &[FaceColumn]| -> ChunkBuf {
            let mut layer_counts = Vec::with_capacity(slice.len());
            let total_l: usize = slice.iter().map(|c| c.layers.len()).sum();
            let mut thicks = Vec::with_capacity(total_l);
            let mut frags = Vec::with_capacity(total_l);
            let mut mats: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(total_l)).collect();
            let total_e: usize = if has_any_ages {
                slice
                    .iter()
                    .flat_map(|c| c.layers.iter())
                    .map(|l| l.age_bins.len())
                    .sum()
            } else {
                0
            };
            let mut inner_counts = if has_any_ages {
                Vec::with_capacity(total_l)
            } else {
                Vec::new()
            };
            let mut keys = Vec::with_capacity(total_e);
            let mut vals = Vec::with_capacity(total_e);

            for col in slice {
                layer_counts.push(col.layers.len() as u64);
                for l in &col.layers {
                    thicks.push(l.thickness);
                    frags.push(l.fragmented_fraction as f32);
                    for (m, mv) in mats.iter_mut().enumerate() {
                        mv.push(l.fractions.get(m).copied().unwrap_or(0.0) as f32);
                    }
                    if has_any_ages {
                        inner_counts.push(l.age_bins.len() as u64);
                        for &e in l.age_bins.iter() {
                            keys.push(e.key);
                            vals.push(e.val);
                        }
                    }
                }
            }
            ChunkBuf {
                layer_counts,
                thicks,
                frags,
                mats,
                inner_counts,
                keys,
                vals,
            }
        };

        let chunks: Vec<ChunkBuf> = if self.n_face >= CHUNK_SIZE {
            self.columns
                .par_chunks(CHUNK_SIZE)
                .map(pack_chunk)
                .collect()
        } else {
            vec![pack_chunk(&self.columns)]
        };

        let total_layers: usize = chunks.iter().map(|c| c.thicks.len()).sum();
        let mut outer_offsets = Vec::with_capacity(self.n_face + 1);
        outer_offsets.push(0u64);
        let mut acc = 0u64;
        for c in &chunks {
            for &cnt in &c.layer_counts {
                acc += cnt;
                outer_offsets.push(acc);
            }
        }

        let mut thicks = Vec::with_capacity(total_layers);
        let mut frags = Vec::with_capacity(total_layers);
        let mut mats: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(total_layers)).collect();
        for c in &chunks {
            thicks.extend_from_slice(&c.thicks);
            frags.extend_from_slice(&c.frags);
            for (m, mv) in mats.iter_mut().enumerate() {
                mv.extend_from_slice(&c.mats[m]);
            }
        }

        let mut outer_cols = BTreeMap::new();
        outer_cols.insert("thickness".to_string(), RaggedCol::F64(thicks));
        outer_cols.insert("fragmented".to_string(), RaggedCol::F32(frags));
        for (name, mv) in names.into_iter().zip(mats) {
            outer_cols.insert(name.to_string(), RaggedCol::F32(mv));
        }

        let (inner_offsets, inner_cols) = if has_any_ages {
            let total_entries: usize = chunks.iter().map(|c| c.keys.len()).sum();
            let mut ioff = Vec::with_capacity(total_layers + 1);
            ioff.push(0u64);
            let mut iacc = 0u64;
            for c in &chunks {
                for &ic in &c.inner_counts {
                    iacc += ic;
                    ioff.push(iacc);
                }
            }
            let mut keys = Vec::with_capacity(total_entries);
            let mut vals = Vec::with_capacity(total_entries);
            for c in &chunks {
                keys.extend_from_slice(&c.keys);
                vals.extend_from_slice(&c.vals);
            }
            let mut icols = BTreeMap::new();
            icols.insert("key".to_string(), RaggedCol::U32(keys));
            icols.insert("frac".to_string(), RaggedCol::F32(vals));
            (Some(ioff), icols)
        } else {
            (None, BTreeMap::new())
        };

        RaggedCsr {
            schema,
            n_face: self.n_face,
            attrs: full_attrs,
            outer_offsets,
            outer_cols,
            inner_offsets,
            inner_cols,
        }
    }

    /// Pack only `face_indices` into a sparse patch [`RaggedCsr`] without touching unchanged faces.
    pub fn to_csr_subset(
        &self,
        face_indices: &[usize],
        material_names: &[String],
        attrs: serde_json::Map<String, serde_json::Value>,
        has_any_ages: bool,
    ) -> Result<RaggedCsr> {
        self.check_face_indices(Some(face_indices))?;
        let mut full_attrs = self.metadata_attrs();
        for (k, v) in attrs {
            full_attrs.insert(k, v);
        }
        let nm = self.n_materials();
        let names = self.resolve_mat_names(material_names);
        let schema = self.ragged_schema(material_names, has_any_ages);

        let n_out = face_indices.len();
        let total_l: usize = face_indices
            .iter()
            .map(|&fi| self.columns[fi].layers.len())
            .sum();
        let mut outer_offsets = Vec::with_capacity(n_out + 1);
        outer_offsets.push(0u64);
        let mut thicks = Vec::with_capacity(total_l);
        let mut frags = Vec::with_capacity(total_l);
        let mut mats: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(total_l)).collect();

        let total_e: usize = if has_any_ages {
            face_indices
                .iter()
                .flat_map(|&fi| self.columns[fi].layers.iter())
                .map(|l| l.age_bins.len())
                .sum()
        } else {
            0
        };
        let mut ioff = if has_any_ages {
            let mut v = Vec::with_capacity(total_l + 1);
            v.push(0u64);
            v
        } else {
            Vec::new()
        };
        let mut keys = Vec::with_capacity(total_e);
        let mut vals = Vec::with_capacity(total_e);

        let mut oacc = 0u64;
        let mut iacc = 0u64;
        for &fi in face_indices {
            let col = &self.columns[fi];
            oacc += col.layers.len() as u64;
            outer_offsets.push(oacc);
            for l in &col.layers {
                thicks.push(l.thickness);
                frags.push(l.fragmented_fraction as f32);
                for (m, mv) in mats.iter_mut().enumerate() {
                    mv.push(l.fractions.get(m).copied().unwrap_or(0.0) as f32);
                }
                if has_any_ages {
                    iacc += l.age_bins.len() as u64;
                    ioff.push(iacc);
                    for &e in l.age_bins.iter() {
                        keys.push(e.key);
                        vals.push(e.val);
                    }
                }
            }
        }

        let mut outer_cols = BTreeMap::new();
        outer_cols.insert("thickness".to_string(), RaggedCol::F64(thicks));
        outer_cols.insert("fragmented".to_string(), RaggedCol::F32(frags));
        for (name, mv) in names.into_iter().zip(mats) {
            outer_cols.insert(name.to_string(), RaggedCol::F32(mv));
        }

        let (inner_offsets, inner_cols) = if has_any_ages {
            let mut icols = BTreeMap::new();
            icols.insert("key".to_string(), RaggedCol::U32(keys));
            icols.insert("frac".to_string(), RaggedCol::F32(vals));
            (Some(ioff), icols)
        } else {
            (None, BTreeMap::new())
        };

        Ok(RaggedCsr {
            schema,
            n_face: n_out,
            attrs: full_attrs,
            outer_offsets,
            outer_cols,
            inner_offsets,
            inner_cols,
        })
    }
}
