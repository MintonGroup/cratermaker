//! Global mesh-wide `CompositionStack` queries, vertical mixing, and parallel column dispatch.

use super::age::AgeEntry;
use super::column::{FaceColumn, Layer};
use super::physics::{PoissonMixingPlan, SecondaryMixingParams};
use super::transport::{CraterTransportConfig, apply_lateral_transport};
use super::types::{
    AgeBinConfig, DEFAULT_GLASS_FRACTION, DEFAULT_GLASS_ONSET_RADIUS_RATIO,
    DEFAULT_MAX_LAYERS_PER_FACE, DEFAULT_MERGE_TOLERANCE_M, DEFAULT_MIN_LAYER_THICKNESS_M,
    DEFAULT_SECONDARY_MIXING_FACTOR, GlassProductionConfig, MaterialSpec, SampledCoreArrays,
    TransportMode, default_albedo, hash_unit_f64, non_positive_or_nan,
};
use crate::math::linspace;
use crate::{CratermakerError, Result};
use ndarray::{Array1, ArrayView1};
use rayon::prelude::*;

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
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi].regolith_thickness(threshold))
                .collect(),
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
        if n_mixed >= 64 {
            let mut z_mix = vec![0.0_f64; self.n_face];
            for &(f, z) in &sampled {
                z_mix[f] = z;
            }
            self.columns
                .par_iter_mut()
                .zip(z_mix.par_iter())
                .for_each(|(col, &z)| {
                    if z > 0.0 {
                        col.mix_top(z, nm, merge_tol, min_thick, max_layers);
                    }
                });
        } else {
            for (f, z_mix) in sampled {
                self.columns[f].mix_top(z_mix, nm, merge_tol, min_thick, max_layers);
            }
        }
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
        let mut z_mix = vec![0.0_f64; self.n_face];
        let mut total_sampled = 0usize;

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
            let p_max = probs[0];
            let n_bins = depths.len();
            let log_depths: Vec<f64> = depths.iter().map(|&d| d.ln()).collect();
            let bin_seed = seed ^ ((b as u64).wrapping_add(1)).wrapping_mul(0xD1B5_4A32_D192_ED03);

            let sample_face = |f: usize| -> Option<(usize, f64)> {
                if f >= self.n_face {
                    return None;
                }
                let col = &self.columns[f];
                if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                    return None;
                }
                let face_seed = bin_seed ^ (f as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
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
                let z = if lo + 1 < n_bins && probs[lo] > probs[lo + 1] {
                    let frac = (probs[lo] - u) / (probs[lo] - probs[lo + 1]);
                    (log_depths[lo] + frac * (log_depths[lo + 1] - log_depths[lo])).exp()
                } else {
                    depths[lo]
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

            let sampled: Vec<(usize, f64)> = if fi.len() >= 1024 {
                fi.par_iter()
                    .filter_map(|&face_i| sample_face(face_i))
                    .collect()
            } else {
                fi.iter()
                    .filter_map(|&face_i| sample_face(face_i))
                    .collect()
            };
            total_sampled += sampled.len();
            for (f, z) in sampled {
                if z > z_mix[f] {
                    z_mix[f] = z;
                }
            }
        }

        if total_sampled == 0 {
            return Ok(0);
        }

        self.columns
            .par_iter_mut()
            .zip(z_mix.par_iter())
            .for_each(|(col, &z)| {
                if z > 0.0 {
                    col.mix_top(z, nm, merge_tol, min_thick, max_layers);
                }
            });
        Ok(total_sampled)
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
}
