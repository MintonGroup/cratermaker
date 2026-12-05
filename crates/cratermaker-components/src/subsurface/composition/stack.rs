//! Global mesh-wide `CompositionStack` queries, vertical mixing, and parallel column dispatch.

use super::age::AgeEntry;
use super::column::{FaceColumn, Layer};
use super::physics::{PoissonMixingPlan, SecondaryMixingParams};
use super::transport::{CraterTransportConfig, apply_lateral_transport};
use super::types::{
    AgeBinConfig, GlassProductionConfig, MaterialSpec, SampledCoreArrays, TransportMode,
    default_albedo, non_positive_or_nan, splitmix64_unit_f64,
};
use ndarray::{Array1, ArrayView1};
use rayon::prelude::*;

/// Global per-face compositional stratigraphy container backed by Rust vectors.
#[derive(Clone, Debug)]
pub struct CompositionStack {
    pub n_face: usize,
    pub materials: Vec<MaterialSpec>,
    pub columns: Vec<FaceColumn>,
    pub merge_tolerance: f64,
    pub min_layer_thickness: f64,
    pub max_layers_per_face: usize,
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
    pub fn new(n_face: usize) -> Self {
        Self {
            n_face,
            materials: Vec::new(),
            columns: (0..n_face).map(|_| FaceColumn::new(0)).collect(),
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.1,
            secondary_mixing_params: SecondaryMixingParams::default(),
            age_bin_config: None,
            glass_productions: Vec::new(),
            ejecta_material_id: None,
            breccia_material_id: None,
        }
    }

    pub fn set_deposit_materials(
        &mut self,
        ejecta: Option<&str>,
        breccia: Option<&str>,
    ) -> Result<(), String> {
        let eid = match ejecta {
            Some(name) => Some(
                self.material_index(name)
                    .ok_or_else(|| format!("Unknown ejecta material '{name}'"))?,
            ),
            None => None,
        };
        let bid = match breccia {
            Some(name) => Some(
                self.material_index(name)
                    .ok_or_else(|| format!("Unknown breccia material '{name}'"))?,
            ),
            None => None,
        };
        self.ejecta_material_id = eid;
        self.breccia_material_id = bid;
        Ok(())
    }

    pub fn set_age_bins(
        &mut self,
        time_start: f64,
        time_end: f64,
        bin_width: f64,
    ) -> Result<(), String> {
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
    ) -> Result<(), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let source_material_id = match source_material {
            Some(name) => Some(
                self.material_index(name)
                    .ok_or_else(|| format!("Unknown source material {name:?}"))?,
            ),
            None => None,
        };
        if !glass_fraction.is_finite() || !(0.0..=1.0).contains(&glass_fraction) {
            return Err("glass_fraction must be in [0, 1]".into());
        }
        if !onset_radius_ratio.is_finite() || onset_radius_ratio < 0.0 {
            return Err("onset_radius_ratio must be finite and non-negative".into());
        }
        if !shock_radius_ratio.is_finite() || shock_radius_ratio < 1.0 {
            return Err("shock_radius_ratio must be >= 1.0".into());
        }
        if !melt_energy.is_finite() || melt_energy <= 0.0 {
            return Err("melt_energy must be positive".into());
        }
        if let Some(d) = min_crater_distance
            && (!d.is_finite() || d < 0.0)
        {
            return Err("min_crater_distance must be finite and non-negative".into());
        }
        if let Some(d) = max_crater_distance
            && (!d.is_finite() || d < 0.0)
        {
            return Err("max_crater_distance must be finite and non-negative".into());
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
        face_indices: Option<&[i64]>,
    ) -> Result<(Vec<f64>, Vec<f64>), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let cfg = self
            .age_bin_config
            .ok_or_else(|| "Age bins are not configured; call set_age_bins() first".to_string())?;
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
                    .map(|&fi| self.columns[fi as usize].surface_age_histogram(idx, depth, n_bins))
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

    pub fn n_materials(&self) -> usize {
        self.materials.len()
    }

    pub fn material_index(&self, name: &str) -> Option<usize> {
        self.materials.iter().position(|m| m.name == name)
    }

    /// Register a new material, extending all existing layer fraction vectors with `0.0`.
    pub fn add_material(&mut self, spec: MaterialSpec) -> Result<usize, String> {
        if !spec.albedo.is_finite() || !(0.0..=1.0).contains(&spec.albedo) {
            return Err(format!(
                "Material albedo must be between 0.0 and 1.0, got {}",
                spec.albedo
            ));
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
    pub fn set_basement_uniform(
        &mut self,
        material_name: &str,
        fragmented: f64,
    ) -> Result<(), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let frag = fragmented.clamp(0.0, 1.0);
        for col in &mut self.columns {
            col.basement_id = idx;
            col.basement_fragmented = frag;
        }
        Ok(())
    }

    /// Set the semi-infinite basement material per face from an array of material indices.
    pub fn set_basement_per_face(
        &mut self,
        basement_ids: &[usize],
        fragmented: f64,
    ) -> Result<(), String> {
        if basement_ids.len() != self.n_face {
            return Err(format!(
                "basement_ids length ({}) does not match n_face ({})",
                basement_ids.len(),
                self.n_face
            ));
        }
        let nm = self.n_materials();
        if basement_ids.iter().any(|&id| id >= nm) {
            return Err(format!("basement_id out of bounds (n_materials={nm})"));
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
    ) -> Result<(), String> {
        if thicknesses.len() != self.n_face {
            return Err(format!(
                "thicknesses length ({}) does not match n_face ({})",
                thicknesses.len(),
                self.n_face
            ));
        }
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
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
        face_indices: Option<&[i64]>,
    ) -> Array1<f64> {
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.regolith_thickness(threshold))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi as usize].regolith_thickness(threshold))
                .collect(),
        };
        Array1::from_vec(out)
    }

    /// Compute total integrated fragmented (regolith) thickness (m) across all explicit layers per face.
    pub fn fragmented_thickness(&self, face_indices: Option<&[i64]>) -> Array1<f64> {
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.fragmented_thickness())
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi as usize].fragmented_thickness())
                .collect(),
        };
        Array1::from_vec(out)
    }

    /// Compute total integrated thickness (m) of a specific material across all explicit layers per face.
    pub fn material_thickness(
        &self,
        material: &str,
        face_indices: Option<&[i64]>,
    ) -> Result<Array1<f64>, String> {
        let mid = self
            .material_index(material)
            .ok_or_else(|| format!("Unknown material '{material}'"))?;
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
                .map(|&fi| col_thick(&self.columns[fi as usize]))
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute thickness-weighted average fragmented fraction over the top `depth` meters per face.
    pub fn surface_fragmented_fraction(
        &self,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Array1<f64> {
        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.surface_fragmented_fraction(depth))
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| self.columns[fi as usize].surface_fragmented_fraction(depth))
                .collect(),
        };
        Array1::from_vec(out)
    }

    /// Compute the surface fraction of `material_name` averaged over the top `depth` meters
    /// for all faces (or a subset of `face_indices`).
    pub fn surface_fraction(
        &self,
        material_name: &str,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Result<Array1<f64>, String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
        let nm = self.n_materials();

        let out: Vec<f64> = match face_indices {
            None => self
                .columns
                .par_iter()
                .map(|col| col.surface_fractions(depth, nm)[idx])
                .collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| {
                    let f = fi as usize;
                    if f < self.n_face {
                        self.columns[f].surface_fractions(depth, nm)[idx]
                    } else {
                        f64::NAN
                    }
                })
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Compute the surface albedo (weighted sum of material albedos) averaged over the top
    /// `depth` meters for all faces (or a subset of `face_indices`).
    pub fn surface_albedo(
        &self,
        depth: f64,
        face_indices: Option<&[i64]>,
    ) -> Result<Array1<f64>, String> {
        let nm = self.n_materials();
        if nm == 0 {
            let len = face_indices.map_or(self.n_face, |fi| fi.len());
            return Ok(Array1::from_elem(len, default_albedo()));
        }
        let albedos: Vec<f64> = self.materials.iter().map(|m| m.albedo).collect();
        let eval_col = |col: &FaceColumn| -> f64 {
            let fracs = col.surface_fractions(depth, nm);
            fracs
                .iter()
                .zip(albedos.iter())
                .map(|(&f, &a)| f * a)
                .sum::<f64>()
                .clamp(0.0, 1.0)
        };
        let out: Vec<f64> = match face_indices {
            None => self.columns.par_iter().map(eval_col).collect(),
            Some(indices) => indices
                .par_iter()
                .map(|&fi| {
                    let f = fi as usize;
                    if f < self.n_face {
                        eval_col(&self.columns[f])
                    } else {
                        f64::NAN
                    }
                })
                .collect(),
        };
        Ok(Array1::from_vec(out))
    }

    /// Sample a virtual drill core on face `face_index` down to `max_depth` meters.
    pub fn sample_core(
        &self,
        face_index: usize,
        max_depth: f64,
    ) -> Result<Vec<(f64, Vec<f64>, f64)>, String> {
        if face_index >= self.n_face {
            return Err(format!(
                "face_index {face_index} out of bounds (n_face={})",
                self.n_face
            ));
        }
        Ok(self.columns[face_index].sample_core(max_depth, self.n_materials()))
    }

    /// Sample a virtual drill core on `face_index` down to `max_depth` meters and return dense
    /// `(thicknesses, material_fractions_2d, fragmented_fractions)` arrays.
    pub fn sample_core_arrays(
        &self,
        face_index: usize,
        max_depth: f64,
    ) -> Result<SampledCoreArrays, String> {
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
    pub fn set_secondary_mixing_factor(&mut self, factor: f64) -> Result<(), String> {
        if !factor.is_finite() || factor < 0.0 {
            return Err("secondary_mixing_factor must be finite and non-negative".into());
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
    ) -> Result<(), String> {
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
    pub fn apply_vertical_mixing(&mut self, mixing_depths: &[f64]) -> Result<(), String> {
        if mixing_depths.len() != self.n_face {
            return Err(format!(
                "mixing_depths length ({}) does not match n_face ({})",
                mixing_depths.len(),
                self.n_face
            ));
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
    ///
    /// `depths` must be strictly increasing positive depths (m) and `probs` must be the corresponding
    /// non-increasing cumulative probability `P(>=1 overturn to depth >= z)` in `[0, 1]`.
    /// Each face independently samples a stochastic mixing depth `z_mix` using a deterministic RNG
    /// seeded from `(seed, face_index)` so results are reproducible and parallel-safe.
    pub fn apply_poisson_mixing(
        &mut self,
        face_indices: &[i64],
        depths: &[f64],
        probs: &[f64],
        seed: u64,
    ) -> Result<usize, String> {
        if depths.len() != probs.len() {
            return Err("depths and probs must have the same length".into());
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

        let sample_face = |fi: i64| -> Option<(usize, f64)> {
            let f = fi as usize;
            if f >= self.n_face {
                return None;
            }
            let col = &self.columns[f];
            if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                return None;
            }
            let face_seed = seed ^ (fi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
            let u: f64 = splitmix64_unit_f64(face_seed);
            if u >= p_max {
                return None;
            }
            // `probs` is non-increasing: find largest index k where probs[k] >= u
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
            // Skip faces whose top layer is already thicker than `z_mix` and already fragmented.
            if let Some(top) = col.layers.last()
                && top.thickness >= z_mix
                && (top.fragmented_fraction - 1.0).abs() <= merge_tol
            {
                return None;
            }
            Some((f, z_mix))
        };

        let sampled: Vec<(usize, f64)> = if face_indices.len() >= 1024 {
            face_indices.par_iter().filter_map(|&fi| sample_face(fi)).collect()
        } else {
            face_indices.iter().filter_map(|&fi| sample_face(fi)).collect()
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
    ///
    /// Returns the total number of faces whose columns were actually mixed.
    pub fn apply_poisson_mixing_binned(
        &mut self,
        bin_indices: &[&[i64]],
        bin_depths: &[&[f64]],
        bin_probs: &[&[f64]],
        seed: u64,
    ) -> Result<usize, String> {
        if bin_indices.len() != bin_depths.len() || bin_indices.len() != bin_probs.len() {
            return Err("bin_indices, bin_depths, and bin_probs must have the same length".into());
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
                return Err("depths and probs must have the same length".into());
            }
            if depths.is_empty() || fi.is_empty() || non_positive_or_nan(probs[0]) {
                continue;
            }
            let p_max = probs[0];
            let n_bins = depths.len();
            let log_depths: Vec<f64> = depths.iter().map(|&d| d.ln()).collect();
            let bin_seed = seed ^ ((b as u64).wrapping_add(1)).wrapping_mul(0xD1B5_4A32_D192_ED03);

            let sample_face = |face_i: i64| -> Option<(usize, f64)> {
                let f = face_i as usize;
                if f >= self.n_face {
                    return None;
                }
                let col = &self.columns[f];
                if col.layers.is_empty() && (col.basement_fragmented - 1.0).abs() <= merge_tol {
                    return None;
                }
                let face_seed = bin_seed ^ (face_i as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                let u: f64 = splitmix64_unit_f64(face_seed);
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
                fi.par_iter().filter_map(|&face_i| sample_face(face_i)).collect()
            } else {
                fi.iter().filter_map(|&face_i| sample_face(face_i)).collect()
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
    ) -> crate::Result<usize> {
        let Some(probs_owned) = plan.evaluate_probs(n_formed)? else {
            return Ok(0);
        };
        let bin_fi: Vec<&[i64]> = plan.bins.iter().map(|b| b.face_indices.as_slice()).collect();
        let bin_depths: Vec<&[f64]> = plan.bins.iter().map(|b| b.depths.as_slice()).collect();
        let bin_probs: Vec<&[f64]> = probs_owned.iter().map(|p| p.as_slice()).collect();
        self.apply_poisson_mixing_binned(&bin_fi, &bin_depths, &bin_probs, seed)
            .map_err(crate::CratermakerError::InvalidInput)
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
        let cfg = CraterTransportConfig {
            n_materials: nm,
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
        };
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
