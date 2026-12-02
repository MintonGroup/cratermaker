//! Rust-backed depositional composition layer stack for Cratermaker's `Subsurface` component.
//!
//! Each mesh face owns a bottom-to-top [`FaceColumn`] of [`Layer`]s sitting above a semi-infinite
//! basement material. Crater formation excavates material from cavity faces and deposits it
//! downrange via either well-mixed or volume-matched inverted-stratigraphy (Maxwell Z-model-style)
//! transport, conserving material volumes to machine precision.

use crate::surface::ragged::{RaggedCol, RaggedDtype, RaggedFaceData};
use numpy::ndarray::{Array1, ArrayView1};
use rand::RngExt;
use rand::SeedableRng;
use rand_chacha::ChaCha12Rng;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use serde_json::{Map, Value};
use std::collections::BTreeMap;

fn default_albedo() -> f64 {
    0.15
}

/// Metadata describing a tracked material in a [`CompositionStack`].
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct MaterialSpec {
    pub name: String,
    pub bulk_density: f64,
    pub conductivity: f64,
    #[serde(default = "default_albedo")]
    pub albedo: f64,
    pub flow: bool,
    pub track_age: bool,
}

impl MaterialSpec {
    pub fn new(name: impl Into<String>) -> Self {
        Self {
            name: name.into(),
            bulk_density: 2800.0,
            conductivity: 2.5,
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
    InvertedStratigraphy,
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
    pub fn new(time_start: f64, time_end: f64, bin_width: f64) -> Result<Self, String> {
        if !time_start.is_finite() || !time_end.is_finite() || !bin_width.is_finite() || bin_width <= 0.0 {
            return Err("time_start, time_end must be finite and bin_width must be positive".into());
        }
        if time_start <= time_end {
            return Err("time_start (oldest age, Ma) must be greater than time_end (youngest age, Ma)".into());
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

/// Tier-1 impact glass spherule production & shock/melt destruction parameters (Huang et al., 2018).
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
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
}

/// Per-crater event metadata passed into [`apply_crater_transport`] for impact glass/melt production.
#[derive(Clone, Copy, Debug, Default)]
pub struct CraterEventInfo {
    /// Final crater radius (m).
    pub radius: f64,
    /// Transient crater radius (m), or `0.0` if unavailable.
    pub transient_radius: f64,
    /// Lookback formation age (Ma), if known.
    pub age_ma: Option<f64>,
    /// Melt volume fraction `V_melt / V_tc` from Abramov et al. (2012) / Cintala & Grieve (1998).
    pub melt_fraction: f64,
}

/// Compute Abramov et al. (2012) / Huang et al. (2018) SI Eq. 5 melt volume fraction `V_melt / V_tc`.
pub fn abramov_melt_fraction(
    projectile_diameter: f64,
    gravity: f64,
    impact_velocity: f64,
    melt_energy: f64,
) -> f64 {
    if !(projectile_diameter > 0.0)
        || !(gravity > 0.0)
        || !(impact_velocity > 0.0)
        || !(melt_energy > 0.0)
    {
        return 0.0;
    }
    let f = 2.9
        * melt_energy.powf(-0.85)
        * projectile_diameter.powf(0.66)
        * gravity.powf(0.66)
        * impact_velocity.powf(0.37);
    f.clamp(0.0, 1.0)
}

/// Linear-time sorted merge of two sparse `(bin_id, weight)` vectors: `w_a * a + w_b * b`.
fn merge_sparse_bins(a: &[(u16, f64)], w_a: f64, b: &[(u16, f64)], w_b: f64) -> Vec<(u16, f64)> {
    let mut out = Vec::with_capacity(a.len() + b.len());
    let (mut i, mut j) = (0, 0);
    while i < a.len() && j < b.len() {
        let (ba, va) = a[i];
        let (bb, vb) = b[j];
        if ba == bb {
            let v = va * w_a + vb * w_b;
            if v > 1e-18 {
                out.push((ba, v));
            }
            i += 1;
            j += 1;
        } else if ba < bb {
            let v = va * w_a;
            if v > 1e-18 {
                out.push((ba, v));
            }
            i += 1;
        } else {
            let v = vb * w_b;
            if v > 1e-18 {
                out.push((bb, v));
            }
            j += 1;
        }
    }
    while i < a.len() {
        let (ba, va) = a[i];
        let v = va * w_a;
        if v > 1e-18 {
            out.push((ba, v));
        }
        i += 1;
    }
    while j < b.len() {
        let (bb, vb) = b[j];
        let v = vb * w_b;
        if v > 1e-18 {
            out.push((bb, v));
        }
        j += 1;
    }
    out
}

/// L1 difference between two sorted sparse `(bin_id, frac)` vectors.
fn sparse_l1_diff(a: &[(u16, f64)], b: &[(u16, f64)]) -> f64 {
    let (mut i, mut j) = (0, 0);
    let mut diff = 0.0_f64;
    while i < a.len() && j < b.len() {
        let (ba, va) = a[i];
        let (bb, vb) = b[j];
        if ba == bb {
            diff += (va - vb).abs();
            i += 1;
            j += 1;
        } else if ba < bb {
            diff += va.abs();
            i += 1;
        } else {
            diff += vb.abs();
            j += 1;
        }
    }
    while i < a.len() {
        diff += a[i].1.abs();
        i += 1;
    }
    while j < b.len() {
        diff += b[j].1.abs();
        j += 1;
    }
    diff
}

/// Add `scale * src` in-place into a sorted sparse `(bin_id, val)` accumulator.
fn add_sparse_bins_in_place(acc: &mut Vec<(u16, f64)>, src: &[(u16, f64)], scale: f64) {
    if src.is_empty() || !(scale > 0.0) {
        return;
    }
    if acc.is_empty() {
        acc.extend(src.iter().filter_map(|&(b, v)| {
            let sv = v * scale;
            if sv > 1e-18 { Some((b, sv)) } else { None }
        }));
        return;
    }
    let merged = merge_sparse_bins(acc, 1.0, src, scale);
    *acc = merged;
}

/// A single compositional stratum inside a [`FaceColumn`].
#[derive(Clone, Debug, PartialEq)]
pub struct Layer {
    pub thickness: f64,
    pub fractions: Vec<f64>,
    /// Fragmented (regolith/breccia) fraction in `[0.0, 1.0]` (`0.0` = competent bedrock, `1.0` = fragmented).
    pub fragmented_fraction: f64,
    /// Optional per-material sparse age histograms: when non-empty, `age_bins[m]` holds sorted
    /// `(bin_id, frac)` pairs summing to `fractions[m]` for materials with `track_age == true`.
    pub age_bins: Vec<Vec<(u16, f64)>>,
}

/// Bottom-to-top stack of compositional layers on a single mesh face above a semi-infinite basement.
#[derive(Clone, Debug)]
pub struct FaceColumn {
    /// Explicit strata ordered from deepest (`layers[0]`) to surface (`layers.last()`).
    pub layers: Vec<Layer>,
    /// Index into `CompositionStack::materials` for the underlying semi-infinite basement.
    pub basement_id: usize,
    /// Fragmented fraction of the semi-infinite basement (`0.0` = competent bedrock by default).
    pub basement_fragmented: f64,
}

impl FaceColumn {
    pub fn new(basement_id: usize) -> Self {
        Self {
            layers: Vec::new(),
            basement_id,
            basement_fragmented: 0.0,
        }
    }

    /// Total thickness of explicit layers above the basement (m).
    #[inline]
    pub fn total_thickness(&self) -> f64 {
        self.layers.iter().map(|l| l.thickness).sum()
    }

    /// Contiguous surface regolith thickness (m): thickness summed top-down while
    /// `layer.fragmented_fraction >= threshold`.
    pub fn regolith_thickness(&self, threshold: f64) -> f64 {
        let mut depth = 0.0_f64;
        for layer in self.layers.iter().rev() {
            if layer.fragmented_fraction >= threshold {
                depth += layer.thickness;
            } else {
                break;
            }
        }
        depth
    }

    /// Total integrated fragmented (regolith) thickness across all explicit layers (m).
    pub fn fragmented_thickness(&self) -> f64 {
        self.layers
            .iter()
            .map(|l| l.thickness * l.fragmented_fraction)
            .sum()
    }

    /// Thickness-weighted average fragmented fraction over the top `depth` meters (`[0, 1]`).
    /// If `depth <= 0.0`, returns the top explicit layer's fragmented fraction (or `basement_fragmented`).
    pub fn surface_fragmented_fraction(&self, depth: f64) -> f64 {
        if !(depth > 0.0) {
            return self
                .layers
                .last()
                .map(|l| l.fragmented_fraction)
                .unwrap_or(self.basement_fragmented);
        }
        let mut rem = depth;
        let mut acc = 0.0_f64;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            acc += take * layer.fragmented_fraction;
            rem -= take;
        }
        if rem > 0.0 {
            acc += rem * self.basement_fragmented;
        }
        (acc / depth).clamp(0.0, 1.0)
    }

    /// Push a layer of `thickness` (m), normalized `fractions`, and `fragmented_fraction` onto the top of the column.
    pub fn push(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        self.push_with_ages(
            thickness,
            fractions,
            fragmented_fraction,
            &[],
            merge_tolerance,
            min_layer_thickness,
            max_layers,
        );
    }

    /// Push a layer with optional per-material sparse age histograms (`age_bins`).
    #[allow(clippy::too_many_arguments)]
    pub fn push_with_ages(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        age_bins: &[Vec<(u16, f64)>],
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !(thickness > 0.0) || !thickness.is_finite() || fractions.is_empty() {
            return;
        }
        // Normalize fractions defensively
        let sum: f64 = fractions.iter().copied().filter(|v| *v > 0.0).sum();
        if !(sum > 0.0) {
            return;
        }
        let inv = 1.0 / sum;
        let frag = fragmented_fraction.clamp(0.0, 1.0);
        let has_ages = age_bins.iter().any(|v| !v.is_empty());

        // Pure-basement deposits onto bare basement only stay implicit if composition,
        // mechanical state, and absence of age-tracked material all match the basement.
        if self.layers.is_empty()
            && !has_ages
            && self.basement_id < fractions.len()
            && (frag - self.basement_fragmented).abs() <= merge_tolerance
        {
            let mut matches_basement = true;
            for (m, &f) in fractions.iter().enumerate() {
                let target = if m == self.basement_id { 1.0 } else { 0.0 };
                if (f.max(0.0) * inv - target).abs() > merge_tolerance {
                    matches_basement = false;
                    break;
                }
            }
            if matches_basement {
                return;
            }
        }

        let nm = fractions.len();
        if let Some(top) = self.layers.last_mut() {
            let mut max_diff = top
                .fractions
                .iter()
                .zip(fractions.iter())
                .map(|(&a, &b)| (a - b.max(0.0) * inv).abs())
                .fold(0.0_f64, f64::max)
                .max((top.fragmented_fraction - frag).abs());

            if has_ages || !top.age_bins.is_empty() {
                for m in 0..nm {
                    let a_slice: &[(u16, f64)] = top.age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                    let b_slice: &[(u16, f64)] = age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                    if !a_slice.is_empty() || !b_slice.is_empty() {
                        max_diff = max_diff.max(sparse_l1_diff(a_slice, b_slice));
                    }
                }
            }

            if max_diff <= merge_tolerance || thickness < min_layer_thickness {
                let new_t = top.thickness + thickness;
                let w_old = top.thickness / new_t;
                let w_new = thickness / new_t;
                let mut fsum = 0.0;
                for (a, &b) in top.fractions.iter_mut().zip(fractions.iter()) {
                    *a = (*a * w_old + b.max(0.0) * inv * w_new).clamp(0.0, 1.0);
                    fsum += *a;
                }
                if fsum > 0.0 {
                    let finv = 1.0 / fsum;
                    for a in &mut top.fractions {
                        *a = (*a * finv).clamp(0.0, 1.0);
                    }
                }
                top.fragmented_fraction =
                    (top.fragmented_fraction * w_old + frag * w_new).clamp(0.0, 1.0);
                if has_ages || !top.age_bins.is_empty() {
                    if top.age_bins.len() < nm {
                        top.age_bins.resize_with(nm, Vec::new);
                    }
                    for m in 0..nm {
                        let b_slice: &[(u16, f64)] =
                            age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                        if !top.age_bins[m].is_empty() || !b_slice.is_empty() {
                            top.age_bins[m] =
                                merge_sparse_bins(&top.age_bins[m], w_old, b_slice, w_new * inv);
                        }
                    }
                }
                top.thickness = new_t;
                return;
            }
        }

        let norm_fracs: Vec<f64> = fractions.iter().map(|&v| v.max(0.0) * inv).collect();
        let norm_ages: Vec<Vec<(u16, f64)>> = if has_ages {
            (0..nm)
                .map(|m| {
                    let src: &[(u16, f64)] = age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                    if src.is_empty() {
                        Vec::new()
                    } else {
                        src.iter()
                            .filter_map(|&(b, v)| {
                                let nv = v * inv;
                                if nv > 1e-18 { Some((b, nv)) } else { None }
                            })
                            .collect()
                    }
                })
                .collect()
        } else {
            Vec::new()
        };
        self.layers.push(Layer {
            thickness,
            fractions: norm_fracs,
            fragmented_fraction: frag,
            age_bins: norm_ages,
        });

        if max_layers >= 2 && self.layers.len() > max_layers {
            self.compress_one();
        }
    }

    /// Merge the two adjacent deep layers (excluding the top surface layer) with the smallest
    /// composition + mechanical-state + age-histogram distance so memory stays bounded.
    fn compress_one(&mut self) {
        let len = self.layers.len();
        if len < 3 {
            return;
        }
        // Search pairs (i, i+1) for i in 0..len-2 (keeps the surface layer len-1 intact)
        let mut best_i = 0usize;
        let mut best_cost = f64::INFINITY;
        for i in 0..(len - 2) {
            let a = &self.layers[i];
            let b = &self.layers[i + 1];
            let mut diff: f64 = a
                .fractions
                .iter()
                .zip(b.fractions.iter())
                .map(|(&fa, &fb)| (fa - fb).abs())
                .sum::<f64>()
                + (a.fragmented_fraction - b.fragmented_fraction).abs();
            if !a.age_bins.is_empty() || !b.age_bins.is_empty() {
                let nm = a.fractions.len();
                for m in 0..nm {
                    let sa: &[(u16, f64)] = a.age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                    let sb: &[(u16, f64)] = b.age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                    if !sa.is_empty() || !sb.is_empty() {
                        diff += sparse_l1_diff(sa, sb);
                    }
                }
            }
            // Slightly prefer merging thinner layers when compositions are equally close
            let cost = diff * (a.thickness + b.thickness).sqrt();
            if cost < best_cost {
                best_cost = cost;
                best_i = i;
            }
        }
        let upper = self.layers.remove(best_i + 1);
        let lower = &mut self.layers[best_i];
        let new_t = lower.thickness + upper.thickness;
        if new_t > 0.0 {
            let w_lo = lower.thickness / new_t;
            let w_hi = upper.thickness / new_t;
            for (fa, fb) in lower.fractions.iter_mut().zip(upper.fractions.iter()) {
                *fa = *fa * w_lo + *fb * w_hi;
            }
            lower.fragmented_fraction =
                (lower.fragmented_fraction * w_lo + upper.fragmented_fraction * w_hi).clamp(0.0, 1.0);
            if !lower.age_bins.is_empty() || !upper.age_bins.is_empty() {
                let nm = lower.fractions.len();
                if lower.age_bins.len() < nm {
                    lower.age_bins.resize_with(nm, Vec::new);
                }
                for m in 0..nm {
                    let su: &[(u16, f64)] =
                        upper.age_bins.get(m).map(|v| v.as_slice()).unwrap_or(&[]);
                    if !lower.age_bins[m].is_empty() || !su.is_empty() {
                        lower.age_bins[m] =
                            merge_sparse_bins(&lower.age_bins[m], w_lo, su, w_hi);
                    }
                }
            }
            lower.thickness = new_t;
        }
    }

    /// Excavate `depth` meters from the top of the column, returning the thickness of each
    /// material removed (`out[m]` sums to `depth`). Any depth beyond explicit layers is drawn
    /// from `self.basement_id`.
    pub fn pop(&mut self, depth: f64, n_materials: usize) -> Vec<f64> {
        self.pop_with_ages(depth, n_materials).0
    }

    /// Excavate `depth` meters from the top of the column, returning both per-material thicknesses
    /// and per-material sparse age-bin thicknesses (`(bin_id, thickness_m)`).
    pub fn pop_with_ages(
        &mut self,
        depth: f64,
        n_materials: usize,
    ) -> (Vec<f64>, Vec<Vec<(u16, f64)>>) {
        let mut out = vec![0.0_f64; n_materials];
        let mut out_ages: Vec<Vec<(u16, f64)>> = vec![Vec::new(); n_materials];
        if !(depth > 0.0) || !depth.is_finite() || n_materials == 0 {
            return (out, out_ages);
        }
        let mut rem = depth;
        while rem > 0.0 {
            if let Some(top) = self.layers.last_mut() {
                let take = top.thickness.min(rem);
                for (m, &f) in top.fractions.iter().enumerate() {
                    out[m] += take * f;
                }
                if !top.age_bins.is_empty() {
                    for (m, bins) in top.age_bins.iter().enumerate() {
                        if !bins.is_empty() && m < n_materials {
                            add_sparse_bins_in_place(&mut out_ages[m], bins, take);
                        }
                    }
                }
                if top.thickness <= rem {
                    rem -= take;
                    self.layers.pop();
                } else {
                    top.thickness -= rem;
                    rem = 0.0;
                }
            } else {
                if self.basement_id < n_materials {
                    out[self.basement_id] += rem;
                }
                rem = 0.0;
            }
        }
        (out, out_ages)
    }

    /// Homogenize and fragment the top `depth` meters of the column in place (vertical impact gardening).
    ///
    /// Pops `depth` meters from the top (drawing from basement if explicit layers are thinner
    /// than `depth`), computes the thickness-weighted composition and age histograms, and pushes
    /// back a single well-mixed, fragmented (`fragmented_fraction = 1.0`) layer of thickness `depth`.
    /// Conserves every material's thickness and age distribution identically.
    pub fn mix_top(
        &mut self,
        depth: f64,
        n_materials: usize,
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !(depth > 0.0) || !depth.is_finite() || n_materials == 0 {
            return;
        }
        // Fast path: if the column is bare already-fragmented basement, no-op.
        if self.layers.is_empty() && (self.basement_fragmented - 1.0).abs() <= merge_tolerance {
            return;
        }
        // Fast path: if the top layer is already thicker than `depth` AND already fragmented, no-op.
        if let Some(top) = self.layers.last() {
            if top.thickness >= depth && (top.fragmented_fraction - 1.0).abs() <= merge_tolerance {
                return;
            }
        }
        let (popped, mut popped_ages) = self.pop_with_ages(depth, n_materials);
        let sum: f64 = popped.iter().sum();
        if !(sum > 0.0) {
            return;
        }
        let inv = 1.0 / sum;
        let fracs: Vec<f64> = popped.into_iter().map(|v| v * inv).collect();
        for bins in &mut popped_ages {
            for (_, v) in bins.iter_mut() {
                *v *= inv;
            }
        }
        self.push_with_ages(
            sum,
            &fracs,
            1.0,
            &popped_ages,
            merge_tolerance,
            min_layer_thickness,
            max_layers,
        );
    }

    /// Thickness-weighted age histogram for `material_id` averaged over the top `depth` meters
    /// (returns a dense vector of length `n_bins` with fractional abundance in each age bin).
    pub fn surface_age_histogram(
        &self,
        material_id: usize,
        depth: f64,
        n_bins: usize,
    ) -> Vec<f64> {
        let mut hist = vec![0.0_f64; n_bins];
        if n_bins == 0 {
            return hist;
        }
        if !(depth > 0.0) {
            if let Some(top) = self.layers.last() {
                if let Some(bins) = top.age_bins.get(material_id) {
                    for &(b, v) in bins {
                        if (b as usize) < n_bins {
                            hist[b as usize] += v;
                        }
                    }
                }
            }
            return hist;
        }
        let mut rem = depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            if let Some(bins) = layer.age_bins.get(material_id) {
                for &(b, v) in bins {
                    if (b as usize) < n_bins {
                        hist[b as usize] += take * v;
                    }
                }
            }
            rem -= take;
        }
        let inv = 1.0 / depth;
        for h in &mut hist {
            *h *= inv;
        }
        hist
    }

    /// Thickness-weighted average composition over the top `depth` meters of the column.
    /// If `depth <= 0.0`, returns the top explicit layer's composition (or pure basement).
    pub fn surface_fractions(&self, depth: f64, n_materials: usize) -> Vec<f64> {
        let mut out = vec![0.0_f64; n_materials];
        if n_materials == 0 {
            return out;
        }
        if !(depth > 0.0) {
            if let Some(top) = self.layers.last() {
                out.copy_from_slice(&top.fractions);
            } else if self.basement_id < n_materials {
                out[self.basement_id] = 1.0;
            }
            return out;
        }

        let mut rem = depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            for (m, &f) in layer.fractions.iter().enumerate() {
                out[m] += take * f;
            }
            rem -= take;
        }
        if rem > 0.0 && self.basement_id < n_materials {
            out[self.basement_id] += rem;
        }
        let inv = 1.0 / depth;
        for v in &mut out {
            *v = (*v * inv).clamp(0.0, 1.0);
        }
        out
    }

    /// Return a top-down virtual drill core down to `max_depth` meters as `(thickness, fractions, fragmented_fraction)`.
    pub fn sample_core(&self, max_depth: f64, n_materials: usize) -> Vec<(f64, Vec<f64>, f64)> {
        let mut core = Vec::new();
        if !(max_depth > 0.0) || n_materials == 0 {
            return core;
        }
        let mut rem = max_depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            core.push((take, layer.fractions.clone(), layer.fragmented_fraction));
            rem -= take;
        }
        if rem > 0.0 && self.basement_id < n_materials {
            let mut base = vec![0.0; n_materials];
            base[self.basement_id] = 1.0;
            core.push((rem, base, self.basement_fragmented));
        }
        core
    }
}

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
    /// Optional age-binning configuration for age-tracked materials (e.g. 50 Ma bins over 3 Ga).
    pub age_bin_config: Option<AgeBinConfig>,
    /// Optional Tier-1 impact glass spherule production & shock/melt destruction configuration.
    pub glass_production: Option<GlassProductionConfig>,
}

impl CompositionStack {
    pub fn new(n_face: usize) -> Self {
        Self {
            n_face,
            materials: Vec::new(),
            columns: (0..n_face).map(|_| FaceColumn::new(0)).collect(),
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 128,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.1,
            age_bin_config: None,
            glass_production: None,
        }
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

    pub fn set_glass_production(
        &mut self,
        material_name: &str,
        glass_fraction: f64,
        onset_radius_ratio: f64,
        shock_radius_ratio: f64,
        melt_energy: f64,
    ) -> Result<(), String> {
        let idx = self
            .material_index(material_name)
            .ok_or_else(|| format!("Unknown material {material_name:?}"))?;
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
        self.materials[idx].track_age = true;
        self.glass_production = Some(GlassProductionConfig {
            material_id: idx,
            glass_fraction,
            onset_radius_ratio,
            shock_radius_ratio,
            melt_energy,
        });
        Ok(())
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
                layer.fractions.push(0.0);
            }
        }
        Ok(idx)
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
    ) -> Result<(), String> {
        if depths.len() != probs.len() {
            return Err("depths and probs must have the same length".into());
        }
        let nm = self.n_materials();
        if nm == 0 || depths.is_empty() || face_indices.is_empty() {
            return Ok(());
        }
        // Sample stochastic depth for each target face in parallel, then apply in-place
        let merge_tol = self.merge_tolerance;
        let min_thick = self.min_layer_thickness;
        let max_layers = self.max_layers_per_face;
        let p_max = probs[0];
        let n_bins = depths.len();

        let sampled: Vec<(usize, f64)> = face_indices
            .par_iter()
            .filter_map(|&fi| {
                let f = fi as usize;
                if f >= self.n_face || self.columns[f].layers.is_empty() {
                    return None;
                }
                let face_seed = seed ^ (fi as u64).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                let mut rng = ChaCha12Rng::seed_from_u64(face_seed);
                let u: f64 = rng.random();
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
                    // Log-linear interpolation in depth between depths[lo] and depths[lo + 1]
                    let frac = (probs[lo] - u) / (probs[lo] - probs[lo + 1]);
                    (depths[lo].ln() + frac * (depths[lo + 1].ln() - depths[lo].ln())).exp()
                } else {
                    depths[lo]
                };
                if z_mix > 0.0 {
                    Some((f, z_mix))
                } else {
                    None
                }
            })
            .collect();

        for (f, z_mix) in sampled {
            self.columns[f].mix_top(z_mix, nm, merge_tol, min_thick, max_layers);
        }
        Ok(())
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
            if !(area > 0.0) {
                return;
            }
            let mut rem = (elev - datum).max(0.0);
            for l in &col.layers {
                if !(rem > 0.0) {
                    break;
                }
                let take = l.thickness.min(rem);
                let lv = take * area;
                for m in 0..nm {
                    vols[m] += lv * l.fractions[m];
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
                            for m in 0..nm {
                                vols[m] += lv * l.fractions[m];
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
                            for m in 0..nm {
                                vols[m] += lv * l.fractions[m];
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
            age_bin_config: self.age_bin_config,
            glass_production: self.glass_production,
        };
        match face_indices {
            Some(indices) => {
                let mut local_cols: Vec<FaceColumn> = indices
                    .iter()
                    .map(|&g| std::mem::replace(&mut self.columns[g], FaceColumn::new(0)))
                    .collect();
                apply_lateral_transport(&mut local_cols, face_area, transfers, cfg);
                for (&g, col) in indices.iter().zip(local_cols.into_iter()) {
                    self.columns[g] = col;
                }
            }
            None => {
                apply_lateral_transport(&mut self.columns, face_area, transfers, cfg);
            }
        }
    }

    /// Export this `CompositionStack` into a [`RaggedFaceData`] (`kind="record"`) suitable for
    /// attaching to `Surface.ragged` and persisting in `surface.zarr/ragged_shards/`.
    pub fn to_ragged_face_data(&self) -> Result<RaggedFaceData, String> {
        let mut fields = BTreeMap::new();
        fields.insert("thickness".to_string(), RaggedDtype::F64);
        fields.insert("fragmented".to_string(), RaggedDtype::F32);
        for mat in &self.materials {
            fields.insert(mat.name.clone(), RaggedDtype::F32);
        }

        // Collect all populated (material_idx, bin_id) pairs so we only store active age-bin columns
        let mut active_age_cols: Vec<(usize, u16, String)> = Vec::new();
        {
            let mut seen = std::collections::BTreeSet::<(usize, u16)>::new();
            for col in &self.columns {
                for l in &col.layers {
                    for (m, bins) in l.age_bins.iter().enumerate() {
                        for &(b, v) in bins {
                            if v > 0.0 {
                                seen.insert((m, b));
                            }
                        }
                    }
                }
            }
            for (m, b) in seen {
                if let Some(mat) = self.materials.get(m) {
                    let col_name = format!("{}__age_{b:04}", mat.name);
                    fields.insert(col_name.clone(), RaggedDtype::F32);
                    active_age_cols.push((m, b, col_name));
                }
            }
        }

        let mut attrs = Map::new();
        attrs.insert(
            "materials".to_string(),
            serde_json::to_value(&self.materials).map_err(|e| e.to_string())?,
        );
        attrs.insert(
            "transport_mode".to_string(),
            serde_json::to_value(self.transport_mode).map_err(|e| e.to_string())?,
        );
        attrs.insert("merge_tolerance".to_string(), Value::from(self.merge_tolerance));
        attrs.insert(
            "min_layer_thickness".to_string(),
            Value::from(self.min_layer_thickness),
        );
        attrs.insert(
            "max_layers_per_face".to_string(),
            Value::from(self.max_layers_per_face as u64),
        );
        if let Some(ab) = self.age_bin_config {
            attrs.insert(
                "age_bin_config".to_string(),
                serde_json::to_value(ab).map_err(|e| e.to_string())?,
            );
        }
        if let Some(gp) = self.glass_production {
            attrs.insert(
                "glass_production".to_string(),
                serde_json::to_value(gp).map_err(|e| e.to_string())?,
            );
        }
        if !active_age_cols.is_empty() {
            let meta: Vec<(usize, u16, &str)> = active_age_cols
                .iter()
                .map(|(m, b, name)| (*m, *b, name.as_str()))
                .collect();
            attrs.insert(
                "age_columns".to_string(),
                serde_json::to_value(meta).map_err(|e| e.to_string())?,
            );
        }
        // Store per-face basement IDs compactly (uniform scalar if all identical, else array)
        let first_base = self.columns.first().map(|c| c.basement_id).unwrap_or(0);
        if self.columns.iter().all(|c| c.basement_id == first_base) {
            attrs.insert("basement_uniform".to_string(), Value::from(first_base as u64));
        } else {
            let bases: Vec<u64> = self.columns.iter().map(|c| c.basement_id as u64).collect();
            attrs.insert(
                "basement_per_face".to_string(),
                serde_json::to_value(bases).map_err(|e| e.to_string())?,
            );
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
        }

        let mut rdata = RaggedFaceData::new_record(self.n_face, fields, attrs);
        let nm = self.n_materials();
        for (f, col) in self.columns.iter().enumerate() {
            if col.layers.is_empty() {
                continue;
            }
            let n_l = col.layers.len();
            let mut map = BTreeMap::new();
            let mut thicks = Vec::with_capacity(n_l);
            let mut frags = Vec::with_capacity(n_l);
            let mut mat_vecs: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(n_l)).collect();
            let mut age_vecs: Vec<Vec<f32>> = active_age_cols
                .iter()
                .map(|_| vec![0.0_f32; n_l])
                .collect();
            for (li, l) in col.layers.iter().enumerate() {
                thicks.push(l.thickness);
                frags.push(l.fragmented_fraction as f32);
                for m in 0..nm {
                    mat_vecs[m].push(l.fractions[m] as f32);
                }
                if !active_age_cols.is_empty() && !l.age_bins.is_empty() {
                    for (ci, &(m, b, _)) in active_age_cols.iter().enumerate() {
                        if let Some(bins) = l.age_bins.get(m) {
                            if let Ok(pos) = bins.binary_search_by_key(&b, |&(id, _)| id) {
                                age_vecs[ci][li] = bins[pos].1 as f32;
                            }
                        }
                    }
                }
            }
            map.insert("thickness".to_string(), RaggedCol::F64(thicks));
            map.insert("fragmented".to_string(), RaggedCol::F32(frags));
            for (m, mat) in self.materials.iter().enumerate() {
                map.insert(mat.name.clone(), RaggedCol::F32(std::mem::take(&mut mat_vecs[m])));
            }
            for (ci, (_, _, col_name)) in active_age_cols.iter().enumerate() {
                map.insert(col_name.clone(), RaggedCol::F32(std::mem::take(&mut age_vecs[ci])));
            }
            rdata.set_face_record(f, map)?;
        }
        Ok(rdata)
    }

    /// Reconstruct a [`CompositionStack`] from a saved [`RaggedFaceData`] record dataset.
    pub fn from_ragged_face_data(rdata: &RaggedFaceData) -> Result<Self, String> {
        let mut stack = Self::new(rdata.n_face());
        let attrs = rdata.attrs();
        if let Some(mats_val) = attrs.get("materials") {
            let mats: Vec<MaterialSpec> =
                serde_json::from_value(mats_val.clone()).map_err(|e| e.to_string())?;
            stack.materials = mats;
        }
        if let Some(tm_val) = attrs.get("transport_mode") {
            if let Ok(tm) = serde_json::from_value::<TransportMode>(tm_val.clone()) {
                stack.transport_mode = tm;
            }
        }
        if let Some(v) = attrs.get("merge_tolerance").and_then(|v| v.as_f64()) {
            stack.merge_tolerance = v;
        }
        if let Some(v) = attrs.get("min_layer_thickness").and_then(|v| v.as_f64()) {
            stack.min_layer_thickness = v;
        }
        if let Some(v) = attrs.get("max_layers_per_face").and_then(|v| v.as_u64()) {
            stack.max_layers_per_face = v as usize;
        }
        if let Some(ab_val) = attrs.get("age_bin_config") {
            if let Ok(ab) = serde_json::from_value::<AgeBinConfig>(ab_val.clone()) {
                stack.age_bin_config = Some(ab);
            }
        }
        if let Some(gp_val) = attrs.get("glass_production") {
            if let Ok(gp) = serde_json::from_value::<GlassProductionConfig>(gp_val.clone()) {
                stack.glass_production = Some(gp);
            }
        }
        if let Some(b) = attrs.get("basement_uniform").and_then(|v| v.as_u64()) {
            for col in &mut stack.columns {
                col.basement_id = b as usize;
            }
        } else if let Some(arr) = attrs.get("basement_per_face").and_then(|v| v.as_array()) {
            for (col, val) in stack.columns.iter_mut().zip(arr.iter()) {
                if let Some(b) = val.as_u64() {
                    col.basement_id = b as usize;
                }
            }
        }
        if let Some(bf) = attrs
            .get("basement_fragmented_uniform")
            .and_then(|v| v.as_f64())
        {
            for col in &mut stack.columns {
                col.basement_fragmented = bf.clamp(0.0, 1.0);
            }
        }

        let csr = rdata.to_csr(None)?;
        let offsets = &csr.outer_offsets;
        let thicks = match csr.outer_cols.get("thickness") {
            Some(RaggedCol::F64(v)) => v,
            _ => return Err("Missing f64 'thickness' column in composition ragged data".into()),
        };
        let frag_col: Option<&[f32]> = match csr.outer_cols.get("fragmented") {
            Some(RaggedCol::F32(v)) => Some(v.as_slice()),
            _ => None,
        };
        let nm = stack.n_materials();
        let mut mat_cols: Vec<&[f32]> = Vec::with_capacity(nm);
        for mat in &stack.materials {
            match csr.outer_cols.get(&mat.name) {
                Some(RaggedCol::F32(v)) => mat_cols.push(v.as_slice()),
                _ => return Err(format!("Missing f32 column {:?} in composition ragged data", mat.name)),
            }
        }
        let mut age_cols: Vec<(usize, u16, &[f32])> = Vec::new();
        if let Some(ac_val) = attrs.get("age_columns") {
            if let Ok(meta) = serde_json::from_value::<Vec<(usize, u16, String)>>(ac_val.clone()) {
                for (m, b, name) in meta {
                    if let Some(RaggedCol::F32(v)) = csr.outer_cols.get(&name) {
                        age_cols.push((m, b, v.as_slice()));
                    }
                }
            }
        }
        for f in 0..rdata.n_face() {
            let s = offsets[f] as usize;
            let e = offsets[f + 1] as usize;
            if e > s {
                let mut layers = Vec::with_capacity(e - s);
                for k in s..e {
                    let mut fracs = Vec::with_capacity(nm);
                    for col in &mat_cols {
                        fracs.push(col[k] as f64);
                    }
                    let fragmented_fraction = frag_col
                        .map(|c| (c[k] as f64).clamp(0.0, 1.0))
                        .unwrap_or(0.0);
                    let mut age_bins: Vec<Vec<(u16, f64)>> = Vec::new();
                    if !age_cols.is_empty() {
                        for &(m, b, col) in &age_cols {
                            let val = col[k] as f64;
                            if val > 1e-18 && m < nm {
                                if age_bins.is_empty() {
                                    age_bins.resize_with(nm, Vec::new);
                                }
                                age_bins[m].push((b, val));
                            }
                        }
                    }
                    layers.push(Layer {
                        thickness: thicks[k],
                        fractions: fracs,
                        fragmented_fraction,
                        age_bins,
                    });
                }
                stack.columns[f].layers = layers;
            }
        }
        Ok(stack)
    }
}

/// Configuration passed into [`apply_crater_transport`] for a single crater.
#[derive(Clone, Copy, Debug)]
pub struct CraterTransportConfig {
    pub n_materials: usize,
    pub merge_tolerance: f64,
    pub min_layer_thickness: f64,
    pub max_layers_per_face: usize,
    pub transport_mode: TransportMode,
    /// Secondary-crater / ballistic-sedimentation mixing multiplier (`z_sec = factor * sqrt(2 * K_c)`).
    pub secondary_mixing_factor: f64,
    /// Optional age-binning configuration.
    pub age_bin_config: Option<AgeBinConfig>,
    /// Optional impact glass spherule production & shock/melt destruction configuration.
    pub glass_production: Option<GlassProductionConfig>,
}

/// Apply crater excavation, floor breccia deposition, and ejecta deposition to a crater's local
/// face columns, including optional Huang et al. (2018) impact glass production & shock/melt destruction.
#[allow(clippy::too_many_arguments)]
pub fn apply_crater_transport(
    columns: &mut [FaceColumn],
    face_distance: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    crater_elevation_change: ArrayView1<'_, f64>,
    breccia_thickness: Option<ArrayView1<'_, f64>>,
    ejecta_thickness: ArrayView1<'_, f64>,
    cfg: CraterTransportConfig,
    crater_event: Option<CraterEventInfo>,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 {
        return;
    }

    // Resolve impact glass production & destruction zone radii if enabled
    let glass_active = cfg
        .glass_production
        .filter(|gp| gp.material_id < nm);
    let r_shock = match (glass_active, crater_event) {
        (Some(gp), Some(ev)) if ev.melt_fraction > 0.0 => {
            let r_tc = if ev.transient_radius > 0.0 {
                ev.transient_radius
            } else {
                0.85 * ev.radius
            };
            let r_melt = r_tc * ev.melt_fraction.cbrt();
            (gp.shock_radius_ratio * r_melt).min(r_tc)
        }
        _ => 0.0,
    };
    let r_onset = match (glass_active, crater_event) {
        (Some(gp), Some(ev)) => gp.onset_radius_ratio * ev.radius,
        _ => f64::INFINITY,
    };
    let new_glass_bin: Option<u16> = match (glass_active, cfg.age_bin_config, crater_event) {
        (Some(_), Some(ab), Some(ev)) => ev.age_ma.and_then(|t| ab.bin_index(t)),
        _ => None,
    };
    let track_any_ages = cfg.age_bin_config.is_some();

    // 1. Excavate from every face where crater_elevation_change < 0
    struct ExcItem {
        dist: f64,
        vol_total: f64,
        vol_mat: Vec<f64>,
        vol_ages: Vec<Vec<(u16, f64)>>,
    }

    let mut exc_items: Vec<ExcItem> = Vec::new();
    let mut total_exc_mat = vec![0.0_f64; nm];
    let mut total_exc_ages: Vec<Vec<(u16, f64)>> = vec![Vec::new(); nm];
    let mut total_exc_vol = 0.0_f64;

    for f in 0..nf {
        let dz = crater_elevation_change[f];
        if dz < 0.0 {
            let depth = -dz;
            let area = face_area[f];
            let (mut popped, mut popped_ages) = columns[f].pop_with_ages(depth, nm);

            // Zone I (melt) & Zone III (shock > 5 GPa): destroy preexisting impact glass
            if let Some(gp) = glass_active {
                if face_distance[f] < r_shock && popped[gp.material_id] > 0.0 {
                    let destroyed = popped[gp.material_id];
                    popped[gp.material_id] = 0.0;
                    popped_ages[gp.material_id].clear();
                    let host = if columns[f].basement_id < nm && columns[f].basement_id != gp.material_id {
                        columns[f].basement_id
                    } else {
                        (0..nm).find(|&m| m != gp.material_id).unwrap_or(0)
                    };
                    popped[host] += destroyed;
                }
            }

            let mut vol_mat = vec![0.0_f64; nm];
            let mut vol_ages: Vec<Vec<(u16, f64)>> = vec![Vec::new(); nm];
            let mut v_tot = 0.0;
            for m in 0..nm {
                let vm = popped[m] * area;
                vol_mat[m] = vm;
                total_exc_mat[m] += vm;
                v_tot += vm;
                if track_any_ages && !popped_ages[m].is_empty() {
                    vol_ages[m] = popped_ages[m]
                        .iter()
                        .map(|&(b, h)| (b, h * area))
                        .collect();
                    add_sparse_bins_in_place(&mut total_exc_ages[m], &vol_ages[m], 1.0);
                }
            }
            if v_tot > 0.0 {
                total_exc_vol += v_tot;
                exc_items.push(ExcItem {
                    dist: face_distance[f],
                    vol_total: v_tot,
                    vol_mat,
                    vol_ages,
                });
            }
        }
    }

    if !(total_exc_vol > 0.0) {
        return;
    }

    let mixed_frac: Vec<f64> = total_exc_mat.iter().map(|&v| v / total_exc_vol).collect();
    let mixed_ages: Vec<Vec<(u16, f64)>> = if track_any_ages {
        total_exc_ages
            .iter()
            .map(|bins| bins.iter().map(|&(b, v)| (b, v / total_exc_vol)).collect())
            .collect()
    } else {
        Vec::new()
    };

    // 2. Floor breccia lens: volume-conserving in-cavity brecciation / slumping pool.
    if let Some(breccia) = breccia_thickness {
        let mut breccia_mat = vec![0.0_f64; nm];
        let mut breccia_ages: Vec<Vec<(u16, f64)>> = vec![Vec::new(); nm];
        let mut breccia_vol = 0.0_f64;
        for f in 0..nf {
            let bt = breccia[f];
            let area = face_area[f];
            if bt > 0.0 && area > 0.0 {
                let (mut popped, mut popped_ages) = columns[f].pop_with_ages(bt, nm);
                if let Some(gp) = glass_active {
                    if face_distance[f] < r_shock && popped[gp.material_id] > 0.0 {
                        let destroyed = popped[gp.material_id];
                        popped[gp.material_id] = 0.0;
                        popped_ages[gp.material_id].clear();
                        let host = if columns[f].basement_id < nm && columns[f].basement_id != gp.material_id {
                            columns[f].basement_id
                        } else {
                            (0..nm).find(|&m| m != gp.material_id).unwrap_or(0)
                        };
                        popped[host] += destroyed;
                    }
                }
                for m in 0..nm {
                    let vm = popped[m] * area;
                    breccia_mat[m] += vm;
                    breccia_vol += vm;
                    if track_any_ages && !popped_ages[m].is_empty() {
                        add_sparse_bins_in_place(&mut breccia_ages[m], &popped_ages[m], area);
                    }
                }
            }
        }
        if breccia_vol > 0.0 {
            let breccia_frac: Vec<f64> = breccia_mat.iter().map(|&v| v / breccia_vol).collect();
            let breccia_age_fracs: Vec<Vec<(u16, f64)>> = if track_any_ages {
                breccia_ages
                    .iter()
                    .map(|bins| bins.iter().map(|&(b, v)| (b, v / breccia_vol)).collect())
                    .collect()
            } else {
                Vec::new()
            };
            for f in 0..nf {
                let bt = breccia[f];
                if bt > 0.0 {
                    columns[f].push_with_ages(
                        bt,
                        &breccia_frac,
                        1.0,
                        &breccia_age_fracs,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
    }

    // Compute newly formed glass fraction injected into eligible ejecta faces (dist >= r_onset)
    let mut eligible_dep_vol = 0.0_f64;
    if glass_active.is_some() && new_glass_bin.is_some() {
        for f in 0..nf {
            let et = ejecta_thickness[f];
            if et > 0.0 && face_distance[f] >= r_onset {
                eligible_dep_vol += et * face_area[f];
            }
        }
    }
    let new_glass_frac_on_eligible: f64 = match (glass_active, new_glass_bin, crater_event) {
        (Some(gp), Some(_), Some(ev)) if eligible_dep_vol > 0.0 && ev.melt_fraction > 0.0 => {
            let v_new_glass = (ev.melt_fraction * gp.glass_fraction).clamp(0.0, 0.99) * total_exc_vol;
            (v_new_glass / eligible_dep_vol).clamp(0.0, 0.95)
        }
        _ => 0.0,
    };

    let inject_new_glass = |dist: f64, fracs: &mut Vec<f64>, ages: &mut Vec<Vec<(u16, f64)>>| {
        if new_glass_frac_on_eligible > 0.0 && dist >= r_onset {
            if let (Some(gp), Some(b)) = (glass_active, new_glass_bin) {
                let keep = 1.0 - new_glass_frac_on_eligible;
                for v in fracs.iter_mut() {
                    *v *= keep;
                }
                fracs[gp.material_id] += new_glass_frac_on_eligible;
                if ages.len() < nm {
                    ages.resize_with(nm, Vec::new);
                }
                for bins in ages.iter_mut() {
                    for (_, v) in bins.iter_mut() {
                        *v *= keep;
                    }
                }
                add_sparse_bins_in_place(&mut ages[gp.material_id], &[(b, new_glass_frac_on_eligible)], 1.0);
            }
        }
    };

    // 3. Ejecta deposition
    match cfg.transport_mode {
        TransportMode::WellMixed => {
            for f in 0..nf {
                let et = ejecta_thickness[f];
                if et > 0.0 {
                    let mut fracs = mixed_frac.clone();
                    let mut ages = mixed_ages.clone();
                    inject_new_glass(face_distance[f], &mut fracs, &mut ages);
                    columns[f].push_with_ages(
                        et,
                        &fracs,
                        1.0,
                        &ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
        TransportMode::InvertedStratigraphy => {
            // Collect deposit faces
            let mut dep_faces: Vec<(usize, f64, f64)> = Vec::new();
            let mut total_dep_vol = 0.0_f64;
            for f in 0..nf {
                let et = ejecta_thickness[f];
                if et > 0.0 {
                    let v = et * face_area[f];
                    if v > 0.0 {
                        total_dep_vol += v;
                        dep_faces.push((f, face_distance[f], v));
                    }
                }
            }
            if dep_faces.is_empty() || !(total_dep_vol > 0.0) {
                return;
            }

            // Sort excavation items: inner/deepest (smallest r) first
            exc_items.sort_unstable_by(|a, b| a.dist.total_cmp(&b.dist));
            // Sort deposit faces: farthest/distal (largest r) first
            dep_faces.sort_unstable_by(|a, b| b.1.total_cmp(&a.1));

            // Scale excavated volumes so total excavated stream == total deposited stream
            let scale = total_dep_vol / total_exc_vol;
            let mut exc_idx = 0usize;
            let mut exc_rem = exc_items[0].vol_total * scale;
            let mut dep_frac = vec![0.0_f64; nm];
            let mut dep_ages: Vec<Vec<(u16, f64)>> = if track_any_ages {
                vec![Vec::new(); nm]
            } else {
                Vec::new()
            };

            for (f, dist, dep_vol) in dep_faces {
                dep_frac.fill(0.0);
                for bins in &mut dep_ages {
                    bins.clear();
                }
                let mut need = dep_vol;
                while need > 0.0 && exc_idx < exc_items.len() {
                    let take = need.min(exc_rem);
                    let item = &exc_items[exc_idx];
                    let item_tot = item.vol_total;
                    if item_tot > 0.0 {
                        let ratio = take / item_tot;
                        for m in 0..nm {
                            dep_frac[m] += item.vol_mat[m] * ratio;
                            if track_any_ages && !item.vol_ages[m].is_empty() {
                                add_sparse_bins_in_place(&mut dep_ages[m], &item.vol_ages[m], ratio);
                            }
                        }
                    }
                    need -= take;
                    exc_rem -= take;
                    if exc_rem <= 1e-15 * total_dep_vol {
                        exc_idx += 1;
                        if exc_idx < exc_items.len() {
                            exc_rem = exc_items[exc_idx].vol_total * scale;
                        }
                    }
                }
                // Normalize dep_frac & dep_ages, inject newly formed glass if dist >= r_onset, and push
                let fsum: f64 = dep_frac.iter().sum();
                if fsum > 0.0 {
                    let inv = 1.0 / fsum;
                    for v in &mut dep_frac {
                        *v *= inv;
                    }
                    for bins in &mut dep_ages {
                        for (_, v) in bins.iter_mut() {
                            *v *= inv;
                        }
                    }
                    inject_new_glass(dist, &mut dep_frac, &mut dep_ages);
                    columns[f].push_with_ages(
                        ejecta_thickness[f],
                        &dep_frac,
                        1.0,
                        &dep_ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                } else {
                    let mut fracs = mixed_frac.clone();
                    let mut ages = mixed_ages.clone();
                    inject_new_glass(dist, &mut fracs, &mut ages);
                    columns[f].push_with_ages(
                        ejecta_thickness[f],
                        &fracs,
                        1.0,
                        &ages,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                    );
                }
            }
        }
    }
}

/// Apply exact volume-conserving lateral material transport across mesh edges from a diffusion
/// or slope-collapse step (preserving both material fractions and sparse age histograms).
pub fn apply_lateral_transport(
    columns: &mut [FaceColumn],
    face_area: ArrayView1<'_, f64>,
    transfers: &[crate::surface::EdgeTransfer],
    cfg: CraterTransportConfig,
) {
    let nf = columns.len();
    let nm = cfg.n_materials;
    if nf == 0 || nm == 0 || transfers.is_empty() {
        return;
    }
    let track_any_ages = cfg.age_bin_config.is_some();

    // 1. Accumulate total outgoing volume per donor face
    let mut out_vol = vec![0.0_f64; nf];
    for t in transfers {
        if t.volume > 0.0 && t.src < nf && t.dst < nf {
            out_vol[t.src] += t.volume;
        }
    }

    // 2. Pop total outgoing thickness from each donor face -> exact popped material volumes & age volumes [m^3]
    let mut popped_mat_vol: Vec<Vec<f64>> = vec![Vec::new(); nf];
    let mut popped_age_vol: Vec<Vec<Vec<(u16, f64)>>> = if track_any_ages {
        vec![Vec::new(); nf]
    } else {
        Vec::new()
    };
    for f in 0..nf {
        let vo = out_vol[f];
        let area = face_area[f];
        if vo > 0.0 && area > 0.0 {
            let depth = vo / area;
            let (popped, popped_ages) = columns[f].pop_with_ages(depth, nm);
            let mut mv = vec![0.0_f64; nm];
            for m in 0..nm {
                mv[m] = popped[m] * area;
            }
            popped_mat_vol[f] = mv;
            if track_any_ages && popped_ages.iter().any(|b| !b.is_empty()) {
                popped_age_vol[f] = popped_ages
                    .into_iter()
                    .map(|bins| bins.into_iter().map(|(b, h)| (b, h * area)).collect())
                    .collect();
            }
        }
    }

    // 3. Route each edge's exact fractional share of donor material & age volume to its receiver face
    let mut in_mat_vol: Vec<Vec<f64>> = vec![Vec::new(); nf];
    let mut in_age_vol: Vec<Vec<Vec<(u16, f64)>>> = if track_any_ages {
        vec![Vec::new(); nf]
    } else {
        Vec::new()
    };
    for t in transfers {
        if !(t.volume > 0.0) || t.src >= nf || t.dst >= nf {
            continue;
        }
        let vo = out_vol[t.src];
        if !(vo > 0.0) || popped_mat_vol[t.src].is_empty() {
            continue;
        }
        let share = t.volume / vo;
        let dst_buf = &mut in_mat_vol[t.dst];
        if dst_buf.is_empty() {
            dst_buf.resize(nm, 0.0);
        }
        let src_mv = &popped_mat_vol[t.src];
        for m in 0..nm {
            dst_buf[m] += src_mv[m] * share;
        }
        if track_any_ages && !popped_age_vol[t.src].is_empty() {
            if in_age_vol[t.dst].is_empty() {
                in_age_vol[t.dst] = vec![Vec::new(); nm];
            }
            for m in 0..nm {
                if !popped_age_vol[t.src][m].is_empty() {
                    let src_slice = popped_age_vol[t.src][m].clone();
                    add_sparse_bins_in_place(&mut in_age_vol[t.dst][m], &src_slice, share);
                }
            }
        }
    }

    // 4. Push combined incoming deposit onto each receiver face
    let mut frac = vec![0.0_f64; nm];
    for f in 0..nf {
        if in_mat_vol[f].is_empty() {
            continue;
        }
        let area = face_area[f];
        if !(area > 0.0) {
            continue;
        }
        let tot_vol: f64 = in_mat_vol[f].iter().sum();
        if !(tot_vol > 0.0) {
            continue;
        }
        let thickness = tot_vol / area;
        for m in 0..nm {
            frac[m] = in_mat_vol[f][m] / tot_vol;
        }
        let ages: Vec<Vec<(u16, f64)>> = if track_any_ages && !in_age_vol[f].is_empty() {
            in_age_vol[f]
                .iter()
                .map(|bins| bins.iter().map(|&(b, v)| (b, v / tot_vol)).collect())
                .collect()
        } else {
            Vec::new()
        };
        columns[f].push_with_ages(
            thickness,
            &frac,
            1.0,
            &ages,
            cfg.merge_tolerance,
            cfg.min_layer_thickness,
            cfg.max_layers_per_face,
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use numpy::ndarray::array;

    #[test]
    fn test_column_push_pop_and_surface_fraction() {
        let mut col = FaceColumn::new(0); // basement = anorthosite (0)
        // Push 10 m of basalt (1)
        col.push(10.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        assert_eq!(col.layers.len(), 1);
        assert_eq!(col.surface_fractions(5.0, 2), vec![0.0, 1.0]);

        // Surface fraction over 20 m mixes 10 m basalt + 10 m basement anorthosite
        let sf = col.surface_fractions(20.0, 2);
        assert!((sf[0] - 0.5).abs() < 1e-12);
        assert!((sf[1] - 0.5).abs() < 1e-12);

        // Pop 15 m: removes all 10 m basalt + 5 m basement anorthosite
        let popped = col.pop(15.0, 2);
        assert!((popped[0] - 5.0).abs() < 1e-12);
        assert!((popped[1] - 10.0).abs() < 1e-12);
        assert!(col.layers.is_empty());
    }

    #[test]
    fn test_inverted_stratigraphy_conserves_material_volumes() {
        // 4 faces: 2 cavity faces (inner r=100 has deep anorthosite under 5m basalt, outer r=400 has 20m basalt)
        //          2 ejecta faces (proximal r=1200, distal r=3000)
        let mut cols = vec![
            FaceColumn::new(0),
            FaceColumn::new(0),
            FaceColumn::new(0),
            FaceColumn::new(0),
        ];
        // Face 0 (center): 5 m basalt over anorthosite basement
        cols[0].push(5.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);
        // Face 1 (outer cavity): 20 m basalt over anorthosite basement
        cols[1].push(20.0, &[0.0, 1.0], 0.0, 1e-3, 1e-4, 64);

        let dist = array![100.0, 400.0, 1200.0, 3000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        // Excavate 15 m at center (5 m basalt + 10 m anorthosite) and 10 m at outer cavity (10 m basalt)
        // Total excavated: 15 m*100 = 1500 basalt, 10 m*100 = 1000 anorthosite (2500 total)
        let crater_dz = array![-15.0, -10.0, 0.0, 0.0];
        // Deposit 15 m at proximal (1500 vol) and 10 m at distal (1000 vol) = 2500 total
        let ejecta = array![0.0, 0.0, 15.0, 10.0];

        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            age_bin_config: None,
            glass_production: None,
        };
        apply_crater_transport(
            &mut cols,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            cfg,
            None,
        );

        // Distal face (index 3) should receive inner-cavity material (richer in anorthosite = 10/15 = 2/3)
        let distal_f = cols[3].surface_fractions(10.0, 2);
        let prox_f = cols[2].surface_fractions(15.0, 2);
        assert!(
            distal_f[0] > prox_f[0],
            "expected distal ejecta ({}) to be richer in deep anorthosite than proximal ({})",
            distal_f[0],
            prox_f[0]
        );

        // Exact per-material volume conservation across ejecta faces:
        let dep_anorth = distal_f[0] * 10.0 * 100.0 + prox_f[0] * 15.0 * 100.0;
        let dep_basalt = distal_f[1] * 10.0 * 100.0 + prox_f[1] * 15.0 * 100.0;
        assert!((dep_anorth - 1000.0).abs() < 1e-9, "anorthosite vol={dep_anorth}");
        assert!((dep_basalt - 1500.0).abs() < 1e-9, "basalt vol={dep_basalt}");
    }

    #[test]
    fn test_ragged_roundtrip() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack.add_initial_layer("basalt", &[0.0, 10.0, 20.0, 0.0], 0.0).unwrap();

        let rdata = stack.to_ragged_face_data().unwrap();
        let restored = CompositionStack::from_ragged_face_data(&rdata).unwrap();
        assert_eq!(restored.n_face, 4);
        assert_eq!(restored.n_materials(), 2);
        assert_eq!(
            restored.surface_fraction("basalt", 5.0, None).unwrap(),
            array![0.0, 1.0, 1.0, 0.0]
        );
    }

    #[test]
    fn test_vertical_mixing_conserves_material_and_dilutes_thin_veneer() {
        let mut stack = CompositionStack::new(2);
        let mut anorth = MaterialSpec::new("anorthosite");
        anorth.albedo = 0.35;
        let mut basalt = MaterialSpec::new("basalt");
        basalt.albedo = 0.09;
        stack.add_material(anorth).unwrap();
        stack.add_material(basalt).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Face 0: 100 m competent basalt with a 0.1 m fragmented anorthosite ray veneer on top
        // Face 1: bare competent anorthosite basement (mixing converts top 1.0 m into fragmented regolith)
        stack.add_initial_layer("basalt", &[100.0, 0.0], 0.0).unwrap();
        stack.add_initial_layer("anorthosite", &[0.1, 0.0], 1.0).unwrap();

        // Before mixing: top layer (depth=0) on face 0 is 100% anorthosite veneer; regolith is 0.1 m on face 0, 0 m on face 1
        assert!((stack.surface_fraction("anorthosite", 0.0, None).unwrap()[0] - 1.0).abs() < 1e-12);
        assert!((stack.regolith_thickness(0.5, None)[0] - 0.1).abs() < 1e-12);
        assert!((stack.regolith_thickness(0.5, None)[1] - 0.0).abs() < 1e-12);

        // Mix top 1.0 m -> 0.1 m anorthosite + 0.9 m basalt => 10% anorthosite / 90% basalt, and 1.0 m regolith on both faces
        stack.apply_vertical_mixing(&[1.0, 1.0]).unwrap();
        let af = stack.surface_fraction("anorthosite", 0.0, None).unwrap();
        let bf = stack.surface_fraction("basalt", 0.0, None).unwrap();
        let reg = stack.regolith_thickness(0.5, None);
        assert!((af[0] - 0.1).abs() < 1e-12);
        assert!((bf[0] - 0.9).abs() < 1e-12);
        assert!((af[1] - 1.0).abs() < 1e-12);
        assert!((reg[0] - 1.0).abs() < 1e-12);
        assert!((reg[1] - 1.0).abs() < 1e-12);

        // Surface albedo reflects the 10/90 mix: 0.1*0.35 + 0.9*0.09 = 0.116
        let alb = stack.surface_albedo(0.0, None).unwrap();
        assert!((alb[0] - 0.116).abs() < 1e-12);
        assert!((alb[1] - 0.35).abs() < 1e-12);
    }

    #[test]
    fn test_lateral_transport_conserves_volume_exactly() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("anorthosite")).unwrap();
        stack.add_material(MaterialSpec::new("basalt")).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        // Thick explicit layers on all 4 faces so pops never hit basement:
        // Face 0,1: 50 m basalt; Face 2,3: 50 m anorthosite
        stack.add_initial_layer("basalt", &[50.0, 50.0, 0.0, 0.0], 0.0).unwrap();
        stack.add_initial_layer("anorthosite", &[0.0, 0.0, 50.0, 50.0], 0.0).unwrap();

        let areas = array![100.0, 150.0, 120.0, 80.0];
        let mut elev = array![100.0, 100.0, 100.0, 100.0];
        let datum = 0.0;
        let before = stack.material_volumes_above_datum(areas.view(), elev.view(), datum, None);

        // Directed edge transfers including erosion, through-flow (face 1), and multi-donor deposition (face 2)
        let transfers = vec![
            crate::surface::EdgeTransfer { src: 0, dst: 1, volume: 300.0 },
            crate::surface::EdgeTransfer { src: 1, dst: 2, volume: 450.0 },
            crate::surface::EdgeTransfer { src: 3, dst: 2, volume: 200.0 },
            crate::surface::EdgeTransfer { src: 0, dst: 2, volume: 100.0 },
        ];
        stack.apply_lateral_transport_subset(None, areas.view(), &transfers);
        for t in &transfers {
            elev[t.src] -= t.volume / areas[t.src];
            elev[t.dst] += t.volume / areas[t.dst];
        }

        let after = stack.material_volumes_above_datum(areas.view(), elev.view(), datum, None);
        for m in 0..2 {
            let rel_err = (after[m] - before[m]).abs() / before[m].max(1.0);
            assert!(
                rel_err < 1e-14,
                "material {m} volume not conserved: before={}, after={}, rel_err={rel_err}",
                before[m],
                after[m]
            );
        }
        // Face 2 (originally 100% anorthosite) must now have basalt transported onto its surface
        let bf = stack.surface_fraction("basalt", 1.0, None).unwrap();
        assert!(bf[2] > 0.5, "expected basalt deposited onto face 2, got {}", bf[2]);
    }

    #[test]
    fn test_huang2018_glass_production_destruction_and_onset_cutoff() {
        let mut stack = CompositionStack::new(4);
        stack.add_material(MaterialSpec::new("regolith")).unwrap();
        let mut glass_spec = MaterialSpec::new("impact glass");
        glass_spec.track_age = true;
        stack.add_material(glass_spec).unwrap();
        stack.set_basement_uniform("regolith", 0.0).unwrap();
        stack.set_age_bins(3000.0, 0.0, 50.0).unwrap();
        // Onset distance = 10 R; crater radius = 500 m -> onset = 5000 m
        stack
            .set_glass_production("impact glass", 0.1, 10.0, 1.5, 3.4e6)
            .unwrap();

        // Seed preexisting old glass (age bin 40 -> ~2025 Ma) on BOTH inner (Zone I/III) and outer (Zone II) cavity faces
        let old_bin = stack.age_bin_config.unwrap().bin_index(2025.0).unwrap();
        let old_ages = vec![Vec::new(), vec![(old_bin, 0.2)]];
        stack.columns[0].push_with_ages(10.0, &[0.8, 0.2], 1.0, &old_ages, 1e-3, 1e-4, 64);
        stack.columns[1].push_with_ages(10.0, &[0.8, 0.2], 1.0, &old_ages, 1e-3, 1e-4, 64);

        // Crater radius = 500 m, transient_radius = 400 m, melt_fraction = 0.02 -> r_melt ≈ 109 m, r_shock ≈ 163 m
        // Face 0 (r=50 m < r_shock): Zone I/III -> preexisting old glass destroyed!
        // Face 1 (r=350 m > r_shock): Zone II -> preexisting old glass survives!
        // Face 2 (r=1500 m = 3 R < 10 R): proximal ejecta -> receives surviving old glass, NO newly formed glass!
        // Face 3 (r=8000 m = 16 R >= 10 R): distal ejecta -> receives newly formed young glass (bin for 25 Ma = bin 0)!
        let dist = array![50.0, 350.0, 1500.0, 8000.0];
        let area = array![100.0, 100.0, 100.0, 100.0];
        let crater_dz = array![-10.0, -10.0, 0.0, 0.0];
        let ejecta = array![0.0, 0.0, 10.0, 10.0];
        let cfg = CraterTransportConfig {
            n_materials: 2,
            merge_tolerance: 1e-3,
            min_layer_thickness: 1e-4,
            max_layers_per_face: 64,
            transport_mode: TransportMode::InvertedStratigraphy,
            secondary_mixing_factor: 0.0,
            age_bin_config: stack.age_bin_config,
            glass_production: stack.glass_production,
        };
        let ev = CraterEventInfo {
            radius: 500.0,
            transient_radius: 400.0,
            age_ma: Some(25.0),
            melt_fraction: 0.02,
        };
        apply_crater_transport(
            &mut stack.columns,
            dist.view(),
            area.view(),
            crater_dz.view(),
            None,
            ejecta.view(),
            cfg,
            Some(ev),
        );

        let n_bins = stack.age_bin_config.unwrap().n_bins();
        let young_bin = stack.age_bin_config.unwrap().bin_index(25.0).unwrap() as usize;
        let prox_hist = stack.columns[2].surface_age_histogram(1, 10.0, n_bins);
        let dist_hist = stack.columns[3].surface_age_histogram(1, 10.0, n_bins);

        // Proximal face (3 R < 10 R): NO newly formed young glass, HAS surviving old glass from Zone II
        assert_eq!(prox_hist[young_bin], 0.0, "proximal ejecta inside onset should have no new glass");
        assert!(prox_hist[old_bin as usize] > 0.15, "proximal ejecta should retain surviving old glass from Zone II");

        // Distal face (16 R >= 10 R): HAS newly formed young glass, and old glass from Zone I was destroyed
        assert!(dist_hist[young_bin] > 0.0, "distal ejecta beyond onset must receive newly formed young glass");
        assert!(dist_hist[old_bin as usize] < 1e-12, "old glass in Zone I/III must be destroyed");

        // Ragged roundtrip must preserve age histograms identically
        let rdata = stack.to_ragged_face_data().unwrap();
        let restored = CompositionStack::from_ragged_face_data(&rdata).unwrap();
        let (_, h_orig) = stack.age_distribution("impact glass", 10.0, None).unwrap();
        let (_, h_rest) = restored.age_distribution("impact glass", 10.0, None).unwrap();
        for (a, b) in h_orig.iter().zip(h_rest.iter()) {
            assert!((a - b).abs() < 1e-6, "age histogram mismatch after ragged roundtrip: {a} vs {b}");
        }
    }
}
