//! Per-face stratigraphic layer column (`Layer` and `FaceColumn`).

use super::age::{
    AGE_ENTRY_EPS, AgeEntry, add_age_entries_to_vol_with_scratch, age_entries_l1_diff,
    merge_age_entries_in_place, normalize_age_vols_into,
};
use super::types::{DEFAULT_MATERIAL_ALBEDO, not_positive_normal};

#[inline]
fn build_normalized_fractions_box(fractions: &[f64], inv: f64) -> Box<[f64]> {
    if fractions.len() <= 16 {
        let mut buf = [0.0_f64; 16];
        for (dst, &v) in buf[..fractions.len()].iter_mut().zip(fractions.iter()) {
            *dst = v.max(0.0) * inv;
        }
        Box::from(&buf[..fractions.len()])
    } else {
        let vec: Vec<f64> = fractions.iter().map(|&v| v.max(0.0) * inv).collect();
        Box::from(vec.as_slice())
    }
}

#[inline]
fn build_normalized_ages_box(age_bins: &[AgeEntry], inv: f64) -> Box<[AgeEntry]> {
    if age_bins.is_empty() {
        return Box::default();
    }
    if age_bins.len() <= 128 {
        let mut buf = [AgeEntry { key: 0, val: 0.0 }; 128];
        let mut m = 0usize;
        for e in age_bins {
            let nv = (e.val as f64 * inv) as f32;
            if nv > AGE_ENTRY_EPS {
                buf[m] = AgeEntry {
                    key: e.key,
                    val: nv,
                };
                m += 1;
            }
        }
        if m == 0 {
            Box::default()
        } else {
            Box::from(&buf[..m])
        }
    } else {
        let vec: Vec<AgeEntry> = age_bins
            .iter()
            .filter_map(|e| {
                let nv = (e.val as f64 * inv) as f32;
                if nv > AGE_ENTRY_EPS {
                    Some(AgeEntry {
                        key: e.key,
                        val: nv,
                    })
                } else {
                    None
                }
            })
            .collect();
        if vec.is_empty() {
            Box::default()
        } else {
            Box::from(vec.as_slice())
        }
    }
}

/// A single compositional stratum inside a [`FaceColumn`].
#[derive(Clone, Debug, PartialEq)]
pub struct Layer {
    /// Stratum thickness (m).
    pub thickness: f64,
    /// Normalized material volume fractions summing to `1.0`.
    pub fractions: Box<[f64]>,
    /// Fragmented (regolith/breccia) fraction in `[0.0, 1.0]` (`0.0` = competent bedrock, `1.0` = fragmented).
    pub fragmented_fraction: f64,
    /// Optional flat sorted sparse age histogram across all age-tracked materials.
    /// Empty (`Box::default()`, 0 heap bytes) when no age-tracked material is present.
    pub age_bins: Box<[AgeEntry]>,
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
    /// Construct an empty [`FaceColumn`] over the semi-infinite `basement_id`.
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
        if not_positive_normal(depth) {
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

    /// Push a layer with optional flat sorted sparse age histogram (`age_bins: &[AgeEntry]`).
    #[allow(clippy::too_many_arguments)]
    pub fn push_with_ages(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        age_bins: &[AgeEntry],
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !thickness.is_finite() || thickness <= 0.0 || fractions.is_empty() {
            return;
        }
        // Normalize fractions defensively
        let sum: f64 = fractions.iter().copied().filter(|v| *v > 0.0).sum();
        if not_positive_normal(sum) {
            return;
        }
        let inv = 1.0 / sum;
        let frag = fragmented_fraction.clamp(0.0, 1.0);
        let has_ages = !age_bins.is_empty();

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

        if let Some(top) = self.layers.last_mut() {
            let mut max_diff = top
                .fractions
                .iter()
                .zip(fractions.iter())
                .map(|(&a, &b)| (a - b.max(0.0) * inv).abs())
                .fold(0.0_f64, f64::max)
                .max((top.fragmented_fraction - frag).abs());

            if has_ages || !top.age_bins.is_empty() {
                max_diff = max_diff.max(age_entries_l1_diff(&top.age_bins, age_bins));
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
                    merge_age_entries_in_place(&mut top.age_bins, w_old, age_bins, w_new * inv);
                }
                top.thickness = new_t;
                return;
            }
        }

        let norm_fracs = build_normalized_fractions_box(fractions, inv);
        let norm_ages = build_normalized_ages_box(age_bins, inv);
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

    /// Insert a structural uplift stratum at the base of the explicit column (`layers[0]`, directly
    /// above the semi-infinite basement), preserving overlying surface stratigraphy in place.
    #[allow(clippy::too_many_arguments)]
    pub fn push_bottom_with_ages(
        &mut self,
        thickness: f64,
        fractions: &[f64],
        fragmented_fraction: f64,
        age_bins: &[AgeEntry],
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
    ) {
        if !thickness.is_finite() || thickness <= 0.0 || fractions.is_empty() {
            return;
        }
        let sum: f64 = fractions.iter().copied().filter(|v| *v > 0.0).sum();
        if not_positive_normal(sum) {
            return;
        }
        let inv = 1.0 / sum;
        let frag = fragmented_fraction.clamp(0.0, 1.0);
        let has_ages = !age_bins.is_empty();

        // Because the bottom of `self.layers` sits directly atop the semi-infinite `basement_id`,
        // uplifting pure matching basement from below is already represented implicitly by the
        // surface elevation increase without adding an explicit bottom layer.
        if !has_ages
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

        if let Some(bot) = self.layers.first_mut() {
            let mut max_diff = bot
                .fractions
                .iter()
                .zip(fractions.iter())
                .map(|(&a, &b)| (a - b.max(0.0) * inv).abs())
                .fold(0.0_f64, f64::max)
                .max((bot.fragmented_fraction - frag).abs());

            if has_ages || !bot.age_bins.is_empty() {
                max_diff = max_diff.max(age_entries_l1_diff(&bot.age_bins, age_bins));
            }

            if max_diff <= merge_tolerance || thickness < min_layer_thickness {
                let new_t = bot.thickness + thickness;
                let w_old = bot.thickness / new_t;
                let w_new = thickness / new_t;
                let mut fsum = 0.0;
                for (a, &b) in bot.fractions.iter_mut().zip(fractions.iter()) {
                    *a = (*a * w_old + b.max(0.0) * inv * w_new).clamp(0.0, 1.0);
                    fsum += *a;
                }
                if fsum > 0.0 {
                    let finv = 1.0 / fsum;
                    for a in &mut bot.fractions {
                        *a = (*a * finv).clamp(0.0, 1.0);
                    }
                }
                bot.fragmented_fraction =
                    (bot.fragmented_fraction * w_old + frag * w_new).clamp(0.0, 1.0);
                if has_ages || !bot.age_bins.is_empty() {
                    merge_age_entries_in_place(&mut bot.age_bins, w_old, age_bins, w_new * inv);
                }
                bot.thickness = new_t;
                return;
            }
        }

        let norm_fracs = build_normalized_fractions_box(fractions, inv);
        let norm_ages = build_normalized_ages_box(age_bins, inv);
        self.layers.insert(
            0,
            Layer {
                thickness,
                fractions: norm_fracs,
                fragmented_fraction: frag,
                age_bins: norm_ages,
            },
        );

        if max_layers >= 2 && self.layers.len() > max_layers {
            self.compress_one();
        }
    }

    /// Remove `depth` meters from the base of the explicit column (`layers[0..]`, drawing any
    /// remainder from `self.basement_id`), preserving overlying surficial layers intact.
    pub fn pop_bottom_with_ages(
        &mut self,
        depth: f64,
        n_materials: usize,
    ) -> (Vec<f64>, Vec<(u32, f64)>) {
        let mut out = vec![0.0_f64; n_materials];
        let mut out_ages: Vec<(u32, f64)> = Vec::new();
        if !depth.is_finite() || depth <= 0.0 || n_materials == 0 {
            return (out, out_ages);
        }
        let mut age_scratch: Vec<(u32, f64)> = Vec::new();
        let mut rem = depth;
        while rem > 0.0 {
            if let Some(bot) = self.layers.first_mut() {
                let take = bot.thickness.min(rem);
                for (m, &f) in bot.fractions.iter().enumerate() {
                    out[m] += take * f;
                }
                if !bot.age_bins.is_empty() {
                    add_age_entries_to_vol_with_scratch(
                        &mut out_ages,
                        &bot.age_bins,
                        take,
                        &mut age_scratch,
                    );
                }
                if bot.thickness <= rem {
                    rem -= take;
                    self.layers.remove(0);
                } else {
                    bot.thickness -= rem;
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
                diff += age_entries_l1_diff(&a.age_bins, &b.age_bins);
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
            lower.fragmented_fraction = (lower.fragmented_fraction * w_lo
                + upper.fragmented_fraction * w_hi)
                .clamp(0.0, 1.0);
            if !lower.age_bins.is_empty() || !upper.age_bins.is_empty() {
                merge_age_entries_in_place(&mut lower.age_bins, w_lo, &upper.age_bins, w_hi);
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

    /// Excavate `depth` meters from the top of the column into caller-owned buffers `out`, `out_ages`,
    /// and ping-pong `age_scratch` without per-face heap allocations.
    pub(super) fn pop_with_ages_into(
        &mut self,
        depth: f64,
        n_materials: usize,
        out: &mut [f64],
        out_ages: &mut Vec<(u32, f64)>,
        age_scratch: &mut Vec<(u32, f64)>,
    ) {
        out[..n_materials].fill(0.0);
        out_ages.clear();
        if !depth.is_finite() || depth <= 0.0 || n_materials == 0 {
            return;
        }
        let mut rem = depth;
        while rem > 0.0 {
            if let Some(top) = self.layers.last_mut() {
                let take = top.thickness.min(rem);
                for (m, &f) in top.fractions.iter().enumerate() {
                    out[m] += take * f;
                }
                if !top.age_bins.is_empty() {
                    add_age_entries_to_vol_with_scratch(out_ages, &top.age_bins, take, age_scratch);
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
    }

    /// Excavate `depth` meters from the top of the column, returning both per-material thicknesses
    /// and flat sorted sparse age-bin thicknesses (`(key, thickness_m)`).
    pub fn pop_with_ages(&mut self, depth: f64, n_materials: usize) -> (Vec<f64>, Vec<(u32, f64)>) {
        let mut out = vec![0.0_f64; n_materials];
        let mut out_ages: Vec<(u32, f64)> = Vec::new();
        let mut age_scratch: Vec<(u32, f64)> = Vec::new();
        self.pop_with_ages_into(
            depth,
            n_materials,
            &mut out,
            &mut out_ages,
            &mut age_scratch,
        );
        (out, out_ages)
    }

    /// Homogenize and fragment the top `depth` meters of the column in place using caller-provided
    /// reusable scratch buffers so repeated calls perform zero steady-state heap allocations.
    #[allow(clippy::too_many_arguments)]
    pub fn mix_top_with_scratch(
        &mut self,
        depth: f64,
        n_materials: usize,
        merge_tolerance: f64,
        min_layer_thickness: f64,
        max_layers: usize,
        popped_buf: &mut Vec<f64>,
        popped_ages: &mut Vec<(u32, f64)>,
        age_scratch: &mut Vec<(u32, f64)>,
        norm_ages: &mut Vec<AgeEntry>,
    ) {
        if !depth.is_finite() || depth <= 0.0 || n_materials == 0 {
            return;
        }
        if self.layers.is_empty() && (self.basement_fragmented - 1.0).abs() <= merge_tolerance {
            return;
        }
        if let Some(top) = self.layers.last()
            && top.thickness >= depth
            && (top.fragmented_fraction - 1.0).abs() <= merge_tolerance
        {
            return;
        }
        if popped_buf.len() < n_materials {
            popped_buf.resize(n_materials, 0.0);
        }
        self.pop_with_ages_into(
            depth,
            n_materials,
            &mut popped_buf[..n_materials],
            popped_ages,
            age_scratch,
        );
        let sum: f64 = popped_buf[..n_materials].iter().sum();
        if not_positive_normal(sum) {
            return;
        }
        let inv = 1.0 / sum;
        for v in &mut popped_buf[..n_materials] {
            *v *= inv;
        }
        normalize_age_vols_into(popped_ages, sum, norm_ages);
        self.push_with_ages(
            sum,
            &popped_buf[..n_materials],
            1.0,
            norm_ages,
            merge_tolerance,
            min_layer_thickness,
            max_layers,
        );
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
        if !depth.is_finite() || depth <= 0.0 || n_materials == 0 {
            return;
        }
        if self.layers.is_empty() && (self.basement_fragmented - 1.0).abs() <= merge_tolerance {
            return;
        }
        if let Some(top) = self.layers.last()
            && top.thickness >= depth
            && (top.fragmented_fraction - 1.0).abs() <= merge_tolerance
        {
            return;
        }
        if n_materials <= 16 {
            let mut fracs = [0.0_f64; 16];
            let mut popped_ages: Vec<(u32, f64)> = Vec::new();
            let mut age_scratch: Vec<(u32, f64)> = Vec::new();
            self.pop_with_ages_into(
                depth,
                n_materials,
                &mut fracs[..n_materials],
                &mut popped_ages,
                &mut age_scratch,
            );
            let sum: f64 = fracs[..n_materials].iter().sum();
            if not_positive_normal(sum) {
                return;
            }
            let inv = 1.0 / sum;
            for v in &mut fracs[..n_materials] {
                *v *= inv;
            }
            if popped_ages.is_empty() {
                self.push_with_ages(
                    sum,
                    &fracs[..n_materials],
                    1.0,
                    &[],
                    merge_tolerance,
                    min_layer_thickness,
                    max_layers,
                );
            } else {
                let mut norm_ages = Vec::with_capacity(popped_ages.len());
                normalize_age_vols_into(&popped_ages, sum, &mut norm_ages);
                self.push_with_ages(
                    sum,
                    &fracs[..n_materials],
                    1.0,
                    &norm_ages,
                    merge_tolerance,
                    min_layer_thickness,
                    max_layers,
                );
            }
        } else {
            let mut popped_buf = vec![0.0_f64; n_materials];
            let mut popped_ages = Vec::new();
            let mut age_scratch = Vec::new();
            let mut norm_ages = Vec::new();
            self.mix_top_with_scratch(
                depth,
                n_materials,
                merge_tolerance,
                min_layer_thickness,
                max_layers,
                &mut popped_buf,
                &mut popped_ages,
                &mut age_scratch,
                &mut norm_ages,
            );
        }
    }

    /// Thickness-weighted age histogram for `material_id` averaged over the top `depth` meters
    /// (returns a dense vector of length `n_bins` with fractional abundance in each age bin).
    pub fn surface_age_histogram(&self, material_id: usize, depth: f64, n_bins: usize) -> Vec<f64> {
        let mut hist = vec![0.0_f64; n_bins];
        if n_bins == 0 {
            return hist;
        }
        if not_positive_normal(depth) {
            if let Some(top) = self.layers.last() {
                for &e in top.age_bins.iter() {
                    if e.mat() == material_id {
                        let b = e.bin() as usize;
                        if b < n_bins {
                            hist[b] += e.val as f64;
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
            for &e in layer.age_bins.iter() {
                if e.mat() == material_id {
                    let b = e.bin() as usize;
                    if b < n_bins {
                        hist[b] += take * (e.val as f64);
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
        if not_positive_normal(depth) {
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

    /// Zero-allocation thickness-weighted fraction of `mat_idx` averaged over the top `depth` meters.
    /// If `depth <= 0.0`, returns the top explicit layer's fraction for `mat_idx` (or `1.0` if bare matching basement).
    #[inline]
    pub fn material_surface_fraction(&self, depth: f64, mat_idx: usize) -> f64 {
        if not_positive_normal(depth) {
            if let Some(top) = self.layers.last() {
                return top.fractions.get(mat_idx).copied().unwrap_or(0.0);
            }
            return if self.basement_id == mat_idx {
                1.0
            } else {
                0.0
            };
        }

        let mut rem = depth;
        let mut acc = 0.0_f64;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            if let Some(&f) = layer.fractions.get(mat_idx) {
                acc += take * f;
            }
            rem -= take;
        }
        if rem > 0.0 && self.basement_id == mat_idx {
            acc += rem;
        }
        (acc / depth).clamp(0.0, 1.0)
    }

    /// Zero-allocation thickness-weighted surface albedo averaged over the top `depth` meters.
    /// Returns [`DEFAULT_MATERIAL_ALBEDO`] when `albedos` is empty.
    #[inline]
    pub fn weighted_surface_albedo(&self, depth: f64, albedos: &[f64]) -> f64 {
        if albedos.is_empty() {
            return DEFAULT_MATERIAL_ALBEDO;
        }
        if not_positive_normal(depth) {
            if let Some(top) = self.layers.last() {
                return top
                    .fractions
                    .iter()
                    .zip(albedos.iter())
                    .map(|(&f, &a)| f * a)
                    .sum::<f64>()
                    .clamp(0.0, 1.0);
            }
            return albedos
                .get(self.basement_id)
                .copied()
                .unwrap_or(DEFAULT_MATERIAL_ALBEDO)
                .clamp(0.0, 1.0);
        }

        let mut rem = depth;
        let mut weighted_sum = 0.0_f64;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            let layer_alb: f64 = layer
                .fractions
                .iter()
                .zip(albedos.iter())
                .map(|(&f, &a)| f * a)
                .sum();
            weighted_sum += take * layer_alb;
            rem -= take;
        }
        if rem > 0.0
            && let Some(&base_alb) = albedos.get(self.basement_id)
        {
            weighted_sum += rem * base_alb;
        }
        (weighted_sum / depth).clamp(0.0, 1.0)
    }

    /// Return a top-down virtual drill core down to `max_depth` meters as `(thickness, fractions, fragmented_fraction)`.
    pub fn sample_core(&self, max_depth: f64, n_materials: usize) -> Vec<(f64, Vec<f64>, f64)> {
        let mut core = Vec::new();
        if not_positive_normal(max_depth) || n_materials == 0 {
            return core;
        }
        let mut rem = max_depth;
        for layer in self.layers.iter().rev() {
            if rem <= 0.0 {
                break;
            }
            let take = layer.thickness.min(rem);
            core.push((take, layer.fractions.to_vec(), layer.fragmented_fraction));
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
