//! Ragged CSR / Zarr v3 serialization and deserialization for `CompositionStack`.

use super::age::{AGE_ENTRY_EPS, AgeEntry};
use super::column::Layer;
use super::physics::SecondaryMixingParams;
use super::stack::CompositionStack;
use super::types::{AgeBinConfig, GlassProductionConfig, MaterialSpec, TransportMode};
use crate::surface::ragged::{RaggedCol, RaggedDtype, RaggedFaceData};
use crate::{CratermakerError, Result};
use serde_json::{Map, Value};
use std::collections::BTreeMap;

impl CompositionStack {
    /// Export this `CompositionStack` into a [`RaggedFaceData`] (`kind="record"`) suitable for
    /// attaching to `Surface.ragged` and persisting in `surface.zarr/ragged_shards/`.
    pub fn to_ragged_face_data(&self) -> Result<RaggedFaceData> {
        let mut fields = BTreeMap::new();
        fields.insert("thickness".to_string(), RaggedDtype::F64);
        fields.insert("fragmented".to_string(), RaggedDtype::F32);
        for mat in &self.materials {
            fields.insert(mat.name.clone(), RaggedDtype::F32);
        }

        // Check if any layer across the mesh has sparse age entries; if so, emit a compact
        // 2-level nested ragged dataset (`age_entries: [{key: u32, frac: f32}]`) rather than
        // expanding every populated `(material, bin)` into a dense per-layer f32 column.
        let has_any_ages = self
            .columns
            .iter()
            .any(|col| col.layers.iter().any(|l| !l.age_bins.is_empty()));

        let mut attrs = Map::new();
        attrs.insert(
            "materials".to_string(),
            serde_json::to_value(&self.materials)?,
        );
        attrs.insert(
            "transport_mode".to_string(),
            serde_json::to_value(self.transport_mode)?,
        );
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
        attrs.insert(
            "secondary_mixing_params".to_string(),
            serde_json::to_value(self.secondary_mixing_params)?,
        );
        if let Some(ab) = self.age_bin_config {
            attrs.insert("age_bin_config".to_string(), serde_json::to_value(ab)?);
        }
        if !self.glass_productions.is_empty() {
            attrs.insert(
                "glass_productions".to_string(),
                serde_json::to_value(&self.glass_productions)?,
            );
        }
        if let Some(eid) = self.ejecta_material_id {
            attrs.insert("ejecta_material_id".to_string(), Value::from(eid as u64));
        }
        if let Some(bid) = self.breccia_material_id {
            attrs.insert("breccia_material_id".to_string(), Value::from(bid as u64));
        }
        // Store per-face basement IDs compactly (uniform scalar if all identical, else array)
        let first_base = self.columns.first().map(|c| c.basement_id).unwrap_or(0);
        if self.columns.iter().all(|c| c.basement_id == first_base) {
            attrs.insert(
                "basement_uniform".to_string(),
                Value::from(first_base as u64),
            );
        } else {
            let bases: Vec<u64> = self.columns.iter().map(|c| c.basement_id as u64).collect();
            attrs.insert(
                "basement_per_face".to_string(),
                serde_json::to_value(bases)?,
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
        } else {
            let frags: Vec<f64> = self.columns.iter().map(|c| c.basement_fragmented).collect();
            attrs.insert(
                "basement_fragmented_per_face".to_string(),
                serde_json::to_value(frags)?,
            );
        }

        let nm = self.n_materials();
        if has_any_ages {
            let mut inner_fields = BTreeMap::new();
            inner_fields.insert("key".to_string(), RaggedDtype::U32);
            inner_fields.insert("frac".to_string(), RaggedDtype::F32);
            let mut rdata = RaggedFaceData::new_nested(
                self.n_face,
                fields,
                "age_entries".to_string(),
                inner_fields,
                attrs,
            );
            for (f, col) in self.columns.iter().enumerate() {
                if col.layers.is_empty() {
                    continue;
                }
                let n_l = col.layers.len();
                let mut outer_map = BTreeMap::new();
                let mut thicks = Vec::with_capacity(n_l);
                let mut frags = Vec::with_capacity(n_l);
                let mut mat_vecs: Vec<Vec<f32>> =
                    (0..nm).map(|_| Vec::with_capacity(n_l)).collect();
                let mut inner_offsets = Vec::with_capacity(n_l + 1);
                inner_offsets.push(0u64);
                let total_entries: usize = col.layers.iter().map(|l| l.age_bins.len()).sum();
                let mut keys = Vec::with_capacity(total_entries);
                let mut vals = Vec::with_capacity(total_entries);
                for l in &col.layers {
                    thicks.push(l.thickness);
                    frags.push(l.fragmented_fraction as f32);
                    for (mv, &frac) in mat_vecs.iter_mut().zip(l.fractions.iter()) {
                        mv.push(frac as f32);
                    }
                    for &e in l.age_bins.iter() {
                        keys.push(e.key);
                        vals.push(e.val);
                    }
                    inner_offsets.push(keys.len() as u64);
                }
                outer_map.insert("thickness".to_string(), RaggedCol::F64(thicks));
                outer_map.insert("fragmented".to_string(), RaggedCol::F32(frags));
                for (m, mat) in self.materials.iter().enumerate() {
                    outer_map.insert(
                        mat.name.clone(),
                        RaggedCol::F32(std::mem::take(&mut mat_vecs[m])),
                    );
                }
                let mut inner_map = BTreeMap::new();
                inner_map.insert("key".to_string(), RaggedCol::U32(keys));
                inner_map.insert("frac".to_string(), RaggedCol::F32(vals));
                rdata.set_face_nested(f, outer_map, inner_offsets, inner_map)?;
            }
            return Ok(rdata);
        }

        let mut rdata = RaggedFaceData::new_record(self.n_face, fields, attrs);
        for (f, col) in self.columns.iter().enumerate() {
            if col.layers.is_empty() {
                continue;
            }
            let n_l = col.layers.len();
            let mut map = BTreeMap::new();
            let mut thicks = Vec::with_capacity(n_l);
            let mut frags = Vec::with_capacity(n_l);
            let mut mat_vecs: Vec<Vec<f32>> = (0..nm).map(|_| Vec::with_capacity(n_l)).collect();
            for l in &col.layers {
                thicks.push(l.thickness);
                frags.push(l.fragmented_fraction as f32);
                for (mv, &frac) in mat_vecs.iter_mut().zip(l.fractions.iter()) {
                    mv.push(frac as f32);
                }
            }
            map.insert("thickness".to_string(), RaggedCol::F64(thicks));
            map.insert("fragmented".to_string(), RaggedCol::F32(frags));
            for (m, mat) in self.materials.iter().enumerate() {
                map.insert(
                    mat.name.clone(),
                    RaggedCol::F32(std::mem::take(&mut mat_vecs[m])),
                );
            }
            rdata.set_face_record(f, map)?;
        }
        Ok(rdata)
    }

    /// Reconstruct a [`CompositionStack`] from a saved [`RaggedFaceData`] record dataset.
    pub fn from_ragged_face_data(rdata: &RaggedFaceData) -> Result<Self> {
        let mut stack = Self::new(rdata.n_face());
        let attrs = rdata.attrs();
        if let Some(mats_val) = attrs.get("materials") {
            let mats: Vec<MaterialSpec> = serde_json::from_value(mats_val.clone())?;
            stack.materials = mats;
        }
        if let Some(tm_val) = attrs.get("transport_mode")
            && let Ok(tm) = serde_json::from_value::<TransportMode>(tm_val.clone())
        {
            stack.transport_mode = tm;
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
        if let Some(v) = attrs
            .get("secondary_mixing_factor")
            .and_then(|v| v.as_f64())
        {
            stack.secondary_mixing_factor = v.max(0.0);
        }
        if let Some(smp_val) = attrs.get("secondary_mixing_params")
            && let Ok(smp) = serde_json::from_value::<SecondaryMixingParams>(smp_val.clone())
        {
            stack.secondary_mixing_params = smp;
        }
        if let Some(ab_val) = attrs.get("age_bin_config")
            && let Ok(ab) = serde_json::from_value::<AgeBinConfig>(ab_val.clone())
        {
            stack.age_bin_config = Some(ab);
        }
        if let Some(gps_val) = attrs.get("glass_productions") {
            if let Ok(gps) = serde_json::from_value::<Vec<GlassProductionConfig>>(gps_val.clone()) {
                stack.glass_productions = gps;
            }
        } else if let Some(gp_val) = attrs.get("glass_production")
            && let Ok(gp) = serde_json::from_value::<GlassProductionConfig>(gp_val.clone())
        {
            stack.glass_productions = vec![gp];
        }
        if let Some(eid) = attrs.get("ejecta_material_id").and_then(|v| v.as_u64()) {
            let eid_u = eid as usize;
            if eid_u < stack.materials.len() {
                stack.ejecta_material_id = Some(eid_u);
            }
        }
        if let Some(bid) = attrs.get("breccia_material_id").and_then(|v| v.as_u64()) {
            let bid_u = bid as usize;
            if bid_u < stack.materials.len() {
                stack.breccia_material_id = Some(bid_u);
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
        } else if let Some(arr) = attrs
            .get("basement_fragmented_per_face")
            .and_then(|v| v.as_array())
        {
            for (col, val) in stack.columns.iter_mut().zip(arr.iter()) {
                if let Some(bf) = val.as_f64() {
                    col.basement_fragmented = bf.clamp(0.0, 1.0);
                }
            }
        }

        let csr = rdata.to_csr(None)?;
        let offsets = &csr.outer_offsets;
        let thicks = match csr.outer_cols.get("thickness") {
            Some(RaggedCol::F64(v)) => v,
            _ => {
                return Err(CratermakerError::DataCorruption(
                    "Missing f64 'thickness' column in composition ragged data".into(),
                ));
            }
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
                _ => {
                    return Err(CratermakerError::DataCorruption(format!(
                        "Missing f32 column {:?} in composition ragged data",
                        mat.name
                    )));
                }
            }
        }
        // New compact sparse nested format: inner_offsets + inner_cols["key"], inner_cols["frac"]
        let nested_ages: Option<(&[u64], &[u32], &[f32])> = match (
            csr.inner_offsets.as_deref(),
            csr.inner_cols.get("key"),
            csr.inner_cols.get("frac"),
        ) {
            (Some(ioff), Some(RaggedCol::U32(keys)), Some(RaggedCol::F32(vals))) => {
                Some((ioff, keys.as_slice(), vals.as_slice()))
            }
            _ => None,
        };
        // Legacy dense age_columns format (backwards compatibility)
        let mut legacy_age_cols: Vec<(usize, u16, &[f32])> = Vec::new();
        if nested_ages.is_none()
            && let Some(ac_val) = attrs.get("age_columns")
            && let Ok(meta) = serde_json::from_value::<Vec<(usize, u16, String)>>(ac_val.clone())
        {
            for (m, b, name) in meta {
                if let Some(RaggedCol::F32(v)) = csr.outer_cols.get(&name) {
                    legacy_age_cols.push((m, b, v.as_slice()));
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
                    let mut fsum = 0.0_f64;
                    for col in &mat_cols {
                        let v = (col[k] as f64).max(0.0);
                        fracs.push(v);
                        fsum += v;
                    }
                    let inv = if fsum > 0.0 { 1.0 / fsum } else { 0.0 };
                    if inv > 0.0 {
                        for v in &mut fracs {
                            *v = (*v * inv).clamp(0.0, 1.0);
                        }
                    }
                    let fragmented_fraction = frag_col
                        .map(|c| (c[k] as f64).clamp(0.0, 1.0))
                        .unwrap_or(0.0);
                    let scale = if inv > 0.0 { inv } else { 1.0 };
                    let age_bins: Box<[AgeEntry]> = if let Some((ioff, keys, vals)) = nested_ages {
                        let is = ioff[k] as usize;
                        let ie = ioff[k + 1] as usize;
                        if ie > is {
                            let mut entries: Vec<AgeEntry> = (is..ie)
                                .filter_map(|p| {
                                    let key = keys[p];
                                    let m = (key >> 16) as usize;
                                    let val = ((vals[p] as f64) * scale) as f32;
                                    if val > AGE_ENTRY_EPS && m < nm {
                                        Some(AgeEntry { key, val })
                                    } else {
                                        None
                                    }
                                })
                                .collect();
                            entries.sort_unstable_by_key(|en| en.key);
                            entries.into_boxed_slice()
                        } else {
                            Box::default()
                        }
                    } else if !legacy_age_cols.is_empty() {
                        let mut entries = Vec::new();
                        for &(m, b, col) in &legacy_age_cols {
                            let val = ((col[k] as f64) * scale) as f32;
                            if val > AGE_ENTRY_EPS && m < nm {
                                entries.push(AgeEntry::new(m, b, val));
                            }
                        }
                        entries.sort_unstable_by_key(|en| en.key);
                        entries.into_boxed_slice()
                    } else {
                        Box::default()
                    };
                    layers.push(Layer {
                        thickness: thicks[k],
                        fractions: fracs.into_boxed_slice(),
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
