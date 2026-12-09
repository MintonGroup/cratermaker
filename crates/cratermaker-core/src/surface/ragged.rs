//! General-purpose ragged (variable-length) per-face data attached to a Cratermaker mesh.
//!
//! Supports three tiers under one unified abstraction:
//! 1. **1-level ragged scalar lists** (`face -> [u64]` or `[f64]`): e.g. unlimited overlapping `crater_id` tags per face.
//! 2. **1-level ragged records** (`face -> [{col: val, ...}]`): e.g. CTEM-style stratigraphic layers (`thickness`, `comp`, `age`, `melt`).
//! 3. **2-level nested ragged records** (`face -> [{outer_cols..., entries: [{inner_cols...}]}]` + optional JSON registry):
//!    e.g. Lunarstrat-style stratigraphy (layers -> interned `(population_id, volume_m3)` entries + `MaterialCatalog`/`PopulationRegistry`).
//!
//! In memory, each face owns its own compact stack for O(1) localized edits without shifting other faces.
//! For analysis (`to_csr`) and Zarr v3 persistence, stacks pack into flat CSR buffers.

use crate::{CratermakerError, Result};
use rayon::prelude::*;
use rustc_hash::FxHashSet;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use xxhash_rust::xxh3::Xxh3;

/// Supported primitive element dtypes for ragged columns.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RaggedDtype {
    F64,
    F32,
    U64,
    I64,
    U32,
    I32,
    Bool,
}

impl RaggedDtype {
    pub fn as_str(self) -> &'static str {
        match self {
            RaggedDtype::F64 => "float64",
            RaggedDtype::F32 => "float32",
            RaggedDtype::U64 => "uint64",
            RaggedDtype::I64 => "int64",
            RaggedDtype::U32 => "uint32",
            RaggedDtype::I32 => "int32",
            RaggedDtype::Bool => "bool",
        }
    }

    pub fn parse(s: &str) -> Result<Self> {
        match s {
            "float64" | "f64" => Ok(RaggedDtype::F64),
            "float32" | "f32" => Ok(RaggedDtype::F32),
            "uint64" | "u64" => Ok(RaggedDtype::U64),
            "int64" | "i64" => Ok(RaggedDtype::I64),
            "uint32" | "u32" => Ok(RaggedDtype::U32),
            "int32" | "i32" => Ok(RaggedDtype::I32),
            "bool" => Ok(RaggedDtype::Bool),
            other => Err(CratermakerError::InvalidInput(format!(
                "Unsupported ragged dtype: {other}"
            ))),
        }
    }
}

impl std::str::FromStr for RaggedDtype {
    type Err = CratermakerError;
    fn from_str(s: &str) -> Result<Self> {
        Self::parse(s)
    }
}

/// Typed contiguous 1D vector used inside ragged stacks and CSR buffers.
#[derive(Clone, Debug, PartialEq)]
pub enum RaggedCol {
    F64(Vec<f64>),
    F32(Vec<f32>),
    U64(Vec<u64>),
    I64(Vec<i64>),
    U32(Vec<u32>),
    I32(Vec<i32>),
    Bool(Vec<u8>),
}

impl RaggedCol {
    pub fn new_empty(dtype: RaggedDtype) -> Self {
        match dtype {
            RaggedDtype::F64 => RaggedCol::F64(Vec::new()),
            RaggedDtype::F32 => RaggedCol::F32(Vec::new()),
            RaggedDtype::U64 => RaggedCol::U64(Vec::new()),
            RaggedDtype::I64 => RaggedCol::I64(Vec::new()),
            RaggedDtype::U32 => RaggedCol::U32(Vec::new()),
            RaggedDtype::I32 => RaggedCol::I32(Vec::new()),
            RaggedDtype::Bool => RaggedCol::Bool(Vec::new()),
        }
    }

    pub fn dtype(&self) -> RaggedDtype {
        match self {
            RaggedCol::F64(_) => RaggedDtype::F64,
            RaggedCol::F32(_) => RaggedDtype::F32,
            RaggedCol::U64(_) => RaggedDtype::U64,
            RaggedCol::I64(_) => RaggedDtype::I64,
            RaggedCol::U32(_) => RaggedDtype::U32,
            RaggedCol::I32(_) => RaggedDtype::I32,
            RaggedCol::Bool(_) => RaggedDtype::Bool,
        }
    }

    pub fn len(&self) -> usize {
        match self {
            RaggedCol::F64(v) => v.len(),
            RaggedCol::F32(v) => v.len(),
            RaggedCol::U64(v) => v.len(),
            RaggedCol::I64(v) => v.len(),
            RaggedCol::U32(v) => v.len(),
            RaggedCol::I32(v) => v.len(),
            RaggedCol::Bool(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn slice(&self, start: usize, end: usize) -> Self {
        match self {
            RaggedCol::F64(v) => RaggedCol::F64(v[start..end].to_vec()),
            RaggedCol::F32(v) => RaggedCol::F32(v[start..end].to_vec()),
            RaggedCol::U64(v) => RaggedCol::U64(v[start..end].to_vec()),
            RaggedCol::I64(v) => RaggedCol::I64(v[start..end].to_vec()),
            RaggedCol::U32(v) => RaggedCol::U32(v[start..end].to_vec()),
            RaggedCol::I32(v) => RaggedCol::I32(v[start..end].to_vec()),
            RaggedCol::Bool(v) => RaggedCol::Bool(v[start..end].to_vec()),
        }
    }

    pub fn extend_from(&mut self, other: &RaggedCol) -> Result<()> {
        match (self, other) {
            (RaggedCol::F64(a), RaggedCol::F64(b)) => a.extend_from_slice(b),
            (RaggedCol::F32(a), RaggedCol::F32(b)) => a.extend_from_slice(b),
            (RaggedCol::U64(a), RaggedCol::U64(b)) => a.extend_from_slice(b),
            (RaggedCol::I64(a), RaggedCol::I64(b)) => a.extend_from_slice(b),
            (RaggedCol::U32(a), RaggedCol::U32(b)) => a.extend_from_slice(b),
            (RaggedCol::I32(a), RaggedCol::I32(b)) => a.extend_from_slice(b),
            (RaggedCol::Bool(a), RaggedCol::Bool(b)) => a.extend_from_slice(b),
            (a, b) => {
                return Err(CratermakerError::InvalidInput(format!(
                    "RaggedCol dtype mismatch: {:?} vs {:?}",
                    a.dtype(),
                    b.dtype()
                )));
            }
        }
        Ok(())
    }

    /// Bit-exact equality (treats NaN bit patterns identically).
    pub fn bit_eq(&self, other: &Self) -> bool {
        match (self, other) {
            (RaggedCol::F64(a), RaggedCol::F64(b)) => {
                a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
            }
            (RaggedCol::F32(a), RaggedCol::F32(b)) => {
                a.len() == b.len() && a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits())
            }
            (RaggedCol::U64(a), RaggedCol::U64(b)) => a == b,
            (RaggedCol::I64(a), RaggedCol::I64(b)) => a == b,
            (RaggedCol::U32(a), RaggedCol::U32(b)) => a == b,
            (RaggedCol::I32(a), RaggedCol::I32(b)) => a == b,
            (RaggedCol::Bool(a), RaggedCol::Bool(b)) => a == b,
            _ => false,
        }
    }

    pub(crate) fn update_hash(&self, h: &mut Xxh3) {
        #[cfg(target_endian = "little")]
        match self {
            RaggedCol::F64(v) => h.update(bytemuck::cast_slice(v)),
            RaggedCol::F32(v) => h.update(bytemuck::cast_slice(v)),
            RaggedCol::U64(v) => h.update(bytemuck::cast_slice(v)),
            RaggedCol::I64(v) => h.update(bytemuck::cast_slice(v)),
            RaggedCol::U32(v) => h.update(bytemuck::cast_slice(v)),
            RaggedCol::I32(v) => h.update(bytemuck::cast_slice(v)),
            RaggedCol::Bool(v) => h.update(v),
        }
        #[cfg(not(target_endian = "little"))]
        match self {
            RaggedCol::F64(v) => v.iter().for_each(|x| h.update(&x.to_bits().to_le_bytes())),
            RaggedCol::F32(v) => v.iter().for_each(|x| h.update(&x.to_bits().to_le_bytes())),
            RaggedCol::U64(v) => v.iter().for_each(|x| h.update(&x.to_le_bytes())),
            RaggedCol::I64(v) => v.iter().for_each(|x| h.update(&x.to_le_bytes())),
            RaggedCol::U32(v) => v.iter().for_each(|x| h.update(&x.to_le_bytes())),
            RaggedCol::I32(v) => v.iter().for_each(|x| h.update(&x.to_le_bytes())),
            RaggedCol::Bool(v) => h.update(v),
        }
    }
}

/// Schema description for a `RaggedFaceData` attachment.
#[derive(Clone, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum RaggedSchema {
    /// 1-level ragged list of scalar values per face (e.g. `crater_id: [u64]`).
    Scalar { dtype: RaggedDtype },
    /// 1-level ragged list of records per face (e.g. CTEM layers).
    Record {
        fields: BTreeMap<String, RaggedDtype>,
    },
    /// 2-level nested ragged records per face (e.g. Lunarstrat layers -> populations).
    NestedRecord {
        outer_fields: BTreeMap<String, RaggedDtype>,
        inner_field_name: String,
        inner_fields: BTreeMap<String, RaggedDtype>,
    },
}

/// Flat CSR snapshot of a `RaggedFaceData` (or subset of faces), ready for Zarr persistence and FFI export.
#[derive(Clone, Debug, PartialEq)]
pub struct RaggedCsr {
    pub schema: RaggedSchema,
    pub n_face: usize,
    pub attrs: serde_json::Map<String, serde_json::Value>,
    /// Length `n_face + 1`: face `i` spans `outer_offsets[i]..outer_offsets[i+1]`.
    pub outer_offsets: Vec<u64>,
    /// For `Scalar`: single key `"values"`. For `Record`/`NestedRecord`: outer field columns.
    pub outer_cols: BTreeMap<String, RaggedCol>,
    /// For `NestedRecord` only: length `n_outer + 1`.
    pub inner_offsets: Option<Vec<u64>>,
    /// For `NestedRecord` only: inner field columns of length `n_inner`.
    pub inner_cols: BTreeMap<String, RaggedCol>,
}

/// Per-face storage for 1-level records (columns stored positionally in `RaggedStorage::Records.fields` key order).
///
/// Empty faces (`0` rows) leave `cols` empty (`capacity == 0`) with zero per-face heap allocations.
#[derive(Clone, Debug, Default)]
pub struct FaceRecordStack {
    pub cols: Vec<RaggedCol>,
}

impl FaceRecordStack {
    pub fn new(_schema: &BTreeMap<String, RaggedDtype>) -> Self {
        Self { cols: Vec::new() }
    }

    pub fn len(&self) -> usize {
        self.cols.first().map_or(0, RaggedCol::len)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn bit_eq(&self, other: &Self) -> bool {
        if self.is_empty() && other.is_empty() {
            return true;
        }
        self.cols.len() == other.cols.len()
            && self
                .cols
                .iter()
                .zip(&other.cols)
                .all(|(v, ov)| v.bit_eq(ov))
    }
}

/// Per-face storage for 2-level nested records (columns stored positionally in `outer_fields` / `inner_fields` key order).
///
/// Empty faces (`0` outer rows) leave all three `Vec`s empty (`capacity == 0`) with zero per-face heap allocations.
#[derive(Clone, Debug, Default)]
pub struct FaceNestedStack {
    pub outer_cols: Vec<RaggedCol>,
    /// Length `n_outer + 1`, local to this face (starts at 0), or empty when `n_outer == 0`.
    pub inner_offsets: Vec<u64>,
    pub inner_cols: Vec<RaggedCol>,
}

impl FaceNestedStack {
    pub fn new(
        _outer_schema: &BTreeMap<String, RaggedDtype>,
        _inner_schema: &BTreeMap<String, RaggedDtype>,
    ) -> Self {
        Self::default()
    }

    pub fn len(&self) -> usize {
        self.outer_cols.first().map_or(0, RaggedCol::len)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn bit_eq(&self, other: &Self) -> bool {
        if self.is_empty() && other.is_empty() {
            return true;
        }
        self.inner_offsets == other.inner_offsets
            && self.outer_cols.len() == other.outer_cols.len()
            && self.inner_cols.len() == other.inner_cols.len()
            && self
                .outer_cols
                .iter()
                .zip(&other.outer_cols)
                .all(|(v, ov)| v.bit_eq(ov))
            && self
                .inner_cols
                .iter()
                .zip(&other.inner_cols)
                .all(|(v, ov)| v.bit_eq(ov))
    }
}

#[derive(Clone, Debug)]
enum RaggedStorage {
    U64Lists(Vec<Vec<u64>>),
    F64Lists(Vec<Vec<f64>>),
    GenericScalar {
        dtype: RaggedDtype,
        faces: Vec<RaggedCol>,
    },
    Records {
        fields: BTreeMap<String, RaggedDtype>,
        faces: Vec<FaceRecordStack>,
    },
    Nested {
        outer_fields: BTreeMap<String, RaggedDtype>,
        inner_field_name: String,
        inner_fields: BTreeMap<String, RaggedDtype>,
        faces: Vec<FaceNestedStack>,
    },
}

/// General-purpose ragged per-face data structure attached to a Cratermaker `Surface`.
#[derive(Clone, Debug)]
pub struct RaggedFaceData {
    n_face: usize,
    attrs: serde_json::Map<String, serde_json::Value>,
    storage: RaggedStorage,
}

impl RaggedFaceData {
    /// Create an empty 1-level scalar ragged dataset (e.g. `crater_id` with `RaggedDtype::U64`).
    pub fn new_scalar(
        n_face: usize,
        dtype: RaggedDtype,
        attrs: serde_json::Map<String, serde_json::Value>,
    ) -> Self {
        let storage = match dtype {
            RaggedDtype::U64 => RaggedStorage::U64Lists(vec![Vec::new(); n_face]),
            RaggedDtype::F64 => RaggedStorage::F64Lists(vec![Vec::new(); n_face]),
            other => RaggedStorage::GenericScalar {
                dtype: other,
                faces: (0..n_face).map(|_| RaggedCol::new_empty(other)).collect(),
            },
        };
        Self {
            n_face,
            attrs,
            storage,
        }
    }

    /// Create an empty 1-level record ragged dataset (e.g. CTEM layers).
    pub fn new_record(
        n_face: usize,
        fields: BTreeMap<String, RaggedDtype>,
        attrs: serde_json::Map<String, serde_json::Value>,
    ) -> Self {
        let faces = (0..n_face).map(|_| FaceRecordStack::new(&fields)).collect();
        Self {
            n_face,
            attrs,
            storage: RaggedStorage::Records { fields, faces },
        }
    }

    /// Create an empty 2-level nested ragged dataset (e.g. Lunarstrat stratigraphy).
    pub fn new_nested(
        n_face: usize,
        outer_fields: BTreeMap<String, RaggedDtype>,
        inner_field_name: String,
        inner_fields: BTreeMap<String, RaggedDtype>,
        attrs: serde_json::Map<String, serde_json::Value>,
    ) -> Self {
        let faces = (0..n_face)
            .map(|_| FaceNestedStack::new(&outer_fields, &inner_fields))
            .collect();
        Self {
            n_face,
            attrs,
            storage: RaggedStorage::Nested {
                outer_fields,
                inner_field_name,
                inner_fields,
                faces,
            },
        }
    }

    pub fn n_face(&self) -> usize {
        self.n_face
    }

    pub fn attrs(&self) -> &serde_json::Map<String, serde_json::Value> {
        &self.attrs
    }

    pub fn attrs_mut(&mut self) -> &mut serde_json::Map<String, serde_json::Value> {
        &mut self.attrs
    }

    pub fn schema(&self) -> RaggedSchema {
        match &self.storage {
            RaggedStorage::U64Lists(_) => RaggedSchema::Scalar {
                dtype: RaggedDtype::U64,
            },
            RaggedStorage::F64Lists(_) => RaggedSchema::Scalar {
                dtype: RaggedDtype::F64,
            },
            RaggedStorage::GenericScalar { dtype, .. } => RaggedSchema::Scalar { dtype: *dtype },
            RaggedStorage::Records { fields, .. } => RaggedSchema::Record {
                fields: fields.clone(),
            },
            RaggedStorage::Nested {
                outer_fields,
                inner_field_name,
                inner_fields,
                ..
            } => RaggedSchema::NestedRecord {
                outer_fields: outer_fields.clone(),
                inner_field_name: inner_field_name.clone(),
                inner_fields: inner_fields.clone(),
            },
        }
    }

    /// Number of outer items (e.g. tags or layers) on each face.
    pub fn face_lengths(&self) -> Vec<u64> {
        match &self.storage {
            RaggedStorage::U64Lists(v) => v.iter().map(|s| s.len() as u64).collect(),
            RaggedStorage::F64Lists(v) => v.iter().map(|s| s.len() as u64).collect(),
            RaggedStorage::GenericScalar { faces, .. } => {
                faces.iter().map(|s| s.len() as u64).collect()
            }
            RaggedStorage::Records { faces, .. } => faces.iter().map(|s| s.len() as u64).collect(),
            RaggedStorage::Nested { faces, .. } => faces.iter().map(|s| s.len() as u64).collect(),
        }
    }

    pub fn total_outer_len(&self) -> usize {
        match &self.storage {
            RaggedStorage::U64Lists(v) => v.iter().map(Vec::len).sum(),
            RaggedStorage::F64Lists(v) => v.iter().map(Vec::len).sum(),
            RaggedStorage::GenericScalar { faces, .. } => faces.iter().map(RaggedCol::len).sum(),
            RaggedStorage::Records { faces, .. } => faces.iter().map(FaceRecordStack::len).sum(),
            RaggedStorage::Nested { faces, .. } => faces.iter().map(FaceNestedStack::len).sum(),
        }
    }

    /// Clear all faces to empty stacks.
    pub fn clear(&mut self) {
        match &mut self.storage {
            RaggedStorage::U64Lists(v) => v.iter_mut().for_each(Vec::clear),
            RaggedStorage::F64Lists(v) => v.iter_mut().for_each(Vec::clear),
            RaggedStorage::GenericScalar { dtype, faces } => {
                for f in faces.iter_mut() {
                    *f = RaggedCol::new_empty(*dtype);
                }
            }
            RaggedStorage::Records { fields, faces } => {
                for f in faces.iter_mut() {
                    *f = FaceRecordStack::new(fields);
                }
            }
            RaggedStorage::Nested {
                outer_fields,
                inner_fields,
                faces,
                ..
            } => {
                for f in faces.iter_mut() {
                    *f = FaceNestedStack::new(outer_fields, inner_fields);
                }
            }
        }
    }

    // ---- Specialized fast U64 tag operations (crater_id & general integer ID tags) ----

    /// Borrow the underlying per-face `u64` tag stacks directly when `self` is `Scalar(U64)`.
    pub fn u64_lists(&self) -> Result<&[Vec<u64>]> {
        match &self.storage {
            RaggedStorage::U64Lists(v) => Ok(v.as_slice()),
            _ => Err(CratermakerError::InvalidInput(
                "u64_lists is only valid on Scalar(U64) RaggedFaceData".to_string(),
            )),
        }
    }

    /// Remove all occurrences of `remove_ids` across multiple per-crater face index slices in one pass.
    pub fn remove_u64_face_lists(
        &mut self,
        remove_ids: &[u64],
        face_lists: &[&[usize]],
    ) -> Result<()> {
        let lists = match &mut self.storage {
            RaggedStorage::U64Lists(v) => v,
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "remove_u64_face_lists is only valid on Scalar(U64) RaggedFaceData".to_string(),
                ));
            }
        };
        if remove_ids.is_empty() || face_lists.is_empty() {
            return Ok(());
        }
        let rem_set: Option<FxHashSet<u64>> = if remove_ids.len() > 8 {
            Some(remove_ids.iter().copied().collect())
        } else {
            None
        };
        let should_remove = |id: u64| -> bool {
            match &rem_set {
                Some(s) => s.contains(&id),
                None => remove_ids.contains(&id),
            }
        };
        for faces in face_lists {
            for &f in *faces {
                if f >= self.n_face {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "face index {f} out of range [0, {})",
                        self.n_face
                    )));
                }
                if !lists[f].is_empty() {
                    lists[f].retain(|&id| !should_remove(id));
                }
            }
        }
        Ok(())
    }

    /// Append `tag` to each face in `face_indices` (skipping duplicates if already present on a face).
    pub fn push_u64(&mut self, face_indices: &[usize], tag: u64) -> Result<()> {
        let lists = match &mut self.storage {
            RaggedStorage::U64Lists(v) => v,
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "push_u64 is only valid on Scalar(U64) RaggedFaceData".to_string(),
                ));
            }
        };
        if tag == 0 {
            return Ok(());
        }
        for &f in face_indices {
            if f >= self.n_face {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "face index {f} out of range [0, {})",
                    self.n_face
                )));
            }
            let stack = &mut lists[f];
            if !stack.contains(&tag) {
                stack.push(tag);
            }
        }
        Ok(())
    }

    /// Remove all occurrences of `remove_ids` from `face_indices` (or all faces if `None`).
    pub fn remove_u64(&mut self, remove_ids: &[u64], face_indices: Option<&[usize]>) -> Result<()> {
        let lists = match &mut self.storage {
            RaggedStorage::U64Lists(v) => v,
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "remove_u64 is only valid on Scalar(U64) RaggedFaceData".to_string(),
                ));
            }
        };
        if remove_ids.is_empty() {
            return Ok(());
        }
        let rem_set: Option<FxHashSet<u64>> = if remove_ids.len() > 8 {
            Some(remove_ids.iter().copied().collect())
        } else {
            None
        };
        let should_remove = |id: u64| -> bool {
            match &rem_set {
                Some(s) => s.contains(&id),
                None => remove_ids.contains(&id),
            }
        };

        if let Some(faces) = face_indices {
            for &f in faces {
                if f >= self.n_face {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "face index {f} out of range [0, {})",
                        self.n_face
                    )));
                }
                lists[f].retain(|&id| !should_remove(id));
            }
        } else {
            for stack in lists.iter_mut() {
                if !stack.is_empty() {
                    stack.retain(|&id| !should_remove(id));
                }
            }
        }
        Ok(())
    }

    /// Return sorted unique non-zero `u64` values present across `face_indices` (or all faces if `None`).
    pub fn unique_u64(&self, face_indices: Option<&[usize]>) -> Result<Vec<u64>> {
        let lists = match &self.storage {
            RaggedStorage::U64Lists(v) => v,
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "unique_u64 is only valid on Scalar(U64) RaggedFaceData".to_string(),
                ));
            }
        };
        let mut seen: FxHashSet<u64> = FxHashSet::default();
        if let Some(faces) = face_indices {
            for &f in faces {
                if f >= self.n_face {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "face index {f} out of range [0, {})",
                        self.n_face
                    )));
                }
                for &id in &lists[f] {
                    if id != 0 {
                        seen.insert(id);
                    }
                }
            }
        } else {
            for stack in lists {
                for &id in stack {
                    if id != 0 {
                        seen.insert(id);
                    }
                }
            }
        }
        let mut out: Vec<u64> = seen.into_iter().collect();
        out.sort_unstable();
        Ok(out)
    }

    /// Return true if `tag` is present in the `u64` tag list on `face_idx` (`false` if absent, out of bounds, or non-`U64`).
    #[inline]
    pub fn face_has_u64(&self, face_idx: usize, tag: u64) -> bool {
        if tag == 0 || face_idx >= self.n_face {
            return false;
        }
        match &self.storage {
            RaggedStorage::U64Lists(v) => v[face_idx].contains(&tag),
            _ => false,
        }
    }

    /// Return true if `tag` appears on any face in `face_indices` (or any face if `None`).
    pub fn contains_u64(&self, tag: u64, face_indices: Option<&[usize]>) -> Result<bool> {
        let lists = match &self.storage {
            RaggedStorage::U64Lists(v) => v,
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "contains_u64 is only valid on Scalar(U64) RaggedFaceData".to_string(),
                ));
            }
        };
        if let Some(faces) = face_indices {
            for &f in faces {
                if f >= self.n_face {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "face index {f} out of range [0, {})",
                        self.n_face
                    )));
                }
                if lists[f].contains(&tag) {
                    return Ok(true);
                }
            }
            Ok(false)
        } else {
            Ok(lists.iter().any(|s| s.contains(&tag)))
        }
    }

    /// Construct a `Scalar(U64)` `RaggedFaceData` from a legacy dense 2D `(n_face, n_layer)` array (skipping 0s).
    pub fn from_dense_u64(
        n_face: usize,
        n_layer: usize,
        dense: &[u64],
        attrs: serde_json::Map<String, serde_json::Value>,
    ) -> Result<Self> {
        if dense.len() != n_face * n_layer {
            return Err(CratermakerError::DimensionMismatch(format!(
                "Dense u64 length {} != n_face ({}) * n_layer ({})",
                dense.len(),
                n_face,
                n_layer
            )));
        }
        let mut lists = Vec::with_capacity(n_face);
        for f in 0..n_face {
            let row = &dense[f * n_layer..(f + 1) * n_layer];
            let mut stack = Vec::new();
            for &v in row {
                if v != 0 && !stack.contains(&v) {
                    stack.push(v);
                }
            }
            lists.push(stack);
        }
        Ok(Self {
            n_face,
            attrs,
            storage: RaggedStorage::U64Lists(lists),
        })
    }

    // ---- General per-face set/get for Records and NestedRecords ----

    pub fn set_face_record(
        &mut self,
        face_idx: usize,
        mut cols: BTreeMap<String, RaggedCol>,
    ) -> Result<()> {
        if face_idx >= self.n_face {
            return Err(CratermakerError::IndexOutOfBounds(format!(
                "face_idx {face_idx} out of range [0, {})",
                self.n_face
            )));
        }
        let (fields, faces) = match &mut self.storage {
            RaggedStorage::Records { fields, faces } => (fields, faces),
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "set_face_record requires Record schema".to_string(),
                ));
            }
        };
        let mut expected_len: Option<usize> = None;
        for (k, &dt) in fields.iter() {
            let col = cols.get(k).ok_or_else(|| {
                CratermakerError::NotFound(format!("Missing required record field '{k}'"))
            })?;
            if col.dtype() != dt {
                return Err(CratermakerError::InvalidInput(format!(
                    "Field '{k}' dtype mismatch: expected {:?}, got {:?}",
                    dt,
                    col.dtype()
                )));
            }
            if let Some(el) = expected_len {
                if col.len() != el {
                    return Err(CratermakerError::DimensionMismatch(format!(
                        "Field '{k}' length {} != expected {}",
                        col.len(),
                        el
                    )));
                }
            } else {
                expected_len = Some(col.len());
            }
        }
        if expected_len.unwrap_or(0) == 0 {
            faces[face_idx] = FaceRecordStack::default();
        } else {
            let vec_cols: Vec<RaggedCol> = fields
                .keys()
                .map(|k| cols.remove(k).expect("validated above"))
                .collect();
            faces[face_idx] = FaceRecordStack { cols: vec_cols };
        }
        Ok(())
    }

    pub fn set_face_nested(
        &mut self,
        face_idx: usize,
        mut outer_cols: BTreeMap<String, RaggedCol>,
        inner_offsets: Vec<u64>,
        mut inner_cols: BTreeMap<String, RaggedCol>,
    ) -> Result<()> {
        if face_idx >= self.n_face {
            return Err(CratermakerError::IndexOutOfBounds(format!(
                "face_idx {face_idx} out of range [0, {})",
                self.n_face
            )));
        }
        let (outer_fields, inner_fields, faces) = match &mut self.storage {
            RaggedStorage::Nested {
                outer_fields,
                inner_fields,
                faces,
                ..
            } => (outer_fields, inner_fields, faces),
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "set_face_nested requires NestedRecord schema".to_string(),
                ));
            }
        };
        let mut n_outer: Option<usize> = None;
        for (k, &dt) in outer_fields.iter() {
            let col = outer_cols
                .get(k)
                .ok_or_else(|| CratermakerError::NotFound(format!("Missing outer field '{k}'")))?;
            if col.dtype() != dt {
                return Err(CratermakerError::InvalidInput(format!(
                    "Outer field '{k}' dtype mismatch"
                )));
            }
            if let Some(el) = n_outer {
                if col.len() != el {
                    return Err(CratermakerError::DimensionMismatch(format!(
                        "Outer field '{k}' length mismatch"
                    )));
                }
            } else {
                n_outer = Some(col.len());
            }
        }
        let n_outer = n_outer.unwrap_or(0);
        if inner_offsets.len() != n_outer + 1 || inner_offsets[0] != 0 {
            return Err(CratermakerError::InvalidInput(format!(
                "inner_offsets must have length {} and start at 0",
                n_outer + 1
            )));
        }
        let n_inner = *inner_offsets.last().unwrap() as usize;
        for (k, &dt) in inner_fields.iter() {
            let col = inner_cols
                .get(k)
                .ok_or_else(|| CratermakerError::NotFound(format!("Missing inner field '{k}'")))?;
            if col.dtype() != dt || col.len() != n_inner {
                return Err(CratermakerError::InvalidInput(format!(
                    "Inner field '{k}' dtype or length mismatch"
                )));
            }
        }
        if n_outer == 0 {
            faces[face_idx] = FaceNestedStack::default();
        } else {
            let o_vec: Vec<RaggedCol> = outer_fields
                .keys()
                .map(|k| outer_cols.remove(k).expect("validated above"))
                .collect();
            let i_vec: Vec<RaggedCol> = inner_fields
                .keys()
                .map(|k| inner_cols.remove(k).expect("validated above"))
                .collect();
            faces[face_idx] = FaceNestedStack {
                outer_cols: o_vec,
                inner_offsets,
                inner_cols: i_vec,
            };
        }
        Ok(())
    }

    // ---- CSR Packing / Unpacking / Diffing ----

    /// Pack all faces (or a `face_indices` subset) into a flat `RaggedCsr`.
    pub fn to_csr(&self, face_indices: Option<&[usize]>) -> Result<RaggedCsr> {
        let indices: Vec<usize> = match face_indices {
            Some(fi) => {
                for &f in fi {
                    if f >= self.n_face {
                        return Err(CratermakerError::IndexOutOfBounds(format!(
                            "face index {f} out of range [0, {})",
                            self.n_face
                        )));
                    }
                }
                fi.to_vec()
            }
            None => (0..self.n_face).collect(),
        };
        let n_out = indices.len();
        let mut outer_offsets = Vec::with_capacity(n_out + 1);
        outer_offsets.push(0u64);

        match &self.storage {
            RaggedStorage::U64Lists(lists) => {
                let total: usize = indices.iter().map(|&i| lists[i].len()).sum();
                let mut vals = Vec::with_capacity(total);
                for &i in &indices {
                    vals.extend_from_slice(&lists[i]);
                    outer_offsets.push(vals.len() as u64);
                }
                let mut outer_cols = BTreeMap::new();
                outer_cols.insert("values".to_string(), RaggedCol::U64(vals));
                Ok(RaggedCsr {
                    schema: self.schema(),
                    n_face: n_out,
                    attrs: self.attrs.clone(),
                    outer_offsets,
                    outer_cols,
                    inner_offsets: None,
                    inner_cols: BTreeMap::new(),
                })
            }
            RaggedStorage::F64Lists(lists) => {
                let total: usize = indices.iter().map(|&i| lists[i].len()).sum();
                let mut vals = Vec::with_capacity(total);
                for &i in &indices {
                    vals.extend_from_slice(&lists[i]);
                    outer_offsets.push(vals.len() as u64);
                }
                let mut outer_cols = BTreeMap::new();
                outer_cols.insert("values".to_string(), RaggedCol::F64(vals));
                Ok(RaggedCsr {
                    schema: self.schema(),
                    n_face: n_out,
                    attrs: self.attrs.clone(),
                    outer_offsets,
                    outer_cols,
                    inner_offsets: None,
                    inner_cols: BTreeMap::new(),
                })
            }
            RaggedStorage::GenericScalar { dtype, faces } => {
                let mut vals = RaggedCol::new_empty(*dtype);
                for &i in &indices {
                    vals.extend_from(&faces[i])?;
                    outer_offsets.push(vals.len() as u64);
                }
                let mut outer_cols = BTreeMap::new();
                outer_cols.insert("values".to_string(), vals);
                Ok(RaggedCsr {
                    schema: self.schema(),
                    n_face: n_out,
                    attrs: self.attrs.clone(),
                    outer_offsets,
                    outer_cols,
                    inner_offsets: None,
                    inner_cols: BTreeMap::new(),
                })
            }
            RaggedStorage::Records { fields, faces } => {
                let mut dst_cols: Vec<RaggedCol> = fields
                    .values()
                    .map(|&dt| RaggedCol::new_empty(dt))
                    .collect();
                let mut acc = 0u64;
                for &i in &indices {
                    let f = &faces[i];
                    let flen = f.len();
                    if flen > 0 {
                        for (dst, src) in dst_cols.iter_mut().zip(&f.cols) {
                            dst.extend_from(src)?;
                        }
                        acc += flen as u64;
                    }
                    outer_offsets.push(acc);
                }
                let outer_cols: BTreeMap<String, RaggedCol> =
                    fields.keys().cloned().zip(dst_cols).collect();
                Ok(RaggedCsr {
                    schema: self.schema(),
                    n_face: n_out,
                    attrs: self.attrs.clone(),
                    outer_offsets,
                    outer_cols,
                    inner_offsets: None,
                    inner_cols: BTreeMap::new(),
                })
            }
            RaggedStorage::Nested {
                outer_fields,
                inner_fields,
                faces,
                ..
            } => {
                let mut dst_outer: Vec<RaggedCol> = outer_fields
                    .values()
                    .map(|&dt| RaggedCol::new_empty(dt))
                    .collect();
                let mut dst_inner: Vec<RaggedCol> = inner_fields
                    .values()
                    .map(|&dt| RaggedCol::new_empty(dt))
                    .collect();
                let mut inner_offsets = vec![0u64];
                let mut outer_acc = 0u64;
                let mut inner_acc = 0u64;

                for &i in &indices {
                    let f = &faces[i];
                    let flen = f.len();
                    if flen > 0 {
                        for (dst, src) in dst_outer.iter_mut().zip(&f.outer_cols) {
                            dst.extend_from(src)?;
                        }
                        for (dst, src) in dst_inner.iter_mut().zip(&f.inner_cols) {
                            dst.extend_from(src)?;
                        }
                        for &off in &f.inner_offsets[1..] {
                            inner_offsets.push(inner_acc + off);
                        }
                        inner_acc += *f.inner_offsets.last().unwrap_or(&0);
                        outer_acc += flen as u64;
                    }
                    outer_offsets.push(outer_acc);
                }

                let outer_cols: BTreeMap<String, RaggedCol> =
                    outer_fields.keys().cloned().zip(dst_outer).collect();
                let inner_cols: BTreeMap<String, RaggedCol> =
                    inner_fields.keys().cloned().zip(dst_inner).collect();

                Ok(RaggedCsr {
                    schema: self.schema(),
                    n_face: n_out,
                    attrs: self.attrs.clone(),
                    outer_offsets,
                    outer_cols,
                    inner_offsets: Some(inner_offsets),
                    inner_cols,
                })
            }
        }
    }

    /// Reconstruct a `RaggedFaceData` from a flat `RaggedCsr`.
    pub fn from_csr(csr: &RaggedCsr) -> Result<Self> {
        let n_face = csr.n_face;
        if csr.outer_offsets.len() != n_face + 1 {
            return Err(CratermakerError::DimensionMismatch(format!(
                "outer_offsets length {} != n_face + 1 ({})",
                csr.outer_offsets.len(),
                n_face + 1
            )));
        }
        match &csr.schema {
            RaggedSchema::Scalar { dtype } => {
                let vals = csr.outer_cols.get("values").ok_or_else(|| {
                    CratermakerError::DataCorruption("Missing 'values' column in Scalar CSR".into())
                })?;
                let mut data = Self::new_scalar(n_face, *dtype, csr.attrs.clone());
                match (&mut data.storage, vals) {
                    (RaggedStorage::U64Lists(lists), RaggedCol::U64(v)) => {
                        for (f, list) in lists.iter_mut().enumerate().take(n_face) {
                            let s = csr.outer_offsets[f] as usize;
                            let e = csr.outer_offsets[f + 1] as usize;
                            *list = v[s..e].to_vec();
                        }
                    }
                    (RaggedStorage::F64Lists(lists), RaggedCol::F64(v)) => {
                        for (f, list) in lists.iter_mut().enumerate().take(n_face) {
                            let s = csr.outer_offsets[f] as usize;
                            let e = csr.outer_offsets[f + 1] as usize;
                            *list = v[s..e].to_vec();
                        }
                    }
                    (RaggedStorage::GenericScalar { faces, .. }, col) => {
                        for (f, face_col) in faces.iter_mut().enumerate().take(n_face) {
                            let s = csr.outer_offsets[f] as usize;
                            let e = csr.outer_offsets[f + 1] as usize;
                            *face_col = col.slice(s, e);
                        }
                    }
                    _ => {
                        return Err(CratermakerError::DataCorruption(
                            "Scalar CSR dtype mismatch".into(),
                        ));
                    }
                }
                Ok(data)
            }
            RaggedSchema::Record { fields } => {
                let mut src_cols: Vec<&RaggedCol> = Vec::with_capacity(fields.len());
                for k in fields.keys() {
                    let c = csr.outer_cols.get(k).ok_or_else(|| {
                        CratermakerError::DataCorruption(format!(
                            "Missing field '{k}' in Record CSR"
                        ))
                    })?;
                    src_cols.push(c);
                }
                let mut faces = Vec::with_capacity(n_face);
                for f in 0..n_face {
                    let s = csr.outer_offsets[f] as usize;
                    let e = csr.outer_offsets[f + 1] as usize;
                    if e <= s {
                        faces.push(FaceRecordStack::default());
                    } else {
                        let cols: Vec<RaggedCol> = src_cols.iter().map(|c| c.slice(s, e)).collect();
                        faces.push(FaceRecordStack { cols });
                    }
                }
                Ok(Self {
                    n_face,
                    attrs: csr.attrs.clone(),
                    storage: RaggedStorage::Records {
                        fields: fields.clone(),
                        faces,
                    },
                })
            }
            RaggedSchema::NestedRecord {
                outer_fields,
                inner_field_name,
                inner_fields,
            } => {
                let g_inner_off = csr.inner_offsets.as_ref().ok_or_else(|| {
                    CratermakerError::DataCorruption(
                        "Missing inner_offsets in NestedRecord CSR".into(),
                    )
                })?;
                let mut src_outer: Vec<&RaggedCol> = Vec::with_capacity(outer_fields.len());
                for k in outer_fields.keys() {
                    let c = csr.outer_cols.get(k).ok_or_else(|| {
                        CratermakerError::DataCorruption(format!("Missing outer field '{k}'"))
                    })?;
                    src_outer.push(c);
                }
                let mut src_inner: Vec<&RaggedCol> = Vec::with_capacity(inner_fields.len());
                for k in inner_fields.keys() {
                    let c = csr.inner_cols.get(k).ok_or_else(|| {
                        CratermakerError::DataCorruption(format!("Missing inner field '{k}'"))
                    })?;
                    src_inner.push(c);
                }
                let mut faces = Vec::with_capacity(n_face);
                for f in 0..n_face {
                    let os = csr.outer_offsets[f] as usize;
                    let oe = csr.outer_offsets[f + 1] as usize;
                    if oe <= os {
                        faces.push(FaceNestedStack::default());
                    } else {
                        let ocols: Vec<RaggedCol> =
                            src_outer.iter().map(|c| c.slice(os, oe)).collect();
                        let is_base = g_inner_off[os];
                        let ie_base = g_inner_off[oe];
                        let local_ioff: Vec<u64> =
                            g_inner_off[os..=oe].iter().map(|&x| x - is_base).collect();
                        let icols: Vec<RaggedCol> = src_inner
                            .iter()
                            .map(|c| c.slice(is_base as usize, ie_base as usize))
                            .collect();
                        faces.push(FaceNestedStack {
                            outer_cols: ocols,
                            inner_offsets: local_ioff,
                            inner_cols: icols,
                        });
                    }
                }
                Ok(Self {
                    n_face,
                    attrs: csr.attrs.clone(),
                    storage: RaggedStorage::Nested {
                        outer_fields: outer_fields.clone(),
                        inner_field_name: inner_field_name.clone(),
                        inner_fields: inner_fields.clone(),
                        faces,
                    },
                })
            }
        }
    }

    /// Return sorted list of face indices whose stacks differ bit-for-bit from `other`.
    pub fn diff_faces(&self, other: &Self) -> Result<Vec<u32>> {
        if self.n_face != other.n_face || self.schema() != other.schema() {
            return Err(CratermakerError::InvalidInput(
                "Cannot diff RaggedFaceData with different n_face or schema".to_string(),
            ));
        }
        let mut changed = Vec::new();
        match (&self.storage, &other.storage) {
            (RaggedStorage::U64Lists(a), RaggedStorage::U64Lists(b)) => {
                for i in 0..self.n_face {
                    if a[i] != b[i] {
                        changed.push(i as u32);
                    }
                }
            }
            (RaggedStorage::F64Lists(a), RaggedStorage::F64Lists(b)) => {
                for i in 0..self.n_face {
                    if a[i].len() != b[i].len()
                        || a[i]
                            .iter()
                            .zip(&b[i])
                            .any(|(x, y)| x.to_bits() != y.to_bits())
                    {
                        changed.push(i as u32);
                    }
                }
            }
            (
                RaggedStorage::GenericScalar { faces: a, .. },
                RaggedStorage::GenericScalar { faces: b, .. },
            ) => {
                for i in 0..self.n_face {
                    if !a[i].bit_eq(&b[i]) {
                        changed.push(i as u32);
                    }
                }
            }
            (RaggedStorage::Records { faces: a, .. }, RaggedStorage::Records { faces: b, .. }) => {
                for i in 0..self.n_face {
                    if !a[i].bit_eq(&b[i]) {
                        changed.push(i as u32);
                    }
                }
            }
            (RaggedStorage::Nested { faces: a, .. }, RaggedStorage::Nested { faces: b, .. }) => {
                for i in 0..self.n_face {
                    if !a[i].bit_eq(&b[i]) {
                        changed.push(i as u32);
                    }
                }
            }
            _ => {
                return Err(CratermakerError::DataCorruption(
                    "Storage variant mismatch during diff_faces".to_string(),
                ));
            }
        }
        Ok(changed)
    }

    /// Compute compact 128-bit per-face content hashes (`0` for empty faces, non-zero `xxh3_128` for populated faces).
    pub fn face_hashes(&self) -> Vec<u128> {
        let finalize = |h: Xxh3| -> u128 {
            let d = h.digest128();
            if d == 0 { 1 } else { d }
        };
        let hash_one = |i: usize| -> u128 {
            match &self.storage {
                RaggedStorage::U64Lists(lists) => {
                    let s = &lists[i];
                    if s.is_empty() {
                        return 0;
                    }
                    let mut h = Xxh3::new();
                    h.update(&(s.len() as u64).to_le_bytes());
                    #[cfg(target_endian = "little")]
                    h.update(bytemuck::cast_slice(s));
                    #[cfg(not(target_endian = "little"))]
                    s.iter().for_each(|x| h.update(&x.to_le_bytes()));
                    finalize(h)
                }
                RaggedStorage::F64Lists(lists) => {
                    let s = &lists[i];
                    if s.is_empty() {
                        return 0;
                    }
                    let mut h = Xxh3::new();
                    h.update(&(s.len() as u64).to_le_bytes());
                    #[cfg(target_endian = "little")]
                    h.update(bytemuck::cast_slice(s));
                    #[cfg(not(target_endian = "little"))]
                    s.iter().for_each(|x| h.update(&x.to_bits().to_le_bytes()));
                    finalize(h)
                }
                RaggedStorage::GenericScalar { faces, .. } => {
                    let col = &faces[i];
                    if col.is_empty() {
                        return 0;
                    }
                    let mut h = Xxh3::new();
                    h.update(&(col.len() as u64).to_le_bytes());
                    col.update_hash(&mut h);
                    finalize(h)
                }
                RaggedStorage::Records { faces, .. } => {
                    let f = &faces[i];
                    let flen = f.len();
                    if flen == 0 {
                        return 0;
                    }
                    let mut h = Xxh3::new();
                    h.update(&(flen as u64).to_le_bytes());
                    for col in &f.cols {
                        col.update_hash(&mut h);
                    }
                    finalize(h)
                }
                RaggedStorage::Nested { faces, .. } => {
                    let f = &faces[i];
                    let flen = f.len();
                    if flen == 0 {
                        return 0;
                    }
                    let mut h = Xxh3::new();
                    h.update(&(flen as u64).to_le_bytes());
                    for col in &f.outer_cols {
                        col.update_hash(&mut h);
                    }
                    #[cfg(target_endian = "little")]
                    h.update(bytemuck::cast_slice(&f.inner_offsets));
                    #[cfg(not(target_endian = "little"))]
                    f.inner_offsets
                        .iter()
                        .for_each(|x| h.update(&x.to_le_bytes()));
                    for col in &f.inner_cols {
                        col.update_hash(&mut h);
                    }
                    finalize(h)
                }
            }
        };

        if self.n_face >= 2048 {
            (0..self.n_face).into_par_iter().map(hash_one).collect()
        } else {
            (0..self.n_face).map(hash_one).collect()
        }
    }

    /// Apply a sparse per-face update `(face_ids, sub_csr)` in place.
    pub fn apply_patch(&mut self, face_ids: &[u32], patch_csr: &RaggedCsr) -> Result<()> {
        if face_ids.len() != patch_csr.n_face {
            return Err(CratermakerError::DimensionMismatch(
                "Patch face_ids length != patch_csr.n_face".to_string(),
            ));
        }
        let patch_data = Self::from_csr(patch_csr)?;
        match (&mut self.storage, patch_data.storage) {
            (RaggedStorage::U64Lists(dst), RaggedStorage::U64Lists(src)) => {
                for (&fid, stack) in face_ids.iter().zip(src) {
                    dst[fid as usize] = stack;
                }
            }
            (RaggedStorage::F64Lists(dst), RaggedStorage::F64Lists(src)) => {
                for (&fid, stack) in face_ids.iter().zip(src) {
                    dst[fid as usize] = stack;
                }
            }
            (
                RaggedStorage::GenericScalar { faces: dst, .. },
                RaggedStorage::GenericScalar { faces: src, .. },
            ) => {
                for (&fid, stack) in face_ids.iter().zip(src) {
                    dst[fid as usize] = stack;
                }
            }
            (
                RaggedStorage::Records { faces: dst, .. },
                RaggedStorage::Records { faces: src, .. },
            ) => {
                for (&fid, stack) in face_ids.iter().zip(src) {
                    dst[fid as usize] = stack;
                }
            }
            (
                RaggedStorage::Nested { faces: dst, .. },
                RaggedStorage::Nested { faces: src, .. },
            ) => {
                for (&fid, stack) in face_ids.iter().zip(src) {
                    dst[fid as usize] = stack;
                }
            }
            _ => {
                return Err(CratermakerError::InvalidInput(
                    "Schema mismatch when applying ragged patch".to_string(),
                ));
            }
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_u64_tags_unlimited_layers_and_patch() {
        let mut r = RaggedFaceData::new_scalar(10, RaggedDtype::U64, serde_json::Map::new());
        // Push 20 overlapping craters onto face 3 (exceeding legacy 8-layer limit!)
        for cid in 1..=20u64 {
            r.push_u64(&[3, 4], cid).unwrap();
        }
        assert_eq!(r.face_lengths()[3], 20);
        assert!(r.contains_u64(15, Some(&[3])).unwrap());
        assert_eq!(r.unique_u64(Some(&[3])).unwrap().len(), 20);

        let before = r.clone();
        r.remove_u64(&[5, 10, 15], Some(&[3])).unwrap();
        assert_eq!(r.face_lengths()[3], 17);
        assert!(!r.contains_u64(15, Some(&[3])).unwrap());
        assert!(r.contains_u64(15, Some(&[4])).unwrap());

        // Sparse diff only touches face 3
        let diff = r.diff_faces(&before).unwrap();
        assert_eq!(diff, vec![3u32]);

        let patch_idx: Vec<usize> = diff.iter().map(|&x| x as usize).collect();
        let patch = r.to_csr(Some(&patch_idx)).unwrap();
        let mut patched = before.clone();
        patched.apply_patch(&diff, &patch).unwrap();
        assert!(patched.diff_faces(&r).unwrap().is_empty());
    }

    #[test]
    fn test_nested_lunarstrat_style_csr_roundtrip() {
        let mut outer = BTreeMap::new();
        outer.insert("thickness_m".to_string(), RaggedDtype::F64);
        let mut inner = BTreeMap::new();
        inner.insert("population_id".to_string(), RaggedDtype::U32);
        inner.insert("volume_m3".to_string(), RaggedDtype::F64);

        let mut strat = RaggedFaceData::new_nested(
            4,
            outer,
            "populations".to_string(),
            inner,
            serde_json::Map::new(),
        );

        // Face 1: 2 layers, layer 0 has 2 populations, layer 1 has 1 population
        let mut ocols = BTreeMap::new();
        ocols.insert("thickness_m".to_string(), RaggedCol::F64(vec![0.5, 2.0]));
        let mut icols = BTreeMap::new();
        icols.insert(
            "population_id".to_string(),
            RaggedCol::U32(vec![10, 11, 10]),
        );
        icols.insert("volume_m3".to_string(), RaggedCol::F64(vec![1.2, 0.8, 8.0]));
        strat
            .set_face_nested(1, ocols, vec![0, 2, 3], icols)
            .unwrap();

        let csr = strat.to_csr(None).unwrap();
        assert_eq!(csr.outer_offsets, vec![0, 0, 2, 2, 2]);
        assert_eq!(csr.inner_offsets.as_ref().unwrap(), &vec![0, 2, 3]);

        let restored = RaggedFaceData::from_csr(&csr).unwrap();
        assert!(restored.diff_faces(&strat).unwrap().is_empty());
    }
}
