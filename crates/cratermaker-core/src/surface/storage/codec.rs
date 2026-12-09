//! Typed Zarr v3 array payloads, schemas, and adaptive XOR delta codecs.

use crate::storage_common::{DEFAULT_SHARD_SIZE, DEFAULT_ZSTD_LEVEL};
use crate::surface::ragged::RaggedSchema;
use crate::{CratermakerError, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;
use zarrs::array::codec::ZstdCodec;
use zarrs::array::{Array, ArrayBuilder, DataType, FillValue, data_type};
use zarrs::group::GroupBuilder;
use zarrs::storage::ReadableWritableListableStorage;

/// Borrowed slice view corresponding to [`VarData`] for zero-copy FFI saving.
#[derive(Clone, Copy, Debug)]
pub enum VarDataRef<'a> {
    F64(&'a [f64]),
    F32(&'a [f32]),
    U64(&'a [u64]),
    I64(&'a [i64]),
    U32(&'a [u32]),
    I32(&'a [i32]),
    Bool(&'a [u8]),
}

impl<'a> VarDataRef<'a> {
    pub fn dtype_str(self) -> &'static str {
        match self {
            VarDataRef::F64(_) => "float64",
            VarDataRef::F32(_) => "float32",
            VarDataRef::U64(_) => "uint64",
            VarDataRef::I64(_) => "int64",
            VarDataRef::U32(_) => "uint32",
            VarDataRef::I32(_) => "int32",
            VarDataRef::Bool(_) => "bool",
        }
    }

    pub fn itemsize(self) -> usize {
        match self {
            VarDataRef::F64(_) | VarDataRef::U64(_) | VarDataRef::I64(_) => 8,
            VarDataRef::F32(_) | VarDataRef::U32(_) | VarDataRef::I32(_) => 4,
            VarDataRef::Bool(_) => 1,
        }
    }

    pub fn len(self) -> usize {
        match self {
            VarDataRef::F64(v) => v.len(),
            VarDataRef::F32(v) => v.len(),
            VarDataRef::U64(v) => v.len(),
            VarDataRef::I64(v) => v.len(),
            VarDataRef::U32(v) => v.len(),
            VarDataRef::I32(v) => v.len(),
            VarDataRef::Bool(v) => v.len(),
        }
    }

    pub fn is_empty(self) -> bool {
        self.len() == 0
    }

    fn zarr_data_type(self) -> DataType {
        match self {
            VarDataRef::F64(_) => data_type::float64(),
            VarDataRef::F32(_) => data_type::float32(),
            VarDataRef::U64(_) => data_type::uint64(),
            VarDataRef::I64(_) => data_type::int64(),
            VarDataRef::U32(_) => data_type::uint32(),
            VarDataRef::I32(_) => data_type::int32(),
            VarDataRef::Bool(_) => data_type::bool(),
        }
    }

    fn zarr_fill_value(self) -> FillValue {
        match self {
            VarDataRef::F64(_) => FillValue::from(0.0f64),
            VarDataRef::F32(_) => FillValue::from(0.0f32),
            VarDataRef::U64(_) => FillValue::from(0u64),
            VarDataRef::I64(_) => FillValue::from(0i64),
            VarDataRef::U32(_) => FillValue::from(0u32),
            VarDataRef::I32(_) => FillValue::from(0i32),
            VarDataRef::Bool(_) => FillValue::from(false),
        }
    }

    pub fn as_le_bytes(self) -> std::borrow::Cow<'a, [u8]> {
        #[cfg(target_endian = "little")]
        {
            match self {
                VarDataRef::F64(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarDataRef::F32(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarDataRef::U64(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarDataRef::I64(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarDataRef::U32(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarDataRef::I32(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarDataRef::Bool(v) => std::borrow::Cow::Borrowed(v),
            }
        }
        #[cfg(not(target_endian = "little"))]
        {
            std::borrow::Cow::Owned(match self {
                VarDataRef::F64(v) => v.iter().flat_map(|x| x.to_bits().to_le_bytes()).collect(),
                VarDataRef::F32(v) => v.iter().flat_map(|x| x.to_bits().to_le_bytes()).collect(),
                VarDataRef::U64(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarDataRef::I64(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarDataRef::U32(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarDataRef::I32(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarDataRef::Bool(v) => v.to_vec(),
            })
        }
    }

    pub fn to_owned_data(self) -> VarData {
        match self {
            VarDataRef::F64(v) => VarData::F64(v.to_vec()),
            VarDataRef::F32(v) => VarData::F32(v.to_vec()),
            VarDataRef::U64(v) => VarData::U64(v.to_vec()),
            VarDataRef::I64(v) => VarData::I64(v.to_vec()),
            VarDataRef::U32(v) => VarData::U32(v.to_vec()),
            VarDataRef::I32(v) => VarData::I32(v.to_vec()),
            VarDataRef::Bool(v) => VarData::Bool(v.to_vec()),
        }
    }

    pub fn bit_eq(self, other: Self) -> bool {
        self.dtype_str() == other.dtype_str() && self.as_le_bytes() == other.as_le_bytes()
    }
}

/// Borrowed variable payload view corresponding to [`VarPayload`].
#[derive(Clone, Debug)]
pub struct VarPayloadRef<'a> {
    pub dims: Vec<String>,
    pub shape: Vec<usize>,
    pub attrs: serde_json::Map<String, serde_json::Value>,
    pub data: VarDataRef<'a>,
}
/// Fraction of changed elements at or below which we use `sparse_xor` instead of `dense_xor`.
pub(super) const SPARSE_THRESHOLD: f64 = 0.25;
/// Default Zstd compression level (fast + strong compression on byte-shuffled data).
pub(super) const ZSTD_LEVEL: i32 = DEFAULT_ZSTD_LEVEL;

/// Typed contiguous array data stored in `SurfaceStore`.
#[derive(Clone, Debug, PartialEq)]
pub enum VarData {
    F64(Vec<f64>),
    F32(Vec<f32>),
    U64(Vec<u64>),
    I64(Vec<i64>),
    U32(Vec<u32>),
    I32(Vec<i32>),
    Bool(Vec<u8>),
}

impl VarData {
    pub fn dtype_str(&self) -> &'static str {
        match self {
            VarData::F64(_) => "float64",
            VarData::F32(_) => "float32",
            VarData::U64(_) => "uint64",
            VarData::I64(_) => "int64",
            VarData::U32(_) => "uint32",
            VarData::I32(_) => "int32",
            VarData::Bool(_) => "bool",
        }
    }

    pub fn itemsize(&self) -> usize {
        match self {
            VarData::F64(_) | VarData::U64(_) | VarData::I64(_) => 8,
            VarData::F32(_) | VarData::U32(_) | VarData::I32(_) => 4,
            VarData::Bool(_) => 1,
        }
    }

    pub fn len(&self) -> usize {
        match self {
            VarData::F64(v) => v.len(),
            VarData::F32(v) => v.len(),
            VarData::U64(v) => v.len(),
            VarData::I64(v) => v.len(),
            VarData::U32(v) => v.len(),
            VarData::I32(v) => v.len(),
            VarData::Bool(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn nbytes(&self) -> usize {
        self.len() * self.itemsize()
    }

    /// Borrow underlying elements as raw little-endian bytes on little-endian targets (allocating only on big-endian).
    pub fn as_le_bytes(&self) -> std::borrow::Cow<'_, [u8]> {
        #[cfg(target_endian = "little")]
        {
            match self {
                VarData::F64(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarData::F32(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarData::U64(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarData::I64(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarData::U32(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarData::I32(v) => std::borrow::Cow::Borrowed(bytemuck::cast_slice(v)),
                VarData::Bool(v) => std::borrow::Cow::Borrowed(v.as_slice()),
            }
        }
        #[cfg(not(target_endian = "little"))]
        {
            std::borrow::Cow::Owned(match self {
                VarData::F64(v) => v.iter().flat_map(|x| x.to_bits().to_le_bytes()).collect(),
                VarData::F32(v) => v.iter().flat_map(|x| x.to_bits().to_le_bytes()).collect(),
                VarData::U64(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarData::I64(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarData::U32(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarData::I32(v) => v.iter().flat_map(|x| x.to_le_bytes()).collect(),
                VarData::Bool(v) => v.clone(),
            })
        }
    }

    /// Borrow as a [`VarDataRef`].
    pub fn as_ref(&self) -> VarDataRef<'_> {
        match self {
            VarData::F64(v) => VarDataRef::F64(v),
            VarData::F32(v) => VarDataRef::F32(v),
            VarData::U64(v) => VarDataRef::U64(v),
            VarData::I64(v) => VarDataRef::I64(v),
            VarData::U32(v) => VarDataRef::U32(v),
            VarData::I32(v) => VarDataRef::I32(v),
            VarData::Bool(v) => VarDataRef::Bool(v),
        }
    }

    /// Borrow underlying elements as mutable little-endian bytes on little-endian targets.
    #[cfg(target_endian = "little")]
    pub fn as_le_bytes_mut(&mut self) -> &mut [u8] {
        match self {
            VarData::F64(v) => bytemuck::cast_slice_mut(v),
            VarData::F32(v) => bytemuck::cast_slice_mut(v),
            VarData::U64(v) => bytemuck::cast_slice_mut(v),
            VarData::I64(v) => bytemuck::cast_slice_mut(v),
            VarData::U32(v) => bytemuck::cast_slice_mut(v),
            VarData::I32(v) => bytemuck::cast_slice_mut(v),
            VarData::Bool(v) => v.as_mut_slice(),
        }
    }

    /// Own underlying elements as raw little-endian bytes for mutable in-place XOR application.
    pub fn to_le_bytes(&self) -> Vec<u8> {
        self.as_le_bytes().into_owned()
    }

    /// Reconstruct [`VarData`] from raw little-endian bytes.
    pub fn from_le_bytes(dtype: &str, bytes: &[u8]) -> Result<Self> {
        #[cfg(target_endian = "little")]
        {
            match dtype {
                "float64" => {
                    if !bytes.len().is_multiple_of(8) {
                        return Err(CratermakerError::DataCorruption(format!(
                            "Invalid byte length {} for float64",
                            bytes.len()
                        )));
                    }
                    Ok(VarData::F64(bytemuck::pod_collect_to_vec(bytes)))
                }
                "float32" => {
                    if !bytes.len().is_multiple_of(4) {
                        return Err(CratermakerError::DataCorruption(format!(
                            "Invalid byte length {} for float32",
                            bytes.len()
                        )));
                    }
                    Ok(VarData::F32(bytemuck::pod_collect_to_vec(bytes)))
                }
                "uint64" => {
                    if !bytes.len().is_multiple_of(8) {
                        return Err(CratermakerError::DataCorruption(format!(
                            "Invalid byte length {} for uint64",
                            bytes.len()
                        )));
                    }
                    Ok(VarData::U64(bytemuck::pod_collect_to_vec(bytes)))
                }
                "int64" => {
                    if !bytes.len().is_multiple_of(8) {
                        return Err(CratermakerError::DataCorruption(format!(
                            "Invalid byte length {} for int64",
                            bytes.len()
                        )));
                    }
                    Ok(VarData::I64(bytemuck::pod_collect_to_vec(bytes)))
                }
                "uint32" => {
                    if !bytes.len().is_multiple_of(4) {
                        return Err(CratermakerError::DataCorruption(format!(
                            "Invalid byte length {} for uint32",
                            bytes.len()
                        )));
                    }
                    Ok(VarData::U32(bytemuck::pod_collect_to_vec(bytes)))
                }
                "int32" => {
                    if !bytes.len().is_multiple_of(4) {
                        return Err(CratermakerError::DataCorruption(format!(
                            "Invalid byte length {} for int32",
                            bytes.len()
                        )));
                    }
                    Ok(VarData::I32(bytemuck::pod_collect_to_vec(bytes)))
                }
                "bool" => Ok(VarData::Bool(bytes.to_vec())),
                other => Err(CratermakerError::InvalidInput(format!(
                    "Unsupported dtype: {other}"
                ))),
            }
        }
        #[cfg(not(target_endian = "little"))]
        {
            match dtype {
                "float64" => Ok(VarData::F64(
                    bytes
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|&c| f64::from_bits(u64::from_le_bytes(c)))
                        .collect(),
                )),
                "float32" => Ok(VarData::F32(
                    bytes
                        .as_chunks::<4>()
                        .0
                        .iter()
                        .map(|&c| f32::from_bits(u32::from_le_bytes(c)))
                        .collect(),
                )),
                "uint64" => Ok(VarData::U64(
                    bytes
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|&c| u64::from_le_bytes(c))
                        .collect(),
                )),
                "int64" => Ok(VarData::I64(
                    bytes
                        .as_chunks::<8>()
                        .0
                        .iter()
                        .map(|&c| i64::from_le_bytes(c))
                        .collect(),
                )),
                "uint32" => Ok(VarData::U32(
                    bytes
                        .as_chunks::<4>()
                        .0
                        .iter()
                        .map(|&c| u32::from_le_bytes(c))
                        .collect(),
                )),
                "int32" => Ok(VarData::I32(
                    bytes
                        .as_chunks::<4>()
                        .0
                        .iter()
                        .map(|&c| i32::from_le_bytes(c))
                        .collect(),
                )),
                "bool" => Ok(VarData::Bool(bytes.to_vec())),
                other => Err(CratermakerError::InvalidInput(format!(
                    "Unsupported dtype: {other}"
                ))),
            }
        }
    }
}

/// Complete variable payload (data + dimensions + shape + metadata attributes).
#[derive(Clone, Debug)]
pub struct VarPayload {
    pub dims: Vec<String>,
    pub shape: Vec<usize>,
    pub attrs: serde_json::Map<String, serde_json::Value>,
    pub data: VarData,
}

impl VarPayload {
    pub fn as_ref(&self) -> VarPayloadRef<'_> {
        VarPayloadRef {
            dims: self.dims.clone(),
            shape: self.shape.clone(),
            attrs: self.attrs.clone(),
            data: self.data.as_ref(),
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct VarSchema {
    pub(super) dims: Vec<String>,
    pub(super) shape: Vec<usize>,
    pub(super) dtype: String,
    pub(super) attrs: serde_json::Map<String, serde_json::Value>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub(super) enum DeltaEncoding {
    Unchanged,
    SparseXor,
    DenseXor,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct DeltaVarMeta {
    pub(super) encoding: DeltaEncoding,
    pub(super) nnz: usize,
    pub(super) itemsize: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct ShardEntry {
    pub(super) shard_name: String,
    pub(super) keyframe_interval: i64,
    pub(super) intervals: Vec<i64>,
    pub(super) schema: BTreeMap<String, VarSchema>,
    pub(super) keyframe_bytes: u64,
    pub(super) cum_delta_bytes: u64,
    /// Per-interval delta encoding map: interval -> (var_name -> DeltaVarMeta)
    pub(super) deltas: BTreeMap<i64, BTreeMap<String, DeltaVarMeta>>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct RaggedDatasetMeta {
    pub(super) schema: RaggedSchema,
    pub(super) n_face: usize,
    pub(super) attrs: serde_json::Map<String, serde_json::Value>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct RaggedShardEntry {
    pub(super) shard_name: String,
    pub(super) keyframe_interval: i64,
    pub(super) intervals: Vec<i64>,
    pub(super) datasets: BTreeMap<String, RaggedDatasetMeta>,
    /// Per-interval map: interval -> (dataset_name -> number of changed faces; 0 = unchanged)
    pub(super) deltas: BTreeMap<i64, BTreeMap<String, usize>>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct StoreManifest {
    pub(super) format: String,
    pub(super) shard_size: Option<usize>,
    pub(super) storage_precision: Option<f64>,
    pub(super) has_latest_exact: bool,
    pub(super) static_vars: BTreeMap<String, VarSchema>,
    pub(super) time_variables: BTreeMap<i64, BTreeMap<String, f64>>,
    pub(super) shards: Vec<ShardEntry>,
    #[serde(default)]
    pub(super) ragged_shards: Vec<RaggedShardEntry>,
}

impl Default for StoreManifest {
    fn default() -> Self {
        Self {
            format: "cratermaker-zarr-sharded-xor-v1".to_string(),
            shard_size: Some(DEFAULT_SHARD_SIZE),
            storage_precision: None,
            has_latest_exact: false,
            static_vars: BTreeMap::new(),
            time_variables: BTreeMap::new(),
            shards: Vec::new(),
            ragged_shards: Vec::new(),
        }
    }
}

pub(super) type UpdatedDelta = (DeltaEncoding, usize, Vec<u32>, Vec<u8>);

/// Compute XOR delta between `old_data` and `new_data` (optionally applying `precision` tolerance on floats)
/// and update `old_data` in-place to the new effective reconstructed state!
///
/// Checks `nnz == 0` (`Unchanged`) and `SparseXor` **before** allocating any full-mesh byte buffers,
/// and fuses XOR + byte-shuffle in one pass when `DenseXor` is selected.
pub(super) fn compute_delta_in_place(
    old_data: &mut VarData,
    new_data: VarDataRef<'_>,
    precision: Option<f64>,
) -> Result<UpdatedDelta> {
    if old_data.dtype_str() != new_data.dtype_str() || old_data.len() != new_data.len() {
        return Err(CratermakerError::DimensionMismatch(
            "Variable dtype or length mismatch during delta computation".to_string(),
        ));
    }
    let n = new_data.len();
    if n == 0 {
        return Ok((DeltaEncoding::Unchanged, 0, Vec::new(), Vec::new()));
    }
    let itemsize = new_data.itemsize();

    // 1. Identify changed element indices WITHOUT allocating full-mesh `xor_bytes` or `effective_new`.
    let changed_indices: Vec<u32> = match (&*old_data, new_data, precision) {
        (VarData::F64(old_v), VarDataRef::F64(new_v), Some(tol)) if tol > 0.0 => {
            let is_changed = |i: usize| -> Option<u32> {
                let o = old_v[i];
                let nv = new_v[i];
                if nv.is_finite() && o.is_finite() && (nv - o).abs() < tol {
                    None
                } else if nv.to_bits() != o.to_bits() {
                    Some(i as u32)
                } else {
                    None
                }
            };
            if n >= 4096 {
                (0..n).into_par_iter().filter_map(is_changed).collect()
            } else {
                (0..n).filter_map(is_changed).collect()
            }
        }
        (VarData::F32(old_v), VarDataRef::F32(new_v), Some(tol)) if tol > 0.0 => {
            let tolf = tol as f32;
            let is_changed = |i: usize| -> Option<u32> {
                let o = old_v[i];
                let nv = new_v[i];
                if nv.is_finite() && o.is_finite() && (nv - o).abs() < tolf {
                    None
                } else if nv.to_bits() != o.to_bits() {
                    Some(i as u32)
                } else {
                    None
                }
            };
            if n >= 4096 {
                (0..n).into_par_iter().filter_map(is_changed).collect()
            } else {
                (0..n).filter_map(is_changed).collect()
            }
        }
        _ => {
            let old_bytes = old_data.as_le_bytes();
            let new_bytes = new_data.as_le_bytes();
            let ob = old_bytes.as_ref();
            let nb = new_bytes.as_ref();
            let is_changed = |i: usize| -> Option<u32> {
                let off = i * itemsize;
                if ob[off..off + itemsize] != nb[off..off + itemsize] {
                    Some(i as u32)
                } else {
                    None
                }
            };
            if n >= 4096 {
                (0..n).into_par_iter().filter_map(is_changed).collect()
            } else {
                (0..n).filter_map(is_changed).collect()
            }
        }
    };

    let nnz = changed_indices.len();
    if nnz == 0 {
        return Ok((DeltaEncoding::Unchanged, 0, Vec::new(), Vec::new()));
    }

    // 2. SparseXor fast-path: allocate ONLY `nnz * itemsize` bytes and update `old_data` only at `changed_indices`.
    if (nnz as f64 / n as f64) <= SPARSE_THRESHOLD {
        let mut sparse_xor = vec![0u8; nnz * itemsize];
        #[cfg(target_endian = "little")]
        {
            let new_bytes = new_data.as_le_bytes();
            let nb = new_bytes.as_ref();
            let ob = old_data.as_le_bytes_mut();
            for (k, &idx) in changed_indices.iter().enumerate() {
                let off = (idx as usize) * itemsize;
                let xoff = k * itemsize;
                for b in 0..itemsize {
                    sparse_xor[xoff + b] = ob[off + b] ^ nb[off + b];
                    ob[off + b] = nb[off + b];
                }
            }
        }
        #[cfg(not(target_endian = "little"))]
        {
            let new_bytes = new_data.as_le_bytes();
            let mut ob = old_data.to_le_bytes();
            let nb = new_bytes.as_ref();
            for (k, &idx) in changed_indices.iter().enumerate() {
                let off = (idx as usize) * itemsize;
                let xoff = k * itemsize;
                for b in 0..itemsize {
                    sparse_xor[xoff + b] = ob[off + b] ^ nb[off + b];
                    ob[off + b] = nb[off + b];
                }
            }
            *old_data = VarData::from_le_bytes(new_data.dtype_str(), &ob)?;
        }
        return Ok((DeltaEncoding::SparseXor, nnz, changed_indices, sparse_xor));
    }

    // 3. DenseXor path: fuse XOR + byte-shuffle into a single allocation and update `old_data` in-place.
    let mut shuffled = vec![0u8; n * itemsize];
    match (old_data, new_data, precision) {
        (VarData::F64(old_v), VarDataRef::F64(new_v), Some(tol)) if tol > 0.0 => {
            let eff: Vec<f64> = old_v
                .par_iter()
                .zip(new_v.par_iter())
                .map(|(&o, &nv)| {
                    if nv.is_finite() && o.is_finite() && (nv - o).abs() < tol {
                        o
                    } else {
                        nv
                    }
                })
                .collect();
            let ob: &[u8] = bytemuck::cast_slice(old_v.as_slice());
            let nb: &[u8] = bytemuck::cast_slice(eff.as_slice());
            shuffled
                .par_chunks_exact_mut(n)
                .enumerate()
                .for_each(|(b, plane)| {
                    for (i, dst) in plane.iter_mut().enumerate() {
                        let off = i * 8 + b;
                        *dst = ob[off] ^ nb[off];
                    }
                });
            *old_v = eff;
        }
        (VarData::F32(old_v), VarDataRef::F32(new_v), Some(tol)) if tol > 0.0 => {
            let tolf = tol as f32;
            let eff: Vec<f32> = old_v
                .par_iter()
                .zip(new_v.par_iter())
                .map(|(&o, &nv)| {
                    if nv.is_finite() && o.is_finite() && (nv - o).abs() < tolf {
                        o
                    } else {
                        nv
                    }
                })
                .collect();
            let ob: &[u8] = bytemuck::cast_slice(old_v.as_slice());
            let nb: &[u8] = bytemuck::cast_slice(eff.as_slice());
            shuffled
                .par_chunks_exact_mut(n)
                .enumerate()
                .for_each(|(b, plane)| {
                    for (i, dst) in plane.iter_mut().enumerate() {
                        let off = i * 4 + b;
                        *dst = ob[off] ^ nb[off];
                    }
                });
            *old_v = eff;
        }
        (old_d, new_r, _) => {
            {
                let old_bytes = old_d.as_le_bytes();
                let new_bytes = new_r.as_le_bytes();
                let ob = old_bytes.as_ref();
                let nb = new_bytes.as_ref();
                if itemsize <= 1 {
                    shuffled
                        .par_iter_mut()
                        .zip(ob.par_iter().zip(nb.par_iter()))
                        .for_each(|(dst, (&o, &nv))| *dst = o ^ nv);
                } else {
                    shuffled
                        .par_chunks_exact_mut(n)
                        .enumerate()
                        .for_each(|(b, plane)| {
                            for (i, dst) in plane.iter_mut().enumerate() {
                                let off = i * itemsize + b;
                                *dst = ob[off] ^ nb[off];
                            }
                        });
                }
            }
            match (old_d, new_r) {
                (VarData::F64(dst), VarDataRef::F64(src)) => dst.copy_from_slice(src),
                (VarData::F32(dst), VarDataRef::F32(src)) => dst.copy_from_slice(src),
                (VarData::U64(dst), VarDataRef::U64(src)) => dst.copy_from_slice(src),
                (VarData::I64(dst), VarDataRef::I64(src)) => dst.copy_from_slice(src),
                (VarData::U32(dst), VarDataRef::U32(src)) => dst.copy_from_slice(src),
                (VarData::I32(dst), VarDataRef::I32(src)) => dst.copy_from_slice(src),
                (VarData::Bool(dst), VarDataRef::Bool(src)) => dst.copy_from_slice(src),
                _ => unreachable!(),
            }
        }
    }

    Ok((DeltaEncoding::DenseXor, nnz, Vec::new(), shuffled))
}

/// Create (or overwrite the metadata of) a Zarr v3 group at `path`.
pub(crate) fn ensure_group(store: &ReadableWritableListableStorage, path: &str) -> Result<()> {
    let group = GroupBuilder::new()
        .build(store.clone(), path)
        .map_err(|e| {
            CratermakerError::Storage(format!("Failed to build Zarr group {path}: {e}"))
        })?;
    group.store_metadata().map_err(|e| {
        CratermakerError::Storage(format!("Failed to write Zarr group metadata {path}: {e}"))
    })?;
    Ok(())
}

/// Write `payload` as a single-chunk, Zstd-compressed Zarr v3 array at `path` (with dimension names and
/// `_ARRAY_DIMENSIONS` for xarray interoperability).
pub(crate) fn write_typed_array(
    store: &ReadableWritableListableStorage,
    path: &str,
    payload: &VarPayload,
) -> Result<()> {
    write_typed_array_ref(store, path, &payload.as_ref())
}

/// Borrowed-slice variant of [`write_typed_array`] avoiding intermediate `Vec` copies.
pub(crate) fn write_typed_array_ref(
    store: &ReadableWritableListableStorage,
    path: &str,
    payload: &VarPayloadRef<'_>,
) -> Result<()> {
    let shape_u64: Vec<u64> = payload.shape.iter().map(|&s| s as u64).collect();
    let chunk_shape: Vec<u64> = shape_u64.iter().map(|&s| s.max(1)).collect();
    let mut builder = ArrayBuilder::new(
        shape_u64,
        chunk_shape,
        payload.data.zarr_data_type(),
        payload.data.zarr_fill_value(),
    );
    builder.bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))]);
    builder.dimension_names(Some(payload.dims.clone()));

    let mut attrs = payload.attrs.clone();
    attrs.insert(
        "_ARRAY_DIMENSIONS".to_string(),
        serde_json::json!(payload.dims),
    );
    builder.attributes(attrs);

    let array = builder.build(store.clone(), path).map_err(|e| {
        CratermakerError::Storage(format!("Failed to build Zarr array {path}: {e}"))
    })?;
    array.store_metadata().map_err(|e| {
        CratermakerError::Storage(format!("Failed to store metadata for {path}: {e}"))
    })?;

    if !payload.data.is_empty() {
        let chunk_idx = vec![0u64; payload.shape.len()];
        match payload.data {
            VarDataRef::F64(v) => array.store_chunk(&chunk_idx, v),
            VarDataRef::F32(v) => array.store_chunk(&chunk_idx, v),
            VarDataRef::U64(v) => array.store_chunk(&chunk_idx, v),
            VarDataRef::I64(v) => array.store_chunk(&chunk_idx, v),
            VarDataRef::U32(v) => array.store_chunk(&chunk_idx, v),
            VarDataRef::I32(v) => array.store_chunk(&chunk_idx, v),
            VarDataRef::Bool(v) => {
                let bv: Vec<bool> = v.iter().map(|&x| x != 0).collect();
                array.store_chunk(&chunk_idx, bv.as_slice())
            }
        }
        .map_err(|e| CratermakerError::Storage(format!("Failed to write chunk for {path}: {e}")))?;
    }

    Ok(())
}

/// Read a single-chunk Zarr v3 array of the given `dtype` and `shape` written by [`write_typed_array`].
pub(crate) fn read_typed_array(
    store: &ReadableWritableListableStorage,
    path: &str,
    dtype: &str,
    shape: &[usize],
) -> Result<VarData> {
    let array = Array::open(store.clone(), path)
        .map_err(|e| CratermakerError::Storage(format!("Failed to open Zarr array {path}: {e}")))?;
    let total: usize = shape.iter().product();
    if total == 0 {
        return VarData::from_le_bytes(dtype, &[]);
    }
    let chunk_idx = vec![0u64; shape.len()];
    match dtype {
        "float64" => {
            let v: Vec<f64> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::F64(v))
        }
        "float32" => {
            let v: Vec<f32> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::F32(v))
        }
        "uint64" => {
            let v: Vec<u64> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::U64(v))
        }
        "int64" => {
            let v: Vec<i64> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::I64(v))
        }
        "uint32" => {
            let v: Vec<u32> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::U32(v))
        }
        "int32" => {
            let v: Vec<i32> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::I32(v))
        }
        "bool" => {
            let v: Vec<bool> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| CratermakerError::Storage(format!("Failed to read {path}: {e}")))?;
            Ok(VarData::Bool(v.into_iter().map(u8::from).collect()))
        }
        other => Err(CratermakerError::Storage(format!(
            "Unsupported dtype {other} at {path}"
        ))),
    }
}
