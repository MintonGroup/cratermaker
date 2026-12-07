//! Typed Zarr v3 array payloads, schemas, and adaptive XOR delta codecs.

use crate::storage_common::{DEFAULT_SHARD_SIZE, DEFAULT_ZSTD_LEVEL, byte_shuffle, dir_disk_bytes};
use crate::surface::ragged::RaggedSchema;
use crate::{CratermakerError, Result};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::Arc;
use zarrs::array::codec::ZstdCodec;
use zarrs::array::{Array, ArrayBuilder, DataType, FillValue, data_type};
use zarrs::group::GroupBuilder;
use zarrs::storage::ReadableWritableListableStorage;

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

    fn zarr_data_type(&self) -> DataType {
        match self {
            VarData::F64(_) => data_type::float64(),
            VarData::F32(_) => data_type::float32(),
            VarData::U64(_) => data_type::uint64(),
            VarData::I64(_) => data_type::int64(),
            VarData::U32(_) => data_type::uint32(),
            VarData::I32(_) => data_type::int32(),
            VarData::Bool(_) => data_type::bool(),
        }
    }

    fn zarr_fill_value(&self) -> FillValue {
        match self {
            VarData::F64(_) => FillValue::from(0.0f64),
            VarData::F32(_) => FillValue::from(0.0f32),
            VarData::U64(_) => FillValue::from(0u64),
            VarData::I64(_) => FillValue::from(0i64),
            VarData::U32(_) => FillValue::from(0u32),
            VarData::I32(_) => FillValue::from(0i32),
            VarData::Bool(_) => FillValue::from(false),
        }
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

pub(super) type ComputedDelta = (DeltaEncoding, usize, VarData, Vec<u32>, Vec<u8>);

/// Compute XOR delta between `old_data` and `new_data`, optionally applying `precision` tolerance
/// for floating-point variables without cumulative drift.
///
/// Returns `(encoding, nnz, effective_reconstructed_data, sparse_indices, delta_payload_bytes)`.
pub(super) fn compute_delta(
    old_data: &VarData,
    new_data: &VarData,
    precision: Option<f64>,
) -> Result<ComputedDelta> {
    if old_data.dtype_str() != new_data.dtype_str() || old_data.len() != new_data.len() {
        return Err(CratermakerError::DimensionMismatch(
            "Variable dtype or length mismatch during delta computation".to_string(),
        ));
    }
    let n = new_data.len();
    let itemsize = new_data.itemsize();

    // Determine effective reconstructed data (quantized if precision is set on floats)
    let effective_new = match (old_data, new_data, precision) {
        (VarData::F64(old_v), VarData::F64(new_v), Some(tol)) if tol > 0.0 => {
            let eff: Vec<f64> = old_v
                .par_iter()
                .zip(new_v.par_iter())
                .map(|(&o, &nv)| {
                    if (nv - o).abs() < tol && nv.is_finite() && o.is_finite() {
                        o
                    } else {
                        nv
                    }
                })
                .collect();
            VarData::F64(eff)
        }
        (VarData::F32(old_v), VarData::F32(new_v), Some(tol)) if tol > 0.0 => {
            let tolf = tol as f32;
            let eff: Vec<f32> = old_v
                .par_iter()
                .zip(new_v.par_iter())
                .map(|(&o, &nv)| {
                    if (nv - o).abs() < tolf && nv.is_finite() && o.is_finite() {
                        o
                    } else {
                        nv
                    }
                })
                .collect();
            VarData::F32(eff)
        }
        _ => new_data.clone(),
    };

    let old_bytes = old_data.as_le_bytes();
    let new_bytes = effective_new.as_le_bytes();

    // Compute element-wise XOR bytes and count non-zero elements in parallel
    let mut xor_bytes = vec![0u8; old_bytes.len()];
    xor_bytes
        .par_iter_mut()
        .zip(old_bytes.par_iter().zip(new_bytes.par_iter()))
        .for_each(|(dst, (&o, &nv))| *dst = o ^ nv);

    let changed_indices: Vec<u32> = (0..n)
        .into_par_iter()
        .filter_map(|i| {
            let off = i * itemsize;
            let mut nz = 0u8;
            for b in 0..itemsize {
                nz |= xor_bytes[off + b];
            }
            if nz != 0 { Some(i as u32) } else { None }
        })
        .collect();

    let nnz = changed_indices.len();
    if nnz == 0 {
        return Ok((
            DeltaEncoding::Unchanged,
            0,
            effective_new,
            Vec::new(),
            Vec::new(),
        ));
    }

    if n > 0 && (nnz as f64 / n as f64) <= SPARSE_THRESHOLD {
        let mut sparse_xor = vec![0u8; nnz * itemsize];
        sparse_xor
            .par_chunks_exact_mut(itemsize)
            .zip(changed_indices.par_iter())
            .for_each(|(dst, &idx)| {
                let off = (idx as usize) * itemsize;
                dst.copy_from_slice(&xor_bytes[off..off + itemsize]);
            });
        Ok((
            DeltaEncoding::SparseXor,
            nnz,
            effective_new,
            changed_indices,
            sparse_xor,
        ))
    } else {
        let shuffled = byte_shuffle(&xor_bytes, itemsize);
        Ok((
            DeltaEncoding::DenseXor,
            nnz,
            effective_new,
            Vec::new(),
            shuffled,
        ))
    }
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
/// `_ARRAY_DIMENSIONS` for xarray interoperability). Returns the compressed bytes on disk.
pub(crate) fn write_typed_array(
    store: &ReadableWritableListableStorage,
    root_dir: &Path,
    path: &str,
    payload: &VarPayload,
) -> Result<u64> {
    let shape_u64: Vec<u64> = payload.shape.iter().map(|&s| s as u64).collect();
    let chunk_shape: Vec<u64> = shape_u64.iter().map(|&s| s.max(1)).collect();
    let mut builder = ArrayBuilder::new(
        shape_u64.clone(),
        chunk_shape,
        payload.data.zarr_data_type(),
        payload.data.zarr_fill_value(),
    );
    builder.bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))]);
    builder.dimension_names(Some(payload.dims.clone()));

    let mut attrs = payload.attrs.clone();
    // Also store _ARRAY_DIMENSIONS for xarray / zarr interoperability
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
        match &payload.data {
            VarData::F64(v) => array.store_chunk(&chunk_idx, v.as_slice()),
            VarData::F32(v) => array.store_chunk(&chunk_idx, v.as_slice()),
            VarData::U64(v) => array.store_chunk(&chunk_idx, v.as_slice()),
            VarData::I64(v) => array.store_chunk(&chunk_idx, v.as_slice()),
            VarData::U32(v) => array.store_chunk(&chunk_idx, v.as_slice()),
            VarData::I32(v) => array.store_chunk(&chunk_idx, v.as_slice()),
            VarData::Bool(v) => {
                let bv: Vec<bool> = v.iter().map(|&x| x != 0).collect();
                array.store_chunk(&chunk_idx, bv.as_slice())
            }
        }
        .map_err(|e| CratermakerError::Storage(format!("Failed to write chunk for {path}: {e}")))?;
    }

    // Compute compressed chunk size on disk
    let rel = path.trim_start_matches('/');
    let disk_dir = root_dir.join(rel);
    Ok(dir_disk_bytes(&disk_dir))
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
