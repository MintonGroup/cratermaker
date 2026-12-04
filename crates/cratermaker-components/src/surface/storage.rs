//! Pure-Rust Zarr v3 keyframe-sharded surface storage engine with adaptive bidirectional XOR deltas.
//!
//! Layout on disk (`<store_dir>` e.g. `simdir/surface/surface.zarr`):
//! - `zarr.json`: Standard Zarr v3 root group metadata.
//! - `cratermaker_index.json`: Atomically written lightweight manifest (intervals, time_variables, shards).
//! - `static/<var>`: Static grid masks/variables (e.g., `is_local_face`, `is_local_node`) stored once.
//! - `latest/<var>`: Exact `float64` snapshot of the most recent interval (only written when `storage_precision` is set).
//! - `shards/shard_<interval:06d>/`:
//!   - `keyframe/<var>`: Full Zarr v3 typed arrays (directly readable by `xarray.open_zarr`).
//!   - `deltas/<interval:06d>/`: Per-variable adaptive XOR deltas (`unchanged`, `sparse_xor`, or `dense_xor` with byte-shuffle).

use crate::surface::ragged::{RaggedCol, RaggedCsr, RaggedDtype, RaggedFaceData, RaggedSchema};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use zarrs::array::codec::ZstdCodec;
use zarrs::array::{Array, ArrayBuilder, DataType, FillValue, data_type};
use zarrs::filesystem::FilesystemStore;
use zarrs::group::GroupBuilder;
use zarrs::storage::ReadableWritableListableStorage;

/// Fraction of changed elements at or below which we use `sparse_xor` instead of `dense_xor`.
const SPARSE_THRESHOLD: f64 = 0.25;
/// Default Zstd compression level (fast + strong compression on byte-shuffled data).
const ZSTD_LEVEL: i32 = 3;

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

    /// View underlying elements as raw little-endian bytes for bitwise XOR.
    pub fn to_le_bytes(&self) -> Vec<u8> {
        match self {
            VarData::F64(v) => {
                let mut out = vec![0u8; v.len() * 8];
                out.par_chunks_exact_mut(8)
                    .zip(v.par_iter())
                    .for_each(|(dst, &x)| dst.copy_from_slice(&x.to_bits().to_le_bytes()));
                out
            }
            VarData::F32(v) => {
                let mut out = vec![0u8; v.len() * 4];
                out.par_chunks_exact_mut(4)
                    .zip(v.par_iter())
                    .for_each(|(dst, &x)| dst.copy_from_slice(&x.to_bits().to_le_bytes()));
                out
            }
            VarData::U64(v) => {
                let mut out = vec![0u8; v.len() * 8];
                out.par_chunks_exact_mut(8)
                    .zip(v.par_iter())
                    .for_each(|(dst, &x)| dst.copy_from_slice(&x.to_le_bytes()));
                out
            }
            VarData::I64(v) => {
                let mut out = vec![0u8; v.len() * 8];
                out.par_chunks_exact_mut(8)
                    .zip(v.par_iter())
                    .for_each(|(dst, &x)| dst.copy_from_slice(&x.to_le_bytes()));
                out
            }
            VarData::U32(v) => {
                let mut out = vec![0u8; v.len() * 4];
                out.par_chunks_exact_mut(4)
                    .zip(v.par_iter())
                    .for_each(|(dst, &x)| dst.copy_from_slice(&x.to_le_bytes()));
                out
            }
            VarData::I32(v) => {
                let mut out = vec![0u8; v.len() * 4];
                out.par_chunks_exact_mut(4)
                    .zip(v.par_iter())
                    .for_each(|(dst, &x)| dst.copy_from_slice(&x.to_le_bytes()));
                out
            }
            VarData::Bool(v) => v.clone(),
        }
    }

    pub fn from_le_bytes(dtype: &str, bytes: &[u8]) -> Result<Self, String> {
        match dtype {
            "float64" => Ok(VarData::F64(
                bytes
                    .par_chunks_exact(8)
                    .map(|c| f64::from_bits(u64::from_le_bytes(c.try_into().unwrap())))
                    .collect(),
            )),
            "float32" => Ok(VarData::F32(
                bytes
                    .par_chunks_exact(4)
                    .map(|c| f32::from_bits(u32::from_le_bytes(c.try_into().unwrap())))
                    .collect(),
            )),
            "uint64" => Ok(VarData::U64(
                bytes
                    .par_chunks_exact(8)
                    .map(|c| u64::from_le_bytes(c.try_into().unwrap()))
                    .collect(),
            )),
            "int64" => Ok(VarData::I64(
                bytes
                    .par_chunks_exact(8)
                    .map(|c| i64::from_le_bytes(c.try_into().unwrap()))
                    .collect(),
            )),
            "uint32" => Ok(VarData::U32(
                bytes
                    .par_chunks_exact(4)
                    .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
                    .collect(),
            )),
            "int32" => Ok(VarData::I32(
                bytes
                    .par_chunks_exact(4)
                    .map(|c| i32::from_le_bytes(c.try_into().unwrap()))
                    .collect(),
            )),
            "bool" => Ok(VarData::Bool(bytes.to_vec())),
            other => Err(format!("Unsupported dtype: {other}")),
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
struct VarSchema {
    dims: Vec<String>,
    shape: Vec<usize>,
    dtype: String,
    attrs: serde_json::Map<String, serde_json::Value>,
}

#[derive(Clone, Debug, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
enum DeltaEncoding {
    Unchanged,
    SparseXor,
    DenseXor,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct DeltaVarMeta {
    encoding: DeltaEncoding,
    nnz: usize,
    itemsize: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct ShardEntry {
    shard_name: String,
    keyframe_interval: i64,
    intervals: Vec<i64>,
    schema: BTreeMap<String, VarSchema>,
    keyframe_bytes: u64,
    cum_delta_bytes: u64,
    /// Per-interval delta encoding map: interval -> (var_name -> DeltaVarMeta)
    deltas: BTreeMap<i64, BTreeMap<String, DeltaVarMeta>>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct RaggedDatasetMeta {
    schema: RaggedSchema,
    n_face: usize,
    attrs: serde_json::Map<String, serde_json::Value>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct RaggedShardEntry {
    shard_name: String,
    keyframe_interval: i64,
    intervals: Vec<i64>,
    datasets: BTreeMap<String, RaggedDatasetMeta>,
    /// Per-interval map: interval -> (dataset_name -> number of changed faces; 0 = unchanged)
    deltas: BTreeMap<i64, BTreeMap<String, usize>>,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct StoreManifest {
    format: String,
    shard_size: Option<usize>,
    storage_precision: Option<f64>,
    has_latest_exact: bool,
    static_vars: BTreeMap<String, VarSchema>,
    time_variables: BTreeMap<i64, BTreeMap<String, f64>>,
    shards: Vec<ShardEntry>,
    #[serde(default)]
    ragged_shards: Vec<RaggedShardEntry>,
}

impl Default for StoreManifest {
    fn default() -> Self {
        Self {
            format: "cratermaker-zarr-sharded-xor-v1".to_string(),
            shard_size: Some(50),
            storage_precision: None,
            has_latest_exact: false,
            static_vars: BTreeMap::new(),
            time_variables: BTreeMap::new(),
            shards: Vec::new(),
            ragged_shards: Vec::new(),
        }
    }
}

/// Byte-shuffle: transpose `[n_elems, itemsize]` -> `[itemsize, n_elems]` in parallel.
fn byte_shuffle(bytes: &[u8], itemsize: usize) -> Vec<u8> {
    if itemsize <= 1 || bytes.is_empty() {
        return bytes.to_vec();
    }
    let n = bytes.len() / itemsize;
    let mut out = vec![0u8; bytes.len()];
    out.par_chunks_exact_mut(n)
        .enumerate()
        .for_each(|(b, plane)| {
            for i in 0..n {
                plane[i] = bytes[i * itemsize + b];
            }
        });
    out
}

/// Inverse byte-shuffle + XOR directly into `target` in parallel.
fn byte_unshuffle_xor_inplace(target: &mut [u8], shuffled_xor: &[u8], itemsize: usize) {
    if target.is_empty() {
        return;
    }
    if itemsize <= 1 {
        target
            .par_iter_mut()
            .zip(shuffled_xor.par_iter())
            .for_each(|(t, &x)| *t ^= x);
        return;
    }
    let n = target.len() / itemsize;
    target
        .par_chunks_exact_mut(itemsize)
        .enumerate()
        .for_each(|(i, dst)| {
            for b in 0..itemsize {
                dst[b] ^= shuffled_xor[b * n + i];
            }
        });
}

/// Apply sparse XOR `(indices, xor_bytes)` directly into `target`.
fn apply_sparse_xor_inplace(target: &mut [u8], indices: &[u32], xor_bytes: &[u8], itemsize: usize) {
    for (k, &idx) in indices.iter().enumerate() {
        let off = (idx as usize) * itemsize;
        let xoff = k * itemsize;
        for b in 0..itemsize {
            target[off + b] ^= xor_bytes[xoff + b];
        }
    }
}

/// Compute XOR delta between `old_data` and `new_data`, optionally applying `precision` tolerance
/// for floating-point variables without cumulative drift.
///
/// Returns `(encoding, nnz, effective_reconstructed_data, sparse_indices, delta_payload_bytes)`.
fn compute_delta(
    old_data: &VarData,
    new_data: &VarData,
    precision: Option<f64>,
) -> Result<(DeltaEncoding, usize, VarData, Vec<u32>, Vec<u8>), String> {
    if old_data.dtype_str() != new_data.dtype_str() || old_data.len() != new_data.len() {
        return Err("Variable dtype or length mismatch during delta computation".to_string());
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

    let old_bytes = old_data.to_le_bytes();
    let new_bytes = effective_new.to_le_bytes();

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
        return Ok((DeltaEncoding::Unchanged, 0, effective_new, Vec::new(), Vec::new()));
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
        Ok((DeltaEncoding::DenseXor, nnz, effective_new, Vec::new(), shuffled))
    }
}

/// Pure-Rust Zarr v3 sharded surface store.
pub struct SurfaceStore {
    root_dir: PathBuf,
    store: ReadableWritableListableStorage,
    manifest: StoreManifest,
    /// In-memory cache of the last saved interval's reconstructed state (for fast O(N) diffing).
    last_interval: Option<i64>,
    last_reconstructed: HashMap<String, VarData>,
    /// In-memory cache of the last saved ragged state for sparse per-face diffing.
    last_ragged_interval: Option<i64>,
    last_ragged: BTreeMap<String, RaggedFaceData>,
}

/// Create (or overwrite the metadata of) a Zarr v3 group at `path`.
pub(crate) fn ensure_group(store: &ReadableWritableListableStorage, path: &str) -> Result<(), String> {
    let group = GroupBuilder::new()
        .build(store.clone(), path)
        .map_err(|e| format!("Failed to build Zarr group {path}: {e}"))?;
    group
        .store_metadata()
        .map_err(|e| format!("Failed to write Zarr group metadata {path}: {e}"))?;
    Ok(())
}

/// Write `payload` as a single-chunk, Zstd-compressed Zarr v3 array at `path` (with dimension names and
/// `_ARRAY_DIMENSIONS` for xarray interoperability). Returns the compressed bytes on disk.
pub(crate) fn write_typed_array(
store: &ReadableWritableListableStorage,
root_dir: &Path,
path: &str,
payload: &VarPayload,
) -> Result<u64, String> {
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

    let array = builder
        .build(store.clone(), path)
        .map_err(|e| format!("Failed to build Zarr array {path}: {e}"))?;
    array
        .store_metadata()
        .map_err(|e| format!("Failed to store metadata for {path}: {e}"))?;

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
        .map_err(|e| format!("Failed to write chunk for {path}: {e}"))?;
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
) -> Result<VarData, String> {
    let array = Array::open(store.clone(), path)
        .map_err(|e| format!("Failed to open Zarr array {path}: {e}"))?;
    let total: usize = shape.iter().product();
    if total == 0 {
        return VarData::from_le_bytes(dtype, &[]);
    }
    let chunk_idx = vec![0u64; shape.len()];
    match dtype {
        "float64" => {
            let v: Vec<f64> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::F64(v))
        }
        "float32" => {
            let v: Vec<f32> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::F32(v))
        }
        "uint64" => {
            let v: Vec<u64> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::U64(v))
        }
        "int64" => {
            let v: Vec<i64> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::I64(v))
        }
        "uint32" => {
            let v: Vec<u32> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::U32(v))
        }
        "int32" => {
            let v: Vec<i32> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::I32(v))
        }
        "bool" => {
            let v: Vec<bool> = array
                .retrieve_chunk(&chunk_idx)
                .map_err(|e| format!("Failed to read {path}: {e}"))?;
            Ok(VarData::Bool(v.into_iter().map(u8::from).collect()))
        }
        other => Err(format!("Unsupported dtype {other} at {path}")),
    }
}

impl SurfaceStore {
    /// Open an existing `surface.zarr` store or create a new one.
    pub fn open_or_create(
        root_dir: impl AsRef<Path>,
        shard_size: Option<usize>,
        storage_precision: Option<f64>,
    ) -> Result<Self, String> {
        let root_dir = root_dir.as_ref().to_path_buf();
        fs::create_dir_all(&root_dir).map_err(|e| format!("Failed to create store dir: {e}"))?;

        let fs_store = FilesystemStore::new(&root_dir)
            .map_err(|e| format!("Failed to open FilesystemStore: {e}"))?;
        let store: ReadableWritableListableStorage = Arc::new(fs_store);

        let manifest_path = root_dir.join("cratermaker_index.json");
        let manifest = if manifest_path.exists() {
            let txt = fs::read_to_string(&manifest_path)
                .map_err(|e| format!("Failed to read manifest: {e}"))?;
            serde_json::from_str(&txt).map_err(|e| format!("Failed to parse manifest: {e}"))?
        } else {
            // Initialize Zarr v3 root group
            let mut root_group = GroupBuilder::new()
                .build(store.clone(), "/")
                .map_err(|e| format!("Failed to build root Zarr group: {e}"))?;
            root_group
                .attributes_mut()
                .insert("cratermaker_format".into(), serde_json::json!("zarr-sharded-xor-v1"));
            root_group
                .store_metadata()
                .map_err(|e| format!("Failed to write root Zarr metadata: {e}"))?;

            let m = StoreManifest {
                shard_size,
                storage_precision,
                ..StoreManifest::default()
            };
            Self::write_manifest_atomic(&root_dir, &m)?;
            m
        };

        Ok(Self {
            root_dir,
            store,
            manifest,
            last_interval: None,
            last_reconstructed: HashMap::new(),
            last_ragged_interval: None,
            last_ragged: BTreeMap::new(),
        })
    }

    pub fn root_dir(&self) -> &Path {
        &self.root_dir
    }

    fn write_manifest_atomic(root_dir: &Path, manifest: &StoreManifest) -> Result<(), String> {
        let target = root_dir.join("cratermaker_index.json");
        let tmp = root_dir.join(".cratermaker_index.json.tmp");
        let json =
            serde_json::to_string_pretty(manifest).map_err(|e| format!("Manifest serialize error: {e}"))?;
        fs::write(&tmp, json).map_err(|e| format!("Failed to write temp manifest: {e}"))?;
        fs::rename(&tmp, &target).map_err(|e| format!("Failed to rename manifest: {e}"))?;
        Ok(())
    }

    fn save_manifest(&self) -> Result<(), String> {
        Self::write_manifest_atomic(&self.root_dir, &self.manifest)
    }

    fn ensure_group(&self, path: &str) -> Result<(), String> {
        ensure_group(&self.store, path)
    }

    fn write_typed_array(&self, path: &str, payload: &VarPayload) -> Result<u64, String> {
        write_typed_array(&self.store, &self.root_dir, path, payload)
    }

    fn read_typed_array(&self, path: &str, schema: &VarSchema) -> Result<VarData, String> {
        read_typed_array(&self.store, path, &schema.dtype, &schema.shape)
    }

    fn write_u8_array(&self, path: &str, shape: &[u64], data: &[u8]) -> Result<u64, String> {
        let chunk_shape: Vec<u64> = shape.iter().map(|&s| s.max(1)).collect();
        let mut builder = ArrayBuilder::new(
            shape.to_vec(),
            chunk_shape,
            data_type::uint8(),
            FillValue::from(0u8),
        );
        builder.bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))]);
        let array = builder
            .build(self.store.clone(), path)
            .map_err(|e| format!("Failed to build u8 array {path}: {e}"))?;
        array
            .store_metadata()
            .map_err(|e| format!("Failed to store u8 metadata {path}: {e}"))?;
        if !data.is_empty() {
            let chunk_idx = vec![0u64; shape.len()];
            array
                .store_chunk(&chunk_idx, data)
                .map_err(|e| format!("Failed to store u8 chunk {path}: {e}"))?;
        }
        let disk_dir = self.root_dir.join(path.trim_start_matches('/'));
        Ok(dir_disk_bytes(&disk_dir))
    }

    fn read_u8_array(&self, path: &str, ndim: usize) -> Result<Vec<u8>, String> {
        let array = Array::open(self.store.clone(), path)
            .map_err(|e| format!("Failed to open u8 array {path}: {e}"))?;
        let chunk_idx = vec![0u64; ndim];
        array
            .retrieve_chunk(&chunk_idx)
            .map_err(|e| format!("Failed to read u8 chunk {path}: {e}"))
    }

    fn write_u32_array(&self, path: &str, data: &[u32]) -> Result<u64, String> {
        let shape = vec![data.len() as u64];
        let chunk_shape = vec![(data.len() as u64).max(1)];
        let mut builder = ArrayBuilder::new(
            shape,
            chunk_shape,
            data_type::uint32(),
            FillValue::from(0u32),
        );
        builder.bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))]);
        let array = builder
            .build(self.store.clone(), path)
            .map_err(|e| format!("Failed to build u32 array {path}: {e}"))?;
        array
            .store_metadata()
            .map_err(|e| format!("Failed to store u32 metadata {path}: {e}"))?;
        if !data.is_empty() {
            array
                .store_chunk(&[0u64], data)
                .map_err(|e| format!("Failed to store u32 chunk {path}: {e}"))?;
        }
        let disk_dir = self.root_dir.join(path.trim_start_matches('/'));
        Ok(dir_disk_bytes(&disk_dir))
    }

    fn read_u32_array(&self, path: &str) -> Result<Vec<u32>, String> {
        let array = Array::open(self.store.clone(), path)
            .map_err(|e| format!("Failed to open u32 array {path}: {e}"))?;
        array
            .retrieve_chunk(&[0u64])
            .map_err(|e| format!("Failed to read u32 chunk {path}: {e}"))
    }

    /// Save static variables (e.g. `is_local_face`, `is_local_node`) once in `/static/`.
    pub fn save_static(&mut self, vars: &BTreeMap<String, VarPayload>) -> Result<(), String> {
        if vars.is_empty() {
            return Ok(());
        }
        self.ensure_group("/static")?;
        for (name, payload) in vars {
            let path = format!("/static/{name}");
            self.write_typed_array(&path, payload)?;
            self.manifest.static_vars.insert(
                name.clone(),
                VarSchema {
                    dims: payload.dims.clone(),
                    shape: payload.shape.clone(),
                    dtype: payload.data.dtype_str().to_string(),
                    attrs: payload.attrs.clone(),
                },
            );
        }
        self.save_manifest()
    }

    /// Load static variables (or a subset of them).
    pub fn load_static(
        &self,
        var_names: Option<&[String]>,
    ) -> Result<BTreeMap<String, VarPayload>, String> {
        let mut out = BTreeMap::new();
        for (name, schema) in &self.manifest.static_vars {
            if let Some(filter) = var_names {
                if !filter.contains(name) {
                    continue;
                }
            }
            let path = format!("/static/{name}");
            let data = self.read_typed_array(&path, schema)?;
            out.insert(
                name.clone(),
                VarPayload {
                    dims: schema.dims.clone(),
                    shape: schema.shape.clone(),
                    attrs: schema.attrs.clone(),
                    data,
                },
            );
        }
        Ok(out)
    }

    /// Truncate all saved intervals strictly greater than `max_interval` (or `>= interval` if `inclusive`).
    pub fn truncate_from(&mut self, interval: i64) -> Result<(), String> {
        // Remove time variables >= interval
        self.manifest.time_variables.retain(|&iv, _| iv < interval);

        let mut new_shards = Vec::new();
        for mut shard in self.manifest.shards.drain(..) {
            if shard.keyframe_interval >= interval {
                // Entire shard is at or after `interval` -> remove its directory cleanly
                let shard_dir = self.root_dir.join("shards").join(&shard.shard_name);
                if shard_dir.exists() {
                    let _ = fs::remove_dir_all(&shard_dir);
                }
            } else {
                // Keep shard, remove any deltas >= interval
                let removed: Vec<i64> = shard
                    .intervals
                    .iter()
                    .copied()
                    .filter(|&iv| iv >= interval)
                    .collect();
                for iv in removed {
                    shard.deltas.remove(&iv);
                    let delta_dir = self
                        .root_dir
                        .join("shards")
                        .join(&shard.shard_name)
                        .join("deltas")
                        .join(format!("{iv:06}"));
                    if delta_dir.exists() {
                        let _ = fs::remove_dir_all(&delta_dir);
                    }
                }
                shard.intervals.retain(|&iv| iv < interval);
                new_shards.push(shard);
            }
        }
        self.manifest.shards = new_shards;
        self.manifest.has_latest_exact = false;
        self.last_interval = None;
        self.last_reconstructed.clear();
        self.truncate_ragged_from(interval)?;
        self.save_manifest()
    }

    fn truncate_ragged_from(&mut self, interval: i64) -> Result<(), String> {
        let mut new_rshards = Vec::new();
        for mut shard in self.manifest.ragged_shards.drain(..) {
            if shard.keyframe_interval >= interval {
                let shard_dir = self.root_dir.join("ragged_shards").join(&shard.shard_name);
                if shard_dir.exists() {
                    let _ = fs::remove_dir_all(&shard_dir);
                }
            } else {
                let removed: Vec<i64> = shard
                    .intervals
                    .iter()
                    .copied()
                    .filter(|&iv| iv >= interval)
                    .collect();
                for iv in removed {
                    shard.deltas.remove(&iv);
                    let delta_dir = self
                        .root_dir
                        .join("ragged_shards")
                        .join(&shard.shard_name)
                        .join("deltas")
                        .join(format!("{iv:06}"));
                    if delta_dir.exists() {
                        let _ = fs::remove_dir_all(&delta_dir);
                    }
                }
                shard.intervals.retain(|&iv| iv < interval);
                new_rshards.push(shard);
            }
        }
        self.manifest.ragged_shards = new_rshards;
        self.last_ragged_interval = None;
        self.last_ragged.clear();
        Ok(())
    }

    /// Save an interval's dynamic variables and optional scalar time variables.
    pub fn save_interval(
        &mut self,
        interval: i64,
        vars: &BTreeMap<String, VarPayload>,
        time_variables: &BTreeMap<String, f64>,
    ) -> Result<bool, String> {
        // If overwriting or rewinding to an existing/earlier interval, truncate cleanly first
        if let Some(&max_iv) = self.get_saved_interval_numbers().last() {
            if interval <= max_iv {
                self.truncate_from(interval)?;
            }
        }

        // Warm in-memory cache if reopening an existing store on disk
        if self.last_interval.is_none() {
            if let Some(last_shard) = self.manifest.shards.last() {
                if let Some(&prev_iv) = last_shard.intervals.last() {
                    let loaded = self.load_interval_raw(prev_iv, None, false)?;
                    self.last_reconstructed = loaded.into_iter().map(|(k, v)| (k, v.data)).collect();
                    self.last_interval = Some(prev_iv);
                }
            }
        }

        let new_schema: BTreeMap<String, VarSchema> = vars
            .iter()
            .map(|(k, v)| {
                (
                    k.clone(),
                    VarSchema {
                        dims: v.dims.clone(),
                        shape: v.shape.clone(),
                        dtype: v.data.dtype_str().to_string(),
                        attrs: v.attrs.clone(),
                    },
                )
            })
            .collect();

        // Decide whether to open a new keyframe shard
        let mut need_new_shard = self.manifest.shards.is_empty() || self.last_interval.is_none();
        if !need_new_shard {
            let active = self.manifest.shards.last().unwrap();
            if let Some(max_count) = self.manifest.shard_size {
                if active.intervals.len() >= max_count {
                    need_new_shard = true;
                }
            }
            if !need_new_shard && active.schema.len() != new_schema.len() {
                need_new_shard = true;
            }
            if !need_new_shard {
                for (k, ns) in &new_schema {
                    match active.schema.get(k) {
                        Some(os) if os.dtype == ns.dtype && os.shape == ns.shape => {}
                        _ => {
                            need_new_shard = true;
                            break;
                        }
                    }
                }
            }
            // Adaptive byte budget: start new shard if cumulative deltas already reached keyframe size
            if !need_new_shard
                && active.keyframe_bytes > 0
                && active.cum_delta_bytes >= active.keyframe_bytes
            {
                need_new_shard = true;
            }
        }

        let precision = self.manifest.storage_precision;

        if need_new_shard {
            self.ensure_group("/shards")?;
            let shard_name = format!("shard_{interval:06}");
            let shard_path = format!("/shards/{shard_name}");
            let kf_path = format!("{shard_path}/keyframe");
            let deltas_path = format!("{shard_path}/deltas");
            self.ensure_group(&shard_path)?;
            self.ensure_group(&kf_path)?;
            self.ensure_group(&deltas_path)?;

            let mut kf_bytes = 0u64;
            for (name, payload) in vars {
                let arr_path = format!("{kf_path}/{name}");
                kf_bytes += self.write_typed_array(&arr_path, payload)?;
            }

            self.manifest.shards.push(ShardEntry {
                shard_name,
                keyframe_interval: interval,
                intervals: vec![interval],
                schema: new_schema,
                keyframe_bytes: kf_bytes.max(1),
                cum_delta_bytes: 0,
                deltas: BTreeMap::new(),
            });

            self.last_reconstructed = vars
                .iter()
                .map(|(k, v)| (k.clone(), v.data.clone()))
                .collect();
            self.last_interval = Some(interval);
        } else {
            let shard_name = self.manifest.shards.last().unwrap().shard_name.clone();
            let delta_group = format!("/shards/{shard_name}/deltas/{interval:06}");
            self.ensure_group(&delta_group)?;

            let mut delta_meta_map = BTreeMap::new();
            let mut next_reconstructed = HashMap::with_capacity(vars.len());
            let mut step_bytes = 0u64;

            for (name, payload) in vars {
                let old_data = self
                    .last_reconstructed
                    .get(name)
                    .ok_or_else(|| format!("Missing cached state for variable {name}"))?;
                let (enc, nnz, eff_new, indices, delta_bytes) =
                    compute_delta(old_data, &payload.data, precision)?;
                let itemsize = payload.data.itemsize();

                match enc {
                    DeltaEncoding::Unchanged => {}
                    DeltaEncoding::SparseXor => {
                        let idx_path = format!("{delta_group}/{name}__idx");
                        let xor_path = format!("{delta_group}/{name}__xor");
                        step_bytes += self.write_u32_array(&idx_path, &indices)?;
                        step_bytes += self.write_u8_array(
                            &xor_path,
                            &[delta_bytes.len() as u64],
                            &delta_bytes,
                        )?;
                    }
                    DeltaEncoding::DenseXor => {
                        let xor_path = format!("{delta_group}/{name}__xor_shuf");
                        let n_elems = payload.data.len() as u64;
                        let shape = if itemsize > 1 {
                            vec![itemsize as u64, n_elems]
                        } else {
                            vec![n_elems]
                        };
                        step_bytes += self.write_u8_array(&xor_path, &shape, &delta_bytes)?;
                    }
                }

                delta_meta_map.insert(
                    name.clone(),
                    DeltaVarMeta {
                        encoding: enc,
                        nnz,
                        itemsize,
                    },
                );
                next_reconstructed.insert(name.clone(), eff_new);
            }

            let active = self.manifest.shards.last_mut().unwrap();
            active.intervals.push(interval);
            active.cum_delta_bytes += step_bytes;
            active.deltas.insert(interval, delta_meta_map);

            self.last_reconstructed = next_reconstructed;
            self.last_interval = Some(interval);
        }

        // If precision mode is enabled, also keep `/latest/` bit-exact for restarts
        if precision.is_some() {
            let latest_dir = self.root_dir.join("latest");
            if latest_dir.exists() {
                let _ = fs::remove_dir_all(&latest_dir);
            }
            self.ensure_group("/latest")?;
            for (name, payload) in vars {
                self.write_typed_array(&format!("/latest/{name}"), payload)?;
            }
            self.manifest.has_latest_exact = true;
        } else {
            self.manifest.has_latest_exact = false;
        }

        self.manifest
            .time_variables
            .insert(interval, time_variables.clone());
        self.save_manifest()?;
        Ok(need_new_shard)
    }

    /// Return sorted list of all saved interval numbers (metadata-only, O(1)).
    pub fn get_saved_interval_numbers(&self) -> Vec<i64> {
        let mut out = Vec::new();
        for shard in &self.manifest.shards {
            out.extend_from_slice(&shard.intervals);
        }
        out
    }

    /// Return time variables for a specific interval (or all intervals if `None`).
    pub fn get_time_variables(&self, interval: Option<i64>) -> BTreeMap<i64, BTreeMap<String, f64>> {
        match interval {
            Some(iv) => {
                let mut m = BTreeMap::new();
                if let Some(tv) = self.manifest.time_variables.get(&iv) {
                    m.insert(iv, tv.clone());
                }
                m
            }
            None => self.manifest.time_variables.clone(),
        }
    }

    fn find_shard(&self, interval: i64) -> Result<(&ShardEntry, usize), String> {
        for shard in &self.manifest.shards {
            if let Some(pos) = shard.intervals.iter().position(|&iv| iv == interval) {
                return Ok((shard, pos));
            }
        }
        Err(format!("Interval {interval} not found in SurfaceStore"))
    }

    fn load_interval_raw(
        &self,
        interval: i64,
        var_names: Option<&[String]>,
        allow_latest_exact: bool,
    ) -> Result<BTreeMap<String, VarPayload>, String> {
        let (shard, pos) = self.find_shard(interval)?;

        // If this is the most recent interval and `/latest/` exact snapshot exists, read it directly
        let is_latest = self
            .manifest
            .shards
            .last()
            .and_then(|s| s.intervals.last())
            .copied()
            == Some(interval);

        if allow_latest_exact && is_latest && self.manifest.has_latest_exact {
            let mut out = BTreeMap::new();
            for (name, schema) in &shard.schema {
                if let Some(filter) = var_names {
                    if !filter.contains(name) {
                        continue;
                    }
                }
                let data = self.read_typed_array(&format!("/latest/{name}"), schema)?;
                out.insert(
                    name.clone(),
                    VarPayload {
                        dims: schema.dims.clone(),
                        shape: schema.shape.clone(),
                        attrs: schema.attrs.clone(),
                        data,
                    },
                );
            }
            return Ok(out);
        }

        // Load requested variables from the shard's keyframe
        let kf_prefix = format!("/shards/{}/keyframe", shard.shard_name);
        let mut byte_buffers: BTreeMap<String, Vec<u8>> = BTreeMap::new();
        let mut selected_schemas: BTreeMap<String, &VarSchema> = BTreeMap::new();

        for (name, schema) in &shard.schema {
            if let Some(filter) = var_names {
                if !filter.contains(name) {
                    continue;
                }
            }
            let data = self.read_typed_array(&format!("{kf_prefix}/{name}"), schema)?;
            byte_buffers.insert(name.clone(), data.to_le_bytes());
            selected_schemas.insert(name.clone(), schema);
        }

        // Replay deltas 1..=pos only for the requested variables
        for &step_iv in &shard.intervals[1..=pos] {
            let delta_group = format!("/shards/{}/deltas/{step_iv:06}", shard.shard_name);
            let dmap = shard
                .deltas
                .get(&step_iv)
                .ok_or_else(|| format!("Missing delta metadata for interval {step_iv}"))?;
            for (name, buf) in &mut byte_buffers {
                let dmeta = dmap
                    .get(name)
                    .ok_or_else(|| format!("Missing delta var {name} at interval {step_iv}"))?;
                self.apply_delta_to_bytes(&delta_group, name, dmeta, buf)?;
            }
        }

        let mut out = BTreeMap::new();
        for (name, buf) in byte_buffers {
            let schema = selected_schemas[&name];
            let data = VarData::from_le_bytes(&schema.dtype, &buf)?;
            out.insert(
                name,
                VarPayload {
                    dims: schema.dims.clone(),
                    shape: schema.shape.clone(),
                    attrs: schema.attrs.clone(),
                    data,
                },
            );
        }
        Ok(out)
    }

    fn apply_delta_to_bytes(
        &self,
        delta_group: &str,
        name: &str,
        dmeta: &DeltaVarMeta,
        buf: &mut [u8],
    ) -> Result<(), String> {
        match dmeta.encoding {
            DeltaEncoding::Unchanged => Ok(()),
            DeltaEncoding::SparseXor => {
                let indices = self.read_u32_array(&format!("{delta_group}/{name}__idx"))?;
                let xor_bytes = self.read_u8_array(&format!("{delta_group}/{name}__xor"), 1)?;
                apply_sparse_xor_inplace(buf, &indices, &xor_bytes, dmeta.itemsize);
                Ok(())
            }
            DeltaEncoding::DenseXor => {
                let ndim = if dmeta.itemsize > 1 { 2 } else { 1 };
                let shuf = self.read_u8_array(&format!("{delta_group}/{name}__xor_shuf"), ndim)?;
                byte_unshuffle_xor_inplace(buf, &shuf, dmeta.itemsize);
                Ok(())
            }
        }
    }

    /// Random-access load of an interval (optionally lazy-loading only `var_names` and/or static vars).
    pub fn load_interval(
        &self,
        interval: i64,
        var_names: Option<&[String]>,
        include_static: bool,
    ) -> Result<BTreeMap<String, VarPayload>, String> {
        let mut out = self.load_interval_raw(interval, var_names, true)?;
        if include_static {
            let statics = self.load_static(var_names)?;
            for (k, v) in statics {
                out.entry(k).or_insert(v);
            }
        }
        Ok(out)
    }

    /// Step an in-memory state from `from_interval` to `to_interval` (optimized for ±1 stepping in `show3d()`).
    pub fn step_interval(
        &self,
        from_interval: i64,
        to_interval: i64,
        current_state: &BTreeMap<String, VarPayload>,
        var_names: Option<&[String]>,
    ) -> Result<BTreeMap<String, VarPayload>, String> {
        if from_interval == to_interval {
            return Ok(current_state.clone());
        }

        let (shard_from, pos_from) = self.find_shard(from_interval)?;
        let (shard_to, pos_to) = self.find_shard(to_interval)?;

        // Fast path: adjacent intervals within the same shard (and not stepping off `/latest/` exact in precision mode)
        let is_adjacent =
            shard_from.shard_name == shard_to.shard_name && pos_from.abs_diff(pos_to) == 1;
        let can_xor_step = is_adjacent && self.manifest.storage_precision.is_none();

        if can_xor_step {
            let delta_iv = if pos_to > pos_from {
                to_interval
            } else {
                from_interval
            };
            let delta_group = format!("/shards/{}/deltas/{delta_iv:06}", shard_from.shard_name);
            let dmap = shard_from
                .deltas
                .get(&delta_iv)
                .ok_or_else(|| format!("Missing delta metadata for interval {delta_iv}"))?;

            let mut out = BTreeMap::new();
            for (name, schema) in &shard_to.schema {
                if let Some(filter) = var_names {
                    if !filter.contains(name) {
                        continue;
                    }
                }
                if let Some(cur_payload) = current_state.get(name) {
                    let mut buf = cur_payload.data.to_le_bytes();
                    let dmeta = dmap
                        .get(name)
                        .ok_or_else(|| format!("Missing delta var {name} at interval {delta_iv}"))?;
                    self.apply_delta_to_bytes(&delta_group, name, dmeta, &mut buf)?;
                    let data = VarData::from_le_bytes(&schema.dtype, &buf)?;
                    out.insert(
                        name.clone(),
                        VarPayload {
                            dims: schema.dims.clone(),
                            shape: schema.shape.clone(),
                            attrs: schema.attrs.clone(),
                            data,
                        },
                    );
                } else {
                    // Variable wasn't in current_state -> fall back to loading it cleanly
                    let loaded = self.load_interval_raw(to_interval, Some(&[name.clone()]), true)?;
                    if let Some(p) = loaded.into_iter().next() {
                        out.insert(p.0, p.1);
                    }
                }
            }
            return Ok(out);
        }

        // Crossing shard boundary or non-adjacent -> load directly from target shard
        self.load_interval_raw(to_interval, var_names, true)
    }

    // ---- Ragged per-face dataset persistence (`ragged_shards/`) ----

    fn write_ragged_col(&self, path: &str, col: &RaggedCol) -> Result<u64, String> {
        let data = match col {
            RaggedCol::F64(v) => VarData::F64(v.clone()),
            RaggedCol::F32(v) => VarData::F32(v.clone()),
            RaggedCol::U64(v) => VarData::U64(v.clone()),
            RaggedCol::I64(v) => VarData::I64(v.clone()),
            RaggedCol::U32(v) => VarData::U32(v.clone()),
            RaggedCol::I32(v) => VarData::I32(v.clone()),
            RaggedCol::Bool(v) => VarData::Bool(v.clone()),
        };
        let payload = VarPayload {
            dims: vec!["n_elem".to_string()],
            shape: vec![col.len()],
            attrs: serde_json::Map::new(),
            data,
        };
        self.write_typed_array(path, &payload)
    }

    fn read_ragged_col(&self, path: &str, dtype: RaggedDtype) -> Result<RaggedCol, String> {
        let array = Array::open(self.store.clone(), path)
            .map_err(|e| format!("Failed to open ragged Zarr array {path}: {e}"))?;
        let shape = array.shape();
        if shape.is_empty() || shape[0] == 0 {
            return Ok(RaggedCol::new_empty(dtype));
        }
        let schema = VarSchema {
            dims: vec!["n_elem".to_string()],
            shape: vec![shape[0] as usize],
            dtype: dtype.as_str().to_string(),
            attrs: serde_json::Map::new(),
        };
        let vd = self.read_typed_array(path, &schema)?;
        Ok(match vd {
            VarData::F64(v) => RaggedCol::F64(v),
            VarData::F32(v) => RaggedCol::F32(v),
            VarData::U64(v) => RaggedCol::U64(v),
            VarData::I64(v) => RaggedCol::I64(v),
            VarData::U32(v) => RaggedCol::U32(v),
            VarData::I32(v) => RaggedCol::I32(v),
            VarData::Bool(v) => RaggedCol::Bool(v),
        })
    }

    fn write_ragged_csr(&self, group_path: &str, csr: &RaggedCsr) -> Result<(), String> {
        self.ensure_group(group_path)?;
        self.write_ragged_col(
            &format!("{group_path}/outer_offsets"),
            &RaggedCol::U64(csr.outer_offsets.clone()),
        )?;
        for (k, col) in &csr.outer_cols {
            self.write_ragged_col(&format!("{group_path}/outer__{k}"), col)?;
        }
        if let Some(ioff) = &csr.inner_offsets {
            self.write_ragged_col(
                &format!("{group_path}/inner_offsets"),
                &RaggedCol::U64(ioff.clone()),
            )?;
            for (k, col) in &csr.inner_cols {
                self.write_ragged_col(&format!("{group_path}/inner__{k}"), col)?;
            }
        }
        Ok(())
    }

    fn read_ragged_csr(
        &self,
        group_path: &str,
        meta: &RaggedDatasetMeta,
        n_face: usize,
    ) -> Result<RaggedCsr, String> {
        let outer_offsets = match self.read_ragged_col(&format!("{group_path}/outer_offsets"), RaggedDtype::U64)? {
            RaggedCol::U64(v) => v,
            _ => unreachable!(),
        };
        let mut outer_cols = BTreeMap::new();
        let mut inner_offsets = None;
        let mut inner_cols = BTreeMap::new();

        match &meta.schema {
            RaggedSchema::Scalar { dtype } => {
                let c = self.read_ragged_col(&format!("{group_path}/outer__values"), *dtype)?;
                outer_cols.insert("values".to_string(), c);
            }
            RaggedSchema::Record { fields } => {
                for (k, &dt) in fields {
                    let c = self.read_ragged_col(&format!("{group_path}/outer__{k}"), dt)?;
                    outer_cols.insert(k.clone(), c);
                }
            }
            RaggedSchema::NestedRecord {
                outer_fields,
                inner_fields,
                ..
            } => {
                for (k, &dt) in outer_fields {
                    let c = self.read_ragged_col(&format!("{group_path}/outer__{k}"), dt)?;
                    outer_cols.insert(k.clone(), c);
                }
                let ioff = match self.read_ragged_col(&format!("{group_path}/inner_offsets"), RaggedDtype::U64)? {
                    RaggedCol::U64(v) => v,
                    _ => unreachable!(),
                };
                inner_offsets = Some(ioff);
                for (k, &dt) in inner_fields {
                    let c = self.read_ragged_col(&format!("{group_path}/inner__{k}"), dt)?;
                    inner_cols.insert(k.clone(), c);
                }
            }
        }

        Ok(RaggedCsr {
            schema: meta.schema.clone(),
            n_face,
            attrs: meta.attrs.clone(),
            outer_offsets,
            outer_cols,
            inner_offsets,
            inner_cols,
        })
    }

    /// Save all attached ragged per-face datasets for `interval` using sharded keyframes + sparse per-face CSR deltas.
    pub fn save_ragged_interval(
        &mut self,
        interval: i64,
        ragged_map: &BTreeMap<String, RaggedFaceData>,
    ) -> Result<(), String> {
        if ragged_map.is_empty() {
            return Ok(());
        }
        // If overwriting/rewinding an earlier ragged interval, truncate cleanly
        if let Some(last_iv) = self
            .manifest
            .ragged_shards
            .last()
            .and_then(|s| s.intervals.last())
            .copied()
        {
            if interval <= last_iv {
                self.truncate_ragged_from(interval)?;
            }
        }

        // Warm cache on reopen
        if self.last_ragged_interval.is_none() {
            if let Some(last_iv) = self
                .manifest
                .ragged_shards
                .last()
                .and_then(|s| s.intervals.last())
                .copied()
            {
                let loaded = self.load_ragged_interval(last_iv, None)?;
                self.last_ragged = loaded;
                self.last_ragged_interval = Some(last_iv);
            }
        }

        let new_datasets: BTreeMap<String, RaggedDatasetMeta> = ragged_map
            .iter()
            .map(|(k, v)| {
                (
                    k.clone(),
                    RaggedDatasetMeta {
                        schema: v.schema(),
                        n_face: v.n_face(),
                        attrs: v.attrs().clone(),
                    },
                )
            })
            .collect();

        let mut need_new_shard =
            self.manifest.ragged_shards.is_empty() || self.last_ragged_interval.is_none();
        if !need_new_shard {
            let active = self.manifest.ragged_shards.last().unwrap();
            if let Some(sz) = self.manifest.shard_size {
                if active.intervals.len() >= sz {
                    need_new_shard = true;
                }
            }
            if !need_new_shard && active.datasets.len() != new_datasets.len() {
                need_new_shard = true;
            }
            if !need_new_shard {
                for (k, nd) in &new_datasets {
                    match active.datasets.get(k) {
                        Some(od) if od.schema == nd.schema && od.n_face == nd.n_face => {}
                        _ => {
                            need_new_shard = true;
                            break;
                        }
                    }
                }
            }
        }

        if need_new_shard {
            self.ensure_group("/ragged_shards")?;
            let shard_name = format!("ragged_shard_{interval:06}");
            let shard_path = format!("/ragged_shards/{shard_name}");
            let kf_path = format!("{shard_path}/keyframe");
            let deltas_path = format!("{shard_path}/deltas");
            self.ensure_group(&shard_path)?;
            self.ensure_group(&kf_path)?;
            self.ensure_group(&deltas_path)?;

            for (name, rdata) in ragged_map {
                let csr = rdata.to_csr(None)?;
                self.write_ragged_csr(&format!("{kf_path}/{name}"), &csr)?;
            }

            self.manifest.ragged_shards.push(RaggedShardEntry {
                shard_name,
                keyframe_interval: interval,
                intervals: vec![interval],
                datasets: new_datasets,
                deltas: BTreeMap::new(),
            });
        } else {
            let shard_name = self.manifest.ragged_shards.last().unwrap().shard_name.clone();
            let delta_group = format!("/ragged_shards/{shard_name}/deltas/{interval:06}");
            let mut delta_counts = BTreeMap::new();
            let mut created_delta_group = false;

            for (name, rdata) in ragged_map {
                let prev = self
                    .last_ragged
                    .get(name)
                    .ok_or_else(|| format!("Missing cached ragged dataset '{name}'"))?;
                let changed = rdata.diff_faces(prev)?;
                delta_counts.insert(name.clone(), changed.len());
                if !changed.is_empty() {
                    if !created_delta_group {
                        self.ensure_group(&delta_group)?;
                        created_delta_group = true;
                    }
                    let var_grp = format!("{delta_group}/{name}");
                    self.ensure_group(&var_grp)?;
                    self.write_u32_array(&format!("{var_grp}/face_ids"), &changed)?;
                    let idx_i64: Vec<i64> = changed.iter().map(|&x| x as i64).collect();
                    let patch_csr = rdata.to_csr(Some(&idx_i64))?;
                    self.write_ragged_csr(&format!("{var_grp}/patch"), &patch_csr)?;
                }
            }

            let active = self.manifest.ragged_shards.last_mut().unwrap();
            active.intervals.push(interval);
            active.deltas.insert(interval, delta_counts);
            // Refresh attrs (e.g. if a PopulationRegistry grew during the run)
            for (k, nd) in new_datasets {
                active.datasets.insert(k, nd);
            }
        }

        self.last_ragged = ragged_map.clone();
        self.last_ragged_interval = Some(interval);
        self.save_manifest()
    }

    /// List ragged dataset names saved at `interval`.
    pub fn list_ragged_names(&self, interval: i64) -> Vec<String> {
        self.manifest
            .ragged_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
            .map(|s| s.datasets.keys().cloned().collect())
            .unwrap_or_default()
    }

    /// Reconstruct ragged per-face datasets at `interval` (optionally filtering by `names`).
    pub fn load_ragged_interval(
        &self,
        interval: i64,
        names: Option<&[String]>,
    ) -> Result<BTreeMap<String, RaggedFaceData>, String> {
        let Some(shard) = self
            .manifest
            .ragged_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
        else {
            return Ok(BTreeMap::new());
        };
        let pos = shard.intervals.iter().position(|&iv| iv == interval).unwrap();
        let kf_prefix = format!("/ragged_shards/{}/keyframe", shard.shard_name);

        let mut out = BTreeMap::new();
        for (name, meta) in &shard.datasets {
            if let Some(filter) = names {
                if !filter.contains(name) {
                    continue;
                }
            }
            let kf_csr = self.read_ragged_csr(&format!("{kf_prefix}/{name}"), meta, meta.n_face)?;
            let mut rdata = RaggedFaceData::from_csr(&kf_csr)?;

            for &step_iv in &shard.intervals[1..=pos] {
                let n_changed = shard
                    .deltas
                    .get(&step_iv)
                    .and_then(|m| m.get(name))
                    .copied()
                    .unwrap_or(0);
                if n_changed == 0 {
                    continue;
                }
                let var_grp = format!("/ragged_shards/{}/deltas/{step_iv:06}/{name}", shard.shard_name);
                let face_ids = self.read_u32_array(&format!("{var_grp}/face_ids"))?;
                let patch_csr =
                    self.read_ragged_csr(&format!("{var_grp}/patch"), meta, face_ids.len())?;
                rdata.apply_patch(&face_ids, &patch_csr)?;
            }
            out.insert(name.clone(), rdata);
        }
        Ok(out)
    }
}

fn dir_disk_bytes(dir: &Path) -> u64 {
    let mut total = 0u64;
    if let Ok(entries) = fs::read_dir(dir) {
        for entry in entries.flatten() {
            let p = entry.path();
            if p.is_dir() {
                total += dir_disk_bytes(&p);
            } else if let Ok(meta) = p.metadata() {
                total += meta.len();
            }
        }
    }
    total
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_store_dir(tag: &str) -> PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("cratermaker_zarr_test_{tag}_{nanos}"))
    }

    fn make_f64(dims: &[&str], shape: &[usize], data: Vec<f64>) -> VarPayload {
        VarPayload {
            dims: dims.iter().map(|s| s.to_string()).collect(),
            shape: shape.to_vec(),
            attrs: serde_json::Map::new(),
            data: VarData::F64(data),
        }
    }

    fn make_u64(dims: &[&str], shape: &[usize], data: Vec<u64>) -> VarPayload {
        VarPayload {
            dims: dims.iter().map(|s| s.to_string()).collect(),
            shape: shape.to_vec(),
            attrs: serde_json::Map::new(),
            data: VarData::U64(data),
        }
    }

    #[test]
    fn test_bit_exact_dense_sparse_unchanged_and_roundtrip_step() {
        let dir = temp_store_dir("bit_exact");
        let mut store = SurfaceStore::open_or_create(&dir, Some(4), None).unwrap();

        let n = 1000usize;
        let mut elev = vec![0.0f64; n];
        let mut tags = vec![0u64; n * 8];
        let mut history: Vec<(Vec<f64>, Vec<u64>)> = Vec::new();

        // Save static mask
        let mut statics = BTreeMap::new();
        statics.insert(
            "is_local_face".to_string(),
            VarPayload {
                dims: vec!["n_face".to_string()],
                shape: vec![n],
                attrs: serde_json::Map::new(),
                data: VarData::Bool((0..n).map(|i| u8::from(i < 500)).collect()),
            },
        );
        store.save_static(&statics).unwrap();

        for iv in 0..10i64 {
            if iv == 1 || iv == 2 {
                // Dense diffusion nudge (100% changed)
                for (i, x) in elev.iter_mut().enumerate() {
                    *x += 1e-5 * ((i as f64 + iv as f64).sin());
                }
            } else if iv == 3 {
                // Sparse crater (2% changed)
                for i in 10..30 {
                    elev[i] -= 12.3456789;
                    tags[i * 8] = 42;
                }
            } else if iv == 4 {
                // Unchanged interval!
            } else if iv > 4 {
                // Mix of dense + sparse across second/third shard
                for (i, x) in elev.iter_mut().enumerate() {
                    *x += 1e-6 * (i as f64);
                }
                tags[(iv as usize) * 8] = iv as u64;
            }
            history.push((elev.clone(), tags.clone()));

            let mut vars = BTreeMap::new();
            vars.insert("face_elevation".into(), make_f64(&["n_face"], &[n], elev.clone()));
            vars.insert("crater_id".into(), make_u64(&["n_face", "layer"], &[n, 8], tags.clone()));
            let mut tv = BTreeMap::new();
            tv.insert("time".into(), 3800.0 - iv as f64 * 10.0);
            store.save_interval(iv, &vars, &tv).unwrap();
        }

        // Reopen from disk to verify persistence
        let reopened = SurfaceStore::open_or_create(&dir, Some(4), None).unwrap();
        assert_eq!(reopened.get_saved_interval_numbers(), (0..10).collect::<Vec<_>>());

        // Random access bit-exact check + static var check
        for iv in 0..10i64 {
            let loaded = reopened.load_interval(iv, None, true).unwrap();
            assert_eq!(loaded["face_elevation"].data, VarData::F64(history[iv as usize].0.clone()));
            assert_eq!(loaded["crater_id"].data, VarData::U64(history[iv as usize].1.clone()));
            assert!(loaded.contains_key("is_local_face"));
        }

        // Lazy single-variable load
        let lazy = reopened
            .load_interval(7, Some(&["face_elevation".to_string()]), false)
            .unwrap();
        assert_eq!(lazy.len(), 1);
        assert_eq!(lazy["face_elevation"].data, VarData::F64(history[7].0.clone()));

        // Bidirectional forward + backward stepping (show3d)
        let filter = vec!["face_elevation".to_string()];
        let mut cur = reopened.load_interval(0, Some(&filter), false).unwrap();
        for iv in 0..9i64 {
            cur = reopened.step_interval(iv, iv + 1, &cur, Some(&filter)).unwrap();
            assert_eq!(cur["face_elevation"].data, VarData::F64(history[(iv + 1) as usize].0.clone()));
        }
        for iv in (1..10i64).rev() {
            cur = reopened.step_interval(iv, iv - 1, &cur, Some(&filter)).unwrap();
            assert_eq!(cur["face_elevation"].data, VarData::F64(history[(iv - 1) as usize].0.clone()));
        }

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_precision_mode_and_truncate() {
        let dir = temp_store_dir("precision");
        let mut store = SurfaceStore::open_or_create(&dir, Some(5), Some(1e-3)).unwrap();

        let n = 500usize;
        let mut elev = vec![100.0f64; n];
        let mut exact_history = Vec::new();

        for iv in 0..6i64 {
            // Tiny 1e-5 diffusion everywhere + 10m crater at face 5 on iv 2
            for x in &mut elev {
                *x += 1e-5;
            }
            if iv == 2 {
                elev[5] -= 10.0;
            }
            exact_history.push(elev.clone());
            let mut vars = BTreeMap::new();
            vars.insert("face_elevation".into(), make_f64(&["n_face"], &[n], elev.clone()));
            store.save_interval(iv, &vars, &BTreeMap::new()).unwrap();
        }

        // Keyframe (0) and latest (5) MUST be strictly bit-identical!
        let l0 = store.load_interval(0, None, false).unwrap();
        let l5 = store.load_interval(5, None, false).unwrap();
        assert_eq!(l0["face_elevation"].data, VarData::F64(exact_history[0].clone()));
        assert_eq!(l5["face_elevation"].data, VarData::F64(exact_history[5].clone()));

        // Intermediate interval 2 must be within tolerance (< 1e-3) and exact at face 5!
        let l2 = store.load_interval(2, None, false).unwrap();
        if let VarData::F64(v2) = &l2["face_elevation"].data {
            assert_eq!(v2[5], exact_history[2][5]);
            for i in 0..n {
                assert!((v2[i] - exact_history[2][i]).abs() < 1e-3);
            }
        } else {
            panic!("Expected F64");
        }

        // Truncate back to interval 2 and overwrite interval 3
        let mut vars3 = BTreeMap::new();
        vars3.insert("face_elevation".into(), make_f64(&["n_face"], &[n], vec![999.0; n]));
        store.save_interval(3, &vars3, &BTreeMap::new()).unwrap();
        assert_eq!(store.get_saved_interval_numbers(), vec![0, 1, 2, 3]);
        let l3 = store.load_interval(3, None, false).unwrap();
        assert_eq!(l3["face_elevation"].data, VarData::F64(vec![999.0; n]));

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_ragged_sharded_persistence_and_truncate() {
        use crate::surface::ragged::{RaggedCol, RaggedDtype, RaggedFaceData};

        let dir = temp_store_dir("ragged");
        let mut store = SurfaceStore::open_or_create(&dir, Some(3), None).unwrap();

        let n = 64usize;
        let mut cid = RaggedFaceData::new_scalar(n, RaggedDtype::U64, serde_json::Map::new());
        let mut strat_attrs = serde_json::Map::new();
        strat_attrs.insert(
            "registry".into(),
            serde_json::json!({"materials": ["mare", "anorthosite"]}),
        );
        let mut outer_schema = BTreeMap::new();
        outer_schema.insert("thickness_m".into(), RaggedDtype::F64);
        let mut inner_schema = BTreeMap::new();
        inner_schema.insert("pop_id".into(), RaggedDtype::U32);
        inner_schema.insert("volume_m3".into(), RaggedDtype::F64);
        let mut strat = RaggedFaceData::new_nested(
            n,
            outer_schema,
            "populations".into(),
            inner_schema,
            strat_attrs,
        );

        let mut cid_history = Vec::new();
        let mut strat_history = Vec::new();

        for iv in 0..7i64 {
            // Add > 8 overlapping crater IDs on face 0 over time, plus sparse changes
            cid.push_u64(&[0, (iv + 1) % (n as i64)], (iv as u64 + 1) * 10)
                .unwrap();
            if iv == 3 {
                cid.push_u64(&[0], 101).unwrap();
                cid.push_u64(&[0], 102).unwrap();
                cid.push_u64(&[0], 103).unwrap();
                cid.push_u64(&[0], 104).unwrap();
                cid.push_u64(&[0], 105).unwrap();
            }
            if iv == 5 {
                cid.remove_u64(&[20], Some(&[0])).unwrap();
            }

            // Update nested stratigraphy on face (iv % 4)
            let face = (iv as usize) % 4;
            let mut outer = BTreeMap::new();
            outer.insert(
                "thickness_m".into(),
                RaggedCol::F64(vec![1.5 + iv as f64, 0.25]),
            );
            let mut inner = BTreeMap::new();
            inner.insert("pop_id".into(), RaggedCol::U32(vec![0, 1, 0]));
            inner.insert("volume_m3".into(), RaggedCol::F64(vec![10.0, 2.0, 5.0]));
            strat
                .set_face_nested(face, outer, vec![0, 2, 3], inner)
                .unwrap();

            cid_history.push(cid.to_csr(None).unwrap());
            strat_history.push(strat.to_csr(None).unwrap());

            let mut vars = BTreeMap::new();
            vars.insert("face_elevation".into(), make_f64(&["n_face"], &[n], vec![iv as f64; n]));
            store.save_interval(iv, &vars, &BTreeMap::new()).unwrap();

            let mut ragged = BTreeMap::new();
            ragged.insert("crater_id".into(), cid.clone());
            ragged.insert("stratigraphy".into(), strat.clone());
            store.save_ragged_interval(iv, &ragged).unwrap();
        }

        // Reopen from disk and verify every interval bit-exact
        let reopened = SurfaceStore::open_or_create(&dir, Some(3), None).unwrap();
        assert_eq!(
            reopened.list_ragged_names(6),
            vec!["crater_id".to_string(), "stratigraphy".to_string()]
        );
        for iv in 0..7i64 {
            let loaded = reopened.load_ragged_interval(iv, None).unwrap();
            assert_eq!(loaded["crater_id"].to_csr(None).unwrap(), cid_history[iv as usize]);
            assert_eq!(
                loaded["stratigraphy"].to_csr(None).unwrap(),
                strat_history[iv as usize]
            );
            assert_eq!(
                loaded["stratigraphy"].attrs().get("registry").unwrap()["materials"][1],
                "anorthosite"
            );
        }

        // Verify > 8 tags survived on face 0 at interval 6
        let last = reopened
            .load_ragged_interval(6, Some(&["crater_id".to_string()]))
            .unwrap();
        let csr = last["crater_id"].to_csr(Some(&[0])).unwrap();
        assert_eq!(csr.outer_offsets, vec![0, 11]);

        // Verify truncate_from cleans up ragged shards too
        let mut store2 = SurfaceStore::open_or_create(&dir, Some(3), None).unwrap();
        let mut vars2 = BTreeMap::new();
        vars2.insert("face_elevation".into(), make_f64(&["n_face"], &[n], vec![42.0; n]));
        store2.save_interval(2, &vars2, &BTreeMap::new()).unwrap();
        let mut ragged2 = BTreeMap::new();
        ragged2.insert("crater_id".into(), RaggedFaceData::from_csr(&cid_history[2]).unwrap());
        store2.save_ragged_interval(2, &ragged2).unwrap();

        let reloaded2 = store2
            .load_ragged_interval(2, Some(&["crater_id".to_string()]))
            .unwrap();
        assert_eq!(reloaded2["crater_id"].to_csr(None).unwrap(), cid_history[2]);
        assert!(store2.load_ragged_interval(4, None).unwrap().is_empty());

        let _ = fs::remove_dir_all(&dir);
    }
}
