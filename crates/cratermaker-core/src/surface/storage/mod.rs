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

mod codec;

pub use codec::{VarData, VarDataRef, VarPayload, VarPayloadRef};
pub(crate) use codec::{ensure_group, read_typed_array, write_typed_array};

use crate::storage_common::{
    apply_sparse_xor_inplace, byte_unshuffle_xor_inplace, dir_disk_bytes, query_time_variables,
    read_json_if_exists, write_json_atomic,
};
use crate::surface::ragged::{RaggedCol, RaggedCsr, RaggedDtype, RaggedFaceData, RaggedSchema};
use crate::{CratermakerError, Result};
use codec::{
    DeltaEncoding, DeltaVarMeta, RaggedDatasetMeta, RaggedShardEntry, ShardEntry, StoreManifest,
    VarSchema, ZSTD_LEVEL, compute_delta_in_place, write_typed_array_ref,
};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use zarrs::array::codec::ZstdCodec;
use zarrs::array::{Array, ArrayBuilder, FillValue, data_type};
use zarrs::filesystem::FilesystemStore;
use zarrs::group::GroupBuilder;
use zarrs::storage::ReadableWritableListableStorage;

/// Zero-clone input source for ragged per-face persistence in [`SurfaceStore`].
#[derive(Clone, Copy)]
pub enum RaggedInput<'a> {
    FaceData(&'a RaggedFaceData),
    Composition(&'a crate::subsurface::CompositionStack),
}

impl RaggedInput<'_> {
    fn meta_and_mode(self) -> (RaggedDatasetMeta, bool) {
        match self {
            RaggedInput::FaceData(r) => (
                RaggedDatasetMeta {
                    schema: r.schema(),
                    n_face: r.n_face(),
                    attrs: r.attrs().clone(),
                },
                false,
            ),
            RaggedInput::Composition(c) => {
                let has_ages = c.has_any_ages();
                (
                    RaggedDatasetMeta {
                        schema: c.ragged_schema(&[], has_ages),
                        n_face: c.n_face,
                        attrs: c.metadata_attrs(),
                    },
                    has_ages,
                )
            }
        }
    }

    fn face_hashes(self, has_ages: bool) -> Vec<u128> {
        match self {
            RaggedInput::FaceData(r) => r.face_hashes(),
            RaggedInput::Composition(c) => c.ragged_face_hashes(&[], has_ages),
        }
    }

    fn to_full_csr(self, has_ages: bool) -> Result<RaggedCsr> {
        match self {
            RaggedInput::FaceData(r) => r.to_csr(None),
            RaggedInput::Composition(c) => {
                Ok(c.to_csr_with_mode(&[], serde_json::Map::new(), has_ages))
            }
        }
    }

    fn to_subset_csr(self, indices: &[usize], has_ages: bool) -> Result<RaggedCsr> {
        match self {
            RaggedInput::FaceData(r) => r.to_csr(Some(indices)),
            RaggedInput::Composition(c) => {
                c.to_csr_subset(indices, &[], serde_json::Map::new(), has_ages)
            }
        }
    }
}

/// Pure-Rust Zarr v3 sharded surface store.
pub struct SurfaceStore {
    root_dir: PathBuf,
    store: ReadableWritableListableStorage,
    manifest: StoreManifest,
    /// In-memory cache of static variables to skip redundant rewrites after interval 0.
    last_static: HashMap<String, VarData>,
    /// In-memory cache of the last saved interval's reconstructed state (for fast O(N) diffing).
    last_interval: Option<i64>,
    last_reconstructed: HashMap<String, VarData>,
    /// In-memory cache of per-face 128-bit hashes for sparse ragged diffing without deep-cloning stacks.
    last_ragged_interval: Option<i64>,
    last_ragged_hashes: BTreeMap<String, Vec<u128>>,
}

impl SurfaceStore {
    /// Open an existing `surface.zarr` store or create a new one.
    pub fn open_or_create(
        root_dir: impl AsRef<Path>,
        shard_size: Option<usize>,
        storage_precision: Option<f64>,
    ) -> Result<Self> {
        let root_dir = root_dir.as_ref().to_path_buf();
        fs::create_dir_all(&root_dir)
            .map_err(|e| CratermakerError::Storage(format!("Failed to create store dir: {e}")))?;

        let fs_store = FilesystemStore::new(&root_dir).map_err(|e| {
            CratermakerError::Storage(format!("Failed to open FilesystemStore: {e}"))
        })?;
        let store: ReadableWritableListableStorage = Arc::new(fs_store);

        let manifest = if let Some(m) = read_json_if_exists(&root_dir, "cratermaker_index.json")? {
            m
        } else {
            // Initialize Zarr v3 root group
            let mut root_group = GroupBuilder::new().build(store.clone(), "/").map_err(|e| {
                CratermakerError::Storage(format!("Failed to build root Zarr group: {e}"))
            })?;
            root_group.attributes_mut().insert(
                "cratermaker_format".into(),
                serde_json::json!("zarr-sharded-xor-v1"),
            );
            root_group.store_metadata().map_err(|e| {
                CratermakerError::Storage(format!("Failed to write root Zarr metadata: {e}"))
            })?;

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
            last_static: HashMap::new(),
            last_interval: None,
            last_reconstructed: HashMap::new(),
            last_ragged_interval: None,
            last_ragged_hashes: BTreeMap::new(),
        })
    }

    pub fn root_dir(&self) -> &Path {
        &self.root_dir
    }

    fn write_manifest_atomic(root_dir: &Path, manifest: &StoreManifest) -> Result<()> {
        write_json_atomic(root_dir, "cratermaker_index.json", manifest)
    }

    fn save_manifest(&self) -> Result<()> {
        Self::write_manifest_atomic(&self.root_dir, &self.manifest)
    }

    fn ensure_group(&self, path: &str) -> Result<()> {
        ensure_group(&self.store, path)
    }

    fn write_typed_array(&self, path: &str, payload: &VarPayload) -> Result<()> {
        write_typed_array(&self.store, path, payload)
    }

    fn write_typed_array_ref(&self, path: &str, payload: &VarPayloadRef<'_>) -> Result<()> {
        write_typed_array_ref(&self.store, path, payload)
    }

    fn read_typed_array(&self, path: &str, schema: &VarSchema) -> Result<VarData> {
        read_typed_array(&self.store, path, &schema.dtype, &schema.shape)
    }

    fn write_u8_array(&self, path: &str, shape: &[u64], data: &[u8]) -> Result<()> {
        let chunk_shape: Vec<u64> = shape.iter().map(|&s| s.max(1)).collect();
        let mut builder = ArrayBuilder::new(
            shape.to_vec(),
            chunk_shape,
            data_type::uint8(),
            FillValue::from(0u8),
        );
        builder.bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))]);
        let array = builder.build(self.store.clone(), path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to build u8 array {path}: {e}"))
        })?;
        array.store_metadata().map_err(|e| {
            CratermakerError::Storage(format!("Failed to store u8 metadata {path}: {e}"))
        })?;
        if !data.is_empty() {
            let chunk_idx = vec![0u64; shape.len()];
            array.store_chunk(&chunk_idx, data).map_err(|e| {
                CratermakerError::Storage(format!("Failed to store u8 chunk {path}: {e}"))
            })?;
        }
        Ok(())
    }

    fn read_u8_array(&self, path: &str, ndim: usize) -> Result<Vec<u8>> {
        let array = Array::open(self.store.clone(), path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to open u8 array {path}: {e}"))
        })?;
        let chunk_idx = vec![0u64; ndim];
        array
            .retrieve_chunk(&chunk_idx)
            .map_err(|e| CratermakerError::Storage(format!("Failed to read u8 chunk {path}: {e}")))
    }

    fn write_u32_array(&self, path: &str, data: &[u32]) -> Result<()> {
        let shape = vec![data.len() as u64];
        let chunk_shape = vec![(data.len() as u64).max(1)];
        let mut builder = ArrayBuilder::new(
            shape,
            chunk_shape,
            data_type::uint32(),
            FillValue::from(0u32),
        );
        builder.bytes_to_bytes_codecs(vec![Arc::new(ZstdCodec::new(ZSTD_LEVEL, false))]);
        let array = builder.build(self.store.clone(), path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to build u32 array {path}: {e}"))
        })?;
        array.store_metadata().map_err(|e| {
            CratermakerError::Storage(format!("Failed to store u32 metadata {path}: {e}"))
        })?;
        if !data.is_empty() {
            array.store_chunk(&[0u64], data).map_err(|e| {
                CratermakerError::Storage(format!("Failed to store u32 chunk {path}: {e}"))
            })?;
        }
        Ok(())
    }

    fn read_u32_array(&self, path: &str) -> Result<Vec<u32>> {
        let array = Array::open(self.store.clone(), path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to open u32 array {path}: {e}"))
        })?;
        array
            .retrieve_chunk(&[0u64])
            .map_err(|e| CratermakerError::Storage(format!("Failed to read u32 chunk {path}: {e}")))
    }

    /// Save static variables (e.g. `is_local_face`, `is_local_node`) once in `/static/`,
    /// skipping unchanged static variables on subsequent intervals.
    pub fn save_static(&mut self, vars: &BTreeMap<String, VarPayload>) -> Result<()> {
        let refs: BTreeMap<&str, VarPayloadRef<'_>> =
            vars.iter().map(|(k, v)| (k.as_str(), v.as_ref())).collect();
        self.save_static_borrowed(&refs)
    }

    /// Zero-copy borrowed-slice variant of [`Self::save_static`].
    pub fn save_static_borrowed(&mut self, vars: &BTreeMap<&str, VarPayloadRef<'_>>) -> Result<()> {
        if vars.is_empty() {
            return Ok(());
        }
        let mut any_written = false;
        let mut group_ensured = false;
        for (&name, payload) in vars {
            let dtype_str = payload.data.dtype_str();
            if let Some(existing) = self.manifest.static_vars.get(name)
                && existing.dtype == dtype_str
                && existing.shape == payload.shape
                && existing.dims == payload.dims
                && existing.attrs == payload.attrs
            {
                if !self.last_static.contains_key(name) {
                    let path = format!("/static/{name}");
                    if let Ok(loaded) = self.read_typed_array(&path, existing) {
                        self.last_static.insert(name.to_string(), loaded);
                    }
                }
                if let Some(cached) = self.last_static.get(name)
                    && cached.as_ref().bit_eq(payload.data)
                {
                    continue;
                }
            }
            if !group_ensured {
                self.ensure_group("/static")?;
                group_ensured = true;
            }
            let path = format!("/static/{name}");
            self.write_typed_array_ref(&path, payload)?;
            self.last_static
                .insert(name.to_string(), payload.data.to_owned_data());
            self.manifest.static_vars.insert(
                name.to_string(),
                VarSchema {
                    dims: payload.dims.clone(),
                    shape: payload.shape.clone(),
                    dtype: dtype_str.to_string(),
                    attrs: payload.attrs.clone(),
                },
            );
            any_written = true;
        }
        if any_written {
            self.save_manifest()?;
        }
        Ok(())
    }

    /// Load static variables (or a subset of them).
    pub fn load_static(
        &self,
        var_names: Option<&[String]>,
    ) -> Result<BTreeMap<String, VarPayload>> {
        let mut out = BTreeMap::new();
        for (name, schema) in &self.manifest.static_vars {
            if let Some(filter) = var_names
                && !filter.contains(name)
            {
                continue;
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
    pub fn truncate_from(&mut self, interval: i64) -> Result<()> {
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

    fn truncate_ragged_from(&mut self, interval: i64) -> Result<()> {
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
        self.last_ragged_hashes.clear();
        Ok(())
    }

    /// Save an interval's dynamic variables and optional scalar time variables.
    pub fn save_interval(
        &mut self,
        interval: i64,
        vars: &BTreeMap<String, VarPayload>,
        time_variables: &BTreeMap<String, f64>,
    ) -> Result<bool> {
        let refs: BTreeMap<&str, VarPayloadRef<'_>> =
            vars.iter().map(|(k, v)| (k.as_str(), v.as_ref())).collect();
        self.save_interval_borrowed(interval, &refs, time_variables)
    }

    /// Zero-copy borrowed-slice variant of [`Self::save_interval`].
    pub fn save_interval_borrowed(
        &mut self,
        interval: i64,
        vars: &BTreeMap<&str, VarPayloadRef<'_>>,
        time_variables: &BTreeMap<String, f64>,
    ) -> Result<bool> {
        // If overwriting or rewinding to an existing/earlier interval, truncate cleanly first
        if let Some(&max_iv) = self.get_saved_interval_numbers().last()
            && interval <= max_iv
        {
            self.truncate_from(interval)?;
        }

        // Warm in-memory cache if reopening an existing store on disk
        if self.last_interval.is_none()
            && let Some(last_shard) = self.manifest.shards.last()
            && let Some(&prev_iv) = last_shard.intervals.last()
        {
            let loaded = self.load_interval_raw(prev_iv, None, false)?;
            self.last_reconstructed = loaded.into_iter().map(|(k, v)| (k, v.data)).collect();
            self.last_interval = Some(prev_iv);
        }

        let new_schema: BTreeMap<String, VarSchema> = vars
            .iter()
            .map(|(&k, v)| {
                (
                    k.to_string(),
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
            if let Some(max_count) = self.manifest.shard_size
                && active.intervals.len() >= max_count
            {
                need_new_shard = true;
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

            for (&name, payload) in vars {
                let arr_path = format!("{kf_path}/{name}");
                self.write_typed_array_ref(&arr_path, payload)?;
            }
            let kf_bytes = dir_disk_bytes(
                &self
                    .root_dir
                    .join("shards")
                    .join(&shard_name)
                    .join("keyframe"),
            );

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
                .map(|(&k, v)| (k.to_string(), v.data.to_owned_data()))
                .collect();
            self.last_interval = Some(interval);
        } else {
            let shard_name = self.manifest.shards.last().unwrap().shard_name.clone();
            let delta_group = format!("/shards/{shard_name}/deltas/{interval:06}");

            let mut delta_meta_map = BTreeMap::new();
            let mut created_delta_group = false;

            for (&name, payload) in vars {
                let mut old_data = self.last_reconstructed.remove(name).ok_or_else(|| {
                    CratermakerError::DataCorruption(format!(
                        "Missing cached state for variable {name}"
                    ))
                })?;
                let (enc, nnz, indices, delta_bytes) =
                    compute_delta_in_place(&mut old_data, payload.data, precision)?;
                self.last_reconstructed.insert(name.to_string(), old_data);
                let itemsize = payload.data.itemsize();

                match enc {
                    DeltaEncoding::Unchanged => {}
                    DeltaEncoding::SparseXor => {
                        if !created_delta_group {
                            self.ensure_group(&delta_group)?;
                            created_delta_group = true;
                        }
                        let idx_path = format!("{delta_group}/{name}__idx");
                        let xor_path = format!("{delta_group}/{name}__xor");
                        self.write_u32_array(&idx_path, &indices)?;
                        self.write_u8_array(&xor_path, &[delta_bytes.len() as u64], &delta_bytes)?;
                    }
                    DeltaEncoding::DenseXor => {
                        if !created_delta_group {
                            self.ensure_group(&delta_group)?;
                            created_delta_group = true;
                        }
                        let xor_path = format!("{delta_group}/{name}__xor_shuf");
                        let n_elems = payload.data.len() as u64;
                        let shape = if itemsize > 1 {
                            vec![itemsize as u64, n_elems]
                        } else {
                            vec![n_elems]
                        };
                        self.write_u8_array(&xor_path, &shape, &delta_bytes)?;
                    }
                }

                delta_meta_map.insert(
                    name.to_string(),
                    DeltaVarMeta {
                        encoding: enc,
                        nnz,
                        itemsize,
                    },
                );
            }

            let step_bytes = if created_delta_group {
                dir_disk_bytes(
                    &self
                        .root_dir
                        .join("shards")
                        .join(&shard_name)
                        .join("deltas")
                        .join(format!("{interval:06}")),
                )
            } else {
                0
            };

            let active = self.manifest.shards.last_mut().unwrap();
            active.intervals.push(interval);
            active.cum_delta_bytes += step_bytes;
            active.deltas.insert(interval, delta_meta_map);

            self.last_interval = Some(interval);
        }

        // If precision mode is enabled, also keep `/latest/` bit-exact for restarts
        if precision.is_some() {
            let latest_dir = self.root_dir.join("latest");
            if latest_dir.exists() {
                let _ = fs::remove_dir_all(&latest_dir);
            }
            self.ensure_group("/latest")?;
            for (&name, payload) in vars {
                self.write_typed_array_ref(&format!("/latest/{name}"), payload)?;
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
    pub fn get_time_variables(
        &self,
        interval: Option<i64>,
    ) -> BTreeMap<i64, BTreeMap<String, f64>> {
        query_time_variables(&self.manifest.time_variables, interval)
    }

    fn find_shard(&self, interval: i64) -> Result<(&ShardEntry, usize)> {
        for shard in &self.manifest.shards {
            if let Some(pos) = shard.intervals.iter().position(|&iv| iv == interval) {
                return Ok((shard, pos));
            }
        }
        Err(CratermakerError::NotFound(format!(
            "Interval {interval} not found in SurfaceStore"
        )))
    }

    fn load_interval_raw(
        &self,
        interval: i64,
        var_names: Option<&[String]>,
        allow_latest_exact: bool,
    ) -> Result<BTreeMap<String, VarPayload>> {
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
                if let Some(filter) = var_names
                    && !filter.contains(name)
                {
                    continue;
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

        // Load requested variables from the shard's keyframe and mutate them in-place across deltas
        let kf_prefix = format!("/shards/{}/keyframe", shard.shard_name);
        let mut loaded_vars: BTreeMap<String, (&VarSchema, VarData)> = BTreeMap::new();

        for (name, schema) in &shard.schema {
            if let Some(filter) = var_names
                && !filter.contains(name)
            {
                continue;
            }
            let data = self.read_typed_array(&format!("{kf_prefix}/{name}"), schema)?;
            loaded_vars.insert(name.clone(), (schema, data));
        }

        // Replay deltas 1..=pos directly in-place on the typed buffers
        for &step_iv in &shard.intervals[1..=pos] {
            let delta_group = format!("/shards/{}/deltas/{step_iv:06}", shard.shard_name);
            let dmap = shard.deltas.get(&step_iv).ok_or_else(|| {
                CratermakerError::DataCorruption(format!(
                    "Missing delta metadata for interval {step_iv}"
                ))
            })?;
            for (name, (schema, data)) in &mut loaded_vars {
                let dmeta = dmap.get(name).ok_or_else(|| {
                    CratermakerError::DataCorruption(format!(
                        "Missing delta var {name} at interval {step_iv}"
                    ))
                })?;
                self.apply_delta_to_var_data(&delta_group, name, &schema.dtype, dmeta, data)?;
            }
        }

        let mut out = BTreeMap::new();
        for (name, (schema, data)) in loaded_vars {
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

    fn apply_delta_to_var_data(
        &self,
        delta_group: &str,
        name: &str,
        dtype: &str,
        dmeta: &DeltaVarMeta,
        data: &mut VarData,
    ) -> Result<()> {
        if matches!(dmeta.encoding, DeltaEncoding::Unchanged) {
            return Ok(());
        }
        #[cfg(target_endian = "little")]
        {
            let _ = dtype;
            self.apply_delta_to_bytes(delta_group, name, dmeta, data.as_le_bytes_mut())
        }
        #[cfg(not(target_endian = "little"))]
        {
            let mut buf = data.to_le_bytes();
            self.apply_delta_to_bytes(delta_group, name, dmeta, &mut buf)?;
            *data = VarData::from_le_bytes(dtype, &buf)?;
            Ok(())
        }
    }

    fn apply_delta_to_bytes(
        &self,
        delta_group: &str,
        name: &str,
        dmeta: &DeltaVarMeta,
        buf: &mut [u8],
    ) -> Result<()> {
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
    ) -> Result<BTreeMap<String, VarPayload>> {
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
    ) -> Result<BTreeMap<String, VarPayload>> {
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
            let dmap = shard_from.deltas.get(&delta_iv).ok_or_else(|| {
                CratermakerError::DataCorruption(format!(
                    "Missing delta metadata for interval {delta_iv}"
                ))
            })?;

            let mut out = BTreeMap::new();
            for (name, schema) in &shard_to.schema {
                if let Some(filter) = var_names
                    && !filter.contains(name)
                {
                    continue;
                }
                if let Some(cur_payload) = current_state.get(name) {
                    let dmeta = dmap.get(name).ok_or_else(|| {
                        CratermakerError::DataCorruption(format!(
                            "Missing delta var {name} at interval {delta_iv}"
                        ))
                    })?;
                    let mut data = cur_payload.data.clone();
                    self.apply_delta_to_var_data(
                        &delta_group,
                        name,
                        &schema.dtype,
                        dmeta,
                        &mut data,
                    )?;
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
                    let loaded = self.load_interval_raw(
                        to_interval,
                        Some(std::slice::from_ref(name)),
                        true,
                    )?;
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

    fn write_ragged_col_owned(&self, path: &str, col: RaggedCol) -> Result<()> {
        let len = col.len();
        let data = match col {
            RaggedCol::F64(v) => VarData::F64(v),
            RaggedCol::F32(v) => VarData::F32(v),
            RaggedCol::U64(v) => VarData::U64(v),
            RaggedCol::I64(v) => VarData::I64(v),
            RaggedCol::U32(v) => VarData::U32(v),
            RaggedCol::I32(v) => VarData::I32(v),
            RaggedCol::Bool(v) => VarData::Bool(v),
        };
        let payload = VarPayload {
            dims: vec!["n_elem".to_string()],
            shape: vec![len],
            attrs: serde_json::Map::new(),
            data,
        };
        self.write_typed_array(path, &payload)
    }

    fn read_ragged_col(&self, path: &str, dtype: RaggedDtype) -> Result<RaggedCol> {
        let array = Array::open(self.store.clone(), path).map_err(|e| {
            CratermakerError::Storage(format!("Failed to open ragged Zarr array {path}: {e}"))
        })?;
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

    fn write_ragged_csr_owned(&self, group_path: &str, csr: RaggedCsr) -> Result<()> {
        self.ensure_group(group_path)?;
        self.write_ragged_col_owned(
            &format!("{group_path}/outer_offsets"),
            RaggedCol::U64(csr.outer_offsets),
        )?;
        for (k, col) in csr.outer_cols {
            self.write_ragged_col_owned(&format!("{group_path}/outer__{k}"), col)?;
        }
        if let Some(ioff) = csr.inner_offsets {
            self.write_ragged_col_owned(
                &format!("{group_path}/inner_offsets"),
                RaggedCol::U64(ioff),
            )?;
            for (k, col) in csr.inner_cols {
                self.write_ragged_col_owned(&format!("{group_path}/inner__{k}"), col)?;
            }
        }
        Ok(())
    }

    fn read_ragged_csr(
        &self,
        group_path: &str,
        meta: &RaggedDatasetMeta,
        n_face: usize,
    ) -> Result<RaggedCsr> {
        let outer_offsets =
            match self.read_ragged_col(&format!("{group_path}/outer_offsets"), RaggedDtype::U64)? {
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
                let ioff = match self
                    .read_ragged_col(&format!("{group_path}/inner_offsets"), RaggedDtype::U64)?
                {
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
    ) -> Result<()> {
        let inputs: BTreeMap<&str, RaggedInput<'_>> = ragged_map
            .iter()
            .map(|(k, v)| (k.as_str(), RaggedInput::FaceData(v)))
            .collect();
        self.save_ragged_inputs(interval, &inputs)
    }

    /// Save borrowed [`RaggedInput`] datasets (`&RaggedFaceData` and/or live `&CompositionStack`) directly
    /// without cloning `RaggedFaceData` or materializing per-face `BTreeMap`s.
    pub fn save_ragged_inputs(
        &mut self,
        interval: i64,
        inputs: &BTreeMap<&str, RaggedInput<'_>>,
    ) -> Result<()> {
        if inputs.is_empty() {
            return Ok(());
        }
        // If overwriting/rewinding an earlier ragged interval, truncate cleanly
        if let Some(last_iv) = self
            .manifest
            .ragged_shards
            .last()
            .and_then(|s| s.intervals.last())
            .copied()
            && interval <= last_iv
        {
            self.truncate_ragged_from(interval)?;
        }

        // Warm per-face hash cache on reopen
        if self.last_ragged_interval.is_none()
            && let Some(last_iv) = self
                .manifest
                .ragged_shards
                .last()
                .and_then(|s| s.intervals.last())
                .copied()
        {
            let loaded = self.load_ragged_interval(last_iv, None)?;
            self.last_ragged_hashes = loaded
                .into_iter()
                .map(|(k, v)| (k, v.face_hashes()))
                .collect();
            self.last_ragged_interval = Some(last_iv);
        }

        let mut new_datasets: BTreeMap<String, RaggedDatasetMeta> = BTreeMap::new();
        let mut modes: BTreeMap<&str, bool> = BTreeMap::new();
        for (&name, &inp) in inputs {
            let (meta, has_ages) = inp.meta_and_mode();
            new_datasets.insert(name.to_string(), meta);
            modes.insert(name, has_ages);
        }

        let mut need_new_shard =
            self.manifest.ragged_shards.is_empty() || self.last_ragged_interval.is_none();
        if !need_new_shard {
            let active = self.manifest.ragged_shards.last().unwrap();
            if let Some(sz) = self.manifest.shard_size
                && active.intervals.len() >= sz
            {
                need_new_shard = true;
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

        let mut next_hashes: BTreeMap<String, Vec<u128>> = BTreeMap::new();

        if need_new_shard {
            self.ensure_group("/ragged_shards")?;
            let shard_name = format!("ragged_shard_{interval:06}");
            let shard_path = format!("/ragged_shards/{shard_name}");
            let kf_path = format!("{shard_path}/keyframe");
            let deltas_path = format!("{shard_path}/deltas");
            self.ensure_group(&shard_path)?;
            self.ensure_group(&kf_path)?;
            self.ensure_group(&deltas_path)?;

            for (&name, &inp) in inputs {
                let has_ages = modes[name];
                let csr = inp.to_full_csr(has_ages)?;
                self.write_ragged_csr_owned(&format!("{kf_path}/{name}"), csr)?;
                next_hashes.insert(name.to_string(), inp.face_hashes(has_ages));
            }

            self.manifest.ragged_shards.push(RaggedShardEntry {
                shard_name,
                keyframe_interval: interval,
                intervals: vec![interval],
                datasets: new_datasets,
                deltas: BTreeMap::new(),
            });
        } else {
            let shard_name = self
                .manifest
                .ragged_shards
                .last()
                .unwrap()
                .shard_name
                .clone();
            let delta_group = format!("/ragged_shards/{shard_name}/deltas/{interval:06}");
            let mut delta_counts = BTreeMap::new();
            let mut created_delta_group = false;

            for (&name, &inp) in inputs {
                let has_ages = modes[name];
                let prev_hashes = self.last_ragged_hashes.get(name).ok_or_else(|| {
                    CratermakerError::DataCorruption(format!(
                        "Missing cached ragged hashes for dataset '{name}'"
                    ))
                })?;
                let cur_hashes = inp.face_hashes(has_ages);
                if cur_hashes.len() != prev_hashes.len() {
                    return Err(CratermakerError::DimensionMismatch(format!(
                        "Ragged dataset '{name}' face count changed ({} vs {})",
                        cur_hashes.len(),
                        prev_hashes.len()
                    )));
                }
                let changed: Vec<u32> = cur_hashes
                    .iter()
                    .zip(prev_hashes.iter())
                    .enumerate()
                    .filter_map(|(i, (a, b))| (a != b).then_some(i as u32))
                    .collect();
                delta_counts.insert(name.to_string(), changed.len());
                if !changed.is_empty() {
                    if !created_delta_group {
                        self.ensure_group(&delta_group)?;
                        created_delta_group = true;
                    }
                    let var_grp = format!("{delta_group}/{name}");
                    self.ensure_group(&var_grp)?;
                    self.write_u32_array(&format!("{var_grp}/face_ids"), &changed)?;
                    let idx_usize: Vec<usize> = changed.iter().map(|&x| x as usize).collect();
                    let patch_csr = inp.to_subset_csr(&idx_usize, has_ages)?;
                    self.write_ragged_csr_owned(&format!("{var_grp}/patch"), patch_csr)?;
                }
                next_hashes.insert(name.to_string(), cur_hashes);
            }

            let active = self.manifest.ragged_shards.last_mut().unwrap();
            active.intervals.push(interval);
            active.deltas.insert(interval, delta_counts);
            // Refresh attrs (e.g. if a PopulationRegistry or age_bin_config grew during the run)
            for (k, nd) in new_datasets {
                active.datasets.insert(k, nd);
            }
        }

        self.last_ragged_hashes = next_hashes;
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
    ) -> Result<BTreeMap<String, RaggedFaceData>> {
        let Some(shard) = self
            .manifest
            .ragged_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
        else {
            return Ok(BTreeMap::new());
        };
        let pos = shard
            .intervals
            .iter()
            .position(|&iv| iv == interval)
            .unwrap();
        let kf_prefix = format!("/ragged_shards/{}/keyframe", shard.shard_name);

        let mut out = BTreeMap::new();
        for (name, meta) in &shard.datasets {
            if let Some(filter) = names
                && !filter.contains(name)
            {
                continue;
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
                let var_grp = format!(
                    "/ragged_shards/{}/deltas/{step_iv:06}/{name}",
                    shard.shard_name
                );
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
            vars.insert(
                "face_elevation".into(),
                make_f64(&["n_face"], &[n], elev.clone()),
            );
            vars.insert(
                "crater_id".into(),
                make_u64(&["n_face", "layer"], &[n, 8], tags.clone()),
            );
            let mut tv = BTreeMap::new();
            tv.insert("time".into(), 3800.0 - iv as f64 * 10.0);
            store.save_interval(iv, &vars, &tv).unwrap();
        }

        // Reopen from disk to verify persistence
        let reopened = SurfaceStore::open_or_create(&dir, Some(4), None).unwrap();
        assert_eq!(
            reopened.get_saved_interval_numbers(),
            (0..10).collect::<Vec<_>>()
        );

        // Random access bit-exact check + static var check
        for iv in 0..10i64 {
            let loaded = reopened.load_interval(iv, None, true).unwrap();
            assert_eq!(
                loaded["face_elevation"].data,
                VarData::F64(history[iv as usize].0.clone())
            );
            assert_eq!(
                loaded["crater_id"].data,
                VarData::U64(history[iv as usize].1.clone())
            );
            assert!(loaded.contains_key("is_local_face"));
        }

        // Lazy single-variable load
        let lazy = reopened
            .load_interval(7, Some(&["face_elevation".to_string()]), false)
            .unwrap();
        assert_eq!(lazy.len(), 1);
        assert_eq!(
            lazy["face_elevation"].data,
            VarData::F64(history[7].0.clone())
        );

        // Bidirectional forward + backward stepping (show3d)
        let filter = vec!["face_elevation".to_string()];
        let mut cur = reopened.load_interval(0, Some(&filter), false).unwrap();
        for iv in 0..9i64 {
            cur = reopened
                .step_interval(iv, iv + 1, &cur, Some(&filter))
                .unwrap();
            assert_eq!(
                cur["face_elevation"].data,
                VarData::F64(history[(iv + 1) as usize].0.clone())
            );
        }
        for iv in (1..10i64).rev() {
            cur = reopened
                .step_interval(iv, iv - 1, &cur, Some(&filter))
                .unwrap();
            assert_eq!(
                cur["face_elevation"].data,
                VarData::F64(history[(iv - 1) as usize].0.clone())
            );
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
            vars.insert(
                "face_elevation".into(),
                make_f64(&["n_face"], &[n], elev.clone()),
            );
            store.save_interval(iv, &vars, &BTreeMap::new()).unwrap();
        }

        // Keyframe (0) and latest (5) MUST be strictly bit-identical!
        let l0 = store.load_interval(0, None, false).unwrap();
        let l5 = store.load_interval(5, None, false).unwrap();
        assert_eq!(
            l0["face_elevation"].data,
            VarData::F64(exact_history[0].clone())
        );
        assert_eq!(
            l5["face_elevation"].data,
            VarData::F64(exact_history[5].clone())
        );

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
        vars3.insert(
            "face_elevation".into(),
            make_f64(&["n_face"], &[n], vec![999.0; n]),
        );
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
            cid.push_u64(&[0, (iv as usize + 1) % n], (iv as u64 + 1) * 10)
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
            vars.insert(
                "face_elevation".into(),
                make_f64(&["n_face"], &[n], vec![iv as f64; n]),
            );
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
            assert_eq!(
                loaded["crater_id"].to_csr(None).unwrap(),
                cid_history[iv as usize]
            );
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
        vars2.insert(
            "face_elevation".into(),
            make_f64(&["n_face"], &[n], vec![42.0; n]),
        );
        store2.save_interval(2, &vars2, &BTreeMap::new()).unwrap();
        let mut ragged2 = BTreeMap::new();
        ragged2.insert(
            "crater_id".into(),
            RaggedFaceData::from_csr(&cid_history[2]).unwrap(),
        );
        store2.save_ragged_interval(2, &ragged2).unwrap();

        let reloaded2 = store2
            .load_ragged_interval(2, Some(&["crater_id".to_string()]))
            .unwrap();
        assert_eq!(reloaded2["crater_id"].to_csr(None).unwrap(), cid_history[2]);
        assert!(store2.load_ragged_interval(4, None).unwrap().is_empty());

        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn test_direct_composition_stack_ragged_stream_and_hash_parity() {
        use crate::subsurface::composition::{AgeEntry, CompositionStack, MaterialSpec};

        let dir = temp_store_dir("comp_stream");
        let mut store = SurfaceStore::open_or_create(&dir, Some(3), None).unwrap();

        let n = 32usize;
        let mut stack = CompositionStack::new(n);
        stack
            .add_material(MaterialSpec::new("anorthosite"))
            .unwrap();
        let mut glass = MaterialSpec::new("impact glass");
        glass.track_age = true;
        stack.add_material(glass).unwrap();
        stack.set_basement_uniform("anorthosite", 0.0).unwrap();
        stack.set_age_bins(3000.0, 0.0, 100.0).unwrap();

        let mut init = vec![0.0_f64; n];
        init[2] = 5.0;
        init[10] = 12.0;
        stack.add_initial_layer("anorthosite", &init, 1.0).unwrap();

        // Interval 0: Record mode (no age bins populated yet)
        let csr0 = stack.to_csr(&[], serde_json::Map::new());
        let rdata0 = RaggedFaceData::from_csr(&csr0).unwrap();
        assert_eq!(rdata0.face_hashes(), stack.ragged_face_hashes(&[], false));

        let mut inputs0 = BTreeMap::new();
        inputs0.insert("subsurface_composition", RaggedInput::Composition(&stack));
        store.save_ragged_inputs(0, &inputs0).unwrap();

        // Interval 1: Sparse delta on face 5 only (still Record mode)
        stack.columns[5].push(3.5, &[1.0, 0.0], 1.0, 1e-3, 1e-4, 64);
        let mut inputs1 = BTreeMap::new();
        inputs1.insert("subsurface_composition", RaggedInput::Composition(&stack));
        store.save_ragged_inputs(1, &inputs1).unwrap();

        // Interval 2: Add age-tracked glass on face 7 -> automatically opens new NestedRecord shard
        stack.columns[7].push_with_ages(
            2.0,
            &[0.8, 0.2],
            1.0,
            &[AgeEntry::new(1, 3, 0.2)],
            1e-3,
            1e-4,
            64,
        );
        let csr2 = stack.to_csr(&[], serde_json::Map::new());
        let rdata2 = RaggedFaceData::from_csr(&csr2).unwrap();
        assert_eq!(rdata2.face_hashes(), stack.ragged_face_hashes(&[], true));
        let mut inputs2 = BTreeMap::new();
        inputs2.insert("subsurface_composition", RaggedInput::Composition(&stack));
        store.save_ragged_inputs(2, &inputs2).unwrap();

        // Reopen store from disk (warming hashes from disk) and save Interval 3 delta!
        let mut reopened = SurfaceStore::open_or_create(&dir, Some(3), None).unwrap();
        stack.columns[10].push_with_ages(
            1.0,
            &[0.5, 0.5],
            1.0,
            &[AgeEntry::new(1, 1, 0.5)],
            1e-3,
            1e-4,
            64,
        );
        let mut inputs3 = BTreeMap::new();
        inputs3.insert("subsurface_composition", RaggedInput::Composition(&stack));
        reopened.save_ragged_inputs(3, &inputs3).unwrap();

        let loaded3 = reopened.load_ragged_interval(3, None).unwrap();
        let restored =
            CompositionStack::from_ragged_face_data(&loaded3["subsurface_composition"]).unwrap();
        assert_eq!(
            restored.regolith_thickness(0.5, None).unwrap(),
            stack.regolith_thickness(0.5, None).unwrap()
        );
        assert_eq!(
            restored
                .age_distribution("impact glass", 5.0, None)
                .unwrap(),
            stack.age_distribution("impact glass", 5.0, None).unwrap()
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
