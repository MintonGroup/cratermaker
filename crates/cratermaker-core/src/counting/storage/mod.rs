//! Pure-Rust Apache Parquet sharded crater counting store (fully columnar, low-memory).
//!
//! Splits crater records into:
//! - `catalog_<interval:06d>.parquet`: Append-only fixed crater properties written ONCE per crater `id`
//!   (with `interval_emplaced` replacing separate `emplaced_craters*.nc` files).
//! - `observed_<interval:06d>.parquet`: Keyframe + sparse delta log of evolving/measured crater states
//!   (only writing rows when a crater appears, changes measured values, or is removed).
//! - `cratermaker_counting_index.json`: Atomically written manifest for O(1) interval & time-variable queries.

mod parquet_io;

pub use parquet_io::{CellValue, ColData, ColKind, CraterTable};

use crate::{CratermakerError, Result};
use parquet_io::{
    CatalogShardMeta, ColumnarCatalog, ColumnarObservedLog, CountingManifest, ObservedShardMeta,
    is_dynamic_column, read_catalog_parquet, read_observed_parquet, read_parquet_id_column,
    write_catalog_parquet, write_observed_parquet,
};
use rustc_hash::{FxHashMap, FxHashSet};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// Cached read-side columnar catalog shard + O(1) id lookup table.
struct CachedCatalogShard {
    data: ColumnarCatalog,
    id_to_row: FxHashMap<u64, usize>,
}

/// Compact columnar snapshot of the previous interval's observed evolving columns,
/// eliminating `N` per-crater heap `Vec<CellValue>` allocations.
struct LastObservedTable {
    col_names: Vec<String>,
    ids: Vec<u64>,
    columns: Vec<ColData>,
    id_to_row: FxHashMap<u64, usize>,
}

impl LastObservedTable {
    fn from_observed(
        ids: &[u64],
        dyn_cols: &[(&String, &ColData)],
        fallback_prev: Option<&LastObservedTable>,
    ) -> Self {
        let mut id_to_row = FxHashMap::with_capacity_and_hasher(ids.len(), Default::default());
        for (i, &id) in ids.iter().enumerate() {
            id_to_row.insert(id, i);
        }
        if ids.is_empty()
            && dyn_cols.is_empty()
            && let Some(prev) = fallback_prev
        {
            return Self {
                col_names: prev.col_names.clone(),
                ids: Vec::new(),
                columns: prev
                    .columns
                    .iter()
                    .map(|c| ColData::new_nulls(c.kind(), 0))
                    .collect(),
                id_to_row,
            };
        }
        Self {
            col_names: dyn_cols.iter().map(|(k, _)| (*k).clone()).collect(),
            ids: ids.to_vec(),
            columns: dyn_cols.iter().map(|(_, c)| (*c).clone()).collect(),
            id_to_row,
        }
    }

    #[inline]
    fn schema_matches(&self, dyn_cols: &[(&String, &ColData)]) -> bool {
        if self.ids.is_empty() && dyn_cols.is_empty() {
            return true;
        }
        if dyn_cols.is_empty() {
            return true;
        }
        self.col_names.len() == dyn_cols.len()
            && self
                .col_names
                .iter()
                .zip(self.columns.iter())
                .zip(dyn_cols.iter())
                .all(|((pk, pc), &(ck, cc))| pk == ck && pc.kind() == cc.kind())
    }

    #[inline]
    fn row_unchanged(&self, id: u64, dyn_cols: &[(&String, &ColData)], row_idx: usize) -> bool {
        let Some(&prev_row) = self.id_to_row.get(&id) else {
            return false;
        };
        self.columns.len() == dyn_cols.len()
            && self
                .columns
                .iter()
                .zip(dyn_cols.iter())
                .all(|(prev_col, &(_, cur_col))| prev_col.cell_bit_eq(prev_row, cur_col, row_idx))
    }
}

/// Pure-Rust Apache Parquet sharded store for Cratermaker `Counting` data.
pub struct CountingStore {
    root_dir: PathBuf,
    manifest: CountingManifest,
    /// Lightweight set of crater IDs already recorded in catalog shards (8 bytes/crater).
    known_ids: Option<FxHashSet<u64>>,
    /// Active (unsealed) catalog shard held columnar in memory.
    active_catalog: Option<ColumnarCatalog>,
    active_catalog_dirty: bool,
    /// Active (unsealed) observed shard held columnar in memory.
    active_observed: Option<ColumnarObservedLog>,
    active_observed_dirty: bool,
    /// Last interval's observed evolving state stored compactly in columnar form.
    last_observed: Option<LastObservedTable>,
    /// Read cache for catalog shards (file -> columnar data + id->row map) so repeated `load_observed` is O(1).
    read_catalog_cache: Mutex<HashMap<String, Arc<CachedCatalogShard>>>,
    /// Read cache for observed shards.
    read_observed_cache: Mutex<HashMap<String, Arc<ColumnarObservedLog>>>,
}

impl CountingStore {
    /// Open an existing Parquet counting store at `root_dir` or initialize a new one.
    pub fn open_or_create(root_dir: impl AsRef<Path>, shard_size: Option<usize>) -> Result<Self> {
        let root_dir = root_dir.as_ref().to_path_buf();
        fs::create_dir_all(&root_dir).map_err(|e| {
            CratermakerError::Storage(format!("Failed to create counting store dir: {e}"))
        })?;

        let manifest = if let Some(m) = crate::storage_common::read_json_if_exists(
            &root_dir,
            "cratermaker_counting_index.json",
        )? {
            m
        } else {
            let m = CountingManifest {
                shard_size,
                ..CountingManifest::default()
            };
            Self::write_manifest_atomic(&root_dir, &m)?;
            m
        };

        Ok(Self {
            root_dir,
            manifest,
            known_ids: None,
            active_catalog: None,
            active_catalog_dirty: false,
            active_observed: None,
            active_observed_dirty: false,
            last_observed: None,
            read_catalog_cache: Mutex::new(HashMap::new()),
            read_observed_cache: Mutex::new(HashMap::new()),
        })
    }

    fn write_manifest_atomic(root_dir: &Path, manifest: &CountingManifest) -> Result<()> {
        crate::storage_common::write_json_atomic(
            root_dir,
            "cratermaker_counting_index.json",
            manifest,
        )
    }

    fn save_manifest(&self) -> Result<()> {
        Self::write_manifest_atomic(&self.root_dir, &self.manifest)
    }

    /// Flush any pending in-memory active shard buffers to disk.
    pub fn flush(&mut self) -> Result<()> {
        if self.active_catalog_dirty {
            if let (Some(meta), Some(cat)) = (
                self.manifest.catalog_shards.last_mut(),
                self.active_catalog.as_ref(),
            ) {
                meta.schema = cat.schema_map();
                meta.n_rows = cat.len();
                let path = self.root_dir.join(&meta.file);
                write_catalog_parquet(&path, cat)?;
                self.read_catalog_cache.lock().unwrap().remove(&meta.file);
            }
            self.active_catalog_dirty = false;
        }
        if self.active_observed_dirty {
            if let (Some(meta), Some(obs)) = (
                self.manifest.observed_shards.last_mut(),
                self.active_observed.as_ref(),
            ) {
                meta.schema = obs.schema_map();
                meta.n_rows = obs.len();
                let path = self.root_dir.join(&meta.file);
                write_observed_parquet(&path, obs)?;
                self.read_observed_cache.lock().unwrap().remove(&meta.file);
            }
            self.active_observed_dirty = false;
        }
        self.save_manifest()
    }

    fn ensure_known_ids(&mut self) -> Result<()> {
        if self.known_ids.is_some() {
            return Ok(());
        }
        let mut set = FxHashSet::default();
        for shard in &self.manifest.catalog_shards {
            // Project ONLY the `id` column from each catalog shard
            let path = self.root_dir.join(&shard.file);
            for id in read_parquet_id_column(&path)? {
                set.insert(id);
            }
        }
        self.known_ids = Some(set);
        Ok(())
    }

    fn ensure_active_catalog(&mut self) -> Result<()> {
        if self.active_catalog.is_some() {
            return Ok(());
        }
        if let Some(last) = self.manifest.catalog_shards.last() {
            let data = read_catalog_parquet(&self.root_dir.join(&last.file), &last.schema)?;
            self.active_catalog = Some(data);
        } else {
            self.active_catalog = Some(ColumnarCatalog::default());
        }
        Ok(())
    }

    fn ensure_active_observed(&mut self) -> Result<()> {
        if self.active_observed.is_some() {
            return Ok(());
        }
        if let Some(last) = self.manifest.observed_shards.last() {
            let data = read_observed_parquet(&self.root_dir.join(&last.file), &last.schema)?;
            self.active_observed = Some(data);
        } else {
            self.active_observed = Some(ColumnarObservedLog::default());
        }
        Ok(())
    }

    fn get_cached_catalog_shard(&self, meta: &CatalogShardMeta) -> Result<Arc<CachedCatalogShard>> {
        if let Some(cached) = self.read_catalog_cache.lock().unwrap().get(&meta.file) {
            return Ok(Arc::clone(cached));
        }
        let data = read_catalog_parquet(&self.root_dir.join(&meta.file), &meta.schema)?;
        let mut id_to_row = FxHashMap::with_capacity_and_hasher(data.ids.len(), Default::default());
        for (idx, &id) in data.ids.iter().enumerate() {
            id_to_row.entry(id).or_insert(idx);
        }
        let entry = Arc::new(CachedCatalogShard { data, id_to_row });
        self.read_catalog_cache
            .lock()
            .unwrap()
            .insert(meta.file.clone(), Arc::clone(&entry));
        Ok(entry)
    }

    fn get_cached_observed_shard(
        &self,
        meta: &ObservedShardMeta,
    ) -> Result<Arc<ColumnarObservedLog>> {
        if let Some(cached) = self.read_observed_cache.lock().unwrap().get(&meta.file) {
            return Ok(Arc::clone(cached));
        }
        let data = Arc::new(read_observed_parquet(
            &self.root_dir.join(&meta.file),
            &meta.schema,
        )?);
        self.read_observed_cache
            .lock()
            .unwrap()
            .insert(meta.file.clone(), Arc::clone(&data));
        Ok(data)
    }

    /// Truncate any saved counting data at or after `interval`.
    pub fn truncate_from(&mut self, interval: i64) -> Result<()> {
        self.flush()?;
        self.manifest.observed_intervals.retain(|&iv| iv < interval);
        self.manifest.emplaced_intervals.retain(|&iv| iv < interval);
        self.manifest.time_variables.retain(|&iv, _| iv < interval);

        let mut new_cat = Vec::new();
        for mut shard in self.manifest.catalog_shards.drain(..) {
            let path = self.root_dir.join(&shard.file);
            if shard.start_interval >= interval {
                let _ = fs::remove_file(&path);
            } else if shard.max_interval >= interval {
                let data = read_catalog_parquet(&path, &shard.schema)?;
                let mask: Vec<bool> = data
                    .interval_emplaced
                    .iter()
                    .map(|&iv| iv < interval)
                    .collect();
                let kept = data.filter_by_mask(&mask);
                shard.intervals.retain(|&iv| iv < interval);
                if kept.len() == 0 {
                    let _ = fs::remove_file(&path);
                } else {
                    shard.n_rows = kept.len();
                    shard.max_interval = shard
                        .intervals
                        .last()
                        .copied()
                        .unwrap_or(shard.start_interval);
                    write_catalog_parquet(&path, &kept)?;
                    new_cat.push(shard);
                }
            } else {
                new_cat.push(shard);
            }
        }
        self.manifest.catalog_shards = new_cat;

        let mut new_obs = Vec::new();
        for mut shard in self.manifest.observed_shards.drain(..) {
            let path = self.root_dir.join(&shard.file);
            if shard.keyframe_interval >= interval {
                let _ = fs::remove_file(&path);
            } else if shard.intervals.last().copied().unwrap_or(-1) >= interval {
                let data = read_observed_parquet(&path, &shard.schema)?;
                let mask: Vec<bool> = data.intervals.iter().map(|&iv| iv < interval).collect();
                let kept = data.filter_by_mask(&mask);
                shard.intervals.retain(|&iv| iv < interval);
                if shard.intervals.is_empty() {
                    let _ = fs::remove_file(&path);
                } else {
                    shard.n_rows = kept.len();
                    write_observed_parquet(&path, &kept)?;
                    new_obs.push(shard);
                }
            } else {
                new_obs.push(shard);
            }
        }
        self.manifest.observed_shards = new_obs;

        self.known_ids = None;
        self.active_catalog = None;
        self.active_catalog_dirty = false;
        self.active_observed = None;
        self.active_observed_dirty = false;
        self.last_observed = None;
        self.read_catalog_cache.lock().unwrap().clear();
        self.read_observed_cache.lock().unwrap().clear();
        self.save_manifest()
    }

    /// Save observed and/or emplaced crater tables for an interval.
    /// Set `flush = false` during bulk migration (calling `store.flush()` at the end) to avoid
    /// rewriting active shards on every interval.
    pub fn save_interval(
        &mut self,
        interval: i64,
        observed: Option<&CraterTable>,
        emplaced: Option<&CraterTable>,
        time_variables: &BTreeMap<String, f64>,
        flush: bool,
    ) -> Result<()> {
        let max_obs = self.manifest.observed_intervals.last().copied();
        let max_emp = self.manifest.emplaced_intervals.last().copied();
        let max_any = match (max_obs, max_emp) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };
        if let Some(m) = max_any
            && interval <= m
        {
            self.truncate_from(interval)?;
        }

        self.ensure_known_ids()?;

        // 1. Append new craters (emplaced + unseen observed) to columnar catalog shard
        let has_emp = emplaced.is_some_and(|e| !e.is_empty());
        let has_unseen_obs = observed.is_some_and(|o| {
            let known = self.known_ids.as_ref().unwrap();
            o.ids.iter().any(|id| !known.contains(id))
        });

        if has_emp || has_unseen_obs {
            let need_new_cat_shard = match self.manifest.catalog_shards.last() {
                None => true,
                Some(last) => self
                    .manifest
                    .shard_size
                    .is_some_and(|sz| last.intervals.len() >= sz),
            };

            if need_new_cat_shard {
                // Flush previous active catalog shard before starting a new one
                if self.active_catalog_dirty {
                    if let (Some(meta), Some(cat)) = (
                        self.manifest.catalog_shards.last_mut(),
                        self.active_catalog.as_ref(),
                    ) {
                        meta.schema = cat.schema_map();
                        meta.n_rows = cat.len();
                        write_catalog_parquet(&self.root_dir.join(&meta.file), cat)?;
                        self.read_catalog_cache.lock().unwrap().remove(&meta.file);
                    }
                    self.active_catalog_dirty = false;
                }
                let file = format!("catalog_{interval:06}.parquet");
                self.manifest.catalog_shards.push(CatalogShardMeta {
                    file,
                    start_interval: interval,
                    min_interval: interval,
                    max_interval: interval,
                    intervals: vec![interval],
                    schema: BTreeMap::new(),
                    n_rows: 0,
                });
                self.active_catalog = Some(ColumnarCatalog::default());
            } else {
                self.ensure_active_catalog()?;
            }

            let cat = self.active_catalog.as_mut().unwrap();
            let known = self.known_ids.as_mut().unwrap();

            if let Some(emp) = emplaced
                && !emp.is_empty()
            {
                known.reserve(emp.ids.len());
                for &id in &emp.ids {
                    known.insert(id);
                }
                cat.append_table(interval, emp)?;
                self.manifest.emplaced_intervals.push(interval);
            }
            if let Some(obs) = observed
                && !obs.is_empty()
            {
                let unseen_indices: Vec<usize> = obs
                    .ids
                    .iter()
                    .enumerate()
                    .filter_map(|(i, &id)| known.insert(id).then_some(i))
                    .collect();
                if !unseen_indices.is_empty() {
                    cat.append_rows_by_indices(-1, obs, &unseen_indices)?;
                }
            }

            let meta = self.manifest.catalog_shards.last_mut().unwrap();
            if !meta.intervals.contains(&interval) {
                meta.intervals.push(interval);
            }
            meta.min_interval = meta.min_interval.min(interval);
            meta.max_interval = meta.max_interval.max(interval);
            meta.schema = cat.schema_map();
            meta.n_rows = cat.len();
            self.active_catalog_dirty = true;
        }

        // 2. Write observed crater keyframe / sparse delta to columnar observed shard
        if let Some(obs) = observed {
            let has_prior_observed = !self.manifest.observed_intervals.is_empty();
            if !obs.is_empty() || has_prior_observed {
                let dyn_cols: Vec<(&String, &ColData)> = obs
                    .columns
                    .iter()
                    .filter(|(k, _)| is_dynamic_column(k))
                    .collect();

                // Warm `last_observed` if reopening an existing store
                if self.last_observed.is_none()
                    && let Some(&prev_iv) = self.manifest.observed_intervals.last()
                {
                    self.last_observed = Some(self.reconstruct_observed_evolving_table(prev_iv)?);
                }

                let need_new_obs_shard = match self.manifest.observed_shards.last() {
                    None => true,
                    Some(last) => {
                        self.manifest
                            .shard_size
                            .is_some_and(|sz| last.intervals.len() >= sz)
                            || self
                                .last_observed
                                .as_ref()
                                .is_none_or(|prev| !prev.schema_matches(&dyn_cols))
                    }
                };

                let cur_table = LastObservedTable::from_observed(
                    &obs.ids,
                    &dyn_cols,
                    self.last_observed.as_ref(),
                );

                if need_new_obs_shard {
                    if self.active_observed_dirty {
                        if let (Some(meta), Some(olog)) = (
                            self.manifest.observed_shards.last_mut(),
                            self.active_observed.as_ref(),
                        ) {
                            meta.schema = olog.schema_map();
                            meta.n_rows = olog.len();
                            write_observed_parquet(&self.root_dir.join(&meta.file), olog)?;
                            self.read_observed_cache.lock().unwrap().remove(&meta.file);
                        }
                        self.active_observed_dirty = false;
                    }
                    let mut olog = ColumnarObservedLog::default();
                    olog.append_active_all(interval, true, &obs.ids, &dyn_cols)?;
                    let file = format!("observed_{interval:06}.parquet");
                    let schema = olog.schema_map();
                    let n_rows = olog.len();
                    self.manifest.observed_shards.push(ObservedShardMeta {
                        file,
                        keyframe_interval: interval,
                        intervals: vec![interval],
                        schema,
                        n_rows,
                    });
                    self.active_observed = Some(olog);
                    self.active_observed_dirty = true;
                    self.last_observed = Some(cur_table);
                } else {
                    self.ensure_active_observed()?;
                    let olog = self.active_observed.as_mut().unwrap();
                    let prev_opt = self.last_observed.as_ref();

                    let changed_indices: Vec<usize> = obs
                        .ids
                        .iter()
                        .enumerate()
                        .filter_map(|(i, &id)| {
                            let unchanged =
                                prev_opt.is_some_and(|prev| prev.row_unchanged(id, &dyn_cols, i));
                            (!unchanged).then_some(i)
                        })
                        .collect();
                    if !changed_indices.is_empty() {
                        olog.append_active_by_indices(
                            interval,
                            false,
                            &obs.ids,
                            &dyn_cols,
                            &changed_indices,
                        )?;
                    }

                    if let Some(prev) = prev_opt {
                        let removed_ids: Vec<u64> = prev
                            .ids
                            .iter()
                            .enumerate()
                            .filter_map(|(row_i, &old_id)| {
                                (prev.id_to_row.get(&old_id) == Some(&row_i)
                                    && !cur_table.id_to_row.contains_key(&old_id))
                                .then_some(old_id)
                            })
                            .collect();
                        if !removed_ids.is_empty() {
                            olog.append_tombstones(interval, &removed_ids);
                        }
                    }

                    let meta = self.manifest.observed_shards.last_mut().unwrap();
                    meta.intervals.push(interval);
                    meta.schema = olog.schema_map();
                    meta.n_rows = olog.len();
                    self.active_observed_dirty = true;
                    self.last_observed = Some(cur_table);
                }

                self.manifest.observed_intervals.push(interval);
            }
        }

        if !time_variables.is_empty() {
            self.manifest
                .time_variables
                .insert(interval, time_variables.clone());
        }

        if flush {
            self.flush()?;
        }
        Ok(())
    }

    /// Return `(observed_intervals, emplaced_intervals)` recorded in the store manifest.
    pub fn get_saved_interval_numbers(&self) -> (Vec<i64>, Vec<i64>) {
        (
            self.manifest.observed_intervals.clone(),
            self.manifest.emplaced_intervals.clone(),
        )
    }

    /// Query saved scalar time variables for a single `interval` or for all intervals (`None`).
    pub fn get_time_variables(
        &self,
        interval: Option<i64>,
    ) -> BTreeMap<i64, BTreeMap<String, f64>> {
        crate::storage_common::query_time_variables(&self.manifest.time_variables, interval)
    }

    fn reconstruct_observed_evolving_table(&self, interval: i64) -> Result<LastObservedTable> {
        let shard = self
            .manifest
            .observed_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
            .ok_or_else(|| {
                CratermakerError::NotFound(format!("Observed interval {interval} not found"))
            })?;
        let olog = self.get_cached_observed_shard(shard)?;
        let col_names: Vec<String> = olog.columns.keys().cloned().collect();

        let mut active: FxHashMap<u64, usize> = FxHashMap::default();
        for i in 0..olog.len() {
            if olog.intervals[i] > interval {
                break;
            }
            let id = olog.ids[i];
            if olog.is_removed[i] {
                active.remove(&id);
            } else {
                active.insert(id, i);
            }
        }

        let mut pairs: Vec<(u64, usize)> = active.into_iter().collect();
        pairs.sort_unstable_by_key(|&(id, _)| id);
        let n = pairs.len();
        let mut ids = Vec::with_capacity(n);
        let mut row_indices = Vec::with_capacity(n);
        let mut id_to_row = FxHashMap::with_capacity_and_hasher(n, Default::default());
        for (pos, (id, row_i)) in pairs.into_iter().enumerate() {
            ids.push(id);
            row_indices.push(row_i);
            id_to_row.insert(id, pos);
        }

        let mut columns = Vec::with_capacity(col_names.len());
        for k in &col_names {
            let src = &olog.columns[k];
            let mut dst = ColData::with_capacity(src.kind(), n);
            dst.extend_from_indices(src, &row_indices)?;
            columns.push(dst);
        }

        Ok(LastObservedTable {
            col_names,
            ids,
            columns,
            id_to_row,
        })
    }

    /// Load the exact `emplaced` crater table for `interval` (columnar, fast).
    pub fn load_emplaced(&self, interval: i64) -> Result<CraterTable> {
        self.load_emplaced_columns(interval, None)
    }

    /// Load the `emplaced` crater table for `interval`, optionally projecting only `columns`.
    pub fn load_emplaced_columns(
        &self,
        interval: i64,
        columns: Option<&[String]>,
    ) -> Result<CraterTable> {
        if !self.manifest.emplaced_intervals.contains(&interval) {
            return Ok(CraterTable::default());
        }
        let col_filter: Option<FxHashSet<&str>> =
            columns.map(|cs| cs.iter().map(String::as_str).collect());
        let skip_all_cols = col_filter.as_ref().is_some_and(FxHashSet::is_empty);

        let mut out_ids = Vec::new();
        let mut out_cols: BTreeMap<String, ColData> = BTreeMap::new();

        for shard in &self.manifest.catalog_shards {
            if interval < shard.min_interval || interval > shard.max_interval {
                continue;
            }
            if !shard.intervals.contains(&interval) {
                continue;
            }
            let cached = self.get_cached_catalog_shard(shard)?;
            let cat = &cached.data;
            let mut matched_idx = Vec::new();
            for (i, &iv) in cat.interval_emplaced.iter().enumerate() {
                if iv == interval {
                    matched_idx.push(i);
                }
            }
            if matched_idx.is_empty() {
                continue;
            }
            let prev_len = out_ids.len();
            out_ids.reserve(matched_idx.len());
            for &ri in &matched_idx {
                out_ids.push(cat.ids[ri]);
            }
            if skip_all_cols {
                continue;
            }
            for (k, col) in &cat.columns {
                if col_filter
                    .as_ref()
                    .is_some_and(|flt| !flt.contains(k.as_str()))
                {
                    continue;
                }
                out_cols
                    .entry(k.clone())
                    .or_insert_with(|| ColData::new_nulls(col.kind(), prev_len));
            }
            let m = matched_idx.len();
            for (k, dst_col) in &mut out_cols {
                if let Some(src_col) = cat.columns.get(k) {
                    dst_col.extend_from_indices(src_col, &matched_idx)?;
                } else {
                    dst_col.extend_nulls(m);
                }
            }
        }

        if out_ids.is_empty() {
            return Ok(CraterTable::default());
        }
        // Sort rows ascending by crater ID and omit all-null columns
        let mut order: Vec<usize> = (0..out_ids.len()).collect();
        order.sort_unstable_by_key(|&i| out_ids[i]);
        let sorted_ids: Vec<u64> = order.iter().map(|&i| out_ids[i]).collect();
        if skip_all_cols {
            return Ok(CraterTable {
                ids: sorted_ids,
                columns: BTreeMap::new(),
            });
        }
        let mut sorted_cols = BTreeMap::new();
        for (k, col) in out_cols {
            if !col.any_some() {
                continue;
            }
            let mut c = ColData::with_capacity(col.kind(), order.len());
            c.extend_from_indices(&col, &order)?;
            sorted_cols.insert(k, c);
        }
        Ok(CraterTable {
            ids: sorted_ids,
            columns: sorted_cols,
        })
    }

    /// Load the exact `observed` crater table for `interval` (columnar, cached catalog joins).
    pub fn load_observed(&self, interval: i64) -> Result<CraterTable> {
        self.load_observed_columns(interval, None)
    }

    /// Load the `observed` crater table for `interval`, optionally projecting only `columns`.
    pub fn load_observed_columns(
        &self,
        interval: i64,
        columns: Option<&[String]>,
    ) -> Result<CraterTable> {
        if !self.manifest.observed_intervals.contains(&interval) {
            return Ok(CraterTable::default());
        }
        let col_filter: Option<FxHashSet<&str>> =
            columns.map(|cs| cs.iter().map(String::as_str).collect());
        let skip_all_cols = col_filter.as_ref().is_some_and(FxHashSet::is_empty);

        let shard = self
            .manifest
            .observed_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
            .ok_or_else(|| {
                CratermakerError::NotFound(format!("Observed interval {interval} not found"))
            })?;
        let olog = self.get_cached_observed_shard(shard)?;

        // Replay log up to `interval`, tracking last row index per surviving id
        let mut active_row: FxHashMap<u64, usize> = FxHashMap::default();
        for i in 0..olog.len() {
            if olog.intervals[i] > interval {
                break;
            }
            let id = olog.ids[i];
            if olog.is_removed[i] {
                active_row.remove(&id);
            } else {
                active_row.insert(id, i);
            }
        }
        if active_row.is_empty() {
            return Ok(CraterTable::default());
        }

        let mut sorted_ids: Vec<u64> = active_row.keys().copied().collect();
        sorted_ids.sort_unstable();
        if skip_all_cols {
            return Ok(CraterTable {
                ids: sorted_ids,
                columns: BTreeMap::new(),
            });
        }
        let n = sorted_ids.len();

        // Collect relevant catalog shards (cached in memory!)
        let mut cat_shards: Vec<Arc<CachedCatalogShard>> = Vec::new();
        let mut fixed_kinds: BTreeMap<String, ColKind> = BTreeMap::new();
        for cs in &self.manifest.catalog_shards {
            if cs.start_interval > interval {
                break;
            }
            let cached = self.get_cached_catalog_shard(cs)?;
            for (k, &kind) in &cs.schema {
                if !olog.columns.contains_key(k)
                    && col_filter
                        .as_ref()
                        .is_none_or(|flt| flt.contains(k.as_str()))
                {
                    fixed_kinds.entry(k.clone()).or_insert(kind);
                }
            }
            cat_shards.push(cached);
        }

        let mut out_cols: BTreeMap<String, ColData> = BTreeMap::new();

        if !fixed_kinds.is_empty() {
            // Map each surviving id -> (cat_shard_idx, row_idx) in O(1) per shard
            let mut id_loc: Vec<Option<(usize, usize)>> = vec![None; n];
            for (pos, &id) in sorted_ids.iter().enumerate() {
                for (si, cs) in cat_shards.iter().enumerate() {
                    if let Some(&ri) = cs.id_to_row.get(&id) {
                        id_loc[pos] = Some((si, ri));
                        break;
                    }
                }
            }

            // Populate fixed columns from catalog shards
            for (k, kind) in fixed_kinds {
                let mut dst = ColData::with_capacity(kind, n);
                for loc in &id_loc {
                    if let Some((si, ri)) = *loc
                        && let Some(src_col) = cat_shards[si].data.columns.get(&k)
                    {
                        dst.push_from(src_col, ri)?;
                        continue;
                    }
                    dst.push_null();
                }
                if dst.any_some() {
                    out_cols.insert(k, dst);
                }
            }
        }

        // Populate evolving/measured columns from observed log
        let obs_row_indices: Vec<usize> = sorted_ids.iter().map(|id| active_row[id]).collect();
        for (k, src_col) in &olog.columns {
            if col_filter
                .as_ref()
                .is_some_and(|flt| !flt.contains(k.as_str()))
            {
                continue;
            }
            let mut dst = ColData::with_capacity(src_col.kind(), n);
            dst.extend_from_indices(src_col, &obs_row_indices)?;
            if dst.any_some() {
                out_cols.insert(k.clone(), dst);
            }
        }

        Ok(CraterTable {
            ids: sorted_ids,
            columns: out_cols,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::{SystemTime, UNIX_EPOCH};

    fn temp_dir(tag: &str) -> PathBuf {
        let nanos = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!("cratermaker_counting_pq_{tag}_{nanos}"))
    }

    fn make_table(rows: &[(u64, f64, &str, f64)]) -> CraterTable {
        let ids: Vec<u64> = rows.iter().map(|r| r.0).collect();
        let diams: Vec<Option<f64>> = rows.iter().map(|r| Some(r.1)).collect();
        let mtypes: Vec<Option<String>> = rows.iter().map(|r| Some(r.2.to_string())).collect();
        let rims: Vec<Option<f64>> = rows.iter().map(|r| Some(r.3)).collect();
        let mut columns = BTreeMap::new();
        columns.insert("diameter".to_string(), ColData::F64(diams));
        columns.insert("morphology_type".to_string(), ColData::Str(mtypes));
        columns.insert("measured_rim_height".to_string(), ColData::F64(rims));
        CraterTable { ids, columns }
    }

    #[test]
    fn test_counting_parquet_roundtrip_deltas_and_truncate() {
        let dir = temp_dir("roundtrip");
        let mut store = CountingStore::open_or_create(&dir, Some(3)).unwrap();

        let emp0 = make_table(&[(1, 100.0, "simple", 5.0), (2, 250.0, "complex", 12.0)]);
        let obs0 = emp0.clone();
        let mut tv0 = BTreeMap::new();
        tv0.insert("time".into(), 3800.0);
        store
            .save_interval(0, Some(&obs0), Some(&emp0), &tv0, false)
            .unwrap();

        let emp1 = make_table(&[(3, 50.0, "simple", 2.5)]);
        let obs1 = make_table(&[
            (1, 100.0, "simple", 5.0),
            (2, 250.0, "complex", 11.25),
            (3, 50.0, "simple", 2.5),
        ]);
        store
            .save_interval(1, Some(&obs1), Some(&emp1), &BTreeMap::new(), false)
            .unwrap();

        let obs2 = make_table(&[(2, 250.0, "complex", 11.25), (3, 50.0, "simple", 1.8)]);
        store
            .save_interval(2, Some(&obs2), None, &BTreeMap::new(), false)
            .unwrap();

        let emp3 = make_table(&[(4, 400.0, "complex", 20.0)]);
        let obs3 = make_table(&[
            (2, 250.0, "complex", 11.0),
            (3, 50.0, "simple", 1.8),
            (4, 400.0, "complex", 20.0),
        ]);
        store
            .save_interval(3, Some(&obs3), Some(&emp3), &BTreeMap::new(), true)
            .unwrap();

        let reopened = CountingStore::open_or_create(&dir, Some(3)).unwrap();
        assert_eq!(
            reopened.get_saved_interval_numbers(),
            (vec![0, 1, 2, 3], vec![0, 1, 3])
        );

        let g_obs2 = reopened.load_observed(2).unwrap();
        assert_eq!(g_obs2.ids, vec![2, 3]);
        assert!(
            g_obs2.columns["measured_rim_height"]
                .get(0)
                .bit_eq(&CellValue::F64(Some(11.25)))
        );
        assert!(
            g_obs2.columns["morphology_type"]
                .get(0)
                .bit_eq(&CellValue::Str(Some("complex".into())))
        );

        let g_obs3 = reopened.load_observed(3).unwrap();
        assert_eq!(g_obs3.ids, vec![2, 3, 4]);

        let g_emp1 = reopened.load_emplaced(1).unwrap();
        assert_eq!(g_emp1.ids, vec![3]);
        assert!(reopened.load_emplaced(2).unwrap().is_empty());

        let mut reopened_mut = CountingStore::open_or_create(&dir, Some(3)).unwrap();
        reopened_mut.truncate_from(2).unwrap();
        assert_eq!(
            reopened_mut.get_saved_interval_numbers(),
            (vec![0, 1], vec![0, 1])
        );

        // Reopen-and-append (warms `LastObservedTable` from disk), full wipeout tombstone interval, and column projection
        let obs2_empty = CraterTable::default();
        reopened_mut
            .save_interval(2, Some(&obs2_empty), None, &BTreeMap::new(), true)
            .unwrap();
        assert!(reopened_mut.load_observed(2).unwrap().is_empty());

        let emp3_new = make_table(&[(5, 180.0, "simple", 9.0), (6, 320.0, "complex", 15.5)]);
        reopened_mut
            .save_interval(3, Some(&emp3_new), Some(&emp3_new), &BTreeMap::new(), true)
            .unwrap();

        let proj_ids_only = reopened_mut.load_emplaced_columns(3, Some(&[])).unwrap();
        assert_eq!(proj_ids_only.ids, vec![5, 6]);
        assert!(proj_ids_only.columns.is_empty());

        let proj_diam = reopened_mut
            .load_observed_columns(3, Some(&["diameter".to_string()]))
            .unwrap();
        assert_eq!(proj_diam.ids, vec![5, 6]);
        assert_eq!(proj_diam.columns.len(), 1);
        assert!(
            proj_diam.columns["diameter"]
                .get(0)
                .bit_eq(&CellValue::F64(Some(180.0)))
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
