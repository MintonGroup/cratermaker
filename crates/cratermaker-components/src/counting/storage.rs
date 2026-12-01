//! Pure-Rust Apache Parquet sharded crater counting store (fully columnar, low-memory).
//!
//! Splits crater records into:
//! - `catalog_<interval:06d>.parquet`: Append-only fixed crater properties written ONCE per crater `id`
//!   (with `interval_emplaced` replacing separate `emplaced_craters*.nc` files).
//! - `observed_<interval:06d>.parquet`: Keyframe + sparse delta log of evolving/measured crater states
//!   (only writing rows when a crater appears, changes measured values, or is removed).
//! - `cratermaker_counting_index.json`: Atomically written manifest for O(1) interval & time-variable queries.

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int64Type, UInt64Type};
use arrow_array::{
    Array, ArrayRef, BooleanArray, Float64Array, Int64Array, RecordBatch, StringArray, UInt64Array,
};
use arrow_schema::{DataType as ArrowDataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};

/// A typed nullable column value for crater tables.
#[derive(Clone, Debug)]
pub enum CellValue {
    F64(Option<f64>),
    I64(Option<i64>),
    U64(Option<u64>),
    Bool(Option<bool>),
    Str(Option<String>),
}

impl CellValue {
    pub fn bit_eq(&self, other: &Self) -> bool {
        match (self, other) {
            (CellValue::F64(a), CellValue::F64(b)) => match (a, b) {
                (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
                (None, None) => true,
                _ => false,
            },
            (CellValue::I64(a), CellValue::I64(b)) => a == b,
            (CellValue::U64(a), CellValue::U64(b)) => a == b,
            (CellValue::Bool(a), CellValue::Bool(b)) => a == b,
            (CellValue::Str(a), CellValue::Str(b)) => a == b,
            _ => false,
        }
    }

    pub fn is_none(&self) -> bool {
        matches!(
            self,
            CellValue::F64(None)
                | CellValue::I64(None)
                | CellValue::U64(None)
                | CellValue::Bool(None)
                | CellValue::Str(None)
        )
    }

    pub fn col_kind(&self) -> ColKind {
        match self {
            CellValue::F64(_) => ColKind::F64,
            CellValue::I64(_) => ColKind::I64,
            CellValue::U64(_) => ColKind::U64,
            CellValue::Bool(_) => ColKind::Bool,
            CellValue::Str(_) => ColKind::Str,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ColKind {
    F64,
    I64,
    U64,
    Bool,
    Str,
}

impl ColKind {
    fn arrow_type(self) -> ArrowDataType {
        match self {
            ColKind::F64 => ArrowDataType::Float64,
            ColKind::I64 => ArrowDataType::Int64,
            ColKind::U64 => ArrowDataType::UInt64,
            ColKind::Bool => ArrowDataType::Boolean,
            ColKind::Str => ArrowDataType::Utf8,
        }
    }
}

/// Typed nullable column vector for a `CraterTable`.
#[derive(Clone, Debug)]
pub enum ColData {
    F64(Vec<Option<f64>>),
    I64(Vec<Option<i64>>),
    U64(Vec<Option<u64>>),
    Bool(Vec<Option<bool>>),
    Str(Vec<Option<String>>),
}

impl ColData {
    pub fn kind(&self) -> ColKind {
        match self {
            ColData::F64(_) => ColKind::F64,
            ColData::I64(_) => ColKind::I64,
            ColData::U64(_) => ColKind::U64,
            ColData::Bool(_) => ColKind::Bool,
            ColData::Str(_) => ColKind::Str,
        }
    }

    pub fn len(&self) -> usize {
        match self {
            ColData::F64(v) => v.len(),
            ColData::I64(v) => v.len(),
            ColData::U64(v) => v.len(),
            ColData::Bool(v) => v.len(),
            ColData::Str(v) => v.len(),
        }
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn get(&self, idx: usize) -> CellValue {
        match self {
            ColData::F64(v) => CellValue::F64(v[idx]),
            ColData::I64(v) => CellValue::I64(v[idx]),
            ColData::U64(v) => CellValue::U64(v[idx]),
            ColData::Bool(v) => CellValue::Bool(v[idx]),
            ColData::Str(v) => CellValue::Str(v[idx].clone()),
        }
    }

    fn new_nulls(kind: ColKind, n: usize) -> Self {
        match kind {
            ColKind::F64 => ColData::F64(vec![None; n]),
            ColKind::I64 => ColData::I64(vec![None; n]),
            ColKind::U64 => ColData::U64(vec![None; n]),
            ColKind::Bool => ColData::Bool(vec![None; n]),
            ColKind::Str => ColData::Str(vec![None; n]),
        }
    }

    fn push_null(&mut self) {
        match self {
            ColData::F64(v) => v.push(None),
            ColData::I64(v) => v.push(None),
            ColData::U64(v) => v.push(None),
            ColData::Bool(v) => v.push(None),
            ColData::Str(v) => v.push(None),
        }
    }

    fn push_from(&mut self, other: &ColData, idx: usize) -> Result<(), String> {
        match (self, other) {
            (ColData::F64(dst), ColData::F64(src)) => dst.push(src[idx]),
            (ColData::I64(dst), ColData::I64(src)) => dst.push(src[idx]),
            (ColData::U64(dst), ColData::U64(src)) => dst.push(src[idx]),
            (ColData::Bool(dst), ColData::Bool(src)) => dst.push(src[idx]),
            (ColData::Str(dst), ColData::Str(src)) => dst.push(src[idx].clone()),
            (ColData::F64(dst), ColData::I64(src)) => dst.push(src[idx].map(|x| x as f64)),
            (ColData::F64(dst), ColData::U64(src)) => dst.push(src[idx].map(|x| x as f64)),
            (dst, src) => {
                return Err(format!(
                    "Column type mismatch: expected {:?}, got {:?}",
                    dst.kind(),
                    src.kind()
                ));
            }
        }
        Ok(())
    }

    fn extend_from(&mut self, other: &ColData) -> Result<(), String> {
        match (self, other) {
            (ColData::F64(dst), ColData::F64(src)) => dst.extend_from_slice(src),
            (ColData::I64(dst), ColData::I64(src)) => dst.extend_from_slice(src),
            (ColData::U64(dst), ColData::U64(src)) => dst.extend_from_slice(src),
            (ColData::Bool(dst), ColData::Bool(src)) => dst.extend_from_slice(src),
            (ColData::Str(dst), ColData::Str(src)) => dst.extend(src.iter().cloned()),
            (ColData::F64(dst), ColData::I64(src)) => {
                dst.extend(src.iter().map(|x| x.map(|n| n as f64)))
            }
            (ColData::F64(dst), ColData::U64(src)) => {
                dst.extend(src.iter().map(|x| x.map(|n| n as f64)))
            }
            (dst, src) => {
                return Err(format!(
                    "Column type mismatch: expected {:?}, got {:?}",
                    dst.kind(),
                    src.kind()
                ));
            }
        }
        Ok(())
    }

    fn filter_by_mask(&self, mask: &[bool]) -> Self {
        match self {
            ColData::F64(v) => ColData::F64(
                v.iter()
                    .zip(mask.iter())
                    .filter_map(|(&x, &keep)| keep.then_some(x))
                    .collect(),
            ),
            ColData::I64(v) => ColData::I64(
                v.iter()
                    .zip(mask.iter())
                    .filter_map(|(&x, &keep)| keep.then_some(x))
                    .collect(),
            ),
            ColData::U64(v) => ColData::U64(
                v.iter()
                    .zip(mask.iter())
                    .filter_map(|(&x, &keep)| keep.then_some(x))
                    .collect(),
            ),
            ColData::Bool(v) => ColData::Bool(
                v.iter()
                    .zip(mask.iter())
                    .filter_map(|(&x, &keep)| keep.then_some(x))
                    .collect(),
            ),
            ColData::Str(v) => ColData::Str(
                v.iter()
                    .zip(mask.iter())
                    .filter_map(|(x, &keep)| keep.then(|| x.clone()))
                    .collect(),
            ),
        }
    }

    fn any_some(&self) -> bool {
        match self {
            ColData::F64(v) => v.iter().any(|x| x.is_some()),
            ColData::I64(v) => v.iter().any(|x| x.is_some()),
            ColData::U64(v) => v.iter().any(|x| x.is_some()),
            ColData::Bool(v) => v.iter().any(|x| x.is_some()),
            ColData::Str(v) => v.iter().any(|x| x.is_some()),
        }
    }

    fn to_arrow(&self) -> ArrayRef {
        match self {
            ColData::F64(v) => Arc::new(Float64Array::from(v.clone())),
            ColData::I64(v) => Arc::new(Int64Array::from(v.clone())),
            ColData::U64(v) => Arc::new(UInt64Array::from(v.clone())),
            ColData::Bool(v) => Arc::new(BooleanArray::from(v.clone())),
            ColData::Str(v) => Arc::new(StringArray::from(v.clone())),
        }
    }

    fn from_arrow(arr: &ArrayRef, kind: ColKind) -> Result<Self, String> {
        let n = arr.len();
        match kind {
            ColKind::F64 => {
                let a = arr.as_primitive::<Float64Type>();
                Ok(ColData::F64(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::I64 => {
                let a = arr.as_primitive::<Int64Type>();
                Ok(ColData::I64(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::U64 => {
                let a = arr.as_primitive::<UInt64Type>();
                Ok(ColData::U64(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::Bool => {
                let a = arr.as_boolean();
                Ok(ColData::Bool(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::Str => {
                let a = arr.as_string::<i32>();
                Ok(ColData::Str(
                    (0..n)
                        .map(|i| {
                            if a.is_null(i) {
                                None
                            } else {
                                Some(a.value(i).to_string())
                            }
                        })
                        .collect(),
                ))
            }
        }
    }
}

/// Columnar crater table (equivalent to `Counting.to_xarray` for one interval).
#[derive(Clone, Debug, Default)]
pub struct CraterTable {
    pub ids: Vec<u64>,
    pub columns: BTreeMap<String, ColData>,
}

impl CraterTable {
    pub fn is_empty(&self) -> bool {
        self.ids.is_empty()
    }

    pub fn len(&self) -> usize {
        self.ids.len()
    }
}

fn is_dynamic_column(name: &str) -> bool {
    name.starts_with("measured_")
        || matches!(
            name,
            "degradation_state" | "visibility" | "is_observable" | "crater_age"
        )
}

#[derive(Clone, Debug, Default)]
struct ColumnarCatalog {
    ids: Vec<u64>,
    interval_emplaced: Vec<i64>,
    columns: BTreeMap<String, ColData>,
}

impl ColumnarCatalog {
    fn len(&self) -> usize {
        self.ids.len()
    }

    fn schema_map(&self) -> BTreeMap<String, ColKind> {
        self.columns.iter().map(|(k, v)| (k.clone(), v.kind())).collect()
    }

    fn append_row_from_table(&mut self, id: u64, interval_emplaced: i64, tbl: &CraterTable, row_idx: usize) -> Result<(), String> {
        let cur_len = self.ids.len();
        // Ensure any new columns in `tbl` exist in `self.columns` backfilled with nulls
        for (k, col) in &tbl.columns {
            self.columns
                .entry(k.clone())
                .or_insert_with(|| ColData::new_nulls(col.kind(), cur_len));
        }
        self.ids.push(id);
        self.interval_emplaced.push(interval_emplaced);
        for (k, dst_col) in &mut self.columns {
            if let Some(src_col) = tbl.columns.get(k) {
                dst_col.push_from(src_col, row_idx)?;
            } else {
                dst_col.push_null();
            }
        }
        Ok(())
    }

    fn filter_by_mask(&self, mask: &[bool]) -> Self {
        let ids: Vec<u64> = self
            .ids
            .iter()
            .zip(mask.iter())
            .filter_map(|(&x, &keep)| keep.then_some(x))
            .collect();
        let interval_emplaced: Vec<i64> = self
            .interval_emplaced
            .iter()
            .zip(mask.iter())
            .filter_map(|(&x, &keep)| keep.then_some(x))
            .collect();
        let columns = self
            .columns
            .iter()
            .map(|(k, v)| (k.clone(), v.filter_by_mask(mask)))
            .collect();
        Self {
            ids,
            interval_emplaced,
            columns,
        }
    }
}

#[derive(Clone, Debug, Default)]
struct ColumnarObservedLog {
    intervals: Vec<i64>,
    ids: Vec<u64>,
    is_keyframe: Vec<bool>,
    is_removed: Vec<bool>,
    columns: BTreeMap<String, ColData>,
}

impl ColumnarObservedLog {
    fn len(&self) -> usize {
        self.ids.len()
    }

    fn schema_map(&self) -> BTreeMap<String, ColKind> {
        self.columns.iter().map(|(k, v)| (k.clone(), v.kind())).collect()
    }

    fn append_active_row(
        &mut self,
        interval: i64,
        id: u64,
        is_keyframe: bool,
        dyn_cols: &[(&String, &ColData)],
        row_idx: usize,
    ) -> Result<(), String> {
        let cur_len = self.ids.len();
        for &(k, col) in dyn_cols {
            self.columns
                .entry(k.clone())
                .or_insert_with(|| ColData::new_nulls(col.kind(), cur_len));
        }
        self.intervals.push(interval);
        self.ids.push(id);
        self.is_keyframe.push(is_keyframe);
        self.is_removed.push(false);
        for (k, dst_col) in &mut self.columns {
            if let Some(&(_, src_col)) = dyn_cols.iter().find(|&&(dk, _)| dk == k) {
                dst_col.push_from(src_col, row_idx)?;
            } else {
                dst_col.push_null();
            }
        }
        Ok(())
    }

    fn append_tombstone(&mut self, interval: i64, id: u64) {
        self.intervals.push(interval);
        self.ids.push(id);
        self.is_keyframe.push(false);
        self.is_removed.push(true);
        for dst_col in self.columns.values_mut() {
            dst_col.push_null();
        }
    }

    fn filter_by_mask(&self, mask: &[bool]) -> Self {
        let intervals = self
            .intervals
            .iter()
            .zip(mask.iter())
            .filter_map(|(&x, &keep)| keep.then_some(x))
            .collect();
        let ids = self
            .ids
            .iter()
            .zip(mask.iter())
            .filter_map(|(&x, &keep)| keep.then_some(x))
            .collect();
        let is_keyframe = self
            .is_keyframe
            .iter()
            .zip(mask.iter())
            .filter_map(|(&x, &keep)| keep.then_some(x))
            .collect();
        let is_removed = self
            .is_removed
            .iter()
            .zip(mask.iter())
            .filter_map(|(&x, &keep)| keep.then_some(x))
            .collect();
        let columns = self
            .columns
            .iter()
            .map(|(k, v)| (k.clone(), v.filter_by_mask(mask)))
            .collect();
        Self {
            intervals,
            ids,
            is_keyframe,
            is_removed,
            columns,
        }
    }
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct CatalogShardMeta {
    file: String,
    start_interval: i64,
    min_interval: i64,
    max_interval: i64,
    intervals: Vec<i64>,
    schema: BTreeMap<String, ColKind>,
    n_rows: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct ObservedShardMeta {
    file: String,
    keyframe_interval: i64,
    intervals: Vec<i64>,
    schema: BTreeMap<String, ColKind>,
    n_rows: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
struct CountingManifest {
    format: String,
    shard_size: Option<usize>,
    observed_intervals: Vec<i64>,
    emplaced_intervals: Vec<i64>,
    time_variables: BTreeMap<i64, BTreeMap<String, f64>>,
    catalog_shards: Vec<CatalogShardMeta>,
    observed_shards: Vec<ObservedShardMeta>,
}

impl Default for CountingManifest {
    fn default() -> Self {
        Self {
            format: "cratermaker-parquet-counting-v1".to_string(),
            shard_size: Some(50),
            observed_intervals: Vec::new(),
            emplaced_intervals: Vec::new(),
            time_variables: BTreeMap::new(),
            catalog_shards: Vec::new(),
            observed_shards: Vec::new(),
        }
    }
}

fn parquet_writer_props() -> WriterProperties {
    WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3).unwrap()))
        .build()
}

fn write_parquet_atomic(path: &Path, batch: &RecordBatch) -> Result<(), String> {
    let tmp = path.with_extension("parquet.tmp");
    {
        let file = File::create(&tmp).map_err(|e| format!("Failed to create {tmp:?}: {e}"))?;
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(parquet_writer_props()))
            .map_err(|e| format!("Failed to init ArrowWriter: {e}"))?;
        writer
            .write(batch)
            .map_err(|e| format!("Failed to write Parquet batch: {e}"))?;
        writer
            .close()
            .map_err(|e| format!("Failed to close Parquet writer: {e}"))?;
    }
    fs::rename(&tmp, path).map_err(|e| format!("Failed to rename {tmp:?} -> {path:?}: {e}"))?;
    Ok(())
}

fn read_parquet_batches(path: &Path) -> Result<Vec<RecordBatch>, String> {
    let file = File::open(path).map_err(|e| format!("Failed to open {path:?}: {e}"))?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)
        .map_err(|e| format!("Failed to open Parquet reader for {path:?}: {e}"))?
        .build()
        .map_err(|e| format!("Failed to build Parquet reader for {path:?}: {e}"))?;
    let mut out = Vec::new();
    for batch_res in reader {
        out.push(batch_res.map_err(|e| format!("Failed to read Parquet batch from {path:?}: {e}"))?);
    }
    Ok(out)
}

fn write_catalog_parquet(path: &Path, cat: &ColumnarCatalog) -> Result<(), String> {
    let mut fields = vec![
        Field::new("id", ArrowDataType::UInt64, false),
        Field::new("interval_emplaced", ArrowDataType::Int64, false),
    ];
    let mut arrays: Vec<ArrayRef> = vec![
        Arc::new(UInt64Array::from(cat.ids.clone())),
        Arc::new(Int64Array::from(cat.interval_emplaced.clone())),
    ];
    for (k, col) in &cat.columns {
        fields.push(Field::new(k, col.kind().arrow_type(), true));
        arrays.push(col.to_arrow());
    }
    let schema = Arc::new(Schema::new(fields));
    let batch = RecordBatch::try_new(schema, arrays)
        .map_err(|e| format!("Failed to build catalog RecordBatch: {e}"))?;
    write_parquet_atomic(path, &batch)
}

fn read_catalog_parquet(
    path: &Path,
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<ColumnarCatalog, String> {
    let batches = read_parquet_batches(path)?;
    let mut out = ColumnarCatalog::default();
    for (k, &kind) in schema_map {
        out.columns.insert(k.clone(), ColData::new_nulls(kind, 0));
    }
    for batch in batches {
        let ids = batch
            .column_by_name("id")
            .ok_or("Missing 'id' column in catalog shard")?
            .as_primitive::<UInt64Type>();
        let ivs = batch
            .column_by_name("interval_emplaced")
            .ok_or("Missing 'interval_emplaced' column in catalog shard")?
            .as_primitive::<Int64Type>();
        out.ids.extend(ids.values().iter().copied());
        out.interval_emplaced.extend(ivs.values().iter().copied());
        for (k, &kind) in schema_map {
            if let Some(arr) = batch.column_by_name(k) {
                let col = ColData::from_arrow(arr, kind)?;
                out.columns.get_mut(k).unwrap().extend_from(&col)?;
            } else {
                let n = batch.num_rows();
                let dst = out.columns.get_mut(k).unwrap();
                for _ in 0..n {
                    dst.push_null();
                }
            }
        }
    }
    Ok(out)
}

fn write_observed_parquet(path: &Path, log: &ColumnarObservedLog) -> Result<(), String> {
    let mut fields = vec![
        Field::new("interval", ArrowDataType::Int64, false),
        Field::new("id", ArrowDataType::UInt64, false),
        Field::new("is_keyframe", ArrowDataType::Boolean, false),
        Field::new("is_removed", ArrowDataType::Boolean, false),
    ];
    let mut arrays: Vec<ArrayRef> = vec![
        Arc::new(Int64Array::from(log.intervals.clone())),
        Arc::new(UInt64Array::from(log.ids.clone())),
        Arc::new(BooleanArray::from(log.is_keyframe.clone())),
        Arc::new(BooleanArray::from(log.is_removed.clone())),
    ];
    for (k, col) in &log.columns {
        fields.push(Field::new(k, col.kind().arrow_type(), true));
        arrays.push(col.to_arrow());
    }
    let schema = Arc::new(Schema::new(fields));
    let batch = RecordBatch::try_new(schema, arrays)
        .map_err(|e| format!("Failed to build observed RecordBatch: {e}"))?;
    write_parquet_atomic(path, &batch)
}

fn read_observed_parquet(
    path: &Path,
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<ColumnarObservedLog, String> {
    let batches = read_parquet_batches(path)?;
    let mut out = ColumnarObservedLog::default();
    for (k, &kind) in schema_map {
        out.columns.insert(k.clone(), ColData::new_nulls(kind, 0));
    }
    for batch in batches {
        let ivs = batch
            .column_by_name("interval")
            .ok_or("Missing 'interval' column in observed shard")?
            .as_primitive::<Int64Type>();
        let ids = batch
            .column_by_name("id")
            .ok_or("Missing 'id' column in observed shard")?
            .as_primitive::<UInt64Type>();
        let kfs = batch
            .column_by_name("is_keyframe")
            .ok_or("Missing 'is_keyframe' column in observed shard")?
            .as_boolean();
        let rems = batch
            .column_by_name("is_removed")
            .ok_or("Missing 'is_removed' column in observed shard")?
            .as_boolean();

        out.intervals.extend(ivs.values().iter().copied());
        out.ids.extend(ids.values().iter().copied());
        for i in 0..batch.num_rows() {
            out.is_keyframe.push(kfs.value(i));
            out.is_removed.push(rems.value(i));
        }
        for (k, &kind) in schema_map {
            if let Some(arr) = batch.column_by_name(k) {
                let col = ColData::from_arrow(arr, kind)?;
                out.columns.get_mut(k).unwrap().extend_from(&col)?;
            } else {
                let n = batch.num_rows();
                let dst = out.columns.get_mut(k).unwrap();
                for _ in 0..n {
                    dst.push_null();
                }
            }
        }
    }
    Ok(out)
}

/// Cached read-side columnar catalog shard + O(1) id lookup table.
struct CachedCatalogShard {
    data: ColumnarCatalog,
    id_to_row: HashMap<u64, usize>,
}

/// Pure-Rust Apache Parquet sharded store for Cratermaker `Counting` data.
pub struct CountingStore {
    root_dir: PathBuf,
    manifest: CountingManifest,
    /// Lightweight set of crater IDs already recorded in catalog shards (8 bytes/crater).
    known_ids: Option<HashSet<u64>>,
    /// Active (unsealed) catalog shard held columnar in memory.
    active_catalog: Option<ColumnarCatalog>,
    active_catalog_dirty: bool,
    /// Active (unsealed) observed shard held columnar in memory.
    active_observed: Option<ColumnarObservedLog>,
    active_observed_dirty: bool,
    /// Last interval's observed evolving state (`id -> Vec<CellValue>` ordered by `last_observed_cols`).
    last_observed_cols: Vec<String>,
    last_observed_rows: Option<HashMap<u64, Vec<CellValue>>>,
    /// Read cache for catalog shards (file -> columnar data + id->row map) so repeated `load_observed` is O(1).
    read_catalog_cache: Mutex<HashMap<String, Arc<CachedCatalogShard>>>,
    /// Read cache for observed shards.
    read_observed_cache: Mutex<HashMap<String, Arc<ColumnarObservedLog>>>,
}

impl CountingStore {
    pub fn open_or_create(
        root_dir: impl AsRef<Path>,
        shard_size: Option<usize>,
    ) -> Result<Self, String> {
        let root_dir = root_dir.as_ref().to_path_buf();
        fs::create_dir_all(&root_dir)
            .map_err(|e| format!("Failed to create counting store dir: {e}"))?;

        let manifest_path = root_dir.join("cratermaker_counting_index.json");
        let manifest = if manifest_path.exists() {
            let txt = fs::read_to_string(&manifest_path)
                .map_err(|e| format!("Failed to read counting manifest: {e}"))?;
            serde_json::from_str(&txt)
                .map_err(|e| format!("Failed to parse counting manifest: {e}"))?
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
            last_observed_cols: Vec::new(),
            last_observed_rows: None,
            read_catalog_cache: Mutex::new(HashMap::new()),
            read_observed_cache: Mutex::new(HashMap::new()),
        })
    }

    fn write_manifest_atomic(root_dir: &Path, manifest: &CountingManifest) -> Result<(), String> {
        let target = root_dir.join("cratermaker_counting_index.json");
        let tmp = root_dir.join(".cratermaker_counting_index.json.tmp");
        let json = serde_json::to_string_pretty(manifest)
            .map_err(|e| format!("Counting manifest serialize error: {e}"))?;
        fs::write(&tmp, json).map_err(|e| format!("Failed to write temp counting manifest: {e}"))?;
        fs::rename(&tmp, &target).map_err(|e| format!("Failed to rename counting manifest: {e}"))?;
        Ok(())
    }

    fn save_manifest(&self) -> Result<(), String> {
        Self::write_manifest_atomic(&self.root_dir, &self.manifest)
    }

    /// Flush any pending in-memory active shard buffers to disk.
    pub fn flush(&mut self) -> Result<(), String> {
        if self.active_catalog_dirty {
            if let (Some(meta), Some(cat)) =
                (self.manifest.catalog_shards.last_mut(), self.active_catalog.as_ref())
            {
                meta.schema = cat.schema_map();
                meta.n_rows = cat.len();
                let path = self.root_dir.join(&meta.file);
                write_catalog_parquet(&path, cat)?;
                self.read_catalog_cache.lock().unwrap().remove(&meta.file);
            }
            self.active_catalog_dirty = false;
        }
        if self.active_observed_dirty {
            if let (Some(meta), Some(obs)) =
                (self.manifest.observed_shards.last_mut(), self.active_observed.as_ref())
            {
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

    fn ensure_known_ids(&mut self) -> Result<(), String> {
        if self.known_ids.is_some() {
            return Ok(());
        }
        let mut set = HashSet::new();
        for shard in &self.manifest.catalog_shards {
            // Read ONLY the `id` column from each catalog shard
            let path = self.root_dir.join(&shard.file);
            let batches = read_parquet_batches(&path)?;
            for batch in batches {
                if let Some(col) = batch.column_by_name("id") {
                    for &id in col.as_primitive::<UInt64Type>().values() {
                        set.insert(id);
                    }
                }
            }
        }
        self.known_ids = Some(set);
        Ok(())
    }

    fn ensure_active_catalog(&mut self) -> Result<(), String> {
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

    fn ensure_active_observed(&mut self) -> Result<(), String> {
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

    fn get_cached_catalog_shard(&self, meta: &CatalogShardMeta) -> Result<Arc<CachedCatalogShard>, String> {
        if let Some(cached) = self.read_catalog_cache.lock().unwrap().get(&meta.file) {
            return Ok(Arc::clone(cached));
        }
        let data = read_catalog_parquet(&self.root_dir.join(&meta.file), &meta.schema)?;
        let mut id_to_row = HashMap::with_capacity(data.ids.len());
        for (idx, &id) in data.ids.iter().enumerate() {
            id_to_row.entry(id).or_insert(idx);
        }
        let entry = Arc::new(CachedCatalogShard { data, id_to_row });
        self.read_catalog_cache
            .lock().unwrap()
            .insert(meta.file.clone(), Arc::clone(&entry));
        Ok(entry)
    }

    fn get_cached_observed_shard(&self, meta: &ObservedShardMeta) -> Result<Arc<ColumnarObservedLog>, String> {
        if let Some(cached) = self.read_observed_cache.lock().unwrap().get(&meta.file) {
            return Ok(Arc::clone(cached));
        }
        let data = Arc::new(read_observed_parquet(
            &self.root_dir.join(&meta.file),
            &meta.schema,
        )?);
        self.read_observed_cache
            .lock().unwrap()
            .insert(meta.file.clone(), Arc::clone(&data));
        Ok(data)
    }

    /// Truncate any saved counting data at or after `interval`.
    pub fn truncate_from(&mut self, interval: i64) -> Result<(), String> {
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
                let mask: Vec<bool> = data.interval_emplaced.iter().map(|&iv| iv < interval).collect();
                let kept = data.filter_by_mask(&mask);
                shard.intervals.retain(|&iv| iv < interval);
                if kept.len() == 0 {
                    let _ = fs::remove_file(&path);
                } else {
                    shard.n_rows = kept.len();
                    shard.max_interval = shard.intervals.last().copied().unwrap_or(shard.start_interval);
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
        self.last_observed_rows = None;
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
    ) -> Result<(), String> {
        let max_obs = self.manifest.observed_intervals.last().copied();
        let max_emp = self.manifest.emplaced_intervals.last().copied();
        let max_any = match (max_obs, max_emp) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        };
        if let Some(m) = max_any {
            if interval <= m {
                self.truncate_from(interval)?;
            }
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
                    if let (Some(meta), Some(cat)) =
                        (self.manifest.catalog_shards.last_mut(), self.active_catalog.as_ref())
                    {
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

            if let Some(emp) = emplaced {
                if !emp.is_empty() {
                    for (i, &id) in emp.ids.iter().enumerate() {
                        known.insert(id);
                        cat.append_row_from_table(id, interval, emp, i)?;
                    }
                    self.manifest.emplaced_intervals.push(interval);
                }
            }
            if let Some(obs) = observed {
                if !obs.is_empty() {
                    for (i, &id) in obs.ids.iter().enumerate() {
                        if known.insert(id) {
                            cat.append_row_from_table(id, -1, obs, i)?;
                        }
                    }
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
            if !obs.is_empty() {
                let dyn_cols: Vec<(&String, &ColData)> = obs
                    .columns
                    .iter()
                    .filter(|(k, _)| is_dynamic_column(k))
                    .collect();
                let dyn_col_names: Vec<String> = dyn_cols.iter().map(|(k, _)| (*k).clone()).collect();

                // Warm last_observed_rows if reopening an existing store
                if self.last_observed_rows.is_none() {
                    if let Some(&prev_iv) = self.manifest.observed_intervals.last() {
                        let (cols, rows) = self.reconstruct_observed_evolving_rows(prev_iv)?;
                        self.last_observed_cols = cols;
                        self.last_observed_rows = Some(rows);
                    }
                }

                let need_new_obs_shard = match self.manifest.observed_shards.last() {
                    None => true,
                    Some(last) => {
                        self.manifest
                            .shard_size
                            .is_some_and(|sz| last.intervals.len() >= sz)
                            || self.last_observed_cols != dyn_col_names
                    }
                };

                if need_new_obs_shard {
                    if self.active_observed_dirty {
                        if let (Some(meta), Some(olog)) =
                            (self.manifest.observed_shards.last_mut(), self.active_observed.as_ref())
                        {
                            meta.schema = olog.schema_map();
                            meta.n_rows = olog.len();
                            write_observed_parquet(&self.root_dir.join(&meta.file), olog)?;
                            self.read_observed_cache.lock().unwrap().remove(&meta.file);
                        }
                        self.active_observed_dirty = false;
                    }
                    let mut olog = ColumnarObservedLog::default();
                    let mut cur_map = HashMap::with_capacity(obs.ids.len());
                    for (i, &id) in obs.ids.iter().enumerate() {
                        olog.append_active_row(interval, id, true, &dyn_cols, i)?;
                        let vals: Vec<CellValue> =
                            dyn_cols.iter().map(|(_, col)| col.get(i)).collect();
                        cur_map.insert(id, vals);
                    }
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
                    self.last_observed_cols = dyn_col_names;
                    self.last_observed_rows = Some(cur_map);
                } else {
                    self.ensure_active_observed()?;
                    let olog = self.active_observed.as_mut().unwrap();
                    let prev_map = self.last_observed_rows.as_ref();
                    let mut cur_map = HashMap::with_capacity(obs.ids.len());

                    for (i, &id) in obs.ids.iter().enumerate() {
                        let vals: Vec<CellValue> =
                            dyn_cols.iter().map(|(_, col)| col.get(i)).collect();
                        let unchanged = match prev_map.and_then(|pm| pm.get(&id)) {
                            Some(pv) => {
                                pv.len() == vals.len()
                                    && pv.iter().zip(vals.iter()).all(|(a, b)| a.bit_eq(b))
                            }
                            None => false,
                        };
                        if !unchanged {
                            olog.append_active_row(interval, id, false, &dyn_cols, i)?;
                        }
                        cur_map.insert(id, vals);
                    }

                    if let Some(pm) = prev_map {
                        for &old_id in pm.keys() {
                            if !cur_map.contains_key(&old_id) {
                                olog.append_tombstone(interval, old_id);
                            }
                        }
                    }

                    let meta = self.manifest.observed_shards.last_mut().unwrap();
                    meta.intervals.push(interval);
                    meta.schema = olog.schema_map();
                    meta.n_rows = olog.len();
                    self.active_observed_dirty = true;
                    self.last_observed_rows = Some(cur_map);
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

    pub fn get_saved_interval_numbers(&self) -> (Vec<i64>, Vec<i64>) {
        (
            self.manifest.observed_intervals.clone(),
            self.manifest.emplaced_intervals.clone(),
        )
    }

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

    fn reconstruct_observed_evolving_rows(
        &self,
        interval: i64,
    ) -> Result<(Vec<String>, HashMap<u64, Vec<CellValue>>), String> {
        let shard = self
            .manifest
            .observed_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
            .ok_or_else(|| format!("Observed interval {interval} not found"))?;
        let olog = self.get_cached_observed_shard(shard)?;
        let col_names: Vec<String> = olog.columns.keys().cloned().collect();
        let col_refs: Vec<&ColData> = col_names.iter().map(|k| &olog.columns[k]).collect();

        let mut active: HashMap<u64, usize> = HashMap::new();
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

        let mut out = HashMap::with_capacity(active.len());
        for (id, row_i) in active {
            let vals: Vec<CellValue> = col_refs.iter().map(|c| c.get(row_i)).collect();
            out.insert(id, vals);
        }
        Ok((col_names, out))
    }

    /// Load the exact `emplaced` crater table for `interval` (columnar, fast).
    pub fn load_emplaced(&self, interval: i64) -> Result<CraterTable, String> {
        if !self.manifest.emplaced_intervals.contains(&interval) {
            return Ok(CraterTable::default());
        }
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
            for (k, col) in &cat.columns {
                out_cols
                    .entry(k.clone())
                    .or_insert_with(|| ColData::new_nulls(col.kind(), prev_len));
            }
            for &ri in &matched_idx {
                out_ids.push(cat.ids[ri]);
                for (k, dst_col) in &mut out_cols {
                    if let Some(src_col) = cat.columns.get(k) {
                        dst_col.push_from(src_col, ri)?;
                    } else {
                        dst_col.push_null();
                    }
                }
            }
        }

        if out_ids.is_empty() {
            return Ok(CraterTable::default());
        }
        // Sort by id (matches Counting.to_xarray) and drop all-null columns
        let mut order: Vec<usize> = (0..out_ids.len()).collect();
        order.sort_unstable_by_key(|&i| out_ids[i]);
        let sorted_ids: Vec<u64> = order.iter().map(|&i| out_ids[i]).collect();
        let mut sorted_cols = BTreeMap::new();
        for (k, col) in out_cols {
            if !col.any_some() {
                continue;
            }
            let mut c = ColData::new_nulls(col.kind(), 0);
            for &i in &order {
                c.push_from(&col, i)?;
            }
            sorted_cols.insert(k, c);
        }
        Ok(CraterTable {
            ids: sorted_ids,
            columns: sorted_cols,
        })
    }

    /// Load the exact `observed` crater table for `interval` (columnar, cached catalog joins).
    pub fn load_observed(&self, interval: i64) -> Result<CraterTable, String> {
        if !self.manifest.observed_intervals.contains(&interval) {
            return Ok(CraterTable::default());
        }
        let shard = self
            .manifest
            .observed_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
            .ok_or_else(|| format!("Observed interval {interval} not found"))?;
        let olog = self.get_cached_observed_shard(shard)?;

        // Replay log up to `interval`, tracking last row index per surviving id
        let mut active_row: HashMap<u64, usize> = HashMap::new();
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
                if !olog.columns.contains_key(k) {
                    fixed_kinds.entry(k.clone()).or_insert(kind);
                }
            }
            cat_shards.push(cached);
        }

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

        let mut out_cols: BTreeMap<String, ColData> = BTreeMap::new();

        // Populate fixed columns from catalog shards
        for (k, kind) in fixed_kinds {
            let mut dst = ColData::new_nulls(kind, 0);
            for loc in &id_loc {
                if let Some((si, ri)) = *loc {
                    if let Some(src_col) = cat_shards[si].data.columns.get(&k) {
                        dst.push_from(src_col, ri)?;
                        continue;
                    }
                }
                dst.push_null();
            }
            if dst.any_some() {
                out_cols.insert(k, dst);
            }
        }

        // Populate evolving/measured columns from observed log
        for (k, src_col) in &olog.columns {
            let mut dst = ColData::new_nulls(src_col.kind(), 0);
            for &id in &sorted_ids {
                let ri = active_row[&id];
                dst.push_from(src_col, ri)?;
            }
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
        assert!(g_obs2.columns["measured_rim_height"]
            .get(0)
            .bit_eq(&CellValue::F64(Some(11.25))));
        assert!(g_obs2.columns["morphology_type"]
            .get(0)
            .bit_eq(&CellValue::Str(Some("complex".into()))));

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

        let _ = fs::remove_dir_all(&dir);
    }
}
