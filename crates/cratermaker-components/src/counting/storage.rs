//! Pure-Rust Apache Parquet sharded crater counting store.
//!
//! Eliminates per-interval file explosion and immutable crater duplication by splitting
//! crater records into:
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
use std::sync::Arc;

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
    /// Bit-exact equality (treating NaN == NaN and comparing f64 by raw bits).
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

    pub fn none_of_kind(&self) -> Self {
        match self {
            CellValue::F64(_) => CellValue::F64(None),
            CellValue::I64(_) => CellValue::I64(None),
            CellValue::U64(_) => CellValue::U64(None),
            CellValue::Bool(_) => CellValue::Bool(None),
            CellValue::Str(_) => CellValue::Str(None),
        }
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

    fn none_cell(self) -> CellValue {
        match self {
            ColKind::F64 => CellValue::F64(None),
            ColKind::I64 => CellValue::I64(None),
            ColKind::U64 => CellValue::U64(None),
            ColKind::Bool => CellValue::Bool(None),
            ColKind::Str => CellValue::Str(None),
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

    fn new_empty(kind: ColKind) -> Self {
        match kind {
            ColKind::F64 => ColData::F64(Vec::new()),
            ColKind::I64 => ColData::I64(Vec::new()),
            ColKind::U64 => ColData::U64(Vec::new()),
            ColKind::Bool => ColData::Bool(Vec::new()),
            ColKind::Str => ColData::Str(Vec::new()),
        }
    }

    fn push(&mut self, val: CellValue) -> Result<(), String> {
        match (self, val) {
            (ColData::F64(v), CellValue::F64(x)) => v.push(x),
            (ColData::I64(v), CellValue::I64(x)) => v.push(x),
            (ColData::U64(v), CellValue::U64(x)) => v.push(x),
            (ColData::Bool(v), CellValue::Bool(x)) => v.push(x),
            (ColData::Str(v), CellValue::Str(x)) => v.push(x),
            (ColData::F64(v), CellValue::I64(x)) => v.push(x.map(|n| n as f64)),
            (ColData::F64(v), CellValue::U64(x)) => v.push(x.map(|n| n as f64)),
            (dst, src) => {
                if src.is_none() {
                    match dst {
                        ColData::F64(v) => v.push(None),
                        ColData::I64(v) => v.push(None),
                        ColData::U64(v) => v.push(None),
                        ColData::Bool(v) => v.push(None),
                        ColData::Str(v) => v.push(None),
                    }
                } else {
                    return Err(format!(
                        "Column type mismatch: expected {:?}, got {:?}",
                        dst.kind(),
                        src.col_kind()
                    ));
                }
            }
        }
        Ok(())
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

    /// Convert columnar table to row map keyed by crater `id`.
    fn to_row_map(&self) -> BTreeMap<u64, BTreeMap<String, CellValue>> {
        let mut out = BTreeMap::new();
        for (i, &id) in self.ids.iter().enumerate() {
            let mut row = BTreeMap::new();
            for (k, col) in &self.columns {
                row.insert(k.clone(), col.get(i));
            }
            out.insert(id, row);
        }
        out
    }
}

fn is_dynamic_column(name: &str) -> bool {
    name.starts_with("measured_")
        || matches!(
            name,
            "degradation_state" | "visibility" | "is_observable" | "crater_age"
        )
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

#[derive(Clone, Debug)]
struct CatalogRow {
    id: u64,
    interval_emplaced: i64, // -1 if never in emplaced list
    fields: BTreeMap<String, CellValue>,
}

#[derive(Clone, Debug)]
struct ObservedLogRow {
    interval: i64,
    id: u64,
    is_keyframe: bool,
    is_removed: bool,
    fields: BTreeMap<String, CellValue>,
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

fn write_catalog_shard(
    path: &Path,
    rows: &[CatalogRow],
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<(), String> {
    let mut fields = vec![
        Field::new("id", ArrowDataType::UInt64, false),
        Field::new("interval_emplaced", ArrowDataType::Int64, false),
    ];
    for (k, &kind) in schema_map {
        fields.push(Field::new(k, kind.arrow_type(), true));
    }
    let schema = Arc::new(Schema::new(fields));

    let ids: Vec<u64> = rows.iter().map(|r| r.id).collect();
    let ivs: Vec<i64> = rows.iter().map(|r| r.interval_emplaced).collect();
    let mut arrays: Vec<ArrayRef> = vec![
        Arc::new(UInt64Array::from(ids)),
        Arc::new(Int64Array::from(ivs)),
    ];

    for (k, &kind) in schema_map {
        let mut col = ColData::new_empty(kind);
        for r in rows {
            let val = r
                .fields
                .get(k)
                .cloned()
                .unwrap_or_else(|| kind.none_cell());
            col.push(val)?;
        }
        arrays.push(col.to_arrow());
    }

    let batch = RecordBatch::try_new(schema, arrays)
        .map_err(|e| format!("Failed to build catalog RecordBatch: {e}"))?;
    write_parquet_atomic(path, &batch)
}

fn read_catalog_shard(
    path: &Path,
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<Vec<CatalogRow>, String> {
    let batches = read_parquet_batches(path)?;
    let mut rows = Vec::new();
    for batch in batches {
        let n = batch.num_rows();
        let ids = batch
            .column_by_name("id")
            .ok_or("Missing 'id' column in catalog shard")?
            .as_primitive::<UInt64Type>();
        let ivs = batch
            .column_by_name("interval_emplaced")
            .ok_or("Missing 'interval_emplaced' column in catalog shard")?
            .as_primitive::<Int64Type>();

        let mut cols: BTreeMap<String, ColData> = BTreeMap::new();
        for (k, &kind) in schema_map {
            if let Some(arr) = batch.column_by_name(k) {
                cols.insert(k.clone(), ColData::from_arrow(arr, kind)?);
            }
        }

        for i in 0..n {
            let mut fields = BTreeMap::new();
            for (k, col) in &cols {
                fields.insert(k.clone(), col.get(i));
            }
            rows.push(CatalogRow {
                id: ids.value(i),
                interval_emplaced: ivs.value(i),
                fields,
            });
        }
    }
    Ok(rows)
}

fn write_observed_shard(
    path: &Path,
    rows: &[ObservedLogRow],
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<(), String> {
    let mut fields = vec![
        Field::new("interval", ArrowDataType::Int64, false),
        Field::new("id", ArrowDataType::UInt64, false),
        Field::new("is_keyframe", ArrowDataType::Boolean, false),
        Field::new("is_removed", ArrowDataType::Boolean, false),
    ];
    for (k, &kind) in schema_map {
        fields.push(Field::new(k, kind.arrow_type(), true));
    }
    let schema = Arc::new(Schema::new(fields));

    let ivs: Vec<i64> = rows.iter().map(|r| r.interval).collect();
    let ids: Vec<u64> = rows.iter().map(|r| r.id).collect();
    let kfs: Vec<bool> = rows.iter().map(|r| r.is_keyframe).collect();
    let rems: Vec<bool> = rows.iter().map(|r| r.is_removed).collect();
    let mut arrays: Vec<ArrayRef> = vec![
        Arc::new(Int64Array::from(ivs)),
        Arc::new(UInt64Array::from(ids)),
        Arc::new(BooleanArray::from(kfs)),
        Arc::new(BooleanArray::from(rems)),
    ];

    for (k, &kind) in schema_map {
        let mut col = ColData::new_empty(kind);
        for r in rows {
            let val = r
                .fields
                .get(k)
                .cloned()
                .unwrap_or_else(|| kind.none_cell());
            col.push(val)?;
        }
        arrays.push(col.to_arrow());
    }

    let batch = RecordBatch::try_new(schema, arrays)
        .map_err(|e| format!("Failed to build observed RecordBatch: {e}"))?;
    write_parquet_atomic(path, &batch)
}

fn read_observed_shard(
    path: &Path,
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<Vec<ObservedLogRow>, String> {
    let batches = read_parquet_batches(path)?;
    let mut rows = Vec::new();
    for batch in batches {
        let n = batch.num_rows();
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

        let mut cols: BTreeMap<String, ColData> = BTreeMap::new();
        for (k, &kind) in schema_map {
            if let Some(arr) = batch.column_by_name(k) {
                cols.insert(k.clone(), ColData::from_arrow(arr, kind)?);
            }
        }

        for i in 0..n {
            let mut fields = BTreeMap::new();
            for (k, col) in &cols {
                fields.insert(k.clone(), col.get(i));
            }
            rows.push(ObservedLogRow {
                interval: ivs.value(i),
                id: ids.value(i),
                is_keyframe: kfs.value(i),
                is_removed: rems.value(i),
                fields,
            });
        }
    }
    Ok(rows)
}

/// Pure-Rust Apache Parquet sharded store for Cratermaker `Counting` data.
pub struct CountingStore {
    root_dir: PathBuf,
    manifest: CountingManifest,
    /// In-memory index of crater IDs already recorded in catalog shards (id -> fixed fields).
    known_catalog: Option<HashMap<u64, BTreeMap<String, CellValue>>>,
    /// Cached active catalog shard rows (avoids re-reading active shard on every append).
    active_catalog_rows: Option<Vec<CatalogRow>>,
    /// Cached active observed shard rows.
    active_observed_rows: Option<Vec<ObservedLogRow>>,
    /// Cached previous interval's observed evolving fields (`id -> fields`) for fast delta diffing.
    last_observed_state: Option<(i64, BTreeMap<u64, BTreeMap<String, CellValue>>)>,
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
            known_catalog: None,
            active_catalog_rows: None,
            active_observed_rows: None,
            last_observed_state: None,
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

    fn ensure_known_catalog(&mut self) -> Result<(), String> {
        if self.known_catalog.is_some() {
            return Ok(());
        }
        let mut map = HashMap::new();
        for shard in &self.manifest.catalog_shards {
            let rows = read_catalog_shard(&self.root_dir.join(&shard.file), &shard.schema)?;
            for r in rows {
                map.insert(r.id, r.fields);
            }
        }
        self.known_catalog = Some(map);
        Ok(())
    }

    fn ensure_active_catalog_rows(&mut self) -> Result<(), String> {
        if self.active_catalog_rows.is_some() {
            return Ok(());
        }
        if let Some(last) = self.manifest.catalog_shards.last() {
            let rows = read_catalog_shard(&self.root_dir.join(&last.file), &last.schema)?;
            self.active_catalog_rows = Some(rows);
        } else {
            self.active_catalog_rows = Some(Vec::new());
        }
        Ok(())
    }

    fn ensure_active_observed_rows(&mut self) -> Result<(), String> {
        if self.active_observed_rows.is_some() {
            return Ok(());
        }
        if let Some(last) = self.manifest.observed_shards.last() {
            let rows = read_observed_shard(&self.root_dir.join(&last.file), &last.schema)?;
            self.active_observed_rows = Some(rows);
        } else {
            self.active_observed_rows = Some(Vec::new());
        }
        Ok(())
    }

    /// Truncate any saved counting data at or after `interval` (for clean overwrite/rewind).
    pub fn truncate_from(&mut self, interval: i64) -> Result<(), String> {
        self.manifest.observed_intervals.retain(|&iv| iv < interval);
        self.manifest.emplaced_intervals.retain(|&iv| iv < interval);
        self.manifest.time_variables.retain(|&iv, _| iv < interval);

        // Truncate catalog shards
        let mut new_cat = Vec::new();
        for mut shard in self.manifest.catalog_shards.drain(..) {
            let path = self.root_dir.join(&shard.file);
            if shard.start_interval >= interval {
                let _ = fs::remove_file(&path);
            } else if shard.max_interval >= interval {
                let rows = read_catalog_shard(&path, &shard.schema)?;
                let kept: Vec<CatalogRow> = rows
                    .into_iter()
                    .filter(|r| r.interval_emplaced < interval)
                    .collect();
                shard.intervals.retain(|&iv| iv < interval);
                if kept.is_empty() {
                    let _ = fs::remove_file(&path);
                } else {
                    shard.n_rows = kept.len();
                    shard.max_interval = shard.intervals.last().copied().unwrap_or(shard.start_interval);
                    write_catalog_shard(&path, &kept, &shard.schema)?;
                    new_cat.push(shard);
                }
            } else {
                new_cat.push(shard);
            }
        }
        self.manifest.catalog_shards = new_cat;

        // Truncate observed shards
        let mut new_obs = Vec::new();
        for mut shard in self.manifest.observed_shards.drain(..) {
            let path = self.root_dir.join(&shard.file);
            if shard.keyframe_interval >= interval {
                let _ = fs::remove_file(&path);
            } else if shard.intervals.last().copied().unwrap_or(-1) >= interval {
                let rows = read_observed_shard(&path, &shard.schema)?;
                let kept: Vec<ObservedLogRow> = rows
                    .into_iter()
                    .filter(|r| r.interval < interval)
                    .collect();
                shard.intervals.retain(|&iv| iv < interval);
                if shard.intervals.is_empty() {
                    let _ = fs::remove_file(&path);
                } else {
                    shard.n_rows = kept.len();
                    write_observed_shard(&path, &kept, &shard.schema)?;
                    new_obs.push(shard);
                }
            } else {
                new_obs.push(shard);
            }
        }
        self.manifest.observed_shards = new_obs;

        // Invalidate caches
        self.known_catalog = None;
        self.active_catalog_rows = None;
        self.active_observed_rows = None;
        self.last_observed_state = None;
        self.save_manifest()
    }

    /// Save observed and/or emplaced crater tables for an interval.
    pub fn save_interval(
        &mut self,
        interval: i64,
        observed: Option<&CraterTable>,
        emplaced: Option<&CraterTable>,
        time_variables: &BTreeMap<String, f64>,
    ) -> Result<(), String> {
        // If overwriting or rewinding to an existing/earlier interval, truncate cleanly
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

        self.ensure_known_catalog()?;

        // 1. Append new craters (from emplaced, plus any unseen craters in observed) to catalog shard
        let mut new_catalog_rows: Vec<CatalogRow> = Vec::new();
        let mut new_cat_schema_additions: BTreeMap<String, ColKind> = BTreeMap::new();

        if let Some(emp) = emplaced {
            if !emp.is_empty() {
                let emp_map = emp.to_row_map();
                let known = self.known_catalog.as_mut().unwrap();
                for (id, row) in emp_map {
                    for (k, v) in &row {
                        new_cat_schema_additions
                            .entry(k.clone())
                            .or_insert_with(|| v.col_kind());
                    }
                    // Store every emplaced crater with its exact interval_emplaced
                    known.entry(id).or_insert_with(|| row.clone());
                    new_catalog_rows.push(CatalogRow {
                        id,
                        interval_emplaced: interval,
                        fields: row,
                    });
                }
                self.manifest.emplaced_intervals.push(interval);
            }
        }

        if let Some(obs) = observed {
            if !obs.is_empty() {
                let obs_map = obs.to_row_map();
                let known = self.known_catalog.as_mut().unwrap();
                for (id, row) in obs_map {
                    if !known.contains_key(&id) {
                        for (k, v) in &row {
                            new_cat_schema_additions
                                .entry(k.clone())
                                .or_insert_with(|| v.col_kind());
                        }
                        known.insert(id, row.clone());
                        new_catalog_rows.push(CatalogRow {
                            id,
                            interval_emplaced: -1,
                            fields: row,
                        });
                    }
                }
            }
        }

        if !new_catalog_rows.is_empty() {
            let need_new_cat_shard = match self.manifest.catalog_shards.last() {
                None => true,
                Some(last) => self
                    .manifest
                    .shard_size
                    .is_some_and(|sz| last.intervals.len() >= sz),
            };

            if need_new_cat_shard {
                let file = format!("catalog_{interval:06}.parquet");
                let path = self.root_dir.join(&file);
                write_catalog_shard(&path, &new_catalog_rows, &new_cat_schema_additions)?;
                self.manifest.catalog_shards.push(CatalogShardMeta {
                    file,
                    start_interval: interval,
                    min_interval: interval,
                    max_interval: interval,
                    intervals: vec![interval],
                    schema: new_cat_schema_additions,
                    n_rows: new_catalog_rows.len(),
                });
                self.active_catalog_rows = Some(new_catalog_rows);
            } else {
                self.ensure_active_catalog_rows()?;
                let active_rows = self.active_catalog_rows.as_mut().unwrap();
                active_rows.extend(new_catalog_rows);
                let meta = self.manifest.catalog_shards.last_mut().unwrap();
                for (k, v) in new_cat_schema_additions {
                    meta.schema.entry(k).or_insert(v);
                }
                if !meta.intervals.contains(&interval) {
                    meta.intervals.push(interval);
                }
                meta.min_interval = meta.min_interval.min(interval);
                meta.max_interval = meta.max_interval.max(interval);
                meta.n_rows = active_rows.len();
                let path = self.root_dir.join(&meta.file);
                write_catalog_shard(&path, active_rows, &meta.schema)?;
            }
        }

        // 2. Write observed crater keyframe / sparse delta to observed shard
        if let Some(obs) = observed {
            if !obs.is_empty() {
                let obs_full = obs.to_row_map();
                let known = self.known_catalog.as_ref().unwrap();

                // Extract evolving/differing fields for each observed crater
                let mut cur_evolving: BTreeMap<u64, BTreeMap<String, CellValue>> = BTreeMap::new();
                let mut obs_schema_additions: BTreeMap<String, ColKind> = BTreeMap::new();
                for (id, row) in &obs_full {
                    let cat_row = known.get(id);
                    let mut dyn_fields = BTreeMap::new();
                    for (k, v) in row {
                        let differs_from_cat = match cat_row.and_then(|c| c.get(k)) {
                            Some(cv) => !v.bit_eq(cv),
                            None => true,
                        };
                        if is_dynamic_column(k) || differs_from_cat {
                            obs_schema_additions
                                .entry(k.clone())
                                .or_insert_with(|| v.col_kind());
                            dyn_fields.insert(k.clone(), v.clone());
                        }
                    }
                    cur_evolving.insert(*id, dyn_fields);
                }

                // Warm last_observed_state if reopening from disk
                if self.last_observed_state.is_none() {
                    if let Some(&prev_iv) = self.manifest.observed_intervals.last() {
                        let prev_state = self.reconstruct_observed_evolving(prev_iv)?;
                        self.last_observed_state = Some((prev_iv, prev_state));
                    }
                }

                let need_new_obs_shard = match self.manifest.observed_shards.last() {
                    None => true,
                    Some(last) => self
                        .manifest
                        .shard_size
                        .is_some_and(|sz| last.intervals.len() >= sz),
                };

                if need_new_obs_shard {
                    let mut rows = Vec::with_capacity(cur_evolving.len());
                    for (&id, fields) in &cur_evolving {
                        rows.push(ObservedLogRow {
                            interval,
                            id,
                            is_keyframe: true,
                            is_removed: false,
                            fields: fields.clone(),
                        });
                    }
                    let file = format!("observed_{interval:06}.parquet");
                    let path = self.root_dir.join(&file);
                    write_observed_shard(&path, &rows, &obs_schema_additions)?;
                    self.manifest.observed_shards.push(ObservedShardMeta {
                        file,
                        keyframe_interval: interval,
                        intervals: vec![interval],
                        schema: obs_schema_additions,
                        n_rows: rows.len(),
                    });
                    self.active_observed_rows = Some(rows);
                } else {
                    self.ensure_active_observed_rows()?;
                    let prev_map = self
                        .last_observed_state
                        .as_ref()
                        .map(|(_, m)| m);

                    let mut delta_rows = Vec::new();
                    // Added or modified craters
                    for (&id, fields) in &cur_evolving {
                        let unchanged = match prev_map.and_then(|pm| pm.get(&id)) {
                            Some(pf) => {
                                pf.len() == fields.len()
                                    && fields
                                        .iter()
                                        .all(|(k, v)| pf.get(k).is_some_and(|pv| v.bit_eq(pv)))
                            }
                            None => false,
                        };
                        if !unchanged {
                            delta_rows.push(ObservedLogRow {
                                interval,
                                id,
                                is_keyframe: false,
                                is_removed: false,
                                fields: fields.clone(),
                            });
                        }
                    }
                    // Removed craters (tombstones)
                    if let Some(pm) = prev_map {
                        for &old_id in pm.keys() {
                            if !cur_evolving.contains_key(&old_id) {
                                delta_rows.push(ObservedLogRow {
                                    interval,
                                    id: old_id,
                                    is_keyframe: false,
                                    is_removed: true,
                                    fields: BTreeMap::new(),
                                });
                            }
                        }
                    }

                    let active_rows = self.active_observed_rows.as_mut().unwrap();
                    active_rows.extend(delta_rows);
                    let meta = self.manifest.observed_shards.last_mut().unwrap();
                    for (k, v) in obs_schema_additions {
                        meta.schema.entry(k).or_insert(v);
                    }
                    meta.intervals.push(interval);
                    meta.n_rows = active_rows.len();
                    let path = self.root_dir.join(&meta.file);
                    write_observed_shard(&path, active_rows, &meta.schema)?;
                }

                self.last_observed_state = Some((interval, cur_evolving));
                self.manifest.observed_intervals.push(interval);
            }
        }

        if !time_variables.is_empty() {
            self.manifest
                .time_variables
                .insert(interval, time_variables.clone());
        }
        self.save_manifest()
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

    fn reconstruct_observed_evolving(
        &self,
        interval: i64,
    ) -> Result<BTreeMap<u64, BTreeMap<String, CellValue>>, String> {
        let shard = self
            .manifest
            .observed_shards
            .iter()
            .find(|s| s.intervals.contains(&interval))
            .ok_or_else(|| format!("Observed interval {interval} not found"))?;
        let rows = read_observed_shard(&self.root_dir.join(&shard.file), &shard.schema)?;

        let mut active: BTreeMap<u64, BTreeMap<String, CellValue>> = BTreeMap::new();
        for r in rows {
            if r.interval > interval {
                break;
            }
            if r.is_removed {
                active.remove(&r.id);
            } else {
                active.insert(r.id, r.fields);
            }
        }
        Ok(active)
    }

    /// Load the exact `emplaced` crater table for `interval`.
    pub fn load_emplaced(&self, interval: i64) -> Result<CraterTable, String> {
        if !self.manifest.emplaced_intervals.contains(&interval) {
            return Ok(CraterTable::default());
        }
        let mut matched: BTreeMap<u64, BTreeMap<String, CellValue>> = BTreeMap::new();
        let mut kinds: BTreeMap<String, ColKind> = BTreeMap::new();

        for shard in &self.manifest.catalog_shards {
            if interval < shard.min_interval || interval > shard.max_interval {
                continue;
            }
            if !shard.intervals.contains(&interval) {
                continue;
            }
            let rows = read_catalog_shard(&self.root_dir.join(&shard.file), &shard.schema)?;
            for (k, &v) in &shard.schema {
                kinds.entry(k.clone()).or_insert(v);
            }
            for r in rows {
                if r.interval_emplaced == interval {
                    matched.insert(r.id, r.fields);
                }
            }
        }

        rows_to_table(&matched, &kinds)
    }

    /// Load the exact `observed` crater table for `interval` (joining evolving fields with fixed catalog fields).
    pub fn load_observed(&self, interval: i64) -> Result<CraterTable, String> {
        if !self.manifest.observed_intervals.contains(&interval) {
            return Ok(CraterTable::default());
        }
        let evolving = self.reconstruct_observed_evolving(interval)?;
        if evolving.is_empty() {
            return Ok(CraterTable::default());
        }

        let needed_ids: HashSet<u64> = evolving.keys().copied().collect();
        let mut merged: BTreeMap<u64, BTreeMap<String, CellValue>> = BTreeMap::new();
        let mut kinds: BTreeMap<String, ColKind> = BTreeMap::new();

        // Join fixed columns from catalog shards (only shards with start_interval <= interval)
        for shard in &self.manifest.catalog_shards {
            if shard.start_interval > interval {
                break;
            }
            let rows = read_catalog_shard(&self.root_dir.join(&shard.file), &shard.schema)?;
            for r in rows {
                if needed_ids.contains(&r.id) {
                    for (k, &v) in &shard.schema {
                        kinds.entry(k.clone()).or_insert(v);
                    }
                    merged.entry(r.id).or_insert(r.fields);
                }
            }
        }

        // Overlay evolving/measured columns from observed shard
        for (id, dyn_fields) in evolving {
            let entry = merged.entry(id).or_default();
            for (k, v) in dyn_fields {
                kinds.entry(k.clone()).or_insert_with(|| v.col_kind());
                entry.insert(k, v);
            }
        }

        rows_to_table(&merged, &kinds)
    }
}

fn rows_to_table(
    rows: &BTreeMap<u64, BTreeMap<String, CellValue>>,
    kinds: &BTreeMap<String, ColKind>,
) -> Result<CraterTable, String> {
    if rows.is_empty() {
        return Ok(CraterTable::default());
    }
    let ids: Vec<u64> = rows.keys().copied().collect();
    let mut columns: BTreeMap<String, ColData> = BTreeMap::new();

    for (k, &kind) in kinds {
        // Skip columns that are completely null for this subset (matches Counting.to_xarray behavior)
        let any_present = rows
            .values()
            .any(|r| r.get(k).is_some_and(|v| !v.is_none()));
        if !any_present {
            continue;
        }
        let mut col = ColData::new_empty(kind);
        for r in rows.values() {
            let val = r.get(k).cloned().unwrap_or_else(|| kind.none_cell());
            col.push(val)?;
        }
        columns.insert(k.clone(), col);
    }

    Ok(CraterTable { ids, columns })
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

        // Interval 0: emplace 1, 2; observe 1, 2
        let emp0 = make_table(&[(1, 100.0, "simple", 5.0), (2, 250.0, "complex", 12.0)]);
        let obs0 = emp0.clone();
        let mut tv0 = BTreeMap::new();
        tv0.insert("time".into(), 3800.0);
        store.save_interval(0, Some(&obs0), Some(&emp0), &tv0).unwrap();

        // Interval 1: emplace 3; crater 1 unchanged, crater 2 degraded, crater 3 added
        let emp1 = make_table(&[(3, 50.0, "simple", 2.5)]);
        let obs1 = make_table(&[
            (1, 100.0, "simple", 5.0),
            (2, 250.0, "complex", 11.25),
            (3, 50.0, "simple", 2.5),
        ]);
        store
            .save_interval(1, Some(&obs1), Some(&emp1), &BTreeMap::new())
            .unwrap();

        // Interval 2: crater 1 obliterated (removed), crater 2 unchanged, crater 3 degraded
        let obs2 = make_table(&[(2, 250.0, "complex", 11.25), (3, 50.0, "simple", 1.8)]);
        store
            .save_interval(2, Some(&obs2), None, &BTreeMap::new())
            .unwrap();

        // Interval 3 (new shard!): emplace 4; observe 2, 3, 4
        let emp3 = make_table(&[(4, 400.0, "complex", 20.0)]);
        let obs3 = make_table(&[
            (2, 250.0, "complex", 11.0),
            (3, 50.0, "simple", 1.8),
            (4, 400.0, "complex", 20.0),
        ]);
        store
            .save_interval(3, Some(&obs3), Some(&emp3), &BTreeMap::new())
            .unwrap();

        // Reopen from disk and verify every interval bit-identically
        let reopened = CountingStore::open_or_create(&dir, Some(3)).unwrap();
        assert_eq!(
            reopened.get_saved_interval_numbers(),
            (vec![0, 1, 2, 3], vec![0, 1, 3])
        );

        let g_obs2 = reopened.load_observed(2).unwrap();
        assert_eq!(g_obs2.ids, vec![2, 3]);
        assert_eq!(
            g_obs2.columns["measured_rim_height"].get(0).bit_eq(&CellValue::F64(Some(11.25))),
            true
        );
        assert_eq!(
            g_obs2.columns["morphology_type"].get(0).bit_eq(&CellValue::Str(Some("complex".into()))),
            true
        );

        let g_obs3 = reopened.load_observed(3).unwrap();
        assert_eq!(g_obs3.ids, vec![2, 3, 4]);

        let g_emp1 = reopened.load_emplaced(1).unwrap();
        assert_eq!(g_emp1.ids, vec![3]);
        assert!(reopened.load_emplaced(2).unwrap().is_empty());

        // Truncate back to interval 2 and verify clean removal
        let mut reopened_mut = CountingStore::open_or_create(&dir, Some(3)).unwrap();
        reopened_mut.truncate_from(2).unwrap();
        assert_eq!(
            reopened_mut.get_saved_interval_numbers(),
            (vec![0, 1], vec![0, 1])
        );

        let _ = fs::remove_dir_all(&dir);
    }
}
