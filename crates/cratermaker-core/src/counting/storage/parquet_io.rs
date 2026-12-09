//! Columnar crater catalog, observed delta-log schemas, and Arrow/Parquet shard I/O.

use crate::{CratermakerError, Result};
use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int64Type, UInt64Type};
use arrow_array::{
    Array, ArrayRef, BooleanArray, Float64Array, Int64Array, RecordBatch, StringArray, UInt64Array,
};
use arrow_schema::{DataType as ArrowDataType, Field, Schema};
use parquet::arrow::ArrowWriter;
use parquet::arrow::ProjectionMask;
use parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder;
use parquet::basic::{Compression, ZstdLevel};
use parquet::file::properties::WriterProperties;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::path::Path;
use std::sync::Arc;

/// A typed nullable column value for crater tables.
#[derive(Clone, Debug)]
pub enum CellValue {
    /// Nullable 64-bit floating-point cell.
    F64(Option<f64>),
    /// Nullable 64-bit signed integer cell.
    I64(Option<i64>),
    /// Nullable 64-bit unsigned integer cell.
    U64(Option<u64>),
    /// Nullable boolean cell.
    Bool(Option<bool>),
    /// Nullable UTF-8 string cell.
    Str(Option<String>),
}

impl CellValue {
    /// Bitwise equality comparison (`NaN` bit patterns compare equal when identical).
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

    /// Return `true` when this cell contains a null (`None`) value.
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

    /// Return the scalar [`ColKind`] tag of this cell.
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

/// Scalar data type tag for a [`CraterTable`] column.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ColKind {
    /// 64-bit floating-point column.
    F64,
    /// 64-bit signed integer column.
    I64,
    /// 64-bit unsigned integer column.
    U64,
    /// Boolean column.
    Bool,
    /// UTF-8 string column.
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

/// Typed nullable column vector for a [`CraterTable`].
#[derive(Clone, Debug)]
pub enum ColData {
    /// Nullable `f64` values.
    F64(Vec<Option<f64>>),
    /// Nullable `i64` values.
    I64(Vec<Option<i64>>),
    /// Nullable `u64` values.
    U64(Vec<Option<u64>>),
    /// Nullable `bool` values.
    Bool(Vec<Option<bool>>),
    /// Nullable `String` values.
    Str(Vec<Option<String>>),
}

impl ColData {
    /// Return the [`ColKind`] of this column.
    pub fn kind(&self) -> ColKind {
        match self {
            ColData::F64(_) => ColKind::F64,
            ColData::I64(_) => ColKind::I64,
            ColData::U64(_) => ColKind::U64,
            ColData::Bool(_) => ColKind::Bool,
            ColData::Str(_) => ColKind::Str,
        }
    }

    /// Number of rows in this column.
    pub fn len(&self) -> usize {
        match self {
            ColData::F64(v) => v.len(),
            ColData::I64(v) => v.len(),
            ColData::U64(v) => v.len(),
            ColData::Bool(v) => v.len(),
            ColData::Str(v) => v.len(),
        }
    }

    /// Return `true` if this column has zero rows.
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Fetch the [`CellValue`] at row `idx`.
    pub fn get(&self, idx: usize) -> CellValue {
        match self {
            ColData::F64(v) => CellValue::F64(v[idx]),
            ColData::I64(v) => CellValue::I64(v[idx]),
            ColData::U64(v) => CellValue::U64(v[idx]),
            ColData::Bool(v) => CellValue::Bool(v[idx]),
            ColData::Str(v) => CellValue::Str(v[idx].clone()),
        }
    }

    pub(super) fn with_capacity(kind: ColKind, cap: usize) -> Self {
        match kind {
            ColKind::F64 => ColData::F64(Vec::with_capacity(cap)),
            ColKind::I64 => ColData::I64(Vec::with_capacity(cap)),
            ColKind::U64 => ColData::U64(Vec::with_capacity(cap)),
            ColKind::Bool => ColData::Bool(Vec::with_capacity(cap)),
            ColKind::Str => ColData::Str(Vec::with_capacity(cap)),
        }
    }

    pub(super) fn new_nulls(kind: ColKind, n: usize) -> Self {
        match kind {
            ColKind::F64 => ColData::F64(vec![None; n]),
            ColKind::I64 => ColData::I64(vec![None; n]),
            ColKind::U64 => ColData::U64(vec![None; n]),
            ColKind::Bool => ColData::Bool(vec![None; n]),
            ColKind::Str => ColData::Str(vec![None; n]),
        }
    }

    pub(super) fn push_null(&mut self) {
        match self {
            ColData::F64(v) => v.push(None),
            ColData::I64(v) => v.push(None),
            ColData::U64(v) => v.push(None),
            ColData::Bool(v) => v.push(None),
            ColData::Str(v) => v.push(None),
        }
    }

    pub(super) fn extend_nulls(&mut self, n: usize) {
        if n == 0 {
            return;
        }
        match self {
            ColData::F64(v) => v.resize(v.len() + n, None),
            ColData::I64(v) => v.resize(v.len() + n, None),
            ColData::U64(v) => v.resize(v.len() + n, None),
            ColData::Bool(v) => v.resize(v.len() + n, None),
            ColData::Str(v) => v.resize(v.len() + n, None),
        }
    }

    /// Compare `self[idx]` with `other[other_idx]` bitwise without allocating [`CellValue`]s.
    #[inline]
    pub(super) fn cell_bit_eq(&self, idx: usize, other: &ColData, other_idx: usize) -> bool {
        match (self, other) {
            (ColData::F64(a), ColData::F64(b)) => match (a[idx], b[other_idx]) {
                (Some(x), Some(y)) => x.to_bits() == y.to_bits(),
                (None, None) => true,
                _ => false,
            },
            (ColData::I64(a), ColData::I64(b)) => a[idx] == b[other_idx],
            (ColData::U64(a), ColData::U64(b)) => a[idx] == b[other_idx],
            (ColData::Bool(a), ColData::Bool(b)) => a[idx] == b[other_idx],
            (ColData::Str(a), ColData::Str(b)) => a[idx] == b[other_idx],
            _ => false,
        }
    }

    pub(super) fn push_from(&mut self, other: &ColData, idx: usize) -> Result<()> {
        match (self, other) {
            (ColData::F64(dst), ColData::F64(src)) => dst.push(src[idx]),
            (ColData::I64(dst), ColData::I64(src)) => dst.push(src[idx]),
            (ColData::U64(dst), ColData::U64(src)) => dst.push(src[idx]),
            (ColData::Bool(dst), ColData::Bool(src)) => dst.push(src[idx]),
            (ColData::Str(dst), ColData::Str(src)) => dst.push(src[idx].clone()),
            (ColData::F64(dst), ColData::I64(src)) => dst.push(src[idx].map(|x| x as f64)),
            (ColData::F64(dst), ColData::U64(src)) => dst.push(src[idx].map(|x| x as f64)),
            (ColData::I64(dst), ColData::F64(src)) => match src[idx] {
                None => dst.push(None),
                Some(f)
                    if f.is_finite()
                        && f.fract() == 0.0
                        && f >= i64::MIN as f64
                        && f < 9_223_372_036_854_775_808.0 =>
                {
                    dst.push(Some(f as i64));
                }
                Some(f) => {
                    return Err(CratermakerError::InvalidInput(format!(
                        "Cannot losslessly convert float {f} to Int64 column"
                    )));
                }
            },
            (dst, src) => {
                return Err(CratermakerError::InvalidInput(format!(
                    "Column type mismatch: expected {:?}, got {:?}",
                    dst.kind(),
                    src.kind()
                )));
            }
        }
        Ok(())
    }

    pub(super) fn extend_from(&mut self, other: &ColData) -> Result<()> {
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
            (ColData::I64(dst), ColData::F64(src)) => {
                dst.reserve(src.len());
                for &v in src {
                    match v {
                        None => dst.push(None),
                        Some(f)
                            if f.is_finite()
                                && f.fract() == 0.0
                                && f >= i64::MIN as f64
                                && f < 9_223_372_036_854_775_808.0 =>
                        {
                            dst.push(Some(f as i64));
                        }
                        Some(f) => {
                            return Err(CratermakerError::InvalidInput(format!(
                                "Cannot losslessly convert float {f} to Int64 column"
                            )));
                        }
                    }
                }
            }
            (dst, src) => {
                return Err(CratermakerError::InvalidInput(format!(
                    "Column type mismatch: expected {:?}, got {:?}",
                    dst.kind(),
                    src.kind()
                )));
            }
        }
        Ok(())
    }

    pub(super) fn extend_from_indices(&mut self, other: &ColData, indices: &[usize]) -> Result<()> {
        if indices.is_empty() {
            return Ok(());
        }
        match (self, other) {
            (ColData::F64(dst), ColData::F64(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i]);
                }
            }
            (ColData::I64(dst), ColData::I64(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i]);
                }
            }
            (ColData::U64(dst), ColData::U64(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i]);
                }
            }
            (ColData::Bool(dst), ColData::Bool(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i]);
                }
            }
            (ColData::Str(dst), ColData::Str(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i].clone());
                }
            }
            (ColData::F64(dst), ColData::I64(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i].map(|n| n as f64));
                }
            }
            (ColData::F64(dst), ColData::U64(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    dst.push(src[i].map(|n| n as f64));
                }
            }
            (ColData::I64(dst), ColData::F64(src)) => {
                dst.reserve(indices.len());
                for &i in indices {
                    match src[i] {
                        None => dst.push(None),
                        Some(f)
                            if f.is_finite()
                                && f.fract() == 0.0
                                && f >= i64::MIN as f64
                                && f < 9_223_372_036_854_775_808.0 =>
                        {
                            dst.push(Some(f as i64));
                        }
                        Some(f) => {
                            return Err(CratermakerError::InvalidInput(format!(
                                "Cannot losslessly convert float {f} to Int64 column"
                            )));
                        }
                    }
                }
            }
            (dst, src) => {
                return Err(CratermakerError::InvalidInput(format!(
                    "Column type mismatch: expected {:?}, got {:?}",
                    dst.kind(),
                    src.kind()
                )));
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
                    .filter(|&(_, &keep)| keep)
                    .map(|(x, _)| x.clone())
                    .collect(),
            ),
        }
    }

    pub(super) fn any_some(&self) -> bool {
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

    fn from_arrow(arr: &ArrayRef, kind: ColKind) -> Result<Self> {
        let n = arr.len();
        match kind {
            ColKind::F64 => {
                let a = arr.as_primitive_opt::<Float64Type>().ok_or_else(|| {
                    CratermakerError::Storage(format!(
                        "Expected Float64 Arrow column, got {:?}",
                        arr.data_type()
                    ))
                })?;
                Ok(ColData::F64(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::I64 => {
                let a = arr.as_primitive_opt::<Int64Type>().ok_or_else(|| {
                    CratermakerError::Storage(format!(
                        "Expected Int64 Arrow column, got {:?}",
                        arr.data_type()
                    ))
                })?;
                Ok(ColData::I64(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::U64 => {
                let a = arr.as_primitive_opt::<UInt64Type>().ok_or_else(|| {
                    CratermakerError::Storage(format!(
                        "Expected UInt64 Arrow column, got {:?}",
                        arr.data_type()
                    ))
                })?;
                Ok(ColData::U64(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::Bool => {
                let a = arr.as_boolean_opt().ok_or_else(|| {
                    CratermakerError::Storage(format!(
                        "Expected Boolean Arrow column, got {:?}",
                        arr.data_type()
                    ))
                })?;
                Ok(ColData::Bool(
                    (0..n)
                        .map(|i| if a.is_null(i) { None } else { Some(a.value(i)) })
                        .collect(),
                ))
            }
            ColKind::Str => {
                let a = arr.as_string_opt::<i32>().ok_or_else(|| {
                    CratermakerError::Storage(format!(
                        "Expected Utf8 Arrow column, got {:?}",
                        arr.data_type()
                    ))
                })?;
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

/// Columnar crater table for a single simulation interval, indexed by crater `id`.
#[derive(Clone, Debug, Default)]
pub struct CraterTable {
    /// Deterministic 64-bit crater identifiers for each row.
    pub ids: Vec<u64>,
    /// Named nullable data columns aligned with `ids`.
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

pub(super) fn is_dynamic_column(name: &str) -> bool {
    name.starts_with("measured_")
        || matches!(
            name,
            "degradation_state" | "visibility" | "is_observable" | "crater_age"
        )
}

#[derive(Clone, Debug, Default)]
pub(super) struct ColumnarCatalog {
    pub(super) ids: Vec<u64>,
    pub(super) interval_emplaced: Vec<i64>,
    pub(super) columns: BTreeMap<String, ColData>,
}

impl ColumnarCatalog {
    pub(super) fn len(&self) -> usize {
        self.ids.len()
    }

    pub(super) fn schema_map(&self) -> BTreeMap<String, ColKind> {
        self.columns
            .iter()
            .map(|(k, v)| (k.clone(), v.kind()))
            .collect()
    }

    /// Bulk column-major append of an entire [`CraterTable`] (`extend_from_slice` per column).
    pub(super) fn append_table(&mut self, interval_emplaced: i64, tbl: &CraterTable) -> Result<()> {
        if tbl.is_empty() {
            return Ok(());
        }
        let cur_len = self.ids.len();
        let n = tbl.len();
        for (k, col) in &tbl.columns {
            self.columns
                .entry(k.clone())
                .or_insert_with(|| ColData::new_nulls(col.kind(), cur_len));
        }
        self.ids.extend_from_slice(&tbl.ids);
        self.interval_emplaced
            .resize(cur_len + n, interval_emplaced);
        for (k, dst_col) in &mut self.columns {
            if let Some(src_col) = tbl.columns.get(k) {
                dst_col.extend_from(src_col)?;
            } else {
                dst_col.extend_nulls(n);
            }
        }
        Ok(())
    }

    /// Column-major gather append of `indices` from `tbl` (one map lookup per column, zero per-row lookups).
    pub(super) fn append_rows_by_indices(
        &mut self,
        interval_emplaced: i64,
        tbl: &CraterTable,
        indices: &[usize],
    ) -> Result<()> {
        if indices.is_empty() {
            return Ok(());
        }
        if indices.len() == tbl.len() && indices.iter().enumerate().all(|(a, &b)| a == b) {
            return self.append_table(interval_emplaced, tbl);
        }
        let cur_len = self.ids.len();
        let m = indices.len();
        for (k, col) in &tbl.columns {
            self.columns
                .entry(k.clone())
                .or_insert_with(|| ColData::new_nulls(col.kind(), cur_len));
        }
        self.ids.reserve(m);
        for &ri in indices {
            self.ids.push(tbl.ids[ri]);
        }
        self.interval_emplaced
            .resize(cur_len + m, interval_emplaced);
        for (k, dst_col) in &mut self.columns {
            if let Some(src_col) = tbl.columns.get(k) {
                dst_col.extend_from_indices(src_col, indices)?;
            } else {
                dst_col.extend_nulls(m);
            }
        }
        Ok(())
    }

    pub(super) fn filter_by_mask(&self, mask: &[bool]) -> Self {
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
pub(super) struct ColumnarObservedLog {
    pub(super) intervals: Vec<i64>,
    pub(super) ids: Vec<u64>,
    pub(super) is_keyframe: Vec<bool>,
    pub(super) is_removed: Vec<bool>,
    pub(super) columns: BTreeMap<String, ColData>,
}

impl ColumnarObservedLog {
    pub(super) fn len(&self) -> usize {
        self.ids.len()
    }

    pub(super) fn schema_map(&self) -> BTreeMap<String, ColKind> {
        self.columns
            .iter()
            .map(|(k, v)| (k.clone(), v.kind()))
            .collect()
    }

    /// Bulk column-major append of all active rows (`extend_from_slice` per dynamic column).
    /// `dyn_cols` must be sorted ascending by column name (as produced by `BTreeMap::iter`).
    pub(super) fn append_active_all(
        &mut self,
        interval: i64,
        is_keyframe: bool,
        ids: &[u64],
        dyn_cols: &[(&String, &ColData)],
    ) -> Result<()> {
        if ids.is_empty() {
            return Ok(());
        }
        let cur_len = self.ids.len();
        let n = ids.len();
        for &(k, col) in dyn_cols {
            self.columns
                .entry(k.clone())
                .or_insert_with(|| ColData::new_nulls(col.kind(), cur_len));
        }
        self.intervals.resize(cur_len + n, interval);
        self.ids.extend_from_slice(ids);
        self.is_keyframe.resize(cur_len + n, is_keyframe);
        self.is_removed.resize(cur_len + n, false);
        for (k, dst_col) in &mut self.columns {
            if let Ok(pos) = dyn_cols.binary_search_by(|&(dk, _)| dk.as_str().cmp(k.as_str())) {
                dst_col.extend_from(dyn_cols[pos].1)?;
            } else {
                dst_col.extend_nulls(n);
            }
        }
        Ok(())
    }

    /// Column-major gather append of `indices` into the observed delta log.
    /// `dyn_cols` must be sorted ascending by column name.
    pub(super) fn append_active_by_indices(
        &mut self,
        interval: i64,
        is_keyframe: bool,
        ids: &[u64],
        dyn_cols: &[(&String, &ColData)],
        indices: &[usize],
    ) -> Result<()> {
        if indices.is_empty() {
            return Ok(());
        }
        if indices.len() == ids.len() && indices.iter().enumerate().all(|(a, &b)| a == b) {
            return self.append_active_all(interval, is_keyframe, ids, dyn_cols);
        }
        let cur_len = self.ids.len();
        let m = indices.len();
        for &(k, col) in dyn_cols {
            self.columns
                .entry(k.clone())
                .or_insert_with(|| ColData::new_nulls(col.kind(), cur_len));
        }
        self.intervals.resize(cur_len + m, interval);
        self.ids.reserve(m);
        for &ri in indices {
            self.ids.push(ids[ri]);
        }
        self.is_keyframe.resize(cur_len + m, is_keyframe);
        self.is_removed.resize(cur_len + m, false);
        for (k, dst_col) in &mut self.columns {
            if let Ok(pos) = dyn_cols.binary_search_by(|&(dk, _)| dk.as_str().cmp(k.as_str())) {
                dst_col.extend_from_indices(dyn_cols[pos].1, indices)?;
            } else {
                dst_col.extend_nulls(m);
            }
        }
        Ok(())
    }

    /// Bulk column-major append of tombstone rows for `removed_ids`.
    pub(super) fn append_tombstones(&mut self, interval: i64, removed_ids: &[u64]) {
        if removed_ids.is_empty() {
            return;
        }
        let cur_len = self.ids.len();
        let m = removed_ids.len();
        self.intervals.resize(cur_len + m, interval);
        self.ids.extend_from_slice(removed_ids);
        self.is_keyframe.resize(cur_len + m, false);
        self.is_removed.resize(cur_len + m, true);
        for dst_col in self.columns.values_mut() {
            dst_col.extend_nulls(m);
        }
    }

    pub(super) fn filter_by_mask(&self, mask: &[bool]) -> Self {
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
pub(super) struct CatalogShardMeta {
    pub(super) file: String,
    pub(super) start_interval: i64,
    pub(super) min_interval: i64,
    pub(super) max_interval: i64,
    pub(super) intervals: Vec<i64>,
    pub(super) schema: BTreeMap<String, ColKind>,
    pub(super) n_rows: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct ObservedShardMeta {
    pub(super) file: String,
    pub(super) keyframe_interval: i64,
    pub(super) intervals: Vec<i64>,
    pub(super) schema: BTreeMap<String, ColKind>,
    pub(super) n_rows: usize,
}

#[derive(Clone, Debug, Serialize, Deserialize)]
pub(super) struct CountingManifest {
    pub(super) format: String,
    pub(super) shard_size: Option<usize>,
    pub(super) observed_intervals: Vec<i64>,
    pub(super) emplaced_intervals: Vec<i64>,
    pub(super) time_variables: BTreeMap<i64, BTreeMap<String, f64>>,
    pub(super) catalog_shards: Vec<CatalogShardMeta>,
    pub(super) observed_shards: Vec<ObservedShardMeta>,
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

fn write_parquet_atomic(path: &Path, batch: &RecordBatch) -> Result<()> {
    let tmp = path.with_extension("parquet.tmp");
    {
        let file = File::create(&tmp)
            .map_err(|e| CratermakerError::Storage(format!("Failed to create {tmp:?}: {e}")))?;
        let mut writer = ArrowWriter::try_new(file, batch.schema(), Some(parquet_writer_props()))
            .map_err(|e| {
            CratermakerError::Storage(format!("Failed to init ArrowWriter: {e}"))
        })?;
        writer.write(batch).map_err(|e| {
            CratermakerError::Storage(format!("Failed to write Parquet batch: {e}"))
        })?;
        writer.close().map_err(|e| {
            CratermakerError::Storage(format!("Failed to close Parquet writer: {e}"))
        })?;
    }
    fs::rename(&tmp, path).map_err(|e| {
        CratermakerError::Storage(format!("Failed to rename {tmp:?} -> {path:?}: {e}"))
    })?;
    Ok(())
}

fn read_parquet_batches(path: &Path) -> Result<Vec<RecordBatch>> {
    let file = File::open(path)
        .map_err(|e| CratermakerError::Storage(format!("Failed to open {path:?}: {e}")))?;
    let reader = ParquetRecordBatchReaderBuilder::try_new(file)
        .map_err(|e| {
            CratermakerError::Storage(format!("Failed to open Parquet reader for {path:?}: {e}"))
        })?
        .build()
        .map_err(|e| {
            CratermakerError::Storage(format!("Failed to build Parquet reader for {path:?}: {e}"))
        })?;
    let mut out = Vec::new();
    for batch_res in reader {
        out.push(batch_res.map_err(|e| {
            CratermakerError::Storage(format!("Failed to read Parquet batch from {path:?}: {e}"))
        })?);
    }
    Ok(out)
}

pub(super) fn read_parquet_id_column(path: &Path) -> Result<Vec<u64>> {
    let file = File::open(path)
        .map_err(|e| CratermakerError::Storage(format!("Failed to open {path:?}: {e}")))?;
    let builder = ParquetRecordBatchReaderBuilder::try_new(file).map_err(|e| {
        CratermakerError::Storage(format!("Failed to open Parquet reader for {path:?}: {e}"))
    })?;
    let Some((id_idx, _)) = builder.schema().column_with_name("id") else {
        return Err(CratermakerError::Storage(format!(
            "Missing 'id' column in {path:?}"
        )));
    };
    let mask = ProjectionMask::roots(builder.parquet_schema(), [id_idx]);
    let reader = builder.with_projection(mask).build().map_err(|e| {
        CratermakerError::Storage(format!(
            "Failed to build projected Parquet reader for {path:?}: {e}"
        ))
    })?;
    let mut ids = Vec::new();
    for batch_res in reader {
        let batch = batch_res.map_err(|e| {
            CratermakerError::Storage(format!("Failed to read Parquet batch from {path:?}: {e}"))
        })?;
        let col = batch
            .column_by_name("id")
            .ok_or_else(|| {
                CratermakerError::Storage(format!("Missing projected 'id' column in {path:?}"))
            })?
            .as_primitive_opt::<UInt64Type>()
            .ok_or_else(|| {
                CratermakerError::Storage(format!("Expected UInt64 'id' column in {path:?}"))
            })?;
        ids.extend(col.values().iter().copied());
    }
    Ok(ids)
}

pub(super) fn write_catalog_parquet(path: &Path, cat: &ColumnarCatalog) -> Result<()> {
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
    let batch = RecordBatch::try_new(schema, arrays).map_err(|e| {
        CratermakerError::Storage(format!("Failed to build catalog RecordBatch: {e}"))
    })?;
    write_parquet_atomic(path, &batch)
}

pub(super) fn read_catalog_parquet(
    path: &Path,
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<ColumnarCatalog> {
    let batches = read_parquet_batches(path)?;
    let mut out = ColumnarCatalog::default();
    for (k, &kind) in schema_map {
        out.columns.insert(k.clone(), ColData::new_nulls(kind, 0));
    }
    for batch in batches {
        let ids = batch
            .column_by_name("id")
            .ok_or_else(|| {
                CratermakerError::Storage("Missing 'id' column in catalog shard".into())
            })?
            .as_primitive_opt::<UInt64Type>()
            .ok_or_else(|| {
                CratermakerError::Storage("Expected UInt64 'id' column in catalog shard".into())
            })?;
        let ivs = batch
            .column_by_name("interval_emplaced")
            .ok_or_else(|| {
                CratermakerError::Storage(
                    "Missing 'interval_emplaced' column in catalog shard".into(),
                )
            })?
            .as_primitive_opt::<Int64Type>()
            .ok_or_else(|| {
                CratermakerError::Storage(
                    "Expected Int64 'interval_emplaced' column in catalog shard".into(),
                )
            })?;
        out.ids.extend(ids.values().iter().copied());
        out.interval_emplaced.extend(ivs.values().iter().copied());
        for (k, &kind) in schema_map {
            if let Some(arr) = batch.column_by_name(k) {
                let col = ColData::from_arrow(arr, kind)?;
                out.columns.get_mut(k).unwrap().extend_from(&col)?;
            } else {
                out.columns
                    .get_mut(k)
                    .unwrap()
                    .extend_nulls(batch.num_rows());
            }
        }
    }
    Ok(out)
}

pub(super) fn write_observed_parquet(path: &Path, log: &ColumnarObservedLog) -> Result<()> {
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
    let batch = RecordBatch::try_new(schema, arrays).map_err(|e| {
        CratermakerError::Storage(format!("Failed to build observed RecordBatch: {e}"))
    })?;
    write_parquet_atomic(path, &batch)
}

pub(super) fn read_observed_parquet(
    path: &Path,
    schema_map: &BTreeMap<String, ColKind>,
) -> Result<ColumnarObservedLog> {
    let batches = read_parquet_batches(path)?;
    let mut out = ColumnarObservedLog::default();
    for (k, &kind) in schema_map {
        out.columns.insert(k.clone(), ColData::new_nulls(kind, 0));
    }
    for batch in batches {
        let ivs = batch
            .column_by_name("interval")
            .ok_or_else(|| {
                CratermakerError::Storage("Missing 'interval' column in observed shard".into())
            })?
            .as_primitive_opt::<Int64Type>()
            .ok_or_else(|| {
                CratermakerError::Storage(
                    "Expected Int64 'interval' column in observed shard".into(),
                )
            })?;
        let ids = batch
            .column_by_name("id")
            .ok_or_else(|| {
                CratermakerError::Storage("Missing 'id' column in observed shard".into())
            })?
            .as_primitive_opt::<UInt64Type>()
            .ok_or_else(|| {
                CratermakerError::Storage("Expected UInt64 'id' column in observed shard".into())
            })?;
        let kfs = batch
            .column_by_name("is_keyframe")
            .ok_or_else(|| {
                CratermakerError::Storage("Missing 'is_keyframe' column in observed shard".into())
            })?
            .as_boolean_opt()
            .ok_or_else(|| {
                CratermakerError::Storage(
                    "Expected Boolean 'is_keyframe' column in observed shard".into(),
                )
            })?;
        let rems = batch
            .column_by_name("is_removed")
            .ok_or_else(|| {
                CratermakerError::Storage("Missing 'is_removed' column in observed shard".into())
            })?
            .as_boolean_opt()
            .ok_or_else(|| {
                CratermakerError::Storage(
                    "Expected Boolean 'is_removed' column in observed shard".into(),
                )
            })?;

        let n_rows = batch.num_rows();
        out.intervals.extend(ivs.values().iter().copied());
        out.ids.extend(ids.values().iter().copied());
        out.is_keyframe.reserve(n_rows);
        out.is_removed.reserve(n_rows);
        for i in 0..n_rows {
            out.is_keyframe.push(kfs.value(i));
            out.is_removed.push(rems.value(i));
        }
        for (k, &kind) in schema_map {
            if let Some(arr) = batch.column_by_name(k) {
                let col = ColData::from_arrow(arr, kind)?;
                out.columns.get_mut(k).unwrap().extend_from(&col)?;
            } else {
                out.columns.get_mut(k).unwrap().extend_nulls(n_rows);
            }
        }
    }
    Ok(out)
}
