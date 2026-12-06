//! PyO3 bindings for sharded Apache Parquet persistence of crater counting tables.

use crate::convert::{extract_time_variables, time_variables_to_py, to_py_err};
use cratermaker_core::DEFAULT_SHARD_SIZE;
use cratermaker_core::counting::storage::{ColData, CountingStore, CraterTable};
use numpy::{PyArray1, PyReadonlyArray1};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use std::collections::BTreeMap;

/// Largest integer magnitude (`2^53`) exactly representable in IEEE-754 `f64`.
const F64_MAX_EXACT_INT: u64 = 1u64 << f64::MANTISSA_DIGITS;

fn extract_col_data(obj: &Bound<'_, PyAny>, expected_len: usize) -> PyResult<ColData> {
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, f64>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::F64(
            s.iter()
                .map(|&x| if x.is_nan() { None } else { Some(x) })
                .collect(),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, f32>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::F64(
            s.iter()
                .map(|&x| if x.is_nan() { None } else { Some(x as f64) })
                .collect(),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, u64>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::U64(s.iter().map(|&x| Some(x)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, i64>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::I64(s.iter().map(|&x| Some(x)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, u32>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::U64(s.iter().map(|&x| Some(x as u64)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, i32>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::I64(s.iter().map(|&x| Some(x as i64)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, bool>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::Bool(s.iter().map(|&x| Some(x)).collect()));
    }

    // Fallback: string / object sequence (e.g. numpy <U..., dtype=object, or Python list)
    let iter = obj
        .try_iter()
        .map_err(|_| PyErr::new::<PyTypeError, _>("Column must be a 1D numpy array or iterable"))?;
    let mut vals: Vec<Option<String>> = Vec::with_capacity(expected_len);
    for item_res in iter {
        let item = item_res?;
        if item.is_none() {
            vals.push(None);
        } else if let Ok(f) = item.extract::<f64>() {
            if f.is_nan() {
                vals.push(None);
            } else {
                vals.push(Some(f.to_string()));
            }
        } else {
            let s = item.str()?.to_string();
            if s.is_empty() {
                vals.push(None);
            } else {
                vals.push(Some(s));
            }
        }
    }
    Ok(ColData::Str(vals))
}

fn py_to_crater_table(obj: &Bound<'_, PyAny>) -> PyResult<CraterTable> {
    let tup = obj.cast::<PyTuple>()?;
    if tup.len() != 2 {
        return Err(PyErr::new::<PyValueError, _>(
            "Crater table must be a 2-tuple: (ids_u64_array, columns_dict)",
        ));
    }
    let ids_arr: PyReadonlyArray1<'_, u64> = tup.get_item(0)?.extract()?;
    let ids: Vec<u64> = ids_arr.as_slice()?.to_vec();
    let cols_dict = tup.get_item(1)?;
    let cols_dict = cols_dict.cast::<PyDict>()?;

    let mut columns = BTreeMap::new();
    for (k, v) in cols_dict.iter() {
        let name: String = k.extract()?;
        let col = extract_col_data(&v, ids.len())?;
        if col.len() != ids.len() {
            return Err(PyErr::new::<PyValueError, _>(format!(
                "Column '{name}' length ({}) != ids length ({})",
                col.len(),
                ids.len()
            )));
        }
        columns.insert(name, col);
    }

    Ok(CraterTable { ids, columns })
}

fn col_data_to_py<'py>(py: Python<'py>, col: ColData) -> PyResult<Bound<'py, PyAny>> {
    match col {
        ColData::F64(v) => {
            let out: Vec<f64> = v.into_iter().map(|x| x.unwrap_or(f64::NAN)).collect();
            Ok(PyArray1::from_vec(py, out).into_any())
        }
        ColData::I64(v) => {
            if v.iter().all(|x| x.is_some()) {
                let out: Vec<i64> = v.into_iter().map(|x| x.unwrap()).collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else if v
                .iter()
                .flatten()
                .all(|&n| n.unsigned_abs() <= F64_MAX_EXACT_INT)
            {
                let out: Vec<f64> = v
                    .into_iter()
                    .map(|x| x.map(|n| n as f64).unwrap_or(f64::NAN))
                    .collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else {
                let list = PyList::empty(py);
                for x in v {
                    list.append(x)?;
                }
                Ok(list.into_any())
            }
        }
        ColData::U64(v) => {
            if v.iter().all(|x| x.is_some()) {
                let out: Vec<u64> = v.into_iter().map(|x| x.unwrap()).collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else {
                // Preserve exact 64-bit integer precision (values > 2^53 must never be cast to f64)
                let list = PyList::empty(py);
                for x in v {
                    list.append(x)?;
                }
                Ok(list.into_any())
            }
        }
        ColData::Bool(v) => {
            if v.iter().all(|x| x.is_some()) {
                let out: Vec<bool> = v.into_iter().map(|x| x.unwrap()).collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else {
                let list = PyList::empty(py);
                for x in v {
                    list.append(x)?;
                }
                Ok(list.into_any())
            }
        }
        ColData::Str(v) => {
            let list = PyList::empty(py);
            for x in v {
                list.append(x)?;
            }
            Ok(list.into_any())
        }
    }
}

fn crater_table_to_py<'py>(py: Python<'py>, table: CraterTable) -> PyResult<Bound<'py, PyTuple>> {
    let ids = PyArray1::from_vec(py, table.ids);
    let dict = PyDict::new(py);
    for (k, col) in table.columns {
        dict.set_item(k, col_data_to_py(py, col)?)?;
    }
    PyTuple::new(py, [ids.into_any(), dict.into_any()])
}

/// Pure-Rust Apache Parquet sharded store for Cratermaker `Counting` data.
#[pyclass(
    name = "CountingStore",
    module = "cratermaker.bindings.counting_bindings"
)]
pub struct PyCountingStore {
    inner: CountingStore,
}

#[pymethods]
impl PyCountingStore {
    /// Open or create a sharded Parquet counting store at `store_dir`.
    #[new]
    #[pyo3(signature = (store_dir, shard_size=Some(DEFAULT_SHARD_SIZE)))]
    pub fn new(py: Python<'_>, store_dir: String, shard_size: Option<usize>) -> PyResult<Self> {
        let inner = py
            .detach(|| CountingStore::open_or_create(&store_dir, shard_size))
            .map_err(to_py_err)?;
        Ok(Self { inner })
    }

    /// Persist observed and/or emplaced crater tables for `interval`.
    #[pyo3(signature = (interval, observed=None, emplaced=None, time_variables=None, flush=true))]
    pub fn save_interval(
        &mut self,
        py: Python<'_>,
        interval: i64,
        observed: Option<&Bound<'_, PyAny>>,
        emplaced: Option<&Bound<'_, PyAny>>,
        time_variables: Option<&Bound<'_, PyDict>>,
        flush: bool,
    ) -> PyResult<()> {
        let obs_tbl = match observed {
            Some(o) if !o.is_none() => Some(py_to_crater_table(o)?),
            _ => None,
        };
        let emp_tbl = match emplaced {
            Some(e) if !e.is_none() => Some(py_to_crater_table(e)?),
            _ => None,
        };
        let tv_map = extract_time_variables(time_variables)?;
        let inner = &mut self.inner;
        py.detach(|| {
            inner.save_interval(interval, obs_tbl.as_ref(), emp_tbl.as_ref(), &tv_map, flush)
        })
        .map_err(to_py_err)
    }

    /// Flush any buffered shard data and manifest updates to disk.
    pub fn flush(&mut self, py: Python<'_>) -> PyResult<()> {
        let inner = &mut self.inner;
        py.detach(|| inner.flush()).map_err(to_py_err)
    }

    /// Load the `(ids, columns)` observed crater table for `interval`.
    pub fn load_observed<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let inner = &self.inner;
        let tbl = py
            .detach(|| inner.load_observed(interval))
            .map_err(to_py_err)?;
        crater_table_to_py(py, tbl)
    }

    /// Load the `(ids, columns)` emplaced crater table for `interval`.
    pub fn load_emplaced<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let inner = &self.inner;
        let tbl = py
            .detach(|| inner.load_emplaced(interval))
            .map_err(to_py_err)?;
        crater_table_to_py(py, tbl)
    }

    /// Return `(observed_intervals, emplaced_intervals)` currently saved in the store.
    pub fn get_saved_interval_numbers(&self) -> (Vec<i64>, Vec<i64>) {
        self.inner.get_saved_interval_numbers()
    }

    /// Return `interval -> {name -> value}` scalar time variables recorded in the store.
    #[pyo3(signature = (interval=None))]
    pub fn get_time_variables<'py>(
        &self,
        py: Python<'py>,
        interval: Option<i64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        time_variables_to_py(py, self.inner.get_time_variables(interval))
    }

    /// Delete all saved counting records at or after `interval`.
    pub fn truncate_from(&mut self, py: Python<'_>, interval: i64) -> PyResult<()> {
        let inner = &mut self.inner;
        py.detach(|| inner.truncate_from(interval))
            .map_err(to_py_err)
    }
}
