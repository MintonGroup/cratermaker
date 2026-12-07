//! PyO3 bindings for Zarr v3 keyframe-sharded surface variable and ragged-data persistence.

use crate::convert::{
    attrs_from_py, attrs_to_py, extract_time_variables, time_variables_to_py, to_py_err,
};
use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_core::DEFAULT_SHARD_SIZE;
use cratermaker_core::surface::storage::{SurfaceStore, VarData, VarPayload};
use numpy::ndarray::{ArrayD, IxDyn};
use numpy::{PyArrayDyn, PyReadonlyArrayDyn};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use std::collections::BTreeMap;

fn extract_var_data(obj: &Bound<'_, PyAny>) -> PyResult<(Vec<usize>, VarData)> {
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, f64>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((shape, VarData::F64(std.iter().copied().collect())));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, f32>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((shape, VarData::F32(std.iter().copied().collect())));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, u64>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((shape, VarData::U64(std.iter().copied().collect())));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, i64>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((shape, VarData::I64(std.iter().copied().collect())));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, u32>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((shape, VarData::U32(std.iter().copied().collect())));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, i32>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((shape, VarData::I32(std.iter().copied().collect())));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'_, bool>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarData::Bool(std.iter().map(|&b| u8::from(b)).collect()),
        ));
    }
    Err(PyErr::new::<PyTypeError, _>(
        "Unsupported numpy array dtype for SurfaceStore (supported: float64, float32, uint64, int64, uint32, int32, bool)",
    ))
}

fn var_data_to_py<'py>(
    py: Python<'py>,
    shape: &[usize],
    data: VarData,
) -> PyResult<Bound<'py, PyAny>> {
    let ix = IxDyn(shape);
    match data {
        VarData::F64(v) => {
            let a = ArrayD::from_shape_vec(ix, v)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
        VarData::F32(v) => {
            let a = ArrayD::from_shape_vec(ix, v)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
        VarData::U64(v) => {
            let a = ArrayD::from_shape_vec(ix, v)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
        VarData::I64(v) => {
            let a = ArrayD::from_shape_vec(ix, v)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
        VarData::U32(v) => {
            let a = ArrayD::from_shape_vec(ix, v)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
        VarData::I32(v) => {
            let a = ArrayD::from_shape_vec(ix, v)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
        VarData::Bool(v) => {
            let bv: Vec<bool> = v.into_iter().map(|x| x != 0).collect();
            let a = ArrayD::from_shape_vec(ix, bv)
                .map_err(|e| PyErr::new::<PyValueError, _>(format!("Shape mismatch: {e}")))?;
            Ok(PyArrayDyn::from_owned_array(py, a).into_any())
        }
    }
}

fn py_dict_to_payloads(vars_dict: &Bound<'_, PyDict>) -> PyResult<BTreeMap<String, VarPayload>> {
    let mut out = BTreeMap::new();
    for (k, v) in vars_dict.iter() {
        let name: String = k.extract()?;
        let tup = v.cast::<PyTuple>()?;
        if tup.len() != 3 {
            return Err(PyErr::new::<PyValueError, _>(
                "Each variable entry must be a 3-tuple: (dims, array, attrs)",
            ));
        }
        let dims: Vec<String> = tup.get_item(0)?.extract()?;
        let arr_obj = tup.get_item(1)?;
        let attrs_obj = tup.get_item(2)?;
        let (shape, data) = extract_var_data(&arr_obj)?;
        let attrs = attrs_from_py(attrs_obj.cast::<PyDict>().ok());
        out.insert(
            name,
            VarPayload {
                dims,
                shape,
                attrs,
                data,
            },
        );
    }
    Ok(out)
}

fn payloads_to_py_dict<'py>(
    py: Python<'py>,
    payloads: BTreeMap<String, VarPayload>,
) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    for (name, payload) in payloads {
        let arr = var_data_to_py(py, &payload.shape, payload.data)?;
        let attrs_dict = attrs_to_py(py, &payload.attrs)?;
        let dims_list = PyList::new(py, &payload.dims)?;
        let tup = PyTuple::new(py, [dims_list.into_any(), arr, attrs_dict.into_any()])?;
        dict.set_item(name, tup)?;
    }
    Ok(dict)
}

/// Pure-Rust Zarr v3 keyframe-sharded surface store with adaptive bidirectional XOR deltas.
#[pyclass(
    name = "SurfaceStore",
    module = "cratermaker.bindings.surface_bindings"
)]
pub struct PySurfaceStore {
    inner: SurfaceStore,
}

#[pymethods]
impl PySurfaceStore {
    /// Open or create a sharded Zarr v3 surface store at `store_dir`.
    #[new]
    #[pyo3(signature = (store_dir, shard_size=Some(DEFAULT_SHARD_SIZE), storage_precision=None))]
    pub fn new(
        py: Python<'_>,
        store_dir: String,
        shard_size: Option<usize>,
        storage_precision: Option<f64>,
    ) -> PyResult<Self> {
        let inner = py
            .detach(|| SurfaceStore::open_or_create(&store_dir, shard_size, storage_precision))
            .map_err(to_py_err)?;
        Ok(Self { inner })
    }

    /// Persist static (time-invariant) surface variables in the store.
    pub fn save_static(&mut self, py: Python<'_>, vars: &Bound<'_, PyDict>) -> PyResult<()> {
        let payloads = py_dict_to_payloads(vars)?;
        let inner = &mut self.inner;
        py.detach(|| inner.save_static(&payloads))
            .map_err(to_py_err)
    }

    /// Persist dynamic surface variables for `interval`, returning `true` if a new keyframe was written.
    #[pyo3(signature = (interval, vars, time_variables=None))]
    pub fn save_interval(
        &mut self,
        py: Python<'_>,
        interval: i64,
        vars: &Bound<'_, PyDict>,
        time_variables: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<bool> {
        let payloads = py_dict_to_payloads(vars)?;
        let tv_map = extract_time_variables(time_variables)?;
        let inner = &mut self.inner;
        py.detach(|| inner.save_interval(interval, &payloads, &tv_map))
            .map_err(to_py_err)
    }

    /// Load dynamic (and optionally static) surface variables at `interval`.
    #[pyo3(signature = (interval, var_names=None, include_static=true))]
    pub fn load_interval<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
        var_names: Option<Vec<String>>,
        include_static: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let inner = &self.inner;
        let payloads = py
            .detach(|| inner.load_interval(interval, var_names.as_deref(), include_static))
            .map_err(to_py_err)?;
        payloads_to_py_dict(py, payloads)
    }

    /// Step incrementally from `from_interval` (`current_state`) to `to_interval` via XOR deltas.
    #[pyo3(signature = (from_interval, to_interval, current_state, var_names=None))]
    pub fn step_interval<'py>(
        &self,
        py: Python<'py>,
        from_interval: i64,
        to_interval: i64,
        current_state: &Bound<'_, PyDict>,
        var_names: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let cur = py_dict_to_payloads(current_state)?;
        let inner = &self.inner;
        let next = py
            .detach(|| inner.step_interval(from_interval, to_interval, &cur, var_names.as_deref()))
            .map_err(to_py_err)?;
        payloads_to_py_dict(py, next)
    }

    /// Return sorted interval numbers currently saved in the store.
    pub fn get_saved_interval_numbers(&self) -> Vec<i64> {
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

    /// Delete all saved surface intervals at or after `interval`.
    pub fn truncate_from(&mut self, py: Python<'_>, interval: i64) -> PyResult<()> {
        let inner = &mut self.inner;
        py.detach(|| inner.truncate_from(interval))
            .map_err(to_py_err)
    }

    /// Persist named [`PyRaggedFaceData`] entries at `interval`.
    pub fn save_ragged_interval(
        &mut self,
        py: Python<'_>,
        interval: i64,
        ragged_dict: &Bound<'_, PyDict>,
    ) -> PyResult<()> {
        let mut map = BTreeMap::new();
        for (k, v) in ragged_dict.iter() {
            let name: String = k.extract()?;
            let py_r: PyRef<'_, PyRaggedFaceData> = v.extract()?;
            map.insert(name, py_r.inner.clone());
        }
        let inner = &mut self.inner;
        py.detach(|| inner.save_ragged_interval(interval, &map))
            .map_err(to_py_err)
    }

    /// List all ragged variable names persisted at `interval`.
    pub fn list_ragged_names(&self, interval: i64) -> Vec<String> {
        self.inner.list_ragged_names(interval)
    }

    /// Load named (or all) [`PyRaggedFaceData`] entries persisted at `interval`.
    #[pyo3(signature = (interval, names=None))]
    pub fn load_ragged_interval<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
        names: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let inner = &self.inner;
        let loaded = py
            .detach(|| inner.load_ragged_interval(interval, names.as_deref()))
            .map_err(to_py_err)?;
        let dict = PyDict::new(py);
        for (k, v) in loaded {
            dict.set_item(k, Py::new(py, PyRaggedFaceData { inner: v })?)?;
        }
        Ok(dict)
    }
}
