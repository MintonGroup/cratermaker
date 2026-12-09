//! PyO3 bindings for Zarr v3 keyframe-sharded surface variable and ragged-data persistence.

use crate::convert::{
    attrs_from_py, attrs_to_py, extract_time_variables, time_variables_to_py, to_py_err,
};
use crate::subsurface::PyCompositionStack;
use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_core::DEFAULT_SHARD_SIZE;
use cratermaker_core::surface::storage::{
    RaggedInput, SurfaceStore, VarData, VarDataRef, VarPayload, VarPayloadRef,
};
use numpy::ndarray::{ArrayD, IxDyn};
use numpy::{PyArrayDyn, PyReadonlyArrayDyn, PyUntypedArrayMethods};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList, PyTuple};
use std::collections::BTreeMap;

/// Keeps a NumPy array guard (when C-contiguous) or fallback owned `VarData` alive on the caller stack
/// while `VarPayloadRef` borrows its slice across `py.detach`.
enum VarGuard<'py> {
    F64(PyReadonlyArrayDyn<'py, f64>),
    F32(PyReadonlyArrayDyn<'py, f32>),
    U64(PyReadonlyArrayDyn<'py, u64>),
    I64(PyReadonlyArrayDyn<'py, i64>),
    U32(PyReadonlyArrayDyn<'py, u32>),
    I32(PyReadonlyArrayDyn<'py, i32>),
    Owned(VarData),
}

impl<'py> VarGuard<'py> {
    fn as_data_ref(&self) -> VarDataRef<'_> {
        match self {
            VarGuard::F64(a) => VarDataRef::F64(a.as_slice().expect("checked contiguous")),
            VarGuard::F32(a) => VarDataRef::F32(a.as_slice().expect("checked contiguous")),
            VarGuard::U64(a) => VarDataRef::U64(a.as_slice().expect("checked contiguous")),
            VarGuard::I64(a) => VarDataRef::I64(a.as_slice().expect("checked contiguous")),
            VarGuard::U32(a) => VarDataRef::U32(a.as_slice().expect("checked contiguous")),
            VarGuard::I32(a) => VarDataRef::I32(a.as_slice().expect("checked contiguous")),
            VarGuard::Owned(d) => d.as_ref(),
        }
    }
}

struct ExtractedEntry<'py> {
    name: String,
    dims: Vec<String>,
    shape: Vec<usize>,
    attrs: serde_json::Map<String, serde_json::Value>,
    guard: VarGuard<'py>,
}

fn extract_var_guard<'py>(obj: &Bound<'py, PyAny>) -> PyResult<(Vec<usize>, VarGuard<'py>)> {
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, f64>>() {
        let shape = arr.shape().to_vec();
        if arr.as_slice().is_ok() {
            return Ok((shape, VarGuard::F64(arr)));
        }
        let a = arr.as_array();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::F64(std.iter().copied().collect())),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, f32>>() {
        let shape = arr.shape().to_vec();
        if arr.as_slice().is_ok() {
            return Ok((shape, VarGuard::F32(arr)));
        }
        let a = arr.as_array();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::F32(std.iter().copied().collect())),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, u64>>() {
        let shape = arr.shape().to_vec();
        if arr.as_slice().is_ok() {
            return Ok((shape, VarGuard::U64(arr)));
        }
        let a = arr.as_array();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::U64(std.iter().copied().collect())),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, i64>>() {
        let shape = arr.shape().to_vec();
        if arr.as_slice().is_ok() {
            return Ok((shape, VarGuard::I64(arr)));
        }
        let a = arr.as_array();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::I64(std.iter().copied().collect())),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, u32>>() {
        let shape = arr.shape().to_vec();
        if arr.as_slice().is_ok() {
            return Ok((shape, VarGuard::U32(arr)));
        }
        let a = arr.as_array();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::U32(std.iter().copied().collect())),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, i32>>() {
        let shape = arr.shape().to_vec();
        if arr.as_slice().is_ok() {
            return Ok((shape, VarGuard::I32(arr)));
        }
        let a = arr.as_array();
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::I32(std.iter().copied().collect())),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArrayDyn<'py, bool>>() {
        let a = arr.as_array();
        let shape = a.shape().to_vec();
        if let Ok(s) = arr.as_slice() {
            // bool is 1 byte (`0` or `1`) in NumPy; convert in a linear pass
            return Ok((
                shape,
                VarGuard::Owned(VarData::Bool(s.iter().map(|&b| u8::from(b)).collect())),
            ));
        }
        let std = a.as_standard_layout();
        return Ok((
            shape,
            VarGuard::Owned(VarData::Bool(std.iter().map(|&b| u8::from(b)).collect())),
        ));
    }
    Err(PyErr::new::<PyTypeError, _>(
        "Unsupported numpy array dtype for SurfaceStore (supported: float64, float32, uint64, int64, uint32, int32, bool)",
    ))
}

fn extract_borrowed_entries<'py>(
    vars_dict: &Bound<'py, PyDict>,
) -> PyResult<Vec<ExtractedEntry<'py>>> {
    let mut out = Vec::with_capacity(vars_dict.len());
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
        let (shape, guard) = extract_var_guard(&arr_obj)?;
        let attrs = attrs_from_py(attrs_obj.cast::<PyDict>().ok());
        out.push(ExtractedEntry {
            name,
            dims,
            shape,
            attrs,
            guard,
        });
    }
    Ok(out)
}

fn entries_to_payload_refs<'a>(
    entries: &'a [ExtractedEntry<'_>],
) -> BTreeMap<&'a str, VarPayloadRef<'a>> {
    let mut out = BTreeMap::new();
    for e in entries {
        out.insert(
            e.name.as_str(),
            VarPayloadRef {
                dims: e.dims.clone(),
                shape: e.shape.clone(),
                attrs: e.attrs.clone(),
                data: e.guard.as_data_ref(),
            },
        );
    }
    out
}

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
        let entries = extract_borrowed_entries(vars)?;
        let payload_refs = entries_to_payload_refs(&entries);
        let inner = &mut self.inner;
        let res = py.detach(|| inner.save_static_borrowed(&payload_refs));
        drop(entries);
        res.map_err(to_py_err)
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
        let entries = extract_borrowed_entries(vars)?;
        let payload_refs = entries_to_payload_refs(&entries);
        let tv_map = extract_time_variables(time_variables)?;
        let inner = &mut self.inner;
        let res = py.detach(|| inner.save_interval_borrowed(interval, &payload_refs, &tv_map));
        drop(entries);
        res.map_err(to_py_err)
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

    /// Persist named [`PyRaggedFaceData`] entries (plus an optional live [`PyCompositionStack`]) at `interval`
    /// without deep-cloning ragged columns on the GIL thread.
    #[pyo3(signature = (interval, ragged_dict, composition=None, composition_name="subsurface_composition"))]
    pub fn save_ragged_interval(
        &mut self,
        py: Python<'_>,
        interval: i64,
        ragged_dict: &Bound<'_, PyDict>,
        composition: Option<&Bound<'_, PyCompositionStack>>,
        composition_name: &str,
    ) -> PyResult<()> {
        let comp_guard = composition.map(|c| c.try_borrow()).transpose()?;
        let has_live_comp = comp_guard
            .as_ref()
            .is_some_and(|c| c.inner.n_materials() > 0);
        let mut guards: Vec<(String, PyRef<'_, PyRaggedFaceData>)> =
            Vec::with_capacity(ragged_dict.len());
        for (k, v) in ragged_dict.iter() {
            let name: String = k.extract()?;
            if composition.is_some() && name == composition_name {
                // Handled directly via `composition` (or omitted when `n_materials == 0`)
                continue;
            }
            let py_r: PyRef<'_, PyRaggedFaceData> = v.extract()?;
            guards.push((name, py_r));
        }

        let mut inputs: BTreeMap<&str, RaggedInput<'_>> = BTreeMap::new();
        for (name, py_r) in &guards {
            inputs.insert(name.as_str(), RaggedInput::FaceData(&py_r.inner));
        }
        if has_live_comp && let Some(ref c) = comp_guard {
            inputs.insert(composition_name, RaggedInput::Composition(&c.inner));
        }

        let inner = &mut self.inner;
        let res = py.detach(|| inner.save_ragged_inputs(interval, &inputs));
        drop(inputs);
        drop(guards);
        drop(comp_guard);
        res.map_err(to_py_err)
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
