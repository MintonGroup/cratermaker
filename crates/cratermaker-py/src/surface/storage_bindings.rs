use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_components::surface::storage::{SurfaceStore, VarData, VarPayload};
use numpy::ndarray::{ArrayD, IxDyn};
use numpy::{PyArrayDyn, PyReadonlyArrayDyn};
use pyo3::exceptions::{PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString, PyTuple};
use std::collections::BTreeMap;

fn py_to_json_value(obj: &Bound<'_, PyAny>) -> serde_json::Value {
    if obj.is_none() {
        serde_json::Value::Null
    } else if let Ok(b) = obj.cast::<PyBool>() {
        serde_json::Value::Bool(b.is_true())
    } else if let Ok(i) = obj.extract::<i64>() {
        serde_json::json!(i)
    } else if let Ok(f) = obj.extract::<f64>() {
        serde_json::json!(f)
    } else if let Ok(s) = obj.extract::<String>() {
        serde_json::Value::String(s)
    } else if let Ok(list) = obj.cast::<PyList>() {
        serde_json::Value::Array(list.iter().map(|item| py_to_json_value(&item)).collect())
    } else if let Ok(dict) = obj.cast::<PyDict>() {
        let mut m = serde_json::Map::new();
        for (k, v) in dict.iter() {
            if let Ok(ks) = k.extract::<String>() {
                m.insert(ks, py_to_json_value(&v));
            }
        }
        serde_json::Value::Object(m)
    } else {
        serde_json::Value::String(obj.str().map(|s| s.to_string()).unwrap_or_default())
    }
}

fn json_to_py_value<'py>(py: Python<'py>, val: &serde_json::Value) -> PyResult<Bound<'py, PyAny>> {
    match val {
        serde_json::Value::Null => Ok(py.None().into_bound(py)),
        serde_json::Value::Bool(b) => Ok(PyBool::new(py, *b).to_owned().into_any()),
        serde_json::Value::Number(n) => {
            if let Some(i) = n.as_i64() {
                Ok(PyInt::new(py, i).into_any())
            } else if let Some(u) = n.as_u64() {
                Ok(PyInt::new(py, u).into_any())
            } else if let Some(f) = n.as_f64() {
                Ok(PyFloat::new(py, f).into_any())
            } else {
                Ok(py.None().into_bound(py))
            }
        }
        serde_json::Value::String(s) => Ok(PyString::new(py, s).into_any()),
        serde_json::Value::Array(arr) => {
            let list = PyList::empty(py);
            for item in arr {
                list.append(json_to_py_value(py, item)?)?;
            }
            Ok(list.into_any())
        }
        serde_json::Value::Object(map) => {
            let dict = PyDict::new(py);
            for (k, v) in map {
                dict.set_item(k, json_to_py_value(py, v)?)?;
            }
            Ok(dict.into_any())
        }
    }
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
        return Ok((shape, VarData::Bool(std.iter().map(|&b| u8::from(b)).collect())));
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
        let attrs = if attrs_obj.is_none() {
            serde_json::Map::new()
        } else if let Ok(d) = attrs_obj.cast::<PyDict>() {
            let mut m = serde_json::Map::new();
            for (ak, av) in d.iter() {
                if let Ok(aks) = ak.extract::<String>() {
                    m.insert(aks, py_to_json_value(&av));
                }
            }
            m
        } else {
            serde_json::Map::new()
        };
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
        let attrs_dict = PyDict::new(py);
        for (ak, av) in &payload.attrs {
            attrs_dict.set_item(ak, json_to_py_value(py, av)?)?;
        }
        let dims_list = PyList::new(py, &payload.dims)?;
        let tup = PyTuple::new(py, [dims_list.into_any(), arr, attrs_dict.into_any()])?;
        dict.set_item(name, tup)?;
    }
    Ok(dict)
}

/// Pure-Rust Zarr v3 keyframe-sharded surface store with adaptive bidirectional XOR deltas.
#[pyclass(name = "SurfaceStore")]
pub struct PySurfaceStore {
    inner: SurfaceStore,
}

#[pymethods]
impl PySurfaceStore {
    #[new]
    #[pyo3(signature = (store_dir, shard_size=Some(50), storage_precision=None))]
    pub fn new(
        store_dir: String,
        shard_size: Option<usize>,
        storage_precision: Option<f64>,
    ) -> PyResult<Self> {
        let inner = SurfaceStore::open_or_create(&store_dir, shard_size, storage_precision)
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))?;
        Ok(Self { inner })
    }

    pub fn save_static(&mut self, vars: &Bound<'_, PyDict>) -> PyResult<()> {
        let payloads = py_dict_to_payloads(vars)?;
        self.inner
            .save_static(&payloads)
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))
    }

    #[pyo3(signature = (interval, vars, time_variables=None))]
    pub fn save_interval(
        &mut self,
        interval: i64,
        vars: &Bound<'_, PyDict>,
        time_variables: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<bool> {
        let payloads = py_dict_to_payloads(vars)?;
        let mut tv_map = BTreeMap::new();
        if let Some(tvd) = time_variables {
            for (k, v) in tvd.iter() {
                let ks: String = k.extract()?;
                if let Ok(fv) = v.extract::<f64>() {
                    tv_map.insert(ks, fv);
                }
            }
        }
        self.inner
            .save_interval(interval, &payloads, &tv_map)
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))
    }

    #[pyo3(signature = (interval, var_names=None, include_static=true))]
    pub fn load_interval<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
        var_names: Option<Vec<String>>,
        include_static: bool,
    ) -> PyResult<Bound<'py, PyDict>> {
        let payloads = self
            .inner
            .load_interval(interval, var_names.as_deref(), include_static)
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))?;
        payloads_to_py_dict(py, payloads)
    }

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
        let next = self
            .inner
            .step_interval(from_interval, to_interval, &cur, var_names.as_deref())
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))?;
        payloads_to_py_dict(py, next)
    }

    pub fn get_saved_interval_numbers(&self) -> Vec<i64> {
        self.inner.get_saved_interval_numbers()
    }

    #[pyo3(signature = (interval=None))]
    pub fn get_time_variables<'py>(
        &self,
        py: Python<'py>,
        interval: Option<i64>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let tv = self.inner.get_time_variables(interval);
        let outer = PyDict::new(py);
        for (iv, map) in tv {
            let inner = PyDict::new(py);
            for (k, v) in map {
                inner.set_item(k, v)?;
            }
            outer.set_item(iv, inner)?;
        }
        Ok(outer)
    }

    pub fn truncate_from(&mut self, interval: i64) -> PyResult<()> {
        self.inner
            .truncate_from(interval)
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))
    }

    pub fn save_ragged_interval(
        &mut self,
        interval: i64,
        ragged_dict: &Bound<'_, PyDict>,
    ) -> PyResult<()> {
        let mut map = BTreeMap::new();
        for (k, v) in ragged_dict.iter() {
            let name: String = k.extract()?;
            let py_r: PyRef<'_, PyRaggedFaceData> = v.extract()?;
            map.insert(name, py_r.inner.clone());
        }
        self.inner
            .save_ragged_interval(interval, &map)
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))
    }

    pub fn list_ragged_names(&self, interval: i64) -> Vec<String> {
        self.inner.list_ragged_names(interval)
    }

    #[pyo3(signature = (interval, names=None))]
    pub fn load_ragged_interval<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
        names: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyDict>> {
        let loaded = self
            .inner
            .load_ragged_interval(interval, names.as_deref())
            .map_err(|e| PyErr::new::<PyRuntimeError, _>(e))?;
        let dict = PyDict::new(py);
        for (k, v) in loaded {
            dict.set_item(k, Py::new(py, PyRaggedFaceData { inner: v })?)?;
        }
        Ok(dict)
    }
}
