use cratermaker_components::surface::ragged::{RaggedCol, RaggedDtype, RaggedFaceData};
use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyRuntimeError, PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyBool, PyDict, PyFloat, PyInt, PyList, PyString, PyTuple};
use std::collections::BTreeMap;

fn py_to_json(obj: &Bound<'_, PyAny>) -> serde_json::Value {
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
        serde_json::Value::Array(list.iter().map(|item| py_to_json(&item)).collect())
    } else if let Ok(dict) = obj.cast::<PyDict>() {
        let mut m = serde_json::Map::new();
        for (k, v) in dict.iter() {
            if let Ok(ks) = k.extract::<String>() {
                m.insert(ks, py_to_json(&v));
            }
        }
        serde_json::Value::Object(m)
    } else {
        serde_json::Value::String(obj.str().map(|s| s.to_string()).unwrap_or_default())
    }
}

fn json_to_py<'py>(py: Python<'py>, val: &serde_json::Value) -> PyResult<Bound<'py, PyAny>> {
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
                list.append(json_to_py(py, item)?)?;
            }
            Ok(list.into_any())
        }
        serde_json::Value::Object(map) => {
            let dict = PyDict::new(py);
            for (k, v) in map {
                dict.set_item(k, json_to_py(py, v)?)?;
            }
            Ok(dict.into_any())
        }
    }
}

fn extract_attrs(attrs: Option<&Bound<'_, PyDict>>) -> serde_json::Map<String, serde_json::Value> {
    let mut m = serde_json::Map::new();
    if let Some(d) = attrs {
        for (k, v) in d.iter() {
            if let Ok(ks) = k.extract::<String>() {
                m.insert(ks, py_to_json(&v));
            }
        }
    }
    m
}

fn parse_schema_dict(dict: &Bound<'_, PyDict>) -> PyResult<BTreeMap<String, RaggedDtype>> {
    let mut out = BTreeMap::new();
    for (k, v) in dict.iter() {
        let name: String = k.extract()?;
        let dt_str: String = v.extract()?;
        let dt = RaggedDtype::from_str(&dt_str).map_err(PyValueError::new_err)?;
        out.insert(name, dt);
    }
    Ok(out)
}

fn extract_ragged_col(obj: &Bound<'_, PyAny>) -> PyResult<RaggedCol> {
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, f64>>() {
        return Ok(RaggedCol::F64(a.as_slice()?.to_vec()));
    }
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, f32>>() {
        return Ok(RaggedCol::F32(a.as_slice()?.to_vec()));
    }
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, u64>>() {
        return Ok(RaggedCol::U64(a.as_slice()?.to_vec()));
    }
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, i64>>() {
        return Ok(RaggedCol::I64(a.as_slice()?.to_vec()));
    }
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, u32>>() {
        return Ok(RaggedCol::U32(a.as_slice()?.to_vec()));
    }
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, i32>>() {
        return Ok(RaggedCol::I32(a.as_slice()?.to_vec()));
    }
    if let Ok(a) = obj.extract::<PyReadonlyArray1<'_, bool>>() {
        return Ok(RaggedCol::Bool(
            a.as_slice()?.iter().map(|&b| u8::from(b)).collect(),
        ));
    }
    Err(PyTypeError::new_err(
        "Unsupported numpy dtype for RaggedFaceData column",
    ))
}

fn ragged_col_to_py<'py>(py: Python<'py>, col: RaggedCol) -> Bound<'py, PyAny> {
    match col {
        RaggedCol::F64(v) => PyArray1::from_vec(py, v).into_any(),
        RaggedCol::F32(v) => PyArray1::from_vec(py, v).into_any(),
        RaggedCol::U64(v) => PyArray1::from_vec(py, v).into_any(),
        RaggedCol::I64(v) => PyArray1::from_vec(py, v).into_any(),
        RaggedCol::U32(v) => PyArray1::from_vec(py, v).into_any(),
        RaggedCol::I32(v) => PyArray1::from_vec(py, v).into_any(),
        RaggedCol::Bool(v) => {
            let bv: Vec<bool> = v.into_iter().map(|x| x != 0).collect();
            PyArray1::from_vec(py, bv).into_any()
        }
    }
}

/// General-purpose Rust-backed ragged per-face data structure attached to a Cratermaker `Surface`.
#[pyclass(name = "RaggedFaceData", from_py_object)]
#[derive(Clone)]
pub struct PyRaggedFaceData {
    pub(crate) inner: RaggedFaceData,
}

#[pymethods]
impl PyRaggedFaceData {
    #[staticmethod]
    #[pyo3(signature = (n_face, dtype="uint64", attrs=None))]
    pub fn scalar(
        n_face: usize,
        dtype: &str,
        attrs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let dt = RaggedDtype::from_str(dtype).map_err(PyValueError::new_err)?;
        Ok(Self {
            inner: RaggedFaceData::new_scalar(n_face, dt, extract_attrs(attrs)),
        })
    }

    #[staticmethod]
    #[pyo3(signature = (n_face, fields, attrs=None))]
    pub fn record(
        n_face: usize,
        fields: &Bound<'_, PyDict>,
        attrs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let schema = parse_schema_dict(fields)?;
        Ok(Self {
            inner: RaggedFaceData::new_record(n_face, schema, extract_attrs(attrs)),
        })
    }

    #[staticmethod]
    #[pyo3(signature = (n_face, outer_fields, inner_field_name, inner_fields, attrs=None))]
    pub fn nested(
        n_face: usize,
        outer_fields: &Bound<'_, PyDict>,
        inner_field_name: String,
        inner_fields: &Bound<'_, PyDict>,
        attrs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let outer = parse_schema_dict(outer_fields)?;
        let inner = parse_schema_dict(inner_fields)?;
        Ok(Self {
            inner: RaggedFaceData::new_nested(
                n_face,
                outer,
                inner_field_name,
                inner,
                extract_attrs(attrs),
            ),
        })
    }

    #[staticmethod]
    #[pyo3(signature = (dense, attrs=None))]
    pub fn from_dense_u64(
        dense: PyReadonlyArray2<'_, u64>,
        attrs: Option<&Bound<'_, PyDict>>,
    ) -> PyResult<Self> {
        let a = dense.as_array();
        let n_face = a.nrows();
        let n_layer = a.ncols();
        let cow = a.as_standard_layout();
        let slice = cow
            .as_slice()
            .ok_or_else(|| PyValueError::new_err("dense array must be contiguous"))?;
        let inner = RaggedFaceData::from_dense_u64(n_face, n_layer, slice, extract_attrs(attrs))
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner })
    }

    #[getter]
    pub fn n_face(&self) -> usize {
        self.inner.n_face()
    }

    #[getter]
    pub fn attrs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let dict = PyDict::new(py);
        for (k, v) in self.inner.attrs() {
            dict.set_item(k, json_to_py(py, v)?)?;
        }
        Ok(dict)
    }

    pub fn set_attr(&mut self, key: String, value: &Bound<'_, PyAny>) {
        self.inner.attrs_mut().insert(key, py_to_json(value));
    }

    pub fn face_lengths<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u64>> {
        PyArray1::from_vec(py, self.inner.face_lengths())
    }

    pub fn total_outer_len(&self) -> usize {
        self.inner.total_outer_len()
    }

    pub fn clear(&mut self) {
        self.inner.clear();
    }

    pub fn push_u64(&mut self, face_indices: PyReadonlyArray1<'_, i64>, tag: u64) -> PyResult<()> {
        let s = face_indices.as_slice()?;
        self.inner.push_u64(s, tag).map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (remove_ids, face_indices=None))]
    pub fn remove_u64(
        &mut self,
        remove_ids: PyReadonlyArray1<'_, u64>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<()> {
        let rem = remove_ids.as_slice()?;
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        self.inner.remove_u64(rem, fi).map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (face_indices=None))]
    pub fn unique_u64<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<u64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let out = self.inner.unique_u64(fi).map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_vec(py, out))
    }

    #[pyo3(signature = (tag, face_indices=None))]
    pub fn contains_u64(
        &self,
        tag: u64,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<bool> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        self.inner
            .contains_u64(tag, fi)
            .map_err(PyValueError::new_err)
    }

    pub fn set_face_record(
        &mut self,
        face_idx: usize,
        cols: &Bound<'_, PyDict>,
    ) -> PyResult<()> {
        let mut map = BTreeMap::new();
        for (k, v) in cols.iter() {
            let name: String = k.extract()?;
            map.insert(name, extract_ragged_col(&v)?);
        }
        self.inner
            .set_face_record(face_idx, map)
            .map_err(PyValueError::new_err)
    }

    pub fn set_face_nested(
        &mut self,
        face_idx: usize,
        outer_cols: &Bound<'_, PyDict>,
        inner_offsets: PyReadonlyArray1<'_, u64>,
        inner_cols: &Bound<'_, PyDict>,
    ) -> PyResult<()> {
        let mut omap = BTreeMap::new();
        for (k, v) in outer_cols.iter() {
            let name: String = k.extract()?;
            omap.insert(name, extract_ragged_col(&v)?);
        }
        let mut imap = BTreeMap::new();
        for (k, v) in inner_cols.iter() {
            let name: String = k.extract()?;
            imap.insert(name, extract_ragged_col(&v)?);
        }
        self.inner
            .set_face_nested(face_idx, omap, inner_offsets.as_slice()?.to_vec(), imap)
            .map_err(PyValueError::new_err)
    }

    /// Pack into CSR arrays: `(outer_offsets, outer_cols, inner_offsets, inner_cols, awkward_form_json, attrs)`.
    #[pyo3(signature = (face_indices=None))]
    pub fn to_csr<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let csr = self.inner.to_csr(fi).map_err(PyRuntimeError::new_err)?;
        let form_json = csr.awkward_form_json().to_string();

        let outer_off = PyArray1::from_vec(py, csr.outer_offsets).into_any();
        let outer_dict = PyDict::new(py);
        for (k, col) in csr.outer_cols {
            outer_dict.set_item(k, ragged_col_to_py(py, col))?;
        }
        let inner_off = match csr.inner_offsets {
            Some(v) => PyArray1::from_vec(py, v).into_any(),
            None => py.None().into_bound(py),
        };
        let inner_dict = PyDict::new(py);
        for (k, col) in csr.inner_cols {
            inner_dict.set_item(k, ragged_col_to_py(py, col))?;
        }
        let attrs_dict = PyDict::new(py);
        for (k, v) in &csr.attrs {
            attrs_dict.set_item(k, json_to_py(py, v)?)?;
        }
        PyTuple::new(
            py,
            [
                outer_off,
                outer_dict.into_any(),
                inner_off,
                inner_dict.into_any(),
                PyString::new(py, &form_json).into_any(),
                attrs_dict.into_any(),
            ],
        )
    }

    /// Convert to an `awkward.Array` (requires optional `awkward` package).
    #[pyo3(signature = (face_indices=None))]
    pub fn to_awkward<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let ak = py.import("awkward")?;
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let csr = self.inner.to_csr(fi).map_err(PyRuntimeError::new_err)?;
        let form_str = csr.awkward_form_json().to_string();
        let form = ak.getattr("forms")?.call_method1("from_json", (form_str,))?;

        let buffers = PyDict::new(py);
        let outer_i64: Vec<i64> = csr.outer_offsets.iter().map(|&x| x as i64).collect();
        buffers.set_item("outer-offsets", PyArray1::from_vec(py, outer_i64))?;
        if csr.outer_cols.len() == 1 && csr.outer_cols.contains_key("values") {
            let col = csr.outer_cols.into_values().next().unwrap();
            buffers.set_item("values-data", ragged_col_to_py(py, col))?;
        } else {
            for (k, col) in csr.outer_cols {
                buffers.set_item(format!("outer__{k}-data"), ragged_col_to_py(py, col))?;
            }
        }
        if let Some(ioff) = csr.inner_offsets {
            let inner_i64: Vec<i64> = ioff.iter().map(|&x| x as i64).collect();
            buffers.set_item("inner-offsets", PyArray1::from_vec(py, inner_i64))?;
            for (k, col) in csr.inner_cols {
                buffers.set_item(format!("inner__{k}-data"), ragged_col_to_py(py, col))?;
            }
        }

        ak.call_method1("from_buffers", (form, csr.n_face, buffers))
    }
}
