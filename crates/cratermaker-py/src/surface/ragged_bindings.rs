use crate::convert::{
    attrs_from_py, attrs_to_py, extract_opt_usize_indices, extract_usize_indices, py_to_json,
    to_py_err,
};
use cratermaker_components::surface::ragged::{
    RaggedCol, RaggedDtype, RaggedFaceData, RaggedSchema,
};
use numpy::{PyArray1, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyString, PyTuple};
use std::collections::BTreeMap;

/// Build an Awkward Array `Form` JSON descriptor matching `awkward.from_buffers(...)`.
fn awkward_form_json(schema: &RaggedSchema) -> serde_json::Value {
    match schema {
        RaggedSchema::Scalar { dtype } => serde_json::json!({
            "class": "ListOffsetArray",
            "offsets": "i64",
            "form_key": "outer",
            "content": {
                "class": "NumpyArray",
                "primitive": dtype.as_str(),
                "form_key": "values"
            }
        }),
        RaggedSchema::Record { fields } => {
            let mut contents = serde_json::Map::new();
            for (k, dt) in fields {
                contents.insert(
                    k.clone(),
                    serde_json::json!({
                        "class": "NumpyArray",
                        "primitive": dt.as_str(),
                        "form_key": format!("outer__{k}")
                    }),
                );
            }
            serde_json::json!({
                "class": "ListOffsetArray",
                "offsets": "i64",
                "form_key": "outer",
                "content": {
                    "class": "RecordArray",
                    "fields": fields.keys().cloned().collect::<Vec<_>>(),
                    "contents": fields.keys().map(|k| contents[k].clone()).collect::<Vec<_>>()
                }
            })
        }
        RaggedSchema::NestedRecord {
            outer_fields,
            inner_field_name,
            inner_fields,
        } => {
            let mut field_names: Vec<String> = outer_fields.keys().cloned().collect();
            let mut contents: Vec<serde_json::Value> = outer_fields
                .iter()
                .map(|(k, dt)| {
                    serde_json::json!({
                        "class": "NumpyArray",
                        "primitive": dt.as_str(),
                        "form_key": format!("outer__{k}")
                    })
                })
                .collect();

            let inner_names: Vec<String> = inner_fields.keys().cloned().collect();
            let inner_contents: Vec<serde_json::Value> = inner_fields
                .iter()
                .map(|(k, dt)| {
                    serde_json::json!({
                        "class": "NumpyArray",
                        "primitive": dt.as_str(),
                        "form_key": format!("inner__{k}")
                    })
                })
                .collect();

            field_names.push(inner_field_name.clone());
            contents.push(serde_json::json!({
                "class": "ListOffsetArray",
                "offsets": "i64",
                "form_key": "inner",
                "content": {
                    "class": "RecordArray",
                    "fields": inner_names,
                    "contents": inner_contents
                }
            }));

            serde_json::json!({
                "class": "ListOffsetArray",
                "offsets": "i64",
                "form_key": "outer",
                "content": {
                    "class": "RecordArray",
                    "fields": field_names,
                    "contents": contents
                }
            })
        }
    }
}

fn parse_schema_dict(dict: &Bound<'_, PyDict>) -> PyResult<BTreeMap<String, RaggedDtype>> {
    let mut out = BTreeMap::new();
    for (k, v) in dict.iter() {
        let name: String = k.extract()?;
        let dt_str: String = v.extract()?;
        let dt = RaggedDtype::parse(&dt_str).map_err(to_py_err)?;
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
#[pyclass(
    name = "RaggedFaceData",
    module = "cratermaker.bindings.surface_bindings",
    from_py_object
)]
#[derive(Clone)]
pub struct PyRaggedFaceData {
    pub(crate) inner: RaggedFaceData,
}

#[pymethods]
impl PyRaggedFaceData {
    #[staticmethod]
    #[pyo3(signature = (n_face, dtype="uint64", attrs=None))]
    pub fn scalar(n_face: usize, dtype: &str, attrs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        let dt = RaggedDtype::parse(dtype).map_err(to_py_err)?;
        Ok(Self {
            inner: RaggedFaceData::new_scalar(n_face, dt, attrs_from_py(attrs)),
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
            inner: RaggedFaceData::new_record(n_face, schema, attrs_from_py(attrs)),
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
                attrs_from_py(attrs),
            ),
        })
    }

    #[staticmethod]
    #[pyo3(signature = (dense, attrs=None))]
    pub fn from_dense_u64<'py>(
        py: Python<'py>,
        dense: PyReadonlyArray2<'py, u64>,
        attrs: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Self> {
        let a = dense.as_array();
        let n_face = a.nrows();
        let n_layer = a.ncols();
        let cow = a.as_standard_layout();
        let slice = cow
            .as_slice()
            .ok_or_else(|| PyValueError::new_err("dense array must be contiguous"))?;
        let attrs_map = attrs_from_py(attrs);
        let inner = py
            .detach(|| RaggedFaceData::from_dense_u64(n_face, n_layer, slice, attrs_map))
            .map_err(to_py_err)?;
        Ok(Self { inner })
    }

    #[getter]
    pub fn n_face(&self) -> usize {
        self.inner.n_face()
    }

    #[getter]
    pub fn attrs<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        attrs_to_py(py, self.inner.attrs())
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
        let fi = extract_usize_indices(&face_indices)?;
        self.inner.push_u64(&fi, tag).map_err(to_py_err)
    }

    #[pyo3(signature = (remove_ids, face_indices=None))]
    pub fn remove_u64(
        &mut self,
        remove_ids: PyReadonlyArray1<'_, u64>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<()> {
        let rem = remove_ids.as_slice()?;
        let fi = extract_opt_usize_indices(&face_indices)?;
        self.inner.remove_u64(rem, fi.as_deref()).map_err(to_py_err)
    }

    #[pyo3(signature = (face_indices=None))]
    pub fn unique_u64<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<u64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let out = py
            .detach(|| inner.unique_u64(fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_vec(py, out))
    }

    #[pyo3(signature = (tag, face_indices=None))]
    pub fn contains_u64(
        &self,
        tag: u64,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<bool> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        self.inner
            .contains_u64(tag, fi.as_deref())
            .map_err(to_py_err)
    }

    pub fn set_face_record(&mut self, face_idx: usize, cols: &Bound<'_, PyDict>) -> PyResult<()> {
        let mut map = BTreeMap::new();
        for (k, v) in cols.iter() {
            let name: String = k.extract()?;
            map.insert(name, extract_ragged_col(&v)?);
        }
        self.inner.set_face_record(face_idx, map).map_err(to_py_err)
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
            .map_err(to_py_err)
    }

    /// Pack into CSR arrays: `(outer_offsets, outer_cols, inner_offsets, inner_cols, awkward_form_json, attrs)`.
    #[pyo3(signature = (face_indices=None))]
    pub fn to_csr<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'_, i64>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let csr = py
            .detach(|| inner.to_csr(fi.as_deref()))
            .map_err(to_py_err)?;
        let form_json = awkward_form_json(&csr.schema).to_string();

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
        let attrs_dict = attrs_to_py(py, &csr.attrs)?;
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
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let csr = py
            .detach(|| inner.to_csr(fi.as_deref()))
            .map_err(to_py_err)?;
        let form_str = awkward_form_json(&csr.schema).to_string();
        let form = ak
            .getattr("forms")?
            .call_method1("from_json", (form_str,))?;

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
