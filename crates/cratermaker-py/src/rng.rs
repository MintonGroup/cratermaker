//! Python bindings for the simulation random number generator (`cratermaker_core::rng`) and the crater id hash.

use crate::convert::to_py_err;
use cratermaker_core::crater::{crater_id as crater_id_rs, crater_ids_batch};
use cratermaker_core::rng::{self, GENERATOR_NAME, RngState, SimRng};
use numpy::ndarray::{ArrayD, IxDyn};
use numpy::{IntoPyArray, PyReadonlyArray1, PyReadonlyArray2};
use pyo3::BoundObject;
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::PyDict;

/// The `size` argument of the draw methods: one length or a shape.
#[derive(FromPyObject)]
pub enum Size {
    Len(i64),
    Shape(Vec<i64>),
}

impl Size {
    fn shape(&self) -> PyResult<Vec<usize>> {
        let dims = match self {
            Size::Len(n) => vec![*n],
            Size::Shape(s) => s.clone(),
        };
        dims.into_iter()
            .map(|d| {
                usize::try_from(d).map_err(|_| {
                    PyValueError::new_err(format!("size must not be negative, got {d}"))
                })
            })
            .collect()
    }
}

/// One value (a Python scalar) when `size` is None, otherwise an array of the given shape, filled in C order with GIL detached.
fn draw_into<'py, T, F>(
    py: Python<'py>,
    size: Option<Size>,
    mut draw: F,
) -> PyResult<Bound<'py, PyAny>>
where
    T: numpy::Element + IntoPyObject<'py> + Send,
    F: FnMut() -> cratermaker_core::Result<T> + Send,
{
    match size {
        None => {
            let val = draw().map_err(to_py_err)?;
            Ok(val
                .into_pyobject(py)
                .map_err(Into::into)?
                .into_any()
                .into_bound())
        }
        Some(size) => {
            let shape = size.shape()?;
            let n: usize = shape.iter().product();
            let values = py
                .detach(|| {
                    (0..n)
                        .map(|_| draw())
                        .collect::<cratermaker_core::Result<Vec<T>>>()
                })
                .map_err(to_py_err)?;
            let arr = ArrayD::from_shape_vec(IxDyn(&shape), values)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
            Ok(arr.into_pyarray(py).into_any())
        }
    }
}

/// The random number generator of a simulation: a ChaCha8 stream (the Rust `rand_chacha` crate).
#[pyclass(name = "Rng", module = "cratermaker.bindings.rng_bindings", subclass)]
pub struct PyRng {
    pub inner: SimRng,
}

#[pymethods]
impl PyRng {
    #[new]
    #[pyo3(signature = (seed=None, stream=0))]
    fn new(seed: Option<u64>, stream: u64) -> Self {
        Self {
            inner: rng::new_rng(seed, stream),
        }
    }

    /// The state of the generator: a dict with the keys `generator` ("ChaCha8"), `seed` (the 256-bit key as 64 hex
    /// digits), `stream` and `word_pos` (the position in the stream, in 32-bit words).
    #[getter]
    fn get_state<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let s = rng::get_state(&self.inner);
        let d = PyDict::new(py);
        d.set_item("generator", GENERATOR_NAME)?;
        d.set_item("seed", s.seed_hex())?;
        d.set_item("stream", s.stream)?;
        d.set_item("word_pos", s.word_pos)?;
        Ok(d)
    }

    #[setter]
    fn set_state(&mut self, state: &Bound<'_, PyAny>) -> PyResult<()> {
        let d = state
            .cast::<PyDict>()
            .map_err(|_| PyTypeError::new_err("rng_state must be a dict"))?;
        let get = |k: &str| -> PyResult<Bound<'_, PyAny>> {
            d.get_item(k)?
                .ok_or_else(|| PyValueError::new_err(format!("rng_state has no '{k}' entry")))
        };
        let generator: String = get("generator")?.extract()?;
        let hex: String = get("seed")?.extract()?;
        let stream: u64 = get("stream")?.extract()?;
        let word_pos: u128 = get("word_pos")?.extract()?;
        let state = RngState::from_parts(&generator, &hex, stream, word_pos).map_err(to_py_err)?;
        self.inner = rng::from_state(&state);
        Ok(())
    }

    /// Uniform deviates in `[0, 1)`.
    #[pyo3(signature = (size=None))]
    fn random<'py>(&mut self, py: Python<'py>, size: Option<Size>) -> PyResult<Bound<'py, PyAny>> {
        let r = &mut self.inner;
        draw_into(py, size, || Ok(rng::random(r)))
    }

    /// Standard normal deviates.
    #[pyo3(signature = (size=None))]
    fn standard_normal<'py>(
        &mut self,
        py: Python<'py>,
        size: Option<Size>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let r = &mut self.inner;
        draw_into(py, size, || Ok(rng::standard_normal(r)))
    }

    /// Uniform integers in `[low, high)`, or in `[0, low)` if `high` is None. The values must fit in `int64`.
    #[pyo3(signature = (low, high=None, size=None))]
    fn integers<'py>(
        &mut self,
        py: Python<'py>,
        low: i128,
        high: Option<i128>,
        size: Option<Size>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let (low, high) = match high {
            Some(h) => (low, h),
            None => (0, low),
        };
        let r = &mut self.inner;
        match size {
            None => {
                let val = rng::integer(r, low, high).map_err(to_py_err)?;
                Ok(val.into_pyobject(py)?.into_any().into_bound())
            }
            Some(size) => {
                let shape = size.shape()?;
                let n: usize = shape.iter().product();
                let values = py
                    .detach(|| rng::integers(r, low, high, n))
                    .map_err(to_py_err)?;
                let arr = ArrayD::from_shape_vec(IxDyn(&shape), values)
                    .map_err(|e| PyValueError::new_err(e.to_string()))?;
                Ok(arr.into_pyarray(py).into_any())
            }
        }
    }

    /// Poisson deviates with mean `lam`.
    #[pyo3(signature = (lam=1.0, size=None))]
    fn poisson<'py>(
        &mut self,
        py: Python<'py>,
        lam: f64,
        size: Option<Size>,
    ) -> PyResult<Bound<'py, PyAny>> {
        let r = &mut self.inner;
        match size {
            None => {
                let val = rng::poisson(r, lam).map(|k| k as i64).map_err(to_py_err)?;
                Ok(val.into_pyobject(py)?.into_any().into_bound())
            }
            Some(size) => {
                let shape = size.shape()?;
                let n: usize = shape.iter().product();
                let values = py
                    .detach(|| {
                        rng::poissons(r, lam, n)
                            .map(|v| v.into_iter().map(|k| k as i64).collect::<Vec<i64>>())
                    })
                    .map_err(to_py_err)?;
                let arr = ArrayD::from_shape_vec(IxDyn(&shape), values)
                    .map_err(|e| PyValueError::new_err(e.to_string()))?;
                Ok(arr.into_pyarray(py).into_any())
            }
        }
    }

    /// Indices in `[0, n)`, with or without replacement, uniform or with probabilities `p` (normalized to sum to 1) if given.
    #[pyo3(signature = (n, size=None, p=None, replace=true))]
    fn choice_indices<'py>(
        &mut self,
        py: Python<'py>,
        n: usize,
        size: Option<Size>,
        p: Option<PyReadonlyArray1<'py, f64>>,
        replace: bool,
    ) -> PyResult<Bound<'py, PyAny>> {
        let weights = p.as_ref().map(|arr| arr.as_slice()).transpose()?;
        let r = &mut self.inner;
        match size {
            None => {
                let v = rng::choice_indices_with_replace(r, n, 1, replace, weights)
                    .map_err(to_py_err)?;
                Ok(v[0].into_pyobject(py)?.into_any().into_bound())
            }
            Some(size) => {
                let shape = size.shape()?;
                let count: usize = shape.iter().product();
                let values = py
                    .detach(|| rng::choice_indices_with_replace(r, n, count, replace, weights))
                    .map_err(to_py_err)?;
                let arr = ArrayD::from_shape_vec(IxDyn(&shape), values)
                    .map_err(|e| PyValueError::new_err(e.to_string()))?;
                Ok(arr.into_pyarray(py).into_any())
            }
        }
    }

    fn __repr__(&self) -> String {
        let s = rng::get_state(&self.inner);
        format!(
            "Rng({GENERATOR_NAME}, stream={}, word_pos={})",
            s.stream, s.word_pos
        )
    }
}

/// The 64-bit id of a crater from its identifying fields, in the order of `CRATER_ID_FIELDS` (None for a field that is not set).
#[pyfunction]
pub fn crater_id(values: Vec<Option<f64>>) -> u64 {
    crater_id_rs(&values)
}

/// The ids of many craters from a `(n, len(CRATER_ID_FIELDS))` array of their identifying fields (`NaN` for a field that is not set).
#[pyfunction]
pub fn crater_ids<'py>(
    py: Python<'py>,
    values: PyReadonlyArray2<'py, f64>,
) -> PyResult<Bound<'py, numpy::PyArray1<u64>>> {
    let view = values.as_array();
    let ids = py.detach(|| crater_ids_batch(view)).map_err(to_py_err)?;
    Ok(ids.into_pyarray(py))
}

/// The names of the fields that `crater_id` takes, in order.
#[pyfunction]
pub fn crater_id_fields() -> Vec<&'static str> {
    cratermaker_core::crater::CRATER_ID_FIELDS.to_vec()
}
