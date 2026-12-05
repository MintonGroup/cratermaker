//! Python bindings for the simulation random number generator (`cratermaker_components::rng`) and the crater id hash.

use cratermaker_components::crater::crater_id as crater_id_rs;
use cratermaker_components::rng::{self, GENERATOR_NAME, RngState, SimRng};
use numpy::ndarray::{ArrayD, IxDyn};
use numpy::{IntoPyArray, PyReadonlyArray1};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::BoundObject;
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
            .map(|d| usize::try_from(d).map_err(|_| PyValueError::new_err(format!("size must not be negative, got {d}"))))
            .collect()
    }
}

/// One value (a Python scalar) when `size` is None, otherwise an array of the given shape, filled in C order by `draw`.
fn draw_into<'py, T, F>(py: Python<'py>, size: Option<Size>, mut draw: F) -> PyResult<Bound<'py, PyAny>>
where
    T: numpy::Element + IntoPyObject<'py>,
    F: FnMut() -> PyResult<T>,
{
    match size {
        None => Ok(draw()?.into_pyobject(py).map_err(Into::into)?.into_any().into_bound()),
        Some(size) => {
            let shape = size.shape()?;
            let n: usize = shape.iter().product();
            let values = (0..n).map(|_| draw()).collect::<PyResult<Vec<T>>>()?;
            let arr = ArrayD::from_shape_vec(IxDyn(&shape), values).map_err(|e| PyValueError::new_err(e.to_string()))?;
            Ok(arr.into_pyarray(py).into_any())
        }
    }
}

fn value_err(e: String) -> PyErr {
    PyValueError::new_err(e)
}

/// The random number generator of a simulation: a ChaCha8 stream (the Rust `rand_chacha` crate).
///
/// Parameters
/// ----------
/// seed : int, optional
///     A seed in [0, 2**64). If None, the generator is seeded from operating-system entropy.
/// stream : int, optional
///     The stream number, in [0, 2**64). Generators with the same seed and different streams are independent.
///
/// Its `state` (a dict of plain values, saved in the simulation configuration) restores it exactly.
#[pyclass(name = "Rng", module = "cratermaker.bindings.rng_bindings", subclass)]
pub struct PyRng {
    pub inner: SimRng,
}

#[pymethods]
impl PyRng {
    #[new]
    #[pyo3(signature = (seed=None, stream=0))]
    fn new(seed: Option<u64>, stream: u64) -> Self {
        Self { inner: rng::new_rng(seed, stream) }
    }

    /// The state of the generator: a dict with the keys `generator` ("ChaCha8"), `seed` (the 256-bit key as 64 hex
    /// digits), `stream` and `word_pos` (the position in the stream, in 32-bit words).
    #[getter]
    fn get_state<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyDict>> {
        let s = rng::get_state(&self.inner);
        let d = PyDict::new(py);
        d.set_item("generator", GENERATOR_NAME)?;
        d.set_item("seed", s.seed.iter().map(|b| format!("{b:02x}")).collect::<String>())?;
        d.set_item("stream", s.stream)?;
        d.set_item("word_pos", s.word_pos)?;
        Ok(d)
    }

    #[setter]
    fn set_state(&mut self, state: &Bound<'_, PyAny>) -> PyResult<()> {
        let d = state.cast::<PyDict>().map_err(|_| PyTypeError::new_err("rng_state must be a dict"))?;
        let get = |k: &str| -> PyResult<Bound<'_, PyAny>> {
            d.get_item(k)?.ok_or_else(|| PyValueError::new_err(format!("rng_state has no '{k}' entry")))
        };
        let generator: String = get("generator")?.extract()?;
        if generator != GENERATOR_NAME {
            return Err(PyValueError::new_err(format!(
                "rng_state is for the generator '{generator}', not '{GENERATOR_NAME}'"
            )));
        }
        let hex: String = get("seed")?.extract()?;
        if hex.len() != 64 {
            return Err(PyValueError::new_err("rng_state 'seed' must be 64 hex digits"));
        }
        let mut seed = [0u8; 32];
        for (i, b) in seed.iter_mut().enumerate() {
            *b = u8::from_str_radix(&hex[2 * i..2 * i + 2], 16)
                .map_err(|_| PyValueError::new_err("rng_state 'seed' must be 64 hex digits"))?;
        }
        let state = RngState { seed, stream: get("stream")?.extract()?, word_pos: get("word_pos")?.extract()? };
        self.inner = rng::from_state(&state);
        Ok(())
    }

    /// Uniform deviates in [0, 1).
    #[pyo3(signature = (size=None))]
    fn random<'py>(&mut self, py: Python<'py>, size: Option<Size>) -> PyResult<Bound<'py, PyAny>> {
        draw_into(py, size, || Ok(rng::random(&mut self.inner)))
    }

    /// Standard normal deviates.
    #[pyo3(signature = (size=None))]
    fn standard_normal<'py>(&mut self, py: Python<'py>, size: Option<Size>) -> PyResult<Bound<'py, PyAny>> {
        draw_into(py, size, || Ok(rng::standard_normal(&mut self.inner)))
    }

    /// Uniform integers in [low, high), or in [0, low) if `high` is None. The values must fit in int64.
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
        draw_into(py, size, || rng::integer(&mut self.inner, low, high).map_err(value_err))
    }

    /// Poisson deviates with mean `lam`.
    #[pyo3(signature = (lam=1.0, size=None))]
    fn poisson<'py>(&mut self, py: Python<'py>, lam: f64, size: Option<Size>) -> PyResult<Bound<'py, PyAny>> {
        draw_into(py, size, || rng::poisson(&mut self.inner, lam).map(|k| k as i64).map_err(value_err))
    }

    /// Indices in [0, n), uniform, or with the probabilities `p` (normalized to sum to 1) if given.
    #[pyo3(signature = (n, size=None, p=None))]
    fn choice_indices<'py>(
        &mut self,
        py: Python<'py>,
        n: usize,
        size: Option<Size>,
        p: Option<PyReadonlyArray1<'py, f64>>,
    ) -> PyResult<Bound<'py, PyAny>> {
        if n == 0 {
            return Err(PyValueError::new_err("cannot choose from an empty population"));
        }
        match p {
            None => draw_into(py, size, || rng::integer(&mut self.inner, 0, n as i128).map_err(value_err)),
            Some(p) => {
                let p = p.as_slice()?;
                if p.len() != n {
                    return Err(PyValueError::new_err(format!("p has {} entries but the population has {n}", p.len())));
                }
                let cdf = rng::weights_to_cdf(p).map_err(value_err)?;
                draw_into(py, size, || Ok(rng::weighted_index(&mut self.inner, &cdf) as i64))
            }
        }
    }

    fn __repr__(&self) -> String {
        let s = rng::get_state(&self.inner);
        format!("Rng({GENERATOR_NAME}, stream={}, word_pos={})", s.stream, s.word_pos)
    }
}

/// The 64-bit id of a crater from its identifying fields, in the order of `CRATER_ID_FIELDS` (None for a field that is not set).
#[pyfunction]
pub fn crater_id(values: Vec<Option<f64>>) -> u64 {
    crater_id_rs(&values)
}

/// The ids of many craters from a (n, len(CRATER_ID_FIELDS)) array of their identifying fields (NaN for a field that is not set).
#[pyfunction]
pub fn crater_ids<'py>(py: Python<'py>, values: numpy::PyReadonlyArray2<'py, f64>) -> PyResult<Bound<'py, numpy::PyArray1<u64>>> {
    let values = values.as_array();
    let n_fields = cratermaker_components::crater::CRATER_ID_FIELDS.len();
    if values.ncols() != n_fields {
        return Err(PyValueError::new_err(format!("crater_ids needs {n_fields} columns, not {}", values.ncols())));
    }
    let ids: Vec<u64> = values
        .rows()
        .into_iter()
        .map(|row| {
            let fields: Vec<Option<f64>> = row.iter().map(|&v| if v.is_nan() { None } else { Some(v) }).collect();
            crater_id_rs(&fields)
        })
        .collect();
    Ok(ids.into_pyarray(py))
}

/// The names of the fields that `crater_id` takes, in order.
#[pyfunction]
pub fn crater_id_fields() -> Vec<&'static str> {
    cratermaker_components::crater::CRATER_ID_FIELDS.to_vec()
}
