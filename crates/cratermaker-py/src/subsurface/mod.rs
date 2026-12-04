//! PyO3 bindings for Cratermaker's Rust subsurface composition stack.

use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_components::subsurface::composition::{
    CompositionStack, MaterialSpec, TransportMode,
};
use numpy::{PyArray1, PyArray2, PyReadonlyArray1};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};

#[pyclass(name = "CompositionStack")]
pub struct PyCompositionStack {
    pub inner: CompositionStack,
}

#[pymethods]
impl PyCompositionStack {
    #[new]
    pub fn new(n_face: usize) -> Self {
        Self {
            inner: CompositionStack::new(n_face),
        }
    }

    #[getter]
    pub fn n_face(&self) -> usize {
        self.inner.n_face
    }

    #[getter]
    pub fn n_materials(&self) -> usize {
        self.inner.n_materials()
    }

    #[getter]
    pub fn materials<'py>(&self, py: Python<'py>) -> PyResult<Bound<'py, PyList>> {
        let list = PyList::empty(py);
        for m in &self.inner.materials {
            let d = PyDict::new(py);
            d.set_item("name", &m.name)?;
            d.set_item("bulk_density", m.bulk_density)?;
            d.set_item("conductivity", m.conductivity)?;
            d.set_item("albedo", m.albedo)?;
            d.set_item("flow", m.flow)?;
            d.set_item("track_age", m.track_age)?;
            list.append(d)?;
        }
        Ok(list)
    }

    #[getter]
    pub fn material_names(&self) -> Vec<String> {
        self.inner.materials.iter().map(|m| m.name.clone()).collect()
    }

    #[pyo3(signature = (name, bulk_density=2800.0, conductivity=2.5, albedo=0.15, flow=false, track_age=false))]
    pub fn add_material(
        &mut self,
        name: String,
        bulk_density: f64,
        conductivity: f64,
        albedo: f64,
        flow: bool,
        track_age: bool,
    ) -> PyResult<usize> {
        let spec = MaterialSpec {
            name,
            bulk_density,
            conductivity,
            albedo,
            flow,
            track_age,
        };
        self.inner.add_material(spec).map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (material, fragmented=0.0))]
    pub fn set_basement(&mut self, material: &str, fragmented: f64) -> PyResult<()> {
        self.inner
            .set_basement_uniform(material, fragmented)
            .map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (basement_ids, fragmented=0.0))]
    pub fn set_basement_per_face(
        &mut self,
        basement_ids: PyReadonlyArray1<'_, i64>,
        fragmented: f64,
    ) -> PyResult<()> {
        let ids: Vec<usize> = basement_ids
            .as_slice()?
            .iter()
            .map(|&v| {
                if v < 0 {
                    Err(PyValueError::new_err("basement_ids must be non-negative"))
                } else {
                    Ok(v as usize)
                }
            })
            .collect::<PyResult<_>>()?;
        self.inner
            .set_basement_per_face(&ids, fragmented)
            .map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (material, thicknesses, fragmented=0.0))]
    pub fn add_initial_layer(
        &mut self,
        material: &str,
        thicknesses: PyReadonlyArray1<'_, f64>,
        fragmented: f64,
    ) -> PyResult<()> {
        self.inner
            .add_initial_layer(material, thicknesses.as_slice()?, fragmented)
            .map_err(PyValueError::new_err)
    }

    pub fn set_transport_mode(&mut self, mode: &str) -> PyResult<()> {
        self.inner.transport_mode = match mode.to_lowercase().as_str() {
            "inverted_stratigraphy" | "maxwell_z" | "inverted" => {
                TransportMode::InvertedStratigraphy
            }
            "well_mixed" | "mixed" => TransportMode::WellMixed,
            other => {
                return Err(PyValueError::new_err(format!(
                    "Unknown transport mode {other:?}; expected 'maxwell_z'/'inverted_stratigraphy' or 'well_mixed'"
                )));
            }
        };
        Ok(())
    }

    #[pyo3(signature = (merge_tolerance=None, min_layer_thickness=None, max_layers_per_face=None))]
    pub fn set_compression(
        &mut self,
        merge_tolerance: Option<f64>,
        min_layer_thickness: Option<f64>,
        max_layers_per_face: Option<usize>,
    ) {
        if let Some(v) = merge_tolerance {
            self.inner.merge_tolerance = v;
        }
        if let Some(v) = min_layer_thickness {
            self.inner.min_layer_thickness = v;
        }
        if let Some(v) = max_layers_per_face {
            self.inner.max_layers_per_face = v;
        }
    }

    #[pyo3(signature = (material, depth=0.0, face_indices=None))]
    pub fn surface_fraction<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let arr = self
            .inner
            .surface_fraction(material, depth, fi)
            .map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    #[pyo3(signature = (depth=0.0, face_indices=None))]
    pub fn surface_albedo<'py>(
        &self,
        py: Python<'py>,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let arr = self
            .inner
            .surface_albedo(depth, fi)
            .map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    #[pyo3(signature = (threshold=0.5, face_indices=None))]
    pub fn regolith_thickness<'py>(
        &self,
        py: Python<'py>,
        threshold: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let arr = self.inner.regolith_thickness(threshold, fi);
        Ok(PyArray1::from_owned_array(py, arr))
    }

    #[pyo3(signature = (face_indices=None))]
    pub fn fragmented_thickness<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let arr = self.inner.fragmented_thickness(fi);
        Ok(PyArray1::from_owned_array(py, arr))
    }

    #[pyo3(signature = (material, face_indices=None))]
    pub fn material_thickness<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let arr = self
            .inner
            .material_thickness(material, fi)
            .map_err(PyValueError::new_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    #[pyo3(signature = (depth=0.0, face_indices=None))]
    pub fn surface_fragmented_fraction<'py>(
        &self,
        py: Python<'py>,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let arr = self.inner.surface_fragmented_fraction(depth, fi);
        Ok(PyArray1::from_owned_array(py, arr))
    }

    pub fn sample_core<'py>(
        &self,
        py: Python<'py>,
        face_index: usize,
        max_depth: f64,
    ) -> PyResult<(
        Bound<'py, PyArray1<f64>>,
        Bound<'py, PyArray2<f64>>,
        Bound<'py, PyArray1<f64>>,
    )> {
        let core = self
            .inner
            .sample_core(face_index, max_depth)
            .map_err(PyValueError::new_err)?;
        let n_layers = core.len();
        let nm = self.inner.n_materials();
        let mut thicks = Vec::with_capacity(n_layers);
        let mut fracs = numpy::ndarray::Array2::<f64>::zeros((n_layers, nm));
        let mut frags = Vec::with_capacity(n_layers);
        for (i, (t, fvec, frag)) in core.into_iter().enumerate() {
            thicks.push(t);
            frags.push(frag);
            for (m, v) in fvec.into_iter().enumerate() {
                fracs[[i, m]] = v;
            }
        }
        Ok((
            PyArray1::from_vec(py, thicks),
            PyArray2::from_owned_array(py, fracs),
            PyArray1::from_vec(py, frags),
        ))
    }

    pub fn layer_counts<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u64>> {
        PyArray1::from_owned_array(py, self.inner.layer_counts())
    }

    pub fn memory_bytes(&self) -> usize {
        self.inner.memory_bytes()
    }

    pub fn apply_vertical_mixing(&mut self, mixing_depths: PyReadonlyArray1<'_, f64>) -> PyResult<()> {
        self.inner
            .apply_vertical_mixing(mixing_depths.as_slice()?)
            .map_err(PyValueError::new_err)
    }

    pub fn set_secondary_mixing_factor(&mut self, factor: f64) -> PyResult<()> {
        if !factor.is_finite() || factor < 0.0 {
            return Err(PyValueError::new_err(
                "secondary_mixing_factor must be finite and non-negative",
            ));
        }
        self.inner.secondary_mixing_factor = factor;
        Ok(())
    }

    #[getter]
    pub fn secondary_mixing_factor(&self) -> f64 {
        self.inner.secondary_mixing_factor
    }

    #[pyo3(signature = (max_frac=None, d_min=None, h_ratio=None, kp1=None))]
    pub fn set_secondary_mixing_params(
        &mut self,
        max_frac: Option<f64>,
        d_min: Option<f64>,
        h_ratio: Option<f64>,
        kp1: Option<f64>,
    ) -> PyResult<()> {
        let mut p = self.inner.secondary_mixing_params;
        if let Some(v) = max_frac {
            p.max_frac = v;
        }
        if let Some(v) = d_min {
            p.d_min = v;
        }
        if let Some(v) = h_ratio {
            p.h_ratio = v;
        }
        if let Some(v) = kp1 {
            p.kp1 = v;
        }
        p.validate().map_err(PyValueError::new_err)?;
        self.inner.secondary_mixing_params = p;
        Ok(())
    }

    #[pyo3(signature = (ejecta=None, breccia=None))]
    pub fn set_deposit_materials(
        &mut self,
        ejecta: Option<&str>,
        breccia: Option<&str>,
    ) -> PyResult<()> {
        self.inner
            .set_deposit_materials(ejecta, breccia)
            .map_err(PyValueError::new_err)
    }

    #[getter]
    pub fn ejecta_material(&self) -> Option<String> {
        self.inner
            .ejecta_material_id
            .and_then(|id| self.inner.materials.get(id))
            .map(|m| m.name.clone())
    }

    #[getter]
    pub fn breccia_material(&self) -> Option<String> {
        self.inner
            .breccia_material_id
            .and_then(|id| self.inner.materials.get(id))
            .map(|m| m.name.clone())
    }

    #[getter]
    pub fn has_glass_production(&self) -> bool {
        !self.inner.glass_productions.is_empty()
    }

    pub fn apply_poisson_mixing(
        &mut self,
        face_indices: PyReadonlyArray1<'_, i64>,
        depths: PyReadonlyArray1<'_, f64>,
        probs: PyReadonlyArray1<'_, f64>,
        seed: u64,
    ) -> PyResult<usize> {
        self.inner
            .apply_poisson_mixing(
                face_indices.as_slice()?,
                depths.as_slice()?,
                probs.as_slice()?,
                seed,
            )
            .map_err(PyValueError::new_err)
    }

    pub fn apply_poisson_mixing_binned(
        &mut self,
        bin_indices: Vec<PyReadonlyArray1<'_, i64>>,
        bin_depths: Vec<PyReadonlyArray1<'_, f64>>,
        bin_probs: Vec<PyReadonlyArray1<'_, f64>>,
        seed: u64,
    ) -> PyResult<usize> {
        let fi_slices: Vec<&[i64]> = bin_indices
            .iter()
            .map(|a| a.as_slice())
            .collect::<Result<_, _>>()?;
        let d_slices: Vec<&[f64]> = bin_depths
            .iter()
            .map(|a| a.as_slice())
            .collect::<Result<_, _>>()?;
        let p_slices: Vec<&[f64]> = bin_probs
            .iter()
            .map(|a| a.as_slice())
            .collect::<Result<_, _>>()?;
        self.inner
            .apply_poisson_mixing_binned(&fi_slices, &d_slices, &p_slices, seed)
            .map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (face_area, face_elevation, datum, face_indices=None))]
    pub fn material_volumes_above_datum<'py>(
        &self,
        py: Python<'py>,
        face_area: PyReadonlyArray1<'py, f64>,
        face_elevation: PyReadonlyArray1<'py, f64>,
        datum: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let idx_vec: Option<Vec<usize>> = match face_indices {
            Some(arr) => Some(
                arr.as_slice()?
                    .iter()
                    .map(|&i| {
                        usize::try_from(i)
                            .map_err(|_| PyValueError::new_err(format!("negative face index {i}")))
                    })
                    .collect::<PyResult<Vec<usize>>>()?,
            ),
            None => None,
        };
        let fa = face_area.as_array();
        let fe = face_elevation.as_array();
        let vols = py.detach(|| {
            self.inner
                .material_volumes_above_datum(fa, fe, datum, idx_vec.as_deref())
        });
        Ok(PyArray1::from_vec(py, vols))
    }

    #[pyo3(signature = (face_area, face_indices=None))]
    pub fn explicit_material_volumes<'py>(
        &self,
        py: Python<'py>,
        face_area: PyReadonlyArray1<'py, f64>,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let idx_vec: Option<Vec<usize>> = match face_indices {
            Some(arr) => Some(
                arr.as_slice()?
                    .iter()
                    .map(|&i| {
                        usize::try_from(i)
                            .map_err(|_| PyValueError::new_err(format!("negative face index {i}")))
                    })
                    .collect::<PyResult<Vec<usize>>>()?,
            ),
            None => None,
        };
        let fa = face_area.as_array();
        let vols = py.detach(|| {
            self.inner
                .explicit_material_volumes(fa, idx_vec.as_deref())
        });
        Ok(PyArray1::from_vec(py, vols))
    }

    pub fn set_age_bins(&mut self, time_start: f64, time_end: f64, bin_width: f64) -> PyResult<()> {
        self.inner
            .set_age_bins(time_start, time_end, bin_width)
            .map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (material, glass_fraction=0.05, onset_radius_ratio=10.0, shock_radius_ratio=1.5, melt_energy=3.4e6, source_material=None, min_crater_distance=None, max_crater_distance=None, crater_name=None, emplace_interior_melt=false))]
    #[allow(clippy::too_many_arguments)]
    pub fn set_glass_production(
        &mut self,
        material: &str,
        glass_fraction: f64,
        onset_radius_ratio: f64,
        shock_radius_ratio: f64,
        melt_energy: f64,
        source_material: Option<&str>,
        min_crater_distance: Option<f64>,
        max_crater_distance: Option<f64>,
        crater_name: Option<&str>,
        emplace_interior_melt: bool,
    ) -> PyResult<()> {
        self.inner
            .set_glass_production(
                material,
                glass_fraction,
                onset_radius_ratio,
                shock_radius_ratio,
                melt_energy,
                source_material,
                min_crater_distance,
                max_crater_distance,
                crater_name,
                emplace_interior_melt,
            )
            .map_err(PyValueError::new_err)
    }

    #[pyo3(signature = (material, depth=0.10, face_indices=None))]
    pub fn age_distribution<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
        let fi = match &face_indices {
            Some(a) => Some(a.as_slice()?),
            None => None,
        };
        let (centers, hist) = self
            .inner
            .age_distribution(material, depth, fi)
            .map_err(PyValueError::new_err)?;
        Ok((PyArray1::from_vec(py, centers), PyArray1::from_vec(py, hist)))
    }

    pub fn to_ragged(&self) -> PyResult<PyRaggedFaceData> {
        let rdata = self
            .inner
            .to_ragged_face_data()
            .map_err(PyValueError::new_err)?;
        Ok(PyRaggedFaceData { inner: rdata })
    }

    #[staticmethod]
    pub fn from_ragged(rdata: &PyRaggedFaceData) -> PyResult<Self> {
        let stack = CompositionStack::from_ragged_face_data(&rdata.inner)
            .map_err(PyValueError::new_err)?;
        Ok(Self { inner: stack })
    }
}
