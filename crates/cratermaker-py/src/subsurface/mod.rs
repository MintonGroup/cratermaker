//! PyO3 bindings for Cratermaker's Rust subsurface composition stack.

use crate::convert::{extract_opt_usize_indices, extract_usize_indices, to_py_err};
use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_core::subsurface::composition::{
    CompositionStack, MaterialSpec, PoissonMixingPlan, SecondaryMixingParams, TransportMode,
};
use cratermaker_core::subsurface::{
    DEFAULT_AGE_PDF_POINTS, DEFAULT_AGE_SAMPLE_DEPTH_M, DEFAULT_AGE_SIGMA_MA,
    DEFAULT_GLASS_FRACTION, DEFAULT_GLASS_ONSET_RADIUS_RATIO, DEFAULT_MATERIAL_ALBEDO,
    DEFAULT_MATERIAL_CONDUCTIVITY, DEFAULT_MATERIAL_DENSITY, DEFAULT_MELT_ENERGY_J_KG,
    DEFAULT_REGOLITH_THRESHOLD, DEFAULT_SHOCK_RADIUS_RATIO,
};
use numpy::{PyArray1, PyArray2, PyReadonlyArray1};
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyList};
use std::collections::HashMap;

/// Compute Abramov et al. (2012) / Huang et al. (2018) impact melt volume fraction `V_melt / V_tc`.
#[pyfunction]
pub fn abramov_melt_fraction(
    projectile_diameter: f64,
    gravity: f64,
    impact_velocity: f64,
    melt_energy: f64,
) -> f64 {
    cratermaker_core::subsurface::abramov_melt_fraction(
        projectile_diameter,
        gravity,
        impact_velocity,
        melt_energy,
    )
}

/// Cached quadrature plan for subpixel primary + Minton/Costello secondary Poisson overturning.
#[pyclass(
    name = "PoissonMixingPlan",
    module = "cratermaker.bindings.subsurface_bindings"
)]
pub struct PyPoissonMixingPlan {
    pub inner: PoissonMixingPlan,
}

#[pymethods]
impl PyPoissonMixingPlan {
    /// Build a cached quadrature plan for primary and secondary Poisson regolith overturning.
    #[new]
    #[pyo3(signature = (
        bin_face_indices, bin_max_sizes, smallest_length, target_radius, excavation_ratio,
        include_secondaries, secondary_mixing_factor, sec_max_frac, sec_d_min, sec_h_ratio, sec_kp1,
        fe=None, degradation_params=None, radial_d_min=None, radial_r_max=None, custom_secondary_kd=None
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn new<'py>(
        py: Python<'py>,
        bin_face_indices: Vec<PyReadonlyArray1<'py, i64>>,
        bin_max_sizes: Vec<f64>,
        smallest_length: f64,
        target_radius: f64,
        excavation_ratio: f64,
        include_secondaries: bool,
        secondary_mixing_factor: f64,
        sec_max_frac: f64,
        sec_d_min: f64,
        sec_h_ratio: f64,
        sec_kp1: f64,
        fe: Option<f64>,
        degradation_params: Option<HashMap<String, f64>>,
        radial_d_min: Option<PyReadonlyArray1<'py, f64>>,
        radial_r_max: Option<PyReadonlyArray1<'py, f64>>,
        custom_secondary_kd: Option<Vec<Option<Vec<f64>>>>,
    ) -> PyResult<Self> {
        let fi_owned: Vec<Vec<usize>> = bin_face_indices
            .iter()
            .map(extract_usize_indices)
            .collect::<PyResult<_>>()?;
        let sec_params = SecondaryMixingParams {
            max_frac: sec_max_frac,
            d_min: sec_d_min,
            h_ratio: sec_h_ratio,
            kp1: sec_kp1,
        };
        let deg = crate::morphology::form_crater_bindings::parse_degradation_params(
            fe,
            degradation_params.as_ref(),
        )?;
        let rad_owned = match (radial_d_min, radial_r_max) {
            (Some(d), Some(r)) => Some((d.as_array().to_vec(), r.as_array().to_vec())),
            _ => None,
        };
        let inner = py.detach(|| {
            let rad_ref = rad_owned
                .as_ref()
                .map(|(d, r)| (d.as_slice(), r.as_slice()));
            PoissonMixingPlan::build(
                fi_owned,
                &bin_max_sizes,
                smallest_length,
                target_radius,
                excavation_ratio,
                include_secondaries,
                secondary_mixing_factor,
                &sec_params,
                &deg,
                rad_ref,
                custom_secondary_kd.as_deref(),
            )
        });
        Ok(Self { inner })
    }

    /// Return secondary crater diameter bin midpoints (m) per face-area bin, or `None` when inactive.
    #[staticmethod]
    #[allow(clippy::too_many_arguments)]
    pub fn secondary_midpoints<'py>(
        py: Python<'py>,
        bin_face_counts: Vec<usize>,
        bin_max_sizes: Vec<f64>,
        smallest_length: f64,
        excavation_ratio: f64,
        include_secondaries: bool,
        sec_max_frac: f64,
        sec_d_min: f64,
        sec_h_ratio: f64,
        sec_kp1: f64,
        has_radial_profile: bool,
    ) -> Vec<Option<Bound<'py, PyArray1<f64>>>> {
        let sec_params = SecondaryMixingParams {
            max_frac: sec_max_frac,
            d_min: sec_d_min,
            h_ratio: sec_h_ratio,
            kp1: sec_kp1,
        };
        PoissonMixingPlan::secondary_midpoints(
            &bin_face_counts,
            &bin_max_sizes,
            smallest_length,
            excavation_ratio,
            include_secondaries,
            &sec_params,
            has_radial_profile,
        )
        .into_iter()
        .map(|opt| opt.map(|arr| PyArray1::from_owned_array(py, arr)))
        .collect()
    }

    /// Number of mesh face-area bins in this plan.
    #[getter]
    pub fn num_bins(&self) -> usize {
        self.inner.bins.len()
    }

    /// Subpixel crater diameter bin edges (m) shared across face bins.
    #[getter]
    pub fn crater_edges<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<f64>> {
        PyArray1::from_owned_array(py, self.inner.crater_edges.clone())
    }

    /// Return `true` if any face bin has positive overturning probability for `n_formed`.
    pub fn has_active_overturn(&self, n_formed: PyReadonlyArray1<'_, f64>) -> PyResult<bool> {
        Ok(self.inner.has_active_overturn(n_formed.as_slice()?))
    }
}

type SampledCore<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray2<f64>>,
    Bound<'py, PyArray1<f64>>,
);
type AgeDistribution<'py> = (Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>);
type AgeDistributionPdf<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
);

/// Per-face depositional composition layer stack backed by [`CompositionStack`].
#[pyclass(
    name = "CompositionStack",
    module = "cratermaker.bindings.subsurface_bindings"
)]
pub struct PyCompositionStack {
    pub inner: CompositionStack,
}

#[pymethods]
impl PyCompositionStack {
    /// Create an empty composition stack with `n_face` columns.
    #[new]
    pub fn new(n_face: usize) -> Self {
        Self {
            inner: CompositionStack::new(n_face),
        }
    }

    /// Number of mesh faces tracked by this stack.
    #[getter]
    pub fn n_face(&self) -> usize {
        self.inner.n_face
    }

    /// Number of registered materials.
    #[getter]
    pub fn n_materials(&self) -> usize {
        self.inner.n_materials()
    }

    /// Registered material metadata dictionaries in material-index order.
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

    /// Names of all registered materials in index order.
    #[getter]
    pub fn material_names(&self) -> Vec<String> {
        self.inner
            .materials
            .iter()
            .map(|m| m.name.clone())
            .collect()
    }

    /// Register a new material in the stack and return its assigned index.
    #[pyo3(signature = (
        name,
        bulk_density=DEFAULT_MATERIAL_DENSITY,
        conductivity=DEFAULT_MATERIAL_CONDUCTIVITY,
        albedo=DEFAULT_MATERIAL_ALBEDO,
        flow=false,
        track_age=false
    ))]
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
        self.inner.add_material(spec).map_err(to_py_err)
    }

    /// Set a uniform basement material across all faces.
    #[pyo3(signature = (material, fragmented=0.0))]
    pub fn set_basement(&mut self, material: &str, fragmented: f64) -> PyResult<()> {
        self.inner
            .set_basement_uniform(material, fragmented)
            .map_err(to_py_err)
    }

    /// Set basement material indices individually per face.
    #[pyo3(signature = (basement_ids, fragmented=0.0))]
    pub fn set_basement_per_face(
        &mut self,
        basement_ids: PyReadonlyArray1<'_, i64>,
        fragmented: f64,
    ) -> PyResult<()> {
        let ids = extract_usize_indices(&basement_ids)?;
        self.inner
            .set_basement_per_face(&ids, fragmented)
            .map_err(to_py_err)
    }

    /// Push an initial layer of `material` with per-face `thicknesses` (m).
    #[pyo3(signature = (material, thicknesses, fragmented=0.0))]
    pub fn add_initial_layer(
        &mut self,
        material: &str,
        thicknesses: PyReadonlyArray1<'_, f64>,
        fragmented: f64,
    ) -> PyResult<()> {
        self.inner
            .add_initial_layer(material, thicknesses.as_slice()?, fragmented)
            .map_err(to_py_err)
    }

    /// Set the crater excavation/ejecta transport mode (`"inverted_stratigraphy"` or `"well_mixed"`).
    pub fn set_transport_mode(&mut self, mode: &str) -> PyResult<()> {
        self.inner.transport_mode = TransportMode::parse(mode).map_err(to_py_err)?;
        Ok(())
    }

    /// Update automatic layer-merging and per-column compression thresholds.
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

    /// Depth-averaged volume fraction of `material` within the top `depth` (m).
    #[pyo3(signature = (material, depth=0.0, face_indices=None))]
    pub fn surface_fraction<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let arr = py
            .detach(|| inner.surface_fraction(material, depth, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    /// Depth-averaged optical albedo within the top `depth` (m).
    #[pyo3(signature = (depth=0.0, face_indices=None))]
    pub fn surface_albedo<'py>(
        &self,
        py: Python<'py>,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let arr = py
            .detach(|| inner.surface_albedo(depth, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    /// Contiguous surficial regolith thickness (m) where fragmentation meets `threshold`.
    #[pyo3(signature = (threshold=DEFAULT_REGOLITH_THRESHOLD, face_indices=None))]
    pub fn regolith_thickness<'py>(
        &self,
        py: Python<'py>,
        threshold: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let arr = py
            .detach(|| inner.regolith_thickness(threshold, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    /// Contiguous surficial regolith thickness (m) on a subset of faces `face_indices`.
    #[pyo3(signature = (threshold, face_indices))]
    pub fn regolith_thickness_subset<'py>(
        &self,
        py: Python<'py>,
        threshold: f64,
        face_indices: PyReadonlyArray1<'py, i64>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_usize_indices(&face_indices)?;
        if let Some(&bad) = fi.iter().find(|&&idx| idx >= self.inner.n_face) {
            return Err(pyo3::exceptions::PyIndexError::new_err(format!(
                "face index {bad} out of bounds for n_face={}",
                self.inner.n_face
            )));
        }
        let inner = &self.inner;
        let out = if fi.len() >= 1024 {
            py.detach(|| inner.regolith_thickness_subset(threshold, &fi))
        } else {
            inner.regolith_thickness_subset(threshold, &fi)
        };
        Ok(PyArray1::from_vec(py, out))
    }

    /// Total fragmented thickness (m) integrated across all explicit layers.
    #[pyo3(signature = (face_indices=None))]
    pub fn fragmented_thickness<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let arr = py
            .detach(|| inner.fragmented_thickness(fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    /// Total explicit thickness (m) of `material` in each column.
    #[pyo3(signature = (material, face_indices=None))]
    pub fn material_thickness<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let arr = py
            .detach(|| inner.material_thickness(material, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    /// Depth-averaged fragmented fraction within the top `depth` (m).
    #[pyo3(signature = (depth=0.0, face_indices=None))]
    pub fn surface_fragmented_fraction<'py>(
        &self,
        py: Python<'py>,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let arr = py
            .detach(|| inner.surface_fragmented_fraction(depth, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok(PyArray1::from_owned_array(py, arr))
    }

    /// Extract `(thicknesses, material_fractions, fragmented_fractions)` for a single face down to `max_depth` (m).
    pub fn sample_core<'py>(
        &self,
        py: Python<'py>,
        face_index: usize,
        max_depth: f64,
    ) -> PyResult<SampledCore<'py>> {
        let (thicks, fracs, frags) = self
            .inner
            .sample_core_arrays(face_index, max_depth)
            .map_err(to_py_err)?;
        Ok((
            PyArray1::from_vec(py, thicks),
            PyArray2::from_owned_array(py, fracs),
            PyArray1::from_vec(py, frags),
        ))
    }

    /// Number of explicit layers currently stored in each face column.
    pub fn layer_counts<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u64>> {
        PyArray1::from_owned_array(py, self.inner.layer_counts())
    }

    /// Estimated heap memory footprint of the composition stack in bytes.
    pub fn memory_bytes(&self) -> usize {
        self.inner.memory_bytes()
    }

    /// Homogenize the top `mixing_depths[f]` (m) of each column in place.
    pub fn apply_vertical_mixing(
        &mut self,
        py: Python<'_>,
        mixing_depths: PyReadonlyArray1<'_, f64>,
    ) -> PyResult<()> {
        let depths = mixing_depths.as_slice()?;
        let inner = &mut self.inner;
        py.detach(|| inner.apply_vertical_mixing(depths))
            .map_err(to_py_err)
    }

    /// Set the secondary-crater ballistic-sedimentation mixing scale factor.
    pub fn set_secondary_mixing_factor(&mut self, factor: f64) -> PyResult<()> {
        self.inner
            .set_secondary_mixing_factor(factor)
            .map_err(to_py_err)
    }

    /// Secondary-crater ballistic-sedimentation mixing scale factor.
    #[getter]
    pub fn secondary_mixing_factor(&self) -> f64 {
        self.inner.secondary_mixing_factor
    }

    /// Update any subset of the secondary Poisson overturning parameters.
    #[pyo3(signature = (max_frac=None, d_min=None, h_ratio=None, kp1=None))]
    pub fn set_secondary_mixing_params(
        &mut self,
        max_frac: Option<f64>,
        d_min: Option<f64>,
        h_ratio: Option<f64>,
        kp1: Option<f64>,
    ) -> PyResult<()> {
        self.inner
            .set_secondary_mixing_params_partial(max_frac, d_min, h_ratio, kp1)
            .map_err(to_py_err)
    }

    /// Override the material names deposited for crater ejecta and/or breccia lenses.
    #[pyo3(signature = (ejecta=None, breccia=None))]
    pub fn set_deposit_materials(
        &mut self,
        ejecta: Option<&str>,
        breccia: Option<&str>,
    ) -> PyResult<()> {
        self.inner
            .set_deposit_materials(ejecta, breccia)
            .map_err(to_py_err)
    }

    /// Name of the explicit ejecta deposit material override, if configured.
    #[getter]
    pub fn ejecta_material(&self) -> Option<String> {
        self.inner
            .ejecta_material_id
            .and_then(|id| self.inner.materials.get(id))
            .map(|m| m.name.clone())
    }

    /// Name of the explicit breccia deposit material override, if configured.
    #[getter]
    pub fn breccia_material(&self) -> Option<String> {
        self.inner
            .breccia_material_id
            .and_then(|id| self.inner.materials.get(id))
            .map(|m| m.name.clone())
    }

    /// Whether at least one impact-glass/melt production rule is active.
    #[getter]
    pub fn has_glass_production(&self) -> bool {
        !self.inner.glass_productions.is_empty()
    }

    /// Remove all configured impact-glass/melt production rules.
    pub fn clear_glass_productions(&mut self) {
        self.inner.clear_glass_productions();
    }

    /// Apply stochastic single-step Poisson overturning across `face_indices` and return the overturned face count.
    pub fn apply_poisson_mixing(
        &mut self,
        py: Python<'_>,
        face_indices: PyReadonlyArray1<'_, i64>,
        depths: PyReadonlyArray1<'_, f64>,
        probs: PyReadonlyArray1<'_, f64>,
        seed: u64,
    ) -> PyResult<usize> {
        let fi = extract_usize_indices(&face_indices)?;
        let dp = depths.as_slice()?;
        let pr = probs.as_slice()?;
        let inner = &mut self.inner;
        py.detach(|| inner.apply_poisson_mixing(&fi, dp, pr, seed))
            .map_err(to_py_err)
    }

    /// Apply binned stochastic Poisson overturning and return the total number of overturn events.
    pub fn apply_poisson_mixing_binned(
        &mut self,
        py: Python<'_>,
        bin_indices: Vec<PyReadonlyArray1<'_, i64>>,
        bin_depths: Vec<PyReadonlyArray1<'_, f64>>,
        bin_probs: Vec<PyReadonlyArray1<'_, f64>>,
        seed: u64,
    ) -> PyResult<usize> {
        let fi_vecs: Vec<Vec<usize>> = bin_indices
            .iter()
            .map(extract_usize_indices)
            .collect::<PyResult<_>>()?;
        let fi_slices: Vec<&[usize]> = fi_vecs.iter().map(|v| v.as_slice()).collect();
        let d_slices: Vec<&[f64]> = bin_depths
            .iter()
            .map(|a| a.as_slice())
            .collect::<Result<_, _>>()?;
        let p_slices: Vec<&[f64]> = bin_probs
            .iter()
            .map(|a| a.as_slice())
            .collect::<Result<_, _>>()?;
        let inner = &mut self.inner;
        py.detach(|| inner.apply_poisson_mixing_binned(&fi_slices, &d_slices, &p_slices, seed))
            .map_err(to_py_err)
    }

    /// Compute total material volumes (`m^3`) above `datum` (m) across the selected faces.
    #[pyo3(signature = (face_area, face_elevation, datum, face_indices=None))]
    pub fn material_volumes_above_datum<'py>(
        &self,
        py: Python<'py>,
        face_area: PyReadonlyArray1<'py, f64>,
        face_elevation: PyReadonlyArray1<'py, f64>,
        datum: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let idx_vec = extract_opt_usize_indices(&face_indices)?;
        let fa = face_area.as_array();
        let fe = face_elevation.as_array();
        let vols = py.detach(|| {
            self.inner
                .material_volumes_above_datum(fa, fe, datum, idx_vec.as_deref())
        });
        Ok(PyArray1::from_vec(py, vols))
    }

    /// Compute total material volumes (`m^3`) stored in explicit layers across the selected faces.
    #[pyo3(signature = (face_area, face_indices=None))]
    pub fn explicit_material_volumes<'py>(
        &self,
        py: Python<'py>,
        face_area: PyReadonlyArray1<'py, f64>,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, PyArray1<f64>>> {
        let idx_vec = extract_opt_usize_indices(&face_indices)?;
        let fa = face_area.as_array();
        let vols = py.detach(|| self.inner.explicit_material_volumes(fa, idx_vec.as_deref()));
        Ok(PyArray1::from_vec(py, vols))
    }

    /// Configure uniform lookback age bins (My) for age-tracked materials.
    pub fn set_age_bins(&mut self, time_start: f64, time_end: f64, bin_width: f64) -> PyResult<()> {
        self.inner
            .set_age_bins(time_start, time_end, bin_width)
            .map_err(to_py_err)
    }

    /// Configure impact glass/melt production parameters for `material`.
    #[pyo3(signature = (
        material,
        glass_fraction=DEFAULT_GLASS_FRACTION,
        onset_radius_ratio=DEFAULT_GLASS_ONSET_RADIUS_RATIO,
        shock_radius_ratio=DEFAULT_SHOCK_RADIUS_RATIO,
        melt_energy=DEFAULT_MELT_ENERGY_J_KG,
        source_material=None,
        min_crater_distance=None,
        max_crater_distance=None,
        crater_name=None,
        emplace_interior_melt=false
    ))]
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
            .map_err(to_py_err)
    }

    /// Configure a named preset impact glass/melt production model (e.g. `"huang2018_glass"`).
    #[pyo3(signature = (
        material,
        model="huang2018_glass",
        glass_fraction=None,
        onset_radius_ratio=None,
        shock_radius_ratio=DEFAULT_SHOCK_RADIUS_RATIO,
        melt_energy=DEFAULT_MELT_ENERGY_J_KG,
        source_material=None,
        min_crater_distance=None,
        max_crater_distance=None,
        crater_name=None
    ))]
    #[allow(clippy::too_many_arguments)]
    pub fn set_glass_production_model(
        &mut self,
        material: &str,
        model: &str,
        glass_fraction: Option<f64>,
        onset_radius_ratio: Option<f64>,
        shock_radius_ratio: f64,
        melt_energy: f64,
        source_material: Option<&str>,
        min_crater_distance: Option<f64>,
        max_crater_distance: Option<f64>,
        crater_name: Option<&str>,
    ) -> PyResult<()> {
        self.inner
            .set_glass_production_model(
                material,
                model,
                glass_fraction,
                onset_radius_ratio,
                shock_radius_ratio,
                melt_energy,
                source_material,
                min_crater_distance,
                max_crater_distance,
                crater_name,
            )
            .map_err(to_py_err)
    }

    /// Return `(bin_centers_ma, histogram)` of age-tracked `material` within the top `depth` (m).
    #[pyo3(signature = (material, depth=DEFAULT_AGE_SAMPLE_DEPTH_M, face_indices=None))]
    pub fn age_distribution<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        depth: f64,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<AgeDistribution<'py>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let (centers, hist) = py
            .detach(|| inner.age_distribution(material, depth, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok((
            PyArray1::from_vec(py, centers),
            PyArray1::from_vec(py, hist),
        ))
    }

    /// Return `(bin_centers_ma, abundances, grid_ages_ma, relative_probability)` smoothed with Gaussian `sigma` (Ma).
    #[pyo3(signature = (
        material,
        depth=DEFAULT_AGE_SAMPLE_DEPTH_M,
        sigma=DEFAULT_AGE_SIGMA_MA,
        n_points=DEFAULT_AGE_PDF_POINTS,
        face_indices=None
    ))]
    pub fn age_distribution_pdf<'py>(
        &self,
        py: Python<'py>,
        material: &str,
        depth: f64,
        sigma: f64,
        n_points: usize,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<AgeDistributionPdf<'py>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let (centers, abundances, ages, rel_prob) = py
            .detach(|| inner.age_distribution_pdf(material, depth, sigma, n_points, fi.as_deref()))
            .map_err(to_py_err)?;
        Ok((
            PyArray1::from_vec(py, centers),
            PyArray1::from_vec(py, abundances),
            PyArray1::from_vec(py, ages),
            PyArray1::from_vec(py, rel_prob),
        ))
    }

    /// Average an ensemble of age-bin `runs` sharing `centers` and compute the unit-area Gaussian PDF
    /// `(mean_abundances, ages_grid, relative_probability)` in Rust.
    #[staticmethod]
    #[pyo3(signature = (centers, runs, sigma=DEFAULT_AGE_SIGMA_MA, n_points=DEFAULT_AGE_PDF_POINTS))]
    #[allow(clippy::type_complexity)]
    pub fn average_age_distributions_pdf<'py>(
        py: Python<'py>,
        centers: PyReadonlyArray1<'py, f64>,
        runs: Vec<PyReadonlyArray1<'py, f64>>,
        sigma: f64,
        n_points: usize,
    ) -> PyResult<(
        Bound<'py, PyArray1<f64>>,
        Bound<'py, PyArray1<f64>>,
        Bound<'py, PyArray1<f64>>,
    )> {
        let c_slice = centers.as_slice()?;
        let mut r_slices: Vec<&[f64]> = Vec::with_capacity(runs.len());
        for r in &runs {
            r_slices.push(r.as_slice()?);
        }
        let (mean_ab, ages, rel_prob) = py
            .detach(|| {
                CompositionStack::average_age_distributions_pdf(c_slice, &r_slices, sigma, n_points)
            })
            .map_err(to_py_err)?;
        Ok((
            PyArray1::from_vec(py, mean_ab),
            PyArray1::from_vec(py, ages),
            PyArray1::from_vec(py, rel_prob),
        ))
    }

    /// Pack directly into CSR arrays `(outer_offsets, outer_cols, inner_offsets, inner_cols, awkward_form_json, attrs)`
    /// without constructing an intermediate [`PyRaggedFaceData`].
    #[pyo3(signature = (face_indices=None))]
    pub fn to_csr<'py>(
        &self,
        py: Python<'py>,
        face_indices: Option<PyReadonlyArray1<'py, i64>>,
    ) -> PyResult<Bound<'py, pyo3::types::PyTuple>> {
        let fi = extract_opt_usize_indices(&face_indices)?;
        let inner = &self.inner;
        let csr = py
            .detach(|| match fi.as_deref() {
                None => Ok(inner.to_csr(&[], serde_json::Map::new())),
                Some(indices) => {
                    inner.to_csr_subset(indices, &[], serde_json::Map::new(), inner.has_any_ages())
                }
            })
            .map_err(to_py_err)?;
        crate::surface::ragged_bindings::csr_to_py_tuple(py, csr)
    }

    /// Serialize this stack into a [`PyRaggedFaceData`] container for Zarr persistence.
    pub fn to_ragged(&self, py: Python<'_>) -> PyResult<PyRaggedFaceData> {
        let inner = &self.inner;
        let rdata = py
            .detach(|| inner.to_ragged_face_data())
            .map_err(to_py_err)?;
        Ok(PyRaggedFaceData { inner: rdata })
    }

    /// Reconstruct a [`PyCompositionStack`] from a serialized [`PyRaggedFaceData`] container.
    #[staticmethod]
    pub fn from_ragged(py: Python<'_>, rdata: &PyRaggedFaceData) -> PyResult<Self> {
        let r_inner = &rdata.inner;
        let stack = py
            .detach(|| CompositionStack::from_ragged_face_data(r_inner))
            .map_err(to_py_err)?;
        Ok(Self { inner: stack })
    }

    /// Execute a prebuilt [`PyPoissonMixingPlan`] against subpixel crater counts `n_formed`.
    pub fn apply_poisson_mixing_plan(
        &mut self,
        py: Python<'_>,
        plan: &PyPoissonMixingPlan,
        n_formed: PyReadonlyArray1<'_, f64>,
        seed: u64,
    ) -> PyResult<usize> {
        let nf = n_formed.as_slice()?;
        let p_inner = &plan.inner;
        let s_inner = &mut self.inner;
        py.detach(|| s_inner.apply_poisson_mixing_plan(p_inner, nf, seed))
            .map_err(crate::convert::to_py_err)
    }
}
