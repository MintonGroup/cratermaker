//! Unified PyO3 fast-path bindings for `Simulation.populate` + `Morphology.emplace` + `Counting`.
//!
//! Executes per-bin population sampling, QuasiMC merging, lookahead `rmax` & region extraction,
//! non-overlapping batch formation, subpixel diffusion + Poisson regolith overturning, 1-ring
//! cookie-cutting, and `DepthCountModel` tallying in a single `py.detach` block without
//! allocating Python `Crater` or `LocalSurface` objects for transient/erased craters.

use crate::convert::{
    PyBasicMoonCrater, detach_cancellable, extract_opt_usize_indices, extract_usize_indices,
    getattr_optional, to_py_err,
};
use crate::counting::counting_bindings::{PyDepthCountModel, extract_tally_execution_crater};
use crate::morphology::form_crater_bindings::{
    parse_degradation_params, parse_diffusion_model, parse_ray_params,
};
use crate::morphology::realmoon_bindings::PyHfieldModel;
use crate::production::{PyProductionModel, PyProtectedZone};
use crate::progress::PyTerminalProgress;
use crate::rng::PyRng;
use crate::scaling::scaling_bindings::PyImpactModel;
use crate::subsurface::{PyCompositionStack, PyPoissonMixingPlan};
use crate::surface::grid_bindings::PySurfaceGridHandle;
use crate::surface::ragged_bindings::PyRaggedFaceData;
use cratermaker_core::impact::Impact;
use cratermaker_core::morphology::basicmoon::{BasicMoonCrater, MorphometrySettings};
use cratermaker_core::morphology::form_crater::parse_regolith_sources;
use cratermaker_core::quasimc::ProtectedZone;
use cratermaker_core::scaling::{MorphologyType, ScalingFactors};
use cratermaker_core::simulation::{
    BatchCountingState, BatchEmplacedCrater, BatchObservedEntry, BatchObservedOrigin,
    BatchProgressCallback, BatchQueueConfig, DEFAULT_TALLY_CADENCE, FxHashMap, QueuedCraterSpec,
    SubpixelDegradationRunner, execute_crater_queue_batch, sample_interval_population_binned,
};
use numpy::{PyArray1, PyReadonlyArray1, PyReadwriteArray1};
use pyo3::exceptions::{PyUserWarning, PyValueError};
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyDict, PyList, PySequence};
use std::collections::HashMap;
use std::ffi::CString;
use std::sync::Arc;

struct CraterConstructorCache {
    obj_new: Py<PyAny>,
    np_uint64: Py<PyAny>,
    basicmoon_fixed_cls: Py<PyAny>,
    morph_var_cls: Py<PyAny>,
    basicmoon_crater_cls: Py<PyAny>,
    realmoon_crater_cls: Py<PyAny>,
}

static CRATER_CTORS: PyOnceLock<CraterConstructorCache> = PyOnceLock::new();

fn get_crater_ctors(py: Python<'_>) -> PyResult<&'static CraterConstructorCache> {
    CRATER_CTORS.get_or_try_init(py, || {
        let builtins = py.import("builtins")?;
        let obj_new = builtins.getattr("object")?.getattr("__new__")?.unbind();
        let np_mod = py.import("numpy")?;
        let np_uint64 = np_mod.getattr("uint64")?.unbind();
        let morph_mod = py.import("cratermaker.components.morphology")?;
        let bm_mod = py.import("cratermaker.components.morphology.basicmoon")?;
        let rm_mod = py.import("cratermaker.components.morphology.realmoon")?;

        Ok(CraterConstructorCache {
            obj_new,
            np_uint64,
            basicmoon_fixed_cls: bm_mod.getattr("BasicMoonCraterFixed")?.unbind(),
            morph_var_cls: morph_mod.getattr("MorphologyCraterVariable")?.unbind(),
            basicmoon_crater_cls: bm_mod.getattr("BasicMoonCrater")?.unbind(),
            realmoon_crater_cls: rm_mod.getattr("RealMoonCrater")?.unbind(),
        })
    })
}

fn materialize_crater<'py>(
    py: Python<'py>,
    spec: &QueuedCraterSpec,
    emp: Option<&BatchEmplacedCrater>,
    morphology: &Bound<'py, PyAny>,
    is_realmoon: bool,
    ctors: &CraterConstructorCache,
) -> PyResult<Bound<'py, PyAny>> {
    let imp = &spec.impact;
    let bm = &spec.crater;
    let semi = 0.5 * imp.diameter;
    let location = (spec.lon_deg, spec.lat_deg);
    let id_py = ctors.np_uint64.bind(py).call1((spec.id,))?;

    let (pk_cdist, pk_cbear, pk_elong, pk_ebear, pk_seed) = if is_realmoon {
        (
            bm.peak_center_distance,
            bm.peak_center_bearing,
            bm.peak_elongation,
            bm.peak_elongation_bearing,
            bm.peak_seed,
        )
    } else {
        (0.0, 0.0, 1.0, 0.0, 0)
    };

    let fixed_kwargs = PyDict::new(py);
    fixed_kwargs.set_item(intern!(py, "id"), id_py)?;
    fixed_kwargs.set_item(intern!(py, "semimajor_axis"), semi)?;
    fixed_kwargs.set_item(intern!(py, "semiminor_axis"), semi)?;
    fixed_kwargs.set_item(intern!(py, "orientation"), imp.direction)?;
    fixed_kwargs.set_item(intern!(py, "transient_diameter"), imp.transient_diameter)?;
    fixed_kwargs.set_item(intern!(py, "projectile_diameter"), imp.projectile_diameter)?;
    fixed_kwargs.set_item(intern!(py, "projectile_velocity"), imp.velocity)?;
    fixed_kwargs.set_item(intern!(py, "projectile_angle"), imp.angle)?;
    fixed_kwargs.set_item(intern!(py, "projectile_mass"), imp.projectile_mass)?;
    fixed_kwargs.set_item(intern!(py, "location"), location)?;
    fixed_kwargs.set_item(intern!(py, "morphology_type"), imp.morphology_type.as_str())?;
    fixed_kwargs.set_item(intern!(py, "time"), spec.time_ma)?;
    fixed_kwargs.set_item(intern!(py, "ray_rotation"), spec.ray_rotation_deg)?;
    fixed_kwargs.set_item(intern!(py, "ray_target"), spec.ray_target_lonlat)?;
    fixed_kwargs.set_item(intern!(py, "rim_height"), bm.rim_height)?;
    fixed_kwargs.set_item(intern!(py, "floor_elevation"), bm.floor_elevation)?;
    fixed_kwargs.set_item(intern!(py, "floor_radius"), bm.floor_radius)?;
    fixed_kwargs.set_item(intern!(py, "wall_curvature"), bm.wall_curvature)?;
    fixed_kwargs.set_item(intern!(py, "floor_blend"), bm.floor_blend)?;
    fixed_kwargs.set_item(intern!(py, "rim_width"), bm.rim_width)?;
    fixed_kwargs.set_item(intern!(py, "ejprofile"), bm.ejprofile)?;
    fixed_kwargs.set_item(intern!(py, "peak_height"), bm.peak_height)?;
    fixed_kwargs.set_item(intern!(py, "peak_width"), bm.peak_width)?;
    fixed_kwargs.set_item(intern!(py, "peak_ring_radius"), bm.peak_ring_radius)?;
    fixed_kwargs.set_item(intern!(py, "peak_center_distance"), pk_cdist)?;
    fixed_kwargs.set_item(intern!(py, "peak_center_bearing"), pk_cbear)?;
    fixed_kwargs.set_item(intern!(py, "peak_elongation"), pk_elong)?;
    fixed_kwargs.set_item(intern!(py, "peak_elongation_bearing"), pk_ebear)?;
    fixed_kwargs.set_item(intern!(py, "peak_seed"), pk_seed)?;
    fixed_kwargs.set_item(intern!(py, "floor_tilt"), bm.floor_tilt)?;
    fixed_kwargs.set_item(intern!(py, "floor_tilt_bearing"), bm.floor_tilt_bearing)?;
    fixed_kwargs.set_item(intern!(py, "hfield_seed"), spec.hfield_seed)?;
    fixed_kwargs.set_item(intern!(py, "ray_seed"), spec.ray_seed)?;
    fixed_kwargs.set_item(intern!(py, "scarp_radius"), bm.scarp_radius)?;
    fixed_kwargs.set_item(intern!(py, "scarp_height"), bm.scarp_height)?;
    fixed_kwargs.set_item(intern!(py, "scarp_width"), bm.scarp_width)?;

    let fixed = ctors
        .basicmoon_fixed_cls
        .bind(py)
        .call((), Some(&fixed_kwargs))?;

    let meas_semi = emp.and_then(|e| e.measured_radius).unwrap_or(semi);
    let var_dict = PyDict::new(py);
    var_dict.set_item(intern!(py, "_measured_semimajor_axis"), meas_semi)?;
    var_dict.set_item(intern!(py, "_measured_semiminor_axis"), meas_semi)?;
    var_dict.set_item(intern!(py, "_measured_radius"), py.None())?;
    var_dict.set_item(
        intern!(py, "_measured_orientation"),
        imp.direction.rem_euclid(360.0),
    )?;
    var_dict.set_item(intern!(py, "_measured_location"), location)?;
    var_dict.set_item(
        intern!(py, "_measured_rim_height"),
        emp.and_then(|e| e.measured_rim_height),
    )?;
    var_dict.set_item(
        intern!(py, "_measured_floor_elevation"),
        emp.and_then(|e| e.measured_floor_elevation),
    )?;
    var_dict.set_item(
        intern!(py, "_degradation_state"),
        emp.and_then(|e| e.degradation_state),
    )?;
    var_dict.set_item(intern!(py, "_production_time"), spec.production_time)?;
    var_dict.set_item(intern!(py, "_production_ND"), spec.production_nd)?;
    var_dict.set_item(
        intern!(py, "_production_sequence"),
        spec.production_sequence,
    )?;
    var_dict.set_item(intern!(py, "_name"), spec.name.as_deref())?;
    var_dict.set_item(intern!(py, "_morphology"), morphology)?;
    var_dict.set_item(intern!(py, "_ejecta_region"), py.None())?;
    var_dict.set_item(intern!(py, "_crater_region"), py.None())?;
    var_dict.set_item(intern!(py, "_face_index"), py.None())?;
    var_dict.set_item(intern!(py, "_affected_face_indices"), py.None())?;
    var_dict.set_item(intern!(py, "_affected_node_indices"), py.None())?;
    var_dict.set_item(intern!(py, "_ejecta_rmax"), py.None())?;
    var_dict.set_item(intern!(py, "_crater_rmax"), py.None())?;
    var_dict.set_item(intern!(py, "_emplaceable"), py.None())?;
    var_dict.set_item(intern!(py, "_Crater"), py.None())?;
    var_dict.set_item(intern!(py, "_frac_ejrim"), bm.frac_ejrim)?;
    var_dict.set_item(intern!(py, "_tally_cached"), false)?;

    let obj_new = ctors.obj_new.bind(py);
    let var = obj_new.call1((ctors.morph_var_cls.bind(py),))?;
    var.setattr(intern!(py, "__dict__"), var_dict)?;

    let crater_cls = if is_realmoon {
        ctors.realmoon_crater_cls.bind(py)
    } else {
        ctors.basicmoon_crater_cls.bind(py)
    };
    let crater = obj_new.call1((crater_cls,))?;
    crater.setattr(intern!(py, "_fixed"), fixed)?;
    crater.setattr(intern!(py, "_var"), var)?;
    Ok(crater)
}

fn extract_quasimc_spec(
    obj: &Bound<'_, PyAny>,
    default_dtr: f64,
    default_se: f64,
    default_ce: f64,
    default_fe: f64,
) -> PyResult<QueuedCraterSpec> {
    let py = obj.py();
    let bm: BasicMoonCrater = obj.extract::<PyBasicMoonCrater>()?.into();
    let id: u64 = obj.getattr(intern!(py, "id"))?.extract()?;
    let (lon_deg, lat_deg): (f64, f64) = obj.getattr(intern!(py, "location"))?.extract()?;
    let time_ma: Option<f64> = getattr_optional(obj, "time")?;
    let mtype_str: String = obj.getattr(intern!(py, "morphology_type"))?.extract()?;
    let mtype = MorphologyType::parse(&mtype_str).map_err(to_py_err)?;
    let trans_diam: f64 =
        getattr_optional::<f64>(obj, "transient_diameter")?.unwrap_or(bm.diameter);
    let proj_diam: f64 =
        getattr_optional::<f64>(obj, "projectile_diameter")?.unwrap_or(0.05 * bm.diameter);
    let proj_mass: f64 = getattr_optional::<f64>(obj, "projectile_mass")?.unwrap_or(0.0);
    let velocity: f64 = getattr_optional::<f64>(obj, "projectile_velocity")?.unwrap_or(20_000.0);
    let angle: f64 = getattr_optional::<f64>(obj, "projectile_angle")?.unwrap_or(45.0);
    let direction: f64 = getattr_optional::<f64>(obj, "orientation")?.unwrap_or(0.0);

    let hfield_seed: Option<u64> = getattr_optional(obj, "hfield_seed")?;
    let ray_seed: Option<u64> = getattr_optional(obj, "ray_seed")?;
    let ray_rotation_deg: Option<f64> = getattr_optional(obj, "ray_rotation")?;
    let ray_target_lonlat: Option<(f64, f64)> = getattr_optional(obj, "ray_target")?;
    let name: Option<String> = getattr_optional(obj, "name")?;
    let production_sequence: Option<i64> = getattr_optional(obj, "production_sequence")?;

    let mut production_time: Option<(f64, Option<f64>)> = None;
    if let Ok(pt_obj) = obj.getattr(intern!(py, "production_time"))
        && !pt_obj.is_none()
        && let Ok(seq) = pt_obj.cast::<PySequence>()
        && seq.len()? >= 1
    {
        let t0: Option<f64> = seq.get_item(0)?.extract().ok();
        let tsd: Option<f64> = if seq.len()? >= 2 {
            seq.get_item(1)?.extract().ok()
        } else {
            None
        };
        if let Some(t) = t0 {
            production_time = Some((t, tsd));
        }
    }

    let mut production_nd: Option<(f64, f64, Option<f64>)> = None;
    if let Ok(pnd_obj) = obj.getattr(intern!(py, "production_ND"))
        && !pnd_obj.is_none()
        && let Ok(seq) = pnd_obj.cast::<PySequence>()
        && seq.len()? >= 2
    {
        let pd: Option<f64> = seq.get_item(0)?.extract().ok();
        let pn: Option<f64> = seq.get_item(1)?.extract().ok();
        let pnsd: Option<f64> = if seq.len()? >= 3 {
            seq.get_item(2)?.extract().ok()
        } else {
            None
        };
        if let (Some(d), Some(n)) = (pd, pn) {
            production_nd = Some((d, n, pnsd));
        }
    }

    Ok(QueuedCraterSpec {
        id,
        lon_deg,
        lat_deg,
        time_ma,
        impact: Impact {
            diameter: bm.diameter,
            transient_diameter: trans_diam,
            projectile_diameter: proj_diam,
            projectile_mass: proj_mass,
            velocity,
            angle,
            direction,
            morphology_type: mtype,
            factors: ScalingFactors {
                transition_diameter: default_dtr,
                simple_enlargement_factor: default_se,
                complex_enlargement_factor: default_ce,
                final_exp: default_fe,
            },
        },
        crater: bm,
        hfield_seed,
        ray_seed,
        ray_rotation_deg,
        ray_target_lonlat,
        name,
        production_time,
        production_nd,
        production_sequence,
    })
}

type ArrayTriple<'py> = (
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
    Bound<'py, PyArray1<f64>>,
);

/// Compact native batch of craters emplaced during an interval (`Counting._pending_emplaced_batch`).
///
/// Serializes directly to Parquet via [`cratermaker_core::simulation::emplaced_to_crater_table`]
/// with zero Python `Crater` allocations unless `Counting.emplaced` is explicitly inspected.
#[pyclass(
    name = "EmplacedBatch",
    module = "cratermaker.bindings.simulation_bindings"
)]
pub struct PyEmplacedBatch {
    pub items: Arc<Vec<BatchEmplacedCrater>>,
    pub is_realmoon: bool,
}

#[pymethods]
impl PyEmplacedBatch {
    pub fn __len__(&self) -> usize {
        self.items.len()
    }

    pub fn __bool__(&self) -> bool {
        !self.items.is_empty()
    }

    /// Append another [`PyEmplacedBatch`] in-place when `populate` is called multiple times before `save`.
    pub fn extend(&mut self, other: &Self) {
        if !other.items.is_empty() {
            Arc::make_mut(&mut self.items).extend_from_slice(&other.items);
        }
    }

    /// Return contiguous `uint64` array of emplaced crater IDs.
    pub fn ids<'py>(&self, py: Python<'py>) -> Bound<'py, PyArray1<u64>> {
        PyArray1::from_iter(py, self.items.iter().map(|e| e.spec.id))
    }

    /// Return `(diameters_m, longitudes_deg, latitudes_deg)` arrays for `Counting.get_diameters("emplaced")`.
    pub fn diameters_lons_lats<'py>(&self, py: Python<'py>) -> ArrayTriple<'py> {
        let n = self.items.len();
        let mut d = Vec::with_capacity(n);
        let mut lo = Vec::with_capacity(n);
        let mut la = Vec::with_capacity(n);
        for item in self.items.iter() {
            d.push(item.spec.impact.diameter);
            lo.push(item.spec.lon_deg);
            la.push(item.spec.lat_deg);
        }
        (
            PyArray1::from_vec(py, d),
            PyArray1::from_vec(py, lo),
            PyArray1::from_vec(py, la),
        )
    }

    /// Materialize Python `BasicMoonCrater` / `RealMoonCrater` objects on demand, reusing any
    /// surviving instances already present in `reuse_observed`.
    #[pyo3(signature = (morphology, reuse_observed=None))]
    pub fn materialize<'py>(
        &self,
        py: Python<'py>,
        morphology: &Bound<'py, PyAny>,
        reuse_observed: Option<&Bound<'py, PyDict>>,
    ) -> PyResult<Bound<'py, PyList>> {
        let ctors = get_crater_ctors(py)?;
        let out = PyList::empty(py);
        for item in self.items.iter() {
            if let Some(obs) = reuse_observed
                && let Some(existing) = obs.get_item(item.spec.id)?
            {
                out.append(existing)?;
                continue;
            }
            let c = materialize_crater(
                py,
                &item.spec,
                Some(item),
                morphology,
                self.is_realmoon,
                ctors,
            )?;
            out.append(c)?;
        }
        Ok(out)
    }
}

type NativePopulateReturn<'py> = (Option<PyEmplacedBatch>, Option<Bound<'py, PyList>>, bool);

/// Unified single-FFI-call `Simulation.populate` + `Morphology.emplace` + `Counting` execution.
#[pyfunction]
#[pyo3(signature = (
    rng,
    grid_handle,
    prod_model,
    impact_model,
    morphology_obj,
    face_elevation,
    node_elevation,
    regolith_thickness,
    body_radius_m,
    time_start_ma,
    time_end_ma,
    smallest_crater_m,
    largest_crater_m,
    smallest_projectile_m,
    largest_projectile_m,
    min_crater_d,
    max_crater_d,
    valid_d_min,
    valid_d_max,
    conserve_volume,
    peak_in_profile,
    ejecta_truncation,
    do_rays,
    critical_slope,
    do_subpixel_degradation,
    regolith_sources,
    fe,
    degradation_params,
    ray_params,
    ejecta_soften_factor,
    *,
    hfield_model=None,
    hfield_pix=None,
    composition=None,
    poisson_plan=None,
    crater_tags=None,
    depth_model=None,
    observed_dict=None,
    tagged_faces_dict=None,
    save_observed=false,
    save_emplaced=false,
    count_superdomain=false,
    has_superdomain_tags=false,
    is_local_face=None,
    local_face_indices=None,
    prune_faces=None,
    local_location=None,
    protected_zones=None,
    quasimc_craters=None,
    has_quasimc=false,
    emplace=true,
    return_craters=false,
    progress=None,
    ray_model=None,
    diffusion_model=None,
    diffusion_critical_slope_angle=None,
))]
#[allow(clippy::too_many_arguments)]
pub fn populate_and_emplace_native<'py>(
    py: Python<'py>,
    rng: &Bound<'py, PyRng>,
    grid_handle: &PySurfaceGridHandle,
    prod_model: &PyProductionModel,
    impact_model: &PyImpactModel,
    morphology_obj: &Bound<'py, PyAny>,
    mut face_elevation: PyReadwriteArray1<'py, f64>,
    mut node_elevation: PyReadwriteArray1<'py, f64>,
    mut regolith_thickness: PyReadwriteArray1<'py, f64>,
    body_radius_m: f64,
    time_start_ma: f64,
    time_end_ma: f64,
    smallest_crater_m: f64,
    largest_crater_m: f64,
    smallest_projectile_m: Option<f64>,
    largest_projectile_m: Option<f64>,
    min_crater_d: f64,
    max_crater_d: f64,
    valid_d_min: f64,
    valid_d_max: f64,
    conserve_volume: bool,
    peak_in_profile: bool,
    ejecta_truncation: Option<f64>,
    do_rays: bool,
    critical_slope: Option<f64>,
    do_subpixel_degradation: bool,
    regolith_sources: Option<HashMap<String, bool>>,
    fe: Option<f64>,
    degradation_params: Option<HashMap<String, f64>>,
    ray_params: Option<HashMap<String, f64>>,
    ejecta_soften_factor: f64,
    hfield_model: Option<&PyHfieldModel>,
    hfield_pix: Option<f64>,
    composition: Option<&Bound<'py, PyCompositionStack>>,
    poisson_plan: Option<&PyPoissonMixingPlan>,
    crater_tags: Option<&Bound<'py, PyRaggedFaceData>>,
    depth_model: Option<&PyDepthCountModel>,
    observed_dict: Option<&Bound<'py, PyDict>>,
    tagged_faces_dict: Option<&Bound<'py, PyDict>>,
    save_observed: bool,
    save_emplaced: bool,
    count_superdomain: bool,
    has_superdomain_tags: bool,
    is_local_face: Option<PyReadonlyArray1<'py, bool>>,
    local_face_indices: Option<PyReadonlyArray1<'py, i64>>,
    prune_faces: Option<PyReadonlyArray1<'py, i64>>,
    local_location: Option<(f64, f64)>,
    protected_zones: Option<Vec<PyProtectedZone>>,
    quasimc_craters: Option<&Bound<'py, PySequence>>,
    has_quasimc: bool,
    emplace: bool,
    return_craters: bool,
    progress: Option<&PyTerminalProgress>,
    ray_model: Option<&str>,
    diffusion_model: Option<&str>,
    diffusion_critical_slope_angle: Option<f64>,
) -> PyResult<NativePopulateReturn<'py>> {
    let diffusion_model = parse_diffusion_model(diffusion_model, diffusion_critical_slope_angle)?;
    let grid_arc = Arc::clone(&grid_handle.grid);
    let n_face = grid_arc.n_face;
    let n_node = grid_arc.n_node;

    let fe_slice = face_elevation.as_slice_mut()?;
    let ne_slice = node_elevation.as_slice_mut()?;
    let rt_slice = regolith_thickness.as_slice_mut()?;
    if fe_slice.len() != n_face || ne_slice.len() != n_node || rt_slice.len() != n_face {
        return Err(PyValueError::new_err(
            "Surface elevation or regolith_thickness buffer length does not match SurfaceGridHandle",
        ));
    }

    let deg_params = parse_degradation_params(fe, degradation_params.as_ref())?;
    let r_params = parse_ray_params(ray_model, ray_params.as_ref())?;
    let reg_sources = parse_regolith_sources(regolith_sources.as_ref()).map_err(to_py_err)?;

    let zones: Vec<ProtectedZone> = protected_zones
        .unwrap_or_default()
        .into_iter()
        .map(ProtectedZone::from)
        .collect();

    let fs = &impact_model.inner.final_scaling;
    let mut qmc_specs: Vec<QueuedCraterSpec> = Vec::new();
    if has_quasimc && let Some(seq) = quasimc_craters {
        let len = seq.len()?;
        qmc_specs.reserve(len);
        for i in 0..len {
            let item = seq.get_item(i)?;
            qmc_specs.push(extract_quasimc_spec(
                &item,
                fs.transition_nominal,
                fs.simple_enlargement,
                fs.complex_enlargement,
                fs.final_exp,
            )?);
        }
    }

    let is_local_slice: Option<&[bool]> = match is_local_face.as_ref() {
        Some(a) => Some(a.as_slice()?),
        None => None,
    };
    let local_fi_view = local_face_indices.as_ref().map(|a| a.as_array());
    let prune_usize = extract_opt_usize_indices(&prune_faces)?;

    let mut pre_obs_objs: Vec<(u64, Bound<'py, PyAny>)> = Vec::new();
    let mut obs_map: FxHashMap<u64, BatchObservedEntry> = FxHashMap::default();
    let mut tf_map: FxHashMap<u64, Vec<usize>> = FxHashMap::default();

    if emplace
        && save_observed
        && let Some(obs_d) = observed_dict
    {
        let cap = obs_d.len();
        pre_obs_objs.reserve(cap);
        obs_map.reserve(cap);
        for (_, val) in obs_d.iter() {
            let tspec = extract_tally_execution_crater(&val)?;
            let cid = tspec.id;
            let idx = pre_obs_objs.len();
            pre_obs_objs.push((cid, val));
            obs_map.insert(
                cid,
                BatchObservedEntry {
                    tally_spec: tspec,
                    origin: BatchObservedOrigin::PreExisting(idx),
                    measured_radius: None,
                    measured_rim_height: None,
                    measured_floor_elevation: None,
                    degradation_state: None,
                },
            );
            if let Some(tf_d) = tagged_faces_dict
                && let Some(tf_obj) = tf_d.get_item(cid)?
                && let Ok(tf_arr) = tf_obj.extract::<PyReadonlyArray1<'_, i64>>()
            {
                tf_map.insert(cid, extract_usize_indices(&tf_arr)?);
            }
        }
    }

    let is_realmoon = hfield_model.is_some();
    let morph_settings = MorphometrySettings {
        valid_d_min,
        valid_d_max,
        compute_nominal: !impact_model.inner.monte_carlo,
        conserve_volume,
        peak_in_profile,
        ejecta_truncation: ejecta_truncation.unwrap_or(20.0),
        transition_diameter: fs.transition_nominal,
    };

    let mut rng_borrow = rng.try_borrow_mut()?;
    let mut comp_borrow = composition.map(|c| c.try_borrow_mut()).transpose()?;
    let mut tags_borrow = crater_tags.map(|t| t.try_borrow_mut()).transpose()?;

    let rng_inner = &mut rng_borrow.inner;
    let mut comp_inner = comp_borrow.as_deref_mut().map(|c| &mut c.inner);
    let tags_inner = tags_borrow.as_deref_mut().map(|t| &mut t.inner);

    let pm_ref = &prod_model.inner;
    let im_ref = &impact_model.inner;
    let hm_ref = hfield_model.map(|h| &h.inner);
    let pp_ref = poisson_plan.map(|p| &p.inner);
    let dm_val = depth_model.map(|d| d.inner);
    let prog_arc = progress.map(|p| Arc::clone(&p.inner));

    let (queue, outcome_opt, final_obs, final_tf, final_has_super) =
        detach_cancellable(py, |cancel| {
            let metrics = grid_handle.metrics_for_radius(body_radius_m);
            let kdtree = grid_handle.face_kdtree();
            let bins = metrics.face_bins();
            let global_topo = metrics.topology(&grid_arc);

            let mut queue = sample_interval_population_binned(
                rng_inner,
                &grid_arc,
                bins,
                metrics.face_area_m2.as_slice().unwrap_or(&[]),
                body_radius_m,
                pm_ref,
                im_ref,
                &morph_settings,
                is_realmoon,
                time_start_ma,
                time_end_ma,
                smallest_crater_m,
                largest_crater_m,
                smallest_projectile_m,
                largest_projectile_m,
                min_crater_d,
                max_crater_d,
                &zones,
                &qmc_specs,
                has_quasimc,
                None,
                Some(cancel),
            )?;

            if !emplace {
                return Ok((queue, None, obs_map, tf_map, has_superdomain_tags));
            }

            if let Some(ref p) = prog_arc {
                p.begin_emplacement(queue.len());
            }

            let mut subpixel_runner = if do_subpixel_degradation {
                Some(SubpixelDegradationRunner::new(
                    bins,
                    pm_ref,
                    im_ref,
                    &deg_params,
                    pp_ref,
                    None,
                    diffusion_model,
                )?)
            } else {
                None
            };

            let mut counting_state = if tags_inner.is_some() && (save_observed || save_emplaced) {
                Some(BatchCountingState {
                    save_observed,
                    save_emplaced,
                    count_superdomain,
                    has_superdomain_tags,
                    is_local_face: is_local_slice,
                    local_face_indices: local_fi_view,
                    prune_faces: prune_usize.as_deref(),
                    depth_model: dm_val.as_ref(),
                    observed: obs_map,
                    tagged_faces: tf_map,
                    tally_cadence: DEFAULT_TALLY_CADENCE,
                })
            } else {
                None
            };

            let batch_cfg = BatchQueueConfig {
                body_radius_m,
                local_location_deg: local_location,
                ejecta_truncation,
                do_rays,
                conserve_volume,
                critical_slope,
                regolith_sources: reg_sources,
                degradation_params: deg_params,
                ray_params: r_params,
                ejecta_soften_factor,
                diffusion_model,
                hfield_model: hm_ref,
                hfield_pix,
                impact_model: im_ref,
                morph_settings,
                prod_model: Some(pm_ref),
                subpixel_time_start: Some(time_start_ma),
                subpixel_time_end: Some(time_end_ma),
                max_batch_size: None,
            };

            if queue.is_empty() {
                if let Some(ref mut sub) = subpixel_runner
                    && time_start_ma > time_end_ma
                {
                    let flushed = sub.step(
                        rng_inner,
                        pm_ref,
                        time_start_ma,
                        time_end_ma,
                        bins,
                        &grid_arc,
                        &metrics.face_area_m2,
                        &metrics.edge_length_m,
                        &metrics.edge_face_distance_m,
                        global_topo,
                        fe_slice,
                        ne_slice,
                        rt_slice,
                        reg_sources.diffusion,
                        comp_inner.as_deref_mut(),
                        Some(cancel),
                    )?;
                    let flushed_end = if !flushed {
                        sub.flush(
                            bins,
                            &grid_arc,
                            &metrics.face_area_m2,
                            &metrics.edge_length_m,
                            &metrics.edge_face_distance_m,
                            global_topo,
                            fe_slice,
                            ne_slice,
                            rt_slice,
                            reg_sources.diffusion,
                            comp_inner,
                            Some(cancel),
                        )?
                    } else {
                        true
                    };
                    if flushed_end
                        && let (Some(cnt), Some(tags)) = (counting_state.as_mut(), tags_inner)
                        && cnt.save_observed
                    {
                        cnt.run_tally_pass(
                            &grid_arc,
                            fe_slice,
                            &metrics.face_area_m2,
                            tags,
                            body_radius_m,
                            None,
                        )?;
                    }
                }
                let (fo, ft, fhs) = match counting_state {
                    Some(c) => (c.observed, c.tagged_faces, c.has_superdomain_tags),
                    None => (
                        FxHashMap::default(),
                        FxHashMap::default(),
                        has_superdomain_tags,
                    ),
                };
                return Ok((queue, None, fo, ft, fhs));
            }

            let queue_total = queue.len();
            let mut progress_cb_fn;
            let on_batch_prog: Option<BatchProgressCallback<'_>> = if let Some(ref p) = prog_arc {
                let p_ref = Arc::clone(p);
                progress_cb_fn =
                    move |done: usize, tot: usize, _last_d: f64, _fe: &[f64], _ne: &[f64]| {
                        p_ref.set_position(done, tot);
                    };
                Some(&mut progress_cb_fn)
            } else {
                None
            };

            let outcome = execute_crater_queue_batch(
                rng_inner,
                &grid_arc,
                kdtree,
                bins,
                &metrics.face_area_m2,
                &metrics.edge_length_m,
                &metrics.edge_face_distance_m,
                global_topo,
                &mut queue,
                0,
                Some(time_start_ma),
                &batch_cfg,
                subpixel_runner.as_mut(),
                fe_slice,
                ne_slice,
                rt_slice,
                comp_inner,
                counting_state.as_mut(),
                tags_inner,
                Some(cancel),
                on_batch_prog,
            )?;

            if outcome.cancelled {
                return Err(cratermaker_core::CratermakerError::Cancelled(
                    "Simulation interrupted".into(),
                ));
            }

            if let Some(ref p) = prog_arc {
                p.set_position(queue_total, queue_total);
            }

            let (fo, ft, fhs) = match counting_state {
                Some(c) => (c.observed, c.tagged_faces, c.has_superdomain_tags),
                None => (
                    FxHashMap::default(),
                    FxHashMap::default(),
                    has_superdomain_tags,
                ),
            };
            Ok((queue, Some(outcome), fo, ft, fhs))
        })?;

    drop(tags_borrow);
    drop(comp_borrow);
    drop(rng_borrow);

    if let Some(ref outcome) = outcome_opt {
        for msg in &outcome.skipped_warnings {
            if let Ok(cmsg) = CString::new(msg.as_str()) {
                PyErr::warn(py, &py.get_type::<PyUserWarning>(), cmsg.as_c_str(), 2)?;
            }
        }
    }

    let ctors = get_crater_ctors(py)?;

    // Synchronize `observed_dict` and `tagged_faces_dict` for surviving & erased craters
    if emplace
        && save_observed
        && let Some(obs_d) = observed_dict
    {
        for (uid, _) in &pre_obs_objs {
            if !final_obs.contains_key(uid) {
                let _ = obs_d.del_item(*uid);
                if let Some(tf_d) = tagged_faces_dict {
                    let _ = tf_d.del_item(*uid);
                }
            }
        }

        let mut new_ids_sorted: Vec<u64> = final_obs.keys().copied().collect();
        new_ids_sorted.sort_unstable();
        for cid in new_ids_sorted {
            let entry = &final_obs[&cid];
            match entry.origin {
                BatchObservedOrigin::PreExisting(idx) => {
                    let c_obj = &pre_obs_objs[idx].1;
                    if let Ok(var_obj) = c_obj.getattr(intern!(py, "_var")) {
                        if let Some(mr) = entry.measured_radius {
                            var_obj.setattr(intern!(py, "measured_radius"), mr)?;
                        }
                        if let Some(mrh) = entry.measured_rim_height {
                            var_obj.setattr(intern!(py, "_measured_rim_height"), mrh)?;
                        }
                        if let Some(mfe) = entry.measured_floor_elevation {
                            var_obj.setattr(intern!(py, "_measured_floor_elevation"), mfe)?;
                        }
                        if let Some(mkd) = entry.degradation_state {
                            var_obj.setattr(intern!(py, "_degradation_state"), mkd)?;
                        }
                    }
                }
                BatchObservedOrigin::NewlyEmplaced(emp_idx) => {
                    if let Some(ref outcome) = outcome_opt {
                        let emp = &outcome.emplaced[emp_idx];
                        let crater_py = materialize_crater(
                            py,
                            &emp.spec,
                            Some(emp),
                            morphology_obj,
                            is_realmoon,
                            ctors,
                        )?;
                        let id_key = ctors.np_uint64.bind(py).call1((cid,))?;
                        obs_d.set_item(id_key, crater_py)?;
                        if let Some(tf_d) = tagged_faces_dict
                            && let Some(tf_vec) = final_tf.get(&cid)
                        {
                            let arr = PyArray1::from_iter(py, tf_vec.iter().map(|&f| f as i64));
                            tf_d.set_item(cid, arr)?;
                        }
                    }
                }
            }
        }
    }

    let emplaced_batch_opt = if emplace && save_emplaced {
        outcome_opt.as_ref().and_then(|out| {
            (!out.emplaced.is_empty()).then(|| PyEmplacedBatch {
                items: Arc::new(out.emplaced.clone()),
                is_realmoon,
            })
        })
    } else {
        None
    };

    let craters_list_opt = if return_craters || !emplace {
        let list = PyList::empty(py);
        for (qi, spec) in queue.iter().enumerate() {
            if let Some(ref outcome) = outcome_opt
                && let Some(emp_idx) = outcome.formed_queue_map[qi]
            {
                let emp = &outcome.emplaced[emp_idx];
                if let Some(obs_d) = observed_dict
                    && let Some(existing) = obs_d.get_item(emp.spec.id)?
                {
                    list.append(existing)?;
                    continue;
                }
                let crater_py = materialize_crater(
                    py,
                    &emp.spec,
                    Some(emp),
                    morphology_obj,
                    is_realmoon,
                    ctors,
                )?;
                list.append(crater_py)?;
            } else {
                let crater_py =
                    materialize_crater(py, spec, None, morphology_obj, is_realmoon, ctors)?;
                list.append(crater_py)?;
            }
        }
        Some(list)
    } else {
        None
    };

    Ok((emplaced_batch_opt, craters_list_opt, final_has_super))
}
