//! PyO3 bindings for sharded Apache Parquet persistence of crater counting tables.

use crate::convert::{extract_time_variables, time_variables_to_py, to_py_err};
use cratermaker_core::DEFAULT_SHARD_SIZE;
use cratermaker_core::counting::storage::{ColData, CountingStore, CraterTable};
use numpy::{PyArray1, PyReadonlyArray1};
use pyo3::exceptions::{PyTypeError, PyValueError};
use pyo3::intern;
use pyo3::prelude::*;
use pyo3::sync::PyOnceLock;
use pyo3::types::{PyDict, PyList, PySequence, PyTuple};
use std::collections::BTreeMap;

/// Largest integer magnitude (`2^53`) exactly representable in IEEE-754 `f64`.
const F64_MAX_EXACT_INT: u64 = 1u64 << f64::MANTISSA_DIGITS;

fn extract_col_data(obj: &Bound<'_, PyAny>, expected_len: usize) -> PyResult<ColData> {
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, f64>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::F64(
            s.iter()
                .map(|&x| if x.is_nan() { None } else { Some(x) })
                .collect(),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, f32>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::F64(
            s.iter()
                .map(|&x| if x.is_nan() { None } else { Some(x as f64) })
                .collect(),
        ));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, u64>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::U64(s.iter().map(|&x| Some(x)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, i64>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::I64(s.iter().map(|&x| Some(x)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, u32>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::U64(s.iter().map(|&x| Some(x as u64)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, i32>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::I64(s.iter().map(|&x| Some(x as i64)).collect()));
    }
    if let Ok(arr) = obj.extract::<PyReadonlyArray1<'_, bool>>() {
        let s = arr.as_slice()?;
        return Ok(ColData::Bool(s.iter().map(|&x| Some(x)).collect()));
    }

    // Fallback: string / object sequence (e.g. numpy <U..., dtype=object, or Python list)
    let iter = obj
        .try_iter()
        .map_err(|_| PyErr::new::<PyTypeError, _>("Column must be a 1D numpy array or iterable"))?;
    let mut vals: Vec<Option<String>> = Vec::with_capacity(expected_len);
    for item_res in iter {
        let item = item_res?;
        if item.is_none() {
            vals.push(None);
        } else if let Ok(f) = item.extract::<f64>() {
            if f.is_nan() {
                vals.push(None);
            } else {
                vals.push(Some(f.to_string()));
            }
        } else {
            let s = item.str()?.to_string();
            if s.is_empty() {
                vals.push(None);
            } else {
                vals.push(Some(s));
            }
        }
    }
    Ok(ColData::Str(vals))
}

fn py_to_crater_table(obj: &Bound<'_, PyAny>) -> PyResult<CraterTable> {
    let tup = obj.cast::<PyTuple>()?;
    if tup.len() != 2 {
        return Err(PyErr::new::<PyValueError, _>(
            "Crater table must be a 2-tuple: (ids_u64_array, columns_dict)",
        ));
    }
    let ids_arr: PyReadonlyArray1<'_, u64> = tup.get_item(0)?.extract()?;
    let ids: Vec<u64> = ids_arr.as_slice()?.to_vec();
    let cols_dict = tup.get_item(1)?;
    let cols_dict = cols_dict.cast::<PyDict>()?;

    let mut columns = BTreeMap::new();
    for (k, v) in cols_dict.iter() {
        let name: String = k.extract()?;
        let col = extract_col_data(&v, ids.len())?;
        if col.len() != ids.len() {
            return Err(PyErr::new::<PyValueError, _>(format!(
                "Column '{name}' length ({}) != ids length ({})",
                col.len(),
                ids.len()
            )));
        }
        columns.insert(name, col);
    }

    Ok(CraterTable { ids, columns })
}

fn col_data_to_py<'py>(py: Python<'py>, col: ColData) -> PyResult<Bound<'py, PyAny>> {
    match col {
        ColData::F64(v) => {
            let out: Vec<f64> = v.into_iter().map(|x| x.unwrap_or(f64::NAN)).collect();
            Ok(PyArray1::from_vec(py, out).into_any())
        }
        ColData::I64(v) => {
            if v.iter().all(|x| x.is_some()) {
                let out: Vec<i64> = v.into_iter().map(|x| x.unwrap()).collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else if v
                .iter()
                .flatten()
                .all(|&n| n.unsigned_abs() <= F64_MAX_EXACT_INT)
            {
                let out: Vec<f64> = v
                    .into_iter()
                    .map(|x| x.map(|n| n as f64).unwrap_or(f64::NAN))
                    .collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else {
                let list = PyList::empty(py);
                for x in v {
                    list.append(x)?;
                }
                Ok(list.into_any())
            }
        }
        ColData::U64(v) => {
            if v.iter().all(|x| x.is_some()) {
                let out: Vec<u64> = v.into_iter().map(|x| x.unwrap()).collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else {
                // Preserve exact 64-bit integer precision (values > 2^53 must never be cast to f64)
                let list = PyList::empty(py);
                for x in v {
                    list.append(x)?;
                }
                Ok(list.into_any())
            }
        }
        ColData::Bool(v) => {
            if v.iter().all(|x| x.is_some()) {
                let out: Vec<bool> = v.into_iter().map(|x| x.unwrap()).collect();
                Ok(PyArray1::from_vec(py, out).into_any())
            } else {
                let list = PyList::empty(py);
                for x in v {
                    list.append(x)?;
                }
                Ok(list.into_any())
            }
        }
        ColData::Str(v) => {
            let list = PyList::empty(py);
            for x in v {
                list.append(x)?;
            }
            Ok(list.into_any())
        }
    }
}

fn crater_table_to_py<'py>(py: Python<'py>, table: CraterTable) -> PyResult<Bound<'py, PyTuple>> {
    let ids = PyArray1::from_vec(py, table.ids);
    let dict = PyDict::new(py);
    for (k, col) in table.columns {
        dict.set_item(k, col_data_to_py(py, col)?)?;
    }
    PyTuple::new(py, [ids.into_any(), dict.into_any()])
}

struct StandardCraterTypes {
    crater_fixed: Py<PyAny>,
    basicmoon_fixed: Py<PyAny>,
    crater_var: Py<PyAny>,
    morph_var: Py<PyAny>,
    crater_as_dict: Py<PyAny>,
    morph_crater_as_dict: Py<PyAny>,
}

static STD_CRATER_TYPES: PyOnceLock<StandardCraterTypes> = PyOnceLock::new();

fn get_standard_crater_types(py: Python<'_>) -> PyResult<&'static StandardCraterTypes> {
    STD_CRATER_TYPES.get_or_try_init(py, || {
        let crater_mod = py.import("cratermaker.components.crater")?;
        let morph_mod = py.import("cratermaker.components.morphology")?;
        let bm_mod = py.import("cratermaker.components.morphology.basicmoon")?;

        let crater_cls = crater_mod.getattr("Crater")?;
        let morph_crater_cls = morph_mod.getattr("MorphologyCrater")?;

        Ok(StandardCraterTypes {
            crater_fixed: crater_mod.getattr("CraterFixed")?.unbind(),
            basicmoon_fixed: bm_mod.getattr("BasicMoonCraterFixed")?.unbind(),
            crater_var: crater_mod.getattr("CraterVariable")?.unbind(),
            morph_var: morph_mod.getattr("MorphologyCraterVariable")?.unbind(),
            crater_as_dict: crater_cls.getattr("as_dict")?.unbind(),
            morph_crater_as_dict: morph_crater_cls.getattr("as_dict")?.unbind(),
        })
    })
}

#[derive(Default)]
struct LazyF64Col {
    data: Option<Vec<Option<f64>>>,
}

impl LazyF64Col {
    #[inline]
    fn put_f64(&mut self, row: usize, n: usize, val: f64) {
        let vec = self.data.get_or_insert_with(|| vec![None; n]);
        if !val.is_nan() {
            vec[row] = Some(val);
        }
    }

    #[inline]
    fn put_opt_f64(&mut self, row: usize, n: usize, val: Option<f64>) {
        if let Some(f) = val {
            self.put_f64(row, n, f);
        }
    }

    #[inline]
    fn put_attr(&mut self, row: usize, n: usize, obj: &Bound<'_, PyAny>) -> PyResult<()> {
        if !obj.is_none() {
            self.put_f64(row, n, obj.extract::<f64>()?);
        }
        Ok(())
    }

    fn insert_into(self, cols: &mut BTreeMap<String, ColData>, name: &str) {
        if let Some(v) = self.data {
            cols.insert(name.to_string(), ColData::F64(v));
        }
    }
}

#[derive(Default)]
enum LazyIntCol {
    #[default]
    Empty,
    I64(Vec<Option<i64>>),
    U64(Vec<Option<u64>>),
}

impl LazyIntCol {
    #[inline]
    fn put_attr(&mut self, row: usize, n: usize, obj: &Bound<'_, PyAny>) -> PyResult<bool> {
        if obj.is_none() {
            return Ok(true);
        }
        if let Ok(iv) = obj.extract::<i64>() {
            match self {
                LazyIntCol::Empty => {
                    let mut v = vec![None; n];
                    v[row] = Some(iv);
                    *self = LazyIntCol::I64(v);
                }
                LazyIntCol::I64(v) => v[row] = Some(iv),
                LazyIntCol::U64(v) => {
                    if iv < 0 {
                        return Ok(false);
                    }
                    v[row] = Some(iv as u64);
                }
            }
            Ok(true)
        } else if let Ok(uv) = obj.extract::<u64>() {
            match self {
                LazyIntCol::Empty => {
                    let mut v = vec![None; n];
                    v[row] = Some(uv);
                    *self = LazyIntCol::U64(v);
                }
                LazyIntCol::I64(prev) => {
                    if prev.iter().flatten().any(|&x| x < 0) {
                        return Ok(false);
                    }
                    let mut v: Vec<Option<u64>> =
                        prev.iter().map(|x| x.map(|k| k as u64)).collect();
                    v[row] = Some(uv);
                    *self = LazyIntCol::U64(v);
                }
                LazyIntCol::U64(v) => v[row] = Some(uv),
            }
            Ok(true)
        } else {
            Ok(false)
        }
    }

    fn insert_into(self, cols: &mut BTreeMap<String, ColData>, name: &str) {
        match self {
            LazyIntCol::Empty => {}
            LazyIntCol::I64(v) => {
                cols.insert(name.to_string(), ColData::I64(v));
            }
            LazyIntCol::U64(v) => {
                cols.insert(name.to_string(), ColData::U64(v));
            }
        }
    }
}

#[derive(Default)]
struct LazyBoolCol {
    data: Option<Vec<Option<bool>>>,
}

impl LazyBoolCol {
    #[inline]
    fn put_attr(&mut self, row: usize, n: usize, obj: &Bound<'_, PyAny>) -> PyResult<()> {
        if !obj.is_none() {
            let b: bool = obj.extract()?;
            self.data.get_or_insert_with(|| vec![None; n])[row] = Some(b);
        }
        Ok(())
    }

    fn insert_into(self, cols: &mut BTreeMap<String, ColData>, name: &str) {
        if let Some(v) = self.data {
            cols.insert(name.to_string(), ColData::Bool(v));
        }
    }
}

#[derive(Default)]
struct LazyStrCol {
    data: Option<Vec<Option<String>>>,
}

impl LazyStrCol {
    #[inline]
    fn put_attr(&mut self, row: usize, n: usize, obj: &Bound<'_, PyAny>) -> PyResult<()> {
        if !obj.is_none() {
            let s: String = obj.extract()?;
            if !s.is_empty() {
                self.data.get_or_insert_with(|| vec![None; n])[row] = Some(s);
            }
        }
        Ok(())
    }

    fn insert_into(self, cols: &mut BTreeMap<String, ColData>, name: &str) {
        if let Some(v) = self.data {
            cols.insert(name.to_string(), ColData::Str(v));
        }
    }
}

struct CraterRowParts<'py> {
    id: u64,
    fixed: Bound<'py, PyAny>,
    is_bm_fixed: bool,
    var: Bound<'py, PyAny>,
    is_morph_var: bool,
}

/// Directly extract a sorted [`CraterTable`] from a `dict[int, Crater]` or `Sequence[Crater]`
/// by reading `_fixed` C-slots and `_var` attributes without calling `c.as_dict()` or constructing
/// an `xarray.Dataset`.
///
/// Returns `Ok(None)` when a custom user `Crater` / `CraterFixed` / `CraterVariable` subclass
/// overrides the standard schema, signaling the caller to fall back to `_xarray_to_table(to_xarray(...))`.
fn try_craters_to_table<'py>(
    py: Python<'py>,
    craters_obj: &Bound<'py, PyAny>,
) -> PyResult<Option<CraterTable>> {
    if let Ok(batch) = craters_obj.extract::<PyRef<'_, crate::simulation::PyEmplacedBatch>>() {
        let items = std::sync::Arc::clone(&batch.items);
        drop(batch);
        if items.is_empty() {
            return Ok(Some(CraterTable::default()));
        }
        return Ok(Some(py.detach(|| {
            cratermaker_core::simulation::emplaced_to_crater_table(&items)
        })));
    }

    let items: Vec<Bound<'py, PyAny>> = if let Ok(dict) = craters_obj.cast::<PyDict>() {
        if dict.is_empty() {
            return Ok(Some(CraterTable::default()));
        }
        let mut v = Vec::with_capacity(dict.len());
        for (_, val) in dict.iter() {
            v.push(val);
        }
        v
    } else if let Ok(seq) = craters_obj.cast::<PySequence>() {
        let len = seq.len()?;
        if len == 0 {
            return Ok(Some(CraterTable::default()));
        }
        let mut v = Vec::with_capacity(len);
        for i in 0..len {
            v.push(seq.get_item(i)?);
        }
        v
    } else {
        let iter = craters_obj.try_iter()?;
        let mut v = Vec::new();
        for item in iter {
            v.push(item?);
        }
        if v.is_empty() {
            return Ok(Some(CraterTable::default()));
        }
        v
    };

    let std_types = get_standard_crater_types(py)?;
    let crater_fixed_ptr = std_types.crater_fixed.as_ptr() as usize;
    let bm_fixed_ptr = std_types.basicmoon_fixed.as_ptr() as usize;
    let crater_var_ptr = std_types.crater_var.as_ptr() as usize;
    let morph_var_ptr = std_types.morph_var.as_ptr() as usize;
    let crater_as_dict = std_types.crater_as_dict.bind(py);
    let morph_crater_as_dict = std_types.morph_crater_as_dict.bind(py);

    let s_fixed = intern!(py, "_fixed");
    let s_var = intern!(py, "_var");
    let s_as_dict = intern!(py, "as_dict");
    let s_id = intern!(py, "id");
    let s_ray_target = intern!(py, "ray_target");

    let n = items.len();
    let mut verified_crater_types: Vec<usize> = Vec::with_capacity(2);
    let mut rows: Vec<CraterRowParts<'py>> = Vec::with_capacity(n);

    for item in items {
        let c_type_ptr = item.get_type_ptr() as usize;
        if !verified_crater_types.contains(&c_type_ptr) {
            let Ok(as_dict_fn) = item.get_type().getattr(s_as_dict) else {
                return Ok(None);
            };
            if !as_dict_fn.is(crater_as_dict) && !as_dict_fn.is(morph_crater_as_dict) {
                return Ok(None);
            }
            verified_crater_types.push(c_type_ptr);
        }

        let (Ok(fixed), Ok(var)) = (item.getattr(s_fixed), item.getattr(s_var)) else {
            return Ok(None);
        };
        let fixed_type_ptr = fixed.get_type_ptr() as usize;
        let is_bm_fixed = if fixed_type_ptr == bm_fixed_ptr {
            true
        } else if fixed_type_ptr == crater_fixed_ptr {
            false
        } else {
            return Ok(None);
        };

        let var_type_ptr = var.get_type_ptr() as usize;
        let is_morph_var = if var_type_ptr == morph_var_ptr {
            true
        } else if var_type_ptr == crater_var_ptr {
            false
        } else {
            return Ok(None);
        };

        if !fixed.getattr(s_ray_target)?.is_none() {
            return Ok(None);
        }

        let id: u64 = fixed.getattr(s_id)?.extract()?;
        rows.push(CraterRowParts {
            id,
            fixed,
            is_bm_fixed,
            var,
            is_morph_var,
        });
    }

    rows.sort_by_key(|r| r.id);
    let ids: Vec<u64> = rows.iter().map(|r| r.id).collect();

    // Interned attribute names (resolved once per call)
    let s_semimajor = intern!(py, "semimajor_axis");
    let s_semiminor = intern!(py, "semiminor_axis");
    let s_orientation = intern!(py, "orientation");
    let s_trans_diam = intern!(py, "transient_diameter");
    let s_proj_diam = intern!(py, "projectile_diameter");
    let s_proj_vel = intern!(py, "projectile_velocity");
    let s_proj_angle = intern!(py, "projectile_angle");
    let s_proj_mass = intern!(py, "projectile_mass");
    let s_location = intern!(py, "location");
    let s_morph_type = intern!(py, "morphology_type");
    let s_time = intern!(py, "time");
    let s_ray_rot = intern!(py, "ray_rotation");
    let s_radius = intern!(py, "radius");
    let s_diameter = intern!(py, "diameter");
    let s_trans_rad = intern!(py, "transient_radius");
    let s_proj_rad = intern!(py, "projectile_radius");
    let s_proj_dens = intern!(py, "projectile_density");
    let s_proj_vvel = intern!(py, "projectile_vertical_velocity");
    let s_proj_dir = intern!(py, "projectile_direction");

    let s_rim_height = intern!(py, "rim_height");
    let s_floor_elev = intern!(py, "floor_elevation");
    let s_floor_rad = intern!(py, "floor_radius");
    let s_wall_curv = intern!(py, "wall_curvature");
    let s_floor_blend = intern!(py, "floor_blend");
    let s_rim_width = intern!(py, "rim_width");
    let s_ejprofile = intern!(py, "ejprofile");
    let s_peak_height = intern!(py, "peak_height");
    let s_peak_width = intern!(py, "peak_width");
    let s_peak_ring_rad = intern!(py, "peak_ring_radius");
    let s_peak_cdist = intern!(py, "peak_center_distance");
    let s_peak_cbear = intern!(py, "peak_center_bearing");
    let s_peak_elong = intern!(py, "peak_elongation");
    let s_peak_ebear = intern!(py, "peak_elongation_bearing");
    let s_peak_seed = intern!(py, "peak_seed");
    let s_floor_tilt = intern!(py, "floor_tilt");
    let s_floor_tbear = intern!(py, "floor_tilt_bearing");
    let s_hfield_seed = intern!(py, "hfield_seed");
    let s_ray_seed = intern!(py, "ray_seed");
    let s_scarp_rad = intern!(py, "scarp_radius");
    let s_scarp_height = intern!(py, "scarp_height");
    let s_scarp_width = intern!(py, "scarp_width");

    let s_m_orient = intern!(py, "_measured_orientation");
    let s_m_loc = intern!(py, "_measured_location");
    let s_m_rim = intern!(py, "_measured_rim_height");
    let s_m_floor = intern!(py, "_measured_floor_elevation");
    let s_deg_state = intern!(py, "_degradation_state");
    let s_m_semi_a = intern!(py, "_measured_semimajor_axis");
    let s_m_semi_b = intern!(py, "_measured_semiminor_axis");
    let s_prod_time = intern!(py, "_production_time");
    let s_prod_nd = intern!(py, "_production_ND");
    let s_name = intern!(py, "_name");
    let s_prod_seq = intern!(py, "_production_sequence");

    let s_face_index = intern!(py, "_face_index");
    let s_ejecta_rmax = intern!(py, "_ejecta_rmax");
    let s_emplaceable = intern!(py, "_emplaceable");
    let s_frac_ejrim = intern!(py, "_frac_ejrim");

    // Lazy column accumulators
    let mut c_semimajor = LazyF64Col::default();
    let mut c_semiminor = LazyF64Col::default();
    let mut c_orientation = LazyF64Col::default();
    let mut c_trans_diam = LazyF64Col::default();
    let mut c_proj_diam = LazyF64Col::default();
    let mut c_proj_vel = LazyF64Col::default();
    let mut c_proj_angle = LazyF64Col::default();
    let mut c_proj_mass = LazyF64Col::default();
    let mut c_lon = LazyF64Col::default();
    let mut c_lat = LazyF64Col::default();
    let mut c_morph_type = LazyStrCol::default();
    let mut c_time = LazyF64Col::default();
    let mut c_ray_rot = LazyF64Col::default();
    let mut c_radius = LazyF64Col::default();
    let mut c_diameter = LazyF64Col::default();
    let mut c_trans_rad = LazyF64Col::default();
    let mut c_proj_rad = LazyF64Col::default();
    let mut c_proj_dens = LazyF64Col::default();
    let mut c_proj_vvel = LazyF64Col::default();
    let mut c_proj_dir = LazyF64Col::default();

    let mut c_rim_height = LazyF64Col::default();
    let mut c_floor_elev = LazyF64Col::default();
    let mut c_floor_rad = LazyF64Col::default();
    let mut c_wall_curv = LazyF64Col::default();
    let mut c_floor_blend = LazyF64Col::default();
    let mut c_rim_width = LazyF64Col::default();
    let mut c_ejprofile = LazyF64Col::default();
    let mut c_peak_height = LazyF64Col::default();
    let mut c_peak_width = LazyF64Col::default();
    let mut c_peak_ring_rad = LazyF64Col::default();
    let mut c_peak_cdist = LazyF64Col::default();
    let mut c_peak_cbear = LazyF64Col::default();
    let mut c_peak_elong = LazyF64Col::default();
    let mut c_peak_ebear = LazyF64Col::default();
    let mut c_peak_seed = LazyIntCol::default();
    let mut c_floor_tilt = LazyF64Col::default();
    let mut c_floor_tbear = LazyF64Col::default();
    let mut c_hfield_seed = LazyIntCol::default();
    let mut c_ray_seed = LazyIntCol::default();
    let mut c_scarp_rad = LazyF64Col::default();
    let mut c_scarp_height = LazyF64Col::default();
    let mut c_scarp_width = LazyF64Col::default();

    let mut c_m_orient = LazyF64Col::default();
    let mut c_m_lon = LazyF64Col::default();
    let mut c_m_lat = LazyF64Col::default();
    let mut c_m_rim = LazyF64Col::default();
    let mut c_m_floor = LazyF64Col::default();
    let mut c_deg_state = LazyF64Col::default();
    let mut c_m_diam = LazyF64Col::default();
    let mut c_m_semi_a = LazyF64Col::default();
    let mut c_m_semi_b = LazyF64Col::default();
    let mut c_prod_time = LazyF64Col::default();
    let mut c_prod_t_sd = LazyF64Col::default();
    let mut c_prod_d = LazyF64Col::default();
    let mut c_prod_n = LazyF64Col::default();
    let mut c_prod_n_sd = LazyF64Col::default();
    let mut c_name = LazyStrCol::default();
    let mut c_prod_seq = LazyIntCol::default();

    let mut c_face_index = LazyIntCol::default();
    let mut c_ejecta_rmax = LazyF64Col::default();
    let mut c_emplaceable = LazyBoolCol::default();
    let mut c_frac_ejrim = LazyF64Col::default();

    for (i, row) in rows.iter().enumerate() {
        let fx = &row.fixed;
        c_semimajor.put_attr(i, n, &fx.getattr(s_semimajor)?)?;
        c_semiminor.put_attr(i, n, &fx.getattr(s_semiminor)?)?;
        c_orientation.put_attr(i, n, &fx.getattr(s_orientation)?)?;
        c_trans_diam.put_attr(i, n, &fx.getattr(s_trans_diam)?)?;
        c_proj_diam.put_attr(i, n, &fx.getattr(s_proj_diam)?)?;
        c_proj_vel.put_attr(i, n, &fx.getattr(s_proj_vel)?)?;
        c_proj_angle.put_attr(i, n, &fx.getattr(s_proj_angle)?)?;
        c_proj_mass.put_attr(i, n, &fx.getattr(s_proj_mass)?)?;

        let loc_obj = fx.getattr(s_location)?;
        if !loc_obj.is_none() {
            let (lon_v, lat_v): (Option<f64>, Option<f64>) = loc_obj.extract()?;
            c_lon.put_opt_f64(i, n, lon_v);
            c_lat.put_opt_f64(i, n, lat_v);
        }

        c_morph_type.put_attr(i, n, &fx.getattr(s_morph_type)?)?;
        c_time.put_attr(i, n, &fx.getattr(s_time)?)?;
        c_ray_rot.put_attr(i, n, &fx.getattr(s_ray_rot)?)?;
        c_radius.put_attr(i, n, &fx.getattr(s_radius)?)?;
        c_diameter.put_attr(i, n, &fx.getattr(s_diameter)?)?;
        c_trans_rad.put_attr(i, n, &fx.getattr(s_trans_rad)?)?;
        c_proj_rad.put_attr(i, n, &fx.getattr(s_proj_rad)?)?;
        c_proj_dens.put_attr(i, n, &fx.getattr(s_proj_dens)?)?;
        c_proj_vvel.put_attr(i, n, &fx.getattr(s_proj_vvel)?)?;
        c_proj_dir.put_attr(i, n, &fx.getattr(s_proj_dir)?)?;

        if row.is_bm_fixed {
            c_rim_height.put_attr(i, n, &fx.getattr(s_rim_height)?)?;
            c_floor_elev.put_attr(i, n, &fx.getattr(s_floor_elev)?)?;
            c_floor_rad.put_attr(i, n, &fx.getattr(s_floor_rad)?)?;
            c_wall_curv.put_attr(i, n, &fx.getattr(s_wall_curv)?)?;
            c_floor_blend.put_attr(i, n, &fx.getattr(s_floor_blend)?)?;
            c_rim_width.put_attr(i, n, &fx.getattr(s_rim_width)?)?;
            c_ejprofile.put_attr(i, n, &fx.getattr(s_ejprofile)?)?;
            c_peak_height.put_attr(i, n, &fx.getattr(s_peak_height)?)?;
            c_peak_width.put_attr(i, n, &fx.getattr(s_peak_width)?)?;
            c_peak_ring_rad.put_attr(i, n, &fx.getattr(s_peak_ring_rad)?)?;
            c_peak_cdist.put_attr(i, n, &fx.getattr(s_peak_cdist)?)?;
            c_peak_cbear.put_attr(i, n, &fx.getattr(s_peak_cbear)?)?;
            c_peak_elong.put_attr(i, n, &fx.getattr(s_peak_elong)?)?;
            c_peak_ebear.put_attr(i, n, &fx.getattr(s_peak_ebear)?)?;
            if !c_peak_seed.put_attr(i, n, &fx.getattr(s_peak_seed)?)? {
                return Ok(None);
            }
            c_floor_tilt.put_attr(i, n, &fx.getattr(s_floor_tilt)?)?;
            c_floor_tbear.put_attr(i, n, &fx.getattr(s_floor_tbear)?)?;
            if !c_hfield_seed.put_attr(i, n, &fx.getattr(s_hfield_seed)?)? {
                return Ok(None);
            }
            if !c_ray_seed.put_attr(i, n, &fx.getattr(s_ray_seed)?)? {
                return Ok(None);
            }
            c_scarp_rad.put_attr(i, n, &fx.getattr(s_scarp_rad)?)?;
            c_scarp_height.put_attr(i, n, &fx.getattr(s_scarp_height)?)?;
            c_scarp_width.put_attr(i, n, &fx.getattr(s_scarp_width)?)?;
        }

        let vr = &row.var;
        c_m_orient.put_attr(i, n, &vr.getattr(s_m_orient)?)?;
        let mloc_obj = vr.getattr(s_m_loc)?;
        if !mloc_obj.is_none() {
            let (mlon_v, mlat_v): (Option<f64>, Option<f64>) = mloc_obj.extract()?;
            c_m_lon.put_opt_f64(i, n, mlon_v);
            c_m_lat.put_opt_f64(i, n, mlat_v);
        }
        c_m_rim.put_attr(i, n, &vr.getattr(s_m_rim)?)?;
        c_m_floor.put_attr(i, n, &vr.getattr(s_m_floor)?)?;
        c_deg_state.put_attr(i, n, &vr.getattr(s_deg_state)?)?;

        let ma_obj = vr.getattr(s_m_semi_a)?;
        if !ma_obj.is_none() {
            let a: f64 = ma_obj.extract()?;
            let mb_obj = vr.getattr(s_m_semi_b)?;
            if !mb_obj.is_none() {
                let b: f64 = mb_obj.extract()?;
                if a == b {
                    c_m_diam.put_f64(i, n, a * 2.0);
                } else {
                    c_m_semi_a.put_f64(i, n, a);
                    c_m_semi_b.put_f64(i, n, b);
                }
            } else {
                c_m_semi_a.put_f64(i, n, a);
            }
        }

        let pt_obj = vr.getattr(s_prod_time)?;
        if !pt_obj.is_none() {
            let seq = pt_obj.cast::<PySequence>()?;
            let len = seq.len()?;
            if len >= 1 {
                c_prod_time.put_attr(i, n, &seq.get_item(0)?)?;
            }
            if len >= 2 {
                c_prod_t_sd.put_attr(i, n, &seq.get_item(1)?)?;
            }
        }

        let pnd_obj = vr.getattr(s_prod_nd)?;
        if !pnd_obj.is_none() {
            let seq = pnd_obj.cast::<PySequence>()?;
            let len = seq.len()?;
            if len >= 1 {
                c_prod_d.put_attr(i, n, &seq.get_item(0)?)?;
            }
            if len >= 2 {
                c_prod_n.put_attr(i, n, &seq.get_item(1)?)?;
            }
            if len >= 3 {
                c_prod_n_sd.put_attr(i, n, &seq.get_item(2)?)?;
            }
        }

        c_name.put_attr(i, n, &vr.getattr(s_name)?)?;
        if !c_prod_seq.put_attr(i, n, &vr.getattr(s_prod_seq)?)? {
            return Ok(None);
        }

        if row.is_morph_var {
            if !c_face_index.put_attr(i, n, &vr.getattr(s_face_index)?)? {
                return Ok(None);
            }
            c_ejecta_rmax.put_attr(i, n, &vr.getattr(s_ejecta_rmax)?)?;
            c_emplaceable.put_attr(i, n, &vr.getattr(s_emplaceable)?)?;
            c_frac_ejrim.put_attr(i, n, &vr.getattr(s_frac_ejrim)?)?;
        }
    }

    let mut columns = BTreeMap::new();
    c_semimajor.insert_into(&mut columns, "semimajor_axis");
    c_semiminor.insert_into(&mut columns, "semiminor_axis");
    c_orientation.insert_into(&mut columns, "orientation");
    c_trans_diam.insert_into(&mut columns, "transient_diameter");
    c_proj_diam.insert_into(&mut columns, "projectile_diameter");
    c_proj_vel.insert_into(&mut columns, "projectile_velocity");
    c_proj_angle.insert_into(&mut columns, "projectile_angle");
    c_proj_mass.insert_into(&mut columns, "projectile_mass");
    c_lon.insert_into(&mut columns, "longitude");
    c_lat.insert_into(&mut columns, "latitude");
    c_morph_type.insert_into(&mut columns, "morphology_type");
    c_time.insert_into(&mut columns, "time");
    c_ray_rot.insert_into(&mut columns, "ray_rotation");
    c_radius.insert_into(&mut columns, "radius");
    c_diameter.insert_into(&mut columns, "diameter");
    c_trans_rad.insert_into(&mut columns, "transient_radius");
    c_proj_rad.insert_into(&mut columns, "projectile_radius");
    c_proj_dens.insert_into(&mut columns, "projectile_density");
    c_proj_vvel.insert_into(&mut columns, "projectile_vertical_velocity");
    c_proj_dir.insert_into(&mut columns, "projectile_direction");

    c_rim_height.insert_into(&mut columns, "rim_height");
    c_floor_elev.insert_into(&mut columns, "floor_elevation");
    c_floor_rad.insert_into(&mut columns, "floor_radius");
    c_wall_curv.insert_into(&mut columns, "wall_curvature");
    c_floor_blend.insert_into(&mut columns, "floor_blend");
    c_rim_width.insert_into(&mut columns, "rim_width");
    c_ejprofile.insert_into(&mut columns, "ejprofile");
    c_peak_height.insert_into(&mut columns, "peak_height");
    c_peak_width.insert_into(&mut columns, "peak_width");
    c_peak_ring_rad.insert_into(&mut columns, "peak_ring_radius");
    c_peak_cdist.insert_into(&mut columns, "peak_center_distance");
    c_peak_cbear.insert_into(&mut columns, "peak_center_bearing");
    c_peak_elong.insert_into(&mut columns, "peak_elongation");
    c_peak_ebear.insert_into(&mut columns, "peak_elongation_bearing");
    c_peak_seed.insert_into(&mut columns, "peak_seed");
    c_floor_tilt.insert_into(&mut columns, "floor_tilt");
    c_floor_tbear.insert_into(&mut columns, "floor_tilt_bearing");
    c_hfield_seed.insert_into(&mut columns, "hfield_seed");
    c_ray_seed.insert_into(&mut columns, "ray_seed");
    c_scarp_rad.insert_into(&mut columns, "scarp_radius");
    c_scarp_height.insert_into(&mut columns, "scarp_height");
    c_scarp_width.insert_into(&mut columns, "scarp_width");

    c_m_orient.insert_into(&mut columns, "measured_orientation");
    c_m_lon.insert_into(&mut columns, "measured_longitude");
    c_m_lat.insert_into(&mut columns, "measured_latitude");
    c_m_rim.insert_into(&mut columns, "measured_rim_height");
    c_m_floor.insert_into(&mut columns, "measured_floor_elevation");
    c_deg_state.insert_into(&mut columns, "degradation_state");
    c_m_diam.insert_into(&mut columns, "measured_diameter");
    c_m_semi_a.insert_into(&mut columns, "measured_semimajor_axis");
    c_m_semi_b.insert_into(&mut columns, "measured_semiminor_axis");
    c_prod_time.insert_into(&mut columns, "production_time");
    c_prod_t_sd.insert_into(&mut columns, "production_time_stdev");
    c_prod_d.insert_into(&mut columns, "production_D");
    c_prod_n.insert_into(&mut columns, "production_N");
    c_prod_n_sd.insert_into(&mut columns, "production_N_stdev");
    c_name.insert_into(&mut columns, "name");
    c_prod_seq.insert_into(&mut columns, "production_sequence");

    c_face_index.insert_into(&mut columns, "face_index");
    c_ejecta_rmax.insert_into(&mut columns, "ejecta_rmax");
    c_emplaceable.insert_into(&mut columns, "emplaceable");
    c_frac_ejrim.insert_into(&mut columns, "frac_ejrim");

    Ok(Some(CraterTable { ids, columns }))
}

/// Convert a Python `dict[int, Crater]` or `Sequence[Crater]` directly into a `(ids, columns)` table
/// without calling `Crater.as_dict` or building an `xarray.Dataset`.
/// Returns `None` if `craters` is empty or contains a custom user `Crater` subclass overriding `as_dict`.
#[pyfunction]
pub fn craters_to_table<'py>(
    py: Python<'py>,
    craters: &Bound<'py, PyAny>,
) -> PyResult<Option<Bound<'py, PyTuple>>> {
    let Some(tbl) = try_craters_to_table(py, craters)? else {
        return Ok(None);
    };
    if tbl.is_empty() {
        return Ok(None);
    }
    Ok(Some(crater_table_to_py(py, tbl)?))
}

/// Pure-Rust Apache Parquet sharded store for Cratermaker `Counting` data.
#[pyclass(
    name = "CountingStore",
    module = "cratermaker.bindings.counting_bindings"
)]
pub struct PyCountingStore {
    inner: CountingStore,
}

#[pymethods]
impl PyCountingStore {
    /// Open or create a sharded Parquet counting store at `store_dir`.
    #[new]
    #[pyo3(signature = (store_dir, shard_size=Some(DEFAULT_SHARD_SIZE)))]
    pub fn new(py: Python<'_>, store_dir: String, shard_size: Option<usize>) -> PyResult<Self> {
        let inner = py
            .detach(|| CountingStore::open_or_create(&store_dir, shard_size))
            .map_err(to_py_err)?;
        Ok(Self { inner })
    }

    /// Persist observed and/or emplaced crater tables for `interval`.
    #[pyo3(signature = (interval, observed=None, emplaced=None, time_variables=None, flush=true))]
    pub fn save_interval(
        &mut self,
        py: Python<'_>,
        interval: i64,
        observed: Option<&Bound<'_, PyAny>>,
        emplaced: Option<&Bound<'_, PyAny>>,
        time_variables: Option<&Bound<'_, PyDict>>,
        flush: bool,
    ) -> PyResult<()> {
        let obs_tbl = match observed {
            Some(o) if !o.is_none() => Some(py_to_crater_table(o)?),
            _ => None,
        };
        let emp_tbl = match emplaced {
            Some(e) if !e.is_none() => Some(py_to_crater_table(e)?),
            _ => None,
        };
        let tv_map = extract_time_variables(time_variables)?;
        let inner = &mut self.inner;
        py.detach(|| {
            inner.save_interval(interval, obs_tbl.as_ref(), emp_tbl.as_ref(), &tv_map, flush)
        })
        .map_err(to_py_err)
    }

    /// Persist observed and/or emplaced Python `Crater` collections directly to Parquet without
    /// calling `Crater.as_dict` or constructing temporary `xarray.Dataset` objects.
    ///
    /// Returns `Ok(true)` when persisted directly, or `Ok(false)` when a custom user `Crater`
    /// subclass overrides the standard schema (allowing Python to fall back to `to_xarray`).
    #[pyo3(signature = (interval, observed=None, emplaced=None, time_variables=None, flush=true))]
    pub fn save_craters_interval(
        &mut self,
        py: Python<'_>,
        interval: i64,
        observed: Option<&Bound<'_, PyAny>>,
        emplaced: Option<&Bound<'_, PyAny>>,
        time_variables: Option<&Bound<'_, PyDict>>,
        flush: bool,
    ) -> PyResult<bool> {
        let obs_tbl = match observed {
            Some(o) if !o.is_none() => match try_craters_to_table(py, o)? {
                Some(t) if !t.is_empty() => Some(t),
                Some(_) => None,
                None => return Ok(false),
            },
            _ => None,
        };
        let emp_tbl = match emplaced {
            Some(e) if !e.is_none() => match try_craters_to_table(py, e)? {
                Some(t) if !t.is_empty() => Some(t),
                Some(_) => None,
                None => return Ok(false),
            },
            _ => None,
        };
        if obs_tbl.is_none() && emp_tbl.is_none() {
            return Ok(true);
        }
        let tv_map = extract_time_variables(time_variables)?;
        let inner = &mut self.inner;
        py.detach(|| {
            inner.save_interval(interval, obs_tbl.as_ref(), emp_tbl.as_ref(), &tv_map, flush)
        })
        .map_err(to_py_err)?;
        Ok(true)
    }

    /// Flush any buffered shard data and manifest updates to disk.
    pub fn flush(&mut self, py: Python<'_>) -> PyResult<()> {
        let inner = &mut self.inner;
        py.detach(|| inner.flush()).map_err(to_py_err)
    }

    /// Load the `(ids, columns)` observed crater table for `interval`, optionally projecting `columns`.
    #[pyo3(signature = (interval, columns=None))]
    pub fn load_observed<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
        columns: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let inner = &self.inner;
        let cols_ref = columns.as_deref();
        let tbl = py
            .detach(|| inner.load_observed_columns(interval, cols_ref))
            .map_err(to_py_err)?;
        crater_table_to_py(py, tbl)
    }

    /// Load the `(ids, columns)` emplaced crater table for `interval`, optionally projecting `columns`.
    #[pyo3(signature = (interval, columns=None))]
    pub fn load_emplaced<'py>(
        &self,
        py: Python<'py>,
        interval: i64,
        columns: Option<Vec<String>>,
    ) -> PyResult<Bound<'py, PyTuple>> {
        let inner = &self.inner;
        let cols_ref = columns.as_deref();
        let tbl = py
            .detach(|| inner.load_emplaced_columns(interval, cols_ref))
            .map_err(to_py_err)?;
        crater_table_to_py(py, tbl)
    }

    /// Return `(observed_intervals, emplaced_intervals)` currently saved in the store.
    pub fn get_saved_interval_numbers(&self) -> (Vec<i64>, Vec<i64>) {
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

    /// Delete all saved counting records at or after `interval`.
    pub fn truncate_from(&mut self, py: Python<'_>, interval: i64) -> PyResult<()> {
        let inner = &mut self.inner;
        py.detach(|| inner.truncate_from(interval))
            .map_err(to_py_err)
    }
}
