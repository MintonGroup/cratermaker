pub mod storage;

use crate::ArrayResult;
use crate::crater::Crater;
use crate::surface::{LocalSurfaceView, fit_reference_plane};
use numpy::ndarray::prelude::*;
use rayon::prelude::*;
use std::cell::RefCell;
use std::collections::{HashMap, HashSet, VecDeque};
use std::f64::consts::{FRAC_PI_2, PI, TAU};

const N_RIM_SECTORS: usize = 12;
const RIM_RADIUS_MIN_BASE: f64 = 0.90;
const RIM_RADIUS_MAX_BASE: f64 = 1.25;
const RIM_SECTOR_QUANTILE: f64 = 0.90;
const SIMPLE_FLOOR_RADIUS_BASE: f64 = 0.20;
const SIMPLE_FLOOR_QUANTILE: f64 = 0.25;
const NONSIMPLE_FLOOR_RADIUS_BASE: f64 = 0.52;
const NONSIMPLE_FLOOR_QUANTILE: f64 = 0.20;
const REFERENCE_RADIUS_RATIO: f64 = 2.0;

/// Minimal region view required for single-crater rim and floor measurements on an extracted `LocalSurface`,
/// avoiding construction of local connectivity matrices or node/edge arrays.
pub struct CountingRegionView<'a> {
    pub pix: f64,
    pub face_area: ArrayView1<'a, f64>,
    pub face_elevation: ArrayView1<'a, f64>,
    pub face_distance: ArrayView1<'a, f64>,
    pub face_bearing: ArrayView1<'a, f64>,
    pub face_proj_x: Option<ArrayView1<'a, f64>>,
    pub face_proj_y: Option<ArrayView1<'a, f64>>,
    pub crater_id: Option<ArrayView2<'a, u64>>,
    pub desloped_face_elevation: Option<ArrayView1<'a, f64>>,
}

/// Summary parameters of an observed crater needed by batch `tally_measure_craters`.
#[derive(Clone, Copy, Debug)]
pub struct TallyCraterInput {
    pub id: u64,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub measured_radius: f64,
    pub is_simple: bool,
}

/// Result of measuring a single crater in `tally_measure_craters`.
#[derive(Clone, Copy, Debug)]
pub struct TallyCraterMeasurement {
    pub evaluated: bool,
    pub has_tags: bool,
    pub rim_height: f64,
    pub floor_elevation: f64,
}

#[inline]
fn positive_mod(x: f64, m: f64) -> f64 {
    ((x % m) + m) % m
}

/// Linear-interpolated quantile in `[0, 1]` matching `numpy.percentile(..., method="linear")`.
/// Reorders `vals` in place; `vals` must be non-empty and contain no NaNs.
fn percentile_in_place(vals: &mut [f64], q: f64) -> f64 {
    debug_assert!(!vals.is_empty());
    if vals.len() == 1 {
        return vals[0];
    }
    vals.sort_unstable_by(|a, b| a.total_cmp(b));
    let pos = q.clamp(0.0, 1.0) * (vals.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    if lo == hi {
        vals[lo]
    } else {
        let frac = pos - lo as f64;
        vals[lo] * (1.0 - frac) + vals[hi] * frac
    }
}

/// Computes `(rim_height, floor_elevation)` from desloped elevations, radial distances, and bearings (radians in `[0, 2π)`)
/// on the faces tagged with a crater's ID.
pub fn measure_rim_and_floor_tagged(
    desloped_elev: &[f64],
    distance: &[f64],
    bearing_rad: &[f64],
    local_pix: f64,
    measured_radius: f64,
    is_simple: bool,
) -> (Result<f64, &'static str>, Result<f64, &'static str>) {
    if !(measured_radius > 0.0) || !measured_radius.is_finite() {
        return (
            Err("invalid crater measured_radius"),
            Err("invalid crater measured_radius"),
        );
    }
    let n = desloped_elev.len();
    if n == 0 || distance.len() != n || bearing_rad.len() != n {
        return (
            Err("no valid tagged faces for crater"),
            Err("no valid tagged faces for crater"),
        );
    }

    let pix_norm = if local_pix > 0.0 && local_pix.is_finite() {
        local_pix / measured_radius
    } else {
        0.0
    };

    let r_rim_min = RIM_RADIUS_MIN_BASE.min(1.0 - 0.75 * pix_norm).max(0.50);
    let r_rim_max = RIM_RADIUS_MAX_BASE.max(1.0 + 1.25 * pix_norm);
    let r_floor_max = if is_simple {
        SIMPLE_FLOOR_RADIUS_BASE.max(1.35 * pix_norm)
    } else {
        NONSIMPLE_FLOOR_RADIUS_BASE.max(1.50 * pix_norm)
    };

    let mut sectors: [Vec<f64>; N_RIM_SECTORS] = std::array::from_fn(|_| Vec::new());
    let mut floor_vals: Vec<f64> = Vec::new();

    for i in 0..n {
        let z = desloped_elev[i];
        let d = distance[i];
        if !z.is_finite() || !d.is_finite() {
            continue;
        }
        let r_norm = d / measured_radius;
        if r_norm <= r_floor_max {
            floor_vals.push(z);
        }
        if r_norm >= r_rim_min && r_norm <= r_rim_max {
            let b = positive_mod(bearing_rad[i], TAU);
            let sec = if b.is_finite() {
                ((b / TAU) * (N_RIM_SECTORS as f64))
                    .floor()
                    .clamp(0.0, (N_RIM_SECTORS - 1) as f64) as usize
            } else {
                0
            };
            sectors[sec].push(z);
        }
    }

    let mut sector_crests: Vec<f64> = Vec::with_capacity(N_RIM_SECTORS);
    for sec_vals in &mut sectors {
        if !sec_vals.is_empty() {
            sector_crests.push(percentile_in_place(sec_vals, RIM_SECTOR_QUANTILE));
        }
    }
    let rim_res = if sector_crests.is_empty() {
        Err("no valid faces inside rim boundary")
    } else {
        Ok(percentile_in_place(&mut sector_crests, 0.50))
    };

    let floor_q = if is_simple {
        SIMPLE_FLOOR_QUANTILE
    } else {
        NONSIMPLE_FLOOR_QUANTILE
    };
    let floor_res = if floor_vals.is_empty() {
        Err("no valid faces inside floor boundary")
    } else {
        Ok(percentile_in_place(&mut floor_vals, floor_q))
    };

    (rim_res, floor_res)
}

pub fn mask_crater_faces(
    region: &LocalSurfaceView<'_>,
    crater: &Crater,
) -> Result<Array1<bool>, &'static str> {
    let ids = region.crater_id.as_ref().ok_or("crater_id required")?;
    let mask_vec: Vec<bool> = ids
        .axis_iter(Axis(0))
        .map(|row| row.iter().any(|&id| id == crater.id))
        .collect();
    Ok(Array1::from(mask_vec))
}

/// Measures `(rim_height, floor_elevation)` on a `CountingRegionView`.
/// If `desloped_face_elevation` is not pre-populated and `(face_proj_x, face_proj_y)` are available,
/// fits the robust reference plane within `2 * crater.measured_radius` on the fly.
pub fn measure_rim_and_floor_region(
    region: &CountingRegionView<'_>,
    crater: &Crater,
) -> (Result<f64, &'static str>, Result<f64, &'static str>) {
    let ids = match region.crater_id.as_ref() {
        Some(v) => v,
        None => return (Err("crater_id required"), Err("crater_id required")),
    };
    let n_face = region.face_elevation.len();
    if ids.nrows() != n_face
        || region.face_distance.len() != n_face
        || region.face_bearing.len() != n_face
    {
        return (
            Err("inconsistent region array lengths"),
            Err("inconsistent region array lengths"),
        );
    }

    let computed_desloped: Option<Vec<f64>> = if region.desloped_face_elevation.is_none() {
        if let (Some(px), Some(py)) = (region.face_proj_x, region.face_proj_y) {
            let ref_radius = REFERENCE_RADIUS_RATIO * crater.measured_radius;
            fit_reference_plane(
                px,
                py,
                region.face_elevation,
                region.face_distance,
                ref_radius,
            )
            .map(|(a, b, c)| {
                (0..n_face)
                    .map(|i| region.face_elevation[i] - (a * px[i] + b * py[i] + c))
                    .collect()
            })
        } else {
            None
        }
    } else {
        None
    };

    let mut z_tagged = Vec::new();
    let mut d_tagged = Vec::new();
    let mut b_tagged = Vec::new();
    let mut area_sum = 0.0;
    let mut area_cnt = 0usize;

    for f in 0..n_face {
        if ids.row(f).iter().any(|&id| id == crater.id) {
            let z = if let Some(desloped) = region.desloped_face_elevation {
                desloped[f]
            } else if let Some(ref desloped) = computed_desloped {
                desloped[f]
            } else {
                region.face_elevation[f]
            };
            z_tagged.push(z);
            d_tagged.push(region.face_distance[f]);
            b_tagged.push(region.face_bearing[f].to_radians());
            if f < region.face_area.len() {
                let a = region.face_area[f];
                if a > 0.0 && a.is_finite() {
                    area_sum += a;
                    area_cnt += 1;
                }
            }
        }
    }

    let local_pix = if area_cnt > 0 {
        (area_sum / area_cnt as f64).sqrt()
    } else {
        region.pix
    };
    let is_simple = crater.morphology_type == "simple";
    measure_rim_and_floor_tagged(
        &z_tagged,
        &d_tagged,
        &b_tagged,
        local_pix,
        crater.measured_radius,
        is_simple,
    )
}

pub fn measure_floor_elevation(
    region: &LocalSurfaceView<'_>,
    crater: &Crater,
) -> Result<f64, &'static str> {
    let face_bearing = region.face_bearing.ok_or("face_bearing required")?;
    let face_distance = region.face_distance.ok_or("face_distance required")?;
    let view = CountingRegionView {
        pix: region.pix,
        face_area: region.face_area,
        face_elevation: region.face_elevation,
        face_distance,
        face_bearing,
        face_proj_x: region.face_proj_x,
        face_proj_y: region.face_proj_y,
        crater_id: region.crater_id,
        desloped_face_elevation: region.desloped_face_elevation,
    };
    measure_rim_and_floor_region(&view, crater).1
}

pub fn measure_rim_height(
    region: &LocalSurfaceView<'_>,
    crater: &Crater,
) -> Result<f64, &'static str> {
    let face_bearing = region.face_bearing.ok_or("face_bearing required")?;
    let face_distance = region.face_distance.ok_or("face_distance required")?;
    let view = CountingRegionView {
        pix: region.pix,
        face_area: region.face_area,
        face_elevation: region.face_elevation,
        face_distance,
        face_bearing,
        face_proj_x: region.face_proj_x,
        face_proj_y: region.face_proj_y,
        crater_id: region.crater_id,
        desloped_face_elevation: region.desloped_face_elevation,
    };
    measure_rim_and_floor_region(&view, crater).0
}

thread_local! {
    /// Generation-stamped visited array over global face indices for per-crater BFS reference-plane expansion.
    static BFS_MARKS: RefCell<(Vec<u32>, u32)> = const { RefCell::new((Vec::new(), 0)) };
}

#[inline]
fn distance_bearing_proj(
    lon1: f64,
    lat1: f64,
    sin_lat1: f64,
    cos_lat1: f64,
    lon2_deg: f64,
    lat2_deg: f64,
    surface_radius: f64,
) -> (f64, f64, f64, f64) {
    let lon2 = lon2_deg.to_radians();
    let lat2 = lat2_deg.to_radians();
    let (sin_lat2, cos_lat2) = lat2.sin_cos();
    let dlon = positive_mod(lon2 - lon1 + PI, TAU) - PI;
    let dlat = lat2 - lat1;
    let a = (0.5 * dlat).sin().powi(2) + cos_lat1 * cos_lat2 * (0.5 * dlon).sin().powi(2);
    let dist = surface_radius * (2.0 * a.sqrt().min(1.0).asin());
    let (sin_dlon, cos_dlon) = dlon.sin_cos();
    let bx = sin_dlon * cos_lat2;
    let by = cos_lat1 * sin_lat2 - sin_lat1 * cos_lat2 * cos_dlon;
    let bearing_rad = positive_mod(bx.atan2(by), TAU);
    let (sin_b, cos_b) = bearing_rad.sin_cos();
    (dist, bearing_rad, dist * sin_b, dist * cos_b)
}

#[allow(clippy::too_many_arguments)]
fn measure_single_crater_global(
    crater: &TallyCraterInput,
    tagged_faces: &[usize],
    face_elevation: &[f64],
    face_area: &[f64],
    face_lon: &[f64],
    face_lat: &[f64],
    face_face: &[i64],
    ff_ncols: usize,
    n_face: usize,
    surface_radius: f64,
) -> (f64, f64) {
    if tagged_faces.is_empty() || !(crater.measured_radius > 0.0) {
        return (-f64::MAX, f64::MAX);
    }

    let lon1 = crater.lon_deg.to_radians();
    let lat1 = crater.lat_deg.to_radians();
    let (sin_lat1, cos_lat1) = lat1.sin_cos();

    let mut area_sum = 0.0;
    let mut area_cnt = 0usize;
    for &f in tagged_faces {
        let a = face_area[f];
        if a > 0.0 && a.is_finite() {
            area_sum += a;
            area_cnt += 1;
        }
    }
    let local_pix = if area_cnt > 0 {
        (area_sum / area_cnt as f64).sqrt()
    } else {
        0.0
    };

    let ref_radius = REFERENCE_RADIUS_RATIO * crater.measured_radius;
    let search_radius = ref_radius + 2.5 * local_pix;

    // Expand from tagged_faces across face_face connectivity to collect all faces within `ref_radius`.
    let mut tagged_dist = Vec::with_capacity(tagged_faces.len());
    let mut tagged_bearing = Vec::with_capacity(tagged_faces.len());
    let mut tagged_px = Vec::with_capacity(tagged_faces.len());
    let mut tagged_py = Vec::with_capacity(tagged_faces.len());
    let mut ref_points: Vec<(usize, f64, f64, f64, f64)> =
        Vec::with_capacity(tagged_faces.len() * 2);

    BFS_MARKS.with(|cell| {
        let mut guard = cell.borrow_mut();
        let (marks, gen_id) = &mut *guard;
        if marks.len() < n_face {
            marks.resize(n_face, 0);
        }
        if *gen_id == u32::MAX {
            marks.fill(0);
            *gen_id = 1;
        } else {
            *gen_id += 1;
        }
        let stamp = *gen_id;

        let mut queue: VecDeque<(usize, f64)> = VecDeque::with_capacity(tagged_faces.len() * 2);
        for &f in tagged_faces {
            let (dist, b_rad, px, py) = distance_bearing_proj(
                lon1,
                lat1,
                sin_lat1,
                cos_lat1,
                face_lon[f],
                face_lat[f],
                surface_radius,
            );
            tagged_dist.push(dist);
            tagged_bearing.push(b_rad);
            tagged_px.push(px);
            tagged_py.push(py);

            if marks[f] != stamp {
                marks[f] = stamp;
                queue.push_back((f, dist));
                if dist <= ref_radius {
                    ref_points.push((f, px, py, face_elevation[f], dist));
                }
            }
        }

        while let Some((curr_f, curr_dist)) = queue.pop_front() {
            let row_start = curr_f * ff_ncols;
            let row = &face_face[row_start..row_start + ff_ncols];
            for &nb_raw in row {
                if nb_raw < 0 {
                    continue;
                }
                let nb = nb_raw as usize;
                if nb >= n_face || marks[nb] == stamp {
                    continue;
                }
                marks[nb] = stamp;
                let (dist_nb, _, px_nb, py_nb) = distance_bearing_proj(
                    lon1,
                    lat1,
                    sin_lat1,
                    cos_lat1,
                    face_lon[nb],
                    face_lat[nb],
                    surface_radius,
                );
                if dist_nb <= ref_radius {
                    ref_points.push((nb, px_nb, py_nb, face_elevation[nb], dist_nb));
                }
                if dist_nb <= search_radius || dist_nb < curr_dist {
                    queue.push_back((nb, dist_nb));
                }
            }
        }
    });

    // Sort reference points by global face index so the robust plane fit sums in deterministic mesh order.
    ref_points.sort_unstable_by_key(|p| p.0);
    let plane = if ref_points.len() >= 5 {
        let xs = Array1::from_iter(ref_points.iter().map(|p| p.1));
        let ys = Array1::from_iter(ref_points.iter().map(|p| p.2));
        let zs = Array1::from_iter(ref_points.iter().map(|p| p.3));
        let ds = Array1::from_iter(ref_points.iter().map(|p| p.4));
        fit_reference_plane(xs.view(), ys.view(), zs.view(), ds.view(), ref_radius)
    } else {
        None
    };

    let desloped_tagged: Vec<f64> = match plane {
        Some((a, b, c)) => (0..tagged_faces.len())
            .map(|i| {
                let f = tagged_faces[i];
                face_elevation[f] - (a * tagged_px[i] + b * tagged_py[i] + c)
            })
            .collect(),
        None => tagged_faces.iter().map(|&f| face_elevation[f]).collect(),
    };

    let (rim_res, floor_res) = measure_rim_and_floor_tagged(
        &desloped_tagged,
        &tagged_dist,
        &tagged_bearing,
        local_pix,
        crater.measured_radius,
        crater.is_simple,
    );
    (rim_res.unwrap_or(-f64::MAX), floor_res.unwrap_or(f64::MAX))
}

/// Measures all observed craters in parallel directly from global surface arrays and `crater_id` tags,
/// without constructing Python `LocalSurface` objects or performing spatial tree queries.
#[allow(clippy::too_many_arguments)]
pub fn tally_measure_craters(
    craters: &[TallyCraterInput],
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_id: ArrayView2<'_, u64>,
    active_faces: Option<ArrayView1<'_, i64>>,
    tags_complete_in_active: bool,
    surface_radius: f64,
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>), String> {
    let n_face = face_elevation.len();
    if face_area.len() != n_face
        || face_lon.len() != n_face
        || face_lat.len() != n_face
        || face_face_connectivity.nrows() != n_face
        || crater_id.nrows() != n_face
    {
        return Err("global surface arrays must all have length n_face".to_string());
    }

    let elev_cow = face_elevation.as_standard_layout();
    let area_cow = face_area.as_standard_layout();
    let lon_cow = face_lon.as_standard_layout();
    let lat_cow = face_lat.as_standard_layout();
    let ff_cow = face_face_connectivity.as_standard_layout();
    let cid_cow = crater_id.as_standard_layout();

    let elev_slice = elev_cow.as_slice().ok_or("non-contiguous face_elevation")?;
    let area_slice = area_cow.as_slice().ok_or("non-contiguous face_area")?;
    let lon_slice = lon_cow.as_slice().ok_or("non-contiguous face_lon")?;
    let lat_slice = lat_cow.as_slice().ok_or("non-contiguous face_lat")?;
    let ff_slice = ff_cow
        .as_slice()
        .ok_or("non-contiguous face_face_connectivity")?;
    let cid_slice = cid_cow.as_slice().ok_or("non-contiguous crater_id")?;
    let ff_ncols = ff_cow.ncols();
    let n_layer = cid_cow.ncols();

    let n_craters = craters.len();
    let mut id_to_idx: HashMap<u64, usize> = HashMap::with_capacity(n_craters * 2);
    for (k, c) in craters.iter().enumerate() {
        id_to_idx.insert(c.id, k);
    }

    let mut tagged_faces: Vec<Vec<usize>> = vec![Vec::new(); n_craters];
    let mut orphan_set: HashSet<u64> = HashSet::new();
    let mut evaluated: Vec<bool> = vec![active_faces.is_none() || tags_complete_in_active; n_craters];

    if let Some(sub_faces) = active_faces {
        // First determine which craters and orphan IDs appear inside the requested subregion.
        let mut any_evaluated = false;
        for &f_raw in sub_faces.iter() {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(format!(
                    "active face index {f_raw} out of range [0, {n_face})"
                ));
            }
            let f = f_raw as usize;
            let row = &cid_slice[f * n_layer..(f + 1) * n_layer];
            for &id in row {
                if id == 0 {
                    continue;
                }
                if let Some(&k) = id_to_idx.get(&id) {
                    evaluated[k] = true;
                    any_evaluated = true;
                    if tags_complete_in_active && tagged_faces[k].last() != Some(&f) {
                        tagged_faces[k].push(f);
                    }
                } else {
                    orphan_set.insert(id);
                }
            }
        }
        // Gather full tagged footprints for evaluated craters when tags may also exist outside `sub_faces`.
        if any_evaluated && !tags_complete_in_active {
            for f in 0..n_face {
                let row = &cid_slice[f * n_layer..(f + 1) * n_layer];
                for &id in row {
                    if id == 0 {
                        continue;
                    }
                    if let Some(&k) = id_to_idx.get(&id)
                        && evaluated[k]
                        && tagged_faces[k].last() != Some(&f)
                    {
                        tagged_faces[k].push(f);
                    }
                }
            }
        }
    } else {
        for f in 0..n_face {
            let row = &cid_slice[f * n_layer..(f + 1) * n_layer];
            for &id in row {
                if id == 0 {
                    continue;
                }
                if let Some(&k) = id_to_idx.get(&id) {
                    if tagged_faces[k].last() != Some(&f) {
                        tagged_faces[k].push(f);
                    }
                } else {
                    orphan_set.insert(id);
                }
            }
        }
    }

    let measurements: Vec<TallyCraterMeasurement> = (0..n_craters)
        .into_par_iter()
        .map(|k| {
            let has_tags = !tagged_faces[k].is_empty();
            if !evaluated[k] || !has_tags {
                return TallyCraterMeasurement {
                    evaluated: evaluated[k],
                    has_tags,
                    rim_height: -f64::MAX,
                    floor_elevation: f64::MAX,
                };
            }
            let (rim_height, floor_elevation) = measure_single_crater_global(
                &craters[k],
                &tagged_faces[k],
                elev_slice,
                area_slice,
                lon_slice,
                lat_slice,
                ff_slice,
                ff_ncols,
                n_face,
                surface_radius,
            );
            TallyCraterMeasurement {
                evaluated: true,
                has_tags: true,
                rim_height,
                floor_elevation,
            }
        })
        .collect();

    let mut orphans: Vec<u64> = orphan_set.into_iter().collect();
    orphans.sort_unstable();
    Ok((measurements, orphans))
}

/// Ragged CSR variant of `tally_craters`: reads unlimited overlapping `crater_id` tags per face
/// directly from `(crater_id_offsets, crater_id_values)` CSR slices.
#[allow(clippy::too_many_arguments)]
pub fn tally_craters_ragged(
    craters: &[TallyCraterInput],
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_id_offsets: &[u64],
    crater_id_values: &[u64],
    surface_radius: f64,
    active_faces: Option<ArrayView1<'_, i64>>,
    tags_complete_in_active: bool,
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>), String> {
    let n_face = face_elevation.len();
    if face_area.len() != n_face
        || face_lon.len() != n_face
        || face_lat.len() != n_face
        || face_face_connectivity.nrows() != n_face
        || crater_id_offsets.len() != n_face + 1
    {
        return Err("global surface arrays must all match n_face".to_string());
    }

    let elev_cow = face_elevation.as_standard_layout();
    let area_cow = face_area.as_standard_layout();
    let lon_cow = face_lon.as_standard_layout();
    let lat_cow = face_lat.as_standard_layout();
    let ff_cow = face_face_connectivity.as_standard_layout();

    let elev_slice = elev_cow.as_slice().ok_or("non-contiguous face_elevation")?;
    let area_slice = area_cow.as_slice().ok_or("non-contiguous face_area")?;
    let lon_slice = lon_cow.as_slice().ok_or("non-contiguous face_lon")?;
    let lat_slice = lat_cow.as_slice().ok_or("non-contiguous face_lat")?;
    let ff_slice = ff_cow
        .as_slice()
        .ok_or("non-contiguous face_face_connectivity")?;
    let ff_ncols = ff_cow.ncols();

    let n_craters = craters.len();
    let mut id_to_idx: HashMap<u64, usize> = HashMap::with_capacity(n_craters * 2);
    for (k, c) in craters.iter().enumerate() {
        id_to_idx.insert(c.id, k);
    }

    let mut tagged_faces: Vec<Vec<usize>> = vec![Vec::new(); n_craters];
    let mut orphan_set: HashSet<u64> = HashSet::new();
    let mut evaluated: Vec<bool> = vec![active_faces.is_none() || tags_complete_in_active; n_craters];

    if let Some(sub_faces) = active_faces {
        let mut any_evaluated = false;
        for &f_raw in sub_faces.iter() {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(format!("active face index {f_raw} out of range [0, {n_face})"));
            }
            let f = f_raw as usize;
            let s = crater_id_offsets[f] as usize;
            let e = crater_id_offsets[f + 1] as usize;
            for &id in &crater_id_values[s..e] {
                if id == 0 {
                    continue;
                }
                if let Some(&k) = id_to_idx.get(&id) {
                    evaluated[k] = true;
                    any_evaluated = true;
                    if tags_complete_in_active && tagged_faces[k].last() != Some(&f) {
                        tagged_faces[k].push(f);
                    }
                } else {
                    orphan_set.insert(id);
                }
            }
        }
        if any_evaluated && !tags_complete_in_active {
            for f in 0..n_face {
                let s = crater_id_offsets[f] as usize;
                let e = crater_id_offsets[f + 1] as usize;
                for &id in &crater_id_values[s..e] {
                    if id == 0 {
                        continue;
                    }
                    if let Some(&k) = id_to_idx.get(&id)
                        && evaluated[k]
                        && tagged_faces[k].last() != Some(&f)
                    {
                        tagged_faces[k].push(f);
                    }
                }
            }
        }
    } else {
        for f in 0..n_face {
            let s = crater_id_offsets[f] as usize;
            let e = crater_id_offsets[f + 1] as usize;
            for &id in &crater_id_values[s..e] {
                if id == 0 {
                    continue;
                }
                if let Some(&k) = id_to_idx.get(&id) {
                    if tagged_faces[k].last() != Some(&f) {
                        tagged_faces[k].push(f);
                    }
                } else {
                    orphan_set.insert(id);
                }
            }
        }
    }

    let measurements: Vec<TallyCraterMeasurement> = (0..n_craters)
        .into_par_iter()
        .map(|k| {
            let has_tags = !tagged_faces[k].is_empty();
            if !evaluated[k] || !has_tags {
                return TallyCraterMeasurement {
                    evaluated: evaluated[k],
                    has_tags,
                    rim_height: -f64::MAX,
                    floor_elevation: f64::MAX,
                };
            }
            let (rim_height, floor_elevation) = measure_single_crater_global(
                &craters[k],
                &tagged_faces[k],
                elev_slice,
                area_slice,
                lon_slice,
                lat_slice,
                ff_slice,
                ff_ncols,
                n_face,
                surface_radius,
            );
            TallyCraterMeasurement {
                evaluated: true,
                has_tags: true,
                rim_height,
                floor_elevation,
            }
        })
        .collect();

    let mut orphans: Vec<u64> = orphan_set.into_iter().collect();
    orphans.sort_unstable();
    Ok((measurements, orphans))
}

/// Clears all occurrences of `remove_ids` in `crater_id` `(n_face, n_layer)` in place.
/// If `face_indices` is `Some`, only those rows are modified; otherwise all rows are scanned in parallel.
pub fn remove_crater_ids(
    crater_id: &mut ArrayViewMut2<'_, u64>,
    remove_ids: &[u64],
    face_indices: Option<ArrayView1<'_, i64>>,
) -> Result<(), String> {
    if remove_ids.is_empty() {
        return Ok(());
    }
    let n_face = crater_id.nrows();
    let n_layer = crater_id.ncols();
    if n_face == 0 || n_layer == 0 {
        return Ok(());
    }

    let use_small = remove_ids.len() <= 12;
    let id_set: HashSet<u64> = if use_small {
        HashSet::new()
    } else {
        remove_ids.iter().copied().collect()
    };
    let matches_remove = |v: u64| -> bool {
        if v == 0 {
            false
        } else if use_small {
            remove_ids.contains(&v)
        } else {
            id_set.contains(&v)
        }
    };

    if let Some(indices) = face_indices {
        for &f_raw in indices.iter() {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(format!("face index {f_raw} out of range [0, {n_face})"));
            }
            let mut row = crater_id.row_mut(f_raw as usize);
            for cell in row.iter_mut() {
                if matches_remove(*cell) {
                    *cell = 0;
                }
            }
        }
    } else if let Some(slice) = crater_id.as_slice_mut() {
        slice
            .par_chunks_mut(4096 * n_layer.max(1))
            .for_each(|chunk| {
                for cell in chunk.iter_mut() {
                    if matches_remove(*cell) {
                        *cell = 0;
                    }
                }
            });
    } else {
        for mut row in crater_id.axis_iter_mut(Axis(0)) {
            for cell in row.iter_mut() {
                if matches_remove(*cell) {
                    *cell = 0;
                }
            }
        }
    }
    Ok(())
}

/// Computes the signed radial distance from points to an ellipse.
pub fn radial_distance_to_crater_rim(
    x: &ArrayView1<'_, f64>,
    y: &ArrayView1<'_, f64>,
    crater: &Crater,
    x0: f64,
    y0: f64,
) -> ArrayResult {
    let phi = TAU - FRAC_PI_2 - crater.measured_orientation.to_radians();
    let a = crater.measured_semimajor_axis;
    let b = crater.measured_semiminor_axis;

    let result_vec: Vec<f64> = (0..x.len())
        .into_par_iter()
        .map(|i| {
            let xi = x[i];
            let yi = y[i];
            let dx = xi - x0;
            let dy = yi - y0;
            let r = (dx * dx + dy * dy).sqrt();
            let theta = dy.atan2(dx);
            let alpha = theta - phi;
            let ca = alpha.cos();
            let sa = alpha.sin();
            r - (a * b) / ((b * ca).powi(2) + (a * sa).powi(2)).sqrt()
        })
        .collect();

    Ok(Array1::from(result_vec))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn percentile_matches_linear_interpolation() {
        let mut v = vec![40.0, 10.0, 30.0, 20.0, 50.0];
        assert!((percentile_in_place(&mut v, 0.0) - 10.0).abs() < 1e-12);
        assert!((percentile_in_place(&mut v, 0.25) - 20.0).abs() < 1e-12);
        assert!((percentile_in_place(&mut v, 0.50) - 30.0).abs() < 1e-12);
        assert!((percentile_in_place(&mut v, 0.90) - 46.0).abs() < 1e-12);
        assert!((percentile_in_place(&mut v, 1.0) - 50.0).abs() < 1e-12);
    }

    #[test]
    fn rim_and_floor_ignore_central_peak_and_single_sector_outlier() {
        // Synthetic complex crater of radius R = 1000 m sampled on a uniform 2D grid (pix = 25 m) with:
        // - flat floor at -300 m for r <= 0.55 R, plus central peak rising to +50 m near r = 0
        // - smooth rim crest at +80 m around r = 1.00 R, with one corrupted sector at +500 m
        let radius = 1000.0;
        let pix = 25.0;
        let mut z = Vec::new();
        let mut dist = Vec::new();
        let mut bearing = Vec::new();
        let n_grid = 120isize;
        for ix in -n_grid..=n_grid {
            for iy in -n_grid..=n_grid {
                let x = ix as f64 * pix;
                let y = iy as f64 * pix;
                let r = (x * x + y * y).sqrt();
                if r > 1.5 * radius {
                    continue;
                }
                let rn = r / radius;
                let th = positive_mod(x.atan2(y), TAU);
                let mut elev = if rn < 0.55 {
                    let peak = 350.0 * (-0.5 * (rn / 0.08).powi(2)).exp();
                    -300.0 + peak
                } else if rn <= 1.0 {
                    let u = (rn - 0.55) / 0.45;
                    let smooth = u * u * (3.0 - 2.0 * u);
                    -300.0 + 380.0 * smooth
                } else {
                    80.0 * (-0.5 * ((rn - 1.0) / 0.12).powi(2)).exp()
                };
                if th < 0.35 && (0.95..=1.05).contains(&rn) {
                    elev = 500.0; // outlier in one sector
                }
                z.push(elev);
                dist.push(r);
                bearing.push(th);
            }
        }
        let (rim, floor) =
            measure_rim_and_floor_tagged(&z, &dist, &bearing, pix, radius, false);
        let rim = rim.expect("valid rim");
        let floor = floor.expect("valid floor");
        // Rim should sit near +80 m (unaffected by the +500 m single-sector outlier)
        assert!((rim - 80.0).abs() < 4.0, "unexpected rim={rim}");
        // Floor should sit near -300 m (completely ignoring the +50 m central peak!)
        assert!((floor - (-300.0)).abs() < 1.0, "unexpected floor={floor}");
    }

    #[test]
    fn remove_crater_ids_clears_matching_entries() {
        let mut arr = array![[1u64, 2, 0], [3, 4, 2], [0, 5, 0]];
        remove_crater_ids(&mut arr.view_mut(), &[2, 5], None).unwrap();
        assert_eq!(arr, array![[1u64, 0, 0], [3, 4, 0], [0, 0, 0]]);
    }

    #[test]
    fn tally_marks_overwritten_craters_evaluated_when_tags_complete() {
        let craters = vec![
            TallyCraterInput {
                id: 101,
                lon_deg: 0.0,
                lat_deg: 0.0,
                measured_radius: 100.0,
                is_simple: true,
            },
            TallyCraterInput {
                id: 202,
                lon_deg: 0.0,
                lat_deg: 0.0,
                measured_radius: 100.0,
                is_simple: true,
            },
        ];
        let elev = array![0.0, 0.0, 0.0];
        let area = array![100.0, 100.0, 100.0];
        let lon = array![0.0, 0.001, 0.002];
        let lat = array![0.0, 0.0, 0.0];
        let ff = array![[1i64, -1], [0, 2], [1, -1]];
        // Crater 101 has been completely overwritten on active faces [0, 1]; crater 202 remains; 999 is an orphan.
        let cid = array![[202u64, 999u64], [202u64, 0u64], [0u64, 0u64]];
        let active = array![0i64, 1i64];

        let (meas_complete, orphans) = tally_measure_craters(
            &craters,
            elev.view(),
            area.view(),
            lon.view(),
            lat.view(),
            ff.view(),
            cid.view(),
            Some(active.view()),
            true,
            1737.4e3,
        )
        .unwrap();
        assert!(meas_complete[0].evaluated);
        assert!(!meas_complete[0].has_tags);
        assert!(meas_complete[1].evaluated);
        assert!(meas_complete[1].has_tags);
        assert_eq!(orphans, vec![999u64]);

        // In partial-subregion mode (`tags_complete_in_active = false`), absent craters are not marked evaluated.
        let (meas_partial, _) = tally_measure_craters(
            &craters,
            elev.view(),
            area.view(),
            lon.view(),
            lat.view(),
            ff.view(),
            cid.view(),
            Some(active.view()),
            false,
            1737.4e3,
        )
        .unwrap();
        assert!(!meas_partial[0].evaluated);
        assert!(!meas_partial[0].has_tags);
    }
}
