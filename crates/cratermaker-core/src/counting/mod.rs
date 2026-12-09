//! Crater rim-and-floor measurement, diffusive recognition state, size-frequency distributions,
//! and sharded Apache Parquet counting persistence.

pub mod depthcount;
pub mod morphometry;
pub mod rim;
pub mod sfd;
pub mod storage;

pub use morphometry::{
    MeasuredMorphometry, MorphometryCraterInput, MorphometryMeasureOptions, infer_morphology_type,
    measure_crater_morphometry_region, measure_craters_morphometry_global,
    measure_craters_morphometry_global_cancellable, measure_craters_morphometry_ragged,
    measure_craters_morphometry_ragged_cancellable, measure_single_crater_morphometry_bfs,
    measure_single_crater_morphometry_bfs_filtered, measure_single_crater_morphometry_on_grid,
};

use crate::counting::depthcount::{CountedCrater, CountedType, DepthCountModel};
use crate::surface::ragged::RaggedFaceData;
use crate::surface::reference::{fit_reference_plane_slices, median_in_place};
use crate::surface::{
    GlobalConnectivity, build_region_indices, point_distance_bearing_proj, spherical_distance_m,
};
use crate::{CratermakerError, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use rim::{RimMeasurement, measure_rim};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cell::RefCell;
use std::collections::VecDeque;
use std::f64::consts::TAU;
use std::sync::atomic::AtomicBool;

/// Fallback disk radius (in initial crater radii) when exterior annuli lack sufficient faces.
const REFERENCE_RADIUS_RATIO: f64 = 2.0;
/// Inner and outer radii (in initial crater radii) of the primary exterior reference-plane annulus.
pub(super) const EXTERIOR_PLANE_INNER: f64 = 2.0;
pub(super) const EXTERIOR_PLANE_OUTER: f64 = 2.6;
/// Exact $r^{-3}$ area-weighted mean ratio $\mu_{[2.0,2.6]} / (\mu_{[1.5,2.0]} - \mu_{[2.0,2.6]})$
/// used to tare distal ejecta thickness from the `[2.0 R, 2.6 R]` reference plane.
const EJECTA_TARE_RATIO_OUTER: f64 =
    (2.0 / (2.0 * 2.6 * 4.6)) / ((2.0 / (1.5 * 2.0 * 3.5)) - (2.0 / (2.0 * 2.6 * 4.6)));
/// Exact $r^{-3}$ area-weighted mean ratio $\mu_{[1.5,2.0]} / (\mu_{[1.25,1.5]} - \mu_{[1.5,2.0]})$
/// used when a pre-extracted region only reaches `2.0 R`.
const EJECTA_TARE_RATIO_INNER: f64 =
    (2.0 / (1.5 * 2.0 * 3.5)) / ((2.0 / (1.25 * 1.5 * 2.75)) - (2.0 / (1.5 * 2.0 * 3.5)));
/// Faces are tagged with the id of a crater out to this many of its original radii, which is as far as its rim can be measured.
pub const TAG_EXTENT: f64 = 1.5;

/// Fit `(a, b, c)` on an exterior annulus slice `[(x, y, z, dist)]` (`r_lo <= dist <= r_hi`), compressing
/// large point sets (`> 256` faces) into `32 x 2` azimuthal-radial sector medians for speed and uniform
/// azimuthal leverage.
fn fit_annulus_plane(
    pts: &[(f64, f64, f64, f64)],
    r_lo: f64,
    r_hi: f64,
) -> Option<(f64, f64, f64)> {
    if pts.len() < 8 {
        return None;
    }
    if pts.len() <= 256 {
        let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
        let ys: Vec<f64> = pts.iter().map(|p| p.1).collect();
        let zs: Vec<f64> = pts.iter().map(|p| p.2).collect();
        return fit_reference_plane_slices(&xs, &ys, &zs, r_hi);
    }

    const N_AZ: usize = 32;
    const N_RAD: usize = 2;
    let r_mid = 0.5 * (r_lo + r_hi);
    let mut bx: [Vec<f64>; N_AZ * N_RAD] = std::array::from_fn(|_| Vec::new());
    let mut by: [Vec<f64>; N_AZ * N_RAD] = std::array::from_fn(|_| Vec::new());
    let mut bz: [Vec<f64>; N_AZ * N_RAD] = std::array::from_fn(|_| Vec::new());
    for &(x, y, z, d) in pts {
        let az = ((x.atan2(y).rem_euclid(TAU) / TAU * N_AZ as f64) as usize).min(N_AZ - 1);
        let ri = usize::from(d >= r_mid);
        let idx = ri * N_AZ + az;
        bx[idx].push(x);
        by[idx].push(y);
        bz[idx].push(z);
    }
    let mut sx = Vec::with_capacity(N_AZ * N_RAD);
    let mut sy = Vec::with_capacity(N_AZ * N_RAD);
    let mut sz = Vec::with_capacity(N_AZ * N_RAD);
    for idx in 0..(N_AZ * N_RAD) {
        if !bz[idx].is_empty() {
            sx.push(median_in_place(&mut bx[idx]));
            sy.push(median_in_place(&mut by[idx]));
            sz.push(median_in_place(&mut bz[idx]));
        }
    }
    if sz.len() >= 6 {
        fit_reference_plane_slices(&sx, &sy, &sz, r_hi)
    } else {
        let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
        let ys: Vec<f64> = pts.iter().map(|p| p.1).collect();
        let zs: Vec<f64> = pts.iter().map(|p| p.2).collect();
        fit_reference_plane_slices(&xs, &ys, &zs, r_hi)
    }
}

/// Azimuthally balanced median of `z - (a*x + b*y)` across an exterior ring `pts`.
fn ring_detrended_median(pts: &[(f64, f64, f64, f64)], a: f64, b: f64) -> Option<f64> {
    if pts.len() < 6 {
        return None;
    }
    if pts.len() <= 192 {
        let mut vals: Vec<f64> = pts
            .iter()
            .map(|&(x, y, z, _)| z - (a * x + b * y))
            .collect();
        return Some(median_in_place(&mut vals));
    }
    const N_SEC: usize = 16;
    let mut bins: [Vec<f64>; N_SEC] = std::array::from_fn(|_| Vec::new());
    for &(x, y, z, _) in pts {
        let az = ((x.atan2(y).rem_euclid(TAU) / TAU * N_SEC as f64) as usize).min(N_SEC - 1);
        bins[az].push(z - (a * x + b * y));
    }
    let mut sec_meds: Vec<f64> = bins
        .iter_mut()
        .filter(|v| !v.is_empty())
        .map(|v| median_in_place(v))
        .collect();
    (sec_meds.len() >= 4).then(|| median_in_place(&mut sec_meds))
}

/// Fit an unbiased background reference plane `(a, b, c)` outside the crater cavity and proximal rim,
/// applying a closed-form two-ring $r^{-3}$ distal-ejecta tare so `c` matches the pre-impact datum.
pub(super) fn fit_tared_exterior_plane(
    exterior_pts: &[(f64, f64, f64, f64)],
    interior_pts: &[(f64, f64, f64, f64)],
    crater_radius: f64,
) -> Option<(f64, f64, f64)> {
    let r15 = TAG_EXTENT * crater_radius;
    let r20 = EXTERIOR_PLANE_INNER * crater_radius;
    let r26 = EXTERIOR_PLANE_OUTER * crater_radius;

    let mut outer_ann = Vec::new();
    let mut inner_ann = Vec::new();
    for &p in exterior_pts {
        if p.3 >= r20 && p.3 <= r26 {
            outer_ann.push(p);
        } else if p.3 >= r15 && p.3 < r20 {
            inner_ann.push(p);
        }
    }

    let rim_height_above = |a: f64, b: f64, c_ref: f64| -> f64 {
        let mut rim_vals: Vec<f64> = interior_pts
            .iter()
            .filter(|p| p.3 >= 0.88 * crater_radius && p.3 <= 1.15 * crater_radius)
            .map(|&(x, y, z, _)| z - (a * x + b * y + c_ref))
            .collect();
        if rim_vals.len() >= 3 {
            median_in_place(&mut rim_vals).max(0.0)
        } else {
            interior_pts
                .iter()
                .map(|&(x, y, z, _)| z - (a * x + b * y + c_ref))
                .fold(0.0_f64, f64::max)
        }
    };

    if let Some((a, b, c_outer)) = fit_annulus_plane(&outer_ann, r20, r26) {
        let h_rim = rim_height_above(a, b, c_outer);
        let dc = if h_rim > 0.0
            && let Some(z_inner) = ring_detrended_median(&inner_ann, a, b)
        {
            (EJECTA_TARE_RATIO_OUTER * (z_inner - c_outer)).clamp(0.0, 0.12 * h_rim)
        } else {
            0.0
        };
        return Some((a, b, c_outer - dc));
    }

    if let Some((a, b, c_inner)) = fit_annulus_plane(&inner_ann, r15, r20) {
        let h_rim = rim_height_above(a, b, c_inner);
        let r125 = 1.25 * crater_radius;
        let ring0: Vec<(f64, f64, f64, f64)> = interior_pts
            .iter()
            .copied()
            .filter(|p| p.3 >= r125 && p.3 <= r15)
            .collect();
        let dc = if h_rim > 0.0
            && let Some(z0) = ring_detrended_median(&ring0, a, b)
        {
            (EJECTA_TARE_RATIO_INNER * (z0 - c_inner)).clamp(0.0, 0.20 * h_rim)
        } else {
            0.0
        };
        return Some((a, b, c_inner - dc));
    }

    // Fallback when region is smaller than `1.5 R` or sparse: fit on all available points within `2.0 R`.
    let r_fb = REFERENCE_RADIUS_RATIO * crater_radius;
    let mut xs = Vec::new();
    let mut ys = Vec::new();
    let mut zs = Vec::new();
    for &(x, y, z, d) in interior_pts.iter().chain(exterior_pts.iter()) {
        if d <= r_fb {
            xs.push(x);
            ys.push(y);
            zs.push(z);
        }
    }
    fit_reference_plane_slices(&xs, &ys, &zs, r_fb)
}

/// Minimal region view required for single-crater rim and floor measurements on an extracted `LocalSurface`,
/// avoiding construction of local connectivity matrices or node/edge arrays.
pub struct CountingRegionView<'a> {
    /// Characteristic face linear spacing `sqrt(mean_face_area)` (m).
    pub pix: f64,
    /// Per-face areas (`m^2`).
    pub face_area: ArrayView1<'a, f64>,
    /// Per-face surface elevations (m).
    pub face_elevation: ArrayView1<'a, f64>,
    /// Great-circle radial distances from the crater center to each face (m).
    pub face_distance: ArrayView1<'a, f64>,
    /// Initial bearings from the crater center to each face (degrees clockwise from north).
    pub face_bearing: ArrayView1<'a, f64>,
    /// Optional local tangent-plane eastward coordinates of each face (m).
    pub face_proj_x: Option<ArrayView1<'a, f64>>,
    /// Optional local tangent-plane northward coordinates of each face (m).
    pub face_proj_y: Option<ArrayView1<'a, f64>>,
    /// Optional `(n_face, n_layer)` crater ID tag array (`0` denotes empty slot).
    pub crater_id: Option<ArrayView2<'a, u64>>,
    /// Optional pre-desloped per-face elevations relative to the crater's reference plane (m).
    pub desloped_face_elevation: Option<ArrayView1<'a, f64>>,
}

/// An observed crater to measure in `tally_craters`.
#[derive(Clone, Copy, Debug)]
pub struct TallyCraterInput {
    /// Deterministic 64-bit crater identifier.
    pub id: u64,
    /// Center longitude (degrees).
    pub lon_deg: f64,
    /// Center latitude (degrees).
    pub lat_deg: f64,
    /// The radius of the crater when it formed (m), which sets the region its rim is searched in (see `rim::measure_rim`).
    pub radius: f64,
    /// Whether the crater is a multiring basin, whose rim is searched outside its ring scarp.
    pub multiring: bool,
}

/// The result of measuring a crater in `tally_craters`.
#[derive(Clone, Copy, Debug)]
pub struct TallyCraterMeasurement {
    /// Whether the crater was in the tallied region.
    pub evaluated: bool,
    /// Whether any face is still tagged with the crater.
    pub has_tags: bool,
    /// The rim crest and floor of the crater, if they could be measured.
    pub rim: Option<RimMeasurement>,
}

thread_local! {
    /// Generation-stamped visited array over global face indices for per-crater BFS reference-plane expansion.
    pub(super) static BFS_MARKS: RefCell<(Vec<u32>, u32)> = const { RefCell::new((Vec::new(), 0)) };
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
) -> Result<RimMeasurement> {
    if tagged_faces.is_empty() {
        return Err(CratermakerError::InvalidInput(
            "no faces are tagged with the crater".into(),
        ));
    }
    if !(crater.radius > 0.0 && crater.radius.is_finite()) {
        return Err(CratermakerError::InvalidInput(
            "the crater radius must be positive and finite".into(),
        ));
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

    let r_tag_cut = TAG_EXTENT * crater.radius;
    let outer_radius = EXTERIOR_PLANE_OUTER * crater.radius;
    let search_radius = outer_radius + 2.5 * local_pix;

    // Expand from `tagged_faces` across `face_face` connectivity to collect exterior faces in `[1.5 R, 2.6 R]`.
    let mut tagged_dist = Vec::with_capacity(tagged_faces.len());
    let mut tagged_bearing = Vec::with_capacity(tagged_faces.len());
    let mut tagged_px = Vec::with_capacity(tagged_faces.len());
    let mut tagged_py = Vec::with_capacity(tagged_faces.len());
    let mut int_points: Vec<(usize, f64, f64, f64, f64)> = Vec::with_capacity(tagged_faces.len());
    let mut ext_points: Vec<(usize, f64, f64, f64, f64)> =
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
            let (dist, b_rad, px, py) = point_distance_bearing_proj(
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
                if dist >= r_tag_cut && dist <= outer_radius {
                    ext_points.push((f, px, py, face_elevation[f], dist));
                } else if dist < r_tag_cut {
                    int_points.push((f, px, py, face_elevation[f], dist));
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
                let (dist_nb, _, px_nb, py_nb) = point_distance_bearing_proj(
                    lon1,
                    lat1,
                    sin_lat1,
                    cos_lat1,
                    face_lon[nb],
                    face_lat[nb],
                    surface_radius,
                );
                if dist_nb >= r_tag_cut && dist_nb <= outer_radius {
                    ext_points.push((nb, px_nb, py_nb, face_elevation[nb], dist_nb));
                } else if dist_nb < r_tag_cut {
                    int_points.push((nb, px_nb, py_nb, face_elevation[nb], dist_nb));
                }
                if dist_nb <= search_radius || dist_nb < curr_dist {
                    queue.push_back((nb, dist_nb));
                }
            }
        }
    });

    // Sort by global face index so the robust plane fit sums in deterministic mesh order.
    ext_points.sort_unstable_by_key(|p| p.0);
    int_points.sort_unstable_by_key(|p| p.0);
    let ext_slice: Vec<(f64, f64, f64, f64)> = ext_points
        .iter()
        .map(|&(_, x, y, z, d)| (x, y, z, d))
        .collect();
    let int_slice: Vec<(f64, f64, f64, f64)> = int_points
        .iter()
        .map(|&(_, x, y, z, d)| (x, y, z, d))
        .collect();
    let plane = fit_tared_exterior_plane(&ext_slice, &int_slice, crater.radius);

    let desloped_tagged: Vec<f64> = match plane {
        Some((a, b, c)) => (0..tagged_faces.len())
            .map(|i| {
                let f = tagged_faces[i];
                face_elevation[f] - (a * tagged_px[i] + b * tagged_py[i] + c)
            })
            .collect(),
        None => tagged_faces.iter().map(|&f| face_elevation[f]).collect(),
    };

    measure_rim(
        &desloped_tagged,
        &tagged_dist,
        &tagged_bearing,
        local_pix,
        crater.radius,
        crater.multiring,
    )
}

/// Measure the observed craters in parallel (see `rim::measure_rim`) from the global surface arrays and the `crater_id` tags of
/// the faces, a ragged array in CSR form (`crater_id_offsets`, `crater_id_values`), without extracting local regions.
///
/// With `active_faces`, only the craters tagged on those faces are measured (all of their tagged faces are gathered unless
/// `tags_complete_in_active`). Returns the measurement of each crater and the sorted ids found in the tags that are not among
/// the craters (orphans).
#[allow(clippy::too_many_arguments)]
pub fn tally_craters(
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
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>)> {
    tally_craters_cancellable(
        craters,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        crater_id_offsets,
        crater_id_values,
        surface_radius,
        active_faces,
        tags_complete_in_active,
        None,
    )
}

/// Cancellable variant of [`tally_craters`].
#[allow(clippy::too_many_arguments)]
pub fn tally_craters_cancellable(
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
    cancel: Option<&AtomicBool>,
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>)> {
    let n_face = face_elevation.len();
    if crater_id_offsets.len() != n_face + 1 {
        return Err(CratermakerError::DimensionMismatch(
            "global surface arrays must all match n_face".into(),
        ));
    }
    let n_values = crater_id_values.len() as u64;
    if crater_id_offsets.last().is_some_and(|&end| end > n_values)
        || crater_id_offsets.windows(2).any(|w| w[1] < w[0])
    {
        return Err(CratermakerError::DataCorruption(
            "crater_id_offsets must be monotonic and bounded by crater_id_values.len()".into(),
        ));
    }
    tally_craters_with_tags(
        craters,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        |f| {
            let s = crater_id_offsets[f] as usize;
            let e = crater_id_offsets[f + 1] as usize;
            &crater_id_values[s..e]
        },
        surface_radius,
        active_faces,
        tags_complete_in_active,
        cancel,
    )
}

/// Measure observed craters in parallel directly from `&RaggedFaceData` without any CSR copy.
#[allow(clippy::too_many_arguments)]
pub fn tally_craters_ragged(
    craters: &[TallyCraterInput],
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: &RaggedFaceData,
    surface_radius: f64,
    active_faces: Option<ArrayView1<'_, i64>>,
    tags_complete_in_active: bool,
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>)> {
    tally_craters_ragged_cancellable(
        craters,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        crater_tags,
        surface_radius,
        active_faces,
        tags_complete_in_active,
        None,
    )
}

/// Cancellable variant of [`tally_craters_ragged`].
#[allow(clippy::too_many_arguments)]
pub fn tally_craters_ragged_cancellable(
    craters: &[TallyCraterInput],
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: &RaggedFaceData,
    surface_radius: f64,
    active_faces: Option<ArrayView1<'_, i64>>,
    tags_complete_in_active: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>)> {
    let n_face = face_elevation.len();
    if crater_tags.n_face() != n_face {
        return Err(CratermakerError::DimensionMismatch(
            "crater_tags.n_face() must match face_elevation length".into(),
        ));
    }
    let lists = crater_tags.u64_lists()?;
    tally_craters_with_tags(
        craters,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        |f| lists[f].as_slice(),
        surface_radius,
        active_faces,
        tags_complete_in_active,
        cancel,
    )
}

#[allow(clippy::too_many_arguments)]
fn tally_craters_with_tags<'a>(
    craters: &[TallyCraterInput],
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    face_tags: impl Fn(usize) -> &'a [u64],
    surface_radius: f64,
    active_faces: Option<ArrayView1<'_, i64>>,
    tags_complete_in_active: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Vec<TallyCraterMeasurement>, Vec<u64>)> {
    check_cancelled(cancel)?;
    let n_face = face_elevation.len();
    if face_area.len() != n_face
        || face_lon.len() != n_face
        || face_lat.len() != n_face
        || face_face_connectivity.nrows() != n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "global surface arrays must all match n_face".into(),
        ));
    }

    let elev_cow = face_elevation.as_standard_layout();
    let area_cow = face_area.as_standard_layout();
    let lon_cow = face_lon.as_standard_layout();
    let lat_cow = face_lat.as_standard_layout();
    let ff_cow = face_face_connectivity.as_standard_layout();

    let elev_slice = elev_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_elevation".into()))?;
    let area_slice = area_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_area".into()))?;
    let lon_slice = lon_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_lon".into()))?;
    let lat_slice = lat_cow
        .as_slice()
        .ok_or_else(|| CratermakerError::InvalidInput("non-contiguous face_lat".into()))?;
    let ff_slice = ff_cow.as_slice().ok_or_else(|| {
        CratermakerError::InvalidInput("non-contiguous face_face_connectivity".into())
    })?;
    let ff_ncols = ff_cow.ncols();

    let n_craters = craters.len();
    let mut id_to_idx: FxHashMap<u64, usize> =
        FxHashMap::with_capacity_and_hasher(n_craters * 2, Default::default());
    for (k, c) in craters.iter().enumerate() {
        id_to_idx.insert(c.id, k);
    }

    let mut tagged_faces: Vec<Vec<usize>> = vec![Vec::new(); n_craters];
    let mut orphan_set: FxHashSet<u64> = FxHashSet::default();
    let mut evaluated: Vec<bool> =
        vec![active_faces.is_none() || tags_complete_in_active; n_craters];

    if let Some(sub_faces) = active_faces {
        let mut any_evaluated = false;
        for &f_raw in sub_faces.iter() {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "active face index {f_raw} out of range [0, {n_face})"
                )));
            }
            let f = f_raw as usize;
            for &id in face_tags(f) {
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
                for &id in face_tags(f) {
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
            for &id in face_tags(f) {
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
        .map(|k| -> Result<TallyCraterMeasurement> {
            if k & 0x3F == 0 {
                check_cancelled(cancel)?;
            }
            let has_tags = !tagged_faces[k].is_empty();
            if !evaluated[k] || !has_tags {
                return Ok(TallyCraterMeasurement {
                    evaluated: evaluated[k],
                    has_tags,
                    rim: None,
                });
            }
            let rim = measure_single_crater_global(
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
            Ok(TallyCraterMeasurement {
                evaluated: true,
                has_tags: true,
                rim: rim.ok(),
            })
        })
        .collect::<Result<_>>()?;

    let mut orphans: Vec<u64> = orphan_set.into_iter().collect();
    orphans.sort_unstable();
    Ok((measurements, orphans))
}

/// Complete per-crater input for the consolidated [`execute_tally_ragged`] pipeline.
#[derive(Clone, Copy, Debug)]
pub struct TallyExecutionCrater {
    pub id: u64,
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub radius: f64,
    pub diameter: f64,
    pub multiring: bool,
    pub initial_d_over_d: Option<f64>,
    pub morphology: CountedType,
    /// Optional nominal eccentricity ratio `semimajor_axis / semiminor_axis` (`>= 1.0`) used when `measured_diameter = 2 * sqrt(a * b)`
    /// or `1.0` when `measured_radius` directly sets `measured_diameter = 2 * measured_radius`.
    pub measured_d_scale: f64,
}

/// Result of a consolidated [`execute_tally_ragged`] pass.
#[derive(Clone, Debug)]
pub struct TallyExecutionResult {
    /// Indices into `craters` that had valid finite rim/floor measurements.
    pub measured_indices: Vec<usize>,
    /// Measured rim crest radii (`m`) for `measured_indices`.
    pub measured_radius: Vec<f64>,
    /// Measured rim crest heights (`m`) for `measured_indices`.
    pub measured_rim_height: Vec<f64>,
    /// Measured floor elevations (`m`) for `measured_indices`.
    pub measured_floor_elevation: Vec<f64>,
    /// Measured relief `rim_height - floor_elevation` (`m`) for `measured_indices`.
    pub measured_relief: Vec<f64>,
    /// Computed degradation state `K_d` (`m^2`) for `measured_indices` when `depth_model` is provided.
    pub degradation_state: Option<Vec<f64>>,
    /// Crater IDs removed (orphans, overwritten craters in full tally, invalid measurements, and `K_d >= K_v`).
    pub removed_ids: Vec<u64>,
}

/// Run the full `Counting.tally` pipeline in pure Rust directly on `RaggedFaceData`:
/// 1. Measures all observed craters in parallel via [`tally_craters_ragged`].
/// 2. Filters finite positive `(radius, rim_height, floor_elevation)` and computes `relief`.
/// 3. When `depth_model` is `Some`, evaluates `DepthCountModel::degradation_and_visibility_batch`, marks craters with
///    `K_d >= K_v` for removal, and prunes `removed_ids` from `crater_tags` in-place!
#[allow(clippy::too_many_arguments)]
pub fn execute_tally_ragged(
    craters: &[TallyExecutionCrater],
    face_elevation: ArrayView1<'_, f64>,
    face_area: ArrayView1<'_, f64>,
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    face_face_connectivity: ArrayView2<'_, i64>,
    crater_tags: &mut RaggedFaceData,
    surface_radius: f64,
    active_faces: Option<ArrayView1<'_, i64>>,
    tags_complete_in_active: bool,
    is_full_tally: bool,
    prune_faces: Option<&[usize]>,
    depth_model: Option<&DepthCountModel>,
) -> Result<TallyExecutionResult> {
    let tally_inputs: Vec<TallyCraterInput> = craters
        .iter()
        .map(|c| TallyCraterInput {
            id: c.id,
            lon_deg: c.lon_deg,
            lat_deg: c.lat_deg,
            radius: c.radius,
            multiring: c.multiring,
        })
        .collect();

    let (measurements, orphan_ids) = tally_craters_ragged(
        &tally_inputs,
        face_elevation,
        face_area,
        face_lon,
        face_lat,
        face_face_connectivity,
        crater_tags,
        surface_radius,
        active_faces,
        tags_complete_in_active,
    )?;

    let mut removed_ids: Vec<u64> = orphan_ids;
    let mut measured_indices = Vec::new();
    let mut measured_radius = Vec::new();
    let mut measured_rim_height = Vec::new();
    let mut measured_floor_elevation = Vec::new();
    let mut measured_relief = Vec::new();

    for (k, meas) in measurements.iter().enumerate() {
        if !meas.evaluated {
            continue;
        }
        if !meas.has_tags {
            if is_full_tally {
                removed_ids.push(craters[k].id);
            }
            continue;
        }
        match meas.rim {
            Some(rim)
                if rim.radius.is_finite()
                    && rim.radius > 0.0
                    && rim.rim_height.is_finite()
                    && rim.floor_elevation.is_finite() =>
            {
                measured_indices.push(k);
                measured_radius.push(rim.radius);
                measured_rim_height.push(rim.rim_height);
                measured_floor_elevation.push(rim.floor_elevation);
                measured_relief.push(rim.rim_height - rim.floor_elevation);
            }
            _ => {
                removed_ids.push(craters[k].id);
            }
        }
    }

    let degradation_state = if let Some(model) = depth_model {
        if measured_indices.is_empty() {
            Some(Vec::new())
        } else {
            let counted: Vec<CountedCrater> = measured_indices
                .iter()
                .enumerate()
                .map(|(j, &k)| {
                    let c = &craters[k];
                    let meas_diam = 2.0 * measured_radius[j] * c.measured_d_scale;
                    let md = if meas_diam.is_finite() && meas_diam > 0.0 {
                        let v = measured_relief[j] / meas_diam;
                        (!v.is_nan()).then_some(v)
                    } else {
                        None
                    };
                    CountedCrater {
                        diameter: c.diameter,
                        measured_d_over_d: md,
                        initial_d_over_d: c.initial_d_over_d.filter(|v| !v.is_nan()),
                        morphology: c.morphology,
                    }
                })
                .collect();
            let (kd, kv) = model.degradation_and_visibility_batch(&counted);
            for (j, &k) in measured_indices.iter().enumerate() {
                if kd[j] >= kv[j] {
                    removed_ids.push(craters[k].id);
                }
            }
            Some(kd)
        }
    } else {
        None
    };

    if depth_model.is_some() && !removed_ids.is_empty() {
        crater_tags.remove_u64(&removed_ids, prune_faces)?;
    }

    Ok(TallyExecutionResult {
        measured_indices,
        measured_radius,
        measured_rim_height,
        measured_floor_elevation,
        measured_relief,
        degradation_state,
        removed_ids,
    })
}

/// Select the global `tag_faces` (`<= TAG_EXTENT * crater_radius` with 1-ring closure) and `interior_faces`
/// (`<= crater_radius` with 1-ring closure) for `Counting.add`, optionally restricting to `is_local_face`.
/// Returns `Ok(None)` when fewer than `min_faces` qualify for tagging.
#[allow(clippy::too_many_arguments)]
pub fn select_crater_tag_and_interior_faces(
    base_faces: &[i64],
    face_distance: &[f64],
    region_radius: f64,
    crater_radius: f64,
    min_faces: usize,
    global: &GlobalConnectivity<'_>,
    is_local_face: Option<&[bool]>,
) -> Result<Option<(Vec<i64>, Vec<i64>)>> {
    if base_faces.len() != face_distance.len() {
        return Err(CratermakerError::DimensionMismatch(
            "base_faces and face_distance must have equal length".into(),
        ));
    }
    if base_faces.len() < min_faces {
        return Ok(None);
    }
    if let Some(mask) = is_local_face
        && mask.len() != global.n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "is_local_face length must match global.n_face".into(),
        ));
    }

    let tag_radius = TAG_EXTENT * crater_radius;
    let mut tag_faces: Vec<i64> = if tag_radius < region_radius {
        let seeds: Vec<i64> = base_faces
            .iter()
            .zip(face_distance.iter())
            .filter_map(|(&f, &d)| (d <= tag_radius).then_some(f))
            .collect();
        if seeds.is_empty() {
            return Ok(None);
        }
        build_region_indices(ArrayView1::from(&seeds), global)?.0
    } else {
        base_faces.to_vec()
    };

    if tag_faces.len() < min_faces {
        return Ok(None);
    }
    if let Some(mask) = is_local_face {
        tag_faces.retain(|&f| f >= 0 && (f as usize) < mask.len() && mask[f as usize]);
        if tag_faces.len() < min_faces {
            return Ok(None);
        }
    }

    let int_seeds: Vec<i64> = base_faces
        .iter()
        .zip(face_distance.iter())
        .filter_map(|(&f, &d)| (d <= crater_radius).then_some(f))
        .collect();
    let mut interior_faces: Vec<i64> = if int_seeds.is_empty() {
        Vec::new()
    } else if crater_radius < region_radius {
        build_region_indices(ArrayView1::from(&int_seeds), global)?.0
    } else {
        base_faces.to_vec()
    };
    if let Some(mask) = is_local_face
        && !interior_faces.is_empty()
    {
        interior_faces.retain(|&f| f >= 0 && (f as usize) < mask.len() && mask[f as usize]);
    }

    Ok(Some((tag_faces, interior_faces)))
}

/// Filter `diameters` to craters whose `(lons_deg, lats_deg)` centers lie within `max_radius_m`
/// of `(center_lon_deg, center_lat_deg)` on a sphere of `surface_radius_m`.
pub fn filter_diameters_in_cap(
    diameters: &[f64],
    lons_deg: &[f64],
    lats_deg: &[f64],
    center_lon_deg: f64,
    center_lat_deg: f64,
    max_radius_m: f64,
    surface_radius_m: f64,
) -> Result<Vec<f64>> {
    let n = diameters.len();
    if lons_deg.len() != n || lats_deg.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "diameters, lons_deg, and lats_deg must have the same length".into(),
        ));
    }
    let center = (center_lon_deg, center_lat_deg);
    Ok((0..n)
        .filter_map(|i| {
            let d = spherical_distance_m(center, (lons_deg[i], lats_deg[i]), surface_radius_m);
            (d <= max_radius_m).then_some(diameters[i])
        })
        .collect())
}

/// Coalesced crater geometry columns for GIS vector and Craterstats SCC exports.
#[derive(Clone, Debug)]
pub struct CoalescedCraterExportColumns {
    pub lons: Vec<f64>,
    pub lats: Vec<f64>,
    pub radii: Vec<f64>,
    pub semimajor: Vec<f64>,
    pub semiminor: Vec<f64>,
    pub orientation: Vec<f64>,
    pub initial_lons: Vec<f64>,
    pub initial_lats: Vec<f64>,
}

/// Coalesce initial and measured crater columns for vector/SCC export in pure Rust, optionally
/// dropping rows with non-finite `(radius, lon, lat)`.
#[allow(clippy::too_many_arguments)]
pub fn coalesce_crater_export_columns(
    longitude: &[f64],
    latitude: &[f64],
    radius: Option<&[f64]>,
    diameter: Option<&[f64]>,
    semimajor_axis: Option<&[f64]>,
    semiminor_axis: Option<&[f64]>,
    orientation: Option<&[f64]>,
    measured_longitude: Option<&[f64]>,
    measured_latitude: Option<&[f64]>,
    measured_radius: Option<&[f64]>,
    measured_diameter: Option<&[f64]>,
    measured_semimajor_axis: Option<&[f64]>,
    measured_semiminor_axis: Option<&[f64]>,
    measured_orientation: Option<&[f64]>,
    use_measured_properties: bool,
    filter_finite: bool,
) -> Result<CoalescedCraterExportColumns> {
    let n = longitude.len();
    if latitude.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "longitude and latitude must have the same length".into(),
        ));
    }
    let check_opt = |opt: Option<&[f64]>, name: &str| -> Result<()> {
        if let Some(s) = opt
            && s.len() != n
        {
            return Err(CratermakerError::DimensionMismatch(format!(
                "{name} length {} != {n}",
                s.len()
            )));
        }
        Ok(())
    };
    check_opt(radius, "radius")?;
    check_opt(diameter, "diameter")?;
    check_opt(semimajor_axis, "semimajor_axis")?;
    check_opt(semiminor_axis, "semiminor_axis")?;
    check_opt(orientation, "orientation")?;
    check_opt(measured_longitude, "measured_longitude")?;
    check_opt(measured_latitude, "measured_latitude")?;
    check_opt(measured_radius, "measured_radius")?;
    check_opt(measured_diameter, "measured_diameter")?;
    check_opt(measured_semimajor_axis, "measured_semimajor_axis")?;
    check_opt(measured_semiminor_axis, "measured_semiminor_axis")?;
    check_opt(measured_orientation, "measured_orientation")?;

    let mut lons = Vec::with_capacity(n);
    let mut lats = Vec::with_capacity(n);
    let mut radii = Vec::with_capacity(n);
    let mut semimajor = Vec::with_capacity(n);
    let mut semiminor = Vec::with_capacity(n);
    let mut orient = Vec::with_capacity(n);
    let mut initial_lons = Vec::with_capacity(n);
    let mut initial_lats = Vec::with_capacity(n);

    for i in 0..n {
        let lon0 = longitude[i];
        let lat0 = latitude[i];
        let lon = match (use_measured_properties, measured_longitude) {
            (true, Some(ml)) if !ml[i].is_nan() => ml[i],
            _ => lon0,
        };
        let lat = match (use_measured_properties, measured_latitude) {
            (true, Some(ml)) if !ml[i].is_nan() => ml[i],
            _ => lat0,
        };

        let r0 = if let Some(r) = radius {
            r[i]
        } else if let Some(d) = diameter {
            0.5 * d[i]
        } else if let Some(a) = semimajor_axis {
            a[i]
        } else {
            f64::NAN
        };
        let rad = if use_measured_properties {
            if let Some(mr) = measured_radius {
                if mr[i].is_nan() { r0 } else { mr[i] }
            } else if let Some(md) = measured_diameter {
                let v = 0.5 * md[i];
                if v.is_nan() { r0 } else { v }
            } else {
                r0
            }
        } else {
            r0
        };

        if filter_finite && !(rad.is_finite() && lon.is_finite() && lat.is_finite()) {
            continue;
        }

        let mut a = semimajor_axis.map_or(rad, |s| s[i]);
        let mut b = semiminor_axis.map_or(rad, |s| s[i]);
        let mut o = orientation.map_or(0.0, |s| s[i]);
        if use_measured_properties {
            if let Some(ma) = measured_semimajor_axis
                && !ma[i].is_nan()
            {
                a = ma[i];
            }
            if let Some(mb) = measured_semiminor_axis
                && !mb[i].is_nan()
            {
                b = mb[i];
            }
            if let Some(mo) = measured_orientation
                && !mo[i].is_nan()
            {
                o = mo[i];
            }
        }

        lons.push(lon);
        lats.push(lat);
        radii.push(rad);
        semimajor.push(a);
        semiminor.push(b);
        orient.push(o);
        initial_lons.push(lon0);
        initial_lats.push(lat0);
    }

    Ok(CoalescedCraterExportColumns {
        lons,
        lats,
        radii,
        semimajor,
        semiminor,
        orientation: orient,
        initial_lons,
        initial_lats,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tally_marks_overwritten_craters_evaluated_when_tags_complete() {
        let crater = |id| TallyCraterInput {
            id,
            lon_deg: 0.0,
            lat_deg: 0.0,
            radius: 100.0,
            multiring: false,
        };
        let craters = vec![crater(101), crater(202)];
        let elev = array![0.0, 0.0, 0.0];
        let area = array![100.0, 100.0, 100.0];
        let lon = array![0.0, 0.001, 0.002];
        let lat = array![0.0, 0.0, 0.0];
        let ff = array![[1i64, -1], [0, 2], [1, -1]];
        // Crater 101 has been completely overwritten on active faces [0, 1]; crater 202 remains; 999 is an orphan. The tags
        // of the faces are [202, 999], [202] and none.
        let offsets = [0u64, 2, 3, 3];
        let values = [202u64, 999, 202];
        let active = array![0i64, 1i64];
        let tally = |complete| {
            tally_craters(
                &craters,
                elev.view(),
                area.view(),
                lon.view(),
                lat.view(),
                ff.view(),
                &offsets,
                &values,
                1737.4e3,
                Some(active.view()),
                complete,
            )
            .unwrap()
        };

        let (meas_complete, orphans) = tally(true);
        assert!(meas_complete[0].evaluated);
        assert!(!meas_complete[0].has_tags);
        assert!(meas_complete[1].evaluated);
        assert!(meas_complete[1].has_tags);
        assert_eq!(orphans, vec![999u64]);

        // In partial-subregion mode (`tags_complete_in_active = false`), absent craters are not marked evaluated.
        let (meas_partial, _) = tally(false);
        assert!(!meas_partial[0].evaluated);
        assert!(!meas_partial[0].has_tags);
    }

    #[test]
    fn tally_reference_plane_is_unbiased_and_consistent_with_morphometry() {
        use crate::morphology::basicmoon::{
            MorphometryOverrides, MorphometrySettings, basicmoon_profile_one,
            sample_basicmoon_morphometry,
        };
        use crate::scaling::LUNAR_TRANSITION_DIAMETER;

        let diameter = 2_000.0;
        let settings = MorphometrySettings {
            valid_d_min: 0.0,
            valid_d_max: f64::INFINITY,
            compute_nominal: true,
            conserve_volume: false,
            peak_in_profile: true,
            ejecta_truncation: 20.0,
            transition_diameter: LUNAR_TRANSITION_DIAMETER,
        };
        let bm = sample_basicmoon_morphometry(
            diameter,
            "simple",
            &settings,
            &MorphometryOverrides::default(),
            0,
        )
        .crater(diameter, "simple");

        let pix = 25.0;
        let max_r = 3.2 * bm.radius;
        let n_half = (max_r / pix).ceil() as i64;
        let mut px = Vec::new();
        let mut py = Vec::new();
        let mut z = Vec::new();
        let mut dist = Vec::new();
        let mut bear = Vec::new();
        let mut area = Vec::new();
        let mut cid = Vec::new();
        for ix in -n_half..=n_half {
            for iy in -n_half..=n_half {
                let x = ix as f64 * pix;
                let y = iy as f64 * pix;
                let r = x.hypot(y);
                if r <= max_r {
                    let bg = 120.0 + 0.03 * x - 0.02 * y;
                    px.push(x);
                    py.push(y);
                    z.push(bg + basicmoon_profile_one(r, 0.0, &bm, true, true));
                    dist.push(r);
                    bear.push(x.atan2(y).to_degrees().rem_euclid(360.0));
                    area.push(pix * pix);
                    cid.push(if r <= TAG_EXTENT * bm.radius {
                        77u64
                    } else {
                        0u64
                    });
                }
            }
        }
        let n_face = z.len();
        let cid_arr = Array2::from_shape_vec((n_face, 1), cid).unwrap();
        let px_arr = Array1::from_vec(px);
        let py_arr = Array1::from_vec(py);
        let z_arr = Array1::from_vec(z);
        let dist_arr = Array1::from_vec(dist);
        let bear_arr = Array1::from_vec(bear);
        let area_arr = Array1::from_vec(area);

        let region = CountingRegionView {
            pix,
            face_area: area_arr.view(),
            face_elevation: z_arr.view(),
            face_distance: dist_arr.view(),
            face_bearing: bear_arr.view(),
            face_proj_x: Some(px_arr.view()),
            face_proj_y: Some(py_arr.view()),
            crater_id: Some(cid_arr.view()),
            desloped_face_elevation: None,
        };
        let input = MorphometryCraterInput::from_nominal(
            Some(77),
            0.0,
            0.0,
            diameter,
            Some("simple"),
            LUNAR_TRANSITION_DIAMETER,
        );
        let fast =
            measure_crater_morphometry_region(&region, &input, &MorphometryMeasureOptions::fast())
                .unwrap();
        let morph = measure_crater_morphometry_region(
            &region,
            &input,
            &MorphometryMeasureOptions::default(),
        )
        .unwrap();

        let relief = morph.depth;
        assert!(fast.rim_width.is_nan());
        assert!(fast.rim_height_std.is_nan());
        assert!(fast.radial_bins.is_empty());
        assert!(
            (fast.rim_height - morph.rim_height).abs() < 0.015 * relief,
            "fast rim_height {} vs full morphometry {}",
            fast.rim_height,
            morph.rim_height
        );
        assert!(
            (fast.floor_elevation - morph.floor_elevation).abs() < 0.015 * relief,
            "fast floor_elevation {} vs full morphometry {}",
            fast.floor_elevation,
            morph.floor_elevation
        );
    }
}
