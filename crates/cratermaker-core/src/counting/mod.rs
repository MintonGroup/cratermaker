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
use crate::surface::{GlobalConnectivity, point_distance_bearing_proj, spherical_distance_m};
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

/// Internal trait abstracting per-crater inputs for [`tally_craters_with_tags`], avoiding
/// intermediate `Vec<TallyCraterInput>` copies in [`execute_tally_ragged`].
trait TallyCraterSpec: Sync {
    fn id(&self) -> u64;
    fn as_tally_input(&self) -> TallyCraterInput;
}

impl TallyCraterSpec for TallyCraterInput {
    #[inline]
    fn id(&self) -> u64 {
        self.id
    }

    #[inline]
    fn as_tally_input(&self) -> TallyCraterInput {
        *self
    }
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
fn tally_craters_with_tags<'a, C: TallyCraterSpec>(
    craters: &[C],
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
        id_to_idx.insert(c.id(), k);
    }

    let mut tagged_faces: Vec<Vec<usize>> = vec![Vec::new(); n_craters];
    let mut orphan_set: FxHashSet<u64> = FxHashSet::default();
    let mut evaluated: Vec<bool> =
        vec![active_faces.is_none() || tags_complete_in_active; n_craters];

    if let Some(sub_faces) = active_faces {
        let mut any_evaluated = false;
        let mut scan_active = |f_raw: i64| -> Result<()> {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "active face index {f_raw} out of range [0, {n_face})"
                )));
            }
            let f = f_raw as usize;
            let stack = face_tags(f);
            if stack.is_empty() {
                return Ok(());
            }
            for &id in stack {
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
            Ok(())
        };
        if let Some(sub_slice) = sub_faces.as_slice() {
            for &f_raw in sub_slice {
                scan_active(f_raw)?;
            }
        } else {
            for &f_raw in sub_faces.iter() {
                scan_active(f_raw)?;
            }
        }
        if any_evaluated && !tags_complete_in_active {
            for f in 0..n_face {
                let stack = face_tags(f);
                if stack.is_empty() {
                    continue;
                }
                for &id in stack {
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
            let stack = face_tags(f);
            if stack.is_empty() {
                continue;
            }
            for &id in stack {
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
            let input = craters[k].as_tally_input();
            let rim = measure_single_crater_global(
                &input,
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

impl TallyCraterSpec for TallyExecutionCrater {
    #[inline]
    fn id(&self) -> u64 {
        self.id
    }

    #[inline]
    fn as_tally_input(&self) -> TallyCraterInput {
        TallyCraterInput {
            id: self.id,
            lon_deg: self.lon_deg,
            lat_deg: self.lat_deg,
            radius: self.radius,
            multiring: self.multiring,
        }
    }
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
/// 1. Measures all observed craters in parallel directly from `crater_tags`.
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
    let n_face = face_elevation.len();
    if crater_tags.n_face() != n_face {
        return Err(CratermakerError::DimensionMismatch(
            "crater_tags.n_face() must match face_elevation length".into(),
        ));
    }
    let (measurements, orphan_ids) = {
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
            None,
        )?
    };

    let mut removed_ids: Vec<u64> = orphan_ids;
    let cap = measurements.len();
    let mut measured_indices = Vec::with_capacity(cap);
    let mut measured_radius = Vec::with_capacity(cap);
    let mut measured_rim_height = Vec::with_capacity(cap);
    let mut measured_floor_elevation = Vec::with_capacity(cap);
    let mut measured_relief = Vec::with_capacity(cap);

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

/// Minimal global mesh connectivity required for 1-ring face closure during crater tagging
/// and cookie-cutting (avoiding unused `face_edge`, `face_face`, `edge_face`, and `edge_node` arrays).
#[derive(Clone, Copy, Debug)]
pub struct FaceOneRingTopology<'a> {
    pub face_node: ArrayView2<'a, i64>,
    pub node_face: ArrayView2<'a, i64>,
    pub n_face: usize,
    pub n_node: usize,
    pub fill_value: i64,
}

thread_local! {
    /// Generation-stamped scratch marks `(marks, stamp)` for `O(touched)` 1-ring face expansion.
    static RING_MARKS: RefCell<(Vec<u32>, u32)> = const { RefCell::new((Vec::new(), 0)) };
}

fn next_stamp(marks: &mut [u32], gen_id: &mut u32) -> u32 {
    if *gen_id == u32::MAX {
        marks.fill(0);
        *gen_id = 1;
    } else {
        *gen_id += 1;
    }
    *gen_id
}

/// Expand `seeds` by one vertex-sharing face ring (`seeds` union `node_face[face_node[seeds]]`),
/// returning sorted unique global face indices identical to `build_region_indices(seeds, global)?.0`
/// without computing or sorting unused node/edge arrays.
fn expand_face_1ring(seeds: &[i64], topology: &FaceOneRingTopology<'_>) -> Result<Vec<i64>> {
    if let Some(&bad) = seeds
        .iter()
        .find(|&&f| f < 0 || f as usize >= topology.n_face)
    {
        return Err(CratermakerError::IndexOutOfBounds(format!(
            "seed face index {bad} is out of range [0, {})",
            topology.n_face
        )));
    }
    if topology.face_node.nrows() != topology.n_face {
        return Err(CratermakerError::DimensionMismatch(format!(
            "face_node connectivity has {} rows, expected {}",
            topology.face_node.nrows(),
            topology.n_face
        )));
    }
    if topology.node_face.nrows() != topology.n_node {
        return Err(CratermakerError::DimensionMismatch(format!(
            "node_face connectivity has {} rows, expected {}",
            topology.node_face.nrows(),
            topology.n_node
        )));
    }

    let face_node = topology.face_node.as_standard_layout();
    let node_face = topology.node_face.as_standard_layout();
    let fnn = face_node.as_slice().expect("standard layout");
    let nf = node_face.as_slice().expect("standard layout");
    let fn_ncols = face_node.ncols();
    let nf_ncols = node_face.ncols();
    let fill = topology.fill_value;
    let n_face = topology.n_face;
    let n_node = topology.n_node;
    let need_len = n_face.max(n_node);

    RING_MARKS.with(|cell| {
        let mut guard = cell.borrow_mut();
        let (marks, gen_id) = &mut *guard;
        if marks.len() < need_len {
            marks.resize(need_len, 0);
        }

        // 1. Collect unique nodes incident to `seeds`
        let node_stamp = next_stamp(marks, gen_id);
        let mut seed_nodes: Vec<usize> = Vec::with_capacity(seeds.len() * fn_ncols.min(6));
        for &f in seeds {
            let start = f as usize * fn_ncols;
            for &v in &fnn[start..start + fn_ncols] {
                if v == fill {
                    continue;
                }
                if v < 0 || v as usize >= n_node {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "node index {v} is out of range [0, {n_node})"
                    )));
                }
                let idx = v as usize;
                if marks[idx] != node_stamp {
                    marks[idx] = node_stamp;
                    seed_nodes.push(idx);
                }
            }
        }

        // 2. Collect unique faces in `seeds` union `node_face[seed_nodes]`
        let face_stamp = next_stamp(marks, gen_id);
        let mut faces: Vec<i64> = Vec::with_capacity(seeds.len() + seed_nodes.len() * 2);
        for &f in seeds {
            let idx = f as usize;
            if marks[idx] != face_stamp {
                marks[idx] = face_stamp;
                faces.push(f);
            }
        }
        for nd in seed_nodes {
            let start = nd * nf_ncols;
            for &v in &nf[start..start + nf_ncols] {
                if v == fill {
                    continue;
                }
                if v < 0 || v as usize >= n_face {
                    return Err(CratermakerError::IndexOutOfBounds(format!(
                        "face index {v} is out of range [0, {n_face})"
                    )));
                }
                let idx = v as usize;
                if marks[idx] != face_stamp {
                    marks[idx] = face_stamp;
                    faces.push(v);
                }
            }
        }

        faces.sort_unstable();
        Ok(faces)
    })
}

/// Select the global `tag_faces` (`<= TAG_EXTENT * crater_radius` with 1-ring closure) and `interior_faces`
/// (`<= crater_radius` with 1-ring closure) using only [`FaceOneRingTopology`].
/// Returns `Ok(None)` when fewer than `min_faces` qualify for tagging.
pub fn select_crater_tag_and_interior_faces_1ring(
    base_faces: &[i64],
    face_distance: &[f64],
    region_radius: f64,
    crater_radius: f64,
    min_faces: usize,
    topology: &FaceOneRingTopology<'_>,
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
        && mask.len() != topology.n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "is_local_face length must match topology.n_face".into(),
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
        expand_face_1ring(&seeds, topology)?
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
        expand_face_1ring(&int_seeds, topology)?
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
    if global.face_edge.nrows() != global.n_face {
        return Err(CratermakerError::DimensionMismatch(format!(
            "face_edge connectivity has {} rows, expected {}",
            global.face_edge.nrows(),
            global.n_face
        )));
    }
    let topology = FaceOneRingTopology {
        face_node: global.face_node,
        node_face: global.node_face,
        n_face: global.n_face,
        n_node: global.n_node,
        fill_value: global.fill_value,
    };
    select_crater_tag_and_interior_faces_1ring(
        base_faces,
        face_distance,
        region_radius,
        crater_radius,
        min_faces,
        &topology,
        is_local_face,
    )
}

/// Per-crater input for batched [`tag_and_cookie_cut_craters_batch`] execution.
#[derive(Clone, Copy, Debug)]
pub struct BatchCraterTagInput<'a> {
    pub crater_id: u64,
    pub crater_radius: f64,
    pub crater_diameter: f64,
    pub base_faces: &'a [i64],
    pub face_distance: &'a [f64],
    pub region_radius: f64,
}

/// Selected `(tag_faces, interior_faces)` for a single crater (`None` if fewer than `min_faces` qualify).
pub type SelectedCraterFaces = Option<(Vec<i64>, Vec<i64>)>;

/// Outcome of [`tag_and_cookie_cut_craters_batch`] / [`apply_selected_batch_cookie_cutting`].
#[derive(Clone, Debug)]
pub struct BatchCookieCutResult {
    /// Selected `tag_faces` per input crater (`Some(faces)` if tagged on entry, `None` if `< min_faces`).
    pub tag_faces_per_crater: Vec<Option<Vec<i64>>>,
    /// `true` for each input crater that qualified for tagging AND was not completely overwritten by a
    /// subsequent larger crater in the same batch.
    pub survived_in_batch: Vec<bool>,
    /// Sorted unique crater IDs that were completely erased from `crater_tags` by cookie-cutting during the batch.
    pub completely_removed_ids: Vec<u64>,
}

/// Compute `(tag_faces, interior_faces)` across a batch of craters (parallelized via Rayon when `craters.len() >= 4`).
pub fn select_batch_crater_tag_and_interior_faces(
    craters: &[BatchCraterTagInput<'_>],
    min_faces: usize,
    topology: &FaceOneRingTopology<'_>,
    is_local_face: Option<&[bool]>,
) -> Result<Vec<SelectedCraterFaces>> {
    if craters.len() < 4 {
        craters
            .iter()
            .map(|c| {
                select_crater_tag_and_interior_faces_1ring(
                    c.base_faces,
                    c.face_distance,
                    c.region_radius,
                    c.crater_radius,
                    min_faces,
                    topology,
                    is_local_face,
                )
            })
            .collect()
    } else {
        craters
            .par_iter()
            .map(|c| {
                select_crater_tag_and_interior_faces_1ring(
                    c.base_faces,
                    c.face_distance,
                    c.region_radius,
                    c.crater_radius,
                    min_faces,
                    topology,
                    is_local_face,
                )
            })
            .collect()
    }
}

/// Collect sorted unique pre-existing non-zero `crater_id` tags present on any `interior_faces` of `selected`.
pub fn collect_interior_existing_ids(
    crater_tags: &RaggedFaceData,
    selected: &[SelectedCraterFaces],
) -> Result<Vec<u64>> {
    let lists = crater_tags.u64_lists()?;
    let n_face = crater_tags.n_face();
    let mut seen: FxHashSet<u64> = FxHashSet::default();
    for sel in selected.iter().flatten() {
        for &f_raw in &sel.1 {
            if f_raw < 0 || (f_raw as usize) >= n_face {
                return Err(CratermakerError::IndexOutOfBounds(format!(
                    "face index {f_raw} out of range [0, {n_face})"
                )));
            }
            let stack = &lists[f_raw as usize];
            if !stack.is_empty() {
                for &id in stack {
                    if id != 0 {
                        seen.insert(id);
                    }
                }
            }
        }
    }
    let mut out: Vec<u64> = seen.into_iter().collect();
    out.sort_unstable();
    Ok(out)
}

/// Apply sequential emplacement tagging and size-gated cookie-cutting (`obs_d < crater_diameter`)
/// across `craters` onto `crater_tags`, preserving exact single-crater `Counting.add` semantics.
pub fn apply_selected_batch_cookie_cutting(
    craters: &[BatchCraterTagInput<'_>],
    selected: Vec<SelectedCraterFaces>,
    crater_tags: &mut RaggedFaceData,
    existing_obs_diameters: &[(u64, f64)],
    existing_tag_faces: Vec<(u64, Vec<usize>)>,
) -> Result<BatchCookieCutResult> {
    let m = craters.len();
    if selected.len() != m {
        return Err(CratermakerError::DimensionMismatch(
            "craters and selected must have equal length".into(),
        ));
    }
    let mut obs_diameters: FxHashMap<u64, f64> =
        FxHashMap::with_capacity_and_hasher(existing_obs_diameters.len() + m, Default::default());
    for &(id, d) in existing_obs_diameters {
        obs_diameters.insert(id, d);
    }
    let mut known_tag_faces: FxHashMap<u64, Vec<usize>> =
        FxHashMap::with_capacity_and_hasher(existing_tag_faces.len() + m, Default::default());
    for (id, tf) in existing_tag_faces {
        known_tag_faces.insert(id, tf);
    }
    let mut tag_faces_per_crater: Vec<Option<Vec<i64>>> = Vec::with_capacity(m);
    let mut survived_by_id: FxHashMap<u64, usize> =
        FxHashMap::with_capacity_and_hasher(m, Default::default());
    let mut completely_removed: FxHashSet<u64> = FxHashSet::default();

    for (k, (c, sel)) in craters.iter().zip(selected).enumerate() {
        let Some((tag_faces, interior_faces)) = sel else {
            tag_faces_per_crater.push(None);
            continue;
        };

        let tag_usize: Vec<usize> = tag_faces.iter().map(|&f| f as usize).collect();
        crater_tags.push_u64(&tag_usize, c.crater_id)?;
        obs_diameters.insert(c.crater_id, c.crater_diameter);
        known_tag_faces.insert(c.crater_id, tag_usize);
        survived_by_id.insert(c.crater_id, k);
        completely_removed.remove(&c.crater_id);
        tag_faces_per_crater.push(Some(tag_faces));

        if !interior_faces.is_empty() {
            let int_usize: Vec<usize> = interior_faces.iter().map(|&f| f as usize).collect();
            let unique_ids = crater_tags.unique_u64(Some(&int_usize))?;
            if !unique_ids.is_empty() {
                let mut removes: Vec<u64> = Vec::new();
                for uid in unique_ids {
                    if uid == c.crater_id {
                        continue;
                    }
                    if let Some(&obs_d) = obs_diameters.get(&uid)
                        && obs_d < c.crater_diameter
                    {
                        removes.push(uid);
                    }
                }
                if !removes.is_empty() {
                    crater_tags.remove_u64(&removes, Some(&int_usize))?;
                    for rem_id in removes {
                        let tf_slice = known_tag_faces.get(&rem_id).map(Vec::as_slice);
                        let still_present = crater_tags.contains_u64(rem_id, tf_slice)?;
                        if !still_present {
                            obs_diameters.remove(&rem_id);
                            known_tag_faces.remove(&rem_id);
                            survived_by_id.remove(&rem_id);
                            completely_removed.insert(rem_id);
                        }
                    }
                }
            }
        }
    }

    let survived_in_batch: Vec<bool> = (0..m)
        .map(|k| {
            tag_faces_per_crater[k].is_some()
                && survived_by_id.get(&craters[k].crater_id) == Some(&k)
        })
        .collect();
    let mut completely_removed_ids: Vec<u64> = completely_removed.into_iter().collect();
    completely_removed_ids.sort_unstable();
    Ok(BatchCookieCutResult {
        tag_faces_per_crater,
        survived_in_batch,
        completely_removed_ids,
    })
}

/// Select `tag_faces` / `interior_faces` and apply sequential emplacement cookie-cutting for a batch of craters.
pub fn tag_and_cookie_cut_craters_batch(
    craters: &[BatchCraterTagInput<'_>],
    min_faces: usize,
    topology: &FaceOneRingTopology<'_>,
    is_local_face: Option<&[bool]>,
    crater_tags: &mut RaggedFaceData,
    existing_obs_diameters: &[(u64, f64)],
    existing_tag_faces: Vec<(u64, Vec<usize>)>,
) -> Result<BatchCookieCutResult> {
    let selected =
        select_batch_crater_tag_and_interior_faces(craters, min_faces, topology, is_local_face)?;
    apply_selected_batch_cookie_cutting(
        craters,
        selected,
        crater_tags,
        existing_obs_diameters,
        existing_tag_faces,
    )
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

    #[test]
    fn batch_cookie_cutting_and_1ring_match_sequential() {
        use crate::surface::build_region_indices;
        use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
        use crate::surface::meshgen::build_icosphere_voronoi;
        use crate::surface::ragged::RaggedDtype;

        let mesh = build_icosphere_voronoi(2, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity).unwrap();
        let g = SurfaceGrid::from_topology(
            Array1::from(mesh.node_lon),
            Array1::from(mesh.node_lat),
            fnc,
        )
        .unwrap();

        let global = GlobalConnectivity {
            face_edge: g.face_edge_connectivity.view(),
            face_node: g.face_node_connectivity.view(),
            face_face: g.face_face_connectivity.view(),
            node_face: g.node_face_connectivity.view(),
            edge_face: g.edge_face_connectivity.view(),
            edge_node: g.edge_node_connectivity.view(),
            n_face: g.n_face,
            n_node: g.n_node,
            n_edge: g.n_edge,
            fill_value: INT_FILL_VALUE,
        };
        let topo = FaceOneRingTopology {
            face_node: g.face_node_connectivity.view(),
            node_face: g.node_face_connectivity.view(),
            n_face: g.n_face,
            n_node: g.n_node,
            fill_value: INT_FILL_VALUE,
        };

        for seeds in [&[0i64][..], &[0, 5, 19][..], &[3, 4, 5, 6, 7, 8][..]] {
            let expected = build_region_indices(ArrayView1::from(seeds), &global)
                .unwrap()
                .0;
            let got = expand_face_1ring(seeds, &topo).unwrap();
            assert_eq!(got, expected);
        }

        let body_r = 1000.0;
        let all_faces: Vec<i64> = (0..g.n_face as i64).collect();
        let dists_from = |lon_deg: f64, lat_deg: f64| -> Vec<f64> {
            (0..g.n_face)
                .map(|f| {
                    spherical_distance_m((lon_deg, lat_deg), (g.face_lon[f], g.face_lat[f]), body_r)
                })
                .collect()
        };

        // c1: small crater at (0,0), c2: larger crater at (0,0) overwriting c1,
        // c3: medium crater nearby partially overlapped by c4 (larger), c5: smaller inside c4 (does NOT erase c4!)
        let d1 = dists_from(0.0, 0.0);
        let d2 = dists_from(0.0, 0.0);
        let d3 = dists_from(25.0, 0.0);
        let d4 = dists_from(40.0, 0.0);
        let d5 = dists_from(40.0, 0.0);

        let inputs = [
            BatchCraterTagInput {
                crater_id: 10,
                crater_radius: 220.0,
                crater_diameter: 440.0,
                base_faces: &all_faces,
                face_distance: &d1,
                region_radius: 1500.0,
            },
            BatchCraterTagInput {
                crater_id: 20,
                crater_radius: 450.0,
                crater_diameter: 900.0,
                base_faces: &all_faces,
                face_distance: &d2,
                region_radius: 1500.0,
            },
            BatchCraterTagInput {
                crater_id: 30,
                crater_radius: 300.0,
                crater_diameter: 600.0,
                base_faces: &all_faces,
                face_distance: &d3,
                region_radius: 1500.0,
            },
            BatchCraterTagInput {
                crater_id: 40,
                crater_radius: 380.0,
                crater_diameter: 760.0,
                base_faces: &all_faces,
                face_distance: &d4,
                region_radius: 1500.0,
            },
            BatchCraterTagInput {
                crater_id: 50,
                crater_radius: 210.0,
                crater_diameter: 420.0,
                base_faces: &all_faces,
                face_distance: &d5,
                region_radius: 1500.0,
            },
        ];

        // Run 1-by-1 vs 5-at-once and verify identical per-face stacks and survival/removal sets
        let mut tags_seq =
            RaggedFaceData::new_scalar(g.n_face, RaggedDtype::U64, Default::default());
        let mut obs_d_seq: FxHashMap<u64, f64> = FxHashMap::default();
        let mut tf_seq: FxHashMap<u64, Vec<usize>> = FxHashMap::default();
        for inp in &inputs {
            let obs_vec: Vec<(u64, f64)> = obs_d_seq.iter().map(|(&k, &v)| (k, v)).collect();
            let tf_vec: Vec<(u64, Vec<usize>)> =
                tf_seq.iter().map(|(&k, v)| (k, v.clone())).collect();
            let r = tag_and_cookie_cut_craters_batch(
                std::slice::from_ref(inp),
                3,
                &topo,
                None,
                &mut tags_seq,
                &obs_vec,
                tf_vec,
            )
            .unwrap();
            for rem in &r.completely_removed_ids {
                obs_d_seq.remove(rem);
                tf_seq.remove(rem);
            }
            if r.survived_in_batch[0] {
                obs_d_seq.insert(inp.crater_id, inp.crater_diameter);
                let tf: Vec<usize> = r.tag_faces_per_crater[0]
                    .as_ref()
                    .unwrap()
                    .iter()
                    .map(|&f| f as usize)
                    .collect();
                tf_seq.insert(inp.crater_id, tf);
            }
        }

        let mut tags_batch =
            RaggedFaceData::new_scalar(g.n_face, RaggedDtype::U64, Default::default());
        let res_batch = tag_and_cookie_cut_craters_batch(
            &inputs,
            3,
            &topo,
            None,
            &mut tags_batch,
            &[],
            Vec::new(),
        )
        .unwrap();

        assert_eq!(
            tags_seq.u64_lists().unwrap(),
            tags_batch.u64_lists().unwrap()
        );
        assert!(res_batch.completely_removed_ids.contains(&10));
        assert!(!res_batch.survived_in_batch[0]);
        assert!(res_batch.survived_in_batch[1]);
        assert!(res_batch.survived_in_batch[3]);
        assert!(res_batch.survived_in_batch[4]);
    }
}
