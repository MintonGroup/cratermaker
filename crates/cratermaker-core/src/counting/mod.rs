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
    measure_craters_morphometry_global_cancellable,
};

use crate::crater::Crater;
use crate::surface::{fit_reference_plane, point_distance_bearing_proj};
use crate::{CratermakerError, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use rim::{RimMeasurement, measure_rim};
use rustc_hash::{FxHashMap, FxHashSet};
use std::cell::RefCell;
use std::collections::VecDeque;
use std::sync::atomic::AtomicBool;

/// The reference plane of a crater is fitted to the faces within this many of its original radii.
const REFERENCE_RADIUS_RATIO: f64 = 2.0;
/// Faces are tagged with the id of a crater out to this many of its original radii, which is as far as its rim can be measured.
pub const TAG_EXTENT: f64 = 1.5;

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

/// Measure the rim crest and floor of a crater (see `rim::measure_rim`) on a `CountingRegionView`, from the faces tagged with it.
/// If `desloped_face_elevation` is not given and `(face_proj_x, face_proj_y)` are, the robust reference plane is fitted within
/// `REFERENCE_RADIUS_RATIO` of the crater's radius.
pub fn measure_crater_region(
    region: &CountingRegionView<'_>,
    crater: &Crater,
) -> Result<RimMeasurement> {
    let ids = region
        .crater_id
        .as_ref()
        .ok_or_else(|| CratermakerError::InvalidInput("crater_id required".into()))?;
    let n_face = region.face_elevation.len();
    if ids.nrows() != n_face
        || region.face_distance.len() != n_face
        || region.face_bearing.len() != n_face
    {
        return Err(CratermakerError::DimensionMismatch(
            "inconsistent region array lengths".into(),
        ));
    }
    let computed_desloped: Option<Vec<f64>> = match (
        region.desloped_face_elevation,
        region.face_proj_x,
        region.face_proj_y,
    ) {
        (None, Some(px), Some(py)) => fit_reference_plane(
            px,
            py,
            region.face_elevation,
            region.face_distance,
            REFERENCE_RADIUS_RATIO * crater.radius,
        )
        .map(|(a, b, c)| {
            (0..n_face)
                .map(|i| region.face_elevation[i] - (a * px[i] + b * py[i] + c))
                .collect()
        }),
        _ => None,
    };

    let mut z_tagged = Vec::new();
    let mut d_tagged = Vec::new();
    let mut b_tagged = Vec::new();
    let mut area_sum = 0.0;
    let mut area_cnt = 0usize;
    for f in 0..n_face {
        if !ids.row(f).iter().any(|&id| id == crater.id) {
            continue;
        }
        z_tagged.push(match (region.desloped_face_elevation, &computed_desloped) {
            (Some(desloped), _) => desloped[f],
            (None, Some(desloped)) => desloped[f],
            (None, None) => region.face_elevation[f],
        });
        d_tagged.push(region.face_distance[f]);
        b_tagged.push(region.face_bearing[f].to_radians());
        if let Some(&a) = region.face_area.get(f)
            && a > 0.0
            && a.is_finite()
        {
            area_sum += a;
            area_cnt += 1;
        }
    }
    let pix = if area_cnt > 0 {
        (area_sum / area_cnt as f64).sqrt()
    } else {
        region.pix
    };
    measure_rim(
        &z_tagged,
        &d_tagged,
        &b_tagged,
        pix,
        crater.radius,
        crater.morphology_type == "multiring",
    )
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

    let ref_radius = REFERENCE_RADIUS_RATIO * crater.radius;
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
                let (dist_nb, _, px_nb, py_nb) = point_distance_bearing_proj(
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
    check_cancelled(cancel)?;
    let n_face = face_elevation.len();
    if face_area.len() != n_face
        || face_lon.len() != n_face
        || face_lat.len() != n_face
        || face_face_connectivity.nrows() != n_face
        || crater_id_offsets.len() != n_face + 1
    {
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
}
