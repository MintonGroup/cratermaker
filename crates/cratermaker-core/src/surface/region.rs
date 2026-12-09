//! Local surface region indexing, connectivity remapping, and parallel batch preparation.

use crate::surface::geodesy::{compute_distances_and_bearings, normalize_coords_deg_one};
use crate::surface::grid::SurfaceGrid;
use crate::surface::kdtree::SphericalKDTree;
use crate::{CratermakerError, Result};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::f64::consts::PI;

/// Prepared local region connectivity and projected face/node coordinates for one crater region.
pub struct PreparedRegion {
    pub connectivity: LocalConnectivity,
    pub face_distance: Array1<f64>,
    pub face_bearing: Array1<f64>,
    pub face_proj_x: Array1<f64>,
    pub face_proj_y: Array1<f64>,
    pub node_distance: Array1<f64>,
    pub node_bearing: Array1<f64>,
    pub node_proj_x: Array1<f64>,
    pub node_proj_y: Array1<f64>,
}

/// Prepared local region including pre-sliced geometric metrics (`face_area`, `face_lon`, `face_lat`,
/// `edge_length`, `edge_face_distance`) so downstream crater/diffusion kernels never slice parent NumPy arrays.
pub struct PreparedRegionWithMetrics {
    pub region: PreparedRegion,
    pub face_area: Array1<f64>,
    pub face_lon: Array1<f64>,
    pub face_lat: Array1<f64>,
    pub edge_length: Array1<f64>,
    pub edge_face_distance: Array1<f64>,
}

/// Outcome of extracting region indices around one `(lon_deg, lat_deg)` center.
pub enum ExtractedRegionIndices {
    /// No mesh faces lay inside the requested cap (and `at_least_one_face` was `false`).
    Empty,
    /// Cap spans the entire sphere (`region_radius / body_radius >= pi`).
    Full,
    /// Subset region `(face_indices, node_indices, edge_indices)`.
    Local(RegionIndices),
}

const POLE_MARGIN_DEG: f64 = 1.0e-5;

/// Validate and normalize an input `(lon_deg, lat_deg)` pair identically to Python `validate_and_normalize_location`.
#[inline]
pub fn validate_and_normalize_location_deg(lon_deg: f64, lat_deg: f64) -> Result<(f64, f64)> {
    if !lon_deg.is_finite() || !lat_deg.is_finite() {
        return Err(CratermakerError::InvalidInput(format!(
            "location must be finite, got (lon, lat) = ({lon_deg}, {lat_deg})"
        )));
    }
    if lat_deg.abs() > 90.0 {
        return Err(CratermakerError::InvalidInput(format!(
            "latitude {lat_deg} is beyond +/-90 degrees: locations are (longitude, latitude), check that they are not swapped"
        )));
    }
    let clamped_lat = if lat_deg.abs() > 90.0 - POLE_MARGIN_DEG {
        lat_deg.signum() * (90.0 - POLE_MARGIN_DEG)
    } else {
        lat_deg
    };
    Ok(normalize_coords_deg_one(lon_deg, clamped_lat))
}

/// Validate locations, query `kdtree` for seed faces, and expand buffered `(face, node, edge)` indices
/// across an entire batch in parallel via Rayon.
pub fn extract_region_indices_batch(
    grid: &SurfaceGrid,
    kdtree: &SphericalKDTree,
    locations_deg: &[(f64, f64)],
    region_radii_m: &[f64],
    body_radius_m: f64,
    at_least_one_face: bool,
) -> Result<Vec<((f64, f64), ExtractedRegionIndices)>> {
    let n = locations_deg.len();
    if region_radii_m.len() != n {
        return Err(CratermakerError::DimensionMismatch(format!(
            "locations length ({n}) != region_radii length ({})",
            region_radii_m.len()
        )));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    let global = grid.global_connectivity();
    let inv_r = 1.0 / body_radius_m;

    let extract_one = |i: usize| -> Result<((f64, f64), ExtractedRegionIndices)> {
        let (lon_in, lat_in) = locations_deg[i];
        let loc = validate_and_normalize_location_deg(lon_in, lat_in)?;
        let ang = region_radii_m[i] * inv_r;
        if ang >= PI {
            return Ok((loc, ExtractedRegionIndices::Full));
        }
        let mut seeds = kdtree.query_radius(loc.0, loc.1, ang);
        if seeds.is_empty() {
            if at_least_one_face {
                let nf = kdtree.query_nearest(loc.0, loc.1);
                if nf >= 0 {
                    seeds.push(nf);
                } else {
                    return Ok((loc, ExtractedRegionIndices::Empty));
                }
            } else {
                return Ok((loc, ExtractedRegionIndices::Empty));
            }
        }
        let expanded = build_region_indices_slice(&seeds, &global)?;
        Ok((loc, ExtractedRegionIndices::Local(expanded)))
    };

    if n < 8 {
        (0..n).map(extract_one).collect()
    } else {
        (0..n).into_par_iter().map(extract_one).collect()
    }
}

/// Prepare a batch of local regions (including 1-element batches) directly from a [`SurfaceGrid`]
/// and precomputed global metrics, slicing `face_area`, `face_lon`, `face_lat`, `edge_length`, and
/// `edge_face_distance` inside the same Rayon task.
#[allow(clippy::too_many_arguments)]
pub fn prepare_regions_with_metrics_batch(
    grid: &SurfaceGrid,
    face_indices_list: &[ArrayView1<'_, i64>],
    node_indices_list: &[ArrayView1<'_, i64>],
    edge_indices_list: &[ArrayView1<'_, i64>],
    origins: &[(f64, f64)],
    radius: f64,
    face_area_m2: ArrayView1<'_, f64>,
    edge_length_m: ArrayView1<'_, f64>,
    edge_face_distance_m: ArrayView1<'_, f64>,
) -> Result<Vec<PreparedRegionWithMetrics>> {
    let n = face_indices_list.len();
    if node_indices_list.len() != n || edge_indices_list.len() != n || origins.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "prepare_regions_with_metrics_batch input list length mismatch".to_string(),
        ));
    }
    if face_area_m2.len() != grid.n_face
        || edge_length_m.len() != grid.n_edge
        || edge_face_distance_m.len() != grid.n_edge
    {
        return Err(CratermakerError::DimensionMismatch(
            "prepare_regions_with_metrics_batch metric array length mismatch".to_string(),
        ));
    }
    let global = grid.global_connectivity();
    let flon = grid.face_lon.view();
    let flat = grid.face_lat.view();
    let nlon = grid.node_lon.view();
    let nlat = grid.node_lat.view();

    let prep_one = |k: usize| -> Result<PreparedRegionWithMetrics> {
        let fi = face_indices_list[k];
        let ni = node_indices_list[k];
        let ei = edge_indices_list[k];
        let connectivity = build_local_connectivity(fi, ni, ei, &global)?;
        let orig = origins[k];
        let (fd, fb, fx, fy) = compute_distances_and_bearings(
            flon,
            flat,
            Some(fi),
            Some(orig),
            Some(orig),
            radius,
            true,
        )?;
        let (nd, nb, nx, ny) = compute_distances_and_bearings(
            nlon,
            nlat,
            Some(ni),
            Some(orig),
            Some(orig),
            radius,
            true,
        )?;
        let face_area = Array1::from_iter(fi.iter().map(|&idx| face_area_m2[idx as usize]));
        let face_lon = Array1::from_iter(fi.iter().map(|&idx| flon[idx as usize]));
        let face_lat = Array1::from_iter(fi.iter().map(|&idx| flat[idx as usize]));
        let edge_length = Array1::from_iter(ei.iter().map(|&idx| edge_length_m[idx as usize]));
        let edge_face_distance =
            Array1::from_iter(ei.iter().map(|&idx| edge_face_distance_m[idx as usize]));

        Ok(PreparedRegionWithMetrics {
            region: PreparedRegion {
                connectivity,
                face_distance: fd.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face distances".to_string())
                })?,
                face_bearing: fb.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face bearings".to_string())
                })?,
                face_proj_x: fx.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face proj_x".to_string())
                })?,
                face_proj_y: fy.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face proj_y".to_string())
                })?,
                node_distance: nd.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node distances".to_string())
                })?,
                node_bearing: nb.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node bearings".to_string())
                })?,
                node_proj_x: nx.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node proj_x".to_string())
                })?,
                node_proj_y: ny.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node proj_y".to_string())
                })?,
            },
            face_area,
            face_lon,
            face_lat,
            edge_length,
            edge_face_distance,
        })
    };

    let total_faces: usize = face_indices_list.iter().map(|a| a.len()).sum();
    if n < 2 || (n <= 4 && total_faces < 1024) {
        (0..n).map(prep_one).collect()
    } else {
        (0..n).into_par_iter().map(prep_one).collect()
    }
}

/// Global `(face_indices, node_indices, edge_indices)` for a local region.
pub type RegionIndices = (Vec<i64>, Vec<i64>, Vec<i64>);

/// Build global `(face, node, edge)` index lists for a batch of seed-face slices in parallel via Rayon.
pub fn build_region_indices_batch(
    seed_faces_list: &[ArrayView1<'_, i64>],
    global: &GlobalConnectivity<'_>,
) -> Result<Vec<RegionIndices>> {
    seed_faces_list
        .par_iter()
        .map(|sf| build_region_indices(*sf, global))
        .collect()
}

/// Build local connectivity and face/node distances, bearings, and projections for a batch of regions in parallel via Rayon.
#[allow(clippy::too_many_arguments)]
pub fn prepare_regions_batch(
    face_indices_list: &[ArrayView1<'_, i64>],
    node_indices_list: &[ArrayView1<'_, i64>],
    edge_indices_list: &[ArrayView1<'_, i64>],
    origins: &[(f64, f64)],
    face_lon: ArrayView1<'_, f64>,
    face_lat: ArrayView1<'_, f64>,
    node_lon: ArrayView1<'_, f64>,
    node_lat: ArrayView1<'_, f64>,
    radius: f64,
    global: &GlobalConnectivity<'_>,
) -> Result<Vec<PreparedRegion>> {
    let n = face_indices_list.len();
    if node_indices_list.len() != n || edge_indices_list.len() != n || origins.len() != n {
        return Err(CratermakerError::DimensionMismatch(
            "prepare_regions_batch input list length mismatch".to_string(),
        ));
    }
    (0..n)
        .into_par_iter()
        .map(|k| {
            let connectivity = build_local_connectivity(
                face_indices_list[k],
                node_indices_list[k],
                edge_indices_list[k],
                global,
            )?;
            let orig = origins[k];
            let (fd, fb, fx, fy) = compute_distances_and_bearings(
                face_lon,
                face_lat,
                Some(face_indices_list[k]),
                Some(orig),
                Some(orig),
                radius,
                true,
            )?;
            let (nd, nb, nx, ny) = compute_distances_and_bearings(
                node_lon,
                node_lat,
                Some(node_indices_list[k]),
                Some(orig),
                Some(orig),
                radius,
                true,
            )?;
            Ok(PreparedRegion {
                connectivity,
                face_distance: fd.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face distances".to_string())
                })?,
                face_bearing: fb.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face bearings".to_string())
                })?,
                face_proj_x: fx.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face proj_x".to_string())
                })?,
                face_proj_y: fy.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing face proj_y".to_string())
                })?,
                node_distance: nd.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node distances".to_string())
                })?,
                node_bearing: nb.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node bearings".to_string())
                })?,
                node_proj_x: nx.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node proj_x".to_string())
                })?,
                node_proj_y: ny.ok_or_else(|| {
                    CratermakerError::InvalidInput("missing node proj_y".to_string())
                })?,
            })
        })
        .collect()
}

thread_local! {
    // Reusable global-to-local index map for `remap_connectivity_to_local` and `build_local_connectivity`.
    // Sized to the largest global index domain seen so far and kept at -1 between calls, so each call costs
    // O(number of entries touched) rather than O(mesh size).
    static REMAP_SCRATCH: std::cell::RefCell<Vec<i64>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// RAII guard that temporarily moves a thread-local `Vec<T>` out of its `RefCell` and returns it on drop.
///
/// Releasing the `RefCell` borrow immediately before returning makes the scratch buffer re-entrant under
/// Rayon work-stealing (e.g. when `build_local_connectivity` runs inside a parallel batch and invokes
/// `remap_rows`, which itself uses `par_chunks_mut`).
struct ScratchVecGuard<T: 'static> {
    slot: &'static std::thread::LocalKey<std::cell::RefCell<Vec<T>>>,
    buf: Vec<T>,
}

impl<T: 'static> ScratchVecGuard<T> {
    fn take(slot: &'static std::thread::LocalKey<std::cell::RefCell<Vec<T>>>) -> Self {
        let buf = slot.with(|cell| std::mem::take(&mut *cell.borrow_mut()));
        Self { slot, buf }
    }
}

impl<T: 'static> std::ops::Deref for ScratchVecGuard<T> {
    type Target = Vec<T>;
    fn deref(&self) -> &Self::Target {
        &self.buf
    }
}

impl<T: 'static> std::ops::DerefMut for ScratchVecGuard<T> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.buf
    }
}

impl<T: 'static> Drop for ScratchVecGuard<T> {
    fn drop(&mut self) {
        let buf = std::mem::take(&mut self.buf);
        let _ = self.slot.try_with(|cell| {
            let mut cur = cell.borrow_mut();
            if buf.capacity() >= cur.capacity() {
                *cur = buf;
            }
        });
    }
}

/// Extracts rows of a global connectivity array and remaps their values from global to local indices.
///
/// Row `i` of the output is row `row_indices[i]` of `connectivity`, with each value `v` replaced by the position of `v` in
/// `value_indices` (if `v` appears more than once, its last position is used). Values equal to `fill_value`, values outside the
/// range `[0, total_value_size)`, and values not present in `value_indices` are set to `fill_value`.
///
/// # Arguments
///
/// * `connectivity` - The global 2D connectivity array of shape (N, K).
/// * `row_indices` - Global indices of the rows to retain.
/// * `value_indices` - Global indices of the value domain, whose positions become the local indices (e.g., the face indices).
/// * `total_value_size` - Total number of items in the global value domain (e.g., the total number of faces).
/// * `fill_value` - Fill value marking invalid entries.
///
/// # Returns
///
/// * A 2D array of shape (len(row_indices), K) of local indices, or an error if a row index is out of range.
pub fn remap_connectivity_to_local(
    connectivity: ArrayView2<'_, i64>,
    row_indices: ArrayView1<'_, i64>,
    value_indices: ArrayView1<'_, i64>,
    total_value_size: usize,
    fill_value: i64,
) -> Result<Array2<i64>> {
    let rows = to_row_indices(row_indices, connectivity.nrows())?;
    let mut map = ScratchVecGuard::take(&REMAP_SCRATCH);
    Ok(with_value_map(
        &mut map,
        value_indices,
        total_value_size,
        |map| remap_rows(connectivity, &rows, map, total_value_size, fill_value),
    ))
}

/// Converts non-negative row indices in `[0, n_rows)` to `usize`.
fn to_row_indices(row_indices: ArrayView1<'_, i64>, n_rows: usize) -> Result<Vec<usize>> {
    row_indices
        .iter()
        .map(|&r| {
            if r >= 0 && (r as usize) < n_rows {
                Ok(r as usize)
            } else {
                Err(CratermakerError::IndexOutOfBounds(format!(
                    "row index {r} is out of bounds for connectivity with {n_rows} rows"
                )))
            }
        })
        .collect()
}

/// Fills the global-to-local map for `value_indices`, runs `f` with it, and restores the map to all -1 afterwards.
///
/// The map must be all -1 on entry. Each value `v` in `[0, total_value_size)` maps to its position in `value_indices` (the last
/// position, if it appears more than once).
fn with_value_map<T>(
    map: &mut Vec<i64>,
    value_indices: ArrayView1<'_, i64>,
    total_value_size: usize,
    f: impl FnOnce(&[i64]) -> T,
) -> T {
    if map.len() < total_value_size {
        map.resize(total_value_size, -1);
    }
    let in_domain = |v: i64| v >= 0 && (v as usize) < total_value_size;
    for (local, &v) in value_indices.iter().enumerate() {
        if in_domain(v) {
            map[v as usize] = local as i64;
        }
    }
    let result = f(map);
    for &v in value_indices.iter() {
        if in_domain(v) {
            map[v as usize] = -1;
        }
    }
    result
}

/// Extracts `rows` of `connectivity`, mapping each value through `map` (global to local index, -1 if absent). Values equal to
/// `fill_value`, outside `[0, total_value_size)`, or absent from the map become `fill_value`.
fn remap_rows(
    connectivity: ArrayView2<'_, i64>,
    rows: &[usize],
    map: &[i64],
    total_value_size: usize,
    fill_value: i64,
) -> Array2<i64> {
    let in_domain = |v: i64| v >= 0 && (v as usize) < total_value_size;
    let ncols = connectivity.ncols();
    let mut data = vec![fill_value; rows.len() * ncols];
    if ncols > 0 {
        if rows.len() <= REMAP_MIN_PAR_ROWS
            || (rayon::current_thread_index().is_some() && rows.len() < 32_768)
        {
            for (out_row, &r) in data.chunks_mut(ncols).zip(rows.iter()) {
                for (o, &v) in out_row.iter_mut().zip(connectivity.row(r).iter()) {
                    if v != fill_value && in_domain(v) {
                        let local = map[v as usize];
                        if local >= 0 {
                            *o = local;
                        }
                    }
                }
            }
        } else {
            data.par_chunks_mut(ncols)
                .zip(rows.par_iter())
                .with_min_len(REMAP_MIN_PAR_ROWS)
                .for_each(|(out_row, &r)| {
                    for (o, &v) in out_row.iter_mut().zip(connectivity.row(r).iter()) {
                        if v != fill_value && in_domain(v) {
                            let local = map[v as usize];
                            if local >= 0 {
                                *o = local;
                            }
                        }
                    }
                });
        }
    }
    Array2::from_shape_vec((rows.len(), ncols), data).expect("the shape matches the data length")
}

/// Minimum number of rows per rayon task in `remap_rows`.
const REMAP_MIN_PAR_ROWS: usize = 4096;

/// The global connectivity arrays of a surface mesh.
pub struct GlobalConnectivity<'a> {
    pub face_edge: ArrayView2<'a, i64>,
    pub face_node: ArrayView2<'a, i64>,
    pub face_face: ArrayView2<'a, i64>,
    pub node_face: ArrayView2<'a, i64>,
    pub edge_face: ArrayView2<'a, i64>,
    pub edge_node: ArrayView2<'a, i64>,
    pub n_face: usize,
    pub n_node: usize,
    pub n_edge: usize,
    pub fill_value: i64,
}

/// The six connectivity arrays of a local region, in local indices.
pub struct LocalConnectivity {
    pub face_edge: Array2<i64>,
    pub face_node: Array2<i64>,
    pub face_face: Array2<i64>,
    pub node_face: Array2<i64>,
    pub edge_face: Array2<i64>,
    pub edge_node: Array2<i64>,
}

/// Builds all six local connectivity arrays of a region in one pass.
///
/// Each output is identical to calling `remap_connectivity_to_local` with the corresponding rows and value domain (for example,
/// `face_edge` uses the face indices as rows and the edge indices as values). Doing them together means the global-to-local map
/// of each value domain (faces, nodes, edges) is built once rather than once per array.
pub fn build_local_connectivity(
    face_indices: ArrayView1<'_, i64>,
    node_indices: ArrayView1<'_, i64>,
    edge_indices: ArrayView1<'_, i64>,
    global: &GlobalConnectivity<'_>,
) -> Result<LocalConnectivity> {
    let fill = global.fill_value;
    let face_rows = to_row_indices(face_indices, global.n_face)?;
    let node_rows = to_row_indices(node_indices, global.n_node)?;
    let edge_rows = to_row_indices(edge_indices, global.n_edge)?;
    for (name, conn, n) in [
        ("face_edge", &global.face_edge, global.n_face),
        ("face_node", &global.face_node, global.n_face),
        ("face_face", &global.face_face, global.n_face),
        ("node_face", &global.node_face, global.n_node),
        ("edge_face", &global.edge_face, global.n_edge),
        ("edge_node", &global.edge_node, global.n_edge),
    ] {
        if conn.nrows() != n {
            return Err(CratermakerError::DimensionMismatch(format!(
                "{name} connectivity has {} rows, expected {n}",
                conn.nrows()
            )));
        }
    }

    let mut map = ScratchVecGuard::take(&REMAP_SCRATCH);
    // Values that are faces
    let (face_face, node_face, edge_face) =
        with_value_map(&mut map, face_indices, global.n_face, |map| {
            (
                remap_rows(global.face_face, &face_rows, map, global.n_face, fill),
                remap_rows(global.node_face, &node_rows, map, global.n_face, fill),
                remap_rows(global.edge_face, &edge_rows, map, global.n_face, fill),
            )
        });
    // Values that are nodes
    let (face_node, edge_node) = with_value_map(&mut map, node_indices, global.n_node, |map| {
        (
            remap_rows(global.face_node, &face_rows, map, global.n_node, fill),
            remap_rows(global.edge_node, &edge_rows, map, global.n_node, fill),
        )
    });
    // Values that are edges
    let face_edge = with_value_map(&mut map, edge_indices, global.n_edge, |map| {
        remap_rows(global.face_edge, &face_rows, map, global.n_edge, fill)
    });
    Ok(LocalConnectivity {
        face_edge,
        face_node,
        face_face,
        node_face,
        edge_face,
        edge_node,
    })
}

/// A [`UniqueCollector`] that has collected at least `1 / DENSE_COLLECTION_DIVISOR` of its index domain produces its sorted
/// output by scanning the marks rather than sorting. Around this point the two cost about the same.
const DENSE_COLLECTION_DIVISOR: usize = 32;

thread_local! {
    // Reusable membership marks for `build_region_indices`. Sized to the largest index domain seen so far and kept all-false
    // between uses, so each use costs O(number of entries touched) rather than O(mesh size).
    static UNIQUE_MARKS: std::cell::RefCell<Vec<bool>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Accumulates the sorted, unique values of a set of global indices, equivalent to `np.unique` with the fill value removed.
///
/// Membership is tracked in a reusable mark array (all-false on entry, restored to all-false by `finish`), so the cost is
/// proportional to the number of values added, not to the size of the mesh.
struct UniqueCollector<'m> {
    marks: &'m mut Vec<bool>,
    out: Vec<i64>,
    n_total: usize,
    fill_value: i64,
    error: Option<String>,
    what: &'static str,
}

impl<'m> UniqueCollector<'m> {
    fn new(marks: &'m mut Vec<bool>, n_total: usize, fill_value: i64, what: &'static str) -> Self {
        if marks.len() < n_total {
            marks.resize(n_total, false);
        }
        Self {
            marks,
            out: Vec::new(),
            n_total,
            fill_value,
            error: None,
            what,
        }
    }

    #[inline]
    fn add(&mut self, v: i64) {
        if v == self.fill_value {
            return;
        }
        if v < 0 || v as usize >= self.n_total {
            if self.error.is_none() {
                self.error = Some(format!(
                    "{} index {v} is out of range [0, {})",
                    self.what, self.n_total
                ));
            }
            return;
        }
        let m = &mut self.marks[v as usize];
        if !*m {
            *m = true;
            self.out.push(v);
        }
    }

    /// Adds every value in the given rows of a row-major connectivity array with `ncols` columns.
    fn add_rows(&mut self, conn: &[i64], ncols: usize, rows: &[i64]) {
        for &r in rows {
            let start = r as usize * ncols;
            for &v in &conn[start..start + ncols] {
                self.add(v);
            }
        }
    }

    /// Returns the unique values in the order they were first added, and clears the marks.
    fn finish_unsorted(mut self) -> Result<Vec<i64>> {
        let out = std::mem::take(&mut self.out);
        for &v in &out {
            self.marks[v as usize] = false;
        }
        match self.error.take() {
            Some(e) => Err(CratermakerError::IndexOutOfBounds(e)),
            None => Ok(out),
        }
    }

    fn finish(mut self) -> Result<Vec<i64>> {
        let mut out = std::mem::take(&mut self.out);
        if out.len() >= self.n_total / DENSE_COLLECTION_DIVISOR {
            out.clear();
            for (i, m) in self.marks[..self.n_total].iter_mut().enumerate() {
                if *m {
                    *m = false;
                    out.push(i as i64);
                }
            }
        } else {
            for &v in &out {
                self.marks[v as usize] = false;
            }
            out.sort_unstable();
        }
        if let Some(e) = self.error.take() {
            return Err(CratermakerError::IndexOutOfBounds(e));
        }
        Ok(out)
    }
}

/// Determines the global face, node, and edge indices of a local region from its seed faces.
pub fn build_region_indices(
    seed_faces: ArrayView1<'_, i64>,
    global: &GlobalConnectivity<'_>,
) -> Result<(Vec<i64>, Vec<i64>, Vec<i64>)> {
    if let Some(slice) = seed_faces.as_slice() {
        build_region_indices_slice(slice, global)
    } else {
        let seeds: Vec<i64> = seed_faces.iter().copied().collect();
        build_region_indices_slice(&seeds, global)
    }
}

/// Slice-taking core of [`build_region_indices`] avoiding an intermediate `Vec<i64>` copy when contiguous.
pub fn build_region_indices_slice(
    seeds: &[i64],
    global: &GlobalConnectivity<'_>,
) -> Result<(Vec<i64>, Vec<i64>, Vec<i64>)> {
    let fill = global.fill_value;
    if let Some(&bad) = seeds
        .iter()
        .find(|&&f| f < 0 || f as usize >= global.n_face)
    {
        return Err(CratermakerError::IndexOutOfBounds(format!(
            "seed face index {bad} is out of range [0, {})",
            global.n_face
        )));
    }
    let check_rows = |name: &str, conn: &ArrayView2<'_, i64>, n: usize| {
        if conn.nrows() == n {
            Ok(())
        } else {
            Err(CratermakerError::DimensionMismatch(format!(
                "{name} connectivity has {} rows, expected {n}",
                conn.nrows()
            )))
        }
    };
    check_rows("face_edge", &global.face_edge, global.n_face)?;
    check_rows("face_node", &global.face_node, global.n_face)?;
    check_rows("node_face", &global.node_face, global.n_node)?;

    // Row-major views (no copy when the arrays are already C-contiguous, as they are coming from uxarray)
    let face_edge = global.face_edge.as_standard_layout();
    let face_node = global.face_node.as_standard_layout();
    let node_face = global.node_face.as_standard_layout();
    let fe = face_edge.as_slice().expect("standard layout");
    let fnn = face_node.as_slice().expect("standard layout");
    let nf = node_face.as_slice().expect("standard layout");

    let mut marks = ScratchVecGuard::take(&UNIQUE_MARKS);

    let mut c = UniqueCollector::new(&mut marks, global.n_edge, fill, "edge");
    c.add_rows(fe, face_edge.ncols(), seeds);
    let edges = c.finish()?;

    // The seed nodes are only used to find the faces around them, so they do not need to be sorted
    let mut c = UniqueCollector::new(&mut marks, global.n_node, fill, "node");
    c.add_rows(fnn, face_node.ncols(), seeds);
    let seed_nodes = c.finish_unsorted()?;

    let mut c = UniqueCollector::new(&mut marks, global.n_face, fill, "face");
    for &f in seeds {
        c.add(f);
    }
    c.add_rows(nf, node_face.ncols(), &seed_nodes);
    let faces = c.finish()?;

    let mut c = UniqueCollector::new(&mut marks, global.n_node, fill, "node");
    c.add_rows(fnn, face_node.ncols(), &faces);
    let nodes = c.finish()?;
    Ok((faces, nodes, edges))
}

/// Result of extracting a 1D cross-section slice through a local surface region.
#[derive(Debug, Clone, PartialEq)]
pub struct SliceSelection {
    /// Signed distance along the positive `bearing` axis in meters, sorted in ascending order.
    pub distance: Vec<f64>,
    /// Local face indices (into the projected arrays) in sorted order.
    pub local_indices: Vec<i64>,
    /// Global face indices in sorted order (equals `local_indices` when `face_indices` is `None`).
    pub global_indices: Vec<i64>,
}

/// Extract a 1D cross-section slice of faces through the center of a projected local surface.
///
/// Selects all faces whose perpendicular distance to the transect along `bearing_deg`
/// (degrees clockwise from north: `90.0` = east–west, `0.0` = south–north) is at most
/// `half_width`, optionally bounded by `|along| <= max_distance`, and sorts them in
/// ascending order of signed distance along the transect.
pub fn extract_slice(
    face_proj_x: &[f64],
    face_proj_y: &[f64],
    face_indices: Option<&[i64]>,
    bearing_deg: f64,
    half_width: f64,
    max_distance: Option<f64>,
) -> Result<SliceSelection> {
    let n = face_proj_x.len();
    if face_proj_y.len() != n {
        return Err(CratermakerError::DimensionMismatch(format!(
            "extract_slice: face_proj_x length ({n}) != face_proj_y length ({})",
            face_proj_y.len()
        )));
    }
    if let Some(fi) = face_indices
        && fi.len() != n
    {
        return Err(CratermakerError::DimensionMismatch(format!(
            "extract_slice: face_indices length ({}) != face_proj_x length ({n})",
            fi.len()
        )));
    }
    if !bearing_deg.is_finite() {
        return Err(CratermakerError::InvalidInput(
            "extract_slice: bearing_deg must be finite".to_string(),
        ));
    }
    if !half_width.is_finite() || half_width < 0.0 {
        return Err(CratermakerError::InvalidInput(
            "extract_slice: half_width must be finite and non-negative".to_string(),
        ));
    }
    if let Some(md) = max_distance
        && (!md.is_finite() || md < 0.0)
    {
        return Err(CratermakerError::InvalidInput(
            "extract_slice: max_distance must be finite and non-negative".to_string(),
        ));
    }

    let (sin_t, cos_t) = bearing_deg.to_radians().sin_cos();
    let mut selected: Vec<(f64, usize)> = Vec::new();
    for i in 0..n {
        let px = face_proj_x[i];
        let py = face_proj_y[i];
        let along = px * sin_t + py * cos_t;
        let perp = -px * cos_t + py * sin_t;
        if !along.is_finite() || !perp.is_finite() || perp.abs() > half_width {
            continue;
        }
        if let Some(md) = max_distance
            && along.abs() > md
        {
            continue;
        }
        selected.push((along, i));
    }

    selected.sort_by(|a, b| a.0.total_cmp(&b.0).then_with(|| a.1.cmp(&b.1)));

    let mut distance = Vec::with_capacity(selected.len());
    let mut local_indices = Vec::with_capacity(selected.len());
    let mut global_indices = Vec::with_capacity(selected.len());
    for (d, idx) in selected {
        distance.push(d);
        local_indices.push(idx as i64);
        global_indices.push(match face_indices {
            Some(fi) => fi[idx],
            None => idx as i64,
        });
    }

    Ok(SliceSelection {
        distance,
        local_indices,
        global_indices,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;
    use ndarray::array;

    #[test]
    fn region_indices_and_remap_reject_negative_and_out_of_bounds_indices() {
        let ico = build_icosphere_voronoi(2, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((ico.n_face, 6), ico.face_node_connectivity).unwrap();
        let grid = SurfaceGrid::from_topology(
            Array1::from_vec(ico.node_lon),
            Array1::from_vec(ico.node_lat),
            fnc,
        )
        .unwrap();
        let global = GlobalConnectivity {
            face_edge: grid.face_edge_connectivity.view(),
            face_node: grid.face_node_connectivity.view(),
            face_face: grid.face_face_connectivity.view(),
            node_face: grid.node_face_connectivity.view(),
            edge_face: grid.edge_face_connectivity.view(),
            edge_node: grid.edge_node_connectivity.view(),
            n_face: grid.n_face,
            n_node: grid.n_node,
            n_edge: grid.n_edge,
            fill_value: INT_FILL_VALUE,
        };

        let (faces, nodes, edges) = build_region_indices(array![0_i64].view(), &global).unwrap();
        assert!(faces.contains(&0));
        assert!(faces.windows(2).all(|w| w[1] > w[0]));
        assert!(!nodes.is_empty() && !edges.is_empty());

        let local = build_local_connectivity(
            Array1::from_vec(faces.clone()).view(),
            Array1::from_vec(nodes.clone()).view(),
            Array1::from_vec(edges).view(),
            &global,
        )
        .unwrap();
        assert_eq!(local.face_node.nrows(), faces.len());
        assert_eq!(local.node_face.nrows(), nodes.len());

        // Negative indices must NOT wrap Python-style
        assert!(build_region_indices(array![-1_i64].view(), &global).is_err());
        assert!(
            remap_connectivity_to_local(
                grid.face_node_connectivity.view(),
                array![-1_i64].view(),
                array![0_i64].view(),
                grid.n_node,
                INT_FILL_VALUE,
            )
            .is_err()
        );
    }

    #[test]
    fn extract_slice_filters_sorts_and_maps_indices() {
        let px = [20.0, -10.0, 0.0, 5.0, 100.0];
        let py = [0.2, -0.3, 0.0, 5.0, 0.0];
        let global = [100_i64, 200, 300, 400, 500];

        // East-west slice (bearing=90 deg), half_width=0.5, max_distance=50.0
        let sl = extract_slice(&px, &py, Some(&global), 90.0, 0.5, Some(50.0)).unwrap();
        assert_eq!(sl.distance, vec![-10.0, 0.0, 20.0]);
        assert_eq!(sl.local_indices, vec![1, 2, 0]);
        assert_eq!(sl.global_indices, vec![200, 300, 100]);

        // South-north slice (bearing=0 deg), half_width=1.0
        let sl_ns = extract_slice(&px, &py, None, 0.0, 1.0, None).unwrap();
        assert_eq!(sl_ns.local_indices, vec![2]);
        assert_eq!(sl_ns.global_indices, vec![2]);

        // Reject invalid parameters
        assert!(extract_slice(&px, &py[..3], None, 90.0, 1.0, None).is_err());
        assert!(extract_slice(&px, &py, None, 90.0, -1.0, None).is_err());
        assert!(extract_slice(&px, &py, None, 90.0, 1.0, Some(-5.0)).is_err());
    }

    #[test]
    fn extract_and_prepare_regions_with_metrics_batch_parity() {
        let r = 1737.4e3;
        let ico = build_icosphere_voronoi(2, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((ico.n_face, 6), ico.face_node_connectivity).unwrap();
        let grid = SurfaceGrid::from_topology(
            Array1::from_vec(ico.node_lon),
            Array1::from_vec(ico.node_lat),
            fnc,
        )
        .unwrap();
        let kdtree = grid.build_face_kdtree();

        // Pole clamping, wrap-around, tiny cap (off-centroid), and full sphere
        let locs = [(370.0, 90.0), (12.345, 23.456), (15.0, -30.0)];
        let radii = [600.0e3, 1.0, 4.0 * r];
        let res = extract_region_indices_batch(&grid, &kdtree, &locs, &radii, r, false).unwrap();
        assert_eq!(res.len(), 3);
        assert!((res[0].0.0 - 10.0).abs() < 1e-12);
        assert!((res[0].0.1 - (90.0 - 1e-5)).abs() < 1e-12);
        assert!(matches!(res[0].1, ExtractedRegionIndices::Local(_)));
        assert!(matches!(res[1].1, ExtractedRegionIndices::Empty));
        assert!(matches!(res[2].1, ExtractedRegionIndices::Full));

        // With `at_least_one_face = true`, tiny cap returns nearest face + 1-ring buffer
        let res_one =
            extract_region_indices_batch(&grid, &kdtree, &[(12.345, 23.456)], &[1.0], r, true)
                .unwrap();
        let ExtractedRegionIndices::Local((fi, ni, ei)) = &res_one[0].1 else {
            panic!("expected Local indices");
        };
        assert!(!fi.is_empty());

        // Latitude beyond +/-90 must error
        assert!(
            extract_region_indices_batch(&grid, &kdtree, &[(0.0, 95.0)], &[100.0e3], r, false)
                .is_err()
        );

        let fa = grid.compute_face_area_m2(r);
        let el = grid.compute_edge_length_m(r);
        let efd = grid.compute_edge_face_distance_m(r);
        let fi_arr = Array1::from_vec(fi.clone());
        let ni_arr = Array1::from_vec(ni.clone());
        let ei_arr = Array1::from_vec(ei.clone());
        let prepped = prepare_regions_with_metrics_batch(
            &grid,
            &[fi_arr.view()],
            &[ni_arr.view()],
            &[ei_arr.view()],
            &[res_one[0].0],
            r,
            fa.view(),
            el.view(),
            efd.view(),
        )
        .unwrap();
        assert_eq!(prepped.len(), 1);
        assert_eq!(prepped[0].face_area.len(), fi.len());
        assert_eq!(prepped[0].edge_length.len(), ei.len());
        for (loc_k, &glob_f) in fi.iter().enumerate() {
            assert_eq!(prepped[0].face_area[loc_k], fa[glob_f as usize]);
            assert_eq!(prepped[0].face_lon[loc_k], grid.face_lon[glob_f as usize]);
            assert_eq!(prepped[0].face_lat[loc_k], grid.face_lat[glob_f as usize]);
        }
    }
}
