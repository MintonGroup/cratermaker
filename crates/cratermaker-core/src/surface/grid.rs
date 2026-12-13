//! Spherical surface grid: the mesh topology (node longitude/latitude and face-node connectivity), every
//! geometric and connectivity quantity derived from it, and the `grid.zarr` store that persists it.
//!
//! The derived quantities follow the UGRID conventions used by UXarray, and the connectivity arrays are numbered
//! exactly as UXarray numbers them (edges in lexicographic order of their ascending `(node_a, node_b)` pair), so
//! arrays produced here are interchangeable with the ones UXarray would compute from the same topology.
//!
//! Layout of `grid.zarr` (Zarr v3, readable with `xarray.open_zarr`):
//! - `zarr.json`: root group whose attributes hold `cratermaker_format = "grid-v1"`, `n_face`, `n_node`, and any
//!   caller-supplied attributes (e.g. the grid hash `_id`).
//! - `node_lon`, `node_lat` `(n_node,)` float64 in degrees; `face_node_connectivity` `(n_face, n_max_face_nodes)`
//!   int64 padded with [`INT_FILL_VALUE`].
//! - `regions/<name>/{face,node,edge}_indices`: optional named subsets of the grid (e.g. the local region of a
//!   high-resolution local surface), with the region's attributes on its group.

use crate::surface::kdtree::lonlat_deg_to_unit_xyz;
use crate::surface::storage::{
    VarData, VarPayload, ensure_group, read_typed_array, write_typed_array,
};
use crate::{CratermakerError, Result, check_cancelled};
use ndarray::{Array1, Array2, ArrayView1, ArrayView2};
use rayon::prelude::*;
use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::AtomicBool;
use zarrs::array::Array;
use zarrs::filesystem::FilesystemStore;
use zarrs::group::Group;
use zarrs::storage::ReadableWritableListableStorage;

/// Padding value of connectivity arrays (identical to UXarray's `INT_FILL_VALUE`).
pub const INT_FILL_VALUE: i64 = i64::MIN;

/// Format tag stored in the root attributes of `grid.zarr`.
pub const GRID_FORMAT: &str = "grid-v1";

/// Grid-builder geometry/topology version tag stamped into `Surface._id` (and `grid.zarr` metadata).
///
/// **Standard practice**: bump this tag whenever spherical point distribution, Voronoi node merging,
/// connectivity ordering, or local-region extraction logic changes so cached `grid.zarr` stores are
/// automatically regenerated on `reset=True` / `overwrite=True`.
pub const GRID_BUILDER_VERSION: &str = "v2026.12.2.1";

/// |z| above which a unit vector is treated as a pole when converting to longitude/latitude (UXarray's `ERROR_TOLERANCE`).
const POLE_TOLERANCE: f64 = 1.0e-8;

/// A spherical mesh and all quantities derived from its topology. Coordinates are on the unit sphere; face areas are
/// in steradians (multiply by radius² for physical areas).
#[derive(Debug, Clone)]
pub struct SurfaceGrid {
    pub n_node: usize,
    pub n_face: usize,
    pub n_edge: usize,
    pub n_max_face_nodes: usize,
    pub n_max_node_faces: usize,

    /// Node longitude in degrees, as supplied.
    pub node_lon: Array1<f64>,
    /// Node latitude in degrees, as supplied.
    pub node_lat: Array1<f64>,
    pub node_x: Array1<f64>,
    pub node_y: Array1<f64>,
    pub node_z: Array1<f64>,

    /// Face centroid longitude in degrees, in [-180, 180).
    pub face_lon: Array1<f64>,
    /// Face centroid latitude in degrees.
    pub face_lat: Array1<f64>,
    pub face_x: Array1<f64>,
    pub face_y: Array1<f64>,
    pub face_z: Array1<f64>,
    /// Face area on the unit sphere (steradians).
    pub face_area: Array1<f64>,

    pub n_nodes_per_face: Array1<i64>,
    /// `(n_face, n_max_face_nodes)`, nodes counter-clockwise, padded with [`INT_FILL_VALUE`].
    pub face_node_connectivity: Array2<i64>,
    /// `(n_edge, 2)`, ascending node pair, edges in lexicographic order of that pair.
    pub edge_node_connectivity: Array2<i64>,
    /// `(n_face, n_max_face_nodes)`: slot `j` is the edge from node `j` to node `j + 1` (wrapping).
    pub face_edge_connectivity: Array2<i64>,
    /// `(n_edge, 2)`: the faces on either side of each edge, in face order.
    pub edge_face_connectivity: Array2<i64>,
    /// `(n_face, n_max_face_nodes)`: neighbouring faces, in edge order.
    pub face_face_connectivity: Array2<i64>,
    /// `(n_node, n_max_node_faces)`: faces sharing each node, in face order.
    pub node_face_connectivity: Array2<i64>,
}

/// The persisted part of a grid: its topology and root attributes.
#[derive(Debug, Clone)]
pub struct GridTopology {
    pub node_lon: Array1<f64>,
    pub node_lat: Array1<f64>,
    pub face_node_connectivity: Array2<i64>,
    pub attrs: serde_json::Map<String, serde_json::Value>,
}

/// A named subset of a grid (face, node, and edge indices into the full grid).
#[derive(Debug, Clone, PartialEq)]
pub struct GridRegion {
    pub face_indices: Array1<i64>,
    pub node_indices: Array1<i64>,
    pub edge_indices: Array1<i64>,
    pub attrs: serde_json::Map<String, serde_json::Value>,
}

/// UXarray's Cartesian→(lon, lat) conversion in degrees without normalisation: longitude in [-180, 180), poles at lon 0.
#[inline]
pub(crate) fn unit_xyz_to_lonlat_deg_ugrid(x: f64, y: f64, z: f64) -> (f64, f64) {
    let (lon_rad, lat_rad) = if z.abs() > 1.0 - POLE_TOLERANCE {
        (0.0, z.signum() * PI / 2.0)
    } else {
        (y.atan2(x).rem_euclid(2.0 * PI), z.asin())
    };
    (
        (lon_rad.to_degrees() + 180.0).rem_euclid(360.0) - 180.0,
        lat_rad.to_degrees(),
    )
}

#[inline]
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn triple(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    a[0] * (b[1] * c[2] - b[2] * c[1])
        + a[1] * (b[2] * c[0] - b[0] * c[2])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
}

/// Exact area of the spherical triangle `(a, b, c)` on the unit sphere (Van Oosterom & Strackee 1983), signed by orientation.
#[inline]
fn spherical_triangle_area(a: [f64; 3], b: [f64; 3], c: [f64; 3]) -> f64 {
    2.0 * triple(a, b, c).atan2(1.0 + dot(a, b) + dot(b, c) + dot(c, a))
}

impl SurfaceGrid {
    /// Build the grid and all derived quantities from its topology.
    ///
    /// `face_node_connectivity` rows list a face's node indices counter-clockwise (viewed from outside the sphere),
    /// followed by [`INT_FILL_VALUE`] padding. Any other negative entry, an index `>= n_node`, a valid index after
    /// padding, or a face with fewer than 3 nodes is an error.
    pub fn from_topology(
        node_lon: Array1<f64>,
        node_lat: Array1<f64>,
        face_node_connectivity: Array2<i64>,
    ) -> Result<Self> {
        Self::from_topology_cancellable(node_lon, node_lat, face_node_connectivity, None)
    }

    /// Cancellable variant of [`Self::from_topology`].
    pub fn from_topology_cancellable(
        node_lon: Array1<f64>,
        node_lat: Array1<f64>,
        face_node_connectivity: Array2<i64>,
        cancel: Option<&AtomicBool>,
    ) -> Result<Self> {
        check_cancelled(cancel)?;
        let n_node = node_lon.len();
        if node_lat.len() != n_node {
            return Err(CratermakerError::DimensionMismatch(format!(
                "node_lon has {} entries but node_lat has {}",
                n_node,
                node_lat.len()
            )));
        }
        let face_node_connectivity = face_node_connectivity.as_standard_layout().into_owned();
        let (n_face, n_max_face_nodes) = face_node_connectivity.dim();
        let fnc = face_node_connectivity
            .as_slice()
            .expect("standard layout array is contiguous");

        // n_nodes_per_face, validating the padding and the index range
        let n_nodes_per_face: Vec<i64> = fnc
            .par_chunks(n_max_face_nodes.max(1))
            .enumerate()
            .map(|(f, row)| {
                if f & 0x3FFF == 0 {
                    check_cancelled(cancel)?;
                }
                let n = row.iter().take_while(|&&v| v != INT_FILL_VALUE).count();
                if let Some(&bad) = row[n..].iter().find(|&&v| v != INT_FILL_VALUE) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "face {f}: node index {bad} follows fill padding"
                    )));
                }
                if let Some(&bad) = row[..n].iter().find(|&&v| v < 0 || v as usize >= n_node) {
                    return Err(CratermakerError::InvalidInput(format!(
                        "face {f}: node index {bad} is out of range for {n_node} nodes"
                    )));
                }
                if n < 3 {
                    return Err(CratermakerError::InvalidInput(format!(
                        "face {f} has {n} nodes; at least 3 are required"
                    )));
                }
                Ok(n as i64)
            })
            .collect::<Result<_>>()?;
        check_cancelled(cancel)?;

        // Node Cartesian coordinates
        let (lon_v, lat_v) = (node_lon.to_vec(), node_lat.to_vec());
        let node_xyz: Vec<[f64; 3]> = lon_v
            .par_iter()
            .zip(lat_v.par_iter())
            .enumerate()
            .map(|(i, (&lon, &lat))| {
                if i & 0x3FFF == 0 {
                    check_cancelled(cancel)?;
                }
                Ok(lonlat_deg_to_unit_xyz(lon, lat))
            })
            .collect::<Result<_>>()?;
        check_cancelled(cancel)?;

        // Face centroids (UXarray's normalised Cartesian average of the nodes) and exact spherical areas
        let face_geom: Vec<([f64; 3], f64, f64, f64)> = fnc
            .par_chunks(n_max_face_nodes)
            .zip(n_nodes_per_face.par_iter())
            .enumerate()
            .map(|(f, (row, &n))| {
                if f & 0x3FFF == 0 {
                    check_cancelled(cancel)?;
                }
                let n = n as usize;
                let (mut sx, mut sy, mut sz) = (0.0, 0.0, 0.0);
                for &v in &row[..n] {
                    let p = node_xyz[v as usize];
                    sx += p[0];
                    sy += p[1];
                    sz += p[2];
                }
                let nf = n as f64;
                let (mx, my, mz) = (sx / nf, sy / nf, sz / nf);
                let norm = (mx * mx + my * my + mz * mz).powf(0.5);
                let c = [mx / norm, my / norm, mz / norm];
                let (lon, lat) = unit_xyz_to_lonlat_deg_ugrid(c[0], c[1], c[2]);

                let p0 = node_xyz[row[0] as usize];
                let mut area = 0.0;
                for k in 1..n - 1 {
                    area += spherical_triangle_area(
                        p0,
                        node_xyz[row[k] as usize],
                        node_xyz[row[k + 1] as usize],
                    );
                }
                Ok((c, lon, lat, area.abs()))
            })
            .collect::<Result<_>>()?;
        check_cancelled(cancel)?;

        // Edges: bucket every half edge on its lower node, sort each bucket on the higher node, and number the
        // unique pairs in order. This reproduces UXarray's lexicographic edge numbering.
        let mut bucket_offset = vec![0usize; n_node + 1];
        for (f, (row, &n)) in fnc
            .chunks(n_max_face_nodes)
            .zip(&n_nodes_per_face)
            .enumerate()
        {
            if f & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            let n = n as usize;
            for j in 0..n {
                let (a, b) = (row[j], row[(j + 1) % n]);
                bucket_offset[a.min(b) as usize + 1] += 1;
            }
        }
        for i in 0..n_node {
            bucket_offset[i + 1] += bucket_offset[i];
        }
        let n_half_edge = bucket_offset[n_node];
        let mut cursor = bucket_offset.clone();
        let mut half_edges = vec![(0i64, 0usize); n_half_edge]; // (higher node, flat slot in face_edge_connectivity)
        for (f, (row, &n)) in fnc
            .chunks(n_max_face_nodes)
            .zip(&n_nodes_per_face)
            .enumerate()
        {
            if f & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            let n = n as usize;
            for j in 0..n {
                let (a, b) = (row[j], row[(j + 1) % n]);
                let lo = a.min(b) as usize;
                half_edges[cursor[lo]] = (a.max(b), f * n_max_face_nodes + j);
                cursor[lo] += 1;
            }
        }
        drop(cursor);
        let mut face_edge = vec![INT_FILL_VALUE; n_face * n_max_face_nodes];
        let mut edge_nodes: Vec<[i64; 2]> = Vec::with_capacity(n_half_edge / 2 + 1);
        for lo in 0..n_node {
            if lo & 0x1FFF == 0 {
                check_cancelled(cancel)?;
            }
            let bucket = &mut half_edges[bucket_offset[lo]..bucket_offset[lo + 1]];
            bucket.sort_unstable_by_key(|&(hi, _)| hi);
            let mut prev_hi = INT_FILL_VALUE;
            for &(hi, slot) in bucket.iter() {
                if hi != prev_hi {
                    edge_nodes.push([lo as i64, hi]);
                    prev_hi = hi;
                }
                face_edge[slot] = (edge_nodes.len() - 1) as i64;
            }
        }
        drop(half_edges);
        check_cancelled(cancel)?;
        let n_edge = edge_nodes.len();

        // Edge-face connectivity: faces in order, each face's edges in slot order
        let mut edge_face = vec![[INT_FILL_VALUE; 2]; n_edge];
        for (f, (row, &n)) in face_edge
            .chunks(n_max_face_nodes)
            .zip(&n_nodes_per_face)
            .enumerate()
        {
            if f & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            for &e in &row[..n as usize] {
                let slot = &mut edge_face[e as usize];
                if slot[0] == INT_FILL_VALUE {
                    slot[0] = f as i64;
                } else {
                    slot[1] = f as i64;
                }
            }
        }

        // Face-face connectivity: edges in order
        let mut face_face = vec![INT_FILL_VALUE; n_face * n_max_face_nodes];
        let mut face_pos = vec![0usize; n_face];
        for (e, &[fa, fb]) in edge_face.iter().enumerate() {
            if e & 0x7FFF == 0 {
                check_cancelled(cancel)?;
            }
            if fa != INT_FILL_VALUE && fb != INT_FILL_VALUE {
                let (a, b) = (fa as usize, fb as usize);
                face_face[a * n_max_face_nodes + face_pos[a]] = fb;
                face_pos[a] += 1;
                face_face[b * n_max_face_nodes + face_pos[b]] = fa;
                face_pos[b] += 1;
            }
        }
        drop(face_pos);

        // Node-face connectivity: faces in order
        let mut node_count = vec![0usize; n_node];
        for &v in fnc.iter().filter(|&&v| v != INT_FILL_VALUE) {
            node_count[v as usize] += 1;
        }
        check_cancelled(cancel)?;
        let n_max_node_faces = node_count.iter().copied().max().unwrap_or(0);
        let mut node_face = vec![INT_FILL_VALUE; n_node * n_max_node_faces];
        node_count.iter_mut().for_each(|c| *c = 0);
        for (f, row) in fnc.chunks(n_max_face_nodes).enumerate() {
            if f & 0x3FFF == 0 {
                check_cancelled(cancel)?;
            }
            for &v in row.iter().filter(|&&v| v != INT_FILL_VALUE) {
                let v = v as usize;
                node_face[v * n_max_node_faces + node_count[v]] = f as i64;
                node_count[v] += 1;
            }
        }
        check_cancelled(cancel)?;

        let col = |k: usize| Array1::from_iter(node_xyz.iter().map(|p| p[k]));
        let fcol = |k: usize| Array1::from_iter(face_geom.iter().map(|g| g.0[k]));
        let shape_err = |e: ndarray::ShapeError| CratermakerError::DimensionMismatch(e.to_string());
        Ok(Self {
            n_node,
            n_face,
            n_edge,
            n_max_face_nodes,
            n_max_node_faces,
            node_x: col(0),
            node_y: col(1),
            node_z: col(2),
            node_lon,
            node_lat,
            face_lon: face_geom.iter().map(|g| g.1).collect(),
            face_lat: face_geom.iter().map(|g| g.2).collect(),
            face_x: fcol(0),
            face_y: fcol(1),
            face_z: fcol(2),
            face_area: face_geom.iter().map(|g| g.3).collect(),
            n_nodes_per_face: Array1::from(n_nodes_per_face),
            face_node_connectivity,
            edge_node_connectivity: Array2::from_shape_vec(
                (n_edge, 2),
                edge_nodes.into_flattened(),
            )
            .map_err(shape_err)?,
            face_edge_connectivity: Array2::from_shape_vec((n_face, n_max_face_nodes), face_edge)
                .map_err(shape_err)?,
            edge_face_connectivity: Array2::from_shape_vec((n_edge, 2), edge_face.into_flattened())
                .map_err(shape_err)?,
            face_face_connectivity: Array2::from_shape_vec((n_face, n_max_face_nodes), face_face)
                .map_err(shape_err)?,
            node_face_connectivity: Array2::from_shape_vec((n_node, n_max_node_faces), node_face)
                .map_err(shape_err)?,
        })
    }

    /// Build the grid from a persisted topology.
    pub fn from_store_topology(topology: GridTopology) -> Result<Self> {
        Self::from_topology(
            topology.node_lon,
            topology.node_lat,
            topology.face_node_connectivity,
        )
    }

    /// Borrow all six connectivity arrays and counts as a [`crate::surface::GlobalConnectivity`].
    #[inline]
    pub fn global_connectivity(&self) -> crate::surface::GlobalConnectivity<'_> {
        crate::surface::GlobalConnectivity {
            face_edge: self.face_edge_connectivity.view(),
            face_node: self.face_node_connectivity.view(),
            face_face: self.face_face_connectivity.view(),
            node_face: self.node_face_connectivity.view(),
            edge_face: self.edge_face_connectivity.view(),
            edge_node: self.edge_node_connectivity.view(),
            n_face: self.n_face,
            n_node: self.n_node,
            n_edge: self.n_edge,
            fill_value: INT_FILL_VALUE,
        }
    }

    /// Compute physical face areas (`m^2`) for a sphere of `radius_m`.
    pub fn compute_face_area_m2(&self, radius_m: f64) -> Array1<f64> {
        let r2 = radius_m * radius_m;
        self.face_area.mapv(|a| a * r2)
    }

    /// Compute physical edge lengths (`m`) between the two nodes of each edge on a sphere of `radius_m`.
    pub fn compute_edge_length_m(&self, radius_m: f64) -> Array1<f64> {
        let n_node = self.n_node;
        let enc = self.edge_node_connectivity.view();
        let lon = &self.node_lon;
        let lat = &self.node_lat;
        let out: Vec<f64> = (0..self.n_edge)
            .into_par_iter()
            .with_min_len(512)
            .map(|e| {
                let row = enc.row(e);
                let o1 = row[0];
                let o2 = row[1];
                if o1 < 0 || o2 < 0 {
                    0.0
                } else {
                    let (u1, u2) = (o1 as usize, o2 as usize);
                    if u1 < n_node && u2 < n_node {
                        crate::surface::geodesy::spherical_distance_m(
                            (lon[u1], lat[u1]),
                            (lon[u2], lat[u2]),
                            radius_m,
                        )
                    } else {
                        0.0
                    }
                }
            })
            .collect();
        Array1::from_vec(out)
    }

    /// Compute physical face-centroid distances (`m`) across each edge on a sphere of `radius_m`.
    pub fn compute_edge_face_distance_m(&self, radius_m: f64) -> Array1<f64> {
        let n_face = self.n_face;
        let efc = self.edge_face_connectivity.view();
        let lon = &self.face_lon;
        let lat = &self.face_lat;
        let out: Vec<f64> = (0..self.n_edge)
            .into_par_iter()
            .with_min_len(512)
            .map(|e| {
                let row = efc.row(e);
                let o1 = row[0];
                let o2 = row[1];
                if o1 < 0 || o2 < 0 {
                    0.0
                } else {
                    let (u1, u2) = (o1 as usize, o2 as usize);
                    if u1 < n_face && u2 < n_face {
                        crate::surface::geodesy::spherical_distance_m(
                            (lon[u1], lat[u1]),
                            (lon[u2], lat[u2]),
                            radius_m,
                        )
                    } else {
                        0.0
                    }
                }
            })
            .collect();
        Array1::from_vec(out)
    }

    /// Build a 3D unit-sphere KD-tree over the grid's face centroids.
    pub fn build_face_kdtree(&self) -> crate::surface::kdtree::SphericalKDTree {
        crate::surface::kdtree::SphericalKDTree::from_xyz(
            self.face_x.as_slice().expect("contiguous face_x"),
            self.face_y.as_slice().expect("contiguous face_y"),
            self.face_z.as_slice().expect("contiguous face_z"),
            1.0,
        )
    }

    /// Build a 3D unit-sphere KD-tree over the grid's nodes.
    pub fn build_node_kdtree(&self) -> crate::surface::kdtree::SphericalKDTree {
        crate::surface::kdtree::SphericalKDTree::from_xyz(
            self.node_x.as_slice().expect("contiguous node_x"),
            self.node_y.as_slice().expect("contiguous node_y"),
            self.node_z.as_slice().expect("contiguous node_z"),
            1.0,
        )
    }

    /// Verify that a `(face_indices, node_indices, edge_indices)` subset is non-empty, strictly sorted,
    /// in-bounds, and topologically closed on `self` (every corner node of every region face, and both
    /// endpoint nodes and incident faces of every region edge, are included in the region).
    pub fn is_region_valid(
        &self,
        face_indices: &[i64],
        node_indices: &[i64],
        edge_indices: &[i64],
    ) -> bool {
        fn sorted_in_bounds(idx: &[i64], limit: usize) -> bool {
            let Some(&last) = idx.last() else {
                return false;
            };
            if idx[0] < 0 || (last as usize) >= limit {
                return false;
            }
            idx.windows(2).all(|w| w[0] < w[1])
        }
        if !sorted_in_bounds(face_indices, self.n_face)
            || !sorted_in_bounds(node_indices, self.n_node)
            || !sorted_in_bounds(edge_indices, self.n_edge)
        {
            return false;
        }
        let mut has_node = vec![false; self.n_node];
        for &ni in node_indices {
            has_node[ni as usize] = true;
        }
        let mut has_face = vec![false; self.n_face];
        for &fi in face_indices {
            let f = fi as usize;
            has_face[f] = true;
            for &nv in self.face_node_connectivity.row(f) {
                if nv == INT_FILL_VALUE {
                    break;
                }
                if nv < 0 || (nv as usize) >= self.n_node || !has_node[nv as usize] {
                    return false;
                }
            }
        }
        for &ei in edge_indices {
            let e = ei as usize;
            for &nv in self.edge_node_connectivity.row(e) {
                if nv < 0 || (nv as usize) >= self.n_node || !has_node[nv as usize] {
                    return false;
                }
            }
            for &fv in self.edge_face_connectivity.row(e) {
                if fv != INT_FILL_VALUE
                    && (fv < 0 || (fv as usize) >= self.n_face || !has_face[fv as usize])
                {
                    return false;
                }
            }
        }
        true
    }
}

impl GridRegion {
    /// Return `true` if `self` is sorted, in-bounds, and topologically closed on `grid`.
    pub fn is_valid_for(&self, grid: &SurfaceGrid) -> bool {
        let (Some(fi), Some(ni), Some(ei)) = (
            self.face_indices.as_slice(),
            self.node_indices.as_slice(),
            self.edge_indices.as_slice(),
        ) else {
            return false;
        };
        grid.is_region_valid(fi, ni, ei)
    }
}

// ------------------------------------------------------------------------------------------------
// grid.zarr store
// ------------------------------------------------------------------------------------------------

fn open_store(dir: &Path) -> Result<ReadableWritableListableStorage> {
    let fs_store = FilesystemStore::new(dir).map_err(|e| {
        CratermakerError::Storage(format!("Failed to open grid store {}: {e}", dir.display()))
    })?;
    Ok(Arc::new(fs_store))
}

fn payload(name: &str, dims: &[&str], shape: &[usize], data: VarData) -> (String, VarPayload) {
    (
        name.to_string(),
        VarPayload {
            dims: dims.iter().map(|d| d.to_string()).collect(),
            shape: shape.to_vec(),
            attrs: serde_json::Map::new(),
            data,
        },
    )
}

fn write_group_attrs(
    store: &ReadableWritableListableStorage,
    path: &str,
    attrs: &serde_json::Map<String, serde_json::Value>,
) -> Result<()> {
    let mut group = zarrs::group::GroupBuilder::new()
        .build(store.clone(), path)
        .map_err(|e| {
            CratermakerError::Storage(format!("Failed to build Zarr group {path}: {e}"))
        })?;
    *group.attributes_mut() = attrs.clone();
    group.store_metadata().map_err(|e| {
        CratermakerError::Storage(format!("Failed to write Zarr group metadata {path}: {e}"))
    })
}

fn array_shape(store: &ReadableWritableListableStorage, path: &str) -> Result<Vec<usize>> {
    let array = Array::open(store.clone(), path)
        .map_err(|e| CratermakerError::Storage(format!("Failed to open Zarr array {path}: {e}")))?;
    Ok(array.shape().iter().map(|&s| s as usize).collect())
}

fn read_i64_1d(store: &ReadableWritableListableStorage, path: &str) -> Result<Array1<i64>> {
    let shape = array_shape(store, path)?;
    match read_typed_array(store, path, "int64", &shape)? {
        VarData::I64(v) => Ok(Array1::from(v)),
        _ => Err(CratermakerError::Storage(format!("{path} is not int64"))),
    }
}

fn read_f64_1d(store: &ReadableWritableListableStorage, path: &str) -> Result<Array1<f64>> {
    let shape = array_shape(store, path)?;
    match read_typed_array(store, path, "float64", &shape)? {
        VarData::F64(v) => Ok(Array1::from(v)),
        _ => Err(CratermakerError::Storage(format!("{path} is not float64"))),
    }
}

fn sibling_temp_dir(path: &Path, tag: &str) -> PathBuf {
    let name = path
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    path.with_file_name(format!(".{name}.{tag}-{}", std::process::id()))
}

/// Write `grid.zarr` at `path`, replacing any existing store there. The store is written to a sibling temporary
/// directory first and moved into place only once complete. Regions of a replaced store are not kept.
pub fn write_grid_store(
    path: &Path,
    node_lon: ArrayView1<'_, f64>,
    node_lat: ArrayView1<'_, f64>,
    face_node_connectivity: ArrayView2<'_, i64>,
    attrs: &serde_json::Map<String, serde_json::Value>,
) -> Result<()> {
    let n_node = node_lon.len();
    if node_lat.len() != n_node {
        return Err(CratermakerError::DimensionMismatch(format!(
            "node_lon has {} entries but node_lat has {}",
            n_node,
            node_lat.len()
        )));
    }
    let (n_face, n_max) = face_node_connectivity.dim();
    let tmp = sibling_temp_dir(path, "tmp");
    if tmp.exists() {
        fs::remove_dir_all(&tmp).map_err(|e| {
            CratermakerError::Storage(format!("Failed to clear {}: {e}", tmp.display()))
        })?;
    }
    fs::create_dir_all(&tmp).map_err(|e| {
        CratermakerError::Storage(format!("Failed to create {}: {e}", tmp.display()))
    })?;
    let store = open_store(&tmp)?;

    let mut root_attrs = attrs.clone();
    root_attrs.insert("cratermaker_format".into(), GRID_FORMAT.into());
    root_attrs.insert("n_face".into(), n_face.into());
    root_attrs.insert("n_node".into(), n_node.into());
    write_group_attrs(&store, "/", &root_attrs)?;

    let fnc: Vec<i64> = face_node_connectivity.iter().copied().collect();
    for (name, p) in [
        payload(
            "node_lon",
            &["n_node"],
            &[n_node],
            VarData::F64(node_lon.to_vec()),
        ),
        payload(
            "node_lat",
            &["n_node"],
            &[n_node],
            VarData::F64(node_lat.to_vec()),
        ),
        payload(
            "face_node_connectivity",
            &["n_face", "n_max_face_nodes"],
            &[n_face, n_max],
            VarData::I64(fnc),
        ),
    ] {
        write_typed_array(&store, &format!("/{name}"), &p)?;
    }
    drop(store);

    if path.exists() {
        fs::remove_dir_all(path).map_err(|e| {
            CratermakerError::Storage(format!(
                "Failed to remove old grid store {}: {e}",
                path.display()
            ))
        })?;
    }
    if let Some(parent) = path.parent() {
        fs::create_dir_all(parent).map_err(|e| {
            CratermakerError::Storage(format!("Failed to create {}: {e}", parent.display()))
        })?;
    }
    fs::rename(&tmp, path).map_err(|e| {
        CratermakerError::Storage(format!(
            "Failed to move grid store into place at {}: {e}",
            path.display()
        ))
    })
}

/// Read the root attributes of `grid.zarr` without loading any arrays.
pub fn read_grid_attrs(path: &Path) -> Result<serde_json::Map<String, serde_json::Value>> {
    let store = open_store(path)?;
    let group = Group::open(store, "/").map_err(|e| {
        CratermakerError::Storage(format!("Failed to open grid store {}: {e}", path.display()))
    })?;
    let attrs = group.attributes().clone();
    match attrs.get("cratermaker_format").and_then(|v| v.as_str()) {
        Some(GRID_FORMAT) => Ok(attrs),
        other => Err(CratermakerError::Storage(format!(
            "{} is not a Cratermaker grid store (format {other:?})",
            path.display()
        ))),
    }
}

/// Read the topology and root attributes of `grid.zarr`.
pub fn read_grid_store(path: &Path) -> Result<GridTopology> {
    let attrs = read_grid_attrs(path)?;
    let store = open_store(path)?;
    let node_lon = read_f64_1d(&store, "/node_lon")?;
    let node_lat = read_f64_1d(&store, "/node_lat")?;
    let shape = array_shape(&store, "/face_node_connectivity")?;
    if shape.len() != 2 {
        return Err(CratermakerError::Storage(
            "face_node_connectivity must be 2-D".into(),
        ));
    }
    let fnc = match read_typed_array(&store, "/face_node_connectivity", "int64", &shape)? {
        VarData::I64(v) => Array2::from_shape_vec((shape[0], shape[1]), v)
            .map_err(|e| CratermakerError::Storage(e.to_string()))?,
        _ => {
            return Err(CratermakerError::Storage(
                "face_node_connectivity is not int64".into(),
            ));
        }
    };
    Ok(GridTopology {
        node_lon,
        node_lat,
        face_node_connectivity: fnc,
        attrs,
    })
}

/// Write (or replace) the region `name` of an existing `grid.zarr`.
pub fn write_grid_region(path: &Path, name: &str, region: &GridRegion) -> Result<()> {
    if name.is_empty() || name.contains('/') {
        return Err(CratermakerError::Storage(format!(
            "Invalid region name {name:?}"
        )));
    }
    read_grid_attrs(path)?;
    let region_dir = path.join("regions").join(name);
    if region_dir.exists() {
        fs::remove_dir_all(&region_dir).map_err(|e| {
            CratermakerError::Storage(format!("Failed to remove {}: {e}", region_dir.display()))
        })?;
    }
    let store = open_store(path)?;
    ensure_group(&store, "/regions")?;
    let group_path = format!("/regions/{name}");
    write_group_attrs(&store, &group_path, &region.attrs)?;
    for (var, dim, data) in [
        ("face_indices", "n_face", &region.face_indices),
        ("node_indices", "n_node", &region.node_indices),
        ("edge_indices", "n_edge", &region.edge_indices),
    ] {
        let (_, p) = payload(var, &[dim], &[data.len()], VarData::I64(data.to_vec()));
        write_typed_array(&store, &format!("{group_path}/{var}"), &p)?;
    }
    Ok(())
}

/// Read the region `name` of `grid.zarr`, or `None` if the store has no such region.
pub fn read_grid_region(path: &Path, name: &str) -> Result<Option<GridRegion>> {
    if !path.join("regions").join(name).join("zarr.json").exists() {
        return Ok(None);
    }
    let store = open_store(path)?;
    let group_path = format!("/regions/{name}");
    let group = Group::open(store.clone(), &group_path)
        .map_err(|e| CratermakerError::Storage(format!("Failed to open region {name}: {e}")))?;
    Ok(Some(GridRegion {
        face_indices: read_i64_1d(&store, &format!("{group_path}/face_indices"))?,
        node_indices: read_i64_1d(&store, &format!("{group_path}/node_indices"))?,
        edge_indices: read_i64_1d(&store, &format!("{group_path}/edge_indices"))?,
        attrs: group.attributes().clone(),
    }))
}

/// Read the face, node, and edge counts of the region `name` of `grid.zarr` from its array metadata, without reading the
/// index arrays, or `None` if the store has no such region.
pub fn read_grid_region_sizes(path: &Path, name: &str) -> Result<Option<[usize; 3]>> {
    if !path.join("regions").join(name).join("zarr.json").exists() {
        return Ok(None);
    }
    let store = open_store(path)?;
    let mut sizes = [0usize; 3];
    for (size, var) in sizes
        .iter_mut()
        .zip(["face_indices", "node_indices", "edge_indices"])
    {
        *size = array_shape(&store, &format!("/regions/{name}/{var}"))?
            .first()
            .copied()
            .unwrap_or(0);
    }
    Ok(Some(sizes))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::meshgen::build_icosphere_voronoi;

    const F: i64 = INT_FILL_VALUE;

    /// A cube projected onto the unit sphere: 8 nodes, 6 quadrilateral faces, 12 edges.
    fn cube() -> (Array1<f64>, Array1<f64>, Array2<i64>) {
        let s = 1.0 / 3f64.sqrt();
        let pts = [
            [-s, -s, -s],
            [s, -s, -s],
            [s, s, -s],
            [-s, s, -s],
            [-s, -s, s],
            [s, -s, s],
            [s, s, s],
            [-s, s, s],
        ];
        let lon = pts.iter().map(|p| p[1].atan2(p[0]).to_degrees()).collect();
        let lat = pts.iter().map(|p| p[2].asin().to_degrees()).collect();
        // Counter-clockwise viewed from outside; the bottom face is padded to test fill handling.
        let fnc = Array2::from_shape_vec(
            (6, 5),
            vec![
                0, 3, 2, 1, F, // bottom (-z)
                4, 5, 6, 7, F, // top (+z)
                0, 1, 5, 4, F, // -y
                1, 2, 6, 5, F, // +x
                2, 3, 7, 6, F, // +y
                3, 0, 4, 7, F, // -x
            ],
        )
        .unwrap();
        (lon, lat, fnc)
    }

    #[test]
    fn cube_topology_and_geometry() {
        let (lon, lat, fnc) = cube();
        let g = SurfaceGrid::from_topology(lon, lat, fnc).unwrap();
        assert_eq!((g.n_node, g.n_face, g.n_edge), (8, 6, 12));
        assert_eq!(g.n_node as i64 - g.n_edge as i64 + g.n_face as i64, 2);
        assert_eq!(g.n_nodes_per_face.to_vec(), vec![4; 6]);
        assert_eq!(g.n_max_node_faces, 3);
        // Lexicographic edge numbering
        let edges: Vec<[i64; 2]> = g
            .edge_node_connectivity
            .outer_iter()
            .map(|r| [r[0], r[1]])
            .collect();
        let mut sorted = edges.clone();
        sorted.sort();
        assert_eq!(edges, sorted);
        assert_eq!(edges[0], [0, 1]);
        // Every edge has two faces, every face four neighbours, and the padding column stays empty
        assert!(g.edge_face_connectivity.iter().all(|&f| f != F));
        for f in 0..6 {
            assert!(
                g.face_face_connectivity
                    .row(f)
                    .iter()
                    .take(4)
                    .all(|&n| n != F)
            );
            assert_eq!(g.face_face_connectivity[[f, 4]], F);
            assert_eq!(g.face_edge_connectivity[[f, 4]], F);
        }
        // Face edges join consecutive nodes
        for f in 0..6 {
            for j in 0..4 {
                let (a, b) = (
                    g.face_node_connectivity[[f, j]],
                    g.face_node_connectivity[[f, (j + 1) % 4]],
                );
                let e = g.face_edge_connectivity[[f, j]] as usize;
                assert_eq!(
                    [a.min(b), a.max(b)],
                    [
                        g.edge_node_connectivity[[e, 0]],
                        g.edge_node_connectivity[[e, 1]]
                    ]
                );
            }
        }
        // Six equal faces tile the sphere; the top face's centroid is the north pole
        let total: f64 = g.face_area.sum();
        assert!((total - 4.0 * PI).abs() < 1e-12, "total area {total}");
        assert!(
            g.face_area
                .iter()
                .all(|&a| (a - 4.0 * PI / 6.0).abs() < 1e-12)
        );
        assert_eq!((g.face_lon[1], g.face_lat[1]), (0.0, 90.0));
        assert_eq!(g.face_lat[0], -90.0);
    }

    #[test]
    fn icosphere_euler_and_area() {
        for level in 0..4 {
            let m = build_icosphere_voronoi(level, F);
            let fnc = Array2::from_shape_vec((m.n_face, 6), m.face_node_connectivity).unwrap();
            let g =
                SurfaceGrid::from_topology(Array1::from(m.node_lon), Array1::from(m.node_lat), fnc)
                    .unwrap();
            assert_eq!(
                g.n_node as i64 - g.n_edge as i64 + g.n_face as i64,
                2,
                "level {level}"
            );
            assert!(
                (g.face_area.sum() - 4.0 * PI).abs() < 1e-10,
                "level {level}"
            );
            assert_eq!(g.n_max_node_faces, 3);
            // Each edge is shared by exactly two faces, and face_face is symmetric
            assert!(g.edge_face_connectivity.iter().all(|&f| f != F));
            for f in 0..g.n_face {
                for &n in g.face_face_connectivity.row(f).iter().filter(|&&n| n != F) {
                    assert!(
                        g.face_face_connectivity
                            .row(n as usize)
                            .iter()
                            .any(|&m| m == f as i64)
                    );
                }
            }
        }
    }

    #[test]
    fn rejects_bad_topology() {
        let (lon, lat, mut fnc) = cube();
        fnc[[0, 4]] = 3; // valid index after padding is fine only if there is no padding before it
        fnc[[0, 3]] = F;
        assert!(SurfaceGrid::from_topology(lon.clone(), lat.clone(), fnc).is_err());
        let (_, _, mut fnc) = cube();
        fnc[[2, 1]] = 99;
        assert!(SurfaceGrid::from_topology(lon.clone(), lat.clone(), fnc).is_err());
        let (_, _, mut fnc) = cube();
        fnc[[2, 1]] = -1;
        assert!(SurfaceGrid::from_topology(lon, lat, fnc).is_err());
    }

    #[test]
    fn store_roundtrip_with_region() {
        let (lon, lat, fnc) = cube();
        let dir = std::env::temp_dir().join(format!("cm_grid_test_{}", std::process::id()));
        let path = dir.join("grid.zarr");
        let mut attrs = serde_json::Map::new();
        attrs.insert("_id".into(), "abc123".into());
        write_grid_store(&path, lon.view(), lat.view(), fnc.view(), &attrs).unwrap();

        let a = read_grid_attrs(&path).unwrap();
        assert_eq!(a["_id"], "abc123");
        assert_eq!(a["n_face"], 6);
        assert_eq!(a["cratermaker_format"], GRID_FORMAT);
        let t = read_grid_store(&path).unwrap();
        assert_eq!(t.node_lon, lon);
        assert_eq!(t.node_lat, lat);
        assert_eq!(t.face_node_connectivity, fnc);

        assert!(read_grid_region(&path, "local").unwrap().is_none());
        assert!(read_grid_region_sizes(&path, "local").unwrap().is_none());
        let mut rattrs = serde_json::Map::new();
        rattrs.insert("region_radius".into(), 1.5.into());
        let region = GridRegion {
            face_indices: Array1::from(vec![1, 2]),
            node_indices: Array1::from(vec![4, 5, 6]),
            edge_indices: Array1::from(vec![0]),
            attrs: rattrs,
        };
        write_grid_region(&path, "local", &region).unwrap();
        assert_eq!(read_grid_region(&path, "local").unwrap().unwrap(), region);
        assert_eq!(
            read_grid_region_sizes(&path, "local").unwrap(),
            Some([2, 3, 1])
        );

        // Rewriting the store replaces it (regions included)
        write_grid_store(&path, lon.view(), lat.view(), fnc.view(), &attrs).unwrap();
        assert!(read_grid_region(&path, "local").unwrap().is_none());
        let _ = fs::remove_dir_all(&dir);
    }

    #[test]
    fn region_validity_detects_missing_nodes_and_unsorted_indices() {
        let m = build_icosphere_voronoi(2, F);
        let fnc = Array2::from_shape_vec((m.n_face, 6), m.face_node_connectivity).unwrap();
        let g = SurfaceGrid::from_topology(Array1::from(m.node_lon), Array1::from(m.node_lat), fnc)
            .unwrap();
        let gconn = g.global_connectivity();
        let (fi, ni, ei) = crate::surface::build_region_indices_slice(&[0, 1, 2], &gconn).unwrap();
        assert!(g.is_region_valid(&fi, &ni, &ei));

        // Dropping even one referenced corner node must fail closure
        let mut ni_missing = ni.clone();
        ni_missing.pop();
        assert!(!g.is_region_valid(&fi, &ni_missing, &ei));

        // Unsorted or duplicate indices must fail validation
        let mut fi_unsorted = fi.clone();
        fi_unsorted.swap(0, 1);
        assert!(!g.is_region_valid(&fi_unsorted, &ni, &ei));
    }
}
