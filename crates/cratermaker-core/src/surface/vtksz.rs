//! Dual-Delaunay surface mesh extraction, spherical bounding-cap estimation,
//! `SphericalKDTree` face picking, and VTK.js (`.vtksz`) PolyData scene I/O.

use crate::surface::geodesy::{LocalTangentFrame, lonlat_deg_to_unit_xyz, unit_xyz_to_lonlat_deg};
use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
use crate::surface::kdtree::SphericalKDTree;
use crate::surface::meshgen::build_icosphere_voronoi;
use crate::surface::storage::VarData;
use crate::target::{LUNAR_RADIUS_M, infer_body_name_from_radius};
use crate::{CratermakerError, Result};
use base64::Engine as _;
use ndarray::{Array1, Array2};
use rayon::prelude::*;
use serde_json::{Value, json};
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Read, Write};
use std::path::Path;
use zip::write::SimpleFileOptions;

/// Default relative radius tolerance (`8%`) when matching a `.vtksz` mesh radius to [`crate::target::TARGET_CATALOGUE`].
pub const DEFAULT_BODY_RADIUS_REL_TOL: f64 = 0.08;

/// Spherical cap bounding a regional mesh patch or surface feature.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundingCap {
    pub lon_deg: f64,
    pub lat_deg: f64,
    pub radius_m: f64,
}

impl BoundingCap {
    /// Outward unit-sphere direction `[x, y, z]` (`f64`) at the cap center.
    #[inline]
    pub fn unit_dir(&self) -> [f64; 3] {
        lonlat_deg_to_unit_xyz(self.lon_deg, self.lat_deg)
    }

    /// Outward unit-sphere direction `[x, y, z]` (`f32`) at the cap center.
    #[inline]
    pub fn unit_dir_f32(&self) -> [f32; 3] {
        let u = self.unit_dir();
        [u[0] as f32, u[1] as f32, u[2] as f32]
    }
}

/// Extracted Global or Local ENU triangle mesh arrays and elevation/scalar range telemetry.
#[derive(Clone, Debug)]
pub struct ExtractedSceneMesh {
    pub positions: Vec<[f32; 3]>,
    pub normals: Vec<[f32; 3]>,
    pub unit_dirs: Vec<[f32; 3]>,
    pub scalars: Vec<f32>,
    pub indices: Vec<u32>,
    pub scalar_min: f32,
    pub scalar_max: f32,
    pub elev_min_m: f64,
    pub elev_max_m: f64,
    pub mean_elev_m: f64,
    pub active_faces: usize,
}

/// Decoded VTK.js `.vtksz` planetary PolyData scene with dual-mesh geometry, scalar fields,
/// coverage metadata, and a [`SphericalKDTree`] spatial index for $O(\log N)$ nearest-face queries.
pub struct VtkszPolyData {
    pub body_name: String,
    pub body_radius_m: f64,
    pub is_global_coverage: bool,
    pub native_local_cap: Option<BoundingCap>,
    pub unit_dirs: Vec<[f64; 3]>,
    pub elevations_m: Vec<f64>,
    pub triangles: Vec<[u32; 3]>,
    pub tri_centers: Vec<[f32; 3]>,
    pub named_scalars: Vec<(String, Vec<f32>)>,
    pub face_kdtree: SphericalKDTree,
}

impl VtkszPolyData {
    /// Query the nearest vertex/face index to `(lon_deg, lat_deg)` in $O(\log N)$ time.
    #[inline]
    pub fn nearest_face_index(&self, lon_deg: f64, lat_deg: f64) -> Option<usize> {
        query_nearest_face(&self.face_kdtree, lon_deg, lat_deg)
    }
}

/// Build a [`SphericalKDTree`] over unit-sphere face/vertex direction vectors.
#[inline]
pub fn build_face_kdtree(unit_dirs: &[[f64; 3]]) -> SphericalKDTree {
    SphericalKDTree::from_unit_dirs(unit_dirs)
}

/// Query the nearest face/vertex index to `(lon_deg, lat_deg)` using a [`SphericalKDTree`].
#[inline]
pub fn query_nearest_face(kdtree: &SphericalKDTree, lon_deg: f64, lat_deg: f64) -> Option<usize> {
    kdtree.query_nearest_index(lon_deg, lat_deg)
}

/// Build an analytical subdivided icosphere Voronoi [`SurfaceGrid`] at `gridlevel`.
pub fn build_icosphere_grid(gridlevel: usize) -> Result<SurfaceGrid> {
    let mesh = build_icosphere_voronoi(gridlevel, INT_FILL_VALUE);
    let fnc = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity)
        .map_err(|e| CratermakerError::DimensionMismatch(e.to_string()))?;
    SurfaceGrid::from_topology(
        Array1::from_vec(mesh.node_lon),
        Array1::from_vec(mesh.node_lat),
        fnc,
    )
}

/// Unit-sphere vertex directions and triangle connectivity returned by [`build_reference_globe`].
pub type ReferenceGlobeMesh = (Vec<[f32; 3]>, Vec<[u32; 3]>);

/// Build a low-resolution unit-sphere reference globe `(unit_dirs_f32, triangles)` at icosphere `level`.
pub fn build_reference_globe(level: u32) -> Result<ReferenceGlobeMesh> {
    let grid = build_icosphere_grid(level as usize)?;
    let (dirs, tris) = build_dual_mesh_from_grid(&grid);
    let dirs_f32 = dirs
        .into_iter()
        .map(|d| [d[0] as f32, d[1] as f32, d[2] as f32])
        .collect();
    Ok((dirs_f32, tris))
}

/// Build the watertight dual Delaunay triangulation of a [`SurfaceGrid`] where vertices are the
/// `n_face` Voronoi face centroids and each Voronoi node connects its incident faces in outward
/// counter-clockwise order.
pub fn build_dual_mesh_from_grid(grid: &SurfaceGrid) -> (Vec<[f64; 3]>, Vec<[u32; 3]>) {
    let unit_dirs: Vec<[f64; 3]> = (0..grid.n_face)
        .map(|f| [grid.face_x[f], grid.face_y[f], grid.face_z[f]])
        .collect();

    let mut triangles = Vec::with_capacity(grid.n_node);
    let mut incident: Vec<usize> = Vec::with_capacity(grid.n_max_node_faces);

    for node in 0..grid.n_node {
        incident.clear();
        for &f in grid.node_face_connectivity.row(node) {
            if f != INT_FILL_VALUE && f >= 0 && (f as usize) < grid.n_face {
                incident.push(f as usize);
            }
        }
        if incident.len() < 3 {
            continue;
        }
        let n_dir = [grid.node_x[node], grid.node_y[node], grid.node_z[node]];
        if incident.len() == 3 {
            let (f0, mut f1, mut f2) = (incident[0], incident[1], incident[2]);
            let a = unit_dirs[f0];
            let b = unit_dirs[f1];
            let c = unit_dirs[f2];
            let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
            let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
            let cross = [
                ab[1] * ac[2] - ab[2] * ac[1],
                ab[2] * ac[0] - ab[0] * ac[2],
                ab[0] * ac[1] - ab[1] * ac[0],
            ];
            if cross[0] * n_dir[0] + cross[1] * n_dir[1] + cross[2] * n_dir[2] < 0.0 {
                std::mem::swap(&mut f1, &mut f2);
            }
            triangles.push([f0 as u32, f1 as u32, f2 as u32]);
        } else {
            // Sort >= 4 incident faces CCW in tangent plane of `n_dir`
            let ref_ax = if n_dir[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            let mut e1 = [
                ref_ax[1] * n_dir[2] - ref_ax[2] * n_dir[1],
                ref_ax[2] * n_dir[0] - ref_ax[0] * n_dir[2],
                ref_ax[0] * n_dir[1] - ref_ax[1] * n_dir[0],
            ];
            let inv = (e1[0] * e1[0] + e1[1] * e1[1] + e1[2] * e1[2])
                .sqrt()
                .max(1e-30)
                .recip();
            e1[0] *= inv;
            e1[1] *= inv;
            e1[2] *= inv;
            let e2 = [
                n_dir[1] * e1[2] - n_dir[2] * e1[1],
                n_dir[2] * e1[0] - n_dir[0] * e1[2],
                n_dir[0] * e1[1] - n_dir[1] * e1[0],
            ];
            incident.sort_by(|&fa, &fb| {
                let pa = unit_dirs[fa];
                let pb = unit_dirs[fb];
                let ang_a = (pa[0] * e2[0] + pa[1] * e2[1] + pa[2] * e2[2])
                    .atan2(pa[0] * e1[0] + pa[1] * e1[1] + pa[2] * e1[2]);
                let ang_b = (pb[0] * e2[0] + pb[1] * e2[1] + pb[2] * e2[2])
                    .atan2(pb[0] * e1[0] + pb[1] * e1[1] + pb[2] * e1[2]);
                ang_a.total_cmp(&ang_b)
            });
            let f0 = incident[0] as u32;
            for j in 1..(incident.len() - 1) {
                triangles.push([f0, incident[j] as u32, incident[j + 1] as u32]);
            }
        }
    }

    (unit_dirs, triangles)
}

/// Average per-node scalar values onto each Voronoi face of `grid` across its incident corner nodes.
pub fn average_nodes_to_faces(grid: &SurfaceGrid, node_vals: &[f64]) -> Vec<f64> {
    (0..grid.n_face)
        .into_par_iter()
        .with_min_len(512)
        .map(|f| {
            let mut sum = 0.0;
            let mut cnt = 0usize;
            for &ni in grid.face_node_connectivity.row(f) {
                if ni != INT_FILL_VALUE && ni >= 0 && (ni as usize) < node_vals.len() {
                    sum += node_vals[ni as usize];
                    cnt += 1;
                }
            }
            if cnt > 0 { sum / cnt as f64 } else { 0.0 }
        })
        .collect()
}

/// Convert any [`VarData`] variant into a contiguous `Vec<f64>`.
pub fn var_data_to_f64(data: &VarData) -> Vec<f64> {
    match data {
        VarData::F64(v) => v.clone(),
        VarData::F32(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::I64(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::U64(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::I32(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::U32(v) => v.iter().map(|&x| x as f64).collect(),
        VarData::Bool(v) => v.iter().map(|&x| x as f64).collect(),
    }
}

/// Estimate the bounding spherical cap `(lon_deg, lat_deg, radius_m)` enclosing a set of 3D
/// Cartesian or unit-sphere direction vectors on a sphere of `body_radius_m`.
pub fn compute_bounding_cap_from_xyz(pts: &[[f64; 3]], body_radius_m: f64) -> Option<BoundingCap> {
    if pts.is_empty() || !(body_radius_m > 0.0 && body_radius_m.is_finite()) {
        return None;
    }
    let mut sum = [0.0_f64; 3];
    let mut valid_count = 0usize;
    for &p in pts {
        let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        if n > 1.0e-15 && n.is_finite() {
            sum[0] += p[0] / n;
            sum[1] += p[1] / n;
            sum[2] += p[2] / n;
            valid_count += 1;
        }
    }
    if valid_count == 0 {
        return None;
    }
    let norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    if norm < 1.0e-12 {
        return None;
    }
    let center = [sum[0] / norm, sum[1] / norm, sum[2] / norm];
    let mut min_dot = 1.0_f64;
    for &p in pts {
        let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
        if n > 1.0e-15 && n.is_finite() {
            let d = (p[0] * center[0] + p[1] * center[1] + p[2] * center[2]) / n;
            min_dot = min_dot.min(d);
        }
    }
    let ang_rad = min_dot.clamp(-1.0, 1.0).acos();
    let (lon_deg, lat_deg) = unit_xyz_to_lonlat_deg(center);
    Some(BoundingCap {
        lon_deg,
        lat_deg,
        radius_m: (ang_rad * body_radius_m).max(50.0),
    })
}

/// Classify whether `unit_dirs` spans the global sphere or a localized regional patch (`< ~72°` half-angle).
pub fn detect_coverage_and_local_cap(
    unit_dirs: &[[f64; 3]],
    body_radius_m: f64,
) -> (bool, Option<BoundingCap>) {
    if let Some(cap) = compute_bounding_cap_from_xyz(unit_dirs, body_radius_m) {
        let ang_rad = cap.radius_m / body_radius_m.max(1.0);
        // cos(72.5°) ≈ 0.30 -> angular radius < ~72.5° indicates a regional surface patch
        if ang_rad.cos() > 0.30 {
            return (false, Some(cap));
        }
    }
    (true, None)
}

/// Compute the bounding spherical cap enclosing `face_indices` on `grid`.
pub fn compute_region_cap_from_faces(
    grid: &SurfaceGrid,
    face_indices: &[i64],
    body_radius_m: f64,
) -> Option<BoundingCap> {
    let mut sum = [0.0_f64; 3];
    let mut count = 0usize;
    for &fi in face_indices {
        if let Ok(u) = usize::try_from(fi)
            && u < grid.n_face
        {
            sum[0] += grid.face_x[u];
            sum[1] += grid.face_y[u];
            sum[2] += grid.face_z[u];
            count += 1;
        }
    }
    if count == 0 {
        return None;
    }
    let norm = (sum[0] * sum[0] + sum[1] * sum[1] + sum[2] * sum[2]).sqrt();
    if norm < 1.0e-12 {
        return None;
    }
    let center = [sum[0] / norm, sum[1] / norm, sum[2] / norm];
    let mut min_dot = 1.0_f64;
    for &fi in face_indices {
        if let Ok(u) = usize::try_from(fi)
            && u < grid.n_face
        {
            let d = grid.face_x[u] * center[0]
                + grid.face_y[u] * center[1]
                + grid.face_z[u] * center[2];
            min_dot = min_dot.min(d);
        }
    }
    let ang_rad = min_dot.clamp(-1.0, 1.0).acos();
    let (lon_deg, lat_deg) = unit_xyz_to_lonlat_deg(center);
    Some(BoundingCap {
        lon_deg,
        lat_deg,
        radius_m: (ang_rad * body_radius_m).max(50.0),
    })
}

/// Compute normalized `f32` unit-sphere centroids for every triangle in `triangles`.
pub fn compute_tri_unit_centers(unit_dirs: &[[f64; 3]], triangles: &[[u32; 3]]) -> Vec<[f32; 3]> {
    triangles
        .par_iter()
        .with_min_len(512)
        .map(|&[a, b, c]| {
            let ua = unit_dirs[a as usize];
            let ub = unit_dirs[b as usize];
            let uc = unit_dirs[c as usize];
            let sx = ua[0] + ub[0] + uc[0];
            let sy = ua[1] + ub[1] + uc[1];
            let sz = ua[2] + ub[2] + uc[2];
            let inv = (sx * sx + sy * sy + sz * sz).sqrt().max(1e-20).recip();
            [(sx * inv) as f32, (sy * inv) as f32, (sz * inv) as f32]
        })
        .collect()
}

/// Compute area-weighted outward-oriented vertex normals for `positions` and `triangles`.
///
/// When `outward_refs` is `Some(unit_dirs)`, each face normal is oriented outward relative to the
/// planetary sphere (`n · u >= 0`); when `None`, normals are oriented toward `+Z` (`Local` ENU mode).
pub fn compute_vertex_normals(
    positions: &[[f32; 3]],
    triangles: &[[u32; 3]],
    outward_refs: Option<&[[f64; 3]]>,
) -> Vec<[f32; 3]> {
    let mut accum = vec![[0.0_f32; 3]; positions.len()];
    for &[ia, ib, ic] in triangles {
        let a = positions[ia as usize];
        let b = positions[ib as usize];
        let c = positions[ic as usize];
        let ab = [b[0] - a[0], b[1] - a[1], b[2] - a[2]];
        let ac = [c[0] - a[0], c[1] - a[1], c[2] - a[2]];
        let mut n = [
            ab[1] * ac[2] - ab[2] * ac[1],
            ab[2] * ac[0] - ab[0] * ac[2],
            ab[0] * ac[1] - ab[1] * ac[0],
        ];
        let orient_dot = if let Some(refs) = outward_refs {
            let r = refs[ia as usize];
            n[0] * (r[0] as f32) + n[1] * (r[1] as f32) + n[2] * (r[2] as f32)
        } else {
            n[2]
        };
        if orient_dot < 0.0 {
            n = [-n[0], -n[1], -n[2]];
        }
        for idx in [ia as usize, ib as usize, ic as usize] {
            accum[idx][0] += n[0];
            accum[idx][1] += n[1];
            accum[idx][2] += n[2];
        }
    }

    accum
        .into_par_iter()
        .with_min_len(512)
        .map(|n| {
            let len2 = n[0] * n[0] + n[1] * n[1] + n[2] * n[2];
            if len2 > 1.0e-24 {
                let inv = len2.sqrt().recip();
                [n[0] * inv, n[1] * inv, n[2] * inv]
            } else {
                [0.0, 0.0, 1.0]
            }
        })
        .collect()
}

/// Compute a robust `(lo, hi)` display range (`1%..99%` percentiles when `>= 200` finite samples,
/// falling back to exact `min..max`).
pub fn robust_scalar_range(vals: &[f32]) -> (f32, f32) {
    let mut finite: Vec<f32> = vals.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.is_empty() {
        return (-1.0, 1.0);
    }
    finite.sort_unstable_by(f32::total_cmp);
    let n = finite.len();
    let (mut lo, mut hi) = if n >= 200 {
        (finite[n / 100], finite[(n * 99) / 100])
    } else {
        (finite[0], finite[n - 1])
    };
    if (hi - lo).abs() < 1.0e-6 {
        lo = finite[0];
        hi = finite[n - 1];
    }
    if (hi - lo).abs() < 1.0e-6 {
        lo -= 1.0;
        hi += 1.0;
    }
    (lo, hi)
}

/// Finite `(min, max)` range of an `f64` slice (`(0.0, 0.0)` when empty or all non-finite).
pub fn min_max_f64(vals: &[f64]) -> (f64, f64) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for &v in vals {
        if v.is_finite() {
            lo = lo.min(v);
            hi = hi.max(v);
        }
    }
    if !lo.is_finite() {
        (0.0, 0.0)
    } else {
        (lo, hi)
    }
}

/// Extract a unit-sphere normalized Global 3D mesh from `(unit_dirs, elevations_m, scalars, triangles)`.
pub fn extract_global_mesh(
    unit_dirs: &[[f64; 3]],
    elevations_m: &[f64],
    scalars: &[f32],
    triangles: &[[u32; 3]],
    body_radius_m: f64,
    vertical_exag: f64,
) -> ExtractedSceneMesh {
    let n_verts = unit_dirs.len().min(elevations_m.len()).min(scalars.len());
    let r0 = body_radius_m.max(1.0);
    let exag = vertical_exag.max(0.0);

    let positions: Vec<[f32; 3]> = (0..n_verts)
        .into_par_iter()
        .with_min_len(512)
        .map(|i| {
            let u = unit_dirs[i];
            let scale = ((r0 + exag * elevations_m[i]) / r0).max(0.05);
            [
                (u[0] * scale) as f32,
                (u[1] * scale) as f32,
                (u[2] * scale) as f32,
            ]
        })
        .collect();

    let normals = compute_vertex_normals(&positions, triangles, Some(&unit_dirs[..n_verts]));
    let unit_dirs_f32: Vec<[f32; 3]> = unit_dirs[..n_verts]
        .iter()
        .map(|&u| [u[0] as f32, u[1] as f32, u[2] as f32])
        .collect();
    let (smin, smax) = robust_scalar_range(&scalars[..n_verts]);
    let (emin, emax) = min_max_f64(&elevations_m[..n_verts]);

    let mut indices = Vec::with_capacity(triangles.len() * 3);
    for tri in triangles {
        indices.extend_from_slice(tri);
    }

    ExtractedSceneMesh {
        positions,
        normals,
        unit_dirs: unit_dirs_f32,
        scalars: scalars[..n_verts].to_vec(),
        indices,
        scalar_min: smin,
        scalar_max: smax,
        elev_min_m: emin,
        elev_max_m: emax,
        mean_elev_m: 0.0,
        active_faces: triangles.len(),
    }
}

/// Extract a horizon-flattened Local East-North-Up (`ENU`) terrain patch inside `cap`.
#[allow(clippy::too_many_arguments)]
pub fn extract_local_enu_mesh(
    unit_dirs: &[[f64; 3]],
    elevations_m: &[f64],
    scalars: &[f32],
    triangles: &[[u32; 3]],
    tri_centers: &[[f32; 3]],
    cap: BoundingCap,
    body_radius_m: f64,
    vertical_exag: f64,
    keep_all_triangles: bool,
) -> ExtractedSceneMesh {
    let frame = LocalTangentFrame::new(cap.lon_deg, cap.lat_deg, cap.radius_m, body_radius_m);
    let cos_thresh = frame.cos_horizon_threshold(1.03) as f32;
    let cap_dir_f32 = cap.unit_dir_f32();

    let selected_tris: Vec<[u32; 3]> = if keep_all_triangles {
        triangles.to_vec()
    } else {
        triangles
            .par_iter()
            .zip(tri_centers.par_iter())
            .with_min_len(512)
            .filter_map(|(&tri, &c)| {
                let dot = c[0] * cap_dir_f32[0] + c[1] * cap_dir_f32[1] + c[2] * cap_dir_f32[2];
                if dot >= cos_thresh { Some(tri) } else { None }
            })
            .collect()
    };

    let active_tris = if selected_tris.is_empty() && !triangles.is_empty() {
        let (best_idx, _) = tri_centers
            .iter()
            .enumerate()
            .max_by(|(_, a), (_, b)| {
                let da = a[0] * cap_dir_f32[0] + a[1] * cap_dir_f32[1] + a[2] * cap_dir_f32[2];
                let db = b[0] * cap_dir_f32[0] + b[1] * cap_dir_f32[1] + b[2] * cap_dir_f32[2];
                da.total_cmp(&db)
            })
            .unwrap();
        vec![triangles[best_idx]]
    } else {
        selected_tris
    };

    let mut remap = vec![u32::MAX; unit_dirs.len()];
    let mut orig_verts = Vec::new();
    let mut indices = Vec::with_capacity(active_tris.len() * 3);
    let mut local_tris = Vec::with_capacity(active_tris.len());

    for [a, b, c] in active_tris {
        let mut mapped = [0u32; 3];
        for (slot, old_idx) in [a, b, c].into_iter().enumerate() {
            let old_u = old_idx as usize;
            let new_idx = if remap[old_u] != u32::MAX {
                remap[old_u]
            } else {
                let id = orig_verts.len() as u32;
                remap[old_u] = id;
                orig_verts.push(old_u);
                id
            };
            mapped[slot] = new_idx;
        }
        local_tris.push(mapped);
        indices.extend_from_slice(&mapped);
    }

    let mut elev_sum = 0.0_f64;
    let mut emin = f64::INFINITY;
    let mut emax = f64::NEG_INFINITY;
    let mut local_scalars = Vec::with_capacity(orig_verts.len());
    let mut local_unit_dirs = Vec::with_capacity(orig_verts.len());
    for &old_u in &orig_verts {
        let h = elevations_m[old_u];
        elev_sum += h;
        emin = emin.min(h);
        emax = emax.max(h);
        local_scalars.push(scalars[old_u]);
        let u = unit_dirs[old_u];
        local_unit_dirs.push([u[0] as f32, u[1] as f32, u[2] as f32]);
    }
    let mean_elev = if orig_verts.is_empty() {
        0.0
    } else {
        elev_sum / orig_verts.len() as f64
    };
    if !emin.is_finite() {
        emin = 0.0;
        emax = 0.0;
    }

    let positions: Vec<[f32; 3]> = orig_verts
        .par_iter()
        .with_min_len(512)
        .map(|&old_u| {
            frame.project_unit_xyz_norm(
                unit_dirs[old_u],
                elevations_m[old_u],
                mean_elev,
                vertical_exag,
            )
        })
        .collect();

    let normals = compute_vertex_normals(&positions, &local_tris, None);
    let (smin, smax) = robust_scalar_range(&local_scalars);

    ExtractedSceneMesh {
        positions,
        normals,
        unit_dirs: local_unit_dirs,
        scalars: local_scalars,
        indices,
        scalar_min: smin,
        scalar_max: smax,
        elev_min_m: emin,
        elev_max_m: emax,
        mean_elev_m: mean_elev,
        active_faces: local_tris.len(),
    }
}

/// Convert unit-sphere directions and radial elevations (`m`) into 3D world-space positions (`m`).
pub fn export_cartesian_positions_m(
    unit_dirs: &[[f64; 3]],
    elevations_m: &[f64],
    body_radius_m: f64,
) -> Vec<[f64; 3]> {
    let r0 = body_radius_m.max(1.0);
    unit_dirs
        .iter()
        .zip(elevations_m.iter())
        .map(|(u, &z)| {
            let r = (r0 + z).max(1.0);
            [u[0] * r, u[1] * r, u[2] * r]
        })
        .collect()
}

/// Parse a VTK.js `.vtksz` ZIP archive into a [`VtkszPolyData`] scene.
pub fn load_vtksz_scene(path: &Path) -> Result<VtkszPolyData> {
    let mut file = File::open(path).map_err(|e| {
        CratermakerError::Storage(format!("Failed to open {}: {e}", path.display()))
    })?;
    let mut header = [0u8; 40];
    if let Ok(n) = file.read(&mut header)
        && header[..n].starts_with(b"version https://git-lfs.github.com/spec/")
    {
        return Err(CratermakerError::Storage(format!(
            "File {} is an unhydrated Git LFS pointer; run 'git lfs pull' to fetch binary assets.",
            path.display()
        )));
    }
    let file = File::open(path).map_err(|e| {
        CratermakerError::Storage(format!("Failed to open {}: {e}", path.display()))
    })?;
    let mut archive = zip::ZipArchive::new(file).map_err(|e| {
        CratermakerError::Storage(format!(
            "Invalid .vtksz ZIP archive {}: {e}",
            path.display()
        ))
    })?;

    let mut json_str = String::new();
    archive
        .by_name("index.json")
        .map_err(|e| {
            CratermakerError::Storage(format!("Missing index.json in {}: {e}", path.display()))
        })?
        .read_to_string(&mut json_str)?;

    let root: Value = serde_json::from_str(&json_str)?;

    let hashes = root
        .get("hashes")
        .and_then(Value::as_object)
        .ok_or_else(|| {
            CratermakerError::DataCorruption(
                "Missing 'hashes' dictionary in .vtksz index.json".into(),
            )
        })?;

    let poly = find_first_polydata(&root).ok_or_else(|| {
        CratermakerError::DataCorruption("No vtkPolyData node found in .vtksz scene".into())
    })?;

    let pts_hash = poly
        .pointer("/points/hash")
        .or_else(|| poly.pointer("/points/values"))
        .and_then(Value::as_str)
        .ok_or_else(|| {
            CratermakerError::DataCorruption("Missing points hash in vtkPolyData".into())
        })?;
    let pts_f64 = decode_hash_as_f64(hashes, pts_hash)?;
    if pts_f64.len() < 9 || !pts_f64.len().is_multiple_of(3) {
        return Err(CratermakerError::DataCorruption(format!(
            "Invalid vtkPoints length: {}",
            pts_f64.len()
        )));
    }
    let n_verts = pts_f64.len() / 3;

    let polys_hash = poly
        .pointer("/polys/hash")
        .or_else(|| poly.pointer("/polys/values"))
        .and_then(Value::as_str)
        .ok_or_else(|| {
            CratermakerError::DataCorruption("Missing polys hash in vtkPolyData".into())
        })?;
    let polys_i32 = decode_hash_as_i32(hashes, polys_hash)?;

    // Fan-triangulate VTK cell array `[k, v0, v1, ..., v_{k-1}, ...]`
    let mut triangles = Vec::with_capacity(polys_i32.len() / 4);
    let mut cursor = 0usize;
    while cursor < polys_i32.len() {
        let k = polys_i32[cursor] as isize;
        cursor += 1;
        if k < 3 || cursor + (k as usize) > polys_i32.len() {
            break;
        }
        let k_u = k as usize;
        let v0 = polys_i32[cursor] as u32;
        for j in 1..(k_u - 1) {
            let v1 = polys_i32[cursor + j] as u32;
            let v2 = polys_i32[cursor + j + 1] as u32;
            if (v0 as usize) < n_verts && (v1 as usize) < n_verts && (v2 as usize) < n_verts {
                triangles.push([v0, v1, v2]);
            }
        }
        cursor += k_u;
    }

    let mut radii = Vec::with_capacity(n_verts);
    let mut unit_dirs = Vec::with_capacity(n_verts);
    for &[x, y, z] in pts_f64.as_chunks::<3>().0 {
        let r = (x * x + y * y + z * z).sqrt().max(1.0e-9);
        radii.push(r);
        unit_dirs.push([x / r, y / r, z / r]);
    }

    let explicit_r = root
        .get("cratermaker_radius_m")
        .and_then(Value::as_f64)
        .filter(|&r| r > 0.0 && r.is_finite());
    let body_radius_m = if let Some(r) = explicit_r {
        r
    } else {
        let mut sorted_r = radii.clone();
        sorted_r.sort_by(f64::total_cmp);
        sorted_r[sorted_r.len() / 2]
    };

    let body_name = root
        .get("cratermaker_body")
        .and_then(Value::as_str)
        .filter(|s| !s.trim().is_empty())
        .map(str::to_string)
        .or_else(|| {
            infer_body_name_from_radius(body_radius_m, DEFAULT_BODY_RADIUS_REL_TOL)
                .map(str::to_string)
        })
        .unwrap_or_else(|| format!("Body (R={:.1} km)", body_radius_m * 1e-3));

    // Decode point-data scalar arrays (`numberOfComponents == 1`, `size == n_verts`)
    let mut named_scalars: Vec<(String, Vec<f32>)> = Vec::new();
    let mut face_elev_f64: Option<Vec<f64>> = None;

    if let Some(fields) = poly.get("fields").and_then(Value::as_array) {
        for field in fields {
            decode_scalar_field_node(
                field,
                hashes,
                n_verts,
                &mut face_elev_f64,
                &mut named_scalars,
            );
        }
    }
    if named_scalars.is_empty()
        && let Some(arrays) = poly.pointer("/pointData/arrays").and_then(Value::as_array)
    {
        for item in arrays {
            let node = item.get("data").unwrap_or(item);
            decode_scalar_field_node(
                node,
                hashes,
                n_verts,
                &mut face_elev_f64,
                &mut named_scalars,
            );
        }
    }

    let elevations_m: Vec<f64> = if let Some(fe) = face_elev_f64 {
        fe
    } else {
        radii.iter().map(|&r| r - body_radius_m).collect()
    };

    if named_scalars.is_empty() {
        named_scalars.push((
            "radial_relief".to_string(),
            elevations_m.iter().map(|&e| e as f32).collect(),
        ));
    }

    let (is_global_coverage, native_local_cap) =
        detect_coverage_and_local_cap(&unit_dirs, body_radius_m);
    let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
    let face_kdtree = build_face_kdtree(&unit_dirs);

    Ok(VtkszPolyData {
        body_name,
        body_radius_m,
        is_global_coverage,
        native_local_cap,
        unit_dirs,
        elevations_m,
        triangles,
        tri_centers,
        named_scalars,
        face_kdtree,
    })
}

/// Write a self-contained VTK.js `.vtksz` ZIP archive readable by PyVista / ParaView Glance and [`load_vtksz_scene`].
pub fn write_vtksz_scene(
    out_path: &Path,
    body_name: &str,
    body_radius_m: f64,
    positions_m: &[[f64; 3]],
    triangles: &[[u32; 3]],
    point_scalars: &[(&str, &[f32])],
) -> Result<()> {
    if let Some(parent) = out_path.parent()
        && !parent.as_os_str().is_empty()
    {
        fs::create_dir_all(parent)?;
    }

    let mut pts_bytes = Vec::with_capacity(positions_m.len() * 24);
    for &[x, y, z] in positions_m {
        pts_bytes.extend_from_slice(&x.to_le_bytes());
        pts_bytes.extend_from_slice(&y.to_le_bytes());
        pts_bytes.extend_from_slice(&z.to_le_bytes());
    }

    let mut polys_bytes = Vec::with_capacity(triangles.len() * 16);
    for &[a, b, c] in triangles {
        polys_bytes.extend_from_slice(&3_i32.to_le_bytes());
        polys_bytes.extend_from_slice(&(a as i32).to_le_bytes());
        polys_bytes.extend_from_slice(&(b as i32).to_le_bytes());
        polys_bytes.extend_from_slice(&(c as i32).to_le_bytes());
    }

    let b64 = base64::engine::general_purpose::STANDARD;
    let mut hashes = serde_json::Map::new();
    hashes.insert(
        "pts_0".to_string(),
        json!({
            "hash": "pts_0",
            "type": "Float64Array",
            "content": b64.encode(&pts_bytes),
        }),
    );
    hashes.insert(
        "polys_0".to_string(),
        json!({
            "hash": "polys_0",
            "type": "Int32Array",
            "content": b64.encode(&polys_bytes),
        }),
    );

    let mut fields = Vec::new();
    let mut point_arrays = Vec::new();
    for (idx, &(name, vals)) in point_scalars.iter().enumerate() {
        if vals.len() != positions_m.len() {
            continue;
        }
        let hkey = format!("sc_{idx}");
        let mut sbytes = Vec::with_capacity(vals.len() * 4);
        for &v in vals {
            sbytes.extend_from_slice(&v.to_le_bytes());
        }
        hashes.insert(
            hkey.clone(),
            json!({
                "hash": hkey,
                "type": "Float32Array",
                "content": b64.encode(&sbytes),
            }),
        );
        fields.push(json!({
            "hash": hkey,
            "vtkClass": "vtkDataArray",
            "name": name,
            "numberOfComponents": 1,
            "size": vals.len(),
            "dataType": "Float32Array",
            "location": "pointData",
            "registration": if idx == 0 { "setScalars" } else { "addArray" },
        }));
        point_arrays.push(json!({
            "data": {
                "vtkClass": "vtkDataArray",
                "name": name,
                "numberOfComponents": 1,
                "size": vals.len(),
                "dataType": "Float32Array",
                "hash": hkey,
                "values": hkey,
            }
        }));
    }

    let root = json!({
        "version": 1.0,
        "cratermaker_body": body_name,
        "cratermaker_radius_m": body_radius_m,
        "hashes": hashes,
        "scene": [{
            "type": "vtkPolyData",
            "properties": {
                "points": {
                    "vtkClass": "vtkPoints",
                    "name": "Points",
                    "numberOfComponents": 3,
                    "size": positions_m.len() * 3,
                    "dataType": "Float64Array",
                    "hash": "pts_0",
                    "values": "pts_0",
                },
                "polys": {
                    "vtkClass": "vtkCellArray",
                    "numberOfComponents": 1,
                    "size": triangles.len() * 4,
                    "dataType": "Int32Array",
                    "hash": "polys_0",
                    "values": "polys_0",
                },
                "fields": fields,
                "pointData": {
                    "vtkClass": "vtkDataSetAttributes",
                    "activeScalars": 0,
                    "arrays": point_arrays,
                }
            }
        }]
    });

    let file = File::create(out_path)?;
    let mut zip = zip::ZipWriter::new(BufWriter::new(file));
    let opts = SimpleFileOptions::default().compression_method(zip::CompressionMethod::Deflated);
    zip.start_file("index.json", opts)?;
    let json_bytes = serde_json::to_vec(&root)?;
    zip.write_all(&json_bytes)?;
    zip.finish()?;
    Ok(())
}

/// Multi-interval synthetic Moon icosphere scene data for zero-disk preview/demo rendering.
pub struct SyntheticDemoScene {
    pub body_name: String,
    pub body_radius_m: f64,
    pub intervals: Vec<i64>,
    pub time_ma_by_interval: Vec<Option<f64>>,
    pub unit_dirs: Vec<[f64; 3]>,
    pub triangles: Vec<[u32; 3]>,
    pub tri_centers: Vec<[f32; 3]>,
    pub face_kdtree: SphericalKDTree,
    pub per_interval_elev_m: Vec<Vec<f64>>,
    pub per_interval_regolith_m: Vec<Vec<f32>>,
}

/// Build a deterministic 4-interval Moon icosphere demonstration scene in memory (no disk I/O).
pub fn build_synthetic_moon_demo() -> SyntheticDemoScene {
    const DEMO_GRID_LEVEL: usize = 5;
    const DEMO_INITIAL_REGOLITH_M: f32 = 5.0;
    const DEMO_CRATERS: [(f64, f64, f64); 24] = [
        (18.0, 14.0, 520e3),
        (-32.0, -18.0, 680e3),
        (65.0, 28.0, 440e3),
        (-85.0, 22.0, 590e3),
        (135.0, -35.0, 740e3),
        (-145.0, 42.0, 500e3),
        (10.0, -48.0, 380e3),
        (44.0, -12.0, 310e3),
        (-12.0, 36.0, 340e3),
        (25.0, 20.0, 190e3),
        (8.0, 8.0, 150e3),
        (-24.0, -10.0, 220e3),
        (95.0, 12.0, 410e3),
        (-60.0, -44.0, 360e3),
        (168.0, 15.0, 460e3),
        (-115.0, -25.0, 330e3),
        (21.0, 16.0, 95e3),
        (14.0, 11.0, 85e3),
        (-30.0, -22.0, 130e3),
        (52.0, 33.0, 165e3),
        (-5.0, -15.0, 260e3),
        (78.0, -28.0, 290e3),
        (-165.0, -12.0, 390e3),
        (32.0, 58.0, 280e3),
    ];

    let r0 = LUNAR_RADIUS_M;
    let grid = build_icosphere_grid(DEMO_GRID_LEVEL).expect("valid icosphere grid");
    let (unit_dirs, triangles) = build_dual_mesh_from_grid(&grid);
    let tri_centers = compute_tri_unit_centers(&unit_dirs, &triangles);
    let face_kdtree = build_face_kdtree(&unit_dirs);

    let mut elev = vec![0.0_f64; grid.n_face];
    let mut regolith = vec![DEMO_INITIAL_REGOLITH_M; grid.n_face];
    let mut per_interval_elev_m = Vec::with_capacity(4);
    let mut per_interval_regolith_m = Vec::with_capacity(4);

    per_interval_elev_m.push(elev.clone());
    per_interval_regolith_m.push(regolith.clone());

    for chunk in DEMO_CRATERS.chunks(8) {
        for &(lon_deg, lat_deg, diam_m) in chunk {
            let rad_m = 0.5 * diam_m;
            let depth_m = 0.045 * diam_m.powf(0.82);
            let rim_h = 0.22 * depth_m;
            let c = lonlat_deg_to_unit_xyz(lon_deg, lat_deg);
            let max_ang = (3.2 * rad_m / r0).min(PI);
            let cos_lim = max_ang.cos();

            for (i, u) in unit_dirs.iter().enumerate() {
                let dot = (u[0] * c[0] + u[1] * c[1] + u[2] * c[2]).clamp(-1.0, 1.0);
                if dot < cos_lim {
                    continue;
                }
                let dist = dot.acos() * r0;
                let rn = dist / rad_m;
                if rn < 1.0 {
                    let bowl = -depth_m * (1.0 - rn * rn) + rim_h * rn.powi(4);
                    let peak = if diam_m > 300e3 && rn < 0.24 {
                        0.28 * depth_m * (1.0 - (rn / 0.24).powi(2))
                    } else {
                        0.0
                    };
                    elev[i] = 0.35 * elev[i] + bowl + peak;
                    regolith[i] = regolith[i] * 0.4 + 12.0;
                } else if rn < 3.0 {
                    let ejecta =
                        rim_h * rn.powf(-3.0) * (1.0 - ((rn - 1.0) / 2.0).powi(2)).max(0.0);
                    elev[i] += ejecta;
                    regolith[i] += (ejecta.max(0.0) * 0.65) as f32;
                }
            }
        }
        per_interval_elev_m.push(elev.clone());
        per_interval_regolith_m.push(regolith.clone());
    }

    SyntheticDemoScene {
        body_name: "Moon".to_string(),
        body_radius_m: r0,
        intervals: vec![0, 1, 2, 3],
        time_ma_by_interval: vec![Some(4000.0), Some(3850.0), Some(3200.0), Some(0.0)],
        unit_dirs,
        triangles,
        tri_centers,
        face_kdtree,
        per_interval_elev_m,
        per_interval_regolith_m,
    }
}

fn decode_scalar_field_node(
    field: &Value,
    hashes: &serde_json::Map<String, Value>,
    n_verts: usize,
    face_elev_f64: &mut Option<Vec<f64>>,
    named_scalars: &mut Vec<(String, Vec<f32>)>,
) {
    let name = field.get("name").and_then(Value::as_str).unwrap_or("");
    let ncomp = field
        .get("numberOfComponents")
        .and_then(Value::as_u64)
        .unwrap_or(1);
    let hash = field
        .get("hash")
        .or_else(|| field.get("values"))
        .and_then(Value::as_str)
        .unwrap_or("");
    if ncomp == 1
        && !name.is_empty()
        && !hash.is_empty()
        && !named_scalars.iter().any(|(k, _)| k == name)
        && let Ok(vals) = decode_hash_as_f64(hashes, hash)
        && vals.len() == n_verts
    {
        if name == "face_elevation" {
            *face_elev_f64 = Some(vals.clone());
        }
        named_scalars.push((
            name.to_string(),
            vals.into_iter().map(|v| v as f32).collect(),
        ));
    }
}

fn find_first_polydata(node: &Value) -> Option<&Value> {
    match node {
        Value::Object(map) => {
            if map.get("type").and_then(Value::as_str) == Some("vtkPolyData")
                && let Some(props) = map.get("properties")
                && props.is_object()
            {
                return Some(props);
            }
            for v in map.values() {
                if let Some(found) = find_first_polydata(v) {
                    return Some(found);
                }
            }
            None
        }
        Value::Array(arr) => {
            for v in arr {
                if let Some(found) = find_first_polydata(v) {
                    return Some(found);
                }
            }
            None
        }
        _ => None,
    }
}

fn decode_hash_bytes(
    hashes: &serde_json::Map<String, Value>,
    hash: &str,
) -> Result<(String, Vec<u8>)> {
    let entry = hashes.get(hash).and_then(Value::as_object).ok_or_else(|| {
        CratermakerError::DataCorruption(format!("Hash '{hash}' missing in .vtksz archive"))
    })?;
    let dtype = entry
        .get("type")
        .and_then(Value::as_str)
        .unwrap_or("")
        .to_string();
    let b64 = entry
        .get("content")
        .and_then(Value::as_str)
        .ok_or_else(|| {
            CratermakerError::DataCorruption(format!("Hash '{hash}' missing base64 content"))
        })?;
    let raw = base64::engine::general_purpose::STANDARD.decode(b64.trim())?;
    Ok((dtype, raw))
}

fn decode_hash_as_f64(hashes: &serde_json::Map<String, Value>, hash: &str) -> Result<Vec<f64>> {
    let (dtype, raw) = decode_hash_bytes(hashes, hash)?;
    match dtype.as_str() {
        "Float64Array" => Ok(raw
            .as_chunks::<8>()
            .0
            .iter()
            .map(|&b| f64::from_le_bytes(b))
            .collect()),
        "Float32Array" => Ok(raw
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&b| f32::from_le_bytes(b) as f64)
            .collect()),
        "Int32Array" => Ok(raw
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&b| i32::from_le_bytes(b) as f64)
            .collect()),
        "Uint8Array" => Ok(raw.into_iter().map(|b| b as f64).collect()),
        other => Err(CratermakerError::DataCorruption(format!(
            "Unsupported numeric array type '{other}' in .vtksz"
        ))),
    }
}

fn decode_hash_as_i32(hashes: &serde_json::Map<String, Value>, hash: &str) -> Result<Vec<i32>> {
    let (dtype, raw) = decode_hash_bytes(hashes, hash)?;
    match dtype.as_str() {
        "Int32Array" | "Uint32Array" => Ok(raw
            .as_chunks::<4>()
            .0
            .iter()
            .map(|&b| i32::from_le_bytes(b))
            .collect()),
        "Int64Array" => Ok(raw
            .as_chunks::<8>()
            .0
            .iter()
            .map(|&b| i64::from_le_bytes(b) as i32)
            .collect()),
        other => Err(CratermakerError::DataCorruption(format!(
            "Unsupported index array type '{other}' in .vtksz"
        ))),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dual_mesh_bounding_cap_kdtree_and_vtksz_roundtrip() {
        let grid = build_icosphere_grid(2).expect("icosphere grid");
        let (unit_dirs, tris) = build_dual_mesh_from_grid(&grid);
        assert_eq!(unit_dirs.len(), grid.n_face);
        assert_eq!(tris.len(), grid.n_node);

        let r_moon = LUNAR_RADIUS_M;
        let elev: Vec<f64> = (0..grid.n_face)
            .map(|f| 1200.0 * grid.face_lat[f].to_radians().sin())
            .collect();
        let scalars: Vec<f32> = elev.iter().map(|&z| z as f32).collect();
        let positions_m = export_cartesian_positions_m(&unit_dirs, &elev, r_moon);

        let dir = std::env::temp_dir().join(format!("cm_vtksz_test_{}", std::process::id()));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        let vtksz_path = dir.join("scene.vtksz");

        write_vtksz_scene(
            &vtksz_path,
            "Moon",
            r_moon,
            &positions_m,
            &tris,
            &[("face_elevation", &scalars)],
        )
        .expect("write vtksz");

        let loaded = load_vtksz_scene(&vtksz_path).expect("load vtksz");
        assert_eq!(loaded.body_name, "Moon");
        assert!((loaded.body_radius_m - r_moon).abs() < 1.0);
        assert!(loaded.is_global_coverage);
        assert_eq!(loaded.unit_dirs.len(), grid.n_face);
        assert_eq!(loaded.triangles.len(), grid.n_node);
        assert_eq!(loaded.named_scalars.len(), 1);
        assert_eq!(loaded.named_scalars[0].0, "face_elevation");

        // Nearest face via KD-tree matches exact face centroid
        let idx = loaded.nearest_face_index(grid.face_lon[7], grid.face_lat[7]);
        assert_eq!(idx, Some(7));

        // Global and Local ENU mesh extraction work cleanly
        let gmesh = extract_global_mesh(
            &loaded.unit_dirs,
            &loaded.elevations_m,
            &loaded.named_scalars[0].1,
            &loaded.triangles,
            loaded.body_radius_m,
            2.0,
        );
        assert_eq!(gmesh.active_faces, grid.n_node);

        let lmesh = extract_local_enu_mesh(
            &loaded.unit_dirs,
            &loaded.elevations_m,
            &loaded.named_scalars[0].1,
            &loaded.triangles,
            &loaded.tri_centers,
            BoundingCap {
                lon_deg: 0.0,
                lat_deg: 0.0,
                radius_m: 600.0e3,
            },
            loaded.body_radius_m,
            2.0,
            false,
        );
        assert!(lmesh.active_faces > 0 && lmesh.active_faces < grid.n_node);

        // Node-to-face averaging preserves constant values
        let ones = vec![42.0; grid.n_node];
        let avg = average_nodes_to_faces(&grid, &ones);
        assert!(avg.iter().all(|&v| (v - 42.0).abs() < 1e-12));

        let _ = fs::remove_dir_all(&dir);
    }
}
