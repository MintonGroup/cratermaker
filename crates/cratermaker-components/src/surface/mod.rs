//! Surface mesh views, diffusion, slope collapse, geodesy, region extraction, and storage.

pub mod geodesy;
pub mod grid;
pub mod kdtree;
pub mod meshgen;
pub mod ragged;
pub mod reference;
pub mod region;
pub mod storage;

pub use geodesy::*;
pub use reference::{fit_reference_plane, reference_surface};
pub use region::*;

use crate::ArrayResult;
use noise::{NoiseFn, RotatePoint, ScalePoint, SuperSimplex};
use ndarray::prelude::*;
use rayon::prelude::*;

/// Represents a local region of a surface mesh with various attributes accessible as array views.
pub struct LocalSurfaceView<'a> {
    pub n_face: usize,
    pub pix: f64,
    pub face_area: ArrayView1<'a, f64>,
    pub face_elevation: ArrayView1<'a, f64>,
    pub face_indices: ArrayView1<'a, i64>,
    pub face_lon: ArrayView1<'a, f64>,
    pub face_lat: ArrayView1<'a, f64>,
    pub face_x: ArrayView1<'a, f64>,
    pub face_y: ArrayView1<'a, f64>,
    pub face_z: ArrayView1<'a, f64>,

    pub n_node: usize,
    pub node_elevation: ArrayView1<'a, f64>,
    pub node_indices: ArrayView1<'a, i64>,
    pub node_lon: ArrayView1<'a, f64>,
    pub node_lat: ArrayView1<'a, f64>,
    pub node_x: ArrayView1<'a, f64>,
    pub node_y: ArrayView1<'a, f64>,
    pub node_z: ArrayView1<'a, f64>,

    pub n_edge: usize,
    pub edge_indices: ArrayView1<'a, i64>,
    pub edge_length: ArrayView1<'a, f64>,

    pub face_edge_connectivity: ArrayView2<'a, i64>,
    pub face_node_connectivity: ArrayView2<'a, i64>,
    pub face_face_connectivity: ArrayView2<'a, i64>,
    pub node_face_connectivity: ArrayView2<'a, i64>,
    pub edge_face_connectivity: ArrayView2<'a, i64>,
    pub edge_node_connectivity: ArrayView2<'a, i64>,
    pub edge_face_distance: ArrayView1<'a, f64>,

    // The following are optional, as they will not be present if the LocalSurfaceView represents a global Surface object
    pub face_proj_x: Option<ArrayView1<'a, f64>>,
    pub face_proj_y: Option<ArrayView1<'a, f64>>,
    pub node_proj_x: Option<ArrayView1<'a, f64>>,
    pub node_proj_y: Option<ArrayView1<'a, f64>>,
    pub face_distance: Option<ArrayView1<'a, f64>>,
    pub face_bearing: Option<ArrayView1<'a, f64>>,
    pub region_radius: Option<f64>,
    pub location: Option<(f64, f64)>,
    pub crater_id: Option<ArrayView2<'a, u64>>,
    pub desloped_face_elevation: Option<ArrayView1<'a, f64>>,
}

/// Applies one explicit diffusion update step over a surface mesh with variable diffusivity.
///
/// This function computes the change in elevation for each face on the mesh using a
/// face-centered finite-volume formulation of the operator:
///     ∂h/∂t = ∇ · (κ ∇h)
/// where κ varies per face. For each face, the flux with its neighbors is computed
/// using the expression (κ_f + κ_n)/2 * (h_n - h_f), summing over all neighbors n.
///
/// # Arguments
///
/// * `face_kappa` - Topographic diffusivity (1D array of length n_face)
/// * `face_variable` - The variable to diffuse at each face (1D array of length n_face). Typically it will be region.face_elevation
/// * `region` - A LocalSurfaceView object representing the local mesh region.
///
/// # Returns
///
/// A NumPy array of shape (n_face,) giving the elevation change per face of the local mesh for this update step.
///
/// Directed volume transfer between two adjacent local-region faces produced by a diffusion or
/// slope-collapse step.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct EdgeTransfer {
    /// Local index of the donor face.
    pub src: usize,
    /// Local index of the receiver face.
    pub dst: usize,
    /// Positive volume transferred from `src` to `dst` [m^3].
    pub volume: f64,
}

fn edge_volumes_to_transfers(edge_faces: &[[usize; 2]], net_edge_vol: &[f64]) -> Vec<EdgeTransfer> {
    let mut out = Vec::new();
    for (&[f1, f2], &v) in edge_faces.iter().zip(net_edge_vol.iter()) {
        if v > 0.0 {
            out.push(EdgeTransfer {
                src: f2,
                dst: f1,
                volume: v,
            });
        } else if v < 0.0 {
            out.push(EdgeTransfer {
                src: f1,
                dst: f2,
                volume: -v,
            });
        }
    }
    out
}

pub fn apply_diffusion(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> ArrayResult {
    let (delta, _) = apply_diffusion_with_topology(face_kappa, face_variable, region, &mut None, false)?;
    Ok(delta)
}

/// Same as [`apply_diffusion`], additionally returning the exact net directed volume transfers
/// across every active mesh edge so lateral material transport conserves volume identically.
pub fn apply_diffusion_with_transfers(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>), String> {
    apply_diffusion_with_topology(face_kappa, face_variable, region, &mut None, true)
}

/// Minimum number of items per rayon task in the diffusion loops. Small regions are processed on fewer threads, which avoids
/// fork/join overhead dominating the run time. This only affects scheduling, not results.
const DIFFUSION_MIN_PAR_LEN: usize = 2048;

/// Edge-to-face and face-to-edge incidence of a region, used by the diffusion update.
///
/// The face-to-edge lists are stored in CSR form, and each face's list is in increasing edge order (and, for the same edge,
/// the first face of the edge before the second). This is the same order in which the original edge-wise scatter added flux
/// contributions to each face, so gathering per face reproduces its floating-point summation order exactly.
pub struct DiffusionTopology {
    /// The two faces of each edge: [first, second]
    edge_faces: Vec<[usize; 2]>,
    /// incidence[offsets[f]..offsets[f + 1]] are the incidences of face f
    offsets: Vec<usize>,
    /// (edge index, true if the face is the second face of the edge)
    incidence: Vec<(usize, bool)>,
}

impl DiffusionTopology {
    /// The edges of face `f` as `(edge index, true if the face is the second face of the edge)`, in increasing edge order.
    fn incidence_of(&self, f: usize) -> &[(usize, bool)] {
        &self.incidence[self.offsets[f]..self.offsets[f + 1]]
    }

    pub fn new(region: &LocalSurfaceView<'_>) -> Self {
        let n_edges = region.edge_face_connectivity.nrows();
        let n_faces = region.n_face;
        let mut edge_faces = vec![[usize::MAX; 2]; n_edges];
        let mut counts = vec![0usize; n_faces + 1];
        let mut valid_edges = 0usize;
        for e in 0..n_edges {
            let Some((f1, f2)) = extract_edge_faces(
                region.edge_face_connectivity.row(e),
                e,
                n_faces,
                "DiffusionTopology::new",
            ) else {
                continue;
            };
            if region.edge_face_distance[e] <= 0.0 {
                continue;
            }
            edge_faces[e] = [f1, f2];
            counts[f1 + 1] += 1;
            counts[f2 + 1] += 1;
            valid_edges += 1;
        }
        for f in 0..n_faces {
            counts[f + 1] += counts[f];
        }
        let offsets = counts;
        let mut cursor = offsets.clone();
        let mut incidence = vec![(0usize, false); 2 * valid_edges];
        for (e, &[f1, f2]) in edge_faces.iter().enumerate() {
            if f1 == usize::MAX {
                continue;
            }
            incidence[cursor[f1]] = (e, false);
            cursor[f1] += 1;
            incidence[cursor[f2]] = (e, true);
            cursor[f2] += 1;
        }
        Self {
            edge_faces,
            offsets,
            incidence,
        }
    }
}

/// Same as `apply_diffusion`, but reuses (or lazily builds) the region's `DiffusionTopology`, so that repeated calls on the same
/// region (e.g. from `slope_collapse`) do not rebuild it.
fn apply_diffusion_with_topology(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>), String> {
    // Compute initial dt von neumann stability condition
    let dt_max = compute_dt_max(face_kappa, region);

    let mut face_delta = Array1::<f64>::zeros(region.n_face);

    if !dt_max.is_finite() || dt_max <= 0.0 {
        return Ok((face_delta, Vec::new()));
    }

    let nloops = (1.0 / dt_max).ceil() as usize;
    let dt = 1.0 / nloops as f64;
    let fac = dt / 2.0;

    let topology = topology.get_or_insert_with(|| DiffusionTopology::new(region));
    let edge_faces = &topology.edge_faces;
    let offsets = &topology.offsets;
    let incidence = &topology.incidence;
    let mut flux = vec![0.0f64; edge_faces.len()];
    let mut net_edge_vol = if record_transfers {
        vec![0.0f64; edge_faces.len()]
    } else {
        Vec::new()
    };

    for _ in 0..nloops {
        // Flux across each edge, using the face_delta from the previous step
        flux.par_iter_mut()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .enumerate()
            .for_each(|(e, flux_e)| {
                let [f1, f2] = edge_faces[e];
                if f1 == usize::MAX {
                    *flux_e = 0.0;
                    return;
                }
                let distance = region.edge_face_distance[e];
                let length = region.edge_length[e];

                debug_assert!(distance > 0.0, "non-positive distance at edge {}", e);

                let h1 = face_variable[f1] + face_delta[f1];
                let h2 = face_variable[f2] + face_delta[f2];
                let k1 = face_kappa[f1];
                let k2 = face_kappa[f2];

                *flux_e = (k1 + k2) * (h2 - h1) / distance * length;
            });

        if record_transfers {
            net_edge_vol
                .par_iter_mut()
                .with_min_len(DIFFUSION_MIN_PAR_LEN)
                .zip(flux.par_iter())
                .for_each(|(acc, &fl)| {
                    *acc += fac * fl;
                });
        }

        // Gather each face's flux contributions in edge order and update it
        face_delta
            .as_slice_mut()
            .expect("face_delta is contiguous")
            .par_iter_mut()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .enumerate()
            .for_each(|(f, delta_f)| {
                let area = region.face_area[f];
                let mut dhdt = 0.0f64;
                for &(e, is_second) in &incidence[offsets[f]..offsets[f + 1]] {
                    if is_second {
                        dhdt += -flux[e] / area;
                    } else {
                        dhdt += flux[e] / area;
                    }
                }
                *delta_f += fac * dhdt;
            });
    }

    let transfers = if record_transfers {
        edge_volumes_to_transfers(edge_faces, &net_edge_vol)
    } else {
        Vec::new()
    };
    Ok((face_delta, transfers))
}

/// Computes the gradient vector in a radial direction defined by the face bearing at a face using the Green-Gauss method.
///
///
/// This function is designed to be parallel and returns a NumPy array of slopes
/// corresponding to the provided face indices.
///
/// # Arguments
/// * `variable` - The variable to compute the gradient for at each face (1D array).
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
/// An arrays of radial gradient values same length as `face_indices`.
///
pub fn compute_radial_gradient(
    variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> ArrayResult {
    let bearings = region
        .face_bearing
        .as_ref()
        .ok_or("face_bearing required")?;
    let bearings_rad = bearings.mapv(|b| b.to_radians());
    let radgrad: Vec<f64> = (0..region.n_face)
        .into_par_iter()
        .map(|f| {
            let (grad_zonal, grad_meridional) = compute_one_face_gradient(f, variable, region);
            let bearing = bearings_rad[f];
            grad_meridional * bearing.cos() + grad_zonal * bearing.sin()
        })
        .collect();
    Ok(Array1::from_vec(radgrad))
}

/// Computes the gradient vector in a azimuthal direction defined by the face bearing at a face using the Green-Gauss method.
///
///
/// This function is designed to be parallel and returns a NumPy array of slopes
/// corresponding to the provided face indices.
///
/// # Arguments
/// * `variable` - The variable to compute the gradient for at each face (1D array).
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
/// An arrays of radial gradient values same length as `face_indices`.
///
pub fn compute_azimuthal_gradient(
    variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> ArrayResult {
    let bearings = region
        .face_bearing
        .as_ref()
        .ok_or("face_bearing required")?;
    let bearings_rad = bearings.mapv(|b| b.to_radians());
    let azgrad: Vec<f64> = (0..region.n_face)
        .into_par_iter()
        .map(|f| {
            let (grad_zonal, grad_meridional) = compute_one_face_gradient(f, variable, region);
            let bearing = bearings_rad[f];
            grad_meridional * bearing.sin() - grad_zonal * bearing.cos()
        })
        .collect();
    Ok(Array1::from_vec(azgrad))
}

/// Computes the slope squared at a face using the Green-Gauss method.
///
/// For each face, this function estimates the gradient vector (∂h/∂x, ∂h/∂y)
/// in the local tangent plane by summing contributions from all connected neighbors,
/// using the Green-Gauss theorem applied to the face's surrounding edges.
/// Returns the squared magnitude of this gradient as the slope squared.
///
/// For each neighbor, we take the vector (dx, dy) in the tangent plane and the elevation difference dh,
/// and estimate the gradient using the Green-Gauss formula.
/// Since we lack explicit (x, y) positions, we approximate dx, dy as unit vectors around the face.
/// This provides a reasonable local coordinate system for gradient estimation.
///
/// # Arguments
/// * `f` - Index of the face to compute the slope squared for.
/// * `face_elevation` - The variable to compute the gradient for at each face (1D array).
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
///
/// The squared magnitude of the gradient vector at face `f`.
///
fn compute_face_slope_squared(
    f: usize,
    face_elevation: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> f64 {
    let (dh_dx, dh_dy) = compute_one_face_gradient(f, face_elevation, region);
    return dh_dx * dh_dx + dh_dy * dh_dy;
}

/// Computes the gradient vector (∂h/∂x, ∂h/∂y) at a face using the Green-Gauss method.
///
/// For each face, this function estimates the gradient vector (∂h/∂x, ∂h/∂y)
/// in the local tangent plane by summing contributions from all connected neighbors,
/// using the Green-Gauss theorem applied to the face's surrounding edges.
/// Returns the squared magnitude of this gradient as the slope squared.
///
/// For each neighbor, we take the vector (dx, dy) in the tangent plane and the elevation difference dh,
/// and estimate the gradient using the Green-Gauss formula.
///
/// # Arguments
/// * `f` - Index of the face to compute the gradient for.
/// * `variable` - The variable to compute the gradient for at each face (1D array same length as number of faces).
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
///
/// A tuple representing the zonal and meridional components of the gradient vector at face `f`.
///
#[inline(always)]
fn compute_one_face_gradient(
    f: usize,
    variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> (f64, f64) {
    let connected_edges: ArrayView1<'_, i64> = region.face_edge_connectivity.row(f);
    let mut dh_zonal = 0.0;
    let mut dh_meridional = 0.0;
    let mut weight_sum = 0.0;
    let lon_f = region.face_lon[f];
    let lat_f = region.face_lat[f];

    // This will gather up the distance to each neighboring edge ands its length for the flux calculation
    let mut neighbors = Vec::new();
    for &edge_id in connected_edges.iter() {
        if edge_id < 0 {
            continue;
        }
        let e = edge_id as usize;

        let (f1, f2) = match extract_edge_faces(
            region.edge_face_connectivity.row(e),
            e,
            region.n_face,
            "compute_one_face_gradient",
        ) {
            Some(pair) => pair,
            None => continue,
        };

        let other = if f == f1 {
            f2
        } else if f == f2 {
            f1
        } else {
            continue;
        };
        let d = region.edge_face_distance[e];
        let l = region.edge_length[e];
        if d <= 0.0 || l <= 0.0 {
            continue;
        }
        neighbors.push((other, d, l));
    }

    let n = neighbors.len();
    if n < 2 {
        return (0.0, 0.0);
    }

    // Weighted least squares for the gradient g: each neighbor gives the directional derivative dz / distance = g . u along the
    // unit vector u towards it, weighted by the length of the shared edge. Solving the normal equations M g = b, with
    // M = sum(w u u^T) and b = sum(w (dz / distance) u), is exact for a linear field on any mesh (normalizing b by sum(w) alone
    // instead would give half the gradient on a regular mesh, since sum(w u u^T) = sum(w) / 2 I there).
    let (mut m_zz, mut m_zm, mut m_mm) = (0.0, 0.0, 0.0);
    for &(other, distance, length) in neighbors.iter() {
        let theta = compute_one_bearing(
            lon_f.to_radians(),
            lat_f.to_radians(),
            region.face_lon[other].to_radians(),
            region.face_lat[other].to_radians(),
        );
        let dir_zonal = theta.sin();
        let dir_meridional = theta.cos();
        let derivative = (variable[other] - variable[f]) / distance;

        m_zz += length * dir_zonal * dir_zonal;
        m_zm += length * dir_zonal * dir_meridional;
        m_mm += length * dir_meridional * dir_meridional;
        dh_zonal += length * derivative * dir_zonal;
        dh_meridional += length * derivative * dir_meridional;
        weight_sum += length;
    }

    let det = m_zz * m_mm - m_zm * m_zm;
    if weight_sum > 0.0 && det > 1e-12 * weight_sum * weight_sum {
        return (
            (m_mm * dh_zonal - m_zm * dh_meridional) / det,
            (m_zz * dh_meridional - m_zm * dh_zonal) / det,
        );
    }

    (0.0, 0.0)
}

/// Computes the square root of the maximum squared slope at each face in a surface mesh.
///
/// For each face in the given `face_indices` subset, this function calculates the steepest
/// slope using pairs of neighboring faces, where slope is defined as the change in elevation
/// divided by the great-circle (haversine) distance. The result is the maximum root-sum-square
/// slope magnitude from adjacent neighbor pairs.
///
/// This function is designed to be parallel and returns a NumPy array of slopes
/// corresponding to the provided face indices.
///
/// # Arguments
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
/// A NumPy array of slope values (1D array), same length as `face_indices`.
///
pub fn compute_slope(region: &LocalSurfaceView<'_>) -> ArrayResult {
    let n_face = region.n_face;
    let slope_vec: Vec<_> = (0..n_face)
        .into_par_iter()
        .map(|f| {
            let slope_sq = compute_face_slope_squared(f, region.face_elevation.view(), region);
            slope_sq.sqrt()
        })
        .collect();
    Ok(Array1::from_vec(slope_vec))
}

/// Collapses slopes steeper than the critical slope by diffusion, and returns the resulting face elevation change.
///
/// Each iteration gives every face that is steeper than the critical slope a diffusivity that grows with its steepness, and
/// applies one diffusion step, until no face is too steep (or for at most 1000 iterations).
///
/// A diffusion step only changes the faces on the edges of steep faces, and a face's slope depends only on its own elevation and
/// those of its edge neighbors. So after the first iteration, only the faces that changed and their neighbors have their slopes
/// re-evaluated, and each diffusion step is applied only across the edges of steep faces. This gives the same result as
/// re-evaluating and diffusing the whole region every iteration, at a cost proportional to the size of the collapsing area.
///
/// # Arguments
///
/// * `critical_slope` - Maximum allowable slope (rise over run, e.g. 0.7 for about 35 degrees).
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
///
/// The change in elevation of each face.
pub fn slope_collapse(critical_slope: f64, region: &LocalSurfaceView<'_>) -> ArrayResult {
    let critical = Array1::<f64>::from_elem(region.n_face, critical_slope);
    slope_collapse_field(critical.view(), region)
}

/// Same as [`slope_collapse`], additionally returning the exact net directed volume transfers
/// across every active mesh edge.
pub fn slope_collapse_with_transfers(
    critical_slope: f64,
    region: &LocalSurfaceView<'_>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>), String> {
    let critical = Array1::<f64>::from_elem(region.n_face, critical_slope);
    slope_collapse_field_with_transfers(critical.view(), region)
}

/// The upper envelope of cones dropping from each face at a slope that varies from face to face.
///
/// Each face is raised to the highest of its own height and `h(g) - max_slope(f) * d(f, g)` over the faces g it is connected
/// to through the mesh, where d is the distance between face centers along the path. The cones are propagated from the highest
/// faces down (as in Dijkstra's algorithm), so the result is exact on the mesh's face graph and takes O(n log n) time. Faces
/// are never lowered.
///
/// # Arguments
///
/// * `heights` - The height of each face.
/// * `max_slope` - The slope (rise over run) at which the cones fall through each face.
/// * `region` - The mesh.
///
/// # Returns
///
/// The height of each face.
pub fn slope_limited_envelope(
    heights: ArrayView1<'_, f64>,
    max_slope: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> Result<Array1<f64>, String> {
    use std::cmp::Ordering;
    use std::collections::BinaryHeap;

    if heights.len() != region.n_face || max_slope.len() != region.n_face {
        return Err("heights and max_slope must have one value per face".into());
    }
    // A slope that is not positive would make the cones rise instead of fall, and the propagation would not end
    if max_slope.iter().any(|&m| !(m > 0.0 && m.is_finite())) {
        return Err("max_slope must be positive and finite".into());
    }
    #[derive(PartialEq)]
    struct Item(f64, usize);
    impl Eq for Item {}
    impl PartialOrd for Item {
        fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
            Some(self.cmp(other))
        }
    }
    impl Ord for Item {
        fn cmp(&self, other: &Self) -> Ordering {
            self.0.total_cmp(&other.0)
        }
    }
    let topology = DiffusionTopology::new(region);
    let mut h = heights.to_owned();
    let lowest = h.iter().cloned().fold(f64::INFINITY, f64::min);
    let mut heap: BinaryHeap<Item> = (0..region.n_face).filter(|&f| h[f] > lowest).map(|f| Item(h[f], f)).collect();
    while let Some(Item(value, f)) = heap.pop() {
        if value < h[f] {
            continue; // a stale entry
        }
        for &(e, is_second) in topology.incidence_of(f) {
            let g = topology.edge_faces[e][usize::from(!is_second)];
            let candidate = value - max_slope[g] * region.edge_face_distance[e];
            if candidate > h[g] {
                h[g] = candidate;
                heap.push(Item(candidate, g));
            }
        }
    }
    Ok(h)
}

/// Collapses slopes steeper than a critical slope that varies from face to face (see [`slope_collapse`]).
///
/// # Arguments
///
/// * `critical_slope` - Maximum allowable slope of each face (rise over run).
/// * `region` - Reference to the local surface data structure containing mesh information.
///
/// # Returns
///
/// The change in elevation of each face.
pub fn slope_collapse_field(critical_slope: ArrayView1<'_, f64>, region: &LocalSurfaceView<'_>) -> ArrayResult {
    let (delta, _) = slope_collapse_field_inner(critical_slope, region, false)?;
    Ok(delta)
}

/// Same as [`slope_collapse_field`], additionally returning the exact net directed volume transfers
/// across every active mesh edge.
pub fn slope_collapse_field_with_transfers(
    critical_slope: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>), String> {
    slope_collapse_field_inner(critical_slope, region, true)
}

fn slope_collapse_field_inner(
    critical_slope: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    record_transfers: bool,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>), String> {
    const LOOP_LIMIT: usize = 1000;
    let n_face = region.n_face;
    if critical_slope.len() != n_face {
        return Err("critical_slope must have one value per face".into());
    }
    let critical_slope_sq: Vec<f64> = critical_slope.iter().map(|&c| c * c).collect();
    // The diffusivity that is stable with a time step of 1
    let diffmax = compute_dt_max(Array1::<f64>::ones(n_face).view(), region);

    let base = region.face_elevation;
    let mut total_delta = Array1::<f64>::zeros(n_face);
    let mut elevation = base.to_owned();
    let mut slope_sq: Vec<f64> = (0..n_face)
        .into_par_iter()
        .with_min_len(DIFFUSION_MIN_PAR_LEN)
        .map(|f| compute_face_slope_squared(f, elevation.view(), region))
        .collect();
    let mut steep: Vec<usize> = (0..n_face)
        .filter(|&f| slope_sq[f] > critical_slope_sq[f])
        .collect();
    if steep.is_empty() {
        return Ok((total_delta, Vec::new()));
    }

    let topology = DiffusionTopology::new(region);
    let mut scratch = ActiveDiffusionScratch::new(n_face, topology.edge_faces.len());
    let mut net_edge_vol = if record_transfers {
        vec![0.0f64; topology.edge_faces.len()]
    } else {
        Vec::new()
    };
    let mut kappa = vec![0.0f64; n_face];
    let mut face_mark = vec![false; n_face];

    for _ in 0..LOOP_LIMIT {
        if steep.is_empty() {
            break;
        }
        for &f in &steep {
            kappa[f] = diffmax * (1.0 + slope_sq[f] / critical_slope_sq[f]) * 10.0;
        }
        let touched = diffuse_active_edges(
            &steep,
            &kappa,
            elevation.view(),
            region,
            &topology,
            &mut scratch,
            if record_transfers {
                Some(&mut net_edge_vol)
            } else {
                None
            },
        );
        for &(f, step) in &touched {
            total_delta[f] += step;
            elevation[f] = base[f] + total_delta[f];
        }
        for &f in &steep {
            kappa[f] = 0.0;
        }

        // The faces whose slope may have changed: those that changed, and their neighbors
        let mut candidates: Vec<usize> = Vec::with_capacity(touched.len() * 2);
        for &(f, _) in &touched {
            if !face_mark[f] {
                face_mark[f] = true;
                candidates.push(f);
            }
        }
        for &(f, _) in &touched {
            for &(e, is_second) in topology.incidence_of(f) {
                let other = topology.edge_faces[e][usize::from(!is_second)];
                if !face_mark[other] {
                    face_mark[other] = true;
                    candidates.push(other);
                }
            }
        }
        for &f in &candidates {
            face_mark[f] = false;
        }
        let new_slopes: Vec<f64> = candidates
            .par_iter()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .map(|&f| compute_face_slope_squared(f, elevation.view(), region))
            .collect();
        steep.clear();
        for (&f, &s) in candidates.iter().zip(new_slopes.iter()) {
            slope_sq[f] = s;
            if s > critical_slope_sq[f] {
                steep.push(f);
            }
        }
    }
    let transfers = if record_transfers {
        edge_volumes_to_transfers(&topology.edge_faces, &net_edge_vol)
    } else {
        Vec::new()
    };
    Ok((total_delta, transfers))
}

/// Reusable work arrays for [`diffuse_active_edges`], kept all-zero (or unset) between calls.
struct ActiveDiffusionScratch {
    /// Per face: the change in elevation during the current step
    step: Vec<f64>,
    /// Per face: the sum of the inverse stable time steps of its active edges
    inverse_dt_sum: Vec<f64>,
    /// Per face: whether it is in the list of touched faces
    touched: Vec<bool>,
    /// Per edge: its position in the list of active edges, or `usize::MAX` if it is not active
    edge_position: Vec<usize>,
}

impl ActiveDiffusionScratch {
    fn new(n_face: usize, n_edge: usize) -> Self {
        Self {
            step: vec![0.0; n_face],
            inverse_dt_sum: vec![0.0; n_face],
            touched: vec![false; n_face],
            edge_position: vec![usize::MAX; n_edge],
        }
    }
}

/// Applies one diffusion step (as `apply_diffusion` does) in which only the faces in `active` have a nonzero diffusivity.
///
/// Only the edges of active faces carry any flux, so the step is computed on those edges and the faces they touch, summing each
/// face's fluxes in the same order as the full diffusion step.
///
/// # Returns
///
/// The faces the step changed, with their change in elevation.
fn diffuse_active_edges(
    active: &[usize],
    kappa: &[f64],
    elevation: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &DiffusionTopology,
    scratch: &mut ActiveDiffusionScratch,
    mut net_edge_vol: Option<&mut [f64]>,
) -> Vec<(usize, f64)> {
    // The edges of the active faces, in increasing order, and the faces on them
    let mut edges: Vec<usize> = Vec::new();
    for &f in active {
        for &(e, _) in topology.incidence_of(f) {
            if scratch.edge_position[e] == usize::MAX {
                scratch.edge_position[e] = 0;
                edges.push(e);
            }
        }
    }
    edges.sort_unstable();
    let mut faces: Vec<usize> = Vec::new();
    for (i, &e) in edges.iter().enumerate() {
        scratch.edge_position[e] = i;
        for &f in &topology.edge_faces[e] {
            if !scratch.touched[f] {
                scratch.touched[f] = true;
                faces.push(f);
            }
        }
    }

    // The largest stable time step, as `compute_dt_max` computes it (only edges with a positive diffusivity contribute)
    for &e in &edges {
        let distance = region.edge_face_distance[e];
        if distance <= 0.0 {
            continue;
        }
        let [f1, f2] = topology.edge_faces[e];
        let k_avg = 0.5 * (kappa[f1] + kappa[f2]);
        let length = region.edge_length[e];
        if k_avg > 0.0 {
            scratch.inverse_dt_sum[f1] += 2.0 * k_avg * length / (distance * region.face_area[f1]);
            scratch.inverse_dt_sum[f2] += 2.0 * k_avg * length / (distance * region.face_area[f2]);
        }
    }
    let dt_max = faces
        .iter()
        .map(|&f| scratch.inverse_dt_sum[f])
        .filter(|&x| x > 0.0)
        .map(|x| 1.0 / x)
        .fold(f64::INFINITY, f64::min);
    for &f in &faces {
        scratch.inverse_dt_sum[f] = 0.0;
    }

    if dt_max.is_finite() && dt_max > 0.0 {
        let nloops = (1.0 / dt_max).ceil() as usize;
        let fac = (1.0 / nloops as f64) / 2.0;
        for _ in 0..nloops {
            let step = &scratch.step;
            let flux: Vec<f64> = edges
                .par_iter()
                .with_min_len(DIFFUSION_MIN_PAR_LEN)
                .map(|&e| {
                    let [f1, f2] = topology.edge_faces[e];
                    let h1 = elevation[f1] + step[f1];
                    let h2 = elevation[f2] + step[f2];
                    (kappa[f1] + kappa[f2]) * (h2 - h1) / region.edge_face_distance[e]
                        * region.edge_length[e]
                })
                .collect();
            if let Some(acc) = net_edge_vol.as_deref_mut() {
                for (&e, &fl) in edges.iter().zip(flux.iter()) {
                    acc[e] += fac * fl;
                }
            }
            let edge_position = &scratch.edge_position;
            let dhdt: Vec<f64> = faces
                .par_iter()
                .with_min_len(DIFFUSION_MIN_PAR_LEN)
                .map(|&f| {
                    let area = region.face_area[f];
                    let mut dhdt = 0.0f64;
                    for &(e, is_second) in topology.incidence_of(f) {
                        let i = edge_position[e];
                        if i == usize::MAX {
                            continue;
                        }
                        if is_second {
                            dhdt += -flux[i] / area;
                        } else {
                            dhdt += flux[i] / area;
                        }
                    }
                    dhdt
                })
                .collect();
            for (&f, &d) in faces.iter().zip(dhdt.iter()) {
                scratch.step[f] += fac * d;
            }
        }
    }

    let touched: Vec<(usize, f64)> = faces.iter().map(|&f| (f, scratch.step[f])).collect();
    for &f in &faces {
        scratch.step[f] = 0.0;
        scratch.touched[f] = false;
    }
    for &e in &edges {
        scratch.edge_position[e] = usize::MAX;
    }
    touched
}

/// Computes node elevations as area-weighted averages of adjacent face elevations.
///
/// # Arguments
///
/// * `region` - A LocalSurfaceView object representing the local mesh region.
///
/// # Returns
///
/// A NumPy array of node elevations (1D array).
///
pub fn interpolate_node_elevation_from_faces(region: &LocalSurfaceView<'_>) -> ArrayResult {
    let mut result = Array1::<f64>::zeros(region.n_node);

    for (node_id, row) in region.node_face_connectivity.outer_iter().enumerate() {
        let mut weighted_sum = 0.0;
        let mut area_sum = 0.0;

        for &face_id in row.iter() {
            if face_id < 0 {
                continue;
            }
            let f = face_id as usize;
            weighted_sum += region.face_elevation[f] * region.face_area[f];
            area_sum += region.face_area[f];
        }

        if area_sum > 0.0 {
            result[node_id] = weighted_sum / area_sum;
        }
    }

    Ok(result)
}

/// Computes 3D turbulence noise using multi-octave rotated simplex noise.
///
/// This function generates noise values over 3D positions defined by the arrays `x`, `y`, and `z`,
/// using a fractal sum of multiple noise octaves. Each octave is scaled by `freq^i` and `pers^i`,
/// and spatially rotated using the axis-angle values provided in `anchor`.
///
/// The result is normalized and scaled by `noise_height`.
///
/// # Arguments
/// * `x`, `y`, `z` - 1D arrays of the same length giving 3D positions.
/// * `noise_height` - Final amplitude scaling factor.
/// * `noise_width` - Base spatial scale (inverse frequency) of noise.
/// * `freq` - Frequency multiplier per octave (e.g., 2.0).
/// * `pers` - Amplitude multiplier per octave (e.g., 0.5).
/// * `anchor` - 2D array (num_octaves x 3) with rotation axis (x, y, z) per octave.
/// * `seed` - Seed for the noise generator.
///
/// # Returns
/// A 1D NumPy array of noise values, one per input coordinate triplet.
pub fn turbulence_noise(
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    z: ArrayView1<'_, f64>,
    noise_height: f64,
    noise_width: f64,
    freq: f64,
    pers: f64,
    anchor: ArrayView2<'_, f64>,
    seed: u32,
) -> ArrayResult {
    // Get the maximum value in the x array as the scale
    let n_points = x.len();
    let mut result = Array1::<f64>::zeros(n_points);
    let num_octaves = anchor.nrows();

    let mut norm = 0.5;
    for i in 0..num_octaves {
        let spatial_fac = freq.powi(i as i32) / noise_width;
        let noise_mag = pers.powi(i as i32);
        let rot_x = anchor[[i, 0]];
        let rot_y = anchor[[i, 1]];
        let rot_z = anchor[[i, 2]];
        norm += 0.5 * noise_mag;

        //let noise_source = Source::simplex(32345142).scale([spatial_fac, spatial_fac, spatial_fac]).rotate([rot_x,rot_y,rot_z]);
        let base = SuperSimplex::new(seed);
        let scaled = ScalePoint::new(base).set_scale(spatial_fac);
        let noise_source = RotatePoint::new(scaled).set_angles(rot_x, rot_y, rot_z, 0.0);

        let noise_values: Vec<f64> = (0..n_points)
            .into_par_iter()
            .map(|i| {
                let xv = x[i];
                let yv = y[i];
                let zv = z[i];
                noise_source.get([xv, yv, zv]) * noise_mag
            })
            .collect();
        for (r, &val) in result.iter_mut().zip(noise_values.iter()) {
            *r += val;
        }
    }

    for val in result.iter_mut() {
        *val *= noise_height / norm;
    }

    Ok(result)
}

