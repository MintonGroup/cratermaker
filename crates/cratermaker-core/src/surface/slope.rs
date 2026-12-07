//! Directional face gradients and critical-slope mass-wasting collapse.

use super::diffusion::{
    ActiveDiffusionScratch, DIFFUSION_MIN_PAR_LEN, DiffusionTopology,
    diffuse_active_edges_cancellable, edge_volumes_to_transfers,
};
use super::geodesy::{compute_dt_max, compute_one_bearing, extract_edge_faces};
use super::{EdgeTransfer, LocalSurfaceView, extract_usize_face_indices};
use crate::{ArrayResult, CratermakerError, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::f64::consts::{PI, TAU};
use std::sync::atomic::AtomicBool;

/// Local outward radial azimuth (radians clockwise from north) at face `f` relative to the region center.
#[inline]
fn local_radial_azimuth_rad(
    f: usize,
    region: &LocalSurfaceView<'_>,
    fallback_bearing_deg: f64,
) -> f64 {
    if let Some((orig_lon_deg, orig_lat_deg)) = region.location {
        let lon_f = region.face_lon[f];
        let lat_f = region.face_lat[f];
        if (lon_f - orig_lon_deg).abs() > 1e-12 || (lat_f - orig_lat_deg).abs() > 1e-12 {
            let back_azimuth = compute_one_bearing(
                lon_f.to_radians(),
                lat_f.to_radians(),
                orig_lon_deg.to_radians(),
                orig_lat_deg.to_radians(),
            );
            return (back_azimuth + PI).rem_euclid(TAU);
        }
    }
    fallback_bearing_deg.to_radians()
}

/// Computes the gradient component in the outward radial direction from the region origin at each face.
pub fn compute_radial_gradient(
    variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> ArrayResult {
    let bearings = region
        .face_bearing
        .as_ref()
        .ok_or_else(|| CratermakerError::InvalidInput("face_bearing required".into()))?;
    let radgrad: Vec<f64> = (0..region.n_face)
        .into_par_iter()
        .with_min_len(512)
        .map(|f| {
            let (grad_zonal, grad_meridional) = compute_one_face_gradient(f, variable, region);
            let bearing = local_radial_azimuth_rad(f, region, bearings[f]);
            grad_meridional * bearing.cos() + grad_zonal * bearing.sin()
        })
        .collect();
    Ok(Array1::from_vec(radgrad))
}

/// Computes the gradient component in the azimuthal direction around the region origin at each face.
pub fn compute_azimuthal_gradient(
    variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> ArrayResult {
    let bearings = region
        .face_bearing
        .as_ref()
        .ok_or_else(|| CratermakerError::InvalidInput("face_bearing required".into()))?;
    let azgrad: Vec<f64> = (0..region.n_face)
        .into_par_iter()
        .with_min_len(512)
        .map(|f| {
            let (grad_zonal, grad_meridional) = compute_one_face_gradient(f, variable, region);
            let bearing = local_radial_azimuth_rad(f, region, bearings[f]);
            grad_meridional * bearing.sin() - grad_zonal * bearing.cos()
        })
        .collect();
    Ok(Array1::from_vec(azgrad))
}

/// Computes the squared gradient magnitude `|∇h|² = (∂h/∂x)² + (∂h/∂y)²` at face `f`.
///
/// Evaluates [`compute_one_face_gradient`] via an edge-length-weighted 2×2 least-squares fit
/// of directional finite differences across the interior dual edges incident on `f`, and returns
/// the sum of squares of its zonal (East) and meridional (North) components.
fn compute_face_slope_squared(
    f: usize,
    face_elevation: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> f64 {
    let (dh_dx, dh_dy) = compute_one_face_gradient(f, face_elevation, region);
    dh_dx * dh_dx + dh_dy * dh_dy
}

/// Estimates the local tangent-plane gradient `(∂h/∂x, ∂h/∂y)` (zonal East, meridional North)
/// at face `f` by solving an edge-length-weighted 2×2 least-squares directional-derivative system.
///
/// Each interior edge `e` connecting `f` to neighbor `other` with Voronoi edge length `L_e` and
/// great-circle center spacing `d_e` contributes a directional finite difference
/// `g_e = (variable[other] - variable[f]) / d_e` along forward azimuth unit vector
/// `u_e = (sin θ_e, cos θ_e)`. Solving `(∑ L_e u_e u_eᵀ) ∇h = ∑ L_e g_e u_e` analytically yields
/// an exact linear-field reconstruction on irregular spherical Voronoi meshes in zero heap allocations.
/// Returns `(0.0, 0.0)` when fewer than two valid neighbors exist or the normal matrix is degenerate.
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
    let (mut m_zz, mut m_zm, mut m_mm) = (0.0, 0.0, 0.0);
    let mut n_neighbors = 0usize;
    let lon_f_rad = region.face_lon[f].to_radians();
    let lat_f_rad = region.face_lat[f].to_radians();
    let var_f = variable[f];

    // Weighted least squares in a single zero-allocation pass over incident edges
    for &edge_id in connected_edges.iter() {
        if edge_id < 0 {
            continue;
        }
        let e = edge_id as usize;
        let Some((f1, f2)) =
            extract_edge_faces(region.edge_face_connectivity.row(e), region.n_face)
        else {
            continue;
        };
        let other = if f == f1 {
            f2
        } else if f == f2 {
            f1
        } else {
            continue;
        };
        let distance = region.edge_face_distance[e];
        let length = region.edge_length[e];
        if !(distance > 0.0 && distance.is_finite() && length > 0.0 && length.is_finite()) {
            continue;
        }
        let var_other = variable[other];
        if !var_other.is_finite() || !var_f.is_finite() {
            continue;
        }
        n_neighbors += 1;

        let theta = compute_one_bearing(
            lon_f_rad,
            lat_f_rad,
            region.face_lon[other].to_radians(),
            region.face_lat[other].to_radians(),
        );
        let (dir_zonal, dir_meridional) = theta.sin_cos();
        let derivative = (var_other - var_f) / distance;

        m_zz += length * dir_zonal * dir_zonal;
        m_zm += length * dir_zonal * dir_meridional;
        m_mm += length * dir_meridional * dir_meridional;
        dh_zonal += length * derivative * dir_zonal;
        dh_meridional += length * derivative * dir_meridional;
        weight_sum += length;
    }

    if n_neighbors == 0 || weight_sum <= 0.0 {
        return (0.0, 0.0);
    }

    let det = m_zz * m_mm - m_zm * m_zm;
    // Well-conditioned 2D stencil (`det > 1e-3 * tr(M)^2`, condition number < 1000).
    if n_neighbors >= 2 && det > 1e-3 * weight_sum * weight_sum {
        return (
            (m_mm * dh_zonal - m_zm * dh_meridional) / det,
            (m_zz * dh_meridional - m_zm * dh_zonal) / det,
        );
    }

    // Rank-1 fallback for boundary or nearly collinear neighbor configurations: project onto the
    // resolved principal axis of `M` so quadratic curvature across antiparallel edges cannot blow up.
    let diff = m_zz - m_mm;
    let disc = (diff * diff + 4.0 * m_zm * m_zm).sqrt();
    let lambda_max = 0.5 * (weight_sum + disc);
    if lambda_max > 0.0 {
        let (vx, vy) = if m_zz >= m_mm {
            let ux = 0.5 * (diff + disc);
            let uy = m_zm;
            let n = ux.hypot(uy);
            if n > 0.0 {
                (ux / n, uy / n)
            } else {
                (1.0, 0.0)
            }
        } else {
            let ux = m_zm;
            let uy = 0.5 * (-diff + disc);
            let n = ux.hypot(uy);
            if n > 0.0 {
                (ux / n, uy / n)
            } else {
                (0.0, 1.0)
            }
        };
        let proj = (dh_zonal * vx + dh_meridional * vy) / lambda_max;
        return (proj * vx, proj * vy);
    }

    (0.0, 0.0)
}

/// Computes the local surface gradient magnitude `|∇h| = sqrt((∂h/∂x)² + (∂h/∂y)²)` (rise over run)
/// at every face in `region` using the edge-length-weighted 2×2 least-squares directional-derivative
/// solver in [`compute_one_face_gradient`].
pub fn compute_slope(region: &LocalSurfaceView<'_>) -> ArrayResult {
    let n_face = region.n_face;
    let slope_vec: Vec<_> = (0..n_face)
        .into_par_iter()
        .with_min_len(512)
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
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    let critical = Array1::<f64>::from_elem(region.n_face, critical_slope);
    slope_collapse_field_with_transfers(critical.view(), region)
}

/// Collapse slopes steeper than `critical_slope` over `region`, optionally transporting subsurface
/// materials across active mesh edges in exact conservation with the collapsed volume.
pub fn slope_collapse_step(
    critical_slope: f64,
    region: &LocalSurfaceView<'_>,
    composition: Option<&mut crate::subsurface::CompositionStack>,
) -> ArrayResult {
    if let Some(comp) = composition {
        let (delta, transfers) = slope_collapse_with_transfers(critical_slope, region)?;
        if comp.n_materials() > 0 && !transfers.is_empty() {
            let indices = region
                .face_indices
                .map(extract_usize_face_indices)
                .transpose()?;
            comp.apply_lateral_transport_subset(indices.as_deref(), region.face_area, &transfers);
        }
        Ok(delta)
    } else {
        slope_collapse(critical_slope, region)
    }
}

pub(crate) fn slope_collapse_with_topology_cancellable(
    critical_slope: f64,
    region: &LocalSurfaceView<'_>,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    let critical = Array1::<f64>::from_elem(region.n_face, critical_slope);
    slope_collapse_field_inner(critical.view(), region, topology, record_transfers, cancel)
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
) -> Result<Array1<f64>> {
    use std::cmp::Ordering;
    use std::collections::BinaryHeap;

    if heights.len() != region.n_face || max_slope.len() != region.n_face {
        return Err(CratermakerError::DimensionMismatch(
            "heights and max_slope must have one value per face".into(),
        ));
    }
    // A slope that is not positive would make the cones rise instead of fall, and the propagation would not end
    if max_slope.iter().any(|&m| !(m > 0.0 && m.is_finite())) {
        return Err(CratermakerError::InvalidInput(
            "max_slope must be positive and finite".into(),
        ));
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
    let mut heap: BinaryHeap<Item> = (0..region.n_face)
        .filter(|&f| h[f] > lowest)
        .map(|f| Item(h[f], f))
        .collect();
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
pub fn slope_collapse_field(
    critical_slope: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> ArrayResult {
    let (delta, _) = slope_collapse_field_inner(critical_slope, region, &mut None, false, None)?;
    Ok(delta)
}

/// Same as [`slope_collapse_field`], additionally returning the exact net directed volume transfers
/// across every active mesh edge.
pub fn slope_collapse_field_with_transfers(
    critical_slope: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    slope_collapse_field_inner(critical_slope, region, &mut None, true, None)
}

fn slope_collapse_field_inner(
    critical_slope: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    check_cancelled(cancel)?;
    const LOOP_LIMIT: usize = 1000;
    let n_face = region.n_face;
    if critical_slope.len() != n_face {
        return Err(CratermakerError::DimensionMismatch(
            "critical_slope must have one value per face".into(),
        ));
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

    let topology = topology.get_or_insert_with(|| DiffusionTopology::new(region));
    let mut scratch = ActiveDiffusionScratch::new(n_face, topology.edge_faces.len());
    let mut net_edge_vol = if record_transfers {
        vec![0.0f64; topology.edge_faces.len()]
    } else {
        Vec::new()
    };
    let mut kappa = vec![0.0f64; n_face];
    let mut face_mark = vec![false; n_face];
    let mut candidates: Vec<usize> = Vec::new();
    let mut touched_buf: Vec<(usize, f64)> = Vec::new();
    let mut new_slopes: Vec<f64> = Vec::new();

    for _ in 0..LOOP_LIMIT {
        check_cancelled(cancel)?;
        if steep.is_empty() {
            break;
        }
        for &f in &steep {
            let ratio = (slope_sq[f] / critical_slope_sq[f]).min(25.0);
            kappa[f] = diffmax * (1.0 + ratio) * 10.0;
        }
        diffuse_active_edges_cancellable(
            &steep,
            &kappa,
            elevation.view(),
            region,
            topology,
            &mut scratch,
            if record_transfers {
                Some(&mut net_edge_vol)
            } else {
                None
            },
            &mut touched_buf,
            cancel,
        )?;
        for &(f, step) in &touched_buf {
            total_delta[f] += step;
            elevation[f] = base[f] + total_delta[f];
        }
        for &f in &steep {
            kappa[f] = 0.0;
        }

        // The faces whose slope may have changed: those that changed, and their neighbors
        candidates.clear();
        for &(f, _) in &touched_buf {
            if !face_mark[f] {
                face_mark[f] = true;
                candidates.push(f);
            }
        }
        for &(f, _) in &touched_buf {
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
        candidates
            .par_iter()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .map(|&f| compute_face_slope_squared(f, elevation.view(), region))
            .collect_into_vec(&mut new_slopes);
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::compute_edge_distances;
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;

    #[test]
    fn slope_and_slope_collapse_conserve_volume() {
        let body_r = 10.0e3;
        let ico = build_icosphere_voronoi(2, INT_FILL_VALUE);
        let fnc =
            ndarray::Array2::from_shape_vec((ico.n_face, 6), ico.face_node_connectivity).unwrap();
        let grid = SurfaceGrid::from_topology(
            Array1::from_vec(ico.node_lon),
            Array1::from_vec(ico.node_lat),
            fnc,
        )
        .unwrap();
        let face_area = grid.face_area.mapv(|a| a * body_r * body_r);
        let edge_length = compute_edge_distances(
            grid.edge_node_connectivity.view(),
            grid.node_lon.mapv(f64::to_radians).view(),
            grid.node_lat.mapv(f64::to_radians).view(),
            body_r,
        )
        .unwrap();
        let edge_face_distance = compute_edge_distances(
            grid.edge_face_connectivity.view(),
            grid.face_lon.mapv(f64::to_radians).view(),
            grid.face_lat.mapv(f64::to_radians).view(),
            body_r,
        )
        .unwrap();

        // Constant elevation has zero slope everywhere
        let flat = Array1::from_elem(grid.n_face, 50.0);
        let flat_region = LocalSurfaceView {
            n_face: grid.n_face,
            face_area: face_area.view(),
            face_elevation: flat.view(),
            face_indices: None,
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            n_node: grid.n_node,
            edge_length: edge_length.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
            edge_face_distance: edge_face_distance.view(),
            face_bearing: None,
            location: None,
        };
        let slopes_flat = compute_slope(&flat_region).unwrap();
        assert!(slopes_flat.iter().all(|&s| s.abs() < 1e-12));

        // Steep meridional hill collapses below critical_slope while conserving total volume
        let hill = grid.face_lat.mapv(|lat| 20_000.0 * lat.to_radians().sin());
        let hill_region = LocalSurfaceView {
            face_elevation: hill.view(),
            ..flat_region
        };
        let pre_max = compute_slope(&hill_region)
            .unwrap()
            .iter()
            .copied()
            .fold(0.0_f64, f64::max);
        let crit = 0.7; // ~35 deg
        assert!(pre_max > 1.5);
        let (delta, transfers) = slope_collapse_with_transfers(crit, &hill_region).unwrap();
        assert!(!transfers.is_empty());
        let net_vol: f64 = (&delta * &face_area).sum();
        assert!(net_vol.abs() < 1e-6 * face_area.sum());

        let collapsed = &hill + &delta;
        let post_region = LocalSurfaceView {
            face_elevation: collapsed.view(),
            ..flat_region
        };
        let post_max = compute_slope(&post_region)
            .unwrap()
            .iter()
            .copied()
            .fold(0.0_f64, f64::max);
        assert!(post_max <= crit * 1.001);
    }
}
