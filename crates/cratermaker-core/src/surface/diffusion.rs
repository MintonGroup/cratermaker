//! Explicit finite-volume topographic diffusion and active-edge solver.

use super::geodesy::extract_edge_faces;
use super::{EdgeTransfer, LocalSurfaceView, extract_usize_face_indices};
use crate::{ArrayResult, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::sync::atomic::AtomicBool;

pub(super) fn edge_volumes_to_transfers(
    edge_faces: &[[usize; 2]],
    net_edge_vol: &[f64],
) -> Vec<EdgeTransfer> {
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
    let (delta, _) =
        apply_diffusion_with_topology(face_kappa, face_variable, region, &mut None, false)?;
    Ok(delta)
}

/// Same as [`apply_diffusion`], additionally returning the exact net directed volume transfers
/// across every active mesh edge so lateral material transport conserves volume identically.
pub fn apply_diffusion_with_transfers(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    apply_diffusion_with_topology(face_kappa, face_variable, region, &mut None, true)
}

/// Apply one explicit diffusion step over `region`, optionally transporting subsurface materials
/// across active mesh edges in exact conservation with the diffused volume.
pub fn apply_diffusion_step(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    composition: Option<&mut crate::subsurface::CompositionStack>,
) -> ArrayResult {
    apply_diffusion_step_cancellable(face_kappa, face_variable, region, composition, None)
}

/// Cancellable variant of [`apply_diffusion_step`].
pub fn apply_diffusion_step_cancellable(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    composition: Option<&mut crate::subsurface::CompositionStack>,
    cancel: Option<&AtomicBool>,
) -> ArrayResult {
    if let Some(comp) = composition {
        let (delta, transfers) = apply_diffusion_with_topology_cancellable(
            face_kappa,
            face_variable,
            region,
            &mut None,
            true,
            cancel,
        )?;
        if comp.n_materials() > 0 && !transfers.is_empty() {
            let indices = region
                .face_indices
                .map(extract_usize_face_indices)
                .transpose()?;
            comp.apply_lateral_transport_subset(indices.as_deref(), region.face_area, &transfers);
        }
        Ok(delta)
    } else {
        let (delta, _) = apply_diffusion_with_topology_cancellable(
            face_kappa,
            face_variable,
            region,
            &mut None,
            false,
            cancel,
        )?;
        Ok(delta)
    }
}

/// Minimum number of items per rayon task in the diffusion loops. Small regions are processed on fewer threads, which avoids
/// fork/join overhead dominating the run time. This only affects scheduling, not results.
pub(super) const DIFFUSION_MIN_PAR_LEN: usize = 2048;

/// Edge-to-face and face-to-edge incidence of a region, used by the diffusion update.
///
/// The face-to-edge lists are stored in CSR form, and each face's list is in increasing edge order (and, for the same edge,
/// the first face of the edge before the second). This is the same order in which the original edge-wise scatter added flux
/// contributions to each face, so gathering per face reproduces its floating-point summation order exactly.
pub struct DiffusionTopology {
    /// The two faces of each edge: [first, second]
    pub(super) edge_faces: Vec<[usize; 2]>,
    /// incidence[offsets[f]..offsets[f + 1]] are the incidences of face f
    offsets: Vec<usize>,
    /// (edge index, true if the face is the second face of the edge)
    incidence: Vec<(usize, bool)>,
}

impl DiffusionTopology {
    /// The edges of face `f` as `(edge index, true if the face is the second face of the edge)`, in increasing edge order.
    pub(super) fn incidence_of(&self, f: usize) -> &[(usize, bool)] {
        &self.incidence[self.offsets[f]..self.offsets[f + 1]]
    }

    pub fn new(region: &LocalSurfaceView<'_>) -> Self {
        let n_edges = region.edge_face_connectivity.nrows();
        let n_faces = region.n_face;
        let mut edge_faces = vec![[usize::MAX; 2]; n_edges];
        let mut counts = vec![0usize; n_faces + 1];
        let mut valid_edges = 0usize;
        for (e, slot) in edge_faces.iter_mut().enumerate() {
            let Some((f1, f2)) = extract_edge_faces(region.edge_face_connectivity.row(e), n_faces)
            else {
                continue;
            };
            if region.edge_face_distance[e] <= 0.0 {
                continue;
            }
            *slot = [f1, f2];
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

/// Compute the maximum stable explicit time step directly from a prebuilt [`DiffusionTopology`].
fn compute_dt_max_from_topology(
    face_kappa: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &DiffusionTopology,
) -> f64 {
    let mut inverse_dt_sum = vec![0.0_f64; region.n_face];
    for (e, &[f1, f2]) in topology.edge_faces.iter().enumerate() {
        if f1 == usize::MAX {
            continue;
        }
        let k_avg = 0.5 * (face_kappa[f1] + face_kappa[f2]);
        if k_avg > 0.0 {
            let distance = region.edge_face_distance[e];
            let length = region.edge_length[e];
            inverse_dt_sum[f1] += 2.0 * k_avg * length / (distance * region.face_area[f1]);
            inverse_dt_sum[f2] += 2.0 * k_avg * length / (distance * region.face_area[f2]);
        }
    }
    inverse_dt_sum
        .into_iter()
        .filter(|&x| x > 0.0)
        .map(|x| 1.0 / x)
        .fold(f64::INFINITY, f64::min)
}

/// Same as `apply_diffusion`, but reuses (or lazily builds) the region's `DiffusionTopology`, so that repeated calls on the same
/// region (e.g. from `slope_collapse` or `form_crater`) do not rebuild it.
///
/// Automatically short-circuits in `O(n)` time when diffusivity is zero everywhere or `face_variable` has zero gradient across
/// active edges, and dispatches to [`diffuse_active_edges`] when diffusivity is localized (`<= 50%` of faces active, such as
/// proximal ejecta burial softening inside a wide distal ray region), preserving exact summation order and mass conservation.
pub(crate) fn apply_diffusion_with_topology(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    apply_diffusion_with_topology_cancellable(
        face_kappa,
        face_variable,
        region,
        topology,
        record_transfers,
        None,
    )
}

pub(crate) fn apply_diffusion_with_topology_cancellable(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    check_cancelled(cancel)?;
    let n_face = region.n_face;
    let mut face_delta = Array1::<f64>::zeros(n_face);
    if n_face <= 1 {
        return Ok((face_delta, Vec::new()));
    }

    // Fast O(N) check: if `face_variable` is globally constant (e.g. an uncratered flat surface) or no face has positive
    // diffusivity, every edge flux is identically zero for all substeps.
    let first_val = face_variable[0];
    let mut all_equal = first_val.is_finite();
    let mut active_count = 0usize;
    for f in 0..n_face {
        if face_kappa[f] > 0.0 {
            active_count += 1;
        }
        if all_equal && face_variable[f] != first_val {
            all_equal = false;
        }
    }
    if active_count == 0 || all_equal {
        return Ok((face_delta, Vec::new()));
    }

    let topology = topology.get_or_insert_with(|| DiffusionTopology::new(region));
    let edge_faces = &topology.edge_faces;

    // Sparse fast path: when diffusivity is localized to at most half the region's faces, restrict all CFL substeps to the
    // active edges and their incident faces (producing identical results in edge summation order).
    if active_count * 2 <= n_face {
        let active: Vec<usize> = (0..n_face).filter(|&f| face_kappa[f] > 0.0).collect();
        let has_active_gradient = active.iter().any(|&f| {
            topology.incidence_of(f).iter().any(|&(e, _)| {
                let [f1, f2] = edge_faces[e];
                f1 != usize::MAX && face_variable[f1] != face_variable[f2]
            })
        });
        if !has_active_gradient {
            return Ok((face_delta, Vec::new()));
        }

        let kappa_cow = face_kappa.as_standard_layout();
        let kappa_slice = kappa_cow.as_slice().expect("standard layout slice");
        let mut scratch = ActiveDiffusionScratch::new(n_face, edge_faces.len());
        let mut net_edge_vol = if record_transfers {
            vec![0.0f64; edge_faces.len()]
        } else {
            Vec::new()
        };
        let mut touched = Vec::new();
        diffuse_active_edges_cancellable(
            &active,
            kappa_slice,
            face_variable,
            region,
            topology,
            &mut scratch,
            if record_transfers {
                Some(&mut net_edge_vol)
            } else {
                None
            },
            &mut touched,
            cancel,
        )?;
        for (f, d) in touched {
            face_delta[f] = d;
        }
        let transfers = if record_transfers {
            edge_volumes_to_transfers(edge_faces, &net_edge_vol)
        } else {
            Vec::new()
        };
        return Ok((face_delta, transfers));
    }

    // Dense path: verify at least one active edge has a nonzero elevation difference before running substeps.
    let has_gradient = edge_faces.iter().any(|&[f1, f2]| {
        f1 != usize::MAX
            && (face_kappa[f1] + face_kappa[f2]) > 0.0
            && face_variable[f1] != face_variable[f2]
    });
    if !has_gradient {
        return Ok((face_delta, Vec::new()));
    }

    // Compute initial dt von Neumann stability condition from the prebuilt topology.
    let dt_max = compute_dt_max_from_topology(face_kappa, region, topology);
    if !dt_max.is_finite() || dt_max <= 0.0 {
        return Ok((face_delta, Vec::new()));
    }

    let nloops = (1.0 / dt_max).ceil() as usize;
    let dt = 1.0 / nloops as f64;
    let fac = dt / 2.0;

    let offsets = &topology.offsets;
    let incidence = &topology.incidence;
    let mut flux = vec![0.0f64; edge_faces.len()];
    let mut net_edge_vol = if record_transfers {
        vec![0.0f64; edge_faces.len()]
    } else {
        Vec::new()
    };

    for _ in 0..nloops {
        check_cancelled(cancel)?;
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

/// Reusable work arrays for [`diffuse_active_edges`], kept all-zero (or unset) between calls.
pub(super) struct ActiveDiffusionScratch {
    /// Per face: the change in elevation during the current step
    step: Vec<f64>,
    /// Per face: the sum of the inverse stable time steps of its active edges
    inverse_dt_sum: Vec<f64>,
    /// Per face: whether it is in the list of touched faces
    touched: Vec<bool>,
    /// Per edge: its position in the list of active edges, or `usize::MAX` if it is not active
    edge_position: Vec<usize>,
    /// Reusable active edge list
    edges: Vec<usize>,
    /// Reusable touched face list
    faces: Vec<usize>,
    /// Reusable per-active-edge flux buffer
    flux: Vec<f64>,
    /// Reusable per-touched-face dhdt buffer
    dhdt: Vec<f64>,
}

impl ActiveDiffusionScratch {
    pub(super) fn new(n_face: usize, n_edge: usize) -> Self {
        Self {
            step: vec![0.0; n_face],
            inverse_dt_sum: vec![0.0; n_face],
            touched: vec![false; n_face],
            edge_position: vec![usize::MAX; n_edge],
            edges: Vec::new(),
            faces: Vec::new(),
            flux: Vec::new(),
            dhdt: Vec::new(),
        }
    }
}

/// Applies one diffusion step (as `apply_diffusion` does) in which only the faces in `active` have a nonzero diffusivity.
///
/// Only the edges of active faces carry any flux, so the step is computed on those edges and the faces they touch, summing each
/// face's fluxes in the same order as the full diffusion step.
#[allow(clippy::too_many_arguments)]
pub(super) fn diffuse_active_edges_cancellable(
    active: &[usize],
    kappa: &[f64],
    elevation: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &DiffusionTopology,
    scratch: &mut ActiveDiffusionScratch,
    mut net_edge_vol: Option<&mut [f64]>,
    touched_out: &mut Vec<(usize, f64)>,
    cancel: Option<&AtomicBool>,
) -> Result<()> {
    // The edges of the active faces, in increasing order, and the faces on them
    scratch.edges.clear();
    for &f in active {
        for &(e, _) in topology.incidence_of(f) {
            if scratch.edge_position[e] == usize::MAX {
                scratch.edge_position[e] = 0;
                scratch.edges.push(e);
            }
        }
    }
    scratch.edges.sort_unstable();
    scratch.faces.clear();
    for (i, &e) in scratch.edges.iter().enumerate() {
        scratch.edge_position[e] = i;
        for &f in &topology.edge_faces[e] {
            if !scratch.touched[f] {
                scratch.touched[f] = true;
                scratch.faces.push(f);
            }
        }
    }

    // The largest stable time step, as `compute_dt_max` computes it (only edges with a positive diffusivity contribute)
    for &e in &scratch.edges {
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
    let dt_max = scratch
        .faces
        .iter()
        .map(|&f| scratch.inverse_dt_sum[f])
        .filter(|&x| x > 0.0)
        .map(|x| 1.0 / x)
        .fold(f64::INFINITY, f64::min);
    for &f in &scratch.faces {
        scratch.inverse_dt_sum[f] = 0.0;
    }

    let mut cancelled_err: Option<crate::CratermakerError> = None;
    if dt_max.is_finite() && dt_max > 0.0 {
        let nloops = (1.0 / dt_max).ceil() as usize;
        let fac = (1.0 / nloops as f64) / 2.0;
        let ActiveDiffusionScratch {
            step,
            edge_position,
            edges,
            faces,
            flux,
            dhdt,
            ..
        } = scratch;
        for _ in 0..nloops {
            if let Err(err) = check_cancelled(cancel) {
                cancelled_err = Some(err);
                break;
            }
            {
                let step_ref: &[f64] = step;
                edges
                    .par_iter()
                    .with_min_len(DIFFUSION_MIN_PAR_LEN)
                    .map(|&e| {
                        let [f1, f2] = topology.edge_faces[e];
                        let h1 = elevation[f1] + step_ref[f1];
                        let h2 = elevation[f2] + step_ref[f2];
                        (kappa[f1] + kappa[f2]) * (h2 - h1) / region.edge_face_distance[e]
                            * region.edge_length[e]
                    })
                    .collect_into_vec(flux);
            }
            if let Some(acc) = net_edge_vol.as_deref_mut() {
                for (&e, &fl) in edges.iter().zip(flux.iter()) {
                    acc[e] += fac * fl;
                }
            }
            {
                let edge_pos_ref: &[usize] = edge_position;
                let flux_ref: &[f64] = flux;
                faces
                    .par_iter()
                    .with_min_len(DIFFUSION_MIN_PAR_LEN)
                    .map(|&f| {
                        let area = region.face_area[f];
                        let mut acc = 0.0f64;
                        for &(e, is_second) in topology.incidence_of(f) {
                            let i = edge_pos_ref[e];
                            if i == usize::MAX {
                                continue;
                            }
                            if is_second {
                                acc += -flux_ref[i] / area;
                            } else {
                                acc += flux_ref[i] / area;
                            }
                        }
                        acc
                    })
                    .collect_into_vec(dhdt);
            }
            for (&f, &d) in faces.iter().zip(dhdt.iter()) {
                step[f] += fac * d;
            }
        }
    }

    touched_out.clear();
    if cancelled_err.is_none() {
        touched_out.extend(scratch.faces.iter().map(|&f| (f, scratch.step[f])));
    }
    for &f in &scratch.faces {
        scratch.step[f] = 0.0;
        scratch.touched[f] = false;
    }
    for &e in &scratch.edges {
        scratch.edge_position[e] = usize::MAX;
    }
    if let Some(err) = cancelled_err {
        return Err(err);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::compute_edge_distances;
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;

    #[test]
    fn sparse_and_flat_diffusion_match_dense_and_conserve_volume() {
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

        let flat = Array1::from_elem(grid.n_face, 25.0);
        let hill = grid.face_lat.mapv(|lat| 1000.0 * lat.to_radians().sin())
            + &grid.face_lon.mapv(|lon| 400.0 * lon.to_radians().cos());
        let region = LocalSurfaceView {
            n_face: grid.n_face,
            face_area: face_area.view(),
            face_elevation: hill.view(),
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

        // 1. Flat field returns exact zero delta and no transfers even under huge kappa.
        let huge_kappa = Array1::from_elem(grid.n_face, 1.0e12);
        let (flat_delta, flat_transfers) =
            apply_diffusion_with_transfers(huge_kappa.view(), flat.view(), &region).unwrap();
        assert!(flat_delta.iter().all(|&d| d == 0.0));
        assert!(flat_transfers.is_empty());

        // 2. Sparse kappa (active_count <= n_face / 2) matches dense path (subnormal pad on inactive faces)
        //    to machine precision and conserves volume over multi-substep CFL integration.
        let mut sparse_kappa = Array1::zeros(grid.n_face);
        for f in 0..(grid.n_face / 5) {
            sparse_kappa[f] = 5.0e6;
        }
        let mut dense_kappa = Array1::from_elem(grid.n_face, f64::MIN_POSITIVE);
        for f in 0..(grid.n_face / 5) {
            dense_kappa[f] = 5.0e6;
        }
        let (sparse_delta, sparse_tr) =
            apply_diffusion_with_transfers(sparse_kappa.view(), hill.view(), &region).unwrap();
        let (dense_delta, _) =
            apply_diffusion_with_transfers(dense_kappa.view(), hill.view(), &region).unwrap();

        assert!(!sparse_tr.is_empty());
        let net_vol: f64 = (&sparse_delta * &face_area).sum();
        assert!(net_vol.abs() < 1e-8 * face_area.sum());
        for f in 0..grid.n_face {
            assert!(
                (sparse_delta[f] - dense_delta[f]).abs() < 1e-12,
                "mismatch at face {f}: sparse={} vs dense={}",
                sparse_delta[f],
                dense_delta[f]
            );
        }
    }
}
