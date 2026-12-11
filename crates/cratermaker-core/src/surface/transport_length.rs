//! Transport-length hillslope diffusion on an unstructured mesh.
//!
//! This is the transport-length (or "erosion–deposition") formulation of hillslope transport of Davy and Lague (2009) and
//! Carretier et al. (2016), as in Landlab's `TransportLengthHillslopeDiffuser`, adapted to a finite-volume Voronoi mesh. The
//! elevation of a face changes as `dz/dt = -ε + D`, where `ε` is the rate at which material is detached from the face and `D`
//! the rate at which incoming material is deposited on it. Of the sediment entering a face, a fraction `1 - (S/Sc)^2` is
//! deposited and the rest, `(S/Sc)^2`, passes through to the faces below it, where `S` is the slope of the face and `Sc` the
//! critical slope (the cell-size form of the transport length `L = dx / (1 - (S/Sc)^2)` of Carretier et al. 2016, Eq. 6).
//!
//! On each mesh edge, material is detached from the higher face at the rate of linear diffusion,
//! `Φ = K (h_high - h_low) / d * l`, where `K` is the mean diffusivity of the two faces, `d` the distance between them and `l`
//! the edge length. Material passing through a face is routed to all of its lower neighbors in proportion to `(Δh / d) * l`
//! (the multiple-flow routing of Carretier et al. 2016). Within a step, each face is processed after all of the higher neighbors
//! that pass material to it, so the sediment entering a face includes everything passed down to it in that step.
//!
//! With this choice, when `Sc → ∞` (nothing passes through) the model is linear diffusion, and on a uniform slope the
//! steady-state flux across each edge is `K S / (1 - (S/Sc)^2)`, the nonlinear flux law of Roering et al. (1999), independently
//! of the mesh resolution. Unlike an explicit solution of the nonlinear law, the time step does not have to shrink as slopes
//! approach `Sc`: it is the stable explicit step of linear diffusion. Material passing through a face with no lower neighbor
//! (a pit, or a face whose only lower neighbors are outside the region) is deposited there.

//!
//! Each call works on a copy of the region renumbered along a Morton (Z-order) curve, with the neighbors, edge geometry and
//! gradient weights of each face stored contiguously, so that the faces near each other on the surface are near each other
//! in memory. In the downslope pass, the faces that receive nothing passed through are processed in parallel, and each thread
//! then follows the flow down, taking on a face once it has processed the last of the higher neighbors passing material to it.
//! Each face gathers what its higher neighbors pass to it, so the result does not depend on the order in which threads run.
use super::LocalSurfaceView;
use super::diffusion::{DIFFUSION_MIN_PAR_LEN, DiffusionTopology};
use crate::{CratermakerError, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, Ordering};

/// One edge of a face, seen from the face, in the renumbered region.
#[derive(Clone, Copy)]
struct Slot {
    /// The neighbor across the edge
    neighbor: u32,
    /// Edge length over the distance between the face centers, `l / d`
    conductance: f64,
    /// Least-squares weights of `h[neighbor] - h[face]` in the zonal and meridional components of the gradient
    w_zonal: f64,
    w_meridional: f64,
}

/// Per-face sums over the face's edges for one step.
#[derive(Clone, Copy, Default)]
struct FaceBudget {
    /// Rate of material detached from the face across its edges [m^3 per unit pseudo-time]
    detached: f64,
    /// Rate of material detached from higher neighbors that arrives at the face
    arriving: f64,
    /// Sum over the face's lower neighbors of `Δh * l / d`, the routing weight of material passing through it
    routing_weight: f64,
    /// Fraction of the incoming material that passes through, `min((S/Sc)^2, 1)`, or 0 if the face has no lower neighbor
    pass_fraction: f64,
}

/// Interleaves the low 21 bits of `x`, `y` and `z` into a 63-bit Morton code.
fn morton3(x: u64, y: u64, z: u64) -> u64 {
    fn spread(mut v: u64) -> u64 {
        v &= 0x1f_ffff;
        v = (v | (v << 32)) & 0x1f_0000_0000_ffff;
        v = (v | (v << 16)) & 0x1f_0000_ff00_00ff;
        v = (v | (v << 8)) & 0x100f_00f0_0f00_f00f;
        v = (v | (v << 4)) & 0x10c3_0c30_c30c_30c3;
        v = (v | (v << 2)) & 0x1249_2492_4924_9249;
        v
    }
    spread(x) | (spread(y) << 1) | (spread(z) << 2)
}

/// The faces of `region` along a Morton curve of their unit position vectors: `order[new] = old`.
fn morton_order(region: &LocalSurfaceView<'_>) -> Vec<usize> {
    let scale = f64::from((1u32 << 21) - 1);
    let quantize = |c: f64| (((c + 1.0) * 0.5).clamp(0.0, 1.0) * scale) as u64;
    let mut keyed: Vec<(u64, usize)> = (0..region.n_face)
        .into_par_iter()
        .with_min_len(DIFFUSION_MIN_PAR_LEN)
        .map(|f| {
            let (sin_lat, cos_lat) = region.face_lat[f].to_radians().sin_cos();
            let (sin_lon, cos_lon) = region.face_lon[f].to_radians().sin_cos();
            let key = morton3(
                quantize(cos_lat * cos_lon),
                quantize(cos_lat * sin_lon),
                quantize(sin_lat),
            );
            (key, f)
        })
        .collect();
    keyed.par_sort_unstable();
    keyed.into_iter().map(|(_, f)| f).collect()
}

/// Runs transport-length diffusion over one unit of pseudo-time, in `ceil(1 / dt_max)` explicit substeps, and returns the change
/// in `face_variable` and, if `record_transfers`, the net volume moved across each edge (positive from the second face of the
/// edge to the first).
///
/// `face_kappa` is the degradation state (diffusivity times time, m^2) of each face, `critical_slope` the critical slope `Sc`
/// (rise over run), and `dt_max` the stable explicit step of linear diffusion with the same diffusivity.
#[allow(clippy::too_many_arguments)]
pub(super) fn transport_length_diffusion(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    topology: &DiffusionTopology,
    critical_slope: f64,
    dt_max: f64,
    record_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Array1<f64>, Vec<f64>)> {
    let n_face = region.n_face;
    let inv_sc_sq = 1.0 / (critical_slope * critical_slope);
    let nloops = (1.0 / dt_max).ceil() as usize;
    let dt = 1.0 / nloops as f64;

    // The region renumbered along a Morton curve
    let order = morton_order(region);
    let mut rank = vec![0u32; n_face];
    for (new, &old) in order.iter().enumerate() {
        rank[old] = new as u32;
    }
    let stencils = topology.grad_stencils(region);
    let mut offsets = Vec::with_capacity(n_face + 1);
    offsets.push(0usize);
    for &old in &order {
        offsets.push(offsets.last().copied().unwrap_or(0) + topology.incidence_of(old).len());
    }
    let n_slot = offsets[n_face];
    let mut slots = Vec::with_capacity(n_slot);
    for &old in &order {
        let edges = topology.offsets[old]..topology.offsets[old + 1];
        for (&(e, _), stencil) in topology.incidence[edges.clone()]
            .iter()
            .zip(&stencils[edges])
        {
            slots.push(Slot {
                neighbor: rank[stencil.neighbor],
                conductance: region.edge_length[e] / region.edge_face_distance[e],
                w_zonal: stencil.w_zonal,
                w_meridional: stencil.w_meridional,
            });
        }
    }
    let mut slot_face = vec![0u32; n_slot];
    for f in 0..n_face {
        slot_face[offsets[f]..offsets[f + 1]].fill(f as u32);
    }
    let area: Vec<f64> = order.iter().map(|&f| region.face_area[f]).collect();
    let kappa: Vec<f64> = order.iter().map(|&f| face_kappa[f]).collect();
    let initial: Vec<f64> = order.iter().map(|&f| face_variable[f]).collect();

    // Per slot: the slot of the same edge seen from the neighbor
    let reverse = (0..n_slot)
        .into_par_iter()
        .with_min_len(DIFFUSION_MIN_PAR_LEN)
        .map(|k| {
            let (face, nb) = (slot_face[k], slots[k].neighbor as usize);
            slots[offsets[nb]..offsets[nb + 1]]
                .iter()
                .position(|slot| slot.neighbor == face)
                .map(|j| (offsets[nb] + j) as u32)
                .ok_or_else(|| {
                    CratermakerError::DataCorruption(format!(
                        "face {} is a neighbor of face {} but not the reverse",
                        order[nb], order[face as usize]
                    ))
                })
        })
        .collect::<Result<Vec<u32>>>()?;

    let mut delta = vec![0.0f64; n_face];
    let mut elevation = vec![0.0f64; n_face];
    let mut budget = vec![FaceBudget::default(); n_face];
    // Per slot: `Δh * l / d` toward the neighbor if it is lower, or 0
    let mut route = vec![0.0f64; n_slot];
    // Per face: the number of higher neighbors that pass material to it, not yet processed in this step
    let waiting: Vec<AtomicU32> = (0..n_face).map(|_| AtomicU32::new(0)).collect();
    // Per face: the rate of material passing through it (the bits of an `f64`), set when the face is processed
    let passed_out: Vec<AtomicU64> = (0..n_face).map(|_| AtomicU64::new(0)).collect();
    // The faces that material passes through with no higher neighbor passing material to them
    let mut sources: Vec<u32> = Vec::new();
    // Per slot: the volume that has left the face across the edge, detached and passed through
    let mut slot_out = if record_transfers {
        vec![0.0f64; n_slot]
    } else {
        Vec::new()
    };

    for _ in 0..nloops {
        check_cancelled(cancel)?;

        elevation
            .par_iter_mut()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .enumerate()
            .for_each(|(f, h)| *h = initial[f] + delta[f]);

        // The routing weight toward each lower neighbor
        route
            .par_iter_mut()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .enumerate()
            .for_each(|(k, r)| {
                let drop = elevation[slot_face[k] as usize] - elevation[slots[k].neighbor as usize];
                *r = if drop > 0.0 {
                    drop * slots[k].conductance
                } else {
                    0.0
                };
            });

        // Each face's detachment, arrivals, routing weight and pass-through fraction. Every edge is evaluated from both of its
        // faces, with flows that are exact negatives of each other, so that what leaves one face arrives at the other.
        budget
            .par_iter_mut()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .enumerate()
            .for_each(|(f, b)| {
                let h = elevation[f];
                let k = kappa[f];
                let (mut grad_zonal, mut grad_meridional) = (0.0f64, 0.0f64);
                let mut acc = FaceBudget::default();
                for (slot, &r) in slots[offsets[f]..offsets[f + 1]]
                    .iter()
                    .zip(&route[offsets[f]..offsets[f + 1]])
                {
                    let nb = slot.neighbor as usize;
                    let rise = elevation[nb] - h;
                    let inflow = 0.5 * (k + kappa[nb]) * rise * slot.conductance;
                    if inflow > 0.0 {
                        acc.arriving += inflow;
                    } else {
                        acc.detached -= inflow;
                    }
                    acc.routing_weight += r;
                    grad_zonal = rise.mul_add(slot.w_zonal, grad_zonal);
                    grad_meridional = rise.mul_add(slot.w_meridional, grad_meridional);
                }
                if acc.routing_weight > 0.0 {
                    let slope_sq = grad_zonal * grad_zonal + grad_meridional * grad_meridional;
                    acc.pass_fraction = (slope_sq * inv_sc_sq).min(1.0);
                }
                *b = acc;
            });

        // The number of higher neighbors that pass material to each face, and the faces that wait for none
        sources.clear();
        sources.par_extend(
            (0..n_face)
                .into_par_iter()
                .with_min_len(DIFFUSION_MIN_PAR_LEN)
                .filter_map(|f| {
                    passed_out[f].store(0, Ordering::Relaxed);
                    if budget[f].pass_fraction <= 0.0 {
                        waiting[f].store(0, Ordering::Relaxed);
                        return None;
                    }
                    // A neighbor passes material here if it passes material through and its route here is positive
                    let count = (offsets[f]..offsets[f + 1])
                        .filter(|&k| {
                            route[reverse[k] as usize] > 0.0
                                && budget[slots[k].neighbor as usize].pass_fraction > 0.0
                        })
                        .count() as u32;
                    waiting[f].store(count, Ordering::Relaxed);
                    (count == 0).then_some(f as u32)
                }),
        );

        let budget = &budget;
        let route = &route;
        // The rate at which `face` passes material to the neighbor of its slot `k`. The fraction `route / routing_weight` is
        // taken first: it is at most 1, while the material passing through divided by the routing weight overflows when the
        // drops are subnormal.
        let share = |face: usize, k: usize| {
            f64::from_bits(passed_out[face].load(Ordering::Relaxed))
                * (route[k] / budget[face].routing_weight)
        };
        // The rate at which material passing through its higher neighbors arrives at `face`
        let passed_in = |face: usize| -> f64 {
            (offsets[face]..offsets[face + 1])
                .map(|k| {
                    let k_in = reverse[k] as usize;
                    if route[k_in] > 0.0 {
                        share(slots[k].neighbor as usize, k_in)
                    } else {
                        0.0
                    }
                })
                .sum()
        };

        // Pass material down. A face is processed once all the higher neighbors that pass material to it have been, by the
        // thread that processed the last of them, which then follows the flow down from it. The writes of `passed_out` before
        // each decrement of `waiting` are visible to the thread that takes the count to zero.
        sources
            .par_iter()
            .for_each_init(Vec::new, |stack, &source| {
                stack.push(source as usize);
                while let Some(f) = stack.pop() {
                    let b = budget[f];
                    let passing = b.pass_fraction * (b.arriving + passed_in(f));
                    passed_out[f].store(passing.to_bits(), Ordering::Relaxed);
                    for k in offsets[f]..offsets[f + 1] {
                        let nb = slots[k].neighbor as usize;
                        if route[k] > 0.0
                            && budget[nb].pass_fraction > 0.0
                            && waiting[nb].fetch_sub(1, Ordering::AcqRel) == 1
                        {
                            stack.push(nb);
                        }
                    }
                }
            });

        if record_transfers {
            slot_out
                .par_iter_mut()
                .with_min_len(DIFFUSION_MIN_PAR_LEN)
                .enumerate()
                .for_each(|(k, out)| {
                    let (f, nb) = (slot_face[k] as usize, slots[k].neighbor as usize);
                    let detached = 0.5
                        * (kappa[f] + kappa[nb])
                        * (elevation[f] - elevation[nb])
                        * slots[k].conductance;
                    if detached > 0.0 {
                        *out += dt * detached;
                    }
                    if route[k] > 0.0 {
                        *out += dt * share(f, k);
                    }
                });
        }

        delta
            .par_iter_mut()
            .with_min_len(DIFFUSION_MIN_PAR_LEN)
            .enumerate()
            .for_each(|(f, d)| {
                let b = budget[f];
                let out = f64::from_bits(passed_out[f].load(Ordering::Relaxed));
                *d += dt * ((b.arriving + passed_in(f)) - (b.detached + out)) / area[f];
            });
    }

    // Back to the region's numbering, with the net volume across each edge from the outflows on its two sides
    let mut face_delta = Array1::<f64>::zeros(n_face);
    for (new, &old) in order.iter().enumerate() {
        face_delta[old] = delta[new];
    }
    let mut net_edge_vol = Vec::new();
    if record_transfers {
        net_edge_vol = vec![0.0f64; topology.edge_faces.len()];
        for (new, &old) in order.iter().enumerate() {
            for (j, k) in (topology.offsets[old]..topology.offsets[old + 1]).enumerate() {
                let (e, is_second) = topology.incidence[k];
                let out = slot_out[offsets[new] + j];
                // Positive net edge volume moves material from the second face of the edge to the first
                net_edge_vol[e] += if is_second { out } else { -out };
            }
        }
    }
    Ok((face_delta, net_edge_vol))
}

#[cfg(test)]
mod tests {
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;
    use crate::surface::{
        DiffusionModel, LocalSurfaceView, apply_diffusion_with_transfers, compute_edge_distances,
    };
    use ndarray::prelude::*;

    struct Mesh {
        grid: SurfaceGrid,
        face_area: Array1<f64>,
        edge_length: Array1<f64>,
        edge_face_distance: Array1<f64>,
    }

    impl Mesh {
        fn new(level: usize, body_r: f64) -> Self {
            let ico = build_icosphere_voronoi(level, INT_FILL_VALUE);
            let fnc = Array2::from_shape_vec((ico.n_face, 6), ico.face_node_connectivity).unwrap();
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
            Self {
                grid,
                face_area,
                edge_length,
                edge_face_distance,
            }
        }

        fn view<'a>(&'a self, elevation: &'a Array1<f64>) -> LocalSurfaceView<'a> {
            LocalSurfaceView {
                n_face: self.grid.n_face,
                face_area: self.face_area.view(),
                face_elevation: elevation.view(),
                face_indices: None,
                face_lon: self.grid.face_lon.view(),
                face_lat: self.grid.face_lat.view(),
                n_node: self.grid.n_node,
                edge_length: self.edge_length.view(),
                face_edge_connectivity: self.grid.face_edge_connectivity.view(),
                node_face_connectivity: self.grid.node_face_connectivity.view(),
                edge_face_connectivity: self.grid.edge_face_connectivity.view(),
                edge_face_distance: self.edge_face_distance.view(),
                face_bearing: None,
                location: None,
            }
        }

        /// A cone centered on (0, 0) with flank slope `slope` and radius `radius` (m), on a sphere of radius `body_r`.
        fn cone(&self, body_r: f64, radius: f64, slope: f64) -> Array1<f64> {
            let lon = self.grid.face_lon.mapv(f64::to_radians);
            let lat = self.grid.face_lat.mapv(f64::to_radians);
            Array1::from_iter(lon.iter().zip(lat.iter()).map(|(&lo, &la)| {
                let r = body_r * (la.cos() * lo.cos()).clamp(-1.0, 1.0).acos();
                slope * (radius - r).max(0.0)
            }))
        }
    }

    fn volume(delta: &Array1<f64>, area: &Array1<f64>) -> (f64, f64) {
        let net = (delta * area).sum();
        let gross = delta.iter().zip(area).map(|(d, a)| d.abs() * a).sum();
        (net, gross)
    }

    #[test]
    fn transport_length_reduces_to_linear_without_pass_through() {
        let body_r = 10.0e3;
        let mesh = Mesh::new(4, body_r);
        let cone = mesh.cone(body_r, 3000.0, 0.3);
        let view = mesh.view(&cone);
        let kappa = Array1::from_elem(mesh.grid.n_face, 2.0e4);
        let (linear, _) = apply_diffusion_with_transfers(
            kappa.view(),
            cone.view(),
            &view,
            DiffusionModel::Linear,
        )
        .unwrap();
        let (tl, _) = apply_diffusion_with_transfers(
            kappa.view(),
            cone.view(),
            &view,
            DiffusionModel::TransportLength {
                critical_slope_angle: 90.0 - 1.0e-9,
            },
        )
        .unwrap();
        let scale = linear.iter().fold(0.0_f64, |m, &d| m.max(d.abs()));
        assert!(scale > 0.0);
        for (a, b) in linear.iter().zip(tl.iter()) {
            assert!(
                (a - b).abs() <= 1e-12 * scale,
                "linear {a} vs transport length {b}"
            );
        }
    }

    #[test]
    fn transport_length_conserves_volume_and_transfers_match() {
        let body_r = 10.0e3;
        let mesh = Mesh::new(4, body_r);
        // A cone steeper than the critical slope, so that material passes through faces
        let cone = mesh.cone(body_r, 3000.0, 1.0);
        let view = mesh.view(&cone);
        let kappa = Array1::from_elem(mesh.grid.n_face, 2.0e4);
        let model = DiffusionModel::TransportLength {
            critical_slope_angle: 38.66,
        };
        let (delta, transfers) =
            apply_diffusion_with_transfers(kappa.view(), cone.view(), &view, model).unwrap();
        let (net, gross) = volume(&delta, &mesh.face_area);
        assert!(gross > 0.0);
        assert!(
            net.abs() < 1e-12 * gross,
            "net volume {net} of gross {gross}"
        );

        // The transfers account for every face's change in volume
        let mut moved = Array1::<f64>::zeros(mesh.grid.n_face);
        for t in &transfers {
            moved[t.src] -= t.volume;
            moved[t.dst] += t.volume;
        }
        for f in 0..mesh.grid.n_face {
            let dv = delta[f] * mesh.face_area[f];
            assert!(
                (moved[f] - dv).abs() <= 1e-9 * gross,
                "face {f}: {} vs {dv}",
                moved[f]
            );
        }
    }

    #[test]
    fn transport_length_is_stable_on_slopes_steeper_than_critical() {
        let body_r = 10.0e3;
        let mesh = Mesh::new(5, body_r);
        let cone = mesh.cone(body_r, 3000.0, 1.5);
        let view = mesh.view(&cone);
        let kappa = Array1::from_elem(mesh.grid.n_face, 1.0e5);
        let model = DiffusionModel::TransportLength {
            critical_slope_angle: 38.66,
        };
        let (delta, _) =
            apply_diffusion_with_transfers(kappa.view(), cone.view(), &view, model).unwrap();
        let after = &cone + &delta;
        // No new extrema: the summit only goes down, and nothing goes below the plain
        let max_before = cone.iter().copied().fold(f64::MIN, f64::max);
        let max_after = after.iter().copied().fold(f64::MIN, f64::max);
        let min_after = after.iter().copied().fold(f64::MAX, f64::min);
        assert!(max_after < max_before);
        assert!(min_after > -1e-9 * max_before, "min after {min_after}");
        assert!(after.iter().all(|h| h.is_finite()));

        // Linear diffusion with the same diffusivity moves less material than transport-length diffusion
        let (linear, _) = apply_diffusion_with_transfers(
            kappa.view(),
            cone.view(),
            &view,
            DiffusionModel::Linear,
        )
        .unwrap();
        let (_, gross_tl) = volume(&delta, &mesh.face_area);
        let (_, gross_lin) = volume(&linear, &mesh.face_area);
        assert!(
            gross_tl > gross_lin,
            "transport length {gross_tl} vs linear {gross_lin}"
        );
    }

    #[test]
    fn transport_length_is_finite_with_subnormal_relief() {
        // A face of subnormal height above its neighbors, below a face that sends it material: its routing weight is
        // subnormal, while the material it passes through is not.
        let body_r = 1737.4e3;
        let mesh = Mesh::new(4, body_r);
        let high = 0usize;
        let low = mesh
            .grid
            .edge_face_connectivity
            .rows()
            .into_iter()
            .find_map(|e| match (e[0] as usize, e[1] as usize) {
                (a, b) if a == high => Some(b),
                (a, b) if b == high => Some(a),
                _ => None,
            })
            .unwrap();
        let mut elevation = Array1::<f64>::zeros(mesh.grid.n_face);
        elevation[high] = 0.3;
        elevation[low] = 5.0e-321;
        let view = mesh.view(&elevation);
        let kappa = Array1::from_elem(mesh.grid.n_face, 340.0);
        let model = DiffusionModel::TransportLength {
            critical_slope_angle: 38.66,
        };
        let (delta, _) =
            apply_diffusion_with_transfers(kappa.view(), elevation.view(), &view, model).unwrap();
        assert!(delta.iter().all(|d| d.is_finite()));
        let (net, gross) = volume(&delta, &mesh.face_area);
        assert!(
            net.abs() < 1e-12 * gross,
            "net volume {net} of gross {gross}"
        );
    }
}
