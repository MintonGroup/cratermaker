//! Explicit finite-volume topographic diffusion and active-edge solver.

use super::geodesy::{compute_one_bearing, extract_edge_faces};
use super::transport_length::transport_length_diffusion;
use super::{EdgeTransfer, LocalSurfaceView, extract_usize_face_indices};
use crate::{ArrayResult, Result, check_cancelled};
use ndarray::prelude::*;
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::sync::OnceLock;
use std::sync::atomic::AtomicBool;

/// The default critical slope angle of transport-length diffusion, in degrees: the `Sc = tan(38.66°)` that Xie (2026) adopted
/// for the nonlinear degradation of lunar craters, from the granular-slope experiments of Omura et al. (2021).
pub const DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE: f64 = 38.66;

/// The topographic diffusion model.
#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case", tag = "model")]
pub enum DiffusionModel {
    /// Linear diffusion: the flux is proportional to the slope (Culling 1960).
    Linear,
    /// Transport-length hillslope diffusion (Davy and Lague 2009; Carretier et al. 2016), which approaches the nonlinear flux
    /// law of Roering et al. (1999) with the critical slope `tan(critical_slope_angle)` (`critical_slope_angle` in degrees).
    /// See [`super::transport_length`].
    TransportLength { critical_slope_angle: f64 },
}

impl Default for DiffusionModel {
    fn default() -> Self {
        Self::TransportLength {
            critical_slope_angle: DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE,
        }
    }
}

impl DiffusionModel {
    /// The name of the model: `"transport_length"` or `"linear"`.
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Linear => "linear",
            Self::TransportLength { .. } => "transport_length",
        }
    }

    /// Builds the model named `name` (`"transport_length"` or `"linear"`), with the critical slope angle (degrees) of the
    /// transport-length model, or its default if `None`.
    pub fn from_name(name: &str, critical_slope_angle: Option<f64>) -> crate::Result<Self> {
        match name {
            "linear" => Ok(Self::Linear),
            "transport_length" => {
                let angle = critical_slope_angle.unwrap_or(DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE);
                if !(angle > 0.0 && angle < 90.0) {
                    return Err(crate::CratermakerError::InvalidInput(format!(
                        "the diffusion critical slope angle must be between 0 and 90 degrees, got {angle}"
                    )));
                }
                Ok(Self::TransportLength {
                    critical_slope_angle: angle,
                })
            }
            _ => Err(crate::CratermakerError::InvalidInput(format!(
                "unknown diffusion model '{name}': expected 'transport_length' or 'linear'"
            ))),
        }
    }

    /// The critical slope angle (degrees) of the transport-length model, or `None` for linear diffusion.
    pub fn critical_slope_angle(&self) -> Option<f64> {
        match self {
            Self::Linear => None,
            Self::TransportLength {
                critical_slope_angle,
            } => Some(*critical_slope_angle),
        }
    }
}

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
    model: DiffusionModel,
) -> ArrayResult {
    let (delta, _) =
        apply_diffusion_with_topology(face_kappa, face_variable, region, model, &mut None, false)?;
    Ok(delta)
}

/// Same as [`apply_diffusion`], additionally returning the exact net directed volume transfers
/// across every active mesh edge so lateral material transport conserves volume identically.
pub fn apply_diffusion_with_transfers(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    apply_diffusion_with_topology(face_kappa, face_variable, region, model, &mut None, true)
}

/// Apply one explicit diffusion step over `region`, optionally transporting subsurface materials
/// across active mesh edges in exact conservation with the diffused volume.
pub fn apply_diffusion_step(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    composition: Option<&mut crate::subsurface::CompositionStack>,
) -> ArrayResult {
    apply_diffusion_step_cancellable(face_kappa, face_variable, region, model, composition, None)
}

/// Cancellable variant of [`apply_diffusion_step`].
pub fn apply_diffusion_step_cancellable(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    composition: Option<&mut crate::subsurface::CompositionStack>,
    cancel: Option<&AtomicBool>,
) -> ArrayResult {
    let mut topology = None;
    if let Some(comp) = composition {
        let (delta, transfers) = apply_diffusion_with_topology_cancellable(
            face_kappa,
            face_variable,
            region,
            model,
            &mut topology,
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
            model,
            &mut topology,
            false,
            cancel,
        )?;
        Ok(delta)
    }
}

/// Apply one explicit diffusion step reusing a prebuilt [`DiffusionTopology`].
pub fn apply_diffusion_step_with_topology(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    topology: &DiffusionTopology,
    composition: Option<&mut crate::subsurface::CompositionStack>,
) -> ArrayResult {
    apply_diffusion_step_with_topology_cancellable(
        face_kappa,
        face_variable,
        region,
        model,
        topology,
        composition,
        None,
    )
}

/// Compute one explicit diffusion step `(delta, transfers)` reusing a prebuilt [`DiffusionTopology`]
/// without mutating `composition`.
pub fn compute_diffusion_step_with_topology_cancellable(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    topology: &DiffusionTopology,
    track_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> crate::Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    apply_diffusion_core(
        face_kappa,
        face_variable,
        region,
        model,
        || topology,
        track_transfers,
        cancel,
    )
}

/// Cancellable variant of [`apply_diffusion_step_with_topology`].
pub fn apply_diffusion_step_with_topology_cancellable(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    topology: &DiffusionTopology,
    composition: Option<&mut crate::subsurface::CompositionStack>,
    cancel: Option<&AtomicBool>,
) -> ArrayResult {
    if let Some(comp) = composition {
        let (delta, transfers) = compute_diffusion_step_with_topology_cancellable(
            face_kappa,
            face_variable,
            region,
            model,
            topology,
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
        let (delta, _) = compute_diffusion_step_with_topology_cancellable(
            face_kappa,
            face_variable,
            region,
            model,
            topology,
            false,
            cancel,
        )?;
        Ok(delta)
    }
}

/// Minimum number of items per rayon task in the diffusion loops. Small regions are processed on fewer threads, which avoids
/// fork/join overhead dominating the run time. This only affects scheduling, not results.
pub(super) const DIFFUSION_MIN_PAR_LEN: usize = 2048;

/// Precomputed directional-gradient half-edge stencil entry `(neighbor_face, w_zonal, w_meridional)`.
///
/// The weighted 2×2 least-squares directional-derivative solve at face `f` is a static linear
/// operator of `(h[neighbor] - h[f])` across the interior edges incident on `f`.
#[derive(Clone, Copy, Debug)]
pub(super) struct GradHalfEdge {
    pub(super) neighbor: usize,
    pub(super) w_zonal: f64,
    pub(super) w_meridional: f64,
}

/// Edge-to-face and face-to-edge incidence of a region, used by the diffusion and slope-collapse solvers.
///
/// The face-to-edge lists are stored in CSR form, and each face's list is in increasing edge order (and, for the same edge,
/// the first face of the edge before the second). This is the same order in which the original edge-wise scatter added flux
/// contributions to each face, so gathering per face reproduces its floating-point summation order exactly.
pub struct DiffusionTopology {
    /// The two faces of each edge: [first, second]
    pub(super) edge_faces: Vec<[usize; 2]>,
    /// incidence[offsets[f]..offsets[f + 1]] are the incidences of face f
    pub(super) offsets: Vec<usize>,
    /// (edge index, true if the face is the second face of the edge)
    pub(super) incidence: Vec<(usize, bool)>,
    /// Lazily precomputed linear least-squares gradient weights `(w_zonal, w_meridional)` per half-edge.
    grad_stencils: OnceLock<Vec<GradHalfEdge>>,
    /// Lazily cached maximum stable explicit step (`dt_max`) for unit diffusivity `kappa = 1`.
    unit_dt_max: OnceLock<f64>,
}

fn fill_face_grad_stencil(
    f: usize,
    inc_slice: &[(usize, bool)],
    out_slice: &mut [GradHalfEdge],
    edge_faces: &[[usize; 2]],
    region: &LocalSurfaceView<'_>,
) {
    let lon_f_rad = region.face_lon[f].to_radians();
    let lat_f_rad = region.face_lat[f].to_radians();
    let mut weight_sum = 0.0_f64;
    let (mut m_zz, mut m_zm, mut m_mm) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut n_neighbors = 0usize;

    for (&(e, is_second), dst) in inc_slice.iter().zip(out_slice.iter_mut()) {
        let other = edge_faces[e][usize::from(!is_second)];
        let distance = region.edge_face_distance[e];
        let length = region.edge_length[e];
        if !(distance > 0.0 && distance.is_finite() && length > 0.0 && length.is_finite()) {
            *dst = GradHalfEdge {
                neighbor: other,
                w_zonal: 0.0,
                w_meridional: 0.0,
            };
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
        m_zz += length * dir_zonal * dir_zonal;
        m_zm += length * dir_zonal * dir_meridional;
        m_mm += length * dir_meridional * dir_meridional;
        weight_sum += length;
        let l_over_d = length / distance;
        *dst = GradHalfEdge {
            neighbor: other,
            w_zonal: l_over_d * dir_zonal,
            w_meridional: l_over_d * dir_meridional,
        };
    }

    if n_neighbors == 0 || weight_sum <= 0.0 {
        for dst in out_slice.iter_mut() {
            dst.w_zonal = 0.0;
            dst.w_meridional = 0.0;
        }
        return;
    }

    let det = m_zz * m_mm - m_zm * m_zm;
    if n_neighbors >= 2 && det > 1e-3 * weight_sum * weight_sum {
        for dst in out_slice.iter_mut() {
            let (ak, bk) = (dst.w_zonal, dst.w_meridional);
            dst.w_zonal = (m_mm * ak - m_zm * bk) / det;
            dst.w_meridional = (m_zz * bk - m_zm * ak) / det;
        }
        return;
    }

    // Rank-1 fallback for boundary or nearly collinear neighbor configurations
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
        for dst in out_slice.iter_mut() {
            let proj = (dst.w_zonal * vx + dst.w_meridional * vy) / lambda_max;
            dst.w_zonal = proj * vx;
            dst.w_meridional = proj * vy;
        }
    } else {
        for dst in out_slice.iter_mut() {
            dst.w_zonal = 0.0;
            dst.w_meridional = 0.0;
        }
    }
}

impl DiffusionTopology {
    /// The edges of face `f` as `(edge index, true if the face is the second face of the edge)`, in increasing edge order.
    #[inline]
    pub(super) fn incidence_of(&self, f: usize) -> &[(usize, bool)] {
        &self.incidence[self.offsets[f]..self.offsets[f + 1]]
    }

    /// Return (building once if needed) the precomputed linear gradient stencils parallel to `incidence`.
    pub(super) fn grad_stencils(&self, region: &LocalSurfaceView<'_>) -> &[GradHalfEdge] {
        self.grad_stencils.get_or_init(|| {
            let n_faces = self.offsets.len().saturating_sub(1);
            let total = self.incidence.len();
            if n_faces < DIFFUSION_MIN_PAR_LEN {
                let mut out = vec![
                    GradHalfEdge {
                        neighbor: 0,
                        w_zonal: 0.0,
                        w_meridional: 0.0,
                    };
                    total
                ];
                for f in 0..n_faces {
                    let s = self.offsets[f];
                    let e = self.offsets[f + 1];
                    fill_face_grad_stencil(
                        f,
                        &self.incidence[s..e],
                        &mut out[s..e],
                        &self.edge_faces,
                        region,
                    );
                }
                out
            } else {
                const CHUNK_FACES: usize = 1024;
                let n_chunks = n_faces.div_ceil(CHUNK_FACES);
                let chunks: Vec<Vec<GradHalfEdge>> = (0..n_chunks)
                    .into_par_iter()
                    .map(|ci| {
                        let f_start = ci * CHUNK_FACES;
                        let f_end = (f_start + CHUNK_FACES).min(n_faces);
                        let off_start = self.offsets[f_start];
                        let off_end = self.offsets[f_end];
                        let mut buf = vec![
                            GradHalfEdge {
                                neighbor: 0,
                                w_zonal: 0.0,
                                w_meridional: 0.0,
                            };
                            off_end - off_start
                        ];
                        for f in f_start..f_end {
                            let s = self.offsets[f];
                            let e = self.offsets[f + 1];
                            fill_face_grad_stencil(
                                f,
                                &self.incidence[s..e],
                                &mut buf[(s - off_start)..(e - off_start)],
                                &self.edge_faces,
                                region,
                            );
                        }
                        buf
                    })
                    .collect();
                let mut out = Vec::with_capacity(total);
                for c in chunks {
                    out.extend_from_slice(&c);
                }
                out
            }
        })
    }

    /// Return (computing once if needed) the stable explicit `dt_max` for uniform `kappa = 1.0`.
    pub(super) fn unit_dt_max(&self, region: &LocalSurfaceView<'_>) -> f64 {
        *self.unit_dt_max.get_or_init(|| {
            let mut inverse_dt_sum = vec![0.0_f64; region.n_face];
            for (e, &[f1, f2]) in self.edge_faces.iter().enumerate() {
                if f1 == usize::MAX {
                    continue;
                }
                let distance = region.edge_face_distance[e];
                let length = region.edge_length[e];
                if distance > 0.0 {
                    let two_l_over_d = 2.0 * length / distance;
                    inverse_dt_sum[f1] += two_l_over_d / region.face_area[f1];
                    inverse_dt_sum[f2] += two_l_over_d / region.face_area[f2];
                }
            }
            inverse_dt_sum
                .into_iter()
                .filter(|&x| x > 0.0)
                .map(|x| 1.0 / x)
                .fold(f64::INFINITY, f64::min)
        })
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
            let d = region.edge_face_distance[e];
            if !(d > 0.0 && d.is_finite()) {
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
            grad_stencils: OnceLock::new(),
            unit_dt_max: OnceLock::new(),
        }
    }
}

/// True if some edge with a positive diffusivity has a nonzero difference in `face_variable` across it.
fn has_active_gradient(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    edge_faces: &[[usize; 2]],
) -> bool {
    edge_faces.iter().any(|&[f1, f2]| {
        f1 != usize::MAX
            && (face_kappa[f1] + face_kappa[f2]) > 0.0
            && face_variable[f1] != face_variable[f2]
    })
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
/// active edges. With linear diffusion, dispatches to [`diffuse_active_edges`] when diffusivity is localized (`<= 50%` of faces
/// active, such as proximal ejecta burial softening inside a wide distal ray region), preserving exact summation order and mass
/// conservation. Transport-length diffusion always runs over the whole region, since material passing through faces can travel
/// beyond the faces with a positive diffusivity.
pub(crate) fn apply_diffusion_with_topology(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    apply_diffusion_with_topology_cancellable(
        face_kappa,
        face_variable,
        region,
        model,
        topology,
        record_transfers,
        None,
    )
}

pub(crate) fn apply_diffusion_with_topology_cancellable(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    topology: &mut Option<DiffusionTopology>,
    record_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)> {
    apply_diffusion_core(
        face_kappa,
        face_variable,
        region,
        model,
        || topology.get_or_insert_with(|| DiffusionTopology::new(region)),
        record_transfers,
        cancel,
    )
}

fn apply_diffusion_core<'t, F>(
    face_kappa: ArrayView1<'_, f64>,
    face_variable: ArrayView1<'_, f64>,
    region: &LocalSurfaceView<'_>,
    model: DiffusionModel,
    get_topology: F,
    record_transfers: bool,
    cancel: Option<&AtomicBool>,
) -> Result<(Array1<f64>, Vec<EdgeTransfer>)>
where
    F: FnOnce() -> &'t DiffusionTopology,
{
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

    let topology = get_topology();
    let edge_faces = &topology.edge_faces;

    if let DiffusionModel::TransportLength {
        critical_slope_angle,
    } = model
    {
        if !has_active_gradient(face_kappa, face_variable, edge_faces) {
            return Ok((face_delta, Vec::new()));
        }
        let dt_max = compute_dt_max_from_topology(face_kappa, region, topology);
        if !dt_max.is_finite() || dt_max <= 0.0 {
            return Ok((face_delta, Vec::new()));
        }
        let (delta, net_edge_vol) = transport_length_diffusion(
            face_kappa,
            face_variable,
            region,
            topology,
            critical_slope_angle.to_radians().tan(),
            dt_max,
            record_transfers,
            cancel,
        )?;
        let transfers = if record_transfers {
            edge_volumes_to_transfers(edge_faces, &net_edge_vol)
        } else {
            Vec::new()
        };
        return Ok((delta, transfers));
    }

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
    if !has_active_gradient(face_kappa, face_variable, edge_faces) {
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
        let (flat_delta, flat_transfers) = apply_diffusion_with_transfers(
            huge_kappa.view(),
            flat.view(),
            &region,
            DiffusionModel::Linear,
        )
        .unwrap();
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
        let (sparse_delta, sparse_tr) = apply_diffusion_with_transfers(
            sparse_kappa.view(),
            hill.view(),
            &region,
            DiffusionModel::Linear,
        )
        .unwrap();
        let (dense_delta, _) = apply_diffusion_with_transfers(
            dense_kappa.view(),
            hill.view(),
            &region,
            DiffusionModel::Linear,
        )
        .unwrap();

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
