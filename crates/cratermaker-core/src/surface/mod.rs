//! Surface mesh views, diffusion, slope collapse, geodesy, region extraction, and storage.

pub mod diffusion;
pub mod geodesy;
pub mod grid;
pub mod hull;
pub mod kdtree;
pub mod lola;
pub mod meshgen;
pub mod noise;
pub mod ragged;
pub mod reference;
pub mod region;
pub mod slope;
pub mod storage;
mod transport_length;
pub mod vtksz;

pub(crate) use diffusion::apply_diffusion_with_topology_cancellable;
pub use diffusion::{
    DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE, DiffusionModel, DiffusionTopology, apply_diffusion,
    apply_diffusion_step, apply_diffusion_step_cancellable, apply_diffusion_step_with_topology,
    apply_diffusion_step_with_topology_cancellable, apply_diffusion_with_transfers,
    compute_diffusion_step_with_topology_cancellable,
};
pub use geodesy::*;
pub use noise::{
    interpolate_node_elevation, interpolate_node_elevation_from_faces, turbulence_noise,
    turbulence_noise_conserved,
};
pub use reference::{fit_reference_plane, reference_surface};
pub use region::*;
pub(crate) use slope::slope_collapse_with_topology_cancellable;
pub use slope::{
    compute_azimuthal_gradient, compute_radial_gradient, compute_slope, slope_collapse,
    slope_collapse_field, slope_collapse_field_with_transfers, slope_collapse_step,
    slope_collapse_with_transfers, slope_limited_envelope,
};

use crate::{CratermakerError, Result};
use ndarray::prelude::*;

/// Represents a local or global region of a surface mesh with only the array views required by
/// diffusion, gradient, slope-collapse, and node-interpolation kernels.
pub struct LocalSurfaceView<'a> {
    pub n_face: usize,
    pub face_area: ArrayView1<'a, f64>,
    pub face_elevation: ArrayView1<'a, f64>,
    /// Global face index map for regional subsets (`None` when the view spans the full `0..n_face` mesh).
    pub face_indices: Option<ArrayView1<'a, i64>>,
    pub face_lon: ArrayView1<'a, f64>,
    pub face_lat: ArrayView1<'a, f64>,

    pub n_node: usize,
    pub edge_length: ArrayView1<'a, f64>,

    pub face_edge_connectivity: ArrayView2<'a, i64>,
    pub node_face_connectivity: ArrayView2<'a, i64>,
    pub edge_face_connectivity: ArrayView2<'a, i64>,
    pub edge_face_distance: ArrayView1<'a, f64>,

    pub face_bearing: Option<ArrayView1<'a, f64>>,
    pub location: Option<(f64, f64)>,
}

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

pub(super) fn extract_usize_face_indices(face_indices: ArrayView1<'_, i64>) -> Result<Vec<usize>> {
    face_indices
        .iter()
        .map(|&i| {
            usize::try_from(i)
                .map_err(|_| CratermakerError::InvalidInput(format!("negative face index {i}")))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;
    use ndarray::{Array1, Array2};

    #[test]
    fn gradients_diffusion_and_slope_collapse_conserve_volume() {
        let radius = 1000.0;
        let mesh = build_icosphere_voronoi(2, INT_FILL_VALUE);
        let fnc = Array2::from_shape_vec((mesh.n_face, 6), mesh.face_node_connectivity).unwrap();
        let g = SurfaceGrid::from_topology(
            Array1::from(mesh.node_lon),
            Array1::from(mesh.node_lat),
            fnc,
        )
        .unwrap();

        let face_area = &g.face_area * (radius * radius);

        let face_lon_rad = g.face_lon.mapv(f64::to_radians);
        let face_lat_rad = g.face_lat.mapv(f64::to_radians);
        let node_lon_rad = g.node_lon.mapv(f64::to_radians);
        let node_lat_rad = g.node_lat.mapv(f64::to_radians);
        let edge_length = compute_edge_distances(
            g.edge_node_connectivity.view(),
            node_lon_rad.view(),
            node_lat_rad.view(),
            radius,
        )
        .unwrap();
        let edge_face_distance = compute_edge_distances(
            g.edge_face_connectivity.view(),
            face_lon_rad.view(),
            face_lat_rad.view(),
            radius,
        )
        .unwrap();

        let (dists, bearings, _px, _py) = compute_distances_and_bearings(
            g.face_lon.view(),
            g.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            radius,
            true,
        )
        .unwrap();
        let (dists, bearings) = (dists.unwrap(), bearings.unwrap());

        // Axisymmetric Gaussian hill centered at (0, 0): azimuthal gradient ~ 0, radial gradient <= 0
        let hill = dists.mapv(|d| 300.0 * (-(d / 250.0).powi(2)).exp());

        let view = LocalSurfaceView {
            n_face: g.n_face,
            face_area: face_area.view(),
            face_elevation: hill.view(),
            face_indices: None,
            face_lon: g.face_lon.view(),
            face_lat: g.face_lat.view(),
            n_node: g.n_node,
            edge_length: edge_length.view(),
            face_edge_connectivity: g.face_edge_connectivity.view(),
            node_face_connectivity: g.node_face_connectivity.view(),
            edge_face_connectivity: g.edge_face_connectivity.view(),
            edge_face_distance: edge_face_distance.view(),
            face_bearing: Some(bearings.view()),
            location: Some((0.0, 0.0)),
        };

        let rad_grad = compute_radial_gradient(hill.view(), &view).unwrap();
        let az_grad = compute_azimuthal_gradient(hill.view(), &view).unwrap();
        // Flanks of the axisymmetric hill slope downward radially and have near-zero azimuthal slope
        for f in 0..g.n_face {
            if dists[f] > 100.0 && dists[f] < 400.0 {
                assert!(
                    rad_grad[f] < -0.05,
                    "expected negative radial gradient, got {}",
                    rad_grad[f]
                );
                assert!(
                    az_grad[f].abs() < 0.08,
                    "expected small azimuthal gradient, got {}",
                    az_grad[f]
                );
            }
        }

        // Diffusion conserves volume to floating-point precision and lowers peak height
        let kappa = Array1::from_elem(g.n_face, 500.0);
        let delta_diff = apply_diffusion_step(
            kappa.view(),
            hill.view(),
            &view,
            DiffusionModel::Linear,
            None,
        )
        .unwrap();
        let net_vol_diff: f64 = delta_diff
            .iter()
            .zip(face_area.iter())
            .map(|(dh, a)| dh * a)
            .sum();
        let gross_vol_diff: f64 = delta_diff
            .iter()
            .zip(face_area.iter())
            .map(|(dh, a)| dh.abs() * a)
            .sum();
        assert!(gross_vol_diff > 0.0);
        assert!(net_vol_diff.abs() / gross_vol_diff < 1e-12);

        // Slope collapse reduces steepest slope below critical_slope and conserves volume
        let slopes_before = compute_slope(&view).unwrap();
        let max_before = slopes_before.iter().copied().fold(0.0_f64, f64::max);
        let critical = 0.5 * max_before;
        let delta_sc = slope_collapse_step(critical, &view, None).unwrap();
        let net_vol_sc: f64 = delta_sc
            .iter()
            .zip(face_area.iter())
            .map(|(dh, a)| dh * a)
            .sum();
        let gross_vol_sc: f64 = delta_sc
            .iter()
            .zip(face_area.iter())
            .map(|(dh, a)| dh.abs() * a)
            .sum();
        assert!(gross_vol_sc > 0.0);
        assert!(net_vol_sc.abs() / gross_vol_sc < 1e-12);

        let collapsed = &hill + &delta_sc;
        let mut view_after = view;
        view_after.face_elevation = collapsed.view();
        let slopes_after = compute_slope(&view_after).unwrap();
        let max_after = slopes_after.iter().copied().fold(0.0_f64, f64::max);
        assert!(
            max_after <= critical * 1.001,
            "max slope after {max_after} > {critical}"
        );
    }
}
