//! The crater formation pipeline shared by all morphology models.
//!
//! A morphology model supplies its crater and ejecta profiles through the [`CraterProfile`] trait, and [`form_crater`] runs the
//! full sequence of surface changes for one crater on a local region of the mesh:
//!
//! 1. Fit a reference plane robustly to the pre-impact surface and evaluate a preliminary crater shape to verify net excavation.
//! 2. Compute the unscaled ejecta profile (optionally modulated by rays) and distal secondary-crater degradation pattern.
//! 3. Degrade the pre-impact surface, regolith, and subsurface columns by ejecta burial softening (`r > R`) and distal secondary
//!    diffusion (`R < r <= fe * R`) before emplacing the new crater.
//! 4. Re-evaluate the crater cavity and structural uplift relative to the diffused pre-impact surface (if diffusion altered it),
//!    excavate pre-existing regolith, apply any breccia lens, and scale the ejecta blanket to conserve net volume.
//! 5. Add the crater cavity, uplift, and ejecta blanket to the surface (and apply subsurface transport & ballistic mixing).
//! 6. Add the crater's central peak or peak ring, if its model has one (see [`crate::morphology::central_peak`]).
//! 7. Optionally collapse slopes steeper than the critical slope.

use crate::math::smoothstep;
use crate::morphology::basicmoon::{
    BALLISTIC_SLOPE_EPSILON, BallisticLanding, BasicMoonCrater, DEFAULT_BALLISTIC_MU,
    DEFAULT_EJECTA_SOFTEN_FACTOR, DEFAULT_SIMPLE_ENLARGEMENT, DegradationParams, RayParams,
    ballistic_ejecta_landing, basicmoon_parts, basicmoon_profile, degradation_function_with_params,
    ray_intensity_with_params, ray_patterns_with_params,
};
use crate::morphology::central_peak::{CentralPeak, PeakModel, central_peak};
use crate::morphology::realmoon::{
    RealMoonField, compute_min_wavelength_rho, realmoon_crater_and_ejecta_deltas, realmoon_profile,
};
use crate::subsurface::composition::{
    AgeEntry, CraterEventInfo, CraterTransportConfig, DEFAULT_REGOLITH_THRESHOLD,
    DEFAULT_SECONDARY_MIXING_FACTOR, FaceColumn, PreparedSecondarySampler, apply_crater_transport,
    apply_interior_melt_sheet, apply_lateral_transport, apply_structural_deformation,
    oberbeck_mixing_ratio,
};
use crate::surface::reference::fit_reference_plane_slices;
use crate::surface::{
    DiffusionModel, DiffusionTopology, LocalSurfaceView, apply_diffusion_with_topology_cancellable,
    fit_reference_plane, interpolate_node_elevation_from_faces,
    slope_collapse_with_topology_cancellable,
};
use crate::{ArrayResult, check_cancelled};
use ndarray::Zip;
use ndarray::prelude::*;
use std::sync::atomic::AtomicBool;

/// The model-specific parts of crater formation.
///
/// A morphology model implements `profile`, and may override the ray, degradation, and burial functions, which default to the
/// basic lunar model.
pub trait CraterProfile: Sync {
    /// Final crater diameter (m).
    fn diameter(&self) -> f64;

    /// Final crater radius (m).
    fn radius(&self) -> f64;

    /// Rim height above the reference surface (m). Sets the support of the rim by the pre-existing surface (see
    /// [`form_crater`]).
    fn rim_height(&self) -> f64;

    /// Radius of the crater floor (m), inside which the floor follows its own level (see [`form_crater`]).
    fn floor_radius(&self) -> f64;

    /// Whether the crater's floor is level (tilted by its floor tilt) rather than following the reference plane (see
    /// [`form_crater`]).
    fn level_floor(&self) -> bool;

    /// Gradient (dz/dx east, dz/dy north) of the crater's floor relative to level (see [`form_crater`]).
    fn floor_gradient(&self) -> (f64, f64);

    /// Elevations of the crater and/or ejecta profile at each point.
    ///
    /// # Arguments
    ///
    /// * `radial_distances` - Distances from the crater center (m).
    /// * `bearings` - Bearings from the crater center (radians, clockwise from north).
    /// * `reference_elevations` - The surface the profile is drawn relative to (m).
    /// * `include_crater` - Whether to include the crater profile.
    /// * `include_ejecta` - Whether to include the ejecta profile.
    fn profile(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
        reference_elevations: ArrayView1<'_, f64>,
        include_crater: bool,
        include_ejecta: bool,
    ) -> ArrayResult;

    /// Evaluate the crater/ejecta profile on `region`, allowing models to adapt sub-grid wavelength cutoffs
    /// directly from `region.face_area`.
    fn profile_on_region(
        &self,
        _region: &CraterRegionView<'_>,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
        reference_elevations: ArrayView1<'_, f64>,
        include_crater: bool,
        include_ejecta: bool,
    ) -> ArrayResult {
        self.profile(
            radial_distances,
            bearings,
            reference_elevations,
            include_crater,
            include_ejecta,
        )
    }

    /// Whether `profile_on_region(..., reference_elevations, ...)` equals `reference_elevations + delta`
    /// where `delta` depends only on `(region, radial_distances, bearings)`.
    ///
    /// Built-in lunar models (`BasicMoonModel`, `RealMoonModel`) are strictly additive, allowing
    /// [`form_crater_cancellable`] to evaluate both crater and ejecta deltas in a single pass and reuse
    /// the crater delta after pre-crater diffusion without re-evaluating the profile. Override to `false`
    /// for custom profiles that depend non-linearly on `reference_elevations`.
    fn is_additive_profile(&self) -> bool {
        true
    }

    /// Evaluate `(crater_delta, ejecta_delta)` relative to zero reference elevation on `region`.
    fn crater_and_ejecta_deltas_on_region(
        &self,
        region: &CraterRegionView<'_>,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
    ) -> crate::Result<(Array1<f64>, Array1<f64>)> {
        let zeros = Array1::<f64>::zeros(radial_distances.len());
        let crater_delta = self.profile_on_region(
            region,
            radial_distances,
            bearings,
            zeros.view(),
            true,
            false,
        )?;
        let ejecta_delta = self.profile_on_region(
            region,
            radial_distances,
            bearings,
            zeros.view(),
            false,
            true,
        )?;
        Ok((crater_delta, ejecta_delta))
    }

    /// Ray pattern intensity at each point (bearings in radians).
    fn ray_intensity(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
        seed: u64,
        fe: f64,
        ray: &RayParams,
    ) -> ArrayResult {
        ray_intensity_with_params(radial_distances, bearings, self.diameter(), seed, fe, ray)
    }

    /// Optional rim-warped radial distances used when evaluating ray patterns so rays and distal
    /// degradation start smoothly at an irregular rim outline rather than an unwarped circle.
    fn warped_ray_distances(
        &self,
        _radial_distances: ArrayView1<'_, f64>,
        _bearings: ArrayView1<'_, f64>,
    ) -> Option<Array1<f64>> {
        None
    }

    /// Both ejecta-thickness and distal-degradation ray patterns at each point (bearings in radians).
    fn ray_patterns(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
        seed: u64,
        fe: f64,
        ray: &RayParams,
    ) -> crate::Result<(Array1<f64>, Array1<f64>)> {
        ray_patterns_with_params(radial_distances, bearings, self.diameter(), seed, fe, ray)
    }

    /// Degradation state contributed by the crater's ejecta, before it is multiplied by the ejecta intensity.
    fn degradation(&self, params: &DegradationParams) -> f64 {
        degradation_function_with_params(self.diameter(), params)
    }

    /// Degradation state caused by burial under an ejecta layer of the given thickness.
    fn burial_degradation(&self, ejecta_thickness: f64, ejecta_soften_factor: f64) -> f64 {
        ejecta_soften_factor * (ejecta_thickness * ejecta_thickness)
    }

    /// The crater's central peak or peak ring, if the model builds one on the surface (rather than in its profile).
    fn central_peak(&self) -> Option<CentralPeak> {
        None
    }

    /// Thickness of the breccia lens beneath the final crater floor at each face (m), excluding any central peak or peak ring.
    fn breccia_lens(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        _bearings: ArrayView1<'_, f64>,
    ) -> Array1<f64> {
        Array1::zeros(radial_distances.len())
    }

    /// Weight in `[0, 1]` with which the crater's ejecta is scaled on the mesh to balance its excavated volume (`1` for pure
    /// cavity conservation, tapering smoothly to `0` across peak-ring to multiring basins as mantle rebound sets in).
    fn volume_conservation_weight(&self) -> f64 {
        if self.conserves_volume() { 1.0 } else { 0.0 }
    }

    /// Expected ratio of ejecta volume to post-relaxation cavity excavation volume on a flat plane (`1.0` for uncompensated
    /// craters, > `1.0` across peak-ring basins where crustal thinning and mantle uplift shallow the final cavity).
    fn target_ejecta_ratio(&self) -> f64 {
        1.0
    }

    /// Whether the crater's ejecta is scaled to balance the volume it excavates (when volume conservation is on).
    fn conserves_volume(&self) -> bool {
        true
    }

    /// Transient crater cavity radius (m) used for slope-dependent ballistic ejecta warping.
    fn transient_radius(&self) -> f64 {
        let r = self.radius().max(1e-8);
        (r / DEFAULT_SIMPLE_ENLARGEMENT).min(0.99 * r)
    }

    /// Radius (m) just outside the rim crest where the smooth rim-ejecta blend reaches the exterior ejecta profile.
    fn ejecta_join_radius(&self) -> f64 {
        1.05 * self.radius().max(1e-8)
    }

    /// Scale `ejecta` thicknesses in place from rim-normalized `base_distances` and `bearings_rad` to the ballistically
    /// warped `warped_distances` and `warped_bearings_rad` on a sloped impact site (Minton et al., 2019, Fig. 6).
    fn apply_ballistic_ejecta_warp(
        &self,
        region: &CraterRegionView<'_>,
        ejecta: &mut Array1<f64>,
        bearings_rad: ArrayView1<'_, f64>,
        warped_bearings_rad: ArrayView1<'_, f64>,
        base_distances: ArrayView1<'_, f64>,
        warped_distances: ArrayView1<'_, f64>,
    ) -> crate::Result<()> {
        let n = ejecta.len();
        let r_join = self.ejecta_join_radius();
        let r_num = warped_distances.mapv(|w| if w.is_finite() { w.max(r_join) } else { r_join });
        let r_den = base_distances.mapv(|b| b.max(r_join));
        let zeros = Array1::<f64>::zeros(n);
        let num = self.profile_on_region(
            region,
            r_num.view(),
            warped_bearings_rad,
            zeros.view(),
            false,
            true,
        )?;
        let den = self.profile_on_region(
            region,
            r_den.view(),
            bearings_rad,
            zeros.view(),
            false,
            true,
        )?;
        for (((ej, &w), &nv), &dv) in ejecta
            .iter_mut()
            .zip(warped_distances.iter())
            .zip(num.iter())
            .zip(den.iter())
        {
            if *ej <= 0.0 {
                continue;
            }
            if !w.is_finite() {
                *ej = 0.0;
            } else if dv > 0.0 {
                *ej *= (nv / dv).max(0.0);
            }
        }
        Ok(())
    }
}

/// The basic lunar crater model (Minton et al. 2026).
pub struct BasicMoonModel<'c> {
    /// Axisymmetric crater parameters.
    pub crater: &'c BasicMoonCrater,
}

impl CraterProfile for BasicMoonModel<'_> {
    fn diameter(&self) -> f64 {
        self.crater.diameter
    }

    /// Across peak-ring basins (250-500 km), crustal thinning and mantle rebound progressively decouple the post-relaxation
    /// cavity from the ejecta blanket, reaching full exemption (weight 0) at multiring basins.
    fn volume_conservation_weight(&self) -> f64 {
        1.0 - self.crater.rebound_fraction()
    }

    fn target_ejecta_ratio(&self) -> f64 {
        let s = self.crater.rebound_fraction();
        if s > 0.0 && s < 1.0 {
            self.crater.analytic_ejecta_to_cavity_ratio(true)
        } else {
            1.0
        }
    }

    fn conserves_volume(&self) -> bool {
        self.volume_conservation_weight() > 0.0
    }

    fn radius(&self) -> f64 {
        self.crater.radius
    }

    fn rim_height(&self) -> f64 {
        self.crater.rim_height
    }

    fn floor_radius(&self) -> f64 {
        self.crater.floor_radius
    }

    fn level_floor(&self) -> bool {
        self.crater.level_floor
    }

    fn floor_gradient(&self) -> (f64, f64) {
        self.crater.floor_gradient()
    }

    fn profile(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        _bearings: ArrayView1<'_, f64>,
        reference_elevations: ArrayView1<'_, f64>,
        include_crater: bool,
        include_ejecta: bool,
    ) -> ArrayResult {
        basicmoon_profile(
            radial_distances,
            reference_elevations,
            self.crater,
            include_crater,
            include_ejecta,
        )
    }

    fn crater_and_ejecta_deltas_on_region(
        &self,
        _region: &CraterRegionView<'_>,
        radial_distances: ArrayView1<'_, f64>,
        _bearings: ArrayView1<'_, f64>,
    ) -> crate::Result<(Array1<f64>, Array1<f64>)> {
        let (mut crater_delta, mut ejecta_delta) = basicmoon_parts(radial_distances, self.crater);
        crater_delta.mapv_inplace(|v| if v.is_nan() { 0.0 } else { v });
        ejecta_delta.mapv_inplace(|v| if v.is_nan() { 0.0 } else { v });
        Ok((crater_delta, ejecta_delta))
    }

    fn breccia_lens(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        _bearings: ArrayView1<'_, f64>,
    ) -> Array1<f64> {
        radial_distances.mapv(|r| self.crater.breccia_lens_one(r, 1.0))
    }

    fn transient_radius(&self) -> f64 {
        self.crater.effective_transient_radius()
    }

    fn ejecta_join_radius(&self) -> f64 {
        self.crater.ejecta_join_radius()
    }

    fn apply_ballistic_ejecta_warp(
        &self,
        _region: &CraterRegionView<'_>,
        ejecta: &mut Array1<f64>,
        _bearings_rad: ArrayView1<'_, f64>,
        _warped_bearings_rad: ArrayView1<'_, f64>,
        base_distances: ArrayView1<'_, f64>,
        warped_distances: ArrayView1<'_, f64>,
    ) -> crate::Result<()> {
        self.crater
            .scale_warped_ejecta(ejecta, base_distances, warped_distances);
        Ok(())
    }
}

/// The realistic lunar crater model: the basic profile warped by the rim outline, plus the field of variation of the crater.
pub struct RealMoonModel<'a> {
    /// Baseline morphometric crater parameters.
    pub crater: &'a BasicMoonCrater,
    /// Azimuthal rim outline, wall levels, scarp outline, and H-field texture.
    pub field: RealMoonField<'a>,
}

impl CraterProfile for RealMoonModel<'_> {
    fn diameter(&self) -> f64 {
        self.crater.diameter
    }

    /// Across peak-ring basins (250-500 km), crustal thinning and mantle rebound progressively decouple the post-relaxation
    /// cavity from the ejecta blanket, reaching full exemption (weight 0) at multiring basins.
    fn volume_conservation_weight(&self) -> f64 {
        1.0 - self.crater.rebound_fraction()
    }

    fn target_ejecta_ratio(&self) -> f64 {
        let s = self.crater.rebound_fraction();
        if s > 0.0 && s < 1.0 {
            self.crater.analytic_ejecta_to_cavity_ratio(false)
        } else {
            1.0
        }
    }

    fn conserves_volume(&self) -> bool {
        self.volume_conservation_weight() > 0.0
    }

    fn radius(&self) -> f64 {
        self.crater.radius
    }

    fn rim_height(&self) -> f64 {
        self.crater.rim_height
    }

    fn floor_radius(&self) -> f64 {
        self.crater.floor_radius
    }

    fn level_floor(&self) -> bool {
        self.crater.level_floor
    }

    fn floor_gradient(&self) -> (f64, f64) {
        self.crater.floor_gradient()
    }

    fn profile(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
        reference_elevations: ArrayView1<'_, f64>,
        include_crater: bool,
        include_ejecta: bool,
    ) -> ArrayResult {
        realmoon_profile(
            radial_distances,
            bearings,
            reference_elevations,
            self.crater,
            &self.field,
            include_crater,
            include_ejecta,
        )
    }

    fn profile_on_region(
        &self,
        region: &CraterRegionView<'_>,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
        reference_elevations: ArrayView1<'_, f64>,
        include_crater: bool,
        include_ejecta: bool,
    ) -> ArrayResult {
        let mut field = self.field;
        if field.min_wavelength_rho <= 0.0 {
            field.min_wavelength_rho =
                compute_min_wavelength_rho(region.face_area, self.crater.radius);
        }
        realmoon_profile(
            radial_distances,
            bearings,
            reference_elevations,
            self.crater,
            &field,
            include_crater,
            include_ejecta,
        )
    }

    fn crater_and_ejecta_deltas_on_region(
        &self,
        region: &CraterRegionView<'_>,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
    ) -> crate::Result<(Array1<f64>, Array1<f64>)> {
        let mut field = self.field;
        if field.min_wavelength_rho <= 0.0 {
            field.min_wavelength_rho =
                compute_min_wavelength_rho(region.face_area, self.crater.radius);
        }
        realmoon_crater_and_ejecta_deltas(radial_distances, bearings, self.crater, &field)
    }

    fn central_peak(&self) -> Option<CentralPeak> {
        let peak = CentralPeak {
            height: self.crater.peak_height,
            width: self.crater.peak_width,
            ring_radius: self.crater.peak_ring_radius,
            floor_radius: self.crater.floor_radius,
            center: Some((
                self.crater.peak_center_distance,
                self.crater.peak_center_bearing,
            )),
            elongation: Some((
                self.crater.peak_elongation,
                self.crater.peak_elongation_bearing,
            )),
            seed: self.crater.peak_seed,
        };
        peak.is_present().then_some(peak)
    }

    fn warped_ray_distances(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
    ) -> Option<Array1<f64>> {
        Some(Array1::from_shape_fn(radial_distances.len(), |i| {
            radial_distances[i] / self.field.rim_at(bearings[i]).max(crate::VSMALL)
        }))
    }

    fn breccia_lens(
        &self,
        radial_distances: ArrayView1<'_, f64>,
        bearings: ArrayView1<'_, f64>,
    ) -> Array1<f64> {
        Array1::from_shape_fn(radial_distances.len(), |i| {
            let rim_scale = self.field.rim_at(bearings[i]);
            self.crater.breccia_lens_one(radial_distances[i], rim_scale)
        })
    }

    fn transient_radius(&self) -> f64 {
        self.crater.effective_transient_radius()
    }

    fn ejecta_join_radius(&self) -> f64 {
        self.crater.ejecta_join_radius()
    }

    fn apply_ballistic_ejecta_warp(
        &self,
        _region: &CraterRegionView<'_>,
        ejecta: &mut Array1<f64>,
        _bearings_rad: ArrayView1<'_, f64>,
        _warped_bearings_rad: ArrayView1<'_, f64>,
        base_distances: ArrayView1<'_, f64>,
        warped_distances: ArrayView1<'_, f64>,
    ) -> crate::Result<()> {
        self.crater
            .scale_warped_ejecta(ejecta, base_distances, warped_distances);
        Ok(())
    }
}

/// The geometry of the local region a crater is formed on. Connectivity arrays use local indices, with negative values for
/// entries that fall outside the region.
pub struct CraterRegionView<'a> {
    /// Per-face areas (`m^2`).
    pub face_area: ArrayView1<'a, f64>,
    /// Per-face center longitudes (radians).
    pub face_lon: ArrayView1<'a, f64>,
    /// Per-face center latitudes (radians).
    pub face_lat: ArrayView1<'a, f64>,
    /// Great-circle distance from the crater center to each face (m).
    pub face_distance: ArrayView1<'a, f64>,
    /// Initial bearing from the crater center to each face (degrees clockwise from north).
    pub face_bearing: ArrayView1<'a, f64>,
    /// Local tangent-plane eastward coordinates of each face (m).
    pub face_proj_x: ArrayView1<'a, f64>,
    /// Local tangent-plane northward coordinates of each face (m).
    pub face_proj_y: ArrayView1<'a, f64>,
    /// Great-circle distance from the crater center to each node (m).
    pub node_distance: ArrayView1<'a, f64>,
    /// Initial bearing from the crater center to each node (degrees clockwise from north).
    pub node_bearing: ArrayView1<'a, f64>,
    /// Local tangent-plane eastward coordinates of each node (m).
    pub node_proj_x: ArrayView1<'a, f64>,
    /// Local tangent-plane northward coordinates of each node (m).
    pub node_proj_y: ArrayView1<'a, f64>,
    /// Per-edge lengths (m).
    pub edge_length: ArrayView1<'a, f64>,
    /// Great-circle distance between face centers across each edge (m).
    pub edge_face_distance: ArrayView1<'a, f64>,
    /// Local `(n_face, max_edges)` face-to-edge connectivity (`-1` padded).
    pub face_edge_connectivity: ArrayView2<'a, i64>,
    /// Local `(n_face, max_nodes)` face-to-node connectivity (`-1` padded).
    pub face_node_connectivity: ArrayView2<'a, i64>,
    /// Local `(n_face, max_neighbors)` face-to-face connectivity (`-1` padded).
    pub face_face_connectivity: ArrayView2<'a, i64>,
    /// Local `(n_node, max_faces)` node-to-face connectivity (`-1` padded).
    pub node_face_connectivity: ArrayView2<'a, i64>,
    /// Local `(n_edge, 2)` edge-to-face connectivity (`-1` for region boundary edges).
    pub edge_face_connectivity: ArrayView2<'a, i64>,
}

impl CraterRegionView<'_> {
    /// Number of faces in this local region.
    pub fn n_face(&self) -> usize {
        self.face_area.len()
    }

    /// Number of nodes in this local region.
    pub fn n_node(&self) -> usize {
        self.node_distance.len()
    }

    /// Checks that every array has the length implied by the number of faces, nodes, and edges.
    fn validate(&self) -> crate::Result<()> {
        let (nf, nn, ne) = (self.n_face(), self.n_node(), self.edge_length.len());
        let checks = [
            ("face_lon", self.face_lon.len(), nf),
            ("face_lat", self.face_lat.len(), nf),
            ("face_distance", self.face_distance.len(), nf),
            ("face_bearing", self.face_bearing.len(), nf),
            ("face_proj_x", self.face_proj_x.len(), nf),
            ("face_proj_y", self.face_proj_y.len(), nf),
            ("node_bearing", self.node_bearing.len(), nn),
            ("node_proj_x", self.node_proj_x.len(), nn),
            ("node_proj_y", self.node_proj_y.len(), nn),
            ("edge_face_distance", self.edge_face_distance.len(), ne),
            (
                "face_edge_connectivity rows",
                self.face_edge_connectivity.nrows(),
                nf,
            ),
            (
                "face_node_connectivity rows",
                self.face_node_connectivity.nrows(),
                nf,
            ),
            (
                "face_face_connectivity rows",
                self.face_face_connectivity.nrows(),
                nf,
            ),
            (
                "node_face_connectivity rows",
                self.node_face_connectivity.nrows(),
                nn,
            ),
            (
                "edge_face_connectivity rows",
                self.edge_face_connectivity.nrows(),
                ne,
            ),
        ];
        for (name, len, expected) in checks {
            if len != expected {
                return Err(crate::CratermakerError::DimensionMismatch(format!(
                    "{name} has length {len}, expected {expected}"
                )));
            }
        }
        Ok(())
    }

    /// A view of the region for the surface kernels (diffusion, slope collapse, node interpolation), with the given current
    /// face elevations.
    pub(crate) fn kernel_view<'v>(
        &'v self,
        face_elevation: ArrayView1<'v, f64>,
    ) -> LocalSurfaceView<'v> {
        LocalSurfaceView {
            n_face: self.n_face(),
            face_area: self.face_area.view(),
            face_elevation,
            face_indices: None,
            face_lon: self.face_lon.view(),
            face_lat: self.face_lat.view(),
            n_node: self.n_node(),
            edge_length: self.edge_length.view(),
            face_edge_connectivity: self.face_edge_connectivity.view(),
            node_face_connectivity: self.node_face_connectivity.view(),
            edge_face_connectivity: self.edge_face_connectivity.view(),
            edge_face_distance: self.edge_face_distance.view(),
            face_bearing: None,
            location: None,
        }
    }
}

/// The surface values of a region that crater formation changes, in local indices.
pub struct CraterSurfaceState {
    /// Per-face elevations (m).
    pub face_elevation: Array1<f64>,
    /// Per-node elevations (m).
    pub node_elevation: Array1<f64>,
    /// Per-face surficial regolith thicknesses (m).
    pub regolith_thickness: Array1<f64>,
    /// Optional per-face subsurface compositional columns.
    pub composition: Option<Vec<FaceColumn>>,
}

/// Which processes contribute to the surface's `regolith_thickness` layer during crater formation.
#[derive(Clone, Copy, Debug)]
pub struct RegolithSources {
    /// Accumulate emplaced ejecta blanket thickness into `regolith_thickness`.
    pub ejecta: bool,
    /// Include crater-interior breccia lens thickness in `regolith_thickness`.
    pub breccia_lens: bool,
    /// Track net diffusive deposition in `regolith_thickness`.
    pub diffusion: bool,
    /// Track net mass-wasting / slope-collapse deposition in `regolith_thickness`.
    pub slope_collapse: bool,
}

impl Default for RegolithSources {
    fn default() -> Self {
        Self {
            ejecta: true,
            breccia_lens: true,
            diffusion: true,
            slope_collapse: true,
        }
    }
}

/// Options controlling crater formation.
pub struct FormCraterOptions {
    /// Scale the ejecta so that its volume matches the excavated volume.
    pub conserve_volume: bool,
    /// Seed of the ray pattern. If `None`, the ejecta has no rays and a uniform intensity of 1.
    pub ray_seed: Option<u64>,
    /// Clockwise rotation offset (radians) applied to the crater's ray pattern (0.0 for unrotated).
    pub ray_rotation: f64,
    /// Minton et al. (2019) distal degradation parameters (includes `fe`).
    pub degradation: DegradationParams,
    /// CTEM / Blevins et al. (2025) ray pattern parameters.
    pub ray: RayParams,
    /// Ejecta burial degradation factor (`k = ejecta_soften_factor * thickness^2`).
    pub ejecta_soften_factor: f64,
    /// Critical slope (rise over run) for slope collapse. If `None`, slopes are not collapsed.
    pub critical_slope: Option<f64>,
    /// The model of the ejecta burial and distal degradation diffusion.
    pub diffusion_model: DiffusionModel,
    /// Which processes contribute to `regolith_thickness`.
    pub regolith_sources: RegolithSources,
    /// Optional subsurface composition transport configuration.
    pub composition_config: Option<CraterTransportConfig>,
    /// Optional per-crater event metadata (formation age, melt fraction) for impact glass/melt production.
    pub crater_event: Option<CraterEventInfo>,
    /// Material velocity-scaling exponent `mu` used for slope-dependent ballistic ejecta warping.
    pub scaling_mu: f64,
}

/// What happened when a crater was formed.
pub struct FormCraterOutcome {
    /// Volume of the crater relative to the pre-impact surface (m³, negative for a net excavation).
    pub excavated_volume: f64,
    /// Factor the ejecta was scaled by, or `None` if the crater was not formed because its excavated volume was not negative.
    pub conservation_factor: Option<f64>,
}

/// Forms a crater on a region of the surface, updating `state` in place.
///
/// # Arguments
///
/// * `model` - The morphology model's crater profile.
/// * `region` - The geometry of the region the crater is formed on.
/// * `state` - The current face and node elevations and face regolith thickness of the region. Updated in place.
/// * `options` - Volume conservation, ray, and slope collapse options.
///
/// # Returns
///
/// The excavated volume and ejecta conservation factor (`None` if the crater was not formed), or an error if the inputs are
/// inconsistent.
pub fn form_crater<P: CraterProfile + ?Sized>(
    model: &P,
    region: &CraterRegionView<'_>,
    state: &mut CraterSurfaceState,
    options: &FormCraterOptions,
) -> crate::Result<FormCraterOutcome> {
    form_crater_cancellable(model, region, state, options, None)
}

/// Minimum number of faces within `reference_radius` to fit the reference plane from faces alone
/// without gathering auxiliary node coordinates/elevations.
const MIN_FACES_FOR_FACE_ONLY_PLANE: usize = 12;

type ReferencePlaneFitResult = (Option<(f64, f64, f64)>, Option<Array1<f64>>);

/// Fits the robust reference plane `(a, b, c)` within `reference_radius = diameter`, anchoring `c` so it
/// never floats above the area-weighted mean surface elevation inside `r <= radius`.
///
/// For well-resolved craters (`>= 12` faces within `reference_radius`), fits directly on faces. For tiny
/// craters (`< 12` faces within `reference_radius`), includes nodes within `reference_radius` so
/// `fit_reference_plane_slices` still has `>= 5` points; if `node_surface_elevation` is `None` (post-diffusion),
/// interpolates node elevations on demand and returns them so callers can reuse them without re-interpolating.
fn fit_crater_reference_plane(
    region: &CraterRegionView<'_>,
    face_surface_elevation: ArrayView1<'_, f64>,
    node_surface_elevation: Option<ArrayView1<'_, f64>>,
    radius: f64,
    reference_radius: f64,
) -> crate::Result<ReferencePlaneFitResult> {
    let nf = region.n_face();
    let n_face_in = (0..nf)
        .filter(|&i| region.face_distance[i] <= reference_radius)
        .count();

    let mut interpolated_nodes: Option<Array1<f64>> = None;
    let raw_plane = if n_face_in >= MIN_FACES_FOR_FACE_ONLY_PLANE {
        fit_reference_plane(
            region.face_proj_x,
            region.face_proj_y,
            face_surface_elevation,
            region.face_distance,
            reference_radius,
        )
    } else if region.node_distance.iter().any(|&d| d <= reference_radius) {
        let node_view = match node_surface_elevation {
            Some(nv) => nv,
            None => {
                let view = region.kernel_view(face_surface_elevation);
                interpolated_nodes = Some(interpolate_node_elevation_from_faces(&view)?);
                interpolated_nodes.as_ref().unwrap().view()
            }
        };
        let nn = region.n_node();
        let mut xs = Vec::with_capacity(n_face_in + 16);
        let mut ys = Vec::with_capacity(n_face_in + 16);
        let mut zs = Vec::with_capacity(n_face_in + 16);
        for i in 0..nf {
            if region.face_distance[i] <= reference_radius {
                xs.push(region.face_proj_x[i]);
                ys.push(region.face_proj_y[i]);
                zs.push(face_surface_elevation[i]);
            }
        }
        for j in 0..nn {
            if region.node_distance[j] <= reference_radius {
                xs.push(region.node_proj_x[j]);
                ys.push(region.node_proj_y[j]);
                zs.push(node_view[j]);
            }
        }
        fit_reference_plane_slices(&xs, &ys, &zs, reference_radius)
    } else {
        None
    };

    let plane = raw_plane.map(|(a, b, c)| {
        // If the crater lands inside a deep pre-existing basin/valley, the 2R exterior fit can float
        // above the actual ground inside r <= R, causing the new cavity to sit above the valley floor
        // (positive excavated volume). Anchor `c` so it never floats above the area-weighted mean
        // surface elevation inside r <= R (leaves flat/sloped terrain and ridges unchanged).
        let mut sum_z = 0.0;
        let mut sum_a = 0.0;
        for i in 0..nf {
            if region.face_distance[i] <= radius {
                let fa = region.face_area[i];
                sum_z += face_surface_elevation[i] * fa;
                sum_a += fa;
            }
        }
        let c_eff = if sum_a > 0.0 { c.min(sum_z / sum_a) } else { c };
        (a, b, c_eff)
    });
    Ok((plane, interpolated_nodes))
}

/// Evaluates the crater cavity and structural-uplift elevation change (`new_elevation - surface_elevation`)
/// relative to `plane` on `distance.len()` points, reusing `precomputed_crater_delta` when available.
#[allow(clippy::too_many_arguments)]
fn compute_crater_elevation_change<P: CraterProfile + ?Sized>(
    model: &P,
    region: &CraterRegionView<'_>,
    plane: Option<(f64, f64, f64)>,
    distance: ArrayView1<'_, f64>,
    bearing_rad: ArrayView1<'_, f64>,
    x: ArrayView1<'_, f64>,
    y: ArrayView1<'_, f64>,
    surface_elevation: ArrayView1<'_, f64>,
    precomputed_crater_delta: Option<ArrayView1<'_, f64>>,
    cancel: Option<&AtomicBool>,
) -> crate::Result<Array1<f64>> {
    check_cancelled(cancel)?;
    let n = distance.len();
    let radius = model.radius();
    let reference_radius = model.diameter();
    let rim_height = model.rim_height();
    let level_floor = model.level_floor();
    let (gx, gy) = model.floor_gradient();
    let floor_radius = model.floor_radius().clamp(0.0, radius);
    let blend_start = floor_radius.max(0.85 * radius);

    // Reference elevation and rim-support factor at point `i`.
    let ref_and_support = |i: usize| -> (f64, f64) {
        let surf_i = surface_elevation[i];
        let d_i = distance[i];
        let plane_i = match plane {
            Some((a, b, c)) if d_i <= reference_radius => a * x[i] + b * y[i] + c,
            _ => surf_i,
        };
        let support_i = if rim_height > 0.0 {
            (1.0_f64 - (plane_i - surf_i).max(0.0) / rim_height).clamp(0.0, 1.0)
        } else {
            1.0
        };
        let ref_i = if d_i > radius {
            surf_i
        } else {
            let base = match (level_floor, plane) {
                (true, Some((_, _, c))) => c + gx * x[i] + gy * y[i],
                _ => plane_i,
            };
            let w = if radius > blend_start {
                smoothstep((d_i - blend_start) / (radius - blend_start))
            } else {
                1.0
            };
            base + w * (surf_i - base)
        };
        (ref_i, support_i)
    };

    if let Some(crater_delta) = precomputed_crater_delta {
        return Ok(Array1::from_shape_fn(n, |i| {
            let (ref_i, support_i) = ref_and_support(i);
            let dc = crater_delta[i];
            let h_new = if dc > 0.0 {
                ref_i + dc * support_i
            } else {
                ref_i + dc
            };
            h_new - surface_elevation[i]
        }));
    }

    let mut reference_elevation = Array1::<f64>::zeros(n);
    let mut support = Array1::<f64>::zeros(n);
    for i in 0..n {
        let (r_i, s_i) = ref_and_support(i);
        reference_elevation[i] = r_i;
        support[i] = s_i;
    }
    let mut new_elevation = model.profile_on_region(
        region,
        distance,
        bearing_rad,
        reference_elevation.view(),
        true,
        false,
    )?;
    Zip::from(&mut new_elevation)
        .and(&reference_elevation)
        .and(&support)
        .and(&surface_elevation)
        .for_each(|h, &base, &f, &surf| {
            if *h > base {
                *h = base + (*h - base) * f;
            }
            *h -= surf;
        });
    Ok(new_elevation)
}

/// Computes the ejecta volume-conservation scaling factor from `w_conserve`, `excavated_volume`, and `ejecta_volume`.
#[inline]
fn compute_conservation_factor<P: CraterProfile + ?Sized>(
    model: &P,
    w_conserve: f64,
    excavated_volume: f64,
    ejecta_volume: f64,
) -> f64 {
    if w_conserve <= 0.0
        || ejecta_volume.is_nan()
        || ejecta_volume <= 0.0
        || excavated_volume.is_nan()
        || excavated_volume >= 0.0
    {
        1.0
    } else if w_conserve >= 1.0 {
        (-excavated_volume / ejecta_volume).max(0.0)
    } else {
        (model.target_ejecta_ratio() * -excavated_volume / ejecta_volume)
            .max(0.0)
            .powf(w_conserve)
    }
}

/// The distances and bearings of the points of a crater's region on flat ground, used for its ejecta, rays, and distal
/// degradation.
struct WarpedDistances {
    /// The rim-warped (and, on a slope, ballistically warped) distances, or `None` when they are the distances themselves.
    distance: Option<Array1<f64>>,
    /// The bearings (radians) on flat ground of the ejecta that lands at each point on a slope, or `None` when they are the
    /// bearings themselves.
    bearing: Option<Array1<f64>>,
}

/// Warps the rim-normalized ejecta thickness `ejecta` of a crater formed on a sloped impact site by ballistic transport
/// (Soderblom, 1970), and returns the distances and bearings on flat ground at which the ray and distal degradation patterns are
/// evaluated.
///
/// The ejecta that lands at each point is the ejecta that lands at a point at distance `r_eq` and bearing `b_eq` on flat ground,
/// found by [`ballistic_ejecta_landing`]. Its thickness is the flat-ground thickness at that point times the ratio of the two
/// areas, so that the volume of the ejecta is the same as on flat ground and the deposit as a whole moves downslope. On level
/// ground only the rim outline warps the distances.
#[allow(clippy::too_many_arguments)]
fn warp_ejecta_and_ray_distances<P: CraterProfile + ?Sized>(
    model: &P,
    region: &CraterRegionView<'_>,
    plane: Option<(f64, f64, f64)>,
    distance: ArrayView1<'_, f64>,
    bearing_rad: ArrayView1<'_, f64>,
    proj_x: ArrayView1<'_, f64>,
    proj_y: ArrayView1<'_, f64>,
    surface_elevation: ArrayView1<'_, f64>,
    scaling_mu: f64,
    ejecta: &mut Array1<f64>,
) -> crate::Result<WarpedDistances> {
    let rim_warped_opt = model.warped_ray_distances(distance, bearing_rad);
    let unwarped = |rim_warped_opt| {
        Ok(WarpedDistances {
            distance: rim_warped_opt,
            bearing: None,
        })
    };
    let Some((a, b, c)) = plane else {
        return unwarped(rim_warped_opt);
    };
    if !(a.is_finite() && b.is_finite() && c.is_finite()) || a.hypot(b) <= BALLISTIC_SLOPE_EPSILON {
        return unwarped(rim_warped_opt);
    }

    let base_dist = rim_warped_opt.as_ref().map_or(distance, |w| w.view());
    let BallisticLanding {
        distance: mut warped_ej,
        bearing: mut warped_bearing,
        jacobian,
    } = ballistic_ejecta_landing(
        distance,
        proj_x,
        proj_y,
        surface_elevation,
        (a, b, c),
        model.transient_radius(),
        scaling_mu,
    )?;
    // The flat-ground distances are scaled to the rim outline of the flat-ground bearing
    if rim_warped_opt.is_some() {
        let rim_at_flat_bearing = model
            .warped_ray_distances(warped_ej.view(), warped_bearing.view())
            .unwrap_or_else(|| warped_ej.clone());
        for (w, &wr) in warped_ej.iter_mut().zip(rim_at_flat_bearing.iter()) {
            if w.is_finite() {
                *w = wr;
            }
        }
    }

    model.apply_ballistic_ejecta_warp(
        region,
        ejecta,
        bearing_rad,
        warped_bearing.view(),
        base_dist,
        warped_ej.view(),
    )?;
    let r_join = model.ejecta_join_radius();
    for ((ej, &bd), &j) in ejecta.iter_mut().zip(base_dist.iter()).zip(jacobian.iter()) {
        if bd > r_join {
            *ej *= j;
        }
    }

    let radius = model.radius();
    let r_rim_min = radius * (1.0 + 1.0e-9);
    for (((w, wb), &bd), &br) in warped_ej
        .iter_mut()
        .zip(warped_bearing.iter_mut())
        .zip(base_dist.iter())
        .zip(bearing_rad.iter())
    {
        if bd <= radius {
            *w = bd;
            *wb = br;
        } else if w.is_finite() && *w < r_rim_min {
            *w = r_rim_min;
        }
    }
    Ok(WarpedDistances {
        distance: Some(warped_ej),
        bearing: Some(warped_bearing),
    })
}

/// Cancellable variant of [`form_crater`].
pub fn form_crater_cancellable<P: CraterProfile + ?Sized>(
    model: &P,
    region: &CraterRegionView<'_>,
    state: &mut CraterSurfaceState,
    options: &FormCraterOptions,
    cancel: Option<&AtomicBool>,
) -> crate::Result<FormCraterOutcome> {
    check_cancelled(cancel)?;
    region.validate()?;
    let nf = region.n_face();
    let nn = region.n_node();
    if state.face_elevation.len() != nf
        || state.regolith_thickness.len() != nf
        || state.node_elevation.len() != nn
    {
        return Err(crate::CratermakerError::DimensionMismatch(
            "the surface state arrays do not match the size of the region".to_string(),
        ));
    }

    let radius = model.radius();
    let reference_radius = model.diameter();
    let face_bearing_rad = region.face_bearing.mapv(f64::to_radians);

    // Evaluate additive crater and ejecta profile deltas once on the `nf` faces.
    let (face_crater_delta, raw_ejecta_init) = if model.is_additive_profile() {
        let (cd, ed) = model.crater_and_ejecta_deltas_on_region(
            region,
            region.face_distance,
            face_bearing_rad.view(),
        )?;
        (Some(cd), Some(ed))
    } else {
        (None, None)
    };

    // 1. Initial crater shape on the pre-impact surface (faces only) to verify net excavation before mutating `state`.
    let (initial_plane, _) = fit_crater_reference_plane(
        region,
        state.face_elevation.view(),
        Some(state.node_elevation.view()),
        radius,
        reference_radius,
    )?;
    let initial_face_change = compute_crater_elevation_change(
        model,
        region,
        initial_plane,
        region.face_distance,
        face_bearing_rad.view(),
        region.face_proj_x,
        region.face_proj_y,
        state.face_elevation.view(),
        face_crater_delta.as_ref().map(|a| a.view()),
        cancel,
    )?;

    // 2. Preliminary excavated volume check: a crater whose shape on this mesh removes no material
    // (net volume >= 0, as happens when rim uplift outweighs a bowl the mesh barely resolves) cannot be
    // balanced by its ejecta, so it is not formed and the surface is left unchanged. Large basins where
    // mantle rebound dominates (weight < 0.5, including multiring basins) are formed regardless.
    let initial_excavated_volume = face_volume(initial_face_change.view(), region.face_area);
    let w_conserve = if options.conserve_volume {
        model.volume_conservation_weight().clamp(0.0, 1.0)
    } else {
        0.0
    };
    if w_conserve >= 0.5 && (initial_excavated_volume.is_nan() || initial_excavated_volume >= 0.0) {
        return Ok(FormCraterOutcome {
            excavated_volume: initial_excavated_volume,
            conservation_factor: None,
        });
    }

    // 3. Unscaled ejecta profile and ray / distal-degradation intensity patterns on `nf` faces.
    check_cancelled(cancel)?;
    let mut raw_thickness = match raw_ejecta_init {
        Some(ed) => ed,
        None => {
            let zeros = Array1::<f64>::zeros(nf);
            model.profile_on_region(
                region,
                region.face_distance,
                face_bearing_rad.view(),
                zeros.view(),
                false,
                true,
            )?
        }
    };
    check_cancelled(cancel)?;
    let warped_dist = warp_ejecta_and_ray_distances(
        model,
        region,
        initial_plane,
        region.face_distance,
        face_bearing_rad.view(),
        region.face_proj_x,
        region.face_proj_y,
        state.face_elevation.view(),
        options.scaling_mu,
        &mut raw_thickness,
    )?;
    let ray_dist = warped_dist
        .distance
        .as_ref()
        .map_or_else(|| region.face_distance, |w| w.view());
    let degradation_intensity = match options.ray_seed {
        Some(seed) => {
            let flat_bearing = warped_dist.bearing.as_ref().unwrap_or(&face_bearing_rad);
            let ray_bearing = if options.ray_rotation != 0.0 {
                flat_bearing.mapv(|b| (b - options.ray_rotation).rem_euclid(std::f64::consts::TAU))
            } else {
                flat_bearing.clone()
            };
            let (ej_intensity, diff_intensity) = model.ray_patterns(
                ray_dist,
                ray_bearing.view(),
                seed,
                options.degradation.fe,
                &options.ray,
            )?;
            raw_thickness *= &ej_intensity;
            diff_intensity
        }
        None => {
            // Without rays, distal secondary-crater degradation acts uniformly across the annulus
            // R < r <= fe * R outside the crater rim (Minton et al., 2019, Eq. 32), and is zero
            // inside the cavity (r <= R) and beyond fe * R.
            let r_deg_max = options.degradation.fe * radius;
            ray_dist.mapv(|r| {
                if r > radius && r <= r_deg_max {
                    1.0
                } else {
                    0.0
                }
            })
        }
    };
    raw_thickness.mapv_inplace(|t| t.max(0.0));
    let raw_ejecta_volume = face_volume(raw_thickness.view(), region.face_area);
    let initial_factor = compute_conservation_factor(
        model,
        w_conserve,
        initial_excavated_volume,
        raw_ejecta_volume,
    );

    // 4. Pre-crater burial softening and distal secondary-crater diffusion on the pre-impact surface.
    // Evaluate elevation diffusion into a working copy first so we can verify excavation on the diffused
    // terrain before mutating `state` (and avoid redundant node re-interpolation on flat terrain).
    check_cancelled(cancel)?;
    let reg = options.regolith_sources;
    let mut topology: Option<DiffusionTopology> = None;
    let need_transfers = state.composition.is_some() && options.composition_config.is_some();

    let burial: Array1<f64> = Array1::from_shape_fn(nf, |f| {
        if ray_dist[f] > radius {
            model.burial_degradation(
                raw_thickness[f] * initial_factor,
                options.ejecta_soften_factor,
            )
        } else {
            0.0
        }
    });
    if burial.iter().any(|&k| k < 0.0) {
        return Err(crate::CratermakerError::InvalidInput(
            "kdiff must be greater than 0.0".to_string(),
        ));
    }
    let k_degradation = model.degradation(&options.degradation);
    let degradation: Array1<f64> = degradation_intensity.mapv(|i| k_degradation * i);
    if degradation.iter().any(|&k| k < 0.0) {
        return Err(crate::CratermakerError::InvalidInput(
            "kdiff must be greater than 0.0".to_string(),
        ));
    }

    let mut diffused_face = state.face_elevation.clone();
    let mut elevation_diffused = false;
    let burial_step = if burial.iter().any(|&k| k > 0.0) {
        let (delta, transfers) = {
            let view = region.kernel_view(diffused_face.view());
            apply_diffusion_with_topology_cancellable(
                burial.view(),
                diffused_face.view(),
                &view,
                options.diffusion_model,
                &mut topology,
                need_transfers,
                cancel,
            )?
        };
        if delta.iter().any(|&d| d != 0.0) {
            diffused_face += &delta;
            elevation_diffused = true;
        }
        Some((delta, transfers))
    } else {
        None
    };

    let deg_step = if degradation.iter().any(|&k| k > 0.0) {
        let (delta, transfers) = {
            let view = region.kernel_view(diffused_face.view());
            apply_diffusion_with_topology_cancellable(
                degradation.view(),
                diffused_face.view(),
                &view,
                options.diffusion_model,
                &mut topology,
                need_transfers,
                cancel,
            )?
        };
        if delta.iter().any(|&d| d != 0.0) {
            diffused_face += &delta;
            elevation_diffused = true;
        }
        Some((delta, transfers))
    } else {
        None
    };

    // Recompute the crater cavity relative to the diffused pre-impact surface whenever diffusion
    // altered the topography, reusing `face_crater_delta` without re-evaluating `profile_on_region`.
    let (mut elevation_change, excavated_volume, final_plane, diffused_node_cache) =
        if elevation_diffused {
            let (post_plane, interp_nodes) = fit_crater_reference_plane(
                region,
                diffused_face.view(),
                None,
                radius,
                reference_radius,
            )?;
            let change = compute_crater_elevation_change(
                model,
                region,
                post_plane,
                region.face_distance,
                face_bearing_rad.view(),
                region.face_proj_x,
                region.face_proj_y,
                diffused_face.view(),
                face_crater_delta.as_ref().map(|a| a.view()),
                cancel,
            )?;
            let exc_vol = face_volume(change.view(), region.face_area);
            if w_conserve >= 0.5 && (exc_vol.is_nan() || exc_vol >= 0.0) {
                return Ok(FormCraterOutcome {
                    excavated_volume: exc_vol,
                    conservation_factor: None,
                });
            }
            state.face_elevation = diffused_face;
            (change, exc_vol, post_plane, interp_nodes)
        } else {
            (
                initial_face_change,
                initial_excavated_volume,
                initial_plane,
                None,
            )
        };

    // Commit pre-crater diffusion regolith and lateral composition transport.
    if let Some((ref delta, ref transfers)) = burial_step {
        if let (Some(cols), Some(cfg)) = (
            state.composition.as_deref_mut(),
            options.composition_config.as_ref(),
        ) {
            apply_lateral_transport(cols, region.face_area, transfers, cfg);
        }
        if reg.diffusion {
            state
                .regolith_thickness
                .zip_mut_with(delta, |r, &d| *r = (*r + d).max(0.0));
        }
    }
    if let Some((ref delta, ref transfers)) = deg_step {
        if let (Some(cols), Some(cfg)) = (
            state.composition.as_deref_mut(),
            options.composition_config.as_ref(),
        ) {
            apply_lateral_transport(cols, region.face_area, transfers, cfg);
        }
        if reg.diffusion {
            state
                .regolith_thickness
                .zip_mut_with(delta, |r, &d| *r = (*r + d).max(0.0));
        }
    }

    // 5. Excavate pre-existing regolith down to the crater cavity depth, apply any breccia lens,
    // and scale & deposit the ejecta blanket so net volume is conserved on the diffused surface.
    for f in 0..nf {
        if elevation_change[f] < 0.0 {
            state.regolith_thickness[f] =
                (state.regolith_thickness[f] + elevation_change[f]).max(0.0);
        }
    }
    let breccia_arr = if reg.breccia_lens {
        let breccia = model.breccia_lens(region.face_distance, face_bearing_rad.view());
        for f in 0..nf {
            state.regolith_thickness[f] = state.regolith_thickness[f].max(breccia[f]);
        }
        Some(breccia)
    } else {
        None
    };

    let factor =
        compute_conservation_factor(model, w_conserve, excavated_volume, raw_ejecta_volume);
    let mut thickness = raw_thickness;
    thickness.mapv_inplace(|t| t * factor);
    if reg.ejecta {
        state.regolith_thickness += &thickness;
    }

    // 5b. Subsurface composition transport (excavate cavity, uplift structural rim, deposit breccia + ejecta)
    check_cancelled(cancel)?;
    if let (Some(cols), Some(cfg)) = (
        state.composition.as_deref_mut(),
        options.composition_config.as_ref(),
    ) {
        apply_crater_transport(
            cols,
            region.face_distance,
            region.face_bearing,
            region.face_area,
            elevation_change.view(),
            breccia_arr.as_ref().map(|b| b.view()),
            thickness.view(),
            cfg,
            options.crater_event,
        );

        // 5c. Syn-depositional ballistic sedimentation (Oberbeck, 1975; Morrison & Oberbeck, 1975;
        // Petro & Pieters, 2006) & stochastic Minton et al. (2019) -> Costello et al. (2018, 2020)
        // secondary-crater Poisson overturning beneath newly deposited ejecta and rays.
        if cfg.secondary_mixing_factor > 0.0 {
            let g_eff = options
                .crater_event
                .map(|ev| ev.effective_gravity())
                .unwrap_or(crate::target::LUNAR_SURFACE_GRAVITY);
            // Default `secondary_mixing_factor = 0.1` corresponds to 1.0x nominal Minton-Costello secondary rate
            let sec_scale =
                (cfg.secondary_mixing_factor / DEFAULT_SECONDARY_MIXING_FACTOR).max(0.0);
            let primary_diam = 2.0 * radius;
            let seed_base = options.ray_seed.unwrap_or(0) ^ radius.to_bits();
            let sec_sampler = PreparedSecondarySampler::new(
                primary_diam,
                sec_scale,
                cfg.min_layer_thickness,
                &cfg.secondary_mixing_params,
            );
            let mut mix_pop_buf = vec![0.0_f64; cfg.n_materials];
            let mut mix_pop_ages: Vec<(u32, f64)> = Vec::new();
            let mut mix_age_scratch: Vec<(u32, f64)> = Vec::new();
            let mut mix_norm_ages: Vec<AgeEntry> = Vec::new();
            for f in 0..nf {
                let dist = region.face_distance[f];
                if dist <= radius {
                    continue;
                }
                let col = &mut cols[f];
                if col.layers.is_empty()
                    && (col.basement_fragmented - 1.0).abs() <= cfg.merge_tolerance
                {
                    continue;
                }
                let et = thickness[f];
                let kd = degradation[f];
                let z_bs = if et > 0.0 {
                    oberbeck_mixing_ratio(dist, g_eff) * et
                } else {
                    0.0
                };
                let z_sec = if kd > 0.0
                    && let Some(ref sampler) = sec_sampler
                {
                    let max_possible = et + z_bs.max(sampler.z_max);
                    if let Some(top) = col.layers.last()
                        && top.thickness >= max_possible
                        && (top.fragmented_fraction - 1.0).abs() <= cfg.merge_tolerance
                    {
                        continue;
                    }
                    sampler.sample(kd, seed_base, f)
                } else {
                    0.0
                };
                let z_sub = z_bs.max(z_sec);
                if z_sub > 0.0 {
                    col.mix_top_with_scratch(
                        et + z_sub,
                        cfg.n_materials,
                        cfg.merge_tolerance,
                        cfg.min_layer_thickness,
                        cfg.max_layers_per_face,
                        &mut mix_pop_buf,
                        &mut mix_pop_ages,
                        &mut mix_age_scratch,
                        &mut mix_norm_ages,
                    );
                }
            }
        }
    }

    elevation_change += &thickness;
    let conservation_factor = Some(factor);

    let peak_opt = model.central_peak();
    let has_peak = peak_opt.is_some();
    let has_collapse = options.critical_slope.is_some();

    // When neither central peak nor slope collapse will overwrite `node_elevation` from faces,
    // evaluate the analytical node elevation change once here (interpolating post-diffusion nodes first
    // if pre-crater diffusion altered `state.face_elevation`).
    if !has_peak && !has_collapse && nn > 0 {
        let node_bearing_rad = region.node_bearing.mapv(f64::to_radians);
        let (node_crater_delta, mut node_raw_ej) = if model.is_additive_profile() {
            let (ncd, ned) = model.crater_and_ejecta_deltas_on_region(
                region,
                region.node_distance,
                node_bearing_rad.view(),
            )?;
            (Some(ncd), ned)
        } else {
            let zeros_nn = Array1::<f64>::zeros(nn);
            let ned = model.profile_on_region(
                region,
                region.node_distance,
                node_bearing_rad.view(),
                zeros_nn.view(),
                false,
                true,
            )?;
            (None, ned)
        };
        // Evaluate ballistic ejecta and ray warping on the pre-impact node surface, matching faces.
        let node_warped = warp_ejecta_and_ray_distances(
            model,
            region,
            initial_plane,
            region.node_distance,
            node_bearing_rad.view(),
            region.node_proj_x,
            region.node_proj_y,
            state.node_elevation.view(),
            options.scaling_mu,
            &mut node_raw_ej,
        )?;
        if let Some(seed) = options.ray_seed {
            let node_ray_dist = node_warped
                .distance
                .as_ref()
                .map_or_else(|| region.node_distance, |w| w.view());
            let node_flat_bearing = node_warped.bearing.as_ref().unwrap_or(&node_bearing_rad);
            let node_ray_bearing = if options.ray_rotation != 0.0 {
                node_flat_bearing
                    .mapv(|b| (b - options.ray_rotation).rem_euclid(std::f64::consts::TAU))
            } else {
                node_flat_bearing.clone()
            };
            let (node_ej_int, _) = model.ray_patterns(
                node_ray_dist,
                node_ray_bearing.view(),
                seed,
                options.degradation.fe,
                &options.ray,
            )?;
            node_raw_ej *= &node_ej_int;
        }
        if elevation_diffused {
            state.node_elevation = match diffused_node_cache {
                Some(nd) => nd,
                None => {
                    let view = region.kernel_view(state.face_elevation.view());
                    interpolate_node_elevation_from_faces(&view)?
                }
            };
        }
        let node_crater_change = compute_crater_elevation_change(
            model,
            region,
            final_plane,
            region.node_distance,
            node_bearing_rad.view(),
            region.node_proj_x,
            region.node_proj_y,
            state.node_elevation.view(),
            node_crater_delta.as_ref().map(|a| a.view()),
            cancel,
        )?;
        for j in 0..nn {
            state.node_elevation[j] += node_crater_change[j] + node_raw_ej[j].max(0.0) * factor;
        }
    }

    // 6. Add the crater and ejecta to the face surface
    state.face_elevation += &elevation_change;

    // 7. Central peak or peak ring.
    if let Some(peak) = peak_opt {
        let change = central_peak(region, &peak, &PeakModel::default())?;
        if let (Some(cols), Some(cfg)) = (
            state.composition.as_deref_mut(),
            options.composition_config.as_ref(),
        ) {
            apply_structural_deformation(cols, region.face_area, change.view(), cfg);
        }
        state.face_elevation += &change;
        if !has_collapse {
            state.node_elevation = {
                let view = region.kernel_view(state.face_elevation.view());
                interpolate_node_elevation_from_faces(&view)?
            };
        }
    }

    // 7b. Coherent interior impact melt sheet ponded in the lowest contours of the crater floor
    // on top of the floor breccia lens (for `model="impact_melt"` rules).
    if let (Some(cols), Some(cfg)) = (
        state.composition.as_deref_mut(),
        options.composition_config.as_ref(),
    ) {
        let melt_faces = apply_interior_melt_sheet(
            cols,
            region.face_distance,
            region.face_area,
            state.face_elevation.view(),
            cfg,
            options.crater_event,
        );
        for f in melt_faces {
            state.regolith_thickness[f] = cols[f].regolith_thickness(DEFAULT_REGOLITH_THRESHOLD);
        }
    }

    // 8. Slope collapse
    check_cancelled(cancel)?;
    if let Some(critical_slope) = options.critical_slope {
        if let (Some(cols), Some(cfg)) = (
            state.composition.as_deref_mut(),
            options.composition_config.as_ref(),
        ) {
            let (delta, transfers) = {
                let view = region.kernel_view(state.face_elevation.view());
                slope_collapse_with_topology_cancellable(
                    critical_slope,
                    &view,
                    &mut topology,
                    true,
                    cancel,
                )?
            };
            apply_lateral_transport(cols, region.face_area, &transfers, cfg);
            apply_face_change(region, state, &delta, reg.slope_collapse);
        } else {
            let (delta, _) = {
                let view = region.kernel_view(state.face_elevation.view());
                slope_collapse_with_topology_cancellable(
                    critical_slope,
                    &view,
                    &mut topology,
                    false,
                    cancel,
                )?
            };
            apply_face_change(region, state, &delta, reg.slope_collapse);
        }
    }

    // 9. Sync local region regolith_thickness directly from the updated composition columns.
    if let Some(cols) = state.composition.as_deref() {
        for (reg_f, col) in state
            .regolith_thickness
            .iter_mut()
            .zip(cols.iter())
            .take(nf)
        {
            *reg_f = col.regolith_thickness(DEFAULT_REGOLITH_THRESHOLD);
        }
    }

    Ok(FormCraterOutcome {
        excavated_volume,
        conservation_factor,
    })
}

/// Adds a face elevation change, re-interpolates the node elevations, and optionally adds net positive
/// elevation changes to `regolith_thickness` after a diffusion or slope-collapse step.
fn apply_face_change(
    region: &CraterRegionView<'_>,
    state: &mut CraterSurfaceState,
    delta: &Array1<f64>,
    track_regolith: bool,
) {
    state.face_elevation += delta;
    state.node_elevation = {
        let view = region.kernel_view(state.face_elevation.view());
        interpolate_node_elevation_from_faces(&view).expect("interpolation does not fail")
    };
    if track_regolith {
        state
            .regolith_thickness
            .zip_mut_with(delta, |r, &d| *r = (*r + d).max(0.0));
    }
}

/// Volume of a face elevation change: the sum of each face's elevation change times its area.
fn face_volume(elevation: ArrayView1<'_, f64>, face_area: ArrayView1<'_, f64>) -> f64 {
    elevation.dot(&face_area)
}

/// Converts global `i64` indices to `usize`, checking that each is within `[0, n_total)`.
fn checked_indices(
    indices: ArrayView1<'_, i64>,
    n_total: usize,
    what: &str,
) -> crate::Result<Vec<usize>> {
    indices
        .iter()
        .map(|&i| {
            if i >= 0 && (i as usize) < n_total {
                Ok(i as usize)
            } else {
                Err(crate::CratermakerError::IndexOutOfBounds(format!(
                    "{what} index {i} is out of range [0, {n_total})"
                )))
            }
        })
        .collect()
}

thread_local! {
    /// Reusable marks over global face or node indices for the overlap check. Always left all-false between uses.
    static OVERLAP_MARKS: std::cell::RefCell<Vec<bool>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// Checks that no index appears in more than one of the lists.
fn check_disjoint(lists: &[Vec<usize>], n_total: usize, what: &str) -> crate::Result<()> {
    if lists.len() < 2 {
        return Ok(());
    }
    OVERLAP_MARKS.with(|cell| {
        let mut marks = cell.borrow_mut();
        if marks.len() < n_total {
            marks.resize(n_total, false);
        }
        let mut overlap = None;
        'outer: for (k, list) in lists.iter().enumerate() {
            for &i in list {
                if marks[i] {
                    overlap = Some((k, i));
                    break 'outer;
                }
                marks[i] = true;
            }
        }
        for list in lists {
            for &i in list {
                marks[i] = false;
            }
        }
        match overlap {
            Some((k, i)) => Err(crate::CratermakerError::InvalidInput(format!(
                "the regions of the craters in a batch must not overlap, but {what} {i} of crater {k} belongs to an earlier crater"
            ))),
            None => Ok(()),
        }
    })
}

/// Parses an optional map of regolith source flags into [`RegolithSources`].
pub fn parse_regolith_sources(
    sources: Option<&std::collections::HashMap<String, bool>>,
) -> crate::Result<RegolithSources> {
    let mut out = RegolithSources::default();
    if let Some(map) = sources {
        for (key, &value) in map {
            match key.as_str() {
                "ejecta" => out.ejecta = value,
                "breccia_lens" => out.breccia_lens = value,
                "diffusion" => out.diffusion = value,
                "slope_collapse" => out.slope_collapse = value,
                other => {
                    return Err(crate::CratermakerError::InvalidInput(format!(
                        "Unknown regolith source '{other}'. Valid sources are: ejecta, breccia_lens, diffusion, slope_collapse"
                    )));
                }
            }
        }
    }
    Ok(out)
}

/// Forms a batch of craters with non-overlapping regions in parallel via Rayon, updating the global
/// surface arrays and optional subsurface [`crate::subsurface::CompositionStack`] in place.
#[allow(clippy::too_many_arguments)]
pub fn form_craters_batch<P: CraterProfile>(
    models: &[P],
    views: &[CraterRegionView<'_>],
    face_indices: &[ArrayView1<'_, i64>],
    node_indices: &[ArrayView1<'_, i64>],
    ray_seeds: &[Option<u64>],
    ray_rotations: Option<&[f64]>,
    face_global: &mut [f64],
    node_global: &mut [f64],
    regolith_global: &mut [f64],
    conserve_volume: bool,
    critical_slope: Option<f64>,
    regolith_sources: RegolithSources,
    composition: Option<&mut crate::subsurface::CompositionStack>,
    crater_events: Option<&[CraterEventInfo]>,
    degradation: Option<DegradationParams>,
    ray: Option<RayParams>,
    ejecta_soften_factor: Option<f64>,
    diffusion_model: Option<DiffusionModel>,
) -> crate::Result<Vec<(f64, Option<f64>)>> {
    form_craters_batch_cancellable(
        models,
        views,
        face_indices,
        node_indices,
        ray_seeds,
        ray_rotations,
        face_global,
        node_global,
        regolith_global,
        conserve_volume,
        critical_slope,
        regolith_sources,
        composition,
        crater_events,
        degradation,
        ray,
        ejecta_soften_factor,
        diffusion_model,
        None,
        None,
    )
}

/// Cancellable variant of [`form_craters_batch`]. When `cancel` is `Some` and triggers mid-batch,
/// all global surface arrays and `composition` columns remain completely untouched.
#[allow(clippy::too_many_arguments)]
pub fn form_craters_batch_cancellable<P: CraterProfile>(
    models: &[P],
    views: &[CraterRegionView<'_>],
    face_indices: &[ArrayView1<'_, i64>],
    node_indices: &[ArrayView1<'_, i64>],
    ray_seeds: &[Option<u64>],
    ray_rotations: Option<&[f64]>,
    face_global: &mut [f64],
    node_global: &mut [f64],
    regolith_global: &mut [f64],
    conserve_volume: bool,
    critical_slope: Option<f64>,
    regolith_sources: RegolithSources,
    mut composition: Option<&mut crate::subsurface::CompositionStack>,
    crater_events: Option<&[CraterEventInfo]>,
    degradation: Option<DegradationParams>,
    ray: Option<RayParams>,
    ejecta_soften_factor: Option<f64>,
    diffusion_model: Option<DiffusionModel>,
    scaling_mu: Option<f64>,
    cancel: Option<&AtomicBool>,
) -> crate::Result<Vec<(f64, Option<f64>)>> {
    use rayon::prelude::*;

    check_cancelled(cancel)?;
    let n = models.len();
    if views.len() != n
        || face_indices.len() != n
        || node_indices.len() != n
        || ray_seeds.len() != n
    {
        return Err(crate::CratermakerError::DimensionMismatch(
            "craters, regions, face_indices, node_indices, and ray_seeds must all have the same length"
                .to_string(),
        ));
    }
    if regolith_global.len() != face_global.len() {
        return Err(crate::CratermakerError::DimensionMismatch(
            "regolith_thickness must have one value per face".to_string(),
        ));
    }

    let faces: Vec<Vec<usize>> = face_indices
        .iter()
        .map(|&idx| checked_indices(idx, face_global.len(), "face"))
        .collect::<crate::Result<_>>()?;
    let nodes: Vec<Vec<usize>> = node_indices
        .iter()
        .map(|&idx| checked_indices(idx, node_global.len(), "node"))
        .collect::<crate::Result<_>>()?;
    check_disjoint(&faces, face_global.len(), "face")?;
    check_disjoint(&nodes, node_global.len(), "node")?;

    let comp_cfg = if let Some(ref comp) = composition {
        if comp.n_face != face_global.len() {
            return Err(crate::CratermakerError::DimensionMismatch(format!(
                "CompositionStack n_face ({}) does not match surface n_face ({})",
                comp.n_face,
                face_global.len()
            )));
        }
        Some(comp.transport_config())
    } else {
        None
    };

    let deg_params = degradation.unwrap_or_default();
    deg_params.validate()?;
    let ray_params = ray.unwrap_or_default();
    ray_params.validate()?;
    let soften = ejecta_soften_factor.unwrap_or(DEFAULT_EJECTA_SOFTEN_FACTOR);
    if !(soften.is_finite() && soften >= 0.0) {
        return Err(crate::CratermakerError::InvalidInput(
            "ejecta_soften_factor must be finite and non-negative".into(),
        ));
    }
    let mu_val = scaling_mu
        .filter(|&m| m.is_finite() && m > 0.0)
        .unwrap_or(DEFAULT_BALLISTIC_MU);
    let options: Vec<FormCraterOptions> = ray_seeds
        .iter()
        .enumerate()
        .map(|(k, &ray_seed)| FormCraterOptions {
            conserve_volume,
            ray_seed,
            ray_rotation: ray_rotations.and_then(|v| v.get(k).copied()).unwrap_or(0.0),
            degradation: deg_params,
            ray: ray_params,
            ejecta_soften_factor: soften,
            critical_slope,
            diffusion_model: diffusion_model.unwrap_or_default(),
            regolith_sources,
            composition_config: comp_cfg.clone(),
            crater_event: crater_events.and_then(|evs| evs.get(k).copied()),
            scaling_mu: mu_val,
        })
        .collect();

    // When `cancel` is `None`, move `FaceColumn`s in-place with an RAII guard for zero-copy safety.
    // When `cancel` is `Some`, clone local `FaceColumn`s so a mid-batch cancellation leaves `composition` untouched.
    let clone_cols = cancel.is_some();

    struct BatchStateGuard<'a> {
        composition: Option<&'a mut crate::subsurface::composition::CompositionStack>,
        faces: &'a [Vec<usize>],
        states: Vec<CraterSurfaceState>,
        restore_on_drop: bool,
    }

    impl Drop for BatchStateGuard<'_> {
        fn drop(&mut self) {
            if !self.restore_on_drop {
                return;
            }
            if let Some(comp) = self.composition.as_deref_mut() {
                for (state, f) in self.states.iter_mut().zip(self.faces.iter()) {
                    if let Some(mut local_cols) = state.composition.take() {
                        for (g, col) in f.iter().copied().zip(local_cols.drain(..)) {
                            comp.columns[g] = col;
                        }
                    }
                }
            }
        }
    }

    let states: Vec<CraterSurfaceState> = faces
        .iter()
        .zip(nodes.iter())
        .map(|(f, nd)| {
            let local_cols = composition.as_deref_mut().map(|comp| {
                if clone_cols {
                    f.iter()
                        .map(|&g| comp.columns[g].clone())
                        .collect::<Vec<FaceColumn>>()
                } else {
                    f.iter()
                        .map(|&g| std::mem::replace(&mut comp.columns[g], FaceColumn::new(0)))
                        .collect::<Vec<FaceColumn>>()
                }
            });
            CraterSurfaceState {
                face_elevation: Array1::from_iter(f.iter().map(|&i| face_global[i])),
                node_elevation: Array1::from_iter(nd.iter().map(|&i| node_global[i])),
                regolith_thickness: Array1::from_iter(f.iter().map(|&i| regolith_global[i])),
                composition: local_cols,
            }
        })
        .collect();

    let mut guard = BatchStateGuard {
        composition,
        faces: &faces,
        states,
        restore_on_drop: !clone_cols,
    };

    let total_batch_faces: usize = faces.iter().map(Vec::len).sum();
    let outcomes = if n <= 1 || (n <= 4 && total_batch_faces < 512) {
        guard
            .states
            .iter_mut()
            .enumerate()
            .map(|(k, state)| {
                form_crater_cancellable(&models[k], &views[k], state, &options[k], cancel)
            })
            .collect::<crate::Result<Vec<_>>>()?
    } else {
        guard
            .states
            .par_iter_mut()
            .enumerate()
            .map(|(k, state)| {
                form_crater_cancellable(&models[k], &views[k], state, &options[k], cancel)
            })
            .collect::<crate::Result<Vec<_>>>()?
    };

    if clone_cols && let Some(comp) = guard.composition.as_deref_mut() {
        for (state, f) in guard.states.iter_mut().zip(faces.iter()) {
            if let Some(mut local_cols) = state.composition.take() {
                for (g, col) in f.iter().copied().zip(local_cols.drain(..)) {
                    comp.columns[g] = col;
                }
            }
        }
    }

    for ((state, f), nd) in guard.states.iter_mut().zip(faces.iter()).zip(nodes.iter()) {
        for (i, &g) in f.iter().enumerate() {
            face_global[g] = state.face_elevation[i];
            regolith_global[g] = state.regolith_thickness[i];
        }
        for (i, &g) in nd.iter().enumerate() {
            node_global[g] = state.node_elevation[i];
        }
    }
    drop(guard);

    Ok(outcomes
        .iter()
        .map(|o| (o.excavated_volume, o.conservation_factor))
        .collect())
}

/// Build per-crater [`CraterEventInfo`] records for subsurface material/melt/age transport.
#[allow(clippy::too_many_arguments)]
pub fn build_crater_event_infos(
    craters: &[BasicMoonCrater],
    crater_ages: Option<&[Option<f64>]>,
    crater_melt_fractions: Option<&[f64]>,
    crater_projectile_diameters: Option<&[f64]>,
    crater_impact_velocities: Option<&[f64]>,
    gravity: Option<f64>,
    crater_distances_from_local: Option<&[Option<f64>]>,
    crater_names: Option<&[Option<String>]>,
) -> Vec<CraterEventInfo> {
    let g_val = gravity.unwrap_or(crate::target::LUNAR_SURFACE_GRAVITY);
    craters
        .iter()
        .enumerate()
        .map(|(k, c)| CraterEventInfo {
            radius: c.radius,
            transient_radius: c.transient_radius.unwrap_or(0.0),
            age_ma: crater_ages.and_then(|v| v.get(k).copied().flatten()),
            melt_fraction: crater_melt_fractions
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            projectile_diameter: crater_projectile_diameters
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            impact_velocity: crater_impact_velocities
                .and_then(|v| v.get(k).copied())
                .unwrap_or(0.0),
            gravity: g_val,
            distance_from_local: crater_distances_from_local
                .and_then(|v| v.get(k).copied().flatten()),
            crater_name_hash: crater_names
                .and_then(|v| v.get(k))
                .and_then(|opt| opt.as_deref())
                .filter(|s| !s.trim().is_empty())
                .map(crate::subsurface::hash_crater_name),
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::morphology::basicmoon::{VALID_DIAMETER_MAX, VALID_DIAMETER_MIN};
    use crate::morphology::morphometry::{
        MorphometryOverrides, MorphometrySettings, sample_basicmoon_morphometry,
    };
    use crate::scaling::LUNAR_TRANSITION_DIAMETER;
    use crate::surface::grid::{INT_FILL_VALUE, SurfaceGrid};
    use crate::surface::meshgen::build_icosphere_voronoi;
    use crate::surface::{compute_distances_and_bearings, compute_edge_distances};

    #[test]
    fn form_crater_excavates_bowl_and_conserves_volume() {
        let body_r = 300.0e3;
        let ico = build_icosphere_voronoi(3, INT_FILL_VALUE);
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

        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            grid.face_lon.view(),
            grid.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            grid.node_lon.view(),
            grid.node_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = (fd.unwrap(), fb.unwrap(), fpx.unwrap(), fpy.unwrap());
        let (nd, nb, npx, npy) = (nd.unwrap(), nb.unwrap(), npx.unwrap(), npy.unwrap());

        let region = CraterRegionView {
            face_area: face_area.view(),
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: edge_length.view(),
            edge_face_distance: edge_face_distance.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            face_node_connectivity: grid.face_node_connectivity.view(),
            face_face_connectivity: grid.face_face_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
        };

        let diameter = 150.0e3;
        let settings = MorphometrySettings {
            valid_d_min: VALID_DIAMETER_MIN,
            valid_d_max: VALID_DIAMETER_MAX,
            compute_nominal: true,
            conserve_volume: true,
            peak_in_profile: false,
            ejecta_truncation: 20.0,
            transition_diameter: LUNAR_TRANSITION_DIAMETER,
        };
        let m = sample_basicmoon_morphometry(
            diameter,
            "simple",
            &settings,
            &MorphometryOverrides::default(),
            0,
        );
        let mut crater = m.crater(diameter, "simple");
        crater.transient_radius = Some(0.42 * diameter);

        let mut state = CraterSurfaceState {
            face_elevation: Array1::zeros(grid.n_face),
            node_elevation: Array1::zeros(grid.n_node),
            regolith_thickness: Array1::zeros(grid.n_face),
            composition: None,
        };
        let options = FormCraterOptions {
            conserve_volume: true,
            ray_seed: Some(7),
            ray_rotation: 0.0,
            degradation: DegradationParams::default(),
            ray: RayParams::default(),
            ejecta_soften_factor: DEFAULT_EJECTA_SOFTEN_FACTOR,
            critical_slope: Some(40.0_f64.to_radians().tan()),
            diffusion_model: DiffusionModel::default(),
            regolith_sources: RegolithSources::default(),
            composition_config: None,
            crater_event: None,
            scaling_mu: DEFAULT_BALLISTIC_MU,
        };

        let outcome = form_crater(
            &BasicMoonModel { crater: &crater },
            &region,
            &mut state,
            &options,
        )
        .unwrap();
        assert!(outcome.excavated_volume < 0.0);
        assert!(outcome.conservation_factor.unwrap() > 0.0);

        let net_vol: f64 = (&state.face_elevation * &face_area).sum();
        assert!(net_vol.abs() < 1e-6 * outcome.excavated_volume.abs());

        let min_elev = state
            .face_elevation
            .iter()
            .copied()
            .fold(f64::INFINITY, f64::min);
        let max_elev = state
            .face_elevation
            .iter()
            .copied()
            .fold(f64::NEG_INFINITY, f64::max);
        assert!(min_elev < -100.0 && max_elev > 0.0);
    }

    #[test]
    fn form_crater_on_rough_terrain_leaves_no_diffusion_ghost_and_conserves_volume() {
        let body_r = 300.0e3;
        let ico = build_icosphere_voronoi(4, INT_FILL_VALUE);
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

        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            grid.face_lon.view(),
            grid.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            grid.node_lon.view(),
            grid.node_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = (fd.unwrap(), fb.unwrap(), fpx.unwrap(), fpy.unwrap());
        let (nd, nb, npx, npy) = (nd.unwrap(), nb.unwrap(), npx.unwrap(), npy.unwrap());

        let region = CraterRegionView {
            face_area: face_area.view(),
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: edge_length.view(),
            edge_face_distance: edge_face_distance.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            face_node_connectivity: grid.face_node_connectivity.view(),
            face_face_connectivity: grid.face_face_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
        };

        let diameter = 200.0e3;
        let radius = 0.5 * diameter;
        let crater = BasicMoonCrater {
            diameter,
            radius,
            transient_radius: Some(0.4 * diameter),
            floor_elevation: -4000.0,
            floor_radius: 50.0e3,
            wall_curvature: 0.3,
            floor_blend: 0.0,
            rim_width: 15.0e3,
            rim_height: 1500.0,
            frac_ejrim: 0.3,
            ejprofile: -3.0,
            peak_height: 0.0,
            peak_width: 0.0,
            peak_ring_radius: 0.0,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            peak_seed: 0,
            floor_tilt: 0.0,
            floor_tilt_bearing: 0.0,
            level_floor: true,
            scarp_radius: 0.0,
            scarp_height: 0.0,
            scarp_width: 0.0,
        };

        // High-amplitude localized roughness both inside the future flat floor (r < 40 km)
        // and outside the rim (r > 100 km), plus strong distal degradation diffusivity.
        let init_face = Array1::from_shape_fn(grid.n_face, |i| {
            if fd[i] < 40.0e3 || (fd[i] > 120.0e3 && fd[i] < 220.0e3) {
                if i % 2 == 0 { 800.0 } else { -800.0 }
            } else {
                0.0
            }
        });
        let init_node = {
            let view = region.kernel_view(init_face.view());
            interpolate_node_elevation_from_faces(&view).unwrap()
        };
        let init_vol: f64 = (&init_face * &face_area).sum();

        let mut deg = DegradationParams::with_fe(2.5);
        deg.kd1 = Some(2.0e4);

        for ray_seed in [None, Some(42)] {
            let mut state = CraterSurfaceState {
                face_elevation: init_face.clone(),
                node_elevation: init_node.clone(),
                regolith_thickness: Array1::zeros(grid.n_face),
                composition: None,
            };
            let options = FormCraterOptions {
                conserve_volume: true,
                ray_seed,
                ray_rotation: 0.0,
                degradation: deg,
                ray: RayParams::default(),
                ejecta_soften_factor: DEFAULT_EJECTA_SOFTEN_FACTOR,
                critical_slope: None,
                diffusion_model: DiffusionModel::default(),
                regolith_sources: RegolithSources::default(),
                composition_config: None,
                crater_event: None,
                scaling_mu: DEFAULT_BALLISTIC_MU,
            };
            let outcome = form_crater(
                &BasicMoonModel { crater: &crater },
                &region,
                &mut state,
                &options,
            )
            .unwrap();
            assert!(outcome.conservation_factor.is_some());

            // 1. Exact volume conservation on rough terrain.
            let final_vol: f64 = (&state.face_elevation * &face_area).sum();
            assert!(
                (final_vol - init_vol).abs() < 1e-6 * outcome.excavated_volume.abs(),
                "ray_seed={ray_seed:?}: volume drift {} vs {}",
                (final_vol - init_vol).abs(),
                outcome.excavated_volume.abs()
            );

            // 2. Flat floor (r <= 40 km, floor_blend = 0, floor_tilt = 0, peak_height = 0) must be
            // completely smooth with zero +-800 m ghost residual from pre-impact bumps or diffusion.
            let floor_vals: Vec<f64> = (0..grid.n_face)
                .filter(|&i| fd[i] < 40.0e3)
                .map(|i| state.face_elevation[i])
                .collect();
            assert!(!floor_vals.is_empty());
            let f_min = floor_vals.iter().copied().fold(f64::INFINITY, f64::min);
            let f_max = floor_vals.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            assert!(
                (f_max - f_min) < 1e-6,
                "ray_seed={ray_seed:?}: floor spread {} (min={f_min}, max={f_max})",
                f_max - f_min
            );
        }
    }

    #[test]
    fn form_crater_without_rays_limits_degradation_to_fe_annulus() {
        let body_r = 300.0e3;
        let ico = build_icosphere_voronoi(4, INT_FILL_VALUE);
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

        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            grid.face_lon.view(),
            grid.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            grid.node_lon.view(),
            grid.node_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = (fd.unwrap(), fb.unwrap(), fpx.unwrap(), fpy.unwrap());
        let (nd, nb, npx, npy) = (nd.unwrap(), nb.unwrap(), npx.unwrap(), npy.unwrap());

        let region = CraterRegionView {
            face_area: face_area.view(),
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: edge_length.view(),
            edge_face_distance: edge_face_distance.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            face_node_connectivity: grid.face_node_connectivity.view(),
            face_face_connectivity: grid.face_face_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
        };

        let diameter = 120.0e3;
        let radius = 0.5 * diameter; // 60 km
        let crater = BasicMoonCrater {
            diameter,
            radius,
            transient_radius: Some(0.4 * diameter),
            floor_elevation: -3000.0,
            floor_radius: 20.0e3,
            wall_curvature: 0.3,
            floor_blend: 0.2,
            rim_width: 8.0e3,
            rim_height: 0.0, // zero ejecta so only distal degradation acts outside the rim
            frac_ejrim: 0.0,
            ejprofile: -3.0,
            peak_height: 0.0,
            peak_width: 0.0,
            peak_ring_radius: 0.0,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            peak_seed: 0,
            floor_tilt: 0.0,
            floor_tilt_bearing: 0.0,
            level_floor: true,
            scarp_radius: 0.0,
            scarp_height: 0.0,
            scarp_width: 0.0,
        };

        // Place roughness both inside the fe=2.0 annulus (90..110 km) and well outside fe*R=120 km (300..500 km).
        let init_face = Array1::from_shape_fn(grid.n_face, |i| {
            if (fd[i] > 90.0e3 && fd[i] < 110.0e3) || (fd[i] > 300.0e3 && fd[i] < 500.0e3) {
                if i % 2 == 0 { 500.0 } else { -500.0 }
            } else {
                0.0
            }
        });
        let init_node = {
            let view = region.kernel_view(init_face.view());
            interpolate_node_elevation_from_faces(&view).unwrap()
        };

        let mut deg = DegradationParams::with_fe(2.0);
        deg.kd1 = Some(2.0e4);

        let mut state = CraterSurfaceState {
            face_elevation: init_face.clone(),
            node_elevation: init_node,
            regolith_thickness: Array1::zeros(grid.n_face),
            composition: None,
        };
        let options = FormCraterOptions {
            conserve_volume: false,
            ray_seed: None,
            ray_rotation: 0.0,
            degradation: deg,
            ray: RayParams::default(),
            ejecta_soften_factor: 0.0,
            critical_slope: None,
            diffusion_model: DiffusionModel::default(),
            regolith_sources: RegolithSources::default(),
            composition_config: None,
            crater_event: None,
            scaling_mu: DEFAULT_BALLISTIC_MU,
        };
        form_crater(
            &BasicMoonModel { crater: &crater },
            &region,
            &mut state,
            &options,
        )
        .unwrap();

        // Annulus 90..110 km (< fe * R = 120 km) was diffused.
        let inner_changed = (0..grid.n_face)
            .filter(|&i| fd[i] > 90.0e3 && fd[i] < 110.0e3)
            .any(|i| (state.face_elevation[i] - init_face[i]).abs() > 1.0);
        assert!(
            inner_changed,
            "expected distal degradation inside R < r <= fe * R"
        );

        // Far field > 350 km (well outside fe * R = 120 km) is completely untouched.
        for i in (0..grid.n_face).filter(|&i| fd[i] > 350.0e3 && fd[i] < 480.0e3) {
            assert_eq!(
                state.face_elevation[i], init_face[i],
                "unexpected diffusion beyond fe * R at d={} m",
                fd[i]
            );
        }
    }

    #[test]
    fn non_additive_and_tiny_crater_paths_match_additive_model() {
        struct NonAdditiveWrapper<'c>(&'c BasicMoonCrater);
        impl CraterProfile for NonAdditiveWrapper<'_> {
            fn diameter(&self) -> f64 {
                self.0.diameter
            }
            fn radius(&self) -> f64 {
                self.0.radius
            }
            fn rim_height(&self) -> f64 {
                self.0.rim_height
            }
            fn floor_radius(&self) -> f64 {
                self.0.floor_radius
            }
            fn level_floor(&self) -> bool {
                self.0.level_floor
            }
            fn floor_gradient(&self) -> (f64, f64) {
                self.0.floor_gradient()
            }
            fn transient_radius(&self) -> f64 {
                self.0.effective_transient_radius()
            }
            fn ejecta_join_radius(&self) -> f64 {
                self.0.ejecta_join_radius()
            }
            fn is_additive_profile(&self) -> bool {
                false
            }
            fn profile(
                &self,
                radial_distances: ArrayView1<'_, f64>,
                _bearings: ArrayView1<'_, f64>,
                reference_elevations: ArrayView1<'_, f64>,
                include_crater: bool,
                include_ejecta: bool,
            ) -> ArrayResult {
                basicmoon_profile(
                    radial_distances,
                    reference_elevations,
                    self.0,
                    include_crater,
                    include_ejecta,
                )
            }
        }

        let body_r = 300.0e3;
        let ico = build_icosphere_voronoi(3, INT_FILL_VALUE);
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
        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            grid.face_lon.view(),
            grid.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            grid.node_lon.view(),
            grid.node_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = (fd.unwrap(), fb.unwrap(), fpx.unwrap(), fpy.unwrap());
        let (nd, nb, npx, npy) = (nd.unwrap(), nb.unwrap(), npx.unwrap(), npy.unwrap());

        let region = CraterRegionView {
            face_area: face_area.view(),
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: edge_length.view(),
            edge_face_distance: edge_face_distance.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            face_node_connectivity: grid.face_node_connectivity.view(),
            face_face_connectivity: grid.face_face_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
        };

        // Sloped pre-impact terrain
        let init_face =
            Array1::from_shape_fn(grid.n_face, |i| 0.005 * fpx[i] - 0.003 * fpy[i] + 50.0);
        let init_node =
            Array1::from_shape_fn(grid.n_node, |j| 0.005 * npx[j] - 0.003 * npy[j] + 50.0);

        // Test both well-resolved (150 km) and tiny (< 12 faces within reference_radius, 45 km) craters
        for diameter in [45.0e3, 150.0e3] {
            let crater = BasicMoonCrater {
                diameter,
                radius: 0.5 * diameter,
                transient_radius: Some(0.4 * diameter),
                floor_elevation: -0.15 * diameter,
                floor_radius: 0.1 * diameter,
                wall_curvature: 0.2,
                floor_blend: 0.4,
                rim_width: 0.15 * diameter,
                rim_height: 0.03 * diameter,
                frac_ejrim: 0.3,
                ejprofile: -3.0,
                peak_height: 0.0,
                peak_width: 0.0,
                peak_ring_radius: 0.0,
                peak_center_distance: 0.0,
                peak_center_bearing: 0.0,
                peak_elongation: 1.0,
                peak_elongation_bearing: 0.0,
                peak_seed: 0,
                floor_tilt: 0.0,
                floor_tilt_bearing: 0.0,
                level_floor: false,
                scarp_radius: 0.0,
                scarp_height: 0.0,
                scarp_width: 0.0,
            };
            for crit in [None, Some(40.0_f64.to_radians().tan())] {
                let options = FormCraterOptions {
                    conserve_volume: true,
                    ray_seed: Some(13),
                    ray_rotation: 0.25,
                    degradation: DegradationParams::default(),
                    ray: RayParams::default(),
                    ejecta_soften_factor: DEFAULT_EJECTA_SOFTEN_FACTOR,
                    critical_slope: crit,
                    diffusion_model: DiffusionModel::default(),
                    regolith_sources: RegolithSources {
                        breccia_lens: false,
                        ..RegolithSources::default()
                    },
                    composition_config: None,
                    crater_event: None,
                    scaling_mu: DEFAULT_BALLISTIC_MU,
                };
                let mut state_add = CraterSurfaceState {
                    face_elevation: init_face.clone(),
                    node_elevation: init_node.clone(),
                    regolith_thickness: Array1::zeros(grid.n_face),
                    composition: None,
                };
                let mut state_non = CraterSurfaceState {
                    face_elevation: init_face.clone(),
                    node_elevation: init_node.clone(),
                    regolith_thickness: Array1::zeros(grid.n_face),
                    composition: None,
                };
                let out_add = form_crater(
                    &BasicMoonModel { crater: &crater },
                    &region,
                    &mut state_add,
                    &options,
                )
                .unwrap();
                let out_non = form_crater(
                    &NonAdditiveWrapper(&crater),
                    &region,
                    &mut state_non,
                    &options,
                )
                .unwrap();
                assert!((out_add.excavated_volume - out_non.excavated_volume).abs() < 1e-6);
                assert_eq!(
                    out_add.conservation_factor.is_some(),
                    out_non.conservation_factor.is_some()
                );
                for i in 0..grid.n_face {
                    assert!(
                        (state_add.face_elevation[i] - state_non.face_elevation[i]).abs() < 1e-10
                    );
                }
                for j in 0..grid.n_node {
                    assert!(
                        (state_add.node_elevation[j] - state_non.node_elevation[j]).abs() < 1e-10
                    );
                }
            }
        }
    }

    #[test]
    fn form_crater_warps_ejecta_and_degradation_downslope_and_conserves_volume() {
        let body_r = 120.0e3;
        let ico = build_icosphere_voronoi(5, INT_FILL_VALUE);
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
        let (fd, fb, fpx, fpy) = compute_distances_and_bearings(
            grid.face_lon.view(),
            grid.face_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (nd, nb, npx, npy) = compute_distances_and_bearings(
            grid.node_lon.view(),
            grid.node_lat.view(),
            None,
            Some((0.0, 0.0)),
            Some((0.0, 0.0)),
            body_r,
            true,
        )
        .unwrap();
        let (fd, fb, fpx, fpy) = (fd.unwrap(), fb.unwrap(), fpx.unwrap(), fpy.unwrap());
        let (nd, nb, npx, npy) = (nd.unwrap(), nb.unwrap(), npx.unwrap(), npy.unwrap());

        let region = CraterRegionView {
            face_area: face_area.view(),
            face_lon: grid.face_lon.view(),
            face_lat: grid.face_lat.view(),
            face_distance: fd.view(),
            face_bearing: fb.view(),
            face_proj_x: fpx.view(),
            face_proj_y: fpy.view(),
            node_distance: nd.view(),
            node_bearing: nb.view(),
            node_proj_x: npx.view(),
            node_proj_y: npy.view(),
            edge_length: edge_length.view(),
            edge_face_distance: edge_face_distance.view(),
            face_edge_connectivity: grid.face_edge_connectivity.view(),
            face_node_connectivity: grid.face_node_connectivity.view(),
            face_face_connectivity: grid.face_face_connectivity.view(),
            node_face_connectivity: grid.node_face_connectivity.view(),
            edge_face_connectivity: grid.edge_face_connectivity.view(),
        };

        // 20° east-facing slope (+proj_x is downslope, -proj_x is upslope).
        let slope = -20.0_f64.to_radians().tan();
        let init_face = Array1::from_shape_fn(grid.n_face, |i| slope * fpx[i]);
        let init_node = Array1::from_shape_fn(grid.n_node, |j| slope * npx[j]);

        let diameter = 28.0e3;
        let radius = 0.5 * diameter;
        let crater = BasicMoonCrater {
            diameter,
            radius,
            transient_radius: Some(radius / 1.18),
            floor_elevation: -0.18 * diameter,
            floor_radius: 0.08 * diameter,
            wall_curvature: 0.25,
            floor_blend: 0.4,
            rim_width: 0.15 * diameter,
            rim_height: 0.038 * diameter,
            frac_ejrim: 0.58,
            ejprofile: -3.0,
            peak_height: 0.0,
            peak_width: 0.0,
            peak_ring_radius: 0.0,
            peak_center_distance: 0.0,
            peak_center_bearing: 0.0,
            peak_elongation: 1.0,
            peak_elongation_bearing: 0.0,
            peak_seed: 0,
            floor_tilt: 0.0,
            floor_tilt_bearing: 0.0,
            level_floor: false,
            scarp_radius: 0.0,
            scarp_height: 0.0,
            scarp_width: 0.0,
        };

        let init_vol: f64 = init_face
            .iter()
            .zip(face_area.iter())
            .map(|(&z, &a)| z * a)
            .sum();

        for ray_seed in [None, Some(29)] {
            let options = FormCraterOptions {
                conserve_volume: true,
                ray_seed,
                ray_rotation: 0.0,
                degradation: DegradationParams {
                    fe: 3.5,
                    ..DegradationParams::default()
                },
                ray: RayParams::default(),
                ejecta_soften_factor: DEFAULT_EJECTA_SOFTEN_FACTOR,
                critical_slope: None,
                diffusion_model: DiffusionModel::default(),
                regolith_sources: RegolithSources {
                    ejecta: true,
                    breccia_lens: false,
                    diffusion: false,
                    slope_collapse: false,
                },
                composition_config: None,
                crater_event: None,
                scaling_mu: DEFAULT_BALLISTIC_MU,
            };
            let mut state = CraterSurfaceState {
                face_elevation: init_face.clone(),
                node_elevation: init_node.clone(),
                regolith_thickness: Array1::zeros(grid.n_face),
                composition: None,
            };
            let out = form_crater(
                &BasicMoonModel { crater: &crater },
                &region,
                &mut state,
                &options,
            )
            .unwrap();

            // Volume conservation holds across the sloped mesh.
            let final_vol: f64 = state
                .face_elevation
                .iter()
                .zip(face_area.iter())
                .map(|(&z, &a)| z * a)
                .sum();
            assert!(
                (final_vol - init_vol).abs() < 1.0e-6 * out.excavated_volume.abs(),
                "volume drift {} exceeded tolerance for ray_seed={ray_seed:?}",
                (final_vol - init_vol).abs()
            );

            // Gravity carries every parcel down the slope as it flies, whatever its direction (Soderblom, 1970): the ejecta lands
            // farther out downslope and closer in upslope, and the ejecta launched across the slope drifts downslope, so the
            // downslope sector holds more of it than the upslope sector, and its centroid moves downslope (and, without rays,
            // stays on the slope's axis).
            let (mut v_down, mut v_up, mut v_all, mut mx, mut my) = (0.0, 0.0, 0.0, 0.0, 0.0);
            for i in 0..grid.n_face {
                if fd[i] > radius {
                    let v = state.regolith_thickness[i] * face_area[i];
                    v_all += v;
                    mx += v * fpx[i];
                    my += v * fpy[i];
                    if fpx[i] > 0.7 * fd[i] {
                        v_down += v;
                    } else if fpx[i] < -0.7 * fd[i] {
                        v_up += v;
                    }
                }
            }
            let ratio = v_down / v_up;
            assert!(
                ratio > 1.2,
                "downslope/upslope ejecta volume {ratio} should exceed 1 for ray_seed={ray_seed:?}"
            );
            let (x_bar, y_bar) = (mx / v_all, my / v_all);
            assert!(
                x_bar > 0.1 * radius && (ray_seed.is_some() || y_bar.abs() < 1.0e-6 * radius),
                "ejecta centroid ({x_bar}, {y_bar}) should be downslope on the slope axis for ray_seed={ray_seed:?}"
            );
        }

        // Also verify distal degradation warps downslope with fe = 3.0 on rough sloped terrain:
        // comparing kd1 = 0.08 against kd1 = 0.0 isolates pure distal diffusion.
        // On a 20° slope, the upslope fe*R cutoff (r_eq = 3.0 R) sits near r ~ 2.1 R, so at
        // r in [2.55 R, 2.85 R] upslope faces and all of their neighbors have k_diff == 0, whereas
        // downslope faces map to r_eq ~ 1.95..2.15 R < 3.0 R and are actively smoothed.
        let rough_only = Array1::from_shape_fn(grid.n_face, |i| {
            30.0 * (fpx[i] / 2500.0).sin() * (fpy[i] / 2500.0).cos()
        });
        let rough_face = &init_face + &rough_only;
        let rough_node = Array1::from_shape_fn(grid.n_node, |j| {
            slope * npx[j] + 30.0 * (npx[j] / 2500.0).sin() * (npy[j] / 2500.0).cos()
        });
        let mut crater_no_ej = crater;
        crater_no_ej.frac_ejrim = 0.0;
        crater_no_ej.rim_width = 0.08 * diameter;
        let run_deg = |kd1_val: f64| -> Array1<f64> {
            let opts = FormCraterOptions {
                conserve_volume: false,
                ray_seed: None,
                ray_rotation: 0.0,
                degradation: DegradationParams {
                    fe: 3.0,
                    kd1: Some(kd1_val),
                    ..DegradationParams::default()
                },
                ray: RayParams::default(),
                ejecta_soften_factor: 0.0,
                critical_slope: None,
                diffusion_model: DiffusionModel::default(),
                regolith_sources: RegolithSources::default(),
                composition_config: None,
                crater_event: None,
                scaling_mu: DEFAULT_BALLISTIC_MU,
            };
            let mut st = CraterSurfaceState {
                face_elevation: rough_face.clone(),
                node_elevation: rough_node.clone(),
                regolith_thickness: Array1::zeros(grid.n_face),
                composition: None,
            };
            form_crater(
                &BasicMoonModel {
                    crater: &crater_no_ej,
                },
                &region,
                &mut st,
                &opts,
            )
            .unwrap();
            st.face_elevation
        };
        let elev_deg = run_deg(0.08);
        let elev_no_deg = run_deg(0.0);

        let mut down_diff_change = 0.0_f64;
        let mut up_diff_change = 0.0_f64;
        for i in 0..grid.n_face {
            let r = fd[i];
            if (2.55 * radius..=2.85 * radius).contains(&r) {
                let dz = (elev_deg[i] - elev_no_deg[i]).abs();
                if fpx[i] > 0.93 * r {
                    down_diff_change = down_diff_change.max(dz);
                } else if fpx[i] < -0.93 * r {
                    up_diff_change = up_diff_change.max(dz);
                }
            }
        }
        assert!(
            down_diff_change > 0.5 && up_diff_change < 1.0e-5,
            "distal degradation should reach downslope ({down_diff_change}) and vanish upslope ({up_diff_change}) beyond warped fe*R"
        );
    }
}
