//! PyO3/NumPy Python extension bindings for Cratermaker.
//!
//! This crate is a thin FFI layer that marshals Python and NumPy objects to and from
//! the pure-Rust `cratermaker-core` library, releasing the GIL around heavy
//! parallel kernels via `py.detach`.

pub mod convert;
pub mod counting;
pub mod montecarlo;
pub mod morphology;
pub mod production;
pub mod progress;
pub mod projectile;
pub mod rng;
pub mod scaling;
pub mod simulation;
pub mod subsurface;
pub mod surface;
pub mod target;

use pyo3::prelude::*;

#[pymodule]
#[pyo3(name = "bindings")]
mod cratermaker {
    use super::*;

    #[pymodule]
    mod counting_bindings {
        #[pymodule_export]
        use crate::counting::counting_bindings::{
            PyDepthCountModel, clean_diameters, coalesce_crater_export_columns,
            completeness_diameter, compute_count_errors, compute_cumulative, compute_differential,
            compute_hartmann, compute_relative, cumulative_stencil_grid,
            cumulative_stencil_to_presentation, equilibrium_models, equilibrium_sfd,
            filter_diameters_in_cap, geometric_saturation_sfd, make_diameter_bins,
            measure_morphometry_batch, measure_morphometry_region, measure_morphometry_single,
            normalize_presentation, r_to_csfd_integrate, r_to_csfd_quadrature_nodes,
            remove_crater_ids, resolve_diameters_from_columns, run_tally,
            tag_and_cookie_cut_crater, tag_and_cookie_cut_craters_batch, tally_craters,
            validate_sfd_method,
        };
        #[pymodule_export]
        use crate::counting::storage_bindings::{PyCountingStore, craters_to_table};
        #[pymodule_export]
        const COUNTED_SIMPLE: i8 = crate::counting::counting_bindings::COUNTED_SIMPLE;
        #[pymodule_export]
        const COUNTED_NON_SIMPLE: i8 = crate::counting::counting_bindings::COUNTED_NON_SIMPLE;
        #[pymodule_export]
        const COUNTED_UNKNOWN: i8 = crate::counting::counting_bindings::COUNTED_UNKNOWN;
        #[pymodule_export]
        const D_OVER_D_CUTOFF: f64 = cratermaker_core::counting::depthcount::D_OVER_D_CUTOFF;
        #[pymodule_export]
        const TAG_EXTENT: f64 = cratermaker_core::counting::TAG_EXTENT;
        #[pymodule_export]
        const COUNTING_N_LAYER: usize = cratermaker_core::counting::sfd::COUNTING_N_LAYER;
        #[pymodule_export]
        const MIN_FACE_FOR_COUNTING: usize = cratermaker_core::counting::sfd::MIN_FACE_FOR_COUNTING;
        #[pymodule_export]
        const MELOSH_GEOM_SATURATION_COEF: f64 =
            cratermaker_core::counting::sfd::MELOSH_GEOM_SATURATION_COEF;
        #[pymodule_export]
        const NEQ1_GEOM_SATURATION_COEF: f64 =
            cratermaker_core::counting::sfd::NEQ1_GEOM_SATURATION_COEF;
        #[pymodule_export]
        const HARTMANN_EQUILIBRIUM_FACTOR: f64 =
            cratermaker_core::counting::sfd::HARTMANN_EQUILIBRIUM_FACTOR;
        #[pymodule_export]
        const DEFAULT_SHARD_SIZE: usize = cratermaker_core::DEFAULT_SHARD_SIZE;
        #[pymodule_export]
        const DEFAULT_SASH_N_POINTS: usize = cratermaker_core::counting::sfd::DEFAULT_SASH_N_POINTS;
        #[pymodule_export]
        const DEFAULT_SASH_BINS_PER_DECADE: f64 =
            cratermaker_core::counting::sfd::DEFAULT_SASH_BINS_PER_DECADE;
        #[pymodule_export]
        const DEFAULT_SASH_GROWTH_RATE: f64 =
            cratermaker_core::counting::sfd::DEFAULT_SASH_GROWTH_RATE;
        #[pymodule_export]
        const DEFAULT_SASH_MIN_COUNT: usize =
            cratermaker_core::counting::sfd::DEFAULT_SASH_MIN_COUNT;
        #[pymodule_export]
        const DEFAULT_SASH_N_SHIFTS: usize = cratermaker_core::counting::sfd::DEFAULT_SASH_N_SHIFTS;
        #[pymodule_export]
        const DEFAULT_SASH_N_ITERATIONS: usize =
            cratermaker_core::counting::sfd::DEFAULT_SASH_N_ITERATIONS;
        #[pymodule_export]
        const DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION: f64 =
            cratermaker_core::counting::sfd::DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION;
    }

    #[pymodule]
    mod basicmoon_bindings {
        #[pymodule_export]
        use crate::morphology::basicmoon_bindings::{
            PyOverlapReservationTracker, ballistic_ejecta_landing, basicmoon_profile,
            crater_profile_function, deg_kd1, degradation_function, degradation_function_array,
            ejecta_profile_function, estimate_volume, expand_bin_kdiff, form_craters,
            morphometry_parameter_names, nominal_relief, ray_intensity, ray_patterns,
            resolve_ray_rotation_rad, rmax, rmax_batch, sample_basicmoon_morphometry,
            sample_new_craters, solve_ejecta_volume_balance,
            subpixel_degradation_log_diff_quadrature, subpixel_degradation_quadrature,
            volume_integrand, volume_integrand_fracs,
        };
        #[pymodule_export]
        const DEFAULT_BALLISTIC_MU: f64 =
            cratermaker_core::morphology::basicmoon::DEFAULT_BALLISTIC_MU;
        #[pymodule_export]
        const SUBPIXEL_DC_MIN_M: f64 = cratermaker_core::morphology::basicmoon::SUBPIXEL_DC_MIN_M;
        #[pymodule_export]
        const DEFAULT_CRITICAL_SLOPE_ANGLE: f64 =
            cratermaker_core::morphology::basicmoon::DEFAULT_CRITICAL_SLOPE_ANGLE;
        #[pymodule_export]
        const DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE: f64 =
            cratermaker_core::surface::DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE;
        #[pymodule_export]
        const VALID_DIAMETER_MIN: f64 = cratermaker_core::morphology::basicmoon::VALID_DIAMETER_MIN;
        #[pymodule_export]
        const VALID_DIAMETER_MAX: f64 = cratermaker_core::morphology::basicmoon::VALID_DIAMETER_MAX;
        #[pymodule_export]
        const DEFAULT_DEGRADATION_FE: f64 =
            cratermaker_core::morphology::basicmoon::DEFAULT_DEGRADATION_FE;
        #[pymodule_export]
        const DEFAULT_EJECTA_SOFTEN_FACTOR: f64 =
            cratermaker_core::morphology::basicmoon::DEFAULT_EJECTA_SOFTEN_FACTOR;
        #[pymodule_export]
        const DEFAULT_DEG_RB: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_RB;
        #[pymodule_export]
        const DEFAULT_DEG_PSI_1: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_PSI_1;
        #[pymodule_export]
        const DEFAULT_DEG_PSI_2: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_PSI_2;
        #[pymodule_export]
        const DEFAULT_DEG_DELTA: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_DELTA;
        #[pymodule_export]
        const DEFAULT_DEG_FACTOR: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_FACTOR;
        #[pymodule_export]
        const DEFAULT_DEG_KV1: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_KV1;
        #[pymodule_export]
        const DEFAULT_DEG_NEQ1: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_NEQ1;
        #[pymodule_export]
        const DEFAULT_DEG_ETA: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_ETA;
        #[pymodule_export]
        const DEFAULT_DEG_GAMMA: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_GAMMA;
        #[pymodule_export]
        const DEFAULT_DEG_BETA: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_DEG_BETA;
        #[pymodule_export]
        const DEFAULT_RAY_MODEL: &str = cratermaker_core::morphology::basicmoon::DEFAULT_RAY_MODEL;
        #[pymodule_export]
        const DEFAULT_RAY_NMAX: usize = cratermaker_core::morphology::basicmoon::DEFAULT_RAY_NMAX;
        #[pymodule_export]
        const DEFAULT_RAY_NPATT: usize = cratermaker_core::morphology::basicmoon::DEFAULT_RAY_NPATT;
        #[pymodule_export]
        const DEFAULT_MINTON19_RAY_NMAX: usize =
            cratermaker_core::morphology::basicmoon::DEFAULT_MINTON19_RAY_NMAX;
        #[pymodule_export]
        const DEFAULT_MINTON19_RAY_NPATT: usize =
            cratermaker_core::morphology::basicmoon::DEFAULT_MINTON19_RAY_NPATT;
        #[pymodule_export]
        const DEFAULT_RAY_REDUCTION: f64 =
            cratermaker_core::morphology::basicmoon::DEFAULT_RAY_REDUCTION;
        #[pymodule_export]
        const DEFAULT_RAY_P: f64 = cratermaker_core::morphology::basicmoon::DEFAULT_RAY_P;
        #[pymodule_export]
        const DEFAULT_RAY_Q: i32 = cratermaker_core::morphology::basicmoon::DEFAULT_RAY_Q;
    }

    #[pymodule]
    mod realmoon_bindings {
        #[pymodule_export]
        use crate::morphology::realmoon_bindings::{
            PyHfieldModel, PyPreparedHfieldJob, central_peak, finish_texture,
            finish_textures_batch, form_craters, form_craters_prepared, realmoon_profile,
            sample_realmoon_peak,
        };
    }

    #[pymodule]
    mod montecarlo_bindings {
        #[pymodule_export]
        use crate::montecarlo::{
            impact_angles, impact_directions, impact_velocities, population_grids,
            random_locations, random_locations_on_faces, sample_diameters, sample_population,
            sample_population_times, spanning_diameter_range, truncated_normal,
        };
    }

    #[pymodule]
    mod production_bindings {
        #[pymodule_export]
        use crate::production::{
            PyProductionModel, brentq, kuiper_belt_elbow_fluxes, neukum_projectile_flux_ratios,
            neukum_sfd_tables, protected_zone_mask, quasimc_merge_order, robbins_fits,
            solve_quasimc_times_custom, solve_quasimc_times_model, zahnle_pec,
        };
        #[pymodule_export]
        const QMC_ANCHOR_UNANCHORED: u8 = crate::production::QMC_ANCHOR_UNANCHORED;
        #[pymodule_export]
        const QMC_ANCHOR_ND: u8 = crate::production::QMC_ANCHOR_ND;
        #[pymodule_export]
        const QMC_ANCHOR_N1: u8 = crate::production::QMC_ANCHOR_N1;
        #[pymodule_export]
        const QMC_ANCHOR_TIME: u8 = crate::production::QMC_ANCHOR_TIME;
        #[pymodule_export]
        const DEFAULT_POWERLAW_CRATER_N1: f64 =
            cratermaker_core::production::DEFAULT_POWERLAW_CRATER_N1;
        #[pymodule_export]
        const DEFAULT_POWERLAW_CRATER_SLOPE: f64 =
            cratermaker_core::production::DEFAULT_POWERLAW_CRATER_SLOPE;
        #[pymodule_export]
        const DEFAULT_POWERLAW_PROJ_N1: f64 =
            cratermaker_core::production::DEFAULT_POWERLAW_PROJ_N1;
        #[pymodule_export]
        const DEFAULT_POWERLAW_PROJ_SLOPE: f64 =
            cratermaker_core::production::DEFAULT_POWERLAW_PROJ_SLOPE;
        #[pymodule_export]
        const ZAHNLE_DEFAULT_NJ15: f64 = cratermaker_core::production::ZAHNLE_DEFAULT_NJ15;
        #[pymodule_export]
        const DSTD_M: f64 = cratermaker_core::quasimc::DSTD_M;
        #[pymodule_export]
        const BRENTQ_XTOL: f64 = cratermaker_core::rootfind::BRENTQ_XTOL;
        #[pymodule_export]
        const BRENTQ_RTOL: f64 = cratermaker_core::rootfind::BRENTQ_RTOL;
        #[pymodule_export]
        const BRENTQ_MAXITER: usize = cratermaker_core::rootfind::BRENTQ_MAXITER;
    }

    #[pymodule]
    mod rootfind_bindings {
        #[pymodule_export]
        use crate::production::brentq;
        #[pymodule_export]
        const BRENTQ_XTOL: f64 = cratermaker_core::rootfind::BRENTQ_XTOL;
        #[pymodule_export]
        const BRENTQ_RTOL: f64 = cratermaker_core::rootfind::BRENTQ_RTOL;
        #[pymodule_export]
        const BRENTQ_MAXITER: usize = cratermaker_core::rootfind::BRENTQ_MAXITER;
    }

    #[pymodule]
    mod rng_bindings {
        #[pymodule_export]
        use crate::rng::{PyRng, crater_id, crater_id_fields, crater_ids};
    }

    #[pymodule]
    mod scaling_bindings {
        #[pymodule_export]
        use crate::scaling::scaling_bindings::{
            PyFinalScaling, PyImpactModel, material_catalogue, projectile_to_transient,
            transient_to_projectile, transition_diameter_from_gravity,
        };
        #[pymodule_export]
        const LUNAR_TRANSITION_DIAMETER: f64 = cratermaker_core::scaling::LUNAR_TRANSITION_DIAMETER;
        #[pymodule_export]
        const LUNAR_ICE_TRANSITION_DIAMETER: f64 =
            cratermaker_core::scaling::LUNAR_ICE_TRANSITION_DIAMETER;
        #[pymodule_export]
        const MULTIRING_TRANSITION_RATIO: f64 =
            cratermaker_core::scaling::MULTIRING_TRANSITION_RATIO;
    }

    #[pymodule]
    mod subsurface_bindings {
        #[pymodule_export]
        use crate::subsurface::{PyCompositionStack, PyPoissonMixingPlan, abramov_melt_fraction};
        #[pymodule_export]
        const SEC_MAX_FRAC: f64 = cratermaker_core::subsurface::SEC_MAX_FRAC;
        #[pymodule_export]
        const SEC_D_MIN: f64 = cratermaker_core::subsurface::SEC_D_MIN;
        #[pymodule_export]
        const SEC_H_RATIO: f64 = cratermaker_core::subsurface::SEC_H_RATIO;
        #[pymodule_export]
        const SEC_KP1: f64 = cratermaker_core::subsurface::SEC_KP1;
        #[pymodule_export]
        const DEFAULT_MATERIAL_DENSITY: f64 =
            cratermaker_core::subsurface::DEFAULT_MATERIAL_DENSITY;
        #[pymodule_export]
        const DEFAULT_MATERIAL_CONDUCTIVITY: f64 =
            cratermaker_core::subsurface::DEFAULT_MATERIAL_CONDUCTIVITY;
        #[pymodule_export]
        const DEFAULT_MATERIAL_ALBEDO: f64 = cratermaker_core::subsurface::DEFAULT_MATERIAL_ALBEDO;
        #[pymodule_export]
        const DEFAULT_REGOLITH_THRESHOLD: f64 =
            cratermaker_core::subsurface::DEFAULT_REGOLITH_THRESHOLD;
        #[pymodule_export]
        const DEFAULT_GLASS_FRACTION: f64 = cratermaker_core::subsurface::DEFAULT_GLASS_FRACTION;
        #[pymodule_export]
        const DEFAULT_GLASS_ONSET_RADIUS_RATIO: f64 =
            cratermaker_core::subsurface::DEFAULT_GLASS_ONSET_RADIUS_RATIO;
        #[pymodule_export]
        const DEFAULT_SHOCK_RADIUS_RATIO: f64 =
            cratermaker_core::subsurface::DEFAULT_SHOCK_RADIUS_RATIO;
        #[pymodule_export]
        const DEFAULT_MELT_ENERGY_J_KG: f64 =
            cratermaker_core::subsurface::DEFAULT_MELT_ENERGY_J_KG;
        #[pymodule_export]
        const DEFAULT_AGE_SAMPLE_DEPTH_M: f64 =
            cratermaker_core::subsurface::DEFAULT_AGE_SAMPLE_DEPTH_M;
        #[pymodule_export]
        const DEFAULT_AGE_SIGMA_MA: f64 = cratermaker_core::subsurface::DEFAULT_AGE_SIGMA_MA;
        #[pymodule_export]
        const DEFAULT_AGE_PDF_POINTS: usize = cratermaker_core::subsurface::DEFAULT_AGE_PDF_POINTS;
        #[pymodule_export]
        const DEFAULT_EXCAVATION_RATIO: f64 =
            cratermaker_core::subsurface::DEFAULT_EXCAVATION_RATIO;
        #[pymodule_export]
        const DEFAULT_SECONDARY_MIXING_FACTOR: f64 =
            cratermaker_core::subsurface::DEFAULT_SECONDARY_MIXING_FACTOR;
        #[pymodule_export]
        const DEFAULT_MAX_LAYERS_PER_FACE: usize =
            cratermaker_core::subsurface::DEFAULT_MAX_LAYERS_PER_FACE;
        #[pymodule_export]
        const DEFAULT_MIN_LAYER_THICKNESS_M: f64 =
            cratermaker_core::subsurface::DEFAULT_MIN_LAYER_THICKNESS_M;
        #[pymodule_export]
        const DEFAULT_MERGE_TOLERANCE_M: f64 =
            cratermaker_core::subsurface::DEFAULT_MERGE_TOLERANCE_M;
    }

    #[pymodule]
    mod surface_bindings {
        #[pymodule_export]
        use crate::surface::grid_bindings::{
            PySurfaceGridHandle, build_surface_grid, build_surface_grid_with_handle,
            load_grid_region, load_surface_grid, load_surface_grid_with_handle, read_grid_attrs,
            read_grid_region_sizes, save_grid_region, save_grid_store,
        };
        #[pymodule_export]
        use crate::surface::meshgen_bindings::{
            PySphericalKDTree, build_hireslocal_face_distribution, build_icosphere_voronoi,
            build_spherical_voronoi, build_spherical_voronoi_from_hull, build_superdomain_rings,
            distribute_points_deserno, fit_superdomain_parameters, merge_coincident_nodes,
            rotate_point_cloud, superdomain_pix,
        };
        #[pymodule_export]
        use crate::surface::ragged_bindings::PyRaggedFaceData;
        #[pymodule_export]
        use crate::surface::storage_bindings::PySurfaceStore;
        #[pymodule_export]
        use crate::surface::surface_bindings::{
            PyDiffusionTopology, apply_diffusion, build_diffusion_topology,
            build_local_connectivity, build_local_connectivity_from_handle, build_region_indices,
            build_region_indices_batch, build_region_indices_from_handle,
            compute_azimuthal_gradient, compute_bearings, compute_distances,
            compute_distances_and_bearings, compute_edge_distances, compute_face_bins,
            compute_location_from_distance_bearing, compute_radial_gradient, compute_slope,
            default_superdomain_dem_url, extract_region_indices_from_handle, extract_slice,
            geodesic_ellipse_lonlat, interpolate_node_elevation_from_faces, location_extents_deg,
            lola_cylindrical_files, lola_cylindrical_url, lola_dem_file_list, lola_polar_files,
            lonlat_elev_to_xyz, normalize_coords, prepare_regions_batch,
            prepare_regions_from_handle, reference_surface, remap_connectivity_to_local,
            reset_radial_distances, slope_collapse, slope_collapse_field, turbulence_noise,
        };
        #[pymodule_export]
        const HIRESLOCAL_PIX_THRESHOLD_FACTOR: f64 =
            cratermaker_core::surface::meshgen::HIRESLOCAL_PIX_THRESHOLD_FACTOR;
        #[pymodule_export]
        const GRID_BUILDER_VERSION: &str = cratermaker_core::surface::grid::GRID_BUILDER_VERSION;
        #[pymodule_export]
        const DEFAULT_SHARD_SIZE: usize = cratermaker_core::DEFAULT_SHARD_SIZE;
    }

    #[pymodule]
    mod target_bindings {
        #[pymodule_export]
        use crate::target::{
            circumference, default_production_model, default_projectile_model, escape_velocity,
            infer_body_name_from_radius, infer_transition_scale_type, sphere_volume, surface_area,
            surface_gravity, target_catalogue,
        };
        #[pymodule_export]
        const GRAVITATIONAL_CONSTANT: f64 = cratermaker_core::target::GRAVITATIONAL_CONSTANT;
        #[pymodule_export]
        const LUNAR_RADIUS_M: f64 = cratermaker_core::target::LUNAR_RADIUS_M;
        #[pymodule_export]
        const LUNAR_MASS_KG: f64 = cratermaker_core::target::LUNAR_MASS_KG;
        #[pymodule_export]
        const LUNAR_SURFACE_GRAVITY: f64 = cratermaker_core::target::LUNAR_SURFACE_GRAVITY;
    }

    #[pymodule]
    mod projectile_bindings {
        #[pymodule_export]
        use crate::projectile::{
            asteroid_velocities, comet_velocities, sample_projectile_kinematics,
        };
        #[pymodule_export]
        const DEFAULT_ASTEROID_DENSITY: f64 = cratermaker_core::impact::DEFAULT_ASTEROID_DENSITY;
        #[pymodule_export]
        const DEFAULT_COMET_DENSITY: f64 = cratermaker_core::impact::DEFAULT_COMET_DENSITY;
        #[pymodule_export]
        const DEFAULT_GENERIC_DENSITY: f64 = cratermaker_core::impact::DEFAULT_GENERIC_DENSITY;
        #[pymodule_export]
        const DEFAULT_GENERIC_VELOCITY: f64 = cratermaker_core::impact::DEFAULT_GENERIC_VELOCITY;
        #[pymodule_export]
        const DEFAULT_NOMINAL_ANGLE: f64 = cratermaker_core::impact::DEFAULT_NOMINAL_ANGLE;
        #[pymodule_export]
        const DEFAULT_NOMINAL_DIRECTION: f64 = cratermaker_core::impact::DEFAULT_NOMINAL_DIRECTION;
    }

    #[pymodule]
    mod progress_bindings {
        #[pymodule_export]
        use crate::progress::{
            PyTerminalProgress, has_active_progress, is_stderr_interactive_tty,
            is_stdout_interactive_tty, log_terminal_message, terminal_columns,
        };
    }

    #[pymodule]
    mod simulation_bindings {
        #[pymodule_export]
        use crate::simulation::{PyEmplacedBatch, populate_and_emplace_native};
    }
}
