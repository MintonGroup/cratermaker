//! PyO3/NumPy Python extension bindings for Cratermaker.
//!
//! This crate is a thin FFI layer that marshals Python and NumPy objects to and from
//! the pure-Rust `cratermaker-components` library, releasing the GIL around heavy
//! parallel kernels via `py.detach`.

pub mod convert;
pub mod counting;
pub mod morphology;
pub mod scaling;
pub mod subsurface;
pub mod surface;

#[cfg(not(target_env = "msvc"))]
use tikv_jemallocator::Jemalloc;

#[cfg(not(target_env = "msvc"))]
#[global_allocator]
static GLOBAL: Jemalloc = Jemalloc;

use pyo3::prelude::*;

#[pymodule]
#[pyo3(name = "bindings")]
mod cratermaker {
    use super::*;

    #[pymodule]
    mod counting_bindings {
        #[pymodule_export]
        use crate::counting::counting_bindings::{
            clear_crater_ids, measure_floor_elevation, measure_rim_and_floor, measure_rim_height,
            tally_craters, tally_craters_ragged,
        };
        #[pymodule_export]
        use crate::counting::storage_bindings::PyCountingStore;
    }

    #[pymodule]
    mod basicmoon_bindings {
        #[pymodule_export]
        use crate::morphology::basicmoon_bindings::{
            basicmoon_profile, crater_profile_function, degradation_function,
            degradation_function_array, ejecta_profile_function, expand_bin_kdiff, form_craters,
            ray_intensity, rmax, sample_basicmoon_morphometry, solve_ejecta_volume_balance,
            subpixel_degradation_quadrature, volume_integrand, volume_integrand_fracs,
        };
    }

    #[pymodule]
    mod realmoon_bindings {
        #[pymodule_export]
        use crate::morphology::realmoon_bindings::{
            PyHfieldModel, central_peak, finish_texture, finish_textures_batch, form_craters,
            realmoon_profile,
        };
    }

    #[pymodule]
    mod scaling_bindings {
        #[pymodule_export]
        use crate::scaling::scaling_bindings::{projectile_to_transient, transient_to_projectile};
    }

    #[pymodule]
    mod subsurface_bindings {
        #[pymodule_export]
        use crate::subsurface::PyCompositionStack;
    }

    #[pymodule]
    mod surface_bindings {
        #[pymodule_export]
        use crate::surface::meshgen_bindings::{
            PySphericalKDTree, build_icosphere_voronoi, build_spherical_voronoi_from_hull,
            distribute_points_deserno, merge_coincident_nodes,
        };
        #[pymodule_export]
        use crate::surface::ragged_bindings::PyRaggedFaceData;
        #[pymodule_export]
        use crate::surface::storage_bindings::PySurfaceStore;
        #[pymodule_export]
        use crate::surface::surface_bindings::{
            apply_diffusion, build_local_connectivity, build_region_indices,
            build_region_indices_batch, compute_bearings, compute_distances,
            compute_distances_and_bearings, compute_edge_distances,
            compute_location_from_distance_bearing, compute_radial_gradient, compute_slope,
            interpolate_node_elevation_from_faces, prepare_regions_batch, reference_surface,
            remap_connectivity_to_local, reset_radial_distances, slope_collapse,
            slope_collapse_field, turbulence_noise,
        };
    }
}
