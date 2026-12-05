"""Type stubs for the compiled Rust extension module ``cratermaker.bindings``."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

class counting_bindings:
    D_OVER_D_CUTOFF: float
    TAG_EXTENT: float

    class DepthCountModel:
        def __init__(
            self,
            d_over_d_cutoff: float,
            gamma: float,
            kv1: float | None = None,
            transition_diameter: float = ...,
        ) -> None: ...
        def degradation_and_visibility(
            self,
            diameters: NDArray[np.float64],
            measured_d_over_d: NDArray[np.float64],
            initial_d_over_d: NDArray[np.float64],
            morphology: NDArray[np.int8],
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

    class CountingStore:
        def __init__(self, path: str, shard_size: int | None = None) -> None: ...
        def save_interval(
            self,
            interval: int,
            kind: str,
            ids: NDArray[np.uint64],
            columns: dict[str, Any],
            time_variables: dict[str, float] | None = None,
        ) -> None: ...
        def get_saved_interval_numbers(self) -> tuple[list[int], list[int]]: ...
        def get_time_variables(self, interval: int | None = None) -> dict[int, dict[str, float]]: ...
        def load_observed(
            self,
            interval: int | None = None,
            columns: list[str] | None = None,
        ) -> dict[int, tuple[NDArray[np.uint64], dict[str, Any]]]: ...
        def load_emplaced(
            self,
            interval: int | None = None,
            columns: list[str] | None = None,
        ) -> dict[int, tuple[NDArray[np.uint64], dict[str, Any]]]: ...

    @staticmethod
    def measure_crater(region: Any, crater: Any) -> tuple[float, float, float]: ...
    @staticmethod
    def tally_craters(*args: Any, **kwargs: Any) -> dict[str, Any]: ...

class basicmoon_bindings:
    DEFAULT_DEGRADATION_FE: float
    DEFAULT_EJECTA_SOFTEN_FACTOR: float
    DEFAULT_DEG_RB: float
    DEFAULT_DEG_PSI_1: float
    DEFAULT_DEG_PSI_2: float
    DEFAULT_DEG_DELTA: float
    DEFAULT_DEG_KV1: float
    DEFAULT_DEG_NEQ1: float
    DEFAULT_DEG_ETA: float
    DEFAULT_DEG_GAMMA: float
    DEFAULT_DEG_BETA: float
    DEFAULT_RAY_NMAX: int
    DEFAULT_RAY_NPATT: int
    DEFAULT_RAY_REDUCTION: float
    DEFAULT_RAY_P: float
    DEFAULT_RAY_Q: int

    @staticmethod
    def basicmoon_profile(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def crater_profile_function(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def ejecta_profile_function(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def volume_integrand(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def volume_integrand_fracs(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def estimate_volume(
        crater: Any,
        include_crater: bool,
        include_ejecta: bool,
        ejecta_truncation: float,
    ) -> float: ...
    @staticmethod
    def degradation_function(
        diameter: float,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> float: ...
    @staticmethod
    def degradation_function_array(
        diameter: NDArray[np.float64],
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def subpixel_degradation_quadrature(
        dc_min: float,
        dc_max: float,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def morphometry_parameter_names() -> list[str]: ...
    @staticmethod
    def sample_basicmoon_morphometry(*args: Any, **kwargs: Any) -> list[float]: ...
    @staticmethod
    def sample_new_craters(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def nominal_relief(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def ray_intensity(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def resolve_ray_rotation_rad(
        r_target: float,
        target_bearing_rad: float,
        crater_diameter: float,
        seed: int,
        fe: float | None = None,
        ray_params: dict[str, float] | None = None,
    ) -> float: ...
    @staticmethod
    def rmax(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def expand_bin_kdiff(
        n_face: int,
        bin_indices: Sequence[NDArray[np.int64]],
        bin_values: NDArray[np.float64],
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def form_craters(*args: Any, **kwargs: Any) -> list[tuple[float, float | None]]: ...
    @staticmethod
    def solve_ejecta_volume_balance(*args: Any, **kwargs: Any) -> tuple[float, float]: ...

class realmoon_bindings:
    class HfieldModel:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        def draw_hfield(
            self,
            morphology_type: str,
            diameter: float,
            kmax: int,
            n_theta: int,
            elements: NDArray[np.int64],
            seed: int,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
        def draw_wall_hfield(
            self,
            rng: Any,
            morphology_type: str,
            lunar_diameter_eq: float,
            crater: Any,
            kmax: int,
            n_theta: int,
            elements: NDArray[np.int64],
            draw_seed: int,
            rho: NDArray[np.float64],
        ) -> tuple[
            NDArray[np.float64],
            NDArray[np.float64],
            tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]] | None,
            NDArray[np.float64] | None,
            float,
        ]: ...
        def draw_and_finish_batch(
            self,
            jobs: Sequence[dict[str, Any]],
        ) -> list[tuple[NDArray[np.float64], NDArray[np.float64]]]: ...

    @staticmethod
    def central_peak(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def finish_texture(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def finish_textures_batch(jobs: Sequence[dict[str, Any]]) -> list[NDArray[np.float64]]: ...
    @staticmethod
    def form_craters(*args: Any, **kwargs: Any) -> list[tuple[float, float | None]]: ...
    @staticmethod
    def realmoon_profile(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def sample_realmoon_peak(*args: Any, **kwargs: Any) -> dict[str, Any]: ...

class montecarlo_bindings:
    @staticmethod
    def impact_angles(rng: Any, size: int) -> NDArray[np.float64]: ...
    @staticmethod
    def impact_directions(rng: Any, size: int) -> NDArray[np.float64]: ...
    @staticmethod
    def impact_velocities(
        rng: Any,
        mean_velocity: float,
        escape_velocity: float,
        size: int,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def random_locations(rng: Any, size: int) -> NDArray[np.float64]: ...
    @staticmethod
    def random_locations_on_faces(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def truncated_normal(
        rng: Any,
        mean: float,
        sd: float,
        lower: float,
        upper: float,
        size: int,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def spanning_diameter_range(*args: Any, **kwargs: Any) -> tuple[float, float]: ...
    @staticmethod
    def population_grids(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def sample_diameters(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def sample_population_times(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def sample_population(*args: Any, **kwargs: Any) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

class production_bindings:
    class ProductionModel:
        @property
        def sfd_range(self) -> tuple[float, float]: ...
        @staticmethod
        def powerlaw(n1_coef: float, slope: float) -> production_bindings.ProductionModel: ...
        @staticmethod
        def neukum(version: str, flux_multiplier: float = 1.0) -> production_bindings.ProductionModel: ...
        @staticmethod
        def zahnle(target: str, case: str) -> production_bindings.ProductionModel: ...
        @staticmethod
        def kuiperbelt(
            target: str,
            branch: str,
            use_grav_focusing: bool,
            eccentricity: float,
            inclination: float,
            escape_velocity: float,
        ) -> production_bindings.ProductionModel: ...
        @staticmethod
        def robbins(target: str) -> production_bindings.ProductionModel: ...
        def evaluate(
            self,
            diameters: NDArray[np.float64],
            time_start: NDArray[np.float64],
            time_end: NDArray[np.float64],
        ) -> NDArray[np.float64]: ...
        def csfd(self, diameters: NDArray[np.float64]) -> NDArray[np.float64]: ...
        def chronology(self, time: NDArray[np.float64]) -> NDArray[np.float64]: ...
        def age_from_d_n(self, diameter: float, cumulative_number_density: float) -> float: ...
        def sample(
            self,
            rng: Any,
            d_min: float,
            d_max: float,
            time_start: float,
            time_end: float,
            area: float,
            n_grid: int,
            expected_count: float | None = None,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

    @staticmethod
    def neukum_sfd_tables() -> dict[str, tuple[list[float], tuple[float, float]]]: ...
    @staticmethod
    def neukum_projectile_flux_ratios() -> dict[str, float]: ...
    @staticmethod
    def zahnle_pec() -> dict[str, dict[str, float | None]]: ...
    @staticmethod
    def kuiper_belt_elbow_fluxes() -> dict[str, float]: ...
    @staticmethod
    def robbins_fits() -> dict[str, dict[str, Any]]: ...

class rng_bindings:
    class Rng:
        def __init__(self, seed: int | None = None, stream: int = 0) -> None: ...
        @property
        def state(self) -> dict[str, Any]: ...
        @state.setter
        def state(self, value: dict[str, Any]) -> None: ...
        def uniform(self, low: float = 0.0, high: float = 1.0, size: Any = None) -> Any: ...
        def standard_normal(self, size: Any = None) -> Any: ...
        def normal(self, loc: float = 0.0, scale: float = 1.0, size: Any = None) -> Any: ...
        def integers(
            self,
            low: int,
            high: int | None = None,
            size: Any = None,
            endpoint: bool = False,
        ) -> Any: ...
        def poisson(self, lam: float = 1.0, size: Any = None) -> Any: ...
        def choice(self, a: Any, size: Any = None, replace: bool = True, p: Any = None) -> Any: ...

    @staticmethod
    def crater_id(values: Sequence[float | None]) -> int: ...
    @staticmethod
    def crater_ids(rows: NDArray[np.float64]) -> NDArray[np.uint64]: ...
    @staticmethod
    def crater_id_fields() -> list[str]: ...

class scaling_bindings:
    LUNAR_TRANSITION_DIAMETER: float
    LUNAR_ICE_TRANSITION_DIAMETER: float
    MULTIRING_TRANSITION_RATIO: float

    class FinalScaling:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        def nominal(self) -> tuple[float, float, float, float]: ...
        def draw(self, rng: Any) -> tuple[float, float, float, float]: ...
        def morphology_type(self, rng: Any, diameter: float, monte_carlo: bool) -> str: ...
        @staticmethod
        def final_to_transient(
            factors: tuple[float, float, float, float],
            final_diameter: float,
            morphology_type: str,
        ) -> float: ...
        def transient_to_final(
            self,
            rng: Any,
            factors: tuple[float, float, float, float],
            transient_diameter: float,
            monte_carlo: bool,
        ) -> tuple[float, str]: ...

    class ImpactModel:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        def sample(self, rng: Any, kind: str, sizes: NDArray[np.float64]) -> dict[str, Any]: ...

    @staticmethod
    def material_catalogue() -> dict[str, dict[str, float]]: ...
    @staticmethod
    def projectile_to_transient(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def transient_to_projectile(*args: Any, **kwargs: Any) -> float: ...

class subsurface_bindings:
    SEC_MAX_FRAC: float
    SEC_D_MIN: float
    SEC_H_RATIO: float
    SEC_KP1: float

    @staticmethod
    def abramov_melt_fraction(
        projectile_diameter: float,
        gravity: float,
        impact_velocity: float,
        melt_energy: float,
    ) -> float: ...

    class PoissonMixingPlan:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        @staticmethod
        def secondary_midpoints(*args: Any, **kwargs: Any) -> list[NDArray[np.float64] | None]: ...
        @property
        def num_bins(self) -> int: ...
        @property
        def crater_edges(self) -> NDArray[np.float64]: ...
        def has_active_overturn(self, n_formed: NDArray[np.float64]) -> bool: ...

    class CompositionStack:
        def __init__(self, n_face: int) -> None: ...
        @property
        def materials(self) -> list[dict[str, Any]]: ...
        @property
        def material_names(self) -> list[str]: ...
        @property
        def n_materials(self) -> int: ...
        @property
        def has_glass_production(self) -> bool: ...
        @property
        def secondary_mixing_factor(self) -> float: ...
        @property
        def ejecta_material(self) -> str | None: ...
        @property
        def breccia_material(self) -> str | None: ...
        def memory_bytes(self) -> int: ...
        def add_material(self, *args: Any, **kwargs: Any) -> None: ...
        def set_basement(self, material: str, fragmented: float = 0.0) -> None: ...
        def set_basement_per_face(self, ids: NDArray[np.int64], fragmented: float = 0.0) -> None: ...
        def add_initial_layer(
            self,
            material: str,
            thickness: NDArray[np.float64],
            fragmented: float = 0.0,
        ) -> None: ...
        def set_age_bins(self, time_start: float, time_end: float, bin_width: float) -> None: ...
        def set_glass_production(self, *args: Any, **kwargs: Any) -> None: ...
        def clear_glass_productions(self) -> None: ...
        def set_deposit_materials(
            self,
            ejecta: str | None = None,
            breccia: str | None = None,
        ) -> None: ...
        def set_transport_mode(self, mode: str) -> None: ...
        def set_compression(self, *args: Any, **kwargs: Any) -> None: ...
        def set_secondary_mixing_factor(self, factor: float) -> None: ...
        def set_secondary_mixing_params(self, *args: Any, **kwargs: Any) -> None: ...
        def apply_vertical_mixing(self, depths: NDArray[np.float64]) -> None: ...
        def apply_poisson_mixing_binned(
            self,
            bin_face_indices: Sequence[NDArray[np.int64]],
            bin_depths: Sequence[NDArray[np.float64]],
            bin_probs: Sequence[NDArray[np.float64]],
            seed: int,
        ) -> int: ...
        def apply_poisson_mixing_plan(
            self,
            plan: subsurface_bindings.PoissonMixingPlan,
            n_formed: NDArray[np.float64],
            seed: int,
        ) -> int: ...
        def age_distribution(
            self,
            material: str,
            depth: float,
            face_indices: NDArray[np.int64] | None = None,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
        def surface_fraction(
            self,
            material: str,
            depth: float,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def surface_albedo(
            self,
            depth: float,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def regolith_thickness(
            self,
            threshold: float,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def fragmented_thickness(
            self,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def material_thickness(
            self,
            material: str,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def surface_fragmented_fraction(
            self,
            depth: float,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def sample_core(
            self,
            face_index: int,
            max_depth: float,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]: ...
        def layer_counts(self) -> NDArray[np.uint64]: ...
        def material_volumes_above_datum(
            self,
            face_area: NDArray[np.float64],
            face_elevation: NDArray[np.float64],
            datum: float,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def explicit_material_volumes(
            self,
            face_area: NDArray[np.float64],
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def to_ragged(self) -> surface_bindings.RaggedFaceData: ...
        @staticmethod
        def from_ragged(ragged: surface_bindings.RaggedFaceData) -> subsurface_bindings.CompositionStack: ...

class surface_bindings:
    class SphericalKDTree:
        def __init__(self, lon_deg: NDArray[np.float64], lat_deg: NDArray[np.float64]) -> None: ...
        def query_nearest(self, lon_deg: float, lat_deg: float) -> int: ...
        def query_nearest_batch(
            self,
            lon_deg: NDArray[np.float64],
            lat_deg: NDArray[np.float64],
        ) -> NDArray[np.int64]: ...
        def query_radius(self, lon_deg: float, lat_deg: float, radius_rad: float) -> NDArray[np.int64]: ...

    class RaggedFaceData:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        @staticmethod
        def from_dense_u64(
            dense: NDArray[np.uint64],
            attrs: dict[str, Any] | None = None,
        ) -> surface_bindings.RaggedFaceData: ...
        def to_csr_u64(self) -> tuple[NDArray[np.uint64], NDArray[np.uint64]]: ...

    class SurfaceStore:
        def __init__(
            self,
            path: str,
            shard_size: int | None = None,
            storage_precision: float | None = None,
        ) -> None: ...
        def get_saved_interval_numbers(self) -> list[int]: ...
        def get_time_variables(self, interval: int | None = None) -> dict[int, dict[str, float]]: ...
        def save_static(self, static_vars: dict[str, Any]) -> None: ...
        def save_interval(
            self,
            interval: int,
            dynamic_vars: dict[str, Any],
            time_variables: dict[str, float],
        ) -> None: ...
        def save_ragged_interval(self, interval: int, ragged_map: dict[str, Any]) -> None: ...
        def load_interval(self, interval: int) -> dict[str, Any]: ...
        def load_ragged_interval(self, interval: int) -> dict[str, Any]: ...

    @staticmethod
    def build_surface_grid(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def save_grid_store(*args: Any, **kwargs: Any) -> None: ...
    @staticmethod
    def load_surface_grid(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def read_grid_attrs(path: str | Path) -> dict[str, Any]: ...
    @staticmethod
    def save_grid_region(*args: Any, **kwargs: Any) -> None: ...
    @staticmethod
    def load_grid_region(path: str | Path, name: str) -> dict[str, Any] | None: ...
    @staticmethod
    def build_icosphere_voronoi(
        grid_level: int,
        fill_value: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]: ...
    @staticmethod
    def build_spherical_voronoi_from_hull(
        points: NDArray[np.float64],
        simplices: NDArray[np.int32],
        tolerance: float,
        fill_value: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]: ...
    @staticmethod
    def distribute_points_deserno(
        distance: float,
        radius: float,
        lon_range: tuple[float, float],
        lat_range: tuple[float, float],
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def merge_coincident_nodes(
        node_lon: NDArray[np.float64],
        node_lat: NDArray[np.float64],
        face_node_connectivity: NDArray[np.int64],
        tolerance: float,
        fill_value: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]] | None: ...
    @staticmethod
    def apply_diffusion(*args: Any, **kwargs: Any) -> None: ...
    @staticmethod
    def build_local_connectivity(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def build_region_indices(*args: Any, **kwargs: Any) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]: ...
    @staticmethod
    def build_region_indices_batch(*args: Any, **kwargs: Any) -> list[tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]]: ...
    @staticmethod
    def prepare_regions_batch(*args: Any, **kwargs: Any) -> list[Any]: ...
    @staticmethod
    def compute_distances(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_bearings(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_distances_and_bearings(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def compute_edge_distances(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_location_from_distance_bearing(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_radial_gradient(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_azimuthal_gradient(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_slope(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def interpolate_node_elevation_from_faces(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def reference_surface(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def remap_connectivity_to_local(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def reset_radial_distances(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def slope_collapse(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def slope_collapse_field(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def turbulence_noise(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
