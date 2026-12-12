"""Type stubs for the compiled Rust extension module ``cratermaker.bindings``."""

from __future__ import annotations

from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import NDArray

class counting_bindings:
    D_OVER_D_CUTOFF: float
    TAG_EXTENT: float
    COUNTING_N_LAYER: int
    MIN_FACE_FOR_COUNTING: int
    MELOSH_GEOM_SATURATION_COEF: float
    NEQ1_GEOM_SATURATION_COEF: float
    HARTMANN_EQUILIBRIUM_FACTOR: float
    DEFAULT_SHARD_SIZE: int
    DEFAULT_SASH_N_POINTS: int
    DEFAULT_SASH_BINS_PER_DECADE: float
    DEFAULT_SASH_GROWTH_RATE: float
    DEFAULT_SASH_MIN_COUNT: int
    DEFAULT_SASH_N_SHIFTS: int
    DEFAULT_SASH_N_ITERATIONS: int
    DEFAULT_SASH_SMALLEST_BIN_MIN_FRACTION: float
    COUNTED_SIMPLE: int
    COUNTED_NON_SIMPLE: int
    COUNTED_UNKNOWN: int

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
        def evaluate_one(self, crater: Any) -> tuple[float, float]: ...

    class CountingStore:
        def __init__(self, store_dir: str, shard_size: int | None = 50) -> None: ...
        def save_interval(
            self,
            interval: int,
            observed: tuple[NDArray[np.uint64], dict[str, Any]] | None = None,
            emplaced: tuple[NDArray[np.uint64], dict[str, Any]] | None = None,
            time_variables: dict[str, float] | None = None,
            flush: bool = True,
        ) -> None: ...
        def save_craters_interval(
            self,
            interval: int,
            observed: Any = None,
            emplaced: Any = None,
            time_variables: dict[str, float] | None = None,
            flush: bool = True,
        ) -> bool: ...
        def flush(self) -> None: ...
        def get_saved_interval_numbers(self) -> tuple[list[int], list[int]]: ...
        def get_time_variables(self, interval: int | None = None) -> dict[int, dict[str, float]]: ...
        def truncate_from(self, interval: int) -> None: ...
        def load_observed(
            self,
            interval: int,
            columns: Sequence[str] | None = None,
        ) -> tuple[NDArray[np.uint64], dict[str, Any]]: ...
        def load_emplaced(
            self,
            interval: int,
            columns: Sequence[str] | None = None,
        ) -> tuple[NDArray[np.uint64], dict[str, Any]]: ...

    @staticmethod
    def craters_to_table(
        craters: Any,
    ) -> tuple[NDArray[np.uint64], dict[str, Any]] | None: ...

    @staticmethod
    def measure_morphometry_region(
        region: Any,
        crater: Any,
        *,
        fast: bool = False,
        fit_range: tuple[float, float] = (0.0, 2.5),
        plane_annulus: tuple[float, float] = (2.4, 3.0),
        n_radial_bins: int = 200,
        warp_to_rim: bool = True,
        tare_ejecta_in_plane: bool = True,
        use_tags: bool = True,
        require_tags: bool = False,
        fit_rim: bool = True,
        fit_vars: Sequence[str] | None = None,
        update_crater: bool = False,
        transition_diameter: float = ...,
    ) -> dict[str, Any]: ...
    @staticmethod
    def measure_morphometry_single(
        crater: Any,
        seed_face: int,
        face_elevation: NDArray[np.float64],
        face_area: NDArray[np.float64],
        face_lon: NDArray[np.float64],
        face_lat: NDArray[np.float64],
        face_face_connectivity: NDArray[np.int64],
        surface_radius: float,
        *,
        crater_tags: surface_bindings.RaggedFaceData | None = None,
        allowed_faces: Any = None,
        fast: bool = False,
        fit_range: tuple[float, float] = (0.0, 2.5),
        plane_annulus: tuple[float, float] = (2.4, 3.0),
        n_radial_bins: int = 200,
        warp_to_rim: bool = True,
        tare_ejecta_in_plane: bool = True,
        use_tags: bool = True,
        require_tags: bool = False,
        fit_rim: bool = True,
        fit_vars: Sequence[str] | None = None,
        update_crater: bool = False,
        transition_diameter: float = ...,
    ) -> dict[str, Any]: ...
    @staticmethod
    def measure_morphometry_batch(
        craters: Sequence[Any],
        face_elevation: NDArray[np.float64],
        face_area: NDArray[np.float64],
        face_lon: NDArray[np.float64],
        face_lat: NDArray[np.float64],
        face_face_connectivity: NDArray[np.int64],
        surface_radius: float,
        *,
        crater_tags: surface_bindings.RaggedFaceData | None = None,
        crater_id_offsets: NDArray[np.uint64] | None = None,
        crater_id_values: NDArray[np.uint64] | None = None,
        allowed_faces: Any = None,
        seed_faces: NDArray[np.int64] | None = None,
        fast: bool = False,
        fit_range: tuple[float, float] = (0.0, 2.5),
        plane_annulus: tuple[float, float] = (2.4, 3.0),
        n_radial_bins: int = 200,
        warp_to_rim: bool = True,
        tare_ejecta_in_plane: bool = True,
        use_tags: bool = True,
        require_tags: bool = False,
        fit_rim: bool = True,
        fit_vars: Sequence[str] | None = None,
        update_crater: bool = False,
        transition_diameter: float = ...,
    ) -> list[dict[str, Any] | None]: ...
    @staticmethod
    def tally_craters(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def run_tally(*args: Any, **kwargs: Any) -> tuple[list[int], NDArray[np.float64], list[int]] | None: ...
    @staticmethod
    def remove_crater_ids(*args: Any, **kwargs: Any) -> None: ...
    @staticmethod
    def tag_and_cookie_cut_crater(*args: Any, **kwargs: Any) -> bool: ...
    @staticmethod
    def tag_and_cookie_cut_craters_batch(*args: Any, **kwargs: Any) -> int: ...
    @staticmethod
    def completeness_diameter(min_face_area: float) -> float: ...
    @staticmethod
    def equilibrium_models() -> list[tuple[str, float, str]]: ...
    @staticmethod
    def normalize_presentation(presentation: str) -> str: ...
    @staticmethod
    def validate_sfd_method(presentation: str, method: str) -> str: ...
    @staticmethod
    def compute_count_errors(
        counts: NDArray[np.float64],
        method: str = "gamma_log",
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def make_diameter_bins(
        d_min: float,
        d_max: float,
        binning: str = "root-2",
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def compute_cumulative(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def compute_differential(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def compute_relative(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def compute_hartmann(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def geometric_saturation_sfd(
        diameters: NDArray[np.float64],
        presentation: str = "cumulative",
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def cumulative_stencil_to_presentation(
        diameters: NDArray[np.float64],
        n_cum: NDArray[np.float64],
        n_lo: NDArray[np.float64],
        n_hi: NDArray[np.float64],
        eps: float,
        presentation: str,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def r_to_csfd_quadrature_nodes(
        d_start: float,
        d_lim: float,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def r_to_csfd_integrate(
        mids: NDArray[np.float64],
        widths: NDArray[np.float64],
        r_vals: NDArray[np.float64],
    ) -> float: ...
    @staticmethod
    def cumulative_stencil_grid(
        diameters: NDArray[np.float64],
        eps: float = 1e-4,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def equilibrium_sfd(
        diameters: NDArray[np.float64],
        presentation: str = "cumulative",
        model: str | float | None = None,
    ) -> tuple[NDArray[np.float64], str]: ...
    @staticmethod
    def clean_diameters(
        diameters: NDArray[np.float64],
        d_min: float | None = None,
        d_max: float | None = None,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def resolve_diameters_from_columns(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def filter_diameters_in_cap(
        diameters: NDArray[np.float64],
        lons_deg: NDArray[np.float64],
        lats_deg: NDArray[np.float64],
        center_lon_deg: float,
        center_lat_deg: float,
        max_radius_m: float,
        surface_radius_m: float,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def coalesce_crater_export_columns(*args: Any, **kwargs: Any) -> dict[str, NDArray[np.float64]]: ...

class basicmoon_bindings:
    SUBPIXEL_DC_MIN_M: float
    DEFAULT_CRITICAL_SLOPE_ANGLE: float
    DEFAULT_DIFFUSION_CRITICAL_SLOPE_ANGLE: float
    VALID_DIAMETER_MIN: float
    VALID_DIAMETER_MAX: float
    DEFAULT_DEGRADATION_FE: float
    DEFAULT_EJECTA_SOFTEN_FACTOR: float
    DEFAULT_DEG_RB: float
    DEFAULT_DEG_PSI_1: float
    DEFAULT_DEG_PSI_2: float
    DEFAULT_DEG_DELTA: float
    DEFAULT_DEG_FACTOR: float
    DEFAULT_DEG_KV1: float
    DEFAULT_DEG_NEQ1: float
    DEFAULT_DEG_ETA: float
    DEFAULT_DEG_GAMMA: float
    DEFAULT_DEG_BETA: float
    DEFAULT_RAY_MODEL: str
    DEFAULT_RAY_NMAX: int
    DEFAULT_RAY_NPATT: int
    DEFAULT_MINTON19_RAY_NMAX: int
    DEFAULT_MINTON19_RAY_NPATT: int
    DEFAULT_RAY_REDUCTION: float
    DEFAULT_RAY_P: float
    DEFAULT_RAY_Q: int
    DEFAULT_BALLISTIC_MU: float

    @staticmethod
    def ballistic_ejecta_landing(
        radial_distances: NDArray[np.float64],
        proj_x: NDArray[np.float64],
        proj_y: NDArray[np.float64],
        surface_elevation: NDArray[np.float64],
        plane: tuple[float, float, float],
        transient_radius: float,
        mu: float | None = None,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]: ...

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
    def deg_kd1(
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> float: ...
    @staticmethod
    def subpixel_degradation_quadrature(
        dc_min: float,
        dc_max: float,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def subpixel_degradation_log_diff_quadrature(
        dc_min: float,
        dc_max: float,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def morphometry_parameter_names() -> list[str]: ...
    @staticmethod
    def sample_basicmoon_morphometry(*args: Any, **kwargs: Any) -> list[float]: ...
    @staticmethod
    def sample_new_craters(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def nominal_relief(diameter: float, simple: bool) -> float: ...
    @staticmethod
    def ray_intensity(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def ray_patterns(
        *args: Any,
        **kwargs: Any,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def resolve_ray_rotation_rad(
        r_target: float,
        target_bearing_rad: float,
        crater_diameter: float,
        seed: int,
        fe: float | None = None,
        ray_params: dict[str, float] | None = None,
        ray_model: str | None = None,
    ) -> float: ...
    @staticmethod
    def rmax(
        crater: Any,
        minimum_thickness: float,
        feature: str,
        lower_limit: float,
        upper_limit: float,
        min_face_area: float | None = None,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> float: ...
    @staticmethod
    def rmax_batch(
        craters: Sequence[Any],
        minimum_thickness: float,
        ejecta_truncation: float | None,
        max_radius: float,
        min_face_area: float | None = None,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def expand_bin_kdiff(
        n_face: int,
        bin_indices: Sequence[NDArray[np.int64]],
        bin_values: NDArray[np.float64],
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def form_craters(*args: Any, **kwargs: Any) -> list[tuple[float, float | None]]: ...
    @staticmethod
    def form_craters_prepared(*args: Any, **kwargs: Any) -> list[tuple[float, float | None]]: ...
    class OverlapReservationTracker:
        def __init__(self) -> None: ...
        def begin_batch(self) -> None: ...
        def try_reserve(
            self,
            nodes: NDArray[np.int64],
            faces: NDArray[np.int64],
        ) -> bool: ...

    @staticmethod
    def solve_ejecta_volume_balance(*args: Any, **kwargs: Any) -> tuple[float, float]: ...

class realmoon_bindings:
    class PreparedHfieldJob: ...

    class HfieldModel:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        @staticmethod
        def from_dataset(
            morphology_types: Sequence[str],
            diameters_m: NDArray[np.float64],
            k_nodes: NDArray[np.int64],
            eigenvalue: NDArray[np.float64],
            eigenvector: NDArray[np.float32],
            variance: NDArray[np.float64],
        ) -> realmoon_bindings.HfieldModel: ...
        def prepare_crater_emplace_job(
            self,
            crater: Any,
            morphology_type: str,
            diameter: float,
            lunar_diameter_scale: float,
            pix: float,
            has_scarp: bool,
            hfield_seed: int | None,
            fallback_rng: Any,
        ) -> realmoon_bindings.PreparedHfieldJob: ...
        def prepare_crater_job(
            self,
            crater: Any,
            morphology_type: str,
            diameter: float,
            lunar_diameter_scale: float,
            pix: float,
            hfield_seed: int | None,
            fallback_rng: Any,
        ) -> tuple[
            tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]] | None,
            realmoon_bindings.PreparedHfieldJob,
        ]: ...
        def execute_prepared_batch(
            self,
            jobs: Sequence[realmoon_bindings.PreparedHfieldJob],
        ) -> list[tuple[NDArray[np.float64], NDArray[np.float64], float]]: ...
        def draw_scarp_outline(
            self,
            crater: Any,
            has_scarp: bool,
            lunar_diameter_scale: float,
            hfield_seed: int | None,
            fallback_rng: Any,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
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
    def form_craters_prepared(*args: Any, **kwargs: Any) -> list[tuple[float, float | None]]: ...
    @staticmethod
    def realmoon_profile(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def sample_realmoon_peak(*args: Any, **kwargs: Any) -> dict[str, Any]: ...

class montecarlo_bindings:
    @staticmethod
    def impact_angles(rng: Any, n: int) -> NDArray[np.float64]: ...
    @staticmethod
    def impact_directions(rng: Any, n: int) -> NDArray[np.float64]: ...
    @staticmethod
    def impact_velocities(
        rng: Any,
        mean: float,
        n: int,
        escape: float | None = None,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def random_locations(
        rng: Any,
        n: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def random_locations_on_faces(
        rng: Any,
        face_node_connectivity: NDArray[np.int64],
        node_x: NDArray[np.float64],
        node_y: NDArray[np.float64],
        node_z: NDArray[np.float64],
        faces: NDArray[np.int64],
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def truncated_normal(
        rng: Any,
        loc: float,
        scale: float,
        lower: float,
        upper: float,
        n: int,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def spanning_diameter_range(diameters: NDArray[np.float64]) -> tuple[float, float]: ...
    @staticmethod
    def population_grids(
        time_start: float,
        time_end: float,
        dmin: float,
        dmax: float,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def sample_diameters(
        rng: Any,
        diameters: NDArray[np.float64],
        cumulative: NDArray[np.float64],
        n: int,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def sample_population_times(
        rng: Any,
        times: NDArray[np.float64],
        diameters: NDArray[np.float64],
        cumulative: NDArray[np.float64],
        query: NDArray[np.float64],
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def sample_population(
        rng: Any,
        times: NDArray[np.float64],
        diameters: NDArray[np.float64],
        cumulative: NDArray[np.float64],
        area: float,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

class production_bindings:
    DEFAULT_POWERLAW_CRATER_N1: float
    DEFAULT_POWERLAW_CRATER_SLOPE: float
    DEFAULT_POWERLAW_PROJ_N1: float
    DEFAULT_POWERLAW_PROJ_SLOPE: float
    ZAHNLE_DEFAULT_NJ15: float
    DSTD_M: float
    QMC_ANCHOR_UNANCHORED: int
    QMC_ANCHOR_ND: int
    QMC_ANCHOR_N1: int
    QMC_ANCHOR_TIME: int
    BRENTQ_XTOL: float
    BRENTQ_RTOL: float
    BRENTQ_MAXITER: int

    class ProductionModel:
        @property
        def generator_type(self) -> str: ...
        @property
        def valid_time(self) -> tuple[float | None, float | None]: ...
        @property
        def parameters(self) -> dict[str, Any]: ...
        @staticmethod
        def neukum(version: str, flux_multiplier: float = 1.0) -> production_bindings.ProductionModel: ...
        @staticmethod
        def robbins(fit: str) -> production_bindings.ProductionModel: ...
        @staticmethod
        def power_law(
            n1_coef: float,
            slope: float,
            projectile: bool = False,
        ) -> production_bindings.ProductionModel: ...
        @staticmethod
        def zahnle(
            version: str,
            case: str,
            decay: bool,
            nj_15: float,
            target_radius: float,
        ) -> production_bindings.ProductionModel: ...
        @staticmethod
        def kuiper_belt(version: str, decay: bool) -> production_bindings.ProductionModel: ...
        def csfd(self, diameter: NDArray[np.float64]) -> NDArray[np.float64]: ...
        def chronology(
            self,
            time_start: NDArray[np.float64],
            time_end: NDArray[np.float64],
        ) -> NDArray[np.float64]: ...
        def age_from_d_n(
            self,
            diameter: NDArray[np.float64],
            cumulative_number_density: NDArray[np.float64],
        ) -> NDArray[np.float64]: ...
        def d_from_n_age(
            self,
            cumulative_number_density: NDArray[np.float64],
            time_start: float | NDArray[np.float64],
            time_end: float | NDArray[np.float64],
        ) -> NDArray[np.float64]: ...
        def sample_times(
            self,
            rng: Any,
            time_start: float,
            time_end: float,
            diameters: NDArray[np.float64],
        ) -> NDArray[np.float64]: ...
        def sample(
            self,
            rng: Any,
            time_start: float,
            time_end: float,
            diameter_range: tuple[float, float],
            area: float,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...

    @staticmethod
    def neukum_sfd_tables() -> dict[str, list[float]]: ...
    @staticmethod
    def neukum_projectile_flux_ratios() -> dict[str, float]: ...
    @staticmethod
    def zahnle_pec() -> dict[str, float]: ...
    @staticmethod
    def kuiper_belt_elbow_fluxes() -> dict[str, float]: ...
    @staticmethod
    def robbins_fits() -> dict[str, tuple[float, float, float, float]]: ...
    @staticmethod
    def protected_zone_mask(
        diameters: NDArray[np.float64],
        lons_deg: NDArray[np.float64],
        lats_deg: NDArray[np.float64],
        times: NDArray[np.float64] | None,
        protected_zones: Sequence[dict[str, Any]],
        body_radius: float,
    ) -> NDArray[np.bool_]: ...
    @staticmethod
    def quasimc_merge_order(
        rng_diameters: NDArray[np.float64],
        rng_times: NDArray[np.float64],
        qmc_diameters: NDArray[np.float64],
        qmc_times: NDArray[np.float64],
        qmc_in_zone: NDArray[np.bool_],
    ) -> list[tuple[bool, int]]: ...
    @staticmethod
    def solve_quasimc_times_model(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def solve_quasimc_times_custom(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def brentq(
        f: Callable[[float], float],
        xa: float,
        xb: float,
        xtol: float = ...,
        rtol: float = ...,
        maxiter: int = ...,
    ) -> float: ...

class rootfind_bindings:
    BRENTQ_XTOL: float
    BRENTQ_RTOL: float
    BRENTQ_MAXITER: int

    @staticmethod
    def brentq(
        f: Callable[[float], float],
        xa: float,
        xb: float,
        xtol: float = ...,
        rtol: float = ...,
        maxiter: int = ...,
    ) -> float: ...

class rng_bindings:
    class Rng:
        def __init__(self, seed: int | None = None, stream: int = 0) -> None: ...
        @property
        def state(self) -> dict[str, Any]: ...
        @state.setter
        def state(self, value: dict[str, Any]) -> None: ...
        def random(self, size: int | Sequence[int] | None = None) -> Any: ...
        def standard_normal(self, size: int | Sequence[int] | None = None) -> Any: ...
        def integers(
            self,
            low: int,
            high: int | None = None,
            size: int | Sequence[int] | None = None,
        ) -> Any: ...
        def poisson(
            self,
            lam: float = 1.0,
            size: int | Sequence[int] | None = None,
        ) -> Any: ...
        def choice_indices(
            self,
            n: int,
            size: int | Sequence[int] | None = None,
            replace: bool = True,
            p: NDArray[np.float64] | None = None,
        ) -> Any: ...

    @staticmethod
    def crater_id(values: Sequence[float | None]) -> int: ...
    @staticmethod
    def crater_ids(values: NDArray[np.float64]) -> NDArray[np.uint64]: ...
    @staticmethod
    def crater_id_fields() -> list[str]: ...

class scaling_bindings:
    LUNAR_TRANSITION_DIAMETER: float
    LUNAR_ICE_TRANSITION_DIAMETER: float
    MULTIRING_TRANSITION_RATIO: float

    class FinalScaling:
        def __init__(self, *args: Any, **kwargs: Any) -> None: ...
        @staticmethod
        def montecarlo(
            gravity: float,
            transition_scale_type: str,
            multiring_transition: float | None = None,
        ) -> scaling_bindings.FinalScaling: ...
        @staticmethod
        def ctem(
            gravity: float,
            transition_scale_type: str,
            multiring_transition: float | None = None,
        ) -> scaling_bindings.FinalScaling: ...
        def diameter_limit(
            self,
            smallest: bool,
            k1: float,
            mu: float,
            ybar: float,
            target_density: float,
            gravity: float,
            projectile_density: float,
            mean_velocity: float,
            crater_diameter: float | None = None,
            projectile_diameter: float | None = None,
            min_crater_d: float = 0.0,
            max_crater_d: float = ...,
        ) -> float: ...
        def nominal_final_to_projectile(
            self,
            final_diameters: NDArray[np.float64],
            k1: float,
            mu: float,
            ybar: float,
            target_density: float,
            projectile_density: float,
            gravity: float,
            vertical_velocity: float,
        ) -> NDArray[np.float64]: ...
        def nominal(self) -> tuple[float, float, float, float]: ...
        def draw(self, rng: Any) -> tuple[float, float, float, float]: ...
        def morphology_type(self, rng: Any, diameter: float, monte_carlo: bool) -> str: ...
        @staticmethod
        def final_to_transient(
            factors: tuple[float, float, float, float],
            diameter: float,
            morphology_type_name: str,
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
        def diameter_limit(
            self,
            smallest: bool,
            crater_diameter: float | None = None,
            projectile_diameter: float | None = None,
            min_crater_d: float = 0.0,
            max_crater_d: float = ...,
        ) -> float: ...
        def sample(self, rng: Any, kind: str, sizes: NDArray[np.float64]) -> dict[str, Any]: ...
        def sample_one(
            self,
            rng: Any,
            kind: str,
            size: float,
            velocity: float | None = None,
            angle: float | None = None,
            direction: float | None = None,
            morphology_type: str | None = None,
        ) -> dict[str, Any]: ...

    @staticmethod
    def material_catalogue() -> dict[str, dict[str, float]]: ...
    @staticmethod
    def projectile_to_transient(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def transient_to_projectile(*args: Any, **kwargs: Any) -> float: ...
    @staticmethod
    def transition_diameter_from_gravity(
        gravity: float,
        transition_scale_type: str,
    ) -> float: ...

class subsurface_bindings:
    SEC_MAX_FRAC: float
    SEC_D_MIN: float
    SEC_H_RATIO: float
    SEC_KP1: float
    DEFAULT_MATERIAL_DENSITY: float
    DEFAULT_MATERIAL_CONDUCTIVITY: float
    DEFAULT_MATERIAL_ALBEDO: float
    DEFAULT_REGOLITH_THRESHOLD: float
    DEFAULT_GLASS_FRACTION: float
    DEFAULT_GLASS_ONSET_RADIUS_RATIO: float
    DEFAULT_SHOCK_RADIUS_RATIO: float
    DEFAULT_MELT_ENERGY_J_KG: float
    DEFAULT_AGE_SAMPLE_DEPTH_M: float
    DEFAULT_AGE_SIGMA_MA: float
    DEFAULT_AGE_PDF_POINTS: int
    DEFAULT_EXCAVATION_RATIO: float
    DEFAULT_SECONDARY_MIXING_FACTOR: float
    DEFAULT_MAX_LAYERS_PER_FACE: int
    DEFAULT_MIN_LAYER_THICKNESS_M: float
    DEFAULT_MERGE_TOLERANCE_M: float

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
        def n_face(self) -> int: ...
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
        def add_material(
            self,
            name: str,
            bulk_density: float = ...,
            conductivity: float = ...,
            albedo: float = ...,
            flow: bool = False,
            track_age: bool = False,
        ) -> int: ...
        def set_basement(self, material: str, fragmented: float = 0.0) -> None: ...
        def set_basement_per_face(
            self,
            basement_ids: NDArray[np.int64],
            fragmented: float = 0.0,
        ) -> None: ...
        def add_initial_layer(
            self,
            material: str,
            thicknesses: NDArray[np.float64],
            fragmented: float = 0.0,
        ) -> None: ...
        def set_age_bins(self, time_start: float, time_end: float, bin_width: float) -> None: ...
        def set_glass_production(self, *args: Any, **kwargs: Any) -> None: ...
        def set_glass_production_model(self, *args: Any, **kwargs: Any) -> None: ...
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
        def apply_vertical_mixing(self, mixing_depths: NDArray[np.float64]) -> None: ...
        def apply_poisson_mixing(
            self,
            face_indices: NDArray[np.int64],
            depths: NDArray[np.float64],
            probs: NDArray[np.float64],
            seed: int,
        ) -> int: ...
        def apply_poisson_mixing_binned(
            self,
            bin_indices: Sequence[NDArray[np.int64]],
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
            depth: float = 0.10,
            face_indices: NDArray[np.int64] | None = None,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
        def age_distribution_pdf(
            self,
            material: str,
            depth: float = 0.10,
            sigma: float = 50.0,
            n_points: int = 601,
            face_indices: NDArray[np.int64] | None = None,
        ) -> tuple[
            NDArray[np.float64],
            NDArray[np.float64],
            NDArray[np.float64],
            NDArray[np.float64],
        ]: ...
        @staticmethod
        def average_age_distributions_pdf(
            centers: NDArray[np.float64],
            runs: Sequence[NDArray[np.float64]],
            sigma: float = 50.0,
            n_points: int = 601,
        ) -> tuple[
            NDArray[np.float64],
            NDArray[np.float64],
            NDArray[np.float64],
        ]: ...
        def surface_fraction(
            self,
            material: str,
            depth: float = 0.0,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def surface_albedo(
            self,
            depth: float = 0.0,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.float64]: ...
        def regolith_thickness(
            self,
            threshold: float = ...,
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
            depth: float = 0.0,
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
        def from_ragged(
            rdata: surface_bindings.RaggedFaceData,
        ) -> subsurface_bindings.CompositionStack: ...

class surface_bindings:
    HIRESLOCAL_PIX_THRESHOLD_FACTOR: float
    GRID_BUILDER_VERSION: str
    DEFAULT_SHARD_SIZE: int

    class DiffusionTopology: ...

    class SurfaceGridHandle:
        def __init__(
            self,
            node_lon: NDArray[np.float64],
            node_lat: NDArray[np.float64],
            face_node_connectivity: NDArray[np.int64],
        ) -> None: ...
        @property
        def n_node(self) -> int: ...
        @property
        def n_face(self) -> int: ...
        @property
        def n_edge(self) -> int: ...
        def face_area(self, radius: float) -> NDArray[np.float64]: ...
        def edge_length(self, radius: float) -> NDArray[np.float64]: ...
        def edge_face_distance(self, radius: float) -> NDArray[np.float64]: ...
        def query_nearest_face(self, lon_deg: float, lat_deg: float) -> int: ...
        def query_nearest_faces(
            self,
            lons_deg: NDArray[np.float64],
            lats_deg: NDArray[np.float64],
        ) -> NDArray[np.int64]: ...
        def query_nearest_node(self, lon_deg: float, lat_deg: float) -> int: ...
        def query_nearest_nodes(
            self,
            lons_deg: NDArray[np.float64],
            lats_deg: NDArray[np.float64],
        ) -> NDArray[np.int64]: ...
        def query_face_radius(
            self,
            lon_deg: float,
            lat_deg: float,
            angle_rad: float,
        ) -> NDArray[np.int64]: ...
        def query_radii_batch(
            self,
            queries: Sequence[tuple[float, float, float]],
        ) -> list[NDArray[np.int64]]: ...
        def is_region_valid(
            self,
            face_indices: NDArray[np.int64],
            node_indices: NDArray[np.int64],
            edge_indices: NDArray[np.int64],
        ) -> bool: ...

    class SphericalKDTree:
        def __init__(
            self,
            x: NDArray[np.float64],
            y: NDArray[np.float64],
            z: NDArray[np.float64],
            radius: float = 1.0,
        ) -> None: ...
        def query_nearest(self, lon_deg: float, lat_deg: float) -> int: ...
        def query_radius(
            self,
            lon_deg: float,
            lat_deg: float,
            angle_rad: float,
        ) -> NDArray[np.int64]: ...
        def query_nearest_many(
            self,
            lons_deg: NDArray[np.float64],
            lats_deg: NDArray[np.float64],
        ) -> NDArray[np.int64]: ...

    class RaggedFaceData:
        @staticmethod
        def scalar(
            n_face: int,
            dtype: str = "uint64",
            attrs: dict[str, Any] | None = None,
        ) -> surface_bindings.RaggedFaceData: ...
        @staticmethod
        def record(
            n_face: int,
            fields: dict[str, str],
            attrs: dict[str, Any] | None = None,
        ) -> surface_bindings.RaggedFaceData: ...
        @staticmethod
        def nested(
            n_face: int,
            outer_fields: dict[str, str],
            inner_field_name: str,
            inner_fields: dict[str, str],
            attrs: dict[str, Any] | None = None,
        ) -> surface_bindings.RaggedFaceData: ...
        @staticmethod
        def from_dense_u64(
            dense: NDArray[np.uint64],
            attrs: dict[str, Any] | None = None,
        ) -> surface_bindings.RaggedFaceData: ...
        @property
        def n_face(self) -> int: ...
        @property
        def attrs(self) -> dict[str, Any]: ...
        def set_attr(self, key: str, value: Any) -> None: ...
        def face_lengths(self) -> NDArray[np.uint64]: ...
        def total_outer_len(self) -> int: ...
        def memory_bytes(self) -> int: ...
        def clear(self) -> None: ...
        def push_u64(self, face_indices: NDArray[np.int64], tag: int) -> None: ...
        def remove_u64(
            self,
            remove_ids: NDArray[np.uint64],
            face_indices: NDArray[np.int64] | None = None,
        ) -> None: ...
        def remove_u64_face_lists(
            self,
            remove_ids: NDArray[np.uint64],
            face_lists: Sequence[NDArray[np.int64]],
        ) -> None: ...
        def unique_u64(
            self,
            face_indices: NDArray[np.int64] | None = None,
        ) -> NDArray[np.uint64]: ...
        def contains_u64(
            self,
            tag: int,
            face_indices: NDArray[np.int64] | None = None,
        ) -> bool: ...
        def set_face_record(self, face_idx: int, cols: dict[str, Any]) -> None: ...
        def set_face_nested(
            self,
            face_idx: int,
            outer_cols: dict[str, Any],
            inner_offsets: NDArray[np.uint64],
            inner_cols: dict[str, Any],
        ) -> None: ...
        def to_csr(
            self,
            face_indices: NDArray[np.int64] | None = None,
        ) -> tuple[
            NDArray[np.uint64],
            dict[str, Any],
            NDArray[np.uint64] | None,
            dict[str, Any],
            str,
            dict[str, Any],
        ]: ...
        def to_awkward(
            self,
            face_indices: NDArray[np.int64] | None = None,
        ) -> Any: ...

    class SurfaceStore:
        def __init__(
            self,
            store_dir: str,
            shard_size: int | None = 50,
            storage_precision: float | None = None,
        ) -> None: ...
        def get_saved_interval_numbers(self) -> list[int]: ...
        def get_time_variables(self, interval: int | None = None) -> dict[int, dict[str, float]]: ...
        def save_static(self, vars: dict[str, Any]) -> None: ...
        def save_interval(
            self,
            interval: int,
            vars: dict[str, Any],
            time_variables: dict[str, float] | None = None,
        ) -> bool: ...
        def load_interval(
            self,
            interval: int,
            var_names: list[str] | None = None,
            include_static: bool = True,
        ) -> dict[str, Any]: ...
        def step_interval(
            self,
            from_interval: int,
            to_interval: int,
            current_state: dict[str, Any],
            var_names: list[str] | None = None,
        ) -> dict[str, Any]: ...
        def truncate_from(self, interval: int) -> None: ...
        def save_ragged_interval(self, interval: int, ragged_dict: dict[str, Any]) -> None: ...
        def save_composition_interval(
            self,
            interval: int,
            key: str,
            composition: subsurface_bindings.CompositionStack,
            ragged_dict: dict[str, Any] | None = None,
        ) -> None: ...
        def list_ragged_names(self, interval: int) -> list[str]: ...
        def load_ragged_interval(
            self,
            interval: int,
            names: list[str] | None = None,
        ) -> dict[str, surface_bindings.RaggedFaceData]: ...

    @staticmethod
    def build_surface_grid(*args: Any, **kwargs: Any) -> dict[str, Any]: ...
    @staticmethod
    def build_surface_grid_with_handle(
        *args: Any, **kwargs: Any
    ) -> tuple[dict[str, Any], surface_bindings.SurfaceGridHandle]: ...
    @staticmethod
    def save_grid_store(*args: Any, **kwargs: Any) -> None: ...
    @staticmethod
    def load_surface_grid(path: str | Path) -> tuple[dict[str, Any], dict[str, Any]]: ...
    @staticmethod
    def load_surface_grid_with_handle(
        path: str | Path,
    ) -> tuple[dict[str, Any], dict[str, Any], surface_bindings.SurfaceGridHandle]: ...
    @staticmethod
    def read_grid_attrs(path: str | Path) -> dict[str, Any]: ...
    @staticmethod
    def save_grid_region(*args: Any, **kwargs: Any) -> None: ...
    @staticmethod
    def load_grid_region(path: str | Path, name: str) -> dict[str, Any] | None: ...
    @staticmethod
    def read_grid_region_sizes(path: str | Path, name: str) -> dict[str, int] | None: ...
    @staticmethod
    def build_icosphere_voronoi(
        gridlevel: int,
        fill_value: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]: ...
    @staticmethod
    def build_spherical_voronoi(
        points: NDArray[np.float64],
        merge_tolerance: float,
        fill_value: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]: ...
    @staticmethod
    def build_spherical_voronoi_from_hull(
        points: NDArray[np.float64],
        simplices: NDArray[np.int32],
        merge_tolerance: float,
        fill_value: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]: ...
    @staticmethod
    def superdomain_pix(
        r: float,
        pix: float,
        local_radius: float,
        slope: float,
        exponent: float,
    ) -> float: ...
    @staticmethod
    def fit_superdomain_parameters(
        target_radius: float,
        pix: float,
        transition_nominal: float,
        scaling: scaling_bindings.FinalScaling | None = None,
        fe: float | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> tuple[float, float]: ...
    @staticmethod
    def rotate_point_cloud(
        points: NDArray[np.float64],
        lon_deg: float,
        lat_deg: float,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def build_hireslocal_face_distribution(
        pix: float,
        local_radius: float,
        target_radius: float,
        local_lon_deg: float,
        local_lat_deg: float,
        slope: float,
        exponent: float,
    ) -> tuple[int, int, NDArray[np.float64]]: ...
    @staticmethod
    def build_superdomain_rings(
        theta_start: float,
        pix: float,
        local_radius: float,
        target_radius: float,
        slope: float,
        exponent: float,
    ) -> NDArray[np.float64]: ...
    @staticmethod
    def geodesic_ellipse_lonlat(
        lon_deg: float,
        lat_deg: float,
        semimajor_m: float,
        semiminor_m: float,
        orientation_deg: float,
        radius_m: float,
        n: int,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]: ...
    @staticmethod
    def normalize_coords(lon_deg: float, lat_deg: float) -> tuple[float, float]: ...
    @staticmethod
    def location_extents_deg(
        lon_deg: float,
        lat_deg: float,
        region_radius_m: float,
        body_radius_m: float,
    ) -> tuple[float, float, float, float]: ...
    @staticmethod
    def lola_cylindrical_url(
        pds_file_resolution: int,
        location: tuple[float, float],
        boundary_offset: tuple[int, int] = (0, 0),
        dem_src: str = "sldem",
    ) -> str: ...
    @staticmethod
    def lola_cylindrical_files(
        resolution: float,
        lat_range: tuple[float, float],
        lon_range: tuple[float, float],
    ) -> tuple[list[str], float]: ...
    @staticmethod
    def lola_polar_files(
        resolution: float,
        lat_range: tuple[float, float],
    ) -> tuple[list[str], float]: ...
    @staticmethod
    def lola_dem_file_list(
        pix: float,
        lat_range: tuple[float, float],
        lon_range: tuple[float, float],
    ) -> tuple[list[str], float]: ...
    @staticmethod
    def default_superdomain_dem_url(
        superdomain_scale_factor: float,
        pix: float,
        target_radius: float,
    ) -> str: ...
    @staticmethod
    def compute_face_bins(
        face_area: NDArray[np.float64],
    ) -> tuple[list[NDArray[np.int64]], list[float], list[int], list[int]]: ...
    @staticmethod
    def extract_slice(
        face_proj_x: NDArray[np.float64],
        face_proj_y: NDArray[np.float64],
        bearing_deg: float = 90.0,
        half_width: float = 1.0,
        max_distance: float | None = None,
        face_indices: NDArray[np.int64] | None = None,
    ) -> tuple[NDArray[np.float64], NDArray[np.int64], NDArray[np.int64]]: ...
    @staticmethod
    def distribute_points_deserno(
        distance: float,
        radius: float = 1.0,
        lon_range: tuple[float, float] = (-180.0, 180.0),
        lat_range: tuple[float, float] = (-90.0, 90.0),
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
    def apply_diffusion(*args: Any, **kwargs: Any) -> NDArray[np.float64]: ...
    @staticmethod
    def build_diffusion_topology(region: Any) -> surface_bindings.DiffusionTopology: ...
    @staticmethod
    def build_local_connectivity(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def build_local_connectivity_from_handle(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def build_region_indices(*args: Any, **kwargs: Any) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]: ...
    @staticmethod
    def build_region_indices_from_handle(*args: Any, **kwargs: Any) -> tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]: ...
    @staticmethod
    def extract_region_indices_from_handle(*args: Any, **kwargs: Any) -> Any: ...
    @staticmethod
    def build_region_indices_batch(*args: Any, **kwargs: Any) -> list[tuple[NDArray[np.int64], NDArray[np.int64], NDArray[np.int64]]]: ...
    @staticmethod
    def prepare_regions_batch(*args: Any, **kwargs: Any) -> list[Any]: ...
    @staticmethod
    def prepare_regions_from_handle(*args: Any, **kwargs: Any) -> list[Any]: ...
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
    @staticmethod
    def lonlat_elev_to_xyz(
        lon_deg: NDArray[np.float64],
        lat_deg: NDArray[np.float64],
        elevation: NDArray[np.float64],
        surface_radius: float,
        extra_offset: NDArray[np.float64] | None = None,
        offset_scale: float = 0.0,
    ) -> NDArray[np.float64]: ...

class target_bindings:
    GRAVITATIONAL_CONSTANT: float
    LUNAR_RADIUS_M: float
    LUNAR_MASS_KG: float
    LUNAR_SURFACE_GRAVITY: float

    @staticmethod
    def target_catalogue() -> dict[str, dict[str, Any]]: ...
    @staticmethod
    def infer_transition_scale_type(material: str) -> str | None: ...
    @staticmethod
    def infer_body_name_from_radius(radius_m: float, rel_tol: float) -> str | None: ...
    @staticmethod
    def surface_gravity(mass: float, radius: float) -> float: ...
    @staticmethod
    def escape_velocity(mass: float, radius: float) -> float: ...
    @staticmethod
    def surface_area(radius: float) -> float: ...
    @staticmethod
    def sphere_volume(radius: float) -> float: ...
    @staticmethod
    def circumference(radius: float) -> float: ...
    @staticmethod
    def default_projectile_model(target_name: str) -> str | None: ...
    @staticmethod
    def default_production_model(
        target_name: str,
        explicit_neukum: bool = False,
        version: str | None = None,
    ) -> tuple[str, str] | None: ...

class projectile_bindings:
    DEFAULT_ASTEROID_DENSITY: float
    DEFAULT_COMET_DENSITY: float
    DEFAULT_GENERIC_DENSITY: float
    DEFAULT_GENERIC_VELOCITY: float
    DEFAULT_NOMINAL_ANGLE: float
    DEFAULT_NOMINAL_DIRECTION: float

    @staticmethod
    def asteroid_velocities() -> dict[str, float]: ...
    @staticmethod
    def comet_velocities() -> dict[str, float]: ...
    @staticmethod
    def sample_projectile_kinematics(*args: Any, **kwargs: Any) -> tuple[float, float, float]: ...

class progress_bindings:
    class TerminalProgress:
        mode: str
        is_interactive: bool

        @staticmethod
        def simulation(
            total_intervals: int,
            initial_interval: int = 0,
            quiet: bool = False,
            leave: bool = True,
        ) -> progress_bindings.TerminalProgress: ...
        @staticmethod
        def task(
            desc: str,
            unit: str = "",
            total: int = 0,
            quiet: bool = False,
            leave: bool = False,
        ) -> progress_bindings.TerminalProgress: ...
        @staticmethod
        def simulation_captured(
            total_intervals: int,
            initial_interval: int = 0,
            mode: str = "tty",
            cols: int = 120,
            ascii: bool = False,
            leave: bool = True,
        ) -> progress_bindings.TerminalProgress: ...
        @staticmethod
        def task_captured(
            desc: str,
            unit: str = "",
            total: int = 0,
            mode: str = "tty",
            cols: int = 120,
            ascii: bool = False,
            leave: bool = False,
        ) -> progress_bindings.TerminalProgress: ...
        def begin_interval(self, interval_1based: int, time_label: str | None = None) -> None: ...
        def begin_emplacement(self, total: int) -> None: ...
        def set_position(self, done: int, total: int) -> None: ...
        def advance(self, delta: int = 1) -> None: ...
        def begin_saving(self, time_label: str | None = None) -> None: ...
        def finish_interval(self, time_label: str | None = None) -> None: ...
        def set_description(self, text: str) -> None: ...
        def log_line(self, text: str, is_stderr: bool = False) -> None: ...
        def redraw(self) -> None: ...
        def finish(self, final_time_label: str | None = None) -> None: ...
        def set_captured_columns(self, cols: int) -> None: ...
        def take_captured_output(self) -> str: ...

    @staticmethod
    def log_terminal_message(text: str, is_stderr: bool = False) -> None: ...
    @staticmethod
    def has_active_progress() -> bool: ...
    @staticmethod
    def is_stderr_interactive_tty() -> bool: ...
    @staticmethod
    def is_stdout_interactive_tty() -> bool: ...
    @staticmethod
    def terminal_columns() -> int: ...

class simulation_bindings:
    class EmplacedBatch:
        def __len__(self) -> int: ...
        def __bool__(self) -> bool: ...
        def extend(self, other: simulation_bindings.EmplacedBatch) -> None: ...
        def ids(self) -> NDArray[np.uint64]: ...
        def diameters_lons_lats(
            self,
        ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]: ...
        def materialize(
            self,
            morphology: Any,
            reuse_observed: dict[int, Any] | None = None,
        ) -> list[Any]: ...

    @staticmethod
    def populate_and_emplace_native(
        *args: Any,
        **kwargs: Any,
    ) -> tuple[simulation_bindings.EmplacedBatch | None, list[Any] | None, bool]: ...
