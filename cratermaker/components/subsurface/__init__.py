"""Subsurface material-tracking component for Cratermaker.

Provides ``Subsurface`` (top-level coordinator attached to ``Simulation``) and
``CompositionModel`` (thin Python wrapper around the Rust ``CompositionStack``).
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import subsurface_bindings
from cratermaker.core.base import ComponentBase

if TYPE_CHECKING:
    from cratermaker.components.surface import LocalSurface, Surface

_RAGGED_KEY = "subsurface_composition"


class CompositionModel:
    """
    Per-face depositional composition stratigraphy backed by Rust ``CompositionStack``.

    Each mesh face maintains a bottom-to-top stack of compositional layers sitting above
    a semi-infinite basement material. Crater formation excavates material from the crater
    cavity and deposits it downrange via either volume-matched inverted stratigraphy
    (``"maxwell_z"`` / ``"inverted_stratigraphy"``) or ``"well_mixed"`` transport.
    """

    def __init__(self, surface: Surface, stack: Any | None = None) -> None:
        self._surface = surface
        self._stack = stack if stack is not None else subsurface_bindings.CompositionStack(int(surface.n_face))
        self._mixing_mode: str = "poisson"
        self._excavation_ratio: float = 0.1
        self._secondary_mixing_factor: float = 0.1
        self._glass_melt_energy: float | None = None

    @property
    def surface(self) -> Surface:
        """The Surface associated with this CompositionModel."""
        return self._surface

    @property
    def materials(self) -> list[dict[str, Any]]:
        """Registered material metadata dictionaries."""
        return self._stack.materials

    @property
    def material_names(self) -> list[str]:
        """Names of all registered materials in index order."""
        return self._stack.material_names

    @property
    def n_materials(self) -> int:
        """Number of registered materials."""
        return int(self._stack.n_materials)

    def add_material(
        self,
        name: str,
        *,
        bulk_density: float = 2800.0,
        conductivity: float = 2.5,
        albedo: float = 0.15,
        flow: bool = False,
        track_age: bool = False,
    ) -> int:
        """
        Register a material in the composition stack.

        Parameters
        ----------
        name : str
            Unique material name (e.g., ``"anorthosite"``, ``"basalt"``).
        bulk_density : float, optional
            Zero-porosity bulk density in kg/m³. Default is 2800.0.
        conductivity : float, optional
            Zero-porosity thermal conductivity in W/(m·K). Default is 2.5.
        albedo : float, optional
            Surface reflectance fraction in ``[0.0, 1.0]`` (0 = black, 1 = white). Default is 0.15.
        flow : bool, optional
            Whether this material flows downhill into topographic lows. Default is False.
        track_age : bool, optional
            Whether to track formation/reset age for this material. Default is False.

        Returns
        -------
        int
            Integer index assigned to the material.
        """
        return int(
            self._stack.add_material(
                name=str(name),
                bulk_density=float(bulk_density),
                conductivity=float(conductivity),
                albedo=float(albedo),
                flow=bool(flow),
                track_age=bool(track_age),
            )
        )

    def set_basement(self, material: str | ArrayLike, *, fragmented: bool | float = False) -> None:
        """
        Set the semi-infinite basement material uniformly or per face.

        Parameters
        ----------
        material : str or array-like
            Either a single registered material name applied to all faces, or a 1D array of
            per-face material names or integer material indices (matching ``surface.n_face``
            or ``surface.local.n_face`` on a ``HiResLocalSurface``).
        fragmented : bool or float, optional
            Initial mechanical state of the basement: ``False`` / ``0.0`` (default) for competent
            bedrock, or ``True`` / ``1.0`` (or a fraction in ``[0, 1]``) for fragmented regolith.
        """
        frag = float(fragmented)
        if isinstance(material, str):
            self._stack.set_basement(material, frag)
            return

        arr = np.asarray(material)
        name_to_id = {n: i for i, n in enumerate(self.material_names)}
        if arr.dtype.kind in ("U", "S", "O"):
            ids = np.array([name_to_id[str(x)] for x in arr.ravel()], dtype=np.int64)
        else:
            ids = np.ascontiguousarray(arr.ravel(), dtype=np.int64)

        full_ids = self._expand_to_global(ids, fill_value=0, dtype=np.int64)
        self._stack.set_basement_per_face(full_ids, frag)

    def add_initial_layer(
        self,
        material: str,
        thickness: float | ArrayLike,
        *,
        fragmented: bool | float = False,
    ) -> None:
        """
        Push a pure initial layer of ``material`` onto the surface.

        Parameters
        ----------
        material : str
            Registered material name.
        thickness : float or array-like
            Uniform thickness (m) or per-face 1D thickness array (matching ``surface.n_face``
            or ``surface.local.n_face`` on a ``HiResLocalSurface``). Faces with ``thickness <= 0``
            are untouched.
        fragmented : bool or float, optional
            Initial mechanical state of the layer: ``False`` / ``0.0`` (default) for competent
            bedrock, or ``True`` / ``1.0`` (or a fraction in ``[0, 1]``) for fragmented regolith.
        """
        if np.ndim(thickness) == 0:
            full_t = np.full(self._surface.n_face, float(thickness), dtype=np.float64)
        else:
            arr = np.ascontiguousarray(np.asarray(thickness, dtype=np.float64).ravel())
            full_t = self._expand_to_global(arr, fill_value=0.0, dtype=np.float64)
        self._stack.add_initial_layer(str(material), full_t, float(fragmented))

    def set_age_bins(
        self,
        *,
        time_start: float = 3000.0,
        time_end: float = 0.0,
        bin_width: float = 50.0,
    ) -> None:
        """Configure age bins (Ma) for age-tracked materials (e.g. Huang et al., 2018: 50 Ma bins over 3 Ga)."""
        self._stack.set_age_bins(float(time_start), float(time_end), float(bin_width))

    def set_production(
        self,
        material: str,
        *,
        model: str = "huang2018_glass",
        glass_fraction: float = 0.05,
        onset_radius_ratio: float = 10.0,
        shock_radius_ratio: float = 1.5,
        melt_energy: float = 3.4e6,
        source_material: str | None = None,
        min_crater_distance: float | None = None,
        max_crater_distance: float | None = None,
    ) -> None:
        """Attach a built-in Tier-1 Rust production & shock/melt destruction rule to ``material``.

        Multiple rules may be registered (one per target glass material), optionally filtered by
        parent lithology (``source_material``) and crater-center distance from the local region
        center (``min_crater_distance`` / ``max_crater_distance`` in meters).

        Parameters
        ----------
        material : str
            Registered target glass material name.
        model : {"huang2018_glass", "cintala_grieve_glass"}, optional
            Built-in impact glass spherule production & Zone I/II/III shock-destruction model
            from Huang et al. (2018) using Abramov et al. (2012) melt scaling.
        glass_fraction : float, optional
            Fraction of excavated melt that quenches into glass spherules. Default is 0.05.
        onset_radius_ratio : float, optional
            Minimum ejecta landing distance in final crater radii (``r / R``) where newly formed
            glass spherules are deposited (Huang et al., 2018: 0, 2.5, 10, or 20). Default is 10.0.
        shock_radius_ratio : float, optional
            Shock-destruction zone radius as a multiple of the melt-zone radius (Zone III > 5 GPa).
            Default is 1.5.
        melt_energy : float, optional
            Specific melting energy ``E_m`` (J/kg) in Abramov et al. (2012). Default is ``3.4e6``.
        source_material : str | None, optional
            Optional registered parent lithology name (e.g. ``"basalt"`` or ``"anorthosite"``).
            If provided, glass is produced in proportion to that material's excavated volume.
            If ``None`` (default), all excavated material contributes.
        min_crater_distance : float | None, optional
            Optional minimum great-circle distance (m) from the crater center to ``surface.local_location``
            for this rule to apply (e.g., ``2 * local_radius`` for exotic glass).
        max_crater_distance : float | None, optional
            Optional maximum great-circle distance (m) from the crater center to ``surface.local_location``
            for this rule to apply (e.g., ``2 * local_radius`` for local glass).
        """
        if str(model).lower() not in ("huang2018_glass", "cintala_grieve_glass", "impact_glass"):
            raise ValueError(
                f"Unknown production model {model!r}; expected 'huang2018_glass' or 'cintala_grieve_glass'"
            )
        self._stack.set_glass_production(
            str(material),
            float(glass_fraction),
            float(onset_radius_ratio),
            float(shock_radius_ratio),
            float(melt_energy),
            str(source_material) if source_material is not None else None,
            float(min_crater_distance) if min_crater_distance is not None else None,
            float(max_crater_distance) if max_crater_distance is not None else None,
        )
        self._glass_melt_energy = float(melt_energy)

    def age_distribution(
        self,
        material: str = "impact glass",
        *,
        depth: float = 0.10,
        sigma: float = 50.0,
        region: LocalSurface | None = None,
        superdomain: bool = False,
    ) -> dict[str, NDArray[np.float64]]:
        """Sample the age distribution of an age-tracked material over the top ``depth`` meters.

        Parameters
        ----------
        material : str, optional
            Registered age-tracked material name. Default is ``"impact glass"``.
        depth : float, optional
            Sampling/scoop depth from the surface downward in meters (e.g. ``0.10`` m for Apollo
            regolith scoops, vs. ``1.0`` m or ``3.0`` m in Huang et al., 2018). Default is 0.10.
        sigma : float, optional
            Gaussian smoothing width (Ma) for the relative probability curve (Huang et al., 2018
            uses ``sigma = 50.0`` Ma). Default is 50.0.
        region : LocalSurface, optional
            Specific region to sample. Defaults to ``surface.local`` on ``HiResLocalSurface``.
        superdomain : bool, optional
            If True, sample all global faces instead of just ``surface.local``. Default is False.

        Returns
        -------
        dict[str, NDArray[np.float64]]
            Dictionary with ``"bin_centers"`` (Ma), ``"abundances"`` (mean volume fraction per bin),
            ``"ages"`` (dense Ma grid for smooth PDF), and ``"relative_probability"`` (Gaussian-smoothed
            relative probability normalized to unit area, matching Huang et al., 2018 Fig. 4).
        """
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        centers, abundances = self._stack.age_distribution(str(material), float(depth), face_indices)
        centers = np.asarray(centers, dtype=np.float64)
        abundances = np.asarray(abundances, dtype=np.float64)

        total = float(abundances.sum())
        ages_grid = np.linspace(0.0, float(centers.max() + 0.5 * (centers[1] - centers[0])) if len(centers) > 1 else 3000.0, 601)
        rel_prob = np.zeros_like(ages_grid)
        if total > 0.0 and sigma > 0.0:
            weights = abundances / total
            # Gaussian kernel sum matching Huang et al. (2018) §2
            diff = ages_grid[:, None] - centers[None, :]
            rel_prob = np.sum(
                weights[None, :] * np.exp(-0.5 * (diff / sigma) ** 2) / (np.sqrt(2.0 * np.pi) * sigma),
                axis=1,
            )
            area = float(np.trapezoid(rel_prob, ages_grid))
            if area > 0.0:
                rel_prob /= area
        return {
            "bin_centers": centers,
            "abundances": abundances,
            "ages": ages_grid,
            "relative_probability": rel_prob,
        }

    def set_transport(self, mode: str = "maxwell_z") -> None:
        """
        Set the crater ejecta transport mode.

        Parameters
        ----------
        mode : {"maxwell_z", "inverted_stratigraphy", "well_mixed"}
            ``"maxwell_z"`` / ``"inverted_stratigraphy"`` (default) uses cumulative
            volume-matched inverted stratigraphy (deep/inner cavity -> distal ejecta/rays).
            ``"well_mixed"`` homogenizes all excavated cavity material.
        """
        self._stack.set_transport_mode(mode)

    def set_compression(
        self,
        *,
        merge_tolerance: float | None = None,
        min_layer_thickness: float | None = None,
        max_layers_per_face: int | None = None,
    ) -> None:
        """Configure layer merging and compression bounds."""
        self._stack.set_compression(
            merge_tolerance=merge_tolerance,
            min_layer_thickness=min_layer_thickness,
            max_layers_per_face=max_layers_per_face,
        )

    def set_mixing(
        self,
        mode: str | None = "poisson",
        *,
        excavation_ratio: float = 0.1,
        secondary_factor: float | None = None,
    ) -> None:
        """
        Configure vertical impact gardening (subpixel primaries + ejecta/ray secondaries).

        Parameters
        ----------
        mode : {"poisson", "none", None}, optional
            - ``"poisson"`` (default): Stochastic Gault (1974) / Costello et al. (2018) Poisson
              overturning model integrated over the subpixel primary SFD, paired with
              Minton et al. (2019) ejecta/ray secondary-crater mixing during crater formation.
            - ``"none"`` or ``None``: Disables both subpixel and secondary vertical mixing.
        excavation_ratio : float, optional
            Simple-crater excavation depth-to-diameter ratio ``alpha = d_exc / D`` used in
            the Gault/Costello Poisson integral. Default is 0.1.
        secondary_factor : float | None, optional
            Multiplier for secondary-crater / ballistic-sedimentation mixing in ejecta blankets
            and rays (``z_sec = secondary_factor * sqrt(2 * K_c)``). Since ``sqrt(2 * K_c)``
            scales with the horizontal secondary crater diameter (Minton et al., 2019) and
            vertical overturn depth is ``~0.1 * D`` (Costello et al., 2018), defaults to ``0.1``
            when ``mode="poisson"`` and ``0.0`` when ``mode="none"``.
        """
        if mode is None or str(mode).lower() == "none":
            self._mixing_mode = "none"
            sec = 0.0 if secondary_factor is None else float(secondary_factor)
        elif str(mode).lower() in ("poisson", "gault", "costello"):
            self._mixing_mode = "poisson"
            sec = 0.1 if secondary_factor is None else float(secondary_factor)
        else:
            raise ValueError(f"Unknown mixing mode {mode!r}; expected 'poisson' or 'none'")
        if excavation_ratio <= 0.0 or sec < 0.0:
            raise ValueError("excavation_ratio must be positive and secondary_factor must be non-negative")
        self._excavation_ratio = float(excavation_ratio)
        self._secondary_mixing_factor = sec
        self._stack.set_secondary_mixing_factor(sec)

    def apply_vertical_mixing(self, mixing_depths: float | ArrayLike) -> None:
        """Vertically homogenize the top ``mixing_depths`` (m) of each face column."""
        if self.n_materials == 0:
            return
        if np.ndim(mixing_depths) == 0:
            full_d = np.full(self._surface.n_face, float(mixing_depths), dtype=np.float64)
        else:
            arr = np.ascontiguousarray(np.asarray(mixing_depths, dtype=np.float64).ravel())
            full_d = self._expand_to_global(arr, fill_value=0.0, dtype=np.float64)
        self._stack.apply_vertical_mixing(full_d)

    def apply_subpixel_poisson_mixing(
        self,
        production: Any,
        time_start: float,
        time_end: float,
        rng: Any | None = None,
    ) -> None:
        """
        Apply stochastic Gault (1974) / Costello et al. (2018) Poisson overturning for subpixel primaries.

        Integrates the differential subpixel crater SFD over ``[time_start, time_end]`` for each
        face-size bin to compute the cumulative overturning probability ``P(>=1 overturn to depth >= z)``
        and samples an independent stochastic mixing depth per face in parallel in Rust.
        """
        if self._mixing_mode != "poisson" or self.n_materials == 0 or time_end >= time_start:
            return

        alpha = self._excavation_ratio
        n_grid = 64
        z_min = max(self._surface.smallest_length, 1e-4)

        for face_indices, dc_max in zip(self._surface.face_bin_indices, self._surface.face_bin_max_sizes, strict=False):
            z_max = alpha * float(dc_max)
            if z_max <= z_min or len(face_indices) == 0:
                continue

            # Log-spaced diameter grid D in [z_min / alpha, dc_max]; corresponding depth grid z = alpha * D
            d_min = z_min / alpha
            d_edges = np.geomspace(d_min, float(dc_max), n_grid + 1)
            # Cumulative crater density N(>D) per m^2 formed in [time_start, time_end]
            n_cum = np.asarray(
                production.function(
                    diameter=d_edges,
                    time_start=time_start,
                    time_end=time_end,
                    cumulative=True,
                    validate_inputs=False,
                ),
                dtype=np.float64,
            )
            # Differential crater count per m^2 in each diameter bin [d_edges[j], d_edges[j+1]]
            dn = np.maximum(n_cum[:-1] - n_cum[1:], 0.0)
            d_mid = np.sqrt(d_edges[:-1] * d_edges[1:])
            r_mid = 0.5 * d_mid
            depths = alpha * d_mid

            # Parabolic bowl overturning area at depth z: A(D, z) = pi * r^2 * max(0, 1 - z / (alpha * D))
            # Broadcast (n_grid depths, n_grid diameter bins) -> vectorized sum
            area_mat = np.pi * (r_mid[None, :] ** 2) * np.maximum(0.0, 1.0 - depths[:, None] / (alpha * d_mid[None, :]))
            lam = area_mat @ dn
            probs = -np.expm1(-np.maximum(lam, 0.0))

            if probs[0] <= 0.0:
                continue

            seed = int(rng.integers(0, 2**63 - 1)) if rng is not None else 0
            fi = np.ascontiguousarray(face_indices, dtype=np.int64)
            self._stack.apply_poisson_mixing(fi, depths, probs, seed)
        self.sync_regolith_to_surface()

    def surface_fraction(
        self,
        material: str,
        depth: float = 0.0,
        *,
        superdomain: bool = False,
        region: LocalSurface | None = None,
    ) -> NDArray[np.float64]:
        """
        Return the surface fraction of ``material`` averaged over the top ``depth`` meters.

        Parameters
        ----------
        material : str
            Registered material name.
        depth : float, optional
            Averaging depth from the surface downward in meters. If ``0.0`` (default),
            returns the top layer's fraction (or basement if no explicit layers exist).
        superdomain : bool, optional
            For ``HiResLocalSurface``, if False (default) returns values for ``surface.local``
            faces (directly matching ``sim.show3d(variable=...)``). If True, returns values
            for all global faces. Ignored if ``region`` is given.
        region : LocalSurface, optional
            If provided, slices directly to ``region``'s faces.

        Returns
        -------
        NDArray[np.float64]
            1D array of material fractions in ``[0, 1]``.
        """
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        return np.asarray(self._stack.surface_fraction(str(material), float(depth), face_indices))

    def surface_albedo(
        self,
        depth: float = 0.0,
        *,
        superdomain: bool = False,
        region: LocalSurface | None = None,
    ) -> NDArray[np.float64]:
        """
        Return the surface albedo (in ``[0, 1]``) averaged over the top ``depth`` meters.

        Parameters
        ----------
        depth : float, optional
            Averaging depth from the surface downward in meters. If ``0.0`` (default),
            uses the top explicit layer (or basement if no explicit layers exist).
        superdomain : bool, optional
            For ``HiResLocalSurface``, if False (default) returns values for ``surface.local``
            faces. If True, returns values for all global faces. Ignored if ``region`` is given.
        region : LocalSurface, optional
            If provided, slices directly to ``region``'s faces.

        Returns
        -------
        NDArray[np.float64]
            1D array of surface albedo values in ``[0, 1]``.
        """
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        return np.asarray(self._stack.surface_albedo(float(depth), face_indices))

    def regolith_thickness(
        self,
        *,
        threshold: float = 0.5,
        region: LocalSurface | None = None,
        superdomain: bool = False,
    ) -> NDArray[np.float64]:
        """Return contiguous surface regolith thickness (m) per face.

        Walks top-down through each column summing layer thicknesses while
        ``fragmented_fraction >= threshold`` (default ``0.5``).
        """
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        return np.asarray(self._stack.regolith_thickness(float(threshold), face_indices))

    def fragmented_thickness(
        self,
        *,
        region: LocalSurface | None = None,
        superdomain: bool = False,
    ) -> NDArray[np.float64]:
        """Return total integrated fragmented (regolith) thickness (m) across all explicit layers."""
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        return np.asarray(self._stack.fragmented_thickness(face_indices))

    def surface_fragmented_fraction(
        self,
        depth: float = 0.0,
        *,
        region: LocalSurface | None = None,
        superdomain: bool = False,
    ) -> NDArray[np.float64]:
        """Return thickness-weighted fragmented fraction over the top ``depth`` meters per face."""
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        return np.asarray(self._stack.surface_fragmented_fraction(float(depth), face_indices))

    def sample_core(
        self,
        *,
        location: tuple[float, float] | None = None,
        face_index: int | None = None,
        max_depth: float = 100.0,
    ) -> dict[str, Any]:
        """
        Extract a virtual drill core at ``location`` (lon, lat in degrees) or ``face_index``.

        Returns
        -------
        dict
            Dictionary with keys ``"face_index"``, ``"thicknesses"``, ``"depths"`` (bottom
            depth of each layer), ``"fractions"`` (dict mapping material name to 1D array),
            ``"fragmented"`` (1D array of fragmented fractions in ``[0, 1]``), and ``"materials"``.
        """
        if face_index is None:
            if location is None:
                raise ValueError("Either location=(lon, lat) or face_index must be provided")
            face_index = int(self._surface.find_nearest_face(location))
        thicks, fracs_2d, frags = self._stack.sample_core(int(face_index), float(max_depth))
        names = self.material_names
        return {
            "face_index": int(face_index),
            "thicknesses": np.asarray(thicks),
            "depths": np.cumsum(thicks),
            "fractions": {name: np.asarray(fracs_2d[:, i]) for i, name in enumerate(names)},
            "fragmented": np.asarray(frags),
            "materials": names,
        }

    def layer_counts(self, *, superdomain: bool = False) -> NDArray[np.uint64]:
        """Return the number of explicit layers on each face."""
        counts = np.asarray(self._stack.layer_counts())
        if not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            idx = self._region_face_indices(self._surface.local)
            return counts[idx]
        return counts

    def material_volumes(
        self,
        *,
        datum: float | None = None,
        superdomain: bool = False,
    ) -> dict[str, float]:
        """Return the total volume [m^3] of each material.

        If ``datum`` is provided, integrates each column from the current surface elevation down to
        ``datum`` (including the underlying semi-infinite basement), which is strictly conserved
        under lateral diffusion, slope collapse, vertical mixing, and layer compression.
        If ``datum`` is ``None``, sums only explicit layers above the basement.
        """
        if not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            idx = self._region_face_indices(self._surface.local)
            area = np.ascontiguousarray(self._surface.local.face_area, dtype=np.float64)
            if datum is not None:
                elev = np.ascontiguousarray(self._surface.local.face_elevation, dtype=np.float64)
                vols = np.asarray(self._stack.material_volumes_above_datum(area, elev, float(datum), idx))
            else:
                vols = np.asarray(self._stack.explicit_material_volumes(area, idx))
        else:
            area = np.ascontiguousarray(self._surface.face_area, dtype=np.float64)
            if datum is not None:
                elev = np.ascontiguousarray(self._surface.face_elevation, dtype=np.float64)
                vols = np.asarray(self._stack.material_volumes_above_datum(area, elev, float(datum), None))
            else:
                vols = np.asarray(self._stack.explicit_material_volumes(area, None))
        return {name: float(vols[i]) for i, name in enumerate(self.material_names)}

    def sync_regolith_to_surface(self, *, threshold: float = 0.5) -> None:
        """Mirror contiguous fragmented regolith thickness onto ``surface.uxds['regolith_thickness']``."""
        if self.n_materials > 0:
            reg = self.regolith_thickness(threshold=threshold, superdomain=True)
            self._surface.add_data(
                data=reg,
                name="regolith_thickness",
                long_name="regolith thickness",
                units="m",
                overwrite=True,
            )

    def sync_to_surface(self) -> None:
        """Pack current composition stacks into ``surface.ragged['subsurface_composition']`` and sync ``regolith_thickness``."""
        if self.n_materials > 0:
            self._surface.add_ragged_data(_RAGGED_KEY, data=self._stack.to_ragged())
            self.sync_regolith_to_surface()

    def load_from_surface(self) -> bool:
        """Restore composition stacks from ``surface.ragged['subsurface_composition']`` if present."""
        if _RAGGED_KEY in self._surface.ragged:
            self._stack = subsurface_bindings.CompositionStack.from_ragged(self._surface.get_ragged(_RAGGED_KEY))
            self._secondary_mixing_factor = float(self._stack.secondary_mixing_factor)
            self._mixing_mode = "none" if self._secondary_mixing_factor <= 0.0 else "poisson"
            return True
        return False

    def _region_face_indices(self, region: LocalSurface) -> NDArray[np.int64]:
        fi = region.face_indices
        if isinstance(fi, slice):
            return np.arange(*fi.indices(self._surface.n_face), dtype=np.int64)
        return np.ascontiguousarray(np.asarray(fi, dtype=np.int64).ravel())

    def _expand_to_global(self, arr: NDArray, fill_value: Any, dtype: Any) -> NDArray:
        if arr.size == self._surface.n_face:
            return np.ascontiguousarray(arr, dtype=dtype)
        if hasattr(self._surface, "local") and self._surface.local is not None:
            local_idx = self._region_face_indices(self._surface.local)
            if arr.size == local_idx.size:
                out = np.full(self._surface.n_face, fill_value, dtype=dtype)
                out[local_idx] = arr
                return out
        raise ValueError(
            f"Array length ({arr.size}) does not match surface n_face ({self._surface.n_face})"
        )

    def __str__(self) -> str:
        counts = self._stack.layer_counts()
        max_l = int(counts.max()) if counts.size else 0
        mean_l = float(counts.mean()) if counts.size else 0.0
        return (
            f"<CompositionModel>\n"
            f"Materials: {', '.join(self.material_names) if self.material_names else '(none)'}\n"
            f"Faces: {self._surface.n_face:,} (layers/face: mean={mean_l:.2f}, max={max_l})\n"
        )


class Subsurface(ComponentBase):
    """
    Top-level coordinator for subsurface material, thermal, and porosity models attached to a ``Surface``.
    """

    _registry: dict[str, type[Subsurface]] = {}

    def __init__(
        self,
        surface: Surface,
        models: Sequence[str] | str | bool = ("composition",),
        reset: bool = True,
        **kwargs: Any,
    ) -> None:
        super().__init__(reset=reset, **kwargs)
        self._surface = surface
        self._composition: CompositionModel | None = None

        if isinstance(models, bool):
            enabled = ["composition"] if models else []
        elif isinstance(models, str):
            enabled = [models]
        else:
            enabled = [str(m).lower() for m in models]

        for name in enabled:
            if name == "composition":
                self._composition = CompositionModel(surface=surface)
            else:
                raise ValueError(
                    f"Unsupported subsurface sub-model {name!r}. Currently implemented: 'composition'."
                )

        if not reset and self._composition is not None:
            self._composition.load_from_surface()

        # Attach to surface so Morphology.form_craters can pass the Rust stack directly
        self._surface._subsurface = self

    @classmethod
    def maker(
        cls,
        subsurface: Subsurface | Sequence[str] | str | bool | None = None,
        surface: Surface | None = None,
        reset: bool = True,
        **kwargs: Any,
    ) -> Subsurface | None:
        """Create or return a ``Subsurface`` coordinator attached to ``surface``."""
        if subsurface is None or subsurface is False:
            return None
        if isinstance(subsurface, Subsurface):
            if surface is not None:
                subsurface._surface = surface
                surface._subsurface = subsurface
            return subsurface
        if surface is None:
            raise ValueError("surface must be provided when constructing Subsurface")
        return cls(surface=surface, models=subsurface, reset=reset, **kwargs)

    @property
    def surface(self) -> Surface:
        """The Surface associated with this Subsurface."""
        return self._surface

    @property
    def composition(self) -> CompositionModel:
        """The depositional CompositionModel sub-model."""
        if self._composition is None:
            raise AttributeError("Composition sub-model is not enabled on this Subsurface")
        return self._composition

    def sync_to_surface(self) -> None:
        """Synchronize all active subsurface sub-models to ``surface.ragged`` before saving."""
        if self._composition is not None:
            self._composition.sync_to_surface()

    def reset(self, **kwargs: Any) -> None:
        """Reset active subsurface stacks to empty."""
        if self._composition is not None:
            mats = self._composition.materials
            self._composition = CompositionModel(surface=self._surface)
            for m in mats:
                self._composition.add_material(**m)

    def __str__(self) -> str:
        parts = ["<Subsurface>"]
        if self._composition is not None:
            parts.append(str(self._composition).rstrip())
        return "\n".join(parts) + "\n"
