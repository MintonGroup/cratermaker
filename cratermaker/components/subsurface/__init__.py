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
        self._mixing_mode: str = "hybrid"
        self._excavation_ratio: float = 0.1
        self._secondary_mixing_factor: float = 0.1
        self._sec_max_frac: float = float(subsurface_bindings.SEC_MAX_FRAC)
        self._sec_d_min: float = float(subsurface_bindings.SEC_D_MIN)
        self._sec_h_ratio: float = float(subsurface_bindings.SEC_H_RATIO)
        self._sec_kp1: float = float(subsurface_bindings.SEC_KP1)
        self._glass_melt_energy: float | None = None
        self._bin_resolution_cache: tuple[NDArray[np.float64], NDArray[np.float64]] | None = None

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

    def memory_bytes(self) -> int:
        """Return estimated in-memory footprint of the Rust composition stack in bytes."""
        return int(self._stack.memory_bytes())

    def add_material(
        self,
        name: str,
        *,
        bulk_density: float = 2800.0,
        conductivity: float = 2.5,
        albedo: float = 0.15,
        flow: bool = False,
        track_age: bool = False,
    ) -> CompositionModel:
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
        CompositionModel
            ``self``, enabling fluent method chaining.
        """
        self._stack.add_material(
            name=str(name),
            bulk_density=float(bulk_density),
            conductivity=float(conductivity),
            albedo=float(albedo),
            flow=bool(flow),
            track_age=bool(track_age),
        )
        return self

    def set_basement(self, material: str | ArrayLike, *, fragmented: bool | float = False) -> CompositionModel:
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
            return self

        arr = np.asarray(material)
        name_to_id = {n: i for i, n in enumerate(self.material_names)}
        if arr.dtype.kind in ("U", "S", "O"):
            ids = np.array([name_to_id[str(x)] for x in arr.ravel()], dtype=np.int64)
        else:
            ids = np.ascontiguousarray(arr.ravel(), dtype=np.int64)

        full_ids = self._expand_to_global(ids, fill_value=0, dtype=np.int64)
        self._stack.set_basement_per_face(full_ids, frag)
        return self

    def add_initial_layer(
        self,
        material: str,
        thickness: float | ArrayLike,
        *,
        fragmented: bool | float = False,
    ) -> CompositionModel:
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
        return self

    def set_age_bins(
        self,
        *,
        time_start: float = 3000.0,
        time_end: float = 0.0,
        bin_width: float = 50.0,
    ) -> CompositionModel:
        """Configure age bins (Ma) for age-tracked materials (e.g. Huang et al., 2018 [#]_: 50 Ma bins over 3 Ga).

        References
        ----------
        .. [#] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Huang, C., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
        """
        self._stack.set_age_bins(float(time_start), float(time_end), float(bin_width))
        return self

    def set_production(
        self,
        material: str,
        *,
        model: str = "huang2018_glass",
        glass_fraction: float | None = None,
        onset_radius_ratio: float | None = None,
        shock_radius_ratio: float = 1.5,
        melt_energy: float = 3.4e6,
        source_material: str | None = None,
        min_crater_distance: float | None = None,
        max_crater_distance: float | None = None,
        crater_name: str | None = None,
    ) -> None:
        """Attach a built-in Tier-1 Rust production & shock/melt destruction rule to ``material``.

        Multiple rules may be registered (one per target glass or impact melt material),
        optionally filtered by parent lithology (``source_material``), crater-center distance
        from the local region center (``min_crater_distance`` / ``max_crater_distance`` in
        meters), and/or specific crater name (``crater_name``, e.g. ``"Copernicus"`` or
        ``"Smythii"``). When a named-crater rule matches an emplaced crater, generic unnamed
        rules are skipped for that crater.

        Parameters
        ----------
        material : str
            Registered target glass or impact melt material name.
        model : {"huang2018_glass", "cintala_grieve_glass", "impact_melt"}, optional
            Built-in impact melt / glass production & Zone I/II/III shock-destruction model
            using Abramov et al. (2012) [#sub_prod_a12]_ & Cintala & Grieve (1998) [#sub_prod_cg98]_ melt scaling:

            - ``"huang2018_glass"`` / ``"cintala_grieve_glass"``: distal impact glass spherules
              only (defaults: ``glass_fraction=0.05``, ``onset_radius_ratio=10.0``; no interior
              melt sheet).
            - ``"impact_melt"``: total impact melt in both ejecta (defaults: ``glass_fraction=1.0``,
              ``onset_radius_ratio=0.0``) and a coherent (``fragmented_fraction=0.0``) interior
              melt sheet ponded in the lowest elevation contours of the crater floor on top of
              the floor breccia lens.
        glass_fraction : float | None, optional
            Fraction of melt converted into ``material``. Defaults to ``1.0`` for
            ``model="impact_melt"`` and ``0.05`` for glass spherule models.
        onset_radius_ratio : float | None, optional
            Minimum ejecta landing distance in final crater radii (``r / R``) where newly formed
            melt/glass is deposited in the ejecta blanket. Defaults to ``0.0`` for
            ``model="impact_melt"`` and ``10.0`` for glass spherule models.
        shock_radius_ratio : float, optional
            Shock-destruction zone radius as a multiple of the melt-zone radius (Zone III > 5 GPa).
            Default is 1.5.
        melt_energy : float, optional
            Specific melting energy ``E_m`` (J/kg) in Abramov et al. (2012) [#sub_prod_a12]_. Default is ``3.4e6``.
        source_material : str | None, optional
            Optional registered parent lithology name (e.g. ``"basalt"`` or ``"anorthosite"``).
            If provided, melt/glass is produced in proportion to that material's volume.
            If ``None`` (default), all target material contributes.
        min_crater_distance : float | None, optional
            Optional minimum great-circle distance (m) from the crater center to ``surface.local_location``
            for this rule to apply (e.g., ``2 * local_radius`` for exotic glass).
        max_crater_distance : float | None, optional
            Optional maximum great-circle distance (m) from the crater center to ``surface.local_location``
            for this rule to apply (e.g., ``2 * local_radius`` for local glass).
        crater_name : str | None, optional
            Optional case-insensitive crater name filter (e.g. ``"Copernicus"``). When matched,
            generic rules with ``crater_name=None`` do not fire for that crater.

        References
        ----------
        .. [#sub_prod_a12] Abramov, O., Wong, S.M., Kring, D.A., 2012. Differential melt scaling for oblique impacts on terrestrial planets. Icarus 218, 906-916. `doi:10.1016/j.icarus.2011.12.022 <https://doi.org/10.1016/j.icarus.2011.12.022>`_
        .. [#sub_prod_cg98] Cintala, M.J., Grieve, R.A.F., 1998. Scaling impact-melt and crater dimensions: Implications for the lunar cratering record. Meteoritics and Planetary Science 33, 889-912. `doi:10.1111/j.1945-5100.1998.tb01695.x <https://doi.org/10.1111/j.1945-5100.1998.tb01695.x>`_
        """
        model_norm = str(model).lower()
        if model_norm == "impact_melt":
            emplace_interior_melt = True
            eff_glass_fraction = 1.0 if glass_fraction is None else float(glass_fraction)
            eff_onset_ratio = 0.0 if onset_radius_ratio is None else float(onset_radius_ratio)
        elif model_norm in ("huang2018_glass", "cintala_grieve_glass", "impact_glass"):
            emplace_interior_melt = False
            eff_glass_fraction = 0.05 if glass_fraction is None else float(glass_fraction)
            eff_onset_ratio = 10.0 if onset_radius_ratio is None else float(onset_radius_ratio)
        else:
            raise ValueError(
                f"Unknown production model {model!r}; expected 'huang2018_glass', 'cintala_grieve_glass', or 'impact_melt'"
            )
        self._stack.set_glass_production(
            str(material),
            eff_glass_fraction,
            eff_onset_ratio,
            float(shock_radius_ratio),
            float(melt_energy),
            str(source_material) if source_material is not None else None,
            float(min_crater_distance) if min_crater_distance is not None else None,
            float(max_crater_distance) if max_crater_distance is not None else None,
            str(crater_name) if crater_name is not None else None,
            emplace_interior_melt,
        )
        self._glass_melt_energy = float(melt_energy)
        return self

    def set_deposit_materials(
        self,
        *,
        ejecta: str | None = None,
        breccia: str | None = None,
    ) -> CompositionModel:
        """
        Designate registered materials into which emplaced crater ejecta and/or floor breccia lenses are converted.

        When ``ejecta`` is set, non-glass host material deposited in crater ejecta blankets is converted into that
        registered material (with ``fragmented_fraction = 1.0``). When ``breccia`` is set, material slumped into
        crater floor breccia lenses is converted into that registered material (with ``fragmented_fraction = 1.0``).
        If either material was registered with ``track_age=True`` and age bins are configured, newly deposited
        layers are tagged with the forming crater's age bin.

        Parameters
        ----------
        ejecta : str | None, optional
            Registered material name for emplaced ejecta blankets, or ``None`` to preserve excavated lithology.
        breccia : str | None, optional
            Registered material name for crater floor breccia lenses, or ``None`` to preserve slumped lithology.

        Returns
        -------
        CompositionModel
            ``self``, enabling fluent method chaining.
        """
        self._stack.set_deposit_materials(
            ejecta=str(ejecta) if ejecta is not None else None,
            breccia=str(breccia) if breccia is not None else None,
        )
        return self

    @property
    def ejecta_material(self) -> str | None:
        """Registered material name assigned to emplaced crater ejecta, or ``None``."""
        return self._stack.ejecta_material

    @property
    def breccia_material(self) -> str | None:
        """Registered material name assigned to crater floor breccia lenses, or ``None``."""
        return self._stack.breccia_material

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
            regolith scoops, vs. ``1.0`` m or ``3.0`` m in Huang et al., 2018 [#sub_age_h18]_). Default is 0.10.
        sigma : float, optional
            Gaussian smoothing width (Ma) for the relative probability curve (Huang et al., 2018 [#sub_age_h18]_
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
            relative probability normalized to unit area, matching Huang et al., 2018 [#sub_age_h18]_ Fig. 4).

        References
        ----------
        .. [#sub_age_h18] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Huang, C., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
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

    def set_transport(self, mode: str = "maxwell_z") -> CompositionModel:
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
        return self

    def set_compression(
        self,
        *,
        merge_tolerance: float | None = None,
        min_layer_thickness: float | None = None,
        max_layers_per_face: int | None = None,
    ) -> CompositionModel:
        """Configure layer merging and compression bounds."""
        self._stack.set_compression(
            merge_tolerance=merge_tolerance,
            min_layer_thickness=min_layer_thickness,
            max_layers_per_face=max_layers_per_face,
        )
        return self

    def set_mixing(
        self,
        mode: str | None = "hybrid",
        *,
        excavation_ratio: float = 0.1,
        secondary_factor: float | None = None,
        sec_max_frac: float | None = None,
        sec_d_min: float | None = None,
        sec_h_ratio: float | None = None,
        sec_kp1: float | None = None,
    ) -> None:
        """
        Configure vertical impact gardening (hybrid primary + equivalent-secondary Poisson overturning).

        Parameters
        ----------
        mode : {"hybrid", "poisson", "primary_only", "none", None}, optional
            - ``"hybrid"`` / ``"poisson"`` / ``"costello"`` (default): Full hybrid model combining
              Gault et al. (1974) [#]_ / Costello et al. (2018) [#]_ subpixel primary Poisson overturning with an
              equivalent ``D^-4`` secondary population derived from Minton et al. (2019)'s [#]_
              degradation function ``K_d(D)`` (both unresolved background secondaries and resolved
              distal ray secondaries) plus Oberbeck (1975) [#]_ syn-depositional ballistic sedimentation.
            - ``"primary_only"`` / ``"gault"``: Subpixel primary SFD Poisson overturning only.
            - ``"none"`` or ``None``: Disables both subpixel and secondary vertical mixing.
        excavation_ratio : float, optional
            Simple-crater excavation depth-to-diameter ratio ``alpha = d_exc / D`` used in
            the primary Gault/Costello Poisson integral. Default is 0.1.
        secondary_factor : float | None, optional
            Scale factor for secondary-crater / ballistic-sedimentation mixing (`0.1` = 1.0x nominal
            Minton-Costello secondary rate; `0.0` disables syn-emplacement mixing). Defaults to
            ``0.1`` when ``mode`` is ``"hybrid"``/``"poisson"`` and ``0.0`` when ``"primary_only"``
            or ``"none"``.

        References
        ----------
        .. [#] Gault, D.E., Hörz, F., Brownlee, D.E., Hartung, J.B., 1974. Mixing of the lunar regolith, in: Proceedings of the 5th Lunar Science Conference. pp. 2365-2386. `ADS <https://ui.adsabs.harvard.edu/abs/1974LPSC....5.2365G/abstract>`_
        .. [#] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
        .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#] Oberbeck, V.R., 1975. The role of ballistic erosion and sedimentation in lunar stratigraphy. Reviews of Geophysics and Space Physics 13, 337-362. `doi:10.1029/RG013i002p00337 <https://doi.org/10.1029/RG013i002p00337>`_
        """
        if mode is None or str(mode).lower() == "none":
            self._mixing_mode = "none"
            sec = 0.0 if secondary_factor is None else float(secondary_factor)
        elif str(mode).lower() in ("hybrid", "poisson", "costello"):
            self._mixing_mode = "hybrid"
            sec = 0.1 if secondary_factor is None else float(secondary_factor)
        elif str(mode).lower() in ("primary_only", "gault"):
            self._mixing_mode = "primary_only"
            sec = 0.0 if secondary_factor is None else float(secondary_factor)
        else:
            raise ValueError(
                f"Unknown mixing mode {mode!r}; expected 'hybrid'/'poisson', 'primary_only', or 'none'"
            )
        if excavation_ratio <= 0.0 or sec < 0.0:
            raise ValueError("excavation_ratio must be positive and secondary_factor must be non-negative")
        self._excavation_ratio = float(excavation_ratio)
        self._secondary_mixing_factor = sec
        self._stack.set_secondary_mixing_factor(sec)
        if sec_max_frac is not None:
            self._sec_max_frac = float(sec_max_frac)
        if sec_d_min is not None:
            self._sec_d_min = float(sec_d_min)
        if sec_h_ratio is not None:
            self._sec_h_ratio = float(sec_h_ratio)
        if sec_kp1 is not None:
            self._sec_kp1 = float(sec_kp1)
        self._stack.set_secondary_mixing_params(
            max_frac=self._sec_max_frac,
            d_min=self._sec_d_min,
            h_ratio=self._sec_h_ratio,
            kp1=self._sec_kp1,
        )
        return self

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

    def _get_radial_resolution_profile(self) -> tuple[NDArray[np.float64], NDArray[np.float64]] | None:
        """Return cached ``(bin_d_min, bin_r_max)`` arrays for ``HiResLocalSurface`` meshes, or ``None``."""
        if self._bin_resolution_cache is not None:
            return self._bin_resolution_cache
        local_loc = getattr(self._surface, "local_location", None)
        local_reg = getattr(self._surface, "local", None)
        if local_loc is None or local_reg is None or len(self._surface.face_bin_indices) < 2:
            return None
        coords = np.column_stack([self._surface.face_lon, self._surface.face_lat])
        dists = np.asarray(self._surface.compute_distances(coords, local_loc), dtype=np.float64)
        d_mins = []
        r_maxs = []
        for idx, d_min in zip(self._surface.face_bin_indices, self._surface.face_bin_min_sizes, strict=False):
            if len(idx) == 0:
                continue
            d_mins.append(float(d_min))
            r_maxs.append(float(dists[idx].max()))
        if not d_mins:
            return None
        order = np.argsort(d_mins)
        d_arr = np.asarray(d_mins, dtype=np.float64)[order]
        r_arr = np.maximum.accumulate(np.asarray(r_maxs, dtype=np.float64)[order])
        self._bin_resolution_cache = (d_arr, r_arr)
        return self._bin_resolution_cache

    def _get_poisson_mixing_cache(
        self,
        production: Any,
        degradation_function: Any | None,
        fe: float | None = None,
    ) -> tuple[list[NDArray[np.int64]], list[NDArray[np.float64]], list[tuple]]:
        """
        Precompute the per-bin geometry of Poisson mixing.

        Returns the face indices and depths of each bin, and for each bin a list of ``(diameter_edges, matrix)`` terms: the
        expected number of overturns at each depth over an interval is the sum over the terms of ``matrix @ dn``, where
        ``dn`` is the number of craters per m² formed over the interval in each interval of ``diameter_edges``.
        """
        from cratermaker.bindings import basicmoon_bindings

        fe_val = float(basicmoon_bindings.DEFAULT_DEGRADATION_FE if fe is None else fe)
        face_bin_indices = self._surface.face_bin_indices
        cache_key = (
            id(self._surface),
            self._mixing_mode,
            self._excavation_ratio,
            self._secondary_mixing_factor,
            self._sec_max_frac,
            self._sec_d_min,
            self._sec_h_ratio,
            self._sec_kp1,
            fe_val,
            len(face_bin_indices),
        )
        cache = getattr(self, "_poisson_mixing_cache", None)
        if cache is not None and cache[0] == cache_key:
            return cache[1], cache[2], cache[3]

        alpha = self._excavation_ratio
        include_secondaries = self._mixing_mode == "hybrid" and self._secondary_mixing_factor > 0.0
        sec_scale = max(self._secondary_mixing_factor / 0.1, 0.0)
        fe = fe_val
        sec_max_frac = self._sec_max_frac
        sec_d_min = self._sec_d_min
        sec_h_ratio = self._sec_h_ratio
        sec_kp1 = self._sec_kp1

        if include_secondaries and degradation_function is None:

            def _default_deg_fn(diam: NDArray[np.float64], fe_arg: float = fe_val) -> NDArray[np.float64]:
                return np.asarray(
                    basicmoon_bindings.degradation_function_array(np.ascontiguousarray(diam, dtype=np.float64), float(fe_arg)),
                    dtype=np.float64,
                )

            degradation_function = _default_deg_fn

        rad_prof = self._get_radial_resolution_profile() if include_secondaries else None
        max_globe_r = float(np.pi * getattr(getattr(self._surface, "target", None), "radius", 1737.4e3))
        d_sec_cap = float(self._surface.face_bin_max_sizes[-1]) if len(self._surface.face_bin_max_sizes) > 0 else 100e3
        d_sec_cap = max(d_sec_cap, 100e3)

        n_grid = 80
        z_min = max(min(float(self._surface.smallest_length), 1e-3), 1e-4)
        base_d_max = float(self._surface.face_bin_max_sizes[0]) if len(self._surface.face_bin_max_sizes) > 0 else 0.0

        cached_fi: list[NDArray[np.int64]] = []
        cached_depths: list[NDArray[np.float64]] = []
        cached_terms: list[list[tuple]] = []

        for face_indices, dc_max in zip(face_bin_indices, self._surface.face_bin_max_sizes, strict=False):
            dc_max_f = float(dc_max)
            if len(face_indices) == 0 or dc_max_f <= 0.0:
                continue

            is_local_bin = rad_prof is not None and dc_max_f <= 1.05 * base_d_max
            d_upper_sec = d_sec_cap if is_local_bin else dc_max_f
            z_max_pri = alpha * dc_max_f
            z_max_sec = sec_h_ratio * sec_max_frac * d_upper_sec if include_secondaries else 0.0
            z_max = max(z_max_pri, min(z_max_sec, max(z_max_pri, 50.0)))
            if z_max <= z_min:
                continue

            depths = np.ascontiguousarray(np.geomspace(z_min, z_max, n_grid), dtype=np.float64)

            terms: list[tuple] = []
            # 1. Subpixel primary overturning (`D <= dc_max`)
            d_min_pri = z_min / alpha
            if dc_max_f > d_min_pri:
                d_edges_pri = np.geomspace(d_min_pri, dc_max_f, n_grid + 1)
                d_mid_pri = np.sqrt(d_edges_pri[:-1] * d_edges_pri[1:])
                r_mid_pri = 0.5 * d_mid_pri
                area_mat = np.pi * (r_mid_pri[None, :] ** 2) * np.maximum(
                    0.0, 1.0 - depths[:, None] / (alpha * d_mid_pri[None, :])
                )
                terms.append((d_edges_pri, area_mat))

            # 2. Equivalent Minton et al. (2019) -> Costello et al. (2018, 2020) secondary overturning
            if include_secondaries and d_upper_sec > (2.0 * sec_d_min / sec_max_frac):
                d_min_sec_p = max(2.0 * sec_d_min / sec_max_frac, z_min / (sec_h_ratio * sec_max_frac))
                if d_upper_sec > d_min_sec_p:
                    d_edges_sec = np.geomspace(d_min_sec_p, d_upper_sec, 97)
                    d_mid_sec = np.sqrt(d_edges_sec[:-1] * d_edges_sec[1:])

                    if is_local_bin and rad_prof is not None:
                        bin_d_min, bin_r_max = rad_prof
                        r_res = np.interp(d_mid_sec, bin_d_min, bin_r_max, left=0.0, right=max_globe_r)
                        r_deg = 0.5 * fe * d_mid_sec
                        f_unres = np.where(
                            d_mid_sec <= dc_max_f,
                            1.0,
                            np.clip(1.0 - (r_res / np.maximum(r_deg, 1e-9)) ** 2, 0.0, 1.0),
                        )
                    else:
                        f_unres = np.ones_like(d_mid_sec)

                    kd_vals = np.asarray(degradation_function(d_mid_sec, fe), dtype=np.float64)
                    dk_per_crater = f_unres * kd_vals * (np.pi * (0.5 * d_mid_sec) ** 2 * (fe**2))

                    ds_max = np.maximum(sec_max_frac * d_mid_sec, 2.0 * sec_d_min)
                    z_sec_max = sec_h_ratio * ds_max
                    ln_span = np.maximum(np.log(ds_max / sec_d_min), 1.0)
                    pref = sec_scale * (2.0 * sec_h_ratio**2) / (3.0 * sec_kp1 * ln_span)

                    q = depths[:, None] / z_sec_max[None, :]
                    taper = np.where(q < 1.0, np.maximum(0.0, 1.0 - 3.0 * q**2 + 2.0 * q**3), 0.0)
                    terms.append((d_edges_sec, ((pref[None, :] * taper) / (depths[:, None] ** 2)) * dk_per_crater[None, :]))

            cached_fi.append(np.ascontiguousarray(face_indices, dtype=np.int64))
            cached_depths.append(depths)
            cached_terms.append(terms)

        self._poisson_mixing_cache = (cache_key, cached_fi, cached_depths, cached_terms)
        return cached_fi, cached_depths, cached_terms

    def apply_subpixel_poisson_mixing(
        self,
        production: Any,
        time_start: float,
        time_end: float,
        rng: Any | None = None,
        degradation_function: Any | None = None,
        fe: float | None = None,
    ) -> None:
        """
        Apply stochastic Poisson overturning for subpixel primaries and (when ``mode="hybrid"``) the equivalent ``D^-4`` secondary population constrained by Minton et al. (2019)'s [#]_ degradation function ``K_d(D)`` (Costello et al., 2018 [#]_).

        References
        ----------
        .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
        """
        if self._mixing_mode == "none" or self.n_materials == 0 or time_end >= time_start:
            return

        bin_fi, bin_depths, bin_terms = self._get_poisson_mixing_cache(production, degradation_function, fe=fe)
        if not bin_fi:
            return

        # The craters formed over the interval at the diameter edges of every term, in one evaluation
        edges = [d_edges for terms in bin_terms for d_edges, _ in terms]
        n_formed = (
            np.asarray(
                production.function(
                    diameter=np.concatenate(edges), time_start=time_start, time_end=time_end, validate_inputs=False
                ),
                dtype=np.float64,
            ).ravel()
            if edges
            else np.empty(0)
        )
        offsets = np.cumsum([0] + [e.size for e in edges])
        bin_probs = []
        i_term = 0
        for depths, terms in zip(bin_depths, bin_terms, strict=True):
            lam = np.zeros_like(depths)
            for _, matrix in terms:
                n_cum = n_formed[offsets[i_term] : offsets[i_term + 1]]
                lam += matrix @ np.maximum(n_cum[:-1] - n_cum[1:], 0.0)
                i_term += 1
            bin_probs.append(np.ascontiguousarray(-np.expm1(-np.maximum(lam, 0.0)), dtype=np.float64))
        if not any(np.any(p > 0.0) for p in bin_probs):
            return
        seed = int(rng.integers(0, 2**63 - 1)) if rng is not None else 0
        n_mixed = self._stack.apply_poisson_mixing_binned(bin_fi, bin_depths, bin_probs, seed)
        if n_mixed > 0:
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

    def material_thickness(
        self,
        material: str,
        *,
        region: LocalSurface | None = None,
        superdomain: bool = False,
    ) -> NDArray[np.float64]:
        """Return total integrated thickness (m) of ``material`` across all explicit layers per face."""
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        return np.asarray(self._stack.material_thickness(str(material), face_indices))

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

    def plot_core(
        self,
        location: tuple[float, float] | None = None,
        *,
        face_index: int | None = None,
        max_depth: float = 10.0,
        materials: list[str] | None = None,
        colors: dict[str, str] | None = None,
        show_fragmented: bool = True,
        depth_units: str = "auto",
        percent: bool = True,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = False,
        ax: Any | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (4.6, 5.6),
        dpi: int = 150,
        return_plot: bool = False,
    ):
        """
        Plot a depth-downward virtual drill core at ``location`` (or ``face_index``).

        Defaults to ``surface.local_location`` on a ``HiResLocalSurface`` (or ``(0.0, 0.0)`` otherwise).
        """
        from cratermaker.utils.plotting_utils import CorePlot

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None
        if location is None and face_index is None:
            location = getattr(self._surface, "local_location", (0.0, 0.0))

        core = self.sample_core(location=location, face_index=face_index, max_depth=max_depth)
        p = CorePlot(depth_units=depth_units, percent=percent, ax=ax, figsize=figsize, dpi=dpi)
        p.plot_core(core, materials=materials, colors=colors, show_fragmented=show_fragmented)
        if title is None and location is not None:
            title = f"Virtual Drill Core ({location[0]:.2f}°, {location[1]:.2f}°)"
        p.finalize(title=title)
        if save and filename is not None:
            p.save(filename, dpi=dpi)
        if show:
            p.show()
        if close_when_done:
            p.close()
        return p if return_plot else p.ax

    def plot_age_distribution(
        self,
        material: str = "impact glass",
        *,
        depths: float | Sequence[float] = (0.10,),
        sigma: float = 50.0,
        region: LocalSurface | None = None,
        superdomain: bool = False,
        age_units: str = "Ma",
        prob_scale: float = 1e3,
        show_histogram: bool = False,
        reference_ages: Sequence[float] | None = None,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = False,
        ax: Any | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (6.2, 4.6),
        dpi: int = 150,
        return_plot: bool = False,
    ):
        """
        Plot Gaussian-smoothed age distribution PDF(s) for an age-tracked material across one or more sampling depths.
        """
        from cratermaker.utils.plotting_utils import AgeDistributionPlot, format_natural_length

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None
        depth_list = [float(depths)] if np.isscalar(depths) else [float(d) for d in depths]

        p = AgeDistributionPlot(age_units=age_units, prob_scale=prob_scale, ax=ax, figsize=figsize, dpi=dpi)
        for d in depth_list:
            res = self.age_distribution(
                material=material,
                depth=d,
                sigma=sigma,
                region=region,
                superdomain=superdomain,
            )
            p.add_distribution(res, label=f"Depth = {format_natural_length(d)}", show_histogram=show_histogram)
        if reference_ages is not None:
            for ra in reference_ages:
                p.add_reference_age(float(ra))
        p.finalize(xlim=xlim, ylim=ylim, title=title)
        if save and filename is not None:
            p.save(filename, dpi=dpi)
        if show:
            p.show()
        if close_when_done:
            p.close()
        return p if return_plot else p.ax

    def plot_transect(
        self,
        material: str,
        *,
        depth: float = 1.0,
        axis: str = "x",
        bin_width: float | None = None,
        n_bins: int = 40,
        min_count: int = 10,
        region: LocalSurface | None = None,
        x_units: str = "km",
        percent: bool = True,
        label: str | None = "Mean ± 1σ",
        show_errorbars: bool = True,
        show_band: bool = False,
        contact_x: float | None = 0.0,
        left_label: str | None = None,
        right_label: str | None = None,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        xlabel: str | None = None,
        ylabel: str | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = False,
        ax: Any | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (6.0, 4.6),
        dpi: int = 150,
        return_plot: bool = False,
    ):
        """
        Plot a binned 1D compositional transect (``axis='x'`` E–W or ``axis='y'`` N–S) across the local surface.
        """
        from cratermaker.utils.plotting_utils import TransectPlot

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None
        target_reg = region if region is not None else getattr(self._surface, "local", None)
        vals = np.asarray(self.surface_fraction(material, depth=depth, region=target_reg), dtype=np.float64)

        if target_reg is not None:
            lon_deg = np.asarray(target_reg.face_lon, dtype=np.float64)
            lat_deg = np.asarray(target_reg.face_lat, dtype=np.float64)
            center_lon, center_lat = getattr(self._surface, "local_location", (0.0, 0.0))
        else:
            lon_deg = np.asarray(self._surface.face_lon, dtype=np.float64)
            lat_deg = np.asarray(self._surface.face_lat, dtype=np.float64)
            center_lon, center_lat = (0.0, 0.0)

        dlon = ((lon_deg - center_lon + 180.0) % 360.0) - 180.0
        dlat = lat_deg - center_lat
        if str(axis).lower() == "y":
            pos_m = np.radians(dlat) * self._surface.radius
        else:
            pos_m = np.radians(dlon) * self._surface.radius * np.cos(np.radians(center_lat))

        p = TransectPlot(x_units=x_units, percent=percent, ax=ax, figsize=figsize, dpi=dpi)
        p.add_transect(
            pos_m,
            vals,
            bin_width_m=bin_width,
            n_bins=n_bins,
            min_count=min_count,
            label=label,
            show_errorbars=show_errorbars,
            show_band=show_band,
        )
        if contact_x is not None:
            p.add_contact_line(contact_x, left_label=left_label, right_label=right_label)
        if ylabel is None:
            ylabel = f"{material.capitalize()} Fraction (%)" if percent else f"{material.capitalize()} Fraction"
        p.finalize(xlim=xlim, ylim=ylim, xlabel=xlabel, ylabel=ylabel, title=title)
        if save and filename is not None:
            p.save(filename, dpi=dpi)
        if show:
            p.show()
        if close_when_done:
            p.close()
        return p if return_plot else p.ax

    def sync_regolith_to_surface(self, *, threshold: float = 0.5) -> None:
        """Mirror contiguous fragmented regolith thickness onto ``surface.uxds['regolith_thickness']``."""
        if self.n_materials > 0:
            reg = self.regolith_thickness(threshold=threshold, superdomain=True)
            uxds = getattr(self._surface, "uxds", None)
            if uxds is not None and "regolith_thickness" in uxds:
                uxds["regolith_thickness"].data[:] = reg
            else:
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
            self._mixing_mode = "none" if self._secondary_mixing_factor <= 0.0 else "hybrid"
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
            enabled = [models.lower()]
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
