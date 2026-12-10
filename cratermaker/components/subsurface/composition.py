"""Subsurface material-tracking component for Cratermaker.

Provides ``Subsurface`` (top-level coordinator attached to ``Simulation``) and
``CompositionModel`` (thin Python wrapper around the Rust ``CompositionStack``).
"""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import subsurface_bindings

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
    def component_name(self) -> str:
        """Sub-model name for configuration serialization."""
        return "composition"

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
        """Configure age bins (Ma) for age-tracked materials (e.g. Huang et al., 2018 [#huang_no_2018]_: 50 Ma bins over 3 Ga).

        References
        ----------
        .. [#huang_no_2018] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Fassett, C.I., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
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
    ) -> CompositionModel:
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
            using Abramov et al. (2012) [#abramov_differential_2012]_ & Cintala & Grieve (1998) [#cintala_scaling_1998]_ melt scaling:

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
            Specific melting energy ``E_m`` (J/kg) in Abramov et al. (2012) [#abramov_differential_2012]_. Default is ``3.4e6``.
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
        .. [#abramov_differential_2012] Abramov, O., Wong, S.M., Kring, D.A., 2012. Differential melt scaling for oblique impacts on terrestrial planets. Icarus 218, 906-916. `doi:10.1016/j.icarus.2011.12.022 <https://doi.org/10.1016/j.icarus.2011.12.022>`_
        .. [#cintala_scaling_1998] Cintala, M.J., Grieve, R.A.F., 1998. Scaling impact-melt and crater dimensions: Implications for the lunar cratering record. Meteoritics and Planetary Science 33, 889-912. `doi:10.1111/j.1945-5100.1998.tb01695.x <https://doi.org/10.1111/j.1945-5100.1998.tb01695.x>`_
        """
        self._stack.set_glass_production_model(
            str(material),
            str(model),
            None if glass_fraction is None else float(glass_fraction),
            None if onset_radius_ratio is None else float(onset_radius_ratio),
            float(shock_radius_ratio),
            float(melt_energy),
            str(source_material) if source_material is not None else None,
            float(min_crater_distance) if min_crater_distance is not None else None,
            float(max_crater_distance) if max_crater_distance is not None else None,
            str(crater_name) if crater_name is not None else None,
        )
        self._glass_melt_energy = float(melt_energy)
        return self

    def clear_productions(self) -> CompositionModel:
        """Remove all registered impact melt / glass production rules from the composition stack."""
        self._stack.clear_glass_productions()
        self._glass_melt_energy = None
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
            regolith scoops, vs. ``1.0`` m or ``3.0`` m in Huang et al., 2018 [#huang_no_2018]_). Default is 0.10.
        sigma : float, optional
            Gaussian smoothing width (Ma) for the relative probability curve (Huang et al., 2018 [#huang_no_2018]_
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
            relative probability normalized to unit area, matching Huang et al., 2018 [#huang_no_2018]_ Fig. 4).

        References
        ----------
        .. [#huang_no_2018] Huang, Y.-H., Minton, D.A., Zellner, N.E.B., Hirabayashi, M., Richardson, J.E., Fassett, C.I., 2018. No Change in the Recent Lunar Impact Flux Required Based on Modeling of Impact Glass Spherule Age Distributions. Geophysical Research Letters 45, 6805-6813. `doi:10.1029/2018GL077254 <https://doi.org/10.1029/2018GL077254>`_
        """
        face_indices = None
        if region is not None:
            face_indices = self._region_face_indices(region)
        elif not superdomain and hasattr(self._surface, "local") and self._surface.local is not None:
            face_indices = self._region_face_indices(self._surface.local)
        centers, abundances, ages_grid, rel_prob = self._stack.age_distribution_pdf(
            str(material),
            float(depth),
            float(sigma),
            601,
            face_indices,
        )
        return {
            "bin_centers": np.asarray(centers, dtype=np.float64),
            "abundances": np.asarray(abundances, dtype=np.float64),
            "ages": np.asarray(ages_grid, dtype=np.float64),
            "relative_probability": np.asarray(rel_prob, dtype=np.float64),
        }

    @staticmethod
    def average_age_distributions(
        distributions: Sequence[dict[str, NDArray[np.float64]]],
        *,
        sigma: float = 50.0,
        n_points: int = 601,
    ) -> dict[str, NDArray[np.float64]]:
        """Average an ensemble of ``age_distribution`` results and smooth the combined PDF in Rust."""
        if not distributions:
            raise ValueError("distributions must contain at least one age_distribution result")
        centers = np.ascontiguousarray(distributions[0]["bin_centers"], dtype=np.float64)
        runs = [np.ascontiguousarray(d["abundances"], dtype=np.float64) for d in distributions]
        mean_ab, ages_grid, rel_prob = subsurface_bindings.CompositionStack.average_age_distributions_pdf(
            centers,
            runs,
            float(sigma),
            int(n_points),
        )
        return {
            "bin_centers": centers,
            "abundances": np.asarray(mean_ab, dtype=np.float64),
            "ages": np.asarray(ages_grid, dtype=np.float64),
            "relative_probability": np.asarray(rel_prob, dtype=np.float64),
        }

    def set_transport(self, mode: str = "maxwell_z") -> CompositionModel:
        """
        Set the crater ejecta transport mode.

        Parameters
        ----------
        mode : {"maxwell_z", "inverted_stratigraphy", "well_mixed"}
            ``"maxwell_z"`` / ``"inverted_stratigraphy"`` (default, following Maxwell, 1977 [#maxwell_simple_1977]_) uses cumulative
            volume-matched inverted stratigraphy (deep/inner cavity -> distal ejecta/rays),
            applied within azimuthal sectors so ejecta lands on the side of the crater it
            was excavated from.
            ``"well_mixed"`` homogenizes all excavated cavity material.

        References
        ----------
        .. [#maxwell_simple_1977] Maxwell, D.E., 1977. Simple Z model for cratering, ejection, and the overturned flap, in: Roddy, D.J., Pepin, R.O., Merrill, R.B. (Eds.), Impact and Explosion Cratering: Planetary and Terrestrial Implications. Pergamon Press, New York, pp. 1003-1008. `ADS <https://ui.adsabs.harvard.edu/abs/1977iecp.symp.1003M/abstract>`__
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
              Gault et al. (1974) [#gault_mixing_1974]_ / Costello et al. (2018) [#costello_mixing_2018]_ subpixel primary Poisson overturning with an
              equivalent ``D^-4`` secondary population derived from Minton et al. (2019)'s [#minton_equilibrium_2019]_
              degradation function ``K_d(D)`` (both unresolved background secondaries and resolved
              distal ray secondaries) plus Oberbeck (1975) [#oberbeck_role_1975]_ syn-depositional ballistic sedimentation.
            - ``"primary_only"`` / ``"gault"``: Subpixel primary SFD Poisson overturning only.
            - ``"none"`` or ``None``: Disables both subpixel and secondary vertical mixing.
        excavation_ratio : float, optional
            Simple-crater excavation depth-to-diameter ratio ``alpha = d_exc / D`` used in
            the primary Gault et al. (1974) [#gault_mixing_1974]_ / Costello et al. (2018) [#costello_mixing_2018]_ Poisson integral. Default is 0.1.
        secondary_factor : float | None, optional
            Scale factor for secondary-crater / ballistic-sedimentation mixing (`0.1` = 1.0x nominal
            Minton et al., 2019 [#minton_equilibrium_2019]_ / Costello et al., 2018 [#costello_mixing_2018]_ secondary rate; `0.0` disables syn-emplacement mixing). Defaults to
            ``0.1`` when ``mode`` is ``"hybrid"``/``"poisson"`` and ``0.0`` when ``"primary_only"``
            or ``"none"``.

        References
        ----------
        .. [#gault_mixing_1974] Gault, D.E., Hörz, F., Brownlee, D.E., Hartung, J.B., 1974. Mixing of the lunar regolith, in: Proceedings of the 5th Lunar Science Conference. pp. 2365-2386. `ADS <https://ui.adsabs.harvard.edu/abs/1974LPSC....5.2365G/abstract>`_
        .. [#costello_mixing_2018] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#oberbeck_role_1975] Oberbeck, V.R., 1975. The role of ballistic erosion and sedimentation in lunar stratigraphy. Reviews of Geophysics and Space Physics 13, 337-362. `doi:10.1029/RG013i002p00337 <https://doi.org/10.1029/RG013i002p00337>`_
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
        scaling: Any | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> tuple[Any, NDArray[np.float64]]:
        """Build or return a cached Rust ``PoissonMixingPlan`` and its evaluation diameter edges."""
        from cratermaker.bindings import basicmoon_bindings

        fe_val = float(basicmoon_bindings.DEFAULT_DEGRADATION_FE if fe is None else fe)
        face_bin_indices = self._surface.face_bin_indices
        gen_type = getattr(production, "generator_type", "crater")
        deg_key = tuple(sorted(degradation_params.items())) if degradation_params is not None else None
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
            deg_key,
            id(degradation_function) if degradation_function is not None else None,
            len(face_bin_indices),
            gen_type,
            id(scaling),
        )
        cache = getattr(self, "_poisson_mixing_cache", None)
        if cache is not None and cache[0] == cache_key:
            return cache[1], cache[2]

        include_secondaries = self._mixing_mode == "hybrid" and self._secondary_mixing_factor > 0.0
        rad_prof = self._get_radial_resolution_profile() if include_secondaries else None
        bin_fi = [np.ascontiguousarray(fi, dtype=np.int64) for fi in face_bin_indices]
        bin_max_sizes = [float(v) for v in self._surface.face_bin_max_sizes]
        smallest_length = float(self._surface.smallest_length)
        target_radius = float(getattr(getattr(self._surface, "target", None), "radius", 1737.4e3))

        custom_kd: list[list[float] | None] | None = None
        if include_secondaries and degradation_function is not None:
            mids = subsurface_bindings.PoissonMixingPlan.secondary_midpoints(
                [len(fi) for fi in bin_fi],
                bin_max_sizes,
                smallest_length,
                self._excavation_ratio,
                include_secondaries,
                self._sec_max_frac,
                self._sec_d_min,
                self._sec_h_ratio,
                self._sec_kp1,
                rad_prof is not None,
            )
            custom_kd = [
                np.asarray(degradation_function(m, fe_val), dtype=np.float64).ravel().tolist()
                if m is not None
                else None
                for m in mids
            ]

        plan = subsurface_bindings.PoissonMixingPlan(
            bin_fi,
            bin_max_sizes,
            smallest_length,
            target_radius,
            self._excavation_ratio,
            include_secondaries,
            self._secondary_mixing_factor,
            self._sec_max_frac,
            self._sec_d_min,
            self._sec_h_ratio,
            self._sec_kp1,
            fe=fe_val,
            degradation_params=degradation_params,
            radial_d_min=rad_prof[0] if rad_prof is not None else None,
            radial_r_max=rad_prof[1] if rad_prof is not None else None,
            custom_secondary_kd=custom_kd,
        )
        crater_edges = np.asarray(plan.crater_edges, dtype=np.float64)
        eval_edges = (
            np.asarray(scaling.nominal_final_to_projectile(crater_edges), dtype=np.float64)
            if gen_type == "projectile" and scaling is not None and crater_edges.size > 0
            else crater_edges
        )
        self._poisson_mixing_cache = (cache_key, plan, eval_edges)
        return plan, eval_edges

    def apply_subpixel_poisson_mixing(
        self,
        production: Any,
        time_start: float,
        time_end: float,
        rng: Any | None = None,
        degradation_function: Any | None = None,
        fe: float | None = None,
        scaling: Any | None = None,
        degradation_params: dict[str, float] | None = None,
    ) -> None:
        """
        Apply stochastic Poisson overturning for subpixel primaries and (when ``mode="hybrid"``) the equivalent ``D^-4`` secondary population constrained by Minton et al. (2019)'s [#minton_equilibrium_2019]_ degradation function ``K_d(D)`` (Costello et al., 2018 [#costello_mixing_2018]_).

        References
        ----------
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#costello_mixing_2018] Costello, E.S., Ghent, R.R., Lucey, P.G., 2018. The mixing of lunar regolith: Vital updates to a canonical model. Icarus 314, 327-344. `doi:10.1016/j.icarus.2018.05.023 <https://doi.org/10.1016/j.icarus.2018.05.023>`_
        """
        if self._mixing_mode == "none" or self.n_materials == 0 or time_end >= time_start:
            return

        plan, eval_edges = self._get_poisson_mixing_cache(
            production,
            degradation_function,
            fe=fe,
            scaling=scaling,
            degradation_params=degradation_params,
        )
        if plan.num_bins == 0 or eval_edges.size == 0:
            return

        n_formed = np.ascontiguousarray(
            np.asarray(
                production.function(
                    diameter=eval_edges, time_start=time_start, time_end=time_end, validate_inputs=False
                ),
                dtype=np.float64,
            ).ravel()
        )
        if not plan.has_active_overturn(n_formed):
            return
        seed = int(rng.integers(0, 2**63 - 1)) if rng is not None else 0
        n_mixed = self._stack.apply_poisson_mixing_plan(plan, n_formed, seed)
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

    def plot_cross_section(
        self,
        *,
        bearing: float = 90.0,
        half_width: float | None = None,
        max_distance: float | None = None,
        max_depth: float = 50.0,
        region: LocalSurface | None = None,
        materials: list[str] | None = None,
        colors: dict[str, str] | None = None,
        x_units: str = "m",
        z_units: str = "m",
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = False,
        ax: Any | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (9.5, 4.2),
        dpi: int = 150,
        return_plot: bool = False,
    ):
        """
        Plot a 2D stratigraphic cross-section sampled along a transect through a local surface.

        Samples virtual drill cores along :py:meth:`~cratermaker.components.surface.local.LocalSurface.extract_slice`
        and renders each face's vertical compositional column using
        :py:class:`~cratermaker.utils.plotting_utils.CrossSectionPlot`.
        """
        from cratermaker.utils.plotting_utils import CrossSectionPlot

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None

        target_reg = region if region is not None else getattr(self._surface, "local", None)
        if target_reg is None:
            raise ValueError("A LocalSurface (via region=... or a HiResLocalSurface) is required for plot_cross_section()")

        sl = target_reg.extract_slice(
            bearing=bearing,
            half_width=half_width,
            max_distance=max_distance,
            variables=("face_elevation",),
        )
        cores = [
            self.sample_core(face_index=int(gidx), max_depth=max_depth)
            for gidx in sl["global_face_indices"]
        ]

        p = CrossSectionPlot(x_units=x_units, z_units=z_units, ax=ax, figsize=figsize, dpi=dpi)
        p.add_stratigraphy(
            sl["distance"],
            sl["face_elevation"],
            cores,
            materials=materials,
            colors=colors,
            max_depth_m=max_depth,
        )
        p.finalize(xlim=xlim, ylim=ylim, title=title)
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
                uxds.variables["regolith_thickness"].data[:] = reg
            else:
                self._surface.add_data(
                    data=reg,
                    name="regolith_thickness",
                    long_name="regolith thickness",
                    units="m",
                    overwrite=True,
                )

    def sync_regolith_region(self, region: LocalSurface, *, threshold: float = 0.5) -> None:
        """Update ``surface.uxds['regolith_thickness']`` only on the faces of ``region``."""
        if self.n_materials <= 0:
            return
        uxds = getattr(self._surface, "uxds", None)
        if uxds is None or "regolith_thickness" not in uxds or getattr(region, "_is_identity_global_view", False):
            self.sync_regolith_to_surface(threshold=threshold)
            return
        idx = self._region_face_indices(region)
        if idx.size == 0:
            return
        sub = self._stack.regolith_thickness_subset(float(threshold), idx)
        uxds.variables["regolith_thickness"].data[idx] = sub

    def sync_to_surface(self) -> None:
        """Register live composition stack for zero-copy ``SurfaceStore`` saving and sync ``regolith_thickness``."""
        ragged = getattr(self._surface, "_ragged", None)
        if isinstance(ragged, dict):
            dict.pop(ragged, _RAGGED_KEY, None)
        if self.n_materials > 0:
            object.__setattr__(self._surface, "_live_composition", self)
            self.sync_regolith_to_surface()
        else:
            object.__setattr__(self._surface, "_live_composition", None)

    def load_from_surface(self) -> bool:
        """Restore composition stacks from ``surface.ragged['subsurface_composition']`` if present."""
        ragged = self._surface.ragged
        if isinstance(ragged, dict) and dict.__contains__(ragged, _RAGGED_KEY):
            rdata = dict.pop(ragged, _RAGGED_KEY)
        elif _RAGGED_KEY in ragged:
            rdata = self._surface.get_ragged(_RAGGED_KEY)
        else:
            return False

        self._stack = subsurface_bindings.CompositionStack.from_ragged(rdata)
        object.__setattr__(self._surface, "_live_composition", self if self.n_materials > 0 else None)
        self._secondary_mixing_factor = float(self._stack.secondary_mixing_factor)
        if self._secondary_mixing_factor > 0.0:
            self._mixing_mode = "hybrid"
        elif self._mixing_mode != "primary_only":
            self._mixing_mode = "none"
        return True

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
