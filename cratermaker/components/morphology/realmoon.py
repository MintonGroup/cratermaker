from __future__ import annotations

import math
from pathlib import Path
from typing import Any

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import realmoon_bindings, scaling_bindings
from cratermaker.components.crater import Crater
from cratermaker.components.morphology import Morphology, MorphologyCraterVariable
from cratermaker.components.morphology.basicmoon import (
    BasicMoonCrater,
    BasicMoonCraterFixed,
    BasicMoonMorphology,
)

# Packaged fresh lunar crater H-field EOF model (`data/hfield/model.nc` in compact 16-bit packed mode format).
# All calibration parameters, eigenmode precomputation, radial fade/extent, wall-level blending, and scarp
# outline draws live in Rust (`crates/cratermaker-core/src/morphology/realmoon_texture.rs`).
_HFIELD_MODEL_FILE = Path(__file__).resolve().parent / "hfield_model.nc"
_NO_WALL = (np.zeros(0), np.zeros((3, 0, 0)), np.zeros(0))

_PEAK_GIVEN = (
    "peak_height",
    "peak_center_distance",
    "peak_center_bearing",
    "peak_elongation",
    "peak_elongation_bearing",
    "peak_seed",
    "hfield_seed",
)


def _copy_hfield(source: Crater | None, target: Crater) -> None:
    """
    Give the target the field of the source crater, if it has one and the target is the same crater.

    A copy with a different size or type is a different crater, which draws its own field.
    """
    if source is None or source.radius != target.radius or source.morphology_type != target.morphology_type:
        return
    for name in ("_hfield", "_wall", "_scarp_outline"):
        data = getattr(getattr(source, "_var", None), name, None)
        if data is not None:
            object.__setattr__(target._var, name, data)


@Crater.register("realmooncrater")
class RealMoonCrater(BasicMoonCrater):
    """
    A crater of the realistic lunar morphology.

    It is a basic lunar crater plus a rim outline and a field of variation around it (the H-field), and for complex craters and
    basins the stacked levels of its wall. The rim outline and field are drawn from the morphology's random number generator on
    first access (see `RealMoonMorphology.hfield_data`) and kept with the crater, including when it is copied without changing
    its size or type.
    """

    def __init__(
        self, crater: Crater | None = None, fixed_cls=BasicMoonCraterFixed, variable_cls=MorphologyCraterVariable, **kwargs
    ):
        super().__init__(crater=crater, fixed_cls=fixed_cls, variable_cls=variable_cls, **kwargs)
        _copy_hfield(crater, self)

    @classmethod
    def maker(cls, crater: Crater | None = None, morphology: Morphology | None = None, **kwargs: Any) -> RealMoonCrater:
        """
        Create a crater (see `BasicMoonCrater.maker`). A copy of a crater that keeps its size and type keeps its field.

        Unlike the analytic peak of basicmoon (complex craters and multiring basins only), a new realmoon crater also gets a
        central peak when it is transitional. This is intended.

        Parameters
        ----------
        crater : Crater, optional
            The crater to copy, if any.
        morphology : Morphology, optional
            The morphology of the crater.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        RealMoonCrater
        """
        if isinstance(crater, RealMoonCrater):
            new = super().maker(crater=crater, morphology=morphology, **kwargs)
            _copy_hfield(crater, new)
            return new
        conserve_volume = kwargs.pop("conserve_volume", True)
        peak_in_profile = getattr(morphology, "peak_in_profile", False) if morphology is not None else False
        first_conserve = conserve_volume and not peak_in_profile
        new = super().maker(crater=crater, morphology=morphology, conserve_volume=first_conserve, **kwargs)
        morph_obj = morphology if morphology is not None else new.morphology
        mc_arg = kwargs.get("monte_carlo")
        monte_carlo = mc_arg if mc_arg is not None else morph_obj.scaling.monte_carlo
        given = {k: kwargs[k] for k in _PEAK_GIVEN if kwargs.get(k) is not None}
        extra = realmoon_bindings.sample_realmoon_peak(
            morph_obj.rng,
            float(new.diameter),
            str(new.morphology_type),
            float(new.rim_height),
            float(new.floor_elevation),
            float(new.peak_width),
            float(new.peak_ring_radius),
            bool(monte_carlo),
            transition_diameter=float(morph_obj.scaling.transition_nominal),
            **given,
        )
        if conserve_volume and not first_conserve:
            new = super().maker(crater=new, morphology=morph_obj, conserve_volume=True, **extra)
        else:
            fixed = new._fixed
            for k, v in extra.items():
                object.__setattr__(fixed, k, v)
        _copy_hfield(crater, new)
        return new

    @property
    def hfield(self) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
        """The rim outline R_rim(theta) / R, the field of variation (m, n_theta x n_rho) and its largest warped radius."""
        data = getattr(self._var, "_hfield", None)
        if data is None:
            data = self.morphology.hfield_data(self)
            object.__setattr__(self._var, "_hfield", data)
        return data

    @property
    def wall(self) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
        """
        The stacked levels of the wall of a complex crater or basin.

        Drawn with the field (see `RealMoonMorphology.hfield_data`): their nominal radii, their radius, scarp strength and
        elevation offset (3 x n_levels x n_theta), and the wall turbulence (standard deviation in m, wavelength in rim radii,
        seed); all empty for other craters.
        """
        _ = self.hfield
        wall = getattr(self._var, "_wall", None)
        return _NO_WALL if wall is None else wall

    @property
    def scarp_outline(self) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        The variation of the ring scarp around a multiring basin.

        Its radius and height around the basin as factors of `scarp_radius` and `scarp_height` (empty for a crater without a
        scarp; see `RealMoonMorphology.scarp_outline_data`).
        """
        data = getattr(self._var, "_scarp_outline", None)
        if data is None:
            data = self.morphology.scarp_outline_data(self)
            object.__setattr__(self._var, "_scarp_outline", data)
        return data


@Morphology.register("realmoon")
class RealMoonMorphology(BasicMoonMorphology):
    """
    The realistic lunar crater morphology.

    A crater is the basic lunar crater (its profile and its size relations, with the ejecta and the degradation of the terrain
    under it), warped by an irregular rim outline, plus a random field of variation (terraces, slumps, the texture of the
    floor and walls, and the texture of the ejecta). Building on Du et al. (2024, 2025) [#du_spectral_2024]_ [#du_spectral_2025]_,
    the outline and field are drawn from the H-field model of fresh lunar craters: for each morphology type and size, the
    covariance between warped radii of the azimuthal Fourier components of the variation, decomposed into radial modes
    (empirical orthogonal functions). Central peaks and peak rings are not part of the field: transitional and complex craters
    get a central peak, and multiring basins a peak ring, built on the surface as a patchy population of columns, with flanks at
    the critical slope, to the height `peak_height`.

    Parameters
    ----------
    hfield_model_file : str or Path, optional
        The H-field model file. Default: the model packaged with cratermaker (hfield_model.nc).
    hfield_pix : float, optional
        The resolution (m) the field is drawn to. Default: the size of the smallest face the field of each crater is applied to
        (in its ejecta region), or of the face at its center if it has no region.
    dorays : bool, optional
        Flag indicating whether to generate ejecta rays. Default is True.
    **kwargs : Any
        Arguments of `BasicMoonMorphology`.

    References
    ----------
    .. [#du_spectral_2024] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2024. Spectral Analysis of the Morphology of Fresh Lunar Craters I: Rim Crest, Floor, and Rim Flank Outlines. Journal of Geophysical Research: Planets 129, e2024JE008357. `doi:10.1029/2024JE008357 <https://doi.org/10.1029/2024JE008357>`_
    .. [#du_spectral_2025] Du, J., Minton, D.A., Blevins, A.M., Fassett, C.I., Huang, Y.-H., 2025. Spectral Analysis of the Morphology of Fresh Lunar Craters II: Two-Dimensional Surface Elevations of the Continuous Ejecta, Wall, and Floor. Journal of Geophysical Research: Planets 130, e2024JE008890. `doi:10.1029/2024JE008890 <https://doi.org/10.1029/2024JE008890>`_
    """

    peak_in_profile = False
    _crater_maker = RealMoonCrater.maker.__func__
    _draws_realmoon_peaks = True

    def __init__(
        self,
        hfield_model_file: str | Path | None = None,
        hfield_pix: float | None = None,
        dorays: bool | None = None,
        do_rays: bool | None = None,
        **kwargs: Any,
    ):
        if do_rays is not None and dorays is not None and do_rays != dorays:
            raise ValueError("Specify only one of 'do_rays' or 'dorays', not both.")
        elif dorays is not None and do_rays is None:
            from cratermaker.utils.general_utils import _warn_deprecated

            _warn_deprecated("dorays", "do_rays", external_only=True)
        dorays = do_rays if do_rays is not None else (dorays if dorays is not None else True)
        if hfield_model_file is None:
            hfield_model_file = _HFIELD_MODEL_FILE
        hfield_model_file = Path(hfield_model_file)
        if not hfield_model_file.exists():
            raise FileNotFoundError(f"H-field model file {hfield_model_file} not found")
        from cratermaker.utils.general_utils import default_netcdf_engine

        with xr.open_dataset(hfield_model_file, engine=default_netcdf_engine()) as ds:
            morphology_types = [str(v) for v in ds["morphology_type"].values.astype(str)]
            diameters_m = np.ascontiguousarray(ds["diameter_km"].values.astype(np.float64) * 1e3, dtype=np.float64)
            k_nodes = np.ascontiguousarray(ds["k_node"].values, dtype=np.int64)
            eigenvalue = np.ascontiguousarray(ds["eigenvalue"].values, dtype=np.float64)
            eigenvector = np.ascontiguousarray(ds["eigenvector"].values, dtype=np.float32)
            variance = np.ascontiguousarray(ds["variance"].values, dtype=np.float64)
        object.__setattr__(
            self,
            "_rust_hfield_model",
            realmoon_bindings.HfieldModel.from_dataset(
                morphology_types,
                diameters_m,
                k_nodes,
                eigenvalue,
                eigenvector,
                variance,
            ),
        )
        object.__setattr__(self, "_hfield_model_file", hfield_model_file)
        object.__setattr__(self, "_hfield_pix", hfield_pix)
        super().__init__(do_rays=dorays, **kwargs)

    @property
    def _CraterType(self) -> type[RealMoonCrater]:
        """The class definition of the associated Crater type."""
        return RealMoonCrater

    @property
    def hfield_model_file(self) -> Path:
        """The H-field model file."""
        return self._hfield_model_file

    def _lunar_diameter_scale(self) -> float:
        """Factor mapping target crater diameters onto the lunar transition scale of the H-field catalogue."""
        if self.scaling is not None and getattr(self.scaling, "transition_nominal", 0.0) > 0.0:
            return float(scaling_bindings.LUNAR_TRANSITION_DIAMETER) / float(self.scaling.transition_nominal)
        return 1.0

    def _resolve_crater_pix(self, crater: RealMoonCrater) -> float:
        """Target spatial resolution (m) for drawing `crater`'s H-field."""
        if self._hfield_pix is not None:
            return float(self._hfield_pix)
        try:
            region = crater.ejecta_region
            if region is not None and region.n_face > 0:
                return float(math.sqrt(float(np.min(region.face_area))))
            return float(math.sqrt(float(self.surface.face_area[crater.face_index])))
        except Exception:  # noqa: BLE001
            return 0.0

    def _build_hfield_job(self, crater: RealMoonCrater) -> realmoon_bindings.PreparedHfieldJob:
        """Prepare the H-field and wall levels for ``crater`` in Rust and return an opaque job handle."""
        pix = self._resolve_crater_pix(crater)
        seed = getattr(crater, "hfield_seed", None)
        hfield_seed = None if seed is None else int(seed)
        wall, job = self._rust_hfield_model.prepare_crater_job(
            crater,
            str(crater.morphology_type),
            float(crater.diameter),
            self._lunar_diameter_scale(),
            pix,
            hfield_seed,
            self.rng,
        )
        object.__setattr__(crater._var, "_wall", wall if wall is not None else _NO_WALL)
        return job

    def hfield_data(self, crater: RealMoonCrater) -> tuple[NDArray[np.float64], NDArray[np.float64], float]:
        """
        Draw the rim outline and field of variation of a crater in Rust.

        Parameters
        ----------
        crater : RealMoonCrater
            The crater.

        Returns
        -------
        rim : NDArray[np.float64]
            R_rim(theta) / R at the bearings of the field.
        field : NDArray[np.float64]
            The field (m), n_theta x n_rho, on bearings (i + 1/2) 360 / n_theta degrees and warped radii from 0 to rho_max.
        rho_max : float
            The largest warped radius of the field.
        """
        job = self._build_hfield_job(crater)
        [result] = self._rust_hfield_model.execute_prepared_batch([job])
        return result

    def scarp_outline_data(self, crater: RealMoonCrater) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Draw the variation of the ring scarp of a multiring basin around the basin in Rust.

        Parameters
        ----------
        crater : RealMoonCrater
            The basin.

        Returns
        -------
        radius_factor, height_factor : NDArray[np.float64]
            The scarp radius and height around the basin as factors of `scarp_radius` and `scarp_height`;
            both empty for a crater without a scarp.
        """
        if not crater.has_scarp:
            return np.zeros(0), np.zeros(0)
        seed = getattr(crater, "hfield_seed", None)
        hfield_seed = None if seed is None else int(seed)
        return self._rust_hfield_model.draw_scarp_outline(
            crater,
            True,
            self._lunar_diameter_scale(),
            hfield_seed,
            self.rng,
        )

    def _build_emplace_job(self, crater: RealMoonCrater) -> realmoon_bindings.PreparedHfieldJob:
        """Prepare the H-field, wall levels, and scarp outline natively in Rust without Python array allocations."""
        pix = self._resolve_crater_pix(crater)
        seed = getattr(crater, "hfield_seed", None)
        hfield_seed = None if seed is None else int(seed)
        existing_scarp = getattr(crater._var, "_scarp_outline", None)
        return self._rust_hfield_model.prepare_crater_emplace_job(
            crater,
            str(crater.morphology_type),
            float(crater.diameter),
            self._lunar_diameter_scale(),
            pix,
            hfield_seed,
            self.rng,
            existing_scarp_radius=None if existing_scarp is None else existing_scarp[0],
            existing_scarp_height=None if existing_scarp is None else existing_scarp[1],
        )

    def _prepare_crater(self, crater: RealMoonCrater) -> None:
        """Prepare the rim outline, wall, and scarp inputs in Rust before the ray seed, deferring synthesis to fused batch execution."""
        super()._prepare_crater(crater)
        if getattr(crater._var, "_hfield", None) is None:
            if getattr(crater._var, "_hfield_pending", None) is None:
                object.__setattr__(crater._var, "_hfield_pending", self._build_emplace_job(crater))
        else:
            _ = crater.scarp_outline

    def _finalize_prepared_craters(self, craters: list[RealMoonCrater]) -> None:
        """Defer H-field synthesis to fused Rust `form_craters_prepared` execution so multi-MB fields stay in Rust."""
        return

    def _form_craters_binding(self, craters: list[RealMoonCrater], **kwargs: Any):
        prepared_jobs = [getattr(crater._var, "_hfield_pending", None) for crater in craters]
        if all(job is not None for job in prepared_jobs):
            precomputed = None
        else:
            precomputed = [
                None
                if job is not None
                else (*crater.hfield, *crater.scarp_outline, *crater.wall)
                for crater, job in zip(craters, prepared_jobs, strict=True)
            ]
        try:
            return realmoon_bindings.form_craters_prepared(
                hfield_model=self._rust_hfield_model,
                craters=craters,
                prepared_jobs=prepared_jobs,
                precomputed=precomputed,
                **kwargs,
            )
        finally:
            for crater in craters:
                if getattr(crater._var, "_hfield_pending", None) is not None:
                    object.__setattr__(crater._var, "_hfield_pending", None)

    def crater_profile(
        self,
        crater: RealMoonCrater,
        radial_distances: ArrayLike,
        bearings: ArrayLike | None = None,
        reference_elevations: ArrayLike | None = None,
        crater_cls: type[Crater] = RealMoonCrater,
        include_crater: bool = True,
        include_ejecta: bool = False,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Compute the elevation of a realistic lunar crater (see `BasicMoonMorphology.crater_profile`).

        The profile does not include the central peak, which is built on the surface when the crater is formed.
        """
        if not isinstance(crater, RealMoonCrater):
            crater = RealMoonCrater.maker(crater, morphology=self)
        r = np.asarray(radial_distances, dtype=np.float64)
        shape = r.shape
        r = np.ravel(r)
        b = np.zeros_like(r) if bearings is None else np.ravel(np.radians(np.asarray(bearings, dtype=np.float64)))
        ref = np.zeros_like(r) if reference_elevations is None else np.ravel(np.asarray(reference_elevations, dtype=np.float64))
        rim, field, rho_max = crater.hfield
        h = realmoon_bindings.realmoon_profile(
            radial_distances=np.ascontiguousarray(r),
            bearings=np.ascontiguousarray(np.broadcast_to(b, r.shape)),
            reference_elevations=np.ascontiguousarray(np.broadcast_to(ref, r.shape)),
            crater=crater,
            rim=rim,
            field=field,
            scarp_radius=crater.scarp_outline[0],
            scarp_height=crater.scarp_outline[1],
            wall_nominal=crater.wall[0],
            wall_levels=crater.wall[1],
            wall_params=crater.wall[2],
            rho_max=rho_max,
            include_crater=include_crater,
            include_ejecta=include_ejecta,
        )
        return np.reshape(np.asarray(h, dtype=np.float64), shape)
