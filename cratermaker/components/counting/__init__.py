from __future__ import annotations

from abc import abstractmethod
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import counting_bindings
from cratermaker.components.counting._export import _CountingExportMixin
from cratermaker.components.counting._plotting import (
    _CountingPlotMixin,
)
from cratermaker.components.counting._plotting import (
    _ring_polydata as _ring_polydata,
)
from cratermaker.components.counting._plotting import (
    _ring_vertex_count as _ring_vertex_count,
)
from cratermaker.components.counting._storage import _CountingStorageMixin
from cratermaker.components.crater import _TALLY_LONG_NAME, Crater
from cratermaker.components.morphology import Morphology, MorphologyCrater
from cratermaker.constants import VECTOR_DRIVER_TO_EXTENSION_MAP, FloatLike
from cratermaker.core.base import ComponentBase, import_components
from cratermaker.utils.general_utils import parameter

DRIVER_TO_EXTENSION_MAP = {"SCC": "scc", "VTK": "vtp", "VTP": "vtp", "CSV": "csv", **VECTOR_DRIVER_TO_EXTENSION_MAP}


if TYPE_CHECKING:
    from cratermaker.components.surface import LocalSurface, Surface


# The number of layers used for tagging faces with crater ids. This allows a single face to contain multiple crater ids
_N_LAYER = 8

# The minimum number of faces required in a region to perform crater counting, which corresponds to a roughly 6-8 pix diameter crater
_MIN_FACE_FOR_COUNTING = 100




class Counting(_CountingStorageMixin, _CountingExportMixin, _CountingPlotMixin, ComponentBase):
    """
    Base class for all crater counting models. It defines the interface for tallying the observable craters on a surface.
    """

    _registry: dict[str, Counting] = {}

    def __init__(
        self,
        surface: Surface | LocalSurface,
        reset: bool = True,
        count_superdomain: bool = False,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        surface : Surface | LocalSurface
            The surface or local surface view to be counted.
        reset : bool, optional
            Flag to indicate whether to reset the count and delete any old output files. Default is True.
        count_superdomain : bool, optional
            If True, craters whose tagging region lies in the superdomain of a |HiResLocalSurface| are tagged for counting as
            well as those in the local region. Default is False.
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.components.surface import Surface

        if "sim_dir" not in kwargs and "simdir" not in kwargs and hasattr(surface, "simdir"):
            kwargs["sim_dir"] = surface.simdir

        super().__init__(reset=reset, **kwargs)

        object.__setattr__(self, "_emplaced", [])
        object.__setattr__(self, "_observed", {})
        object.__setattr__(self, "_tagged_faces", {})
        object.__setattr__(self, "_has_superdomain_tags", False)
        object.__setattr__(self, "_output_dir_name", "data")
        object.__setattr__(self, "_legacy_output_dir_name", "counting")
        object.__setattr__(self, "_output_file_prefix", "craters")
        object.__setattr__(self, "_output_file_extension", "nc")
        object.__setattr__(self, "_shard_size", kwargs.pop("shard_size", 50))
        object.__setattr__(self, "_counting_store", None)
        object.__setattr__(self, "_surface", None)
        object.__setattr__(self, "_morphology", None)
        object.__setattr__(self, "_count_superdomain", False)
        self.count_superdomain = count_superdomain
        object.__setattr__(
            self,
            "_driver_to_extension_map",
            {"SCC": "scc", "VTK": "vtk", "VTP": "vtp", "CSV": "csv", **VECTOR_DRIVER_TO_EXTENSION_MAP},
        )
        self._surface = Surface.maker(surface, reset=reset, **kwargs)
        self._output_file_pattern += [
            f"observed_{self._output_file_prefix}*.{self._output_file_extension}",
            f"emplaced_{self._output_file_prefix}*.{self._output_file_extension}",
        ]

        if not reset:
            self.load(interval=-1)

        return

    @classmethod
    def maker(
        cls,
        counting: str | Counting | None = None,
        surface: Surface | LocalSurface | None = None,
        reset: bool = True,
        count_superdomain: bool = False,
        **kwargs: Any,
    ) -> Counting:
        """
        Initialize a Counting model with the given name or instance.

        Parameters
        ----------
        counting : str, Counting or None, default=None
            The name of the counting model to initialize. If None, the default model is used.
        surface : Surface | LocalSurface
            The surface or local surface view to be counted.
        reset : bool, optional
            Flag to indicate whether to reset the count and delete any old output files. Default is True
        count_superdomain : bool, optional
            If True, craters whose tagging region lies in the superdomain of a |HiResLocalSurface| are tagged for counting as
            well as those in the local region. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Counting
            An instance of the specified counting model.

        Raises
        ------
        KeyError
            If the specified counting component name not found in the registry.
        TypeError
            If the specified counting component type is not a string or a subclass of Counting.
        """
        if counting is None:
            counting = "depthcount"

        counting = super().maker(
            component=counting,
            surface=surface,
            reset=reset,
            count_superdomain=count_superdomain,
            **kwargs,
        )

        return counting

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Number of observed craters: {self.n_observed}\n"
        str_repr += f"Number of emplaced craters: {self.n_emplaced}\n"
        str_repr += f"Surface: <{self.surface.component_name}>\n"
        return str_repr

    def reset(self, **kwargs: Any) -> None:
        """
        Remove all craters count records from the surface and delete any output files.

        Parameters
        ----------
        **kwargs : Any
            |kwargs|
        """
        self.surface.add_tag(name="crater_id", long_name=_TALLY_LONG_NAME, tag=None, n_layer=self.n_layer)
        self._emplaced = []
        self._observed = {}
        self._tagged_faces = {}
        self._has_superdomain_tags = False
        object.__setattr__(self, "_counting_store", None)
        if self.parquet_store_path.exists():
            import shutil

            shutil.rmtree(self.parquet_store_path, ignore_errors=True)

        super().reset(**kwargs)
        return

    def add(
        self, crater: MorphologyCrater, add_to_observed: bool = True, add_to_emplaced: bool = True, **kwargs: Any
    ) -> MorphologyCrater:
        """
        Add a crater to the surface.

        Parameters
        ----------
        crater : Crater
            The crater to be added to the surface.
        add_to_observed : bool, optional
            If True, then craters that are big enough to be evaluated for counting will be added to a tally layer on the Surface so that it can be tracked for observability. If False, then the crater won't be stored for tallying in the observed list. Default is True.
        add_to_emplaced : bool, optional
            If True, then craters will be added to the list of emplaced craters if it is big enough. If False, then the crater won't be stored in the emplaced list. Default is True.
        **kwargs : Any
            |kwargs| ``count_superdomain`` overrides the model's :py:attr:`count_superdomain` for this crater.

        Returns
        -------
        MorphologyCrater or None
            The emplaced crater, or None if the crater has no region on the surface (it is too small or lies outside it).
        """
        if not isinstance(crater, Crater):
            raise TypeError("crater must be an instance of Crater")
        if not isinstance(crater, self.morphology._CraterType):
            crater = self.morphology.Crater.maker(crater=crater)

        if self.surface.uxds is None:
            raise ValueError(
                "Surface must have an associated Uxarray dataset to use for counting. This is commonly caused by using a HiResLocal surface type without setting the superdomain_scale_factor."
            )

        # Only tag if the crater is big enough
        base_region = crater.crater_region
        if base_region is None:
            return
        if add_to_emplaced:
            self.emplaced.append(crater)

        # The rest only tags the crater for observation, so skip extracting its tagging region when it will not be used
        if not add_to_observed or base_region.n_face < _MIN_FACE_FOR_COUNTING:
            return crater

        base_faces = (
            np.arange(self.surface.n_face, dtype=np.int64)[base_region.face_indices]
            if isinstance(base_region.face_indices, slice)
            else np.asarray(base_region.face_indices, dtype=np.int64)
        )
        tag_radius = counting_bindings.TAG_EXTENT * crater.radius
        if tag_radius < base_region.region_radius:
            seed_faces = base_faces[base_region.face_distance <= tag_radius]
            if seed_faces.size == 0:
                return crater
            tag_faces = self.surface._region_indices(seed_faces)[0]
        else:
            tag_faces = base_faces

        if tag_faces.size >= _MIN_FACE_FOR_COUNTING:
            count_superdomain = kwargs.pop("count_superdomain", self.count_superdomain)
            if count_superdomain:
                self._has_superdomain_tags = True
            is_local_face = None
            if not count_superdomain and not self.surface.is_global:
                if "is_local_face" not in self.surface.uxds.variables and hasattr(self.surface, "local"):
                    _ = self.surface.local
                if "is_local_face" in self.surface.uxds.variables:
                    is_local_face = self.surface.uxds.variables["is_local_face"].data
                    tag_faces = tag_faces[is_local_face[tag_faces]]
                    if tag_faces.size < _MIN_FACE_FOR_COUNTING:
                        return crater

            if "crater_id" not in self.surface.ragged:
                self.surface.add_tag(name="crater_id", long_name=_TALLY_LONG_NAME, tag=None)

            cid_rdata = self.surface.ragged["crater_id"]
            tag_faces_contig = np.ascontiguousarray(tag_faces, dtype=np.int64)
            cid_rdata.push_u64(tag_faces_contig, int(crater.id))

            self._tagged_faces[crater.id] = tag_faces_contig
            self.observed[crater.id] = crater

            # Cookie cutting: remove any smaller craters that are overlapped by this new crater's interior
            int_seed = base_faces[base_region.face_distance <= crater.radius]
            if int_seed.size > 0:
                interior_faces = (
                    self.surface._region_indices(int_seed)[0]
                    if crater.radius < base_region.region_radius
                    else base_faces
                )
                if is_local_face is not None:
                    interior_faces = interior_faces[is_local_face[interior_faces]]
                if interior_faces.size > 0:
                    interior_faces_contig = np.ascontiguousarray(interior_faces, dtype=np.int64)
                    unique_ids = cid_rdata.unique_u64(interior_faces_contig)
                    if unique_ids.size > 0:
                        removes = [
                            int(uid)
                            for uid in unique_ids
                            if int(uid) != crater.id
                            and (obs := self.observed.get(int(uid))) is not None
                            and obs.diameter < crater.diameter
                        ]
                        if removes:
                            cid_rdata.remove_u64(
                                np.asarray(removes, dtype=np.uint64),
                                interior_faces_contig,
                            )
                            for remove_id in removes:
                                tf = self._tagged_faces.get(remove_id)
                                still_present = cid_rdata.contains_u64(remove_id, tf)
                                if not still_present:
                                    self.observed.pop(remove_id, None)
                                    self._tagged_faces.pop(remove_id, None)

        return crater

    def remove(self, crater_id: int) -> None:
        """
        Remove all instances of a crater id from the surface.

        Parameters
        ----------
        crater_id : int
            The ID of the crater to be removed.
        """
        cid = int(crater_id)
        if "crater_id" in self.surface.ragged:
            cid_rdata = self.surface.ragged["crater_id"]
            tf = self._tagged_faces.pop(cid, None)
            cid_rdata.remove_u64(np.array([cid], dtype=np.uint64), tf)
        else:
            self._tagged_faces.pop(cid, None)
        self.observed.pop(cid, None)
        return

    def remove_many(self, crater_ids: ArrayLike) -> None:
        """
        Remove all instances of multiple crater IDs from the surface in a single pass.

        Parameters
        ----------
        crater_ids : array-like of int
            Collection of crater IDs to remove.
        """
        ids_arr = np.ascontiguousarray(np.atleast_1d(np.asarray(crater_ids, dtype=np.uint64)).ravel())
        if ids_arr.size == 0:
            return
        if "crater_id" in self.surface.ragged:
            cid_rdata = self.surface.ragged["crater_id"]
            if ids_arr.size <= 32 and all(int(uid) in self._tagged_faces for uid in ids_arr):
                faces = np.unique(np.concatenate([self._tagged_faces[int(uid)] for uid in ids_arr]))
                cid_rdata.remove_u64(ids_arr, np.ascontiguousarray(faces, dtype=np.int64))
            else:
                active_faces = None
                if (
                    not (self.count_superdomain or self._has_superdomain_tags)
                    and not self.surface.is_global
                    and hasattr(self.surface, "local")
                    and self.surface.local is not None
                ):
                    active_faces = np.ascontiguousarray(self.surface.local.face_indices, dtype=np.int64)
                cid_rdata.remove_u64(ids_arr, active_faces)
        for uid in ids_arr:
            cid = int(uid)
            self.observed.pop(cid, None)
            self._tagged_faces.pop(cid, None)
        return

    def fit_crater(self, crater: Crater, fit_vars: list[str, ...], fit_bounds: dict[str, tuple] | None = None, **kwargs) -> Crater:
        """
        Find the rim region of a crater on the surface.

        Parameters
        ----------
        crater : Crater
            The crater for which to find the rim region.
        fit_vars: list[str,...]
            List of crater parameters that will fit.
        fit_bounds: dict[str,tuple], optional
            Mapping of fit lower,upper bounds to fit parameters. If not provided, defaults will be used.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Crater
            A new Crater object with updated measured rim parameters.
        """
        if not isinstance(crater, Crater):
            raise TypeError("crater must be an instance of Crater")
        # TODO: Replace with new version that doesn't use OpenBLAS
        return crater

    def tally(self, region: LocalSurface | None = None, quiet: bool = False, **kwargs: Any) -> None:
        """
        Tally the craters on the surface using the method of Minton et al. (2019) [#]_.

        Parameters
        ----------
        region : LocalSurface, optional
            A LocalSurface region to count. If not supplied, then the associated surface property is used.
        quiet : bool, optional
            If True, suppress progress output. Default is False.
        **kwargs : Any
            |kwargs|

        References
        ----------
        .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_

        """
        from cratermaker.components.surface import LocalSurface, Surface

        surface = self.surface
        use_superdomain = bool(self.count_superdomain or kwargs.get("count_superdomain", False) or self._has_superdomain_tags)
        if region is None:
            is_full_tally = True
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            if not use_superdomain and not surface.is_global and hasattr(surface, "local") and surface.local is not None:
                active_faces = np.ascontiguousarray(surface.local.face_indices, dtype=np.int64)
                tags_complete = True
            else:
                active_faces = None
                tags_complete = False
        elif isinstance(region, Surface):
            is_full_tally = True
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            active_faces = None
            tags_complete = False
        elif isinstance(region, LocalSurface):
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            if region.is_global:
                is_full_tally = True
                active_faces = None
                tags_complete = False
            else:
                is_local_domain = (
                    not use_superdomain
                    and not surface.is_global
                    and hasattr(surface, "local")
                    and surface.local is not None
                    and region is surface.local
                )
                is_full_tally = is_local_domain
                active_faces = (
                    np.arange(*region.face_indices.indices(surface.n_face), dtype=np.int64)
                    if isinstance(region.face_indices, slice)
                    else np.ascontiguousarray(np.asarray(region.face_indices, dtype=np.int64).ravel())
                )
                tags_complete = is_local_domain
        else:
            raise TypeError(f"Expected a LocalSurface, but got {type(region).__name__}.")

        obs_craters = list(self.observed.values())
        n_obs = len(obs_craters)
        ids = np.fromiter((c.id for c in obs_craters), dtype=np.uint64, count=n_obs)
        locations = np.array(
            [c._var._measured_location or c._fixed.location for c in obs_craters], dtype=np.float64
        ).reshape(n_obs, 2)
        radii = np.fromiter((c.radius for c in obs_craters), dtype=np.float64, count=n_obs)
        multiring = np.fromiter((c.morphology_type == "multiring" for c in obs_craters), dtype=bool, count=n_obs)

        cid_offsets, cid_cols, *_ = surface.ragged["crater_id"].to_csr()
        tally = counting_bindings.tally_craters(
            ids=ids,
            lons=np.ascontiguousarray(locations[:, 0]),
            lats=np.ascontiguousarray(locations[:, 1]),
            radii=radii,
            multiring=multiring,
            face_elevation=np.ascontiguousarray(surface.uxds.variables["face_elevation"].data, dtype=np.float64),
            face_area=np.ascontiguousarray(surface.face_area, dtype=np.float64),
            face_lon=np.ascontiguousarray(surface.face_lon, dtype=np.float64),
            face_lat=np.ascontiguousarray(surface.face_lat, dtype=np.float64),
            face_face_connectivity=surface._global_connectivity_args["face_face_connectivity"],
            crater_id_offsets=np.ascontiguousarray(cid_offsets, dtype=np.uint64),
            crater_id_values=np.ascontiguousarray(cid_cols["values"], dtype=np.uint64),
            surface_radius=float(surface.radius),
            active_faces=active_faces,
            tags_complete_in_active=tags_complete,
        )

        remove_ids: list[int] = [int(oid) for oid in tally["orphan_ids"]]
        evaluated, has_tags = tally["evaluated"], tally["has_tags"]
        if is_full_tally:
            remove_ids.extend(ids[evaluated & ~has_tags].tolist())

        # Record the measured rim crest and floor of each measured crater, drop those that could not be measured, and drop those
        # degraded beyond recognition
        measured = np.flatnonzero(evaluated & has_tags)
        radius, rim, floor = (tally[k][measured] for k in ("radius", "rim_height", "floor_elevation"))
        valid = np.isfinite(radius) & (radius > 0.0) & np.isfinite(rim) & np.isfinite(floor)
        for k, r, h, z in zip(measured[valid].tolist(), radius[valid].tolist(), rim[valid].tolist(), floor[valid].tolist(), strict=True):
            crater = obs_craters[k]
            crater._var.measured_radius = r
            crater._var._measured_rim_height = h
            crater._var._measured_floor_elevation = z
        remove_ids.extend(ids[measured[~valid]].tolist())
        counted = measured[valid]
        if counted.size > 0:
            relief = rim[valid] - floor[valid]
            Kd, Kv = self._degradation_and_visibility([obs_craters[k] for k in counted], relief, **kwargs)
            remove_ids.extend(ids[counted[Kd >= Kv]].tolist())

        if remove_ids:
            self.remove_many(remove_ids)

        self.remove_complex_data()

        return

    def _degradation_and_visibility(
        self, craters: Sequence[Crater], relief: NDArray[np.float64], **kwargs: Any
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        The degradation states and visibility thresholds of craters whose rim and floor were just measured by `tally`.

        `relief` is the measured rim height minus floor elevation of each crater. Counting models may compute them for all
        the craters at once; by default, each crater is measured in turn with
        :py:meth:`measure_degradation_state` and :py:meth:`visibility_function`, using the measurements of the tally.
        """
        n = len(craters)
        Kd, Kv = np.empty(n), np.empty(n)
        for k, crater in enumerate(craters):
            crater._var._tally_cached = True
            try:
                Kd[k] = self.measure_degradation_state(crater, **kwargs)
                Kv[k] = self.visibility_function(crater, **kwargs)
            finally:
                crater._var._tally_cached = False
        return Kd, Kv

    @abstractmethod
    def measure_degradation_state(self, crater: Crater, **kwargs: Any) -> float: ...

    @abstractmethod
    def visibility_function(self, crater: Crater, Kv1: float = 0.17, gamma: float = 2.0, **kwargs: Any) -> float: ...

    @property
    def counting_area(self) -> float:
        """Effective crater counting area in m^2 (local region for HiResLocalSurface unless count_superdomain=True)."""
        if (
            not self.count_superdomain
            and hasattr(self.surface, "local")
            and self.surface.local is not None
            and hasattr(self.surface.local, "area")
        ):
            return float(self.surface.local.area)
        return float(self.surface.area)

    @property
    def completeness_diameter(self) -> float:
        """Estimated mesh-tagging completeness diameter in meters based on finest face area and ``_MIN_FACE_FOR_COUNTING``."""
        surf = (
            self.surface.local
            if (not self.count_superdomain and hasattr(self.surface, "local") and self.surface.local is not None)
            else self.surface
        )
        min_face_area = float(np.min(surf.face_area))
        return float(2.0 * np.sqrt(_MIN_FACE_FOR_COUNTING * min_face_area / np.pi))

    def _filter_to_counting_region(
        self,
        diameters: NDArray[np.float64],
        lons: NDArray[np.float64] | None,
        lats: NDArray[np.float64] | None,
    ) -> NDArray[np.float64]:
        """Filter crater diameters to the local counting region for HiResLocalSurface when not counting superdomain."""
        if (
            self.count_superdomain
            or lons is None
            or lats is None
            or not (hasattr(self.surface, "local_radius") and hasattr(self.surface, "local_location"))
        ):
            return diameters
        if diameters.size == 0:
            return diameters
        dists = np.asarray(
            self.surface.compute_distances(
                reference_location=self.surface.local_location,
                locations=np.column_stack((lons, lats)),
            ),
            dtype=np.float64,
        )
        return diameters[dists <= float(self.surface.local_radius)]

    def remove_complex_data(self):
        """
        Remove complex data from all observed and emplaced craters to free up memory. This is typically called after the tally step to clear out things like the affect node and face index sets.
        """
        for v in self.observed.values():
            v.remove_complex_data()
        for v in self.emplaced:
            v.remove_complex_data()
        return

    @property
    def surface(self):
        """The Surface object associated with this Counting object."""
        return self._surface

    @surface.setter
    def surface(self, value):
        from cratermaker.components.surface import LocalSurface, Surface

        if not isinstance(value, (Surface | LocalSurface)):
            raise TypeError("surface must be an instance of Surface or LocalSurface")
        self._surface = value

    @parameter
    def count_superdomain(self) -> bool:
        """Whether craters whose tagging region lies in the superdomain of a |HiResLocalSurface| are tagged for counting."""
        return self._count_superdomain

    @count_superdomain.setter
    def count_superdomain(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("count_superdomain must be a boolean value")
        self._count_superdomain = value

    @property
    def n_layer(self) -> int:
        """Number of layers in the counting model."""
        return _N_LAYER

    @property
    def observed(self) -> dict[int, Crater]:
        """Dictionary of observed craters on the surface keyed to the crater id."""
        return self._observed

    @property
    def emplaced(self) -> list[Crater]:
        """List of craters that have been emplaced in the simulation in the current interval in chronological order."""
        return self._emplaced

    @property
    def n_emplaced(self) -> int:
        """Number of craters that have been emplaced in the simulation in the current interval."""
        return len(self._emplaced)

    @property
    def n_observed(self) -> int:
        """Number of craters that have been observed on the surface in the current interval."""
        return len(self._observed)

    @property
    def Crater(self) -> type[Crater]:
        """The Crater class used for this counting component, which is determined by the morphology component."""
        if self._morphology is None:
            return Crater
        else:
            return self._morphology.Crater

    @property
    def morphology(self) -> Morphology:
        """
        The morphology component associated with this counting component, which determines the Crater class and the crater properties that are tracked in the simulation.

        Notes
        -----
        The Morphology component requires a Counting component, so this property is set by the Morphology component on initialization, rather than by the Counting component itself.
        """
        return self._morphology

    @morphology.setter
    def morphology(self, value):
        from cratermaker.components.morphology import Morphology

        if not isinstance(value, Morphology):
            raise TypeError("morphology must be an instance of the Morphology class.")
        self._morphology = value
        # Re-run any saved emplaced or observed craters through the new object's maker function so that we promote them to the new type
        for i, crater in enumerate(self.emplaced):
            self.emplaced[i] = self.Crater.maker(crater=crater)
        for id, crater in self.observed.items():
            self.observed[id] = self.Crater.maker(crater=crater)
        return


def R_to_CSFD(
    R: Callable[[FloatLike | ArrayLike], FloatLike | ArrayLike],
    D: FloatLike | ArrayLike,
    Dlim: FloatLike = 1e6,
    *args: Any,
) -> FloatLike | ArrayLike:
    """
    Convert R values to cumulative N values for a given D using the R-plot function.

    Parameters
    ----------
    R : R = f(D)
        A function that computes R given D.
    D : FloatLike or ArrayLike
        diameter in units of km.
    Dlim : FloatLike
        Upper limit on the diameter over which to evaluate the integral
    args : Any
        Additional arguments to pass to the R function

    Returns
    -------
    float or ArrayLike
        The cumulative number of craters greater than D in diameter.
    """

    def _R_to_CSFD_scalar(R, D, Dlim, *args):
        # Helper function to integrate the R function
        def integrand(D):
            return R(D, *args) / D**3  # This is dN/dD

        N = 0.0
        D_i = D
        while D_i < Dlim:
            D_next = D_i * np.sqrt(2.0)
            D_mid = (D_i + D_next) / 2  # Mid-point of the bin
            bin_width = D_next - D_i
            R_value = integrand(D_mid)
            N += R_value * bin_width
            D_i = D_next  # Move to the next bin

        return N

    return _R_to_CSFD_scalar(R, D, Dlim, *args) if np.isscalar(D) else np.vectorize(_R_to_CSFD_scalar)(R, D, Dlim, *args)


def csfd_geometric_saturation(diameter: FloatLike | ArrayLike) -> FloatLike | ArrayLike:
    """
    Calculate the cumulative number of craters at geometric saturation for a given diameter.

    We use the definition of geometric saturation from Melosh (1989) [#]_.

    Parameters
    ----------
    diameter : FloatLike or ArrayLike
        The diameter(s) for which to calculate the cumulative number of craters at geometric saturation.

    Returns
    -------
    FloatLike or ArrayLike
        The cumulative number of craters at geometric saturation for the given diameter(s).

    References
    ----------
    .. [#] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`_

    """
    from cratermaker.utils.sfd_utils import geometric_saturation_sfd

    res = geometric_saturation_sfd(diameter, presentation="cumulative")
    return float(res.item()) if np.ndim(diameter) == 0 else res


def csfd_equilibrium(diameter: FloatLike | ArrayLike, f_geometric: float | str = "minton2019") -> FloatLike | ArrayLike:
    """
    Calculate the cumulative number of craters at equilibrium for a given diameter.

    Parameters
    ----------
    diameter : FloatLike or ArrayLike
        The diameter(s) for which to calculate the cumulative number of craters at equilibrium.
    f_geometric : float or str, optional
        Either a named equilibrium preset (default ``"minton2019"`` -> ``0.0218``) or a float fraction
        of geometric saturation (Minton et al., 2019 [#]_).

    Returns
    -------
    FloatLike or ArrayLike
        The cumulative number of craters at equilibrium for the given diameter(s).

    References
    ----------
    .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_

    """
    from cratermaker.utils.sfd_utils import equilibrium_sfd

    res, _ = equilibrium_sfd(diameter, presentation="cumulative", model=f_geometric)
    return float(res.item()) if np.ndim(diameter) == 0 else res


import_components(__name__, __path__)
