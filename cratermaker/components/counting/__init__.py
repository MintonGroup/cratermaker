from __future__ import annotations

from abc import abstractmethod
from collections.abc import Callable, Sequence
from typing import TYPE_CHECKING, Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import basicmoon_bindings, counting_bindings
from cratermaker.components.counting._export import _CountingExportMixin
from cratermaker.components.counting._morphometry import (
    MORPHOMETRY_PARAMETER_NAMES,
    MeasuredMorphometry,
    MeasuredMorphometryBatch,
    _CountingMorphometryMixin,
)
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

if TYPE_CHECKING:
    from cratermaker.components.surface import LocalSurface, Surface


_N_LAYER = counting_bindings.COUNTING_N_LAYER
_MIN_FACE_FOR_COUNTING = counting_bindings.MIN_FACE_FOR_COUNTING
_DEFAULT_DEG_KV1 = float(getattr(basicmoon_bindings, "DEFAULT_DEG_KV1", 0.17))
_DEFAULT_DEG_GAMMA = float(getattr(basicmoon_bindings, "DEFAULT_DEG_GAMMA", 2.0))




class Counting(_CountingStorageMixin, _CountingExportMixin, _CountingPlotMixin, _CountingMorphometryMixin, ComponentBase):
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
        object.__setattr__(self, "_pending_emplaced_batch", None)
        object.__setattr__(self, "_observed", {})
        object.__setattr__(self, "_tagged_faces", {})
        object.__setattr__(self, "_has_superdomain_tags", False)
        object.__setattr__(self, "_output_dir_name", "data")
        object.__setattr__(self, "_legacy_output_dir_name", "counting")
        object.__setattr__(self, "_output_file_prefix", "craters")
        object.__setattr__(self, "_output_file_extension", "nc")
        object.__setattr__(self, "_shard_size", kwargs.pop("shard_size", 50))
        object.__setattr__(self, "_counting_store", None)
        object.__setattr__(self, "_mesh_cache", None)
        object.__setattr__(self, "_tally_mesh_cache", None)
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
        object.__setattr__(self, "_pending_emplaced_batch", None)
        self._observed = {}
        self._tagged_faces = {}
        self._has_superdomain_tags = False
        object.__setattr__(self, "_counting_store", None)
        object.__setattr__(self, "_mesh_cache", None)
        object.__setattr__(self, "_tally_mesh_cache", None)
        if self.parquet_store_path.exists():
            import shutil

            shutil.rmtree(self.parquet_store_path, ignore_errors=True)

        super().reset(**kwargs)
        return

    def _get_mesh_cache(
        self, count_superdomain: bool
    ) -> tuple[int, int, int, NDArray[np.bool_] | None, NDArray[np.int64], NDArray[np.int64]]:
        """Return cached ``(n_face, n_node, fill_value, is_local_face_bool, face_node_conn, node_face_conn)`` in O(1)."""
        surface = self._surface
        uxds = surface.uxds
        if uxds is None:
            raise ValueError(
                "Surface must have an associated Uxarray dataset to use for counting. This is commonly caused by using a HiResLocal surface type without setting the superdomain_scale_factor."
            )
        need_local = not count_superdomain and not surface.is_global
        cache = self._mesh_cache
        if (
            cache is not None
            and cache[0] == id(surface)
            and cache[1] is surface
            and cache[2] is uxds
            and cache[4] == surface.n_face
            and (not need_local or (cache[7] and cache[3] is getattr(surface, "_local", None)))
        ):
            _, _, _, _, n_face, n_node, fill_value, _, is_local_face, face_node_conn, node_face_conn = cache
            return n_face, n_node, fill_value, (is_local_face if need_local else None), face_node_conn, node_face_conn

        conn_args = surface._global_connectivity_args
        face_node_conn = conn_args["face_node_connectivity"]
        node_face_conn = conn_args["node_face_connectivity"]
        n_face = int(conn_args["n_face"])
        n_node = int(conn_args["n_node"])
        fill_value = int(conn_args["fill_value"])

        local_ready = False
        is_local_face: NDArray[np.bool_] | None = None
        if need_local:
            if "is_local_face" not in uxds.variables and hasattr(surface, "local"):
                _ = surface.local
                uxds = surface.uxds
            if "is_local_face" in uxds.variables:
                is_local_face = np.ascontiguousarray(uxds.variables["is_local_face"].data, dtype=bool)
            local_ready = True
        elif cache is not None and cache[1] is surface and cache[2] is uxds and cache[4] == n_face and cache[7]:
            local_ready = True
            is_local_face = cache[8]

        local_ref = getattr(surface, "_local", None)
        new_cache = (
            id(surface),
            surface,
            uxds,
            local_ref,
            n_face,
            n_node,
            fill_value,
            local_ready,
            is_local_face,
            face_node_conn,
            node_face_conn,
        )
        object.__setattr__(self, "_mesh_cache", new_cache)
        return n_face, n_node, fill_value, (is_local_face if need_local else None), face_node_conn, node_face_conn

    def _get_tally_mesh_cache(
        self,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64], NDArray[np.int64]]:
        """Return cached static ``(face_area, face_lon, face_lat, face_face_connectivity)`` arrays for ``tally``."""
        surface = self._surface
        uxds = surface.uxds
        cache = self._tally_mesh_cache
        if cache is not None and cache[0] is surface and cache[1] is uxds and cache[2] == surface.n_face:
            return cache[3], cache[4], cache[5], cache[6]
        area = np.ascontiguousarray(surface.face_area, dtype=np.float64)
        lon = np.ascontiguousarray(surface.face_lon, dtype=np.float64)
        lat = np.ascontiguousarray(surface.face_lat, dtype=np.float64)
        ff = surface._global_connectivity_args["face_face_connectivity"]
        object.__setattr__(self, "_tally_mesh_cache", (surface, uxds, int(surface.n_face), area, lon, lat, ff))
        return area, lon, lat, ff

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
        if self._morphology is not None and not isinstance(crater, self._morphology._CraterType):
            crater = self._morphology.Crater.maker(crater=crater)

        surface = self._surface
        if surface.uxds is None:
            raise ValueError(
                "Surface must have an associated Uxarray dataset to use for counting. This is commonly caused by using a HiResLocal surface type without setting the superdomain_scale_factor."
            )

        # Only tag if the crater is big enough
        base_region = crater.crater_region
        if base_region is None:
            return
        if add_to_emplaced:
            self._materialize_pending_emplaced()
            self._emplaced.append(crater)

        # The rest only tags the crater for observation, so skip extracting its tagging region when it will not be used
        if not add_to_observed or base_region.n_face < _MIN_FACE_FOR_COUNTING:
            return crater

        count_superdomain = bool(kwargs.pop("count_superdomain", self._count_superdomain))
        n_face, n_node, fill_value, is_local_face, face_node_conn, node_face_conn = self._get_mesh_cache(count_superdomain)

        face_indices_arg = (
            base_region.face_indices
            if isinstance(base_region.face_indices, slice)
            else np.ascontiguousarray(base_region.face_indices, dtype=np.int64)
        )
        cid_rdata = surface.ragged.get("crater_id")
        tagged = counting_bindings.tag_and_cookie_cut_crater(
            crater,
            face_indices_arg,
            np.ascontiguousarray(base_region.face_distance, dtype=np.float64),
            float(base_region.region_radius),
            int(_MIN_FACE_FOR_COUNTING),
            face_node_conn,
            node_face_conn,
            n_face,
            n_node,
            fill_value,
            surface,
            _TALLY_LONG_NAME,
            self._observed,
            self._tagged_faces,
            is_local_face,
            cid_rdata,
        )
        if tagged and count_superdomain:
            self._has_superdomain_tags = True

        return crater

    def add_batch(
        self,
        craters: Sequence[MorphologyCrater],
        regions: Sequence[LocalSurface | None] | None = None,
        add_to_observed: bool = True,
        add_to_emplaced: bool = True,
        **kwargs: Any,
    ) -> list[MorphologyCrater | None]:
        """
        Add a batch of craters to the surface in emplacement order in a single Rust FFI crossing.

        Preserves exact sequential cookie-cutting semantics across the batch while releasing the GIL
        during 1-ring closure and tag updates. Automatically falls back to per-crater :py:meth:`add`
        when a user subclass overrides ``Counting.add``.

        Parameters
        ----------
        craters : Sequence[MorphologyCrater]
            Craters to record, in chronological emplacement order.
        regions : Sequence[LocalSurface | None] or None, optional
            Optional pre-extracted ``crater_region`` views aligned with ``craters`` (avoiding property
            re-access before ``crater.reset()``). If None, reads ``crater.crater_region`` per crater.
        add_to_observed : bool, default=True
            Whether qualifying craters should be tagged on ``surface`` and tracked in ``self.observed``.
        add_to_emplaced : bool, default=True
            Whether craters with a valid surface region should be appended to ``self.emplaced``.
        **kwargs : Any
            Optional overrides such as ``count_superdomain``.

        Returns
        -------
        list[MorphologyCrater | None]
            Per-input emplaced crater (or ``None`` if a crater had no surface region).
        """
        n_in = len(craters)
        if n_in == 0:
            return []
        if regions is not None and len(regions) != n_in:
            raise ValueError("craters and regions must have the same length")

        if type(self).add is not Counting.add or not hasattr(counting_bindings, "tag_and_cookie_cut_craters_batch"):
            return [
                self.add(c, add_to_observed=add_to_observed, add_to_emplaced=add_to_emplaced, **kwargs)
                for c in craters
            ]

        surface = self._surface
        if surface.uxds is None:
            raise ValueError(
                "Surface must have an associated Uxarray dataset to use for counting. This is commonly caused by using a HiResLocal surface type without setting the superdomain_scale_factor."
            )

        morph = self._morphology
        crater_cls = morph._CraterType if morph is not None else None
        maker_fn = morph.Crater.maker if morph is not None else None

        if add_to_emplaced:
            self._materialize_pending_emplaced()

        out: list[MorphologyCrater | None] = []
        tag_craters: list[MorphologyCrater] = []
        tag_face_indices: list[Any] = []
        tag_face_distances: list[NDArray[np.float64]] = []
        tag_region_radii: list[float] = []

        for i, crater in enumerate(craters):
            if not isinstance(crater, Crater):
                raise TypeError("crater must be an instance of Crater")
            if crater_cls is not None and not isinstance(crater, crater_cls):
                crater = maker_fn(crater=crater)

            if regions is not None:
                reg = regions[i]
                base_region = crater.crater_region if reg is None else reg
            else:
                base_region = crater.crater_region

            if base_region is None:
                out.append(None)
                continue

            out.append(crater)
            if add_to_emplaced:
                self._emplaced.append(crater)

            if add_to_observed and base_region.n_face >= _MIN_FACE_FOR_COUNTING:
                fi = base_region.face_indices
                tag_craters.append(crater)
                tag_face_indices.append(fi if isinstance(fi, slice) else np.ascontiguousarray(fi, dtype=np.int64))
                tag_face_distances.append(np.ascontiguousarray(base_region.face_distance, dtype=np.float64))
                tag_region_radii.append(float(base_region.region_radius))

        if tag_craters:
            count_superdomain = bool(kwargs.pop("count_superdomain", self._count_superdomain))
            n_face, n_node, fill_value, is_local_face, face_node_conn, node_face_conn = self._get_mesh_cache(
                count_superdomain
            )
            cid_rdata = surface.ragged.get("crater_id")
            n_tagged = counting_bindings.tag_and_cookie_cut_craters_batch(
                tag_craters,
                tag_face_indices,
                tag_face_distances,
                tag_region_radii,
                int(_MIN_FACE_FOR_COUNTING),
                face_node_conn,
                node_face_conn,
                n_face,
                n_node,
                fill_value,
                surface,
                _TALLY_LONG_NAME,
                self._observed,
                self._tagged_faces,
                is_local_face,
                cid_rdata,
            )
            if n_tagged > 0 and count_superdomain:
                self._has_superdomain_tags = True

        return out

    def _prune_faces_arg(self) -> Any:
        if (
            not (self.count_superdomain or self._has_superdomain_tags)
            and not self.surface.is_global
            and hasattr(self.surface, "local")
            and self.surface.local is not None
        ):
            fi = self.surface.local.face_indices
            return fi if isinstance(fi, slice) else np.ascontiguousarray(fi, dtype=np.int64)
        return None

    def remove(self, crater_id: int) -> None:
        """
        Remove all instances of a crater id from the surface.

        Parameters
        ----------
        crater_id : int
            The ID of the crater to be removed.
        """
        self.remove_many([int(crater_id)])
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
        cid_rdata = self.surface.ragged.get("crater_id")
        counting_bindings.remove_crater_ids(
            ids_arr,
            crater_tags=cid_rdata,
            prune_faces=self._prune_faces_arg(),
            observed_dict=self.observed,
            tagged_faces_dict=self._tagged_faces,
            n_face=int(self.surface.n_face),
        )
        return

    def _rust_tally_model(self, **kwargs: Any) -> Any:
        """Return a native ``DepthCountModel`` when no Python degradation/visibility methods are overridden."""
        return None

    def tally(self, region: LocalSurface | None = None, quiet: bool = False, **kwargs: Any) -> None:
        """
        Tally the craters on the surface using the method of Minton et al. (2019) [#minton_equilibrium_2019]_.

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
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_

        """
        from cratermaker.components.surface import LocalSurface, Surface

        surface = self.surface
        use_superdomain = bool(self.count_superdomain or kwargs.get("count_superdomain", False) or self._has_superdomain_tags)
        if region is None:
            is_full_tally = True
            if surface.uxds is None or "crater_id" not in surface.ragged:
                return
            if not use_superdomain and not surface.is_global and hasattr(surface, "local") and surface.local is not None:
                fi = surface.local.face_indices
                active_faces = fi if isinstance(fi, slice) else np.ascontiguousarray(fi, dtype=np.int64)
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
                    region.face_indices
                    if isinstance(region.face_indices, slice)
                    else np.ascontiguousarray(np.asarray(region.face_indices, dtype=np.int64).ravel())
                )
                tags_complete = is_local_domain
        else:
            raise TypeError(f"Expected a LocalSurface, but got {type(region).__name__}.")

        obs_craters = list(self.observed.values())
        rust_model = self._rust_tally_model(**kwargs)
        face_area_f64, face_lon_f64, face_lat_f64, face_face_conn = self._get_tally_mesh_cache()
        pending = counting_bindings.run_tally(
            obs_craters,
            np.ascontiguousarray(surface.uxds.variables["face_elevation"].data, dtype=np.float64),
            face_area_f64,
            face_lon_f64,
            face_lat_f64,
            face_face_conn,
            surface.ragged["crater_id"],
            float(surface.radius),
            active_faces=active_faces,
            tags_complete_in_active=tags_complete,
            is_full_tally=is_full_tally,
            prune_faces=self._prune_faces_arg(),
            depth_model=rust_model,
            observed_dict=self.observed,
            tagged_faces_dict=self._tagged_faces,
        )

        # Custom user subclass fallback when `measure_degradation_state` or `visibility_function` is overridden in Python
        if pending is not None:
            measured_idx, relief, remove_ids = pending
            if measured_idx:
                counted_craters = [obs_craters[k] for k in measured_idx]
                Kd, Kv = self._degradation_and_visibility(counted_craters, relief, **kwargs)
                for c, kd_val, kv_val in zip(counted_craters, Kd, Kv, strict=True):
                    if kd_val >= kv_val:
                        remove_ids.append(int(c.id))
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
    def visibility_function(
        self,
        crater: Crater,
        Kv1: float = _DEFAULT_DEG_KV1,
        gamma: float = _DEFAULT_DEG_GAMMA,
        **kwargs: Any,
    ) -> float: ...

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
        return float(counting_bindings.completeness_diameter(min_face_area))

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
        center_lon, center_lat = self.surface.local_location
        return counting_bindings.filter_diameters_in_cap(
            np.ascontiguousarray(diameters, dtype=np.float64),
            np.ascontiguousarray(lons, dtype=np.float64),
            np.ascontiguousarray(lats, dtype=np.float64),
            float(center_lon),
            float(center_lat),
            float(self.surface.local_radius),
            float(self.surface.radius),
        )

    def _materialize_pending_emplaced(self) -> None:
        batch = self._pending_emplaced_batch
        if batch is not None:
            object.__setattr__(self, "_pending_emplaced_batch", None)
            if len(batch) > 0:
                self._emplaced.extend(batch.materialize(self._morphology, self._observed))

    def remove_complex_data(self):
        """
        Remove complex data from all observed and emplaced craters to free up memory. This is typically called after the tally step to clear out things like the affect node and face index sets.
        """
        for v in self.observed.values():
            v.remove_complex_data()
        for v in self._emplaced:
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
        object.__setattr__(self, "_mesh_cache", None)
        object.__setattr__(self, "_tally_mesh_cache", None)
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
        self._materialize_pending_emplaced()
        return self._emplaced

    @property
    def n_emplaced(self) -> int:
        """Number of craters that have been emplaced in the simulation in the current interval."""
        pending = self._pending_emplaced_batch
        return len(self._emplaced) + (len(pending) if pending is not None else 0)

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

    def _R_to_CSFD_scalar(d_val: float) -> float:
        mids, widths = counting_bindings.r_to_csfd_quadrature_nodes(float(d_val), float(Dlim))
        if mids.size == 0:
            return 0.0
        r_vals = np.ascontiguousarray(np.asarray(R(mids, *args), dtype=np.float64).ravel())
        if r_vals.size != mids.size:
            r_vals = np.fromiter((float(R(float(m), *args)) for m in mids), dtype=np.float64, count=mids.size)
        return float(counting_bindings.r_to_csfd_integrate(mids, widths, r_vals))

    if np.isscalar(D):
        return _R_to_CSFD_scalar(float(D))
    d_arr = np.asarray(D, dtype=np.float64)
    out = np.fromiter((_R_to_CSFD_scalar(float(v)) for v in d_arr.ravel()), dtype=np.float64, count=d_arr.size)
    return out.reshape(d_arr.shape)


def csfd_geometric_saturation(diameter: FloatLike | ArrayLike) -> FloatLike | ArrayLike:
    """
    Calculate the cumulative number of craters at geometric saturation for a given diameter.

    We use the definition of geometric saturation from Melosh (1989) [#melosh_craterbook_1989]_.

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
    .. [#melosh_craterbook_1989] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`_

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
        of geometric saturation (Minton et al., 2019 [#minton_equilibrium_2019]_).

    Returns
    -------
    FloatLike or ArrayLike
        The cumulative number of craters at equilibrium for the given diameter(s).

    References
    ----------
    .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_

    """
    from cratermaker.utils.sfd_utils import equilibrium_sfd

    res, _ = equilibrium_sfd(diameter, presentation="cumulative", model=f_geometric)
    return float(res.item()) if np.ndim(diameter) == 0 else res


__all__ = [
    "Counting",
    "MeasuredMorphometry",
    "MeasuredMorphometryBatch",
    "MORPHOMETRY_PARAMETER_NAMES",
    "R_to_CSFD",
    "csfd_geometric_saturation",
    "csfd_equilibrium",
]

import_components(__name__, __path__)
