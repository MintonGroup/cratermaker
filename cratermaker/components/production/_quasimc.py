"""Thin Python wrapper over the Rust Quasi-Monte Carlo solver, merger, and protected-zone engine."""

from __future__ import annotations

import copy
from collections.abc import Sequence
from dataclasses import replace
from pathlib import Path
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import production_bindings, rng_bindings
from cratermaker.components.crater import _CRATER_ID_FIELDS, Crater
from cratermaker.constants import _DSTD, PairOfFloats
from cratermaker.utils.general_utils import format_large_units, parameter


def _clone_craters_with_times(
    crater_cls: type[Crater],
    craters: Sequence[Crater],
    times: Sequence[float],
    common_kwargs: dict[str, Any],
) -> list[Crater]:
    """
    Assign emplacement ``times`` onto ``craters`` with batched ID hashing.

    Craters already of ``crater_cls`` are cloned in-memory with a single vectorized ``crater_ids`` hash pass,
    avoiding redundant ``Crater.maker`` calls; base craters needing class upgrade are converted once via
    ``crater_cls.maker``.
    """
    n = len(craters)
    if n == 0:
        return []

    fast_idx: list[int] = []
    for i, c in enumerate(craters):
        if isinstance(c, crater_cls):
            fast_idx.append(i)

    fast_ids: dict[int, np.uint64] = {}
    if fast_idx:
        n_fields = len(_CRATER_ID_FIELDS)
        id_mat = np.full((len(fast_idx), n_fields), np.nan, dtype=np.float64)
        for row, idx in enumerate(fast_idx):
            fx = craters[idx]._fixed
            t_val = float(times[idx])
            loc = fx.location
            for col, fname in enumerate(_CRATER_ID_FIELDS):
                if fname == "time":
                    id_mat[row, col] = t_val
                elif fname == "longitude":
                    if loc is not None:
                        id_mat[row, col] = float(loc[0])
                elif fname == "latitude":
                    if loc is not None:
                        id_mat[row, col] = float(loc[1])
                else:
                    val = getattr(fx, fname, None)
                    if val is not None:
                        id_mat[row, col] = float(val)
        computed_ids = rng_bindings.crater_ids(id_mat)
        for row, idx in enumerate(fast_idx):
            fast_ids[idx] = np.uint64(computed_ids[row])

    out: list[Crater] = []
    for i, (c, t) in enumerate(zip(craters, times, strict=True)):
        t_f = float(t)
        if i in fast_ids:
            cloned = object.__new__(type(c))
            for k, v in c.__dict__.items():
                if k not in ("_fixed", "_var"):
                    object.__setattr__(cloned, k, v)
            object.__setattr__(cloned, "_fixed", replace(c._fixed, id=fast_ids[i], time=t_f))
            object.__setattr__(cloned, "_var", copy.copy(c._var))
            out.append(cloned)
        else:
            out.append(crater_cls.maker(crater=c, time=t_f, **common_kwargs))
    return out


def _protected_zone_mask(
    diameters: ArrayLike,
    locations: ArrayLike,
    times: ArrayLike | None,
    protected_zones: Sequence[dict[str, Any]] | None,
    body_radius: float,
) -> NDArray[np.bool_]:
    """Return a boolean mask that is True for impacts excluded by at least one protected zone."""
    diam_arr = np.asarray(diameters, dtype=np.float64)
    shape = diam_arr.shape
    if not protected_zones or diam_arr.size == 0:
        return np.zeros(shape, dtype=bool)

    loc_arr = np.asarray(locations, dtype=np.float64)
    d_flat = np.ascontiguousarray(diam_arr.ravel(), dtype=np.float64)
    lons_flat = np.ascontiguousarray(loc_arr[..., 0].ravel(), dtype=np.float64)
    lats_flat = np.ascontiguousarray(loc_arr[..., 1].ravel(), dtype=np.float64)
    t_flat = (
        np.ascontiguousarray(np.asarray(times, dtype=np.float64).ravel(), dtype=np.float64)
        if times is not None
        else None
    )
    zones = [
        {
            "location": (float(z["location"][0]), float(z["location"][1])),
            "radius": float(z["radius"]),
            "max_diameter": float(z.get("max_diameter", 0.0)),
            "standoff_radii": float(z.get("standoff_radii", 0.0)),
            "time_start": None if z.get("time_start") is None else float(z["time_start"]),
            "time_end": None if z.get("time_end") is None else float(z["time_end"]),
        }
        for z in protected_zones
    ]
    mask = production_bindings.protected_zone_mask(
        d_flat,
        lons_flat,
        lats_flat,
        t_flat,
        zones,
        float(body_radius),
    )
    return mask.reshape(shape)


class _ProductionQuasiMCMixin:
    """Quasi-Monte Carlo crater management and merging methods for :class:`Production`."""

    def quasimc_merge(
        self,
        craters: list[Crater],
        time_start: float | None = None,
        time_end: float | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        protected_zones: Sequence[dict[str, Any]] | None = None,
        surface: Any | None = None,
        **kwargs,
    ):
        """
        Merge a randomly-generated list of craters with the quasi-Monte Carlo craters over a given time interval.
        """
        if not isinstance(craters, (list, tuple)) or (len(craters) > 0 and any(not isinstance(c, Crater) for c in craters)):
            raise ValueError("craters must be a list of Crater objects.")

        arguments = {
            "time_start": time_start,
            "time_end": time_end,
            "N_D": N_D,
            "N_D_end": N_D_end,
            **kwargs,
        }
        arguments = self._validate_sample_args(**arguments)
        time_start = arguments["time_start"]
        time_end = arguments["time_end"]

        rnglist: list[Crater] = []
        if len(craters) > 0:
            rnglist = [c for c in craters if c.time is not None and c.time <= time_start and c.time > time_end]
            untimed_craters = [c for c in craters if c.time is None]
            if untimed_craters:
                time_vals = self.compute_time(
                    diameters=np.array([c.diameter for c in untimed_craters], dtype=np.float64),
                    time_start=time_start,
                    time_end=time_end,
                )
                rnglist.extend(
                    _clone_craters_with_times(
                        self.Crater,
                        untimed_craters,
                        time_vals.tolist(),
                        vars(self.common_args),
                    )
                )

        if self.quasimc_craters is None:
            rnglist.sort(key=lambda c: c.diameter)
            return rnglist

        qmclist = [c for c in self.quasimc_craters if c.time <= time_start and c.time > time_end]
        if not rnglist and not qmclist:
            return []

        if protected_zones and qmclist:
            body_radius = (
                float(surface.radius)
                if surface is not None and hasattr(surface, "radius") and surface.radius is not None
                else float(self.target.radius)
            )
            in_zone = np.ascontiguousarray(
                _protected_zone_mask(
                    diameters=[c.diameter for c in qmclist],
                    locations=[c.location for c in qmclist],
                    times=[c.time for c in qmclist],
                    protected_zones=protected_zones,
                    body_radius=body_radius,
                ),
                dtype=bool,
            )
        else:
            in_zone = np.zeros(len(qmclist), dtype=bool)

        rng_d = np.fromiter((c.diameter for c in rnglist), dtype=np.float64, count=len(rnglist))
        rng_t = np.fromiter((c.time for c in rnglist), dtype=np.float64, count=len(rnglist))
        qmc_d = np.fromiter((c.diameter for c in qmclist), dtype=np.float64, count=len(qmclist))
        qmc_t = np.fromiter((c.time for c in qmclist), dtype=np.float64, count=len(qmclist))

        order = production_bindings.quasimc_merge_order(rng_d, rng_t, qmc_d, qmc_t, in_zone)
        return [qmclist[idx] if is_qmc else rnglist[idx] for is_qmc, idx in order]

    def _process_quasimc_craters(self, craters: list[Crater], **kwargs: Any) -> list[Crater]:
        """Process quasi-Monte Carlo craters in Rust to assign emplacement times and drop untagged entries."""
        valid_craters: list[Crater] = []
        for c in craters:
            has_nd = c.production_ND is not None and c.production_ND != [None, None, None]
            has_t = c.production_time is not None and c.production_time != [None, None]
            if has_nd or has_t or c.production_sequence is not None:
                valid_craters.append(c)
            else:
                print(
                    f"Skipping crater {c.name if c.name is not None else format_large_units(c.diameter, quantity='length')} because it has no production metadata"
                )

        n_valid = len(valid_craters)
        if n_valid == 0:
            self.diameter_range = (self.diameter_range[0], self.diameter_range[1])
            return []

        rust_model = self._rust_model
        sequences: list[int | None] = []
        anchor_kinds = np.zeros(n_valid, dtype=np.uint8)
        a0 = np.zeros(n_valid, dtype=np.float64)
        a1 = np.zeros(n_valid, dtype=np.float64)
        a2 = np.zeros(n_valid, dtype=np.float64)

        for i, c in enumerate(valid_craters):
            sequences.append(None if c.production_sequence is None else int(c.production_sequence))
            if c.production_ND is not None and c.production_ND != [None, None, None]:
                prod_diam, nmean, nsig = c.production_ND
                prod_diam_m = float(prod_diam) * 1e3
                nmean_si = float(nmean) / self.N_conversion_factor
                nsig_si = (0.0 if nsig is None else float(nsig)) / self.N_conversion_factor
                if rust_model is not None:
                    anchor_kinds[i] = 1
                    a0[i] = prod_diam_m
                    a1[i] = nmean_si
                    a2[i] = nsig_si
                else:
                    n1_mean, n1_sig = self._N1_from_ND(prod_diam_m, nmean_si, nsig_si)
                    anchor_kinds[i] = 2
                    a0[i] = float(n1_mean)
                    a1[i] = float(n1_sig)
            elif c.production_time is not None and c.production_time != [None, None]:
                tmean, tsig = c.production_time
                anchor_kinds[i] = 3
                a0[i] = float(tmean)
                a1[i] = 0.0 if tsig is None else float(tsig)

        if rust_model is not None:
            times = production_bindings.solve_quasimc_times_model(
                self.rng,
                rust_model,
                sequences,
                anchor_kinds,
                a0,
                a1,
                a2,
            )
        else:
            valid_time_max = None if self.valid_time[1] is None else float(self.valid_time[1])
            times = production_bindings.solve_quasimc_times_custom(
                self.rng,
                sequences,
                anchor_kinds,
                a0,
                a1,
                a2,
                valid_time_max,
                lambda t: float(self.function(diameter=_DSTD, time_start=t, validate_inputs=False)),
                lambda n: float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=n)),
            )

        t_list = times.tolist()
        processed = _clone_craters_with_times(self.Crater, valid_craters, t_list, vars(self.common_args))
        smallest_diameter = self.diameter_range[1]
        for c in valid_craters:
            if self.generator_type == "crater":
                smallest_diameter = min(smallest_diameter, c.diameter)
            else:
                smallest_diameter = min(smallest_diameter, c.projectile_diameter)

        self.diameter_range = (self.diameter_range[0], smallest_diameter)
        processed.sort(key=lambda c: c.time, reverse=True)
        return processed

    @parameter
    def quasimc_file(self) -> Path:
        """File containing the quasi-Monte Carlo craters."""
        return self._quasimc_file

    @quasimc_file.setter
    def quasimc_file(self, value) -> None:
        if value is not None:
            if isinstance(value, str):
                value = Path(value)
            if isinstance(value, Path):
                if not value.exists():
                    raise FileNotFoundError(f"quasimc_file {str(value)} not found")
                self._quasimc_file = value
            else:
                raise TypeError("quasimc_file must be a string or Path")

            self.quasimc_craters = self.Crater.from_file(self._quasimc_file, **vars(self.common_args))
        return

    @property
    def quasimc_craters(self) -> list[Crater]:
        """List of craters to be emplaced using quasi-Monte Carlo."""
        if len(self._quasimc_craters) > 0:
            if any(crater.time is None for crater in self._quasimc_craters):
                self._quasimc_craters = self._process_quasimc_craters(self._quasimc_craters)
        return self._quasimc_craters

    @quasimc_craters.setter
    def quasimc_craters(self, value: list[Crater] | None):
        if value is None or value == []:
            self._quasimc_craters = []
        elif not isinstance(value, list) or not all(isinstance(c, Crater) for c in value):
            raise TypeError("quasimc_craters must be a list of Crater objects")
        elif value is self._quasimc_craters and all(c.time is not None for c in value):
            # Class-upgrade pass (e.g. Simulation attaching MorphologyCrater) on already-solved QuasiMC craters:
            # preserve existing stochastic ages and only convert craters that are not yet instances of `self.Crater`.
            crater_cls = self.Crater
            if all(isinstance(c, crater_cls) for c in value):
                return
            common = vars(self.common_args)
            self._quasimc_craters = [
                c if isinstance(c, crater_cls) else crater_cls.maker(crater=c, **common) for c in value
            ]
        else:
            self._quasimc_craters = self._process_quasimc_craters(value)
