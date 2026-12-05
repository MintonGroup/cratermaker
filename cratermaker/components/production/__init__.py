from __future__ import annotations

from abc import abstractmethod
from collections.abc import Sequence
from pathlib import Path
from typing import Any, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import root_scalar

from cratermaker.bindings import montecarlo_bindings, production_bindings
from cratermaker.components.crater import Crater
from cratermaker.components.target import Target
from cratermaker.constants import _DSTD, FloatLike, PairOfFloats
from cratermaker.core.base import ComponentBase, import_components
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import format_large_units, parameter
from cratermaker.utils.montecarlo_utils import bounded_norm


def _elementwise(func, *args: ArrayLike) -> FloatLike | NDArray[np.float64]:
    """
    Apply a function of 1-D float arrays elementwise to broadcast arguments of any shape.

    Returns a float when every argument is a scalar, and otherwise an array of the broadcast shape.
    """
    arrays = np.broadcast_arrays(*(np.asarray(a, dtype=np.float64) for a in args))
    out = np.asarray(func(*(np.ascontiguousarray(a.ravel()) for a in arrays))).reshape(arrays[0].shape)
    return float(out) if out.ndim == 0 else out


def _protected_zone_mask(
    diameters: ArrayLike,
    locations: ArrayLike,
    times: ArrayLike | None,
    protected_zones: Sequence[dict[str, Any]] | None,
    body_radius: float,
) -> NDArray[np.bool_]:
    """Return a boolean mask that is True for impacts excluded by at least one protected zone."""
    diam_arr = np.asarray(diameters, dtype=np.float64)
    blocked = np.zeros(diam_arr.shape, dtype=bool)
    if not protected_zones or diam_arr.size == 0:
        return blocked

    loc_arr = np.asarray(locations, dtype=np.float64)
    lons = np.deg2rad(loc_arr[..., 0])
    lats = np.deg2rad(loc_arr[..., 1])
    time_arr = np.asarray(times, dtype=np.float64) if times is not None else None

    for zone in protected_zones:
        max_d = float(zone.get("max_diameter", 0.0))
        cand = diam_arr > max_d
        if time_arr is not None:
            t_start = zone.get("time_start")
            t_end = zone.get("time_end")
            if t_start is not None:
                cand &= time_arr <= float(t_start)
            if t_end is not None:
                cand &= time_arr >= float(t_end)
        if not np.any(cand):
            continue

        z_lon_deg, z_lat_deg = zone["location"]
        lon0 = np.deg2rad(float(z_lon_deg))
        lat0 = np.deg2rad(float(z_lat_deg))
        dlon = lons[cand] - lon0
        dlat = lats[cand] - lat0
        a = np.sin(0.5 * dlat) ** 2 + np.cos(lat0) * np.cos(lats[cand]) * np.sin(0.5 * dlon) ** 2
        dist = 2.0 * body_radius * np.arcsin(np.sqrt(np.clip(a, 0.0, 1.0)))

        z_radius = float(zone["radius"])
        standoff = float(zone.get("standoff_radii", 0.0))
        allowed_dist = z_radius + standoff * 0.5 * diam_arr[cand]
        cand_indices = np.flatnonzero(cand)
        blocked[cand_indices[dist <= allowed_dist]] = True

    return blocked


class Production(ComponentBase):
    """
    The base class for computing the production function for craters and projectiles.

    A production function gives the cumulative number of craters (or projectiles) per m² larger than a diameter that form
    between two times. A derived class defines it in one of two ways:

    * :py:meth:`_function`, the number larger than a diameter formed between two times, for any production function,
      including those whose size distribution changes with time.
    * :py:meth:`_csfd` and :py:meth:`_chronology`, for a separable production function: the number formed in the last 1 My
      times the number formed between the two times relative to the last 1 My.

    Everything else (sampling populations, converting crater densities to ages and back) is computed from it.
    """

    _registry: dict[str, Production] = {}

    def __init__(
        self,
        target: str | Target | None = None,
        quasimc_file: str | Path | None = None,
        quasimc_craters: list[Crater] | None = None,
        diameter_range: PairOfFloats | None = None,
        N_conversion_factor: float | None = None,
        D_conversion_factor: float | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        target : Target or str.
            The name of the target body for the impact. Default is "Moon"
        quasimc_file : str | Path, optional
            Path to a file (CSV or NetCDF) containing the parameters used for craters emplaced using the quasi-Monte Carlo method. This file should contain at a minimum the diameter (or radius) of each crater, its location (lon, lat), and one of either production_time or production_D and production_N (D in km, N in units given by the N_conversion_factor attribute).
        quasimc_craters : list[Crater], optional
            A list of Crater objects that are emplaced using the quasi-Monte Carlo method. This is an alternative to providing a quasimc_file. Only one of either quasimc_file or quasimc_craters should be provided.
        diameter_range : PairOfFloats, optional
            The minimum and maximum crater diameter to sample from in meters. If not provided, the default is (0, inf), unless quasimc_file or quasimc_craters is provided, in which case the upper range will be set based on the smallest diameter in the quasi-Monte Carlo data.
        N_conversion_factor : float, optional
            The conversion factor to apply to the N values in the quasi-Monte Carlo data to convert them to units of number per m².  The default is 1e12, which represents number of craters per 10⁶ km²
        D_conversion_factor : float, optional
            The conversion factor to apply to the D values in the quasi-Monte Carlo data to convert them to units of meters. The default is 1e3, which represents diameters in km.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        cls = type(self)
        if cls._function is Production._function and (cls._csfd is Production._csfd or cls._chronology is Production._chronology):
            raise TypeError(f"{cls.__name__} must define _function, or both _csfd and _chronology")
        super().__init__(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
        object.__setattr__(self, "_valid_generator_types", ["crater", "projectile"])
        if "_generator_type" not in self.__dict__:
            # Craters, unless a derived class has already set the type (or sets it after this)
            object.__setattr__(self, "_generator_type", "crater")
        object.__setattr__(self, "_quasimc_file", None)
        object.__setattr__(self, "_quasimc_craters", [])
        object.__setattr__(self, "_N_conversion_factor", None)
        object.__setattr__(self, "_D_conversion_factor", None)
        object.__setattr__(self, "_diameter_range", None)
        object.__setattr__(self, "_Crater", None)
        object.__setattr__(self, "_target", None)
        self._target = Target.maker(target, **kwargs)
        self.diameter_range = diameter_range

        if quasimc_file is not None and quasimc_craters is not None:
            raise ValueError("Cannot provide both quasimc_file and quasimc_craters")

        if quasimc_file is not None:
            self.quasimc_file = quasimc_file
        if quasimc_craters is not None:
            self.quasimc_craters += quasimc_craters
        self.N_conversion_factor = N_conversion_factor
        self.D_conversion_factor = D_conversion_factor

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Generator type {self.generator_type}\n"
        str_repr += f"Diameter range: {format_large_units(self.diameter_range[0], quantity='length')} to {format_large_units(self.diameter_range[1], quantity='length')}\n"
        str_repr += f"N(D) units: {self.N_D_units}\n"
        if self.quasimc_file is not None:
            str_repr += f"Quasi-Monte Carlo file: {self.quasimc_file}\n"
        if self.quasimc_craters is not None:
            str_repr += f"Number of quasi-Monte Carlo craters: {len(self.quasimc_craters)}\n"
        return str_repr

    @classmethod
    def maker(
        cls,
        production: str | Production | None = None,
        target: Target | str | None = None,
        quasimc_file: str | Path | None = None,
        quasimc_craters: list[Crater] | None = None,
        diameter_range: PairOfFloats | None = None,
        N_conversion_factor: float | None = None,
        D_conversion_factor: float | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ) -> Production:
        """
        Initialize a Production model with the given name or instance.

        Parameters
        ----------
        production : str | Production | None, optional
            The production model to use. This can be either a string or a Production instance.
            If None, the default production model is "neukum" and the version is based on the target (if provided), either Moon, Mars, or Projectile for all other bodies. Default is "Moon"
        target : Target | str | None, optional
            The target body for the impact. Can be a Target object or a string representing the target name.
        quasimc_file : str | Path, optional
            Path to a file (CSV or NetCDF) containing the parameters used for craters emplaced using the quasi-Monte Carlo method. This file should contain at a minimum the diameter (or radius) of each crater, its location (lon, lat), and one of either production_time or production_D and production_N (D in km, N in units given by the N_conversion_factor attribute).
        quasimc_craters : list[Crater], optional
            A list of Crater objects that are emplaced using the quasi-Monte Carlo method. This is an alternative to providing a quasimc_file. Only one of either quasimc_file or quasimc_craters should be provided.
        diameter_range : PairOfFloats, optional
            The minimum and maximum crater diameter to sample from in meters. If not provided, the default is (0, inf), unless quasimc_file or quasimc_craters is provided, in which case the upper range will be set based on the smallest diameter in the quasi-Monte Carlo data.
        N_conversion_factor : float, optional
            The conversion factor to apply to the N values in the quasi-Monte Carlo data to convert them to units of number per m².  The default is 1e12, which represents number of craters per 10⁶ km²
        D_conversion_factor : float, optional
            The conversion factor to apply to the D values in the quasi-Monte Carlo data to convert them to units of meters. The default is 1e3, which represents diameters in km.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Production
            An instance of the specified production model.

        Raises
        ------
        KeyError
            If the specified production component name not found in the registry.
        TypeError
            If the specified production component type is not a string or a subclass of Production.
        ValueError
            If there is an error initializing the production model.

        """
        set_version = False
        explicit_neukum = False
        version = None
        if production is None:
            set_version = True
        elif isinstance(production, str):
            production = production.lower()
            if production == "neukum":
                set_version = True
                explicit_neukum = True
        else:
            version = kwargs.pop("version", None)

        if set_version:
            version = kwargs.pop("version", None)
            if target is None and version is not None and version in ["Moon", "Mars"]:
                target = version
            target = Target.maker(target, **kwargs)
            if explicit_neukum or target.name in ["Mercury", "Venus", "Earth", "Moon", "Mars"]:
                production = "neukum"
                if version is None or (isinstance(version, str) and version.lower() != "projectile"):
                    if target.name in ["Moon", "Mars"]:
                        version = target.name
                    else:
                        version = "projectile"
                elif isinstance(version, str) and version.lower() == "projectile":
                    version = "projectile"
            else:
                if target.name in production_bindings.zahnle_pec():
                    production = "zahnle"
                    version = target.name
                else:
                    production = "powerlaw"
        version = kwargs.pop("version", version)
        return super().maker(
            component=production,
            version=version,
            target=target,
            quasimc_file=quasimc_file,
            quasimc_craters=quasimc_craters,
            diameter_range=diameter_range,
            N_conversion_factor=N_conversion_factor,
            D_conversion_factor=D_conversion_factor,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )

    def chronology(
        self,
        time_start: FloatLike | Sequence[FloatLike] | ArrayLike = 1.0,
        time_end: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
        validate_inputs: bool = True,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """
        Returns the number of craters produced over a given age range relative to the number produced in the last 1 My.

        This validates the inputs and then calls the model-specific :py:meth:`_chronology` method. For a production function
        whose size distribution changes with time, this is the chronology of craters larger than 1 km.

        Parameters
        ----------
        time_start : FloatLike or ArrayLike, default=1.0
            Age in the past relative to the present day to compute cumulative SFD in units of My.
        time_end : FloatLike or ArrayLike, optional
            The ending age in the past relative to the present day to compute cumulative SFD in units of My. The default is 0 (present day).
        validate_inputs: bool, default=True
            If True, the function will check the validity of the time_start and time_end arguments. If False, no check is performed, and the arguments are assumed to be valid. This can be used to speed up the function, particularly if it is called as part of a solver or optimization routine where the inputs are already known to be valid.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or ArrayLike
            The number of craters relative to the amount produced in the last 1 My between time_start and time_end.
        """
        if "age" in kwargs:
            time_start = kwargs.pop("age")
        if validate_inputs:
            time_start, time_end = self._validate_age(time_start, time_end)
        elif time_end is None:
            time_end = 0.0 if np.isscalar(time_start) else np.zeros_like(time_start)
        return self._chronology(time_start=time_start, time_end=time_end, **kwargs)

    def csfd(self, diameter: FloatLike | ArrayLike, validate_inputs: bool = True, **kwargs: Any) -> FloatLike | ArrayLike:
        """
        Return the cumulative size frequency distribution of craters or projectiles (depending on generator_type) larger than diameter in m relative to age = 1 My ago per m².

        This validates the inputs and then calls the model-specific :py:meth:`_csfd` method.

        Parameters
        ----------
        diameter : FloatLike or ArrayLike
            units of meter
        validate_inputs: bool, default=True
            If True, the function will check the validity of the diameter argument. If False, no check is performed, and the argument is assumed to be valid. This can be used to speed up the function, particularly if it is called as part of a solver or optimization routine where the inputs are already known to be valid.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or numpy array
           Cumulative number density of per m² greater than the input diameter in m relative to the reference age of 1 My.
        """
        if validate_inputs:
            diameter, _ = self._validate_csfd(diameter=diameter)
        return self._csfd(diameter=diameter, **kwargs)

    def _chronology(
        self,
        time_start: FloatLike | ArrayLike,
        time_end: FloatLike | ArrayLike,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """
        Model-specific chronology function: the number of craters formed between two times relative to the last 1 My.

        A separable production function defines this along with :py:meth:`_csfd`. By default, it is computed from
        :py:meth:`_function` for craters larger than 1 km. It is called by :py:meth:`chronology` after the inputs have been
        validated, so implementations can assume that time_start and time_end are valid and that time_end is not None.

        Parameters
        ----------
        time_start : FloatLike or ArrayLike
            Age in the past relative to the present day in units of My.
        time_end : FloatLike or ArrayLike
            The ending age in the past relative to the present day in units of My.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or ArrayLike
            The number of craters relative to the amount produced in the last 1 My between time_start and time_end.
        """
        return self._function(_DSTD, time_start, time_end, **kwargs) / self._function(_DSTD, 1.0, 0.0, **kwargs)

    def _csfd(self, diameter: FloatLike | ArrayLike, **kwargs: Any) -> FloatLike | ArrayLike:
        """
        Model-specific cumulative size-frequency distribution: the number of craters per m² larger than a diameter formed in the last 1 My.

        A separable production function defines this along with :py:meth:`_chronology`. By default, it is computed from
        :py:meth:`_function`. It is called by :py:meth:`csfd` after the inputs have been validated, so implementations can
        assume that diameter is valid.

        Parameters
        ----------
        diameter : FloatLike or ArrayLike
            Diameter in units of meters.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or ArrayLike
           Cumulative number density per m² greater than the input diameter relative to the reference age of 1 My.
        """
        return self._function(diameter, 1.0, 0.0, **kwargs)

    def _function(
        self,
        diameter: FloatLike | ArrayLike,
        time_start: FloatLike | ArrayLike,
        time_end: FloatLike | ArrayLike,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """
        Model-specific production function: the number of craters per m² larger than a diameter formed between two times.

        Define this for a production function whose size distribution changes with time. By default, it is the product of
        :py:meth:`_csfd` and :py:meth:`_chronology`. It is called after the inputs have been validated, with arguments that
        broadcast against each other (NumPy rules), and must return the broadcast shape.

        Parameters
        ----------
        diameter : FloatLike or ArrayLike
            Diameter in units of meters.
        time_start : FloatLike or ArrayLike
            Age in the past relative to the present day in units of My.
        time_end : FloatLike or ArrayLike
            The ending age in the past relative to the present day in units of My.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or ArrayLike
            The cumulative number of craters per m² larger than diameter formed between time_start and time_end.
        """
        return np.asarray(self._csfd(diameter, **kwargs)) * np.asarray(self._chronology(time_start, time_end, **kwargs))

    def _production_table(self, times: NDArray[np.float64], diameters: NDArray[np.float64], **kwargs: Any) -> NDArray[np.float64]:
        """The number per m² larger than each diameter formed in each step of the time grid (rows), for sampling."""
        table = self._function(diameters[None, :], times[1:, None], times[:-1, None], **kwargs)
        return np.ascontiguousarray(np.broadcast_to(table, (times.size - 1, diameters.size)), dtype=np.float64)

    def function(
        self,
        diameter: FloatLike | Sequence[FloatLike] | ArrayLike = 1.0,
        time_start: FloatLike | Sequence[FloatLike] | ArrayLike = 1.0,
        time_end: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
        age: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
        validate_inputs: bool = True,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Return the cumulative size-frequency distribution of impactors or craters over a given age range and diameter.

        This validates the inputs and then calls the model-specific :py:meth:`_function` method. When both the diameters
        and the times are arrays, the result has one row per diameter and one column per time.

        Parameters
        ----------
        diameter : FloatLike or numpy array
            Diameter(s) in units of meters to compute corresponding cumulative number density value.
        time_start : FloatLike or ArrayLike, default=1.0
            Age in the past in units of My relative to the present, which is used compute the cumulative SFD.
        age : FloatLike or ArrayLike, optional
            Equilvalent to time_start. Passing this overrides the value of time_start.
        time_end : FloatLike or ArrayLike, optional
            The ending age in units of My relative to the present, which is used to compute the cumulative SFD. The default is 0 (present day).
        validate_inputs: bool, default=True
            If True, the function will check that the validity of age, time_end, and diameter arguments. If False, no check is performed, and the arguments are assumed to be valid. This can be used to speed up the function, particularly if it is called as part of a solver or optimization routine where the inputs are already known to be valid.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or numpy array of FloatLike
            The cumulative number of craters per square meter greater than the input diameter that would be expected to form on a
            surface over the given age range.
        """
        if age is not None:
            time_start = age
        if validate_inputs:
            time_start, time_end = self._validate_age(time_start, time_end)
            diameter, _ = self._validate_csfd(diameter=diameter)

        if time_end is None:
            time_end = 0.0
        diameter = np.asarray(diameter, dtype=np.float64)
        time_start = np.asarray(time_start, dtype=np.float64)
        time_end = np.asarray(time_end, dtype=np.float64)
        time_ndim = np.broadcast(time_start, time_end).ndim
        if diameter.ndim > 0 and time_ndim > 0:
            # Arrays of diameters and times give a table: one row per diameter, one column per time
            diameter = diameter.reshape(diameter.shape + (1,) * time_ndim)
        return np.asarray(self._function(diameter, time_start, time_end, **kwargs), dtype=np.float64)[()]

    def sample(
        self,
        time_start: FloatLike | None = None,
        time_end: FloatLike | None = None,
        diameter_number: PairOfFloats | None = None,
        diameter_number_end: PairOfFloats | None = None,
        diameter_range: PairOfFloats | None = None,
        area: FloatLike | None = None,
        compute_time: bool = True,
        **kwargs: Any,
    ) -> np.ndarray:
        """
        Sample diameters and ages from the production function.

        This function can either sample from a given age range or
        from a given cumulative number/diameter pair (but not both).

        The production function is tabulated on 1000 equal steps of the time interval and 50 diameters evenly spaced in
        log(D) over the diameter range. The number of craters is drawn from a Poisson distribution with the expected number
        within the diameter range, and each crater's time step is chosen with probability proportional to the number formed
        in it, its diameter from the size distribution of that step, and its time uniformly within the step (in Rust,
        ``montecarlo_bindings.sample_population``), so the size distribution may change with time.

        Parameters
        ----------
        time_start : FloatLike, optional
            Age in the past in units of My relative to the present, which is used compute the cumulative SFD.
        time_end : FloatLike, optional
            The ending age in units of My relative to the present, which is used to compute the cumulative SFD. The default is 0 (present day).
        diameter_number : PairOfFloats, optional
            A pair of diameter and cumulative number values, in the form of a (D, N). If provided, the function will convert this value
            to a corresponding age and use the production function for a given age.
        diameter_number_end : PairOfFloats, optional
            A pair of diameter and cumulative number values, in the form of a (D, N). If provided, the function will convert this
            value to a corresponding reference age and use the production function for a given age.
        diameter_range : PairOfFloats, optional
            The minimum and maximum crater diameter to sample from in meters. If not provided, the :py:attr:`~cratermaker.components.production.Production.diameter_range` value will be used.
        area : FloatLike, optional
            The area in m² over which the production function is evaluated to generate the expected number, which is the production
            function over the input age/cumulative number range at the minimum diameter.
        compute_time : bool, optional
            If True, the function will return the sampled ages in addition to the diameters. The default is True.
        **kwargs: Any
            Any additional keywords that are passed to |production.function|.

        Returns
        -------
        numpy array
            The sampled diameter values, in order of decreasing age.
        numpy array
            The sampled age values (from oldest to youngest) if compute_time is True, otherwise empty.

        """
        arguments = {
            "time_start": time_start,
            "time_end": time_end,
            "diameter_number": diameter_number,
            "diameter_number_end": diameter_number_end,
            "diameter_range": diameter_range,
            "area": area,
            "compute_time": compute_time,
            **kwargs,
        }
        arguments = self._validate_sample_args(**arguments)
        time_start = arguments["time_start"]
        time_end = arguments["time_end"]
        diameter_range = arguments["diameter_range"]
        area = arguments["area"]
        compute_time = arguments["compute_time"]
        kwargs.pop("validate_inputs", None)

        dmin, dmax = (float(d) for d in diameter_range)
        if dmax <= dmin or time_start <= time_end:
            return np.empty(0), np.empty(0)
        model = self._rust_model
        if model is not None:
            diameters, times = model.sample(self.rng, time_start, time_end, (dmin, dmax), area)
        else:
            grid_times, grid_diameters = montecarlo_bindings.population_grids(time_start, time_end, dmin, dmax)
            table = self._production_table(grid_times, grid_diameters, **kwargs)
            diameters, times = montecarlo_bindings.sample_population(self.rng, grid_times, grid_diameters, table, area)
        return diameters, (times if compute_time else np.empty(0))

    def spatial_weight(self, lon: ArrayLike, lat: ArrayLike, **kwargs: Any) -> NDArray[np.float64]:
        """
        Return the relative production rate as a function of location on the surface.

        The weight multiplies the spatially averaged production function, so it should be normalized such that its area-weighted
        mean over the whole surface is 1. The default implementation is spatially uniform. Derived classes can override this to
        model non-uniform cratering, such as latitudinal or apex/antapex asymmetries.

        Parameters
        ----------
        lon : ArrayLike
            Longitude(s) in degrees.
        lat : ArrayLike
            Latitude(s) in degrees.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        NDArray[np.float64]
            The relative production rate at each location, with the same shape as `lon`.
        """
        return np.ones_like(np.asarray(lon, dtype=np.float64))

    def compute_time(self, diameters: ArrayLike, time_start: float, time_end: float = 0.0, **kwargs: Any) -> np.ndarray:
        """
        Compute the ages of craters with given diameters based on the production function.

        Parameters
        ----------
        diameters : ArrayLike
            The diameters of the craters in meters.
        time_start : float
            The starting age in My relative to the present, which is used to compute the cumulative SFD.
        time_end : float, optional
            The ending age in My relative to the present, which is used to compute the cumulative SFD. The default is 0 (present day).
        **kwargs: Any
            Any additional keywords that are passed to |production.function|.

        Returns
        -------
        numpy array
            The computed ages, one for each diameter, in the order of the diameters.

        Notes
        -----
        The production function is tabulated on 1000 equal steps of the interval and 50 diameters spanning the given
        diameters. The age of each crater is drawn from a step chosen with probability proportional to the number of craters
        of its diameter formed in it, then uniformly within the step (in Rust, ``montecarlo_bindings.sample_population_times``),
        so the ages of craters of different sizes differ when the size distribution changes with time.
        """
        diameters = np.ascontiguousarray(diameters, dtype=np.float64).ravel()
        if diameters.size == 0:
            return np.empty(0)
        model = self._rust_model
        if model is not None:
            return model.sample_times(self.rng, float(time_start), float(time_end), diameters)
        dmin, dmax = montecarlo_bindings.spanning_diameter_range(diameters)
        grid_times, grid_diameters = montecarlo_bindings.population_grids(float(time_start), float(time_end), dmin, dmax)
        table = self._production_table(grid_times, grid_diameters, **kwargs)
        return montecarlo_bindings.sample_population_times(self.rng, grid_times, grid_diameters, table, diameters)

    def age_from_D_N(
        self,
        diameter: FloatLike | Sequence[FloatLike] | ArrayLike,
        cumulative_number_density: FloatLike | Sequence[FloatLike] | ArrayLike,
        validate_inputs: bool = True,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """
        Return the age in My for a given number density of craters and diameter.

        Parameters
        ----------
        diameter : float-like or array-like
            diameter of the crater in m
        cumulative_number_density : float-like or array-like
            number density of craters per m² surface area greater than the input diameter
        validate_inputs : bool, optional
            If True, the function will validate the inputs. The default is True.
        **kwargs: Any
            Any additional keywords that are passed to |production.function|.

        Returns
        -------
        float_like or numpy array
            The age in My for the given relative number density of craters.
        """
        if validate_inputs:
            diameter, cumulative_number_density = self._validate_csfd(
                diameter=diameter, cumulative_number_density=cumulative_number_density
            )
        model = self._rust_model
        if model is not None:
            return _elementwise(model.age_from_d_n, diameter, cumulative_number_density)

        def _root_func(t, d, n):
            kwargs.pop("validate_inputs", None)
            retval = self.function(diameter=d, time_start=t, validate_inputs=False, **kwargs) - n
            return retval

        xtol = 1e-8
        x0 = 4000.0
        if self.valid_time[0] is not None:
            xlo = self.valid_time[0]
        else:
            xlo = 0.0
        if self.valid_time[1] is not None:
            xhi = self.valid_time[1]
        else:
            xhi = 1e6
        retval = []
        darr = np.array(diameter)
        narr = np.array(cumulative_number_density)
        converged = []
        flag = []
        for i, d in np.ndenumerate(darr):
            dval = float(d.item())
            nval = float(narr[i].item())
            sol = root_scalar(
                lambda t, d=dval, n_i=nval: _root_func(t, d, n_i),
                x0=x0,
                xtol=xtol,
                method="brentq",
                bracket=[xlo, xhi],
            )
            retval.append(sol.root)
            converged.append(sol.converged)
            flag.append(sol.flag)
        retval = np.array(retval)
        converged = np.array(converged)
        flag = np.array(flag)
        if np.all(converged):
            return retval.item() if np.isscalar(diameter) else retval
        else:
            raise ValueError(
                f"The root finding algorithm did not converge for all values of diameter and cumulative_number. Flag {flag}"
            )

    def D_from_N_age(
        self,
        cumulative_number_density: FloatLike | Sequence[FloatLike] | ArrayLike,
        time_start: FloatLike | Sequence[FloatLike] | ArrayLike,
        time_end: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
        validate_inputs: bool = True,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """
        Return the diameter for a given number density of craters and age.

        Parameters
        ----------
        cumulative_number_density : float-like or array-like
            number density of craters per m² surface area greater than the input diameter
        time_start : FloatLike or ArrayLike, default=1.0
            Age in the past in units of My relative to the present, which is used compute the cumulative SFD.
        time_end : FloatLike or ArrayLike, optional
            The ending age in units of My relative to the present, which is used to compute the cumulative SFD. The default is 0 (present day).
        validate_inputs : bool, optional
            If True, the function will validate the inputs. The default is True.
        **kwargs: Any
            Any additional keywords that are passed to |production.function|.

        Returns
        -------
        float_like or numpy array
            The diameter for the given number density and age.
        """
        if "age" in kwargs:
            time_start = kwargs.pop("age")
        if validate_inputs:
            time_start, time_end = self._validate_age(time_start, time_end)
        model = self._rust_model
        if model is not None:
            return _elementwise(
                lambda n: model.d_from_n_age(n, float(time_start), float(time_end or 0.0)), cumulative_number_density
            )

        def _root_func(d, n, time_start, time_end):
            kwargs.pop("validate_inputs", None)
            retval = (
                self.function(
                    diameter=d,
                    time_start=time_start,
                    time_end=time_end,
                    validate_inputs=False,
                    **kwargs,
                )
                - n
            )
            return retval

        xtol = 1e-8
        x0 = 1.0  # Initial guess for the diameter
        xlo = 1e-6
        xhi = 1e6
        retval = []
        narr = np.array(cumulative_number_density)
        converged = []
        flag = []
        for _, n in np.ndenumerate(narr):
            nval = float(n.item())
            sol = root_scalar(
                lambda d, n=nval, time_start=time_start, time_end=time_end: _root_func(d, n, time_start, time_end),
                x0=x0,
                xtol=xtol,
                method="brentq",
                bracket=[xlo, xhi],
            )
            retval.append(sol.root)
            converged.append(sol.converged)
            flag.append(sol.flag)
        retval = np.array(retval)
        converged = np.array(converged)
        flag = np.array(flag)
        if np.all(converged):
            return retval.item() if np.isscalar(cumulative_number_density) else retval
        else:
            raise ValueError(
                f"The root finding algorithm did not converge for all values of cumulative_number and age. Flag {flag}"
            )

    def _N1_from_ND(self, diameter: float, number: float, sigma: float = 0.0) -> tuple[float, float]:
        """
        Convert a number of craters per m² larger than a diameter (m), and its uncertainty, to the number larger than 1 km.

        The number larger than 1 km is the one on a surface of the same age. For a separable production function, this is
        the number scaled by the ratio of the size distribution at the two diameters. A number beyond the one formed over
        the valid time range is scaled by the ratio at the end of that range. The uncertainty is converted as the difference
        between the converted ``number + sigma`` and ``number``.
        """
        t_max = self.valid_time[1]
        n_max = float(self.function(diameter=diameter, time_start=t_max, validate_inputs=False)) if t_max is not None else np.inf

        def to_n1(n: float) -> float:
            if n <= 0.0:
                return 0.0
            if n >= n_max:
                return n * float(self.function(diameter=_DSTD, time_start=t_max, validate_inputs=False)) / n_max
            age = float(self.age_from_D_N(diameter=diameter, cumulative_number_density=n, validate_inputs=False))
            return float(self.function(diameter=_DSTD, time_start=age, validate_inputs=False))

        n1 = to_n1(number)
        return n1, (to_n1(number + sigma) - n1 if sigma > 0.0 else 0.0)

    def _validate_csfd(
        self,
        diameter: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
        cumulative_number_density: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
    ) -> tuple[FloatLike | ArrayLike, FloatLike | ArrayLike]:
        """
        Validates the diameter and cumulative_number arguments.

        Both arguments can be either scalar or array-like, but they must be both scalars or both arrays of the same length.  Values must be non-negative.

        Parameters
        ----------
        diameter : float-like or array-like, optional
            Diameter of the impacts
        cumulative_number_density: float-like or array-like, optional
            Cumulative number of impacts larger than `diameter`

        Raises
        ------
        ValueError
            If any of the conditions on the CSFD are not met.
        """
        if diameter is None and cumulative_number_density is None:
            raise ValueError("Either the 'diameter' or 'cumulative_number_density' must be provided")

        # Convert inputs to numpy arrays for uniform processing
        if diameter is not None:
            diameter_array = np.atleast_1d(diameter)
        else:
            diameter_array = None
        if cumulative_number_density is not None:
            cumulative_number_density_array = np.atleast_1d(cumulative_number_density)
        else:
            cumulative_number_density_array = None

        # Check if both are provided, they should be of the same length
        if diameter_array is not None and cumulative_number_density_array is not None:
            # Check for length consistency
            if len(diameter_array) != len(cumulative_number_density_array):
                raise ValueError("The 'diameter' and 'cumulative_number_density' must have the same length when both are provided")

        # Validate non-negative values
        if diameter_array is not None and np.any(diameter_array < 0):
            raise ValueError("All values in 'diameter' must be non-negative")
        if cumulative_number_density_array is not None and np.any(cumulative_number_density_array < 0):
            raise ValueError("All values in 'cumulative_number_density' must be non-negative")

        if diameter is not None and not np.isscalar(diameter):
            diameter = diameter_array
        if cumulative_number_density is not None and not np.isscalar(cumulative_number_density):
            cumulative_number_density = cumulative_number_density_array
        return diameter, cumulative_number_density

    def _validate_sample_args(self, **kwargs: dict) -> dict:
        """
        Validate all the input arguments to the sample method.

        This function will raise a ValueError if any of the arguments are invalid.  It will also convert age arguments to diameter_number and vice versa.

        Parameters
        ----------
        time_start : FloatLike, optional
            The starting time in units of My relative to the present, which is used to compute the cumulative SFD.
        age : FloatLike, optional
            The starting time in units of My relative to the present, which is used to compute the cumulative SFD (a substitute for time_start).
        time_end : FloatLike, optional
            The ending time in units of My relative to the present, which is used to compute the cumulative SFD.
            The default is 0 (present day).
        diameter_number : PairOfFloats, optional
            A pair of diameter and cumulative number values, in the form of a (D, N), which gives the total cumulative number of
            projectiles, N, larger than diameter, D. If provided, the function will convert this value to a corresponding age and use the
            production function for a given age.
        diameter_number_end : PairOfFloats, optional
            A pair of diameter and cumulative number values, in the form of a (D, N), which gives the total cumulative number of
            projectiles, N, larger than diameter, D. If provided, the function will convert this value to a corresponding time_end
            and use the production function for a given age. The default is (1000.0, 0) (present day).
        diameter_range : PairOfFloats
            The minimum and maximum crater diameter to sample from in meters. If not provided, the :py:attr:`~cratermaker.components.production.Production.diameter_range`
        N_D : PairOfFloats
            A pair of D, N values that represent the N(D) format for the cumulative number density at the start of the sample
        N_D_end : PairOfFloats
            A pair of D, N values that represent the N(D) format for the cumulative number density at the end of the sample.
        area : FloatLike, optional
            The area in m² over which the production function is evaluated to generate the expected number, which is the production
            function over the input age/cumulative number range at the minimum diameter.
        compute_time : bool, optional
            If True, the function will return the sampled ages in addition to the diameters. The default is True.

        Returns
        -------
        FloatLike
            The start time in units of My relative to the present.
        FloatLike
            The end time in units of My relative to the present.
        PairOfFloats
            A pair of diameter and cumulative number values, in the form of a (D, N) representing the cumulative number and diameter values for a surface at the age given by the start time
        PairOfFloats
            A pair of diameter and cumulative number values, in the form of a (D, N) representing the cumulative number and diameter values for a surface at the age given by the end time.
        PairOfFloats
            The minimum and maximum diameter values to sample from in meters.
        FloatLike
            The area in m² over which the production function is evaluated to generate the expected number, which is the production
            function over the input time/cumulative number range at the minimum diameter.

        Raises
        ------
        ValueError
            If any of the following conditions are met:
            - Neither the age nore the diameter_number argument is provided.
            - Both the age and diameter_number arguments are provided.
            - Both the time_end and diameter_number_end arguments are provided.
            - The time_start or age argument is provided but is not a scalar.
            - The time_end argument is provided but is not a scalar.
            - The diameter_number argument is not a pair of values, or any of them are less than 0
            - The diameter_number_end argument is not a pair of values, or any of them are less than 0
            - The diameter_range is not a pair of values.
            - The minimum diameter is less than or equal to 0.
            - The maximum diameter is less than or equal the minimum.
            - The area argument is not a scalar or is less than 0.
        """
        _REF_DIAM = 1000.0  # The diameter value used if age arguments are provided
        age = kwargs.pop("age", None)
        if age is not None:
            kwargs["time_start"] = age
        time_start = kwargs.get("time_start")
        time_end = kwargs.get("time_end")
        N_D = kwargs.pop("N_D", None)
        N_D_end = kwargs.pop("N_D_end", None)
        if N_D is not None:
            if time_start is not None:
                raise ValueError("Cannot provide both N_D and time_start")
            time_start = self.age_from_D_N(
                diameter=N_D[0] * self.D_conversion_factor, cumulative_number_density=N_D[1] * self.N_conversion_factor
            )

        if N_D_end is not None:
            if time_end is not None:
                raise ValueError("Cannot provide both N_D_end and time_end")
            time_end = self.age_from_D_N(
                diameter=N_D_end[0] * self.D_conversion_factor, cumulative_number_density=N_D_end[1] * self.N_conversion_factor
            )
        diameter_number = kwargs.get("diameter_number")
        diameter_number_end = kwargs.get("diameter_number_end")
        diameter_range = kwargs.pop("diameter_range", self.diameter_range)
        area = kwargs.get("area")
        compute_time = kwargs.get("compute_time", True)

        if time_start is None and diameter_number is None:
            raise ValueError("Either the 'time_start' or 'diameter_number' must be provided")
        elif time_start is not None and diameter_number is not None:
            raise ValueError("Only one of the 'time_start' or 'diameter_number' arguments can be provided")
        if time_end is not None and diameter_number_end is not None:
            raise ValueError("Only one of the 'time_end' or 'diameter_number_end' arguments can be provided")
        if time_start is not None and not np.isscalar(time_start):
            raise ValueError("The 'time_start' must be a scalar")
        if time_end is not None and not np.isscalar(time_end):
            raise ValueError("The 'time_end' must be a scalar")

        if len(diameter_range) != 2:
            raise ValueError("The 'diameter_range' must be a pair of values")
        if diameter_range[0] <= 0:
            raise ValueError(f"Diameter range invalid: {diameter_range}. The minimum diameter must be greater than 0")
        if diameter_range[1] < diameter_range[0]:
            raise ValueError(
                f"Diameter range invalid: {diameter_range}. The maximum diameter must be greater than or equal to the minimum diameter"
            )

        if area is None:
            area = 1.0
        else:
            if not np.isscalar(area):
                raise ValueError("The 'area' must be a scalar")
            if area < 0.0:
                raise ValueError("The 'area' must be greater than 0")

        if diameter_number is not None:
            if len(diameter_number) != 2:
                raise ValueError("The 'diameter_number' must be a pair of values in the form (D, N)")
            diameter_number = self._validate_csfd(*diameter_number)
            diameter_number_density = (diameter_number[0], diameter_number[1] / area)
            time_start = self.age_from_D_N(*diameter_number_density)
        else:
            diameter_number_density = (
                _REF_DIAM,
                self.function(diameter=_REF_DIAM, time_start=time_start),
            )
            diameter_number = (
                diameter_number_density[0],
                diameter_number_density[1] * area,
            )

        if time_end is None and diameter_number_end is None:
            diameter_number_end = (_REF_DIAM, 0.0)
            diameter_number_density_end = diameter_number_end
            time_end = 0.0

        if diameter_number_end is not None:
            if len(diameter_number_end) != 2:
                raise ValueError("The 'diameter_number_end' must be a pair of values in the form (D,N)")
            diameter_number_end = self._validate_csfd(*diameter_number_end)
            diameter_number_density_end = (
                diameter_number_end[0],
                diameter_number_end[1] / area,
            )
            # Check to be sure that the diameter in the diameter_number_end is the same as diameter_number.
            # If not, we need to adjust the end diameter value it so that they match
            if diameter_number is not None:
                if diameter_number_density_end[0] != diameter_number_density[0]:
                    diameter_number_density_end = (
                        diameter_number_density[0],
                        self.function(diameter=diameter_number_density[0], time_start=time_end),
                    )
                    diameter_number_end = (
                        diameter_number[0],
                        diameter_number_density_end[1] * area,
                    )

        if time_end is None:
            diameter_number_end = self._validate_csfd(*diameter_number_end)
            diameter_number_density_end = (
                diameter_number_end[0],
                diameter_number_end[1] / area,
            )
            time_end = self.age_from_D_N(*diameter_number_density_end)

        time_start, time_end = self._validate_age(time_start, time_end)

        if diameter_number_end is None:
            diameter_number_end = (
                diameter_number[0],
                self.function(diameter=diameter_number[0], time_start=time_end) * area,
            )

        if not isinstance(compute_time, bool):
            raise TypeError("The 'compute_time' argument must be a boolean")

        kwargs["time_start"] = time_start
        kwargs["time_end"] = time_end
        kwargs["diameter_number"] = diameter_number
        kwargs["diameter_number_end"] = diameter_number_end
        kwargs["diameter_range"] = diameter_range
        kwargs["area"] = area
        kwargs["compute_time"] = compute_time

        return kwargs

    def _validate_age(
        self,
        time_start: FloatLike | Sequence[FloatLike] | ArrayLike = 1.0,
        time_end: FloatLike | Sequence[FloatLike] | ArrayLike | None = None,
    ) -> FloatLike | ArrayLike:
        """
        Processes the time_start argument and time_end arguments. Checks that they are valid and returns a tuple of age and time_end.

        Parameters
        ----------
        time_start : FloatLike or ArrayLike, default=1.0
            Age in the past in units of My relative to the present, which is used compute the cumulative SFD.
        time_end : FloatLike or ArrayLike, optional
            The reference used when computing age in My. If none is passed, it will be set either 0 or an array of zeros, depending on
            the size of time_start.

        Returns
        -------
        tuple of float
            The start and end ages in units of My.

        Raises
        ------
        ValueError
            If the the start age is greater than the end age or the age variable is not a scalar or a sequence of 2 values.
        """
        if np.isscalar(time_start):
            if not isinstance(time_start, FloatLike):
                raise TypeError("time_start must be a numeric value (float or int)")
            if time_end is None:
                time_end = 0.0
            elif not np.isscalar(time_end) or not isinstance(time_end, FloatLike):
                raise TypeError("time_end must be a numeric value (float or int)")
            if time_start < time_end:
                raise ValueError("time_start must be greater than the time_end")
            if self.valid_time[0] is not None and time_start < self.valid_time[0]:
                raise ValueError(
                    f"time_start must be greater than the minimum valid time {self.valid_time[0]} (it is units of My before present)"
                )
            if self.valid_time[1] is not None and time_start > self.valid_time[1]:
                raise ValueError(
                    f"time_start must be less than the maximum valid time {self.valid_time[1]} (it is in units of My before present)"
                )
        else:
            if isinstance(time_start, (list, tuple)):
                time_start = np.array(time_start, dtype=np.float64)
            elif not isinstance(time_start, np.ndarray):
                raise TypeError("time_start must be a numeric value (float or int) or an array")

            if time_end is None:
                time_end = np.zeros_like(time_start, dtype=np.float64)
            elif np.isscalar(time_end):
                time_end = np.full_like(time_start, time_end, dtype=np.float64)
            elif isinstance(time_end, (list, tuple)):
                time_end = np.array(time_end, dtype=np.float64)
            elif not isinstance(time_end, np.ndarray):
                raise TypeError("time_end must be a numeric value (float or int) or an array")

            if time_start.size != time_end.size:
                raise ValueError("The 'time_start' and 'time_end' arguments must be the same size if both are provided")

            if np.any(time_start < time_end):
                raise ValueError("time_start must be greater than the time_end")

            if self.valid_time[0] is not None:
                if np.any(time_start < self.valid_time[0]) or np.any(time_end < self.valid_time[0]):
                    raise ValueError(
                        f"time_start must be greater than the minimum valid age {self.valid_time[0]} (it is in units of My before present)"
                    )
            if self.valid_time[1] is not None:
                if np.any(time_start > self.valid_time[1]) or np.any(time_end > self.valid_time[1]):
                    raise ValueError(
                        f"time_start must be less than the maximum valid age {self.valid_time[1]} (it is in units of My before present)"
                    )

        return time_start, time_end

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

        It will extract any craters from |production.quasimc_craters| that have time values that overlap those of the arguments. Craters outside protected zones replace similar-sized random Monte Carlo craters one-for-one, while quasi-Monte Carlo craters inside an active protected zone (where random Monte Carlo craters of that size were already excluded) are appended directly.

        Parameters
        ----------
        craters : list[Crater]
            The list of Crater objects to merge with the quasi-Monte Carlo craters.
        time_start : float, optional
            The starting time in units of My relative to the present in which to extract the quasi-Monte Carlo craters.
        time_end : float, optional
            The ending time in units of My relative to the present in which to extract the quasi-Monte Carlo craters.
        N_D : PairOfFloats, optional
            A pair of D, N values that represent the N(D) format for the cumulative number density at the start of the sample, which is used to extract the quasi-Monte Carlo craters. The units given by |production.N_D_units| and can be adjusted by setting |production.D_conversion_factor| and |production.N_conversion_factor|.
        N_D_end : PairOfFloats, optional
            A pair of D, N values that represent the N(D) format for the cumulative number density at the end of the sample, which is used to extract the quasi-Monte Carlo craters. The units given by |production.N_D_units| and can be adjusted by setting |production.D_conversion_factor| and |production.N_conversion_factor|.
        protected_zones : Sequence[dict[str, Any]], optional
            Active protected-zone specifications from :py:meth:`~cratermaker.core.simulation.Simulation.add_protected_zone`.
        surface : Surface, optional
            Surface object used to determine spherical radius when evaluating `protected_zones`.
        **kwargs: Any
            |kwargs|

        Returns
        -------
        list[Crater]
            The merged list of Crater objects, sorted in order of decreasing age.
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
        rnglist = []
        if len(craters) > 0:
            rnglist = [c for c in craters if c.time is not None and c.time <= time_start and c.time > time_end]
            untimed_craters = [c for c in craters if c.time is None]
            time_vals = self.compute_time(
                diameters=np.array([c.diameter for c in untimed_craters]),
                time_start=time_start,
                time_end=time_end,
            )
            for c, t in zip(untimed_craters, time_vals, strict=True):
                rnglist.append(self.Crater.maker(crater=c, time=t, **vars(self.common_args)))

            rnglist.sort(key=lambda c: c.diameter, reverse=False)

        if self.quasimc_craters is not None:
            qmclist = [c for c in self.quasimc_craters if c.time <= time_start and c.time > time_end]
            qmclist.sort(key=lambda c: c.diameter, reverse=False)
        else:
            return rnglist

        if protected_zones and len(qmclist) > 0:
            body_radius = (
                float(surface.radius)
                if surface is not None and hasattr(surface, "radius") and surface.radius is not None
                else float(self.target.radius)
            )
            in_zone = _protected_zone_mask(
                diameters=[c.diameter for c in qmclist],
                locations=[c.location for c in qmclist],
                times=[c.time for c in qmclist],
                protected_zones=protected_zones,
                body_radius=body_radius,
            )
            direct_qmc = [c for c, flag in zip(qmclist, in_zone, strict=True) if flag]
            swap_qmc = [c for c, flag in zip(qmclist, in_zone, strict=True) if not flag]
        else:
            direct_qmc = []
            swap_qmc = qmclist

        merged = []
        qidx = 0
        nqmc = len(swap_qmc)
        for c in rnglist:
            if qidx < nqmc:
                qmc = swap_qmc[qidx]
                if c.diameter < qmc.diameter:
                    merged.append(c)
                else:
                    merged.append(qmc)
                    qidx += 1
            else:
                merged.append(c)
        if qidx < nqmc:
            merged += swap_qmc[qidx:]
        if direct_qmc:
            merged += direct_qmc
        merged.sort(key=lambda c: c.time, reverse=True)
        return merged

    def _process_quasimc_craters(self, craters: list[Crater], **kwargs: Any) -> list[Crater]:
        """
        Process a list of quasi-Monte Carlo craters to set their emplacement time using computing production_ND, production_time, and/or production_sequence if present, and will drop craters that have no production metadata.

        `production_sequence` defines a strict partial order across epoch windows:
        craters with equal `production_sequence` have no mutual ordering constraint, while
        `sequence(a) < sequence(b)` enforces `time(a) >= time(b)`. Sequence groups containing
        only unanchored craters (neither `production_ND` nor `production_time`) span the full
        N(1) epoch window between their bounding anchored sequence groups (or down to 0 My
        when placed after the last anchored group).

        Parameters
        ----------
        craters : list[Crater]
            The list of Crater objects to process.

        Returns
        -------
        list[Crater]
            The list of processed Crater objects with their emplacement time set, and any craters without production metadata dropped.
        """
        max_valid_n1 = (
            float(self.function(diameter=_DSTD, time_start=self.valid_time[1], validate_inputs=False)) * (1.0 - 1e-12)
            if self.valid_time[1] is not None
            else np.inf
        )

        def _has_anchor(crater: Crater) -> bool:
            has_nd = crater.production_ND is not None and crater.production_ND != [None, None, None]
            has_t = crater.production_time is not None and crater.production_time != [None, None]
            return has_nd or has_t

        def _draw_anchored_or_companion_time(
            crater: Crater,
            sequence_extents: dict[int, tuple[float, float]] | None = None,
            companion_stats: dict[int, tuple[float, float]] | None = None,
        ) -> float | None:
            """Draw one time sample for an untagged crater, an anchored crater, or an unanchored companion sharing an anchored sequence."""
            if sequence_extents is not None and crater.production_sequence is not None:
                s = int(crater.production_sequence)
                seq_nlo, seq_nhi = sequence_extents[s]
                seq_nlo = float(np.clip(seq_nlo, 0.0, max_valid_n1))
                seq_nhi = float(np.clip(max(seq_nhi, seq_nlo), 0.0, max_valid_n1))
                seq_nmean = 0.5 * (seq_nlo + seq_nhi)
                seq_nsig = 0.5 * (seq_nhi - seq_nlo)
                if seq_nmean <= 0.0 or seq_nsig / seq_nmean < 1e-12:
                    seq_nsig = 0.0
                seq_tlo = float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=seq_nlo)) if seq_nlo > 0.0 else 0.0
                seq_thi = float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=seq_nhi)) if seq_nhi > 0.0 else 0.0
                seq_tmean = 0.5 * (seq_tlo + seq_thi)
                seq_tsig = 0.5 * (seq_thi - seq_tlo)
                if seq_tmean <= 0.0 or seq_tsig / seq_tmean < 1e-12:
                    seq_tsig = 0.0
                has_sequence = True
            else:
                s = None
                has_sequence = False

            if not _has_anchor(crater):
                if not has_sequence:
                    raise ValueError(
                        "Craters without production_time or production_ND need a production_sequence and sequence_extents"
                    )
                if companion_stats is not None and s in companion_stats:
                    c_mean, c_sig = companion_stats[s]
                else:
                    c_mean, c_sig = seq_nmean, seq_nsig
                if c_sig > 0.0 and seq_nsig > 0.0:
                    nval = bounded_norm(loc=c_mean, scale=c_sig, lower_bound=seq_nlo, upper_bound=seq_nhi, rng=self.rng)
                else:
                    nval = max(min(c_mean, seq_nhi), seq_nlo)
                nval = float(np.clip(np.asarray(nval).item(), 0.0, max_valid_n1))
                return float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=nval)) if nval > 0.0 else 0.0
            elif crater.production_ND is not None and crater.production_ND != [None, None, None]:
                # N(D) values take precedence over time values
                prod_diam, nmean, nsig = crater.production_ND
                nsig = 0.0 if nsig is None else float(nsig)
                prod_diam = float(prod_diam) * 1e3
                nmean = float(nmean) / self.N_conversion_factor
                nsig /= self.N_conversion_factor
                # Convert from N(prod_diam) to N(1) for alignment
                nmean, nsig = self._N1_from_ND(prod_diam, nmean, nsig)
                if has_sequence:
                    if nsig > 0.0 and seq_nsig > 0.0:
                        nval = bounded_norm(loc=nmean, scale=nsig, lower_bound=seq_nlo, upper_bound=seq_nhi, rng=self.rng)
                    else:
                        nval = max(min(nmean, seq_nhi), seq_nlo)
                else:
                    nval = self.rng.normal(loc=nmean, scale=nsig) if nsig > 0.0 else nmean
                nval = float(np.clip(np.asarray(nval).item(), 0.0, max_valid_n1))
                return float(self.age_from_D_N(diameter=_DSTD, cumulative_number_density=nval)) if nval > 0.0 else 0.0
            elif crater.production_time is not None and crater.production_time != [None, None]:
                tmean, tsig = crater.production_time
                tmean = float(tmean)
                tsig = 0.0 if tsig is None else float(tsig)
                if has_sequence:
                    if tsig > 0.0 and seq_tsig > 0.0:
                        t = bounded_norm(loc=tmean, scale=tsig, lower_bound=seq_tlo, upper_bound=seq_thi, rng=self.rng)
                    else:
                        t = max(min(tmean, seq_thi), seq_tlo)
                else:
                    t = self.rng.normal(loc=tmean, scale=tsig) if tsig > 0.0 else tmean
                if isinstance(t, np.ndarray):
                    t = t.item()
                t = max(float(t), 0.0)
                return t
            else:
                return None

        def _sequence_is_consistent(
            times_by_idx: dict[int, float | None],
            groups_to_check: dict[int, list[int]],
        ) -> bool:
            """For increasing sequence number, times must be non-increasing: seq(a) < seq(b) ==> time(a) >= time(b)."""
            ordered_sequence = sorted(groups_to_check.keys())
            for s in ordered_sequence:
                if any(times_by_idx.get(i) is None for i in groups_to_check[s]):
                    return False
            for s_lo, s_hi in zip(ordered_sequence[:-1], ordered_sequence[1:], strict=True):
                lo_min = min(times_by_idx[i] for i in groups_to_check[s_lo])
                hi_max = max(times_by_idx[i] for i in groups_to_check[s_hi])
                if not (lo_min >= hi_max):
                    return False
            return True

        def _get_anchored_extents(
            valid_craters: list[Crater],
            sequence_groups: dict[int, list[int]],
        ) -> tuple[dict[int, tuple[float, float]], dict[int, tuple[float, float]], list[int]]:
            """
            Compute non-overlapping N(1) walls across sequence groups that contain at least one anchored crater, without allowing unanchored epoch groups to distort anchored boundary ages.
            """
            if len(sequence_groups) == 0:
                return {}, {}, []

            sequence_numbers = list(sequence_groups.keys())
            lowest_sequence_number = sequence_numbers[0]

            orig_nmean: dict[int, float] = {}
            orig_nsig: dict[int, float] = {}
            anchored_seqs: list[int] = []

            for s, idxs in sequence_groups.items():
                n_list: list[float] = []
                sig_list: list[float] = []
                for i in idxs:
                    crater = valid_craters[i]
                    if crater.production_ND is not None and crater.production_ND != [None, None, None]:
                        prod_diam, nmean, nstdev = crater.production_ND
                        nstdev = 0.0 if nstdev is None else float(nstdev)
                        prod_diam = float(prod_diam) * 1e3
                        nmean = float(nmean) / self.N_conversion_factor
                        nstdev /= self.N_conversion_factor
                        n1, n1_sig = self._N1_from_ND(prod_diam, nmean, nstdev)
                        n_list.append(n1)
                        sig_list.append(n1_sig)
                    elif crater.production_time is not None and crater.production_time != [None, None]:
                        tmean, tstdev = crater.production_time
                        tmean = float(tmean)
                        tstdev = 0.0 if tstdev is None else float(tstdev)
                        tlo = max(tmean - tstdev, 0.0)
                        thi = min(tmean + tstdev, self.valid_time[1]) if self.valid_time[1] is not None else tmean + tstdev
                        nlo = float(self.function(diameter=_DSTD, time_start=tlo, validate_inputs=False))
                        nhi = float(self.function(diameter=_DSTD, time_start=thi, validate_inputs=False))
                        n_list.append(0.5 * (nhi + nlo))
                        sig_list.append(0.5 * abs(nhi - nlo))
                if len(n_list) > 0:
                    anchored_seqs.append(s)
                    mean_err = float(np.sqrt(np.sum(np.square(sig_list))) / len(n_list))
                    group_spread = float(np.std(n_list)) if len(n_list) > 1 else 0.0
                    orig_nmean[s] = float(np.mean(n_list))
                    orig_nsig[s] = float(np.hypot(mean_err, group_spread))
                elif s == lowest_sequence_number:
                    raise ValueError(
                        "At least one crater with the lowest production_sequence number must have either a production_time or production_ND value"
                    )

            # Pool-adjacent-violators (isotonic non-increasing) across anchored groups only
            blocks: list[list[int]] = []
            block_means: list[float] = []
            block_weights: list[float] = []
            for k_idx, s in enumerate(anchored_seqs):
                sig_eff = max(orig_nsig[s], max(orig_nmean[s] * 1e-6, 1e-18))
                w = 1.0 / (sig_eff * sig_eff)
                blocks.append([k_idx])
                block_means.append(orig_nmean[s])
                block_weights.append(w)
                while len(blocks) >= 2 and block_means[-2] < block_means[-1]:
                    w_tot = block_weights[-2] + block_weights[-1]
                    m_pool = (block_weights[-2] * block_means[-2] + block_weights[-1] * block_means[-1]) / w_tot
                    blocks[-2].extend(blocks[-1])
                    blocks.pop()
                    block_means[-2] = m_pool
                    block_means.pop()
                    block_weights[-2] = w_tot
                    block_weights.pop()

            m_vals = np.empty(len(anchored_seqs), dtype=np.float64)
            prev_floor = max_valid_n1
            for b_idx, (blk, m_pool) in enumerate(zip(blocks, block_means, strict=True)):
                if len(blk) == 1:
                    val = min(max(m_pool, 0.0), prev_floor)
                    m_vals[blk[0]] = val
                    prev_floor = val
                else:
                    sig_pool = float(np.mean([orig_nsig[anchored_seqs[j]] for j in blk]))
                    hi_pool = min(m_pool + sig_pool, prev_floor)
                    next_ceil = block_means[b_idx + 1] if b_idx + 1 < len(block_means) else 0.0
                    lo_pool = max(m_pool - sig_pool, next_ceil, 0.0)
                    if hi_pool < lo_pool:
                        hi_pool = lo_pool = min(max(m_pool, 0.0), prev_floor)
                    edges = np.linspace(hi_pool, lo_pool, len(blk) + 1)
                    for sub_j, k_idx in enumerate(blk):
                        m_vals[k_idx] = 0.5 * (edges[sub_j] + edges[sub_j + 1])
                    prev_floor = float(m_vals[blk[-1]])

            # Place non-overlapping dividing walls between adjacent anchored sequence groups
            n_anch = len(anchored_seqs)
            walls = np.zeros(n_anch + 1, dtype=np.float64)
            sig_first = orig_nsig[anchored_seqs[0]]
            walls[0] = min(m_vals[0] + 3.0 * sig_first, max_valid_n1) if sig_first > 0.0 else min(m_vals[0], max_valid_n1)
            walls[n_anch] = 0.0
            for k in range(1, n_anch):
                s_prev = anchored_seqs[k - 1]
                s_curr = anchored_seqs[k]
                sig_prev = orig_nsig[s_prev]
                sig_curr = orig_nsig[s_curr]
                lo_prev = max(m_vals[k - 1] - sig_prev, 0.0)
                hi_curr = m_vals[k] + sig_curr
                if lo_prev >= hi_curr:
                    walls[k] = 0.5 * (lo_prev + hi_curr)
                elif sig_prev + sig_curr > 0.0:
                    walls[k] = (sig_curr * m_vals[k - 1] + sig_prev * m_vals[k]) / (sig_prev + sig_curr)
                else:
                    walls[k] = 0.5 * (m_vals[k - 1] + m_vals[k])
                walls[k] = float(np.clip(walls[k], m_vals[k], min(m_vals[k - 1], walls[k - 1])))

            anchored_extents: dict[int, tuple[float, float]] = {}
            companion_stats: dict[int, tuple[float, float]] = {}
            for k, s in enumerate(anchored_seqs):
                nlo = float(max(walls[k + 1], 0.0))
                nhi = float(max(walls[k], nlo))
                anchored_extents[s] = (nlo, nhi)
                companion_stats[s] = (float(np.clip(m_vals[k], nlo, nhi)), orig_nsig[s])

            return anchored_extents, companion_stats, anchored_seqs

        # Keep only craters that can produce a time
        valid_craters: list[Crater] = []
        for c in craters:
            if _has_anchor(c) or (c.production_sequence is not None):
                valid_craters.append(c)
            else:
                print(
                    f"Skipping crater {c.name if c.name is not None else format_large_units(c.diameter, quantity='length')} because it has no production metadata"
                )

        # Partition craters between those tagged with a sequence number vs untagged
        tagged_idx: list[int] = []
        untagged_idx: list[int] = []
        sequence_groups: dict[int, list[int]] = {}

        for i, c in enumerate(valid_craters):
            sequence = c.production_sequence
            if sequence is None:
                untagged_idx.append(i)
            else:
                sequence = int(sequence)
                tagged_idx.append(i)
                sequence_groups.setdefault(sequence, []).append(i)

        sequence_groups = dict(sorted(sequence_groups.items()))
        anchored_extents, companion_stats, anchored_seqs = _get_anchored_extents(valid_craters, sequence_groups)

        # Draw untagged once (unconstrained)
        times_by_idx: dict[int, float | None] = {}
        for i in untagged_idx:
            times_by_idx[i] = _draw_anchored_or_companion_time(valid_craters[i])
        for i in tagged_idx:
            times_by_idx[i] = None

        # Stage 1: Draw all sequence groups that contain anchored craters (plus any companions sharing those sequence numbers)
        if tagged_idx:
            anchored_groups = {s: sequence_groups[s] for s in anchored_seqs}
            max_attempts = 200
            for _attempt in range(max_attempts):
                for s in anchored_seqs:
                    for i in sequence_groups[s]:
                        times_by_idx[i] = _draw_anchored_or_companion_time(valid_craters[i], anchored_extents, companion_stats)
                if _sequence_is_consistent(times_by_idx, anchored_groups):
                    break
            else:
                raise RuntimeError("Could not satisfy production_sequence ordering constraints ")

            # Stage 2: Draw purely unanchored sequence groups across the full realized N(1) epoch windows between anchors
            anchored_set = set(anchored_seqs)
            all_seqs = list(sequence_groups.keys())
            pos = 0
            while pos < len(all_seqs):
                if all_seqs[pos] in anchored_set:
                    pos += 1
                    continue
                gap_start = pos
                while pos < len(all_seqs) and all_seqs[pos] not in anchored_set:
                    pos += 1
                gap_seqs = all_seqs[gap_start:pos]

                s_left = all_seqs[gap_start - 1]
                t_hi = min(times_by_idx[i] for i in sequence_groups[s_left])
                n_hi = float(np.clip(self.function(diameter=_DSTD, time_start=t_hi, validate_inputs=False), 0.0, max_valid_n1))

                if pos < len(all_seqs):
                    s_right = all_seqs[pos]
                    t_lo = max(times_by_idx[i] for i in sequence_groups[s_right])
                    n_lo = (
                        float(np.clip(self.function(diameter=_DSTD, time_start=t_lo, validate_inputs=False), 0.0, n_hi))
                        if t_lo > 0.0
                        else 0.0
                    )
                    # Partition [n_lo, n_hi] monotonically across multiple unanchored sequences in the same gap
                    wall_keys = [float(s_left)]
                    for g_a, g_b in zip(gap_seqs[:-1], gap_seqs[1:], strict=True):
                        wall_keys.append(0.5 * (g_a + g_b))
                    wall_keys.append(float(s_right))
                    sub_walls = np.interp(wall_keys, [float(s_left), float(s_right)], [n_hi, n_lo])
                else:
                    n_lo = 0.0
                    sub_walls = np.linspace(n_hi, n_lo, len(gap_seqs) + 1)

                for g_idx, s_gap in enumerate(gap_seqs):
                    sub_nhi = float(max(sub_walls[g_idx], sub_walls[g_idx + 1]))
                    sub_nlo = float(max(min(sub_walls[g_idx], sub_walls[g_idx + 1]), 0.0))
                    idxs = sequence_groups[s_gap]
                    if sub_nhi > sub_nlo:
                        n_draws = self.rng.uniform(sub_nlo, sub_nhi, size=len(idxs))
                    else:
                        n_draws = np.full(len(idxs), sub_nlo, dtype=np.float64)
                    pos_mask = n_draws > 0.0
                    t_draws = np.zeros(len(idxs), dtype=np.float64)
                    if np.any(pos_mask):
                        pos_n = np.clip(n_draws[pos_mask], 0.0, max_valid_n1)
                        ages = self.age_from_D_N(
                            diameter=np.full(pos_n.shape, _DSTD, dtype=np.float64),
                            cumulative_number_density=pos_n,
                        )
                        t_draws[pos_mask] = np.clip(np.atleast_1d(ages), t_lo if pos < len(all_seqs) else 0.0, t_hi)
                    for i_crater, t_val in zip(idxs, t_draws, strict=True):
                        times_by_idx[i_crater] = float(t_val)

            if not _sequence_is_consistent(times_by_idx, sequence_groups):
                raise RuntimeError("Could not satisfy production_sequence ordering constraints ")

        # Build output crater list
        processed: list[self.Crater] = []
        smallest_diameter = self.diameter_range[1]
        for i, c in enumerate(valid_craters):
            t = times_by_idx.get(i)
            if t is None:
                continue
            processed.append(self.Crater.maker(crater=c, time=t, **vars(self.common_args)))
            if self.generator_type == "crater":
                smallest_diameter = min(smallest_diameter, c.diameter)
            else:
                smallest_diameter = min(smallest_diameter, c.projectile_diameter)

        self.diameter_range = (self.diameter_range[0], smallest_diameter)

        processed.sort(key=lambda c: c.time, reverse=True)
        return processed

    @parameter
    def generator_type(self):
        """
        The type of generator to use.

        This can be either "crater" or "projectile".  This determines the nature of the production function, differentiating between 'crater' and 'projectile' types, which affect the calculations and interpretations of the production function.
        """
        return self._generator_type

    @generator_type.setter
    def generator_type(self, value):
        if not value:
            self._generator_type = self._valid_generator_types[0]
            return
        if not isinstance(value, str):
            raise TypeError("generator_type must be a string")
        if value.lower() not in self._valid_generator_types:
            raise ValueError(f"Invalid generator_type {value}. Must be one of {self._valid_generator_types}")
        self._generator_type = value.lower()
        return

    @property
    def valid_time(self) -> tuple[float, float]:
        """
        The range of ages over which the production function is valid. The range is given in My.

        Returns
        -------
        tuple
            The lower and upper bounds of the valid time range in My, or None if not applicable.
        """
        model = self._model
        return model.valid_time if model is not None else (None, None)

    @property
    def _model(self) -> production_bindings.ProductionModel | None:
        """The Rust model that computes this production function, or None for a production function defined in Python."""
        return None

    @property
    def _rust_model(self) -> production_bindings.ProductionModel | None:
        """The Rust model when it computes the whole production function (sampling and inversions included), else None."""
        return None

    @parameter
    def quasimc_file(self) -> Path:
        """
        File containing the quasi-Monte Carlo craters.

        When assigned, the file will be read and processed to set the |production.quasimc_craters| list. The file must be in a format that can be read by the |Crater.from_file| method, and the craters must have production metadata (production_time, production_ND, and/or production_sequence) to be included in the quasimc_craters list. When accessed, it will return the Path to the file containing the quasi-Monte Carlo craters.
        """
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
        """
        List of craters to be emplaced using quasi-Monte Carlo.

        When assigned a list of Crater objects with production metadata (production_time, production_ND, and/or production_sequence), they will be processed to set their |crater.time| value. Any craters without production metadata will be dropped. When accessed, if any of the craters have a None value for time, they will be reprocessed to set their time value. This allows for the quasimc_craters to be dynamically updated.
        """
        if len(self._quasimc_craters) > 0:
            reprocess = False
            for crater in self._quasimc_craters:
                if crater.time is None:
                    reprocess = True
                    break
            if reprocess:
                self._quasimc_craters = self._process_quasimc_craters(self._quasimc_craters)
        return self._quasimc_craters

    @quasimc_craters.setter
    def quasimc_craters(self, value: list[Crater] | None):
        if value is None or value == []:
            self._quasimc_craters = []
        elif not isinstance(value, list) or not all(isinstance(c, Crater) for c in value):
            raise TypeError("quasimc_craters must be a list of Crater objects")
        else:
            self._quasimc_craters = self._process_quasimc_craters(value)

    @property
    def diameter_range(self) -> tuple[float, float]:
        """
        The lower and upper range of diameters that will be returned from :py:meth:`~cratermaker.components.production.Production.sample`.
        """
        return self._diameter_range

    @diameter_range.setter
    def diameter_range(self, value: PairOfFloats | None):
        # Reset to default
        if value is None:
            self._diameter_range = (0, np.inf)
        elif not isinstance(value, (list, tuple, ArrayLike)) or len(value) != 2:
            raise TypeError("diameter_range must be a list, tuple, or array of length 2")
        else:
            self._diameter_range = (float(value[0]), float(value[1]))
        return

    @parameter
    def D_conversion_factor(self) -> float:
        """
        The conversion factor used to convert D in N(D) format into crater diameter in meters. The default value is 1e3, which corresponds to input diameter values in kilometers.

        Only two options are allowed, 1 for units of m or 1000 for units of m. If None is provided, it will default to 1000 (km).
        """
        if self._D_conversion_factor is None:
            self._D_conversion_factor = 1000.0
        return self._D_conversion_factor

    @D_conversion_factor.setter
    def D_conversion_factor(self, value: Literal[1.0, 1000.0] | None):
        if value is None:
            value = 1000.0
        if value in [1.0, 1000.0]:
            self._D_conversion_factor = value
        else:
            raise ValueError("D_conversion factor can only be 1 or 1000 (m or km)")

    @property
    def D_unit(self) -> str:
        if self.D_conversion_factor == 1.0:
            return "m"
        elif self.D_conversion_factor == 1000.0:
            return "km"
        else:
            return "UNKNOWN UNITS"

    @parameter
    def N_conversion_factor(self) -> float:
        """
        The conversion factor used to convert N in N(D) format into number of craters per m².

        Only three options are allowed, 1.0 for units of '# per m²', 1e6 for units of '# per km²', or 1e12 for units of per 10⁶ km². The default value is 1e12."
        """
        if self._N_conversion_factor is None:
            self._N_conversion_factor = 1.0e12
        return self._N_conversion_factor

    @N_conversion_factor.setter
    def N_conversion_factor(self, value: Literal[1.0, 1e6, 1e12] | None):
        if value is None:
            value = 1e12
        if value in [1.0, 1.0e6, 1.0e12]:
            self._N_conversion_factor = value
        else:
            raise ValueError("N_conversion factor can only be 1.0, 1e6, or 1e12")

    @property
    def N_unit(self) -> float:
        """
        Units of N in the N(D) format convention.
        """
        if self._N_conversion_factor == 1.0:
            return "per m²"
        elif self._N_conversion_factor == 1.0e6:
            return "per km²"
        elif self._N_conversion_factor == 1.0e12:
            return "per 10⁶ km²"
        else:
            return "UNKNOWN UNIT"

    @property
    def N_D_units(self) -> float:
        """
        Units used in the N(D) format convention.
        """
        return f"N>D({self.D_unit}) {self.N_unit}"

    @property
    def Crater(self) -> type[Crater]:
        """
        The Crater class used for crater generation.

        This is set by the Simulation object when initializing a crater.
        """
        return self._Crater if self._Crater is not None else Crater

    @property
    def target(self) -> Target:
        """
        The Target class associated with this Production moddel.
        """
        return self._target

    def plot_isochrons(
        self,
        *,
        ages_my: ArrayLike | None = None,
        time_start: float | None = None,
        time_end: float | None = None,
        n_isochrons: int | None = None,
        step: float | None = None,
        spacing: Literal["log", "linear"] = "log",
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        diameter_range: tuple[float, float] | None = None,
        label_ages: bool | Literal["inline", "legend"] = True,
        label_position: float = 0.25,
        show_extrapolation: bool = False,
        equilibrium: bool | str | float = False,
        saturation: bool = False,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = False,
        ax: Any | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        return_plot: bool = False,
        **style_kwargs: Any,
    ):
        r"""
        Plot expected-value isochrons for this production function.

        Defaults to cumulative SFD axes (``y_axis="cumulative"``); pass ``y_axis="hartmann"``
        for Hartmann-style :math:`\sqrt{2}`-binned axes. See
        :py:func:`~cratermaker.utils.plotting_utils.plot_isochrons` for full parameter details.
        """
        from cratermaker.utils.plotting_utils import plot_isochrons as _plot_isochrons

        return _plot_isochrons(
            self,
            ages_my=ages_my,
            time_start=time_start,
            time_end=time_end,
            n_isochrons=n_isochrons,
            step=step,
            spacing=spacing,
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            diameter_range=diameter_range,
            label_ages=label_ages,
            label_position=label_position,
            show_extrapolation=show_extrapolation,
            equilibrium=equilibrium,
            saturation=saturation,
            xlim=xlim,
            ylim=ylim,
            title=title,
            filename=filename,
            show=show,
            save=save,
            ax=ax,
            close_when_done=close_when_done,
            figsize=figsize,
            dpi=dpi,
            return_plot=return_plot,
            **style_kwargs,
        )


class ModelProduction(Production):
    """
    A production function computed by a Rust model (``production_bindings.ProductionModel``).

    The built-in production functions derive from this class: each builds its model from its parameters in the
    :py:attr:`_model` property, and the size distribution, chronology, sampling and age and diameter inversions are all
    computed by the model.
    """

    @property
    @abstractmethod
    def _model(self) -> production_bindings.ProductionModel:
        """The Rust model built from this production function's parameters."""
        ...

    @property
    def _rust_model(self) -> production_bindings.ProductionModel | None:
        """
        The Rust model, unless a subclass overrides the size distribution or chronology in Python.

        A subclass of a built-in production function can replace :py:meth:`_csfd`, :py:meth:`_chronology` or
        :py:meth:`_function` (to change the chronology of the Neukum function, say); sampling and the age and diameter
        inversions then use the Python methods.
        """
        cls = type(self)
        if (
            cls._csfd is ModelProduction._csfd
            and cls._chronology is ModelProduction._chronology
            and cls._function is ModelProduction._function
        ):
            return self._model
        return None

    def _csfd(self, diameter: FloatLike | ArrayLike, **kwargs: Any) -> FloatLike | ArrayLike:
        return _elementwise(self._model.csfd, diameter)

    def _chronology(
        self, time_start: FloatLike | ArrayLike, time_end: FloatLike | ArrayLike, **kwargs: Any
    ) -> FloatLike | ArrayLike:
        return _elementwise(self._model.chronology, time_start, time_end)


import_components(__name__, __path__)
