import functools
import importlib.util
import sys
from collections.abc import Sequence
from pathlib import Path
from typing import Any
from warnings import warn

import numpy as np
import yaml

from cratermaker.bindings import surface_bindings
from cratermaker.constants import FloatLike


class Parameter(property):
    """
    A property descriptor that tracks user-defined properties.

    This class is a subclass of the built-in property class and is used to create properties in a class that can be set and retrieved. It also tracks whether the property has been set by the user, allowing for parameters to be exported to a YAML configuration file.
    """

    def __init__(self, fget, fset=None, fdel=None, doc=None):
        super().__init__(fget, fset, fdel, doc)
        self.name = fget.__name__

    def setter(self, fset):
        def wrapped(instance, value):
            if not hasattr(instance, "_user_defined"):
                instance._user_defined = set()
            instance._user_defined.add(self.name)
            fset(instance, value)

        return Parameter(self.fget, wrapped, self.fdel, self.__doc__)


def parameter(fget=None):
    """
    A decorator to mark a property as a user-settable parameter.

    Can be used with or without parentheses.
    """
    if fget is None:

        def decorator(fget):
            return Parameter(fget)

        return decorator
    else:
        return Parameter(fget)


def _set_properties(
    obj,
    catalogue: dict | None = None,
    key: str | None = None,
    config_file: str | Path | None = None,
    **kwargs: Any,
):
    """
    Set properties of a simulation object from various sources.

    This function sets the properties of a simulation object based on the provided arguments.
    Properties can be read from a YAML file, a pre-defined catalogue, or directly passed as keyword arguments.

    Parameters
    ----------
    obj : object
        The simulation object whose properties are to be set.
    catalogue : dict, optional
        A dictionary representing a catalogue of properties. It must be in the form of a nested dict. If provided, it will be used to set properties.
    key : str, optional
        The key to look up in the catalogue. It must be provided if the catalogue is provided.
    config_file : str or Path, optional
        The path to a YAML file containing properties. If provided, it will be used to set properties.
    **kwargs : Any
        |kwargs|

    Returns
    -------
    matched : dict
        A dictionary of properties that were successfully set on the object.
    unmatched : dict
        A dictionary of properties that were not set, either due to being None or not matching any known properties.

    Notes
    -----
    The order of property precedence is:
    1. Direct keyword arguments (kwargs).
    2. Pre-defined catalogue (specified by 'catalogue' key in kwargs).
    3. YAML file (specified by 'config_file' key in kwargs).
    Properties set by kwargs override those set by 'catalogue' or 'config_file'.
    """

    def _set_properties_from_arguments(obj, **kwargs):
        matched = {}
        unmatched = {}
        cls = type(obj)
        for key, value in kwargs.items():
            if value is None:
                continue
            param = getattr(cls, key, None)
            if isinstance(param, (property, Parameter)) and getattr(param, "fset", None) is not None:
                setattr(obj, key, value)
                matched[key] = value
            else:
                unmatched[key] = value
        return matched, unmatched

    def _set_properties_from_catalogue(obj, catalogue, key, **kwargs):
        if "catalogue_key" in dir(obj):
            catalogue_key = obj.catalogue_key
        else:
            raise ValueError(
                "The object does not have a catalogue_key property, and therefore is not set up to receive catalogue entries."
            )
        if catalogue_key in kwargs:
            key = kwargs.pop(catalogue_key)

        if not isinstance(catalogue, dict):
            raise TypeError("Catalogue must be a dictionary")

        for k, v in catalogue.items():
            if not isinstance(v, dict):
                raise TypeError(f"Value for key '{k}' in catalogue must be a dictionary")

        if key not in catalogue:
            return {}, {}

        properties = catalogue.get(key)
        properties.update({catalogue_key: key})
        # Remove any items in kwargs that are already in properties
        for k in properties:
            if k in kwargs:
                del kwargs[k]
        if properties:  # A match was found to the catalogue
            matched, unmatched = _set_properties_from_arguments(obj, **properties, **kwargs)
            properties.pop(catalogue_key)  # Make sure that the catlogue key doesn't stay in the properties
        return matched, unmatched

    def _set_properties_from_file(obj, config_file, key=None, **kwargs):
        try:
            with Path.open(config_file, encoding="utf-8") as f:
                properties = yaml.safe_load(f) or {}
        except Exception as e:
            warn(f"Could not read the file {config_file}.\n{e}", RuntimeWarning, stacklevel=2)
            return {}, {}
        explicit = {k: v for k, v in kwargs.items() if v is not None}
        for canonical, legacy in (
            ("sim_dir", "simdir"),
            ("seed", "rng_seed"),
            ("grid_level", "gridlevel"),
            ("resolution", "pix"),
            ("do_rays", "dorays"),
        ):
            if canonical in explicit or legacy in explicit:
                properties.pop(canonical, None)
                properties.pop(legacy, None)
        merged = {**properties, **explicit}
        if key is None:
            matched, unmatched = _set_properties_from_arguments(obj, **merged)
        else:
            if key not in properties:
                raise ValueError(f"Key '{key}' not found in the file '{config_file}'.")
            matched, unmatched = _set_properties_from_catalogue(obj, key=key, catalogue=properties, **kwargs)
        return matched, unmatched

    matched = {}
    unmatched = {}
    if config_file:
        m, u = _set_properties_from_file(obj, config_file=config_file, key=key, **kwargs)
        matched.update(m)
        unmatched.update(u)

    if catalogue:
        m, u = _set_properties_from_catalogue(obj, catalogue=catalogue, key=key, **kwargs)
        matched.update(m)
        unmatched.update(u)

    m, u = _set_properties_from_arguments(obj, **kwargs)
    matched.update(m)
    unmatched.update(u)

    # if there are any keys in unmatched that are also present in matched, remove them from unmatched
    for key in matched:
        if key in unmatched:
            del unmatched[key]

    return matched, unmatched


_SHP_ALT_NAMES: dict[str, str] = {
    "face_elevation": "faceelev",
    "face_distance": "facedis",
    "face_bearing": "facebearng",
    "face_indices": "faceindx",
    "projectile_": "proj",
    "morphology_": "morph",
    "diameter": "diam",
    "longitude": "lon",
    "latitude": "lat",
    "density": "dens",
    "velocity": "vel",
    "direction": "dir",
    "location": "loc",
    "angle": "ang",
    "transient_": "tr",
    "semimajor_axis": "a",
    "semiminor_axis": "b",
    "orientation": "orient",
    "measured_": "meas",
    "degradation_state": "kdeg",
}


def shp_key_fix(columns: Sequence[str]) -> dict[str, str]:
    """Map column names to unique <=10-character uppercase ESRI Shapefile field names."""
    used: set[str] = set()
    mapping: dict[str, str] = {}
    for col in columns:
        key = col
        for long, short in _SHP_ALT_NAMES.items():
            if long in key:
                key = key.replace(long, short)
        base = key[:10].upper()
        cand = base
        suffix = 1
        while cand in used:
            s = str(suffix)
            cand = f"{base[: 10 - len(s)]}{s}"
            suffix += 1
        used.add(cand)
        mapping[col] = cand
    return mapping


def normalize_coords(location: tuple[FloatLike, FloatLike]) -> tuple[float, float]:
    """
    Normalize geographic coordinates to ensure longitude is within [-180, 180) degrees and latitude within [-90, 90] degrees.

    This function takes a tuple of longitude and latitude values in degrees, normalizes them to the specified ranges, and handles cases where latitude values exceed the polar extremes, adjusting both latitude and longitude accordingly.

    Parameters
    ----------
    location : tuple
        A tuple containing two elements: (longitude, latitude) in degrees.
        Longitude and latitude can be any float values.

    Returns
    -------
    tuple
        A tuple of two elements: (normalized_longitude, normalized_latitude).
        The normalized longitude is in the range [-180, 180) degrees, and the
        normalized latitude is in the range [-90, 90] degrees.

    Notes
    -----
    - The longitude is normalized using a modulo operation with 360 degrees and then adjusted to the range [-180, 180).
    - Latitude values beyond 90 or below -90 degrees are adjusted by reflecting them within the range and flipping the longitude by 180 degrees, then re-normalizing it to the [-180, 180) range.

    Examples
    --------
    >>> normalize_coords((370, 95))
    (-170.0, 85.0)

    >>> normalize_coords((-185, -100))
    (-5.0, 80.0)
    """
    lon, lat = location
    return surface_bindings.normalize_coords(float(lon), float(lat))


# How far from a pole a user-given latitude is kept (degrees; see validate_and_normalize_location)
_POLE_MARGIN = 1e-5


def _normalize_input_location(location) -> tuple[float, float]:
    """
    Normalize a user-given (longitude, latitude) pair.

    The latitude must be within +/-90 degrees, and one at a pole is moved _POLE_MARGIN away from it.

    Parameters
    ----------
    location : tuple
        (longitude, latitude) in degrees.

    Returns
    -------
    tuple
        (longitude, latitude) in degrees, with the longitude in [-180, 180).
    """
    lon, lat = float(location[0]), float(location[1])
    if not np.isfinite(lon) or not np.isfinite(lat):
        raise ValueError(f"location must be finite, got (lon, lat) = ({lon}, {lat})")
    if abs(lat) > 90.0:
        raise ValueError(
            f"latitude {lat} is beyond +/-90 degrees: locations are (longitude, latitude), check that they are not swapped"
        )
    if abs(lat) > 90.0 - _POLE_MARGIN:
        lat = float(np.sign(lat)) * (90.0 - _POLE_MARGIN)
    return normalize_coords((lon, lat))


def validate_and_normalize_location(location):
    """
    Validate and normalize a given location into a standard structured format.

    This function checks the input location data and converts it into a
    consistent structured array format if it is a valid location representation.
    Valid formats for location include a tuple, a dictionary, or a structured
    array with longitude ('lon') and latitude ('lat').

    Parameters
    ----------
    location : tuple, dict, ArrayLike
        The input location data. It can be:
        - A tuple, list, or array with two elements (longitude, latitude).
        - A dictionary with keys 'lon' and 'lat'.
        - A structured numpy array with 'lon' and 'lat' fields.
        - A 2D array of shape (N, 2) where each row is a (longitude, latitude) pair.

    Returns
    -------
    tuple or list of tuples
        longitude and latitude as a tuple of floats in degrees.

    Raises
    ------
    ValueError
        If the input does not conform to one of the expected formats for location data, or a latitude is beyond +/-90 degrees
        (most often longitude and latitude given in the wrong order).

    Notes
    -----
    A latitude of exactly +/-90 degrees (or within _POLE_MARGIN of it) is moved to +/-(90 - _POLE_MARGIN) degrees: a location
    exactly at a pole has no defined bearings, and gives a local mesh that is missing faces.

    Examples
    --------
    >>> validate_and_normalize_location((370, 45))
    (10.0, 45.0)

    >>> validate_and_normalize_location((0.0, 90.0))
    (0.0, 89.99999)

    >>> validate_and_normalize_location({"lat": 45.0, "lon": 120.0})
    (-120., 45.)

    >>> validate_and_normalize_location(np.array([(-120.0, 45.0)], dtype=[("lon", "f8"), ("lat", "f8")]))
    (-120., 45.)

    """
    # Check if it's already a tuple

    if isinstance(location, np.ndarray) and location.dtype.names in (("lon", "lat"), ("lat", "lon")):
        flat = location.ravel()
        if flat.size == 1:
            return _normalize_input_location((float(flat[0]["lon"]), float(flat[0]["lat"])))
        if flat.size > 1:
            return [_normalize_input_location((float(item["lon"]), float(item["lat"]))) for item in flat]
        raise ValueError("structured location array must not be empty")

    if isinstance(location, np.ndarray) and len(location.shape) == 2 and location.shape[1] == 2:
        if location.shape[0] == 1:
            return validate_and_normalize_location(location[0])
        elif location.shape[0] > 1:
            validated_loc = []
            for loc in location:
                validated_loc.append(validate_and_normalize_location(loc))
            return validated_loc

    if (
        isinstance(location, (tuple | list | np.ndarray))
        and len(location) == 2
        and not isinstance(location[0], (tuple | list | np.ndarray))
    ):
        return _normalize_input_location(location)

    if (
        isinstance(location, (tuple | list | np.ndarray))
        and isinstance(location[0], (tuple | list | np.ndarray))
        and len(location[0]) == 2
    ):
        if len(location) == 1:
            return validate_and_normalize_location(location[0])
        else:
            validated_loc = []
            for loc in location:
                validated_loc.append(validate_and_normalize_location(loc))
            return validated_loc

    # Check if it's a dictionary with 'lon' and 'lat' keys
    if isinstance(location, dict) and "lon" in location and "lat" in location:
        return _normalize_input_location((location["lon"], location["lat"]))

    if len(location) == 2:
        return _normalize_input_location((location[0], location[1]))

    raise ValueError(
        "location must a tuple, list, or ArrayLike of len==2, a dict with 'lon' and 'lat', or a structured array with 'lon' and 'lat' names"
    )


def format_large_units(value: float, quantity) -> str:
    """
    Format a value and automatically shift units based on threshold.

    Parameters
    ----------
    value : float
        The value to be formatted and converted to appropriate units.
    quantity : {'length', 'area', 'volume', 'velocity', 'time', 'pressure'}
        The type of quantity being formatted. "area". The function will determine the appropriate units and thresholds based on the quantity type.

    Returns
    -------
    str
        A string representation of the value with appropriate units, formatted to a reasonable number of significant digits based on the magnitude of the value.

    Examples
    --------

    .. doctest::

        >>> from cratermaker.utils.general_utils import format_large_units
        >>> format_large_units(1500, "length")
        '1.500 km'
        >>> format_large_units(3920, "time")
        '3.920 Gy'

    """
    if quantity == "length":
        units = ["m", "km"]
        threshold = 1.0e3
    elif quantity == "area":
        units = ["m²", "km²"]
        threshold = 1.0e6
    elif quantity == "volume":
        units = ["m³", "km³"]
        threshold = 1.0e9
    elif quantity == "velocity":
        units = ["m/s", "km/s"]
        threshold = 1.0e3
    elif quantity == "time":
        units = ["My", "Gy"]
        threshold = 1.0e3
    elif quantity == "pressure":
        units = ["Pa", "kPa", "MPa", "GPa"]
        threshold = 1.0e3
    else:
        raise ValueError(
            f"Unknown quantity {quantity!r}; expected one of 'length', 'area', 'volume', 'velocity', 'time', 'pressure'."
        )

    if value is None:
        return "N/A"

    unit_index = 0
    while unit_index + 1 < len(units) and abs(value) >= threshold:
        value /= threshold
        unit_index += 1

    if abs(value) >= 100:
        fmt = "{:.1f} {}"
    elif abs(value) >= 10:
        fmt = "{:.2f} {}"
    elif abs(value) >= 1:
        fmt = "{:.3f} {}"
    else:
        fmt = "{:.4g} {}"
    return fmt.format(value, units[unit_index])


def cleanup(simdir: str | Path | None = None, *, sim_dir: str | Path | None = None) -> None:
    """
    Remove output files and directories for a clean environment.

    This function deletes the output files and directories generated by the simulation, including surface data, crater data, plots, and exported files. It also removes any existing configuration file to ensure a clean environment for new simulations.

    Parameters
    ----------
    simdir : str or Path, optional
        The directory where the simulation output is stored (legacy alias for ``sim_dir``). If None, defaults to ``sim_dir`` or the current working directory.
    sim_dir : str or Path, optional
        The directory where the simulation output is stored.
    """
    import shutil

    from cratermaker.constants import _COMPONENT_NAMES, _CONFIG_FILE_NAME

    target_dir = sim_dir if sim_dir is not None else simdir
    root = Path.cwd() if target_dir is None else Path(target_dir)

    config = root / _CONFIG_FILE_NAME
    if config.exists():
        config.unlink()
    dirs_to_remove = {"data", "plots", "exports"}
    for component in _COMPONENT_NAMES:
        dirs_to_remove.add(component)
        dirs_to_remove.add(f"{component}_images")
    for d in dirs_to_remove:
        dir_path = root / d
        if dir_path.exists():
            shutil.rmtree(dir_path)
    return


def convert_deg2m_res(inres: FloatLike, radius: FloatLike) -> float:
    """
    Converts between deg/pix and m/pix.

    Parameters
    ----------
    inres : FloatLike
        Input resolution, in either px/deg or m/px.
    radius : FloatLike
        Planetary radius in m.

    Returns
    -------
    float : The converted value of either m/px or px/deg, depending on which one was input
    """
    return float(np.pi / 180.0 * radius / inres)


def _coerce_quantity(value: Any, unit: str) -> Any:
    """Convert an ``astropy.units.Quantity`` to ``unit``; pass plain values through unchanged."""
    if value is None or not hasattr(value, "to_value"):
        return value
    converted = value.to_value(unit)
    if getattr(value, "isscalar", False):
        return float(converted)
    return np.asarray(converted, dtype=np.float64)


def coerce_length(value: Any) -> Any:
    """Convert a length ``Quantity`` to meters, or return plain numeric/None values unchanged."""
    return _coerce_quantity(value, "m")


def coerce_time(value: Any) -> Any:
    """Convert a time ``Quantity`` to Myr, or return plain numeric/None values unchanged."""
    return _coerce_quantity(value, "Myr")


def coerce_velocity(value: Any) -> Any:
    """Convert a velocity ``Quantity`` to m/s, or return plain numeric/None values unchanged."""
    return _coerce_quantity(value, "m/s")


def coerce_mass(value: Any) -> Any:
    """Convert a mass ``Quantity`` to kg, or return plain numeric/None values unchanged."""
    return _coerce_quantity(value, "kg")


def coerce_density(value: Any) -> Any:
    """Convert a density ``Quantity`` to kg/m³, or return plain numeric/None values unchanged."""
    return _coerce_quantity(value, "kg/m3")


def _warn_deprecated(old: str, new: str, *, stacklevel: int = 3, external_only: bool = False) -> None:
    """Emit a ``DeprecationWarning`` guiding callers from ``old`` to ``new``."""
    if external_only:
        caller = sys._getframe(1)
        target_self = caller.f_locals.get("self")
        target_cls = type(target_self) if target_self is not None else caller.f_locals.get("cls")
        frame = caller.f_back
        while (
            frame is not None
            and frame.f_globals.get("__name__", "").startswith("cratermaker.")
            and (
                (
                    frame.f_code.co_name == "__call__"
                    and frame.f_globals.get("__name__") == "cratermaker.core.base"
                )
                or (
                    frame.f_code.co_name == "maker"
                    and target_cls is not None
                    and isinstance(frame.f_locals.get("cls"), type)
                    and issubclass(target_cls, frame.f_locals.get("cls"))
                )
                or (
                    frame.f_code.co_name == "__init__"
                    and target_self is not None
                    and frame.f_locals.get("self") is target_self
                )
            )
        ):
            frame = frame.f_back
        if frame is not None and frame.f_globals.get("__name__", "").startswith("cratermaker."):
            return
    warn(
        f"'{old}' is deprecated and will be removed in a future release; use '{new}' instead.",
        DeprecationWarning,
        stacklevel=stacklevel,
    )


def _warn_deprecated_maker(cls: type, *, stacklevel: int = 2) -> None:
    """Emit a ``DeprecationWarning`` for ``Component.maker(...)`` only when called externally."""
    depth = 2
    frame = sys._getframe(1).f_back
    while (
        frame is not None
        and frame.f_code.co_name == "maker"
        and frame.f_globals.get("__name__", "").startswith("cratermaker.")
        and frame.f_locals.get("cls") is cls
    ):
        frame = frame.f_back
        depth += 1
    if frame is not None and frame.f_globals.get("__name__", "").startswith("cratermaker."):
        return
    warn(
        f"'{cls.__name__}.maker(...)' is deprecated and will be removed in a future release; use '{cls.__name__}(...)' instead.",
        DeprecationWarning,
        stacklevel=max(stacklevel, depth),
    )


@functools.cache
def default_netcdf_engine() -> str:
    """
    Return the preferred xarray NetCDF4 engine available in the active Python environment.

    Uses ``"h5netcdf"`` when both ``h5netcdf`` and ``h5py`` are installed, falling back to ``"netcdf4"``
    (e.g. on Python 3.15 when ``h5py`` binary wheels are not yet published).
    """
    if importlib.util.find_spec("h5netcdf") is not None and importlib.util.find_spec("h5py") is not None:
        return "h5netcdf"
    if importlib.util.find_spec("netCDF4") is not None:
        return "netcdf4"
    return "h5netcdf"
