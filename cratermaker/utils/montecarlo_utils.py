from typing import Any

import numpy as np
from numpy.typing import NDArray
from uxarray import Grid

from cratermaker.bindings import montecarlo_bindings
from cratermaker.constants import FloatLike
from cratermaker.core.base import _rng_init
from cratermaker.core.rng import Rng


def get_random_location(
    size: int = 1,
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> NDArray[np.float64]:
    """
    Computes random longitude and latitude values.

    Generates a set of latitude and longitude values that are uniformly distributed on the surface of a sphere.

    Parameters
    ----------
    size : int or tuple of ints, optional
        The number of samples to generate. If size is None (the default), a single tuple is returned. If size is greater than 1,
        then a structured array with fields 'lon' and 'lat' is returned.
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
    A structured numpy array with the location data in the format [('lon', 'f8'), ('lat', 'f8')].
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
    lon, lat = montecarlo_bindings.random_locations(rng, int(np.prod(size)))
    lonlat_arr = np.empty(size, dtype=[("lon", "f8"), ("lat", "f8")])
    lonlat_arr["lon"] = lon.reshape(size)
    lonlat_arr["lat"] = lat.reshape(size)
    return lonlat_arr


def get_random_location_on_face(
    grid: Grid,
    face_index: int | NDArray[np.int64],
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> NDArray[np.float64]:
    """
    Generate a random coordinate within a given face of an unstructured mesh.

    Parameters
    ----------
    grid : uxarray.Grid
        The grid object containing the mesh information.
    face_index : int | NDArray[np.int64]
        The index or array of indices of the face within the grid to obtain the random sample.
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
    A structured numpy array with the location data in the format of the same shape as face_index [('lon', 'f8'), ('lat', 'f8')].
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
    face_index = np.atleast_1d(face_index)
    lon, lat = montecarlo_bindings.random_locations_on_faces(
        rng,
        np.ascontiguousarray(grid.face_node_connectivity.values, dtype=np.int64),
        np.ascontiguousarray(grid.node_x.values, dtype=np.float64),
        np.ascontiguousarray(grid.node_y.values, dtype=np.float64),
        np.ascontiguousarray(grid.node_z.values, dtype=np.float64),
        np.ascontiguousarray(face_index, dtype=np.int64),
    )
    locations = np.empty(face_index.size, dtype=[("lon", "f8"), ("lat", "f8")])
    locations["lon"] = lon
    locations["lat"] = lat
    return locations


def get_random_impact_angle(
    size: int | tuple[int, ...] = 1,
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> NDArray[np.float64]:
    """
    Sample impact angles from a distribution centered on 45deg.

    For the theory, see Shoemaker (1962) [#shoemaker_interpretation_1962]_ "Interpretation of lunar craters."

    Parameters
    ----------
    size : int or tuple of ints, optional
        The number of samples to generate. If the shape is (m, n, k), then m * n * k samples are drawn. If size is None (the default), a single value is returned if `diameters` is a scalar, otherwise an array of samples is returned with the same size as `diameters`.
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
    ndarray of np.float64
        An array of impact angles (in degrees).

    References
    ----------
    .. [#shoemaker_interpretation_1962] Shoemaker, E.M., 1962. Interpretation of lunar craters, in: Kopal, Z. (Ed.), Physics and Astronomy of the Moon. Academic Press, New York, pp. 283-359. `ADS <https://ui.adsabs.harvard.edu/abs/1962pam..book..283S/abstract>`__
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
    return montecarlo_bindings.impact_angles(rng, int(np.prod(size))).reshape(size)


def get_random_impact_direction(
    size: int | tuple[int, ...] = 1,
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> NDArray[np.float64]:
    """
    Sample impact direction from a uniform distribution.

    Parameters
    ----------
    size : int or tuple of ints, optional
        The number of samples to generate. If the shape is (m, n, k), then m * n * k samples are drawn. If size is None (the default), a single scalar value is returned.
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
    ndarray of np.float64
        An array of impact angles (in degrees).
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
    return montecarlo_bindings.impact_directions(rng, int(np.prod(size))).reshape(size)


def get_random_size(
    diameters: NDArray[np.float64],
    cdf: NDArray[np.float64],
    size: int | tuple[int, ...] | None = None,
    mu: int | tuple[int, ...] | None = None,
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> NDArray[np.float64]:
    """
    Sample diameters from a cumulative size-frequency distribution (SFD).

    Given an array of diameters and optionally a cumulative distribution function (CDF), this function generates new diameter values that follow the specified distribution. The SFD is treated as a continuous function that interpolates between the provided diameters, which are assumed to represent a power-law distribution.

    Parameters
    ----------
    diameters : array_like
        An array of diameters from which the SFD is constructed. Must be 1-dimensional.
    cdf : array_like
        The cumulative distribution function corresponding to `diameters`. Must be the same size as `diameters` and must be monotonically increasing with decreasing diameter value.
    size : int or tuple of ints, optional
        The number of samples to generate. If the shape is (m, n, k), then m * n * k samples are drawn. If size is None and mu is None then a single value is returned. Note: mu and size are mutually exclusive.
    mu : int or tuple of ints, optional
        The expected number of samples to generate using a Poisson random number genertor. If the shape is (m, n, k), then m * n * k samples are drawn. Note: mu and size are mutually exclusive.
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
    ndarray of np.float64
        An array of sampled diameter values from the SFD.

    Notes
    -----
    The SFD is assumed to be a continuous distribution that follows a power-law between the provided discrete diameter values. Linear interpolation in log-space is used to sample new values between the known diameters. The sampling is done in Rust (``montecarlo_bindings.sample_diameters``).

    Examples
    --------
    >>> diameters = np.array([100.0, 56.0, 32.0, 18.0, 10.0])
    >>> ncumul = np.array([1.0, 0.51, 0.21, 0.06, 0.01])
    >>> sample_from_sfd(diameters, cdf=ncumul, size=4)
    array([14.80803668, 44.95292261, 29.80797715, 23.11082091])
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)

    # Check that the shapes and sizes of diameters and cdf are compatible
    if np.isscalar(diameters) or np.isscalar(cdf):
        raise ValueError("The 'diameters' and 'cdf' arguments must be arrays")
    if diameters.ndim != 1:
        raise ValueError("The 'diameters' argument must be a 1-dimensional array")
    if diameters.size != cdf.shape[0]:
        raise ValueError("The 'diameters' array must have the same size as axis 0 of 'cdf'")
    if diameters.size < 2:
        raise ValueError("The 'diameters' and 'cdf' arguments must have at least two elements")
    if size is None and mu is None:
        size = 1
    elif size is not None and mu is not None:
        raise ValueError("The 'size' and 'mu' arguments are mutually exclusive")
    elif size is None and mu is not None:
        if mu < 0:
            raise ValueError("The 'mu' argument must not be negative")
        size = int(rng.poisson(mu))
    if np.any(np.asarray(size) < 0):
        raise ValueError("The 'size' argument must not be negative")

    n = int(np.prod(size))
    new_diameters = montecarlo_bindings.sample_diameters(
        rng, np.ascontiguousarray(diameters, dtype=np.float64), np.ascontiguousarray(cdf, dtype=np.float64), n
    )
    return new_diameters.reshape(size)


def get_random_velocity(
    vmean: np.float64,
    vescape: np.float64 | None = None,
    size: int | tuple[int, ...] = 1,
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> NDArray[np.float64]:
    """
    Sample impact velocities from a Rayleigh distribution given a mean velocity. Optionally account for the escape velocity.

    Parameters
    ----------
    vmean : np.float64
        The mean velocity of the distribution.
    vescape : np.float64 | None, optional
        The escape velocity of the target body. If None, the escape velocity is not used in the calculation, and the disrtribution will be a maxwellian. If it is included, then the distribution will depend on the value of vmean. If vmean > vescape, then the distribution will adjusted so that the escape velocity is the minimum velocity by computing an encounter velocity then summing the encounter and escape velocities in quadrature. If vmean < vescape, then the distirbution will be a truncated maxwellian.
    size : int or tuple of ints, optional
        The number of samples to generate. If the shape is (m, n, k), then m * n * k samples are drawn. If size is None (the default), a single value is returned if `diameters` is a scalar, otherwise an array of samples is returned with the same size as `diameters`.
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
    ndarray
        An array of impact velocities (in m/s).
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
    escape = None if vescape is None else float(vescape)
    return montecarlo_bindings.impact_velocities(rng, float(vmean), int(np.prod(size)), escape).reshape(size)


def bounded_norm(
    loc: FloatLike,
    scale: FloatLike,
    size: int | tuple[int, ...] = 1,
    lower_bound: FloatLike | None = None,
    upper_bound: FloatLike | None = None,
    rng: Rng | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> FloatLike:
    """
    Sample from a truncated normal distribution that is bounded by either an upper and lower bound, or if None is provided, by the 1-sigma stdev.

    Parameters
    ----------
    loc : FloatLike
       mean of the distribution
    scale : FloatLike
       standard deviation and bounds of the distribution
    size : int or tuple of ints, optional
        The number of samples to generate. If the shape is (m, n, k), then m * n * k samples are drawn. If size is None (the default), a single value is returned if `diameters` is a scalar, otherwise an array of samples is returned with the same size as `diameters`.
    lower_bound : FloatLike | None, optional
        The lower bound of the distribution. If None, the lower bound is set to mean - scale.
    upper_bound : FloatLike | None, optional
        The upper bound of the distribution. If None, the upper bound is set to mean + scale.
    rng : cratermaker.Rng | None
        |rng|
    rng_seed : int, optional
        |rng_seed|
    rng_state : dict, optional
        |rng_state|
    **kwargs : Any

    Returns
    -------
    float
       Truncated norm bounded by loc-scale, loc+scale
    """
    rng, _ = _rng_init(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
    lower_bound = loc - scale if lower_bound is None else lower_bound
    upper_bound = loc + scale if upper_bound is None else upper_bound
    draws = montecarlo_bindings.truncated_normal(
        rng, float(loc), float(scale), float(lower_bound), float(upper_bound), int(np.prod(size))
    )
    return draws.reshape(size)
