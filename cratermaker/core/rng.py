"""The random number generator of a simulation."""

from __future__ import annotations

from typing import Any

import numpy as np
from numpy.typing import ArrayLike

from cratermaker.bindings import rng_bindings

__all__ = ["Rng"]


class Rng(rng_bindings.Rng):
    """
    The random number generator of a simulation: a ChaCha8 stream from the Rust ``rand_chacha`` crate.

    The generator itself and its core draws (:py:meth:`random`, :py:meth:`standard_normal`, :py:meth:`integers`,
    :py:meth:`poisson`) are in Rust, so that Rust code drawing from it continues the same stream. This class adds the
    numpy-style methods that broadcast array arguments. The method names and arguments follow
    :py:class:`numpy.random.Generator`, but the random streams are not numpy's.

    Parameters
    ----------
    seed : int, optional
        A seed in [0, 2**64). If None, the generator is seeded from operating-system entropy.
    stream : int, optional
        The stream number. Generators with the same seed and different streams are independent.
    """

    def uniform(self, low: ArrayLike = 0.0, high: ArrayLike = 1.0, size: int | tuple[int, ...] | None = None) -> Any:
        """Uniform deviates in [low, high): ``low + (high - low) * u``, broadcasting `low` and `high`."""
        low = np.asarray(low, dtype=np.float64)
        high = np.asarray(high, dtype=np.float64)
        if size is None and low.ndim == 0 and high.ndim == 0:
            return float(low + (high - low) * self.random())
        if size is None:
            size = np.broadcast_shapes(low.shape, high.shape)
        return low + (high - low) * self.random(size)

    def normal(self, loc: ArrayLike = 0.0, scale: ArrayLike = 1.0, size: int | tuple[int, ...] | None = None) -> Any:
        """Normal deviates: ``loc + scale * z``, broadcasting `loc` and `scale`."""
        loc = np.asarray(loc, dtype=np.float64)
        scale = np.asarray(scale, dtype=np.float64)
        if size is None and loc.ndim == 0 and scale.ndim == 0:
            return float(loc + scale * self.standard_normal())
        if size is None:
            size = np.broadcast_shapes(loc.shape, scale.shape)
        return loc + scale * self.standard_normal(size)

    def choice(
        self,
        a: ArrayLike | int,
        size: int | tuple[int, ...] | None = None,
        replace: bool = True,
        p: ArrayLike | None = None,
    ) -> Any:
        """
        Random elements of `a` (or of ``range(a)`` if `a` is an int), with or without replacement.

        Uniform, or with the probabilities `p` (normalized to sum to 1) if given.
        """
        is_int_pop = isinstance(a, (int, np.integer))
        if is_int_pop:
            n = int(a)
            if n <= 0:
                raise ValueError("cannot choose from an empty population")
        else:
            a_arr = np.asarray(a)
            if a_arr.ndim != 1:
                raise ValueError("a must be one-dimensional")
            n = len(a_arr)

        if p is not None:
            p_arr = np.ascontiguousarray(p, dtype=np.float64)
            if p_arr.ndim != 1:
                raise ValueError("p must be one-dimensional")
        else:
            p_arr = None

        idx = self.choice_indices(n, size, p_arr, replace)
        return idx if is_int_pop else a_arr[idx]

    def __reduce__(self):
        return (type(self), (), self.state)

    def __setstate__(self, state: dict) -> None:
        self.state = state
