from collections.abc import Sequence
from typing import Any

import numpy as np
from numpy.random import Generator
from numpy.typing import ArrayLike

from cratermaker.components.production import Production
from cratermaker.components.production.neukum import NeukumProduction
from cratermaker.constants import FloatLike
from cratermaker.utils.general_utils import parameter


@Production.register("robbins")
class RobbinsProduction(NeukumProduction):
    r"""
    Lunar crater production and chronology function from Robbins (2014) [#rob_r14]_.

    Uses the lunar Neukum Production Function (NPF) size-frequency distribution shape
    coupled to the Robbins (2014) [#rob_r14]_ lunar chronology function, which exhibits a steeper
    decline in impactor flux during the Late Imbrian (~3.0-3.9 Ga) than Neukum et al. (2001) [#rob_n01]_
    (see also Blevins et al., 2025 [#rob_b25]_).

    Notes
    -----
    The chronology function relates cumulative crater density ``N(1)`` (craters with
    ``D >= 1 km`` per km²) to age ``T`` (in Gyr before present) as:

    .. math::

        N(1) = \\alpha (\\exp(\\beta T) - 1) + \\gamma T + \\delta T^2

    where the recommended ``"quadratic"`` fit to the raw counts ("Original Data" in
    Table 2 of Robbins, 2014 [#rob_r14]_) uses:

    - :math:`\\alpha = 7.26 \\times 10^{-41}`
    - :math:`\\beta = 22.6`
    - :math:`\\gamma = 9.49 \\times 10^{-4}`
    - :math:`\\delta = 1.88 \\times 10^{-4}`

    The ``"linear"`` fit (Table 2, "Original Data") sets :math:`\\delta = 0` with
    :math:`\\alpha = 9.83 \\times 10^{-31}`, :math:`\\beta = 16.7`, and
    :math:`\\gamma = 1.19 \\times 10^{-3}`.

    References
    ----------
    .. [#rob_r14] Robbins, S.J., 2014. New crater calibrations for the lunar crater-age chronology. Earth and Planetary Science Letters 403, 188-198. `doi:10.1016/j.epsl.2014.06.038 <https://doi.org/10.1016/j.epsl.2014.06.038>`_
    .. [#rob_n01] Neukum, G., Ivanov, B.A., Hartmann, W.K., 2001. Cratering Records in the Inner Solar System in Relation to the Lunar Reference System. Space Science Reviews 96, 55-86. `doi:10.1023/A:1011989004263 <https://doi.org/10.1023/A:1011989004263>`_
    .. [#rob_b25] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
    """

    _FIT_COEFFICIENTS: dict[str, tuple[float, float, float, float]] = {
        # (alpha, beta, gamma, delta) from Robbins (2014) Table 2 ("Original Data")
        "quadratic": (7.26e-41, 22.6, 9.49e-4, 1.88e-4),
        "linear": (9.83e-31, 16.7, 1.19e-3, 0.0),
    }

    def __init__(
        self,
        version: str | None = None,
        fit: str = "quadratic",
        rng: Generator | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        version : {"Moon"}, optional
            Target body version for the production function. Only ``"Moon"`` is supported.
            Default is ``"Moon"``.
        fit : {"quadratic", "linear"}, optional
            Chronology fit form from Table 2 of Robbins (2014). ``"quadratic"`` (default)
            is the recommended exponential-quadratic fit; ``"linear"`` is the exponential-linear fit.
        rng : numpy.random.Generator | None
            |rng|
        rng_seed : Any type allowed by the rng_seed argument of numpy.random.Generator, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        object.__setattr__(self, "_fit", None)
        self.fit = fit
        super().__init__(
            version=version or "Moon",
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"\nChronology Fit: {self.fit}"
        return str_repr

    @property
    def valid_versions(self) -> list[str]:
        """The valid versions of the Robbins production function."""
        return ["Moon"]

    @property
    def valid_fits(self) -> list[str]:
        """The valid chronology fit forms from Robbins (2014) Table 2."""
        return list(self._FIT_COEFFICIENTS.keys())

    @parameter
    def fit(self) -> str:
        """Chronology fit form (``"quadratic"`` or ``"linear"``)."""
        return self._fit

    @fit.setter
    def fit(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("fit must be a string")
        fit_norm = value.lower()
        if fit_norm not in self._FIT_COEFFICIENTS:
            raise ValueError(f"Invalid fit '{value}'. Valid options are {self.valid_fits}")
        self._fit = fit_norm

    @property
    def Cexp(self) -> float:
        """Exponential coefficient (alpha) of the Robbins (2014) chronology function."""
        return self._FIT_COEFFICIENTS[self._fit][0]

    @property
    def tau(self) -> float:
        """Exponential decay time constant (1 / beta, in Gyr) of the Robbins (2014) chronology function."""
        return 1.0 / self._FIT_COEFFICIENTS[self._fit][1]

    @property
    def Clin(self) -> float:
        """Linear coefficient (gamma) of the Robbins (2014) chronology function."""
        return self._FIT_COEFFICIENTS[self._fit][2]

    @property
    def Cquad(self) -> float:
        """Quadratic coefficient (delta) of the Robbins (2014) chronology function."""
        return self._FIT_COEFFICIENTS[self._fit][3]

    def _N1km(self, age: Sequence[FloatLike] | ArrayLike) -> FloatLike | ArrayLike:
        """
        Return the cumulative number of ``D >= 1 km`` craters per km² at ``age`` (Ma).

        Implements Table 2 of Robbins (2014):
        ``N(1) = alpha * (exp(beta * T) - 1) + gamma * T + delta * T^2`` with ``T = age * 1e-3`` Gyr.
        """
        t_gyr = np.asarray(age, dtype=np.float64) * 1e-3 if not np.isscalar(age) else float(age) * 1e-3
        return self.Cexp * (np.exp(t_gyr / self.tau) - 1.0) + self.Clin * t_gyr + self.Cquad * (t_gyr**2)

    def _chronology(
        self,
        time_start: FloatLike | ArrayLike,
        time_end: FloatLike | ArrayLike,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """Return the relative number of craters produced between ``time_start`` and ``time_end`` (Ma), normalized to the number produced in the last 1 Ma."""
        n1_norm = self._N1km(1.0)
        return (self._N1km(time_start) - self._N1km(time_end)) / n1_norm

    def _csfd(
        self,
        diameter: FloatLike | ArrayLike,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """Return the cumulative size-frequency distribution (craters per m² with ``D >= diameter`` in the last 1 Ma), using the lunar NPF shape normalized to Robbins (2014) ``N(1)`` at 1 Ma."""
        neukum_csfd = super()._csfd(diameter, **kwargs)
        neukum_n1 = super()._csfd(1000.0, **kwargs)
        return neukum_csfd * (self._N1km(1.0) * 1e-6 / neukum_n1)
