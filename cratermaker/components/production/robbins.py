from typing import Any

from cratermaker.bindings import production_bindings
from cratermaker.components.production import Production
from cratermaker.components.production.neukum import NeukumProduction
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import parameter


@Production.register("robbins")
class RobbinsProduction(NeukumProduction):
    r"""
    Lunar crater production and chronology function from Robbins (2014) [#robbins_new_2014]_.

    Uses the lunar Neukum Production Function (NPF) size-frequency distribution shape
    coupled to the Robbins (2014) [#robbins_new_2014]_ lunar chronology function, which exhibits a steeper
    decline in impactor flux during the Late Imbrian (~3.0-3.9 Ga) than Neukum et al. (2001) [#neukum_cratering_2001]_
    (see also Blevins et al., 2025a [#blevins_apollo_2025]_).

    Notes
    -----
    The chronology function relates cumulative crater density ``N(1)`` (craters with
    ``D >= 1 km`` per km²) to age ``T`` (in Gyr before present) as:

    .. math::

        N(1) = \\alpha (\\exp(\\beta T) - 1) + \\gamma T + \\delta T^2

    where the recommended ``"quadratic"`` fit to the raw counts ("Original Data" in
    Table 2 of Robbins, 2014 [#robbins_new_2014]_) uses:

    - :math:`\\alpha = 7.26 \\times 10^{-41}`
    - :math:`\\beta = 22.6`
    - :math:`\\gamma = 9.49 \\times 10^{-4}`
    - :math:`\\delta = 1.88 \\times 10^{-4}`

    The ``"linear"`` fit (Table 2, "Original Data") sets :math:`\\delta = 0` with
    :math:`\\alpha = 9.83 \\times 10^{-31}`, :math:`\\beta = 16.7`, and
    :math:`\\gamma = 1.19 \\times 10^{-3}`.

    References
    ----------
    .. [#robbins_new_2014] Robbins, S.J., 2014. New crater calibrations for the lunar crater-age chronology. Earth and Planetary Science Letters 403, 188-198. `doi:10.1016/j.epsl.2014.06.038 <https://doi.org/10.1016/j.epsl.2014.06.038>`_
    .. [#neukum_cratering_2001] Neukum, G., Ivanov, B.A., Hartmann, W.K., 2001. Cratering Records in the Inner Solar System in Relation to the Lunar Reference System. Space Science Reviews 96, 55-86. `doi:10.1023/A:1011989004263 <https://doi.org/10.1023/A:1011989004263>`_
    .. [#blevins_apollo_2025] Blevins, A.M., Minton, D.A., Huang, Y.H., Du, J., Tremblay, M.M., Fassett, C.I., 2025. Apollo Impact Melts Record a Rapidly Declining Impact Rate in the Late Imbrian. Journal of Geophysical Research: Planets 130, e2024JE008722. `doi:10.1029/2024JE008722 <https://doi.org/10.1029/2024JE008722>`_
    """

    def __init__(
        self,
        version: str | None = None,
        fit: str = "quadratic",
        rng: Rng | None = None,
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
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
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
        """The valid chronology fit forms from Robbins (2014) [#robbins_new_2014]_ Table 2."""
        return list(production_bindings.robbins_fits())

    @parameter
    def fit(self) -> str:
        """Chronology fit form (``"quadratic"`` or ``"linear"``)."""
        return self._fit

    @fit.setter
    def fit(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("fit must be a string")
        fit_norm = value.lower()
        if fit_norm not in self.valid_fits:
            raise ValueError(f"Invalid fit '{value}'. Valid options are {self.valid_fits}")
        self._fit = fit_norm
        self._invalidate_model()

    def _model_cache_key(self) -> str | None:
        return self._fit

    def _build_model(self) -> production_bindings.ProductionModel:
        """The Rust model: the lunar Neukum size distribution with this fit of the Robbins (2014) chronology."""
        return production_bindings.ProductionModel.robbins(self.fit)

    @property
    def sfd_range(self) -> tuple[float, float]:
        """The range of diameters (m) over which the lunar Neukum polynomial size distribution is valid."""
        return (10.0, 1.0e6)

    @property
    def Cexp(self) -> float:
        """Exponential coefficient (alpha) of the Robbins (2014) [#robbins_new_2014]_ chronology function."""
        return self._model_parameters["Cexp"]

    @property
    def tau(self) -> float:
        """Exponential decay time constant (1 / beta, in Gyr) of the Robbins (2014) [#robbins_new_2014]_ chronology function."""
        return self._model_parameters["tau"]

    @property
    def Clin(self) -> float:
        """Linear coefficient (gamma) of the Robbins (2014) [#robbins_new_2014]_ chronology function."""
        return self._model_parameters["Clin"]

    @property
    def Cquad(self) -> float:
        """Quadratic coefficient (delta) of the Robbins (2014) [#robbins_new_2014]_ chronology function."""
        return self._model_parameters["Cquad"]
