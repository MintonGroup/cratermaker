from typing import Any

from cratermaker.bindings import production_bindings
from cratermaker.components.production import ModelProduction, Production
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import format_large_units, parameter


@Production.register("neukum")
class NeukumProduction(ModelProduction):
    """
    An operations class for computing the the Neukum production function for the Moon and Mars.

    Notes
    -----
    The CSFD is computed using the model of Neukum, Ivanov, and Hartmann (2001) [#neukum_cratering_2001]_ for the Moon and Mars, with
    minor changes. Notably, there is a typo in the table of coefficients in the original paper. The value of a0 should be -3.0768 and not -3.0876, as the
    linear term of the chronology function is 10^(a0) = 8.38e-4. We change this due to the fact that we compute the linear term of the chronology function from the coefficients
    in our implementation of the chronology function.

    The Mars production function is based on Ivanov (2001) [#ivanov_mars-moon_2001]_. The projectile production function is from Ivanov, Neukum, and Wagner (2001) [#ivanov_size-frequency_2001]_.

    References
    ----------
    .. [#neukum_cratering_2001] Neukum, G., Ivanov, B.A., Hartmann, W.K., 2001. Cratering Records in the Inner Solar System in Relation to the Lunar Reference System. Space Science Reviews 96, 55-86. `doi:10.1023/A:1011989004263 <https://doi.org/10.1023/A:1011989004263>`_
    .. [#ivanov_mars-moon_2001] Ivanov, B.A., 2001. Mars/Moon Cratering Rate Ratio Estimates. Space Science Reviews 96, 87-104. `doi:10.1023/A:1011941121102 <https://doi.org/10.1023/A:1011941121102>`_
    .. [#ivanov_size-frequency_2001] Ivanov, B.A., Neukum, G., Wagner, R., 2001. Size-Frequency Distributions of Planetary Impact Craters and Asteroids, in: Collisional Processes in the Solar System. Springer Netherlands, Dordrecht, pp. 1-34. `doi:10.1007/978-94-010-0712-2_1 <https://doi.org/10.1007/978-94-010-0712-2_1>`_

    """

    _FLUX_RATIOS: dict[str, float] = production_bindings.neukum_projectile_flux_ratios()

    def __init__(
        self,
        version: str | None = None,
        flux_multiplier: float | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        version : {"Moon", "Mars", "Projectile"}, optional
            The specific model to use for the production function. "Moon" and "Mars" are both crater production functions, and
            "Projectile" is a projectile function. Default is "Moon".
        flux_multiplier : float, optional
            Dimensionless projectile flux multiplier relative to the lunar asteroid impact flux. When ``None`` and
            ``version="Projectile"``, defaults to the target body's flux ratio from Le Feuvre & Wieczorek (2011) (inner
            planets/satellites) or Marchi et al. (2012, 2016) and O'Brien et al. (2014) (Vesta and Ceres), or ``1.0``
            otherwise.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        object.__setattr__(self, "_version", None)
        object.__setattr__(self, "_flux_multiplier", None)
        self.version = version or "Moon"
        if flux_multiplier is not None:
            self.flux_multiplier = flux_multiplier
        super().__init__(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)

    def __str__(self) -> str:
        str_repr = super().__str__()
        timelo = format_large_units(self.valid_time[0], quantity="time")
        timehi = format_large_units(self.valid_time[1], quantity="time")
        dlo = format_large_units(self.sfd_range[0], quantity="length")
        dhi = format_large_units(self.sfd_range[1], quantity="length")
        str_repr += f"Version: {self.version}\n"
        if self.flux_multiplier != 1.0:
            str_repr += f"Flux Multiplier: {self.flux_multiplier:.3g}\n"
        str_repr += f"Valid Time Range: {timelo} - {timehi}\n"
        str_repr += f"Valid Diameter Range: {dlo} - {dhi}"
        return str_repr

    @property
    def valid_versions(self) -> list[str]:
        """
        The valid versions of the production function.

        Returns
        -------
        list
            The valid versions of the production function.
        """
        return ["Moon", "Mars", "Projectile"]

    @property
    def generator_type(self) -> str:
        """
        Get the generator type of the production function.

        Returns
        -------
        str
            The generator type of the production function.
        """
        return self._generator_type

    @generator_type.setter
    def generator_type(self, value: str) -> None:
        """
        The generator type for this production function is determined by the version.
        """
        raise NotImplementedError("The generator type cannot be changed for this production function.")

    @parameter
    def version(self) -> str:
        """
        Get the version of the production function.

        Returns
        -------
        str
            The version of the production function.
        """
        return self._version

    @version.setter
    def version(self, value: str) -> None:
        """
        Set the version of the production function.

        Parameters
        ----------
        value : str
            The version of the production function.
        """
        if value.title() not in self.valid_versions:
            raise ValueError(f"Invalid version '{value}'. Valid options are {self.valid_versions}")
        self._version = value.title()

        if self._version == "Projectile":
            self._generator_type = "projectile"
        else:
            self._generator_type = "crater"
        self._invalidate_model()

    @parameter
    def flux_multiplier(self) -> float:
        """Dimensionless impact flux multiplier relative to the lunar reference system (Le Feuvre & Wieczorek, 2011 [#le_feuvre_nonuniform_2011]_; Marchi et al., 2012, 2016 [#marchi_violent_2012]_ [#marchi_missing_2016]_; O'Brien et al., 2014 [#o_brien_constraining_2014]_).

        References
        ----------
        .. [#le_feuvre_nonuniform_2011] Le Feuvre, M., Wieczorek, M.A., 2011. Nonuniform cratering of the Moon and a revised crater chronology of the inner Solar System. Icarus 214, 1-20. `doi:10.1016/j.icarus.2011.03.010 <https://doi.org/10.1016/j.icarus.2011.03.010>`_
        .. [#marchi_violent_2012] Marchi, S., McSween, H.Y., O'Brien, D.P., Schenk, P., De Sanctis, M.C., Gaskell, R., Jaumann, R., Mottola, S., Preusker, F., Raymond, C.A., Roatsch, T., Russell, C.T., 2012. The Violent Collisional History of Asteroid 4 Vesta. Science 336, 690-694. `doi:10.1126/science.1218757 <https://doi.org/10.1126/science.1218757>`_
        .. [#marchi_missing_2016] Marchi, S., Ermakov, A.I., Raymond, C.A., Fu, R.R., O'Brien, D.P., Bland, M.T., Ammannito, E., De Sanctis, M.C., Bowling, T., Schenk, P., Scully, J.E.C., Buczkowski, D.L., Williams, D.A., Hiesinger, H., Russell, C.T., 2016. The missing large impact craters on Ceres. Nature Communications 7, 12257. `doi:10.1038/ncomms12257 <https://doi.org/10.1038/ncomms12257>`_
        .. [#o_brien_constraining_2014] O'Brien, D.P., Marchi, S., Morbidelli, A., Bottke, W.F., Schenk, P.M., Russell, C.T., Raymond, C.A., 2014. Constraining the cratering chronology of Vesta. Planetary and Space Science 103, 131-142. `doi:10.1016/j.pss.2014.05.013 <https://doi.org/10.1016/j.pss.2014.05.013>`_
        """
        if self._flux_multiplier is not None:
            return self._flux_multiplier
        if self.version == "Projectile" and self.target is not None:
            return float(self._FLUX_RATIOS.get(self.target.name, 1.0))
        return 1.0

    @flux_multiplier.setter
    def flux_multiplier(self, value: float | None) -> None:
        if value is None:
            self._flux_multiplier = None
            self._invalidate_model()
            return
        val = float(value)
        if val <= 0.0:
            raise ValueError("flux_multiplier must be positive")
        self._flux_multiplier = val
        self._invalidate_model()

    def _model_cache_key(self) -> tuple[str | None, float]:
        return (self._version, self.flux_multiplier)

    def _build_model(self) -> production_bindings.ProductionModel:
        """The Rust model of this version of the Neukum production function."""
        return production_bindings.ProductionModel.neukum(self.version, self.flux_multiplier)

    @property
    def sfd_tables(self) -> dict[str, list[float]]:
        """The polynomial coefficients of log10 N(>D) in log10 D (D in km) of each version, at 1 Gy."""
        return production_bindings.neukum_sfd_tables()

    @property
    def sfd_coef(self) -> list[float]:
        """The polynomial coefficients of the size distribution of this version."""
        return self.sfd_tables[self.version]

    @property
    def Clin(self) -> float:
        """The linear coefficient of the chronology function (N(1 km) per km² per Gy)."""
        return self._model_parameters["Clin"]

    @property
    def Cexp(self) -> float:
        """The exponential coefficient of the chronology function (N(1 km) per km²)."""
        return self._model_parameters["Cexp"]

    @property
    def tau(self) -> float:
        """The time constant of the exponential term of the chronology function (Gy)."""
        return self._model_parameters["tau"]

    @property
    def sfd_range(self) -> tuple[float, float]:
        """The range of diameters (m) over which the polynomial size distribution is valid; it is extrapolated outside it."""
        return self._model_parameters["sfd_range"]
