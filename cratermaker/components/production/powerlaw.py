from typing import Any

from cratermaker.bindings import production_bindings
from cratermaker.components.production import ModelProduction, Production
from cratermaker.constants import FloatLike
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import parameter


@Production.register("powerlaw")
class PowerLawProduction(ModelProduction):
    """
    An operations class for computing the production function for craters and projectiles.

    This impliments a very simple power law production function that can be used as either a crater or projectile production function. The production function is defined as the cumulative number of craters greater than a given diameter per unit m² surface area.

    """

    def __init__(
        self,
        generator_type: str = "crater",
        N1_coef: FloatLike | None = None,
        slope: FloatLike | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        generator_type : str, optional
            The type of generator to use. This can be either "crater" or "projectile". Default is "crater".
        N1_coef : float, optional
            The coefficient for the power law production function (value of N>1 m diameter per 1 My per m²).
            Default is 5.429e-3 (lunar craters) or 7.989e-7 (lunar projectiles) based on fits to the NPF on the Moon.
        slope : float, optional
            The slope of the power law production function.
            Default is -3.155 (lunar craters) or -2.634 (lunar projectiles) based on fits to the NPF on the Moon.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        object.__setattr__(self, "_valid_generator_types", ["crater", "projectile"])
        self.generator_type = generator_type

        # Default values from Rust matching fits to the lunar NPF
        default_N1_coef = {
            "crater": float(production_bindings.DEFAULT_POWERLAW_CRATER_N1),
            "projectile": float(production_bindings.DEFAULT_POWERLAW_PROJ_N1),
        }
        default_slope = {
            "crater": float(production_bindings.DEFAULT_POWERLAW_CRATER_SLOPE),
            "projectile": float(production_bindings.DEFAULT_POWERLAW_PROJ_SLOPE),
        }

        if N1_coef is None:
            object.__setattr__(self, "_N1_coef", default_N1_coef[self.generator_type])
        else:
            self.N1_coef = N1_coef

        if slope is None:
            object.__setattr__(self, "_slope", default_slope[self.generator_type])
        else:
            self.slope = slope

        super().__init__(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"N1 Coefficient: {self.N1_coef:.2e}\n"
        str_repr += f"Slope: {self.slope:.3f}\n"
        return str_repr

    def _model_cache_key(self) -> tuple[float, float, str]:
        return (self._N1_coef, self._slope, self._generator_type)

    def _build_model(self) -> production_bindings.ProductionModel:
        """The Rust model: N(>D) = N1_coef * D**slope per m² per My, at a constant impact rate."""
        return production_bindings.ProductionModel.power_law(
            float(self.N1_coef), float(self.slope), self.generator_type == "projectile"
        )

    @parameter
    def N1_coef(self) -> float:
        """The N1 coefficient of the power law production function (N>1 m per My per m²)."""
        return self._N1_coef

    @N1_coef.setter
    def N1_coef(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("N1_coef must be a numeric value (float or int)")
        if value < 0:
            raise ValueError("N1_coef must be positive")
        self._N1_coef = float(value)
        self._invalidate_model()

    @parameter
    def slope(self) -> float:
        """The slope of the power law production function."""
        return self._slope

    @slope.setter
    def slope(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("slope must be a numeric value (float or int)")
        val = float(value)
        if val > 0.0:
            val = -val
        self._slope = val
        self._invalidate_model()
