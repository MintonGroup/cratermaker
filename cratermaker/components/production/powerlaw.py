from typing import Any

from cratermaker.bindings import production_bindings
from cratermaker.components.production import ModelProduction, Production
from cratermaker.constants import FloatLike
from cratermaker.core.rng import Rng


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

        # Default values that are approximately equal to the NPF for the Moon
        default_N1_coef = {"crater": 5.429e-3, "projectile": 7.989e-7}

        default_slope = {"crater": -3.155, "projectile": -2.634}

        # Set the power law parameters for the production function along with defaults
        if N1_coef is None:
            N1_coef = default_N1_coef[self.generator_type]

        if not isinstance(N1_coef, FloatLike):
            raise TypeError("N1_coef must be a float")
        if N1_coef < 0.0:
            raise ValueError("N1_coef must be positive")
        self.N1_coef = N1_coef

        # Set the power law exponent for the production function along with defaults
        if slope is None:
            slope = default_slope[self.generator_type]

        if not isinstance(slope, FloatLike):
            raise TypeError("slope must be a float")
        elif slope > 0.0:  # Slope must be negative, but convention in the field is mixed. So we flip the sign if it is positive.
            slope *= -1
        self.slope = slope

        super().__init__(rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"N1 Coefficient: {self.N1_coef:.2e}\n"
        str_repr += f"Slope: {self.slope:.3f}\n"
        return str_repr

    @property
    def _model(self) -> production_bindings.ProductionModel:
        """The Rust model: N(>D) = N1_coef * D**slope per m² per My, at a constant impact rate."""
        return production_bindings.ProductionModel.power_law(
            float(self.N1_coef), float(self.slope), self.generator_type == "projectile"
        )

    @property
    def N1_coef(self):
        """The N1 coefficient of the power law production function (N>1 m per My per m²)."""
        return self._N1_coef

    @N1_coef.setter
    def N1_coef(self, value):
        if not isinstance(value, FloatLike):
            raise TypeError("N1_coef must be a numeric value (float or int)")
        if value < 0:
            raise ValueError("N1_coef must be positive")
        self._N1_coef = value

    @property
    def slope(self):
        """The slope of the power law production function."""
        return self._slope

    @slope.setter
    def slope(self, value):
        if not isinstance(value, FloatLike):
            raise TypeError("slope must be a numeric value (float or int)")
        self._slope = value
