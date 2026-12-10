"""Kuiper Belt knee-and-elbow projectile production model (Singer et al., 2019; Greenstreet et al., 2019)."""

from __future__ import annotations

from typing import Any

from cratermaker.bindings import production_bindings
from cratermaker.components.production import ModelProduction, Production
from cratermaker.components.target import Target
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import parameter


@Production.register("kuiperbelt")
class KuiperBeltProduction(ModelProduction):
    r"""
    Kuiper Belt knee-and-elbow projectile production model (Singer et al., 2019 [#singer_impact_2019]_; Greenstreet et al., 2019 [#greenstreet_crater_2019]_).

    Implements the New Horizons Kuiper Belt impactor size-frequency distribution inferred from
    crater counts on Pluto and Charon (Robbins et al., 2017 [#robbins_craters_2017]_; Singer et al., 2019 [#singer_impact_2019]_) and applied
    to Arrokoth (2014 MU69) by Greenstreet et al. (2019) [#greenstreet_crater_2019]_.

    Notes
    -----
    The cumulative projectile size-frequency distribution :math:`N(>d) \propto d^{-5\alpha}` has
    two slope transitions:

    - **Knee** at :math:`d = 100\text{ km}` (:math:`H_g \approx 9.16`): steep slope
      :math:`\alpha = 0.8` (:math:`b = 4.0`) above the knee rolling to :math:`\alpha = 0.4`
      (:math:`b = 2.0`) below it.
    - **Elbow** at :math:`d = 2\text{ km}` (:math:`H_g \approx 17.5`): rolling to a shallow
      slope :math:`\alpha = 0.15` (:math:`b = 0.75`, differential slope :math:`q = -1.75`)
      below 2 km.

    Impact fluxes at the elbow (:math:`d \ge 2\text{ km}`) per :math:`\text{m}^2` per My are
    calibrated to Greenstreet et al. (2019) [#greenstreet_crater_2019]_ Table 1 (Arrokoth: :math:`0.017\text{ Gyr}^{-1}` on
    an effective :math:`10\text{ km}` sphere, ~2× Pluto's flux per unit area) and Charon
    (16% of Pluto's total impact rate scaled by surface area).

    References
    ----------
    .. [#singer_impact_2019] Singer, K.N., McKinnon, W.B., Gladman, B., Greenstreet, S., Bierhaus, E.B., Stern, S.A., et al., 2019. Impact craters on Pluto and Charon indicate a deficit of small Kuiper belt objects. Science 363, 955-959. `doi:10.1126/science.aap8628 <https://doi.org/10.1126/science.aap8628>`_
    .. [#greenstreet_crater_2019] Greenstreet, S., Gladman, B., McKinnon, W.B., Kavelaars, J.J., Singer, K.N., 2019. Crater Density Predictions for New Horizons Flyby Target 2014 MU69. The Astrophysical Journal Letters 872, L5. `doi:10.3847/2041-8213/ab01db <https://doi.org/10.3847/2041-8213/ab01db>`_
    .. [#robbins_craters_2017] Robbins, S.J., Singer, K.N., Bray, V.J., Schenk, P., Lauer, T.R., Weaver, H.A., et al., 2017. Craters of the Pluto-Charon system. Icarus 287, 187-206. `doi:10.1016/j.icarus.2016.09.027 <https://doi.org/10.1016/j.icarus.2016.09.027>`_
    """

    # Cumulative flux of d >= 2 km projectiles per m^2 per My, by body (in Rust: production_bindings.kuiper_belt_elbow_fluxes):
    # Arrokoth: 0.017 / Gyr / (4*pi*(10e3)^2 m^2) * 1e-3 Gyr/My = 1.3528e-14 m^-2 My^-1
    # Pluto: ~0.5x Arrokoth flux per unit area (Greenstreet et al., 2019 Section 3.3)
    # Charon: 0.16 * (R_Pluto / R_Charon)^2 * Pluto flux per unit area
    _ELBOW_FLUX_PER_M2_PER_MY: dict[str, float] = production_bindings.kuiper_belt_elbow_fluxes()

    def __init__(
        self,
        version: str | None = None,
        chronology: str = "constant",
        chronology_mode: str | None = None,
        target: Target | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        version : {"Pluto", "Charon", "Arrokoth"}, optional
            Target Kuiper Belt body. Defaults to ``target.name`` if supported, else ``"Pluto"``.
        chronology : {"constant", "decay"}, optional
            Time evolution of the impact rate. ``"constant"`` (default, matching Greenstreet et al.,
            2019 over the last 4 Gyr) or ``"decay"`` (:math:`t^{-1}` decline from 4.56 Ga).
        target : Target | str | None, optional
            Target body associated with this production model.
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
        object.__setattr__(self, "_chronology_mode", None)

        if target is None and version is not None and version in self._ELBOW_FLUX_PER_M2_PER_MY:
            target = version
        target_obj = target if isinstance(target, Target) else Target.maker(target or "Pluto", **kwargs)
        if version is None:
            version = target_obj.name if target_obj.name in self._ELBOW_FLUX_PER_M2_PER_MY else "Pluto"

        if chronology_mode is not None:
            chronology = chronology_mode

        object.__setattr__(self, "_generator_type", "projectile")
        self.version = version
        self.chronology_mode = chronology

        super().__init__(
            target=target_obj,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )
        self.generator_type = "projectile"

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Version: {self.version}\n"
        str_repr += f"Chronology: {self.chronology_mode}\n"
        return str_repr

    @property
    def valid_versions(self) -> list[str]:
        """Valid target body names supported by the Kuiper Belt knee-and-elbow model."""
        return list(self._ELBOW_FLUX_PER_M2_PER_MY.keys())

    @parameter
    def version(self) -> str:
        """Target Kuiper Belt body name (``"Pluto"``, ``"Charon"``, or ``"Arrokoth"``)."""
        return self._version

    @version.setter
    def version(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("version must be a string")
        lookup = {k.lower(): k for k in self._ELBOW_FLUX_PER_M2_PER_MY}
        key = value.lower()
        if key not in lookup:
            raise ValueError(f"Unknown KuiperBeltProduction version {value!r}. Valid versions: {self.valid_versions}")
        self._version = lookup[key]
        self._invalidate_model()

    @parameter
    def chronology_mode(self) -> str:
        """Time-dependence mode (``"constant"`` or ``"decay"``)."""
        return self._chronology_mode

    @chronology_mode.setter
    def chronology_mode(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("chronology must be a string")
        low = value.lower()
        if low not in ("constant", "decay"):
            raise ValueError(f"chronology must be 'constant' or 'decay', got {value!r}")
        self._chronology_mode = low
        self._invalidate_model()

    def _model_cache_key(self) -> tuple[str | None, str | None]:
        return (self._version, self._chronology_mode)

    def _build_model(self) -> production_bindings.ProductionModel:
        """The Rust model: the knee-and-elbow size distribution of this body, at a constant or decaying impact rate."""
        return production_bindings.ProductionModel.kuiper_belt(self.version, self.chronology_mode == "decay")
