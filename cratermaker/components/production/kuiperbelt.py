"""Kuiper Belt knee-and-elbow projectile production model (Singer et al., 2019; Greenstreet et al., 2019)."""

from __future__ import annotations

import math
from typing import Any

import numpy as np
from numpy.random import Generator
from numpy.typing import ArrayLike

from cratermaker.components.production import Production
from cratermaker.components.target import Target
from cratermaker.constants import FloatLike
from cratermaker.utils.general_utils import parameter


@Production.register("kuiperbelt")
class KuiperBeltProduction(Production):
    r"""
    Kuiper Belt knee-and-elbow projectile production model (Singer et al., 2019 [#kb_s19]_; Greenstreet et al., 2019 [#kb_g19]_).

    Implements the New Horizons Kuiper Belt impactor size-frequency distribution inferred from
    crater counts on Pluto and Charon (Robbins et al., 2017 [#kb_r17]_; Singer et al., 2019 [#kb_s19]_) and applied
    to Arrokoth (2014 MU69) by Greenstreet et al. (2019) [#kb_g19]_.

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
    calibrated to Greenstreet et al. (2019) [#kb_g19]_ Table 1 (Arrokoth: :math:`0.017\text{ Gyr}^{-1}` on
    an effective :math:`10\text{ km}` sphere, ~2× Pluto's flux per unit area) and Charon
    (16% of Pluto's total impact rate scaled by surface area).

    References
    ----------
    .. [#kb_s19] Singer, K.N., McKinnon, W.B., Gladman, B., Greenstreet, S., Bierhaus, E.B., Stern, S.A., et al., 2019. Impact craters on Pluto and Charon indicate a deficit of small Kuiper belt objects. Science 363, 955-959. `doi:10.1126/science.aap8628 <https://doi.org/10.1126/science.aap8628>`_
    .. [#kb_g19] Greenstreet, S., Gladman, B., McKinnon, W.B., Kavelaars, J.J., Singer, K.N., 2019. Crater Density Predictions for New Horizons Flyby Target 2014 MU69. The Astrophysical Journal Letters 872, L5. `doi:10.3847/2041-8213/ab01db <https://doi.org/10.3847/2041-8213/ab01db>`_
    .. [#kb_r17] Robbins, S.J., Singer, K.N., Bray, V.J., Schenk, P., Lauer, T.R., Weaver, H.A., et al., 2017. Craters of the Pluto-Charon system. Icarus 287, 187-206. `doi:10.1016/j.icarus.2016.09.027 <https://doi.org/10.1016/j.icarus.2016.09.027>`_
    """

    # Cumulative flux of d >= 2 km projectiles per m^2 per My:
    # Arrokoth: 0.017 / Gyr / (4*pi*(10e3)^2 m^2) * 1e-3 Gyr/My = 1.3528e-14 m^-2 My^-1
    # Pluto: ~0.5x Arrokoth flux per unit area (Greenstreet et al., 2019 Section 3.3)
    # Charon: 0.16 * (R_Pluto / R_Charon)^2 * Pluto flux per unit area
    _ELBOW_FLUX_PER_M2_PER_MY: dict[str, float] = {
        "Arrokoth": 0.017e-3 / (4.0 * math.pi * (10.0e3) ** 2),
        "Pluto": 0.5 * (0.017e-3 / (4.0 * math.pi * (10.0e3) ** 2)),
        "Charon": 0.16 * ((1188.3 / 606.0) ** 2) * 0.5 * (0.017e-3 / (4.0 * math.pi * (10.0e3) ** 2)),
    }

    _SOLAR_SYSTEM_AGE_MY: float = 4560.0
    _MIN_TAU_MY: float = 10.0

    def __init__(
        self,
        version: str | None = None,
        chronology: str = "constant",
        target: Target | str | None = None,
        rng: Generator | None = None,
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
        rng : numpy.random.Generator | None
            |rng|
        rng_seed : Any type allowed by the rng_seed argument of numpy.random.Generator, optional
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

        super().__init__(
            target=target_obj,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )
        self.generator_type = "projectile"
        self.version = version
        self.chronology_mode = chronology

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

    def _chronology(
        self,
        time_start: FloatLike | ArrayLike,
        time_end: FloatLike | ArrayLike,
        **kwargs: Any,
    ) -> FloatLike | ArrayLike:
        """
        Compute the time-integrated impact flux factor relative to 1 My at present day.

        Parameters
        ----------
        time_start : FloatLike or ArrayLike
            Starting age in My before present.
        time_end : FloatLike or ArrayLike
            Ending age in My before present.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or ArrayLike
            Equivalent duration in My at the present-day impact rate.
        """
        if self.chronology_mode == "constant":
            return time_start - time_end
        tau0 = self._SOLAR_SYSTEM_AGE_MY
        tau_start = np.maximum(tau0 - np.asarray(time_start, dtype=np.float64), self._MIN_TAU_MY)
        tau_end = np.maximum(tau0 - np.asarray(time_end, dtype=np.float64), self._MIN_TAU_MY)
        res = tau0 * np.log(tau_end / tau_start)
        if np.ndim(time_start) == 0 and np.ndim(time_end) == 0:
            return float(res)
        return res

    def _csfd(self, diameter: FloatLike | ArrayLike, **kwargs: Any) -> FloatLike | ArrayLike:
        """
        Cumulative projectile size-frequency distribution per m² per My at present day.

        Parameters
        ----------
        diameter : FloatLike or ArrayLike
            Projectile diameter(s) in meters.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        FloatLike or ArrayLike
            Cumulative number of projectiles larger than ``diameter`` per m² per My.
        """
        is_scalar = np.ndim(diameter) == 0
        d_km = np.asarray(diameter, dtype=np.float64) * 1.0e-3
        n_elbow = self._ELBOW_FLUX_PER_M2_PER_MY[self.version]
        # Continuous piecewise power law: b = 5*alpha -> 0.75 (d <= 2 km), 2.0 (2 < d <= 100 km), 4.0 (d > 100 km)
        n_knee = n_elbow * (100.0 / 2.0) ** (-2.0)
        flux = np.where(
            d_km <= 2.0,
            n_elbow * (d_km / 2.0) ** (-0.75),
            np.where(
                d_km <= 100.0,
                n_elbow * (d_km / 2.0) ** (-2.0),
                n_knee * (d_km / 100.0) ** (-4.0),
            ),
        )
        if is_scalar:
            return float(flux)
        return flux
