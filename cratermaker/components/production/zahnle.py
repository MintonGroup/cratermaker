"""Outer Solar System ecliptic-comet cratering production and chronology model (Zahnle et al., 2003)."""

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


@Production.register("zahnle")
class ZahnleProduction(Production):
    r"""
    Outer Solar System ecliptic-comet projectile production and chronology model (Zahnle et al., 2003 [#zahnle_z03]_).

    Implements the piecewise power-law cumulative projectile size-frequency distributions
    (Cases A, B, and C; Eqs. 14–16 of Zahnle et al., 2003 [#zahnle_z03]_) scaled to each outer Solar System
    satellite and Kuiper Belt body via its relative ecliptic-comet impact probability
    :math:`P_{\mathrm{EC}}` (Table 1 of Zahnle et al., 2003 [#zahnle_z03]_).

    Case A is the default and recommended outer Solar System model: it reflects the shallow
    small-impactor slope (:math:`b = 1.0` for :math:`d < 1.5\text{ km}`) observed on Europa
    and Ganymede and subsequently confirmed at Pluto and Charon by New Horizons
    (Singer et al., 2019 [#zahnle_s19]_).

    Notes
    -----
    The cumulative annual impact rate on Jupiter for Case A (Eq. 14), calibrated to
    :math:`\dot{N}_J(d > 1.5\text{ km}) = 0.005\text{ yr}^{-1}`, is:

    .. math::

        \dot{N}_A(>d) = \dot{N}_J(>1.5\text{ km}) \times \begin{cases}
            (d / 1.5)^{-1.0} & d < 1.5\text{ km} \\
            (d / 1.5)^{-1.7} & 1.5 \le d < 5\text{ km} \\
            0.129\,(d / 5)^{-2.5} & 5 \le d < 30\text{ km} \\
            0.00146\,(d / 30)^{-3.2} & d \ge 30\text{ km}
        \end{cases}

    For a target body of radius :math:`R_s` and relative ecliptic-comet impact probability
    :math:`P_{\mathrm{EC}}`, the global cumulative projectile flux per :math:`\text{m}^2` per My is:

    .. math::

        N_p(>d, 1\text{ My}) = \frac{P_{\mathrm{EC}}\,\dot{N}(>d)\times 10^6}{4\pi R_s^2}.

    With ``chronology="decay"`` (default), the impact flux declines as :math:`\tau^{-1}` from
    :math:`\tau_0 = 4560\text{ My}` (Holman & Wisdom, 1993 [#zahnle_h93]_; Zahnle et al., 2003 [#zahnle_z03]_ Section 5),
    integrating analytically to:

    .. math::

        \Phi(t_{\mathrm{start}}, t_{\mathrm{end}}) = \tau_0 \ln\!\left(\frac{\tau_0 - t_{\mathrm{end}}}{\tau_0 - t_{\mathrm{start}}}\right).

    References
    ----------
    .. [#zahnle_z03] Zahnle, K., Schenk, P., Levison, H., Dones, L., 2003. Cratering rates in the outer Solar System. Icarus 163, 263-289. `doi:10.1016/S0019-1035(03)00048-4 <https://doi.org/10.1016/S0019-1035(03)00048-4>`_
    .. [#zahnle_s19] Singer, K.N., McKinnon, W.B., Gladman, B., Greenstreet, S., Bierhaus, E.B., Stern, S.A., et al., 2019. Impact craters on Pluto and Charon indicate a deficit of small Kuiper belt objects. Science 363, 955-959. `doi:10.1126/science.aap8628 <https://doi.org/10.1126/science.aap8628>`_
    .. [#zahnle_h93] Holman, M.J., Wisdom, J., 1993. Dynamical stability in the outer solar system and the delivery of short period comets. Astronomical Journal 105, 1987-1999. `doi:10.1086/116574 <https://doi.org/10.1086/116574>`_
    """

    # Table 1 of Zahnle et al. (2003): ecliptic comet impact probability relative to Jupiter.
    # Arrokoth is derived from Greenstreet et al. (2019) Table 1 (~2x Pluto's flux per unit area).
    _PEC_CATALOGUE: dict[str, float] = {
        # Jovian system
        "Metis": 2.8e-7,
        "Amalthea": 7.7e-7,
        "Thebe": 2.9e-8,
        "Io": 1.4e-4,
        "Europa": 6.6e-5,
        "Ganymede": 1.2e-4,
        "Callisto": 6.1e-5,
        "Himalia": 1.4e-8,
        # Saturnian system
        "Prometheus": 1.7e-7,
        "Pandora": 1.0e-7,
        "Epimetheus": 1.8e-7,
        "Janus": 4.5e-7,
        "Mimas": 1.7e-6,
        "Enceladus": 2.2e-6,
        "Tethys": 7.9e-6,
        "Telesto": 3.5e-9,
        "Calypso": 3.5e-9,
        "Dione": 7.1e-6,
        "Helene": 5.8e-9,
        "Rhea": 9.6e-6,
        "Titan": 5.4e-5,
        "Hyperion": 1.0e-7,
        "Iapetus": 1.4e-6,
        "Phoebe": 8.7e-9,
        # Uranian system
        "Cordelia": 3.3e-8,
        "Ophelia": 4.2e-8,
        "Bianca": 8.2e-8,
        "Cressida": 1.6e-7,
        "Desdemona": 1.2e-7,
        "Juliet": 3.0e-7,
        "Portia": 4.7e-7,
        "Rosalind": 1.3e-7,
        "Belinda": 1.4e-7,
        "Puck": 6.6e-7,
        "Miranda": 5.2e-6,
        "Ariel": 2.1e-5,
        "Umbriel": 1.6e-5,
        "Titania": 1.8e-5,
        "Oberon": 1.3e-5,
        # Neptunian system
        "Naiad": 2.0e-7,
        "Thalassa": 3.8e-7,
        "Despina": 1.2e-6,
        "Galatea": 1.2e-6,
        "Larissa": 1.6e-6,
        "Proteus": 4.8e-6,
        "Triton": 7.5e-5,
        "Nereid": 1.2e-7,
        # Kuiper Belt
        "Pluto": 2.0e-4,
        "Charon": 3.2e-5,
        "Arrokoth": 2.36e-8,
    }

    _SOLAR_SYSTEM_AGE_MY: float = 4560.0
    _MIN_TAU_MY: float = 10.0

    def __init__(
        self,
        version: str | None = None,
        case: str = "A",
        chronology: str = "decay",
        nj_15: FloatLike = 0.005,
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
        version : str, optional
            Outer Solar System body name from Table 1 of Zahnle et al. (2003). Defaults to
            ``target.name`` if ``target`` is in the catalogue, otherwise ``"Europa"``.
        case : {"A", "B", "C"}, optional
            Comet size-frequency distribution case from Eqs. 14–16 of Zahnle et al. (2003).
            ``"A"`` (default) is the shallow Jovian/Pluto-Charon SFD; ``"B"`` is the steeper
            Triton SFD; ``"C"`` is a fully collisional Kuiper Belt SFD.
        chronology : {"decay", "constant"}, optional
            Time evolution of the impact rate. ``"decay"`` (default) applies the :math:`t^{-1}`
            decline from 4.56 Ga (Holman & Wisdom, 1993; Zahnle et al., 2003 Section 5);
            ``"constant"`` uses a constant present-day impact rate.
        nj_15 : float, optional
            Present-day annual impact rate on Jupiter of comets with :math:`d > 1.5\\text{ km}`
            (in :math:`\\text{yr}^{-1}`). Default is ``0.005`` (Zahnle et al., 2003).
        target : Target | str | None, optional
            Target body used to resolve the default ``version`` and surface area :math:`4\\pi R_s^2`.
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
        object.__setattr__(self, "_case", None)
        object.__setattr__(self, "_chronology_mode", None)
        object.__setattr__(self, "_nj_15", None)

        if target is None and version is not None and version in self._PEC_CATALOGUE:
            target = version
        target_obj = target if isinstance(target, Target) else Target.maker(target or "Europa", **kwargs)

        if version is None:
            version = target_obj.name if target_obj.name in self._PEC_CATALOGUE else "Europa"

        super().__init__(
            target=target_obj,
            rng=rng,
            rng_seed=rng_seed,
            rng_state=rng_state,
            **kwargs,
        )
        self.generator_type = "projectile"
        self.version = version
        self.case = case
        self.chronology_mode = chronology
        self.nj_15 = nj_15

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += f"Version: {self.version} (P_EC={self.p_ec:.2e})\n"
        str_repr += f"Case: {self.case}\n"
        str_repr += f"Chronology: {self.chronology_mode}\n"
        return str_repr

    @property
    def valid_versions(self) -> list[str]:
        """Valid target body names supported by the Zahnle et al. (2003) catalogue."""
        return list(self._PEC_CATALOGUE.keys())

    @property
    def p_ec(self) -> float:
        """Relative ecliptic-comet impact probability :math:`P_{\\mathrm{EC}}` with respect to Jupiter."""
        return self._PEC_CATALOGUE[self.version]

    @parameter
    def version(self) -> str:
        """Target body name in the Zahnle et al. (2003) Table 1 catalogue."""
        return self._version

    @version.setter
    def version(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("version must be a string")
        lookup = {k.lower(): k for k in self._PEC_CATALOGUE}
        key = value.lower()
        if key not in lookup:
            raise ValueError(f"Unknown ZahnleProduction version {value!r}. Valid versions: {self.valid_versions}")
        self._version = lookup[key]

    @parameter
    def case(self) -> str:
        """Impactor SFD case (``"A"``, ``"B"``, or ``"C"``)."""
        return self._case

    @case.setter
    def case(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("case must be a string")
        upper = value.upper()
        if upper not in ("A", "B", "C"):
            raise ValueError(f"case must be 'A', 'B', or 'C', got {value!r}")
        self._case = upper

    @parameter
    def chronology_mode(self) -> str:
        """Time-dependence mode (``"decay"`` or ``"constant"``)."""
        return self._chronology_mode

    @chronology_mode.setter
    def chronology_mode(self, value: str) -> None:
        if not isinstance(value, str):
            raise TypeError("chronology must be a string")
        low = value.lower()
        if low not in ("decay", "constant"):
            raise ValueError(f"chronology must be 'decay' or 'constant', got {value!r}")
        self._chronology_mode = low

    @parameter
    def nj_15(self) -> float:
        """Present-day Jupiter impact rate for :math:`d > 1.5\\text{ km}` comets (:math:`\\text{yr}^{-1}`)."""
        return self._nj_15

    @nj_15.setter
    def nj_15(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or float(value) <= 0.0:
            raise ValueError("nj_15 must be a positive float")
        self._nj_15 = float(value)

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
        nj = self.nj_15

        if self.case == "A":
            # Zahnle et al. (2003) Eq. 14
            c5 = (1.5 / 5.0) ** 1.7
            c30 = c5 * (5.0 / 30.0) ** 2.5
            rate_j = np.where(
                d_km < 1.5,
                nj * (d_km / 1.5) ** (-1.0),
                np.where(
                    d_km < 5.0,
                    nj * (d_km / 1.5) ** (-1.7),
                    np.where(
                        d_km < 30.0,
                        nj * c5 * (d_km / 5.0) ** (-2.5),
                        nj * c30 * (d_km / 30.0) ** (-3.2),
                    ),
                ),
            )
        elif self.case == "B":
            # Zahnle et al. (2003) Eq. 15
            c15 = (5.0 / 1.5) ** 0.8
            c5 = (1.5 / 5.0) ** 1.7
            c30 = c5 * (5.0 / 30.0) ** 2.5
            rate_j = np.where(
                d_km < 1.5,
                nj * c15 * (d_km / 1.5) ** (-1.7),
                np.where(
                    d_km < 30.0,
                    nj * c5 * (d_km / 5.0) ** (-2.5),
                    nj * c30 * (d_km / 30.0) ** (-3.2),
                ),
            )
        else:
            # Case C: Zahnle et al. (2003) Eq. 16
            c30 = (1.5 / 5.0) ** 1.7 * (5.0 / 30.0) ** 2.5
            c63 = c30 * (30.0 / 6.3) ** 3.2
            rate_j = np.where(
                d_km < 6.3,
                nj * c63 * (d_km / 6.3) ** (-2.5),
                nj * c30 * (d_km / 30.0) ** (-3.2),
            )

        area_m2 = 4.0 * math.pi * float(self.target.radius) ** 2
        flux_per_m2_per_my = (self.p_ec * rate_j * 1.0e6) / area_m2
        if is_scalar:
            return float(flux_per_m2_per_my)
        return flux_per_m2_per_my
