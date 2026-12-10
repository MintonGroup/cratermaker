"""Outer Solar System ecliptic-comet cratering production and chronology model (Zahnle et al., 2003)."""

from __future__ import annotations

from typing import Any

from cratermaker.bindings import production_bindings
from cratermaker.components.production import ModelProduction, Production
from cratermaker.components.target import Target
from cratermaker.constants import FloatLike
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import parameter


@Production.register("zahnle")
class ZahnleProduction(ModelProduction):
    r"""
    Outer Solar System ecliptic-comet projectile production and chronology model (Zahnle et al., 2003 [#zahnle_cratering_2003]_).

    Implements the piecewise power-law cumulative projectile size-frequency distributions
    (Cases A, B, and C; Eqs. 14–16 of Zahnle et al., 2003 [#zahnle_cratering_2003]_) scaled to each outer Solar System
    satellite and Kuiper Belt body via its relative ecliptic-comet impact probability
    :math:`P_{\mathrm{EC}}` (Table 1 of Zahnle et al., 2003 [#zahnle_cratering_2003]_).

    Case A is the default and recommended outer Solar System model: it reflects the shallow
    small-impactor slope (:math:`b = 1.0` for :math:`d < 1.5\text{ km}`) observed on Europa
    and Ganymede and subsequently confirmed at Pluto and Charon by New Horizons
    (Singer et al., 2019 [#singer_impact_2019]_).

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
    :math:`\tau_0 = 4560\text{ My}` (Holman & Wisdom, 1993 [#holman_dynamical_1993]_; Zahnle et al., 2003 [#zahnle_cratering_2003]_ Section 5),
    integrating analytically to:

    .. math::

        \Phi(t_{\mathrm{start}}, t_{\mathrm{end}}) = \tau_0 \ln\!\left(\frac{\tau_0 - t_{\mathrm{end}}}{\tau_0 - t_{\mathrm{start}}}\right).

    References
    ----------
    .. [#zahnle_cratering_2003] Zahnle, K., Schenk, P., Levison, H., Dones, L., 2003. Cratering rates in the outer Solar System. Icarus 163, 263-289. `doi:10.1016/S0019-1035(03)00048-4 <https://doi.org/10.1016/S0019-1035(03)00048-4>`_
    .. [#singer_impact_2019] Singer, K.N., McKinnon, W.B., Gladman, B., Greenstreet, S., Bierhaus, E.B., Stern, S.A., et al., 2019. Impact craters on Pluto and Charon indicate a deficit of small Kuiper belt objects. Science 363, 955-959. `doi:10.1126/science.aap8628 <https://doi.org/10.1126/science.aap8628>`_
    .. [#holman_dynamical_1993] Holman, M.J., Wisdom, J., 1993. Dynamical stability in the outer solar system and the delivery of short period comets. Astronomical Journal 105, 1987-1999. `doi:10.1086/116574 <https://doi.org/10.1086/116574>`_
    """

    # Table 1 of Zahnle et al. (2003): ecliptic comet impact probability relative to Jupiter, by body (in Rust:
    # production_bindings.zahnle_pec). Arrokoth is derived from Greenstreet et al. (2019) Table 1 (~2x Pluto's flux per
    # unit area).
    _PEC_CATALOGUE: dict[str, float] = production_bindings.zahnle_pec()

    def __init__(
        self,
        version: str | None = None,
        case: str = "A",
        chronology: str = "decay",
        chronology_mode: str | None = None,
        nj_15: FloatLike | None = None,
        target: Target | str | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        r"""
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
            Present-day annual impact rate on Jupiter of comets with :math:`d > 1.5\text{ km}`
            (in :math:`\text{yr}^{-1}`). Default is ``0.005`` (Zahnle et al., 2003).
        target : Target | str | None, optional
            Target body used to resolve the default ``version`` and surface area :math:`4\pi R_s^2`.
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
        object.__setattr__(self, "_case", None)
        object.__setattr__(self, "_chronology_mode", None)
        object.__setattr__(self, "_nj_15", None)

        if target is None and version is not None and version in self._PEC_CATALOGUE:
            target = version
        target_obj = target if isinstance(target, Target) else Target.maker(target or "Europa", **kwargs)

        if version is None:
            version = target_obj.name if target_obj.name in self._PEC_CATALOGUE else "Europa"

        if chronology_mode is not None:
            chronology = chronology_mode
        if nj_15 is None:
            nj_15 = float(production_bindings.ZAHNLE_DEFAULT_NJ15)

        object.__setattr__(self, "_generator_type", "projectile")
        self.version = version
        self.case = case
        self.chronology_mode = chronology
        self.nj_15 = nj_15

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
        str_repr += f"Version: {self.version} (P_EC={self.p_ec:.2e})\n"
        str_repr += f"Case: {self.case}\n"
        str_repr += f"Chronology: {self.chronology_mode}\n"
        return str_repr

    @property
    def valid_versions(self) -> list[str]:
        """Valid target body names supported by the Zahnle et al. (2003) [#zahnle_cratering_2003]_ catalogue."""
        return list(self._PEC_CATALOGUE.keys())

    @property
    def p_ec(self) -> float:
        r"""Relative ecliptic-comet impact probability :math:`P_{\mathrm{EC}}` with respect to Jupiter."""
        return self._PEC_CATALOGUE[self.version]

    @parameter
    def version(self) -> str:
        """Target body name in the Zahnle et al. (2003) [#zahnle_cratering_2003]_ Table 1 catalogue."""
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
        self._invalidate_model()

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
        self._invalidate_model()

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
        self._invalidate_model()

    @parameter
    def nj_15(self) -> float:
        r"""Present-day Jupiter impact rate for :math:`d > 1.5\text{ km}` comets (:math:`\text{yr}^{-1}`)."""
        return self._nj_15

    @nj_15.setter
    def nj_15(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or float(value) <= 0.0:
            raise ValueError("nj_15 must be a positive float")
        self._nj_15 = float(value)
        self._invalidate_model()

    def _model_cache_key(self) -> tuple[str | None, str | None, str | None, float | None, float | None]:
        tgt = getattr(self, "_target", None)
        return (self._version, self._case, self._chronology_mode, self._nj_15, None if tgt is None else tgt._radius)

    def _build_model(self) -> production_bindings.ProductionModel:
        """The Rust model: the comet size distribution of this case, scaled to this body, at a decaying or constant impact rate."""
        return production_bindings.ProductionModel.zahnle(
            self.version, self.case, self.chronology_mode == "decay", self.nj_15, float(self.target.radius)
        )
