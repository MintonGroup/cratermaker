import math
from typing import Any

from cratermaker.components.counting import Counting
from cratermaker.components.crater import Crater
from cratermaker.components.morphology.basicmoon import (
    _FLOOR_ELEVATION_PARAMS,
    _RIM_HEIGHT_PARAMS,
    _nominal_nonsimple_relief,
)
from cratermaker.constants import _VSMALL

# Diameter boundaries (m) matching BasicMoonMorphology and MonteCarloScaling:
# - Below _D_SIMPLE_MIN (114.29 m), simple craters are extrapolated by geometric similarity.
# - _DTR (14.4 km) is the lunar nominal simple-to-transitional transition diameter.
# - Above _D_BASIN_MAX (650 km), multiring basin scarps and post-relaxation ejecta reach geometric similarity.
_D_SIMPLE_MIN = 114.29288745466218
_DTR = 14.4e3
_D_BASIN_MAX = 650.0e3

# Empirically calibrated diffusive depth-decay parameters from `calibrate_degradation_measurement`
# for d/d_orig = (a / (K/r² + a))^p0 across simple, transitional, complex, peak-ring, and multiring craters.
_P0 = 3.87700720632987
_S0 = 0.2785880932972645
_S1 = 0.01207922600990713
_C0 = _S0 + _S1 * math.log(_DTR)
_C1 = 0.03732874552063362
_C2 = -0.01269710944722264

# Human recognition depth-to-diameter threshold for simple craters from Minton et al. (2019), Section 2.1,
# and the matching fractional relief retention at the simple-to-complex transition diameter _DTR.
_D_OVER_D_CUTOFF = 0.050
_F_COMPLEX_NOM = 0.2415327617097971


def _nominal_simple_d_over_D(diameter: float) -> float:
    """Nominal initial depth-to-diameter ratio of a lunar simple crater of `diameter` (m)."""
    fc = _FLOOR_ELEVATION_PARAMS["simple"]["coefficients"]
    rc = _RIM_HEIGHT_PARAMS["simple"]["coefficients"]
    dc = min(max(diameter, _FLOOR_ELEVATION_PARAMS["simple"]["x_min"]), _FLOOR_ELEVATION_PARAMS["simple"]["x_max"])
    lx = math.log(dc)
    floor_depth = math.exp(fc[0] + fc[1] * lx + fc[2] * lx * lx) * (diameter / dc)
    dc_r = min(max(diameter, _RIM_HEIGHT_PARAMS["simple"]["x_min"]), _RIM_HEIGHT_PARAMS["simple"]["x_max"])
    lx_r = math.log(dc_r)
    rim_height = math.exp(rc[0] + rc[1] * lx_r + rc[2] * lx_r * lx_r) * (diameter / dc_r)
    return (rim_height + floor_depth) / max(diameter, _VSMALL)


@Counting.register("depthcount")
class DepthCount(Counting):
    """
    A crater counting model that uses crater depth-to-diameter ratios as a proxy for diffusive degradation state and evaluates crater visibility following Minton et al. (2019) [#]_.

    Parameters
    ----------
    surface : Surface | LocalSurface
        The surface or local surface view to be counted.
    **kwargs : Any
        |kwargs|

    References
    ----------
    .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
    """

    def __init__(self, surface, **kwargs: Any):
        super().__init__(surface=surface, **kwargs)

    @staticmethod
    def _is_simple(crater: Crater) -> bool:
        mtype = crater.morphology_type
        if mtype is not None and mtype != "UNKNOWN":
            return mtype == "simple"
        return crater.measured_diameter < _DTR

    @classmethod
    def _a_and_p(cls, crater: Crater) -> tuple[float, float]:
        diameter = max(float(crater.measured_diameter), _VSMALL)
        if cls._is_simple(crater):
            dc = min(max(diameter, _D_SIMPLE_MIN), _DTR)
            a = _S0 + _S1 * math.log(dc)
        else:
            dc = min(max(diameter, _DTR), _D_BASIN_MAX)
            lx = math.log(dc / _DTR)
            a = _C0 + _C1 * lx + _C2 * lx * lx
        return a, _P0

    @classmethod
    def _initial_d_over_D(cls, crater: Crater) -> float:
        d_over_D = getattr(crater, "depth_to_diameter", None)
        if d_over_D is not None and math.isfinite(d_over_D) and d_over_D > 0.0:
            return float(d_over_D)
        diameter = max(float(crater.diameter), _VSMALL)
        if cls._is_simple(crater):
            return _nominal_simple_d_over_D(diameter)
        return _nominal_nonsimple_relief(diameter) / diameter

    def measure_degradation_state(self, crater: Crater, **kwargs: Any) -> float:
        """
        Measure the degradation state of a crater using the calibrated ratio of measured depth-to-diameter to initial depth-to-diameter following Minton et al. (2019) [#]_ and Riedel et al. (2020) [#]_.

        Parameters
        ----------
        crater : Crater
            The crater to measure.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        float
            The estimated degradation state of the crater in m². The crater object will also have its
            ``degradation_state`` attribute updated in place.

        References
        ----------
        .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#] Riedel, C., Minton, D.A., Michael, G., Orgel, C., Bogert, C.H. van der, Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_
        """
        measured_dd = crater.measured_depth_to_diameter
        if measured_dd is None or not math.isfinite(measured_dd):
            return 0.0

        d_over_D_orig = self._initial_d_over_D(crater)
        ratio = measured_dd / max(d_over_D_orig, _VSMALL)
        if ratio >= 1.0:
            crater.degradation_state = 0.0
            return 0.0
        if ratio < _VSMALL:
            ratio = _VSMALL

        a, p = self._a_and_p(crater)
        crater.degradation_state = a * (ratio ** (-1.0 / p) - 1.0) * crater.measured_radius**2
        return crater.degradation_state

    def visibility_function(
        self,
        crater: Crater,
        Kv1: float | None = None,
        gamma: float = 2.0,
        d_over_D_cutoff: float = _D_OVER_D_CUTOFF,
        **kwargs: Any,
    ) -> float:
        """
        Calculate the visibility function $K_v$ (degradation state threshold at which a crater is no longer observable) following Minton et al. (2019) [#dc_vis_m19]_.

        When ``Kv1`` is None (default), $K_v$ is evaluated from the calibrated depth-decay curve at the recognition
        threshold: simple craters become unrecognizable when their depth-to-diameter reaches ``d_over_D_cutoff`` (0.050),
        accounting for both small-crater initial shallowing and per-crater Monte Carlo depth scatter, while non-simple
        craters and basins transition continuously at $D_{tr} = 14.4\\text{ km}$ to a fractional relief retention threshold.
        If ``Kv1`` is explicitly supplied, the power-law form $K_v = K_{v,1} r^\\gamma$ (eq. 7 of Minton et al., 2019 [#dc_vis_m19]_) is used.

        Parameters
        ----------
        crater : Crater
            The crater to calculate the visibility function for.
        Kv1 : float or None, optional
            Explicit power-law visibility coefficient $K_{v,1}$. If None (default), $K_v$ is computed from the calibrated
            morphology-aware depth cutoff model.
        gamma : float, optional
            Power-law exponent $\\gamma$ used when ``Kv1`` is explicitly provided. Default is 2.0.
        d_over_D_cutoff : float, optional
            Recognition depth-to-diameter threshold $(d/D)_{cutoff}$ for simple craters from Minton et al. (2019) [#dc_vis_m19]_.
            Default is 0.050.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        float
            The visibility function value for the crater in units of m².

        References
        ----------
        .. [#dc_vis_m19] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        """
        if Kv1 is not None:
            return float(Kv1 * crater.measured_radius**gamma)

        diameter = max(float(crater.measured_diameter), _VSMALL)
        d_over_D_orig = self._initial_d_over_D(crater)
        if self._is_simple(crater):
            f_cut = d_over_D_cutoff / max(d_over_D_orig, _VSMALL)
        else:
            d_over_D_nom = _nominal_nonsimple_relief(diameter) / diameter
            f_complex = _F_COMPLEX_NOM * (d_over_D_cutoff / _D_OVER_D_CUTOFF)
            f_cut = f_complex * (d_over_D_nom / max(d_over_D_orig, _VSMALL))

        f_cut = min(max(f_cut, 0.05), 0.90)
        a, p = self._a_and_p(crater)
        return float(a * (f_cut ** (-1.0 / p) - 1.0) * crater.measured_radius**2)
