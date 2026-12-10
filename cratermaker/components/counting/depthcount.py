import math
from collections.abc import Sequence
from typing import Any

import numpy as np
from numpy.typing import NDArray

from cratermaker.bindings import basicmoon_bindings, counting_bindings, scaling_bindings
from cratermaker.components.counting import Counting
from cratermaker.components.crater import Crater
from cratermaker.constants import FloatLike
from cratermaker.utils.general_utils import parameter


def _morphology_code(crater: Crater) -> int:
    """The morphology of a crater as the Rust depth-to-diameter model takes it: 0 simple, 1 other types, 2 not known."""
    mtype = crater.morphology_type
    if mtype is None or mtype.upper() == "UNKNOWN":
        return 2
    return 0 if mtype == "simple" else 1


def _crater_arrays(craters: Sequence[Crater]) -> tuple[NDArray, NDArray, NDArray]:
    """The diameters, initial depth-to-diameter (NaN if not known) and morphology codes of craters."""
    n = len(craters)
    diameters = np.empty(n)
    initial = np.full(n, np.nan)
    codes = np.empty(n, dtype=np.int8)
    for k, c in enumerate(craters):
        diameters[k] = c.diameter
        d_over_d = getattr(c, "depth_to_diameter", None)
        if d_over_d is not None:
            initial[k] = d_over_d
        codes[k] = _morphology_code(c)
    return diameters, initial, codes


@Counting.register("depthcount")
class DepthCount(Counting):
    """
    A crater counting model that uses crater depth-to-diameter ratios as a proxy for diffusive degradation state and evaluates crater visibility following Minton et al. (2019) [#minton_equilibrium_2019]_.

    Parameters
    ----------
    surface : Surface | LocalSurface
        The surface or local surface view to be counted.
    **kwargs : Any
        |kwargs|

    References
    ----------
    .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
    """

    def __init__(
        self,
        surface,
        d_over_D_cutoff: FloatLike | None = None,
        Kv1: FloatLike | None = None,
        gamma: FloatLike | None = None,
        **kwargs: Any,
    ):
        object.__setattr__(self, "_d_over_D_cutoff", float(counting_bindings.D_OVER_D_CUTOFF))
        object.__setattr__(self, "_Kv1", None)
        object.__setattr__(self, "_gamma", float(getattr(basicmoon_bindings, "DEFAULT_DEG_GAMMA", 2.0)))
        object.__setattr__(self, "_cached_model_entry", None)
        if d_over_D_cutoff is not None:
            self.d_over_D_cutoff = d_over_D_cutoff
        if Kv1 is not None:
            self.Kv1 = Kv1
        if gamma is not None:
            self.gamma = gamma
        super().__init__(surface=surface, **kwargs)

    @parameter
    def d_over_D_cutoff(self) -> float:
        """Recognition depth-to-diameter threshold $(d/D)_{cutoff}$ for simple craters."""
        return self._d_over_D_cutoff

    @d_over_D_cutoff.setter
    def d_over_D_cutoff(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("d_over_D_cutoff must be a numeric value")
        val = float(value)
        if not (math.isfinite(val) and val > 0.0):
            raise ValueError("d_over_D_cutoff must be finite and positive")
        self._d_over_D_cutoff = val

    @parameter
    def Kv1(self) -> float | None:
        """Optional explicit power-law visibility coefficient $K_{v,1}$ (Minton et al. 2019 [#minton_equilibrium_2019]_ Eq. 7)."""
        return self._Kv1

    @Kv1.setter
    def Kv1(self, value: FloatLike | None) -> None:
        if value is None:
            self._Kv1 = None
            return
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("Kv1 must be a numeric value or None")
        val = float(value)
        if not (math.isfinite(val) and val > 0.0):
            raise ValueError("Kv1 must be finite and positive")
        self._Kv1 = val

    @parameter
    def gamma(self) -> float:
        r"""Power-law exponent $\gamma$ used when ``Kv1`` is explicitly provided."""
        return self._gamma

    @gamma.setter
    def gamma(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("gamma must be a numeric value")
        val = float(value)
        if not (math.isfinite(val) and val > 0.0):
            raise ValueError("gamma must be finite and positive")
        self._gamma = val

    def _transition_diameter(self) -> float:
        """Simple-to-complex transition diameter (m) for this counting model's target."""
        morph = getattr(self, "morphology", None)
        if morph is not None and getattr(morph, "scaling", None) is not None:
            return float(morph.scaling.transition_nominal)
        surf = getattr(self, "surface", None)
        target = getattr(surf, "target", None) if surf is not None else None
        if target is not None and getattr(target, "gravity", None) is not None and target.gravity > 0.0:
            scale_type = getattr(target, "transition_scale_type", "silicate") or "silicate"
            return float(scaling_bindings.transition_diameter_from_gravity(float(target.gravity), scale_type))
        return float(scaling_bindings.LUNAR_TRANSITION_DIAMETER)

    def _model(
        self, Kv1: float | None = None, gamma: float | None = None, d_over_D_cutoff: float | None = None
    ) -> counting_bindings.DepthCountModel:
        """The Rust depth-to-diameter model with this counting model's settings, or the ones given."""
        cutoff = float(self._d_over_D_cutoff if d_over_D_cutoff is None else d_over_D_cutoff)
        gam = float(self._gamma if gamma is None else gamma)
        kv = self._Kv1 if Kv1 is None else float(Kv1)
        dtr = self._transition_diameter()
        key = (cutoff, gam, kv, dtr)
        cached = self._cached_model_entry
        if cached is not None and cached[0] == key:
            return cached[1]
        model = counting_bindings.DepthCountModel(
            d_over_d_cutoff=cutoff,
            gamma=gam,
            kv1=kv,
            transition_diameter=dtr,
        )
        if Kv1 is None and gamma is None and d_over_D_cutoff is None:
            object.__setattr__(self, "_cached_model_entry", (key, model))
        return model

    def _rust_tally_model(self, **kwargs: Any) -> counting_bindings.DepthCountModel | None:
        """Return the native Rust ``DepthCountModel`` unless a Python subclass overrides recognition methods."""
        if (
            type(self).measure_degradation_state is not DepthCount.measure_degradation_state
            or type(self).visibility_function is not DepthCount.visibility_function
        ):
            return None
        return self._model(**{k: kwargs.get(k) for k in ("Kv1", "gamma", "d_over_D_cutoff")})

    def _degradation_and_visibility(
        self, craters: Sequence[Crater], relief: NDArray[np.float64], **kwargs: Any
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """The degradation states and visibility thresholds of many craters at once (see `Counting.tally`)."""
        model = self._rust_tally_model(**kwargs)
        if model is None:
            return super()._degradation_and_visibility(craters, relief, **kwargs)
        diameters, initial, codes = _crater_arrays(craters)
        measured_d_over_D = np.fromiter(
            (float(rel) / float(c.measured_diameter) for rel, c in zip(relief, craters, strict=True)),
            dtype=np.float64,
            count=len(craters),
        )
        kd, kv = model.degradation_and_visibility(diameters, measured_d_over_D, initial, codes)
        for crater, k in zip(craters, kd, strict=True):
            crater._var._degradation_state = float(k)
        return kd, kv

    def _one(self, crater: Crater, **kwargs: Any) -> tuple[float, float]:
        """The degradation state and visibility threshold of one crater evaluated directly in Rust."""
        return self._model(**kwargs).evaluate_one(crater)

    def measure_degradation_state(self, crater: Crater, **kwargs: Any) -> float:
        """
        Measure the degradation state of a crater using the calibrated ratio of measured depth-to-diameter to initial depth-to-diameter following Minton et al. (2019) [#minton_equilibrium_2019]_ and Riedel et al. (2020) [#riedel_degradation_2020]_.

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
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#riedel_degradation_2020] Riedel, C., Minton, D.A., Michael, G., Orgel, C., van der Bogert, C.H., Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_
        """
        measured = crater.measured_depth_to_diameter
        if measured is None or not math.isfinite(measured):
            return 0.0
        crater.degradation_state = self._one(crater)[0]
        return crater.degradation_state

    def visibility_function(
        self,
        crater: Crater,
        Kv1: float | None = None,
        gamma: float | None = None,
        d_over_D_cutoff: float | None = None,
        **kwargs: Any,
    ) -> float:
        r"""
        Calculate the visibility function $K_v$ (degradation state threshold at which a crater is no longer observable) following Minton et al. (2019) [#minton_equilibrium_2019]_.

        When ``Kv1`` is None (default), $K_v$ is evaluated from the calibrated depth-decay curve at the recognition
        threshold: simple craters become unrecognizable when their depth-to-diameter reaches ``d_over_D_cutoff`` (0.025),
        accounting for both small-crater initial shallowing and per-crater Monte Carlo depth scatter, while non-simple
        craters and basins transition continuously at the target's simple-to-complex transition diameter $D_{tr}$
        ($14.4\\text{ km}$ on the Moon) to a fractional relief retention threshold.
        If ``Kv1`` is explicitly supplied, the power-law form $K_v = K_{v,1} r^\\gamma$ (eq. 7 of Minton et al., 2019 [#minton_equilibrium_2019]_) is used.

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
            Recognition depth-to-diameter threshold $(d/D)_{cutoff}$ for simple craters.
            Default is 0.025.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        float
            The visibility function value for the crater in units of m².

        References
        ----------
        .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        """
        return self._one(crater, Kv1=Kv1, gamma=gamma, d_over_D_cutoff=d_over_D_cutoff)[1]
