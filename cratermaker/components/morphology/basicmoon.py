from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field
from types import SimpleNamespace
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import basicmoon_bindings
from cratermaker.components.crater import Crater, CraterFixed
from cratermaker.components.morphology import Morphology, MorphologyCrater, MorphologyCraterVariable
from cratermaker.components.surface import Surface
from cratermaker.constants import FloatLike, PairOfFloats
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import format_large_units, parameter, validate_and_normalize_location

_EJPROFILE = -3.0
_FRAC_EJRIM = 0.3
# The standard deviation of each horizontal component of the tilt of a crater's floor from level (degrees), as a power law of the
# crater diameter: _FLOOR_TILT_SIGMA[0] (D / _FLOOR_TILT_SIGMA[2])^_FLOOR_TILT_SIGMA[1]. The flat floors of fresh lunar complex
# craters (25-137 km) tilt by a few tenths of a degree: they differ from the tilt of their surroundings by 0.43 degrees in the
# median at 50 km, less in larger craters (as D^-0.38), a Rayleigh-distributed magnitude (28 craters, isolated and overlapping
# older ones). Their surroundings do not predict the tilt (a floor tilted with a plane fitted to the surroundings misses it by
# as much as a level floor), so floors are level with this random tilt (Lunar_Morphometry_Revisited, floor_tilt.py).
_FLOOR_TILT_SIGMA = (0.366, -0.380, 50e3)
_SKIP_WARNING_FACES = 50
# The correlation between the scatter of the rim height and that of the floor depth about their size relations, by fit category:
# the intrinsic correlation of the fresh craters, with their measurement errors (including the reference plane, which moves the
# rim and floor together, and the local terrain roughness under the rim) removed (Lunar_Morphometry_Revisited,
# rim_floor_correlation.py, data/rim_floor_correlation.json). Simple craters are restricted to smooth surroundings (terrain rms <
# 0.018 D), giving -0.496 (16-84% range -0.82 to -0.05); in transitional and complex craters, downweighting rough highland rims
# reduces the intrinsic rim scatter to ~6-7% and gives +0.821 (-0.11 to +1.00, poorly constrained because rim scatter is small).
_RIM_FLOOR_CORRELATION = {"simple": -0.496, "non-simple": 0.821}
# Post-relaxation vertical scaling of large basins (> 136.6 km, above Langrenus, the largest fresh complex crater in the size
# relations). Lunar peak-ring and multiring basins emerge from impact collapse in a subisostatic state and undergo viscoelastic
# mantle inflow and isostatic adjustment over ~30-150 Myr (Freed et al. 2014; Johnson et al. 2016; Trowbridge et al. 2020), while
# the two observed lunar basins with ring measurements (Schrodinger, 340 km, and Orientale, 989 km) are heavily degraded (class D)
# and partially filled by mare volcanism. Until time-dependent viscoelastic relaxation is modeled explicitly, the baseline "fresh"
# basin morphology represents the post-relaxation, pre-mare equilibrium state: horizontal dimensionless shape ratios (floor_radius
# / R, rim_width / R, wall_curvature, floor_blend) stay anchored at the upper end of the fresh complex-crater relations (x_max =
# 136.6 km), while both floor depth and rim height continue smoothly with the C^1 tangent power-law slope of the non-simple floor
# depth relation at x_max (D^0.258, preserving rim / relief = 0.343). Without hand-tuned anchors, this reproduces the modeled
# mare-free post-relaxation depths and rims of Freundlich-Sharonov (~582 km: floor -4.4 km, rim +2.3 km; Freed et al. 2014),
# Orientale (~989 km: floor -5.0 km, rim +2.6 km; Johnson et al. 2016) and South Pole-Aitken (~2400 km: floor -6.3 km, rim +3.3 km
# before 4.2 Gyr of superposed cratering, relaxing to ~-5.5 km / +2 km; Trowbridge et al. 2020).
_NON_SIMPLE_X_MIN = 12060.776126394443
_NON_SIMPLE_X_MAX = 136569.08247240804
_NON_SIMPLE_FLOOR_COEFFS = (6.228704419081566, 0.043398512731655174, 0.009068374449593998)
_NON_SIMPLE_RIM_COEFFS = (5.20361715198334, -0.11453436847617142, 0.025105808138771373)
_NON_SIMPLE_VERTICAL_SLOPE = _NON_SIMPLE_FLOOR_COEFFS[1] + 2.0 * _NON_SIMPLE_FLOOR_COEFFS[2] * math.log(_NON_SIMPLE_X_MAX)

# Ringless baseline morphometric size-relation parameters fitted to fresh lunar craters (Lunar_Morphometry_Revisited:
# scripts/hfield_baseline.py and heteroskedastic_fit.py, data/morphometry_params.json), hoisted to module level so
# BasicMoonCrater.maker does not reallocate them on every crater creation.
_FLOOR_ELEVATION_PARAMS = {
    "simple": {
        "coefficients": [-3.979752385199293, 1.54381759221194, -0.03334186751664677],
        "c": -3.9931109902489275,
        "alpha": -0.26071155480588115,
        "fit_scale": "loglog",
        "scatter_model": "lognormal",
        "x_min": 114.29288745466218,
        "x_max": 15869.094334407944,
        "x_ref": 8.389456184881865,
    },
    "non-simple": {
        "coefficients": list(_NON_SIMPLE_FLOOR_COEFFS),
        "c": -3.896394812514182,
        "alpha": -0.5546987550121527,
        "fit_scale": "loglog",
        "scatter_model": "lognormal",
        "x_min": _NON_SIMPLE_X_MIN,
        "x_max": _NON_SIMPLE_X_MAX,
        "x_ref": 10.30162133305592,
        "upper_slope": _NON_SIMPLE_VERTICAL_SLOPE,
    },
}
_RIM_HEIGHT_PARAMS = {
    "simple": {
        "coefficients": [-3.5542617608388096, 1.0093247782469095, 0.00444650891791272],
        "c": -5.699394633460731,
        "alpha": -0.19890505427968827,
        "fit_scale": "loglog",
        "scatter_model": "lognormal",
        "x_min": 114.29288745466218,
        "x_max": 12863.21277570362,
        "x_ref": 7.950114248785894,
    },
    "non-simple": {
        "coefficients": list(_NON_SIMPLE_RIM_COEFFS),
        "c": -3.0876568483154343,
        "alpha": 1.6511977607612571,
        "fit_scale": "loglog",
        "scatter_model": "normal",
        "x_min": _NON_SIMPLE_X_MIN,
        "x_max": _NON_SIMPLE_X_MAX,
        "upper_slope": _NON_SIMPLE_VERTICAL_SLOPE,
    },
}
_RIM_WIDTH_PARAMS = {
    "simple": {
        "coefficients": [-3.1580381994811417, 1.4800170697740265, -0.03936837662995788],
        "c": -3.1229375645622865,
        "alpha": 1.9553060602140493,
        "fit_scale": "loglog",
        "scatter_model": "normal",
        "x_min": 114.29288745466218,
        "x_max": 15869.094334407944,
    },
    "non-simple": {
        "coefficients": [19.09819682376756, -3.0444968967088917, 0.18658559498130467],
        "c": -4.019524610605341,
        "alpha": 2.1406629022085246,
        "fit_scale": "loglog",
        "scatter_model": "normal",
        "x_min": _NON_SIMPLE_X_MIN,
        "x_max": _NON_SIMPLE_X_MAX,
    },
}
# Smallest value / radius measured in the fresh crater data set, used as the floor of the sampled values.
_MIN_RADIUS_FRACTION = {
    "rim_width": {"simple": 0.1489, "non-simple": 0.0520},  # Cauchy, Orientale
    "rim_height": {"simple": 0.0291, "non-simple": 0.0041},  # D123.9m in RUMKERDOME6, Orientale
    "floor_radius": {"simple": 0.0119, "non-simple": 0.2850},  # D51.2m in NEWCRATER6, Mandel'shtam F
}
_FLOOR_RADIUS_PARAMS = {
    "simple": {
        "coefficients": [-1.977448632884101, 0.7739798351891516, 0.023992241532671363],
        "c": -2.917365314699089,
        "alpha": -0.46252594459213675,
        "fit_scale": "loglog",
        "scatter_model": "lognormal",
        "x_min": 114.29288745466218,
        "x_max": 15869.094334407944,
        "x_ref": 8.389456184881865,
    },
    "non-simple": {
        "coefficients": [-15.93569252908765, 3.5759345794649127, -0.11275862232298753],
        "c": -4.112698583745451,
        "alpha": -1.1089376740320276,
        "fit_scale": "loglog",
        "scatter_model": "lognormal",
        "x_min": _NON_SIMPLE_X_MIN,
        "x_max": _NON_SIMPLE_X_MAX,
        "x_ref": 10.30162133305592,
    },
}
_WALL_CURVATURE_PARAMS = {
    "simple": {
        "coefficients": [0.04276154426076039, 0.08274120819561653, -0.008220292162235484],
        "c": -4.9704008369860535,
        "alpha": 0.0,
        "fit_scale": "logx",
        "scatter_model": "normal",
        "x_min": 114.29288745466218,
        "x_max": 15869.094334407944,
    },
    "non-simple": {
        "coefficients": [8.487150118544074, -1.6751371267568027, 0.08324044638098378],
        "c": -5.749831239704206,
        "alpha": 0.0,
        "fit_scale": "logx",
        "scatter_model": "normal",
        "x_min": _NON_SIMPLE_X_MIN,
        "x_max": _NON_SIMPLE_X_MAX,
    },
}
_FLOOR_BLEND_PARAMS = {
    "simple": {
        "coefficients": [1.0970431931049336, -0.12376285402087304, 0.007579980711761793],
        "c": -3.3198599210894835,
        "alpha": 0.0,
        "fit_scale": "logx",
        "scatter_model": "normal",
        "x_min": 114.29288745466218,
        "x_max": 15869.094334407944,
    },
    "non-simple": {
        "coefficients": [-8.446081548018446, 1.791107986657214, -0.08645564637214528],
        "c": -3.7768924080345405,
        "alpha": 0.0,
        "fit_scale": "logx",
        "scatter_model": "normal",
        "x_min": _NON_SIMPLE_X_MIN,
        "x_max": _NON_SIMPLE_X_MAX,
    },
}
_PEAK_HEIGHT_PARAMS = {
    "non-simple": {
        "coefficients": [3446.114633388009, -888.9879125470408, 58.43540553673689],
        "c": 49177.29323139237,
        "alpha": 108.72351648253827,
        "fit_scale": "logx",
        "x_max": _NON_SIMPLE_X_MAX,
    },
}
_PEAK_WIDTH_PARAMS = {
    "non-simple": {
        "coefficients": [370074.37674616196, -73224.92406382009, 3630.2460325568773],
        "c": 3843578.4915611,
        "alpha": 252.2461102371035,
        "fit_scale": "logx",
        "x_max": _NON_SIMPLE_X_MAX,
    },
}

# The ejecta of multiring basins: that of the profile fit of Orientale out to 2 rim radii (giving ~2.0e6 km^3 total ejecta and
# ~0.86e6 km^3 within 1-2 R on the post-relaxation Orientale profile, consistent with Johnson et al. 2016). Across peak-ring
# basins (250-500 km), GRAIL Bouguer gravity anomalies show crustal thinning and mantle uplift turning on and growing continuously
# into multiring basins (Neumann et al. 2015; Freed et al. 2014), decoupling the post-relaxation cavity volume from the excavated
# ejecta blanket; volume conservation therefore transitions smoothly over _REBOUND_ONSET into _MULTIRING_EJECTA at 500 km.
_REBOUND_ONSET = (250e3, 500e3)
_MULTIRING_EJECTA = {"frac_ejrim": 0.4047612450358902, "ejprofile": -2.8211551267661767}

# The ring scarp of multiring basins: the nested lithosphere-cutting normal fault (Orientale's Outer Rook ring), an asymmetric
# ridge with an inward-facing face (see basicmoon.rs, scarp_function). Its radius (0.682 R, lognormal scatter 0.04) and face width
# (0.074 R) come from the wedge fits of Orientale and the middle-ring catalog of Neumann et al. (2015). Because normal-fault offset
# scales with lithospheric / basin relief rather than linearly with D (Johnson et al. 2016, 2018; Trowbridge et al. 2020), scarp
# height is 0.30 of the crater's relief (~2.3 km at Orientale and ~2.9 km at South Pole-Aitken, keeping the Outer Rook crest below
# the main rim at all basin sizes), rising smoothly from 0 to full strength across 500-650 km (Hertzsprung, 571 km, is the smallest
# lunar multiring basin; Neumann et al. 2015; Johnson et al. 2018).
_SCARP = {
    "radius_over_R": 0.682,
    "radius_sigma_ln": 0.04,
    "height_over_relief": 0.30,
    "width_over_R": 0.074,
    "onset": (500e3, 650e3),
}

# Peak rings. Central peaks open into peak rings as craters grow from 200 to 300 km (a smooth step in ln D). The ring radius, as
# a fraction of the rim radius, is 0.460 (D / 340 km)^0.107 with lognormal scatter 0.086: the slope and scatter are those of the
# inner rings of the peak-ring and multiring basins of Neumann et al. (2015), whose ratio is nearly constant (the innermost ring of
# a multiring basin is its peak ring), and the normalization is the geometric mean of those implied by the peak rings of
# Schrodinger (0.476 at 340 km) and Orientale (its Inner Rook ring, 0.498 at 989 km) in the wedge fits (Lunar_Morphometry_Revisited,
# hfield_wedge_fit.py). In basicmoon's axisymmetric Gaussian ring profile, the azimuthal-mean ring height is 0.22 of the crater's
# relief (matching Schrodinger's sector median, 0.20, with lognormal scatter 0.18; realmoon's 3-D massif summits reach 0.40).
_PEAK_RING_ONSET = (200e3, 300e3)
_PEAK_RING_RATIO = 0.460
_PEAK_RING_D_REF = 340.2e3
_PEAK_RING_EXPONENT = 0.107
_PEAK_RING_SIGMA_LN = 0.086
_PEAK_RING_WIDTH = 0.084
_PEAK_RING_HEIGHT_RELIEF = 0.22
_PEAK_RING_HEIGHT_SIGMA_LN = 0.18


# The largest crater whose rings are measured (Orientale). Beyond it, the ring ratios are held at their values for Orientale
# rather than extrapolated, and the scatter of the ring radii is held at its size for Orientale in m rather than in proportion
# to the radius, so that megabasins (South Pole-Aitken) do not get ring positions that vary by tens of km.
_RING_DATA_MAX_DIAMETER = 988.6e3


def _nominal_nonsimple_relief(diameter: float) -> float:
    """Nominal post-relaxation rim-to-floor relief (m) of a non-simple lunar crater or basin of diameter `diameter` (m)."""
    d_clamped = min(max(diameter, _NON_SIMPLE_X_MIN), _NON_SIMPLE_X_MAX)
    lx = math.log(d_clamped)
    floor_depth = math.exp(_NON_SIMPLE_FLOOR_COEFFS[0] + _NON_SIMPLE_FLOOR_COEFFS[1] * lx + _NON_SIMPLE_FLOOR_COEFFS[2] * lx * lx)
    rim_height = math.exp(_NON_SIMPLE_RIM_COEFFS[0] + _NON_SIMPLE_RIM_COEFFS[1] * lx + _NON_SIMPLE_RIM_COEFFS[2] * lx * lx)
    relief = floor_depth + rim_height
    if diameter < _NON_SIMPLE_X_MIN:
        relief *= diameter / _NON_SIMPLE_X_MIN
    elif diameter > _NON_SIMPLE_X_MAX:
        relief *= (diameter / _NON_SIMPLE_X_MAX) ** _NON_SIMPLE_VERTICAL_SLOPE
    return relief


def _ring_scatter(diameter: float, sigma_ln: float, rng: Rng | None) -> float:
    """The lognormal scatter factor of a ring radius, whose spread in m stops growing beyond _RING_DATA_MAX_DIAMETER."""
    if rng is None:
        return 1.0
    return math.exp(sigma_ln * min(1.0, _RING_DATA_MAX_DIAMETER / diameter) * rng.standard_normal())


def _smoothstep(x: float) -> float:
    """The smooth step 3x^2 - 2x^3 between 0 (x <= 0) and 1 (x >= 1)."""
    x = min(max(x, 0.0), 1.0)
    return x * x * (3.0 - 2.0 * x)


def _log_step(diameter: float, bounds: tuple[float, float]) -> float:
    """A smooth step in ln D from 0 at bounds[0] to 1 at bounds[1]."""
    return _smoothstep(math.log(diameter / bounds[0]) / math.log(bounds[1] / bounds[0]))


def peak_ring_layout(diameter: float, rng: Rng | None = None) -> tuple[float, float]:
    """
    The layout of the central peak or peak ring of a non-simple crater (see _PEAK_RING_RATIO).

    Beyond the diameter of Orientale, the ring ratio is held at its value for Orientale and its scatter in m is held at its size
    for Orientale.

    Parameters
    ----------
    diameter : float
        The diameter of the crater (m).
    rng : cratermaker.Rng, optional
        The random number generator for the scatter of the ring radius. If None, the nominal radius is returned.

    Returns
    -------
    ring_fraction : float
        How far the central peak has opened into a ring (0 for a central peak, 1 for a peak ring).
    ring_radius : float
        The radius of the peak ring (m); 0 for a central peak.
    """
    ring_fraction = _log_step(diameter, _PEAK_RING_ONSET)
    if ring_fraction <= 0.0:
        return 0.0, 0.0
    ratio = _PEAK_RING_RATIO * (min(diameter, _RING_DATA_MAX_DIAMETER) / _PEAK_RING_D_REF) ** _PEAK_RING_EXPONENT
    ratio *= _ring_scatter(diameter, _PEAK_RING_SIGMA_LN, rng)
    return ring_fraction, ring_fraction * ratio * diameter / 2


def scarp_layout(
    diameter: float, morphology_type: str, rng: Rng | None = None, relief: float | None = None
) -> tuple[float, float, float]:
    """
    The ring scarp of a crater (see _SCARP): only multiring basins have one.

    Beyond the diameter of Orientale, the scatter of its radius in m is held at its size for Orientale.

    Parameters
    ----------
    diameter : float
        The diameter of the crater (m).
    morphology_type : str
        The morphology type of the crater.
    rng : cratermaker.Rng, optional
        The random number generator for the scatter of the scarp radius. If None, the nominal radius is returned.
    relief : float, optional
        The rim-to-floor relief of the basin (m). If None, the nominal post-relaxation non-simple relief at `diameter` is used.

    Returns
    -------
    scarp_radius, scarp_height, scarp_width : float
        The radius of the crest of the scarp, its height and the width of its face (m); all 0 for a crater without a scarp.
    """
    if morphology_type != "multiring":
        return 0.0, 0.0, 0.0
    if relief is None:
        relief = _nominal_nonsimple_relief(diameter)
    ratio = _SCARP["radius_over_R"] * _ring_scatter(diameter, _SCARP["radius_sigma_ln"], rng)
    height = _SCARP["height_over_relief"] * max(relief, 0.0) * _log_step(diameter, _SCARP["onset"])
    return ratio * diameter / 2, height, _SCARP["width_over_R"] * diameter / 2


# Bounds and penalty widths for the smooth volume-conservation solve (see BasicMoonCrater.maker).
# Integrating r * (r / R)^ejprofile to infinity requires ejprofile < -2; _EJPROFILE_MAX keeps the tail from diverging far beyond
# the emplaced region, and _EJPROFILE_LIMIT matches the steepest exponent allowed by basicmoon.rs. Among balanced solutions,
# deviations from the nominal (frac_ejrim, ejprofile) are penalized smoothly in logit(frac_ejrim) and ln(-ejprofile - 2), which
# grow symmetrically in log-odds / log-volume space and barrier-penalize starving the ejecta (frac_ejrim -> 0), eliminating
# structural uplift (frac_ejrim -> 1), or approaching ejprofile -> -2.
_EJPROFILE_MAX = -2.05
_EJPROFILE_LIMIT = -6.0
_FRAC_EJRIM_LOGIT_SIGMA = 0.35
_EJPROFILE_LOG_SIGMA = 0.50
# The exponent of the ejecta profile in the volume conservation solve (see BasicMoonCrater.maker) is iterated until it changes
# by less than this, or for at most this many iterations
_VOLUME_SOLVE_TOLERANCE = 1e-6
_VOLUME_SOLVE_ITERATIONS = 10

# The crater properties that define the axisymmetric profile, as read by the compiled profile and volume functions
_PROFILE_PARAMETERS = (
    "diameter",
    "radius",
    "transient_radius",
    "floor_elevation",
    "floor_radius",
    "wall_curvature",
    "floor_blend",
    "rim_width",
    "rim_height",
    "frac_ejrim",
    "ejprofile",
    "peak_height",
    "peak_width",
    "peak_ring_radius",
    "peak_center_distance",
    "peak_center_bearing",
    "peak_elongation",
    "peak_elongation_bearing",
    "floor_tilt",
    "floor_tilt_bearing",
    "level_floor",
    "peak_seed",
    "scarp_radius",
    "scarp_height",
    "scarp_width",
)

# Nodes and weights of the 8-point Gauss-Legendre rule on [-1, 1], used for the fixed-order composite quadratures below.
_GL_NODES, _GL_WEIGHTS = np.polynomial.legendre.leggauss(8)


def _gauss_legendre_points(edges: NDArray[np.float64]) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """
    Return the abscissas and weights of a composite 8-point Gauss-Legendre rule.

    Parameters
    ----------
    edges : NDArray[np.float64]
        Sorted, strictly increasing boundaries of the subintervals. Each subinterval gets its own 8-point rule.

    Returns
    -------
    x : NDArray[np.float64]
        The abscissas of all subintervals, flattened.
    w : NDArray[np.float64]
        The corresponding weights, such that ``np.sum(w * f(x))`` approximates the integral of f from edges[0] to edges[-1].
    """
    a = edges[:-1, np.newaxis]
    b = edges[1:, np.newaxis]
    half_width = 0.5 * (b - a)
    x = (half_width * _GL_NODES + 0.5 * (a + b)).ravel()
    w = (half_width * _GL_WEIGHTS).ravel()
    return x, w


@dataclass(frozen=True, slots=True)
class BasicMoonCraterFixed(CraterFixed):
    """The fixed (immutable) parameters of a basicmoon crater: its morphometric parameters, set when the crater is made."""

    rim_height: float | None = None
    """Original rim height of the crater in meters relative to the reference surface."""
    floor_elevation: float | None = None
    """Original floor elevation of the crater in meters relative to the reference surface."""
    floor_radius: float | None = None
    """Original floor radius of the crater in meters."""
    wall_curvature: float | None = None
    """A factor that controls the curvature of the crater wall (0 for straight walls, and 1.0 for very curvy walls)."""
    floor_blend: float | None = None
    """A factor that controls how sharply the wall and floor blend (0 for sharp floor-to-wall transition, 1.0 for gentle floor-to-wall transition)."""
    rim_width: float | None = None
    """The width of the crater rim in meters."""
    ejprofile: float | None = None
    """Power law exponent for the ejecta thickness profile of the crater."""
    peak_height: float | None = None
    """Central peak height of the crater in meters relative to the reference surface. 0 for simple craters."""
    peak_width: float | None = None
    """Central peak width of the crater in meters. 0 for simple craters."""
    peak_ring_radius: float | None = None
    """Radius of peak ring in meters. 0 for central peaks."""
    peak_center_distance: float | None = None
    """Distance of the center of the central peak or peak ring from the crater center in meters (used by realmoon)."""
    peak_center_bearing: float | None = None
    """Bearing of the center of the central peak or peak ring from the crater center in degrees clockwise from north (used by realmoon)."""
    peak_elongation: float | None = None
    """Ratio of the long to the short axis of the central peak, at least 1 (used by realmoon; peak rings stay circular)."""
    peak_elongation_bearing: float | None = None
    """Bearing of the long axis of the central peak in degrees clockwise from north (used by realmoon)."""
    peak_seed: int | None = None
    """Seed of the noise of the central peak or peak ring (used by realmoon)."""
    floor_tilt: float | None = None
    """Tilt of the crater floor from level in degrees (relative to the level of the crater's reference plane at its center)."""
    floor_tilt_bearing: float | None = None
    """Bearing the crater floor descends towards in degrees clockwise from north."""
    hfield_seed: int | None = None
    """Seed of the rim outline, field of variation, wall levels and ring scarp variation of the crater (used by realmoon)."""
    ray_seed: int | None = None
    """Seed of the ray pattern of the crater's ejecta. None to draw one when the crater is formed."""
    scarp_radius: float | None = None
    """Radius of the crest of the ring scarp (the nested ring fault of a multiring basin) in meters. 0 for no scarp."""
    scarp_height: float | None = None
    """Height of the crest of the ring scarp above the rest of the profile in meters."""
    scarp_width: float | None = None
    """Width of the inward-facing face of the ring scarp in meters."""

    @property
    def depth_to_diameter(self) -> float | None:
        """
        The depth to diameter ratio of the crater.

        This is computed from `rim_height`-`floor_elevation`.
        """
        floor_elevation = self.floor_elevation
        rim_height = self.rim_height
        if floor_elevation is not None and rim_height is not None:
            return (rim_height - floor_elevation) / self.diameter
        else:
            return None


@Crater.register("basicmooncrater")
class BasicMoonCrater(MorphologyCrater):
    """The basic lunar crater, with an axisymmetric profile and its morphometric parameters (rim height, floor, peak, etc.)."""

    def __init__(
        self,
        crater: Crater | None = None,
        fixed_cls=BasicMoonCraterFixed,
        variable_cls=MorphologyCraterVariable,
        **kwargs,
    ):
        super().__init__(
            crater=crater,
            fixed_cls=fixed_cls,
            variable_cls=variable_cls,
            **kwargs,
        )

    def __str__(self) -> str:
        str_repr = super().__str__()
        str_repr += (
            f"Rim height: {format_large_units(self.rim_height, quantity='length')}\n"
            f"Ejecta fraction of rim: {self.frac_ejrim}\n"
            f"Ejecta profile: {self.ejprofile}\n"
            f"Rim width: {format_large_units(self.rim_width, quantity='length')}\n"
            f"Floor elevation: {format_large_units(self.floor_elevation, quantity='length')}\n"
            f"Floor radius: {format_large_units(self.floor_radius, quantity='length')}\n"
            f"Floor blend factor: {self.floor_blend}\n"
            f"Wall curvature factor: {self.wall_curvature}\n"
            f"Central peak height: {format_large_units(self.peak_height, quantity='length') if self.peak_height else 'None'}\n"
            f"Central peak width: {format_large_units(self.peak_width, quantity='length') if self.peak_width else 'None'}\n"
            f"Central peak offset: {format_large_units(self.peak_ring_radius, quantity='length') if self.peak_ring_radius else 'None'}\n"
            f"Ring scarp radius: {format_large_units(self.scarp_radius, quantity='length') if self.scarp_radius else 'None'}\n"
            f"Ring scarp height: {format_large_units(self.scarp_height, quantity='length') if self.scarp_radius else 'None'}\n"
            f"Ring scarp width: {format_large_units(self.scarp_width, quantity='length') if self.scarp_radius else 'None'}\n"
        )
        return str_repr

    @classmethod
    def maker(
        cls,
        crater: Crater | None = None,
        morphology: Morphology | None = None,
        floor_elevation: float | None = None,
        floor_radius: float | None = None,
        wall_curvature: float | None = None,
        floor_blend: float | None = None,
        rim_width: float | None = None,
        rim_height: float | None = None,
        frac_ejrim: float | None = None,
        ejprofile: float | None = None,
        peak_height: float | None = None,
        peak_width: float | None = None,
        peak_ring_radius: float | None = None,
        peak_center_distance: float | None = None,
        peak_center_bearing: float | None = None,
        peak_elongation: float | None = None,
        peak_elongation_bearing: float | None = None,
        peak_seed: int | None = None,
        hfield_seed: int | None = None,
        ray_seed: int | None = None,
        floor_tilt: float | None = None,
        floor_tilt_bearing: float | None = None,
        scarp_radius: float | None = None,
        scarp_height: float | None = None,
        scarp_width: float | None = None,
        conserve_volume: bool = True,
        monte_carlo: bool | None = None,
        **kwargs: Any,
    ) -> BasicMoonCrater:
        """
        Initialize a BasicMoonCrater object either from an existing Crater object or from parameters.

        This generates a specialized Crater object with morphology parameters.

        Parameters
        ----------
        crater : Crater, optional
            The crater object to be converted into a BasicMoonCrater. If None, then a new crater is created using the provided parameters.
        morphology : Morphology, optional
            The morphology model to use for generating morphology parameters.
        rim_height : float, optional
            Original rim height of the crater in meters relative to the reference surface. If None, it will be computed.
        floor_elevation : float, optional
            Original floor elevation of the crater in meters relative to the reference surface. If None, it will be computed.
        floor_radius : float, optional
            Original floor radius of the crater in meters. If None, it will be computed.
        wall_curvature : float, optional
            A factor that controls the curvature of the crater wall (0 for straight walls, and 1.0 for very curvy walls). If None, it will be computed based on the morphology type and diameter.
        floor_blend: float, optional
            A factor that controls how sharply the wall and floor blend (0 for sharp floor-to-wall transition, 1.0 for gentle floor-to-wall transition). If None, it will be computed based on the morphology type and diameter.
        rim_width : float, optional
            Original width of the crater rim in meters. If None, it will be computed.
        frac_ejrim : float, optional
            The fraction of the rim height that is ejecta (the ejecta thickness at the rim divided by the rim height). If None, it is 0.3 (or that of Orientale for multiring basins), subject to volume conservation.
        ejprofile : float, optional
            The power law exponent of the ejecta thickness profile. If None, it is -3 (or that of Orientale for multiring basins), subject to volume conservation.
        peak_height : float, optional
            Original central peak height of the crater in meters relative to the reference surface. If None, it will be computed for complex craters and multiring basins and set to 0 for all other types.
        peak_width : float, optional
            Original central peak width (standard deviation) of the crater in meters. If None, it will be computed for complex craters and multiring basins (widening to that of the peak ring of Schrodinger as the peak opens into a ring) and set to 0 for all other types.
        peak_ring_radius : float, optional
            Original radius of the peak ring of the crater in meters. If None, it follows `peak_ring_layout`: 0 (a central peak) below 200 km, opening into a peak ring between 200 and 300 km, at about 0.4 of the rim radius.
        peak_center_distance : float, optional
            Distance of the center of the central peak or peak ring from the crater center (m). The basicmoon profile is
            axisymmetric and ignores it (default 0); realmoon builds its peaks around this offset center, and if it is None draws
            a random offset (see realmoon._PEAK_OFFSET_SIGMA).
        peak_center_bearing : float, optional
            Bearing of the center of the central peak or peak ring from the crater center (degrees, clockwise from north). The
            basicmoon profile ignores it (default 0); realmoon draws a random bearing if it is None.
        peak_elongation : float, optional
            Ratio of the long to the short axis of the central peak (at least 1; peak rings stay circular). The basicmoon profile
            ignores it (default 1); realmoon draws it if it is None.
        peak_elongation_bearing : float, optional
            Bearing of the long axis of the central peak (degrees, clockwise from north). The basicmoon profile ignores it
            (default 0); realmoon draws it if it is None.
        floor_tilt : float, optional
            Tilt of the crater floor from level (degrees): the floor is level at the level of the crater's reference plane at its
            center (see `form_crater`), tilted by this amount. Drawn if it is None (see _FLOOR_TILT_SIGMA); 0 for nominal
            craters.
        floor_tilt_bearing : float, optional
            Bearing the crater floor descends towards (degrees, clockwise from north). Drawn if it is None.
        peak_seed : int, optional
            Seed of the noise of the central peak or peak ring (where its massifs stand and how steep their flanks are). The
            basicmoon profile ignores it (default 0); realmoon draws it if it is None.
        hfield_seed : int, optional
            Seed of the rim outline, the field of variation, the wall levels and the variation of the ring scarp of a realmoon
            crater (all drawn from it, so a crater with the same parameters and seed has the same shape). The basicmoon profile
            ignores it; realmoon draws it if it is None.
        ray_seed : int, optional
            Seed of the ray pattern of the crater's ejecta. If None, one is drawn when the crater is formed.
        scarp_radius : float, optional
            Radius of the crest of the ring scarp (the nested ring fault of a multiring basin) in meters; 0 for no scarp. If None, it follows `scarp_layout`: multiring basins have the Outer Rook ring of Orientale, at 0.67 of the rim radius, and other craters none.
        scarp_height : float, optional
            Height of the crest of the ring scarp above the rest of the profile in meters. If None, it follows `scarp_layout` (0.0025 of the diameter, rising from 0 as multiring basins grow from 500 to 650 km).
        scarp_width : float, optional
            Width of the inward-facing face of the ring scarp in meters; its back slope is three times as wide. If None, it follows `scarp_layout` (0.074 of the rim radius).
        conserve_volume: bool, optional
            If True, then the ejecta parameters (ejprofile and frac_ejrim) will be adjusted in order to attempt to conserve volume between excavation and deposition; the rim height is never changed. Craters with a ring scarp (multiring basins) are exempt. Note that even when True, further adjustments may be needed when emplacing the crater due to the local topography. Default is True.
        monte_carlo : bool or None, optional
            If True, then crater parameters will be drawn from random distributions. If False, then nominal values will be used for all parameters. If None, then the value of the ``monte_carlo`` of the associated Scaling object will be used. Default is None.
        **kwargs : Any
            The keyword arguments provided are passed down to :py:meth:`MorphologyCrater.maker() <cratermaker.components.morphology.MorphologyCrater.maker>`.  Refer to its documentation for a detailed description of valid keyword arguments.

        Returns
        -------
        BasicMoonCrater
            The new crater.

        References
        ----------
        TODO: Update with Minton et al. (2026) info once done.
        """
        input_args = locals()
        source = crater
        from cratermaker.components.morphology import Morphology
        from cratermaker.utils.montecarlo_utils import sample_logfit_heteroskedastic

        if crater is not None and isinstance(crater, BasicMoonCrater):
            for k in ["__class__", "kwargs", "morphology", "crater", "conserve_volume", "cls"]:
                input_args.pop(k, None)
            conserve_volume = conserve_volume and any(v is not None for v in input_args.values())
            # This is a copy operation, to use old values for any un-specified arguments
            floor_elevation = crater.floor_elevation if floor_elevation is None else floor_elevation
            floor_radius = crater.floor_radius if floor_radius is None else floor_radius
            wall_curvature = crater.wall_curvature if wall_curvature is None else wall_curvature
            floor_blend = crater.floor_blend if floor_blend is None else floor_blend
            rim_width = crater.rim_width if rim_width is None else rim_width
            rim_height = crater.rim_height if rim_height is None else rim_height
            frac_ejrim = crater.frac_ejrim if frac_ejrim is None else frac_ejrim
            ejprofile = crater.ejprofile if ejprofile is None else ejprofile
            peak_height = crater.peak_height if peak_height is None else peak_height
            peak_width = crater.peak_width if peak_width is None else peak_width
            peak_ring_radius = crater.peak_ring_radius if peak_ring_radius is None else peak_ring_radius
            peak_center_distance = crater.peak_center_distance if peak_center_distance is None else peak_center_distance
            peak_center_bearing = crater.peak_center_bearing if peak_center_bearing is None else peak_center_bearing
            peak_elongation = crater.peak_elongation if peak_elongation is None else peak_elongation
            peak_elongation_bearing = crater.peak_elongation_bearing if peak_elongation_bearing is None else peak_elongation_bearing
            peak_seed = crater.peak_seed if peak_seed is None else peak_seed
            floor_tilt = crater.floor_tilt if floor_tilt is None else floor_tilt
            floor_tilt_bearing = crater.floor_tilt_bearing if floor_tilt_bearing is None else floor_tilt_bearing
            hfield_seed = crater.hfield_seed if hfield_seed is None else hfield_seed
            ray_seed = crater.ray_seed if ray_seed is None else ray_seed
            scarp_radius = crater.scarp_radius if scarp_radius is None else scarp_radius
            scarp_height = crater.scarp_height if scarp_height is None else scarp_height
            scarp_width = crater.scarp_width if scarp_width is None else scarp_width

        if morphology is None and isinstance(crater, MorphologyCrater):
            morphology = crater.morphology
        if not isinstance(morphology, Morphology):
            morphology = Morphology.maker(morphology, **kwargs)
        crater = super().maker(crater=crater, morphology=morphology, monte_carlo=monte_carlo, **kwargs)
        monte_carlo = monte_carlo if monte_carlo is not None else morphology.scaling.monte_carlo
        compute_nominal = not monte_carlo
        rng = morphology.rng

        # Fast path: when no explicit morphometry overrides are passed and the standard BasicMoon volume solver is used,
        # sample all morphometric parameters and solve ejecta volume balance in a single Rust call.
        if (
            floor_elevation is None
            and floor_radius is None
            and wall_curvature is None
            and floor_blend is None
            and rim_width is None
            and rim_height is None
            and frac_ejrim is None
            and ejprofile is None
            and peak_height is None
            and peak_width is None
            and peak_ring_radius is None
            and floor_tilt is None
            and floor_tilt_bearing is None
            and scarp_radius is None
            and scarp_height is None
            and scarp_width is None
            and type(morphology).estimate_volume is BasicMoonMorphology.estimate_volume
        ):
            ej_trunc = 20.0 if morphology.ejecta_truncation is None else float(morphology.ejecta_truncation)
            seed = 0 if compute_nominal else int(rng.integers(0, 2**63))
            (
                rim_height,
                rim_width,
                floor_elevation,
                floor_radius,
                wall_curvature,
                floor_blend,
                frac_ejrim,
                ejprofile,
                peak_height,
                peak_width,
                peak_ring_radius,
                floor_tilt,
                floor_tilt_bearing,
                scarp_radius,
                scarp_height,
                scarp_width,
            ) = basicmoon_bindings.sample_basicmoon_morphometry(
                float(crater.diameter),
                str(crater.morphology_type),
                float(morphology.valid_diameter_range[0]),
                float(morphology.valid_diameter_range[1]),
                bool(compute_nominal),
                bool(conserve_volume),
                bool(type(morphology).peak_in_profile),
                ej_trunc,
                seed,
            )
            kwargs.update(
                rim_height=rim_height,
                rim_width=rim_width,
                floor_elevation=floor_elevation,
                floor_radius=floor_radius,
                wall_curvature=wall_curvature,
                floor_blend=floor_blend,
                frac_ejrim=frac_ejrim,
                ejprofile=ejprofile,
                peak_height=peak_height,
                peak_width=peak_width,
                peak_ring_radius=peak_ring_radius,
                peak_center_distance=0.0 if peak_center_distance is None else peak_center_distance,
                peak_center_bearing=0.0 if peak_center_bearing is None else peak_center_bearing,
                peak_elongation=1.0 if peak_elongation is None else peak_elongation,
                peak_elongation_bearing=0.0 if peak_elongation_bearing is None else peak_elongation_bearing,
                peak_seed=0 if peak_seed is None else int(peak_seed),
                hfield_seed=None if hfield_seed is None else int(hfield_seed),
                ray_seed=None if ray_seed is None else int(ray_seed),
                floor_tilt=floor_tilt,
                floor_tilt_bearing=floor_tilt_bearing,
                scarp_radius=scarp_radius,
                scarp_height=scarp_height,
                scarp_width=scarp_width,
            )
            return cls(crater=crater, morphology=morphology, **kwargs)

        # The following are derived based on fitting profiles to fresh craters (Minton et al. 2026 in prep). The floor elevation,
        # rim height, rim width, floor radius, wall curvature and floor blend relations are the fits of the ringless baseline
        # profiles of the fresh craters (Lunar_Morphometry_Revisited: scripts/hfield_baseline.py and heteroskedastic_fit.py,
        # data/morphometry_params.json), with the scatter between craters separated from their measurement uncertainty and
        # modeled as normal or lognormal, whichever fits better. Outside the range of diameters of the data (x_min, x_max) they are
        # extrapolated by geometric similarity. Wall curvature and floor blend only smooth the profile. Multiring basins are not
        # part of these fits.

        floor_elevation_params = _FLOOR_ELEVATION_PARAMS
        rim_height_params = _RIM_HEIGHT_PARAMS
        rim_width_params = _RIM_WIDTH_PARAMS
        min_radius_fraction = _MIN_RADIUS_FRACTION
        floor_radius_params = _FLOOR_RADIUS_PARAMS
        wall_curvature_params = _WALL_CURVATURE_PARAMS
        floor_blend_params = _FLOOR_BLEND_PARAMS
        peak_height_params = _PEAK_HEIGHT_PARAMS
        peak_width_params = _PEAK_WIDTH_PARAMS
        args = {}
        diameter_m = min(max(crater.diameter, morphology.valid_diameter_range[0]), morphology.valid_diameter_range[1])
        fcorrection = crater.diameter / diameter_m

        if crater.morphology_type in ["complex", "transitional", "basin", "multiring", "peakring", "ring"]:
            fit_category = "non-simple"
        else:
            fit_category = "simple"

        top_diameter = rim_height_params["non-simple"]["x_max"]
        if crater.morphology_type == "multiring":
            frac_ejrim = _MULTIRING_EJECTA["frac_ejrim"] if frac_ejrim is None else frac_ejrim
            ejprofile = _MULTIRING_EJECTA["ejprofile"] if ejprofile is None else ejprofile

        # The scatter of the rim height and that of the floor depth are correlated (_RIM_FLOOR_CORRELATION)
        rim_deviate = floor_deviate = None
        if not compute_nominal and (rim_height is None or floor_elevation is None):
            rho = _RIM_FLOOR_CORRELATION[fit_category]
            rim_deviate, independent = rng.standard_normal(2)
            floor_deviate = rho * rim_deviate + math.sqrt(1.0 - rho**2) * independent

        if rim_height is None:
            if fit_category == "non-simple" and crater.diameter > top_diameter:
                min_rim = (
                    min_radius_fraction["rim_height"][fit_category]
                    * 0.5
                    * top_diameter
                    * (crater.diameter / top_diameter) ** _NON_SIMPLE_VERTICAL_SLOPE
                )
                rim_fcorr = fcorrection**_NON_SIMPLE_VERTICAL_SLOPE
            else:
                min_rim = min_radius_fraction["rim_height"][fit_category] * 0.5 * crater.diameter
                rim_fcorr = fcorrection
            rim_height = max(
                sample_logfit_heteroskedastic(
                    diameter_m, compute_nominal=compute_nominal, deviate=rim_deviate, **rim_height_params[fit_category]
                )[0]
                * rim_fcorr,
                min_rim,
            )
        args["rim_height"] = rim_height

        if rim_width is None:
            rim_width = max(
                sample_logfit_heteroskedastic(
                    diameter_m, compute_nominal=compute_nominal, rng=rng, **rim_width_params[fit_category]
                )[0]
                * fcorrection,
                min_radius_fraction["rim_width"][fit_category] * 0.5 * crater.diameter,
            )
        args["rim_width"] = rim_width

        # Try to approximately conserve volume when setting the ejecta thickness at the rim value
        args["ejprofile"] = _EJPROFILE if ejprofile is None else ejprofile

        # This is an initial guess of the ejecta rim. We will adjust it later by integrating the volume of the crater and ejecta profiles
        # The ejecta parameters are not well determined by crater profiles (the topography near the rim mixes structural uplift,
        # ejecta and inherited terrain); the volume budget of fresh craters supports an ejecta thickness at the rim of ~0.3 of the
        # rim height with a -3 power law fall-off (_EJPROFILE), which volume conservation then adjusts
        if frac_ejrim is None:
            frac_ejrim = _FRAC_EJRIM if rim_height > 0.0 else 0.0
        args["frac_ejrim"] = min(max(frac_ejrim, 0.0), 1.0)

        if floor_elevation is None:
            floor_fcorr = (
                fcorrection**_NON_SIMPLE_VERTICAL_SLOPE
                if fit_category == "non-simple" and crater.diameter > top_diameter
                else fcorrection
            )
            floor_elevation = (
                -sample_logfit_heteroskedastic(
                    diameter_m, compute_nominal=compute_nominal, deviate=floor_deviate, **floor_elevation_params[fit_category]
                )[0]
                * floor_fcorr
            )
            floor_elevation = min(floor_elevation, 0.0)
        args["floor_elevation"] = floor_elevation

        if floor_radius is None:
            floor_radius = max(
                sample_logfit_heteroskedastic(
                    diameter_m, compute_nominal=compute_nominal, rng=rng, **floor_radius_params[fit_category]
                )[0]
                * fcorrection,
                min_radius_fraction["floor_radius"][fit_category] * 0.5 * crater.diameter,
            )
        args["floor_radius"] = min(floor_radius, 0.8 * crater.radius)

        # The peak opens into a peak ring as craters grow (see peak_ring_layout). Complex craters follow the central-peak fit
        # below 200 km and blend smoothly across 200-300 km into a Gaussian peak ring of azimuthal-mean height
        # _PEAK_RING_HEIGHT_RELIEF * relief, while the ring width transitions to that of Schrodinger (_PEAK_RING_WIDTH * R).
        peaked = crater.morphology_type in ("complex", "multiring")
        if peak_height is None:
            if peaked:
                central_height = max(
                    sample_logfit_heteroskedastic(
                        diameter_m, compute_nominal=compute_nominal, rng=rng, **peak_height_params[fit_category]
                    )[0],
                    0.0,
                )
                ring_fraction, _ = peak_ring_layout(crater.diameter)
                if ring_fraction > 0.0:
                    ring_height = _PEAK_RING_HEIGHT_RELIEF * max(rim_height - floor_elevation, 0.0)
                    if not compute_nominal:
                        ring_height *= math.exp(_PEAK_RING_HEIGHT_SIGMA_LN * rng.standard_normal())
                    peak_height = (1.0 - ring_fraction) * central_height + ring_fraction * ring_height
                else:
                    peak_height = central_height
            else:
                peak_height = 0.0
        args["peak_height"] = peak_height

        if peak_width is None:
            if peaked:
                central_width = max(
                    sample_logfit_heteroskedastic(
                        diameter_m, compute_nominal=compute_nominal, rng=rng, **peak_width_params[fit_category]
                    )[0],
                    0.0,
                )
                ring_fraction, _ = peak_ring_layout(crater.diameter)
                peak_width = (1.0 - ring_fraction) * central_width + ring_fraction * _PEAK_RING_WIDTH * crater.radius
            else:
                peak_width = 0.0
        args["peak_width"] = peak_width
        if peak_ring_radius is None:
            peak_ring_radius = 0.0
            if args["peak_height"] > 0.0:
                _, peak_ring_radius = peak_ring_layout(crater.diameter, rng=None if compute_nominal else rng)
        args["peak_ring_radius"] = peak_ring_radius
        args["peak_center_distance"] = 0.0 if peak_center_distance is None else peak_center_distance
        args["peak_center_bearing"] = 0.0 if peak_center_bearing is None else peak_center_bearing
        args["peak_elongation"] = 1.0 if peak_elongation is None else peak_elongation
        args["peak_elongation_bearing"] = 0.0 if peak_elongation_bearing is None else peak_elongation_bearing
        args["peak_seed"] = 0 if peak_seed is None else int(peak_seed)
        args["hfield_seed"] = None if hfield_seed is None else int(hfield_seed)
        args["ray_seed"] = None if ray_seed is None else int(ray_seed)
        # The floor is level (at the level of the crater's reference plane at its center), tilted by a random amount in a random
        # direction: a two-dimensional normal deviate with a standard deviation in each horizontal direction that falls with the
        # crater diameter (see _FLOOR_TILT_SIGMA). Nominal craters have a level floor, and simple craters, whose floor follows
        # the local topography (see `level_floor`), have no tilt.
        if floor_tilt is None or floor_tilt_bearing is None:
            if compute_nominal or crater.morphology_type == "simple":
                east, north = 0.0, 0.0
            else:
                sigma = _FLOOR_TILT_SIGMA[0] * (crater.diameter / _FLOOR_TILT_SIGMA[2]) ** _FLOOR_TILT_SIGMA[1]
                east, north = sigma * rng.standard_normal(2)
            if floor_tilt is None:
                floor_tilt = float(np.hypot(east, north))
            if floor_tilt_bearing is None:
                floor_tilt_bearing = float(np.degrees(np.arctan2(east, north)) % 360.0)
        args["floor_tilt"] = float(floor_tilt)
        args["floor_tilt_bearing"] = float(floor_tilt_bearing)

        if wall_curvature is None:
            wall_curvature = min(
                max(
                    sample_logfit_heteroskedastic(
                        diameter_m, compute_nominal=compute_nominal, rng=rng, **wall_curvature_params[fit_category]
                    )[0],
                    0.0,
                ),
                1.0,
            )

        args["wall_curvature"] = wall_curvature

        if floor_blend is None:
            floor_blend = min(
                max(
                    sample_logfit_heteroskedastic(
                        diameter_m, compute_nominal=compute_nominal, rng=rng, **floor_blend_params[fit_category]
                    )[0],
                    0.0,
                ),
                1.0,
            )

        args["floor_blend"] = floor_blend

        # The ring scarp of multiring basins (see scarp_layout), scaled to the basin's own rim-to-floor relief
        if scarp_radius is None or scarp_height is None or scarp_width is None:
            layout = scarp_layout(
                crater.diameter,
                crater.morphology_type,
                rng=None if compute_nominal else rng,
                relief=rim_height - floor_elevation,
            )
            scarp_radius = layout[0] if scarp_radius is None else scarp_radius
            scarp_height = layout[1] if scarp_height is None else scarp_height
            scarp_width = layout[2] if scarp_width is None else scarp_width
        args["scarp_radius"] = scarp_radius
        args["scarp_height"] = scarp_height
        args["scarp_width"] = scarp_width

        kwargs = {**args, **kwargs}

        # Adjust the ejecta so that its volume matches the volume excavated by the crater. Only the ejecta parameters
        # (frac_ejrim and ejprofile) are changed; the rim height and the rest of the crater are never changed. The structural
        # uplift of the rim, (1 - frac_ejrim) * rim_height, is part of the crater, so its volume depends on frac_ejrim, and
        # (weakly, through the split of the rim between the crater and the ejecta) on the exponent. Rather than imposing hard
        # box limits on ejprofile, volume-conserving (frac_ejrim, ejprofile) pairs are scored by a smooth quadratic penalty in
        # logit(frac_ejrim) and ln(-ejprofile - 2) around their initial values, which smoothly resists pushing frac_ejrim too far
        # below or above 0.3 while keeping ejprofile away from the non-integrable -2 boundary.
        # Across peak-ring basins (250-500 km, _REBOUND_ONSET), mantle rebound progressively decouples the post-relaxation cavity
        # from the ejecta blanket, blending smoothly into _MULTIRING_EJECTA at 500 km (where multiring basins are fully exempt).
        has_scarp = bool(scarp_radius) and scarp_radius > 0.0
        rebound = 1.0 if has_scarp else _log_step(crater.diameter, _REBOUND_ONSET)
        if conserve_volume and rebound < 1.0 and type(morphology).estimate_volume is BasicMoonMorphology.estimate_volume:
            ej_trunc = 20.0 if morphology.ejecta_truncation is None else float(morphology.ejecta_truncation)
            solved_frac, solved_ejp = basicmoon_bindings.solve_ejecta_volume_balance(
                float(crater.radius),
                float(args["floor_elevation"]),
                float(args["floor_radius"]),
                float(args["wall_curvature"]),
                float(args["floor_blend"]),
                float(args["rim_width"]),
                float(args["rim_height"]),
                float(args["frac_ejrim"]),
                float(args["ejprofile"]),
                float(args["peak_height"]) if type(morphology).peak_in_profile else 0.0,
                float(args["peak_width"]),
                float(args["peak_ring_radius"]),
                float(args["scarp_radius"]),
                float(args["scarp_height"]),
                float(args["scarp_width"]),
                ej_trunc,
                float(rebound),
            )
            kwargs["frac_ejrim"] = solved_frac
            kwargs["ejprofile"] = solved_ejp
            return cls(crater=crater, morphology=morphology, **kwargs)

        crater = cls(
            crater=crater,
            morphology=morphology,
            **kwargs,
        )

        if conserve_volume and rebound < 1.0:
            params = SimpleNamespace(**{name: getattr(crater, name) for name in _PROFILE_PARAMETERS})
            if not type(morphology).peak_in_profile:
                params.peak_height = 0.0

            rim_area = 2 * np.pi * params.rim_height * params.radius**2
            frac0 = params.frac_ejrim
            frac_ref = min(max(frac0, 1e-3), 1.0 - 1e-3)
            logit0 = math.log(frac_ref / (1.0 - frac_ref))
            ej_ref = min(max(params.ejprofile, _EJPROFILE_LIMIT), _EJPROFILE_MAX)
            ln_p0 = math.log(-ej_ref - 2.0)

            def crater_volumes(fracs: NDArray[np.float64]) -> list[float]:
                """The volume of the crater part (negative where it excavates) for each rim thickness."""
                volumes = []
                for f in fracs:
                    params.frac_ejrim = f
                    volumes.append(morphology.estimate_volume(params, include_crater=True, include_ejecta=False))
                return volumes

            def candidate(frac_ejrim, excavated):
                """
                The exponent that balances the volume for a rim thickness, the remaining imbalance, and whether it excavates.

                The exponent is limited to [_EJPROFILE_LIMIT, _EJPROFILE_MAX]; the imbalance is the deposit plus the net volume
                of the crater part (`excavated`), relative to the crater part.
                """
                if excavated >= 0.0:
                    return np.nan, np.inf, False
                ejprofile = -2.0 - frac_ejrim * rim_area / -excavated if frac_ejrim > 0 else _EJPROFILE_LIMIT
                ejprofile = min(max(ejprofile, _EJPROFILE_LIMIT), _EJPROFILE_MAX)
                deposit = frac_ejrim * rim_area / (-ejprofile - 2)
                return ejprofile, abs(deposit + excavated) / -excavated, True

            if params.rim_height > 0.0:
                def balanced(imbalance: float) -> float:
                    """The imbalance, with one below 1e-9 (a balance to rounding error) as 0."""
                    return 0.0 if imbalance < 1e-9 else imbalance

                def penalty(f: float, ejp: float) -> float:
                    """Smooth prior cost in logit(frac_ejrim) and ln(-ejprofile - 2) around (frac0, ej0)."""
                    if not (0.0 < f < 1.0):
                        return math.inf
                    df = (math.log(f / (1.0 - f)) - logit0) / _FRAC_EJRIM_LOGIT_SIGMA
                    dp = (math.log(-ejp - 2.0) - ln_p0) / _EJPROFILE_LOG_SIGMA
                    return df * df + dp * dp

                def evaluate_grid(grid: NDArray[np.float64]):
                    """Best (frac_ejrim, ejprofile, imbalance, grid_index) on `grid`, or None if no point excavates."""
                    valid = []
                    for idx, (f, v) in enumerate(zip(grid, crater_volumes(grid))):
                        ejp, imb, ok = candidate(float(f), v)
                        if ok:
                            valid.append((balanced(imb), penalty(float(f), ejp), abs(float(f) - frac0), float(f), ejp, idx))
                    if not valid:
                        return None
                    imb, _, _, f_best, ejp_best, idx_best = min(valid)
                    return f_best, ejp_best, imb, idx_best

                def converge(f: float, ejprofile: float) -> tuple[float, float]:
                    """The exponent that balances the volume at rim thickness f, iterated from `ejprofile`, and the imbalance."""
                    imbalance = np.inf
                    for _ in range(_VOLUME_SOLVE_ITERATIONS):
                        params.ejprofile = ejprofile
                        updated, imbalance, excavates = candidate(f, crater_volumes(np.array([f]))[0])
                        if not excavates:
                            return ejprofile, np.inf
                        step, ejprofile = abs(updated - ejprofile), updated
                        if step <= _VOLUME_SOLVE_TOLERANCE:
                            break
                    return ejprofile, balanced(imbalance)

                # Coarse vectorized scan across (0, 1] followed by local refinement around the minimum and fixed-point convergence
                # of ejprofile at the chosen frac_ejrim.
                coarse = np.unique(np.concatenate(([frac_ref], np.linspace(0.01, 0.99, 50), [1.0])))
                best = evaluate_grid(coarse)
                if best is not None:
                    f_best, ejp_best, _, idx_best = best
                    for _ in range(2):
                        params.ejprofile = ejp_best
                        lo_f = float(coarse[max(0, idx_best - 1)])
                        hi_f = float(coarse[min(len(coarse) - 1, idx_best + 1)])
                        fine = np.unique(np.concatenate(([f_best], np.linspace(lo_f, hi_f, 25))))
                        refined = evaluate_grid(fine)
                        if refined is None:
                            break
                        prev_ejp = ejp_best
                        f_best, ejp_best, _, _ = refined
                        if abs(ejp_best - prev_ejp) <= 1e-3:
                            break
                    ejp_conv, imb_conv = converge(f_best, ejp_best)
                    if np.isfinite(imb_conv):
                        params.frac_ejrim, params.ejprofile = f_best, ejp_conv
                if rebound > 0.0:
                    f_bal = min(max(params.frac_ejrim, 1e-4), 1.0 - 1e-4)
                    f_mr = _MULTIRING_EJECTA["frac_ejrim"]
                    logit_blend = (1.0 - rebound) * math.log(f_bal / (1.0 - f_bal)) + rebound * math.log(f_mr / (1.0 - f_mr))
                    params.frac_ejrim = 1.0 / (1.0 + math.exp(-logit_blend))
                    ejp_bal = min(max(params.ejprofile, _EJPROFILE_LIMIT), _EJPROFILE_MAX)
                    ln_p_blend = (1.0 - rebound) * math.log(-ejp_bal - 2.0) + rebound * math.log(-_MULTIRING_EJECTA["ejprofile"] - 2.0)
                    params.ejprofile = -2.0 - math.exp(ln_p_blend)
            kwargs["ejprofile"] = params.ejprofile
            kwargs["frac_ejrim"] = params.frac_ejrim
            crater = cls(crater=crater, morphology=morphology, **kwargs)

        return crater

    @property
    def rim_height(self) -> float | None:
        """Original rim height of the crater in meters relative to the reference surface."""
        return self._fixed.rim_height

    @property
    def floor_elevation(self) -> float | None:
        """Original floor depth of the crater in meters relative to the reference surface."""
        return self._fixed.floor_elevation

    @property
    def floor_radius(self) -> float | None:
        """Original floor diameter of the crater in meters."""
        return self._fixed.floor_radius

    @property
    def wall_curvature(self) -> float | None:
        """A factor that controls the curvature of the crater wall (0 for straight walls, and 1.0 for very curvy walls). If None, it will be computed based on the morphology type and diameter."""
        return self._fixed.wall_curvature

    @property
    def floor_blend(self) -> float | None:
        """A factor that controls how sharply the wall and floor blend (0 for sharp floor-to-wall transition, 1.0 for gentle floor-to-wall transition)."""
        return self._fixed.floor_blend

    @property
    def rim_width(self) -> float | None:
        """The width of the crater rim in meters."""
        return self._fixed.rim_width

    @property
    def ejprofile(self) -> float | None:
        """Power law exponent for the ejecta thickness profile of the crater."""
        return self._fixed.ejprofile

    @property
    def peak_height(self) -> float | None:
        """Central peak height of the crater in meters relative to the reference surface. 0 for simple craters."""
        return self._fixed.peak_height

    @property
    def peak_width(self) -> float | None:
        """Central peak width of the crater in meters. 0 for simple craters."""
        return self._fixed.peak_width

    @property
    def peak_ring_radius(self) -> float | None:
        """Radius of peak ring in meters. 0 for central peaks."""
        return self._fixed.peak_ring_radius

    @property
    def peak_center_distance(self) -> float | None:
        """Distance of central peak/peak ring from crater center in meters."""
        return self._fixed.peak_center_distance

    @property
    def peak_center_bearing(self) -> float | None:
        """Bearing of the center of the central peak or peak ring from the crater center in degrees clockwise from north."""
        return self._fixed.peak_center_bearing

    @property
    def peak_elongation(self) -> float | None:
        """Ratio of the long to the short axis of the central peak (used by realmoon)."""
        return self._fixed.peak_elongation

    @property
    def peak_elongation_bearing(self) -> float | None:
        """Bearing of the long axis of the central peak in degrees clockwise from north (used by realmoon)."""
        return self._fixed.peak_elongation_bearing

    @property
    def level_floor(self) -> bool:
        """
        Whether the crater's floor is level (tilted by `floor_tilt`) rather than following its reference plane.

        True for craters with a flat floor (all but simple craters); a simple crater (a bowl) follows the local topography.
        """
        return self.morphology_type != "simple"

    @property
    def floor_tilt(self) -> float | None:
        """Tilt of the crater floor from level in degrees (relative to the level of its reference plane at its center)."""
        return self._fixed.floor_tilt

    @property
    def floor_tilt_bearing(self) -> float | None:
        """Bearing the crater floor descends towards in degrees clockwise from north."""
        return self._fixed.floor_tilt_bearing

    @property
    def peak_seed(self) -> int | None:
        """Seed of the noise of the central peak or peak ring (used by realmoon)."""
        return self._fixed.peak_seed

    @property
    def hfield_seed(self) -> int | None:
        """Seed of the rim outline, field of variation, wall levels and ring scarp variation (used by realmoon)."""
        return self._fixed.hfield_seed

    @property
    def ray_seed(self) -> int | None:
        """Seed of the ray pattern of the crater's ejecta, or None to draw one when the crater is formed."""
        return self._fixed.ray_seed

    @property
    def scarp_radius(self) -> float | None:
        """Radius of the crest of the ring scarp (the nested ring fault of a multiring basin) in meters. 0 for no scarp."""
        return self._fixed.scarp_radius

    @property
    def scarp_height(self) -> float | None:
        """Height of the crest of the ring scarp above the rest of the profile in meters."""
        return self._fixed.scarp_height

    @property
    def scarp_width(self) -> float | None:
        """Width of the inward-facing face of the ring scarp in meters."""
        return self._fixed.scarp_width

    @property
    def has_scarp(self) -> bool:
        """Whether the crater has a ring scarp (a multiring basin)."""
        return bool(self.scarp_radius) and self.scarp_radius > 0.0

    @property
    def frac_ejrim(self) -> float | None:
        """Ejecta rim thickness of the crater in meters."""
        return self._var._frac_ejrim


@Morphology.register("basicmoon")
class BasicMoonMorphology(Morphology):
    """
    An operations class for computing the morphology of a crater and applying it to a surface mesh.
    """

    # Whether the central peak is part of the crater's profile (the Gaussian peak of the basic profile), and so of the volume
    # the ejecta is balanced against. A morphology that builds its peak separately, with a volume of its own taken from the
    # crater floor, sets this to False.
    peak_in_profile = True

    def __init__(
        self,
        surface: Surface | str | None = None,
        ejecta_truncation: FloatLike | None = None,
        dorays: bool | None = None,
        do_rays: bool | None = None,
        fe: FloatLike | None = None,
        deg_rb: FloatLike | None = None,
        deg_psi_1: FloatLike | None = None,
        deg_psi_2: FloatLike | None = None,
        deg_delta: FloatLike | None = None,
        deg_kv1: FloatLike | None = None,
        deg_neq1: FloatLike | None = None,
        deg_eta: FloatLike | None = None,
        deg_gamma: FloatLike | None = None,
        deg_beta: FloatLike | None = None,
        deg_kd1: FloatLike | None = None,
        ejecta_soften_factor: FloatLike | None = None,
        ray_nmax: int | None = None,
        ray_npatt: int | None = None,
        ray_reduction: FloatLike | None = None,
        ray_p: FloatLike | None = None,
        ray_q: int | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        **kwargs: Any,
    ):
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        surface : str or Surface, optional
            The name of a Surface object, or an instance of Surface, to be associated the morphology model.
        ejecta_truncation : float, optional
            The relative distance from the rim of the crater to truncate the ejecta blanket, default is None, which will compute a
            truncation distance based on where the ejecta thickness reaches a small value.
        do_rays : bool, optional
            A flag to determine if the ray pattern should be used instead of the homogeneous ejecta blanket (alias: ``dorays``). Default is False.
        rng : cratermaker.Rng | None
            |rng|
        rng_seed : int, optional
            |rng_seed|
        rng_state : dict, optional
            |rng_state|
        **kwargs : Any
            |kwargs|
        """
        if do_rays is not None and dorays is not None and do_rays != dorays:
            raise ValueError("Specify only one of 'do_rays' or 'dorays', not both.")
        elif dorays is not None and do_rays is None:
            from cratermaker.utils.general_utils import _warn_deprecated

            _warn_deprecated("dorays", "do_rays", external_only=True)
        rays_val = do_rays if do_rays is not None else (dorays if dorays is not None else False)
        object.__setattr__(self, "_ejecta_truncation", None)
        object.__setattr__(self, "_fe", float(basicmoon_bindings.DEFAULT_DEGRADATION_FE))
        object.__setattr__(self, "_deg_rb", float(basicmoon_bindings.DEFAULT_DEG_RB))
        object.__setattr__(self, "_deg_psi_1", float(basicmoon_bindings.DEFAULT_DEG_PSI_1))
        object.__setattr__(self, "_deg_psi_2", float(basicmoon_bindings.DEFAULT_DEG_PSI_2))
        object.__setattr__(self, "_deg_delta", float(basicmoon_bindings.DEFAULT_DEG_DELTA))
        object.__setattr__(self, "_deg_kv1", float(basicmoon_bindings.DEFAULT_DEG_KV1))
        object.__setattr__(self, "_deg_neq1", float(basicmoon_bindings.DEFAULT_DEG_NEQ1))
        object.__setattr__(self, "_deg_eta", float(basicmoon_bindings.DEFAULT_DEG_ETA))
        object.__setattr__(self, "_deg_gamma", float(basicmoon_bindings.DEFAULT_DEG_GAMMA))
        object.__setattr__(self, "_deg_beta", float(basicmoon_bindings.DEFAULT_DEG_BETA))
        object.__setattr__(self, "_deg_kd1", None)
        object.__setattr__(self, "_ejecta_soften_factor", float(basicmoon_bindings.DEFAULT_EJECTA_SOFTEN_FACTOR))
        object.__setattr__(self, "_ray_nmax", int(basicmoon_bindings.DEFAULT_RAY_NMAX))
        object.__setattr__(self, "_ray_npatt", int(basicmoon_bindings.DEFAULT_RAY_NPATT))
        object.__setattr__(self, "_ray_reduction", float(basicmoon_bindings.DEFAULT_RAY_REDUCTION))
        object.__setattr__(self, "_ray_p", float(basicmoon_bindings.DEFAULT_RAY_P))
        object.__setattr__(self, "_ray_q", int(basicmoon_bindings.DEFAULT_RAY_Q))
        object.__setattr__(self, "_node", None)
        self.ejecta_truncation = ejecta_truncation
        self.dorays = rays_val
        for name, val in (
            ("fe", fe),
            ("deg_rb", deg_rb),
            ("deg_psi_1", deg_psi_1),
            ("deg_psi_2", deg_psi_2),
            ("deg_delta", deg_delta),
            ("deg_kv1", deg_kv1),
            ("deg_neq1", deg_neq1),
            ("deg_eta", deg_eta),
            ("deg_gamma", deg_gamma),
            ("deg_beta", deg_beta),
            ("deg_kd1", deg_kd1),
            ("ejecta_soften_factor", ejecta_soften_factor),
            ("ray_nmax", ray_nmax),
            ("ray_npatt", ray_npatt),
            ("ray_reduction", ray_reduction),
            ("ray_p", ray_p),
            ("ray_q", ray_q),
        ):
            if val is not None:
                setattr(self, name, val)

        super().__init__(surface=surface, rng=rng, rng_seed=rng_seed, rng_state=rng_state, **kwargs)
        return

    @property
    def do_rays(self) -> bool:
        """Alias for :py:attr:`dorays`."""
        return self.dorays

    @do_rays.setter
    def do_rays(self, value: bool) -> None:
        self.dorays = value

    def __str__(self) -> str:
        str_repr = super().__str__()
        if self.ejecta_truncation is not None:
            str_repr += f"Ejecta Truncation: {self.ejecta_truncation:.2f} * crater.radius\n"
        else:
            str_repr += "Ejecta Truncation: Off\n"
        str_repr += f"Ejecta Rays: {self.dorays}\n"
        return str_repr

    # The compiled function that forms a batch of craters of this model's crater type. Models with a different crater type
    # override this.
    _form_craters_binding = staticmethod(basicmoon_bindings.form_craters)

    # The critical angle used for slope collapse after a crater forms, in degrees. The interiors of fresh lunar craters measured
    # with the same mesh gradient (Lunar_Morphometry_Revisited, scripts/interior_slopes.py) sit at the angle of repose, about 35
    # degrees on their walls, but rarely exceed 40 degrees (0.1% of the interior of simple craters at the SLDEM spacing), so
    # collapse removes only slopes steeper than real craters have.
    _CRITICAL_SLOPE_ANGLE = 40.0

    def form_crater(self, crater: Crater, **kwargs: Any) -> None:
        """
        Form a crater and its ejecta blanket on the surface.

        This alters the face and node elevations and the ejecta thickness of the surface around the crater: the crater is drawn
        relative to a reference plane fitted to the pre-impact surface, the ejecta is scaled to conserve volume (if
        `conserve_volume` is set), the pre-existing surface is degraded by ejecta burial and by the crater's degradation function,
        and steep slopes are collapsed (if `do_slope_collapse` is set).

        A crater whose shape removes no net volume from the surface mesh is not formed, and is not recorded by the counting
        component. This happens to some craters that are only a few faces across, where the sampled rim uplift outweighs the
        sampled bowl, and keeps the craters and their ejecta from adding volume to the surface.

        Parameters
        ----------
        crater : Crater
            The crater object to be formed.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        This is a wrapper for a compiled Rust function that runs the whole formation sequence in a single call.
        """
        self.form_craters([crater], **kwargs)
        return

    def form_craters(self, craters: list[Crater], **kwargs: Any) -> None:
        """
        Form a batch of craters whose regions do not overlap.

        Each crater is formed as described in `form_crater`. The bookkeeping that must happen in order (drawing each crater's
        random numbers, and then recording the craters that were formed with the counting component) is done one crater at a
        time in Python, and all of the craters are formed in parallel by a single compiled call in between. Because their
        regions do not overlap, the result is the same as forming them one after another.

        Parameters
        ----------
        craters : list of Crater
            The craters to be formed. Their regions (see `overlap_function`) must not share any faces or nodes.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        This is a wrapper for a compiled Rust function that forms the craters in parallel.
        """
        formed = []
        regions = []
        ray_seeds = []
        for crater in craters:
            if not isinstance(crater, Crater):
                raise TypeError("crater must be an instance of Crater")
            if not isinstance(crater, self._CraterType):
                crater = self.Crater.maker(crater=crater, **kwargs)
            if not crater.emplaceable:
                continue

            # Ejecta thinner at the rim than the smallest length the surface represents (as from a vanishingly low rim) is not
            # part of the crater: the crater's region does not reach it (see `rmax`), and scaling it to conserve volume would
            # pile the excavated volume onto the faces just outside the rim
            if crater.frac_ejrim * crater.rim_height < self.surface.smallest_length:
                crater.frac_ejrim = 0.0

            region = crater.crater_region
            crater_area = math.pi * region.radius**2

            # Skip craters that are smaller than the face they are centered on
            if crater_area <= self.surface.face_area[crater.face_index]:
                crater.reset()
                continue

            # The crater and ejecta are computed on the same set of faces and nodes
            ejecta_region = crater.ejecta_region
            if ejecta_region is not None and ejecta_region is not region:
                if ejecta_region.n_face != region.n_face or ejecta_region.n_node != region.n_node:
                    raise ValueError("The crater and ejecta regions of a crater must contain the same faces and nodes")

            # Any crater data that is generated lazily from the random number generator must exist before the ray seed is drawn,
            # so that random numbers are drawn in the same order as when the crater shape was computed in Python
            self._prepare_crater(crater)

            formed.append(crater)
            regions.append(region)
            if not self.dorays:
                ray_seeds.append(None)
            else:
                ray_seeds.append(crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1)))

        if not formed:
            return

        self._finalize_prepared_craters(formed)

        surface = regions[0].surface
        surface._prepare_regions_batch(regions)
        if "regolith_thickness" not in surface.uxds.data_vars:
            if "ejecta_thickness" in surface.uxds.data_vars:
                surface._uxds = surface._uxds.rename({"ejecta_thickness": "regolith_thickness"})
                if surface._uxds["regolith_thickness"].attrs.get("long_name") == "ejecta thickness":
                    surface._uxds["regolith_thickness"].attrs["long_name"] = "regolith thickness"
            else:
                surface._add_new_data("regolith_thickness", long_name="regolith thickness", units="m", data=0.0, isfacedata=True)
        variables = surface.uxds.variables

        def _global_indices(indices, n_total):
            if isinstance(indices, slice):
                indices = np.arange(n_total)[indices]
            return np.ascontiguousarray(indices, dtype=np.int64)

        subsurface = getattr(surface, "_subsurface", None)
        comp_stack = (
            subsurface._composition._stack
            if subsurface is not None
            and subsurface._composition is not None
            and subsurface._composition.n_materials > 0
            else None
        )

        crater_ages = None
        crater_melt_fractions = None
        crater_distances_from_local = None
        crater_projectile_diameters = None
        crater_impact_velocities = None
        crater_names = None
        g_target = None
        if comp_stack is not None:
            crater_ages = [float(c.time) if c.time is not None else None for c in formed]
            crater_names = [str(c.name) if getattr(c, "name", None) is not None else None for c in formed]
            g_target = float(getattr(getattr(surface, "target", None), "gravity", 1.62))
            if comp_stack.has_glass_production:
                crater_projectile_diameters = [
                    float(c.projectile_diameter) if c.projectile_diameter is not None else 0.05 * float(c.diameter)
                    for c in formed
                ]
                crater_impact_velocities = [
                    float(c.projectile_velocity) if c.projectile_velocity is not None else 18.3e3
                    for c in formed
                ]
                e_melt = subsurface._composition._glass_melt_energy or 3.4e6
                crater_melt_fractions = [
                    min(1.0, max(0.0, 2.9 * (e_melt**-0.85) * (di**0.66) * (g_target**0.66) * (vi**0.37)))
                    for di, vi in zip(crater_projectile_diameters, crater_impact_velocities, strict=False)
                ]
                local_loc = getattr(surface, "local_location", None)
                if local_loc is not None and formed:
                    dists = surface.compute_distances(
                        np.asarray([c.location for c in formed], dtype=np.float64),
                        local_loc,
                    )
                    crater_distances_from_local = [float(d) for d in np.atleast_1d(dists)]

        ray_rotations = [
            self._resolve_ray_rotation_rad(c, rseed, surface) for c, rseed in zip(formed, ray_seeds, strict=True)
        ]

        results = self._form_craters_binding(
            craters=formed,
            regions=regions,
            face_indices=[_global_indices(region.face_indices, surface.n_face) for region in regions],
            node_indices=[_global_indices(region.node_indices, surface.n_node) for region in regions],
            ray_seeds=ray_seeds,
            ray_rotations=ray_rotations,
            face_elevation=variables["face_elevation"].data,
            node_elevation=variables["node_elevation"].data,
            regolith_thickness=variables["regolith_thickness"].data,
            conserve_volume=kwargs.get("conserve_volume", self.conserve_volume),
            critical_slope=float(np.tan(np.deg2rad(self._CRITICAL_SLOPE_ANGLE))) if self.do_slope_collapse else None,
            regolith_sources=self.regolith_sources,
            composition=comp_stack,
            crater_ages=crater_ages,
            crater_melt_fractions=crater_melt_fractions,
            crater_distances_from_local=crater_distances_from_local,
            crater_projectile_diameters=crater_projectile_diameters,
            crater_impact_velocities=crater_impact_velocities,
            gravity=g_target,
            crater_names=crater_names,
            fe=self.fe,
            degradation_params=self._degradation_params_dict(),
            ray_params=self._ray_params_dict(),
            ejecta_soften_factor=self.ejecta_soften_factor,
        )

        _retry_depth = int(kwargs.pop("_volume_retry_depth", 0))
        _max_volume_retries = 5

        for crater, _region, (excavated_volume, conservation_factor) in zip(formed, regions, results, strict=True):
            # A crater that removes no net volume on the mesh is not formed, and is not recorded. This is expected of a crater the
            # mesh barely resolves; for a well-resolved crater, silently redraw fresh morphometry/H-field parameters before giving up.
            if conservation_factor is None and crater.diameter >= _SKIP_WARNING_FACES * math.sqrt(
                self.surface.face_area[crater.face_index]
            ):
                if _retry_depth < _max_volume_retries:
                    redraw_kwargs: dict[str, Any] = {
                        "diameter": crater.diameter,
                        "location": crater.location,
                        "time": crater.time,
                        "morphology_type": crater.morphology_type,
                        "morphology": self,
                    }
                    if getattr(crater, "name", None) is not None:
                        redraw_kwargs["name"] = crater.name
                    if getattr(crater, "projectile_velocity", None) is not None:
                        redraw_kwargs["projectile_velocity"] = crater.projectile_velocity
                    if getattr(crater, "projectile_angle", None) is not None:
                        redraw_kwargs["angle"] = crater.projectile_angle
                    crater.reset()
                    redrawn = self.Crater.maker(**redraw_kwargs)
                    self.form_craters([redrawn], _volume_retry_depth=_retry_depth + 1, **kwargs)
                    continue
                warnings.warn(
                    f"A crater {crater.diameter / 1e3:.3g} km across at {crater.location} was not formed after "
                    f"{_max_volume_retries} retries: its shape relative to its reference plane removes no net volume "
                    f"({excavated_volume:.3g} m3), so its ejecta could not balance it",
                    stacklevel=2,
                )
            if conservation_factor is not None:
                self._scale_ejecta_rim(crater, conservation_factor)
                # Record the crater to the counting layer, in emplacement order. This does not depend on the surface elevation
                # or ejecta thickness, so it can be done after the batch is formed.
                if self.counting is not None:
                    self.counting.add(crater, add_to_observed=self.save_observed, add_to_emplaced=self.save_emplaced, **kwargs)
            # Remove the saved regions now that the crater has been processed
            crater.reset()
        return

    def _prepare_crater(self, crater: BasicMoonCrater) -> None:
        """
        Generate any crater data that is created lazily from the morphology's random number generator.

        This is called by `form_craters` before it draws any random numbers of its own. Models whose craters draw random numbers
        on first access to some of their data override this to access that data, in the order the compiled `form_craters` reads
        it. The basic model has no such data.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater about to be formed.
        """
        return

    def _finalize_prepared_craters(self, craters: list[BasicMoonCrater]) -> None:
        """Finalize any batched crater preparations (e.g., parallel texture finishing) before Rust `form_craters`."""
        return

    def crater_profile(
        self,
        crater: BasicMoonCrater,
        radial_distances: ArrayLike,
        bearings: ArrayLike | None = None,
        reference_elevations: ArrayLike | None = None,
        crater_cls: type[Crater] = BasicMoonCrater,
        profile_func: Callable = basicmoon_bindings.basicmoon_profile,
        include_crater: bool = True,
        include_ejecta: bool = False,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Compute the crater profile elevation at a given radial distance.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the crater profile.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike, optional.
            Bearings (in degrees) corresponding to the radial distances for profiles that are non-axisymmetric.
        reference_elevations : ArrayLike, optional
            Reference elevation values to be modified by the crater profile.
        crater_cls : type[Crater], optional
            The class of the crater type used. If the crater object doesn't match, then it is cast as this type. Default is BasicMoonCrater.
        profile_func: Callable, optional
            The backend function used to draw the crater profile. Default is the basicmoon_profile from the basicmoon_bindings Rust library.
        include_crater : bool, optional
            Draws the crater profile without the ejecta. Default is True.
        include_ejecta : bool, optional
            Draws the ejecta profile without the crater. Default is False.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        elevation : NDArray[np.float64]
            The computed crater elevation profile at each radial point.

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        if not isinstance(crater, crater_cls):
            crater = crater_cls.maker(crater, morphology=self)
        if reference_elevations is None:
            reference_elevations = np.zeros_like(radial_distances)

        if np.isscalar(radial_distances):
            radial_distances = np.array([radial_distances], dtype=np.float64)
        elif isinstance(radial_distances, (list | tuple)):
            radial_distances = np.array(radial_distances, dtype=np.float64)

        # flatten r to 1D array
        orig_shape = radial_distances.shape
        radial_distances = np.ravel(radial_distances)
        reference_elevations = np.ravel(reference_elevations)
        if bearings is None:
            bearings = np.zeros_like(radial_distances)
        else:
            bearings = np.ravel(np.radians(bearings))

        elevation = profile_func(
            radial_distances=radial_distances,
            bearings=bearings,
            reference_elevations=reference_elevations,
            crater=crater,
            include_crater=include_crater,
            include_ejecta=include_ejecta,
        )
        elevation = np.array(elevation, dtype=np.float64)
        elevation = np.reshape(elevation, orig_shape)

        return elevation

    def ejecta_profile(
        self,
        crater: BasicMoonCrater,
        radial_distances: ArrayLike,
        bearings: ArrayLike | None = None,
        crater_cls: type[Crater] = BasicMoonCrater,
        profile_func: Callable = basicmoon_bindings.basicmoon_profile,
        **kwargs: Any,
    ) -> NDArray[np.float64]:
        """
        Compute the ejecta elevation profile at a given radial distance.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ejecta profile.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike, optional.
            Bearings (in degrees) corresponding to the radial distances for profiles that are non-axisymmetric.
        crater_cls : type[Crater], optional
            The class of the crater type used. If the crater object doesn't match, then it is cast as this type. Default is BasicMoonCrater.
        profile_func: Callable, optional
            The backend function used to draw the crater profile. Default is the basicmoon_profile from the basicmoon_bindings Rust library.
        kwargs : Any
            |kwargs|

        Returns
        -------
        elevation : NDArray[np.float64]
            The computed ejecta profile at each radial point.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        return self.crater_profile(
            crater=crater,
            radial_distances=radial_distances,
            bearings=bearings,
            crater_cls=crater_cls,
            profile_func=profile_func,
            include_crater=False,
            include_ejecta=True,
            **kwargs,
        )

    def _resolve_ray_rotation_rad(
        self,
        crater: BasicMoonCrater,
        ray_seed: int | None,
        surface: Surface | None = None,
    ) -> float:
        """Return clockwise ray rotation in radians from explicit `ray_rotation` or `ray_target`."""
        if getattr(crater, "ray_rotation", None) is not None:
            return math.radians(float(crater.ray_rotation)) % (2.0 * math.pi)
        ray_target = getattr(crater, "ray_target", None)
        if ray_target is None or ray_seed is None:
            return 0.0
        surf = surface if surface is not None else self.surface
        if surf is None or crater.location is None:
            return 0.0
        target_loc = validate_and_normalize_location(ray_target)
        target_arr = np.asarray(target_loc, dtype=np.float64)
        r_target = float(np.atleast_1d(surf.compute_distances(target_arr, crater.location))[0])
        b_target_deg = float(np.atleast_1d(surf.compute_bearings(target_arr, crater.location))[0])
        r_eval = float(np.clip(r_target, 2.5 * float(crater.radius), 0.95 * float(self.fe) * float(crater.radius)))

        ray_params = self._ray_params_dict()
        coarse_phi = np.linspace(0.0, 2.0 * np.pi, 3600, endpoint=False, dtype=np.float64)
        coarse_r = np.full_like(coarse_phi, r_eval)
        coarse_int = np.asarray(
            basicmoon_bindings.ray_intensity(
                coarse_r, coarse_phi, float(crater.diameter), int(ray_seed), fe=self.fe, ray_params=ray_params
            ),
            dtype=np.float64,
        )
        phi0 = float(coarse_phi[int(np.argmax(coarse_int))])

        fine_phi = (phi0 + np.linspace(-0.002, 0.002, 201, dtype=np.float64)) % (2.0 * np.pi)
        fine_r = np.full_like(fine_phi, r_eval)
        fine_int = np.asarray(
            basicmoon_bindings.ray_intensity(
                fine_r, fine_phi, float(crater.diameter), int(ray_seed), fe=self.fe, ray_params=ray_params
            ),
            dtype=np.float64,
        )
        phi_peak = float(fine_phi[int(np.argmax(fine_int))])
        return (math.radians(b_target_deg) - phi_peak) % (2.0 * math.pi)

    def ejecta_distribution(
        self, crater, radial_distances: ArrayLike, bearings: ArrayLike
    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """
        Compute the ejecta thickness distribution modulated by ray patterns.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ejecta distribution.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings : ArrayLike
            Angular bearingss from the crater center (in degrees).

        Returns
        -------
        thickness : NDArray[np.float64]
            The computed ejecta thickness for each (radial_distance, bearing) pair.
        ray_intensity : NDArray[np.float64]
            The computed ray intensity for each (radial_distance, bearing) pair.

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)
        thickness = self.ejecta_profile(crater, radial_distances, bearings=bearings)
        radial_distances = np.ravel(radial_distances)
        seed = crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1))
        rot_rad = self._resolve_ray_rotation_rad(crater, seed, self.surface)
        bearings = (np.ravel(np.radians(bearings)) - rot_rad) % (2.0 * np.pi)
        intensity = basicmoon_bindings.ray_intensity(
            radial_distances=radial_distances,
            bearings=bearings,
            crater_diameter=crater.diameter,
            seed=seed,
            fe=self.fe,
        )
        thickness = np.array(thickness, dtype=np.float64)
        intensity = np.array(intensity, dtype=np.float64)
        thickness *= intensity
        return np.reshape(thickness, radial_distances.shape), np.reshape(intensity, radial_distances.shape)

    def ray_intensity(self, crater: BasicMoonCrater, radial_distances: ArrayLike, bearings: ArrayLike) -> NDArray[np.float64]:
        """
        Compute the ray pattern intensity modulation at each (r, theta) pair.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object containing the parameters for the ray intensity.
        radial_distances : ArrayLike
            Radial distances from the crater center (in meters).
        bearings: ArrayLike
            Angular bearings from the crater center (in degrees).

        Returns
        -------
        intensity : NDArray[np.float64]
            The computed ray intensity values.

        Notes
        -----
        This is a wrapper for a compiled Rust function.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)
        radial_distances = np.ravel(radial_distances)
        seed = crater.ray_seed if crater.ray_seed is not None else int(self.rng.integers(0, 2**32 - 1))
        rot_rad = self._resolve_ray_rotation_rad(crater, seed, self.surface)
        bearings = (np.ravel(np.radians(bearings)) - rot_rad) % (2.0 * np.pi)
        intensity = basicmoon_bindings.ray_intensity(
            radial_distances,
            bearings,
            crater.diameter,
            seed=seed,
            fe=self.fe,
            ray_params=self._ray_params_dict(),
        )
        intensity = np.array(intensity, dtype=np.float64)
        intensity = np.reshape(intensity, radial_distances.shape)
        return intensity

    def _get_subpixel_degradation_cache(
        self,
    ) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.int64], NDArray[np.float64], list[NDArray[np.int64]]]:
        """
        Return the cached subpixel degradation quadrature and face bins.

        The quadrature of every face bin is flattened into its diameters, weights, and bin index, so that the degradation of
        an interval is the weighted sum of the production function over it at the diameters of each bin.

        Returns
        -------
        tuple
            The quadrature diameters, weights and bin indices, the minimum face area of each bin, and the contiguous face index
            arrays of the bins.
        """
        face_bin_indices = self.surface.face_bin_indices
        deg_params = self._degradation_params_dict()
        fe = float(self.fe)
        cache_key = (id(self.surface), len(face_bin_indices), tuple(deg_params.items()))
        cache = getattr(self, "_subpixel_cache", None)
        if cache is not None and cache[0] == cache_key:
            return cache[1:]

        dc_min = 1e-8  # Minimum crater size for subpixel degradation calculation.
        bin_indices = [np.ascontiguousarray(idx, dtype=np.int64) for idx in face_bin_indices]
        face_area = self.surface.face_area
        bin_min_areas = np.array([float(np.min(face_area[idx])) for idx in bin_indices], dtype=np.float64)

        quad_d, quad_w, quad_bin = [], [], []
        for i, dc_max in enumerate(self.surface.face_bin_max_sizes):
            diameters, wt_kernel = basicmoon_bindings.subpixel_degradation_quadrature(
                dc_min, float(dc_max), fe=fe, degradation_params=deg_params
            )
            quad_d.append(np.ravel(diameters))
            quad_w.append(np.ravel(wt_kernel))
            quad_bin.append(np.full(np.size(diameters), i, dtype=np.int64))
        quadrature = tuple(np.concatenate(q) if q else np.empty(0) for q in (quad_d, quad_w, quad_bin))

        self._subpixel_cache = (cache_key, *quadrature, bin_min_areas, bin_indices)
        self._Kdiff_bins = np.zeros(len(bin_indices), dtype=np.float64)
        return self._subpixel_cache[1:]

    def compute_subpixel_degradation(
        self,
        time_start: float,
        time_end: float,
        **kwargs,
    ) -> None:
        """
        Performs the subpixel degradation.

        This models the combined degradation of the part of the production population that is below the resolution of the mesh on each face. It is called between batches of craters by the `emplace` method.

        Parameters
        ----------
        time_start : float
            The time of the surface at the start of the degradation.
        time_end : float
            The time of the surface at the end of the degradation.
            |kwargs|
        """
        if time_end >= time_start:
            raise ValueError("time_end must be less than time_start.")
        if self.production is None:
            raise RuntimeError("Production model must be set in the Morphology object to compute subpixel degradation.")

        quad_d, quad_w, quad_bin, bin_min_areas, _ = self._get_subpixel_degradation_cache()
        if quad_d.size > 0:
            # The craters formed over the interval at the quadrature diameters, weighted and summed over each bin
            n_formed = np.asarray(
                self.production.function(diameter=quad_d, time_start=time_start, time_end=time_end, validate_inputs=False),
                dtype=np.float64,
            ).reshape(quad_d.shape)
            self._Kdiff_bins += np.bincount(quad_bin, weights=quad_w * n_formed, minlength=bin_min_areas.size)

        # Hybrid Minton et al. (2019) -> Costello et al. (2018, 2020) Poisson overturning on subsurface stacks
        subsurface = getattr(self.surface, "_subsurface", None)
        if subsurface is not None and getattr(subsurface, "_composition", None) is not None:
            subsurface._composition.apply_subpixel_poisson_mixing(
                production=self.production,
                time_start=time_start,
                time_end=time_end,
                rng=self.rng,
                degradation_function=self.degradation_function,
                fe=self.fe,
            )

        # If any Kdiff value reaches a threshold where a meaningful amount of diffusion will occur on the surface, then go ahead and apply it.
        # Otherwise, degradation will continue to accumulate until the next batch of craters is processed.
        if np.any(self._Kdiff_bins > bin_min_areas):
            self.apply_subpixel_degradation()
            if self.save_observed:
                self.counting.tally(**kwargs)

        return

    def apply_subpixel_degradation(self, **kwargs) -> None:
        """
        Apply subpixel degradation to the surface using the current Kdiff values.

        This method is called after all craters have been processed and is used to
        apply the accumulated degradation effects.
        """
        if not hasattr(self, "_Kdiff_bins") or not np.any(self._Kdiff_bins > 0.0):
            return

        *_, bin_indices = self._get_subpixel_degradation_cache()
        kdiff = basicmoon_bindings.expand_bin_kdiff(self.surface.n_face, bin_indices, self._Kdiff_bins)
        self.surface.apply_diffusion(kdiff, track_regolith=self.regolith_sources["diffusion"])
        self._Kdiff_bins.fill(0.0)
        return

    def rmax(
        self,
        crater: Crater,
        minimum_thickness: FloatLike,
        feature: str = "ejecta",
    ) -> float:
        """
        Compute the maximum extent of the crater based on the minimum thickness of a feature, or the ejecta_truncation factor, whichever is smaller.

        Parameters
        ----------
        crater : Crater
            The crater object to be used.
        minimum_thickness : FloatLike
            The minimum thickness of the feature blanket in meters.
        feature : str, optional, default = "ejecta"
            The feature to compute the maximum extent. Either "crater" or "ejecta". If "crater" is chosen, the rmax is based
            on where the raised rim is smaller than minimum thickness.

        Returns
        -------
        float
            The maximum extent of the crater or ejecta blanket in meters.
        """
        if not isinstance(crater, self._CraterType):
            crater = self.Crater.maker(crater=crater)

        if feature not in ("crater", "ejecta"):
            raise ValueError("Unknown feature type. Choose either 'crater' or 'ejecta'")

        # Get the maximum extent
        lower_limit = crater.radius * 1.0001
        upper_limit = self.ejecta_truncation * crater.radius if self.ejecta_truncation else np.pi * self.surface.target.radius

        # The profile crossing is found with a compiled port of scipy.optimize.brentq
        r_ext = float(
            basicmoon_bindings.rmax(
                crater=crater,
                minimum_thickness=float(minimum_thickness),
                feature=feature,
                lower_limit=float(lower_limit),
                upper_limit=float(upper_limit),
            )
        )
        if feature == "ejecta" and self.surface is not None:
            # Distal secondary-crater degradation (Minton et al., 2019) extends to DEGRADATION_FE = 100 R.
            # Extend the extracted region to 100 R (capped by upper_limit) whenever the crater's degradation
            # diffusivity is non-negligible compared to the mesh's minimum face area, so distal rays are
            # not clipped short by the r^-3 ejecta thickness cutoff while keeping tiny near-pixel craters fast.
            min_face_area = getattr(self, "_min_face_area", None)
            if min_face_area is None:
                fa = getattr(self.surface, "face_area", None)
                if fa is not None and len(fa) > 0:
                    min_face_area = float(np.min(fa))
                    object.__setattr__(self, "_min_face_area", min_face_area)
                else:
                    pix = getattr(self.surface, "pix", None)
                    if pix is not None and pix > 0:
                        min_face_area = float(pix) ** 2
            if min_face_area is not None:
                fe = float(self.fe)
                kd = basicmoon_bindings.degradation_function(
                    float(crater.diameter), fe=fe, degradation_params=self._degradation_params_dict()
                )
                if kd >= 5e-6 * min_face_area:
                    r_deg = min(fe * float(crater.radius), float(upper_limit))
                    if r_deg > r_ext:
                        r_ext = r_deg
        return r_ext

    def estimate_volume(
        self,
        crater: BasicMoonCrater,
        include_crater: bool,
        include_ejecta: bool,
        crater_profile_function: Callable = basicmoon_bindings.crater_profile_function,
        ejecta_profile_function: Callable = basicmoon_bindings.ejecta_profile_function,
        **kwargs,
    ) -> np.float64:
        """
        Estimates the volume change of a crater by integrating its axisymmetric profile.

        With the default profile functions, the integral is computed with a composite Gauss-Legendre rule whose subintervals are
        split at the radii where the profile changes character (floor blend, rim, central peak), and whose integrand is evaluated
        in a single vectorized call. If custom profile functions or quadrature keyword arguments are given, scipy.integrate.quad
        is used instead.
        """
        if not (include_crater or include_ejecta):
            return np.float64(0.0)

        if self.ejecta_truncation is None:
            rmax = 20 * crater.radius
        else:
            rmax = self.ejecta_truncation * crater.radius

        if (
            crater_profile_function is basicmoon_bindings.crater_profile_function
            and ejecta_profile_function is basicmoon_bindings.ejecta_profile_function
            and not kwargs
        ):
            edges = self._volume_quadrature_edges(crater, include_crater, include_ejecta, rmax)
            if edges is not None:
                r, w = _gauss_legendre_points(edges)
                integrand = basicmoon_bindings.volume_integrand(r, crater, include_crater, include_ejecta)
                return np.float64(2 * np.pi * np.sum(w * integrand))

        def _crater_func(r):
            hc = crater_profile_function(crater, r)
            he = ejecta_profile_function(crater, r)

            return r * (hc - he)

        def _ejecta_func(r):
            h = ejecta_profile_function(crater, r)
            return r * h

        def _combo_func(r):
            hc = crater_profile_function(crater, r)
            return r * hc

        if include_crater and not include_ejecta:
            func = _crater_func
        elif include_ejecta and not include_crater:
            func = _ejecta_func
        else:
            func = _combo_func
        from scipy.integrate import quad

        v = quad(func, 0.0, rmax, **{"limit": 100, "epsrel": 1e-3, **kwargs}, full_output=1)[0]
        return 2 * np.pi * v

    @staticmethod
    def _volume_quadrature_edges(
        crater: BasicMoonCrater, include_crater: bool, include_ejecta: bool, rmax: float
    ) -> NDArray[np.float64] | None:
        """
        Subinterval boundaries for the composite Gauss-Legendre volume integral in `estimate_volume`.

        The boundaries are placed where the profile (see `crater_profile_function` in the Rust crate) switches between pieces or
        blends between them, so that the integrand is smooth within each subinterval:

        - the floor-to-wall blend, centered on the floor radius with half-width ``rfw``
        - the wall-to-rim blend and the start of the ejecta, centered on the rim radius with half-width ``rim_width``
        - the central peak, if present

        Beyond ``radius + rim_width``, the crater-only integrand is purely the Gaussian rim, so it is truncated at 12 rim widths
        (where it is below 1e-31 of its peak). When the ejecta is included, the power-law tail is covered with logarithmically
        spaced subintervals out to `rmax`. Each subinterval is then split in two.

        Returns None if the crater parameters do not produce a valid set of boundaries.
        """
        radius = crater.radius
        floor_radius = crater.floor_radius
        rim_width = crater.rim_width
        floor_blend_width = (floor_radius if floor_radius < 0.5 * radius else radius - floor_radius) * crater.floor_blend
        rim_outer = radius + rim_width

        points = [0.0, floor_radius - floor_blend_width, floor_radius, floor_radius + floor_blend_width, radius - rim_width, radius]
        if crater.peak_width > 0:
            points += [crater.peak_ring_radius + k * crater.peak_width for k in (-3.0, 0.0, 3.0)]

        if include_crater and not include_ejecta:
            top = min(rmax, radius + max(12 * rim_width, 2.0 * radius))
            if rim_outer < top:
                points += list(np.linspace(rim_outer, top, 4))
        else:
            top = rmax
            if 0 < rim_outer < top:
                points += list(np.geomspace(rim_outer, top, 12))
        points.append(top)

        points = np.asarray(points, dtype=np.float64)
        if not (np.all(np.isfinite(points)) and top > 0):
            return None
        edges = np.unique(np.clip(points, 0.0, top))
        return np.sort(np.concatenate((edges, 0.5 * (edges[1:] + edges[:-1]))))

    def degradation_function(
        self,
        diameter: FloatLike,
        fe: FloatLike | None = None,
    ) -> float:
        """
        Computes the degradation function, which defines the topographic degradation that each crater contributes to the surface.

        This function implements a combination of the model by Minton et al. (2019) [#]_ for small craters and Riedel et al. (2020) [#]_ for large craters. It is currently not well-constrained, so may change in the future.

        Parameters
        ----------
        diameter : FloatLike
            The final diameter of the crater in meters.
        fe : FloatLike, optional
            The degradation function size factor (in crater radii). Defaults to ``self.fe``.

        Returns
        -------
        float
            The computed degradation function


        References
        ----------
        .. [#] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., (2019). The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
        .. [#] Riedel, C., Minton, D.A., Michael, G., Orgel, C., Bogert, C.H. van der, Hiesinger, H., 2020. Degradation of Small Simple and Large Complex Lunar Craters: Not a Simple Scale Dependence. Journal of Geophysical Research: Planets 125, e2019JE006273. `doi:10.1029/2019JE006273 <https://doi.org/10.1029/2019JE006273>`_
        """
        fe_val = float(self.fe if fe is None else fe)
        deg_params = self._degradation_params_dict(fe=fe_val)
        if np.ndim(diameter) == 0:
            return basicmoon_bindings.degradation_function(float(diameter), fe=fe_val, degradation_params=deg_params)
        diameter = np.asarray(diameter, dtype=np.float64)
        degradation = basicmoon_bindings.degradation_function_array(
            np.ascontiguousarray(diameter.ravel()), fe=fe_val, degradation_params=deg_params
        )
        return degradation.reshape(diameter.shape)

    @staticmethod
    def overlap_function(crater: BasicMoonCrater) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
        """
        Get the affected node and face indices for the crater.

        Parameters
        ----------
        crater : BasicMoonCrater
            The crater object to be used.

        Returns
        -------
        tuple[NDArray[np.int64], NDArray[np.int64]]
            The affected global node and face indices for the crater.
        """
        if not crater.emplaceable or crater.affected_node_indices is None or crater.affected_face_indices is None:
            empty = np.empty(0, dtype=np.int64)
            return empty, empty
        else:
            return crater.affected_node_indices, crater.affected_face_indices

    @parameter
    def ejecta_truncation(self) -> float:
        """
        The radius at which the crater is truncated relative to the crater radius.

        Returns
        -------
        float or None
        """
        return self._ejecta_truncation

    @ejecta_truncation.setter
    def ejecta_truncation(self, value: FloatLike | None):
        if value is not None:
            if not isinstance(value, FloatLike):
                raise TypeError("truction_radius must be of type FloatLike")
            self._ejecta_truncation = float(value)
        else:
            self._ejecta_truncation = None

    def _degradation_params_dict(self, fe: float | None = None) -> dict[str, float]:
        params = {
            "fe": float(self._fe if fe is None else fe),
            "rb": float(self._deg_rb),
            "psi_1": float(self._deg_psi_1),
            "psi_2": float(self._deg_psi_2),
            "delta": float(self._deg_delta),
            "kv1": float(self._deg_kv1),
            "neq1": float(self._deg_neq1),
            "eta": float(self._deg_eta),
            "gamma": float(self._deg_gamma),
            "beta": float(self._deg_beta),
        }
        if self._deg_kd1 is not None:
            params["kd1"] = float(self._deg_kd1)
        return params

    def _ray_params_dict(self) -> dict[str, float]:
        return {
            "nmax": float(self._ray_nmax),
            "npatt": float(self._ray_npatt),
            "reduction": float(self._ray_reduction),
            "p": float(self._ray_p),
            "q": float(self._ray_q),
        }

    def _invalidate_subpixel_cache(self) -> None:
        if hasattr(self, "_subpixel_cache"):
            self._subpixel_cache = None

    @parameter
    def fe(self) -> float:
        """
        Distal degradation and ray extent factor (in crater radii ``R``, Minton et al. 2019).

        Controls the outer extent of rays and distal degradation, the normalization of ``ray_patterns``,
        ``degradation_function``, subpixel degradation quadrature, and ``HiResLocalSurface`` superdomain sizing.
        """
        return self._fe

    @fe.setter
    def fe(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("fe must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 1.0):
            raise ValueError("fe must be finite and greater than 1.0")
        self._fe = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_rb(self) -> float:
        """Breakpoint radius $r_b$ (m) between mare-scale and highlands-scale degradation power laws."""
        return self._deg_rb

    @deg_rb.setter
    def deg_rb(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_rb must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_rb must be finite and positive")
        self._deg_rb = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_psi_1(self) -> float:
        """Mare-scale (small-crater) degradation power-law slope $\\psi_1$."""
        return self._deg_psi_1

    @deg_psi_1.setter
    def deg_psi_1(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_psi_1 must be a numeric value")
        val = float(value)
        if not np.isfinite(val):
            raise ValueError("deg_psi_1 must be finite")
        self._deg_psi_1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_psi_2(self) -> float:
        """Highlands-scale (large-crater) degradation power-law slope $\\psi_2$."""
        return self._deg_psi_2

    @deg_psi_2.setter
    def deg_psi_2(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_psi_2 must be a numeric value")
        val = float(value)
        if not np.isfinite(val):
            raise ValueError("deg_psi_2 must be finite")
        self._deg_psi_2 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_delta(self) -> float:
        """Smoothing width $\\Delta$ of the broken power-law degradation function."""
        return self._deg_delta

    @deg_delta.setter
    def deg_delta(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_delta must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_delta must be finite and positive")
        self._deg_delta = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_kv1(self) -> float:
        """Calibrated visibility threshold coefficient $K_{v,1}$ in Minton et al. (2019) Eq. 32."""
        return self._deg_kv1

    @deg_kv1.setter
    def deg_kv1(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_kv1 must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_kv1 must be finite and positive")
        self._deg_kv1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_neq1(self) -> float:
        """Mare equilibrium density normalization $N_{eq,1}$ in Minton et al. (2019) Eq. 32."""
        return self._deg_neq1

    @deg_neq1.setter
    def deg_neq1(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_neq1 must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_neq1 must be finite and positive")
        self._deg_neq1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_eta(self) -> float:
        """Production function slope $\\eta$ in Minton et al. (2019) Eq. 32."""
        return self._deg_eta

    @deg_eta.setter
    def deg_eta(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_eta must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 2.0):
            raise ValueError("deg_eta must be finite and greater than 2.0")
        self._deg_eta = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_gamma(self) -> float:
        """Visibility power-law exponent $\\gamma$ in Minton et al. (2019) Eq. 32."""
        return self._deg_gamma

    @deg_gamma.setter
    def deg_gamma(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_gamma must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_gamma must be finite and positive")
        self._deg_gamma = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_beta(self) -> float:
        """Crater-to-degradation scaling exponent $\\beta$ in Minton et al. (2019) Eq. 32."""
        return self._deg_beta

    @deg_beta.setter
    def deg_beta(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_beta must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_beta must be finite and positive")
        self._deg_beta = val
        self._invalidate_subpixel_cache()

    @parameter
    def deg_kd1(self) -> float:
        r"""Small-crater degradation coefficient $K_{d,1}$ (Minton et al. 2019 Eq. 11 & Eq. 32).

        If not explicitly set (or reset to ``None``), computed dynamically from
        ``(deg_kv1, fe, deg_neq1, deg_eta, deg_gamma, deg_beta)`` via Minton et al. (2019) Eq. 32.
        When set explicitly (e.g., ``3.127e-3`` for Ray Model 2 with ``fe=10`` in Fig. 18),
        overrides Eq. 32 directly so $K_d(r) \to K_{d,1} r^{\psi_1}$ as $r \to 0$.
        """
        if self._deg_kd1 is not None:
            return self._deg_kd1
        return float(
            self._deg_kv1
            * (
                math.pi
                * (self._fe**2)
                * self._deg_neq1
                * (
                    self._deg_gamma
                    * self._deg_beta
                    / ((self._deg_eta - 2.0) * (self._deg_beta + self._deg_gamma - self._deg_eta))
                )
            )
            ** (-self._deg_gamma / (self._deg_eta - self._deg_beta))
        )

    @deg_kd1.setter
    def deg_kd1(self, value: FloatLike | None) -> None:
        if value is None:
            self._deg_kd1 = None
            self._invalidate_subpixel_cache()
            return
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("deg_kd1 must be a numeric value or None")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("deg_kd1 must be finite and positive")
        self._deg_kd1 = val
        self._invalidate_subpixel_cache()

    @parameter
    def ejecta_soften_factor(self) -> float:
        """Scaling factor for ejecta burial degradation ($k = \\text{ejecta\\_soften\\_factor} \\cdot t^2$)."""
        return self._ejecta_soften_factor

    @ejecta_soften_factor.setter
    def ejecta_soften_factor(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("ejecta_soften_factor must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val >= 0.0):
            raise ValueError("ejecta_soften_factor must be finite and non-negative")
        self._ejecta_soften_factor = val

    @parameter
    def ray_nmax(self) -> int:
        """Base ray count offset for the CTEM / Blevins et al. (2025) layered ray pattern model."""
        return self._ray_nmax

    @ray_nmax.setter
    def ray_nmax(self, value: int) -> None:
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise TypeError("ray_nmax must be an integer")
        val = int(value)
        if val < 1:
            raise ValueError("ray_nmax must be >= 1")
        self._ray_nmax = val

    @parameter
    def ray_npatt(self) -> int:
        """Number of overlaid ray pattern layers."""
        return self._ray_npatt

    @ray_npatt.setter
    def ray_npatt(self, value: int) -> None:
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise TypeError("ray_npatt must be an integer")
        val = int(value)
        if val < 1:
            raise ValueError("ray_npatt must be >= 1")
        self._ray_npatt = val

    @parameter
    def ray_reduction(self) -> float:
        """Geometric weight reduction factor per overlaid ray pattern layer in ``(0, 1]``."""
        return self._ray_reduction

    @ray_reduction.setter
    def ray_reduction(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("ray_reduction must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and 0.0 < val <= 1.0):
            raise ValueError("ray_reduction must be finite and in (0, 1]")
        self._ray_reduction = val

    @parameter
    def ray_p(self) -> float:
        """Ray-length rank power exponent $p$ in the CTEM ray pattern model."""
        return self._ray_p

    @ray_p.setter
    def ray_p(self, value: FloatLike) -> None:
        if not isinstance(value, FloatLike) or isinstance(value, bool):
            raise TypeError("ray_p must be a numeric value")
        val = float(value)
        if not (np.isfinite(val) and val > 0.0):
            raise ValueError("ray_p must be finite and positive")
        self._ray_p = val

    @parameter
    def ray_q(self) -> int:
        """Distal degradation radial rise exponent $q$ in Minton et al. (2019) Eq. 42."""
        return self._ray_q

    @ray_q.setter
    def ray_q(self, value: int) -> None:
        if not isinstance(value, (int, np.integer)) or isinstance(value, bool):
            raise TypeError("ray_q must be an integer")
        val = int(value)
        if val < 1:
            raise ValueError("ray_q must be >= 1")
        self._ray_q = val

    @parameter
    def dorays(self) -> bool:
        """
        A flag to determine if the ray pattern should be used instead of the homogeneous ejecta blanket.

        Returns
        -------
        bool
        """
        return self._dorays

    @dorays.setter
    def dorays(self, value: bool) -> None:
        if not isinstance(value, bool):
            raise TypeError("dorays must be of type bool")
        self._dorays = value

    @property
    def _CraterType(self) -> type[BasicMoonCrater]:
        """
        The class definition of the associated Crater type.
        """
        return BasicMoonCrater

    @property
    def valid_diameter_range(self) -> tuple[float, float]:
        """
        Valid diameter range for the morphometric property models.

        Craters with diameters outside the range will use the morphometric property models at the nearest boundary diameter.
        """
        return (100.0, 3000.0e3)
