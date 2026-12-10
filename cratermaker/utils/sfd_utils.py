"""
Thin Python wrapper over the Rust crater size-frequency distribution (SFD) statistical engine.

Backed by `crates/cratermaker-core/src/counting/sfd.rs`.
Implements standard and modern planetary crater statistics methods in Rust:
- CATWG (1979): Cumulative, differential, relative (R-plot), and Hartmann presentations with sqrt(2) binning.
- Robbins et al. (2018): Unbinned cumulative distributions and log-space Gaussian KDE.
- Minton et al. (2019): Unbinned points, Melosh (1989) geometric saturation, and lunar mare equilibrium.
- Michael (2013) / Michael et al. (2025): Pseudo-log binning and exponential bin-bias correction.
- Bell & Robbins (2026): Exact Poisson/Gamma posterior uncertainties, cumulative step functions with
  step-midpoints, and Shifted Adaptive Smooth Histograms (SASH).

All diameter/radius inputs are in meters and areas in m^2 unless explicitly noted; unit conversions
for display (e.g. km, km^-2, km^-3) are handled cleanly by the plotting layer.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import counting_bindings

if TYPE_CHECKING:
    from cratermaker.components.production import Production

PresentationType = Literal["cumulative", "differential", "relative", "hartmann"]
XAxisType = Literal["diameter", "radius"]
ErrorMethodType = Literal["gamma_log", "gamma_linear", "sqrt"]
BinningType = Literal["root-2", "4th-root-2", "pseudo-log", "x2", "10/decade", "20/decade"]

VALID_METHODS_BY_PRESENTATION: dict[str, tuple[str, ...]] = {
    "cumulative": ("step", "points", "binned"),
    "differential": ("sash", "binned", "kde"),
    "relative": ("sash", "binned", "kde"),
    "hartmann": ("binned",),
}

DEFAULT_METHOD_BY_PRESENTATION: dict[str, str] = {
    "cumulative": "step",
    "differential": "sash",
    "relative": "sash",
    "hartmann": "binned",
}

PRESENTATION_ALIASES: dict[str, PresentationType] = {
    "cumulative": "cumulative",
    "csfd": "cumulative",
    "differential": "differential",
    "dsfd": "differential",
    "relative": "relative",
    "rplot": "relative",
    "r-plot": "relative",
    "r": "relative",
    "hartmann": "hartmann",
}

EQUILIBRIUM_MODELS: dict[str, tuple[float, str]] = {
    name: (f_geom, label) for name, f_geom, label in counting_bindings.equilibrium_models()
}

# Melosh (1989) geometric crater saturation coefficient: N(>D) = 1.54 * D^-2.
GEOMETRIC_SATURATION_FACTOR: float = float(counting_bindings.MELOSH_GEOM_SATURATION_COEF)

# Radius-normalized geometric saturation coefficient N(>r) * r^2 = (1.54 / 4) = 0.385 (Melosh 1989; Minton et al. 2019).
NEQ1_GEOMETRIC_SATURATION_FACTOR: float = float(counting_bindings.NEQ1_GEOM_SATURATION_COEF)

# Hartmann (1984) empirical equilibrium fraction of geometric saturation (0.10; Minton et al. 2019).
HARTMANN_EQUILIBRIUM_FACTOR: float = float(counting_bindings.HARTMANN_EQUILIBRIUM_FACTOR)


@dataclass
class SFDResult:
    """Container for a computed size-frequency distribution."""

    presentation: PresentationType
    method: str
    x: NDArray[np.float64]
    y: NDArray[np.float64]
    y_lo: NDArray[np.float64] | None = None
    y_hi: NDArray[np.float64] | None = None
    edges: NDArray[np.float64] | None = None
    counts: NDArray[np.float64] | None = None
    n_craters: int = 0


def _dict_to_sfd_result(d: dict[str, Any]) -> SFDResult:
    return SFDResult(
        presentation=d["presentation"],
        method=d["method"],
        x=d["x"],
        y=d["y"],
        y_lo=d["y_lo"],
        y_hi=d["y_hi"],
        edges=d["edges"],
        counts=d["counts"],
        n_craters=int(d["n_craters"]),
    )


def normalize_presentation(presentation: str) -> PresentationType:
    """Normalize a presentation string or alias to a canonical PresentationType."""
    return counting_bindings.normalize_presentation(presentation)  # type: ignore[return-value]


def validate_method(presentation: PresentationType, method: str) -> str:
    """Validate that an estimation method is compatible with the chosen SFD presentation."""
    return counting_bindings.validate_sfd_method(presentation, method)


def compute_count_errors(
    counts: ArrayLike,
    method: ErrorMethodType = "gamma_log",
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Compute 1-sigma lower and upper count bounds `(lo_val, hi_val)` for Poisson counts in Rust."""
    arr = np.asarray(counts, dtype=np.float64)
    shape = arr.shape
    lo, hi = counting_bindings.compute_count_errors(np.ascontiguousarray(arr.ravel(), dtype=np.float64), method)
    return lo.reshape(shape), hi.reshape(shape)


def make_diameter_bins(
    d_min: float,
    d_max: float,
    binning: BinningType = "root-2",
) -> NDArray[np.float64]:
    """Generate standard logarithmic crater diameter bin edges covering ``[d_min, d_max]`` in Rust."""
    return counting_bindings.make_diameter_bins(float(d_min), float(d_max), binning)


def compute_cumulative(
    diameters: ArrayLike,
    area: float,
    method: Literal["step", "points", "binned"] = "step",
    binning: BinningType = "pseudo-log",
    error_method: ErrorMethodType | None = "gamma_log",
    d_min: float | None = None,
    d_max: float | None = None,
    step_midpoints: bool = False,
) -> SFDResult:
    """Compute a cumulative crater size-frequency distribution N(>D) in Rust."""
    d_arr = np.ascontiguousarray(np.asarray(diameters, dtype=np.float64).ravel(), dtype=np.float64)
    res = counting_bindings.compute_cumulative(
        d_arr,
        float(area),
        method=method,
        binning=binning,
        error_method=error_method,
        d_min=None if d_min is None else float(d_min),
        d_max=None if d_max is None else float(d_max),
        step_midpoints=bool(step_midpoints),
    )
    return _dict_to_sfd_result(res)


def compute_differential(
    diameters: ArrayLike,
    area: float,
    method: Literal["sash", "binned", "kde"] = "sash",
    binning: BinningType = "root-2",
    error_method: ErrorMethodType | None = "gamma_log",
    d_min: float | None = None,
    d_max: float | None = None,
    bin_bias_correction: bool = True,
    kde_bandwidth: float | str = "silverman",
    n_points: int = 500,
    sash_kwargs: dict[str, Any] | None = None,
) -> SFDResult:
    """Compute a differential crater size-frequency distribution -dN/dD in Rust."""
    d_arr = np.ascontiguousarray(np.asarray(diameters, dtype=np.float64).ravel(), dtype=np.float64)
    skw = dict(sash_kwargs or {})
    pts = int(skw.pop("n_points", n_points))
    res = counting_bindings.compute_differential(
        d_arr,
        float(area),
        method=method,
        binning=binning,
        error_method=error_method,
        d_min=None if d_min is None else float(d_min),
        d_max=None if d_max is None else float(d_max),
        bin_bias_correction=bool(bin_bias_correction),
        kde_bandwidth=kde_bandwidth,
        n_points=pts,
        **skw,
    )
    return _dict_to_sfd_result(res)


def compute_relative(
    diameters: ArrayLike,
    area: float,
    method: Literal["sash", "binned", "kde"] = "sash",
    binning: BinningType = "root-2",
    error_method: ErrorMethodType | None = "gamma_log",
    d_min: float | None = None,
    d_max: float | None = None,
    kde_bandwidth: float | str = "silverman",
    n_points: int = 500,
    sash_kwargs: dict[str, Any] | None = None,
) -> SFDResult:
    """Compute a relative crater size-frequency distribution (R-plot): ``R(D) = D^3 * (-dN/dD)`` in Rust."""
    d_arr = np.ascontiguousarray(np.asarray(diameters, dtype=np.float64).ravel(), dtype=np.float64)
    skw = dict(sash_kwargs or {})
    pts = int(skw.pop("n_points", n_points))
    res = counting_bindings.compute_relative(
        d_arr,
        float(area),
        method=method,
        binning=binning,
        error_method=error_method,
        d_min=None if d_min is None else float(d_min),
        d_max=None if d_max is None else float(d_max),
        kde_bandwidth=kde_bandwidth,
        n_points=pts,
        **skw,
    )
    return _dict_to_sfd_result(res)


def compute_hartmann(
    diameters: ArrayLike,
    area: float,
    binning: BinningType = "root-2",
    error_method: ErrorMethodType | None = "gamma_log",
    d_min: float | None = None,
    d_max: float | None = None,
) -> SFDResult:
    r"""Compute a Hartmann incremental crater size-frequency distribution in Rust.

    Implements the standard :math:`\sqrt{2}`-binned incremental presentation of the Crater Analysis Techniques Working Group (CATWG, 1979 [#crater_analysis_techniques_working_group_standard_1979]_).

    References
    ----------
    .. [#crater_analysis_techniques_working_group_standard_1979] Crater Analysis Techniques Working Group, Arvidson, R.E., Boyce, J., Chapman, C., Cintala, M., Fulchignoni, M., Moore, H., Neukum, G., Schultz, P., Soderblom, L., Strom, R., Woronow, A., Young, R., 1979. Standard techniques for presentation and analysis of crater size-frequency data. Icarus 37, 467-474. `doi:10.1016/0019-1035(79)90009-5 <https://doi.org/10.1016/0019-1035(79)90009-5>`_
    """
    d_arr = np.ascontiguousarray(np.asarray(diameters, dtype=np.float64).ravel(), dtype=np.float64)
    res = counting_bindings.compute_hartmann(
        d_arr,
        float(area),
        binning=binning,
        error_method=error_method,
        d_min=None if d_min is None else float(d_min),
        d_max=None if d_max is None else float(d_max),
    )
    return _dict_to_sfd_result(res)


def compute_sfd(
    diameters: ArrayLike,
    area: float,
    presentation: PresentationType = "cumulative",
    method: str = "auto",
    **kwargs: Any,
) -> SFDResult:
    """Unified dispatcher for computing any SFD presentation with axis-compatibility validation."""
    pres = normalize_presentation(presentation)
    meth = validate_method(pres, method)
    if pres == "cumulative":
        return compute_cumulative(diameters=diameters, area=area, method=meth, **kwargs)  # type: ignore[arg-type]
    if pres == "differential":
        return compute_differential(diameters=diameters, area=area, method=meth, **kwargs)  # type: ignore[arg-type]
    if pres == "relative":
        return compute_relative(diameters=diameters, area=area, method=meth, **kwargs)  # type: ignore[arg-type]
    if pres == "hartmann":
        return compute_hartmann(diameters=diameters, area=area, **kwargs)
    raise ValueError(f"Unsupported presentation '{pres}'.")


def evaluate_production_sfd(
    production: Production,
    diameters_m: ArrayLike,
    presentation: PresentationType = "cumulative",
    elapsed_n1: float | None = None,
    time_start: float | None = None,
    time_end: float = 0.0,
    scaling: Any | None = None,
) -> NDArray[np.float64]:
    """Evaluate a Cratermaker ``Production`` model in any SFD presentation (in SI units: m, m^-2, m^-3)."""
    pres = normalize_presentation(presentation)
    d_in = np.asarray(diameters_m, dtype=np.float64)
    shape = d_in.shape
    d_flat = np.ascontiguousarray(d_in.ravel(), dtype=np.float64)
    is_proj = getattr(production, "generator_type", "crater") == "projectile" and scaling is not None

    def cumulative(diam: NDArray[np.float64]) -> NDArray[np.float64]:
        eval_d = np.asarray(scaling.nominal_final_to_projectile(diam), dtype=np.float64) if is_proj else diam
        if elapsed_n1 is None and time_start is not None:
            n = production.function(diameter=eval_d, time_start=time_start, time_end=time_end, validate_inputs=False)
        else:
            scale = 1.0 if elapsed_n1 is None else float(elapsed_n1)
            n = np.asarray(production.csfd(eval_d, validate_inputs=False), dtype=np.float64) * scale
        return np.ascontiguousarray(np.asarray(n, dtype=np.float64).ravel(), dtype=np.float64)

    n_cum = cumulative(d_flat)
    if pres == "cumulative":
        return n_cum.reshape(shape)

    eps = 1e-4
    d_lo, d_hi = counting_bindings.cumulative_stencil_grid(d_flat, eps)
    n_lo = cumulative(d_lo)
    n_hi = cumulative(d_hi)
    out = counting_bindings.cumulative_stencil_to_presentation(d_flat, n_cum, n_lo, n_hi, eps, pres)
    return out.reshape(shape)


def geometric_saturation_sfd(
    diameters_m: ArrayLike,
    presentation: PresentationType = "cumulative",
) -> NDArray[np.float64]:
    """Evaluate geometric crater saturation (``N_>D = 1.54 D^-2``) in any SFD presentation (SI units).

    Uses the geometric saturation coefficient derived by Melosh (1989) [#melosh_craterbook_1989]_.

    References
    ----------
    .. [#melosh_craterbook_1989] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`__
    """
    pres = normalize_presentation(presentation)
    d_in = np.asarray(diameters_m, dtype=np.float64)
    out = counting_bindings.geometric_saturation_sfd(
        np.ascontiguousarray(d_in.ravel(), dtype=np.float64),
        pres,
    )
    return out.reshape(d_in.shape)


def equilibrium_sfd(
    diameters_m: ArrayLike,
    presentation: PresentationType = "cumulative",
    model: str | float = "minton2019",
) -> tuple[NDArray[np.float64], str]:
    """Evaluate a crater equilibrium reference curve in any SFD presentation (SI units) via Rust."""
    d_in = np.asarray(diameters_m, dtype=np.float64)
    vals, label = counting_bindings.equilibrium_sfd(
        np.ascontiguousarray(d_in.ravel(), dtype=np.float64),
        presentation=presentation,
        model=model,
    )
    return vals.reshape(d_in.shape), label
