"""
Pure numerical size-frequency distribution (SFD) statistical utilities for Cratermaker.

Implements standard and modern planetary crater statistics methods:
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
from scipy.stats import gamma, gaussian_kde

if TYPE_CHECKING:
    from cratermaker.components.production import Production

# 1-sigma central Gaussian-equivalent cumulative probabilities
_P_1SIGMA_LO = 0.15865525393145707
_P_1SIGMA_HI = 0.8413447460685429
_P_1SIGMA_UPPER_0 = 0.6826894921370859  # 1-sigma upper limit when N = 0

# Supported presentations and compatible estimation methods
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

# Standard equilibrium models expressed as fraction of Melosh (1989) geometric saturation (N_>D = 1.54 D^-2)
# - Minton et al. (2019): f_geom = 0.0218 -> N_>D = 0.033572 D^-2 (n_>r = 0.008393 r^-2, R = 0.067144)
# - Trask (1966): N_>D = 10^-1.1 D^-2 = 0.07943 D^-2 -> f_geom = 0.07943 / 1.54 = 0.05158
# - Hartmann (1984): N_>D = 0.1 * 1.54 D^-2 (10% of geometric saturation; Hartmann 1984 empirical saturation)
EQUILIBRIUM_MODELS: dict[str, tuple[float, str]] = {
    "minton2019": (0.0218, "Equilibrium (Minton et al. 2019)"),
    "trask1966": (10.0 ** (-1.1) / 1.54, "Equilibrium (Trask 1966)"),
    "hartmann1984": (0.10, "Equilibrium (Hartmann 1984)"),
}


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


def normalize_presentation(presentation: str) -> PresentationType:
    """Normalize a presentation string or alias to a canonical PresentationType."""
    key = presentation.strip().lower()
    if key not in PRESENTATION_ALIASES:
        valid = ", ".join(sorted(set(PRESENTATION_ALIASES.values())))
        raise ValueError(f"Unknown SFD presentation '{presentation}'. Valid options: {valid}.")
    return PRESENTATION_ALIASES[key]


def validate_method(presentation: PresentationType, method: str) -> str:
    """Validate that an estimation method is compatible with the chosen SFD presentation."""
    pres = normalize_presentation(presentation)
    m = method.strip().lower()
    if m == "auto":
        return DEFAULT_METHOD_BY_PRESENTATION[pres]
    valid = VALID_METHODS_BY_PRESENTATION[pres]
    if m not in valid:
        raise ValueError(
            f"Method '{method}' is not compatible with '{pres}' y-axis. "
            f"Valid methods for '{pres}': {valid}."
        )
    return m


def compute_count_errors(
    counts: ArrayLike,
    method: ErrorMethodType = "gamma_log",
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """
    Compute 1-sigma lower and upper count bounds (lo_val, hi_val) for Poisson counts.

    Parameters
    ----------
    counts : array-like of float
        Observed crater counts N (non-negative).
    method : {"gamma_log", "gamma_linear", "sqrt"}, default="gamma_log"
        Uncertainty estimator:

        - ``"gamma_log"``: Exact central 68.27% credible bounds from Gamma(N+1, 1) (Bell & Robbins, 2026 [#]_),
          strictly positive even at N=1.
        - ``"gamma_linear"``: Same Gamma(N+1, 1) central quantiles (with N=0 returning lower=0).
        - ``"sqrt"``: Classic CATWG (1979) [#]_ symmetric ``N +/- sqrt(N)`` clamped above 0.

    Returns
    -------
    lo_val : ndarray
        Lower 1-sigma bound in count units (same shape as counts).
    hi_val : ndarray
        Upper 1-sigma bound in count units (same shape as counts).

    References
    ----------
    .. [#] Bell, S.W., Robbins, S.J., 2026. The theory of cratering statistics: Significant improvements to existing methods for ages, slopes, and plots. ESS Open Archive. `doi:10.22541/essoar.15003583/v1 <https://doi.org/10.22541/essoar.15003583/v1>`_
    .. [#] Crater Analysis Techniques Working Group, Arvidson, R.E., Boyce, J.M., Chapman, C., Cintala, M., Fulchignoni, M., Moore, H., Neukum, G., Schultz, P., Soderblom, L.A., Strom, R.G., Woronow, A., Young, R., 1979. Standard techniques for presentation and analysis of crater size-frequency data. Icarus 37, 467-474. `doi:10.1016/0019-1035(79)90009-5 <https://doi.org/10.1016/0019-1035(79)90009-5>`_
    """
    n = np.asarray(counts, dtype=np.float64)
    if method == "sqrt":
        err = np.sqrt(np.maximum(n, 0.0))
        lo_val = np.maximum(n - err, 0.0)
        hi_val = n + err
        return lo_val, hi_val
    if method in ("gamma_log", "gamma_linear"):
        lo_val = gamma.ppf(_P_1SIGMA_LO, n + 1.0)
        hi_val = gamma.ppf(_P_1SIGMA_HI, n + 1.0)
        # For N == 0, lower bound is 0 and upper bound is 1-sigma one-sided upper limit (~1.148)
        zero_mask = n <= 0.0
        if np.any(zero_mask):
            lo_val = np.where(zero_mask, 0.0, lo_val)
            hi_val = np.where(zero_mask, gamma.ppf(_P_1SIGMA_UPPER_0, 1.0), hi_val)
        return lo_val, hi_val
    raise ValueError(f"Unknown error method '{method}'. Choose from 'gamma_log', 'gamma_linear', or 'sqrt'.")


def make_diameter_bins(
    d_min: float,
    d_max: float,
    binning: BinningType = "root-2",
) -> NDArray[np.float64]:
    """
    Generate standard logarithmic crater diameter bin edges covering ``[d_min, d_max]``.

    Parameters
    ----------
    d_min, d_max : float
        Minimum and maximum diameters (must be positive, ``d_max > d_min``).
    binning : {"root-2", "4th-root-2", "pseudo-log", "x2", "10/decade", "20/decade"}, default="root-2"
        Bin spacing convention.

    Returns
    -------
    ndarray
        Monotonically increasing bin edges covering ``[d_min, d_max]``.
    """
    if d_min <= 0 or d_max <= d_min:
        raise ValueError(f"Expected 0 < d_min < d_max, got d_min={d_min}, d_max={d_max}.")
    if binning == "pseudo-log":
        base_vals = np.array(
            [1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.7, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 9.0],
            dtype=np.float64,
        )
        lo_exp = int(np.floor(np.log10(d_min)))
        hi_exp = int(np.ceil(np.log10(d_max) + 0.1))
        decades = 10.0 ** np.arange(lo_exp, hi_exp + 1)
        bins = np.outer(decades, base_vals).ravel()
    else:
        bpd_map = {
            "x2": 1.0 / np.log10(2.0),
            "root-2": 2.0 / np.log10(2.0),
            "4th-root-2": 4.0 / np.log10(2.0),
            "10/decade": 10.0,
            "20/decade": 20.0,
        }
        if binning not in bpd_map:
            raise ValueError(f"Unknown binning '{binning}'. Valid options: {tuple(bpd_map.keys()) + ('pseudo-log',)}.")
        bpd = bpd_map[binning]
        b0 = np.arange(int(np.floor(np.log10(d_min) * bpd)) - 1, int(np.ceil(np.log10(d_max) * bpd)) + 2)
        bins = 10.0 ** (b0 / bpd)

    i0 = max(int(np.searchsorted(bins, d_min, side="right")) - 1, 0)
    i1 = min(int(np.searchsorted(bins, d_max, side="left")) + 1, len(bins))
    return bins[i0:i1]


def _bin_bias_correction(bin_ratio: NDArray[np.float64], slope_k: NDArray[np.float64] | float) -> NDArray[np.float64]:
    """
    Exponential binning bias correction factor from Michael (2013), Section 5.

    Dividing raw binned differential density by this factor removes systematic bias from finite log bin width.
    """
    k = np.asarray(slope_k, dtype=np.float64)
    beta = np.asarray(bin_ratio, dtype=np.float64)
    # f = (beta^(k/2) - beta^(-k/2)) / (k * (beta^0.5 - beta^-0.5))
    num = np.power(beta, 0.5 * k) - np.power(beta, -0.5 * k)
    den = k * (np.sqrt(beta) - 1.0 / np.sqrt(beta))
    return np.where(np.abs(k) < 1e-6, 1.0, num / den)


def _clean_diameters(
    diameters: ArrayLike,
    d_min: float | None = None,
    d_max: float | None = None,
) -> NDArray[np.float64]:
    d = np.asarray(diameters, dtype=np.float64).ravel()
    d = d[np.isfinite(d) & (d > 0.0)]
    if d_min is not None:
        d = d[d >= d_min]
    if d_max is not None:
        d = d[d <= d_max]
    return d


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
    """
    Compute a cumulative crater size-frequency distribution N(>D).

    Parameters
    ----------
    diameters : array-like
        Crater diameters (in meters, or any consistent length unit matching ``area``).
    area : float
        Counting area (in the square of the diameter unit).
    method : {"step", "points", "binned"}, default="step"
        - ``"step"``: Bell & Robbins (2026) [#sfd_cum_br26]_ empirical cumulative step function with exact Gamma error band.
        - ``"points"``: Minton et al. (2019) [#sfd_cum_m19]_ unbinned sorted points ``(D_i, i / area)``.
        - ``"binned"``: CATWG (1979) [#sfd_cum_c79]_ / Craterstats binned cumulative points at bin lower edges.
    binning : BinningType, default="pseudo-log"
        Binning scheme used when ``method="binned"``.
    error_method : {"gamma_log", "gamma_linear", "sqrt"} or None, default="gamma_log"
        Error bar / band estimator. Set to None to skip error calculation.
    d_min, d_max : float, optional
        Optional lower and upper diameter filter bounds.
    step_midpoints : bool, default=False
        When ``method="points"``, plot points at geometric step-midpoints ``sqrt(D_i * D_{i+1})``
        (Bell & Robbins, 2026 [#sfd_cum_br26]_) to eliminate right-edge visual bias.

    Returns
    -------
    SFDResult

    References
    ----------
    .. [#sfd_cum_br26] Bell, S.W., Robbins, S.J., 2026. The theory of cratering statistics: Significant improvements to existing methods for ages, slopes, and plots. ESS Open Archive. `doi:10.22541/essoar.15003583/v1 <https://doi.org/10.22541/essoar.15003583/v1>`_
    .. [#sfd_cum_m19] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
    .. [#sfd_cum_c79] Crater Analysis Techniques Working Group, Arvidson, R.E., Boyce, J.M., Chapman, C., Cintala, M., Fulchignoni, M., Moore, H., Neukum, G., Schultz, P., Soderblom, L.A., Strom, R.G., Woronow, A., Young, R., 1979. Standard techniques for presentation and analysis of crater size-frequency data. Icarus 37, 467-474. `doi:10.1016/0019-1035(79)90009-5 <https://doi.org/10.1016/0019-1035(79)90009-5>`_
    """
    if area <= 0:
        raise ValueError(f"Counting area must be positive, got {area}.")
    d = _clean_diameters(diameters, d_min=d_min, d_max=d_max)
    n_craters = int(d.size)
    if n_craters == 0:
        empty = np.empty(0, dtype=np.float64)
        return SFDResult("cumulative", method, empty, empty, empty, empty, empty, empty, 0)

    if method == "step":
        ds_desc = np.sort(d)[::-1]
        n_arr = np.arange(1, n_craters + 1, dtype=np.float64)
        d_hi = max(d_max, ds_desc[0] * 1.5) if d_max is not None else ds_desc[0] * 1.5
        d_lo = min(d_min, ds_desc[-1]) if d_min is not None else ds_desc[-1]
        edges = np.concatenate([[d_hi], ds_desc, [d_lo]])
        y_step = np.concatenate([[np.nan], n_arr / area])
        if error_method is not None:
            lo_n, hi_n = compute_count_errors(n_arr, method=error_method)
            lo_0, hi_0 = compute_count_errors(np.array([0.0]), method=error_method)
            y_lo = np.concatenate([[float(lo_0[0]) / area], lo_n / area])
            y_hi = np.concatenate([[float(hi_0[0]) / area], hi_n / area])
        else:
            y_lo = y_hi = None
        return SFDResult(
            presentation="cumulative",
            method="step",
            x=ds_desc,
            y=y_step,
            y_lo=y_lo,
            y_hi=y_hi,
            edges=edges,
            counts=n_arr,
            n_craters=n_craters,
        )

    if method == "points":
        ds_desc = np.sort(d)[::-1]
        n_arr = np.arange(1, n_craters + 1, dtype=np.float64)
        if step_midpoints and n_craters > 1:
            x_pts = np.sqrt(ds_desc[:-1] * ds_desc[1:])
            if d_min is not None:
                x_pts = np.append(x_pts, np.sqrt(ds_desc[-1] * d_min))
            else:
                n_arr = n_arr[:-1]
        else:
            x_pts = ds_desc
        y = n_arr / area
        if error_method is not None:
            lo_n, hi_n = compute_count_errors(n_arr, method=error_method)
            y_lo, y_hi = lo_n / area, hi_n / area
        else:
            y_lo = y_hi = None
        return SFDResult("cumulative", "points", x_pts, y, y_lo, y_hi, None, n_arr, n_craters)

    if method == "binned":
        lo_edge = d_min if d_min is not None else float(d.min())
        hi_edge = d_max if d_max is not None else float(d.max())
        if hi_edge <= lo_edge:
            hi_edge = lo_edge * 1.1
        bins = make_diameter_bins(lo_edge, hi_edge, binning=binning)
        counts, _ = np.histogram(d, bins=bins)
        ncum = np.cumsum(counts[::-1])[::-1].astype(np.float64)
        mask = counts > 0
        x_pts = bins[:-1][mask]
        n_use = ncum[mask]
        y = n_use / area
        if error_method is not None:
            lo_n, hi_n = compute_count_errors(n_use, method=error_method)
            y_lo, y_hi = lo_n / area, hi_n / area
        else:
            y_lo = y_hi = None
        return SFDResult("cumulative", "binned", x_pts, y, y_lo, y_hi, bins, n_use, n_craters)

    raise ValueError(f"Unsupported cumulative method '{method}'.")


def _tp_pdf_in_bin(x: NDArray[np.float64], d_lo: float, d_hi: float, alpha: float) -> NDArray[np.float64]:
    """Normalized truncated power-law differential PDF proportional to x^-(alpha+1) on [d_lo, d_hi]."""
    if abs(alpha) < 1e-4:
        return 1.0 / (x * np.log(d_hi / d_lo))
    # Work in log-ratio space to avoid overflow/underflow for steep or shallow slopes
    ratio = d_lo / d_hi
    if alpha > 0.0:
        # alpha * (x / d_lo)^-(alpha+1) / (d_lo * (1 - (d_lo/d_hi)^alpha))
        return (alpha / d_lo) * np.power(x / d_lo, -(alpha + 1.0)) / (1.0 - ratio**alpha)
    # alpha < 0: rewrite using d_hi to keep exponents bounded
    return (-alpha / d_hi) * np.power(x / d_hi, -(alpha + 1.0)) / (1.0 - ratio ** (-alpha))


def _adaptive_sash_bins(
    ds_sorted: NDArray[np.float64],
    d_min: float,
    d_max: float,
    w0: float,
    shift_frac: float,
    growth_rate: float,
    min_count: int,
    smallest_bin_min_fraction: float,
) -> NDArray[np.float64]:
    """Construct one shifted adaptive bin grid for SASH (Bell & Robbins 2026)."""
    edges = [d_min]
    first_frac = max(shift_frac, smallest_bin_min_fraction)
    cur = d_min * (w0**first_frac)
    i_start = int(np.searchsorted(ds_sorted, d_min, side="left"))
    n_tot = ds_sorted.size
    step = w0
    while cur < d_max:
        i_end = int(np.searchsorted(ds_sorted, cur, side="left"))
        if (i_end - i_start) >= min_count or cur >= ds_sorted[-1]:
            edges.append(cur)
            i_start = i_end
            step = w0
            cur = cur * step
        else:
            step *= growth_rate
            cur = cur * step
        if i_start >= n_tot and edges[-1] >= ds_sorted[-1]:
            break
    if edges[-1] < d_max:
        edges.append(d_max)
    return np.asarray(edges, dtype=np.float64)


def _compute_sash_differential(
    d: NDArray[np.float64],
    area: float,
    d_min: float | None = None,
    d_max: float | None = None,
    bins_per_decade: float = 12.0,
    growth_rate: float = 1.25,
    min_count: int = 2,
    n_shifts: int = 60,
    n_iterations: int = 5,
    n_points: int = 500,
    smallest_bin_min_fraction: float = 0.3,
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """
    Vectorized Bell & Robbins (2026) Shifted Adaptive Smooth Histogram (SASH) differential estimator.

    Supports negative/shallow local cumulative slopes ``alpha`` without lower-bound clamping.
    """
    ds = np.sort(d)
    lo = float(d_min) if d_min is not None else float(ds[0]) * 0.999
    hi = float(d_max) if d_max is not None else float(ds[-1]) * 1.5
    if hi <= lo:
        hi = lo * 2.0
    ds = ds[(ds >= lo) & (ds <= hi)]
    if ds.size < 2:
        x_grid = np.geomspace(lo, hi, max(n_points, 10))
        return x_grid, np.full_like(x_grid, np.nan)

    x_grid = np.geomspace(lo, hi, n_points)
    w0 = 10.0 ** (1.0 / bins_per_decade)
    shifts = 1.0 - np.linspace(0.0, 1.0, n_shifts, endpoint=False)
    eff_min_count = min(min_count, max(1, ds.size // 4))

    bins_list = [
        _adaptive_sash_bins(ds, lo, hi, w0, float(frac), growth_rate, eff_min_count, smallest_bin_min_fraction)
        for frac in shifts
    ]
    counts_list = [np.histogram(ds, b)[0].astype(np.float64) for b in bins_list]
    alphas_list = [np.full(len(b) - 1, 2.5, dtype=np.float64) for b in bins_list]

    def _eval_mean(a_list: list[NDArray[np.float64]]) -> NDArray[np.float64]:
        acc = np.zeros(n_points, dtype=np.float64)
        for b, cnt, alp in zip(bins_list, counts_list, a_list, strict=True):
            y = np.zeros(n_points, dtype=np.float64)
            idx = np.searchsorted(x_grid, b)
            n_bins = len(cnt)
            for j in range(n_bins):
                if cnt[j] <= 0.0:
                    continue
                i0 = int(idx[j])
                i1 = n_points if j == n_bins - 1 else int(idx[j + 1])
                if i1 > i0:
                    y[i0:i1] = (cnt[j] / area) * _tp_pdf_in_bin(x_grid[i0:i1], float(b[j]), float(b[j + 1]), float(alp[j]))
            acc += y
        return acc / len(bins_list)

    mean_y = _eval_mean(alphas_list)
    log_x = np.log10(x_grid)
    d_cap = float(ds[-1]) * 1.25
    for _ in range(n_iterations):
        log_y = np.log10(np.maximum(mean_y, 1e-300))
        new_alphas: list[NDArray[np.float64]] = []
        for b in bins_list:
            e_lo = b[:-1]
            e_hi = np.minimum(b[1:], d_cap)
            e_hi = np.maximum(e_hi, e_lo * 1.001)
            ly0 = np.interp(np.log10(e_lo), log_x, log_y)
            ly1 = np.interp(np.log10(e_hi), log_x, log_y)
            run = np.maximum(np.log10(e_hi / e_lo), 1e-6)
            slope = -(ly1 - ly0) / run - 1.0
            new_alphas.append(np.clip(slope, -1.5, 8.0))
        mean_y = _eval_mean(new_alphas)

    # Mask past the largest observed crater
    valid = x_grid <= float(ds[-1])
    return x_grid[valid], mean_y[valid]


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
    """
    Compute a differential crater size-frequency distribution -dN/dD.

    Parameters
    ----------
    diameters : array-like
        Crater diameters.
    area : float
        Counting area in matching squared length units.
    method : {"sash", "binned", "kde"}, default="sash"
        - ``"sash"``: Bell & Robbins (2026) [#sfd_dif_br26]_ Shifted Adaptive Smooth Histogram.
        - ``"binned"``: CATWG (1979) [#sfd_dif_c79]_ / Craterstats binned histogram with optional Michael (2013) [#sfd_dif_m13]_ bias correction.
        - ``"kde"``: Robbins et al. (2018) [#sfd_dif_r18]_ log-space Gaussian Kernel Density Estimate.
    binning : BinningType, default="root-2"
        Binning scheme when ``method="binned"``.
    error_method : {"gamma_log", "gamma_linear", "sqrt"} or None, default="gamma_log"
        Error estimator for binned points.
    d_min, d_max : float, optional
        Optional lower and upper diameter filter bounds.
    bin_bias_correction : bool, default=True
        Apply Michael (2013) [#sfd_dif_m13]_ exponential binning bias correction when ``method="binned"``.
    kde_bandwidth : float or str, default="silverman"
        Bandwidth passed to ``scipy.stats.gaussian_kde`` in log10(D) space.
    n_points : int, default=500
        Evaluation grid size for continuous estimators (``"sash"`` and ``"kde"``).
    sash_kwargs : dict, optional
        Extra keyword arguments forwarded to ``_compute_sash_differential``.

    Returns
    -------
    SFDResult

    References
    ----------
    .. [#sfd_dif_br26] Bell, S.W., Robbins, S.J., 2026. The theory of cratering statistics: Significant improvements to existing methods for ages, slopes, and plots. ESS Open Archive. `doi:10.22541/essoar.15003583/v1 <https://doi.org/10.22541/essoar.15003583/v1>`_
    .. [#sfd_dif_c79] Crater Analysis Techniques Working Group, Arvidson, R.E., Boyce, J.M., Chapman, C., Cintala, M., Fulchignoni, M., Moore, H., Neukum, G., Schultz, P., Soderblom, L.A., Strom, R.G., Woronow, A., Young, R., 1979. Standard techniques for presentation and analysis of crater size-frequency data. Icarus 37, 467-474. `doi:10.1016/0019-1035(79)90009-5 <https://doi.org/10.1016/0019-1035(79)90009-5>`_
    .. [#sfd_dif_m13] Michael, G.G., 2013. Planetary surface dating from crater size-frequency distribution measurements: Multiple resurfacing episodes and differential isochron fitting. Icarus 226, 885-890. `doi:10.1016/j.icarus.2013.07.004 <https://doi.org/10.1016/j.icarus.2013.07.004>`_
    .. [#sfd_dif_r18] Robbins, S.J., Riggs, J.D., Weaver, B.P., Bierhaus, E.B., Chapman, C.R., Kirchoff, M.R., Singer, K.N., Gaddis, L.R., 2018. Revised recommended methods for analyzing crater size-frequency distributions. Meteoritics & Planetary Science 53, 891-931. `doi:10.1111/maps.12990 <https://doi.org/10.1111/maps.12990>`_
    """
    if area <= 0:
        raise ValueError(f"Counting area must be positive, got {area}.")
    d = _clean_diameters(diameters, d_min=d_min, d_max=d_max)
    n_craters = int(d.size)
    if n_craters == 0:
        empty = np.empty(0, dtype=np.float64)
        return SFDResult("differential", method, empty, empty, empty, empty, empty, empty, 0)

    if method == "sash":
        kw = dict(sash_kwargs or {})
        kw.setdefault("n_points", n_points)
        x, y = _compute_sash_differential(d, area, d_min=d_min, d_max=d_max, **kw)
        return SFDResult("differential", "sash", x, y, None, None, None, None, n_craters)

    if method == "kde":
        lo = float(d_min) if d_min is not None else float(d.min())
        hi = float(d_max) if d_max is not None else float(d.max())
        if hi <= lo or n_craters < 2:
            empty = np.empty(0, dtype=np.float64)
            return SFDResult("differential", "kde", empty, empty, None, None, None, None, n_craters)
        x = np.geomspace(lo, min(hi, float(d.max())), n_points)
        kde = gaussian_kde(np.log10(d), bw_method=kde_bandwidth)
        y = (n_craters / area) * kde(np.log10(x)) / (x * np.log(10.0))
        return SFDResult("differential", "kde", x, y, None, None, None, None, n_craters)

    if method == "binned":
        lo = float(d_min) if d_min is not None else float(d.min())
        hi = float(d_max) if d_max is not None else float(d.max())
        if hi <= lo:
            hi = lo * 1.1
        bins = make_diameter_bins(lo, hi, binning=binning)
        counts, _ = np.histogram(d, bins=bins)
        widths = np.diff(bins)
        d_mean = np.sqrt(bins[:-1] * bins[1:])
        mask = counts > 0
        n_use = counts[mask].astype(np.float64)
        x_pts = d_mean[mask]
        w_use = widths[mask]
        scale = 1.0 / (w_use * area)
        if bin_bias_correction:
            beta = bins[1:][mask] / bins[:-1][mask]
            scale = scale / _bin_bias_correction(beta, -3.0)
        y = n_use * scale
        if error_method is not None:
            lo_n, hi_n = compute_count_errors(n_use, method=error_method)
            y_lo, y_hi = lo_n * scale, hi_n * scale
        else:
            y_lo = y_hi = None
        return SFDResult("differential", "binned", x_pts, y, y_lo, y_hi, bins, n_use, n_craters)

    raise ValueError(f"Unsupported differential method '{method}'.")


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
    """
    Compute a relative crater size-frequency distribution (R-plot): ``R(D) = D^3 * (-dN/dD)``.

    For ``method="binned"``, uses the CATWG (1979) [#]_ definition ``R = D_mean^3 * N / (A * dD)``
    without the differential bin-bias factor (since R is defined directly on bin counts).

    References
    ----------
    .. [#] Crater Analysis Techniques Working Group, Arvidson, R.E., Boyce, J.M., Chapman, C., Cintala, M., Fulchignoni, M., Moore, H., Neukum, G., Schultz, P., Soderblom, L.A., Strom, R.G., Woronow, A., Young, R., 1979. Standard techniques for presentation and analysis of crater size-frequency data. Icarus 37, 467-474. `doi:10.1016/0019-1035(79)90009-5 <https://doi.org/10.1016/0019-1035(79)90009-5>`_
    """
    res = compute_differential(
        diameters=diameters,
        area=area,
        method=method,
        binning=binning,
        error_method=error_method,
        d_min=d_min,
        d_max=d_max,
        bin_bias_correction=False,
        kde_bandwidth=kde_bandwidth,
        n_points=n_points,
        sash_kwargs=sash_kwargs,
    )
    factor = res.x**3
    y = res.y * factor
    y_lo = res.y_lo * factor if res.y_lo is not None else None
    y_hi = res.y_hi * factor if res.y_hi is not None else None
    return SFDResult("relative", method, res.x, y, y_lo, y_hi, res.edges, res.counts, res.n_craters)


def compute_hartmann(
    diameters: ArrayLike,
    area: float,
    binning: BinningType = "root-2",
    error_method: ErrorMethodType | None = "gamma_log",
    d_min: float | None = None,
    d_max: float | None = None,
) -> SFDResult:
    """
    Compute a Hartmann incremental crater size-frequency distribution (normalized to sqrt(2)-equivalent bins).
    """
    res = compute_differential(
        diameters=diameters,
        area=area,
        method="binned",
        binning=binning,
        error_method=error_method,
        d_min=d_min,
        d_max=d_max,
        bin_bias_correction=False,
    )
    factor = res.x * (np.sqrt(2.0) - 1.0)
    y = res.y * factor
    y_lo = res.y_lo * factor if res.y_lo is not None else None
    y_hi = res.y_hi * factor if res.y_hi is not None else None
    return SFDResult("hartmann", "binned", res.x, y, y_lo, y_hi, res.edges, res.counts, res.n_craters)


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
        return compute_cumulative(diameters=diameters, area=area, method=meth, **kwargs)
    if pres == "differential":
        return compute_differential(diameters=diameters, area=area, method=meth, **kwargs)
    if pres == "relative":
        return compute_relative(diameters=diameters, area=area, method=meth, **kwargs)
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
    """
    Evaluate a Cratermaker ``Production`` model in any SFD presentation (in SI units: m, m^-2, m^-3).

    Parameters
    ----------
    production : Production
        A Cratermaker Production component instance.
    diameters_m : array-like
        Crater diameters in meters.
    presentation : PresentationType, default="cumulative"
        Target SFD presentation.
    elapsed_n1 : float, optional
        Chronology multiplier (the number of craters formed relative to the last 1 My) applied to the size distribution of
        a separable production function. If None, the production function is evaluated between ``time_start`` and
        ``time_end``, which also holds for production functions whose size distribution changes with time.
    time_start : float, optional
        Start age in My (used if ``elapsed_n1`` is None).
    time_end : float, default=0.0
        End age in My (used if ``elapsed_n1`` is None).
    scaling : Scaling, optional
        Scaling model used to convert crater diameters to projectile diameters when
        ``production.generator_type == "projectile"``.

    Returns
    -------
    ndarray
        Expected SFD values in SI units (m^-2 for cumulative/hartmann, m^-3 for differential, dimensionless for relative).
    """
    pres = normalize_presentation(presentation)
    d = np.asarray(diameters_m, dtype=np.float64)
    is_proj = getattr(production, "generator_type", "crater") == "projectile" and scaling is not None

    def cumulative(diam: NDArray[np.float64]) -> NDArray[np.float64]:
        eval_d = np.asarray(scaling.nominal_final_to_projectile(diam), dtype=np.float64) if is_proj else diam
        if elapsed_n1 is None and time_start is not None:
            n = production.function(diameter=eval_d, time_start=time_start, time_end=time_end, validate_inputs=False)
        else:
            scale = 1.0 if elapsed_n1 is None else float(elapsed_n1)
            n = np.asarray(production.csfd(eval_d, validate_inputs=False), dtype=np.float64) * scale
        return np.asarray(n, dtype=np.float64).reshape(diam.shape)

    n_cum = cumulative(d)
    if pres == "cumulative":
        return n_cum

    # Smooth log-log derivative for differential: -dN/dD = -(N / D) * d(ln N)/d(ln D)
    eps = 1e-4
    n_lo = cumulative(d * np.exp(-eps))
    n_hi = cumulative(d * np.exp(eps))
    with np.errstate(divide="ignore", invalid="ignore"):
        dlnN_dlnD = np.log(n_hi / n_lo) / (2.0 * eps)
        dif = -n_cum * dlnN_dlnD / d

    if pres == "differential":
        return dif
    if pres == "relative":
        return (d**3) * dif
    if pres == "hartmann":
        return dif * d * (np.sqrt(2.0) - 1.0)
    raise ValueError(f"Unsupported presentation '{pres}'.")


def geometric_saturation_sfd(
    diameters_m: ArrayLike,
    presentation: PresentationType = "cumulative",
) -> NDArray[np.float64]:
    """
    Evaluate geometric saturation in any SFD presentation (SI units).

    Implements Melosh (1989) [#]_ geometric saturation (``N_>D = 1.54 D^-2``).

    References
    ----------
    .. [#] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`__
    """
    pres = normalize_presentation(presentation)
    d = np.asarray(diameters_m, dtype=np.float64)
    if pres == "cumulative":
        return 1.54 * (d**-2)
    if pres == "differential":
        return 3.08 * (d**-3)
    if pres == "relative":
        return np.full_like(d, 3.08, dtype=np.float64)
    if pres == "hartmann":
        return 3.08 * (d**-2) * (np.sqrt(2.0) - 1.0)
    raise ValueError(f"Unsupported presentation '{pres}'.")


def equilibrium_sfd(
    diameters_m: ArrayLike,
    presentation: PresentationType = "cumulative",
    model: str | float = "minton2019",
) -> tuple[NDArray[np.float64], str]:
    """
    Evaluate a crater equilibrium reference curve in any SFD presentation (SI units).

    Parameters
    ----------
    diameters_m : array-like
        Crater diameters in meters.
    presentation : PresentationType, default="cumulative"
        Target SFD presentation.
    model : str or float, default="minton2019"
        Either a named preset (``"minton2019"``, ``"trask1966"``, ``"hartmann1984"``)
        or a float giving the fraction ``f_geometric`` of geometric saturation.

    Returns
    -------
    values : ndarray
        Equilibrium SFD values in SI units.
    label : str
        Human-readable label for legends or inline annotations.
    """
    if isinstance(model, str):
        key = model.strip().lower()
        if key not in EQUILIBRIUM_MODELS:
            valid = ", ".join(EQUILIBRIUM_MODELS.keys())
            raise ValueError(f"Unknown equilibrium model '{model}'. Valid presets: {valid}, or pass a float f_geometric.")
        f_geom, label = EQUILIBRIUM_MODELS[key]
    else:
        f_geom = float(model)
        label = f"Equilibrium ({100.0 * f_geom:.2g}% geom. sat.)"
    return f_geom * geometric_saturation_sfd(diameters_m, presentation=presentation), label
