"""
Composable Matplotlib data-analysis plotting classes and styling helpers for Cratermaker.

Provides:
- ``AnalysisPlot``: Base class managing Figure/Axes lifecycle, standard styling, save/show/close.
- ``SFDPlot``: Axis-validated, composable Size-Frequency Distribution plot builder supporting
  Bell & Robbins (2026) step + exact Gamma error bands and SASH, Minton et al. (2019) unbinned
  points and inline tilted reference labels, Robbins et al. (2018) KDE, and CATWG (1979) /
  Craterstats binned presentations.
- ``TimeSeriesPlot``: Composable crater density vs. time evolution plot builder.
- ``CorePlot``: Composable virtual drill-core / vertical stratigraphy column plot builder.
- ``AgeDistributionPlot``: Composable impact-product age probability density plot builder.
- ``TransectPlot``: Composable 1D binned compositional transect plot builder.
- ``CrossSectionPlot``: Composable 2D topographic, regolith, and subsurface stratigraphic cross-section plot builder.
"""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.utils.sfd_utils import (
    DEFAULT_METHOD_BY_PRESENTATION,
    VALID_METHODS_BY_PRESENTATION,
    BinningType,
    ErrorMethodType,
    PresentationType,
    SFDResult,
    XAxisType,
    compute_sfd,
    equilibrium_sfd,
    evaluate_production_sfd,
    geometric_saturation_sfd,
    normalize_presentation,
    validate_method,
)

if TYPE_CHECKING:
    from matplotlib.axes import Axes
    from matplotlib.figure import Figure

    from cratermaker.components.production import Production

UnitsType = Literal["auto", "m", "km"]


def _merge_line_kwargs(defaults: dict[str, Any], overrides: dict[str, Any]) -> dict[str, Any]:
    """Merge default Matplotlib Line2D kwargs with caller overrides, normalizing aliases (e.g. ``lw``/``linewidth``)."""
    from matplotlib import cbook
    from matplotlib.lines import Line2D

    merged = cbook.normalize_kwargs(defaults, Line2D)
    merged.update(cbook.normalize_kwargs(overrides, Line2D))
    return merged


# Colorblind-safe default palette (grounded in Minton et al. 2019 + modern Bell & Robbins 2026 styling)
DEFAULT_PALETTE: dict[str, str] = {
    "observed": "#6a5acd",  # mediumslateblue (step / SASH)
    "observed_points": "#111111",  # near-black (classic Minton 2019 open circles)
    "observed_binned": "#222222",  # dark charcoal (CATWG / Craterstats markers)
    "observed_kde": "#2ca25f",  # emerald green (Robbins 2018 KDE)
    "emplaced": "#2b8cbe",  # cerulean blue
    "expected": "#01665e",  # deep teal (production function)
    "equilibrium": "#2166ac",  # steel blue
    "saturation": "#8c510a",  # warm brown
    "completeness": "#d95f02",  # burnt orange
    "isochron": "#999999",  # neutral grey
    "error_bar": "#555555",  # muted grey error bars
}

# Cycle of distinct colors when adding multiple user-defined series
SERIES_COLOR_CYCLE: tuple[str, ...] = (
    "#6a5acd",
    "#2b8cbe",
    "#d95f02",
    "#2ca25f",
    "#e7298a",
    "#7570b3",
    "#66a61e",
    "#e6ab02",
)


def format_natural_length(val_m: float, _pos: Any = None) -> str:
    """Format a length in meters using natural human-readable ticks (e.g. '10 m', '100 m', '1 km')."""
    if val_m <= 0 or not np.isfinite(val_m):
        return ""
    if val_m >= 1000.0:
        km = val_m / 1000.0
        return f"{km:.3g} km"
    if val_m >= 1.0:
        return f"{val_m:.3g} m"
    return f"{val_m * 100.0:.3g} cm"


def format_age_label(age_my: float) -> str:
    """Format an age in My using natural geological units (e.g. '10 Ma', '1 Ga', '3.5 Ga')."""
    age = float(age_my)
    if age >= 1000.0:
        return f"{age / 1000.0:.3g} Ga"
    if age >= 1.0:
        return f"{age:.3g} Ma"
    return f"{age * 1000.0:.3g} ka"


def resolve_isochron_ages(
    ages_my: ArrayLike | None = None,
    *,
    time_start: float | None = None,
    time_end: float | None = None,
    n_isochrons: int | None = None,
    step: float | None = None,
    spacing: Literal["log", "linear"] = "log",
    production: Production | None = None,
) -> list[float]:
    """
    Resolve a sorted list of positive isochron ages (in My) from explicit ages or timespan/spacing options.

    Parameters
    ----------
    ages_my : array-like of float, optional
        Explicit ages in My. If supplied, all other timespan/spacing parameters are ignored.
    time_start, time_end : float, optional
        Timespan endpoints in My (order-independent). Defaults to the production model's valid time range
        clamped to ``[10.0, 4000.0]`` My when available, or ``[10.0, 4000.0]`` My otherwise.
    n_isochrons : int, optional
        Number of isochrons to generate across ``[t_min, t_max]``.
    step : float, optional
        Uniform age spacing in My (overrides ``spacing`` and ``n_isochrons``).
    spacing : {"log", "linear"}, default="log"
        Spacing mode when generating isochrons without ``step``.
    production : Production, optional
        Production model used to infer default valid time bounds when ``time_start``/``time_end`` are omitted.

    Returns
    -------
    list of float
        Sorted list of positive isochron ages in My.
    """
    if ages_my is not None:
        ages = sorted({float(a) for a in np.atleast_1d(ages_my) if float(a) > 0.0})
        if not ages:
            raise ValueError("ages_my must contain at least one positive age.")
        return ages

    default_lo, default_hi = 10.0, 4000.0
    if production is not None and hasattr(production, "valid_time") and production.valid_time is not None:
        vt_lo, vt_hi = production.valid_time
        if vt_lo is not None and np.isfinite(vt_lo) and float(vt_lo) > 0.0:
            default_lo = max(float(vt_lo), 1.0)
        if vt_hi is not None and np.isfinite(vt_hi) and float(vt_hi) > default_lo:
            default_hi = min(float(vt_hi), 4300.0)

    if time_start is None and time_end is None:
        t_lo, t_hi = default_lo, default_hi
    elif time_start is not None and time_end is None:
        t_lo, t_hi = min(default_lo, float(time_start) * 0.01), float(time_start)
        t_lo = max(t_lo, 1.0)
    elif time_start is None and time_end is not None:
        t_lo, t_hi = max(float(time_end), 1.0), default_hi
    else:
        a, b = float(time_start), float(time_end)
        t_lo, t_hi = (min(a, b), max(a, b))

    if t_hi <= 0.0:
        raise ValueError("Isochron timespan must have a positive upper age.")
    if t_lo <= 0.0:
        t_lo = max(min(10.0, t_hi * 0.01), 1e-3)
    if np.isclose(t_lo, t_hi):
        return [t_hi]

    if step is not None:
        step_f = float(step)
        if step_f <= 0.0:
            raise ValueError("step must be positive.")
        vals = np.arange(t_lo, t_hi + 0.5 * step_f, step_f)
        vals = vals[vals <= t_hi * (1.0 + 1e-9)]
        return [float(v) for v in vals if v > 0.0]

    sp = str(spacing).strip().lower()
    if sp == "linear":
        n = int(n_isochrons) if n_isochrons is not None else 5
        return [float(v) for v in np.linspace(t_lo, t_hi, max(n, 2))]
    if sp == "log":
        if n_isochrons is not None:
            return [float(v) for v in np.geomspace(t_lo, t_hi, max(int(n_isochrons), 2))]
        # Nice geological defaults within [t_lo, t_hi]
        candidates = [1.0, 10.0, 100.0, 1000.0, 3000.0, 3500.0, 4000.0]
        picked = [c for c in candidates if t_lo <= c <= t_hi]
        if len(picked) >= 2:
            return picked
        return [float(v) for v in np.geomspace(t_lo, t_hi, 5)]
    raise ValueError(f"Unsupported spacing {spacing!r}; expected 'log' or 'linear'.")


def add_tilted_line_label(
    ax: Axes,
    x_val: float,
    y_val: float,
    slope_loglog: float,
    text: str,
    color: str,
    fontsize: float = 7.5,
    offset_pts: tuple[float, float] = (0.0, 1.0),
    ha: str = "right",
) -> Any:
    """Place an inline label rotated parallel to a power-law reference line in display coordinates."""
    p1 = ax.transData.transform((x_val, y_val))
    x2 = x_val * 1.1
    y2 = y_val * (1.1**slope_loglog)
    p2 = ax.transData.transform((x2, y2))
    angle = float(np.degrees(np.arctan2(p2[1] - p1[1], p2[0] - p1[0])))
    return ax.annotate(
        text,
        xy=(x_val, y_val),
        xytext=offset_pts,
        textcoords="offset points",
        rotation=angle,
        rotation_mode="anchor",
        color=color,
        fontsize=fontsize,
        ha=ha,
        va="bottom",
        bbox={"boxstyle": "square,pad=0.05", "fc": "white", "ec": "none", "alpha": 0.78},
    )


class AnalysisPlot:
    """
    Base class for single-panel Cratermaker Matplotlib data-analysis plots.

    Owns ``.fig`` and ``.ax`` (creating a new figure if ``ax`` is not provided) and provides
    standard styling, saving, displaying, and closing helpers while exposing the underlying
    Matplotlib objects for arbitrary user customization.
    """

    def __init__(
        self,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ):
        import matplotlib.pyplot as plt

        self._owns_figure = ax is None
        if ax is None:
            self._fig, self._ax = plt.subplots(figsize=figsize, dpi=dpi, layout="constrained")
        else:
            self._ax = ax
            self._fig = ax.figure
        self.palette: dict[str, str] = {**DEFAULT_PALETTE, **(palette or {})}
        self.layers: list[dict[str, Any]] = []
        self._finalized: bool = False

    @property
    def fig(self) -> Figure:
        """The Matplotlib Figure containing this plot."""
        return self._fig

    @property
    def ax(self) -> Axes:
        """The Matplotlib Axes for this plot."""
        return self._ax

    def set_title(self, title: str | None, **kwargs: Any) -> AnalysisPlot:
        """Set the axes title."""
        if title is not None:
            kwargs.setdefault("fontsize", 11.0)
            kwargs.setdefault("fontweight", "bold")
            self.ax.set_title(title, **kwargs)
        return self

    def save(self, filename: str | Path, dpi: int | None = None, **kwargs: Any) -> Path:
        """Save the figure to disk."""
        path = Path(filename)
        path.parent.mkdir(parents=True, exist_ok=True)
        self.fig.savefig(path, dpi=dpi or self.fig.get_dpi(), **kwargs)
        return path

    def show(self) -> None:
        """Display the figure interactively."""
        import matplotlib.pyplot as plt

        plt.show()

    def close(self) -> None:
        """Close the underlying Matplotlib figure."""
        import matplotlib.pyplot as plt

        plt.close(self.fig)


class SFDPlot(AnalysisPlot):
    """
    Axis-validated, composable Size-Frequency Distribution (SFD) plot builder.

    Declare the ``y_axis`` and ``x_axis`` first so incompatible estimators are caught immediately
    and all data series and reference curves (expected production, equilibrium, geometric saturation,
    isochrons, completeness) transform cleanly into the same units and presentation.

    Default style follows Bell & Robbins (2026) [#bell_theory_2026]_: cumulative step function with exact Gamma 1-sigma
    log-error band and Craterstats-style natural length ticks (``100 m``, ``1 km``).

    Examples
    --------
    >>> p = SFDPlot(y_axis="relative", x_axis="diameter", units="auto")
    >>> p.add_observed(diameters, area, method="sash")
    >>> p.add_observed(diameters, area, method="binned", binning="root-2")
    >>> p.add_equilibrium("minton2019")
    >>> p.finalize()
    >>> p.ax.set_title("My custom R-plot")

    References
    ----------
    .. [#bell_theory_2026] Bell, S.W., Robbins, S.J., 2026. The theory of cratering statistics: Significant improvements to existing methods for ages, slopes, and plots. ESS Open Archive. `doi:10.22541/essoar.15003583/v1 <https://doi.org/10.22541/essoar.15003583/v1>`_
    """

    def __init__(
        self,
        y_axis: str = "cumulative",
        x_axis: XAxisType = "diameter",
        units: UnitsType = "auto",
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
        *,
        counting: Any | None = None,
        interval: int | None = None,
        production: Production | None = None,
        scaling: Any | None = None,
        elapsed_n1: float | None = None,
        time_start: float | None = None,
        time_end: float = 0.0,
        d_min: float | None = None,
        d_max: float | None = None,
    ):
        super().__init__(ax=ax, figsize=figsize, dpi=dpi, palette=palette)
        self.y_axis: PresentationType = normalize_presentation(y_axis)
        if x_axis not in ("diameter", "radius"):
            raise ValueError(f"x_axis must be 'diameter' or 'radius', got '{x_axis}'.")
        self.x_axis: XAxisType = x_axis
        if units not in ("auto", "m", "km"):
            raise ValueError(f"units must be 'auto', 'm', or 'km', got '{units}'.")
        self.units: UnitsType = units

        # Optional bound Cratermaker context so .add_observed() / .add_expected() / .add_completeness() work with zero args
        self._counting = counting
        self._interval = interval
        self._production = production
        if scaling is None and counting is not None:
            morph = getattr(counting, "morphology", None)
            scaling = getattr(morph, "scaling", None) if morph is not None else None
        self._scaling = scaling
        self._elapsed_n1 = elapsed_n1
        self._time_start = time_start
        self._time_end = time_end
        self._default_d_min = d_min
        self._default_d_max = d_max

        # Internal tracking of data bounds (in plotted x-units and plotted y-units) for auto-limits and reference curves
        self._data_x_min: float | None = None
        self._data_x_max: float | None = None
        self._data_y_min: float | None = None
        self._data_y_max: float | None = None
        self._pending_refs: list[dict[str, Any]] = []
        self._inline_labels: list[dict[str, Any]] = []
        self._series_idx: int = 0

    @property
    def valid_methods(self) -> tuple[str, ...]:
        """Estimation methods compatible with this plot's ``y_axis``."""
        return VALID_METHODS_BY_PRESENTATION[self.y_axis]

    @property
    def default_method(self) -> str:
        """Default estimation method for this plot's ``y_axis``."""
        return DEFAULT_METHOD_BY_PRESENTATION[self.y_axis]

    @property
    def _x_to_plot_factor(self) -> float:
        """Multiplier converting crater diameter in meters to plotted x coordinates."""
        size_fac = 0.5 if self.x_axis == "radius" else 1.0
        unit_fac = 1e-3 if self.units == "km" else 1.0  # "auto" and "m" both plot x in meters
        return size_fac * unit_fac

    @property
    def _y_area_unit_label(self) -> str:
        return "m" if self.units == "m" else "km"

    @property
    def _y_from_si_factor(self) -> float:
        """Multiplier converting SI y values (m^-2, m^-3, or dimensionless) into plotted y units."""
        use_km = self.units in ("auto", "km")
        if self.y_axis in ("cumulative", "hartmann"):
            return 1e6 if use_km else 1.0
        if self.y_axis == "differential":
            # -dN/dr = 2 * (-dN/dD) when x_axis == 'radius'
            rad_fac = 2.0 if self.x_axis == "radius" else 1.0
            unit_fac = 1e9 if use_km else 1.0
            return rad_fac * unit_fac
        # relative (R-plot) is dimensionless
        return 1.0

    def _record_bounds(self, x_plot: NDArray[np.float64], y_plot: NDArray[np.float64]) -> None:
        xf = x_plot[np.isfinite(x_plot) & (x_plot > 0)]
        yf = y_plot[np.isfinite(y_plot) & (y_plot > 0)]
        if xf.size > 0:
            xmin, xmax = float(xf.min()), float(xf.max())
            self._data_x_min = xmin if self._data_x_min is None else min(self._data_x_min, xmin)
            self._data_x_max = xmax if self._data_x_max is None else max(self._data_x_max, xmax)
        if yf.size > 0:
            ymin, ymax = float(yf.min()), float(yf.max())
            self._data_y_min = ymin if self._data_y_min is None else min(self._data_y_min, ymin)
            self._data_y_max = ymax if self._data_y_max is None else max(self._data_y_max, ymax)

    def _default_style_for_series(self, role: str, method: str) -> dict[str, Any]:
        if role == "observed":
            if method == "step":
                return {"color": self.palette["observed"], "lw": 1.7, "fill_alpha": 0.20}
            if method == "points":
                return {"color": self.palette["observed_points"], "marker": "o", "mfc": "none", "ms": 4.2, "mew": 0.9}
            if method == "binned":
                return {"color": self.palette["observed_binned"], "marker": "s" if self.y_axis != "cumulative" else "o", "mfc": "white", "ms": 4.5, "mew": 1.0}
            if method == "sash":
                return {"color": self.palette["observed"], "lw": 2.2}
            if method == "kde":
                return {"color": self.palette["observed_kde"], "lw": 1.4, "alpha": 0.9}
        elif role == "emplaced":
            return {"color": self.palette["emplaced"], "lw": 1.3, "alpha": 0.85, "fill_alpha": 0.10}
        color = SERIES_COLOR_CYCLE[self._series_idx % len(SERIES_COLOR_CYCLE)]
        self._series_idx += 1
        return {"color": color, "lw": 1.6, "fill_alpha": 0.16}

    def add_series(
        self,
        diameters_m: ArrayLike,
        area_m2: float,
        method: str = "auto",
        *,
        role: str = "custom",
        label: str | None = None,
        binning: BinningType | None = None,
        error_method: ErrorMethodType | None = "gamma_log",
        show_errors: bool = True,
        d_min: float | None = None,
        d_max: float | None = None,
        step_midpoints: bool = False,
        bin_bias_correction: bool = True,
        kde_bandwidth: float | str = "silverman",
        sash_kwargs: dict[str, Any] | None = None,
        **style_kwargs: Any,
    ) -> SFDPlot:
        """
        Compute and plot a crater diameter series on the current axes.

        Validates ``method`` against ``self.y_axis`` before computing.
        """
        meth = validate_method(self.y_axis, method)
        eff_err = error_method if show_errors else None
        eff_binning = binning if binning is not None else ("pseudo-log" if self.y_axis == "cumulative" else "root-2")

        compute_kw: dict[str, Any] = {
            "d_min": d_min,
            "d_max": d_max,
        }
        if self.y_axis == "cumulative":
            compute_kw.update({"binning": eff_binning, "error_method": eff_err, "step_midpoints": step_midpoints})
        elif self.y_axis == "differential":
            compute_kw.update(
                {
                    "binning": eff_binning,
                    "error_method": eff_err,
                    "bin_bias_correction": bin_bias_correction,
                    "kde_bandwidth": kde_bandwidth,
                    "sash_kwargs": sash_kwargs,
                }
            )
        elif self.y_axis == "relative":
            compute_kw.update(
                {
                    "binning": eff_binning,
                    "error_method": eff_err,
                    "kde_bandwidth": kde_bandwidth,
                    "sash_kwargs": sash_kwargs,
                }
            )
        elif self.y_axis == "hartmann":
            compute_kw.update({"binning": eff_binning, "error_method": eff_err})

        res: SFDResult = compute_sfd(
            diameters=diameters_m,
            area=float(area_m2),
            presentation=self.y_axis,
            method=meth,
            **compute_kw,
        )
        if res.n_craters == 0:
            return self

        xfac = self._x_to_plot_factor
        yfac = self._y_from_si_factor
        style = self._default_style_for_series(role=role, method=meth)
        fill_alpha = style_kwargs.pop("fill_alpha", style.pop("fill_alpha", 0.18))
        error_label = style_kwargs.pop("error_label", None)
        style.update(style_kwargs)
        color = style.get("color", self.palette["observed"])

        if label is None:
            role_title = role.capitalize() if role != "custom" else "Craters"
            if meth == "step":
                label = f"{role_title} (step)"
            elif meth == "points":
                label = f"{role_title}"
            elif meth == "binned":
                label = f"{role_title} ({eff_binning} binned)"
            elif meth == "sash":
                label = f"{role_title} (SASH)"
            elif meth == "kde":
                label = f"{role_title} (KDE)"

        if meth == "step" and res.edges is not None:
            edges_p = res.edges * xfac
            y_p = res.y * yfac
            self._record_bounds(res.x * xfac, y_p)
            self.ax.hlines(
                y_p,
                edges_p[:-1],
                edges_p[1:],
                color=color,
                lw=style.get("lw", 1.7),
                alpha=style.get("alpha", 1.0),
                linestyle=style.get("linestyle", style.get("ls", "-")),
                label=label,
                zorder=style.get("zorder", 5),
            )
            if show_errors and res.y_lo is not None and res.y_hi is not None:
                y_lo_p = np.maximum(res.y_lo * yfac, 1e-30)
                y_hi_p = res.y_hi * yfac
                self.ax.fill_between(
                    np.repeat(edges_p, 2)[1:-1],
                    np.repeat(y_lo_p, 2),
                    np.repeat(y_hi_p, 2),
                    color=color,
                    alpha=fill_alpha,
                    edgecolor="none",
                    label=error_label,
                    zorder=style.get("zorder", 5) - 1,
                )
        elif meth in ("sash", "kde"):
            x_p = res.x * xfac
            y_p = res.y * yfac
            self._record_bounds(x_p, y_p)
            self.ax.plot(
                x_p,
                y_p,
                color=color,
                lw=style.get("lw", 2.0),
                alpha=style.get("alpha", 1.0),
                linestyle=style.get("linestyle", style.get("ls", "-")),
                label=label,
                zorder=style.get("zorder", 5),
            )
        else:
            # "points" or "binned"
            x_p = res.x * xfac
            y_p = res.y * yfac
            self._record_bounds(x_p, y_p)
            marker = style.get("marker", "o")
            mfc = style.get("mfc", "white" if meth == "binned" else "none")
            mec = style.get("mec", color)
            ms = style.get("ms", 4.5)
            mew = style.get("mew", 1.0)
            zorder = style.get("zorder", 6)
            if show_errors and res.y_lo is not None and res.y_hi is not None and meth == "binned":
                err_lo = np.maximum(y_p - res.y_lo * yfac, 0.0)
                err_hi = np.maximum(res.y_hi * yfac - y_p, 0.0)
                self.ax.errorbar(
                    x_p,
                    y_p,
                    yerr=[err_lo, err_hi],
                    fmt=marker,
                    color=color,
                    mfc=mfc,
                    mec=mec,
                    ecolor=style.get("ecolor", self.palette["error_bar"]),
                    ms=ms,
                    mew=mew,
                    elinewidth=style.get("elinewidth", 0.9),
                    capsize=style.get("capsize", 0 if self.y_axis == "cumulative" else 2),
                    label=label,
                    zorder=zorder,
                )
            else:
                self.ax.plot(
                    x_p,
                    y_p,
                    linestyle="none",
                    marker=marker,
                    color=color,
                    mfc=mfc,
                    mec=mec,
                    ms=ms,
                    mew=mew,
                    alpha=style.get("alpha", 1.0),
                    label=label,
                    zorder=zorder,
                )

        self.layers.append({"kind": "series", "role": role, "method": meth, "result": res, "label": label})
        return self

    def add_observed(
        self,
        method: str = "auto",
        *,
        diameters_m: ArrayLike | None = None,
        area_m2: float | None = None,
        interval: int | None = None,
        use_measured_properties: bool = True,
        **kwargs: Any,
    ) -> SFDPlot:
        """
        Add an observed crater count series to the plot.

        When the ``SFDPlot`` was created from a ``Counting`` or ``Simulation`` object, ``diameters_m``
        and ``area_m2`` are populated automatically.
        """
        if diameters_m is None:
            if self._counting is None:
                raise ValueError("diameters_m must be provided when SFDPlot is not bound to a Counting object.")
            iv = self._interval if interval is None else interval
            diameters_m = self._counting.get_diameters(
                crater_type="observed",
                interval=iv,
                use_measured_properties=use_measured_properties,
            )
        if area_m2 is None:
            if self._counting is None:
                raise ValueError("area_m2 must be provided when SFDPlot is not bound to a Counting object.")
            area_m2 = self._counting.counting_area
        kwargs.setdefault("d_min", self._default_d_min)
        kwargs.setdefault("d_max", self._default_d_max)
        return self.add_series(diameters_m, area_m2, method=method, role="observed", **kwargs)

    def add_emplaced(
        self,
        method: str = "auto",
        *,
        diameters_m: ArrayLike | None = None,
        area_m2: float | None = None,
        interval: int | None = None,
        cumulative_emplaced: bool = True,
        **kwargs: Any,
    ) -> SFDPlot:
        """
        Add an emplaced crater count series to the plot.

        When bound to a ``Counting`` or ``Simulation`` object, ``diameters_m`` and ``area_m2``
        are populated automatically (accumulated across all intervals up to ``interval`` by default).
        """
        if diameters_m is None:
            if self._counting is None:
                raise ValueError("diameters_m must be provided when SFDPlot is not bound to a Counting object.")
            iv = self._interval if interval is None else interval
            diameters_m = self._counting.get_diameters(
                crater_type="emplaced",
                interval=iv,
                use_measured_properties=False,
                cumulative_emplaced=cumulative_emplaced,
                d_min=kwargs.get("d_min", self._default_d_min),
            )
        if area_m2 is None:
            if self._counting is None:
                raise ValueError("area_m2 must be provided when SFDPlot is not bound to a Counting object.")
            area_m2 = self._counting.counting_area
        kwargs.setdefault("show_errors", False)
        kwargs.setdefault("d_min", self._default_d_min)
        kwargs.setdefault("d_max", self._default_d_max)
        return self.add_series(diameters_m, area_m2, method=method, role="emplaced", **kwargs)

    def add_expected(
        self,
        production: Production | None = None,
        *,
        elapsed_n1: float | None = None,
        time_start: float | None = None,
        time_end: float = 0.0,
        label: str | None = "Expected production",
        **style_kwargs: Any,
    ) -> SFDPlot:
        """Queue an expected production function curve (rendered across the finalized x-range)."""
        prod = production if production is not None else self._production
        if prod is None:
            raise ValueError("production must be provided when SFDPlot is not bound to a Production model.")
        if elapsed_n1 is None and time_start is None:
            # The bound context: the time window of the surface, or else its chronology multiplier
            if self._time_start is not None:
                time_start, time_end = self._time_start, self._time_end
            else:
                elapsed_n1 = self._elapsed_n1
        n1 = elapsed_n1
        self._pending_refs.append(
            {
                "kind": "expected",
                "production": prod,
                "elapsed_n1": n1,
                "time_start": time_start,
                "time_end": time_end,
                "label": label,
                "style": style_kwargs,
            }
        )
        return self

    def add_equilibrium(
        self,
        model: str | float = "minton2019",
        *,
        label: str | None = None,
        inline_label: bool = False,
        **style_kwargs: Any,
    ) -> SFDPlot:
        """Queue an equilibrium reference line (e.g. 'minton2019', 'trask1966', 'hartmann1984', or float f_geom)."""
        self._pending_refs.append(
            {
                "kind": "equilibrium",
                "model": model,
                "label": label,
                "inline_label": inline_label,
                "style": style_kwargs,
            }
        )
        return self

    def add_saturation(
        self,
        *,
        label: str | None = "Geometric saturation",
        inline_label: bool = False,
        **style_kwargs: Any,
    ) -> SFDPlot:
        """
        Queue the geometric saturation reference line.

        Uses the Melosh (1989) [#melosh_craterbook_1989]_ definition of geometric saturation.

        References
        ----------
        .. [#melosh_craterbook_1989] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`__
        """
        self._pending_refs.append(
            {
                "kind": "saturation",
                "label": label,
                "inline_label": inline_label,
                "style": style_kwargs,
            }
        )
        return self

    def add_isochrons(
        self,
        ages_my: ArrayLike | None = None,
        *,
        time_start: float | None = None,
        time_end: float | None = None,
        n_isochrons: int | None = None,
        step: float | None = None,
        spacing: Literal["log", "linear"] = "log",
        production: Production | None = None,
        label_ages: bool | Literal["inline", "legend"] = False,
        label_position: float = 0.25,
        show_extrapolation: bool = False,
        extrapolation_kwargs: dict[str, Any] | None = None,
        **style_kwargs: Any,
    ) -> SFDPlot:
        """
        Queue a family of production function isochrons using the expected value of the production model.

        Parameters
        ----------
        ages_my : array-like of float, optional
            Explicit isochron ages in My. If omitted, ages are generated from ``time_start``,
            ``time_end``, ``n_isochrons``, ``step``, and ``spacing``.
        time_start, time_end : float, optional
            Timespan endpoints in My (order-independent).
        n_isochrons : int, optional
            Number of isochrons across the timespan.
        step : float, optional
            Uniform spacing in My between isochrons.
        spacing : {"log", "linear"}, default="log"
            Spacing mode when generating isochrons without ``step``.
        production : Production, optional
            Production model to evaluate. Defaults to the bound ``Production`` instance.
        label_ages : bool or {"inline", "legend"}, default=False
            If ``True`` or ``"inline"``, place age annotations along each curve; if ``"legend"``,
            add each isochron to the legend.
        label_position : float, default=0.25
            Fractional log-x position along the curve (in ``[0.05, 0.95]``) for inline age labels.
        show_extrapolation : bool, default=False
            If True and ``production.sfd_range`` is defined, draw extrapolated segments outside
            ``sfd_range`` with a distinct dash-dot style.
        extrapolation_kwargs : dict, optional
            Matplotlib keyword overrides for extrapolated segments when ``show_extrapolation=True``.
        **style_kwargs : Any
            Matplotlib line styling forwarded to ``ax.plot``.
        """
        prod = production if production is not None else self._production
        if prod is None:
            raise ValueError("production must be provided when SFDPlot is not bound to a Production model.")
        resolved_ages = resolve_isochron_ages(
            ages_my,
            time_start=time_start,
            time_end=time_end,
            n_isochrons=n_isochrons,
            step=step,
            spacing=spacing,
            production=prod,
        )
        self._pending_refs.append(
            {
                "kind": "isochrons",
                "production": prod,
                "ages_my": resolved_ages,
                "label_ages": label_ages,
                "label_position": float(np.clip(label_position, 0.05, 0.95)),
                "show_extrapolation": bool(show_extrapolation),
                "extrapolation_kwargs": dict(extrapolation_kwargs or {}),
                "style": style_kwargs,
            }
        )
        return self

    def add_completeness(
        self,
        diameter_m: float | None = None,
        *,
        label: str | None = None,
        **style_kwargs: Any,
    ) -> SFDPlot:
        """Add a vertical reference line at the mesh-tagging completeness limit."""
        if diameter_m is None:
            if self._counting is None:
                raise ValueError("diameter_m must be provided when SFDPlot is not bound to a Counting object.")
            diameter_m = self._counting.completeness_diameter
        x_pos = float(diameter_m) * self._x_to_plot_factor
        if label is None:
            size_m = 0.5 * float(diameter_m) if self.x_axis == "radius" else float(diameter_m)
            label = f"Completeness ({format_natural_length(size_m)})"
        style = {
            "color": self.palette["completeness"],
            "ls": ":",
            "lw": 1.2,
            "zorder": 3,
            **style_kwargs,
        }
        self.ax.axvline(x_pos, label=label, **style)
        self.layers.append({"kind": "completeness", "x": x_pos, "label": label})
        return self

    def _default_axis_labels(self) -> tuple[str, str]:
        area_u = self._y_area_unit_label
        if self.x_axis == "radius":
            x_base = "Crater radius $r$"
            if self.y_axis == "cumulative":
                y_lbl = f"Cumulative crater density $n_{{>r}}$ ({area_u}$^{{-2}}$)"
            elif self.y_axis == "differential":
                y_lbl = f"Differential crater density $-dn/dr$ ({area_u}$^{{-3}}$)"
            elif self.y_axis == "relative":
                y_lbl = "Relative crater density $R$"
            else:
                y_lbl = f"Craters per $\\sqrt{{2}}$-bin ({area_u}$^{{-2}}$)"
        else:
            x_base = "Crater diameter"
            if self.y_axis == "cumulative":
                y_lbl = f"Cumulative crater density $N_{{>D}}$ ({area_u}$^{{-2}}$)"
            elif self.y_axis == "differential":
                y_lbl = f"Differential crater density $-dN/dD$ ({area_u}$^{{-3}}$)"
            elif self.y_axis == "relative":
                y_lbl = "Relative crater density $R$"
            else:
                y_lbl = f"Craters per $\\sqrt{{2}}$-bin ({area_u}$^{{-2}}$)"
        x_lbl = x_base if self.units == "auto" else f"{x_base} ({self.units})"
        return x_lbl, y_lbl

    def _render_pending_refs(self, x_lo_plot: float, x_hi_plot: float) -> None:
        xfac = self._x_to_plot_factor
        yfac = self._y_from_si_factor
        d_lo_m = max(x_lo_plot / xfac, 1e-4)
        d_hi_m = max(x_hi_plot / xfac, d_lo_m * 10.0)
        d_grid_m = np.geomspace(d_lo_m, d_hi_m, 400)
        x_grid_p = d_grid_m * xfac

        slope_map = {"cumulative": -2.0, "differential": -3.0, "relative": 0.0, "hartmann": -2.0}
        ref_slope = slope_map[self.y_axis]

        while self._pending_refs:
            ref = self._pending_refs.pop(0)
            kind = ref["kind"]
            style = dict(ref["style"])

            if kind == "expected":
                y_p = (
                    evaluate_production_sfd(
                        ref["production"],
                        d_grid_m,
                        presentation=self.y_axis,
                        elapsed_n1=ref["elapsed_n1"],
                        time_start=ref["time_start"],
                        time_end=ref["time_end"],
                        scaling=self._scaling,
                    )
                    * yfac
                )
                kw = {"color": self.palette["expected"], "ls": "-.", "lw": 1.6, "zorder": 4, **style}
                self.ax.plot(x_grid_p, y_p, label=ref["label"], **kw)
                self.layers.append({"kind": "expected", "label": ref["label"]})

            elif kind == "equilibrium":
                y_si, default_lbl = equilibrium_sfd(d_grid_m, presentation=self.y_axis, model=ref["model"])
                y_p = y_si * yfac
                lbl = ref["label"] if ref["label"] is not None else default_lbl
                kw = {"color": self.palette["equilibrium"], "ls": "--", "lw": 1.35, "zorder": 3, **style}
                self.ax.plot(x_grid_p, y_p, label=None if ref["inline_label"] else lbl, **kw)
                if ref["inline_label"]:
                    self._inline_labels.append(
                        {"x_grid": x_grid_p, "y_grid": y_p, "slope": ref_slope, "text": lbl, "color": kw["color"]}
                    )
                self.layers.append({"kind": "equilibrium", "label": lbl})

            elif kind == "saturation":
                y_p = geometric_saturation_sfd(d_grid_m, presentation=self.y_axis) * yfac
                lbl = ref["label"]
                kw = {"color": self.palette["saturation"], "ls": (0, (6, 3)), "lw": 1.35, "zorder": 3, **style}
                self.ax.plot(x_grid_p, y_p, label=None if ref["inline_label"] else lbl, **kw)
                if ref["inline_label"]:
                    self._inline_labels.append(
                        {"x_grid": x_grid_p, "y_grid": y_p, "slope": ref_slope, "text": lbl, "color": kw["color"]}
                    )
                self.layers.append({"kind": "saturation", "label": lbl})

            elif kind == "isochrons":
                prod = ref["production"]
                label_ages = ref.get("label_ages", False)
                label_pos = ref.get("label_position", 0.25)
                show_extrap = ref.get("show_extrapolation", False)
                extrap_kw = {
                    "color": "#d95f02",
                    "ls": "-.",
                    "lw": 1.3,
                    "alpha": 0.85,
                    "zorder": 2,
                    **ref.get("extrapolation_kwargs", {}),
                }
                default_color = "#222222" if label_ages else self.palette["isochron"]
                default_alpha = 0.85 if label_ages else 0.55
                default_lw = 1.0 if label_ages else 0.7
                kw = {"color": default_color, "ls": "-", "lw": default_lw, "alpha": default_alpha, "zorder": 1, **style}
                sfd_range = getattr(prod, "sfd_range", None) if show_extrap else None
                for age in ref["ages_my"]:
                    y_p = (
                        evaluate_production_sfd(
                            prod,
                            d_grid_m,
                            presentation=self.y_axis,
                            time_start=age,
                            time_end=0.0,
                            scaling=self._scaling,
                        )
                        * yfac
                    )
                    age_txt = format_age_label(age)
                    leg_lbl = age_txt if label_ages == "legend" else None
                    if sfd_range is not None and len(sfd_range) == 2:
                        d_sfd_lo, d_sfd_hi = float(sfd_range[0]), float(sfd_range[1])
                        in_r = (d_grid_m >= d_sfd_lo) & (d_grid_m <= d_sfd_hi)
                        lo_r = d_grid_m < d_sfd_lo
                        hi_r = d_grid_m > d_sfd_hi
                        if np.any(in_r):
                            self.ax.plot(x_grid_p[in_r], y_p[in_r], label=leg_lbl, **kw)
                        if np.any(lo_r):
                            self.ax.plot(x_grid_p[lo_r], y_p[lo_r], **extrap_kw)
                        if np.any(hi_r):
                            self.ax.plot(x_grid_p[hi_r], y_p[hi_r], **extrap_kw)
                    else:
                        self.ax.plot(x_grid_p, y_p, label=leg_lbl, **kw)
                    if label_ages is True or label_ages == "inline":
                        idx = int(np.clip(round(label_pos * (len(x_grid_p) - 1)), 1, len(x_grid_p) - 2))
                        if np.isfinite(y_p[idx]) and y_p[idx] > 0.0:
                            # Estimate local log-log slope for tilted label alignment
                            y_prev = y_p[max(idx - 1, 0)]
                            y_next = y_p[min(idx + 1, len(y_p) - 1)]
                            if y_prev > 0.0 and y_next > 0.0:
                                local_slope = float(
                                    np.log(y_next / y_prev) / np.log(x_grid_p[min(idx + 1, len(x_grid_p) - 1)] / x_grid_p[max(idx - 1, 0)])
                                )
                            else:
                                local_slope = ref_slope
                            self._inline_labels.append(
                                {
                                    "x_grid": x_grid_p,
                                    "y_grid": y_p,
                                    "slope": local_slope,
                                    "text": age_txt,
                                    "color": kw["color"],
                                    "frac": label_pos,
                                }
                            )
                self.layers.append({"kind": "isochrons", "ages_my": ref["ages_my"]})

    def _default_counting_limits(self) -> tuple[tuple[float, float], tuple[float, float]] | None:
        """Compute stable, simulation-aware (xlim, ylim) in plot units when bound to a Counting model."""
        cnt = self._counting
        if cnt is None:
            return None
        area_m2 = float(getattr(cnt, "counting_area", 0.0) or 0.0)
        d_comp = float(getattr(cnt, "completeness_diameter", 0.0) or 0.0)
        if area_m2 <= 0.0:
            return None

        xfac = self._x_to_plot_factor
        yfac = self._y_from_si_factor
        d_region_m = 2.0 * float(np.sqrt(area_m2 / np.pi))

        d_min_attr = self._default_d_min
        d_max_attr = self._default_d_max
        d_lo_m = float(d_min_attr) if d_min_attr is not None else max(d_comp * 0.5, d_region_m * 1e-3, 1.0)
        if d_max_attr is not None:
            d_hi_m = float(d_max_attr)
        else:
            d_hi_m = max(d_region_m, d_lo_m * 50.0)
            if hasattr(cnt, "get_diameters"):
                try:
                    emp_d = np.asarray(
                        cnt.get_diameters("emplaced", interval=self._interval, use_measured_properties=False),
                        dtype=np.float64,
                    )
                    if emp_d.size > 0:
                        d_hi_m = max(d_hi_m, float(np.nanmax(emp_d)) * 1.25)
                except (ValueError, TypeError, KeyError, AttributeError, OSError, RuntimeError):
                    emp_d = None
        if d_hi_m <= d_lo_m:
            d_hi_m = d_lo_m * 50.0

        x_lo = d_lo_m * xfac
        x_hi = d_hi_m * xfac

        if self.y_axis == "relative":
            y_lo, y_hi = 1e-3, 1.0
        elif self.y_axis == "differential":
            y_lo = (0.15 / (area_m2 * d_hi_m)) * yfac
            y_hi = float(geometric_saturation_sfd(np.array([d_lo_m]), presentation="differential")[0]) * yfac * 2.0
        else:
            # cumulative or hartmann: 0.15 / area covers the 1-sigma exact Gamma lower error bound for N=1 (~0.173 / area)
            y_lo = (0.15 / area_m2) * yfac
            y_sat = float(geometric_saturation_sfd(np.array([d_lo_m]), presentation=self.y_axis)[0]) * yfac
            y_hi = max(y_sat * 1.5, y_lo * 1e3)

        return (x_lo, x_hi), (y_lo, y_hi)

    def finalize(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        legend: bool = True,
        legend_kwargs: dict[str, Any] | None = None,
        title: str | None = None,
        grid: bool = True,
    ) -> SFDPlot:
        """
        Render queued reference curves, apply log scales, ticks, limits, inline labels, and legend.
        """
        import matplotlib.ticker as ticker

        self.ax.set_xscale("log")
        self.ax.set_yscale("log")

        cnt_limits = self._default_counting_limits()

        # Determine x-limits (stable counting bounds when bound, else auto-padded around data)
        if xlim is not None:
            x_lo, x_hi = float(xlim[0]), float(xlim[1])
        elif cnt_limits is not None:
            x_lo, x_hi = cnt_limits[0]
        elif self._data_x_min is not None and self._data_x_max is not None:
            x_lo = self._data_x_min * 0.75
            x_hi = self._data_x_max * 1.6
        else:
            x_lo, x_hi = (10.0, 1e4) if self.units != "km" else (1e-2, 10.0)

        self._render_pending_refs(x_lo, x_hi)

        # Determine y-limits
        if ylim is not None:
            y_lo, y_hi = float(ylim[0]), float(ylim[1])
        elif cnt_limits is not None:
            y_lo, y_hi = cnt_limits[1]
        elif self._data_y_min is not None and self._data_y_max is not None:
            if self.y_axis == "relative":
                y_lo = self._data_y_min * 0.45
                y_hi = max(self._data_y_max * 2.5, 0.3)
            else:
                y_lo = self._data_y_min * 0.35
                y_hi = self._data_y_max * 3.5
        else:
            ys = [
                np.asarray(line.get_ydata(), dtype=np.float64)
                for line in self.ax.get_lines()
            ]
            pos_ys = [y[(y > 0.0) & np.isfinite(y)] for y in ys]
            pos_ys = [y for y in pos_ys if y.size > 0]
            if pos_ys:
                all_y = np.concatenate(pos_ys)
                y_lo = float(np.min(all_y)) * 0.5
                y_hi = float(np.max(all_y)) * 2.5
            else:
                y_lo, y_hi = (1e-4, 1e2)

        self.ax.set_xlim(x_lo, x_hi)
        self.ax.set_ylim(y_lo, y_hi)

        # Standard publication ticks & formatting
        self.ax.tick_params(which="both", direction="in", top=True, right=True)
        self.ax.tick_params(which="major", length=5.5, width=0.9)
        self.ax.tick_params(which="minor", length=3.0, width=0.6)

        if self.units == "auto":
            self.ax.xaxis.set_major_locator(ticker.LogLocator(base=10.0, numticks=10))
            self.ax.xaxis.set_major_formatter(ticker.FuncFormatter(format_natural_length))
            self.ax.xaxis.set_minor_locator(ticker.LogLocator(base=10.0, subs=np.arange(2, 10) * 0.1, numticks=12))
            self.ax.xaxis.set_minor_formatter(ticker.NullFormatter())

        x_lbl, y_lbl = self._default_axis_labels()
        self.ax.set_xlabel(x_lbl)
        self.ax.set_ylabel(y_lbl)
        if grid:
            self.ax.grid(True, which="major", alpha=0.18, lw=0.6)
        if title is not None:
            self.set_title(title)

        # Draw inline tilted reference labels now that limits & transforms are set
        for il in self._inline_labels:
            xg, yg = il["x_grid"], il["y_grid"]
            in_box = (xg >= x_lo) & (xg <= x_hi) & (yg >= y_lo * 1.2) & (yg <= y_hi * 0.85)
            if np.any(in_box):
                pts_x = xg[in_box]
                frac = il.get("frac")
                if frac is not None:
                    idx = int(np.clip(round(float(frac) * (pts_x.size - 1)), 0, pts_x.size - 1))
                    x_anchor = float(pts_x[idx])
                    ha = "center"
                else:
                    x_anchor = float(pts_x[-1]) * 0.92
                    ha = "right"
                y_anchor = float(np.interp(x_anchor, xg, yg))
                add_tilted_line_label(self.ax, x_anchor, y_anchor, il["slope"], il["text"], il["color"], ha=ha)
        self._inline_labels.clear()

        if legend:
            handles, labels = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"fontsize": 8.5, "loc": "upper right", "framealpha": 0.92, **(legend_kwargs or {})}
                self.ax.legend(**lkw)

        self._finalized = True
        return self


class TimeSeriesPlot(AnalysisPlot):
    """
    Composable crater density vs. time evolution plot builder.

    Reproduces time-evolution plots such as Minton et al. (2019) [#minton_equilibrium_2019]_ Fig. 17.

    References
    ----------
    .. [#minton_equilibrium_2019] Minton, D.A., Fassett, C.I., Hirabayashi, M., Howl, B.A., Richardson, J.E., 2019. The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. Icarus 326, 63-87. `doi:10.1016/j.icarus.2019.02.021 <https://doi.org/10.1016/j.icarus.2019.02.021>`_
    """

    def __init__(
        self,
        x_axis: Literal["elapsed_time", "time", "elapsed_n1", "interval"] = "elapsed_time",
        y_axis: Literal["cumulative", "neq1", "count"] = "cumulative",
        *,
        time_units: Literal["Gy", "My"] = "Gy",
        density_units: Literal["km", "m"] = "km",
        d_ref_m: float | None = None,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (7.2, 4.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ):
        super().__init__(ax=ax, figsize=figsize, dpi=dpi, palette=palette)
        self.x_axis = x_axis
        self.y_axis = y_axis
        self.time_units = time_units
        self.density_units = density_units
        self.d_ref_m = d_ref_m
        self._series_idx = 0

    def add_series(
        self,
        x: ArrayLike,
        y: ArrayLike,
        *,
        label: str | None = None,
        **style_kwargs: Any,
    ) -> TimeSeriesPlot:
        x_arr = np.asarray(x, dtype=np.float64)
        y_arr = np.asarray(y, dtype=np.float64)
        color = style_kwargs.pop(
            "color",
            self.palette["observed_points"] if self._series_idx == 0 else SERIES_COLOR_CYCLE[self._series_idx % len(SERIES_COLOR_CYCLE)],
        )
        self._series_idx += 1
        kw = _merge_line_kwargs({"color": color, "linewidth": 1.4}, style_kwargs)
        self.ax.plot(x_arr, y_arr, label=label, **kw)
        self.layers.append({"kind": "series", "label": label})
        return self

    def add_equilibrium(
        self,
        y_value: float,
        *,
        label: str = "Equilibrium (Minton et al. 2019)",
        **style_kwargs: Any,
    ) -> TimeSeriesPlot:
        kw = _merge_line_kwargs({"color": self.palette["equilibrium"], "linestyle": "--", "linewidth": 1.35}, style_kwargs)
        self.ax.axhline(float(y_value), label=label, **kw)
        self.layers.append({"kind": "equilibrium", "y": float(y_value), "label": label})
        return self

    def add_current_marker(
        self,
        x_val: float,
        y_val: float | None = None,
        **style_kwargs: Any,
    ) -> TimeSeriesPlot:
        """Add a vertical line (and optional highlight dot) marking the current animation interval."""
        color = style_kwargs.pop("color", self.palette["completeness"])
        self.ax.axvline(float(x_val), color=color, ls=":", lw=1.2, zorder=4)
        if y_val is not None and np.isfinite(y_val):
            self.ax.plot(float(x_val), float(y_val), "o", color=color, ms=6.0, zorder=6)
        return self

    def _default_axis_labels(self) -> tuple[str, str]:
        x_map = {
            "elapsed_time": f"Elapsed time ({self.time_units})",
            "time": f"Time BP ({self.time_units})",
            "elapsed_n1": "Elapsed $N(1)$",
            "interval": "Interval",
        }
        x_lbl = x_map.get(self.x_axis, self.x_axis)
        d_txt = format_natural_length(self.d_ref_m) if self.d_ref_m is not None else "D_0"
        if self.y_axis == "neq1":
            y_lbl = f"Equilibrium coefficient $n_{{>r}}\\,r^2$ ($D \\geq$ {d_txt})"
        elif self.y_axis == "count":
            y_lbl = f"Cumulative crater count ($D \\geq$ {d_txt})"
        else:
            y_lbl = f"Cumulative density $N(>${d_txt}) ({self.density_units}$^{{-2}}$)"
        return x_lbl, y_lbl

    def finalize(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        legend: bool = True,
        legend_kwargs: dict[str, Any] | None = None,
        title: str | None = None,
        grid: bool = True,
    ) -> TimeSeriesPlot:
        if xlim is not None:
            self.ax.set_xlim(*xlim)
        if ylim is not None:
            self.ax.set_ylim(*ylim)
        self.ax.tick_params(which="both", direction="in", top=True, right=True)
        x_lbl, y_lbl = self._default_axis_labels()
        self.ax.set_xlabel(x_lbl)
        self.ax.set_ylabel(y_lbl)
        if grid:
            self.ax.grid(True, alpha=0.2, lw=0.6)
        if title is not None:
            self.set_title(title)
        if legend:
            handles, _ = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"fontsize": 8.5, "loc": "best", "framealpha": 0.92, **(legend_kwargs or {})}
                self.ax.legend(**lkw)
        self._finalized = True
        return self


def plot_isochrons(
    production: Production,
    *,
    ages_my: ArrayLike | None = None,
    time_start: float | None = None,
    time_end: float | None = None,
    n_isochrons: int | None = None,
    step: float | None = None,
    spacing: Literal["log", "linear"] = "log",
    y_axis: str = "cumulative",
    x_axis: XAxisType = "diameter",
    units: UnitsType = "auto",
    diameter_range: tuple[float, float] | None = None,
    label_ages: bool | Literal["inline", "legend"] = True,
    label_position: float = 0.25,
    show_extrapolation: bool = False,
    equilibrium: bool | str | float = False,
    saturation: bool = False,
    xlim: tuple[float, float] | None = None,
    ylim: tuple[float, float] | None = None,
    title: str | None = None,
    filename: str | Path | None = None,
    show: bool = False,
    save: bool = False,
    ax: Axes | None = None,
    close_when_done: bool | None = None,
    figsize: tuple[float, float] = (6.2, 5.4),
    dpi: int = 150,
    return_plot: bool = False,
    **style_kwargs: Any,
) -> Axes | SFDPlot:
    r"""
    Plot a family of expected-value isochrons for a ``Production`` model.

    Defaults to cumulative SFD axes (``y_axis="cumulative"``); pass ``y_axis="hartmann"`` for
    Hartmann-style :math:`\sqrt{2}`-binned differential axes (CATWG, 1979 [#crater_analysis_techniques_working_group_standard_1979]_), or ``"differential"`` / ``"relative"``.

    Parameters
    ----------
    production : Production
        Production function model whose expected values are evaluated.
    ages_my : array-like of float, optional
        Explicit isochron ages in My. If omitted, ages are generated from ``time_start``,
        ``time_end``, ``n_isochrons``, ``step``, and ``spacing``.
    time_start, time_end : float, optional
        Timespan endpoints in My (order-independent).
    n_isochrons : int, optional
        Number of isochrons across the timespan.
    step : float, optional
        Uniform age spacing in My between isochrons.
    spacing : {"log", "linear"}, default="log"
        Spacing mode when generating isochrons without ``step``.
    y_axis : {"cumulative", "hartmann", "differential", "relative"}, default="cumulative"
        SFD y-axis presentation.
    x_axis : {"diameter", "radius"}, default="diameter"
        X-axis size variable.
    units : {"auto", "m", "km"}, default="auto"
        Length/area unit system.
    diameter_range : tuple of (float, float), optional
        Diameter range in meters. Defaults to ``production.sfd_range`` if available, else ``(10.0, 1e5)``.
    label_ages : bool or {"inline", "legend"}, default=True
        Annotate each isochron with its age inline (default) or in the legend.
    label_position : float, default=0.25
        Fractional log-x position along each curve for inline age labels.
    show_extrapolation : bool, default=False
        Style segments outside ``production.sfd_range`` with an orange dash-dot line.
    equilibrium : bool, str, or float, default=False
        Overlay an equilibrium reference line.
    saturation : bool, default=False
        Overlay the Melosh (1989) [#melosh_craterbook_1989]_ geometric saturation line.
    xlim, ylim : tuple of (float, float), optional
        Explicit axis limits in plot units.
    title : str, optional
        Plot title.
    filename : str or Path, optional
        Output path when ``save=True``.
    show : bool, default=False
        Display the figure interactively.
    save : bool, default=False
        Save the figure to ``filename``.
    ax : matplotlib.axes.Axes, optional
        Existing axes to draw onto.
    close_when_done : bool, optional
        Close the figure after saving/showing.
    figsize : tuple of (float, float), default=(6.2, 5.4)
        Figure size in inches when creating a new figure.
    dpi : int, default=150
        Figure DPI.
    return_plot : bool, default=False
        If True, return the :py:class:`SFDPlot` object instead of ``Axes``.
    **style_kwargs : Any
        Additional Matplotlib line styling passed to :py:meth:`SFDPlot.add_isochrons`.

    Returns
    -------
    matplotlib.axes.Axes or SFDPlot

    References
    ----------
    .. [#crater_analysis_techniques_working_group_standard_1979] Crater Analysis Techniques Working Group, Arvidson, R.E., Boyce, J., Chapman, C., Cintala, M., Fulchignoni, M., Moore, H., Neukum, G., Schultz, P., Soderblom, L., Strom, R., Woronow, A., Young, R., 1979. Standard techniques for presentation and analysis of crater size-frequency data. Icarus 37, 467-474. `doi:10.1016/0019-1035(79)90009-5 <https://doi.org/10.1016/0019-1035(79)90009-5>`_
    .. [#melosh_craterbook_1989] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`__
    """
    if close_when_done is None:
        close_when_done = save and not show and not return_plot and ax is None

    p = SFDPlot(
        y_axis=y_axis,
        x_axis=x_axis,
        units=units,
        ax=ax,
        figsize=figsize,
        dpi=dpi,
        production=production,
    )
    p.add_isochrons(
        ages_my=ages_my,
        time_start=time_start,
        time_end=time_end,
        n_isochrons=n_isochrons,
        step=step,
        spacing=spacing,
        label_ages=label_ages,
        label_position=label_position,
        show_extrapolation=show_extrapolation,
        **style_kwargs,
    )
    if equilibrium:
        eq_model = "minton2019" if equilibrium is True else equilibrium
        p.add_equilibrium(model=eq_model)
    if saturation:
        p.add_saturation()

    if xlim is None:
        if diameter_range is not None:
            d_lo_m, d_hi_m = float(diameter_range[0]), float(diameter_range[1])
        else:
            sfd_r = getattr(production, "sfd_range", None)
            if sfd_r is not None and len(sfd_r) == 2 and np.all(np.isfinite(sfd_r)) and sfd_r[0] > 0:
                d_lo_m, d_hi_m = float(sfd_r[0]), float(sfd_r[1])
            else:
                d_lo_m, d_hi_m = 10.0, 1e5
        xlim = (d_lo_m * p._x_to_plot_factor, d_hi_m * p._x_to_plot_factor)

    p.finalize(xlim=xlim, ylim=ylim, legend=(label_ages == "legend" or bool(equilibrium) or bool(saturation)), title=title)
    if save and filename is not None:
        p.save(filename, dpi=dpi)
    if show:
        p.show()
    if close_when_done:
        p.close()
    return p if return_plot else p.ax


class CorePlot(AnalysisPlot):
    """
    Composable virtual drill-core / vertical stratigraphy column plot builder for ``Subsurface``.

    Draws a depth-downward stacked compositional column from the dictionary returned by
    :py:meth:`~cratermaker.components.subsurface.CompositionModel.sample_core`.
    """

    def __init__(
        self,
        *,
        depth_units: Literal["auto", "cm", "m", "km"] = "auto",
        percent: bool = True,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (4.6, 5.6),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ):
        super().__init__(ax=ax, figsize=figsize, dpi=dpi, palette=palette)
        self.depth_units = depth_units
        self.percent = percent
        self._resolved_depth_units: str = "m"
        self._depth_scale: float = 1.0
        self._max_depth_plot: float = 0.0

    def plot_core(
        self,
        core: dict[str, Any],
        *,
        materials: list[str] | None = None,
        colors: dict[str, str] | None = None,
        show_fragmented: bool = True,
        fragmented_color: str = "#111111",
    ) -> CorePlot:
        """
        Render a sampled virtual drill core onto the axes.

        Parameters
        ----------
        core : dict
            Dictionary returned by ``CompositionModel.sample_core()`` containing ``"depths"``
            (layer midpoints in m), ``"thicknesses"`` (m), ``"fractions"`` (dict of material -> array),
            and ``"fragmented"`` (array in ``[0, 1]``).
        materials : list of str, optional
            Subset and ordering of materials to draw. Defaults to all materials in ``core["fractions"]``.
        colors : dict of str -> str, optional
            Explicit material color mapping. Missing materials receive colors from ``SERIES_COLOR_CYCLE``.
        show_fragmented : bool, default=True
            Overlay the fragmented (regolith) fraction profile as a dashed line across the column.
        fragmented_color : str, default="#111111"
            Color for the fragmented-fraction profile overlay.
        """
        depths_m = np.asarray(core["depths"], dtype=np.float64)
        thicknesses_m = np.asarray(core["thicknesses"], dtype=np.float64)
        fractions: dict[str, NDArray[np.float64]] = core["fractions"]
        fragmented = np.asarray(core.get("fragmented", np.zeros_like(depths_m)), dtype=np.float64)

        if depths_m.size == 0:
            return self

        cum_bot = np.cumsum(thicknesses_m)
        if np.allclose(depths_m, cum_bot, rtol=1e-6, atol=1e-9):
            bot_m = depths_m
            top_m = bot_m - thicknesses_m
            mid_m = 0.5 * (top_m + bot_m)
        else:
            mid_m = depths_m
            top_m = mid_m - 0.5 * thicknesses_m
            bot_m = mid_m + 0.5 * thicknesses_m
        max_d_m = float(np.max(bot_m))

        if self.depth_units == "auto":
            if max_d_m >= 1000.0:
                self._resolved_depth_units, self._depth_scale = "km", 1e-3
            elif max_d_m < 1.0:
                self._resolved_depth_units, self._depth_scale = "cm", 1e2
            else:
                self._resolved_depth_units, self._depth_scale = "m", 1.0
        elif self.depth_units == "km":
            self._resolved_depth_units, self._depth_scale = "km", 1e-3
        elif self.depth_units == "cm":
            self._resolved_depth_units, self._depth_scale = "cm", 1e2
        else:
            self._resolved_depth_units, self._depth_scale = "m", 1.0

        top_u = top_m * self._depth_scale
        thick_u = thicknesses_m * self._depth_scale
        self._max_depth_plot = max_d_m * self._depth_scale

        mat_names = list(materials) if materials is not None else list(fractions.keys())
        color_map = dict(colors or {})
        x_scale = 100.0 if self.percent else 1.0
        left = np.zeros(depths_m.size, dtype=np.float64)

        for idx, mat in enumerate(mat_names):
            if mat not in fractions:
                continue
            vals = np.asarray(fractions[mat], dtype=np.float64) * x_scale
            color = color_map.get(mat, SERIES_COLOR_CYCLE[idx % len(SERIES_COLOR_CYCLE)])
            self.ax.barh(
                top_u,
                vals,
                height=thick_u,
                left=left,
                align="edge",
                color=color,
                edgecolor="none",
                label=mat,
                zorder=2,
            )
            left = left + vals
            self.layers.append({"kind": "core_material", "material": mat})

        if show_fragmented and fragmented.size == depths_m.size:
            # Step-like profile at layer centers
            self.ax.plot(
                fragmented * x_scale,
                mid_m * self._depth_scale,
                color=fragmented_color,
                ls="--",
                lw=1.3,
                label="Fragmented",
                zorder=4,
            )
            self.layers.append({"kind": "core_fragmented"})
        return self

    def finalize(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        legend: bool = True,
        legend_kwargs: dict[str, Any] | None = None,
        title: str | None = None,
    ) -> CorePlot:
        x_hi = 100.0 if self.percent else 1.0
        self.ax.set_xlim(*(xlim if xlim is not None else (0.0, x_hi)))
        if ylim is not None:
            self.ax.set_ylim(*ylim)
        else:
            self.ax.set_ylim(self._max_depth_plot if self._max_depth_plot > 0 else 1.0, 0.0)
        self.ax.set_xlabel("Volume Fraction (%)" if self.percent else "Volume Fraction")
        self.ax.set_ylabel(f"Depth ({self._resolved_depth_units})")
        self.ax.tick_params(direction="in", top=True, right=True)
        if title is not None:
            self.set_title(title)
        if legend:
            handles, _ = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"fontsize": 8.5, "loc": "best", "framealpha": 0.92, **(legend_kwargs or {})}
                self.ax.legend(**lkw)
        self._finalized = True
        return self


class AgeDistributionPlot(AnalysisPlot):
    """
    Composable age-distribution PDF plot builder for age-tracked ``Subsurface`` materials.
    """

    def __init__(
        self,
        *,
        age_units: Literal["Ma", "Ga"] = "Ma",
        prob_scale: float = 1e3,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.2, 4.6),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ):
        super().__init__(ax=ax, figsize=figsize, dpi=dpi, palette=palette)
        self.age_units = age_units
        self.prob_scale = float(prob_scale)
        self._series_idx = 0
        self._max_age_plot: float = 0.0

    @property
    def _age_factor(self) -> float:
        return 1e-3 if self.age_units == "Ga" else 1.0

    def add_distribution(
        self,
        result: dict[str, NDArray[np.float64]],
        *,
        label: str | None = None,
        show_histogram: bool = False,
        **style_kwargs: Any,
    ) -> AgeDistributionPlot:
        """
        Add a Gaussian-smoothed age distribution curve from ``CompositionModel.age_distribution()``.
        """
        ages = np.asarray(result["ages"], dtype=np.float64) * self._age_factor
        rel_prob = np.asarray(result["relative_probability"], dtype=np.float64) * self.prob_scale
        color = style_kwargs.pop("color", SERIES_COLOR_CYCLE[self._series_idx % len(SERIES_COLOR_CYCLE)])
        self._series_idx += 1
        kw = _merge_line_kwargs({"color": color, "linewidth": 1.6, "zorder": 3}, style_kwargs)
        self.ax.plot(ages, rel_prob, label=label, **kw)
        if ages.size > 0:
            self._max_age_plot = max(self._max_age_plot, float(np.nanmax(ages)))

        if show_histogram and "bin_centers" in result and "abundances" in result:
            centers = np.asarray(result["bin_centers"], dtype=np.float64) * self._age_factor
            abund = np.asarray(result["abundances"], dtype=np.float64)
            total = float(np.sum(abund))
            if centers.size > 1 and total > 0.0:
                width = float(np.median(np.diff(centers)))
                hist_y = (abund / (total * (width / self._age_factor))) * self.prob_scale
                self.ax.bar(centers, hist_y, width=width * 0.9, color=color, alpha=0.2, edgecolor="none", zorder=2)

        self.layers.append({"kind": "age_distribution", "label": label})
        return self

    def add_reference_age(
        self,
        age_my: float,
        *,
        label: str | None = None,
        **style_kwargs: Any,
    ) -> AgeDistributionPlot:
        """Add a vertical reference line at ``age_my`` (in Ma)."""
        kw = _merge_line_kwargs({"color": "0.5", "linestyle": ":", "linewidth": 0.9, "zorder": 1}, style_kwargs)
        self.ax.axvline(float(age_my) * self._age_factor, label=label, **kw)
        return self

    def add_uniform_reference(
        self,
        time_start: float,
        time_end: float = 0.0,
        *,
        label: str | None = "Uniform flux",
        **style_kwargs: Any,
    ) -> AgeDistributionPlot:
        """Add a horizontal line at the uniform probability density ``1 / (time_start - time_end)``."""
        span = abs(float(time_start) - float(time_end))
        if span > 0.0:
            y_val = (1.0 / span) * self.prob_scale
            kw = _merge_line_kwargs({"color": "0.45", "linestyle": "--", "linewidth": 1.0, "zorder": 1}, style_kwargs)
            self.ax.axhline(y_val, label=label, **kw)
        return self

    def finalize(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        legend: bool = True,
        legend_kwargs: dict[str, Any] | None = None,
        title: str | None = None,
    ) -> AgeDistributionPlot:
        if xlim is not None:
            self.ax.set_xlim(*xlim)
        elif self._max_age_plot > 0.0:
            self.ax.set_xlim(0.0, self._max_age_plot)
        if ylim is not None:
            self.ax.set_ylim(*ylim)
        else:
            self.ax.set_ylim(bottom=0.0)
        self.ax.set_xlabel(f"Age ({self.age_units})")
        if np.isclose(self.prob_scale, 1e3):
            y_lbl = "Relative Probability ($\\times 10^{-3}$ Ma$^{-1}$)"
        elif np.isclose(self.prob_scale, 1.0):
            y_lbl = "Relative Probability (Ma$^{-1}$)"
        else:
            y_lbl = f"Relative Probability ($\\times${self.prob_scale:g} Ma$^{{-1}}$)"
        self.ax.set_ylabel(y_lbl)
        self.ax.tick_params(direction="in", top=True, right=True)
        if title is not None:
            self.set_title(title)
        if legend:
            handles, _ = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"frameon": False, "loc": "upper right", "fontsize": 9.0, **(legend_kwargs or {})}
                self.ax.legend(**lkw)
        self._finalized = True
        return self


class TransectPlot(AnalysisPlot):
    """
    Composable 1D compositional transect plot builder (e.g. mare/highland mixing profiles).
    """

    def __init__(
        self,
        *,
        x_units: Literal["km", "m"] = "km",
        percent: bool = True,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.0, 4.6),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ):
        super().__init__(ax=ax, figsize=figsize, dpi=dpi, palette=palette)
        self.x_units = x_units
        self.percent = percent
        self._series_idx = 0
        self._x_min: float | None = None
        self._x_max: float | None = None

    @property
    def _x_factor(self) -> float:
        return 1e-3 if self.x_units == "km" else 1.0

    def add_transect(
        self,
        positions_m: ArrayLike,
        values: ArrayLike,
        *,
        bin_width_m: float | None = None,
        n_bins: int = 40,
        min_count: int = 10,
        label: str | None = "Mean ± 1σ",
        show_errorbars: bool = True,
        show_band: bool = False,
        **style_kwargs: Any,
    ) -> TransectPlot:
        """
        Bin ``values`` along ``positions_m`` and plot the mean ± 1σ compositional profile.
        """
        pos = np.asarray(positions_m, dtype=np.float64) * self._x_factor
        vals = np.asarray(values, dtype=np.float64) * (100.0 if self.percent else 1.0)
        finite = np.isfinite(pos) & np.isfinite(vals)
        pos, vals = pos[finite], vals[finite]
        if pos.size == 0:
            return self

        x_lo, x_hi = float(np.min(pos)), float(np.max(pos))
        if bin_width_m is not None:
            bw = float(bin_width_m) * self._x_factor
            edges = np.arange(x_lo, x_hi + 0.5 * bw, bw)
        else:
            edges = np.linspace(x_lo, x_hi, max(int(n_bins), 2) + 1)

        centers = 0.5 * (edges[:-1] + edges[1:])
        mean_y = np.full(centers.size, np.nan)
        std_y = np.full(centers.size, np.nan)
        for i in range(centers.size):
            m = (pos >= edges[i]) & (pos < edges[i + 1])
            if np.count_nonzero(m) >= min_count:
                v = vals[m]
                mean_y[i] = float(np.mean(v))
                std_y[i] = float(np.std(v))

        valid = np.isfinite(mean_y)
        if not np.any(valid):
            return self

        color = style_kwargs.pop("color", "0.25" if self._series_idx == 0 else SERIES_COLOR_CYCLE[self._series_idx % len(SERIES_COLOR_CYCLE)])
        self._series_idx += 1

        if show_errorbars:
            self.ax.errorbar(
                centers[valid],
                mean_y[valid],
                yerr=std_y[valid],
                fmt="s",
                color=color,
                ecolor="0.55",
                markersize=2.8,
                elinewidth=0.9,
                capsize=0,
                zorder=3,
                label=label,
            )
            kw = _merge_line_kwargs({"color": color, "linewidth": 1.2, "zorder": 4}, style_kwargs)
            self.ax.plot(centers[valid], mean_y[valid], **kw)
        else:
            kw = _merge_line_kwargs({"color": color, "linewidth": 1.5, "zorder": 4}, style_kwargs)
            self.ax.plot(centers[valid], mean_y[valid], label=label, **kw)
            if show_band:
                self.ax.fill_between(
                    centers[valid],
                    mean_y[valid] - std_y[valid],
                    mean_y[valid] + std_y[valid],
                    color=color,
                    alpha=0.2,
                    edgecolor="none",
                    zorder=2,
                )

        self._x_min = x_lo if self._x_min is None else min(self._x_min, x_lo)
        self._x_max = x_hi if self._x_max is None else max(self._x_max, x_hi)
        self.layers.append({"kind": "transect", "label": label})
        return self

    def add_reference(
        self,
        x_values: ArrayLike,
        y_values: ArrayLike,
        *,
        label: str | None = None,
        **style_kwargs: Any,
    ) -> TransectPlot:
        """Overlay an observational or analytical reference profile (in plot units)."""
        xv = np.asarray(x_values, dtype=np.float64)
        yv = np.asarray(y_values, dtype=np.float64)
        kw = _merge_line_kwargs({"color": "#d95f02", "linewidth": 1.6, "zorder": 5}, style_kwargs)
        self.ax.plot(xv, yv, label=label, **kw)
        self.layers.append({"kind": "reference", "label": label})
        return self

    def add_contact_line(
        self,
        x_val: float = 0.0,
        *,
        left_label: str | None = None,
        right_label: str | None = None,
        **style_kwargs: Any,
    ) -> TransectPlot:
        """Add a vertical contact marker and optional left/right terrain annotations."""
        kw = _merge_line_kwargs({"color": "0.5", "linestyle": ":", "linewidth": 0.9, "zorder": 1}, style_kwargs)
        self.ax.axvline(float(x_val), **kw)
        if left_label:
            self.ax.text(0.04, 0.05, left_label, transform=self.ax.transAxes, fontsize=9, color="0.3")
        if right_label:
            self.ax.text(0.96, 0.05, right_label, transform=self.ax.transAxes, ha="right", fontsize=9, color="0.3")
        return self

    def finalize(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        xlabel: str | None = None,
        ylabel: str | None = None,
        legend: bool = True,
        legend_kwargs: dict[str, Any] | None = None,
        title: str | None = None,
    ) -> TransectPlot:
        if xlim is not None:
            self.ax.set_xlim(*xlim)
        elif self._x_min is not None and self._x_max is not None:
            self.ax.set_xlim(self._x_min, self._x_max)
        if ylim is not None:
            self.ax.set_ylim(*ylim)
        elif self.percent:
            self.ax.set_ylim(0.0, 100.0)
        else:
            self.ax.set_ylim(0.0, 1.0)
        self.ax.set_xlabel(xlabel if xlabel is not None else f"Distance ({self.x_units})")
        self.ax.set_ylabel(ylabel if ylabel is not None else ("Material Fraction (%)" if self.percent else "Material Fraction"))
        self.ax.tick_params(direction="in", top=True, right=True)
        if title is not None:
            self.set_title(title)
        if legend:
            handles, _ = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"frameon": False, "loc": "upper right", "fontsize": 9.0, **(legend_kwargs or {})}
                self.ax.legend(**lkw)
        self._finalized = True
        return self


class CrossSectionPlot(AnalysisPlot):
    """
    Composable 2D topographic, regolith, and stratigraphic cross-section plot builder.

    Supports single-state and multi-crater regolith/bedrock cross-sections (such as overlapping
    simple-crater breccia lens profiles) as well as 2D compositional stratigraphy sampled along
    a surface slice.
    """

    def __init__(
        self,
        *,
        x_units: Literal["m", "km"] = "m",
        z_units: Literal["m", "km"] = "m",
        ax: Axes | None = None,
        figsize: tuple[float, float] = (9.5, 4.2),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ):
        super().__init__(ax=ax, figsize=figsize, dpi=dpi, palette=palette)
        self.x_units = x_units
        self.z_units = z_units
        self._x_min: float | None = None
        self._x_max: float | None = None
        self._z_min: float | None = None
        self._z_max: float | None = None
        self._layer_idx = 0

    @property
    def _x_factor(self) -> float:
        return 1e-3 if self.x_units == "km" else 1.0

    @property
    def _z_factor(self) -> float:
        return 1e-3 if self.z_units == "km" else 1.0

    def _record_bounds(self, x_plot: NDArray[np.float64], *z_arrays: NDArray[np.float64]) -> None:
        if x_plot.size:
            xlo, xhi = float(np.nanmin(x_plot)), float(np.nanmax(x_plot))
            self._x_min = xlo if self._x_min is None else min(self._x_min, xlo)
            self._x_max = xhi if self._x_max is None else max(self._x_max, xhi)
        for arr in z_arrays:
            if arr.size and np.any(np.isfinite(arr)):
                zlo, zhi = float(np.nanmin(arr)), float(np.nanmax(arr))
                self._z_min = zlo if self._z_min is None else min(self._z_min, zlo)
                self._z_max = zhi if self._z_max is None else max(self._z_max, zhi)

    def add_bedrock(
        self,
        x_m: ArrayLike,
        bedrock_m: ArrayLike,
        *,
        z_min_m: float | None = None,
        label: str | None = "Intact bedrock",
        color: str = "#b8b8b8",
        alpha: float = 1.0,
        **style_kwargs: Any,
    ) -> CrossSectionPlot:
        """Fill intact bedrock from ``z_min_m`` up to the ``bedrock_m`` interface."""
        xp = np.asarray(x_m, dtype=np.float64) * self._x_factor
        bp = np.asarray(bedrock_m, dtype=np.float64) * self._z_factor
        if z_min_m is None:
            pad = max(6.0, 0.15 * float(np.nanmax(bp) - np.nanmin(bp))) if bp.size else 6.0
            z_lo = float(np.nanmin(bp)) - pad * self._z_factor
        else:
            z_lo = float(z_min_m) * self._z_factor
        self.ax.fill_between(xp, z_lo, bp, color=color, alpha=alpha, label=label, **style_kwargs)
        self._record_bounds(xp, np.array([z_lo]), bp)
        self.layers.append({"kind": "bedrock", "label": label})
        return self

    def add_layer(
        self,
        x_m: ArrayLike,
        bottom_m: ArrayLike,
        top_m: ArrayLike,
        *,
        label: str | None = None,
        color: str | None = None,
        alpha: float = 0.85,
        interpolate: bool = True,
        **style_kwargs: Any,
    ) -> CrossSectionPlot:
        """Fill a cross-section layer between ``bottom_m`` and ``top_m`` wherever ``top_m > bottom_m``."""
        xp = np.asarray(x_m, dtype=np.float64) * self._x_factor
        bot = np.asarray(bottom_m, dtype=np.float64) * self._z_factor
        top = np.asarray(top_m, dtype=np.float64) * self._z_factor
        if color is None:
            color = SERIES_COLOR_CYCLE[self._layer_idx % len(SERIES_COLOR_CYCLE)]
        self._layer_idx += 1
        self.ax.fill_between(
            xp,
            bot,
            top,
            where=top > bot,
            interpolate=interpolate,
            color=color,
            alpha=alpha,
            label=label,
            **style_kwargs,
        )
        self._record_bounds(xp, bot, top)
        self.layers.append({"kind": "layer", "label": label})
        return self

    def add_surface(
        self,
        x_m: ArrayLike,
        elevation_m: ArrayLike,
        *,
        label: str | None = "Surface",
        **style_kwargs: Any,
    ) -> CrossSectionPlot:
        """Plot a topographic surface elevation curve along the cross-section."""
        xp = np.asarray(x_m, dtype=np.float64) * self._x_factor
        zp = np.asarray(elevation_m, dtype=np.float64) * self._z_factor
        kw = _merge_line_kwargs({"color": "k", "linewidth": 1.8}, style_kwargs)
        self.ax.plot(xp, zp, label=label, **kw)
        self._record_bounds(xp, zp)
        self.layers.append({"kind": "surface", "label": label})
        return self

    def add_interface(
        self,
        x_m: ArrayLike,
        elevation_m: ArrayLike,
        *,
        label: str | None = "Bedrock interface",
        **style_kwargs: Any,
    ) -> CrossSectionPlot:
        """Plot a subsurface interface curve (e.g., bedrock boundary) along the cross-section."""
        xp = np.asarray(x_m, dtype=np.float64) * self._x_factor
        zp = np.asarray(elevation_m, dtype=np.float64) * self._z_factor
        kw = _merge_line_kwargs({"color": "#444444", "linewidth": 1.2, "linestyle": ":"}, style_kwargs)
        self.ax.plot(xp, zp, label=label, **kw)
        self._record_bounds(xp, zp)
        self.layers.append({"kind": "interface", "label": label})
        return self

    def add_regolith_evolution(
        self,
        snapshots: list[dict[str, NDArray]] | list[tuple[ArrayLike, ArrayLike]],
        *,
        x_m: ArrayLike | None = None,
        labels: list[str] | None = None,
        surface_labels: list[str] | None = None,
        colors: list[str] | None = None,
        surface_colors: list[str] | None = None,
        alpha: float = 0.85,
        show_bedrock: bool = True,
        bedrock_label: str = "Intact bedrock",
        bedrock_color: str = "#b8b8b8",
        show_surfaces: bool = True,
        show_bedrock_interface: bool = True,
        bedrock_interface_label: str | None = None,
        z_min_m: float | None = None,
    ) -> CrossSectionPlot:
        """
        Shade intact bedrock and stage-by-stage regolith (ejecta + breccia lens) from one or more slice snapshots.

        Parameters
        ----------
        snapshots : list of dict or list of (elevation, regolith_thickness)
            Ordered sequence of slice dictionaries (as returned by ``LocalSurface.extract_slice()``)
            or ``(elevation_m, regolith_thickness_m)`` pairs captured after successive impacts.
        x_m : ArrayLike, optional
            Horizontal coordinates in meters along the slice. Inferred from ``snapshots[0]["distance"]``
            when ``snapshots`` contains slice dictionaries.
        labels : list of str, optional
            Legend labels for each stage's regolith layer.
        surface_labels : list of str, optional
            Legend labels for each stage's surface elevation curve.
        colors : list of str, optional
            Fill colors for each stage's regolith layer.
        surface_colors : list of str, optional
            Line colors for intermediate dashed surface curves (the final surface is drawn in black).
        alpha : float, default=0.85
            Fill opacity for regolith layers.
        show_bedrock : bool, default=True
            Fill intact bedrock beneath the final bedrock interface.
        bedrock_label : str, default="Intact bedrock"
            Legend label for intact bedrock.
        bedrock_color : str, default="#b8b8b8"
            Fill color for intact bedrock.
        show_surfaces : bool, default=True
            Draw intermediate (dashed) and final (solid) topographic surface profiles.
        show_bedrock_interface : bool, default=True
            Draw the final bedrock interface as a dotted line.
        bedrock_interface_label : str, optional
            Legend label for the bedrock interface line.
        z_min_m : float, optional
            Lower elevation bound (in meters) for bedrock fill. Defaults to 6 m below the deepest bedrock.
        """
        if not snapshots:
            return self

        elevs: list[NDArray[np.float64]] = []
        thicks: list[NDArray[np.float64]] = []
        for snap in snapshots:
            if isinstance(snap, dict):
                if x_m is None:
                    x_m = snap["distance"]
                elevs.append(np.asarray(snap["face_elevation"], dtype=np.float64))
                thicks.append(np.asarray(snap["regolith_thickness"], dtype=np.float64))
            else:
                z_arr, t_arr = snap
                elevs.append(np.asarray(z_arr, dtype=np.float64))
                thicks.append(np.asarray(t_arr, dtype=np.float64))
        if x_m is None:
            raise ValueError("x_m must be provided when snapshots are not slice dictionaries")

        x_arr = np.asarray(x_m, dtype=np.float64)
        bedrocks = [z - t for z, t in zip(elevs, thicks, strict=True)]
        n = len(elevs)

        if z_min_m is None:
            z_min_m = float(min(np.nanmin(b) for b in bedrocks)) - 6.0

        default_layer_colors = ["#f28e2b", "#1f4e79", "#2ca02c", "#9467bd", "#d62728"]
        default_surf_colors = ["#d95f02", "#1f4e79", "#1b9e77", "#7570b3"]

        if show_bedrock:
            self.add_bedrock(x_arr, bedrocks[-1], z_min_m=z_min_m, label=bedrock_label, color=bedrock_color)

        # Future minimum elevation at or after each step k (accounts for subsequent excavation)
        z_min_future: list[NDArray[np.float64]] = [elevs[-1]] * n
        for k in range(n - 2, -1, -1):
            z_min_future[k] = np.minimum(elevs[k], z_min_future[k + 1])

        for k in range(n):
            col = colors[k] if colors is not None and k < len(colors) else default_layer_colors[k % len(default_layer_colors)]
            lbl = labels[k] if labels is not None and k < len(labels) else (
                "Regolith (ejecta + breccia lens)" if n == 1 else f"Stage {k + 1} regolith"
            )
            if k == 0:
                bot = np.maximum(bedrocks[-1], bedrocks[0])
                top = z_min_future[0]
                self.add_layer(x_arr, bot, top, label=lbl, color=col, alpha=alpha)
            else:
                prev_surv = z_min_future[k - 1]
                upper_bot = np.maximum(prev_surv, bedrocks[k])
                upper_top = z_min_future[k]
                self.add_layer(x_arr, upper_bot, upper_top, label=lbl, color=col, alpha=alpha)

                lower_top = np.minimum(bedrocks[k - 1], z_min_future[k])
                self.add_layer(x_arr, bedrocks[k], lower_top, label=None, color=col, alpha=alpha)

        if show_surfaces:
            for k in range(n):
                if k < n - 1:
                    slbl = surface_labels[k] if surface_labels is not None and k < len(surface_labels) else f"Surface after stage {k + 1}"
                    scol = (
                        surface_colors[k]
                        if surface_colors is not None and k < len(surface_colors)
                        else default_surf_colors[k % len(default_surf_colors)]
                    )
                    self.add_surface(x_arr, elevs[k], label=slbl, color=scol, linestyle="--", linewidth=1.2, alpha=0.85)
                else:
                    slbl = (
                        surface_labels[k]
                        if surface_labels is not None and k < len(surface_labels)
                        else ("Surface" if n == 1 else "Final surface")
                    )
                    self.add_surface(x_arr, elevs[k], label=slbl, color="k", linewidth=1.8)

        if show_bedrock_interface:
            ilbl = bedrock_interface_label if bedrock_interface_label is not None else (
                "Bedrock interface" if n == 1 else "Final bedrock interface"
            )
            self.add_interface(x_arr, bedrocks[-1], label=ilbl)

        return self

    def add_stratigraphy(
        self,
        x_m: ArrayLike,
        elevations_m: ArrayLike,
        cores: list[dict[str, Any]],
        *,
        materials: list[str] | None = None,
        colors: dict[str, str] | None = None,
        max_depth_m: float | None = None,
        alpha: float = 0.9,
        show_surface: bool = True,
    ) -> CrossSectionPlot:
        """
        Render a 2D compositional stratigraphic cross-section from virtual drill cores sampled along a slice.

        Each column ``i`` is drawn from ``elevations_m[i]`` downward using vertical bands colored by
        the dominant material in each stratigraphic layer of ``cores[i]``.
        """
        xp = np.asarray(x_m, dtype=np.float64) * self._x_factor
        zp = np.asarray(elevations_m, dtype=np.float64) * self._z_factor
        if xp.size == 0 or not cores:
            return self

        mat_names = list(materials) if materials is not None else list(cores[0].get("materials", []))
        cmap: dict[str, str] = {}
        for idx, name in enumerate(mat_names):
            cmap[name] = (colors or {}).get(name, SERIES_COLOR_CYCLE[idx % len(SERIES_COLOR_CYCLE)])

        if xp.size == 1:
            dx = np.array([1.0])
        else:
            edges = np.empty(xp.size + 1, dtype=np.float64)
            edges[1:-1] = 0.5 * (xp[:-1] + xp[1:])
            edges[0] = xp[0] - 0.5 * (xp[1] - xp[0])
            edges[-1] = xp[-1] + 0.5 * (xp[-1] - xp[-2])
            dx = np.diff(edges)

        used_materials: set[str] = set()
        z_bottom_min = float(np.nanmin(zp))

        for i, core in enumerate(cores):
            thicks = np.asarray(core["thicknesses"], dtype=np.float64)
            if thicks.size == 0:
                continue
            depths = np.asarray(core["depths"], dtype=np.float64)
            tops = np.concatenate(([0.0], depths[:-1]))
            fracs = core["fractions"]
            frac_mat = (
                np.column_stack([np.asarray(fracs[m], dtype=np.float64) for m in mat_names])
                if mat_names
                else np.empty((thicks.size, 0))
            )
            x_left = float(xp[i] - 0.5 * dx[i])
            width = float(dx[i])
            z_surf = float(zp[i])

            for j in range(thicks.size):
                if max_depth_m is not None and tops[j] >= max_depth_m:
                    break
                d_bot = min(float(depths[j]), float(max_depth_m)) if max_depth_m is not None else float(depths[j])
                h = (d_bot - float(tops[j])) * self._z_factor
                if h <= 0.0:
                    continue
                z_bot = z_surf - d_bot * self._z_factor
                z_bottom_min = min(z_bottom_min, z_bot)
                dom_idx = int(np.argmax(frac_mat[j])) if frac_mat.shape[1] > 0 else 0
                mat = mat_names[dom_idx]
                used_materials.add(mat)
                self.ax.bar(
                    x_left,
                    h,
                    width=width,
                    bottom=z_bot,
                    align="edge",
                    color=cmap[mat],
                    alpha=alpha,
                    edgecolor="none",
                )

        existing_labels = set(self.ax.get_legend_handles_labels()[1])
        for mat in mat_names:
            if mat in used_materials and mat not in existing_labels:
                self.ax.fill_between([], [], [], color=cmap[mat], alpha=alpha, label=mat)

        if show_surface:
            self.add_surface(x_m, elevations_m, label="Surface", color="k", linewidth=1.6)

        self._record_bounds(xp, np.array([z_bottom_min]), zp)
        self.layers.append({"kind": "stratigraphy", "materials": mat_names})
        return self

    def finalize(
        self,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        xlabel: str | None = None,
        ylabel: str | None = None,
        grid: bool = True,
        legend: bool = True,
        legend_kwargs: dict[str, Any] | None = None,
        title: str | None = None,
    ) -> CrossSectionPlot:
        """Apply axis limits, labels, grid, legend, and title."""
        if xlim is not None:
            self.ax.set_xlim(*xlim)
        elif self._x_min is not None and self._x_max is not None:
            self.ax.set_xlim(self._x_min, self._x_max)
        if ylim is not None:
            self.ax.set_ylim(*ylim)
        elif self._z_min is not None and self._z_max is not None:
            z_pad = max(5.0 * self._z_factor, 0.12 * (self._z_max - self._z_min))
            self.ax.set_ylim(self._z_min, self._z_max + z_pad)
        if xlabel is None:
            self.ax.set_xlabel(f"Horizontal distance along slice ({self.x_units})")
        elif xlabel != "":
            self.ax.set_xlabel(xlabel)
        self.ax.set_ylabel(ylabel if ylabel is not None else f"Elevation ({self.z_units})")
        if grid:
            self.ax.grid(True, alpha=0.25)
        if title is not None:
            self.set_title(title)
        if legend:
            handles, _ = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"loc": "lower right", "fontsize": 8.5, "framealpha": 0.92, **(legend_kwargs or {})}
                self.ax.legend(**lkw)
        self._finalized = True
        return self
