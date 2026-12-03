"""
Composable Matplotlib data-analysis plotting classes and styling helpers for Cratermaker.

Provides:
- ``AnalysisPlot``: Base class managing Figure/Axes lifecycle, standard styling, save/show/close.
- ``SFDPlot``: Axis-validated, composable Size-Frequency Distribution plot builder supporting
  Bell & Robbins (2026) step + exact Gamma error bands and SASH, Minton et al. (2019) unbinned
  points and inline tilted reference labels, Robbins et al. (2018) KDE, and CATWG (1979) /
  Craterstats binned presentations.
- ``TimeSeriesPlot``: Composable crater density vs. time evolution plot builder.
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


def add_tilted_line_label(
    ax: Axes,
    x_val: float,
    y_val: float,
    slope_loglog: float,
    text: str,
    color: str,
    fontsize: float = 9.0,
    offset_pts: tuple[float, float] = (0.0, 5.0),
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
        bbox={"boxstyle": "square,pad=0.1", "fc": "white", "ec": "none", "alpha": 0.78},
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

    Default style follows Bell & Robbins (2026): cumulative step function with exact Gamma 1-sigma
    log-error band and Craterstats-style natural length ticks (``100 m``, ``1 km``).

    Examples
    --------
    >>> p = SFDPlot(y_axis="relative", x_axis="diameter", units="auto")
    >>> p.add_observed(diameters, area, method="sash")
    >>> p.add_observed(diameters, area, method="binned", binning="root-2")
    >>> p.add_equilibrium("minton2019")
    >>> p.finalize()
    >>> p.ax.set_title("My custom R-plot")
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
        elapsed_n1: float | None = None,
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
        self._elapsed_n1 = elapsed_n1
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
        n1 = elapsed_n1 if elapsed_n1 is not None else (self._elapsed_n1 if time_start is None else None)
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
        """Queue the Melosh (1989) geometric saturation reference line."""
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
        ages_my: ArrayLike,
        *,
        production: Production | None = None,
        **style_kwargs: Any,
    ) -> SFDPlot:
        """Queue a family of production function isochrons at the specified ages (in My)."""
        prod = production if production is not None else self._production
        if prod is None:
            raise ValueError("production must be provided when SFDPlot is not bound to a Production model.")
        self._pending_refs.append(
            {
                "kind": "isochrons",
                "production": prod,
                "ages_my": [float(a) for a in np.atleast_1d(ages_my)],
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
                kw = {"color": self.palette["isochron"], "ls": "-", "lw": 0.7, "alpha": 0.55, "zorder": 1, **style}
                for age in ref["ages_my"]:
                    y_p = (
                        evaluate_production_sfd(
                            ref["production"], d_grid_m, presentation=self.y_axis, time_start=age, time_end=0.0
                        )
                        * yfac
                    )
                    self.ax.plot(x_grid_p, y_p, **kw)
                self.layers.append({"kind": "isochrons", "ages_my": ref["ages_my"]})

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

        # Determine x-limits (auto-padded around data if not supplied)
        if xlim is not None:
            x_lo, x_hi = float(xlim[0]), float(xlim[1])
        elif self._data_x_min is not None and self._data_x_max is not None:
            x_lo = self._data_x_min * 0.75
            x_hi = self._data_x_max * 1.6
        else:
            x_lo, x_hi = (10.0, 1e4) if self.units != "km" else (1e-2, 10.0)

        self._render_pending_refs(x_lo, x_hi)

        # Determine y-limits
        if ylim is not None:
            y_lo, y_hi = float(ylim[0]), float(ylim[1])
        elif self._data_y_min is not None and self._data_y_max is not None:
            if self.y_axis == "relative":
                y_lo = self._data_y_min * 0.45
                y_hi = max(self._data_y_max * 2.5, 0.3)
            else:
                y_lo = self._data_y_min * 0.35
                y_hi = self._data_y_max * 3.5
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
                x_anchor = float(xg[in_box][-1]) * 0.92
                y_anchor = float(np.interp(x_anchor, xg, yg))
                add_tilted_line_label(self.ax, x_anchor, y_anchor, il["slope"], il["text"], il["color"])
        self._inline_labels.clear()

        if legend:
            handles, labels = self.ax.get_legend_handles_labels()
            if handles:
                lkw = {"fontsize": 8.5, "loc": "lower left", "framealpha": 0.92, **(legend_kwargs or {})}
                self.ax.legend(**lkw)

        self._finalized = True
        return self


class TimeSeriesPlot(AnalysisPlot):
    """
    Composable crater density vs. time evolution plot builder (e.g. Minton et al. 2019 Fig. 17).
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
        kw = {"lw": 1.4, **style_kwargs}
        self.ax.plot(x_arr, y_arr, color=color, label=label, **kw)
        self.layers.append({"kind": "series", "label": label})
        return self

    def add_equilibrium(
        self,
        y_value: float,
        *,
        label: str = "Equilibrium (Minton et al. 2019)",
        **style_kwargs: Any,
    ) -> TimeSeriesPlot:
        kw = {"color": self.palette["equilibrium"], "ls": "--", "lw": 1.35, **style_kwargs}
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
