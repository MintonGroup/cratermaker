"""2D surface/SFD/time-series plotting and 3D PyVista visualization mixin for Counting."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from cratermaker.bindings import surface_bindings
from cratermaker.constants import FloatLike

if TYPE_CHECKING:
    import pyvista
    from matplotlib.axes import Axes
    from vtk import vtkPolyData

    from cratermaker.components.production import Production
    from cratermaker.components.surface import LocalSurface, Surface
    from cratermaker.utils.plotting_utils import SFDPlot, TimeSeriesPlot


def _ring_vertex_count(radius: FloatLike, surface: Surface | LocalSurface) -> int:
    """
    The number of vertices of a ring of the given radius drawn on the surface.

    The vertices are about two of the finest faces of the surface apart (at least 121), so that the straight segments between
    them do not cut through the surface.
    """
    finest_face = float(np.min(surface.face_size))
    return int(np.clip(2 * np.pi * radius / (2 * finest_face), 120, 20000)) + 1


def _ring_polydata(rings_lonlat: list[NDArray], surface: Surface | LocalSurface) -> vtkPolyData:
    """
    Polylines of rings on the surface that follow its topography.

    Each vertex is placed on the surface beneath it (its nearest node), lifted by a tenth of the size of the face beneath it so
    that the line is not hidden in the surface it lies on. The elevations of all the rings are looked up at once.

    Parameters
    ----------
    rings_lonlat : list of (n, 2) arrays
        The longitudes and latitudes of the vertices of each ring, in degrees.
    surface : Surface | LocalSurface
        The surface the rings are drawn on.

    Returns
    -------
    vtkPolyData
        The rings as polylines.
    """
    from vtk import vtkCellArray, vtkPoints, vtkPolyData, vtkPolyLine

    poly_data = vtkPolyData()
    if not rings_lonlat:
        return poly_data
    lonlat = np.concatenate(rings_lonlat)
    nodes = surface.find_nearest_nodes(lonlat[:, 0], lonlat[:, 1])
    faces = surface.find_nearest_faces(lonlat[:, 0], lonlat[:, 1])
    xyz = surface_bindings.lonlat_elev_to_xyz(
        np.ascontiguousarray(lonlat[:, 0], dtype=np.float64),
        np.ascontiguousarray(lonlat[:, 1], dtype=np.float64),
        np.ascontiguousarray(np.asarray(surface.node_elevation, dtype=np.float64)[nodes]),
        float(surface.radius),
        extra_offset=np.ascontiguousarray(np.asarray(surface.face_size, dtype=np.float64)[faces]),
        offset_scale=0.1,
    )

    points = vtkPoints()
    lines = vtkCellArray()
    point_id = 0  # Keep track of the point ID across all rings
    for ring in rings_lonlat:
        for x, y, z in xyz[point_id : point_id + len(ring)]:
            points.InsertNextPoint(float(x), float(y), float(z))
        polyline = vtkPolyLine()
        polyline.GetPointIds().SetNumberOfIds(len(ring))
        for i in range(len(ring)):
            polyline.GetPointIds().SetId(i, point_id + i)
        point_id += len(ring)
        lines.InsertNextCell(polyline)
    poly_data.SetPoints(points)
    poly_data.SetLines(lines)
    return poly_data


class _CountingPlotMixin:
    """2D and 3D visualization methods for :class:`Counting`."""

    def plot(
        self,
        filename: str | Path | None = None,
        interval: int | None = None,
        observed_color: str | None = "white",
        observed_original_color: str | None = None,
        emplaced_color: str | None = None,
        plot_style: Literal["map", "hillshade", "sfd", "csfd", "dsfd", "rplot", "relative", "hartmann", "density_vs_time"] = "map",
        variable_name: str | None = None,
        cmap: str | None = None,
        label: str | None = None,
        scalebar: bool | None = None,
        colorbar: bool = True,
        show: bool = False,
        save: bool = True,
        ax: Axes | None = None,
        close_when_done: bool = True,
        minimum_plot_width: float | None = 800,
        surface: Surface | LocalSurface | None = None,
        **kwargs: Any,
    ) -> Axes:
        """
        Plot an image of the local region.

        Parameters
        ----------
        filename : str or Path, optional
            The name of the file to save the plot to. If None, a default name is generated in the default plot directory. Default is None.
        interval : int | None, optional
            The interval number to load the emplaced crater data from. If None, then all emplaced data currently saved to file is used. Default is None.
        observed_color : str | None, optional
            The color to use for observed craters using their measured properties. If None, observed craters will not be plotted. Default is "white".
        observed_original_color : str | None, optional
            The color to use for observed craters using their original properties. If None, observed craters will not be plotted. Default is None.
        emplaced_color : str | None, optional
            The color to use for emplaced craters. If None, emplaced craters will not be plotted. Default is None.
        plot_style : str, optional
            The style of the plot. Options are "map" and "hillshade". In "map" mode, the variable is displayed as a colored map. In "hillshade" mode, a hillshade image is generated using "face_elevation" data. If a different variable is passed to `variable`, then the hillshade will be overlayed with that variable's data. Default is "map".
        variable_name : str | None, optional
            The variable to plot. If None is provided then "face_elevation" is used in "map" mode.
        cmap : str, optional
            The colormap to use for the plot. If None, a default colormap will be used ("cividis" by default and "grey" when plot_style=="hillshade" and variable=="face_elevation").
        label : str | None, optional
            A label for the plot. If None, no label will be added.
        scalebar : bool, optional
            If True, a scalebar will be added to the plot. If None, a scalebar is added for local surfaces but not for global surfaces. Default is None.
        colorbar : bool, optional
            If True, a colorbar will be added to the plot when using "map" plot_style or "hillshade" with a variable overlay. Default is True.
        show : bool, optional
            If True, the plot will be displayed. Default is False.
        save : bool, optional
            If True, the plot will be saved to the default plot directory. Default is True.
        ax : matplotlib.axes.Axes, optional
            An existing Axes object to plot on. If None, a new figure and axes will be created.
        close_when_done : bool, optional
            If True, the figure will be closed after plotting. Default is True when save is True and show is False, and False otherwise.
        minimum_plot_width : float, optional
            Because the width of the plot is determined by the number of faces, small regions will generate small plots with labels that are hard to read. This parameter sets a lower limit to the width of the image that is generated by the plot. By default it is 800. Set to None to turn it off.
        surface : Surface | LocalSurface, optional
            The surface or local surface view to plot. If None, uses the associated surface property. Default is None.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        matplotlib.axes.Axes
            The Axes object created by the surface plot method, with crater counts plotted on top if specified.
        """
        import matplotlib.pyplot as plt

        from cratermaker.components.surface import LocalSurface
        from cratermaker.components.surface.hireslocal import HiResLocalSurface

        style_lower = plot_style.lower()
        if style_lower in ("sfd", "csfd", "dsfd", "rplot", "relative", "hartmann"):
            y_axis = "cumulative" if style_lower == "sfd" else style_lower
            return self.plot_sfd(
                y_axis=y_axis,
                interval=interval,
                filename=filename,
                title=label,
                show=show,
                save=save,
                ax=ax,
                close_when_done=close_when_done,
                **kwargs,
            )
        if style_lower == "density_vs_time":
            return self.plot_density_vs_time(
                filename=filename,
                title=label,
                show=show,
                save=save,
                ax=ax,
                close_when_done=close_when_done,
                **kwargs,
            )

        if close_when_done is None:
            close_when_done = save and not show

        if surface is None:
            surface = self.surface
            if isinstance(self.surface, HiResLocalSurface):
                superdomain = kwargs.pop("superdomain", False)
                if not superdomain and self.surface.local is not None:
                    surface = self.surface.local

        crs = surface.crs
        split_antimeridian = not isinstance(surface, LocalSurface)
        file_prefix = f"{self.surface.output_file_prefix}"

        # Handle the HiResLocal surface case where we may or may not be plotting the global surface
        file_prefix += f"_{self.output_file_prefix}"
        if variable_name is not None:
            file_prefix += f"_{variable_name}"
        if interval is not None:
            observed_intervals, emplaced_intervals = self.get_saved_interval_numbers()
            # Check if we are in the current interval, otherwise we have to read data from file.
            trigger_read = False
            if observed_intervals is not None and (len(observed_intervals) == 0 or observed_intervals[-1] == interval):
                observed = list(self.observed.values())
            else:
                observed = None
                trigger_read = True
            if emplaced_intervals is not None and (len(emplaced_intervals) == 0 or emplaced_intervals[-1] == interval):
                emplaced = self.emplaced
            else:
                emplaced = None
                trigger_read = True

            if trigger_read:
                observed_ds, emplaced_ds = self.read_saved_output(interval=interval)
                if observed is None and observed_ds:
                    interval = observed_ds.interval.values[-1]
                    observed = self.Crater.from_xarray(observed_ds, interval=interval)
                if emplaced is None and emplaced_ds:
                    emplaced_interval = emplaced_ds.interval.values[-1]
                    if emplaced_interval == interval:
                        emplaced = self.Crater.from_xarray(emplaced_ds, interval=interval)
            if filename is None:
                filename = self.plot_dir / f"{file_prefix}{interval:06d}.{self.surface.output_image_file_extension}"
        else:
            observed = list(self.observed.values())
            emplaced = self.emplaced
            if filename is None:
                filename = self.plot_dir / f"{file_prefix}.{self.surface.output_image_file_extension}"

        ax = surface.plot(
            plot_style=plot_style,
            variable_name=variable_name,
            interval=interval,
            cmap=cmap,
            label=label,
            scalebar=scalebar,
            colorbar=colorbar,
            show=False,
            save=False,
            ax=ax,
            minimum_plot_width=minimum_plot_width,
            close_when_done=False,
            **kwargs,
        )

        xlim = ax.get_xlim()
        ylim = ax.get_ylim()

        if emplaced_color is not None and emplaced is not None and len(emplaced) > 0:
            gs = self.to_geoseries(
                craters=emplaced, use_measured_properties=False, split_antimeridian=split_antimeridian
            ).to_crs(crs)
            facecolor = kwargs.pop("facecolor", "none")
            edgecolor = emplaced_color
            linewidth = kwargs.pop("linewidth", 0.1)
            linestyle = kwargs.pop("linestyle", "solid")
            ax = gs.plot(
                ax=ax, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle, autolim=False, zorder=100
            )
        if observed_original_color is not None and observed is not None and len(observed) > 0:
            gs = self.to_geoseries(
                craters=observed, use_measured_properties=False, split_antimeridian=split_antimeridian
            ).to_crs(crs)
            facecolor = kwargs.pop("facecolor", "none")
            edgecolor = observed_original_color
            linewidth = kwargs.pop("linewidth", 0.1)
            linestyle = kwargs.pop("linestyle", ":")
            ax = gs.plot(
                ax=ax, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle, autolim=False, zorder=200
            )

        if observed_color is not None and observed is not None and len(observed) > 0:
            gs = self.to_geoseries(
                craters=observed, use_measured_properties=True, split_antimeridian=split_antimeridian
            ).to_crs(crs)
            facecolor = kwargs.pop("facecolor", "none")
            edgecolor = observed_color
            linewidth = kwargs.pop("linewidth", 0.1)
            linestyle = kwargs.pop("linestyle", "solid")
            ax = gs.plot(
                ax=ax, facecolor=facecolor, edgecolor=edgecolor, linewidth=linewidth, linestyle=linestyle, autolim=False, zorder=300
            )

        ax.set_xlim(xlim)
        ax.set_ylim(ylim)

        if save:
            Path(filename).parent.mkdir(parents=True, exist_ok=True)
            plt.savefig(filename, dpi=ax.figure.get_dpi())
        if show:
            plt.show()
        if close_when_done and (save or show):
            plt.close()
        return ax

    def sfd_plot(
        self,
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        interval: int | None = None,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        production: Production | None = None,
        elapsed_n1: float | None = None,
        time_start: float | None = None,
        time_end: float = 0.0,
        d_min: float | None = None,
        d_max: float | None = None,
        palette: dict[str, str] | None = None,
    ) -> SFDPlot:
        """
        Create a composable, axis-validated :py:class:`~cratermaker.utils.plotting_utils.SFDPlot` bound to this Counting model.

        Declare ``y_axis`` and ``x_axis`` upfront, then add/compare elements fluently via
        ``.add_observed()``, ``.add_emplaced()``, ``.add_expected()``, ``.add_equilibrium()``,
        ``.add_saturation()``, ``.add_completeness()``, and ``.finalize()``. Access ``.fig`` and
        ``.ax`` at any point for direct Matplotlib customization.

        Examples
        --------
        >>> p = counting.sfd_plot(y_axis="relative", units="auto", interval=354)
        >>> p.add_observed("sash").add_observed("binned").add_equilibrium().finalize()
        >>> p.ax.set_title("Custom R-plot")
        """
        from cratermaker.utils.plotting_utils import SFDPlot

        return SFDPlot(
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            palette=palette,
            counting=self,
            interval=interval,
            production=production,
            elapsed_n1=elapsed_n1,
            time_start=time_start,
            time_end=time_end,
            d_min=d_min,
            d_max=d_max,
        )

    def plot_sfd(
        self,
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        interval: int | None = None,
        *,
        observed: bool | str | list[str] = True,
        emplaced: bool | str | list[str] = False,
        expected: bool = True,
        equilibrium: bool | str | float = True,
        saturation: bool = True,
        completeness: bool | float = False,
        isochrons: ArrayLike | None = None,
        errors: bool | str = "gamma_log",
        binning: str | None = None,
        use_measured_properties: bool = True,
        cumulative_emplaced: bool = True,
        production: Production | None = None,
        elapsed_n1: float | None = None,
        time_start: float | None = None,
        time_end: float = 0.0,
        d_min: float | None = None,
        d_max: float | None = None,
        inline_labels: bool = False,
        legend: bool = True,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = True,
        ax: Axes | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
        return_plot: bool = False,
        observed_kwargs: dict[str, Any] | None = None,
        emplaced_kwargs: dict[str, Any] | None = None,
        expected_kwargs: dict[str, Any] | None = None,
        equilibrium_kwargs: dict[str, Any] | None = None,
        saturation_kwargs: dict[str, Any] | None = None,
        **kwargs: Any,
    ) -> Axes | SFDPlot:
        """
        Generate a single-panel crater Size-Frequency Distribution (SFD) plot.

        Defaults to the Bell & Robbins (2026) [#bell_theory_2026]_ cumulative step function with exact Gamma 1-sigma
        log-error band and natural length ticks (``100 m``, ``1 km``). Pass a list of methods to
        ``observed`` or ``emplaced`` (e.g. ``observed=["sash", "binned", "kde"]``) to compare
        multiple estimators on the same axes.

        Parameters
        ----------
        y_axis : {"cumulative", "differential", "relative", "hartmann"}, default="cumulative"
            Y-axis SFD presentation (aliases ``"csfd"``, ``"dsfd"``, ``"rplot"`` also accepted).
        x_axis : {"diameter", "radius"}, default="diameter"
            X-axis size variable.
        units : {"auto", "m", "km"}, default="auto"
            Length/area unit system. ``"auto"`` uses natural length ticks (``100 m``, ``1 km``) and km-based densities.
        interval : int, optional
            Saved interval to plot. If None, uses the current state / latest saved interval.
        observed : bool, str, or list of str, default=True
            Observed crater estimator(s) to plot. ``True`` uses the presentation default (``"step"`` for cumulative,
            ``"sash"`` for differential/relative, ``"binned"`` for hartmann). Pass a string or list of strings to
            select or compare specific estimators.
        emplaced : bool, str, or list of str, default=False
            Emplaced crater estimator(s) to plot.
        expected : bool, default=True
            Plot the expected production curve if ``production`` is supplied.
        equilibrium : bool, str, or float, default=True
            Plot an equilibrium reference curve (``True`` -> ``"minton2019"``, or ``"trask1966"``, ``"hartmann1984"``, or float ``f_geom``).
        saturation : bool, default=True
            Plot Melosh (1989) [#melosh_craterbook_1989]_ geometric saturation (automatically skipped on R-plots unless explicitly customized).
        completeness : bool or float, default=False
            Plot a vertical completeness line (``True`` uses ``self.completeness_diameter``, or pass a diameter in meters).
        isochrons : array-like of float, optional
            Ages in My at which to draw faint production isochrons (requires ``production``).
        errors : bool or str, default="gamma_log"
            Uncertainty estimator (``"gamma_log"``, ``"gamma_linear"``, ``"sqrt"``, or ``False``).
        return_plot : bool, default=False
            If True, return the :py:class:`~cratermaker.utils.plotting_utils.SFDPlot` object (with ``.fig`` and ``.ax``)
            instead of only ``Axes``.

        Returns
        -------
        matplotlib.axes.Axes or SFDPlot

        References
        ----------
        .. [#bell_theory_2026] Bell, S.W., Robbins, S.J., 2026. The theory of cratering statistics: Significant improvements to existing methods for ages, slopes, and plots. ESS Open Archive. `doi:10.22541/essoar.15003583/v1 <https://doi.org/10.22541/essoar.15003583/v1>`_
        .. [#melosh_craterbook_1989] Melosh, H.J., 1989. Impact Cratering: A Geologic Process. Oxford University Press, New York. `ADS <https://ui.adsabs.harvard.edu/abs/1989icgp.book.....M/abstract>`_
        """
        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None

        p = self.sfd_plot(
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            interval=interval,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            production=production,
            elapsed_n1=elapsed_n1,
            time_start=time_start,
            time_end=time_end,
            d_min=d_min,
            d_max=d_max,
            palette=palette,
        )

        show_err = bool(errors)
        err_meth = "gamma_log" if errors is True else (errors if isinstance(errors, str) else None)

        def _normalize_methods(spec: bool | str | list[str]) -> list[str]:
            if spec is False or spec is None:
                return []
            if spec is True:
                return ["auto"]
            if isinstance(spec, str):
                return [spec]
            return list(spec)

        obs_kw = dict(observed_kwargs or {})
        for meth in _normalize_methods(observed):
            p.add_observed(
                method=meth,
                use_measured_properties=use_measured_properties,
                binning=binning,
                error_method=err_meth,
                show_errors=show_err,
                **obs_kw,
            )

        emp_kw = dict(emplaced_kwargs or {})
        for meth in _normalize_methods(emplaced):
            p.add_emplaced(
                method=meth,
                cumulative_emplaced=cumulative_emplaced,
                binning=binning,
                error_method=err_meth,
                **emp_kw,
            )

        if expected and production is not None:
            p.add_expected(
                production=production,
                elapsed_n1=elapsed_n1,
                time_start=time_start,
                time_end=time_end,
                **(expected_kwargs or {}),
            )

        if isochrons is not None and production is not None:
            p.add_isochrons(ages_my=isochrons, production=production)

        if equilibrium is not False and equilibrium is not None:
            eq_model = "minton2019" if equilibrium is True else equilibrium
            p.add_equilibrium(model=eq_model, inline_label=inline_labels, **(equilibrium_kwargs or {}))

        if saturation and (p.y_axis != "relative" or saturation_kwargs):
            p.add_saturation(inline_label=inline_labels, **(saturation_kwargs or {}))

        if completeness is not False and completeness is not None:
            comp_d = self.completeness_diameter if completeness is True else float(completeness)
            p.add_completeness(diameter_m=comp_d)

        p.finalize(xlim=xlim, ylim=ylim, legend=legend, title=title)

        if save and ax is None:
            if filename is None:
                iv_suffix = f"{interval:06d}" if interval is not None else ""
                filename = self.plot_dir / f"{self.output_file_prefix}_sfd_{p.y_axis}{iv_suffix}.{self.output_image_file_extension}"
            p.save(filename, dpi=dpi)
        if show and ax is None:
            p.show()
        if close_when_done:
            p.close()

        return p if return_plot else p.ax

    def time_series_plot(
        self,
        x_axis: Literal["elapsed_time", "time", "elapsed_n1", "interval"] = "elapsed_time",
        y_axis: Literal["cumulative", "neq1", "count"] = "cumulative",
        *,
        time_units: Literal["Gy", "My"] = "Gy",
        density_units: Literal["km", "m"] = "km",
        d_ref: float | None = None,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (7.2, 4.4),
        dpi: int = 150,
        palette: dict[str, str] | None = None,
    ) -> TimeSeriesPlot:
        """Create a composable :py:class:`~cratermaker.utils.plotting_utils.TimeSeriesPlot` for crater density evolution."""
        from cratermaker.utils.plotting_utils import TimeSeriesPlot

        return TimeSeriesPlot(
            x_axis=x_axis,
            y_axis=y_axis,
            time_units=time_units,
            density_units=density_units,
            d_ref_m=d_ref if d_ref is not None else self.completeness_diameter,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            palette=palette,
        )

    def plot_density_vs_time(
        self,
        d_ref: float | None = None,
        *,
        y_axis: Literal["cumulative", "neq1", "count"] = "neq1",
        x_axis: Literal["elapsed_time", "time", "elapsed_n1", "interval"] = "elapsed_time",
        time_units: Literal["Gy", "My"] = "Gy",
        density_units: Literal["km", "m"] = "km",
        intervals: list[int] | None = None,
        current_interval: int | None = None,
        equilibrium: bool | str | float = True,
        use_measured_properties: bool = True,
        xlim: tuple[float, float] | None = None,
        ylim: tuple[float, float] | None = None,
        title: str | None = None,
        legend: bool = True,
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = True,
        ax: Axes | None = None,
        close_when_done: bool | None = None,
        figsize: tuple[float, float] = (7.2, 4.4),
        dpi: int = 150,
        return_plot: bool = False,
        **kwargs: Any,
    ) -> Axes | TimeSeriesPlot:
        """
        Plot observed crater density (or equilibrium coefficient ``n_eq,1``) versus time across saved intervals.

        Parameters
        ----------
        d_ref : float, optional
            Threshold crater diameter in meters. Defaults to ``self.completeness_diameter``.
        y_axis : {"cumulative", "neq1", "count"}, default="neq1"
            Y-axis quantity: ``"cumulative"`` (``N(>d_ref)``), ``"neq1"`` (``n_>r * r^2``), or ``"count"``.
        x_axis : {"elapsed_time", "time", "elapsed_n1", "interval"}, default="elapsed_time"
            X-axis time coordinate.
        current_interval : int, optional
            Highlight a specific interval with a vertical marker (useful in animations).
        equilibrium : bool, str, or float, default=True
            Show a horizontal equilibrium reference line (when ``y_axis`` is ``"neq1"`` or ``"cumulative"``).
        return_plot : bool, default=False
            If True, return the :py:class:`~cratermaker.utils.plotting_utils.TimeSeriesPlot` object.
        """
        from cratermaker.utils.sfd_utils import equilibrium_sfd

        if close_when_done is None:
            close_when_done = save and not show and not return_plot and ax is None

        d_thresh = float(d_ref) if d_ref is not None else self.completeness_diameter
        area_m2 = self.counting_area
        tda, _ = self.get_time_variables()
        if tda.size == 0:
            obs_ivs, _ = self.get_saved_interval_numbers()
            ivs = list(obs_ivs or [])
            x_vals = np.asarray(ivs, dtype=np.float64)
        else:
            ivs = [int(v) for v in np.asarray(tda.values).ravel()]
            if intervals is not None:
                iv_set = set(intervals)
                keep = [i for i, iv in enumerate(ivs) if iv in iv_set]
                ivs = [ivs[i] for i in keep]
                tda = tda.isel(interval=keep)
            if x_axis == "interval" or x_axis not in tda.coords:
                x_vals = np.asarray(ivs, dtype=np.float64)
            else:
                x_vals = np.asarray(tda.coords[x_axis].values, dtype=np.float64)
                if x_axis in ("elapsed_time", "time") and time_units == "Gy":
                    x_vals = x_vals * 1e-3

        counts = np.zeros(len(ivs), dtype=np.float64)
        for i, iv in enumerate(ivs):
            ds = self.get_diameters("observed", interval=iv, use_measured_properties=use_measured_properties, d_min=d_thresh)
            counts[i] = float(ds.size)

        if y_axis == "count":
            y_vals = counts
        elif y_axis == "neq1":
            y_vals = (counts / area_m2) * ((0.5 * d_thresh) ** 2)
        else:
            area_u = area_m2 * (1e-6 if density_units == "km" else 1.0)
            y_vals = counts / area_u

        p = self.time_series_plot(
            x_axis=x_axis,
            y_axis=y_axis,
            time_units=time_units,
            density_units=density_units,
            d_ref=d_thresh,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
        )
        p.add_series(x_vals, y_vals, label="Observed")

        if equilibrium is not False and equilibrium is not None and y_axis in ("neq1", "cumulative"):
            # Evaluate equilibrium cumulative density (Melosh 1989 geometric saturation scaled by
            # Minton et al. 2019 / Trask 1966 / Hartmann 1984 f_geometric).
            eq_model = "minton2019" if equilibrium is True else equilibrium
            eq_cum_m2, eq_lbl = equilibrium_sfd(np.array([d_thresh], dtype=np.float64), presentation="cumulative", model=eq_model)
            if y_axis == "neq1":
                eq_val = float(eq_cum_m2[0]) * ((0.5 * d_thresh) ** 2)
            else:
                area_scale = 1e6 if density_units == "km" else 1.0
                eq_val = float(eq_cum_m2[0]) * area_scale
            p.add_equilibrium(eq_val, label=eq_lbl)

        if current_interval is not None and current_interval in ivs:
            idx = ivs.index(current_interval)
            p.add_current_marker(float(x_vals[idx]), float(y_vals[idx]))

        p.finalize(xlim=xlim, ylim=ylim, legend=legend, title=title)

        if save and ax is None:
            if filename is None:
                filename = self.plot_dir / f"{self.output_file_prefix}_density_vs_time.{self.output_image_file_extension}"
            p.save(filename, dpi=dpi)
        if show and ax is None:
            p.show()
        if close_when_done:
            p.close()

        return p if return_plot else p.ax

    def pyvista_plotter(
        self,
        crater_type: Literal["observed", "emplaced", "both"] = "both",
        interval: int | None = None,
        enable_interactive: bool = True,
        crater_color: str | tuple[str] = ("white", "red"),
        crater_style: Literal["rings", "points", "impacts", "spheres"] = "rings",
        surface: Surface | LocalSurface | None = None,
        plotter: pyvista.Plotter | None = None,
        theme: str | None = "cratermaker",
        transparent_background: bool | None = None,
        crater_size_scale_factor: FloatLike = 1.0,
        local_region_color: str = "cyan",
        **kwargs: Any,
    ) -> pyvista.Plotter:
        """
        Passes through to the surface pyvista_plotter method and adds crater counts to it.

        When enable_interactive is True (the default), this will add all saved crater data (observed and emplaced) with all plot styles (rings, points, and impacts) and allow them to be activated by key presses. If False, this will only plot one set of data with one style.

        Parameters
        ----------
        crater_type : Literal["observed", "emplaced", "both"] | list[Crater], optional
            This is only used if enable_interactive is False, in which case it controls which crater data will be plotted. Default is "both".
        interval : int, optional
            The interval number to load the emplaced crater data from. if None, then all emplaced data currently saved to file is used. Default is None.
        enable_interactive : bool, optional
            If True, enables key events to toggle the visibility of all saved crater count types (observed and emplaced) with all styles (rings, points, and impacts), which are activated by keypresses ("c" for observed craters, and "t" for emplaced craters), and all are not visible on initialization. If False, only one set of data is plotted, and is visible on initialization.
        crater_color : str or tuple of str, optional
            The color to use for the plots. When used with enable_interactive or when craters is set to "both", this is a tuple where the first element is the color of observed craters and the second is the color of emplaced craters. Default is ("white", "red").
        crater_style : Literal["rings", "points", "impacts", "spheres"], optional
            Only used when enable_interactive is False. Sets the style of the mesh. Options are "rings", which creates polyline circles over the rim of each crater, "points" which creates a small sphere at the center of each crater, and "impacts" which places a point above the floor of the center of the crater and "spheres" which creates spheres with radius equal to the projectile radius at the location of each crater. Default is "rings".
        surface : Surface | LocalSurface, optional
            The surface or local surface view to be displayed. If None, uses the associated surface property
        plotter : pyvista.Plotter, optional
            An existing pyvista Plotter to add the crater counts to. If None, a new Plotter will be created by the surface pyvista_plotter method. Default is None.
        theme : str, optional
            The PyVista plot theme to use. If None, the default PyVista theme will be used. Default is "cratermaker".
        transparent_background : bool, optional
            If True, the background of the plot will be transparent. Default is None, which will use the default background setting for the chosen plot theme.
        crater_size_scale_factor : FloatLike, optional
            A factor to scale the size of the craters in "point", "impacts", or "spheres" styles. Default is 1.0.
        local_region_color : str, optional
            The color of the outline of the local region of a |HiResLocalSurface|, drawn when the superdomain is shown
            (``superdomain=True``) and enable_interactive is True, and toggled by the "o" key (not visible on initialization).
            Default is "cyan".
        **kwargs : Any
            |kwargs|

        Returns
        -------
        plotter : pyvista.Plotter
            The pyvista plotter with the crater counts added.

        """
        from cratermaker.constants import PYVISTA_ADD_MESH_KWARGS
        from cratermaker.utils.visualization_utils import toggle_pyvista_actor, update_pyvista_help_message

        def _draw_craters(craters, crater_color, name, crater_style, use_measured_properties, **kwargs):
            add_mesh_kwargs = {k: v for k, v in kwargs.items() if k in PYVISTA_ADD_MESH_KWARGS}
            add_mesh_kwargs = {"color": crater_color, **add_mesh_kwargs}
            if crater_style == "rings":
                add_mesh_kwargs = {**add_mesh_kwargs, "line_width": 2}
                point_size = 1
            elif crater_style == "points":
                add_mesh_kwargs["render_points_as_spheres"] = True
                add_mesh_kwargs["style"] = "points_gaussian"
                add_mesh_kwargs["emissive"] = True
                point_size = 1
                size_scale = np.array([crater_size_scale_factor * surface.face_size[c.face_index] for c in craters])
            elif crater_style == "impacts":
                add_mesh_kwargs["render_points_as_spheres"] = False
                add_mesh_kwargs["style"] = "points_gaussian"
                add_mesh_kwargs["emissive"] = True
                add_mesh_kwargs["pbr"] = True
                size_scale = np.array([crater_size_scale_factor * c.floor_radius for c in craters])
                point_size = 1
            elif crater_style == "spheres":
                add_mesh_kwargs["render_points_as_spheres"] = True
                add_mesh_kwargs["style"] = "points_gaussian"
                add_mesh_kwargs["pbr"] = True
                point_size = 1
                size_scale = np.array([crater_size_scale_factor * c.projectile_radius for c in craters])
            mesh = self.to_vtk_mesh(
                craters=craters,
                use_measured_properties=use_measured_properties,
                crater_style=crater_style,
                crater_size_scale_factor=crater_size_scale_factor,
                **kwargs,
            )
            import pyvista

            pdata = pyvista.PolyData(mesh)
            if crater_style in ["points", "impacts", "spheres"]:
                pdata["size_scale"] = size_scale
            actor_name = f"{name}_{crater_style}"
            actor = plotter.add_mesh(pdata, name=actor_name, point_size=point_size, **add_mesh_kwargs)
            if crater_style in ["points", "impacts", "spheres"]:
                actor.mapper.scale_array = "size_scale"
            return actor

        def update_crater_style(plotter, actor_list):
            inext = 0
            for i, actor in enumerate(actor_list):
                if actor.GetVisibility():
                    actor.SetVisibility(False)
                    inext = i + 1
                    break
            if inext < len(actor_list):
                actor_list[inext].SetVisibility(True)
            plotter.update()
            return

        new_plotter = plotter is None
        surface = self.surface
        plotter = surface.pyvista_plotter(
            enable_interactive=enable_interactive,
            plotter=plotter,
            interval=interval,
            theme=theme,
            transparent_background=transparent_background,
            **kwargs,
        )
        valid_crater_styles = ["rings", "points", "impacts", "spheres"]
        if not enable_interactive:
            crater_style = crater_style.lower()
            if crater_style not in valid_crater_styles:
                raise ValueError(f"Invalid crater_style: {crater_style}. Must be one of {valid_crater_styles}.")

        if interval is None:
            interval = -1

        if isinstance(crater_color, str):
            crater_color = [crater_color]
        elif not isinstance(crater_color, (tuple, list)) or (crater_type == "both" and len(crater_color) != 2):
            raise ValueError(
                "crater_color must be a tuple with the first element the color of observed craters and the second the color of emplaced craters."
            )

        if isinstance(crater_type, str):
            if crater_type not in ["observed", "emplaced", "both"]:
                raise ValueError("crater_type must be 'observed', 'emplaced', 'both', or a list of Crater objects")
            if interval == -1:
                observed = list(self.observed.values()) or None
                emplaced = self.emplaced or None
            else:
                observed, emplaced = self.read_saved_output(interval=interval)
                if observed is not None and len(observed) > 0:
                    observed = self.Crater.from_xarray(observed)
                else:
                    observed = None
                if emplaced is not None and len(emplaced) > 0:
                    emplaced = self.Crater.from_xarray(emplaced)
                else:
                    emplaced = None
            if crater_type == "both":
                craterlistlist = [observed, emplaced]
                namelist = ["observed", "emplaced"]
                measured = [True, False]
                toggle = ["c", "t"]
            elif crater_type == "observed":
                craterlistlist = [observed]
                namelist = ["observed"]
                measured = [True]
                toggle = ["c"]
                crater_color = [crater_color[0]]
            elif crater_type == "emplaced":
                craterlistlist = [emplaced]
                namelist = ["emplaced"]
                measured = [False]
                toggle = ["t"]
                crater_color = [crater_color[-1]]
        elif isinstance(crater_type, Sequence):
            craterlistlist = [list(crater_type)]
            namelist = ["custom"]
            measured = [False]
            toggle = ["c"]
            crater_color = [crater_color[0]]
        else:
            raise TypeError("crater_type must be 'observed', 'emplaced', 'both', or a list of Crater objects")

        if enable_interactive:
            styles = valid_crater_styles
        else:
            styles = [crater_style]

        for name, craters, use_measured_properties, col, key in zip(
            namelist, craterlistlist, measured, crater_color, toggle, strict=True
        ):
            if not craters:
                continue
            actor_list = []
            for crater_style in styles:
                actor = _draw_craters(craters, col, name, crater_style, use_measured_properties, **kwargs)

                if enable_interactive:
                    actor.SetVisibility(False)
                    actor_list.append(actor)
            if enable_interactive and new_plotter:
                new_message = f"{key} Toggle {name} craters"
                plotter = update_pyvista_help_message(plotter, new_message=new_message)
                plotter.add_key_event(key, lambda plotter=plotter, actor_list=actor_list: update_crater_style(plotter, actor_list))

        # When the superdomain of a hireslocal surface is shown, the outline of the local region (where the superdomain begins)
        local_radius = getattr(surface, "local_radius", None)
        if enable_interactive and kwargs.get("superdomain", False) and local_radius is not None:
            import pyvista

            from cratermaker.bindings import surface_bindings

            n = _ring_vertex_count(local_radius, surface)
            lon0, lat0 = surface.local_location
            ring_lon, ring_lat = surface_bindings.geodesic_ellipse_lonlat(
                float(lon0),
                float(lat0),
                float(local_radius),
                float(local_radius),
                0.0,
                float(surface.radius),
                int(n),
            )

            outline = pyvista.PolyData(_ring_polydata([np.column_stack([ring_lon, ring_lat])], surface))
            actor = plotter.add_mesh(outline, name="local_region", color=local_region_color, line_width=2)
            actor.SetVisibility(False)
            if new_plotter:
                plotter = update_pyvista_help_message(plotter, new_message="o Toggle local region outline")
                plotter.add_key_event("o", lambda plotter=plotter, actor=actor: toggle_pyvista_actor(plotter, actor))

        return plotter
