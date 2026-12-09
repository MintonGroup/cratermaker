"""2D plotting, multi-panel figures, and MP4 animation mixin for Simulation."""

from __future__ import annotations

import tempfile
from pathlib import Path
from typing import TYPE_CHECKING, Any, Literal

import numpy as np
from numpy.typing import ArrayLike

from cratermaker.components.surface.hireslocal import HiResLocalSurface
from cratermaker.utils.progress import progress_bar

if TYPE_CHECKING:
    from matplotlib.axes import Axes


class _SimPlottingMixin:
    """Plotting and animation methods mixed into :class:`~cratermaker.core.simulation.Simulation`."""

    def labelmaker(
        self,
        interval: int | None = None,
        interval_label: bool = False,
        time_label: bool = True,
        elapsed_label: bool = True,
        N_label: bool = False,
        N_diam_val: float | None = None,
        compact: bool = False,
        **kwargs: Any,
    ) -> str:
        """
        Generates a label for the current state of the simulation based on the time variables and other parameters.

        Parameters
        ----------
        interval : int, optional
            The interval number to use for generating the label. Default is None, which will use the most current interval saved in the simulation.
        interval_label : bool, optional
            If True, the interval number will be included in the label. Default is False.
        time_label : bool, optional
            If True, the time variable will be included in the label if it is available. Default is True.
        elapsed_label : bool, optional
            If True, the elapsed time variable will be included in the label if it is available. Default is False.
        N_label : bool, optional
            If True, the elapsed N(D) variable will be included in the label if it is available. Default is False.
        N_diam_val : float, optional
            The D value in km to use for the N(D) label. If None, a default value is chosen based on the smallest crater size in the simulation. Default is None.
        compact : bool, optional
            If True, the label will be formatted in a more compact way with newlines separating the different components. If False, the components will be separated by three spaces. Default is False.
        **kwargs : Any
            |kwargs|
        """
        if interval is None:
            interval = self.interval
            time_variables = self.time_variables
        else:
            tda = self.surface.get_time_variables(interval=interval).compute()
            time_variables = {}
            for c in tda.coords:
                time_variables[c] = tda[c].data.item()

        if compact:
            delim = "\n"
        else:
            delim = "   "

        # Set a default value of the D for N(D) format based on the smallest pixel in the simulation
        if N_diam_val is None:
            if self.smallest_crater < 1e2:
                N_diam_val = 1.0
            elif self.smallest_crater < 10e3:
                N_diam_val = 20.0
            else:
                N_diam_val = 64.0

        time = time_variables.get("time")
        time_label = time_label and time is not None

        elapsed_time = time_variables.get("elapsed_time")
        elapsed_label = elapsed_label and elapsed_time is not None

        N_label = N_label and time is not None and elapsed_time is not None

        label = []
        if interval_label:
            label.append(f"Interval: {interval}")
        if elapsed_label:
            label.append(f"Time (elapsed): {elapsed_time:.0f} My")
        if time_label:
            label.append(f"Time (BP): {time:.0f} My")
        if N_label:
            dtxt = f"{N_diam_val:.0f}"
            # The number formed over the elapsed time window, larger than the label's diameter
            ndval = 0.0
            if elapsed_time > 0.0:
                ndval = float(
                    self.production.function(
                        diameter=N_diam_val * self.production.D_conversion_factor,
                        time_start=time + elapsed_time,
                        time_end=time,
                        validate_inputs=False,
                    )
                ) * self.production.N_conversion_factor
            N_unit = self.production.N_unit.replace("⁶", "$^6$")
            label.append(f"Elapsed N({dtxt}): {ndval:.4g} {N_unit}")

        return delim.join(label)

    def plot(
        self,
        filename: str | Path | None = None,
        interval: int | None = None,
        plot_style: str = "hillshade",
        variable_name: str | None = None,
        variable: Any | None = None,
        label="default",
        show=False,
        save=True,
        ax: Axes | None = None,
        close_when_done: bool = True,
        scalebar: bool | None = None,
        colorbar: bool = True,
        include_counting: bool = False,
        observed_color: str | None = "white",
        observed_original_color: str | None = None,
        emplaced_color: str | None = None,
        minimum_plot_width: float | None = 800.0,
        superdomain: bool = False,
        **kwargs: Any,
    ) -> Axes:
        """
        Plot the current state of the surface.

        Parameters
        ----------
        filename : Path | str | None, optional
            The path to save the plot to. If None, and save is True, the plot will be saved to the default plot directory with a filename based on the interval number. Default is None.
        include_counting : bool, optional
            If True, the counting data will be included in the plot if counting is enabled. Default is False
        interval : int, optional
            The interval number to plot. Default is None, which will plot the most current interval saved in the simulation.
        plot_style : str, optional
            The style to use for surface plots. See :py:meth:`Surface.plot` for more details. Default is 'hillshade'.
        variable_name : str | None, optional
            The variable to plot. If None is provided then "face_elevation" is used in "map" mode.
        cmap : str, optional
            The colormap to use for the plot. If None, a default colormap will be used ("cividis" by default and "grey" when plot_style=="hillshade" and variable=="face_elevation").
        observed_color : str | None, optional
            The color to use for observed craters using their measured properties. If None, observed craters will not be plotted. Default is "white".
        observed_original_color : str | None, optional
            The color to use for observed craters using their original properties. If None, observed craters will not be plotted. Default is None.
        emplaced_color : str | None, optional
            The color to use for emplaced craters in the interval. If None, emplaced craters will not be plotted. Default is None.
        label : str, optional
            The label to use for the plot. Default is "default", which will use the labelmaker method to build a label based on the current time and age of the simulation.
        scalebar : bool, optional
            If True, a scalebar will be added to the plot. Default is False for global surfaces.
        colorbar : bool, optional
            If True, a colorbar will be added to the plot when using "map" plot_style or "hillshade" with a variable overlay. Default is True.
        show : bool, optional
            If True, the plot will be displayed. Default for local surfaces is True.
        save : bool, optional
            If True, the plot will be saved to the default plot directory. Default is False.
        ax : matplotlib.axes.Axes, optional
            An existing Axes object to plot on. If None, a new figure and axes will be created.
        close_when_done : bool, optional
            If True, the figure will be closed after plotting. Default is True when save is True and show is False, and False otherwise.
        minimum_plot_width : float, optional
            Because the width of the plot is determined by the number of faces, small regions will generate small plots with labels that are hard to read. This parameter sets a lower limit to the width of the image that is generated by the plot. By default it is 800. Set to None to turn it off.
        superdomain : bool, optional
            |HiResLocalSurface| variants only. If True, the full surface including the superdomain will be plotted. If False, only the local region will be plotted. Default is False
        **kwargs : Any
            |kwargs|

        Returns
        -------
        Axes
            The matplotlib Axes object created by the surface plot method.
        """
        if isinstance(variable, str) and variable_name is None:
            variable_name = variable
            variable = None
        if label == "default":
            compact = kwargs.pop("compact", issubclass(self.surface.__class__, HiResLocalSurface))
            label = self.labelmaker(interval=interval, compact=compact, **kwargs)
        if interval is None:
            interval = self.interval
            self.save(**kwargs, skip_actions=True)

        plot_args = {
            "interval": interval,
            "plot_style": plot_style,
            "variable_name": variable_name,
            "variable": variable,
            "filename": filename,
            "label": label,
            "show": show,
            "save": save,
            "scalebar": scalebar,
            "colorbar": colorbar,
            "observed_color": observed_color,
            "observed_original_color": observed_original_color,
            "emplaced_color": emplaced_color,
            "ax": ax,
            "close_when_done": close_when_done,
            "minimum_plot_width": minimum_plot_width,
            "superdomain": superdomain,
            **kwargs,
        }
        if include_counting:
            ax = self.counting.plot(**plot_args)
        else:
            ax = self.surface.plot(**plot_args)
        return ax

    def _resolve_interval_time_vars(self, interval: int | None = None) -> dict[str, float]:
        """Return ``{'elapsed_n1', 'elapsed_time', 'time'}`` for the requested interval (or current state)."""
        if interval is None or interval == self.interval:
            return {
                "elapsed_n1": float(self.elapsed_n1) if self.elapsed_n1 is not None else 1.0,
                "elapsed_time": float(self.elapsed_time) if self.elapsed_time is not None else 0.0,
                "time": float(self.time) if self.time is not None else 0.0,
            }
        tda = None
        if self.counting is not None:
            res_c = self.counting.get_time_variables(interval=interval)
            if isinstance(res_c, tuple):
                for candidate in res_c:
                    if candidate is not None and getattr(candidate, "size", 0) > 0:
                        tda = candidate
                        break
            else:
                tda = res_c
        if tda is None or getattr(tda, "size", 0) == 0:
            res_s = self.surface.get_time_variables(interval=interval)
            tda = res_s[0] if isinstance(res_s, tuple) else res_s
        out: dict[str, float] = {}
        if tda is not None and getattr(tda, "size", 0) > 0:
            for key in ("elapsed_n1", "elapsed_time", "time"):
                if key in tda.coords:
                    val = float(np.asarray(tda.coords[key].values).ravel()[-1])
                    if np.isfinite(val):
                        out[key] = val
        out.setdefault("elapsed_n1", float(self.elapsed_n1) if self.elapsed_n1 is not None else 1.0)
        out.setdefault("elapsed_time", float(self.elapsed_time) if self.elapsed_time is not None else 0.0)
        out.setdefault("time", float(self.time) if self.time is not None else 0.0)
        return out

    def sfd_plot(
        self,
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        interval: int | None = None,
        ax: Axes | None = None,
        figsize: tuple[float, float] = (6.2, 5.4),
        dpi: int = 150,
        d_min: float | None = None,
        d_max: float | None = None,
        palette: dict[str, str] | None = None,
    ):
        """Create a composable :py:class:`~cratermaker.utils.plotting_utils.SFDPlot` pre-bound to this Simulation's counting model, production function, and interval chronology."""
        tv = self._resolve_interval_time_vars(interval=interval)
        return self.counting.sfd_plot(
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            interval=interval,
            ax=ax,
            figsize=figsize,
            dpi=dpi,
            production=self.production,
            time_start=tv["time"] + tv["elapsed_time"],
            time_end=tv["time"],
            d_min=d_min,
            d_max=d_max,
            palette=palette,
        )

    def plot_sfd(
        self,
        y_axis: str = "cumulative",
        x_axis: Literal["diameter", "radius"] = "diameter",
        units: Literal["auto", "m", "km"] = "auto",
        interval: int | None = None,
        title: str | None = "default",
        **kwargs: Any,
    ):
        """
        Generate a single-panel SFD plot with this Simulation's production function and chronology pre-wired.

        See :py:meth:`Counting.plot_sfd` for all supported options (``observed``, ``emplaced``, ``expected``,
        ``equilibrium``, ``saturation``, ``completeness``, ``isochrons``, ``errors``, ``return_plot``, etc.).
        """
        tv = self._resolve_interval_time_vars(interval=interval)
        if title == "default":
            title = self.labelmaker(interval=interval, compact=True)
        kwargs.setdefault("production", self.production)
        if "elapsed_n1" not in kwargs:
            kwargs.setdefault("time_start", tv["time"] + tv["elapsed_time"])
            kwargs.setdefault("time_end", tv["time"])
        return self.counting.plot_sfd(
            y_axis=y_axis,
            x_axis=x_axis,
            units=units,
            interval=interval,
            title=title,
            **kwargs,
        )

    def plot_density_vs_time(self, **kwargs: Any):
        """Generate a single-panel crater density vs. time plot via :py:meth:`Counting.plot_density_vs_time`."""
        return self.counting.plot_density_vs_time(**kwargs)

    def plot_isochrons(
        self,
        *,
        ages_my: ArrayLike | None = None,
        time_start: float | None = None,
        time_end: float | None = None,
        n_isochrons: int | None = None,
        step: float | None = None,
        spacing: Literal["log", "linear"] = "log",
        y_axis: str = "cumulative",
        title: str | None = "default",
        **kwargs: Any,
    ):
        r"""
        Plot expected-value isochrons for this Simulation's active ``Production`` model.

        Defaults to cumulative SFD axes (``y_axis="cumulative"``); pass ``y_axis="hartmann"`` for
        Hartmann-style :math:`\sqrt{2}`-binned axes.
        """
        if title == "default":
            title = f"{self.production.__class__.__name__} Isochrons"
        return self.production.plot_isochrons(
            ages_my=ages_my,
            time_start=time_start,
            time_end=time_end,
            n_isochrons=n_isochrons,
            step=step,
            spacing=spacing,
            y_axis=y_axis,
            title=title,
            **kwargs,
        )

    def plot_panels(
        self,
        panels: list[Any] = ("hillshade", "csfd"),
        *,
        interval: int | None = None,
        figsize: tuple[float, float] | None = None,
        dpi: int = 160,
        width_ratios: list[float] | None = None,
        height_ratios: list[float] | None = None,
        panel_labels: bool | list[str] = True,
        suptitle: str | None = "default",
        filename: str | Path | None = None,
        show: bool = False,
        save: bool = True,
        close_when_done: bool | None = None,
        **_kwargs: Any,
    ):
        """
        Compose a multi-panel figure by stitching together surface, counting, SFD, time-series, or custom panels.

        Parameters
        ----------
        panels : list of panel specs (1D row or 2D grid), default=("hillshade", "csfd")
            Each panel spec may be:

            - A shorthand string: ``"hillshade"``, ``"map"``, ``"counting"``, ``"csfd"``, ``"dsfd"``,
              ``"rplot"`` / ``"relative"``, ``"hartmann"``, ``"density_vs_time"``, ``"isochrons"``,
              ``"composition"``, ``"core"``, ``"transect"``, ``"age_distribution"``.
            - A ``(name, kwargs_dict)`` tuple to pass custom keyword arguments to that panel.
            - A callable ``fn(sim, ax, interval)`` for arbitrary user-defined panels.
        interval : int, optional
            Simulation interval to plot across all panels. Defaults to ``self.interval``.
        figsize : tuple of (width, height), optional
            Figure size in inches. Auto-computed from grid shape if None.
        dpi : int, default=160
            Figure resolution in dots per inch.
        width_ratios, height_ratios : list of float, optional
            Relative column / row sizes passed to ``gridspec_kw``.
        panel_labels : bool or list of str, default=True
            Add uppercase panel labels (``"A"``, ``"B"``, ...) to the top-left corner of each panel.
        suptitle : str or None, default="default"
            Figure-level title. ``"default"`` uses :py:meth:`labelmaker`.
        filename : str or Path, optional
            Output file path when ``save=True``. Defaults to ``self.plot_dir / "panels<interval>.png"``.
        show : bool, default=False
            Display the figure interactively.
        save : bool, default=True
            Save the figure to disk.
        close_when_done : bool, optional
            Close the figure after saving/showing. Defaults to ``save and not show``.

        Returns
        -------
        fig : matplotlib.figure.Figure
        axes : list of matplotlib.axes.Axes
        """
        import string

        import matplotlib.pyplot as plt

        if close_when_done is None:
            close_when_done = save and not show
        if interval is None:
            interval = self.interval

        # Normalize 1D or 2D panel specification
        panels_list = list(panels)
        if panels_list and isinstance(panels_list[0], list):
            nrows = len(panels_list)
            ncols = max(len(row) for row in panels_list)
            grid: list[list[Any]] = panels_list
        else:
            nrows = 1
            ncols = len(panels_list)
            grid = [panels_list]

        if figsize is None:
            figsize = (5.6 * ncols, 5.2 * nrows)

        gridspec_kw: dict[str, Any] = {}
        if width_ratios is not None:
            gridspec_kw["width_ratios"] = width_ratios
        elif nrows == 1 and ncols == 2:
            gridspec_kw["width_ratios"] = [1.0, 1.15]
        if height_ratios is not None:
            gridspec_kw["height_ratios"] = height_ratios

        fig, raw_axes = plt.subplots(
            nrows,
            ncols,
            figsize=figsize,
            dpi=dpi,
            gridspec_kw=gridspec_kw or None,
            layout="constrained",
            squeeze=False,
        )

        if suptitle == "default":
            suptitle_text = self.labelmaker(interval=interval, compact=False)
        else:
            suptitle_text = suptitle

        axes_out: list[Axes] = []
        panel_idx = 0
        for r in range(nrows):
            for c in range(ncols):
                ax = raw_axes[r, c]
                if c >= len(grid[r]) or grid[r][c] is None:
                    ax.axis("off")
                    continue
                spec = grid[r][c]
                if callable(spec):
                    spec(self, ax, interval)
                else:
                    if isinstance(spec, tuple) and len(spec) == 2 and isinstance(spec[1], dict):
                        name, pkw = str(spec[0]).strip().lower(), dict(spec[1])
                    else:
                        name, pkw = str(spec).strip().lower(), {}

                    if name in ("hillshade", "map", "counting"):
                        pkw.setdefault("plot_style", "map" if name == "map" else "hillshade")
                        pkw.setdefault("include_counting", name == "counting")
                        if suptitle_text is not None:
                            pkw.setdefault("label", None)
                        self.plot(
                            interval=interval,
                            ax=ax,
                            save=False,
                            show=False,
                            close_when_done=False,
                            **pkw,
                        )
                    elif name in ("csfd", "dsfd", "rplot", "relative", "hartmann", "cumulative", "differential", "sfd"):
                        y_axis = "cumulative" if name == "sfd" else name
                        pkw.setdefault("title", None)
                        self.plot_sfd(
                            y_axis=y_axis,
                            interval=interval,
                            ax=ax,
                            save=False,
                            show=False,
                            close_when_done=False,
                            **pkw,
                        )
                    elif name == "density_vs_time":
                        pkw.setdefault("current_interval", interval)
                        pkw.setdefault("title", None)
                        self.plot_density_vs_time(
                            ax=ax,
                            save=False,
                            show=False,
                            close_when_done=False,
                            **pkw,
                        )
                    elif name == "isochrons":
                        pkw.setdefault("title", None)
                        self.plot_isochrons(
                            ax=ax,
                            save=False,
                            show=False,
                            close_when_done=False,
                            **pkw,
                        )
                    elif name in ("composition", "core", "transect", "age_distribution"):
                        if self.subsurface is None or self.subsurface.composition is None:
                            raise ValueError(f"Panel '{name}' requires subsurface=['composition'] to be enabled.")
                        comp = self.subsurface.composition
                        if name == "composition":
                            mat = pkw.pop("material", None)
                            depth = pkw.pop("depth", 1.0)
                            if mat is not None:
                                var = np.asarray(comp.surface_fraction(mat, depth=depth), dtype=np.float32) * 100.0
                                pkw.setdefault("variable", var)
                                pkw.setdefault("variable_name", f"{mat.capitalize()} Fraction")
                                pkw.setdefault("units", "%")
                                pkw.setdefault("vmin", 0.0)
                                pkw.setdefault("vmax", 100.0)
                            else:
                                pkw.setdefault("variable", comp.surface_albedo(depth=depth))
                                pkw.setdefault("variable_name", "Albedo")
                                pkw.setdefault("cmap", "gray")
                            pkw.setdefault("plot_style", "hillshade")
                            if suptitle_text is not None:
                                pkw.setdefault("label", None)
                            self.plot(
                                interval=interval,
                                ax=ax,
                                save=False,
                                show=False,
                                close_when_done=False,
                                **pkw,
                            )
                        elif name == "core":
                            pkw.setdefault("title", None)
                            comp.plot_core(ax=ax, save=False, show=False, close_when_done=False, **pkw)
                        elif name == "transect":
                            mat = pkw.pop("material", comp.material_names[-1] if comp.material_names else "")
                            pkw.setdefault("title", None)
                            comp.plot_transect(mat, ax=ax, save=False, show=False, close_when_done=False, **pkw)
                        elif name == "age_distribution":
                            mat = pkw.pop("material", "impact glass")
                            pkw.setdefault("title", None)
                            comp.plot_age_distribution(mat, ax=ax, save=False, show=False, close_when_done=False, **pkw)
                    else:
                        raise ValueError(
                            f"Unknown panel shorthand '{name}'. Valid options: 'hillshade', 'map', 'counting', "
                            "'csfd', 'dsfd', 'rplot', 'hartmann', 'density_vs_time', 'isochrons', "
                            "'composition', 'core', 'transect', 'age_distribution', or pass a callable fn(sim, ax, interval)."
                        )

                if panel_labels:
                    lbl_txt = (
                        panel_labels[panel_idx]
                        if isinstance(panel_labels, (list, tuple))
                        else string.ascii_uppercase[panel_idx % 26]
                    )
                    ax.text(
                        0.025,
                        0.975,
                        lbl_txt,
                        transform=ax.transAxes,
                        fontsize=14,
                        fontweight="bold",
                        ha="left",
                        va="top",
                        zorder=500,
                    )
                axes_out.append(ax)
                panel_idx += 1

        if suptitle_text:
            fig.suptitle(suptitle_text, fontsize=12, fontweight="bold")

        if save:
            if filename is None:
                iv_str = f"{interval:06d}" if interval is not None else ""
                filename = self.plot_dir / f"panels{iv_str}.{self.surface.output_image_file_extension}"
            out_path = Path(filename)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            fig.savefig(out_path, dpi=dpi)
        if show:
            plt.show()
        if close_when_done:
            plt.close(fig)

        return fig, axes_out

    def animate(
        self,
        panels: list[Any] = ("hillshade", "csfd"),
        intervals: list[int] | None = None,
        output_file: str | Path | None = None,
        fps: int = 15,
        dpi: int = 150,
        keep_frames: bool = False,
        **panel_kwargs: Any,
    ) -> Path:
        """
        Render a sequence of intervals with :py:meth:`plot_panels` and encode an MP4 animation using ``ffmpeg``.

        Parameters
        ----------
        panels : list of panel specs, default=("hillshade", "csfd")
            Panel specification forwarded to :py:meth:`plot_panels`.
        intervals : list of int, optional
            Intervals to animate. Defaults to all saved surface/counting intervals.
        output_file : str or Path, optional
            Destination ``.mp4`` file. Defaults to ``self.plot_dir / "simulation.mp4"``.
        fps : int, default=15
            Frames per second.
        dpi : int, default=150
            Frame resolution.
        keep_frames : bool, default=False
            Retain individual PNG frame files after encoding.
        **panel_kwargs : Any
            Additional keyword arguments passed to :py:meth:`plot_panels`.

        Returns
        -------
        Path
            Path to the generated MP4 video.
        """
        import shutil
        import subprocess

        if shutil.which("ffmpeg") is None:
            raise RuntimeError("ffmpeg is required for Simulation.animate() but was not found on PATH.")

        if intervals is None:
            obs_ivs, _ = self.counting.get_saved_interval_numbers()
            intervals = list(obs_ivs) if obs_ivs else [self.interval]
        if not intervals:
            raise ValueError("No intervals available to animate.")

        out_path = Path(output_file) if output_file is not None else (self.plot_dir / "simulation.mp4")
        out_path.parent.mkdir(parents=True, exist_ok=True)

        frame_dir = (out_path.parent / f"{out_path.stem}_frames") if keep_frames else Path(tempfile.mkdtemp(prefix="cm_anim_"))
        frame_dir.mkdir(parents=True, exist_ok=True)

        try:
            anim_quiet = bool(panel_kwargs.pop("quiet", self.quiet))
            for idx, iv in enumerate(
                progress_bar(intervals, desc="Rendering animation frames", unit="frame", quiet=anim_quiet)
            ):
                frame_path = frame_dir / f"frame_{idx:06d}.png"
                self.plot_panels(
                    panels=panels,
                    interval=int(iv),
                    filename=frame_path,
                    dpi=dpi,
                    save=True,
                    show=False,
                    close_when_done=True,
                    **panel_kwargs,
                )

            cmd = [
                "ffmpeg",
                "-y",
                "-framerate",
                str(fps),
                "-i",
                str(frame_dir / "frame_%06d.png"),
                "-vf",
                "pad=ceil(iw/2)*2:ceil(ih/2)*2",
                "-c:v",
                "libx264",
                "-pix_fmt",
                "yuv420p",
                str(out_path),
            ]
            subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        finally:
            if not keep_frames:
                shutil.rmtree(frame_dir, ignore_errors=True)

        return out_path
