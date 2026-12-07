"""Interactive 3D PyVista visualization mixin for Simulation."""

from __future__ import annotations

from typing import TYPE_CHECKING, Any

from cratermaker.components.surface.hireslocal import HiResLocalSurface

if TYPE_CHECKING:
    import pyvista


class _SimViewer3DMixin:
    """Interactive 3D viewer methods mixed into :class:`~cratermaker.core.simulation.Simulation`."""

    def show3d(
        self,
        variable: str | Any | None = None,
        **kwargs: Any,
    ):
        """
        Show the component using an interactive 3D plot.

        Valid arguments are those that are passed the engine functions (e.g. arguments to pyvista_plotter(), and plotter.show())

        Parameters
        ----------
        engine : str, optional
            The engine to use for plotting. Currently, only "pyvista" is supported. Default is "pyvista".
        interval : int, optional
            The interval number to plot. Default is None, which saves the current state and plots the current interval of the simulation.
        label : str, optional
            The label to use for the plot. Default is "default", which will use a label based on the current time and elapsed time of the simulation. When "default" is used, additional options for |sim.labelmaker| can be passed as kwargs.
        plotter : pv.Plotter, optional
            An existing PyVista Plotter object to use for the plot. If None, a new Plotter object will be created. Default is None.
        enable_interactive : bool, optional
            If True, the key events for the plotter will be updated to include custom events for navigating between intervals. Default is True.
        variable_name : str | None, optional
            The name of the variable to plot. If the name of the variable is not already stored on the surface mesh, then the `variable` argument must also be passed. Default is None, which will plot the surface with a uniform light grey matte material.
        variable : (n_face) array, optional
            An array of face values that will be used to color the surface mesh. This is required if `variable_name` is not a face variable that is already saved in the uxds dataset. Default is None.
        log_scale : bool, optional
            If True, use a logarithmic (base-10) color scale for scalar values. Press ``g`` during an interactive session to toggle between linear and log scale. Default is False.
        theme : str, optional
            The PyVista plot theme to use. If None, the default PyVista theme will be used. Default is "cratermaker".
        transparent_background : bool, optional
            If True, the background of the plot will be transparent. Default is None, which will use the default background setting for the chosen plot theme.
        superdomain : bool, optional
            If True, show the full surface including the superdomain (|HiResLocalSurface| variants only). If False, show only the local region. Default is False.
        crater_type : Literal["observed", "emplaced", "both"] | list[Crater], optional
            This is only used if enable_interactive is False, in which case it controls which crater data will be plotted. Default is "both".
        crater_color : str or tuple of str, optional
            The color to use for the plots. When used with enable_interactive or when craters is set to "both", this is a tuple where the first element is the color of observed craters and the second is the color of emplaced craters. Default is ("white", "red").
        crater_style : Literal["rings", "points", "impacts", "spheres"], optional
            Only used when enable_interactive is False. Sets the style of the mesh. Options are "rings", which creates polyline circles over the rim of each crater, "points" which creates a small sphere at the center of each crater, and "impacts" which places a point above the floor of the center of the crater and "spheres" which creates spheres with radius equal to the projectile radius at the location of each crater. Default is "rings".
        crater_size_scale_factor : FloatLike, optional
            A factor to scale the size of the craters in "point", "impacts", or "spheres" styles. Default is 1.0.
        local_region_color : str, optional
            The color of the outline of the local region of a |HiResLocalSurface|, drawn when the superdomain is shown and toggled
            by the "o" key. Only used when counting is included (the outline is drawn by the Counting plotter). Default is "cyan".
        **kwargs : Any
            |kwargs|

        """
        if variable is not None:
            if isinstance(variable, str):
                kwargs.setdefault("variable_name", variable)
            else:
                kwargs.setdefault("variable", variable)
        return super().show3d(**kwargs)

    def pyvista_plotter(
        self,
        interval: int | None = None,
        label: str = "default",
        plotter: pyvista.Plotter | None = None,
        enable_interactive: bool = True,
        theme: str | None = "cratermaker",
        transparent_background: bool | None = None,
        include_counting: bool | None = None,
        **kwargs: Any,
    ) -> pyvista.Plotter:
        """
        Create a PyVista plotter for the current state of the surface.

        Parameters
        ----------
        interval : int, optional
            The interval number to plot. Default is None, which saves the current state and plots the current interval of the simulation.
        label : str, optional
            The label to use for the plot. Default is "default", which will use a label based on the current time and elapsed time of the simulation. When "default" is used, additional options for |sim.labelmaker| can be passed as kwargs.
        plotter : pv.Plotter, optional
            An existing PyVista Plotter object to use for the plot. If None, a new Plotter object will be created. Default is None.
        enable_interactive : bool, optional
            If True, the key events for the plotter will be updated to include custom events for navigating between intervals. Default is True.
        variable_name : str | None, optional
            The name of the variable to plot. If the name of the variable is not already stored on the surface mesh, then the `variable` argument must also be passed. Default is None, which will plot the surface with a uniform light grey matte material.
        variable : (n_face) array, optional
            An array of face values that will be used to color the surface mesh. This is required if `variable_name` is not a face variable that is already saved in the uxds dataset. Default is None.
        log_scale : bool, optional
            If True, use a logarithmic (base-10) color scale for scalar values. Press ``g`` during an interactive session to toggle between linear and log scale. Default is False.
        theme : str, optional
            The PyVista plot theme to use. If None, the default PyVista theme will be used. Default is "cratermaker".
        transparent_background : bool, optional
            If True, the background of the plot will be transparent. Default is None, which will use the default background setting for the chosen plot theme.
        superdomain : bool, optional
            If True, show the full surface including the superdomain (|HiResLocalSurface| variants only). If False, show only the local region. Default is False.
        include_counting : bool, optional
            If True, use the Counting version of pyvista_plotter that includes a representation of the craters. If False, use the Surface version of pyvista_plotter. Default is True if the counting attribute is initialized, and False if not.
        crater_type : Literal["observed", "emplaced", "both"] | list[Crater], optional
            This is only used if enable_interactive is False, in which case it controls which crater data will be plotted. Default is "both".
        crater_color : str or tuple of str, optional
            The color to use for the plots. When used with enable_interactive or when craters is set to "both", this is a tuple where the first element is the color of observed craters and the second is the color of emplaced craters. Default is ("white", "red").
        crater_style : Literal["rings", "points", "impacts", "spheres"], optional
            Only used when enable_interactive is False. Sets the style of the mesh. Options are "rings", which creates polyline circles over the rim of each crater, "points" which creates a small sphere at the center of each crater, and "impacts" which places a point above the floor of the center of the crater and "spheres" which creates spheres with radius equal to the projectile radius at the location of each crater. Default is "rings".
        crater_size_scale_factor : FloatLike, optional
            A factor to scale the size of the craters in "point", "impacts", or "spheres" styles. Default is 1.0.
        local_region_color : str, optional
            The color of the outline of the local region of a |HiResLocalSurface|, drawn when the superdomain is shown and toggled
            by the "o" key. Only used when counting is included (the outline is drawn by the Counting plotter). Default is "cyan".
        **kwargs : Any
            |kwargs|

        Returns
        -------
        pyvista.Plotter
            A PyVista Plotter object created by the surface pyvista_plotter method.
        """
        from cratermaker.utils.visualization_utils import toggle_pyvista_actor, update_pyvista_help_message

        class IntervalState:
            def __init__(self, interval: int, saved_intervals: list[int]):
                self._intervals = saved_intervals if saved_intervals else [interval]
                self._pos = self._intervals.index(interval) if interval in self._intervals else len(self._intervals) - 1
                self.step_state = None

            @property
            def interval(self) -> int:
                return self._intervals[self._pos]

            def update(self, forward: bool) -> tuple[int, int] | None:
                old_interval = self.interval
                new_pos = self._pos + 1 if forward else self._pos - 1
                if new_pos < 0 or new_pos >= len(self._intervals):
                    return None
                self._pos = new_pos
                return old_interval, self.interval

        label_spec = label
        compact_flag = kwargs.pop("compact", True)
        text_arg_keys = ["position", "font_size", "color", "font", "shadow", "viewport", "orientation", "font_file", "render"]
        new_plotter = plotter is None
        plot_interval = interval
        if interval is None:
            saved_ivs_check = self.surface.get_saved_interval_numbers()
            saved_list_check = saved_ivs_check[0] if saved_ivs_check and saved_ivs_check[0] else []
            if self.interval not in saved_list_check:
                self.save(**kwargs, skip_actions=True)
            interval = self.interval

        if include_counting is None:
            include_counting = self.counting is not None
        has_counting_data = False
        if include_counting and self.counting is not None:
            c_ivs = self.counting.get_saved_interval_numbers()
            has_counting_data = bool(self.counting.observed) or bool(self.counting.emplaced) or bool(c_ivs and any(c_ivs))

        def update_interval(plotter, istate, forward):
            step = istate.update(forward)
            if step is None:
                return
            old_interval, new_interval = step

            # Fast in-place surface mesh update (reuses VTK PolyData & incremental Rust XOR stepping)
            view = (
                self.surface.local
                if (issubclass(self.surface.__class__, HiResLocalSurface) and not kwargs.get("superdomain", False))
                else self.surface._full()
            )
            if not has_counting_data and self.target.name in plotter.actors:
                istate.step_state = view._update_pyvista_mesh_interval(
                    plotter=plotter,
                    prev_interval=old_interval,
                    new_interval=new_interval,
                    step_state=istate.step_state,
                )
                if label_spec is not None:
                    new_label = (
                        self.labelmaker(interval=new_interval, compact=compact_flag, **kwargs)
                        if label_spec == "default"
                        else label_spec
                    )
                    text_args = {k: kwargs[k] for k in text_arg_keys if k in kwargs}
                    plotter.remove_actor("simulation-label")
                    plotter.add_text(text=new_label, name="simulation-label", **text_args)
                plotter.render()
                return

            plotter.clear_actors()
            plotter = self.pyvista_plotter(
                interval=new_interval,
                plotter=plotter,
                enable_interactive=enable_interactive,
                theme=theme,
                transparent_background=transparent_background,
                include_counting=include_counting,
                label=label_spec,
                compact=compact_flag,
                **kwargs,
            )
            plotter.render()
            return

        if include_counting:
            plotter = self.counting.pyvista_plotter(
                interval=plot_interval,
                plotter=plotter,
                enable_interactive=enable_interactive,
                theme=theme,
                transparent_background=transparent_background,
                **kwargs,
            )
        else:
            plotter = self.surface.pyvista_plotter(
                interval=plot_interval,
                plotter=plotter,
                enable_interactive=enable_interactive,
                theme=theme,
                transparent_background=transparent_background,
                **kwargs,
            )

        if label_spec is not None:
            if label_spec == "default":
                label_text = self.labelmaker(interval=interval, compact=compact_flag, **kwargs)
            else:
                label_text = label_spec
            text_args = {k: kwargs[k] for k in text_arg_keys if k in kwargs}
            label_actor = plotter.add_text(text=label_text, name="simulation-label", **text_args)
            plotter.remove_actor("simulation-label")
            plotter.add_actor(label_actor)
        if new_plotter:
            saved_ivs = self.surface.get_saved_interval_numbers()
            iv_list = saved_ivs[0] if saved_ivs and saved_ivs[0] else list(range(self.interval + 1))
            istate = IntervalState(interval, saved_intervals=iv_list)
        if enable_interactive and new_plotter:
            if label_spec is not None:
                plotter = update_pyvista_help_message(plotter, new_message="l: Show/hide label")
                plotter.add_key_event(
                    "l", lambda plotter=plotter: toggle_pyvista_actor(plotter, plotter.actors["simulation-label"])
                )
            plotter = update_pyvista_help_message(plotter, new_message="Right: Next interval")
            plotter = update_pyvista_help_message(plotter, new_message="Left: Previous interval")
            plotter.add_key_event("Right", lambda plotter=plotter: update_interval(plotter, istate, forward=True))
            plotter.add_key_event("Left", lambda plotter=plotter: update_interval(plotter, istate, forward=False))

        return plotter
