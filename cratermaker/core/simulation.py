import difflib
import inspect
import tempfile
from collections.abc import Callable, Iterator
from pathlib import Path
from typing import Any, Literal
from warnings import warn

import numpy as np
import pyvista
import yaml
from matplotlib.axes import Axes
from numpy.typing import ArrayLike
from tqdm import tqdm

from cratermaker.components.counting import Counting
from cratermaker.components.crater import Crater
from cratermaker.components.morphology import Morphology
from cratermaker.components.production import Production, _protected_zone_mask
from cratermaker.components.projectile import Projectile
from cratermaker.components.scaling import Scaling
from cratermaker.components.surface import Surface
from cratermaker.components.surface.hireslocal import HiResLocalSurface
from cratermaker.components.target import Target
from cratermaker.constants import _COMPONENT_NAMES, _CONFIG_FILE_NAME, _DSTD, FloatLike, PairOfFloats
from cratermaker.core.base import CratermakerBase, _convert_for_yaml
from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import (
    _set_properties,
    _warn_deprecated,
    coerce_length,
    coerce_time,
    format_large_units,
    parameter,
    validate_and_normalize_location,
)


class _DualLoadDescriptor:
    """Allows ``Simulation.load(sim_dir)`` on the class and ``sim.load(interval)`` on instances."""

    def __init__(self, class_loader: Callable, instance_loader: Callable):
        self._class_loader = class_loader
        self._instance_loader = instance_loader

    def __get__(self, obj: Any, objtype: type | None = None):
        if obj is None:
            return self._class_loader.__get__(None, objtype)
        return self._instance_loader.__get__(obj, objtype)


def _collect_valid_kwargs(*objects: Any) -> set[str]:
    """Collect all accepted constructor kwargs and writable properties across a set of objects/classes."""
    valid: set[str] = {
        "sim_dir",
        "simdir",
        "seed",
        "rng_seed",
        "rng",
        "rng_state",
        "overwrite",
        "reset",
        "ask_overwrite",
        "do_counting",
        "quiet",
        "regrid",
        "allow_legacy",
        "grid_level",
        "gridlevel",
        "do_rays",
        "dorays",
        "fe",
        "deg_rb",
        "deg_psi_1",
        "deg_psi_2",
        "deg_delta",
        "deg_kv1",
        "deg_neq1",
        "deg_eta",
        "deg_gamma",
        "deg_beta",
        "deg_kd1",
        "ejecta_soften_factor",
        "ray_nmax",
        "ray_npatt",
        "ray_reduction",
        "ray_p",
        "ray_q",
        "d_over_D_cutoff",
        "Kv1",
        "gamma",
        "resolution",
        "pix",
        "smallest_crater",
        "largest_crater",
        "protected_zones",
        "superdomain_scale_factor",
        "save_observed",
        "save_emplaced",
        "save_actions",
        "target_radius",
        "target_diameter",
        "target_mass",
        "target_material",
        "target_density",
        "target_transition_scale_type",
    }
    seen_classes: set[type] = set()
    for obj in objects:
        if obj is None:
            continue
        cls = obj if isinstance(obj, type) else type(obj)
        for base in cls.__mro__:
            if base is object or base in seen_classes:
                continue
            seen_classes.add(base)
            for fn_name in ("__init__", "maker"):
                fn = base.__dict__.get(fn_name)
                if isinstance(fn, classmethod):
                    fn = fn.__func__
                if fn is not None:
                    try:
                        for name, param in inspect.signature(fn).parameters.items():
                            if name not in ("self", "cls") and param.kind not in (
                                inspect.Parameter.VAR_POSITIONAL,
                                inspect.Parameter.VAR_KEYWORD,
                            ):
                                valid.add(name)
                    except (TypeError, ValueError):
                        pass
            for attr_name, attr_val in base.__dict__.items():
                if isinstance(attr_val, property) and attr_val.fset is not None:
                    valid.add(attr_name)
    return valid


class Simulation(CratermakerBase):
    """
    Creates a simulation of a crater population on a target body. It allows for the generation of craters based on a variety of parameters, including the target body, scaling laws, production functions, and morphology models.

    Parameters
    ----------
    target: Target or str, optional, default "Moon"
        Name target body for the simulation, default is "Moon".
    scaling : Scaling or str, optional
        The projectile->crater size scaling model to use from the components library. The default is "montecarlo".
    production: Production or str, optional
        The production function model to use from the components library that defines the production function used to populate the surface with craters. If none provided,
        then the default will be based on the target body: ``"neukum"`` for the Moon and terrestrial planets (Mercury, Venus, Earth, Mars),
        ``"zahnle"`` (Case A) for outer solar system satellites and KBOs, and ``"powerlaw"`` otherwise.
    morphology : str, optional
        The model used to generate the morphology of the crater. If none provided, then the default is ``"realmoon"`` (with ``dorays=True``).
    projectile : str, optional
        The projectile model to use from the components library, which is used to generate the projectile properties for the simulation, such as velocity and density. The default is ``"asteroids"`` for inner solar system bodies (Mercury, Venus, Earth, Moon, Mars, Phobos, Deimos, Ceres, Vesta) and ``"comets"`` otherwise.
    surface : str, optional
        The name of the surface used for the surface. Default is ``"icosphere"``.
    counting : Counting or str, optional
        The crater counting model to use from the components library. Default is ``"depthcount"``.
    subsurface : Subsurface | str | list[str] | None, optional
        Optional subsurface stratigraphy and material-tracking models (e.g., ``["composition"]``). Default is ``None`` (disabled).
    simdir : str | Path
        |simdir|
    rng : cratermaker.Rng | None
        |rng|
    rng_seed : int, optional
        |rng_seed|
    rng_state : dict, optional
        |rng_state|
    ask_overwrite : bool, optional
        If True, the user will be prompted before overwriting any existing files. Default is True.
    reset : bool, optional
        Flag to indicate whether to reset the simulation or resume from an old simulation. If False, the simulation will attempt to load the previous state from the config file. If None (the default) and a config file exists while `ask_overwrite` is True, the user is prompted to choose, and the default answer resumes the old run. Otherwise None resumes (equivalent to False).
    save_observed : bool, optional
        If True, the counting component will keep track of observable craters during the simulation. If False, the observability of craters on the surface is not evaluated and observed craters are not tracked. Default is True.
    save_emplaced : bool, optional
        If True, any craters large enough to be emplaced onto the surface in each interval are stored.
    save_actions: list[dict[str, dict]], optional
        A dictionary of actions to perform when the save method is called. The keys are the names of the actions and the values are dictionaries of keyword arguments to pass to the corresponding component's save method. For example, if you want to automatically generate a hillshade plot every time the simulation is saved, you can pass `save_actions=[{"plot": {"plot_style": "hillshade", "cmap": "pink", "scalebar": True, "label": "Mars region simulation", "show": True, "save": True}}]`. This will call the surface's save method with the specified keyword arguments every time the simulation is saved. Default is to save a hillshade plot of the surface every time the simulation is saved. Set to None to disable or "default" to use the default save actions.
    smallest_crater : float, optional
        The smallest crater diameter (m) of the production population. It is limited to the size of the smallest face of the
        surface. Default: the smallest face size.
    largest_crater : float, optional
        The largest crater diameter (m) of the production population. It is limited to the diameter of the target body. Default:
        the target's diameter.
    **kwargs : Any
        |kwargs|, including those for component function constructors. Refer to the documentation of each component module for details.
    """

    def __init__(
        self,
        *,  # Enforce keyword-only arguments
        target: Target | str | None = None,
        scaling: Scaling | str | None = None,
        production: Production | str | None = None,
        morphology: Morphology | str | None = None,
        projectile: Projectile | str | None = None,
        surface: Surface | str | None = None,
        counting: Counting | str | None = None,
        subsurface: Any | None = None,
        sim_dir: str | Path | None = None,
        simdir: str | Path | None = None,
        rng: Rng | None = None,
        seed: int | None = None,
        rng_seed: int | None = None,
        rng_state: dict | None = None,
        overwrite: bool = False,
        reset: bool | None = None,
        ask_overwrite: bool | None = None,
        save_observed: bool = True,
        save_emplaced: bool = True,
        save_actions: list[dict[str, dict]] | None | str = None,
        **kwargs: Any,
    ):
        from_load = bool(kwargs.pop("_from_load", False))

        if sim_dir is not None and simdir is not None:
            raise ValueError("Specify only one of 'sim_dir' or 'simdir', not both.")
        elif simdir is not None:
            _warn_deprecated("simdir", "sim_dir", stacklevel=2)
        if sim_dir is not None:
            simdir = sim_dir
        if seed is not None and rng_seed is not None:
            raise ValueError("Specify only one of 'seed' or 'rng_seed', not both.")
        elif rng_seed is not None:
            _warn_deprecated("rng_seed", "seed", stacklevel=2)
        if seed is not None:
            rng_seed = seed
        if reset is not None and not from_load:
            _warn_deprecated("reset", "overwrite=True or Simulation.load(sim_dir)", stacklevel=2)
        if ask_overwrite is not None:
            _warn_deprecated("ask_overwrite", "overwrite=True or Simulation.load(sim_dir)", stacklevel=2)
        else:
            ask_overwrite = False

        # Capture user-supplied extra kwargs for strict typo validation after components are resolved
        user_extra_kwargs = set(kwargs.keys())

        # Normalize standardized snake_case aliases (emitting deprecation warnings for legacy names)
        if "gridlevel" in kwargs:
            if "grid_level" in kwargs:
                raise ValueError("Specify only one of 'grid_level' or 'gridlevel', not both.")
            _warn_deprecated("gridlevel", "grid_level", stacklevel=2)
            kwargs["grid_level"] = kwargs.pop("gridlevel")
        if "dorays" in kwargs:
            if "do_rays" in kwargs:
                raise ValueError("Specify only one of 'do_rays' or 'dorays', not both.")
            _warn_deprecated("dorays", "do_rays", stacklevel=2)
            kwargs["do_rays"] = kwargs.pop("dorays")
        if "pix" in kwargs:
            if "resolution" in kwargs:
                raise ValueError("Specify only one of 'resolution' or 'pix', not both.")
            _warn_deprecated("pix", "resolution", stacklevel=2)
            kwargs["resolution"] = kwargs.pop("pix")

        object.__setattr__(self, "_temp_dir", None)
        object.__setattr__(self, "_target", None)
        object.__setattr__(self, "_scaling", None)
        object.__setattr__(self, "_production", None)
        object.__setattr__(self, "_morphology", None)
        object.__setattr__(self, "_projectile", None)
        object.__setattr__(self, "_surface", None)
        object.__setattr__(self, "_counting", None)
        object.__setattr__(self, "_subsurface", None)
        object.__setattr__(self, "_interval", None)
        object.__setattr__(self, "_elapsed_time", None)
        object.__setattr__(self, "_time", None)
        object.__setattr__(self, "_elapsed_n1", None)
        object.__setattr__(self, "_config_readonly", True)
        object.__setattr__(self, "_is_new", False)
        object.__setattr__(self, "_do_quasimc", None)
        object.__setattr__(self, "_max_crater_diameter_range", None)
        object.__setattr__(self, "_protected_zones", [])

        # If sim_dir is None, CratermakerBase lazily provisions an isolated managed temp directory (leaving CWD clean)
        if simdir is None and reset is None:
            reset = True

        # The production size limits and protected zones can only be applied once the production component and the surface exist (see below)
        smallest_crater = coerce_length(kwargs.pop("smallest_crater", None))
        largest_crater = coerce_length(kwargs.pop("largest_crater", None))
        protected_zones = kwargs.pop("protected_zones", None)

        super().__init__(sim_dir=simdir, rng=rng, seed=rng_seed, rng_state=rng_state, ask_overwrite=ask_overwrite, **kwargs)

        # Added for backwards compatibility
        if "do_counting" in kwargs:
            save_observed = kwargs.pop("do_counting")
            save_emplaced = save_observed

        if overwrite:
            reset = True

        if reset is None:
            if self.config_file.exists():
                if self.ask_overwrite:
                    response = input(
                        "Old run detected. Enter y to reset the simulation and n to resume from the previous state. To disable this message and suppress all prompts about overwriting old files, pass `overwrite=True` or use `Simulation.load()` (y/[N]/a): "
                    )
                    if response.lower() == "a":
                        print("All prompts about overwriting files will be suppressed for this and future runs.")
                        self.ask_overwrite = False
                        reset = True
                    elif response.lower() == "y":
                        print("Resetting simulation.")
                        reset = True
                    else:
                        reset = False
                else:
                    raise FileExistsError(
                        f"Simulation already exists at '{self.simdir}'. "
                        f"Pass overwrite=True to replace it or use Simulation.load('{self.simdir}') to resume."
                    )
            else:
                reset = True
        self.is_new = reset
        object.__setattr__(self, "_config_readonly", not reset)

        if not self.is_new and self.config_file.exists():
            config_file = self.config_file
            object.__setattr__(self, "_config_readonly", True)
            # The saved production size limits, unless new ones are given (applied with them below)
            with Path.open(config_file) as f:
                saved = yaml.safe_load(f) or {}
            smallest_crater = saved.get("smallest_crater") if smallest_crater is None else smallest_crater
            largest_crater = saved.get("largest_crater") if largest_crater is None else largest_crater
            # The state of the random number generator when the simulation was saved, unless a new one is given. It is restored
            # once the components are set up (which draws random numbers), so that the run continues exactly where it stopped.
            saved_rng_state = saved.get("rng_state") if rng_state is None else None
            if isinstance(saved_rng_state, dict) and "bit_generator" in saved_rng_state:
                warn(
                    "The saved rng_state is from the numpy generator Cratermaker used before it moved to Rust; it cannot be "
                    "restored, so the run continues from a new generator (seeded with the saved seed, if any).",
                    stacklevel=2,
                )
                saved_rng_state = None
        else:
            config_file = None
            saved = {}
            saved_rng_state = None

        # Only permit legacy-archive grid loading (bypassing `_id` hash mismatch) when loading
        # an existing simulation from cratermaker.yaml with no changed parameters.
        _runtime_only_keys = {
            "quiet",
            "ask_overwrite",
            "regrid",
            "do_counting",
            "simdir",
            "rng",
            "rng_seed",
            "rng_state",
            "save_actions",
            "save_observed",
            "save_emplaced",
        }
        allow_legacy_grid = False
        if not self.is_new and config_file is not None:
            allow_legacy_grid = True
            passed_components = {
                "target": target,
                "scaling": scaling,
                "production": production,
                "morphology": morphology,
                "projectile": projectile,
                "surface": surface,
                "counting": counting,
            }
            for comp_name, comp_val in passed_components.items():
                if comp_val is not None:
                    saved_val = saved.get(comp_name)
                    if not (isinstance(comp_val, str) and isinstance(saved_val, str) and comp_val.lower() == saved_val.lower()):
                        allow_legacy_grid = False
                        break
            if allow_legacy_grid:
                saved_flat: dict[str, Any] = dict(saved)
                for comp_name in _COMPONENT_NAMES:
                    sub_cfg = saved.get(f"{comp_name}_config")
                    if isinstance(sub_cfg, dict):
                        saved_flat.update(sub_cfg)
                for k, v in kwargs.items():
                    if k in _runtime_only_keys:
                        continue
                    if k not in saved_flat or saved_flat[k] != v:
                        allow_legacy_grid = False
                        break

        config_override = {}
        for component in _COMPONENT_NAMES:
            # Set to true if a local variable from the argument list with the component name is set to something other than None, otherwise false
            config_override[component] = getattr(self, f"_{component}") is not None

        _, unmatched = _set_properties(
            self,
            target=target,
            scaling=scaling,
            production=production,
            morphology=morphology,
            projectile=projectile,
            surface=surface,
            counting=counting,
            config_file=config_file,
            **vars(self.common_args),
        )

        for component in _COMPONENT_NAMES:
            if config_override[component]:
                # If the component is set to something other than None, then remove it from the unmatched dictionary
                unmatched.pop(f"{component}_config", None)

        production_config = unmatched.pop("production_config", {})
        scaling_config = unmatched.pop("scaling_config", {})
        surface_config = unmatched.pop("surface_config", {})
        morphology_config = unmatched.pop("morphology_config", {})
        target_config = unmatched.pop("target_config", {})
        projectile_config = unmatched.pop("projectile_config", {})
        counting_config = unmatched.pop("counting_config", {})
        kwargs.update(unmatched)
        kwargs = {**kwargs, **vars(self.common_args)}

        # Inherit embedded dependencies from any pre-built component instances passed by the caller
        if isinstance(self.morphology, Morphology):
            if surface is None:
                self.surface = self.morphology.surface
            if counting is None:
                self.counting = self.morphology.counting
            if scaling is None:
                self.scaling = self.morphology.scaling
            if production is None and self.morphology.production is not None:
                self.production = self.morphology.production
        if isinstance(self.counting, Counting):
            if surface is None:
                self.surface = self.counting.surface
            if morphology is None and self.counting.morphology is not None:
                self.morphology = self.counting.morphology
        if isinstance(self.scaling, Scaling):
            if projectile is None:
                self.projectile = self.scaling.projectile
            if target is None:
                self.target = self.scaling.target
        if target is None:
            for comp in (self.surface, self.projectile, self.production):
                if isinstance(comp, (Surface, Projectile, Production)) and comp.target is not None:
                    self.target = comp.target
                    break

        target_config = {**target_config, **kwargs}
        self.target = Target.maker(self.target, **target_config)

        production_config = {**production_config, **kwargs}
        self.production = Production.maker(self.production, target=self.target, **production_config)

        projectile_config = {**projectile_config, **kwargs}
        self.projectile = Projectile.maker(self.projectile, target=self.target, **projectile_config)

        scaling_config = {**scaling_config, **kwargs}
        self.scaling = Scaling.maker(
            self.scaling,
            target=self.target,
            projectile=self.projectile,
            **scaling_config,
        )

        # For surface types that use dem files for input, be sure not to let the input pix value override the one that is already set.
        if "dem_file_list" in surface_config and "pix" in surface_config:
            kwargs.pop("pix", None)
            kwargs.pop("resolution", None)
        if "grid_level" in kwargs:
            surface_config.pop("gridlevel", None)
        if "resolution" in kwargs:
            surface_config.pop("pix", None)
        if "do_rays" in kwargs:
            morphology_config.pop("dorays", None)
        surface_config = {
            **surface_config,
            **kwargs,
        }
        if "superdomain_scale_factor" not in surface_config:
            surface_config["superdomain_scale_factor"] = (
                None  # This will trigger setting of the superdomain after the Morphology and Scaling models are set
            )
        self.surface = Surface.maker(
            self.surface,
            target=self.target,
            reset=self.is_new,
            allow_legacy=allow_legacy_grid,
            **surface_config,
        )
        # If the surface had to be regridded, then we will need to reset the simulation. HiResLocal surfaces are deferred, so won't have the flag set
        if self.surface.is_new is not None:
            self.is_new = self.surface.is_new

        # In order to read in old Counting data, we need a Morphology model. But Morphology needs Counting, so we initialize a temporary Counting model without any old data in it, using reset=True, then build it again after Morphology is created if necessary
        counting_config = {**counting_config, **kwargs}
        self.counting = Counting.maker(
            self.counting,
            surface=self.surface,
            reset=True,
            **counting_config,
        )

        morphology_config = {**morphology_config, **kwargs, "save_observed": save_observed, "save_emplaced": save_emplaced}
        self.morphology = Morphology.maker(
            self.morphology,
            surface=self.surface,
            production=self.production,
            counting=self.counting,
            scaling=self.scaling,
            **morphology_config,
        )

        # If this is a variant of the HiResLocalSurface we need to check to see if it has a grid yet.
        # This is because when creating a new Surface object of this type, the grid generation is deferred until the Scaling and Morphology objects are initialized in order to set the superdomain properly.
        if issubclass(self.surface.__class__, HiResLocalSurface) and self.surface.uxgrid is None:
            self.surface.set_superdomain(
                morphology=self.morphology,
                reset=self.is_new,
                allow_legacy=allow_legacy_grid,
                **surface_config,
            )
            # The surface should now hav its is_new attribute set and will be set to True if it had to be regridded
            self.is_new = self.surface.is_new

        if not self.is_new and self.counting is not None:
            self.counting.load(interval=-1)

        if subsurface is not None or (not self.is_new and "subsurface_composition" in self.surface.ragged):
            from cratermaker.components.subsurface import Subsurface

            sub_spec = subsurface if subsurface is not None else ["composition"]
            object.__setattr__(
                self,
                "_subsurface",
                Subsurface.maker(sub_spec, surface=self.surface, reset=self.is_new, **vars(self.common_args)),
            )

        self._max_crater_diameter_range = (min(self.surface.face_size), self.target.diameter)
        self.smallest_crater = max(self.smallest_crater, self._max_crater_diameter_range[0])
        self.largest_crater = min(self.largest_crater, self._max_crater_diameter_range[1])
        if smallest_crater is not None:
            self.smallest_crater = smallest_crater
        if largest_crater is not None:
            self.largest_crater = largest_crater
        if protected_zones is not None:
            self.protected_zones = protected_zones
        if self.production._Crater is None:
            self.production._Crater = self.Crater
            if self.production.quasimc_craters is not None:
                # Trigger a reprocessing to get the craters into the updated Crater class
                self.quasimc_craters = self.quasimc_craters

        if self.is_new:
            object.__setattr__(self, "_config_readonly", False)
            # The Surface has already had its reset method called.
            skip_components = ["surface"]
            self.reset(skip_component=skip_components)

        self.save_actions = save_actions

        if saved_rng_state is not None:
            self.rng_state = saved_rng_state

        # Validate user-supplied extra kwargs against all resolved components to catch typos
        if user_extra_kwargs:
            valid_kwargs = _collect_valid_kwargs(
                self,
                self.target,
                self.production,
                self.projectile,
                self.scaling,
                self.surface,
                self.counting,
                self.morphology,
                self._subsurface,
                self.Crater,
            )
            unknown = sorted(user_extra_kwargs - valid_kwargs)
            if unknown:
                self.close()
                hints = []
                for key in unknown:
                    matches = difflib.get_close_matches(key, valid_kwargs, n=3, cutoff=0.6)
                    if matches:
                        hints.append(f"'{key}' (did you mean {', '.join(repr(m) for m in matches)}?)")
                    else:
                        hints.append(f"'{key}'")
                raise TypeError(f"Simulation() got unexpected keyword argument(s): {', '.join(hints)}")

        self.to_config()

        return

    def close(self) -> None:
        """Close any open storage handles and clean up the temporary directory if ``sim_dir=None``."""
        if self._surface is not None:
            if getattr(self._surface, "_zarr_store", None) is not None:
                self._surface._zarr_store = None
        if self._counting is not None:
            if getattr(self._counting, "_counting_store", None) is not None:
                self._counting._counting_store = None
        tmp = getattr(self, "_temp_dir", None)
        if tmp is not None:
            if callable(tmp):
                tmp()
            else:
                tmp.cleanup()
            object.__setattr__(self, "_temp_dir", None)

    def __enter__(self) -> "Simulation":
        return self

    def __exit__(self, exc_type: Any, exc_val: Any, exc_tb: Any) -> None:
        self.close()

    def __str__(self) -> str:
        """
        Returns a string representation of the Simulation object.
        """
        str_repr = "\n<Simulation>\n"
        str_repr += f"simdir      : {str(self.simdir)}\n\n"
        str_repr += "<Current state>\n"
        str_repr += f"Interval : {self.interval}\n"
        if self.time is not None:
            str_repr += (
                f"Current time : {format_large_units(self.time, quantity='time')} before present\n"
                f"Elapsed time: {format_large_units(self.elapsed_time, quantity='time')}\n"
                f"Elapsed N(1) : {self.elapsed_n1} # per 10⁶ km²\n"
            )
        str_repr += "\n<Components>\n"
        str_repr += (
            f"Target: {self.target}\n"
            f"Surface: {self.surface}\n"
            f"Morphology: {self.morphology}\n"
            f"Production: {self.production}\n"
            f"Projectile: {self.projectile}\n"
            f"Scaling: {self.scaling}\n"
            f"Counting: {self.counting}\n"
        )
        return str_repr

    def __repr__(self) -> str:
        config = self.to_config(save_to_file=False)
        txt = f"{self.__class__.__name__}("
        for k, v in config.items():
            if isinstance(v, str):
                v = f"'{v}'"
            txt += f"\n    {k}={v},"
        txt += "\n)"
        return txt

    def __setattr__(self, name, value):
        super().__setattr__(name, value)
        if name not in self._user_defined:
            return
        # Avoid recursive calls during initialization or early access
        if (
            not self._config_readonly
            and hasattr(self, "to_config")
            and callable(getattr(self, "to_config", None))
            and _convert_for_yaml(value) is not None
        ):
            self.to_config()

    def _validate_run_args(
        self,
        time_start: FloatLike | None = None,
        time_end: FloatLike | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        time_interval: FloatLike | None = None,
        ninterval: int | None = None,
        **kwargs: Any,
    ) -> dict:
        """
        Validate all the input arguments to the sample method. This function will raise a ValueError if any of the arguments are invalid.

        Parameters
        ----------
        kwargs : Any
            A dictionary of all the arguments passed to the run method, including age, time_start, time_end, diameter_number, time_interval, ninterval, and any additional arguments passed through **kwargs.

        Returns
        -------
        A dict containing all arguments listed in Parameters above, as well as `is_time_interval`, which is a boolean flag indicating
        whether or not the simulation is being run in equal age intervals or equal number intervals.

        Raises
        ------
        ValueError
            If any of the following conditions are met:
            - Neither the age nore the diameter_number argument is provided.
            - Both the age and diameter_number arguments are provided.
            - Both the age and either time_start or time_end arguments are provided.
            - Both the time_start and diameter_number arguments are provided.
            - The age, time_start, or time_end arguments are provided but are not a scalar.
            - The time_interval is provided but is not a positive scalar.
            - The time_interval provided is greater than age or time_start - time_end
            - The diameter_number argument is not a pair of values, or any of them are less than 0
            - The time_interval and nintervaql arguments are both provided.
            - The ninterval is provided but is not an integer or is less than 1.
        """
        # Determine whether we are going to do equal time intervals or equal number intervals
        diameter_number = kwargs.pop("diameter_number", None)
        diameter_number_end = kwargs.pop("diameter_number_end", None)
        age = kwargs.pop("age", None)

        if age is not None:
            if time_start is not None or time_end is not None:
                raise ValueError("Cannot specify both age and time_start or time_end")
            if diameter_number is not None:
                raise ValueError("Cannot specify both age and diameter_number")
            if N_D is not None:
                raise ValueError("Cannot specify both age and N_D")
            if not np.isscalar(age):
                raise ValueError("age must be a scalar value")
            # as age is just a convenience variable, we replace it with time_start = age and time_end = 0
            time_start = age
            time_end = 0.0
            del age
        if time_start is not None:
            if time_end is None:
                time_end = 0.0
            if diameter_number is not None:
                raise ValueError("Cannot specify both time_start and diameter_number")
            if N_D is not None:
                raise ValueError("Cannot specify both time_start and N_D")
            if not np.isscalar(time_start):
                raise ValueError("time_start must be a scalar value")
            if not np.isscalar(time_end):
                raise ValueError("time_end must be a scalar value")
        elif time_end is not None:
            if self._time is None:
                raise ValueError("time_end cannot be used without time_start")
            time_start = self.time
        elif N_D is not None:
            if diameter_number is not None or diameter_number_end is not None:
                raise ValueError("Cannot specify both N_D and diameter_number")
            if not isinstance(N_D, (list, tuple, ArrayLike)) or len(N_D) != 2:
                raise ValueError("N_D must be a pair of values (diameter, number)")
            if N_D_end is None:
                N_D_end = (N_D[0], 0.0)
            elif not isinstance(N_D_end, (list, tuple, ArrayLike)) or len(N_D_end) != 2:
                raise ValueError("N_D_end must be a pair of values (diameter, number)")

            diameter_number = (
                N_D[0] * self.production.D_conversion_factor,
                self.surface.area * N_D[1] / self.production.N_conversion_factor,
            )
            diameter_number_end = (
                N_D_end[0] * self.production.D_conversion_factor,
                self.surface.area * N_D_end[1] / self.production.N_conversion_factor,
            )
        elif N_D_end is not None:
            raise ValueError("N_D_end cannot be used without N_D")
        elif diameter_number is None:
            raise ValueError("Must provide one of age, time_start, or N_D")

        if ninterval is not None:
            if not isinstance(ninterval, int):
                raise TypeError("ninterval must be an integer")
            if ninterval < 1:
                raise ValueError("ninterval must be greater than zero")
            if time_interval is not None:
                raise ValueError("Cannot specify both ninterval and time_interval")
        elif time_interval is None:
            ninterval = 1

        is_time_interval = time_interval is not None

        # Validate arguments using the production function validator first, which will convert time-based values to diameter_number-based ones
        kwargs["area"] = self.surface.area
        kwargs["time_start"] = time_start
        kwargs["time_end"] = time_end
        kwargs["diameter_number"] = diameter_number
        kwargs["diameter_number_end"] = diameter_number_end
        kwargs["ninterval"] = ninterval
        kwargs["time_interval"] = time_interval
        kwargs = self.production._validate_sample_args(**kwargs)

        if is_time_interval:
            if time_interval is None:
                if ninterval is None:
                    ninterval = 1
                time_interval = (time_start - time_end) / ninterval
            else:
                if time_interval > time_start - time_end:
                    raise ValueError("time_interval must be less than age or time_start - time_end")
                elif time_interval <= 0:
                    raise ValueError("time_interval must be greater than zero")
                ninterval = int(np.ceil((time_start - time_end) / time_interval))

            kwargs["time_interval"] = time_interval
            kwargs["ninterval"] = ninterval
        else:
            diameter_number = kwargs.get("diameter_number", None)
            diameter_number_end = kwargs.get("diameter_number_end", None)
            if diameter_number is None:
                raise ValueError("Something went wrong! diameter_number should be set by self.production_validate_sample_args")
            if diameter_number_end is None:
                raise ValueError("Something went wrong! diameter_number_end should be set by self.production_validate_sample_args")
            if ninterval is None:
                ninterval = 1
            diameter_number_interval = (
                diameter_number[0],
                (diameter_number[1] - diameter_number_end[1]) / ninterval,
            )
            kwargs["diameter_number_interval"] = diameter_number_interval
            kwargs["ninterval"] = ninterval

        kwargs["is_time_interval"] = is_time_interval

        # Remove unecessary arguments that came out of the production._validate_sample_args method
        kwargs.pop("diameter_range")
        kwargs.pop("area")
        kwargs.pop("compute_time")

        return kwargs

    def iter_run(
        self,
        age: FloatLike | None = None,
        time_start: FloatLike | None = None,
        time_end: FloatLike | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        time_interval: FloatLike | None = None,
        n_intervals: int | None = None,
        ninterval: int | None = None,
        **kwargs: Any,
    ) -> Iterator[int]:
        """
        Generator variant of :py:meth:`run` that yields each completed interval number.

        Allows per-interval analysis in a standard Python ``for`` loop without needing ``save_actions``:

        .. code-block:: python

            for step in sim.iter_run(age=3700, n_intervals=5):
                print(f"Interval {step}: t={sim.time:.1f} Myr, observed={sim.n_observed}")
        """
        if n_intervals is not None and ninterval is not None:
            raise ValueError("Specify only one of 'n_intervals' or 'ninterval', not both.")
        elif ninterval is not None:
            _warn_deprecated("ninterval", "n_intervals", stacklevel=2)
        if n_intervals is not None:
            ninterval = n_intervals

        age = coerce_time(age)
        time_start = coerce_time(time_start)
        time_end = coerce_time(time_end)
        time_interval = coerce_time(time_interval)

        arguments = {
            "age": age,
            "time_start": time_start,
            "time_end": time_end,
            "time_interval": time_interval,
            "N_D": N_D,
            "N_D_end": N_D_end,
            "ninterval": ninterval,
            **kwargs,
        }

        arguments = self._validate_run_args(**arguments)
        time_start = arguments.pop("time_start", None)
        time_end = arguments.pop("time_end", None)
        time_interval = arguments.pop("time_interval", None)
        diameter_number = arguments.pop("diameter_number", None)
        diameter_number_interval = arguments.pop("diameter_number_interval", None)
        ninterval = arguments.pop("ninterval", None)
        is_time_interval = arguments.pop("is_time_interval", None)
        validate_inputs = kwargs.pop("validate_inputs", False)
        if ninterval == 1:
            is_time_interval = True
            time_interval = time_start - time_end

        if not is_time_interval:
            diameter_number_density_start = (
                diameter_number[0],
                diameter_number[1] / self.surface.area,
            )
            time_start = self.production.age_from_D_N(*diameter_number_density_start, validate_inputs=validate_inputs)

        # If this is a fresh run, we need to set the value of the current time based on the requested starting condition.
        if self._time is None:
            self.time = time_start
            self._interval = 0

        # If this is a restarted run, we need to distinguish between a true restart and a continuation with different parameters
        if time_start < self.time:
            raise RuntimeError(
                "Starting time cannot be later than the current time. Choose a starting time value equal to or larger than the current time, or reset this simulation."
            )
        initial_interval = self.interval

        if self.is_new:
            self.save(**kwargs)

        with tqdm(
            total=ninterval,
            initial=initial_interval,
            unit="interval",
            position=3,
            leave=True,
        ) as pbar:
            for i in range(initial_interval, ninterval):
                self.counting._emplaced = []
                if is_time_interval:
                    time = max(time_start - i * time_interval, 0.0)
                    current_time_end = max(time_start - (i + 1) * time_interval, 0.0)
                    if current_time_end < time_end:
                        current_time_end = time_end
                    time_str = format_large_units(time, quantity="time")
                    elapsed_str = format_large_units(self.elapsed_time, quantity="time")
                    pbar.set_description(f"Current: {time_str} bp; Elapsed: {elapsed_str}")
                    self.populate(time_start=time, time_end=current_time_end, **kwargs)
                else:
                    current_diameter_number = (
                        diameter_number[0],
                        max(diameter_number[1] - i * diameter_number_interval[1], 0.0),
                    )
                    current_diameter_number_end = (
                        diameter_number[0],
                        max(diameter_number[1] - (i + 1) * diameter_number_interval[1], 0.0),
                    )
                    self.populate(
                        diameter_number=current_diameter_number,
                        diameter_number_end=current_diameter_number_end,
                        **kwargs,
                    )
                    current_diameter_number_density = (
                        current_diameter_number[0],
                        current_diameter_number[1] / self.surface.area,
                    )
                    time = self.production.age_from_D_N(*current_diameter_number_density, validate_inputs=validate_inputs)
                    if current_diameter_number_end[1] > 0:
                        current_diameter_number_density_end = (
                            current_diameter_number_end[0],
                            current_diameter_number_end[1] / self.surface.area,
                        )

                        current_time_end = self.production.age_from_D_N(
                            *current_diameter_number_density_end,
                            validate_inputs=validate_inputs,
                        )
                    else:
                        current_time_end = 0.0
                    if current_time_end < 0.0:
                        current_time_end = 0.0
                    time_interval = time - current_time_end
                self.elapsed_time += time_interval
                self.elapsed_n1 += (
                    self.production.function(
                        diameter=_DSTD,
                        time_start=time,
                        time_end=current_time_end,
                        validate_inputs=validate_inputs,
                    ).item()
                    * self.production.N_conversion_factor
                )
                self.time = current_time_end
                self.interval += 1
                self.save(**kwargs)
                pbar.update(1)
                yield self.interval

    def run(
        self,
        age: FloatLike | None = None,
        time_start: FloatLike | None = None,
        time_end: FloatLike | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        time_interval: FloatLike | None = None,
        n_intervals: int | None = None,
        ninterval: int | None = None,
        on_interval: Callable[["Simulation"], Any] | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Run the simulation over a specified interval using the current production function.

        Parameters
        ----------
        age : FloatLike or astropy.units.Quantity, optional
            Start age in My (or ``Quantity``) relative to the present.
        time_start : FloatLike or astropy.units.Quantity, optional
            Starting time in My (or ``Quantity``) relative to the present.
        time_end : FloatLike or astropy.units.Quantity, optional
            Ending time in My (or ``Quantity``) relative to the present. Default is 0.
        N_D : PairOfFloats, optional
            Starting ``(D, N)`` cumulative number density pair.
        N_D_end : PairOfFloats, optional
            Ending ``(D, N)`` cumulative number density pair.
        time_interval : FloatLike or astropy.units.Quantity, optional
            Interval in My (or ``Quantity``) for outputting intermediate results.
        n_intervals : int, optional
            Number of output intervals (alias: ``ninterval``).
        on_interval : Callable[[Simulation], Any], optional
            Optional callback invoked with ``self`` after each interval completes.
        **kwargs : Any
            |kwargs|
        """
        for _step in self.iter_run(
            age=age,
            time_start=time_start,
            time_end=time_end,
            N_D=N_D,
            N_D_end=N_D_end,
            time_interval=time_interval,
            n_intervals=n_intervals,
            ninterval=ninterval,
            **kwargs,
        ):
            if on_interval is not None:
                on_interval(self)
        return

    def populate(
        self,
        age: FloatLike | None = None,
        time_start: FloatLike | None = None,
        time_end: FloatLike | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        diameter_number: PairOfFloats | None = None,
        diameter_number_end: PairOfFloats | None = None,
        emplace: bool = True,
        **kwargs: Any,
    ) -> list[Crater]:
        """
        Populate the surface with craters over a specified interval using the current production function.

        Parameters
        ----------
        age : FloatLike, optional
            Age in the past in units of My relative to the present, which is used compute the cumulative SFD.
        time_start : FloatLike, optional
            An alternative to `age` that specifies the starting time in My relative to the present for the simulation, used to compute the starting point of the production function. This is used in conjunction with `time_end` in order to allow for simulations that span a range of time rather than being of a specific age. Default is None, which requires either `age` or `diameter_number`
        time_end : FloatLike, optional
            The ending time in My relative to the present for the simulation, used to compute the ending point of the production function. Default is 0 (present day).
        N_D : PairOfFloats, optional
            A pair of numbers, (D, N), representing the starting cumulative number density N above a given diameter D using the N(D) convention. By default, D is in units of km and N is in number of craters per 10⁶ km². The N value conversion factor can be set using :py:attr:`~cratermaker.components.production.Production.N_conversion_factor`. For example (20, 1000) is interpreted as N(20) = 1000, which is number of craters larger than 20 km per 10⁶ km². If provided, the function will convert this value to a corresponding age and use the production function for a given age.
        N_D_end : PairOfFloats, optional
            A pair of numbers, (D, N), representing the ending cumulative number density N above a given diameter D using the N(D) convention. By default, D is in units of km and N is in number of craters per 10⁶ km². The N value conversion factor can be set using :py:attr:`~cratermaker.components.production.Production.N_conversion_factor`. For example (20, 1000) is interpreted as N(20) = 1000, which is number of craters larger than 20 km per 10⁶ km². If provided, the function will convert this value to a corresponding age and use the production function for a given age.
        diameter_number : PairOfFloats, optional
            A pair of numbers, (diameter, number), representing the diameter and total number of craters larger than that diameter, where diameter is in units of m and n is in number of craters. If provided, the function will convert this value to a corresponding age and use the production function for a given age.
        diameter_number_end : PairOfFloats, optional
            A pair of numbers, (diameter, number), representing the diameter and total number of craters in the production function at the end, where diameter is in units of m and n is in number of craters.  If provided, the function will convert this value to a corresponding age and use the production function for a given age.
        emplace : bool, optional
            If True, emplace the craters after generation. If False, the list of craters is generated and returned, but the craters are not emplaced onto the Surface.

        Returns
        -------
        list[Crater]
            A list of the Crater objects that were emplaced. Returns an empty list if no craters were emplaced.
        """
        if not hasattr(self, "production"):
            raise RuntimeError("No production function defined for this simulation")
        elif not hasattr(self.production, "generator_type"):
            raise RuntimeError("The production function is not properly defined. Missing 'generator_type' attribute")
        elif self.production.generator_type not in ["crater", "projectile"]:
            raise RuntimeError(f"Invalid production function type {self.production.generator_type}")

        arguments = {
            "age": coerce_time(age),
            "time_start": coerce_time(time_start),
            "time_end": coerce_time(time_end),
            "N_D": N_D,
            "N_D_end": N_D_end,
            "diameter_number": diameter_number,
            "diameter_number_end": diameter_number_end,
            **kwargs,
        }

        # This will convert any time-based arguments into diameter_number
        arguments = self._validate_run_args(**arguments)

        del age
        time_start = arguments.pop("time_start", None)
        time_end = arguments.pop("time_end", None)
        diameter_number = arguments.pop("diameter_number", None)
        diameter_number_end = arguments.pop("diameter_number_end", None)

        from_projectile = self.production.generator_type == "projectile"
        diam_key = "projectile_diameter" if from_projectile else "diameter"
        if from_projectile:
            diam_max = self.largest_projectile
            diam_min = self.smallest_projectile
        else:
            diam_max = self.largest_crater
            diam_min = self.smallest_crater

        # Loop over each face in the mesh to build up a population of craters in this interval. This is done because faces may
        # not all have the same surface area, the range of crater sizes that can be formed on each face may be different.
        impact_diameters = []
        impact_times = []
        impact_locations = []

        # Process each bin
        for i, face_indices in enumerate(self.surface.face_bin_indices):
            # Weight each face's area by the relative production rate at its location. The weighted area sets both the expected
            # number of craters in the bin and the probability that any given face is hit.
            weight = self.production.spatial_weight(
                self.surface.face_lon[face_indices], self.surface.face_lat[face_indices], **kwargs
            )
            weighted_face_area = self.surface.face_area[face_indices] * weight
            total_bin_area = weighted_face_area.sum()
            if total_bin_area <= 0.0:
                continue
            area_ratio = total_bin_area / self.surface.area
            smallest_crater = self.surface.face_bin_min_sizes[i]

            if from_projectile:
                smallest_projectile = self._get_diameter_limit("smallest", crater_diameter=smallest_crater)
                bin_diam_min = max(smallest_projectile, diam_min)
            else:
                bin_diam_min = max(smallest_crater, diam_min)

            if bin_diam_min >= diam_max:
                continue

            diameter_number_local = (diameter_number[0], diameter_number[1] * area_ratio) if diameter_number is not None else None

            if diameter_number_end is not None:
                diameter_number_end_local = (
                    diameter_number_end[0],
                    diameter_number_end[1] * area_ratio,
                )
            else:
                diameter_number_end_local = None

            diameters, times = self.production.sample(
                diameter_number=diameter_number_local,
                diameter_number_end=diameter_number_end_local,
                diameter_range=(bin_diam_min, diam_max),
                area=total_bin_area,
                **kwargs,
            )
            if diameters.size > 0:
                impact_diameters.extend(diameters.tolist())
                impact_times.extend(times.tolist())

                # Get the relative probability of impact onto any particular face then get the locations of the impacts
                p = weighted_face_area / total_bin_area
                face_indices = self.rng.choice(face_indices, size=diameters.shape, p=p)
                locations = self.surface.get_random_location_on_face(face_indices)
                impact_locations.extend(np.array(locations).T.tolist())

        # Filter stochastic Monte Carlo impacts against any active protected zones before merging quasimc craters
        craterlist = []
        if len(impact_diameters) > 0:
            impact_diameters = np.asarray(impact_diameters)
            impact_times = np.asarray(impact_times)
            impact_locations = np.array(impact_locations)
            if self._protected_zones and not from_projectile:
                blocked = _protected_zone_mask(
                    diameters=impact_diameters,
                    locations=impact_locations,
                    times=impact_times,
                    protected_zones=self._protected_zones,
                    body_radius=float(self.surface.radius),
                )
                keep = ~blocked
                impact_diameters = impact_diameters[keep]
                impact_times = impact_times[keep]
                impact_locations = impact_locations[keep]
            for diameter, location, time in tqdm(
                zip(impact_diameters, impact_locations, impact_times, strict=False),
                total=len(impact_diameters),
                desc="Generating crater population",
                unit="crater",
                position=0,
                leave=False,
            ):
                diam_arg = {diam_key: diameter}
                craterlist.append(
                    self.Crater.maker(
                        location=location,
                        time=time,
                        **diam_arg,
                        **vars(self.common_args),
                        **kwargs,
                    )
                )
            if self._protected_zones and from_projectile and len(craterlist) > 0:
                blocked = _protected_zone_mask(
                    diameters=[c.diameter for c in craterlist],
                    locations=[c.location for c in craterlist],
                    times=[c.time for c in craterlist],
                    protected_zones=self._protected_zones,
                    body_radius=float(self.surface.radius),
                )
                craterlist = [c for c, flag in zip(craterlist, blocked, strict=True) if not flag]
        craterlist.sort(key=lambda c: c.time, reverse=True)
        if self.do_quasimc:
            if time_start is None:
                N_D = (
                    diameter_number[0] / self.production.D_conversion_factor,
                    diameter_number[1] * self.production.N_conversion_factor / self.surface.area,
                )
            else:
                N_D = None
            if time_end is None:
                N_D_end = (
                    diameter_number_end[0] / self.production.D_conversion_factor,
                    diameter_number_end[1] * self.production.N_conversion_factor / self.surface.area,
                )
            else:
                N_D_end = None
            craterlist = self.production.quasimc_merge(
                craterlist,
                time_start=time_start,
                time_end=time_end,
                N_D=N_D,
                N_D_end=N_D_end,
                protected_zones=self._protected_zones,
                surface=self.surface,
                **kwargs,
            )
        sub_t_start = float(time_start) if time_start is not None else None
        sub_t_end = float(time_end) if time_end is not None else None
        if sub_t_start is None and diameter_number is not None and self.surface.area > 0:
            sub_t_start = float(
                self.production.age_from_D_N(
                    diameter_number[0],
                    diameter_number[1] / self.surface.area,
                    validate_inputs=False,
                )
            )
        if sub_t_end is None and diameter_number_end is not None and self.surface.area > 0:
            if diameter_number_end[1] > 0:
                sub_t_end = max(
                    float(
                        self.production.age_from_D_N(
                            diameter_number_end[0],
                            diameter_number_end[1] / self.surface.area,
                            validate_inputs=False,
                        )
                    ),
                    0.0,
                )
            else:
                sub_t_end = 0.0

        if len(craterlist) > 0:
            if emplace:
                return self.emplace(
                    craterlist,
                    subpixel_time_start=sub_t_start,
                    subpixel_time_end=sub_t_end,
                    **kwargs,
                )
            else:
                return craterlist
        else:
            if (
                emplace
                and self.morphology.do_subpixel_degradation
                and sub_t_start is not None
                and sub_t_end is not None
                and sub_t_start > sub_t_end
            ):
                self.morphology.compute_subpixel_degradation(
                    time_start=sub_t_start, time_end=sub_t_end, **kwargs
                )
                self.morphology.apply_subpixel_degradation(**kwargs)
            return []

    def emplace(self, craters: list[Crater] | Crater | None = None, **kwargs: Any) -> list[Crater]:
        """
        Emplace one or more craters in the simulation.

        This method orchestrates the creation and placement of a crater in the
        simulation. It can create a crater directly or based on the characteristics
        of a projectile.

        Parameters
        ----------
        craters : Crater or list of Crater objects, optional
            The Crater object(s) to be emplaced. If provided, this will be used directly. Otherwise, a single crat er will be generated based on the keyword arguments.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        list[Crater]
            A list of the Crater objects that were emplaced in the simulation. Returns an empty list if no craters were emplaced.

        Notes
        -----
        The keyword arguments provided are passed down to :py:meth:`Crater.maker`.  Refer to its documentation for a detailed description of valid keyword arguments.

        Examples
        --------
        .. code-block:: python

            from cratermaker import Simulation, Crater

            sim = Simulation()

            # Create a crater with specific diameter
            sim.emplace(diameter=10.0e3)

            # Create a crater based on a projectile with given mass and projectile_velocity
            sim.emplace(projectile_mass=1e15, projectile_velocity=20e3)

            # Create a crater with a specific transient diameter and location
            sim.emplace(transient_diameter=50e3, location=(43.43, -86.92))

            # Create multiple craters
            craters = [Crater.maker(diameter=20.0e3), Crater.maker(diameter=20.0e3)]
            sim.emplace(craters)

        """
        self.is_new = False
        for length_key in (
            "diameter",
            "radius",
            "semimajor_axis",
            "semiminor_axis",
            "transient_diameter",
            "transient_radius",
            "projectile_diameter",
            "projectile_radius",
        ):
            if length_key in kwargs:
                kwargs[length_key] = coerce_length(kwargs[length_key])
        if "time" in kwargs:
            kwargs["time"] = coerce_time(kwargs["time"])
        return self.morphology.emplace(craters=craters, **kwargs)

    def save(self, **kwargs: Any) -> None:
        """
        Save the current simulation state to a file.

        Parameters
        ----------
        **kwargs : Any
            Additional keyword argumments to pass to the component save methods.
        """
        save_args = {"interval": self.interval, "time_variables": self.time_variables, **kwargs}
        if self._subsurface is not None:
            self._subsurface.sync_to_surface()
        self.surface.save(**save_args)

        self.counting.save(**save_args)

        self.to_config(**kwargs)
        super().save(interval=self.interval, **kwargs)

        return

    @classmethod
    def _load_from_dir(cls, sim_dir: str | Path, **kwargs: Any) -> "Simulation":
        """Load and resume an existing simulation from ``sim_dir``."""
        sim_path = Path(sim_dir)
        config_path = sim_path / _CONFIG_FILE_NAME
        if not config_path.exists():
            raise FileNotFoundError(f"No simulation found at '{sim_dir}' (missing '{_CONFIG_FILE_NAME}').")
        return cls(sim_dir=sim_path, reset=False, _from_load=True, **kwargs)

    def _load_interval(self, interval: int, save_current_interval: bool = True, **kwargs: Any) -> None:
        """
        Loads data from an old interval.

        Parameters
        ----------
        interval : int
            The interval number to load. -1 will load the most recent interval.
        save_current_interval : bool, optional
            If True, save the current state of the simulation before loading the old interval. Default is True.
        **kwargs : Any
            |kwargs| They are passed to :py:meth:`save` and to the surface loader.
        """
        if save_current_interval:
            self.save(**kwargs)
        all_interval_numbers = self.surface.get_saved_interval_numbers()[0]
        if interval < 0:  # Go by index when negative, otherwise go by value
            interval = all_interval_numbers[interval]
        elif interval not in all_interval_numbers:
            raise ValueError(f"Interval {interval} not found for this Simulation.")

        self.surface._load_from_files(interval=interval, reset=False, regrid=False, **kwargs)
        if self._subsurface is not None and getattr(self._subsurface, "_composition", None) is not None:
            self._subsurface.composition.load_from_surface()
        self.counting.load(interval=interval)
        self.interval = interval

        return

    load = _DualLoadDescriptor(_load_from_dir, _load_interval)

    def export(
        self,
        driver: str = "OpenCraterTool",
        interval: int = -1,
        ask_overwrite: bool | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Export component output to a specified file format.

        Parameters
        ----------
        driver : str, optional
            The driver to use export the data to. Supported formats are 'OpenCraterTool', 'VTK' or a driver supported by GeoPandas ('GPKG', 'ESRI Shapefile', etc.). This is overridden if either the filename or file_extension parameters are provided. Default is 'OpenCraterTool'.
        interval : int, optional
            The interval number to export. Default is -1 (the most current interval saved in the simulation).
        ask_overwrite : bool, optional
            |ask_overwrite_methods|
        **kwargs : Any
            |kwargs|

        Notes
        -----
        The default driver is 'OpenCraterTool', which is designed to output data into a format that is relatively easy to import into QGIS with the OpenCraterTool plugin. This will create a GeoTIFF file representation of the surface, and a set of SCC files for the crater counting data if counting is enabled.
        """
        # Temporarily set the ask_overwrite attribute for the duration of the export, but reset it to its original value afterwards.
        ask_overwrite_orig = self.ask_overwrite
        if ask_overwrite is not None:
            self.ask_overwrite = ask_overwrite

        saved = self.surface.get_saved_interval_numbers()
        saved_intervals = saved[0] if saved and saved[0] else []
        if not saved_intervals:
            self.save(skip_actions=True, ask_overwrite=ask_overwrite, **kwargs)
            saved = self.surface.get_saved_interval_numbers()
            saved_intervals = saved[0] if saved and saved[0] else []
        if interval is not None and interval < 0:
            interval = saved_intervals[interval] if saved_intervals else self.interval + 1 + interval
        if driver.lower() == "opencratertool":
            surface_driver = "GeoTIFF"
            counting_driver = "SCC"
        else:
            surface_driver = driver
            counting_driver = driver
        self.surface.export(
            driver=surface_driver,
            interval=interval,
            ask_overwrite=ask_overwrite,
            **kwargs,
        )

        self.counting.export(
            driver=counting_driver,
            interval=interval,
            ask_overwrite=ask_overwrite,
            **kwargs,
        )
        self.ask_overwrite = ask_overwrite_orig

        return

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
        tda, _ = self.counting.get_time_variables(interval=interval)
        if tda.size == 0:
            tda, _ = self.surface.get_time_variables(interval=interval)
        out: dict[str, float] = {}
        if tda.size > 0:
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
        import tempfile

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
            for idx, iv in enumerate(tqdm(intervals, desc="Rendering animation frames", unit="frame")):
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

    def to_config(self, save_to_file: bool = True, **kwargs: Any) -> dict:
        """
        Converts values to types that can be used in yaml.safe_dump.

        This will convert various types into a format that can be saved in a human-readable YAML file. This will consolidate all of the configuration
        parameters into a single dictionary that can be saved to a YAML file. This will also remove any common arguments from the individual configurations for each component model to avoid repeating them.

        Parameters
        ----------
        save_to_file : bool, optional
            If True, the configuration will be saved to a file. Default is True.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        dict[str, Any]
            A dictionary of the object's attributes that can be serialized to YAML.

        Notes
        -----
        - The function will ignore any attributes that are not serializable to human-readable YAML. Therefore, it will ignore anything that cannot be converted into a str, int, float, or bool.
        - The function will convert Numpy types to their native Python types.
        """
        sim_config = super().to_config(remove_common_args=False)
        for component_name in _COMPONENT_NAMES:
            component_config = component_name + "_config"
            component = getattr(self, component_name, None)
            if component is not None:
                sim_config[component_name] = component.component_name if hasattr(component, "component_name") else component
                if hasattr(component, "to_config") and callable(getattr(component, "to_config", None)):
                    sim_config[component_config] = component.to_config(remove_common_args=True)

            # drop any empty values or {} from either f"{config} or f"{config}_config" if when they are either None or empty
            if component_name in sim_config and (sim_config[component_name] is None or sim_config[component_name] == {}):
                sim_config.pop(component_name)
            if component_config in sim_config and (sim_config[component_config] is None or sim_config[component_config] == {}):
                sim_config.pop(component_config)

        # Write the combined configuration to a YAML file
        if save_to_file and not self._config_readonly:
            with Path.open(self.config_file, "w") as f:
                yaml.safe_dump(sim_config, f, indent=4)

        return sim_config

    def reset(
        self,
        skip_component: str | list[str] | None = None,
    ) -> None:
        """
        Reset the simulation by clearing all data and files associated with it.

        Parameters
        ----------
        skip_component : str or list of str, optional
            List of component names to skip during the reset process. Default is an empty list, which means all components will be reset.
        """
        if skip_component is None:
            skip_component = []
        elif isinstance(skip_component, str):
            skip_component = [skip_component]
        elif not isinstance(skip_component, list) or not all(isinstance(c, str) for c in skip_component):
            raise TypeError("skip_component must be a string or a list of strings")

        ask_overwrite_original = (
            self.ask_overwrite
        )  # Saves the value of ask_overwrite in case the user selects 'a' for this operation
        if self.ask_overwrite:
            files_to_remove = []
            for component in _COMPONENT_NAMES:
                if component not in skip_component and hasattr(self, component):
                    files_to_remove += getattr(self, component).saved_output_files()
            if len(files_to_remove) > 0:
                print("The following files will be deleted:")
                for f in files_to_remove:
                    print(f"  {f}")
                print("To disable this message, set `ask_overwrite=False` to this instance.")
                response = input(f"Are you sure you want to delete {len(files_to_remove)} files? [y/N/a]: ")
                if response.lower() == "a":
                    self.ask_overwrite = False
                elif response.lower() != "y":
                    raise RuntimeError("User aborted the reset operation.")
        for component in _COMPONENT_NAMES:
            if component not in skip_component and hasattr(self, component):
                getattr(self, component).reset()
        self.ask_overwrite = ask_overwrite_original

        self._interval = 0
        self._elapsed_time = None
        self._time = None
        self._elapsed_n1 = None
        self.save(skip_actions=True)
        self.is_new = True

        return

    def update_elevation(self, *args: Any, **kwargs: Any) -> None:
        """
        Set the elevation on the surface. Delegates to the Surface object.

        Parameters
        ----------
        *args : Any
            Positional arguments passed to :py:meth:`Surface.update_elevation`.
        **kwargs : Any
            |kwargs|
        """
        return self.surface.update_elevation(*args, **kwargs)

    @property
    def max_crater_diameter_range(self) -> tuple[float, float]:
        if self._max_crater_diameter_range is None:
            return (0.0, np.inf)  # Temporarily set until after the Surface is finished initializing
        else:
            return self._max_crater_diameter_range

    def _get_diameter_limit(
        self,
        limit: Literal["smallest", "largest"],
        crater_diameter: FloatLike | None = None,
        projectile_diameter: FloatLike | None = None,
    ) -> float:
        """
        Return an estimated smallest or largest crater given a projectile or projectile given a crater.

        Parameters
        ----------
        limit : Literal["smallest", "largest"]
            A string indicating whether the scaling should be done to calculate the largest crater (vertical impact at 10x the mean velocity of the Projectile component) or the smallest crater (1 degree impact at 0.1x the mean velocity of the Projectile component).
        crater_diameter : FloatLike, optional
            If passed, this will be used as the crater diameter and the projectile diameter will be computed from it. If None, then the crater will be scaled from the projectile_diameter.
        projectile_diameter : FloatLike, optional
            If passed, this will be used as the projectile diameter and the crater diameter will be computed from it. If None, then the projectile will be scaled from the crater_diameter.

        Returns
        -------
        float
            The smallest crater diameter given a projectile diameter or the smallest projectile diameter given a crater diameter
        """
        scaling = Scaling.maker(self.scaling)
        if limit == "smallest":
            angle = 1.0
            projectile_velocity = scaling.projectile.mean_velocity * 0.1
        elif limit == "largest":
            angle = 90.0
            projectile_velocity = scaling.projectile.mean_velocity * 10.0
        else:
            raise ValueError("limit must either be 'smallest' or 'largest'")

        if (crater_diameter is None and projectile_diameter is None) or (
            crater_diameter is not None and projectile_diameter is not None
        ):
            raise ValueError("Must provide exactly one of either crater_diameter or projectile_diameter")

        if crater_diameter is None:
            crater_diameter = self.Crater.maker(
                projectile_diameter=projectile_diameter,
                angle=angle,
                projectile_velocity=projectile_velocity,
                **vars(self.common_args),
            ).diameter
            if limit == "smallest":
                return float(max(crater_diameter, self.max_crater_diameter_range[0]))
            elif limit == "largest":
                return float(min(crater_diameter, self.max_crater_diameter_range[1]))

        if projectile_diameter is None:
            if limit == "smallest":
                crater_diameter = max(crater_diameter, self.max_crater_diameter_range[0])
            elif limit == "largest":
                crater_diameter = min(crater_diameter, self.max_crater_diameter_range[1])
            projectile_diameter = self.Crater.maker(
                diameter=crater_diameter,
                angle=angle,
                projectile_velocity=projectile_velocity,
                **vars(self.common_args),
            ).projectile_diameter
            return float(projectile_diameter)

    @property
    def target(self) -> Target | str:
        """
        The target body for the impact simulation. Set during initialization.
        """
        return self._target

    @target.setter
    def target(self, value: Target | str):
        if not isinstance(value, (Target | str)):
            raise TypeError("target must be an instance of Target or str")
        self._target = value

    @property
    def surface(self) -> Surface:
        """
        Surface mesh data for the simulation. Set during initialization.
        """
        return self._surface

    @surface.setter
    def surface(self, value):
        if not isinstance(value, (Surface | str | type)) or (isinstance(value, type) and not issubclass(value, Surface)):
            raise TypeError("surface must be an instance of Surface, a subclass of Surface, or str")
        self._surface = value

    @property
    def production(self):
        """
        The Production class instance used for crater production. Set during initialization.
        """
        return self._production

    @production.setter
    def production(self, value):
        if not isinstance(value, (Production | str)):
            raise TypeError("production must be a subclass of Production or str")
        self._production = value

    @property
    def scaling(self):
        """
        The Scaling object that defines the crater scaling relationships model. Set during initialization.
        """
        return self._scaling

    @scaling.setter
    def scaling(self, value):
        if not isinstance(value, (Scaling | str)):
            raise TypeError("scaling must be of Scaling type or str")
        self._scaling = value

    @property
    def morphology(self):
        """
        The crater morphology model. Set during initialization.
        """
        return self._morphology

    @morphology.setter
    def morphology(self, value):
        if not isinstance(value, (Morphology | str)):
            raise TypeError("morphology must be of Morphology type or str")
        self._morphology = value

    @property
    def projectile(self):
        """
        The crater projectile model. Set during initialization.
        """
        return self._projectile

    @projectile.setter
    def projectile(self, value):
        if not isinstance(value, (Projectile | str)):
            raise TypeError("projectile must be of Projectile type or str")
        self._projectile = value

    @property
    def counting(self):
        """
        The crater counting model. Set during initialization.
        """
        return self._counting

    @counting.setter
    def counting(self, value):
        if not isinstance(value, (Counting | str)):
            raise TypeError("counting must be of Counting type or str")
        self._counting = value

    @property
    def subsurface(self):
        """
        The subsurface material-tracking coordinator, or None if disabled.
        """
        return self._subsurface

    @property
    def n_node(self):
        """
        Number of nodes in the simulation mesh. Dynamically set based on `surface` attribute.
        """
        return self.surface.uxgrid.n_node

    @property
    def n_face(self):
        """
        Number of faces in the simulation mesh. Dynamically set based on `surface` attribute.
        """
        return self.surface.uxgrid.n_face

    @parameter
    def interval(self):
        """
        The index of the current time step.
        """
        if self._interval is None:
            return 0
        return self._interval

    @interval.setter
    def interval(self, value):
        if not isinstance(value, int):
            raise TypeError("interval must be an integer")
        if value < 0:
            raise ValueError("interval must be greater than or equal to zero")

        self._interval = value

    @parameter
    def elapsed_time(self):
        """
        The elapsed time in My since the start of the simulation.
        """
        if self._elapsed_time is None:
            return 0.0
        return self._elapsed_time

    @elapsed_time.setter
    def elapsed_time(self, value):
        self._elapsed_time = float(value)

    @parameter
    def time(self):
        """
        The age of the current time step in My relative to the present from the chronology of the production function.
        """
        return self._time

    @time.setter
    def time(self, value):
        self._time = float(value)

    @parameter
    def elapsed_n1(self):
        """
        The elapsed number of craters larger than 1 km in diameter.
        """
        if self._elapsed_n1 is None:
            return 0.0
        return self._elapsed_n1

    @elapsed_n1.setter
    def elapsed_n1(self, value):
        self._elapsed_n1 = float(value)

    @parameter
    def smallest_crater(self):
        """
        The smallest crater diameter in meters. Set during initialization.
        """
        if not isinstance(self.production, Production):
            return self.max_crater_diameter_range[0]
        if self.production.generator_type == "crater":
            return self.production.diameter_range[0]
        elif self.production.generator_type == "projectile":
            projectile_diameter = self.production.diameter_range[0]
            if projectile_diameter > 0:
                return self._get_diameter_limit("smallest", projectile_diameter=projectile_diameter)
            else:
                return projectile_diameter

    @smallest_crater.setter
    def smallest_crater(self, value):
        if not isinstance(self.production, Production):
            return
        if self.production.generator_type == "crater":
            minval = max(value, self.max_crater_diameter_range[0])
            maxval = min(self.production.diameter_range[1], self.max_crater_diameter_range[1])
        elif self.production.generator_type == "projectile":
            minval = self._get_diameter_limit("smallest", crater_diameter=value)
            maxval = min(
                self.production.diameter_range[1],
                self._get_diameter_limit("smallest", crater_diameter=self.max_crater_diameter_range[1]),
            )
        else:
            raise ValueError("Unknown Production generator_type. Expecting either 'crater' or 'projectile'")

        self.production.diameter_range = (minval, maxval)

    @parameter
    def largest_crater(self):
        """
        The largest crater diameter in meters. Set during initialization.
        """
        if not isinstance(self.production, Production):
            return self.max_crater_diameter_range[1]
        if self.production.generator_type == "crater":
            return self.production.diameter_range[1]
        elif self.production.generator_type == "projectile":
            projectile_diameter = self.production.diameter_range[1]
            if not np.isinf(projectile_diameter):
                return self._get_diameter_limit("largest", projectile_diameter=projectile_diameter)
            else:
                return projectile_diameter

    @largest_crater.setter
    def largest_crater(self, value):
        if not isinstance(self.production, Production):
            return
        if self.production.generator_type == "crater":
            minval = max(self.production.diameter_range[0], self.max_crater_diameter_range[0])
            maxval = min(value, self.max_crater_diameter_range[1])
        elif self.production.generator_type == "projectile":
            minval = max(
                self.production.diameter_range[0],
                self._get_diameter_limit("largest", crater_diameter=self.max_crater_diameter_range[0]),
            )
            maxval = self._get_diameter_limit("largest", crater_diameter=value)
        else:
            raise ValueError("Unknown Production generator_type. Expecting either 'crater' or 'projectile'")

        self.production.diameter_range = (minval, maxval)

    @parameter
    def smallest_projectile(self):
        """
        The smallest projectile diameter in meters. Set during initialization.
        """
        if not isinstance(self.production, Production):
            return self._get_diameter_limit("smallest", crater_diameter=self.max_crater_diameter_range[0])
        if self.production.generator_type == "projectile":
            return self.production.diameter_range[0]
        elif self.production.generator_type == "crater":
            crater_diameter = self.production.diameter_range[0]
            return self._get_diameter_limit("smallest", crater_diameter=crater_diameter)

    @smallest_projectile.setter
    def smallest_projectile(self, value):
        if not isinstance(self.production, Production):
            return
        if self.production.generator_type == "projectile":
            minval = max(value, self._get_diameter_limit("smallest", crater_diameter=self.max_crater_diameter_range[0]))
            maxval = min(self.production.diameter_range[1], self._get_diameter_limit("largest", self.max_crater_diameter_range[1]))
        elif self.production.generator_type == "crater":
            minval = max(value, self.production.diameter_range[0])
            maxval = min(self.production.diameter_range[1], self.max_crater_diameter_range[1])
        else:
            raise ValueError("Unknown Production generator_type. Expecting either 'crater' or 'projectile'")

        self.production.diameter_range = (minval, maxval)

    @parameter
    def largest_projectile(self):
        """
        The largest projectile diameter in meters. Set during initialization.
        """
        if not isinstance(self.production, Production):
            return self._get_diameter_limit("largest", crater_diameter=self.max_crater_diameter_range[1])
        if self.production.generator_type == "projectile":
            return self.production.diameter_range[1]
        elif self.production.generator_type == "crater":
            crater_diameter = self.production.diameter_range[1]
            return self._get_diameter_limit("largest", crater_diameter=crater_diameter)

    @largest_projectile.setter
    def largest_projectile(self, value):
        if not isinstance(self.production, Production):
            return
        if self.production.generator_type == "projectile":
            minval = max(
                self.production.diameter_range[0],
                self._get_diameter_limit("smallest", crater_diameter=self.max_crater_diameter_range[0]),
            )
            maxval = min(value, self._get_diameter_limit("largest", crater_diameter=self.max_crater_diameter_range[1]))
        elif self.production.generator_type == "crater":
            minval = max(self.production.diameter_range[0], self.max_crater_diameter_range[1])
            maxval = self._get_diameter_limit("largest", crater_diameter=value)
        else:
            raise ValueError("Unknown Production generator_type. Expecting either 'crater' or 'projectile'")

        self.production.diameter_range = (minval, maxval)

    @property
    def name(self):
        """
        The name of the simulation.
        """
        return "Cratermaker Simulation object"

    @property
    def config_file(self):
        """
        The path to the configuration file for the simulation.
        """
        return self.simdir / _CONFIG_FILE_NAME

    @property
    def config_readonly(self) -> bool:
        """
        Flag indicating whether the configuration is read-only.
        """
        return self._config_readonly

    @property
    def time_variables(self) -> dict[str, float]:
        """
        A dictionary of time-related variables for the simulation.

        Returns
        -------
        dict[str, float]
            A dictionary containing the following keys:
            - "time": The current age in My relative to the present.
            - "elapsed_time": The elapsed time in My since the start of the simulation.
            - "elapsed_n1": The elapsed number of craters larger than 1 km in diameter.
        """
        if self.time is None:
            return {}
        else:
            return {
                "time": self.time,
                "elapsed_time": self.elapsed_time,
                "elapsed_n1": self.elapsed_n1,
            }

    @property
    def save_observed(self) -> bool:
        """
        A boolean flag indicating whether or not counting is enabled for the simulation. This is determined by whether or not a counting model is present and has counting enabled.

        Returns
        -------
        bool
            True if counting is enabled, False otherwise.
        """
        return self.counting is not None and self.morphology.save_observed if self.morphology is not None else False

    @property
    def observed(self) -> dict[Crater] | None:
        """
        Pass-through to retrieve the current observed craters from the counting model, if it is enabled.
        """
        if self.save_observed:
            return self.counting.observed
        else:
            return None

    @property
    def emplaced(self) -> list[Crater] | None:
        """
        Pass-through to retrieve the current emplaced craters from the morphology model.
        """
        return self.counting.emplaced

    @property
    def n_observed(self) -> int | None:
        """
        Pass-through to retrieve the current number of observed craters from the counting model, if it is enabled.
        """
        if self.save_observed:
            return self.counting.n_observed
        else:
            return None

    @property
    def n_emplaced(self) -> int | None:
        """
        Pass-through to retrieve the current number of emplaced craters from the counting model.
        """
        return self.counting.n_emplaced

    def output_filename(self, interval=None, **kwargs):
        return None

    @property
    def is_new(self) -> bool:
        """
        A boolean flag indicating that this is a new simulation run, which will trigger a reset action when run is called.
        """
        return self._is_new

    @is_new.setter
    def is_new(self, value: bool):
        if not isinstance(value, bool):
            raise TypeError("is_new must be a boolean value")
        self._is_new = value

    @property
    def Crater(self) -> type[Crater]:
        """
        The Crater class used for crater generation in the simulation. Set during initialization.

        This is a property that returns |morphology.Crater| if a morphology model is present, or the base |Crater| class if no morphology model is present.
        """
        return self.morphology.Crater if self.morphology is not None else Crater

    def crater(self, *args: Any, **kwargs: Any) -> Crater:
        """Create a :py:class:`Crater` using this simulation's morphology/scaling/production context."""
        for length_key in ("diameter", "radius", "semimajor_axis", "semiminor_axis", "transient_diameter", "transient_radius", "projectile_diameter", "projectile_radius"):
            if length_key in kwargs:
                kwargs[length_key] = coerce_length(kwargs[length_key])
        if "time" in kwargs:
            kwargs["time"] = coerce_time(kwargs["time"])
        return self.Crater.maker(*args, **kwargs)

    @property
    def elevation(self) -> np.ndarray:
        """Current face elevation array (meters) on the simulation surface."""
        return self.surface.face_elevation

    @property
    def regolith(self) -> np.ndarray | None:
        """Current regolith thickness array (meters) on the simulation surface, if present."""
        return getattr(self.surface, "regolith_thickness", None)

    @property
    def albedo(self) -> np.ndarray | None:
        """Current surface albedo array if subsurface composition tracking is active, else ``None``."""
        if self._subsurface is not None and getattr(self._subsurface, "composition", None) is not None:
            return self._subsurface.composition.surface_albedo()
        return None

    @property
    def do_quasimc(self) -> bool:
        """
        A boolean flag indicating whether or not quasi-Monte Carlo sampling is being used for crater generation in the simulation. This is determined by whether or not the production function is using quasi-Monte Carlo sampling.

        Returns
        -------
        bool
            True if quasi-Monte Carlo sampling is being used, False otherwise.
        """
        if self._do_quasimc is None:
            self._do_quasimc = (
                len(self.production.quasimc_craters) > 0
                if self.production is not None and self.production.quasimc_craters is not None
                else False
            )
        return self._do_quasimc

    @do_quasimc.setter
    def do_quasimc(self, value: bool | None):
        if not isinstance(value, (bool, None)):
            raise TypeError("do_quasimc must be a boolean value or None")
        self._do_quasimc = value

    @property
    def quasimc_craters(self) -> list[Crater]:
        """
        List of craters to be emplaced using quasi-Monte Carlo.

        When assigned a list of Crater objects with production metadata (production_time, production_ND, and/or production_sequence), they will be processed to set their |crater.time| value. Any craters without production metadata will be dropped. When accessed, if any of the craters have a None value for time, they will be reprocessed to set their time value. This allows for the quasimc_craters to be dynamically updated.

        This is a wrapper for |production.quasimc_craters|.
        """
        if self.production is not None:
            return self.production.quasimc_craters

    @quasimc_craters.setter
    def quasimc_craters(self, value: list[Crater] | None):
        if self.production is not None:
            self.production.quasimc_craters = value

    @property
    def quasimc_file(self) -> Path:
        """
        File containing the quasi-Monte Carlo craters.

        This is a wrapper for |production.quasimc_file|.
        """
        if self.production is not None:
            return self.production.quasimc_file

    @quasimc_file.setter
    def quasimc_file(self, value: Path | None):
        if self.production is not None:
            self.production.quasimc_file = value

    def quasimc_merge(
        self,
        craters: list[Crater],
        time_start: float | None = None,
        time_end: float | None = None,
        N_D: PairOfFloats | None = None,
        N_D_end: PairOfFloats | None = None,
        **kwargs,
    ):
        """
        Merge a randomly-generated list of craters with the quasi-Monte Carlo craters over a given time interval.

        It will extract any craters from |production.quasimc_craters| that have time values that overlap those of the arguments. Then it will successively check the to see if any in the "craters" list are larger than the largest in

        Parameters
        ----------
        craters : list[Crater]
            The list of Crater objects to merge with the quasi-Monte Carlo craters.
        time_start : float, optional
            The starting time in units of My relative to the present in which to extract the quasi-Monte Carlo craters.
        time_end : float, optional
            The ending time in units of My relative to the present in which to extract the quasi-Monte Carlo craters.
        N_D : PairOfFloats, optional
            A pair of D, N values that represent the N(D) format for the cumulative number density at the start of the sample, which is used to extract the quasi-Monte Carlo craters. The units given by |production.N_D_units| and can be adjusted by setting |production.D_conversion_factor| and |production.N_conversion_factor|.
        N_D_end : PairOfFloats, optional
            A pair of D, N values that represent the N(D) format for the cumulative number density at the end of the sample, which is used to extract the quasi-Monte Carlo craters. The units given by |production.N_D_units| and can be adjusted by setting |production.D_conversion_factor| and |production.N_conversion_factor|.
        **kwargs: Any
            |kwargs|

        Returns
        -------
        list[Crater]
            The merged list of Crater objects, sorted in order of decreasing age.

        Notes
        -----
        This is a wrapper for |production.quasimc_merge|
        """
        if self.production is not None:
            kwargs.setdefault("protected_zones", self._protected_zones)
            kwargs.setdefault("surface", self.surface)
            return self.production.quasimc_merge(
                craters=craters, time_start=time_start, time_end=time_end, N_D=N_D, N_D_end=N_D_end, **kwargs
            )
        else:
            raise RuntimeError("Production model must be defined to use quasimc_merge")

    def _normalize_protected_zone(self, zone: dict[str, Any]) -> dict[str, Any]:
        if not isinstance(zone, dict):
            raise TypeError("Each protected zone must be a dictionary")
        loc = zone.get("location")
        if loc is None:
            if self.surface is not None and hasattr(self.surface, "local_location") and self.surface.local_location is not None:
                loc = self.surface.local_location
            else:
                raise ValueError("location must be provided when the surface does not define a local_location")
        norm_loc = validate_and_normalize_location(loc)

        radius = zone.get("radius")
        if radius is None:
            if self.surface is not None and hasattr(self.surface, "local_radius") and self.surface.local_radius is not None:
                radius = float(self.surface.local_radius)
            else:
                raise ValueError("radius must be provided when the surface does not define a local_radius")
        radius = float(radius)
        if radius < 0.0:
            raise ValueError("radius must be non-negative")

        max_diameter = float(zone.get("max_diameter", 0.0))
        if max_diameter < 0.0:
            raise ValueError("max_diameter must be non-negative")

        standoff_radii = float(zone.get("standoff_radii", 0.0))
        if standoff_radii < 0.0:
            raise ValueError("standoff_radii must be non-negative")

        time_start = zone.get("time_start")
        time_end = zone.get("time_end")
        if time_start is not None:
            time_start = float(time_start)
        if time_end is not None:
            time_end = float(time_end)
        if time_start is not None and time_end is not None and time_start < time_end:
            raise ValueError("time_start must be greater than or equal to time_end (ages in My before present)")

        normalized: dict[str, Any] = {
            "location": [float(norm_loc[0]), float(norm_loc[1])],
            "radius": radius,
            "max_diameter": max_diameter,
            "standoff_radii": standoff_radii,
            "time_start": time_start,
            "time_end": time_end,
        }
        if zone.get("name") is not None:
            normalized["name"] = str(zone["name"])
        return normalized

    @parameter
    def protected_zones(self) -> list[dict[str, Any]]:
        """
        Spatial zones protected from stochastic Monte Carlo craters larger than `max_diameter`.

        Quasi-Monte Carlo (`quasimc`) craters are never blocked by protected zones, allowing deterministic cataloged craters or basins to be combined with a stochastic background capped at `max_diameter` inside a region of interest.
        """
        return list(self._protected_zones)

    @protected_zones.setter
    def protected_zones(self, value: list[dict[str, Any]] | None):
        if value is None:
            self._protected_zones = []
            return
        if not isinstance(value, (list, tuple)):
            raise TypeError("protected_zones must be a list of dictionaries or None")
        self._protected_zones = [self._normalize_protected_zone(z) for z in value]

    def add_protected_zone(
        self,
        location: PairOfFloats | dict[str, FloatLike] | None = None,
        radius: FloatLike | None = None,
        max_diameter: FloatLike = 0.0,
        standoff_radii: FloatLike = 0.0,
        time_start: FloatLike | None = None,
        time_end: FloatLike | None = None,
        name: str | None = None,
    ) -> dict[str, Any]:
        """
        Protect a spherical cap from stochastic Monte Carlo craters above `max_diameter`.

        A random Monte Carlo impact with diameter `D > max_diameter` (and age within `[time_end, time_start]`) is excluded if its center lies within `radius + standoff_radii * (D / 2)` of `location`. Setting `standoff_radii > 0` (e.g. `2.0` to `3.0`) also prevents larger exterior stochastic craters from burying the zone beneath their continuous ejecta blankets. Explicit `quasimc_craters` are never excluded.

        Parameters
        ----------
        location : tuple[float, float] or dict, optional
            `(longitude, latitude)` in degrees. On a `HiResLocalSurface`, defaults to `surface.local_location`.
        radius : float, optional
            Protected zone radius in meters. On a `HiResLocalSurface`, defaults to `surface.local_radius`.
        max_diameter : float, default 0.0
            Maximum stochastic crater diameter (m) permitted inside the zone (`0.0` excludes all resolved stochastic craters).
        standoff_radii : float, default 0.0
            Additional exclusion buffer in units of candidate crater radius (`D / 2`).
        time_start : float, optional
            Oldest age (My before present) at which protection begins. `None` applies back to the start of the simulation.
        time_end : float, optional
            Youngest age (My before present) at which protection ends. `None` applies down to the present (`0 My`).
        name : str, optional
            Optional human-readable label for the protected zone.

        Returns
        -------
        dict[str, Any]
            The normalized protected-zone dictionary added to `self.protected_zones`.
        """
        zone = self._normalize_protected_zone(
            {
                "location": location,
                "radius": radius,
                "max_diameter": max_diameter,
                "standoff_radii": standoff_radii,
                "time_start": time_start,
                "time_end": time_end,
                "name": name,
            }
        )
        self.protected_zones = [*self._protected_zones, zone]
        return zone

    def clear_protected_zones(self) -> None:
        """Remove all protected zones from the simulation."""
        self.protected_zones = []

    @property
    def face_variables(self) -> list[str]:
        """
        Returns a list of the data variables currently being stored on the faces.
        """
        return self.surface.face_variables

    @CratermakerBase.save_actions.setter
    def save_actions(self, value):
        if value == "default":
            counting_active = bool(
                self.save_observed or (self.morphology is not None and getattr(self.morphology, "save_emplaced", False))
            )
            if counting_active:
                value = [{"plot_panels": {"panels": ("hillshade", "csfd"), "show": False, "save": True}}]
            else:
                value = [{"plot": {"plot_style": "hillshade", "show": False, "save": True}}]
        CratermakerBase.save_actions.fset(self, value)
