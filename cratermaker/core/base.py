from __future__ import annotations

import contextlib
import importlib
import pkgutil
import re
import shutil
import tempfile
import weakref
from abc import ABC, ABCMeta
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING, Any

import numpy as np
import xarray as xr

if TYPE_CHECKING:
    from pyvista import Plotter

from cratermaker.core.rng import Rng
from cratermaker.utils.general_utils import _warn_deprecated, _warn_deprecated_maker, parameter
from cratermaker.utils.progress import progress_bar

# Path objects already produced by the simdir setter, keyed by id(). Components pass their parent's simdir along by reference (e.g. a
# Simulation's simdir is shared with every crater, projectile, and local surface view), so an identity check lets the setter skip all
# filesystem work for a value that has already been vetted. Holding a strong reference prevents an id() from being reused.
_RESOLVED_SIMDIRS: dict[int, Path] = {}
# Resolved Paths of managed temporary sim_dirs (created when sim_dir=None) so child components know the run is ephemeral.
_TEMP_SIMDIRS: set[Path] = set()


def _cleanup_temp_simdir(path: Path) -> None:
    """Remove a managed temporary ``sim_dir`` quietly without emitting ``ResourceWarning``."""
    _TEMP_SIMDIRS.discard(path)
    shutil.rmtree(path, ignore_errors=True)


@dataclass
class CommonArgs:
    """
    Stores the common arguments that are shared among all components of the project.

    This is used to pass these common arguments to the maker functions of each component when they are initialized from other components. For example, the Scaling component will store an instance of Target and Projectile. If defaults of these components are used, then the Scaling.maker will pass the arguments stored here to the Target.maker and Projectile.maker functions when it initializes the Target and Projectile objects. This way, if the user has specified any non-default arguments for the simulation (e.g. a custom simdir or rng_seed), then those arguments will be passed to the Target and Projectile makers when they are initialized from the Scaling maker, ensuring that all components of the simulation are initialized with the same common arguments.
    """

    simdir: Path
    """The root directory of the simulation."""
    rng: Rng | None
    """The random number generator object."""
    rng_seed: int | None
    """The random number seed."""
    rng_state: dict | None = None
    """Optional RNG state override (left ``None`` in ``CratermakerBase.common_args`` because ``rng`` is shared directly)."""
    ask_overwrite: bool = False
    """Flag indicating whether to prompt the user before overwriting a file."""
    quiet: bool = False
    """Flag indicating whether to suppress progress bars."""


class CratermakerBase:
    """
    Base class for the Cratermaker project.

    Parameters
    ----------
    simdir : str | Path
        |simdir|
    rng : cratermaker.Rng | None
        |rng|
    rng_seed : int, optional
        |rng_seed|
    rng_state : dict, optional
        |rng_state|
    ask_overwrite : bool, optional
        If True, prompt the user for confirmation before overwriting any existing files when saving output. Default is True.
    **kwargs : Any
        |kwargs|
    """

    def __init__(
        self,
        simdir: str | Path | None = None,
        sim_dir: str | Path | None = None,
        rng: Rng | None = None,
        rng_seed: int | None = None,
        seed: int | None = None,
        rng_state: dict | None = None,
        ask_overwrite: bool | None = None,
        quiet: bool = False,
        **kwargs,
    ):
        if sim_dir is not None and simdir is not None:
            if Path(sim_dir).resolve() != Path(simdir).resolve():
                raise ValueError("Specify only one of 'sim_dir' or 'simdir', not both.")
        elif simdir is not None:
            _warn_deprecated("simdir", "sim_dir", external_only=True)
        if sim_dir is not None:
            simdir = sim_dir
        if seed is not None and rng_seed is not None and seed != rng_seed:
            raise ValueError("Specify only one of 'seed' or 'rng_seed', not both.")
        elif rng_seed is not None and seed is None:
            _warn_deprecated("rng_seed", "seed", external_only=True)
        if seed is not None:
            rng_seed = seed

        if "_user_defined" not in self.__dict__:
            object.__setattr__(self, "_user_defined", set())
        object.__setattr__(self, "_rng", None)
        object.__setattr__(self, "_rng_seed", None)
        object.__setattr__(self, "_simdir", None)
        object.__setattr__(self, "_temp_dir", None)
        object.__setattr__(self, "_output_dir_name", None)
        object.__setattr__(self, "_legacy_output_dir_name", None)
        object.__setattr__(self, "_output_file_pattern", [])
        object.__setattr__(self, "_output_file_prefix", None)
        object.__setattr__(self, "_output_file_extension", "nc")
        object.__setattr__(self, "_output_image_file_extension", "png")
        object.__setattr__(self, "_plot_dir_name", "plots")
        object.__setattr__(self, "_export_dir_name", "exports")
        object.__setattr__(self, "_ask_overwrite", None)
        object.__setattr__(self, "_quiet", False)
        object.__setattr__(self, "_save_actions", [])
        object.__setattr__(self, "_driver_to_extension_map", {})

        self.sim_dir = simdir
        self.ask_overwrite = ask_overwrite
        self.quiet = quiet

        if rng_seed is not None:
            self.seed = rng_seed
        else:
            self._rng_seed = None
        object.__setattr__(self, "_rng", _resolve_rng(rng=rng, rng_seed=rng_seed, rng_state=rng_state))
        self._user_defined.add("rng_state")

        super().__init__()

    @property
    def name(self) -> str:
        """Human-readable name for this object or component."""
        return getattr(self, "_component_name", type(self).__name__)

    def reset(
        self,
        files_to_remove: list[Path | str] | None = None,
        **kwargs: Any,
    ) -> None:
        """
        Reset the component by removing its output files.

        Parameters
        ----------
        files_to_remove : list[Path | str], optional
            If set, this is the list of files that will be removed. If not set, then the removed files will be determined using the component's output_dir and output_file_pattern attributes.
        **kwargs : Any
            |kwargs|
        """
        if files_to_remove is None:
            files_to_remove = self.saved_output_files()
        if files_to_remove and not self._overwrite_check(files_to_remove):
            print("Reset operation cancelled by user.")
            return

    def to_config(self, remove_common_args: bool = False, **kwargs: Any) -> dict[str, Any]:
        """
        Converts values to types that can be used in yaml.safe_dump. This will convert various types into a format that can be saved in a human-readable YAML file.

        Parameters
        ----------
        remove_common_args : bool, optional
            If True, remove the set of common arguments that are shared among all components of the project from the configuration. Default is False.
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
        return _to_config(self, remove_common_args=remove_common_args, **kwargs)

    def save(
        self,
        interval: int | None = None,
        filename: str | Path | None = None,
        skip_actions: bool = False,
        **kwargs: Any,
    ) -> None:
        """
        Runs the action methods specified in the save_actions property of this component, which should be a dictionary where the keys are the names of actions that can be performed on this component (e.g. "plot") when calling the save function and the values are the arguments that should be passed to that action when it is called by the save function.

        Parameters
        ----------
        interval : int or None, optional
            The interval number to save. If None, save without an interval number. Default is None.
        filename : str or Path or None, optional
            The base filename to save to, without the output directory or file extension. If None, the filename will be generated using the output_file_prefix and output_file_extension properties. Default is None.
        skip_actions : bool, optional
            If True, skip running the actions specified in the save_actions property and just return without doing anything. Default is False.
        **kwargs : Any
            |kwargs|

        Notes
        -----
        - skip_actions should be set to True if the save method is called from inside another method of the same object that could potentially be included in a save_actions entry. This will prevent recursive calls to save.
        """
        if skip_actions:
            return

        if filename is None:
            filename = self.output_filename(interval=interval)

        for entry in self.save_actions:
            for action, action_kwargs in entry.items():
                if callable(action):
                    action_method = action
                elif hasattr(self, action):
                    action_method = getattr(self, action)
                else:
                    raise ValueError(f"{action} is not a valid action for {self.name}")
                if callable(action_method):
                    args = {**action_kwargs, **kwargs, "interval": interval}
                    action_method(**args)
                else:
                    raise TypeError(f"{action} is not a valid action for {self.name}")
        return

    def export(self, **kwargs: Any) -> None:
        """
        Export the component data to the specified format.

        This is a stub that acts as a pass-through for components that don't have an export method defined.

        Parameters
        ----------
        **kwargs : Any
            |kwargs|
        """
        pass

    def from_file(self, filename: str | Path, **kwargs: Any) -> None:
        """
        Load the component data from a file.

        This is a stub that acts as a pass-through for components that don't have a from_file method defined.

        Parameters
        ----------
        filename : str or Path
            The path to the file to load the component data from.
        **kwargs : Any
            |kwargs|
        """
        pass

    def get_saved_interval_numbers(self) -> tuple[list[int] | None, ...] | None:
        """
        Retrieved one or more lists of saved interval numbers that match the output file pattern(s).

        Returns
        -------
        tuple[list[int], ...] or None
            A tuple of integer lists containing the interval numbers of saved output files. The order of the lists in the tuple corresponds to the order of the file patterns returned by the output_file_pattern property. If no output files are found, returns (None, ...).
        """
        if len(self.output_file_pattern) == 0 or self.output_dir is None:
            return None
        output_lists = []
        for pattern in self._output_file_pattern:
            data_file_list = list(Path(self.output_dir).glob(pattern))
            if len(data_file_list) == 0:
                output_lists.append(None)
                continue
            interval_numbers = []
            if len(data_file_list) > 1:
                for data_file in data_file_list:
                    n = data_file.name.split(self.output_file_prefix)[-1].split(f".{self.output_file_extension}")[0]
                    interval_numbers.append(int(n))
            else:  # handle the special case where the output file pattern does not include an interval number (e.g. "grid.nc")
                n = re.findall(r"\d+", data_file_list[0].name)
                if n:
                    interval_numbers.append(int(n[-1]))
            if len(interval_numbers) > 1:
                output_lists.append(sorted(interval_numbers))
            else:
                output_lists.append(interval_numbers)

        if len(self.output_file_pattern) == 1:
            return (output_lists[0],)
        else:
            return tuple(output_lists)

    def read_saved_output(self, interval: int | None = None, **kwargs) -> tuple[xr.Dataset, ...] | None:
        """
        Read the saved output files for this component and return them as xarray Datasets.

        Parameters
        ----------
        interval : int or None, optional
            The interval number to read. If None, read all intervals. Default is None.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        tuple[xr.Dataset, ...] or None
            A tuple of xarray Datasets containing the data from the saved output files. The order of the Datasets in the tuple corresponds to the order of the file patterns returned by the output_file_pattern property. If no output files are found, returns (None, ...).
        """
        if len(self.output_file_pattern) == 0 or self.output_dir is None:
            return None
        output_ds = []
        all_interval_numbers = self.get_saved_interval_numbers()

        for pattern, interval_numbers in zip(self._output_file_pattern, all_interval_numbers, strict=True):
            data_file_list = list(Path(self.output_dir).glob(pattern))

            if len(data_file_list) == 0:
                output_ds.append(None)
                continue
            data_file_list = sorted(data_file_list)

            # map the requested interval to the index of interval_numbers
            if interval is not None and len(interval_numbers) > 0:
                if interval < 0:
                    interval_index = interval
                elif interval in interval_numbers:
                    interval_index = interval_numbers.index(interval)
                else:
                    output_ds.append(xr.Dataset())
                    continue
            else:
                interval_index = None

            output_ds.append(self._output_file_processor(data_file_list=data_file_list, interval_index=interval_index, **kwargs))

        if len(output_ds) == 1:
            return output_ds[0]
        else:
            return tuple(output_ds)

    def saved_output_files(self, **kwargs: Any) -> list[Path]:
        """
        Check if the component has any output files in its output directory.

        Returns
        -------
        list[Path]
            A list of Path objects representing the files that would be removed during a reset operation. Returns an empty list if no files found
        """
        if self.output_dir is None or not self.output_file_pattern:
            return []
        output_file_list = []
        if self.output_dir.exists():
            for pattern in self.output_file_pattern:
                output_file_list.extend(self.output_dir.glob(pattern))

        # Add image files to the list if the plots directory exists
        if self.plot_dir is not None and self.plot_dir.exists():
            output_file_list.extend(list(self.plot_dir.glob(f"*.{self.output_image_file_extension}")))

        return output_file_list

    def get_time_variables(self, interval: int | None = None, **kwargs) -> tuple[xr.DataArray, ...] | xr.DataArray | None:
        """
        Retrieves any time-based variables (variables that have only an 'interval' dimension) that are stored in saved output files.

        Parameters
        ----------
        interval : int or None, optional
            The interval number to retrieve the time variables for. If None, retrieves time variables for all intervals. Default is None.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        tuple[dict, ...] or dict or None
            A dictionary or tuple of dictionaries (depending on how many file save patterns there are) where the keys are the names of the time variables and the values are the corresponding values for the specified interval. If no time variables are found, returns an empty tuple.
        """
        if len(self.output_file_pattern) == 0 or self.output_dir is None:
            return None

        def extract_time_vars_from_ds(ds: xr.Dataset, interval: None = None) -> dict:
            time_vars = [var for var in ds.variables if ds[var].dims == ("interval",)]
            if len(time_vars) == 0:
                return xr.DataArray()
            tds = ds[time_vars]
            if interval is not None:
                if interval in tds.interval:
                    tds = tds.sel(interval=[interval])
                else:
                    return xr.DataArray()
            coord_dict = {var: ("interval", tds[var].data) for var in time_vars}
            data = coord_dict.pop("interval")[-1]
            tda = xr.DataArray(data=data, dims=["interval"], name="interval", coords=coord_dict)
            return tda

        saved_ds = self.read_saved_output(interval=interval, **kwargs)

        if not isinstance(saved_ds, tuple):
            saved_ds = (saved_ds,)

        output_time_vars = []
        for ds in saved_ds:
            if ds is None:
                output_time_vars.append(None)
                continue
            if isinstance(ds, dict):
                if interval is None:
                    tda_list = [extract_time_vars_from_ds(d) for d in ds.values()]
                    tda = xr.concat(tda_list, dim="interval", coords="all", compat="override") if tda_list else xr.DataArray()
                else:
                    keys = list(ds.keys())
                    if interval < 0 and -len(keys) <= interval < len(keys):
                        d_sel = ds[keys[interval]]
                        tda = extract_time_vars_from_ds(d_sel, keys[interval])
                    elif interval in ds:
                        tda = extract_time_vars_from_ds(ds[interval], interval)
                    else:
                        tda = xr.DataArray()
            else:
                tda = extract_time_vars_from_ds(ds, interval)
            output_time_vars.append(tda)
        if len(output_time_vars) == 1:
            return output_time_vars[0]
        else:
            return tuple(output_time_vars)

    def output_filename(self, interval: int | None = None, **kwargs: Any) -> str:
        """
        Generate the base output filename for a given interval, but does not include the output directory.

        Parameters
        ----------
        interval : int or None, optional
            The interval number to generate the filename for. If None, the filename will not include an interval number. Default is None.
        **kwargs : Any
            |kwargs|

        Returns
        -------
        str
            The generated output filename for the given interval.
        """
        if self.output_file_prefix is None or self.output_file_extension is None:
            raise ValueError("output_file_prefix and output_file_extension must be set to generate an output filename")
        if interval is not None:
            return f"{self.output_file_prefix}{interval:06d}.{self.output_file_extension}"
        else:
            return f"{self.output_file_prefix}.{self.output_file_extension}"

    def _output_file_processor(self, data_file_list, interval_index: int | None = None, **kwargs: Any) -> xr.Dataset:
        """
        File processor for the output files generated by this component.

        The base method assumes that the output files are in a format that can be read by xarray.open_dataset or xarray.open_mfdataset. Subclasses can override this method to implement custom file processing logic.

        Parameters
        ----------
        interval_index : int or None, optional
            The index of the interval being processed. This can be used to customize the file processor based on the interval. Default is None.
        **kwargs : Any
            |kwargs|
        """
        from cratermaker.utils.general_utils import default_netcdf_engine

        nc_engine = default_netcdf_engine()
        if interval_index is not None:
            with xr.open_dataset(data_file_list[interval_index], engine=nc_engine) as ds:
                ds.load()
        elif len(data_file_list) == 1:
            with xr.open_dataset(data_file_list[0], engine=nc_engine) as ds:
                ds.load()
        else:
            try:
                ds = xr.open_mfdataset(
                    data_file_list,
                    parallel=False,
                    engine=nc_engine,
                    compat="no_conflicts",
                    join="outer",
                    data_vars=None,
                )
            except ValueError:
                # Fall back when the files cannot be opened together (e.g., because they have different variables ). In this case, we will open each file separately and concatenate them into a list of Datasets.
                ds = {}
                for data_file in progress_bar(
                    data_file_list,
                    desc="Reading in files...",
                    unit="files",
                    total=len(data_file_list),
                    quiet=self.quiet,
                    leave=False,
                ):
                    with xr.open_mfdataset(data_file, engine=nc_engine, data_vars=None, combine="nested") as ds_single:
                        ds[ds_single.interval.item()] = ds_single
                ds = dict(sorted(ds.items()))

        if hasattr(ds, "close"):
            ds.close()
        return ds

    def _overwrite_check(self, files_to_remove: Path | list[Path] | str | list[str]) -> bool:
        """
        Check if the user wants to overwrite existing files or directories, and if they do either from a prompt or based on the `ask_overwrite` attribute, then delete them.

        The user will be prompted to confirm that they want to overwrite existing files or directories if the `ask_overwrite` attribute is set to True. If the user confirms that they want to overwrite the files, then the specified files or directories will be deleted. If the user cancels the operation, then the files will not be deleted and the function will return False. Selecting 'a' will suppress prompts about overwriting files for this operation, but not for future ones.

        Parameters
        ----------
        files_to_remove : Path or list of Path or str or list of str
            The file or list of files that will be removed.

        Returns
        -------
        bool
            True if the user confirmed that they wanted to overwrite the files and that all requested files and/or directories were removed. False if they cancel the operation.
        """
        ask_overwrite = self.ask_overwrite  # This will allow us to temporarily disable prompts about overwriting files for this operation if the user selects 'a' to suppress prompts about overwriting files, without changing the value of self.ask_overwrite for future operations.
        if not isinstance(files_to_remove, list):
            files_to_remove = [files_to_remove]
        for file in files_to_remove:
            file = Path(file)
            if file.exists() and ask_overwrite:
                response = input(
                    f"File '{str(file)}' already exists. To disable this message, set ask_overwrite=False to this instance. Overwrite? (y/N/a): "
                )
                if response.lower() == "a":
                    ask_overwrite = False
                elif response.lower() != "y":
                    print("Operation cancelled by user.")
                    return False
            try:
                if file.is_dir():
                    shutil.rmtree(file)
                else:
                    file.unlink(missing_ok=True)
            except Exception as e:
                print(f"Error removing file {file}: {e}")
                return False
        return True

    def pyvista_plotter(self, **kwargs) -> Plotter:
        """
        A placeholder function that is overridden by components with a PyVista plotting method.
        """
        return None

    def show3d(
        self,
        engine: str = "pyvista",
        **kwargs: Any,
    ):
        """
        Show the component using an interactive 3D plot.

        Valid arguments are those that are passed the engine functions (e.g. arguments to pyvista_plotter(), and plotter.show())

        Parameters
        ----------
        engine : str, optional
            The engine to use for plotting. Currently, only "pyvista" is supported. Default is "pyvista".
        **kwargs : Any
            |kwargs|

        """
        if engine == "pyvista":
            plotter = self.pyvista_plotter(**kwargs)
            if plotter is None:
                return
            from cratermaker.constants import PYVISTA_SHOW_KWARGS

            plotter_kwargs = {k: v for k, v in kwargs.items() if k in PYVISTA_SHOW_KWARGS}
            plotter.show(**plotter_kwargs)
        else:
            raise ValueError(f"Engine '{engine}' is not supported for 3D plotting.")

        return

    def add_save_action(self, action: dict[str, dict]) -> None:
        """
        Add an action to the save_actions property of this component.

        Parameters
        ----------
        action : dict[str, dict]
            A dictionary where the keys are the names of actions that can be performed on this component (e.g. "plot") when calling the save function and the values are the arguments that should be passed to that action when it is called by the save function.
        """
        if not isinstance(action, dict):
            raise TypeError(
                "action must be a dictionary containing a key with a valid action for this component (e.g. 'plot') and the values are the arguments"
            )
        for action_name, args in action.items():
            if callable(action_name):
                action_method = action_name
            elif hasattr(self, action_name):
                action_method = getattr(self, action_name)
            else:
                raise ValueError(f"{action_name} is not a valid action for {self.name}")
            if not callable(action_method):
                raise TypeError(f"{action_name} is not a valid action for {self.name}")
            if not isinstance(args, dict):
                raise TypeError(
                    f"Arguments for action {action_name} must be a dictionary of keyword arguments to be passed to the {self.name}.{action_name}() method."
                )
        self._save_actions.append(action)
        return

    @property
    def save_actions(self) -> list[dict[str, dict]]:
        """
        A dictionary where the keys are the names of actions that can be performed on this component (e.g. "plot") when calling the save function and the values are the arguments that should be passed to that action when it is called by the save function.
        """
        return self._save_actions

    @save_actions.setter
    def save_actions(self, value: list[dict[str, dict]] | None) -> None:
        if value is None or (isinstance(value, list) and len(value) == 0):
            self._save_actions = []
            return
        if not isinstance(value, list):
            raise TypeError(
                "save_actions must be a list where each entry is a dictionary containing a key with a valid action for this component (e.g. 'plot') and the values are the arguments"
            )
        for entry in value:
            if not isinstance(entry, dict):
                raise TypeError(
                    "save_actions must be a list where each entry is a dictionary containing a key with a valid action for this component (e.g. 'plot') and the values are the arguments"
                )
            for action, args in entry.items():
                if callable(action):
                    action_method = action
                elif hasattr(self, action):
                    action_method = getattr(self, action)
                else:
                    raise ValueError(f"{action} is not a valid action for {self.name}")
                if not callable(action_method):
                    raise TypeError(f"{action} is not a valid action for {self.name}")
                if not isinstance(args, dict):
                    raise TypeError(
                        f"Arguments for action {action} must be a dictionary of keyword arguments to be passed to the {self.name}.{action}() method."
                    )
        self._save_actions = value

    @parameter
    def ask_overwrite(self):
        """
        Flag to indicate whether the user should be prompted to overwrite any old files or not.
        """
        return self._ask_overwrite

    @ask_overwrite.setter
    def ask_overwrite(self, value):
        if value is None:
            value = False
        if not isinstance(value, bool):
            raise TypeError("ask_overwrite must be a bool")
        self._ask_overwrite = value

    @property
    def quiet(self) -> bool:
        """Whether terminal progress bars are suppressed for this instance."""
        return bool(getattr(self, "_quiet", False))

    @quiet.setter
    def quiet(self, value: bool | None) -> None:
        object.__setattr__(self, "_quiet", bool(value))

    @parameter
    def sim_dir(self) -> Path:
        """
        Simulation output directory path.

        Returns
        -------
        Path
            The initialized simulation directory as a Path object. Will be a relative path if possible, otherwise will be absolute. If ``sim_dir`` was omitted (``None``), a managed temporary directory is created lazily so the current working directory is never polluted.
        """
        if self._simdir is None:
            p = Path(tempfile.mkdtemp(prefix="cratermaker_")).resolve()
            finalizer = weakref.finalize(self, _cleanup_temp_simdir, p)
            object.__setattr__(self, "_temp_dir", finalizer)
            object.__setattr__(self, "_simdir", p)
            _TEMP_SIMDIRS.add(p)
            _RESOLVED_SIMDIRS[id(p)] = p
        return self._simdir

    @sim_dir.setter
    def sim_dir(self, value) -> None:
        # Fast path: value is a Path that this setter already resolved (passed along from another component), so no filesystem calls are needed.
        if value is not None and _RESOLVED_SIMDIRS.get(id(value)) is value:
            self._simdir = value
            return

        if value is None:
            self._simdir = None
            return

        try:
            p = Path(value)
        except TypeError as e:
            raise TypeError("simdir must be a path-like object (str, Path, or None)") from e
        p.mkdir(parents=True, exist_ok=True)
        p = p.resolve()
        with contextlib.suppress(ValueError):
            p = p.relative_to(Path.cwd().resolve())
        self._simdir = p
        _RESOLVED_SIMDIRS[id(p)] = p
        return

    @property
    def simdir(self) -> Path:
        """Alias for :py:attr:`sim_dir`."""
        return self.sim_dir

    @simdir.setter
    def simdir(self, value) -> None:
        self.sim_dir = value

    @parameter
    def seed(self) -> int | None:
        """
        The random seed for the simulation RNG.

        Returns
        -------
        int or None
            The integer seed used to initialize the RNG, or None if not set.
        """
        return self._rng_seed

    @seed.setter
    def seed(self, value) -> None:
        if value is not None:
            if not isinstance(value, (int | np.integer)) or not 0 <= value < 2**64:
                raise TypeError("rng_seed must be an integer in [0, 2**64)")
            self._rng_seed = int(value)
        else:
            self._rng_seed = None

    @property
    def _is_temp_simdir(self) -> bool:
        """Whether this component is using an ephemeral managed temporary ``sim_dir``."""
        if getattr(self, "_temp_dir", None) is not None:
            return True
        if self._simdir is None:
            return True
        return self._simdir.resolve() in _TEMP_SIMDIRS

    @property
    def data_dir(self) -> Path:
        """
        The unified directory for machine-managed simulation data (``<sim_dir>/data``).

        Created lazily when data files are written.
        """
        return self.simdir / "data"

    @property
    def output_dir(self) -> Path | None:
        """
        The data directory for this component (``<sim_dir>/data`` by default).

        Falls back to a legacy component subdirectory (e.g. ``<sim_dir>/surface`` or ``<sim_dir>/counting``)
        when loading an older simulation whose ``data/`` directory does not yet exist. Created lazily when written.
        """
        if self._output_dir_name is None:
            return None
        target = self.simdir / self._output_dir_name
        legacy_name = getattr(self, "_legacy_output_dir_name", None)
        if not target.exists() and legacy_name is not None:
            legacy = self.simdir / legacy_name
            if legacy.exists():
                return legacy
        return target

    @property
    def export_dir(self) -> Path | None:
        """
        The directory for user-facing exported files (``<sim_dir>/exports`` when ``sim_dir`` is set, or the current working directory when ``sim_dir=None``).

        Created lazily when files are exported.
        """
        if self._export_dir_name is None:
            return None
        if self._is_temp_simdir:
            return Path.cwd()
        return self.simdir / self._export_dir_name

    @property
    def plot_dir(self) -> Path | None:
        """
        The unified directory for saved plots and animations (``<sim_dir>/plots``).

        Created lazily when plots are saved.
        """
        if self._plot_dir_name is None:
            return None
        return self.simdir / self._plot_dir_name

    @property
    def output_image_file_extension(self) -> str:
        """
        The file extension to use for output images.
        """
        return self._output_image_file_extension

    @output_image_file_extension.setter
    def output_image_file_extension(self, value: str):
        """
        Set the file extension to use for output images.

        Parameters
        ----------
        value : str
            The file extension to use for output images (e.g., "png", "jpg", "tif").
        """
        self._output_image_file_extension = value

    @property
    def output_file_pattern(self) -> list[str]:
        """
        Return a list of one or more file patterns that this component will generate when saved.

        This is used when reading save output files or when restting the components. Some components may generate multiple output files with different patterns (e.g. the observed and emplaced crater files generated by the counting component), so this should return a list of all patterns that are generated by this component. If the component does not generate any files, this should return an empty list.

        Returns
        -------
        list[str]
            A list of file patterns (e.g., ["surface*.nc"]) that this component will generate when saved.
            If the component does not generate any files, return an empty list.
        """
        return self._output_file_pattern

    @property
    def output_file_prefix(self) -> str | None:
        """
        Return the file prefix for this component's output files. This is used to identify the files generated by this component when reading saved output or resetting the component. If the component does not generate any files, this should return None.

        Returns
        -------
        str or None
            The file prefix (e.g., "surface") for this component's output files, or None if the component does not generate any files.
        """
        return self._output_file_prefix

    @property
    def output_file_extension(self) -> str | None:
        """
        Return the file extension for this component's output files. This is used to identify the files generated by this component when reading saved output or resetting the component. If the component does not generate any files, this should return None.

        Returns
        -------
        str or None
            The file extension (e.g., "nc") for this component's output files, or None if the component does not generate any files.
        """
        return self._output_file_extension

    @property
    def rng_seed(self) -> int | None:
        """Alias for :py:attr:`seed`."""
        return self.seed

    @rng_seed.setter
    def rng_seed(self, value) -> None:
        self.seed = value

    @property
    def rng(self):
        """
        The random number generator used for stochastic elements of the simulation.

        Returns
        -------
        cratermaker.Rng or None
            The RNG instance, or None if not initialized.
        """
        return self._rng

    @rng.setter
    def rng(self, value):
        self._rng = _resolve_rng(rng=value, rng_seed=self.rng_seed)

    @property
    def _rng_state(self) -> dict | None:
        return self._rng.state if self._rng is not None else None

    @parameter
    def rng_state(self):
        """
        The state of the random number generator.

        Returns
        -------
        dict or None
            A dictionary representing the RNG state, or None if the RNG is not initialized.
        """
        return self.rng.state if self.rng is not None else None

    @rng_state.setter
    def rng_state(self, value):
        # The state is applied to the existing generator, which the components share
        if value is not None and self.rng is not None:
            if not isinstance(value, dict):
                raise ValueError("rng_state must be a dictionary.")
            self.rng.state = value
        elif value is not None:
            self._rng = _resolve_rng(rng=None, rng_seed=self.rng_seed, rng_state=value)

    @property
    def common_args(self) -> CommonArgs:
        return CommonArgs(
            simdir=self.simdir,
            rng=self.rng,
            rng_seed=self.rng_seed,
            ask_overwrite=self.ask_overwrite,
            quiet=self.quiet,
        )

    @property
    def driver_to_extension_map(self) -> dict[str, str]:
        """A dictionary mapping valid export/from_file drivers for this component to the corresponding file extensions that can be used when exporting files with that driver."""
        return self._driver_to_extension_map

    @property
    def valid_drivers(self) -> list[str]:
        """A list of valid export/from_file drivers for this component."""
        return list(self._driver_to_extension_map.keys())

    @property
    def valid_extensions(self) -> list[str]:
        """A list of valid export/from_file file extensions for this component."""
        return list(self._driver_to_extension_map.values())


class _ComponentMeta(ABCMeta):
    """Metaclass that lets base component classes dispatch directly via ``Component(...)``."""

    def __call__(cls, *args: Any, **kwargs: Any):
        if "_registry" in cls.__dict__ and cls._registry and cls.__dict__.get("_dispatch_via_maker", True):
            return cls.maker(*args, **kwargs)
        return super().__call__(*args, **kwargs)


class ComponentBase(CratermakerBase, ABC, metaclass=_ComponentMeta):
    """
    Base class for components of the Cratermaker project.

    Defines the common parameters and methods for all components in the Cratermaker project, including the maker class that is used to select the correct component from user arguments.
    """

    _registry: dict[str, type[ComponentBase]] = {}

    def __init__(self, **kwargs: Any) -> None:
        """
        **Warning:** This object should not be instantiated directly. Instead, use the ``.maker()`` method.

        Parameters
        ----------
        **kwargs : Any
            |kwargs|
        """
        object.__setattr__(self, "_save_actions", {})
        super().__init__(**kwargs)

    def __str__(self) -> str:
        # Return just the name of the class
        base_class = type(self).__mro__[0].__name__
        return f"<{base_class}>\n"

    @classmethod
    def maker(
        cls,
        component: str | type[ComponentBase] | ComponentBase | None = None,
        **kwargs: Any,
    ) -> ComponentBase:
        """
        Initialize a component model with the given name or instance.

        Parameters
        ----------
        component : str or ComponentBase or None
            The name of the component to use, or an instance of ComponentBase. If None, it choose a default component.
        kwargs : Any
            |kwargs|

        Returns
        -------
        component
            An instance of the specified component model.

        Raises
        ------
        KeyError
            If the specified component name is not found in the registry.
        TypeError
            If the specified component type is not a string or a subclass of the component's base class.
        """
        _warn_deprecated_maker(cls)
        if component is None:
            component = cls.available()[0]  # Default to the first available component
        if isinstance(component, str):
            if component not in cls.available():
                raise KeyError(f"Unknown component model: {component}. Available models: {cls.available()}")
            return cls._registry[component](**kwargs)
        elif isinstance(component, type) and issubclass(component, ComponentBase):
            return component(**kwargs)
        elif isinstance(component, ComponentBase):
            return component
        else:
            raise TypeError(f"component must be a string or a subclass of component, not {type(component)}")

    @property
    def component_name(self):
        """
        The registered name of this component set by the @ComponentBase.register decorator.
        """
        return self._component_name

    @classmethod
    def register(cls, name: str):
        """
        Class decorator to register a component model component under the given key.
        """

        def decorator(subcls):
            subcls._component_name = name
            subcls._registry[name] = subcls
            return subcls

        return decorator

    @classmethod
    def available(cls) -> list[str]:
        """Return list of all registered catalogue names."""
        return list(cls._registry.keys())


def import_components(package_name: str, package_path: list[str], *, skip_private: bool = True) -> None:
    """
    Import all modules of a component package, optionally skipping private modules.

    Parameters
    ----------
    package_name : str
        The full name of the package (e.g., "cratermaker.components.component").
    package_path : list[str]
        The __path__ attribute of the package (usually just __path__).
    skip_private : bool, optional
        If True (default), skip modules whose names start with ``_``.
    """
    for _, module_name, _ in pkgutil.iter_modules(package_path):
        if skip_private and module_name.startswith("_"):
            continue
        importlib.import_module(f"{package_name}.{module_name}")


def _resolve_rng(
    rng: Rng | None = None,
    seed: int | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
) -> Rng:
    """Resolve or construct an :class:`Rng` without eagerly serializing ``rng.state``."""
    if seed is not None and rng_seed is not None and seed != rng_seed:
        raise ValueError("Specify only one of 'seed' or 'rng_seed', not both.")
    effective_seed = seed if seed is not None else rng_seed
    if rng is not None:
        if not isinstance(rng, Rng):
            raise ValueError(f"rng must be a cratermaker.Rng instance, not {type(rng).__name__}.")
        return rng
    try:
        rng = Rng(seed=None if effective_seed is None else int(effective_seed))
    except (OverflowError, TypeError, ValueError) as e:
        raise ValueError("Invalid rng_seed provided: it must be an integer in [0, 2**64).") from e
    if rng_state is not None:
        if not isinstance(rng_state, dict):
            raise ValueError("rng_state must be a dictionary.")
        try:
            rng.state = rng_state
        except Exception as e:
            raise ValueError(f"Invalid rng_state provided: {e}") from e
    return rng


def _rng_init(
    rng: Rng | None = None,
    seed: int | None = None,
    rng_seed: int | None = None,
    rng_state: dict | None = None,
    **kwargs: Any,
) -> tuple[Rng, dict]:
    """
    Initialize the random number generator (RNG).

    Parameters
    ----------
    rng : cratermaker.Rng, optional
        |rng|
    seed : int, optional
        |rng_seed|
    rng_seed : int, optional
        Deprecated alias for ``seed``.
    rng_state : dict, optional
        Set the rng_state of the RNG.

    Returns
    -------
    Rng
        The initialized RNG instance.
    dict
        The state of the RNG.

    Notes
    -----
    - If rng is provided, it is used directly and any input seed/rng_seed or rng_state is ignored.
    - If both seed/rng_seed and rng_state are provided, rng_state takes precedence.
    - If neither rng nor seed/rng_seed is provided, a new RNG is seeded from operating-system entropy.
    """
    resolved = _resolve_rng(rng=rng, seed=seed, rng_seed=rng_seed, rng_state=rng_state)
    return resolved, resolved.state


def _convert_for_yaml(obj):
    if isinstance(obj, dict):
        return {k: _convert_for_yaml(v) for k, v in obj.items()}
    elif isinstance(obj, list):
        return [_convert_for_yaml(v) for v in obj]
    elif isinstance(obj, tuple):
        return tuple(_convert_for_yaml(v) for v in obj)
    elif isinstance(obj, np.ndarray):
        return obj.tolist()
    elif isinstance(obj, (np.integer, np.floating)):
        return obj.item()
    elif isinstance(obj, Path):
        return str(obj)
    elif isinstance(obj, (str, int, float, bool)):
        return obj
    elif obj is None:
        return None
    else:
        return str(obj)


_COMMON_CONFIG_KEYS: frozenset[str] = frozenset(
    {"simdir", "sim_dir", "rng", "rng_seed", "seed", "rng_state", "ask_overwrite"}
)


def _to_config(obj, remove_common_args: bool = False, **kwargs: Any) -> dict[str, Any]:
    drop_keys = (_COMMON_CONFIG_KEYS | set(obj.common_args.__dict__)) if remove_common_args else frozenset()
    config = _convert_for_yaml(
        {name: getattr(obj, name) for name in obj._user_defined if name not in drop_keys and hasattr(obj, name)}
    )
    return {key: value for key, value in config.items() if value is not None}
