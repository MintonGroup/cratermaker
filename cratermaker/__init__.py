"""
Copyright 2026 - David Minton.

This file is part of Cratermaker.

Cratermaker is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.  Cratermaker is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.  You should have received a copy of the GNU General Public License along with Cratermaker.  If not, see: https://www.gnu.org/licenses.
"""

import warnings

from cratermaker._version_utils import get_version

__version__ = get_version()

_COMPONENT_NAMES = ["crater", "counting", "morphology", "production", "projectile", "scaling", "surface", "target"]

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "Counting": ("cratermaker.components.counting", "Counting"),
    "Crater": ("cratermaker.components.crater", "Crater"),
    "Morphology": ("cratermaker.components.morphology", "Morphology"),
    "Production": ("cratermaker.components.production", "Production"),
    "Projectile": ("cratermaker.components.projectile", "Projectile"),
    "Scaling": ("cratermaker.components.scaling", "Scaling"),
    "Subsurface": ("cratermaker.components.subsurface", "Subsurface"),
    "Surface": ("cratermaker.components.surface", "Surface"),
    "LocalSurface": ("cratermaker.components.surface", "LocalSurface"),
    "Target": ("cratermaker.components.target", "Target"),
    "Simulation": ("cratermaker.core.simulation", "Simulation"),
    "cleanup": ("cratermaker.utils.general_utils", "cleanup"),
    "CratermakerTheme": ("cratermaker.utils.visualization_utils", "CratermakerTheme"),
    "migrate_counting_storage": ("cratermaker.utils.migrate_storage", "migrate_counting_storage"),
    "migrate_surface_storage": ("cratermaker.utils.migrate_storage", "migrate_surface_storage"),
}

__all__ = [
    "Simulation",
    "LocalSurface",
    "Subsurface",
    "cleanup",
    "CratermakerTheme",
    "__version__",
    "migrate_counting_storage",
    "migrate_surface_storage",
] + [n.capitalize() for n in _COMPONENT_NAMES]


def __getattr__(name: str):
    target = _LAZY_EXPORTS.get(name)
    if target is not None:
        import importlib

        mod = importlib.import_module(target[0])
        val = getattr(mod, target[1])
        globals()[name] = val
        return val
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


# This will suppress the warning issued by xarray starting in version 2023.12.0 about the change in the API regarding .dims
# The API change does not affect the functionality of the code, so we can safely ignore the warning
warnings.filterwarnings("ignore", category=FutureWarning, module="xarray")
warnings.filterwarnings("ignore", category=FutureWarning, module="uxarray")
warnings.filterwarnings("ignore", category=DeprecationWarning, module="geopandas._compat")
warnings.filterwarnings("ignore", category=RuntimeWarning, message="numpy.ndarray size changed")
warnings.filterwarnings("ignore", category=UserWarning, module="uxarray.grid.coordinates")
warnings.filterwarnings("ignore", category=DeprecationWarning, module="tqdm.std")
