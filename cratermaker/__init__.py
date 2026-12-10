"""
Copyright 2026 - David Minton.

This file is part of Cratermaker.

Cratermaker is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.  Cratermaker is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public License for more details.  You should have received a copy of the GNU General Public License along with Cratermaker.  If not, see: https://www.gnu.org/licenses.
"""

from cratermaker._version_utils import get_version
from cratermaker.constants import _COMPONENT_NAMES

__version__ = get_version()

_LAZY_EXPORTS: dict[str, tuple[str, str]] = {
    "Counting": ("cratermaker.components.counting", "Counting"),
    "MeasuredMorphometry": ("cratermaker.components.counting", "MeasuredMorphometry"),
    "MeasuredMorphometryBatch": ("cratermaker.components.counting", "MeasuredMorphometryBatch"),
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
    "Rng": ("cratermaker.core.rng", "Rng"),
    "cleanup": ("cratermaker.utils.general_utils", "cleanup"),
    "CratermakerTheme": ("cratermaker.utils.visualization_utils", "CratermakerTheme"),
    "migrate_counting_storage": ("cratermaker.utils.migrate_storage", "migrate_counting_storage"),
    "migrate_surface_storage": ("cratermaker.utils.migrate_storage", "migrate_surface_storage"),
    "ProgressBar": ("cratermaker.utils.progress", "ProgressBar"),
    "progress_bar": ("cratermaker.utils.progress", "progress_bar"),
}

__all__ = [
    "Simulation",
    "Rng",
    "Crater",
    "MeasuredMorphometry",
    "MeasuredMorphometryBatch",
    "LocalSurface",
    "cleanup",
    "CratermakerTheme",
    "__version__",
    "migrate_counting_storage",
    "migrate_surface_storage",
    "ProgressBar",
    "progress_bar",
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
