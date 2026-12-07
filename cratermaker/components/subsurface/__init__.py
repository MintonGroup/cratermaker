"""Subsurface material-tracking component for Cratermaker.

Provides ``Subsurface`` (top-level coordinator attached to ``Simulation``) and
re-exports ``CompositionModel`` from :mod:`cratermaker.components.subsurface.composition`.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import TYPE_CHECKING, Any

from cratermaker.components.subsurface.composition import CompositionModel
from cratermaker.core.base import ComponentBase

if TYPE_CHECKING:
    from cratermaker.components.surface import Surface

__all__ = ["CompositionModel", "Subsurface"]


class Subsurface(ComponentBase):
    """
    Top-level coordinator for subsurface material, thermal, and porosity models attached to a ``Surface``.
    """

    _registry: dict[str, type[Subsurface]] = {}

    def __init__(
        self,
        surface: Surface,
        models: Sequence[str] | str | bool = ("composition",),
        reset: bool = True,
        **kwargs: Any,
    ) -> None:
        super().__init__(reset=reset, **kwargs)
        self._surface = surface
        self._composition: CompositionModel | None = None

        if isinstance(models, bool):
            enabled = ["composition"] if models else []
        elif isinstance(models, str):
            enabled = [models.lower()]
        else:
            enabled = [str(m).lower() for m in models]
        self._enabled_models: list[str] = list(enabled)

        for name in enabled:
            if name == "composition":
                self._composition = CompositionModel(surface=surface)
            else:
                raise ValueError(
                    f"Unsupported subsurface sub-model {name!r}. Currently implemented: 'composition'."
                )

        if not reset and self._composition is not None:
            self._composition.load_from_surface()

        # Attach to surface so Morphology.form_craters can pass the Rust stack directly
        self._surface._subsurface = self

    @classmethod
    def maker(
        cls,
        subsurface: Subsurface | Sequence[str] | str | bool | None = None,
        surface: Surface | None = None,
        reset: bool = True,
        **kwargs: Any,
    ) -> Subsurface | None:
        """Create or return a ``Subsurface`` coordinator attached to ``surface``."""
        if subsurface is None or subsurface is False:
            return None
        if isinstance(subsurface, Subsurface):
            if surface is not None:
                subsurface._surface = surface
                surface._subsurface = subsurface
            return subsurface
        if surface is None:
            raise ValueError("surface must be provided when constructing Subsurface")
        return cls(surface=surface, models=subsurface, reset=reset, **kwargs)

    @property
    def component_name(self) -> list[str]:
        """Enabled subsurface sub-model names for YAML configuration serialization."""
        return list(self._enabled_models)

    @property
    def surface(self) -> Surface:
        """The Surface associated with this Subsurface."""
        return self._surface

    @property
    def composition(self) -> CompositionModel:
        """The depositional CompositionModel sub-model."""
        if self._composition is None:
            raise AttributeError("Composition sub-model is not enabled on this Subsurface")
        return self._composition

    def sync_to_surface(self) -> None:
        """Synchronize all active subsurface sub-models to ``surface.ragged`` before saving."""
        if self._composition is not None:
            self._composition.sync_to_surface()

    def reset(self, **kwargs: Any) -> None:
        """Reset active subsurface stacks to empty."""
        if self._composition is not None:
            mats = self._composition.materials
            self._composition = CompositionModel(surface=self._surface)
            for m in mats:
                self._composition.add_material(**m)

    def __str__(self) -> str:
        parts = ["<Subsurface>"]
        if self._composition is not None:
            parts.append(str(self._composition).rstrip())
        return "\n".join(parts) + "\n"
