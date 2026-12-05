.. _contributing-components:

*****************************
Adding & Extending Components
*****************************

Every modeling domain in Cratermaker (:py:class:`~cratermaker.components.target.Target`, :py:class:`~cratermaker.components.surface.Surface`, :py:class:`~cratermaker.components.production.Production`, :py:class:`~cratermaker.components.projectile.Projectile`, :py:class:`~cratermaker.components.scaling.Scaling`, :py:class:`~cratermaker.components.morphology.Morphology`, :py:class:`~cratermaker.components.counting.Counting`, :py:class:`~cratermaker.components.crater.Crater`, and :py:class:`~cratermaker.components.subsurface.Subsurface`) inherits from :py:class:`~cratermaker.core.base.ComponentBase`.

Registering a New Component Model
=================================

1. **Create a non-underscored module** inside the target component package (for example, ``cratermaker/components/production/my_model.py``). Because ``__init__.py`` calls ``import_components(__name__, __path__)``, any non-private ``.py`` file in that folder is imported automatically when the component package loads.
2. **Decorate the class** with ``@<Component>.register("model_name")``:

   .. code-block:: python

       from __future__ import annotations

       from typing import Any
       import numpy as np
       from numpy.typing import ArrayLike, NDArray

       from cratermaker.components.production import Production
       from cratermaker.utils.general_utils import parameter


       @Production.register("my_model")
       class MyProductionModel(Production):
           """Short one-line summary in NumPy docstring format."""

           def __init__(
               self,
               flux_scale: float = 1.0,
               **kwargs: Any,
           ):
               object.__setattr__(self, "_flux_scale", None)
               super().__init__(**kwargs)
               self.flux_scale = flux_scale

           @parameter
           def flux_scale(self) -> float:
               """Dimensionless multiplier applied to the cumulative crater flux."""
               return self._flux_scale

           @flux_scale.setter
           def flux_scale(self, value: float) -> None:
               val = float(value)
               if val <= 0.0:
                   raise ValueError("flux_scale must be positive.")
               self._flux_scale = val

           def _csfd(self, diameter: ArrayLike) -> NDArray[np.float64]:
               d = np.asarray(diameter, dtype=np.float64)
               return self.flux_scale * 1e-6 * (d / 1000.0) ** -3.0

           def _chronology(self, age: ArrayLike) -> NDArray[np.float64]:
               return np.asarray(age, dtype=np.float64)

3. Once registered, users can construct the model directly via ``Production("my_model", flux_scale=2.0)`` or pass ``Simulation(production="my_model", flux_scale=2.0)``—``Simulation`` automatically inspects writable ``@parameter`` descriptors and ``__init__`` signatures across active components to forward matching keyword arguments.

``@parameter`` vs. ``@property`` Conventions
============================================

- Use ``@parameter`` (from ``cratermaker.utils.general_utils``) for **user-configurable settings** that should be recorded in ``cratermaker.yaml`` when set by the user. Always use **snake_case** canonical names (e.g., ``sim_dir``, ``seed``, ``grid_level``, ``resolution``, ``do_rays``).
- Use standard ``@property`` for **derived, read-only, or runtime state** (such as ``n_face``, ``escape_velocity``, or legacy deprecated aliases). If supporting a deprecated parameter alias, keep ``@parameter`` on the canonical name and delegate the alias getter/setter to the canonical property after calling ``_warn_deprecated(...)``.
- Forward ``**vars(self.common_args)`` when constructing child components so ``sim_dir``, ``rng``, ``seed``, ``rng_state``, and ``ask_overwrite`` remain shared across the simulation graph.

Handling ``"crater"`` vs. ``"projectile"`` Generators
=====================================================

Production functions in Cratermaker operate in one of two domains controlled by ``production.generator_type``:

- ``generator_type == "crater"``: ``production.function(diameter=D, ...)`` evaluates cumulative **final crater** number density :math:`N(>D)` directly.
- ``generator_type == "projectile"``: ``production.function(diameter=d_p, ...)`` evaluates cumulative **projectile** number density :math:`N(>d_p)`, and crater diameters are obtained through the active ``Projectile`` and ``Scaling`` models.

Any downstream code that integrates subpixel crater populations, regolith gardening, or analytical SFD curves over crater diameter **must** check ``production.generator_type`` and convert crater diameters to projectile diameters via ``scaling.final_to_transient`` + ``scaling.transient_to_projectile`` when ``generator_type == "projectile"``.

Adding a Compiled Rust Kernel
=============================

When adding performance-critical math or mesh operations:

1. **Implement and unit-test in** ``crates/cratermaker-components/src/``:
   - Accept plain Rust slices/structs and return ``Result<T, CratermakerError>``.
   - Add ``#[cfg(test)] mod tests`` in the same module to test edge cases, conservation invariants, and determinism directly with ``cargo test``.
2. **Expose in** ``crates/cratermaker-py/src/``:
   - Extract ``PyReadonlyArray*`` views before calling ``py.detach(|| ...)``, invoke the ``cratermaker-components`` function, map errors with ``.map_err(crate::convert::to_py_err)?``, and register the function/class in the submodule's ``PyModule``.
3. **Update type stubs**:
   - Add the corresponding signature to ``cratermaker/bindings.pyi``.
4. **Document in Sphinx**:
   - Add the new Python class/method to the corresponding ``docs/api/<component>.rst`` page. Note that ``docs/_exts/cratermaker_autodoc.py`` automatically lists registered component names on ``.maker`` docstrings and strips private ``_``-prefixed mixin bases from rendered class inheritance lists.
