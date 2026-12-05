.. _contributing-architecture:

********************************
Architecture & Design Principles
********************************

Cratermaker is a hybrid Python/Rust framework designed around strict separation of concerns, deterministic reproducibility, and physically grounded defaults.

Repository Layout
=================

.. code-block:: text

    cratermaker/
    ├── crates/
    │   ├── cratermaker-components/  # Pure, Python-agnostic Rust core library
    │   ├── cratermaker-py/          # Thin PyO3 / NumPy FFI binding crate -> cratermaker.bindings
    │   └── cratermaker-gui/         # Standalone GUI crate (currently a minimal stub)
    ├── cratermaker/                 # Python package
    │   ├── core/                    # CratermakerBase, ComponentBase, Rng, Simulation
    │   ├── components/              # Modular plug-in packages (target, surface, crater, ...)
    │   ├── utils/                   # SFD, plotting, storage migration, general utilities
    │   ├── cli.py                   # `cratermaker` command-line interface
    │   └── bindings.pyi             # Static type stubs for compiled Rust bindings
    ├── tests/                       # pytest unit and integration test suite
    ├── examples/                    # Sphinx-Gallery example scripts
    ├── docs/                        # Sphinx documentation & _prerendered gallery cache
    ├── benchmarks/                  # Cross-release performance & memory benchmark suite
    └── buildscripts/                # Versioning and Git hook installation scripts

Three-Layer Crate Separation
============================

1. ``crates/cratermaker-components`` (Pure Rust Core)
-----------------------------------------------------

All compute-intensive algorithms and storage codecs live in ``cratermaker-components``:

- **Zero Python coupling**: ``cratermaker-components`` must **never** depend on ``pyo3`` or ``numpy``. Array indices use native Rust ``usize`` slices (``&[usize]``), and fallible operations return ``Result<T, CratermakerError>`` (defined with ``thiserror`` in ``src/error.rs``).
- **Submodule organization**: Large domains are split into focused submodules—for example, ``subsurface::composition`` (``types``, ``age``, ``column``, ``physics``, ``stack``, ``io``, ``transport``), ``morphology::basicmoon`` (``params``, ``crater``, ``profile``, ``rays``, ``degradation``), ``surface`` (``geodesy``, ``grid``, ``kdtree``, ``meshgen``, ``ragged``, ``reference``, ``region``, ``diffusion``, ``slope``, ``noise``, ``storage``), and ``counting`` (``rim``, ``depthcount``, ``storage``). Shared Zarr/Parquet persistence helpers reside in ``storage_common.rs``.
- **Deterministic RNG**: All stochastic sampling in Rust uses ``ChaCha8Rng`` (via ``crate::rng::Rng``) with explicit seeds or serializable stream states so simulations are bit-reproducible across platforms and resumption intervals.

2. ``crates/cratermaker-py`` (PyO3 FFI Layer)
---------------------------------------------

``cratermaker-py`` compiles to the ``cratermaker.bindings`` extension module and is strictly a translation boundary:

- **No physics or domain defaults**: Default physical constants, scaling relationships, and numerical loops belong in ``cratermaker-components``, not in ``cratermaker-py``.
- **Release the GIL**: Any call into parallel Rayon loops, large array transformations, or Zarr/Parquet disk I/O must release Python's GIL via ``py.detach(|| ...)``.
- **Structured FFI inputs**: Avoid long positional tuples across the FFI boundary; use ``#[derive(FromPyObject)]`` structs with ``#[pyo3(from_item_all)]`` for multi-field batch jobs.
- **Error mapping**: Convert ``CratermakerError`` to idiomatic Python exceptions (``ValueError``, ``OSError``, ``RuntimeError``) via ``crate::convert::to_py_err``.
- **Type stubs**: Every exported submodule, class, method, function, and constant must have a matching signature in ``cratermaker/bindings.pyi``.

3. ``cratermaker/`` (Python Package)
------------------------------------

The Python layer provides the user-facing object model, configuration persistence, scientific catalogues, 2D/3D plotting, GIS export, and CLI:

- **Lazy top-level imports**: ``cratermaker/__init__.py`` uses PEP 562 ``__getattr__`` lazy loading so ``import cratermaker`` stays fast (~30 ms) without eagerly importing ``matplotlib``, ``pyvista``, ``geopandas``, or ``rasterio``. Defer heavy visualization and GIS imports to the methods that use them.
- **Private mixin submodules**: Every ``cratermaker/components/<pkg>/__init__.py`` calls ``import_components(__name__, __path__)`` (``skip_private=True``) to auto-discover registered component implementations. Internal helper or mixin modules inside component packages **must** begin with an underscore (e.g., ``_storage.py``, ``_export.py``, ``_plotting.py``, ``_raster.py``, ``_quasimc.py``) so ``import_components`` skips scanning them as plug-in models.

Simulation Directory & Storage Architecture
===========================================

A simulation directory (``sim_dir``) uses a consolidated layout:

- ``cratermaker.yaml``: Human-readable YAML configuration of all user-defined ``@parameter`` values and RNG state for deterministic resumption.
- ``data/grid.zarr``: Static UGRID spherical Voronoi mesh topology and precomputed geometric arrays.
- ``data/surface.zarr``: Rust-backed **Zarr v3** store holding time-varying surface fields (keyframes + byte-shuffled XOR-delta shards) and variable-length per-face ragged datasets (``ragged_shards/``, backing ``crater_id`` tags and ``CompositionStack`` stratigraphy).
- ``data/craters.parquet``: Rust-backed **Apache Parquet** store holding observed and emplaced crater catalogs across intervals.
- ``plots/`` and ``exports/``: Created lazily only when plots, animations, rasters, VTK meshes, or GIS vector files are written.

Principle of Reasonable Defaults
================================

All public components follow the **Principle of Reasonable Defaults**:

- Instantiating ``Simulation(target="Mars")`` or ``Simulation(target="Pluto")`` automatically selects literature-supported defaults that are mutually consistent across components:
  - **Inner solar system bodies** (``Mercury``, ``Venus``, ``Earth``, ``Moon``, ``Mars``, ``Phobos``, ``Deimos``, ``Ceres``, ``Vesta``) default to ``projectile="asteroids"`` and ``production="neukum"`` (using lunar/Martian crater chronologies where calibrated, or heliocentric/gravitational-focusing projectile flux multipliers on the remaining bodies).
  - **Outer planet satellites** default to ``projectile="comets"`` and ``production="zahnle"`` (Case A).
  - **Kuiper Belt objects** (``Pluto``, ``Charon``, ``Arrokoth``) default to ``projectile="comets"`` and ``production="kuiperbelt"``.
- **Custom targets** (user-defined bodies not in the solar system catalogue) infer surface material properties and transition scale type when ``target_material`` is given, and **explicitly require** ``projectile`` and ``production`` rather than silently applying lunar crater rates.
- **Target-scaled morphology transitions**: Models that depend on the simple-to-complex transition diameter query the active ``Scaling`` component rather than hardcoding lunar transition diameters in meters.
