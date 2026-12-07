.. _contributing-testing-and-docs:

*********************************
Testing, Linting & Documentation
*********************************

Rust Tests and Lints
====================

Run the Rust workspace test suite and Clippy linter from the repository root:

.. code-block:: console

    cargo test --workspace
    cargo clippy --workspace --all-targets -- -D warnings

Rust Formatting (``cargo fmt``)
-------------------------------

All Rust code follows the standard ``rustfmt`` style (2024 style edition, configured in ``rustfmt.toml``), just as Ruff formats the Python side. Format the whole workspace, or check it without changing files as CI does:

.. code-block:: console

    cargo fmt --all
    cargo fmt --all --check

With the rust-analyzer VS Code extension, set it as the default ``[rust]`` formatter and enable ``editor.formatOnSave`` to format on every save.

.. note::

    If ``cargo clippy`` or ``cargo test`` needs to link ``cratermaker-py`` against a non-default virtual environment, set ``PYO3_PYTHON=$(which python)`` so PyO3 locates the active interpreter.

    On macOS ``arm64``, ``[profile.release]`` in ``Cargo.toml`` sets ``strip = "none"`` (and ``[tool.maturin]`` sets ``strip = false`` in ``pyproject.toml``) because post-link ``llvm-strip`` can leave ``LC_SYMTAB.stroff`` 4-byte rather than 8-byte aligned when ``IndirectSymbolTable`` has an odd entry count, causing ``dlopen`` ``LINKEDIT`` errors on macOS 27+. Release builds already compile without debug info (``debug = false``), so binary size is unaffected.

Python Tests (``pytest``)
=========================

Rebuild the compiled extension first whenever Rust sources have changed (``maturin develop --release`` runs the full suite ~6× faster than an unoptimized debug build):

.. code-block:: console

    maturin develop --release

    # Fast offline test suite (skips tests that download remote PDS/USGS rasters)
    pytest -m "not network"

    # Full test suite including live network DEM tests
    pytest

    # Single component test file
    pytest tests/components/test_morphology.py

Guidelines for writing new tests under ``tests/``:

- **Determinism**: Always pass an explicit ``seed=...`` (or ``cratermaker.Rng(seed=...)``) so stochastic tests never flake.
- **Temporary directories**: Use ``tempfile.TemporaryDirectory`` or pytest's ``tmp_path`` fixture rather than writing to fixed paths in the working directory.
- **Network marker**: Decorate any test that accesses remote URLs (PDS, USGS Astrogeology, etc.) with ``@pytest.mark.network`` so offline CI and sandboxed runs can deselect it cleanly with ``-m "not network"``.
- **Headless plotting**: Close Matplotlib figures (``plt.close("all")``) and PyVista plotters (``plotter.close()``) in ``tearDown`` / ``finally`` blocks.

Python Linting (``ruff``)
=========================

Ruff enforces import sorting, modern Python 3.12+ idioms, pathlib usage, bugbear checks, and NumPy docstring formatting across package code, tests, gallery examples, and benchmarks:

.. code-block:: console

    ruff check cratermaker tests examples benchmarks

All public classes, methods, functions, and ``@parameter`` properties should use **NumPy docstring style** (`Parameters`, `Returns`, `Raises`, `Notes`, `References`).

Building Documentation & Pre-Rendering Gallery Examples
=======================================================

Cratermaker's documentation lives in ``docs/`` and uses Sphinx, ``sphinx-book-theme``, ``sphinx-gallery``, and PyVista's ``offlineviewer`` directive.

Routine Local Documentation Builds
----------------------------------

When you edit ``.rst`` guides or Python docstrings without modifying ``examples/`` scripts, reuse the tracked ``docs/_prerendered/`` cache for a fast HTML build:

.. code-block:: console

    make -C docs html

To mirror Read the Docs' strict build flags (warnings treated as errors):

.. code-block:: console

    make -C docs rtdhtml

How Gallery Pre-Rendering Works
-------------------------------

Several gallery scripts under ``examples/`` run high-resolution global or regional landscape evolution simulations and export interactive 3D ``.vtksz`` scenes via ``show3d()``. Executing those simulations on Read the Docs would exceed container memory and timeout limits.

``docs/_exts/gallery_prerender.py`` solves this transparently:

1. **Managed examples**: Any script in ``examples/`` that calls ``show3d()`` or instantiates ``Simulation(...)`` with a full mesh is automatically managed (overridable per file with ``# cratermaker: prerender=true|false``).
2. **Local pre-rendering**: Running ``make -C docs prerender`` executes any new or modified example scripts and saves their normalized ``.rst``, ``.py.md5`` checksum, ``.ipynb``, ``.png`` thumbnails, and Git-LFS-tracked ``.vtksz`` scenes into ``docs/_prerendered/``.

   .. code-block:: console

       # Re-run only new or modified gallery examples and update docs/_prerendered/
       make -C docs prerender

       # Re-run a single example by number/substring filter
       make -C docs prerender EXAMPLE=1.2

       # Clean everything and rebuild all pre-rendered examples from scratch
       make -C docs clean
       rm -rf docs/_prerendered/* examples/*/simdata*
       make -C docs prerender

3. **Verification & pre-commit hook**: Run ``make -C docs check-prerender`` (or ``python docs/_exts/gallery_prerender.py --check``) to verify every managed example has a matching MD5, portable relative ``offlineviewer`` paths, and hydrated Git LFS assets. Installing the repository Git hook (``python buildscripts/install_hooks.py``) runs this check automatically on staged commits whenever files under ``examples/`` or ``docs/_prerendered/`` are staged.
