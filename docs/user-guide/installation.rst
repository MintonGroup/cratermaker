.. currentmodule:: cratermaker

.. _ug-installation:

################################
Getting Started with Cratermaker
################################

Cratermaker is designed to be both user-friendly and highly configurable, ensuring that users can start simulations quickly with reasonable defaults or tailor their simulations to specific needs. It is built to be highly modular, so many of the core components of Cratermaker can be run independently, outside of its core landscape evolution simulation.

Cratermaker is a Python package that requires **Python 3.12 or later** on macOS, Linux, and Windows. Its performance-critical numerical, mesh, and storage engines are written in Rust (built with `Maturin <https://www.maturin.rs/>`__). Pre-built wheels on PyPI include the compiled Rust extension, so you only need a Rust toolchain if you are installing from source or on a platform without a pre-built wheel.

.. Desktop installer tip disabled until code signing is set up.
   To re-enable, replace these two lines with ".. tip::".

    **Looking for the standalone 3D desktop GUI?** You can install **Cratermaker Desktop** directly using native ``.pkg`` (macOS Apple Silicon), ``.msi`` (Windows), ``.deb`` (Ubuntu/Debian), or ``.rpm`` (RHEL/Rocky/Fedora) installers without setting up Python—see :ref:`download`.

Normal Installation
===================

You can install Cratermaker using ``pip`` into a Python 3.12+ environment:

.. code-block:: console

    pip install cratermaker

Installing Cratermaker also provides the ``cratermaker`` command-line tool (see :ref:`ug-cli`).

.. note::

    Cratermaker is undergoing active development. You may want to update your installation periodically to get the latest features and bug fixes:

    .. code-block:: console

        pip install --upgrade cratermaker

.. _ug-installation-from-source:

Installing Cratermaker from Source
==================================

If you plan to contribute to Cratermaker, or want to try out the latest unreleased features, you can install Cratermaker from source from our `GitHub repository <https://github.com/MintonGroup/cratermaker>`__.

System prerequisites
--------------------

Building Cratermaker from source requires a **stable Rust toolchain** (Rust 2024 edition; automatically selected via ``rust-toolchain.toml`` when using ``rustup``). Installation instructions can be found in `the Rust documentation <https://www.rust-lang.org/tools/install>`__.

On Linux and macOS, ``pkg-config`` and OpenSSL development headers may also be required when compiling Rust crates from source:

Debian / Ubuntu Linux
^^^^^^^^^^^^^^^^^^^^^

.. code-block:: console

    sudo apt-get update
    sudo apt-get install pkg-config libssl-dev

Fedora / Red Hat Linux
^^^^^^^^^^^^^^^^^^^^^^

.. code-block:: console

    sudo dnf install pkgconf-pkg-config openssl-devel

macOS (Homebrew)
^^^^^^^^^^^^^^^^

.. code-block:: console

    brew install pkg-config openssl@3

Editable install
----------------

For development, install the package in editable mode from the root directory of the repository:

.. code-block:: console

    pip install -e .

To include optional test or documentation dependencies:

.. code-block:: console

    pip install -e ".[tests]"
    pip install -e ".[docs]"

If you plan to edit or add documentation gallery examples, install the repository's Git ``pre-commit`` hook so pre-rendered gallery caches are checked automatically before commits:

.. code-block:: console

    python buildscripts/install_hooks.py

Building documentation pages
----------------------------

The documentation pages are built using Sphinx. You can install the documentation dependencies with ``pip``:

.. code-block:: console

    pip install -r environments/requirements-docdev.txt

or create a conda development environment using:

.. code-block:: console

    conda env create -f environments/cratermaker-dev.yml

Once the documentation dependencies and an editable install of Cratermaker are in the same environment, build the HTML docs with:

.. code-block:: console

    cd docs
    make clean
    make rtdhtml

The built documentation will be in ``docs/_build/html``.

Automatically rebuild Rust components
-------------------------------------

The build backend for the Rust components is Maturin. Maturin provides an import hook that automatically recompiles the Rust extension when Rust source files change in an editable install:

.. code-block:: console

    pip install maturin_import_hook
    python -m maturin_import_hook site install

For more information, see the `Import Hook <https://www.maturin.rs/import_hook.html>`__ section of the Maturin documentation.

.. _ug-migrating-legacy-runs:

Migrating Legacy Simulations
============================

Cratermaker stores surface time series in a Rust-backed **Zarr v3** keyframe-sharded store (``data/surface.zarr``), grid topology in ``data/grid.zarr``, and crater counting records in **Apache Parquet** (``data/craters.parquet``). Older Cratermaker runs saved per-interval NetCDF files (``surface/surface*.nc``, ``counting/observed_craters*.nc``, and ``counting/emplaced_craters*.nc``).

Legacy NetCDF simulations created prior to 2026.12.0 remain readable automatically in Python (legacy ``grid.nc`` meshes are converted to ``grid.zarr`` on load and dense ``crater_id`` arrays are upgraded in memory), so existing read-only analysis scripts will continue to work. However, migrating legacy runs to the unified ``data/`` Zarr v3 and Parquet layout is required to resume runs, save new intervals or ragged per-face datasets, or open runs in ``cratermaker-gui``, and provides substantially smaller disk footprints, much faster interval stepping in :meth:`~Simulation.show3d`, and instant metadata inspection via ``cratermaker info``.

You can migrate one or more simulation directories using the ``cratermaker migrate`` command (see :ref:`ug-cli-migrate` for all options):

.. code-block:: console

    # Migrate both surface and counting data (default: bit-exact lossless, sample verification)
    cratermaker migrate /path/to/simdir

    # Migrate with full interval-by-interval verification and remove legacy *.nc files afterward
    cratermaker migrate /path/to/simdir --verify all --remove-legacy

.. note::

    A legacy ``surface/grid.nc`` is converted to the grid store ``data/grid.zarr`` (simulations with only ``grid.nc`` are also converted automatically when loaded), but ``grid.nc`` itself is **never** deleted by ``--remove-legacy``—only the per-interval ``surface*.nc`` and counting ``*_craters*.nc`` files are removed, and only after verification succeeds.

You can also invoke the migration utilities directly from Python:

.. code-block:: python

    from cratermaker import migrate_surface_storage, migrate_counting_storage

    migrate_surface_storage("/path/to/simdir", verify="all", remove_legacy=True)
    migrate_counting_storage("/path/to/simdir", verify="all", remove_legacy=True)

Common problems
===============

Make sure Rust is up to date
----------------------------

Cratermaker uses Rust 2024 edition. If building from source fails with an edition or compiler version error, update your Rust toolchain:

.. code-block:: console

    rustup update

If Cargo reports a lockfile or dependency resolution conflict after pulling new commits, updating the lockfile usually resolves it:

.. code-block:: console

    cargo update
