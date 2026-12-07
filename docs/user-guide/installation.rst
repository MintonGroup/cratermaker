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

To also install the native 3D desktop GUI, add the ``gui`` extra. This installs the ``cratermaker-gui`` package of the same version, which is self-contained and needs no system GDAL:

.. code-block:: console

    pip install "cratermaker[gui]"

Then start the GUI by running ``cratermaker`` (or ``cratermaker gui``). See :ref:`ug-cli-gui`.

.. note::

    Cratermaker is undergoing active development. You may want to update your installation periodically to get the latest features and bug fixes:

    .. code-block:: console

        pip install --upgrade cratermaker

    With the GUI, upgrade both packages together:

    .. code-block:: console

        pip install --upgrade "cratermaker[gui]"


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

Git LFS
^^^^^^^

Some files in the repository are stored with `Git Large File Storage (Git LFS) <https://git-lfs.com/>`__ instead of in Git itself. This includes ``hfield_model.nc``, the crater shape model that the ``realmoon`` morphology needs at runtime, as well as the movies and 3D scenes used in the documentation. Install Git LFS **before** you clone the repository, and enable it once for your user account:

.. code-block:: console

    # Debian / Ubuntu
    sudo apt-get install git-lfs
    # Fedora / Red Hat
    sudo dnf install git-lfs
    # macOS (Homebrew)
    brew install git-lfs

    git lfs install

On Windows, Git LFS is included with `Git for Windows <https://gitforwindows.org/>`__.

Getting the source code
-----------------------

Clone the repository, then make sure the Git LFS files have been downloaded:

.. code-block:: console

    git clone https://github.com/MintonGroup/cratermaker.git
    cd cratermaker
    git lfs pull

The documentation media add a few hundred megabytes to the download. If you only need the Python package, you can skip them and download just the files the package needs:

.. code-block:: console

    GIT_LFS_SKIP_SMUDGE=1 git clone https://github.com/MintonGroup/cratermaker.git
    cd cratermaker
    git lfs pull --include="cratermaker/**"

.. warning::

    If Git LFS is missing when you clone, Git still succeeds, but each LFS file is replaced by a small text "pointer" file. Cratermaker then builds and installs without complaint and fails only when the missing file is first used. See :ref:`ug-installation-lfs-pointers` below for symptoms and the fix. For the same reason:

    - ``pip install git+https://github.com/MintonGroup/cratermaker.git`` only works if Git LFS is installed on the machine doing the install.
    - The "Download ZIP" source archives on GitHub may contain pointer files instead of the real files. Use ``git clone`` instead.

Editable install
----------------

For development, install the package in editable mode from the root directory of the repository:

.. code-block:: console

    pip install -e .

To include optional test or documentation dependencies:

.. code-block:: console

    pip install -e ".[tests]"
    pip install -e ".[docs]"

The editable install builds only the Python package. To also use the native desktop GUI with ``cratermaker gui``, build it separately from the repository root (requires a system GDAL >= 3.8; see :ref:`ug-cli-gui`):

.. code-block:: console

    cargo build --release -p cratermaker-gui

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

.. _ug-installation-lfs-pointers:

Files are Git LFS pointers instead of real data
-----------------------------------------------

If a source checkout was made without Git LFS, the ``realmoon`` morphology fails when it loads its crater shape model with an error like:

.. code-block:: text

    OSError: Unable to synchronously open file (file signature not found)

Gallery movies and 3D scenes in a local documentation build may also fail to load. To check, list the LFS files: a ``*`` after the ID means the real file is present, and a ``-`` means it is still a pointer:

.. code-block:: console

    git lfs ls-files

To fix it, install Git LFS (see `Git LFS`_ above), then download the files from the repository root and reinstall:

.. code-block:: console

    git lfs install
    git lfs pull
    pip install -e .

Make sure Rust is up to date
----------------------------

Cratermaker uses Rust 2024 edition. If building from source fails with an edition or compiler version error, update your Rust toolchain:

.. code-block:: console

    rustup update

If Cargo reports a lockfile or dependency resolution conflict after pulling new commits, updating the lockfile usually resolves it:

.. code-block:: console

    cargo update
