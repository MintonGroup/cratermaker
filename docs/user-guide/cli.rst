.. currentmodule:: cratermaker

.. _ug-cli:

######################
Command-Line Interface
######################

Installing Cratermaker provides a unified ``cratermaker`` command-line tool for inspecting, visualizing, and migrating saved simulations without writing boilerplate Python scripts. You can invoke it either as ``cratermaker <command> ...`` or via ``python -m cratermaker <command> ...``.

.. code-block:: console

    cratermaker --help
    cratermaker --version

Available subcommands:

- ``info`` — print summary metadata and storage statistics for a simulation directory.
- ``show3d`` — launch the interactive 3D PyVista viewer for a saved simulation.
- ``plot`` — generate or save a 2D hillshade or map plot of a saved simulation.
- ``gui`` — launch the native Rust 3D desktop workbench (``cratermaker-gui``).
- ``migrate`` — convert legacy NetCDF surface and counting outputs to Zarr v3 and Apache Parquet.

.. _ug-cli-info:

``cratermaker info``
====================

Displays target, surface, morphology, interval, and storage format details (Zarr v3 / Parquet vs. legacy NetCDF) along with disk usage. Reads metadata only, so it returns almost instantaneously even on large multi-million-face simulations.

.. code-block:: console

    cratermaker info /path/to/simdir

If ``simdir`` is omitted, the current working directory (``.``) is inspected.

.. _ug-cli-show3d:

``cratermaker show3d``
======================

Opens an interactive 3D PyVista window for a saved simulation, including fast in-place interval stepping when backed by ``surface.zarr``.

.. code-block:: console

    # Open the latest saved interval in interactive 3D
    cratermaker show3d /path/to/simdir

    # Start at interval 10, color by regolith thickness, hide crater overlays
    cratermaker show3d /path/to/simdir -i 10 -v regolith_thickness --no-counting

    # View the full superdomain of a HiResLocalSurface run
    cratermaker show3d /path/to/simdir --superdomain

Options:

- ``simdir`` — simulation directory (default: ``.``).
- ``-i, --interval INT`` — initial interval to display (default: latest).
- ``-v, --variable NAME`` — face variable used to color the surface.
- ``--cmap NAME`` — colormap name.
- ``--superdomain`` — display the full superdomain for ``hireslocal`` surfaces.
- ``--no-counting`` — disable observed crater overlays.
- ``--no-label`` — hide the simulation time label.
- ``--theme NAME`` — PyVista plot theme (default: ``cratermaker``).

.. _ug-cli-plot:

``cratermaker plot``
====================

Generates a 2D hillshade or map figure for a saved simulation interval.

.. code-block:: console

    # Show an interactive 2D hillshade of the latest interval
    cratermaker plot /path/to/simdir

    # Save a 2D map with observed craters to a file without opening a window
    cratermaker plot /path/to/simdir --style map --include-counting -o map.png --no-show

Options:

- ``simdir`` — simulation directory (default: ``.``).
- ``-i, --interval INT`` — interval to plot (default: latest).
- ``--style {hillshade,map}`` — plot style (default: ``hillshade``).
- ``-v, --variable NAME`` — face variable to plot.
- ``--cmap NAME`` — colormap name.
- ``-o, --output PATH`` — output image path (implies saving).
- ``--save`` — save the plot into the simulation's default plot directory.
- ``--no-show`` — suppress the interactive Matplotlib window (useful in scripts/headless environments).
- ``--superdomain`` — plot the full superdomain for ``hireslocal`` surfaces.
- ``--include-counting`` — overlay observed craters.
- ``--no-label`` — hide the simulation label.

.. _ug-cli-gui:

``cratermaker gui``
===================

Launches ``cratermaker-gui``, the standalone native 3D desktop simulation and visualization workbench built in Rust (``iced`` + ``wgpu``). When working from a source checkout (requires system GDAL >= 3.8), you can also build and run it directly with Cargo:

.. code-block:: console

    # Launch via the cratermaker CLI (forwards optional arguments to cratermaker-gui)
    cratermaker gui
    cratermaker gui --open /path/to/sim_dir

    # Or run directly from the repository root with Cargo
    cargo run --release -p cratermaker-gui -- --open /path/to/sim_dir

.. _ug-cli-migrate:

``cratermaker migrate``
=======================

Migrates legacy NetCDF simulation outputs (``surface/grid.nc``, ``surface/surface*.nc``, and ``counting/*_craters*.nc``) to the unified Rust-backed ``data/`` storage layout: ``data/grid.zarr``, ``data/surface.zarr`` (Zarr v3), and ``data/craters.parquet`` (Apache Parquet). Multiple simulation directories can be passed in a single invocation.

.. code-block:: console

    # Lossless, bit-exact migration of both surface and counting data
    cratermaker migrate /path/to/sim1 /path/to/sim2

    # Full verification of every interval, then delete legacy *.nc interval files
    cratermaker migrate /path/to/simdir --verify all --remove-legacy

    # Migrate only surface data with a 1e-4 m tolerance on intermediate deltas
    # (keyframes and the latest interval always remain bit-exact float64)
    cratermaker migrate /path/to/simdir --surface-only --precision 1e-4

Options:

- ``paths`` — one or more simulation directories (or ``surface/`` / ``counting/`` subdirectories) to migrate.
- ``--shard-size INT`` — maximum intervals per keyframe shard (default: ``50``; use ``0`` for unlimited).
- ``--precision FLOAT`` — optional tolerance (e.g., ``1e-4``) for intermediate surface elevation deltas; keyframes and the latest interval always remain strictly bit-exact ``float64``.
- ``--verify {sample,all,none}`` — verification level before finalizing (default: ``sample``).
- ``--remove-legacy`` — delete legacy per-interval ``*.nc`` files after verified migration (a legacy ``surface/grid.nc`` is converted to ``data/grid.zarr`` but never deleted).
- ``--overwrite`` — overwrite existing ``data/surface.zarr`` / ``data/craters.parquet`` stores if present.
- ``--surface-only`` — migrate only surface data (skip counting).
- ``--counting-only`` — migrate only counting data (skip surface).
- ``--quiet`` — disable progress bars.
