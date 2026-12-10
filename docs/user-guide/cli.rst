.. currentmodule:: cratermaker

.. _ug-cli:

######################
Command-Line Interface
######################

Installing Cratermaker provides a unified ``cratermaker`` command-line tool for inspecting, visualizing, and migrating saved simulations without writing boilerplate Python scripts. You can invoke it either as ``cratermaker <command> ...`` or via ``python -m cratermaker <command> ...``.

.. code-block:: console

    cratermaker --help
    cratermaker --version

Running ``cratermaker`` with no command launches the desktop GUI, exactly like ``cratermaker gui`` (see :ref:`ug-cli-gui`).

Available subcommands:

- ``info`` — print summary metadata and storage statistics for a simulation directory.
- ``show3d`` — launch the interactive 3D PyVista viewer for a saved simulation.
- ``plot`` — generate or save a 2D hillshade or map plot of a saved simulation.
- ``gui`` — launch the native Rust 3D desktop workbench (``cratermaker-gui``); also what a bare ``cratermaker`` does.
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

Launches ``cratermaker-gui``, the native 3D desktop workbench for setting up, running and inspecting simulations, built in Rust (``iced`` + ``wgpu``). Running ``cratermaker`` with no command does the same. Any further arguments are passed on to ``cratermaker-gui``:

.. code-block:: console

    cratermaker gui
    cratermaker gui --open /path/to/sim_dir
    cratermaker gui --help

The GUI is a separate, optional package. Install the version that matches your Cratermaker with:

.. code-block:: console

    pip install "cratermaker[gui]"

The ``cratermaker-gui`` package is self-contained: GDAL, PROJ and their dependencies are built into the executable, and the data files they need ship with it, so it neither needs nor uses any other GDAL installed on your system. It also provides a ``cratermaker-gui`` command of its own.

If the GUI is not installed, ``cratermaker gui`` prints these installation instructions instead. It looks for the GUI in this order:

1. the ``cratermaker-gui`` package installed in the same Python environment;
2. a ``cratermaker-gui`` executable on your ``PATH``;
3. the ``target/release/`` and ``target/debug/`` folders of a Cratermaker source checkout.

To check that an installed GUI is complete without opening a window, run its self-test. With ``--url``, it also reads a remote raster over HTTPS, the way the GUI fetches online data:

.. code-block:: console

    cratermaker gui --self-test
    cratermaker gui --self-test --url https://planetarymaps.usgs.gov/mosaic/Phobos_ME_HRSC_DEM_Global_2ppd.tif

Real topography and other raster data
-------------------------------------

The GUI reads georeferenced rasters (GeoTIFF, PDS3, PDS4, ISIS3 and anything else GDAL opens) from files or from ``http(s)://`` URLs. A URL is read through GDAL's ``/vsicurl/`` network reader, which fetches only the parts of the file that are needed, so a small region of a large global map downloads quickly. Network problems (no connection, a missing file, a certificate error) are shown in the status bar.

- **DataSurface DEMs.** In the *Target & Surface Setup* dialog, a ``DataSurface`` takes its local DEMs from files (*Add DEM Files...*) or URLs (*Add URL*), and its superdomain DEM from a file or URL. On the Moon both may be left empty: building the grid then fetches the LOLA (Smith et al., 2010 [#smith_initial_2010]_) / SLDEM2015 (Barker et al., 2016 [#barker_new_2016]_) DEMs from the PDS that cover the local region at the resolution closest to the pixel size (which becomes the pixel size of the grid), and a global LOLA DEM for the superdomain, as the Python ``DataSurface`` does. This reproduces example :ref:`1.5 <sphx_glr_auto_examples_01-simulation_and_visualization_1.5-Kepler_crater_datasurface.py>`.
- **Raster Data panel.** In the left sidebar, *Raster Data* samples a raster onto the surface of the current simulation: onto its elevation (as ``Surface.update_elevation`` does with a raster; example :ref:`1.7 <sphx_glr_auto_examples_01-simulation_and_visualization_1.7-load_phobos_dem.py>`) or into a named data layer with a long name and units (as ``Surface.add_data``; example :ref:`1.9 <sphx_glr_auto_examples_01-simulation_and_visualization_1.9-Paint_with_PDS.py>`). It applies to the whole surface, the local region, or a cap or polygon drawn on the globe; replaces or adds to the existing values; and resamples with a B-spline of order 0 (nearest) to 5, as ``resampling_order`` does in Python. Points the raster does not cover, or where it has no data, keep their values. Each application is saved as a new interval, and data layers are listed among the scalar layers of the viewport, where points without data are drawn grey.

Building the GUI from source
----------------------------

``pip install -e .`` builds only the Python package, not the GUI. In a source checkout with a system GDAL (>= 3.8) installed, build the GUI once from the repository root, and ``cratermaker gui`` will find it under ``target/release/``:

.. code-block:: console

    cargo build --release -p cratermaker-gui

    # Or build and launch it in one step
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

References
==========

.. [#smith_initial_2010] Smith, D.E., Zuber, M.T., Neumann, G.A., Lemoine, F.G., Mazarico, E., Torrence, M.H., McGarry, J.F., Rowlands, D.D., Head, J.W., Duxbury, T.H., Aharonson, O., Lucey, P.G., Robinson, M.S., Barnouin, O.S., Cavanaugh, J.F., Sun, X., Liiva, P., Mao, D.-d., Smith, J.C., Bartels, A.E., 2010. Initial observations from the Lunar Orbiter Laser Altimeter (LOLA). Geophysical Research Letters 37, L18204. `doi:10.1029/2010GL043751 <https://doi.org/10.1029/2010GL043751>`_
.. [#barker_new_2016] Barker, M.K., Mazarico, E., Neumann, G.A., Zuber, M.T., Haruyama, J., Smith, D.E., 2016. A new lunar digital elevation model from the Lunar Orbiter Laser Altimeter and SELENE Terrain Camera. Icarus 273, 346-355. `doi:10.1016/j.icarus.2015.07.039 <https://doi.org/10.1016/j.icarus.2015.07.039>`_
