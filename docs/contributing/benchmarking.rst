.. _contributing-benchmarking:

************************
Benchmarking & Profiling
************************

Cratermaker includes a reproducible cross-release benchmarking and profiling harness in the top-level ``benchmarks/`` directory (``benchmarks/bench_releases.py`` and ``benchmarks/plot_bench.py``). It measures wall-clock runtime, peak resident memory (RSS), and output disk footprint across published PyPI releases, arbitrary Git revisions, and your current working tree.

Running Cross-Release Benchmarks
================================

Only Python 3.12+ and `uv <https://docs.astral.sh/uv/>`__ on ``PATH`` are required to drive ``bench_releases.py`` (plus ``matplotlib`` in the driver environment to render the summary figure):

.. code-block:: console

    # Default: compare the last 2 published PyPI releases + current working tree across all 8 tasks
    python benchmarks/bench_releases.py

    # Take the fastest of 3 interleaved repeats per task and version
    python benchmarks/bench_releases.py --repeat 3

    # Benchmark a proposed branch against main on specific tasks
    python benchmarks/bench_releases.py --versions git:main current --tasks global_sim local_mare

    # Compare specific historical releases
    python benchmarks/bench_releases.py --versions 2026.11.0a0 2026.12.0a0 current

    # Re-generate the comparison PNG from a saved JSON result file
    python benchmarks/bench_releases.py --plot benchmarks/results/bench_<timestamp>.json

Results are written to ``benchmarks/results/bench_<timestamp>.json`` alongside a 3-panel horizontal bar chart (``bench_<timestamp>.png``) comparing wall time, peak RSS memory, and simulation disk usage relative to the baseline version. ``benchmarks/results/`` is gitignored so local runs never clutter ``git status``.

Standard Benchmark Suite
========================

``bench_releases.py`` runs eight end-to-end workloads covering package startup, mesh generation, global and local cratered landscape evolution, storage reload, and multi-format export:

+----------------------+---------------------------+------------------------------------------------------------------------------------+
| Task ID              | Label                     | Workload Description                                                               |
+======================+===========================+====================================================================================+
| ``import``           | Import                    | ``import cratermaker`` through resolving ``cratermaker.Simulation``                |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``mesh_icosphere9``  | Icosphere mesh (gl=9)     | Generate and save a ``grid_level=9`` Voronoi icosphere (2,621,442 faces)           |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``mesh_hireslocal``  | Hireslocal mesh (20 m)    | Generate and save a 20 m/px, 15 km radius ``hireslocal`` mesh (~1.85M faces)       |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``global_sim``       | Global sim (gl=8, 5 iv)   | Lunar ``realmoon`` global run (4310–4290 Ma, 5 intervals) with QMC basins          |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``local_highlands``  | Local highlands (500 m)   | ``realmoon`` ``hireslocal`` (500 m/px, 250 km radius, 4200–4195 Ma, 5 intervals)   |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``local_mare``       | Local mare (20 m)         | ``realmoon`` ``hireslocal`` (20 m/px, 10 km radius, 3540–3530 Ma, 5 intervals)     |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``reload_and_read``  | Reload + read 6 iv        | Reload the saved ``global_sim`` directory and read all 6 saved intervals           |
+----------------------+---------------------------+------------------------------------------------------------------------------------+
| ``export``           | Export (global)           | Export interval 5 of ``global_sim`` to GeoTIFF, VTK mesh, and crater CSV           |
+----------------------+---------------------------+------------------------------------------------------------------------------------+

Fairness & Isolation Design
===========================

- **Isolated per-version virtual environments** (cached under ``~/.cache/cratermaker-bench/envs/``): Published versions are installed from their official PyPI wheels (recreate with ``--rebuild``), ``git:<ref>`` checks out a temporary Git worktree and compiles from source, and ``current`` compiles the working tree with the ``release`` profile on every run. Bytecode is compiled at install time (``--compile-bytecode``).
- **One fresh subprocess per measurement**: Each ``(repeat, task, version)`` step runs in an isolated child process launched from a clean scratch directory outside the repository. This prevents accidental imports from the working tree and ensures ``ru_maxrss`` reports the true peak RSS of that single task. An untimed warm-up import runs once per version beforehand so OS filesystem caches are populated equally.
- **Interleaved task order**: Within each repeat, every version runs task *k* before any version starts task *k + 1*, distributing thermal throttling or background system load evenly across versions.
- **Version-adaptive API shim**: ``_Api`` inspects each installed version's call signatures so both pre-2026.12 (``simdir``, ``rng_seed``, ``gridlevel``, ``pix``, ``ninterval``) and current (``sim_dir``, ``seed``, ``grid_level``, ``resolution``, ``n_intervals``) releases are invoked with their native argument names without deprecation-warning overhead.

.. note::

    Because the random number generator and crater scaling/morphology models evolve across releases, identical seeds do not produce identical crater sequences across versions. Simulation tasks record ``extra.n_emplaced`` and ``extra.n_observed`` in the output JSON so per-crater throughput can also be compared.

Profiling Python and Rust Hot Paths
===================================

Python ``cProfile`` Profiling
-----------------------------

Pass ``--profile`` to ``bench_releases.py`` to emit a ``cProfile`` ``.prof`` file for every ``(version, task)`` under ``~/.cache/cratermaker-bench/profiles/<version>/<task>.prof``:

.. code-block:: console

    python benchmarks/bench_releases.py --versions current --tasks local_mare --profile

Inspect the resulting ``.prof`` file with Python's built-in ``pstats`` module or `snakeviz <https://jiffyclub.github.io/snakeviz/>`__:

.. code-block:: console

    python -c "import pstats; p = pstats.Stats('$HOME/.cache/cratermaker-bench/profiles/current/local_mare.prof'); p.sort_stats('cumtime').print_stats(25)"

Rust CPU Profiling
------------------

Because PyO3 releases the GIL around ``cratermaker-components`` calls, ``cProfile`` attributes the entire Rust kernel execution time to the ``cratermaker.bindings.*`` call frame. To inspect line- and symbol-level time inside Rust:

1. Temporarily set ``debug = 1`` under ``[profile.release]`` in ``Cargo.toml`` and rebuild with ``maturin develop --release`` so DWARF line tables are emitted alongside ``opt-level = 3`` optimizations.
2. Profile a standalone Python workload with macOS **Instruments** (``xcrun xctrace record --template 'Time Profiler' --launch -- python my_workload.py``), Linux ``perf``, or `samply <https://github.com/mstange/samply>`__ (``samply record python my_workload.py``).
3. Revert ``debug = 1`` in ``Cargo.toml`` before committing.
