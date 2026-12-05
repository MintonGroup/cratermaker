# Cratermaker Cross-Release Benchmarks

`bench_releases.py` benchmarks standardized Cratermaker workloads across published PyPI releases, arbitrary Git revisions, and the current working tree, writing structured JSON metrics and a 3-panel comparison figure (wall time, peak RSS memory, and output disk usage) to `benchmarks/results/`.

## Quick Start

```bash
# Default: compare the last 2 PyPI releases + current working tree across all 8 tasks
python benchmarks/bench_releases.py

# Take the fastest of 3 interleaved repeats per task and version
python benchmarks/bench_releases.py --repeat 3

# Compare specific versions or git refs on selected tasks
python benchmarks/bench_releases.py --versions 2026.11.0a0 2026.12.0a0 current --tasks global_sim local_mare
python benchmarks/bench_releases.py --versions git:main current

# Emit per-task cProfile .prof files under ~/.cache/cratermaker-bench/profiles/
python benchmarks/bench_releases.py --profile

# Re-render a comparison figure from an existing JSON result file
python benchmarks/bench_releases.py --plot benchmarks/results/bench_<stamp>.json
```

Only the Python standard library is required to drive the benchmark runner (`matplotlib` is used at the end if installed to render the PNG figure); `uv` must be available on `PATH` to provision isolated per-version virtual environments.

## Methodology & Fairness Guarantees

- **Isolated per-version environments** (`~/.cache/cratermaker-bench/envs/`): Published releases are installed from their PyPI wheels and cached across runs (`--rebuild` recreates them); `current` is compiled fresh from the working tree on every run using the same `--release` profile as published wheels. Bytecode is pre-compiled at install time (`--compile-bytecode`).
- **Fresh subprocess per measurement**: Each `(repeat, task, version)` run executes in its own child process started from a scratch directory outside the repository so peak RSS (`ru_maxrss`) and cold import timings are exact and never polluted by prior tasks or local source directories. An untimed warm-up import runs once per version before timing starts to populate OS file-system caches equally.
- **Interleaved execution**: Within each repeat, every version runs a given task before advancing to the next task, so slow machine-state drift (thermal throttling, background load) affects all versions equally. When `--repeat > 1`, the minimum wall time per task/version is reported.
- **Signature-aware API adapter**: Parameter names evolved in `2026.12` (`simdir` -> `sim_dir`, `rng_seed` -> `seed`, `gridlevel` -> `grid_level`, `pix` -> `resolution`, `ninterval` -> `n_intervals`). The worker inspects each installed version's call signatures and passes its native parameter names directly without triggering deprecation-warning paths.

## Benchmark Tasks

| Task ID | Label | Description |
| :--- | :--- | :--- |
| `import` | Import | `import cratermaker` through resolving `cratermaker.Simulation` |
| `mesh_icosphere9` | Icosphere mesh (`gl=9`) | Generate and save a `grid_level=9` global Voronoi icosphere (`2,621,442` faces) |
| `mesh_hireslocal` | Hireslocal mesh (`20 m`) | Generate and save a `20 m/px`, `15 km` radius `hireslocal` mesh (`~1.85M` faces) |
| `global_sim` | Global sim (`gl=8`, `5 iv`) | `Moon` `realmoon` global simulation (`4310–4290 Ma`) with quasi-MC basins (`docs/_static/qmc_input.csv`) |
| `local_highlands` | Local highlands (`500 m`) | `realmoon` `hireslocal` (`500 m/px`, `250 km` radius, `4200–4195 Ma`, `5` intervals) |
| `local_mare` | Local mare (`20 m`) | `realmoon` `hireslocal` (`20 m/px`, `10 km` radius, `3540–3530 Ma`, `5` intervals) |
| `reload_and_read` | Reload + read `6 iv` | Reload the saved `global_sim` directory and read all `6` intervals (`0..5`) |
| `export` | Export (`global`) | Export interval `5` of `global_sim` to GeoTIFF, VTK mesh, and crater CSV |

## Caveats

- **Stochastic stream evolution**: Because the RNG backend and crater scaling/morphology models evolve across releases, identical seeds do not produce identical crater draws across versions. Each simulation task records `extra.n_emplaced` and `extra.n_observed` in the output JSON so per-crater throughput can also be compared.
- **Per-driver export breakdown**: `export` records individual step timings under `extra.step_wall_s` (`surface_geotiff`, `surface_vtk`, `counting_csv`); drivers unsupported or broken in an older release are recorded as `"failed: ..."` without aborting the benchmark.

## Adding a Task

Add an entry to `TASKS` and a corresponding branch in `_task()` in `benchmarks/bench_releases.py`. Pass simulation arguments using current canonical names (`grid_level`, `resolution`, `n_intervals`) via `api.sim_kwargs(...)` and `api.run(...)` so older releases remain backward-compatible.
