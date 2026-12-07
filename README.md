# Cratermaker
## Simulate the evolution of a landscape dominated by impact bombardment.

Cratermaker is a landscape evolution model that simulates the evolution of a planetary surface subjected to impact bombardment. It began as a modernized rewrite of the older [Cratered Terrain Evolution Model (CTEM)](https://github.com/MintonGroup/CTEM/) and now extends well beyond it with spherical geodesic meshes, realistic fresh crater morphologies, Quasi Monte Carlo emplacement, Rust-backed Zarr v3 / Parquet storage, and vertical subsurface stratigraphy and age-tracked material mixing. While its core function is as a planetary cratering landscape evolution model, its components can also be used independently for crater-to-impactor scaling, modeling inner and outer solar system production functions, extracting lunar elevation models, and more.

> **_Note_**: Cratermaker is under active development. Many default model parameters (morphology, ejecta scaling, diffusive degradation, and crater counting) are calibrated with lunar data and may not be accurate on other bodies without adjustment. Always verify model assumptions and results for your scientific application.

### Getting Started with Cratermaker

Cratermaker is designed to be both user-friendly and highly configurable, so you can start simulations in four lines of code or tailor every component to your specific needs:

```python
import cratermaker as cm

with cm.Simulation(target="Moon", grid_level=6, seed=42) as sim:
    sim.run(age=4000)
    sim.show3d("elevation")
```

To persist results to disk and resume later:

```python
sim = cm.Simulation(sim_dir="my_run", grid_level=6, overwrite=True)
for step in sim.iter_run(age=4000, n_intervals=4):
    print(f"Interval {step}: t={sim.time:.0f} Myr, observed={sim.n_observed}")

# Resume later:
sim = cm.Simulation.load("my_run")
```

Cratermaker requires **Python 3.12 or later** on macOS, Linux, and Windows. Its performance-critical numerical, mesh, morphology, subsurface, and storage engines are written in Rust (built with [Maturin](https://www.maturin.rs/)). Pre-built wheels on PyPI include the compiled Rust extension, so you only need a Rust toolchain if you are installing from source.

### Normal Installation

Install Cratermaker using `pip` into a Python 3.12+ environment:

```sh
pip install cratermaker
```

To upgrade to the latest release:

```sh
pip install --upgrade cratermaker
```

### Installing Cratermaker from Source

If you plan to contribute to Cratermaker or want to try unreleased features, clone the [GitHub repository](https://github.com/MintonGroup/cratermaker).

Install [Git LFS](https://git-lfs.com/) before cloning (and run `git lfs install` once). The `realmoon` crater shape model (`hfield_model.nc`) and the documentation media are stored in Git LFS. Without it, the clone contains small pointer files in their place, and `realmoon` fails with `OSError: Unable to synchronously open file (file signature not found)`. Run `git lfs pull` in the repository to fix an existing clone. For the same reason, `pip install git+https://...` needs Git LFS on the installing machine.

```sh
git clone https://github.com/MintonGroup/cratermaker.git
cd cratermaker
git lfs pull
```

Building from source requires a **stable Rust toolchain** (Rust 2024 edition; automatically selected via `rust-toolchain.toml` when using `rustup`). Installation instructions for your operating system are in [the Rust documentation](https://www.rust-lang.org/tools/install).

For development, install the package in editable mode from the repository root:

```sh
pip install -e .
```

Or build the optimized Rust extension directly into your active virtual environment with Maturin:

```sh
maturin develop --release
```

#### Native 3D Desktop Workbench (`cratermaker-gui`)

Source checkouts also include `cratermaker-gui`, a standalone cross-platform 3D simulation and visualization workbench built in pure Rust (`iced` + `wgpu`) on top of `cratermaker-core` (requires a system GDAL >= 3.8 installation). Launch it from the repository root with:

```sh
cargo run --release -p cratermaker-gui
```

or via the CLI (`cratermaker gui`).

#### Building documentation pages

The documentation is built with Sphinx. Install the documentation dependencies using `pip`:

```sh
pip install -r environments/requirements-docdev.txt
```

or create a conda development environment:

```sh
conda env create -f environments/cratermaker-dev.yml
```

With the documentation dependencies and an editable install of Cratermaker in the same environment, build the HTML docs:

```sh
cd docs
make clean
make rtdhtml
```

The built documentation will be in `docs/_build/html`.

#### Automatically rebuild Rust components

Maturin provides an import hook that automatically recompiles the Rust extension when Rust source files change in an editable install:

```sh
pip install maturin_import_hook
python -m maturin_import_hook site install
```

See the [Import Hook](https://www.maturin.rs/import_hook.html) section of the Maturin documentation for details.

### Common Problems

#### Make sure Rust is up to date

Cratermaker uses Rust 2024 edition on the stable toolchain (`rust-toolchain.toml`). If building from source fails with a compiler version error, update your toolchain:

```sh
rustup update stable
```

If Cargo reports a lockfile or dependency resolution conflict after pulling new commits, update the lockfile:

```sh
cargo update
```

### Documentation

For full guides, examples, and API reference, see the [Cratermaker documentation](https://cratermaker.readthedocs.io/en/latest/).
