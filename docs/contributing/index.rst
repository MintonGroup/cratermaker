.. _contributing:

.. image:: ../_images/contributing_icon.svg
    :alt: Contributing
    :align: center
    :width: 300px
    :class: dark-light

***************************
Contributing to Cratermaker
***************************

Contributions of all kinds—bug reports, feature requests, documentation improvements, and code pull requests—are welcome via our `GitHub repository <https://github.com/MintonGroup/cratermaker>`__ and `Issues <https://github.com/MintonGroup/cratermaker/issues>`__ tracker.

Architecture Overview
=====================

Cratermaker is a hybrid Rust/Python project with a strict separation of concerns across three layers:

- ``crates/cratermaker-components``: Pure, Python-agnostic Rust library containing all performance-critical algorithms (geodesic mesh generation, spherical KD-trees, crater morphology and parallel emplacement, diffusive degradation, slope collapse, crater counting, subsurface stratigraphy, and Zarr v3 / Parquet storage). This crate has **no** dependency on ``pyo3`` or ``numpy``.
- ``crates/cratermaker-py``: Thin PyO3/NumPy FFI binding layer that marshals Python/NumPy arrays to and from ``cratermaker-components`` and releases the GIL (``py.detach``) around parallel Rust kernels.
- ``cratermaker/``: High-level Python package providing the user-facing component API, ``Simulation`` driver, scientific catalogues, visualization, and CLI.

Development Setup
=================

1. Install a **nightly Rust toolchain** (automatically selected by ``rust-toolchain.toml`` when using ``rustup``) and **Python 3.12+**. See :ref:`ug-installation-from-source` for system prerequisites.
2. Create a virtual environment and install Cratermaker with test and documentation dependencies:

   .. code-block:: console

       pip install -e ".[tests,docs]"

3. Rebuild the optimized Rust extension after Rust changes:

   .. code-block:: console

       maturin develop --release

Running Tests and Linters
=========================

Run the Rust unit test suite:

.. code-block:: console

    cargo test -p cratermaker-components

Run the Python unit test suite:

.. code-block:: console

    python -m unittest discover -s tests

Run Ruff to check Python formatting and linting:

.. code-block:: console

    ruff check cratermaker tests

Documentation
=============

To build the Sphinx HTML documentation locally:

.. code-block:: console

    cd docs
    make clean
    make rtdhtml

If you edit gallery examples, install the repository Git ``pre-commit`` hook so pre-rendered gallery caches stay synchronized:

.. code-block:: console

    python buildscripts/install_hooks.py
