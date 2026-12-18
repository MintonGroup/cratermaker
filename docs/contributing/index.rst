.. _contributing:

.. image:: ../_images/contributing_icon.svg
    :alt: Contributing
    :align: center
    :width: 300px
    :class: dark-light

***************************
Contributing to Cratermaker
***************************

Contributions of all kinds—bug reports, scientific model improvements, performance optimizations, documentation fixes, and new gallery examples—are welcome via our `GitHub repository <https://github.com/MintonGroup/cratermaker>`__, `Issues tracker <https://github.com/MintonGroup/cratermaker/issues>`__, and `Discussions <https://github.com/MintonGroup/cratermaker/discussions>`__.

Developer Guides
================

.. grid:: 1 1 2 2
    :gutter: 2

    .. grid-item-card:: Architecture & Design Principles
        :link: architecture
        :link-type: doc

        Repository layout, strict separation between Rust (``cratermaker-core``), PyO3 bindings (``cratermaker-py``), the standalone GUI (``cratermaker-gui``), and Python (``cratermaker``), storage formats, and reasonable defaults.

    .. grid-item-card:: Adding & Extending Components
        :link: components
        :link-type: doc

        How to implement and register new component models, define ``@parameter`` properties, add Rust kernels and ``.pyi`` type stubs, and wire API documentation.

    .. grid-item-card:: Testing, Linting & Documentation
        :link: testing-and-docs
        :link-type: doc

        Running ``cargo fmt``, ``cargo test``, ``cargo clippy``, ``pytest``, and ``ruff``, building Sphinx docs, and managing pre-rendered 3D gallery caches with Git LFS.

    .. grid-item-card:: Benchmarking & Profiling
        :link: benchmarking
        :link-type: doc

        Tracking cross-release wall time, peak RSS memory, and disk usage with ``benchmarks/bench_releases.py``, plus Python and Rust profiling workflows.

Quickstart Development Setup
============================

1. **Prerequisites**: Install **Python 3.12+**, the **stable Rust toolchain** (Rust 2024 edition via `rustup <https://rustup.rs/>`__), and `Git LFS <https://git-lfs.com/>`__, which stores the ``realmoon`` crater shape model (``hfield_model.nc``) and the documentation movies and pre-rendered 3D scenes. Install it before cloning and run ``git lfs install`` once; see :ref:`ug-installation-lfs-pointers` if files turn up as LFS pointers. See :ref:`ug-installation-from-source` for platform-specific system libraries.

2. **Clone and create a virtual environment**:

   .. code-block:: console

       git clone https://github.com/MintonGroup/cratermaker.git
       cd cratermaker
       git lfs pull
       python3 -m venv .venv
       source .venv/bin/activate
       pip install -e ".[tests,docs]"

3. **Install repository Git hooks** (verifies pre-rendered gallery caches stay synchronized before commits without clobbering Git LFS hooks):

   .. code-block:: console

       python buildscripts/install_hooks.py

4. **Recompile the Rust extension** after editing files under ``crates/``:

   .. code-block:: console

       # Fast incremental debug build for quick iteration
       maturin develop

       # Optimized release build (recommended before running full test suites, docs, or benchmarks)
       maturin develop --release

Pull Request Checklist
======================

Before opening a pull request against ``main``:

1. **Rust code is formatted, and lints & unit tests pass** with zero warnings:

   .. code-block:: console

       cargo fmt --all --check
       cargo clippy --workspace --all-targets -- -D warnings
       cargo test --workspace

2. **Python lints & unit tests pass**:

   .. code-block:: console

       ruff check cratermaker tests examples benchmarks
       pytest -m "not network"

3. **Type stubs match compiled bindings**: If you added, renamed, or removed any PyO3 functions, classes, or constants in ``crates/cratermaker-py/``, update ``cratermaker/bindings.pyi`` to match.
4. **Gallery pre-render cache is up to date**: If you modified any script under ``examples/``, run ``make -C docs prerender`` and verify ``python docs/_exts/gallery_prerender.py --check`` exits cleanly.
5. **Release notes**: Describe each user-visible change in a fragment in ``docs/changes/`` (see :ref:`contributing-changelog`), not in ``docs/whats-new.rst``.

.. _contributing-changelog:

Recording changes for the changelog
===================================

Don't edit ``docs/whats-new.rst`` in a pull request. Describe each user-visible change in its own small file in
``docs/changes/`` instead, so that pull requests never conflict over the changelog. Name the file
``+<short-name>.<type>.rst``, where ``<short-name>`` is anything unique (``+crater-loading``, say) and ``<type>`` is
the section it belongs in:

- ``feature``: New Features
- ``breaking``: Breaking Changes
- ``bugfix``: Bug Fixes
- ``performance``: Performance
- ``doc``: Documentation
- ``internal``: Internal Changes

Write one entry per file, as reStructuredText, without the leading ``-``, and end it with its issue and author as the
released entries do (``:issue:`208` `David Minton`_``). A pull request with several changes adds several fragments. The
documentation shows the entries under "Unreleased" at the top of :doc:`../whats-new`. At a release,
``uvx towncrier build --version X.Y.Z-alpha`` (the version without the leading ``v``) moves them into
``docs/whats-new.rst`` and deletes the fragments; ``uvx towncrier build --draft --version X.Y.Z-alpha`` shows what it
will write without changing anything.

.. toctree::
   :maxdepth: 2
   :hidden:

   architecture
   components
   testing-and-docs
   benchmarking
