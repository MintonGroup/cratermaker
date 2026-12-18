import datetime
import os
import sys
from pathlib import Path

os.environ.setdefault("CRATERMAKER_NO_PROGRESS", "1")

import pyvista
from pyvista.plotting.utilities.sphinx_gallery import DynamicScraper

import cratermaker

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information
project = "Cratermaker"
copyright = f"{datetime.datetime.now().year}, David A. Minton"
author = "David A. Minton"
version = cratermaker.__version__
release = version

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

# necessary when building the sphinx gallery
pyvista.BUILDING_GALLERY = True
pyvista.OFF_SCREEN = True
os.environ["PYVISTA_BUILDING_GALLERY"] = "true"

sys.path.insert(0, str(Path("_exts").resolve()))


# The changes since the last release are fragments in docs/changes (see docs/changes/README.rst). Render them with
# towncrier into _generated/unreleased.rst, which whats-new.rst includes, so the docs show them before the release.
def _write_unreleased_changes():
    import subprocess

    out = Path(__file__).parent / "_generated" / "unreleased.rst"
    out.parent.mkdir(exist_ok=True)
    try:
        result = subprocess.run(
            [sys.executable, "-m", "towncrier", "build", "--draft", "--version", "unreleased"],
            cwd=Path(__file__).parent.parent,
            capture_output=True,
            text=True,
            check=True,
        )
        text = result.stdout
    except (OSError, subprocess.CalledProcessError):
        text = ""
    out.write_text(text)


_write_unreleased_changes()

extensions = [
    "sphinx.ext.autodoc",
    "sphinx.ext.autosummary",
    "sphinx.ext.intersphinx",
    "sphinx.ext.extlinks",
    "sphinx.ext.mathjax",
    "sphinx.ext.napoleon",
    "sphinx.ext.viewcode",
    "sphinx.ext.doctest",
    "IPython.sphinxext.ipython_directive",
    "IPython.sphinxext.ipython_console_highlighting",
    "sphinx_copybutton",
    "sphinx_design",
    "sphinx_inline_tabs",
    "sphinx_gallery.gen_gallery",
    "gallery_prerender",
    "cratermaker_autodoc",
    "pyvista.ext.plot_directive",
    "pyvista.ext.viewer_directive",
    "sphinxcontrib.video",
    "matplotlib.sphinxext.plot_directive",
]

extlinks = {
    "issue": ("https://github.com/MintonGroup/cratermaker/issues/%s", "GH%s"),
    "pull": ("https://github.com/MintonGroup/cratermaker/pull/%s", "PR%s"),
    "discussion": ("https://github.com/MintonGroup/cratermaker/discussions/%s", "D%s"),
    "release": ("https://github.com/MintonGroup/cratermaker/releases/tag/%s", "%s"),
}


templates_path = ["_templates"]

# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
exclude_patterns = [
    "_build",
    "_generated",  # unreleased.rst is included by whats-new.rst, not a page of its own
    "changes",  # changelog fragments, rendered through _generated/unreleased.rst
    "_prerendered",
    "Thumbs.db",
    ".DS_Store",
    "**.ipynb_checkpoints",
    "download.rst",  # disabled until installer code signing is set up
]


# The name of the Pygments (syntax highlighting) style to use.
pygments_style = "sphinx"


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output


# Use Autodoc and Napolean for extracting docstrings
autosummary_generate = True
autodoc_typehints = "none"
napoleon_google_docstring = False
napoleon_numpy_docstring = True
napoleon_use_param = False
napoleon_use_rtype = False

autodoc_default_options = {
    "members": True,
    "undoc-members": False,
    "show-inheritance": True,
    "member-order": "bysource",
    "no-index-entry": True,
}
autoapi_generate_api_docs = False

# Run before every ipython block. DOCS_DIR lets blocks write into the source tree no matter which directory the build was
# launched from (sphinx-build runs from docs/, but Esbonio runs from the repository root).
ipython_execlines = [
    "import numpy as np",
    "import matplotlib.pyplot as plt",
    f"from pathlib import Path; DOCS_DIR = Path({str(Path(__file__).resolve().parent)!r})",
]

intersphinx_mapping = {
    "python": ("https://docs.python.org/3/", None),
    "numpy": ("https://numpy.org/doc/stable", None),
    "xarray": ("https://docs.xarray.dev/en/stable/", None),
    "uxarray": ("https://uxarray.readthedocs.io/en/latest/", None),
}

sphinx_gallery_conf = {
    "examples_dirs": "../examples",
    "gallery_dirs": "auto_examples",
    "filename_pattern": r"\.py",  # Allows all Python files to be found, not just ones that begin with `plot_`
    "image_scrapers": (DynamicScraper(), "matplotlib"),
    "matplotlib_animations": (True, "mp4"),
    # Within each folder, order the examples by their number (1.2 before 1.10; see _exts/gallery_sort.py)
    "within_subsection_order": "gallery_sort.example_number",
    # Run examples serially on Read the Docs (limited container RAM) and during high-res
    # pre-rendering so large meshes don't compete for memory across worker processes.
    "parallel": os.environ.get("READTHEDOCS") != "True" and os.environ.get("CRATERMAKER_PRERENDER") != "1",
}
html_theme = "sphinx_book_theme"
html_title = ""

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_css_files = ["style.css"]
html_js_files = ["download-detect.js"]
html_static_path = ["_static"]

html_context = {
    "github_user": "MintonGroup",
    "github_repo": "cratermaker",
    "github_version": "main",
    "doc_path": "docs",
}

# Theme options are theme-specific and customize the look and feel of a theme
# further.  For a list of options available for each theme, see the
# documentation.
html_theme_options = {
    "repository_url": "https://github.com/MintonGroup/cratermaker",
    "repository_branch": "main",
    "path_to_docs": "docs",
    "use_edit_page_button": True,
    "use_repository_button": True,
    "use_issues_button": True,
    "home_page_in_toc": False,
    "extra_footer": """<p>Development of Cratermaker was supported by NASA Lunar Data Analysis Program Grants <a href="https://www.usaspending.gov/award/ASST_NON_80NSSC21K1719_8000">#80NSSC21K1719</a> and <a href="https://www.usaspending.gov/award/ASST_NON_80NSSC25K7050_8000">#80NSSC25K7050</a><br>
    Theme by the <a href="https://ebp.jupyterbook.org">Executable Book Project</a></p>""",
    "logo": {
        "image_light": "_images/logos/Cratermaker_Social_Preview_light.svg",
        "image_dark": "_images/logos/Cratermaker_Social_Preview_dark.svg",
    },
    "show_toc_level": 4,
    "collapse_navigation": True,
    "navigation_depth": 2,
}


def html_page_context(app, pagename, templatename, context, doctree):
    # Disable edit button for docstring generated pages
    if "generated" in pagename:
        context["theme_use_edit_page_button"] = False


rst_prolog = """
.. |sim_dir| replace:: The main project simulation directory. If None, an ephemeral temporary directory is used and cleaned up automatically when the simulation closes.
.. |simdir| replace:: The main project simulation directory. If None, an ephemeral temporary directory is used and cleaned up automatically when the simulation closes.
.. |rng| replace:: A :py:class:`~cratermaker.core.rng.Rng` random number generator (a ChaCha8 stream computed in Rust). If None, a new generator is created using ``seed`` if it is provided.
.. |seed| replace:: The seed for the RNG, an integer in [0, 2**64). If None, a new RNG is seeded from operating-system entropy.
.. |rng_seed| replace:: The seed for the RNG, an integer in [0, 2**64). If None, a new RNG is seeded from operating-system entropy.
.. |rng_state| replace:: The state of the random number generator (the dict of :py:attr:`~cratermaker.core.rng.Rng.state`). If None, a new state is created.
.. |kwargs| replace:: Additional keyword arguments that are either ignored or passed to internal functions as needed.
.. |interval_export| replace:: The interval number to export. If None, all intervals currently saved will be exported. Default is None.
.. |ask_overwrite_methods| replace:: If True, the user will be prompted to confirm before overwriting any existing files. If False, existing files will be overwritten without confirmation. If None, the default behavior of the class will be used. This will only persist for the duration of the export, and will be reset to its original value afterwards.
.. |Simulation| replace:: :py:class:`~cratermaker.core.simulation.Simulation`
.. |sim.run| replace:: :py:meth:`Simulation.run() <cratermaker.core.simulation.Simulation.run>`
.. |sim.populate| replace:: :py:meth:`Simulation.populate() <cratermaker.core.simulation.Simulation.populate>`
.. |sim.emplace| replace:: :py:meth:`Simulation.emplace() <cratermaker.core.simulation.Simulation.emplace>`
.. |sim.measure_morphometry| replace:: :py:meth:`Simulation.measure_morphometry() <cratermaker.core.simulation.Simulation.measure_morphometry>`
.. |sim.show3d| replace:: :py:meth:`Simulation.show3d() <cratermaker.core.simulation.Simulation.show3d>`
.. |sim.pyvista_plotter| replace:: :py:meth:`Simulation.pyvista_plotter() <cratermaker.core.simulation.Simulation.pyvista_plotter>`
.. |sim.export| replace:: :py:meth:`Simulation.export() <cratermaker.core.simulation.Simulation.export>`
.. |sim.plot| replace:: :py:meth:`Simulation.plot() <cratermaker.core.simulation.Simulation.plot>`
.. |sim.labelmaker| replace:: :py:meth:`Simulation.labelmaker() <cratermaker.core.simulation.Simulation.labelmaker>`
.. |save_actions| replace:: :py:attr:`~cratermaker.core.base.CratermakerBase.save_actions`
.. |add_save_action| replace:: :py:meth:`~cratermaker.core.base.CratermakerBase.add_save_action`
.. |sim.smallest_crater| replace:: :py:attr:`~cratermaker.core.simulation.Simulation.smallest_crater`
.. |sim.largest_crater| replace:: :py:attr:`~cratermaker.core.simulation.Simulation.largest_crater`
.. |sim.quasimc_craters| replace:: :py:attr:`~cratermaker.core.simulation.Simulation.quasimc_craters`
.. |sim.quasimc_file| replace:: :py:attr:`~cratermaker.core.simulation.Simulation.quasimc_file`
.. |sim.quasimc_merge| replace:: :py:meth:`sim.quasimc_merge() <cratermaker.core.simulation.Simulation.quasimc_merge>`
.. |Production| replace:: :py:class:`~cratermaker.components.production.Production`
.. |NPF| replace:: :py:class:`~cratermaker.components.production.neukum.NeukumProduction`
.. |RobbinsProduction| replace:: :py:class:`~cratermaker.components.production.robbins.RobbinsProduction`
.. |ZahnleProduction| replace:: :py:class:`~cratermaker.components.production.zahnle.ZahnleProduction`
.. |KuiperBeltProduction| replace:: :py:class:`~cratermaker.components.production.kuiperbelt.KuiperBeltProduction`
.. |PowerLawProduction| replace:: :py:class:`~cratermaker.components.production.powerlaw.PowerLawProduction`
.. |production.function| replace:: :py:meth:`Production.function() <cratermaker.components.production.Production.function>`
.. |production.sample| replace:: :py:meth:`Production.sample() <cratermaker.components.production.Production.sample>`
.. |production.chronology| replace:: :py:meth:`Production.chronology() <cratermaker.components.production.Production.chronology>`
.. |production.compute_time| replace:: :py:meth:`Production.compute_time() <cratermaker.components.production.Production.compute_time>`
.. |production.age_from_D_N| replace:: :py:meth:`Production.age_from_D_N() <cratermaker.components.production.Production.age_from_D_N>`
.. |production.N_D_units| replace:: :py:attr:`~cratermaker.components.production.Production.N_D_units`
.. |production.N_conversion_factor| replace:: :py:attr:`~cratermaker.components.production.Production.N_conversion_factor`
.. |production.D_conversion_factor| replace:: :py:attr:`~cratermaker.components.production.Production.D_conversion_factor`
.. |production.quasimc_craters| replace:: :py:attr:`~cratermaker.components.production.Production.quasimc_craters`
.. |production.quasimc_file| replace:: :py:attr:`~cratermaker.components.production.Production.quasimc_file`
.. |production.quasimc_merge| replace:: :py:meth:`production.quasimc_merge() <cratermaker.components.production.Production.quasimc_merge>`
.. |Surface| replace:: :py:class:`~cratermaker.components.surface.Surface`
.. |LocalSurface| replace:: :py:class:`~cratermaker.components.surface.LocalSurface`
.. |HiResLocalSurface| replace:: :py:class:`~cratermaker.components.surface.hireslocal.HiResLocalSurface`
.. |surface.face_variables| replace:: :py:attr:`~cratermaker.components.surface.Surface.face_variables`
.. |Target| replace:: :py:class:`~cratermaker.components.target.Target`
.. |Crater| replace:: :py:class:`~cratermaker.components.crater.Crater`
.. |Crater.maker| replace:: :py:class:`~cratermaker.components.crater.Crater`
.. |Crater.from_file| replace:: :py:meth:`Crater.from_file() <cratermaker.components.crater.Crater.from_file>`
.. |crater.diameter| replace:: :py:attr:`~cratermaker.components.crater.CraterFixed.diameter`
.. |crater.projectile_diameter| replace:: :py:attr:`~cratermaker.components.crater.CraterFixed.projectile_diameter`
.. |crater.production_time| replace:: :py:attr:`~cratermaker.components.crater.CraterVariable.production_time`
.. |crater.production_ND| replace:: :py:attr:`~cratermaker.components.crater.CraterVariable.production_ND`
.. |crater.production_sequence| replace:: :py:attr:`~cratermaker.components.crater.CraterVariable.production_sequence`
.. |crater.time| replace:: :py:attr:`~cratermaker.components.crater.CraterFixed.time`
.. |Morphology| replace:: :py:class:`~cratermaker.components.morphology.Morphology`
.. |morphology.Crater| replace:: :py:attr:`~cratermaker.components.morphology.Morphology.Crater`
.. |BasicMoon| replace:: :py:class:`~cratermaker.components.morphology.basicmoon.BasicMoonMorphology`
.. |RealMoon| replace:: :py:class:`~cratermaker.components.morphology.realmoon.RealMoonMorphology`
.. |Counting| replace:: :py:class:`~cratermaker.components.counting.Counting`
.. |Projectile| replace:: :py:class:`~cratermaker.components.projectile.Projectile`
.. |Scaling| replace:: :py:class:`~cratermaker.components.scaling.Scaling`
.. |Subsurface| replace:: :py:class:`~cratermaker.components.subsurface.Subsurface`
.. |CompositionModel| replace:: :py:class:`~cratermaker.components.subsurface.CompositionModel`
"""
