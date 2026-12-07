.. _history:

######################
History of Cratermaker
######################

Cratermaker is the newest in a line of cratering codes that goes back more than twenty years. It began as a homework problem, became the Cratered Terrain Evolution Model (CTEM), and was eventually rebuilt from scratch as Cratermaker. This page is a short illustrated timeline of that history, told mostly through the pictures and movies the codes made along the way.

The clearest way to follow the story is through how each code represented a planetary surface:

- **2004–2010:** a flat map recording which crater covers each pixel;
- **2008–2023:** a square elevation grid that wraps around at its edges;
- **2020 onward:** craters with realistic, procedurally textured shapes;
- **2023 onward:** a mesh covering a whole sphere.


2004: A homework problem
========================

As a graduate student at the University of Arizona's Lunar and Planetary Laboratory (LPL), Jim Richardson wrote a cratering model in FORTRAN 77, with an IDL front end, as his solution to a homework assignment in Jay Melosh's Planetary Surface Processes class. Richardson developed it further for his dissertation on impact-induced seismic shaking of asteroids, and used it to model the surface of 433 Eros (`Richardson et al. 2004 <https://doi.org/10.1126/science.1104731>`__; `Richardson et al. 2005 <https://doi.org/10.1016/j.icarus.2005.07.005>`__).

The model had no topography. It placed craters at random on a square grid and recorded in each pixel which crater covered it.


2007–2008: To the Moon
======================

In 2007 David Minton, then a PhD student at LPL, adapted Richardson's code to the Moon to study the Late Heavy Bombardment. The movie below was shown on a 2008 poster by Minton, Strom and Malhotra. It is a good picture of what the original code looked like: each color is a crater, colored by size, and the plot on the right is the growing crater size distribution.

.. video:: _images/history/2008-09_lpi-lhb-poster-craters.mp4
   :poster: _static/history/2008-09_lpi-lhb-poster-craters_poster.png
   :alt: Craters accumulating on a square lunar domain, drawn as a map of crater IDs colored by size
   :caption: A lunar bombardment run of the original model (2008).
   :align: center
   :width: 640
   :preload: none


2008–2012: CTEM gets topography
===============================

Richardson expanded the model into the **Cratered Terrain Evolution Model (CTEM)**. The name first appeared in 2008, and CTEM was described in `Richardson (2009) <https://doi.org/10.1016/j.icarus.2009.07.029>`__. CTEM tracked a real elevation grid, along with regolith depth, ejecta and seismic shaking, and counted craters automatically. Richardson's four-panel IDL display became the standard way to watch a run. Richardson and Minton used CTEM to study the cratering records of Saturn's icy moons.

.. video:: _images/history/2010-11_jim-f77-ctem-mimas.mp4
   :poster: _static/history/2010-11_jim-f77-ctem-mimas_poster.png
   :alt: The CTEM IDL display for a simulation of Mimas, with a shaded-relief elevation map and crater statistics
   :caption: Richardson's FORTRAN 77 CTEM simulating Mimas (2010).
   :align: center
   :width: 560
   :preload: none

.. figure:: _images/history/2012-03_rhea-f77-ctem-idl-display.png
   :alt: One frame of the CTEM IDL display for a simulation of Rhea
   :align: center
   :width: 640

   A CTEM run for Rhea (2012): 1,710,827 craters produced, 4,784 countable.


2012–2015: A modern Fortran rewrite
===================================

In 2012, at Purdue University, Minton rewrote CTEM in Fortran 90/2003, parallelized it with OpenMP, and kept the IDL front end. Crater counting was calibrated against human crater counts by Caleb Fassett, and CTEM reproduced Gault's (1970) classic counts of Sinus Medii. With these tools, `Minton, Richardson & Fassett (2015) <https://doi.org/10.1016/j.icarus.2014.10.018>`__ showed that main-belt asteroids alone cannot explain the Moon's ancient highland craters.

.. video:: _images/history/2012-10_ctem-simple-lunar.mp4
   :poster: _static/history/2012-10_ctem-simple-lunar_poster.png
   :alt: The rewritten CTEM bombarding a lunar surface until it is saturated with craters
   :caption: The rewritten CTEM on a lunar surface (2012).
   :align: center
   :width: 560
   :preload: none

.. figure:: _images/history/2014-02_ctem-developed-by-richardson-minton-slide.png
   :alt: A 2014 title slide reading "CTEM: The Cratered Terrain Evolution Model, developed by Jim Richardson & David Minton"
   :align: center
   :width: 560

   How CTEM was introduced in talks in 2014.

.. video:: _images/history/2014-08_ctem-sinus-medii-gault1970-counts.mp4
   :poster: _static/history/2014-08_ctem-sinus-medii-gault1970-counts_poster.png
   :alt: A shaded-relief CTEM surface filling with craters next to its crater size distribution
   :caption: Reproducing Gault's (1970) crater counts in Sinus Medii (2014).
   :align: center
   :width: 720
   :preload: none

.. figure:: _images/history/2014-10_ctem-global-lunar-megabasins.png
   :alt: A color-shaded elevation map of a lunar-scale CTEM simulation with overlapping giant basins
   :align: center
   :width: 480

   A lunar-scale CTEM run with overlapping giant basins (2014).


2015–2019: Regolith, rays and degradation
=========================================

CTEM grew new physics with each project. Ya-Huei Huang added tracking of where surface material comes from, and a model of distal ejecta rays (`Huang et al. 2017 <https://doi.org/10.1002/2016JE005160>`__; `Huang et al. 2018 <https://doi.org/10.1029/2018GL077254>`__). A "superdomain" let craters outside the simulated region throw ejecta into it. New models of how craters are worn down let CTEM reproduce the crater counts observed on the lunar maria (`Minton et al. 2019 <https://doi.org/10.1016/j.icarus.2019.02.021>`__).

The pair of movies below shows the difference the degradation model made. Without it, small craters pile up far beyond what is seen on the Moon. With it, their numbers level off at the observed equilibrium.

.. grid:: 1 1 2 2
   :gutter: 2

   .. grid-item::

      .. video:: _images/history/2016-10_dps-toomanycraters.mp4
         :poster: _static/history/2016-10_dps-toomanycraters_poster.png
         :alt: A CTEM run without extra degradation, in which small craters exceed the observed equilibrium
         :caption: Too many craters.
         :width: 100%
         :align: center
         :preload: none

   .. grid-item::

      .. video:: _images/history/2016-10_dps-justenoughcraters.mp4
         :poster: _static/history/2016-10_dps-justenoughcraters_poster.png
         :alt: A CTEM run with sub-pixel degradation, in which small-crater counts level off at equilibrium
         :caption: Just enough craters.
         :width: 100%
         :align: center
         :preload: none

.. video:: _images/history/2017-05_minton2019-fe10-rays-equilibrium.mp4
   :poster: _static/history/2017-05_minton2019-fe10-rays-equilibrium_poster.png
   :alt: A CTEM surface degraded by distal ejecta rays, with its crater counts compared to observations
   :caption: The degradation model of Minton et al. (2019), in which distal ejecta rays wear down the surface.
   :align: center
   :width: 720
   :preload: none

.. figure:: _images/history/2017-08_nimps-ctem-fortran90-openmp-superdomain.png
   :alt: Two 2017 slides describing CTEM as a Fortran 90 Monte Carlo code and showing the domain inside a larger superdomain
   :align: center
   :width: 720

   CTEM as described in 2017, and the superdomain idea.

The user interface changed as well. In 2016 Matt Route wrote a Python driver to run alongside the IDL one, and in 2019 it was updated to Python 3. The code moved into version control (SVN in 2015, GitHub in 2017).


2019: The limits of the flat square grid
========================================

By 2019 the original design was showing its age. A simulation was a flat square that wrapped around at its edges, which made large craters and long-range ejecta awkward to handle. A 2019 talk on the future of CTEM listed the problems and proposed the fixes that eventually led to Cratermaker: a Python-first code and a mesh that covers a sphere.

.. figure:: _images/history/2019-07_future-of-ctem-slides.png
   :alt: Two 2019 slides: a history of CTEM's development, and a list of proposed improvements including switching to Python and to a spherical mesh
   :align: center
   :width: 720

   From the 2019 talk "The future of the Cratered Terrain Evolution Model".


2020–2022: Realistic craters and quasi-Monte Carlo
==================================================

CTEM's craters had smooth, idealized shapes. In 2020 a module based on Perlin noise gave them realistic, rough rims, walls and floors, and Jun Du's spectral analysis of fresh lunar craters put that roughness on a measured footing. Austin Blevins added a "quasi-Monte Carlo" mode in which the largest basins are placed where they really are on the Moon, while smaller craters remain random (`Blevins et al. 2025 <https://doi.org/10.1029/2024JE008722>`__). Meanwhile, Richardson continued developing his own fork of the code for small bodies.

.. video:: _images/history/2020-04_perlin-octave-buildup.mp4
   :poster: _static/history/2020-04_perlin-octave-buildup_poster.png
   :alt: A noise-based terrain built up one octave at a time, from smooth to rough
   :caption: The Perlin noise terrain model, built up one octave at a time (2020).
   :align: center
   :width: 480
   :preload: none

.. grid:: 1 1 2 2
   :gutter: 2

   .. grid-item::

      .. video:: _images/history/2021-10_blevins-quasi-mc-anim.mp4
         :poster: _static/history/2021-10_blevins-quasi-mc-anim_poster.png
         :alt: A quasi-Monte Carlo CTEM run with real lunar basins and random smaller craters
         :caption: Quasi-Monte Carlo: real basins, random small craters (2021).
         :width: 100%
         :align: center
         :preload: none

   .. grid-item::

      .. video:: _images/history/2021-11_ctem-global-realistic-6160km.mp4
         :poster: _static/history/2021-11_ctem-global-realistic-6160km_poster.png
         :alt: A 6160 km square CTEM domain with realistically textured basins and complex craters
         :caption: Realistic craters on a 6160 km square, about the Moon's surface area (2021).
         :width: 100%
         :align: center
         :preload: none


2023–2024: Cratermaker begins
=============================

Cratermaker's first commit was made on 23 October 2023. It was a clean-sheet redesign of CTEM: a Python package that anyone could install, built on a mesh that covers a whole sphere, escaping what its first poster called "the tyranny of the flat square grid." The first prototypes used JIGSAW meshes. By late 2024 Cratermaker had moved to icosphere meshes handled with `UxArray <https://uxarray.readthedocs.io>`__. Cratermaker was first presented at LPSC in 2024 (Minton 2024, #2462), with the tagline "Cratermaker is CTEM on Easy Mode."

.. grid:: 1 1 3 3
   :gutter: 2

   .. grid-item::

      .. figure:: _images/history/2023-11_cratermaker-jigsaw-sphere-mesh.png
         :alt: A wireframe triangulated sphere mesh
         :width: 100%

         One of the first meshes (Nov 2023).

   .. grid-item::

      .. figure:: _images/history/2023-11_cratermaker-lumpy-moon.png
         :alt: A prototype spherical mesh with large-scale relief
         :width: 100%

         The first prototype "Moon" (Nov 2023).

   .. grid-item::

      .. figure:: _images/history/2023-12_cratermaker-logo-original.png
         :alt: The original Cratermaker logo
         :width: 100%

         The original logo (Dec 2023).

.. figure:: _images/history/2024-09_promotion-fortran77-to-cratermaker.png
   :alt: A 2024 slide showing the progression from FORTRAN 77 to FORTRAN 90 to Fortran 2018 plus Python, with the Cratermaker and Swiftest logos
   :align: center
   :width: 720

   From FORTRAN 77 to Python (2024).

.. video:: _images/history/2024-12_cratermaker-uxarray-lunar-basin-catalog.mp4
   :poster: _static/history/2024-12_cratermaker-uxarray-lunar-basin-catalog_poster.png
   :alt: Thousands of cataloged lunar craters and basins placed on a Cratermaker sphere
   :caption: About 8,600 cataloged lunar craters and basins placed on an icosphere mesh (Dec 2024).
   :align: center
   :width: 560
   :preload: none


2025: A Rust core
=================

To make Cratermaker fast without Fortran, the core computation code was re-written to Rust, and CTEM's topographic diffusion model was carried over into it. A local high-resolution mesh, with fine cells in a region of interest inside a coarse global sphere, replaced CTEM's superdomain. The two roadmap panels below, from posters 15 months apart, show Cratermaker catching up with CTEM.

.. figure:: _images/history/2024-03_lpsc2024-ctem-vs-cratermaker-roadmap.png
   :alt: A table comparing the features of CTEM and Cratermaker in March 2024
   :align: center
   :width: 720

   CTEM vs. Cratermaker, March 2024.

.. figure:: _images/history/2025-06_els2025-ctem-vs-cratermaker-roadmap.png
   :alt: The same feature comparison table in June 2025, with more boxes ticked for Cratermaker
   :align: center
   :width: 720

   The same table, June 2025.

.. figure:: _images/hireslocal_grid_with_inset.png
   :alt: A local high-resolution mesh embedded in a coarse global mesh, with an inset showing the fine cells
   :align: center
   :width: 560

   The local high-resolution mesh that replaced CTEM's superdomain.


2026: Parity, and beyond
========================

In December 2026 the last of CTEM's features were reimplemented in Cratermaker, including the tracking of impact glasses from Huang's work, and CTEM was retired. Cratermaker now also does things CTEM never could, including realistic crater morphology calibrated against real lunar craters, whole-Moon simulations, export to GIS tools, and a :ref:`standalone desktop app <download>`.

.. video:: _images/quasimc-anim.mp4
   :poster: _static/history/quasimc-anim_poster.png
   :alt: A quasi-Monte Carlo simulation of the whole Moon, counting down to the present
   :caption: A quasi-Monte Carlo simulation of the whole Moon.
   :align: center
   :width: 560
   :preload: none

.. figure:: _images/history/2026-12_cratermaker-realmoon-gallery.png
   :alt: Real fresh lunar craters above Cratermaker realistic craters of the same size and type
   :align: center
   :width: 720

   Real fresh lunar craters (top) and Cratermaker craters of the same size and type.

.. grid:: 1 1 2 2
   :gutter: 2

   .. grid-item::

      .. figure:: _images/history/2026-05_cratermaker-qgis-export.png
         :alt: A Cratermaker surface and crater counts opened in QGIS
         :width: 100%

         A Cratermaker surface and its crater counts in QGIS.

   .. grid-item::

      .. video:: _images/history/2026-12_cratermaker-glass-provenance.mp4
         :poster: _static/history/2026-12_cratermaker-glass-provenance_poster.png
         :alt: A mare and highland surface tinted by impact-glass mixing, with drill cores showing where the glass came from
         :caption: Impact-glass provenance, the last CTEM feature carried into Cratermaker.
         :width: 100%
         :align: center
         :preload: none

Twenty years on from a crater-ID map of Eros, this is what a Cratermaker simulation looks like: 4.2 billion years of bombardment on a 500 km wide patch of the Moon, producing a highlands-like terrain of degraded basins, complex craters and smooth regolith-covered plains. It comes from the gallery example :ref:`sphx_glr_auto_examples_01-simulation_and_visualization_1.10-save_actions.py`, which you can run yourself.

.. video:: _prerendered/01-simulation_and_visualization/images/sphx_glr_1.10-save_actions_001.mp4
   :poster: _static/history/1.10-save_actions_hillshade_poster.png
   :alt: A hillshade of a 500 km wide lunar region evolving over 4.2 billion years into a highlands-like cratered terrain
   :caption: A highlands-like lunar terrain built up over 4.2 billion years (gallery example 1.10).
   :align: center
   :width: 640
   :preload: none


Further reading
===============

- Richardson, J.E., Melosh, H.J., and Greenberg, R. (2004) Impact-induced seismic activity on asteroid 433 Eros: A surface modification process. *Science* 306, 1526–1529. https://doi.org/10.1126/science.1104731
- Richardson, J.E., et al. (2005) The global effects of impact-induced seismic activity on fractured asteroid surface morphology. *Icarus* 179, 325–349. https://doi.org/10.1016/j.icarus.2005.07.005
- Richardson, J.E. (2009) Cratering saturation and equilibrium: A new model looks at an old problem. *Icarus* 204, 697–715. https://doi.org/10.1016/j.icarus.2009.07.029
- Minton, D.A., Richardson, J.E., and Fassett, C.I. (2015) Re-examining the main asteroid belt as the primary source of ancient lunar craters. *Icarus* 247, 172–190. https://doi.org/10.1016/j.icarus.2014.10.018
- Huang, Y.-H., et al. (2017) Heterogeneous impact transport on the Moon. *JGR: Planets* 122. https://doi.org/10.1002/2016JE005160
- Huang, Y.-H., et al. (2018) No change in the recent lunar impact flux required based on modeling of impact glass spherule age distributions. *Geophysical Research Letters* 45. https://doi.org/10.1029/2018GL077254
- Minton, D.A., et al. (2019) The equilibrium size-frequency distribution of small craters reveals the effects of distal ejecta on lunar landscape morphology. *Icarus* 326. https://doi.org/10.1016/j.icarus.2019.02.021
- Blevins, A.M., et al. (2025) Apollo impact melts record a rapidly declining impact rate in the Late Imbrian. *JGR: Planets* 130. https://doi.org/10.1029/2024JE008722

For Cratermaker's own papers and presentations, see :ref:`publications`.
