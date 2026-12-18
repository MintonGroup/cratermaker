.. currentmodule:: cratermaker

What's New
==========

:release:`v2026.12.2-alpha`
---------------------------

.. _whats-new.2026.12.2-alpha:

- Added ``Counting.to_dataframe``, which reads the saved observed or emplaced craters of one interval or all of them from the Parquet store into a ``pandas`` or ``polars`` data frame or a ``pyarrow`` table, without making Crater objects, with the time variables of each interval as ``interval_time``, ``interval_elapsed_time`` and so on. The observed craters are rebuilt from the keyframes and changes of the store, which the Parquet files do not hold as crater lists. :issue:`208` `David Minton`_
- Sped up loading a simulation. The saved craters were converted to an ``xarray.Dataset`` and then made one at a time with ``Crater.maker``, which derived every parameter again from the saved ones; they are now made directly from the saved columns with the new ``Crater.from_columns``, and the emplaced craters only when ``Counting.emplaced`` is first used. Loading a simulation of 137,692 emplaced craters went from 21 s to 2.4 s, and making its emplaced craters takes 1.9 s. Plotting and exporting the craters of a saved interval are faster for the same reason. :issue:`208` `David Minton`_
- Fixed the ``time`` of craters loaded from a saved simulation, which was the time of the interval they were saved in rather than their own, because the time variables of the interval replaced the crater columns of the same name. The time variables of an interval in the crater datasets of ``Counting.read_saved_output`` are now prefixed with ``interval_`` (``interval_time``, ``interval_elapsed_time``, ...). :issue:`208` `David Minton`_
- Changed the slope-dependent ballistic warping of ejecta to follow the flight of each parcel under gravity tilted with the impact-site plane (Soderblom, 1970), and fixed the volume of the ejecta on slopes. Each parcel accelerates down the slope with the component of gravity in the plane, whatever its direction, so that the ejecta launched downslope lands farther away than on flat ground, the ejecta launched upslope lands closer, and the ejecta launched across the slope drifts downslope (the warping kept each parcel on its ray, which left the cross-slope ejecta where it was). Each point is mapped to the distance and bearing at which the same ejecta lands on flat ground, and its thickness is the flat-ground thickness there times the ratio of the two areas, which keeps the volume of the ejecta (the warping gave each point the flat-ground thickness without that ratio, which put twice as much ejecta in the downslope as in the upslope direction on a 20° slope). Rays and distal degradation follow the bearing on flat ground, so they bend downslope. The downslope migration of the centroid of a crater formed on a slope, measured as Omura et al. (2021) did in a window like that of their experiments, is :math:`x_{\mathrm{mig}}/D \approx 0.06 \tan\theta`, against :math:`0.6 \tan\theta` in their experiments, and the steep rise of the migration toward the friction angle comes from slope collapse. ``basicmoon_bindings.ballistic_ejecta_distances`` is replaced by ``basicmoon_bindings.ballistic_ejecta_landing``, which also returns the bearings and area ratios. The warping takes less time than before. `David Minton`_
- Fixed the orientation of the ``hireslocal`` mesh: its square lattice of faces was turned relative to local north by the longitude of the center of the local region, so that plots of regions centered away from longitudes that are multiples of 90° (whose pixels are meant to fall one on each face) gave some faces two or three pixels and others none, and hillshades showed a checkerboard of light and dark pixels. The lattice now runs north-south and east-west, and grids made by earlier builds are regenerated (the grid builder version is now ``v2026.12.2.1``). `David Minton`_
- Fixed quasi-Monte Carlo craters read from a ``quasimc_file`` keeping the base ``Crater`` class rather than the morphology's crater class, which sent every interval of such a simulation through the slower Python population path, whose emplacement progress bar stayed at 0% (sampling). `David Minton`_
- Added transport-length hillslope diffusion (Davy and Lague, 2009; Carretier et al., 2016), the model of Landlab's ``TransportLengthHillslopeDiffuser``, adapted to the Voronoi mesh, and made it the default diffusion model. Of the material entering a face, a fraction :math:`(S/S_c)^2` passes through it to its lower neighbors (in proportion to the slope toward each), and the rest is deposited; faces are processed from the highest down, so material can travel many faces in a step. On gentle slopes it is linear diffusion, and on steady slopes its flux is the nonlinear law of Roering et al. (1999), :math:`q = -K\nabla z / (1 - (|\nabla z|/S_c)^2)`, without the explicit time step shrinking as slopes approach :math:`S_c`. The degradation state :math:`K` (m²) has the same meaning as before. The relaxation of a bowl-shaped crater (1 km radius, 0.7 wall slope) on a 20 m mesh matches an axisymmetric solution of the Roering equation to 0.3–0.5 m RMS for :math:`K` from 2000 to 50000 m², where linear diffusion differs from it by 2–6 m. ``Morphology`` (and ``Simulation``) take ``diffusion_model`` (``"transport_length"`` or ``"linear"``) and ``diffusion_critical_slope_angle`` (38.66° by default, the value adopted by Xie, 2026), and ``Surface.apply_diffusion`` takes ``model`` and ``critical_slope_angle``; the simulation configuration has ``diffusion_model`` and ``diffusion_critical_slope_angle`` in ``morphology_config``. Each transport-length step costs several times a linear one (its downslope pass runs in parallel and gives the same result for any number of threads); in the ``local_mare`` and ``local_highlands`` simulations, which spend much of their time on other work, it raises the run time by about 70% and 15%. :issue:`196` `David Minton`_
- Added a native Rust crater morphometry measurement engine (``counting::morphometry``, exposed via ``counting_bindings.measure_morphometry_region`` and ``counting_bindings.measure_morphometry_batch``) and high-level ``.measure_morphometry(...)`` methods on ``Simulation``, ``Counting``, ``Surface``, ``LocalSurface``, and ``Crater`` returning :py:class:`~cratermaker.components.counting.MeasuredMorphometry` and :py:class:`~cratermaker.components.counting.MeasuredMorphometryBatch`. Evaluates all axisymmetric and 3-D crater parameters (``diameter``, ``radius``, ``rim_height``, ``rim_width``, ``floor_elevation``, ``floor_radius``, ``wall_curvature``, ``floor_blend``, ``frac_ejrim``, ``ejprofile``, ``depth``, ``depth_to_diameter``, ``peak_height``, ``peak_width``, ``peak_ring_radius``, ``floor_tilt``, ``floor_tilt_bearing``, ``scarp_radius``, ``scarp_height``, ``scarp_width``) and correlated-residual 1-sigma uncertainties in parallel directly from mesh topography, supporting both saved ``emplaced``/``observed`` catalogs with ``crater_id`` tags and standalone ``Crater`` probes. Added counting gallery example 5.2 demonstrating both modes. :issue:`194` `David Minton`_
- Fixed pre-crater diffusive degradation during crater emplacement (``form_crater``): burial softening and distal secondary-crater diffusion are now applied to the pre-impact surface before evaluating the new crater cavity and volume-conserving ejecta blanket, eliminating "diffusion ghost" imprints of pre-existing terrain on fresh crater floors and restricting rayless distal degradation to the :math:`R < r \le f_e R` annulus. :issue:`194` `David Minton`_
- Added Rust-backed 1D cross-section slicing (``surface_bindings.extract_slice``, wrapped by ``LocalSurface.extract_slice`` and ``HiResLocalSurface.extract_slice``) and 2D topographic, regolith, and stratigraphic cross-section plotting (:py:class:`~cratermaker.utils.plotting_utils.CrossSectionPlot`, ``LocalSurface.plot_cross_section``, ``HiResLocalSurface.plot_cross_section``, and ``CompositionModel.plot_cross_section``). Added subsurface gallery example 6.3 recreating the overlapping simple-crater breccia lens cross-section of Hirabayashi et al. (2018), embedded its figure in the History page, and documented cross-section slicing and plotting in the Subsurface user guide and API reference. :issue:`192`, :pull:`193` `David Minton`_
- Updated the History documentation page (:ref:`history`) to use auto-numbered footnote citations and a ``References`` section matching the rest of the documentation (adding citations for Gault 1970, Hirabayashi et al. 2017/2018, Du et al. 2024/2025, and Minton 2024). :issue:`192`, :pull:`193` `David Minton`_

:release:`v2026.12.1-alpha`
---------------------------

.. _whats-new.2026.12.1-alpha:

- The desktop GUI can now be installed with pip: ``pip install "cratermaker[gui]"`` installs the new ``cratermaker-gui`` package of the same version, a prebuilt ``cratermaker-gui`` executable for Linux (x86_64 and aarch64), macOS (Apple Silicon) and Windows (x64). GDAL 3.12, PROJ 9.8 and their dependencies are linked statically into the executable from a pinned vcpkg build, so it needs no system GDAL and is not affected by other GDAL or PROJ installations or by ``GDAL_DATA``/``PROJ_DATA`` settings. Running ``cratermaker`` with no command now launches the GUI (the same as ``cratermaker gui``), and prints how to install it if it is missing. ``cratermaker-gui --self-test`` checks the GDAL runtime, its drivers and data files, PROJ, and the hfield model without opening a window (``--url`` also tests a remote read). See ``packaging/README.md`` for how the wheel is built. :issue:`186` `David Minton`_
- The GUI can now build surfaces from, and paint them with, georeferenced data read over the network, as gallery examples 1.5, 1.7 and 1.9 do. A ``DataSurface`` takes local and superdomain DEMs from files or ``http(s)`` URLs, read in ranges through GDAL's ``/vsicurl/``; on the Moon, with none given, it fetches the LOLA/SLDEM2015 DEMs for the region and pixel size from the PDS and a global LOLA DEM for the superdomain. A new *Raster Data* panel samples a raster file or URL onto the elevation or into a named data layer (with long name and units) of the whole surface, the local region, or a drawn cap or polygon, replacing or adding to the old values, with B-spline resampling of order 0 to 5 (``Simulation.apply_raster`` in Rust). Data layers, including those written by the Python package, are kept from interval to interval and shown in the viewport, and points without data are drawn grey. The LOLA/SLDEM2015 file selection of ``DataComposer`` and ``DataSurface`` is now computed in Rust (``surface_bindings.lola_dem_file_list`` and related functions), shared by the GUI and the Python package. :issue:`187` `David Minton`_
- Fixed a half-pixel shift in rasters sampled by ``DataComposer`` (``Surface.update_elevation`` and ``Surface.add_data`` with a raster): values were taken half a pixel east and south of each point (by north-up rasters), which put a bilinearly sampled test DEM (0.5° pixels, 1000 m relief) off by 3.1 m RMS, now 0.008 m. :issue:`187` `David Minton`_
- Fixed the elevations the GUI read from PDS DEMs (such as LOLA's) for a ``DataSurface``, which included the reference radius stored as the band offset (1737.4 km): 1.7374 km was added to the local region and 1737.4 km to the superdomain. :issue:`187` `David Minton`_
- Fixed the documentation build in editors that run Sphinx from the repository root (such as Esbonio): the visualizing page moved its plot to a path relative to the ``docs`` folder. `David Minton`_
- Addressed two Dependabot security alerts in the Rust dependencies: ``parquet`` and the ``arrow`` crates were upgraded from 54 to 60, which no longer depend on ``thrift`` (excessive memory allocation when reading untrusted data), and ``rand`` 0.8, used by ``noise``, was updated to 0.8.6. :issue:`189` `David Minton`_

- Fixed the ages of the craters formed in each interval of a simulation. Each step of the interval was weighted by the number of craters produced between the end of the interval and that step, rather than by the number produced in the step, so ages were skewed toward the start (oldest end) of each interval: with a constant impact rate, the oldest fifth of an interval received 36% of its craters and the youngest fifth 4%, instead of 20% each. Ages now follow the chronology. The ages depend only on the chronology, since the production functions are separable, so they are drawn from a single distribution for all craters instead of one per crater. `David Minton`_
- The sampling of crater populations is now done in Rust (``montecarlo_bindings``): crater diameters from the production function (``get_random_size``), their ages (``Production.compute_time``), and their locations within mesh faces (``get_random_location_on_face``), replacing NumPy and Numba code; Cratermaker no longer uses Numba itself. The diameters are no longer perturbed by a random factor of about 10⁻⁸. `David Minton`_

- The random number generator of a simulation is now computed in Rust: a ChaCha8 stream from the ``rand_chacha`` crate (:py:class:`cratermaker.Rng`), replacing numpy's ``Generator``, so that Rust code can draw from the same stream as the Python code. Its methods follow numpy's names (``random``, ``uniform``, ``normal``, ``standard_normal``, ``integers``, ``poisson``, ``choice``), but the random streams differ, so seeded simulations produce different (equally valid) craters than before. ``rng`` arguments now take a :py:class:`cratermaker.Rng`. ``rng_state`` is a small dict (generator name, 256-bit key, stream and position); the numpy state saved by earlier simulations cannot be restored, so they continue from a new generator, with a warning. Crater ids are now the XXH3 hash (in Rust) of the bit patterns of the crater's identifying parameters, rather than a hash of their Python text, so they differ from earlier ids. `David Minton`_

- The built-in production functions (``neukum``, ``robbins``, ``powerlaw``, ``zahnle`` and ``kuiperbelt``) are now computed in Rust (``production_bindings.ProductionModel``): their size distributions and chronologies, the sampling of crater populations (``Production.sample``), and the age and diameter inversions (``age_from_D_N`` and ``D_from_N_age``, with a Rust port of SciPy's ``brentq``). The values match the earlier Python code to about one part in 10¹². Sampling a population is about 100 times faster for the Neukum and Robbins functions (1.2 s to 11 ms for 4 Gy of craters larger than 1 km on 3.8 million km²) and the inversions about 250 times faster. The model tables (``sfd_tables``, the Zahnle impact probabilities and the Kuiper Belt fluxes) now come from Rust. Production functions defined in Python by subclassing :py:class:`~cratermaker.components.production.Production` work as before. `David Minton`_
- Production functions can now have a size distribution that changes with time. A production function can be defined by ``_function(diameter, time_start, time_end)``, the number of craters per m² larger than a diameter formed between two times, instead of a size distribution (``_csfd``) and a chronology (``_chronology``), which are then derived from it (the chronology for craters larger than 1 km). Crater populations are sampled from the production function tabulated on 1000 steps of the interval and 50 diameters: each crater's time step is drawn in proportion to the number formed in it, then its diameter from the size distribution of that step and its time within the step (in Rust, ``montecarlo_bindings.sample_population``), so the ages of craters depend on their size when the size distribution changes. The built-in functions are sampled the same way, and a Python production function equivalent to a built-in one draws the same craters from the same seed. ``Production.compute_time`` returns the age of each crater in the order of the diameters (they were sorted by age, since the ages did not depend on size). The expected number of craters sampled now excludes craters larger than the upper end of the diameter range, which were counted and given diameters within the range. The subpixel degradation, the subsurface mixing, the quasi-Monte Carlo conversions of crater densities to N(1), the N(D) label of simulation plots, and the expected production curves of SFD plots now evaluate the production function over their time interval, instead of scaling a fixed size distribution by the chronology. A subclass of a built-in production function that redefines its size distribution, chronology or production function in Python is computed with it rather than with the built-in Rust model, and a production function derived from :py:class:`~cratermaker.components.production.Production` that does not set a generator type makes craters. Example 2.9 now implements the lunar early bombardment of Nesvorný et al. (2023), whose leftover planetesimals have a steeper size distribution than the asteroids. `David Minton`_
- Fixed the expected production curves of the SFD plots of a simulation (``Simulation.plot_sfd`` and ``Simulation.sfd_plot``), which scaled the size distribution by the elapsed N(1) of the simulation (per 10⁶ km²) as if it were the chronology (relative to the last 1 My), so the curves were off by a factor that depended on the production function (0.84 for ``neukum``, 1.86 for ``powerlaw``). They now use the production function over the time window of the simulation. `David Minton`_
- Fixed the power-law extrapolation of the Neukum production function outside its valid diameter range (also used by ``robbins``). The extension is meant to continue the polynomial with its slope at the end of the range, but its exponent was the polynomial of the coefficients a₁, a₂, … rather than the polynomial's derivative, so the slope was wrong: -3.328 instead of -3.155 below 10 m on the Moon, and -3.393 instead of -3.092 below 15 m on Mars. The extension now joins the polynomial smoothly. On the Moon, the number of craters larger than 1 m is 33% lower than before and larger than 5 m 11% lower; on Mars, 56% and 28% lower. The number of the largest projectiles of the ``Projectile`` version is higher, by 1% at 100 km and 14% at 200 km. The default lunar crater power law of the ``powerlaw`` production function, which follows the extrapolated Neukum function, changes accordingly from ``N1_coef=7.883e-3, slope=-3.328`` to ``N1_coef=5.429e-3, slope=-3.155``. `David Minton`_

- New craters are now made in Rust. The impact of a crater (the projectile's velocity, angle and direction, the scaling factors and the morphology type; ``scaling_bindings.ImpactModel`` and ``scaling_bindings.FinalScaling``), the morphometry of basicmoon and realmoon craters and the volume balance of their ejecta (``basicmoon_bindings.sample_basicmoon_morphometry``), the central peak or peak ring and seeds of realmoon craters (``realmoon_bindings.sample_realmoon_peak``), the volume of a crater (``BasicMoonMorphology.estimate_volume``), and the degradation state and visibility threshold of the ``depthcount`` counting model are computed in Rust. The new :py:meth:`Morphology.make_craters <cratermaker.components.morphology.Morphology.make_craters>` makes many craters at once, with the same draws in the same order as ``Crater.maker`` makes them one at a time, and ``Simulation.populate`` uses it: populating a lunar surface (gridlevel 6, craters larger than 2 km over 4 Gy, 3273 craters) takes 0.14 s instead of 1.0 s. Morphologies, crater types, scaling models and projectile models that redefine how craters are made in Python still make them one at a time. The truncated normal deviates of the scaling factors use the ``statrs`` normal distribution instead of SciPy's ``truncnorm`` (they agree to about one part in 10¹² and within 5×10⁻⁹ in the far tails). The final diameter of a complex crater is now computed from its transient diameter in closed form instead of by root finding, and without Monte Carlo sampling a crater whose diameter falls between the complex and multiring candidates takes the type of the complex candidate rather than "transitional". Removed ``montecarlo_utils.sample_pikefit``, ``montecarlo_utils.sample_logfit_heteroskedastic``, ``basicmoon.peak_ring_layout`` and ``basicmoon.scarp_layout`` (the layouts are part of the morphometry), and the profile-function arguments of ``estimate_volume``. A copy of a crater with all of its morphometry given no longer draws a random number. `David Minton`_

- Counted craters are now measured with the rim-crest tracer of the morphometry of fresh lunar craters (in Rust, ``counting/rim.rs``), so the measured radius follows the rim as it moves outward when a crater degrades. The elevations around a crater, relative to its reference plane, are averaged on a polar grid in units of the radius it formed at; the rim crest at each bearing is the first high point climbing out of the crater, and the logarithm of the crest radius is fitted robustly by a Fourier series, so that a younger crater on the rim is passed over. The measured radius is the geometric mean of the fitted crest, the rim height is the mean profile at the crest, and the floor is the lowest point of the mean profile within half the crest radius. ``Counting.tally`` sets ``measured_radius``, ``measured_rim_height`` and ``measured_floor_elevation`` of each crater, and the measured depth-to-diameter is relative to the measured diameter. Under diffusion, the crest moves out to 1.2 radii by K/r² = 0.05 and to 1.4 radii, as far as the faces a crater is tagged on reach (``counting_bindings.TAG_EXTENT``), by 0.1. The rim height and floor were the 90th percentile of 12 sectors of an annulus around the formation radius and a low percentile of the faces near the center. The ``depthcount`` degradation state is now per the square of the formation radius (the measured radius moves outward and then stops, which the depth decay does not follow), and its depth-decay constants are recalibrated for the new measurement. ``counting_bindings.tally_craters`` takes the formation radii and multiring flags of the craters and returns a dict; ``measure_rim_height``, ``measure_floor_elevation``, ``measure_rim_and_floor`` and ``tally_craters_ragged`` are replaced by ``measure_crater`` and ``tally_craters``. Added ``basicmoon_bindings.nominal_relief``. `David Minton`_
- Fixed the superdomain size function of ``hireslocal`` surfaces, which returned a complex number (and raised an error building the grid) for some distances inside the local region. `David Minton`_

- The surface mesh is now stored in a Zarr v3 grid store (``surface/grid.zarr``: node coordinates, face-node connectivity, and the grid hash) written and read in Rust, replacing the UGRID NetCDF ``grid.nc``. Face centers, face areas, and the edge, face, and node connectivity are derived from it in Rust (``surface_bindings.build_surface_grid``) with UXarray's numbering, and the UXarray grid of a surface wraps these arrays without recomputing them. Face areas are now exact spherical areas (they were a quadrature approximation, differing by up to about one part in 10⁸ for the largest faces of coarse meshes and about one part in 10¹² on fine ones). The local region of a ``hireslocal`` surface is stored in the grid store, replacing ``local_grid_indices.npz``, and the redundant ``local_grid.nc`` is no longer written. Simulations with a legacy ``grid.nc`` are converted when loaded or migrated. `David Minton`_

:release:`v2026.12.0`
---------------------

.. _whats-new.2026.12.0:

- Breaking changes to the ``Simulation`` API. Most old names and arguments still work but emit a ``DeprecationWarning``. :issue:`179` :pull:`181` `David Minton`_

   - Starting a ``Simulation`` in a ``sim_dir`` that already holds a simulation now raises ``FileExistsError`` instead of prompting or resuming. Pass ``overwrite=True`` to replace it, or use the new class method ``Simulation.load(sim_dir)`` to resume it. ``reset`` and ``ask_overwrite`` are deprecated, and ``ask_overwrite`` now defaults to ``False`` on all components.
   - When ``sim_dir`` is omitted, a simulation runs in a temporary directory that is removed by ``Simulation.close()``, at the end of a ``with Simulation(...) as sim:`` block, or when the object is garbage collected. Previously the default was the current working directory.
   - Simulation output is reorganized: data in ``<sim_dir>/data``, saved plots and animations in ``<sim_dir>/plots`` (previously ``surface_images`` and ``counting_images``), and exported files in ``<sim_dir>/exports`` (previously ``export``). Simulations with the older ``surface/`` and ``counting/`` directories are still read.
   - ``Simulation`` raises ``TypeError`` for unknown keyword arguments, suggesting the closest valid names, instead of silently ignoring misspelled component parameters.
   - Standardized argument names: ``simdir`` → ``sim_dir``, ``rng_seed`` → ``seed``, ``gridlevel`` → ``grid_level``, ``pix`` → ``resolution``, ``dorays`` → ``do_rays`` and ``ninterval`` → ``n_intervals``.
   - Component base classes can be called directly to build a model by name, e.g. ``Production("neukum", version="Mars")`` or ``Surface("icosphere", grid_level=7)``. Calling ``.maker()`` on ``Production``, ``Scaling``, ``Projectile``, ``Surface``, ``Morphology`` and ``Counting`` is deprecated (``Crater.maker`` and ``Target.maker`` are not).
   - The surface variable ``ejecta_thickness`` is renamed ``regolith_thickness``, as it now holds the regolith from all sources. The short aliases ``"elevation"``, ``"regolith"`` and ``"albedo"`` are accepted by the plotting functions. :issue:`166` :pull:`167`
   - ``Simulation.labelmaker``: ``age_label`` is replaced by ``elapsed_label``, and ``time_label`` now defaults to ``True``, so default labels show both the elapsed time and the time before present.
   - ``RealMoonMorphology`` now draws ejecta rays by default (``do_rays=True``); ``BasicMoonMorphology`` keeps ``do_rays=False``.
   - Removed ``LocalSurface.compute_azimuthal_gradient`` and ``Counting.score_rim``.
   - Custom ``Production`` subclasses now implement ``_csfd`` and ``_chronology`` instead of ``csfd``, ``chronology`` and ``function`` (see below).
   - ``import cratermaker`` no longer installs global warning filters that hid ``FutureWarning`` and ``DeprecationWarning`` messages from xarray, uxarray, geopandas and tqdm.

- New ``Simulation`` conveniences. :issue:`179` :pull:`181` `David Minton`_

   - ``Simulation.iter_run`` is a generator that yields each completed interval, and ``Simulation.run`` gains an ``on_interval`` callback.
   - ``Simulation`` can be used as a context manager, and ``Simulation.close()`` releases storage handles and removes a temporary ``sim_dir``.
   - Added ``Simulation.crater(...)``, which makes a crater with the simulation's own components, and the read-only properties ``Simulation.elevation``, ``Simulation.regolith`` and ``Simulation.albedo``.
   - Added protected zones (``protected_zones``, ``Simulation.add_protected_zone``, ``Simulation.clear_protected_zones``), which keep stochastic craters above ``max_diameter`` out of a spherical cap, with an optional standoff in crater radii and an optional time window. Quasi-Monte Carlo craters are never excluded.
   - Lengths, times, masses and densities can be given as ``astropy.units.Quantity`` values (``Simulation.run`` and ``iter_run`` times, ``emplace`` and ``crater`` lengths and times, ``smallest_crater`` and ``largest_crater``, ``Target`` radius, diameter, mass and density, and ``resolution`` and ``local_radius`` of local surfaces).
   - ``Simulation.plot`` and ``Simulation.show3d`` take the variable to show as their first argument (``sim.show3d("elevation")``).

- Added a ``Subsurface`` component that tracks the materials beneath each face. Enable it with ``Simulation(..., subsurface=["composition"])`` (default ``None``, disabled) and work through ``sim.subsurface.composition``. Each face holds a bottom-to-top stack of layers over a semi-infinite basement, updated in parallel in Rust. :issue:`179` :pull:`181` `David Minton`_

   - Materials are registered with ``add_material``, and the starting stratigraphy is set with ``set_basement`` and ``add_initial_layer``, with one material for all faces or per-face arrays.
   - A crater excavates its cavity, turns its slumped floor into a breccia lens, and lays down ejecta. ``set_transport`` chooses how: ``"maxwell_z"`` (default, also ``"inverted_stratigraphy"``) maps deeper cavity material to more distant ejecta and rays, and ``"well_mixed"`` mixes everything excavated. Diffusive degradation and slope collapse move surface layers between neighboring faces, and every material's volume is conserved to rounding error.
   - Every layer carries a ``fragmented_fraction`` (0 is competent rock, 1 is regolith or breccia). With composition tracking on, ``regolith_thickness`` is the contiguous fragmented layer at the top of each column, and ``show3d`` colors the surface by albedo by default.
   - Vertical impact gardening is on by default (``set_mixing("hybrid")``). It combines random overturn by unresolved primary craters (Gault et al., 1974; Costello et al., 2018) with an equivalent secondary-crater population that follows the degradation function of Minton et al. (2019), and Oberbeck (1975) ballistic sedimentation beneath new ejecta and rays. ``"primary_only"`` and ``"none"`` are also available.
   - Materials registered with ``track_age=True`` keep age histograms per layer (``set_age_bins``), and ``age_distribution`` returns the age distribution of a near-surface sample. ``set_production(material, model="huang2018_glass")`` adds the impact glass spherule model of Huang et al. (2018), with melt volumes from Abramov et al. (2012) and Cintala & Grieve (1998), and ``model="impact_melt"`` also leaves a coherent melt sheet that pools in the lowest parts of the crater floor. Melt and glass are spread through the ejecta along Maxwell Z-model streamtubes.
   - Results are read with ``surface_fraction``, ``surface_albedo``, ``regolith_thickness``, ``fragmented_thickness``, ``material_thickness``, ``sample_core``, ``layer_counts`` and ``material_volumes``, and plotted with ``plot_core``, ``plot_transect`` and ``plot_age_distribution``. Layers are saved in ``surface.zarr`` and restored when a simulation is loaded.
   - New gallery examples reproduce mixing across a mare/highland contact (Huang et al., 2017) and the impact glass spherule ages of Huang et al. (2018).

- Regolith is no longer zeroed inside a newly formed crater. Regolith already there is cut down only by the depth of the crater, and the crater floor gets a breccia lens: parabolic in simple craters (Hirabayashi et al., 2018; Richardson & Abramov, 2020) and 0.68 times the floor depth thick in transitional and complex craters, tapering to zero at 0.85 rim radii (Richardson & Abramov, 2020). A new ``regolith_sources`` parameter of ``Morphology`` and ``Simulation`` chooses which processes add to ``regolith_thickness`` (``"ejecta"``, ``"breccia_lens"``, ``"diffusion"`` and ``"slope_collapse"``, all on by default). :issue:`166` :pull:`167` `David Minton`_

- Added three production models and made the default production model depend on the target body. :issue:`179` :pull:`181` `David Minton`_

   - ``"robbins"``: the lunar chronology of Robbins (2014) with the shape of the lunar Neukum production function (``fit="quadratic"`` or ``"linear"``).
   - ``"zahnle"``: the outer Solar System ecliptic-comet production of Zahnle et al. (2003), Cases A, B and C (default ``"A"``), scaled to 50 satellites and Kuiper belt bodies, with a :math:`t^{-1}` decaying (default) or constant chronology.
   - ``"kuiperbelt"``: the knee-and-elbow Kuiper belt size distribution of Singer et al. (2019) and Greenstreet et al. (2019) for Pluto, Charon and Arrokoth.
   - When no production model is named, the Moon and Mars get ``"neukum"`` with the matching version, Mercury, Venus and Earth get ``"neukum"`` with ``version="Projectile"``, bodies in the Zahnle et al. (2003) catalogue get ``"zahnle"`` Case A, and all other bodies get ``"powerlaw"``. Previously every target got the lunar Neukum function.
   - Fixed ``Production.maker`` raising a ``TypeError`` when ``version`` was passed to a model other than ``"neukum"``.

- Restructured the ``Production`` base class to make custom production functions easier to write. ``Production.function`` is implemented once in the base class as ``csfd`` times ``chronology`` and accepts ``age`` as an alternative to ``time_start``; subclasses implement only ``_csfd`` and ``_chronology``. A new gallery example shows how to write a custom production function, using Case A of Zahnle et al. (2003). :issue:`151` :pull:`154` `David Minton`_

   - Added ``Production.spatial_weight(lon, lat)``, the production rate relative to the surface average, which ``Simulation.populate`` applies to each face. It is uniform by default and can be overridden to model latitude or apex/antapex asymmetries.
   - Quasi-Monte Carlo ages are redrawn (up to 200 times) until a ``production_sequence`` ordering is satisfied, instead of failing on a single unlucky draw.

- Projectile, target and scaling changes. :issue:`151` :pull:`154` `David Minton`_

   - Added ``Scaling.projectile_to_final`` and ``Scaling.final_to_projectile``, which convert directly between projectile and final crater diameters. A ``Scaling`` built from a ``Projectile`` and no ``target`` now uses the projectile's target instead of the Moon.
   - Added 31 small satellites to the ``Target`` catalogue so that every body in Table 1 of Zahnle et al. (2003) can be a target. ``Target()`` defaults to the Moon.
   - Phobos and Deimos now default to ``"asteroids"`` projectiles, with impact speeds that include the gravitational focusing of Mars, and Arrokoth to ``"comets"`` (Greenstreet et al., 2019); they previously fell back to ``"generic"``.
   - ``"asteroids"`` and ``"comets"`` projectiles can be made with ``monte_carlo=False`` without giving every parameter, and ``"comets"`` now uses a given ``projectile_velocity`` instead of replacing it with the mean.

- RealMoonMorphology is now the default morphology model for Cratermaker.

   - A realmoon crater is now the "basicmoon" crater with an irregular rim outline and a random field of terraces, slumps and texture drawn from an empirical model of fresh lunar craters (``hfield_model.nc``). Transitional and complex craters get rugged, randomly offset and elongated central peaks with slopes near the angle of repose, which open into peak rings in craters larger than about 200 km. Elongated peaks are loose, slightly curved chains of massifs rather than straight ridges. The irregularities of the wall levels are limited to the broad structure of the wall (the field supplies the finer texture), so the walls and rims of complex craters are no longer two to four times rougher than real ones at short wavelengths. The floors of complex craters keep the field's broad structure (hummocks and undulations) and a texture with the spectrum of real crater floors, which had been two to three times too smooth. Every crater floor gets fine roughness in islands, calibrated by type on the floors of fresh craters: evenly speckled on simple floors, rough patches in smooth floor on complex ones, growing with crater size and varying from crater to crater. The texture steps run in Rust (``realmoon_bindings.finish_texture``). The walls of complex craters and basins are stacks of lobate, terraced levels that merge into each other, under a nearly round rim. The random properties of a realmoon crater are drawn when it is made unless given, so a crater can be reproduced exactly: the offset of its peak's center (``peak_center_distance``, ``peak_center_bearing``), the elongation of its peak (``peak_elongation``, ``peak_elongation_bearing``), the seed of the peak's texture (``peak_seed``), the seed of its rim outline, field and wall (``hfield_seed``), and the seed of its rays (``ray_seed``, also for basicmoon). The fine texture of the field is drawn as an isotropic random field in the plane of the crater and made patchy by a turbulence envelope, matching the intermittency and heavy tails of the texture of fresh craters, and the profile is warped by the smooth rim outline only (the finer irregularities of the crest and of the lowest terrace fade within a tenth of the rim radius of them), so that neither leaves radial spikes across the floor and ejecta. The texture of the proximal ejecta is calibrated on fresh craters formed on the maria, where the texture of the ejecta itself is not masked by older terrain. Beyond two rim radii it fades out with the thickness of the ejecta, so it leaves no ring around the crater. The earlier model based on profile power spectra is removed, along with the ``psd1d_coef_file``, ``psd2d_coef_file``, ``psd_pix`` and ``add_noise`` arguments of ``RealMoonMorphology``, its ``psd1d_coef``, ``psd2d_coef`` and ``get_control_points`` members, the ``PSD1D`` class, the ``<feature>_psd``, ``_control`` and ``_profile`` crater attributes, and the ``psd1d_coeffs.nc`` and ``psd2d_coeffs.nc`` files. `David Minton`_

- Updated the "basicmoon" and "realmoon" crater morphologies from the morphometry of fresh lunar craters and post-relaxation basin models. `David Minton`_

   - New size relations for the crater profile parameters, with simple-crater ``rim_height`` fitted on smooth terrain and surrounding terrain roughness included in ``rim_height`` uncertainties so rough highland terrain does not inflate rim heights or scatter.
   - The rim uplift decays exponentially outside the rim over ``0.15`` rim radii (rounded at the crest), and volume conservation adjusts only ``frac_ejrim`` and ``ejprofile`` under a smooth penalty around ``(0.3, -3.0)``, never changing the rim height or starving the ejecta blanket.
   - Craters larger than 137 km (up to 3000 km, covering South Pole-Aitken) follow a smooth post-relaxation, pre-mare vertical scaling (``D^0.258``) rather than interpolating to mare-filled basin anchors, with physical wavelengths of megabasin wall terraces and floor/ejecta textures capped above 500 km and ``RealMoonCrater.maker(..., monte_carlo=False)`` made fully deterministic.
   - Craters larger than about 200 km open into peak rings with calibrated massif heights and no central-floor volume excavation pit, and volume conservation transitions smoothly across peak-ring basins (250–500 km) into multiring basin ejecta as mantle rebound sets in.
   - Multiring basins have a relief-scaled ring scarp (``scarp_radius``, ``scarp_height`` and ``scarp_width``, with ``scarp_height`` set to ``0.30`` of the basin's relief and bounded azimuthal variation) in place of nested ring craters. ``add_ring``, ``rings``, ``nrings`` and ``make_rings`` and the ``isring`` and ``parent`` crater fields are removed. Crater files from earlier versions still load.

- Craters on rough or sloping terrain are drawn differently, after comparison with lunar craters formed on older craters and on the walls and rims of larger ones. `David Minton`_

   - The reference plane a crater is drawn relative to is fitted robustly (iteratively reweighted least squares with Tukey's biweight), so that the rims and cavities of older craters within one crater diameter no longer drag it up or down. A large crater on the rim of an older one is no longer drawn relative to a plane raised by that rim (which could leave its shape adding volume, so that it was not formed).
   - The floor of a transitional or complex crater is level, at the level of the reference plane at the crater center, and blends across the outer rim shoulder (from 85% of the rim radius, or the floor radius if larger) into the pre-existing surface, so that the rim sits on the surface around the crater. A simple crater (a bowl) starts from the plane, as simple craters on the walls of larger craters follow the slope. The floor used to follow the plane on its uphill half and be cut off flat on its downhill half. With the rim on the plane, a crater on terrain that departs from a plane on its own scale (a basin on rough global terrain) stood above or below the surface just outside its rim by more than its rim height, and showed as a flat disk.
   - The level floor of a transitional or complex crater is tilted by a small random amount in a random direction (new ``floor_tilt`` and ``floor_tilt_bearing`` parameters, drawn unless given; 0 for nominal and simple craters), as the flat floors of fresh lunar complex craters tilt by a few tenths of a degree from level, less in larger craters.
   - A crater the mesh resolves whose shape removes no net volume is redrawn with fresh random parameters up to 5 times, and is reported with a warning if it still cannot be formed.

- A crater's rim uplift is scaled by the support of the pre-existing surface under it: in full where the surface is at the level of the crater's reference plane or above it, falling to none where it lies a rim height or more below it, as over the cavity of an older crater. A fresh crater overlapping an older one no longer builds a full rim on the older crater's floor; the change was chosen by comparison with lunar double craters (Theophilus on Cyrillus, Vavilov on Vavilov D, and others). `David Minton`_
- Fixed crater formation for craters without a rim or with a very low one. A rim height of zero raised a division by zero, and a rim lower than about a centimeter hung: its ejecta was thinner than the surface's smallest length everywhere, so the crater's region ended at its rim, and scaling the ejecta to conserve volume piled the excavated volume onto the faces at the rim. Ejecta thinner at the rim than the smallest length is now not part of the crater, and a crater's region always holds its ejecta.
- Fixed volume conservation of the ejecta. The realmoon ejecta was balanced against a crater that included the Gaussian central peak of the basicmoon profile, although the realmoon peak is built separately and takes its own volume from the floor. The solve also left an imbalance of about half a percent because it did not iterate on the ejecta profile exponent, on which the crater part depends weakly; craters now balance to rounding error wherever a balance is possible. `David Minton`_
- The rim height and floor depth of basicmoon and realmoon craters are drawn with correlated scatter, as measured in fresh lunar craters (correlation -0.50 for simple craters on smooth terrain and +0.82 for transitional and complex craters, after removing measurement and terrain-roughness errors), matching the rim-to-floor depth scatter of fresh craters across both regimes. `David Minton`_
- Fixed ``apply_noise``, whose relief was smaller than ``noise_height`` by the ratio of the target's radius to one meter (``noise_height`` was divided by the radius along with the coordinates and ``noise_width``): 10 km of noise on the Moon gave about 5 mm. The relief is now of the order of ``noise_height``. `David Minton`_
- Fixed coincident nodes in generated grids. Where four or more face centers lie on a circle, as they do in the square lattice of a hireslocal surface's local region, the Voronoi tessellation put two nodes at the same place, joined by an edge of zero length (about a quarter of the nodes of a hireslocal grid). The two took different elevations when averaged from the faces around them, which creased the mesh along the diagonals of the lattice (a crosshatch in 3-D views), and the face centers, computed from their nodes with the repeated corners counted twice, were pulled off their lattice points by about 15% of the face size. New grids merge coincident nodes, so the faces of the local region are squares centered on their lattice points, with about 44% fewer nodes. The grid version is now 2026.11.1, so existing surfaces are regridded (and their data reset) when they are next loaded. `David Minton`_
- Sped up plotting and raster export (``plot()`` and ``export(driver="GeoTIFF")``) of surfaces, by up to 40 times when a surface is plotted or exported repeatedly. The faces are rasterized once per mesh and raster as a map of the face behind each pixel (from their projected node coordinates, without building a GeoDataFrame), which is kept on the surface and reused for every variable and interval; the rasters are the same as before. Hillshade plots are no longer smoothed (a Gaussian filter of 2 pixels, no longer needed since the raster pixels were aligned with the mesh faces), so they show the surface at its full resolution. Plots of global surfaces are saved with the 2:1 shape of the map (plus room for the colorbar) instead of as square images with blank space above and below. The interactive 3-D view (``show3d`` and ``pyvista_plotter``) shows the dual of the mesh (uxarray's ``Grid.get_dual``), with each face at its own elevation, rather than the mesh's nodes, whose elevations average the faces around them; it is sharper, and the face variables are drawn at its points. Added ``Surface.is_global`` (True for meshes that cover the whole sphere at their resolution, False for hireslocal surfaces). `David Minton`_
- Recalibrated the simple-to-complex transition (14.4 km on the Moon), the diameters at which craters become transitional and complex, and the enlargement of complex craters in the "montecarlo" and "ctem" scaling models, from fresh lunar craters. Transitional craters now begin at the transition diameter and complex craters at 1.8 times it (previously transitional between 0.5 and 2 times the transition), and the enlargement of complex craters changes from :math:`1.02 (D/D_{tr})^{0.079}` to :math:`1.10 (D/D_{tr})^{0.19}`. `David Minton`_
- Fixed the face gradient, which was half its true value, so that slope collapse now limits slopes to the requested critical angle. The critical angle after crater formation is now 40 degrees (was 35). `David Minton`_
- The superdomain of ``hireslocal`` surfaces is sized with the nominal basicmoon crater whatever the morphology, so the grid is the same for the same surface parameters whatever the random seed (with realmoon it varied from seed to seed). `David Minton`_
- Fixed exporting a surface to GeoTIFF (``Surface.export(driver="GeoTIFF")``), which raised an error, and which also made an unused figure for each interval.
- Removed the ``measure_rim`` option of ``Counting.tally``, which called a rim fitter that no longer exists.
- Fixed ``Counting.tally`` with a ``region``, which always raised an error.
- Fixed resumed simulations, which did not restore the saved state of the random number generator and so did not continue as the original run would have.
- Added a ``count_superdomain`` option to count craters in the superdomain of a hireslocal surface. This replaces the ``tag_superdomain`` argument of ``HiResLocalSurface.add_tag``, which could not be reached from ``emplace``.
- Locations with a latitude beyond ±90 degrees (often longitude and latitude given in the wrong order) now raise an error instead of being silently reflected over the pole, and a location exactly at a pole is moved 10⁻⁵ degrees off it, which previously gave a local mesh with missing faces.
- Fixed the ``smallest_crater`` and ``largest_crater`` arguments of ``Simulation``, which were ignored by the constructor and lost on resume.
- Crater outlines (``Crater.to_geoseries`` and the rings drawn by ``show3d``) now follow the topography (``follow_topography=False`` gives flat outlines).
- Added ``Surface.find_nearest_nodes`` and ``Surface.find_nearest_faces`` for fast lookups of many points at once.
- ``show3d`` changes: the outline of the local region of a hireslocal surface can be toggled with the "o" key, the surface is drawn as a light grey matte material, observed and emplaced craters are drawn separately, and the ``annotations`` and ``pickable`` arguments are now passed on to PyVista.
- Added local high-resolution pre-rendering of documentation gallery examples (``docs/_exts/gallery_prerender.py``, ``make -C docs prerender``, ``make -C docs check-prerender``, and a ``pre-commit`` hook via ``buildscripts/install_hooks.py``) so interactive 3-D scenes and high-resolution simulations stay synchronized and can be served on Read the Docs within container memory limits. :issue:`158` :pull:`159` `David Minton`_
- Sped up ``Counting.to_xarray`` (by ~225 times) and ``Crater.from_xarray`` (by ~36 times) by replacing per-crater ``xarray.Dataset`` slicing/concatenation and deep ``dataclasses.asdict`` copies with single-pass columnar extraction, and preserved ``morphology_type`` when loading craters from saved files. `David Minton`_
- Installing from a fresh Git clone or source archive no longer requires running ``buildscripts/set_version.py`` first, and local documentation builds no longer modify tracked ``Cargo.toml`` files (preventing branch merge conflicts; CI release builds pass ``--cargo``). `David Minton`_
- Fixed bugs in the cross-linking behavior of embedded subcomponent objects of Simulation. :issue:`163` :pull:`164`. `David Minton`_
- Overhauled ``Counting`` and ``DepthCount`` for performance and accuracy. :issue:`162` `David Minton`_

   - ``Counting.tally`` now measures all observed craters in parallel in Rust (``counting_bindings.tally_craters``) by expanding locally across ``face_face_connectivity`` to fit each crater's :math:`2R` robust reference plane without extracting ``ejecta_rmax`` ``LocalSurface`` views or rebuilding local connectivity matrices, and clears removed tags in a single pass, speeding up ``tally`` by more than :math:`1000\times`.
   - Fixed a ``uint64 == ""`` comparison and ``UxDataset`` rebuild bottleneck in ``LocalSurface.add_tag``, ``remove_tag`` and ``sort_tags``, and cached ``desloped_face_elevation`` locally on ``LocalSurface`` rather than writing to the global dataset.
   - Updated crater rim and floor elevation measurements to use the median across 12 azimuthal sectors of each sector's 90th-percentile crest height and morphology-aware floor quantiles (avoiding central peaks, peak rings and floor hummocks), recalibrated ``DepthCount.measure_degradation_state`` and ``DepthCount.visibility_function`` across simple, transitional, complex, peak-ring and multiring craters (:math:`40\text{ m}` to :math:`1000\text{ km}`), and updated the mare degradation breakpoint visibility constant in ``BasicMoonMorphology`` to match.
   - ``DepthCount`` takes ``d_over_D_cutoff`` (default ``0.025``, lowered from ``0.050`` to match Cratermaker's rim-to-floor measurement), ``Kv1`` (default ``None``, which uses the calibrated depth-decay curve) and ``gamma`` (``2.0``) as model parameters, which ``visibility_function`` uses when its own arguments are not given.
   - ``MorphologyCrater.measured_rim_height``, ``measured_floor_elevation`` and ``measured_depth_to_diameter`` use the same :math:`2R` reference-plane measurement as ``Counting.tally``.
- Updated Simulation icon and Visualization animation in documentation with more recent realmoon global QMC run results.
- Replaced per-interval NetCDF simulation outputs with a new Rust-backed storage architecture and added a unified command-line interface. `David Minton`_

   - Time-varying surface fields are now stored in a Rust-backed **Zarr v3** keyframe and XOR-delta sharded store (``data/surface.zarr``) alongside the static ``data/grid.nc`` UGRID mesh, and crater counting records are stored in **Apache Parquet** (``data/craters.parquet``), significantly reducing disk usage and enabling fast interval lookup and O(1) incremental stepping in ``show3d``.
   - Added Rust-backed variable-length per-face ragged datasets (``RaggedFaceData``, persisted in ``surface.zarr/ragged_shards/``) supporting ``"scalar"``, ``"record"``, and ``"nested"`` schemas via ``Surface.add_ragged_data``, ``Surface.get_ragged``, ``Surface.read_saved_ragged``, and ``LocalSurface.get_ragged_csr`` / ``get_ragged_awkward``. Migrated ``crater_id`` tracking off fixed-depth arrays onto ``RaggedFaceData``, removing the per-face layer cap.
   - Added the ``cratermaker`` CLI (``info``, ``show3d``, ``plot``, and ``migrate``) and Python migration helpers (``migrate_surface_storage`` and ``migrate_counting_storage``) to convert legacy NetCDF simulations created with versions prior to 2026.12.0. The CLI can also be run as ``python -m cratermaker``.

- Major performance, startup, memory, and export improvements across Rust and Python components. `David Minton`_

   - Moved icosphere Voronoi mesh generation, Deserno point distribution, coincident-node merging, and spherical KD-tree indexing (``SphericalKDTree``) into Rust, speeding up high-resolution icosphere generation by ~23× and spatial queries by ~30×.
   - Sped up ejecta volume-balance solving in Rust by exploiting algebraic linearity in ``frac_ejrim`` and eliminating redundant ``BasicMoonCrater`` initialization.
   - Added lazy module exports (PEP 562) and deferred heavy visualization/GIS imports, cutting ``import cratermaker`` startup time from ~4.4 s to ~0.03 s. Made ``Surface._is_same_grid`` metadata-only (eliminating redundant ``grid.nc`` loads on reload) while strengthening grid-match validation with structural counts, Zarr manifest checks, and ``hireslocal`` superdomain parameters.
   - Switched crater batching in ``CraterQueueManager`` to lazy ``LocalSurface`` evaluation, reducing peak memory usage by up to 52% during large simulations.
   - Fixed and accelerated export utilities across ``Surface``, ``LocalSurface``, ``Counting``, and ``Simulation``, including single-pass columnar SCC/CSV export and activating ``Counting.to_vector_file`` for GeoPackage and Shapefile export.

- Made the degradation model of Minton et al. (2019) and Riedel et al. (2020) configurable through new ``BasicMoonMorphology`` and ``RealMoonMorphology`` parameters (``fe``, ``deg_rb``, ``deg_psi_1``, ``deg_psi_2``, ``deg_delta``, ``deg_kv1``, ``deg_neq1``, ``deg_eta``, ``deg_gamma``, ``deg_beta``, ``deg_kd1`` and ``ejecta_soften_factor``). The reach of each crater's distal degradation, ``fe``, now defaults to 20 crater radii (it was fixed at 100), and ``deg_delta`` to ``0.5`` (was ``1.0``), so each crater degrades its surroundings more strongly over a smaller area. :issue:`179` :pull:`181` `David Minton`_

   - Fixed subpixel degradation, which was applied only over the span of crater times within a batch, leaving the time between batches undegraded, and which spread each unresolved crater's degradation over :math:`\pi R^2 f_e` instead of :math:`\pi (f_e R)^2`.
   - Fixed distant craters, including those in the superdomain of a ``hireslocal`` surface, not degrading the area around them. A crater whose degradation the mesh resolves now has a region out to ``fe`` crater radii, and the superdomain is sized with this reach.

- Replaced the ejecta ray model with the layered CTEM model of Blevins et al. (2025), based on Minton et al. (2019), with new parameters ``ray_nmax``, ``ray_npatt``, ``ray_reduction``, ``ray_p`` and ``ray_q``. With rays on, each crater's distal degradation follows its rays. ``Crater.maker`` takes ``ray_rotation`` and ``ray_target`` to rotate a crater's ray pattern or point its strongest ray at a location. :issue:`179` :pull:`181` `David Minton`_
- Fixed a discontinuity in the inner walls of craters formed on existing topography and a seam at the lowest wall level of multiring basins. A crater formed inside a deeper older crater no longer has its reference plane above the ground inside its rim. :issue:`179` :pull:`181` `David Minton`_
- Realmoon crater formation is now about as fast as basicmoon, with morphometry sampling, ejecta volume balance and field drawing in Rust and texture finishing in parallel. Large realmoon craters on meshes finer than their field grid get procedural roughness down to the mesh scale. Added the ``hfield_model_file`` and ``hfield_pix`` arguments to ``RealMoonMorphology``. :issue:`179` :pull:`181` `David Minton`_
- Added standard analysis plots in ``cratermaker.utils.plotting_utils`` and SFD computations in ``cratermaker.utils.sfd_utils``. :issue:`179` :pull:`181` `David Minton`_

   - ``SFDPlot`` draws cumulative, differential, R-plot and Hartmann presentations of observed, emplaced, expected, equilibrium and saturation populations with isochrons and several error-bar methods, and ``TimeSeriesPlot``, ``CorePlot``, ``AgeDistributionPlot`` and ``TransectPlot`` cover the other standard plots.
   - New ``Simulation`` methods ``plot_sfd``, ``plot_density_vs_time`` and ``plot_isochrons``, and ``Counting`` methods ``plot_sfd``, ``plot_density_vs_time``, ``get_diameters``, ``counting_area``, ``completeness_diameter`` and ``to_craterstats``. ``Simulation.plot_panels`` builds multi-panel figures from named panels or callables, and ``Simulation.animate`` encodes a range of intervals into an MP4 with ``ffmpeg``.
   - ``save_actions="default"`` now saves a two-panel hillshade and CSFD figure each interval when counting is active.

- ``show3d`` and ``pyvista_plotter`` changes: a ``log_scale`` option (toggled with the "g" key); without ``interval`` they show the live state of the simulation, including craters emplaced since the last save; and fixed a failure when counting is on but no craters have been emplaced. `David Minton`_
- Packaging and CI changes. :issue:`179` :pull:`181` `David Minton`_

   - The dependency list now names only the packages Cratermaker uses directly, with minimum versions, and drops ``dask``, ``distributed``, ``bottleneck``, ``trimesh``, ``datashader``, ``geoviews`` and ``pyogrio``. Added an optional ``awkward`` extra for ``LocalSurface.get_ragged_awkward``.
   - Added a ``ci_tests`` GitHub Actions workflow that runs the Rust and Python test suites on Python 3.12 and 3.13 on every push and pull request, plus a weekly run against the latest and the lowest declared dependency versions to catch upstream breakage early.

- Overhauled the documentation: the User Guide index is a grid of illustrated cards, with new pages for the command-line interface and subsurface tracking and a rewritten Default Behavior page; all examples use the current API; and the ``sphinx_autosummary_accessors`` extension, which blocked newer Sphinx versions, is removed. :issue:`179` :pull:`181` `David Minton`_

:release:`v2026.11.0-alpha`
---------------------------

.. _whats-new.2026.11.0-alpha:

- Improved performance by moving most of the crater formation into Rust. :issue:`150` :pull:`152` `David Minton`_

   - Crater formation (``form_crater``) is now a single compiled call per crater, using a Rust pipeline shared by the "basicmoon" and "realmoon" morphology models. Each batch of non-overlapping craters is formed in parallel.
   - Moved the reference surface fit, the degradation function, the search for the extent of a crater's region (``rmax``), and the projectile to transient crater scaling into Rust.
   - Faster region building for large craters, and the crater region is reused as the ejecta region when the two are the same.
   - Slope collapse now only revisits the faces near those that changed in the previous iteration, which greatly reduces its cost for large craters.
   - Faster crater creation, with fewer internal copies of each crater and faster sampling from truncated normal distributions.
   - The counting component no longer extracts a tagging region for each crater when ``save_observed`` is off.
   - Removed the Python implementations of ``crater_shape``, ``ejecta_shape``, ``compute_ejecta``, and ``ejecta_burial_degradation`` that are replaced by the Rust pipeline.
   - Results agree with the previous version to within rounding error, except where noted below.

- Each crater's projectile properties (velocity, impact angle, and direction) are now drawn once instead of twice. This changes the random numbers each crater receives, so a simulation run with the same ``rng_seed`` gives different, but statistically equivalent, results than earlier versions.
- ``Crater.maker(..., monte_carlo=False)`` now gives a vertical impact due north at the mean velocity, as documented, instead of reusing the angle and direction of an earlier crater.
- Fixed a bug where the "realmoon" ejecta blanket was always computed at a bearing of 0, so it did not vary with azimuth along with the crater rim. This also fixes a crash when using the "realmoon" model with ``dorays=True``.
- Fixed a bug where the ejecta fraction of the rim height (``frac_ejrim``) of the rings of complex and multiring craters was limited to be at least 1, rather than at most 1, after volume conservation.
- Fixed a bug where quasi-Monte Carlo craters read from a file were not reproducible with ``rng_seed``, because they were created without the simulation's random number generator. ``Crater.from_file`` and the related ``from_csv_file``, ``from_scc_file``, and ``from_xarray`` methods now pass their keyword arguments on to ``Crater.maker``.
- Copying a "realmoon" crater now keeps the PSD data it has already generated and its rings (as independent copies), and no longer draws random numbers.
- Added a ``morphology_type`` argument to ``Crater.maker`` to set the morphology type of a crater, and a new example showing the basic morphology types.
- Added the ``save_observed`` and ``save_emplaced`` arguments to separately control the saving of observed and emplaced craters.
- Emplaced craters are now saved even when counting is turned off. :issue:`142` :pull:`143`
- Fixed a grid aliasing problem and a resolution limitation of the HiResLocal surface. :issue:`144` :pull:`145`
- Increased the size of the crater id from uint32 to uint64 to prevent hash collisions, and made the crater id type consistent throughout. Crater ids are stored as int64 when exported to a GeoPackage, which has no unsigned 64-bit type. :issue:`146` :pull:`147`
- Fixed incorrect values returned by the Neukum production function. :issue:`148` :pull:`149`
- Fixed aliasing in ``Surface.to_raster``.
- Fixed a discontinuity in the crater profile.
- Fixed an artifact in "realmoon" profiles across the 0/360 degree bearing boundary, and improved the performance of the profile interpolation.
- Fixed ``LocalSurface.extract_subregion``, which was missing the buffer faces and nodes around the subregion.
- Fixed the value used when removing a crater tag from the surface.
- Fixed the velocity distribution in the random projectile velocity example.
- Other performance improvements, including building local surface arrays in Rust and caching the simulation directory.
- Updated the default label to report "Time (elapsed)"" and "Time (BP) instead of the more ambiguous "Age"


:release:`v2026.10.3-alpha`
---------------------------

.. _whats-new.2026.10.3-alpha:

- Improved performance of experimental "realmoon" morphology model. :issue:`140` :pull:`141` `David Minton`_


:release:`v2026.10.2-alpha`
---------------------------

.. _whats-new.2026.10.2-alpha:

- Improved documentation and added a new save_action example. :issue:`138` :pull:`139` `David Minton`_
- Changed ambiguous arguments: `density` is now either `target_density` or `projectile_density`, likewise for `mass`, and other projectile parameters.

.. _whats-new.2026.10.1-alpha:

:release:`v2026.10.1-alpha`
---------------------------


- Added ability to pass callable functions as save_actions. :issue:`136` :pull:`137` `David Minton`_
- Updated ring generator for complex craters.


.. _whats-new.2026.10.0-alpha:

:release:`v2026.10.0-alpha`
---------------------------

- First draft of the RealisticMoonMorphology (accessible via morphology="realmoon" argument) is now available for preview and testing. :issue:`18` :pull:`134` `David Minton`_

   - Implemented all 1D PSD-based parameters: `radius`, `rim_height`, `rim_width`, and `floor_radius`.
   - Made improvements to stability of crater profile function to avoid NaN values.
   - Improved aesthetics of the pyvista_plotter defaults, including adding a new PyVista theme called "cratermaker".
   - Increased the size of the region used to compute the reference surface for emplacing craters, but only use the portion inside the rim radius in order to prevent issues of small region producing anomolously large slopes.
   - Turn off volume conservation when reading in craters from file
   - Allow conserve_volume=False argument to be respected when a modified copy of a Crater is made
   - Switched to a linear rim uplift model with fewer free parameters. Fixed issue where rng was not being passed to the sampling functions when making craters.
   - Updated morphology of rims to use a gaussian rim uplift and now define ejecta thickness at rim as a fraction of the rim height. Switched to using relative elevation for rim as rim_height instead of absolute rim_elevation
   - Overhauled profile functions again and fixed issue that was causing old datasurface to not be recognized as the same when parameters were called the same. This was done by turning off Monte Carlo scaling when setting the superdomain values so that they are deterministicly computed.
   - Fixed problem that was causing reloads of datasurface to revert to the default resolution because it did not save the dem_file_list argument. The _user_defined argument list gets reset when calling super().__init__() functions inside of __init__, so any arguments set before calling the base class must be restored to this list.
   - Rearranged code for extracting pix values so that you don't have to fetch it from the source if you are reading in an old run where it's already defined.
   - Fixed inconsistency in the definition of pix when using DataComposer to retrieve cylindrical LOLA data. The returned value should be m/px not px/deg.
   - Fixed issue that was causing parameters to not be saved to file in DataSurface, so old surfaces were not being recognized even though they were the same.
   - Fixed issues fetching high resolution data and polar data above 87.5 degrees
   - Fixed issue with selecting PDS files for polar data when a feature straddles a +/-60 deg latitude line
   - Removed old macos-14 from build, test, and deploy actions
   - Removed ubuntu arm from testing due to dependency issue
   - Removed intel mac and arm64 ubuntu from action matrix
   - Improved the parallel efficiency of the apply_diffusion function
   - Removed the interpolated fill function as it causes issues near boundaries of NAC DTMs. Allow hillshade parameters azimuth, solar_angle, and blend_mode to be passied in as kwargs in the plot method.
   - Generalized the basic update_elevation and add_data methods to be able to use raster datasets, rather than needing a separate data_composer context manager. This allows any type of arbitrary dataset data to be added to any surface.
   - Fixed problem causing restarted runs to fail due to Counting not being able to read in all of the data because the Morphology component has to be initialized after Counting.
   - When applying a dataset to a surface, only update the surface with values that are not NaN
   - Fixed problem that occurs when passing overwrite=True to add_data when the dataset is new and there are NaN values in  the data. Dataset has to be created first before mask is made
   - Switched from positional arguments to keyword arguments for calls to add_data
   - Fixed problem where the input data source was altered when passed to the DataComposer.
   - Fixed issue that occurs when trying to use an SLDEM tile that goes past the SLDEM latitude boundaries of +/-60.
   - Allow the Counting plotter to accept custom surfaces
   - Fixed issue causing failure of datasurface for low resolution mid latitude locations because sldem is only available for 256 and 512 pix/deg
   - Fixed problem that was causing 429 errors when trying to download large datasets from the PDS line-by-line. Lines are now chunked into increments of 1000
   - Fixed problem fetching LOLA dems because unlike all of the other datasets, only sldem256 does not use zero-padded integers for the latitude range in the file name.
   - Restructured the code to move the elevation change step to the end of form_crater so that all of diffusion steps are applied to the pre-existing surface before drawing the main crater shape.
   - Added new azimuthal gradient calculator function
   - Simplified the hash variable for datasurface to avoid regridding when not necessary
   - Removed the fit_rim function and the dependence on OpenBLAS
   - Removed rim fitting example
   - Fixed issue where sometimes the ejecta_region was smaller than the crater_region. The ejecta_region radius is now adjusted to be no smaller than crater_region
   - Updated morphometric coefficients.
   - Fixed incompatabilities with newer versions of UxArray that don't allow calling .sel() using both n_face and n_node
   - Fixed issues getting correct indices for nodes due to changes in UxArray
   - Swapped out netcdf4 for h5netcdf engine for open_mfdataset
   - Added a reset method to the MorphologyCrater that is called after forming, which allows crater objects to be re-used in different contexts
   - Added a new load method that will load a particular interval of saved data into a Simulation
   - Reduced the time taken to get a volume estimation for small craters.
   - Fixed a bunch of issues related to getting an estimated initial volume
   - Made the monte_carlo flag more consistent throughout the components. Added ability to disable monte carlo sampling for a single Crater instance via an argument.
   - Lifted the restriction on Python 3.14.


.. _whats-new.2026.9.0-alpha:

:release:`v2026.9.0-alpha`
--------------------------

- Overhauled much of the morphology code in preparation for a set of much improved morphology models in the works. :issue:`130` :pull:`132` `David Minton`_
   - Built new profile function with controllable morphology inputs, and nesting for basins/complex craters/concentric craters.
   - Improved the models for crater morphometry initial conditions.
   - Removed the `fit_rim` function. This is being re-written as part of the development of the improved morphology models. Removing this allows the code to be compiled without requiring an OpenBLAS library install.
   - Fixed a number of edge case bugs when fetching default datasets using the DataSurface.
   - Fixed problem that arose due to selecting both faces and nodes in a LocalSurface with newer versions of UxArray. Now only faces are selected.
- Added new functionality to the `Surface.add_data()` method that allows arbitrary raster data to be applied to any mesh as an associated UxArray DataArray. `David Minton`_ and `Leo Minton`_

.. _whats-new.2026.5.0-alpha:

:release:`v2026.5.0-alpha`
--------------------------

- Fixed :issue:`128` :pull:`129` by ensuring that the Scaling model gets assigned to the Morphology model, and that density can be passed as an argument to the `new_projectile` method. `David Minton`_


.. _whats-new.2026.4.4-alpha:

:release:`v2026.4.4-alpha`
--------------------------

- Fixed :issue:`124` :pull:`125` `David Minton`_
- Fixed a problem where the Simulation's rng was not being passed to the Crater wrapper, so that the simulation.Crater was not producing repeatable results. :pull:`125` `David Minton`_
- Removed "addopts = tests" option from the pytest.ini addopts so that individual tests can be run rather than always all of them. :pull:`125` `David Minton`_

.. _whats-new.2026.4.3-alpha:

:release:`v2026.4.3-alpha`
--------------------------

- Fixed :issue:`106` :pull:`123` `David Minton`_
- Fixed format_large_units to handle negative values.
- Added a colorbar and a minimum_plot_width option to the plot method of Surface. :pull:`123` `David Minton`_

.. _whats-new.2026.4.2-alpha:

:release:`v2026.4.2-alpha`
--------------------------

- Improved the documentation with more thorough discussion of how Quasi Monte Carlo works and how its behavior can be modified in the production user guide. :pull:`122` `David Minton`_
- Fixed a bug that was causing a failure when numpy>2.3. This was caused by sloppy conversions between 0-d Numpy arrays and floats. Conversions are now done explicitly for the affected root finding functions.
- Fixed :issue:`121` :pull:`122` `David Minton`_
- Fixed a bug causing the Neukum production functions to revert to the Moon if version was specified but not target, which caused the plots to show only the Moon versions instead of the Moon and Mars. `David Minton`_

.. _whats-new.2026.4.1-alpha:

:release:`v2026.4.1-alpha`
--------------------------

- Fixed minor issues with documentation to ensure all elements are included in the build. `David Minton`_
- Fixed problem where the Neukum production function was creating too many basins by adjusting the power law exponent of the upper extrapolation to be steeper by -5.0. :pull:`120` `David Minton`_

.. _whats-new.2026.4.0-alpha:

:release:`v2026.4.0-alpha`
--------------------------

- Fixed bug that was causing incorrect polar data files from being requested from the PDS for DataSurface :pull:`112` `David Minton`_ `Leo Minton`_
- Fixed bug that was causing `fill_value` and `dtype` arguments to be ignored in `add_data`. :pull:`114` `David Minton`_ `Leo Minton`_
- Created a new system to retrieve, merge, and apply data to surfaces :pull:`118` `Leo Minton`_
- Added Quasi-Monte Carlo :pull:`119` `David Minton`_ `Austin Blevins`_`

.. _whats-new.2026.3.7-alpha:

:release:`v2026.3.7-alpha`
--------------------------

- Include new argument pass-throughs for the show3d methods to better control PyVista output. :pull:`104` `David Minton`_
- Updated the README with better instructions. :pull:`105` `David Minton`_


.. _whats-new.2026.3.6-alpha:

:release:`v2026.3.6-alpha`
--------------------------

- More updates to the documentation, including the return of the long-running DataSurface examples thanks to an upgrade in our ReadtheDocs time limit, and a fancy new animated gif of the Moon being bombarded for the visualization user guide. :pull:`101` `David Minton`_

.. _whats-new.2026.3.5-alpha:

:release:`v2026.3.5-alpha`
--------------------------

- Gave the documentation pages a thorough makeover. :pull:`99` `David Minton`_

   - Updated the icons for the documentation pages to be more visually appealing and to better represent the content of each page.
   - Improved the formatting of the documentation pages to make them more readable and easier to navigate.
   - Added new sections to the user guide, including a new section on visualizing and exporting data.

.. _whats-new.2026.3.4-alpha:

:release:`v2026.3.4-alpha`
--------------------------

- Fixed bug that was causing restarted runs to fail with the message "AttributeError: Crater has no attribute 'measured_depth_to_diameter'."  :pull:`96` `David Minton`_

.. _whats-new.2026.3.3-alpha:

:release:`v2026.3.3-alpha`
--------------------------

- Fixed bug that was causing cookie cutting to extend beyond the crater rim. :pull:`93` `David Minton`_

.. _whats-new.2026.3.2-alpha:

:release:`v2026.3.2-alpha`
--------------------------

- Major refactoring, fixes to plotting tools, and improved installation documentation. :pull:`91` `David Minton`_

   - Refactored the names of components to remove the word "simple" when not referring to simple crater morphology to avoid terminology confusion. This is a major API-breaking change, so be forewarned. `SimpleMoon` is now `BasicMoonMorphology`. `SimpleCount`is now `DepthCount`. `Du2025` is now `RealisticMoonMorphology`.
   - Global surface labels now have no line break by default and are placed above the main plot.
   - Turned off scalebar by default in the default Simulation save_action.
   - Placed the plt.close() call after both show and save have been called so that the plot is active until the end.
   - Restructured installation guide page to put dependency install instructions at the beginning.

.. _whats-new.2026.3.1-alpha:

:release:`v2026.3.1-alpha`
--------------------------

- Improvements to tally calibration, core structure, and documentation. :pull:`89` `David Minton`_

   - Overhauled the crater tally system with a new set of function that correlate the measured crater depth-to-diameter with degradation state.
   - For long-running examples that use DataSurface, it will now just display a pre-rendered image instead of running the script so that the documentation can be built within the Readthdocs time limit.
   - Improved the way that components are imported in the top level of the project.
   - Improved the consistency of docstrings for class properties.
   - Added the missing earget API page.
   - Improved the organization of the API pages.

.. _whats-new.2026.3.0-alpha:

:release:`v2026.3.0-alpha`
--------------------------

- Major improvements to documentation and recalibration of the degradation function. :pull:`87` `David Minton`_

   - Recalibrated the visibility and degradation functions based on how Cratermaker computes depth-to-diameter ratios, which is slightly different than how CTEM did it.
   - Added a new example showing how to use the degradation state function to estimate the degradation state of a crater based on its depth-to-diameter ratio and how it compares with applied diffusion.
   - Fixed issue causing cross references to not render as links in the documentation.
   - Fixed bug in :py:func:`~cratermaker.utils.general_utils.format_large_units` that would cause it to give the wrong units for volume. Also added an area formatting option.

.. _whats-new.2026.2.10-alpha:

:release:`v2026.2.10-alpha`
---------------------------

- Added new function `add_save_action()` that will append a single item to a component's `save_actions` list.
- Fixed a number of issues with saving and plotting HiResLocal surfaces.
- Added a new `relative_location` argument that can be used with the `MorphologyCrater` and its derivatives, and thus can be passed down via the emplace method. Updated the example that uses it to generate a spiral of craters.
- Now both the `Morphology` and `Counting` models have a Crater attribute that can be used to instantiate specialty craters by their chosen Morphology type.  When a Counting object is associated with a Morphology, its Crater attribute takes on the the class defined by its Morphology's Crater attribute.
- Added `ask_overwrite` flags to the export functions that can temporarily override the object's set value during an export operation.
- Changed `measure_degradation_state` to return the degradation state instead of a Crater. Dropped the number of faces down to for counting from 100 to 30 to capture 3 pix diameter craters. :pull:`86` `David Minton`_

.. _whats-new.2026.2.9-alpha:

:release:`v2026.2.9-alpha`
--------------------------

- Improved a number of issues with tallying and configuration file saving. :pull:`83` `David Minton`_

   - Improved counting stability by increasing the number of faces required for a crater to be countable to 100.
   - the `.tally()` method in `Counting` now takes a `measure_rim` argument, which calls `fit_rim()`. Because of how expensive and unreliable rim fitting is currently, by default it is set to False.
   - Improved handling of config file saving and initializing simulations from config.
   - Fixed fixed problem that was causing neukum production functions to select the wrong version when the target body changed on a reload from config files.

.. _whats-new.2026.2.8-alpha:

:release:`v2026.2.8-alpha`
--------------------------

- Added a new "save_actions" parameter that can be set by any component class and is used to invoke specific method calls on the component when its .save() method is called. This is useful to trigger specific postprocesing actions, like plotting or exporting, at the end of each interval of a Simulation run. :pull:`82` `David Minton`_

.. _whats-new.2026.2.7-alpha:

:release:`v2026.2.7-alpha`
--------------------------

- Fixed bugs introduced due to hastily trying to get the last two releases out. `David Minton`_

.. _whats-new.2026.2.6-alpha:

:release:`v2026.2.6-alpha`
--------------------------

- Fixed minor issues with plotting and documentation. `David Minton`_

.. _whats-new.2026.2.5-alpha:

:release:`v2026.2.5-alpha`
--------------------------

- Fixed some issues with the tally system and added a new function for Surface that can compute the lon,lat location of a point given its distance and bearing from a known location, or the center of a local surface if called from one. This is useful to place a crater on a HiResLocalSurface at a specific location relative to the center without trying to figure out what lat,lon coordinates to use. `David Minton`_

.. _whats-new.2026.2.4-alpha:

:release:`v2026.2.4-alpha`
--------------------------

- Fixed a bug causing local grid files to be deleted on a Simulation reset. `David Minton`_

.. _whats-new.2026.2.3-alpha:

:release:`v2026.2.3-alpha`
--------------------------

- Increased performance by reducing the number of computations when forming craters and to hold off on sorting the tag layers on save and tally. This also improved memory usage by explicitly removing complex data from the crater lists after tallying is finished. :pull:`77` `David Minton`_

.. _whats-new.2026.2.2-alpha:

:release:`v2026.2.2-alpha`
--------------------------

- Minor changes to improve the reliability of the export tools when exporting multi-interval runs. `David Minton`_

.. _whats-new.2026.2.1-alpha:

:release:`v2026.2.1-alpha`
--------------------------

- Fixed a bug that was causing craters on slopes to be "stuck" in the tally. This involved a substantial overhaul of the way that craters are processed, including a complete redesign of the system for computing the mean plane that craters are emplaced on.  :pull:`73`: `David Minton`_
- Added new plotting tools for Counting and incorporated it into the Simulation with a "include_counting" option in .plot(). :pull:`74`: `David Minton`_

.. _whats-new.2026.2.0-alpha:

:release:`v2026.2.0-alpha`
--------------------------

- Subtantial API changes to the Simulation.run() and .populate(), as well as the Production.populate() methods. Time before present is now called "time" rather than "age." Instead of specifying "age" and "age_end" you now specify "time_start" and "time_end" in units of My before present. The "age" argument is kept for backwards compatability, though it now has a specific meaning of "time_start=age" and "time_end=0". This keeps the terminology consistent with the idea that time is counting down to the present rather than counting up from the past. `David Minton`_
- Added new export methods, including a Spatial Crater Count exporter that will export crater counts in `Craterstats <https://github.com/ggmichael/craterstats>`__ format. The default export method for Simulation is now "OpenCraterTool," which will produce an SCC output of crater counts along with a geotiff file that can be loaded up easily into QGIS with the `OpenCraterTool <https://github.com/thomasheyer/OpenCraterTool>`__ plugin. `David Minton`_
- Added a new "cleanup" function to clean out old simulation data. This is used in the examples to ensure that they can run without prompts about overwriting existing data. `David Minton`_
- Made a number of improvements to the Crater object so that craters are more efficiently processed for emplacement. `David Minton`_


.. _whats-new.2025.12.2-alpha:

:release:`v2025.12.2-alpha`
---------------------------

- Improved the camera focusing in the `show` method of Surface and HighResLocalSurface to better center on the specified location. `David Minton`_
- Fixed the formatting of the documentation so that the grid icons are clickable and also can resize properly on small screens. `David Minton`_

.. _whats-new.2025.12.1-alpha:

:release:`v2025.12.1-alpha`
---------------------------

- Added new DataSurface type that can initialize surface topography from DEM files. :pull:`68` `David Minton`_
- Added new Counting class for crater counting and rim fitting. :pull:`68` `David Minton`_


.. _whats-new.2025.11.3-alpha:

:release:`v2025.11.3-alpha`
---------------------------

- Ensure that the Simulation is saved before the components are exported.

.. _whats-new.2025.11.2-alpha:

:release:`v2025.11.2-alpha`
---------------------------

- Added export methods to Surface, LocalSurface, and Simulation. Surface data can now be exported to VTK, GeoPackage, ESRI Shapefile, and more. :pull:`67` `David Minton`_


.. _whats-new.2025.11.1-alpha:

:release:`v2025.11.1-alpha`
---------------------------

- Minor fix that allows example scripts to show interactive output in the Sphinx Gallery.


.. _whats-new.2025.11.0-alpha:

:release:`v2025.11.0-alpha`
---------------------------


- Major updates to documentation and GIS exporting tools. :pull:`66` `David Minton`_


.. _whats-new.2025.10.1-alpha:

:release:`v2025.10.1-alpha`
---------------------------


- Minor updates to exporting tools.


.. _whats-new.2025.10.0-alpha:

:release:`v2025.10.0-alpha`
---------------------------


- Added crater user guide by :pull:`55` `Dennise Valadez`_


.. _whats-new.2025.4.1-alpha:

:release:`v2025.4.1-alpha`
--------------------------

Bug Fixes
~~~~~~~~~

- Fixed broken dependencies in environment definitions.

Contributors
~~~~~~~~~~~~

- `David Minton`_


.. _whats-new.2025.4.0-alpha:

:release:`v2025.4.0-alpha`
--------------------------

What’s Changed
~~~~~~~~~~~~~~

-  Wheels built for Linux and Mac are now deployed to PyPI.
-  Restructure code to remove the strict dependency on the conda only
   packages by `David Minton`_ :pull:`16`

Contributors
~~~~~~~~~~~~

- `David Minton`_


.. _whats-new.2024.11.0-alpha:

:release:`v2024.11.0-alpha`
---------------------------

- Updated the requirements to use newer versions of xarray and uxarray. It should be compatible with Numpy 2 now.
- UxArray changed the `face_area` calculation to use the true dimensions rather than assuming a unit sphere. Changed it so that the area of faces is correct and added a new test.`

Contributors
~~~~~~~~~~~~

- `David Minton`_

.. _whats-new.2024.8.0-alpha:

:release:`v2024.8.0-alpha`
--------------------------

- Prerelease for development and testing.

Contributors
~~~~~~~~~~~~

- `David Minton`_
- `Austin Blevins`_
- `Jun Du`_
- `Dennise Valadez`_
- `Elizabeth Norman`_
- `Leo Minton`_

.. _David Minton: https://github.com/profminton
.. _Austin Blevins: https://github.com/austinblevins
.. _Jun Du: https://github.com/jundu-dr-crater
.. _Dennise Valadez: https://github.com/dennvee
.. _Elizabeth Norman: https://github.com/enorman98
.. _Leo Minton: https://github.com/leo-minton
