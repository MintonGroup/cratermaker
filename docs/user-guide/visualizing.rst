.. currentmodule:: cratermaker

.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()


.. image:: ../_images/visualizing_icon.svg
    :alt: Visualizing
    :align: center
    :width: 300px
    :class: dark-light


.. _ug-visualizing:



Visualizing Cratermaker Data
============================

Cratermaker's |Simulation| class has a number of built-in methods for visualizing output data. These include |sim.show3d|, which will visualize both the surface mesh and crater counts with `PyVista <https://docs.pyvista.org/>`__, and |sim.plot| for making 2D plots with `Matplotlib <https://matplotlib.org/>`__ and `GeoPandas <https://geopandas.org/en/stable/>`__. Source installations also include ``cratermaker-gui``, a native cross-platform 3D desktop workbench (``iced`` + ``wgpu``) that can inspect and run simulations directly (via ``cratermaker gui`` or ``cargo run --release -p cratermaker-gui``; see :ref:`ug-cli-gui`). In addition, the internal UxDataset representation of |Surface| data can be visualized with the array of tools available using the `UxArray <https://uxarray.readthedocs.io/en/latest/index.html>`_ package. You can also export data in a number of different formats using the |sim.export| method.


Visualizing with PyVista
------------------------

The |sim.show3d| method is a fast way to get a fully three dimensional visualization of a surface. In the example below, we emplace a 500km crater onto a lunar surface at 30° N latitude, 25° E longitude.


.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(grid_level=7)
    sim.emplace(diameter=500e3, location=(25,30))
    sim.show3d()

.. ipython:: python
    :okwarning:
    :suppress:

    # Generate the example data so that we can open it up with the PyVista plotter directly.
    from cratermaker import cleanup, Simulation
    import pyvista
    cleanup()
    sim = Simulation(sim_dir="simdata", grid_level=7, overwrite=True)
    sim.emplace(diameter=500e3, location=(25,30))
    sim.save()

.. pyvista-plot::
   :caption: Using show3d to visualize the surface mesh.
   :include-source: False 

    >>> # The pyvista-plot tool apparently doesn't recognize the show3d method, so we will just show how to do this manually with pyvista.
    >>> from cratermaker import Simulation
    >>> import pyvista as pv
    >>> sim = Simulation.load("simdata")
    >>> plotter = sim.pyvista_plotter()
    >>> plotter.show()


There are a number of different options for data to display by passing the "variable_name" argument to paint the surface mesh with colors using the particular data variable you want. To see what is currently available on your surface, you can inspect the |surface.face_variables| property for their names. For our simulation, we could plot the regolith thickness, like:


.. code-block:: python

    sim.show3d(variable_name="regolith_thickness")


.. pyvista-plot::
   :caption: Using show3d to visualize the surface mesh.
   :include-source: False 

    >>> # The pyvista-plot tool apparently doesn't recognize the show3d method, so we will just show how to do this manually with pyvista.
    >>> from cratermaker import Simulation
    >>> import pyvista as pv
    >>> sim = Simulation.load("simdata")
    >>> plotter = sim.pyvista_plotter(variable_name="regolith_thickness")
    >>> plotter.show()



When using as a standalone tool (not embedded in a website like here), you can bring up a menu of options using the "h" key. For instance, you can cycle through all of the surface datasets using the "j" key.  Sometimes you may want to have more control over the visualization. In this case, you can use the |sim.pyvista_plotter| method to get direct access to the PyVista plotter object, which you can then customize with all of the tools available in the PyVista documentation. For instance, you could add a fancy space background and some custom lighting to make your visualizations look extra spacy.

.. code-block:: python

    sim = Simulation(
        sim_dir="quasimc",
        seed=230982307,
        grid_level=9,
                overwrite=True,
        quasimc_file="qmc_input.csv",
        save_observed=False,
        save_emplaced=False,
        save_actions=[],
    )
    sim.largest_crater = 200.0e3
    sim.run(age=4310, time_interval=10)

This high resolution simulation could take many hours to run, and it would be inconvenient to re-run it just to export data. In a separate script, we can open up the old data and export it all to VTK format:

.. code-block:: python

    from cratermaker import Simulation

    sim = Simulation(
        sim_dir="quasimc",
        reset=False
    )
    sim.export(interval=None, driver="VTK")


Notice that we don't have to supply any information about the grid, as these are stored in the old simulation's configuration data file "cratermaker.yaml".  Upon running this, the code will output VTK files for each interval and place them in the "exports" folder. Alternatively, we can also just use the built-in method :py:meth:`~cratermaker.components.surface.Surface.to_vtk_mesh` that can convert the surface of any saved interval into a VTK mesh that can be imported directly into PyVista. 

Here I've included a script for generating a movie of the surface evolution of the Moon.  The CSV file used in this example is :download:`qmc_input.csv </_static/qmc_input.csv>`.

.. code-block:: python

    from pathlib import Path

    import numpy as np
    import pyvista as pv
    from cratermaker import Simulation, progress_bar

    # Fraction of the frame height filled by the Moon's disk in the animation
    MOON_FILL = 0.9

    simname = "quasimc"


    # Set up some spacey looking lighting and background
    pv.set_plot_theme("dark")
    pl = pv.Plotter(off_screen=True, lighting="none", window_size=(1280, 960))
    pl.enable_hidden_line_removal()
    light = pv.Light()
    light.set_direction_angle(30, -40)
    cubemap = pv.examples.download_cubemap_space_16k()
    _ = pl.add_actor(cubemap.to_skybox())
    pl.set_environment_texture(cubemap, is_srgb=True)
    pl.add_light(light)
    pl.open_movie(simname + "-anim.mp4")


    # This will rotate the Moon 1.5 times so that it starts facing the far side with South Pole-Aitken, and ends facing the near side
    def rotation_angle(frac):
        return 180 + (360 + 180) * np.sqrt(frac)


    # Read in the Simulation data and iterate over all saved intervals
    sim = Simulation(sim_dir=simname, reset=False)

    firstflag = True
    for interval in progress_bar(
        range(sim.interval + 1),
        desc="Creating animation...",
        unit="interval",
        total=sim.interval + 1,
    ):
        # Time is poorly constrained in this early epoch, so the 4310 My bp simulation start time could in reality be representative of anything from the high 4400s to the mid 4200s.  
        # The amount of cratering wouldn't change, just the relationship between the number of craters and the time. once you get close to Imbrium at 3922, the simulation time is probably pretty close to accurate.
        if interval < 27: 
            label = "Time: Pre-Nectarian"
        else:
            label = "default"

        pl = sim.pyvista_plotter(
            plotter=pl,
            interval=interval,
            include_counting=False,
            label=label,
            time_label=True,  # Pare down the default label set to just time (in My before present)
            interval_label=False,
            elapsed_label=False,
            N_label=False,
            enable_interactive=False,  # Turns off interactive key events, which will otherwise cause the impact flashes to be turned off by default
        )

        pl.actors["Moon"].rotate_z(rotation_angle(frac=interval / sim.interval))

        if firstflag:
            # Place the camera on the +x axis (as view_yz) at the distance where the Moon's disk fills MOON_FILL of the frame height:
            # the limb is seen at an angle alpha from the center with sin(alpha) = R / d, and tan(alpha) / tan(view_angle / 2) is
            # the fraction of the half-height it fills
            R = sim.target.radius
            alpha = np.arctan(MOON_FILL * np.tan(np.radians(pl.camera.view_angle / 2)))
            d = R / np.sin(alpha)
            pl.camera_position = [(d, 0.0, 0.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]
            pl.camera.clipping_range = (d - 1.1 * R, d + 1.1 * R)
            firstflag = False

        pl.show(auto_close=False)
        pl.write_frame()

    # Add a few extra frames at the end to let the animation linger on the final state
    for _ in range(30):
        pl.write_frame()

    pl.close()



.. video:: ../_images/quasimc-anim.mp4
    :alt: Quasi-Monte Carlo simulation of the Moon
    :align: center
    :class: dark-light


Two-Dimensional Plots
----------------------

Two dimensional plots of the surface can be made with the |sim.plot| method, which uses `Matplotlib <https://matplotlib.org/>`__ and `GeoPandas <https://geopandas.org/en/stable/>`__. This is useful for making quick plots of the surface, and also for plotting crater counts. For instance, to make a simple plot of the surface mesh colored by regolith thickness for a local crater:

.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import Simulation, cleanup
    import shutil
    cleanup()
    sim = Simulation(
        surface="hireslocal",
        local_location=(0, 0),
        resolution=50.0,
        local_radius=20.0e3,
        seed=80982453,
    )
    sim.emplace(diameter=10e3, location=(0, 0))
    sim.plot(plot_style="hillshade", variable_name="regolith_thickness", show=False, save=True)
    shutil.move(str(sim.surface.plot_dir / "local_surface_hillshade_regolith_thickness000000.png"), DOCS_DIR / "_images" / "local_surface_hillshade_regolith_thickness000000.png")




.. code-block:: python

   from cratermaker import Simulation
   sim = Simulation(
       surface="hireslocal",
       local_location=(0, 0),
       resolution=50.0,
       local_radius=20.0e3,
   )
   sim.emplace(diameter=10e3, location=(0, 0))
   sim.plot(plot_style="hillshade", variable_name="regolith_thickness", show=True, save=False)


.. image:: ../_images/local_surface_hillshade_regolith_thickness000000.png
    :alt: Simulation
    :align: center
    :width: 800px
    :class: dark-light


Exporting data
--------------

If you have old simulation data that you want to visualize, you can make use of the |sim.export| method. This method allows for exporting component data into multiple different formats, including "VTK", "GeoTIFF", "GPKG", "Esri Shapefile", and more, depending on the component. 

For instance, to export the surface mesh to a VTK file that can be opened up with other visualization tools, like `ParaView <https://www.paraview.org/>`__.

.. code-block:: python

    sim.export(driver="VTK")

For a more sophisticated set of post-processing analysis tools, you can also export the surface mesh and data in other formats using |sim.export| using the "driver" option to control how to export the data. For instance, with the "vtk" driver, you can visualize Cratermaker data using `ParaView <https://www.paraview.org/>`__.

The simulation stores its mesh and time-varying surface fields in the ``data`` folder (``data/grid.zarr`` and ``data/surface.zarr``). When exported to VTK format, a file called ``surface000000.vtp`` is written to the ``exports`` folder. In this example, the simulation only contains one interval, so only one file is created (see :ref:`ug-simulation` for how to run multi-interval simulations).



ParaView can be used to visualize the surface mesh, and also to create animations of the surface evolution. For more information on how to use ParaView, see the `ParaView documentation <https://www.paraview.org/documentation/>`__.


.. image:: ../_images/paraview_500km_crater_moon.png
    :alt: Simulation
    :align: center
    :width: 800px
    :class: dark-light


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

Exporting multi-interval data
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

By default, |sim.export| will only export the most recent interval in a multi-interval run. However, you can specify which intervals to export using the ``interval`` parameter. The default is ``interval=-1`` (the most recent interval), and passing ``None`` will export all previously saved intervals. This is useful for re-processing long-running simulations without having to re-run them.


More Examples
-------------

More detailed examples of visualization are provided in the :ref:`Simulation gallery <gal-simulation>`.

.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()
