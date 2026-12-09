.. py:currentmodule:: cratermaker

.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()

.. image:: ../_images/full_simulation.png
    :alt: Simulation
    :align: center
    :width: 300px
    :class: dark-light

.. _ug-simulation:

Simulation
==========

The |Simulation| class manages the evolution of cratered planetary surfaces. It contains components such as target bodies, impactor distributions, and emplacement to simulate crater formation over time.

A `Simulation` instance can be initiated with keyword arguments specifying the various component models to be used in the simulation. These components include:

- :ref:`Target <ug-target>`
- :ref:`Scaling <ug-scaling>`
- :ref:`Production <ug-production>`
- :ref:`Morphology <ug-morphology>`
- :ref:`Surface <ug-surface>`
- :ref:`Projectile <ug-projectile>`
- :ref:`Counting <ug-counting>`
- :ref:`Subsurface <ug-subsurface>` (opt-in)

Any valid arguments for these components can be passed directly to the |Simulation| constructor, otherwise default values will be used (see the guide for :ref:`Default Behavior <ug-defaults>`).


Creating craters and populations of craters
-------------------------------------------

The |Simulation| class has a set of core methods that can be used to generate craters, using the requested (or default) Production and Morphology components onto the requested Surface component. These are |sim.emplace|, |sim.populate|, and |sim.run|. Each successive method makes use of the others (that is, |sim.populate| calls |sim.emplace| on the craters it generates, and |sim.run| calls |sim.populate| for each interval of time in the simulation). We will discuss each of these in turn:



Running a Simulation
--------------------

Once a |Simulation| instance has been created, the simulation can be run using the |sim.run| method. This method requires a ``time_start`` (or, alternatively ``age``) argument specifying the starting time of the simulation in million years before present (My bp). By default, the ``time_end`` will be 0, which indicates that the simulation runs up until the present day. 

The following example configures a simulation targeting the Moon and runs it for 4 Gy, then we plot the number of true emplaced (countable) craters as well as the number of observed craters that the crater counting algorithm has determined are observable. To speed up the example, we have reduced the resolution of the surface grid from the default value of 8 to 6 using the ``grid_level`` argument.


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

.. ipython:: python
    :okwarning:

    from cratermaker import Simulation
    sim = Simulation(target="Moon", grid_level=6, seed=7636830)
    sim.run(age=4000)
    print(f"Number of true emplaced craters: {sim.n_emplaced}")
    print(f"Number of observed craters: {sim.n_observed}")

.. note::

    You may notice that the number of craters emplaced during the Simulation is much larger than the value of true emplaced craters given by ``sim.n_emplaced``. This is because the :ref:`Counting <ug-counting>` object only tracks craters that are potentially countable. Most of the craters that are emplaced during a simulation are too small to be reliably counted, so while they still modify the surface, they are not tracked by the counting system.

Multi-interval Simulations
^^^^^^^^^^^^^^^^^^^^^^^^^^

The |sim.run| method can also be used to run a simulation in multiple intervals, which is useful for tracking the evolution of the cratered surface over time. To do this, you can pass either the ``time_interval`` or ``n_intervals`` arguments. These two arguments are mutually exclusive, as they divide up the simulation in different ways.

Equal time intervals
""""""""""""""""""""

When passing the `time_interval` argument, the simulation is divided up into equal intervals of time. Depending on which production function is enabled (see :ref:`Production <ug-production>`) the rate of cratering may be different at different points in time. For instance, in the default Neukum production function for the Moon, the cratering rate is significantly higher prior to about 3 Ga before present, so a simulation that spans these early times will produce more craters in the early time intervals than in the later ones. 

In the example below, we demonstrate how a simulation with `time_interval=1000` would behave by drawing the numbers of craters larger than 10 km between equal time intervals on the surface of the Moon.

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

.. ipython:: python
    :okwarning:

    from cratermaker import Simulation

    # We'll pass a seed value so that the example always gives the same answer, and we'll make a low resolution grid because we're just going to be sampling from the production function.
    sim = Simulation(seed=2029821, grid_level=5)

    production = sim.production
    target = sim.target
    diameters1, _ = production.sample(time_start=4000, time_end=3000, diameter_range=(10e3, 10000e3), area=target.surface_area, compute_time=False)
    print(f"Number of craters emplaced between 4000 Ma and 3000 Ma: {len(diameters1)}")
    diameters2, _ = production.sample(time_start=3000, time_end=2000, diameter_range=(10e3, 10000e3), area=target.surface_area, compute_time=False)
    print(f"Number of craters emplaced between 3000 Ma and 2000 Ma: {len(diameters2)}")
    print(f"Ratio of craters emplaced between 4000-3000 Ma to 3000-2000 Ma: {len(diameters1) / len(diameters2)}")


In this example the first billion years (from 4000 Ma to 3000 Ma before present) of a simulation using this production function would produce almost 70 times more craters than the second billion years (from 3000 Ma to 2000 Ma before present).

Equal number of craters per interval
""""""""""""""""""""""""""""""""""""

When passing the ``n_intervals`` argument, the simulation is divided up into intervals that each contain approximately the same number of emplaced craters. The true number of craters produced in each interval won't be exactly the same because the number of craters is governed by the Poisson distribution.

In the example below, we will demonstrate how a simulation with equal number intervals would behave by sampling an expected number of 100 craters larger than 10 km: 

.. ipython:: python
    :okwarning:

    diameters1, _ = production.sample(diameter_number=(10e3, 100), diameter_range=(10e3, 10000e3), area=target.surface_area, compute_time=False)
    print(f"Number of craters in sample 1: {len(diameters1)}")
    diameters2, _ = production.sample(diameter_number=(10e3, 100), diameter_range=(10e3, 10000e3), area=target.surface_area, compute_time=False)
    print(f"Number of craters in sample 2: {len(diameters2)}")

As can be seen, the total numbers of craters is somewhat different in each sample, but they are both within the expected variability of the Poisson distribution for a mean of 100 craters in the sample.


Emplace one or more specific craters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The |sim.emplace| method is used to emplace one or more craters onto a surface. The arguments are either the parameters that you would pass to |Crater| (or :py:meth:`Simulation.crater() <cratermaker.core.simulation.Simulation.crater>`) to generate a single crater, a single |Crater| object, or a list of |Crater| objects. So for instance, to emplace a single 300 km crater onto a random location on a surface, you would do:

.. code-block:: python

    from cratermaker import Simulation

    sim = Simulation()
    sim.emplace(diameter=300e3)

To place 3 craters onto the surface, you could do the following:

.. code-block:: python

    craters = [sim.crater(diameter=d) for d in [100e3, 200e3, 300e3]]
    sim.emplace(craters)

After emplacing craters (or running a simulation), you can measure the full topographic morphometric profile and 1-sigma uncertainties of all saved craters—or of a specific |Crater|—in Rust via |sim.measure_morphometry| (see :ref:`ug-counting` for details).


Using the Production component in a Simulation
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When calling |sim.run|, a simulation internally calls a helper method called |sim.populate|, which draws craters from its internal |Production| component. For more detail on how to use this component to draw crater populations see :ref:`ug-production-simulation`.


Quasi-Monte Carlo
-----------------

Mix pre-determined impacts with random ones using :ref:`Quasi Monte-Carlo <ug-production-quasimc>`.


Save Actions
------------

The |Simulation| class has a |save_actions| parameter that can be set on any component class to invoke specific methods when its ``.save()`` method is called. This is useful to trigger postprocessing actions, like plotting or exporting, at the end of each interval of a Simulation run. Each entry in ``save_actions`` is a dictionary whose keys are valid method names on the component (such as ``"plot"``, ``"export"``, ``"show3d"``, etc.) and whose values are dictionaries of keyword arguments passed to that method. By default, ``save_actions`` is empty (``[]``) so headless simulations run without plotting overhead; pass ``save_actions="default"`` to enable automatic surface hillshade plotting at the start of a run and at the end of each interval.

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

.. ipython:: python
    :okwarning:

    sim = Simulation(grid_level=0)
    print(sim.save_actions)

If you wanted to automatically export the crater count data to Spatial Crater Count (SCC) format that can be read in by Craterstats, you can use |add_save_action| to add an export command to the |Counting| component's save actions, like this:

.. code-block:: python

    from cratermaker import Simulation

    sim = Simulation()
    sim.counting.add_save_action({"export": {"driver": "SCC"}})
    sim.run(time_start=3000, time_interval=1000)

You can also have multiple save actions that use the same method, but with different arguments. So for instance, suppose you want to generate a plot with the craters overlaid onto the hillshade of the standard surface plot. You could set up a simulation like this:


.. code-block:: python

    from cratermaker import Simulation
        
    sim = Simulation(
        surface="hireslocal",
        local_location=(0, 0),
        resolution=10.0,
        local_radius=2500.0,
        save_actions="default",
        overwrite=True,
    )
    # Add an extra plot command on top of the default one for Simulation so that we plot both the standard hillshade and one with the craters overlaid.
    sim.add_save_action({"plot": {"include_counting": True, "show": False, "save": True}})
    
    # Also export the craters in SCC format at the end of each interval as part of the Counting object's save_actions.
    sim.counting.add_save_action({"export": {"driver": "SCC"}})
    sim.run(age=3540.0, time_interval=10.0)

Custom callable functions as save actions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^


You can also define custom callable functions to use as a save action. The function call signature must be defined such that it can accept the integer keyword argument "interval", the keyword arguments that are passed to the save method, and any other custom keyword arguments you wish to pass. Adding the custom function as a save action works the same way as with methods, except that you set the key value to be the function itself rather than the name of the method. 

.. code-block:: python

    def func(interval, custom_arg, **kwargs):
        ...

    sim.add_save_action({func:{"custom_arg":"some value"}})


If you don't need to pass additional arguments to your custom function, you still need to define it such that it can receive them and set the arguments in the save action dict to be an empty dict.

.. code-block:: python

    def func_without_args(**kwargs):
        ...

    sim.add_save_action({func_without_args:{}})

Default and explicit save actions
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

By default ``save_actions`` is ``[]`` (no automatic plotting). Pass ``save_actions="default"`` to enable automatic hillshade plotting on every saved interval, or pass ``save_actions=[]`` explicitly to clear any configured actions:

.. code-block:: python

    sim = Simulation(save_actions="default")


.. _ug-simulation-examples: 

More Examples
-------------

More detailed component examples are provided in the Gallery section.

.. seealso::

    - :ref:`api-simulation` for the API reference
    - :ref:`gal-simulation` for example simulations, including visualizations

.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()