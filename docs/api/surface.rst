.. _api-surface:

#######
Surface
#######

The Surface class is used for handling surface-related data and operations in the cratermaker project. It provides methods for setting elevation data, calculating distances and bearings, and other surface-related computations. The Surface class extends UxDataset for the cratermaker project.

*************************
Available Implementations
*************************

+----------------------------------------------------------------------------------------------+------------------------+----------------------------------------------------------------------------------------------------------+
| Class                                                                                        | Argument name          | Example Usage                                                                                            |
+==============================================================================================+========================+==========================================================================================================+
| :py:class:`~cratermaker.components.surface.icosphere.IcosphereSurface`                       | "icosphere"            | surface = Surface("icosphere", grid_level=7)                                                             |
+----------------------------------------------------------------------------------------------+------------------------+----------------------------------------------------------------------------------------------------------+
| :py:class:`~cratermaker.components.surface.arbitrary_resolution.ArbitraryResolutionSurface`  | "arbitrary_resolution" | surface = Surface("arbitrary_resolution", resolution=100)                                                |
+----------------------------------------------------------------------------------------------+------------------------+----------------------------------------------------------------------------------------------------------+
| :py:class:`~cratermaker.components.surface.hireslocal.HiResLocalSurface`                     | "hireslocal"           | surface = Surface("hireslocal", resolution=50, local_radius=1e3, local_location=(0, 9))                  |
+----------------------------------------------------------------------------------------------+------------------------+----------------------------------------------------------------------------------------------------------+
| :py:class:`~cratermaker.components.surface.datasurface.DataSurface`                          | "datasurface"          | surface = Surface("datasurface", local_location=(321.9913, 8.121), local_radius=50.0e3, resolution=200)  |
+----------------------------------------------------------------------------------------------+------------------------+----------------------------------------------------------------------------------------------------------+

.. autoclass:: cratermaker.components.surface.Surface
   :members:
   :undoc-members:
   :no-index-entry:


.. autoclass:: cratermaker.components.surface.LocalSurface
   :members:
   :inherited-members: CratermakerBase, ComponentBase, ABC, object
   :undoc-members:
   :no-index-entry:


.. autoclass:: cratermaker.components.surface.DataComposer
   :members:
   :undoc-members:
   :no-index-entry:

.. _api-IcosphereSurface:

.. currentmodule:: cratermaker.components.surface.icosphere

****************
IcosphereSurface
****************

See `Surface`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.surface.icosphere.IcosphereSurface
   :members:
   :undoc-members:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(surface="icosphere",grid_level=7)
    print(sim.surface)

.. _api-ArbitraryResolutionSurface:

.. currentmodule:: cratermaker.components.surface.arbitrary_resolution

**************************
ArbitraryResolutionSurface
**************************


See `Surface`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.surface.arbitrary_resolution.ArbitraryResolutionSurface
   :members:
   :undoc-members:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim= Simulation(surface="arbitrary_resolution",resolution=100)
    print(sim.surface)

.. _api-HiResLocalSurface:

.. currentmodule:: cratermaker.components.surface.hireslocal

*****************
HiResLocalSurface
*****************

See `Surface`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.surface.hireslocal.HiResLocalSurface
   :members:
   :undoc-members:

.. autoclass:: cratermaker.components.surface.hireslocal.LocalHiResLocalSurface
   :members:
   :undoc-members:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(surface="hireslocal", resolution=50, local_radius=1e3, local_location=(0,9))
    print(sim.surface)

.. _api-DataSurface:

.. currentmodule:: cratermaker.components.surface.datasurface

***********
DataSurface
***********

See :ref:`HiResLocalSurface <api-HiResLocalSurface>` for inherited methods and attributes.

.. autoclass:: cratermaker.components.surface.datasurface.DataSurface
   :members:
   :undoc-members:


Usage example
=============

This creates a DataSurface with a local region containing Kepler crater. The resolution of the local surface will be approximately half of what it would be if ``resolution`` was not set.

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(surface="datasurface", resolution=200.0, local_location=(321.9913, 8.121), local_radius=50.0e3)
    print(sim.surface)
