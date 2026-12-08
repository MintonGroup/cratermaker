.. _api-counting:

########
Counting
########

The ``Counting`` class contains methods for counting craters and tracking size-frequency distributions.


*************************
Available Implementations
*************************

+----------------------------------------------------------------------+---------------+------------------------------------+
| Class                                                                | Argument name | Example Usage                      |
+======================================================================+===============+====================================+
| :py:class:`~cratermaker.components.counting.depthcount.DepthCount`   | "depthcount"  | counting = Counting("depthcount")  |
+----------------------------------------------------------------------+---------------+------------------------------------+


.. autoclass:: cratermaker.components.counting.Counting
    :members:
    :inherited-members: CratermakerBase, ComponentBase, ABC, object
    :undoc-members:
    :no-index-entry:

.. currentmodule:: cratermaker.components.counting

Size-frequency distribution functions
=====================================

.. autosummary::
   :toctree: generated/

    csfd_geometric_saturation
    csfd_equilibrium
    R_to_CSFD


Morphometry measurement containers
==================================

.. autoclass:: cratermaker.components.counting.MeasuredMorphometry
    :members:
    :undoc-members:
    :no-index-entry:

.. autoclass:: cratermaker.components.counting.MeasuredMorphometryBatch
    :members:
    :undoc-members:
    :no-index-entry:


.. currentmodule:: cratermaker.components.counting.depthcount

**********
DepthCount
**********

See `Counting`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.counting.depthcount.DepthCount
   :members:
   :undoc-members:
   :no-index-entry:


Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(counting="depthcount")
    print(sim.counting)

