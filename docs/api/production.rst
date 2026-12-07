.. _api-production:

##########
Production
##########

*************************
Available Implementations
*************************

+------------------------+-------------------+-----------------------------------------------------------------+
| Class                  | Argument name     | Example Usage                                                   |
+========================+===================+=================================================================+
| |NPF|                  | "neukum"          | production = Production("neukum", version="projectile")         |
+------------------------+-------------------+-----------------------------------------------------------------+
| |RobbinsProduction|    | "robbins"         | production = Production("robbins")                              |
+------------------------+-------------------+-----------------------------------------------------------------+
| |ZahnleProduction|     | "zahnle"          | production = Production("zahnle", target="Europa", case="A")    |
+------------------------+-------------------+-----------------------------------------------------------------+
| |KuiperBeltProduction| | "kuiperbelt"      | production = Production("kuiperbelt", target="Pluto")           |
+------------------------+-------------------+-----------------------------------------------------------------+
| |PowerLawProduction|   | "powerlaw"        | production = Production("powerlaw", slope=-4.0, N1_coef=1.0e-6) |
+------------------------+-------------------+-----------------------------------------------------------------+

.. autoclass:: cratermaker.components.production.Production
   :members:
   :inherited-members: CratermakerBase, ComponentBase, ABC, object
   :undoc-members:
   :no-index-entry:

.. autoclass:: cratermaker.components.production.ModelProduction
   :members:
   :undoc-members:
   :no-index-entry:


.. _api-NeukumProduction:

.. currentmodule:: cratermaker.components.production.neukum

****************
NeukumProduction
****************

See `Production`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.production.neukum.NeukumProduction
   :members:
   :undoc-members:
   :no-index-entry:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(production="neukum", version="projectile")
    print(sim.production)


.. _api-RobbinsProduction:

.. currentmodule:: cratermaker.components.production.robbins

*****************
RobbinsProduction
*****************

See `Production`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.production.robbins.RobbinsProduction
   :members:
   :undoc-members:
   :no-index-entry:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(production="robbins")
    print(sim.production)


.. _api-ZahnleProduction:

.. currentmodule:: cratermaker.components.production.zahnle

****************
ZahnleProduction
****************

See `Production`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.production.zahnle.ZahnleProduction
   :members:
   :undoc-members:
   :no-index-entry:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(target="Europa", production="zahnle", case="A")
    print(sim.production)


.. _api-KuiperBeltProduction:

.. currentmodule:: cratermaker.components.production.kuiperbelt

********************
KuiperBeltProduction
********************

See `Production`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.production.kuiperbelt.KuiperBeltProduction
   :members:
   :undoc-members:
   :no-index-entry:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(target="Pluto", production="kuiperbelt")
    print(sim.production)


.. _api-PowerLawProduction:

.. currentmodule:: cratermaker.components.production.powerlaw

******************
PowerLawProduction
******************

See `Production`_ for inherited methods and attributes.

.. autoclass:: cratermaker.components.production.powerlaw.PowerLawProduction
   :members:
   :undoc-members:
   :no-index-entry:

Usage example
=============

.. code-block:: python

    from cratermaker import Simulation
    sim = Simulation(production="powerlaw", slope=-4.0, N1_coef=1.0e-6)
    print(sim.production)
