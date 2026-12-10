"""
Paint a surface mesh with data from the PDS
===========================================

.. rubric:: By David Minton

Cratermaker is not only able to initialize topography data using real-world data, it can also associate the faces of a mesh with other raster data. Cratermaker uses the powerful rasterio Python package to load raster files with georeference metadata attached and associate them with a Surface object. In this example, we will make a Surface centered on the fresh crater Bandfield. Then we will "paint" the local surface with nighttime bolometric temperature anomaly data from the LRO Diviner instrument (Powell et al., 2023 [#powell_highresolution_2023]_), which will reveal that Bandfield is a spectacular "cold spot" crater (Bandfield et al., 2014 [#bandfield_lunar_2014]_).

References
----------

.. [#powell_highresolution_2023] Powell, T.M., Horvath, T., Robles, V.L., Williams, J.-P., Hayne, P.O., Gallinger, C.L., Greenhagen, B.T., McDougall, D.S., Paige, D.A., 2023. High-Resolution Nighttime Temperature and Rock Abundance Mapping of the Moon Using the Diviner Lunar Radiometer Experiment With a Model for Topographic Removal. Journal of Geophysical Research: Planets 128, e2022JE007532. `doi:10.1029/2022JE007532 <https://doi.org/10.1029/2022JE007532>`_
.. [#bandfield_lunar_2014] Bandfield, J.L., Song, E., Hayne, P.O., Brand, B.D., Ghent, R.R., Vasavada, A.R., Paige, D.A., 2014. Lunar cold spots: Granular flow features and extensive insulating materials surrounding young craters. Icarus 231, 221-231. `doi:10.1016/j.icarus.2013.12.017 <https://doi.org/10.1016/j.icarus.2013.12.017>`_
"""

import numpy as np
import xarray as xr

from cratermaker import Simulation

simdir = "simdata-1_9"


location = (90.7652, -5.3949)
diameter = 1000.0

sim = Simulation(
    sim_dir=simdir, surface="datasurface", local_location=location, local_radius=20 * diameter, overwrite=True
)

# Add data only to the local surface to avoid downloading data to the low resolution superdomain.
sim.surface.local.add_data(
    data="https://pds-geosciences.wustl.edu/lro/urn-nasa-pds-lro_diviner_derived1/data_derived_ghrm/geotiff/dghrm_tbol_anom_70s70n_tif.xml",
    name="tbol_anom",
    long_name="Diviner Negative Bolometric Temperature Anomaly",
    units="K",
    resampling_order=3,  # By default, data will be applied without resampling (resampling_order=0, aka Nearest Neighbor). This will use cubic interpolation to smooth out the data
)

# If you alter data in-place, you do it on the global surface. Otherwise, you can just call add_data again
tbol_anom = sim.surface.uxds["tbol_anom"]

# Mask out the positive values. NaN values will show the shaded surface with no color
sim.surface.uxds["tbol_anom"] = xr.where(tbol_anom < -2.0, tbol_anom, np.nan)

sim.show3d(variable_name="tbol_anom", cmap="winter")
