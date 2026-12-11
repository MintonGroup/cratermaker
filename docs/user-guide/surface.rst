.. currentmodule:: cratermaker


.. ipython:: python
    :okwarning:
    :suppress:

    from cratermaker import cleanup
    cleanup()

.. image:: ../_images/surface_icon_light.svg
    :alt: Surface
    :align: center
    :width: 300px
    :class: only-light

.. image:: ../_images/surface_icon_dark.svg
    :alt: Surface
    :align: center
    :width: 300px
    :class: only-dark


.. _ug-surface:


Surface
=======

Cratermaker's :ref:`Surface <api-surface>` component is used to represent the target body's topography and other properties of its surface. Its purpose is to handle surface-related data by providing methods for setting elevation data, and calculating surface-related questions. The Surface class has a number of attributes and methods that allow the user to perform various operations on the surface. Every Surface object contains the following basic attributes:

- :py:attr:`~cratermaker.components.surface.Surface.target`: The :ref:`Target <ug-target>` that the surface is associated with. The default target is "Moon."
- :py:attr:`~cratermaker.components.surface.Surface.radius`: The radius of the target body in meters. This is a convenience attribute that retrieves the radius from the :ref:`Target <ug-target>` object.
- :py:attr:`~cratermaker.components.surface.Surface.smallest_length`: The smallest length scale that the surface can resolve. This is used for determining minimum elevation changes, such as when ejecta deposits are added to the surface. It is set when the surface is created.
- :py:attr:`~cratermaker.components.surface.Surface.gridtype`: The type of surface grid that is being used. This will be one of "icosphere," "arbitrary_resolution," "hireslocal," or "datasurface," depending on how it was created.
- :py:attr:`~cratermaker.core.base.CratermakerBase.output_dir`: The directory where the surface data files are stored. 
- :py:attr:`~cratermaker.components.surface.Surface.uxds`, :py:attr:`~cratermaker.components.surface.Surface.uxgrid`: The UxArray dataset and grid object used to represent the surface mesh (see the next section for more details).

.. _ug-surface-uxarray-mesh:

The UxArray-based surface mesh
------------------------------

The surface of a celestial body in Cratermaker is represented as a sphere that has been discretized as an unstructured polygonal mesh using the `UxArray <https://uxarray.readthedocs.io/en/latest/index.html>`_ package. UxArray provides a rich set of tools for representing unstructured mesh geometry and data associated with the mesh, through their `UxDataset <https://uxarray.readthedocs.io/en/latest/user-guide/data-structures.html#uxdataset>`_ and associated `Grid <https://uxarray.readthedocs.io/en/latest/user-guide/data-structures.html#grid>`_.  The surface mesh is composed of faces, nodes, and edges, where each face is a polygonal shape defined by its nodes. The faces are connected to each other through edges, and the nodes are the points in space that define the corners of the faces. A simple diagram showing the relationship between faces, nodes, and edges is shown below:

.. image:: ../_images/mesh_diagram.svg
    :alt: Surface faces, nodes, and edges
    :align: center
    :width: 300px
    :class: dark-light

The above image shows a single face with 6 nodes and 6 edges, surrounded by 6 neighboring faces. Each face, node, and edge is identified with an integer index. A Surface object contains a number of attributes that represent the mesh geometry and connectivity, such as:

- :py:attr:`~cratermaker.components.surface.Surface.n_face`: The number of faces in the surface mesh.
- :py:attr:`~cratermaker.components.surface.Surface.n_node`: The number of nodes in the surface mesh.
- :py:attr:`~cratermaker.components.surface.Surface.n_edge`: The number of edges in the surface mesh.
- :py:attr:`~cratermaker.components.surface.Surface.face_area` : An array that contains the area of each face in m\ :sup:`2`
- :py:attr:`~cratermaker.components.surface.Surface.face_size` : The "effective" size of each face, which is defined as the square root of the area of each face in meters.
- :py:attr:`~cratermaker.components.surface.Surface.pix` : The estimated effective size of the faces in meters.  
- :py:attr:`~cratermaker.components.surface.Surface.pix_mean` : The mean effective size of the faces in meters. This is the average of the `face_size` array.
- :py:attr:`~cratermaker.components.surface.Surface.pix_std` : The standard deviation of the effective size of the faces in meters. This is the standard deviation of the `face_size` array.
- :py:attr:`~cratermaker.components.surface.Surface.pix_max` : The maximum effective size of the faces in meters. This is the maximum value of the `face_size` array.
- :py:attr:`~cratermaker.components.surface.Surface.pix_min` : The minimum effective size of the faces in meters. This is the minimum value of the `face_size` array.
- :py:attr:`~cratermaker.components.surface.Surface.face_x`, :py:attr:`~cratermaker.components.surface.Surface.face_y`, :py:attr:`~cratermaker.components.surface.Surface.face_z`: Arrays that contain the x, y, and z coordinates of the center of each face in Cartesian coordinates.
- :py:attr:`~cratermaker.components.surface.Surface.node_x`, :py:attr:`~cratermaker.components.surface.Surface.node_y`, :py:attr:`~cratermaker.components.surface.Surface.node_z`: Arrays that contain the x, y, and z coordinates of each node in Cartesian coordinates.
- :py:attr:`~cratermaker.components.surface.Surface.face_lon`, :py:attr:`~cratermaker.components.surface.Surface.face_lat`: Arrays that contain the longitude and latitude of the center of each face in degrees.
- :py:attr:`~cratermaker.components.surface.Surface.node_lon`, :py:attr:`~cratermaker.components.surface.Surface.node_lat`: Arrays that contain the longitude and latitude of each node in degrees.
- Variables of :py:attr:`~cratermaker.components.surface.Surface.uxds`: Any variable that is stored inside the UxDataset associated with the surface can be accessed as an attribute of Surface. For instance, the face and node elevations arrays can be retrieved by calling ``Surface.face_elevation`` and ``Surface.node_elevation``, respectively, where these variables are stored in the UxDataset as "face_elevation" and "node_elevation". This is done through the ``__getattr__`` method of Surface, which checks if the requested attribute is a variable in the UxDataset and returns its data if it is. 

.. note::
    The mesh itself remains static inside Cratermaker, and so the elevations are only applied to the mesh when it is visualized.

Many of the above attributes are based on similar ones found in UxArray, though some are modified to be more useful for Cratermaker's purposes. For instance, the :py:attr:`~cratermaker.components.surface.Surface.face_area` attribute is computed using the true dimensions of the surface, rather than assuming a unit sphere, which is how UxArray computes it by default. You can access the underlying UxArray structures through the :py:attr:`~cratermaker.components.surface.Surface.uxds` and :py:attr:`~cratermaker.components.surface.Surface.uxgrid` properties.

.. _ug-surface-mesh-connectivity:

Mesh connectivity
^^^^^^^^^^^^^^^^^

Many of the functions within Cratermaker require knowledge of the connectivity between faces, nodes, and edges. The Surface object contains several attributes that represent this connectivity:

- :py:attr:`~cratermaker.components.surface.Surface.face_face_connectivity`: An array that contains the faces that surround each face.
- :py:attr:`~cratermaker.components.surface.Surface.face_node_connectivity`: An array that contains the nodes that are associated with each face.  
- :py:attr:`~cratermaker.components.surface.Surface.face_edge_connectivity`: An array that contains the edges that are associated with each face.
- :py:attr:`~cratermaker.components.surface.Surface.node_face_connectivity`: An array that contains the faces that are associated with each node.
- :py:attr:`~cratermaker.components.surface.Surface.edge_node_connectivity`: An array that contains the nodes that are associated with each edge.
- :py:attr:`~cratermaker.components.surface.Surface.edge_length`: An array that contains the length of each edge in meters.
- :py:attr:`~cratermaker.components.surface.Surface.edge_face_distance`: An array that contains the distance between the centers of the two faces that saddle each edge in meters.

As an example of how these are structured, take the diagram shown above of a single face with 6 nodes and 6 edges. The following table shows the connectivity arrays for that face:

.. code-block:: python

    face_face_connectivity[0] = [1, 2, 3, 4, 5, 6]
    face_node_connectivity[0] = [0, 1, 2, 3, 4, 5]
    face_edge_connectivity[0] = [0, 1, 2, 3, 4, 5]
    node_face_connectivity[0:6] = [[1, 0, 2], [0, 3, 2], [0, 4, 3], [5, 4, 0], [6, 5, 0], [6, 0, 1]]
    edge_node_connectivity[0:6] = [[0, 1], [0, 2], [0, 3], [0, 4], [0, 5], [0, 6]]

.. _ug-surface-storage:

Data storage and ragged per-face data
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

On disk, a |Surface| separates static mesh geometry from time-varying data inside its output directory (``data/`` by default). The mesh topology (node coordinates and face-node connectivity) is written once to a Zarr v3 grid store (``grid.zarr``), from which the face centers, areas, and edge, face, and node connectivity are derived in Rust when the surface is loaded, while time-dependent fields saved across simulation intervals are stored in a Rust-backed Zarr v3 store (``surface.zarr``) using keyframe and XOR-delta sharding for compact storage and fast interval lookup via :py:meth:`~cratermaker.components.surface.Surface.read_saved_output`.

In memory, fixed-shape dense arrays (one value per face or node, such as ``face_elevation``, ``node_elevation``, and ``regolith_thickness``) live in :py:attr:`~cratermaker.components.surface.Surface.uxds` and are accessible directly as attributes on the surface. For variable-length per-face data — where each face may hold a different number of entries without a fixed layer cap (such as overlapping ``crater_id`` tags, stratigraphic record stacks, or nested layer populations) — Cratermaker uses Rust-backed ``RaggedFaceData`` containers attached to :py:attr:`~cratermaker.components.surface.Surface.ragged` and persisted inside ``surface.zarr/ragged_shards/``. You can create, inspect, and load ragged datasets with:

- :py:meth:`~cratermaker.components.surface.Surface.add_ragged_data`: Attach a new ragged dataset with ``kind="scalar"`` (1D list per face), ``kind="record"`` (typed record stack per face), or ``kind="nested"`` (two-level nested records per face).
- :py:meth:`~cratermaker.components.surface.Surface.get_ragged`: Retrieve an attached ``RaggedFaceData`` object, which provides ``face_lengths()``, ``total_outer_len()``, ``to_csr()`` (compressed sparse row NumPy arrays), and ``to_awkward()`` (optional ``awkward.Array`` view).
- :py:meth:`~cratermaker.components.surface.LocalSurface.get_ragged_csr` / :py:meth:`~cratermaker.components.surface.LocalSurface.get_ragged_awkward`: Slice a ragged dataset directly to the faces of a :py:class:`~cratermaker.components.surface.LocalSurface` view.
- :py:meth:`~cratermaker.components.surface.Surface.read_saved_ragged`: Reload saved ragged datasets for any interval from ``surface.zarr``.

.. note::
    Simulations created with versions prior to 2026.12.0 stored surface intervals as separate NetCDF files (``surface/surface*.nc``) rather than in ``data/surface.zarr``. Legacy NetCDF runs remain readable automatically when loaded in Python, but migrating them to the unified ``data/`` Zarr v3 and Parquet format is recommended—and required before resuming runs, saving ragged per-face datasets, or opening runs in ``cratermaker-gui``. Convert legacy runs using the CLI (``cratermaker migrate /path/to/simdir``) or Python (:py:func:`~cratermaker.migrate_surface_storage`). See :ref:`ug-migrating-legacy-runs` and :ref:`ug-cli-migrate` for full details and options.

In the next section we will describe the different types of surfaces that can be created in Cratermaker, and how they are used.

.. _ug-surface-types:

Surface Types
-------------

Like all Cratermaker components, a Surface object is instantiated directly via :py:class:`Surface <cratermaker.components.surface.Surface>`, along with arguments that control how the surface is created. There are currently four different surface implementations that can be chosen by the user, which are selected by passing the ``surface`` argument to :py:class:`Surface <cratermaker.components.surface.Surface>` (or to |Simulation|). The available surface types are:

- :py:class:`"icosphere" <cratermaker.components.surface.icosphere.IcosphereSurface>`: This is the default surface type, which generates a uniform grid configuration with polygonal faces that will be subdivided by the input value for the ``grid_level`` argument. The icosphere surface will have the most uniform face sizes, but is limited to a few resolutions. It is best suited for general use and is the default surface type.
- :py:class:`"arbitrary_resolution" <cratermaker.components.surface.arbitrary_resolution.ArbitraryResolutionSurface>`: This surface type allows the user to define the approximate size of the faces of the grid using the ``resolution`` argument. It creates a uniform grid configuration but allows for more control over the sizes of the faces. The faces on this surface will be more irregular in shape, making it less ideal for some applications, but it is useful when specific face sizes are needed.
- :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>`: This surface type is used for modeling a small local region at high resolution. It requires the ``resolution``, ``local_radius``, ``local_location``, and ``superdomain_scale_factor`` arguments. The local region is the "primary" surface being modeled, and the superdomain is simply a source for distal ejecta from large far away craters. This surface type is useful for applications that require high resolution in a small area, but still allows for global processes to affect the small local area.
- :py:class:`"datasurface" <cratermaker.components.surface.datasurface.DataSurface>`: This surface type is based on :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>` but will construct a surface and initialize it based on a digital elevation model (DEM). When using the Moon as a target body, it can fetch DEM data from the NASA PDS automatically, and only requires a minimum of the ``local_location`` and ``local_radius`` arguments. By default, it will find a data file that contains approximately :math:`10^6` faces. Passing an optional argument ``resolution`` will override this default behavior and attempt to find a DEM file that comes closest to matching the requested pixel size. Optionally, the user can also pass in one or more file paths or URLs to DEM files using the ``dem_file_list`` argument. Like ``"hireslocal"``, this surface will contain a local region and a global superdomain. The superdomain will be initialized using a low resolution global DEM, or optionally a file path or URL to a DEM file can be passed in using the ``superdomain_dem_file`` argument.

The following sections will describe each of these surface types in more detail, including how to create them and their specific attributes and methods.

.. _ug-surface-icosphere:

Icosphere
^^^^^^^^^

.. image:: ../_images/icosphere_grid.png
    :alt: Icosphere grid
    :align: center
    :width: 600px
    :class: dark-light

The default Surface is ``"icosphere"``, which consists of a uniform grid configuration with polygonal faces that are subdivided by the input value for the ``grid_level`` argument. The number of faces and nodes of the icosphere is determined by the formulas :math:`N_{\text{face}} = 10\times4^{\text{grid\_level}}+2` and :math:`N_{\text{node}} = 20\times4^{\text{grid\_level}}`. The Surface object contains an attribute called ``pix``, which is the value of the "effective pixel size" in meters, where :math:`\text{resolution}=\sqrt{\left<\text{Area}_{\text{face}}\right>}`. The following table shows the relationship between the grid level, the number of faces and nodes, and the effective pixel size for a default target of the Moon:


.. csv-table::
    :header: "grid_level", "n_face", "n_node", "pix (for Moon target)"
    :widths: 10, 10, 10, 10

    5, 10242, 20480, 60.8 km ± 2.42 km
    6, 40962, 81920, 30.4 km ± 1.25 km
    7, 163842, 327680, 15.2 km ± 634 m
    8, 655362, 1310720, 7.60 km ± 319 m
    9, 2621442, 5242880, 3.80 km ± 160 m


Though it is limited to a few resolutions, the icosphere surface will have the most uniform face sizes. Lower values of ``grid_level`` will result in fewer but larger face sizes, which can be computed quickly but will not resolve detail well. Higher values of ``grid_level`` will result in more faces with smaller areas, which will resolve detail better but will take longer to generate and use, and will consume more memory. The default value is 8, and we recommend keeping ``grid_level`` to between ~7–9. Also, keep in mind that the value of ``pix`` in the table above is computed for the Moon, and will vary for other targets.


.. ipython:: python
    :okwarning:

    from cratermaker import Surface
    surface=Surface()
    print(surface)


This is equivalent to (and reuses the cached grid already on disk):


.. ipython:: python
    :okwarning:

    surface=Surface(surface='icosphere', grid_level=8, target='Moon')
    print(surface)

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

.. _ug-surface-arbitrary-resolution:

Arbitrary Resolution 
^^^^^^^^^^^^^^^^^^^^

.. image:: ../_images/arbitrary_resolution_grid.png
    :alt: Arbitrary resolution grid
    :align: center
    :width: 400px
    :class: dark-light


While the :py:class:`"icosphere" <cratermaker.components.surface.icosphere.IcosphereSurface>` surface generates the most regular grids, it is limited to only a few fixed face sizes. If you wish to have more control over the sizes of your faces, you can use the :py:class:`"arbitrary_resolution" <cratermaker.components.surface.arbitrary_resolution.ArbitraryResolutionSurface>` surface type instead of ``"icosphere"``. The :py:class:`"arbitrary_resolution" <cratermaker.components.surface.arbitrary_resolution.ArbitraryResolutionSurface>` surface takes an argument called ``resolution``, which sets the approximate size of the faces of the grid in meters such that the area of each face will on average be :math:`\text{resolution}^2`. For instance, suppose we want to create a surface representation of planet Mercury with a resolution of 50 km per face:

.. ipython:: python
    :okwarning:

    surface=Surface(surface="arbitrary_resolution", target='Mercury', resolution=50e3)
    print(surface)

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()



The arbitrary resolution grid is similar to the icosphere grid in that the surface will be discretized into approximately equal-sized faces. Unlike the icosphere, the faces on the surface will be more irregular in shape, making it less ideal. 

.. _ug-surface-hireslocal:

High Resolution Local
^^^^^^^^^^^^^^^^^^^^^


.. image:: ../_images/hireslocal_grid_with_inset.png
    :alt: High resolution local grid
    :align: center
    :width: 400px
    :class: dark-light

In many application of Cratermaker, it is useful to model a small local region at high resolution. This can be done with the :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>` Surface type. This Surface requires the following 4 arguments:

- ``resolution``: The pixel size in meters within the high resolution local region.
- `local_radius`: The radius of the local region in meters.
- `local_location`: The center of the local region in degrees, given as a tuple of (longitude, latitude).
- `superdomain_scale_factor`: A scale factor that determines how much larger the faces will be at the antipode of the local region.

.. note::
    When used as part of a :ref:`Simulation <ug-simulation>`, the `superdomain_scale_factor` can be omitted. It is computed using the Simulation's production and morphology models in order to compute the sizes of faces in the superdomain as a function of distance from the local region boundary. 

For instance, suppose we want to generate a high resolution local grid on the Moon with a resolution of 100 m per pixel, with a high resolution region radius of 5 km, centered at the equator and prime meridian (0° longitude, 0° latitude), and a superdomain scale factor of 10,000:

.. ipython:: python
    :okwarning:

    surface=Surface("hireslocal", resolution=100.0, local_radius=5e3, local_location=(0, 0), superdomain_scale_factor=10000)
    print(surface)

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()


The image above shows a rendering of a high resolution local grid, showing a view of the whole local region and an inset showing the high resolution portion inside. The local region will have approximately square and equal-sized faces, but the faces will be more irregular in shape as you move away from the center of the local region. The superdomain will have larger faces that are scaled by the `superdomain_scale_factor`, which allows for distal ejecta to be modeled from large far away craters. The superdomain is not a separate surface, but rather a part of the same surface that is used to model the effects of distant craters on the local region.

The :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>` surface type works somewhat differently than the others. For instance, the diffusive degradation is only applied on the local region. You can think of the local region as the "primary" surface being modeled, and the superdomain as simply a source for distal ejecta from large far away craters. 

.. _ug-surface-datasurface:

DataSurface
^^^^^^^^^^^

.. image:: ../_images/datasurface_copernicus.png
    :alt: A DataSurface created in a region around Copernicus crater.
    :align: center
    :width: 400px
    :class: dark-light

Many applications of Cratermaker could potentially use real digital elevation model (DEM) data as the starting surface topography. The :py:class:`"datasurface" <cratermaker.components.surface.datasurface.DataSurface>` Surface type is designed for this purpose. It is based on the :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>` surface type, but will construct a surface and initialize it based on a DEM. When using the Moon as a target body, Cratermaker can fetch DEM data from the NASA PDS automatically, and only requires a minimum of the ``local_location`` and ``local_radius`` arguments.

By default, it will find a data file that contains approximately :math:`10^6` faces. Passing an optional argument ``resolution`` will override this default behavior and attempt to find a DEM file that comes closest to matching the requested pixel size. Optionally, the user can also pass in one or more file paths or URLs to DEM files using the ``dem_file_list`` argument. Like ``"hireslocal"``, this surface will contain a local region and a global superdomain.

The superdomain will be initialized using a low resolution global DEM, or optionally a file path or URL to a DEM file can be passed in using the `superdomain_dem_file` argument.


How DataSurface chooses lunar DEM files
"""""""""""""""""""""""""""""""""""""""

When the target body is the Moon and you do **not** provide explicit DEM files, ``DataSurface`` will automatically select appropriate LOLA (Smith et al., 2010 [#smith_initial_2010]_) and SLDEM2015 (Barker et al., 2016 [#barker_new_2016]_) products from the NASA PDS based on the requested region and resolution.

Local-region DEM (``dem_file_list``)
""""""""""""""""""""""""""""""""""""

If ``dem_file_list`` is not provided, the class chooses DEM sources as follows:

1. **Pick a target resolution**
   If ``resolution`` is not given, a default pixel size is computed to yield roughly :math:`10^6` faces in the local region.
   If ``resolution`` *is* given, it is treated as the desired meters-per-pixel for the local DEM.

2. **Compute geographic coverage**
   The code computes a lon/lat bounding box for the local circular region (centered at ``local_location`` with radius ``local_radius``).
   If the region reaches a pole, longitudes are treated as global (``-180`` to ``180``).

3. **Choose projection family (polar vs. cylindrical)**
   A target angular resolution (pixels/degree) is estimated from ``resolution`` and the lunar radius.
   If the implied resolution is *high* (greater than ~10 pix/deg) **and** the region extends beyond lat = 60° (North or South), the **polar** LOLA products are used.
   Otherwise, **cylindrical** products are used.

4. **Select the closest available dataset resolution**
   - **Cylindrical:** chooses the nearest available product from ``[4, 16, 64, 128, 256, 512]`` pix/deg.  For low-resolution global products (<256 pix/deg), a single global file covers the domain.  For high-resolution tiled products (≥256 pix/deg), the tile containing the center is selected, and additional neighboring tiles are added as needed to cover the bounding box corners.
   - **Polar:** chooses the closest available meters-per-pixel product that covers the requested latitude range (datasets have minimum-latitude coverage thresholds that depend on the product).

Global superdomain DEM (``superdomain_dem_file``)
"""""""""""""""""""""""""""""""""""""""""""""""""

If ``superdomain_dem_file`` is not provided (and the superdomain has been defined), the class:

1. Computes a **coarser** target pixel size from the local resolution and ``superdomain_scale_factor`` (with a minimum corresponding to ~128 pix/deg globally), then
2. Uses the same selection logic as above (polar vs. cylindrical) to pick a suitable *global* DEM file for initializing elevations outside the local region.

Overriding file selection
"""""""""""""""""""""""""

You can bypass all automatic dataset selection by providing:

- ``dem_file_list``: one or more file paths or URLs for the local region DEM(s)
- ``superdomain_dem_file``: a file path or URL for the global DEM.

Cratermaker uses `rasterio <https://rasterio.readthedocs.io/en/latest/>`_ to read DEM files, and so any format supported by rasterio should work (e.g., GeoTIFF, IMG, etc.).

.. _ug-surface-extract-local:

Extracting a local subsection of the surface
--------------------------------------------


.. image:: ../_images/localsurface_diagram.svg
    :alt: LocalSurface region diagram
    :align: center
    :width: 400px
    :class: dark-light


Many of the operations that Cratermaker does on a surface only affect a small portion of the full grid at a time. The Surface class has a tool that is used to efficiently extract a local subsection of a given surface without making a copy in memory. This is done by creating a :py:class:`~cratermaker.components.surface.LocalSurface` object, which is a view of the original surface that contains the faces, nodes, and edges within a specified radius of a given location. The LocalSurface object can be used to perform operations on this local region rather than on the full set of faces, nodes, and edges. To generate a :py:class:`~cratermaker.components.surface.LocalSurface`, you can use the :py:meth:`~cratermaker.components.surface.Surface.extract_region` method of the Surface class. This method takes two arguments: `location`, which is a tuple of (longitude, latitude) in degrees, and `region_radius`, which is the radius of the region in meters. This will return a LocalSurface object that contains all faces within a specified radius, plus a buffer of surrounding faces. All nodes and edges associated with the faces inside the primary local region are included, but only nodes associated with the buffer faces are included, but not edges (see the diagram above). This is done to prevent array out of bounds issues when performing operations that require neighboring faces across included edges, as is done when computing topographic diffusion calculations.

For instance, suppose we'd like to extract a 16 km radius region at the south pole of the Moon:


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

.. ipython:: python
    :okwarning:

    surface=Surface()
    print(surface)
    region=surface.extract_region(location=(0,-90),region_radius=16e3)
    print(region)


As we can see, this selects only 33 of the full 655362 faces, which is a significant reduction in the number of faces and nodes that need to be processed. All faces with their centers interior to circle defined by location and region_radius are included, as well as their associated edges and nodes (highlighted in the diagram above). In addition, the region will also contain a "buffer" of all faces that surround the outermost border of the local region, such that any operations that require neighboring faces across included edges or nodes can have access to them. 

.. note::
    The :py:class:`"hireslocal" <cratermaker.components.surface.hireslocal.HiResLocalSurface>` Surface type contains a built-in attribute called `local`, which represents the high resolution region of the surface. In addition, when :py:meth:`~cratermaker.components.surface.Surface.extract_region` is called on a "hireslocal" surface, it will return a special :py:class:`~cratermaker.components.surface.hireslocal.LocalHiResLocalSurface` object that contains within it an additional object called `local_overlap`. This is a view of only the portion of the extracted region that overlaps the high resolution region (or None if there is no overlap).

.. _ug-surface-using:

Using a Surface object
----------------------

Once you have either a |Surface| or :py:class:`~cratermaker.components.surface.LocalSurface` object, you are now able to perform numerous surface-related computations. 

- :py:meth:`~cratermaker.components.surface.Surface.extract_region`: Extracts a local region of the surface, which is useful for performing operations on a small portion of the surface without affecting the full surface. This returns a :py:class:`~cratermaker.components.surface.LocalSurface` object.
- :py:meth:`~cratermaker.components.surface.Surface.add_data`: Adds a new data variable that is associated with either faces (default) or nodes of the surface. 
- :py:meth:`~cratermaker.components.surface.Surface.update_elevation`: Updates the elevation data of the surface using the `new_elevation` argument. The data is added to the existing elevation data by default, unless the user specifies `overwrite=True`.
- :py:meth:`~cratermaker.components.surface.Surface.apply_diffusion`: Applies diffusive degradation to the surface, which is a process that smooths out the surface by moving material downslope. This is useful for simulating the effects of erosion over time. The default ``model="transport_length"`` is transport-length hillslope diffusion (Davy and Lague, 2009 [#davy_fluvial_2009]_; Carretier et al., 2016 [#carretier_modelling_2016]_): of the material entering each face, a fraction :math:`(S/S_c)^2` passes through it downslope, where :math:`S` is the slope and :math:`S_c` the critical slope (``critical_slope_angle``, 38.66° by default). On gentle slopes this is linear diffusion, and on steep slopes its flux approaches the nonlinear law of Roering et al. (1999) [#roering_evidence_1999]_, :math:`q = -K\nabla z / (1 - (|\nabla z|/S_c)^2)`. ``model="linear"`` selects linear diffusion.
- :py:meth:`~cratermaker.components.surface.Surface.slope_collapse`: Applies diffusion only to surfaces that are steeper than a given threshold  given by the argument `critical_slope_angle`, which is set to 40 degrees by default (a typical value for the angle of repose). 
- :py:meth:`~cratermaker.components.surface.Surface.apply_noise`: Applies turbulence-style simplex noise to the surface. This can be useful for generating realistic surface features, such as hills and valleys. The noise is applied to the elevation data of the surface.
- :py:meth:`~cratermaker.components.surface.Surface.calculate_face_and_node_distances`: Returns one array for distances between a point and all faces, and another array with distances between that point and all nodes.
- :py:meth:`~cratermaker.components.surface.Surface.calculate_face_and_node_bearings`: Returns two arrays: Bearings (direction in degrees) between a point and all faces, Bearing between a point and all nodes.
- :py:meth:`~cratermaker.components.surface.Surface.find_nearest_face`: Returns the index of the face that is closest to a given point. 
- :py:meth:`~cratermaker.components.surface.Surface.find_nearest_node`: Returns the index of the node that is closest to a given point. 
- :py:meth:`~cratermaker.components.surface.Surface.interpolate_node_elevation_from_faces`: Some operations only affect faces, and so this method can be used to interpolate the elevation of nodes from the face elevations.
- :py:meth:`~cratermaker.components.surface.Surface.elevation_to_cartesian`: Convert elevation values to Cartesian coordinates. This is a basic utility function that takes the cartesian positions of the surface of a sphere and elevation values and returns the Cartesian coordinates of the surface with the elevations applied. This is used because the mesh is never altered in Cratermaker, but rather the elevations are applied to the mesh when it is visualized.
- :py:meth:`~cratermaker.components.surface.Surface.get_random_location_on_face`: Given a face index, this method will return a random location on that face. This is used to generate craters on a surface, as some surfaces have highly variable faces and therefore production functions must be evaluated on a face-by-face basis.

.. note::
    The LocalSurface object comes with distances and bearings from the center of the local region pre-computed (see :ref:`ug-surface-example-distances-bearings` below).

.. _ug-surface-examples:

Examples
--------

.. _ug-surface-example-extract-local:

Extracting a local subset of the grid
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Suppose we wish to extract a 10 km radius local region of the surface of the Moon centered at 45° N latitude, 205° E longitude (reusing the default Moon ``surface`` created above):

.. ipython:: python
    :okwarning:

    region=surface.extract_region(location=(205,45), region_radius=10e3)
    print(f'Local region: {region}')

The ``region`` object now contains a view of all faces (along with their corresponding nodes and edges) of a local subset of the grid. Because it is a view of the surface not a copy, it allows for fast computation on small portions of the full grid.

.. _ug-surface-example-distances-bearings:

Distances and bearings 
^^^^^^^^^^^^^^^^^^^^^^

The :py:class:`~cratermaker.components.surface.LocalSurface` object has two attributes called :py:attr:`~cratermaker.components.surface.LocalSurface.face_distance` and :py:attr:`~cratermaker.components.surface.LocalSurface.face_bearing` (and also :py:attr:`~cratermaker.components.surface.LocalSurface.node_distance` and :py:attr:`~cratermaker.components.surface.LocalSurface.node_bearing`), which are pre-computed distances and bearings from the center of the local region to all faces (nodes). This is useful for quickly accessing these values without having to compute them yourself.

.. ipython:: python
    :okwarning:

    print(f'Face distances from center of local region: {region.face_distance}')
    print(f'Face bearings from center of local region: {region.face_bearing}')

We can see that the local region contains points outside of the 10 km region. This region contains 20 faces and 25 nodes, but only 7 of the faces actually lie within the 10 km local region, while the other 13 are part of the buffer. From here, we can perform many of the calculations as seen in the list above. 

We can also calculate these for any arbitrary point within the local region (or full surface) using the methods :py:meth:`~cratermaker.components.surface.LocalSurface.calculate_face_and_node_distances` and :py:meth:`~cratermaker.components.surface.LocalSurface.calculate_face_and_node_bearings`. For instance, suppose we want to find the distances and bearings between a point at (205,45) and all faces and nodes in the local region:

.. ipython:: python
    :okwarning:

    face_distance, node_distance=region.calculate_face_and_node_distances(location=(205,45))
    print(f'Distances between location (205,45) and faces :{face_distance}')
    print(f'Distances between location (205,45) and nodes :{node_distance}')

With this method, two arrays are returned where the first array gives us an array of distances between the input location and all of the faces, and the second array returns the distances from the input location and all of the nodes. It is best to use this method on smaller regions due to the size of the arrays if used on entire surface. We can do a similar calculation, but rather finding the distances between a location and the faces and nodes, we find the bearings: 

.. ipython:: python
    :okwarning:
    
    face_bearing, node_bearing =region.calculate_face_and_node_bearings(location=(205,45))
    print(f'Bearings between location (205,45) and faces :{face_bearing}')
    print(f'Bearings between location (205,45) and nodes :{node_bearing}')

As you can see from above, we receive two arrays, which are the same sizes as the previous examples. However, they now tell us the "initial bearing" (the direction relative to due North) between a point and all faces and all nodes. 

.. _ug-surface-example-finding-face-index:

Finding a face index
^^^^^^^^^^^^^^^^^^^^

Suppose we would like to find a face corresponding to a particular location. We can do the following:

.. ipython:: python
    :okwarning:

    face_index=surface.find_nearest_face(location=(205,45))
    print(f'Nearest face to (205,45): {face_index}')

As seen above, we receive an integer that gives us the index to the nearest face. One caveat is that this method will return the index of the face in which its center is the closest to the input location. Due to the shapes of the faces, this may or may not correspond to the face that contains the input location. However, it should correspond to at least one of the faces that borders the one containing the input location. A diagram of this is seen below:

.. image:: ../_images/find_neighboring_face.svg
    :alt: Find Neighboring Face
    :align: center
    :width: 300px
    :class: dark-light

In the diagram above, we observe a point located within face :math:`f_0` with a distance :math:`d_0` from the center of the face. A neighboring face, :math:`f_1`, is adjacent to :math:`f_0` and has a corresponding distance, :math:`d_1`, to its center, where :math:`d_0 > d_1`. Hence, the find_nearest_face method will return :math:`f_1` as the closest face due to :math:`d_1` being a shorter distance. You can view which faces these are using one of the built-in connectivity arrays. In this case, :py:attr:`~cratermaker.components.surface.LocalSurface.face_face_connectivity` contains the array of faces that are connected to a particular face:


.. ipython:: python
    :okwarning:

    print(f'Neighboring faces of {face_index} include: {surface.face_face_connectivity[face_index]}')

There are corresponding methods for finding the nearest node, as well as connectivity arrays for nodes, such as :py:attr:`~cratermaker.components.surface.LocalSurface.node_face_connectivity` (faces associated with each node) and :py:attr:`~cratermaker.components.surface.LocalSurface.face_node_connectivity` (nodes associated with each face).

.. note::
    Due to the variable number of nodes and edges associated with each face, there will sometimes be unused elements of the connectivity arrays. These are set to a large negative number, and so filtering out only indices greater than or equal to 0 will give you the valid indices. 

.. _ug-surface-example-converting-elevation:

Converting elevation to Cartesian coordinates
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Cratermaker saves the face and node elevations independently of the mesh geometry. Suppose you want to visualize the surface with the elevations applied. You can use the :py:meth:`~cratermaker.components.surface.Surface.elevation_to_cartesian` method to convert the elevations to Cartesian coordinates. This method takes one argument, `element`, which can either be "face" or "node". The method will return an (n, 3) array of Cartesian coordinates, where n is the number of faces or nodes, depending on the value of `element`.

.. ipython:: python
    :okwarning:
    
    region = surface.extract_region(location=(0,0), region_radius=10e3)
    cartesian = region.elevation_to_cartesian(element='face') 
    print(cartesian)

This could be used to visualize the surface using a 3D plotting library, such as Matplotlib or Plotly. The Cartesian coordinates will have the elevations applied, so you can see the topography of the surface.

.. _ug-surface-example-retrieving-data:

Retrieving data from a Simulation's Surface
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

In practice, you will often inspect a |Surface| that belongs to a :ref:`Simulation <ug-simulation>`. Below we run a small, coarse simulation and retrieve both dense fields and ragged per-face data (such as ``crater_id``) from ``sim.surface``, as well as historical snapshots saved in ``surface.zarr``.

.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()

.. ipython:: python
    :okwarning:

    from cratermaker import Simulation

    sim = Simulation(grid_level=5, seed=64182937, quiet=True)
    sim.run(age=3800, n_intervals=2)

    surf = sim.surface
    print("Dense variables:", list(surf.uxds.data_vars))
    print(f"face_elevation range: {float(surf.face_elevation.min()):.1f} to {float(surf.face_elevation.max()):.1f} m")
    print("Ragged datasets:", list(surf.ragged.keys()))

You can inspect any saved interval from ``surface.zarr`` with :py:meth:`~cratermaker.components.surface.Surface.read_saved_output` (passing ``interval=0`` for the initial state or ``interval=-1`` for the latest saved interval):

.. ipython:: python
    :okwarning:

    ds_init = surf.read_saved_output(interval=0)
    ds_final = surf.read_saved_output(interval=-1)
    print(f"Initial face_elevation std: {float(ds_init['face_elevation'].std()):.1f} m")
    print(f"Final face_elevation std:   {float(ds_final['face_elevation'].std()):.1f} m")

To query variable-length per-face data such as ``crater_id``, retrieve the ``RaggedFaceData`` container with :py:meth:`~cratermaker.components.surface.Surface.get_ragged` and export it to CSR arrays with ``to_csr()`` (or slice it to a local region with :py:meth:`~cratermaker.components.surface.LocalSurface.get_ragged_csr`):

.. ipython:: python
    :okwarning:

    crater_ids = surf.get_ragged("crater_id")
    lengths = crater_ids.face_lengths()
    print(f"Total crater tags: {crater_ids.total_outer_len()}, max per face: {int(lengths.max())}")

    offsets, cols, *_ = crater_ids.to_csr()
    values = cols["values"]
    f = int(lengths.argmax())
    print(f"Crater IDs on face {f}: {values[offsets[f]:offsets[f + 1]]}")

    loc = (float(surf.face_lon[f]), float(surf.face_lat[f]))
    region = surf.extract_region(location=loc, region_radius=200e3)
    reg_offsets, reg_cols, *_ = region.get_ragged_csr("crater_id")
    print(f"Local region has {region.n_face} faces and {reg_cols['values'].size} crater tags")

    saved_ragged = surf.read_saved_ragged(interval=-1)
    print("Saved ragged datasets at latest interval:", list(saved_ragged.keys()))

.. _ug-surface-seealso:

.. seealso::

    - :ref:`api-surface` for the API reference
    - :ref:`gal` for more examples of using the Surface component in the Gallery section.

References
----------

.. [#smith_initial_2010] Smith, D.E., Zuber, M.T., Neumann, G.A., Lemoine, F.G., Mazarico, E., Torrence, M.H., McGarry, J.F., Rowlands, D.D., Head, J.W., Duxbury, T.H., Aharonson, O., Lucey, P.G., Robinson, M.S., Barnouin, O.S., Cavanaugh, J.F., Sun, X., Liiva, P., Mao, D.-d., Smith, J.C., Bartels, A.E., 2010. Initial observations from the Lunar Orbiter Laser Altimeter (LOLA). Geophysical Research Letters 37, L18204. `doi:10.1029/2010GL043751 <https://doi.org/10.1029/2010GL043751>`_
.. [#barker_new_2016] Barker, M.K., Mazarico, E., Neumann, G.A., Zuber, M.T., Haruyama, J., Smith, D.E., 2016. A new lunar digital elevation model from the Lunar Orbiter Laser Altimeter and SELENE Terrain Camera. Icarus 273, 346-355. `doi:10.1016/j.icarus.2015.07.039 <https://doi.org/10.1016/j.icarus.2015.07.039>`_
.. [#davy_fluvial_2009] Davy, P., Lague, D., 2009. Fluvial erosion/transport equation of landscape evolution models revisited. Journal of Geophysical Research: Earth Surface 114. `doi:10.1029/2008JF001146 <https://doi.org/10.1029/2008JF001146>`_
.. [#carretier_modelling_2016] Carretier, S., Martinod, P., Reich, M., Godderis, Y., 2016. Modelling sediment clasts transport during landscape evolution. Earth Surface Dynamics 4, 237-251. `doi:10.5194/esurf-4-237-2016 <https://doi.org/10.5194/esurf-4-237-2016>`_
.. [#roering_evidence_1999] Roering, J.J., Kirchner, J.W., Dietrich, W.E., 1999. Evidence for nonlinear, diffusive sediment transport on hillslopes and implications for landscape morphology. Water Resources Research 35, 853-870. `doi:10.1029/1998WR900090 <https://doi.org/10.1029/1998WR900090>`_


.. ipython:: python
    :okwarning:
    :suppress:

    cleanup()
