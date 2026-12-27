.. _api_mesh:

Mesh, layers and maps
=====================

.. code-block:: python

   import pyCATHY.meshtools as mt

   # simu: a CATHY object
   simu.create_mesh_vtk()
   simu.update_zone()

   # two soil layers: 0 to 0.5 m, and below
   layers = {1: [0, 0.5], 2: [0.5, 100]}
   zone3d = mt.map_layers_2_DEM(layers, simu.DEM, simu.zone, simu.dem_parameters)
   print(zone3d.shape)  # (number of layers, rows, columns)

Layers and zones
----------------

.. automodule:: pyCATHY.meshtools

.. currentmodule:: pyCATHY.meshtools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   map_layers_2_DEM
   get_layer_depth
   get_layer_depths
   get_zone3d_layer_depths
   zone3d
   create_layers_inzones3d
   het_soil_layers_mapping_generic
   map_param_to_layers
   plot_zones3d_layered
   add_markers_zone3d_2_mesh

Maps to mesh nodes
------------------

.. currentmodule:: pyCATHY.meshtools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   build_mesh_dataset
   map_grid_to_mesh
   plot_mapping_quality
   map_cells_to_nodes
   assert_mask_consistency
   xarraytoDEM_pad

Transfer between meshes
-----------------------

.. currentmodule:: pyCATHY.meshtools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   find_nearest_node
   trace_mesh
   trace_mesh_pg
   add_attribute_2mesh
   CATHY_2_pg
   CATHY_2_Resipy
   CATHY_2_Simpeg

Properties on the mesh
----------------------

.. automodule:: pyCATHY.mesh_properties

.. currentmodule:: pyCATHY.mesh_properties

.. autosummary::
   :toctree: generated/
   :nosignatures:

   set_mesh_property
   property_summary
   add_soil_properties
   add_root_properties
   feddes_root_profile
   node_geometry
   surface_to_nodes
   interpolate_to_points
   mesh_to_xarray
   xarray_to_mesh
