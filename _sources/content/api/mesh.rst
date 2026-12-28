.. _api_mesh:

Mesh, layers and maps
=====================

.. code-block:: python

   from pyCATHY.soil3d import SoilModel

   # simu: a CATHY object
   simu.create_mesh_vtk()

   # sand, with a clay layer between 0.5 and 1 m
   soil = SoilModel(simu, background="sand")
   soil.add_layer("clay", top=0.5, bottom=1.0)
   other = dict(ELSTOR=1e-5, POROS=0.41, VGNCELL=1.9, VGRMCCELL=0.065, VGPSATCELL=0.133)
   soil.set_properties({"sand": dict(Ks=2e-5, **other), "clay": dict(Ks=2e-9, **other)})
   soil.plot()
   simu.update_soil(soil=soil)

Soil in layers or in 3D
-----------------------

.. automodule:: pyCATHY.soil3d

.. currentmodule:: pyCATHY.soil3d

.. autosummary::
   :toctree: generated/
   :nosignatures:

   SoilModel
   layer_thickness

Soil from geophysical and geological data
-----------------------------------------

.. automodule:: pyCATHY.soil_sources

.. currentmodule:: pyCATHY.soil_sources

.. autosummary::
   :toctree: generated/
   :nosignatures:

   section_to_points
   pygimli_to_points
   profiles_to_points
   emagpy_to_points
   mesh_to_points
   boreholes_to_points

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
   map_param_to_layers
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
