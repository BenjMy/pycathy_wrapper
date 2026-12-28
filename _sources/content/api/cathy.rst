.. _api_cathy:

Build and run a model
=====================

The ``CATHY`` object manages one project folder: it writes the input files, compiles and runs
CATHY, and reads the results.

.. code-block:: python

   from pyCATHY import cathy_tools

   # creates my_project/weill, with the default inputs (Weill et al., 2011)
   simu = cathy_tools.CATHY(dirName="my_project", prj_name="weill")
   simu.run_preprocessor()

   # 1 h of rain (m/s), then 1 h of drainage
   simu.update_atmbc(
       HSPATM=1, IETO=1, time=[0, 3600, 7200], netValue=[5.5e-6, 0, 0]
   )
   simu.update_ic(INDP=4, WTPOSITION=1.0)  # water table 1 m below the surface
   simu.update_parm(TIMPRTi=[1800, 7200], VTKF=2)  # output times (s)
   simu.run_processor(IPRT1=2, TRAFLAG=0)

   simu.show(prop="hgraph")  # discharge at the outlet
   # saturation: one row per time, one column per node
   df_sw, sw_times = simu.read_outputs("sw")

Create a project
----------------

.. automodule:: pyCATHY.cathy_tools

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.clean_project
   CATHY.save_console_log

Update the terrain and the mesh
-------------------------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.update_prepo_inputs
   CATHY.update_dem
   CATHY.update_dem_parameters
   CATHY.update_lakes_map
   CATHY.create_mesh_vtk

Update the soil and the vegetation
----------------------------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.update_soil
   CATHY.update_zone
   CATHY.update_veg_map
   CATHY.set_SOIL_defaults
   CATHY.init_soil_SPP_map_df
   CATHY.init_soil_FP_map_df

Update the forcing and the initial conditions
---------------------------------------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.update_atmbc
   CATHY.set_atmbc_components
   CATHY.update_ic

Update the boundary conditions
------------------------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.update_nansfdirbc
   CATHY.update_nansfneubc
   CATHY.update_sfbc
   CATHY.create_mesh_bounds_df
   CATHY.get_outlet_side
   CATHY.get_outlet_node
   CATHY.check_neumann_flux_vs_ks

Run the model
-------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.update_parm
   CATHY.update_cathyH
   CATHY.run_preprocessor
   CATHY.run_processor
   CATHY.recompileSrc

Read and show the results
-------------------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.read_inputs
   CATHY.read_outputs
   CATHY.show
   CATHY.show_input
   CATHY.show_bc
   CATHY.find_nearest_node

Write properties on the mesh
----------------------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.map_soil_root_to_mesh
   CATHY.map_prop2mesh
   CATHY.map_prop_2mesh_markers
   CATHY.update_mesh_vtk
   CATHY.mesh_as_xarray

Save and reload
---------------

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   CATHY.backup_simu
   CATHY.backup_results_DA
   CATHY.load_backup
