.. _api_files:

Read input and output files
===========================

``CATHY.read_inputs`` and ``CATHY.read_outputs`` find the files of a project for you. Use the
functions below to read a file from any folder.

.. code-block:: python

   import os
   from pyCATHY.importers import cathy_inputs, cathy_outputs

   prj = os.path.join(simu.workdir, simu.project_name)  # simu: a CATHY object

   parm = cathy_inputs.read_parm(os.path.join(prj, "input", "parm"))
   dem, dem_header = cathy_inputs.read_dem(
       os.path.join(prj, "prepro", "dem"),
       os.path.join(prj, "prepro", "dtm_13.val"),
   )
   df_psi = cathy_outputs.read_psi(os.path.join(prj, "output", "psi"))

CATHY input files
-----------------

.. automodule:: pyCATHY.importers.cathy_inputs

.. currentmodule:: pyCATHY.importers.cathy_inputs

.. autosummary::
   :toctree: generated/
   :nosignatures:

   read_atmbc
   read_dem
   read_dem_parameters
   read_parm
   read_raster
   read_root_map
   read_soil
   read_zone

CATHY output files
------------------

.. automodule:: pyCATHY.importers.cathy_outputs

.. currentmodule:: pyCATHY.importers.cathy_outputs

.. autosummary::
   :toctree: generated/
   :nosignatures:

   read_grid3d
   read_xyz
   read_psi
   read_sw
   read_vp
   read_wtdepth
   read_recharge
   read_fort777
   read_hgraph
   read_hgsfdet
   read_hgatmsf
   read_cumflowvol
   read_cq
   read_netris
   read_dtcoupling
   read_mbeconv
   create_ensemble_ET_xr
   print_stats_ensemble_ET

Sensor data
-----------

.. automodule:: pyCATHY.importers.sensors_measures

.. currentmodule:: pyCATHY.importers.sensors_measures

.. autosummary::
   :toctree: generated/
   :nosignatures:

   read_EM
   read_ERT
   read_discharge
   read_tensiometers
   read_TDR_prob
