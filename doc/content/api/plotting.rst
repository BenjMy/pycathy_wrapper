.. _api_plotting:

Plotting
========

``CATHY.show`` and ``CATHY.show_input`` draw the most common figures. The functions below give
more control.

.. code-block:: python

   import os
   import pyvista as pv
   from pyCATHY.plotters import cathy_plots as cplt

   # simu: a CATHY object, after a run with VTKF=2
   pl = pv.Plotter()
   cplt.show_vtk(
       unit="pressure",
       timeStep=1,
       path=os.path.join(simu.workdir, simu.project_name, "vtk"),
       ax=pl,
   )
   pl.show()

Outputs
-------

.. automodule:: pyCATHY.plotters.cathy_plots

.. currentmodule:: pyCATHY.plotters.cathy_plots

.. autosummary::
   :toctree: generated/
   :nosignatures:

   show_vtk
   show_vtk_TL
   show_hgraph
   show_hgsfdet
   show_COCumflowvol
   show_dtcoupling
   show_wtdepth
   plot_WTD
   show_spatialET

Inputs
------

.. currentmodule:: pyCATHY.plotters.cathy_plots

.. autosummary::
   :toctree: generated/
   :nosignatures:

   show_atmbc
   show_atmbc_3d
   show_soil
   show_zone
   show_indice_veg
   show_raster
   show_dem
   dem_plot_2d_top
   get_dem_coords
   plot_mesh_bounds
   plot_VGP

Data assimilation
-----------------

.. automodule:: pyCATHY.plotters.cathyDA_plots

.. currentmodule:: pyCATHY.plotters.cathyDA_plots

.. autosummary::
   :toctree: generated/
   :nosignatures:

   DA_plot_time_dynamic
   plot_state_timeseries
   DA_plot_parm_evolution
   DA_plot_parm_dynamic_scatter
   DA_plot_ET_dynamic
   DA_plot_ET_performance
   plot_stats_ensemble_ET

.. currentmodule:: pyCATHY.plotters.cathy_plots

.. autosummary::
   :toctree: generated/
   :nosignatures:

   show_DA_process_ens
   plot_hist_perturbated_parm
   DA_plot_parm_dynamic
   DA_plot_Archie
   DA_RMS
   calculate_rmse_nrmse

ES-MDA
------

.. automodule:: pyCATHY.plotters.esmda_plots

.. currentmodule:: pyCATHY.plotters.esmda_plots

.. autosummary::
   :toctree: generated/
   :nosignatures:

   plot_misfit
   plot_parameter_evolution
   plot_esmda_diagnostics
