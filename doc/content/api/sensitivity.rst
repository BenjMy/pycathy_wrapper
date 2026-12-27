.. _api_sensitivity:

Sensitivity analysis
====================

The Morris method ranks the parameters by their effect on the results. The analysis is done with
`SALib <https://salib.readthedocs.io>`__, and pyCATHY runs the models.

.. code-block:: python

   from SALib.sample import morris

   problem = {
       "num_vars": 2,
       "names": ["PERMX", "POROS"],
       "bounds": [[1e-5, 1e-3], [0.4, 0.6]],  # m/s, -
   }
   samples = morris.sample(problem, 8, num_levels=4)
   print(samples.shape)  # (24, 2): one CATHY run per row

:ref:`sphx_glr_content_DA_plot_Weilletal_sensitivityAnalysis.py` shows the complete analysis: one
project folder per sample, parallel runs, misfit and Morris indices.

Functions
---------

.. automodule:: pyCATHY.sensitivity

.. currentmodule:: pyCATHY.sensitivity

.. autosummary::
   :toctree: generated/
   :nosignatures:

   err_weighted_rmse

.. currentmodule:: pyCATHY.cathy_tools

.. autosummary::
   :toctree: generated/
   :nosignatures:

   subprocess_run_multi
