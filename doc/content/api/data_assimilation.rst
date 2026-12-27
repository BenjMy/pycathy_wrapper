.. _api_da:

Data assimilation
=================

Data assimilation (DA) runs an ensemble of models with different parameters, and corrects them
with observations. See also the :doc:`guides </content/DA_guides/index>`.

.. code-block:: python

   from pyCATHY import cathy_utils
   from pyCATHY.DA import perturbate
   from pyCATHY.DA.cathy_DA import DA

   simu = DA(dirName="my_da", prj_name="DA_demo")
   simu.MAXVEG = 1  # one vegetation class

   # which parameters are uncertain, and how much
   cathy_utils.create_scenario_file_single_control(
       "scenario", parameters=["ic", "Ks"], use_suggested=True
   )
   scenario = cathy_utils.read_scenario_file("scenario.json")["scenario"]

   # draw 32 values of each parameter
   ensemble = {}
   for parm in perturbate.perturbate(simu, scenario, 32):
       ensemble = perturbate.perturbate_parm(
           ensemble,
           parm=parm,
           type_parm=parm["type_parm"],
           mean=parm["mean"],
           sd=parm["sd"],
           sampling_type=parm["sampling_type"],
           ensemble_size=parm["ensemble_size"],
           per_type=parm["per_type"],
           savefig=False,
       )

The ensemble is then given to ``DA.run_DA_sequential`` with the observations, as in
:ref:`sphx_glr_content_DA_plot_3_run_sequentialDA_SMC.py`.

Run the assimilation
--------------------

.. automodule:: pyCATHY.DA.cathy_DA

.. currentmodule:: pyCATHY.DA.cathy_DA

.. autosummary::
   :toctree: generated/
   :nosignatures:

   DA

.. currentmodule:: pyCATHY.DA.cathy_DA

.. autosummary::
   :toctree: generated/
   :nosignatures:

   DA.run_DA_sequential
   DA.run_DA_esmda
   DA.run_DA_smooth
   DA.prepare_DA
   DA.apply_ensemble_updates
   DA.describe_perturbation
   DA.set_Archie_parm

Results of a run
----------------

.. currentmodule:: pyCATHY.DA.cathy_DA

.. autosummary::
   :toctree: generated/
   :nosignatures:

   DA.states_dataset
   DA.run_summary
   DA.write_run_summary
   DA.rejection_summary

.. currentmodule:: pyCATHY.DA.state_store

.. autosummary::
   :toctree: generated/
   :nosignatures:

   load_states
   StateStore

.. currentmodule:: pyCATHY.DA.run_status

.. autosummary::
   :toctree: generated/
   :nosignatures:

   inspect_run
   inspect_runs

Options
-------

.. automodule:: pyCATHY.DA.analysis

.. currentmodule:: pyCATHY.DA.analysis

.. autosummary::
   :toctree: generated/
   :nosignatures:

   DAConfig
   AnalysisConfig
   AnalysisResult
   run_analysis
   config_advisories

Scenario files
--------------

.. currentmodule:: pyCATHY.cathy_utils

.. autosummary::
   :toctree: generated/
   :nosignatures:

   create_scenario_file
   create_scenario_file_single_control
   read_scenario_file
   scenario_dict_to_df_list
   scenario_dict_to_multiindex_df

.. currentmodule:: pyCATHY.DA.scenario

.. autosummary::
   :toctree: generated/
   :nosignatures:

   validate_scenario
   check_update_parameters
   describe_ensemble

Perturbation
------------

.. automodule:: pyCATHY.DA.perturbate

.. currentmodule:: pyCATHY.DA.perturbate

.. autosummary::
   :toctree: generated/
   :nosignatures:

   perturbate
   perturbate_parm
   perturbate_dist
   sampling_dist
   sampling_dist_trunc
   sample_prior
   set_lognormal_center
   using_lognormal_center
   set_vgp_correlation
   Archie_pert_rules
   VG_pert_rules
   atmbc_pert_rules
   atmbc_components_pert_rules
   Carsel_Parrish_VGN_pert
   Evensen2003
   Johnson1970_transform
   inverse_Johnson1970_transform

Correlated soil parameters
--------------------------

.. automodule:: pyCATHY.DA.vgp_correlation

.. currentmodule:: pyCATHY.DA.vgp_correlation

.. autosummary::
   :toctree: generated/
   :nosignatures:

   apply_vgp_correlation
   apply_botto_vgp
   botto_covariance
   carsel_parrish_bounds
   check_correlation

Observations
------------

.. automodule:: pyCATHY.DA.observations

.. currentmodule:: pyCATHY.DA.observations

.. autosummary::
   :toctree: generated/
   :nosignatures:

   read_observations
   prepare_observations
   make_data_cov
   obs_error_variance
   select_sensors

.. currentmodule:: pyCATHY.cathy_utils

.. autosummary::
   :toctree: generated/
   :nosignatures:

   dictObs_2pd
   resynchronise_times

Check the observation times
---------------------------

.. automodule:: pyCATHY.DA.time_alignment

.. currentmodule:: pyCATHY.DA.time_alignment

.. autosummary::
   :toctree: generated/
   :nosignatures:

   check_time_alignment

From states to observations
---------------------------

.. automodule:: pyCATHY.DA.mapper

.. currentmodule:: pyCATHY.DA.mapper

.. autosummary::
   :toctree: generated/
   :nosignatures:

   tensio_mapper
   swc_mapper
   ET_mapper
   build_forward_profiles

Ensemble Kalman filter
----------------------

.. automodule:: pyCATHY.DA.enkf

.. currentmodule:: pyCATHY.DA.enkf

.. autosummary::
   :toctree: generated/
   :nosignatures:

   enkf_analysis
   enkf_analysis_localized_with_inflation
   enkf_dual_analysis
   enkf_analysis_inflation
   enkf_analysis_inflation_multiparm
   analyze_covariances

Localisation
------------

.. automodule:: pyCATHY.DA.localisation

.. currentmodule:: pyCATHY.DA.localisation

.. autosummary::
   :toctree: generated/
   :nosignatures:

   build_localization_matrix
   gaspari_cohn
   create_mask_localisation
   mesh_nodes_local_valid
   build_localization_EM_matrix

Particle filter
---------------

.. automodule:: pyCATHY.DA.pf

.. currentmodule:: pyCATHY.DA.pf

.. autosummary::
   :toctree: generated/
   :nosignatures:

   particle_filter_analysis
   particle_filter_simple
   systematic_resample
   weighted_enkf_update
   diagnose_particle_filter_issues

ES-MDA
------

.. automodule:: pyCATHY.DA.esmda

.. currentmodule:: pyCATHY.DA.esmda

.. autosummary::
   :toctree: generated/
   :nosignatures:

   ESMDAConfig
   ESMDAResult
   run_esmda
   esmda_update
   compute_alphas
   weighted_misfit
