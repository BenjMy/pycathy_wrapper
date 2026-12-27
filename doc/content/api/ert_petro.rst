.. _api_ert:

ERT and petrophysics
====================

.. code-block:: python

   import numpy as np
   from pyCATHY import petro

   # van Genuchten: water content from the suction (m, positive)
   suction = np.linspace(0, 10, 50)
   theta = petro.PH2SW_VG_model(suction, tetar=0.05, tetas=0.45, n=1.6, psib=0.5)

   # Archie: saturation from the resistivity (ohm.m)
   sw = petro.Archie_rho2sat(rho=100, rFluid=10, porosity=0.4, a=1, m=2, n=2)

   # and back to the resistivity
   rho = petro.Archie_resistivity(sat=sw, rFluid=10, porosity=0.4, a=1, m=2, n=2)

Petrophysics
------------

.. automodule:: pyCATHY.petro

.. currentmodule:: pyCATHY.petro

.. autosummary::
   :toctree: generated/
   :nosignatures:

   PH2SW_VG_model
   PH2SW_BC_model
   fit_VGP
   predict_unsat_soil_hydr_param
   Archie_resistivity
   Archie_rho2sat
   Archie_sat2rho
   fit_Archie
   fit_Archie_TsoetAl

Values from the literature
--------------------------

.. currentmodule:: pyCATHY.petro

.. autosummary::
   :toctree: generated/
   :nosignatures:

   Carsel_Parrish_1988
   Leij_etal_1996
   Twarakavi_etal_2009
   VGN_Nielsen_1985
   Melo_Lier_2021
   Feddes_litterature

Archie's law on the CATHY mesh
------------------------------

.. automodule:: pyCATHY.ERT.archie

.. currentmodule:: pyCATHY.ERT.archie

.. autosummary::
   :toctree: generated/
   :nosignatures:

   Archie_rho_DA
   SW_2_ER0_DA
   SW_2_ERT_ERa_DA
   nodal_porosity
   archie_table
   check_archie_parms
   values_per_soil_row
   soil_row_weights
   get_Archie_ens_i

ERT surveys
-----------

.. automodule:: pyCATHY.ERT.simulate_ERT

.. currentmodule:: pyCATHY.ERT.simulate_ERT

.. autosummary::
   :toctree: generated/
   :nosignatures:

   create_ERT_survey_pg
   create_ERT_survey_Resipy
   fwd_ERT_survey
   invert_ERT_survey
   Archie_ERT

Align the ERT and CATHY meshes
------------------------------

.. automodule:: pyCATHY.ERT.alignment

.. currentmodule:: pyCATHY.ERT.alignment

.. autosummary::
   :toctree: generated/
   :nosignatures:

   check_ert_cathy_alignment
   suggest_frame
   transform_points
   transform_tldat_electrodes
   check_k_sign

Check the ERT data
------------------

.. automodule:: pyCATHY.ERT.ERT_checks

.. currentmodule:: pyCATHY.ERT.ERT_checks

.. autosummary::
   :toctree: generated/
   :nosignatures:

   ERTCheckConfig
   ERTCheckReport
   check_observations
   check_scheme
   check_geometric_factor
   check_rhoa
   check_forward_data
   check_forward_vs_obs
   check_archie_inputs
   check_ensemble_predictions
   check_innovation
   quadrupole_quality_mask
   save_reports
