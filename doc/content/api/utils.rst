.. _api_utils:

Utilities
=========

.. code-block:: python

   from pyCATHY import cathy_utils

   cathy_utils.kPa2m(-10)  # soil water potential to pressure head (m)

Units, dates and tables
-----------------------

.. automodule:: pyCATHY.cathy_utils

.. currentmodule:: pyCATHY.cathy_utils

.. autosummary::
   :toctree: generated/
   :nosignatures:

   MPa2m
   kPa2m
   m2kPa
   kPa2cm
   convert_time_units
   label_units
   transform2_time_delta
   change_x2date
   df_to_xarray_2d
   clip_ET_withLandCover
   backup_simulog_DA

Light runs
----------

.. automodule:: pyCATHY.light

.. currentmodule:: pyCATHY.light

.. autosummary::
   :toctree: generated/
   :nosignatures:

   parse_light_keep
   dropped_outputs

Fortran compiler
----------------

.. automodule:: pyCATHY.fortran_build

.. currentmodule:: pyCATHY.fortran_build

.. autosummary::
   :toctree: generated/
   :nosignatures:

   find_fortran_compiler
   user_cache_dir
   build_cathy
   build_preprocessor
