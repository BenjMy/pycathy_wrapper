.. _change_log:

Change log
==========

Version 0.1.2
-------------
*NOT yet released*


Changes that affect the results:

* New projects use the December 2026 version of CATHY by Matteo Camporese, with two corrections (branch `corrected-dec2026 <https://github.com/CATHY-Org/CATHY_src_org/tree/corrected-dec2026>`__). Use ``CATHY(version="feb2022")`` to keep the previous version. Existing project folders keep the sources they already have.

  * ``RET. FLUX`` in ``hgatmsf`` is now the infiltration at saturated or ponded surface nodes minus the return flow: return flow is negative
  * the outputs fall exactly on the requested times (``TIMPRTi``)
  * in very dry cells, the pressure head can differ a lot from the previous version while the saturation hardly changes
  * known problem: with heavy rain on a dry slope and long time steps, the water balance can be wrong. It was not seen with ``DTMAX=10`` (s)
  * the new version has not been checked with solute transport

* ``update_soil(zone3d=..., SPP_map={...})`` now gives the 3D soil that was asked for. CATHY used to read the properties of the first layer only, which made the soil homogeneous: check earlier runs that used ``zone3d``

Enhancements made:

* New ``pyCATHY.soil3d.SoilModel`` to build a soil in layers or in 3D, with named units, and ``update_soil(soil=...)`` to write it. It replaces ``zone3d``, which still works
* ``SPP_map`` can be a dict with one value per zone, or one value per layer if there is one zone
* ``update_soil`` warns if ``IVGHU = 0`` and ``HUPSIA`` is between -1 and 0: CATHY versions from December 2026 then use the van Genuchten curves with air entry
* ``read_hgatmsf`` documents the meaning of ``RET. FLUX``, which changes sign in the CATHY versions from September 2025

Documentation:

* New API reference: functions grouped by task, one page per function and ``CATHY`` method, with short examples and links to the gallery
* New example: soil layering changes the recharge
* New instruction to install Fortran and the algebra libraries BLAS and LAPACK on Fedora (see `#PR19 <https://github.com/BenjMy/pycathy_wrapper/pull/19>`__)
* pyCATHY now runs natively on Windows (no WSL or virtual machine): new installation instructions, see :ref:`installing`

This release contains contributions from:

* Luca Peruzzo (@Peruz)
* Francesca Zanetti 

Version 0.1.1
-------------

*Released on: Oct 13, 2021*

Fixes:

- None

Enhancements made:

- the wrapper is able to reproduce Weill et al example, online (on google colab) in a reproducible manner.
- a single class CATHY is handling the interaction between core CATHY Fortran compiler and the wrapper + a class to plot the results
- first test on a rhizotron experiment (closed geometry with flat surface)

Docs:

- None

This release contains contributions from:

* Benjamin Mary (@BenjMy)

