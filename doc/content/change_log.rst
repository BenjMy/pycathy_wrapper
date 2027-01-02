.. _change_log:

Change log
==========

Version 0.2.0
-------------
*NOT yet released*

This version requires Python 3.10 or newer.

Changes that affect the results:

* New projects use the December 2026 version of CATHY by Matteo Camporese, with two corrections (branch `corrected-dec2026 <https://github.com/CATHY-Org/CATHY_src_org/tree/corrected-dec2026>`__). Use ``CATHY(version="feb2022")`` to keep the previous version. Existing project folders keep the sources they already have.

  * ``RET. FLUX`` in ``hgatmsf`` is now the infiltration at saturated or ponded surface nodes minus the return flow: return flow is negative
  * the outputs fall exactly on the requested times (``TIMPRTi``)
  * in very dry cells, the pressure head can differ a lot from the previous version while the saturation hardly changes
  * known problem: with heavy rain on a dry slope and long time steps, the water balance can be wrong. It was not seen with ``DTMAX=10`` (s)
  * the new version has not been checked with solute transport

* ``update_soil(zone3d=..., SPP_map={...})`` now gives the 3D soil that was asked for. CATHY used to read the properties of the first layer only, which made the soil homogeneous: check earlier runs that used ``zone3d``
* Data assimilation: each ensemble member keeps its own Feddes parameters. Earlier runs that perturbed soil and root parameters together need repeating (see `#PR48 <https://github.com/BenjMy/pycathy_wrapper/pull/48>`__)
* Data assimilation: ``sampling_type`` (normal, lognormal, uniform) is respected when a parameter has bounds, and unknown parameter names raise an error (see `#PR42 <https://github.com/BenjMy/pycathy_wrapper/pull/42>`__)
* ``petro.predict_unsat_soil_hydr_param`` (Rosetta) now returns ``VGPSATCELL`` as 1/alpha (m), as CATHY expects. It returned alpha (1/m) before: runs that used this value need repeating
* ``read_wtdepth`` names its column ``water table elevation (m)``: CATHY writes the elevation of the water table in the file ``wtdepth``, not its depth. The values do not change
* Data assimilation: a random initial condition per layer (``pert_control_name = "layers"``) now follows the mean and the standard deviation of each layer. All the layers used to take those of the last one: earlier runs that perturbed ``ic`` by layer need repeating
* Data assimilation: the time before the first observation is now simulated without going back to the initial condition. Every time window without observation used to start again from the initial condition, so the rain and the evaporation of the previous windows were lost: earlier runs with several ``atmbc`` times before the first observation, or without observations, need repeating
* ``update_soil(path=...)`` raises an error, use ``filename=...``. ``path`` was ignored and the soil of the project was overwritten, so the sensitivity example compared identical runs
* The suggested scenario values draw ``Ks`` from a lognormal law with a median of 4e-4 m/s. The previous bounds kept every draw below this value
* Data assimilation of soil moisture: the predicted water content uses the porosity at the sensor. It used the one of the first layer of zone 1 everywhere: earlier runs need repeating if the porosity varies in the soil
* Data assimilation of ERT and EM on a soil with several zones: each mesh node gets the porosity of its zone and layer. It could get the one of another zone or layer: earlier runs need repeating if the porosity varies in the soil
* Data assimilation of EM: the conductivity of a node holds halfway to its neighbours (the predicted conductivity was 1 to 4 % too low on a soil that is wetter with depth), the predictions follow the rows of the survey, each localisation group gets the data of its own nodes, and no random noise is added to the predictions unless ``fwdEMnoise`` is given (see `#PR56 <https://github.com/BenjMy/pycathy_wrapper/pull/56>`__)
* Data assimilation of ERT: the noise now differs between all members, and ``seed`` reproduces it. In parallel runs on Linux, groups of members used to get the same noise, both for ``pert_sigma_Archie`` and for the forward model (5 % by default). Earlier runs can be affected, and the same seed gives other numbers than before
* ``petro.Archie_rho2sat`` uses the tortuosity factor ``a``, which it used to ignore. ``simulate_ERT.Archie_ERT`` uses its arguments instead of fixed values, with the correct formula
* ``DA.set_Archie_parm``: a list now means one value per row (zone, layer) of the soil file, and another length raises an error. It used to be read as one value per ensemble member, so with several soils the value of another soil could be taken. For values per member, perturb the parameter or give an array of shape (members, 1)
* If an Archie parameter of a member is NaN, only this member keeps its previous value: the update used to be skipped for all members

Bugs corrected:

* ``petro.predict_unsat_soil_hydr_param`` works with the recent versions of ``rosetta-soil``
* ``read_outputs("wtdepth")`` returns the table, so ``show("wtdepth")`` works, also with several output nodes
* ``backup_simu`` saves the simulation object, which can be loaded again with ``pickle``. It saved an empty reference before

Enhancements made:

* Every example compares its result with a reference, and stops with an error if they disagree or if a run ends early. The example ``plot_3_meshing_from_Camporese.py`` is merged into ``plot_3_meshing_from_weill.py``
* New ``petro.Archie_resistivity``, the inverse of ``Archie_rho2sat``
* Archie parameters can differ between soils: ``set_Archie_parm(m_Archie={"sand": 1.5, "clay": 2.1})`` uses the unit names of ``SoilModel``. This works for ERT and EM observations, with the sequential filters and ES-MDA
* Archie parameters can be perturbed and updated per layer or per zone (``pert_control_name``)
* ``pyCATHY.ERT.petro_Archie`` is renamed ``pyCATHY.ERT.archie``. The former name still works
* New ``pyCATHY.soil3d.SoilModel`` to build a soil in layers or in 3D, with named units, and ``update_soil(soil=...)`` to write it. It replaces ``zone3d``, which still works
* ``SoilModel`` can be built from ERT sections (pyGIMLi), EM surveys (EMagPy), GemPy models, boreholes, and PyVista or meshio meshes. See ``pyCATHY.soil_sources``
* Data assimilation: ``pert_control_name = "unit"`` gives one value per unit of a ``SoilModel``, over all its zones and layers
* ``SPP_map`` can be a dict with one value per zone, or one value per layer if there is one zone
* ES-MDA data assimilation, with restart after an interruption, validation on held-out observations and evapotranspiration observations
* EM surveys can be assimilated with ES-MDA, and together with other sensors in the sequential filters. ``pip install pycathy-wrapper[em]`` installs emagpy
* The particle filter can update the state only
* Initial pressure head per group of layers, and separate perturbation of rain and potential evapotranspiration
* Light runs: ``CATHY(light=True)`` writes far fewer files with the same results
* Soil and root properties on the mesh, and conversion between the mesh and xarray
* BLAS and LAPACK do not have to be installed any more, and compiled executables are cached
* ``update_soil`` warns if ``IVGHU = 0`` and ``HUPSIA`` is between -1 and 0: CATHY versions from December 2026 then use the van Genuchten curves with air entry
* ``read_hgatmsf`` documents the meaning of ``RET. FLUX``, which changes sign in the CATHY versions from September 2025

Documentation:

* Two examples of domain and covariance localisation in data assimilation
* New example: one storm on a sand and on a silt loam, with soil parameters predicted from the texture (Rosetta)
* New API reference: functions grouped by task, one page per function and ``CATHY`` method, with short examples and links to the gallery
* New example: soil layering changes the recharge
* New example: Archie's parameters change the recharge
* New example: spin-up, to start a simulation from a settled initial condition
* New example: root depths of grass and trees from EM surveys
* New examples: 3D soil from ERT lines and an EM grid, and from boreholes with GemPy
* New instruction to install Fortran and the algebra libraries BLAS and LAPACK on Fedora (see `#PR19 <https://github.com/BenjMy/pycathy_wrapper/pull/19>`__)
* pyCATHY now runs natively on Windows (no WSL or virtual machine): new installation instructions, see :ref:`installing`

Removed:

* ``weight``, ``resample`` and ``pf_analysis`` in ``pyCATHY.DA.pf``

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

