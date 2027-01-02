.. _changes:

Changelog
=========

Unreleased
----------

Water balance (new module ``pyCATHY.water_balance``):

* ``water_balance(simu, time, rain, etp, root_depth)`` gives, for every surface node and output interval, the
  evapotranspiration, the change of storage in and below the root zone, the drainage, the lateral flow and the closure
  error, in mm. Rain and irrigation are kept apart.
* ``sum_periods`` sums it per day, week or any period, ``mean_by_group`` averages it per crop or plant.

EM observations (ECa):

* ES-MDA assimilates EM surveys, alone or with ERT, soil moisture, tension and ET (``run_DA_esmda``).
* **Results change:** the conductivity of a node now holds halfway to its neighbours. It was given to the whole layer
  below the node, so on a soil that is wetter with depth the predicted ECa was 1 to 4 % too low.
* **Results change:** with ``localisation="veg_map"`` (or ``"zones"``, ``"nodes"``), a group is updated with the data of its
  own nodes. The data and the groups were in a different order, so a group also received data of other groups.
* **Results change:** the predictions follow the rows of the survey (``mesh_node`` column, or nearest node to ``x`` and
  ``y``). The survey had to hold every surface node sorted by x then y, and another order was paired wrongly without a
  warning. A survey can now cover a part of the nodes.
* **Results change:** no noise is added to the predictions unless ``fwdEMnoise`` is given.
* ``read_observations(..., EMforwardModel="FSlin" | "FSeq" | "CS")`` chooses the forward model of ``emagpy``.
* EM can be assimilated together with other sensors by the sequential filters.
* ``pip install pycathy-wrapper[em]`` installs ``emagpy``.
* New example ``plot_7_EM_roots_grass_trees.py``: root depth of grass and trees from EM surveys.

Light runs, for machines that limit the number of files (HPC):

* ``CATHY(..., light=True)`` / ``DA(..., light=True)`` (default ``False``): no CATHY ``.vtk`` files (``VTKF`` forced to 0) and
  no output that ``read_outputs`` cannot read (``risul``, ``velelt``, ``velnod``...). They are never written, the results are
  identical. ``light_keep=["risul", "vtk"]`` keeps some of them. In data assimilation the member folders are lighter too, the
  resistivity maps of the members are not saved and the input files are not backed up at every cycle.
* ``CATHY.clean_project()``: removes the CATHY sources of a finished project (about 600 files); its results stay readable.

Data assimilation outputs (EnKF, PF and ES-MDA now share one layout):

* ``<project>_states.nc`` is always written (``DAConfig.write_states=True``); the ``<project>_states/`` chunks are only
  crash safety (``save_results``). ES-MDA stores the states of the posterior forward run and ``<project>_params.nc``.
* ``<project>_issues.log``: light log of the problems met (rejected members, ensemble collapse, PF degeneracy, ...).
  ``console_log.txt`` is now opt-in (``DAConfig(console_log="full")``).
* ``<project>_run.json``: manifest written at the end of every run, also a failed one (``DA.write_run_summary``): outputs,
  issue and rejection counts, options (``perturb_obs``, ``sakov``, ``inflation``, ``localisation``, ``threshold_rejected``,
  ``psi_bounds``, updated parameters, ``state_only``), ``wall_time_s``, ``states_nc_bytes`` and package versions.
* ``python -m pyCATHY.DA.run_status``: verdict per run (``ok``, ``partial``, ``no states``, ``no results``, ``failed``).
* ES-MDA also writes the ``<project>_states/`` chunks (with ``save_results``); states carry a ``states_kind`` attribute
  (``forecast_before_update`` for EnKF/PF, ``smoothed_posterior`` for ES-MDA) that also survives a chunk-only reload.
* The issue log now warns about options the chosen filter ignores or that degrade the ensemble: ``perturb_obs=False`` (default, the
  posterior variance is underestimated), inflation ignored by ``enkf_dual_analysis*`` / ``pf``; the inflation convention of every
  DA type is recorded in ``<project>_run.json`` (``options.inflation_convention``).
* ``<project>_run.json`` has a ``parameters`` block (realised prior and final ensemble of every updated parameter); a parameter
  ensemble that collapsed (spread contracted by >= 95 %) or piled on a bound (>= 25 % of the members) is logged in the issue log.
* ``load_backup`` prints one line per run instead of one error block per missing file.

Parameter prior sampling (``perturbate_parm``), read before re-running an old scenario:

* ``sampling_type`` is now honoured for every parameter and also when the entry has ``per_bounds``. It used to be
  replaced by a truncated normal as soon as bounds existed, and ``perturbate()`` wrote ``"normal"`` for every
  parameter but Ks. Scenarios with ``"normal"`` (or without the key) draw exactly the same values as before.
* ``"lognormal"`` with a mean <= 0 raises a ``ValueError`` (it gave NaN); the scenario validator reports it.
  ``"uniform"`` works in every path (scalar, layers, Archie, VG) and is cut to the bounds.
* Scalar porosity honours ``per_bounds`` (it was always truncated to [0, 1] only).
* Archie defaults and bounds are found by exact name (``a_Archie``, ``m_Archie``, ...).
* ``perturbate_parm`` dispatches by exact parameter name (``perturbate.PARAMETER_FAMILIES``, layer / zone number
  stripped, case-insensitive). An unknown name now raises a ``ValueError`` instead of being routed by substring.
* ``perturbate_parm(sampling_type=None)`` (new default) uses the entry's ``sampling_type``, else ``"lognormal"`` as before.

Behaviour changes (round S19), read before re-running an old script:

* **``AnalysisConfig.perturb_obs`` now defaults to ``True``** (was ``False``). Every member assimilates the data plus a draw of
  N(0, R), which restores the ``K R K^T`` term of the posterior covariance (without it the posterior variance was 20-50 % of the
  Kalman one in a linear test and the ensemble collapsed over the cycles). Runs that use the default config (``analysis=None``) with
  ``enkf_Evensen2009*`` or the localized filter give different numbers; ``AnalysisConfig(perturb_obs=False)`` reproduces the old ones.
  The ``*_inflation*``, ``*_dual_*``, ``pf`` and ``esmda`` filters are bit-identical. The low-level ``enkf.enkf_analysis`` keeps
  ``perturb_obs=False``. ``<project>_run.json`` records ``perturb_obs`` (effective value) and ``perturb_obs_applied``.
* New option ``AnalysisConfig.perturb_obs_center`` (default ``False``, results unchanged): removes the member mean from the
  observation-noise draws, so the analysis mean is that of the unperturbed data instead of carrying a sampling error of about
  sigma/sqrt(N) (the posterior variance stays Kalman-consistent). Same random stream; recorded in ``<project>_run.json``.
* Lognormal priors: new option ``lognormal_center`` (``"median"`` = historical default, bit-identical; ``"mean"``: the nominal
  value becomes the ensemble MEAN, ``ln x ~ N(ln(nominal) - sd^2/2, sd^2)``). Set it per call (``sampling_dist(..., center="mean")``),
  per parameter entry (``parm["lognormal_center"]``) or for a block of code (``with perturbate.using_lognormal_center("mean"):``).
  The median-centred ensemble mean is higher than the nominal value by ``exp(sd^2/2)`` (+5 % at sd 0.3, +28 % at 0.7, +65 % at 1.0).
  In a scenario file: ``lognormal_center = "mean"`` (all parameters) or a list aligned with ``per_name``; absent = ``"median"``, the
  prior is unchanged. With clip bounds the law is truncated and the mean is only approximately the nominal value.
* ``read_observations``: a second sensor of another type at the same time no longer REPLACES the first one (the name was bumped
  from the last key only); ``discharge`` is read; a file name for ``swc`` / ``scale`` / ``tensio`` no longer dies on an undefined
  variable; an unknown ``data_type``, a missing ``tA`` or a missing file reader raise an explicit error; ``data_format`` is always
  stored for ERT / EM and ``meta`` is optional.
* ``cathy_utils.resynchronise_times`` returns a new dict instead of rewriting the caller's entries, and raises ``ValueError`` (cause chained)
  when the times cannot be shifted: its bare ``except`` raised ``KeyError: 0`` (hiding the real error) or went on with unsynchronised
  times. ``init_obs_cov_matrice`` raises ``ValueError`` for an unknown ``obs_cov_type`` (was ``UnboundLocalError``).
* ``make_data_cov``: ``list_assimilated_obs='swc'`` (a string, as in the documentation) selected every sensor whose name contains
  one of the LETTERS; ``['all']`` selected nothing. The selection is now the rule of the DA loop (``observations.select_sensors``,
  also used by ``DA._obs_key_select``), the sensors are stacked in the order of ``dict_obs[tA]`` (the order of the data vector; a
  different order at another time used to permute the variances silently), a sensor with n data gets n variances, resipy ERT uses
  ``resist`` (pygimli: ``rhoa``) for a relative error, and EM coils are read from the entry.

Version 0.1.2
-------------

Documentation:

* New instruction to install Fortran and the algebra libraries BLAS and LAPACK on Fedora (see (`#PR19 <https://github.com/BenjMy/pycathy_wrapper/pull/19>`__))
* pyCATHY now runs natively on Windows (no WSL or virtual machine): new installation instructions

This release contains contributions from:

* Luca Peruzzo (@Peruz)
* Francesca Zanetti
