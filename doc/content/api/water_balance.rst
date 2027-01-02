.. _api_water_balance:

Water balance
=============

Where the rain and the irrigation go, for every surface node and period: evapotranspiration, change of storage in and
below the root zone, drainage and flow to the neighbouring columns. Each term is computed on its own, so ``closure``
shows the error of the balance.

.. code-block:: python

   from pyCATHY.water_balance import mean_by_group, sum_periods, water_balance

   # simu: a finished run; time, rain, etp: its forcing (s and m/s); root depth in m
   balance = water_balance(simu, time, rain, etp, root_depth=0.4)

   daily = sum_periods(balance, "D")  # or "W", "all", a number of days
   daily.et.sel(period=3)  # mm during day 3, one value per surface node
   table = mean_by_group(daily, groups)  # groups: a name per surface node, such as the crop

Compute the balance
-------------------

.. automodule:: pyCATHY.water_balance

.. currentmodule:: pyCATHY.water_balance

.. autosummary::
   :toctree: generated/
   :nosignatures:

   water_balance
   balance_terms
   sum_periods
   mean_by_group

Mesh
----

.. currentmodule:: pyCATHY.water_balance

.. autosummary::
   :toctree: generated/
   :nosignatures:

   node_volumes
   surface_areas
