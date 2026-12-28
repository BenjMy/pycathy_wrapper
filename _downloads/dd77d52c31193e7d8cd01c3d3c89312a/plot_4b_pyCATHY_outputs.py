"""
Plot the results, part 2: flows and recharge
============================================

This example plots the outputs that describe the whole hillslope in time: the flow at the outlet, the
exchange with the atmosphere, the seepage and the recharge.

**Reference:** a second run that differs only by its start. One soil starts wet and the other dry, and
the same rain falls on both.

The hillslope is the one of Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001.

*Estimated time to run the example: 1 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.plotters import cathy_plots as cplt

#%%
# Two runs
# --------
# The soil is 3 m deep. The water table starts at the surface in one run, and at 2.5 m in the other.

RAIN, T_RAIN, T_END = 2e-6, 6 * 3600, 24 * 3600  # m/s, s, s
AREA = 100  # m2


def run(name, water_table):
    simu = cathy_tools.CATHY(dirName="./", prj_name=name)
    simu.update_prepo_inputs(base=3.0)
    simu.create_mesh_vtk()
    simu.update_ic(INDP=4, WTPOSITION=water_table)
    times = [0, T_RAIN, T_END]
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[T_RAIN, T_END], VTKF=2)
    simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=300, DELTAT=5, TRAFLAG=0)
    return simu


runs = {"wet start": run("flows_wet_start", 0.0), "dry start": run("flows_dry_start", 2.5)}
simu = runs["wet start"]

#%%
# The plots of pyCATHY
# --------------------
# ``show`` plots most outputs with one line. Here for the wet start: the seepage, the potential flux with
# the atmosphere, the flow at the outlet, and the cumulative volumes.

simu.show(prop="hgsfdet")
simu.show(prop="dtcoupling", yprop="Atmpot-d")
simu.show(prop="hgraph")
simu.show(prop="cumflowvol")

#%%
# The pressure head in 3D, when the rain stops:

cplt.show_vtk(unit="pressure", timeStep=1,
              path=os.path.join(simu.workdir, simu.project_name, "vtk/"))

#%%
# ``recharge`` has one value per surface node and time. ``to_xarray`` turns it into maps.

recharge = simu.read_outputs("recharge").set_index(["time", "Y", "X"])["recharge"].to_xarray()
recharge.isel(time=-1).plot.imshow()
plt.show()

#%%
# Wet against dry
# ---------------
# To compare two runs on the same plot, read the tables with ``read_outputs``.

fig, ax = plt.subplots()
table = {}
for name, s in runs.items():
    outlet = s.read_outputs("hgraph")
    ax.plot(outlet["time"] / 3600, 1000 * outlet["streamflow"], label=name)
    volume = (outlet["streamflow"] * np.diff(outlet["time"], prepend=0)).sum()  # m3
    gained = s.read_outputs("mbeconv")["CUM.DSTORE"].iloc[-1]  # m3
    table[name] = {"left at the outlet (mm)": 1000 * volume / AREA,
                   "gained by the soil (mm)": 1000 * gained / AREA}
ax.axvspan(0, T_RAIN / 3600, color="lightblue", alpha=0.3)
ax.set(xlabel="time (h)", ylabel="flow at the outlet (L/s)")
ax.legend()
plt.show()

table = pd.DataFrame(table).T
rain = 1000 * RAIN * T_RAIN
print(f"Rain: {rain:.1f} mm")
print(table.round(1).to_string())

#%%
# The wet soil has no room for the rain, which runs off, and it also drains after the rain. The dry soil
# keeps all the rain.
#
# Checks
# ------
# The runs must reach their end, the outlet and the soil must share all the rain (within 5 %), and the wet
# soil must give more water to the outlet.

for name, s in runs.items():
    assert np.isclose(s.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: stopped early"
assert np.allclose(table.sum(axis=1), rain, rtol=0.05)
outflow = table["left at the outlet (mm)"]
assert outflow["wet start"] > outflow["dry start"] + 0.5 * rain
