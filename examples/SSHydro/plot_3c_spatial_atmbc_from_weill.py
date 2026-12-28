"""
Rain that changes over the map
==============================

The atmospheric boundary condition can have one value per surface node. In this example, the rain only
falls on the upper half of the hillslope.

**Reference:** the same volume of rain, spread evenly over the whole hillslope.

The hillslope is the one of Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001.

*Estimated time to run the example: 2 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_inputs as in_CT

NSTR, DEPTH = 10, 2.0
RAIN, T_RAIN, T_END = 4e-7, 86400, 2 * 86400  # m/s, s, s
times = [0, T_RAIN, T_END]


def new_project(name):
    simu = cathy_tools.CATHY(dirName="./", prj_name=name)
    project = os.path.join(simu.workdir, simu.project_name)
    dem, _ = in_CT.read_dem(os.path.join(project, "prepro/dem"),
                            os.path.join(project, "prepro/dtm_13.val"))
    simu.update_prepo_inputs(DEM=dem, nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
    simu.update_soil()
    simu.create_mesh_vtk()
    return simu


#%%
# Rain at the surface nodes
# -------------------------
# The first nodes of the mesh are those of the surface, row by row from the north. Choosing them by
# their coordinates is safer than by their number.

simu_half = new_project("atmbc_spatially_from_weill")
n_surface = int(simu_half.grid3d["nnod"])
x, y, z = np.asarray(simu_half.grid3d["mesh3d_nodes"])[:n_surface].T

rain_half = np.where(y > 5, RAIN, 0.0)

#%%
# A node stands for the area around it: 0.25 m2 inside the hillslope, half of it on the sides, and a
# quarter of it at the corners. The even rain has the same volume.

area = 0.25 * np.where((x == 0) | (x == 10), 0.5, 1) * np.where((y == 0) | (y == 10), 0.5, 1)
rain_even = np.full(n_surface, (rain_half * area).sum() / area.sum())

fig, axs = plt.subplots(1, 2, figsize=(9, 3.5), sharey=True, layout="constrained")
for ax, rain, title in zip(axs, (rain_half, rain_even), ("upper half", "even")):
    points = ax.scatter(x, y, c=rain * 1000 * 86400, vmin=0, vmax=RAIN * 1000 * 86400, cmap="Blues",
                        edgecolors="grey", linewidths=0.3)
    ax.set(title=title, xlabel="x (m)", aspect="equal")
axs[0].set_ylabel("y (m)")
fig.colorbar(points, ax=axs, label="rain (mm/day)")
plt.show()

#%%
# Two runs
# --------
# ``HSPATM=0`` tells CATHY that the values change over the map: ``netValue`` has one list of node values
# per time.


def run(simu, rain):
    """Run CATHY and return the water gained at every node (mm)."""
    simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-2.0)
    simu.update_atmbc(HSPATM=0, IETO=1, time=times, netValue=[rain, 0 * rain, 0 * rain])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[T_RAIN, T_END], VTKF=0, DELTAT=10, DTMAX=1800)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), "the run stopped early"

    porosity = float(simu.read_inputs("soil")[0]["POROS"].iloc[0])
    saturation = simu.read_outputs("sw")[0].to_numpy().reshape(-1, NSTR + 1, n_surface)
    thickness = np.full(NSTR + 1, DEPTH / NSTR)
    thickness[[0, -1]] /= 2
    return 1000 * porosity * ((saturation[-1] - saturation[0]) * thickness[:, None]).sum(axis=0)


gained = {
    "upper half": run(simu_half, rain_half),
    "even": run(new_project("atmbc_even_from_weill"), rain_even),
}

#%%
# Same volume, other place
# ------------------------

fig, axs = plt.subplots(1, 2, figsize=(9, 3.5), sharey=True, layout="constrained")
vmax = max(g.max() for g in gained.values())
for ax, (title, g) in zip(axs, gained.items()):
    image = ax.tripcolor(x, y, g, shading="gouraud", vmin=0, vmax=vmax, cmap="viridis")
    ax.set(title=title, xlabel="x (m)", aspect="equal")
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="water gained by the soil (mm)")
plt.show()

rain_mm = 1000 * T_RAIN * (rain_half * area).sum() / area.sum()
table = pd.DataFrame({
    name: {
        "whole hillslope": (g * area).sum() / area.sum(),
        "upper half": (g * area)[y > 5].sum() / area[y > 5].sum(),
        "lower half": (g * area)[y < 5].sum() / area[y < 5].sum(),
    } for name, g in gained.items()
}).T
print(f"Water gained by the soil (mm), for {rain_mm:.1f} mm of rain over the hillslope")
print(table.round(1).to_string())

#%%
# Checks
# ------
# In both runs the soil must gain the rain, within 3 %. With rain on the upper half only, the upper half
# must gain most of it.

assert np.allclose(table["whole hillslope"], rain_mm, rtol=0.03)
assert table.loc["upper half", "upper half"] > 5 * table.loc["upper half", "lower half"]
