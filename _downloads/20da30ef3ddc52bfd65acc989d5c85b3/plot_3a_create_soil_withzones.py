"""
Soil zones
==========

A zone is a part of the map with its own soil. This example cuts the hillslope into four zones, gives
each one its own conductivity, and shows what it changes when it rains.

**Reference:** the same rain on a uniform soil.

For soils that also change with depth, see :class:`~pyCATHY.soil3d.SoilModel` and the example on soil
layering.

*Estimated time to run the example: 2 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_inputs as in_CT

#%%
# Four zones
# ----------
# The map of zones has one number per cell of the DEM, from 1. The zones are strips of 2.5 m, from west
# to east. Their conductivity decreases, and the other properties are the same.

KS = [1e-5, 1e-6, 1e-7, 1e-8]  # m/s
NSTR, DEPTH = 10, 1.5
zones = np.repeat(np.repeat([[1, 2, 3, 4]], 5, axis=1), 20, axis=0)

RAIN, T_END = 1e-6, 43200  # m/s, s


def run(name, zones, conductivity):
    """Run CATHY and return the simulation."""
    simu = cathy_tools.CATHY(dirName="./", prj_name=name)
    project = os.path.join(simu.workdir, simu.project_name)
    dem, _ = in_CT.read_dem(os.path.join(project, "prepro/dem"),
                            os.path.join(project, "prepro/dtm_13.val"))
    simu.update_prepo_inputs(DEM=dem, nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
    simu.create_mesh_vtk()

    # one row of properties per zone and layer, filled with default values
    simu.update_zone(zones)
    soil = simu.set_SOIL_defaults(SPP_map_default=True)
    for zone, ks in enumerate(conductivity, start=1):
        soil.loc[zone, ["PERMX", "PERMY", "PERMZ"]] = ks
    simu.update_soil(SPP_map=soil)

    times = [0, T_END]
    simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-5.0)
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, RAIN])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[T_END / 2, T_END], VTKF=0, DELTAT=10, DTMAX=1800)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    return simu


runs = {
    "four zones": run("soil_withzones", zones, KS),
    "uniform": run("soil_uniform", np.ones_like(zones), KS[:1]),
}

fig, ax = plt.subplots()
runs["four zones"].show_input("zone", ax=ax)
plt.show()

#%%
# The soil file has one row per zone and layer. These are the rows of the top layer, read back from it:

table = runs["four zones"].read_inputs("soil")[0]
top_layer = table.groupby(level=0).first()
print(top_layer[["PERMX", "POROS", "VGNCELL"]])

#%%
# Where the water goes
# --------------------
# The section shows the saturation after 12 hours of rain, along the middle of the hillslope.


def saturation(simu):
    """Saturation, shape (time, node level, rows, columns)."""
    return simu.read_outputs("sw")[0].to_numpy().reshape(-1, NSTR + 1, 21, 21)


depth = np.linspace(0, DEPTH, NSTR + 1)
fig, axs = plt.subplots(1, 2, figsize=(10, 3), sharey=True, layout="constrained")
for ax, (name, simu) in zip(axs, runs.items()):
    image = ax.pcolormesh(np.linspace(0, 10, 21), depth, saturation(simu)[-1, :, 10], shading="gouraud",
                          cmap="Blues", vmin=0, vmax=1)
    ax.set(title=name, xlabel="x (m)")
axs[0].invert_yaxis()
axs[0].set_ylabel("depth (m)")
fig.colorbar(image, ax=axs, label="saturation (-)")
plt.show()

#%%
# The table gives the water gained by the soil during the rain, in the middle of every zone.

rain = 1000 * RAIN * T_END
porosity = float(top_layer["POROS"].iloc[0])
thickness = np.full(NSTR + 1, DEPTH / NSTR)
thickness[[0, -1]] /= 2
middle = [2, 7, 12, 17]
gained = {}
for name, simu in runs.items():
    sw = saturation(simu)
    storage = 1000 * porosity * ((sw[-1] - sw[0]) * thickness[:, None, None]).sum(axis=0)
    gained[name] = storage[5:16, middle].mean(axis=0)
gained = pd.DataFrame(gained, index=[f"zone {i}, Ks = {k:g} m/s" for i, k in enumerate(KS, start=1)])
print(f"Water gained by the soil (mm), for {rain:.0f} mm of rain")
print(gained.round(1).to_string())

#%%
# Checks
# ------
# The runs must reach their end, the soil file must hold the zones that were asked for, and the least
# permeable zone must take in less water than the uniform soil.

for name, simu in runs.items():
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: stopped early"
assert np.allclose(top_layer["PERMX"].astype(float), KS, rtol=1e-3)
assert gained["four zones"].iloc[-1] < 0.75 * gained["uniform"].iloc[-1]
