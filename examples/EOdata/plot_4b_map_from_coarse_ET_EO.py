"""
Evapotranspiration from a coarse satellite map
==============================================

The cells of a satellite map are often larger than the cells of the model. This example puts maps of
evapotranspiration (ET) with cells of 25 m and 50 m on a mesh with cells of 5 m, and shows what is lost.

**Reference:** the same ET map with cells of 5 m, as fine as the mesh.

*Estimated time to run the example: 1 min*
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rioxarray
import xarray as xr

import pyCATHY.meshtools as mt
from pyCATHY import cathy_tools

#%%
# Fine and coarse maps
# --------------------
# The map is synthetic: a strip of trees evaporates twice as much as the grass around it. ``coarsen``
# averages it over larger cells, as a satellite with a lower resolution does. The first row of the DEM is the
# north and the first row of the map is the south.

NODATA, CELL, DAY = -9999, 5.0, 86400  # -, m, s
raster = rioxarray.open_rasterio("../../data/dtmplot1/", masked=True).isel(band=0)
raster = raster.dropna("x", how="all").dropna("y", how="all")
dem = np.where(np.isnan(raster), NODATA, raster)

rows, cols = dem.shape
x = (np.arange(cols) + 0.5) * CELL
y = (np.arange(rows) + 0.5) * CELL
trees = np.abs(y[:, None] - (40 + 0.3 * x[None, :])) < 12
fine = xr.Dataset({"ET": (("y", "x"), np.where(trees, 5.0, 2.5))}, coords={"y": y, "x": x})  # mm/day
maps = {"5 m": fine,
        "25 m": fine.coarsen(x=5, y=5, boundary="pad").mean(),
        "50 m": fine.coarsen(x=10, y=10, boundary="pad").mean()}

#%%
# On the mesh
# -----------
# Every surface node takes the value of the nearest cell. With ``method="linear"``, ``map_grid_to_mesh``
# interpolates between the cells instead, but gives no value to the nodes beyond the centres of the outer
# cells.


def new_project(name):
    """Project with the mesh of the catchment."""
    simu = cathy_tools.CATHY(dirName="./", prj_name=f"coarse_EO_{name.replace(' ', '')}")
    simu.update_prepo_inputs(DEM=dem, delta_x=CELL, delta_y=CELL, ivert=1)
    simu.create_mesh_vtk()
    return simu


runs = {name: new_project(name) for name in ("5 m", "50 m")}
n_surface = int(runs["5 m"].grid3d["nnod"])
nodes = mt.build_mesh_dataset(runs["5 m"]).isel(node=slice(0, n_surface))
et = {name: mt.map_grid_to_mesh(ds, nodes)["ET"].values for name, ds in maps.items()}

fig, axs = plt.subplots(1, 3, figsize=(13, 3.6), sharex=True, sharey=True, layout="constrained")
for ax, (name, values) in zip(axs, et.items()):
    image = ax.scatter(nodes.x, nodes.y, c=values, s=5, vmin=2.5, vmax=5)
    ax.set(title=f"cells of {name}", xlabel="x (m)", aspect="equal")
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="ET (mm/day)")
plt.show()

#%%
# Run
# ---
# Five days without rain, with the finest and the coarsest map. ``HSPATM=0`` says that there is one value
# per node.

N_DAYS = 5
times = [float(day * DAY) for day in range(N_DAYS + 1)]
for name, simu in runs.items():
    simu.update_atmbc(HSPATM=0, IETO=1, time=times, netValue=np.tile(-et[name] / 1000 / DAY, (len(times), 1)))
    simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-1.0)
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=times[1:], VTKF=0)
    simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=3600, DELTAT=60, TRAFLAG=0)

surface = {name: simu.read_outputs("sw")[0].iloc[-1, :n_surface].to_numpy() for name, simu in runs.items()}

fig, axs = plt.subplots(1, 3, figsize=(14, 3.6), sharex=True, sharey=True, layout="constrained")
limits = dict(vmin=min(s.min() for s in surface.values()), vmax=max(s.max() for s in surface.values()))
for ax, (name, values) in zip(axs, surface.items()):
    image = ax.scatter(nodes.x, nodes.y, c=values, s=5, cmap="YlGnBu", **limits)
    ax.set(title=f"cells of {name}")
fig.colorbar(image, ax=axs[:2], label="saturation of the surface (-)")
error = surface["50 m"] - surface["5 m"]
limit = np.abs(error).max()
image = axs[2].scatter(nodes.x, nodes.y, c=error, s=5, cmap="RdBu", vmin=-limit, vmax=limit)
axs[2].set_title("50 m minus 5 m")
fig.colorbar(image, ax=axs[2], label="difference (-)")
for ax in axs:
    ax.set(xlabel="x (m)", aspect="equal")
axs[0].set_ylabel("y (m)")
plt.show()

#%%
# Compared with the fine map
# --------------------------
# The coarse maps keep the mean ET of the catchment, so the water balance is right. They lose the contrast
# between the trees and the grass, and the soil dries in the wrong places.

lost = {name: -simu.read_outputs("mbeconv")["CUM.DSTORE"].iloc[-1] for name, simu in runs.items()}
table = pd.DataFrame({
    "mean ET (mm/day)": {name: values.mean() for name, values in et.items()},
    "typical error at a node (mm/day)": {name: np.sqrt(np.mean((v - et["5 m"]) ** 2)) for name, v in et.items()},
    "correlation with 5 m": {name: np.corrcoef(v, et["5 m"])[0, 1] for name, v in et.items()},
    "lost by the soil (m3)": lost,
}).reindex(list(maps))
print(table.round(2).to_string())
print(f"saturation of the surface, correlation between the runs: "
      f"{np.corrcoef(surface['5 m'], surface['50 m'])[0, 1]:.2f}")

#%%
# Checks
# ------
# The runs must reach their end. The coarse maps must keep the mean ET and the lost water within 5 %, and the
# error at the nodes must grow with the size of the cells.

for name, simu in runs.items():
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], times[-1]), f"{name}: stopped early"
assert np.allclose(table["mean ET (mm/day)"], table["mean ET (mm/day)"].iloc[0], rtol=0.05)
assert np.isclose(lost["50 m"], lost["5 m"], rtol=0.05)
assert table["typical error at a node (mm/day)"].is_monotonic_increasing
assert table["typical error at a node (mm/day)"].iloc[1] > 0
