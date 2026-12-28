"""
Evapotranspiration from a satellite map
=======================================

Satellites give maps of evapotranspiration (ET), as a grid of cells with one value per day. This example
puts such a map on the surface nodes of a small catchment, and runs CATHY with it.

The map is synthetic: a wood in the south evaporates more than the grass around it, and the ET changes
from day to day. A real map read with ``rioxarray`` or ``xarray`` is used in the same way.

**Reference:** the map itself. The water that CATHY takes from the catchment must be the ET of the map,
added up over the cells of the catchment.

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
# Mesh of the catchment
# ---------------------
# See the example on the mesh of a real catchment for these steps.

NODATA, CELL, DAY = -9999, 5.0, 86400  # -, m, s
raster = rioxarray.open_rasterio("../../data/dtmplot1/", masked=True).isel(band=0)
raster = raster.dropna("x", how="all").dropna("y", how="all")
dem = np.where(np.isnan(raster), NODATA, raster)
inside = dem != NODATA

simu = cathy_tools.CATHY(dirName="./", prj_name="mapping_atmbc_from_EO_dataset")
simu.update_prepo_inputs(DEM=dem, delta_x=CELL, delta_y=CELL, ivert=1)
simu.create_mesh_vtk()

#%%
# The ET map
# ----------
# A regular grid, with the dimensions time, y and x. Its first row is the south, like the mesh coordinates.
# The first row of the DEM is the north, so the mask of the catchment is turned over.

N_DAYS = 5
rows, cols = dem.shape
x = (np.arange(cols) + 0.5) * CELL
y = (np.arange(rows) + 0.5) * CELL
wood = (x[None, :] > 150) & (y[:, None] < 100)
daily = np.array([1.0, 1.2, 0.6, 0.9, 1.1])  # change from day to day
et_map = xr.Dataset(
    {"ET": (("time", "y", "x"), daily[:, None, None] * np.where(wood, 5.0, 2.5))},  # mm/day
    coords={"time": pd.date_range("2026-06-01", periods=N_DAYS), "y": y, "x": x},
)
catchment = xr.DataArray(inside[::-1], coords={"y": y, "x": x}, dims=("y", "x"))

#%%
# From the map to the nodes
# -------------------------
# ``map_grid_to_mesh`` gives every node the value of the nearest cell. The surface nodes are the first ones.

n_surface = int(simu.grid3d["nnod"])
nodes = mt.build_mesh_dataset(simu).isel(node=slice(0, n_surface))
et_nodes = mt.map_grid_to_mesh(et_map, nodes, variables=["ET"])["ET"]

fig, axs = plt.subplots(1, 2, figsize=(11, 4), sharex=True, sharey=True, layout="constrained")
limits = dict(vmin=0, vmax=5)
axs[0].pcolormesh(x, y, et_map["ET"][0].where(catchment), **limits)
image = axs[1].scatter(nodes.x, nodes.y, c=et_nodes[0], s=6, **limits)
for ax, title in zip(axs, ("map", "surface nodes")):
    ax.set(title=title, xlabel="x (m)", aspect="equal")
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="ET on the first day (mm/day)")
plt.show()

#%%
# Run
# ---
# ET leaves the soil, so it is negative, in m/s. ``HSPATM=0`` says that there is one value per node, and
# ``IETO=1`` keeps each value until the next time. The last value is repeated to close the last day.
# The soil starts wet, with a pressure head of -1 m, so the plants find all the water they ask for. In a
# drier soil the ET would fall below the map.

times = [float(day * DAY) for day in range(N_DAYS + 1)]
flux = -et_nodes.values / 1000 / DAY
simu.update_atmbc(HSPATM=0, IETO=1, time=times, netValue=np.vstack([flux, flux[-1]]))
simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-1.0)
for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
    update_bc(time=times, no_flow=True)
simu.update_parm(TIMPRTi=times[1:], VTKF=0)
simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=3600, DELTAT=60, TRAFLAG=0)

#%%
# Compared with the map
# ---------------------
# The map gives the volume of water that leaves the catchment on each day. CATHY gives the change of the
# stored water in ``mbeconv``.

from_map = (et_map["ET"].where(catchment).sum(("x", "y")) / 1000 * CELL**2).cumsum()
balance = simu.read_outputs("mbeconv")
lost = -np.interp(times[1:], balance["TIME"], balance["CUM.DSTORE"])

table = pd.DataFrame({"ET of the map (m3)": from_map.values, "lost by the soil (m3)": lost},
                     index=pd.RangeIndex(1, N_DAYS + 1, name="day"))
print(table.round(1).to_string())

fig, ax = plt.subplots()
ax.plot(balance["TIME"] / DAY, -balance["CUM.DSTORE"], label="lost by the soil in CATHY")
ax.plot([0, *table.index], [0, *from_map.values], "ko", label="ET of the map")
ax.set(xlabel="time (days)", ylabel="water (m3)")
ax.legend()
plt.show()

#%%
# Checks
# ------
# The run must reach its end, and lose the ET of the map on every day, within 3 %.

assert np.isclose(balance["TIME"].iloc[-1], times[-1]), "the run stopped early"
assert np.allclose(lost, from_map, rtol=0.03)
