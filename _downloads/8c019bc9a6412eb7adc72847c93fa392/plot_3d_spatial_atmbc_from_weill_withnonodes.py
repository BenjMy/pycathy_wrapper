"""
Evaporation on a catchment with no-data cells
=============================================

A real catchment is not a rectangle. The cells outside of it have the value -9999 in the DEM, and CATHY
builds no mesh there. The atmospheric boundary condition then needs one value per node *that exists*.

This example cuts two corners out of a flat plot, and gives the rest an evaporation that increases from
north to south.

**Reference:** the volume of evaporation computed by hand over the valid cells.

*Estimated time to run the example: 1 min*
"""
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

from pyCATHY import cathy_tools
from pyCATHY.importers.cathy_outputs import read_hgatmsf
from pyCATHY.plotters import cathy_plots as cplt

#%%
# A DEM with no-data cells
# ------------------------

NODATA = -9999
simu = cathy_tools.CATHY(dirName="./", prj_name="atmbc_spatially_from_weill_withnodata")
dem = np.ones((20, 20))
dem[-1, -1] -= 1e-3  # the preprocessor needs a lowest point, for the outlet
dem[10:20, 0:10] = NODATA
dem[0:3, 15:20] = NODATA

simu.update_prepo_inputs(dem)
simu.show_input("dem")
simu.create_mesh_vtk()

#%%
# Evaporation at the nodes
# ------------------------
# The surface nodes come first in the mesh. Their coordinates give the value of each one, so there is no
# need to work out which nodes are missing. Evaporation is negative.

n_surface = int(simu.grid3d["nnod"])
x, y, _ = np.asarray(simu.grid3d["mesh3d_nodes"])[:n_surface].T
evaporation = -2e-7 * (1 + 0.5 * (10 - y) / 10)  # m/s

print(f"{n_surface} surface nodes, instead of {21 * 21} without no-data")
fig, ax = plt.subplots()
points = ax.scatter(x, y, c=evaporation * 1000 * 86400)
ax.set(xlabel="x (m)", ylabel="y (m)", aspect="equal")
fig.colorbar(points, label="atmospheric flux (mm/day)")
plt.show()

#%%
# Run
# ---
# ``IETO=1`` keeps each value constant until the next time.

T_END = 2 * 86400  # s
times = [0, T_END]
simu.update_atmbc(HSPATM=0, IETO=1, time=times, netValue=[evaporation, evaporation])
for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
    update_bc(time=times, no_flow=True)
simu.update_parm(TIMPRTi=[T_END / 2, T_END], VTKF=2)
simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=600, DELTAT=5, TRAFLAG=0)

pl = pv.Plotter()
cplt.show_vtk(unit="pressure", timeStep=2, ax=pl,
              path=f"{simu.workdir}/{simu.project_name}/vtk/")
pl.show()

#%%
# Compared with a calculation by hand
# -----------------------------------
# Every valid cell has an area of 0.25 m2, and gives a quarter of it to each of its corners. CATHY writes
# the flux that it applied over the surface in ``hgatmsf``.

row, col = np.nonzero(dem != NODATA)
node = {(round(a, 3), round(b, 3)): i for i, (a, b) in enumerate(zip(x, y))}
area = np.zeros(n_surface)
for i, j in zip(row, col):
    for dx in (0, 0.5):
        for dy in (0, 0.5):
            area[node[round(0.5 * j + dx, 3), round(9.5 - 0.5 * i + dy, 3)]] += 0.25 / 4

by_hand = (evaporation * area).sum()  # m3/s
fluxes = read_hgatmsf(f"{simu.workdir}/{simu.project_name}/output/hgatmsf")
print(f"valid area: {area.sum():.1f} m2 of 100 m2")
print(f"potential evaporation by hand:   {by_hand:.4e} m3/s")
print(f"potential evaporation in CATHY:  {fluxes['POT. FLUX'].iloc[-1]:.4e} m3/s")

fig, ax = plt.subplots()
ax.plot(fluxes["TIME"] / 3600, fluxes["POT. FLUX"], label="CATHY, potential")
ax.plot(fluxes["TIME"] / 3600, fluxes["ACT. FLUX"], label="CATHY, actual")
ax.axhline(by_hand, color="k", ls="--", label="by hand, potential")
ax.set(xlabel="time (h)", ylabel="flux over the surface (m3/s)")
ax.legend()
plt.show()

#%%
# Checks
# ------
# The run must reach its end, no node may lie outside of the valid cells, and CATHY must apply the
# evaporation computed by hand.

assert np.isclose(fluxes["TIME"].iloc[-1], T_END, rtol=1e-3), "the run stopped early"
assert (area > 0).all(), "some nodes belong to no valid cell"
assert np.isclose(fluxes["POT. FLUX"].iloc[-1], by_hand, rtol=0.01)
