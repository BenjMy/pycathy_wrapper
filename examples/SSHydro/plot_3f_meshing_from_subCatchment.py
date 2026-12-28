"""
Mesh of a real catchment, from a raster file
============================================

This example reads the DEM of a small catchment from a raster file, builds the mesh, and runs a rainy
day on it. ``rioxarray`` reads most raster formats, such as GeoTIFF or the ``.adf`` files used here.

**Reference:** the original DEM. The surface of the mesh must follow it, and only cover its valid cells.

*Estimated time to run the example: 2 min*
"""
import matplotlib.pyplot as plt
import numpy as np
import rioxarray

from pyCATHY import cathy_tools

#%%
# Read the raster
# ---------------
# The raster is larger than the catchment. The empty rows and columns around it are left out, and the
# cells outside of the catchment get the value -9999.

NODATA, CELL = -9999, 5.0  # -, m
raster = rioxarray.open_rasterio("../../data/dtmplot1/", masked=True).isel(band=0)
raster = raster.dropna("x", how="all").dropna("y", how="all")
dem = np.where(np.isnan(raster), NODATA, raster)
valid = dem != NODATA
print(f"{dem.shape[0]} x {dem.shape[1]} cells, {valid.sum()} in the catchment")

#%%
# Build the mesh
# --------------
# ``ivert=1`` makes every layer follow the surface while the bottom stays flat.

simu = cathy_tools.CATHY(dirName="./", prj_name="meshing_from_subcachment")
simu.update_prepo_inputs(DEM=dem, delta_x=CELL, delta_y=CELL, ivert=1)
simu.create_mesh_vtk()

fig, ax = plt.subplots(subplot_kw={"projection": "3d"})
simu.show_input(prop="dem", ax=ax)
plt.show()

#%%
# Compared with the DEM
# ---------------------
# The DEM has one elevation per cell, and the mesh has nodes at the corners of the cells. The mean of the
# four corners is compared with the elevation of the cell.

n_surface = int(simu.grid3d["nnod"])
x, y, z = np.asarray(simu.grid3d["mesh3d_nodes"])[:n_surface].T
corner_row = np.rint((y.max() - y) / CELL).astype(int)
corner_col = np.rint((x - x.min()) / CELL).astype(int)
corners = np.full((dem.shape[0] + 1, dem.shape[1] + 1), np.nan)
corners[corner_row, corner_col] = z
surface = (corners[1:, 1:] + corners[1:, :-1] + corners[:-1, 1:] + corners[:-1, :-1]) / 4
difference = np.where(valid, surface - dem, np.nan)
relief = dem[valid].max() - dem[valid].min()
print(f"mesh minus DEM: mean {np.nanmean(difference):.3f} m, largest {np.nanmax(np.abs(difference)):.2f} m, "
      f"for a relief of {relief:.1f} m")

fig, axs = plt.subplots(1, 3, figsize=(13, 4), sharex=True, sharey=True, layout="constrained")
elevation = dict(vmin=dem[valid].min(), vmax=dem[valid].max(), cmap="terrain")
image = axs[0].imshow(np.where(valid, dem, np.nan), **elevation)
axs[1].imshow(np.where(valid, surface, np.nan), **elevation)
fig.colorbar(image, ax=axs[:2], label="elevation (m)")
limit = np.nanmax(np.abs(difference))
image = axs[2].imshow(difference, cmap="RdBu", vmin=-limit, vmax=limit)
fig.colorbar(image, ax=axs[2], label="difference (m)")
for ax, title in zip(axs, ("DEM", "surface of the mesh", "mesh minus DEM")):
    ax.set_title(title)
plt.show()

#%%
# A rainy day
# -----------
# A short run shows that the mesh works. The soil is sandy and starts dry, so it takes in all the rain.

RAIN, T_END = 1e-7, 86400  # m/s, s
soil = simu.set_SOIL_defaults(SPP_map_default=True)
soil[["PERMX", "PERMY", "PERMZ"]] = 6.88e-4
simu.update_veg_map()
simu.update_soil(SPP_map=soil)
simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-5.0)
times = [0, T_END]
simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, RAIN])
for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
    update_bc(time=times, no_flow=True)
simu.update_parm(TIMPRTi=[T_END / 2, T_END], VTKF=0)
simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=3600, DELTAT=60, TRAFLAG=0)

balance = simu.read_outputs("mbeconv")
rain = RAIN * T_END * valid.sum() * CELL**2
gained = balance["CUM.DSTORE"].iloc[-1]
print(f"rain {rain:.1f} m3, gained by the soil {gained:.1f} m3")

#%%
# Checks
# ------
# The mesh must cover the catchment and nothing else, stay close to the DEM, and keep the rain.

assert np.isfinite(surface[valid]).all(), "some cells of the catchment have no mesh"
assert np.isfinite(corners).sum() == n_surface
assert abs(np.nanmean(difference)) < 0.01 * relief
assert np.isclose(balance["TIME"].iloc[-1], T_END), "the run stopped early"
assert np.isclose(gained, rain, rtol=0.03)
