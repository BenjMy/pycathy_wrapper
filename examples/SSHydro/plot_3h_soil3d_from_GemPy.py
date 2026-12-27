"""
3D soil from boreholes, with GemPy
==================================

GemPy builds a 3D geological model from a few contacts between units. This example turns such a model
into a soil for CATHY with :meth:`~pyCATHY.soil3d.SoilModel.from_gempy`: GemPy gives the unit at the
centre of every CATHY cell, so nothing is interpolated twice.

**Reference:** the geology is synthetic, so the true unit of every cell is known. GemPy is compared
with a simpler choice, where each cell takes the unit of the nearest borehole.

This example needs ``pip install gempy`` (version 3 or later).

*Estimated time to run the example: 15 s*
"""
import os

import gempy as gp
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_inputs as in_CT
from pyCATHY.soil3d import SoilModel
from pyCATHY.soil_sources import boreholes_to_points

#%%
# The project
# -----------
# The hillslope is 10 x 10 m and 3 m deep, with 15 layers.

simu = cathy_tools.CATHY(dirName="./", prj_name="soil_gempy")
project = os.path.join(simu.workdir, simu.project_name)
dem, _ = in_CT.read_dem(os.path.join(project, "prepro/dem"),
                        os.path.join(project, "prepro/dtm_13.val"))
simu.update_prepo_inputs(DEM=dem, nstr=15, zratio=[1 / 15] * 15, base=3.0)
simu.create_mesh_vtk()

#%%
# The true geology
# ----------------
# A loam covers a clay, which lies on a sand. Both contacts are inclined and slightly folded. They are
# elevations, not depths: the layers do not follow the surface.

grid = SoilModel(simu)  # used for its coordinates
x_map, y_map = np.meshgrid(grid.x, grid.y)
ZTOP = grid.surface.mean()


def top_of_clay(x, y):
    return ZTOP - 0.9 - 0.08 * (x - 5) + 0.15 * np.sin(y / 2)


def top_of_sand(x, y):
    return top_of_clay(x, y) - 0.8 - 0.04 * (y - 5)


def true_unit(x, y, z):
    return np.where(z > top_of_clay(x, y), "loam", np.where(z > top_of_sand(x, y), "clay", "sand"))


#%%
# Nine boreholes cross the two contacts.

wells = pd.DataFrame([(x, y) for x in (1.25, 5.25, 8.75) for y in (1.25, 4.75, 8.75)], columns=["x", "y"])
wells["clay"] = top_of_clay(wells.x, wells.y)
wells["sand"] = top_of_sand(wells.x, wells.y)

#%%
# The GemPy model
# ---------------
# In GemPy, each surface is the bottom of its element, and the last unit is called ``basement``. The
# contacts are added as points, with one orientation (here horizontal) per surface.

model = gp.create_geomodel(
    project_name="hillslope", extent=[0, 10, 0, 10, ZTOP - 4, ZTOP + 1], resolution=[10, 10, 10],
    structural_frame=gp.data.StructuralFrame.initialize_default_structure(),
)
frame = model.structural_frame
frame.structural_groups[0].elements[0].name = "loam"
frame.structural_groups[0].append_element(gp.data.StructuralElement(
    name="clay", color=next(frame.color_generator),
    surface_points=gp.data.SurfacePointsTable.initialize_empty(),
    orientations=gp.data.OrientationsTable.initialize_empty(),
))
for unit, contact in (("loam", "clay"), ("clay", "sand")):  # bottom of the loam = top of the clay
    gp.add_surface_points(model, x=wells.x.tolist(), y=wells.y.tolist(), z=wells[contact].tolist(),
                          elements_names=[unit] * len(wells))
    gp.add_orientations(model, x=[5.25], y=[4.75], z=[wells[contact][4]], elements_names=[unit],
                        pole_vector=[[0, 0, 1]])

soil = SoilModel.from_gempy(simu, model)
print(soil)

#%%
# The simple choice, for comparison
# ---------------------------------
# The same boreholes, read as logs. ``depth`` starts at the surface.

column = [np.argmin(np.abs(grid.x - x)) for x in wells.x]
row = [np.argmin(np.abs(grid.y - y)) for y in wells.y]
ground = grid.surface[row, column]
logs = []
for level, well in zip(ground, wells.itertuples()):
    limits = [0, level - well.clay, level - well.sand, 3.0]
    for unit, top, bottom in zip(("loam", "clay", "sand"), limits, limits[1:]):
        logs.append((well.x, well.y, top, bottom, unit))
logs = pd.DataFrame(logs, columns=["x", "y", "top", "bottom", "unit"])
nearest = SoilModel.from_points(simu, boreholes_to_points(logs))

#%%
# Comparison
# ----------

truth = true_unit(x_map, y_map, grid.z)


def unit_names(soil):
    names = np.array([{"basement": "sand"}.get(u, u) for u in soil.units])
    return names[soil.unit_index]


right = pd.Series({
    "GemPy": 100 * (unit_names(soil) == truth).mean(),
    "nearest borehole": 100 * (unit_names(nearest) == truth).mean(),
}, name="cells with the right unit (%)")
print(right.round(1).to_string())

colours = {"loam": 0, "clay": 1, "sand": 2}
fig, axs = plt.subplots(1, 3, figsize=(12, 3.5), sharex=True, sharey=True, layout="constrained")
middle = 10
x_section = np.broadcast_to(grid.x, grid.z[:, middle].shape)
for ax, (title, units) in zip(axs, {"true geology": truth, "GemPy": unit_names(soil),
                                    "nearest borehole": unit_names(nearest)}.items()):
    section = np.vectorize(colours.get)(units[:, middle])
    image = ax.pcolormesh(x_section, grid.z[:, middle], section, cmap=plt.get_cmap("YlOrBr", 3),
                          vmin=-0.5, vmax=2.5, shading="nearest")
    ax.set(title=title, xlabel="x (m)")
axs[0].set_ylabel("elevation (m)")
fig.colorbar(image, ax=axs, ticks=[0, 1, 2]).ax.set_yticklabels(list(colours))
plt.show()

#%%
# Give the soil to CATHY
# ----------------------
# The units keep the names of the GemPy model, and their properties are given by name.

other = dict(ELSTOR=1e-5, POROS=0.41, VGNCELL=1.9, VGRMCCELL=0.065, VGPSATCELL=0.133)
soil.set_properties({
    "loam": dict(Ks=5e-6, **other), "clay": dict(Ks=2e-9, **other), "basement": dict(Ks=2e-5, **other),
})
simu.update_soil(soil=soil)
print(f"{simu.dem_parameters['nzone']} zones for {soil}")

#%%
# Checks
# ------
# GemPy must find the unit of at least 95 % of the cells, and do better than the nearest borehole.
# ``update_soil`` has already checked that the files give back the soil in every cell.

assert right["GemPy"] > 95
assert right["GemPy"] > right["nearest borehole"]
