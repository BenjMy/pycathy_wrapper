"""
Changing the mesh: layers, resolution, extent and coordinates
=============================================================

pyCATHY builds the 3D mesh from a digital elevation model (DEM) and a list of layers. This example
changes both, checks every mesh, and ends with the question that matters: how many layers does an
infiltration run need?

**Reference:** the same rain on a mesh with 40 thin layers.

The hillslope is the one of Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001.

*Estimated time to run the example: 2 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_inputs as in_CT

#%%
# The DEM of the project
# ----------------------
# A new project comes with the DEM of the hillslope: 20 x 20 cells of 0.5 m.

simu = cathy_tools.CATHY(dirName="./", prj_name="meshing_from_weill")
project = os.path.join(simu.workdir, simu.project_name)
dem, _ = in_CT.read_dem(os.path.join(project, "prepro/dem"),
                        os.path.join(project, "prepro/dtm_13.val"))

fig, ax = plt.subplots()
image = ax.imshow(dem)
ax.set(xlabel="column", ylabel="row (the first one is the north)")
fig.colorbar(image, label="elevation (m)")
plt.show()

#%%
# Building a mesh
# ---------------
# ``update_prepo_inputs`` writes the DEM and the layers, and ``create_mesh_vtk`` builds the mesh.
# ``zratio`` gives the thickness of every layer, as a fraction of the total depth ``base``.


def build_mesh(simu, dem, nstr=5, zratio=None, base=3.0, **options):
    """Mesh of the DEM, as a PyVista object."""
    zratio = [1 / nstr] * nstr if zratio is None else list(zratio)
    simu.update_prepo_inputs(DEM=dem, nstr=nstr, zratio=zratio, base=base, **options)
    simu.update_veg_map()  # one vegetation class, over the new DEM
    simu.update_soil()  # the soil file has one row per layer
    simu.update_parm(TRAFLAG=0)  # no solutes: their input file is only written for 15 layers
    simu.create_mesh_vtk()
    return simu.mesh_pv_attributes


surface_refined = np.geomspace(0.1, 1, 15)
surface_refined /= surface_refined.sum()
half = dem[:10]

meshes = {
    "5 equal layers": build_mesh(simu, dem),
    "15 layers, thinner at the surface": build_mesh(simu, dem, nstr=15, zratio=surface_refined),
    "10 m deep": build_mesh(simu, dem, base=10.0),
    "cells of 2 m": build_mesh(simu, dem, delta_x=2, delta_y=2),
    "northern half": build_mesh(simu, half, delta_x=0.5, delta_y=0.5),
    "other coordinates": build_mesh(simu, half, xllcorner=1e4, yllcorner=4e3),
    "flipped north-south": build_mesh(simu, np.flipud(half), xllcorner=1e4, yllcorner=4e3),
}

for name, mesh in meshes.items():
    mesh.plot(show_edges=True, show_bounds=True, text=name)

#%%
# Size of every mesh
# ------------------



def volume(mesh):
    return np.abs(mesh.compute_cell_sizes()["Volume"]).sum()


sizes = pd.DataFrame({
    name: {
        "nodes": mesh.n_points,
        "x (m)": f"{mesh.bounds[0]:g} to {mesh.bounds[1]:g}",
        "y (m)": f"{mesh.bounds[2]:g} to {mesh.bounds[3]:g}",
        "volume (m3)": round(volume(mesh), 1),
    } for name, mesh in meshes.items()
}).T
print(sizes.to_string())

#%%
# How many layers does infiltration need?
# ---------------------------------------
# The same rain falls on a dry soil, 1.5 m deep. Only the layers change. The saturation changes fast near
# the surface, where the water enters.

DEPTH, RAIN, T_END = 1.5, 2e-6, 6 * 3600  # m, m/s, s


def run(name, zratio):
    """Depth of the nodes (m) and saturation at the end, below the middle of the hillslope."""
    nstr = len(zratio)
    simu = cathy_tools.CATHY(dirName="./", prj_name=f"infiltration_{len(zratio)}_layers_{name[-7:]}")
    build_mesh(simu, dem, nstr=nstr, zratio=zratio, base=DEPTH)
    simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-5.0)
    simu.update_atmbc(HSPATM=1, IETO=1, time=[0, T_END], netValue=[RAIN, RAIN])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=[0, T_END], no_flow=True)
    simu.update_parm(TIMPRTi=[T_END / 2, T_END], VTKF=0, DELTAT=10, DTMAX=600)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), "the run stopped early"
    saturation = simu.read_outputs("sw")[0].to_numpy()[-1].reshape(nstr + 1, 21, 21)
    return DEPTH * np.append(0, np.cumsum(zratio)), saturation[:, 10, 10]


refined = np.geomspace(0.1, 1, 10)
layers = {
    "40 layers (reference)": np.full(40, 1 / 40),
    "4 equal layers": np.full(4, 1 / 4),
    "10 equal layers": np.full(10, 1 / 10),
    "10 layers, thinner at the surface": refined / refined.sum(),
}
profiles = {name: run(name, zratio) for name, zratio in layers.items()}

fig, ax = plt.subplots(figsize=(6, 5))
for name, (depth, saturation) in profiles.items():
    reference = "reference" in name
    ax.plot(saturation, depth, "k-" if reference else "o--", label=name, zorder=3 if reference else 2)
ax.set(xlabel="saturation (-)", ylabel="depth (m)")
ax.invert_yaxis()
ax.legend()
plt.show()

#%%
# The error is the mean difference with the reference over the soil depth.

z = np.linspace(0, DEPTH, 301)
reference = np.interp(z, *profiles["40 layers (reference)"])
error = pd.Series({
    name: np.abs(np.interp(z, *profile) - reference).mean() for name, profile in profiles.items()
}, name="mean error on the saturation (-)")
print(error.round(4).to_string())

#%%
# Checks
# ------
# Every mesh must have the size that was asked for, and a finer mesh must be closer to the reference.

expected = {"10 m deep": 1000, "cells of 2 m": 4800, "northern half": 150}
for name, mesh in meshes.items():
    assert np.isclose(volume(mesh), expected.get(name, 150 if "other" in name or "flipped" in name else 300),
                      rtol=1e-3), name
assert np.allclose(meshes["other coordinates"].bounds[:4], [1e4, 1e4 + 10, 4e3, 4e3 + 5])
assert error["10 equal layers"] < error["4 equal layers"]
assert error["10 layers, thinner at the surface"] < error["4 equal layers"]
