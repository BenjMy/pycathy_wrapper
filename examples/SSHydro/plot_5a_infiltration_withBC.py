"""
Boundary conditions: closed box, and water from below
=====================================================

Water can enter or leave the model through its sides and its bottom. This example runs the same rain on
a flat plot with two boundary conditions:

- **closed**: no water crosses the sides and the bottom;
- **flux from below**: water enters through the bottom, as from an aquifer under pressure.

**Reference:** the volumes that are imposed. The soil must store the rain in the first run, and the rain
plus the flux from below in the second.

*Estimated time to run the example: 2 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv

from pyCATHY import cathy_tools
from pyCATHY.plotters import cathy_plots as cplt

#%%
# The mesh
# --------
# The plot is flat, 10 x 10 m and 10 m deep, with thin layers near the surface.

NSTR, DEPTH = 15, 10.0
bottoms = np.geomspace(0.1, DEPTH, NSTR)
zratio = np.diff(bottoms, prepend=0) / DEPTH
dem = np.ones((20, 20))
dem[-1, -1] -= 1e-3  # the preprocessor needs a lowest point, for the outlet

RAIN, T_RAIN, T_END = 5.5e-6, 12e3, 18e3  # m/s, s, s
times = [0, T_RAIN, T_END]


def new_project(name):
    """Project with the mesh, the rain, the start, and closed boundaries."""
    simu = cathy_tools.CATHY(dirName="./", prj_name=name)
    simu.update_prepo_inputs(DEM=dem, nstr=NSTR, zratio=list(zratio), base=DEPTH)
    simu.create_mesh_vtk()
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-15)
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[float(t) for t in range(2000, 18001, 2000)], VTKF=0, DELTAT=10, DTMAX=600)
    return simu


#%%
# Closed box
# ----------
# ``no_flow=True`` closes the sides and the bottom.

closed = new_project("bc_noflow")
closed.show_input("atmbc")
closed.show_bc(time=0)

#%%
# Water from below
# ----------------
# ``update_nansfneubc`` imposes a flux at nodes. The mesh nodes are ordered by level, so the bottom ones are
# the last. The flux of a node is a volume per second (m3/s): the flux per area times the area around the
# node.

FLUX = 2e-6  # m/s
below = new_project("bc_flux_from_below")
n_surface, n_nodes = int(below.grid3d["nnod"]), int(below.grid3d["nnod3"])
bottom_nodes = np.arange(n_nodes - n_surface, n_nodes)
x, y, _ = np.asarray(below.grid3d["mesh3d_nodes"])[bottom_nodes].T
inside = (x > 0) & (x < 10) & (y > 0) & (y < 10)
flux = FLUX * 0.25  # m3/s, for the 0.25 m2 around a node
below.update_nansfneubc(time=times, nodes=bottom_nodes[inside], flux=flux)
below.show_bc(time=0)
cplt.plot_mesh_bounds("nansfneubc", below.mesh_bound_cond_df, time=0)

#%%
# Run
# ---

runs = {"closed": closed, "flux from below": below}
for simu in runs.values():
    simu.run_processor(IPRT1=2, TRAFLAG=0)

#%%
# Saturation at three nodes
# -------------------------

points = {"surface": [5, 5, 1], "1.4 m deep": [5, 5, -0.4], "bottom": [5, 5, -9]}
nodes = {name: closed.find_nearest_node(xyz) for name, xyz in points.items()}

pl = pv.Plotter()
pl.add_mesh(closed.mesh_pv_attributes, style="wireframe", opacity=0.1, color="k")
for name, color in zip(nodes, ("orange", "green", "blue")):
    pl.add_points(np.asarray(nodes[name][1][0]), color=color, label=name, point_size=20)
pl.add_legend()
pl.view_xz()
pl.show()

saturation = {name: simu.read_outputs("sw")[0] for name, simu in runs.items()}
fig, axs = plt.subplots(1, 2, figsize=(10, 3.5), sharey=True, layout="constrained")
for ax, (name, table) in zip(axs, saturation.items()):
    for point, color in zip(nodes, ("orange", "green", "blue")):
        ax.plot(table.index / 3600, table.iloc[:, int(nodes[point][0][0])], color=color, label=point)
    ax.set(title=name, xlabel="time (h)")
axs[0].set_ylabel("saturation (-)")
axs[0].legend()
plt.show()

#%%
# Stored water against the imposed volumes
# ----------------------------------------
# The stored volume comes from the saturation, the porosity and the volume of the mesh elements.

mesh = closed.mesh_pv_attributes
volume = np.abs(mesh.compute_cell_sizes()["Volume"])
tetrahedra = mesh.cells.reshape(-1, 5)[:, 1:]
porosity = float(closed.read_inputs("soil")[0]["POROS"].iloc[0])

fig, ax = plt.subplots()
final = {}
for (name, table), color in zip(saturation.items(), ("tab:blue", "tab:orange")):
    t = table.index.to_numpy()
    stored = porosity * table.to_numpy()[:, tetrahedra].mean(axis=2) @ volume
    imposed = 100 * RAIN * np.minimum(t, T_RAIN)
    if name == "flux from below":
        imposed = imposed + flux * inside.sum() * t
    ax.plot(t / 3600, imposed, "--", color=color, label=f"{name}: imposed")
    ax.plot(t / 3600, stored - stored[0], "o", color=color, label=f"{name}: stored")
    final[name] = {"imposed (m3)": imposed[-1], "stored (m3)": stored[-1] - stored[0]}
ax.set(xlabel="time (h)", ylabel="water (m3)")
ax.legend()
plt.show()

final = pd.DataFrame(final).T
print(final.round(2).to_string())

#%%
# Checks
# ------
# The runs must reach their end, and the soil must store the imposed volume, within 3 %.

for name, simu in runs.items():
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: stopped early"
assert np.allclose(final["stored (m3)"], final["imposed (m3)"], rtol=0.03)
