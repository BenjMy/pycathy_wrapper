"""
Plot the results, part 1: saturation and pressure head
======================================================

This example reads the two main outputs, the saturation (``sw``) and the pressure head (``psi``), and
follows them in time at two points of the mesh.

**Reference:** a second run that differs only by its start. One soil starts wet and the other dry, and
the same rain falls on both.

The hillslope is the one of Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001.

*Estimated time to run the example: 1 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

from pyCATHY import cathy_tools
from pyCATHY.plotters import cathy_plots as cplt

#%%
# Two runs
# --------
# The soil is 3 m deep. The water table starts at 0.5 m below the surface in one run, and at 2.5 m in the
# other.

RAIN, T_RAIN, T_END = 5e-7, 86400, 3 * 86400  # m/s, s, s


def run(name, water_table):
    simu = cathy_tools.CATHY(dirName="./", prj_name=name)
    simu.update_prepo_inputs(base=3.0)
    simu.create_mesh_vtk()
    simu.update_ic(INDP=4, WTPOSITION=water_table)
    times = [0, T_RAIN, T_END]
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[float(t) for t in range(21600, T_END + 1, 21600)], VTKF=2)
    simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=1800, DELTAT=60, TRAFLAG=0)
    return simu


runs = {"wet start": run("outputs_wet_start", 0.5), "dry start": run("outputs_dry_start", 2.5)}
simu = runs["wet start"]

#%%
# Read the results
# ----------------
# ``read_outputs`` gives tables with one row per time and one column per node.

saturation = {name: s.read_outputs("sw")[0] for name, s in runs.items()}
pressure = {name: s.read_outputs("psi") for name, s in runs.items()}
print(saturation["wet start"].iloc[:, :5])

#%%
# Choose two points
# -----------------
# ``find_nearest_node`` gives the number and the position of the nearest node.

mesh_nodes = np.asarray(simu.grid3d["mesh3d_nodes"])
top_z = mesh_nodes[(mesh_nodes[:, 0] == 5) & (mesh_nodes[:, 1] == 5), 2].max()
node_top, position_top = simu.find_nearest_node([5, 5, top_z])
node_deep, position_deep = simu.find_nearest_node([5, 5, top_z - 1.5])
points = {"surface": int(node_top[0]),
          f"{top_z - float(position_deep[0][2]):.1f} m deep": int(node_deep[0])}
print(points)

pl = pv.Plotter()
cplt.show_vtk(unit="pressure", timeStep=1, style="wireframe", opacity=0.1, ax=pl,
              path=os.path.join(simu.workdir, simu.project_name, "vtk"))
pl.add_points(np.vstack([position_top[0], position_deep[0]]), color="red", point_size=12)
pl.show()

#%%
# Wet against dry
# ---------------
# Solid lines are the wet start, and dashed lines the dry start.

fig, axs = plt.subplots(2, 1, figsize=(7, 6), sharex=True, layout="constrained")
for name, style in (("wet start", "-"), ("dry start", "--")):
    for (point, node), color in zip(points.items(), ("tab:blue", "tab:orange")):
        for ax, table in zip(axs, (saturation[name], pressure[name])):
            ax.plot(table.index / 86400, table.iloc[:, node], style, color=color, label=f"{point}, {name}")
axs[0].set_ylabel("saturation (-)")
axs[1].set_ylabel("pressure head (m)")
axs[1].set_xlabel("time (days)")
for ax in axs:
    ax.axvspan(0, T_RAIN / 86400, color="lightblue", alpha=0.3)
axs[0].legend()
plt.show()

#%%
# The blue band is the rain.
#
# Checks
# ------
# The runs must reach their end, the wet soil must stay wetter at both points, and a node must be
# saturated where its pressure head is positive.

for name, s in runs.items():
    assert np.isclose(s.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: stopped early"
    assert (saturation[name].to_numpy()[pressure[name].to_numpy() > 0] > 0.999).all(), name
for node in points.values():
    assert (saturation["wet start"].iloc[:, node] >= saturation["dry start"].iloc[:, node] - 1e-3).all()
