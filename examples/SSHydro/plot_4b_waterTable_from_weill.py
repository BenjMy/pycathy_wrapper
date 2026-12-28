"""
Map the water table
===================

The water table is the depth where the pressure head is zero. This example computes it at every surface
node from the pressure head, and draws its map.

**Reference:** the water table that CATHY computes itself. CATHY writes it in the file ``wtdepth``, but only
for a few nodes chosen before the run.

The hillslope is the one of Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001.

*Estimated time to run the example: 1 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np

from pyCATHY import cathy_tools

#%%
# Run
# ---
# The water table starts 1 m below the surface, in a soil 3 m deep. It then moves downslope during 5 days
# without rain. ``NODVP`` gives the numbers of the nodes where CATHY writes the water table: here five
# nodes along the slope, numbered from 1.

NSTR, DEPTH = 15, 3.0
T_END = 5 * 86400  # s
chosen = np.array([45, 133, 221, 309, 397])

simu = cathy_tools.CATHY(dirName="./", prj_name="outputs_water_table")
simu.update_prepo_inputs(nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
simu.create_mesh_vtk()
simu.update_ic(INDP=4, WTPOSITION=1.0)
times = [0, T_END]
simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[0, 0])
for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
    update_bc(time=times, no_flow=True)
output_times = [float(day * 86400) for day in range(1, 6)]
simu.update_parm(TIMPRTi=output_times, VTKF=0, NUMVP=len(chosen), NODVP=chosen.tolist())
simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=1800, DELTAT=60, TRAFLAG=0)

#%%
# Water table from the pressure head
# ----------------------------------
# The nodes are ordered by level, from the surface to the bottom. Going down from the surface, the water
# table is between the last node with a negative pressure and the first one with a positive pressure.


def water_table_depth(pressure, depth):
    """Depth of the water table (m) at every surface node.

    pressure has the shape (levels, surface nodes). The depth is 0 where the surface is saturated, and
    NaN where the whole column is unsaturated.
    """
    saturated = pressure >= 0
    first = saturated.argmax(axis=0)
    above = np.maximum(first - 1, 0)
    column = np.arange(pressure.shape[1])
    p_above, p_first = pressure[above, column], pressure[first, column]
    with np.errstate(divide="ignore", invalid="ignore"):
        fraction = np.where(first > 0, -p_above / (p_first - p_above), 0)
    result = depth[above] + fraction * (depth[first] - depth[above])
    return np.where(saturated.any(axis=0), result, np.nan)


pressure = simu.read_outputs("psi")
level_depth = np.linspace(0, DEPTH, NSTR + 1)
water_table = np.array([water_table_depth(p.reshape(NSTR + 1, -1), level_depth)
                        for p in pressure.to_numpy()])  # shape (times, surface nodes)

n_surface = int(simu.grid3d["nnod"])
x, y, z = np.asarray(simu.grid3d["mesh3d_nodes"])[:n_surface].T
fig, axs = plt.subplots(1, 2, figsize=(9, 3.8), sharey=True, layout="constrained")
for ax, step in zip(axs, (1, -1)):
    image = ax.tripcolor(x, y, water_table[step], shading="gouraud", cmap="viridis_r",
                         vmin=np.nanmin(water_table[1:]), vmax=np.nanmax(water_table[1:]))
    ax.plot(x[chosen - 1], y[chosen - 1], "k.")
    ax.set(title=f"after {pressure.index[step] / 86400:.0f} day(s)", xlabel="x (m)", aspect="equal")
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="depth of the water table (m)")
plt.show()

#%%
# Compared with CATHY
# -------------------
# ``wtdepth`` has one column for the time and one per chosen node. Despite its name, it holds the elevation
# of the water table. The depth is the elevation of the surface minus this value.

cathy = np.loadtxt(os.path.join(simu.workdir, simu.project_name, "output/wtdepth"))
cathy_depth = z[chosen - 1] - cathy[:, 1:]

fig, ax = plt.subplots()
for i, node in enumerate(chosen):
    line, = ax.plot(cathy[:, 0] / 86400, cathy_depth[:, i], label=f"node {node}")
    ax.plot(pressure.index[1:] / 86400, water_table[1:, node - 1], "o", color=line.get_color())
ax.set(xlabel="time (days)", ylabel="depth of the water table (m)")
ax.invert_yaxis()
ax.legend(title="lines: CATHY, dots: from the pressure")
plt.show()

#%%
# Checks
# ------
# The run must reach its end, and the two water tables must agree within a quarter of a layer (5 cm).

assert np.isclose(cathy[-1, 0], T_END), "the run stopped early"
at_outputs = np.array([np.interp(pressure.index[1:], cathy[:, 0], c) for c in cathy_depth.T]).T
difference = np.abs(water_table[1:][:, chosen - 1] - at_outputs)
print(f"largest difference: {1000 * difference.max():.1f} mm")
assert difference.max() < 0.05
