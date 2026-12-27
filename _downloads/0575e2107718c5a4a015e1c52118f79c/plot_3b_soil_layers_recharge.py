"""
Soil layering changes the recharge
==================================

A clay layer can stop the rain before it reaches the water table. A clay layer with a gap, or a
clay lens, sends it elsewhere. This example builds four soils with
:class:`~pyCATHY.soil3d.SoilModel` and gives them the same rain:

- **uniform**: sand only;
- **clay layer**: clay between 0.8 and 1.6 m, over the whole hillslope;
- **clay with a gap**: the same layer, open over a 2 m wide strip;
- **clay lens**: a lens that gets thinner towards its edges.

The uniform soil is the reference. The comparison uses the recharge: the water gained below 1.7 m,
under the clay.

The hillslope is the one of Weill et al. (2011), https://doi.org/10.1016/j.advwatres.2010.10.001.

*Estimated time to run the example: 2 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_inputs as in_CT
from pyCATHY.soil3d import SoilModel

#%%
# Properties of the two soils
# ---------------------------
# Each soil unit has a name, and its properties are matched by name. ``Ks`` sets the conductivity in
# the three directions (m/s). The clay is 10 000 times less permeable than the sand. Both have the
# same porosity, so that only the layering changes the storage capacity.

properties = {
    "sand": dict(Ks=2e-5, ELSTOR=1e-5, POROS=0.41, VGNCELL=1.9, VGRMCCELL=0.065, VGPSATCELL=0.133),
    "clay": dict(Ks=2e-9, ELSTOR=1e-5, POROS=0.41, VGNCELL=1.23, VGRMCCELL=0.10, VGPSATCELL=1.0),
}

#%%
# Four soils
# ----------
# The soil starts as sand everywhere, and the clay is added on top of it. Depths are in metres below
# the surface. They are numbers for a flat layer, or 2D maps when the depth varies. For a body of any
# shape, see :meth:`~pyCATHY.soil3d.SoilModel.add_body`.


def build_soil(simu, case):
    soil = SoilModel(simu, background="sand")
    x = np.tile(soil.x, (len(soil.y), 1))  # one value per cell of the DEM
    if case == "clay layer":
        soil.add_layer("clay", top=0.8, bottom=1.6)
    elif case == "clay with a gap":
        soil.add_layer("clay", top=0.8, bottom=1.6, where=np.abs(x - 5) > 1)
    elif case == "clay lens":
        half_thickness = 0.4 * np.sqrt(np.clip(1 - ((x - 5) / 3) ** 2, 0, None))
        soil.add_layer("clay", top=1.2 - half_thickness, bottom=1.2 + half_thickness)
    return soil.set_properties({unit: properties[unit] for unit in soil.units})


#%%
# One CATHY run per soil
# ----------------------
# The rain is 26 mm per day during 10 days, followed by 5 dry days. The water table starts 2.5 m below
# the surface, and the model is 3 m deep with 15 layers of 0.2 m.

DAY = 86400
RAIN, T_RAIN, T_END = 3e-7, 10 * DAY, 15 * DAY  # m/s, s, s
NSTR, DEPTH = 15, 3.0


def run(case):
    simu = cathy_tools.CATHY(dirName="./", prj_name="soil_" + case.replace(" ", "_"))
    project = os.path.join(simu.workdir, simu.project_name)
    dem, _ = in_CT.read_dem(os.path.join(project, "prepro/dem"),
                            os.path.join(project, "prepro/dtm_13.val"))
    simu.update_prepo_inputs(DEM=dem, nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
    simu.create_mesh_vtk()

    soil = build_soil(simu, case)
    simu.update_soil(soil=soil)  # writes the zones and the soil table, and checks the files

    times = [0, T_RAIN, T_END]
    simu.update_ic(INDP=4, WTPOSITION=2.5)
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[5 * DAY, T_RAIN, T_END], VTKF=0, DELTAT=60, DTMAX=7200)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    return simu, soil


cases = ["uniform", "clay layer", "clay with a gap", "clay lens"]
runs = {case: run(case) for case in cases}

#%%
# The soils, on a west-east section through the middle of the hillslope.

fig, axs = plt.subplots(2, 2, figsize=(10, 5), sharex=True, sharey=True, layout="constrained")
for ax, (case, (_, soil)) in zip(axs.flat, runs.items()):
    soil.plot(ax=ax)
    ax.set_title(case)
plt.show()

#%%
# CATHY has no 3D soil: it reads a 2D map of zones, with properties per zone and layer.
# ``update_soil`` works out this map. Parts of the hillslope with the same layers share a zone.

for case, (simu, soil) in runs.items():
    print(f"{soil}  ->  {simu.dem_parameters['nzone']} zone(s)")

#%%
# Water gained at each depth
# --------------------------
# CATHY gives the saturation at the nodes, layer by layer. Its change, times the porosity and the
# thickness around each node, is the water gained (here in mm).


def read_saturation(simu):
    """Saturation at the nodes, shape (time, node level, rows, columns)."""
    saturation, _ = simu.read_outputs("sw")
    rows, cols = np.array(simu.DEM.shape) + 1
    return saturation.to_numpy().reshape(-1, NSTR + 1, rows, cols)


def water_gain(simu):
    """Water gained at every node since the start (mm), same shape."""
    saturation = read_saturation(simu)
    thickness = np.full(NSTR + 1, DEPTH / NSTR)
    thickness[[0, -1]] /= 2
    change = saturation - saturation[0]
    return 1000 * change * properties["sand"]["POROS"] * thickness[:, None, None]


def slope_mean(node_map):
    """Mean over the hillslope: the nodes of the border stand for smaller areas."""
    cells = node_map[..., 1:, :] + node_map[..., :-1, :]
    return (cells[..., 1:] + cells[..., :-1]).mean(axis=(-1, -2)) / 4


level_depth = np.linspace(0, DEPTH, NSTR + 1)
deep = level_depth > 1.7
gain = {case: water_gain(simu)[-1] for case, (simu, _) in runs.items()}
recharge_map = {case: g[deep].sum(axis=0) for case, g in gain.items()}

table = pd.DataFrame({
    "above the clay": {c: slope_mean(g[level_depth < 0.7].sum(axis=0)) for c, g in gain.items()},
    "at the clay depth": {c: slope_mean(g[~deep & (level_depth > 0.7)].sum(axis=0)) for c, g in gain.items()},
    "recharge (below 1.7 m)": {c: slope_mean(m) for c, m in recharge_map.items()},
})
print("Water gained after 15 days (mm), for", round(1000 * RAIN * T_RAIN), "mm of rain")
print(table.round(1))

#%%
# The continuous clay layer keeps the rain above it, and part of it leaves at the surface. The section
# below shows the saturation when the rain stops, along the middle of the hillslope.

fig, axs = plt.subplots(2, 2, figsize=(10, 5), sharex=True, sharey=True, layout="constrained")
x_nodes = np.linspace(0, 10, 21)
for ax, (case, (simu, _)) in zip(axs.flat, runs.items()):
    section = read_saturation(simu)[2, :, 10]  # time 2 = end of the rain
    image = ax.pcolormesh(x_nodes, level_depth, section, shading="gouraud", cmap="Blues", vmin=0.3, vmax=1)
    ax.set_title(case)
axs[0, 0].invert_yaxis()
fig.supxlabel("x (m)")
fig.supylabel("depth (m)")
fig.colorbar(image, ax=axs, label="saturation (-)")
plt.show()

#%%
# On the map, the water that reaches the water table then flows downslope, to the lower right
# corner. A negative value is water that has left: under the clay layer, the upper part of the
# hillslope drains without being refilled.

fig, axs = plt.subplots(1, 4, figsize=(13, 4), sharex=True, sharey=True, layout="constrained")
vmin = min(m.min() for m in recharge_map.values())
vmax = max(m.max() for m in recharge_map.values())
for ax, case in zip(axs, cases):
    image = ax.imshow(recharge_map[case], extent=(0, 10, 0, 10), vmin=vmin, vmax=vmax, cmap="viridis")
    ax.set(title=f"{case}\nmean {slope_mean(recharge_map[case]):.0f} mm", xlabel="x (m)")
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="water gained below 1.7 m (mm)")
plt.show()

#%%
# The gap and the lens let slightly *more* water through than the uniform sand. The table shows why:
# this clay is already wet at the start, so it stores less rain than the sand it replaces.
#
# Checks
# ------
# The run must reach its end, the water must balance, and the layering must change the recharge.

for case, (simu, _) in runs.items():
    balance = simu.read_outputs("mbeconv")
    assert np.isclose(balance["TIME"].iloc[-1], T_END), f"{case}: the run stopped early"
recharge = table["recharge (below 1.7 m)"]
stored = slope_mean(gain["uniform"].sum(axis=0))
assert abs(stored / (1000 * RAIN * T_RAIN) - 1) < 0.02, "uniform soil: all the rain must be stored"
assert recharge["clay layer"] < 0.05 * recharge["uniform"]
for case in ("clay with a gap", "clay lens"):
    assert recharge[case] > recharge["uniform"]
