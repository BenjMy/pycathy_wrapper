"""
3D soil from ERT lines and an EM grid
=====================================

Electrical resistivity tomography (ERT) gives detailed sections along a few lines. Electromagnetic
induction (EM) covers the whole field quickly, with less detail in depth. This example turns both
into a 3D soil for CATHY, and asks which survey is good enough to predict the recharge.

The field is synthetic: a clay lens in sand, whose shape we know. The steps are those of a real
survey:

1. simulate and invert four ERT lines (pyGIMLi) and an EM grid (EMagPy), with noise;
2. choose the resistivity limit between clay and sand from five boreholes;
3. build one :class:`~pyCATHY.soil3d.SoilModel` from ERT, one from EM, and one from both;
4. run CATHY with each soil.

**Reference:** the true soil, with the same rain. A uniform sand shows what happens without any
survey. For real data, skip step 1 and read your own inverted sections: the functions of
:mod:`pyCATHY.soil_sources` also read boreholes, PyVista meshes and plain tables.

This example needs ``pip install pygimli emagpy``.

*Estimated time to run the example: 3 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pygimli as pg
import pygimli.meshtools as pmt
from emagpy import Problem
from matplotlib.colors import LogNorm
from pygimli.physics import ert

from pyCATHY import cathy_tools
from pyCATHY.importers import cathy_inputs as in_CT
from pyCATHY.soil3d import SoilModel
from pyCATHY.soil_sources import boreholes_to_points, emagpy_to_points, pygimli_to_points

#%%
# The true field
# --------------
# The field is 40 x 40 m. The clay lens lies between 1 and 3 m depth at its centre and gets thinner
# towards its edges. The sand is less resistive below the water table, at 4.5 m.

WATER_TABLE = 4.5


def is_clay(x, y, depth):
    return ((x - 22) / 12) ** 2 + ((y - 20) / 9) ** 2 + (depth - 2) ** 2 < 1


def true_resistivity(x, y, depth):
    """Resistivity in ohm.m."""
    return np.where(is_clay(x, y, depth), 15.0, np.where(depth > WATER_TABLE, 60.0, 200.0))


#%%
# Four ERT lines
# --------------
# Three lines go from west to east and one from south to north, with 41 electrodes every metre and a
# dipole-dipole array. The slope of the field is gentle (2 %), so the sections are treated as flat:
# their vertical axis is minus the depth.

LINES = {
    "y = 12 m": [(0, 12), (40, 12)],
    "y = 20 m": [(0, 20), (40, 20)],
    "y = 28 m": [(0, 28), (40, 28)],
    "x = 20 m": [(20, 0), (20, 40)],
}


def ert_survey(line, seed):
    """Simulate the data over the true field (3 % noise), invert them, return the manager."""
    electrodes = np.linspace(0, 40, 41)
    ground = pmt.createWorld([-40, -30], [80, 0], worldMarker=True)
    ground += pmt.createRectangle([-1, -6], [41, 0], marker=2, area=0.15)
    for x in electrodes:
        ground.createNode([x, 0])
        ground.createNode([x, -0.1])
    mesh = pmt.createMesh(ground, quality=33, area=20)
    centres = np.array([[c.center().x(), c.center().y()] for c in mesh.cells()])
    (x0, y0), (x1, y1) = line
    x = x0 + centres[:, 0] / 40 * (x1 - x0)
    y = y0 + centres[:, 0] / 40 * (y1 - y0)
    data = ert.simulate(mesh.createP2(), scheme=ert.createData(electrodes, schemeName="dd"),
                        res=true_resistivity(x, y, -centres[:, 1]),
                        noiseLevel=0.03, noiseAbs=1e-6, seed=seed, verbose=False)
    data.remove(data["rhoa"] <= 0)
    manager = ert.ERTManager(data, verbose=False)
    manager.invert(lam=10, maxIter=8, paraDepth=6, quality=33, paraMaxCellSize=2, verbose=False)
    return manager


pg.setLogLevel(30)  # warnings only
surveys = {name: ert_survey(line, seed) for seed, (name, line) in enumerate(LINES.items(), start=1)}

#%%
# ``pygimli_to_points`` places every section on the map. It gives x, y, z and the resistivity.

ert_points = []
for name, manager in surveys.items():
    points = pygimli_to_points(manager.paraDomain, manager.paraModel(), line=LINES[name])
    points["depth"] = -points.pop("z")  # flat sections: z is minus the depth
    ert_points.append(points[points["depth"] < 5])
ert_points = pd.concat(ert_points, ignore_index=True)

fig, axs = plt.subplots(2, 2, figsize=(11, 4.5), sharex=True, sharey=True, layout="constrained")
distance, depth = np.meshgrid(np.linspace(0, 40, 200), np.linspace(0, 5, 100))
for ax, (name, manager) in zip(axs.flat, surveys.items()):
    centres = np.array([[c.center().x(), c.center().y()] for c in manager.paraDomain.cells()])
    image = ax.tripcolor(*centres.T, np.asarray(manager.paraModel()), norm=LogNorm(15, 300))
    (x0, y0), (x1, y1) = LINES[name]
    truth = is_clay(x0 + distance / 40 * (x1 - x0), y0 + distance / 40 * (y1 - y0), depth)
    ax.contour(distance, -depth, truth, levels=[0.5], colors="white")
    ax.set(title=f"{name}, chi² = {manager.inv.chi2():.1f}", xlim=(0, 40), ylim=(-5, 0))
fig.supxlabel("distance along the line (m)")
fig.supylabel("- depth (m)")
fig.colorbar(image, ax=axs, label="resistivity (ohm.m)")
plt.show()

#%%
# The white line is the true lens. The inversion finds it, with blurred edges.
#
# An EM grid
# ----------
# The EM device has three coil spacings and two orientations, and measures every 4 m. ``invert``
# finds a layered profile below each point.

stations = np.array([(x, y) for y in range(2, 40, 4) for x in range(2, 40, 4)], dtype=float)
bottoms = np.arange(0.2, 8, 0.2)
middles = np.append(bottoms - 0.1, 8.0)
conductivity = np.array([1000 / true_resistivity(x, y, middles) for x, y in stations])  # mS/m

coils = [f"{o}{s}" for o in ("HCP", "VCP") for s in (1.48, 2.82, 4.49)]
field = Problem()
field.setModels([np.tile(bottoms, (len(stations), 1))], [conductivity])
np.random.seed(1)
measured = pd.DataFrame(np.asarray(field.forward(forwardModel="CS", coils=coils, noise=0.02)[0]),
                        columns=coils)
measured.insert(0, "x", stations[:, 0])
measured.insert(1, "y", stations[:, 1])
measured.to_csv("em_survey.csv", index=False)

em = Problem()
em.createSurvey("em_survey.csv")
em.setInit(depths0=np.array([0.5, 1, 1.5, 2, 2.5, 3, 4]), conds0=np.full(8, 10.0))
em.invert(forwardModel="CS", method="L-BFGS-B", alpha=0.005, njobs=1)
em_points = emagpy_to_points(em, depths=np.arange(0.17, 5, 0.33))

#%%
# From resistivity to soil units
# ------------------------------
# Resistivity depends on the clay, but also on the water, and each method blurs the lens in its own
# way. So the limit between clay and sand is chosen for each survey, to agree best with five
# boreholes.

boreholes = boreholes_to_points(pd.DataFrame(
    [(22, 20, 0, 1.0, "sand"), (22, 20, 1.0, 3.0, "clay"), (22, 20, 3.0, 5, "sand"),
     (29, 15, 0, 1.4, "sand"), (29, 15, 1.4, 2.6, "clay"), (29, 15, 2.6, 5, "sand"),
     (13, 22, 0, 1.4, "sand"), (13, 22, 1.4, 2.6, "clay"), (13, 22, 2.6, 5, "sand"),
     (22, 13, 0, 1.4, "sand"), (22, 13, 1.4, 2.6, "clay"), (22, 13, 2.6, 5, "sand"),
     (6, 32, 0, 5, "sand")],
    columns=["x", "y", "top", "bottom", "unit"]))


def best_limit(soil, points):
    """Resistivity limit that gives the boreholes the right unit most often."""
    logs = SoilModel.from_points(simu, boreholes, background="unknown", max_distance=1.5)
    values, _ = soil.interpolate(points)
    drilled = ~logs.mask("unknown")
    limits = np.geomspace(17, 150, 60)
    right = [((values < v) == logs.mask("clay"))[drilled].mean() for v in limits]
    best = limits[np.isclose(right, max(right))]
    return np.sqrt(best[0] * best[-1]), max(right)


#%%
# The CATHY grid has cells of 2 x 2 m and 15 layers of 0.33 m. It must exist before the soils.

NSTR, DEPTH = 15, 5.0


def new_project(name):
    simu = cathy_tools.CATHY(dirName="./", prj_name="survey_" + name.replace(" ", "_"))
    project = os.path.join(simu.workdir, simu.project_name)
    dem, _ = in_CT.read_dem(os.path.join(project, "prepro/dem"),
                            os.path.join(project, "prepro/dtm_13.val"))
    simu.update_prepo_inputs(DEM=dem, delta_x=2, delta_y=2, nstr=NSTR,
                             zratio=[1 / NSTR] * NSTR, base=DEPTH)
    simu.create_mesh_vtk()
    return simu


simu = new_project("true soil")
true_soil = SoilModel(simu, background="sand")
x, y = np.meshgrid(true_soil.x, true_soil.y)
true_soil.set_unit("clay", is_clay(x, y, true_soil.depth))

limit = {}
for name, points in (("ERT", ert_points), ("EM", em_points)):
    limit[name], right = best_limit(true_soil, points)
    print(f"{name}: clay below {limit[name]:.0f} ohm.m, {right:.0%} of the borehole cells are right")

#%%
# ``from_points`` interpolates the values to the cells, then gives them a unit. To use the two surveys
# together, each one is first turned into units with its own limit. The tables are then joined, with
# the boreholes, and every cell takes the unit of the nearest point.


def to_units(points, limit):
    units = np.where(points["value"] < limit, "clay", "sand")
    return points.drop(columns="value").assign(unit=units)


soils = {
    "true soil": true_soil,
    "no survey": SoilModel(simu, background="sand"),
    "ERT": SoilModel.from_points(simu, ert_points, {"clay": (0, limit["ERT"]), "sand": (limit["ERT"], np.inf)}),
    "EM": SoilModel.from_points(simu, em_points, {"clay": (0, limit["EM"]), "sand": (limit["EM"], np.inf)}),
    "ERT and EM": SoilModel.from_points(simu, pd.concat(
        [to_units(ert_points, limit["ERT"]), to_units(em_points, limit["EM"]), boreholes])),
}


def clay_mask(soil):
    return soil.mask("clay") if "clay" in soil.units else np.zeros(soil.shape, dtype=bool)


#%%
# The maps show the thickness of clay in every soil, with the ERT lines and the EM stations.

fig, axs = plt.subplots(1, 5, figsize=(15, 3.6), sharex=True, sharey=True, layout="constrained")
for ax, (name, soil) in zip(axs, soils.items()):
    thickness = clay_mask(soil).sum(axis=0) * DEPTH / NSTR
    image = ax.imshow(thickness, extent=(0, 40, 0, 40), vmin=0, vmax=3, cmap="YlOrBr")
    ax.set(title=name, xlabel="x (m)")
    if "ERT" in name:
        for line in LINES.values():
            ax.plot(*zip(*line), color="k", lw=1)
    if "EM" in name:
        ax.plot(*stations.T, ".", color="k", ms=2)
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="thickness of clay (m)")
plt.show()

#%%
# One CATHY run per soil
# ----------------------
# The rain is 26 mm per day during 15 days, followed by 5 dry days.

DAY = 86400
RAIN, T_RAIN, T_END = 3e-7, 15 * DAY, 20 * DAY  # m/s, s, s
POROSITY = 0.41
properties = {
    "sand": dict(Ks=2e-5, ELSTOR=1e-5, POROS=POROSITY, VGNCELL=1.9, VGRMCCELL=0.065, VGPSATCELL=0.133),
    "clay": dict(Ks=2e-9, ELSTOR=1e-5, POROS=POROSITY, VGNCELL=1.23, VGRMCCELL=0.10, VGPSATCELL=1.0),
}


def run(name, soil):
    """Run CATHY and return the water gained at every node since the start (mm)."""
    simu = new_project(name)
    soil.set_properties({unit: properties[unit] for unit in soil.units})
    simu.update_soil(soil=soil)
    times = [0, T_RAIN, T_END]
    simu.update_ic(INDP=4, WTPOSITION=WATER_TABLE)
    simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
    for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        update_bc(time=times, no_flow=True)
    simu.update_parm(TIMPRTi=[T_RAIN, T_END], VTKF=0, DELTAT=60, DTMAX=7200)
    simu.run_processor(IPRT1=2, TRAFLAG=0)
    assert np.isclose(simu.read_outputs("mbeconv")["TIME"].iloc[-1], T_END), f"{name}: stopped early"

    saturation = simu.read_outputs("sw")[0].to_numpy().reshape(-1, NSTR + 1, 21, 21)
    thickness = np.full(NSTR + 1, DEPTH / NSTR)
    thickness[[0, -1]] /= 2
    return 1000 * (saturation[-1] - saturation[0]) * POROSITY * thickness[:, None, None]


gain = {name: run(name, soil) for name, soil in soils.items()}

#%%
# Which survey predicts the recharge?
# -----------------------------------
# The recharge is the water gained below 3.1 m, under the clay. Each soil is compared with the true
# one in two ways: the cells with the right unit, and the recharge.


def slope_mean(node_map):
    """Mean over the field: the nodes of the border stand for smaller areas."""
    cells = node_map[1:] + node_map[:-1]
    return (cells[:, 1:] + cells[:, :-1]).mean() / 4


level_depth = np.linspace(0, DEPTH, NSTR + 1)
recharge = {name: g[level_depth > 3.1].sum(axis=0) for name, g in gain.items()}
truth = clay_mask(true_soil)
rows = {}
for name, soil in soils.items():
    clay = clay_mask(soil)
    error = recharge[name] - recharge["true soil"]
    rows[name] = {
        "clay found (%)": 100 * (clay & truth).sum() / truth.sum(),
        "sand taken for clay (m3)": (clay & ~truth).sum() * 4 * DEPTH / NSTR,
        "mean recharge (mm)": slope_mean(recharge[name]),
        "typical error of the map (mm)": np.sqrt(slope_mean(error ** 2)),
    }
table = pd.DataFrame(rows).T
print(f"True lens: {truth.sum() * 4 * DEPTH / NSTR:.0f} m3 of clay")
print(table.round(1).to_string())

fig, axs = plt.subplots(1, 5, figsize=(15, 3.6), sharex=True, sharey=True, layout="constrained")
vmax = max(m.max() for m in recharge.values())
for ax, (name, m) in zip(axs, recharge.items()):
    image = ax.imshow(m, extent=(0, 40, 0, 40), vmin=0, vmax=vmax, cmap="viridis")
    ax.set(title=f"{name}\nmean {slope_mean(m):.0f} mm", xlabel="x (m)")
axs[0].set_ylabel("y (m)")
fig.colorbar(image, ax=axs, label="water gained below 3.1 m (mm)")
plt.show()

#%%
# Without a survey, almost no water gets below 3.1 m within 20 days. In the true field it does, along
# the edges of the lens, because the clay gathers the rain and sends it down there. Each survey
# recovers more than half of this extra recharge.
#
# The surveys also have limits:
#
# - the thin edge of the lens is missed, so the ring of recharge is too small;
# - EM alone finds the smallest lens, because it hardly sees a thin layer;
# - ERT alone comes closest to the recharge here, partly because the sand that it takes for clay makes
#   up for the clay that it misses. The two surveys together describe the clay better.
#
# These numbers belong to this field and this noise. The simulation and the inversion also share the
# same physics, so a real survey will do less well.
#
# Checks
# ------
# Each survey must halve the error on the mean recharge, or nearly, and improve its map. The two
# surveys together must find the most clay.

mean = table["mean recharge (mm)"]
missing = abs(mean - mean["true soil"])
map_error = table["typical error of the map (mm)"]
for name in ("ERT", "EM", "ERT and EM"):
    assert missing[name] < 0.6 * missing["no survey"], f"{name}: recharge too far from the truth"
    assert map_error[name] < map_error["no survey"], f"{name}: map not better than without a survey"
assert table["clay found (%)"].drop("true soil").idxmax() == "ERT and EM"
