"""
Random initial conditions, layer by layer
=========================================

Data assimilation (DA) needs an ensemble: many copies of the model that differ in what is not well known.
Here every member starts from its own pressure head, drawn at random for each soil layer.

**Reference:** the mean and the standard deviation that are asked for in each layer. They are compared with
the values read back from the input files of the members.

*Estimated time to run the example: 1 min*
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv

from pyCATHY.DA.cathy_DA import DA
from pyCATHY.DA.perturbate import perturbate, perturbate_parm
from pyCATHY.plotters import cathy_plots as cplt

np.random.seed(1)  # the same ensemble at every run

#%%
# The scenario
# ------------
# The scenario describes the random draws. With ``pert_control_name="layers"`` each list has one value per
# layer. Here the soil is dry at the surface and wetter below, and the surface is known less well.
# ``per_type=None`` draws the pressure head itself. The upper bound keeps the soil unsaturated.

NLAY, NENS = 6, 40
mean = [-6.0, -5.0, -4.0, -3.0, -2.5, -2.0]  # m
sigma = [1.0, 0.8, 0.7, 0.5, 0.4, 0.3]  # m
scenario = {
    "per_name": ["ic"],
    "per_type": [[None] * NLAY],
    "per_nom": [mean],
    "per_mean": [mean],
    "per_sigma": [sigma],
    "per_bounds": [[{"min": -20, "max": -0.1}] * NLAY],
    "sampling_type": [["normal"] * NLAY],
    "transf_type": [[None] * NLAY],
    "listUpdateParm": ["St. var."],
    "pert_control_name": ["layers"],
}

#%%
# The model
# ---------

simu = DA(dirName="./", prj_name="DA_with_non_uniform_ic", notebook=True)
simu.update_prepo_inputs(nstr=NLAY, zratio=[1 / NLAY] * NLAY, base=2)
simu.update_dem_parameters()
simu.update_veg_map()
simu.update_soil()

#%%
# Draw the ensemble
# -----------------
# ``perturbate`` reads the scenario and ``perturbate_parm`` draws the values. ``run_DA_sequential`` then
# writes them in the input files of the members. Here these two steps are called directly, to look at the
# files without any run.

simu.NENS = NENS
ensemble = {}
for parm in perturbate(simu, scenario, NENS):
    ensemble = perturbate_parm(ensemble, parm=parm, type_parm=parm["type_parm"], mean=parm["mean"], sd=parm["sd"],
                               sampling_type=parm["sampling_type"], ensemble_size=NENS,
                               per_type=parm["per_type"], nlayers=NLAY)
plt.close("all")  # one histogram per layer, replaced by the figure below

simu.ens_valid = list(range(NENS))
simu._create_subfolders_ensemble()
simu.apply_ensemble_updates(ensemble, ensemble.keys(), cycle_nb=0)

#%%
# Two members
# -----------

pl = pv.Plotter(shape=(1, 2))
for i, member in enumerate((1, 2)):
    pl.subplot(0, i)
    path = os.path.join(simu.workdir, simu.project_name, f"DA_Ensemble/cathy_{member}/vtk/{simu.project_name}.vtk")
    cplt.show_vtk(path, "ic_nodes", ax=pl, clim=[-8, -1])
    pl.add_title(f"member {member}")
pl.show()

#%%
# Compared with the scenario
# --------------------------
# The file ``ic`` of a member has one pressure head per node, level by level from the surface. The last
# level is the bottom of the last layer.

n_surface = int(simu.grid3d["nnod"])


def read_member(member):
    """Pressure head of each level (m) in the input file of a member."""
    path = os.path.join(simu.workdir, simu.project_name, f"DA_Ensemble/cathy_{member}/input/ic")
    levels = np.loadtxt(path, skiprows=1).reshape(-1, n_surface)
    assert np.ptp(levels, axis=1).max() == 0, "a layer must have a single value"
    return levels[:, 0]


written = np.array([read_member(member) for member in range(1, NENS + 1)])[:, :NLAY]
table = pd.DataFrame({"mean asked": mean, "mean drawn": written.mean(axis=0),
                      "std asked": sigma, "std drawn": written.std(axis=0, ddof=1)},
                     index=pd.RangeIndex(1, NLAY + 1, name="layer"))
print(table.round(2).to_string())

depth = (np.arange(NLAY) + 0.5) * 2 / NLAY
fig, ax = plt.subplots()
ax.plot(written.T, depth, color="tab:blue", alpha=0.2)
ax.plot([], [], color="tab:blue", label="members")
ax.errorbar(mean, depth, xerr=2 * np.array(sigma), fmt="ko", capsize=3, label="asked: mean and 2 std")
ax.set(xlabel="initial pressure head (m)", ylabel="depth (m)")
ax.invert_yaxis()
ax.legend()
plt.show()

#%%
# Checks
# ------
# A random sample never has exactly the mean and the standard deviation of its law. With 40 members, a gap
# larger than three standard errors would show a mistake. The draws of two layers must also be independent.

assert (np.abs(table["mean drawn"] - mean) < 3 * np.array(sigma) / np.sqrt(NENS)).all()
assert (np.abs(table["std drawn"] / sigma - 1) < 3 / np.sqrt(2 * (NENS - 1))).all()
between_layers = np.corrcoef(written.T)[np.triu_indices(NLAY, 1)]
assert np.abs(between_layers).max() < 0.6
