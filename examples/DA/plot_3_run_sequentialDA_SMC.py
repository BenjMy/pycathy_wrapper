"""
Assimilate soil moisture data
=============================

This example corrects a model with the soil moisture data prepared in the previous example. The model starts with
a wrong initial water content and a wrong hydraulic conductivity. The ensemble Kalman filter (EnKF) corrects both,
once a day.

**Reference:** the truth behind the synthetic data, and the same ensemble run without data.

*Estimated time to run the example: 2 min*
"""
import copy
import os
import pickle

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import utils_soil_moisture as plot
from pyCATHY.DA import perturbate
from pyCATHY.DA.analysis import DAConfig
from pyCATHY.DA.cathy_DA import DA
from pyCATHY.DA.observations import make_data_cov

FOLDER = os.path.join(os.getcwd(), "DA_with_swc")

#%%
# Data and truth
# --------------
# The data come from sensors at 0.1, 0.3 and 0.6 m. The truth is also known at 1 m, where there are no data.

with open(os.path.join(FOLDER, "obs_prepared_SMC.pkl"), "rb") as file:
    observations = pickle.load(file)
truth = pd.read_csv(os.path.join(FOLDER, "true_SMC.csv"), index_col="day")

#%%
# What is not known
# -----------------
# The conductivity ``Ks`` is thought to be four times lower than the truth, and the soil drier. The spread of the
# ensemble says how unsure these values are.

NENS, SEED = 24, 1
PRIOR = {"ic": (-2.5, 0.6), "Ks": (plot.KS_TRUE / 4, 0.8)}  # m and its std; m/s and the std of its logarithm
scenario = {
    "per_name": ["ic", "Ks"],
    "per_type": [None, None],
    "per_nom": [PRIOR["ic"][0], PRIOR["Ks"][0]],
    "per_mean": [PRIOR["ic"][0], PRIOR["Ks"][0]],
    "per_sigma": [PRIOR["ic"][1], PRIOR["Ks"][1]],
    "per_bounds": [{"min": -12, "max": -0.3}, None],
    "sampling_type": ["normal", "lognormal"],
    "transf_type": [None, "log"],
    "listUpdateParm": ["St. var.", "Ks"],
}


def run_ensemble(name, observations):
    """Run the ensemble with these observations. Without any, it runs freely."""
    simu = DA(dirName=FOLDER, prj_name=name, notebook=True)
    plot.build(simu, PRIOR["Ks"][0], PRIOR["ic"][0])
    np.random.seed(SEED)  # both runs start from the same ensemble
    ensemble = {}
    for parm in perturbate.perturbate(simu, scenario, NENS):
        ensemble = perturbate.perturbate_parm(
            ensemble, parm=parm, type_parm=parm["type_parm"], mean=parm["mean"], sd=parm["sd"],
            sampling_type=parm["sampling_type"], ensemble_size=NENS, per_type=parm["per_type"])
    plt.close("all")
    if observations:
        make_data_cov(simu, observations, list_assimilated_obs="all")
    simu.run_DA_sequential(
        DA_type="enkf_Evensen2009", dict_obs=copy.deepcopy(observations), list_assimilated_obs="all",
        list_parm2update=["St. var.", "Ks"], dict_parm_pert=ensemble, config=DAConfig(seed=SEED),
        TRAFLAG=0, VTKF=0)
    return simu, ensemble


#%%
# Run
# ---

runs = {}
for name, data in (("without data", {}), ("with data", observations)):
    simu, ensemble = run_ensemble(name.replace(" ", "_"), data)
    # saturation before each correction: a forecast, one day after the last data
    saturation = simu.states_dataset()["sw"].values[:, :, plot.sensor_nodes(simu)]
    runs[name] = saturation * plot.POROSITY  # (days, members, sensors)
    if data:
        updates = [ensemble["Ks"][f"update_nb{day}"] for day in truth.index]
        conductivity = np.array([ensemble["Ks"]["ini_perturbation"], *updates])  # (1 + days, members)

#%%
# Water content
# -------------
# Each forecast starts from the last correction. The first correction goes too far, because the start was far from
# the truth. From day 3 the forecast stays close to the truth, also at 1 m where there is no sensor.

fig, axs = plt.subplots(2, 4, figsize=(13, 5), sharex=True, sharey=True, layout="constrained")
for row, (name, water) in zip(axs, runs.items()):
    for sensor, ax in enumerate(row):
        ax.plot(truth.index, water[:, :, sensor], color="tab:blue", alpha=0.25)
        ax.plot([], [], color="tab:blue", label="members")
        ax.plot(truth.index, water[:, :, sensor].mean(axis=1), color="tab:blue", lw=2.5, label="mean")
        ax.plot(truth.index, truth.iloc[:, sensor], "k--", label="truth")
        if sensor < 3 and name == "with data":
            values = [list(time.values())[sensor]["data"] for time in observations.values()]
            ax.plot(truth.index, np.ravel(values), "r.", label="data")
    row[0].set_ylabel(f"{name}\nwater content (m3/m3)")
for ax, column in zip(axs[0], truth.columns):
    ax.set_title(column + (" (no data)" if column == truth.columns[-1] else ""))
for ax in axs[1]:
    ax.set_xlabel("time (days)")
axs[1, 0].legend(fontsize=8)
plt.show()

#%%
# Hydraulic conductivity
# ----------------------
# No sensor measures it: the EnKF learns it from the way the rain moves down.

fig, ax = plt.subplots()
days = np.r_[0, truth.index]
ax.semilogy(days, conductivity, color="tab:blue", alpha=0.25)
median = np.median(conductivity, axis=1)
ax.semilogy(days, median, "o-", color="tab:blue", lw=2.5, label="median of the members")
ax.axhline(plot.KS_TRUE, color="k", ls="--", label="truth")
ax.set(xlabel="time (days)", ylabel="Ks (m/s)")
ax.legend()
plt.show()

#%%
# Compared with the truth
# -----------------------
# Typical error of the mean of the ensemble, from day 2: the first forecast is the same in both runs. At 0.1 m the
# rain and the evaporation decide the water content, so the run without data is as good. Deeper, the error of
# the start stays, and only the data correct it.

error = pd.DataFrame({
    name: np.sqrt(np.mean((water.mean(axis=1) - truth.to_numpy())[1:] ** 2, axis=0)) for name, water in runs.items()
}, index=truth.columns)
print("typical error of the water content (m3/m3)")
print(error.round(4).to_string())
print(f"Ks: truth {plot.KS_TRUE:.1e}, start {median[0]:.1e}, end {median[-1]:.1e} m/s")

#%%
# Checks
# ------
# From 0.3 m down, the data must halve the error of the water content. They must also bring the conductivity within
# a factor of two of the truth. Both runs must reach the last day.

assert all(len(water) == len(truth) for water in runs.values()), "a run stopped early"
assert (error["with data"] < 0.5 * error["without data"]).iloc[1:].all()
assert 0.5 < median[-1] / plot.KS_TRUE < 2
