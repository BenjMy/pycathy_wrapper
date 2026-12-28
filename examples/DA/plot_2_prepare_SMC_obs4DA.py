"""
Prepare soil moisture data for assimilation
===========================================

This example turns the data of soil moisture sensors into the observations that data assimilation (DA) needs.
The next example assimilates them.

The data are synthetic, so the truth is known: a CATHY run gives the true water content at four depths, once a
day during 8 days, and a random error is added.

**Reference:** the true water content of the CATHY run. The difference between the data and the truth must have
the size of the error given to the DA.

*Estimated time to run the example: 1 min*
"""
import os
import pickle

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import utils_soil_moisture as plot
from pyCATHY import cathy_tools
from pyCATHY.DA.cathy_DA import DA, dictObs_2pd
from pyCATHY.DA.observations import make_data_cov, read_observations

FOLDER = os.path.join(os.getcwd(), "DA_with_swc")

#%%
# The true plot
# -------------
# A flat plot of loam, 2 m deep, with two rainy days. ``utils_soil_moisture.py``, in the same folder, writes its
# inputs.

truth = cathy_tools.CATHY(dirName=FOLDER, prj_name="truth")
plot.build(truth, plot.KS_TRUE, plot.PSI_TRUE)
truth.run_processor(IPRT1=2, TRAFLAG=0)

nodes = plot.sensor_nodes(truth)
columns = [f"{depth} m" for depth in plot.SENSOR_DEPTHS]
saturation = truth.read_outputs("sw")[0].iloc[1:]  # the first time is the start
true_swc = pd.DataFrame(saturation.iloc[:, nodes].to_numpy() * plot.POROSITY, columns=columns,
                        index=pd.Index(np.rint(saturation.index / plot.DAY).astype(int), name="day"))

#%%
# The data of the sensors
# -----------------------
# A table with one column per sensor and one row per time, in m3/m3. A file from a real logger, read with
# ``pandas.read_csv``, gives the same kind of table.

rng = np.random.default_rng(1)
data = true_swc + rng.normal(0, plot.SENSOR_ERROR, true_swc.shape)

fig, axs = plt.subplots(2, 1, figsize=(7, 5), sharex=True, height_ratios=[1, 3], layout="constrained")
axs[0].bar(np.arange(len(plot.RAIN)) + 0.5, plot.RAIN, width=1)
axs[0].set_ylabel("rain (mm/day)")
for column in columns:
    line, = axs[1].plot(true_swc.index, true_swc[column], label=column)
    axs[1].errorbar(data.index, data[column], yerr=plot.SENSOR_ERROR, fmt="o", color=line.get_color())
axs[1].set(xlabel="time (days)", ylabel="water content (m3/m3)")
axs[1].legend(title="lines: truth, dots: data", ncols=2)
plt.show()

#%%
# Observations
# ------------
# ``read_observations`` adds one value: its time, the mesh node of the sensor and the error of the data. The
# deepest sensor is left out: the next example uses it to check the result at a place without data.

observations = {}
for day, row in data.iterrows():
    for node, column in list(zip(nodes, columns))[:-1]:
        observations = read_observations(observations, row[column], data_type="swc", data_err=plot.SENSOR_ERROR,
                                         tA=day * plot.DAY, mesh_nodes=[node])
table = dictObs_2pd(observations)
print(table[["data", "data_err", "mesh_nodes"]].head(6))

#%%
# Covariance of the errors
# ------------------------
# One matrix per time. The errors of two sensors are independent, so the matrix is diagonal, with the variance of
# the error (the square of the standard deviation).

simu = DA(dirName=FOLDER, prj_name="import_SMC", notebook=True)
covariance = make_data_cov(simu, observations, list_assimilated_obs="all")[-1]
print(np.asarray(covariance[0]))

#%%
# Save
# ----
# The next example reads these two files.

with open(os.path.join(FOLDER, "obs_prepared_SMC.pkl"), "wb") as file:
    pickle.dump(observations, file)
true_swc.to_csv(os.path.join(FOLDER, "true_SMC.csv"))

#%%
# Checks
# ------
# The run must reach its end. The prepared data must be the truth plus an error of the right size, and the
# covariance must hold its variance.

assert true_swc.index[-1] == len(plot.RAIN), "the run stopped early"
prepared = np.array([[float(np.squeeze(sensor["data"])) for sensor in time.values()]
                     for time in observations.values()])
error = prepared - true_swc.iloc[:, :-1].to_numpy()
print(f"error of the data: {error.std():.4f} m3/m3, for {plot.SENSOR_ERROR} asked")
assert np.isclose(error.std(), plot.SENSOR_ERROR, rtol=0.5)
assert all(np.allclose(np.asarray(c), np.eye(3) * plot.SENSOR_ERROR**2) for c in covariance)
