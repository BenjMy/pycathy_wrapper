"""
Which soil parameter matters most?
==================================

A sensitivity analysis tells which parameters change the result, before a calibration or a data assimilation. This
example applies the method of Morris, from the package ``SALib``, to three soil parameters, and looks at the
recharge after a rainy day.

**Reference:** a test with one parameter at a time. The three parameters go from their lowest to their highest
value while the others stay in the middle. Both methods must give the same ranking.

*Estimated time to run the example: 2 min*
"""
import multiprocessing
import os
import shutil

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from SALib.analyze import morris as morris_analyze
from SALib.sample import morris as morris_sample

from pyCATHY import cathy_tools
from pyCATHY.cathy_tools import subprocess_run_multi

#%%
# The model
# ---------
# The hillslope of Weill et al. (2011), 3 m deep. It rains 43 mm on the first day, and the run goes on for two days
# without rain. The recharge is the water gained below 0.4 m.

RAIN, DAY, NSTR, DEPTH = 5e-7, 86400.0, 15, 3.0  # m/s, s, -, m
T_RAIN, T_END, RECHARGE_DEPTH = DAY, 3 * DAY, 0.4  # s, s, m
times = [0, T_RAIN, T_END]

simu = cathy_tools.CATHY(dirName="./weil_exemple_sensitivityAnalysis", prj_name="reference")
simu.update_prepo_inputs(nstr=NSTR, zratio=[1 / NSTR] * NSTR, base=DEPTH)
simu.create_mesh_vtk()
simu.update_veg_map()
simu.update_ic(INDP=0, IPOND=0, pressure_head_ini=-1.0)
simu.update_atmbc(HSPATM=1, IETO=1, time=times, netValue=[RAIN, 0, 0])
for update_bc in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
    update_bc(time=times, no_flow=True)
simu.update_parm(TIMPRTi=[T_RAIN, T_END], VTKF=0)
simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=3600, DELTAT=60, TRAFLAG=0)

#%%
# The parameters
# --------------
# Each one has a range that covers what is not known. The conductivity and the specific storage are known by
# their order of magnitude, so their logarithm is used.

problem = {
    "names": ["log10 Ks", "porosity", "log10 storage"],
    "bounds": [[-5, -4], [0.35, 0.55], [-6, -4]],  # log10 of m/s, -, log10 of 1/m
    "num_vars": 3,
}
low, high = np.array(problem["bounds"]).T


def write_soil(values, folder):
    """Write the soil file of one run. ``filename`` gives its place."""
    log_ks, porosity, log_storage = values
    soil = simu.set_SOIL_defaults(SPP_map_default=True)
    soil[["PERMX", "PERMY", "PERMZ"]] = 10.0**log_ks
    soil["POROS"] = porosity
    soil["ELSTOR"] = 10.0**log_storage
    simu.update_soil(SPP_map=soil, filename=os.path.join(folder, "input/soil"))


def recharge(folder, porosity):
    """Water gained below 0.4 m (mm). NaN if the run stopped early."""
    saturation = simu.read_outputs("sw", path=os.path.join(folder, "output/"))[0]
    if not np.isclose(saturation.index[-1], T_END):
        return np.nan
    gained = porosity * (saturation.iloc[-1] - saturation.iloc[0]).to_numpy().reshape(NSTR + 1, -1).mean(axis=1)
    depth = np.linspace(0, DEPTH, NSTR + 1)
    deep = depth > RECHARGE_DEPTH - 1e-6
    return 1000 * np.trapezoid(gained[deep], depth[deep])


def run_all(samples, name):
    """Recharge (mm) of each row of parameters. The runs use all the processors."""
    folders = []
    for i, values in enumerate(samples):
        folder = os.path.join(simu.workdir, name, f"run{i}")
        shutil.copytree(os.path.join(simu.workdir, simu.project_name), folder, dirs_exist_ok=True)
        write_soil(values, folder)
        folders.append(folder)
    with multiprocessing.Pool() as pool:
        pool.map(subprocess_run_multi, folders)
    return np.array([recharge(folder, values[1]) for folder, values in zip(folders, samples)])


#%%
# The method of Morris
# --------------------
# Each trajectory starts from a random point and moves the parameters one after the other. The change of the result
# at each move, divided by the size of the move, is an elementary effect. ``mu*`` is the mean of its absolute value, and
# ``sigma`` is large when the effect depends on the other parameters.

N_TRAJECTORIES = 8
samples = morris_sample.sample(problem, N_TRAJECTORIES, num_levels=4, seed=1)  # 8 x (3 + 1) = 32 runs
morris_recharge = run_all(samples, "morris")
morris = morris_analyze.analyze(problem, samples, morris_recharge, scaled=False, seed=1)

#%%
# One parameter at a time
# -----------------------

middle = (low + high) / 2
pairs = np.repeat(middle[None], 6, axis=0)
for j in range(3):
    pairs[2 * j, j], pairs[2 * j + 1, j] = low[j], high[j]
one_recharge = run_all(pairs, "one_at_a_time").reshape(3, 2)

table = pd.DataFrame({
    "Morris mu* (mm)": morris["mu_star"], "Morris sigma (mm)": morris["sigma"],
    "recharge, lowest value (mm)": one_recharge[:, 0], "recharge, highest value (mm)": one_recharge[:, 1],
    "change, one at a time (mm)": np.abs(np.diff(one_recharge, axis=1)).ravel(),
}, index=problem["names"])
print(f"rain: {1000 * RAIN * T_RAIN:.0f} mm, recharge in the 32 runs: {morris_recharge.min():.1f} to {morris_recharge.max():.1f} mm")
print(table.round(2).to_string())

#%%
# Compare
# -------

fig, axs = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
table[["Morris mu* (mm)", "change, one at a time (mm)"]].plot.barh(ax=axs[0])
axs[0].invert_yaxis()
axs[0].set_xlabel("effect on the recharge (mm)")
for name, row in table.iterrows():
    axs[1].plot(row["Morris mu* (mm)"], row["Morris sigma (mm)"], "o", label=name)
axs[1].set(xlabel="mu* (mm): importance", ylabel="sigma (mm): depends on the others")
axs[1].legend()
plt.show()

#%%
# Checks
# ------
# All the runs must reach their end, and both methods must give the same ranking.

assert np.isfinite(morris_recharge).all() and np.isfinite(one_recharge).all(), "a run stopped early"
ranking = table["Morris mu* (mm)"].sort_values(ascending=False).index
assert list(ranking) == list(table["change, one at a time (mm)"].sort_values(ascending=False).index)
