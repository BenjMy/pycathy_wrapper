"""
Describe and draw random parameters
===================================

In data assimilation (DA), a scenario says which parameters are random and how. This example writes
scenarios to a file, reads them, and draws an ensemble of parameters.

**Reference:** the distributions that the scenario asks for. The mean, the spread and the shape of the
ensemble are compared with them.

*Estimated time to run the example: a few seconds*
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from pyCATHY import cathy_utils
from pyCATHY.DA import perturbate
from pyCATHY.DA.cathy_DA import DA

np.random.seed(1)  # the same ensemble at every run

#%%
# An empty scenario
# -----------------
# This file only has the structure, with marks such as ``<value>`` to replace.

cathy_utils.create_scenario_file("scenario_placeholders", param_names=["ic", "Ks"], use_common_values=False)

#%%
# A scenario with suggested values
# --------------------------------
# Here ``ic`` is the initial pressure head (m) and ``Ks`` the hydraulic conductivity (m/s). ``Ks`` follows
# a lognormal law, so it is never negative: ``mean`` is then the median, and ``sigma`` the standard
# deviation of its natural logarithm.

cathy_utils.create_scenario_file_single_control("scenario", parameters=["ic", "Ks"])
scenario = cathy_utils.read_scenario_file("scenario.json")["scenario"]
print(cathy_utils.scenario_dict_to_df_list({"scenario": scenario}, "scenario"))

#%%
# One value per soil zone
# -----------------------
# ``control_type`` gives one value per zone (``"zone"``), layer (``"layers"``) or vegetation class
# (``"root_map"``). Every value can then be edited in the file.

cathy_utils.create_scenario_file_single_control("scenario_zone", parameters=["ic", "Ks"], control_type="zone",
                                                nzones=2)
by_zone = cathy_utils.read_scenario_file("scenario_zone.json")
print(cathy_utils.scenario_dict_to_df_list(by_zone, "scenario_zone"))

#%%
# Draw the ensemble
# -----------------
# The project has a single zone, so the first scenario is used.

NENS = 256
simu = DA(dirName=".", prj_name="test_parameters_perturbation")
simu.MAXVEG = 1
ensemble = {}
for parm in perturbate.perturbate(simu, scenario, NENS):
    ensemble = perturbate.perturbate_parm(ensemble, parm=parm, type_parm=parm["type_parm"], mean=parm["mean"],
                                          sd=parm["sd"], sampling_type=parm["sampling_type"], ensemble_size=NENS,
                                          per_type=parm["per_type"])
plt.close("all")  # the histograms are drawn again below, with the reference
drawn = {name: np.asarray(entry["ini_perturbation"], dtype=float) for name, entry in ensemble.items()}
print({name: values.shape for name, values in drawn.items()})

#%%
# Compared with the scenario
# --------------------------

ic, ks = (scenario["per_name"].index(name) for name in ("ic", "Ks"))
laws = {
    "ic": stats.norm(scenario["per_mean"][ic], scenario["per_sigma"][ic]),
    "Ks": stats.lognorm(s=scenario["per_sigma"][ks], scale=scenario["per_mean"][ks]),
}
values = {name: next(v for key, v in drawn.items() if key.startswith(name)) for name in laws}
table = pd.DataFrame({name: {"median asked": law.median(), "median drawn": np.median(values[name]),
                             "std asked": law.std(), "std drawn": values[name].std(ddof=1)}
                      for name, law in laws.items()}).T
print(table.to_string(float_format="{:.3g}".format))

fig, axs = plt.subplots(1, 2, figsize=(9, 3.5), layout="constrained")
for ax, (name, law), unit in zip(axs, laws.items(), ("m", "m/s")):
    ax.hist(values[name], bins=25, density=True, alpha=0.5, label="ensemble")
    grid = np.linspace(*law.ppf([0.001, 0.999]), 200)
    ax.plot(grid, law.pdf(grid), "k", label="scenario")
    ax.set(xlabel=f"{name} ({unit})", yticks=[])
    ax.locator_params(axis="x", nbins=5)
axs[0].legend()
plt.show()

#%%
# Checks
# ------
# The Kolmogorov-Smirnov test compares the whole shape: a probability close to zero would mean that the
# ensemble does not follow the law. The two parameters must also be independent.

for name, law in laws.items():
    probability = stats.kstest(values[name], law.cdf).pvalue
    print(f"{name}: probability {probability:.2f}")
    assert probability > 0.01, name
assert (values["Ks"] > 0).all()
assert abs(np.corrcoef(values["ic"], np.log(values["Ks"]))[0, 1]) < 0.2
