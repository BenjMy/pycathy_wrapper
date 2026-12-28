"""
Root depth of grass and trees from EM surveys
=============================================

A virtual plot has grass pixels (shallow roots) and tree pixels (deep roots). After a rain, the roots dry the soil and
the apparent electrical conductivity (ECa) of repeated electromagnetic (EM) surveys changes with it. The example
estimates both root depths from the surveys, with the EnKF and with ES-MDA.

The prediction of a survey is: CATHY saturation, Archie law, then a 1D layered profile below every surface node and the
forward model of `emagpy <https://gitlab.com/hkex/emagpy>`_ (``pip install emagpy``).

**Reference:** the true root depths, which made the surveys.

The inputs of the plot are written by ``utils_grass_trees.py``, in the same folder.

*Estimated time to run the example = 4 min on 4 cores*
"""
import os

import matplotlib.pyplot as plt
import numpy as np

import utils_grass_trees as plot
from pyCATHY import cathy_tools
from pyCATHY.DA import cathy_DA
from pyCATHY.DA.analysis import DAConfig
from pyCATHY.DA.esmda import ESMDAConfig
from pyCATHY.DA.observations import make_data_cov

COILS = ["HCP0.32", "HCP0.71", "HCP1.18", "VCP0.32", "VCP0.71", "VCP1.18"]  # orientation and coil spacing (m)
FORWARD_MODEL = "CS"  # cumulative sensitivity, the fastest; "FSlin" solves Maxwell and returns the low-induction ECa
NOISE = 5.0           # % of the data
N_MEMBERS, N_ITER, SEED = 24, 4, 1
FOLDER = os.path.join(os.getcwd(), "EM_roots")
cathy_DA.RESERVED_CPUS = 1

#%% The true plot and its EM surveys
# ----------------------------------
os.makedirs(FOLDER, exist_ok=True)
truth = cathy_tools.CATHY(dirName=FOLDER, prj_name="truth", notebook=False)
plot.build(truth, plot.ROOT_DEPTH)
truth.run_processor(IPRT1=2, TRAFLAG=0, verbose=False)
surveys = plot.simulate_surveys(truth, COILS, NOISE, FORWARD_MODEL, SEED)

vegetation = plot.node_vegetation()
fig, axes = plt.subplots(1, 2, figsize=(9, 3.5), sharey=True)
for ax, coil in zip(axes, ("VCP0.32", "HCP1.18")):
    for name, kind, color in (("grass", plot.GRASS, "#1baf7a"), ("tree", plot.TREE, "#2a78d6")):
        ax.plot(plot.SURVEY_DAYS, [s[coil][vegetation == kind].mean() for s in surveys.values()], "o-", color=color,
                label=f"{name} nodes")
    ax.set(title=f"ECa, coil {coil}", xlabel="days after the rain")
axes[0].set_ylabel("ECa (mS/m)")
axes[0].legend()
fig.tight_layout()
plt.show()


#%% Assimilation
# --------------
# Both methods start from the same prior. The EnKF corrects the water and the root depths at every survey. ES-MDA
# corrects the root depths and the initial water from all the surveys at once, ``N_ITER`` times.
def assimilate(method):
    simu = cathy_DA.DA(dirName=FOLDER, prj_name=method, notebook=False)
    plot.build(simu, {name: prior[0] for name, prior in plot.PRIOR.items()})
    simu.create_mesh_vtk()
    simu.set_Archie_parm(porosity=[plot.POROSITY], **plot.ARCHIE)
    obs = plot.observations(surveys, os.path.join(FOLDER, method), NOISE, FORWARD_MODEL)
    make_data_cov(simu, obs, list_assimilated_obs="all", diagonal=True)
    ensemble = plot.prior_ensemble(simu, N_MEMBERS, SEED)
    options = dict(dict_obs=obs, dict_parm_pert=ensemble, list_assimilated_obs="all", parallel=True, **plot.SOLVER)
    config = DAConfig(seed=SEED, threshold_rejected=80, use_log_transformed_obs=True, psi_bounds=(-150.0, -0.01))
    names = list(plot.ROOT_DEPTH)
    if method == "enkf":
        simu.run_DA_sequential(DA_type="enkf_Evensen2009", list_parm2update=["St. var."] + names, config=config,
                               **options)
        return {n: np.array([ensemble[n]["ini_perturbation"]]
                            + [np.ravel(ensemble[n][f"update_nb{k + 1}"]) for k in range(len(surveys))]) for n in names}
    result = simu.run_DA_esmda(list_parm2update=names + ["ic"], da_config=config,
                               config=ESMDAConfig(n_iter=N_ITER, seed=SEED), **options)
    return {n: np.array([simu.transform_parameters([n], param=p[j], back=True)[0] for p in result.param_history])
            for j, n in enumerate(names)}


estimates = {method: assimilate(method) for method in ("enkf", "esmda")}

#%% Root depths
# -------------
fig, axes = plt.subplots(2, 2, figsize=(9, 6), sharey="row", sharex="col")
steps = {"enkf": [0] + plot.SURVEY_DAYS, "esmda": range(N_ITER + 1)}
for col, (method, title, label) in enumerate((("enkf", "EnKF", "days after the rain"), ("esmda", "ES-MDA", "iteration"))):
    for row, (name, true_depth) in enumerate(plot.ROOT_DEPTH.items()):
        ax, color = axes[row, col], ("#1baf7a", "#2a78d6")[row]
        members = estimates[method][name].reshape(len(steps[method]), -1)
        ax.plot(steps[method], members, color=color, lw=0.6, alpha=0.4)
        ax.plot(steps[method], members.mean(1), "o-", color=color, lw=2, label="ensemble mean")
        ax.axhline(true_depth, color="k", ls="--", label="truth")
        print(f"{title:7s}{plot.LABEL[name]:6s} true {true_depth:.2f} m, prior {members[0].mean():.2f} +/- "
              f"{members[0].std():.2f}, estimate {members[-1].mean():.3f} +/- {members[-1].std():.3f}")
        if row == 0:
            ax.set_title(title)
        else:
            ax.set_xlabel(label)
        if col == 0:
            ax.set_ylabel(f"root depth, {plot.LABEL[name]} (m)")
            ax.invert_yaxis()
axes[0, 0].legend()
fig.tight_layout()
plt.show()

#%% Checks
# --------
# Both methods must bring each root depth closer to the truth than the prior, and be more certain of it.
for method, estimate in estimates.items():
    for name, true_depth in plot.ROOT_DEPTH.items():
        first, last = (estimate[name].reshape(len(steps[method]), -1)[i] for i in (0, -1))
        assert abs(last.mean() - true_depth) < 0.5 * abs(first.mean() - true_depth), (method, name)
        assert last.std() < 0.5 * first.std(), (method, name)
