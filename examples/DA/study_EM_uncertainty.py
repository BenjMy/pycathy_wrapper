"""Root depth of grass and trees from EM surveys, with an uncertain plot.

``plot_7_EM_roots_grass_trees.py`` is an easy case: only the root depths and the mean starting water are unknown. Here
the true plot also has a heterogeneous soil, an uneven starting water, another Archie law, another rain and ET, and
coils with a gain and an offset (``utils_em_uncertainty.py``). The assimilation (``--members``) either

- ignores them: ``plain``;
- gives every member its own realisation of them: ``uncertain``;
- keeps the plain members and puts their effect on the data in the observation error: ``errormodel``. The covariance
  comes from ``N_ERROR`` runs of uncertain plots with the prior root depths. The same error returns in every survey, so
  the covariance of each survey is multiplied by the number of surveys.

    python study_EM_uncertainty.py --truth soil water --members plain --method enkf --seed 1

writes ``EM_uncertainty/<run>.npz``. One run takes a few minutes on 4 cores.
"""
import argparse
import multiprocessing
import os
import shutil

import numpy as np

import utils_em_uncertainty as uncertain
import utils_grass_trees as plot
from pyCATHY import cathy_tools
from pyCATHY.DA import cathy_DA, mapper
from pyCATHY.DA.analysis import DAConfig
from pyCATHY.DA.esmda import ESMDAConfig
from pyCATHY.DA.observations import make_data_cov

COILS = ["HCP0.32", "HCP0.71", "HCP1.18", "VCP0.32", "VCP0.71", "VCP1.18"]
FORWARD_MODEL = "CS"
NOISE = 5.0                                               # %, independent between positions, coils and surveys
FOLDER = os.path.join(os.getcwd(), "EM_uncertainty")
N_ERROR = 96                                              # realisations behind the covariance of ``errormodel``
ARCHIE_KEYS = list(uncertain.SD_ARCHIE)


def simulated_surveys(sources, seed, root_depth=plot.ROOT_DEPTH, noise=NOISE, stream=0):
    """Run an uncertain plot and its EM surveys: {day: DataFrame}. ``stream`` 0 is the true plot of ``seed``."""
    truth = uncertain.draw(sources, len(COILS), stream, seed)
    simu = cathy_tools.CATHY(dirName=FOLDER, prj_name=f"truth_{stream}_{seed}_{os.getpid()}",
                             notebook=False)
    head = plot.PSI_INI if truth.head is None else plot.PSI_INI * truth.head
    plot.build(simu, root_depth, truth.soil, head, truth.rain, truth.et)
    simu.run_processor(IPRT1=2, TRAFLAG=0, verbose=False)
    porosity = plot.POROSITY
    if truth.soil is not None:
        simu.create_mesh_vtk()
        _, porosity = simu.map_prop_2mesh_markers("POROS", truth.soil["POROS"].to_list(), to_nodes=False)
    archie = {**plot.ARCHIE, **{k: [v] for k, v in truth.archie.items()}}
    surveys = plot.simulate_surveys(simu, COILS, noise, FORWARD_MODEL, seed, porosity=porosity, archie=archie)
    for frame in surveys.values():
        frame[COILS] = np.maximum(frame[COILS] * truth.gain + truth.offset, 0.5)
    shutil.rmtree(os.path.join(FOLDER, simu.project_name), ignore_errors=True)
    return surveys


def _error_realisation(task):
    sources, j = task
    surveys = simulated_surveys(sources, j, {k: prior[0] for k, prior in plot.PRIOR.items()}, noise=0.0, stream=2)
    return np.array([np.log(s[COILS].to_numpy()).ravel() for s in surveys.values()])


def model_errors(sources):
    """ln ECa of the uncertain realisations: (realisation, survey, datum). Computed once per set of sources."""
    path = os.path.join(FOLDER, f"errors_{'_'.join(sources)}.npy")
    if not os.path.exists(path):
        with multiprocessing.Pool(multiprocessing.cpu_count(), maxtasksperchild=8) as pool:
            errors = np.array(pool.map(_error_realisation, [(sources, j) for j in range(N_ERROR)], chunksize=1))
        np.save(path, errors)
    return np.load(path)


def run(sources, members, method, seed, n_members=32, n_iter=4):
    """Assimilate the surveys of the true plot. Returns the root depths at every step and diagnostics."""
    known = sources if members == "uncertain" else []
    cathy_DA.RESERVED_CPUS = 0
    name = f"{method}_{seed}_{os.getpid()}"
    os.makedirs(FOLDER, exist_ok=True)
    surveys = simulated_surveys(sources, seed)

    simu = uncertain.UncertainPlot(dirName=FOLDER, prj_name=name, notebook=False)
    simu.members = [uncertain.draw(known, len(COILS), 1, seed, j) for j in range(n_members)] if known else ()
    simu.smoother = method == "esmda"
    plot.build(simu, {k: prior[0] for k, prior in plot.PRIOR.items()},
               uncertain.soil_table() if "soil" in known else None)
    simu.create_mesh_vtk()
    simu.set_Archie_parm(porosity=[plot.POROSITY], **{k: list(v) for k, v in plot.ARCHIE.items()})
    obs = plot.observations(surveys, os.path.join(FOLDER, name), NOISE, FORWARD_MODEL)
    make_data_cov(simu, obs, list_assimilated_obs="all", diagonal=True)
    if "instrument" in known:
        simu.stacked_data_cov = [uncertain.data_covariance(s[COILS].to_numpy(), NOISE) for s in surveys.values()]
    if members == "errormodel":
        errors = model_errors(sources)
        simu.stacked_data_cov = []
        for k, survey in enumerate(surveys.values()):
            d = survey[COILS].to_numpy().ravel()
            relative = len(surveys) * uncertain.model_error_covariance(errors[:, k])
            simu.stacked_data_cov.append(np.outer(d, d) * (relative + (NOISE / 100) ** 2 * np.eye(d.size)))
    ensemble = plot.prior_ensemble(simu, n_members, seed, uncertain.SD_ARCHIE if "archie" in known else {})

    names = list(plot.ROOT_DEPTH) + (ARCHIE_KEYS if "archie" in known else [])
    options = dict(dict_obs=obs, dict_parm_pert=ensemble, list_assimilated_obs="all", parallel=True, **plot.SOLVER)
    config = DAConfig(seed=seed, threshold_rejected=80, use_log_transformed_obs=True, psi_bounds=(-150.0, -0.01))
    out = {}
    if method == "enkf":
        simu.run_DA_sequential(DA_type="enkf_Evensen2009", list_parm2update=["St. var."] + names, config=config,
                               **options)
        for n in names:
            out[n] = np.array([ensemble[n]["ini_perturbation"]] + [np.ravel(ensemble[n][f"update_nb{k + 1}"])
                                                                   for k in range(len(surveys))], dtype=float)
        out["valid"] = len(simu.ens_valid)
    else:
        result = simu.run_DA_esmda(list_parm2update=names + ["ic"], da_config=config,
                                   config=ESMDAConfig(n_iter=n_iter, seed=seed), **options)
        for j, n in enumerate(names):
            out[n] = np.array([simu.transform_parameters([n], param=p[j], back=True)[0] for p in result.param_history],
                              dtype=float)
            out[n][:, ~result.valid] = np.nan
        out["valid"], out["misfit"] = int(result.valid.sum()), np.array(result.misfit_history, dtype=float)
    os.chdir(os.path.dirname(FOLDER))
    shutil.rmtree(os.path.join(FOLDER, name), ignore_errors=True)
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--truth", nargs="*", default=list(uncertain.SOURCES), choices=uncertain.SOURCES,
                   help="what is uncertain in the true plot (default: everything)")
    p.add_argument("--members", default="uncertain", choices=("plain", "uncertain", "errormodel"))
    p.add_argument("--method", default="enkf", choices=("enkf", "esmda"))
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()
    sources = [s for s in uncertain.SOURCES if s in a.truth]
    result = run(sources, a.members, a.method, a.seed)
    run_name = f"{'_'.join(sources) or 'none'}-{a.members}-{a.method}-s{a.seed}"
    np.savez(os.path.join(FOLDER, run_name + ".npz"), **result)
    for key, true_depth in plot.ROOT_DEPTH.items():
        last = result[key][-1]
        print(f"RESULT {run_name} {plot.LABEL[key]:5s} true {true_depth:.2f} estimate {np.nanmean(last):.3f} "
              f"+/- {np.nanstd(last):.3f} members {result['valid']}")
