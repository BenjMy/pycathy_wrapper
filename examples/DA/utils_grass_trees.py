"""Inputs of ``plot_7_EM_roots_grass_trees.py``: a plot of grass pixels and tree pixels.

Lengths in m, times in s, unless the name says otherwise. A pixel is a cell of the CATHY grid, either grass or tree.
"""
import numpy as np
import pandas as pd

from pyCATHY.DA import mapper, perturbate
from pyCATHY.DA.observations import read_observations

# --- plot -----------------------------------------------------------------------------------------------------------
N_PIXELS, PIXEL = 8, 5.0                                  # 8 x 8 pixels of 5 m
BASE = 5.0
NODE_DEPTHS = np.r_[0, 0.025, 0.05, 0.1, 0.15, 0.2, np.arange(0.3, 1.0, 0.1), np.arange(1.0, 3.0, 0.25),
                    np.arange(3.0, 5.01, 0.5)]
GRASS, TREE = 1, 2                                        # vegetation classes; pyCATHY names them ZROOT0 and ZROOT1
ROOT_DEPTH = {"ZROOT0": 0.40, "ZROOT1": 2.50}             # the truth
LABEL = {"ZROOT0": "grass", "ZROOT1": "tree"}

# --- soil: loam of Carsel and Parrish (1988) ------------------------------------------------------------------------
POROSITY = 0.43
SOIL = {"PERMX": [2.9e-6], "PERMY": [2.9e-6], "PERMZ": [2.9e-6], "ELSTOR": [1e-5], "POROS": [POROSITY],
        "VGNCELL": [1.56], "VGRMCCELL": [0.078], "VGPSATCELL": [1 / 3.6]}
PSI_INI = -1.0
ARCHIE = {"rFluid_Archie": [5.0], "a_Archie": [1.0], "m_Archie": [2.0], "n_Archie": [2.0], "pert_sigma_Archie": [0.0]}

# --- forcing: 20 mm of rain on the first day, then a dry-down -------------------------------------------------------
RAIN = 20.0                                               # mm
ET = {GRASS: 3.0, TREE: 5.0}                              # mm/day
SURVEY_DAYS = [1, 7, 14, 21, 28]
SOLVER = dict(TRAFLAG=0, DTMIN=1e-2, DELTAT=1.0, DTMAX=7200.0, TOLUNS=1e-3)

# --- prior of the root depths: mean, standard deviation and bounds --------------------------------------------------
PRIOR = {"ZROOT0": (0.60, 0.20, 0.05, 1.5), "ZROOT1": (1.80, 0.70, 0.5, 4.5)}


def vegetation_map():
    """One grove of 4 x 4 tree pixels in the grass."""
    veg = np.full((N_PIXELS, N_PIXELS), GRASS)
    veg[2:6, 2:6] = TREE
    return veg


def node_vegetation():
    """Class of every surface node: CATHY takes the integer part of the mean class of the pixels around the node."""
    around = np.pad(vegetation_map().astype(float), 1, constant_values=np.nan)
    corners = np.stack([around[:-1, :-1], around[1:, :-1], around[:-1, 1:], around[1:, 1:]])
    return np.floor(np.nanmean(corners, axis=0)).astype(int).ravel()


def feddes_table(grass, tree):
    """Root water uptake parameters, one row per class."""
    table = pd.DataFrame({"PCANA": -0.3, "PCREF": -5.0, "PCWLT": -80.0, "ZROOT": [grass, tree], "PZ": 1.0, "OMGC": 1.0},
                         index=pd.Index([GRASS, TREE], name="Veg nb"))
    return table


def net_flux(rain=1.0, et=1.0):
    """Times (s) and net flux of every surface node at these times (m/s, + = rain), for factors on the rain and the ET."""
    times = (np.r_[0, SURVEY_DAYS] * 86400.0).tolist()
    demand = np.vectorize(ET.get)(node_vegetation())
    return times, [((RAIN * rain if t == 0 else 0.0) - et * demand) * 1e-3 / 86400 for t in times]


def build(simu, root_depth, soil=None, head=PSI_INI, rain=1.0, et=1.0):
    """Write the CATHY inputs of the plot in ``simu`` (a ``CATHY`` or ``DA`` object).

    The atmbc times are the survey times: the forcing is constant between them.

    Parameters
    ----------
    root_depth : dict
        ``ZROOT0`` (grass) and ``ZROOT1`` (tree).
    soil : pd.DataFrame, optional
        Soil properties per (zone, layer). A pixel is then a zone, numbered row by row. Default: ``SOIL`` everywhere.
    head : float or array
        Initial pressure head (m), one value or one per node.
    rain, et : float
        Factors on the rain and on the ET demand.
    """
    n_layers = len(NODE_DEPTHS) - 1
    dem = np.full((N_PIXELS, N_PIXELS), 1e-3)
    dem[-1, -1] = 0.99e-3                                 # outlet
    ones = np.ones((N_PIXELS, N_PIXELS))
    zones = ones if soil is None else np.arange(1, N_PIXELS**2 + 1).reshape(N_PIXELS, N_PIXELS)
    feddes = feddes_table(root_depth["ZROOT0"], root_depth["ZROOT1"])
    simu.update_prepo_inputs(delta_x=PIXEL, delta_y=PIXEL, DEM=dem, nstr=n_layers, base=BASE,
                             zratio=(np.diff(NODE_DEPTHS) / BASE).tolist())
    simu.update_veg_map(ones)
    simu.update_zone(zones)
    simu.update_soil(PMIN=-1e35, SPP_map=SOIL if soil is None else soil, FP_map=feddes[:1])   # one row per layer before the first run
    simu.run_preprocessor(KeepOutlet=True, verbose=False)
    simu.update_parm()
    simu.run_processor(IPRT1=3, TRAFLAG=0, verbose=False)           # mesh only
    simu.grid3d = simu.read_outputs("grid3d")

    times, flux = net_flux(rain, et)
    simu.update_ic(INDP=0 if np.ndim(head) == 0 else 1, IPOND=0, pressure_head_ini=head)
    simu.update_atmbc(HSPATM=0, IETO=1, time=times, netValue=flux)
    for no_flow in (simu.update_nansfdirbc, simu.update_nansfneubc, simu.update_sfbc):
        no_flow(no_flow=True, time=times)
    simu.update_veg_map(vegetation_map(), maxveg=TREE)
    simu.update_zone(zones)
    simu.update_soil(PMIN=-1e35, SPP_map=SOIL if soil is None else soil, FP_map=feddes)
    simu.update_parm(TIMPRTi=times, TMAX=times[-1], IPRT1=2, VTKF=0,
                     **{k: v for k, v in SOLVER.items() if k != "TRAFLAG"})


def simulate_surveys(simu, coils, noise, forward_model, seed=0, porosity=POROSITY, archie=ARCHIE):
    """EM surveys of the true states of ``simu`` with ``noise`` (%): {day: DataFrame}, one row per surface node.

    ``porosity``: one value or one per mesh node.
    """
    sw = simu.read_outputs("sw")[0]
    printed = np.asarray(sw.index, dtype=float)
    n = int(simu.grid3d["nnod"])
    xy = np.asarray(simu.grid3d["mesh3d_nodes"])[:n, :2]
    rng = np.random.default_rng(seed)
    surveys = {}
    for day in SURVEY_DAYS:
        row = np.argmin(np.abs(printed - day * 86400))
        frame = pd.DataFrame({"x": xy[:, 0], "y": xy[:, 1], "mesh_node": np.arange(n)})
        entry = {"data": frame, "coils": coils, "EMforwardModel": forward_model}
        eca, _ = mapper.map_EM_ensemble([(0, "truth", np.atleast_1d(porosity), sw.iloc[row].values)], entry, "truth", archie,
                                        simu.grid3d)
        frame[coils] = eca[0].reshape(n, len(coils)) * (1 + noise / 100 * rng.standard_normal((n, len(coils))))
        surveys[day] = frame
    return surveys


def observations(surveys, folder, noise, forward_model):
    """pyCATHY observations of the surveys, written as files that emagpy reads."""
    obs = {}
    for day, frame in surveys.items():
        path = f"{folder}/em_day{day:02d}.csv"
        frame.to_csv(path, index=False)
        obs = read_observations(obs, path, data_type="EM", data_err=noise, tA=day * 86400.0, obs_cov_type="data_err",
                                meta={"data_format": "emagpy", "data_err_unit": "percent"},
                                EMforwardModel=forward_model)
    return obs


def prior_ensemble(simu, n_members, seed, sd_archie=None):
    """Prior of the initial pressure head and of the two root depths (pyCATHY perturbation dictionary).

    ``sd_archie``: standard deviation of the Archie parameters to perturb too, by name.
    """
    mean, sd, low, high = (list(v) for v in zip(*PRIOR.values()))
    scenario = {
        "per_type": [None, None], "per_name": ["ic", "ZROOT"], "per_nom": [PSI_INI, mean], "per_mean": [PSI_INI, mean],
        "per_sigma": [0.2, sd], "per_bounds": [None, [{"min": a, "max": b} for a, b in zip(low, high)]],
        "sampling_type": ["normal", "normal"], "transf_type": [None, "log-ratio"], "listUpdateParm": ["St. var."],
    }
    for name, sd_law in (sd_archie or {}).items():
        value = ARCHIE[name][0]
        for key, entry in (("per_type", None), ("per_name", name), ("per_nom", value), ("per_mean", value),
                           ("per_sigma", sd_law), ("per_bounds", {"min": 0.5 * value, "max": 1.5 * value}),
                           ("sampling_type", "normal"), ("transf_type", None)):
            scenario[key].append(entry)
    np.random.seed(seed)
    ensemble = {}
    for p in perturbate.perturbate(simu, scenario, n_members):
        ensemble = perturbate.perturbate_parm(
            ensemble, parm=p, type_parm=p["type_parm"], mean=p["mean"], sd=p["sd"], sampling_type=p["sampling_type"],
            ensemble_size=n_members, per_type=p["per_type"], savefig=False)
    return ensemble
