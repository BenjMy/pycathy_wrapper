"""Predict the observations from the model states: pressure head, water content,
evapotranspiration and electrical data.
"""
import pyCATHY.meshtools as mt
import contextlib
import io
import numpy as np
import os 
from pyCATHY.ERT import ERT_checks
from pyCATHY.ERT import petro_Archie as Archie
from pyCATHY.importers import cathy_outputs as out_CT
import multiprocessing
from functools import partial
from scipy.spatial import cKDTree
REMOVE_CPU = 1

# ERT check reports of the last mapping(s), collected by `pop_ert_reports`
ERT_REPORTS = []


def pop_ert_reports():
    """Return and clear the ERT check reports accumulated since the last call."""
    reports = list(ERT_REPORTS)
    ERT_REPORTS.clear()
    return reports
from pyCATHY.cathy_tools import CATHY
import pandas as pd
import logging

logger = logging.getLogger(__name__)

#%%

def tensio_mapper(state,obs2map_node):
    """Predict tensiometer data: pressure head at the observed nodes.

    Parameters
    ----------
    state : list
        ``[pressure head, saturation]`` at the mesh nodes.
    obs2map_node : int or list of int
        Observed nodes.
    """
    # case: pressure head assimilation (Hx_PH)
    # -------------------------------------------------------------
    Hx_PH = state[0][obs2map_node]
    return Hx_PH


def swc_mapper(state,obs2map_node,grid3d,dem_parameters,
               SPP_ensi,console): 
    """Predict the soil water content: saturation multiplied by the porosity of the layer.

    The porosity is the one of soil zone 1: other zones are not supported.

    Parameters
    ----------
    state : list
        ``[pressure head, saturation]`` at the mesh nodes.
    obs2map_node : int or list of int
        Observed nodes.
    grid3d : np.ndarray
        Coordinates of the mesh nodes.
    dem_parameters : dict
        ``simu.dem_parameters``.
    SPP_ensi : pd.DataFrame
        Soil properties of the member.
    console
        Not used.
    """
    # find porosity associated to mesh node position
    # ----------------------------------------------
    # obs2map_node is a single node id (int) or a list of node ids
    xyz_swc = grid3d[np.atleast_1d(obs2map_node)[0]]
    ltop, lbot = mt.get_layer_depths(dem_parameters)
    idlayer_swc = np.where(abs(xyz_swc[2])>ltop)[0]
    
    porosity_swc = SPP_ensi.xs((1,idlayer_swc[0]),
                               level=('zone', 'layer')
                               )['POROS'].values
    
    logger.debug("Transform sat to SWC with porosity=%s", porosity_swc)
    logger.debug(
        "swc_mapper: different porosity zones are not supported, "
        "only the layer porosity of zone 1 is considered"
    )
    Hx_SW = state[1][obs2map_node] * porosity_swc
    return Hx_SW


def ET_mapper(obs2map_node,
              console,
              path_fwd_CATHY
              ):
    """Predict the actual evapotranspiration at the observed nodes, at the last output time.

    Parameters
    ----------
    obs2map_node : int or list of int
        Observed surface nodes.
    console
        Not used.
    path_fwd_CATHY : str
        Folder of the member, with its ``fort.777`` file.
    """
    # Atmact-vf(13) : Actual infiltration (+ve) or exfiltration (-ve) at atmospheric BC nodes as a volumetric flux [L^3/T]
    # Atmact-v (14) : Actual infiltration (+ve) or exfiltration (-ve) volume [L^3]
    # Atmact-r (15) : Actual infiltration (+ve) or exfiltration (-ve) rate [L/T]
    # Atmact-d (16) : Actual infiltration (+ve) or exfiltration (-ve) depth [L]
    # console.print(f"Read actual ET on node {obs2map_node}")

    df_fort777 = out_CT.read_fort777(os.path.join(path_fwd_CATHY,
                                                  'fort.777'),
                                      )
    df_fort777 = df_fort777.set_index('time_sec')                    
    t_ET = df_fort777.index.unique()
    # print('here I''m taking the wrong time no? ' + str(t_ET[-1]))
    Hx_ET = df_fort777.loc[t_ET[-1]].iloc[obs2map_node]['ACT. ETRA']
    return Hx_ET
                    
#%% ERT mapping

def _add_2_ensemble_Hx(Hx, Hx_2add):
    """
    Store in an array predicted value for all ensembles and all assimilation times
    """
    try:
        Hx.append(Hx_2add)
    except AttributeError:  # e.g. a numpy array has no append
        Hx = list(Hx)
        Hx.append(Hx_2add)
    return Hx


#%% EM mapping

# forward models of emagpy: cumulative sensitivity, Maxwell with the low-induction ECa, Maxwell with the exact ECa
EM_FORWARD_MODELS = ("CS", "FSlin", "FSeq")


def _column_nodes(mesh3d_nodes):
    """Mesh nodes of every surface node, from the surface down: (n_surface, n_layers + 1) array of node ids.

    CATHY numbers the nodes layer by layer from the surface, in the same order in every layer.
    """
    xyz = np.asarray(mesh3d_nodes, dtype=float)
    n_surface = len(np.unique(xyz[:, :2], axis=0))
    ids = np.arange(len(xyz))
    if len(xyz) % n_surface == 0:
        columns = ids.reshape(-1, n_surface).T
        if np.array_equal(xyz[columns[:, 0], :2], xyz[columns[:, -1], :2]) and np.all(np.diff(xyz[columns, 2]) < 0):
            return columns
    raise ValueError("EM: the mesh nodes are not numbered layer by layer from the surface down, as CATHY does.")


def build_forward_profiles(sw_nodes: np.ndarray,
                           mesh3d_nodes: np.ndarray,
                           var: str = "EC",
                           surface_nodes=None):
    """
    Build the layered 1D profiles below surface nodes from a value per mesh node.

    The value of a node holds halfway to the nodes above and below it, so the layer limits are the mid-depths
    between nodes.

    Parameters
    ----------
    sw_nodes : np.ndarray, shape (nnodes,)
        Array of SW or EC values at each node.
    mesh3d_nodes : np.ndarray, shape (nnodes, 3)
        Node coordinates, columns: [x, y, z].
    var : str
        Name of the variable (for labeling, not used in calculations).
    surface_nodes : array of int, optional
        Surface nodes to build a profile for, in this order. Default: all of them, sorted by x then y.

    Returns
    -------
    depths : list of np.ndarray, shape (1, n_layers)
        Depth of the bottom of every layer but the last one, for each profile.
    conds : list of np.ndarray, shape (1, n_layers + 1)
        Value of every layer, for each profile.
    xy_coords : list of tuple
        List of (x, y) coordinates corresponding to each profile.
    """
    xyz = np.asarray(mesh3d_nodes, dtype=float)
    values = np.asarray(sw_nodes, dtype=float)
    columns = _column_nodes(xyz)
    if surface_nodes is None:
        surface_nodes = np.lexsort((xyz[columns[:, 0], 1], xyz[columns[:, 0], 0]))
    columns = columns[np.asarray(surface_nodes, dtype=int)]
    z = xyz[columns, 2]
    node_depth = z[:, :1] - z
    limits = (node_depth[:, 1:] + node_depth[:, :-1]) / 2
    depths = [row.reshape(1, -1) for row in limits]
    conds = [row.reshape(1, -1) for row in values[columns]]
    xy_coords = [(float(x), float(y)) for x, y in xyz[columns[:, 0], :2]]
    return depths, conds, xy_coords


def em_surface_nodes(data, mesh3d_nodes):
    """Surface node below every row of an EM survey (a position), whatever the number and order of the rows.

    The column ``mesh_node`` is used when the survey has one. Otherwise the nearest surface node is taken from the
    columns ``x`` and ``y``, which must be in the coordinates of the mesh.
    """
    xyz = np.asarray(mesh3d_nodes, dtype=float)
    n_surface = len(_column_nodes(xyz))
    if "mesh_node" in data:
        nodes = np.asarray(data["mesh_node"], dtype=float)
        if not np.all((nodes >= 0) & (nodes < n_surface) & (nodes == np.round(nodes))):
            raise ValueError(f"EM: the column 'mesh_node' must hold surface nodes (0 to {n_surface - 1}).")
        return nodes.astype(int)
    if "x" not in data or "y" not in data:
        raise ValueError("EM: the survey needs a column 'mesh_node', or the columns 'x' and 'y'.")
    tree = cKDTree(xyz[:n_surface, :2])
    distance, nodes = tree.query(np.column_stack([data["x"], data["y"]]).astype(float))
    spacing = tree.query(xyz[:n_surface, :2], k=2)[0][:, 1].max() if n_surface > 1 else np.inf
    # half the diagonal of a square cell is the farthest a point of the mesh can be from its nearest node
    if not np.all(distance <= 0.75 * spacing):
        raise ValueError(
            f"EM: {int(np.sum(~(distance <= 0.75 * spacing)))} positions lie outside the mesh (farthest: "
            f"{np.max(distance):.3g} from the nearest node). Give 'x' and 'y' in the coordinates of the mesh, or a "
            "column 'mesh_node'."
        )
    return nodes


def em_forward(conductivity, depths, coils, forward_model="FSlin", noise=0.0):
    """Apparent conductivity (mS/m) of layered 1D profiles, computed by emagpy: (n_profiles, n_coils) array.

    Parameters
    ----------
    conductivity : array (n_profiles, n_layers + 1)
        Conductivity of the layers (mS/m).
    depths : array (n_profiles, n_layers)
        Depth of the bottom of every layer but the last one (m).
    coils : list of str
        Coil names of emagpy: orientation and spacing (m), e.g. ``HCP0.32``. The frequency (Hz) and the height above
        the ground (m) can follow: ``HCP1.48f10000h0.5``. Without them emagpy takes 30 kHz and 0 m.
    forward_model : {"CS", "FSlin", "FSeq"}
        ``CS``: cumulative sensitivity (McNeill 1980), by far the fastest. ``FSlin``: Maxwell, with the ECa of the low
        induction number formula, what most instruments report. ``FSeq``: Maxwell, with the ECa of the uniform soil
        that gives the same reading.
    noise : float
        Random relative noise added to the prediction (%).
    """
    if forward_model not in EM_FORWARD_MODELS:
        raise ValueError(f"EM: unknown forward model {forward_model!r}; use one of {', '.join(EM_FORWARD_MODELS)}.")
    try:
        from emagpy import Problem
    except ImportError as exc:
        raise ImportError("EM observations need emagpy: pip install emagpy") from exc
    problem = Problem()
    problem.setModels([np.atleast_2d(depths)], [np.atleast_2d(conductivity)])
    with contextlib.redirect_stdout(io.StringIO()):  # emagpy prints a line per call
        eca = problem.forward(forwardModel=forward_model, coils=list(coils), noise=noise / 100)[0]
    return eca.to_numpy(dtype=float)


def _em_forward_task(task):
    return em_forward(*task)


def map_EM_ensemble(members, entry, project_name, Archie_parms, grid3d, count_DA_cycle=0, parallel=False):
    """Predicted EM survey of several states (Archie law, then 1D forward model): list of flat arrays, one per state.

    Parameters
    ----------
    members : list of tuple
        ``(member number from 0, folder of the member, nodal porosity, nodal saturation)``. A saturation of None is
        read from the last time of the ``output/sw`` file of the member.
    entry : dict
        The observation (``read_observations(..., data_type="EM")``): ``data``, ``coils`` and the optional
        ``EMforwardModel`` and ``fwdEMnoise``.
    parallel : bool
        Compute the states in parallel.

    Returns
    -------
    predictions, df_Archie : lists, one item per member. A prediction follows the data: row by row, all the coils of a
        row together.
    """
    nodes = em_surface_nodes(entry["data"], grid3d["mesh3d_nodes"])
    once, back = np.unique(nodes, return_inverse=True)  # rows above the same node share one profile
    model = entry.get("EMforwardModel", "FSlin")
    noise = float(entry.get("fwdEMnoise") or 0.0)
    tasks, archie = [], []
    for ens_nb, path, porosity, saturation in members:
        given = {} if saturation is None else {"df_sw": pd.Series(np.asarray(saturation, dtype=float))}
        resistivity, df_Archie, _ = Archie.SW_2_ER0_DA(
            project_name, Archie_parms, porosity, {}, path, DA_cnb=count_DA_cycle, Ens_nbi=ens_nb, **given
        )
        df_Archie["OL"] = np.ones(len(df_Archie["time"])) * False
        depths, conds, _ = build_forward_profiles(
            1000.0 / np.asarray(resistivity, dtype=float), grid3d["mesh3d_nodes"], surface_nodes=once
        )
        # the noise is drawn below, in this process: the workers would all draw the same one
        tasks.append((np.vstack(conds), np.vstack(depths), list(entry["coils"]), model))
        archie.append(df_Archie)

    workers = min(len(tasks), max(1, multiprocessing.cpu_count() - REMOVE_CPU))
    if parallel and workers > 1 and model != "CS":  # CS takes less time than starting the workers
        with multiprocessing.Pool(processes=workers) as pool:
            eca = pool.map(_em_forward_task, tasks, chunksize=1)
    else:
        eca = [_em_forward_task(task) for task in tasks]
    predictions = [e[back.ravel()].ravel() for e in eca]
    if noise:
        predictions = [p * (1 + noise / 100 * np.random.randn(p.size)) for p in predictions]
    return predictions, archie


def _map_EM(
             dict_obs, 
             project_name,
             Archie_parms,
             count_DA_cycle,
             path_fwd_CATHY, 
             ens_nb, 
             POROS_mesh_nodes_ensi,
             grid3d,
             sensor="EM",
             **kwargs
             ):
    """
    Mapping of state variable to observation (predicted), for the last state of one member
    EM using pedophysical transformation H (see `map_EM_ensemble`)
    """
    entry = list(dict_obs.values())[count_DA_cycle][sensor]
    predictions, archie = map_EM_ensemble(
        [(ens_nb, path_fwd_CATHY, POROS_mesh_nodes_ensi, None)],
        entry, project_name, Archie_parms, grid3d, count_DA_cycle,
    )
    return predictions[0], archie[0]


#%% ERT mapping, whole ensemble

def _map_ERT_parallel_DA(
                        dict_obs,
                        ENS_times,
                        ERT_meta_dict,
                        key_time,
                        path_fwd_CATHY_list,
                        DA_cnb,
                        project_name,
                        Archie_parms,
                        POROS_nodes_ensi_list,
                        time_ass=None,
                        light=False,
                    ):
    """
    Parallel mapping of ERT data using pedophysical transformation H

    ``time_ass`` (optional): row of the member ``output/sw`` file to map, instead of the last
    one (the default, used by the sequential DA). Used by the smoother (ES-MDA), which maps the
    state of every survey time from one simulation of the whole period.
    """
    Hx_ERT_ens = []

    # freeze fixed arguments of Archie.SW_2_ERT_ERa_DA
    # -----------------------------------------------------------------
    # print("POROS_nodes_ensi shape:", np.shape(POROS_nodes_ensi))
    # print("fwd_path shape:", np.shape(path_fwd_CATHY_list))

    # forward noise settings stored with the observations (otherwise the
    # forward model silently falls back to its own default of 5 %)
    _ert_cfg = key_time[1]["ERT"]
    _fwd_noise = {k: _ert_cfg[k] for k in ("fwdNoiseLevel", "fwdNoiseAbs") if k in _ert_cfg}
    logger.debug("ERT forward noise settings passed to simulate_ERT: %s", _fwd_noise)
    if time_ass is not None:  # default: nothing added, the forward reads the last time
        _fwd_noise = {**_fwd_noise, "time_ass": int(time_ass)}
    if light:  # do not write the resistivity maps of the members
        _fwd_noise = {**_fwd_noise, "light": True}

    ERTmapping_args = partial(
                                Archie.SW_2_ERT_ERa_DA,
                                project_name,
                                Archie_parms,
                                POROS_nodes_ensi_list,
                                ERT_meta_dict,
                                DA_cnb=DA_cnb,
                                savefig=False,
                                noise_level=ERT_meta_dict["data_err"],  # kwargs
                                dict_ERT=key_time[1]["ERT"],  #  kwargs
                                # drawn here, in the parent process: each member then has its own
                                # noise, reproducible with np.random.seed (config.seed)
                                noise_seed=int(np.random.randint(2**31 - 1)),
                                **_fwd_noise,
                            )

    # // run using ensemble subfolders path as a list
    # -----------------------------------------------------------------
    with multiprocessing.Pool(processes=multiprocessing.cpu_count()-REMOVE_CPU) as pool:
        results_mapping = pool.map(ERTmapping_args, 
                                   path_fwd_CATHY_list
                                   )

    Archie_df = []
    for ens_i in range(len(path_fwd_CATHY_list)):
        df_Archie2add = results_mapping[ens_i][1]
        df_Archie2add["OL"] = np.zeros(len(df_Archie2add))
        Hx_ERT_ens_i = results_mapping[ens_i][0]
        mesh2test = results_mapping[ens_i][2]

        
        Archie_df = _add_2_ensemble_Archie(Archie_df,df_Archie2add)

        if "pygimli" in dict_obs[key_time[0]]["ERT"]["data_format"]:
            Hx_ERT_ens = _add_2_ensemble_Hx(Hx_ERT_ens, Hx_ERT_ens_i["rhoa"])
        else:
            Hx_ERT_ens = _add_2_ensemble_Hx(Hx_ERT_ens, Hx_ERT_ens_i["resist"])

    # checks: member reports (from the workers) + consistency of the whole ensemble
    ens_ids = [int(os.path.split(p)[-1].split("_", 1)[1]) for p in path_fwd_CATHY_list]
    preds = [res[0] for res in results_mapping]
    ens_report = ERT_checks.check_ensemble_forward(
        preds,
        obs_df=ERT_meta_dict.get("data"),
        ens_ids=ens_ids,
        name=f"ERT ensemble DA cycle {DA_cnb}",
    ).warn()
    logger.info(
        "ERT forward ensemble, DA cycle %s: %d members | checks: %s",
        DA_cnb,
        len(preds),
        ens_report.summary(),
    )
    ERT_REPORTS.append(
        {
            "cycle": DA_cnb,
            "members": {
                ens_id: pred.attrs.get("ert_check") for ens_id, pred in zip(ens_ids, preds)
            },
            "ensemble": ens_report.to_dict(),
        }
    )

    return Hx_ERT_ens, Archie_df, mesh2test



def _add_2_ensemble_Archie(Archie_df, df_Archie_2add):
    """
    Append Archie relationship data for a specific ensemble and time step to the main ensemble DataFrame.

    This function concatenates a new DataFrame (`df_Archie_2add`) containing Archie-related
    simulation or assimilation results to an existing ensemble-level DataFrame (`Archie_df`).
    If `Archie_df` is empty, it initializes it with the appropriate columns.

    Parameters
    ----------
    Archie_df : pd.DataFrame
        DataFrame containing existing Archie relationship entries with columns:
        ["time", "ens_nb", "sw", "ER_converted", "OL"].

    df_Archie_2add : pd.DataFrame
        New data to append, structured with the same columns as `Archie_df`.

    Returns
    -------
    pd.DataFrame
        Updated `Archie_df` with the new entries from `df_Archie_2add` appended.
    """

    if len(Archie_df) == 0:
        Archie_df = pd.DataFrame(
            columns=["time", "ens_nb", "sw", "ER_converted", "OL"]
        )
    Archie_df = pd.concat([Archie_df, df_Archie_2add])
    
    return Archie_df
    
def _map_ERT_parallel(
                        dict_obs,
                        count_DA_cycle,
                        project_name,
                        Archie_parms,
                        POROS_nodes_ensi_list,
                        path_fwd_CATHY_list,
                        list_assimilated_obs="all",
                        default_state="psi",
                        verbose=False,
                        **kwargs,
                    ):
    
                                                            
    """Mapping of state variable to observation (predicted) ERT using pedophysical transformation H,
    // run using ensemble subfolders path as a list
    """

    savefig = False
    if "savefig" in kwargs:
        savefig = kwargs["savefig"]
    ENS_times = []
    if "ENS_times" in kwargs:
        ENS_times = kwargs["ENS_times"]
    DA_cnb = []
    if "DA_cnb" in kwargs:
        DA_cnb = kwargs["DA_cnb"]
    time_ass = kwargs.get("time_ass")  # None: last output time (sequential DA)

    # search key value to identify time and method
    tuple_list_obs = list(dict_obs.items())
    key_time = tuple_list_obs[count_DA_cycle]
    
    # Load ERT metadata information form obs dict
    # -------------------------------------------
    ERT_meta_dict = _parse_ERT_metadata(key_time)
    Hx_ERT_ens, df_Archie, mesh2test = _map_ERT_parallel_DA(
                                                dict_obs,
                                                ENS_times,
                                                ERT_meta_dict,
                                                key_time,
                                                path_fwd_CATHY_list,
                                                DA_cnb,
                                                project_name,
                                                Archie_parms,
                                                POROS_nodes_ensi_list,
                                                time_ass=time_ass,
                                                light=kwargs.get("light", False),
                                            )
    prediction_ERT = np.vstack(Hx_ERT_ens).T

    return prediction_ERT, df_Archie, mesh2test


def _parse_ERT_metadata(key_value):
    """
    Extract ERT metadata information form obs dict
    """
    ERT_meta_dict = {}
    ERT_meta_dict["forward_mesh_vtk_file"] = key_value[1]["ERT"][
        "forward_mesh_vtk_file"
    ]
    
    for kk in key_value[1]["ERT"].keys():
        if 'filename' in kk:
            ERT_meta_dict["pathERT"] = os.path.split(key_value[1]["ERT"]["filename"])[0]
        else:
            ERT_meta_dict[kk]= key_value[1]["ERT"][kk]

    return ERT_meta_dict


