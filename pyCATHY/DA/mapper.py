"""Predict the observations from the model states: pressure head, water content,
evapotranspiration and electrical data.
"""
import pyCATHY.meshtools as mt
import numpy as np
import os 
from pyCATHY.ERT import ERT_checks
from pyCATHY.ERT import petro_Archie as Archie
from pyCATHY.importers import cathy_outputs as out_CT
import multiprocessing
from functools import partial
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


def build_forward_profiles(sw_nodes: np.ndarray,
                           mesh3d_nodes: np.ndarray,
                           var: str = "EC"):
    """
    Build depths and conductivity arrays for all (x, y) columns from 3D node data.

    Parameters
    ----------
    sw_nodes : np.ndarray, shape (nnodes,)
        Array of SW or EC values at each node.
    mesh3d_nodes : np.ndarray, shape (nnodes, 3)
        Node coordinates, columns: [x, y, z].
    var : str
        Name of the variable (for labeling, not used in calculations).

    Returns
    -------
    depths : list of np.ndarray
        List of layer thicknesses for each (x, y) column.
    conds : list of np.ndarray
        List of conductivity arrays for each (x, y) column.
    xy_coords : list of tuple
        List of (x, y) coordinates corresponding to each profile.
    """

    depths = []
    conds = []
    xy_coords = []

    # extract x, y, z
    x_nodes = mesh3d_nodes[:, 0]
    y_nodes = mesh3d_nodes[:, 1]
    z_nodes = mesh3d_nodes[:, 2]

    # get unique (x, y) pairs
    xy_unique = np.unique(np.column_stack([x_nodes, y_nodes]), axis=0)

    for x, y in xy_unique:
        # mask for nodes at this (x, y)
        mask = (x_nodes == x) & (y_nodes == y)
        z_profile = z_nodes[mask]
        cond_profile = sw_nodes[mask]

        # sort so that surface is first (highest z)
        sort_idx = np.argsort(-z_profile)  # descending
        z_sorted = z_profile[sort_idx]
        cond_sorted = cond_profile[sort_idx]

        nz = len(cond_sorted)

        if nz == 1:
            depths.append(np.array([]).reshape(1, -1))
            conds.append(cond_sorted.reshape(1, -1))
        else:
            # interface depths = difference from surface to next layers
            z_surface = z_sorted[0]
            depth_interfaces = np.abs(z_surface - z_sorted[1:])  # (nz-1,)
            depths.append(depth_interfaces.reshape(1, -1))
            conds.append(cond_sorted.reshape(1, -1))

        xy_coords.append((float(x), float(y)))

    return depths, conds, xy_coords

    
  
def _map_EM(
             dict_obs, 
             project_name,
             Archie_parms,
             count_DA_cycle,
             path_fwd_CATHY, 
             ens_nb, 
             POROS_mesh_nodes_ensi,
             grid3d,
             **kwargs
             ):
   
    """
    Mapping of state variable to observation (predicted)
    EM using pedophysical transformation H
    """
    
    # search key value to identify time and method
    # --------------------------------------------
    tuple_list_obs = list(dict_obs.items())
    key_time = tuple_list_obs[count_DA_cycle]
    
    #%%
    # Load ERT metadata information form obs dict
    # -------------------------------------------
    EM_meta_dict = _parse_EM_metadata(key_time)
    EM_meta_dict.keys()
    
    ER_converted_ti, df_Archie, sw_nodes =   Archie.SW_2_ER0_DA(
                                            project_name,
                                            Archie_parms,
                                            POROS_mesh_nodes_ensi,
                                            EM_meta_dict,
                                            path_fwd_CATHY,
                                            DA_cnb=count_DA_cycle,  # kwargs
                                            Ens_nbi=ens_nb,  # kwargs
                                            # savefig=savefig,  # kwargs
                                            noise_level=EM_meta_dict["data_err"],  # kwargs
                                        )
    df_Archie["OL"] = np.ones(len(df_Archie["time"])) * False
    EC_converted_ti_mS_m = (1.0 / ER_converted_ti) * 1000
    
    # EC_converted_ti_mS_m stats:
    #   min = 21.94 mS/m
    #   max = 70.94 mS/m
      
    # print("ER_converted_ti stats:")
    # print(f"  min = {ER_converted_ti.min():.2f} Ohm.m")
    # print(f"  max = {ER_converted_ti.max():.2f} Ohm.m")
      
    logger.debug(
        "EC converted: min = %.2f mS/m, max = %.2f mS/m",
        EC_converted_ti_mS_m.min(),
        EC_converted_ti_mS_m.max(),
    )


    logger.debug("Build forward EM model")
    depths, conds, xy_coords = build_forward_profiles(EC_converted_ti_mS_m, 
                                                      grid3d['mesh3d_nodes'],
                                                      var="EC")
    
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            "depths: min = %.2f m, max = %.2f m",
            np.array(depths).min(),
            np.array(depths).max(),
        )
    

    from emagpy import Problem
    k = Problem()
    k.setModels(depths,conds)
    
    logger.debug("Forward EM model")
    # dfsFSeq = k.forward(forwardModel='FSeq', coils=coils, noise=5)
    EM_fwd_model_array = k.forward(forwardModel='FSlin',
                         coils=EM_meta_dict["coils"],
                         noise=EM_meta_dict["fwdEMnoise"]/100
                         # noise=0
                         )
    
    # EM_fwd_model_array = k.forward(forwardModel='CS',
    #                      coils=EM_meta_dict["coils"],
    #                      # noise=EM_meta_dict["fwdEMnoise"]
    #                      noise=0
    #                      )
    # depths[0]
    # conds[0]
    # EM_fwd_model_array[0]
    # np.shape(dfsFSlin)
    EM_fwd_model_2darray = np.vstack(EM_fwd_model_array)
    EM_fwd_model_1darray = np.hstack(EM_fwd_model_2darray)

    return EM_fwd_model_1darray, df_Archie
 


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


def _parse_EM_metadata(key_value):
    """
    Extract EM metadata information form obs dict
    """
    EM_meta_dict = {}
    
    for kk in key_value[1]["EM"].keys():
        if 'filename' in kk:
            EM_meta_dict["pathEM"] = os.path.split(key_value[1]["EM"]["filename"])[0]
        else:
            EM_meta_dict[kk]= key_value[1]["EM"][kk]

    return EM_meta_dict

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


