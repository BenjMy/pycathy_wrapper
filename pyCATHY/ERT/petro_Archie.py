"""Convert the saturation of the CATHY mesh to electrical resistivity with Archie's law."""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv
import logging

from pyCATHY import meshtools as mt
from pyCATHY.ERT import ERT_checks
from pyCATHY.ERT import simulate_ERT as simuERT
from pyCATHY.importers import cathy_outputs as out_CT
from pyCATHY.meshtools import CATHY_2_pg, CATHY_2_Resipy
from pyCATHY.petro import Archie_resistivity

logger = logging.getLogger(__name__)

# parameters of the law, with one value or one value per ensemble member (the porosity is apart: it
# is read per node from the soil file of the member)
_ARCHIE_LAW_PARMS = ("rFluid_Archie", "a_Archie", "m_Archie", "n_Archie", "pert_sigma_Archie")


def get_sw_ens_i(path_fwd_CATHY, **kwargs):
    """Return sw array for a given ensemble (if ensemble exist)"""
    # Get the state vector from kwargs if existing otherwise read output
    # ------------------------------------------------------------------------
    if "df_sw" in kwargs:
        df_sw = kwargs["df_sw"]
    else:
        df_sw, _ = out_CT.read_sw(os.path.join(path_fwd_CATHY, "output/sw"))
        # case of open Loop where df_sw is list of nb of assimilation time length
        # -------------------------------------------------------------------
        if "time_ass" in kwargs:
            time_ass = kwargs["time_ass"]
            df_sw = df_sw.iloc[time_ass, :]
        # case of sequential assimilation
        # -------------------------------------------------------------------
        else:
            df_sw =  df_sw.iloc[-1, :]  # take the last time
            # (in case the sw file contains intermediate times for plotting observations)
    return df_sw.values


def check_archie_lengths(ArchieParms, n_members=None):
    """Check that the Archie parameters can be read as "one value" or "one value per member".

    Parameters
    ----------
    ArchieParms : dict
        Archie parameters (see ``DA.set_Archie_parm``). The porosity is not checked: the one of the
        soil files is used.
    n_members : int, optional
        Size of the ensemble. Without it, only the lengths are compared with each other.

    Raises
    ------
    ValueError
        If a list has another length, for example one value per soil.
    """
    lengths = {p: np.size(ArchieParms[p]) for p in _ARCHIE_LAW_PARMS if p in ArchieParms}
    several = {p: size for p, size in lengths.items() if size != 1}
    if n_members is None:
        ok = len(set(several.values())) <= 1 and 0 not in several.values()
    else:
        ok = all(size == n_members for size in several.values())
    if not ok:
        ensemble = "" if n_members is None else f" ({n_members} members)"
        raise ValueError(
            f"Archie parameters: give one value, or one value per ensemble member{ensemble}. "
            f"Number of values received: {several}. One value per soil is not supported yet."
        )


def get_Archie_ens_i(ArchieParms, Ens_nb):
    """Archie parameters of one ensemble member, each as a list of one value.

    A parameter with a single value is shared by all the members.
    """
    check_archie_lengths(ArchieParms)
    ArchieParms2parse = {}
    for p, values in ArchieParms.items():
        values = np.ravel(np.asarray(values, dtype=object))
        if values.size > 1 and p in _ARCHIE_LAW_PARMS:
            if not 0 <= Ens_nb < values.size:
                raise ValueError(
                    f"{p} holds {values.size} values (one per ensemble member), "
                    f"member {Ens_nb + 1} requested"
                )
            values = values[[Ens_nb]]
        ArchieParms2parse[p] = list(values)

    logger.debug("Archie parameters: %s", ArchieParms2parse)
    return ArchieParms2parse


def nodal_porosity(porosity, Ens_nbi, n_nodes):
    """Porosity of one member, one value per mesh node.

    Parameters
    ----------
    porosity : float, list or np.ndarray
        One of:

        - one entry per member, each a list of nodal values. A single value is used for all the
          nodes of the member;
        - the nodal values of a single member;
        - one value for the whole domain.
    Ens_nbi : int
        Number of the member.
    n_nodes : int
        Number of mesh nodes.

    Returns
    -------
    np.ndarray
    """
    p = porosity
    is_container = (isinstance(p, np.ndarray) and p.dtype == object) or (
        isinstance(p, (list, tuple))
        and len(p) > 0
        and any(isinstance(x, (list, tuple, np.ndarray)) for x in p)
    )
    if is_container:
        if not 0 <= Ens_nbi < len(p):
            raise ValueError(f"porosity holds {len(p)} members, member index {Ens_nbi} requested")
        p = p[Ens_nbi]
    arr = np.asarray(p, dtype=float).ravel()
    if arr.size == 1:
        arr = np.full(n_nodes, float(arr[0]))
    if arr.size != n_nodes:
        raise ValueError(
            f"porosity has {arr.size} values for {n_nodes} mesh nodes (member {Ens_nbi + 1}); "
            "expected one value per node or a single value"
        )
    return arr


def SW_2_ER0_DA(
                project_name, 
                ArchieParms, 
                porosity, 
                meta_dict, 
                path_fwd_CATHY, 
                **kwargs
                ):
    """Convert the saturation of one ensemble member to nodal resistivity (Archie).

    Parameters
    ----------
    project_name : str
    ArchieParms : dict
        Archie parameters; per-member lists are indexed with the member number.
    porosity : array-like
        Nodal porosity (one array per member, or a single array shared by all).
    meta_dict : dict
        ERT metadata (unused here, kept for API symmetry).
    path_fwd_CATHY : str
        Folder of the member simulation ("<prefix>_<n>").
    **kwargs
        ``DA_cnb`` (cycle number), ``Ens_nbi`` (0-based member index),
        ``df_sw`` / ``time_ass`` (see `get_sw_ens_i`).

    Returns
    -------
    ER_converted_ti : np.ndarray
        Resistivity (Ohm.m) at the mesh nodes.
    df_Archie : pandas.DataFrame
        time, ens_nbi, sw, ER_converted, porosity.
    df_sw : np.ndarray
        Saturation used.
    """

    # DA cycle number (None outside a DA run) and member index (0-based; by
    # default read from the ensemble folder name "<prefix>_<n>")
    DA_cnb = kwargs.get("DA_cnb")
    Ens_nbi = kwargs.get("Ens_nbi")
    if Ens_nbi is None:
        Ens_nbi = int(os.path.split(path_fwd_CATHY)[-1].split("_", 1)[1]) - 1

    # Get sw array for a given ensemble
    # ------------------------------------
    df_sw = get_sw_ens_i(path_fwd_CATHY, **kwargs)

    # Choose archie parameter for a given realisation (from the ensemble)
    # --------------------------------------------------------------------
    ArchieParms2parse = get_Archie_ens_i(ArchieParms, Ens_nbi)
    
    # Convert to SW to ER values
    # --------------------------------------------------------------------
 

    
    # nodal porosity of THIS member (one value per node). Archie_rho_DA loops over zones with
    # porosity[i], so the nodal array is wrapped in a one-zone list.
    porosity = nodal_porosity(porosity, Ens_nbi, np.size(df_sw))
    logger.debug(
        "member %d: porosity %s, min=%.3f mean=%.3f max=%.3f",
        Ens_nbi + 1,
        np.shape(porosity),
        np.min(porosity),
        np.mean(porosity),
        np.max(porosity),
    )


    ER_converted_ti = Archie_rho_DA(
                                    rFluid_Archie=ArchieParms2parse["rFluid_Archie"],
                                    sat=[df_sw],
                                    porosity=[porosity],
                                    a_Archie=ArchieParms2parse["a_Archie"],
                                    m_Archie=ArchieParms2parse["m_Archie"],
                                    n_Archie=ArchieParms2parse["n_Archie"],
                                    pert_sigma_Archie=ArchieParms2parse["pert_sigma_Archie"],
                                )

    ERT_checks.check_archie_inputs(
        df_sw,
        porosity,
        ArchieParms2parse,
        name=f"Archie member {Ens_nbi + 1}",
    ).warn()

    # build df Archie df
    df_Archie = pd.DataFrame(columns=["time", "ens_nb", "sw", "ER_converted"])
    df_Archie["time"] = (np.nan if DA_cnb is None else DA_cnb) * np.ones(len(ER_converted_ti))
    df_Archie["ens_nbi"] = Ens_nbi * np.ones(len(ER_converted_ti))
    df_Archie["sw"] = df_sw
    df_Archie["ER_converted"] = ER_converted_ti
    df_Archie["porosity"] = porosity          # the porosity actually used, per node
    return ER_converted_ti, df_Archie, df_sw

def SW_2_ERT_ERa_DA(
                project_name, 
                ArchieParms, 
                porosity, 
                ERT_meta_dict, 
                path_fwd_CATHY, 
                light=False,
                noise_seed=None,
                **kwargs
                ):

    """
    Data Assimilation
    -----------------
    Map saturation water from CATHY model to apparent Electrical Resistivities
    1. Import/read CATHY sw file result
    2. Convert SW to ER uisng Archie law
    3. Fwd ERT model to obtain apparent resistivities (predicted observation for DA)

    Parameters
    ----------
    project_name : str
        name of the current project.
    ArchieParms : dict
        Archie params.
    porosity : np.array([])
        medium porosity.
    pathERT : str
        path of the ERT forward mesh.
    meshERT : str
        filename of the ERT fwd mesh.
    elecs : TYPE
        electrode positions.
    sequenceERT : TYPE
        ERT sequence.
    path_fwd_CATHY: list of folder containing CATHY simulation outputs
        Use for // simulations
    light : bool
        Light run (see ``pyCATHY.light``): the resistivity maps are not written, and the CATHY
        mesh is read from ``vtk/<project_name>.vtk`` (same nodes and cells as ``vtk/100.vtk``).
    noise_seed : int, optional
        Seeds ``np.random`` with this number and the member number, so that the noise (Archie and
        forward model) differs between members and can be reproduced. Needed in parallel runs: on
        Linux the processes start with a copy of the same random state.
    **kwargs :
        df_sw : pd df
            saturation mesh values to convert
        savefig : TYPE, optional
            DESCRIPTION. The default is True.
    Returns
    -------
    df_ERT_predicted : pd df
        Dataframe of predicted ER.
    df_Archie : pd df
        Dataframe of the current (given ensemble and given assimilation time) Archie relationship.

    """
    
    path_CATHY = os.path.join(path_fwd_CATHY, "vtk/")

    # Some flag for DA assimilation
    # ------------------------------------------------------------------------
    DA_cnb = None
    Ens_nbi = int(os.path.split(path_fwd_CATHY)[-1].split("_", 1)[1]) - 1

    savefig = False
    if "DA_cnb" in kwargs:
        DA_cnb = kwargs["DA_cnb"]
    if "Ens_nbi" in kwargs:
        Ens_nbi = kwargs["Ens_nbi"]
    if "savefig" in kwargs:
        savefig = kwargs["savefig"]
    if noise_seed is not None:
        np.random.seed([noise_seed, Ens_nbi])

    ER_converted_ti, df_Archie, df_sw = SW_2_ER0_DA(
                                            project_name,
                                            ArchieParms, 
                                            porosity, 
                                            ERT_meta_dict, 
                                            path_fwd_CATHY, 
                                            **{**kwargs, "Ens_nbi": Ens_nbi}  # no duplicate keyword
                                            )
    
    # Read the input mesh using pyvista
    # ------------------------------------
    if DA_cnb is not None:
        mesh_file = f"{project_name}.vtk" if light else "100.vtk"
        mesh_CATHY_ref = pv.read(os.path.join(path_fwd_CATHY, "vtk", mesh_file))
    else:
        mesh_CATHY_ref = pv.read(os.path.join("vtk/100.vtk"))
        
    # add attribute converted to CATHY mesh
    # ------------------------------------------------------------------------
    mesh_CATHY_new_attr, active_attr = mt.add_attribute_2mesh(
        ER_converted_ti,
        mesh_CATHY_ref,
        "ER_converted" + str(DA_cnb),
        overwrite=True,
        path=path_CATHY,
        saveMesh=not light,
    )

    if "pygimli" in ERT_meta_dict["data_format"]:
        # copy attribute to pg mesh
        # ------------------------------------------------------------------------
        mesh_geophy_new_attr, scalar_new = CATHY_2_pg(
            mesh_CATHY_new_attr,
            ERT_meta_dict,
            scalar="ER_converted" + str(DA_cnb),
            show=False,
            path=path_CATHY,
            saveMesh=not light,
            **kwargs
        )
    elif "resipy" in ERT_meta_dict["data_format"]:
        # copy attribute to resipy mesh
        # ------------------------------------------------------------------------
        mesh_geophy_new_attr, scalar_new = CATHY_2_Resipy(
            mesh_CATHY_new_attr,
            ERT_meta_dict,
            scalar="ER_converted" + str(DA_cnb),
            show=False,
            path=path_CATHY,
            saveMesh=not light,
            **kwargs
        )
    else:
        raise ValueError("Mesh format not recognized")
        

    res0 = mesh_geophy_new_attr.get_array(scalar_new)

    # ------------------------------------------------------------------------
    logger.debug("forward ERT: member %d, DA cycle %s", Ens_nbi + 1, DA_cnb)
    # print(scalar_new)
    # print("Shape:", res0.shape)
    # print("ERT_meta_dict:", ERT_meta_dict)
    # print("sequenceERT:", ERT_meta_dict["sequenceERT"])
    
    # res0 = list(res0)
    # res0 = [int(round(x)) for x in res0]

    # --- res0 checks ---
    res0 = np.array(res0, dtype=float)
    
    if res0.size == 0:
        raise ValueError("res0 is empty. Please provide a valid initial resistivity array.")
    
    # Check for NaNs
    if np.any(np.isnan(res0)):
        # Optional: check porosity for this Ens_nbi index if exists
        if 'porosity' in locals() and 'Ens_nbi' in locals():
            try:
                poro_value = porosity[Ens_nbi]
                if np.any(np.isnan(poro_value)):
                    logger.error("porosity of member %d contains NaN values", Ens_nbi + 1)
            except IndexError:
                logger.error("member index %d out of bounds for porosity", Ens_nbi)
        raise ValueError("res0 contains NaN values. Please clean or replace them before proceeding.")
    
    # Check for negative values
    if np.any(res0 <= 0):
        raise ValueError("res0 contains negative values. Resistivity must be positive.")
        
    if "pygimli" in ERT_meta_dict["data_format"]:       
        ERT_predicted = simuERT.create_ERT_survey_pg(
            os.path.join(ERT_meta_dict["pathERT"], project_name, "predicted"),
            sequence=ERT_meta_dict["sequenceERT"],
            mesh=ERT_meta_dict["forward_mesh_vtk_file"],
            res0=res0,
            DAcnb=DA_cnb,
            pathfig=path_CATHY,
            **kwargs
        )
    elif "resipy" in ERT_meta_dict["data_format"]:

        ERT_predicted = simuERT.create_ERT_survey_Resipy(
            os.path.join(ERT_meta_dict["pathERT"], project_name, "predicted"),
            sequence=ERT_meta_dict["sequenceERT"],
            mesh=ERT_meta_dict["forward_mesh_vtk_file"],
            res0=res0,
            **kwargs
        )
    # ERT_predicted to dict
    # ------------------------
    d = {
        "a": ERT_predicted["a"],
        "b": ERT_predicted["b"],
        "k": ERT_predicted["k"],
        "m": ERT_predicted["m"],
        "n": ERT_predicted["n"],
        "rhoa": ERT_predicted["rhoa"],
        "valid": ERT_predicted["valid"],
    }
    df_ERT_predicted = pd.DataFrame(data=d)

    # checks: forward run (raw data) and forward vs observed quadrupoles / k
    member = f"member {Ens_nbi + 1}"
    check_report = simuERT.get_last_check_report() if "pygimli" in ERT_meta_dict["data_format"] else None
    if check_report is None:
        check_report = ERT_checks.check_forward_data(df_ERT_predicted, res0=res0, name="fwd ERT data")
        check_report.warn()
    check_report.name = f"fwd ERT {member}"
    vs_obs = ERT_checks.check_forward_vs_obs(
        df_ERT_predicted, ERT_meta_dict.get("data"), name=f"fwd vs obs {member}"
    ).warn()
    df_ERT_predicted.attrs["ert_check"] = ERT_checks.ERTCheckReport(
        check_report.name, list(check_report.issues), dict(check_report.stats)
    ).merge(vs_obs).to_dict()


    # savefig = False
    if savefig:
        logger.debug("saving ERT backup figures")
        plotter = pv.Plotter(shape=(3, 1), off_screen=True)  # notebook = True
        plotter.subplot(0, 0)
        mesh_CATHY_df, name_new_attr_CATHY = mt.add_attribute_2mesh(
            df_sw[-1], mesh_CATHY_ref, "saturation_df", overwrite=True
        )
        mesh_CATHY_df.set_active_scalars("saturation_df")
        my_colormap = "Blues"
        _ = plotter.add_mesh(mesh_CATHY_df,
                             cmap=my_colormap,
                             show_edges=False,
                             # clim=[
                             #     0.3,
                             #     0.7,
                             # ],
                             )
        # plotter.update_scalar_bar_range([0, 1])  # max saturation is 1
        plotter.show_grid()

        plotter.subplot(1, 0)
        mesh_CATHY_new_attr.set_active_scalars(active_attr)
        _ = plotter.add_mesh(
            mesh_CATHY_new_attr,
            show_edges=False,
            clim=[
                min(mesh_CATHY_new_attr[active_attr]),
                max(mesh_CATHY_new_attr[active_attr]),
            ],
        )
        plotter.show_grid()
        plotter.view_xz()

        plotter.subplot(2, 0)
        mesh_geophy_new_attr.set_active_scalars(scalar_new)
        _ = plotter.add_mesh(
            mesh_geophy_new_attr,
            show_edges=False,
            # clim=[
            #     min(mesh_CATHY_new_attr[active_attr]),
            #     max(mesh_CATHY_new_attr[active_attr]),
            # ],
        )

        # if "pygimli" in ERT_meta_dict["data_format"]:
        plotter.view_xy()
        # plotter.view_xz()

        # else:
        #     plotter.view_xz()

        plotter.show_grid()
        plotname = "suplot_ER" + str(DA_cnb)
        plotter.save_graphic(
            path_CATHY + plotname + str(".svg"), title="", 
            raster=True, 
            painter=True
        )

        plotter.close()
    ert_check = df_ERT_predicted.attrs["ert_check"]
    logger.info(
        "ERT forward, member %d (DA cycle %s): res0 %.1f-%.1f Ohm.m -> rhoa %.3g to %.3g Ohm.m | checks: %s",
        Ens_nbi + 1,
        DA_cnb,
        res0.min(),
        res0.max(),
        ert_check["stats"].get("rhoa_min", np.nan),
        ert_check["stats"].get("rhoa_max", np.nan),
        ERT_checks.issues_summary(ert_check["issues"]),
    )

    return df_ERT_predicted, df_Archie, mesh_CATHY_new_attr



def _one_per_soil(values, default, n_soils, name):
    """List of ``n_soils`` values: a single value is repeated."""
    values = [default] if values is None else values
    values = [values] if np.isscalar(values) else list(values)
    if len(values) == 1:
        values = values * n_soils
    if len(values) != n_soils:
        raise ValueError(f"{name} has {len(values)} values for {n_soils} soils")
    return values


def Archie_rho_DA(
    rFluid_Archie=None,
    sat=None,
    porosity=None,
    a_Archie=None,
    m_Archie=None,
    n_Archie=None,
    pert_sigma_Archie=None,
):
    """
    Resistivity from the saturation with Archie's law, with an optional noise.

    Parameters
    ----------
    rFluid_Archie : list
        Resistivity of the pore water (ohm.m) of each soil
    sat : list
        Water saturation of each soil (one array per soil)
    porosity : list
        Porosity of each soil. ``None`` skips the soil.
    a_Archie : list, optional
        Tortuosity factor. The default is 1.0.
    m_Archie : list, optional
        Cementation exponent. The default is 2.0 (usually in the range 1.3 -- 2.5 for sandstones)
    n_Archie : list, optional
        Saturation exponent. The default is 2.0.
    pert_sigma_Archie : list, optional
        Standard deviation of the Gaussian noise added to the conductivity, relative to the
        conductivity (0.05 is 5 %). The default is no noise.

    Returns
    -------
    np.ndarray or list of np.ndarray
        Resistivity (ohm.m): an array for one soil, a list with one array per soil for several.

    Notes
    -----
    The noise is drawn from ``np.random``. See eq. 4.4 of the thesis of Isabelle p. 95.
    """
    n_soils = np.size(rFluid_Archie)
    rFluid_Archie = _one_per_soil(rFluid_Archie, 1.0, n_soils, "rFluid_Archie")
    a_Archie = _one_per_soil(a_Archie, 1.0, n_soils, "a_Archie")
    m_Archie = _one_per_soil(m_Archie, 2.0, n_soils, "m_Archie")
    n_Archie = _one_per_soil(n_Archie, 2.0, n_soils, "n_Archie")
    pert_sigma_Archie = _one_per_soil(pert_sigma_Archie, 0.0, n_soils, "pert_sigma_Archie")
    if len(sat) != n_soils or len(porosity) != n_soils:
        raise ValueError(
            f"{n_soils} soils in rFluid_Archie, {len(sat)} in sat and {len(porosity)} in porosity"
        )

    rho_soils = []
    for i in range(n_soils):
        if porosity[i] is None:  # invalid member
            rho_soils.append(None)
            continue
        rho = Archie_resistivity(
            sat[i], rFluid_Archie[i], porosity[i], a_Archie[i], m_Archie[i], n_Archie[i]
        )
        pert = pert_sigma_Archie[i]
        if pert:
            # relative noise on the conductivity, kept above 1 % of the noise-free value.
            # Same code for 1-D (one value per node) and 2-D (assimilation time x node).
            sigma_ref = 1 / np.asarray(rho, dtype=float)
            noise = np.random.normal(0.0, 1.0, size=sigma_ref.shape) * pert * np.abs(sigma_ref)
            rho = 1 / np.maximum(sigma_ref + noise, 0.01 * sigma_ref)
        logger.debug("Archie soil %d: rho min=%.4g max=%.4g", i, np.min(rho), np.max(rho))
        rho_soils.append(rho)

    return rho_soils[0] if n_soils == 1 else rho_soils
