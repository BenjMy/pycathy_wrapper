"""Convert the saturation of the CATHY mesh to electrical resistivity with Archie's law."""

import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pyvista as pv
import logging
from scipy.sparse import csr_matrix, diags

from pyCATHY import meshtools as mt
from pyCATHY.ERT import ERT_checks
from pyCATHY.ERT import simulate_ERT as simuERT
from pyCATHY.importers import cathy_outputs as out_CT
from pyCATHY.meshtools import CATHY_2_pg, CATHY_2_Resipy
from pyCATHY.petro import Archie_resistivity

logger = logging.getLogger(__name__)

# parameters of the law, which can vary between ensemble members and between soils (the porosity is
# apart: it is read per node from the soil file of the member)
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


def archie_table(values, name="Archie parameter"):
    """Values of an Archie parameter as a table, shape (ensemble members, soils).

    Parameters
    ----------
    values : float, list or np.ndarray
        One value, a list with one value per soil, or a table (members, soils).
    name : str, optional
        Name used in the error message.

    Returns
    -------
    np.ndarray
        A dimension of size 1 means the same value for all the members, or for all the soils.
    """
    table = np.array(values, dtype=float)
    if table.size == 0 or table.ndim > 2:
        raise ValueError(f"{name}: give one value, one value per soil, or a table (members, soils)")
    return table.reshape(1, -1) if table.ndim < 2 else table


def check_archie_parms(ArchieParms, n_members, n_soils):
    """Check the size of the Archie parameters.

    Parameters
    ----------
    ArchieParms : dict
        Archie parameters (see ``DA.set_Archie_parm``). The porosity is not checked: the one of the
        soil files is used.
    n_members : int or None
        Size of the ensemble. None skips this check.
    n_soils : int
        Number of rows (zone, layer) of the soil file.

    Raises
    ------
    ValueError
        If a parameter has another number of members or soils.
    """
    for p in _ARCHIE_LAW_PARMS:
        if p not in ArchieParms:
            continue
        members, soils = archie_table(ArchieParms[p], p).shape
        if soils not in (1, n_soils):
            raise ValueError(
                f"{p} has {soils} values. Give one value, or one per row (zone, layer) of the soil "
                f"file, here {n_soils}. For one value per ensemble member, perturb the parameter or "
                "give a table of shape (members, 1)."
            )
        if n_members is not None and members not in (1, n_members):
            raise ValueError(f"{p} has values for {members} members, the ensemble has {n_members}")


def values_per_soil_row(values, soil, zone):
    """One value per row of the soil file, from values given by soil unit.

    Parameters
    ----------
    values : dict
        ``{unit: value}``, with every unit of the soil model.
    soil : pyCATHY.soil3d.SoilModel
    zone : np.ndarray
        Zone map written by the soil model (``simu.zone``), numbered from 1.

    Returns
    -------
    np.ndarray
        Values ordered like the soil file read by pyCATHY: zone first, then layer.
    """
    missing, unknown = set(soil.units) - set(values), set(values) - set(soil.units)
    if missing or unknown:
        raise ValueError(
            f"values are needed for the soil units {soil.units}, got {list(values)}"
        )
    per_unit = np.array([values[unit] for unit in soil.units], dtype=float)
    zone = np.where(soil.valid, np.asarray(zone).astype(int), 0)
    rows = []
    for number in range(1, zone.max() + 1):
        row, col = np.argwhere(zone == number)[0]  # all the columns of a zone have the same soils
        rows.append(per_unit[soil.unit_index[:, row, col]])
    return np.concatenate(rows)


def soil_row_weights(mesh, n_soils):
    """Share of each row of the soil file in each mesh node.

    A node takes the mean of the cells around it, as the porosity does.

    Parameters
    ----------
    mesh : pyvista mesh
        CATHY mesh with the cell data ``cell_markers_zone3d`` (row of the soil file of each cell).
    n_soils : int
        Number of rows of the soil file.

    Returns
    -------
    scipy.sparse.csr_matrix
        Shape (nodes, soil rows). Each line sums to 1.
    """
    row_of_cell = np.asarray(mesh["cell_markers_zone3d"]).astype(int)
    nodes_per_cell = np.diff(mesh.offset)
    rows = np.repeat(row_of_cell, nodes_per_cell)
    count = csr_matrix(
        (np.ones(rows.size), (mesh.cell_connectivity, rows)), shape=(mesh.n_points, n_soils)
    )
    total = np.asarray(count.sum(axis=1)).ravel()
    return diags(1 / np.maximum(total, 1)) @ count


def get_Archie_ens_i(ArchieParms, Ens_nb):
    """Archie parameters of one ensemble member.

    Parameters
    ----------
    ArchieParms : dict
        Parameters, each readable by :func:`archie_table`. If one of them varies between soils, the
        key ``node_weights`` holds the matrix of :func:`soil_row_weights`.
    Ens_nb : int
        Number of the member, from 0.

    Returns
    -------
    dict
        Each parameter as a list of one item: a number, or an array with one value per mesh node.
    """
    member = {}
    for p in _ARCHIE_LAW_PARMS:
        if p not in ArchieParms:
            continue
        table = archie_table(ArchieParms[p], p)
        if table.shape[0] > 1 and not 0 <= Ens_nb < table.shape[0]:
            raise ValueError(
                f"{p} has values for {table.shape[0]} members, member {Ens_nb + 1} requested"
            )
        values = table[Ens_nb if table.shape[0] > 1 else 0]
        if values.size == 1:
            member[p] = [float(values[0])]
            continue
        weights = ArchieParms.get("node_weights")
        if weights is None or weights.shape[1] != values.size:
            raise ValueError(
                f"{p} has {values.size} soil values, but the soil of the mesh nodes is "
                + ("not known" if weights is None else f"described with {weights.shape[1]} rows")
            )
        member[p] = [weights @ values]
    logger.debug("Archie parameters of member %d: %s", Ens_nb + 1, member)
    return member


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
        Archie parameters, see :func:`get_Archie_ens_i`.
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
    values = [values] if np.ndim(values) == 0 else list(values)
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
        Resistivity of the pore water (ohm.m) of each soil. As for the other parameters, the item of
        a soil is a number, or an array with one value per node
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
    n_soils = 1 if np.ndim(rFluid_Archie) == 0 else len(rFluid_Archie)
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
        if np.any(pert):
            # relative noise on the conductivity, kept above 1 % of the noise-free value.
            # Same code for 1-D (one value per node) and 2-D (assimilation time x node).
            sigma_ref = 1 / np.asarray(rho, dtype=float)
            noise = np.random.normal(0.0, 1.0, size=sigma_ref.shape) * pert * np.abs(sigma_ref)
            rho = 1 / np.maximum(sigma_ref + noise, 0.01 * sigma_ref)
        logger.debug("Archie soil %d: rho min=%.4g max=%.4g", i, np.min(rho), np.max(rho))
        rho_soils.append(rho)

    return rho_soils[0] if n_soils == 1 else rho_soils
