#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Soil layers and zones, maps on the mesh nodes, and transfer between the CATHY mesh and others."""

import os
# from scipy.spatial.distance import cdist
# from scipy.spatial import KDTree

import numpy as np
import pyvista as pv
# pv.set_plot_theme("document")
# pv.set_jupyter_backend('static')

import pandas as pd

from pyCATHY.plotters import cathy_plots as cplt
from scipy.spatial import KDTree
from scipy.interpolate import RegularGridInterpolator

try:
    import pygimli as pg
    import pygimli.meshtools as mt
except ImportError:
    pygimli = None

import matplotlib.pylab as plt
import xarray as xr

def CATHY_2_Simpeg(
    mesh_CATHY, ERT_meta_dict, scalar="saturation", show=False, **kwargs
):
    pass


def CATHY_2_pg(mesh_CATHY, ERT_meta_dict, scalar="saturation", show=False, saveMesh=True, **kwargs):
    """
    Interpolate CATHY mesh attribute to pygimli mesh.
    Add a new [`scalar`] attribute to the pygimli mesh (create a new mesh)

    .. Note:
        Need to flip axis because convention for CATHY and pygimli are different

    Parameters
    ----------
    mesh_CATHY : pvmesh
        CATHY mesh to transform to pygimli.
    ERT_meta_dict :dict
        Dictionnary containing ERT metadata (mesh, format, ..).
    scalar : str, optional
        scalar attribute to interpolate. The default is 'saturation'.
    show : bool, optional
        show the result of the interpolation using pyvista. The default is False.
    **kwargs : TYPE
        path : path of the mesh to overwrite

    Returns
    -------
    mesh_new_attr : TYPE
        DESCRIPTION.
    scalar_new : TYPE
        DESCRIPTION.

    """

    mesh_OUT = ERT_meta_dict["forward_mesh_vtk_file"]
    if type(ERT_meta_dict["forward_mesh_vtk_file"]) is str:
        mesh_OUT = pv.read(ERT_meta_dict["forward_mesh_vtk_file"])


    # flip y and z axis as CATHY and pg have different convention for axis
    # ------------------------------------------------------------------------
    in_nodes_mod = np.array(mesh_CATHY.points)
    # in_nodes_mod_pg = np.array(mesh_OUT.points)

    # mesh_nodes_modif = None
    if 'mesh_nodes_modif' in ERT_meta_dict:
        print('mesh transformation before interpolation')
        in_nodes_mod_m = ERT_meta_dict['mesh_nodes_modif']
    else:
        print('no mesh transformation before interpolation')
        in_nodes_mod_m = in_nodes_mod[:, :]

    path = os.getcwd()
    if "path" in kwargs:
        path = kwargs["path"]

    meshCATHY_tmp = mesh_CATHY.copy()
    
    print('Tracing mesh')

    # print(meshCATHY_tmp)
    # print(mesh_OUT)

    data_OUT, warm_0 = trace_mesh(
                                    meshCATHY_tmp,
                                    mesh_OUT,
                                    scalar=scalar,
                                    threshold=1e-1,
                                    in_nodes_mod=in_nodes_mod_m
                                    )


    if len(warm_0) > 0:
        print(warm_0)

    print('add new attribute to pg mesh')

    scalar_new = scalar + "_nearIntrp2_pg_msh"
    if "time" in kwargs:
        time = kwargs["time"]
        mesh_new_attr, name_new_attr = add_attribute_2mesh(
            data_OUT, mesh_OUT, scalar_new, overwrite=True, time=time, path=path, saveMesh=saveMesh
        )
    else:
        mesh_new_attr, name_new_attr = add_attribute_2mesh(
            data_OUT, mesh_OUT, scalar_new, overwrite=True, path=path, saveMesh=saveMesh
        )


    # print(mesh_new_attr)
    print('end of CATHY_2_pg')

    show = False
    if show:

        p = pv.Plotter(window_size=[1024 * 3, 768 * 2], off_screen=True,) #notebook=True)
        p.add_mesh(mesh_new_attr, scalars=scalar_new)
        _ = p.add_bounding_box(line_width=5, color="black")
        cpos = p.show(True)
        p.save_graphic(
            'test21.svg', title="",
            # raster=True,
            # painter=True
        )

        p = pv.Plotter(window_size=[1024 * 3, 768 * 2], off_screen=True,) #notebook=True)
        p.add_mesh(mesh_CATHY, scalars=scalar)
        _ = p.add_bounding_box(line_width=5, color="black")
        cpos = p.show(True)

    return mesh_new_attr, scalar_new


def CATHY_2_Resipy(mesh_CATHY, mesh_Resipy, scalar="saturation", show=False, saveMesh=True, **kwargs):
    """Transfer a property from the CATHY mesh to a ResIPy mesh (nearest node).

    Parameters
    ----------
    mesh_CATHY : pyvista mesh
    mesh_Resipy : pyvista mesh
    scalar : str, optional
        Property to transfer. The default is ``"saturation"``.
    show : bool, optional
        The default is False.
    saveMesh : bool, optional
        Save the new mesh. The default is True.
    **kwargs
        ``path`` (folder of the saved mesh) and ``time``.
    """

    # flip y and z axis as CATHY and Resipy have different convention for axis
    # ------------------------------------------------------------------------
    in_nodes_mod = np.array(mesh_CATHY.points)
    in_nodes_mod[:, 2] = -np.flipud(in_nodes_mod[:, 2])
    in_nodes_mod[:, 1] = -np.flipud(in_nodes_mod[:, 1])

    # check with a plot positon of the nodes for both meshes
    # ------------------------------------------------------------------------
    # p = pv.Plotter(window_size=[1024*3, 768*2], notebook=True)
    # p.add_mesh(mesh_CATHY)
    # _ = p.add_points(np.array(mesh_CATHY.points), render_points_as_spheres=True,
    #                         color='red', point_size=20)
    # _ = p.add_points(in_nodes_mod, render_points_as_spheres=True,
    #                         color='blue', point_size=20)
    # _ = p.show_bounds(grid='front', all_edges=True, font_size=50)
    # cpos = p.show(True)

    path = os.getcwd()
    if "path" in kwargs:
        path = kwargs["path"]

    data_OUT = trace_mesh(
        mesh_CATHY,
        mesh_Resipy,
        scalar=scalar,
        threshold=1e-1,
        # threshold=1e2,
        in_nodes_mod=in_nodes_mod,
    )


    # print(len(data_OUT))
    scalar_new = scalar + "_nearIntrp2Resipymsh"
    print('Add new attribute to mesh')
    # get_array(mesh, name, preference='cell'

    if "time" in kwargs:
        time = kwargs["time"]
        mesh_new_attr, name_new_attr = add_attribute_2mesh(
            data_OUT, mesh_Resipy, scalar_new, overwrite=True, time=time, path=path, saveMesh=saveMesh
        )
    else:
        mesh_new_attr, name_new_attr = add_attribute_2mesh(
            data_OUT, mesh_Resipy, scalar_new, overwrite=True, path=path, saveMesh=saveMesh
        )

    if show == True:

        p = pv.Plotter(window_size=[1024 * 3, 768 * 2], off_screen=True,) #notebook=True)
        p.add_mesh(mesh_new_attr, scalars=scalar_new)
        _ = p.add_bounding_box(line_width=5, color="black")
        cpos = p.show(True)
        p.save_graphic(
            'test21.svg', title="",
            raster=True,
            painter=True
        )

        p = pv.Plotter(window_size=[1024 * 3, 768 * 2], off_screen=True,) #notebook=True)
        p.add_mesh(mesh_CATHY, scalars=scalar)
        _ = p.add_bounding_box(line_width=5, color="black")
        cpos = p.show(True)

    # if type(meshERT) is str:
    #     meshERTpv = pv.read(meshERT)

    # if savefig == True:

    #     plotter = pv.Plotter(notebook=True)
    #     _ = plotter.add_mesh(mesh_new_attr,show_edges=True)
    #     plotter.view_xz(negative=False)
    #     plotter.show_grid()
        p.save_graphic(
            'test.svg', title="",
            raster=True,
            painter=True
        )

    return mesh_new_attr, scalar_new


def trace_mesh(meshIN, meshOUT, scalar, threshold=1e-1, **kwargs):
    """
    Trace meshIN (CATHY) onto meshOUT (pygimli forward mesh).

    The values are sampled with a point-in-cell linear interpolation inside the
    tetrahedra of ``meshIN`` (no search radius), then averaged onto the cells of
    ``meshOUT``. The previous implementation used ``meshOUT.interpolate`` with a
    Gaussian kernel whose radius (10 x the max positive x-diff of the CATHY nodes,
    i.e. 5 m = the whole domain) smoothed the field into a near-uniform value and
    erased the vertical layering.

    Nodes of ``meshOUT`` that fall outside ``meshIN`` take the value of the
    nearest ``meshIN`` node.

    Parameters
    ----------
    meshIN : pyvista mesh
        CATHY mesh holding ``scalar`` as point data.
    meshOUT : pyvista mesh
        Mesh to fill. Its points are overwritten by ``in_nodes_mod`` (kwarg),
        i.e. moved to the CATHY frame, in place.
    threshold : float, optional
        Unused, kept for API compatibility.

    Returns
    -------
    out_data : ndarray
        Cell data of meshOUT.
    warm_0 : str
        Short summary (outside nodes, min/max/median).
    """
    from scipy.spatial import cKDTree

    in_nodes_mod = kwargs["in_nodes_mod"]
    meshIN.set_active_scalars(scalar)
    if len(in_nodes_mod) != meshOUT.n_points:
        raise ValueError(
            f"in_nodes_mod has {len(in_nodes_mod)} points but the forward mesh has "
            f"{meshOUT.n_points}: 'mesh_nodes_modif' must be the transformed nodes of "
            "the forward mesh, not the CATHY nodes"
        )
    meshOUT.points = in_nodes_mod

    samp = meshOUT.sample(meshIN, tolerance=1e-6, mark_blank=True)
    vals = np.asarray(samp.point_data[scalar], dtype=float).copy()
    bad = ~np.asarray(samp.point_data["vtkValidPointMask"], dtype=bool)
    if bad.any():
        _, idx = cKDTree(meshIN.points).query(np.asarray(samp.points)[bad])
        vals[bad] = np.asarray(meshIN.point_data[scalar], dtype=float)[idx]
    samp.point_data[scalar] = vals

    out_data = np.asarray(samp.point_data_to_cell_data()[scalar])

    warm_0 = (
        f"{int(bad.sum())}/{meshOUT.n_points} forward-mesh nodes outside the CATHY "
        f"mesh (nearest node used); min {out_data.min():.4g}, max {out_data.max():.4g}, "
        f"median {np.median(out_data):.4g}"
    )
    return out_data, warm_0


def set_interpolation_radius():

    # rd= min([abs(min(np.diff(meshIN.points[:,0]))),
    #      abs(min(np.diff(meshIN.points[:,1]))),
    #      abs(min(np.diff(meshIN.points[:,2])))
    #      ]
    #     )

    pass


def plot_2d_interpolation_quality(meshIN, scalar, meshOUT, result):

    # fig = plt.figure()
    # ax1 = plt.subplot(131)
    # # print(max(meshIN[scalar]))
    # # print(min(meshIN[scalar]))

    # # meshIN.points[:,0].min()
    # # meshOUT.points[:,0].min()
    # # meshOUT.points[:,0].max()
    # # meshOUT.points[:,1].min()
    # # meshOUT.points[:,1].max()

    # cm = plt.cm.get_cmap('RdYlBu')
    # # result = meshOUT.interpolate(meshIN, radius=rd, pass_point_data=True)
    # sc = ax1.scatter(meshIN.points[:,0],meshIN.points[:,1],c=meshIN[scalar],label='meshIN[scalar]',
    #             s=35, cmap=cm)
    # plt.colorbar(sc)
    cm = plt.cm.get_cmap("RdYlBu")
    # # fig = plt.figure()

    fig, axs = plt.subplots(2)

    # ax2 = plt.subplot(121)
    sc = axs[0].scatter(
        meshIN.points[:, 0],
        meshIN.points[:, 1],
        c=meshIN[scalar],
        label="meshIN[scalar]",
        s=35,
        cmap=cm,
    )
    # ,vmin=min(meshIN[scalar]), vmax=max(meshIN[scalar])
    axs[0].set_xlim([min(meshIN.points[:, 0]), max(meshIN.points[:, 0])])
    axs[0].set_ylim([min(meshIN.points[:, 1]), max(meshIN.points[:, 1])])

    # fig = plt.figure()
    # ax3 = plt.subplot(122)
    sc = axs[1].scatter(
        meshOUT.points[:, 0],
        meshOUT.points[:, 1],
        c=result[scalar],
        label="result[scalar]",
        s=35,
        cmap=cm,
    )

    axs[1].set_xlim([min(meshIN.points[:, 0]), max(meshIN.points[:, 0])])
    axs[1].set_ylim([min(meshIN.points[:, 1]), max(meshIN.points[:, 1])])

    import matplotlib.ticker as ticker

    def fmt(x, pos):
        a, b = "{:.2e}".format(x).split("e")
        b = int(b)
        return r"${} \times 10^{{{}}}$".format(a, b)

    plt.colorbar(sc, format=ticker.FuncFormatter(fmt))
    # plt.tight_layout()

    def uniquify(path):
        filename, extension = os.path.splitext(path)
        counter = 1

        while os.path.exists(path):
            path = filename + str(counter) + extension
            counter += 1

        return path

    savedir = os.getcwd()
    savename_test = os.path.join(savedir, "interpolation_q.png")
    savename = uniquify(savename_test)
    # print(savename)

    plt.savefig(savename)
    # plt.show()

    pass


# def find_nearest_cellcenter(node_coord,meshIN_nodes_coords,threshold=1e-1,
#                        **kwargs):
#     '''
#     Find nearest mesh node between two meshes

#     Parameters
#     ----------
#     node_coord : np.array

#     meshIN_nodes_coords : np.array

#     threshold : float
#         if distance > threshold --> closest = nan

#     Returns
#     -------
#     closest_idx : list
#         Node indice in the mesh_node.
#     closest : list
#         Node coordinate in the mesh_node.

#     '''

#     closest_idx = []
#     closest = []
#     # for i, nc in enumerate(cell_coords):
#         # euclidean distance

#     d = ( (meshIN_nodes_coords[:,0] - node_coord[0]) ** 2 +
#            (meshIN_nodes_coords[:,1]  - node_coord[1]) ** 2 +
#            (meshIN_nodes_coords[:,2]  - node_coord[2]) ** 2
#            ) ** 0.5

#     closest_idx.append(np.argmin(d))
#     closest.append(np.vstack(meshIN_nodes_coords[closest_idx,:]))

#     if d[np.argmin(d)]>threshold:
#         closest = 'nan'

#     return closest_idx, closest


def find_nearest_node(node_coord, meshIN_nodes_coords, threshold=1e-1, **kwargs):
    """
    Find nearest mesh node between two meshes

    Parameters
    ----------
    node_coord : np.array

    meshIN_nodes_coords : np.array

    threshold : float
        if distance > threshold --> closest = nan

    Returns
    -------
    closest_idx : list
        Node indice in the mesh_node.
    closest : list
        Node coordinate in the mesh_node.

    """

    closest_idx = []
    closest = []
    # for i, nc in enumerate(cell_coords):
    # euclidean distance

    d = (
        (meshIN_nodes_coords[:, 0] - node_coord[0]) ** 2
        + (meshIN_nodes_coords[:, 1] - node_coord[1]) ** 2
        + (meshIN_nodes_coords[:, 2] - node_coord[2]) ** 2
    ) ** 0.5

    closest_idx.append(np.argmin(d))
    closest.append(np.vstack(meshIN_nodes_coords[closest_idx, :]))

    if d[np.argmin(d)] > threshold:
        closest = "nan"

    return closest_idx, closest


def add_attribute_2mesh(
    data, mesh, name="ER_pred", overwrite=True, saveMesh=True, **kwargs
):
    """
    add a new mesh attribute to a vtk file

    Parameters
    ----------
    data : TYPE
        DESCRIPTION.
    mesh : TYPE
        DESCRIPTION.
    name : TYPE
        DESCRIPTION.
    overwrite : TYPE, optional
        DESCRIPTION. The default is True.
    saveMesh : bool, optional
        Write the mesh to ``<path><name>.vtk``. The default is True.
    **kwargs : TYPE
        DESCRIPTION.

    Returns
    -------
    mesh, name

    """

    # for k in kwargs:
    #     print(k)
    # print(mesh)

    if type(mesh) is str:
        mesh = pv.read(mesh)

    try:
        mesh.point_data[name] = data
    except:
        mesh.cell_data[name] = data

    meshname = name + ".vtk"

    if saveMesh:
        path = os.getcwd()
        if "path" in kwargs:
            path = kwargs["path"]

        if "time" in kwargs:
            time = kwargs["time"]
            meshname = name + str(time) + ".vtk"
            mesh.save(path + meshname, binary=False)
        else:
            mesh.save(path + meshname, binary=False)
        print(path + meshname)

        # if overwrite==True:
        #     mesh.save(full_path)

    return mesh, name


def trace_mesh_pg(meshIN, meshOUT, method="spline", **kwargs):
    """
    Interpolate CATHY mesh (structured) into pygimli mesh (structured) using pygimli meshtools
    # Specify interpolation method 'linear, 'spline', 'harmonic'

    """
    meshIN = pg.load(meshIN)
    meshOUT = pg.load(meshOUT)
    out_data = pg.interpolate(meshIN["ER_converted_CATHYmsh*"], meshOUT, method=method)

    return out_data


#%%

def map_layers_2_DEM(layers, DEM, zone, dem_parameters, tol=1e-2):
    """Give a soil unit to each cell and mesh layer, from the depth of the units.

    A mesh layer belongs to the unit that contains its middle.

    Parameters
    ----------
    layers : dict
        ``{unit: [top, bottom]}``, depths below the surface (m).
    DEM : np.ndarray
        Elevation (m), 2D.
    zone : np.ndarray
        Zone map, same shape as ``DEM``.
    dem_parameters : dict
        ``simu.dem_parameters``.
    tol : float, optional
        Tolerance on the depths (m). The default is 0.01.

    Returns
    -------
    np.ndarray
        Unit numbers (layers, rows, columns), to use as ``zone3d`` in ``CATHY.update_soil``.
        NaN where no unit covers the layer.

    Examples
    --------
    >>> import pyCATHY.meshtools as mt
    >>> layers = {1: [0, 0.5], 2: [0.5, 100]}
    >>> zone3d = mt.map_layers_2_DEM(layers, simu.DEM, simu.zone, simu.dem_parameters)
    """
    ltop, lbot = get_layer_depths(dem_parameters)
    zone3d_layers_top, zone3d_layer_bot = get_zone3d_layer_depths(zone, dem_parameters)

    dem_mat3d_layers_top = [DEM - zz for zz in zone3d_layers_top]
    dem_mat3d_layers_bot = [DEM - zz for zz in zone3d_layer_bot]

    zone3d_topflag = []
    for li in range(dem_parameters["nstr"]):
        zone3d_topflag_li = np.full(np.shape(dem_mat3d_layers_top[0]), np.nan)

        # elevation of the midpoint of mesh sub-layer li (same units/space as DEM)
        mesh_mid_li = 0.5 * (dem_mat3d_layers_top[li] + dem_mat3d_layers_bot[li])

        for ll in layers.keys():
            target_top = abs(layers[ll][0])
            target_bot = abs(layers[ll][1])

            layers_adj_top = DEM - target_top   # elevation of zone top (shallower -> higher)
            layers_adj_bot = DEM - target_bot   # elevation of zone bottom (deeper -> lower)

            # mesh sub-layer li belongs to zone ll if its midpoint elevation
            # falls between the zone's bottom and top elevation
            cond = (mesh_mid_li <= layers_adj_top + tol) & (mesh_mid_li >= layers_adj_bot - tol)

            zone3d_topflag_li[cond] = ll

        zone3d_topflag.append(zone3d_topflag_li)

    zone3d_topflag = np.array(zone3d_topflag)
    return zone3d_topflag

def get_zone3d_layer_depths(zone_raster, dem_parameters):
    '''
    Return a 3d matrice with dimension [Number of layers, X cells, Y cells]

    Parameters
    ----------
    zone_raster : TYPE
        DESCRIPTION.
    dem_parameters : TYPE
        DESCRIPTION.

    Returns
    -------
    TYPE
        DESCRIPTION.

    '''

    zone3d_top = []
    zone3d_bot = []
    zone3d_raster = np.array([zone_raster] * dem_parameters["nstr"])

    for li in range(dem_parameters["nstr"]):
        top, bot = get_layer_depth(dem_parameters, li)
        zone3d_top.append(zone3d_raster[li] * top)
        zone3d_bot.append(zone3d_raster[li] * bot)

    return np.array(zone3d_top), np.array(zone3d_bot)


def get_layer_depths(dem_parameters):
    """Top and bottom depths (m) of all the mesh layers.

    Parameters
    ----------
    dem_parameters : dict
        ``simu.dem_parameters``.

    Returns
    -------
    layers_top, layers_bottom : list of float
        Depths below the surface, from the first layer to the last.

    Examples
    --------
    >>> top, bottom = mt.get_layer_depths(simu.dem_parameters)
    """

    layers_top = []
    layers_bottom = []
    for li in range(dem_parameters["nstr"]):
        layeri_top, layeri_bottom = get_layer_depth(dem_parameters, li)
        layers_top.append(layeri_top)
        layers_bottom.append(layeri_bottom)
    return layers_top, layers_bottom


def get_layer_depth(dem_parameters, li):
    """Top and bottom depths (m) of one mesh layer.

    Parameters
    ----------
    dem_parameters : dict
        ``simu.dem_parameters``.
    li : int
        Index of the layer, from 0.

    Returns
    -------
    top, bottom : float
    """

    if type(dem_parameters["zratio(i),i=1,nstr"]) != list:
        dempar = dem_parameters["zratio(i),i=1,nstr"].split("\t")
        dempar_ratio = [float(d) for d in dempar]
    else:
        dempar_ratio = [float(d) for d in dem_parameters["zratio(i),i=1,nstr"]]

    if li == 0:
        layeri_top = 0
    else:
        layeri_top = np.cumsum(dempar_ratio[0:li])[-1] * (dem_parameters["base"])
    if (li + 1) < len(dempar_ratio):
        layeri_bottom = np.cumsum(dempar_ratio[0 : li + 1])[-1] * (
            dem_parameters["base"]
        )
    else:
        layeri_bottom = dem_parameters["base"]
    return layeri_top, layeri_bottom


def zone3d(zone, dem_parameters):
    """Repeat the 2D zone map for every mesh layer.

    Parameters
    ----------
    zone : np.ndarray
        2D zone map.
    dem_parameters : dict
        ``simu.dem_parameters``.

    Returns
    -------
    list of np.ndarray
        One map per layer.
    """

    # define zone in 3dimension - duplicate number of layer (nstr) times
    # ---------------------------------------------------------------
    zones3d = [zone] * dem_parameters["nstr"]

    # fig, axs = plt.subplots(
    #     int(dem_parameters["nstr"] / 2) + 1,
    #     2,
    #     sharex=True,
    #     sharey=(True),
    #     constrained_layout=False,
    # )
    # plt.tight_layout()
    # axs = axs.ravel()
    # for li in range(dem_parameters["nstr"]):
    #     layeri_top, layeri_bottom = get_layer_depth(dem_parameters, li)
    #     layer_str = (
    #         "[" + str(f"{layeri_top:.2E}") + "-" + str(f"{layeri_bottom:.2E}") + "]"
    #     )

    #     pmesh = cplt.show_raster(
    #         zones3d[li], prop=layer_str, cmap="jet", ax=axs[li], vmin=0, vmax=1
    #     )

    # plt.colorbar(pmesh, ax=axs[:], location="right", shrink=0.6, cmap="jet")
    # plt.tight_layout()

    return zones3d


def create_layers_inzones3d(simu, zones3d, layers_names, layers_depths=[[0, 1e99]]):

    # Loop over layers and zones and change flag if depth conditions is not respected
    # ----------------------------------------------------------------------------
    zones3d_layered = np.ones(np.shape(zones3d))
    for li in range(simu.dem_parameters["nstr"]):

        layeri_top, layeri_bottom = get_layer_depth(simu, li)
        # layer_str = '[' + str(layeri_top) + '-' + str(layeri_bottom) + ']'

        for zi in range(len(layers_names)):
            print("layers %i analysis" % zi)
            # print(layers_depths[zi][0])
            # print(layeri_top)
            # print(layers_depths[zi][1])
            # print(layeri_bottom)
            zi = 0

            # print(layers_depths[zi][0]<=layeri_top)
            # if depth of zone i is sup to mesh layers depth
            # ---------------------------------------------------------------------
            # if (layers_depths[zi][0]>=layeri_top) & (layers_depths[zi][1]<layeri_bottom):
            if (layers_depths[zi][0] <= layeri_top) & (
                layers_depths[zi][1] >= layeri_bottom
            ):
                # if (depths_ordered[zi][1]>=layeri_bottom):
                print("conds ok --> zi:" + str(zi))
                print(layers_depths[zi])
                print(layeri_top, layeri_bottom)

                zones3d_layered[li][zones3d[li] == zi + 1] = zi + 2
                print(
                    "replacing "
                    + str(np.sum(zones3d[li] == zi + 1))
                    + " values by"
                    + str(zi + 1)
                )

                if 10.5 * layers_depths[zi][1] < layeri_bottom:
                    raise ValueError(
                        "Required layer is finer than mesh layers - refine mesh"
                    )
            else:
                print("conds not ok")
                print(layers_depths[zi])
                print(layeri_top, layeri_bottom)

    return zones3d_layered


def plot_zones3d_layered(simu, zones3d_layered):

    fig, axs = plt.subplots(
        int(simu.dem_parameters["nstr"] / 2) + 1,
        2,
        sharex=False,
        sharey=(False),
        constrained_layout=False,
    )
    axs = axs.flat
    for li in range(simu.dem_parameters["nstr"]):

        layeri_top, layeri_bottom = get_layer_depth(simu, li)
        layer_str = "[" + str(layeri_top) + "-" + str(layeri_bottom) + "]"

        pmesh = cplt.show_raster(
            zones3d_layered[li],
            prop=layer_str,  # , cmap='jet',
            ax=axs[li],
            vmin=0,
            vmax=2,
        )

    plt.colorbar(pmesh, ax=axs[:], location="right", shrink=0.6, cmap="jet")
    plt.tight_layout()


def het_soil_layers_mapping_generic(
    simu, propertie_names, SPP, layers_names, layers_depths
):

    # extend to 3d the zone raster file
    # -----------------------------------
    zones3d = zone3d(simu)

    # insert layers flag into the 3d the zone raster file
    # -----------------------------------
    zones3d_layered = create_layers_inzones3d(
        simu, zones3d, layers_names, layers_depths
    )

    # plot 3d zones files layered
    # ------------------------------------------
    plot_zones3d_layered(simu, zones3d_layered)

    # np.shape(zones3d_layered)
    # np.shape(zones3d_axis_swap)

    # Loop over soil properties names
    # -------------------------------------------------
    index_raster = np.arange(0, simu.hapin["N"] * simu.hapin["M"])
    zones3d_axis_swap = np.swapaxes(zones3d_layered, 0, 2)
    prop_df = []  # properties dataframe
    layers_id = ["L" + str(i + 1) for i in range(simu.dem_parameters["nstr"])]
    layers_id = np.flipud(layers_id)

    for i, p in enumerate(propertie_names):

        p_df = np.zeros(np.shape(zones3d_axis_swap))

        # Loop over soil layers and assign value of soil properties
        # -------------------------------------------------
        for k, lname in enumerate(layers_names):
            p_df[zones3d_axis_swap == k + 1] = SPP[k][i]

        df_tmp = pd.DataFrame(
            np.vstack(p_df),
            columns=layers_id,
            index=index_raster,
        )

        prop_df.append(df_tmp)

    SoilPhysProp_df_het_layers_p = pd.concat(prop_df, axis=1, keys=propertie_names)
    SoilPhysProp_df_het_layers_p.index.name = "id raster"
    SoilPhysProp_df_het_layers_p.columns.names = ["soilp", "layerid"]

    SPP_map_dict = {}
    for p in propertie_names:
        SPP_map_dict[p] = []
        for li in range(simu.dem_parameters["nstr"]):
            v = SoilPhysProp_df_het_layers_p.iloc[0][p].loc["L" + str(li + 1)]
            SPP_map_dict[p].append(v)

    return SoilPhysProp_df_het_layers_p, SPP_map_dict


def _subplot_cellsMarkerpts(mesh_pv_attributes, xyz_layers0, xyzlayers1):

    pl = pv.Plotter(shape=(1, 2))
    # pl.add_mesh(mesh_pv_attributes,
    #             show_edges=True,
    #             )
    pl.show_grid()

    actor = pl.add_points(
        xyz_layers0[:, :-1],
        point_size=10,
        scalars=xyz_layers0[:, -1],
    )
    pl.subplot(0, 1)

    pl.show_grid()

    actor = pl.add_points(
        xyzlayers1[:, :-1],
        point_size=10,
        scalars=xyzlayers1[:, -1],
    )

    pl.show()


def _plot_cellsMarkerpts(mesh_pv_attributes, xyz_layers):

    pl = pv.Plotter()
    pl.add_mesh(mesh_pv_attributes, show_edges=True, opacity=0.4)
    pl.show_grid()

    actor = pl.add_points(
        xyz_layers[:, :-1],
        point_size=10,
        scalars=xyz_layers[:, -1],
    )
    pl.set_scale(zscale=5)
    pl.show()


def _find_nearest_point2DEM(
    to_nodes,
    mesh_pv_attributes,
    # xyz_layers_cells=[],
    xyz_layers=[],
    saveMeshPath=None,
    marker_name='zone3d',
):

    if to_nodes:
        # loop over mesh cell centers and find nearest point to dem
        # ----------------------------------------------------------------
        node_markers = []
        for nmesh in mesh_pv_attributes.points:
            # euclidean distance
            d = (
                (xyz_layers[:, 0] - nmesh[0]) ** 2
                + (xyz_layers[:, 1] - nmesh[1]) ** 2
                + (xyz_layers[:, 2] - nmesh[2]) ** 2
            )** 0.5
            node_markers.append(xyz_layers[np.argmin(d), 3])
        # add data to the mesh
        # ----------------------------------------------------------------
        # mesh_pv_attributes["node_markers_old"] = node_markers
    else:
        # Get the mesh cell centers
        cell_centers = mesh_pv_attributes.cell_centers().points

        # Create a KDTree from xyz_layers_cells
        tree = KDTree(xyz_layers[:, :3])

        # Find the nearest neighbors for each cell center
        distances, indices = tree.query(cell_centers, k=1)

        # Get the cell_markers values based on the nearest neighbors
        cell_markers = xyz_layers[indices, 3]

        # Add the data to the mesh
        mesh_pv_attributes[f"cell_markers_{marker_name}"] = cell_markers
        nodepv = mesh_pv_attributes.cell_data_to_point_data()
        noderounded = [np.ceil(npv) for npv in nodepv.point_data[f'cell_markers_{marker_name}']]
        mesh_pv_attributes[f'node_markers_{marker_name}'] = noderounded

    if saveMeshPath is not None:
        mesh_pv_attributes.save(saveMeshPath,binary=False)


def map_param_to_layers(ltop, lbot, depth_ranges, layer_values):
    """
    Generic function to map any soil parameter values to layers based on depth ranges.
    
    Parameters:
        ltop: list of layer top depths
        lbot: list of layer bottom depths
        depth_ranges: list of [top, bot] depth ranges
        layer_values: list of values (scalar or list) for each depth range.
                      If list, returns a 2D array (n_layers x n_params).
                      If scalar, returns a 1D array (n_layers,).
    
    Returns:
        numpy array of shape (n_layers,) or (n_layers, n_params)
    """
    n_layers = len(ltop)
    
    # Normalize values to always be lists
    normalized_values = [
        v if isinstance(v, (list, tuple, np.ndarray)) else [v]
        for v in layer_values
    ]
    n_params = len(normalized_values[0])
    
    result = np.full((n_layers, n_params), np.nan)
    
    for i, (top, bot) in enumerate(zip(ltop, lbot)):
        mid = (float(top) + float(bot)) / 2.0
        
        for depth_range, values in zip(depth_ranges, normalized_values):
            if depth_range[0] <= mid <= depth_range[1]:
                result[i] = values
                break
    
    # Squeeze to 1D if only one parameter
    return result.squeeze() if n_params == 1 else result

def add_markers_zone3d_2_mesh(
    zones3d_layered,
    dem,
    mesh_pv_attributes,
    dem_parameters,
    hapin,
    grid3d,
    to_nodes=False,
    show=False,
    saveMeshPath=None,
    ):
    """Write the soil units of a 3D map on the mesh.

    Parameters
    ----------
    zones3d_layered : np.ndarray
        Unit numbers (layers, rows, columns), see :func:`map_layers_2_DEM`.
    dem : np.ndarray
        Elevation (m).
    mesh_pv_attributes : pyvista mesh
        ``simu.mesh_pv_attributes``.
    dem_parameters, hapin, grid3d : dict
        Attributes of the ``CATHY`` object with the same names.
    to_nodes : bool, optional
        Write on the nodes instead of the cells. The default is False.
    show : bool, optional
        The default is False.
    saveMeshPath : str, optional
        File where the mesh is saved.
    """

    # Create a regular mesh from the DEM x and y coordinates and elevation
    # ------------------------------------------------------------------
    x, y = cplt.get_dem_coords(dem,hapin=hapin)
    dem_flip = dem
    xgrid, ygrid = np.meshgrid(x, y)
    grid_coords_dem = np.array(
        [
            np.ravel(xgrid),
            np.ravel(ygrid),
        ]
    ).T
    
    # Get layer top and bottom
    # ------------------------------------------------------------------
    zone3d_top = []
    zone3d_bot = []
    for li in range(dem_parameters["nstr"]):
        top, bot = get_layer_depth(dem_parameters, li)
        zone3d_top.append(np.ones(np.shape(zones3d_layered[li]))*top)
        zone3d_bot.append(np.ones(np.shape(zones3d_layered[li]))*bot)

    zone3d_top = np.array(zone3d_top)
    zone3d_bot = np.array(zone3d_bot)

    # if to_nodes:
    dem_mat3d_layers = [dem_flip - zz for zz in zone3d_top-(zone3d_top-zone3d_bot)/2]

    # Reduce all to 1D
    # ------------------------------------------------------------------
    dem_mat_stk = np.ravel(dem_mat3d_layers)
    grid_coords_stk_rep = np.vstack(np.array([grid_coords_dem] * dem_parameters["nstr"]))
    zones3d_col_stk = np.ravel(zones3d_layered)
    xyz_layers = np.c_[grid_coords_stk_rep, dem_mat_stk, zones3d_col_stk]

    # Plot to check position of points VS mesh
    # ------------------------------------------------------------------
    if show:
        _plot_cellsMarkerpts(mesh_pv_attributes,
                             xyz_layers,
                             )

    # Assign marker to mesh and overwrite it
    # ------------------------------------------------------------------
    _find_nearest_point2DEM(
        to_nodes,
        mesh_pv_attributes,
        xyz_layers,
        saveMeshPath,
    )
#%%
def map_cells_to_nodes(raster_map, grid3d_shape=None):
    """
    Map a raster to a grid of nodes (providing the mesh is regular).

    Args:
        raster_map (np.ndarray): example 20x20 map.
        grid3d_shape (tuple): Shape of the 3D grid (e.g., (21, 21)).

    Returns:
        np.ndarray: n+1 grid with node values based on the corresponding cell values from raster_map.
    """
    if grid3d_shape is None:
        grid3d_mapped = np.zeros((raster_map.shape[0]+1, raster_map.shape[1]+1))
    else:
        grid3d_mapped = np.zeros(grid3d_shape)

    # Define scaling factor for mapping
    scale_x = (raster_map.shape[0] - 1) / (grid3d_shape[0] - 1)
    scale_y = (raster_map.shape[1] - 1) / (grid3d_shape[1] - 1)

    # Loop over the nodes and map the corresponding value
    for i in range(grid3d_shape[0]):
        for j in range(grid3d_shape[1]):
            # Find the corresponding cell in the veg_map using the scale factor
            x = int(round(i * scale_x))
            y = int(round(j * scale_y))

            # Ensure that indices stay within bounds 
            x = min(max(x, 0), raster_map.shape[0] - 1)
            y = min(max(y, 0), raster_map.shape[1] - 1)

            grid3d_mapped[i, j] = raster_map[x, y]

    return grid3d_mapped

def xarraytoDEM_pad(data_array):
    """Add one row and one column to a raster (time, y, x) by repeating its edge values.

    Cell values then fit a grid with one more node than cells in each direction.

    Parameters
    ----------
    data_array : xr.DataArray
        Raster with the dimensions ``time``, ``y``, ``x``, and a rioxarray transform.

    Returns
    -------
    xr.DataArray
    """
    # Get the resolution (pixel size) directly from the DataArray's transform
    # Get the Affine transform
    transform = data_array.rio.transform()

    # Extract pixel size from the transform
    pixel_size_x = transform.a  # Pixel width (x-direction)
    pixel_size_y = -transform.e  # Pixel height (y-direction, note the negative sign for y)

    # Define padding in pixels
    pad_pixels_y = 1  # Padding in y-direction (top and bottom)
    pad_pixels_x = 1  # Padding in x-direction (left and right)

    # Calculate padding in meters (or coordinate units)
    pad_m_y = pad_pixels_y * (pixel_size_y / 2)  # Padding in y-direction
    pad_m_x = pad_pixels_x * (pixel_size_x / 2)  # Padding in x-direction

    # Apply padding using numpy.pad
    pad_width = ((0, 0), (pad_pixels_y, 0), (0, pad_pixels_x))  # (time, y, x)
    padded_array_np = np.pad(data_array.values,
                             pad_width,
                             mode='edge',
                             # constant_values=np.nan
                             )

    # Create a new xarray.DataArray with the padded data
    padded_data_array = xr.DataArray(
        padded_array_np,
        dims=['time', 'y', 'x'],
        coords={
            'time': data_array.time,
            'y': np.concatenate([data_array.y.values - pad_m_y, [data_array.y.values[-1] + pad_m_y]]),
            'x': np.concatenate([data_array.x.values - pad_m_x, [data_array.x.values[-1] + pad_m_x]])
        },
        attrs=data_array.attrs  # Preserve metadata
    )
    return padded_data_array

    
# file: mesh_utils.py


def build_mesh_dataset(simu, raster_DEM_masked=None, plot_grid=False):
    """
    Build an xarray.Dataset from a simulation object (simu) and optionally a DEM mask.

    Parameters
    ----------
    simu : object
        Simulation object containing mesh_pv_attributes and hapin attributes.
    raster_DEM_masked : 2D numpy array, optional
        Masked DEM raster (2D boolean or 0/1 mask). If None, mask variables are skipped.
    plot_grid : bool, optional
        If True, plots the structured 2D grid. Default is False.

    Returns
    -------
    ds_mesh : xarray.Dataset
        Dataset containing mesh coordinates, optional DEM mask, and node-level mask.
    """

    # --- Create dataset with node coordinates ---
    N_nodes = simu.mesh_pv_attributes.points.shape[0]
    ds_mesh = xr.Dataset(
        coords={
            "node": np.arange(N_nodes),
            "x": ("node", simu.mesh_pv_attributes.points[:, 0]),
            "y": ("node", simu.mesh_pv_attributes.points[:, 1]),
            "z": ("node", simu.mesh_pv_attributes.points[:, 2])
        },
        attrs={
            "N_cells": getattr(simu, "N_cells", None)
        }
    )

    # --- Add raster DEM mask if provided ---
    if raster_DEM_masked is not None:
        ds_mesh["mask"] = (("y", "x"), raster_DEM_masked)

        # --- Extract hapin grid info ---
        dx = simu.hapin["delta_x"]
        dy = simu.hapin["delta_y"]
        x0 = simu.hapin["xllcorner"]
        y0 = simu.hapin["yllcorner"]
        Nx = simu.hapin["N"]
        Ny = simu.hapin["M"]

        # --- Convert node coordinates to raster indices ---
        ix = ((ds_mesh.x.values - x0) / dx).astype(int)
        iy = ((ds_mesh.y.values - y0) / dy).astype(int)

        # Clip indices to raster bounds
        ix = np.clip(ix, 0, Nx - 1)
        iy = np.clip(iy, 0, Ny - 1)

        # --- Build boolean mask per node ---
        mask_array = raster_DEM_masked  # shape (Ny, Nx)
        bool_mask_nodes = mask_array[iy, ix]

        # Add node mask to dataset
        ds_mesh["mask_node"] = (("node",), bool_mask_nodes)

    # --- Optionally plot structured 2D grid ---
    if plot_grid:
        fig, ax = plt.subplots(figsize=(6, 5))
        ax.set_title("Structured 2D grid (hapin)")
        ax.set_aspect("equal")

        for xval in ds_mesh.x.values:
            ax.plot([xval, xval], [ds_mesh.y.values.min(), ds_mesh.y.values.max()],
                    color="lightgrey", lw=0.5)
        for yval in ds_mesh.y.values:
            ax.plot([ds_mesh.x.values.min(), ds_mesh.x.values.max()],
                    [yval, yval], color="lightgrey", lw=0.5)

        ax.set_xlabel("X")
        ax.set_ylabel("Y")
        plt.show()

        if raster_DEM_masked is not None:
            ds_mesh["mask"].plot.imshow()

    return ds_mesh


def map_grid_to_mesh(
    ds_grid: xr.Dataset,
    ds_mesh: xr.Dataset,
    variables: list[str] | None = None,
    method: str = "nearest",
    x_dim: str = "x",
    y_dim: str = "y",
    time_dim: str = "time",
) -> xr.Dataset:
    """
    Map one or more variables from a regular grid dataset to unstructured mesh nodes.

    This function supports any regular-grid xarray Dataset (e.g. ERA5, MODIS, 
    custom model output) and any mesh Dataset built with `build_mesh_dataset`.
    Interpolation is performed either by nearest-neighbor lookup (fast, no
    dependencies beyond numpy) or bilinear interpolation via
    `scipy.interpolate.RegularGridInterpolator`.

    Parameters
    ----------
    ds_grid : xr.Dataset
        Source dataset on a regular (y, x) grid, optionally with a time dimension.
        Coordinates must include 1-D arrays for `x_dim` and `y_dim`.
        Example sources: ERA5 reanalysis, MODIS EO products, custom model grids.
    ds_mesh : xr.Dataset
        Target unstructured mesh dataset built with `build_mesh_dataset`.
        Must expose node-level coordinates named `x_dim` and `y_dim`
        (both indexed by a `node` dimension) whose values fall within
        the spatial extent of `ds_grid`.
    variables : list of str, optional
        Names of variables in `ds_grid` to map onto the mesh.
        If None (default), all data variables are mapped.
    method : {"nearest", "linear"}, default "nearest"
        Interpolation method:

        - "nearest" : fast argmin-based nearest-neighbor cell lookup.
        - "linear"  : bilinear interpolation using
          `scipy.interpolate.RegularGridInterpolator` (requires scipy).
    x_dim : str, default "x"
        Name of the x coordinate in both datasets.
    y_dim : str, default "y"
        Name of the y coordinate in both datasets.
    time_dim : str, default "time"
        Name of the time dimension in `ds_grid` (ignored if not present).

    Returns
    -------
    xr.Dataset
        Dataset with the same variables as requested, mapped onto mesh nodes.
        Dimensions are `(time, node)` if a time axis is present, else `(node,)`.
        Node coordinates `x`, `y` (and `z` if available) are preserved from
        `ds_mesh`.

    Raises
    ------
    ValueError
        If `method` is not one of {"nearest", "linear"}.
    KeyError
        If any variable in `variables` is not found in `ds_grid`.

    Examples
    --------
    >>> ds_mapped = map_grid_to_mesh(ds_et_coarse, ds_mesh, variables=["ETp", "ETa"])
    >>> ds_mapped = map_grid_to_mesh(ds_era5, ds_mesh, method="linear")
    >>> ds_mapped = map_grid_to_mesh(ds_modis, ds_mesh, variables=["NDVI"],
    ...                              x_dim="lon", y_dim="lat")
    """
    if method not in {"nearest", "linear"}:
        raise ValueError(f"method must be 'nearest' or 'linear', got '{method}'.")

    if variables is None:
        variables = list(ds_grid.data_vars)
    else:
        missing = [v for v in variables if v not in ds_grid]
        if missing:
            raise KeyError(f"Variables not found in ds_grid: {missing}")

    # --- Grid coordinates (must be 1-D and monotonically increasing) ----------
    grid_x = ds_grid[x_dim].values.astype(float)
    grid_y = ds_grid[y_dim].values.astype(float)

    # Ensure ascending order (required by RegularGridInterpolator)
    flip_x = grid_x[-1] < grid_x[0]
    flip_y = grid_y[-1] < grid_y[0]
    if flip_x:
        grid_x = grid_x[::-1]
    if flip_y:
        grid_y = grid_y[::-1]

    # --- Mesh node coordinates ------------------------------------------------
    node_x = ds_mesh[x_dim].values.astype(float)
    node_y = ds_mesh[y_dim].values.astype(float)
    n_nodes = node_x.shape[0]

    # --- Pre-compute nearest indices (used by both methods) -------------------
    if method == "nearest":
        ix = np.argmin(np.abs(grid_x[None, :] - node_x[:, None]), axis=1)
        iy = np.argmin(np.abs(grid_y[None, :] - node_y[:, None]), axis=1)

    # --- Check for time dimension ---------------------------------------------
    has_time = time_dim in ds_grid.dims

    # --- Build node coordinate dict (preserve z if present) ------------------
    node_coords = {
        "node": ds_mesh["node"],
        x_dim: (["node"], node_x.astype(np.float32)),
        y_dim: (["node"], node_y.astype(np.float32)),
    }
    if "z" in ds_mesh.coords:
        node_coords["z"] = (["node"], ds_mesh["z"].values)

    data_arrays = {}

    for var in variables:
        da = ds_grid[var]

        # Align flipped axes in the source array
        if flip_x:
            da = da.isel({x_dim: slice(None, None, -1)})
        if flip_y:
            da = da.isel({y_dim: slice(None, None, -1)})

        values = da.values  # (time, y, x) or (y, x)

        if method == "nearest":
            if has_time:
                mapped = values[:, iy, ix]          # (time, node)
            else:
                mapped = values[iy, ix]             # (node,)

        else:  # bilinear
            if has_time:
                n_time = values.shape[0]
                mapped = np.empty((n_time, n_nodes), dtype=np.float64)
                points = np.column_stack([node_y, node_x])
                for t in range(n_time):
                    interp = RegularGridInterpolator(
                        (grid_y, grid_x),
                        values[t],
                        method="linear",
                        bounds_error=False,
                        fill_value=np.nan,
                    )
                    mapped[t] = interp(points)
            else:
                interp = RegularGridInterpolator(
                    (grid_y, grid_x),
                    values,
                    method="linear",
                    bounds_error=False,
                    fill_value=np.nan,
                )
                mapped = interp(np.column_stack([node_y, node_x]))

        # Build coords for this variable
        if has_time:
            coords = {"time": ds_grid[time_dim], **node_coords}
            dims = [time_dim, "node"]
        else:
            coords = node_coords
            dims = ["node"]

        data_arrays[var] = xr.DataArray(
            mapped.astype(np.float32),
            dims=dims,
            coords=coords,
            attrs={**da.attrs, "mapping_method": method, "mapped_from": "ds_grid"},
        )

    ds_out = xr.Dataset(data_arrays)
    ds_out.attrs.update({
        "mapping_method": method,
        "source_x_dim": x_dim,
        "source_y_dim": y_dim,
        "n_nodes": n_nodes,
    })
    return ds_out


import numpy as np
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from sklearn.metrics import r2_score
import xarray as xr

def plot_mapping_quality(
    ds_grid: xr.Dataset,
    ds_mapped: xr.Dataset,
    variable: str,
    n_time_samples: int = 5,
    time_dim: str = "time",
    x_dim: str = "x",
    y_dim: str = "y",
    seed: int = 42,
):
    """
    QC plot for map_grid_to_mesh output.

    Panels (per sampled time step):
      - Left:  scatter of original (grid, sampled at node coords) vs mapped values + R²
      - Right: spatial map of absolute error per node (bubble plot)

    The "reference" value at each node is obtained by the same nearest-neighbour
    lookup used internally by map_grid_to_mesh, so for method='nearest' the
    error is identically zero and you'll use this with method='linear' to see
    where bilinear departs from nearest.

    For a CRS-independent QC (useful when mesh coords are in local metres),
    the function simply re-samples ds_grid at node (x, y) positions using
    xarray .sel(method='nearest'), which is CRS-agnostic.
    """
    rng = np.random.default_rng(seed)
    
    grid_x = ds_grid[x_dim].values
    grid_y = ds_grid[y_dim].values
    node_x = ds_mapped[x_dim].values
    node_y = ds_mapped[y_dim].values

    # ── Clamp node coords to grid extent (handles offset CRS issues) ──────────
    node_x_clamped = np.clip(node_x, grid_x.min(), grid_x.max())
    node_y_clamped = np.clip(node_y, grid_y.min(), grid_y.max())

    has_time = time_dim in ds_grid.dims
    if has_time:
        n_times = ds_grid.sizes[time_dim]
        sample_idx = rng.choice(n_times, size=min(n_time_samples, n_times), replace=False)
        sample_idx = np.sort(sample_idx)
    else:
        sample_idx = [None]

    n_panels = len(sample_idx)
    fig = plt.figure(figsize=(14, 4.5 * n_panels))
    gs = gridspec.GridSpec(n_panels, 2, figure=fig, hspace=0.45, wspace=0.35)

    all_r2 = []

    for row, tidx in enumerate(sample_idx):

        if has_time:
            da_grid_t = ds_grid[variable].isel({time_dim: tidx})
            da_mapped_t = ds_mapped[variable].isel({time_dim: tidx})
            t_label = str(ds_grid[time_dim].values[tidx])[:10]
        else:
            da_grid_t = ds_grid[variable]
            da_mapped_t = ds_mapped[variable]
            t_label = "static"

        # ── Reference: re-sample grid at (clamped) node positions ─────────────
        ref_vals = np.array([
            float(da_grid_t.sel(
                {x_dim: nx, y_dim: ny}, method="nearest"
            ))
            for nx, ny in zip(node_x_clamped, node_y_clamped)
        ])
        mapped_vals = da_mapped_t.values.astype(float)

        # ── R² and residuals ───────────────────────────────────────────────────
        mask = np.isfinite(ref_vals) & np.isfinite(mapped_vals)
        r2 = r2_score(ref_vals[mask], mapped_vals[mask])
        all_r2.append(r2)
        abs_err = np.abs(mapped_vals - ref_vals)
        rmse = np.sqrt(np.nanmean((mapped_vals - ref_vals) ** 2))

        # ── Left: scatter ──────────────────────────────────────────────────────
        ax_sc = fig.add_subplot(gs[row, 0])
        sc = ax_sc.scatter(
            ref_vals, mapped_vals,
            c=abs_err, cmap="YlOrRd", s=6, alpha=0.6, linewidths=0,
            vmin=0, vmax=np.nanpercentile(abs_err, 95)
        )
        plt.colorbar(sc, ax=ax_sc, label="|error|", pad=0.02, shrink=0.85)

        # 1:1 line
        vmin = min(np.nanmin(ref_vals), np.nanmin(mapped_vals))
        vmax = max(np.nanmax(ref_vals), np.nanmax(mapped_vals))
        ax_sc.plot([vmin, vmax], [vmin, vmax], "k--", lw=1, label="1:1")

        ax_sc.set_xlabel(f"Grid (reference) — {variable}")
        ax_sc.set_ylabel(f"Mapped (mesh) — {variable}")
        ax_sc.set_title(f"{t_label}   R²={r2:.4f}   RMSE={rmse:.4f}", fontsize=10)
        ax_sc.legend(fontsize=8)

        # ── Right: spatial error map ───────────────────────────────────────────
        ax_sp = fig.add_subplot(gs[row, 1])
        err_p95 = np.nanpercentile(abs_err, 95)
        sp = ax_sp.scatter(
            node_x, node_y,
            c=abs_err, cmap="YlOrRd", s=8,
            vmin=0, vmax=err_p95, alpha=0.8, linewidths=0
        )
        plt.colorbar(sp, ax=ax_sp, label="|error|", pad=0.02, shrink=0.85)
        ax_sp.set_xlabel("x (mesh)")
        ax_sp.set_ylabel("y (mesh)")
        ax_sp.set_title(f"Spatial error  {t_label}", fontsize=10)
        ax_sp.set_aspect("equal")

    # ── Summary R² over all sampled time steps ─────────────────────────────────
    fig.suptitle(
        f"{variable} — mapping QC   "
        f"mean R²={np.mean(all_r2):.4f}  "
        f"[{np.min(all_r2):.4f} – {np.max(all_r2):.4f}]",
        fontsize=12, y=1.01
    )
    plt.tight_layout()
    return fig, all_r2


def assert_mask_consistency(ds, var=None, time_dim='time', figsize=(14, 4), plot=True):
    """
    Check whether NaN counts and spatial masks are consistent across time steps
    for any regular-grid xarray Dataset (e.g. ERA5, MODIS, custom model output).

    Parameters
    ----------
    ds       : xarray.Dataset or xarray.DataArray
    var      : str or None
                Variable name to check. If None and ds is a Dataset,
                checks all data variables. If ds is a DataArray, uses it directly.
    time_dim : str, name of the time dimension (default 'time')
    figsize  : tuple, base figure size
    plot     : bool, whether to produce plots (default True)

    Returns
    -------
    dict (per variable) with keys:
        'nan_count'        : DataArray of NaN count per time step
        'mask_equal'       : DataArray of bool per time step
        'n_unique_masks'   : int
        'differing_times'  : array of time steps where mask differs from t=0
        'all_counts_equal' : bool
        'all_masks_equal'  : bool
        'spatial_dims'     : list of spatial dimension names used
    """

    # ------------------------------------------------------------------ #
    # 0. Normalise input → dict of {name: DataArray}                      #
    # ------------------------------------------------------------------ #
    if isinstance(ds, xr.DataArray):
        variables = {ds.name or 'data': ds}
    elif var is not None:
        variables = {var: ds[var]}
    else:
        variables = {v: ds[v] for v in ds.data_vars}

    all_results = {}

    for vname, da in variables.items():

        print("=" * 55)
        print(f"Variable  : {vname}")
        print(f"Shape     : {dict(zip(da.dims, da.shape))}")

        # ------------------------------------------------------------------ #
        # 1. Identify time and spatial dims                                   #
        # ------------------------------------------------------------------ #
        if time_dim not in da.dims:
            print(f"  [SKIP] '{time_dim}' dimension not found.\n")
            continue

        spatial_dims = [d for d in da.dims if d != time_dim]
        print(f"Time dim  : {time_dim}  ({da.sizes[time_dim]} steps)")
        print(f"Space dims: {spatial_dims}")
        print("-" * 55)

        # ------------------------------------------------------------------ #
        # 2. NaN count per time step                                          #
        # ------------------------------------------------------------------ #
        nan_count = da.isnull().sum(dim=spatial_dims)
        total_cells = int(np.prod([da.sizes[d] for d in spatial_dims]))
        all_counts_equal = bool(np.all(nan_count.values == nan_count.values[0]))

        print("NaN count per time step:")
        print(f"  Total cells : {total_cells}")
        print(f"  Min  : {int(nan_count.values.min())}")
        print(f"  Max  : {int(nan_count.values.max())}")
        print(f"  Mean : {nan_count.values.mean():.1f}")
        print(f"  Std  : {nan_count.values.std():.2f}")
        print(f"  All equal   : {all_counts_equal}")

        # ------------------------------------------------------------------ #
        # 3. Spatial mask consistency                                         #
        # ------------------------------------------------------------------ #
        nan_mask        = da.isnull()
        ref_mask        = nan_mask.isel({time_dim: 0})
        mask_equal      = (nan_mask == ref_mask).all(dim=spatial_dims)
        all_masks_equal = bool(mask_equal.all().values)
        differing_times = da[time_dim].values[~mask_equal.values]

        print("-" * 55)
        print("Spatial mask consistency (vs. t=0):")
        print(f"  All identical   : {all_masks_equal}")
        print(f"  Differing steps : {len(differing_times)}")
        if 0 < len(differing_times) <= 10:
            print(f"  → {differing_times}")
        elif len(differing_times) > 10:
            print(f"  → first 10: {differing_times[:10]} ...")

        # ------------------------------------------------------------------ #
        # 4. Unique masks                                                     #
        # ------------------------------------------------------------------ #
        flat     = nan_mask.values.reshape(da.sizes[time_dim], -1)
        n_unique = len(np.unique(flat, axis=0))
        print(f"  Unique masks    : {n_unique}")
        print("=" * 55)

        # ------------------------------------------------------------------ #
        # 5. Plots (optional)                                                 #
        # ------------------------------------------------------------------ #
        if plot:
            fig, axes = plt.subplots(1, 3, figsize=figsize)
            fig.suptitle(f"{vname}  —  NaN consistency check", fontweight='bold')

            # (a) NaN count time series
            nan_count.plot(ax=axes[0])
            axes[0].axhline(nan_count.values[0], color='red',
                            linestyle='--', linewidth=0.8, label='t=0 value')
            axes[0].set_title("NaN count over time")
            axes[0].set_xlabel(time_dim)
            axes[0].set_ylabel("NaN count")
            axes[0].legend(fontsize=8)

            # (b) Time steps where mask differs from t=0
            axes[1].imshow(
                (~mask_equal.values).reshape(1, -1),
                aspect='auto', cmap='Reds', interpolation='none',
                extent=[0, da.sizes[time_dim], 0, 1]
            )
            axes[1].set_title("Mask differs from t=0\n(red = different)")
            axes[1].set_xlabel("Time index")
            axes[1].set_yticks([])

            # (c) Reference NaN mask (first time step)
            ref_slice = ref_mask
            extra = [d for d in ref_slice.dims if d not in
                     ['x', 'y', 'lon', 'lat', 'longitude', 'latitude']]
            for d in extra:
                ref_slice = ref_slice.isel({d: 0})

            if ref_slice.ndim == 2:
                axes[2].imshow(ref_slice.values, cmap='Greys', interpolation='none',
                               origin='upper')
                axes[2].set_title("Reference NaN mask (t=0)\n(black = NaN)")
                axes[2].set_xlabel(ref_slice.dims[1])
                axes[2].set_ylabel(ref_slice.dims[0])
            else:
                axes[2].text(0.5, 0.5, "Cannot plot\n(not 2-D after squeezing)",
                             ha='center', va='center')
                axes[2].set_title("Reference mask")

            plt.tight_layout()
            plt.show()

        all_results[vname] = {
            'nan_count'       : nan_count,
            'mask_equal'      : mask_equal,
            'n_unique_masks'  : n_unique,
            'differing_times' : differing_times,
            'all_counts_equal': all_counts_equal,
            'all_masks_equal' : all_masks_equal,
            'spatial_dims'    : spatial_dims,
            'ref_mask'        : ref_mask,
        }

    return all_results if len(all_results) > 1 else next(iter(all_results.values()))