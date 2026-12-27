"""Read geophysical and geological data as points, to build a :class:`pyCATHY.soil3d.SoilModel`.

Every function returns a table with the columns ``x``, ``y`` (map coordinates, m), ``z``
(elevation, m) or ``depth`` (below the surface, m), and ``value``. Tables from several sources can
be joined with ``pandas.concat`` and given to :meth:`pyCATHY.soil3d.SoilModel.from_points`.

pyGIMLi, EMagPy and meshio are optional: these functions work on the objects or files that they
give.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd


def section_to_points(distance, z, value, line) -> pd.DataFrame:
    """
    Place a vertical 2D section along its line on the map.

    Parameters
    ----------
    distance, z : array
        Position along the line (m, from its first point) and elevation (m) of the values.
    value : array
        Values, for example resistivities (ohm.m).
    line : array, shape (n, 2)
        Map coordinates (x, y) of the line: its two ends, or more points if it is not straight.
        Values before the start or after the end are left out.

    Returns
    -------
    DataFrame
        Columns ``x``, ``y``, ``z``, ``value``.
    """
    line = np.asarray(line, dtype=float)
    if line.ndim != 2 or line.shape[1] != 2 or len(line) < 2:
        raise ValueError("line must be a list of at least two (x, y) points")
    along = np.append(0, np.cumsum(np.hypot(*np.diff(line, axis=0).T)))
    distance, z, value = (np.asarray(a, dtype=float).ravel() for a in (distance, z, value))
    if not len(distance) == len(z) == len(value):
        raise ValueError("distance, z and value must have the same length")
    on_line = (distance >= 0) & (distance <= along[-1])
    distance = distance[on_line]
    return pd.DataFrame({
        "x": np.interp(distance, along, line[:, 0]), "y": np.interp(distance, along, line[:, 1]),
        "z": z[on_line], "value": value[on_line],
    })


def pygimli_to_points(mesh, value, line=None, min_coverage=None, coverage=None) -> pd.DataFrame:
    """
    Result of a pyGIMLi inversion, at the cell centres.

    Parameters
    ----------
    mesh : pygimli.Mesh
        Mesh of the result, for example ``manager.paraDomain``. In 2D, x is the distance along the
        line and y the elevation. In 3D, the coordinates are those of the map.
    value : array
        One value per cell, for example ``manager.paraModel()``.
    line : array, shape (n, 2), optional
        Map coordinates of the line, for a 2D mesh (see :func:`section_to_points`).
    coverage : array, optional
        Coverage of the cells, for example ``manager.coverage()``.
    min_coverage : float, optional
        Leaves out the cells with less coverage: the data hardly see them.

    Returns
    -------
    DataFrame
        Columns ``x``, ``y``, ``z``, ``value``.
    """
    centres = np.array([[c.center().x(), c.center().y(), c.center().z()] for c in mesh.cells()])
    value = np.asarray(value, dtype=float)
    if len(value) != len(centres):
        raise ValueError(f"{len(value)} values for a mesh of {len(centres)} cells")
    keep = np.ones(len(value), dtype=bool)
    if min_coverage is not None:
        if coverage is None:
            raise ValueError("min_coverage needs coverage")
        keep = np.asarray(coverage, dtype=float) >= min_coverage
    centres, value = centres[keep], value[keep]
    if mesh.dim() == 2:
        if line is None:
            raise ValueError("a 2D mesh needs line, the map coordinates of the section")
        return section_to_points(centres[:, 0], centres[:, 1], value, line)
    return pd.DataFrame({"x": centres[:, 0], "y": centres[:, 1], "z": centres[:, 2], "value": value})


def profiles_to_points(xy, bottoms, values, depths) -> pd.DataFrame:
    """
    Layered profiles, such as the result of an EM inversion, sampled at given depths.

    Parameters
    ----------
    xy : array, shape (stations, 2)
        Map coordinates of the stations.
    bottoms : array, shape (stations, layers - 1)
        Depth of the bottom of every layer but the last (m).
    values : array, shape (stations, layers)
        Value of every layer.
    depths : array
        Depths where the profiles are sampled (m).

    Returns
    -------
    DataFrame
        Columns ``x``, ``y``, ``depth``, ``value``.
    """
    xy, depths = np.asarray(xy, dtype=float), np.asarray(depths, dtype=float)
    bottoms, values = np.asarray(bottoms, dtype=float), np.asarray(values, dtype=float)
    if bottoms.shape != (len(xy), values.shape[1] - 1) or len(values) != len(xy):
        raise ValueError(f"{len(xy)} stations and values {values.shape} need bottoms of shape "
                         f"{(len(xy), values.shape[1] - 1)}, got {bottoms.shape}")
    layer = (depths[None, :, None] >= bottoms[:, None, :]).sum(axis=-1)
    return pd.DataFrame({
        "x": np.repeat(xy[:, 0], len(depths)), "y": np.repeat(xy[:, 1], len(depths)),
        "depth": np.tile(depths, len(xy)), "value": np.take_along_axis(values, layer, axis=1).ravel(),
    })


def emagpy_to_points(problem, depths, index=0) -> pd.DataFrame:
    """
    Resistivity from an EMagPy inversion.

    Parameters
    ----------
    problem : emagpy.Problem
        Problem after ``invert``. The survey needs the map coordinates of the stations.
    depths : array
        Depths where the profiles are sampled (m). Stay within the depth that the coils see.
    index : int
        Survey number.

    Returns
    -------
    DataFrame
        Columns ``x``, ``y``, ``depth`` and ``value`` (resistivity in ohm.m: 1000 / conductivity
        in mS/m).
    """
    xy = problem.surveys[index].df[["x", "y"]].to_numpy()
    return profiles_to_points(xy, problem.depths[index], 1000 / np.asarray(problem.models[index]), depths)


def mesh_to_points(mesh, name) -> pd.DataFrame:
    """
    Values of a mesh, from PyVista or from a file.

    Parameters
    ----------
    mesh : pyvista.DataSet or str
        Mesh in map coordinates (z = elevation, m), or a file that PyVista or meshio can read.
    name : str
        Name of the array.

    Returns
    -------
    DataFrame
        Columns ``x``, ``y``, ``z``, ``value``. Cell arrays are placed at the cell centres.
    """
    if isinstance(mesh, (str, os.PathLike)):
        import pyvista as pv

        mesh = pv.read(mesh)
    if name in mesh.cell_data:
        points, value = mesh.cell_centers().points, mesh.cell_data[name]
    elif name in mesh.point_data:
        points, value = mesh.points, mesh.point_data[name]
    else:
        raise ValueError(f"the mesh has no array '{name}', it has {mesh.array_names}")
    points = np.asarray(points, dtype=float)
    return pd.DataFrame({"x": points[:, 0], "y": points[:, 1], "z": points[:, 2],
                         "value": np.asarray(value)})


def boreholes_to_points(logs, step=0.1) -> pd.DataFrame:
    """
    Borehole logs, sampled at regular depths.

    Parameters
    ----------
    logs : DataFrame
        One row per interval, with the columns ``x``, ``y``, ``top``, ``bottom`` (depths, m) and
        ``unit`` (name of the soil unit).
    step : float
        Distance between the samples (m).

    Returns
    -------
    DataFrame
        Columns ``x``, ``y``, ``depth``, ``unit``.
    """
    missing = {"x", "y", "top", "bottom", "unit"} - set(logs.columns)
    if missing:
        raise ValueError(f"the logs have no column {sorted(missing)}")
    parts = []
    for row in logs.itertuples():
        if not row.bottom > row.top:
            raise ValueError(f"interval with bottom <= top: {row}")
        n = max(int(np.ceil((row.bottom - row.top) / step)), 1)
        depth = row.top + (np.arange(n) + 0.5) * (row.bottom - row.top) / n
        parts.append(pd.DataFrame({"x": row.x, "y": row.y, "depth": depth, "unit": str(row.unit)}))
    return pd.concat(parts, ignore_index=True)
