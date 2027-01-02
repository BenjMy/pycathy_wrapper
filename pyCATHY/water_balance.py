"""Water balance of each surface node (pixel) of a CATHY run.

For a surface node and a period, in mm of water::

    rain + irrigation = et + lateral + root_transfer + storage_root + storage_below (+ closure)

:func:`water_balance` computes every term from the outputs of a finished run, :func:`sum_periods` adds them per day,
week or any other period, and :func:`mean_by_group` averages them over groups of nodes (plants, treatments).

No term is the remainder of the others: the flow between the nodes is computed from the pressure heads, with the
elements and the relative conductivity of CATHY. ``closure`` is therefore a check of the balance.
"""
from __future__ import annotations

import os
import warnings

import numpy as np
import pandas as pd

MM = 1000.0


# --- geometry ---------------------------------------------------------------------------------------------------------
def _tetra_geometry(nodes, tetra):
    """Volume of the tetrahedra (nel) and gradient of their four shape functions (nel, 4, 3)."""
    p = nodes[tetra]
    edges = p[:, 1:] - p[:, :1]
    volume = np.abs(np.linalg.det(edges)) / 6
    inverse = np.linalg.inv(edges)                                   # its columns are the gradients of nodes 2 to 4
    gradient = np.concatenate([-inverse.sum(2, keepdims=True), inverse], axis=2).transpose(0, 2, 1)
    return volume, gradient


def node_volumes(nodes, tetra):
    """Soil volume (m3) of each mesh node: a quarter of the tetrahedra around it, as in CATHY.

    Parameters
    ----------
    nodes : array (n, 3)
        Coordinates of the mesh nodes.
    tetra : array of int (nel, 4)
        Nodes of each tetrahedron, counted from 0.
    """
    volume, _ = _tetra_geometry(np.asarray(nodes, float), tetra)
    return np.bincount(np.ravel(tetra), np.repeat(volume / 4, 4), minlength=len(nodes))


def surface_areas(nodes, tetra, n_surface):
    """Horizontal area (m2) of each surface node: a third of the surface triangles around it, as in CATHY."""
    at_surface = tetra < n_surface
    top = at_surface.sum(1) == 3
    triangles = tetra[top][at_surface[top]].reshape(-1, 3)
    a, b, c = (np.asarray(nodes, float)[triangles[:, i], :2] for i in range(3))
    u, v = b - a, c - a
    area = np.abs(u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]) / 2
    return np.bincount(triangles.ravel(), np.repeat(area / 3, 3), minlength=n_surface)


# --- flow between nodes -----------------------------------------------------------------------------------------------
def _relative_conductivity(psi, n, psi_s):
    """Van Genuchten-Mualem relative conductivity (``IVGHU = 0`` in CATHY)."""
    m = 1 - 1 / n
    se = (1 + np.abs(np.minimum(psi, 0) / psi_s) ** n) ** -m
    return np.sqrt(se) * (1 - (1 - np.minimum(se, 1) ** (1 / m)) ** m) ** 2


class _Flow:
    """Flow between the mesh nodes, with the finite elements of CATHY."""

    PAIRS = np.array([(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])

    def __init__(self, nodes, tetra, conductivity, root_zone, n_surface):
        """conductivity: saturated, along x, y and z (nel, 3). root_zone: is each node in the root zone?"""
        volume, gradient = _tetra_geometry(nodes, tetra)
        a, b = self.PAIRS.T
        # water going from node i to node j = factor * relative conductivity * (head i - head j)
        self.factor = -np.einsum("e,epk,ek,epk->ep", volume, gradient[:, a], conductivity, gradient[:, b])
        self.tetra, self.z, self.n_surface = tetra, nodes[:, 2], n_surface
        self.i, self.j = tetra[:, a], tetra[:, b]
        self.column_i, self.column_j = self.i % n_surface, self.j % n_surface
        root_i, root_j = root_zone[self.i], root_zone[self.j]
        same = self.column_i == self.column_j
        self.down = np.where(same & root_i & ~root_j, 1.0, 0) - np.where(same & ~root_i & root_j, 1.0, 0)
        self.side = {True: (~same & root_i, ~same & root_j), False: (~same & ~root_i, ~same & ~root_j)}

    def __call__(self, psi, kr):
        """(drainage below the roots, lateral outflow of the root zone, lateral outflow below it), m3/s per column."""
        head = psi + self.z
        q = self.factor * kr[self.tetra].mean(1)[:, None] * (head[self.i] - head[self.j])
        total = lambda column, values: np.bincount(column.ravel(), values.ravel(), minlength=self.n_surface)
        lateral = [total(self.column_i, q * i) - total(self.column_j, q * j) for i, j in self.side.values()]
        return total(self.column_i, q * self.down), *lateral


# --- forcing and ET ---------------------------------------------------------------------------------------------------
def _per_node(values, n_time, n_surface, name):
    values = np.asarray(values, float)
    if values.ndim < 2:
        values = np.broadcast_to(values.reshape(-1, 1), (n_time, 1))
    if values.shape[0] != n_time or values.shape[1] not in (1, n_surface) or (values < 0).any():
        raise ValueError(f"{name}: give values >= 0, one per time ({n_time}) or one per time and surface node "
                         f"({n_time}, {n_surface})")
    return np.broadcast_to(values, (n_time, n_surface))


def _forcing_index(forcing_times, t):
    """Forcing CATHY applies to a solver step that ends at ``t`` (``atmnxt.f``, IETO = 1)."""
    return np.clip(np.searchsorted(forcing_times, t - 1e-5 * t, side="left") - 1, 0, len(forcing_times) - 1)


def _between_prints(values, known, printed, t):
    """Values of the prints where ``known``, interpolated at the times t; before and after them, the nearest one."""
    out = np.zeros((len(t), values.shape[1]))
    patterns, member = np.unique(known, axis=1, return_inverse=True)
    for k, rows in enumerate(patterns.T):
        if not rows.any():
            continue
        nodes, at = np.flatnonzero(np.ravel(member) == k), printed[rows]
        right = np.clip(np.searchsorted(at, t), 1, max(len(at) - 1, 1))
        if len(at) == 1:
            out[:, nodes] = values[np.ix_(rows, nodes)]
            continue
        w = np.clip((t - at[right - 1]) / (at[right] - at[right - 1]), 0, 1)[:, None]
        v = values[np.ix_(rows, nodes)]
        out[:, nodes] = (1 - w) * v[right - 1] + w * v[right]
    return out


def balance_terms(printed, psi, saturation, sink, steps, forcing_times, rain, etp, root_depth, nodes, tetra, n_surface,
                  soil, irrigation=0.0, transfer_below=None):
    """Balance from arrays. :func:`water_balance` reads them from a project.

    Parameters
    ----------
    printed : array (n_print)
        Output times (s).
    psi, saturation : array (n_print, n)
        Pressure head (m) and saturation of the mesh nodes.
    sink : array (n_print, n_surface)
        Water taken by the roots (m/s), ``ACT. ETRA`` of CATHY.
    steps : array (n_step, 2)
        End and length (s) of the solver steps.
    forcing_times, rain, etp, irrigation, root_depth, transfer_below
        See :func:`water_balance`.
    nodes, tetra, n_surface
        Mesh; ``tetra`` counts the nodes from 0.
    soil : dict
        ``K`` (nel, 3) m/s; ``porosity``, ``n``, ``psi_s`` at the nodes; ``elstor`` (1/m) at the nodes.

    Returns
    -------
    xarray.Dataset
    """
    import xarray as xr

    nodes, printed = np.asarray(nodes, float), np.asarray(printed, float)
    n_time = len(forcing_times)
    rain, etp, irrigation = (_per_node(v, n_time, n_surface, name) for v, name in
                             ((rain, "rain"), (etp, "etp"), (irrigation, "irrigation")))
    area, volume = surface_areas(nodes, tetra, n_surface), node_volumes(nodes, tetra)
    column = np.arange(len(nodes)) % n_surface
    depth = nodes[column, 2] - nodes[:, 2]
    root_zone = depth < np.broadcast_to(np.asarray(root_depth, float), (n_surface,))[column] - 1e-9
    root_zone[:n_surface] = True

    def per_column(values, where):
        return np.array([np.bincount(column, v * where, minlength=n_surface) for v in values]) / area * MM

    water = (np.asarray(saturation) * (soil["porosity"] + soil["elstor"] * np.asarray(psi))) * volume
    storage = {zone: per_column(water, where) for zone, where in (("root", root_zone), ("below", ~root_zone))}

    flow = _Flow(nodes, tetra, soil["K"], root_zone, n_surface)
    kr = _relative_conductivity(np.asarray(psi), soil["n"], soil["psi_s"])
    rates = np.array([flow(p, k) for p, k in zip(np.asarray(psi), kr)]) / area * MM      # (n_print, 3, n_surface)
    dt = np.diff(printed)
    drainage, side_root, side_below = np.moveaxis((rates[1:] + rates[:-1]) / 2 * dt[:, None, None], 1, 0)

    # forcing of each solver step, as CATHY applied it; the ET demand met by rain or irrigation never reaches the roots
    end, length = np.asarray(steps, float).T
    used = (end > printed[0] * (1 + 1e-6)) & (end <= printed[-1] * (1 + 1e-5))
    end, length = end[used], length[used]
    interval = np.clip(np.searchsorted(printed, end * (1 - 1e-5)), 1, len(printed) - 1) - 1
    at = _forcing_index(np.asarray(forcing_times, float), end)
    wet = rain + irrigation
    left = np.maximum(etp - wet, 0)
    at_print = left[_forcing_index(np.asarray(forcing_times, float), printed)]
    demand = at_print > 0
    met = np.divide(sink, at_print, out=np.zeros(at_print.shape), where=demand)
    taken = _between_prints(met, demand, printed, end) * left[at]
    moved = np.where(left[at] > 0, 0, _between_prints(np.asarray(sink, float), ~demand, printed, end))

    def per_interval(rate):
        out = np.zeros((len(dt), n_surface))
        np.add.at(out, interval, rate * length[:, None] * MM)
        return out

    terms = {
        "rain": per_interval(rain[at]), "irrigation": per_interval(irrigation[at]),
        "et": per_interval(taken + np.minimum(etp, wet)[at]), "et_demand": per_interval(etp[at]),
        "et_not_reported": per_interval(np.minimum(etp, wet)[at]),
        "drainage": drainage, "lateral_root": side_root, "lateral_below": side_below,
        "lateral": side_root + side_below, "root_transfer": per_interval(moved),
        "storage_root": np.diff(storage["root"], axis=0), "storage_below": np.diff(storage["below"], axis=0),
    }
    below = np.zeros_like(drainage)
    if transfer_below is not None:                                   # root transfer taken below the root zone
        rate = np.asarray(transfer_below, float)
        below = (rate[1:] + rate[:-1]) / 2 * dt[:, None] * MM
    terms["closure"] = (terms["rain"] + terms["irrigation"] - terms["et"] - terms["lateral"] - terms["root_transfer"]
                        - terms["storage_root"] - terms["storage_below"])
    terms["closure_root"] = (terms["rain"] + terms["irrigation"] - terms["et"] - drainage - side_root
                             - (terms["root_transfer"] - below) - terms["storage_root"])
    dims = ("time", "node")
    ds = xr.Dataset(
        {k: (dims, v, {"units": "mm"}) for k, v in terms.items()},
        coords={"time": ("time", printed[1:], {"units": "s", "long_name": "end of the interval"}),
                "time_start": ("time", printed[:-1]), "x": ("node", nodes[:n_surface, 0]),
                "y": ("node", nodes[:n_surface, 1]), "area": ("node", area, {"units": "m2"})},
        attrs={"storage_root_start": storage["root"][0], "input_volume": float(
            (np.maximum(wet - etp, 0)[at] * length[:, None] * area).sum())})
    return ds


# --- from a project ---------------------------------------------------------------------------------------------------
def _soil_on_mesh(table, tetra, zone, n_surface, volume, n_nodes):
    """Soil table of ``read_soil`` -> K of the elements and mean properties at the nodes."""
    layer = tetra.min(1) // n_surface
    rows = table.loc[list(zip(zone, layer))]
    share = np.repeat(volume, 4)
    at_nodes = lambda name: (np.bincount(tetra.ravel(), np.repeat(rows[name].values, 4) * share, minlength=n_nodes)
                             / np.bincount(tetra.ravel(), share, minlength=n_nodes))
    return {"K": rows[["PERMX", "PERMY", "PERMZ"]].values, "porosity": at_nodes("POROS"), "n": at_nodes("VGNCELL"),
            "psi_s": at_nodes("VGPSATCELL"), "elstor": at_nodes("ELSTOR")}


def water_balance(simu, time, rain, etp, root_depth, irrigation=0.0, transfer_below=None):
    """Water balance of every surface node between the output times of a finished CATHY run.

    Parameters
    ----------
    simu : CATHY
        Project that has run, with no-flow sides and bottom, ``IETO=1`` and a soil cover fraction of 1.
    time : array (n_time)
        Times of the forcing (s), those given to ``update_atmbc``.
    rain, etp, irrigation : array (n_time) or (n_time, n_surface)
        Rain, ET demand and irrigation (m/s, >= 0). ``rain + irrigation - etp`` must be the net flux of ``atmbc``.
    root_depth : float or array (n_surface)
        Bottom of the root zone (m below the surface).
    transfer_below : array (n_print, n_surface), optional
        Water that the roots take below ``root_depth`` when there is no ET demand (m/s), for a CATHY version with
        hydraulic lift. Only ``closure_root`` uses it.

    Returns
    -------
    xarray.Dataset
        One value per interval and surface node, in mm:

        - ``rain``, ``irrigation``: as CATHY applied them. CATHY does not stop its steps at the forcing times, so
          their sum differs slightly from the input.
        - ``et``: actual evapotranspiration. ``et_not_reported`` is the part that rain or irrigation met directly,
          which CATHY leaves out of ``ACT. ETRA``; ``et_demand`` is the potential ET.
        - ``drainage``: flow from the root zone to the soil below it (negative: upward).
        - ``lateral``: net outflow to the other columns, the sum of ``lateral_root`` and ``lateral_below``.
        - ``root_transfer``: water taken by the roots without ET demand (hydraulic lift; 0 in standard CATHY).
        - ``storage_root``, ``storage_below``: change of the water in and below the root zone.
        - ``closure``: what is missing in the balance of the column; ``closure_root``, in that of the root zone.

        ``attrs["runoff"]`` is the rain and irrigation that did not infiltrate, in mm over the whole surface.

    Notes
    -----
    Print the outputs often enough (``TIMPRTi``): ET and the flow between the nodes are interpolated between the
    output times. ``closure`` shows whether the outputs are frequent enough. A good choice is the start and the middle
    of every forcing step.
    """
    grid = simu.read_outputs("grid3d")
    n_surface = int(grid["nnod"])
    nodes = np.asarray(grid["mesh3d_nodes"], float)
    tetra = np.asarray(grid["mesh_tetra"])[:, :4].astype(int) - 1
    zone = np.asarray(grid["mesh_tetra"])[:, 4].astype(int)
    folder = os.path.join(simu.workdir, simu.project_name)

    psi, sw = simu.read_outputs("psi"), simu.read_outputs("sw")[0]
    printed = np.asarray(sw.index, float)
    sink = simu.read_outputs("ET")
    sink_times = sink["time_sec"].values.reshape(-1, n_surface)[:, 0].astype(float)
    sink = sink["ACT. ETRA"].values.reshape(-1, n_surface)
    sink = sink[np.searchsorted(sink_times, printed - 1e-6 * (1 + printed))]
    with open(os.path.join(folder, "output", "hgatmsf")) as f:
        steps = np.array([line.split()[2:0:-1] for line in f if line.strip() and not line.startswith("#")], float)

    soil = _soil_on_mesh(simu.read_inputs("soil")[0], tetra, zone, n_surface, _tetra_geometry(nodes, tetra)[0],
                         len(nodes))
    ds = balance_terms(printed, psi.loc[sw.index].values, sw.values, sink, steps, np.asarray(time, float), rain, etp,
                       root_depth, nodes, tetra, n_surface, soil, irrigation, transfer_below)
    infiltrated = float(simu.read_outputs("mbeconv")["VIN"].sum())
    ds.attrs["runoff"] = (ds.attrs["input_volume"] - infiltrated) / float(ds.area.sum()) * MM
    supply = float(((ds.rain + ds.irrigation).sum("time") * ds.area).sum() / ds.area.sum())
    if abs(ds.attrs["runoff"]) > max(0.01 * supply, 0.1):
        warnings.warn(f"{ds.attrs['runoff']:.1f} mm of the {supply:.1f} mm of rain and irrigation did not infiltrate. "
                      "CATHY does not give it per node: it is in `closure`.")
    return ds


# --- summaries --------------------------------------------------------------------------------------------------------
def sum_periods(balance, period="D"):
    """Sum a balance over periods counted from t = 0.

    Parameters
    ----------
    balance : xarray.Dataset
        From :func:`water_balance`.
    period : str or float
        ``"D"`` (day), ``"W"`` (7 days), ``"all"``, or a length in days. An interval belongs to the period of its middle.

    Returns
    -------
    xarray.Dataset
        With ``period`` (its start, in days) in place of ``time``.
    """
    days = {"D": 1.0, "W": 7.0, "all": np.inf}.get(period, period)
    if isinstance(days, str) or not days > 0:
        raise ValueError(f"period must be 'D', 'W', 'all' or a number of days, got {period!r}")
    middle = (balance.time.values + balance.time_start.values) / 2 / 86400
    start = np.zeros(len(middle)) if np.isinf(days) else np.floor(middle / days) * days
    out = balance.drop_vars("time_start").assign_coords(period=("time", start)).groupby("period").sum()
    out.attrs = balance.attrs
    return out


def mean_by_group(balance, groups):
    """Mean balance of groups of nodes, weighted by their area.

    Parameters
    ----------
    balance : xarray.Dataset
        From :func:`water_balance` or :func:`sum_periods`.
    groups : array (n_surface)
        Group of each surface node. ``None`` or an empty string leaves a node out.

    Returns
    -------
    pandas.DataFrame
        One row per group and period, one column per term (mm).
    """
    groups = np.asarray(groups, object)
    time = "period" if "period" in balance.dims else "time"
    rows = {}
    for name in dict.fromkeys(g for g in groups if g not in (None, "")):
        nodes = balance.isel(node=np.flatnonzero(groups == name))
        rows[name] = nodes.weighted(nodes.area).mean("node").to_dataframe()[list(balance.data_vars)]
    return pd.concat(rows, names=["group", time])
