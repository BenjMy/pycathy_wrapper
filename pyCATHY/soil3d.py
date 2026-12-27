"""Build a layered or fully 3D soil and write it for CATHY.

A :class:`SoilModel` holds two things:

- **where each soil unit is**: one named unit per cell of the CATHY grid,
- **the properties of each unit**: a table matched by name.

Units are added as layers (``add_layer``) or as 3D bodies (``add_body``).
``CATHY.update_soil(soil=...)`` then writes the model.

CATHY itself does not read a 3D soil. It reads a 2D map of zones (the ``zone`` file) and one row of
properties per zone and layer (the ``soil`` file). ``SoilModel`` works these out: cells of the DEM
with the same soil from top to bottom share a zone, every other column gets its own.
"""
from __future__ import annotations

import os
from collections.abc import Mapping

import numpy as np
import pandas as pd

SOIL_PROPERTIES = (
    "PERMX", "PERMY", "PERMZ", "ELSTOR", "POROS", "VGNCELL", "VGRMCCELL", "VGPSATCELL",
)
_KS = ("PERMX", "PERMY", "PERMZ")
_NODATA = -9999


def _layer_ratios(dem_parameters) -> np.ndarray:
    ratios = dem_parameters["zratio(i),i=1,nstr"]
    if isinstance(ratios, str):
        ratios = ratios.split()
    ratios = np.asarray(ratios, dtype=float)
    nstr = int(dem_parameters["nstr"])
    if ratios.size != nstr:
        raise ValueError(f"zratio has {ratios.size} values for nstr = {nstr} layers")
    return ratios


def layer_thickness(surface, dem_parameters) -> np.ndarray:
    """
    Thickness of every cell of the CATHY grid.

    Parameters
    ----------
    surface : ndarray, shape (rows, cols)
        Elevation of the DEM cells (m), NaN where there is no data.
    dem_parameters : dict
        ``simu.dem_parameters`` (uses ``nstr``, ``zratio``, ``base`` and ``ivert``).

    Returns
    -------
    ndarray, shape (nstr, rows, cols)
        Thickness (m).
    """
    ratios = _layer_ratios(dem_parameters)[:, None, None]
    base = float(dem_parameters["base"])
    ivert = int(float(dem_parameters.get("ivert", 0)))
    above = surface - np.nanmin(surface)
    regular = np.broadcast_to(ratios * base, (len(ratios),) + surface.shape).copy()
    if ivert == 0:  # every layer parallel to the surface
        return regular + 0 * above
    if ivert == 1:  # flat base, ratios applied to each column
        return ratios * (base + above)
    if ivert == 2:  # flat layers: the first one takes the relief
        regular[0] += above
        return regular
    if ivert == 4:  # layers parallel to the surface: the last one takes the relief
        regular[-1] += above
        return regular
    raise NotImplementedError(f"SoilModel does not support ivert = {ivert}")


class SoilModel:
    """
    Soil units and their properties on the grid of a CATHY project.

    Set the DEM and the layers of the project (``update_prepo_inputs``) first: the soil model takes
    its grid from them. Arrays are ordered ``(layer, row, column)``, with the first layer at the
    surface and the first row in the north, as in the DEM.

    Parameters
    ----------
    simu : CATHY
        Project that gives the grid.
    background : str
        Unit of the cells that no layer or body covers.

    Examples
    --------
    >>> soil = SoilModel(simu, background="sand")
    >>> soil.add_layer("clay", top=0.8, bottom=1.6)
    >>> soil.set_properties({
    ...     "sand": dict(Ks=2e-5, ELSTOR=1e-5, POROS=0.41, VGNCELL=1.9,
    ...                  VGRMCCELL=0.065, VGPSATCELL=0.13),
    ...     "clay": dict(Ks=2e-9, ELSTOR=1e-5, POROS=0.41, VGNCELL=1.23,
    ...                  VGRMCCELL=0.1, VGPSATCELL=1.0),
    ... })
    >>> soil.plot()
    >>> simu.update_soil(soil=soil)
    """

    def __init__(self, simu, background="soil"):
        hapin = simu.hapin
        self.shape = (int(simu.dem_parameters["nstr"]), int(hapin["M"]), int(hapin["N"]))
        nstr, nrow, ncol = self.shape

        dem = simu.DEM if np.size(getattr(simu, "DEM", [])) else simu.read_inputs("dem")[0]
        surface = np.array(dem, dtype=float)
        if surface.shape != (nrow, ncol):
            raise ValueError(f"the DEM has shape {surface.shape}, hap.in describes {(nrow, ncol)}")
        surface[surface == _NODATA] = np.nan
        self.surface = surface  #: elevation of the DEM cells (m)
        self.valid = np.isfinite(surface)  #: False where the DEM has no data

        dx, dy = float(hapin["delta_x"]), float(hapin["delta_y"])
        x0, y0 = float(hapin["xllcorner"]), float(hapin["yllcorner"])
        self.x = x0 + (np.arange(ncol) + 0.5) * dx  #: x of the cell centres, west to east
        self.y = y0 + (nrow - np.arange(nrow) - 0.5) * dy  #: y of the cell centres, north to south
        self._spacing = (dx, dy)

        bottom = np.cumsum(layer_thickness(surface, simu.dem_parameters), axis=0)
        self.bottom = bottom  #: depth of the bottom of the cells (m)
        self.top = np.concatenate([np.zeros((1, nrow, ncol)) * bottom[:1], bottom[:-1]])
        self.depth = 0.5 * (self.top + self.bottom)  #: depth of the cell centres (m)
        self.z = surface - self.depth  #: elevation of the cell centres (m)

        self.units = [str(background)]  #: names of the units
        self.unit_index = np.zeros(self.shape, dtype=int)  #: position in ``units``, per cell
        self._table = {}
        self._fields = {}

    def __repr__(self):
        cells = self.count_cells()
        return f"SoilModel{self.shape}: " + ", ".join(f"{u} ({n} cells)" for u, n in cells.items())

    # ------------------------------------------------------------------
    # Where the units are
    # ------------------------------------------------------------------
    def count_cells(self) -> dict:
        """Number of cells of each unit."""
        inside = self.unit_index[:, self.valid]
        return {u: int((inside == i).sum()) for i, u in enumerate(self.units)}

    def _as_map(self, value, name):
        """Depth (number, array or DataArray) as an array (rows, cols)."""
        if hasattr(value, "dims"):  # xarray: use its coordinates
            value = value.squeeze(drop=True)
            if set(value.dims) != {"x", "y"}:
                raise ValueError(f"{name}: the DataArray needs the dimensions x and y, got {value.dims}")
            value = (value.sortby(["x", "y"]).transpose("y", "x")
                     .interp(x=self.x, y=self.y).to_numpy())
        value = np.asarray(value, dtype=float)
        if value.ndim == 0:
            return np.full(self.shape[1:], float(value))
        if value.shape != self.shape[1:]:
            raise ValueError(f"{name} has shape {value.shape}, the DEM has {self.shape[1:]}")
        return value

    def set_unit(self, name, mask):
        """
        Give the cells of ``mask`` to a unit. Later calls overwrite earlier ones.

        Parameters
        ----------
        name : str
            Name of the unit (created if new).
        mask : ndarray of bool, shape (layer, row, column) or (row, column)
            Cells of the unit. A 2D mask applies to the full depth.

        Returns
        -------
        SoilModel
            The model itself.
        """
        mask = np.asarray(mask)
        if mask.dtype != bool:
            raise TypeError("mask must be an array of booleans")
        if mask.shape == self.shape[1:]:
            mask = np.broadcast_to(mask, self.shape)
        if mask.shape != self.shape:
            raise ValueError(f"mask has shape {mask.shape}, the soil model has {self.shape}")
        mask = mask & self.valid
        if not mask.any():
            raise ValueError(
                f"unit '{name}' covers no cell centre: it is outside the grid, or thinner than the "
                "CATHY layers (use more layers)"
            )
        name = str(name)
        if name not in self.units:
            self.units.append(name)
        self.unit_index[mask] = self.units.index(name)
        return self

    def add_layer(self, name, top, bottom, where=None):
        """
        Add a layer between two depths below the surface.

        A cell belongs to the layer if its centre does.

        Parameters
        ----------
        name : str
            Name of the unit.
        top, bottom : float, ndarray (rows, cols) or xarray.DataArray
            Depths (m, positive downwards). A DataArray with coordinates ``x`` and ``y`` is
            interpolated to the grid. The layer is absent where a map is NaN, or where
            ``top >= bottom``.
        where : ndarray of bool, shape (rows, cols), optional
            Limits the layer to a part of the DEM.

        Returns
        -------
        SoilModel
            The model itself.
        """
        top, bottom = self._as_map(top, "top"), self._as_map(bottom, "bottom")
        with np.errstate(invalid="ignore"):
            mask = (self.depth >= top) & (self.depth < bottom)
        if where is not None:
            where = np.asarray(where, dtype=bool)
            if where.shape != self.shape[1:]:
                raise ValueError(f"where has shape {where.shape}, the DEM has {self.shape[1:]}")
            mask &= where
        return self.set_unit(name, mask)

    def add_body(self, name, mesh):
        """
        Add a 3D body, such as a lens.

        Parameters
        ----------
        name : str
            Name of the unit.
        mesh : pyvista.DataSet
            Closed surface, or volume mesh, in the coordinates of the DEM (z = elevation, m).

        Returns
        -------
        SoilModel
            The model itself.
        """
        from vtkmodules.vtkCommonCore import vtkPoints
        from vtkmodules.vtkCommonDataModel import vtkPolyData
        from vtkmodules.vtkFiltersModeling import vtkSelectEnclosedPoints
        from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy

        surface = mesh if isinstance(mesh, vtkPolyData) else mesh.extract_surface()
        surface = surface.triangulate().clean()
        if surface.n_open_edges:
            raise ValueError(f"the mesh of '{name}' is not a closed surface")
        ok = np.broadcast_to(self.valid, self.shape)
        points, cloud = vtkPoints(), vtkPolyData()
        centres = np.ascontiguousarray(self.cell_centers()[ok.ravel()])
        points.SetData(numpy_to_vtk(centres, deep=True))
        cloud.SetPoints(points)
        select = vtkSelectEnclosedPoints()
        select.SetInputData(cloud)
        select.SetSurfaceData(surface)
        select.Update()
        inside = vtk_to_numpy(select.GetOutput().GetPointData().GetArray("SelectedPoints"))
        mask = np.zeros(self.shape, dtype=bool)
        mask[ok] = inside.astype(bool)
        return self.set_unit(name, mask)

    def cell_centers(self) -> np.ndarray:
        """Coordinates (x, y, elevation) of the cell centres, in the order (layer, row, column)."""
        _, y, x = np.meshgrid(np.arange(self.shape[0]), self.y, self.x, indexing="ij")
        return np.column_stack([x.ravel(), y.ravel(), self.z.ravel()])

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------
    def set_properties(self, properties):
        """
        Set the properties of the units, by name.

        Can be called again to change some values.

        Parameters
        ----------
        properties : dict of dict, or DataFrame
            ``{unit: {property: value}}``, or a table with one row per unit. The properties are
            ``PERMX``, ``PERMY``, ``PERMZ`` (saturated conductivity, m/s), ``ELSTOR`` (specific
            storage, 1/m), ``POROS`` (porosity), ``VGNCELL`` (van Genuchten n), ``VGRMCCELL``
            (residual water content) and ``VGPSATCELL`` (see ``CATHY.update_soil``). ``Ks`` sets
            the three conductivities at once.

        Returns
        -------
        SoilModel
            The model itself.
        """
        if isinstance(properties, pd.DataFrame):
            properties = properties.to_dict(orient="index")
        new = {}
        for unit, values in properties.items():
            unit = str(unit)
            if unit not in self.units:
                raise ValueError(f"unknown soil unit '{unit}', the units are {self.units}")
            if not isinstance(values, Mapping):
                raise TypeError(f"the properties of '{unit}' must be a dict {{property: value}}")
            values = dict(values)
            row = dict.fromkeys(_KS, float(values.pop("Ks"))) if "Ks" in values else {}
            unknown = set(values) - set(SOIL_PROPERTIES)
            if unknown:
                raise ValueError(f"unknown properties {sorted(unknown)} for '{unit}', "
                                 f"use Ks or {list(SOIL_PROPERTIES)}")
            row.update({k: float(v) for k, v in values.items()})
            new[unit] = row
        for unit, row in new.items():
            self._table.setdefault(unit, {}).update(row)
        return self

    @property
    def properties(self) -> pd.DataFrame:
        """Table of the properties, one row per unit (NaN where not set)."""
        table = pd.DataFrame.from_dict(self._table, orient="index", columns=None, dtype=float)
        return table.reindex(index=self.units, columns=list(SOIL_PROPERTIES)).rename_axis("unit")

    def set_field(self, name, values, where=None):
        """
        Give a property its own value in every cell, instead of one value per unit.

        Parameters
        ----------
        name : str
            Property name, or ``Ks`` for the three conductivities.
        values : ndarray, shape (layer, row, column)
            Values. Cells with NaN keep the value of their unit.
        where : ndarray of bool, optional
            Limits the change to some cells, for example ``soil.mask("sand")``.

        Returns
        -------
        SoilModel
            The model itself.
        """
        names = _KS if name == "Ks" else (name,)
        if names[0] not in SOIL_PROPERTIES:
            raise ValueError(f"unknown property '{name}', use Ks or {list(SOIL_PROPERTIES)}")
        values = np.array(values, dtype=float)
        if values.shape != self.shape:
            raise ValueError(f"values has shape {values.shape}, the soil model has {self.shape}")
        if where is not None:
            values[~np.broadcast_to(np.asarray(where, dtype=bool), self.shape)] = np.nan
        for n in names:
            old = self._fields.get(n, np.full(self.shape, np.nan))
            self._fields[n] = np.where(np.isfinite(values), values, old)
        return self

    def mask(self, name) -> np.ndarray:
        """Cells of a unit, as an array of booleans (layer, row, column)."""
        return (self.unit_index == self.units.index(name)) & self.valid

    def get_field(self, name) -> np.ndarray:
        """Value of a property in every cell, NaN outside the DEM."""
        values = self.properties[name].to_numpy()[self.unit_index]
        if name in self._fields:
            values = np.where(np.isfinite(self._fields[name]), self._fields[name], values)
        return np.where(self.valid, values, np.nan)

    def _checked_fields(self) -> np.ndarray:
        """All properties, shape (property, layer, row, column), after checking them."""
        fields = np.array([self.get_field(p) for p in SOIL_PROPERTIES])
        inside = np.broadcast_to(self.valid, self.shape)
        missing = {}
        for p, values in zip(SOIL_PROPERTIES, fields, strict=True):
            for i in np.unique(self.unit_index[inside & ~np.isfinite(values)]):
                missing.setdefault(self.units[i], []).append(p)
        if missing:
            raise ValueError("soil properties without a value: "
                             + "; ".join(f"{u}: {', '.join(p)}" for u, p in missing.items()))
        f = {p: v[inside] for p, v in zip(SOIL_PROPERTIES, fields, strict=True)}
        for wrong, text in (
            (min(f[k].min() for k in _KS) <= 0, "the conductivity must be > 0"),
            ((f["POROS"] <= 0).any() or (f["POROS"] > 1).any(), "POROS must be between 0 and 1"),
            ((f["VGRMCCELL"] >= f["POROS"]).any(), "VGRMCCELL must be smaller than POROS"),
        ):
            if wrong:
                raise ValueError(text)
        return fields

    # ------------------------------------------------------------------
    # CATHY
    # ------------------------------------------------------------------
    def to_cathy(self):
        """
        Zone map and soil table, as CATHY reads them.

        Returns
        -------
        zone : ndarray of int, shape (rows, cols)
            Zone numbers, from 1. Cells with the same soil at every depth share a zone.
        table : DataFrame
            The 8 soil properties, indexed by ``(zone, layer)``, both from 1.
        """
        fields = self._checked_fields()
        # one row per valid DEM cell: its unit and its properties at every depth
        columns = np.concatenate([self.unit_index[None].astype(float), fields])[..., self.valid]
        columns = columns.reshape(-1, columns.shape[-1]).T
        _, first, number = np.unique(columns, axis=0, return_index=True, return_inverse=True)
        # number the zones in the order of the DEM, to keep the file readable
        rank = np.empty(len(first), dtype=int)
        rank[np.argsort(first)] = np.arange(len(first))
        zone = np.ones(self.shape[1:], dtype=int)
        zone[self.valid] = rank[np.ravel(number)] + 1

        cells = np.sort(first)
        values = fields[..., self.valid][..., cells]  # (property, layer, zone)
        index = pd.MultiIndex.from_product(
            [np.arange(1, len(cells) + 1), np.arange(1, self.shape[0] + 1)], names=["zone", "layer"])
        table = pd.DataFrame(np.moveaxis(values, 0, -1).swapaxes(0, 1).reshape(-1, len(SOIL_PROPERTIES)),
                             index=index, columns=list(SOIL_PROPERTIES))
        return zone, table

    def check_files(self, simu):
        """
        Read the files of the project and compare them with the soil model.

        Raises
        ------
        RuntimeError
            If CATHY would not read this soil.
        """
        folder = os.path.join(simu.workdir, simu.project_name)
        nstr, nrow, ncol = self.shape
        zone = np.loadtxt(os.path.join(folder, "prepro", "zone"), skiprows=6, ndmin=2).astype(int)
        nzone = int(simu.dem_parameters["nzone"])
        with open(os.path.join(folder, simu.input_dirname, "soil")) as f:
            lines = f.read().splitlines()
        # CATHY reads nstr x nzone rows, and the file ends with one line of names
        rows = [line.split() for line in lines[:-1]]
        rows = [r for r in rows[-nstr * nzone:]]
        if zone.shape != (nrow, ncol) or zone[self.valid].max() > nzone or len(rows) < nstr * nzone:
            raise RuntimeError("the zone and soil files do not match the soil model")
        table = np.array(rows, dtype=float).reshape(nstr, nzone, len(SOIL_PROPERTIES))
        read = np.moveaxis(table[:, zone[self.valid] - 1], -1, 0)
        if not np.allclose(read, self._checked_fields()[..., self.valid], rtol=1e-3, atol=0):
            raise RuntimeError("the soil read back from the project differs from the soil model")

    @classmethod
    def from_zone3d(cls, simu, zone3d, SPP_map):
        """
        Convert the older ``zone3d`` array and its lists of properties.

        Parameters
        ----------
        simu : CATHY
            Project that gives the grid.
        zone3d : array, shape (layer, row, column)
            Unit numbers, from 1.
        SPP_map : dict of list
            Properties. The first value of each list belongs to unit 1. A single value applies to
            all units.

        Returns
        -------
        SoilModel
            Units are named after their numbers.
        """
        numbers = np.asarray(zone3d, dtype=float)
        soil = cls(simu, background="1")
        if numbers.shape != soil.shape:
            raise ValueError(f"zone3d has shape {numbers.shape}, the grid is {soil.shape} "
                             "(layer, row, column)")
        inside = np.broadcast_to(soil.valid, soil.shape)
        if not np.isfinite(numbers[inside]).all():
            raise ValueError("zone3d has cells without a unit (NaN): the layers must cover the full depth")
        present = np.unique(numbers[inside]).astype(int)
        lists = {k: np.atleast_1d(v) for k, v in SPP_map.items()}
        count = max(present.max(), max(len(v) for v in lists.values()))
        for k, v in lists.items():
            if len(v) == 1:
                lists[k] = np.repeat(v, count)
            elif len(v) < present.max():
                raise ValueError(f"{k} has {len(v)} values, zone3d has units up to {present.max()}")
        for n in present:
            soil.set_unit(str(n), np.where(inside, numbers, 0) == n)
        return soil.set_properties({
            str(n): {k: v[n - 1] for k, v in lists.items()} for n in present
        })

    # ------------------------------------------------------------------
    # Export and plots
    # ------------------------------------------------------------------
    def to_xarray(self):
        """
        Soil model as an ``xarray.Dataset`` with the dimensions ``layer``, ``y`` and ``x``.

        ``unit`` holds the position in the attribute ``units`` (-1 outside the DEM). Properties
        that are set are included.
        """
        import xarray as xr

        dims = ("layer", "y", "x")
        data = {"unit": (dims, np.where(self.valid, self.unit_index, -1), {"units": list(self.units)})}
        for p in SOIL_PROPERTIES:
            field = self.get_field(p)
            if np.isfinite(field).any():
                data[p] = (dims, field)
        return xr.Dataset(data, coords={
            "layer": np.arange(1, self.shape[0] + 1), "y": self.y, "x": self.x,
            "depth": (dims, self.depth), "z": (dims, self.z),
        })

    def to_pyvista(self):
        """
        Soil model as a PyVista mesh with one hexahedron per cell.

        The cell data are ``unit`` (position in ``units``) and the properties that are set. Save it
        with ``.save("soil.vtk")``, or with ``pyvista.save_meshio`` for other formats.
        """
        import pyvista as pv

        def to_corners(a):
            """Mean of the valid cells around every corner."""
            pad = np.pad(a, 1, constant_values=np.nan)
            around = np.array([pad[:-1, :-1], pad[:-1, 1:], pad[1:, :-1], pad[1:, 1:]])
            n = np.isfinite(around).sum(0)
            return np.where(n > 0, np.nansum(around, 0) / np.maximum(n, 1), 0.0)

        nstr, nrow, ncol = self.shape
        dx, dy = self._spacing
        x = np.append(self.x - dx / 2, self.x[-1] + dx / 2)
        y = np.append(self.y + dy / 2, self.y[-1] - dy / 2)
        depths = np.concatenate([self.top[:1], self.bottom])
        z = np.array([to_corners(self.surface - d) for d in depths])
        _, yy, xx = np.meshgrid(np.arange(nstr + 1), y, x, indexing="ij")
        points = np.column_stack([xx.ravel(), yy.ravel(), z.ravel()])
        ids = np.arange(len(points)).reshape(nstr + 1, nrow + 1, ncol + 1)
        # bottom face then top face, counter-clockwise seen from above (rows go south)
        low, up = ids[1:], ids[:-1]
        cells = np.stack([low[:, 1:, :-1], low[:, 1:, 1:], low[:, :-1, 1:], low[:, :-1, :-1],
                          up[:, 1:, :-1], up[:, 1:, 1:], up[:, :-1, 1:], up[:, :-1, :-1]], axis=-1)
        inside = np.broadcast_to(self.valid, self.shape)
        mesh = pv.UnstructuredGrid({pv.CellType.HEXAHEDRON: cells[inside]}, points)
        mesh = mesh.clean() if not self.valid.all() else mesh
        mesh.cell_data["unit"] = self.unit_index[inside]
        for p in SOIL_PROPERTIES:
            field = self.get_field(p)[inside]
            if np.isfinite(field).all():
                mesh.cell_data[p] = field
        return mesh

    def plot(self, prop=None, row=None, col=None, ax=None, exaggeration=None):
        """
        Vertical section of the soil.

        Parameters
        ----------
        prop : str, optional
            Property to show. The default shows the units.
        row, col : int, optional
            DEM row (west-east section) or column (north-south section). The default is the
            middle row.
        ax : matplotlib.axes.Axes, optional
            Axes to draw on.
        exaggeration : float, optional
            Vertical exaggeration. The default fills the axes.

        Returns
        -------
        matplotlib.axes.Axes
            The axes.
        """
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap, LogNorm
        from matplotlib.patches import Patch

        if row is not None and col is not None:
            raise ValueError("give either row or col")
        if col is None:
            row = self.shape[1] // 2 if row is None else row
            cut, along, step = (slice(None), row), self.x, self._spacing[0]
            label, title = "x (m)", f"y = {self.y[row]:g} m"
        else:
            cut, along, step = (slice(None), slice(None), col), self.y, self._spacing[1]
            label, title = "y (m)", f"x = {self.x[col]:g} m"
        if ax is None:
            _, ax = plt.subplots(figsize=(8, 3), layout="constrained")

        surface = self.surface[cut[1:]]
        depths = np.concatenate([self.top[:1], self.bottom])[(slice(None),) + cut[1:]]
        z = surface - depths
        values = self.unit_index if prop is None else self.get_field(prop)
        values = np.where(self.valid, values, np.nan)[cut]
        if prop is None:
            palette = plt.get_cmap("Set2" if len(self.units) <= 8 else "tab20")
            colors = [palette(i % palette.N) for i in range(len(self.units))]
            style = dict(cmap=ListedColormap(colors), vmin=-0.5, vmax=len(colors) - 0.5)
        else:
            style = dict(cmap="viridis", vmin=np.nanmin(values), vmax=np.nanmax(values))
            if prop in _KS:
                style = dict(cmap="viridis", norm=LogNorm(style["vmin"], style["vmax"]))
        for i in np.flatnonzero(np.isfinite(surface)):
            edges = [along[i] - step / 2, along[i] + step / 2]
            image = ax.pcolormesh(edges, z[:, i], values[:, i:i + 1], shading="flat", **style)
        if prop is None:
            shown = np.unique(values[np.isfinite(values)]).astype(int)
            ax.legend(handles=[Patch(color=colors[i], label=self.units[i]) for i in shown],
                      loc="center left", bbox_to_anchor=(1, 0.5), frameon=False)
        else:
            ax.figure.colorbar(image, ax=ax, label=prop)
        if exaggeration:
            ax.set_aspect(exaggeration)
        ax.set(xlabel=label, ylabel="elevation (m)", title=title)
        return ax
