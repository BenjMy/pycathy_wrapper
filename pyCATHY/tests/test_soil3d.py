"""SoilModel: units, properties, and the zone map and soil table written for CATHY."""
import types

import numpy as np
import pandas as pd
import pytest
import pyvista as pv
import xarray as xr

from pyCATHY.soil3d import SOIL_PROPERTIES, SoilModel, layer_thickness

SAND = dict(Ks=2e-5, ELSTOR=1e-5, POROS=0.41, VGNCELL=1.9, VGRMCCELL=0.065, VGPSATCELL=0.13)
CLAY = dict(Ks=2e-9, ELSTOR=1e-5, POROS=0.38, VGNCELL=1.23, VGRMCCELL=0.1, VGPSATCELL=1.0)


def make_simu(nrow=4, ncol=6, nstr=5, base=2.5, ivert=0, dem=None):
    if dem is None:
        dem = np.full((nrow, ncol), 10.0)
    return types.SimpleNamespace(
        DEM=dem,
        hapin=dict(M=nrow, N=ncol, delta_x=2.0, delta_y=1.0, xllcorner=100.0, yllcorner=50.0),
        dem_parameters={"nstr": nstr, "base": base, "ivert": ivert,
                        "zratio(i),i=1,nstr": [1 / nstr] * nstr},
    )


def with_clay(simu=None):
    soil = SoilModel(simu or make_simu(), background="sand")
    return soil.add_layer("clay", 1.0, 1.5).set_properties({"sand": SAND, "clay": CLAY})


def rebuilt(zone, table, prop):
    """Property of every cell, from the zone map and the table: what CATHY sees."""
    nstr = table.index.get_level_values("layer").max()
    return np.array([table.xs(k, level="layer")[prop].to_numpy()[zone - 1] for k in range(1, nstr + 1)])


def test_grid_starts_in_the_north_west():
    soil = SoilModel(make_simu())
    assert soil.x[0] == 101 and soil.x[-1] == 111
    assert soil.y[0] == 53.5 and soil.y[-1] == 50.5
    assert np.allclose(soil.depth[:, 0, 0], [0.25, 0.75, 1.25, 1.75, 2.25])
    assert np.allclose(soil.z[0], 9.75)


def test_flat_layer_needs_one_zone():
    zone, table = with_clay().to_cathy()
    assert (zone == 1).all() and table.shape == (5, 8)
    assert list(table["PERMX"]) == [2e-5, 2e-5, 2e-9, 2e-5, 2e-5]
    assert list(table["POROS"]) == [0.41, 0.41, 0.38, 0.41, 0.41]


def test_zone_map_and_table_give_back_every_cell():
    rng = np.random.default_rng(0)
    soil = SoilModel(make_simu(), background="a").set_unit("b", rng.random((5, 4, 6)) > 0.5)
    soil.set_properties({"a": SAND, "b": CLAY})
    zone, table = soil.to_cathy()
    assert len(table) == zone.max() * 5
    for p in SOIL_PROPERTIES:
        assert np.array_equal(rebuilt(zone, table, p), soil.get_field(p))


def test_columns_with_the_same_soil_share_a_zone():
    soil = SoilModel(make_simu(), background="sand")
    soil.add_layer("clay", 1.0, 1.5, where=np.tile(np.arange(6) >= 3, (4, 1)))
    zone, _ = soil.set_properties({"sand": SAND, "clay": CLAY}).to_cathy()
    assert np.array_equal(zone, np.tile([1, 1, 1, 2, 2, 2], (4, 1)))


def test_layer_between_two_maps():
    top = np.tile(np.linspace(0, 2, 6), (4, 1))
    top[0, 0] = np.nan  # no layer here
    soil = SoilModel(make_simu()).add_layer("clay", top, top + 0.5)
    inside = soil.mask("clay")
    assert not inside[:, 0, 0].any()
    assert np.allclose(soil.depth[inside[:, 1, 0], 1, 0], 0.25)
    assert np.allclose(soil.depth[inside[:, 1, 5], 1, 5], 2.25)


def test_layer_from_dataarray_uses_its_coordinates():
    y, x = np.linspace(49, 55, 13), np.linspace(99, 113, 15)
    depth = xr.DataArray(np.where(y[:, None] > 52, 0.0, 1.0) * np.ones(15), dims=("y", "x"),
                         coords={"y": y, "x": x})
    soil = SoilModel(make_simu()).add_layer("clay", depth.T, depth.T + 0.5)
    inside = soil.mask("clay")
    assert inside[0, 0].all() and inside[2, -1].all()  # shallow in the north, first row


def test_body_uses_coordinates_and_elevation():
    box = pv.Box((100, 104, 52, 54, 8, 9))  # north-west corner, 1 to 2 m deep
    expected = np.zeros((5, 4, 6), dtype=bool)
    expected[2:4, :2, :2] = True
    assert np.array_equal(SoilModel(make_simu()).add_body("lens", box).mask("lens"), expected)
    volume = box.triangulate().delaunay_3d()
    assert np.array_equal(SoilModel(make_simu()).add_body("lens", volume).mask("lens"), expected)
    with pytest.raises(ValueError, match="not a closed surface"):
        SoilModel(make_simu()).add_body("lens", pv.Plane(center=(103, 52, 9)))


def test_too_thin_or_outside_is_an_error():
    with pytest.raises(ValueError, match="covers no cell centre"):
        SoilModel(make_simu()).add_layer("thin", 1.0, 1.1)
    with pytest.raises(ValueError, match="covers no cell centre"):
        SoilModel(make_simu()).add_body("far", pv.Sphere(center=(0, 0, 0)))


def test_property_errors():
    soil = SoilModel(make_simu(), background="sand").add_layer("clay", 1.0, 1.5)
    with pytest.raises(ValueError, match="unknown soil unit 'cley'"):
        soil.set_properties({"cley": CLAY})
    with pytest.raises(ValueError, match="unknown properties"):
        soil.set_properties({"clay": {"porosity": 0.4}})
    soil.set_properties({"sand": SAND})
    with pytest.raises(ValueError, match="clay: PERMX"):
        soil.to_cathy()
    soil.set_properties({"clay": CLAY}).to_cathy()
    with pytest.raises(ValueError, match="VGRMCCELL must be smaller"):
        soil.set_properties({"clay": {"POROS": 0.05}}).to_cathy()


def test_properties_table_round_trip():
    soil = with_clay()
    other = SoilModel(make_simu(), background="sand").add_layer("clay", 1.0, 1.5)
    other.set_properties(soil.properties)
    pd.testing.assert_frame_equal(other.properties, soil.properties)


def test_field_overrides_the_unit():
    soil = with_clay()
    ks = np.full(soil.shape, 1e-6) * (1 + np.arange(6))
    soil.set_field("Ks", ks, where=soil.mask("sand"))
    zone, table = soil.to_cathy()
    assert zone.max() == 6  # one zone per column of the DEM, all rows alike
    got = rebuilt(zone, table, "PERMZ")
    assert np.allclose(got[0], ks[0]) and np.allclose(got[2], 2e-9)


def test_no_data_cells_are_left_out():
    dem = np.full((4, 6), 10.0)
    dem[0, 0] = -9999
    simu = make_simu(dem=dem)
    zone, table = with_clay(simu).to_cathy()
    assert (zone == 1).all() and np.isfinite(table.to_numpy()).all()
    mesh = with_clay(simu).to_pyvista()
    assert mesh.n_cells == 5 * 23 and mesh.bounds[4] > 7
    assert dem[0, 0] == -9999  # the DEM of the project is not modified


@pytest.mark.parametrize("ivert", [0, 1, 2, 4])
def test_thickness_adds_up(ivert):
    dem = np.array([[10.0, 11.0], [12.0, 10.0]])
    simu = make_simu(2, 2, ivert=ivert, dem=dem)
    total = layer_thickness(dem, simu.dem_parameters).sum(axis=0)
    assert np.allclose(total, 2.5 if ivert == 0 else dem - 10 + 2.5)


def test_zone3d_conversion():
    zone3d = np.ones((5, 4, 6))
    zone3d[2] = 2
    lists = {("PERMX" if k == "Ks" else k): [v, CLAY[k]] for k, v in SAND.items()}
    lists |= {"PERMY": lists["PERMX"], "PERMZ": lists["PERMX"], "ELSTOR": [1e-5]}
    _, table = SoilModel.from_zone3d(make_simu(), zone3d, lists).to_cathy()
    _, expected = with_clay().to_cathy()
    pd.testing.assert_frame_equal(table, expected)
    zone3d[0, 0, 0] = np.nan
    with pytest.raises(ValueError, match="without a unit"):
        SoilModel.from_zone3d(make_simu(), zone3d, lists)
    zone3d[0, 0, 0] = 3
    with pytest.raises(ValueError, match="up to 3"):
        SoilModel.from_zone3d(make_simu(), zone3d, lists)


def test_exports():
    soil = with_clay()
    mesh = soil.to_pyvista()
    assert mesh.n_cells == 120 and np.isclose(mesh.volume, 12 * 4 * 2.5)
    assert np.allclose(mesh.cell_centers().points, soil.cell_centers())
    assert np.array_equal(mesh["unit"], soil.unit_index.ravel())
    ds = soil.to_xarray()
    assert ds.unit.attrs["units"] == ["sand", "clay"]
    assert float(ds.PERMX.sel(x=101, y=53.5, layer=3)) == 2e-9


def test_check_files(tmp_path):
    soil = with_clay(make_simu())
    simu = make_simu()
    zone, table = soil.to_cathy()
    simu.dem_parameters["nzone"] = zone.max()
    simu.workdir, simu.project_name, simu.input_dirname = str(tmp_path), "p", "input"
    (tmp_path / "p/prepro").mkdir(parents=True)
    (tmp_path / "p/input").mkdir()
    np.savetxt(tmp_path / "p/prepro/zone", zone, fmt="%i", header="\n".join("abcdef"), comments="")
    rows = table.sort_index(level=["layer", "zone"]).to_numpy()
    path = tmp_path / "p/input/soil"
    np.savetxt(path, rows, fmt="%1.3e", header="0 IVGHU", footer="PERMX ...", comments="")
    soil.check_files(simu)
    np.savetxt(path, rows[::-1] * 1.1, fmt="%1.3e", header="0 IVGHU", footer="PERMX", comments="")
    with pytest.raises(RuntimeError, match="differs"):
        soil.check_files(simu)


def test_plot():
    import matplotlib
    matplotlib.use("agg")
    soil = with_clay()
    assert soil.plot().get_xlabel() == "x (m)"
    assert soil.plot("PERMX", col=1).get_xlabel() == "y (m)"


def test_update_soil_refuses_path():
    """``path`` used to be ignored: the soil of the project was overwritten instead."""
    from pyCATHY.cathy_tools import CATHY

    simu = CATHY.__new__(CATHY)
    with pytest.raises(TypeError, match="filename"):
        simu.update_soil(path="somewhere/input/")
