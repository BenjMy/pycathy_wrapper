"""Soil models from geophysical and geological data."""
import numpy as np
import pandas as pd
import pytest
import pyvista as pv

from pyCATHY import soil_sources as src
from pyCATHY.soil3d import SoilModel
from pyCATHY.tests.test_soil3d import make_simu

# grid of make_simu: x 100-112 (2 m), y 50-54 (1 m), flat surface at 10 m, 5 layers of 0.5 m
CLASSES = {"clay": (0, 30), "sand": (30, np.inf)}


def test_section_follows_a_bent_line():
    p = src.section_to_points([-1, 1, 3, 9], [0, 0, 0, 0], [1, 2, 3, 4], [(0, 0), (2, 0), (2, 2)])
    assert p[["x", "y", "value"]].to_numpy().tolist() == [[1, 0, 2], [2, 1, 3]]


def test_profiles_take_the_value_of_the_layer():
    p = src.profiles_to_points([[0, 0], [5, 0]], [[1.0], [2.0]], [[10, 20], [30, 40]], [0.5, 1.5, 2.5])
    assert p.value.tolist() == [10, 20, 20, 30, 30, 40]
    with pytest.raises(ValueError, match="bottoms"):
        src.profiles_to_points([[0, 0]], [[1.0, 2.0]], [[10, 20]], [0.5])


def test_boreholes_name_the_units():
    logs = pd.DataFrame([[101, 52, 0, 1, "sand"], [101, 52, 1, 2.5, "clay"], [111, 52, 0, 2.5, "sand"]],
                        columns=["x", "y", "top", "bottom", "unit"])
    soil = SoilModel.from_points(make_simu(), src.boreholes_to_points(logs))
    assert soil.units == ["sand", "clay"]
    clay = soil.mask("clay")
    assert clay[2:, :, 0].all() and not clay[:2].any() and not clay[:, :, -1].any()
    limited = SoilModel.from_points(make_simu(), src.boreholes_to_points(logs), background="rock",
                                    max_distance=3)
    assert limited.mask("rock")[:, :, 3].all() and not limited.mask("rock")[:, 1, 0].any()
    with pytest.raises(ValueError, match="no column"):
        src.boreholes_to_points(logs.drop(columns="top"))


def grid_points(z=False, dem=lambda x: 10.0):
    """Clay (10 ohm.m) between 1 and 1.5 m, sand (100 ohm.m) elsewhere."""
    x, y, d = (a.ravel() for a in np.meshgrid(np.arange(100, 113.0), np.arange(50, 55.0),
                                              np.arange(0.05, 2.5, 0.1)))
    p = pd.DataFrame({"x": x, "y": y, "depth": d, "value": np.where((d > 1) & (d < 1.5), 10.0, 100.0)})
    if z:
        p["z"] = dem(x) - p.pop("depth")
    return p


@pytest.mark.parametrize("classes", [CLASSES, ["clay", "sand"]])
def test_values_become_units(classes):
    soil = SoilModel.from_points(make_simu(), grid_points(), classes)
    assert soil.mask("clay")[2].all() and soil.count_cells() == {"clay": 24, "sand": 96}
    assert np.nanmax(soil.data_distance) < 1


def test_elevations_follow_the_terrain():
    dem = np.tile(10 + 0.5 * (np.arange(6) * 2 + 1), (4, 1))  # rises by 0.5 m per m
    points = grid_points(z=True, dem=lambda x: 10 + 0.5 * np.clip(x - 100, 1, 11))
    soil = SoilModel.from_points(make_simu(dem=dem), points, CLASSES, anisotropy=1)
    assert soil.mask("clay")[2].all() and soil.mask("clay").sum() == 24


def test_no_data_cells_do_not_change_the_depths():
    dem = np.full((4, 6), 10.0)
    dem[0, 0] = -9999
    soil = SoilModel.from_points(make_simu(dem=dem), grid_points(z=True), CLASSES)
    assert soil.mask("clay").sum() == 23


def test_class_errors():
    simu, points = make_simu(), grid_points()
    with pytest.raises(ValueError, match="need classes"):
        SoilModel.from_points(simu, points)
    with pytest.raises(ValueError, match="do not cover"):
        SoilModel.from_points(simu, points, {"clay": (0, 30), "sand": (30, 90)})
    with pytest.raises(ValueError, match="overlap"):
        SoilModel.from_points(simu, points, {"clay": (0, 50), "sand": (30, 900)})
    points["value"] = -1.0
    with pytest.raises(ValueError, match="> 0"):
        SoilModel.from_points(simu, points, CLASSES)


def test_mesh_file(tmp_path):
    first = SoilModel(make_simu(), background="0").add_layer("clay", 1.0, 1.5)
    mesh = first.to_pyvista()
    mesh.save(tmp_path / "soil.vtk")
    soil = SoilModel.from_mesh(make_simu(), str(tmp_path / "soil.vtk"), "unit")
    assert np.array_equal(soil.mask("1"), first.mask("clay"))
    with pytest.raises(ValueError, match="no array 'rho'"):
        src.mesh_to_points(mesh, "rho")
    nodes = pv.ImageData(dimensions=(3, 3, 3))
    nodes.point_data["rho"] = np.arange(27.0)
    assert len(src.mesh_to_points(nodes, "rho")) == 27


def test_mesh_through_meshio(tmp_path):
    meshio = pytest.importorskip("meshio")
    first = SoilModel(make_simu(), background="0").add_layer("clay", 1.0, 1.5)
    mesh = first.to_pyvista()
    cells = mesh.cells_dict[pv.CellType.HEXAHEDRON]
    meshio.write(tmp_path / "mesh.vtk", meshio.Mesh(mesh.points, [("hexahedron", cells)],
                                                     cell_data={"unit": [mesh["unit"]]}))
    soil = SoilModel.from_mesh(make_simu(), pv.from_meshio(meshio.read(tmp_path / "mesh.vtk")), "unit")
    assert np.array_equal(soil.mask("1"), first.mask("clay"))


def test_pygimli_section():
    pg = pytest.importorskip("pygimli")
    mesh = pg.createGrid(x=np.arange(0, 12.1, 0.5), y=np.arange(7.5, 10.01, 0.1))
    z = np.array([c.center().y() for c in mesh.cells()])
    rho = np.where((z < 9) & (z > 8.5), 10.0, 100.0)
    soil = SoilModel.from_pygimli(make_simu(), [(mesh, rho, [(100, 52), (112, 52)])], CLASSES)
    assert soil.mask("clay")[2].all() and soil.mask("clay").sum() == 24
    coverage = np.where(z > 9, 0.0, -5.0)
    seen = src.pygimli_to_points(mesh, rho, [(100, 52), (112, 52)], min_coverage=-1, coverage=coverage)
    assert seen.z.min() > 9
    with pytest.raises(ValueError, match="needs line"):
        src.pygimli_to_points(mesh, rho)


def test_emagpy_profiles():
    import types
    xy = np.array([(x, y) for x in range(100, 113, 2) for y in range(50, 55, 2)], dtype=float)
    problem = types.SimpleNamespace(
        surveys=[types.SimpleNamespace(df=pd.DataFrame(xy, columns=["x", "y"]))],
        depths=[np.tile([1.0, 1.5], (len(xy), 1))], models=[np.tile([10.0, 100.0, 10.0], (len(xy), 1))])
    soil = SoilModel.from_emagpy(make_simu(), problem, CLASSES)
    assert soil.mask("clay")[2].all() and soil.mask("clay").sum() == 24


def test_gempy_units_at_the_cells():
    gp = pytest.importorskip("gempy")
    model = gp.create_geomodel(
        project_name="t", extent=[100, 112, 50, 54, 7, 10], resolution=[4, 4, 4],
        structural_frame=gp.data.StructuralFrame.initialize_default_structure())
    gp.add_surface_points(model, x=[101, 106, 111, 106], y=[51, 52, 53, 53], z=[9.0] * 4,
                          elements_names=["surface1"] * 4)
    gp.add_orientations(model, x=[106], y=[52], z=[9.0], elements_names=["surface1"], pole_vector=[[0, 0, 1]])
    soil = SoilModel.from_gempy(make_simu(), model)
    assert soil.units == ["surface1", "basement"]
    assert soil.mask("surface1")[:2].all() and soil.mask("basement")[2:].all()
