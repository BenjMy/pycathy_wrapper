"""Porosity given to the observation operators (soil moisture, ERT, EM) on layered and zoned soils."""
import numpy as np
import pandas as pd
import pytest
import pyvista as pv

from pyCATHY.DA import mapper
from pyCATHY.DA.cathy_DA import DA

SIZE, THICKNESS = 6, [0.2, 0.3, 0.5]  # cells along x and y, layers (m)
N_LAYERS = len(THICKNESS)


def project(n_zones):
    """DA object with a flat 6 m x 6 m mesh. Zone 1 is x < 3 m, zone 2 the rest."""
    da = DA.__new__(DA)
    edges = np.arange(SIZE + 1.0)
    mesh = pv.RectilinearGrid(edges, edges, -np.append(0, np.cumsum(THICKNESS))[::-1])
    da.mesh_pv_attributes = mesh.cast_to_unstructured_grid()
    da._mesh_is_stale = lambda: False
    da.DEM = np.zeros((SIZE, SIZE))
    da.hapin = {"N": SIZE, "M": SIZE, "delta_x": 1.0, "delta_y": 1.0, "xllcorner": 0.0, "yllcorner": 0.0}
    da.dem_parameters = {"nstr": N_LAYERS, "nzone": n_zones, "base": 1.0, "zratio(i),i=1,nstr": THICKNESS}
    da.zone = np.ones((SIZE, SIZE), dtype=int)
    if n_zones == 2:
        da.zone[:, SIZE // 2:] = 2
    da.grid3d = {}
    return da


def porosity_of(zone, layer):
    return 0.2 * zone + 0.05 * layer


def soil_table(n_zones):
    """Soil table as ``read_soil`` returns it: the zones vary first."""
    index = pd.MultiIndex.from_tuples(
        [(zone, layer) for layer in range(N_LAYERS) for zone in range(1, n_zones + 1)], names=["zone", "layer"]
    )
    return pd.DataFrame({"POROS": [porosity_of(*row) for row in index]}, index=index)


def node(mesh, x, depth):
    return mesh.find_closest_point((x, 1.0, -depth))


@pytest.mark.parametrize("n_zones", [1, 2])
def test_each_node_has_the_porosity_of_its_zone_and_layer(n_zones):
    da = project(n_zones)
    porosity = np.array(da._porosity_at_nodes(soil_table(n_zones)))
    for zone, x in [(1, 1.0), (n_zones, 5.0)]:
        surface, bottom = node(da.mesh_pv_attributes, x, 0.0), node(da.mesh_pv_attributes, x, 1.0)
        assert porosity[surface] == pytest.approx(porosity_of(zone, 0))
        assert porosity[bottom] == pytest.approx(porosity_of(zone, N_LAYERS - 1))
        # a node between two layers takes the mean
        between = node(da.mesh_pv_attributes, x, 0.2)
        assert porosity[between] == pytest.approx((porosity_of(zone, 0) + porosity_of(zone, 1)) / 2)


def test_soil_moisture_uses_the_porosity_of_each_sensor():
    da = project(2)
    mesh = da.mesh_pv_attributes
    porosity = da._porosity_at_nodes(soil_table(2))
    nodes = [node(mesh, 1.0, 0.0), node(mesh, 1.0, 1.0), node(mesh, 5.0, 1.0)]
    saturation = np.full(mesh.n_points, 0.5)
    np.testing.assert_allclose(
        mapper.swc_mapper([None, saturation], nodes, porosity),
        [0.5 * porosity_of(1, 0), 0.5 * porosity_of(1, 2), 0.5 * porosity_of(2, 2)],
    )
    assert np.ndim(mapper.swc_mapper([None, saturation], nodes[0], porosity)) == 0  # one sensor
