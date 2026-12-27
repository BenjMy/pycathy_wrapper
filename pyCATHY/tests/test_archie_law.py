"""Archie's law: the formula, the parameters of each ensemble member, and the noise."""
import multiprocessing
import re
from functools import partial
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import pyvista as pv
from scipy.sparse import csr_matrix

from pyCATHY import petro
from pyCATHY.DA import mapper
from pyCATHY.DA.cathy_DA import DA
from pyCATHY.DA.param_tables import _ARCHIE_PARM_NAMES
from pyCATHY.DA.perturbate import perturbate
from pyCATHY.ERT import archie, simulate_ERT
from pyCATHY.soil3d import SoilModel

SW = np.linspace(0.2, 1.0, 12)
POROSITY = np.repeat([0.45, 0.4, 0.3], 4)  # three soils along the nodes


def parms(rFluid=(10.0,), a=(1.0,), m=(2.0,), n=(2.0,), noise=(0.0,)):
    return {
        "porosity": [0.4],
        "rFluid_Archie": list(rFluid),
        "a_Archie": list(a),
        "m_Archie": list(m),
        "n_Archie": list(n),
        "pert_sigma_Archie": list(noise),
    }


def convert(archie_parms, member=0, porosity=POROSITY, **kwargs):
    return archie.SW_2_ER0_DA(
        "prj", archie_parms, porosity, {}, f"x/cathy_{member + 1}",
        df_sw=pd.Series(SW), Ens_nbi=member, **{"DA_cnb": 1, **kwargs},
    )[0]


# ---- formula
def test_value_by_hand():
    # 0.8 * 10 / 0.4**2 / 0.5**2 = 200
    assert petro.Archie_resistivity(0.5, 10, 0.4, a=0.8) == pytest.approx(200)
    assert petro.Archie_rho2sat(200, 10, 0.4, a=0.8) == pytest.approx(0.5)


@pytest.mark.parametrize("a", [0.6, 1.0, 2.0])
@pytest.mark.parametrize("m, n", [(1.3, 1.5), (2.0, 2.0), (2.5, 3.0)])
def test_resistivity_and_back(a, m, n):
    rho = petro.Archie_resistivity(SW, 17.0, POROSITY, a, m, n)
    np.testing.assert_allclose(petro.Archie_rho2sat(rho, 17.0, POROSITY, a, m, n), SW)


def test_resipy_formula_is_the_inverse():
    seen = {}
    project = SimpleNamespace(computeAttribute=lambda formula, name: seen.update({name: formula}))
    simulate_ERT.Archie_ERT(project, rFluid=17.0, porosity=0.4, m=1.7, n=1.9, a=0.8)
    x = {"Resistivity": petro.Archie_resistivity(SW, 17.0, 0.4, 0.8, 1.7, 1.9)}
    np.testing.assert_allclose(eval(seen["saturation"], {"x": x}), SW)


# ---- several soils in Archie_rho_DA
def test_every_soil_is_returned():
    sat = [SW, SW[:5]]
    rho = archie.Archie_rho_DA([10.0, 20.0], sat, [0.4, 0.3], m_Archie=[1.5, 2.5])
    assert len(rho) == 2
    np.testing.assert_allclose(rho[0], 10 * 0.4**-1.5 * SW**-2.0)
    np.testing.assert_allclose(rho[1], 20 * 0.3**-2.5 * SW[:5] ** -2.0)


def test_soil_without_porosity_is_skipped():
    rho = archie.Archie_rho_DA([10.0, 20.0], [SW, SW], [None, 0.4])
    assert rho[0] is None and rho[1].shape == SW.shape
    with pytest.raises(ValueError, match="m_Archie has 3 values for 2 soils"):
        archie.Archie_rho_DA([10.0, 20.0], [SW, SW], [0.4, 0.4], m_Archie=[1, 2, 3])


# ---- one member
def test_one_value_is_shared_by_the_members():
    expected = petro.Archie_resistivity(SW, 10.0, POROSITY, 0.8, 1.7, 1.9)
    for member in (0, 5):
        rho = convert(parms(a=[0.8], m=[1.7], n=[1.9]), member)
        np.testing.assert_allclose(rho, expected)


def test_each_member_gets_its_own_values():
    m = [1.5, 2.0, 2.5]
    for member in range(3):
        expected = petro.Archie_resistivity(SW, 10.0, POROSITY, m=m[member])
        rho = convert(parms(m=np.reshape(m, (3, 1))), member)
        np.testing.assert_allclose(rho, expected)
    with pytest.raises(ValueError, match="member 4 requested"):
        convert(parms(m=np.reshape(m, (3, 1))), member=3)


def test_works_outside_data_assimilation():
    assert convert(parms(), DA_cnb=None).shape == SW.shape


# ---- values that change with the soil
ROW_OF_NODE = np.repeat([0, 1, 2], 4)  # soil row of each node, no node between two soils
WEIGHTS = csr_matrix((np.ones(12), (np.arange(12), ROW_OF_NODE)), shape=(12, 3))


def test_each_node_gets_the_values_of_its_soil():
    """As many soils as members: the case where the two are easiest to confuse."""
    m = np.array([1.5, 2.0, 2.5])
    archie_parms = {**parms(m=m, a=[0.8]), "node_weights": WEIGHTS}
    for member in range(3):
        expected = petro.Archie_resistivity(SW, 10.0, POROSITY, 0.8, m[ROW_OF_NODE])
        np.testing.assert_allclose(convert(archie_parms, member), expected)


def test_values_by_member_and_soil():
    m = np.array([[1.5, 2.0, 2.5], [1.6, 2.1, 2.6]])
    rFluid = np.array([[10.0], [20.0]])
    n = [1.8, 1.9, 2.0]
    archie_parms = {**parms(m=m, rFluid=rFluid, n=n), "node_weights": WEIGHTS}
    for member in range(2):
        expected = petro.Archie_resistivity(
            SW, rFluid[member, 0], POROSITY, m=m[member][ROW_OF_NODE], n=np.array(n)[ROW_OF_NODE]
        )
        np.testing.assert_allclose(convert(archie_parms, member), expected)


def test_noise_can_differ_between_soils():
    archie_parms = {**parms(noise=[0.0, 0.0, 0.1]), "node_weights": WEIGHTS}
    ratio = convert(archie_parms) / convert(parms())
    np.testing.assert_allclose(ratio[ROW_OF_NODE < 2], 1)
    assert not np.isclose(ratio[ROW_OF_NODE == 2], 1).any()


def test_soil_values_need_the_soil_of_the_nodes():
    with pytest.raises(ValueError, match="soil of the mesh nodes is not known"):
        convert(parms(m=[1.5, 2.0, 2.5]))


def test_node_between_two_soils_takes_the_mean_of_its_cells():
    mesh = pv.ImageData(dimensions=(3, 2, 3)).cast_to_unstructured_grid()  # 2 columns, 2 layers
    mesh["cell_markers_zone3d"] = [0, 0, 1, 2]
    weights = archie.soil_row_weights(mesh, 3)
    values = np.array([1.0, 2.0, 4.0])
    mesh["m"] = values[mesh["cell_markers_zone3d"].astype(int)]
    np.testing.assert_allclose(weights @ values, mesh.cell_data_to_point_data()["m"])


# ---- DA.set_Archie_parm
def da_with_3d_soil():
    """Clay lens in the east only: two zones of three layers."""
    da = SimpleNamespace(
        DEM=np.full((2, 4), 10.0),
        hapin=dict(M=2, N=4, delta_x=1.0, delta_y=1.0, xllcorner=0.0, yllcorner=0.0),
        dem_parameters={"nstr": 3, "base": 3.0, "ivert": 0, "zratio(i),i=1,nstr": [1 / 3] * 3},
        soil_SPP={"SPP": pd.DataFrame({"POROS": [0.4]})}, NENS=4, VGN_parms={}, Archie_parms=None,
    )
    soil = SoilModel(da, background="sand")
    soil.add_layer("clay", 1.0, 2.0, where=np.tile([False, False, True, True], (2, 1)))
    da.zone = np.tile([1, 1, 2, 2], (2, 1))
    da.dem_parameters["nzone"] = 2
    da._soil_model_in_use = lambda: soil
    da._n_soil_rows = lambda: DA._n_soil_rows(da)
    return da


def test_values_by_soil_unit():
    da = da_with_3d_soil()
    DA.set_Archie_parm(da, rFluid_Archie=17, m_Archie={"clay": 2.1, "sand": 1.5})
    assert list(da.Archie_parms["m_Archie"]) == [1.5, 1.5, 1.5, 1.5, 2.1, 1.5]
    assert da.Archie_parms["rFluid_Archie"] == [17]
    with pytest.raises(ValueError, match="values are needed for the soil units"):
        DA.set_Archie_parm(da, m_Archie={"sand": 1.5})
    da._soil_model_in_use = lambda: None
    with pytest.raises(ValueError, match="update_soil"):
        DA.set_Archie_parm(da, m_Archie={"clay": 2.1, "sand": 1.5})


def test_wrong_number_of_soils_is_refused():
    da = da_with_3d_soil()
    DA.set_Archie_parm(da, n_Archie=[1, 2, 3, 4, 5, 6])
    with pytest.raises(ValueError, match="m_Archie has 4 values.*here 6"):
        DA.set_Archie_parm(da, m_Archie=[1.5, 1.6, 1.7, 1.8])  # one per member


@pytest.mark.parametrize("key, refused", [("ERT", True), ("EM", True), ("tensio0", False)])
def test_run_stops_before_the_first_ensemble_run(key, refused):
    da = da_with_3d_soil()
    DA.set_Archie_parm(da, m_Archie=np.ones((3, 1)))
    da.dict_obs = {0.0: {key: {}}}
    if refused:
        with pytest.raises(ValueError, match="3 members, the ensemble has 4"):
            DA._mapping_petro_init(da)
    else:
        DA._mapping_petro_init(da)


# ---- update of the parameters
def update(da, key, values, control=None, **entry):
    root = re.split(r"(\d+)", key)
    root = root if len(root) > 1 else root + ["0"]
    entry = {"pert_control_name": control, "ini_perturbation": values, **entry}
    for member in range(da.NENS):
        DA.update_archie_parameter(
            da, _ARCHIE_PARM_NAMES, root, "ini_perturbation", member, {key: entry}, key
        )
    return da.Archie_parms[re.sub(r"\d+$", "", key)]


def test_update_sets_one_value_per_member():
    da = da_with_3d_soil()
    DA.set_Archie_parm(da)
    values = [1.5, 1.6, 1.7, 1.8]
    np.testing.assert_allclose(update(da, "m_Archie", values), np.reshape(values, (4, 1)))
    assert da.Archie_parms["n_Archie"] == [2.0]


def test_update_per_layer_and_per_zone():
    da = da_with_3d_soil()
    DA.set_Archie_parm(da, m_Archie={"sand": 1.5, "clay": 2.1})
    before = np.array(da.Archie_parms["m_Archie"])
    layer, zone = np.array([1.1, 1.2, 1.3, 1.4]), np.array([3.1, 3.2, 3.3, 3.4])
    out = update(da, "m_Archie0", layer, "layers")
    np.testing.assert_allclose(out[:, [0, 3]], np.c_[layer, layer])
    np.testing.assert_allclose(out[:, [1, 2, 4, 5]], np.tile(before[[1, 2, 4, 5]], (4, 1)))
    out = update(da, "m_Archie1", zone, "zone")
    np.testing.assert_allclose(out[:, 3:], np.c_[zone, zone, zone])
    np.testing.assert_allclose(out[:, 0], layer)


def test_update_needs_to_know_the_soil():
    da = da_with_3d_soil()
    DA.set_Archie_parm(da)
    with pytest.raises(ValueError, match="pert_control_name"):
        update(da, "m_Archie1", [1.5] * 4)


def test_nan_member_keeps_its_value(caplog):
    da = da_with_3d_soil()
    DA.set_Archie_parm(da)
    out = update(da, "m_Archie", [1.5, np.nan, 1.7, 1.8])
    np.testing.assert_allclose(out[:, 0], [1.5, 2.0, 1.7, 1.8])
    assert "m_Archie of member 2 is NaN" in caplog.text


@pytest.mark.parametrize("control", ["layers", "zone"])
def test_scenario_with_one_value_per_soil(control):
    scenario = {
        "per_name": ["m_Archie"], "per_nom": [[1.5, 2.1]], "per_mean": [[1.5, 2.1]],
        "per_sigma": [[0.01, 0.01]], "per_type": [[None, None]], "transf_type": [None],
        "sampling_type": ["normal"], "pert_control_name": [control],
    }
    rasters = {
        "soil": (pd.DataFrame(index=pd.MultiIndex.from_product([[1, 2], [0, 1]])), pd.DataFrame([0])),
        "zone": (np.array([[1, 2]]), None),
        "root_map": (np.array([[1, 1]]), None),
    }
    simu = SimpleNamespace(read_inputs=rasters.get)
    entries = perturbate(simu, scenario, 8, nlayers=2, nzones=2)
    assert [e["type_parm"] for e in entries] == ["m_Archie0", "m_Archie1"]
    assert all(e["pert_control_name"] == control for e in entries)


def test_former_module_name():
    from pyCATHY.ERT import petro_Archie

    assert petro_Archie is archie


# ---- noise
def test_noise_has_the_requested_size():
    np.random.seed(1)
    rho = archie.Archie_rho_DA([10.0], [np.full(20000, 0.5)], [0.4], pert_sigma_Archie=[0.05])
    conductivity = 1 / rho
    assert conductivity.std() / conductivity.mean() == pytest.approx(0.05, rel=0.05)


def _member_noise(*args, noise_seed, **kwargs):
    """Stands for the forward model: same seeding, returns the noisy resistivity as prediction."""
    np.random.seed([noise_seed, int(args[4].split("_")[-1]) - 1])
    return pd.DataFrame({"rhoa": np.random.normal(size=5)}), pd.DataFrame({"sw": [0.5]}), None


def _seed_of_the_ensemble(monkeypatch):
    seeds = []

    class SerialPool:
        def __init__(self, *args, **kwargs):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *args):
            return False

        def map(self, function, paths):
            seeds.append(function.keywords["noise_seed"])
            return [_member_noise(*function.args, p, **function.keywords) for p in paths]

    monkeypatch.setattr(mapper.multiprocessing, "Pool", SerialPool)
    data = pd.DataFrame({"rhoa": np.ones(5)})
    obs = {"ERT": {"data_format": "pygimli", "data": data, "data_err": 5}}
    meta = {"data_err": 5, "data": data}
    paths = [f"/x/cathy_{i + 1}" for i in range(4)]
    mapper._map_ERT_parallel_DA(
        {0.0: obs}, [], meta, (0.0, obs), paths, 0, "prj", {}, np.ones(4, dtype=object)
    )
    mapper.pop_ert_reports()
    return seeds[0]


def test_seed_is_new_at_each_time_and_reproducible(monkeypatch):
    np.random.seed(5)
    first, second = _seed_of_the_ensemble(monkeypatch), _seed_of_the_ensemble(monkeypatch)
    np.random.seed(5)
    assert first != second
    assert _seed_of_the_ensemble(monkeypatch) == first


def _forward(path, noise_seed):
    """Real SW_2_ERT_ERa_DA up to the mesh, which is replaced to return the resistivity."""

    class Stop(Exception):
        pass

    def stop(resistivity, *args, **kwargs):
        raise Stop(resistivity)

    archie.pv = SimpleNamespace(read=lambda *a: None)
    archie.mt = SimpleNamespace(add_attribute_2mesh=stop)
    try:
        archie.SW_2_ERT_ERa_DA(
            "prj", parms(noise=[0.05]), POROSITY, {}, path, DA_cnb=1, df_sw=pd.Series(SW),
            noise_seed=noise_seed,
        )
    except Stop as result:
        # the state left for the noise of the forward model is part of the result
        return tuple(result.args[0]) + (np.random.random(),)


@pytest.mark.skipif(
    "fork" not in multiprocessing.get_all_start_methods(), reason="needs forked processes"
)
def test_members_of_a_parallel_run_have_different_noise():
    paths = [f"/x/cathy_{i + 1}" for i in range(8)]
    with multiprocessing.get_context("fork").Pool(4) as pool:
        first = pool.map(partial(_forward, noise_seed=3), paths, chunksize=2)
        again = pool.map(partial(_forward, noise_seed=3), paths, chunksize=1)
    assert len({r[:-1] for r in first}) == 8  # Archie noise
    assert len({r[-1] for r in first}) == 8  # forward model
    assert first == again
