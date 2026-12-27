"""Archie's law: the formula, the parameters of each ensemble member, and the noise."""
import multiprocessing
import re
from functools import partial
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from pyCATHY import petro
from pyCATHY.DA import mapper
from pyCATHY.DA.cathy_DA import DA
from pyCATHY.DA.param_tables import _ARCHIE_PARM_NAMES
from pyCATHY.ERT import petro_Archie, simulate_ERT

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


def convert(archie, member=0, porosity=POROSITY, **kwargs):
    return petro_Archie.SW_2_ER0_DA(
        "prj", archie, porosity, {}, f"x/cathy_{member + 1}",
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
    rho = petro_Archie.Archie_rho_DA([10.0, 20.0], sat, [0.4, 0.3], m_Archie=[1.5, 2.5])
    assert len(rho) == 2
    np.testing.assert_allclose(rho[0], 10 * 0.4**-1.5 * SW**-2.0)
    np.testing.assert_allclose(rho[1], 20 * 0.3**-2.5 * SW[:5] ** -2.0)


def test_soil_without_porosity_is_skipped():
    rho = petro_Archie.Archie_rho_DA([10.0, 20.0], [SW, SW], [None, 0.4])
    assert rho[0] is None and rho[1].shape == SW.shape
    with pytest.raises(ValueError, match="m_Archie has 3 values for 2 soils"):
        petro_Archie.Archie_rho_DA([10.0, 20.0], [SW, SW], [0.4, 0.4], m_Archie=[1, 2, 3])


# ---- one member
def test_one_value_is_shared_by_the_members():
    expected = petro.Archie_resistivity(SW, 10.0, POROSITY, 0.8, 1.7, 1.9)
    for member in (0, 5):
        rho = convert(parms(a=[0.8], m=[1.7], n=[1.9]), member)
        np.testing.assert_allclose(rho, expected)


def test_each_member_gets_its_own_values():
    # rFluid has one value, m has one per member: only the first m used to be read
    m = [1.5, 2.0, 2.5]
    for member in range(3):
        expected = petro.Archie_resistivity(SW, 10.0, POROSITY, m=m[member])
        np.testing.assert_allclose(convert(parms(m=m), member), expected)


def test_works_outside_data_assimilation():
    assert convert(parms(), DA_cnb=None).shape == SW.shape


# ---- lists that cannot be read
def test_wrong_lengths_are_refused():
    three_soils = parms(rFluid=[10, 20, 30], a=[1] * 3, m=[2] * 3, n=[2] * 3, noise=[0] * 3)
    petro_Archie.check_archie_lengths(three_soils, 3)
    with pytest.raises(ValueError, match="One value per soil is not supported yet"):
        petro_Archie.check_archie_lengths(three_soils, 10)
    with pytest.raises(ValueError, match="member 4 requested"):
        convert(three_soils, member=3)
    with pytest.raises(ValueError, match="one value per ensemble member"):
        convert(parms(m=[1.5, 2.0], n=[1.5, 2.0, 2.5]))


@pytest.mark.parametrize("key, refused", [("ERT", True), ("EM", True), ("tensio0", False)])
def test_run_stops_before_the_first_ensemble_run(key, refused):
    da = SimpleNamespace(
        soil_SPP={"SPP": pd.DataFrame({"POROS": [0.4]})}, Archie_parms=parms(m=[1.5, 2.0, 2.5]),
        VGN_parms={}, NENS=10, dict_obs={0.0: {key: {}}},
    )
    if refused:
        with pytest.raises(ValueError, match="10 members"):
            DA._mapping_petro_init(da)
    else:
        DA._mapping_petro_init(da)


# ---- update of the parameters
def update(archie, values, n_members=4):
    da = SimpleNamespace(NENS=n_members, Archie_parms=archie, Archie_parms_mat_ens=[])
    for key, ensemble in values.items():
        root = re.split(r"(\d+)", key)
        root = root if len(root) > 1 else root + ["0"]
        for member in range(n_members):
            DA.update_archie_parameter(
                da, _ARCHIE_PARM_NAMES, root, "ini_perturbation", member,
                {key: {"ini_perturbation": ensemble}}, key,
            )
    return da.Archie_parms


def test_update_sets_one_value_per_member():
    out = update(parms(), {"m_Archie": [1.5, 1.6, 1.7, 1.8], "rFluid_Archie": [10, 11, 12, 13]})
    assert out["m_Archie"] == [1.5, 1.6, 1.7, 1.8]
    assert out["rFluid_Archie"] == [10, 11, 12, 13]
    assert out["n_Archie"] == [2.0] * 4


def test_nan_member_keeps_its_value(caplog):
    out = update(parms(), {"m_Archie": [1.5, np.nan, 1.7, 1.8]})
    assert out["m_Archie"] == [1.5, 2.0, 1.7, 1.8]
    assert "m_Archie of member 2 is NaN" in caplog.text


def test_perturbation_per_layer_is_refused_except_porosity():
    with pytest.raises(NotImplementedError, match="m_Archie1"):
        update(parms(), {"m_Archie0": [1.5] * 4, "m_Archie1": [2.5] * 4})
    update(parms(), {"porosity0": [0.3] * 4, "porosity1": [0.5] * 4})


# ---- noise
def test_noise_has_the_requested_size():
    np.random.seed(1)
    rho = petro_Archie.Archie_rho_DA([10.0], [np.full(20000, 0.5)], [0.4], pert_sigma_Archie=[0.05])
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

    petro_Archie.pv = SimpleNamespace(read=lambda *a: None)
    petro_Archie.mt = SimpleNamespace(add_attribute_2mesh=stop)
    try:
        petro_Archie.SW_2_ERT_ERa_DA(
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
