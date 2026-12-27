"""EM observations: 1D profiles, pairing of data and predictions, localisation, and ES-MDA."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from pyCATHY.DA import cathy_DA, esmda_cathy, mapper
from pyCATHY.DA.observations import make_data_cov, read_observations

COILS = ["HCP0.32", "HCP1.18", "VCP0.71"]
ARCHIE = {"porosity": [0.4], "rFluid_Archie": [5.0], "a_Archie": [1.0], "m_Archie": [2.0], "n_Archie": [2.0],
          "pert_sigma_Archie": [0.0]}
DEPTHS = np.array([0.0, 0.05, 0.1, 0.2, 0.4, 0.7, 1.0, 1.5, 2.0, 3.0])


def _grid(nx=4, ny=3, spacing=5.0):
    """Mesh numbered as CATHY does: layer by layer, and in a layer row by row from the largest y."""
    x, y = np.meshgrid(np.arange(nx) * spacing, np.arange(ny)[::-1] * spacing)
    surface = np.column_stack([x.ravel(), y.ravel()])
    nodes = np.vstack([np.column_stack([surface, np.full(len(surface), 10.0 - d)]) for d in DEPTHS])
    return {"mesh3d_nodes": nodes, "nnod": len(surface), "nnod3": len(nodes)}


def _saturation(grid, seed=0):
    """A different saturation in every column, wetter with depth."""
    n = grid["nnod"]
    top = np.random.default_rng(seed).uniform(0.3, 0.6, n)
    return np.concatenate([top + (0.95 - top) * (1 - np.exp(-d)) for d in DEPTHS])


def _survey(grid, nodes, values=None):
    df = pd.DataFrame(np.ones((len(nodes), len(COILS))) if values is None else values, columns=COILS)
    df["x"], df["y"] = grid["mesh3d_nodes"][nodes, 0], grid["mesh3d_nodes"][nodes, 1]
    return df


def _predict(grid, sw, data, **entry):
    out, _ = mapper.map_EM_ensemble([(0, "x/cathy_1", [0.4], sw)], {"data": data, "coils": COILS, **entry}, "prj",
                                    ARCHIE, grid)
    return out[0].reshape(-1, len(COILS))


# --------------------------------------------------------------------------- profiles
def test_a_node_value_holds_halfway_to_its_neighbours():
    grid = _grid()
    values = np.arange(grid["nnod3"], dtype=float)
    depths, conds, xy = mapper.build_forward_profiles(values, grid["mesh3d_nodes"])
    assert np.allclose(depths[0], (DEPTHS[1:] + DEPTHS[:-1]) / 2)
    assert xy == sorted(xy)                                        # default: every surface node, by x then y
    for c, (x, y) in zip(conds, xy):
        below = np.flatnonzero((grid["mesh3d_nodes"][:, 0] == x) & (grid["mesh3d_nodes"][:, 1] == y))
        assert np.array_equal(c[0], values[below])                 # from the surface down


def test_profiles_follow_the_requested_nodes():
    grid = _grid()
    values = np.arange(grid["nnod3"], dtype=float)
    _, conds, _ = mapper.build_forward_profiles(values, grid["mesh3d_nodes"], surface_nodes=[7, 2])
    assert [c[0, 0] for c in conds] == [7.0, 2.0]


def test_a_mesh_that_is_not_layered_is_refused():
    nodes = _grid()["mesh3d_nodes"]
    with pytest.raises(ValueError, match="layer by layer"):
        mapper.build_forward_profiles(np.ones(len(nodes)), np.random.default_rng(0).permutation(nodes))


def test_eca_matches_a_finely_layered_profile():
    pytest.importorskip("emagpy")

    def ec(z):
        return 8 + 22 / (1 + np.exp(-(z - 1.0) / 0.3))             # dry over wet

    fine = np.linspace(0, 6, 1201)
    reference = mapper.em_forward(ec(np.r_[(fine[1:] + fine[:-1]) / 2, 6.0])[None], fine[1:][None], COILS, "CS")
    z = np.r_[np.arange(0, 0.3, 0.05), np.arange(0.3, 1.0, 0.1), np.arange(1.0, 3.0, 0.25), np.arange(3.0, 6.1, 0.5)]
    nodes = np.column_stack([np.zeros((len(z), 2)), -z])
    depths, conds, _ = mapper.build_forward_profiles(ec(z), nodes)
    assert np.allclose(mapper.em_forward(conds[0], depths[0], COILS, "CS"), reference, rtol=5e-3)


# --------------------------------------------------------------------------- positions of the data
def test_nodes_of_the_survey_from_mesh_node_or_position():
    grid = _grid()
    data = _survey(grid, [5, 0, 5, 11])
    assert mapper.em_surface_nodes(data, grid["mesh3d_nodes"]).tolist() == [5, 0, 5, 11]
    shifted = data.assign(x=data["x"] + 1.0, y=data["y"] - 2.0)    # not exactly on the nodes
    assert mapper.em_surface_nodes(shifted, grid["mesh3d_nodes"]).tolist() == [5, 0, 5, 11]
    given = shifted.assign(mesh_node=[1, 2, 3, 4])                 # the column wins
    assert mapper.em_surface_nodes(given, grid["mesh3d_nodes"]).tolist() == [1, 2, 3, 4]


def test_positions_that_cannot_be_paired_are_refused():
    grid = _grid()
    data = _survey(grid, [0, 1])
    with pytest.raises(ValueError, match="outside the mesh"):
        mapper.em_surface_nodes(data.assign(x=data["x"] + 500000.0), grid["mesh3d_nodes"])
    with pytest.raises(ValueError, match="surface nodes"):
        mapper.em_surface_nodes(data.assign(mesh_node=[0, grid["nnod"]]), grid["mesh3d_nodes"])
    with pytest.raises(ValueError, match="mesh_node"):
        mapper.em_surface_nodes(data.drop(columns=["x", "y"]), grid["mesh3d_nodes"])


# --------------------------------------------------------------------------- predictions
def test_predictions_follow_the_rows_of_the_survey():
    pytest.importorskip("emagpy")
    grid = _grid()
    sw = _saturation(grid)
    every = _predict(grid, sw, _survey(grid, np.arange(grid["nnod"])), EMforwardModel="CS")
    assert len(np.unique(every[:, 0].round(6))) == grid["nnod"]    # the columns can be told apart
    some = [9, 3, 3, 0]
    assert np.allclose(_predict(grid, sw, _survey(grid, some), EMforwardModel="CS"), every[some])


@pytest.mark.parametrize("model", mapper.EM_FORWARD_MODELS)
def test_uniform_soil(model):
    pytest.importorskip("emagpy")
    eca = mapper.em_forward(np.full((1, 4), 20.0), np.array([[0.2, 0.5, 1.0]]), COILS, model)
    assert np.allclose(eca, 20.0, rtol=0.07 if model == "FSlin" else 1e-3)


def test_unknown_forward_model():
    with pytest.raises(ValueError, match="FSlin"):
        mapper.em_forward(np.ones((1, 2)), np.ones((1, 1)), COILS, "nope")


def test_no_noise_by_default_and_noise_on_request():
    pytest.importorskip("emagpy")
    grid = _grid()
    sw, data = _saturation(grid), _survey(grid, [0, 1])
    clean = _predict(grid, sw, data, EMforwardModel="CS")
    assert np.array_equal(clean, _predict(grid, sw, data, EMforwardModel="CS"))
    assert not np.allclose(clean, _predict(grid, sw, data, EMforwardModel="CS", fwdEMnoise=5))


def test_parallel_gives_the_same_predictions():
    pytest.importorskip("emagpy")
    grid = _grid()
    entry = {"data": _survey(grid, [4, 1]), "coils": COILS}
    members = [(j, f"x/cathy_{j + 1}", [0.4], _saturation(grid, j)) for j in range(3)]
    one, _ = mapper.map_EM_ensemble(members, entry, "prj", ARCHIE, grid)
    several, _ = mapper.map_EM_ensemble(members, entry, "prj", ARCHIE, grid, parallel=True)
    assert np.array_equal(one, several)
    assert not np.allclose(one[0], one[1])


# --------------------------------------------------------------------------- reading and covariance
def test_read_and_stack_a_survey(tmp_path):
    pytest.importorskip("emagpy")
    grid = _grid()
    values = np.arange(1.0, 7.0).reshape(2, 3)
    path = tmp_path / "em.csv"
    _survey(grid, [3, 8], values).to_csv(path, index=False)
    obs = read_observations({}, str(path), data_type="EM", data_err=5, tA=0.0, obs_cov_type="data_err",
                            meta={"data_format": "emagpy", "data_err_unit": "percent"})
    entry = obs[0.0]["EM"]
    assert list(entry["coils"]) == COILS and entry["fwdEMnoise"] == 0 and entry["EMforwardModel"] == "FSlin"
    sim = SimpleNamespace(dict_obs=obs)
    make_data_cov(sim, obs, diagonal=True)
    assert np.allclose(sim.stacked_data_cov[0], (0.05 * values.ravel()) ** 2)
    assert np.array_equal(esmda_cathy._entry_values("EM", entry), values.ravel())   # same order as the predictions


# --------------------------------------------------------------------------- localisation
def test_localisation_selects_the_data_of_the_zone():
    """One node per datum, whatever the order of the survey, and also when it holds one datum per surface node."""
    grid = _grid()
    zone = np.array([0, 5, 6])
    zone_nodes = np.concatenate([zone + k * grid["nnod"] for k in range(len(DEPTHS))])
    surface_mask = np.isin(np.arange(grid["nnod"]), zone)
    rows = np.random.default_rng(1).permutation(grid["nnod"])
    for coils in (COILS, COILS[:1]):
        entry = {"data": _survey(grid, rows), "coils": coils}
        da = SimpleNamespace(grid3d=grid, _obs_key_select=lambda _: (["EM"], [entry]))
        observed, mask = cathy_DA.DA.get_mesh_mask_nodes_observed(da, ["EM"])
        observed = np.hstack(observed)
        assert np.array_equal(observed, np.repeat(rows, len(coils))) and mask.sum() == grid["nnod"]
        selected = cathy_DA.build_obs_node_mask(surface_mask, observed, zone_nodes, by_node=True)
        assert np.array_equal(selected, np.repeat(np.isin(rows, zone), len(coils)))


# --------------------------------------------------------------------------- sequential analysis and ES-MDA
def test_data_vector_with_em_and_a_point_sensor():
    grid = _grid()
    values = np.arange(1.0, 7.0).reshape(2, 3)
    entry = {"data": _survey(grid, [3, 8], values), "coils": COILS}
    da = SimpleNamespace(dict_obs={0.0: {"swc": {"data": 0.3}, "EM": entry}}, count_DA_cycle=0)
    da._obs_key_select = lambda sel: cathy_DA.DA._obs_key_select(da, sel)
    data, _ = cathy_DA.DA._get_data2assimilate(da, "all")
    assert np.allclose(data, np.r_[0.3, values.ravel()])


def test_esmda_maps_the_state_of_every_survey_time(monkeypatch):
    pytest.importorskip("emagpy")
    grid = _grid()
    states = {j: np.array([_saturation(grid, 10 * j + t) for t in range(3)]) for j in range(4)}   # member, time
    times = [0.0, 3600.0, 7200.0]
    entries = [{"data": _survey(grid, nodes), "coils": COILS, "EMforwardModel": "CS"} for nodes in ([3, 8], [1, 0, 2])]
    ok = [0, 2, 3]                                                  # member 1 was rejected

    def read_outputs(filename, path):
        member = int(path.split("cathy_")[1].split("/")[0]) - 1
        return pd.DataFrame(states[member], index=times), None

    porosity = np.ones(4, dtype=object) * 0.4
    sim = SimpleNamespace(
        dict_obs={3600.0: {"EM": entries[0]}, 7200.0: {"EM": entries[1]}}, grid3d=grid, project_name="prj",
        Archie_parms=ARCHIE, output_dirname="output", read_outputs=read_outputs,
        _ert_ensemble_inputs=lambda: ([f"p/DA_Ensemble/cathy_{j + 1}" for j in ok], porosity),
    )
    plan = esmda_cathy.observation_plan(sim.dict_obs, ["EM"])
    blocks = esmda_cathy.predict_em_blocks(sim, plan, [3600.0, 7200.0], ok, parallel=False)
    assert blocks[(0, "EM")].shape == (6, 3) and blocks[(1, "EM")].shape == (9, 3)
    for i, entry in enumerate(entries):
        for column, j in enumerate(ok):
            expected = _predict(grid, states[j][i + 1], entry["data"], EMforwardModel="CS")
            assert np.allclose(blocks[(i, "EM")][:, column], expected.ravel())


def test_esmda_needs_the_coils():
    with pytest.raises(ValueError, match="coils"):
        esmda_cathy.observation_plan({0.0: {"EM": {"data": pd.DataFrame()}}}, ["EM"])
