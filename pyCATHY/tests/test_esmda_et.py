"""ET observations (``ETact``) in ES-MDA: printing times, forcing window, operator and convergence.

CATHY prints at the first time step >= the requested time, so the ET asked at the end of an atmbc
window is printed with the forcing of the next one: the flux has to be read inside the window.
The stub prints late on purpose and uses the real operator ``DA._predict_ET``.
"""
import re

import numpy as np
import pandas as pd
import pytest

from pyCATHY.DA import esmda_cathy as ec
from pyCATHY.DA.cathy_DA import DA
from pyCATHY.DA.esmda import ESMDAConfig

DAY = 86400.0
MM = 1e-3 / DAY
ATM = np.arange(6) * DAY
RAIN = np.array([0.0, 6.0, 0.0, 1.0, 0.0, 0.0]) * MM
ETP = np.array([4.0, 3.0, 5.0, 4.0, 5.0, 5.0]) * MM
NODES = [1, 3]
LATE = 0.2 * DAY  # a printing time is reached this late


class EtStub:
    """ACT. ETRA(node, window) = min(Ks_i * wetness, demand) with demand = max(ETp - rain, 0)."""

    project_name, output_dirname, input_dirname = "stub", "output", "input"
    dem_parameters, cathyH, grid3d, console = {}, {"MAXVEG": 1}, {"mesh3d_nodes": np.zeros((5, 3))}, None
    eta_patch_mode = "mass_balance"
    count_atmbc_cycle = 0
    atmbc = {"time": ATM}
    use_log_transformed_obs = False
    _predict_ET = DA._predict_ET
    _window_rain_etp = DA._window_rain_etp

    def __init__(self, workdir, n_ens=60, late=LATE):
        self.workdir, self.NENS, self.late = str(workdir), n_ens, late
        self.atmbc_components = {"rain": RAIN, "etp": ETP}

    def prepare_DA(self, dict_obs, dict_parm_pert, *args, **kwargs):
        self.dict_obs, self.dict_parm_pert = dict_obs, dict_parm_pert
        self.ens_valid = list(range(self.NENS))
        return "./exe", ATM, 100, list(dict_obs), "ini_perturbation"

    def transform_parameters(self, names, update_key=None, back=False, param=None):
        param = self.dict_parm_pert[names[0]][update_key] if update_key else param
        return np.array([np.exp(param) if back else np.log(param)])

    def _clip_updated_parameter(self, name, values):
        return np.clip(values, 0.05, 10.0)

    def update_parm(self, TIMPRTi, **kwargs):
        self.asked = list(TIMPRTi)

    def apply_ensemble_updates(self, dict_parm_pert, names, **kwargs):
        self.ks = np.array(dict_parm_pert["Ks"]["ini_perturbation"])

    def _run_ensemble_hydrological_model(self, *args):
        pass

    def _check_before_analysis(self, *args):
        return [False] * self.NENS

    def printed(self):
        return [0.0] + [min(t + self.late, ATM[-1]) for t in self.asked if t > 0]

    def etra(self, ks, time):
        w = max(int(np.searchsorted(ATM, time, side="left")) - 1, 0)  # window (atm[w], atm[w + 1]]
        supply = ks * MM * np.linspace(0.5, 1.5, 5)
        return np.minimum(supply, max(ETP[w] - RAIN[w], 0.0))

    def fort777(self, path):
        ks = self.ks[int(re.search(r"cathy_(\d+)", path).group(1)) - 1]
        return pd.concat([
            pd.DataFrame({"time_sec": t, "SURFACE NODE": np.arange(1, 6), "ACT. ETRA": self.etra(ks, t)})
            for t in self.printed()
        ], ignore_index=True)

    def read_outputs(self, filename, path=None):
        df = pd.DataFrame(np.ones((len(self.printed()), 5)), index=self.printed())
        return df if filename == "psi" else (df, df.index)


def _obs(sim, ks, windows=(0, 1, 2, 3, 4), sigma=0.05 * MM):
    rng = np.random.default_rng(3)
    dict_obs, covs = {}, []
    for w in windows:
        total = sim.etra(ks, ATM[w] + 1.0) + min(RAIN[w], ETP[w])
        dict_obs[ATM[w + 1]] = {
            f"ETact{k}": {"data": total[n] + sigma * rng.normal(), "mesh_nodes": n, "data_type": "ETact"}
            for k, n in enumerate(NODES)
        }
        covs.append(np.full(len(NODES), sigma**2))
    sim.stacked_data_cov = covs
    return dict_obs


def _prior(n):
    return {"Ks": {"ini_perturbation": np.exp(np.random.default_rng(1).normal(np.log(1.5), 0.4, n))}}


@pytest.fixture
def sim(tmp_path, monkeypatch):
    s = EtStub(tmp_path)
    monkeypatch.setattr(ec.out_CT, "read_fort777", s.fort777)
    return s


def _run(sim, dict_obs, **kwargs):
    return ec.run_esmda_on_cathy(sim, dict_obs, ["Ks"], _prior(sim.NENS), ["ETact"],
                                 config=ESMDAConfig(n_iter=4, seed=0), **kwargs)


def test_et_only_asks_one_print_per_observation_inside_its_window(sim):
    summary = _run(sim, _obs(sim, 2.5), dry_run=True)
    assert np.allclose(summary["print_times"], [0.0, *(ATM[:-1] + 0.5 * DAY)])
    assert len(summary["print_times"]) <= len(ATM)  # MAXPRT of CATHY
    assert summary["sensors"] == ["ETact"]


def test_run_recovers_the_parameter_from_total_et(sim):
    res = _run(sim, _obs(sim, 2.5))
    posterior = np.exp(res.param[0])
    assert abs(posterior.mean() - 2.5) < 0.1
    assert posterior.std() < 0.2 * _prior(sim.NENS)["Ks"]["ini_perturbation"].std()
    assert res.misfit_history[-1] < res.misfit_history[0] / 5


def test_prediction_uses_the_forcing_of_the_window_of_the_observation(sim):
    dict_obs = _obs(sim, 2.5, sigma=0.0)
    plan = ec.observation_plan(dict_obs, ["ETact"])
    when = ec.read_times(plan, [t for t, _, _ in plan], ATM)
    assert when.window == [0, 1, 2, 3, 4]
    sim.asked, sim.ks = sorted({0.0, *when.print_times(plan)}), np.array([2.5])
    blocks = ec.predict_et_blocks(sim, 0, plan, when)
    for i, (t, keys, obs) in enumerate(plan):  # late prints, rain in window 1 and 3
        assert np.allclose([blocks[(i, k)][0] for k in keys], [o["data"] for o in obs])


def test_time_steps_longer_than_the_rest_of_the_window_are_reported(sim):
    sim.late = 0.6 * DAY
    with pytest.raises(ec.ESMDATimeError, match="Reduce DTMAX"):
        _run(sim, _obs(sim, 2.5))


def test_several_nodes_in_one_entry(sim):
    dict_obs = {t: {"ETact": {"data": np.array([e["data"] for e in s.values()]), "mesh_nodes": NODES,
                              "data_type": "ETact"}} for t, s in _obs(sim, 2.5).items()}
    res = _run(sim, dict_obs)
    assert abs(np.exp(res.param[0]).mean() - 2.5) < 0.1


def test_states_of_an_et_only_run_are_read_with_the_flux(sim):
    dict_obs = _obs(sim, 2.5)
    res = _run(sim, dict_obs)
    plan = ec.observation_plan(dict_obs, ["ETact"])
    times = [t for t, _, _ in plan]
    store = ec.esmda_states_store(sim, res, times, 0.0, ATM, None, when=ec.read_times(plan, times, ATM))
    assert store is not None


def test_tensiometers_and_et_at_different_times(sim, monkeypatch):
    """A tensiometer entry keeps its printing time; ET-only times are not looked for in the states."""
    monkeypatch.setattr(ec, "PRINT_LAG_TOL", LATE)
    plan = [(ATM[1], ["ETact"], [{"mesh_nodes": 1}]), (ATM[2], ["tensio"], [{"mesh_nodes": [0, 1]}])]
    when = ec.read_times(plan, [ATM[1], ATM[2]], ATM)
    assert when.print_times(plan) == {0.5 * DAY, ATM[2]}
    sim.asked, sim.ks = [0.0, 0.5 * DAY, ATM[2]], np.array([2.5])
    assert set(ec.predict_member_blocks(sim, 0, plan, [ATM[1], ATM[2]])) == {(1, "tensio")}


def test_window_before_the_first_atmbc_time_is_refused():
    with pytest.raises(ValueError, match="no atmbc window"):
        ec.read_times([(0.0, ["ETact"], [{}])], [0.0], ATM)


def test_log_transform_is_refused(sim):
    sim.use_log_transformed_obs = True
    with pytest.raises(ValueError, match="use_log_transformed_obs"):
        _run(sim, _obs(sim, 2.5))
