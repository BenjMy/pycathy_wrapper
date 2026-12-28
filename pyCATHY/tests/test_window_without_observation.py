"""Windows before the first observation: each one must start from the end of the previous one.

The prior initial condition used to be kept, so the rain and the evaporation before the first
observation were lost.
"""
import numpy as np
import pytest

from pyCATHY.DA.cathy_DA import DA

NENS, NNODE = 3, 5


@pytest.fixture
def simu(tmp_path, monkeypatch):
    d = DA.__new__(DA)
    d.NENS, d.ens_valid, d.workdir, d.project_name = NENS, list(range(NENS)), str(tmp_path), "p"
    d.written = {member: [] for member in range(NENS)}
    for member in range(NENS):
        (tmp_path / "p" / "DA_Ensemble" / f"cathy_{member + 1}").mkdir(parents=True)

    def update_ic(**kwargs):
        member = int(kwargs["filename"].split("cathy_")[1].split("/")[0].split("\\")[0]) - 1
        d.written[member].append(kwargs)

    d.update_ic = update_ic
    return d


PRIOR = {"ic": {"pert_control_name": None, "ini_perturbation": np.array([-1.0, -2.0, -3.0])}}


def test_prior_is_written_before_the_first_window(simu):
    simu.apply_ensemble_updates(PRIOR, "all", cycle_nb=0)
    assert [w[-1]["pressure_head_ini"] for w in simu.written.values()] == [-1, -2, -3]


@pytest.mark.parametrize("names", ["all", ["St. var."], ["St. var.", "ic"]])
def test_next_window_starts_from_the_last_state(simu, names):
    state = np.arange(NNODE * NENS, dtype=float).reshape(NNODE, NENS)
    simu.apply_ensemble_updates(PRIOR, names, cycle_nb=0, analysis=state)
    for member, calls in simu.written.items():
        assert len(calls) == 1 and calls[0]["INDP"] == 1 and not calls[0]["backup"]
        np.testing.assert_array_equal(calls[0]["pressure_head_ini"], state[:, member])


def test_nothing_is_written_without_a_state(simu):
    simu.apply_ensemble_updates(PRIOR, ["St. var."], cycle_nb=0, analysis=[])
    assert all(not calls for calls in simu.written.values())
