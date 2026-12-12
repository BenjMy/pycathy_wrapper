"""Soil file of a member with ``zone_material`` groups that do not cover the whole table.

HC case: zone 1 is covered by two groups, the compacted band (zone 2) only by its top layers.
The remaining rows of zone 2 belong to no group. They used to stay NaN, ``isna().any().any()``
was never False and the member soil file was NEVER written: the updated Ks never reached the
model (identical predictions at every ES-MDA iteration). The rows no updated key controls now
keep their current value and the file is written once, when the last controlled row is set.
Synthetic: the real ``_update_soil_params_from_perturbations`` / ``apply_ensemble_updates`` /
``_soil_tables_to_fill`` run on a stub that returns the table and records the writes.
"""
import os

import numpy as np
import pandas as pd

from pyCATHY.DA import cathy_DA
from pyCATHY.DA.cathy_DA import DA

NENS, NL = 3, 6
IDX = pd.MultiIndex.from_product([[1, 2], range(NL)], names=["zone", "layer"])
BASE = pd.DataFrame({"PERMX": 1.0, "PERMY": 1.0, "PERMZ": 1.0, "POROS": 0.4}, index=IDX)
# zone 1: layers 0-2 and 3-5 ; zone 2 (band): layers 0-1 only -> zone 2 layers 2-5 are in no group
GROUPS = [[1, [0, 1, 2]], [1, [3, 4, 5]], [2, [0, 1]]]


class Stub(DA):
    def __init__(self, tmp_path):
        self.NENS = NENS
        self.tmp = tmp_path
        self.writes = []
        self.verbose = False
        self.workdir, self.project_name = str(tmp_path), "p"
        self.dem_parameters, self.cathyH = {}, {"MAXVEG": 1}
        for i in range(NENS):
            (tmp_path / f"m{i}").mkdir()

    def _member_dir(self, ens_nb):
        return str(self.tmp / f"m{ens_nb}")

    def _update_states_from_analysis(self, *a, **k):
        pass

    def _write_member_soil(self, df, ctl, shell, FP_map=None):
        self.writes.append((int(os.path.basename(os.getcwd())[1:]), df.copy()))


def _pert(groups=GROUPS):
    return {
        f"Ks{k}": {
            "pert_control_name": "zone_material",
            "layer_groups": groups,
            "ini_perturbation": np.arange(NENS) + 10.0 * (k + 1),
        }
        for k in range(len(groups))
    }


def _run(tmp_path, monkeypatch, keys):
    monkeypatch.setattr(cathy_DA.in_CT, "read_soil", lambda *a, **k: (BASE.copy(), None))
    s = Stub(tmp_path)
    s.apply_ensemble_updates(_pert(), ["St. var."] + keys, cycle_nb=0)
    return s


def test_uncovered_rows_do_not_block_the_write(tmp_path, monkeypatch):
    s = _run(tmp_path, monkeypatch, ["Ks0", "Ks1", "Ks2"])
    assert len(s.writes) == NENS  # was 0: the file was never written
    for m, df in s.writes:
        assert not df.isna().any().any()
        assert (df.loc[(1, [0, 1, 2]), "PERMX"] == m + 10.0).all()
        assert (df.loc[(1, [3, 4, 5]), "PERMX"] == m + 20.0).all()
        assert (df.loc[(2, [0, 1]), "PERMX"] == m + 30.0).all()
        assert (df.loc[(2, [2, 3, 4, 5]), "PERMX"] == 1.0).all()  # in no group: current value kept
        assert (df["POROS"] == 0.4).all()


def test_member_values_differ(tmp_path, monkeypatch):
    s = _run(tmp_path, monkeypatch, ["Ks0", "Ks1", "Ks2"])
    vals = sorted(float(df.loc[(1, 0), "PERMX"]) for _, df in s.writes)
    assert len(set(vals)) == NENS  # one value per member, not the same file for everybody


def test_subset_of_keys_updated(tmp_path, monkeypatch):
    # only the band is updated: the rows of the other groups keep their current value, still written once
    s = _run(tmp_path, monkeypatch, ["Ks2"])
    assert len(s.writes) == NENS
    for m, df in s.writes:
        assert (df.loc[(2, [0, 1]), "PERMX"] == m + 30.0).all()
        assert (df.loc[(1, slice(None)), "PERMX"] == 1.0).all()
        assert not df.isna().any().any()
