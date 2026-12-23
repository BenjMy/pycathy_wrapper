"""Every member keeps its own Feddes parameters when a soil parameter is updated too.

Before the fix the soil file, rewritten after the update of a soil parameter (Ks, porosity, van
Genuchten), took the Feddes table of ``self.soil_FP``, i.e. the one of the last member written:
all members ended with the root depth of the last one (NaN if that member was rejected).
Synthetic: the real ``apply_ensemble_updates`` runs on a stub whose soil files are kept in memory.
"""
import os

import numpy as np
import pandas as pd
import pytest

from pyCATHY.DA import cathy_DA
from pyCATHY.DA.cathy_DA import DA

NENS, NL, NVEG = 3, 2, 2
FP_COLS = ["PCANA", "PCREF", "PCWLT", "ZROOT", "PZ", "OMGC"]
IDX = pd.MultiIndex.from_product([[1], range(NL)], names=["zone", "layer"])


def _spp():
    return pd.DataFrame(
        {"PERMX": 1.0, "PERMY": 1.0, "PERMZ": 1.0, "ELSTOR": 1e-5, "POROS": 0.4,
         "VGNCELL": 1.4, "VGRMCCELL": 0.05, "VGPSATCELL": 0.4}, index=IDX)


def _fp():
    return pd.DataFrame([[0.0, -4.0, -150.0, 1.0, 1.0, 1.0]] * NVEG, columns=FP_COLS, index=[1, 2])


class Stub(DA):
    def __init__(self, tmp_path):
        self.NENS = NENS
        self.tmp = tmp_path
        self.verbose = False
        self.workdir, self.project_name = str(tmp_path), "p"
        self.dem_parameters, self.cathyH = {}, {"MAXVEG": NVEG}
        self.soil_FP = {"FP_map": _fp()}
        self.files = {}
        for i in range(NENS):
            os.makedirs(self._member_dir(i))
            self.files[i] = (_spp(), _fp())

    def _update_states_from_analysis(self, *a, **k):
        pass

    def map_prop_2mesh_markers(self, *a, **k):
        return None, None

    def map_prop2mesh(self, *a, **k):
        pass

    def update_soil(self, SPP_map, FP_map, filename, **kwargs):
        self.files[_member(filename)] = (SPP_map.copy(), FP_map.copy())
        self.soil_FP = {"FP_map": FP_map}  # as CATHY.update_soil: the last table written


def _member(path):
    return int(str(path).split("cathy_")[1].split(os.sep)[0]) - 1


@pytest.fixture
def sim(tmp_path, monkeypatch):
    s = Stub(tmp_path)

    def read_soil(path, *args, **kwargs):
        spp, fp = s.files[_member(path)]
        return spp.copy(), fp.copy()

    monkeypatch.setattr(cathy_DA.in_CT, "read_soil", read_soil)
    return s


ZR = [np.array([0.3, 0.5, 0.7]), np.array([1.1, 1.3, 1.5])]


def _pert(last=None):
    pert = {}
    for v in range(NVEG):
        z = ZR[v].copy()
        if last is not None:
            z[-1] = last
        pert[f"ZROOT{v}"] = {"pert_control_name": "root_map", "ini_perturbation": z,
                             "update_nb1": z + 0.1}
    for k in range(NL):
        pert[f"n_VG{k}"] = {"pert_control_name": "layers", "ini_perturbation": np.array([1.5, 1.6, 1.7]),
                            "update_nb1": np.array([1.51, 1.61, 1.71])}
    return pert


def _zroot(s):
    return np.array([s.files[i][1]["ZROOT"].to_numpy() for i in range(NENS)])


@pytest.mark.parametrize("soil_first", [False, True])
def test_root_depth_and_soil_updated_together(sim, soil_first):
    zr, vg = ["ZROOT0", "ZROOT1"], ["n_VG0", "n_VG1"]
    keys = vg + zr if soil_first else zr + vg
    sim.apply_ensemble_updates(_pert(), ["St. var."] + keys, cycle_nb=1, analysis=np.zeros((1, NENS)))
    assert np.allclose(_zroot(sim), np.array(ZR).T + 0.1)
    for i in range(NENS):
        assert np.allclose(sim.files[i][0]["VGNCELL"], [1.51, 1.61, 1.71][i])
        assert (sim.files[i][1]["PCREF"] == -4.0).all()


def test_a_rejected_last_member_does_not_reach_the_others(sim):
    keys = ["St. var.", "ZROOT0", "ZROOT1", "n_VG0", "n_VG1"]
    sim.apply_ensemble_updates(_pert(last=np.nan), keys, cycle_nb=1, analysis=np.zeros((1, NENS)))
    z = _zroot(sim)
    assert np.isfinite(z[:-1]).all() and np.isnan(z[-1]).all()


def test_perturbed_root_depth_survives_an_update_of_the_soil_only(sim):
    pert = _pert()
    sim.apply_ensemble_updates(pert, "all", cycle_nb=0)
    sim.apply_ensemble_updates(pert, ["St. var.", "n_VG0", "n_VG1"], cycle_nb=1, analysis=np.zeros((1, NENS)))
    assert np.allclose(_zroot(sim), np.array(ZR).T)


def test_updating_one_root_depth_keeps_the_other(sim):
    pert = _pert()
    sim.apply_ensemble_updates(pert, "all", cycle_nb=0)
    sim.apply_ensemble_updates(pert, ["St. var.", "ZROOT0"], cycle_nb=1, analysis=np.zeros((1, NENS)))
    assert np.allclose(_zroot(sim), np.array([ZR[0] + 0.1, ZR[1]]).T)
