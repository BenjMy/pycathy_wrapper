"""Every member keeps its own Feddes parameters (ZROOT, PCREF...) when its soil file is rewritten.

The soil file holds the soil table and the Feddes table. Both were rewritten from
``self.soil_FP["FP_map"]``, which is shared by the ensemble and holds the table of the last
file written: updating Ks, the porosity or a van Genuchten parameter gave every member the
roots of the last one, and updating one Feddes parameter did the same to the others.
The soil files are really written and read here (``update_soil`` / ``read_soil``); only the
mesh, the vegetation raster and the DEM are stubbed.
"""
import numpy as np
import pandas as pd
import pytest
from rich.console import Console

from pyCATHY.DA.cathy_DA import DA
from pyCATHY.importers import cathy_inputs as in_CT

NENS, NL = 3, 2
ZROOT = np.array([0.1, 0.2, 0.3])
PCREF = np.array([-3.0, -4.0, -5.0])
KS = np.array([1e-5, 2e-5, 3e-5])
N_VG = np.array([1.3, 1.4, 1.5])
SPP = pd.DataFrame(
    {"PERMX": 1e-4, "PERMY": 1e-4, "PERMZ": 1e-4, "ELSTOR": 1e-5, "POROS": 0.4,
     "VGNCELL": 1.46, "VGRMCCELL": 0.05, "VGPSATCELL": 0.03},
    index=pd.MultiIndex.from_product([[1], range(NL)], names=["zone", "layer"]),
)


def _nominal_feddes(nveg):
    return pd.DataFrame(
        {"PCANA": 0.0, "PCREF": -4.0, "PCWLT": -150.0, "ZROOT": 0.9, "PZ": 1.0, "OMGC": 1.0},
        index=pd.RangeIndex(1, nveg + 1),
    )


class Stub(DA):
    def __init__(self, tmp_path, nveg=1):
        self.NENS, self.MAXVEG = NENS, nveg
        self.workdir, self.project_name = str(tmp_path), "p"
        self.version, self.verbose, self.console = "default", False, Console(quiet=True)
        self.dem_parameters = {"nzone": 1, "nstr": NL}
        self.cathyH = {"MAXVEG": nveg}
        self.veg_map = np.arange(1, nveg + 1).reshape(1, -1)
        self.zone = np.ones((1, nveg))
        self.DAFLAG, self.count_DA_cycle, self.input_dirname = True, None, "input"
        self.soil, self.parm = {}, {}
        self.set_SOIL_defaults()
        for i in range(NENS):  # as the ensemble folders at the start: the same nominal file for all
            folder = tmp_path / "p" / "DA_Ensemble" / f"cathy_{i + 1}" / "input"
            folder.mkdir(parents=True)
            self.update_soil(SPP_map=SPP.copy(), FP_map=_nominal_feddes(nveg), filename=str(folder / "soil"),
                             shellprint_update=False)

    def update_veg_map(self, *args, **kwargs):
        pass

    def read_inputs(self, *args, **kwargs):
        return None, None

    def _update_states_from_analysis(self, *args, **kwargs):
        pass

    def update(self, pert, keys, cycle_nb=0):
        analysis = np.zeros((1, NENS)) if cycle_nb else None
        self.apply_ensemble_updates(pert, ["St. var."] + keys, cycle_nb=cycle_nb, analysis=analysis)

    def member_files(self):
        """[(soil table, Feddes table)] read back from the file of every member."""
        return [
            in_CT.read_soil(f"{self._member_dir(i)}/input/soil", self.dem_parameters, self.MAXVEG)
            for i in range(NENS)
        ]

    def feddes(self, name, veg=1):
        return [fp.loc[veg, name] for _, fp in self.member_files()]

    def soil_values(self, name):
        return [spp[name].iloc[0] for spp, _ in self.member_files()]


def _pert(**values):
    """Perturbation dictionary; ``values``: key -> (value of the prior, value of the first analysis)."""
    return {
        key: {"pert_control_name": "zone", "ini_perturbation": prior, "update_nb1": updated}
        for key, (prior, updated) in values.items()
    }


@pytest.mark.parametrize("keys", [["ZROOT0", "Ks0"], ["Ks0", "ZROOT0"]])
@pytest.mark.parametrize("cycle_nb", [0, 1])
def test_zroot_and_ks_together(tmp_path, keys, cycle_nb):
    s = Stub(tmp_path)
    pert = _pert(ZROOT0=(ZROOT, ZROOT + 0.05), Ks0=(KS, 2 * KS))
    for cycle in range(cycle_nb + 1):
        s.update(pert, keys, cycle)
    np.testing.assert_allclose(s.feddes("ZROOT"), ZROOT + 0.05 * cycle_nb)
    np.testing.assert_allclose(s.soil_values("PERMX"), KS * (1 + cycle_nb))


def test_zroot_and_van_genuchten_together(tmp_path):
    s = Stub(tmp_path)
    s.update(_pert(ZROOT0=(ZROOT, ZROOT), n_VG0=(N_VG, N_VG)), ["ZROOT0", "n_VG0"])
    np.testing.assert_allclose(s.feddes("ZROOT"), ZROOT)
    np.testing.assert_allclose(s.soil_values("VGNCELL"), N_VG)


def test_ks_alone_keeps_the_perturbed_zroot(tmp_path):
    s = Stub(tmp_path)
    pert = _pert(ZROOT0=(ZROOT, ZROOT), Ks0=(KS, 2 * KS))
    s.update(pert, ["ZROOT0"])
    s.update(pert, ["Ks0"], cycle_nb=1)  # ZROOT is perturbed but not updated
    np.testing.assert_allclose(s.feddes("ZROOT"), ZROOT)
    np.testing.assert_allclose(s.soil_values("PERMX"), 2 * KS)


def test_zroot_alone_keeps_the_perturbed_pcref(tmp_path):
    s = Stub(tmp_path)
    pert = _pert(ZROOT0=(ZROOT, ZROOT + 0.05), PCREF0=(PCREF, PCREF))
    s.update(pert, ["ZROOT0", "PCREF0"])
    s.update(pert, ["ZROOT0"], cycle_nb=1)  # PCREF is perturbed but not updated
    np.testing.assert_allclose(s.feddes("ZROOT"), ZROOT + 0.05)
    np.testing.assert_allclose(s.feddes("PCREF"), PCREF)


def test_several_vegetations(tmp_path):
    s = Stub(tmp_path, nveg=2)
    pert = _pert(ZROOT0=(ZROOT, ZROOT + 0.05), ZROOT1=(ZROOT + 0.4, ZROOT), Ks0=(KS, 2 * KS))
    s.update(pert, ["ZROOT0", "ZROOT1", "Ks0"])
    np.testing.assert_allclose(s.feddes("ZROOT", 1), ZROOT)
    np.testing.assert_allclose(s.feddes("ZROOT", 2), ZROOT + 0.4)
    s.update(pert, ["ZROOT0", "Ks0"], cycle_nb=1)  # the second vegetation is not updated
    np.testing.assert_allclose(s.feddes("ZROOT", 1), ZROOT + 0.05)
    np.testing.assert_allclose(s.feddes("ZROOT", 2), ZROOT + 0.4)
