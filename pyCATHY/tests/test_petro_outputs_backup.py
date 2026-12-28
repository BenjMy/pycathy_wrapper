"""Rosetta parameters in the units of CATHY, ``wtdepth`` output, and backup of the simulation object."""
import os
import pickle
import sys
import types

import numpy as np
import pytest

from pyCATHY import cathy_tools, petro
from pyCATHY.importers import cathy_outputs as out_CT
from pyCATHY.plotters import cathy_plots

LOAM = [[40, 40, 20]]
# rosetta(3, LOAM): theta_r, theta_s, log10 alpha (1/cm), log10 n, log10 Ksat (cm/day)
LOAM_LOG = [0.08865863, 0.40401702, -2.17561863, 0.15189566, 1.09015549]


def _check_loam(soil):
    alpha, n, ksat = 10 ** np.array(LOAM_LOG[2:])
    assert soil["VGPSATCELL"] == pytest.approx(1 / (100 * alpha), rel=1e-4)   # 1/alpha (m), not alpha
    assert soil["VGNCELL"] == pytest.approx(n, rel=1e-4)
    assert soil["PERMX"] == pytest.approx(ksat / 100 / 86400, rel=1e-4)
    assert (soil["VGRMCCELL"], soil["POROS"]) == pytest.approx(LOAM_LOG[:2], rel=1e-4)


def test_rosetta_parameters_in_cathy_units():
    pytest.importorskip("rosetta")
    _check_loam(petro.predict_unsat_soil_hydr_param(LOAM))


def test_rosetta_refuses_a_wrong_texture():
    pytest.importorskip("rosetta")
    with pytest.raises(ValueError, match="sum to 100"):
        petro.predict_unsat_soil_hydr_param([[40, 40, 60]])


@pytest.mark.parametrize("recent", [True, False])
def test_both_versions_of_rosetta_soil(monkeypatch, recent):
    """Old versions always return log10 values, recent ones only with ``estimate_type="log"``."""
    class Old:
        from_array = staticmethod(lambda data: data)

    class Recent:
        from_iter = staticmethod(lambda data: data)

    def rosetta(version, data, **kwargs):
        assert kwargs == ({"estimate_type": "log"} if recent else {})
        return np.array([LOAM_LOG]), None, np.array([2])

    fake = types.SimpleNamespace(rosetta=rosetta, SoilData=Recent if recent else Old)
    monkeypatch.setitem(sys.modules, "rosetta", fake)
    _check_loam(petro.predict_unsat_soil_hydr_param(LOAM))


def _simu(tmp_path):
    simu = cathy_tools.CATHY.__new__(cathy_tools.CATHY)
    simu.workdir, simu.project_name, simu.verbose = str(tmp_path), "prj", False
    simu.output_dirname = "output"
    simu.console = cathy_tools.make_console(False)
    simu.parm = {"TMAX": 10.0}
    os.makedirs(tmp_path / "prj" / "output")
    return simu


HEADER = "#TIME      <--- WTDEPTH(NODVP(I)), I=1,2,...,NUMVP --->\n"


@pytest.mark.parametrize("rows, columns", [
    ("1.0 0.33\n", ["water table elevation (m)"]),
    ("1.0 0.33 0.43\n2.0 0.34 0.44\n", ["water table elevation (m) 1", "water table elevation (m) 2"]),
])
def test_wtdepth_is_returned_and_shown(tmp_path, monkeypatch, rows, columns):
    simu = _simu(tmp_path)
    (tmp_path / "prj" / "output" / "wtdepth").write_text(HEADER + rows)
    df = simu.read_outputs("wtdepth")
    assert list(df.columns) == ["time (s)", *columns]
    assert df.iloc[0, 1] == 0.33

    shown = []
    monkeypatch.setattr(cathy_plots, "show_wtdepth", lambda df, **kwargs: shown.append(df))
    simu.show("wtdepth")
    assert shown[0].equals(df)


def test_wtdepth_plot_has_one_line_per_node(tmp_path):
    import matplotlib.pyplot as plt

    path = tmp_path / "wtdepth"
    path.write_text(HEADER + "1.0 0.33 0.43\n2.0 0.34 0.44\n")
    fig, ax = plt.subplots()
    cathy_plots.show_wtdepth(out_CT.read_wtdepth(path), ax=ax)
    assert len(ax.lines) == 2
    plt.close(fig)


def test_backup_simu_saves_the_object(tmp_path):
    simu = _simu(tmp_path)
    path = simu.backup_simu()
    assert path == os.path.join(str(tmp_path), "prj", "prj.pkl")
    with open(path, "rb") as f:
        reloaded = pickle.load(f)
    assert isinstance(reloaded, cathy_tools.CATHY)
    assert reloaded.parm == {"TMAX": 10.0}
    reloaded.console.print("works")
    assert simu.console is not None


def test_backup_simu_of_a_DA_leaves_the_states_out(tmp_path):
    from pyCATHY.DA.cathy_DA import DA

    simu = _simu(tmp_path)
    da = DA.__new__(DA)
    da.__dict__.update(simu.__dict__)
    store = da._state_store = object()
    with open(da.backup_simu(), "rb") as f:
        reloaded = pickle.load(f)
    assert isinstance(reloaded, DA) and reloaded._state_store is None
    assert da._state_store is store
