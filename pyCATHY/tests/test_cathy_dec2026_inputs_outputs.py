"""Differences of the CATHY versions from September 2025 on that pyCATHY users can meet."""
import warnings

import pytest

from pyCATHY.cathy_tools import CATHY, _warn_if_air_entry_curves
from pyCATHY.importers.cathy_outputs import read_hgatmsf

HEADER = (
    "#NSTP            DELTAT         TIME    POT. FLUX    ACT. FLUX    OVL. FLUX"
    "    RET. FLUX    SEEP FLUX    REC. FLUX     REC.VOL.\n"
)


@pytest.mark.parametrize("hupsia", [-0.02, -0.999])
def test_air_entry_curves_warn(hupsia):
    with pytest.warns(UserWarning, match="air-entry"):
        _warn_if_air_entry_curves({"IVGHU": 0, "HUPSIA": hupsia})


@pytest.mark.parametrize(
    "soil",
    [
        {"IVGHU": 0, "HUPSIA": 0},
        {"IVGHU": 0, "HUPSIA": -1},
        {"IVGHU": 0, "HUPSIA": -5.0},
        {"IVGHU": 2, "HUPSIA": -0.02},  # Huyakorn curves: HUPSIA has its own meaning
        {},
    ],
)
def test_classic_curves_do_not_warn(soil):
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        _warn_if_air_entry_curves(soil)


def test_default_soil_keeps_the_classic_curves():
    simu = CATHY.__new__(CATHY)
    simu.soil = {}
    simu.version = "1.0.0"
    simu.set_SOIL_defaults()
    assert simu.soil["IVGHU"] == 0
    assert simu.soil["HUPSIA"] == 0


@pytest.mark.parametrize("ret_flux", [1.28692e-04, -1.28692e-04])  # before / from Sep 2025
def test_return_flux_is_read_with_its_sign(tmp_path, ret_flux):
    row = f"1 3.90625E-02 3.90625E-02 0.0 -1.28692E-04 1.28692E-04 {ret_flux:.5E} 0.0 9.6E-05 3.7E-08\n"
    path = tmp_path / "hgatmsf"
    path.write_text(HEADER + row * 2)
    df = read_hgatmsf(str(path))
    assert df["RET. FLUX"].iloc[0] == pytest.approx(ret_flux)
    assert df["OVL. FLUX"].iloc[0] == pytest.approx(1.28692e-04)
