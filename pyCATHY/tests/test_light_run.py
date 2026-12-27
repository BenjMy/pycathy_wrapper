"""Light runs (``CATHY(..., light=True)``): fewer files, same results."""
import os
import re
import shutil
from pathlib import Path

import numpy as np
import pytest

from pyCATHY import cathy_tools, light
from pyCATHY.meshtools import add_attribute_2mesh

FNAMES = """'.'
'input/parm'                        unit IIN1
'output/risul'                      unit IOUT2
'output/psi'                        unit IOUT11
'output/velelt'                     unit IOUT15
'/dev/null'                         unit IOUT14
"""
linux_only = pytest.mark.skipif(os.name == "nt", reason="no /dev/null on Windows")


def _paths(folder):
    return [ln.split("'")[1] for ln in (folder / "cathy.fnames").read_text().splitlines()]


@linux_only
def test_unread_outputs_are_discarded_and_restored(tmp_path):
    (tmp_path / "cathy.fnames").write_text(FNAMES)
    light.set_output_files(tmp_path, True, ("risul",))
    once = (tmp_path / "cathy.fnames").read_text()
    assert _paths(tmp_path) == [".", "input/parm", "output/risul", "output/psi", "/dev/null", "/dev/null"]
    light.set_output_files(tmp_path, True, ("risul",))
    assert (tmp_path / "cathy.fnames").read_text() == once
    # back to a normal run: the line the user had discarded stays as it was
    light.set_output_files(tmp_path, False)
    assert (tmp_path / "cathy.fnames").read_text() == FNAMES


def test_light_keep_is_validated():
    assert light.parse_light_keep("vtk") == ("vtk",)
    with pytest.raises(ValueError, match="rissul"):
        light.parse_light_keep(["rissul"])


def test_every_file_of_read_outputs_is_kept():
    import inspect

    source = inspect.getsource(cathy_tools.CATHY.read_outputs)
    readable = set(re.findall(r'filename == "([^"]+)"', source))
    assert {"psi", "sw", "recharge"} <= readable
    assert not readable & set(light.UNREAD_OUTPUTS)


def test_mesh_is_written_only_when_asked(tmp_path):
    pv = pytest.importorskip("pyvista")
    data = np.arange(8.0)
    for save in (True, False):
        mesh, name = add_attribute_2mesh(
            data, pv.ImageData(dimensions=(2, 2, 2)), f"ER{save}", saveMesh=save, path=f"{tmp_path}/"
        )
        assert np.array_equal(mesh[name], data)
        assert (tmp_path / f"ER{save}.vtk").exists() is save


# ---- with the real CATHY executable (sources from GitHub, gfortran)
def _run(folder, **kwargs):
    simu = cathy_tools.CATHY(dirName=str(folder), prj_name="prj", verbose=False, **kwargs)
    simu.run_preprocessor()
    simu.update_parm(TIMPRTi=[600, 1200], VTKF=2)
    simu.run_processor(IPRT1=2, DTMIN=1e-2, DTMAX=1e2, DELTAT=5, TRAFLAG=0)
    return simu


@pytest.fixture(scope="module")
def runs(tmp_path_factory):
    if shutil.which("gfortran") is None:
        pytest.skip("needs gfortran")
    cwd = os.getcwd()
    try:
        yield {
            name: _run(tmp_path_factory.mktemp(name), **kw)
            for name, kw in {"normal": {}, "light": {"light": True}}.items()
        }
    finally:
        os.chdir(cwd)


def _root(simu):
    return Path(simu.workdir) / simu.project_name


def test_light_run_gives_the_same_results(runs):
    normal, small = _root(runs["normal"]), _root(runs["light"])
    for name in ("psi", "sw", "hgraph", "mbeconv", "recharge", "wtdepth", "hgsfdet", "cumflowvol", "vp"):
        reference = (normal / "output" / name).read_bytes()
        assert reference and (small / "output" / name).read_bytes() == reference, name
    assert (small / "fort.777").read_bytes() == (normal / "fort.777").read_bytes()


def test_light_run_writes_few_files(runs):
    normal, small = _root(runs["normal"]), _root(runs["light"])
    assert list((normal / "vtk").iterdir()) and not list((small / "vtk").iterdir())
    written = {p.name for p in (small / "output").iterdir()}
    assert not written & set(light.UNREAD_OUTPUTS)
    assert set(light.UNREAD_OUTPUTS) <= {p.name for p in (normal / "output").iterdir()}
    assert not list((small / "src").glob("*.o"))


def test_clean_project_keeps_the_results_readable(runs):
    simu = runs["light"]
    psi = simu.read_outputs("psi")
    simu.clean_project()
    root = _root(simu)
    assert sum(len(files) for _, _, files in os.walk(root)) < 80
    # a new object neither downloads the sources again nor loses the results
    again = cathy_tools.CATHY(dirName=simu.workdir, prj_name="prj", verbose=False, light=True)
    assert os.listdir(root / "src") == ["CATHY.H"]
    assert again.read_outputs("psi").equals(psi)
    with pytest.raises(RuntimeError, match="clean_project"):
        again.run_processor(IPRT1=2)
    # the executable can still be run as it is
    again.run_processor(recompile=False, IPRT1=2)
    assert again.read_outputs("psi").equals(psi)
