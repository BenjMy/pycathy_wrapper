"""The version of the CATHY Fortran sources downloaded for a new project."""
import inspect
import re

import pytest

from pyCATHY import cathy_tools
from pyCATHY.cathy_tools import CATHY, CATHY_SRC_COMMIT, CATHY_SRC_COMMITS


def test_sources_are_pinned_to_commits():
    assert all(re.fullmatch(r"[0-9a-f]{40}", c) for c in CATHY_SRC_COMMITS.values())
    assert len(set(CATHY_SRC_COMMITS.values())) == len(CATHY_SRC_COMMITS)


def test_default_version():
    default = inspect.signature(CATHY.__init__).parameters["version"].default
    assert CATHY_SRC_COMMITS[default] == CATHY_SRC_COMMIT


@pytest.mark.parametrize("version", list(CATHY_SRC_COMMITS))
def test_version_selects_the_commit(tmp_path, monkeypatch, version):
    """No download: a fake clone records the commit and creates the expected folders."""
    asked = []

    def fake_clone(dest, commit=None, **kwargs):
        asked.append(commit)
        for sub in ("src", "runs/weilletal/prepro", "runs/weilletal/input"):
            (tmp_path / "prj" / "tmp_src" / sub).mkdir(parents=True)
        (tmp_path / "prj" / "tmp_src" / "runs" / "weilletal" / "readme.txt").write_text("")

    monkeypatch.setattr(cathy_tools, "_clone_cathy_src", fake_clone)
    CATHY(dirName=str(tmp_path), prj_name="prj", version=version, verbose=False)
    assert asked == [CATHY_SRC_COMMITS[version]]
    assert (tmp_path / "prj" / "src").is_dir()
