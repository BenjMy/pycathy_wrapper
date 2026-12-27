"""Light runs: fewer files on disk, same results (``CATHY(..., light=True)``).

Meant for machines that limit the number of files (HPC quotas). A light run

* does not write the CATHY ``.vtk`` files (``VTKF=0``);
* sends the outputs that pyCATHY never reads (`UNREAD_OUTPUTS`) to ``/dev/null``, through
  ``cathy.fnames``: they never exist on disk, not even during the run;
* keeps every file that ``CATHY.read_outputs`` can read.
"""

from __future__ import annotations

import os
import re
from pathlib import Path

#: CATHY output files that ``CATHY.read_outputs`` does not read: not written by a light run.
UNREAD_OUTPUTS = (
    "debug", "risul", "iter", "hgatmsf", "hgnansf", "hgflag", "sfflag", "velnod",
    "ckrw", "velelt", "psisurf", "satsurf", "swsurf", "nansfdir", "nansfneu",
    "hgnansfdirdet", "hgnansfneudet", "net.ris", "pondhead", "hgnudging",
    "tsnudging", "transp", "masszone", "peatdef",
)

#: written by ``CATHY.clean_project``: the sources were removed on purpose, do not download them again
CLEANED_MARKER = "cleaned_project.txt"

_NULL = "/dev/null"
_LINE = re.compile(r"^'(?P<path>[^']*)'(?P<rest>.*)$")
_TAG = re.compile(r"\s*\[light: (?P<path>[^\]]*)\]")


def parse_light_keep(light_keep) -> tuple:
    """Validated names of the files that a light run still writes (``'vtk'`` or `UNREAD_OUTPUTS`)."""
    keep = (light_keep,) if isinstance(light_keep, str) else tuple(light_keep or ())
    unknown = sorted(set(keep) - {"vtk", *UNREAD_OUTPUTS})
    if unknown:
        raise ValueError(
            f"light_keep: unknown file(s) {unknown}. Choose among "
            f"{sorted(('vtk', *UNREAD_OUTPUTS))} (the other outputs are always kept)."
        )
    return keep


def dropped_outputs(light: bool, keep=()) -> set:
    """Names of the ``output/`` files that must not be written."""
    return set(UNREAD_OUTPUTS) - set(keep) if light else set()


def _discard_supported() -> bool:
    return os.name != "nt"  # no /dev/null for the native Windows executable


def set_output_files(folder, light: bool, keep=()) -> None:
    """Point the unread outputs of ``folder/cathy.fnames`` to ``/dev/null`` (or back to their file).

    The original path is kept at the end of the line, so switching the light mode off restores
    the file. A line that the user pointed to ``/dev/null`` is left as it is.
    """
    fnames = Path(folder) / "cathy.fnames"
    if not fnames.exists():
        return
    drop = dropped_outputs(light, keep) if _discard_supported() else set()
    old = fnames.read_text()
    lines = []
    for line in old.splitlines():
        m = _LINE.match(line)
        if m:
            tag = _TAG.search(m["rest"])
            path = tag["path"] if tag else m["path"]
            rest = _TAG.sub("", m["rest"])
            if path.startswith("output/") and path[len("output/"):] in drop:
                line = f"'{_NULL}'{rest} [light: {path}]"
            else:
                line = f"'{path}'{rest}"
        lines.append(line)
    new = "\n".join(lines) + "\n"
    if new != old:
        fnames.write_text(new)


def remove_dropped_outputs(folder, light: bool, keep=()) -> None:
    """After a run, delete the unread outputs where they could not be discarded (Windows)."""
    if _discard_supported():
        return
    for name in dropped_outputs(light, keep):
        (Path(folder) / "output" / name).unlink(missing_ok=True)
