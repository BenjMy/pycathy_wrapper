"""The API pages (doc/content/api/*.rst) list objects that exist, and their snippets are valid Python."""

import ast
import importlib
import textwrap
from pathlib import Path

import pytest

API = Path(__file__).resolve().parents[2] / "doc" / "content" / "api"
PAGES = sorted(API.glob("*.rst"))

if not PAGES:
    pytest.skip("documentation sources not available", allow_module_level=True)


def _blocks(text, directive):
    """Indented content of every ``.. directive::``, options removed, with the current module."""
    module, block, blocks = None, None, []
    for line in text.splitlines() + ["end"]:
        if block is not None:
            if not line.strip() or line.startswith("   "):
                block.append(line)
                continue
            blocks.append((module, textwrap.dedent("\n".join(block))))
            block = None
        if line.startswith(".. currentmodule::"):
            module = line.split("::")[1].strip()
        elif line.startswith(f".. {directive}::"):
            block = []
    return blocks


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.stem)
def test_listed_objects_exist(page):
    missing = []
    for module, block in _blocks(page.read_text(encoding="utf-8"), "autosummary"):
        for name in block.split("\n"):
            if not name.strip() or name.startswith(":"):
                continue
            obj = importlib.import_module(module)
            for part in name.strip().split("."):
                obj = getattr(obj, part, None)
            if obj is None:
                missing.append(f"{module}.{name.strip()}")
    assert not missing


@pytest.mark.parametrize("page", PAGES, ids=lambda p: p.stem)
def test_snippets_are_valid_python(page):
    for _, block in _blocks(page.read_text(encoding="utf-8"), "code-block"):
        ast.parse(block)
