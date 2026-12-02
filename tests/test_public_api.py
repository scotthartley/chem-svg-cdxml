"""The public Python API for 1.x (references/extending.md, "Scripts"; docs/release-1.0.md A7)."""

from __future__ import annotations

import importlib
import re
import subprocess
import sys
from pathlib import Path

import pytest

import chem_svg_cdxml
from chem_svg_cdxml.fontmetrics import FALLBACK_FILES

REPO = Path(__file__).resolve().parents[1]
PUBLIC = {"build_figure", "Figure", "to_svg", "rasterize", "load_spec"}
HOMES = {"build_figure": "figure", "Figure": "figure", "to_svg": "svg_writer",
         "rasterize": "preview", "load_spec": "spec"}


def test_all_is_the_agreed_set():
    assert set(chem_svg_cdxml.__all__) == PUBLIC
    assert len(chem_svg_cdxml.__all__) == len(PUBLIC)


@pytest.mark.parametrize("name", sorted(PUBLIC))
def test_importable_from_top_level(name):
    obj = getattr(chem_svg_cdxml, name)
    assert obj is getattr(importlib.import_module(f"chem_svg_cdxml.{HOMES[name]}"), name)
    ns: dict = {}
    exec(f"from chem_svg_cdxml import {name}", ns)
    assert ns[name] is obj


def test_star_import_and_unknown_name():
    ns: dict = {}
    exec("from chem_svg_cdxml import *", ns)
    assert PUBLIC <= set(ns)
    with pytest.raises(AttributeError):
        chem_svg_cdxml.no_such_name  # noqa: B018


def test_package_import_stays_light():
    """Importing the package (or a light submodule) doesn't load the layout (lazy __getattr__)."""
    code = ("import sys, chem_svg_cdxml, chem_svg_cdxml.fontmetrics; "
            "print('chem_svg_cdxml.figure' in sys.modules, 'rdkit' in sys.modules)")
    out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, check=True)
    assert out.stdout.split() == ["False", "False"]


def _recipe() -> str:
    text = (REPO / "references" / "extending.md").read_text()
    blocks = re.findall(r"```python\n(.*?)```", text, re.S)
    (block,) = [b for b in blocks if "build_figure" in b]
    return block


def test_extending_recipe_end_to_end(tmp_path, monkeypatch):
    code = _recipe()
    assert "from chem_svg_cdxml import" in code
    fonts = all(p.exists() for p in FALLBACK_FILES.values())
    if not fonts:  # no font files: run the recipe without its PNG step
        code = "\n".join(line for line in code.splitlines() if "rasterize(" not in line)
    figures = tmp_path / "figures"
    figures.mkdir()
    (figures / "small.yaml").write_text(
        "preset: acs1996\nspecies:\n  ethanol: {smiles: CCO}\n  acetate: {smiles: 'CC(=O)[O-]'}\n")
    monkeypatch.chdir(tmp_path)
    exec(compile(code, "extending.md", "exec"), {"__name__": "recipe"})
    svg = (figures / "small.svg").read_text()
    cdxml = (figures / "small.cdxml").read_text()
    assert "<svg" in svg and "</svg>" in svg
    assert "<CDXML" in cdxml and "<fragment" in cdxml
    if fonts:
        assert (figures / "small.png").read_bytes().startswith(b"\x89PNG")
