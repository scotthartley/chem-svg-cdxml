"""A two-letter label on a bond that is vertical up to layout noise keeps its first glyph on the
atom (the §2 tie rule: right on a tie). A rotated RDKit layout leaves ~0.002 of x on a vertical
C–Nu bond (rotate -120, flip_h), which at the old h_side tie (1e-3) right-justified Nu onto its
last glyph, 3.6 pt off the bond (inbox 2026-12-05)."""

from __future__ import annotations

import re
from pathlib import Path

import yaml
from cdxml_helpers import exported
from lxml import etree

from chem_svg_cdxml import fontmetrics
from chem_svg_cdxml.figure import render_spec
from chem_svg_cdxml.svg_writer import to_svg

SPEC = {
    "preset": "acs1996",
    "species": {"prod": {"smiles": "[Cl:9][CH:2]([O-:3])c1ccccc1",
                         "orientation": {"rotate": -120, "flip_h": True}, "align": False}},
    "labels": {9: "Nu"},
}
NS = "{http://www.w3.org/2000/svg}"


def _spec(tmp_path: Path) -> Path:
    path = tmp_path / "nu_vertical.yaml"
    path.write_text(yaml.safe_dump(SPEC))
    return path


def test_nu_first_glyph_centered_on_a_near_vertical_bond(tmp_path):
    root = etree.fromstring(to_svg(render_spec(_spec(tmp_path)))[0].encode())
    nu = next(t for t in root.iter(f"{NS}text") if t.text == "Nu")
    size = float(nu.get("font-size"))
    verticals = []
    for p in root.iter(f"{NS}path"):
        m = re.fullmatch(r"M([\d.]+) ([\d.]+) L([\d.]+) ([\d.]+)", p.get("d"))
        if m and abs(float(m[1]) - float(m[3])) < 0.1 and float(m[2]) < 15:
            verticals.append((float(m[1]) + float(m[3])) / 2)
    assert len(verticals) == 1  # the C–Nu bond, below the label
    face = fontmetrics.load_face("Regular")
    n_center = float(nu.get("x")) + face.advance("N", size) / 2
    assert abs(n_center - verticals[0]) < 0.1


def test_nu_exports_left_justified(tmp_path):
    root = etree.fromstring(exported(str(_spec(tmp_path))).encode())
    node = next(n for n in root.iter("n") if n.get("GenericNickname") == "Nu")
    assert node.find("t").get("LabelJustification") != "Right"
