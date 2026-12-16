"""A curved arrow's head must not touch a '+' (inbox 2026-12-16, M5 r5 radical bromination: fishhooks meeting
between two reactants end just past the '+', and a head on it would go unreported). Its stroke may still pass
over one (mech_basic)."""

import copy
from pathlib import Path

from chem_svg_cdxml.geometry import add, sub
from chem_svg_cdxml.geometry_checks import check_mechanism
from chem_svg_cdxml.layout import build_scheme
from chem_svg_cdxml.spec import Spec

SPEC = {"preset": "acs1996",
        "species": {"br": {"smiles": "[Br:1]"}, "isobutane": {"smiles": "[CH3:7][C:5]([H:6])([CH3:8])[CH3:9]"},
                    "hbr": {"smiles": "[H:6][Br:1]"}, "tbu": {"smiles": "[CH3:7][C:5]([CH3:8])[CH3:9]"}},
        "steps": [{"from": ["br", "isobutane"], "to": ["hbr", "tbu"], "arrows": [
            {"type": "fishhook", "from": "electron(1)", "to": "between(1,6)"},
            {"type": "fishhook", "from": "bond(5-6)", "to": "between(1,6)"},
            {"type": "fishhook", "from": "bond(5-6)", "to": "atom(5)"}]}]}


def test_head_on_a_plus_is_reported():
    lay = build_scheme(Spec.model_validate(SPEC), Path("."))
    assert not [p for p in check_mechanism(lay) if "plus" in p]  # the planner ends them past it
    lay = copy.deepcopy(lay)
    a = lay.curved[0]
    x0, y0, x1, y1 = lay.pluses[0].bbox()
    d = sub(((x0 + x1) / 2, (y0 + y1) / 2), a.tip)
    a.head = [add(p, d) for p in a.head]
    assert any(p.startswith(f"{a.group.id} head touches plus-1") for p in check_mechanism(lay))
