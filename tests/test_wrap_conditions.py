"""Conditions wider than the row wrap (style-spec.md Open 13, user decision 2026-12-01; layout._wrapped,
layout._condition_limits, richtext.break_points / wrap)."""

from __future__ import annotations

import copy
from pathlib import Path

import pytest
from lxml import etree

from chem_svg_cdxml import richtext
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.geometry_checks import check_scheme
from chem_svg_cdxml.layout import RowPlacer, _blocks, build_scheme
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import load_spec
from chem_svg_cdxml.svg_writer import to_svg

LONG = ("PhB(OH)2, Pd(PPh3)4 (5 mol %), K2CO3, Cs2CO3, *n*-Bu4NBr, 1,4-dioxane/H2O (4:1), toluene, EtOH, "
        "90 °C, 12 h, then HCl, then NaHCO3, then MgSO4, then filtration")


def _spec(tmp_path: Path, body: str, preset: str = "acs1996", width: float | None = None) -> Path:
    p = tmp_path / "s.yaml"
    head = f"preset: {preset}\n" + (f"layout: {{width: {width}}}\n" if width else "")
    p.write_text(head + body)
    return p


SUZUKI = """species:
  a: {{smiles: "c1ccccc1Br"}}
  b: {{smiles: "c1ccccc1-c1ccccc1"}}
steps:
  - {{from: a, to: b, above: "{above}", below: "{below}"}}
"""


def _breaks(s: str) -> list[str]:
    """The text after each break point."""
    return [s[i + 1:] for i, _ in richtext.break_points(s)]


def test_break_points_strong_after_comma_and_semicolon():
    bps = richtext.break_points("K2CO3, DMF; then H2O")
    assert [(s[:3], strong) for s, (_, strong) in zip(_breaks("K2CO3, DMF; then H2O"), bps)] == [
        ("DMF", True), ("the", True), ("H2O", False)]


@pytest.mark.parametrize("text, never", [
    ("90 °C, 12 h", ["°C", "h"]),                 # a line never starts with punctuation; a number keeps its unit
    ("Pd(PPh3)4 (5 mol %), DMF", ["(5", "mol", "%)"]),  # nor inside parentheses
    ("*in vacuo* then heat", ["vacuo*"]),          # nor inside an italic run
    ("H2O (4:1)", ["(4:1)"]),
    ("a\\ b c", ["b c"]),                           # an escaped space holds
])
def test_break_points_never(text, never):
    after = _breaks(text)
    for bad in never:
        assert not any(a.startswith(bad) for a in after), (text, after)


def test_wrap_keeps_a_line_that_fits_and_balances_one_that_does_not():
    preset = load_preset("acs1996")

    def need(t, first):
        return richtext.layout_line(t, 0, 0, 10, preset).advance

    assert richtext.wrap("THF, 0 °C", need, 1000) == ["THF, 0 °C"]
    full = need(LONG, True)
    lines = richtext.wrap(LONG, need, 0.6 * full)
    assert len(lines) == 2
    assert " ".join(lines) == LONG
    widths = [need(t, k == 0) for k, t in enumerate(lines)]
    assert max(widths) <= 0.6 * full
    assert max(widths) - min(widths) < 0.2 * full  # balanced, not greedy (greedy: 0.6 / 0.4)
    assert all(ln.endswith(",") for ln in lines[:-1])  # strong breaks were enough


@pytest.mark.parametrize("preset", ["acs1996", "acs1996_x0.8", "acs1996_x0.6"])
def test_long_conditions_wrap_to_the_row_width(tmp_path, preset):
    path = _spec(tmp_path, SUZUKI.format(above=LONG + ", " + LONG, below="THF, −78 °C"), preset)
    spec = load_spec(path)
    lay = build_scheme(spec, path.parent)
    width = load_preset(preset).scheme.wrap_width
    assert check_scheme(lay) == []
    st = lay.steps[0]
    assert len(st.above) >= 2 and len(st.below) == 1
    b = lay.root.ink_bbox()
    assert b[2] - b[0] <= width + 1.0
    units = RowPlacer(spec, copy.deepcopy(lay), set(), None, None).place()
    assert any(b[-1].x1 - (b[0].x0 + b[0].lead) > width for b in _blocks(units))  # unwrapped, too wide
    assert len({sl.row for sl in lay.steps}) == 1  # one step: it wrapped to stay beside its reactants
    for ln in st.above:  # whole formulas: Pd(PPh3)4 is never split
        assert ln.text.count("(") == ln.text.count(")")


def test_unbreakable_piece_names_the_step_and_the_width(tmp_path):
    body = SUZUKI.format(above="PhB(OH)2, bis(triphenylphosphine)palladium(II)dichloride", below="THF")
    with pytest.raises(ValueError, match=r"step 1: its conditions can't wrap narrower than "
                                         r"'bis\(triphenylphosphine\)palladium\(II\)dichloride'.*layout.width (\d+\.\d) pt") as e:
        build_scheme(load_spec(path := _spec(tmp_path, body, width=200)), path.parent)
    need = float(str(e.value).split("layout.width ")[1].split(" pt")[0])
    path = _spec(tmp_path, body, width=need + 0.1)
    lay = build_scheme(load_spec(path), path.parent)
    assert [ln.text for ln in lay.steps[0].above] == ["PhB(OH)2,", "bis(triphenylphosphine)palladium(II)dichloride"]


def test_wrapped_stage_hangs_at_its_text(tmp_path):
    body = """species:
  a: {smiles: "Ic1ccccc1"}
  b: {smiles: "OB(O)c1ccccc1"}
steps:
  - {from: a, to: b, stages: ["*n*-BuLi, THF, −78 °C, 30 min, then warm to 0 °C over 1 h, then recool to −78 °C", "H3O+"]}
"""
    path = _spec(tmp_path, body, width=300)
    lay = build_scheme(load_spec(path), path.parent)
    preset = lay.preset
    st = lay.steps[0]
    assert len(st.above) >= 2 and st.above[0].text.startswith("1. ") and st.above[1].hang is not None
    prefix = richtext.layout_line("1. ", 0, 0, preset.text.caption_size, preset).advance
    for ln in st.above[1:]:
        assert ln.x0 == pytest.approx(st.above[0].x0 + prefix, abs=1e-6)
    assert check_scheme(lay) == []


def test_equilibrium_and_mechanism_over_arrow_wrap(tmp_path):
    body = """species:
  cyanide:     {smiles: "[C-:1]#[N:2]", show_carbons: terminal, orientation: {flip_h: true}}
  acetone:     {smiles: "[CH3:3][C:4](=[O:5])[CH3:6]"}
  alkoxide:    {smiles: "[N:2]#[C:1][C:4]([CH3:3])([O-:5])[CH3:6]"}
  water:       {smiles: "[H:7][O:8][H]", orientation: {rotate: 180}}
  cyanohydrin: {smiles: "[N:2]#[C:1][C:4]([CH3:3])([O:5][H:7])[CH3:6]"}
  hydroxide:   {smiles: "[O-:8][H]"}
steps:
  - from: [cyanide, acetone]
    to: alkoxide
    arrow_type: equilibrium
    above: "KCN (1.5 equiv), 18-crown-6 (10 mol %), CH2Cl2, 0 °C, 2 h, then warm slowly to room temperature over 6 h"
    arrows:
      - {from: "lp(1)", to: "between(1,4)"}
      - {from: "bond(4=5)", to: "atom(5)"}
  - from: [alkoxide, water]
    to: [cyanohydrin, hydroxide]
    omit: [hydroxide]
    above: "aqueous workup at 0 °C, pH 7 phosphate buffer, then extraction with Et2O and drying over MgSO4"
    arrows:
      - {from: "lp(5)", to: "between(5,7)"}
      - {from: "bond(7-8)", to: "atom(8)"}
"""
    path = _spec(tmp_path, body, width=300)
    lay = build_scheme(load_spec(path), path.parent)
    assert check_scheme(lay) == []
    eq, mech = lay.steps
    assert eq.kind == "equilibrium" and len(eq.above) >= 2
    assert len(mech.above) >= 2 and mech.over == ["water"]
    water = lay.species["water"].group.ink_bbox()
    assert water[3] < min(ln.ink()[1] for ln in mech.above)  # the reactant over the arrow sits above its conditions
    b = lay.root.ink_bbox()
    assert b[2] - b[0] <= 300 + 1.0


def test_cdxml_carries_the_line_breaks(tmp_path):
    below = "then aqueous workup and column chromatography on silica gel and recrystallization from hexanes"
    path = _spec(tmp_path, SUZUKI.format(above="Pd(PPh3)4", below=below), width=260)
    lay = build_scheme(load_spec(path), path.parent)
    lines = [ln.text for ln in lay.steps[0].below]
    assert len(lines) >= 2 and " ".join(lines) == below
    root = etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode(), etree.XMLParser(load_dtd=False, no_network=True))
    caps = {"".join(s.text for s in t.iter("s")): t for t in root.iter("t")}
    t = caps["\n".join(lines)]  # one centered caption, a newline at each break, as a stacked caption
    assert t.get("Justification") == "Center"
    ends, n = [], 0
    for k, ln in enumerate(lines):
        n += len(ln.encode()) + (k < len(lines) - 1)
        ends.append(str(n))
    assert t.get("LineStarts") == " ".join(ends)


def test_svg_keeps_a_run_that_starts_with_a_space(tmp_path):
    path = _spec(tmp_path, SUZUKI.format(above="Pd(PPh3)4 (5 mol %)", below="THF"))
    lay = build_scheme(load_spec(path), path.parent)
    svg = to_svg(lay.root)[0]
    assert 'xml:space="preserve" fill="#000"> (5 mol %)</text>' in svg
