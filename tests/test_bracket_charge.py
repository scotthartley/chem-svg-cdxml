"""Bracketed ions (spec bracket, style-spec.md §20): [ structure ] with the overall charge at the ']'
top right, placed where a transition state's ‡ goes; the atoms' own charges hidden unless asked for."""

from pathlib import Path

import pytest
from lxml import etree

import measure_refs as mr
from cdxml_helpers import DTD_PATH, PARSER, _check_structure
from chem_svg_cdxml.decorations import DAGGER
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec
from chem_svg_cdxml.species import molecules
from validate import validate

CHARGE = mr.REPO / "examples/m1/m1_bracket_charge_x1.0.yaml"
LEWIS = mr.REPO / "examples/m1/m1_bracket_lewis_x1.0.yaml"
SCHEME = mr.REPO / "examples/m2/m2_bracket_x1.0.yaml"
P = load_preset("acs1996")


def _mol(species: dict, **spec):
    s = Spec.model_validate({"species": {"x": species}, **spec})
    (m,) = molecules(s, Path("."))
    return m


def _drawn(species: dict, **spec):
    m = _mol(species, **spec)
    d = Drawer(m, P)
    return m, d, d.drawing("x")


def _group(g, suffix):
    return next((c for c in g.children if c.id.endswith(suffix)), None)


@pytest.mark.parametrize("path", [CHARGE, LEWIS, SCHEME], ids=["charge", "lewis", "scheme"])
def test_examples_validate(path):
    assert validate(path) == []


def test_spec_forms():
    assert _mol({"smiles": "[NH4+]", "bracket": True}).bracket
    assert not _mol({"smiles": "[NH4+]", "bracket": False}).bracket
    assert _mol({"smiles": "[O-]S(=O)(=O)[O-]", "bracket": {"charge": -2}}).bracket_charge == "2−"
    with pytest.raises(ValueError, match="bracket can't be combined with salt"):
        _mol({"smiles": "CN", "salt": "HCl", "bracket": True})
    with pytest.raises(ValueError, match="bracket.charge"):
        _mol({"smiles": "CN", "bracket": {"charge": "2"}})


def test_brackets_enclose_the_ink():
    m, d, dr = _drawn({"smiles": "[O-]S(=O)(=O)[O-]", "bracket": True})
    inner = [c for c in dr.group.children if not c.id.endswith("-bracket")]
    x0, y0, x1, y1 = type(dr.group)("ink", inner).ink_bbox()
    t = dr.marks
    assert t.x[0] == pytest.approx(x0 - P.bracket.gap_x) and t.x[1] == pytest.approx(x1 + P.bracket.gap_x)
    assert t.top == pytest.approx(y0 - P.bracket.gap_above) and t.bottom == pytest.approx(y1 + P.bracket.gap_below)
    assert t.dagger is None
    assert _group(dr.group, "-bracket") is not None and _group(dr.group, "-ts") is None


@pytest.mark.parametrize("smiles, text", [("[O-]S(=O)(=O)[O-]", "2−"), ("[cH-]1cccc1", "−"), ("[NH4+]", "+")])
def test_charge_sits_where_the_dagger_would(smiles, text):
    """The sign's ink left edge on the ‡'s, their ink vertical centers equal (placement default)."""
    m, d, dr = _drawn({"smiles": smiles, "bracket": True})
    assert m.bracket_charge == text
    t = dr.marks
    pol = P.polymer
    ox, oy = t.x[1] + pol.label_dx, t.top + pol.label_drop
    ink = d.face.text_ink_bounds(DAGGER, pol.label_size)
    hw, hh = t.charge.half_size()
    assert t.charge_center[0] - hw == pytest.approx(ox + ink[0])
    assert t.charge_center[1] == pytest.approx(oy - (ink[1] + ink[3]) / 2)
    leaves = [leaf for leaf in dr.group.leaves() if getattr(leaf, "source", "") == "bracket-charge"]
    assert leaves
    if text == "2−":
        assert [leaf.text for leaf in leaves if hasattr(leaf, "text")] == ["2"]
        assert all(leaf.size == pytest.approx(P.charge.digit_scale * P.text.label_size)
                   for leaf in leaves if hasattr(leaf, "text"))
    assert t.charge_center[0] - hw > t.x[1]  # clear of the ']' bar


def test_override_and_neutral():
    m, d, dr = _drawn({"smiles": "N->[Cu](<-N)(<-N)<-N", "bracket": {"charge": "2+"}})
    assert m.bracket_charge == "2+" and dr.marks.charge.digits == "2"
    m, d, dr = _drawn({"smiles": "N->[Cu](<-N)(<-N)<-N", "bracket": True})
    assert m.bracket_charge is None and dr.marks.charge is None
    assert not [leaf for leaf in dr.group.leaves() if getattr(leaf, "source", "") == "bracket-charge"]
    assert len(dr.marks.x) == 2  # brackets still drawn


def test_atom_charges_hidden_unless_asked():
    nitrate = "[O-][N+](=O)[O-]"
    _, d, dr = _drawn({"smiles": nitrate, "bracket": True})
    assert _group(dr.group, "-charges") is None
    assert all(d.charge_sign(i) is None for i in range(3))
    _, d, dr = _drawn({"smiles": nitrate, "bracket": {"atom_charges": True}})
    assert len([i for i in range(4) if d.charge_sign(i) is not None]) == 3
    # an explicit charge_labels text is drawn even inside the bracket
    _, d, dr = _drawn({"smiles": "[NH3:1]->[Fe+2:2]", "charge_labels": {2: "+3"}, "bracket": True})
    assert [d.charge_sign(i).digits for i in range(2) if d.charge_sign(i) is not None] == ["3"]


def test_circled_plus_one():
    _, d, dr = _drawn({"smiles": "[CH+]1C=CC=CC=C1", "bracket": True, "circled_charges": True})
    assert dr.marks.charge.circled
    assert any(type(leaf).__name__ == "Circle" and leaf.source == "bracket-charge" for leaf in dr.group.leaves())
    _, d, dr = _drawn({"smiles": "[O-]S(=O)(=O)[O-]", "bracket": True, "circled_charges": True})
    assert not dr.marks.charge.circled  # digits: never circled


def test_lewis_structures():
    _, d, dr = _drawn({"smiles": "[NH4+]", "lewis": True, "bracket": True})
    assert dr.marks.charge is not None and _group(dr.group, "-charges") is None
    _, d, dr = _drawn({"smiles": "[O-][N+](=O)[O-]", "lewis": True, "bracket": {"atom_charges": True}})
    assert dr.marks.charge.sign == -1 and _group(dr.group, "-charges") is not None


def _root(path):
    return etree.fromstring(spec_cdxml(path, warn=lambda m: None).encode(), PARSER)


def test_cdxml_brackets_and_charge_text():
    root = _root(LEWIS)
    page = root.find("page")
    assert len(list(root.iter("bracketedgroup"))) == 3
    assert len([g for g in root.iter("graphic") if g.get("GraphicType") == "Bracket"]) == 6
    texts = {"".join(s.text for s in t.iter("s")): t for t in page.findall("t")}
    assert {"+", "−"} <= set(texts)
    assert all(texts[k].get("InterpretChemically") == "no" for k in ("+", "−"))
    # ammonium's N and hydroxide's O hide their charges: only nitrate's three signs are Symbols
    syms = [g for g in root.iter("graphic") if g.get("GraphicType") == "Symbol"
            and g.get("SymbolType") in ("Plus", "Minus", "CirclePlus", "CircleMinus")]
    assert len(syms) == 3
    # the nodes keep the SMILES charges
    assert sorted(n.get("Charge") for n in root.iter("n") if n.get("Charge")) == ["-1", "-1", "-1", "1", "1"]


def test_cdxml_circled_is_a_free_symbol():
    root = _root(CHARGE)
    circled = [g for g in root.find("page").findall("graphic") if g.get("SymbolType") == "CirclePlus"]
    assert len(circled) == 1 and circled[0].find("represent") is None
    texts = ["".join(s.text for s in t.iter("s")) for t in root.find("page").findall("t")]
    assert {"2−", "−", "2+"} <= set(texts)


@pytest.mark.skipif(not DTD_PATH.exists(), reason="CDXML.dtd (reference_renders/cdxml/) is local only")
@pytest.mark.parametrize("path", [CHARGE, LEWIS, SCHEME], ids=["charge", "lewis", "scheme"])
def test_cdxml_passes_the_dtd(path):
    _check_structure(spec_cdxml(path, warn=lambda m: None))


@pytest.mark.parametrize("example, names", [("examples/m3/m3_sn2_x1.0.yaml", ["hydroxide", "bromide"]),
                                            ("examples/m6/m6_enamine_cycle_x1.0.yaml", ["iminium"])],
                         ids=["mechanism", "cycle"])
def test_mechanism_and_cycle(tmp_path, example, names):
    """feature-matrix.md: bracketed ions in a mechanism step (SN2's HO⁻ and Br⁻, curved arrows
    still checked) and on a cycle species (the enamine cycle's iminium); both validate and export."""
    import yaml

    from chem_svg_cdxml import build_figure, to_svg

    data = yaml.safe_load((mr.REPO / example).read_text())
    for n in names:
        data["species"][n]["bracket"] = True
    p = tmp_path / "t.yaml"
    p.write_text(yaml.safe_dump(data, allow_unicode=True))
    assert validate(p) == []
    f = build_figure(p)
    svg, off = to_svg(f.root)
    assert svg.count("-bracket") >= len(names)
    cdx = etree.fromstring(f.cdxml(off).encode())
    assert len(cdx.xpath("//bracketedgroup")) == len(names)
