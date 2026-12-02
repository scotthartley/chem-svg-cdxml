"""Highlighting (spec highlight:, a curved arrow's color:; style-spec.md §18, highlight_x1.0):
coloured atoms (label, H's, charge, dots), bonds (every line) and curved arrows, in the SVG and
as ChemDraw's color indices in the CDXML."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from lxml import etree
from pydantic import ValidationError
from validate import validate

from chem_svg_cdxml import colors
from cdxml_helpers import needs_refs
from chem_svg_cdxml.figure import build_figure, spec_cdxml
from chem_svg_cdxml.scene import Circle, Polygon, Polyline, TextRun
from chem_svg_cdxml.spec import Spec
from chem_svg_cdxml.svg_writer import to_svg

ROOT = Path(__file__).resolve().parents[1]
VERM, BLUE = colors.PALETTE["vermillion"], colors.PALETTE["blue"]


def write(tmp_path: Path, data: dict, name: str = "t") -> Path:
    p = tmp_path / f"{name}.yaml"
    p.write_text(yaml.safe_dump({"preset": "acs1996", **data}, allow_unicode=True))
    return p


def figure(tmp_path: Path, data: dict):
    f = build_figure(write(tmp_path, data))
    svg, off = to_svg(f.root)
    return f, svg, etree.fromstring(f.cdxml(off).encode())


def leaves(f, prefix: str):
    return [x for x in f.root.leaves() if x.source == prefix]


def inks(f) -> set:
    return {x.color for x in f.root.leaves()}


# ------------------------------------------------------------------ schema

def test_colour_names_hex_and_default():
    assert colors.parse("vermillion") == VERM
    assert colors.parse("Sky Blue") == colors.PALETTE["sky_blue"]
    assert colors.parse("#d55e00") == "#D55E00"
    assert colors.parse("red") == "#FF0000" and colors.parse("Forest Green") == "#228B22"  # CSS names too
    assert colors.parse("blue") == colors.PALETTE["blue"]  # the palette's name wins over CSS blue
    sp = Spec.model_validate({"species": {"a": {"smiles": "[OH:1]C", "highlight": {"atoms": [1]}}}})
    assert sp.species["a"].highlight[0].color == VERM  # the default


@pytest.mark.parametrize("bad, msg", [
    ({"atoms": [1], "color": "vermilion"}, "did you mean vermillion"),
    ({"atoms": [1], "color": None}, "must be quoted"),
    ({"atoms": [1], "color": "#12345"}, "unknown colour"),
    ({"bonds": ["1=2"]}, "must look like '1-2'"),
    ({}, "give atoms"),
    ([{"atoms": [1]}, {"atoms": [1], "color": "blue"}], "atom 1 has two colours"),
])
def test_bad_highlight_is_a_schema_error(bad, msg):
    with pytest.raises(ValidationError, match=msg):
        Spec.model_validate({"species": {"a": {"smiles": "[OH:1][CH3:2]", "highlight": bad}}})


def test_curved_arrow_colour_is_checked():
    with pytest.raises(ValidationError, match="unknown colour 'redish'"):
        Spec.model_validate({"species": {"a": {"smiles": "[OH-:1]"}, "b": {"smiles": "[CH3:2][Br:3]"},
                                         "c": {"smiles": "[OH:1][CH3:2]"}, "d": {"smiles": "[Br-:3]"}},
                             "steps": [{"from": ["a", "b"], "to": ["c", "d"], "arrows": [
                                 {"from": "lp(1)", "to": "between(1,2)", "color": "redish"},
                                 {"from": "bond(2-3)", "to": "atom(3)"}]}]})


@pytest.mark.parametrize("hl, msg", [
    ({"species": {"atoms": [9]}}, "species a: highlight: atom 9: no drawn atom has that map number"),
    ({"species": {"bonds": ["1-3"]}}, "species a: highlight: bond 1-3: atoms 1 and 3 are not bonded"),
    ({"spec": {"atoms": [9]}}, "highlight: atom 9: no species has that map number"),
    ({"spec": {"bonds": ["1-3"]}}, "highlight: bond 1-3: no species has a bond between atoms 1 and 3"),
])
def test_unknown_maps_and_bonds(tmp_path, hl, msg):
    sp = {"smiles": "[OH:1][CH2:2][CH3:3]"}
    data = {"species": {"a": {**sp, "highlight": hl["species"]} if "species" in hl else sp}}
    if "spec" in hl:
        data["highlight"] = hl["spec"]
    assert any(msg in p for p in validate(write(tmp_path, data))), validate(write(tmp_path, data))


def test_atom_inside_an_abbreviation_is_refused(tmp_path):
    data = {"species": {"a": {"smiles": "[O:1]([CH3:2])c1ccccc1", "abbreviate": ["OMe"], "highlight": {"atoms": [2]}}}}
    assert any("inside an abbreviation" in p for p in validate(write(tmp_path, data)))


# ------------------------------------------------------------------ drawing

def test_whole_atom_and_whole_bond(tmp_path):
    """highlight_x1.0's species: the O- with its sign and lone pairs, the OH with its H, a double
    bond's two lines, a wedge; uncoloured parts stay black."""
    f, svg, cdx = figure(tmp_path, yaml.safe_load((ROOT / "examples/m1/m1_highlight_x1.0.yaml").read_text()))
    mol = f.placed[0].mol
    by_map = {a.map: a.idx for a in mol.atoms}
    o_minus, oh = (mol.atoms[by_map[m]].id for m in (1, 14))
    assert {x.color for x in leaves(f, f"atom:{o_minus}")} == {BLUE}
    assert any(isinstance(x, Circle) for x in leaves(f, f"atom:{o_minus}"))  # lone pairs
    oh_runs = [x for x in leaves(f, f"atom:{oh}") if isinstance(x, TextRun)]
    assert "H" in "".join(r.text for r in oh_runs) and {r.color for r in oh_runs} == {VERM}
    bonds = {b.id: b for b in mol.bonds}
    co = next(b for b in mol.bonds if {mol.atoms[b.a].map, mol.atoms[b.b].map} == {10, 11})
    wedge = next(b for b in mol.bonds if b.stereo)
    for b, kinds in ((co, Polyline), (wedge, Polygon)):
        own = [x for x in f.root.leaves() if x.source == f"bond:{b.id}"]
        assert own and {x.color for x in own} == {VERM} and any(isinstance(x, kinds) for x in own)
    assert sum(isinstance(x, Polyline) and x.source == f"bond:{co.id}" for x in f.root.leaves()) >= 1
    plain = [x for x in f.root.leaves() if x.source.startswith("bond:") and x.color is None]
    assert plain and len(bonds) > 3
    assert 'fill="#D55E00"' in svg and 'stroke="#0072B2"' not in svg.split("<g")[0]
    # CDXML: two colours appended after the header's eight, indices from 2
    table = cdx.find("colortable")
    assert len(table) == 10
    assert [round(float(table[8].get(c)) * 255) for c in "rgb"] == [0x00, 0x72, 0xB2]
    n = cdx.xpath("//fragment/n[@Charge='-1']")[0]
    assert n.get("color") == "10" and n.find("t").get("color") == "10" and n.find("t/s").get("color") == "10"
    nid = n.get("id")
    for g in cdx.xpath(f"//graphic[represent/@object='{nid}']"):
        assert g.get("color") == "10", g.get("SymbolType")
    oh_n = cdx.xpath("//fragment/n[@NumHydrogens='1']")[0]
    assert {s.get("color") for s in oh_n.iter("s")} == {"11"}  # the H too (whole atom)
    assert sorted(b.get("color") for b in cdx.iter("b") if b.get("color")) == ["11", "11", "11"]
    assert list(cdx.xpath("//b[@color]")[0].attrib)[:3] == ["id", "Z", "color"]  # ChemDraw's order


def test_colour_join_is_split_at_the_atom(tmp_path):
    """A highlighted ring bond beside plain ones: three chains of one colour each, and the miter
    halves as polygons in each line's colour."""
    f, _, _ = figure(tmp_path, {"species": {"a": {"smiles": "[CH2:1]1[CH2:2]CCCC1", "highlight": {"bonds": ["1-2"]}}}})
    chains = [x for x in f.root.leaves() if isinstance(x, Polyline)]
    assert {x.color for x in chains} == {None, VERM}
    joins = [x for x in f.root.leaves() if isinstance(x, Polygon)]
    assert len(joins) == 4 and {x.color for x in joins} == {None, VERM}


def test_species_highlight_wins_and_black_undoes(tmp_path):
    data = {"highlight": {"atoms": [1], "color": "blue"},
            "species": {"a": {"smiles": "[OH:1]C"}, "b": {"smiles": "[OH:1]CC", "highlight": {"atoms": [1], "color": "black"}}}}
    f, _, cdx = figure(tmp_path, data)
    a, b = f.placed
    assert {r.color for r in a.group.leaves() if isinstance(r, TextRun)} == {BLUE}
    assert {r.color for r in b.group.leaves()} == {None}
    assert len(cdx.find("colortable")) == 9


def test_hex_colour_already_in_the_table_reuses_it(tmp_path):
    _, svg, cdx = figure(tmp_path, {"species": {"a": {"smiles": "[OH:1]C", "highlight": {"atoms": [1], "color": "#FF0000"}}}})
    assert len(cdx.find("colortable")) == 8 and cdx.xpath("//n[@color]")[0].get("color") == "4"
    assert 'fill="#FF0000"' in svg


def test_mechanism_arrows_and_spec_wide_highlight(tmp_path):
    f, svg, cdx = figure(tmp_path, yaml.safe_load((ROOT / "examples/m3/m3_highlight_x1.0.yaml").read_text()))
    arrows = [m for m in f.scheme.curved]
    assert [m.group.children[0].color for m in arrows] == [BLUE, VERM, VERM, None]
    assert arrows[0].group.children[0].marker_end.color == BLUE
    assert 'marker id="acs1996-head-2e-0072B2"' in svg and 'stroke="#0072B2"' in svg
    curves = cdx.findall(".//curve")
    assert [c.get("color") for c in curves] == ["10", "11", "11", None]  # blue first used, then vermillion
    # the new C-C bond (1-4) blue in both products; the C=O vermillion in acetone only
    assert sorted(b.get("color") for b in cdx.iter("b") if b.get("color")) == ["10", "10", "11"]


@pytest.mark.parametrize("data", [
    pytest.param({"species": {"w": {"smiles": "[H:2][O:1][H:3]", "lewis": True,
                                    "highlight": [{"atoms": [1]}, {"bonds": ["1-2"], "color": "blue"}]}}}, id="lewis"),
    pytest.param({"species": {"c": {"smiles": "[CH3:2][CH:1]1CCCCC1", "chair": True,
                                    "highlight": {"atoms": [2], "bonds": ["1-2"]}}}}, id="chair"),
    pytest.param({"species": {"p": {"polymer": {"units": ["*[CH2:1][CH:2](*)[C:3](=O)OC"]},
                                    "highlight": {"bonds": ["1-2", "2-3"]}}}}, id="polymer"),
    pytest.param({"species": {"a": {"smiles": "[O:1](C)c1ccccc1", "abbreviate": ["OMe"], "highlight": {"atoms": [1]}}}},
                 id="abbreviation"),
])
def test_contexts(tmp_path, data):
    assert validate(write(tmp_path, data)) == []
    f, _, cdx = figure(tmp_path, data)
    assert VERM in inks(f)
    assert cdx.xpath("//*[@color='10']")


def test_lewis_shared_pair_takes_the_bond_colour(tmp_path):
    f, _, cdx = figure(tmp_path, {"species": {"w": {"smiles": "[H:2][O:1][H:3]", "lewis": True,
                                                    "highlight": {"bonds": ["1-2"], "color": "blue"}}}})
    pairs = [x for x in f.root.leaves() if isinstance(x, Circle) and x.source.startswith("bond:")]
    assert sorted(str(x.color) for x in pairs) == ["#0072B2", "#0072B2", "None", "None"]


def test_resonance_and_cycle(tmp_path):
    res = yaml.safe_load((ROOT / "examples/m4/m4_resonance_x1.0.yaml").read_text())
    res["highlight"] = {"atoms": [2, 4, 6]}
    f, _, cdx = figure(tmp_path, res)
    assert VERM in inks(f) and cdx.xpath("//graphic[@color='10']")  # the + signs
    cyc = yaml.safe_load((ROOT / "examples/m6/m6_fueled_cycle_x1.0.yaml").read_text())
    cyc["species"] = {"acid": {"smiles": "C[C:1](=O)[OH:2]"}, "anhydride": {"smiles": "C[C:1](=O)[O:2]C(C)=O"}}
    cyc["highlight"] = {"atoms": [2], "bonds": ["1-2"]}
    f, _, cdx = figure(tmp_path, cyc)
    assert VERM in inks(f) and len(cdx.xpath("//n[@color='10']")) == 2 and len(cdx.xpath("//b[@color='10']")) == 2


@needs_refs
def test_colour_encoding_matches_highlight_x1_0():
    """highlight_x1.0 (ChemDraw's Color menu, red and blue): the colortable's entries count from 2,
    and its SVG paints the cited entry; color sits after Z on <b> and <curve>, after BoundingBox on <t>."""
    root = etree.parse(str(ROOT / "reference_renders/chemdraw/highlight_x1.0.cdxml"),
                       etree.XMLParser(load_dtd=False, no_network=True)).getroot()
    table = [tuple(float(c.get(ch)) for ch in "rgb") for c in root.find("colortable")]
    assert table[4 - 2] == (1, 0, 0) and table[8 - 2] == (0, 0, 1)
    svg = (ROOT / "reference_renders/chemdraw/highlight_x1.0.svg").read_text()
    assert "#ff0000" in svg and "#0000ff" in svg
    for tag, after in (("b", "Z"), ("curve", "Z"), ("t", "BoundingBox")):
        el = next(e for e in root.iter(tag) if e.get("color") not in (None, "0"))
        keys = list(el.attrib)
        assert keys[keys.index("color") - 1] == after, tag
    ours =etree.fromstring(spec_cdxml(ROOT / "examples/m1/m1_highlight_x1.0.yaml", warn=lambda m: None).encode())
    for tag, after in (("b", "Z"), ("t", "BoundingBox"), ("n", "Z")):
        el = next(e for e in ours.iter(tag) if e.get("color") not in (None, "0"))
        keys = list(el.attrib)
        assert keys[keys.index("color") - 1] == after, tag


def test_scheme_step(tmp_path):
    """A plain scheme step (no curved arrows): the spec-wide highlight in both species; the reaction
    arrow and conditions stay black."""
    data = {"species": {"alcohol": {"smiles": "[OH:1][CH2:2]c1ccccc1"}, "bromide": {"smiles": "[Br:3][CH2:2]c1ccccc1"}},
            "steps": [{"from": "alcohol", "to": "bromide", "above": "PBr3"}],
            "highlight": {"atoms": [2], "bonds": ["1-2", "2-3"]}}
    assert validate(write(tmp_path, data)) == []
    f, _, cdx = figure(tmp_path, data)
    assert len(cdx.xpath("//b[@color='10']")) == 2 and len(cdx.xpath("//n[@color='10']")) == 2
    assert not cdx.xpath("//graphic[@GraphicType='Line'][@color]") and not cdx.xpath("//page/t//s[@color!='0']")
