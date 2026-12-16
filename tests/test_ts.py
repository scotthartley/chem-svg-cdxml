"""Transition states (ts.py, style-spec.md §19): the spec, the chemistry check, the layout rules, the
drawing and the CDXML export. The exact geometry against ChemDraw is tests/test_ts_vs_chemdraw.py."""

import math
from pathlib import Path

import pytest
from lxml import etree

import measure_refs as mr
from cdxml_helpers import DTD_PATH, PARSER, _check_structure
from chem_svg_cdxml.chem import TS_PROP
from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec, load_spec
from chem_svg_cdxml.species import reference_for, scheme_molecules
from chem_svg_cdxml.ts import dash_spans, parse
from validate import validate

SN2 = mr.REPO / "examples/m2/m2_ts_sn2_x1.0.yaml"
E2 = mr.REPO / "examples/m2/m2_ts_e2_x1.0.yaml"
HBOND = mr.REPO / "examples/m1/m1_hbond_x1.0.yaml"
SWEEP = mr.REPO / "presets/probe/dash_sweep.yaml"


def _ts(path):
    return scheme_molecules(load_spec(path), path.parent)["ts"]


def _ts_named(path, name):
    from chem_svg_cdxml.species import molecules
    spec = load_spec(path)
    return next(m for m, n in zip(molecules(spec, path.parent), spec.species) if n == name)


@pytest.mark.parametrize("path", [SN2, E2, HBOND], ids=["sn2", "e2", "hbond"])
def test_examples_validate(path):
    assert validate(path) == []


def test_parse_counts_partial_bonds_as_half():
    """The SN2 carbon has five drawn bonds and passes (3 + 0.5 + 0.5); the TS bonds carry TS_PROP and no
    radicals are left on their atoms."""
    mol = parse("[OH:1][C:2]([H:4])([H:5])([H:6])[Br:3]", [(1, 2), (2, 3)], [])
    c = next(a for a in mol.GetAtoms() if a.GetAtomMapNum() == 2)
    assert c.GetDegree() == 5 and c.GetNumRadicalElectrons() == 0
    assert sorted(b.GetProp(TS_PROP) for b in mol.GetBonds() if b.HasProp(TS_PROP)) == ["partial", "partial"]


def test_parse_keeps_the_rest_honest():
    """Away from the partial bonds RDKit's valence check still runs."""
    with pytest.raises(ValueError, match="valence|too many bonds"):
        parse("[OH:1][CH2:2]C(C)(C)(C)(C)C", [(1, 2)], [])


def test_dash_count_is_the_odd_count_nearest_span_over_t():
    """ChemDraw's rule (style-spec.md §19, the style probes): the odd count nearest span / t."""
    for span in (2.0, 5.0, 9.9, 12.807, 15.5, 17.3, 30.0):
        spans = dash_spans(0.0, span, 3.25)
        n = 2 * len(spans) - 1
        assert all(abs(span / 3.25 - n) <= abs(span / 3.25 - k) + 1e-9 for k in range(1, 30, 2))
        assert spans[0][0] == 0.0 and spans[-1][1] == pytest.approx(span)


def test_partial_double_without_substituents_is_not_centered():
    """As ChemDraw draws Order 1.5 (the style probes): the solid line on the axis, the dashed one a full bond
    spacing to the right of a -> b (+v), the whole bond long."""
    m = _ts_named(SWEEP, "double")
    p = load_preset("acs1996")
    b = next(b for b in m.bonds if b.ts == "partial")
    g = Drawer(m, p).bond_geometry(b)
    assert g.main == pytest.approx((0.0, g.frame.L)) and g.lines == []
    (v, spans), = g.dashed_lines
    assert v == pytest.approx(p.lengths.bond_spacing)
    assert spans[0][0] == pytest.approx(0.0) and spans[-1][1] == pytest.approx(g.frame.L)


def test_sn2_center_is_straight_with_the_other_bonds_round_it():
    """O···C···Br collinear and horizontal (O left); the plain H up, the wedge and hash below; partial bonds
    1.5 x the bond length."""
    m = _ts(SN2)
    by = {a.map: a for a in m.atoms}
    o, c, br = by[1].p, by[2].p, by[3].p
    assert o[1] == pytest.approx(c[1], abs=1e-6) == pytest.approx(br[1], abs=1e-6)
    assert o[0] < c[0] < br[0]
    bl = load_preset("acs1996").lengths.bond_length
    assert math.dist(o, c) == pytest.approx(1.5 * bl) and math.dist(br, c) == pytest.approx(1.5 * bl)
    assert by[4].y < c[1] and by[5].y > c[1] and by[6].y > c[1]
    stereo = {b.stereo: m.atoms[b.b].map for b in m.bonds if b.stereo}
    assert stereo == {"wedge": 5, "hash": 6}


def test_e2_bonds_and_transferred_h():
    """The transferred H is straight between O and C; the partial double is order 2 with ts set."""
    m = _ts(E2)
    by = {a.map: a for a in m.atoms}
    u = (by[2].x - by[1].x, by[2].y - by[1].y)
    v = (by[3].x - by[2].x, by[3].y - by[2].y)
    assert abs(u[0] * v[1] - u[1] * v[0]) / (math.hypot(*u) * math.hypot(*v)) < 1e-6
    kinds = sorted((b.ts, b.order) for b in m.bonds if b.ts)
    assert kinds == [("partial", 1), ("partial", 1), ("partial", 1), ("partial", 2)]


def test_drawing_has_brackets_dagger_and_deltas():
    m = _ts(SN2)
    d = Drawer(m, load_preset("acs1996"))
    dr = d.drawing("ts")
    texts = [leaf.text for leaf in dr.group.leaves() if hasattr(leaf, "text")]
    assert texts.count("δ−") == 2 and "‡" in texts
    p = load_preset("acs1996")
    t = dr.marks
    assert t.lip == pytest.approx(p.polymer.lip_per_height * (t.bottom - t.top))
    assert t.dagger == pytest.approx((t.x[1] + p.polymer.label_dx, t.top + p.polymer.label_drop))
    deltas = [leaf for leaf in dr.group.leaves() if getattr(leaf, "text", "") == "δ−"]
    assert all(leaf.size == pytest.approx(p.charge.digit_scale * p.text.label_size) for leaf in deltas)


def test_delta_leaves_a_dashed_bond_alone():
    """HO's δ− in the SN2 TS: the snug upper right would crowd the first dash, so it goes over the symbol
    (ts_x1.0's placement; DELTA_CLEARANCE, user decision 2026-12-02)."""
    m = _ts(SN2)
    d = Drawer(m, load_preset("acs1996"))
    i = next(a.idx for a in m.atoms if a.map == 1)
    sign = d.charge_sign(i)
    c = d.charge_center(i)
    assert d.charge_clearance(i, sign.clash_segments(c)) >= 1.0 - 1e-9
    o = d.labels[i].elem_ink_box()
    assert max(max(a[1], b[1]) for a, b, _ in sign.clash_segments(c)) <= o[1] - 1.0 + 1e-9  # above the O, 1 pt clear


def test_delta_on_an_unlabeled_carbon():
    """δ+ on a carbon takes the unlabeled-charge rule (largest gap) and stays clear of its bonds."""
    spec = Spec.model_validate({"species": {"ts": {
        "smiles": "[Cl:1][CH2:2][CH2:3][Br:4]",
        "transition_state": {"partial": ["3-4"], "partial_charges": {3: "+", 4: "-"}}}}})
    from chem_svg_cdxml.species import molecules
    m, = molecules(spec, Path("."))
    d = Drawer(m, load_preset("acs1996"))
    i = next(a.idx for a in m.atoms if a.map == 3)
    sign = d.charge_sign(i)
    assert sign.text == "δ+"
    assert d.charge_clearance(i, sign.clash_segments(d.charge_center(i))) > 0.0


def test_product_after_ts_aligns_to_the_reactant():
    spec = load_spec(SN2)
    assert reference_for(spec, "ts") is None
    assert reference_for(spec, "methanol") == "hydroxide|mebr"


def test_align_to_a_ts_leaves_the_species_its_own_layout(tmp_path):
    """Nothing aligns to a transition state (chem.Prepared.own_layout, as a haptic complex): a species
    with align_to the TS is laid out on its own, so its orientation applies (pre-1.1 consolidation
    stage 5; before, it was refused as 'aligned to ts')."""
    text = E2.read_text().replace('ethene:    {smiles: "C=C"}',
                                  'ethene:    {smiles: "[CH2:3]=[CH2:4]", align_to: ts, orientation: {rotate: 30}}')
    path = tmp_path / "e2_align_ts.yaml"
    path.write_text(text)
    mols = scheme_molecules(load_spec(path), tmp_path)
    a, b = mols["ethene"].atoms
    assert math.degrees(math.atan2(-(b.y - a.y), b.x - a.x)) % 180 == pytest.approx(30, abs=0.5)


def test_cdxml_writes_chemdraws_objects():
    root = etree.fromstring(spec_cdxml(E2, warn=lambda m: None).encode(), PARSER)
    bonds = [(b.get("Order"), b.get("Display"), b.get("Display2")) for b in root.iter("b")
             if "Dash" in (b.get("Display"), b.get("Display2"))]
    assert sorted(bonds, key=str) == sorted([("1.5", None, "Dash")] + [(None, "Dash", None)] * 3, key=str)
    texts = ["".join(s.text for s in t.iter("s")) for t in root.find("page").findall("t")]
    assert texts.count("δ−") == 2 and texts.count("‡") == 1
    brackets = [g for g in root.iter("graphic") if g.get("GraphicType") == "Bracket"]
    assert [g.get("LipSize") for g in brackets] == ["60", "60"]
    assert [t.get("Name") for t in brackets[0].iter("objecttag")] == ["bracketusage"]
    (bg,) = root.iter("bracketedgroup")
    assert len(bg.findall("bracketattachment")) == 2
    frag_nodes = {n.get("id") for f in root.find("page").findall("fragment") for n in f.iter("n")}
    assert set(bg.get("BracketedObjectIDs").split()) <= frag_nodes


def test_hbond_draws_dotted_and_exports_dotted_hydrogen():
    """A hydrogen bond outside a TS (salicylaldehyde, no brackets): one dotted stroke in the SVG,
    Display2="DottedHydrogen" in the CDXML, no [ ]‡."""
    m = _ts_named(HBOND, "salicylaldehyde")
    assert [b.ts for b in m.bonds if b.ts] == ["hbond"]
    p = load_preset("acs1996")
    g = Drawer(m, p).draw("ts")
    dotted = [leaf for leaf in g.leaves() if getattr(leaf, "dash", None) == p.ts.hbond_dash]
    assert len(dotted) == 1 and dotted[0].width == pytest.approx(p.ts.hbond_width)
    root = etree.fromstring(spec_cdxml(HBOND, warn=lambda m: None).encode(), PARSER)
    assert [b.get("Display2") for b in root.iter("b") if b.get("Display") == "Dash"] == ["DottedHydrogen"]
    assert not [g for g in root.iter("graphic") if g.get("GraphicType") == "Bracket"]


@pytest.mark.skipif(not DTD_PATH.exists(), reason="CDXML.dtd (reference_renders/cdxml/) is local only")
@pytest.mark.parametrize("path", [SN2, E2, HBOND], ids=["sn2", "e2", "hbond"])
def test_cdxml_passes_the_dtd(path):
    """Our TS export passes the same DTD check as every export (one fragment: no <b> in a <group>)."""
    _check_structure(spec_cdxml(path, warn=lambda m: None))
