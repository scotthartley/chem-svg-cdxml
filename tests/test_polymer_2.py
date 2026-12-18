"""Polymers with several polymeric segments (style-spec.md §17.2; polymer.py, polymer_layout.py,
polymer_marks.py): repeats nested in a unit, grafts,
crosslinked chains; their spec checks, layout, brackets (round and square) and CDXML. The cases are polymer_2_x1.0's
(examples/m7/m7_polymers_2_x1.0.yaml); against ChemDraw: test_polymer_vs_chemdraw.py."""

import math
from pathlib import Path

import pytest
import yaml
from cdxml_helpers import PARSER, _check_structure, exported, needs_dtd
from layouts import example
from lxml import etree

from chem_svg_cdxml import brackets, polymer, polymer_marks
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Path as ScenePath
from chem_svg_cdxml.spec import Polymer, Spec
from chem_svg_cdxml.species import molecules

P = load_preset("acs1996")
PP = P.polymer
L = P.lengths.bond_length
EXAMPLE = "examples/m7/m7_polymers_2_x1.0.yaml"


@pytest.fixture(scope="module")
def mols():
    spec = Spec.model_validate(yaml.safe_load(example("m7_polymers_2_x1.0").read_text()))
    return {m.name: m for m in molecules(spec, Path("."))}


def _one(species: dict):
    spec = Spec.model_validate({"species": {"p": species}})
    return molecules(spec, Path("."))[0]


def _len(m, bi):
    b = m.bonds[bi]
    return math.dist(m.atoms[b.a].p, m.atoms[b.b].p)


# --------------------------------------------------------------------------- assembly and spec checks


def test_assemble_marks_repeats_graft_ends_and_chains():
    mol = polymer.assemble(Polymer.model_validate(
        {"kind": "block", "units": ["*CC(*)c1ccccc1", {"smiles": "*CC(*)[CH:4](c1ccccc1)[CH2:5]*",
                                                         "repeats": [{"atoms": [4, 5]}]}]}))
    rep = [a for a in mol.GetAtoms() if a.HasProp(polymer.POLY_REP)]
    assert len(rep) == 8  # CH, CH2 and the phenyl, which needn't be mapped
    ends = [a for a in mol.GetAtoms() if a.HasProp(polymer.POLY_END)]
    assert len(ends) == 3  # the chain's two ends and the graft's free end
    mol = polymer.assemble(Polymer.model_validate(
        {"units": ["*CC(*)c1cc[c:8]cc1"], "crosslink": {"polymer": {"units": ["*C[CH:9]*"]}, "bond": [8, 9]}}))
    chains = {a.GetIntProp(polymer.POLY_CHAIN) if a.HasProp(polymer.POLY_CHAIN) else 0 for a in mol.GetAtoms()}
    assert chains == {0, 1}
    link = [b for b in mol.GetBonds() if b.GetBeginAtom().HasProp(polymer.POLY_CHAIN) != b.GetEndAtom().HasProp(polymer.POLY_CHAIN)]
    assert len(link) == 1
    assert all(a.GetNumRadicalElectrons() == 0 for a in mol.GetAtoms())  # the link pays the bracket atoms' radicals


@pytest.mark.parametrize("p, msg", [
    ({"units": [{"smiles": "*[O:1][CH2:2][CH2:3]C*", "repeats": [{"atoms": [1, 2, 3]}]}]}, "reaches the unit's head"),
    ({"units": [{"smiles": "*CC(*)C[CH:1](C)[CH2:2]*", "repeats": [{"atoms": [1]}]}]}, "isn't bonded to a repeat"),
    ({"units": [{"smiles": "*CC(*)C*", "repeats": [{"atoms": [7]}]}]}, "no atom has map number 7"),
    ({"units": ["*CC(*)C*"]}, "has 3 '*'"),
    ({"units": [{"smiles": "*CC(*)[CH:1]1CC1*", "repeats": [{"atoms": [1]}]}]}, "3 bonds leave its atoms"),
    ({"units": [{"smiles": "*CC[CH2:1]*", "repeats": [{"atoms": [1]}]}]}, "reaches the unit.s tail"),
])
def test_assemble_refusals(p, msg):
    with pytest.raises(ValueError, match=msg):
        polymer.assemble(Polymer.model_validate(p))


@pytest.mark.parametrize("p, msg", [
    ({"kind": "block", "units": ["*CC*", "*CCC*"], "crosslink": {"polymer": {"units": ["*CC*"]}, "bond": [1, 2]}},
     "homo or random"),
    ({"units": ["*CC*"], "crosslink": {"polymer": {"units": ["*CC*"], "crosslink": {"polymer": {"units": ["*CC*"]},
                                                                                   "bond": [1, 2]}}, "bond": [1, 2]}},
     "can't have a crosslink"),
    ({"units": [{"smiles": "*[CH2:1][CH2:2]C*", "repeats": [{"atoms": [1]}, {"atoms": [1, 2]}]}]}, "in two repeats"),
])
def test_spec_refusals(p, msg):
    with pytest.raises(ValueError, match=msg):
        Polymer.model_validate(p)


@pytest.mark.parametrize("p, msg", [
    ({"units": ["*C[CH:8]*"], "crosslink": {"polymer": {"units": ["*C[CH:8]*"]}, "bond": [8, 8]}}, "used in both chains"),
    ({"units": ["*C[CH:8]*"], "end": "[CH3:7]*", "crosslink": {"polymer": {"units": ["*C[CH:9]*"]}, "bond": [7, 9]}},
     "start or end group"),
    ({"units": ["*C[CH:8]*"], "crosslink": {"polymer": {"units": ["*C[CH:9]*"]}, "bond": [8, 5]}},
     "crosslinked chain has map number 5"),
])
def test_crosslink_refusals(p, msg):
    with pytest.raises(ValueError, match=msg):
        polymer.assemble(Polymer.model_validate(p))


def test_formula_refused_with_repeats():
    with pytest.raises(ValueError, match="repeats or a crosslink"):
        Spec.model_validate({"species": {"p": {"formula": "C4H8O", "polymer": {
            "units": [{"smiles": "*C[O:1][CH2:2][CH2:3]C*", "repeats": [{"atoms": [1, 2, 3]}]}]}}}})


# --------------------------------------------------------------------------- nested repeats


def test_nested_repeat(mols):
    m = mols["nested"]
    (pr,), (rp,) = m.polymer.pairs, m.polymer.repeats
    assert rp.shape == "round" and rp.label == "m" and not rp.graft and rp.nested_in == 0
    for bi, _ in rp.crossing:  # its crossing bonds stretched as the outer ones
        assert _len(m, bi) == pytest.approx(PP.crossing_stretch * L, abs=1e-6)
    (n0, n1), (f0, f1) = rp.bars
    assert n0[0] == n1[0] and n0[1] > n1[1]  # '(' bottom -> top
    assert f0[0] == f1[0] and f0[1] < f1[1]  # ')' top -> bottom
    ink = polymer_marks._ink(m, P, set(rp.atoms))
    assert ink[0] - n0[0] == pytest.approx(PP.gap_x, abs=1e-6)
    assert f0[0] - ink[2] == pytest.approx(PP.gap_x, abs=1e-6)
    assert ink[1] - f0[1] >= PP.round_reach - 1e-6 and f1[1] - ink[3] >= PP.round_reach - 1e-6
    # the outer brackets enclose the inner ones, and the atoms outside clear them by min_gap_x
    inner = [polymer_marks.bar_ink(a, b, rp.shape, P) for a, b in rp.bars]
    assert pr.top < min(b[1] for b in inner) and pr.bottom > max(b[3] for b in inner)
    for (bi, i), b in zip(rp.crossing, inner):
        bd = m.bonds[bi]
        o = bd.b if bd.a == i else bd.a
        ob = polymer_marks._ink(m, P, {o})
        assert max(ob[0] - b[2], b[0] - ob[2]) >= PP.min_gap_x - 1e-6
    assert rp.label_origin == pytest.approx((f0[0] + PP.label_dx, f1[1] + PP.label_drop))


def test_round_bracket_is_chemdraws_arc():
    p0, p1 = (0.0, 30.0), (0.0, 0.0)  # '(' bottom -> top: bulges left
    g = brackets.bar_bracket(p0, p1, "round", P, "b")
    (path,) = g.children
    assert isinstance(path, ScenePath) and path.segments[0] == ("M", p0) and path.segments[-1][-1] == p1
    sag = polymer_marks._round_sagitta(30.0, P)
    assert sag == pytest.approx(30.0 * (1 - math.cos(math.radians(30))), abs=1e-9)  # radius = chord: 60 deg
    c1, c2, end = path.segments[1][1:]
    mid = [0.125 * a + 0.375 * b + 0.375 * c + 0.125 * d for a, b, c, d in zip(p0, c1, c2, end)]
    assert mid[0] == pytest.approx(-sag, abs=1e-3) and mid[1] == pytest.approx(15.0, abs=1e-6)
    assert polymer_marks.bar_ink(p0, p1, "round", P)[0] == pytest.approx(-sag - P.bracket.stroke_width / 2)


def test_square_repeat_shape():
    m = _one({"polymer": {"units": [{"smiles": "*C(=O)[O:1][CH2:2][CH2:3]O*",
                                     "repeats": [{"atoms": [1, 2, 3], "shape": "square", "label": 4}]}]}})
    (rp,) = m.polymer.repeats
    assert rp.shape == "square" and rp.label == "4"
    ink = polymer_marks._ink(m, P, set(rp.atoms))
    (f0, f1) = rp.bars[1]
    assert ink[1] - f0[1] >= PP.gap_above - 1e-6 and f1[1] - ink[3] >= PP.gap_below - 1e-6


# --------------------------------------------------------------------------- grafts


def test_graft(mols):
    m = mols["graft"]
    x, y = m.polymer.pairs
    (rp,) = m.polymer.repeats
    assert rp.graft and rp.nested_in is None and rp.shape == "round"
    (n0, n1), (f0, f1) = rp.bars
    assert n0[1] == n1[1] and n0[0] < n1[0]  # the near (upper) bar left -> right: content below
    assert f0[1] == f1[1] and f0[0] > f1[0]  # the far bar right -> left
    assert n0[1] < f0[1]
    for bi, _ in rp.crossing:
        assert _len(m, bi) >= PP.crossing_stretch * L - 1e-6
    # the graft hangs below its unit's backbone, its near bracket min_gap_x below the backbone's low vertices
    seg = {a.idx: a.seg for a in m.atoms}
    path = polymer_marks._unit_path(m, seg, 2)
    back = polymer_marks._ink(m, P, set(path))
    assert polymer_marks.bar_ink(n0, n1, "round", P)[1] - back[3] >= PP.min_gap_x - 1e-6
    # the graft's ink inside its unit's brackets; the blocks share a top, the grafted block reaches lower
    assert y.x[0] < min(f1[0], n0[0]) and y.x[1] > max(f0[0], n1[0])
    assert x.top == y.top and y.bottom > x.bottom
    assert set(rp.atoms) < set(y.atoms)
    # the graft's free end is in the y group (the reference's atom 53; ChemDraw's re-save adds it: gate phase 20), not
    # in the graft's own; the bracket reaches down to it
    (end,) = [m.atoms[w] for i in rp.atoms for w, _ in m.neighbors(i) if m.atoms[w].end == "dangling"]
    assert end.idx in y.atoms and end.idx not in rp.atoms
    assert [i for i in y.atoms if m.atoms[i].end] == [end.idx]
    assert y.bottom == pytest.approx(end.y - polymer_marks.FREE_END_CLEAR)
    assert rp.label_origin[0] == pytest.approx(f0[0] - PP.label_dx)
    assert rp.label_origin[1] == pytest.approx(f0[1] + PP.label_drop + polymer_marks.GRAFT_LABEL_DROP * PP.label_size)


# --------------------------------------------------------------------------- crosslinks


def test_crosslink(mols):
    m = mols["crosslinked"]
    a, b = m.polymer.pairs
    assert (a.chain, b.chain) == (0, 1) and b.group == 0 and a.label == b.label == "n"
    link = next(bd for bd in m.bonds if m.atoms[bd.a].chain != m.atoms[bd.b].chain)
    p, q = sorted((m.atoms[link.a].p, m.atoms[link.b].p), key=lambda t: t[1])
    assert p[0] == pytest.approx(q[0]) and q[1] - p[1] >= L - 1e-6  # straight down, at least one bond
    assert b.top - a.bottom >= PP.gap_x - 1e-6
    assert len(m.polymer.slashes) == 2  # both chains random
    # the brackets line up, as the reference's (x 238 / 238, 327 / 327.75), each crossing its bond
    assert a.x == pytest.approx(b.x)
    for pr in (a, b):
        for k, (bi, inner) in enumerate(pr.crossing):
            bd = m.bonds[bi]
            xs = sorted((m.atoms[bd.a].x, m.atoms[bd.b].x))
            assert xs[0] + PP.gap_x - 1e-6 <= pr.x[k] <= xs[1] - PP.gap_x + 1e-6
    # each slash 60 deg from horizontal, mirrored on the lower chain's opposite tilt (polymer_2_x1.0: 60.5 / -60.5)
    tilt = sorted(math.degrees(math.atan2(q[1] - p[1], q[0] - p[0])) for _, p, q in m.polymer.slashes)
    assert tilt == pytest.approx([-tilt[1], tilt[1]], abs=0.01) and 55 < tilt[1] < 65
    chain_a = {i for i in a.atoms}
    assert all(m.atoms[i].chain == 0 for i in chain_a) and all(m.atoms[i].chain == 1 for i in b.atoms)
    # the DVB ring (the first chain's link branch) is enclosed but stays out of its brackets' height
    ring = [i for i in a.atoms if m.atoms[i].y > a.bottom]
    assert len(ring) == 6


def test_crosslink_different_labels_two_groups():
    m = _one({"polymer": {"units": ["*C[CH:8]*"],
                          "crosslink": {"polymer": {"units": ["*C[CH:9]*"], "label": "m"}, "bond": [8, 9]}}})
    a, b = m.polymer.pairs
    assert b.group is None and (a.label, b.label) == ("n", "m")


# --------------------------------------------------------------------------- CDXML


def _root():
    return etree.fromstring(exported(EXAMPLE).encode(), PARSER)


@needs_dtd
def test_cdxml_structure():
    _check_structure(exported(EXAMPLE))  # DTD-valid: a nested group after its parent's attachments


def test_cdxml_groups():
    root = _root()
    page = root.find("page")
    els = {el.get("id"): el for el in page.iter() if el.get("id") and el.tag != "objecttag"}
    tops = page.findall("bracketedgroup")
    atts = [len(g.findall("bracketattachment")) for g in tops]
    assert atts == [2, 2, 2, 2, 4]  # nested's outer, x, y, the graft (on its own), the crosslink's four
    nested = tops[0].findall("bracketedgroup")
    assert len(nested) == 1 and list(tops[0])[-1] is nested[0]  # after the attachments
    kinds = [[els[a.get("GraphicID")].get("BracketType") for a in g.findall("bracketattachment")]
             for g in [nested[0], tops[3]]]
    assert kinds == [["Round", "Round"], ["Round", "Round"]]
    for g in [nested[0], tops[3]]:  # the far bracket labeled, its offset from its bar's start
        far = els[g.findall("bracketattachment")[1].get("GraphicID")]
        tag = far.find("objecttag[@Name='parameterizedBracketLabel']")
        x0, y0, *_ = (float(v) for v in far.get("BoundingBox").split())
        ox, oy = (float(v) for v in tag.find("t").get("p").split())
        dx, dy = (float(v) for v in tag.get("PositioningOffset").split())
        assert (ox - x0, oy - y0) == pytest.approx((dx, dy), abs=0.02)
    graft_bars = [els[a.get("GraphicID")].get("BoundingBox").split() for a in tops[3].findall("bracketattachment")]
    assert all(b[1] == b[3] for b in graft_bars)  # horizontal
    crossing = [a.find("crossingbond").get("BondID") for a in tops[4].findall("bracketattachment")]
    assert len(set(crossing)) == 4


POEGMA = "*CC(C)(*)C(=O)O[CH2:1][CH2:2][O:3]"


def test_graft_on_a_methacrylate():
    """A methyl on the stem and a carbonyl on the graft's first atom (POEGMA, inbox 2026-12-16): RDKit's pinned
    layout came back turned, and the graft ran into the chain end (chem._hold fits it back)."""
    m = _one({"polymer": {"units": [{"smiles": POEGMA + "*", "repeats": [{"atoms": [1, 2, 3]}]}]}})
    (rp,) = m.polymer.repeats
    assert rp.graft
    stem_y = min(a.y for a in m.atoms if a.seg == 1 and a.element == "C" and m.degree(a.idx) == 4)
    assert all(m.atoms[i].y > stem_y for i in rp.atoms)  # hung below the backbone


def test_graft_end_group():
    """`end:` (inbox 2026-12-16): the end group's first atom after the bracket, its terminal carbon labeled (a bare
    line end would read as the free '*')."""
    m = _one({"polymer": {"units": [{"smiles": POEGMA + "[CH3:4]", "repeats": [{"atoms": [1, 2, 3], "end": 4}]}]}})
    (rp,) = m.polymer.repeats
    me = next(a for a in m.atoms if a.map == 4)
    assert me.idx not in rp.atoms and me.show_label and not me.end
    assert not any(a.end == "dangling" for i in rp.atoms for a in [m.atoms[w] for w, _ in m.neighbors(i)])
    m = _one({"abbreviate": ["OMe"], "polymer": {"units": [
        {"smiles": POEGMA + "[CH2:5][CH2:6]OC", "repeats": [{"atoms": [1, 2, 3], "end": 5}]}]}})
    assert any(a.abbrev == "OMe" for a in m.atoms)


def test_graft_end_group_abbreviated_on_its_first_atom():
    """M5 r6: `end:` on the O of an O–CH3 that `abbreviate: [OMe]` takes into one label: the label keeps the end mark
    (it was refused as a graft with no free end)."""
    m = _one({"abbreviate": ["OMe"], "polymer": {"units": [
        {"smiles": POEGMA + "[CH3:4]", "repeats": [{"atoms": [1, 2], "end": 3}]}]}})
    (rp,) = m.polymer.repeats
    ome = next(a for a in m.atoms if a.abbrev == "OMe")
    assert ome.idx not in rp.atoms and rp.graft


@pytest.mark.parametrize("r, msg", [({"atoms": [1, 2, 3], "end": 2}, "end 2 must be an atom outside the repeat"),
                                    ({"atoms": [1, 2], "end": 4}, "end 4 must be an atom outside the repeat, bonded"),
                                    ({"atoms": [1, 2, 3], "end": 9}, "no atom has map number 9")])
def test_graft_end_refusals(r, msg):
    with pytest.raises(ValueError, match=msg):
        polymer.assemble(Polymer.model_validate({"units": [{"smiles": POEGMA + "[CH3:4]", "repeats": [r]}]}))
