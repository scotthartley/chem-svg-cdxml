"""Salts and solvates (spec salt:, style-spec.md §3.7; inbox 2026-12-01): "·HCl" after the
structure, or inside an amine's label (NH2·HCl, HCl·H2N)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml
from layouts import example, problems
from rdkit import Chem
from validate import notes

from chem_svg_cdxml.draw_mol import Drawer
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.layout import build_scheme
from chem_svg_cdxml.placed import m1_drawers
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.scene import Group
from chem_svg_cdxml.spec import Spec, Species, parsed_species

P = load_preset("acs1996")


def spec(species: dict, **more) -> Spec:
    return Spec.model_validate({"preset": "acs1996", "species": species, **more})


def drawer(sp: dict, name: str = "a") -> Drawer:
    d, = m1_drawers(spec({name: sp}), Path("."))
    return d


def label_text(d: Drawer, i: int) -> str:
    return "".join(r.text for r in sorted(d.labels[i].runs, key=lambda r: r.x))


def salt_atom(d: Drawer) -> int:
    return next(a.idx for a in d.mol.atoms if a.salt is not None)


@pytest.mark.parametrize("sp, msg", [
    ({"smiles": "NC", "salt": "·HCl"}, "write it without the dot"),
    ({"smiles": "NC", "salt": "•HCl"}, "write it without the dot"),
    ({"smiles": "NC", "salt": ""}, "the text is empty"),
    ({"smiles": "CN", "lewis": True, "salt": "HCl"}, "salt can't be combined with lewis"),
    ({"smiles": "C1CCCCC1", "chair": True, "salt": "HCl"}, "salt can't be combined with chair"),
])
def test_schema(sp, msg):
    with pytest.raises(ValueError, match=msg):
        Species.model_validate(sp)


def test_short_form():
    assert Species.model_validate({"smiles": "NC", "salt": "2HCl"}).salt.model_dump() == {"text": "2HCl", "atom": None}


@pytest.mark.parametrize("sp, msg", [
    ({"smiles": "[NH2:1]C", "salt": {"atom": 2, "text": "HCl"}}, "no drawn atom has that map number"),
    ({"smiles": "[NH3+:1]C", "salt": {"atom": 1, "text": "HCl"}}, "is charged"),
    ({"smiles": "C[CH2:1]C", "salt": {"atom": 1, "text": "HCl"}}, "has no label"),
])
def test_atom_errors(sp, msg):
    with pytest.raises(ValueError, match=msg):
        drawer(sp)


def test_ring_nh_salt_sits_beside_the_structure():
    """A ring NH draws its H above: no free end in the label, so the salt goes beside the structure on the
    N's side (it was an error; user, 2026-12-04: the salt at the protonated site wherever possible)."""
    d = drawer({"smiles": "C1CC[NH:1]CC1", "orientation": {"rotate": 240}, "salt": {"atom": 1, "text": "HCl"}})
    assert d.mol.salt == "HCl" and d.mol.atoms[d.mol.salt_at].map == 1


def test_label_right_and_left():
    right = drawer({"smiles": "[NH2:1]Cc1ccccc1", "salt": {"atom": 1, "text": "HCl"}})
    i = salt_atom(right)
    assert right.labels[i].h_side == "right"
    assert label_text(right, i) == "NH2·HCl"
    left = drawer({"smiles": "[NH2:1]CC(=O)OC", "salt": {"atom": 1, "text": "HCl"}})
    j = salt_atom(left)
    assert left.labels[j].h_side == "left"
    assert label_text(left, j) == "HCl·H2N"


@pytest.mark.parametrize("smiles", ["[NH2:1]Cc1ccccc1", "[NH2:1]CC(=O)OC"])
def test_element_stays_on_the_atom(smiles):
    """The salt only adds runs: the element, its outline (the bond clip) and the bonds are as without it."""
    plain = drawer({"smiles": smiles})
    salted = drawer({"smiles": smiles, "salt": {"atom": 1, "text": "HCl"}})
    i = salt_atom(salted)
    assert salted.labels[i].elem_origin == pytest.approx(plain.labels[i].elem_origin)
    assert salted.labels[i].outline == plain.labels[i].outline
    old = {(r.text, round(r.x, 6), round(r.y, 6)) for r in plain.labels[i].runs}
    assert old <= {(r.text, round(r.x, 6), round(r.y, 6)) for r in salted.labels[i].runs}
    assert plain.draw("a").children[0].ink_bbox() == pytest.approx(salted.draw("a").children[0].ink_bbox())


def test_abbreviation_label():
    d = drawer({"smiles": "C[N:1](C)CCc1ccccc1", "abbreviate": ["NMe2"], "salt": {"atom": 1, "text": "TFA"}})
    i = salt_atom(d)
    text = label_text(d, i)
    assert text in ("TFA·Me2N", "NMe2·TFA")
    assert (text == "TFA·Me2N") == (d.labels[i].h_side == "left")


def test_after_structure_gap_and_center():
    d = drawer({"smiles": "CC(C)(S)[C@H](N)C(=O)O", "salt": "HCl"})
    dr = d.drawing("a")
    g = dr.group
    salt = next(c for c in g.children if c.id == "species-a-salt")
    rest = [c for c in g.children if c.id != "species-a-salt"]
    box, ink = Group("x", rest).ink_bbox(), salt.ink_bbox()
    assert ink[0] - box[2] == pytest.approx(P.salt.gap)
    assert (ink[1] + ink[3]) / 2 == pytest.approx((box[1] + box[3]) / 2)
    assert "".join(r.text for r in salt.children) == "·HCl"
    assert dr.salt_line is not None


def test_leading_count_full_size():
    d = drawer({"smiles": "NCCN", "salt": "2HCl"})
    assert [(r.text, r.size) for r in d.drawing("a").salt_line.runs] == [("·2HCl", P.text.label_size)]


def test_scheme_plus_clears_the_salt():
    s = spec({"am": {"smiles": "NCc1ccccc1", "salt": "HCl"}, "acid": {"smiles": "OC(=O)C"},
              "amide": {"smiles": "CC(=O)NCc1ccccc1"}},
             steps=[{"from": ["am", "acid"], "to": "amide"}])
    lay = build_scheme(s, Path("."))
    am = lay.species["am"].group
    salt = next(c for c in am.children if c.id.endswith("-salt"))
    plus, = lay.pluses
    assert plus.bbox()[0] > salt.ink_bbox()[2]


def test_cdxml_texts():
    text = spec_cdxml(example("m1_salts_x1.0"))
    assert text.count(">NH2·HCl</s>") == 1  # in the label, Left
    assert ">HCl·H2N</s>" in text  # Right: stored as drawn (ChemDraw doesn't reverse a label with "·")
    assert ">NMe2·TFA</s>" in text  # a Right nickname: ChemDraw reverses it to TFA·Me2N
    assert ">·HCl</s>" in text and ">·2HCl</s>" in text  # free captions after the structure


def test_bookkeeping_ignores_the_salt():
    a = spec({"x": {"smiles": "[NH2:1]C", "salt": {"atom": 1, "text": "HCl"}}})
    b = spec({"x": {"smiles": "[NH2:1]C"}})
    assert Chem.MolToSmiles(parsed_species(a, Path("."))["x"]) == Chem.MolToSmiles(parsed_species(b, Path("."))["x"])


def test_validate_note_on_a_small_fragment():
    msgs = notes(spec({"dot": {"smiles": "CC(C)(S)[C@H](N)C(=O)O.Cl"}, "ok": {"smiles": "CCO"}}))
    assert len(msgs) == 1 and "species dot: Cl is a separate fragment" in msgs[0] and "salt:" in msgs[0]
    assert not notes(spec({"two": {"smiles": "c1ccccc1.c1ccncc1"}}))  # two real molecules: no note


def test_examples_validate():
    assert problems(example("m1_salts_x1.0")) == []
    assert problems(example("m2_salt_x1.0")) == []
    assert yaml.safe_load(example("m1_salts_x1.0").read_text())["species"]["ethylenediamine_2hcl"]["salt"] == "2HCl"


def test_cdxml_fragment_box_leaves_out_the_salt_caption():
    """The fragment's BoundingBox is the structure's; the "·HCl" caption has its own (phase 8 gate:
    ChemDraw's re-save ended penicillamine's fragment at its OH, ours at the caption)."""
    from lxml import etree
    root = etree.fromstring(spec_cdxml(example("m1_salts_x1.0")).encode())
    page = root.find("page")
    frag = page.findall("fragment")[0]
    cap = next(t for t in page.findall("t") if "".join(t.itertext()).strip() == "·HCl")
    assert float(frag.get("BoundingBox").split()[2]) < float(cap.get("BoundingBox").split()[0])
