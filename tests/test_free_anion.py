"""Free charged leaving groups as one label: TfO⁻, AcO⁻, TsO⁻, MsO⁻ (inbox 2026-11-25, M5 metf_sn2;
style-spec.md §3.5). The O stays the atom: a charge, three lone pairs, an arrow end."""

import io
from pathlib import Path

import pytest
from lxml import etree
from rdkit import Chem

from chem_svg_cdxml import chem
from chem_svg_cdxml.cdxml_writer import generated_nickname
from chem_svg_cdxml.draw_mol import Drawer, label_info
from chem_svg_cdxml.figure import spec_cdxml
from chem_svg_cdxml.geometry_checks import check_mechanism
from chem_svg_cdxml.layout import build_scheme
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec

EX = Path(__file__).resolve().parents[1] / "examples"
P = load_preset("acs1996")

ANIONS = [
    ("[O-:3]S(=O)(=O)C(F)(F)F", ["OTf"], "OTf", "TfO"),
    ("[O-:3]S(=O)(=O)C(F)(F)F", ["Tf"], "OTf", "TfO"),
    ("CC(=O)[O-:3]", ["OAc"], "OAc", "AcO"),
    ("CC(=O)[O-:3]", ["Ac"], "OAc", "AcO"),
    ("Cc1ccc(S(=O)(=O)[O-:3])cc1", ["OTs"], "OTs", "TsO"),
    ("CS(=O)(=O)[O-:3]", ["OMs"], "OMs", "MsO"),
]


def _anion(smiles, abbreviate):
    m = chem.from_smiles(smiles, "x", P.lengths.bond_length, abbreviate=abbreviate)
    (a,) = m.atoms
    return m, a


@pytest.mark.parametrize("smiles, abbreviate, key, shown", ANIONS)
def test_free_anion_is_one_charged_label(smiles, abbreviate, key, shown):
    m, a = _anion(smiles, abbreviate)
    assert not m.bonds and a.abbrev == key and a.element == "O" and a.map == 3
    assert a.charge == -1 and a.lone_pairs == 3 and a.abbrev_info.kind == "composed"
    assert Chem.CanonSmiles(a.abbrev_info.smiles) == Chem.CanonSmiles(smiles.replace(":3", ""))


@pytest.mark.parametrize("smiles, abbreviate, key, shown", ANIONS)
def test_free_anion_drawn_right_justified_sign_and_dots_at_the_o(smiles, abbreviate, key, shown):
    m, a = _anion(smiles, abbreviate)
    d = Drawer(m, P, show_lone_pairs={a.idx})
    lab = d.labels[a.idx]
    assert lab.h_side == "left" and "".join(r.text for r in lab.runs) == shown and lab.element == "O"
    x0, y0, x1, y1 = lab.elem_ink_box()
    assert x0 - 1 < a.x < x1 + 1  # the O glyph on the atom
    cx, cy = d.charge_center(a.idx)
    assert cx > x1 and cy < y0 + 1  # upper right of the O
    sides = sorted(s.side for s in d.dot_sets()[a.idx])
    assert sides == ["bottom", "right", "top"]  # never on the tail's side


def test_neutral_formula_label_still_needs_its_bond():
    """A formula on a neutral O with nothing beyond its group is not a label to make up."""
    with pytest.raises(ValueError, match="no such terminal group"):
        chem.from_smiles("OS(=O)(=O)C(F)(F)F", "x", P.lengths.bond_length, abbreviate=["OTf"])


def test_neutral_otf_on_an_aryl_unchanged():
    m = chem.from_smiles("FC(F)(F)S(=O)(=O)Oc1ccccc1", "x", P.lengths.bond_length, abbreviate=["OTf"])
    (a,) = [a for a in m.atoms if a.abbrev]
    assert a.abbrev == "OTf" and a.abbrev_info.kind == "formula" and a.charge == 0 and a.lone_pairs == 0


def test_lp_arrow_from_free_triflate():
    """TfO⁻ as a reactant: its pair is an arrow tail (lp(3)), and the step plans cleanly."""
    spec = Spec.model_validate({
        "preset": "acs1996",
        "species": {"triflate": {"smiles": "[O-:3]S(=O)(=O)C(F)(F)F", "abbreviate": ["OTf"]},
                    "mei": {"smiles": "[CH3:2][I:4]", "show_carbons": "terminal"},
                    "metf": {"smiles": "[CH3:2][O:3]S(=O)(=O)C(F)(F)F", "abbreviate": ["OTf"],
                             "show_carbons": "terminal"},
                    "iodide": {"smiles": "[I-:4]"}},
        "steps": [{"from": ["triflate", "mei"], "to": ["metf", "iodide"],
                   "arrows": [{"from": "lp(3)", "to": "between(3,2)"}, {"from": "bond(2-4)", "to": "atom(4)"}]}]})
    lay = build_scheme(spec, EX, "free_triflate")
    assert len(lay.curved) == 2
    assert not [p for p in check_mechanism(lay) if "triflate" in p], check_mechanism(lay)


@pytest.mark.parametrize("smiles, abbreviate, key, shown", ANIONS)
def test_free_anion_cdxml(tmp_path, smiles, abbreviate, key, shown):
    """ChemDraw's form of a bond-less label (free_anion_variants_x1.0 re-save, 2026-11-30): the
    displayed text (TfO) Left from where it is drawn, the node on the first glyph's kerned advance
    center, no Charge on the node (ChemDraw drops it) and no NeedsClean (it warns on expand);
    the inner fragment has no ExternalConnectionPoint and its O, at the drawn O, keeps -1; the
    sign stays at the O's upper right."""
    p = tmp_path / "s.yaml"
    p.write_text(f'species:\n  t: {{smiles: "{smiles}", abbreviate: {abbreviate}}}\n')
    root = etree.parse(io.BytesIO(spec_cdxml(p, warn=lambda m: None).encode())).getroot()
    (n,) = [n for n in root.iter("n") if n.find("t") is not None]
    t = n.find("t")
    assert "".join(x.text for x in t.findall("s")) == shown and t.get("LabelJustification") == "Left"
    assert n.get("Charge") is None and n.get("NeedsClean") is None and n.get("NodeType") == "Fragment"
    inner = n.find("fragment")
    assert not [m for m in inner.findall("n") if m.get("NodeType") == "ExternalConnectionPoint"]
    (o,) = [m for m in inner.findall("n") if m.get("Charge")]
    assert o.get("Charge") == "-1"
    nx, ny = (float(v) for v in n.get("p").split())
    tx = float(t.get("p").split()[0])
    m, _ = _anion(smiles, abbreviate)
    face = Drawer(m, P).labels[0].runs[0].face
    size = P.text.label_size
    want = (face.advance(shown[0], size) + face.kerning(shown[0], shown[1], size)) / 2
    assert abs(nx - tx - want) < 0.01  # ChemDraw's re-save: 3.05 TfO, 3.33 AcO, 2.50 TsO, 4.17 MsO
    ox, oy = (float(v) for v in o.get("p").split())
    (sign,) = [g for g in root.iter("graphic") if g.get("SymbolType") == "Minus"]
    x0, _, x1, _ = (float(v) for v in sign.get("BoundingBox").split())
    assert ox < (x0 + x1) / 2 < ox + 8 and oy == ny  # the sign at the O, not over the tail
    assert ox - nx > 5  # the node on the first glyph, the O at the end


def test_generated_free_nickname_puts_the_group_on_minus_x():
    _, a = _anion("[O-:3]S(=O)(=O)C(F)(F)F", ["OTf"])
    el = generated_nickname(label_info(a), 0, 14.4)
    nodes = el.find("fragment").findall("n")
    assert nodes[0].get("Charge") == "-1" and nodes[0].get("p") == "0.00 0.00"
    s = next(n for n in nodes if n.get("Element") == "16")
    x, y = (float(v) for v in s.get("p").split())
    assert x < -14 and abs(y) < 0.01


@pytest.mark.parametrize("smiles, key", [("P(c1ccccc1)(c1ccccc1)c1ccccc1", "PPh3"), ("P(C1CCCCC1)(C1CCCCC1)C1CCCCC1", "PCy3")])
def test_free_neutral_ligand_is_one_label_read_forward(smiles, key):
    """A free PPh3 (inbox 2026-12-16, M5 r5 cycle_branch: drawn as a full structure beside Pd(PPh3)2): one
    label when that label is asked for, read P first; its CDXML is the free label's form."""
    m = chem.from_smiles(smiles, "x", P.lengths.bond_length, abbreviate=[key])
    (a,) = m.atoms
    assert not m.bonds and a.abbrev == key and a.element == "P" and a.charge == 0
    lab = Drawer(m, P).labels[a.idx]
    assert lab.h_side == "right" and "".join(r.text for r in lab.runs).startswith("P")
    t = generated_nickname(a.abbrev_info, 0, P.lengths.bond_length)
    assert t is not None


def test_group_abbreviation_alone_does_not_merge_a_whole_molecule():
    """abbreviate: [Ph] on diphenyl ether keeps O with two Ph labels (no OPh2): only a label asked for
    is made whole."""
    m = chem.from_smiles("O(c1ccccc1)c1ccccc1", "x", P.lengths.bond_length, abbreviate=["Ph"])
    assert sorted(a.abbrev or a.element for a in m.atoms) == ["O", "Ph", "Ph"]
