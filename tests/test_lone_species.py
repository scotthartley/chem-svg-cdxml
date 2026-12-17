"""Small species on their own at auto rotation (inbox 2026-12-16, m1_bracket_charge_x1.0; the user,
2026-12-17; unmeasured): a lone four-coordinate centre with four terminal heteroatoms (sulfate) is a
cross on the axes (chem._lone_cross), and a molecule that is one odd-membered ring stands vertex up,
a charged or radical atom on top (chem._lone_odd_ring)."""

import math

import pytest

from chem_svg_cdxml import chem
from chem_svg_cdxml.preset import load_preset

BL = load_preset("acs1996").lengths.bond_length


def _deg(m, i: int, j: int) -> float:
    a, b = m.atoms[i], m.atoms[j]
    return math.degrees(math.atan2(-(b.y - a.y), b.x - a.x))


@pytest.mark.parametrize("smiles, center", [
    ("[O-]S(=O)(=O)[O-]", "S"), ("[O-][Cl+3]([O-])([O-])[O-]", "Cl"), ("F[B-](F)(F)F", "B"),
    ("ClC(Cl)(Cl)Cl", "C"), ("[O-]P([O-])([O-])=O", "P"),
])
def test_lone_center_cross_on_axes(smiles, center):
    m = chem.from_smiles(smiles, "m", BL)
    (i,) = [a.idx for a in m.atoms if a.element == center]
    dirs = sorted(round(_deg(m, i, j), 1) % 360 for j, _ in m.neighbors(i))
    assert dirs == pytest.approx([0.0, 90.0, 180.0, 270.0], abs=0.5)
    assert [math.dist(m.atoms[i].p, m.atoms[j].p) for j, _ in m.neighbors(i)] == pytest.approx([BL] * 4, abs=0.01)


@pytest.mark.parametrize("smiles", ["CC(C)(C)[O-]", "ClC(Cl)(Cl)[H]", "C[N+](C)(C)C"])
def test_not_a_lone_center(smiles):
    """A C or a drawn H on the centre: not a cross (tBuO⁻'s foot, m4_cyclopropanation's CHCl3)."""
    mol = chem.parse_smiles(smiles)
    assert chem._lone_center(mol) is None


def _top(m) -> int:
    return min(range(len(m.atoms)), key=lambda i: m.atoms[i].y)


@pytest.mark.parametrize("smiles, top", [
    ("[cH-]1cccc1", "C-"), ("[CH+]1C=CC=CC=C1", "C+"), ("[C]1CC1", "C:"), ("c1c[nH]cn1", None),
    ("C1CCCC1", None), ("C1CC1", None),
])
def test_lone_odd_ring_vertex_up(smiles, top):
    """One atom at the top on the vertical through the ring's centre, the others below it."""
    m = chem.from_smiles(smiles, "m", BL)
    ring = [a.idx for a in m.atoms if a.element != "H"]
    cx = sum(m.atoms[i].x for i in ring) / len(ring)
    t = _top(m)
    assert m.atoms[t].x == pytest.approx(cx, abs=0.01)
    assert sorted(m.atoms[i].y for i in ring)[1] > m.atoms[t].y + 1.0
    if top:
        mol = chem.parse_smiles(smiles)
        a = mol.GetAtomWithIdx(t)
        assert a.GetFormalCharge() or a.GetNumRadicalElectrons()


def test_even_ring_unchanged():
    """Only odd rings: a lone cyclobutane keeps the general rule (flat, sides on the axes)."""
    mol = chem.parse_smiles("C1CCC1")
    assert chem._lone_odd_ring(mol) is None
