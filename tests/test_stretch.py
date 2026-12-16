"""Longer bonds in crowded structures (stretch.py, spec long_bonds; style-spec.md §25; backlog C14)."""

import math

import pytest
from pydantic import ValidationError

import measure_refs as mr
from chem_svg_cdxml import stretch
from chem_svg_cdxml.preset import load_preset
from chem_svg_cdxml.spec import Spec
from chem_svg_cdxml.species import molecules

PRESET = load_preset("acs1996")
L = PRESET.lengths.bond_length
PPH3 = "P(c1ccccc1)(c1ccccc1)c1ccccc1"


def _mol(**kw):
    spec = Spec.model_validate({"preset": "acs1996", "species": {"x": kw}})
    return molecules(spec, mr.REPO)[0]


def _lengths(m, symbol):
    """Lengths / L of the bonds of the atom with element `symbol`."""
    i = next(a.idx for a in m.atoms if a.element == symbol)
    return sorted(round(math.dist(m.atoms[i].p, m.atoms[j].p) / L, 3) for j, _ in m.neighbors(i))


def _plain(m):
    """Lengths / L of every bond off the metals, rounded."""
    return sorted({round(math.dist(m.atoms[b.a].p, m.atoms[b.b].p) / L, 3) for b in m.bonds})


def test_factors():
    assert stretch.factors(PRESET) == [1.25, 1.5]


def test_every_bond_off_the_hub():
    """Cu(NH3)4: each Cu–N 0.17 visible: all four bonds off Cu one step longer, nothing left crowded."""
    m = _mol(smiles="N->[Cu](<-N)(<-N)<-N")
    assert _lengths(m, "Cu") == [1.25] * 4
    assert not stretch.crowded(m, PRESET)


def test_off_and_forced():
    smiles = "N->[Cu](<-N)(<-N)<-N"
    assert _lengths(_mol(smiles=smiles, long_bonds="off"), "Cu") == [1.0] * 4
    assert _lengths(_mol(smiles=smiles, long_bonds=False), "Cu") == [1.0] * 4
    assert _lengths(_mol(smiles=smiles, long_bonds=1.5), "Cu") == [1.5] * 4


def test_organic_template_bonds_kept():
    """ChemDraw's own crowded-looking bonds (nitro N–O 0.19, O–H, B–F) stay a bond length."""
    for smiles in ("c1ccccc1[N+](=O)[O-]", "[OH2]", "FB(F)F", "O=P(O)(O)O"):
        m = _mol(smiles=smiles)
        assert all(abs(x - 1.0) < 0.01 for x in _plain(m)), smiles


def test_chelate_ring_scaled_whole():
    """(dppe)PdCl2 (coord_geom_x1.0's): the crowded Pd–Cl stretch every bond off Pd one step; the chelate
    ring is scaled whole (its P–C and C–C bonds too, so its angles hold), the phenyls hung off it are not."""
    from chem_svg_cdxml.spec import load_spec
    ex = mr.REPO / "examples/m1/m1_coordination_x1.0.yaml"
    on, off = load_spec(ex), load_spec(ex)
    off.species["dppe_pd"].long_bonds = "off"
    m = dict(zip(on.species, molecules(on, ex.parent)))["dppe_pd"]
    m0 = dict(zip(off.species, molecules(off, ex.parent)))["dppe_pd"]
    chelate = next(s for s in stretch.ring_systems(m, stretch.ring_bonds(m)) if any(m.atoms[i].element == "Pd" for i in s))
    for b in m.bonds:
        k = math.dist(m.atoms[b.a].p, m.atoms[b.b].p) / math.dist(m0.atoms[b.a].p, m0.atoms[b.b].p)
        on_pd = "Pd" in (m.atoms[b.a].element, m.atoms[b.b].element)
        want = 1.25 if on_pd or {b.a, b.b} <= chelate else 1.0
        assert k == pytest.approx(want, abs=1e-3), (m.atoms[b.a].element, m.atoms[b.b].element)


def test_templated_rings_never_scaled():
    """A ring drawn on a template (a chair: its atoms have depth) is never scaled, even when the hub of a
    crowded bond sits on it; the hub's acyclic bonds still stretch."""
    m = _mol(smiles="C1CCCCC1", chair=True)
    ring = sorted(range(len(m.atoms)))
    before = [m.atoms[i].p for i in ring]
    out = stretch.stretch(m, list(m.bonds[:1]), 1.25)
    assert [out.atoms[i].p for i in ring] == before
    assert stretch._templated(m, stretch.ring_bonds(m))  # a chair's atoms off the page plane mark the system


def test_bond_lengths_kept():
    """A bond the spec sets (bond_lengths) keeps its length; the hub's other bonds still stretch."""
    m = _mol(smiles="[NH3:1]->[Cu:2](<-N)(<-N)<-N", bond_lengths={"1-2": 2.0}, orientation={"rotate": 0})
    assert _lengths(m, "Cu") == [1.25, 1.25, 1.25, 2.0]


def test_schema():
    with pytest.raises(ValidationError, match="long_bonds 2.5"):
        Spec.model_validate({"preset": "acs1996", "species": {"x": {"smiles": "C", "long_bonds": 2.5}}})
    sp = Spec.model_validate({"preset": "acs1996", "species": {"x": {"smiles": "C", "long_bonds": True}}})
    assert sp.species["x"].long_bonds == "auto"


def test_forced_on_uncrowded_bonds():
    """A forced factor stretches every bond between two labels, crowded or not: trans-PdCl2(PMe3)2 shows more
    than the bar on each bond, so auto leaves it, 1.5 draws all four 1.5x."""
    smiles = "Cl[Pd](Cl)(<-P(C)(C)C)<-P(C)(C)C"
    assert _lengths(_mol(smiles=smiles, abbreviate=["PMe3"]), "Pd") == [1.0] * 4
    assert _lengths(_mol(smiles=smiles, abbreviate=["PMe3"], long_bonds=1.5), "Pd") == [1.5] * 4


def test_forced_refused_on_lewis():
    with pytest.raises(ValidationError, match="long_bonds 1.25 can't be combined with lewis"):
        Spec.model_validate({"preset": "acs1996", "species": {"x": {"smiles": "O", "lewis": True, "long_bonds": 1.25}}})
